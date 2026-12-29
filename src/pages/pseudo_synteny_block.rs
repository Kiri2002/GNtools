use std::collections::{BTreeSet, HashMap};
use std::ffi::OsString;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc;

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;
use losat::api::{Inputs, Program, Role, read_fasta, run_collect, run_makeblastdb, validate};

use super::RunState;
use super::biosequence_common::{
    TextAlign, draw_text_baseline, draw_text_centered, resolve_png_output,
};
use super::blast_defaults::{
    BLASTDB_LOCK, apply_blast_defaults, format_plain_evalue, max_threads, parse_evalue,
};
use super::chromosome_common::save_png;
use super::efp_common::format_general;
use super::fasta_index::read_fasta_records;
use super::orf_utils::reverse_complement;
use super::synteny_common::{SimplifiedGene, read_simplified_gff};

const PREFIX: &str = "[PseudoSynteny]";
const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const QUERY_ANCHOR: (f64, f64, f64) = (192.0 / 255.0, 28.0 / 255.0, 40.0 / 255.0);
const QUERY_GENE: (f64, f64, f64) = (53.0 / 255.0, 132.0 / 255.0, 228.0 / 255.0);
const SUBJECT_HIT: (f64, f64, f64) = (38.0 / 255.0, 162.0 / 255.0, 105.0 / 255.0);
const SUBJECT_OTHER: (f64, f64, f64) = (154.0 / 255.0, 153.0 / 255.0, 150.0 / 255.0);
const BOX_EDGE: (f64, f64, f64) = (36.0 / 255.0, 31.0 / 255.0, 49.0 / 255.0);
const LINK_COLOR: (f64, f64, f64) = (119.0 / 255.0, 118.0 / 255.0, 123.0 / 255.0);

static NEXT_ID: AtomicU64 = AtomicU64::new(0);

struct TempWorkspace {
    path: PathBuf,
}

impl TempWorkspace {
    fn new() -> Result<Self, String> {
        let mut last_error = None;
        for _ in 0..100 {
            let id = NEXT_ID.fetch_add(1, Ordering::Relaxed);
            let path = std::env::temp_dir().join(format!(
                "gntools-pseudosyn-{}-{}",
                std::process::id(),
                id
            ));
            match fs::create_dir(&path) {
                Ok(()) => return Ok(Self { path }),
                Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {
                    last_error = Some(error);
                }
                Err(error) => return Err(error.to_string()),
            }
        }
        Err(last_error
            .map(|error| error.to_string())
            .unwrap_or_else(|| "could not create a temporary workspace".to_string()))
    }

    fn path(&self) -> &Path {
        &self.path
    }
}

impl Drop for TempWorkspace {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.path);
    }
}

struct BlastdbGuard {
    previous: Option<OsString>,
}

impl BlastdbGuard {
    fn new(path: &Path) -> Self {
        let previous = std::env::var_os("BLASTDB");
        unsafe {
            std::env::set_var("BLASTDB", path);
        }
        Self { previous }
    }
}

impl Drop for BlastdbGuard {
    fn drop(&mut self) {
        unsafe {
            match &self.previous {
                Some(value) => std::env::set_var("BLASTDB", value),
                None => std::env::remove_var("BLASTDB"),
            }
        }
    }
}

#[derive(Debug, Clone)]
struct PseudoHit {
    query: String,
    chromosome: String,
    start: i64,
    end: i64,
    identity: f64,
    evalue: String,
    bitscore: f64,
}

#[derive(Debug, Clone)]
pub(crate) struct PseudoSyntenyStats {
    pub(crate) out_path: String,
    pub(crate) links: usize,
    pub(crate) table: String,
    pub(crate) hits_path: String,
}

fn read_fasta_checked(path: &Path) -> Result<HashMap<String, String>, String> {
    if !path.is_file() {
        return Err(format!("FASTA file not found: {}", path.display()));
    }
    let records = read_fasta_records(path)?;
    if records.is_empty() {
        return Err(format!("No FASTA records in {}", path.display()));
    }
    let mut sequences = HashMap::new();
    for (header, sequence) in records {
        let name = header.split_whitespace().next().unwrap_or("").to_string();
        if !name.is_empty() {
            sequences.insert(name, sequence);
        }
    }
    if sequences.is_empty() {
        return Err(format!("No FASTA records in {}", path.display()));
    }
    Ok(sequences)
}

fn gene_sequence(
    genome: &HashMap<String, String>,
    info: &SimplifiedGene,
) -> Result<String, String> {
    let Some(sequence) = genome.get(&info.chromosome) else {
        return Err(format!(
            "Chromosome {} is missing from the query genome.",
            info.chromosome
        ));
    };
    let characters: Vec<char> = sequence.chars().collect();
    let start = (info.start as i64 - 1).max(0) as usize;
    let end = (info.end as i64).max(0).min(characters.len() as i64) as usize;
    let slice = if start < end && start < characters.len() {
        characters[start..end].iter().collect::<String>()
    } else {
        String::new()
    };
    Ok(if info.strand == "-" {
        reverse_complement(&slice)
    } else {
        slice
    })
}

fn blast_genes(
    query_records: &[(String, String)],
    subject_fasta: &Path,
    evalue: f64,
) -> Result<Vec<PseudoHit>, String> {
    let workspace = TempWorkspace::new()?;
    let subject_text = subject_fasta.to_string_lossy().into_owned();
    let database_path = workspace.path().join("subject");
    let database_text = database_path.to_string_lossy().into_owned();
    let mut stdout = Vec::new();
    let mut stderr = Vec::new();
    run_makeblastdb(
        &[
            "-blastdb_version",
            "4",
            "-in",
            subject_text.as_str(),
            "-input_type",
            "fasta",
            "-dbtype",
            "nucl",
            "-out",
            database_text.as_str(),
            "-parse_seqids",
        ],
        &mut std::io::empty(),
        &mut stdout,
        &mut stderr,
    )
    .map_err(|error| error.to_string())?;

    let mut query_text = String::new();
    for (name, sequence) in query_records {
        query_text.push('>');
        query_text.push_str(name);
        query_text.push('\n');
        query_text.push_str(sequence);
        query_text.push('\n');
    }
    let query = read_fasta(Program::Blastn, Role::Query, query_text.as_bytes())
        .map_err(|error| error.to_string())?;
    let threads = max_threads().to_string();
    let evalue_text = format_plain_evalue(evalue);
    let search = validate(
        Program::Blastn,
        &[
            "-num_threads",
            threads.as_str(),
            "-evalue",
            evalue_text.as_str(),
            "-max_target_seqs",
            "5",
        ],
    )
    .map_err(|error| error.to_string())?;
    let _lock = BLASTDB_LOCK
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    let _blastdb = BlastdbGuard::new(workspace.path());
    let outcome = run_collect(&search, Inputs::database(&query, "subject"), &["6"])
        .map_err(|error| error.to_string())?;
    let report = outcome
        .reports
        .first()
        .ok_or_else(|| "LOSAT returned no tabular report".to_string())?;
    let text = String::from_utf8_lossy(&report.bytes);
    let mut best: Vec<PseudoHit> = Vec::new();
    let mut indices: HashMap<String, usize> = HashMap::new();
    for line in text.lines() {
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 12 {
            continue;
        }
        let (Some(sstart), Some(send)) = (
            columns[8].trim().parse::<i64>().ok(),
            columns[9].trim().parse::<i64>().ok(),
        ) else {
            continue;
        };
        let identity = columns[2]
            .trim()
            .parse::<f64>()
            .map_err(|error| format!("Invalid BLAST identity: {error}"))?;
        let bitscore = columns[11]
            .trim()
            .parse::<f64>()
            .map_err(|error| format!("Invalid BLAST bitscore: {error}"))?;
        let record = PseudoHit {
            query: columns[0].to_string(),
            chromosome: columns[1].to_string(),
            start: sstart.min(send),
            end: sstart.max(send),
            identity,
            evalue: columns[10].to_string(),
            bitscore,
        };
        if let Some(index) = indices.get(&record.query).copied() {
            if record.bitscore > best[index].bitscore {
                best[index] = record;
            }
        } else {
            indices.insert(record.query.clone(), best.len());
            best.push(record);
        }
    }
    Ok(best)
}

fn subject_gene_for_hit(
    hit: &PseudoHit,
    subject_genes: &HashMap<String, SimplifiedGene>,
    subject_order: &HashMap<String, Vec<String>>,
) -> Option<String> {
    let names = subject_order.get(&hit.chromosome)?;
    let mut best_name = None;
    let mut best_overlap = 0_i64;
    for name in names {
        let Some(info) = subject_genes.get(name) else {
            continue;
        };
        let overlap = hit.end.min(info.end as i64) - hit.start.max(info.start as i64);
        if overlap > best_overlap {
            best_overlap = overlap;
            best_name = Some(name.clone());
        }
    }
    best_name
}

fn draw_rotated_top(
    context: &Context,
    value: &str,
    x: f64,
    y: f64,
    size: f64,
    color: (f64, f64, f64),
    angle_degrees: f64,
    align: TextAlign,
) {
    let _ = context.save();
    context.translate(x, y);
    context.rotate(-angle_degrees.to_radians());
    context.select_font_face("Sans", FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let extents = context.text_extents(value).ok();
    let width = extents.map(|value| value.x_advance()).unwrap_or(0.0);
    let y_bearing = extents.map(|value| value.y_bearing()).unwrap_or(-size);
    let start_x = match align {
        TextAlign::Left => 0.0,
        TextAlign::Center => -width / 2.0,
        TextAlign::Right => -width,
    };
    context.move_to(start_x, -y_bearing);
    let _ = context.show_text(value);
    let _ = context.restore();
}

fn draw_gene_box(
    context: &Context,
    x: f64,
    y: f64,
    width: f64,
    height: f64,
    color: (f64, f64, f64),
) {
    context.rectangle(x, y, width, height);
    context.set_source_rgb(color.0, color.1, color.2);
    let _ = context.fill_preserve();
    context.set_source_rgb(BOX_EDGE.0, BOX_EDGE.1, BOX_EDGE.2);
    context.set_line_width(0.4 * PT_TO_PX);
    let _ = context.stroke();
}

fn render_pseudo_synteny(
    query_gene: &str,
    window_genes: &[String],
    subject_window: &[String],
    links: &[(String, String)],
    out_png: &Path,
) -> Result<usize, String> {
    let width = (12.0 * DPI).round() as i32;
    let height = (3.0 * DPI).round() as i32;
    let width_f = f64::from(width);
    let height_f = f64::from(height);
    let plot_left = 70.0;
    let plot_right = width_f - 20.0;
    let plot_top = 60.0;
    let plot_bottom = height_f - 20.0;
    if plot_right <= plot_left || plot_bottom <= plot_top {
        return Err("Figure margins leave no room for the synteny block.".to_string());
    }
    let n_query = window_genes.len();
    let n_subject = subject_window.len();
    let x_min = -3.0_f64;
    let x_max = n_query.max(n_subject) as f64 + 1.0;
    let y_min = -0.8_f64;
    let y_max = 1.4_f64;
    let map_x =
        |value: f64| plot_left + (value - x_min) / (x_max - x_min) * (plot_right - plot_left);
    let map_y =
        |value: f64| plot_bottom - (value - y_min) / (y_max - y_min) * (plot_bottom - plot_top);

    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let gene_label_size = 6.0 * PT_TO_PX;
    let side_label_size = 8.0 * PT_TO_PX;
    let title_size = 10.0 * PT_TO_PX;
    let box_half_width = 0.4_f64;
    let box_half_height = 0.1_f64;
    for (slot, name) in window_genes.iter().enumerate() {
        let slot = slot as f64;
        let color = if name == query_gene {
            QUERY_ANCHOR
        } else {
            QUERY_GENE
        };
        let left = map_x(slot - box_half_width);
        let right = map_x(slot + box_half_width);
        let top = map_y(1.0 + box_half_height);
        let bottom = map_y(1.0 - box_half_height);
        draw_gene_box(&context, left, top, right - left, bottom - top, color);
    }
    for (slot, name) in subject_window.iter().enumerate() {
        let slot = slot as f64;
        let is_hit = links.iter().any(|(_, subject)| subject == name);
        let color = if is_hit { SUBJECT_HIT } else { SUBJECT_OTHER };
        let left = map_x(slot - box_half_width);
        let right = map_x(slot + box_half_width);
        let top = map_y(box_half_height);
        let bottom = map_y(-box_half_height);
        draw_gene_box(&context, left, top, right - left, bottom - top, color);
    }
    for (slot, name) in window_genes.iter().enumerate() {
        draw_rotated_top(
            &context,
            name,
            map_x(slot as f64),
            map_y(1.0 - box_half_height),
            gene_label_size,
            BLACK,
            45.0,
            TextAlign::Right,
        );
    }
    for (slot, name) in subject_window.iter().enumerate() {
        draw_rotated_top(
            &context,
            name,
            map_x(slot as f64),
            map_y(-box_half_height),
            gene_label_size,
            BLACK,
            45.0,
            TextAlign::Right,
        );
    }
    let mut drawn_links = 0usize;
    for (query_name, subject_name) in links {
        let Some(query_slot) = window_genes.iter().position(|name| name == query_name) else {
            continue;
        };
        let Some(subject_slot) = subject_window.iter().position(|name| name == subject_name) else {
            continue;
        };
        let x1 = query_slot as f64;
        let y1 = 1.0_f64;
        let x2 = subject_slot as f64;
        let y2 = 0.0_f64;
        let dx = x2 - x1;
        let dy = y2 - y1;
        let control_x = (x1 + x2) / 2.0 - dy * 0.15;
        let control_y = (y1 + y2) / 2.0 + dx * 0.15;
        context.set_source_rgba(LINK_COLOR.0, LINK_COLOR.1, LINK_COLOR.2, 0.7);
        context.set_line_width(1.0 * PT_TO_PX);
        for step in 0..=24 {
            let t = step as f64 / 24.0;
            let one_minus = 1.0 - t;
            let x = one_minus * one_minus * x1 + 2.0 * one_minus * t * control_x + t * t * x2;
            let y = one_minus * one_minus * y1 + 2.0 * one_minus * t * control_y + t * t * y2;
            if step == 0 {
                context.move_to(map_x(x), map_y(y));
            } else {
                context.line_to(map_x(x), map_y(y));
            }
        }
        let _ = context.stroke();
        drawn_links += 1;
    }
    draw_text_centered(
        &context,
        "Query",
        map_x(-0.8),
        map_y(1.0),
        side_label_size,
        BLACK,
        TextAlign::Right,
    );
    draw_text_centered(
        &context,
        "Subject",
        map_x(-0.8),
        map_y(0.0),
        side_label_size,
        BLACK,
        TextAlign::Right,
    );
    let title = format!("Pseudo Synteny Block around {query_gene}");
    draw_text_baseline(
        &context,
        &title,
        (plot_left + plot_right) / 2.0,
        plot_top - 6.0 * PT_TO_PX,
        title_size,
        BLACK,
        TextAlign::Center,
    );
    save_png(&surface, out_png)?;
    Ok(drawn_links)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn pseudo_synteny_block(
    query_genome: &Path,
    query_gxf: &Path,
    subject_genome: &Path,
    subject_gxf: &Path,
    query_gene: &str,
    out_png: &Path,
    flank: i64,
    evalue: f64,
    hits_path: &str,
    log: &mut dyn FnMut(&str),
) -> Result<PseudoSyntenyStats, String> {
    let query_sequences = read_fasta_checked(query_genome)?;
    let _subject_sequences = read_fasta_checked(subject_genome)?;
    let query_gff = read_simplified_gff(query_gxf)?;
    let subject_gff = read_simplified_gff(subject_gxf)?;
    let Some(query_info) = query_gff.genes.get(query_gene) else {
        return Err(format!("Query gene {query_gene} is not in the query GFF."));
    };
    let chromosome = query_info.chromosome.clone();
    let names = query_gff
        .order
        .get(&chromosome)
        .cloned()
        .unwrap_or_default();
    let Some(index) = names.iter().position(|name| name == query_gene) else {
        return Err(format!("Query gene {query_gene} is not in the query GFF."));
    };
    let flank = flank.max(0);
    let low = (index as i64 - flank).max(0) as usize;
    let high = (index as i64 + flank).min(names.len() as i64 - 1) as usize;
    let window_genes = names[low..=high].to_vec();
    let mut query_records = Vec::new();
    for name in &window_genes {
        let Some(info) = query_gff.genes.get(name) else {
            continue;
        };
        if !query_sequences.contains_key(&info.chromosome) {
            return Err(format!(
                "Chromosome {} is missing from the query genome.",
                info.chromosome
            ));
        }
        query_records.push((name.clone(), gene_sequence(&query_sequences, info)?));
    }
    log(&format!(
        "{PREFIX} BLASTing {} query gene(s)",
        query_records.len()
    ));
    let best = blast_genes(&query_records, subject_genome, evalue)?;
    let mut mapped: Vec<(String, String, PseudoHit)> = Vec::new();
    for hit in best {
        if let Some(subject_name) =
            subject_gene_for_hit(&hit, &subject_gff.genes, &subject_gff.order)
        {
            mapped.push((hit.query.clone(), subject_name, hit));
        }
    }
    if mapped.is_empty() {
        return Err("No query gene hit a subject gene.".to_string());
    }
    let mut chromosomes = BTreeSet::new();
    for (_, subject_name, _) in &mapped {
        if let Some(info) = subject_gff.genes.get(subject_name) {
            chromosomes.insert(info.chromosome.clone());
        }
    }
    let subject_chromosome = chromosomes
        .into_iter()
        .next()
        .ok_or_else(|| "No query gene hit a subject gene.".to_string())?;
    let subject_names = subject_gff
        .order
        .get(&subject_chromosome)
        .cloned()
        .unwrap_or_default();
    let mut ranks = Vec::new();
    for (_, subject_name, _) in &mapped {
        let same_chromosome = subject_gff
            .genes
            .get(subject_name)
            .map(|info| info.chromosome == subject_chromosome)
            .unwrap_or(false);
        if same_chromosome {
            if let Some(rank) = subject_names.iter().position(|name| name == subject_name) {
                ranks.push(rank);
            }
        }
    }
    if ranks.is_empty() {
        return Err("No query gene hit a subject gene.".to_string());
    }
    let min_rank = *ranks.iter().min().unwrap_or(&0) as i64;
    let max_rank = *ranks.iter().max().unwrap_or(&0) as i64;
    let start = (min_rank - flank).max(0) as usize;
    let end = (max_rank + flank + 1).min(subject_names.len() as i64) as usize;
    let subject_window = subject_names[start..end].to_vec();
    let links: Vec<(String, String)> = mapped
        .iter()
        .map(|(query, subject, _)| (query.clone(), subject.clone()))
        .collect();
    let link_count =
        render_pseudo_synteny(query_gene, &window_genes, &subject_window, &links, out_png)?;
    let mut rows = vec!["QueryGene\tSubjectGene\tIdentity\tE-value\tBitscore".to_string()];
    for name in &window_genes {
        let Some((_, subject_name, hit)) = mapped.iter().find(|(query, _, _)| query == name) else {
            continue;
        };
        rows.push(format!(
            "{}\t{}\t{:.2}\t{}\t{}",
            name,
            subject_name,
            hit.identity,
            hit.evalue,
            format_general(hit.bitscore)
        ));
    }
    let table = rows.join("\n");
    if !hits_path.is_empty() {
        fs::write(hits_path, format!("{table}\n")).map_err(|error| error.to_string())?;
        log(&format!("{PREFIX} Wrote {hits_path}"));
    }
    log(&format!("{PREFIX} {link_count} link(s)"));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(PseudoSyntenyStats {
        out_path: out_png.display().to_string(),
        links: link_count,
        table,
        hits_path: hits_path.to_string(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Pseudo Synteny page is missing widget #{name}"))
}

fn append_log(view: &gtk::TextView, message: &str) {
    let buffer = view.buffer();
    let mut end = buffer.end_iter();
    buffer.insert(&mut end, message);
    buffer.insert(&mut end, "\n");
    let mark_end = buffer.end_iter();
    let mark = buffer.create_mark(None, &mark_end, false);
    view.scroll_mark_onscreen(&mark);
}

fn set_result(view: &gtk::TextView, text: &str) {
    view.buffer().set_text(text);
}

fn bind_drop_target(entry: &gtk::Entry) {
    let target_entry = entry.clone();
    crate::file_drop::attach_file_drop_target(entry, move |files| {
        let Some(path) = files.into_iter().next().and_then(|file| file.path()) else {
            return false;
        };
        target_entry.set_text(&path.to_string_lossy());
        true
    });
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let query_genome_entry = widget::<gtk::Entry>(builder, "query_genome_entry")?;
    let query_genome_btn = widget::<gtk::Button>(builder, "query_genome_btn")?;
    let query_gxf_entry = widget::<gtk::Entry>(builder, "query_gxf_entry")?;
    let query_gxf_btn = widget::<gtk::Button>(builder, "query_gxf_btn")?;
    let subject_genome_entry = widget::<gtk::Entry>(builder, "subject_genome_entry")?;
    let subject_genome_btn = widget::<gtk::Button>(builder, "subject_genome_btn")?;
    let subject_gxf_entry = widget::<gtk::Entry>(builder, "subject_gxf_entry")?;
    let subject_gxf_btn = widget::<gtk::Button>(builder, "subject_gxf_btn")?;
    let gene_entry = widget::<gtk::Entry>(builder, "gene_entry")?;
    let flank_spin = widget::<gtk::SpinButton>(builder, "flank_spin")?;
    let evalue_entry = widget::<gtk::Entry>(builder, "evalue_entry")?;
    let table_entry = widget::<gtk::Entry>(builder, "table_entry")?;
    let table_btn = widget::<gtk::Button>(builder, "table_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    apply_blast_defaults(Some(&evalue_entry), None, None);
    super::file_chooser::bind_entry_chooser(
        &query_genome_btn,
        &query_genome_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Query Genome FASTA",
    );
    super::file_chooser::bind_entry_chooser(
        &query_gxf_btn,
        &query_gxf_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Query Simplified GFF",
    );
    super::file_chooser::bind_entry_chooser(
        &subject_genome_btn,
        &subject_genome_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Subject Genome FASTA",
    );
    super::file_chooser::bind_entry_chooser(
        &subject_gxf_btn,
        &subject_gxf_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Subject Simplified GFF",
    );
    super::file_chooser::bind_entry_chooser(
        &table_btn,
        &table_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Hit Table",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Block Figure",
    );
    for entry in [
        &query_genome_entry,
        &query_gxf_entry,
        &subject_genome_entry,
        &subject_gxf_entry,
        &table_entry,
        &output_entry,
    ] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let query_genome = query_genome_entry.text().trim().to_string();
        let query_gxf = query_gxf_entry.text().trim().to_string();
        let subject_genome = subject_genome_entry.text().trim().to_string();
        let subject_gxf = subject_gxf_entry.text().trim().to_string();
        let paths = [
            &query_genome,
            &query_gxf,
            &subject_genome,
            &subject_gxf,
        ];
        for path in paths {
            if path.is_empty() || !Path::new(path).is_file() {
                append_log(
                    &log_textview,
                    &format!(
                        "{PREFIX} Error: select the query/subject genome and GFF files."
                    ),
                );
                return;
            }
        }
        let gene = gene_entry.text().trim().to_string();
        if gene.is_empty() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: enter a query gene."),
            );
            return;
        }
        let evalue = match parse_evalue(&evalue_entry.text().to_string()) {
            Ok(value) => value,
            Err(_) => {
                append_log(
                    &log_textview,
                    &format!("{PREFIX} Error: invalid E-value."),
                );
                return;
            }
        };
        let output = resolve_png_output(
            Path::new(&query_genome),
            &output_entry.text(),
            "PseudoSyntenyBlock.png",
        );
        let table = table_entry.text().trim().to_string();
        let flank = flank_spin.value().round() as i64;
        append_log(&log_textview, &format!("{PREFIX} Mining block ..."));
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        let gene_for_result = gene.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                pseudo_synteny_block(
                    Path::new(&query_genome),
                    Path::new(&query_gxf),
                    Path::new(&subject_genome),
                    Path::new(&subject_gxf),
                    &gene,
                    &output,
                    flank,
                    evalue,
                    &table,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<PseudoSyntenyStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let mut preview = stats.table.clone();
                    if preview.chars().count() > 200_000 {
                        preview = preview.chars().take(200_000).collect();
                        preview.push_str("\n... (see table file)");
                    }
                    let mut result = format!(
                        "# Pseudo Synteny Gene Block\nQuery gene: {gene_for_result}\nLinks: {}\nImage: {}\n",
                        stats.links, stats.out_path
                    );
                    if !stats.hits_path.is_empty() {
                        result.push_str(&format!("Table: {}\n", stats.hits_path));
                    }
                    result.push('\n');
                    result.push_str(&preview);
                    result.push('\n');
                    set_result(&result_view, &result);
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!(
                            "# Pseudo Synteny Gene Block\n\nError:\n{error}\n"
                        ),
                    );
                }
            },
        );
    });
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};

    static TEST_ID: AtomicU64 = AtomicU64::new(0);
    const GENE: &str = "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAGACCTGCTAGCTTGGATCCATGCTAGCATCGATCGTAGCTAGGCTAACCGTTAGCATCGATCGTACCTGAGACT";

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-pseudo-synteny-{}-{}-{}",
            std::process::id(),
            TEST_ID.fetch_add(1, AtomicOrdering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn png_dimensions(path: &Path) -> (u32, u32) {
        let bytes = fs::read(path).unwrap();
        assert!(bytes.starts_with(&[0x89, b'P', b'N', b'G', 0x0d, 0x0a, 0x1a, 0x0a]));
        (
            u32::from_be_bytes(bytes[16..20].try_into().unwrap()),
            u32::from_be_bytes(bytes[20..24].try_into().unwrap()),
        )
    }

    fn write_genome(path: &Path, chromosome: &str, genes: usize) -> String {
        let mut genome = String::new();
        let mut gff = String::new();
        for index in 0..genes {
            if index > 0 {
                genome.push_str("NNNNNNNNNN");
            }
            let start = genome.len() + 1;
            genome.push_str(GENE);
            let end = genome.len();
            gff.push_str(&format!(
                "{chromosome}\tg{}\t{}\t{}\t+\n",
                index + 1,
                start,
                end
            ));
        }
        let _ = fs::write(path, format!(">{chromosome}\n{genome}\n")).unwrap();
        gff
    }

    #[test]
    fn reads_fasta_and_rejects_bad_inputs() {
        let work = temp_dir("read");
        let genome = work.join("genome.fa");
        fs::write(&genome, ">chr1 description\nACGT\n>chr2\tsecond\nGATT\n").unwrap();
        let records = read_fasta_checked(&genome).unwrap();
        assert_eq!(records.get("chr1").map(String::as_str), Some("ACGT"));
        assert_eq!(records.get("chr2").map(String::as_str), Some("GATT"));
        let missing = work.join("missing.fa");
        assert_eq!(
            read_fasta_checked(&missing).unwrap_err(),
            format!("FASTA file not found: {}", missing.display())
        );
        let empty = work.join("empty.fa");
        fs::write(&empty, "").unwrap();
        assert_eq!(
            read_fasta_checked(&empty).unwrap_err(),
            format!("No FASTA records in {}", empty.display())
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn validates_query_gene_and_chromosome_before_blast() {
        let work = temp_dir("errors");
        let query_genome = work.join("query.fa");
        let query_gff = work.join("query.gff");
        let subject_genome = work.join("subject.fa");
        let subject_gff = work.join("subject.gff");
        fs::write(&query_genome, format!(">chr1\n{GENE}\n")).unwrap();
        fs::write(&subject_genome, format!(">chrA\n{GENE}\n")).unwrap();
        fs::write(&query_gff, format!("chr1\tq1\t1\t{}\t+\n", GENE.len())).unwrap();
        fs::write(&subject_gff, format!("chrA\ts1\t1\t{}\t+\n", GENE.len())).unwrap();
        let output = work.join("out.png");
        let mut log = |_message: &str| {};
        assert_eq!(
            pseudo_synteny_block(
                &query_genome,
                &query_gff,
                &subject_genome,
                &subject_gff,
                "missing",
                &output,
                2,
                parse_evalue("1e-5").unwrap(),
                "",
                &mut log,
            )
            .unwrap_err(),
            "Query gene missing is not in the query GFF."
        );
        fs::write(&query_gff, format!("chrX\tq1\t1\t{}\t+\n", GENE.len())).unwrap();
        assert_eq!(
            pseudo_synteny_block(
                &query_genome,
                &query_gff,
                &subject_genome,
                &subject_gff,
                "q1",
                &output,
                2,
                parse_evalue("1e-5").unwrap(),
                "",
                &mut log,
            )
            .unwrap_err(),
            "Chromosome chrX is missing from the query genome."
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn mines_and_renders_a_synteny_block() {
        let work = temp_dir("mine");
        let query_genome = work.join("query.fa");
        let subject_genome = work.join("subject.fa");
        let query_gff_path = work.join("query.gff");
        let subject_gff_path = work.join("subject.gff");
        let query_gff = write_genome(&query_genome, "chrQ", 5);
        let subject_gff = write_genome(&subject_genome, "chrS", 3);
        fs::write(&query_gff_path, &query_gff).unwrap();
        fs::write(&subject_gff_path, &subject_gff).unwrap();
        let output = work.join("block.png");
        let table = work.join("hits.tsv");
        let mut logs = Vec::new();
        let stats = pseudo_synteny_block(
            &query_genome,
            &query_gff_path,
            &subject_genome,
            &subject_gff_path,
            "g3",
            &output,
            1,
            parse_evalue("1e-5").unwrap(),
            &table.to_string_lossy(),
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.links, 3);
        assert_eq!(stats.hits_path, table.to_string_lossy());
        assert_eq!(png_dimensions(&output), (1800, 450));
        assert!(
            logs.contains(&"[PseudoSynteny] BLASTing 3 query gene(s)".to_string()),
            "{logs:?}"
        );
        assert!(logs.contains(&format!("[PseudoSynteny] Wrote {}", table.display())));
        assert!(logs.contains(&"[PseudoSynteny] 3 link(s)".to_string()));
        assert!(logs.contains(&format!("[PseudoSynteny] Wrote {}", output.display())));
        let text = fs::read_to_string(&table).unwrap();
        assert!(text.starts_with("QueryGene\tSubjectGene\tIdentity\tE-value\tBitscore\n"));
        assert!(text.contains("g3\t"));
        assert_eq!(text, format!("{}\n", stats.table));
        let _ = fs::remove_dir_all(work);
    }
}
