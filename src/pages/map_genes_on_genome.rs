use std::collections::HashMap;
use std::ffi::OsString;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc;

use gtk::cairo::{Context, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;
use losat::api::{Inputs, Program, Role, read_fasta, run_collect, run_makeblastdb, validate};

use super::RunState;
use super::biosequence_common::{
    TextAlign, draw_text_baseline, draw_text_centered, draw_text_top_centered, format_tick,
    measure_text, nice_ticks, resolve_png_output,
};
use super::blast_defaults::{
    BLASTDB_LOCK, apply_blast_defaults, format_plain_evalue, max_threads, parse_evalue,
};
use super::chromosome_common::{TextVertical, draw_text_rotated, save_png};
use super::efp_common::format_general;
use super::fasta_index::read_fasta_records;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[MapGenes]";
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const BAR_FILL: (f64, f64, f64) = (154.0 / 255.0, 153.0 / 255.0, 150.0 / 255.0);
const BAR_EDGE: (f64, f64, f64) = (36.0 / 255.0, 31.0 / 255.0, 49.0 / 255.0);
const HIT_COLOR: (f64, f64, f64) = (192.0 / 255.0, 28.0 / 255.0, 40.0 / 255.0);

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
                "gntools-map-genes-{}-{}",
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
pub(crate) struct MapHit {
    pub(crate) gene: String,
    pub(crate) chromosome: String,
    pub(crate) start: i64,
    pub(crate) end: i64,
    pub(crate) strand: String,
    pub(crate) identity: f64,
    pub(crate) evalue: String,
    pub(crate) bitscore: f64,
}

#[derive(Debug, Clone)]
pub(crate) struct MapGenesStats {
    pub(crate) out_path: String,
    pub(crate) table: String,
    pub(crate) hits: usize,
    pub(crate) hits_path: String,
}

fn read_fasta_checked(path: &Path) -> Result<Vec<(String, String)>, String> {
    if !path.is_file() {
        return Err(format!("FASTA file not found: {}", path.display()));
    }
    let records = read_fasta_records(path)?;
    if records.is_empty() {
        return Err(format!("No FASTA records in {}", path.display()));
    }
    Ok(records)
}

fn genome_lengths(records: &[(String, String)]) -> Vec<(String, i64)> {
    let mut lengths: Vec<(String, i64)> = records
        .iter()
        .map(|(header, sequence)| {
            let name = header
                .split_whitespace()
                .next()
                .unwrap_or("")
                .split('\t')
                .next()
                .unwrap_or("")
                .to_string();
            (name, sequence.chars().count() as i64)
        })
        .collect();
    lengths.sort_by(|left, right| right.1.cmp(&left.1).then(left.0.cmp(&right.0)));
    lengths
}

fn split_tab(line: &str) -> Vec<&str> {
    line.split('\t').collect()
}

fn blast_best_hits(
    gene_path: &Path,
    genome_path: &Path,
    evalue: f64,
    log: &mut dyn FnMut(&str),
) -> Result<Vec<MapHit>, String> {
    let workspace = TempWorkspace::new()?;
    let genome_text = genome_path.to_string_lossy().into_owned();
    let database_path = workspace.path().join("genome");
    let database_text = database_path.to_string_lossy().into_owned();
    let mut stdout = Vec::new();
    let mut stderr = Vec::new();
    run_makeblastdb(
        &[
            "-blastdb_version",
            "4",
            "-in",
            genome_text.as_str(),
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

    let query_bytes = fs::read(gene_path).map_err(|error| error.to_string())?;
    let query = read_fasta(Program::Blastn, Role::Query, &query_bytes)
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
            "25",
        ],
    )
    .map_err(|error| error.to_string())?;
    let _lock = BLASTDB_LOCK
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    let _blastdb = BlastdbGuard::new(workspace.path());
    let outcome = run_collect(&search, Inputs::database(&query, "genome"), &["6"])
        .map_err(|error| error.to_string())?;
    let report = outcome
        .reports
        .first()
        .ok_or_else(|| "LOSAT returned no tabular report".to_string())?;
    let text = String::from_utf8_lossy(&report.bytes);
    let mut hits: Vec<MapHit> = Vec::new();
    let mut indices: HashMap<String, usize> = HashMap::new();
    for line in text.lines() {
        let columns = split_tab(line);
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
        let record = MapHit {
            gene: columns[0].to_string(),
            chromosome: columns[1].to_string(),
            start: sstart.min(send),
            end: sstart.max(send),
            strand: if send >= sstart { "+" } else { "-" }.to_string(),
            identity,
            evalue: columns[10].to_string(),
            bitscore,
        };
        if let Some(index) = indices.get(&record.gene).copied() {
            let current = &hits[index];
            if (record.bitscore, record.identity) > (current.bitscore, current.identity) {
                hits[index] = record;
            }
        } else {
            indices.insert(record.gene.clone(), hits.len());
            hits.push(record);
        }
    }
    hits.sort_by(|left, right| {
        left.chromosome
            .cmp(&right.chromosome)
            .then(left.start.cmp(&right.start))
    });
    log(&format!("{PREFIX} {} gene(s) mapped", hits.len()));
    Ok(hits)
}

fn hit_table(hits: &[MapHit]) -> String {
    let mut rows =
        vec!["Gene\tChromosome\tStart\tEnd\tStrand\tIdentity\tE-value\tBitscore".to_string()];
    for hit in hits {
        rows.push(format!(
            "{}\t{}\t{}\t{}\t{}\t{:.2}\t{}\t{}",
            hit.gene,
            hit.chromosome,
            hit.start,
            hit.end,
            hit.strand,
            hit.identity,
            hit.evalue,
            format_general(hit.bitscore)
        ));
    }
    rows.join("\n")
}

fn render_genome_map(
    lengths: &[(String, i64)],
    hits: &[MapHit],
    out_png: &Path,
    show_labels: bool,
) -> Result<(), String> {
    let count = lengths.len();
    let max_length = lengths
        .iter()
        .map(|(_, length)| *length)
        .max()
        .unwrap_or(1)
        .max(1) as f64;
    let x_min = -max_length * 0.12;
    let x_max = max_length * 1.015;
    let y_min = -0.8;
    let y_max = count as f64 - 0.4;
    let width = (12.0 * DPI).round() as i32;
    let height = ((2.5_f64).max(count as f64 * 0.8 + 1.2) * DPI).round() as i32;
    let width_f = f64::from(width);
    let height_f = f64::from(height);
    let (x_ticks, x_step) = nice_ticks(x_min, x_max, 6);

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_size = 12.0 * PT_TO_PX;
    let axis_label_size = 10.0 * PT_TO_PX;
    let tick_label_size = 10.0 * PT_TO_PX;
    let hit_label_size = 5.0 * PT_TO_PX;
    let title = "Genes Mapped on Genome";
    let title_metrics = Some(measure_text(&scratch, title, title_size));
    let x_label_metrics = measure_text(&scratch, "Chromosome position (bp)", axis_label_size);
    let max_tick_height = x_ticks
        .iter()
        .map(|value| measure_text(&scratch, &format_tick(*value, x_step), tick_label_size).height)
        .fold(0.0_f64, f64::max);
    drop(scratch);
    drop(scratch_surface);

    let figure_pad = 0.15 * DPI;
    let right_margin = 0.15 * DPI;
    let tick_length = 3.5 * PT_TO_PX;
    let tick_pad = 3.5 * PT_TO_PX;
    let label_pad = 4.0 * PT_TO_PX;
    let title_pad = 6.0 * PT_TO_PX;
    let top_margin = match &title_metrics {
        Some(metrics) => figure_pad + (-metrics.y_bearing) + title_pad,
        None => figure_pad,
    };
    let bottom_margin =
        figure_pad + x_label_metrics.height + label_pad + max_tick_height + tick_pad + tick_length;
    let left_margin = figure_pad;
    let plot_left = left_margin;
    let plot_right = width_f - right_margin;
    let plot_top = top_margin;
    let plot_bottom = height_f - bottom_margin;
    if plot_right <= plot_left || plot_bottom <= plot_top {
        return Err("Figure margins leave no room for the genome plot.".to_string());
    }
    let plot_width = plot_right - plot_left;
    let plot_height = plot_bottom - plot_top;
    let map_x = |value: f64| plot_left + (value - x_min) / (x_max - x_min) * plot_width;
    // This plot uses an inverted y-axis (ylim: n-0.4 to -0.8), so y_min is
    // at the top of the plot.
    let map_y = |value: f64| plot_top + (value - y_min) / (y_max - y_min) * plot_height;
    let tracks: HashMap<&str, usize> = lengths
        .iter()
        .enumerate()
        .map(|(index, (name, _))| (name.as_str(), index))
        .collect();

    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let _ = context.save();
    context.rectangle(plot_left, plot_top, plot_width, plot_height);
    context.clip();
    for (index, (name, length)) in lengths.iter().enumerate() {
        let y = index as f64;
        let left = map_x(0.0);
        let right = map_x(*length as f64);
        let top = map_y(y + 0.08);
        let bottom = map_y(y - 0.08);
        context.rectangle(
            left.min(right),
            top.min(bottom),
            (right - left).abs(),
            (bottom - top).abs(),
        );
        context.set_source_rgb(BAR_FILL.0, BAR_FILL.1, BAR_FILL.2);
        let _ = context.fill_preserve();
        context.set_source_rgb(BAR_EDGE.0, BAR_EDGE.1, BAR_EDGE.2);
        context.set_line_width(0.5 * PT_TO_PX);
        let _ = context.stroke();
        let _ = name;
    }
    for hit in hits {
        let Some(index) = tracks.get(hit.chromosome.as_str()).copied() else {
            continue;
        };
        let y = index as f64;
        let x = (hit.start + hit.end) as f64 / 2.0;
        context.set_source_rgb(HIT_COLOR.0, HIT_COLOR.1, HIT_COLOR.2);
        context.set_line_width(1.4 * PT_TO_PX);
        context.move_to(map_x(x), map_y(y - 0.12));
        context.line_to(map_x(x), map_y(y + 0.14));
        let _ = context.stroke();
    }
    let _ = context.restore();
    let chromosome_label_size = 7.0 * PT_TO_PX;
    for (index, (name, length)) in lengths.iter().enumerate() {
        draw_text_centered(
            &context,
            &format!("{name} ({length} bp)"),
            map_x(-max_length * 0.008),
            map_y(index as f64),
            chromosome_label_size,
            BLACK,
            TextAlign::Right,
        );
    }
    if show_labels {
        for hit in hits {
            let Some(index) = tracks.get(hit.chromosome.as_str()).copied() else {
                continue;
            };
            let x = (hit.start + hit.end) as f64 / 2.0;
            draw_text_rotated(
                &context,
                &hit.gene,
                map_x(x),
                map_y(index as f64 + 0.2),
                hit_label_size,
                BLACK,
                90.0,
                TextAlign::Center,
                TextVertical::Bottom,
                false,
            );
        }
    }

    context.set_source_rgb(BLACK.0, BLACK.1, BLACK.2);
    context.set_line_width(0.8 * PT_TO_PX);
    context.rectangle(plot_left, plot_top, plot_width, plot_height);
    let _ = context.stroke();
    for value in &x_ticks {
        let x = map_x(*value);
        if x < plot_left - 0.5 || x > plot_right + 0.5 {
            continue;
        }
        context.set_line_width(0.8 * PT_TO_PX);
        context.move_to(x, plot_bottom);
        context.line_to(x, plot_bottom + tick_length);
        let _ = context.stroke();
        draw_text_top_centered(
            &context,
            &format_tick(*value, x_step),
            x,
            plot_bottom + tick_length + tick_pad,
            tick_label_size,
            BLACK,
        );
    }
    draw_text_baseline(
        &context,
        title,
        (plot_left + plot_right) / 2.0,
        plot_top - title_pad,
        title_size,
        BLACK,
        TextAlign::Center,
    );
    draw_text_top_centered(
        &context,
        "Chromosome position (bp)",
        (plot_left + plot_right) / 2.0,
        plot_bottom + tick_length + tick_pad + max_tick_height + label_pad,
        axis_label_size,
        BLACK,
    );
    save_png(&surface, out_png)
}

pub(crate) fn map_genes_on_genome(
    gene_path: &Path,
    genome_path: &Path,
    out_png: &Path,
    hits_path: &str,
    evalue: f64,
    show_labels: bool,
    log: &mut dyn FnMut(&str),
) -> Result<MapGenesStats, String> {
    let genome_records = read_fasta_checked(genome_path)?;
    let lengths = genome_lengths(&genome_records);
    let hits = blast_best_hits(gene_path, genome_path, evalue, log)?;
    if hits.is_empty() {
        return Err("No BLAST hit passed the E-value threshold.".to_string());
    }
    render_genome_map(&lengths, &hits, out_png, show_labels)?;
    let table = hit_table(&hits);
    if !hits_path.is_empty() {
        fs::write(hits_path, format!("{table}\n")).map_err(|error| error.to_string())?;
        log(&format!("{PREFIX} Wrote {hits_path}"));
    }
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(MapGenesStats {
        out_path: out_png.display().to_string(),
        table,
        hits: hits.len(),
        hits_path: hits_path.to_string(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Map Genes page is missing widget #{name}"))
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
    let genes_entry = widget::<gtk::Entry>(builder, "genes_entry")?;
    let genes_btn = widget::<gtk::Button>(builder, "genes_btn")?;
    let genome_entry = widget::<gtk::Entry>(builder, "genome_entry")?;
    let genome_btn = widget::<gtk::Button>(builder, "genome_btn")?;
    let table_entry = widget::<gtk::Entry>(builder, "table_entry")?;
    let table_btn = widget::<gtk::Button>(builder, "table_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let evalue_entry = widget::<gtk::Entry>(builder, "evalue_entry")?;
    let labels_check = widget::<gtk::CheckButton>(builder, "labels_check")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    apply_blast_defaults(Some(&evalue_entry), None, None);
    super::file_chooser::bind_entry_chooser(
        &genes_btn,
        &genes_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Gene Sequences",
    );
    super::file_chooser::bind_entry_chooser(
        &genome_btn,
        &genome_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Genome FASTA",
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
        "Save Genome Map",
    );
    for entry in [&genes_entry, &genome_entry, &table_entry, &output_entry] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let genes = genes_entry.text().trim().to_string();
        let genome = genome_entry.text().trim().to_string();
        if genes.is_empty() || !Path::new(&genes).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the gene sequences."),
            );
            return;
        }
        if genome.is_empty() || !Path::new(&genome).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the genome FASTA."),
            );
            return;
        }
        let evalue = match parse_evalue(&evalue_entry.text().to_string()) {
            Ok(value) => value,
            Err(_) => {
                append_log(&log_textview, &format!("{PREFIX} Error: invalid E-value."));
                return;
            }
        };
        let output = resolve_png_output(
            Path::new(&genome),
            &output_entry.text(),
            "GenesOnGenome.png",
        );
        let table_path = table_entry.text().trim().to_string();
        let show_labels = labels_check.is_active();
        append_log(&log_textview, &format!("{PREFIX} Running BLAST ..."));
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                map_genes_on_genome(
                    Path::new(&genes),
                    Path::new(&genome),
                    &output,
                    &table_path,
                    evalue,
                    show_labels,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<MapGenesStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let mut preview = stats.table.clone();
                    if preview.chars().count() > 200_000 {
                        preview = preview.chars().take(200_000).collect();
                        preview.push_str("\n... (see table file)");
                    }
                    let mut result = format!(
                        "# Map Genes on Genome from Sequence Files\nGenes mapped: {}\nImage: {}\n",
                        stats.hits, stats.out_path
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
                        &format!("# Map Genes on Genome from Sequence Files\n\nError:\n{error}\n"),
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

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-map-genes-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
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

    #[test]
    fn maps_gene_sequences_and_writes_table() {
        let work = temp_dir("map");
        let gene = "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAGACCTGCTAGCTTGGATCCATGCTAGCATCGATCGTAGCTAGGCTAACCGTTAGCATCGATCGTACCTGAGACT";
        let genes = work.join("genes.fa");
        fs::write(&genes, format!(">GeneA\n{gene}\n")).unwrap();
        let genome = work.join("genome.fa");
        fs::write(
            &genome,
            format!(">chr1\nTTTTT{gene}GGGGG\n>chr2\n{}\n", "C".repeat(100)),
        )
        .unwrap();
        let output = work.join("map.png");
        let table = work.join("hits.tsv");
        let mut logs = Vec::new();
        let stats = map_genes_on_genome(
            &genes,
            &genome,
            &output,
            &table.to_string_lossy(),
            parse_evalue("1e-5").unwrap(),
            true,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.hits, 1);
        assert_eq!(stats.hits_path, table.to_string_lossy());
        assert_eq!(png_dimensions(&output), (1800, 420));
        assert!(logs.contains(&"[MapGenes] 1 gene(s) mapped".to_string()));
        assert!(logs.contains(&format!("[MapGenes] Wrote {}", table.display())));
        assert!(logs.contains(&format!("[MapGenes] Wrote {}", output.display())));
        let text = fs::read_to_string(&table).unwrap();
        assert!(
            text.starts_with("Gene\tChromosome\tStart\tEnd\tStrand\tIdentity\tE-value\tBitscore\n")
        );
        assert!(text.contains("GeneA\tchr1\t"));
        assert!(stats.table.contains("GeneA\tchr1\t"));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn reads_genome_lengths_and_rejects_invalid_inputs() {
        let work = temp_dir("input");
        let genome = work.join("genome.fa");
        fs::write(&genome, ">chr1 description\nACGT\n>chr2\tsecond\nAC\nGT\n").unwrap();
        let records = read_fasta_checked(&genome).unwrap();
        let lengths = genome_lengths(&records);
        assert_eq!(
            lengths,
            vec![("chr1".to_string(), 4), ("chr2".to_string(), 4)]
        );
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
}
