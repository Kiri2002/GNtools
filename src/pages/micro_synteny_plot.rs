use std::collections::{HashMap, HashSet};
use std::path::Path;
use std::sync::mpsc;

use gtk::cairo::{Context, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::biosequence_common::{
    TextAlign, draw_text_baseline, draw_text_centered, resolve_png_output,
};
use super::chromosome_common::{TextVertical, draw_polygon, draw_text_rotated, save_png};
use super::synteny_common::{
    SimplifiedGff, draw_arc3, read_collinear_pairs, read_file_list, read_gene_list,
    read_simplified_gff,
};

const PREFIX: &str = "[UnlimitedSynteny]";
const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const ANCHOR_COLOR: (f64, f64, f64) = (224.0 / 255.0, 27.0 / 255.0, 36.0 / 255.0);
const GENE_COLOR: (f64, f64, f64) = (53.0 / 255.0, 132.0 / 255.0, 228.0 / 255.0);
const GENE_EDGE: (f64, f64, f64) = (36.0 / 255.0, 31.0 / 255.0, 49.0 / 255.0);
const ANCHOR_LINK: (f64, f64, f64) = (192.0 / 255.0, 28.0 / 255.0, 40.0 / 255.0);
const OTHER_LINK: (f64, f64, f64) = (119.0 / 255.0, 118.0 / 255.0, 123.0 / 255.0);

#[derive(Debug, Clone)]
pub(crate) struct UnlimitedSyntenyStats {
    pub(crate) out_path: String,
    pub(crate) panels: usize,
    pub(crate) links: usize,
}

#[derive(Debug, Clone)]
struct GenomeData {
    name: String,
    gff: SimplifiedGff,
}

#[derive(Debug, Clone)]
struct Window {
    genome: String,
    chromosome: String,
    names: Vec<String>,
}

#[derive(Debug, Clone)]
struct Block {
    anchor: String,
    windows: Vec<Window>,
}

fn genome_name(path: &str) -> String {
    Path::new(path)
        .file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .unwrap_or_else(|| path.to_string())
}

fn find_genome<'a>(genomes: &'a [GenomeData], name: &str) -> Option<&'a GenomeData> {
    genomes.iter().find(|genome| genome.name == name)
}

struct Axis {
    left: f64,
    top: f64,
    width: f64,
    height: f64,
    xmin: f64,
    xmax: f64,
    ymin: f64,
    ymax: f64,
}

impl Axis {
    fn x(&self, value: f64) -> f64 {
        self.left + (value - self.xmin) / (self.xmax - self.xmin) * self.width
    }

    fn y(&self, value: f64) -> f64 {
        self.top + (self.ymax - value) / (self.ymax - self.ymin) * self.height
    }
}

fn draw_gene_arrow(
    context: &Context,
    axis: &Axis,
    slot: f64,
    row: f64,
    reverse: bool,
    color: (f64, f64, f64),
) {
    let body_half = 0.07;
    let head_half = 0.15;
    let head_length = 0.18;
    let (tail, tip) = if reverse {
        (slot + 0.4, slot - 0.4)
    } else {
        (slot - 0.4, slot + 0.4)
    };
    let direction = if reverse { -1.0 } else { 1.0 };
    let neck = tip - direction * head_length;
    let points = [
        (axis.x(tail), axis.y(row - body_half)),
        (axis.x(neck), axis.y(row - body_half)),
        (axis.x(neck), axis.y(row - head_half)),
        (axis.x(tip), axis.y(row)),
        (axis.x(neck), axis.y(row + head_half)),
        (axis.x(neck), axis.y(row + body_half)),
        (axis.x(tail), axis.y(row + body_half)),
    ];
    draw_polygon(context, &points);
    context.set_source_rgb(color.0, color.1, color.2);
    let _ = context.fill_preserve();
    context.set_source_rgb(GENE_EDGE.0, GENE_EDGE.1, GENE_EDGE.2);
    context.set_line_width(0.4 * PT_TO_PX);
    let _ = context.stroke();
}

fn compute_blocks(
    genomes: &[GenomeData],
    pairs: &[(String, String)],
    genes: &[String],
    gene2genome: &HashMap<String, String>,
    flank: i64,
    log: &mut dyn FnMut(&str),
) -> Vec<Block> {
    let mut blocks = Vec::new();
    for gene in genes {
        if !gene2genome.contains_key(gene) {
            log(&format!("{PREFIX} Skipped unknown gene {gene}"));
            continue;
        }
        let mut involved = Vec::new();
        let mut seen = HashSet::new();
        for (first, second) in pairs {
            if gene != first && gene != second {
                continue;
            }
            for other in [first, second] {
                let Some(genome) = gene2genome.get(other) else {
                    continue;
                };
                if seen.insert(genome.clone()) {
                    involved.push(genome.clone());
                }
            }
        }
        if involved.len() < 2 {
            log(&format!("{PREFIX} No cross-genome block for {gene}"));
            continue;
        }
        let mut windows = Vec::new();
        for genome_name in &involved {
            let Some(data) = find_genome(genomes, genome_name) else {
                continue;
            };
            let mut ranks: HashMap<&str, (String, usize)> = HashMap::new();
            for (chromosome, names) in &data.gff.order {
                for (index, name) in names.iter().enumerate() {
                    ranks.insert(name.as_str(), (chromosome.clone(), index));
                }
            }
            let candidates: Vec<&str> = pairs
                .iter()
                .filter(|(first, second)| first == gene || second == gene)
                .flat_map(|(first, second)| [first.as_str(), second.as_str()])
                .filter(|other| {
                    gene2genome.get(*other).map(String::as_str) == Some(genome_name.as_str())
                })
                .collect();
            if candidates.is_empty() {
                continue;
            }
            let mut chromosomes: HashSet<&str> = HashSet::new();
            for name in &candidates {
                if let Some((chromosome, _)) = ranks.get(*name) {
                    chromosomes.insert(chromosome.as_str());
                }
            }
            let Some(chromosome) = chromosomes.into_iter().min() else {
                continue;
            };
            let mut indices: Vec<usize> = candidates
                .iter()
                .filter_map(|name| {
                    ranks
                        .get(*name)
                        .filter(|(chrom, _)| chrom.as_str() == chromosome)
                        .map(|(_, index)| *index)
                })
                .collect();
            if indices.is_empty() {
                continue;
            }
            indices.sort_unstable();
            let names = &data.gff.order[chromosome];
            let low = indices[0].saturating_sub(flank.max(0) as usize);
            let high = (indices[indices.len() - 1] + flank.max(0) as usize)
                .min(names.len().saturating_sub(1));
            windows.push(Window {
                genome: genome_name.clone(),
                chromosome: chromosome.to_string(),
                names: names[low..=high].to_vec(),
            });
        }
        if windows.len() < 2 {
            continue;
        }
        blocks.push(Block {
            anchor: gene.clone(),
            windows,
        });
    }
    blocks
}

#[allow(clippy::too_many_arguments)]
fn render_blocks(
    genomes: &[GenomeData],
    pairs: &[(String, String)],
    blocks: &[Block],
    out_png: &Path,
) -> Result<usize, String> {
    let columns = blocks.len().min(2);
    let rows = (blocks.len() + columns - 1) / columns;
    let width = (7.5 * columns as f64 * DPI).round() as i32;
    let height = (3.2 * rows as f64 * DPI).round() as i32;
    let width_f = f64::from(width);
    let height_f = f64::from(height);
    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let left = 0.08 * width_f;
    let right = 0.98 * width_f;
    let top = 0.93 * height_f;
    let bottom = 0.04 * height_f;
    let wspace = 0.12;
    let hspace = 0.25;
    let axis_width =
        (right - left) / (columns as f64 + wspace * (columns.saturating_sub(1)) as f64);
    let axis_height = (top - bottom) / (rows as f64 + hspace * (rows.saturating_sub(1)) as f64);

    let mut drawn_links = 0usize;
    for (index, block) in blocks.iter().enumerate() {
        let row_index = index / columns;
        let column_index = index % columns;
        let axis_left = left + column_index as f64 * axis_width * (1.0 + wspace);
        let axis_top = top - row_index as f64 * axis_height * (1.0 + hspace);
        let data_width = block
            .windows
            .iter()
            .map(|window| window.names.len() as f64)
            .fold(0.0_f64, f64::max);
        let axis = Axis {
            left: axis_left,
            top: axis_top,
            width: axis_width,
            height: axis_height,
            xmin: -1.5,
            xmax: data_width - 0.4,
            ymin: block.windows.len() as f64 - 0.3,
            ymax: -1.1,
        };

        let mut positions: HashMap<String, (f64, f64)> = HashMap::new();
        for (row, window) in block.windows.iter().enumerate() {
            let Some(data) = find_genome(genomes, &window.genome) else {
                continue;
            };
            for (slot, name) in window.names.iter().enumerate() {
                positions.insert(name.clone(), (slot as f64, row as f64));
                let Some(gene) = data.gff.genes.get(name) else {
                    continue;
                };
                let is_anchor = name == &block.anchor;
                let color = if is_anchor { ANCHOR_COLOR } else { GENE_COLOR };
                draw_gene_arrow(
                    &context,
                    &axis,
                    slot as f64,
                    row as f64,
                    gene.strand == "-",
                    color,
                );
                draw_text_rotated(
                    &context,
                    name,
                    axis.x(slot as f64),
                    axis.y(row as f64 - 0.36),
                    4.5 * PT_TO_PX,
                    BLACK,
                    45.0,
                    TextAlign::Right,
                    TextVertical::Bottom,
                    false,
                );
            }
            draw_text_centered(
                &context,
                &format!("{} ({})", window.genome, window.chromosome),
                axis.x(-0.9),
                axis.y(row as f64),
                6.0 * PT_TO_PX,
                BLACK,
                TextAlign::Right,
            );
        }
        for (first, second) in pairs {
            let (Some((x1, y1)), Some((x2, y2))) = (
                positions.get(first).copied(),
                positions.get(second).copied(),
            ) else {
                continue;
            };
            if y1 == y2 {
                continue;
            }
            let color = if first == &block.anchor || second == &block.anchor {
                ANCHOR_LINK
            } else {
                OTHER_LINK
            };
            draw_arc3(
                &context,
                (axis.x(x1), axis.y(y1)),
                (axis.x(x2), axis.y(y2)),
                0.18,
                color,
                0.6,
                0.8 * PT_TO_PX,
            );
            drawn_links += 1;
        }
        draw_text_baseline(
            &context,
            &block.anchor,
            axis_left + axis_width / 2.0,
            axis_top - 6.0 * PT_TO_PX,
            9.0 * PT_TO_PX,
            BLACK,
            TextAlign::Center,
        );
    }
    save_png(&surface, out_png)?;
    Ok(drawn_links)
}

pub(crate) fn unlimited_synteny_plot(
    gxf_paths: &[String],
    collinear_paths: &[String],
    genes: &[String],
    out_png: &Path,
    flank: i64,
    max_panels: i64,
    log: &mut dyn FnMut(&str),
) -> Result<UnlimitedSyntenyStats, String> {
    if gxf_paths.is_empty() {
        return Err("Provide at least one simplified GFF.".to_string());
    }
    if collinear_paths.is_empty() {
        return Err("Provide at least one collinearity file.".to_string());
    }
    if genes.is_empty() {
        return Err("Provide at least one gene to draw.".to_string());
    }
    let mut genomes: Vec<GenomeData> = Vec::new();
    for path in gxf_paths {
        let name = genome_name(path);
        let gff = read_simplified_gff(Path::new(path))?;
        log(&format!("{PREFIX} {name}: {} genes", gff.genes.len()));
        if let Some(existing) = genomes.iter_mut().find(|genome| genome.name == name) {
            existing.gff = gff;
        } else {
            genomes.push(GenomeData { name, gff });
        }
    }
    let mut pairs = Vec::new();
    for path in collinear_paths {
        pairs.extend(read_collinear_pairs(Path::new(path))?);
    }
    log(&format!("{PREFIX} {} gene pair(s)", pairs.len()));
    let mut gene2genome = HashMap::new();
    for genome in &genomes {
        for gene in genome.gff.genes.keys() {
            gene2genome.insert(gene.clone(), genome.name.clone());
        }
    }
    let mut blocks = compute_blocks(&genomes, &pairs, genes, &gene2genome, flank, log);
    if blocks.is_empty() {
        return Err("No block could be drawn for the selected genes.".to_string());
    }
    let limit = max_panels.max(1) as usize;
    blocks.truncate(limit);
    let links = render_blocks(&genomes, &pairs, &blocks, out_png)?;
    log(&format!(
        "{PREFIX} {} panel(s), {links} link(s)",
        blocks.len()
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(UnlimitedSyntenyStats {
        out_path: out_png.display().to_string(),
        panels: blocks.len(),
        links,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Unlimited Synteny page is missing widget #{name}"))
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

fn read_textview(view: &gtk::TextView) -> String {
    let buffer = view.buffer();
    buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string()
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
    let gxf_entry = widget::<gtk::Entry>(builder, "gxf_entry")?;
    let gxf_btn = widget::<gtk::Button>(builder, "gxf_btn")?;
    let gxf_textview = widget::<gtk::TextView>(builder, "gxf_textview")?;
    let collinear_entry = widget::<gtk::Entry>(builder, "collinear_entry")?;
    let collinear_btn = widget::<gtk::Button>(builder, "collinear_btn")?;
    let collinear_textview = widget::<gtk::TextView>(builder, "collinear_textview")?;
    let genes_textview = widget::<gtk::TextView>(builder, "genes_textview")?;
    let flank_spin = widget::<gtk::SpinButton>(builder, "flank_spin")?;
    let max_spin = widget::<gtk::SpinButton>(builder, "max_spin")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &gxf_btn,
        &gxf_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Simplified GFF List",
    );
    super::file_chooser::bind_entry_chooser(
        &collinear_btn,
        &collinear_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Collinearity File List",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Synteny Figure",
    );
    for entry in [&gxf_entry, &collinear_entry, &output_entry] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let gxf_list = gxf_entry.text().trim().to_string();
        let gxf_text = read_textview(&gxf_textview);
        let gxf_paths = match read_file_list(&gxf_list, &gxf_text) {
            Ok(paths) => paths,
            Err(error) => {
                append_log(&log_textview, &format!("{PREFIX} Error: {error}"));
                return;
            }
        };
        let collinear_list = collinear_entry.text().trim().to_string();
        let collinear_text = read_textview(&collinear_textview);
        let collinear_paths = match read_file_list(&collinear_list, &collinear_text) {
            Ok(paths) => paths,
            Err(error) => {
                append_log(&log_textview, &format!("{PREFIX} Error: {error}"));
                return;
            }
        };
        let genes = read_gene_list(&read_textview(&genes_textview));
        if gxf_paths.is_empty() || collinear_paths.is_empty() || genes.is_empty() {
            append_log(
                &log_textview,
                &format!(
                    "{PREFIX} Error: provide GFFs, collinearity files and at least one gene."
                ),
            );
            return;
        }
        let output = resolve_png_output(
            Path::new(&gxf_paths[0]),
            &output_entry.text(),
            "UnlimitedSynteny.png",
        );
        let flank = flank_spin.value() as i64;
        let max_panels = max_spin.value() as i64;
        append_log(&log_textview, &format!("{PREFIX} Drawing ..."));
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                unlimited_synteny_plot(
                    &gxf_paths,
                    &collinear_paths,
                    &genes,
                    &output,
                    flank,
                    max_panels,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<UnlimitedSyntenyStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Unlimited Synteny Plot for MCScanX\nPanels: {}\nLinks: {}\nOutput: {}\n",
                            stats.panels, stats.links, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!(
                            "# Unlimited Synteny Plot for MCScanX\n\nError:\n{error}\n"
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
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-unlimited-synteny-{}-{}-{}",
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

    fn fixture(work: &Path) -> (String, String, String) {
        let genome_a = work.join("a.gff");
        fs::write(
            &genome_a,
            concat!(
                "chrA\tgA1\t100\t200\t+\n",
                "chrA\tgA2\t300\t400\t+\n",
                "chrA\tgA3\t500\t600\t+\n",
                "chrA\tgA4\t700\t800\t+\n",
                "chrA\tgA5\t900\t1000\t+\n"
            ),
        )
        .unwrap();
        let genome_b = work.join("b.gff");
        fs::write(
            &genome_b,
            concat!(
                "chrB\tgB1\t100\t200\t-\n",
                "chrB\tgB2\t300\t400\t-\n",
                "chrB\tgB3\t500\t600\t-\n",
                "chrB\tgB4\t700\t800\t-\n",
                "chrB\tgB5\t900\t1000\t-\n"
            ),
        )
        .unwrap();
        let pairs = work.join("collinear.tsv");
        fs::write(&pairs, "0-0\tgA2\tgB2\n0-1\tgA5\tgB5\n").unwrap();
        (
            genome_a.to_string_lossy().into_owned(),
            genome_b.to_string_lossy().into_owned(),
            pairs.to_string_lossy().into_owned(),
        )
    }

    #[test]
    fn renders_blocks_with_dimensions_and_links() {
        let work = temp_dir("render");
        let (genome_a, genome_b, pairs) = fixture(&work);
        let output = work.join("out.png");
        let mut logs = Vec::new();
        let stats = unlimited_synteny_plot(
            &[genome_a.clone(), genome_b.clone()],
            &[pairs.clone()],
            &["gA2".to_string(), "gA5".to_string()],
            &output,
            1,
            12,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.panels, 2);
        assert_eq!(stats.links, 2);
        assert_eq!(png_dimensions(&output), (2250, 480));
        assert!(logs.contains(&"[UnlimitedSynteny] a.gff: 5 genes".to_string()));
        assert!(logs.contains(&"[UnlimitedSynteny] b.gff: 5 genes".to_string()));
        assert!(logs.contains(&"[UnlimitedSynteny] 2 gene pair(s)".to_string()));
        assert!(logs.contains(&"[UnlimitedSynteny] 2 panel(s), 2 link(s)".to_string()));
        assert!(logs.contains(&format!("[UnlimitedSynteny] Wrote {}", output.display())));

        let single = work.join("single.png");
        let stats = unlimited_synteny_plot(
            &[genome_a.clone(), genome_b.clone()],
            &[pairs.clone()],
            &["gA2".to_string()],
            &single,
            1,
            12,
            &mut |_| {},
        )
        .unwrap();
        assert_eq!(stats.panels, 1);
        assert_eq!(stats.links, 1);
        assert_eq!(png_dimensions(&single), (1125, 480));

        let limited = work.join("limited.png");
        let stats = unlimited_synteny_plot(
            &[genome_a.clone(), genome_b.clone()],
            &[pairs.clone()],
            &["gA2".to_string(), "gA5".to_string()],
            &limited,
            1,
            1,
            &mut |_| {},
        )
        .unwrap();
        assert_eq!(stats.panels, 1);
        assert_eq!(png_dimensions(&limited), (1125, 480));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn handles_unknown_genes_and_validation_errors() {
        let work = temp_dir("errors");
        let (genome_a, genome_b, pairs) = fixture(&work);
        let output = work.join("out.png");
        let mut logs = Vec::new();
        let error = unlimited_synteny_plot(
            &[genome_a.clone(), genome_b.clone()],
            &[pairs.clone()],
            &["nope".to_string()],
            &output,
            1,
            12,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap_err();
        assert_eq!(error, "No block could be drawn for the selected genes.");
        assert!(logs.contains(&"[UnlimitedSynteny] Skipped unknown gene nope".to_string()));

        let mut logs = Vec::new();
        let error = unlimited_synteny_plot(
            &[genome_a.clone(), genome_b.clone()],
            &[pairs.clone()],
            &["gA1".to_string()],
            &output,
            1,
            12,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap_err();
        assert_eq!(error, "No block could be drawn for the selected genes.");
        assert!(logs.contains(&"[UnlimitedSynteny] No cross-genome block for gA1".to_string()));

        assert_eq!(
            unlimited_synteny_plot(
                &[],
                &[pairs.clone()],
                &["gA2".to_string()],
                &output,
                1,
                12,
                &mut |_| {}
            )
            .unwrap_err(),
            "Provide at least one simplified GFF."
        );
        assert_eq!(
            unlimited_synteny_plot(
                &[genome_a.clone()],
                &[],
                &["gA2".to_string()],
                &output,
                1,
                12,
                &mut |_| {}
            )
            .unwrap_err(),
            "Provide at least one collinearity file."
        );
        assert_eq!(
            unlimited_synteny_plot(
                &[genome_a.clone()],
                &[pairs.clone()],
                &[],
                &output,
                1,
                12,
                &mut |_| {}
            )
            .unwrap_err(),
            "Provide at least one gene to draw."
        );
        assert_eq!(
            unlimited_synteny_plot(
                &[work.join("missing.gff").to_string_lossy().into_owned()],
                &[pairs.clone()],
                &["gA2".to_string()],
                &output,
                1,
                12,
                &mut |_| {}
            )
            .unwrap_err(),
            format!(
                "Simplified GFF not found: {}",
                work.join("missing.gff").display()
            )
        );
        assert_eq!(
            unlimited_synteny_plot(
                &[genome_a.clone()],
                &[work.join("missing.col").to_string_lossy().into_owned()],
                &["gA2".to_string()],
                &output,
                1,
                12,
                &mut |_| {}
            )
            .unwrap_err(),
            format!(
                "Collinearity file not found: {}",
                work.join("missing.col").display()
            )
        );
        let _ = fs::remove_dir_all(work);
    }
}
