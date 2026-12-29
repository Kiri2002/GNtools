use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;
use std::sync::mpsc;

use gtk::cairo::{Context, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::biosequence_common::{
    TextAlign, draw_text_baseline, draw_text_centered, resolve_png_output,
};
use super::chromosome_common::{TextVertical, draw_text_rotated, save_png};
use super::synteny_common::{
    SimplifiedGff, draw_arc3, read_file_list, read_gene_pairs_optional, read_simplified_gff,
};

const PREFIX: &str = "[SyntenyPath]";
const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const LAYER_BLUE: (f64, f64, f64) = (53.0 / 255.0, 132.0 / 255.0, 228.0 / 255.0);
const LAYER_GREEN: (f64, f64, f64) = (38.0 / 255.0, 162.0 / 255.0, 105.0 / 255.0);
const GENE_EDGE: (f64, f64, f64) = (36.0 / 255.0, 31.0 / 255.0, 49.0 / 255.0);
const LINK_COLOR: (f64, f64, f64) = (119.0 / 255.0, 118.0 / 255.0, 123.0 / 255.0);

#[derive(Debug, Clone)]
pub(crate) struct SyntenyPathStats {
    pub(crate) out_path: String,
    pub(crate) layers: usize,
    pub(crate) links: usize,
}

#[derive(Debug, Clone)]
struct PathRegion {
    chromosome: String,
    genes: Vec<String>,
}

#[derive(Debug, Clone)]
struct Layer {
    name: String,
    regions: Vec<PathRegion>,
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

fn genome_name(path: &str) -> String {
    Path::new(path)
        .file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .unwrap_or_else(|| path.to_string())
}

fn read_pair_map(path: &str) -> Result<HashMap<String, HashSet<String>>, String> {
    let pairs = read_gene_pairs_optional(path)?;
    let mut mapping: HashMap<String, HashSet<String>> = HashMap::new();
    for (first, second) in pairs {
        mapping
            .entry(first.clone())
            .or_default()
            .insert(second.clone());
        mapping.entry(second).or_default().insert(first);
    }
    Ok(mapping)
}

fn genes_in_region(gff: &SimplifiedGff, chromosome: &str, start: f64, end: f64) -> Vec<String> {
    let mut selected = Vec::new();
    if let Some(names) = gff.order.get(chromosome) {
        for name in names {
            if let Some(gene) = gff.genes.get(name) {
                if gene.end >= start && gene.start <= end {
                    selected.push(name.clone());
                }
            }
        }
    }
    selected
}

fn parse_query(
    region: &str,
    gff: &SimplifiedGff,
    flank: i64,
) -> Result<(String, f64, f64), String> {
    let parts: Vec<&str> = region.split('#').filter(|part| !part.is_empty()).collect();
    if parts.len() == 3 {
        let (Ok(start), Ok(end)) = (parts[1].parse::<i64>(), parts[2].parse::<i64>()) else {
            return Err("Region coordinates must be integers.".to_string());
        };
        let (start, end) = if start > end {
            (end, start)
        } else {
            (start, end)
        };
        return Ok((parts[0].to_string(), start as f64, end as f64));
    }
    if parts.len() == 2 {
        let first = parts[0];
        let second = parts[1];
        let (Some(first_gene), Some(second_gene)) = (gff.genes.get(first), gff.genes.get(second))
        else {
            return Err("Both genes in the region must exist in GFF 1.".to_string());
        };
        if first_gene.chromosome != second_gene.chromosome {
            return Err("The two genes are not on the same chromosome.".to_string());
        }
        let start = first_gene.start.min(second_gene.start);
        let end = first_gene.end.max(second_gene.end);
        return Ok((first_gene.chromosome.clone(), start, end));
    }
    if parts.len() == 1 {
        let gene = parts[0];
        let Some(info) = gff.genes.get(gene) else {
            return Err(format!("Gene {gene} is not in GFF 1."));
        };
        let Some(names) = gff.order.get(&info.chromosome) else {
            return Err(format!("Gene {gene} is not in GFF 1."));
        };
        let Some(index) = names.iter().position(|name| name == gene) else {
            return Err(format!("Gene {gene} is not in GFF 1."));
        };
        let low = (index as i64 - flank.max(0)).max(0) as usize;
        let high = ((index as i64 + flank.max(0)) as usize).min(names.len() - 1);
        let start = gff
            .genes
            .get(&names[low])
            .map(|value| value.start)
            .unwrap_or(info.start);
        let end = gff
            .genes
            .get(&names[high])
            .map(|value| value.end)
            .unwrap_or(info.end);
        return Ok((info.chromosome.clone(), start, end));
    }
    Err("Set a region like chr#start#end or geneA#geneB or gene.".to_string())
}

#[allow(clippy::too_many_arguments)]
fn find_path(
    gxf_paths: &[String],
    pair_map: &HashMap<String, HashSet<String>>,
    region: &str,
    max_rank_dist: i64,
    min_block_size: i64,
    flank: i64,
    log: &mut dyn FnMut(&str),
) -> Result<Vec<Layer>, String> {
    let mut genomes = Vec::new();
    for path in gxf_paths {
        let gff = read_simplified_gff(Path::new(path))?;
        genomes.push((genome_name(path), gff));
    }
    if genomes.is_empty() {
        return Err("Provide at least one simplified GFF.".to_string());
    }
    let first = &genomes[0];
    let (chromosome, start, end) = parse_query(region, &first.1, flank)?;
    let mut layers = vec![Layer {
        name: first.0.clone(),
        regions: vec![PathRegion {
            chromosome: chromosome.clone(),
            genes: genes_in_region(&first.1, &chromosome, start, end),
        }],
    }];

    for index in 0..genomes.len() - 1 {
        let target = &genomes[index + 1];
        let mut partner_genes: HashSet<String> = HashSet::new();
        if let Some(current) = layers.last() {
            for region_data in &current.regions {
                for gene in &region_data.genes {
                    if let Some(partners) = pair_map.get(gene) {
                        for partner in partners {
                            if target.1.genes.contains_key(partner) {
                                partner_genes.insert(partner.clone());
                            }
                        }
                    }
                }
            }
        }
        if partner_genes.is_empty() {
            log(&format!("{PREFIX} No links to {}", target.0));
            break;
        }
        let mut by_chromosome: BTreeMap<String, Vec<String>> = BTreeMap::new();
        for gene in &partner_genes {
            if let Some(info) = target.1.genes.get(gene) {
                by_chromosome
                    .entry(info.chromosome.clone())
                    .or_default()
                    .push(gene.clone());
            }
        }
        let mut groups: Vec<(String, Vec<String>)> = Vec::new();
        for (chromosome_name, mut names) in by_chromosome {
            let Some(order) = target.1.order.get(&chromosome_name) else {
                continue;
            };
            let ranks: HashMap<&str, usize> = order
                .iter()
                .enumerate()
                .map(|(position, name)| (name.as_str(), position))
                .collect();
            names.retain(|name| ranks.contains_key(name.as_str()));
            names.sort_by_key(|name| ranks[name.as_str()]);
            if names.is_empty() {
                continue;
            }
            let mut group = vec![names[0].clone()];
            for gene in &names[1..] {
                let previous = group.last().map(String::as_str).unwrap_or("");
                let Some(previous_rank) = ranks.get(previous).copied() else {
                    continue;
                };
                let current_rank = ranks.get(gene.as_str()).copied().unwrap_or(previous_rank);
                if current_rank as i64 - previous_rank as i64 <= max_rank_dist {
                    group.push(gene.clone());
                } else {
                    groups.push((chromosome_name.clone(), std::mem::take(&mut group)));
                    group.push(gene.clone());
                }
            }
            groups.push((chromosome_name, group));
        }
        let minimum = min_block_size.max(1);
        let mut regions = Vec::new();
        for (chromosome_name, group) in groups {
            if (group.len() as i64) < minimum {
                continue;
            }
            let Some(order) = target.1.order.get(&chromosome_name) else {
                continue;
            };
            let ranks: HashMap<&str, usize> = order
                .iter()
                .enumerate()
                .map(|(position, name)| (name.as_str(), position))
                .collect();
            let mut ordered = group;
            ordered.sort_by_key(|name| ranks[name.as_str()]);
            regions.push(PathRegion {
                chromosome: chromosome_name,
                genes: ordered,
            });
        }
        if regions.is_empty() {
            log(&format!("{PREFIX} No block reached {}", target.0));
            break;
        }
        layers.push(Layer {
            name: target.0.clone(),
            regions,
        });
    }
    Ok(layers)
}

fn render_path(
    layers: &[Layer],
    pair_map: &HashMap<String, HashSet<String>>,
    out_png: &Path,
) -> Result<usize, String> {
    let layer_count = layers.len();
    let width = (12.0 * DPI).round() as i32;
    let height = ((1.6 * layer_count as f64 + 1.0) * DPI).round() as i32;
    let width_f = f64::from(width);
    let height_f = f64::from(height);
    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let mut positions: HashMap<(usize, String), (f64, f64)> = HashMap::new();
    for (row, layer) in layers.iter().enumerate() {
        let y = (layer_count - row - 1) as f64;
        let mut x_offset = 0.0;
        for region_data in &layer.regions {
            for (slot, gene) in region_data.genes.iter().enumerate() {
                positions.insert((row, gene.clone()), (x_offset + slot as f64, y));
            }
            x_offset += region_data.genes.len() as f64 + 2.0;
        }
    }
    let max_x = positions.values().map(|(x, _)| *x).fold(10.0_f64, f64::max);
    let axis = Axis {
        left: 0.10 * width_f,
        top: 0.92 * height_f,
        width: 0.88 * width_f,
        height: 0.84 * height_f,
        xmin: -5.5,
        xmax: max_x + 2.5,
        ymin: -1.0,
        ymax: layer_count as f64,
    };

    for (row, layer) in layers.iter().enumerate() {
        let y = (layer_count - row - 1) as f64;
        let color = if row % 2 == 0 {
            LAYER_BLUE
        } else {
            LAYER_GREEN
        };
        let mut x_offset = 0.0;
        for region_data in &layer.regions {
            for (slot, gene) in region_data.genes.iter().enumerate() {
                let x = x_offset + slot as f64;
                context.rectangle(
                    axis.x(x - 0.38),
                    axis.y(y + 0.14),
                    axis.x(x + 0.38) - axis.x(x - 0.38),
                    axis.y(y - 0.14) - axis.y(y + 0.14),
                );
                context.set_source_rgb(color.0, color.1, color.2);
                let _ = context.fill_preserve();
                context.set_source_rgb(GENE_EDGE.0, GENE_EDGE.1, GENE_EDGE.2);
                context.set_line_width(0.4 * PT_TO_PX);
                let _ = context.stroke();
                draw_text_rotated(
                    &context,
                    gene,
                    axis.x(x),
                    axis.y(y - 0.24),
                    6.0 * PT_TO_PX,
                    BLACK,
                    45.0,
                    TextAlign::Right,
                    TextVertical::Bottom,
                    false,
                );
            }
            x_offset += region_data.genes.len() as f64 + 2.0;
        }
        let mut chromosomes: Vec<&str> = layer
            .regions
            .iter()
            .map(|region| region.chromosome.as_str())
            .collect();
        chromosomes.sort_unstable();
        chromosomes.dedup();
        let line_height = 6.0 * PT_TO_PX;
        draw_text_centered(
            &context,
            &layer.name,
            axis.x(-0.8),
            axis.y(y) - line_height * 0.5,
            6.0 * PT_TO_PX,
            BLACK,
            TextAlign::Right,
        );
        draw_text_centered(
            &context,
            &format!("({})", chromosomes.join(", ")),
            axis.x(-0.8),
            axis.y(y) + line_height * 0.5,
            6.0 * PT_TO_PX,
            BLACK,
            TextAlign::Right,
        );
    }

    let mut drawn = 0usize;
    for row in 0..layer_count.saturating_sub(1) {
        for ((current_row, gene), (x1, y1)) in &positions {
            if *current_row != row {
                continue;
            }
            let Some(partners) = pair_map.get(gene) else {
                continue;
            };
            for partner in partners {
                let Some((x2, y2)) = positions.get(&(row + 1, partner.clone())) else {
                    continue;
                };
                draw_arc3(
                    &context,
                    (axis.x(*x1), axis.y(*y1)),
                    (axis.x(*x2), axis.y(*y2)),
                    0.15,
                    LINK_COLOR,
                    0.6,
                    0.7 * PT_TO_PX,
                );
                drawn += 1;
            }
        }
    }
    draw_text_baseline(
        &context,
        "Gene Block Evolutionary Path",
        (axis.left + axis.left + axis.width) / 2.0,
        axis.top - 10.0 * PT_TO_PX,
        10.0 * PT_TO_PX,
        BLACK,
        TextAlign::Center,
    );
    save_png(&surface, out_png)?;
    Ok(drawn)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn synteny_path_plot(
    gxf_paths: &[String],
    pair_path: &str,
    region: &str,
    out_png: &Path,
    max_rank_dist: i64,
    min_block_size: i64,
    flank: i64,
    log: &mut dyn FnMut(&str),
) -> Result<SyntenyPathStats, String> {
    let pair_map = read_pair_map(pair_path)?;
    let layers = find_path(
        gxf_paths,
        &pair_map,
        region,
        max_rank_dist,
        min_block_size,
        flank,
        log,
    )?;
    if layers.len() < 2 {
        return Err("No evolutionary path reached another genome.".to_string());
    }
    let links = render_path(&layers, &pair_map, out_png)?;
    log(&format!(
        "{PREFIX} {} layer(s), {links} link(s)",
        layers.len()
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(SyntenyPathStats {
        out_path: out_png.display().to_string(),
        layers: layers.len(),
        links,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Synteny Path page is missing widget #{name}"))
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
    let pairs_entry = widget::<gtk::Entry>(builder, "pairs_entry")?;
    let pairs_btn = widget::<gtk::Button>(builder, "pairs_btn")?;
    let region_entry = widget::<gtk::Entry>(builder, "region_entry")?;
    let rank_spin = widget::<gtk::SpinButton>(builder, "rank_spin")?;
    let block_spin = widget::<gtk::SpinButton>(builder, "block_spin")?;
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
        &pairs_btn,
        &pairs_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Gene Pair Table",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Path Figure",
    );
    for entry in [&gxf_entry, &pairs_entry, &output_entry] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let list_file = gxf_entry.text().trim().to_string();
        let list_text = read_textview(&gxf_textview);
        let gxf_paths = match read_file_list(&list_file, &list_text) {
            Ok(paths) => paths,
            Err(error) => {
                append_log(&log_textview, &format!("{PREFIX} Error: {error}"));
                return;
            }
        };
        let pairs = pairs_entry.text().trim().to_string();
        let region = region_entry.text().trim().to_string();
        if gxf_paths.len() < 2 || pairs.is_empty() || region.is_empty() {
            append_log(
                &log_textview,
                &format!(
                    "{PREFIX} Error: provide at least two GFFs, a gene pair table and a region."
                ),
            );
            return;
        }
        let output = resolve_png_output(
            Path::new(&gxf_paths[0]),
            &output_entry.text(),
            "SyntenyPath.png",
        );
        let max_rank_dist = rank_spin.value() as i64;
        let min_block_size = block_spin.value() as i64;
        append_log(&log_textview, &format!("{PREFIX} Tracing path ..."));
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                synteny_path_plot(
                    &gxf_paths,
                    &pairs,
                    &region,
                    &output,
                    max_rank_dist,
                    min_block_size,
                    5,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<SyntenyPathStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Find Gene Block Evolutionary Path by Gene Pairs\nLayers: {}\nLinks: {}\nOutput: {}\n",
                            stats.layers, stats.links, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!(
                            "# Find Gene Block Evolutionary Path by Gene Pairs\n\nError:\n{error}\n"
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
            "gntools-rs-synteny-path-{}-{}-{}",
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

    fn write_genome(work: &Path, name: &str, chromosome: &str, prefix: &str) -> String {
        let path = work.join(name);
        let mut content = String::new();
        for index in 1..=5 {
            content.push_str(&format!(
                "{chromosome}\t{prefix}{index}\t{}\t{}\t+\n",
                index * 100,
                index * 100 + 50
            ));
        }
        fs::write(&path, content).unwrap();
        path.to_string_lossy().into_owned()
    }

    fn pair_map(work: &Path, content: &str) -> (String, HashMap<String, HashSet<String>>) {
        let path = work.join("pairs.tsv");
        fs::write(&path, content).unwrap();
        let map = read_pair_map(&path.to_string_lossy()).unwrap();
        (path.to_string_lossy().into_owned(), map)
    }

    #[test]
    fn parses_region_queries_and_reports_errors() {
        let work = temp_dir("query");
        let genome = write_genome(&work, "a.gff", "chrA", "gA");
        let gff = read_simplified_gff(Path::new(&genome)).unwrap();
        assert_eq!(
            parse_query("chrA#200#600", &gff, 5).unwrap(),
            ("chrA".to_string(), 200.0, 600.0)
        );
        assert_eq!(
            parse_query("chrA#600#200", &gff, 5).unwrap(),
            ("chrA".to_string(), 200.0, 600.0)
        );
        assert_eq!(
            parse_query("gA1#gA3", &gff, 5).unwrap(),
            ("chrA".to_string(), 100.0, 350.0)
        );
        assert_eq!(
            parse_query("gA3", &gff, 1).unwrap(),
            ("chrA".to_string(), 200.0, 450.0)
        );
        assert_eq!(
            parse_query("chrA#bad#600", &gff, 5).unwrap_err(),
            "Region coordinates must be integers."
        );
        assert_eq!(
            parse_query("gA1#missing", &gff, 5).unwrap_err(),
            "Both genes in the region must exist in GFF 1."
        );
        assert_eq!(
            parse_query("missing", &gff, 5).unwrap_err(),
            "Gene missing is not in GFF 1."
        );
        assert_eq!(
            parse_query("a#b#c#d", &gff, 5).unwrap_err(),
            "Set a region like chr#start#end or geneA#geneB or gene."
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn walks_layers_with_rank_distance_and_block_size() {
        let work = temp_dir("walk");
        let genome_a = write_genome(&work, "a.gff", "chrA", "gA");
        let genome_b = write_genome(&work, "b.gff", "chrB", "gB");
        let genome_c = write_genome(&work, "c.gff", "chrC", "gC");
        let (_, map) = pair_map(
            &work,
            "gA1\tgB1\ngA2\tgB2\ngA3\tgB3\ngB1\tgC1\ngB2\tgC2\ngB3\tgC3\n",
        );
        let layers = find_path(
            &[genome_a.clone(), genome_b.clone(), genome_c.clone()],
            &map,
            "gA2",
            10,
            3,
            1,
            &mut |_| {},
        )
        .unwrap();
        assert_eq!(layers.len(), 3);
        assert_eq!(layers[0].regions[0].genes, vec!["gA1", "gA2", "gA3"]);
        assert_eq!(layers[1].regions.len(), 1);
        assert_eq!(layers[1].regions[0].genes, vec!["gB1", "gB2", "gB3"]);
        assert_eq!(layers[2].regions[0].genes, vec!["gC1", "gC2", "gC3"]);

        let mut logs = Vec::new();
        let layers = find_path(
            &[genome_a.clone(), genome_b.clone()],
            &map,
            "gA2",
            10,
            4,
            1,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(layers.len(), 1);
        assert!(logs.contains(&"[SyntenyPath] No block reached b.gff".to_string()));

        let (_, split_map) = pair_map(&work, "gA1\tgB1\ngA3\tgB3\n");
        let layers = find_path(
            &[genome_a.clone(), genome_b.clone()],
            &split_map,
            "gA2",
            1,
            1,
            1,
            &mut |_| {},
        )
        .unwrap();
        assert_eq!(layers.len(), 2);
        assert_eq!(layers[1].regions.len(), 2);
        assert_eq!(layers[1].regions[0].genes, vec!["gB1"]);
        assert_eq!(layers[1].regions[1].genes, vec!["gB3"]);

        let mut logs = Vec::new();
        let empty_map: HashMap<String, HashSet<String>> = HashMap::new();
        let layers = find_path(
            &[genome_a.clone(), genome_b.clone()],
            &empty_map,
            "gA2",
            10,
            1,
            1,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(layers.len(), 1);
        assert!(logs.contains(&"[SyntenyPath] No links to b.gff".to_string()));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn renders_path_with_dimensions_links_and_errors() {
        let work = temp_dir("render");
        let genome_a = write_genome(&work, "a.gff", "chrA", "gA");
        let genome_b = write_genome(&work, "b.gff", "chrB", "gB");
        let genome_c = write_genome(&work, "c.gff", "chrC", "gC");
        let (pairs, _) = pair_map(
            &work,
            "gA1\tgB1\ngA2\tgB2\ngA3\tgB3\ngB1\tgC1\ngB2\tgC2\ngB3\tgC3\n",
        );
        let output = work.join("out.png");
        let mut logs = Vec::new();
        let stats = synteny_path_plot(
            &[genome_a.clone(), genome_b.clone()],
            &pairs,
            "gA2",
            &output,
            10,
            3,
            5,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.layers, 2);
        assert_eq!(stats.links, 3);
        assert_eq!(png_dimensions(&output), (1800, 630));
        assert!(logs.contains(&"[SyntenyPath] 2 layer(s), 3 link(s)".to_string()));
        assert!(logs.contains(&format!("[SyntenyPath] Wrote {}", output.display())));

        let three_layers = work.join("three.png");
        let mut logs = Vec::new();
        let stats = synteny_path_plot(
            &[genome_a.clone(), genome_b.clone(), genome_c.clone()],
            &pairs,
            "gA2",
            &three_layers,
            10,
            3,
            5,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.layers, 3);
        assert_eq!(stats.links, 6);
        assert_eq!(png_dimensions(&three_layers), (1800, 870));
        assert!(logs.contains(&"[SyntenyPath] 3 layer(s), 6 link(s)".to_string()));

        let no_path_pairs = work.join("no-path.tsv");
        fs::write(&no_path_pairs, "gA1\tgB1\n").unwrap();
        assert_eq!(
            synteny_path_plot(
                &[genome_a.clone(), genome_b.clone()],
                &no_path_pairs.to_string_lossy(),
                "gA2",
                &output,
                10,
                3,
                5,
                &mut |_| {},
            )
            .unwrap_err(),
            "No evolutionary path reached another genome."
        );
        assert_eq!(
            synteny_path_plot(
                &[genome_a.clone()],
                &pairs,
                "gA2",
                &output,
                10,
                3,
                5,
                &mut |_| {},
            )
            .unwrap_err(),
            "No evolutionary path reached another genome."
        );
        assert_eq!(
            synteny_path_plot(
                &[genome_a.clone(), genome_b.clone()],
                &work.join("missing.tsv").to_string_lossy(),
                "gA2",
                &output,
                10,
                3,
                5,
                &mut |_| {},
            )
            .unwrap_err(),
            format!(
                "Gene pair file not found: {}",
                work.join("missing.tsv").display()
            )
        );
        assert_eq!(
            synteny_path_plot(
                &[work.join("missing.gff").to_string_lossy().into_owned()],
                &pairs,
                "gA2",
                &output,
                10,
                3,
                5,
                &mut |_| {},
            )
            .unwrap_err(),
            format!(
                "Simplified GFF not found: {}",
                work.join("missing.gff").display()
            )
        );
        assert_eq!(
            synteny_path_plot(
                &[genome_a.clone(), genome_b.clone()],
                &pairs,
                "chrA#bad#200",
                &output,
                10,
                3,
                5,
                &mut |_| {},
            )
            .unwrap_err(),
            "Region coordinates must be integers."
        );
        let _ = fs::remove_dir_all(work);
    }
}
