use std::collections::{HashMap, HashSet};
use std::path::Path;
use std::sync::mpsc;

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::biosequence_common::{
    TextAlign, draw_text_baseline, draw_text_centered, measure_text, resolve_png_output,
};
use super::chromosome_common::{TextVertical, draw_text_rotated, parse_color, read_text, save_png};

const PREFIX: &str = "[GeneDotplot]";
const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const GRID_COLOR: (f64, f64, f64) = (222.0 / 255.0, 221.0 / 255.0, 218.0 / 255.0);
const MISSING_COLOR: (f64, f64, f64) = (94.0 / 255.0, 92.0 / 255.0, 100.0 / 255.0);
const DEFAULT_HIGHLIGHT: &str = "#ff0000";
const DEFAULT_HIGH_COLOR: &str = "#97173d";
const DEFAULT_MID_COLOR: &str = "#fdf5b8";
const DEFAULT_LOW_COLOR: &str = "#0000ff";

#[derive(Debug, Clone)]
struct GeneInfo {
    chromosome: String,
    start: i64,
}

#[derive(Debug, Clone)]
struct GeneTable {
    chromosomes: Vec<String>,
    genes: HashMap<String, GeneInfo>,
}

#[derive(Debug, Clone)]
struct Layout {
    order: Vec<String>,
    chromosomes: HashMap<String, Vec<String>>,
}

#[derive(Debug, Clone)]
pub(crate) struct GeneDotplotStats {
    pub(crate) out_path: String,
    pub(crate) pairs: usize,
    pub(crate) x_total: i64,
    pub(crate) y_total: i64,
}

fn read_gene_table(path: &Path) -> Result<GeneTable, String> {
    let content = read_text(path)?;
    let mut chromosomes = Vec::new();
    let mut seen_chromosomes = HashSet::new();
    let mut genes = HashMap::new();
    for line in content.lines() {
        let line = line.trim_end_matches(['\r', '\n']);
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 4 {
            continue;
        }
        let Ok(start) = columns[2].trim().parse::<i64>() else {
            continue;
        };
        let name = columns[1].to_string();
        if genes.contains_key(&name) {
            continue;
        }
        let chromosome = columns[0].to_string();
        genes.insert(
            name,
            GeneInfo {
                chromosome: chromosome.clone(),
                start,
            },
        );
        if seen_chromosomes.insert(chromosome.clone()) {
            chromosomes.push(chromosome);
        }
    }
    if genes.is_empty() {
        return Err("The gene table has no usable four-column rows.".to_string());
    }
    Ok(GeneTable { chromosomes, genes })
}

fn read_layout(path: &str, chromosomes: &[String]) -> Result<Layout, String> {
    if path.is_empty() {
        let mut layout = HashMap::new();
        layout.insert("Genome".to_string(), chromosomes.to_vec());
        return Ok(Layout {
            order: vec!["Genome".to_string()],
            chromosomes: layout,
        });
    }
    let content = read_text(Path::new(path))?;
    let mut order = Vec::new();
    let mut layout: HashMap<String, Vec<String>> = HashMap::new();
    for line in content.lines() {
        let line = line.trim_end_matches(['\r', '\n']);
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let Some((genome, names)) = line.split_once(':') else {
            continue;
        };
        let genome = genome.trim().to_string();
        if !layout.contains_key(&genome) {
            order.push(genome.clone());
        }
        layout.insert(
            genome,
            names.split_whitespace().map(str::to_string).collect(),
        );
    }
    if layout.is_empty() {
        return Err("The chromosome layout file has no 'genome: chr ...' lines.".to_string());
    }
    Ok(Layout {
        order,
        chromosomes: layout,
    })
}

fn assign_ranks(
    layout_chromosomes: &[String],
    genes: &HashMap<String, GeneInfo>,
) -> (HashMap<String, i64>, Vec<(String, i64)>) {
    let mut positions = HashMap::new();
    let mut chromosome_bounds = Vec::new();
    let mut current = 1_i64;
    for chromosome in layout_chromosomes {
        let mut members: Vec<(i64, String)> = genes
            .iter()
            .filter(|(_, info)| &info.chromosome == chromosome)
            .map(|(name, info)| (info.start, name.clone()))
            .collect();
        if members.is_empty() {
            continue;
        }
        members.sort();
        for (_, name) in members {
            positions.insert(name, current);
            current += 1;
        }
        chromosome_bounds.push((chromosome.clone(), current));
    }
    (positions, chromosome_bounds)
}

fn read_highlights(path: &str) -> Result<HashMap<String, String>, String> {
    let content = read_text(Path::new(path))?;
    let mut highlights = HashMap::new();
    for line in content.lines() {
        let line = line.trim_end_matches(['\r', '\n']);
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        let mut color = columns
            .get(1)
            .filter(|value| !value.is_empty())
            .map(|value| (*value).to_string())
            .unwrap_or_else(|| DEFAULT_HIGHLIGHT.to_string());
        if !color.starts_with('#') {
            color = format!("#{color}");
        }
        if let Some(name) = columns.first() {
            highlights.insert((*name).to_string(), color);
        }
    }
    Ok(highlights)
}

fn read_pairs(
    path: &Path,
    value_column: i64,
) -> Result<Vec<(String, String, Option<f64>)>, String> {
    let content = read_text(path)?;
    let mut pairs = Vec::new();
    let mut seen = HashSet::new();
    for line in content.lines() {
        let line = line.trim_end_matches(['\r', '\n']);
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 2 {
            continue;
        }
        let first = columns[0].to_string();
        let second = columns[1].to_string();
        let key = if first <= second {
            (first.clone(), second.clone())
        } else {
            (second.clone(), first.clone())
        };
        if !seen.insert(key) {
            continue;
        }
        let value = if value_column >= 0 && columns.len() > value_column as usize {
            columns[value_column as usize].trim().parse::<f64>().ok()
        } else {
            None
        };
        pairs.push((first, second, value));
    }
    Ok(pairs)
}

#[allow(clippy::too_many_arguments)]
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

fn rotated_extent(context: &Context, value: &str, size: f64, angle_degrees: f64) -> f64 {
    let metrics = measure_text(context, value, size);
    let radians = angle_degrees.to_radians();
    metrics.width * radians.sin().abs() + metrics.height * radians.cos().abs()
}

#[allow(clippy::too_many_arguments)]
fn render_gene_dotplot(
    y_genome: &str,
    x_genome: &str,
    y_positions: &HashMap<String, i64>,
    y_bounds: &[(String, i64)],
    x_positions: &HashMap<String, i64>,
    x_bounds: &[(String, i64)],
    highlights: &HashMap<String, String>,
    pairs: &[(String, String, Option<f64>)],
    point_size: f64,
    mirror: bool,
    high_threshold: f64,
    mid_threshold: f64,
    high_rgb: (f64, f64, f64),
    mid_rgb: (f64, f64, f64),
    low_rgb: (f64, f64, f64),
    title: &str,
    out_png: &Path,
) -> Result<usize, String> {
    if x_bounds.is_empty() || y_bounds.is_empty() {
        return Err("No genes from the pair file map onto the layout.".to_string());
    }
    let x_total = x_bounds.iter().map(|(_, bound)| *bound).max().unwrap_or(0);
    let y_total = y_bounds.iter().map(|(_, bound)| *bound).max().unwrap_or(0);
    let width_in = 8.0_f64;
    let height_in = width_in * y_total as f64 / x_total.max(1) as f64 + 1.5;
    let width = (width_in * DPI).round() as i32;
    let height = (height_in * DPI).round() as i32;

    let title_size = 12.0 * PT_TO_PX;
    let axis_label_size = 10.0 * PT_TO_PX;
    let chromosome_label_size = 7.0 * PT_TO_PX;
    let highlight_label_size = 6.0 * PT_TO_PX;
    let figure_pad = 0.15 * DPI;
    let title_pad = 6.0 * PT_TO_PX;
    let label_pad = 4.0 * PT_TO_PX;

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_metrics = (!title.is_empty()).then(|| measure_text(&scratch, title, title_size));
    let title_height = match &title_metrics {
        Some(metrics) => (-metrics.y_bearing).max(metrics.height),
        None => 0.0,
    };
    let x_label_metrics = measure_text(
        &scratch,
        &format!("{x_genome} (gene rank)"),
        axis_label_size,
    );
    let y_label_metrics = measure_text(
        &scratch,
        &format!("{y_genome} (gene rank)"),
        axis_label_size,
    );
    let max_x_chrom_extent = x_bounds
        .iter()
        .map(|(name, _)| rotated_extent(&scratch, name, chromosome_label_size, 30.0))
        .fold(0.0_f64, f64::max);
    let max_y_chrom_width = y_bounds
        .iter()
        .map(|(name, _)| measure_text(&scratch, name, chromosome_label_size).width)
        .fold(0.0_f64, f64::max);
    let max_x_highlight_extent = highlights
        .iter()
        .filter(|(name, _)| x_positions.contains_key(*name))
        .map(|(name, _)| rotated_extent(&scratch, name, highlight_label_size, 30.0))
        .fold(0.0_f64, f64::max);
    let max_y_highlight_width = highlights
        .iter()
        .filter(|(name, _)| y_positions.contains_key(*name))
        .map(|(name, _)| measure_text(&scratch, name, highlight_label_size).width)
        .fold(0.0_f64, f64::max);
    drop(scratch);
    drop(scratch_surface);

    let top_margin = figure_pad + title_height + title_pad + max_x_highlight_extent + label_pad;
    let right_margin = figure_pad + max_y_highlight_width + label_pad;
    let bottom_margin =
        figure_pad + x_label_metrics.height + label_pad + max_x_chrom_extent + label_pad;
    let left_margin =
        figure_pad + y_label_metrics.height + label_pad + max_y_chrom_width + label_pad;
    let width_f = f64::from(width);
    let height_f = f64::from(height);
    let plot_left = left_margin;
    let plot_right = width_f - right_margin;
    let plot_top = top_margin;
    let plot_bottom = height_f - bottom_margin;
    if plot_right <= plot_left || plot_bottom <= plot_top {
        return Err("Figure margins leave no room for the gene dotplot.".to_string());
    }
    let plot_width = plot_right - plot_left;
    let plot_height = plot_bottom - plot_top;
    let x_max = x_total as f64 + 1.0;
    let y_max = y_total as f64 + 1.0;
    let map_x = |value: f64| plot_left + value / x_max * plot_width;
    let map_y = |value: f64| plot_bottom - value / y_max * plot_height;

    let plotted = pairs
        .iter()
        .filter(|(first, second, _)| {
            (x_positions.contains_key(first) && y_positions.contains_key(second))
                || (x_positions.contains_key(second) && y_positions.contains_key(first))
        })
        .count();
    if plotted == 0 {
        return Err("None of the gene pairs matched the gene table.".to_string());
    }

    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let _ = context.save();
    context.rectangle(plot_left, plot_top, plot_width, plot_height);
    context.clip();
    context.set_source_rgb(GRID_COLOR.0, GRID_COLOR.1, GRID_COLOR.2);
    context.set_line_width(0.6 * PT_TO_PX);
    for (_, bound) in y_bounds {
        let y = map_y(*bound as f64);
        context.move_to(plot_left, y);
        context.line_to(plot_right, y);
        let _ = context.stroke();
    }
    for (_, bound) in x_bounds {
        let x = map_x(*bound as f64);
        context.move_to(x, plot_bottom);
        context.line_to(x, plot_top);
        let _ = context.stroke();
    }
    for (gene, color) in highlights {
        let color = parse_color(color).unwrap_or((MID_RAW.0, MID_RAW.1, MID_RAW.2));
        if let Some(position) = x_positions.get(gene) {
            let x = map_x(*position as f64);
            context.set_source_rgba(color.0, color.1, color.2, 0.8);
            context.set_line_width(0.7 * PT_TO_PX);
            context.move_to(x, plot_bottom);
            context.line_to(x, plot_top);
            let _ = context.stroke();
        }
        if let Some(position) = y_positions.get(gene) {
            let y = map_y(*position as f64);
            context.set_source_rgba(color.0, color.1, color.2, 0.8);
            context.set_line_width(0.7 * PT_TO_PX);
            context.move_to(plot_left, y);
            context.line_to(plot_right, y);
            let _ = context.stroke();
        }
    }
    let radius = (point_size.max(0.0).sqrt() / 2.0 * PT_TO_PX).max(0.5);
    for (first, second, value) in pairs {
        let (x, y) = if let (Some(x), Some(y)) = (x_positions.get(first), y_positions.get(second)) {
            (*x, *y)
        } else if let (Some(x), Some(y)) = (x_positions.get(second), y_positions.get(first)) {
            (*x, *y)
        } else {
            continue;
        };
        let color = match value {
            None => MISSING_COLOR,
            Some(value) if *value >= high_threshold => high_rgb,
            Some(value) if *value >= mid_threshold => mid_rgb,
            Some(_) => low_rgb,
        };
        context.set_source_rgb(color.0, color.1, color.2);
        let px = map_x(x as f64);
        let py = map_y(y as f64);
        context.arc(px, py, radius, 0.0, std::f64::consts::TAU);
        let _ = context.fill();
        if mirror {
            let mx = map_x(y as f64);
            let my = map_y(x as f64);
            context.arc(mx, my, radius, 0.0, std::f64::consts::TAU);
            let _ = context.fill();
        }
    }
    let _ = context.restore();

    for (gene, color) in highlights {
        let color = parse_color(color).unwrap_or((MID_RAW.0, MID_RAW.1, MID_RAW.2));
        if let Some(position) = x_positions.get(gene) {
            let extent = rotated_extent(&context, gene, highlight_label_size, 30.0);
            draw_rotated_top(
                &context,
                gene,
                map_x(*position as f64),
                plot_top - label_pad - extent,
                highlight_label_size,
                color,
                30.0,
                TextAlign::Right,
            );
        }
        if let Some(position) = y_positions.get(gene) {
            draw_text_centered(
                &context,
                gene,
                plot_right + label_pad,
                map_y(*position as f64),
                highlight_label_size,
                color,
                TextAlign::Left,
            );
        }
    }
    let mut previous = 0_i64;
    for (chromosome, bound) in x_bounds {
        let start = previous + 1;
        previous = *bound;
        let center = (start + *bound - 1) as f64 / 2.0;
        draw_rotated_top(
            &context,
            chromosome,
            map_x(center),
            plot_bottom + label_pad,
            chromosome_label_size,
            BLACK,
            30.0,
            TextAlign::Right,
        );
    }
    let mut previous = 0_i64;
    for (chromosome, bound) in y_bounds {
        let start = previous + 1;
        previous = *bound;
        let center = (start + *bound - 1) as f64 / 2.0;
        draw_text_centered(
            &context,
            chromosome,
            plot_left - label_pad,
            map_y(center),
            chromosome_label_size,
            BLACK,
            TextAlign::Right,
        );
    }
    let plot_center_x = (plot_left + plot_right) / 2.0;
    draw_text_baseline(
        &context,
        &format!("{x_genome} (gene rank)"),
        plot_center_x,
        height_f - figure_pad,
        axis_label_size,
        BLACK,
        TextAlign::Center,
    );
    draw_text_rotated(
        &context,
        &format!("{y_genome} (gene rank)"),
        figure_pad + y_label_metrics.height / 2.0,
        (plot_top + plot_bottom) / 2.0,
        axis_label_size,
        BLACK,
        90.0,
        TextAlign::Center,
        TextVertical::Center,
        false,
    );
    if let Some(metrics) = &title_metrics {
        draw_text_baseline(
            &context,
            title,
            plot_center_x,
            figure_pad - metrics.y_bearing,
            title_size,
            BLACK,
            TextAlign::Center,
        );
    }
    save_png(&surface, out_png)?;
    Ok(plotted)
}

// A fallback colour used only when a highlight colour cannot be parsed.
const MID_RAW: (f64, f64, f64) = (253.0 / 255.0, 245.0 / 255.0, 184.0 / 255.0);

#[allow(clippy::too_many_arguments)]
pub(crate) fn gene_dotplot(
    gene_table: &Path,
    pair_file: &Path,
    out_png: &Path,
    layout_file: &str,
    highlight_file: &str,
    point_size: f64,
    mirror: bool,
    value_column: i64,
    high_threshold: f64,
    mid_threshold: f64,
    high_color: &str,
    mid_color: &str,
    low_color: &str,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<GeneDotplotStats, String> {
    for (path, label) in [(gene_table, "gene table"), (pair_file, "gene pair file")] {
        if path.as_os_str().is_empty() || !path.is_file() {
            return Err(format!("The {label} was not found: {}", path.display()));
        }
    }
    let table = read_gene_table(gene_table)?;
    let layout = read_layout(layout_file, &table.chromosomes)?;
    let genomes = &layout.order;
    let y_genome = genomes[0].clone();
    let x_genome = genomes.get(1).cloned().unwrap_or_else(|| y_genome.clone());
    let y_layout = layout
        .chromosomes
        .get(&y_genome)
        .cloned()
        .unwrap_or_else(|| table.chromosomes.clone());
    let x_layout = layout
        .chromosomes
        .get(&x_genome)
        .cloned()
        .unwrap_or_else(|| table.chromosomes.clone());
    let (y_positions, y_bounds) = assign_ranks(&y_layout, &table.genes);
    let (x_positions, x_bounds) = assign_ranks(&x_layout, &table.genes);

    let mut highlights = HashMap::new();
    if !highlight_file.is_empty() {
        if !Path::new(highlight_file).is_file() {
            return Err(format!(
                "The highlight gene file was not found: {highlight_file}"
            ));
        }
        highlights = read_highlights(highlight_file)?;
    }
    let pairs = read_pairs(pair_file, value_column)?;
    if x_bounds.is_empty() || y_bounds.is_empty() {
        return Err("No genes from the pair file map onto the layout.".to_string());
    }
    let high_rgb = parse_color(high_color).unwrap_or((MID_RAW.0, MID_RAW.1, MID_RAW.2));
    let mid_rgb = parse_color(mid_color).unwrap_or((MID_RAW.0, MID_RAW.1, MID_RAW.2));
    let low_rgb = parse_color(low_color).unwrap_or((MID_RAW.0, MID_RAW.1, MID_RAW.2));
    let plotted = render_gene_dotplot(
        &y_genome,
        &x_genome,
        &y_positions,
        &y_bounds,
        &x_positions,
        &x_bounds,
        &highlights,
        &pairs,
        point_size,
        mirror,
        high_threshold,
        mid_threshold,
        high_rgb,
        mid_rgb,
        low_rgb,
        title,
        out_png,
    )?;
    log(&format!("{PREFIX} {plotted} pair(s) plotted"));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    let x_total = x_bounds.iter().map(|(_, bound)| *bound).max().unwrap_or(0);
    let y_total = y_bounds.iter().map(|(_, bound)| *bound).max().unwrap_or(0);
    Ok(GeneDotplotStats {
        out_path: out_png.display().to_string(),
        pairs: plotted,
        x_total,
        y_total,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Gene Dotplot page is missing widget #{name}"))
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
    let pairs_entry = widget::<gtk::Entry>(builder, "pairs_entry")?;
    let pairs_btn = widget::<gtk::Button>(builder, "pairs_btn")?;
    let layout_entry = widget::<gtk::Entry>(builder, "layout_entry")?;
    let layout_btn = widget::<gtk::Button>(builder, "layout_btn")?;
    let highlight_entry = widget::<gtk::Entry>(builder, "highlight_entry")?;
    let highlight_btn = widget::<gtk::Button>(builder, "highlight_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let point_spin = widget::<gtk::SpinButton>(builder, "point_spin")?;
    let column_spin = widget::<gtk::SpinButton>(builder, "column_spin")?;
    let high_spin = widget::<gtk::SpinButton>(builder, "high_spin")?;
    let mid_spin = widget::<gtk::SpinButton>(builder, "mid_spin")?;
    let mirror_check = widget::<gtk::CheckButton>(builder, "mirror_check")?;
    let title_entry = widget::<gtk::Entry>(builder, "title_entry")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &genes_btn,
        &genes_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Gene Table",
    );
    super::file_chooser::bind_entry_chooser(
        &pairs_btn,
        &pairs_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Gene Pair File",
    );
    super::file_chooser::bind_entry_chooser(
        &layout_btn,
        &layout_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Chromosome Layout",
    );
    super::file_chooser::bind_entry_chooser(
        &highlight_btn,
        &highlight_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Highlight Gene List",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Dotplot Figure",
    );
    for entry in [
        &genes_entry,
        &pairs_entry,
        &layout_entry,
        &highlight_entry,
        &output_entry,
    ] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let genes = genes_entry.text().trim().to_string();
        let pairs = pairs_entry.text().trim().to_string();
        if genes.is_empty() || !Path::new(&genes).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the gene table."),
            );
            return;
        }
        if pairs.is_empty() || !Path::new(&pairs).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the gene pair file."),
            );
            return;
        }
        let layout = layout_entry.text().trim().to_string();
        if !layout.is_empty() && !Path::new(&layout).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: layout file not found."),
            );
            return;
        }
        let highlight = highlight_entry.text().trim().to_string();
        if !highlight.is_empty() && !Path::new(&highlight).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: highlight gene file not found."),
            );
            return;
        }
        let output = resolve_png_output(
            Path::new(&genes),
            &output_entry.text(),
            "GenomeGeneDotplot.png",
        );
        let point_size = point_spin.value();
        let value_column = column_spin.value().round() as i64;
        let high_threshold = high_spin.value();
        let mid_threshold = mid_spin.value();
        let mirror = mirror_check.is_active();
        let title = title_entry.text().trim().to_string();
        append_log(
            &log_textview,
            &format!("{PREFIX} Drawing ..."),
        );
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                gene_dotplot(
                    Path::new(&genes),
                    Path::new(&pairs),
                    &output,
                    &layout,
                    &highlight,
                    point_size,
                    mirror,
                    value_column,
                    high_threshold,
                    mid_threshold,
                    DEFAULT_HIGH_COLOR,
                    DEFAULT_MID_COLOR,
                    DEFAULT_LOW_COLOR,
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<GeneDotplotStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Genome Gene Dotplot\nGene pairs: {}\nGenome X genes: {}\nGenome Y genes: {}\nOutput: {}\n",
                            stats.pairs, stats.x_total, stats.y_total, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Genome Gene Dotplot\n\nError:\n{error}\n"),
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

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-gene-dotplot-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, AtomicOrdering::Relaxed),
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
    fn parses_gene_tables_layouts_highlights_and_pairs() {
        let work = temp_dir("parse");
        let genes = work.join("genes.tsv");
        fs::write(
            &genes,
            concat!(
                "# comment\n",
                "chr1\tg1\t100\t200\n",
                "chr1\tg1\t150\t250\n",
                "chr1\tg2\t300\t400\n",
                "chr2\tg3\t50\t100\n",
                "bad\tline\n",
                "chr3\tg4\tnotnum\t5\n"
            ),
        )
        .unwrap();
        let table = read_gene_table(&genes).unwrap();
        assert_eq!(table.chromosomes, vec!["chr1", "chr2"]);
        assert_eq!(table.genes.len(), 3);
        assert_eq!(table.genes["g1"].start, 100);
        assert_eq!(table.genes["g3"].chromosome, "chr2");

        let layout_path = work.join("layout.txt");
        fs::write(
            &layout_path,
            concat!(
                "# comment\n",
                "A: chr1 chr2\n",
                "B : chr1 chr2\n",
                "invalid line\n"
            ),
        )
        .unwrap();
        let layout = read_layout(&layout_path.to_string_lossy(), &table.chromosomes).unwrap();
        assert_eq!(layout.order, vec!["A", "B"]);
        assert_eq!(layout.chromosomes["A"], vec!["chr1", "chr2"]);
        assert_eq!(layout.chromosomes["B"], vec!["chr1", "chr2"]);

        let default_layout = read_layout("", &table.chromosomes).unwrap();
        assert_eq!(default_layout.order, vec!["Genome"]);
        assert_eq!(default_layout.chromosomes["Genome"], vec!["chr1", "chr2"]);

        let highlight_path = work.join("highlight.tsv");
        fs::write(&highlight_path, "g1\tff0000\ng2\n# skip\t000000\ng3\t\n").unwrap();
        let highlights = read_highlights(&highlight_path.to_string_lossy()).unwrap();
        assert_eq!(highlights["g1"], "#ff0000");
        assert_eq!(highlights["g2"], "#ff0000");
        assert_eq!(highlights["g3"], "#ff0000");

        let pairs_path = work.join("pairs.tsv");
        fs::write(
            &pairs_path,
            concat!(
                "# comment\n",
                "g1\tg3\t0\t0.99\n",
                "g3\tg1\t0\t0.5\n",
                "g2\tg4\t0\t0.8\n",
                "g3\tg4\t0\tbad\n",
                "short\n"
            ),
        )
        .unwrap();
        let pairs = read_pairs(&pairs_path, 3).unwrap();
        assert_eq!(pairs.len(), 3);
        assert_eq!(pairs[0], ("g1".to_string(), "g3".to_string(), Some(0.99)));
        assert_eq!(pairs[1], ("g2".to_string(), "g4".to_string(), Some(0.8)));
        assert_eq!(pairs[2], ("g3".to_string(), "g4".to_string(), None));

        let (positions, bounds) = assign_ranks(&table.chromosomes, &table.genes);
        assert_eq!(positions["g1"], 1);
        assert_eq!(positions["g2"], 2);
        assert_eq!(positions["g3"], 3);
        assert_eq!(
            bounds,
            vec![("chr1".to_string(), 3), ("chr2".to_string(), 4)]
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn renders_a_gene_dotplot_and_returns_stats() {
        let work = temp_dir("render");
        let genes = work.join("genes.tsv");
        fs::write(
            &genes,
            concat!(
                "chr1\tg1\t100\t200\n",
                "chr1\tg2\t300\t400\n",
                "chr2\tg3\t50\t100\n",
                "chr2\tg4\t150\t250\n"
            ),
        )
        .unwrap();
        let pairs = work.join("pairs.tsv");
        fs::write(&pairs, concat!("g1\tg3\t0.99\ng2\tg4\t0.8\n",)).unwrap();
        let highlight = work.join("highlight.tsv");
        fs::write(&highlight, "g1\t#ff0000\n").unwrap();
        let output = work.join("dotplot.png");
        let mut logs = Vec::new();
        let stats = gene_dotplot(
            &genes,
            &pairs,
            &output,
            "",
            &highlight.to_string_lossy(),
            4.0,
            true,
            2,
            0.95,
            0.75,
            DEFAULT_HIGH_COLOR,
            DEFAULT_MID_COLOR,
            DEFAULT_LOW_COLOR,
            "Genome Gene Dotplot",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.pairs, 2);
        assert_eq!(stats.x_total, 5);
        assert_eq!(stats.y_total, 5);
        assert_eq!(stats.out_path, output.display().to_string());
        assert_eq!(png_dimensions(&output), (1200, 1425));
        assert!(logs.contains(&"[GeneDotplot] 2 pair(s) plotted".to_string()));
        assert!(logs.contains(&format!("[GeneDotplot] Wrote {}", output.display())));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn reports_gene_dotplot_errors() {
        let work = temp_dir("errors");
        let genes = work.join("genes.tsv");
        let pairs = work.join("pairs.tsv");
        let output = work.join("out.png");
        let missing = work.join("missing.tsv");
        let mut log = |_message: &str| {};
        assert_eq!(
            gene_dotplot(
                &missing,
                &pairs,
                &output,
                "",
                "",
                4.0,
                false,
                10,
                0.95,
                0.75,
                DEFAULT_HIGH_COLOR,
                DEFAULT_MID_COLOR,
                DEFAULT_LOW_COLOR,
                "",
                &mut log,
            )
            .unwrap_err(),
            format!("The gene table was not found: {}", missing.display())
        );
        fs::write(&genes, "chr1\tg1\t100\t200\n").unwrap();
        assert_eq!(
            gene_dotplot(
                &genes,
                &missing,
                &output,
                "",
                "",
                4.0,
                false,
                10,
                0.95,
                0.75,
                DEFAULT_HIGH_COLOR,
                DEFAULT_MID_COLOR,
                DEFAULT_LOW_COLOR,
                "",
                &mut log,
            )
            .unwrap_err(),
            format!("The gene pair file was not found: {}", missing.display())
        );
        fs::write(&pairs, "g1\tg1\t0.9\n").unwrap();
        assert_eq!(
            gene_dotplot(
                &genes,
                &pairs,
                &output,
                "",
                &missing.to_string_lossy(),
                4.0,
                false,
                10,
                0.95,
                0.75,
                DEFAULT_HIGH_COLOR,
                DEFAULT_MID_COLOR,
                DEFAULT_LOW_COLOR,
                "",
                &mut log,
            )
            .unwrap_err(),
            format!(
                "The highlight gene file was not found: {}",
                missing.display()
            )
        );
        let empty_genes = work.join("empty.tsv");
        fs::write(&empty_genes, "bad\trow\n").unwrap();
        assert_eq!(
            gene_dotplot(
                &empty_genes,
                &pairs,
                &output,
                "",
                "",
                4.0,
                false,
                10,
                0.95,
                0.75,
                DEFAULT_HIGH_COLOR,
                DEFAULT_MID_COLOR,
                DEFAULT_LOW_COLOR,
                "",
                &mut log,
            )
            .unwrap_err(),
            "The gene table has no usable four-column rows."
        );
        let bad_layout = work.join("layout.txt");
        fs::write(&bad_layout, "invalid\n").unwrap();
        assert_eq!(
            gene_dotplot(
                &genes,
                &pairs,
                &output,
                &bad_layout.to_string_lossy(),
                "",
                4.0,
                false,
                10,
                0.95,
                0.75,
                DEFAULT_HIGH_COLOR,
                DEFAULT_MID_COLOR,
                DEFAULT_LOW_COLOR,
                "",
                &mut log,
            )
            .unwrap_err(),
            "The chromosome layout file has no 'genome: chr ...' lines."
        );
        let unknown_pairs = work.join("unknown.tsv");
        fs::write(&unknown_pairs, "x\ty\t0.9\n").unwrap();
        assert_eq!(
            gene_dotplot(
                &genes,
                &unknown_pairs,
                &output,
                "",
                "",
                4.0,
                false,
                2,
                0.95,
                0.75,
                DEFAULT_HIGH_COLOR,
                DEFAULT_MID_COLOR,
                DEFAULT_LOW_COLOR,
                "",
                &mut log,
            )
            .unwrap_err(),
            "None of the gene pairs matched the gene table."
        );
        let _ = fs::remove_dir_all(work);
    }
}
