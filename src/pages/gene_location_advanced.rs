use std::collections::{HashMap, HashSet};
use std::path::Path;
use std::sync::mpsc;

use gtk::cairo::{Context, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::biosequence_common::{
    TextAlign, draw_text_baseline, draw_text_centered, draw_text_top_centered, format_tick,
    measure_text, nice_ticks, resolve_png_output,
};
use super::chromosome_common::{
    GeneRecord, TextVertical, draw_polygon, draw_text_rotated, parse_color, read_genes, read_text,
    save_png, ylorrd_color,
};
use super::python_numeric::parse_python_float;
use super::table_cast::py_splitlines;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[GeneLocationAdv]";
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const BAR_FILL: (f64, f64, f64) = (222.0 / 255.0, 221.0 / 255.0, 218.0 / 255.0);
const BAR_EDGE: (f64, f64, f64) = (119.0 / 255.0, 118.0 / 255.0, 123.0 / 255.0);
const GENE_COLOR: (f64, f64, f64) = (28.0 / 255.0, 113.0 / 255.0, 216.0 / 255.0);
const MARKER_EDGE: (f64, f64, f64) = (36.0 / 255.0, 31.0 / 255.0, 49.0 / 255.0);
const LINK_COLOR: (f64, f64, f64) = (192.0 / 255.0, 28.0 / 255.0, 40.0 / 255.0);

#[derive(Debug, Clone)]
pub(crate) struct GeneLocationAdvancedStats {
    pub(crate) out_path: String,
    pub(crate) chromosomes: usize,
    pub(crate) genes: usize,
    pub(crate) links: usize,
}

#[derive(Debug, Clone)]
struct HeatRow {
    chromosome: String,
    start: i64,
    end: i64,
    value: f64,
}

fn read_lengths(
    path: &str,
    log: &mut dyn FnMut(&str),
) -> Result<(Vec<String>, HashMap<String, i64>), String> {
    if path.is_empty() {
        return Ok((Vec::new(), HashMap::new()));
    }
    if !Path::new(path).is_file() {
        return Err(format!("Chromosome length file not found: {path}"));
    }
    let content = read_text(Path::new(path))?;
    let mut order = Vec::new();
    let mut lengths = HashMap::new();
    let mut first_line = true;
    for line in py_splitlines(&content) {
        if line.is_empty() || line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() >= 9 {
            if let Some(value) = parse_python_float(columns[4]).map(|value| (value as i64).max(0)) {
                if !lengths.contains_key(columns[0]) {
                    order.push(columns[0].to_string());
                    lengths.insert(columns[0].to_string(), value);
                } else if let Some(length) = lengths.get_mut(columns[0]) {
                    *length = (*length).max(value);
                }
            }
            continue;
        }
        if first_line {
            first_line = false;
            if columns.len() < 2 || parse_python_float(columns[1]).is_none() {
                continue;
            }
        }
        if columns.len() >= 2 {
            if let Some(value) = parse_python_float(columns[1]) {
                if !lengths.contains_key(columns[0]) {
                    order.push(columns[0].to_string());
                }
                lengths.insert(columns[0].to_string(), value as i64);
            }
        }
    }
    if lengths.is_empty() {
        log("[GeneLocationAdv] No chromosome lengths found; using gene ends");
    }
    Ok((order, lengths))
}

fn read_colors(path: &str) -> Result<HashMap<String, String>, String> {
    if path.is_empty() {
        return Ok(HashMap::new());
    }
    if !Path::new(path).is_file() {
        return Err(format!("Gene colour map not found: {path}"));
    }
    let content = read_text(Path::new(path))?;
    let mut colors = HashMap::new();
    for line in py_splitlines(&content) {
        if line.is_empty() || line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 2 {
            continue;
        }
        let color = columns[1].trim();
        let color = if color.starts_with('#') {
            color.to_string()
        } else {
            format!("#{color}")
        };
        colors.insert(columns[0].to_string(), color);
    }
    Ok(colors)
}

fn read_links(path: &str) -> Result<Vec<(String, String)>, String> {
    if path.is_empty() {
        return Ok(Vec::new());
    }
    if !Path::new(path).is_file() {
        return Err(format!("Gene link file not found: {path}"));
    }
    let content = read_text(Path::new(path))?;
    let mut links = Vec::new();
    for line in py_splitlines(&content) {
        if line.is_empty() || line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() >= 2 {
            links.push((columns[0].to_string(), columns[1].to_string()));
        }
    }
    Ok(links)
}

fn read_heatmap(path: &str) -> Result<Vec<HeatRow>, String> {
    if path.is_empty() {
        return Ok(Vec::new());
    }
    if !Path::new(path).is_file() {
        return Err(format!("Chromosome heat map file not found: {path}"));
    }
    let content = read_text(Path::new(path))?;
    let mut rows = Vec::new();
    for line in py_splitlines(&content) {
        if line.is_empty() || line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 4 {
            continue;
        }
        let (Some(start), Some(end), Some(value)) = (
            parse_python_float(columns[1]),
            parse_python_float(columns[2]),
            parse_python_float(columns[3]),
        ) else {
            continue;
        };
        let mut start = start as i64;
        let mut end = end as i64;
        if end < start {
            std::mem::swap(&mut start, &mut end);
        }
        rows.push(HeatRow {
            chromosome: columns[0].to_string(),
            start,
            end,
            value,
        });
    }
    Ok(rows)
}

#[allow(clippy::too_many_arguments)]
fn render_gene_location_advanced(
    genes: &[GeneRecord],
    chromosomes: &[String],
    lengths: &HashMap<String, i64>,
    colors: &HashMap<String, String>,
    links: &[(String, String)],
    heat: &[HeatRow],
    out_png: &Path,
    show_labels: bool,
    title: &str,
) -> Result<usize, String> {
    let count = chromosomes.len();
    let max_length = lengths.values().copied().max().unwrap_or(1).max(1) as f64;
    let x_min = -max_length * 0.08;
    let x_max = max_length * 1.02;
    let y_min = -0.6;
    let y_max = count as f64 + 0.2;
    let width = (12.0 * DPI).round() as i32;
    let height = ((2.6_f64).max(count as f64 + 1.6) * DPI).round() as i32;
    let width_f = f64::from(width);
    let height_f = f64::from(height);
    let (x_ticks, x_step) = nice_ticks(x_min, x_max, 6);

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_size = 12.0 * PT_TO_PX;
    let axis_label_size = 10.0 * PT_TO_PX;
    let tick_label_size = 10.0 * PT_TO_PX;
    let chromosome_label_size = 7.0 * PT_TO_PX;
    let gene_label_size = 5.0 * PT_TO_PX;
    let title_metrics = (!title.is_empty()).then(|| measure_text(&scratch, title, title_size));
    let x_label_metrics = measure_text(&scratch, "Genome position (bp)", axis_label_size);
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
    let plot_left = figure_pad;
    let plot_right = width_f - right_margin;
    let plot_top = top_margin;
    let plot_bottom = height_f - bottom_margin;
    if plot_right <= plot_left || plot_bottom <= plot_top {
        return Err("Figure margins leave no room for the chromosome plot.".to_string());
    }
    let plot_width = plot_right - plot_left;
    let plot_height = plot_bottom - plot_top;
    let map_x = |value: f64| plot_left + (value - x_min) / (x_max - x_min) * plot_width;
    let map_y = |value: f64| plot_bottom - (value - y_min) / (y_max - y_min) * plot_height;

    let values: Vec<f64> = if heat.is_empty() {
        vec![0.0, 1.0]
    } else {
        heat.iter().map(|row| row.value).collect()
    };
    let minimum = values.iter().copied().fold(f64::INFINITY, f64::min);
    let maximum = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let span = if (maximum - minimum).abs() < f64::EPSILON {
        1.0
    } else {
        maximum - minimum
    };

    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let mut positions: HashMap<String, (f64, f64)> = HashMap::new();
    let _ = context.save();
    context.rectangle(plot_left, plot_top, plot_width, plot_height);
    context.clip();
    for (row, chromosome) in chromosomes.iter().enumerate() {
        let y = count as f64 - row as f64 - 1.0;
        let length = lengths.get(chromosome).copied().unwrap_or(1).max(1) as f64;
        let left = map_x(0.0);
        let right = map_x(length);
        let top = map_y(y + 0.14);
        let bottom = map_y(y - 0.14);
        context.rectangle(
            left.min(right),
            top.min(bottom),
            (right - left).abs(),
            (bottom - top).abs(),
        );
        context.set_source_rgb(BAR_FILL.0, BAR_FILL.1, BAR_FILL.2);
        let _ = context.fill_preserve();
        context.set_source_rgb(BAR_EDGE.0, BAR_EDGE.1, BAR_EDGE.2);
        context.set_line_width(0.8 * PT_TO_PX);
        let _ = context.stroke();
        for heat_row in heat
            .iter()
            .filter(|heat_row| &heat_row.chromosome == chromosome)
        {
            let left = map_x(heat_row.start as f64);
            let right =
                map_x(heat_row.start as f64 + (heat_row.end - heat_row.start).max(1) as f64);
            let top = map_y(y - 0.30);
            let bottom = map_y(y - 0.30 + 0.12);
            let color = ylorrd_color((heat_row.value - minimum) / span);
            context.rectangle(
                left.min(right),
                top.min(bottom),
                (right - left).abs(),
                (bottom - top).abs(),
            );
            context.set_source_rgb(color.0, color.1, color.2);
            let _ = context.fill();
        }
        for gene in genes.iter().filter(|gene| &gene.chromosome == chromosome) {
            let position = (gene.start + gene.end) as f64 / 2.0;
            positions.insert(gene.id.clone(), (position, y));
            let color = colors
                .get(&gene.id)
                .and_then(|color| parse_color(color))
                .unwrap_or(GENE_COLOR);
            let half = length * 0.004;
            draw_polygon(
                &context,
                &[
                    (map_x(position - half), map_y(y + 0.14)),
                    (map_x(position + half), map_y(y + 0.14)),
                    (map_x(position), map_y(y + 0.34)),
                ],
            );
            context.set_source_rgb(color.0, color.1, color.2);
            let _ = context.fill_preserve();
            context.set_source_rgb(MARKER_EDGE.0, MARKER_EDGE.1, MARKER_EDGE.2);
            context.set_line_width(0.3 * PT_TO_PX);
            let _ = context.stroke();
        }
    }
    let mut drawn_links = 0usize;
    for (first, second) in links {
        let (Some((x1, y1)), Some((x2, y2))) = (positions.get(first), positions.get(second)) else {
            continue;
        };
        let x1 = *x1;
        let y1 = *y1 + 0.16;
        let x2 = *x2;
        let y2 = *y2 + 0.16;
        let control_x = (x1 + x2) / 2.0 + 0.3 * (y2 - y1);
        let control_y = (y1 + y2) / 2.0 - 0.3 * (x2 - x1);
        let c1x = x1 + (control_x - x1) * 2.0 / 3.0;
        let c1y = y1 + (control_y - y1) * 2.0 / 3.0;
        let c2x = x2 + (control_x - x2) * 2.0 / 3.0;
        let c2y = y2 + (control_y - y2) * 2.0 / 3.0;
        context.set_source_rgba(LINK_COLOR.0, LINK_COLOR.1, LINK_COLOR.2, 0.8);
        context.set_line_width(0.8 * PT_TO_PX);
        context.move_to(map_x(x1), map_y(y1));
        context.curve_to(
            map_x(c1x),
            map_y(c1y),
            map_x(c2x),
            map_y(c2y),
            map_x(x2),
            map_y(y2),
        );
        let _ = context.stroke();
        drawn_links += 1;
    }
    let _ = context.restore();

    for (row, chromosome) in chromosomes.iter().enumerate() {
        let y = count as f64 - row as f64 - 1.0;
        let length = lengths.get(chromosome).copied().unwrap_or(1).max(1) as f64;
        draw_text_centered(
            &context,
            chromosome,
            map_x(-length * 0.01),
            map_y(y),
            chromosome_label_size,
            BLACK,
            TextAlign::Right,
        );
        for gene in genes.iter().filter(|gene| &gene.chromosome == chromosome) {
            if !show_labels {
                continue;
            }
            let position = (gene.start + gene.end) as f64 / 2.0;
            let color = colors
                .get(&gene.id)
                .and_then(|color| parse_color(color))
                .unwrap_or(GENE_COLOR);
            draw_text_rotated(
                &context,
                &gene.id,
                map_x(position),
                map_y(y + 0.40),
                gene_label_size,
                color,
                90.0,
                TextAlign::Right,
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
    if let Some(metrics) = &title_metrics {
        draw_text_baseline(
            &context,
            title,
            (plot_left + plot_right) / 2.0,
            plot_top - title_pad,
            title_size,
            BLACK,
            TextAlign::Center,
        );
        let _ = metrics;
    }
    draw_text_top_centered(
        &context,
        "Genome position (bp)",
        (plot_left + plot_right) / 2.0,
        plot_bottom + tick_length + tick_pad + max_tick_height + label_pad,
        axis_label_size,
        BLACK,
    );
    save_png(&surface, out_png)?;
    Ok(drawn_links)
}

pub(crate) fn gene_location_advanced(
    table_path: &Path,
    out_png: &Path,
    length_file: &str,
    color_file: &str,
    link_file: &str,
    heatmap_file: &str,
    has_header: bool,
    show_labels: bool,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<GeneLocationAdvancedStats, String> {
    if !table_path.is_file() {
        return Err(format!("Gene table not found: {}", table_path.display()));
    }
    let genes = read_genes(table_path, has_header, log)?;
    let (length_order, mut lengths) = read_lengths(length_file, log)?;
    let colors = read_colors(color_file)?;
    let links = read_links(link_file)?;
    let heat = read_heatmap(heatmap_file)?;
    let mut chromosomes = Vec::new();
    let mut seen = HashSet::new();
    for gene in &genes {
        if seen.insert(gene.chromosome.clone()) {
            chromosomes.push(gene.chromosome.clone());
        }
    }
    for name in length_order {
        if seen.insert(name.clone()) {
            chromosomes.push(name);
        }
    }
    for chromosome in &chromosomes {
        if !lengths.contains_key(chromosome) {
            let length = genes
                .iter()
                .filter(|gene| &gene.chromosome == chromosome)
                .map(|gene| gene.end)
                .max()
                .unwrap_or(1);
            lengths.insert(chromosome.clone(), length);
        }
    }
    let drawn_links = render_gene_location_advanced(
        &genes,
        &chromosomes,
        &lengths,
        &colors,
        &links,
        &heat,
        out_png,
        show_labels,
        title,
    )?;
    log(&format!(
        "{PREFIX} {} chromosome(s), {} gene(s), {} link(s)",
        chromosomes.len(),
        genes.len(),
        drawn_links
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(GeneLocationAdvancedStats {
        out_path: out_png.display().to_string(),
        chromosomes: chromosomes.len(),
        genes: genes.len(),
        links: drawn_links,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Gene Location Advanced page is missing widget #{name}"))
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
    let table_entry = widget::<gtk::Entry>(builder, "table_entry")?;
    let table_btn = widget::<gtk::Button>(builder, "table_btn")?;
    let length_entry = widget::<gtk::Entry>(builder, "length_entry")?;
    let length_btn = widget::<gtk::Button>(builder, "length_btn")?;
    let color_entry = widget::<gtk::Entry>(builder, "color_entry")?;
    let color_btn = widget::<gtk::Button>(builder, "color_btn")?;
    let link_entry = widget::<gtk::Entry>(builder, "link_entry")?;
    let link_btn = widget::<gtk::Button>(builder, "link_btn")?;
    let heat_entry = widget::<gtk::Entry>(builder, "heat_entry")?;
    let heat_btn = widget::<gtk::Button>(builder, "heat_btn")?;
    let header_check = widget::<gtk::CheckButton>(builder, "header_check")?;
    let labels_check = widget::<gtk::CheckButton>(builder, "labels_check")?;
    let title_entry = widget::<gtk::Entry>(builder, "title_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &table_btn,
        &table_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Gene Table",
    );
    super::file_chooser::bind_entry_chooser(
        &length_btn,
        &length_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Chromosome Lengths",
    );
    super::file_chooser::bind_entry_chooser(
        &color_btn,
        &color_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Gene Colour Map",
    );
    super::file_chooser::bind_entry_chooser(
        &link_btn,
        &link_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Gene Links",
    );
    super::file_chooser::bind_entry_chooser(
        &heat_btn,
        &heat_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Chromosome Heat Map",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Figure",
    );
    for entry in [
        &table_entry,
        &length_entry,
        &color_entry,
        &link_entry,
        &heat_entry,
        &output_entry,
    ] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let table = table_entry.text().trim().to_string();
        if table.is_empty() || !Path::new(&table).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the gene table."),
            );
            return;
        }
        for (label, entry) in [
            ("chromosome length", &length_entry),
            ("gene colour", &color_entry),
            ("gene link", &link_entry),
            ("heat map", &heat_entry),
        ] {
            let path = entry.text().trim().to_string();
            if !path.is_empty() && !Path::new(&path).is_file() {
                append_log(
                    &log_textview,
                    &format!("{PREFIX} Error: {label} file not found."),
                );
                return;
            }
        }
        let output = resolve_png_output(
            Path::new(&table),
            &output_entry.text(),
            "GeneLocationAdvanced.png",
        );
        let length_file = length_entry.text().trim().to_string();
        let color_file = color_entry.text().trim().to_string();
        let link_file = link_entry.text().trim().to_string();
        let heatmap_file = heat_entry.text().trim().to_string();
        let has_header = header_check.is_active();
        let show_labels = labels_check.is_active();
        let title = title_entry.text().trim().to_string();
        append_log(&log_textview, &format!("{PREFIX} Drawing ..."));
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                gene_location_advanced(
                    Path::new(&table),
                    &output,
                    &length_file,
                    &color_file,
                    &link_file,
                    &heatmap_file,
                    has_header,
                    show_labels,
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<GeneLocationAdvancedStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Gene Location Visualize (Advanced)\nChromosomes: {}\nGenes: {}\nLinks: {}\nOutput: {}\n",
                            stats.chromosomes, stats.genes, stats.links, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!(
                            "# Gene Location Visualize (Advanced)\n\nError:\n{error}\n"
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
            "gntools-rs-gene-location-advanced-{}-{}-{}",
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
    fn reads_extras_and_renders_advanced_chromosomes() {
        let work = temp_dir("render");
        let table = work.join("genes.tsv");
        fs::write(
            &table,
            "chr\tstart\tend\tid\nchr1\t100\t900\tGeneA\nchr1\t2000\t2600\tGeneB\nchr2\t300\t700\tGeneC\n",
        )
        .unwrap();
        let lengths = work.join("lengths.tsv");
        fs::write(
            &lengths,
            "chr\tlength\nchr1\t5000\nchr2\t3000\nchr3\t1500\n",
        )
        .unwrap();
        let colors = work.join("colors.tsv");
        fs::write(&colors, "GeneA\t#ff0000\nGeneB\t00ff00\n").unwrap();
        let links = work.join("links.tsv");
        fs::write(&links, "GeneA\tGeneC\n").unwrap();
        let heat = work.join("heat.tsv");
        fs::write(&heat, "chr1\t100\t1000\t0.2\nchr2\t200\t600\t0.9\n").unwrap();
        let output = work.join("out.png");
        let mut logs = Vec::new();
        let stats = gene_location_advanced(
            &table,
            &output,
            &lengths.to_string_lossy(),
            &colors.to_string_lossy(),
            &links.to_string_lossy(),
            &heat.to_string_lossy(),
            true,
            true,
            "Gene Location (Advanced)",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.chromosomes, 3);
        assert_eq!(stats.genes, 3);
        assert_eq!(stats.links, 1);
        assert_eq!(png_dimensions(&output), (1800, 690));
        assert!(
            logs.contains(&"[GeneLocationAdv] 3 chromosome(s), 3 gene(s), 1 link(s)".to_string())
        );
        let (order, parsed_lengths) =
            read_lengths(&lengths.to_string_lossy(), &mut |_| {}).unwrap();
        assert_eq!(order, vec!["chr1", "chr2", "chr3"]);
        assert_eq!(parsed_lengths["chr1"], 5000);
        assert_eq!(
            read_colors(&colors.to_string_lossy()).unwrap()["GeneB"],
            "#00ff00"
        );
        assert_eq!(
            read_links(&links.to_string_lossy()).unwrap(),
            vec![("GeneA".to_string(), "GeneC".to_string())]
        );
        assert_eq!(read_heatmap(&heat.to_string_lossy()).unwrap().len(), 2);
        let _ = fs::remove_dir_all(work);
    }
}
