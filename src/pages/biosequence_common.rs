use std::collections::{BTreeSet, HashMap};
use std::fs::{self, File};
use std::path::{Path, PathBuf};

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface, LineCap};

use super::python_numeric::{parse_python_float, parse_python_int_i64};
use super::python_stem::python_dirname;
use super::simple_tree_view::{Tree, parse_newick};
use super::table_cast::py_splitlines;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const FONT_FAMILY: &str = "Sans";
const GOLDEN_ANGLE: f64 = 0.618033988749895;

const LINE_COLOR: (f64, f64, f64) = (154.0 / 255.0, 153.0 / 255.0, 150.0 / 255.0);
const GRADIENT_COLOR: (f64, f64, f64) = (28.0 / 255.0, 113.0 / 255.0, 216.0 / 255.0);
const DOMAIN_EDGE: (f64, f64, f64) = (36.0 / 255.0, 31.0 / 255.0, 49.0 / 255.0);
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Domain {
    pub(crate) start: i64,
    pub(crate) end: i64,
    pub(crate) label: String,
}

#[derive(Clone, Debug)]
pub(crate) struct SequenceTrack {
    pub(crate) name: String,
    pub(crate) length: f64,
    pub(crate) domains: Vec<Domain>,
}

pub(crate) struct TrackStyle<'a> {
    pub(crate) title: &'a str,
    pub(crate) x_label: &'a str,
    pub(crate) shape: &'a str,
    pub(crate) line_style: &'a str,
    pub(crate) gradient: bool,
}

#[derive(Clone, Copy)]
pub(crate) struct TextMetrics {
    pub(crate) width: f64,
    pub(crate) height: f64,
    pub(crate) y_bearing: f64,
}

#[derive(Clone, Copy)]
pub(crate) enum TextAlign {
    Left,
    Center,
    Right,
}

fn read_universal_text(path: &Path) -> Result<String, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    Ok(String::from_utf8_lossy(&bytes)
        .replace("\r\n", "\n")
        .replace('\r', "\n"))
}

pub(crate) fn read_sequences(path: &str) -> Result<Vec<(String, i64)>, String> {
    if path.is_empty() || !Path::new(path).is_file() {
        return Err(format!("Sequence file not found: {path}"));
    }
    let content = read_universal_text(Path::new(path))?;
    if content.trim_start().starts_with('>') {
        let mut sequences = Vec::new();
        let mut name: Option<String> = None;
        let mut length = 0i64;
        for line in py_splitlines(&content) {
            if line.starts_with('>') {
                if let Some(previous) = name.take() {
                    sequences.push((previous, length));
                }
                let header = &line[1..];
                let name_value = header
                    .split_whitespace()
                    .next()
                    .unwrap_or("sequence")
                    .to_string();
                name = Some(name_value);
                length = 0;
            } else {
                length += line.trim().chars().count() as i64;
            }
        }
        if let Some(previous) = name {
            sequences.push((previous, length));
        }
        return Ok(sequences);
    }
    let mut sequences = Vec::new();
    for line in py_splitlines(&content) {
        if line.is_empty() || line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let mut columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 2 {
            columns = line.split_whitespace().collect();
        }
        if columns.len() < 2 {
            continue;
        }
        let Some(value) = parse_python_float(columns[1]) else {
            continue;
        };
        sequences.push((columns[0].to_string(), value as i64));
    }
    if sequences.is_empty() {
        return Err("No sequence lengths were found.".to_string());
    }
    Ok(sequences)
}

pub(crate) fn read_fasta_lengths(
    path: &Path,
) -> Result<(Vec<String>, HashMap<String, i64>), String> {
    if !path.is_file() {
        return Err(format!("FASTA file not found: {}", path.display()));
    }
    let content = read_universal_text(path)?;
    let mut order = Vec::new();
    let mut lengths = HashMap::new();
    let mut name: Option<String> = None;
    let mut length = 0i64;
    for line in content.lines() {
        if line.starts_with('>') {
            if let Some(previous) = name.take() {
                lengths.insert(previous, length);
            }
            let header = line[1..].trim();
            let name_value = header
                .split_whitespace()
                .next()
                .unwrap_or(header)
                .to_string();
            order.push(name_value.clone());
            name = Some(name_value);
            length = 0;
        } else {
            length += line.trim().chars().count() as i64;
        }
    }
    if let Some(previous) = name {
        lengths.insert(previous, length);
    }
    if lengths.is_empty() {
        return Err("The FASTA file has no records.".to_string());
    }
    Ok((order, lengths))
}

pub(crate) fn read_renaming(path: &str) -> Result<HashMap<String, String>, String> {
    if path.is_empty() {
        return Ok(HashMap::new());
    }
    let path_obj = Path::new(path);
    if !path_obj.is_file() {
        return Err(format!("Renaming file not found: {path}"));
    }
    let content = read_universal_text(path_obj)?;
    let mut mapping = HashMap::new();
    for line in content.lines() {
        if line.is_empty() || line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() >= 2 {
            mapping.insert(columns[0].to_string(), columns[1].to_string());
        }
    }
    Ok(mapping)
}

pub(crate) fn read_domains(path: &str, text: &str) -> Result<HashMap<String, Vec<Domain>>, String> {
    let raw = if !path.is_empty() {
        let path_obj = Path::new(path);
        if !path_obj.is_file() {
            return Err(format!("Domain file not found: {path}"));
        }
        read_universal_text(path_obj)?
    } else {
        text.to_string()
    };
    let mut domains: HashMap<String, Vec<Domain>> = HashMap::new();
    for line in py_splitlines(&raw) {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let line = line.trim_start_matches('>');
        let columns: Vec<&str> = line.split_whitespace().collect();
        if columns.len() < 3 {
            continue;
        }
        let Some(start) = parse_python_int_i64(columns[1]) else {
            continue;
        };
        let Some(end) = parse_python_int_i64(columns[2]) else {
            continue;
        };
        let (start, end) = if end < start {
            (end, start)
        } else {
            (start, end)
        };
        let label = if columns.len() > 3 {
            columns[3..].join(" ")
        } else {
            columns[0].to_string()
        };
        domains
            .entry(columns[0].to_string())
            .or_default()
            .push(Domain { start, end, label });
    }
    Ok(domains)
}

pub(crate) fn read_tree_order(path: &str) -> Result<Vec<String>, String> {
    if path.is_empty() {
        return Ok(Vec::new());
    }
    let path_obj = Path::new(path);
    if !path_obj.is_file() {
        return Err(format!("Tree file not found: {path}"));
    }
    let bytes =
        fs::read(path_obj).map_err(|error| format!("Could not parse the Newick tree: {error}"))?;
    let text = String::from_utf8_lossy(&bytes);
    let tree =
        parse_newick(&text).map_err(|error| format!("Could not parse the Newick tree: {error}"))?;
    let mut leaves = Vec::new();
    collect_leaf_names(&tree, &mut leaves);
    Ok(leaves)
}

fn collect_leaf_names(node: &Tree, leaves: &mut Vec<String>) {
    if node.children.is_empty() {
        if let Some(name) = &node.name {
            if !name.is_empty() {
                leaves.push(name.clone());
            }
        }
        return;
    }
    for child in &node.children {
        collect_leaf_names(child, leaves);
    }
}

pub(crate) fn resolve_png_output(input: &Path, value: &str, default_name: &str) -> PathBuf {
    let value = value.trim();
    let mut path = if value.is_empty() || Path::new(value).is_dir() {
        let directory = if value.is_empty() {
            let directory = python_dirname(&input.to_string_lossy());
            if directory.is_empty() {
                ".".to_string()
            } else {
                directory
            }
        } else {
            value.to_string()
        };
        Path::new(&directory).join(default_name)
    } else {
        PathBuf::from(value)
    };
    if !path
        .to_string_lossy()
        .to_ascii_lowercase()
        .ends_with(".png")
    {
        let mut value = path.into_os_string();
        value.push(".png");
        path = PathBuf::from(value);
    }
    path
}

pub(crate) fn split_filter_text(text: &str) -> Vec<String> {
    text.split(|character: char| character == ',' || character == ';' || character.is_whitespace())
        .map(str::trim)
        .filter(|item| !item.is_empty())
        .map(str::to_string)
        .collect()
}

fn hsv_to_rgb(hue: f64, saturation: f64, value: f64) -> (f64, f64, f64) {
    if saturation == 0.0 {
        return (value, value, value);
    }
    let sector = (hue * 6.0) as i64;
    let fraction = hue * 6.0 - sector as f64;
    let p = value * (1.0 - saturation);
    let q = value * (1.0 - saturation * fraction);
    let t = value * (1.0 - saturation * (1.0 - fraction));
    match sector.rem_euclid(6) {
        0 => (value, t, p),
        1 => (q, value, p),
        2 => (p, value, t),
        3 => (p, q, value),
        4 => (t, p, value),
        _ => (value, p, q),
    }
}

pub(crate) fn label_palette<'a, I>(
    labels: I,
    saturation: f64,
    value: f64,
) -> HashMap<String, (f64, f64, f64)>
where
    I: IntoIterator<Item = &'a str>,
{
    let labels: BTreeSet<&str> = labels.into_iter().collect();
    labels
        .into_iter()
        .enumerate()
        .map(|(index, label)| {
            let hue = (index as f64 * GOLDEN_ANGLE) % 1.0;
            (label.to_string(), hsv_to_rgb(hue, saturation, value))
        })
        .collect()
}

pub(crate) fn measure_text(context: &Context, value: &str, size: f64) -> TextMetrics {
    let _ = context.save();
    context.select_font_face(FONT_FAMILY, FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    let metrics = context
        .text_extents(value)
        .map(|extents| TextMetrics {
            width: extents.x_advance(),
            height: extents.height(),
            y_bearing: extents.y_bearing(),
        })
        .unwrap_or(TextMetrics {
            width: 0.0,
            height: size,
            y_bearing: -size,
        });
    let _ = context.restore();
    metrics
}

pub(crate) fn draw_text_baseline(
    context: &Context,
    value: &str,
    x: f64,
    baseline: f64,
    size: f64,
    color: (f64, f64, f64),
    align: TextAlign,
) {
    let _ = context.save();
    context.select_font_face(FONT_FAMILY, FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let advance = context
        .text_extents(value)
        .map(|extents| extents.x_advance())
        .unwrap_or(0.0);
    let start = match align {
        TextAlign::Left => x,
        TextAlign::Center => x - advance / 2.0,
        TextAlign::Right => x - advance,
    };
    context.move_to(start, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

pub(crate) fn draw_text_centered(
    context: &Context,
    value: &str,
    x: f64,
    center_y: f64,
    size: f64,
    color: (f64, f64, f64),
    align: TextAlign,
) {
    let _ = context.save();
    context.select_font_face(FONT_FAMILY, FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let extents = context.text_extents(value).ok();
    let advance = extents.map(|extents| extents.x_advance()).unwrap_or(0.0);
    let baseline = extents
        .map(|extents| center_y - extents.y_bearing() - extents.height() / 2.0)
        .unwrap_or(center_y);
    let start = match align {
        TextAlign::Left => x,
        TextAlign::Center => x - advance / 2.0,
        TextAlign::Right => x - advance,
    };
    context.move_to(start, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

pub(crate) fn draw_text_top_centered(
    context: &Context,
    value: &str,
    center_x: f64,
    top: f64,
    size: f64,
    color: (f64, f64, f64),
) {
    let _ = context.save();
    context.select_font_face(FONT_FAMILY, FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let extents = context.text_extents(value).ok();
    let advance = extents.map(|extents| extents.x_advance()).unwrap_or(0.0);
    let baseline = extents
        .map(|extents| top - extents.y_bearing())
        .unwrap_or(top);
    context.move_to(center_x - advance / 2.0, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

pub(crate) fn nice_ticks(min: f64, max: f64, target: usize) -> (Vec<f64>, f64) {
    let span = (max - min).abs();
    if span == 0.0 || !span.is_finite() {
        return (vec![min], 1.0);
    }
    let raw = span / target.max(1) as f64;
    let magnitude = 10.0_f64.powf(raw.log10().floor());
    if magnitude == 0.0 || !magnitude.is_finite() {
        return (vec![min, max], span);
    }
    let normalized = raw / magnitude;
    let step = magnitude
        * if normalized <= 1.0 {
            1.0
        } else if normalized <= 2.0 {
            2.0
        } else if normalized <= 2.5 {
            2.5
        } else if normalized <= 5.0 {
            5.0
        } else {
            10.0
        };
    let start = (min / step).ceil() * step;
    let mut ticks = Vec::new();
    let mut value = start;
    while value <= max + step * 1e-9 && ticks.len() < 1000 {
        ticks.push(if value.abs() < step * 1e-9 {
            0.0
        } else {
            value
        });
        value += step;
    }
    if ticks.len() < 2 {
        ticks = vec![min, max];
    }
    (ticks, step)
}

pub(crate) fn tick_decimals(step: f64) -> usize {
    if !step.is_finite() || step <= 0.0 {
        return 0;
    }
    let mut scaled = step;
    let mut places = 0usize;
    while places < 8 && (scaled - scaled.round()).abs() > 1e-8 {
        scaled *= 10.0;
        places += 1;
    }
    if (scaled - scaled.round()).abs() <= 1e-8 {
        places
    } else {
        6
    }
}

pub(crate) fn format_tick(value: f64, step: f64) -> String {
    let value = if value == 0.0 { 0.0 } else { value };
    if !value.is_finite() {
        return value.to_string();
    }
    if value.abs() >= 100_000.0 || (value != 0.0 && value.abs() < 1e-4) {
        return format!("{value:.2e}");
    }
    let decimals = tick_decimals(step);
    format!("{value:.decimals$}")
}

fn rounded_rectangle_path(
    context: &Context,
    left: f64,
    top: f64,
    right: f64,
    bottom: f64,
    radius: f64,
) {
    let radius = radius
        .min((right - left).abs() / 2.0)
        .min((bottom - top).abs() / 2.0)
        .max(0.0);
    context.new_sub_path();
    context.arc(
        right - radius,
        top + radius,
        radius,
        -std::f64::consts::FRAC_PI_2,
        0.0,
    );
    context.arc(
        right - radius,
        bottom - radius,
        radius,
        0.0,
        std::f64::consts::FRAC_PI_2,
    );
    context.arc(
        left + radius,
        bottom - radius,
        radius,
        std::f64::consts::FRAC_PI_2,
        std::f64::consts::PI,
    );
    context.arc(
        left + radius,
        top + radius,
        radius,
        std::f64::consts::PI,
        1.5 * std::f64::consts::PI,
    );
    context.close_path();
}

fn draw_line(
    context: &Context,
    x0: f64,
    x1: f64,
    y: f64,
    color: (f64, f64, f64),
    line_width: f64,
    alpha: f64,
    cap: LineCap,
) {
    context.set_source_rgba(color.0, color.1, color.2, alpha);
    context.set_line_width(line_width);
    context.set_line_cap(cap);
    context.move_to(x0, y);
    context.line_to(x1, y);
    let _ = context.stroke();
}

pub(crate) fn render_sequence_tracks(
    tracks: &[SequenceTrack],
    out_png: &Path,
    style: &TrackStyle<'_>,
) -> Result<(), String> {
    if tracks.is_empty() {
        return Err("No sequences to draw.".to_string());
    }
    let count = tracks.len();
    let height_in = 2.5_f64.max(0.32 * count as f64 + 1.4);
    let width = (10.0 * DPI).round() as i32;
    let height = (height_in * DPI).round() as i32;
    let width_f = f64::from(width);
    let height_f = f64::from(height);
    let max_length = tracks
        .iter()
        .map(|track| track.length)
        .fold(0.0_f64, f64::max);
    let max_length = if max_length == 0.0 { 1.0 } else { max_length };
    let x_min = -max_length * 0.12;
    let x_max = max_length * 1.02;
    let (x_ticks, x_step) = nice_ticks(x_min, x_max, 6);
    let y_min = 0.4;
    let y_max = count as f64 + 0.6;
    let palette = label_palette(
        tracks
            .iter()
            .flat_map(|track| track.domains.iter().map(|domain| domain.label.as_str())),
        0.62,
        0.85,
    );

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_size = 12.0 * PT_TO_PX;
    let axis_label_size = 10.0 * PT_TO_PX;
    let tick_label_size = 10.0 * PT_TO_PX;
    let row_label_size = 7.0 * PT_TO_PX;
    let legend_size = 6.0 * PT_TO_PX;
    let title_metrics =
        (!style.title.is_empty()).then(|| measure_text(&scratch, style.title, title_size));
    let x_label_metrics = measure_text(&scratch, style.x_label, axis_label_size);
    let max_tick_height = x_ticks
        .iter()
        .map(|value| measure_text(&scratch, &format_tick(*value, x_step), tick_label_size).height)
        .fold(0.0_f64, f64::max);
    let max_label_width = tracks
        .iter()
        .map(|track| measure_text(&scratch, &track.name, row_label_size).width)
        .fold(0.0_f64, f64::max);
    let legend_label_width = palette
        .keys()
        .map(|label| measure_text(&scratch, label, legend_size).width)
        .fold(0.0_f64, f64::max);
    let legend_label_height = palette
        .keys()
        .map(|label| measure_text(&scratch, label, legend_size).height)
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
    let label_fraction = 0.11 / 1.14;
    let computed_left = (0.24 * DPI + max_label_width - label_fraction * (width_f - right_margin))
        / (1.0 - label_fraction);
    let left_margin = computed_left.max(figure_pad).min(width_f * 0.45);
    let plot_left = left_margin;
    let plot_right = width_f - right_margin;
    let plot_top = top_margin;
    let plot_bottom = height_f - bottom_margin;
    if plot_right <= plot_left || plot_bottom <= plot_top {
        return Err("Figure margins leave no room for the sequence plot.".to_string());
    }
    let plot_width = plot_right - plot_left;
    let plot_height = plot_bottom - plot_top;
    let map_x = |value: f64| plot_left + (value - x_min) / (x_max - x_min) * plot_width;
    let map_y = |value: f64| plot_bottom - (value - y_min) / (y_max - y_min) * plot_height;
    let y_scale = plot_height / (y_max - y_min);

    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let line_y = |row: usize| {
        let y = count as f64 - row as f64;
        if style.line_style == "Down" {
            y - 0.18
        } else if style.line_style == "Up" {
            y + 0.18
        } else {
            y
        }
    };

    let _ = context.save();
    context.rectangle(plot_left, plot_top, plot_width, plot_height);
    context.clip();
    for (row, track) in tracks.iter().enumerate() {
        let y = count as f64 - row as f64;
        let current_line_y = line_y(row);
        let x0 = map_x(0.0);
        let x1 = map_x(track.length);
        if style.gradient {
            draw_line(
                &context,
                x0,
                x1,
                map_y(current_line_y),
                GRADIENT_COLOR,
                0.6 * PT_TO_PX,
                0.5,
                LineCap::Square,
            );
        }
        draw_line(
            &context,
            x0,
            x1,
            map_y(current_line_y),
            LINE_COLOR,
            1.2 * PT_TO_PX,
            1.0,
            LineCap::Square,
        );
        if style.shape == "RoundRect" {
            draw_line(
                &context,
                x0,
                x1,
                map_y(current_line_y),
                LINE_COLOR,
                1.2 * PT_TO_PX,
                1.0,
                LineCap::Round,
            );
        }
        for domain in &track.domains {
            let color = palette
                .get(&domain.label)
                .copied()
                .unwrap_or((0.0, 0.0, 0.0));
            let start = domain.start as f64;
            let width = (domain.end as f64 - start).max(1.0);
            let left = map_x(start);
            let right = map_x(start + width);
            let top = map_y(y + 0.22);
            let bottom = map_y(y - 0.22);
            if style.shape == "RoundRect" {
                let radius = (0.22 * y_scale)
                    .min((right - left).abs() / 2.0)
                    .min((bottom - top).abs() / 2.0);
                rounded_rectangle_path(&context, left, top, right, bottom, radius);
            } else {
                context.rectangle(
                    left,
                    top.min(bottom),
                    (right - left).abs(),
                    (bottom - top).abs(),
                );
            }
            context.set_source_rgb(color.0, color.1, color.2);
            let _ = context.fill_preserve();
            context.set_source_rgb(DOMAIN_EDGE.0, DOMAIN_EDGE.1, DOMAIN_EDGE.2);
            context.set_line_width(0.4 * PT_TO_PX);
            let _ = context.stroke();
        }
    }
    let _ = context.restore();

    let label_x = map_x(-max_length * 0.01);
    for (row, track) in tracks.iter().enumerate() {
        let y = map_y(count as f64 - row as f64);
        draw_text_centered(
            &context,
            &track.name,
            label_x,
            y,
            row_label_size,
            BLACK,
            TextAlign::Right,
        );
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
            style.title,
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
        style.x_label,
        (plot_left + plot_right) / 2.0,
        plot_bottom + tick_length + tick_pad + max_tick_height + label_pad,
        axis_label_size,
        BLACK,
    );

    if !palette.is_empty() {
        let mut entries: Vec<(&String, &(f64, f64, f64))> = palette.iter().collect();
        entries.sort_by(|left, right| left.0.cmp(right.0));
        let marker_size = 7.0 * PT_TO_PX;
        let marker_pad = 4.0;
        let row_height = (marker_size + 2.0).max(legend_label_height + 2.0);
        let legend_width = marker_size + marker_pad + legend_label_width;
        let legend_right = plot_right - 10.0;
        let legend_left = legend_right - legend_width;
        let legend_bottom = plot_bottom - 10.0;
        let legend_top = legend_bottom - row_height * entries.len() as f64;
        for (index, (label, color)) in entries.iter().enumerate() {
            let center_y = legend_top + (index as f64 + 0.5) * row_height;
            context.set_source_rgb(color.0, color.1, color.2);
            context.rectangle(
                legend_left,
                center_y - marker_size / 2.0,
                marker_size,
                marker_size,
            );
            let _ = context.fill_preserve();
            context.set_source_rgb(DOMAIN_EDGE.0, DOMAIN_EDGE.1, DOMAIN_EDGE.2);
            context.set_line_width(1.0 * PT_TO_PX);
            let _ = context.stroke();
            draw_text_centered(
                &context,
                label,
                legend_left + marker_size + marker_pad,
                center_y,
                legend_size,
                BLACK,
                TextAlign::Left,
            );
        }
    }

    drop(context);
    surface.flush();
    let mut file = File::create(out_png).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pages::efp_common::load_rgb_image;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-bioseq-common-{}-{}-{}",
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
    fn reads_sequences_domains_renaming_and_tree_order() {
        let work = temp_dir("read");
        let fasta = work.join("seq.fa");
        fs::write(&fasta, ">A first\nACGT\n>B\nAC\nGT\n").unwrap();
        assert_eq!(
            read_sequences(&fasta.to_string_lossy()).unwrap(),
            vec![("A".to_string(), 4), ("B".to_string(), 4)]
        );
        let table = work.join("lengths.tsv");
        fs::write(&table, "#comment\nA\t10.9\nB 20\nbad\n").unwrap();
        assert_eq!(
            read_sequences(&table.to_string_lossy()).unwrap(),
            vec![("A".to_string(), 10), ("B".to_string(), 20)]
        );

        let renaming = work.join("renaming.tsv");
        fs::write(&renaming, "A\tAlpha\n#skip\nB\tBeta\n").unwrap();
        let mapping = read_renaming(&renaming.to_string_lossy()).unwrap();
        assert_eq!(mapping.get("A").map(String::as_str), Some("Alpha"));
        assert_eq!(mapping.get("B").map(String::as_str), Some("Beta"));

        let domains = work.join("domains.tsv");
        fs::write(&domains, "#comment\n>A 10 20 foo bar\nB 30 25 lbl\nshort\n").unwrap();
        let parsed = read_domains(&domains.to_string_lossy(), "").unwrap();
        assert_eq!(
            parsed.get("A"),
            Some(&vec![Domain {
                start: 10,
                end: 20,
                label: "foo bar".to_string(),
            }])
        );
        assert_eq!(
            parsed.get("B"),
            Some(&vec![Domain {
                start: 25,
                end: 30,
                label: "lbl".to_string(),
            }])
        );
        let parsed_text = read_domains("", "A 1 2\n").unwrap();
        assert_eq!(parsed_text.len(), 1);

        let tree = work.join("tree.nwk");
        fs::write(&tree, "(C:0.1,(A:0.2,B:0.3):0.4,D:0.5);").unwrap();
        assert_eq!(
            read_tree_order(&tree.to_string_lossy()).unwrap(),
            vec!["C", "A", "B", "D"]
        );
        assert_eq!(read_tree_order("").unwrap(), Vec::<String>::new());
        assert!(
            read_tree_order(&work.join("missing.nwk").to_string_lossy())
                .unwrap_err()
                .starts_with("Tree file not found:")
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn renders_track_figure_with_domain_colors() {
        let work = temp_dir("render");
        let output = work.join("tracks.png");
        let tracks = vec![
            SequenceTrack {
                name: "seq1".to_string(),
                length: 100.0,
                domains: vec![Domain {
                    start: 20,
                    end: 40,
                    label: "A".to_string(),
                }],
            },
            SequenceTrack {
                name: "seq2".to_string(),
                length: 80.0,
                domains: vec![],
            },
        ];
        let style = TrackStyle {
            title: "Track Test",
            x_label: "Sequence position (bp)",
            shape: "RoundRect",
            line_style: "Middle",
            gradient: true,
        };
        render_sequence_tracks(&tracks, &output, &style).unwrap();
        assert_eq!(png_dimensions(&output), (1500, 375));
        let image = load_rgb_image(&output).unwrap();
        assert_eq!((image.width, image.height), (1500, 375));
        let palette = label_palette(
            tracks
                .iter()
                .flat_map(|track| track.domains.iter().map(|domain| domain.label.as_str())),
            0.62,
            0.85,
        );
        let color = palette["A"];
        let expected = [
            (color.0 * 255.0).round() as u8,
            (color.1 * 255.0).round() as u8,
            (color.2 * 255.0).round() as u8,
        ];
        let found = image.pixels.chunks_exact(3).any(|pixel| pixel == expected);
        assert!(found, "domain color {expected:?} was not drawn");
        assert!(
            image
                .pixels
                .chunks_exact(3)
                .any(|pixel| pixel != [255, 255, 255])
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn png_outputs_use_default_names_and_suffixes() {
        let work = temp_dir("paths");
        let input = work.join("input.fa");
        assert_eq!(
            resolve_png_output(&input, "", "BiosequenceView.png"),
            work.join("BiosequenceView.png")
        );
        assert_eq!(
            resolve_png_output(&input, &work.to_string_lossy(), "BiosequenceView.png"),
            work.join("BiosequenceView.png")
        );
        assert_eq!(
            resolve_png_output(
                &input,
                &work.join("custom").to_string_lossy(),
                "BiosequenceView.png"
            ),
            work.join("custom.png")
        );
        assert_eq!(
            resolve_png_output(
                &input,
                &work.join("custom.PNG").to_string_lossy(),
                "BiosequenceView.png"
            ),
            work.join("custom.PNG")
        );
        let _ = fs::remove_dir_all(work);
    }
}
