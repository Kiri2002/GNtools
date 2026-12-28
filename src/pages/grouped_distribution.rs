use std::cmp::Ordering;
use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufReader, Read};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use flate2::read::MultiGzDecoder;
use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::python_numeric::parse_python_float;
use super::python_stem::python_dirname;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[GroupedDist]";
const PLOT_TYPES: [&str; 4] = ["Bar", "Box", "Violin", "Swarm"];
const ERROR_TYPES: [&str; 2] = ["Sem", "Sd"];
const ORDERS: [&str; 2] = ["Input", "Alphabetical"];

const fn rgb(value: u32) -> (f64, f64, f64) {
    (
        ((value >> 16) & 0xff) as f64 / 255.0,
        ((value >> 8) & 0xff) as f64 / 255.0,
        (value & 0xff) as f64 / 255.0,
    )
}

const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const BAR_COLOR: (f64, f64, f64) = rgb(0x1c71d8);
const ERROR_COLOR: (f64, f64, f64) = rgb(0x333333);
const POINT_DARK: (f64, f64, f64) = rgb(0x262626);
const BOX_FILL: (f64, f64, f64) = rgb(0x99c1f1);
const MEDIAN_COLOR: (f64, f64, f64) = rgb(0x1a5fb4);
const VIOLIN_FILL: (f64, f64, f64) = rgb(0x99c1f1);
const VIOLIN_LINE: (f64, f64, f64) = rgb(0x1f77b4);
const SWARM_COLOR: (f64, f64, f64) = rgb(0x1c71d8);

#[derive(Clone, Debug)]
pub(crate) struct GroupedDistStats {
    pub(crate) out_path: String,
    pub(crate) groups: usize,
    pub(crate) samples: usize,
    pub(crate) plot_type: String,
}

#[derive(Clone, Debug)]
struct BoxStats {
    q1: f64,
    med: f64,
    q3: f64,
    whislo: f64,
    whishi: f64,
    fliers: Vec<f64>,
}

fn read_text(path: &Path) -> Result<String, String> {
    let bytes = if path.to_string_lossy().ends_with(".gz") {
        let file = File::open(path).map_err(|error| error.to_string())?;
        let mut decoder = MultiGzDecoder::new(BufReader::new(file));
        let mut bytes = Vec::new();
        decoder
            .read_to_end(&mut bytes)
            .map_err(|error| error.to_string())?;
        bytes
    } else {
        fs::read(path).map_err(|error| error.to_string())?
    };
    let text = String::from_utf8_lossy(&bytes)
        .replace("\r\n", "\n")
        .replace('\r', "\n");
    Ok(text)
}

pub(crate) fn read_groups(
    path: &Path,
    has_header: bool,
    order: &str,
) -> Result<Vec<(String, Vec<f64>)>, String> {
    let text = read_text(path)?;
    let mut groups: Vec<(String, Vec<f64>)> = Vec::new();
    let mut indices: HashMap<String, usize> = HashMap::new();
    let mut first = true;
    for line in text.split('\n') {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        if has_header && first {
            first = false;
            continue;
        }
        first = false;
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 2 {
            continue;
        }
        let group = columns[0].trim();
        let value_text = columns[1].trim();
        let Some(value) = parse_python_float(value_text) else {
            continue;
        };
        if group.is_empty() {
            continue;
        }
        if let Some(&index) = indices.get(group) {
            groups[index].1.push(value);
        } else {
            indices.insert(group.to_string(), groups.len());
            groups.push((group.to_string(), vec![value]));
        }
    }
    if groups.is_empty() {
        return Err("No valid data rows (need group<TAB>value).".to_string());
    }
    for (group, values) in &groups {
        if values.len() < 2 {
            return Err(format!(
                "Group \"{group}\" needs at least 2 replicates (n>=2)."
            ));
        }
    }
    if order == "Alphabetical" {
        groups.sort_by(|left, right| left.0.cmp(&right.0));
    }
    Ok(groups)
}

fn finite_values(values: &[f64]) -> Vec<f64> {
    values
        .iter()
        .copied()
        .filter(|value| value.is_finite())
        .collect()
}

fn mean(values: &[f64]) -> f64 {
    if values.is_empty() {
        return 0.0;
    }
    values.iter().sum::<f64>() / values.len() as f64
}

fn sample_sd(values: &[f64]) -> f64 {
    if values.len() < 2 {
        return 0.0;
    }
    let mean = mean(values);
    let total: f64 = values
        .iter()
        .map(|value| (value - mean).powi(2))
        .sum::<f64>();
    (total / (values.len() - 1) as f64).sqrt()
}

fn percentile(sorted: &[f64], fraction: f64) -> f64 {
    if sorted.is_empty() {
        return f64::NAN;
    }
    if sorted.len() == 1 {
        return sorted[0];
    }
    let position = (sorted.len() - 1) as f64 * fraction;
    let lower = position.floor() as usize;
    let upper = position.ceil() as usize;
    if lower == upper {
        sorted[lower]
    } else {
        let weight = position - lower as f64;
        sorted[lower] + (sorted[upper] - sorted[lower]) * weight
    }
}

fn box_stats(values: &[f64]) -> Option<BoxStats> {
    if values.is_empty() {
        return None;
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(|left, right| left.partial_cmp(right).unwrap_or(Ordering::Equal));
    let q1 = percentile(&sorted, 0.25);
    let med = percentile(&sorted, 0.5);
    let q3 = percentile(&sorted, 0.75);
    let iqr = q3 - q1;
    let loval = q1 - 1.5 * iqr;
    let hival = q3 + 1.5 * iqr;
    let wiskhi = sorted
        .iter()
        .copied()
        .filter(|value| *value <= hival)
        .fold(f64::NEG_INFINITY, f64::max);
    let whishi = if !wiskhi.is_finite() || wiskhi < q3 {
        q3
    } else {
        wiskhi
    };
    let wisklo = sorted
        .iter()
        .copied()
        .filter(|value| *value >= loval)
        .fold(f64::INFINITY, f64::min);
    let whislo = if !wisklo.is_finite() || wisklo > q1 {
        q1
    } else {
        wisklo
    };
    let fliers: Vec<f64> = sorted
        .iter()
        .copied()
        .filter(|value| *value < whislo || *value > whishi)
        .collect();
    Some(BoxStats {
        q1,
        med,
        q3,
        whislo,
        whishi,
        fliers,
    })
}

fn kde_density(values: &[f64]) -> Option<(Vec<f64>, Vec<f64>)> {
    if values.len() < 2 {
        return None;
    }
    let minimum = values.iter().copied().fold(f64::INFINITY, f64::min);
    let maximum = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !minimum.is_finite() || !maximum.is_finite() || minimum == maximum {
        return None;
    }
    let count = values.len() as f64;
    let variance = sample_sd(values).powi(2);
    if variance <= 0.0 {
        return None;
    }
    let bandwidth = variance.sqrt() * count.powf(-0.2);
    if bandwidth <= 0.0 {
        return None;
    }
    let coords: Vec<f64> = (0..100)
        .map(|index| minimum + (maximum - minimum) * index as f64 / 99.0)
        .collect();
    let normalizer = count * bandwidth * (2.0 * std::f64::consts::PI).sqrt();
    let densities: Vec<f64> = coords
        .iter()
        .map(|coordinate| {
            values
                .iter()
                .map(|value| {
                    let z = (value - coordinate) / bandwidth;
                    (-0.5 * z * z).exp()
                })
                .sum::<f64>()
                / normalizer
        })
        .collect();
    let maximum_density = densities.iter().copied().fold(0.0, f64::max);
    if maximum_density <= 0.0 {
        return None;
    }
    let normalized = densities
        .iter()
        .map(|density| density / maximum_density)
        .collect();
    Some((coords, normalized))
}

struct Lcg {
    state: u64,
}

impl Lcg {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_f64(&mut self) -> f64 {
        self.state = self
            .state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.state >> 11) as f64 / (1u64 << 53) as f64
    }

    fn uniform(&mut self, low: f64, high: f64) -> f64 {
        low + (high - low) * self.next_f64()
    }
}

struct TextMetrics {
    width: f64,
    height: f64,
    y_bearing: f64,
}

#[derive(Clone, Copy)]
enum TextAlign {
    Center,
    Right,
}

fn measure_text(context: &Context, value: &str, family: &str, size: f64) -> TextMetrics {
    let _ = context.save();
    context.select_font_face(family, FontSlant::Normal, FontWeight::Normal);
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

fn draw_centered_text(
    context: &Context,
    value: &str,
    x: f64,
    y: f64,
    family: &str,
    size: f64,
    align: TextAlign,
    color: (f64, f64, f64),
) {
    let _ = context.save();
    context.select_font_face(family, FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let extents = context.text_extents(value).ok();
    let advance = extents.map(|extents| extents.x_advance()).unwrap_or(0.0);
    let start = match align {
        TextAlign::Center => x - advance / 2.0,
        TextAlign::Right => x - advance,
    };
    let baseline = match extents {
        Some(extents) => y - extents.y_bearing() - extents.height() / 2.0,
        None => y,
    };
    context.move_to(start, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

fn draw_top_centered_text(
    context: &Context,
    value: &str,
    x: f64,
    top: f64,
    family: &str,
    size: f64,
    color: (f64, f64, f64),
) {
    let _ = context.save();
    context.select_font_face(family, FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let extents = context.text_extents(value).ok();
    let advance = extents.map(|extents| extents.x_advance()).unwrap_or(0.0);
    let baseline = extents
        .map(|extents| top - extents.y_bearing())
        .unwrap_or(top);
    context.move_to(x - advance / 2.0, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

fn draw_baseline_text(
    context: &Context,
    value: &str,
    x: f64,
    baseline: f64,
    family: &str,
    size: f64,
    align: TextAlign,
    color: (f64, f64, f64),
) {
    let _ = context.save();
    context.select_font_face(family, FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let advance = context
        .text_extents(value)
        .map(|extents| extents.x_advance())
        .unwrap_or(0.0);
    let start = match align {
        TextAlign::Center => x - advance / 2.0,
        TextAlign::Right => x - advance,
    };
    context.move_to(start, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

fn draw_centered_rotated_text(
    context: &Context,
    value: &str,
    x: f64,
    y: f64,
    angle: f64,
    family: &str,
    size: f64,
    color: (f64, f64, f64),
) {
    let _ = context.save();
    context.translate(x, y);
    context.rotate(angle);
    draw_centered_text(
        context,
        value,
        0.0,
        0.0,
        family,
        size,
        TextAlign::Center,
        color,
    );
    let _ = context.restore();
}

fn nice_ticks(min: f64, max: f64, target: usize) -> (Vec<f64>, f64) {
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

fn tick_decimals(step: f64) -> usize {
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

fn format_tick(value: f64, step: f64) -> String {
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

fn fill_rectangle(
    context: &Context,
    x0: f64,
    y0: f64,
    x1: f64,
    y1: f64,
    color: (f64, f64, f64),
    alpha: f64,
) {
    context.set_source_rgba(color.0, color.1, color.2, alpha);
    context.rectangle(x0.min(x1), y0.min(y1), (x1 - x0).abs(), (y1 - y0).abs());
    let _ = context.fill();
}

fn stroke_rectangle(
    context: &Context,
    x0: f64,
    y0: f64,
    x1: f64,
    y1: f64,
    color: (f64, f64, f64),
    width: f64,
) {
    context.set_source_rgb(color.0, color.1, color.2);
    context.set_line_width(width);
    context.rectangle(x0.min(x1), y0.min(y1), (x1 - x0).abs(), (y1 - y0).abs());
    let _ = context.stroke();
}

fn draw_line(
    context: &Context,
    x0: f64,
    y0: f64,
    x1: f64,
    y1: f64,
    color: (f64, f64, f64),
    width: f64,
    alpha: f64,
) {
    context.set_source_rgba(color.0, color.1, color.2, alpha);
    context.set_line_width(width);
    context.move_to(x0, y0);
    context.line_to(x1, y1);
    let _ = context.stroke();
}

fn marker_radius(area: f64) -> f64 {
    area.sqrt() / 2.0 * PT_TO_PX
}

fn draw_circle(context: &Context, x: f64, y: f64, radius: f64, color: (f64, f64, f64), alpha: f64) {
    context.set_source_rgba(color.0, color.1, color.2, alpha);
    context.new_path();
    context.arc(x, y, radius, 0.0, std::f64::consts::TAU);
    let _ = context.fill();
}

fn compute_y_limits(finite_groups: &[Vec<f64>], plot_type: &str, error_type: &str) -> (f64, f64) {
    if plot_type == "Bar" {
        let mut low = 0.0_f64;
        let mut high = 0.0_f64;
        for group in finite_groups {
            for &value in group {
                low = low.min(value);
                high = high.max(value);
            }
            if group.is_empty() {
                continue;
            }
            let mean = mean(group);
            let sd = sample_sd(group);
            let error = if error_type == "Sd" {
                sd
            } else {
                sd / (group.len() as f64).sqrt()
            };
            low = low.min(mean - error);
            high = high.max(mean + error);
        }
        if !low.is_finite() || !high.is_finite() {
            return (0.0, 1.0);
        }
        if low == 0.0 && high == 0.0 {
            return (-0.055, 0.055);
        }
        if low >= 0.0 {
            high += 0.05 * (high - low);
        } else if high <= 0.0 {
            low -= 0.05 * (high - low);
        } else {
            let pad = 0.05 * (high - low);
            low -= pad;
            high += pad;
        }
        return (low, high);
    }

    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    for group in finite_groups {
        for &value in group {
            low = low.min(value);
            high = high.max(value);
        }
    }
    if !low.is_finite() || !high.is_finite() {
        return (0.0, 1.0);
    }
    if low == high {
        let pad = 0.055 * low.abs().max(1.0);
        return (low - pad, high + pad);
    }
    let pad = 0.05 * (high - low);
    (low - pad, high + pad)
}

fn compute_x_limits(plot_type: &str, groups: usize) -> (f64, f64) {
    let count = groups as f64;
    match plot_type {
        "Violin" => {
            let width = 0.7;
            let margin = 0.05 * ((count - 1.0) + width);
            (-width / 2.0 - margin, count - 1.0 + width / 2.0 + margin)
        }
        "Swarm" => (-0.6, count - 0.4),
        _ => (-0.5, count - 0.5),
    }
}

fn render_grouped_png(
    groups: &[(String, Vec<f64>)],
    plot_type: &str,
    error_type: &str,
    title: &str,
    out_png: &Path,
) -> Result<(), String> {
    let names: Vec<&str> = groups.iter().map(|(name, _)| name.as_str()).collect();
    let finite_groups: Vec<Vec<f64>> = groups
        .iter()
        .map(|(_, values)| finite_values(values))
        .collect();
    let positions: Vec<f64> = (0..names.len()).map(|index| index as f64).collect();
    let (y_min, y_max) = compute_y_limits(&finite_groups, plot_type, error_type);
    let (x_min, x_max) = compute_x_limits(plot_type, names.len());
    let (y_ticks, y_step) = nice_ticks(y_min, y_max, 6);
    let y_tick_labels: Vec<String> = y_ticks
        .iter()
        .map(|value| format_tick(*value, y_step))
        .collect();

    let width_in = (names.len() as f64 * 0.9).max(6.4);
    let height_in = 5.2;
    let width = (width_in * DPI).round() as i32;
    let height = (height_in * DPI).round() as i32;

    let title_size = 12.0 * PT_TO_PX;
    let axis_label_size = 10.0 * PT_TO_PX;
    let tick_label_size = 10.0 * PT_TO_PX;
    let tick_length = 3.5 * PT_TO_PX;
    let tick_pad = 3.5 * PT_TO_PX;
    let label_pad = 4.0 * PT_TO_PX;
    let title_pad = 6.0 * PT_TO_PX;
    let figure_pad = 1.08 * 10.0 * PT_TO_PX;

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_metrics =
        (!title.is_empty()).then(|| measure_text(&scratch, title, "Sans", title_size));
    let y_label_metrics = measure_text(&scratch, "Value", "Sans", axis_label_size);
    let max_y_tick_width = y_tick_labels
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", tick_label_size).width)
        .fold(0.0_f64, f64::max);
    let max_x_tick_height = names
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", tick_label_size).height)
        .fold(0.0_f64, f64::max);
    let max_x_name_width = names
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", tick_label_size).width)
        .fold(0.0_f64, f64::max);
    drop(scratch);
    drop(scratch_surface);

    let top_margin = match &title_metrics {
        Some(metrics) => figure_pad + title_pad + (-metrics.y_bearing),
        None => figure_pad,
    };
    let left_margin = (figure_pad
        + y_label_metrics.height
        + label_pad
        + max_y_tick_width
        + tick_pad
        + tick_length)
        .max(figure_pad + max_x_name_width * 0.5 + tick_pad + tick_length);
    let bottom_margin = figure_pad + max_x_tick_height + tick_pad + tick_length;
    let right_margin = figure_pad + max_x_name_width * 0.5;

    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let plot_left = left_margin;
    let plot_right = width as f64 - right_margin;
    let plot_top = top_margin;
    let plot_bottom = height as f64 - bottom_margin;
    let map_x =
        |value: f64| plot_left + (value - x_min) / (x_max - x_min) * (plot_right - plot_left);
    let map_y =
        |value: f64| plot_bottom - (value - y_min) / (y_max - y_min) * (plot_bottom - plot_top);

    let _ = context.save();
    context.rectangle(
        plot_left,
        plot_top,
        plot_right - plot_left,
        plot_bottom - plot_top,
    );
    context.clip();

    match plot_type {
        "Bar" => {
            let bar_half = 0.31;
            for (index, group) in finite_groups.iter().enumerate() {
                if group.is_empty() {
                    continue;
                }
                let position = positions[index];
                let mean = mean(group);
                let sd = sample_sd(group);
                let error = if error_type == "Sd" {
                    sd
                } else {
                    sd / (group.len() as f64).sqrt()
                };
                let zero = map_y(0.0);
                let top = map_y(mean);
                fill_rectangle(
                    &context,
                    map_x(position - bar_half),
                    zero.min(top),
                    map_x(position + bar_half),
                    zero.max(top),
                    BAR_COLOR,
                    0.85,
                );
                let center_x = map_x(position);
                let upper = map_y(mean + error);
                let lower = map_y(mean - error);
                draw_line(
                    &context,
                    center_x,
                    lower,
                    center_x,
                    upper,
                    ERROR_COLOR,
                    1.0 * PT_TO_PX,
                    1.0,
                );
                let cap_half = 4.0 * PT_TO_PX;
                draw_line(
                    &context,
                    center_x - cap_half,
                    upper,
                    center_x + cap_half,
                    upper,
                    ERROR_COLOR,
                    1.0 * PT_TO_PX,
                    1.0,
                );
                draw_line(
                    &context,
                    center_x - cap_half,
                    lower,
                    center_x + cap_half,
                    lower,
                    ERROR_COLOR,
                    1.0 * PT_TO_PX,
                    1.0,
                );
            }
            for (index, group) in finite_groups.iter().enumerate() {
                for &value in group {
                    draw_circle(
                        &context,
                        map_x(positions[index]),
                        map_y(value),
                        marker_radius(12.0),
                        POINT_DARK,
                        0.5,
                    );
                }
            }
        }
        "Box" => {
            let half_width = 0.55 / 2.0;
            let cap_half = 0.5 * 0.55 / 2.0;
            for (index, group) in finite_groups.iter().enumerate() {
                let Some(stats) = box_stats(group) else {
                    continue;
                };
                let position = positions[index];
                let center_x = map_x(position);
                draw_line(
                    &context,
                    center_x,
                    map_y(stats.q3),
                    center_x,
                    map_y(stats.whishi),
                    BLACK,
                    1.0 * PT_TO_PX,
                    1.0,
                );
                draw_line(
                    &context,
                    center_x,
                    map_y(stats.q1),
                    center_x,
                    map_y(stats.whislo),
                    BLACK,
                    1.0 * PT_TO_PX,
                    1.0,
                );
                draw_line(
                    &context,
                    map_x(position - cap_half),
                    map_y(stats.whishi),
                    map_x(position + cap_half),
                    map_y(stats.whishi),
                    BLACK,
                    1.0 * PT_TO_PX,
                    1.0,
                );
                draw_line(
                    &context,
                    map_x(position - cap_half),
                    map_y(stats.whislo),
                    map_x(position + cap_half),
                    map_y(stats.whislo),
                    BLACK,
                    1.0 * PT_TO_PX,
                    1.0,
                );
                let left = map_x(position - half_width);
                let right = map_x(position + half_width);
                let top = map_y(stats.q3);
                let bottom = map_y(stats.q1);
                fill_rectangle(&context, left, top, right, bottom, BOX_FILL, 1.0);
                stroke_rectangle(&context, left, top, right, bottom, BLACK, 1.0 * PT_TO_PX);
                draw_line(
                    &context,
                    left,
                    map_y(stats.med),
                    right,
                    map_y(stats.med),
                    MEDIAN_COLOR,
                    1.0 * PT_TO_PX,
                    1.0,
                );
                for &flier in &stats.fliers {
                    draw_circle(
                        &context,
                        center_x,
                        map_y(flier),
                        3.0 / 2.0 * PT_TO_PX,
                        BLACK,
                        1.0,
                    );
                }
            }
        }
        "Violin" => {
            for (index, group) in finite_groups.iter().enumerate() {
                if group.is_empty() {
                    continue;
                }
                let position = positions[index];
                if let Some((coords, widths)) = kde_density(group) {
                    let mut first = true;
                    for (coordinate, width) in coords.iter().zip(widths.iter()) {
                        let point_x = map_x(position - 0.35 * width);
                        let point_y = map_y(*coordinate);
                        if first {
                            context.move_to(point_x, point_y);
                            first = false;
                        } else {
                            context.line_to(point_x, point_y);
                        }
                    }
                    for (coordinate, width) in coords.iter().zip(widths.iter()).rev() {
                        context.line_to(map_x(position + 0.35 * width), map_y(*coordinate));
                    }
                    let _ = context.close_path();
                    context.set_source_rgba(VIOLIN_FILL.0, VIOLIN_FILL.1, VIOLIN_FILL.2, 0.85);
                    let _ = context.fill();
                }
                let mean_value = mean(group);
                let minimum = group.iter().copied().fold(f64::INFINITY, f64::min);
                let maximum = group.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                let half_line = 0.25 * 0.7;
                for value in [mean_value, minimum, maximum] {
                    draw_line(
                        &context,
                        map_x(position - half_line),
                        map_y(value),
                        map_x(position + half_line),
                        map_y(value),
                        VIOLIN_LINE,
                        1.0 * PT_TO_PX,
                        1.0,
                    );
                }
                draw_line(
                    &context,
                    map_x(position),
                    map_y(minimum),
                    map_x(position),
                    map_y(maximum),
                    VIOLIN_LINE,
                    1.0 * PT_TO_PX,
                    1.0,
                );
            }
        }
        _ => {
            let mut rng = Lcg::new(7);
            for (index, group) in finite_groups.iter().enumerate() {
                for &value in group {
                    let jitter = rng.uniform(-0.16, 0.16);
                    draw_circle(
                        &context,
                        map_x(positions[index] + jitter),
                        map_y(value),
                        marker_radius(16.0),
                        SWARM_COLOR,
                        0.75,
                    );
                }
            }
        }
    }
    let _ = context.restore();

    context.set_source_rgb(0.0, 0.0, 0.0);
    context.set_line_width(0.8 * PT_TO_PX);
    context.move_to(plot_left, plot_top);
    context.line_to(plot_left, plot_bottom);
    context.line_to(plot_right, plot_bottom);
    let _ = context.stroke();

    for (index, value) in y_ticks.iter().enumerate() {
        let y = map_y(*value);
        context.move_to(plot_left - tick_length, y);
        context.line_to(plot_left, y);
        let _ = context.stroke();
        draw_centered_text(
            &context,
            &y_tick_labels[index],
            plot_left - tick_length - tick_pad,
            y,
            "Sans",
            tick_label_size,
            TextAlign::Right,
            BLACK,
        );
    }
    let x_tick_top = plot_bottom + tick_length + tick_pad;
    for (index, name) in names.iter().enumerate() {
        let x = map_x(positions[index]);
        context.move_to(x, plot_bottom);
        context.line_to(x, plot_bottom + tick_length);
        let _ = context.stroke();
        draw_top_centered_text(
            &context,
            name,
            x,
            x_tick_top,
            "Sans",
            tick_label_size,
            BLACK,
        );
    }

    draw_centered_rotated_text(
        &context,
        "Value",
        figure_pad + y_label_metrics.height / 2.0,
        (plot_top + plot_bottom) / 2.0,
        -std::f64::consts::FRAC_PI_2,
        "Sans",
        axis_label_size,
        BLACK,
    );
    if !title.is_empty() {
        draw_baseline_text(
            &context,
            title,
            (plot_left + plot_right) / 2.0,
            plot_top - title_pad,
            "Sans",
            title_size,
            TextAlign::Center,
            BLACK,
        );
    }

    drop(context);
    surface.flush();
    let mut file = File::create(out_png).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())
}

pub(crate) fn resolve_output_path(table: &Path, output: &str) -> PathBuf {
    let output = output.trim();
    let mut path = if output.is_empty() || Path::new(output).is_dir() {
        let directory = if output.is_empty() {
            let directory = python_dirname(&table.to_string_lossy());
            if directory.is_empty() {
                ".".to_string()
            } else {
                directory
            }
        } else {
            output.to_string()
        };
        Path::new(&directory).join("GroupedDistribution.png")
    } else {
        PathBuf::from(output)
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

pub(crate) fn grouped_distribution(
    table_path: &Path,
    out_png: &Path,
    has_header: bool,
    order: &str,
    plot_type: &str,
    error_type: &str,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<GroupedDistStats, String> {
    if !table_path.is_file() {
        return Err(format!("Table not found: {}", table_path.display()));
    }
    if !ORDERS.contains(&order) {
        return Err(format!("Unknown group order: {order}"));
    }
    if !PLOT_TYPES.contains(&plot_type) {
        return Err(format!("Unknown plot type: {plot_type}"));
    }
    if !ERROR_TYPES.contains(&error_type) {
        return Err(format!("Unknown error type: {error_type}"));
    }
    let groups = read_groups(table_path, has_header, order)?;
    render_grouped_png(&groups, plot_type, error_type, title, out_png)?;
    let samples: usize = groups.iter().map(|(_, values)| values.len()).sum();
    log(&format!(
        "{PREFIX} {} group(s), {plot_type} plot",
        groups.len()
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(GroupedDistStats {
        out_path: out_png.to_string_lossy().into_owned(),
        groups: groups.len(),
        samples,
        plot_type: plot_type.to_string(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Grouped Distribution page is missing widget #{name}"))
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
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let header_check = widget::<gtk::CheckButton>(builder, "header_check")?;
    let order_dropdown = widget::<gtk::DropDown>(builder, "order_dropdown")?;
    let type_dropdown = widget::<gtk::DropDown>(builder, "type_dropdown")?;
    let error_dropdown = widget::<gtk::DropDown>(builder, "error_dropdown")?;
    let title_entry = widget::<gtk::Entry>(builder, "title_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &input_btn,
        &input_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Grouped Data Table",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Distribution Plot PNG",
    );
    bind_drop_target(&input_entry);
    bind_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let table = input_entry.text().trim().to_string();
        if table.is_empty() || !Path::new(&table).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a data table."),
            );
            return;
        }
        let output_path = resolve_output_path(Path::new(&table), &output_entry.text());
        let order_index = (order_dropdown.selected() as usize).min(ORDERS.len() - 1);
        let type_index = (type_dropdown.selected() as usize).min(PLOT_TYPES.len() - 1);
        let error_index = (error_dropdown.selected() as usize).min(ERROR_TYPES.len() - 1);
        let order = ORDERS[order_index].to_string();
        let plot_type = PLOT_TYPES[type_index].to_string();
        let error_type = ERROR_TYPES[error_index].to_string();
        let has_header = header_check.is_active();
        let title = title_entry.text().trim().to_string();
        append_log(&log_textview, &format!("{PREFIX} Plotting {table} ..."));
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                grouped_distribution(
                    Path::new(&table),
                    &output_path,
                    has_header,
                    &order,
                    &plot_type,
                    &error_type,
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Grouped Distribution Plot\nGroups: {}\nValues: {}\nPlot type: {}\nOutput: {}\n",
                            stats.groups, stats.samples, stats.plot_type, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Grouped Distribution Plot\n\nError:\n{error}\n"),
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
    use flate2::Compression;
    use flate2::write::GzEncoder;
    use std::io::Write;
    use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-grouped-{}-{}-{}",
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

    fn sample_table(path: &Path, header: bool) {
        let mut text = String::new();
        if header {
            text.push_str("group\tvalue\n");
        }
        text.push_str("A\t1\nA\t2\nA\t3\nB\t2\nB\t3\nB\t4\nC\t5\nC\t6\nC\t7\n");
        fs::write(path, text).unwrap();
    }

    #[test]
    fn reads_groups_with_header_order_and_gzip() {
        let work = temp_dir("read");
        let input = work.join("groups.tsv");
        fs::write(
            &input,
            "# comment\n\nname\tvalue\nB\t2\nA\t1\nB\t3\nA\t4\nshort\nbad\tx\n",
        )
        .unwrap();
        let groups = read_groups(&input, true, "Input").unwrap();
        assert_eq!(
            groups,
            vec![
                ("B".to_string(), vec![2.0, 3.0]),
                ("A".to_string(), vec![1.0, 4.0]),
            ]
        );
        let sorted = read_groups(&input, true, "Alphabetical").unwrap();
        assert_eq!(sorted[0].0, "A");
        assert_eq!(sorted[1].0, "B");

        let gz = work.join("groups.tsv.gz");
        let mut encoder = GzEncoder::new(File::create(&gz).unwrap(), Compression::default());
        encoder.write_all(b"B\t2\nB\t3\nA\t1\nA\t4\n").unwrap();
        encoder.finish().unwrap();
        assert_eq!(read_groups(&gz, false, "Input").unwrap().len(), 2);

        fs::write(&input, "A\t1\n").unwrap();
        assert_eq!(
            read_groups(&input, false, "Input").unwrap_err(),
            "Group \"A\" needs at least 2 replicates (n>=2)."
        );
        fs::write(&input, "# nothing\n").unwrap();
        assert_eq!(
            read_groups(&input, false, "Input").unwrap_err(),
            "No valid data rows (need group<TAB>value)."
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn computes_python_statistics_and_box_whiskers() {
        let values = [1.0, 2.0, 3.0];
        assert_eq!(mean(&values), 2.0);
        assert!((sample_sd(&values) - 1.0).abs() < 1e-12);
        assert!((percentile(&[1.0, 2.0, 3.0, 4.0], 0.25) - 1.75).abs() < 1e-12);
        let stats = box_stats(&[1.0, 2.0, 3.0, 4.0, 100.0]).unwrap();
        assert_eq!(stats.q1, 2.0);
        assert_eq!(stats.med, 3.0);
        assert_eq!(stats.q3, 4.0);
        assert_eq!(stats.whislo, 1.0);
        assert_eq!(stats.whishi, 4.0);
        assert_eq!(stats.fliers, vec![100.0]);

        let (coords, widths) = kde_density(&[1.0, 2.0, 3.0, 4.0]).unwrap();
        assert_eq!(coords.len(), 100);
        assert_eq!(widths.len(), 100);
        assert!((widths.iter().copied().fold(0.0, f64::max) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn renders_all_plot_types() {
        let work = temp_dir("render");
        let input = work.join("groups.tsv");
        sample_table(&input, true);
        for plot_type in ["Bar", "Box", "Violin", "Swarm"] {
            let output = work.join(format!("{plot_type}.png"));
            let mut logs = Vec::new();
            let stats = grouped_distribution(
                &input,
                &output,
                true,
                "Input",
                plot_type,
                if plot_type == "Bar" { "Sd" } else { "Sem" },
                "Test Distribution",
                &mut |message| logs.push(message.to_string()),
            )
            .unwrap();
            assert_eq!(stats.groups, 3);
            assert_eq!(stats.samples, 9);
            assert_eq!(stats.plot_type, plot_type);
            assert!(logs.contains(&format!("[GroupedDist] 3 group(s), {plot_type} plot")));
            assert!(logs.contains(&format!("[GroupedDist] Wrote {}", output.display())));
            assert_eq!(png_dimensions(&output), (960, 780));
        }

        let single = work.join("single.tsv");
        fs::write(&single, "A\t1\n").unwrap();
        let error = grouped_distribution(
            &single,
            &work.join("bad.png"),
            false,
            "Input",
            "Bar",
            "Sem",
            "",
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(error, "Group \"A\" needs at least 2 replicates (n>=2).");
        let error = grouped_distribution(
            &input,
            &work.join("bad.png"),
            true,
            "Reverse",
            "Bar",
            "Sem",
            "",
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(error, "Unknown group order: Reverse");
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn output_paths_and_errors_match_python_rules() {
        let work = temp_dir("output");
        let table = work.join("table.tsv");
        assert_eq!(
            resolve_output_path(&table, ""),
            work.join("GroupedDistribution.png")
        );
        assert_eq!(
            resolve_output_path(&table, &work.to_string_lossy()),
            work.join("GroupedDistribution.png")
        );
        assert_eq!(
            resolve_output_path(&table, &work.join("custom").to_string_lossy()),
            work.join("custom.png")
        );
        assert_eq!(
            resolve_output_path(&table, &work.join("custom.PNG").to_string_lossy()),
            work.join("custom.PNG")
        );
        let error = grouped_distribution(
            &work.join("missing.tsv"),
            &work.join("out.png"),
            false,
            "Input",
            "Bar",
            "Sem",
            "",
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(
            error,
            format!("Table not found: {}", work.join("missing.tsv").display())
        );
        let _ = fs::remove_dir_all(work);
    }
}
