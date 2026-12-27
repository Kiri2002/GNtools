use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Antialias, Context, FontSlant, FontWeight, Format, ImageSurface};
use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::expression_plot::read_matrix;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[HeatMap]";
const COLORMAPS: [&str; 5] = ["Viridis", "RdBu", "Coolwarm", "YlGnBu", "Magma"];
const COLORMAP_STOPS: usize = 17;

const fn rgb(value: u32) -> (f64, f64, f64) {
    (
        ((value >> 16) & 0xff) as f64 / 255.0,
        ((value >> 8) & 0xff) as f64 / 255.0,
        (value & 0xff) as f64 / 255.0,
    )
}

const VIRIDIS: [(f64, f64, f64); COLORMAP_STOPS] = [
    rgb(0x440154),
    rgb(0x48186a),
    rgb(0x472d7b),
    rgb(0x424086),
    rgb(0x3b528b),
    rgb(0x33638d),
    rgb(0x2c728e),
    rgb(0x26828e),
    rgb(0x21918c),
    rgb(0x1fa088),
    rgb(0x28ae80),
    rgb(0x3fbc73),
    rgb(0x5ec962),
    rgb(0x84d44b),
    rgb(0xaddc30),
    rgb(0xd8e219),
    rgb(0xfde725),
];

const RDBU: [(f64, f64, f64); COLORMAP_STOPS] = [
    rgb(0x67001f),
    rgb(0x960f27),
    rgb(0xbb2a34),
    rgb(0xd25849),
    rgb(0xe58368),
    rgb(0xf5ac8b),
    rgb(0xfbceb7),
    rgb(0xfbe6da),
    rgb(0xf6f7f7),
    rgb(0xdeebf2),
    rgb(0xc0dceb),
    rgb(0x98c8e0),
    rgb(0x68abd0),
    rgb(0x3e8cbf),
    rgb(0x2870b1),
    rgb(0x15508d),
    rgb(0x053061),
];

const COOLWARM: [(f64, f64, f64); COLORMAP_STOPS] = [
    rgb(0x3b4cc0),
    rgb(0x4e68d8),
    rgb(0x6282ea),
    rgb(0x779af7),
    rgb(0x8db0fe),
    rgb(0xa3c2fe),
    rgb(0xb9d0f9),
    rgb(0xccd9ed),
    rgb(0xdddcdc),
    rgb(0xecd3c5),
    rgb(0xf5c4ac),
    rgb(0xf7b093),
    rgb(0xf4987a),
    rgb(0xeb7d62),
    rgb(0xdd5f4b),
    rgb(0xca3b37),
    rgb(0xb40426),
];

const YLGNBU: [(f64, f64, f64); COLORMAP_STOPS] = [
    rgb(0xffffd9),
    rgb(0xf6fbc5),
    rgb(0xedf8b1),
    rgb(0xdaf0b3),
    rgb(0xc6e9b4),
    rgb(0xa2dbb8),
    rgb(0x7ecdbb),
    rgb(0x5fc1c0),
    rgb(0x40b5c4),
    rgb(0x2ea3c2),
    rgb(0x1d90c0),
    rgb(0x2076b3),
    rgb(0x225da8),
    rgb(0x24489d),
    rgb(0x243392),
    rgb(0x162874),
    rgb(0x081d58),
];

const MAGMA: [(f64, f64, f64); COLORMAP_STOPS] = [
    rgb(0x000004),
    rgb(0x0a0822),
    rgb(0x1d1147),
    rgb(0x36106b),
    rgb(0x51127c),
    rgb(0x6a1c81),
    rgb(0x832681),
    rgb(0x9c2e7f),
    rgb(0xb73779),
    rgb(0xd0416f),
    rgb(0xe75263),
    rgb(0xf56b5c),
    rgb(0xfc8961),
    rgb(0xfea772),
    rgb(0xfec488),
    rgb(0xfde2a3),
    rgb(0xfcfdbf),
];

const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);

#[derive(Clone, Copy)]
enum TextAlign {
    Left,
    Center,
    Right,
}

struct TextMetrics {
    width: f64,
    height: f64,
    y_bearing: f64,
}

#[derive(Debug, Clone)]
pub(crate) struct HeatMapStats {
    pub out_path: String,
    pub rows: usize,
    pub columns: usize,
    pub scaled: bool,
}

fn colormap_stops(name: &str) -> Option<&'static [(f64, f64, f64); COLORMAP_STOPS]> {
    match name {
        "Viridis" => Some(&VIRIDIS),
        "RdBu" => Some(&RDBU),
        "Coolwarm" => Some(&COOLWARM),
        "YlGnBu" => Some(&YLGNBU),
        "Magma" => Some(&MAGMA),
        _ => None,
    }
}

fn colormap_color(stops: &[(f64, f64, f64)], t: f64) -> (f64, f64, f64) {
    let t = t.clamp(0.0, 1.0);
    let position = t * (stops.len() - 1) as f64;
    let lower = position.floor() as usize;
    let upper = (lower + 1).min(stops.len() - 1);
    let fraction = position - lower as f64;
    let first = stops[lower];
    let second = stops[upper];
    (
        first.0 + (second.0 - first.0) * fraction,
        first.1 + (second.1 - first.1) * fraction,
        first.2 + (second.2 - first.2) * fraction,
    )
}

pub(crate) fn scale_rows(values: &[Vec<f64>]) -> Vec<Vec<f64>> {
    values
        .iter()
        .map(|row| {
            if row.is_empty() {
                return Vec::new();
            }
            let count = row.len() as f64;
            let mean = row.iter().sum::<f64>() / count;
            let variance = row
                .iter()
                .map(|value| (value - mean) * (value - mean))
                .sum::<f64>()
                / count;
            let std = variance.sqrt();
            let divisor = if std == 0.0 { 1.0 } else { std };
            row.iter().map(|value| (value - mean) / divisor).collect()
        })
        .collect()
}

fn color_limits(values: &[Vec<f64>]) -> (f64, f64) {
    let mut minimum = f64::INFINITY;
    let mut maximum = f64::NEG_INFINITY;
    let mut any = false;
    for row in values {
        for value in row {
            if value.is_finite() {
                any = true;
                minimum = minimum.min(*value);
                maximum = maximum.max(*value);
            }
        }
    }
    if !any {
        return (-0.1, 0.1);
    }
    if minimum == maximum {
        let delta = if minimum == 0.0 {
            0.1
        } else {
            minimum.abs() * 0.1
        };
        return (minimum - delta, minimum + delta);
    }
    (minimum, maximum)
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
    let advance = extents.map(|value| value.x_advance()).unwrap_or(0.0);
    let start = match align {
        TextAlign::Left => x,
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
        .map(|value| value.x_advance())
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

fn draw_rotated_top_right_text(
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
    context.select_font_face(family, FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let extents = context.text_extents(value).ok();
    let advance = extents.map(|value| value.x_advance()).unwrap_or(0.0);
    let baseline = extents.map(|value| -value.y_bearing()).unwrap_or(0.0);
    context.move_to(-advance, baseline);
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

fn fill_rectangle(context: &Context, x0: f64, y0: f64, x1: f64, y1: f64, color: (f64, f64, f64)) {
    context.rectangle(x0.min(x1), y0.min(y1), (x1 - x0).abs(), (y1 - y0).abs());
    context.set_source_rgb(color.0, color.1, color.2);
    let _ = context.fill();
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

fn render_heatmap_png(
    column_names: &[String],
    row_names: &[String],
    values: &[Vec<f64>],
    out_png: &Path,
    colormap: &str,
    title: &str,
    scaled: bool,
    border_color: (f64, f64, f64),
    border_width: f64,
    max_height: f64,
) -> Result<(), String> {
    let stops = colormap_stops(colormap).ok_or_else(|| format!("Unknown colormap: {colormap}"))?;
    let (vmin, vmax) = color_limits(values);
    let (color_ticks, color_step) = nice_ticks(vmin, vmax, 8);
    let color_labels: Vec<String> = color_ticks
        .iter()
        .map(|value| format_tick(*value, color_step))
        .collect();
    let rows = row_names.len();
    let columns = column_names.len();
    let width_in = 4.0_f64.max((columns as f64 * 0.6 + 2.4).min(18.0));
    let height_in = 3.0_f64.max((rows as f64 * 0.24 + 1.6).min(max_height));
    let width = (width_in * DPI).round() as i32;
    let height = (height_in * DPI).round() as i32;

    let title_size = 12.0 * PT_TO_PX;
    let tick_label_size = 8.0 * PT_TO_PX;
    let color_label_size = 10.0 * PT_TO_PX;
    let tick_length = 3.5 * PT_TO_PX;
    let tick_pad = 3.5 * PT_TO_PX;
    let label_pad = 4.0 * PT_TO_PX;
    let title_pad = 6.0 * PT_TO_PX;
    let figure_pad = 1.08 * 10.0 * PT_TO_PX;

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_metrics = if title.is_empty() {
        None
    } else {
        Some(measure_text(&scratch, title, "Sans", title_size))
    };
    let max_row_label_width = row_names
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", tick_label_size).width)
        .fold(0.0_f64, f64::max);
    let diagonal = std::f64::consts::FRAC_1_SQRT_2;
    let max_column_label_extent = column_names
        .iter()
        .map(|label| {
            let metrics = measure_text(&scratch, label, "Sans", tick_label_size);
            (metrics.width + metrics.height) * diagonal
        })
        .fold(0.0_f64, f64::max);
    let color_label_text = if scaled { "Scaled value" } else { "Value" };
    let color_label_metrics = measure_text(&scratch, color_label_text, "Sans", color_label_size);
    let max_color_tick_width = color_labels
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", color_label_size).width)
        .fold(0.0_f64, f64::max);
    drop(scratch);
    drop(scratch_surface);

    let top_margin = figure_pad
        + title_metrics
            .as_ref()
            .map(|metrics| title_pad + (-metrics.y_bearing))
            .unwrap_or(0.0);
    let left_margin = figure_pad + max_row_label_width + tick_pad + tick_length;
    let bottom_margin = figure_pad + max_column_label_extent + tick_pad + tick_length;
    let right_decor = figure_pad
        + color_label_metrics.height
        + label_pad
        + max_color_tick_width
        + tick_pad
        + tick_length;
    let original_width = (width as f64 - left_margin - right_decor).max(1.0);
    let main_width = original_width * 0.95;
    let colorbar_gap = original_width * 0.02;
    let colorbar_width = original_width * 0.03;

    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let plot_left = left_margin;
    let plot_top = top_margin;
    let plot_right = plot_left + main_width;
    let plot_bottom = height as f64 - bottom_margin;
    let plot_height = (plot_bottom - plot_top).max(1.0);
    let colorbar_x = plot_right + colorbar_gap;
    let colorbar_height = (colorbar_width * 20.0).min(plot_height);
    let colorbar_y = plot_top + (plot_height - colorbar_height) / 2.0;
    let colorbar_bottom = colorbar_y + colorbar_height;

    let x_min = -0.5;
    let x_max = if columns > 0 {
        columns as f64 - 0.5
    } else {
        0.5
    };
    let y_min = -0.5;
    let y_max = rows as f64 - 0.5;
    let map_x =
        |value: f64| plot_left + (value - x_min) / (x_max - x_min) * (plot_right - plot_left);
    let map_y =
        |value: f64| plot_top + (value - y_min) / (y_max - y_min) * (plot_bottom - plot_top);
    let map_color = |value: f64| colorbar_bottom - (value - vmin) / (vmax - vmin) * colorbar_height;

    let _ = context.save();
    context.rectangle(plot_left, plot_top, main_width, plot_height);
    context.clip();
    context.set_antialias(Antialias::None);
    for (row_index, row) in values.iter().enumerate() {
        for (column_index, value) in row.iter().enumerate() {
            if !value.is_finite() {
                continue;
            }
            let t = (value - vmin) / (vmax - vmin);
            let color = colormap_color(stops, t);
            fill_rectangle(
                &context,
                map_x(column_index as f64 - 0.5),
                map_y(row_index as f64 - 0.5),
                map_x(column_index as f64 + 0.5),
                map_y(row_index as f64 + 0.5),
                color,
            );
        }
    }
    let _ = context.restore();

    context.set_source_rgb(border_color.0, border_color.1, border_color.2);
    context.set_line_width(border_width * PT_TO_PX);
    context.rectangle(plot_left, plot_top, main_width, plot_height);
    let _ = context.stroke();

    for index in 0..columns {
        let x = map_x(index as f64);
        let top = plot_bottom + tick_length + tick_pad;
        context.move_to(x, plot_bottom);
        context.line_to(x, plot_bottom + tick_length);
        let _ = context.stroke();
        draw_rotated_top_right_text(
            &context,
            &column_names[index],
            x,
            top,
            -std::f64::consts::FRAC_PI_4,
            "Sans",
            tick_label_size,
            BLACK,
        );
    }
    for index in 0..rows {
        let y = map_y(index as f64);
        context.move_to(plot_left - tick_length, y);
        context.line_to(plot_left, y);
        let _ = context.stroke();
        draw_centered_text(
            &context,
            &row_names[index],
            plot_left - tick_length - tick_pad,
            y,
            "Sans",
            tick_label_size,
            TextAlign::Right,
            BLACK,
        );
    }

    let _ = context.save();
    context.rectangle(colorbar_x, colorbar_y, colorbar_width, colorbar_height);
    context.clip();
    context.set_antialias(Antialias::None);
    let bands = 512usize;
    for band in 0..bands {
        let t0 = band as f64 / bands as f64;
        let t1 = (band + 1) as f64 / bands as f64;
        let color = colormap_color(stops, (t0 + t1) / 2.0);
        let bottom = colorbar_bottom - t0 * colorbar_height;
        let top = colorbar_bottom - t1 * colorbar_height;
        fill_rectangle(
            &context,
            colorbar_x,
            top,
            colorbar_x + colorbar_width,
            bottom + 0.5,
            color,
        );
    }
    let _ = context.restore();
    context.set_source_rgb(0.0, 0.0, 0.0);
    context.set_line_width(0.8 * PT_TO_PX);
    context.rectangle(colorbar_x, colorbar_y, colorbar_width, colorbar_height);
    let _ = context.stroke();
    for (index, value) in color_ticks.iter().enumerate() {
        let y = map_color(*value);
        context.move_to(colorbar_x + colorbar_width, y);
        context.line_to(colorbar_x + colorbar_width + tick_length, y);
        let _ = context.stroke();
        draw_centered_text(
            &context,
            &color_labels[index],
            colorbar_x + colorbar_width + tick_length + tick_pad,
            y,
            "Sans",
            color_label_size,
            TextAlign::Left,
            BLACK,
        );
    }
    draw_centered_rotated_text(
        &context,
        color_label_text,
        colorbar_x
            + colorbar_width
            + tick_length
            + tick_pad
            + max_color_tick_width
            + label_pad
            + color_label_metrics.height / 2.0,
        (colorbar_y + colorbar_bottom) / 2.0,
        -std::f64::consts::FRAC_PI_2,
        "Sans",
        color_label_size,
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

pub(crate) fn render_cubic_heatmap_png(
    column_names: &[String],
    row_names: &[String],
    values: &[Vec<f64>],
    out_png: &Path,
    title: &str,
) -> Result<(), String> {
    render_heatmap_png(
        column_names,
        row_names,
        values,
        out_png,
        "Viridis",
        title,
        false,
        rgb(0x333333),
        1.2,
        26.0,
    )
}

pub(crate) struct LayoutStrip {
    pub indices: Vec<Option<usize>>,
    pub labels: Vec<String>,
}

/// Render the sample-layout heatmap: one Cairo axes per layout row, a shared
/// Viridis color scale, row labels on every strip, and a tight-cropped canvas
/// like Matplotlib's bbox_inches="tight".
pub(crate) fn render_layout_heatmap_png(
    row_names: &[String],
    values: &[Vec<f64>],
    strips: &[LayoutStrip],
    out_png: &Path,
    title: &str,
) -> Result<(), String> {
    let stops = colormap_stops("Viridis").expect("Viridis colormap is built in");
    let rows = row_names.len();
    let strip_count = strips.len().max(1);

    let mut finite_min = f64::INFINITY;
    let mut finite_max = f64::NEG_INFINITY;
    for row in values {
        for value in row {
            if value.is_finite() {
                finite_min = finite_min.min(*value);
                finite_max = finite_max.max(*value);
            }
        }
    }
    // Matplotlib's colorbar expands a singular finite range, while an
    // all-nonfinite matrix keeps the imshow fallback limits (0, 1).
    let (vmin, vmax) = if finite_min.is_finite() {
        if finite_min == finite_max {
            let delta = if finite_min == 0.0 {
                0.1
            } else {
                finite_min.abs() * 0.1
            };
            (finite_min - delta, finite_min + delta)
        } else {
            (finite_min, finite_max)
        }
    } else {
        (0.0, 1.0)
    };

    let max_layout_columns = strips
        .iter()
        .map(|strip| strip.indices.len())
        .max()
        .unwrap_or(0);
    let width_in = 4.0_f64.max((max_layout_columns as f64 * 0.55 + 2.0).min(20.0));
    let height_in = 3.0_f64.max((rows as f64 * 0.22 + strips.len() as f64 * 0.9).min(26.0));
    let figure_width = (width_in * DPI).round();
    let figure_height = (height_in * DPI).round();

    let title_size = 12.0 * PT_TO_PX;
    let row_label_size = 6.0 * PT_TO_PX;
    let column_label_size = 7.0 * PT_TO_PX;
    let color_label_size = 10.0 * PT_TO_PX;
    let tick_length = 3.5 * PT_TO_PX;
    let tick_pad = 3.5 * PT_TO_PX;
    let label_pad = 4.0 * PT_TO_PX;
    let title_pad = 6.0 * PT_TO_PX;
    let pad = 0.1 * DPI;

    let (color_ticks, color_step) = nice_ticks(vmin, vmax, 4);
    let color_labels: Vec<String> = color_ticks
        .iter()
        .map(|value| format_tick(*value, color_step))
        .collect();
    let color_label_text = "Value";

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_metrics = if title.is_empty() {
        None
    } else {
        Some(measure_text(&scratch, title, "Sans", title_size))
    };
    let max_row_label_width = row_names
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", row_label_size).width)
        .fold(0.0_f64, f64::max);
    let color_label_metrics = measure_text(&scratch, color_label_text, "Sans", color_label_size);
    let max_color_tick_width = color_labels
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", color_label_size).width)
        .fold(0.0_f64, f64::max);
    let max_color_tick_height = color_labels
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", color_label_size).height)
        .fold(0.0_f64, f64::max);
    let mut column_label_metrics = Vec::with_capacity(strips.len());
    for strip in strips {
        let metrics: Vec<TextMetrics> = strip
            .labels
            .iter()
            .map(|label| {
                if label.is_empty() {
                    TextMetrics {
                        width: 0.0,
                        height: 0.0,
                        y_bearing: 0.0,
                    }
                } else {
                    measure_text(&scratch, label, "Sans", column_label_size)
                }
            })
            .collect();
        column_label_metrics.push(metrics);
    }
    drop(scratch);
    drop(scratch_surface);

    // Matplotlib's default subplot margins and gridspec hspace=0.45.
    let panel_left = 0.125 * figure_width;
    let original_width = (0.9 - 0.125) * figure_width;
    let panel_width = original_width * 0.96;
    let colorbar_gap = original_width * 0.02;
    let colorbar_width = original_width * 0.02;
    let colorbar_x = panel_left + panel_width + colorbar_gap;
    let axes_top = (1.0 - 0.88) * figure_height;
    let axes_bottom = (1.0 - 0.11) * figure_height;
    let union_height = (axes_bottom - axes_top).max(1.0);
    let spacing_factor = 0.45;
    let axes_height =
        union_height / (strip_count as f64 + spacing_factor * (strip_count as f64 - 1.0));
    let spacing = spacing_factor * axes_height;
    let colorbar_height = (colorbar_width * 20.0).min(union_height);
    let colorbar_center_y = (axes_top + axes_bottom) / 2.0;
    let colorbar_top = colorbar_center_y - colorbar_height / 2.0;
    let colorbar_bottom = colorbar_top + colorbar_height;

    // Match Matplotlib's bbox_inches="tight" and its 0.1-inch padding.
    let mut content_left = panel_left;
    let mut content_right = 0.9 * figure_width;
    let mut content_top = axes_top;
    let mut content_bottom = axes_bottom;
    content_left = content_left.min(panel_left - tick_length - tick_pad - max_row_label_width);
    for (index, metrics) in column_label_metrics.iter().enumerate() {
        let panel_bottom = axes_top + index as f64 * (axes_height + spacing) + axes_height;
        let anchor_y = panel_bottom + tick_length + tick_pad;
        for (column, metric) in metrics.iter().enumerate() {
            if metric.width == 0.0 && metric.height == 0.0 {
                continue;
            }
            let extent = (metric.width + metric.height) * std::f64::consts::FRAC_1_SQRT_2;
            let anchor_x =
                panel_left + (column as f64 + 0.5) / metrics.len().max(1) as f64 * panel_width;
            content_left = content_left.min(anchor_x - extent);
            content_bottom = content_bottom.max(anchor_y + extent);
        }
    }
    if let Some(metrics) = title_metrics.as_ref() {
        let title_baseline = axes_top - title_pad;
        let title_center = panel_left + panel_width / 2.0;
        content_top = content_top.min(title_baseline + metrics.y_bearing);
        content_left = content_left.min(title_center - metrics.width / 2.0);
        content_right = content_right.max(title_center + metrics.width / 2.0);
    }
    let colorbar_ticks_right =
        colorbar_x + colorbar_width + tick_length + tick_pad + max_color_tick_width;
    let color_label_x = colorbar_ticks_right + label_pad + color_label_metrics.height / 2.0;
    content_right = content_right
        .max(colorbar_ticks_right)
        .max(color_label_x + color_label_metrics.height / 2.0);
    if !color_labels.is_empty() {
        content_top = content_top.min(colorbar_top - max_color_tick_height / 2.0);
        content_bottom = content_bottom.max(colorbar_bottom + max_color_tick_height / 2.0);
    }
    content_top = content_top.min(colorbar_center_y - color_label_metrics.width / 2.0);
    content_bottom = content_bottom.max(colorbar_center_y + color_label_metrics.width / 2.0);

    let final_width = (content_right - content_left + 2.0 * pad).round().max(1.0) as i32;
    let final_height = (content_bottom - content_top + 2.0 * pad).round().max(1.0) as i32;
    let shift_x = -content_left + pad;
    let shift_y = -content_top + pad;

    let surface = ImageSurface::create(Format::ARgb32, final_width, final_height)
        .map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let panel_left = panel_left + shift_x;
    let colorbar_x = colorbar_x + shift_x;
    let color_label_x = color_label_x + shift_x;
    let axes_top = axes_top + shift_y;
    let colorbar_top = colorbar_top + shift_y;
    let colorbar_center_y = colorbar_center_y + shift_y;

    for (strip_index, strip) in strips.iter().enumerate() {
        let panel_top = axes_top + strip_index as f64 * (axes_height + spacing);
        let panel_bottom = panel_top + axes_height;
        let columns = strip.indices.len();
        if columns > 0 && rows > 0 {
            let cell_width = panel_width / columns as f64;
            let cell_height = axes_height / rows as f64;
            let _ = context.save();
            context.set_antialias(Antialias::None);
            for (column, sample_index) in strip.indices.iter().enumerate() {
                let Some(sample_index) = sample_index else {
                    continue;
                };
                for row in 0..rows {
                    let value = values
                        .get(row)
                        .and_then(|values| values.get(*sample_index))
                        .copied()
                        .unwrap_or(f64::NAN);
                    if value.is_nan() {
                        continue;
                    }
                    let normalized = if vmax > vmin {
                        ((value - vmin) / (vmax - vmin)).clamp(0.0, 1.0)
                    } else {
                        0.5
                    };
                    let color = colormap_color(stops, normalized);
                    let x0 = panel_left + column as f64 * cell_width;
                    let y0 = panel_top + row as f64 * cell_height;
                    fill_rectangle(&context, x0, y0, x0 + cell_width, y0 + cell_height, color);
                }
            }
            let _ = context.restore();
        }

        context.set_source_rgb(0.0, 0.0, 0.0);
        context.set_line_width(0.8 * PT_TO_PX);
        context.rectangle(panel_left, panel_top, panel_width, axes_height);
        let _ = context.stroke();

        for row in 0..rows {
            let y = panel_top + (row as f64 + 0.5) * axes_height / rows.max(1) as f64;
            context.move_to(panel_left - tick_length, y);
            context.line_to(panel_left, y);
            let _ = context.stroke();
            draw_centered_text(
                &context,
                &row_names[row],
                panel_left - tick_length - tick_pad,
                y,
                "Sans",
                row_label_size,
                TextAlign::Right,
                BLACK,
            );
        }
        if columns > 0 {
            for column in 0..columns {
                let x = panel_left + (column as f64 + 0.5) * panel_width / columns as f64;
                context.move_to(x, panel_bottom);
                context.line_to(x, panel_bottom + tick_length);
                let _ = context.stroke();
                if let Some(label) = strip.labels.get(column) {
                    if !label.is_empty() {
                        draw_rotated_top_right_text(
                            &context,
                            label,
                            x,
                            panel_bottom + tick_length + tick_pad,
                            -std::f64::consts::FRAC_PI_4,
                            "Sans",
                            column_label_size,
                            BLACK,
                        );
                    }
                }
            }
        }
    }

    if !title.is_empty() {
        draw_baseline_text(
            &context,
            title,
            panel_left + panel_width / 2.0,
            axes_top - title_pad,
            "Sans",
            title_size,
            TextAlign::Center,
            BLACK,
        );
    }

    let colorbar_bands = colorbar_height.ceil().max(1.0) as usize;
    for band in 0..colorbar_bands {
        let top = colorbar_top + band as f64 / colorbar_bands as f64 * colorbar_height;
        let bottom = colorbar_top + (band + 1) as f64 / colorbar_bands as f64 * colorbar_height;
        let normalized = 1.0 - (band as f64 + 0.5) / colorbar_bands as f64;
        let color = colormap_color(stops, normalized);
        fill_rectangle(
            &context,
            colorbar_x,
            top,
            colorbar_x + colorbar_width,
            bottom,
            color,
        );
    }
    context.set_source_rgb(0.0, 0.0, 0.0);
    context.set_line_width(0.8 * PT_TO_PX);
    context.rectangle(colorbar_x, colorbar_top, colorbar_width, colorbar_height);
    let _ = context.stroke();
    for (index, tick) in color_ticks.iter().enumerate() {
        let normalized = if vmax > vmin {
            ((tick - vmin) / (vmax - vmin)).clamp(0.0, 1.0)
        } else {
            0.5
        };
        let y = colorbar_top + (1.0 - normalized) * colorbar_height;
        context.move_to(colorbar_x + colorbar_width, y);
        context.line_to(colorbar_x + colorbar_width + tick_length, y);
        let _ = context.stroke();
        draw_centered_text(
            &context,
            &color_labels[index],
            colorbar_x + colorbar_width + tick_length + tick_pad,
            y,
            "Sans",
            color_label_size,
            TextAlign::Left,
            BLACK,
        );
    }
    draw_centered_rotated_text(
        &context,
        color_label_text,
        color_label_x,
        colorbar_center_y,
        -std::f64::consts::FRAC_PI_2,
        "Sans",
        color_label_size,
        BLACK,
    );

    drop(context);
    surface.flush();
    let mut file = File::create(out_png).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())
}

pub(crate) fn heatmap(
    matrix_path: &Path,
    out_png: &Path,
    scale: bool,
    colormap: &str,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<HeatMapStats, String> {
    if !matrix_path.is_file() {
        return Err(format!("Matrix not found: {}", matrix_path.display()));
    }
    if colormap_stops(colormap).is_none() {
        return Err(format!("Unknown colormap: {colormap}"));
    }
    let (columns, row_names, mut values) = read_matrix(matrix_path)?;
    if scale {
        values = scale_rows(&values);
    }
    render_heatmap_png(
        &columns, &row_names, &values, out_png, colormap, title, scale, BLACK, 0.8, 24.0,
    )?;
    let stats = HeatMapStats {
        out_path: out_png.to_string_lossy().into_owned(),
        rows: row_names.len(),
        columns: columns.len(),
        scaled: scale,
    };
    log(&format!(
        "{PREFIX} {} row(s) x {} column(s)",
        stats.rows, stats.columns
    ));
    log(&format!("{PREFIX} Wrote {}", stats.out_path));
    Ok(stats)
}

fn resolve_output_path(matrix: &Path, output: &str) -> PathBuf {
    let output = output.trim();
    let mut path = if output.is_empty() || Path::new(output).is_dir() {
        let directory = if output.is_empty() {
            matrix
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .unwrap_or_else(|| Path::new("."))
        } else {
            Path::new(output)
        };
        directory.join("HeatMap.png")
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

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("HeatMap page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_button = widget::<gtk::Button>(builder, "input_btn")?;
    let scale_check = widget::<gtk::CheckButton>(builder, "scale_check")?;
    let colormap_dropdown = widget::<gtk::DropDown>(builder, "colormap_dropdown")?;
    let title_entry = widget::<gtk::Entry>(builder, "title_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(&input_button, &input_entry, window, false, "Select Matrix");
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        true,
        "Save HeatMap PNG",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let matrix_text = input_entry.text().trim().to_string();
        if matrix_text.is_empty() || !Path::new(&matrix_text).is_file() {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: select a numeric matrix."),
            );
            return;
        }
        let matrix_path = PathBuf::from(&matrix_text);
        let output_path = resolve_output_path(&matrix_path, &output_entry.text());
        let selected = colormap_dropdown.selected() as usize;
        let colormap = COLORMAPS
            .get(selected)
            .copied()
            .unwrap_or("Viridis")
            .to_string();
        let scale = scale_check.is_active();
        let title = title_entry.text().trim().to_string();
        append_log(&log_view, &format!("{PREFIX} Drawing {matrix_text} ..."));

        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                heatmap(
                    &matrix_path,
                    &output_path,
                    scale,
                    &colormap,
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_for_done,
                        &format!(
                            "# HeatMap\nRows: {}\nColumns: {}\nRow scaling: {}\nOutput: {}\n",
                            stats.rows,
                            stats.columns,
                            if stats.scaled { "on" } else { "off" },
                            stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(&result_for_done, &format!("# HeatMap\n\nError:\n{error}\n"));
                }
            },
        );
    });
    Ok(())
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

fn bind_file_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    save: bool,
    title: &'static str,
) {
    let entry = entry.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title(title);
        dialog.set_modal(true);
        let entry = entry.clone();
        if save {
            dialog.save(Some(&window), None::<&gio::Cancellable>, move |result| {
                if let Ok(file) = result {
                    if let Some(path) = file.path() {
                        entry.set_text(&path.to_string_lossy());
                    }
                }
            });
        } else {
            dialog.open(Some(&window), None::<&gio::Cancellable>, move |result| {
                if let Ok(file) = result {
                    if let Some(path) = file.path() {
                        entry.set_text(&path.to_string_lossy());
                    }
                }
            });
        }
    });
}

fn add_drop_target(entry: &gtk::Entry) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_entry = entry.clone();
    target.connect_drop(move |_target, value, _x, _y| {
        let Ok(file_list) = value.get::<gtk::gdk::FileList>() else {
            return false;
        };
        let Some(file) = file_list.files().into_iter().next() else {
            return false;
        };
        let Some(path) = file.path() else {
            return false;
        };
        drop_entry.set_text(&path.to_string_lossy());
        true
    });
    entry.add_controller(target);
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-heatmap-{}-{}-{}",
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

    fn sample_matrix(work: &Path) -> PathBuf {
        let path = work.join("matrix.tsv");
        fs::write(
            &path,
            "gene\tS1\tS2\tS3\tS4\nG1\t1\t2\t3\t4\nG2\t4\t3\t2\t1\nG3\t2\t2\t2\t2\nG4\t5\t1\t4\t2\nG5\t3\t5\t2\t4\n",
        )
        .unwrap();
        path
    }

    #[test]
    fn row_scaling_matches_numpy_population_std() {
        let scaled = scale_rows(&[vec![1.0, 2.0, 3.0], vec![2.0, 2.0, 2.0]]);
        let expected = 1.224744871391589;
        assert!((scaled[0][0] + expected).abs() < 1e-12);
        assert!(scaled[0][1].abs() < 1e-12);
        assert!((scaled[0][2] - expected).abs() < 1e-12);
        assert_eq!(scaled[1], vec![0.0, 0.0, 0.0]);
    }

    #[test]
    fn color_limits_match_colorbar_expansion() {
        assert_eq!(color_limits(&[vec![1.0, 3.0]]), (1.0, 3.0));
        assert_eq!(color_limits(&[vec![5.0, 5.0]]), (4.5, 5.5));
        assert_eq!(color_limits(&[vec![0.0, 0.0]]), (-0.1, 0.1));
        assert_eq!(color_limits(&[vec![f64::NAN]]), (-0.1, 0.1));
    }

    #[test]
    fn colormap_samples_match_matplotlib_endpoints() {
        let viridis = colormap_stops("Viridis").unwrap();
        assert_eq!(viridis.len(), COLORMAP_STOPS);
        assert_eq!(colormap_color(viridis, 0.0), rgb(0x440154));
        assert_eq!(colormap_color(viridis, 1.0), rgb(0xfde725));
        let rdbu = colormap_stops("RdBu").unwrap();
        assert_eq!(colormap_color(rdbu, 0.0), rgb(0x67001f));
        assert_eq!(colormap_color(rdbu, 1.0), rgb(0x053061));
        assert_eq!(colormap_color(viridis, 0.5), viridis[8]);
        assert!(colormap_stops("viridis").is_none());
    }

    #[test]
    fn validation_and_output_paths_match_python() {
        let work = temp_dir("validate");
        let matrix = sample_matrix(&work);
        let output = work.join("out.png");
        let error = heatmap(
            &work.join("missing.tsv"),
            &output,
            false,
            "Viridis",
            "HeatMap",
            &mut |_| {},
        )
        .unwrap_err();
        assert!(error.starts_with("Matrix not found: "));
        let error = heatmap(
            &matrix,
            &output,
            false,
            "NotAColormap",
            "HeatMap",
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(error, "Unknown colormap: NotAColormap");
        assert_eq!(resolve_output_path(&matrix, ""), work.join("HeatMap.png"));
        assert_eq!(
            resolve_output_path(&matrix, &work.to_string_lossy()),
            work.join("HeatMap.png")
        );
        assert_eq!(
            resolve_output_path(&matrix, &work.join("custom").to_string_lossy()),
            work.join("custom.png")
        );
        assert_eq!(
            resolve_output_path(&matrix, &work.join("custom.PNG").to_string_lossy()),
            work.join("custom.PNG")
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn heatmap_reports_and_writes_png() {
        let work = temp_dir("plot");
        let matrix = sample_matrix(&work);
        let output = work.join("plot.png");
        let mut logs = Vec::new();
        let stats = heatmap(
            &matrix,
            &output,
            false,
            "Viridis",
            "HeatMap",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.rows, 5);
        assert_eq!(stats.columns, 4);
        assert!(!stats.scaled);
        assert_eq!(stats.out_path, output.to_string_lossy());
        assert_eq!(
            logs,
            vec![
                format!("{PREFIX} 5 row(s) x 4 column(s)"),
                format!("{PREFIX} Wrote {}", output.display()),
            ]
        );
        assert_eq!(png_dimensions(&output), (720, 450));

        let scaled = work.join("scaled.png");
        let stats = heatmap(
            &matrix,
            &scaled,
            true,
            "RdBu",
            "Scaled HeatMap",
            &mut |_| {},
        )
        .unwrap();
        assert!(stats.scaled);
        assert_eq!(png_dimensions(&scaled), (720, 450));
        let _ = fs::remove_dir_all(work);
    }
}
