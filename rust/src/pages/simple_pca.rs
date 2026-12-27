use std::cmp::Ordering;
use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};
use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::heatmap::scale_rows;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[PCA]";

const fn rgb(value: u32) -> (f64, f64, f64) {
    (
        ((value >> 16) & 0xff) as f64 / 255.0,
        ((value >> 8) & 0xff) as f64 / 255.0,
        (value & 0xff) as f64 / 255.0,
    )
}

const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const MARKER_COLOR: (f64, f64, f64) = rgb(0x1c71d8);
const WHITE: (f64, f64, f64) = (1.0, 1.0, 1.0);
const ZERO_LINE_COLOR: (f64, f64, f64) = rgb(0xbbbbbb);
const LABEL_COLOR: (f64, f64, f64) = rgb(0x333333);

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
pub(crate) struct PcaStats {
    pub out_path: String,
    pub samples: usize,
    pub features: usize,
    pub pc1: f64,
    pub pc2: f64,
}

struct PcaComputation {
    pc1: Vec<f64>,
    pc2: Vec<f64>,
    pc1_percent: f64,
    pc2_percent: f64,
}

fn parse_python_float(text: &str) -> Option<f64> {
    let trimmed = text.trim();
    if trimmed.is_empty() {
        return None;
    }
    let lowered = trimmed.to_ascii_lowercase();
    match lowered.as_str() {
        "inf" | "+inf" | "infinity" | "+infinity" => return Some(f64::INFINITY),
        "-inf" | "-infinity" => return Some(f64::NEG_INFINITY),
        "nan" | "+nan" | "-nan" => return Some(f64::NAN),
        _ => {}
    }
    let cleaned: String = trimmed
        .chars()
        .filter(|character| *character != '_')
        .collect();
    cleaned.parse::<f64>().ok()
}

fn read_pca_matrix(
    path: &Path,
    contain_row_names: bool,
    contain_column_names: bool,
) -> Result<(Vec<String>, Vec<String>, Vec<Vec<f64>>), String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let raw = String::from_utf8_lossy(&bytes);
    let normalized = raw.replace("\r\n", "\n").replace('\r', "\n");
    let lines: Vec<&str> = normalized
        .split('\n')
        .filter(|line| !line.trim().is_empty() && !line.starts_with('#'))
        .collect();
    if lines.is_empty() {
        return Err("The matrix is empty.".to_string());
    }
    let table: Vec<Vec<&str>> = lines
        .iter()
        .map(|line| line.split('\t').collect())
        .collect();
    let (samples, row_start) = if contain_column_names {
        let header = &table[0];
        let samples = if contain_row_names {
            header[1..]
                .iter()
                .map(|value| (*value).to_string())
                .collect::<Vec<_>>()
        } else {
            header.iter().map(|value| (*value).to_string()).collect()
        };
        (samples, 1usize)
    } else {
        let width = table[0]
            .len()
            .saturating_sub(usize::from(contain_row_names));
        (
            (1..=width).map(|index| format!("Sample{index}")).collect(),
            0usize,
        )
    };
    let rows = &table[row_start..];
    if rows.is_empty() {
        return Err("The matrix contains no data rows.".to_string());
    }
    let mut features = Vec::new();
    let mut values = Vec::new();
    for (row_index, columns) in rows.iter().enumerate() {
        let line_number = row_index + 2;
        let (feature, cells) = if contain_row_names {
            (Some(columns[0]), &columns[1..])
        } else {
            (None, &columns[..])
        };
        if cells.len() != samples.len() {
            return Err(format!(
                "Row {line_number} has {} value(s), expected {}.",
                cells.len(),
                samples.len()
            ));
        }
        let mut parsed = Vec::with_capacity(cells.len());
        for cell in cells {
            match parse_python_float(cell) {
                Some(value) => parsed.push(value),
                None => {
                    return Err(format!("Non-numeric value on row {line_number}."));
                }
            }
        }
        if let Some(feature) = feature {
            features.push(feature.to_string());
        }
        values.push(parsed);
    }
    Ok((samples, features, values))
}

fn jacobi_eigen(matrix: &[Vec<f64>]) -> Vec<(f64, Vec<f64>)> {
    let size = matrix.len();
    let mut a = matrix.to_vec();
    let mut vectors = vec![vec![0.0; size]; size];
    for (index, row) in vectors.iter_mut().enumerate() {
        row[index] = 1.0;
    }
    for _sweep in 0..100 {
        let mut changed = false;
        for p in 0..size.saturating_sub(1) {
            for q in (p + 1)..size {
                let apq = a[p][q];
                if apq == 0.0 {
                    continue;
                }
                let scale = a[p][p].abs() + a[q][q].abs() + 1.0;
                if apq.abs() <= 1e-15 * scale {
                    continue;
                }
                let tau = (a[q][q] - a[p][p]) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (tau * tau + 1.0).sqrt())
                } else {
                    -1.0 / (-tau + (tau * tau + 1.0).sqrt())
                };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                let row_p = a[p].clone();
                let row_q = a[q].clone();
                for k in 0..size {
                    a[p][k] = c * row_p[k] - s * row_q[k];
                    a[q][k] = s * row_p[k] + c * row_q[k];
                }
                for k in 0..size {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                a[p][q] = 0.0;
                a[q][p] = 0.0;
                for k in 0..size {
                    let vkp = vectors[k][p];
                    let vkq = vectors[k][q];
                    vectors[k][p] = c * vkp - s * vkq;
                    vectors[k][q] = s * vkp + c * vkq;
                }
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    let mut eigen: Vec<(f64, Vec<f64>)> = (0..size)
        .map(|index| {
            let mut vector: Vec<f64> = (0..size).map(|row| vectors[row][index]).collect();
            let norm = vector.iter().map(|value| value * value).sum::<f64>().sqrt();
            if norm > 0.0 {
                for value in &mut vector {
                    *value /= norm;
                }
            }
            (a[index][index], vector)
        })
        .collect();
    eigen.sort_by(|left, right| right.0.partial_cmp(&left.0).unwrap_or(Ordering::Equal));
    eigen
}

/// PCA component signs are arbitrary. Choose the sign whose largest-magnitude
/// sample score is positive so output is deterministic across decompositions.
fn canonicalize_sign(vector: &mut [f64]) {
    let mut best_index = 0usize;
    let mut best_abs = -1.0_f64;
    for (index, value) in vector.iter().enumerate() {
        let magnitude = value.abs();
        if magnitude > best_abs {
            best_abs = magnitude;
            best_index = index;
        }
    }
    if vector[best_index] < 0.0 {
        for value in vector.iter_mut() {
            *value = -*value;
        }
    }
}

fn compute_pca(values: &[Vec<f64>], scale: bool) -> Result<PcaComputation, String> {
    let features = values.len();
    let samples = values[0].len();
    let mut data = if scale {
        scale_rows(values)
    } else {
        values.to_vec()
    };
    for row in &mut data {
        let mean = row.iter().sum::<f64>() / row.len() as f64;
        for value in row.iter_mut() {
            *value -= mean;
        }
    }
    if data.iter().flatten().any(|value| !value.is_finite()) {
        return Err("SVD did not converge".to_string());
    }
    let mut gram = vec![vec![0.0; samples]; samples];
    for first in 0..samples {
        for second in first..samples {
            let mut sum = 0.0;
            for feature in 0..features {
                sum += data[feature][first] * data[feature][second];
            }
            gram[first][second] = sum;
            gram[second][first] = sum;
        }
    }
    if gram.iter().flatten().any(|value| !value.is_finite()) {
        return Err("SVD did not converge".to_string());
    }
    let eigen = jacobi_eigen(&gram);
    if eigen.is_empty() || eigen.iter().any(|(value, _)| !value.is_finite()) {
        return Err("SVD did not converge".to_string());
    }
    let variance: Vec<f64> = eigen.iter().map(|(value, _)| value.max(0.0)).collect();
    let total: f64 = variance.iter().sum();
    if !total.is_finite() {
        return Err("SVD did not converge".to_string());
    }
    let ratios: Vec<f64> = if total > 0.0 {
        variance.iter().map(|value| value / total).collect()
    } else {
        vec![0.0; variance.len()]
    };
    let mut first_vector = eigen[0].1.clone();
    let mut second_vector = eigen
        .get(1)
        .map(|(_, vector)| vector.clone())
        .unwrap_or_else(|| vec![0.0; samples]);
    canonicalize_sign(&mut first_vector);
    canonicalize_sign(&mut second_vector);
    let first_scale = variance[0].sqrt();
    let second_scale = variance.get(1).copied().unwrap_or(0.0).sqrt();
    Ok(PcaComputation {
        pc1: first_vector
            .iter()
            .map(|value| value * first_scale)
            .collect(),
        pc2: second_vector
            .iter()
            .map(|value| value * second_scale)
            .collect(),
        pc1_percent: ratios[0] * 100.0,
        pc2_percent: ratios.get(1).copied().unwrap_or(0.0) * 100.0,
    })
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
    let advance = extents.map(|value| value.x_advance()).unwrap_or(0.0);
    let baseline = extents.map(|value| top - value.y_bearing()).unwrap_or(top);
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

fn draw_marker(
    context: &Context,
    x: f64,
    y: f64,
    radius: f64,
    fill: (f64, f64, f64),
    edge: (f64, f64, f64),
    edge_width: f64,
) {
    let _ = context.save();
    context.new_path();
    context.arc(x, y, radius, 0.0, std::f64::consts::TAU);
    context.set_source_rgb(fill.0, fill.1, fill.2);
    let _ = context.fill_preserve();
    context.set_source_rgb(edge.0, edge.1, edge.2);
    context.set_line_width(edge_width);
    let _ = context.stroke();
    let _ = context.restore();
}

fn auto_limits(values: impl Iterator<Item = f64>) -> (f64, f64) {
    let mut minimum = f64::INFINITY;
    let mut maximum = f64::NEG_INFINITY;
    let mut any = false;
    for value in values {
        if value.is_finite() {
            any = true;
            minimum = minimum.min(value);
            maximum = maximum.max(value);
        }
    }
    if !any {
        return (0.0, 1.0);
    }
    if minimum == maximum {
        let expand = if minimum == 0.0 {
            0.05
        } else {
            minimum.abs() * 0.05
        };
        minimum -= expand;
        maximum += expand;
    }
    let pad = (maximum - minimum) * 0.05;
    (minimum - pad, maximum + pad)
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

fn render_pca_png(
    samples: &[String],
    computation: &PcaComputation,
    out_png: &Path,
    show_labels: bool,
) -> Result<(), String> {
    let width = (6.4 * DPI).round() as i32;
    let height = (5.2 * DPI).round() as i32;
    let (x_min, x_max) = auto_limits(computation.pc1.iter().copied());
    let (y_min, y_max) = auto_limits(computation.pc2.iter().copied());
    let (x_ticks, x_step) = nice_ticks(x_min, x_max, 8);
    let (y_ticks, y_step) = nice_ticks(y_min, y_max, 8);
    let x_tick_labels: Vec<String> = x_ticks
        .iter()
        .map(|value| format_tick(*value, x_step))
        .collect();
    let y_tick_labels: Vec<String> = y_ticks
        .iter()
        .map(|value| format_tick(*value, y_step))
        .collect();
    let x_label = format!("PC1 ({:.1}%)", computation.pc1_percent);
    let y_label = format!("PC2 ({:.1}%)", computation.pc2_percent);

    let title_size = 12.0 * PT_TO_PX;
    let axis_label_size = 10.0 * PT_TO_PX;
    let tick_label_size = 10.0 * PT_TO_PX;
    let annotation_size = 8.0 * PT_TO_PX;
    let tick_length = 3.5 * PT_TO_PX;
    let tick_pad = 3.5 * PT_TO_PX;
    let label_pad = 4.0 * PT_TO_PX;
    let title_pad = 6.0 * PT_TO_PX;
    let figure_pad = 1.08 * 10.0 * PT_TO_PX;

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_metrics = measure_text(&scratch, "PCA", "Sans", title_size);
    let x_label_metrics = measure_text(&scratch, &x_label, "Sans", axis_label_size);
    let y_label_metrics = measure_text(&scratch, &y_label, "Sans", axis_label_size);
    let max_y_tick_width = y_tick_labels
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", tick_label_size).width)
        .fold(0.0_f64, f64::max);
    let max_x_tick_height = x_tick_labels
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", tick_label_size).height)
        .fold(0.0_f64, f64::max);
    drop(scratch);
    drop(scratch_surface);

    let top_margin = figure_pad + title_pad + (-title_metrics.y_bearing);
    let left_margin =
        figure_pad + y_label_metrics.height + label_pad + max_y_tick_width + tick_pad + tick_length;
    let bottom_margin = figure_pad
        + x_label_metrics.height
        + label_pad
        + max_x_tick_height
        + tick_pad
        + tick_length;
    let right_margin = figure_pad;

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

    let zero_lines = [
        (x_min <= 0.0 && 0.0 <= x_max).then(|| {
            let x = map_x(0.0);
            (x, plot_top, x, plot_bottom)
        }),
        (y_min <= 0.0 && 0.0 <= y_max).then(|| {
            let y = map_y(0.0);
            (plot_left, y, plot_right, y)
        }),
    ];
    if zero_lines.iter().any(|line| line.is_some()) {
        let _ = context.save();
        context.set_source_rgb(ZERO_LINE_COLOR.0, ZERO_LINE_COLOR.1, ZERO_LINE_COLOR.2);
        context.set_line_width(0.8 * PT_TO_PX);
        for (x1, y1, x2, y2) in zero_lines.into_iter().flatten() {
            context.move_to(x1, y1);
            context.line_to(x2, y2);
        }
        let _ = context.stroke();
        let _ = context.restore();
    }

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
    for (index, value) in x_ticks.iter().enumerate() {
        let x = map_x(*value);
        context.move_to(x, plot_bottom);
        context.line_to(x, plot_bottom + tick_length);
        let _ = context.stroke();
        draw_top_centered_text(
            &context,
            &x_tick_labels[index],
            x,
            x_tick_top,
            "Sans",
            tick_label_size,
            BLACK,
        );
    }

    let marker_radius = 35.0_f64.sqrt() / 2.0 * PT_TO_PX;
    for index in 0..computation.pc1.len() {
        let x = computation.pc1[index];
        let y = computation.pc2[index];
        if !x.is_finite() || !y.is_finite() {
            continue;
        }
        draw_marker(
            &context,
            map_x(x),
            map_y(y),
            marker_radius,
            MARKER_COLOR,
            WHITE,
            0.6 * PT_TO_PX,
        );
    }

    if show_labels {
        for index in 0..samples.len() {
            let x = computation.pc1[index];
            let y = computation.pc2[index];
            if !x.is_finite() || !y.is_finite() {
                continue;
            }
            draw_baseline_text(
                &context,
                &samples[index],
                map_x(x) + 4.0 * PT_TO_PX,
                map_y(y) - 4.0 * PT_TO_PX,
                "Sans",
                annotation_size,
                TextAlign::Left,
                LABEL_COLOR,
            );
        }
    }

    draw_top_centered_text(
        &context,
        &x_label,
        (plot_left + plot_right) / 2.0,
        x_tick_top + max_x_tick_height + label_pad,
        "Sans",
        axis_label_size,
        BLACK,
    );
    draw_centered_rotated_text(
        &context,
        &y_label,
        figure_pad + y_label_metrics.height / 2.0,
        (plot_top + plot_bottom) / 2.0,
        -std::f64::consts::FRAC_PI_2,
        "Sans",
        axis_label_size,
        BLACK,
    );
    draw_baseline_text(
        &context,
        "PCA",
        (plot_left + plot_right) / 2.0,
        plot_top - title_pad,
        "Sans",
        title_size,
        TextAlign::Center,
        BLACK,
    );

    drop(context);
    surface.flush();
    let mut file = File::create(out_png).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())
}

pub(crate) fn simple_pca(
    matrix_path: &Path,
    out_png: &Path,
    contain_row_names: bool,
    contain_column_names: bool,
    scale: bool,
    show_labels: bool,
    log: &mut dyn FnMut(&str),
) -> Result<PcaStats, String> {
    if !matrix_path.is_file() {
        return Err(format!("Matrix not found: {}", matrix_path.display()));
    }
    let (samples, features, values) =
        read_pca_matrix(matrix_path, contain_row_names, contain_column_names)?;
    if values.len() < 2 || samples.len() < 2 {
        return Err("PCA needs at least two features and two samples.".to_string());
    }
    let computation = compute_pca(&values, scale)?;
    render_pca_png(&samples, &computation, out_png, show_labels)?;
    let stats = PcaStats {
        out_path: out_png.to_string_lossy().into_owned(),
        samples: samples.len(),
        features: features.len(),
        pc1: computation.pc1_percent,
        pc2: computation.pc2_percent,
    };
    log(&format!(
        "{PREFIX} {} sample(s), {} feature(s)",
        stats.samples, stats.features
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
        directory.join("PCAplot.png")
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
        .ok_or_else(|| format!("Basic PCA Analysis page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_button = widget::<gtk::Button>(builder, "input_btn")?;
    let row_names_check = widget::<gtk::CheckButton>(builder, "row_names_check")?;
    let col_names_check = widget::<gtk::CheckButton>(builder, "col_names_check")?;
    let scale_check = widget::<gtk::CheckButton>(builder, "scale_check")?;
    let labels_check = widget::<gtk::CheckButton>(builder, "labels_check")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(
        &input_button,
        &input_entry,
        window,
        false,
        "Select Numeric Matrix",
    );
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        true,
        "Save PCA Plot PNG",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let matrix_text = input_entry.text().trim().to_string();
        if matrix_text.is_empty() || !Path::new(&matrix_text).is_file() {
            append_log(&log_view, &format!("{PREFIX} Error: select a numeric matrix."));
            return;
        }
        let matrix_path = PathBuf::from(&matrix_text);
        let output_path = resolve_output_path(&matrix_path, &output_entry.text());
        let contain_row_names = row_names_check.is_active();
        let contain_column_names = col_names_check.is_active();
        let scale = scale_check.is_active();
        let show_labels = labels_check.is_active();
        append_log(&log_view, &format!("{PREFIX} Analysing {matrix_text} ..."));

        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                simple_pca(
                    &matrix_path,
                    &output_path,
                    contain_row_names,
                    contain_column_names,
                    scale,
                    show_labels,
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
                            "# Basic PCA Analysis\nSamples: {}\nFeatures: {}\nPC1: {:.2}%\nPC2: {:.2}%\nOutput: {}\n",
                            stats.samples, stats.features, stats.pc1, stats.pc2, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# Basic PCA Analysis\n\nError:\n{error}\n"),
                    );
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
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-pca-{}-{}-{}",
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

    fn fixture(work: &Path) -> PathBuf {
        let path = work.join("pca.tsv");
        fs::write(
            &path,
            "# comment\n\nfeature\tS1\tS2\tS3\tS4\nG1\t1\t2\t3\t4\nG2\t4\t3\t2\t1\nG3\t2\t2\t2\t2\nG4\t5\t1\t4\t2\nG5\t3\t5\t2\t4\n",
        )
        .unwrap();
        path
    }

    #[test]
    fn read_pca_matrix_matches_python_options_and_errors() {
        let work = temp_dir("read");
        let path = fixture(&work);
        let (samples, features, values) = read_pca_matrix(&path, true, true).unwrap();
        assert_eq!(samples, vec!["S1", "S2", "S3", "S4"]);
        assert_eq!(features, vec!["G1", "G2", "G3", "G4", "G5"]);
        assert_eq!(values[0], vec![1.0, 2.0, 3.0, 4.0]);

        let headerless = work.join("headerless.tsv");
        fs::write(
            &headerless,
            "G1\t1\t2\t3\t4\nG2\t4\t3\t2\t1\nG3\t2\t2\t2\t2\nG4\t5\t1\t4\t2\nG5\t3\t5\t2\t4\n",
        )
        .unwrap();
        let (samples, features, values) = read_pca_matrix(&headerless, true, false).unwrap();
        assert_eq!(samples, vec!["Sample1", "Sample2", "Sample3", "Sample4"]);
        assert_eq!(features.len(), 5);
        assert_eq!(values.len(), 5);
        assert_eq!(values[0], vec![1.0, 2.0, 3.0, 4.0]);

        let no_row_names = work.join("no-row-names.tsv");
        fs::write(&no_row_names, "S1\tS2\tS3\tS4\n1\t2\t3\t4\n4\t3\t2\t1\n").unwrap();
        let (samples, features, values) = read_pca_matrix(&no_row_names, false, true).unwrap();
        assert_eq!(samples, vec!["S1", "S2", "S3", "S4"]);
        assert!(features.is_empty());
        assert_eq!(values.len(), 2);
        assert_eq!(values[0], vec![1.0, 2.0, 3.0, 4.0]);

        fs::write(&headerless, "G1\t1\t2\nG2\t1\n").unwrap();
        assert_eq!(
            read_pca_matrix(&headerless, true, false).unwrap_err(),
            "Row 3 has 1 value(s), expected 2."
        );

        fs::write(&path, "# only comments\n").unwrap();
        assert_eq!(
            read_pca_matrix(&path, true, true).unwrap_err(),
            "The matrix is empty."
        );
        fs::write(&path, "feature\tS1\tS2\n").unwrap();
        assert_eq!(
            read_pca_matrix(&path, true, true).unwrap_err(),
            "The matrix contains no data rows."
        );
        fs::write(&path, "feature\tS1\tS2\nG1\t1\n").unwrap();
        assert_eq!(
            read_pca_matrix(&path, true, true).unwrap_err(),
            "Row 2 has 1 value(s), expected 2."
        );
        fs::write(&path, "feature\tS1\tS2\nG1\t1\tx\n").unwrap();
        assert_eq!(
            read_pca_matrix(&path, true, true).unwrap_err(),
            "Non-numeric value on row 2."
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn pca_percentages_and_absolute_scores_match_numpy() {
        let work = temp_dir("math");
        let path = fixture(&work);
        let (_, _, values) = read_pca_matrix(&path, true, true).unwrap();
        let scale = compute_pca(&values, true).unwrap();
        assert!((scale.pc1_percent - 60.09936728817977).abs() < 1e-9);
        assert!((scale.pc2_percent - 38.551872825177384).abs() < 1e-9);
        let expected_pc1: [f64; 4] = [2.3035898, -0.60135348, 0.26667934, -1.96891567];
        let expected_pc2: [f64; 4] = [-0.22924069, -1.84491723, 1.56668410, 0.50747383];
        for (index, expected) in expected_pc1.iter().enumerate() {
            assert!((scale.pc1[index].abs() - (*expected).abs()).abs() < 1e-6);
        }
        for (index, expected) in expected_pc2.iter().enumerate() {
            assert!((scale.pc2[index].abs() - (*expected).abs()).abs() < 1e-6);
        }
        assert!(scale.pc1[0] > 0.0);
        assert!(scale.pc2[0] > 0.0);

        let unscaled = compute_pca(&values, false).unwrap();
        assert!((unscaled.pc1_percent - 64.61252881669162).abs() < 1e-9);
        assert!((unscaled.pc2_percent - 33.92772095473516).abs() < 1e-9);
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn validation_and_output_paths_match_python() {
        let work = temp_dir("validate");
        let matrix = fixture(&work);
        let output = work.join("out.png");
        let error = simple_pca(
            &work.join("missing.tsv"),
            &output,
            true,
            true,
            true,
            true,
            &mut |_| {},
        )
        .unwrap_err();
        assert!(error.starts_with("Matrix not found: "));
        fs::write(&matrix, "feature\tS1\tS2\nG1\t1\t2\n").unwrap();
        let error = simple_pca(&matrix, &output, true, true, true, true, &mut |_| {}).unwrap_err();
        assert_eq!(error, "PCA needs at least two features and two samples.");
        fs::write(&matrix, "feature\tS1\tS2\nG1\t1\tnan\nG2\t2\t3\n").unwrap();
        let error = simple_pca(&matrix, &output, true, true, true, true, &mut |_| {}).unwrap_err();
        assert_eq!(error, "SVD did not converge");
        assert_eq!(resolve_output_path(&matrix, ""), work.join("PCAplot.png"));
        assert_eq!(
            resolve_output_path(&matrix, &work.to_string_lossy()),
            work.join("PCAplot.png")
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
    fn simple_pca_reports_and_writes_png() {
        let work = temp_dir("plot");
        let matrix = fixture(&work);
        let output = work.join("pca.png");
        let mut logs = Vec::new();
        let stats = simple_pca(&matrix, &output, true, true, true, true, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.samples, 4);
        assert_eq!(stats.features, 5);
        assert!((stats.pc1 - 60.09936728817977).abs() < 1e-9);
        assert!((stats.pc2 - 38.551872825177384).abs() < 1e-9);
        assert_eq!(stats.out_path, output.to_string_lossy());
        assert_eq!(
            logs,
            vec![
                format!("{PREFIX} 4 sample(s), 5 feature(s)"),
                format!("{PREFIX} Wrote {}", output.display()),
            ]
        );
        assert_eq!(png_dimensions(&output), (960, 780));
        let _ = fs::remove_dir_all(work);
    }
}
