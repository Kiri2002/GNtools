use std::cmp::Ordering;
use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};
use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[Volcano]";
const MIN_PVALUE: f64 = 1.0e-300;
const WIDTH_IN: f64 = 6.8;
const HEIGHT_IN: f64 = 5.6;

const fn rgb(value: u32) -> (f64, f64, f64) {
    (
        ((value >> 16) & 0xff) as f64 / 255.0,
        ((value >> 8) & 0xff) as f64 / 255.0,
        (value & 0xff) as f64 / 255.0,
    )
}

const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const NS_COLOR: (f64, f64, f64) = rgb(0x9a9996);
const DOWN_COLOR: (f64, f64, f64) = rgb(0x1c71d8);
const UP_COLOR: (f64, f64, f64) = rgb(0xe01b24);
const LINE_COLOR: (f64, f64, f64) = rgb(0x77767b);

#[derive(Clone, Copy)]
enum TextAlign {
    Left,
    Center,
    Right,
}

#[derive(Debug, Clone)]
pub(crate) struct VolcanoStats {
    pub out_path: String,
    pub points: usize,
    pub up: usize,
    pub down: usize,
    pub ns: usize,
}

#[derive(Debug, Clone)]
struct Row {
    name: String,
    fold_change: f64,
    pvalue: f64,
}

#[derive(Debug, Clone)]
struct PreparedPoint {
    name: String,
    x: f64,
    y: f64,
    pvalue: f64,
}

#[derive(Debug, Clone)]
struct Significant {
    pvalue: f64,
    abs_fc: f64,
    index: usize,
}

#[derive(Debug, Default)]
struct Classification {
    not_significant: Vec<usize>,
    down: Vec<usize>,
    up: Vec<usize>,
    significant: Vec<Significant>,
}

struct TextMetrics {
    width: f64,
    height: f64,
    y_bearing: f64,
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

fn read_rows(
    path: &Path,
    gene_col: usize,
    fc_col: usize,
    p_col: usize,
) -> Result<Vec<Row>, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let raw = String::from_utf8_lossy(&bytes);
    let normalized = raw.replace("\r\n", "\n").replace('\r', "\n");
    let lines: Vec<&str> = normalized
        .split('\n')
        .filter(|line| !line.trim().is_empty() && !line.starts_with('#'))
        .collect();
    if lines.len() < 2 {
        return Err("The table needs a header and at least one data row.".to_string());
    }
    let needed = gene_col.max(fc_col).max(p_col);
    let mut rows = Vec::new();
    for (index, line) in lines.iter().enumerate().skip(1) {
        let line_number = index + 1;
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() <= needed {
            return Err(format!(
                "Line {line_number} has too few columns ({}).",
                columns.len()
            ));
        }
        let fold_change = parse_python_float(columns[fc_col]);
        let pvalue = parse_python_float(columns[p_col]);
        let (Some(fold_change), Some(pvalue)) = (fold_change, pvalue) else {
            return Err(format!("Non-numeric value on line {line_number}."));
        };
        rows.push(Row {
            name: columns[gene_col].to_string(),
            fold_change,
            pvalue,
        });
    }
    Ok(rows)
}

fn capped_pvalue(pvalue: f64) -> f64 {
    if pvalue.is_nan() {
        pvalue
    } else if pvalue > MIN_PVALUE {
        pvalue
    } else {
        MIN_PVALUE
    }
}

fn prepare_points(rows: &[Row], log2_fold_change: bool, neg_log_p: bool) -> Vec<PreparedPoint> {
    rows.iter()
        .map(|row| {
            let x = if log2_fold_change {
                if row.fold_change > 0.0 {
                    row.fold_change.log2()
                } else {
                    0.0
                }
            } else {
                row.fold_change
            };
            let y = if neg_log_p {
                -capped_pvalue(row.pvalue).log10()
            } else {
                row.pvalue
            };
            PreparedPoint {
                name: row.name.clone(),
                x,
                y,
                pvalue: row.pvalue,
            }
        })
        .collect()
}

fn fc_boundary(log2_fold_change: bool, fc_cutoff: f64) -> f64 {
    if log2_fold_change {
        fc_cutoff.log2()
    } else {
        fc_cutoff
    }
}

fn p_boundary(neg_log_p: bool, p_cutoff: f64) -> f64 {
    if neg_log_p {
        -p_cutoff.log10()
    } else {
        p_cutoff
    }
}

fn classify_points(points: &[PreparedPoint], p_cutoff: f64, fc_boundary: f64) -> Classification {
    let mut classification = Classification::default();
    for (index, point) in points.iter().enumerate() {
        if point.pvalue < p_cutoff && point.x.abs() > fc_boundary {
            classification.significant.push(Significant {
                pvalue: point.pvalue,
                abs_fc: point.x.abs(),
                index,
            });
            if point.x > 0.0 {
                classification.up.push(index);
            } else {
                classification.down.push(index);
            }
        } else {
            classification.not_significant.push(index);
        }
    }
    classification
}

fn top_significant_indices(significant: &[Significant], limit: i64) -> Vec<usize> {
    if limit <= 0 {
        return Vec::new();
    }
    let mut sorted = significant.to_vec();
    sorted.sort_by(|left, right| {
        left.pvalue
            .partial_cmp(&right.pvalue)
            .unwrap_or(Ordering::Equal)
            .then_with(|| {
                left.abs_fc
                    .partial_cmp(&right.abs_fc)
                    .unwrap_or(Ordering::Equal)
            })
            .then_with(|| left.index.cmp(&right.index))
    });
    sorted.truncate(limit as usize);
    sorted.into_iter().map(|entry| entry.index).collect()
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

fn fill_circle(context: &Context, x: f64, y: f64, radius: f64, color: (f64, f64, f64), alpha: f64) {
    context.new_path();
    context.arc(x, y, radius, 0.0, std::f64::consts::TAU);
    context.set_source_rgba(color.0, color.1, color.2, alpha);
    let _ = context.fill();
}

fn marker_radius(area: f64) -> f64 {
    area.sqrt() / 2.0 * PT_TO_PX
}

const LEGEND_ITEMS: [(&str, (f64, f64, f64), f64, f64); 3] = [
    ("Not significant", NS_COLOR, 12.0, 0.7),
    ("Down", DOWN_COLOR, 20.0, 0.85),
    ("Up", UP_COLOR, 20.0, 0.85),
];

fn render_volcano_png(
    points: &[PreparedPoint],
    classification: &Classification,
    out_png: &Path,
    log2_fold_change: bool,
    neg_log_p: bool,
    p_cutoff: f64,
    fc_cutoff: f64,
    top_labels: i64,
) -> Result<(), String> {
    let width = (WIDTH_IN * DPI).round() as i32;
    let height = (HEIGHT_IN * DPI).round() as i32;
    let (x_min, x_max) = auto_limits(points.iter().map(|point| point.x));
    let (y_min, y_max) = auto_limits(points.iter().map(|point| point.y));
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

    let title_size = 12.0 * PT_TO_PX;
    let axis_label_size = 10.0 * PT_TO_PX;
    let tick_label_size = 10.0 * PT_TO_PX;
    let annotation_size = 7.0 * PT_TO_PX;
    let legend_size = 8.0 * PT_TO_PX;
    let tick_length = 3.5 * PT_TO_PX;
    let tick_pad = 3.5 * PT_TO_PX;
    let label_pad = 4.0 * PT_TO_PX;
    let title_pad = 6.0 * PT_TO_PX;
    let figure_pad = 1.08 * 10.0 * PT_TO_PX;

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_metrics = measure_text(&scratch, "Volcano Plot", "Sans", title_size);
    let x_label_metrics = measure_text(
        &scratch,
        if log2_fold_change {
            "log2(Fold Change)"
        } else {
            "Fold Change"
        },
        "Sans",
        axis_label_size,
    );
    let y_label_metrics = measure_text(
        &scratch,
        if neg_log_p {
            "-log10(p-value)"
        } else {
            "p-value"
        },
        "Sans",
        axis_label_size,
    );
    let max_y_tick_width = y_tick_labels
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", tick_label_size).width)
        .fold(0.0_f64, f64::max);
    let max_x_tick_height = x_tick_labels
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", tick_label_size).height)
        .fold(0.0_f64, f64::max);
    let legend_max_width = LEGEND_ITEMS
        .iter()
        .map(|(label, _, _, _)| measure_text(&scratch, label, "Sans", legend_size).width)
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

    let draw_group = |indices: &[usize], color: (f64, f64, f64), area: f64, alpha: f64| {
        let radius = marker_radius(area);
        for &index in indices {
            let point = &points[index];
            if !point.x.is_finite() || !point.y.is_finite() {
                continue;
            }
            fill_circle(
                &context,
                map_x(point.x),
                map_y(point.y),
                radius,
                color,
                alpha,
            );
        }
    };
    draw_group(&classification.not_significant, NS_COLOR, 12.0, 0.7);
    draw_group(&classification.down, DOWN_COLOR, 20.0, 0.85);
    draw_group(&classification.up, UP_COLOR, 20.0, 0.85);

    let boundary_x = fc_boundary(log2_fold_change, fc_cutoff);
    let boundary_y = p_boundary(neg_log_p, p_cutoff);
    let mut reference_lines: Vec<(f64, f64, f64, f64)> = Vec::new();
    for x in [boundary_x, -boundary_x] {
        if x >= x_min && x <= x_max {
            let px = map_x(x);
            reference_lines.push((px, plot_top, px, plot_bottom));
        }
    }
    if boundary_y >= y_min && boundary_y <= y_max {
        let py = map_y(boundary_y);
        reference_lines.push((plot_left, py, plot_right, py));
    }
    if !reference_lines.is_empty() {
        let _ = context.save();
        context.set_source_rgb(LINE_COLOR.0, LINE_COLOR.1, LINE_COLOR.2);
        context.set_line_width(0.8 * PT_TO_PX);
        context.set_dash(&[2.96 * PT_TO_PX, 1.28 * PT_TO_PX], 0.0);
        for (x1, y1, x2, y2) in reference_lines {
            context.move_to(x1, y1);
            context.line_to(x2, y2);
        }
        let _ = context.stroke();
        context.set_dash(&[], 0.0);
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

    let label_indices = top_significant_indices(&classification.significant, top_labels);
    for index in label_indices {
        let point = &points[index];
        if !point.x.is_finite() || !point.y.is_finite() {
            continue;
        }
        let x = map_x(point.x) + 4.0 * PT_TO_PX;
        let baseline = map_y(point.y) - 4.0 * PT_TO_PX;
        draw_baseline_text(
            &context,
            &point.name,
            x,
            baseline,
            "Sans",
            annotation_size,
            TextAlign::Left,
            BLACK,
        );
    }

    draw_centered_rotated_text(
        &context,
        if neg_log_p {
            "-log10(p-value)"
        } else {
            "p-value"
        },
        figure_pad + y_label_metrics.height / 2.0,
        (plot_top + plot_bottom) / 2.0,
        -std::f64::consts::FRAC_PI_2,
        "Sans",
        axis_label_size,
        BLACK,
    );
    draw_top_centered_text(
        &context,
        if log2_fold_change {
            "log2(Fold Change)"
        } else {
            "Fold Change"
        },
        (plot_left + plot_right) / 2.0,
        x_tick_top + max_x_tick_height + label_pad,
        "Sans",
        axis_label_size,
        BLACK,
    );
    draw_baseline_text(
        &context,
        "Volcano Plot",
        (plot_left + plot_right) / 2.0,
        plot_top - title_pad,
        "Sans",
        title_size,
        TextAlign::Center,
        BLACK,
    );

    let legend_border = 0.4 * legend_size;
    let legend_handle = 2.0 * legend_size;
    let legend_handle_gap = 0.8 * legend_size;
    let legend_row_height = 1.4 * legend_size;
    let legend_width = legend_border * 2.0 + legend_handle + legend_handle_gap + legend_max_width;
    let legend_height = legend_border * 2.0 + legend_row_height * LEGEND_ITEMS.len() as f64;
    let legend_inset = 0.5 * legend_size;
    let candidates = [
        (
            plot_right - legend_inset - legend_width,
            plot_top + legend_inset,
        ),
        (plot_left + legend_inset, plot_top + legend_inset),
        (
            plot_left + legend_inset,
            plot_bottom - legend_inset - legend_height,
        ),
        (
            plot_right - legend_inset - legend_width,
            plot_bottom - legend_inset - legend_height,
        ),
        (
            plot_right - legend_inset - legend_width,
            (plot_top + plot_bottom - legend_height) / 2.0,
        ),
        (
            plot_left + legend_inset,
            (plot_top + plot_bottom - legend_height) / 2.0,
        ),
        (
            (plot_left + plot_right - legend_width) / 2.0,
            plot_bottom - legend_inset - legend_height,
        ),
        (
            (plot_left + plot_right - legend_width) / 2.0,
            plot_top + legend_inset,
        ),
        (
            (plot_left + plot_right - legend_width) / 2.0,
            (plot_top + plot_bottom - legend_height) / 2.0,
        ),
    ];
    let mut legend_x = candidates[0].0;
    let mut legend_y = candidates[0].1;
    let mut best_collisions = usize::MAX;
    for (candidate_x, candidate_y) in candidates {
        let collisions = points
            .iter()
            .filter(|point| point.x.is_finite() && point.y.is_finite())
            .filter(|point| {
                let px = map_x(point.x);
                let py = map_y(point.y);
                px >= candidate_x
                    && px <= candidate_x + legend_width
                    && py >= candidate_y
                    && py <= candidate_y + legend_height
            })
            .count();
        if collisions < best_collisions {
            best_collisions = collisions;
            legend_x = candidate_x;
            legend_y = candidate_y;
        }
    }
    for (row, (label, color, area, alpha)) in LEGEND_ITEMS.iter().enumerate() {
        let center_y =
            legend_y + legend_border + legend_row_height * row as f64 + legend_row_height / 2.0;
        fill_circle(
            &context,
            legend_x + legend_border + legend_handle / 2.0,
            center_y,
            marker_radius(*area),
            *color,
            *alpha,
        );
        draw_centered_text(
            &context,
            label,
            legend_x + legend_border + legend_handle + legend_handle_gap,
            center_y,
            "Sans",
            legend_size,
            TextAlign::Left,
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

pub(crate) fn volcano_plot(
    table_path: &Path,
    out_png: &Path,
    gene_col: i64,
    fc_col: i64,
    p_col: i64,
    log2_fold_change: bool,
    neg_log_p: bool,
    p_cutoff: f64,
    fc_cutoff: f64,
    top_labels: i64,
    log: &mut dyn FnMut(&str),
) -> Result<VolcanoStats, String> {
    if !table_path.is_file() {
        return Err(format!("Table not found: {}", table_path.display()));
    }
    if gene_col < 0 || fc_col < 0 || p_col < 0 {
        return Err("Column indexes must not be negative.".to_string());
    }
    if p_cutoff <= 0.0 || p_cutoff >= 1.0 {
        return Err("The p-value cut-off must be between 0 and 1.".to_string());
    }
    if fc_cutoff <= 0.0 {
        return Err("The fold-change cut-off must be positive.".to_string());
    }
    let rows = read_rows(
        table_path,
        gene_col as usize,
        fc_col as usize,
        p_col as usize,
    )?;
    let points = prepare_points(&rows, log2_fold_change, neg_log_p);
    let classification =
        classify_points(&points, p_cutoff, fc_boundary(log2_fold_change, fc_cutoff));
    render_volcano_png(
        &points,
        &classification,
        out_png,
        log2_fold_change,
        neg_log_p,
        p_cutoff,
        fc_cutoff,
        top_labels,
    )?;
    let stats = VolcanoStats {
        out_path: out_png.to_string_lossy().into_owned(),
        points: rows.len(),
        up: classification.up.len(),
        down: classification.down.len(),
        ns: classification.not_significant.len(),
    };
    log(&format!(
        "{PREFIX} Up: {}, down: {}, not significant: {}",
        stats.up, stats.down, stats.ns
    ));
    log(&format!("{PREFIX} Wrote {}", stats.out_path));
    Ok(stats)
}

fn resolve_output_path(table: &Path, output: &str) -> PathBuf {
    let output = output.trim();
    let mut path = if output.is_empty() || Path::new(output).is_dir() {
        let directory = if output.is_empty() {
            table
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .unwrap_or_else(|| Path::new("."))
        } else {
            Path::new(output)
        };
        directory.join("VolcanoPlot.png")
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
        .ok_or_else(|| format!("Volcano Plot page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_button = widget::<gtk::Button>(builder, "input_btn")?;
    let gene_spin = widget::<gtk::SpinButton>(builder, "gene_spin")?;
    let fc_spin = widget::<gtk::SpinButton>(builder, "fc_spin")?;
    let p_spin = widget::<gtk::SpinButton>(builder, "p_spin")?;
    let log2_check = widget::<gtk::CheckButton>(builder, "log2_check")?;
    let neglogp_check = widget::<gtk::CheckButton>(builder, "neglogp_check")?;
    let pcut_spin = widget::<gtk::SpinButton>(builder, "pcut_spin")?;
    let fccut_spin = widget::<gtk::SpinButton>(builder, "fccut_spin")?;
    let top_spin = widget::<gtk::SpinButton>(builder, "top_spin")?;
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
        "Select Data Table",
    );
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        true,
        "Save Volcano Plot PNG",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let table_text = input_entry.text().trim().to_string();
        if table_text.is_empty() || !Path::new(&table_text).is_file() {
            append_log(&log_view, &format!("{PREFIX} Error: select a data table."));
            return;
        }
        let table_path = PathBuf::from(&table_text);
        let output_path = resolve_output_path(&table_path, &output_entry.text());
        let gene_col = gene_spin.value_as_int() as i64;
        let fc_col = fc_spin.value_as_int() as i64;
        let p_col = p_spin.value_as_int() as i64;
        let log2_fold_change = log2_check.is_active();
        let neg_log_p = neglogp_check.is_active();
        let p_cutoff = pcut_spin.value();
        let fc_cutoff = fccut_spin.value();
        let top_labels = top_spin.value_as_int() as i64;
        append_log(&log_view, &format!("{PREFIX} Plotting {table_text} ..."));

        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                volcano_plot(
                    &table_path,
                    &output_path,
                    gene_col,
                    fc_col,
                    p_col,
                    log2_fold_change,
                    neg_log_p,
                    p_cutoff,
                    fc_cutoff,
                    top_labels,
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
                            "# Volcano Plot\nPoints: {}\nUp: {}\nDown: {}\nNot significant: {}\nOutput: {}\n",
                            stats.points, stats.up, stats.down, stats.ns, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# Volcano Plot\n\nError:\n{error}\n"),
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
            "gntools-rs-volcano-{}-{}-{}",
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

    fn sample_table(work: &Path) -> PathBuf {
        let path = work.join("volcano.tsv");
        fs::write(
            &path,
            "# gene\tFC\tp\n\ngene\tFC\tp\nG1\t4\t0.001\nG2\t0.25\t0.0001\nG3\t1.5\t0.02\nG4\t0.125\t0.005\nG5\t2\t0.01\nG6\t0.5\t0.00001\nG7\t8\t0.003\n",
        )
        .unwrap();
        path
    }

    #[test]
    fn read_rows_matches_python_comments_and_errors() {
        let work = temp_dir("rows");
        let path = sample_table(&work);
        let rows = read_rows(&path, 0, 1, 2).unwrap();
        assert_eq!(rows.len(), 7);
        assert_eq!(rows[0].name, "G1");
        assert_eq!(rows[0].fold_change, 4.0);

        fs::write(&path, "# header only\n").unwrap();
        let error = read_rows(&path, 0, 1, 2).unwrap_err();
        assert_eq!(error, "The table needs a header and at least one data row.");
        fs::write(&path, "gene\tFC\tp\nG1\t2\n").unwrap();
        let error = read_rows(&path, 0, 1, 2).unwrap_err();
        assert_eq!(error, "Line 2 has too few columns (2).");
        fs::write(&path, "gene\tFC\tp\nG1\t2\tnope\n").unwrap();
        let error = read_rows(&path, 0, 1, 2).unwrap_err();
        assert_eq!(error, "Non-numeric value on line 2.");
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn classification_and_labels_match_python_order() {
        let work = temp_dir("classify");
        let path = sample_table(&work);
        let rows = read_rows(&path, 0, 1, 2).unwrap();
        let points = prepare_points(&rows, true, true);
        assert_eq!(points[0].x, 2.0);
        assert_eq!(points[0].y, 3.0);
        let classification = classify_points(&points, 0.01, 2.0_f64.log2());
        assert_eq!(classification.up.len(), 2);
        assert_eq!(classification.down.len(), 2);
        assert_eq!(classification.not_significant.len(), 3);
        let labels = top_significant_indices(&classification.significant, 2);
        assert_eq!(labels, vec![1, 0]);

        let raw = prepare_points(&rows, false, false);
        assert_eq!(raw[0].x, 4.0);
        assert_eq!(raw[0].y, 0.001);
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn pvalue_floor_and_zero_fold_change_match_python() {
        let rows = vec![
            Row {
                name: "zero".to_string(),
                fold_change: 0.0,
                pvalue: 0.0,
            },
            Row {
                name: "nan".to_string(),
                fold_change: f64::NAN,
                pvalue: f64::NAN,
            },
        ];
        let points = prepare_points(&rows, true, true);
        assert_eq!(points[0].x, 0.0);
        assert_eq!(points[0].y, 300.0);
        assert!(points[1].x == 0.0);
        assert!(points[1].y.is_nan());
    }

    #[test]
    fn validation_and_output_paths_match_python() {
        let work = temp_dir("validate");
        let table = sample_table(&work);
        let output = work.join("out.png");
        let error = volcano_plot(
            &work.join("missing.tsv"),
            &output,
            0,
            1,
            2,
            false,
            true,
            0.01,
            2.0,
            10,
            &mut |_| {},
        )
        .unwrap_err();
        assert!(error.starts_with("Table not found: "));
        let error = volcano_plot(
            &table,
            &output,
            -1,
            1,
            2,
            false,
            true,
            0.01,
            2.0,
            10,
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(error, "Column indexes must not be negative.");
        let error = volcano_plot(
            &table,
            &output,
            0,
            1,
            2,
            false,
            true,
            1.0,
            2.0,
            10,
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(error, "The p-value cut-off must be between 0 and 1.");
        let error = volcano_plot(
            &table,
            &output,
            0,
            1,
            2,
            false,
            true,
            0.01,
            0.0,
            10,
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(error, "The fold-change cut-off must be positive.");

        assert_eq!(
            resolve_output_path(&table, ""),
            work.join("VolcanoPlot.png")
        );
        assert_eq!(
            resolve_output_path(&table, &work.to_string_lossy()),
            work.join("VolcanoPlot.png")
        );
        assert_eq!(
            resolve_output_path(&table, &work.join("custom").to_string_lossy()),
            work.join("custom.png")
        );
        assert_eq!(
            resolve_output_path(&table, &work.join("custom.PNG").to_string_lossy()),
            work.join("custom.PNG")
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn volcano_plot_reports_counts_and_writes_figure() {
        let work = temp_dir("plot");
        let table = sample_table(&work);
        let output = work.join("plot.png");
        let mut logs = Vec::new();
        let stats = volcano_plot(
            &table,
            &output,
            0,
            1,
            2,
            true,
            true,
            0.01,
            2.0,
            2,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.points, 7);
        assert_eq!(stats.up, 2);
        assert_eq!(stats.down, 2);
        assert_eq!(stats.ns, 3);
        assert_eq!(stats.out_path, output.to_string_lossy());
        assert_eq!(
            logs,
            vec![
                format!("{PREFIX} Up: 2, down: 2, not significant: 3"),
                format!("{PREFIX} Wrote {}", output.display()),
            ]
        );
        assert_eq!(png_dimensions(&output), (1020, 840));
        let _ = fs::remove_dir_all(work);
    }
}
