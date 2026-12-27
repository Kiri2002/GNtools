use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};
use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[DEGsDist]";
const BAR_WIDTH: f64 = 0.38;
const DEFAULT_NUMBER_FORMAT: &str = "%.0f";

const fn rgb(value: u32) -> (f64, f64, f64) {
    (
        ((value >> 16) & 0xff) as f64 / 255.0,
        ((value >> 8) & 0xff) as f64 / 255.0,
        (value & 0xff) as f64 / 255.0,
    )
}

const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const UP_COLOR: (f64, f64, f64) = rgb(0xe01b24);
const DOWN_COLOR: (f64, f64, f64) = rgb(0x1c71d8);

#[derive(Clone, Copy)]
enum TextAlign {
    Left,
    Center,
    Right,
}

#[derive(Clone, Copy, Default)]
struct FormatFlags {
    alt: bool,
    zero: bool,
    left: bool,
    space: bool,
    plus: bool,
}

#[derive(Clone, Copy)]
struct FormatSpec {
    flags: FormatFlags,
    width: Option<usize>,
    precision: Option<usize>,
    kind: char,
}

struct TextMetrics {
    width: f64,
    height: f64,
    y_bearing: f64,
}

#[derive(Debug, Clone)]
pub(crate) struct DegsDistStats {
    pub out_path: String,
    pub comparisons: usize,
    pub up: f64,
    pub down: f64,
}

#[derive(Debug, Clone)]
struct Row {
    name: String,
    up: f64,
    down: f64,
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

fn read_counts(path: &Path, log: &mut dyn FnMut(&str)) -> Result<Vec<Row>, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let raw = String::from_utf8_lossy(&bytes);
    let normalized = raw.replace("\r\n", "\n").replace('\r', "\n");
    let mut rows = Vec::new();
    for (index, line) in normalized.split('\n').enumerate() {
        let line_number = index + 1;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 3 {
            log(&format!("{PREFIX} Skip short line {line_number}"));
            continue;
        }
        let up = parse_python_float(columns[1]);
        let down = parse_python_float(columns[2]);
        let (Some(up), Some(down)) = (up, down) else {
            log(&format!("{PREFIX} Skip non-numeric line {line_number}"));
            continue;
        };
        rows.push(Row {
            name: columns[0].to_string(),
            up,
            down,
        });
    }
    if rows.is_empty() {
        return Err("No data rows found (need group<TAB>up<TAB>down).".to_string());
    }
    Ok(rows)
}

fn python_float_repr(value: f64) -> String {
    if value.is_nan() {
        return "nan".to_string();
    }
    if value.is_infinite() {
        return if value.is_sign_negative() {
            "-inf".to_string()
        } else {
            "inf".to_string()
        };
    }
    let text = format!("{value:?}");
    if let Some(index) = text.find('e') {
        let (mantissa, exponent_text) = text.split_at(index);
        let exponent = exponent_text[1..].parse::<i32>().unwrap_or(0);
        return format!("{mantissa}e{exponent:+03}");
    }
    text
}

fn parse_python_percent(format: &str) -> Option<(String, FormatSpec, String)> {
    let mut before = String::new();
    let mut after = String::new();
    let mut spec: Option<FormatSpec> = None;
    let mut index = 0usize;
    while index < format.len() {
        let character = format[index..].chars().next()?;
        if character != '%' {
            if spec.is_none() {
                before.push(character);
            } else {
                after.push(character);
            }
            index += character.len_utf8();
            continue;
        }
        index += 1;
        let next = format[index..].chars().next()?;
        if next == '%' {
            if spec.is_none() {
                before.push('%');
            } else {
                after.push('%');
            }
            index += 1;
            continue;
        }
        if next == '(' {
            return None;
        }
        let mut flags = FormatFlags::default();
        loop {
            let Some(character) = format[index..].chars().next() else {
                break;
            };
            match character {
                '#' => flags.alt = true,
                '0' => flags.zero = true,
                '-' => flags.left = true,
                ' ' => flags.space = true,
                '+' => flags.plus = true,
                _ => break,
            }
            index += character.len_utf8();
        }
        if format[index..].starts_with('*') {
            return None;
        }
        let width_start = index;
        while index < format.len() && format.as_bytes()[index].is_ascii_digit() {
            index += 1;
        }
        let width = if index > width_start {
            Some(format[width_start..index].parse::<usize>().ok()?)
        } else {
            None
        };
        let mut precision = None;
        if format[index..].starts_with('.') {
            index += 1;
            if format[index..].starts_with('*') {
                return None;
            }
            let precision_start = index;
            while index < format.len() && format.as_bytes()[index].is_ascii_digit() {
                index += 1;
            }
            let digits = &format[precision_start..index];
            precision = Some(if digits.is_empty() {
                0
            } else {
                digits.parse::<usize>().ok()?
            });
        }
        while let Some(character) = format[index..].chars().next() {
            if matches!(character, 'h' | 'l' | 'L') {
                index += character.len_utf8();
            } else {
                break;
            }
        }
        let kind = format[index..].chars().next()?;
        index += kind.len_utf8();
        if spec.is_some()
            || !matches!(
                kind,
                'f' | 'F' | 'e' | 'E' | 'g' | 'G' | 'd' | 'i' | 'u' | 's' | 'r' | 'a'
            )
        {
            return None;
        }
        spec = Some(FormatSpec {
            flags,
            width,
            precision,
            kind,
        });
    }
    let spec = spec?;
    Some((before, spec, after))
}

fn strip_trailing_zeros(text: &str) -> String {
    if !text.contains('.') {
        return text.to_string();
    }
    let trimmed = text.trim_end_matches('0').trim_end_matches('.');
    trimmed.to_string()
}

fn normalize_scientific(raw: &str, upper: bool, alt: bool) -> String {
    let (mantissa, exponent_text) = raw.split_once('e').unwrap_or((raw, "0"));
    let exponent = exponent_text.parse::<i32>().unwrap_or(0);
    let mut mantissa = mantissa.to_string();
    if alt && !mantissa.contains('.') {
        mantissa.push('.');
    }
    let marker = if upper { 'E' } else { 'e' };
    format!("{mantissa}{marker}{exponent:+03}")
}

fn general_format(magnitude: f64, precision: usize, upper: bool, alt: bool) -> String {
    let precision = precision.max(1);
    if magnitude == 0.0 {
        if alt {
            if precision > 1 {
                return format!("0.{}", "0".repeat(precision - 1));
            }
            return "0.".to_string();
        }
        return "0".to_string();
    }
    let raw = format!("{:.*e}", precision - 1, magnitude);
    let (raw_mantissa, exponent_text) = raw.split_once('e').unwrap_or((raw.as_str(), "0"));
    let exponent = exponent_text.parse::<i32>().unwrap_or(0);
    let use_scientific = exponent < -4 || exponent >= precision as i32;
    if use_scientific {
        let marker = if upper { 'E' } else { 'e' };
        let mut mantissa = if alt {
            let mut value = raw_mantissa.to_string();
            if !value.contains('.') {
                value.push('.');
            }
            value
        } else {
            strip_trailing_zeros(raw_mantissa)
        };
        if marker == 'E' {
            mantissa = mantissa.replace('e', "E");
        }
        format!("{mantissa}{marker}{exponent:+03}")
    } else {
        let fixed_precision = (precision as i32 - 1 - exponent).max(0) as usize;
        let body = format!("{:.*}", fixed_precision, magnitude);
        if alt {
            if body.contains('.') {
                body
            } else {
                format!("{body}.")
            }
        } else {
            strip_trailing_zeros(&body)
        }
    }
}

fn numeric_sign(flags: FormatFlags, negative: bool) -> String {
    if negative {
        "-".to_string()
    } else if flags.plus {
        "+".to_string()
    } else if flags.space {
        " ".to_string()
    } else {
        String::new()
    }
}

fn pad_numeric(flags: FormatFlags, width: Option<usize>, body: &str, sign: &str) -> String {
    let Some(width) = width else {
        return format!("{sign}{body}");
    };
    let total = sign.chars().count() + body.chars().count();
    if width <= total {
        return format!("{sign}{body}");
    }
    let padding = width - total;
    if flags.left {
        format!("{sign}{body}{}", " ".repeat(padding))
    } else if flags.zero {
        format!("{sign}{}{body}", "0".repeat(padding))
    } else {
        format!("{}{sign}{body}", " ".repeat(padding))
    }
}

fn pad_string(flags: FormatFlags, width: Option<usize>, text: &str) -> String {
    let Some(width) = width else {
        return text.to_string();
    };
    let length = text.chars().count();
    if width <= length {
        return text.to_string();
    }
    let padding = width - length;
    if flags.left {
        format!("{text}{}", " ".repeat(padding))
    } else {
        format!("{}{text}", " ".repeat(padding))
    }
}

fn format_python_spec(spec: FormatSpec, value: f64) -> Option<String> {
    let flags = spec.flags;
    match spec.kind {
        'f' | 'F' => {
            let upper = spec.kind == 'F';
            let (body, negative) = if value.is_nan() {
                (if upper { "NAN" } else { "nan" }.to_string(), false)
            } else if value.is_infinite() {
                (
                    if upper { "INF" } else { "inf" }.to_string(),
                    value.is_sign_negative(),
                )
            } else {
                let precision = spec.precision.unwrap_or(6);
                let mut body = format!("{:.*}", precision, value.abs());
                if flags.alt && precision == 0 && !body.contains('.') {
                    body.push('.');
                }
                (body, value.is_sign_negative())
            };
            Some(pad_numeric(
                flags,
                spec.width,
                &body,
                &numeric_sign(flags, negative),
            ))
        }
        'e' | 'E' => {
            let upper = spec.kind == 'E';
            let (body, negative) = if value.is_nan() {
                (if upper { "NAN" } else { "nan" }.to_string(), false)
            } else if value.is_infinite() {
                (
                    if upper { "INF" } else { "inf" }.to_string(),
                    value.is_sign_negative(),
                )
            } else {
                let precision = spec.precision.unwrap_or(6);
                let raw = format!("{:.*e}", precision, value.abs());
                (
                    normalize_scientific(&raw, upper, flags.alt),
                    value.is_sign_negative(),
                )
            };
            Some(pad_numeric(
                flags,
                spec.width,
                &body,
                &numeric_sign(flags, negative),
            ))
        }
        'g' | 'G' => {
            let upper = spec.kind == 'G';
            let (body, negative) = if value.is_nan() {
                (if upper { "NAN" } else { "nan" }.to_string(), false)
            } else if value.is_infinite() {
                (
                    if upper { "INF" } else { "inf" }.to_string(),
                    value.is_sign_negative(),
                )
            } else {
                let precision = spec.precision.unwrap_or(6);
                (
                    general_format(value.abs(), precision, upper, flags.alt),
                    value.is_sign_negative(),
                )
            };
            Some(pad_numeric(
                flags,
                spec.width,
                &body,
                &numeric_sign(flags, negative),
            ))
        }
        'd' | 'i' | 'u' => {
            if !value.is_finite() {
                return None;
            }
            let truncated = value.trunc();
            if truncated < i128::MIN as f64 || truncated > i128::MAX as f64 {
                return None;
            }
            let integer = truncated as i128;
            let magnitude = integer.unsigned_abs().to_string();
            let mut digits = magnitude;
            if let Some(precision) = spec.precision {
                let precision = precision.max(1);
                if digits.len() < precision {
                    digits = format!("{}{digits}", "0".repeat(precision - digits.len()));
                }
            }
            Some(pad_numeric(
                flags,
                spec.width,
                &digits,
                &numeric_sign(flags, integer < 0),
            ))
        }
        's' | 'r' | 'a' => {
            let mut text = python_float_repr(value);
            if let Some(precision) = spec.precision {
                text = text.chars().take(precision).collect();
            }
            Some(pad_string(flags, spec.width, &text))
        }
        _ => None,
    }
}

fn python_percent_format(format: &str, value: f64) -> String {
    let fallback = python_float_repr(value);
    let Some((before, spec, after)) = parse_python_percent(format) else {
        return fallback;
    };
    match format_python_spec(spec, value) {
        Some(body) => format!("{before}{body}{after}"),
        None => fallback,
    }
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

fn draw_bottom_centered_text(
    context: &Context,
    value: &str,
    x: f64,
    bottom: f64,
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
    let baseline = extents
        .map(|value| bottom - value.y_bearing() - value.height())
        .unwrap_or(bottom);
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

fn bar_y_limits(rows: &[Row]) -> (f64, f64) {
    let mut minimum = f64::INFINITY;
    let mut maximum = f64::NEG_INFINITY;
    let mut any = false;
    for row in rows {
        for value in [row.up, row.down] {
            if value.is_finite() {
                any = true;
                minimum = minimum.min(value);
                maximum = maximum.max(value);
            }
        }
    }
    if !any {
        return auto_limits(std::iter::once(0.0));
    }
    minimum = minimum.min(0.0);
    maximum = maximum.max(0.0);
    if minimum == maximum {
        return auto_limits(std::iter::once(0.0));
    }
    let pad = (maximum - minimum) * 0.05;
    let mut lower = minimum - pad;
    let mut upper = maximum + pad;
    if minimum >= 0.0 {
        lower = 0.0;
    }
    if maximum <= 0.0 {
        upper = 0.0;
    }
    (lower, upper)
}

fn bar_x_limits(comparisons: usize) -> (f64, f64) {
    let left = -BAR_WIDTH;
    let right = comparisons.saturating_sub(1) as f64 + BAR_WIDTH;
    let pad = (right - left) * 0.05;
    (left - pad, right + pad)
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

fn overlap_area(first: (f64, f64, f64, f64), second: (f64, f64, f64, f64)) -> f64 {
    let width = (first.2.min(second.2) - first.0.max(second.0)).max(0.0);
    let height = (first.3.min(second.3) - first.1.max(second.1)).max(0.0);
    width * height
}

fn render_degs_dist_png(
    rows: &[Row],
    out_png: &Path,
    number_format: &str,
    title: &str,
) -> Result<(), String> {
    let comparisons = rows.len();
    let width_in = 6.5_f64.max(comparisons as f64 * 1.1 + 2.0);
    let height_in = 3.6_f64.max((comparisons as f64 * 0.55 + 2.0).min(14.0));
    let width = (width_in * DPI).round() as i32;
    let height = (height_in * DPI).round() as i32;
    let (y_min, y_max) = bar_y_limits(rows);
    let (x_min, x_max) = bar_x_limits(comparisons);
    let (y_ticks, y_step) = nice_ticks(y_min, y_max, 10);
    let y_tick_labels: Vec<String> = y_ticks
        .iter()
        .map(|value| format_tick(*value, y_step))
        .collect();

    let title_size = 12.0 * PT_TO_PX;
    let axis_label_size = 10.0 * PT_TO_PX;
    let x_label_size = 8.0 * PT_TO_PX;
    let y_tick_size = 10.0 * PT_TO_PX;
    let label_size = 7.0 * PT_TO_PX;
    let legend_size = 8.0 * PT_TO_PX;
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
    let y_label_metrics = measure_text(&scratch, "Number of DEGs", "Sans", axis_label_size);
    let max_y_tick_width = y_tick_labels
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", y_tick_size).width)
        .fold(0.0_f64, f64::max);
    let diagonal = std::f64::consts::FRAC_1_SQRT_2;
    let max_x_tick_extent = rows
        .iter()
        .map(|row| {
            let metrics = measure_text(&scratch, &row.name, "Sans", x_label_size);
            (metrics.width + metrics.height) * diagonal
        })
        .fold(0.0_f64, f64::max);
    let legend_max_width = ["Up", "Down"]
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", legend_size).width)
        .fold(0.0_f64, f64::max);
    drop(scratch);
    drop(scratch_surface);

    let top_margin = figure_pad
        + title_metrics
            .as_ref()
            .map(|metrics| title_pad + (-metrics.y_bearing))
            .unwrap_or(0.0);
    let left_margin = (figure_pad
        + y_label_metrics.height
        + label_pad
        + max_y_tick_width
        + tick_pad
        + tick_length)
        .max(figure_pad + max_x_tick_extent + tick_pad + tick_length);
    let bottom_margin = figure_pad + max_x_tick_extent + tick_pad + tick_length;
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

    let mut bar_rectangles: Vec<(f64, f64, f64, f64)> = Vec::new();
    for (is_down, color) in [(false, UP_COLOR), (true, DOWN_COLOR)] {
        for (index, row) in rows.iter().enumerate() {
            let value = if is_down { row.down } else { row.up };
            if !value.is_finite() {
                continue;
            }
            let position = index as f64;
            let (x0, x1) = if is_down {
                (position, position + BAR_WIDTH)
            } else {
                (position - BAR_WIDTH, position)
            };
            let top = map_y(value.max(0.0));
            let bottom = map_y(value.min(0.0));
            let left = map_x(x0);
            let right = map_x(x1);
            fill_rectangle(&context, left, top, right, bottom, color);
            bar_rectangles.push((left, top, right, bottom));
        }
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
            y_tick_size,
            TextAlign::Right,
            BLACK,
        );
    }

    let x_tick_top = plot_bottom + tick_length + tick_pad;
    for (index, row) in rows.iter().enumerate() {
        let x = map_x(index as f64);
        context.move_to(x, plot_bottom);
        context.line_to(x, plot_bottom + tick_length);
        let _ = context.stroke();
        draw_rotated_top_right_text(
            &context,
            &row.name,
            x,
            x_tick_top,
            -std::f64::consts::FRAC_PI_4,
            "Sans",
            x_label_size,
            BLACK,
        );
    }

    for (is_down, _) in [(false, UP_COLOR), (true, DOWN_COLOR)] {
        for (index, row) in rows.iter().enumerate() {
            let value = if is_down { row.down } else { row.up };
            if !value.is_finite() {
                continue;
            }
            let text = python_percent_format(number_format, value);
            if text.is_empty() {
                continue;
            }
            let position = index as f64;
            let center = if is_down {
                position + BAR_WIDTH / 2.0
            } else {
                position - BAR_WIDTH / 2.0
            };
            draw_bottom_centered_text(
                &context,
                &text,
                map_x(center),
                map_y(value),
                "Sans",
                label_size,
                BLACK,
            );
        }
    }

    let legend_border = 0.4 * legend_size;
    let legend_handle = 2.0 * legend_size;
    let legend_handle_gap = 0.8 * legend_size;
    let legend_handle_height = 0.7 * legend_size;
    let legend_row_height = 1.4 * legend_size;
    let legend_width = legend_border * 2.0 + legend_handle + legend_handle_gap + legend_max_width;
    let legend_height = legend_border * 2.0 + legend_row_height * 2.0;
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
    let mut best_collision = f64::MAX;
    for (candidate_x, candidate_y) in candidates {
        let legend_box = (
            candidate_x,
            candidate_y,
            candidate_x + legend_width,
            candidate_y + legend_height,
        );
        let collision: f64 = bar_rectangles
            .iter()
            .map(|rectangle| overlap_area(*rectangle, legend_box))
            .sum();
        if collision < best_collision {
            best_collision = collision;
            legend_x = candidate_x;
            legend_y = candidate_y;
        }
    }
    for (row, (label, color)) in [("Up", UP_COLOR), ("Down", DOWN_COLOR)].iter().enumerate() {
        let center_y =
            legend_y + legend_border + legend_row_height * row as f64 + legend_row_height / 2.0;
        fill_rectangle(
            &context,
            legend_x + legend_border,
            center_y - legend_handle_height / 2.0,
            legend_x + legend_border + legend_handle,
            center_y + legend_handle_height / 2.0,
            *color,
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

    draw_centered_rotated_text(
        &context,
        "Number of DEGs",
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

pub(crate) fn degs_dist_plot(
    table_path: &Path,
    out_png: &Path,
    number_format: &str,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<DegsDistStats, String> {
    if !table_path.is_file() {
        return Err(format!("Table not found: {}", table_path.display()));
    }
    let rows = read_counts(table_path, log)?;
    render_degs_dist_png(&rows, out_png, number_format, title)?;
    let up: f64 = rows.iter().map(|row| row.up).sum();
    let down: f64 = rows.iter().map(|row| row.down).sum();
    let stats = DegsDistStats {
        out_path: out_png.to_string_lossy().into_owned(),
        comparisons: rows.len(),
        up,
        down,
    };
    log(&format!("{PREFIX} {} comparison(s)", stats.comparisons));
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
        directory.join("DEGsDistPlot.png")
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
        .ok_or_else(|| format!("DEGs Dist Plot page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_button = widget::<gtk::Button>(builder, "input_btn")?;
    let format_entry = widget::<gtk::Entry>(builder, "format_entry")?;
    let title_entry = widget::<gtk::Entry>(builder, "title_entry")?;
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
        "Select DEG Count Table",
    );
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        true,
        "Save DEGs Dist Plot PNG",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let table_text = input_entry.text().trim().to_string();
        if table_text.is_empty() || !Path::new(&table_text).is_file() {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: select a DEG count table."),
            );
            return;
        }
        let table_path = PathBuf::from(&table_text);
        let output_path = resolve_output_path(&table_path, &output_entry.text());
        let format_text = format_entry.text().to_string();
        let number_format = if format_text.is_empty() {
            DEFAULT_NUMBER_FORMAT.to_string()
        } else {
            format_text
        };
        let title = title_entry.text().trim().to_string();
        append_log(&log_view, &format!("{PREFIX} Drawing {table_text} ..."));

        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                degs_dist_plot(
                    &table_path,
                    &output_path,
                    &number_format,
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
                            "# DEGs Dist Plot\nComparisons: {}\nTotal up: {}\nTotal down: {}\nOutput: {}\n",
                            stats.comparisons,
                            python_percent_format("%.0f", stats.up),
                            python_percent_format("%.0f", stats.down),
                            stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# DEGs Dist Plot\n\nError:\n{error}\n"),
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
            "gntools-rs-degs-{}-{}-{}",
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
        let path = work.join("degs.tsv");
        fs::write(
            &path,
            "# comparison\tup\tdown\n\nComp1\t10\t5\nComp2\t20\t7\nComp3\t30\t15\nComp4\t40\t20\n",
        )
        .unwrap();
        path
    }

    #[test]
    fn read_counts_logs_skipped_lines_and_errors() {
        let work = temp_dir("read");
        let path = work.join("mixed.tsv");
        fs::write(
            &path,
            "# comment\nComp1\t10\t5\nshort\t1\nbad\t1\tx\nExtra\t2\t3\tignored\n\nComp2\t1.5\t2.5\n",
        )
        .unwrap();
        let mut logs = Vec::new();
        let rows = read_counts(&path, &mut |message| logs.push(message.to_string())).unwrap();
        assert_eq!(rows.len(), 3);
        assert_eq!(rows[0].name, "Comp1");
        assert_eq!(rows[1].name, "Extra");
        assert_eq!(rows[2].up, 1.5);
        assert_eq!(
            logs,
            vec![
                format!("{PREFIX} Skip short line 3"),
                format!("{PREFIX} Skip non-numeric line 4"),
            ]
        );

        fs::write(&path, "# only comments\nshort\t1\nbad\tx\ty\n").unwrap();
        let mut logs = Vec::new();
        let error = read_counts(&path, &mut |message| logs.push(message.to_string())).unwrap_err();
        assert_eq!(error, "No data rows found (need group<TAB>up<TAB>down).");
        assert_eq!(
            logs,
            vec![
                format!("{PREFIX} Skip short line 2"),
                format!("{PREFIX} Skip non-numeric line 3"),
            ]
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn number_formats_match_python_percent_operator() {
        let cases = [
            ("%.0f", 1.5, "2"),
            ("%.1f", 1.5, "1.5"),
            ("%f", 1.5, "1.500000"),
            ("%10.2f", 1.5, "      1.50"),
            ("%+8.2f", 1.5, "   +1.50"),
            ("%-8.2f", 1.5, "1.50    "),
            ("%08.2f", 1.5, "00001.50"),
            ("%.0e", 1.5, "2e+00"),
            ("%.2e", 1.5, "1.50e+00"),
            ("%.3g", 1.5, "1.5"),
            ("%g", 1.5, "1.5"),
            ("%#g", 1.5, "1.50000"),
            ("%d", 1.5, "1"),
            ("%5d", 1.5, "    1"),
            ("%05d", 1.5, "00001"),
            ("%.2d", 1.5, "01"),
            ("%s", 1.5, "1.5"),
            ("%r", 1.5, "1.5"),
            ("%.2s", 1.5, "1."),
            ("%x", 1.5, "1.5"),
            ("%c", 1.5, "1.5"),
            ("bad", 1.5, "1.5"),
            ("%s %s", 1.5, "1.5"),
            ("%% %.1f", 1.5, "% 1.5"),
            ("%*.*f", 1.5, "1.5"),
            ("%.2q", 1.5, "1.5"),
        ];
        for (format, value, expected) in cases {
            assert_eq!(
                python_percent_format(format, value),
                expected,
                "format {format:?} on {value}"
            );
        }
        assert_eq!(python_percent_format("%.0f", 2.5), "2");
        assert_eq!(python_percent_format("%.0f", -2.5), "-2");
        assert_eq!(python_percent_format("%g", 1_000_000.0), "1e+06");
        assert_eq!(python_percent_format("%#g", 1_000_000.0), "1.00000e+06");
        assert_eq!(python_percent_format("%.3g", 0.00001), "1e-05");
        assert_eq!(python_percent_format("%s", 1e20), "1e+20");
        assert_eq!(python_percent_format("%g", 100_000.0), "100000");
    }

    #[test]
    fn y_limits_match_matplotlib_sticky_zero() {
        let row = |up, down| Row {
            name: "test".to_string(),
            up,
            down,
        };
        assert_eq!(bar_y_limits(&[row(10.0, 5.0)]), (0.0, 10.5));
        assert_eq!(bar_y_limits(&[row(-5.0, 3.0)]), (-5.4, 3.4));
        assert_eq!(bar_y_limits(&[row(-5.0, -2.0)]), (-5.25, 0.0));
        let (low, high) = bar_y_limits(&[row(0.0, 0.0)]);
        assert!((low + 0.055).abs() < 1e-9);
        assert!((high - 0.055).abs() < 1e-9);
    }

    #[test]
    fn validation_and_output_paths_match_python() {
        let work = temp_dir("validate");
        let table = sample_table(&work);
        let output = work.join("out.png");
        let error = degs_dist_plot(
            &work.join("missing.tsv"),
            &output,
            "%.0f",
            "DEGs Dist Plot",
            &mut |_| {},
        )
        .unwrap_err();
        assert!(error.starts_with("Table not found: "));
        assert_eq!(
            resolve_output_path(&table, ""),
            work.join("DEGsDistPlot.png")
        );
        assert_eq!(
            resolve_output_path(&table, &work.to_string_lossy()),
            work.join("DEGsDistPlot.png")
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
    fn degs_dist_reports_totals_logs_and_writes_figure() {
        let work = temp_dir("plot");
        let table = sample_table(&work);
        let output = work.join("plot.png");
        let mut logs = Vec::new();
        let stats = degs_dist_plot(&table, &output, "%.1f", "GTK Plot", &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.comparisons, 4);
        assert_eq!(stats.up, 100.0);
        assert_eq!(stats.down, 47.0);
        assert_eq!(stats.out_path, output.to_string_lossy());
        assert_eq!(
            logs,
            vec![
                format!("{PREFIX} 4 comparison(s)"),
                format!("{PREFIX} Wrote {}", output.display()),
            ]
        );
        assert_eq!(png_dimensions(&output), (975, 630));
        let _ = fs::remove_dir_all(work);
    }
}
