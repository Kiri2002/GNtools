use std::collections::HashMap;
use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};
use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[ExpressionPlot]";

const fn rgb(value: u32) -> (f64, f64, f64) {
    (
        ((value >> 16) & 0xff) as f64 / 255.0,
        ((value >> 8) & 0xff) as f64 / 255.0,
        (value & 0xff) as f64 / 255.0,
    )
}

const TAB20: [(f64, f64, f64); 20] = [
    rgb(0x1f77b4),
    rgb(0xaec7e8),
    rgb(0xff7f0e),
    rgb(0xffbb78),
    rgb(0x2ca02c),
    rgb(0x98df8a),
    rgb(0xd62728),
    rgb(0xff9896),
    rgb(0x9467bd),
    rgb(0xc5b0d5),
    rgb(0x8c564b),
    rgb(0xc49c94),
    rgb(0xe377c2),
    rgb(0xf7b6d2),
    rgb(0x7f7f7f),
    rgb(0xc7c7c7),
    rgb(0xbcbd22),
    rgb(0xdbdb8d),
    rgb(0x17becf),
    rgb(0x9edae5),
];

const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);

#[derive(Clone, Copy)]
enum TextAlign {
    Left,
    Center,
    Right,
}

#[derive(Debug, Clone)]
pub(crate) struct ExprPlotStats {
    pub out_path: String,
    pub genes: usize,
    pub samples: usize,
}

struct TextMetrics {
    width: f64,
    height: f64,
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

pub(crate) fn read_matrix(
    path: &Path,
) -> Result<(Vec<String>, Vec<String>, Vec<Vec<f64>>), String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let raw = String::from_utf8_lossy(&bytes);
    let normalized = raw.replace("\r\n", "\n").replace('\r', "\n");
    let lines: Vec<&str> = normalized
        .split('\n')
        .filter(|line| !line.trim().is_empty() && !line.starts_with('#'))
        .collect();
    if lines.len() < 2 {
        return Err("The matrix needs a header row and data rows.".to_string());
    }
    let header: Vec<&str> = lines[0].split('\t').collect();
    let expected = header.len().saturating_sub(1);
    let columns: Vec<String> = header[1..]
        .iter()
        .map(|value| (*value).to_string())
        .collect();
    let mut names = Vec::new();
    let mut rows = Vec::new();
    for (index, line) in lines.iter().enumerate().skip(1) {
        let cells: Vec<&str> = line.split('\t').collect();
        let values = &cells[1..];
        if values.len() != expected {
            return Err(format!(
                "Row {} has {} value(s), expected {}.",
                index + 1,
                values.len(),
                expected
            ));
        }
        names.push(cells[0].to_string());
        let mut parsed = Vec::with_capacity(expected);
        for value in values {
            match parse_python_float(value) {
                Some(value) => parsed.push(value),
                None => {
                    return Err(format!("Non-numeric value on row {}.", index + 1));
                }
            }
        }
        rows.push(parsed);
    }
    Ok((columns, names, rows))
}

pub(crate) fn resolve_output_path(matrix: &Path, output: &str) -> PathBuf {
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
        directory.join("ExpressionPlot.png")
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

fn measure_text(context: &Context, value: &str, family: &str, size: f64) -> TextMetrics {
    let _ = context.save();
    context.select_font_face(family, FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    let metrics = context
        .text_extents(value)
        .map(|extents| TextMetrics {
            width: extents.x_advance(),
            height: extents.height(),
        })
        .unwrap_or(TextMetrics {
            width: 0.0,
            height: size,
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

fn nice_ticks(min: f64, max: f64, target: usize) -> (Vec<f64>, f64) {
    let span = (max - min).abs();
    if span == 0.0 || !span.is_finite() {
        return (vec![min], 1.0);
    }
    let raw = span / target.max(1) as f64;
    let magnitude = 10.0_f64.powf(raw.log10().floor());
    let normalized = raw / magnitude;
    let step = magnitude
        * if normalized <= 1.0 {
            1.0
        } else if normalized <= 2.0 {
            2.0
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

fn format_tick(value: f64, step: f64) -> String {
    let value = if value == 0.0 { 0.0 } else { value };
    if !value.is_finite() {
        return value.to_string();
    }
    if value.abs() >= 1_000_000.0 || (value != 0.0 && value.abs() < 1e-4 && step < 1.0) {
        return format!("{value:.2e}");
    }
    let decimals = if step >= 1.0 {
        0
    } else {
        (-step.log10()).ceil().clamp(0.0, 6.0) as usize
    };
    format!("{value:.decimals$}")
}

fn render_expression_png(
    columns: &[String],
    row_names: &[String],
    values: &[Vec<f64>],
    chosen: &[usize],
    out_png: &Path,
    title: &str,
) -> Result<(), String> {
    let mut minimum = f64::INFINITY;
    let mut maximum = f64::NEG_INFINITY;
    for &gene_index in chosen {
        for &value in &values[gene_index] {
            if value.is_finite() {
                minimum = minimum.min(value);
                maximum = maximum.max(value);
            }
        }
    }
    if !minimum.is_finite() || !maximum.is_finite() {
        minimum = 0.0;
        maximum = 1.0;
    }
    if (maximum - minimum).abs() < 1e-12 {
        let pad = if minimum == 0.0 {
            0.5
        } else {
            (minimum * 0.05).abs()
        };
        minimum -= pad;
        maximum += pad;
    } else {
        let pad = (maximum - minimum) * 0.05;
        minimum -= pad;
        maximum += pad;
    }
    let (y_ticks, y_step) = nice_ticks(minimum, maximum, 6);
    let y_tick_labels: Vec<String> = y_ticks
        .iter()
        .map(|value| format_tick(*value, y_step))
        .collect();

    let width_in = 7.0_f64.max(columns.len() as f64 * 0.45 + 3.0);
    let height_in = 4.5_f64.max(chosen.len() as f64 * 0.25 + 3.0);
    let base_width = width_in * DPI;
    let base_height = height_in * DPI;
    let title_size = 12.0 * PT_TO_PX;
    let axis_label_size = 10.0 * PT_TO_PX;
    let tick_label_size = 10.0 * PT_TO_PX;
    let x_label_size = 7.0 * PT_TO_PX;
    let legend_size = 6.0 * PT_TO_PX;
    let tick_length = 3.5 * PT_TO_PX;
    let padding = 0.06 * DPI;
    let gap = 0.04 * DPI;
    let legend_handle = 0.22 * DPI;
    let title_present = !title.is_empty();
    let show_legend = !chosen.is_empty() && chosen.len() <= 25;

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let y_label_metrics = measure_text(&scratch, "Expression", "Sans", axis_label_size);
    let max_y_tick_width = y_tick_labels
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", tick_label_size).width)
        .fold(0.0_f64, f64::max);
    let diagonal = std::f64::consts::FRAC_1_SQRT_2;
    let max_x_vertical = columns
        .iter()
        .map(|label| {
            let metrics = measure_text(&scratch, label, "Sans", x_label_size);
            metrics.width * diagonal + metrics.height * diagonal
        })
        .fold(0.0_f64, f64::max);
    let legend_max_width = if show_legend {
        chosen
            .iter()
            .map(|index| measure_text(&scratch, &row_names[*index], "Sans", legend_size).width)
            .fold(0.0_f64, f64::max)
    } else {
        0.0
    };
    drop(scratch);
    drop(scratch_surface);

    let top_margin = if title_present {
        title_size + 0.12 * DPI
    } else {
        0.08 * DPI
    };
    let left_margin = padding + y_label_metrics.height + gap + max_y_tick_width + gap + tick_length;
    let bottom_margin = tick_length + gap + max_x_vertical + padding;
    let right_margin = if show_legend {
        gap + legend_handle + gap + legend_max_width + padding
    } else {
        padding
    };
    let final_width = base_width
        .max(left_margin + right_margin + 1.5 * DPI)
        .round() as i32;
    let final_height = base_height
        .max(top_margin + bottom_margin + 1.5 * DPI)
        .round() as i32;
    let surface = ImageSurface::create(Format::ARgb32, final_width, final_height)
        .map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let plot_left = left_margin;
    let plot_right = final_width as f64 - right_margin;
    let plot_top = top_margin;
    let plot_bottom = final_height as f64 - bottom_margin;
    let (x_min, x_max) = if columns.len() > 1 {
        let span = (columns.len() - 1) as f64;
        let pad = span * 0.05;
        (-pad, span + pad)
    } else if columns.len() == 1 {
        (-0.5, 0.5)
    } else {
        (0.0, 1.0)
    };
    let map_x =
        |value: f64| plot_left + (value - x_min) / (x_max - x_min) * (plot_right - plot_left);
    let map_y = |value: f64| {
        plot_bottom - (value - minimum) / (maximum - minimum) * (plot_bottom - plot_top)
    };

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
            plot_left - tick_length - gap,
            y,
            "Sans",
            tick_label_size,
            TextAlign::Right,
            BLACK,
        );
    }

    for index in 0..columns.len() {
        let x = map_x(index as f64);
        context.move_to(x, plot_bottom);
        context.line_to(x, plot_bottom + tick_length);
        let _ = context.stroke();
        draw_rotated_top_right_text(
            &context,
            &columns[index],
            x,
            plot_bottom + tick_length + gap,
            -std::f64::consts::FRAC_PI_4,
            "Sans",
            x_label_size,
            BLACK,
        );
    }

    let marker_radius = 3.5 * 0.5 * PT_TO_PX;
    context.set_line_width(1.4 * PT_TO_PX);
    for (number, &gene_index) in chosen.iter().enumerate() {
        let color = TAB20[number % TAB20.len()];
        context.set_source_rgb(color.0, color.1, color.2);
        let mut previous: Option<(f64, f64)> = None;
        for (sample_index, value) in values[gene_index].iter().enumerate() {
            if !value.is_finite() {
                previous = None;
                continue;
            }
            let x = map_x(sample_index as f64);
            let y = map_y(*value);
            if let Some((previous_x, previous_y)) = previous {
                context.move_to(previous_x, previous_y);
                context.line_to(x, y);
                let _ = context.stroke();
            }
            previous = Some((x, y));
        }
        for (sample_index, value) in values[gene_index].iter().enumerate() {
            if !value.is_finite() {
                continue;
            }
            let x = map_x(sample_index as f64);
            let y = map_y(*value);
            context.new_path();
            context.arc(x, y, marker_radius, 0.0, std::f64::consts::TAU);
            let _ = context.fill();
        }
    }

    draw_centered_rotated_text(
        &context,
        "Expression",
        padding + y_label_metrics.height / 2.0,
        (plot_top + plot_bottom) / 2.0,
        -std::f64::consts::FRAC_PI_2,
        "Sans",
        axis_label_size,
        BLACK,
    );

    if show_legend {
        let legend_left = plot_right + gap;
        let legend_row_height = legend_size * 1.4;
        for (number, &gene_index) in chosen.iter().enumerate() {
            let color = TAB20[number % TAB20.len()];
            let center_y = plot_top + legend_row_height * (number as f64 + 0.5);
            context.set_source_rgb(color.0, color.1, color.2);
            context.set_line_width(1.4 * PT_TO_PX);
            context.move_to(legend_left, center_y);
            context.line_to(legend_left + legend_handle, center_y);
            let _ = context.stroke();
            context.new_path();
            context.arc(
                legend_left + legend_handle / 2.0,
                center_y,
                marker_radius,
                0.0,
                std::f64::consts::TAU,
            );
            let _ = context.fill();
            draw_centered_text(
                &context,
                &row_names[gene_index],
                legend_left + legend_handle + gap,
                center_y,
                "Sans",
                legend_size,
                TextAlign::Left,
                BLACK,
            );
        }
    }

    if title_present {
        draw_centered_text(
            &context,
            title,
            (plot_left + plot_right) / 2.0,
            0.06 * DPI + title_size / 2.0,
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

pub(crate) fn expression_plot(
    matrix_path: &Path,
    out_png: &Path,
    gene_ids: Option<&[String]>,
    max_genes: i64,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<ExprPlotStats, String> {
    if !matrix_path.is_file() {
        return Err(format!("Matrix not found: {}", matrix_path.display()));
    }
    let (columns, row_names, values) = read_matrix(matrix_path)?;
    let mut chosen: Vec<usize> = Vec::new();
    if let Some(gene_ids) = gene_ids.filter(|ids| !ids.is_empty()) {
        let index: HashMap<&str, usize> = row_names
            .iter()
            .enumerate()
            .map(|(position, name)| (name.as_str(), position))
            .collect();
        for name in gene_ids {
            if let Some(position) = index.get(name.as_str()) {
                chosen.push(*position);
            } else {
                log(&format!("{PREFIX} Gene not in matrix: {name}"));
            }
        }
        if chosen.is_empty() {
            return Err("None of the listed genes occur in the matrix.".to_string());
        }
    } else {
        chosen = (0..row_names.len()).collect();
    }
    if max_genes > 0 && chosen.len() as i64 > max_genes {
        log(&format!(
            "{PREFIX} Drawing the first {max_genes} gene(s) of {}.",
            chosen.len()
        ));
        chosen.truncate(max_genes as usize);
    }
    if chosen.is_empty() {
        return Err("No genes to draw.".to_string());
    }
    render_expression_png(&columns, &row_names, &values, &chosen, out_png, title)?;
    log(&format!(
        "{PREFIX} {} gene(s), {} sample(s)",
        chosen.len(),
        columns.len()
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(ExprPlotStats {
        out_path: out_png.to_string_lossy().into_owned(),
        genes: chosen.len(),
        samples: columns.len(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Expression Plot page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_button = widget::<gtk::Button>(builder, "input_btn")?;
    let ids_textview = widget::<gtk::TextView>(builder, "ids_textview")?;
    let max_spin = widget::<gtk::SpinButton>(builder, "max_spin")?;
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
        "Select Expression Matrix",
    );
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        true,
        "Save Expression Plot PNG",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let matrix_text = input_entry.text().trim().to_string();
        if matrix_text.is_empty() || !Path::new(&matrix_text).is_file() {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: select an expression matrix."),
            );
            return;
        }
        let matrix_path = PathBuf::from(&matrix_text);
        let output_path = resolve_output_path(&matrix_path, &output_entry.text());
        let gene_ids: Vec<String> = {
            let buffer = ids_textview.buffer();
            buffer
                .text(&buffer.start_iter(), &buffer.end_iter(), true)
                .lines()
                .map(|line| line.trim())
                .filter(|line| !line.is_empty())
                .map(str::to_string)
                .collect()
        };
        let max_genes = max_spin.value_as_int() as i64;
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
                let gene_ids = if gene_ids.is_empty() {
                    None
                } else {
                    Some(gene_ids.as_slice())
                };
                expression_plot(
                    &matrix_path,
                    &output_path,
                    gene_ids,
                    max_genes,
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
                            "# Expression Plot\nGenes: {}\nSamples: {}\nOutput: {}\n",
                            stats.genes, stats.samples, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# Expression Plot\n\nError:\n{error}\n"),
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
            "gntools-rs-expression-plot-{}-{}-{}",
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
            "# comment\n\ngene\tS1\tS2\tS3\nG1\t1\t2\t3\nG2\t3\t2\t1\nG3\t2\t2\t2\n",
        )
        .unwrap();
        path
    }

    #[test]
    fn read_matrix_matches_python_comments_and_errors() {
        let work = temp_dir("read");
        let path = sample_matrix(&work);
        let (columns, names, rows) = read_matrix(&path).unwrap();
        assert_eq!(columns, vec!["S1", "S2", "S3"]);
        assert_eq!(names, vec!["G1", "G2", "G3"]);
        assert_eq!(rows[0], vec![1.0, 2.0, 3.0]);

        fs::write(&path, "gene\tS1\tS2\nG1\t1\n").unwrap();
        let error = read_matrix(&path).unwrap_err();
        assert_eq!(error, "Row 2 has 1 value(s), expected 2.");
        fs::write(&path, "gene\tS1\nG1\tnot-a-number\n").unwrap();
        let error = read_matrix(&path).unwrap_err();
        assert_eq!(error, "Non-numeric value on row 2.");
        fs::write(&path, "# only comment\n\n").unwrap();
        let error = read_matrix(&path).unwrap_err();
        assert_eq!(error, "The matrix needs a header row and data rows.");
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn expression_plot_selects_logs_and_writes_png() {
        let work = temp_dir("plot");
        let matrix = sample_matrix(&work);
        let output = work.join("plot.png");
        let mut logs = Vec::new();
        let genes = vec![
            "G1".to_string(),
            "MISSING".to_string(),
            "G2".to_string(),
            "G3".to_string(),
        ];
        let stats = expression_plot(
            &matrix,
            &output,
            Some(&genes),
            2,
            "Test Plot",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.genes, 2);
        assert_eq!(stats.samples, 3);
        assert_eq!(stats.out_path, output.to_string_lossy());
        assert!(logs.contains(&format!("{PREFIX} Gene not in matrix: MISSING")));
        assert!(logs.contains(&format!("{PREFIX} Drawing the first 2 gene(s) of 3.")));
        assert!(logs.contains(&format!("{PREFIX} 2 gene(s), 3 sample(s)")));
        assert!(logs.contains(&format!("{PREFIX} Wrote {}", output.display())));
        assert_eq!(png_dimensions(&output), (1050, 675));

        let all = work.join("all.png");
        let stats = expression_plot(&matrix, &all, None, 0, "", &mut |_| {}).unwrap();
        assert_eq!(stats.genes, 3);
        assert!(all.is_file());

        let missing = expression_plot(
            &matrix,
            &work.join("missing.png"),
            Some(&["NOPE".to_string()]),
            50,
            "",
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(missing, "None of the listed genes occur in the matrix.");
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn output_paths_match_python_rules() {
        let work = temp_dir("output");
        let matrix = work.join("matrix.tsv");
        assert_eq!(
            resolve_output_path(&matrix, ""),
            work.join("ExpressionPlot.png")
        );
        assert_eq!(
            resolve_output_path(&matrix, &work.to_string_lossy()),
            work.join("ExpressionPlot.png")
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
}
