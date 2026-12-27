use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};
use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::table_cast::python_repr;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[UpSet]";
const BLUE: (f64, f64, f64) = (
    0x1c as f64 / 255.0,
    0x71 as f64 / 255.0,
    0xd8 as f64 / 255.0,
);
const GRID: (f64, f64, f64) = (
    0xde as f64 / 255.0,
    0xdd as f64 / 255.0,
    0xda as f64 / 255.0,
);
const EMPTY_DOT: (f64, f64, f64) = (
    0xc0 as f64 / 255.0,
    0xbf as f64 / 255.0,
    0xbc as f64 / 255.0,
);
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);

#[derive(Debug, Clone)]
pub(crate) struct UpSetStats {
    pub out_path: String,
    pub sets: usize,
    pub combinations: usize,
    pub shown: usize,
    pub ids: usize,
}

struct TextMetrics {
    width: f64,
    height: f64,
    y_bearing: f64,
}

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

fn draw_text(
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
        TextAlign::Center => x - advance / 2.0,
        TextAlign::Right => x - advance,
    };
    context.move_to(start, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

fn draw_centered_text(
    context: &Context,
    value: &str,
    x: f64,
    center_y: f64,
    family: &str,
    size: f64,
    align: TextAlign,
    color: (f64, f64, f64),
) {
    let metrics = measure_text(context, value, family, size);
    let baseline = center_y - metrics.y_bearing - metrics.height / 2.0;
    draw_text(context, value, x, baseline, family, size, align, color);
}

fn draw_rotated_centered_text(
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

fn fill_circle(context: &Context, x: f64, y: f64, radius: f64, color: (f64, f64, f64)) {
    let _ = context.save();
    context.arc(x, y, radius, 0.0, 2.0 * std::f64::consts::PI);
    context.set_source_rgb(color.0, color.1, color.2);
    let _ = context.fill();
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

pub(crate) fn read_sets(
    path: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<Vec<(String, BTreeSet<String>)>, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let raw = String::from_utf8_lossy(&bytes);
    let normalized = raw.replace("\r\n", "\n").replace('\r', "\n");
    let mut sets: Vec<(String, BTreeSet<String>)> = Vec::new();
    let mut indices: HashMap<String, usize> = HashMap::new();
    let mut current: Option<usize> = None;
    for line in normalized.split('\n') {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        if line.starts_with('#') || line.starts_with('>') {
            let name = line
                .trim_start_matches(|character| character == '#' || character == '>')
                .trim();
            if name.is_empty() {
                continue;
            }
            if let Some(index) = indices.get(name).copied() {
                log(&format!(
                    "{PREFIX} Duplicate set name {} merged.",
                    python_repr(name)
                ));
                current = Some(index);
            } else {
                let index = sets.len();
                sets.push((name.to_string(), BTreeSet::new()));
                indices.insert(name.to_string(), index);
                current = Some(index);
            }
            continue;
        }
        match current {
            Some(index) => {
                sets[index].1.insert(line.to_string());
            }
            None => {
                return Err(
                    "The first line must start with '#' followed by a set name.".to_string()
                );
            }
        }
    }
    if sets.is_empty() {
        return Err("No set sections found (expected '#SetName' lines).".to_string());
    }
    Ok(sets)
}

fn render_upset_png(
    named_sets: &[(String, BTreeSet<String>)],
    selected: &[(Vec<usize>, usize)],
    out_png: &Path,
) -> Result<(), String> {
    let width_in = 7.0_f64.max(selected.len() as f64 * 0.42);
    let width = (width_in * DPI).round().max(1.0) as i32;
    let height = (6.0 * DPI).round().max(1.0) as i32;
    let title_size = 12.0 * PT_TO_PX;
    let axis_label_size = 10.0 * PT_TO_PX;
    let bar_tick_size = 10.0 * PT_TO_PX;
    let matrix_label_size = 8.0 * PT_TO_PX;
    let count_size = 7.0 * PT_TO_PX;
    let figure_pad = 3.0 / 72.0 * DPI;
    let tick_length = 3.5 * PT_TO_PX;
    let tick_pad = 3.5 * PT_TO_PX;
    let label_pad = 4.0 * PT_TO_PX;
    let title_pad = 6.0 * PT_TO_PX;

    let names_len = named_sets.len();
    let positions: Vec<f64> = (0..selected.len()).map(|index| index as f64).collect();
    let counts: Vec<usize> = selected.iter().map(|(_key, count)| *count).collect();
    let max_count = counts.iter().copied().max().unwrap_or(1).max(1) as f64;
    let ylim_max = max_count * 1.05;
    let (y_ticks, y_step) = nice_ticks(0.0, ylim_max, 9);
    let y_labels: Vec<String> = y_ticks
        .iter()
        .map(|value| format_tick(*value, y_step))
        .collect();
    let matrix_labels: Vec<String> = named_sets
        .iter()
        .map(|(name, members)| format!("{name} ({})", members.len()))
        .collect();
    let count_labels: Vec<String> = counts.iter().map(usize::to_string).collect();
    let title = "UpSet Plot";
    let ylabel = "Intersection size";

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_metrics = measure_text(&scratch, title, "Sans", title_size);
    let ylabel_metrics = measure_text(&scratch, ylabel, "Sans", axis_label_size);
    let max_bar_tick_width = y_labels
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", bar_tick_size).width)
        .fold(0.0_f64, f64::max);
    let max_matrix_label_width = matrix_labels
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", matrix_label_size).width)
        .fold(0.0_f64, f64::max);
    let count_metrics: Vec<TextMetrics> = count_labels
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", count_size))
        .collect();
    drop(scratch);
    drop(scratch_surface);

    let left_margin = (figure_pad
        + ylabel_metrics.height
        + label_pad
        + max_bar_tick_width
        + tick_pad
        + tick_length)
        .max(figure_pad + max_matrix_label_width + tick_pad + tick_length);
    let top_margin = figure_pad + title_pad + (-title_metrics.y_bearing);
    let bottom_margin = figure_pad;
    let right_margin = figure_pad;
    let available_height = (height as f64 - top_margin - bottom_margin).max(1.0);
    let gap = available_height * (23.617 / 570.337);
    let panels_height = (available_height - gap).max(1.0);
    let bars_height = panels_height * (2.4 / 3.4);
    let matrix_height = panels_height * (1.0 / 3.4);
    let bars_top = top_margin;
    let bars_bottom = bars_top + bars_height;
    let matrix_top = bars_bottom + gap;
    let matrix_bottom = matrix_top + matrix_height;
    let axes_left = left_margin;
    let axes_right = (width as f64 - right_margin).max(axes_left + 1.0);
    let axes_width = axes_right - axes_left;
    let xlim_min = -0.7;
    let xlim_max = selected.len() as f64 - 0.3;
    let x_scale = axes_width / (xlim_max - xlim_min);
    let map_x = |value: f64| axes_left + (value - xlim_min) * x_scale;
    let map_bar_y = |value: f64| bars_bottom - value / ylim_max * bars_height;
    let map_row_y =
        |row: usize| matrix_top + (row as f64 + 0.7) / (names_len as f64 + 0.4) * matrix_height;

    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let bar_width = 0.62 * x_scale;
    for (position, count) in positions.iter().zip(counts.iter()) {
        let center = map_x(*position);
        let top = map_bar_y(*count as f64);
        fill_rectangle(
            &context,
            center - bar_width / 2.0,
            top,
            center + bar_width / 2.0,
            bars_bottom,
            BLUE,
        );
    }
    for ((position, count), metrics) in positions
        .iter()
        .zip(counts.iter())
        .zip(count_metrics.iter())
    {
        let baseline = map_bar_y(*count as f64) - metrics.y_bearing - metrics.height;
        draw_text(
            &context,
            &count.to_string(),
            map_x(*position),
            baseline,
            "Sans",
            count_size,
            TextAlign::Center,
            BLACK,
        );
    }

    context.set_source_rgb(BLACK.0, BLACK.1, BLACK.2);
    context.set_line_width(0.8 * PT_TO_PX);
    context.move_to(axes_left, bars_top);
    context.line_to(axes_left, bars_bottom);
    context.line_to(axes_right, bars_bottom);
    let _ = context.stroke();
    for (index, tick) in y_ticks.iter().enumerate() {
        let y = map_bar_y(*tick);
        context.move_to(axes_left - tick_length, y);
        context.line_to(axes_left, y);
        let _ = context.stroke();
        draw_centered_text(
            &context,
            &y_labels[index],
            axes_left - tick_length - tick_pad,
            y,
            "Sans",
            bar_tick_size,
            TextAlign::Right,
            BLACK,
        );
    }
    draw_rotated_centered_text(
        &context,
        ylabel,
        figure_pad + ylabel_metrics.height / 2.0,
        (bars_top + bars_bottom) / 2.0,
        -std::f64::consts::FRAC_PI_2,
        "Sans",
        axis_label_size,
        BLACK,
    );
    draw_text(
        &context,
        title,
        (axes_left + axes_right) / 2.0,
        bars_top - title_pad,
        "Sans",
        title_size,
        TextAlign::Center,
        BLACK,
    );

    context.set_line_width(0.6 * PT_TO_PX);
    for row in 0..names_len {
        let y = map_row_y(row);
        context.set_source_rgb(GRID.0, GRID.1, GRID.2);
        context.move_to(axes_left, y);
        context.line_to(axes_right, y);
        let _ = context.stroke();
    }
    context.set_source_rgb(BLUE.0, BLUE.1, BLUE.2);
    context.set_line_width(1.4 * PT_TO_PX);
    for (position, (mask, _count)) in selected.iter().enumerate() {
        let x = map_x(positions[position]);
        for pair in mask.windows(2) {
            context.move_to(x, map_row_y(pair[0]));
            context.line_to(x, map_row_y(pair[1]));
            let _ = context.stroke();
        }
    }
    let filled_radius = 34.0_f64.sqrt() / 2.0 * PT_TO_PX;
    let empty_radius = 14.0_f64.sqrt() / 2.0 * PT_TO_PX;
    for (position, (mask, _count)) in selected.iter().enumerate() {
        let x = map_x(positions[position]);
        for row in 0..names_len {
            let filled = mask.binary_search(&row).is_ok();
            fill_circle(
                &context,
                x,
                map_row_y(row),
                if filled { filled_radius } else { empty_radius },
                if filled { BLUE } else { EMPTY_DOT },
            );
        }
    }

    context.set_source_rgb(BLACK.0, BLACK.1, BLACK.2);
    context.set_line_width(0.8 * PT_TO_PX);
    context.move_to(axes_left, matrix_top);
    context.line_to(axes_left, matrix_bottom);
    let _ = context.stroke();
    for row in 0..names_len {
        let y = map_row_y(row);
        context.move_to(axes_left - tick_length, y);
        context.line_to(axes_left, y);
        let _ = context.stroke();
        draw_centered_text(
            &context,
            &matrix_labels[row],
            axes_left - tick_length - tick_pad,
            y,
            "Sans",
            matrix_label_size,
            TextAlign::Right,
            BLACK,
        );
    }

    drop(context);
    surface.flush();
    let mut file = File::create(out_png).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())?;
    Ok(())
}

pub(crate) fn upset_plot(
    input_path: &Path,
    out_png: &Path,
    min_sets: i64,
    max_intersections: i64,
    log: &mut dyn FnMut(&str),
) -> Result<UpSetStats, String> {
    if !input_path.is_file() {
        return Err(format!("Input file not found: {}", input_path.display()));
    }
    if min_sets < 1 {
        return Err("Min overlap set size must be at least 1.".to_string());
    }
    if max_intersections < 1 {
        return Err("Max intersections must be at least 1.".to_string());
    }
    let named_sets = read_sets(input_path, log)?;
    if named_sets.len() < 2 {
        return Err("An UpSet plot needs at least two sets.".to_string());
    }
    let mut membership: BTreeMap<String, BTreeSet<usize>> = BTreeMap::new();
    for (index, (_name, members)) in named_sets.iter().enumerate() {
        for identifier in members {
            membership
                .entry(identifier.clone())
                .or_default()
                .insert(index);
        }
    }
    let mut combinations: BTreeMap<Vec<usize>, usize> = BTreeMap::new();
    for mask in membership.values() {
        let key: Vec<usize> = mask.iter().copied().collect();
        *combinations.entry(key).or_insert(0) += 1;
    }
    let mut filtered: Vec<(Vec<usize>, usize)> = combinations
        .iter()
        .filter(|(key, _count)| key.len() >= min_sets as usize)
        .map(|(key, count)| (key.clone(), *count))
        .collect();
    if filtered.is_empty() {
        return Err("No intersection matches the minimum set size.".to_string());
    }
    filtered.sort_by(|left, right| right.1.cmp(&left.1).then_with(|| left.0.cmp(&right.0)));
    let mut selected = filtered;
    selected.truncate(max_intersections as usize);
    if selected.is_empty() {
        return Err("No intersection to plot.".to_string());
    }
    render_upset_png(&named_sets, &selected, out_png)?;
    let stats = UpSetStats {
        out_path: out_png.to_string_lossy().into_owned(),
        sets: named_sets.len(),
        combinations: combinations.len(),
        shown: selected.len(),
        ids: membership.len(),
    };
    log(&format!(
        "{PREFIX} {} sets, {} combinations, {} shown",
        stats.sets, stats.combinations, stats.shown
    ));
    log(&format!("{PREFIX} Wrote {}", stats.out_path));
    Ok(stats)
}

fn resolve_output_path(input: &Path, output: &str) -> PathBuf {
    let output = output.trim();
    let mut path = if output.is_empty() || Path::new(output).is_dir() {
        let directory = if output.is_empty() {
            input
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .unwrap_or_else(|| Path::new("."))
        } else {
            Path::new(output)
        };
        directory.join("UpSetPlot.png")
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
        .ok_or_else(|| format!("UpSet Plot page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_button = widget::<gtk::Button>(builder, "input_btn")?;
    let min_spin = widget::<gtk::SpinButton>(builder, "min_spin")?;
    let max_spin = widget::<gtk::SpinButton>(builder, "max_spin")?;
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
        "Select Set File",
    );
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        true,
        "Save UpSet Plot PNG",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let path_text = input_entry.text().trim().to_string();
        if path_text.is_empty() || !Path::new(&path_text).is_file() {
            append_log(&log_view, &format!("{PREFIX} Error: select a set file."));
            return;
        }
        let input_path = PathBuf::from(&path_text);
        let output_path = resolve_output_path(&input_path, &output_entry.text());
        let min_sets = min_spin.value().trunc() as i64;
        let max_intersections = max_spin.value().trunc() as i64;
        append_log(&log_view, &format!("{PREFIX} Plotting {path_text} ..."));

        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                upset_plot(
                    &input_path,
                    &output_path,
                    min_sets,
                    max_intersections,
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
                            "# UpSet Plot\nSets: {}\nIDs: {}\nCombinations: {}\nShown: {}\nOutput: {}\n",
                            stats.sets, stats.ids, stats.combinations, stats.shown, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# UpSet Plot\n\nError:\n{error}\n"),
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
            "gntools-rs-upset-{}-{}-{}",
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
        let path = work.join("sets.txt");
        fs::write(
            &path,
            "#SetA\na\nb\nc\nx\n#SetB\nb\nc\nd\nx\n#SetC\nc\ne\nx\n#SetD\nc\na\nx\n",
        )
        .unwrap();
        path
    }

    #[test]
    fn read_sets_matches_python_sections_and_duplicates() {
        let work = temp_dir("parse");
        let path = work.join("sets.txt");
        fs::write(&path, "#SetA\na\nb\na\n>SetB\nb\nc\n#SetA\nc\n").unwrap();
        let mut logs = Vec::new();
        let sets = read_sets(&path, &mut |message| logs.push(message.to_string())).unwrap();
        assert_eq!(sets.len(), 2);
        assert_eq!(sets[0].0, "SetA");
        assert_eq!(
            sets[0].1.iter().cloned().collect::<Vec<_>>(),
            vec!["a", "b", "c"]
        );
        assert_eq!(sets[1].0, "SetB");
        assert_eq!(
            sets[1].1.iter().cloned().collect::<Vec<_>>(),
            vec!["b", "c"]
        );
        assert_eq!(
            logs,
            vec!["[UpSet] Duplicate set name 'SetA' merged.".to_string()]
        );

        fs::write(&path, "id\n#SetA\n").unwrap();
        assert_eq!(
            read_sets(&path, &mut |_| {}).unwrap_err(),
            "The first line must start with '#' followed by a set name."
        );
        fs::write(&path, "\n").unwrap();
        assert_eq!(
            read_sets(&path, &mut |_| {}).unwrap_err(),
            "No set sections found (expected '#SetName' lines)."
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn validation_matches_python() {
        let work = temp_dir("validate");
        let input = fixture(&work);
        let output = work.join("out.png");
        assert!(
            upset_plot(&work.join("missing.txt"), &output, 1, 20, &mut |_| {},)
                .unwrap_err()
                .starts_with("Input file not found: ")
        );
        assert_eq!(
            upset_plot(&input, &output, 0, 20, &mut |_| {}).unwrap_err(),
            "Min overlap set size must be at least 1."
        );
        assert_eq!(
            upset_plot(&input, &output, 1, 0, &mut |_| {}).unwrap_err(),
            "Max intersections must be at least 1."
        );
        let one_set = work.join("one.txt");
        fs::write(&one_set, "#Only\na\n").unwrap();
        assert_eq!(
            upset_plot(&one_set, &output, 1, 20, &mut |_| {}).unwrap_err(),
            "An UpSet plot needs at least two sets."
        );
        assert_eq!(
            upset_plot(&input, &output, 5, 20, &mut |_| {}).unwrap_err(),
            "No intersection matches the minimum set size."
        );
        assert_eq!(resolve_output_path(&input, ""), work.join("UpSetPlot.png"));
        assert_eq!(
            resolve_output_path(&input, &work.to_string_lossy()),
            work.join("UpSetPlot.png")
        );
        assert_eq!(
            resolve_output_path(&input, &work.join("custom").to_string_lossy()),
            work.join("custom.png")
        );
        assert_eq!(
            resolve_output_path(&input, &work.join("custom.PNG").to_string_lossy()),
            work.join("custom.PNG")
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn plot_reports_selection_and_writes_full_figure() {
        let work = temp_dir("plot");
        let input = fixture(&work);
        let output = work.join("out.png");
        let mut logs = Vec::new();
        let stats = upset_plot(&input, &output, 1, 20, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.sets, 4);
        assert_eq!(stats.ids, 6);
        assert_eq!(stats.combinations, 5);
        assert_eq!(stats.shown, 5);
        assert_eq!(stats.out_path, output.to_string_lossy());
        assert_eq!(
            logs,
            vec![
                "[UpSet] 4 sets, 5 combinations, 5 shown".to_string(),
                format!("[UpSet] Wrote {}", output.display()),
            ]
        );
        assert_eq!(png_dimensions(&output), (1050, 900));

        let limited = work.join("limited.png");
        let stats = upset_plot(&input, &limited, 2, 2, &mut |_| {}).unwrap();
        assert_eq!(stats.sets, 4);
        assert_eq!(stats.ids, 6);
        assert_eq!(stats.combinations, 5);
        assert_eq!(stats.shown, 2);
        assert_eq!(png_dimensions(&limited), (1050, 900));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn many_intersections_widen_the_figure() {
        let work = temp_dir("wide");
        let input = work.join("sets.txt");
        let mut text = String::new();
        for index in 0..20 {
            text.push_str(&format!("#S{index}\nid_{index}\n"));
        }
        fs::write(&input, text).unwrap();
        let output = work.join("wide.png");
        let stats = upset_plot(&input, &output, 1, 20, &mut |_| {}).unwrap();
        assert_eq!(stats.sets, 20);
        assert_eq!(stats.combinations, 20);
        assert_eq!(stats.shown, 20);
        assert_eq!(png_dimensions(&output), (1260, 900));
        let _ = fs::remove_dir_all(work);
    }
}
