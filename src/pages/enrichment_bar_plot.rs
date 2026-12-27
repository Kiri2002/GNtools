use std::collections::HashMap;
use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::table_cast::py_splitlines;

const PREFIX: &str = "[EnrichBar]";
const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const AXIS: (f64, f64, f64) = (0.0, 0.0, 0.0);
const GRAPH_MODES: [&str; 3] = ["Normal", "TextOnLeft", "BarOnLeft"];
const TAB10: [(f64, f64, f64); 10] = [
    (
        0x1f as f64 / 255.0,
        0x77 as f64 / 255.0,
        0xb4 as f64 / 255.0,
    ),
    (
        0xff as f64 / 255.0,
        0x7f as f64 / 255.0,
        0x0e as f64 / 255.0,
    ),
    (
        0x2c as f64 / 255.0,
        0xa0 as f64 / 255.0,
        0x2c as f64 / 255.0,
    ),
    (
        0xd6 as f64 / 255.0,
        0x27 as f64 / 255.0,
        0x28 as f64 / 255.0,
    ),
    (
        0x94 as f64 / 255.0,
        0x67 as f64 / 255.0,
        0xbd as f64 / 255.0,
    ),
    (
        0x8c as f64 / 255.0,
        0x56 as f64 / 255.0,
        0x4b as f64 / 255.0,
    ),
    (
        0xe3 as f64 / 255.0,
        0x77 as f64 / 255.0,
        0xc2 as f64 / 255.0,
    ),
    (
        0x7f as f64 / 255.0,
        0x7f as f64 / 255.0,
        0x7f as f64 / 255.0,
    ),
    (
        0xbc as f64 / 255.0,
        0xbd as f64 / 255.0,
        0x22 as f64 / 255.0,
    ),
    (
        0x17 as f64 / 255.0,
        0xbe as f64 / 255.0,
        0xcf as f64 / 255.0,
    ),
];
const MAX_LEGEND_CLASSES: usize = 10;

#[derive(Clone, Debug)]
pub(crate) struct EnrichmentBarStats {
    pub(crate) out_path: String,
    pub(crate) terms: usize,
    pub(crate) max_terms: i64,
    pub(crate) graph_mode: String,
    pub(crate) classes: usize,
}

struct BarItem {
    term: String,
    p: f64,
    class: String,
    score: f64,
}

fn read_table(path: &Path) -> Result<(Vec<String>, Vec<Vec<String>>), String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let lines: Vec<&str> = py_splitlines(&text)
        .into_iter()
        .filter(|line| !line.trim().is_empty())
        .collect();
    if lines.is_empty() {
        return Err("The enrichment table is empty.".to_string());
    }
    let header = lines[0].split('\t').map(str::to_string).collect();
    let rows = lines[1..]
        .iter()
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect();
    Ok((header, rows))
}

pub(crate) fn enrichment_bar_plot(
    table_path: &Path,
    out_png: &Path,
    term_col: &str,
    class_col: &str,
    pvalue_col: &str,
    xlab: &str,
    ylab: &str,
    max_terms: i64,
    _value_format: &str,
    graph_mode: &str,
    width: u32,
    height: Option<u32>,
    log: &mut dyn FnMut(&str),
) -> Result<EnrichmentBarStats, String> {
    if !table_path.is_file() {
        return Err(format!(
            "Enrichment table not found: {}",
            table_path.display()
        ));
    }
    if !GRAPH_MODES.contains(&graph_mode) {
        return Err(format!(
            "Unknown graph mode '{graph_mode}'; expected one of Normal, TextOnLeft, BarOnLeft."
        ));
    }
    if max_terms < 0 {
        return Err("Max terms must not be negative.".to_string());
    }
    let (header, rows) = read_table(table_path)?;
    for column in [term_col, pvalue_col] {
        if !header.iter().any(|name| name == column) {
            return Err(format!("Column not found in the table: {column}"));
        }
    }
    let term_index = header.iter().position(|name| name == term_col).unwrap_or(0);
    let pvalue_index = header
        .iter()
        .position(|name| name == pvalue_col)
        .unwrap_or(0);
    let class_index = header.iter().position(|name| name == class_col);
    let mut parsed: Vec<BarItem> = Vec::new();
    for row in rows {
        if row.len() <= term_index.max(pvalue_index) {
            continue;
        }
        let Ok(p_value) = row[pvalue_index].parse::<f64>() else {
            continue;
        };
        parsed.push(BarItem {
            term: row[term_index].clone(),
            p: p_value,
            class: class_index
                .and_then(|index| row.get(index).cloned())
                .unwrap_or_default(),
            score: 0.0,
        });
    }
    if parsed.is_empty() {
        return Err("No numeric p-values were found in the table.".to_string());
    }
    parsed.sort_by(|left, right| {
        left.p
            .partial_cmp(&right.p)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    if max_terms > 0 && parsed.len() >= max_terms as usize {
        let cutoff = parsed[max_terms as usize - 1].p;
        parsed.retain(|item| item.p <= cutoff);
        parsed.truncate(max_terms as usize);
    }
    let min_positive = parsed
        .iter()
        .filter(|item| item.p > 0.0)
        .map(|item| item.p)
        .fold(None, |current: Option<f64>, value| {
            Some(current.map_or(value, |existing| existing.min(value)))
        });
    for item in &mut parsed {
        if item.p > 0.0 {
            item.score = -item.p.log10();
        } else if let Some(min_positive) = min_positive {
            item.score = -(min_positive / 10.0).log10();
        } else {
            item.score = 0.0;
        }
    }

    let mut classes: Vec<String> = Vec::new();
    for item in &parsed {
        if !classes.contains(&item.class) {
            classes.push(item.class.clone());
        }
    }
    let class_colors: HashMap<String, (f64, f64, f64)> = classes
        .iter()
        .enumerate()
        .map(|(index, name)| (name.clone(), TAB10[index % TAB10.len()]))
        .collect();
    let count = parsed.len();
    let final_width = (width as f64).max(5.0 * DPI).round() as i32;
    let final_height = match height {
        Some(height) => height.max(1) as i32,
        None => (16.0 * count as f64).max(3.0 * DPI).round() as i32,
    };
    render_bar_chart(
        &parsed,
        &classes,
        &class_colors,
        xlab,
        ylab,
        graph_mode,
        out_png,
        final_width,
        final_height,
    )?;
    log(&format!(
        "{PREFIX} Plotted {count} term(s) -> {}",
        out_png.display()
    ));
    Ok(EnrichmentBarStats {
        out_path: out_png.to_string_lossy().into_owned(),
        terms: count,
        max_terms,
        graph_mode: graph_mode.to_string(),
        classes: classes.len(),
    })
}

#[derive(Clone, Copy)]
enum TextAlign {
    Left,
    Center,
    Right,
}

fn text_metrics(context: &Context, value: &str, size: f64) -> (f64, f64) {
    let _ = context.save();
    context.select_font_face("Sans", FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    let metrics = context
        .text_extents(value)
        .map(|extents| (extents.x_advance(), extents.y_bearing()))
        .unwrap_or((0.0, -size));
    let _ = context.restore();
    metrics
}

fn text_advance(context: &Context, value: &str, size: f64) -> f64 {
    text_metrics(context, value, size).0
}

fn fit_label(context: &Context, label: &str, max_width: f64, size: f64) -> String {
    if text_advance(context, label, size) <= max_width {
        return label.to_string();
    }
    let characters: Vec<char> = label.chars().collect();
    let suffix = "...";
    let mut low = 0usize;
    let mut high = characters.len();
    while low < high {
        let middle = (low + high + 1) / 2;
        let candidate: String = characters[..middle].iter().collect::<String>() + suffix;
        if text_advance(context, &candidate, size) <= max_width {
            low = middle;
        } else {
            high = middle - 1;
        }
    }
    characters[..low].iter().collect::<String>() + suffix
}

fn draw_text(
    context: &Context,
    value: &str,
    x: f64,
    baseline: f64,
    size: f64,
    align: TextAlign,
    color: (f64, f64, f64),
) {
    let _ = context.save();
    context.select_font_face("Sans", FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let advance = text_advance(context, value, size);
    let start = match align {
        TextAlign::Left => x,
        TextAlign::Center => x - advance / 2.0,
        TextAlign::Right => x - advance,
    };
    context.move_to(start, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

fn draw_vertical_text(
    context: &Context,
    value: &str,
    x: f64,
    center_y: f64,
    size: f64,
    y_bearing: f64,
) {
    let advance = text_advance(context, value, size);
    let _ = context.save();
    context.translate(x, center_y);
    context.rotate(-std::f64::consts::FRAC_PI_2);
    context.select_font_face("Sans", FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(BLACK.0, BLACK.1, BLACK.2);
    let baseline = -(y_bearing / 2.0);
    context.move_to(-advance / 2.0, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

fn nice_step(range: f64, target: usize) -> f64 {
    let rough = range / target.max(1) as f64;
    if rough <= 0.0 {
        return 1.0;
    }
    let magnitude = 10f64.powf(rough.log10().floor());
    let normalized = rough / magnitude;
    let factor = if normalized <= 1.0 {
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
    factor * magnitude
}

fn format_tick(value: f64, step: f64) -> String {
    if step >= 1.0 {
        format!("{value:.0}")
    } else if step >= 0.1 {
        format!("{value:.1}")
    } else if step >= 0.01 {
        format!("{value:.2}")
    } else {
        format!("{value:.3}")
    }
}

#[allow(clippy::too_many_arguments)]
fn render_bar_chart(
    items: &[BarItem],
    classes: &[String],
    class_colors: &HashMap<String, (f64, f64, f64)>,
    xlab: &str,
    ylab: &str,
    graph_mode: &str,
    out_png: &Path,
    width: i32,
    height: i32,
) -> Result<(), String> {
    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let title_size = 12.0 * PT_TO_PX;
    let axis_title_size = 10.0 * PT_TO_PX;
    let tick_size = 10.0 * PT_TO_PX;
    let label_size = 6.0 * PT_TO_PX;
    let legend_size = 6.0 * PT_TO_PX;
    let plot_top = 48.0;
    let plot_bottom = height as f64 - 78.0;
    let max_label = items
        .iter()
        .map(|item| text_advance(&context, &item.term, label_size))
        .fold(0.0, f64::max);
    let left_cap = (width as f64 * 0.58).max(90.0);
    let plot_left = (max_label + 22.0).clamp(90.0, left_cap);
    let plot_right = width as f64 - 24.0;
    let label_width = (plot_left - 18.0).max(20.0);
    let labels: Vec<String> = items
        .iter()
        .map(|item| fit_label(&context, &item.term, label_width, label_size))
        .collect();
    let max_score = items.iter().map(|item| item.score).fold(0.0f64, f64::max);
    let x_max = if max_score > 0.0 {
        max_score * 1.1
    } else {
        1.0
    };
    let map_x = |score: f64| {
        let fraction = (score / x_max).clamp(0.0, 1.0);
        if graph_mode == "BarOnLeft" {
            plot_right - fraction * (plot_right - plot_left)
        } else {
            plot_left + fraction * (plot_right - plot_left)
        }
    };
    let zero_x = map_x(0.0);

    let x_step = nice_step(x_max, 5);
    let x_tick_max = (x_max / x_step).ceil().max(1.0);
    let mut tick = 0.0;
    while tick <= x_tick_max + 0.25 {
        let value = tick * x_step;
        if value > x_max + x_step * 0.25 {
            break;
        }
        let x = map_x(value);
        context.set_source_rgb(0.85, 0.85, 0.85);
        context.set_line_width(0.8 * PT_TO_PX);
        context.move_to(x, plot_top);
        context.line_to(x, plot_bottom);
        let _ = context.stroke();
        tick += 1.0;
    }

    context.set_source_rgb(AXIS.0, AXIS.1, AXIS.2);
    context.set_line_width(0.8 * PT_TO_PX);
    context.move_to(plot_left, plot_top);
    context.line_to(plot_left, plot_bottom);
    context.line_to(plot_right, plot_bottom);
    let _ = context.stroke();

    let band = if items.is_empty() {
        0.0
    } else {
        (plot_bottom - plot_top) / items.len() as f64
    };
    for (index, item) in items.iter().enumerate() {
        let center = plot_top + band * (index as f64 + 0.5);
        let bar_height = band * 0.7;
        let color = class_colors.get(&item.class).copied().unwrap_or(TAB10[0]);
        context.set_source_rgb(color.0, color.1, color.2);
        let left = zero_x.min(map_x(item.score));
        let right = zero_x.max(map_x(item.score));
        context.rectangle(left, center - bar_height / 2.0, right - left, bar_height);
        let _ = context.fill();
        context.set_source_rgb(AXIS.0, AXIS.1, AXIS.2);
        context.set_line_width(0.8 * PT_TO_PX);
        context.move_to(plot_left - 3.5 * PT_TO_PX, center);
        context.line_to(plot_left, center);
        let _ = context.stroke();
        draw_text(
            &context,
            &labels[index],
            plot_left - 7.0,
            center + label_size * 0.35,
            label_size,
            TextAlign::Right,
            BLACK,
        );
    }

    let mut tick = 0.0;
    while tick <= x_tick_max + 0.25 {
        let value = tick * x_step;
        if value > x_max + x_step * 0.25 {
            break;
        }
        let x = map_x(value);
        context.set_source_rgb(AXIS.0, AXIS.1, AXIS.2);
        context.set_line_width(0.8 * PT_TO_PX);
        context.move_to(x, plot_bottom);
        context.line_to(x, plot_bottom + 3.5 * PT_TO_PX);
        let _ = context.stroke();
        draw_text(
            &context,
            &format_tick(value, x_step),
            x,
            plot_bottom + tick_size * 1.1,
            tick_size,
            TextAlign::Center,
            BLACK,
        );
        tick += 1.0;
    }
    draw_text(
        &context,
        &format!("Enrichment bar plot"),
        width as f64 / 2.0,
        28.0,
        title_size,
        TextAlign::Center,
        BLACK,
    );
    draw_text(
        &context,
        xlab,
        (plot_left + plot_right) / 2.0,
        plot_bottom + tick_size * 1.1 + axis_title_size * 1.4,
        axis_title_size,
        TextAlign::Center,
        BLACK,
    );
    let (_, y_bearing) = text_metrics(&context, ylab, axis_title_size);
    draw_vertical_text(
        &context,
        ylab,
        18.0,
        (plot_top + plot_bottom) / 2.0,
        axis_title_size,
        y_bearing,
    );

    let has_legend = classes.len() > 1 || classes.first().is_some_and(|class| !class.is_empty());
    if has_legend && !classes.is_empty() {
        let shown = classes.len().min(MAX_LEGEND_CLASSES);
        let legend_line = legend_size * 1.3;
        let class_width = classes
            .iter()
            .take(shown)
            .map(|class| text_advance(&context, class, legend_size))
            .fold(text_advance(&context, "Class", legend_size), f64::max);
        let legend_width = class_width + 30.0;
        let legend_height = legend_line * (shown as f64 + 1.8);
        let legend_x = (plot_right - legend_width - 10.0).max(plot_left + 6.0);
        let legend_y = (plot_bottom - legend_height - 8.0).max(plot_top + 4.0);
        context.set_source_rgb(1.0, 1.0, 1.0);
        context.rectangle(legend_x, legend_y, legend_width, legend_height);
        let _ = context.fill_preserve();
        context.set_source_rgb(0.8, 0.8, 0.8);
        context.set_line_width(0.8 * PT_TO_PX);
        let _ = context.stroke();
        draw_text(
            &context,
            "Class",
            legend_x + 8.0,
            legend_y + legend_line,
            legend_size,
            TextAlign::Left,
            BLACK,
        );
        for (index, class) in classes.iter().take(shown).enumerate() {
            let row_y = legend_y + legend_line * (index as f64 + 2.25);
            let color = class_colors.get(class).copied().unwrap_or(TAB10[0]);
            context.set_source_rgb(color.0, color.1, color.2);
            context.rectangle(
                legend_x + 3.0,
                row_y - legend_size * 0.7,
                9.0,
                legend_size * 0.8,
            );
            let _ = context.fill();
            draw_text(
                &context,
                class,
                legend_x + 16.0,
                row_y,
                legend_size,
                TextAlign::Left,
                BLACK,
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

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Enrichment Bar Plot page is missing widget #{name}"))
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

#[allow(deprecated)]
pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let term_entry = widget::<gtk::Entry>(builder, "term_entry")?;
    let class_entry = widget::<gtk::Entry>(builder, "class_entry")?;
    let pvalue_entry = widget::<gtk::Entry>(builder, "pvalue_entry")?;
    let xlab_entry = widget::<gtk::Entry>(builder, "xlab_entry")?;
    let ylab_entry = widget::<gtk::Entry>(builder, "ylab_entry")?;
    let max_terms_spin = widget::<gtk::SpinButton>(builder, "max_terms_spin")?;
    let value_format_entry = widget::<gtk::Entry>(builder, "value_format_entry")?;
    let mode_combo = widget::<gtk::ComboBoxText>(builder, "mode_combo")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &input_btn,
        &input_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Enrichment Result Table",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Bar Plot PNG",
    );

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let table_path = input_entry.text().trim().to_string();
        if table_path.is_empty() || !Path::new(&table_path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: set a valid enrichment table."),
            );
            return;
        }
        let mut output = output_entry.text().trim().to_string();
        if output.is_empty() || Path::new(&output).is_dir() {
            let directory = if output.is_empty() {
                Path::new(&table_path)
                    .parent()
                    .filter(|parent| !parent.as_os_str().is_empty())
                    .map(|parent| parent.to_string_lossy().into_owned())
                    .unwrap_or_else(|| ".".to_string())
            } else {
                output.clone()
            };
            output = Path::new(&directory)
                .join("EnrichmentBarPlot.png")
                .to_string_lossy()
                .into_owned();
        }
        if !output.to_ascii_lowercase().ends_with(".png") {
            output.push_str(".png");
        }
        append_log(&log_textview, &format!("{PREFIX} Starting -> {output}"));
        let term_col = {
            let value = term_entry.text().trim().to_string();
            if value.is_empty() {
                "GO_Name".to_string()
            } else {
                value
            }
        };
        let class_col = {
            let value = class_entry.text().trim().to_string();
            if value.is_empty() {
                "Class".to_string()
            } else {
                value
            }
        };
        let pvalue_col = {
            let value = pvalue_entry.text().trim().to_string();
            if value.is_empty() {
                "P_value".to_string()
            } else {
                value
            }
        };
        let xlab = {
            let value = xlab_entry.text().trim().to_string();
            if value.is_empty() {
                "-log10(P-value)".to_string()
            } else {
                value
            }
        };
        let ylab = {
            let value = ylab_entry.text().trim().to_string();
            if value.is_empty() {
                "GO Term".to_string()
            } else {
                value
            }
        };
        let max_terms = max_terms_spin.value() as i64;
        let value_format = value_format_entry.text().trim().to_string();
        let graph_mode = mode_combo
            .active_id()
            .map(|value| value.to_string())
            .unwrap_or_else(|| "Normal".to_string());
        let table_for_worker = table_path.clone();
        let output_for_worker = PathBuf::from(&output);
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                enrichment_bar_plot(
                    Path::new(&table_for_worker),
                    &output_for_worker,
                    &term_col,
                    &class_col,
                    &pvalue_col,
                    &xlab,
                    &ylab,
                    max_terms,
                    &value_format,
                    &graph_mode,
                    600,
                    None,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(
                        &log_for_done,
                        &format!(
                            "{PREFIX} Done: {} term(s), {} class(es).",
                            stats.terms, stats.classes
                        ),
                    );
                    set_result(
                        &result_view,
                        &format!(
                            "# Enrichment Bar Plot\nTerms plotted: {}\nMax terms filter: {}\nGraph mode: {}\nClasses: {}\nOutput: {}\n",
                            stats.terms,
                            if stats.max_terms == 0 {
                                "all".to_string()
                            } else {
                                stats.max_terms.to_string()
                            },
                            stats.graph_mode,
                            stats.classes,
                            stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Enrichment Bar Plot\n\nError:\n{error}\n"),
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
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-enrich-bar-{}-{}-{}",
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
    fn plots_terms_with_zero_p_handling_and_expected_size() {
        let work = temp_dir("run");
        let table = work.join("enrich.tsv");
        fs::write(
            &table,
            "GO_Name\tClass\tP_value\nA\tBP\t0.01\nB\tMF\t0\nC\tBP\t0.5\n",
        )
        .unwrap();
        let output = work.join("plot.png");
        let mut logs = Vec::new();
        let stats = enrichment_bar_plot(
            &table,
            &output,
            "GO_Name",
            "Class",
            "P_value",
            "-log10(P-value)",
            "GO Term",
            0,
            "0.00",
            "Normal",
            600,
            None,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.terms, 3);
        assert_eq!(stats.classes, 2);
        assert_eq!(png_dimensions(&output), (750, 450));
        assert!(
            logs.iter()
                .any(|line| line.contains("[EnrichBar] Plotted 3 term(s)"))
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn rejects_invalid_mode_and_missing_columns() {
        let work = temp_dir("validate");
        let table = work.join("enrich.tsv");
        fs::write(&table, "Term\tP\nA\t0.1\n").unwrap();
        let output = work.join("plot.png");
        let error = enrichment_bar_plot(
            &table,
            &output,
            "Term",
            "Class",
            "P",
            "x",
            "y",
            0,
            "0.00",
            "Bogus",
            600,
            None,
            &mut |_| {},
        )
        .unwrap_err();
        assert!(error.starts_with("Unknown graph mode"));
        let error = enrichment_bar_plot(
            &table,
            &output,
            "Missing",
            "Class",
            "P",
            "x",
            "y",
            0,
            "0.00",
            "Normal",
            600,
            None,
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(error, "Column not found in the table: Missing");
        let _ = fs::remove_dir_all(work);
    }
}
