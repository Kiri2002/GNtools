use std::cmp::Ordering;
use std::collections::HashSet;
use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::python_stem::python_dirname;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[SeqLogo]";

const fn rgb(value: u32) -> (f64, f64, f64) {
    (
        ((value >> 16) & 0xff) as f64 / 255.0,
        ((value >> 8) & 0xff) as f64 / 255.0,
        (value & 0xff) as f64 / 255.0,
    )
}

const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const PROTEIN_COLOR: (f64, f64, f64) = rgb(0x1c71d8);

fn dna_color(letter: char) -> (f64, f64, f64) {
    match letter {
        'A' => rgb(0x2ec27e),
        'C' => rgb(0x1c71d8),
        'G' => rgb(0xe5a50a),
        'T' | 'U' => rgb(0xe01b24),
        _ => rgb(0x77767b),
    }
}

#[derive(Debug, Clone)]
pub(crate) struct SeqLogoStats {
    pub(crate) out_path: String,
    pub(crate) sequences: usize,
    pub(crate) positions: usize,
    pub(crate) molecule: String,
}

pub(crate) fn read_alignment(
    path: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<Vec<String>, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes)
        .replace("\r\n", "\n")
        .replace('\r', "\n");
    let mut sequences = Vec::new();
    let mut current = String::new();
    for line in text.split('\n') {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        if line.starts_with('>') {
            if !current.is_empty() {
                sequences.push(std::mem::take(&mut current));
            }
            continue;
        }
        current.push_str(line);
    }
    if !current.is_empty() {
        sequences.push(current);
    }
    if sequences.is_empty() {
        return Err("No FASTA sequences found.".to_string());
    }
    let length = sequences[0].chars().count();
    if sequences
        .iter()
        .any(|sequence| sequence.chars().count() != length)
    {
        return Err("All sequences must have the same length for a sequence logo.".to_string());
    }
    log(&format!(
        "{PREFIX} {} sequence(s) of length {length}",
        sequences.len()
    ));
    Ok(sequences
        .into_iter()
        .map(|sequence| sequence.to_uppercase())
        .collect())
}

fn is_dna(sequences: &[String]) -> bool {
    let alphabet: HashSet<char> = sequences
        .iter()
        .flat_map(|sequence| sequence.chars())
        .filter(|letter| !matches!(letter, '-' | '.' | 'N' | 'X'))
        .collect();
    !alphabet.is_empty()
        && alphabet
            .iter()
            .all(|letter| matches!(letter, 'A' | 'C' | 'G' | 'T' | 'U'))
}

fn information(column: &[char], alphabet_size: usize) -> (f64, Vec<(char, f64)>) {
    let mut counts: Vec<(char, usize)> = Vec::new();
    for &letter in column {
        if matches!(letter, '-' | '.') {
            continue;
        }
        if let Some(entry) = counts.iter_mut().find(|(current, _)| *current == letter) {
            entry.1 += 1;
        } else {
            counts.push((letter, 1));
        }
    }
    let total: usize = counts.iter().map(|(_, count)| *count).sum();
    if total == 0 {
        return (0.0, Vec::new());
    }
    let probabilities: Vec<(char, f64)> = counts
        .into_iter()
        .map(|(letter, count)| (letter, count as f64 / total as f64))
        .collect();
    let entropy = -probabilities
        .iter()
        .filter(|(_, probability)| *probability > 0.0)
        .map(|(_, probability)| probability * probability.log2())
        .sum::<f64>();
    let info = ((alphabet_size as f64).log2() - entropy).max(0.0);
    (info, probabilities)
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

fn draw_logo_letter(
    context: &Context,
    value: &str,
    x: f64,
    y: f64,
    size: f64,
    color: (f64, f64, f64),
) {
    let _ = context.save();
    context.select_font_face("Sans", FontSlant::Normal, FontWeight::Bold);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let extents = context.text_extents(value).ok();
    let advance = extents.map(|extents| extents.x_advance()).unwrap_or(0.0);
    let baseline = match extents {
        Some(extents) => y - extents.y_bearing() - extents.height() / 2.0,
        None => y,
    };
    context.move_to(x - advance / 2.0, baseline);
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

fn x_tick_positions(width: usize) -> (Vec<f64>, f64) {
    if width <= 1 {
        return (vec![0.0], 1.0);
    }
    let raw = ((width - 1) as f64 / 10.0).max(1.0);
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
    let step = step.max(1.0);
    let mut ticks = Vec::new();
    let mut value = 0.0;
    while value <= (width - 1) as f64 + step * 1e-9 && ticks.len() < 1000 {
        ticks.push(value);
        value += step;
    }
    (ticks, step)
}

fn render_logo(
    sequences: &[String],
    molecule: &str,
    title: &str,
    out_png: &Path,
) -> Result<(), String> {
    let char_sequences: Vec<Vec<char>> = sequences
        .iter()
        .map(|sequence| sequence.chars().collect())
        .collect();
    let width = char_sequences.first().map_or(0, Vec::len);
    if width == 0 {
        return Err("No aligned positions to draw.".to_string());
    }
    let columns: Vec<Vec<char>> = (0..width)
        .map(|position| {
            char_sequences
                .iter()
                .filter_map(|sequence| sequence.get(position).copied())
                .collect()
        })
        .collect();
    let alphabet_size = if molecule == "DNA" { 4 } else { 20 };
    let max_bits = (alphabet_size as f64).log2();
    let width_in = (width as f64 * 0.28 + 2.0).clamp(6.0, 24.0);
    let height_in = 3.6;
    let image_width = (width_in * DPI).round() as i32;
    let image_height = (height_in * DPI).round() as i32;

    let (x_ticks, x_step) = x_tick_positions(width);
    let x_tick_labels: Vec<String> = x_ticks
        .iter()
        .map(|value| format_tick(*value, x_step))
        .collect();
    let (y_ticks, y_step) = nice_ticks(0.0, max_bits, 6);
    let y_tick_labels: Vec<String> = y_ticks
        .iter()
        .map(|value| format_tick(*value, y_step))
        .collect();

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
    let x_label_metrics = measure_text(&scratch, "Position", "Sans", axis_label_size);
    let y_label_metrics = measure_text(&scratch, "Bits", "Sans", axis_label_size);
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

    let top_margin = match &title_metrics {
        Some(metrics) => figure_pad + title_pad + (-metrics.y_bearing),
        None => figure_pad,
    };
    let left_margin =
        figure_pad + y_label_metrics.height + label_pad + max_y_tick_width + tick_pad + tick_length;
    let bottom_margin = figure_pad
        + x_label_metrics.height
        + label_pad
        + max_x_tick_height
        + tick_pad
        + tick_length;
    let right_margin = figure_pad;

    let surface = ImageSurface::create(Format::ARgb32, image_width, image_height)
        .map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let plot_left = left_margin;
    let plot_right = image_width as f64 - right_margin;
    let plot_top = top_margin;
    let plot_bottom = image_height as f64 - bottom_margin;
    let x_min = -0.6;
    let x_max = width as f64 - 0.4;
    let map_x =
        |value: f64| plot_left + (value - x_min) / (x_max - x_min) * (plot_right - plot_left);
    let map_y = |value: f64| plot_bottom - value / max_bits * (plot_bottom - plot_top);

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

    let _ = context.save();
    context.rectangle(
        plot_left,
        plot_top,
        plot_right - plot_left,
        plot_bottom - plot_top,
    );
    context.clip();
    for (position, column) in columns.iter().enumerate() {
        let (info, mut probabilities) = information(column, alphabet_size);
        if probabilities.is_empty() {
            continue;
        }
        probabilities
            .sort_by(|left, right| left.1.partial_cmp(&right.1).unwrap_or(Ordering::Equal));
        let mut base = 0.0;
        for (letter, probability) in probabilities {
            let height = probability * info;
            if height <= 0.0 {
                continue;
            }
            let color = if molecule == "DNA" {
                dna_color(letter)
            } else {
                PROTEIN_COLOR
            };
            let font_size = (height * 62.0).max(4.0) * PT_TO_PX;
            draw_logo_letter(
                &context,
                &letter.to_string(),
                map_x(position as f64),
                map_y(base + height / 2.0),
                font_size,
                color,
            );
            base += height;
        }
    }
    let _ = context.restore();

    draw_top_centered_text(
        &context,
        "Position",
        (plot_left + plot_right) / 2.0,
        x_tick_top + max_x_tick_height + label_pad,
        "Sans",
        axis_label_size,
        BLACK,
    );
    draw_centered_rotated_text(
        &context,
        "Bits",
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

pub(crate) fn resolve_output_path(fasta: &Path, output: &str) -> PathBuf {
    let output = output.trim();
    let mut path = if output.is_empty() || Path::new(output).is_dir() {
        let directory = if output.is_empty() {
            let directory = python_dirname(&fasta.to_string_lossy());
            if directory.is_empty() {
                ".".to_string()
            } else {
                directory
            }
        } else {
            output.to_string()
        };
        Path::new(&directory).join("SeqLogo.png")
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

pub(crate) fn seq_logo(
    fasta_path: &Path,
    out_png: &Path,
    molecule: &str,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<SeqLogoStats, String> {
    if !fasta_path.is_file() {
        return Err(format!("FASTA file not found: {}", fasta_path.display()));
    }
    if !matches!(molecule, "Auto" | "DNA" | "Protein") {
        return Err(format!("Unknown molecule type: {molecule}"));
    }
    let sequences = read_alignment(fasta_path, log)?;
    let molecule = if molecule == "Auto" {
        if is_dna(&sequences) { "DNA" } else { "Protein" }
    } else {
        molecule
    };
    let positions = sequences
        .first()
        .map_or(0, |sequence| sequence.chars().count());
    render_logo(&sequences, molecule, title, out_png)?;
    log(&format!(
        "{PREFIX} Molecule: {molecule}, positions: {positions}"
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(SeqLogoStats {
        out_path: out_png.to_string_lossy().into_owned(),
        sequences: sequences.len(),
        positions,
        molecule: molecule.to_string(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("SeqLogo page is missing widget #{name}"))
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
    let molecule_dropdown = widget::<gtk::DropDown>(builder, "molecule_dropdown")?;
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
        "Select Aligned FASTA",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Sequence Logo PNG",
    );
    bind_drop_target(&input_entry);
    bind_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let fasta_text = input_entry.text().trim().to_string();
        if fasta_text.is_empty() || !Path::new(&fasta_text).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select an aligned FASTA file."),
            );
            return;
        }
        let output_path = resolve_output_path(Path::new(&fasta_text), &output_entry.text());
        let molecule = match molecule_dropdown.selected() {
            0 => "Auto",
            1 => "DNA",
            2 => "Protein",
            _ => "Auto",
        }
        .to_string();
        let title = title_entry.text().trim().to_string();
        append_log(&log_textview, &format!("{PREFIX} Drawing {fasta_text} ..."));
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                seq_logo(
                    Path::new(&fasta_text),
                    &output_path,
                    &molecule,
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
                            "# SeqLogo\nSequences: {}\nPositions: {}\nMolecule: {}\nOutput: {}\n",
                            stats.sequences, stats.positions, stats.molecule, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(&result_view, &format!("# SeqLogo\n\nError:\n{error}\n"));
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
            "gntools-rs-seqlogo-{}-{}-{}",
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
    fn reads_fasta_alignment_and_validates_lengths() {
        let work = temp_dir("read");
        let input = work.join("aligned.fa");
        fs::write(&input, ">a\nacgt\n>b\nAC\nGT\n>c\nACGT\n").unwrap();
        let mut logs = Vec::new();
        let sequences =
            read_alignment(&input, &mut |message| logs.push(message.to_string())).unwrap();
        assert_eq!(sequences, vec!["ACGT", "ACGT", "ACGT"]);
        assert_eq!(logs, vec!["[SeqLogo] 3 sequence(s) of length 4"]);

        fs::write(&input, ">a\nACGT\n>b\nACG\n").unwrap();
        let error = read_alignment(&input, &mut |_| {}).unwrap_err();
        assert_eq!(
            error,
            "All sequences must have the same length for a sequence logo."
        );
        fs::write(&input, ">a\n\n>b\n\n").unwrap();
        let error = read_alignment(&input, &mut |_| {}).unwrap_err();
        assert_eq!(error, "No FASTA sequences found.");
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn detects_dna_and_computes_information() {
        assert!(is_dna(&["ACGT".to_string(), "ACGU".to_string()]));
        assert!(is_dna(&["ACGTNX".to_string()]));
        assert!(is_dna(&["ACGT-.".to_string()]));
        assert!(!is_dna(&["ACGTZ".to_string()]));
        assert!(!is_dna(&["----".to_string()]));

        let (info, probabilities) = information(&['A', 'A', 'C', 'G'], 4);
        assert!((info - 0.5).abs() < 1e-12);
        assert!((probabilities[0].1 - 0.5).abs() < 1e-12);
        assert!((probabilities[1].1 - 0.25).abs() < 1e-12);
        let (info, probabilities) = information(&['-', '.'], 4);
        assert_eq!(info, 0.0);
        assert!(probabilities.is_empty());
    }

    #[test]
    fn renders_dna_and_protein_logos() {
        let work = temp_dir("render");
        let dna = work.join("dna.fa");
        fs::write(&dna, ">a\nACGT\n>b\nACGA\n>c\nACGC\n>d\nACGG\n").unwrap();
        let output = work.join("logo.png");
        let mut logs = Vec::new();
        let stats = seq_logo(&dna, &output, "Auto", "Test Logo", &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.out_path, output.to_string_lossy());
        assert_eq!(stats.sequences, 4);
        assert_eq!(stats.positions, 4);
        assert_eq!(stats.molecule, "DNA");
        assert!(logs.contains(&"[SeqLogo] 4 sequence(s) of length 4".to_string()));
        assert!(logs.contains(&"[SeqLogo] Molecule: DNA, positions: 4".to_string()));
        assert!(logs.contains(&format!("[SeqLogo] Wrote {}", output.display())));
        assert_eq!(png_dimensions(&output), (900, 540));

        let protein = work.join("protein.fa");
        fs::write(&protein, ">a\nEFILP\n>b\nEFILA\n").unwrap();
        let protein_output = work.join("protein.png");
        let stats = seq_logo(&protein, &protein_output, "Auto", "", &mut |_| {}).unwrap();
        assert_eq!(stats.molecule, "Protein");
        assert!(protein_output.is_file());

        let error = seq_logo(&dna, &output, "RNA", "", &mut |_| {}).unwrap_err();
        assert_eq!(error, "Unknown molecule type: RNA");
        let error =
            seq_logo(&work.join("missing.fa"), &output, "Auto", "", &mut |_| {}).unwrap_err();
        assert_eq!(
            error,
            format!(
                "FASTA file not found: {}",
                work.join("missing.fa").display()
            )
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn output_paths_match_python_rules() {
        let work = temp_dir("output");
        let fasta = work.join("aligned.fa");
        assert_eq!(resolve_output_path(&fasta, ""), work.join("SeqLogo.png"));
        assert_eq!(
            resolve_output_path(&fasta, &work.to_string_lossy()),
            work.join("SeqLogo.png")
        );
        assert_eq!(
            resolve_output_path(&fasta, &work.join("custom").to_string_lossy()),
            work.join("custom.png")
        );
        assert_eq!(
            resolve_output_path(&fasta, &work.join("custom.PNG").to_string_lossy()),
            work.join("custom.PNG")
        );
        let _ = fs::remove_dir_all(work);
    }
}
