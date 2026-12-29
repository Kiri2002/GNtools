use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};
use std::path::Path;
use std::sync::mpsc;

use gtk::cairo::{Context, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::biosequence_common::{
    TextAlign, draw_text_baseline, draw_text_centered, measure_text, resolve_png_output,
};
use super::chromosome_common::{TextVertical, draw_text_rotated, read_text, save_png};

const PREFIX: &str = "[PafViz]";
const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const GREY: (f64, f64, f64) = (94.0 / 255.0, 92.0 / 255.0, 100.0 / 255.0);
const REVERSE_COLOR: (f64, f64, f64) = (192.0 / 255.0, 28.0 / 255.0, 40.0 / 255.0);
const BAR_COLOR: (f64, f64, f64) = (222.0 / 255.0, 221.0 / 255.0, 218.0 / 255.0);
const GOLDEN_ANGLE: f64 = 0.618033988749895;

#[derive(Debug, Clone)]
pub(crate) struct PafRecord {
    pub(crate) query: String,
    pub(crate) query_length: i64,
    pub(crate) query_start: i64,
    pub(crate) query_end: i64,
    pub(crate) strand: String,
    pub(crate) target: String,
    pub(crate) target_length: i64,
    pub(crate) target_start: i64,
    pub(crate) target_end: i64,
    pub(crate) matches: i64,
    pub(crate) alignment: i64,
    pub(crate) mapq: i64,
}

#[derive(Debug, Clone)]
pub(crate) struct PafStats {
    pub(crate) out_path: String,
    pub(crate) records: usize,
    pub(crate) queries: usize,
    pub(crate) targets: usize,
}

fn version_parts(text: &str) -> Option<(&str, &str)> {
    let bytes = text.as_bytes();
    let split = bytes
        .iter()
        .position(|byte| byte.is_ascii_digit())
        .unwrap_or(bytes.len());
    if split == 0 || split == bytes.len() {
        return None;
    }
    let suffix = &text[split..];
    if suffix
        .bytes()
        .all(|byte| byte.is_ascii_digit() || byte == b'.')
    {
        Some((&text[..split], suffix))
    } else {
        None
    }
}

fn version_compare(first: &str, second: &str) -> Ordering {
    if let (Some((first_prefix, first_suffix)), Some((second_prefix, second_suffix))) =
        (version_parts(first), version_parts(second))
    {
        if first_prefix != second_prefix {
            return first_prefix.cmp(second_prefix);
        }
        match (first_suffix.parse::<f64>(), second_suffix.parse::<f64>()) {
            (Ok(one), Ok(two)) => match one.partial_cmp(&two) {
                Some(ordering) => return ordering,
                None => {}
            },
            _ => {}
        }
    }
    first.cmp(second)
}

fn hsv_to_rgb(hue: f64, saturation: f64, value: f64) -> (f64, f64, f64) {
    if saturation == 0.0 {
        return (value, value, value);
    }
    let sector = (hue.fract() * 6.0).rem_euclid(6.0);
    let index = sector.floor() as i32;
    let fraction = sector - f64::from(index);
    let p = value * (1.0 - saturation);
    let q = value * (1.0 - saturation * fraction);
    let t = value * (1.0 - saturation * (1.0 - fraction));
    match index.rem_euclid(6) {
        0 => (value, t, p),
        1 => (q, value, p),
        2 => (p, value, t),
        3 => (p, q, value),
        4 => (t, p, value),
        _ => (value, p, q),
    }
}

fn next_random(state: &mut u64) -> f64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut value = *state;
    value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^= value >> 31;
    (value >> 11) as f64 / f64::from(1u32 << 20) / f64::from(1u32 << 12)
}

fn palette(count: usize, seed: i64) -> Vec<(f64, f64, f64)> {
    let mut generator = (seed >= 0).then(|| seed as u64);
    let mut colors = Vec::new();
    for index in 0..count.max(1) {
        let (hue, saturation, value) = if let Some(state) = generator.as_mut() {
            let hue = next_random(state);
            let saturation = 0.55 + next_random(state) * 0.3;
            let value = 0.65 + next_random(state) * 0.3;
            (hue, saturation, value)
        } else {
            ((index as f64 * GOLDEN_ANGLE) % 1.0, 0.62, 0.82)
        };
        colors.push(hsv_to_rgb(hue, saturation, value));
    }
    colors
}

pub(crate) fn read_paf(
    path: &Path,
    min_alignment: i64,
    switch: bool,
    log: &mut dyn FnMut(&str),
) -> Result<Vec<PafRecord>, String> {
    let content = read_text(path)?;
    let mut records = Vec::new();
    for line in content.lines() {
        let line = line.trim_end_matches(['\r', '\n']);
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns: Vec<&str> = line.splitn(13, '\t').collect();
        if columns.len() < 12 {
            continue;
        }
        let parse = |value: &str| value.trim().parse::<i64>();
        let (
            Ok(query_length),
            Ok(query_start),
            Ok(query_end),
            Ok(target_length),
            Ok(target_start),
            Ok(target_end),
            Ok(matches),
            Ok(alignment),
            Ok(mapq),
        ) = (
            parse(columns[1]),
            parse(columns[2]),
            parse(columns[3]),
            parse(columns[6]),
            parse(columns[7]),
            parse(columns[8]),
            parse(columns[9]),
            parse(columns[10]),
            parse(columns[11]),
        )
        else {
            continue;
        };
        let mut record = PafRecord {
            query: columns[0].to_string(),
            query_length,
            query_start,
            query_end,
            strand: columns[4]
                .chars()
                .next()
                .map(String::from)
                .unwrap_or_default(),
            target: columns[5].to_string(),
            target_length,
            target_start,
            target_end,
            matches,
            alignment,
            mapq,
        };
        if min_alignment > 0 && record.alignment < min_alignment {
            continue;
        }
        if switch {
            record = PafRecord {
                query: record.target,
                query_length: record.target_length,
                query_start: record.target_start,
                query_end: record.target_end,
                target: record.query,
                target_length: record.query_length,
                target_start: record.query_start,
                target_end: record.query_end,
                strand: record.strand,
                matches: record.matches,
                alignment: record.alignment,
                mapq: record.mapq,
            };
        }
        records.push(record);
    }
    if records.is_empty() {
        return Err("No usable PAF records were found.".to_string());
    }
    log(&format!("{PREFIX} {} alignment(s)", records.len()));
    Ok(records)
}

fn collect_lengths(records: &[PafRecord], query: bool) -> Vec<(String, i64)> {
    let mut names = HashSet::new();
    let mut lengths = Vec::new();
    for record in records {
        let (name, length) = if query {
            (&record.query, record.query_length)
        } else {
            (&record.target, record.target_length)
        };
        if names.insert(name.clone()) {
            lengths.push((name.clone(), length));
        }
    }
    lengths
}

fn ordered_lengths(lengths: &[(String, i64)], sort_mode: &str) -> Vec<(String, i64)> {
    let mut items = lengths.to_vec();
    if sort_mode == "Length" {
        items.sort_by(|left, right| right.1.cmp(&left.1).then_with(|| left.0.cmp(&right.0)));
    } else {
        items.sort_by(|left, right| version_compare(&left.0, &right.0));
    }
    items
}

#[allow(clippy::too_many_arguments)]
fn render_paf(
    records: &[PafRecord],
    query_order: &[(String, i64)],
    target_order: &[(String, i64)],
    graph_size: i64,
    color_mode: &str,
    reverse_color: bool,
    query_colors: &HashMap<String, (f64, f64, f64)>,
    target_colors: &HashMap<String, (f64, f64, f64)>,
    title: &str,
    out_png: &Path,
) -> Result<(), String> {
    let side = (graph_size as f64 / DPI).clamp(6.0, 18.0);
    let width = (side * DPI).round() as i32;
    let height = width;
    let width_f = f64::from(width);
    let height_f = f64::from(height);

    let mut query_offsets = HashMap::new();
    let mut offset = 0.0_f64;
    for (name, length) in query_order {
        query_offsets.insert(name.clone(), offset);
        offset += *length as f64 + 1.0;
    }
    let query_total = offset;
    let mut target_offsets = HashMap::new();
    let mut offset = 0.0_f64;
    for (name, length) in target_order {
        target_offsets.insert(name.clone(), offset);
        offset += *length as f64 + 1.0;
    }
    let target_total = offset;
    if query_total <= 0.0 || target_total <= 0.0 {
        return Err("No usable PAF records were found.".to_string());
    }

    let figure_pad = 0.15 * DPI;
    let title_pad = 6.0 * PT_TO_PX;
    let label_pad = 4.0 * PT_TO_PX;
    let title_size = 12.0 * PT_TO_PX;
    let axis_label_size = 10.0 * PT_TO_PX;
    let chromosome_label_size = 6.0 * PT_TO_PX;

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_metrics = (!title.is_empty()).then(|| measure_text(&scratch, title, title_size));
    let axis_height = measure_text(&scratch, "Query", axis_label_size).height;
    let max_target_width = target_order
        .iter()
        .map(|(name, _)| measure_text(&scratch, name, chromosome_label_size).width)
        .fold(0.0_f64, f64::max);
    let max_query_width = query_order
        .iter()
        .map(|(name, _)| measure_text(&scratch, name, chromosome_label_size).width)
        .fold(0.0_f64, f64::max);
    drop(scratch);
    drop(scratch_surface);

    let top_margin = match &title_metrics {
        Some(metrics) => figure_pad + (-metrics.y_bearing) + title_pad,
        None => figure_pad,
    };
    let bottom_margin = figure_pad + axis_height + label_pad + max_query_width + label_pad;
    let left_margin = figure_pad + axis_height + label_pad + max_target_width + label_pad;
    let right_margin = figure_pad;
    let plot_left = left_margin;
    let plot_right = width_f - right_margin;
    let plot_top = top_margin;
    let plot_bottom = height_f - bottom_margin;
    if plot_right <= plot_left || plot_bottom <= plot_top {
        return Err("Figure margins leave no room for the PAF plot.".to_string());
    }
    let plot_width = plot_right - plot_left;
    let plot_height = plot_bottom - plot_top;

    let x_min = -0.05 * query_total;
    let x_max = 1.01 * query_total;
    let y_min = -0.05 * target_total;
    let y_max = 1.01 * target_total;
    let map_x = |value: f64| plot_left + (value - x_min) / (x_max - x_min) * plot_width;
    let map_y = |value: f64| plot_bottom - (value - y_min) / (y_max - y_min) * plot_height;

    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let _ = context.save();
    context.rectangle(plot_left, plot_top, plot_width, plot_height);
    context.clip();
    let query_bar_top = map_y(0.0);
    let query_bar_bottom = map_y(-0.01 * target_total);
    for (name, length) in query_order {
        let offset = query_offsets[name];
        let left = map_x(offset);
        let right = map_x(offset + *length as f64);
        context.rectangle(
            left,
            query_bar_top,
            right - left,
            query_bar_bottom - query_bar_top,
        );
        context.set_source_rgb(BAR_COLOR.0, BAR_COLOR.1, BAR_COLOR.2);
        let _ = context.fill();
    }
    let target_bar_left = map_x(-0.01 * query_total);
    let target_bar_right = map_x(0.0);
    for (name, length) in target_order {
        let offset = target_offsets[name];
        let top = map_y(offset + *length as f64);
        let bottom = map_y(offset);
        context.rectangle(
            target_bar_left,
            top,
            target_bar_right - target_bar_left,
            bottom - top,
        );
        context.set_source_rgb(BAR_COLOR.0, BAR_COLOR.1, BAR_COLOR.2);
        let _ = context.fill();
    }
    for record in records {
        let Some(query_offset) = query_offsets.get(&record.query) else {
            continue;
        };
        let Some(target_offset) = target_offsets.get(&record.target) else {
            continue;
        };
        let x1 = map_x(query_offset + record.query_start as f64);
        let x2 = map_x(query_offset + record.query_end as f64);
        let y1 = map_y(target_offset + record.target_start as f64);
        let y2 = map_y(target_offset + record.target_end as f64);
        let color = if reverse_color && record.strand == "-" {
            REVERSE_COLOR
        } else if color_mode == "Target" {
            target_colors.get(&record.target).copied().unwrap_or(GREY)
        } else if color_mode == "Query" {
            query_colors.get(&record.query).copied().unwrap_or(GREY)
        } else {
            GREY
        };
        context.set_source_rgba(color.0, color.1, color.2, 0.75);
        context.set_line_width(1.0 * PT_TO_PX);
        context.move_to(x1, y1);
        context.line_to(x2, y2);
        let _ = context.stroke();
    }
    let _ = context.restore();

    for (name, length) in target_order {
        let offset = target_offsets[name];
        let center_y = map_y(offset + *length as f64 / 2.0);
        draw_text_centered(
            &context,
            name,
            plot_left - label_pad,
            center_y,
            chromosome_label_size,
            BLACK,
            TextAlign::Right,
        );
    }
    for (name, length) in query_order {
        let offset = query_offsets[name];
        let center_x = map_x(offset + *length as f64 / 2.0);
        let label_width = measure_text(&context, name, chromosome_label_size).width;
        draw_text_rotated(
            &context,
            name,
            center_x,
            plot_bottom + label_pad + label_width / 2.0,
            chromosome_label_size,
            BLACK,
            90.0,
            TextAlign::Center,
            TextVertical::Center,
            false,
        );
    }
    let plot_center_x = (plot_left + plot_right) / 2.0;
    draw_text_baseline(
        &context,
        "Query",
        plot_center_x,
        height_f - figure_pad,
        axis_label_size,
        BLACK,
        TextAlign::Center,
    );
    draw_text_rotated(
        &context,
        "Target",
        figure_pad + axis_height / 2.0,
        (plot_top + plot_bottom) / 2.0,
        axis_label_size,
        BLACK,
        90.0,
        TextAlign::Center,
        TextVertical::Center,
        false,
    );
    if !title.is_empty() {
        draw_text_baseline(
            &context,
            title,
            plot_center_x,
            plot_top - title_pad,
            title_size,
            BLACK,
            TextAlign::Center,
        );
    }
    save_png(&surface, out_png)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn paf_viz(
    paf_path: &Path,
    out_png: &Path,
    min_alignment: i64,
    graph_size: i64,
    color_mode: &str,
    switch: bool,
    reverse_color: bool,
    sort_mode: &str,
    color_seed: i64,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<PafStats, String> {
    if !paf_path.is_file() {
        return Err(format!("PAF file not found: {}", paf_path.display()));
    }
    let records = read_paf(paf_path, min_alignment, switch, log)?;
    let query_lengths = collect_lengths(&records, true);
    let target_lengths = collect_lengths(&records, false);
    let query_order = ordered_lengths(&query_lengths, sort_mode);
    let target_order = ordered_lengths(&target_lengths, sort_mode);
    let mut query_colors = HashMap::new();
    let mut target_colors = HashMap::new();
    if color_mode == "Target" {
        let colors = palette(target_order.len(), color_seed);
        for ((name, _), color) in target_order.iter().zip(colors) {
            target_colors.insert(name.clone(), color);
        }
    } else if color_mode == "Query" {
        let colors = palette(query_order.len(), color_seed);
        for ((name, _), color) in query_order.iter().zip(colors) {
            query_colors.insert(name.clone(), color);
        }
    }
    render_paf(
        &records,
        &query_order,
        &target_order,
        graph_size,
        color_mode,
        reverse_color,
        &query_colors,
        &target_colors,
        title,
        out_png,
    )?;
    log(&format!(
        "{PREFIX} {} query / {} target chromosome(s)",
        query_order.len(),
        target_order.len()
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(PafStats {
        out_path: out_png.display().to_string(),
        records: records.len(),
        queries: query_order.len(),
        targets: target_order.len(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("PAF Viz page is missing widget #{name}"))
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

#[allow(deprecated)]
pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let min_spin = widget::<gtk::SpinButton>(builder, "min_spin")?;
    let size_spin = widget::<gtk::SpinButton>(builder, "size_spin")?;
    let seed_spin = widget::<gtk::SpinButton>(builder, "seed_spin")?;
    let color_combo = widget::<gtk::ComboBoxText>(builder, "color_combo")?;
    let sort_combo = widget::<gtk::ComboBoxText>(builder, "sort_combo")?;
    let switch_check = widget::<gtk::CheckButton>(builder, "switch_check")?;
    let reverse_check = widget::<gtk::CheckButton>(builder, "reverse_check")?;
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
        "Select PAF File",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save PAF Figure",
    );
    for name in ["Target", "Query", "None"] {
        color_combo.append_text(name);
    }
    color_combo.set_active(Some(0));
    for name in ["NameVersion", "Length"] {
        sort_combo.append_text(name);
    }
    sort_combo.set_active(Some(0));
    for entry in [&input_entry, &output_entry] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let path = input_entry.text().trim().to_string();
        if path.is_empty() || !Path::new(&path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a PAF file."),
            );
            return;
        }
        let output = resolve_png_output(Path::new(&path), &output_entry.text(), "PAFViz.png");
        let min_alignment = min_spin.value().max(0.0) as i64;
        let graph_size = size_spin.value().round() as i64;
        let color_seed = seed_spin.value().round() as i64;
        let color_mode = color_combo
            .active_text()
            .map(|value| value.to_string())
            .unwrap_or_else(|| "Target".to_string());
        let sort_mode = sort_combo
            .active_text()
            .map(|value| value.to_string())
            .unwrap_or_else(|| "NameVersion".to_string());
        let switch = switch_check.is_active();
        let reverse_color = reverse_check.is_active();
        let title = title_entry.text().trim().to_string();
        append_log(
            &log_textview,
            &format!("{PREFIX} Drawing {path} ..."),
        );
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                paf_viz(
                    Path::new(&path),
                    &output,
                    min_alignment,
                    graph_size,
                    &color_mode,
                    switch,
                    reverse_color,
                    &sort_mode,
                    color_seed,
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<PafStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# PAF Viz\nAlignments: {}\nQuery chromosomes: {}\nTarget chromosomes: {}\nOutput: {}\n",
                            stats.records, stats.queries, stats.targets, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# PAF Viz\n\nError:\n{error}\n"),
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
    use std::fs;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-paf-viz-{}-{}-{}",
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

    #[test]
    fn parses_paf_records_with_filters_and_switch() {
        let work = temp_dir("parse");
        let path = work.join("align.paf");
        fs::write(
            &path,
            concat!(
                "# comment\n",
                "q2\t100\t0\t50\t+\tt2\t200\t10\t60\t40\t50\t60\n",
                "q1\t80\t5\t20\t-\tt1\t90\t30\t45\t10\t15\t20\n",
                "short\t1\t2\n",
                "bad\tx\t0\t1\t+\tt\t1\t0\t1\t1\t1\t1\n",
                "q3\t70\t0\t10\t+\tt3\t70\t0\t10\t60\t60\t30\n"
            ),
        )
        .unwrap();
        let mut logs = Vec::new();
        let records = read_paf(&path, 0, false, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(records.len(), 3);
        assert_eq!(records[0].query, "q2");
        assert_eq!(records[1].strand, "-");
        assert_eq!(records[2].query, "q3");
        assert_eq!(logs, vec!["[PafViz] 3 alignment(s)".to_string()]);

        let filtered = read_paf(&path, 50, false, &mut |_| {}).unwrap();
        assert_eq!(filtered.len(), 2);
        assert!(filtered.iter().all(|record| record.alignment >= 50));

        let switched = read_paf(&path, 0, true, &mut |_| {}).unwrap();
        assert_eq!(switched[0].query, "t2");
        assert_eq!(switched[0].query_length, 200);
        assert_eq!(switched[0].target, "q2");
        assert_eq!(switched[0].target_length, 100);
        assert_eq!(switched[0].query_start, 10);
        assert_eq!(switched[0].target_end, 50);

        let empty = work.join("empty.paf");
        fs::write(&empty, "# only a comment\n\n").unwrap();
        assert_eq!(
            read_paf(&empty, 0, false, &mut |_| {}).unwrap_err(),
            "No usable PAF records were found."
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn orders_chromosomes_and_builds_a_deterministic_palette() {
        assert_eq!(version_compare("chr1", "chr2"), Ordering::Less);
        assert_eq!(version_compare("chr2", "chr10"), Ordering::Less);
        assert_eq!(version_compare("chr1.2", "chr1.10"), Ordering::Greater);
        assert_eq!(version_compare("chrA", "chrB"), Ordering::Less);
        assert_eq!(version_compare("scaffold2", "chr10"), Ordering::Greater);
        assert_eq!(version_compare("chr1", "chr1"), Ordering::Equal);

        let lengths = vec![
            ("b".to_string(), 50),
            ("a".to_string(), 100),
            ("c".to_string(), 50),
        ];
        let by_length = ordered_lengths(&lengths, "Length");
        assert_eq!(
            by_length
                .iter()
                .map(|(name, _)| name.as_str())
                .collect::<Vec<_>>(),
            vec!["a", "b", "c"]
        );
        let by_name = ordered_lengths(&lengths, "NameVersion");
        assert_eq!(
            by_name
                .iter()
                .map(|(name, _)| name.as_str())
                .collect::<Vec<_>>(),
            vec!["a", "b", "c"]
        );

        let first = palette(4, 7);
        let second = palette(4, 7);
        assert_eq!(first, second);
        assert_eq!(first.len(), 4);
        assert_ne!(first, palette(4, 8));
        assert_ne!(first, palette(4, -1));
        assert_eq!(palette(0, -1).len(), 1);
    }

    #[test]
    fn renders_a_paf_dotplot_and_reports_stats() {
        let work = temp_dir("render");
        let path = work.join("align.paf");
        fs::write(
            &path,
            concat!(
                "q1\t100\t0\t60\t+\tt1\t150\t0\t60\t60\t60\t60\n",
                "q2\t80\t0\t40\t-\tt2\t120\t20\t60\t40\t40\t60\n",
                "q1\t100\t70\t90\t+\tt2\t120\t70\t90\t20\t20\t60\n"
            ),
        )
        .unwrap();
        let output = work.join("paf.png");
        let mut logs = Vec::new();
        let stats = paf_viz(
            &path,
            &output,
            0,
            900,
            "Target",
            false,
            true,
            "NameVersion",
            42,
            "PAF Viz",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.records, 3);
        assert_eq!(stats.queries, 2);
        assert_eq!(stats.targets, 2);
        assert_eq!(stats.out_path, output.display().to_string());
        assert_eq!(png_dimensions(&output), (900, 900));
        assert!(logs.contains(&"[PafViz] 3 alignment(s)".to_string()));
        assert!(logs.contains(&"[PafViz] 2 query / 2 target chromosome(s)".to_string()));
        assert!(logs.contains(&format!("[PafViz] Wrote {}", output.display())));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn reports_paf_errors() {
        let work = temp_dir("errors");
        let missing = work.join("missing.paf");
        let output = work.join("out.png");
        let mut log = |_message: &str| {};
        assert_eq!(
            paf_viz(
                &missing,
                &output,
                0,
                900,
                "Target",
                false,
                true,
                "NameVersion",
                -1,
                "PAF Viz",
                &mut log,
            )
            .unwrap_err(),
            format!("PAF file not found: {}", missing.display())
        );
        let empty = work.join("empty.paf");
        fs::write(&empty, "").unwrap();
        assert_eq!(
            paf_viz(
                &empty,
                &output,
                0,
                900,
                "Target",
                false,
                true,
                "NameVersion",
                -1,
                "PAF Viz",
                &mut log,
            )
            .unwrap_err(),
            "No usable PAF records were found."
        );
        let _ = fs::remove_dir_all(work);
    }
}
