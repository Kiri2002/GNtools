use std::collections::HashMap;
use std::path::Path;
use std::sync::mpsc;

use gtk::cairo::{Context, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::biosequence_common::{TextAlign, draw_text_baseline, measure_text, resolve_png_output};
use super::chromosome_common::{
    TextVertical, draw_polygon, draw_polyline, draw_text_rotated, hex_rgb, parse_color, read_text,
    save_png,
};
use super::python_numeric::parse_python_float;
use super::synteny_common::{csv_rgb, read_file_list};
use super::table_cast::py_splitlines;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[AdvancedCircos]";
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const BAR_FILL: (f64, f64, f64) = (222.0 / 255.0, 221.0 / 255.0, 218.0 / 255.0);
const BAR_EDGE: (f64, f64, f64) = (119.0 / 255.0, 118.0 / 255.0, 123.0 / 255.0);
const PALETTE: [u32; 16] = [
    0x1c71d8, 0xe01b24, 0x2ec27e, 0xe5a50a, 0x9141ac, 0x26a269, 0xc061cb, 0xf6d32d, 0xff7800,
    0x62a0ea, 0xa51d2d, 0x57e389, 0xed333b, 0x5e5c64, 0x986a44, 0x3584e4,
];
const VIRIDIS: [u32; 17] = [
    0x440154, 0x48186a, 0x472d7b, 0x424086, 0x3b528b, 0x33638d, 0x2c728e, 0x26828e, 0x21918c,
    0x1fa088, 0x28ae80, 0x3fbc73, 0x5ec962, 0x84d44b, 0xaddc30, 0xd8e219, 0xfde725,
];

#[derive(Debug, Clone)]
pub(crate) struct AdvancedCircosStats {
    pub(crate) out_path: String,
    pub(crate) chromosomes: usize,
    pub(crate) tracks: usize,
    pub(crate) features: usize,
    pub(crate) links: usize,
}

#[derive(Debug, Clone)]
struct Chromosome {
    name: String,
    length: i64,
}

#[derive(Debug, Clone)]
struct ValueRow {
    chromosome: String,
    start: i64,
    end: i64,
    value: f64,
}

#[derive(Debug, Clone)]
struct Feature {
    chromosome: String,
    name: String,
    start: i64,
    end: i64,
    color: Option<(f64, f64, f64)>,
}

#[derive(Debug, Clone)]
struct CircosLink {
    chr1: String,
    start1: i64,
    end1: i64,
    chr2: String,
    start2: i64,
    end2: i64,
    color: Option<(f64, f64, f64)>,
}

fn split_columns(line: &str) -> Vec<&str> {
    let columns: Vec<&str> = line.split('\t').collect();
    if columns.len() >= 2 {
        columns
    } else {
        line.split_whitespace().collect()
    }
}

fn read_chromosomes(path: &Path) -> Result<Vec<Chromosome>, String> {
    if !path.is_file() {
        return Err(format!("Chromosome file not found: {}", path.display()));
    }
    let content = read_text(path)?;
    let mut chromosomes = Vec::new();
    let mut seen = HashMap::new();
    for line in py_splitlines(&content) {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns = split_columns(&line);
        if columns.len() < 2 {
            continue;
        }
        let length_text = if columns.len() >= 3 {
            columns[2]
        } else {
            columns[1]
        };
        let Some(length) = parse_python_float(length_text).map(|value| value as i64) else {
            continue;
        };
        if length <= 0 {
            continue;
        }
        if seen.insert(columns[0].to_string(), ()).is_none() {
            chromosomes.push(Chromosome {
                name: columns[0].to_string(),
                length,
            });
        }
    }
    if chromosomes.is_empty() {
        return Err("No chromosome lengths found (need chromosome<TAB>length).".to_string());
    }
    Ok(chromosomes)
}

fn read_track(path: &str) -> Result<Vec<ValueRow>, String> {
    if !Path::new(path).is_file() {
        return Err(format!("Track file not found: {path}"));
    }
    let content = read_text(Path::new(path))?;
    let mut rows = Vec::new();
    for line in py_splitlines(&content) {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns = split_columns(&line);
        if columns.len() < 4 {
            continue;
        }
        let (Some(start), Some(end), Some(value)) = (
            parse_python_float(columns[1]),
            parse_python_float(columns[2]),
            parse_python_float(columns[3]),
        ) else {
            continue;
        };
        let mut start = start as i64;
        let mut end = end as i64;
        if end < start {
            std::mem::swap(&mut start, &mut end);
        }
        rows.push(ValueRow {
            chromosome: columns[0].to_string(),
            start,
            end,
            value,
        });
    }
    Ok(rows)
}

fn parse_optional_color(columns: &[&str]) -> Option<(f64, f64, f64)> {
    if columns.len() >= 7 {
        let values: Option<Vec<f64>> = columns[4..7]
            .iter()
            .map(|value| parse_python_float(value))
            .collect();
        if let Some(values) = values {
            if values.iter().all(|value| (0.0..=255.0).contains(value)) {
                return Some((values[0] / 255.0, values[1] / 255.0, values[2] / 255.0));
            }
        }
    }
    if columns.len() >= 5 {
        let text = columns[4].trim();
        if let Some(color) = parse_color(text) {
            return Some(color);
        }
        return csv_rgb(text);
    }
    None
}

fn read_features(path: &str) -> Result<Vec<Feature>, String> {
    if path.is_empty() {
        return Ok(Vec::new());
    }
    if !Path::new(path).is_file() {
        return Err(format!("Feature table not found: {path}"));
    }
    let content = read_text(Path::new(path))?;
    let mut features = Vec::new();
    for line in py_splitlines(&content) {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns = split_columns(&line);
        if columns.len() < 4 {
            continue;
        }
        let (Some(start), Some(end)) = (
            parse_python_float(columns[2]),
            parse_python_float(columns[3]),
        ) else {
            continue;
        };
        let mut start = start as i64;
        let mut end = end as i64;
        if end < start {
            std::mem::swap(&mut start, &mut end);
        }
        features.push(Feature {
            chromosome: columns[0].to_string(),
            name: columns[1].to_string(),
            start,
            end,
            color: parse_optional_color(&columns),
        });
    }
    Ok(features)
}

fn read_links(path: &str) -> Result<Vec<CircosLink>, String> {
    if path.is_empty() {
        return Ok(Vec::new());
    }
    if !Path::new(path).is_file() {
        return Err(format!("Link table not found: {path}"));
    }
    let content = read_text(Path::new(path))?;
    let mut links = Vec::new();
    for line in py_splitlines(&content) {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns = split_columns(&line);
        if columns.len() < 6 {
            continue;
        }
        let values = (
            parse_python_float(columns[1]),
            parse_python_float(columns[2]),
            parse_python_float(columns[4]),
            parse_python_float(columns[5]),
        );
        let (Some(start1), Some(end1), Some(start2), Some(end2)) = values else {
            continue;
        };
        links.push(CircosLink {
            chr1: columns[0].to_string(),
            start1: start1 as i64,
            end1: end1 as i64,
            chr2: columns[3].to_string(),
            start2: start2 as i64,
            end2: end2 as i64,
            color: parse_optional_color_from(&columns, 6),
        });
    }
    Ok(links)
}

fn parse_optional_color_from(columns: &[&str], start: usize) -> Option<(f64, f64, f64)> {
    if columns.len() >= start + 3 {
        let values: Option<Vec<f64>> = columns[start..start + 3]
            .iter()
            .map(|value| parse_python_float(value))
            .collect();
        if let Some(values) = values {
            if values.iter().all(|value| (0.0..=255.0).contains(value)) {
                return Some((values[0] / 255.0, values[1] / 255.0, values[2] / 255.0));
            }
        }
    }
    if columns.len() > start {
        let text = columns[start].trim();
        if let Some(color) = parse_color(text) {
            return Some(color);
        }
        return csv_rgb(text);
    }
    None
}

fn viridis_color(value: f64) -> (f64, f64, f64) {
    let position = value.clamp(0.0, 1.0) * (VIRIDIS.len() - 1) as f64;
    let index = position.floor() as usize;
    if index >= VIRIDIS.len() - 1 {
        return hex_rgb(*VIRIDIS.last().unwrap_or(&0));
    }
    let low = hex_rgb(VIRIDIS[index]);
    let high = hex_rgb(VIRIDIS[index + 1]);
    let fraction = position - index as f64;
    (
        low.0 + (high.0 - low.0) * fraction,
        low.1 + (high.1 - low.1) * fraction,
        low.2 + (high.2 - low.2) * fraction,
    )
}

fn draw_band(
    context: &Context,
    polar: &impl Fn(f64, f64) -> (f64, f64),
    start: f64,
    end: f64,
    inner: f64,
    outer: f64,
    fill: (f64, f64, f64),
    edge: Option<((f64, f64, f64), f64)>,
) {
    if end <= start {
        return;
    }
    let steps = (((end - start) / 0.02).ceil() as usize).max(2);
    let mut points = Vec::with_capacity((steps + 1) * 2);
    for index in 0..=steps {
        let angle = start + (end - start) * index as f64 / steps as f64;
        points.push(polar(angle, outer));
    }
    for index in (0..=steps).rev() {
        let angle = start + (end - start) * index as f64 / steps as f64;
        points.push(polar(angle, inner));
    }
    draw_polygon(context, &points);
    context.set_source_rgb(fill.0, fill.1, fill.2);
    if let Some((edge_color, width)) = edge {
        let _ = context.fill_preserve();
        context.set_source_rgb(edge_color.0, edge_color.1, edge_color.2);
        context.set_line_width(width);
        let _ = context.stroke();
    } else {
        let _ = context.fill();
    }
}

fn render_advanced_circos(
    chromosomes: &[Chromosome],
    tracks: &[Vec<ValueRow>],
    features: &[Feature],
    links: &[CircosLink],
    out_png: &Path,
    gap_degrees: f64,
    show_labels: bool,
    title: &str,
) -> Result<(), String> {
    let lengths: HashMap<&str, i64> = chromosomes
        .iter()
        .map(|chromosome| (chromosome.name.as_str(), chromosome.length))
        .collect();
    let total: f64 = chromosomes
        .iter()
        .map(|chromosome| chromosome.length as f64)
        .sum();
    let count = chromosomes.len();
    let gap = gap_degrees.max(0.0).to_radians();
    let available = 2.0 * std::f64::consts::PI - gap * count as f64;
    if available <= 0.0 {
        return Err("The gap is too large for the number of chromosomes.".to_string());
    }
    let mut angles: HashMap<&str, (f64, f64)> = HashMap::new();
    let mut cursor = std::f64::consts::FRAC_PI_2;
    for chromosome in chromosomes {
        let span = available * (chromosome.length as f64 / total);
        angles.insert(&chromosome.name, (cursor, cursor + span));
        cursor += span + gap;
    }

    let width = (7.6 * DPI).round() as i32;
    let height = (7.6 * DPI).round() as i32;
    let width_f = f64::from(width);
    let height_f = f64::from(height);
    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_size = 12.0 * PT_TO_PX;
    let title_metrics = (!title.is_empty()).then(|| measure_text(&scratch, title, title_size));
    drop(scratch);
    drop(scratch_surface);

    let figure_pad = 0.15 * DPI;
    let title_pad = 12.0 * PT_TO_PX;
    let top_margin = match &title_metrics {
        Some(metrics) => figure_pad + (-metrics.y_bearing) + title_pad,
        None => figure_pad,
    };
    let available_width = width_f - 2.0 * figure_pad;
    let available_height = height_f - top_margin - figure_pad;
    let side = available_width.min(available_height);
    let center_x = width_f / 2.0;
    let center_y = top_margin + available_height / 2.0;
    let scale = side / (2.0 * 1.25);
    let map = |x: f64, y: f64| (center_x + x * scale, center_y - y * scale);
    let polar = |angle: f64, radius: f64| map(radius * angle.cos(), radius * angle.sin());

    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    for chromosome in chromosomes {
        let Some((start, end)) = angles.get(chromosome.name.as_str()).copied() else {
            continue;
        };
        draw_band(
            &context,
            &polar,
            start,
            end,
            0.93,
            1.0,
            BAR_FILL,
            Some((BAR_EDGE, 0.8 * PT_TO_PX)),
        );
    }

    let position = |chromosome: &str, coordinate: i64| -> Option<f64> {
        let (start, end) = angles.get(chromosome).copied()?;
        let length = *lengths.get(chromosome)? as f64;
        let fraction = (coordinate as f64 / length).clamp(0.0, 1.0);
        Some(start + (end - start) * fraction)
    };

    let track_count = tracks.len();
    if track_count > 0 {
        let track_start = 0.86;
        let track_end = 0.52;
        let step = (track_start - track_end) / track_count as f64;
        let band = (step * 0.72).min(0.07);
        for (index, rows) in tracks.iter().enumerate() {
            let values: Vec<f64> = rows.iter().map(|row| row.value).collect();
            let minimum = values.iter().copied().fold(f64::INFINITY, f64::min);
            let maximum = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let span = if !minimum.is_finite() || (maximum - minimum).abs() < f64::EPSILON {
                1.0
            } else {
                maximum - minimum
            };
            let radius = track_start - step * (index as f64 + 0.5);
            let inner = radius - band / 2.0;
            let outer = radius + band / 2.0;
            for row in rows
                .iter()
                .filter(|row| angles.contains_key(row.chromosome.as_str()))
            {
                let (Some(start), Some(end)) = (
                    position(&row.chromosome, row.start),
                    position(&row.chromosome, row.end),
                ) else {
                    continue;
                };
                let color = viridis_color((row.value - minimum) / span);
                draw_band(&context, &polar, start, end, inner, outer, color, None);
            }
        }
    }

    for (index, feature) in features
        .iter()
        .filter(|feature| angles.contains_key(feature.chromosome.as_str()))
        .enumerate()
    {
        let (Some(start), Some(end)) = (
            position(&feature.chromosome, feature.start),
            position(&feature.chromosome, feature.end),
        ) else {
            continue;
        };
        let color = feature
            .color
            .unwrap_or_else(|| hex_rgb(PALETTE[index % PALETTE.len()]));
        draw_band(&context, &polar, start, end, 0.39, 0.45, color, None);
    }

    for (index, link) in links.iter().enumerate() {
        if !angles.contains_key(link.chr1.as_str()) || !angles.contains_key(link.chr2.as_str()) {
            continue;
        }
        let Some(a1) = position(&link.chr1, (link.start1 + link.end1) / 2) else {
            continue;
        };
        let Some(a2) = position(&link.chr2, (link.start2 + link.end2) / 2) else {
            continue;
        };
        let p1 = polar(a1, 0.37);
        let p2 = polar(a2, 0.37);
        let control = polar((a1 + a2) / 2.0, 0.04);
        let mut points = Vec::with_capacity(61);
        for step in 0..=60 {
            let t = step as f64 / 60.0;
            let x = (1.0 - t).powi(2) * p1.0 + 2.0 * (1.0 - t) * t * control.0 + t.powi(2) * p2.0;
            let y = (1.0 - t).powi(2) * p1.1 + 2.0 * (1.0 - t) * t * control.1 + t.powi(2) * p2.1;
            points.push((x, y));
        }
        let color = link
            .color
            .unwrap_or_else(|| hex_rgb(PALETTE[(index + 4) % PALETTE.len()]));
        context.set_source_rgba(color.0, color.1, color.2, 0.55);
        context.set_line_width(1.2 * PT_TO_PX);
        draw_polyline(&context, &points);
        let _ = context.stroke();
    }

    for (index, feature) in features
        .iter()
        .filter(|feature| angles.contains_key(feature.chromosome.as_str()))
        .enumerate()
    {
        if !show_labels {
            break;
        }
        let Some(angle) = position(&feature.chromosome, (feature.start + feature.end) / 2) else {
            continue;
        };
        let point = polar(angle, 0.34);
        let color = feature
            .color
            .unwrap_or_else(|| hex_rgb(PALETTE[index % PALETTE.len()]));
        draw_text_rotated(
            &context,
            &feature.name,
            point.0,
            point.1,
            4.5 * PT_TO_PX,
            color,
            90.0 - angle.to_degrees(),
            TextAlign::Center,
            TextVertical::Bottom,
            false,
        );
    }

    for chromosome in chromosomes {
        let Some((start, end)) = angles.get(chromosome.name.as_str()).copied() else {
            continue;
        };
        let point = polar((start + end) / 2.0, 1.07);
        draw_text_rotated(
            &context,
            &chromosome.name,
            point.0,
            point.1,
            7.0 * PT_TO_PX,
            BLACK,
            0.0,
            TextAlign::Center,
            TextVertical::Center,
            true,
        );
    }
    if let Some(metrics) = &title_metrics {
        draw_text_baseline(
            &context,
            title,
            center_x,
            top_margin - title_pad,
            title_size,
            BLACK,
            TextAlign::Center,
        );
        let _ = metrics;
    }
    save_png(&surface, out_png)
}

pub(crate) fn advanced_circos(
    chromosome_path: &Path,
    track_list_path: &str,
    track_text: &str,
    feature_path: &str,
    link_path: &str,
    out_png: &Path,
    gap_degrees: f64,
    show_labels: bool,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<AdvancedCircosStats, String> {
    let chromosomes = read_chromosomes(chromosome_path)?;
    let track_paths = read_file_list(track_list_path, track_text)?;
    let mut tracks = Vec::new();
    for track_path in &track_paths {
        tracks.push(read_track(track_path)?);
    }
    let features = read_features(feature_path)?;
    let links = read_links(link_path)?;
    render_advanced_circos(
        &chromosomes,
        &tracks,
        &features,
        &links,
        out_png,
        gap_degrees,
        show_labels,
        title,
    )?;
    log(&format!(
        "{PREFIX} {} chromosome(s), {} track(s), {} feature(s), {} link(s)",
        chromosomes.len(),
        tracks.len(),
        features.len(),
        links.len()
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(AdvancedCircosStats {
        out_path: out_png.display().to_string(),
        chromosomes: chromosomes.len(),
        tracks: tracks.len(),
        features: features.len(),
        links: links.len(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Advanced Circos page is missing widget #{name}"))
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
    let chr_entry = widget::<gtk::Entry>(builder, "chr_entry")?;
    let chr_btn = widget::<gtk::Button>(builder, "chr_btn")?;
    let track_entry = widget::<gtk::Entry>(builder, "track_entry")?;
    let track_btn = widget::<gtk::Button>(builder, "track_btn")?;
    let track_textview = widget::<gtk::TextView>(builder, "track_textview")?;
    let feature_entry = widget::<gtk::Entry>(builder, "feature_entry")?;
    let feature_btn = widget::<gtk::Button>(builder, "feature_btn")?;
    let link_entry = widget::<gtk::Entry>(builder, "link_entry")?;
    let link_btn = widget::<gtk::Button>(builder, "link_btn")?;
    let labels_check = widget::<gtk::CheckButton>(builder, "labels_check")?;
    let gap_spin = widget::<gtk::SpinButton>(builder, "gap_spin")?;
    let title_entry = widget::<gtk::Entry>(builder, "title_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &chr_btn,
        &chr_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Chromosome Length Table",
    );
    super::file_chooser::bind_entry_chooser(
        &track_btn,
        &track_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Track File List",
    );
    super::file_chooser::bind_entry_chooser(
        &feature_btn,
        &feature_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Feature Table",
    );
    super::file_chooser::bind_entry_chooser(
        &link_btn,
        &link_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Link Table",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Circos Plot PNG",
    );
    for entry in [
        &chr_entry,
        &track_entry,
        &feature_entry,
        &link_entry,
        &output_entry,
    ] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let chromosomes = chr_entry.text().trim().to_string();
        if chromosomes.is_empty() || !Path::new(&chromosomes).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a chromosome length table."),
            );
            return;
        }
        let track_list = track_entry.text().trim().to_string();
        if !track_list.is_empty() && !Path::new(&track_list).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: track list file not found."),
            );
            return;
        }
        let feature = feature_entry.text().trim().to_string();
        if !feature.is_empty() && !Path::new(&feature).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: feature table not found."),
            );
            return;
        }
        let link = link_entry.text().trim().to_string();
        if !link.is_empty() && !Path::new(&link).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: link table not found."),
            );
            return;
        }
        let output = resolve_png_output(
            Path::new(&chromosomes),
            &output_entry.text(),
            "AdvancedCircos.png",
        );
        let buffer = track_textview.buffer();
        let track_text = buffer
            .text(&buffer.start_iter(), &buffer.end_iter(), true)
            .to_string();
        let gap_degrees = gap_spin.value();
        let show_labels = labels_check.is_active();
        let title = title_entry.text().trim().to_string();
        append_log(
            &log_textview,
            &format!("{PREFIX} Drawing {chromosomes} ..."),
        );
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                advanced_circos(
                    Path::new(&chromosomes),
                    &track_list,
                    &track_text,
                    &feature,
                    &link,
                    &output,
                    gap_degrees,
                    show_labels,
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<AdvancedCircosStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Advanced Circos\nChromosomes: {}\nTracks: {}\nFeatures: {}\nLinks: {}\nOutput: {}\n",
                            stats.chromosomes,
                            stats.tracks,
                            stats.features,
                            stats.links,
                            stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Advanced Circos\n\nError:\n{error}\n"),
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
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-advanced-circos-{}-{}-{}",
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
    fn renders_tracks_features_and_links() {
        let work = temp_dir("render");
        let chromosomes = work.join("chromosomes.tsv");
        fs::write(&chromosomes, "chr1\t5000\nchr2\t3000\nchr3\t1500\n").unwrap();
        let track = work.join("track.tsv");
        fs::write(&track, "chr1\t100\t1000\t0.2\nchr2\t200\t600\t0.9\n").unwrap();
        let features = work.join("features.tsv");
        fs::write(
            &features,
            "chr1\tGeneA\t100\t500\t255,0,0\nchr2\tGeneB\t300\t700\t#00ff00\n",
        )
        .unwrap();
        let links = work.join("links.tsv");
        fs::write(&links, "chr1\t200\t400\tchr2\t800\t1200\t0,0,255\n").unwrap();
        let output = work.join("out.png");
        let mut logs = Vec::new();
        let stats = advanced_circos(
            &chromosomes,
            "",
            &track.to_string_lossy(),
            &features.to_string_lossy(),
            &links.to_string_lossy(),
            &output,
            2.0,
            true,
            "Advanced Circos",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.chromosomes, 3);
        assert_eq!(stats.tracks, 1);
        assert_eq!(stats.features, 2);
        assert_eq!(stats.links, 1);
        assert_eq!(png_dimensions(&output), (1140, 1140));
        assert!(logs.contains(
            &"[AdvancedCircos] 3 chromosome(s), 1 track(s), 2 feature(s), 1 link(s)".to_string()
        ));
        assert_eq!(
            advanced_circos(
                &work.join("missing.tsv"),
                "",
                "",
                "",
                "",
                &output,
                2.0,
                true,
                "Advanced Circos",
                &mut |_| {}
            )
            .unwrap_err(),
            format!(
                "Chromosome file not found: {}",
                work.join("missing.tsv").display()
            )
        );
        let _ = fs::remove_dir_all(work);
    }
}
