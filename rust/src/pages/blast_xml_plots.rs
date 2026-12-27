use std::cell::{Cell, RefCell};
use std::fs::{self, File};
use std::path::Path;
use std::process::{Command, Stdio};
use std::rc::Rc;

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface, PdfSurface, SvgSurface};
use gtk::prelude::*;

use super::RunState;
use super::blast_xml::{self, PlotHit, PlotHsp, PlotIteration};

const BACKEND_LABEL: &str = "BlastViz";
const DPI: f64 = 150.0;
const POINTS_PER_PIXEL: f64 = 72.0 / DPI;

#[derive(Debug, Clone, Default)]
#[allow(dead_code)]
pub(crate) struct PlotStats {
    pub out_path: String,
    pub hits: usize,
    pub hsps: usize,
    pub points: usize,
    pub query: String,
    pub outputs: Vec<String>,
    pub separate_dir: String,
    pub separate_count: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum PlotKind {
    Alignment,
    Dot,
    NcbiWeb,
    Pileup,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SeparateMode {
    Query,
    Pair,
    Subplot,
}

#[derive(Debug, Clone, Copy)]
struct PlotSpec {
    kind: PlotKind,
    tool_label: &'static str,
    output_tag: &'static str,
    separate_mode: SeparateMode,
}

fn spec_for_title(title: &str) -> Result<PlotSpec, String> {
    match title {
        "Alignment View" => Ok(PlotSpec {
            kind: PlotKind::Alignment,
            tool_label: "AlignmentView",
            output_tag: "_alignment",
            separate_mode: SeparateMode::Pair,
        }),
        "Dot-plot" => Ok(PlotSpec {
            kind: PlotKind::Dot,
            tool_label: "DotPlot",
            output_tag: "_plot",
            separate_mode: SeparateMode::Subplot,
        }),
        "Imitate NCBI-Web Plot" => Ok(PlotSpec {
            kind: PlotKind::NcbiWeb,
            tool_label: "ImitateNCBIWeb",
            output_tag: "_plot",
            separate_mode: SeparateMode::Query,
        }),
        "Pileup Graph" => Ok(PlotSpec {
            kind: PlotKind::Pileup,
            tool_label: "PileupGraph",
            output_tag: "_plot",
            separate_mode: SeparateMode::Query,
        }),
        _ => Err(format!("No BLASTXML Visualization spec for '{title}'")),
    }
}

fn widget<T: IsA<gtk::glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("BLASTXML Visualization page is missing widget #{name}"))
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

fn load_iterations(xml_path: &Path) -> Result<Vec<PlotIteration>, String> {
    if !xml_path.is_file() {
        return Err(format!(
            "BLAST XML file not found: {}",
            xml_path.to_string_lossy()
        ));
    }
    let bytes = fs::read(xml_path).map_err(|error| format!("Invalid BLAST XML: {error}"))?;
    let parsed = blast_xml::parse(&bytes).map_err(|error| format!("Invalid BLAST XML: {error}"))?;
    let iterations = parsed.plot_iterations();
    if iterations.is_empty() {
        return Err("The BLAST XML contains no Iteration records.".to_string());
    }
    Ok(iterations)
}

fn hit_label(hit: &PlotHit) -> String {
    let accession = hit.acc.trim();
    let definition = hit.def.trim();
    if accession.is_empty() || accession == "0" {
        if definition.is_empty() {
            "subject".to_string()
        } else {
            definition.to_string()
        }
    } else {
        format!("{accession} {definition}").trim().to_string()
    }
}

fn match_query<'a>(
    iterations: &'a [PlotIteration],
    query: Option<&str>,
) -> Result<&'a PlotIteration, String> {
    let query = query.unwrap_or("");
    if query.is_empty() {
        return iterations
            .first()
            .ok_or_else(|| "The BLAST XML contains no Iteration records.".to_string());
    }
    for iteration in iterations {
        if query == iteration.query_id {
            return Ok(iteration);
        }
        if query == iteration.query_def || iteration.query_def.contains(query) {
            return Ok(iteration);
        }
    }
    Err(format!("Query not found in the BLAST XML: {query}"))
}

fn match_hit<'a>(iteration: &'a PlotIteration, hit: Option<&str>) -> Result<&'a PlotHit, String> {
    let hits: Vec<&PlotHit> = iteration
        .hits
        .iter()
        .filter(|item| !item.hsps.is_empty())
        .collect();
    if hits.is_empty() {
        return Err("The selected query has no HSPs.".to_string());
    }
    let Some(hit) = hit.filter(|value| !value.is_empty()) else {
        return Ok(hits[0]);
    };
    for item in &hits {
        let label = hit_label(item);
        if (!item.id.is_empty() && hit == item.id) || hit == item.acc || label.contains(hit) {
            return Ok(item);
        }
    }
    Err(format!("Hit not found for the selected query: {hit}"))
}

fn select_hits<'a>(
    iteration: &'a PlotIteration,
    hit: Option<&str>,
    limit: i64,
) -> Result<Vec<&'a PlotHit>, String> {
    let hit = hit.filter(|value| !value.is_empty());
    let mut hits: Vec<&PlotHit> = if hit.is_some() {
        vec![match_hit(iteration, hit)?]
    } else {
        iteration
            .hits
            .iter()
            .filter(|item| !item.hsps.is_empty())
            .collect()
    };
    if limit > 0 {
        hits.truncate(limit as usize);
    }
    Ok(hits)
}

fn wrap_text(text: &str, width: usize) -> Vec<String> {
    let characters: Vec<char> = text.chars().collect();
    characters
        .chunks(width)
        .map(|chunk| chunk.iter().collect())
        .collect()
}

pub(crate) fn alignment_view(
    xml_path: &Path,
    out_text: &Path,
    query: Option<&str>,
    hit: Option<&str>,
    log: &mut dyn FnMut(&str),
    hits_per_query: i64,
    max_hsps_per_hit: i64,
) -> Result<PlotStats, String> {
    let iterations = load_iterations(xml_path)?;
    let iteration = match_query(&iterations, query)?;
    let chosen = match_hit(iteration, hit)?;
    let hit = hit.filter(|value| !value.is_empty());
    let mut hits: Vec<&PlotHit> = if hit.is_some() {
        vec![chosen]
    } else {
        iteration
            .hits
            .iter()
            .filter(|item| !item.hsps.is_empty())
            .collect()
    };
    if hits_per_query > 0 {
        hits.truncate(hits_per_query as usize);
    }
    let mut blocks: Vec<String> = Vec::new();
    for item in &hits {
        blocks.push(format!("Query: {}", iteration.query_def));
        blocks.push(format!("Subject: {}", hit_label(item)));
        blocks.push(String::new());
        let hsps: Vec<&PlotHsp> = if max_hsps_per_hit > 0 {
            item.hsps.iter().take(max_hsps_per_hit as usize).collect()
        } else {
            item.hsps.iter().collect()
        };
        for (index, hsp) in hsps.iter().enumerate() {
            blocks.push(format!(
                "HSP {}: query {}-{}, subject {}-{}, E-value {}, bit score {:.1}",
                index + 1,
                hsp.qstart,
                hsp.qend,
                hsp.sstart,
                hsp.send,
                hsp.evalue,
                hsp.bitscore
            ));
            let query_parts = wrap_text(&hsp.qseq, 60);
            let mid_parts = wrap_text(&hsp.midline, 60);
            let subject_parts = wrap_text(&hsp.hseq, 60);
            for index in 0..query_parts
                .len()
                .min(mid_parts.len())
                .min(subject_parts.len())
            {
                blocks.push(format!("Query  {}", query_parts[index]));
                blocks.push(format!("       {}", mid_parts[index]));
                blocks.push(format!("Sbjct  {}", subject_parts[index]));
                blocks.push(String::new());
            }
            blocks.push("-".repeat(70));
            blocks.push(String::new());
        }
    }
    let joined = blocks.join("\n");
    let trimmed = joined.trim_end_matches('\n');
    fs::write(out_text, format!("{trimmed}\n")).map_err(|error| error.to_string())?;
    log(&format!(
        "[{BACKEND_LABEL}] Alignment view written for {} hit(s).",
        hits.len()
    ));
    Ok(PlotStats {
        out_path: out_text.to_string_lossy().into_owned(),
        hits: hits.len(),
        query: iteration.query_def.clone(),
        ..PlotStats::default()
    })
}

fn plot_path_text(path: &Path) -> String {
    path.to_string_lossy().into_owned()
}

pub(crate) fn alignment_plot(
    xml_path: &Path,
    out_path: &Path,
    query: Option<&str>,
    hit: Option<&str>,
    log: &mut dyn FnMut(&str),
    hits_per_query: i64,
    max_hsps_per_hit: i64,
) -> Result<PlotStats, String> {
    let iterations = load_iterations(xml_path)?;
    let iteration = match_query(&iterations, query)?;
    let selected = select_hits(iteration, hit, hits_per_query)?;
    let mut panels: Vec<(&PlotHit, Vec<&PlotHsp>)> = Vec::new();
    for item in selected {
        let mut hsps: Vec<&PlotHsp> = item.hsps.iter().collect();
        if max_hsps_per_hit > 0 {
            hsps.truncate(max_hsps_per_hit as usize);
        }
        if !hsps.is_empty() {
            panels.push((item, hsps));
        }
    }
    if panels.is_empty() {
        return Err("No HSPs to draw for the selected query.".to_string());
    }
    let mut query_len = iteration.query_len.max(0);
    for (_item, hsps) in &panels {
        for hsp in hsps {
            query_len = query_len.max(hsp.qstart.abs()).max(hsp.qend.abs());
        }
    }
    if query_len == 0 {
        query_len = 1;
    }
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    let mut total_hsps = 0usize;
    for (_item, hsps) in &panels {
        for hsp in hsps {
            low = low.min(hsp.bitscore);
            high = high.max(hsp.bitscore);
            total_hsps += 1;
        }
    }
    if low == high {
        low -= 1.0;
        high += 1.0;
    }
    let width = 11.0 * DPI;
    let height = 1.8f64.max(1.8 * panels.len() as f64) * DPI;
    render_figure(out_path, width, height, |context| {
        paint_alignment(
            context, width, height, &iteration, &panels, query_len, low, high,
        );
        Ok(())
    })?;
    log(&format!(
        "[{BACKEND_LABEL}] Alignment figure written for {} hit(s) and {} HSP(s): {}",
        panels.len(),
        total_hsps,
        plot_path_text(out_path)
    ));
    Ok(PlotStats {
        out_path: plot_path_text(out_path),
        hits: panels.len(),
        hsps: total_hsps,
        query: iteration.query_def.clone(),
        ..PlotStats::default()
    })
}

pub(crate) fn dot_plot(
    xml_path: &Path,
    out_path: &Path,
    query: Option<&str>,
    hit: Option<&str>,
    log: &mut dyn FnMut(&str),
    hits_per_query: i64,
) -> Result<PlotStats, String> {
    let iterations = load_iterations(xml_path)?;
    let iteration = match_query(&iterations, query)?;
    let selected = select_hits(iteration, hit, hits_per_query)?;
    let mut panels: Vec<(&PlotHit, Vec<(i64, i64)>)> = Vec::new();
    for item in selected {
        let mut points: Vec<(i64, i64)> = Vec::new();
        for hsp in &item.hsps {
            if hsp.midline.is_empty() {
                continue;
            }
            let q_dir = if hsp.qframe >= 0 { 1 } else { -1 };
            let s_dir = if hsp.sframe >= 0 { 1 } else { -1 };
            for (offset, character) in hsp.midline.chars().enumerate() {
                if character == ' ' {
                    continue;
                }
                let offset = offset as i64;
                points.push((hsp.qstart + q_dir * offset, hsp.sstart + s_dir * offset));
            }
        }
        if !points.is_empty() {
            panels.push((item, points));
        }
    }
    if panels.is_empty() {
        return Err("No aligned positions to draw for the selected query.".to_string());
    }
    let mut query_len = iteration.query_len.max(0);
    for (_item, points) in &panels {
        for point in points {
            query_len = query_len.max(point.0);
        }
    }
    if query_len == 0 {
        query_len = 1;
    }
    let total_points: usize = panels.iter().map(|(_item, points)| points.len()).sum();
    let width = 6.5 * DPI;
    let height = 4.5f64.max(4.5 * panels.len() as f64) * DPI;
    render_figure(out_path, width, height, |context| {
        paint_dot_plot(context, width, height, &iteration, &panels, query_len);
        Ok(())
    })?;
    log(&format!(
        "[{BACKEND_LABEL}] Dot-plot written for {} hit(s), {} points: {}",
        panels.len(),
        total_points,
        plot_path_text(out_path)
    ));
    Ok(PlotStats {
        out_path: plot_path_text(out_path),
        hits: panels.len(),
        points: total_points,
        query: iteration.query_def.clone(),
        ..PlotStats::default()
    })
}

pub(crate) fn ncbi_web_plot(
    xml_path: &Path,
    out_path: &Path,
    query: Option<&str>,
    hit: Option<&str>,
    log: &mut dyn FnMut(&str),
    max_hits: i64,
) -> Result<PlotStats, String> {
    let iterations = load_iterations(xml_path)?;
    let iteration = match_query(&iterations, query)?;
    let mut hits = select_hits(iteration, hit, 0)?;
    if max_hits > 0 {
        hits.truncate(max_hits as usize);
    }
    if hits.is_empty() {
        return Err("The selected query has no HSPs to plot.".to_string());
    }
    let query_len = ncbi_query_len(iteration, &hits);
    let width = 10.0 * DPI;
    let height = 0.45f64.max(0.45 * hits.len() as f64 + 1.2) * DPI;
    render_figure(out_path, width, height, |context| {
        paint_ncbi_web(context, width, height, &iteration, &hits, query_len);
        Ok(())
    })?;
    log(&format!(
        "[{BACKEND_LABEL}] Alignment summary written: {}",
        plot_path_text(out_path)
    ));
    Ok(PlotStats {
        out_path: plot_path_text(out_path),
        hits: hits.len(),
        query: iteration.query_def.clone(),
        ..PlotStats::default()
    })
}

fn ncbi_query_len(iteration: &PlotIteration, hits: &[&PlotHit]) -> i64 {
    if iteration.query_len != 0 {
        return iteration.query_len;
    }
    let mut maximum: Option<i64> = None;
    for item in hits {
        for hsp in &item.hsps {
            maximum = Some(maximum.map_or(hsp.qend, |value| value.max(hsp.qend)));
        }
    }
    maximum.unwrap_or(1)
}

pub(crate) fn pileup_plot(
    xml_path: &Path,
    out_path: &Path,
    query: Option<&str>,
    hit: Option<&str>,
    log: &mut dyn FnMut(&str),
    max_hits: i64,
    hits_per_query: Option<i64>,
) -> Result<PlotStats, String> {
    let iterations = load_iterations(xml_path)?;
    let iteration = match_query(&iterations, query)?;
    let mut hits = select_hits(iteration, hit, 0)?;
    let limit = hits_per_query.unwrap_or(max_hits);
    if limit > 0 {
        hits.truncate(limit as usize);
    }
    if hits.is_empty() {
        return Err("The selected query has no HSPs to plot.".to_string());
    }
    let query_len = ncbi_query_len(iteration, &hits);
    let mut rows: Vec<Vec<(i64, i64)>> = Vec::new();
    for item in &hits {
        let mut intervals: Vec<(i64, i64)> = Vec::new();
        for hsp in &item.hsps {
            let mut start = hsp.qstart.min(hsp.qend);
            let mut end = hsp.qstart.max(hsp.qend);
            start = start.max(1);
            end = end.min(query_len);
            if end >= start {
                intervals.push((start, end));
            }
        }
        if intervals.is_empty() {
            continue;
        }
        intervals.sort();
        let mut merged: Vec<(i64, i64)> = Vec::new();
        for (start, end) in intervals {
            if let Some(last) = merged.last_mut() {
                if start <= last.1 + 1 {
                    last.1 = last.1.max(end);
                    continue;
                }
            }
            merged.push((start, end));
        }
        rows.push(merged);
    }
    if rows.is_empty() {
        return Err("No HSP intervals to draw for the selected query.".to_string());
    }
    let target_count = rows.len();
    let width = 10.0 * DPI;
    let height = 3.6f64.max(0.42 * target_count as f64 + 1.7) * DPI;
    render_figure(out_path, width, height, |context| {
        paint_pileup(context, width, height, &iteration, &rows, query_len);
        Ok(())
    })?;
    log(&format!(
        "[{BACKEND_LABEL}] Pileup graph written for {} hit(s): {}",
        target_count,
        plot_path_text(out_path)
    ));
    Ok(PlotStats {
        out_path: plot_path_text(out_path),
        hits: target_count,
        query: iteration.query_def.clone(),
        ..PlotStats::default()
    })
}

fn render_figure<F>(path: &Path, width: f64, height: f64, draw: F) -> Result<(), String>
where
    F: FnOnce(&Context) -> Result<(), String>,
{
    let extension = path
        .extension()
        .map(|value| value.to_string_lossy().to_ascii_lowercase())
        .unwrap_or_default();
    match extension.as_str() {
        "png" => {
            let surface =
                ImageSurface::create(Format::ARgb32, width.round() as i32, height.round() as i32)
                    .map_err(|error| error.to_string())?;
            let context = Context::new(&surface).map_err(|error| error.to_string())?;
            draw(&context)?;
            drop(context);
            surface.flush();
            let mut file = File::create(path).map_err(|error| error.to_string())?;
            surface
                .write_to_png(&mut file)
                .map_err(|error| error.to_string())
        }
        "svg" => {
            let surface = SvgSurface::new(
                width * POINTS_PER_PIXEL,
                height * POINTS_PER_PIXEL,
                Some(path),
            )
            .map_err(|error| error.to_string())?;
            let context = Context::new(&surface).map_err(|error| error.to_string())?;
            context.scale(POINTS_PER_PIXEL, POINTS_PER_PIXEL);
            draw(&context)?;
            drop(context);
            surface.finish();
            Ok(())
        }
        "pdf" => {
            let surface =
                PdfSurface::new(width * POINTS_PER_PIXEL, height * POINTS_PER_PIXEL, path)
                    .map_err(|error| error.to_string())?;
            let context = Context::new(&surface).map_err(|error| error.to_string())?;
            context.scale(POINTS_PER_PIXEL, POINTS_PER_PIXEL);
            draw(&context)?;
            drop(context);
            surface.finish();
            Ok(())
        }
        _ => Err(format!(
            "Unsupported output image extension: {}",
            path.to_string_lossy()
        )),
    }
}

#[derive(Clone, Copy)]
enum TextAlign {
    Left,
    Center,
    Right,
}

const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const DIM_GRAY: (f64, f64, f64) = (0.33, 0.33, 0.33);

fn white_background(context: &Context) {
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();
}

fn draw_text(
    context: &Context,
    value: &str,
    x: f64,
    y: f64,
    size: f64,
    align: TextAlign,
    color: (f64, f64, f64),
) {
    let _ = context.save();
    context.select_font_face("Sans", FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let advance = context
        .text_extents(value)
        .map(|extents| extents.x_advance())
        .unwrap_or(0.0);
    let start = match align {
        TextAlign::Left => x,
        TextAlign::Center => x - advance / 2.0,
        TextAlign::Right => x - advance,
    };
    context.move_to(start, y);
    let _ = context.show_text(value);
    let _ = context.restore();
}

fn draw_rotated_text(
    context: &Context,
    value: &str,
    center_x: f64,
    center_y: f64,
    size: f64,
    color: (f64, f64, f64),
) {
    let _ = context.save();
    context.translate(center_x, center_y);
    context.rotate(-std::f64::consts::FRAC_PI_2);
    draw_text(context, value, 0.0, 0.0, size, TextAlign::Center, color);
    let _ = context.restore();
}

fn fill_rect(
    context: &Context,
    x: f64,
    y: f64,
    width: f64,
    height: f64,
    red: f64,
    green: f64,
    blue: f64,
    alpha: f64,
) {
    context.new_path();
    context.rectangle(x, y, width, height);
    context.set_source_rgba(red, green, blue, alpha);
    let _ = context.fill();
}

fn fill_stroke_rect(
    context: &Context,
    x: f64,
    y: f64,
    width: f64,
    height: f64,
    fill: (f64, f64, f64, f64),
    stroke: (f64, f64, f64),
    line_width: f64,
) {
    context.new_path();
    context.rectangle(x, y, width, height);
    context.set_source_rgba(fill.0, fill.1, fill.2, fill.3);
    let _ = context.fill_preserve();
    context.set_source_rgb(stroke.0, stroke.1, stroke.2);
    context.set_line_width(line_width);
    let _ = context.stroke();
}

fn stroke_rect(
    context: &Context,
    x: f64,
    y: f64,
    width: f64,
    height: f64,
    color: (f64, f64, f64),
    line_width: f64,
) {
    context.new_path();
    context.rectangle(x, y, width, height);
    context.set_source_rgb(color.0, color.1, color.2);
    context.set_line_width(line_width);
    let _ = context.stroke();
}

fn draw_line(
    context: &Context,
    x1: f64,
    y1: f64,
    x2: f64,
    y2: f64,
    color: (f64, f64, f64),
    alpha: f64,
    line_width: f64,
) {
    context.new_path();
    context.move_to(x1, y1);
    context.line_to(x2, y2);
    context.set_source_rgba(color.0, color.1, color.2, alpha);
    context.set_line_width(line_width);
    let _ = context.stroke();
}

fn shorten(text: &str, width: usize) -> String {
    let collapsed = text.split_whitespace().collect::<Vec<_>>().join(" ");
    if collapsed.chars().count() <= width {
        return collapsed;
    }
    let limit = width.saturating_sub(1);
    let mut shortened: String = collapsed.chars().take(limit).collect();
    shortened = shortened.trim_end().to_string();
    shortened.push('…');
    shortened
}

fn tick_text(value: f64) -> String {
    if (value - value.round()).abs() < 1e-9 {
        format!("{}", value.round() as i64)
    } else {
        format!("{value:.1}")
    }
}

fn axis_ticks(maximum: f64, count: usize) -> Vec<f64> {
    (0..=count)
        .map(|index| maximum * index as f64 / count as f64)
        .collect()
}

fn paint_alignment(
    context: &Context,
    width: f64,
    height: f64,
    iteration: &PlotIteration,
    panels: &[(&PlotHit, Vec<&PlotHsp>)],
    query_len: i64,
    low: f64,
    high: f64,
) {
    white_background(context);
    let left = 90.0;
    let right = 290.0;
    let top = 28.0;
    let bottom = 28.0;
    let plot_width = width - left - right;
    let panel_height = (height - top - bottom) / panels.len() as f64;
    let query_scale = 100.0 / query_len as f64;
    for (panel_index, (item, hsps)) in panels.iter().enumerate() {
        let panel_top = top + panel_index as f64 * panel_height;
        let data_top = panel_top + 52.0;
        let data_bottom = panel_top + panel_height - 6.0;
        let data_height = (data_bottom - data_top).max(20.0);
        let query_top = data_top + 0.18 * data_height;
        let query_bottom = query_top + 0.10 * data_height;
        let subject_top = data_top + 0.72 * data_height;
        let subject_bottom = subject_top + 0.10 * data_height;
        fill_stroke_rect(
            context,
            left,
            query_top,
            plot_width,
            query_bottom - query_top,
            (0.933, 0.933, 0.933, 1.0),
            (0.13, 0.13, 0.13),
            1.7,
        );
        fill_stroke_rect(
            context,
            left,
            subject_top,
            plot_width,
            subject_bottom - subject_top,
            (0.933, 0.933, 0.933, 1.0),
            (0.13, 0.13, 0.13),
            1.7,
        );
        let mut subject_len = item.len.max(0);
        for hsp in hsps {
            subject_len = subject_len.max(hsp.sstart.abs()).max(hsp.send.abs());
        }
        if subject_len == 0 {
            subject_len = 1;
        }
        let subject_scale = 100.0 / subject_len as f64;
        for hsp in hsps {
            let normalized = ((hsp.bitscore - low) / (high - low)).clamp(0.0, 1.0);
            let gray = 1.0 - normalized;
            let q1 = left + hsp.qstart as f64 * query_scale / 100.0 * plot_width;
            let q2 = left + hsp.qend as f64 * query_scale / 100.0 * plot_width;
            let s1 = left + hsp.sstart as f64 * subject_scale / 100.0 * plot_width;
            let s2 = left + hsp.send as f64 * subject_scale / 100.0 * plot_width;
            context.new_path();
            context.move_to(q1, query_bottom);
            context.line_to(q2, query_bottom);
            context.line_to(s2, subject_top);
            context.line_to(s1, subject_top);
            context.close_path();
            context.set_source_rgba(gray, gray, gray, 0.38);
            let _ = context.fill_preserve();
            context.set_source_rgb(0.33, 0.33, 0.33);
            context.set_line_width(1.35);
            let _ = context.stroke();

            let query_x = q1.min(q2);
            let subject_x = s1.min(s2);
            fill_stroke_rect(
                context,
                query_x,
                query_top,
                (q2 - q1).abs(),
                query_bottom - query_top,
                (gray, gray, gray, 0.85),
                (0.2, 0.2, 0.2),
                1.35,
            );
            fill_stroke_rect(
                context,
                subject_x,
                subject_top,
                (s2 - s1).abs(),
                subject_bottom - subject_top,
                (gray, gray, gray, 0.85),
                (0.2, 0.2, 0.2),
                1.35,
            );
        }
        draw_text(
            context,
            &format!("Hit {}", panel_index + 1),
            left,
            panel_top + 20.0,
            18.75,
            TextAlign::Left,
            BLACK,
        );
        draw_text(
            context,
            &format!(
                "Query: {} ({})",
                shorten(&iteration.query_def, 95),
                query_len
            ),
            left,
            panel_top + 40.0,
            18.75,
            TextAlign::Left,
            BLACK,
        );
        draw_text(
            context,
            &format!("{} HSP(s)", hsps.len()),
            left + plot_width,
            panel_top + 40.0,
            16.67,
            TextAlign::Right,
            DIM_GRAY,
        );
        draw_text(
            context,
            &format!(
                "Subject: {} ({})",
                shorten(&hit_label(item), 95),
                subject_len
            ),
            left,
            subject_bottom + 22.0,
            18.75,
            TextAlign::Left,
            BLACK,
        );
    }
    let colorbar_x = width - 125.0;
    let colorbar_width = 26.0;
    let colorbar_top = top + 10.0;
    let colorbar_bottom = height - bottom - 10.0;
    let colorbar_height = colorbar_bottom - colorbar_top;
    let steps = 100;
    for index in 0..steps {
        let fraction = index as f64 / (steps - 1) as f64;
        let gray = 1.0 - fraction;
        let y_top = colorbar_bottom - (index as f64 / steps as f64) * colorbar_height;
        let segment_height = colorbar_height / steps as f64;
        fill_rect(
            context,
            colorbar_x,
            y_top - segment_height,
            colorbar_width,
            segment_height,
            gray,
            gray,
            gray,
            1.0,
        );
    }
    stroke_rect(
        context,
        colorbar_x,
        colorbar_top,
        colorbar_width,
        colorbar_height,
        (0.2, 0.2, 0.2),
        1.0,
    );
    draw_rotated_text(
        context,
        "Bit score (darker = higher)",
        colorbar_x + 80.0,
        colorbar_top + colorbar_height / 2.0,
        18.75,
        BLACK,
    );
}

fn paint_dot_plot(
    context: &Context,
    width: f64,
    height: f64,
    iteration: &PlotIteration,
    panels: &[(&PlotHit, Vec<(i64, i64)>)],
    query_len: i64,
) {
    white_background(context);
    let left = 135.0;
    let right = 40.0;
    let top = 36.0;
    let bottom = 40.0;
    let plot_width = width - left - right;
    let panel_outer = (height - top - bottom) / panels.len() as f64;
    for (panel_index, (item, points)) in panels.iter().enumerate() {
        let region_top = top + panel_index as f64 * panel_outer;
        let region_bottom = region_top + panel_outer;
        let axes_top = region_top + 42.0;
        let axes_bottom = region_bottom - 80.0;
        let axes_height = axes_bottom - axes_top;
        let mut subject_len = item.len.max(0);
        for point in points {
            subject_len = subject_len.max(point.1);
        }
        if subject_len == 0 {
            subject_len = 1;
        }
        let x_max = query_len as f64 * 1.02;
        let y_max = subject_len as f64 * 1.02;
        let map_x = |value: f64| left + (value / x_max) * plot_width;
        let map_y = |value: f64| axes_bottom - (value / y_max) * axes_height;
        for tick in axis_ticks(query_len as f64, 4) {
            let x = map_x(tick);
            draw_line(context, x, axes_top, x, axes_bottom, DIM_GRAY, 0.3, 1.0);
            draw_text(
                context,
                &tick_text(tick),
                x,
                axes_bottom + 24.0,
                14.0,
                TextAlign::Center,
                BLACK,
            );
        }
        for tick in axis_ticks(subject_len as f64, 4) {
            let y = map_y(tick);
            draw_line(context, left, y, left + plot_width, y, DIM_GRAY, 0.3, 1.0);
            draw_text(
                context,
                &tick_text(tick),
                left - 10.0,
                y + 5.0,
                14.0,
                TextAlign::Right,
                BLACK,
            );
        }
        stroke_rect(
            context,
            left,
            axes_top,
            plot_width,
            axes_height,
            DIM_GRAY,
            1.0,
        );
        for (x, y) in points {
            context.new_path();
            context.arc(
                map_x(*x as f64),
                map_y(*y as f64),
                2.0,
                0.0,
                std::f64::consts::TAU,
            );
            context.set_source_rgb(0.067, 0.067, 0.067);
            let _ = context.fill();
        }
        draw_text(
            context,
            &format!(
                "Hit {} — {} aligned point(s)",
                panel_index + 1,
                points.len()
            ),
            left + plot_width / 2.0,
            region_top + 26.0,
            20.0,
            TextAlign::Center,
            BLACK,
        );
        draw_text(
            context,
            &format!("Query: {} (bp)", iteration.query_def),
            left + plot_width / 2.0,
            region_bottom - 28.0,
            20.0,
            TextAlign::Center,
            BLACK,
        );
        draw_rotated_text(
            context,
            &format!("Subject: {}", shorten(&hit_label(item), 70)),
            left - 85.0,
            axes_top + axes_height / 2.0,
            20.0,
            BLACK,
        );
    }
}

fn paint_ncbi_web(
    context: &Context,
    width: f64,
    height: f64,
    iteration: &PlotIteration,
    hits: &[&PlotHit],
    query_len: i64,
) {
    white_background(context);
    let left = 190.0;
    let right = 60.0;
    let top = 150.0;
    let bottom = 80.0;
    let plot_width = width - left - right;
    let plot_height = height - top - bottom;
    let x_max = query_len as f64 * 1.02;
    let y_min = -1.0;
    let y_max = hits.len() as f64 + 0.5;
    let map_x = |value: f64| left + (value / x_max) * plot_width;
    let map_y = |value: f64| top + ((value - y_min) / (y_max - y_min)) * plot_height;

    draw_text(
        context,
        "BLAST alignment summary",
        width / 2.0,
        32.0,
        20.0,
        TextAlign::Center,
        BLACK,
    );
    draw_text(
        context,
        &format!("Query position: {} (bp)", iteration.query_def),
        width / 2.0,
        66.0,
        20.0,
        TextAlign::Center,
        BLACK,
    );
    for tick in axis_ticks(query_len as f64, 4) {
        let x = map_x(tick);
        draw_line(context, x, top, x, top + plot_height, DIM_GRAY, 0.3, 1.0);
        draw_line(context, x, top - 7.0, x, top, BLACK, 1.0, 1.0);
        draw_text(
            context,
            &tick_text(tick),
            x,
            top - 15.0,
            14.0,
            TextAlign::Center,
            BLACK,
        );
    }
    for (row, item) in hits.iter().enumerate() {
        let y = row as f64 + 0.2;
        for hsp in &item.hsps {
            let start = hsp.qstart.min(hsp.qend) as f64;
            let end = hsp.qstart.max(hsp.qend) as f64;
            let bar_width = (end - start).max(1.0);
            let color = if hsp.pident >= 90.0 {
                (0.839, 0.153, 0.157)
            } else {
                (0.122, 0.467, 0.706)
            };
            let x = map_x(start);
            let y_top = map_y(y);
            let y_bottom = map_y(y + 0.55);
            fill_stroke_rect(
                context,
                x,
                y_top,
                (bar_width / x_max) * plot_width,
                y_bottom - y_top,
                (color.0, color.1, color.2, 1.0),
                BLACK,
                0.8,
            );
        }
        let label_source = if item.acc.is_empty() {
            &item.def
        } else {
            &item.acc
        };
        let label: String = label_source.chars().take(28).collect();
        draw_text(
            context,
            &label,
            left - 12.0,
            map_y(row as f64 + 0.5) + 5.0,
            14.58,
            TextAlign::Right,
            BLACK,
        );
    }
    stroke_rect(
        context,
        left,
        top,
        plot_width,
        plot_height,
        (0.0, 0.0, 0.0),
        1.0,
    );
}

fn paint_pileup(
    context: &Context,
    width: f64,
    height: f64,
    iteration: &PlotIteration,
    rows: &[Vec<(i64, i64)>],
    query_len: i64,
) {
    white_background(context);
    let left = 130.0;
    let right = 50.0;
    let top = 150.0;
    let bottom = 80.0;
    let plot_width = width - left - right;
    let plot_height = height - top - bottom;
    let target_count = rows.len();
    let x_min = 1.0;
    let x_max = query_len as f64 + 1.0;
    let y_min = -1.7;
    let y_max = target_count as f64 + 0.7;
    let map_x = |value: f64| left + ((value - x_min) / (x_max - x_min)) * plot_width;
    let map_y = |value: f64| top + ((value - y_min) / (y_max - y_min)) * plot_height;

    draw_text(
        context,
        &format!("Pileup graph — {target_count} hit(s)"),
        width / 2.0,
        32.0,
        20.0,
        TextAlign::Center,
        BLACK,
    );
    draw_text(
        context,
        &format!("Query position: {} (bp)", iteration.query_def),
        width / 2.0,
        66.0,
        20.0,
        TextAlign::Center,
        BLACK,
    );
    for tick in axis_ticks(query_len as f64, 4) {
        let value = 1.0 + tick;
        let x = map_x(value);
        draw_line(context, x, top, x, top + plot_height, DIM_GRAY, 0.3, 1.0);
        draw_line(context, x, top - 7.0, x, top, BLACK, 1.0, 1.0);
        draw_text(
            context,
            &tick_text(value),
            x,
            top - 15.0,
            14.0,
            TextAlign::Center,
            BLACK,
        );
    }
    let query_top = map_y(-0.32);
    let query_bottom = map_y(0.32);
    fill_stroke_rect(
        context,
        map_x(1.0),
        query_top,
        plot_width,
        query_bottom - query_top,
        (0.298, 0.471, 0.659, 1.0),
        (0.122, 0.306, 0.475),
        1.0,
    );
    for (index, intervals) in rows.iter().enumerate() {
        let row = index as f64 + 1.0;
        let top_y = map_y(row - 0.3);
        let bottom_y = map_y(row + 0.3);
        for (start, end) in intervals {
            let x1 = map_x(*start as f64);
            let x2 = map_x(*end as f64);
            fill_stroke_rect(
                context,
                x1,
                top_y,
                (x2 - x1).max(0.8),
                bottom_y - top_y,
                (0.541, 0.541, 0.541, 1.0),
                (0.333, 0.333, 0.333),
                1.0,
            );
        }
    }
    for row in 0..=target_count {
        let label = if row == 0 {
            "Query".to_string()
        } else {
            row.to_string()
        };
        draw_text(
            context,
            &label,
            left - 12.0,
            map_y(row as f64) + 5.0,
            16.0,
            TextAlign::Right,
            BLACK,
        );
    }
    draw_rotated_text(
        context,
        "Target (top = 1)",
        left - 80.0,
        top + plot_height / 2.0,
        20.0,
        BLACK,
    );
    stroke_rect(
        context,
        left,
        top,
        plot_width,
        plot_height,
        (0.0, 0.0, 0.0),
        1.0,
    );
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SuffixState {
    Empty,
    None,
    Directory,
    Png,
    Svg,
    Pdf,
    Unsupported,
}

#[derive(Debug, Clone)]
struct SplitOutput {
    base: String,
    suffix: String,
    state: SuffixState,
}

fn expanduser(text: &str) -> String {
    if text == "~" {
        return std::env::var("HOME").unwrap_or_else(|_| text.to_string());
    }
    if let Some(rest) = text.strip_prefix("~/") {
        if let Ok(home) = std::env::var("HOME") {
            return format!("{home}/{rest}");
        }
    }
    text.to_string()
}

fn split_extension(text: &str) -> (String, String) {
    let separator = text.rfind('/');
    let basename_start = separator.map_or(0, |index| index + 1);
    let Some(dot_offset) = text[basename_start..].rfind('.') else {
        return (text.to_string(), String::new());
    };
    let dot = basename_start + dot_offset;
    if dot <= basename_start {
        return (text.to_string(), String::new());
    }
    if text[basename_start..dot]
        .chars()
        .all(|character| character == '.')
    {
        return (text.to_string(), String::new());
    }
    (text[..dot].to_string(), text[dot..].to_string())
}

fn split_output_text(text: &str, auto_base: &str) -> SplitOutput {
    let text = text.trim();
    if text.is_empty() {
        return SplitOutput {
            base: String::new(),
            suffix: String::new(),
            state: SuffixState::Empty,
        };
    }
    if !auto_base.is_empty() && text == auto_base {
        return SplitOutput {
            base: text.to_string(),
            suffix: String::new(),
            state: SuffixState::None,
        };
    }
    let expanded = expanduser(text);
    if Path::new(&expanded).is_dir() {
        return SplitOutput {
            base: expanded,
            suffix: String::new(),
            state: SuffixState::Directory,
        };
    }
    let (base, extension) = split_extension(text);
    if !extension.is_empty() {
        let lower = extension.to_ascii_lowercase();
        return match lower.as_str() {
            ".png" => SplitOutput {
                base,
                suffix: extension,
                state: SuffixState::Png,
            },
            ".svg" => SplitOutput {
                base,
                suffix: extension,
                state: SuffixState::Svg,
            },
            ".pdf" => SplitOutput {
                base,
                suffix: extension,
                state: SuffixState::Pdf,
            },
            _ => SplitOutput {
                base: text.to_string(),
                suffix: extension,
                state: SuffixState::Unsupported,
            },
        };
    }
    SplitOutput {
        base: text.to_string(),
        suffix: String::new(),
        state: SuffixState::None,
    }
}

fn dirname_python(text: &str) -> String {
    match text.rfind('/') {
        Some(0) => "/".to_string(),
        Some(index) => text[..index].to_string(),
        None => String::new(),
    }
}

fn basename_python(text: &str) -> &str {
    match text.rfind('/') {
        Some(index) => &text[index + 1..],
        None => text,
    }
}

fn join_path(directory: &str, name: &str) -> String {
    if directory.is_empty() || directory == "." {
        format!("./{name}")
    } else if directory == "/" {
        format!("/{name}")
    } else {
        format!("{directory}/{name}")
    }
}

fn default_output_base(xml_path: &str, tag: &str) -> String {
    let directory = dirname_python(xml_path);
    let directory = if directory.is_empty() {
        ".".to_string()
    } else {
        directory
    };
    let (stem, _extension) = split_extension(basename_python(xml_path));
    join_path(&directory, &format!("{stem}{tag}"))
}

fn python_abspath(text: &str) -> String {
    let expanded = expanduser(text);
    let joined = if expanded.starts_with('/') {
        expanded
    } else {
        let current = std::env::current_dir().unwrap_or_else(|_| Path::new(".").to_path_buf());
        format!("{}/{}", current.to_string_lossy(), expanded)
    };
    let mut parts: Vec<&str> = Vec::new();
    for part in joined.split('/') {
        match part {
            "" | "." => continue,
            ".." => {
                parts.pop();
            }
            value => parts.push(value),
        }
    }
    format!("/{}", parts.join("/"))
}

fn safe_stem(text: &str) -> String {
    let text = text.trim();
    let mut token = text.split_whitespace().next().unwrap_or("").to_string();
    if token.is_empty() {
        token = "item".to_string();
    }
    let mut cleaned = String::new();
    let mut previous_replaced = false;
    for character in token.chars() {
        if character.is_ascii_alphanumeric() || matches!(character, '.' | '_' | '-') {
            cleaned.push(character);
            previous_replaced = false;
        } else if !previous_replaced {
            cleaned.push('_');
            previous_replaced = true;
        }
    }
    let trimmed = cleaned.trim_matches(|character| matches!(character, '.' | '_' | '-'));
    let result = if trimmed.is_empty() { "item" } else { trimmed };
    result.chars().take(60).collect()
}

fn hit_selector(hit: &PlotHit) -> String {
    if !hit.id.is_empty() {
        return hit.id.clone();
    }
    if !hit.acc.is_empty() && hit.acc != "0" {
        return hit.acc.clone();
    }
    hit.def.split_whitespace().next().unwrap_or("").to_string()
}

struct SeparatePlan {
    name: String,
    query: Option<String>,
    hit: Option<String>,
}

fn separate_plans(
    xml_path: &Path,
    mode: SeparateMode,
    hits_per_query: i64,
) -> Result<Vec<SeparatePlan>, String> {
    let iterations = load_iterations(xml_path)?;
    let mut plans = Vec::new();
    match mode {
        SeparateMode::Query => {
            for (index, iteration) in iterations.iter().enumerate() {
                if !iteration.hits.iter().any(|hit| !hit.hsps.is_empty()) {
                    continue;
                }
                let query_label = safe_stem(if iteration.query_def.is_empty() {
                    &iteration.query_id
                } else {
                    &iteration.query_def
                });
                let query_key = if iteration.query_id.is_empty() {
                    iteration.query_def.clone()
                } else {
                    iteration.query_id.clone()
                };
                plans.push(SeparatePlan {
                    name: format!("q{:03}_{query_label}", index + 1),
                    query: Some(query_key),
                    hit: None,
                });
            }
        }
        SeparateMode::Pair => {
            for (index, iteration) in iterations.iter().enumerate() {
                let query_label = safe_stem(if iteration.query_def.is_empty() {
                    &iteration.query_id
                } else {
                    &iteration.query_def
                });
                let query_key = if iteration.query_id.is_empty() {
                    iteration.query_def.clone()
                } else {
                    iteration.query_id.clone()
                };
                let mut hits: Vec<&PlotHit> = iteration
                    .hits
                    .iter()
                    .filter(|hit| !hit.hsps.is_empty())
                    .collect();
                if hits_per_query > 0 {
                    hits.truncate(hits_per_query as usize);
                }
                for (hit_index, hit) in hits.iter().enumerate() {
                    let hit_label = safe_stem(if hit.def.is_empty() {
                        &hit.acc
                    } else {
                        &hit.def
                    });
                    plans.push(SeparatePlan {
                        name: format!(
                            "q{:03}_{query_label}__t{:03}_{hit_label}",
                            index + 1,
                            hit_index + 1
                        ),
                        query: Some(query_key.clone()),
                        hit: Some(hit_selector(hit)),
                    });
                }
            }
        }
        SeparateMode::Subplot => {
            if let Some(iteration) = iterations.first() {
                let query_label = safe_stem(if iteration.query_def.is_empty() {
                    &iteration.query_id
                } else {
                    &iteration.query_def
                });
                let query_key = if iteration.query_id.is_empty() {
                    iteration.query_def.clone()
                } else {
                    iteration.query_id.clone()
                };
                let mut hits: Vec<&PlotHit> = iteration
                    .hits
                    .iter()
                    .filter(|hit| !hit.hsps.is_empty())
                    .collect();
                if hits_per_query > 0 {
                    hits.truncate(hits_per_query as usize);
                }
                for (hit_index, hit) in hits.iter().enumerate() {
                    let hit_label = safe_stem(if hit.def.is_empty() {
                        &hit.acc
                    } else {
                        &hit.def
                    });
                    plans.push(SeparatePlan {
                        name: format!("q001_{query_label}__t{:03}_{hit_label}", hit_index + 1),
                        query: Some(query_key.clone()),
                        hit: Some(hit_selector(hit)),
                    });
                }
            }
        }
    }
    Ok(plans)
}

fn run_plot(
    kind: PlotKind,
    xml_path: &Path,
    out_path: &Path,
    query: Option<&str>,
    hit: Option<&str>,
    hits_per_query: i64,
    max_hsps_per_hit: i64,
    log: &mut dyn FnMut(&str),
) -> Result<PlotStats, String> {
    match kind {
        PlotKind::Alignment => alignment_plot(
            xml_path,
            out_path,
            query,
            hit,
            log,
            hits_per_query,
            max_hsps_per_hit,
        ),
        PlotKind::Dot => dot_plot(xml_path, out_path, query, hit, log, hits_per_query),
        PlotKind::NcbiWeb => ncbi_web_plot(xml_path, out_path, query, hit, log, 20),
        PlotKind::Pileup => pileup_plot(
            xml_path,
            out_path,
            query,
            hit,
            log,
            50,
            Some(hits_per_query),
        ),
    }
}

#[derive(Clone)]
struct FormatChecks {
    png: gtk::CheckButton,
    svg: gtk::CheckButton,
    pdf: gtk::CheckButton,
}

impl FormatChecks {
    fn selected(&self) -> Vec<&'static str> {
        let mut formats = Vec::new();
        if self.png.is_active() {
            formats.push("png");
        }
        if self.svg.is_active() {
            formats.push("svg");
        }
        if self.pdf.is_active() {
            formats.push("pdf");
        }
        formats
    }
}

fn update_suffix_preview(
    label: Option<&gtk::Label>,
    output_entry: &gtk::Entry,
    checks: &FormatChecks,
    auto_base: &str,
) {
    let Some(label) = label else {
        return;
    };
    let split = split_output_text(&output_entry.text(), auto_base);
    let formats = checks.selected();
    let text = if formats.is_empty() {
        "(no output selected)".to_string()
    } else {
        formats
            .iter()
            .map(|format| format!(".{format}"))
            .collect::<Vec<_>>()
            .join(" ")
    };
    let color = match split.state {
        SuffixState::Png | SuffixState::Svg | SuffixState::Pdf if !split.suffix.is_empty() => {
            "#26a269"
        }
        SuffixState::Unsupported => "#c01c28",
        _ => "#3584e4",
    };
    label.set_markup(&format!("<span foreground=\"{color}\">{text}</span>"));
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
}

fn bind_file_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    mode: ChooserMode,
    title: &'static str,
) {
    let entry = entry.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title(title);
        dialog.set_modal(true);
        let entry = entry.clone();
        let apply = move |file: gtk::gio::File| {
            if let Some(path) = file.path() {
                entry.set_text(&path.to_string_lossy());
            }
        };
        match mode {
            ChooserMode::OpenFile => {
                dialog.open(
                    Some(&window),
                    None::<&gtk::gio::Cancellable>,
                    move |result| {
                        if let Ok(file) = result {
                            apply(file);
                        }
                    },
                );
            }
            ChooserMode::SaveFile => {
                dialog.save(
                    Some(&window),
                    None::<&gtk::gio::Cancellable>,
                    move |result| {
                        if let Ok(file) = result {
                            apply(file);
                        }
                    },
                );
            }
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

fn open_system_viewer(path: &str, tool_label: &str, log_view: &gtk::TextView) {
    let mut command = if cfg!(target_os = "macos") {
        let mut command = Command::new("open");
        command.arg(path);
        command
    } else if cfg!(target_os = "windows") {
        let mut command = Command::new("cmd");
        command.args(["/C", "start", ""]).arg(path);
        command
    } else {
        let mut command = Command::new("xdg-open");
        command.arg(path);
        command
    };
    match command.stdout(Stdio::null()).stderr(Stdio::null()).spawn() {
        Ok(_) => append_log(
            log_view,
            &format!("[{tool_label}] Opened in the system image viewer."),
        ),
        Err(error) => append_log(
            log_view,
            &format!("[{tool_label}] Could not open image viewer: {error}"),
        ),
    }
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window, title: &str) -> Result<(), String> {
    let spec = spec_for_title(title)?;
    let input_entry = widget::<gtk::Entry>(builder, "input_xml_entry")?;
    let input_button = widget::<gtk::Button>(builder, "input_xml_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_btn")?;
    let output_suffix_label = builder.object::<gtk::Label>("output_suffix_label");
    let png_check = widget::<gtk::CheckButton>(builder, "outfmt_png_check")?;
    let svg_check = widget::<gtk::CheckButton>(builder, "outfmt_svg_check")?;
    let pdf_check = widget::<gtk::CheckButton>(builder, "outfmt_pdf_check")?;
    let separate_check = widget::<gtk::CheckButton>(builder, "separate_check")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;
    let hits_entry = builder.object::<gtk::Entry>("hits_per_query_entry");
    let max_hsps_entry = builder.object::<gtk::Entry>("max_hsps_per_hit_entry");
    let query_entry = builder.object::<gtk::Entry>("query_entry");
    let hit_entry = builder.object::<gtk::Entry>("hit_entry");

    let checks = FormatChecks {
        png: png_check.clone(),
        svg: svg_check.clone(),
        pdf: pdf_check.clone(),
    };
    bind_file_chooser(
        &input_button,
        &input_entry,
        window,
        ChooserMode::OpenFile,
        "Select BLAST XML File",
    );
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        ChooserMode::SaveFile,
        "Save Figure",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let auto_base = Rc::new(RefCell::new(String::new()));
    let updating_output = Rc::new(Cell::new(false));
    {
        let input_entry_for_change = input_entry.clone();
        let output_entry_for_change = output_entry.clone();
        let auto_base_for_change = auto_base.clone();
        let updating_for_change = updating_output.clone();
        let checks_for_change = checks.clone();
        let suffix_for_change = output_suffix_label.clone();
        input_entry.connect_changed(move |_| {
            let xml_path = input_entry_for_change.text().trim().to_string();
            if xml_path.is_empty() || !Path::new(&xml_path).is_file() {
                return;
            }
            let default_output = default_output_base(&xml_path, spec.output_tag);
            let current = output_entry_for_change.text().trim().to_string();
            if current.is_empty() || current == *auto_base_for_change.borrow() {
                updating_for_change.set(true);
                output_entry_for_change.set_text(&default_output);
                updating_for_change.set(false);
                *auto_base_for_change.borrow_mut() = default_output;
            }
            update_suffix_preview(
                suffix_for_change.as_ref(),
                &output_entry_for_change,
                &checks_for_change,
                &auto_base_for_change.borrow(),
            );
        });
    }
    {
        let output_entry_for_change = output_entry.clone();
        let auto_base_for_change = auto_base.clone();
        let updating_for_change = updating_output.clone();
        let checks_for_change = checks.clone();
        let suffix_for_change = output_suffix_label.clone();
        output_entry.connect_changed(move |_| {
            if updating_for_change.get() {
                return;
            }
            auto_base_for_change.borrow_mut().clear();
            update_suffix_preview(
                suffix_for_change.as_ref(),
                &output_entry_for_change,
                &checks_for_change,
                &auto_base_for_change.borrow(),
            );
        });
    }
    for check in [&png_check, &svg_check, &pdf_check] {
        let output_entry_for_toggle = output_entry.clone();
        let auto_base_for_toggle = auto_base.clone();
        let checks_for_toggle = checks.clone();
        let suffix_for_toggle = output_suffix_label.clone();
        check.connect_toggled(move |_| {
            update_suffix_preview(
                suffix_for_toggle.as_ref(),
                &output_entry_for_toggle,
                &checks_for_toggle,
                &auto_base_for_toggle.borrow(),
            );
        });
    }
    update_suffix_preview(
        output_suffix_label.as_ref(),
        &output_entry,
        &checks,
        &auto_base.borrow(),
    );

    let run_state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let xml_path = input_entry.text().trim().to_string();
        if xml_path.is_empty() || !Path::new(&xml_path).is_file() {
            append_log(
                &log_view,
                &format!(
                    "[{}] Error: BLAST XML file not found: {}",
                    spec.tool_label,
                    if xml_path.is_empty() {
                        "(not set)"
                    } else {
                        &xml_path
                    }
                ),
            );
            return;
        }
        let formats = checks.selected();
        if formats.is_empty() {
            append_log(
                &log_view,
                &format!(
                    "[{}] Error: select at least one output format (PNG, SVG or PDF).",
                    spec.tool_label
                ),
            );
            return;
        }
        let split = split_output_text(&output_entry.text(), &auto_base.borrow());
        let default_base = default_output_base(&xml_path, spec.output_tag);
        let base = if split.base.is_empty() {
            default_base
        } else if split.state == SuffixState::Directory {
            join_path(&split.base, basename_python(&default_base))
        } else {
            split.base.clone()
        };
        let base = python_abspath(&base);
        let parent = dirname_python(&base);
        let parent = if parent.is_empty() {
            ".".to_string()
        } else {
            parent
        };
        if let Err(error) = fs::create_dir_all(&parent) {
            append_log(&log_view, &format!("[{}] Error: {error}", spec.tool_label));
            return;
        }
        let merged_paths: Vec<String> = formats
            .iter()
            .map(|format| format!("{base}.{format}"))
            .collect();
        let separate = separate_check.is_active();
        let separate_dir = format!("{base}_separated");

        let query = query_entry
            .as_ref()
            .map(|entry| entry.text().trim().to_string())
            .filter(|value| !value.is_empty());
        let hit = hit_entry
            .as_ref()
            .map(|entry| entry.text().trim().to_string())
            .filter(|value| !value.is_empty());

        let mut hits_limit = 0i64;
        let mut max_hsps_limit = 0i64;
        let mut result_limits: Vec<(&'static str, i64)> = Vec::new();
        for (entry, key, label) in [
            (hits_entry.as_ref(), "hits_per_query", "Hits per query"),
            (
                max_hsps_entry.as_ref(),
                "max_hsps_per_hit",
                "Max HSPs per hit",
            ),
        ] {
            let Some(entry) = entry else {
                continue;
            };
            let raw = {
                let text = entry.text().trim().to_string();
                if text.is_empty() {
                    "0".to_string()
                } else {
                    text
                }
            };
            let value = match raw.parse::<i64>() {
                Ok(value) if value >= 0 => value,
                _ => {
                    append_log(
                        &log_view,
                        &format!(
                            "[{}] Error: {label} must be a non-negative integer.",
                            spec.tool_label
                        ),
                    );
                    return;
                }
            };
            if key == "hits_per_query" {
                hits_limit = value;
            } else {
                max_hsps_limit = value;
            }
            result_limits.push((label, value));
        }
        append_log(
            &log_view,
            &format!(
                "[{}] Starting: {} -> {}",
                spec.tool_label,
                xml_path,
                merged_paths.join(", ")
            ),
        );

        let format_names = formats
            .iter()
            .map(|format| format.to_ascii_uppercase())
            .collect::<Vec<_>>()
            .join(", ");
        let has_query_entry = query_entry.is_some();
        let has_hit_entry = hit_entry.is_some();
        let xml_for_done = xml_path.clone();
        let tool_label = spec.tool_label;
        let kind = spec.kind;
        let separate_mode = spec.separate_mode;
        let log_view_for_update = log_view.clone();
        let log_view_for_done = log_view.clone();
        let result_view_for_done = result_view.clone();
        let query_for_worker = query.clone();
        let hit_for_worker = hit.clone();
        let merged_for_worker = merged_paths.clone();
        let xml_for_worker = xml_path.clone();
        let formats_for_worker: Vec<&'static str> = formats.clone();
        run_state.run_with_logs(
            move |logs| {
                let mut first_stats: Option<PlotStats> = None;
                for path in &merged_for_worker {
                    let mut sink = |message: &str| {
                        let _ = logs.send(message.to_string());
                    };
                    let stats = run_plot(
                        kind,
                        Path::new(&xml_for_worker),
                        Path::new(path),
                        query_for_worker.as_deref(),
                        hit_for_worker.as_deref(),
                        hits_limit,
                        max_hsps_limit,
                        &mut sink,
                    )?;
                    if first_stats.is_none() {
                        first_stats = Some(stats);
                    }
                }
                let mut stats = first_stats.unwrap_or_default();
                if separate {
                    fs::create_dir_all(&separate_dir).map_err(|error| error.to_string())?;
                    let plans =
                        separate_plans(Path::new(&xml_for_worker), separate_mode, hits_limit)?;
                    if plans.is_empty() {
                        let _ = logs.send(format!("[{tool_label}] No separated figures to save."));
                    }
                    for plan in &plans {
                        for format in &formats_for_worker {
                            let path = format!("{separate_dir}/{}.{format}", plan.name);
                            let mut sink = |message: &str| {
                                let _ = logs.send(message.to_string());
                            };
                            run_plot(
                                kind,
                                Path::new(&xml_for_worker),
                                Path::new(&path),
                                plan.query.as_deref(),
                                plan.hit.as_deref(),
                                hits_limit,
                                max_hsps_limit,
                                &mut sink,
                            )?;
                        }
                    }
                    stats.separate_dir = separate_dir.clone();
                    stats.separate_count = plans.len();
                } else {
                    stats.separate_dir.clear();
                    stats.separate_count = 0;
                }
                stats.out_path = merged_for_worker[0].clone();
                stats.outputs = merged_for_worker.clone();
                Ok(stats)
            },
            move |message| append_log(&log_view_for_update, &message),
            move |outcome| match outcome {
                Err(error) => {
                    append_log(
                        &log_view_for_done,
                        &format!("[{tool_label}] Error: {error}"),
                    );
                    set_result(
                        &result_view_for_done,
                        &format!("# BLASTXML Visualization\n\nError:\n{error}\n"),
                    );
                }
                Ok(stats) => {
                    for path in &stats.outputs {
                        append_log(
                            &log_view_for_done,
                            &format!("[{tool_label}] Output: {path}"),
                        );
                    }
                    if !stats.separate_dir.is_empty() {
                        append_log(
                            &log_view_for_done,
                            &format!(
                                "[{tool_label}] Separated files: {} ({} set(s))",
                                stats.separate_dir, stats.separate_count
                            ),
                        );
                    }
                    let mut preview = "Merged figure saved to:\n".to_string();
                    for path in &stats.outputs {
                        preview.push_str(&format!("  {path}\n"));
                    }
                    if !stats.separate_dir.is_empty() {
                        preview.push_str(&format!(
                            "Separated files saved to:\n  {}\n",
                            stats.separate_dir
                        ));
                    }
                    let mut lines = vec![
                        "# BLASTXML Visualization".to_string(),
                        format!("Input: {xml_for_done}"),
                        format!("Output formats: {format_names}"),
                    ];
                    if has_query_entry {
                        lines.push(format!(
                            "Query filter: {}",
                            query.as_deref().unwrap_or("(first query)")
                        ));
                    }
                    if has_hit_entry {
                        lines.push(format!(
                            "Hit filter: {}",
                            hit.as_deref().unwrap_or("(first hit)")
                        ));
                    }
                    for (label, value) in &result_limits {
                        lines.push(format!(
                            "{label}: {}",
                            if *value != 0 {
                                value.to_string()
                            } else {
                                "unlimited".to_string()
                            }
                        ));
                    }
                    for path in &stats.outputs {
                        lines.push(format!("Output: {path}"));
                    }
                    if !stats.separate_dir.is_empty() {
                        lines.push(format!(
                            "Separated files: {} ({} set(s))",
                            stats.separate_dir, stats.separate_count
                        ));
                    }
                    lines.push(String::new());
                    lines.push(preview);
                    set_result(&result_view_for_done, &lines.join("\n"));
                    open_system_viewer(&stats.outputs[0], tool_label, &log_view_for_done);
                }
            },
        );
    });
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture_dir() -> std::path::PathBuf {
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/blast_xml_plots")
    }

    #[test]
    fn alignment_view_matches_python_baseline() {
        let fixture = fixture_dir();
        let xml = fixture.join("multi.xml");
        let output = std::env::temp_dir().join(format!(
            "gntools-rs-alignment-view-{}.txt",
            std::process::id()
        ));
        let mut logs = Vec::new();
        let stats = alignment_view(
            &xml,
            &output,
            None,
            None,
            &mut |message| logs.push(message.to_string()),
            0,
            0,
        )
        .unwrap();
        assert_eq!(stats.hits, 2);
        assert_eq!(stats.query, "q1 alpha query");
        assert_eq!(
            fs::read_to_string(&output).unwrap(),
            fs::read_to_string(fixture.join("alignment_view_all.txt")).unwrap()
        );
        assert_eq!(
            logs,
            vec!["[BlastViz] Alignment view written for 2 hit(s)."]
        );
        let mut logs = Vec::new();
        let stats = alignment_view(
            &xml,
            &output,
            Some("Query_2"),
            Some("subject four"),
            &mut |message| logs.push(message.to_string()),
            1,
            1,
        )
        .unwrap();
        assert_eq!(stats.hits, 1);
        assert_eq!(
            fs::read_to_string(&output).unwrap(),
            fs::read_to_string(fixture.join("alignment_view_query2.txt")).unwrap()
        );
        let _ = fs::remove_file(output);
        let _ = logs;
    }

    #[test]
    fn plots_match_python_counts_logs_and_formats() {
        let fixture = fixture_dir();
        let xml = fixture.join("multi.xml");
        let work =
            std::env::temp_dir().join(format!("gntools-rs-blast-plots-{}", std::process::id()));
        let _ = fs::remove_dir_all(&work);
        fs::create_dir_all(&work).unwrap();
        let mut logs = Vec::new();
        let stats = alignment_plot(
            &xml,
            &work.join("alignment.png"),
            None,
            None,
            &mut |message| logs.push(message.to_string()),
            2,
            1,
        )
        .unwrap();
        assert_eq!((stats.hits, stats.hsps), (2, 2));
        assert_eq!(
            logs.pop().unwrap(),
            format!(
                "[BlastViz] Alignment figure written for 2 hit(s) and 2 HSP(s): {}",
                work.join("alignment.png").display()
            )
        );
        let mut logs = Vec::new();
        let stats = dot_plot(
            &xml,
            &work.join("dot.png"),
            None,
            None,
            &mut |message| logs.push(message.to_string()),
            2,
        )
        .unwrap();
        assert_eq!((stats.hits, stats.points), (2, 123));
        assert_eq!(
            logs.pop().unwrap(),
            format!(
                "[BlastViz] Dot-plot written for 2 hit(s), 123 points: {}",
                work.join("dot.png").display()
            )
        );
        let mut logs = Vec::new();
        let stats = ncbi_web_plot(
            &xml,
            &work.join("ncbi.png"),
            None,
            None,
            &mut |message| logs.push(message.to_string()),
            20,
        )
        .unwrap();
        assert_eq!(stats.hits, 2);
        assert_eq!(
            logs.pop().unwrap(),
            format!(
                "[BlastViz] Alignment summary written: {}",
                work.join("ncbi.png").display()
            )
        );
        let mut logs = Vec::new();
        let stats = pileup_plot(
            &xml,
            &work.join("pileup.png"),
            None,
            None,
            &mut |message| logs.push(message.to_string()),
            50,
            Some(2),
        )
        .unwrap();
        assert_eq!(stats.hits, 2);
        assert_eq!(
            logs.pop().unwrap(),
            format!(
                "[BlastViz] Pileup graph written for 2 hit(s): {}",
                work.join("pileup.png").display()
            )
        );
        for (name, signature, header) in [
            ("alignment.png", b"\x89PNG\r\n\x1a\n".as_slice(), "png"),
            ("alignment.svg", b"<?xml".as_slice(), "svg"),
            ("alignment.pdf", b"%PDF-".as_slice(), "pdf"),
        ] {
            let path = work.join(name);
            if signature == b"<?xml" {
                alignment_plot(&xml, &path, None, None, &mut |_| {}, 1, 1).unwrap();
            } else if header == "pdf" {
                alignment_plot(&xml, &path, None, None, &mut |_| {}, 1, 1).unwrap();
            }
            let bytes = fs::read(&path).unwrap();
            assert!(
                bytes.starts_with(signature),
                "{name} must start with {signature:?}"
            );
        }
        let selected = dot_plot(
            &xml,
            &work.join("dot_q2.png"),
            Some("Query_2"),
            Some("S3"),
            &mut |_| {},
            0,
        )
        .unwrap();
        assert_eq!((selected.hits, selected.points), (1, 71));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn plot_validation_and_separate_names_follow_python() {
        let fixture = fixture_dir();
        let xml = fixture.join("multi.xml");
        assert_eq!(
            alignment_plot(
                &xml,
                Path::new("/tmp/never.png"),
                Some("missing"),
                None,
                &mut |_| {},
                0,
                0
            )
            .unwrap_err(),
            "Query not found in the BLAST XML: missing"
        );
        assert_eq!(
            dot_plot(
                &xml,
                Path::new("/tmp/never.png"),
                Some("Query_2"),
                Some("missing"),
                &mut |_| {},
                0
            )
            .unwrap_err(),
            "Hit not found for the selected query: missing"
        );
        let pair = separate_plans(&xml, SeparateMode::Pair, 1).unwrap();
        assert_eq!(
            pair.iter()
                .map(|plan| plan.name.as_str())
                .collect::<Vec<_>>(),
            vec!["q001_q1__t001_subject", "q002_q2__t001_subject"]
        );
        assert_eq!(pair[0].query.as_deref(), Some("Query_1"));
        assert_eq!(pair[0].hit.as_deref(), Some("gnl|BL_ORD_ID|0"));
        let query = separate_plans(&xml, SeparateMode::Query, 1).unwrap();
        assert_eq!(
            query
                .iter()
                .map(|plan| plan.name.as_str())
                .collect::<Vec<_>>(),
            vec!["q001_q1", "q002_q2"]
        );
        let subplot = separate_plans(&xml, SeparateMode::Subplot, 1).unwrap();
        assert_eq!(
            subplot
                .iter()
                .map(|plan| plan.name.as_str())
                .collect::<Vec<_>>(),
            vec!["q001_q1__t001_subject"]
        );
        assert_eq!(safe_stem("  weird/id:*  tail"), "weird_id");
        assert_eq!(safe_stem("..."), "item");
        let split = split_output_text("  out.PNG  ", "");
        assert_eq!(split.state, SuffixState::Png);
        assert_eq!(split.base, "out");
        let split = split_output_text("out.txt", "");
        assert_eq!(split.state, SuffixState::Unsupported);
        assert_eq!(split.base, "out.txt");
    }
}
