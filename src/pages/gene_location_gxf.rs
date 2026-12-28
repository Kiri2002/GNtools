use std::path::Path;
use std::sync::mpsc;

use gtk::cairo::{Context, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::biosequence_common::{
    TextAlign, draw_text_baseline, draw_text_centered, draw_text_top_centered, format_tick,
    measure_text, nice_ticks, resolve_png_output,
};
use super::chromosome_common::{TextVertical, draw_text_rotated, save_png};
use super::gxf_io::{GxfType, detect_gxf_type, parse_gxf_records, read_gxf_text};
use super::python_numeric::parse_python_float;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[GeneLocationGXF]";
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const BAR_FILL: (f64, f64, f64) = (222.0 / 255.0, 221.0 / 255.0, 218.0 / 255.0);
const BAR_EDGE: (f64, f64, f64) = (119.0 / 255.0, 118.0 / 255.0, 123.0 / 255.0);
const GENE_COLOR: (f64, f64, f64) = (28.0 / 255.0, 113.0 / 255.0, 216.0 / 255.0);
const MRNA_COLOR: (f64, f64, f64) = (224.0 / 255.0, 27.0 / 255.0, 36.0 / 255.0);
const FEATURE_MODES: [&str; 3] = ["Gene", "mRNA", "Both"];

#[derive(Debug, Clone)]
pub(crate) struct GeneLocationGxfStats {
    pub(crate) out_path: String,
    pub(crate) features: usize,
    pub(crate) chromosomes: usize,
}

#[derive(Debug, Clone)]
struct FeatureRecord {
    chromosome: String,
    start: i64,
    end: i64,
    id: String,
    feature: String,
}

fn record_id<'a>(
    chromosome: &'a str,
    start: &'a str,
    end: &'a str,
    attributes: &'a [(String, Vec<String>)],
) -> String {
    for key in ["ID", "Name", "gene_id", "transcript_id", "Parent"] {
        if let Some((_, values)) = attributes
            .iter()
            .find(|(attribute_key, _)| attribute_key == key)
        {
            if let Some(value) = values.first() {
                return value.clone();
            }
        }
    }
    format!("{chromosome}:{start}-{end}")
}

fn read_features(path: &Path, feature_mode: &str) -> Result<Vec<FeatureRecord>, String> {
    let wanted: &[&str] = match feature_mode {
        "Gene" => &["gene"],
        "mRNA" => &["mrna"],
        "Both" => &["gene", "mrna"],
        other => return Err(format!("Unknown feature mode: {other}")),
    };
    let text = read_gxf_text(path)?;
    let gxf_type = detect_gxf_type(&text).unwrap_or(GxfType::Gtf);
    let records = parse_gxf_records(&text, gxf_type)?;
    let mut features = Vec::new();
    for record in records {
        if !wanted.contains(&record.feature.to_lowercase().as_str()) {
            continue;
        }
        let Some(start) = parse_python_float(&record.start) else {
            continue;
        };
        let Some(end) = parse_python_float(&record.end) else {
            continue;
        };
        features.push(FeatureRecord {
            chromosome: record.chr.clone(),
            start: start as i64,
            end: end as i64,
            id: record_id(&record.chr, &record.start, &record.end, &record.attributes),
            feature: record.feature,
        });
    }
    if features.is_empty() {
        return Err(format!(
            "No {} features found in the annotation.",
            feature_mode.to_lowercase()
        ));
    }
    Ok(features)
}

fn render_gene_location_gxf(
    features: &[FeatureRecord],
    out_png: &Path,
    show_labels: bool,
    title: &str,
) -> Result<(), String> {
    let mut chromosomes: Vec<String> = Vec::new();
    let mut lengths: std::collections::HashMap<String, i64> = std::collections::HashMap::new();
    for feature in features {
        if !lengths.contains_key(&feature.chromosome) {
            chromosomes.push(feature.chromosome.clone());
            lengths.insert(feature.chromosome.clone(), 0);
        }
        if let Some(length) = lengths.get_mut(&feature.chromosome) {
            *length = (*length).max(feature.end);
        }
    }
    let count = chromosomes.len();
    let max_length = lengths.values().copied().max().unwrap_or(1).max(1) as f64;
    let x_min = 0.0;
    let x_max = max_length * 1.02;
    let y_min = -0.7;
    let y_max = count as f64 - 0.2;
    let width = (10.0 * DPI).round() as i32;
    let height = ((2.4_f64).max(count as f64 * 0.8 + 1.4) * DPI).round() as i32;
    let width_f = f64::from(width);
    let height_f = f64::from(height);
    let (x_ticks, x_step) = nice_ticks(x_min, x_max, 6);

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_size = 12.0 * PT_TO_PX;
    let axis_label_size = 10.0 * PT_TO_PX;
    let tick_label_size = 10.0 * PT_TO_PX;
    let chromosome_label_size = 9.0 * PT_TO_PX;
    let feature_label_size = 6.0 * PT_TO_PX;
    let title_metrics = (!title.is_empty()).then(|| measure_text(&scratch, title, title_size));
    let x_label_metrics = measure_text(&scratch, "Position (bp)", axis_label_size);
    let max_tick_height = x_ticks
        .iter()
        .map(|value| measure_text(&scratch, &format_tick(*value, x_step), tick_label_size).height)
        .fold(0.0_f64, f64::max);
    let max_label_width = chromosomes
        .iter()
        .map(|name| measure_text(&scratch, name, chromosome_label_size).width)
        .fold(0.0_f64, f64::max);
    drop(scratch);
    drop(scratch_surface);

    let figure_pad = 0.15 * DPI;
    let right_margin = 0.15 * DPI;
    let tick_length = 3.5 * PT_TO_PX;
    let tick_pad = 3.5 * PT_TO_PX;
    let label_pad = 4.0 * PT_TO_PX;
    let title_pad = 6.0 * PT_TO_PX;
    let top_margin = match &title_metrics {
        Some(metrics) => figure_pad + (-metrics.y_bearing) + title_pad,
        None => figure_pad,
    };
    let bottom_margin =
        figure_pad + x_label_metrics.height + label_pad + max_tick_height + tick_pad + tick_length;
    let left_margin = figure_pad + max_label_width + label_pad;
    let plot_left = left_margin;
    let plot_right = width_f - right_margin;
    let plot_top = top_margin;
    let plot_bottom = height_f - bottom_margin;
    if plot_right <= plot_left || plot_bottom <= plot_top {
        return Err("Figure margins leave no room for the chromosome plot.".to_string());
    }
    let plot_width = plot_right - plot_left;
    let plot_height = plot_bottom - plot_top;
    let map_x = |value: f64| plot_left + (value - x_min) / (x_max - x_min) * plot_width;
    let map_y = |value: f64| plot_bottom - (value - y_min) / (y_max - y_min) * plot_height;

    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let colors = |feature: &str| {
        if feature.eq_ignore_ascii_case("mrna") {
            MRNA_COLOR
        } else {
            GENE_COLOR
        }
    };
    let _ = context.save();
    context.rectangle(plot_left, plot_top, plot_width, plot_height);
    context.clip();
    for (row, chromosome) in chromosomes.iter().enumerate() {
        let y = count as f64 - row as f64 - 1.0;
        let length = lengths.get(chromosome).copied().unwrap_or(0).max(1) as f64;
        let left = map_x(0.0);
        let right = map_x(length);
        let top = map_y(y + 0.16);
        let bottom = map_y(y - 0.16);
        context.rectangle(
            left.min(right),
            top.min(bottom),
            (right - left).abs(),
            (bottom - top).abs(),
        );
        context.set_source_rgb(BAR_FILL.0, BAR_FILL.1, BAR_FILL.2);
        let _ = context.fill_preserve();
        context.set_source_rgb(BAR_EDGE.0, BAR_EDGE.1, BAR_EDGE.2);
        context.set_line_width(0.8 * PT_TO_PX);
        let _ = context.stroke();
        for feature in features
            .iter()
            .filter(|feature| &feature.chromosome == chromosome)
        {
            let color = colors(&feature.feature);
            let left = map_x(feature.start as f64);
            let right = map_x(feature.start as f64 + (feature.end - feature.start).max(1) as f64);
            let top = map_y(y + 0.22);
            let bottom = map_y(y - 0.22);
            context.rectangle(
                left.min(right),
                top.min(bottom),
                (right - left).abs(),
                (bottom - top).abs(),
            );
            context.set_source_rgba(color.0, color.1, color.2, 0.85);
            let _ = context.fill();
        }
    }
    let _ = context.restore();

    for (row, chromosome) in chromosomes.iter().enumerate() {
        let y = count as f64 - row as f64 - 1.0;
        draw_text_centered(
            &context,
            chromosome,
            plot_left - label_pad,
            map_y(y),
            chromosome_label_size,
            BLACK,
            TextAlign::Right,
        );
        for feature in features
            .iter()
            .filter(|feature| &feature.chromosome == chromosome)
        {
            if !show_labels {
                continue;
            }
            let color = colors(&feature.feature);
            draw_text_rotated(
                &context,
                &feature.id,
                map_x(feature.start as f64),
                map_y(y + 0.3),
                feature_label_size,
                color,
                45.0,
                TextAlign::Left,
                TextVertical::Bottom,
                false,
            );
        }
    }

    context.set_source_rgb(BLACK.0, BLACK.1, BLACK.2);
    context.set_line_width(0.8 * PT_TO_PX);
    context.move_to(plot_left, plot_bottom);
    context.line_to(plot_right, plot_bottom);
    let _ = context.stroke();
    for value in &x_ticks {
        let x = map_x(*value);
        if x < plot_left - 0.5 || x > plot_right + 0.5 {
            continue;
        }
        context.set_line_width(0.8 * PT_TO_PX);
        context.move_to(x, plot_bottom);
        context.line_to(x, plot_bottom + tick_length);
        let _ = context.stroke();
        draw_text_top_centered(
            &context,
            &format_tick(*value, x_step),
            x,
            plot_bottom + tick_length + tick_pad,
            tick_label_size,
            BLACK,
        );
    }
    if let Some(metrics) = &title_metrics {
        draw_text_baseline(
            &context,
            title,
            (plot_left + plot_right) / 2.0,
            plot_top - title_pad,
            title_size,
            BLACK,
            TextAlign::Center,
        );
        let _ = metrics;
    }
    draw_text_top_centered(
        &context,
        "Position (bp)",
        (plot_left + plot_right) / 2.0,
        plot_bottom + tick_length + tick_pad + max_tick_height + label_pad,
        axis_label_size,
        BLACK,
    );
    save_png(&surface, out_png)
}

pub(crate) fn gene_location_from_gxf(
    gxf_path: &Path,
    out_png: &Path,
    feature_mode: &str,
    show_labels: bool,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<GeneLocationGxfStats, String> {
    if !gxf_path.is_file() {
        return Err(format!("Annotation not found: {}", gxf_path.display()));
    }
    if !FEATURE_MODES.contains(&feature_mode) {
        return Err(format!("Unknown feature mode: {feature_mode}"));
    }
    let features = read_features(gxf_path, feature_mode)?;
    let chromosomes: std::collections::HashSet<&str> = features
        .iter()
        .map(|feature| feature.chromosome.as_str())
        .collect();
    render_gene_location_gxf(&features, out_png, show_labels, title)?;
    log(&format!(
        "{PREFIX} {} feature(s) on {} chromosome(s)",
        features.len(),
        chromosomes.len()
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(GeneLocationGxfStats {
        out_path: out_png.display().to_string(),
        features: features.len(),
        chromosomes: chromosomes.len(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Gene Location GXF page is missing widget #{name}"))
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
    let feature_dropdown = widget::<gtk::DropDown>(builder, "feature_dropdown")?;
    let labels_check = widget::<gtk::CheckButton>(builder, "labels_check")?;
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
        "Select GTF/GFF Annotation",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Gene Location PNG",
    );
    for entry in [&input_entry, &output_entry] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let input = input_entry.text().trim().to_string();
        if input.is_empty() || !Path::new(&input).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a GTF/GFF file."),
            );
            return;
        }
        let output = resolve_png_output(
            Path::new(&input),
            &output_entry.text(),
            "GeneLocationGXF.png",
        );
        let selected = feature_dropdown.selected();
        let feature_mode = if selected == gtk::INVALID_LIST_POSITION || selected as usize >= 3 {
            "Gene"
        } else {
            FEATURE_MODES[selected as usize]
        };
        let show_labels = labels_check.is_active();
        let title = title_entry.text().trim().to_string();
        append_log(&log_textview, &format!("{PREFIX} Reading {input} ..."));
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                gene_location_from_gxf(
                    Path::new(&input),
                    &output,
                    feature_mode,
                    show_labels,
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<GeneLocationGxfStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Gene Location Visualize from GTF/GFF\nFeatures: {}\nChromosomes: {}\nOutput: {}\n",
                            stats.features, stats.chromosomes, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!(
                            "# Gene Location Visualize from GTF/GFF\n\nError:\n{error}\n"
                        ),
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
            "gntools-rs-gene-location-gxf-{}-{}-{}",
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
    fn reads_and_renders_gxf_features() {
        let work = temp_dir("render");
        let annotation = work.join("annotation.gff3");
        fs::write(
            &annotation,
            concat!(
                "##gff-version 3\n",
                "chr1\t.\tgene\t100\t900\t.\t+\t.\tID=GeneA\n",
                "chr1\t.\tmRNA\t100\t900\t.\t+\t.\tID=Tx1;Parent=GeneA\n",
                "chr2\t.\tgene\t50\t400\t.\t-\t.\tID=GeneB\n"
            ),
        )
        .unwrap();
        let output = work.join("out.png");
        let mut logs = Vec::new();
        let stats = gene_location_from_gxf(
            &annotation,
            &output,
            "Gene",
            true,
            "Gene Location",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.features, 2);
        assert_eq!(stats.chromosomes, 2);
        assert_eq!(png_dimensions(&output), (1500, 450));
        assert!(logs.contains(&"[GeneLocationGXF] 2 feature(s) on 2 chromosome(s)".to_string()));
        let features = read_features(&annotation, "mRNA").unwrap();
        assert_eq!(features.len(), 1);
        assert_eq!(features[0].id, "Tx1");
        let both = read_features(&annotation, "Both").unwrap();
        assert_eq!(both.len(), 3);
        assert_eq!(
            read_features(&annotation, "Exon").unwrap_err(),
            "Unknown feature mode: Exon"
        );
        let _ = fs::remove_dir_all(work);
    }
}
