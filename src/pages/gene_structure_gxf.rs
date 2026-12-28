use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::path::Path;
use std::sync::mpsc;

use gtk::cairo::{Context, Format, ImageSurface, LineCap};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::biosequence_common::{
    TextAlign, draw_text_baseline, draw_text_centered, draw_text_top_centered, format_tick,
    measure_text, nice_ticks, resolve_png_output,
};
use super::gene_structure_common::{GeneModel, load_models};
use super::table_cast::py_splitlines;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[GeneStructure]";
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const LINE_COLOR: (f64, f64, f64) = (94.0 / 255.0, 92.0 / 255.0, 100.0 / 255.0);
const EXON_FILL: (f64, f64, f64) = (28.0 / 255.0, 113.0 / 255.0, 216.0 / 255.0);
const EXON_EDGE: (f64, f64, f64) = (26.0 / 255.0, 95.0 / 255.0, 180.0 / 255.0);

#[derive(Debug, Clone)]
pub(crate) struct GeneStructureStats {
    pub(crate) out_path: String,
    pub(crate) genes: usize,
    pub(crate) transcripts: usize,
}

fn arrow_geometry(model: &GeneModel) -> (f64, f64) {
    let start = model.start as f64;
    let end = model.end as f64;
    let arrow_size = ((end - start) * 0.02).max(1.0);
    if model.strand == "-" {
        (start, start + arrow_size)
    } else {
        (end, end - arrow_size)
    }
}

fn render_gene_structure(
    rows: &[(String, GeneModel)],
    out_png: &Path,
    title: &str,
) -> Result<(), String> {
    if rows.is_empty() {
        return Err("No genes to draw.".to_string());
    }
    let row_count = rows.len();
    let height_in = 2.4_f64.max((row_count as f64 * 0.42 + 1.6).min(30.0));
    let width = (10.0 * DPI).round() as i32;
    let height = (height_in * DPI).round() as i32;
    let width_f = f64::from(width);
    let height_f = f64::from(height);

    let mut x_data_min = f64::INFINITY;
    let mut x_data_max = f64::NEG_INFINITY;
    for (_gene, model) in rows {
        let start = model.start as f64;
        let end = model.end as f64;
        x_data_min = x_data_min.min(start).min(end);
        x_data_max = x_data_max.max(start).max(end);
        for (exon_start, exon_end) in &model.exons {
            x_data_min = x_data_min.min(*exon_start as f64);
            x_data_max = x_data_max.max(*exon_end as f64);
        }
        let (tip, base) = arrow_geometry(model);
        x_data_min = x_data_min.min(tip).min(base);
        x_data_max = x_data_max.max(tip).max(base);
    }
    if !x_data_min.is_finite() || !x_data_max.is_finite() {
        return Err("No gene coordinates to draw.".to_string());
    }
    let x_span = x_data_max - x_data_min;
    let x_margin = if x_span == 0.0 { 1.0 } else { x_span * 0.05 };
    let x_min = x_data_min - x_margin;
    let x_max = x_data_max + x_margin;
    let (x_ticks, x_step) = nice_ticks(x_min, x_max, 6);
    let y_data_min = -0.16;
    let y_data_max = (row_count - 1) as f64 + 0.16;
    let y_margin = (y_data_max - y_data_min) * 0.05;
    let y_min = y_data_min - y_margin;
    let y_max = y_data_max + y_margin;

    let y_labels: Vec<String> = rows
        .iter()
        .map(|(gene, model)| format!("{gene} / {}", model.id))
        .collect();
    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_size = 12.0 * PT_TO_PX;
    let axis_label_size = 10.0 * PT_TO_PX;
    let tick_label_size = 10.0 * PT_TO_PX;
    let y_label_size = 7.0 * PT_TO_PX;
    let transcript_label_size = 6.0 * PT_TO_PX;
    let title_metrics = (!title.is_empty()).then(|| measure_text(&scratch, title, title_size));
    let x_label_metrics = measure_text(&scratch, "Position (bp)", axis_label_size);
    let max_tick_height = x_ticks
        .iter()
        .map(|value| measure_text(&scratch, &format_tick(*value, x_step), tick_label_size).height)
        .fold(0.0_f64, f64::max);
    let max_y_label_width = y_labels
        .iter()
        .map(|label| measure_text(&scratch, label, y_label_size).width)
        .fold(0.0_f64, f64::max);
    drop(scratch);
    drop(scratch_surface);

    let figure_pad = 0.15 * DPI;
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
    let left_margin = figure_pad + max_y_label_width + tick_length + tick_pad;
    let right_margin = figure_pad;
    let plot_left = left_margin;
    let plot_right = width_f - right_margin;
    let plot_top = top_margin;
    let plot_bottom = height_f - bottom_margin;
    if plot_right <= plot_left || plot_bottom <= plot_top {
        return Err("Figure margins leave no room for the gene plot.".to_string());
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

    let _ = context.save();
    context.rectangle(plot_left, plot_top, plot_width, plot_height);
    context.clip();
    for (row, (_gene, model)) in rows.iter().enumerate() {
        let y = row as f64;
        let y_screen = map_y(y);
        context.set_source_rgb(LINE_COLOR.0, LINE_COLOR.1, LINE_COLOR.2);
        context.set_line_width(1.0 * PT_TO_PX);
        context.set_line_cap(LineCap::Square);
        context.move_to(map_x(model.start as f64), y_screen);
        context.line_to(map_x(model.end as f64), y_screen);
        let _ = context.stroke();
        for (exon_start, exon_end) in &model.exons {
            let left = map_x(*exon_start as f64);
            let right = map_x(*exon_end as f64);
            let top = map_y(y + 0.16);
            let bottom = map_y(y - 0.16);
            context.rectangle(
                left,
                top.min(bottom),
                (right - left).abs(),
                (bottom - top).abs(),
            );
            context.set_source_rgb(EXON_FILL.0, EXON_FILL.1, EXON_FILL.2);
            let _ = context.fill_preserve();
            context.set_source_rgb(EXON_EDGE.0, EXON_EDGE.1, EXON_EDGE.2);
            context.set_line_width(0.5 * PT_TO_PX);
            let _ = context.stroke();
        }
        let (tip, base) = arrow_geometry(model);
        let tip_x = map_x(tip);
        let base_x = map_x(base);
        context.set_source_rgb(EXON_FILL.0, EXON_FILL.1, EXON_FILL.2);
        context.set_line_width(1.0 * PT_TO_PX);
        context.move_to(base_x, map_y(y + 0.14));
        context.line_to(tip_x, y_screen);
        let _ = context.stroke();
        context.move_to(base_x, map_y(y - 0.14));
        context.line_to(tip_x, y_screen);
        let _ = context.stroke();
    }
    let _ = context.restore();

    for (row, model) in rows.iter().map(|(_gene, model)| model).enumerate() {
        let y = map_y(row as f64);
        context.set_source_rgb(BLACK.0, BLACK.1, BLACK.2);
        context.set_line_width(0.8 * PT_TO_PX);
        context.move_to(plot_left - tick_length, y);
        context.line_to(plot_left, y);
        let _ = context.stroke();
        draw_text_centered(
            &context,
            &y_labels[row],
            plot_left - tick_length - tick_pad,
            y,
            y_label_size,
            BLACK,
            TextAlign::Right,
        );
        let anchor = map_y(row as f64 + 0.32);
        let metrics = measure_text(&context, &model.id, transcript_label_size);
        let baseline = anchor - metrics.y_bearing - metrics.height;
        draw_text_baseline(
            &context,
            &model.id,
            map_x(model.start as f64),
            baseline,
            transcript_label_size,
            EXON_EDGE,
            TextAlign::Left,
        );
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

    drop(context);
    surface.flush();
    let mut file = File::create(out_png).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())
}

pub(crate) fn gene_structure_gxf(
    gxf_path: &Path,
    out_png: &Path,
    gene_ids: Option<&[String]>,
    max_genes: i64,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<GeneStructureStats, String> {
    if !gxf_path.is_file() {
        return Err(format!("Annotation not found: {}", gxf_path.display()));
    }
    let mut models = load_models(gxf_path)?;
    if let Some(gene_ids) = gene_ids {
        if !gene_ids.is_empty() {
            let wanted: HashSet<&str> = gene_ids.iter().map(String::as_str).collect();
            models.retain(|model| {
                wanted.contains(model.gene.as_str()) || wanted.contains(model.id.as_str())
            });
            if models.is_empty() {
                return Err("None of the listed genes were found.".to_string());
            }
        }
    }
    let mut by_gene: HashMap<String, Vec<GeneModel>> = HashMap::new();
    let mut gene_order: Vec<String> = Vec::new();
    for model in models {
        let gene = model.gene.clone();
        if !by_gene.contains_key(&gene) {
            gene_order.push(gene.clone());
        }
        by_gene.entry(gene).or_default().push(model);
    }
    if max_genes <= 0 {
        return Err("Max genes must be positive.".to_string());
    }
    gene_order.truncate(max_genes as usize);
    let mut rows: Vec<(String, GeneModel)> = Vec::new();
    for gene in &gene_order {
        if let Some(transcripts) = by_gene.get(gene) {
            for transcript in transcripts {
                rows.push((gene.clone(), transcript.clone()));
            }
        }
    }
    if rows.is_empty() {
        return Err("No genes to draw.".to_string());
    }
    render_gene_structure(&rows, out_png, title)?;
    log(&format!(
        "{PREFIX} {} gene(s), {} transcript(s)",
        gene_order.len(),
        rows.len()
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(GeneStructureStats {
        out_path: out_png.to_string_lossy().into_owned(),
        genes: gene_order.len(),
        transcripts: rows.len(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Gene Structure GTF/GFF page is missing widget #{name}"))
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
    let ids_textview = widget::<gtk::TextView>(builder, "ids_textview")?;
    let max_spin = widget::<gtk::SpinButton>(builder, "max_spin")?;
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
        "Save Gene Structure PNG",
    );
    bind_drop_target(&input_entry);
    bind_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let path = input_entry.text().trim().to_string();
        if path.is_empty() || !Path::new(&path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a GTF/GFF annotation."),
            );
            return;
        }
        let output = resolve_png_output(
            Path::new(&path),
            &output_entry.text(),
            "GeneStructure.png",
        );
        let buffer = ids_textview.buffer();
        let ids_text = buffer
            .text(&buffer.start_iter(), &buffer.end_iter(), true)
            .to_string();
        let gene_ids: Vec<String> = py_splitlines(&ids_text)
            .into_iter()
            .map(str::trim)
            .filter(|line| !line.is_empty())
            .map(str::to_string)
            .collect();
        let max_genes = max_spin.value() as i64;
        let title = title_entry.text().trim().to_string();
        append_log(
            &log_textview,
            &format!("{PREFIX} Reading {path} ..."),
        );
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                gene_structure_gxf(
                    Path::new(&path),
                    &output,
                    if gene_ids.is_empty() {
                        None
                    } else {
                        Some(&gene_ids)
                    },
                    max_genes,
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<GeneStructureStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Visualize Gene Structure (from GTF/GFF3 File)\nGenes: {}\nTranscripts: {}\nOutput: {}\n",
                            stats.genes, stats.transcripts, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Visualize Gene Structure\n\nError:\n{error}\n"),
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
            "gntools-rs-gene-gxf-{}-{}-{}",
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

    fn sample_gff3(work: &Path) -> PathBuf {
        let path = work.join("annotation.gff3");
        fs::write(
            &path,
            concat!(
                "##gff-version 3\n",
                "chr1\t.\tgene\t100\t900\t.\t+\t.\tID=G1\n",
                "chr1\t.\tmRNA\t100\t900\t.\t+\t.\tID=T1;Parent=G1\n",
                "chr1\t.\texon\t100\t200\t.\t+\t.\tParent=T1\n",
                "chr1\t.\texon\t300\t900\t.\t+\t.\tParent=T1\n",
                "chr1\t.\tmRNA\t100\t900\t.\t+\t.\tID=T2;Parent=G1\n",
                "chr1\t.\texon\t100\t350\t.\t+\t.\tParent=T2\n",
                "chr1\t.\texon\t500\t900\t.\t+\t.\tParent=T2\n",
                "chr2\t.\tgene\t50\t400\t.\t-\t.\tID=G2\n",
                "chr2\t.\tmRNA\t50\t400\t.\t-\t.\tID=T3;Parent=G2\n",
                "chr2\t.\texon\t50\t200\t.\t-\t.\tParent=T3\n",
                "chr2\t.\texon\t250\t400\t.\t-\t.\tParent=T3\n",
            ),
        )
        .unwrap();
        path
    }

    #[test]
    fn groups_filters_and_limits_transcripts() {
        let work = temp_dir("render");
        let gff = sample_gff3(&work);
        let output = work.join("all.png");
        let mut logs = Vec::new();
        let stats = gene_structure_gxf(&gff, &output, None, 40, "Gene Structure", &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.genes, 2);
        assert_eq!(stats.transcripts, 3);
        assert_eq!(stats.out_path, output.to_string_lossy());
        assert_eq!(png_dimensions(&output), (1500, 429));
        assert_eq!(
            logs,
            vec![
                "[GeneStructure] 2 gene(s), 3 transcript(s)".to_string(),
                format!("[GeneStructure] Wrote {}", output.display()),
            ]
        );

        let filtered = work.join("filtered.png");
        let stats = gene_structure_gxf(
            &gff,
            &filtered,
            Some(&["G2".to_string()]),
            40,
            "",
            &mut |_| {},
        )
        .unwrap();
        assert_eq!(stats.genes, 1);
        assert_eq!(stats.transcripts, 1);
        assert_eq!(png_dimensions(&filtered), (1500, 360));

        let limited = work.join("limited.png");
        let stats =
            gene_structure_gxf(&gff, &limited, None, 1, "Gene Structure", &mut |_| {}).unwrap();
        assert_eq!(stats.genes, 1);
        assert_eq!(stats.transcripts, 2);
        assert_eq!(png_dimensions(&limited), (1500, 366));

        let error = gene_structure_gxf(
            &gff,
            &work.join("bad.png"),
            Some(&["Missing".to_string()]),
            40,
            "",
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(error, "None of the listed genes were found.");
        let error =
            gene_structure_gxf(&gff, &work.join("bad.png"), None, 0, "", &mut |_| {}).unwrap_err();
        assert_eq!(error, "Max genes must be positive.");
        let error = gene_structure_gxf(
            &work.join("missing.gff3"),
            &work.join("bad.png"),
            None,
            40,
            "",
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(
            error,
            format!(
                "Annotation not found: {}",
                work.join("missing.gff3").display()
            )
        );
        let _ = fs::remove_dir_all(work);
    }
}
