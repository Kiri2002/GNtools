use std::collections::HashMap;
use std::fs::File;
use std::path::Path;
use std::sync::mpsc;

use gtk::cairo::{Context, Format, ImageSurface, LineCap};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::biosequence_common::{
    Domain, TextAlign, draw_text_baseline, draw_text_centered, draw_text_top_centered, format_tick,
    label_palette, measure_text, nice_ticks, read_domains, read_renaming, read_tree_order,
    resolve_png_output,
};
use super::gene_structure_common::{GeneModel, load_models};

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[GeneStructureAdvanced]";
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const EXON_FILL: (f64, f64, f64) = (28.0 / 255.0, 113.0 / 255.0, 216.0 / 255.0);
const EXON_EDGE: (f64, f64, f64) = (26.0 / 255.0, 95.0 / 255.0, 180.0 / 255.0);
const DOMAIN_EDGE: (f64, f64, f64) = (36.0 / 255.0, 31.0 / 255.0, 49.0 / 255.0);
const INTRON_COLOR: (f64, f64, f64) = (119.0 / 255.0, 118.0 / 255.0, 123.0 / 255.0);
const EXON_NUMBER_COLOR: (f64, f64, f64) = (94.0 / 255.0, 92.0 / 255.0, 100.0 / 255.0);
const DOMAIN_LABEL_COLOR: (f64, f64, f64) = (61.0 / 255.0, 56.0 / 255.0, 70.0 / 255.0);

#[derive(Debug, Clone)]
pub(crate) struct AdvancedStats {
    pub(crate) out_path: String,
    pub(crate) genes: usize,
    pub(crate) domains: usize,
}

enum VerticalAnchor {
    Center,
    Bottom,
    Top,
}

struct TextAnnotation {
    text: String,
    x: f64,
    y: f64,
    size: f64,
    color: (f64, f64, f64),
    align: TextAlign,
    vertical: VerticalAnchor,
}

fn aa_to_genome(position: i64, coding: i64, exons: &[(i64, i64)], end: i64) -> i64 {
    let base = (position.max(1) * 3).min(coding);
    let mut walked = 0i64;
    for (exon_start, exon_end) in exons {
        let length = exon_end - exon_start + 1;
        if walked + length >= base {
            return exon_start + (base - walked) - 1;
        }
        walked += length;
    }
    end
}

#[allow(clippy::too_many_arguments)]
fn render_advanced(
    gene_order: &[String],
    by_gene: &HashMap<String, Vec<GeneModel>>,
    renaming: &HashMap<String, String>,
    domains: &HashMap<String, Vec<Domain>>,
    palette: &HashMap<String, (f64, f64, f64)>,
    global_max_end: i64,
    out_png: &Path,
    title: &str,
    show_exon_numbers: bool,
    show_strand: bool,
    show_domain_labels: bool,
) -> Result<(), String> {
    let gene_count = gene_order.len();
    let height_in = 2.5_f64.max(0.62 * gene_count as f64 + 1.6);
    let width = (11.0 * DPI).round() as i32;
    let height = (height_in * DPI).round() as i32;
    let width_f = f64::from(width);
    let height_f = f64::from(height);
    let x_max = global_max_end.max(1) as f64 * 1.02;
    let (x_ticks, x_step) = nice_ticks(0.0, x_max, 6);

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_size = 12.0 * PT_TO_PX;
    let axis_label_size = 10.0 * PT_TO_PX;
    let tick_label_size = 10.0 * PT_TO_PX;
    let gene_label_size = 7.0 * PT_TO_PX;
    let exon_number_size = 5.0 * PT_TO_PX;
    let domain_label_size = 4.5 * PT_TO_PX;
    let title_metrics = (!title.is_empty()).then(|| measure_text(&scratch, title, title_size));
    let x_label_metrics = measure_text(&scratch, "Genome position (bp)", axis_label_size);
    let max_tick_height = x_ticks
        .iter()
        .map(|value| measure_text(&scratch, &format_tick(*value, x_step), tick_label_size).height)
        .fold(0.0_f64, f64::max);
    let max_gene_label_width = gene_order
        .iter()
        .map(|gene| {
            measure_text(
                &scratch,
                renaming.get(gene).map(String::as_str).unwrap_or(gene),
                gene_label_size,
            )
            .width
        })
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
    let left_margin = figure_pad + max_gene_label_width + 0.08 * DPI;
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
    let map_x = |value: f64| plot_left + value / x_max * plot_width;
    let map_y = |value: f64| plot_bottom - value / (gene_count as f64 + 1.0) * plot_height;

    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let mut annotations: Vec<TextAnnotation> = Vec::new();
    let _ = context.save();
    context.rectangle(plot_left, plot_top, plot_width, plot_height);
    context.clip();
    for (row, gene) in gene_order.iter().enumerate() {
        let y = gene_count as f64 - row as f64;
        let Some(transcripts) = by_gene.get(gene) else {
            continue;
        };
        let span_start = transcripts
            .iter()
            .map(|model| model.start)
            .min()
            .unwrap_or(0) as f64;
        let span_end = transcripts.iter().map(|model| model.end).max().unwrap_or(0) as f64;
        let display_name = renaming.get(gene).cloned().unwrap_or_else(|| gene.clone());
        annotations.push(TextAnnotation {
            text: display_name,
            x: span_start - (span_end - span_start) * 0.02,
            y,
            size: gene_label_size,
            color: BLACK,
            align: TextAlign::Right,
            vertical: VerticalAnchor::Center,
        });
        for model in transcripts {
            let exon_y = y + 0.08;
            for (index, (start, end)) in model.exons.iter().enumerate() {
                let left = map_x(*start as f64);
                let right = map_x(*end as f64);
                let top = map_y(exon_y + 0.09);
                let bottom = map_y(exon_y - 0.09);
                context.rectangle(
                    left,
                    top.min(bottom),
                    (right - left).abs(),
                    (bottom - top).abs(),
                );
                context.set_source_rgb(EXON_FILL.0, EXON_FILL.1, EXON_FILL.2);
                let _ = context.fill_preserve();
                context.set_source_rgb(EXON_EDGE.0, EXON_EDGE.1, EXON_EDGE.2);
                context.set_line_width(0.4 * PT_TO_PX);
                let _ = context.stroke();
                if show_exon_numbers {
                    annotations.push(TextAnnotation {
                        text: (index + 1).to_string(),
                        x: (*start + *end) as f64 / 2.0,
                        y: exon_y + 0.13,
                        size: exon_number_size,
                        color: EXON_NUMBER_COLOR,
                        align: TextAlign::Center,
                        vertical: VerticalAnchor::Bottom,
                    });
                }
            }
            if model.exons.len() > 1 {
                context.set_source_rgb(INTRON_COLOR.0, INTRON_COLOR.1, INTRON_COLOR.2);
                context.set_line_width(0.7 * PT_TO_PX);
                context.set_line_cap(LineCap::Square);
                context.move_to(map_x(model.start as f64), map_y(exon_y));
                context.line_to(map_x(model.end as f64), map_y(exon_y));
                let _ = context.stroke();
                if show_strand && model.strand == "-" {
                    let span = (model.end - model.start) as f64;
                    for fraction in [0.3, 0.5, 0.7] {
                        let x = model.start as f64 + span * fraction;
                        let arrow_x = map_x(x);
                        let tip_x = map_x(x - span * 0.01);
                        context.move_to(arrow_x, map_y(exon_y + 0.06));
                        context.line_to(arrow_x, map_y(exon_y - 0.06));
                        context.line_to(tip_x, map_y(exon_y));
                        context.close_path();
                        context.set_source_rgb(INTRON_COLOR.0, INTRON_COLOR.1, INTRON_COLOR.2);
                        let _ = context.fill();
                    }
                }
            }
            let mut model_domains: Vec<&Domain> = Vec::new();
            if let Some(items) = domains.get(&model.id) {
                model_domains.extend(items.iter());
            }
            if let Some(items) = domains.get(&model.gene) {
                model_domains.extend(items.iter());
            }
            if model_domains.is_empty() {
                continue;
            }
            model_domains.sort_by(|left, right| {
                (left.start, left.end, left.label.as_str()).cmp(&(
                    right.start,
                    right.end,
                    right.label.as_str(),
                ))
            });
            let coding = model
                .exons
                .iter()
                .map(|(start, end)| end - start + 1)
                .sum::<i64>()
                .max(1);
            let protein_length = (coding / 3).max(1);
            let span = (model.end - model.start).max(1) as f64;
            for domain in model_domains {
                let start = domain.start.max(1).min(protein_length);
                let end = (start + 1).max(domain.end.min(protein_length));
                let domain_x1 = aa_to_genome(start, coding, &model.exons, model.end) as f64;
                let domain_x2 = aa_to_genome(end, coding, &model.exons, model.end) as f64;
                let left = map_x(domain_x1);
                let width = (domain_x2 - domain_x1).max(span * 0.01);
                let right = map_x(domain_x1 + width);
                let top = map_y(exon_y - 0.18);
                let bottom = map_y(exon_y - 0.34);
                context.rectangle(
                    left,
                    top.min(bottom),
                    (right - left).abs(),
                    (bottom - top).abs(),
                );
                let color = palette
                    .get(&domain.label)
                    .copied()
                    .unwrap_or((0.0, 0.0, 0.0));
                context.set_source_rgb(color.0, color.1, color.2);
                let _ = context.fill_preserve();
                context.set_source_rgb(DOMAIN_EDGE.0, DOMAIN_EDGE.1, DOMAIN_EDGE.2);
                context.set_line_width(0.3 * PT_TO_PX);
                let _ = context.stroke();
                if show_domain_labels && (end - start) as f64 >= protein_length as f64 * 0.05 {
                    annotations.push(TextAnnotation {
                        text: domain.label.clone(),
                        x: (domain_x1 + domain_x2) / 2.0,
                        y: exon_y - 0.38,
                        size: domain_label_size,
                        color: DOMAIN_LABEL_COLOR,
                        align: TextAlign::Center,
                        vertical: VerticalAnchor::Top,
                    });
                }
            }
        }
    }
    let _ = context.restore();

    context.set_source_rgb(BLACK.0, BLACK.1, BLACK.2);
    context.set_line_width(0.8 * PT_TO_PX);
    context.rectangle(plot_left, plot_top, plot_width, plot_height);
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

    for annotation in &annotations {
        let x = map_x(annotation.x);
        let y = map_y(annotation.y);
        let metrics = measure_text(&context, &annotation.text, annotation.size);
        let baseline = match annotation.vertical {
            VerticalAnchor::Center => y - metrics.y_bearing - metrics.height / 2.0,
            VerticalAnchor::Bottom => y - metrics.y_bearing - metrics.height,
            VerticalAnchor::Top => y - metrics.y_bearing,
        };
        draw_text_baseline(
            &context,
            &annotation.text,
            x,
            baseline,
            annotation.size,
            annotation.color,
            annotation.align,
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
        "Genome position (bp)",
        (plot_left + plot_right) / 2.0,
        plot_bottom + tick_length + tick_pad + max_tick_height + label_pad,
        axis_label_size,
        BLACK,
    );

    if !palette.is_empty() {
        let mut entries: Vec<(&String, &(f64, f64, f64))> = palette.iter().collect();
        entries.sort_by(|left, right| left.0.cmp(right.0));
        let legend_label_width = entries
            .iter()
            .map(|(label, _color)| measure_text(&context, label, 6.0 * PT_TO_PX).width)
            .fold(0.0_f64, f64::max);
        let legend_label_height = entries
            .iter()
            .map(|(label, _color)| measure_text(&context, label, 6.0 * PT_TO_PX).height)
            .fold(0.0_f64, f64::max);
        let legend_size = 6.0 * PT_TO_PX;
        let marker_size = 7.0 * PT_TO_PX;
        let marker_pad = 4.0;
        let row_height = (marker_size + 2.0).max(legend_label_height + 2.0);
        let legend_width = marker_size + marker_pad + legend_label_width;
        let legend_right = plot_right - 10.0;
        let legend_left = legend_right - legend_width;
        let legend_bottom = plot_bottom - 10.0;
        let legend_top = legend_bottom - row_height * entries.len() as f64;
        for (index, (label, color)) in entries.iter().enumerate() {
            let center_y = legend_top + (index as f64 + 0.5) * row_height;
            context.set_source_rgb(color.0, color.1, color.2);
            context.rectangle(
                legend_left,
                center_y - marker_size / 2.0,
                marker_size,
                marker_size,
            );
            let _ = context.fill_preserve();
            context.set_source_rgb(DOMAIN_EDGE.0, DOMAIN_EDGE.1, DOMAIN_EDGE.2);
            context.set_line_width(1.0 * PT_TO_PX);
            let _ = context.stroke();
            draw_text_centered(
                &context,
                label,
                legend_left + marker_size + marker_pad,
                center_y,
                legend_size,
                BLACK,
                TextAlign::Left,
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

#[allow(clippy::too_many_arguments)]
pub(crate) fn gene_structure_advanced(
    gxf_path: &Path,
    out_png: &Path,
    domain_file: &str,
    domain_text: &str,
    renaming_file: &str,
    tree_file: &str,
    max_genes: usize,
    show_exon_numbers: bool,
    show_strand: bool,
    show_domain_labels: bool,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<AdvancedStats, String> {
    if !gxf_path.is_file() {
        return Err(format!("Annotation not found: {}", gxf_path.display()));
    }
    let models = load_models(gxf_path)?;
    let renaming = read_renaming(renaming_file)?;
    let domains = read_domains(domain_file, domain_text)?;
    let tree_order = read_tree_order(tree_file)?;
    let mut by_gene: HashMap<String, Vec<GeneModel>> = HashMap::new();
    let mut gene_order: Vec<String> = Vec::new();
    let mut global_max_end = 0i64;
    for model in models {
        global_max_end = global_max_end.max(model.end);
        let gene = model.gene.clone();
        if !by_gene.contains_key(&gene) {
            gene_order.push(gene.clone());
        }
        by_gene.entry(gene).or_default().push(model);
    }
    if !tree_order.is_empty() {
        let mut ordered: Vec<String> = tree_order
            .iter()
            .filter(|gene| by_gene.contains_key(*gene))
            .cloned()
            .collect();
        for gene in &gene_order {
            if !ordered.contains(gene) {
                ordered.push(gene.clone());
            }
        }
        gene_order = ordered;
    }
    if gene_order.len() > max_genes {
        log(&format!("{PREFIX} Keeping the first {max_genes} genes"));
        gene_order.truncate(max_genes);
    }
    let mut labels: Vec<&str> = Vec::new();
    let mut domain_rows = 0usize;
    for gene in &gene_order {
        if let Some(transcripts) = by_gene.get(gene) {
            for model in transcripts {
                for identifier in [&model.id, &model.gene] {
                    if let Some(items) = domains.get(identifier) {
                        domain_rows += items.len();
                        labels.extend(items.iter().map(|domain| domain.label.as_str()));
                    }
                }
            }
        }
    }
    let palette = label_palette(labels, 0.6, 0.82);
    render_advanced(
        &gene_order,
        &by_gene,
        &renaming,
        &domains,
        &palette,
        global_max_end,
        out_png,
        title,
        show_exon_numbers,
        show_strand,
        show_domain_labels,
    )?;
    log(&format!(
        "{PREFIX} {} gene(s), {domain_rows} domain(s)",
        gene_order.len()
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(AdvancedStats {
        out_path: out_png.to_string_lossy().into_owned(),
        genes: gene_order.len(),
        domains: domain_rows,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Gene Structure Advanced page is missing widget #{name}"))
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
    let gxf_entry = widget::<gtk::Entry>(builder, "gxf_entry")?;
    let gxf_btn = widget::<gtk::Button>(builder, "gxf_btn")?;
    let domain_entry = widget::<gtk::Entry>(builder, "domain_entry")?;
    let domain_btn = widget::<gtk::Button>(builder, "domain_btn")?;
    let domain_textview = widget::<gtk::TextView>(builder, "domain_textview")?;
    let renaming_entry = widget::<gtk::Entry>(builder, "renaming_entry")?;
    let renaming_btn = widget::<gtk::Button>(builder, "renaming_btn")?;
    let tree_entry = widget::<gtk::Entry>(builder, "tree_entry")?;
    let tree_btn = widget::<gtk::Button>(builder, "tree_btn")?;
    let max_spin = widget::<gtk::SpinButton>(builder, "max_spin")?;
    let exon_check = widget::<gtk::CheckButton>(builder, "exon_check")?;
    let strand_check = widget::<gtk::CheckButton>(builder, "strand_check")?;
    let gradient_check = widget::<gtk::CheckButton>(builder, "gradient_check")?;
    let title_entry = widget::<gtk::Entry>(builder, "title_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &gxf_btn,
        &gxf_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Annotation",
    );
    super::file_chooser::bind_entry_chooser(
        &domain_btn,
        &domain_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Domain List",
    );
    super::file_chooser::bind_entry_chooser(
        &renaming_btn,
        &renaming_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Renaming Map",
    );
    super::file_chooser::bind_entry_chooser(
        &tree_btn,
        &tree_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Newick Tree",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Figure",
    );
    for entry in [
        &gxf_entry,
        &domain_entry,
        &renaming_entry,
        &tree_entry,
        &output_entry,
    ] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let gxf = gxf_entry.text().trim().to_string();
        if gxf.is_empty() || !Path::new(&gxf).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select an annotation."),
            );
            return;
        }
        let domain_file = domain_entry.text().trim().to_string();
        if !domain_file.is_empty() && !Path::new(&domain_file).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: domain file not found."),
            );
            return;
        }
        let buffer = domain_textview.buffer();
        let mut domain_text = buffer
            .text(&buffer.start_iter(), &buffer.end_iter(), true)
            .to_string();
        if !domain_file.is_empty() {
            domain_text.clear();
        }
        let renaming_file = renaming_entry.text().trim().to_string();
        if !renaming_file.is_empty() && !Path::new(&renaming_file).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: renaming file not found."),
            );
            return;
        }
        let tree_file = tree_entry.text().trim().to_string();
        if !tree_file.is_empty() && !Path::new(&tree_file).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: tree file not found."),
            );
            return;
        }
        let output = resolve_png_output(
            Path::new(&gxf),
            &output_entry.text(),
            "GeneStructureAdvanced.png",
        );
        let max_genes = max_spin.value().max(0.0) as usize;
        let show_exon_numbers = exon_check.is_active();
        let show_strand = strand_check.is_active();
        let show_domain_labels = gradient_check.is_active();
        let title = title_entry.text().trim().to_string();
        append_log(&log_textview, &format!("{PREFIX} Drawing ..."));
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                gene_structure_advanced(
                    Path::new(&gxf),
                    &output,
                    &domain_file,
                    &domain_text,
                    &renaming_file,
                    &tree_file,
                    max_genes,
                    show_exon_numbers,
                    show_strand,
                    show_domain_labels,
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<AdvancedStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Gene Structure View (Advanced)\nGenes: {}\nDomains: {}\nOutput: {}\n",
                            stats.genes, stats.domains, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Gene Structure View (Advanced)\n\nError:\n{error}\n"),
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
            "gntools-rs-gene-advanced-{}-{}-{}",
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

    fn sample_files(work: &Path) -> (PathBuf, PathBuf) {
        let gff = work.join("annotation.gff3");
        fs::write(
            &gff,
            concat!(
                "##gff-version 3\n",
                "chr1\t.\tgene\t1000\t2000\t.\t+\t.\tID=G1\n",
                "chr1\t.\tmRNA\t1000\t2000\t.\t+\t.\tID=T1;Parent=G1\n",
                "chr1\t.\texon\t1000\t1200\t.\t+\t.\tParent=T1\n",
                "chr1\t.\texon\t1401\t1800\t.\t+\t.\tParent=T1\n",
                "chr2\t.\tgene\t500\t1500\t.\t-\t.\tID=G2\n",
                "chr2\t.\tmRNA\t500\t1500\t.\t-\t.\tID=T2;Parent=G2\n",
                "chr2\t.\texon\t500\t800\t.\t-\t.\tParent=T2\n",
                "chr2\t.\texon\t1001\t1500\t.\t-\t.\tParent=T2\n",
            ),
        )
        .unwrap();
        let tree = work.join("tree.nwk");
        fs::write(&tree, "(G2:0.1,G1:0.2);").unwrap();
        (gff, tree)
    }

    #[test]
    fn orders_genes_and_maps_domains() {
        let work = temp_dir("render");
        let (gff, tree) = sample_files(&work);
        let renaming = work.join("renaming.tsv");
        fs::write(&renaming, "G1\tGeneOne\n").unwrap();
        let output = work.join("all.png");
        let mut logs = Vec::new();
        let stats = gene_structure_advanced(
            &gff,
            &output,
            "",
            "T1 10 50 D1\nG1 60 80 D2\nT2 1 10 E1\n",
            &renaming.to_string_lossy(),
            &tree.to_string_lossy(),
            40,
            true,
            true,
            true,
            "Advanced Test",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.genes, 2);
        assert_eq!(stats.domains, 3);
        assert_eq!(stats.out_path, output.to_string_lossy());
        assert_eq!(png_dimensions(&output), (1650, 426));
        assert_eq!(
            logs,
            vec![
                "[GeneStructureAdvanced] 2 gene(s), 3 domain(s)".to_string(),
                format!("[GeneStructureAdvanced] Wrote {}", output.display()),
            ]
        );

        let limited = work.join("limited.png");
        let mut limited_logs = Vec::new();
        let stats = gene_structure_advanced(
            &gff,
            &limited,
            "",
            "T1 10 50 D1\nG1 60 80 D2\nT2 1 10 E1\n",
            "",
            &tree.to_string_lossy(),
            1,
            false,
            false,
            false,
            "",
            &mut |message| limited_logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.genes, 1);
        assert_eq!(stats.domains, 1);
        assert_eq!(png_dimensions(&limited), (1650, 375));
        assert_eq!(
            limited_logs,
            vec![
                "[GeneStructureAdvanced] Keeping the first 1 genes".to_string(),
                "[GeneStructureAdvanced] 1 gene(s), 1 domain(s)".to_string(),
                format!("[GeneStructureAdvanced] Wrote {}", limited.display()),
            ]
        );

        let error = gene_structure_advanced(
            &work.join("missing.gff3"),
            &work.join("bad.png"),
            "",
            "",
            "",
            "",
            40,
            true,
            true,
            true,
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
