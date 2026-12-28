use std::path::Path;
use std::sync::mpsc;

use gtk::cairo::{Context, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::biosequence_common::{TextAlign, draw_text_baseline, measure_text, resolve_png_output};
use super::chromosome_common::{
    GeneRecord, TextVertical, chromosome_layout, draw_polygon, draw_text_rotated, read_genes,
    save_png,
};

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[CircleGeneView]";
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const BAR_FILL: (f64, f64, f64) = (222.0 / 255.0, 221.0 / 255.0, 218.0 / 255.0);
const BAR_EDGE: (f64, f64, f64) = (119.0 / 255.0, 118.0 / 255.0, 123.0 / 255.0);
const GENE_COLOR: (f64, f64, f64) = (28.0 / 255.0, 113.0 / 255.0, 216.0 / 255.0);
const GENE_LABEL_COLOR: (f64, f64, f64) = (26.0 / 255.0, 95.0 / 255.0, 180.0 / 255.0);

#[derive(Debug, Clone)]
pub(crate) struct CircleGeneStats {
    pub(crate) out_path: String,
    pub(crate) genes: usize,
    pub(crate) chromosomes: usize,
}

fn render_circle_gene_view(
    genes: &[GeneRecord],
    out_png: &Path,
    show_labels: bool,
    title: &str,
) -> Result<(), String> {
    let (chromosomes, lengths) = chromosome_layout(genes);
    let count = chromosomes.len();
    let width = (7.2 * DPI).round() as i32;
    let height = (7.2 * DPI).round() as i32;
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
    let title_pad = 16.0 * PT_TO_PX;
    let top_margin = match &title_metrics {
        Some(metrics) => figure_pad + (-metrics.y_bearing) + title_pad,
        None => figure_pad,
    };
    let available_width = width_f - 2.0 * figure_pad;
    let available_height = height_f - top_margin - figure_pad;
    let side = available_width.min(available_height);
    let center_x = width_f / 2.0;
    let center_y = top_margin + available_height / 2.0;
    let scale = side / (2.0 * 1.55);

    let total: f64 = lengths.values().map(|length| (*length).max(1) as f64).sum();
    let gap = if count > 1 { 2.0_f64.to_radians() } else { 0.0 };
    let available = 2.0 * std::f64::consts::PI - gap * count as f64;
    let mut start_angle = std::f64::consts::FRAC_PI_2;
    let point = |angle: f64, radius: f64| {
        (
            center_x + radius * angle.sin() * scale,
            center_y - radius * angle.cos() * scale,
        )
    };

    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let mut chromosome_labels = Vec::new();
    let mut gene_labels = Vec::new();
    for chromosome in &chromosomes {
        let length = lengths.get(chromosome).copied().unwrap_or(1).max(1) as f64;
        let span = available * (length / total);
        let end_angle = start_angle + span;
        let steps = (((end_angle - start_angle) / 0.02).ceil() as usize).max(8);
        let mut points = Vec::with_capacity(steps + 1);
        points.push((center_x, center_y));
        for index in 0..=steps {
            let angle = start_angle + (end_angle - start_angle) * index as f64 / steps as f64;
            points.push(point(angle, 1.0));
        }
        draw_polygon(&context, &points);
        context.set_source_rgb(BAR_FILL.0, BAR_FILL.1, BAR_FILL.2);
        let _ = context.fill_preserve();
        context.set_source_rgb(BAR_EDGE.0, BAR_EDGE.1, BAR_EDGE.2);
        context.set_line_width(0.8 * PT_TO_PX);
        let _ = context.stroke();
        for gene in genes.iter().filter(|gene| &gene.chromosome == chromosome) {
            let middle = (gene.start + gene.end) as f64 / 2.0;
            let fraction = middle / length;
            let angle = start_angle + span * fraction;
            let inner = point(angle, 1.0);
            let outer = point(angle, 1.12);
            context.set_source_rgb(GENE_COLOR.0, GENE_COLOR.1, GENE_COLOR.2);
            context.set_line_width(1.2 * PT_TO_PX);
            context.move_to(inner.0, inner.1);
            context.line_to(outer.0, outer.1);
            let _ = context.stroke();
            if show_labels {
                gene_labels.push((
                    gene.id.clone(),
                    point(angle, 1.22),
                    90.0 - angle.to_degrees(),
                ));
            }
        }
        let middle = start_angle + span / 2.0;
        chromosome_labels.push((chromosome.clone(), point(middle, 1.38)));
        start_angle = end_angle + gap;
    }

    for (label, position, rotation) in gene_labels {
        draw_text_rotated(
            &context,
            &label,
            position.0,
            position.1,
            4.5 * PT_TO_PX,
            GENE_LABEL_COLOR,
            rotation,
            TextAlign::Center,
            TextVertical::Bottom,
            false,
        );
    }
    for (label, position) in chromosome_labels {
        draw_text_rotated(
            &context,
            &label,
            position.0,
            position.1,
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

pub(crate) fn circle_gene_view(
    table_path: &Path,
    out_png: &Path,
    has_header: bool,
    show_labels: bool,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<CircleGeneStats, String> {
    if !table_path.is_file() {
        return Err(format!("Table not found: {}", table_path.display()));
    }
    let genes = read_genes(table_path, has_header, log)?;
    let (chromosomes, _lengths) = chromosome_layout(&genes);
    render_circle_gene_view(&genes, out_png, show_labels, title)?;
    log(&format!(
        "{PREFIX} {} gene(s) on {} chromosome(s)",
        genes.len(),
        chromosomes.len()
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(CircleGeneStats {
        out_path: out_png.display().to_string(),
        genes: genes.len(),
        chromosomes: chromosomes.len(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Circle Gene View page is missing widget #{name}"))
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
    let header_check = widget::<gtk::CheckButton>(builder, "header_check")?;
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
        "Select Gene Table",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Circle Gene View PNG",
    );
    for entry in [&input_entry, &output_entry] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let table = input_entry.text().trim().to_string();
        if table.is_empty() || !Path::new(&table).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a gene table."),
            );
            return;
        }
        let output = resolve_png_output(
            Path::new(&table),
            &output_entry.text(),
            "CircleGeneView.png",
        );
        let has_header = header_check.is_active();
        let show_labels = labels_check.is_active();
        let title = title_entry.text().trim().to_string();
        append_log(&log_textview, &format!("{PREFIX} Drawing {table} ..."));
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                circle_gene_view(
                    Path::new(&table),
                    &output,
                    has_header,
                    show_labels,
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<CircleGeneStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Circle Gene View\nGenes: {}\nChromosomes: {}\nOutput: {}\n",
                            stats.genes, stats.chromosomes, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Circle Gene View\n\nError:\n{error}\n"),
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
            "gntools-rs-circle-gene-{}-{}-{}",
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
    fn renders_circular_gene_view() {
        let work = temp_dir("render");
        let table = work.join("genes.tsv");
        fs::write(
            &table,
            "chr\tstart\tend\tid\nchr1\t100\t900\tGeneA\nchr1\t2000\t2600\tGeneB\nchr2\t300\t700\tGeneC\n",
        )
        .unwrap();
        let output = work.join("out.png");
        let mut logs = Vec::new();
        let stats = circle_gene_view(
            &table,
            &output,
            true,
            true,
            "Circle Gene View",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.genes, 3);
        assert_eq!(stats.chromosomes, 2);
        assert_eq!(png_dimensions(&output), (1080, 1080));
        assert!(logs.contains(&"[CircleGeneView] 3 gene(s) on 2 chromosome(s)".to_string()));
        assert!(logs.contains(&format!("[CircleGeneView] Wrote {}", output.display())));
        let _ = fs::remove_dir_all(work);
    }
}
