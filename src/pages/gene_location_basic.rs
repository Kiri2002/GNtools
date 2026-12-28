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
use super::chromosome_common::{
    GeneRecord, TextVertical, chromosome_layout, draw_text_rotated, read_genes, save_png,
};

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[GeneLocation]";
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const BAR_FILL: (f64, f64, f64) = (222.0 / 255.0, 221.0 / 255.0, 218.0 / 255.0);
const BAR_EDGE: (f64, f64, f64) = (119.0 / 255.0, 118.0 / 255.0, 123.0 / 255.0);
const GENE_COLOR: (f64, f64, f64) = (28.0 / 255.0, 113.0 / 255.0, 216.0 / 255.0);
const GENE_LABEL_COLOR: (f64, f64, f64) = (26.0 / 255.0, 95.0 / 255.0, 180.0 / 255.0);

#[derive(Debug, Clone)]
pub(crate) struct GeneLocationStats {
    pub(crate) out_path: String,
    pub(crate) genes: usize,
    pub(crate) chromosomes: usize,
}

fn render_gene_location(
    genes: &[GeneRecord],
    out_png: &Path,
    show_labels: bool,
    title: &str,
) -> Result<(), String> {
    let (chromosomes, lengths) = chromosome_layout(genes);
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
    let gene_label_size = 6.0 * PT_TO_PX;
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

    let _ = context.save();
    context.rectangle(plot_left, plot_top, plot_width, plot_height);
    context.clip();
    for (row, chromosome) in chromosomes.iter().enumerate() {
        let y = count as f64 - row as f64 - 1.0;
        let length = lengths.get(chromosome).copied().unwrap_or(0).max(1) as f64;
        let left = map_x(0.0);
        let right = map_x(length);
        let top = map_y(y + 0.18);
        let bottom = map_y(y - 0.18);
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
        for gene in genes.iter().filter(|gene| &gene.chromosome == chromosome) {
            let position = (gene.start + gene.end) as f64 / 2.0;
            let x = map_x(position);
            context.set_source_rgb(GENE_COLOR.0, GENE_COLOR.1, GENE_COLOR.2);
            context.set_line_width(1.6 * PT_TO_PX);
            context.move_to(x, map_y(y - 0.18));
            context.line_to(x, map_y(y + 0.18));
            let _ = context.stroke();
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
        for gene in genes.iter().filter(|gene| &gene.chromosome == chromosome) {
            if !show_labels {
                continue;
            }
            let position = (gene.start + gene.end) as f64 / 2.0;
            draw_text_rotated(
                &context,
                &gene.id,
                map_x(position),
                map_y(y + 0.28),
                gene_label_size,
                GENE_LABEL_COLOR,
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

pub(crate) fn gene_location_basic(
    table_path: &Path,
    out_png: &Path,
    has_header: bool,
    show_labels: bool,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<GeneLocationStats, String> {
    if !table_path.is_file() {
        return Err(format!("Table not found: {}", table_path.display()));
    }
    let genes = read_genes(table_path, has_header, log)?;
    let (chromosomes, _lengths) = chromosome_layout(&genes);
    render_gene_location(&genes, out_png, show_labels, title)?;
    log(&format!(
        "{PREFIX} {} gene(s) on {} chromosome(s)",
        genes.len(),
        chromosomes.len()
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(GeneLocationStats {
        out_path: out_png.display().to_string(),
        genes: genes.len(),
        chromosomes: chromosomes.len(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Gene Location Basic page is missing widget #{name}"))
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
        "Save Gene Location PNG",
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
        let output = resolve_png_output(Path::new(&table), &output_entry.text(), "GeneLocation.png");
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
                gene_location_basic(
                    Path::new(&table),
                    &output,
                    has_header,
                    show_labels,
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<GeneLocationStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Gene Location Visualize (Basic)\nGenes: {}\nChromosomes: {}\nOutput: {}\n",
                            stats.genes, stats.chromosomes, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Gene Location Visualize (Basic)\n\nError:\n{error}\n"),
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
            "gntools-rs-gene-location-{}-{}-{}",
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
    fn renders_gene_location_chromosomes() {
        let work = temp_dir("render");
        let table = work.join("genes.tsv");
        fs::write(
            &table,
            "chr\tstart\tend\tid\nchr1\t100\t900\tGeneA\nchr1\t2000\t2600\tGeneB\nchr2\t300\t700\tGeneC\n",
        )
        .unwrap();
        let output = work.join("out.png");
        let mut logs = Vec::new();
        let stats = gene_location_basic(
            &table,
            &output,
            true,
            true,
            "Gene Location",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.genes, 3);
        assert_eq!(stats.chromosomes, 2);
        assert_eq!(png_dimensions(&output), (1500, 450));
        assert!(logs.contains(&"[GeneLocation] 3 gene(s) on 2 chromosome(s)".to_string()));
        assert!(logs.contains(&format!("[GeneLocation] Wrote {}", output.display())));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn reports_missing_gene_table() {
        let work = temp_dir("missing");
        let table = work.join("missing.tsv");
        let output = work.join("out.png");
        let mut log = |_message: &str| {};
        assert_eq!(
            gene_location_basic(&table, &output, true, true, "Gene Location", &mut log)
                .unwrap_err(),
            format!("Table not found: {}", table.display())
        );
        let _ = fs::remove_dir_all(work);
    }
}
