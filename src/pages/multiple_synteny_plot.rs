use std::collections::{HashMap, HashSet};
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
use super::chromosome_common::{TextVertical, draw_text_rotated, parse_color, read_text, save_png};
use super::python_numeric::parse_python_int_i64;
use super::synteny_common::{
    GenomeLayout, SimplifiedGene, SimplifiedGff, csv_rgb, draw_arc3, read_gene_pairs_optional,
    read_layout, read_simplified_gff,
};
use super::table_cast::py_splitlines;

const PREFIX: &str = "[MultiSynteny]";
const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const BAR_EDGE: (f64, f64, f64) = (36.0 / 255.0, 31.0 / 255.0, 49.0 / 255.0);
const DEFAULT_GENOME_COLOR: &str = "#9a9996";
const LINK_COLOR: &str = "#c01c28";

#[derive(Debug, Clone)]
pub(crate) struct MultipleSyntenyStats {
    pub(crate) out_path: String,
    pub(crate) genomes: usize,
    pub(crate) links: usize,
}

#[derive(Debug, Clone)]
struct GenomeBlock {
    chromosome: String,
    start: f64,
    length: f64,
}

#[derive(Debug, Clone)]
struct GenomeRow {
    name: String,
    color: Option<String>,
    reversed: HashSet<String>,
    blocks: Vec<GenomeBlock>,
    total: f64,
}

fn read_highlights(path: &str) -> Result<HashMap<String, String>, String> {
    if path.is_empty() {
        return Ok(HashMap::new());
    }
    let path_obj = Path::new(path);
    if !path_obj.is_file() {
        return Err(format!("Highlight gene file not found: {path}"));
    }
    let content = read_text(path_obj)?;
    let mut highlights = HashMap::new();
    for line in py_splitlines(&content) {
        if line.is_empty() || line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let mut columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 2 {
            columns = line.split_whitespace().collect();
        }
        if columns.len() < 2 {
            continue;
        }
        let parts: Vec<&str> = columns[1].split(',').collect();
        if parts.len() == 3 {
            let parsed: Option<Vec<i64>> = parts
                .iter()
                .map(|part| parse_python_int_i64(part))
                .collect();
            let value = match parsed {
                Some(values) => format!(
                    "#{}{}{}",
                    python_hex_component(values[0]),
                    python_hex_component(values[1]),
                    python_hex_component(values[2])
                ),
                None => LINK_COLOR.to_string(),
            };
            highlights.insert(columns[0].to_string(), value);
        } else {
            highlights.insert(columns[0].to_string(), columns[1].to_string());
        }
    }
    Ok(highlights)
}

fn python_hex_component(value: i64) -> String {
    if value < 0 {
        format!("-{:02x}", value.unsigned_abs())
    } else {
        format!("{value:02x}")
    }
}

fn parse_rgb_or_default(value: &str) -> (f64, f64, f64) {
    parse_css_color(value).unwrap_or((192.0 / 255.0, 28.0 / 255.0, 40.0 / 255.0))
}

fn parse_css_color(value: &str) -> Option<(f64, f64, f64)> {
    parse_color(value).or_else(|| {
        gtk::gdk::RGBA::parse(value).ok().map(|rgba| {
            (
                f64::from(rgba.red()),
                f64::from(rgba.green()),
                f64::from(rgba.blue()),
            )
        })
    })
}

fn genome_color(color: Option<&str>) -> (f64, f64, f64) {
    let default =
        parse_color(DEFAULT_GENOME_COLOR).unwrap_or((154.0 / 255.0, 153.0 / 255.0, 150.0 / 255.0));
    let Some(color) = color else {
        return default;
    };
    if color.is_empty() {
        return default;
    }
    if !color.starts_with('#') && color.contains(',') {
        return csv_rgb(color).unwrap_or(default);
    }
    parse_css_color(color).unwrap_or(default)
}

fn build_rows(layouts: &[GenomeLayout], gff: &SimplifiedGff) -> Vec<GenomeRow> {
    let max_length = gff.ends.values().copied().fold(0.0_f64, f64::max).max(1.0);
    let gap = (max_length * 0.004).trunc().max(1.0);
    let mut rows = Vec::new();
    for layout in layouts {
        let mut blocks = Vec::new();
        let mut offset = 0.0_f64;
        for chromosome in &layout.chromosomes {
            let length = gff.ends.get(chromosome).copied().unwrap_or(0.0);
            blocks.push(GenomeBlock {
                chromosome: chromosome.clone(),
                start: offset,
                length,
            });
            offset += length + gap;
        }
        rows.push(GenomeRow {
            name: layout.name.clone(),
            color: layout.color.clone(),
            reversed: layout.reversed.clone(),
            blocks,
            total: offset.max(1.0),
        });
    }
    rows
}

fn gene_position(
    gene: &str,
    genes: &HashMap<String, SimplifiedGene>,
    rows: &[GenomeRow],
) -> Option<(f64, usize)> {
    let entry = genes.get(gene)?;
    for (row_index, row) in rows.iter().enumerate() {
        for block in &row.blocks {
            if block.chromosome != entry.chromosome {
                continue;
            }
            let mut fraction = (entry.start + entry.end) / 2.0 / block.length.max(1.0);
            if row.reversed.contains(&entry.chromosome) {
                fraction = 1.0 - fraction;
            }
            return Some((block.start + fraction * block.length, row_index));
        }
    }
    None
}

#[allow(clippy::too_many_arguments)]
fn render_multiple_synteny(
    rows: &[GenomeRow],
    gff: &SimplifiedGff,
    pairs: &[(String, String)],
    highlights: &HashMap<String, String>,
    show_highlight_labels: bool,
    out_png: &Path,
    title: &str,
) -> Result<usize, String> {
    let genome_count = rows.len();
    let mut positions: HashMap<String, (f64, usize)> = HashMap::new();
    for gene in gff.genes.keys() {
        if let Some(position) = gene_position(gene, &gff.genes, rows) {
            positions.insert(gene.clone(), position);
        }
    }

    let max_total = rows
        .iter()
        .map(|row| row.total)
        .fold(f64::NEG_INFINITY, f64::max);
    let width = (12.0 * DPI).round() as i32;
    let height_in = (1.3 * genome_count as f64 + 1.4).max(3.0);
    let height = (height_in * DPI).round() as i32;

    let x_min = -max_total * 0.12;
    let x_max = max_total * 1.02;
    let y_min = -0.7;
    let y_max = genome_count as f64 + 0.1;
    let (x_ticks, x_step) = nice_ticks(x_min, x_max, 6);

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_size = 12.0 * PT_TO_PX;
    let axis_label_size = 10.0 * PT_TO_PX;
    let tick_label_size = 10.0 * PT_TO_PX;
    let chromosome_label_size = 6.0 * PT_TO_PX;
    let genome_label_size = 8.0 * PT_TO_PX;
    let highlight_label_size = 5.0 * PT_TO_PX;
    let title_metrics = (!title.is_empty()).then(|| measure_text(&scratch, title, title_size));
    let x_label_metrics = measure_text(
        &scratch,
        "Concatenated chromosome position (bp)",
        axis_label_size,
    );
    let max_tick_height = x_ticks
        .iter()
        .map(|value| measure_text(&scratch, &format_tick(*value, x_step), tick_label_size).height)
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
    let plot_left = figure_pad;
    let plot_right = f64::from(width) - right_margin;
    let plot_top = top_margin;
    let plot_bottom = f64::from(height) - bottom_margin;
    if plot_right <= plot_left || plot_bottom <= plot_top {
        return Err("Figure margins leave no room for the multiple synteny plot.".to_string());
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
    for (row_index, row) in rows.iter().enumerate() {
        let y = genome_count as f64 - row_index as f64 - 1.0;
        let color = genome_color(row.color.as_deref());
        for block in &row.blocks {
            let left = map_x(block.start);
            let right = map_x(block.start + block.length.max(1.0));
            let top = map_y(y + 0.10);
            let bottom = map_y(y - 0.10);
            context.rectangle(
                left.min(right),
                top.min(bottom),
                (right - left).abs(),
                (bottom - top).abs(),
            );
            context.set_source_rgb(color.0, color.1, color.2);
            let _ = context.fill_preserve();
            context.set_source_rgb(BAR_EDGE.0, BAR_EDGE.1, BAR_EDGE.2);
            context.set_line_width(0.5 * PT_TO_PX);
            let _ = context.stroke();
        }
    }
    for (gene, color_text) in highlights {
        let Some((x, row_index)) = positions.get(gene) else {
            continue;
        };
        let row_value = genome_count as f64 - *row_index as f64 - 1.0;
        let color = parse_rgb_or_default(color_text);
        context.set_source_rgb(color.0, color.1, color.2);
        context.set_line_width(1.0 * PT_TO_PX);
        context.move_to(map_x(*x), map_y(row_value - 0.10));
        context.line_to(map_x(*x), map_y(row_value + 0.10));
        let _ = context.stroke();
    }
    let mut drawn = 0usize;
    for (first, second) in pairs {
        let Some((x1, row1)) = positions.get(first) else {
            continue;
        };
        let Some((x2, row2)) = positions.get(second) else {
            continue;
        };
        if row1 == row2 {
            continue;
        }
        let y1 = genome_count as f64 - *row1 as f64 - 1.0;
        let y2 = genome_count as f64 - *row2 as f64 - 1.0;
        let color_text = highlights
            .get(first)
            .filter(|value| !value.is_empty())
            .or_else(|| highlights.get(second).filter(|value| !value.is_empty()))
            .map(String::as_str)
            .unwrap_or(LINK_COLOR);
        let color = parse_rgb_or_default(color_text);
        let start = (map_x(*x1), map_y(y1));
        let end = (map_x(*x2), map_y(y2));
        draw_arc3(&context, start, end, 0.12, color, 0.35, 0.6 * PT_TO_PX);
        drawn += 1;
    }
    let _ = context.restore();

    for (row_index, row) in rows.iter().enumerate() {
        let y = genome_count as f64 - row_index as f64 - 1.0;
        for block in &row.blocks {
            let x = map_x(block.start + block.length / 2.0);
            draw_text_rotated(
                &context,
                &block.chromosome,
                x,
                map_y(y + 0.16),
                chromosome_label_size,
                BLACK,
                30.0,
                TextAlign::Center,
                TextVertical::Bottom,
                false,
            );
        }
        draw_text_centered(
            &context,
            &row.name,
            map_x(-max_total * 0.005),
            map_y(y),
            genome_label_size,
            BLACK,
            TextAlign::Right,
        );
    }
    if show_highlight_labels {
        for (gene, color_text) in highlights {
            let Some((x, row_index)) = positions.get(gene) else {
                continue;
            };
            let row_value = genome_count as f64 - *row_index as f64 - 1.0;
            let color = parse_rgb_or_default(color_text);
            draw_text_rotated(
                &context,
                gene,
                map_x(*x),
                map_y(row_value + 0.26),
                highlight_label_size,
                color,
                90.0,
                TextAlign::Right,
                TextVertical::Bottom,
                false,
            );
        }
    }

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
        "Concatenated chromosome position (bp)",
        (plot_left + plot_right) / 2.0,
        plot_bottom + tick_length + tick_pad + max_tick_height + label_pad,
        axis_label_size,
        BLACK,
    );

    save_png(&surface, out_png)?;
    Ok(drawn)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn multiple_synteny_plot(
    layout_path: &Path,
    gff_path: &Path,
    out_png: &Path,
    pair_path: &str,
    highlight_path: &str,
    show_highlight_labels: bool,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<MultipleSyntenyStats, String> {
    let layouts = read_layout(layout_path)?;
    log(&format!(
        "{PREFIX} {} genome(s) in the layout",
        layouts.len()
    ));
    let gff = read_simplified_gff(gff_path)?;
    log(&format!("{PREFIX} {} gene(s)", gff.genes.len()));
    let pairs = read_gene_pairs_optional(pair_path)?;
    let highlights = read_highlights(highlight_path)?;
    let rows = build_rows(&layouts, &gff);
    let links = render_multiple_synteny(
        &rows,
        &gff,
        &pairs,
        &highlights,
        show_highlight_labels,
        out_png,
        title,
    )?;
    log(&format!("{PREFIX} {links} link(s) drawn"));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(MultipleSyntenyStats {
        out_path: out_png.display().to_string(),
        genomes: rows.len(),
        links,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Multiple Synteny Plot page is missing widget #{name}"))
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
    let layout_entry = widget::<gtk::Entry>(builder, "layout_entry")?;
    let layout_btn = widget::<gtk::Button>(builder, "layout_btn")?;
    let gff_entry = widget::<gtk::Entry>(builder, "gff_entry")?;
    let gff_btn = widget::<gtk::Button>(builder, "gff_btn")?;
    let pairs_entry = widget::<gtk::Entry>(builder, "pairs_entry")?;
    let pairs_btn = widget::<gtk::Button>(builder, "pairs_btn")?;
    let highlight_entry = widget::<gtk::Entry>(builder, "highlight_entry")?;
    let highlight_btn = widget::<gtk::Button>(builder, "highlight_btn")?;
    let labels_check = widget::<gtk::CheckButton>(builder, "labels_check")?;
    let title_entry = widget::<gtk::Entry>(builder, "title_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &layout_btn,
        &layout_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Chromosome Layout",
    );
    super::file_chooser::bind_entry_chooser(
        &gff_btn,
        &gff_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Simplified GFF",
    );
    super::file_chooser::bind_entry_chooser(
        &pairs_btn,
        &pairs_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Gene Pairs",
    );
    super::file_chooser::bind_entry_chooser(
        &highlight_btn,
        &highlight_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Highlight Gene List",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Synteny Figure",
    );
    for entry in [
        &layout_entry,
        &gff_entry,
        &pairs_entry,
        &highlight_entry,
        &output_entry,
    ] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let layout = layout_entry.text().trim().to_string();
        let gff = gff_entry.text().trim().to_string();
        if layout.is_empty() || !Path::new(&layout).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the chromosome layout."),
            );
            return;
        }
        if gff.is_empty() || !Path::new(&gff).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the simplified GFF."),
            );
            return;
        }
        for (label, entry) in [
            ("gene pairs", &pairs_entry),
            ("highlight", &highlight_entry),
        ] {
            let path = entry.text().trim().to_string();
            if !path.is_empty() && !Path::new(&path).is_file() {
                append_log(
                    &log_textview,
                    &format!("{PREFIX} Error: {label} file not found."),
                );
                return;
            }
        }
        let output = resolve_png_output(
            Path::new(&layout),
            &output_entry.text(),
            "MultipleSynteny.png",
        );
        let pair_path = pairs_entry.text().trim().to_string();
        let highlight_path = highlight_entry.text().trim().to_string();
        let show_highlight_labels = labels_check.is_active();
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
                multiple_synteny_plot(
                    Path::new(&layout),
                    Path::new(&gff),
                    &output,
                    &pair_path,
                    &highlight_path,
                    show_highlight_labels,
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<MultipleSyntenyStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Multiple Synteny Plot\nGenomes: {}\nLinks: {}\nOutput: {}\n",
                            stats.genomes, stats.links, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Multiple Synteny Plot\n\nError:\n{error}\n"),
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
            "gntools-rs-multiple-synteny-{}-{}-{}",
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
    fn parses_highlights_and_genome_colors() {
        let work = temp_dir("parse");
        let highlights = work.join("highlights.txt");
        fs::write(
            &highlights,
            "g1\t255,0,0\ng2\tbad,0,0\ng3\t#00ff00\ng4\tblue\n",
        )
        .unwrap();
        let parsed = read_highlights(&highlights.to_string_lossy()).unwrap();
        assert_eq!(parsed["g1"], "#ff0000");
        assert_eq!(parsed["g2"], "#c01c28");
        assert_eq!(parsed["g3"], "#00ff00");
        assert_eq!(parsed["g4"], "blue");
        assert!(read_highlights("").unwrap().is_empty());
        assert_eq!(
            read_highlights(&work.join("missing.txt").to_string_lossy()).unwrap_err(),
            format!(
                "Highlight gene file not found: {}",
                work.join("missing.txt").display()
            )
        );

        assert_eq!(genome_color(Some("255,0,0")), (1.0, 0.0, 0.0));
        assert_eq!(genome_color(Some("#00ff00")), (0.0, 1.0, 0.0));
        assert_eq!(genome_color(Some("red")), (1.0, 0.0, 0.0));
        assert_eq!(
            genome_color(None),
            parse_color(DEFAULT_GENOME_COLOR).unwrap()
        );
        assert_eq!(python_hex_component(255), "ff");
        assert_eq!(python_hex_component(16), "10");
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn renders_multiple_synteny_links_and_highlight_labels() {
        let work = temp_dir("render");
        let layout = work.join("layout.txt");
        fs::write(&layout, "GenomeA: chr1 chr2\nGenomeB: 255,0,0 -chr3 chr4\n").unwrap();
        let gff = work.join("genes.gff");
        fs::write(
            &gff,
            concat!(
                "chr1\tg1\t100\t200\n",
                "chr1\tg2\t300\t400\n",
                "chr2\tg3\t50\t150\n",
                "chr3\tg4\t100\t200\t+\tChr3Gene4\n",
                "chr4\tg5\t300\t400\n",
                "chr4\tg6\t50\t150\n"
            ),
        )
        .unwrap();
        let pairs = work.join("pairs.txt");
        fs::write(&pairs, "g1\tg4\ng2\tg5\ng3\tg5\ng1\tg2\nmissing\tg4\n").unwrap();
        let highlights = work.join("highlights.txt");
        fs::write(&highlights, "g1\t255,0,0\ng5\t#00ff00\n").unwrap();
        let output = work.join("multiple.png");
        let mut logs = Vec::new();
        let stats = multiple_synteny_plot(
            &layout,
            &gff,
            &output,
            &pairs.to_string_lossy(),
            &highlights.to_string_lossy(),
            true,
            "Multiple Synteny Plot",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.genomes, 2);
        assert_eq!(stats.links, 3);
        assert_eq!(stats.out_path, output.display().to_string());
        assert_eq!(png_dimensions(&output), (1800, 600));
        assert!(logs.contains(&"[MultiSynteny] 2 genome(s) in the layout".to_string()));
        assert!(logs.contains(&"[MultiSynteny] 6 gene(s)".to_string()));
        assert!(logs.contains(&"[MultiSynteny] 3 link(s) drawn".to_string()));
        assert!(logs.contains(&format!("[MultiSynteny] Wrote {}", output.display())));

        let three = work.join("layout-three.txt");
        fs::write(&three, "GenomeA: chr1\nGenomeB: chr2\nGenomeC: chr3 chr4\n").unwrap();
        let output_three = work.join("three.png");
        logs.clear();
        let stats = multiple_synteny_plot(
            &three,
            &gff,
            &output_three,
            "",
            &highlights.to_string_lossy(),
            false,
            "",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.genomes, 3);
        assert_eq!(stats.links, 0);
        assert_eq!(png_dimensions(&output_three), (1800, 795));
        assert!(logs.contains(&"[MultiSynteny] 0 link(s) drawn".to_string()));

        let missing = work.join("missing.txt");
        assert_eq!(
            multiple_synteny_plot(&missing, &gff, &output, "", "", true, "", &mut |_| {},)
                .unwrap_err(),
            format!("Chromosome layout not found: {}", missing.display())
        );
        assert_eq!(
            multiple_synteny_plot(&layout, &missing, &output, "", "", true, "", &mut |_| {},)
                .unwrap_err(),
            format!("Simplified GFF not found: {}", missing.display())
        );
        assert_eq!(
            multiple_synteny_plot(
                &layout,
                &gff,
                &output,
                &missing.to_string_lossy(),
                "",
                true,
                "",
                &mut |_| {},
            )
            .unwrap_err(),
            format!("Gene pair file not found: {}", missing.display())
        );
        assert_eq!(
            multiple_synteny_plot(
                &layout,
                &gff,
                &output,
                "",
                &missing.to_string_lossy(),
                true,
                "",
                &mut |_| {},
            )
            .unwrap_err(),
            format!("Highlight gene file not found: {}", missing.display())
        );
        let empty_layout = work.join("empty-layout.txt");
        fs::write(&empty_layout, "# no genome lines\n").unwrap();
        assert_eq!(
            multiple_synteny_plot(&empty_layout, &gff, &output, "", "", true, "", &mut |_| {},)
                .unwrap_err(),
            "No genome layout lines were found."
        );
        let _ = fs::remove_dir_all(work);
    }
}
