use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::path::Path;
use std::sync::mpsc;

use gtk::cairo::{Context, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::biosequence_common::{
    TextAlign, draw_text_baseline, draw_text_top_centered, format_tick, measure_text, nice_ticks,
    resolve_png_output,
};
use super::chromosome_common::{TextVertical, draw_text_rotated, hex_rgb, read_text, save_png};
use super::synteny_common::{SimplifiedGff, draw_arc3, read_collinear_blocks, read_simplified_gff};
use super::table_cast::py_splitlines;

const PREFIX: &str = "[DualSynteny]";
const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const DEFAULT_WIDTH: i64 = 2500;
const DEFAULT_HEIGHT: i64 = 600;
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const BAR_EDGE: (f64, f64, f64) = (36.0 / 255.0, 31.0 / 255.0, 49.0 / 255.0);
const UPPER_COLOR: (f64, f64, f64) = (53.0 / 255.0, 132.0 / 255.0, 228.0 / 255.0);
const LOWER_COLOR: (f64, f64, f64) = (224.0 / 255.0, 27.0 / 255.0, 36.0 / 255.0);
const BLOCK_COLORS: [u32; 8] = [
    0x3584e4, 0xe01b24, 0x26a269, 0xc061cb, 0xe5a50a, 0x00a0b0, 0x813d9c, 0x986a44,
];

#[derive(Debug, Clone)]
pub(crate) struct DualSyntenyStats {
    pub(crate) out_path: String,
    pub(crate) blocks: usize,
    pub(crate) pairs: usize,
}

#[derive(Debug, Clone)]
struct CtlLayout {
    width: i64,
    height: i64,
    up: Vec<String>,
    down: Vec<String>,
}

#[derive(Debug, Clone)]
struct Track {
    chromosome: String,
    offset: f64,
    length: f64,
    start: f64,
}

type BlockLink = (f64, f64, f64, f64);

fn first_token(line: &str) -> Option<&str> {
    line.split_whitespace().next()
}

fn token_is_digits(token: &str) -> bool {
    !token.is_empty() && token.chars().all(|character| character.is_ascii_digit())
}

fn read_ctl(path: &Path, log: &mut dyn FnMut(&str)) -> Result<CtlLayout, String> {
    if !path.is_file() {
        return Err(format!("CTL file not found: {}", path.display()));
    }
    let content = read_text(path)?;
    let lines: Vec<&str> = py_splitlines(&content)
        .into_iter()
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .collect();
    if lines.is_empty() {
        return Err("The CTL file is empty.".to_string());
    }
    let mut width = DEFAULT_WIDTH;
    let mut height = DEFAULT_HEIGHT;
    let mut up = Vec::new();
    let mut down = Vec::new();
    let has_number = |index: usize| {
        lines
            .get(index)
            .and_then(|line| first_token(line))
            .is_some_and(token_is_digits)
    };
    if lines.len() >= 4 && has_number(0) && has_number(1) && lines[2].contains(',') {
        width = first_token(lines[0])
            .and_then(|value| value.parse::<i64>().ok())
            .unwrap_or(DEFAULT_WIDTH);
        height = first_token(lines[1])
            .and_then(|value| value.parse::<i64>().ok())
            .unwrap_or(DEFAULT_HEIGHT);
        up = first_token(lines[2])
            .map(|line| {
                line.split(',')
                    .filter(|item| !item.is_empty())
                    .map(str::to_string)
                    .collect()
            })
            .unwrap_or_default();
        down = first_token(lines[3])
            .map(|line| {
                line.split(',')
                    .filter(|item| !item.is_empty())
                    .map(str::to_string)
                    .collect()
            })
            .unwrap_or_default();
    } else if lines.len() >= 2 {
        for (index, line) in lines.iter().take(2).enumerate() {
            let names: Vec<String> = line
                .split(',')
                .filter(|item| !item.is_empty())
                .map(str::to_string)
                .collect();
            if index == 0 {
                up = names;
            } else {
                down = names;
            }
        }
    }
    if up.is_empty() || down.is_empty() {
        return Err("The CTL file must list upper and lower genome chromosomes.".to_string());
    }
    log(&format!(
        "{PREFIX} upper={} lower={} chromosomes",
        up.len(),
        down.len()
    ));
    Ok(CtlLayout {
        width,
        height,
        up,
        down,
    })
}

fn read_labels(path: &str) -> Result<BTreeSet<String>, String> {
    if path.is_empty() {
        return Ok(BTreeSet::new());
    }
    let path_obj = Path::new(path);
    if !path_obj.is_file() {
        return Err(format!("Gene label file not found: {path}"));
    }
    let content = read_text(path_obj)?;
    Ok(py_splitlines(&content)
        .into_iter()
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .map(str::to_string)
        .collect())
}

fn chromosome_tracks(
    chromosomes: &[String],
    gff: &SimplifiedGff,
) -> Result<(Vec<Track>, f64), String> {
    let mut tracks = Vec::new();
    let mut offset = 0.0_f64;
    for chromosome in chromosomes {
        let Some(end) = gff.ends.get(chromosome).copied() else {
            return Err(format!(
                "Chromosome '{chromosome}' is missing from the GFF."
            ));
        };
        let start = gff.starts.get(chromosome).copied().unwrap_or(0.0);
        let length = (end - start).max(1.0);
        tracks.push(Track {
            chromosome: chromosome.clone(),
            offset,
            length,
            start,
        });
        offset += length;
    }
    Ok((tracks, offset.max(1.0)))
}

fn gene_x(
    gene: &str,
    up: &HashSet<String>,
    up_tracks: &[Track],
    down_tracks: &[Track],
    gff: &SimplifiedGff,
) -> Option<f64> {
    let entry = gff.genes.get(gene)?;
    let tracks = if up.contains(&entry.chromosome) {
        up_tracks
    } else {
        down_tracks
    };
    let track = tracks
        .iter()
        .find(|track| track.chromosome == entry.chromosome)?;
    let middle = (entry.start + entry.end) / 2.0;
    Some(track.offset + (middle - track.start))
}

fn kept_blocks(
    gff: &SimplifiedGff,
    blocks: &BTreeMap<i64, Vec<(String, String)>>,
    up: &HashSet<String>,
    up_tracks: &[Track],
    down_tracks: &[Track],
    min_block_size: i64,
    filter_same_up: bool,
    filter_same_down: bool,
) -> Vec<Vec<BlockLink>> {
    let threshold = usize::try_from(min_block_size.max(1)).unwrap_or(usize::MAX);
    let mut kept = Vec::new();
    for pairs in blocks.values() {
        if pairs.len() < threshold {
            continue;
        }
        let mut drawn = Vec::new();
        for (first, second) in pairs {
            let Some(first_entry) = gff.genes.get(first) else {
                continue;
            };
            let Some(second_entry) = gff.genes.get(second) else {
                continue;
            };
            let first_up = up.contains(&first_entry.chromosome);
            let second_up = up.contains(&second_entry.chromosome);
            if filter_same_up && first_up && second_up {
                continue;
            }
            if filter_same_down && !first_up && !second_up {
                continue;
            }
            let Some(x1) = gene_x(first, up, up_tracks, down_tracks, gff) else {
                continue;
            };
            let Some(x2) = gene_x(second, up, up_tracks, down_tracks, gff) else {
                continue;
            };
            let y1 = if first_up { 1.0 } else { 0.0 };
            let y2 = if second_up { 1.0 } else { 0.0 };
            if y1 == y2 {
                continue;
            }
            drawn.push((x1, y1, x2, y2));
        }
        if !drawn.is_empty() {
            kept.push(drawn);
        }
    }
    kept
}

#[allow(clippy::too_many_arguments)]
fn render_dual_synteny(
    layout: &CtlLayout,
    gff: &SimplifiedGff,
    kept: &[Vec<BlockLink>],
    labels: &BTreeSet<String>,
    up: &HashSet<String>,
    up_tracks: &[Track],
    down_tracks: &[Track],
    total: f64,
    out_png: &Path,
    title: &str,
) -> Result<(), String> {
    let width_in = (layout.width as f64 / 200.0).max(8.0);
    let height_in = (layout.height as f64 / 120.0).max(4.0);
    let width = (width_in * DPI).round() as i32;
    let height = (height_in * DPI).round() as i32;

    let x_min = -total * 0.01;
    let x_max = total * 1.01;
    let y_min = -0.6;
    let y_max = 1.9;
    let (x_ticks, x_step) = nice_ticks(x_min, x_max, 6);

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_size = 12.0 * PT_TO_PX;
    let axis_label_size = 10.0 * PT_TO_PX;
    let tick_label_size = 10.0 * PT_TO_PX;
    let chromosome_label_size = 7.0 * PT_TO_PX;
    let gene_label_size = 5.0 * PT_TO_PX;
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
        return Err("Figure margins leave no room for the dual synteny plot.".to_string());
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
    for (tracks, y, color) in [
        (up_tracks, 1.2, UPPER_COLOR),
        (down_tracks, -0.2, LOWER_COLOR),
    ] {
        for track in tracks {
            let left = map_x(track.offset);
            let right = map_x(track.offset + track.length.max(1.0));
            let top = map_y(y + 0.18);
            let bottom = map_y(y);
            context.rectangle(
                left.min(right),
                top.min(bottom),
                (right - left).abs(),
                (bottom - top).abs(),
            );
            context.set_source_rgb(color.0, color.1, color.2);
            let _ = context.fill_preserve();
            context.set_source_rgb(BAR_EDGE.0, BAR_EDGE.1, BAR_EDGE.2);
            context.set_line_width(0.6 * PT_TO_PX);
            let _ = context.stroke();
        }
    }
    for (index, block) in kept.iter().enumerate() {
        let color = hex_rgb(BLOCK_COLORS[index % BLOCK_COLORS.len()]);
        for (x1, y1, x2, y2) in block {
            let start = (map_x(*x1), map_y(*y1 + 0.09));
            let end = (map_x(*x2), map_y(*y2 + 0.09));
            draw_arc3(&context, start, end, 0.15, color, 0.55, 0.9 * PT_TO_PX);
        }
    }
    let _ = context.restore();

    for (tracks, y) in [(up_tracks, 1.2), (down_tracks, -0.2)] {
        for track in tracks {
            let x = map_x(track.offset + track.length / 2.0);
            draw_text_rotated(
                &context,
                &track.chromosome,
                x,
                map_y(y + 0.30),
                chromosome_label_size,
                BLACK,
                25.0,
                TextAlign::Center,
                TextVertical::Bottom,
                false,
            );
        }
    }
    for gene in labels {
        let Some(x) = gene_x(gene, up, up_tracks, down_tracks, gff) else {
            continue;
        };
        let entry = &gff.genes[gene];
        let y = if up.contains(&entry.chromosome) {
            1.2
        } else {
            -0.2
        };
        context.set_source_rgb(BAR_EDGE.0, BAR_EDGE.1, BAR_EDGE.2);
        context.set_line_width(0.8 * PT_TO_PX);
        context.move_to(map_x(x), map_y(y - 0.05));
        context.line_to(map_x(x), map_y(y + 0.23));
        let _ = context.stroke();
        draw_text_rotated(
            &context,
            gene,
            map_x(x),
            map_y(y + 0.52),
            gene_label_size,
            BLACK,
            90.0,
            TextAlign::Center,
            TextVertical::Bottom,
            false,
        );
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

    save_png(&surface, out_png)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn dual_synteny_plot(
    ctl_path: &Path,
    gff_path: &Path,
    collinear_path: &Path,
    out_png: &Path,
    label_path: &str,
    min_block_size: i64,
    filter_same_up: bool,
    filter_same_down: bool,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<DualSyntenyStats, String> {
    let layout = read_ctl(ctl_path, log)?;
    let gff = read_simplified_gff(gff_path)?;
    let blocks = read_collinear_blocks(collinear_path)?;
    let labels = read_labels(label_path)?;
    let (up_tracks, up_total) = chromosome_tracks(&layout.up, &gff)?;
    let (down_tracks, down_total) = chromosome_tracks(&layout.down, &gff)?;
    let total = up_total.max(down_total);
    let up: HashSet<String> = layout.up.iter().cloned().collect();
    let kept = kept_blocks(
        &gff,
        &blocks,
        &up,
        &up_tracks,
        &down_tracks,
        min_block_size,
        filter_same_up,
        filter_same_down,
    );
    let pair_count: usize = kept.iter().map(Vec::len).sum();
    render_dual_synteny(
        &layout,
        &gff,
        &kept,
        &labels,
        &up,
        &up_tracks,
        &down_tracks,
        total,
        out_png,
        title,
    )?;
    log(&format!(
        "{PREFIX} Kept {} block(s), {} pair(s)",
        kept.len(),
        pair_count
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(DualSyntenyStats {
        out_path: out_png.display().to_string(),
        blocks: kept.len(),
        pairs: pair_count,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Dual Synteny Plot page is missing widget #{name}"))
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
    let ctl_entry = widget::<gtk::Entry>(builder, "ctl_entry")?;
    let ctl_btn = widget::<gtk::Button>(builder, "ctl_btn")?;
    let gff_entry = widget::<gtk::Entry>(builder, "gff_entry")?;
    let gff_btn = widget::<gtk::Button>(builder, "gff_btn")?;
    let collinear_entry = widget::<gtk::Entry>(builder, "collinear_entry")?;
    let collinear_btn = widget::<gtk::Button>(builder, "collinear_btn")?;
    let labels_entry = widget::<gtk::Entry>(builder, "labels_entry")?;
    let labels_btn = widget::<gtk::Button>(builder, "labels_btn")?;
    let block_spin = widget::<gtk::SpinButton>(builder, "block_spin")?;
    let up_check = widget::<gtk::CheckButton>(builder, "up_check")?;
    let down_check = widget::<gtk::CheckButton>(builder, "down_check")?;
    let title_entry = widget::<gtk::Entry>(builder, "title_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &ctl_btn,
        &ctl_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select CTL File",
    );
    super::file_chooser::bind_entry_chooser(
        &gff_btn,
        &gff_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Simplified GFF",
    );
    super::file_chooser::bind_entry_chooser(
        &collinear_btn,
        &collinear_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Collinearity File",
    );
    super::file_chooser::bind_entry_chooser(
        &labels_btn,
        &labels_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Gene Label List",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Synteny Figure",
    );
    for entry in [
        &ctl_entry,
        &gff_entry,
        &collinear_entry,
        &labels_entry,
        &output_entry,
    ] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let ctl = ctl_entry.text().trim().to_string();
        let gff = gff_entry.text().trim().to_string();
        let collinear = collinear_entry.text().trim().to_string();
        for (label, path) in [
            ("CTL", ctl.as_str()),
            ("simplified GFF", gff.as_str()),
            ("collinearity", collinear.as_str()),
        ] {
            if path.is_empty() || !Path::new(path).is_file() {
                append_log(
                    &log_textview,
                    &format!("{PREFIX} Error: select the {label} file."),
                );
                return;
            }
        }
        let labels = labels_entry.text().trim().to_string();
        if !labels.is_empty() && !Path::new(&labels).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: label file not found."),
            );
            return;
        }
        let output = resolve_png_output(Path::new(&ctl), &output_entry.text(), "DualSynteny.png");
        let min_block_size = block_spin.value() as i64;
        let filter_same_up = up_check.is_active();
        let filter_same_down = down_check.is_active();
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
                dual_synteny_plot(
                    Path::new(&ctl),
                    Path::new(&gff),
                    Path::new(&collinear),
                    &output,
                    &labels,
                    min_block_size,
                    filter_same_up,
                    filter_same_down,
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<DualSyntenyStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Dual Synteny Plot\nBlocks: {}\nPairs: {}\nOutput: {}\n",
                            stats.blocks, stats.pairs, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Dual Synteny Plot\n\nError:\n{error}\n"),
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
            "gntools-rs-dual-synteny-{}-{}-{}",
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
    fn parses_ctl_layouts_and_gene_labels() {
        let work = temp_dir("parse");
        let ctl = work.join("four-line.ctl");
        fs::write(&ctl, "1600 ignored\n480 rows\nchr1,chr2\nchr3,chr4\n").unwrap();
        let mut logs = Vec::new();
        let layout = read_ctl(&ctl, &mut |message| logs.push(message.to_string())).unwrap();
        assert_eq!(layout.width, 1600);
        assert_eq!(layout.height, 480);
        assert_eq!(layout.up, vec!["chr1", "chr2"]);
        assert_eq!(layout.down, vec!["chr3", "chr4"]);
        assert!(logs.contains(&"[DualSynteny] upper=2 lower=2 chromosomes".to_string()));

        let two_line = work.join("two-line.ctl");
        fs::write(&two_line, "chr1,chr2\nchr3,chr4\n").unwrap();
        let layout = read_ctl(&two_line, &mut |_| {}).unwrap();
        assert_eq!(layout.width, DEFAULT_WIDTH);
        assert_eq!(layout.height, DEFAULT_HEIGHT);
        assert_eq!(layout.up, vec!["chr1", "chr2"]);
        assert_eq!(layout.down, vec!["chr3", "chr4"]);

        let empty = work.join("empty.ctl");
        fs::write(&empty, "\n\n").unwrap();
        assert_eq!(
            read_ctl(&empty, &mut |_| {}).unwrap_err(),
            "The CTL file is empty."
        );
        let one_line = work.join("one-line.ctl");
        fs::write(&one_line, "chr1\n").unwrap();
        assert_eq!(
            read_ctl(&one_line, &mut |_| {}).unwrap_err(),
            "The CTL file must list upper and lower genome chromosomes."
        );
        assert_eq!(
            read_ctl(&work.join("missing.ctl"), &mut |_| {}).unwrap_err(),
            format!("CTL file not found: {}", work.join("missing.ctl").display())
        );

        let labels = work.join("labels.txt");
        fs::write(&labels, "GeneB\n# skipped\nGeneA\n\n").unwrap();
        let parsed = read_labels(&labels.to_string_lossy()).unwrap();
        assert_eq!(
            parsed.into_iter().collect::<Vec<_>>(),
            vec![
                "# skipped".to_string(),
                "GeneA".to_string(),
                "GeneB".to_string()
            ]
        );
        assert!(read_labels("").unwrap().is_empty());
        assert_eq!(
            read_labels(&work.join("missing.txt").to_string_lossy()).unwrap_err(),
            format!(
                "Gene label file not found: {}",
                work.join("missing.txt").display()
            )
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn renders_dual_synteny_blocks_and_labels() {
        let work = temp_dir("render");
        let ctl = work.join("plot.ctl");
        fs::write(&ctl, "1600\n480\nchr1,chr2\nchr3,chr4\n").unwrap();
        let gff = work.join("genes.gff");
        fs::write(
            &gff,
            concat!(
                "chr1\tg1\t100\t200\n",
                "chr1\tg2\t300\t400\n",
                "chr2\tg3\t50\t150\n",
                "chr3\tg4\t100\t200\n",
                "chr3\tg5\t300\t400\n",
                "chr4\tg6\t50\t150\n"
            ),
        )
        .unwrap();
        let collinear = work.join("collinear.txt");
        fs::write(
            &collinear,
            concat!(
                "0-0\tg1\tg4\n",
                "0-1\tg2\tg5\n",
                "1-0\tg3\tg6\n",
                "2-0\tg1\tg2\n"
            ),
        )
        .unwrap();
        let labels = work.join("labels.txt");
        fs::write(&labels, "g1\ng6\n").unwrap();
        let output = work.join("dual.png");
        let mut logs = Vec::new();
        let stats = dual_synteny_plot(
            &ctl,
            &gff,
            &collinear,
            &output,
            &labels.to_string_lossy(),
            1,
            false,
            false,
            "Dual Synteny Plot",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.blocks, 2);
        assert_eq!(stats.pairs, 3);
        assert_eq!(stats.out_path, output.display().to_string());
        assert_eq!(png_dimensions(&output), (1200, 600));
        assert!(logs.contains(&"[DualSynteny] upper=2 lower=2 chromosomes".to_string()));
        assert!(logs.contains(&"[DualSynteny] Kept 2 block(s), 3 pair(s)".to_string()));
        assert!(logs.contains(&format!("[DualSynteny] Wrote {}", output.display())));

        let filtered = work.join("filtered.png");
        logs.clear();
        let stats = dual_synteny_plot(
            &ctl,
            &gff,
            &collinear,
            &filtered,
            "",
            2,
            true,
            true,
            "",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.blocks, 1);
        assert_eq!(stats.pairs, 2);
        assert_eq!(png_dimensions(&filtered), (1200, 600));
        assert!(logs.contains(&"[DualSynteny] Kept 1 block(s), 2 pair(s)".to_string()));

        let missing_labels = work.join("missing.txt");
        assert_eq!(
            dual_synteny_plot(
                &ctl,
                &gff,
                &collinear,
                &output,
                &missing_labels.to_string_lossy(),
                1,
                false,
                false,
                "Dual Synteny Plot",
                &mut |_| {},
            )
            .unwrap_err(),
            format!("Gene label file not found: {}", missing_labels.display())
        );
        let bad_ctl = work.join("bad.ctl");
        fs::write(&bad_ctl, "1600\n480\nchrX,chr2\nchr3,chr4\n").unwrap();
        assert_eq!(
            dual_synteny_plot(
                &bad_ctl,
                &gff,
                &collinear,
                &output,
                "",
                1,
                false,
                false,
                "Dual Synteny Plot",
                &mut |_| {},
            )
            .unwrap_err(),
            "Chromosome 'chrX' is missing from the GFF."
        );
        let _ = fs::remove_dir_all(work);
    }
}
