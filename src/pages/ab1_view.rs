use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::ab1_utils::{Ab1Read, base_color, read_ab1, read_paths, resolve_output_path};
use super::file_chooser::{self, ChooserMode};

const PREFIX: &str = "[Ab1View]";
const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const WIDTH_IN: f64 = 12.0;
const TOP_MARGIN: f64 = 68.0;
const BOTTOM_MARGIN: f64 = 70.0;
const NATURAL_ROW_HEIGHT: f64 = 220.0;
const MAX_FIGURE_HEIGHT: f64 = 16_000.0;

#[derive(Debug, Clone)]
pub(crate) struct Ab1ViewStats {
    pub(crate) out_path: String,
    pub(crate) reads: usize,
    pub(crate) bases: usize,
}

#[derive(Clone, Copy)]
enum HAlign {
    Center,
    Right,
}

fn set_font(context: &Context, size: f64) {
    context.select_font_face("Sans", FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
}

fn text_advance(context: &Context, value: &str, size: f64) -> f64 {
    let _ = context.save();
    set_font(context, size);
    let advance = context
        .text_extents(value)
        .map(|extents| extents.x_advance())
        .unwrap_or(0.0);
    let _ = context.restore();
    advance
}

fn draw_label(
    context: &Context,
    value: &str,
    x: f64,
    y: f64,
    size: f64,
    color: (f64, f64, f64),
    align: HAlign,
    center_vertically: bool,
) {
    let _ = context.save();
    set_font(context, size);
    context.set_source_rgb(color.0, color.1, color.2);
    let extents = context.text_extents(value).ok();
    let advance = extents.map(|extents| extents.x_advance()).unwrap_or(0.0);
    let start = match align {
        HAlign::Center => x - advance / 2.0,
        HAlign::Right => x - advance,
    };
    let baseline = if center_vertically {
        extents
            .map(|extents| y - extents.y_bearing() - extents.height() / 2.0)
            .unwrap_or(y)
    } else {
        y
    };
    context.move_to(start, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

fn render_view_png(reads: &[Ab1Read], out_png: &Path, show_bases: bool) -> Result<(), String> {
    let rows = reads.len();
    let width = WIDTH_IN * DPI;
    let natural_height = TOP_MARGIN + BOTTOM_MARGIN + rows as f64 * NATURAL_ROW_HEIGHT;
    let height = natural_height.min(MAX_FIGURE_HEIGHT);
    let row_height = (height - TOP_MARGIN - BOTTOM_MARGIN) / rows as f64;
    let width_px = width.round() as i32;
    let height_px = height.round() as i32;
    let surface = ImageSurface::create(Format::ARgb32, width_px, height_px)
        .map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let sample_size = 8.0 * PT_TO_PX;
    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let max_sample_width = reads
        .iter()
        .map(|read| text_advance(&scratch, &read.sample, sample_size))
        .fold(0.0_f64, f64::max);
    drop(scratch);
    drop(scratch_surface);

    let left_margin = (max_sample_width + 30.0).max(100.0);
    let trace_left = left_margin + 15.0;
    let trace_right = width - 30.0;
    let trace_width = (trace_right - trace_left).max(1.0);
    let title_size = 10.0 * PT_TO_PX;
    draw_label(
        &context,
        "Multi. Ab1 View",
        width / 2.0,
        25.0,
        title_size,
        (0.0, 0.0, 0.0),
        HAlign::Center,
        true,
    );

    let sample_right = left_margin - 5.0;
    for (row_index, read) in reads.iter().enumerate() {
        let row_top = TOP_MARGIN + row_index as f64 * row_height;
        let row_bottom = row_top + row_height;
        let trace_top = row_top + 8.0;
        let trace_bottom = row_bottom - if show_bases { 22.0 } else { 8.0 };
        let trace_height = (trace_bottom - trace_top).max(1.0);
        draw_label(
            &context,
            &read.sample,
            sample_right,
            (trace_top + trace_bottom) / 2.0,
            sample_size,
            (0.0, 0.0, 0.0),
            HAlign::Right,
            true,
        );

        let mut min_value = f64::INFINITY;
        let mut max_value = f64::NEG_INFINITY;
        for channel in &read.channels {
            for value in channel {
                min_value = min_value.min(*value);
                max_value = max_value.max(*value);
            }
        }
        if !min_value.is_finite() || !max_value.is_finite() {
            min_value = -1.0;
            max_value = 1.0;
        }
        if (max_value - min_value).abs() < 1e-9 {
            min_value -= 1.0;
            max_value += 1.0;
        }
        let padding = (max_value - min_value) * 0.05;
        min_value -= padding;
        max_value += padding;
        let span = (max_value - min_value).max(1e-9);
        let length = read.length.max(1) as f64;

        let _ = context.save();
        context.rectangle(trace_left, trace_top, trace_width, trace_height);
        let _ = context.clip();
        context.set_line_width(1.0);
        for (channel_index, channel) in read.channels.iter().enumerate() {
            if channel.is_empty() {
                continue;
            }
            let (red, green, blue) = base_color(super::ab1_utils::CHANNEL_BASES[channel_index]);
            context.set_source_rgba(red, green, blue, 0.9);
            let map_y = |value: f64| trace_bottom - (value - min_value) / span * trace_height;
            context.move_to(trace_left, map_y(channel[0]));
            for (index, value) in channel.iter().enumerate().skip(1) {
                let x = trace_left + index as f64 / length * trace_width;
                context.line_to(x, map_y(*value));
            }
            let _ = context.stroke();
        }
        let _ = context.restore();

        if show_bases && !read.bases.is_empty() {
            let base_size = 7.0 * PT_TO_PX;
            for (base, position) in read.bases.chars().zip(read.positions.iter()) {
                if base.is_whitespace() || *position < 0 || *position as f64 > length {
                    continue;
                }
                let x = trace_left + *position as f64 / length * trace_width;
                let (red, green, blue) = base_color(base);
                draw_label(
                    &context,
                    &base.to_string(),
                    x,
                    row_bottom - 10.0,
                    base_size,
                    (red, green, blue),
                    HAlign::Center,
                    true,
                );
            }
        }
    }

    let last_bottom = TOP_MARGIN + rows as f64 * row_height;
    context.set_source_rgb(0.55, 0.55, 0.55);
    context.set_line_width(1.0);
    context.move_to(trace_left, last_bottom);
    context.line_to(trace_left + trace_width, last_bottom);
    let _ = context.stroke();
    let tick_size = 6.0 * PT_TO_PX;
    let length = reads.last().map(|read| read.length).unwrap_or(1).max(1);
    let mut ticks = Vec::new();
    for step in 0..=4 {
        let value = (length as f64 * step as f64 / 4.0).round() as i64;
        if ticks.last() != Some(&value) {
            ticks.push(value);
        }
    }
    for tick in ticks {
        let x = trace_left + tick as f64 / length as f64 * trace_width;
        context.move_to(x, last_bottom);
        context.line_to(x, last_bottom + 4.0);
        let _ = context.stroke();
        draw_label(
            &context,
            &tick.to_string(),
            x,
            last_bottom + 16.0,
            tick_size,
            (0.0, 0.0, 0.0),
            HAlign::Center,
            false,
        );
    }
    draw_label(
        &context,
        "Trace position (scan)",
        trace_left + trace_width / 2.0,
        last_bottom + 38.0,
        8.0 * PT_TO_PX,
        (0.0, 0.0, 0.0),
        HAlign::Center,
        false,
    );

    drop(context);
    surface.flush();
    let mut file = File::create(out_png).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())?;
    Ok(())
}

pub(crate) fn ab1_view(
    paths: &[PathBuf],
    out_png: &Path,
    max_reads: usize,
    show_bases: bool,
    log: &mut dyn FnMut(&str),
) -> Result<Ab1ViewStats, String> {
    if paths.is_empty() {
        return Err("Provide at least one AB1 file.".to_string());
    }
    let selected = &paths[..paths.len().min(max_reads.max(1))];
    let mut reads = Vec::with_capacity(selected.len());
    for path in selected {
        let read = read_ab1(path)?;
        log(&format!(
            "{PREFIX} {}: {} bases",
            read.sample,
            read.bases.chars().count()
        ));
        reads.push(read);
    }
    render_view_png(&reads, out_png, show_bases)?;
    log(&format!("{PREFIX} {} read(s)", reads.len()));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(Ab1ViewStats {
        out_path: out_png.to_string_lossy().into_owned(),
        reads: reads.len(),
        bases: reads.iter().map(|read| read.bases.chars().count()).sum(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Multi. Ab1 View page is missing widget #{name}"))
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

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let list_entry = widget::<gtk::Entry>(builder, "list_entry")?;
    let list_button = widget::<gtk::Button>(builder, "list_btn")?;
    let files_view = widget::<gtk::TextView>(builder, "files_textview")?;
    let max_spin = widget::<gtk::SpinButton>(builder, "max_spin")?;
    let show_check = widget::<gtk::CheckButton>(builder, "show_check")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    file_chooser::bind_entry_chooser(
        &list_button,
        &list_entry,
        window,
        ChooserMode::Open,
        "Select AB1 File List",
    );
    file_chooser::bind_entry_chooser(
        &output_button,
        &output_entry,
        window,
        ChooserMode::Save,
        "Save Chromatogram Figure",
    );
    add_drop_target(&list_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let list_path = list_entry.text().trim().to_string();
        let buffer = files_view.buffer();
        let text = buffer
            .text(&buffer.start_iter(), &buffer.end_iter(), true)
            .to_string();
        let paths = match read_paths(&list_path, &text) {
            Ok(paths) => paths,
            Err(error) => {
                append_log(&log_view, &format!("{PREFIX} Error: {error}"));
                return;
            }
        };
        if paths.is_empty() {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: provide AB1 file paths."),
            );
            return;
        }
        let output = resolve_output_path(&paths[0], output_entry.text().as_str(), "Ab1View.png");
        let max_reads = max_spin.value_as_int().max(1) as usize;
        let show_bases = show_check.is_active();
        append_log(
            &log_view,
            &format!("{PREFIX} Drawing {} read(s) ...", paths.len()),
        );
        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                ab1_view(&paths, &output, max_reads, show_bases, &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_for_done,
                        &format!(
                            "# Multi. Ab1 View\nReads: {}\nBases: {}\nOutput: {}\n",
                            stats.reads, stats.bases, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# Multi. Ab1 View\n\nError:\n{error}\n"),
                    );
                }
            },
        );
    });

    Ok(())
}

#[cfg(test)]
mod tests {
    use std::fs;
    use std::sync::atomic::{AtomicU64, Ordering};

    use super::*;

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn fixture(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/ab1")
            .join(name)
    }

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-ab1-view-{}-{}-{}",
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
    fn writes_a_png_and_reports_reads_and_bases() {
        let work = temp_dir("render");
        let output = work.join("view.png");
        let mut messages = Vec::new();
        let stats = ab1_view(&[fixture("read1.ab1")], &output, 8, true, &mut |message| {
            messages.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.reads, 1);
        assert_eq!(stats.bases, 12);
        assert_eq!(stats.out_path, output.to_string_lossy().into_owned());
        let (width, height) = png_dimensions(&output);
        assert_eq!(width, 1800);
        assert!(height > 200);
        assert!(messages.iter().any(|line| line.contains("Read1: 12 bases")));
        assert!(messages.iter().any(|line| line.contains("Wrote")));
        let _ = fs::remove_dir_all(&work);
    }

    #[test]
    fn limits_the_number_of_reads() {
        let work = temp_dir("limit");
        let output = work.join("view.png");
        let mut messages = Vec::new();
        let stats = ab1_view(
            &[fixture("read1.ab1"), fixture("read2.ab1")],
            &output,
            1,
            false,
            &mut |message| messages.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.reads, 1);
        assert_eq!(stats.bases, 12);
        let joined = messages.join("\n");
        assert!(joined.contains("Read1"), "{joined}");
        assert!(!joined.contains("Read2"), "{joined}");
        let _ = fs::remove_dir_all(&work);
    }

    #[test]
    fn rejects_empty_input() {
        let work = temp_dir("empty");
        let output = work.join("view.png");
        let error = ab1_view(&[], &output, 8, true, &mut |_| {}).unwrap_err();
        assert_eq!(error, "Provide at least one AB1 file.");
        assert!(!output.exists());
        let _ = fs::remove_dir_all(&work);
    }
}
