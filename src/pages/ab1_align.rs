use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::ab1_utils::{base_color, read_ab1, read_paths, resolve_output_path};
use super::file_chooser::{self, ChooserMode};

const PREFIX: &str = "[Ab1Align]";
const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const WIDTH_IN: f64 = 12.0;
const TOP_MARGIN: f64 = 58.0;
const BOTTOM_MARGIN: f64 = 18.0;
const BLOCK_OVERHEAD: f64 = 50.0;
const ROW_HEIGHT: f64 = 45.0;
const MAX_FIGURE_HEIGHT: f64 = 20_000.0;
const MAX_BLOCKS: usize = 40;
const MAX_ALIGNMENT_CELLS: usize = 36_000_000;
const NEG: i32 = -1_000_000_000;

const MISMATCH_COLOR: (f64, f64, f64) = (
    0xf6 as f64 / 255.0,
    0x61 as f64 / 255.0,
    0x51 as f64 / 255.0,
);
const INSERTION_COLOR: (f64, f64, f64) = (
    0x35 as f64 / 255.0,
    0x84 as f64 / 255.0,
    0xe4 as f64 / 255.0,
);
const GAP_COLOR: (f64, f64, f64) = (
    0x9a as f64 / 255.0,
    0x99 as f64 / 255.0,
    0x96 as f64 / 255.0,
);

#[derive(Debug, Clone)]
pub(crate) struct Ab1AlignStats {
    pub(crate) out_path: String,
    pub(crate) reads: usize,
    pub(crate) columns: usize,
}

#[derive(Clone, Copy)]
enum HAlign {
    Left,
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
        HAlign::Left => x,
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

fn best_of(a: (i32, u8), b: (i32, u8)) -> (i32, u8) {
    if a.0 >= b.0 { a } else { b }
}

pub(crate) fn align_to_reference(reference: &str, query: &str) -> Result<(String, String), String> {
    if reference.is_empty() || query.is_empty() {
        return Err("Cannot align an empty base-call sequence.".to_string());
    }
    let reference: Vec<char> = reference.chars().collect();
    let query: Vec<char> = query.chars().collect();
    let n = reference.len();
    let m = query.len();
    match n.checked_mul(m) {
        Some(cells) if cells <= MAX_ALIGNMENT_CELLS => {}
        Some(_) | None => {
            return Err(
                "The reads are too long to align in one page; reduce the read length.".to_string(),
            );
        }
    }

    let mut trace = vec![0u8; (n + 1) * (m + 1)];
    let mut prev_m = vec![NEG; m + 1];
    let mut prev_x = vec![NEG; m + 1];
    let mut prev_y = vec![NEG; m + 1];
    prev_m[0] = 0;
    for (j, value) in prev_y.iter_mut().enumerate().skip(1) {
        *value = -2 - (j as i32 - 1);
    }

    for i in 1..=n {
        let mut current_m = vec![NEG; m + 1];
        let mut current_x = vec![NEG; m + 1];
        let mut current_y = vec![NEG; m + 1];
        current_x[0] = -2 - (i as i32 - 1);

        for j in 1..=m {
            let (diag_score, m_pred) = best_of(
                (prev_m[j - 1], 0),
                best_of((prev_x[j - 1], 1), (prev_y[j - 1], 2)),
            );
            let score = if reference[i - 1] == query[j - 1] {
                1
            } else {
                -1
            };
            current_m[j] = diag_score + score;

            let (x_score, x_pred) = if j == m {
                best_of((prev_m[j], 0), (prev_x[j], 1))
            } else {
                best_of((prev_m[j] - 2, 0), (prev_x[j] - 1, 1))
            };
            current_x[j] = x_score;

            let (y_score, y_pred) = if i == n {
                best_of((current_m[j - 1], 0), (current_y[j - 1], 2))
            } else {
                best_of((current_m[j - 1] - 2, 0), (current_y[j - 1] - 1, 2))
            };
            current_y[j] = y_score;

            trace[i * (m + 1) + j] = m_pred | (x_pred << 2) | (y_pred << 4);
        }

        prev_m = current_m;
        prev_x = current_x;
        prev_y = current_y;
    }

    let (_, mut state) = best_of((prev_m[m], 0), best_of((prev_x[m], 1), (prev_y[m], 2)));
    let mut i = n;
    let mut j = m;
    let mut aligned_reference = Vec::new();
    let mut aligned_query = Vec::new();
    while i > 0 || j > 0 {
        if i == 0 {
            aligned_reference.push('-');
            aligned_query.push(query[j - 1]);
            j -= 1;
            continue;
        }
        if j == 0 {
            aligned_reference.push(reference[i - 1]);
            aligned_query.push('-');
            i -= 1;
            continue;
        }
        match state {
            0 => {
                aligned_reference.push(reference[i - 1]);
                aligned_query.push(query[j - 1]);
                let cell = trace[i * (m + 1) + j];
                state = cell & 0b11;
                i -= 1;
                j -= 1;
            }
            1 => {
                aligned_reference.push(reference[i - 1]);
                aligned_query.push('-');
                let cell = trace[i * (m + 1) + j];
                state = (cell >> 2) & 0b11;
                i -= 1;
            }
            2 => {
                aligned_reference.push('-');
                aligned_query.push(query[j - 1]);
                let cell = trace[i * (m + 1) + j];
                state = (cell >> 4) & 0b11;
                j -= 1;
            }
            _ => unreachable!("alignment traceback state is two bits"),
        }
    }
    aligned_reference.reverse();
    aligned_query.reverse();
    Ok((
        aligned_reference.into_iter().collect(),
        aligned_query.into_iter().collect(),
    ))
}

fn render_alignment_png(
    rows: &[(String, String, String)],
    columns: usize,
    block_width: usize,
    out_png: &Path,
) -> Result<(), String> {
    let block_width = block_width.max(1);
    let blocks = ((columns + block_width - 1) / block_width)
        .max(1)
        .min(MAX_BLOCKS);
    let width = WIDTH_IN * DPI;
    let block_height = BLOCK_OVERHEAD + rows.len() as f64 * ROW_HEIGHT;
    let natural_height = TOP_MARGIN + BOTTOM_MARGIN + blocks as f64 * block_height;
    if natural_height > MAX_FIGURE_HEIGHT {
        return Err(format!(
            "The alignment figure would be too tall to render ({} block(s) x {} read(s)). Reduce Max Reads or increase Columns per Block.",
            blocks,
            rows.len()
        ));
    }
    let height = natural_height;
    let surface = ImageSurface::create(Format::ARgb32, width.round() as i32, height.round() as i32)
        .map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let sample_size = 7.0 * PT_TO_PX;
    let title_size = 7.0 * PT_TO_PX;
    let base_size = 7.0 * PT_TO_PX;
    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let max_sample_width = rows
        .iter()
        .map(|row| text_advance(&scratch, &row.0, sample_size))
        .fold(0.0_f64, f64::max);
    drop(scratch);
    drop(scratch_surface);

    let left_margin = (max_sample_width + 30.0).max(80.0);
    let sample_right = left_margin - 5.0;
    let plot_left = left_margin + 5.0;
    let plot_right = width - 30.0;
    let cell_width = ((plot_right - plot_left).max(1.0) / block_width as f64).max(1.0);
    draw_label(
        &context,
        "Multi. Ab1 Align",
        width / 2.0,
        22.0,
        10.0 * PT_TO_PX,
        (0.0, 0.0, 0.0),
        HAlign::Center,
        true,
    );

    let parsed_rows: Vec<(Vec<char>, Vec<char>)> = rows
        .iter()
        .map(|row| (row.1.chars().collect(), row.2.chars().collect()))
        .collect();

    for block in 0..blocks {
        let start = block * block_width;
        let end = (start + block_width).min(columns);
        let block_top = TOP_MARGIN + block as f64 * block_height;
        draw_label(
            &context,
            &format!("Columns {}-{}", start + 1, end),
            plot_left,
            block_top + 20.0,
            title_size,
            (0.0, 0.0, 0.0),
            HAlign::Left,
            false,
        );
        for (row_index, row) in rows.iter().enumerate() {
            let center_y = block_top + BLOCK_OVERHEAD + (row_index as f64 + 0.5) * ROW_HEIGHT;
            draw_label(
                &context,
                &row.0,
                sample_right,
                center_y,
                sample_size,
                (0.0, 0.0, 0.0),
                HAlign::Right,
                true,
            );
            let (reference_row, query_row) = &parsed_rows[row_index];
            for column in start..end {
                let Some(base) = query_row.get(column).copied() else {
                    continue;
                };
                let reference_base = reference_row.get(column).copied().unwrap_or('-');
                let x = plot_left + (column - start) as f64 * cell_width + cell_width / 2.0;
                let mismatch = row_index > 0 && reference_base != '-' && base != reference_base;
                let insertion = row_index > 0 && reference_base == '-';
                if mismatch || insertion {
                    let fill = if mismatch {
                        MISMATCH_COLOR
                    } else {
                        INSERTION_COLOR
                    };
                    context.set_source_rgb(fill.0, fill.1, fill.2);
                    context.rectangle(
                        x - cell_width * 0.45,
                        center_y - ROW_HEIGHT * 0.42,
                        cell_width * 0.9,
                        ROW_HEIGHT * 0.84,
                    );
                    let _ = context.fill();
                }
                let color = if base == '-' {
                    GAP_COLOR
                } else if mismatch || insertion {
                    (1.0, 1.0, 1.0)
                } else {
                    base_color(base)
                };
                draw_label(
                    &context,
                    &base.to_string(),
                    x,
                    center_y,
                    base_size,
                    color,
                    HAlign::Center,
                    true,
                );
            }
        }
    }

    drop(context);
    surface.flush();
    let mut file = File::create(out_png).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())?;
    Ok(())
}

pub(crate) fn ab1_align(
    paths: &[PathBuf],
    out_png: &Path,
    max_reads: usize,
    block_width: usize,
    log: &mut dyn FnMut(&str),
) -> Result<Ab1AlignStats, String> {
    if paths.is_empty() {
        return Err("Provide at least one AB1 file.".to_string());
    }
    let selected = &paths[..paths.len().min(max_reads.max(1))];
    let reads: Vec<_> = selected
        .iter()
        .map(|path| read_ab1(path))
        .collect::<Result<Vec<_>, _>>()?;
    if reads.iter().any(|read| read.bases.is_empty()) {
        return Err("Cannot align an empty base-call sequence.".to_string());
    }
    let reference = &reads[0];
    let mut aligned_rows = Vec::with_capacity(reads.len());
    aligned_rows.push((
        reference.sample.clone(),
        reference.bases.clone(),
        reference.bases.clone(),
    ));
    for read in reads.iter().skip(1) {
        let (reference_aligned, query_aligned) = align_to_reference(&reference.bases, &read.bases)?;
        log(&format!(
            "{PREFIX} {}: aligned to {}",
            read.sample, reference.sample
        ));
        aligned_rows.push((read.sample.clone(), reference_aligned, query_aligned));
    }
    let columns = aligned_rows
        .iter()
        .map(|row| row.1.chars().count())
        .max()
        .unwrap_or(0);
    render_alignment_png(&aligned_rows, columns, block_width, out_png)?;
    log(&format!(
        "{PREFIX} {} read(s), {} alignment columns",
        reads.len(),
        columns
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(Ab1AlignStats {
        out_path: out_png.to_string_lossy().into_owned(),
        reads: reads.len(),
        columns,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Multi. Ab1 Align page is missing widget #{name}"))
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
    let width_spin = widget::<gtk::SpinButton>(builder, "width_spin")?;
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
        "Save Alignment Figure",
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
        if paths.len() < 2 {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: provide at least two AB1 files."),
            );
            return;
        }
        let output = resolve_output_path(&paths[0], output_entry.text().as_str(), "Ab1Align.png");
        let max_reads = max_spin.value_as_int().max(1) as usize;
        let block_width = width_spin.value_as_int().max(1) as usize;
        append_log(
            &log_view,
            &format!("{PREFIX} Aligning {} read(s) ...", paths.len()),
        );
        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                ab1_align(&paths, &output, max_reads, block_width, &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_for_done,
                        &format!(
                            "# Multi. Ab1 Align\nReads: {}\nColumns: {}\nOutput: {}\n",
                            stats.reads, stats.columns, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# Multi. Ab1 Align\n\nError:\n{error}\n"),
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
            "gntools-rs-ab1-align-{}-{}-{}",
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
    fn aligns_with_matches_mismatches_and_overhangs() {
        assert_eq!(
            align_to_reference("ACGT", "ACGT").unwrap(),
            ("ACGT".to_string(), "ACGT".to_string())
        );
        assert_eq!(
            align_to_reference("ACGT", "ACGTT").unwrap(),
            ("ACGT-".to_string(), "ACGTT".to_string())
        );
        assert_eq!(
            align_to_reference("ACGTT", "ACGT").unwrap(),
            ("ACGTT".to_string(), "ACGT-".to_string())
        );
        assert_eq!(
            align_to_reference("ACGT", "TACGT").unwrap(),
            ("-ACGT".to_string(), "TACGT".to_string())
        );
        assert_eq!(
            align_to_reference("ACGT", "AGT").unwrap(),
            ("ACGT".to_string(), "A-GT".to_string())
        );
        assert_eq!(
            align_to_reference("ACGT", "ACCT").unwrap(),
            ("ACGT".to_string(), "ACCT".to_string())
        );
        assert_eq!(
            align_to_reference("AAAA", "TTTTAA").unwrap(),
            ("--AAAA".to_string(), "TTTTAA".to_string())
        );
        assert!(
            align_to_reference("", "ACGT")
                .unwrap_err()
                .contains("empty")
        );
    }

    #[test]
    fn writes_alignment_png_and_reports_columns() {
        let work = temp_dir("render");
        let output = work.join("align.png");
        let mut messages = Vec::new();
        let stats = ab1_align(
            &[fixture("read1.ab1"), fixture("read2.ab1")],
            &output,
            8,
            60,
            &mut |message| messages.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.reads, 2);
        assert_eq!(stats.columns, 13);
        let (width, height) = png_dimensions(&output);
        assert_eq!(width, 1800);
        assert!(height > 100);
        let joined = messages.join("\n");
        assert!(joined.contains("Read2: aligned to Read1"), "{joined}");
        assert!(
            joined.contains("2 read(s), 13 alignment columns"),
            "{joined}"
        );
        let _ = fs::remove_dir_all(&work);
    }

    #[test]
    fn rejects_empty_input_or_empty_bases() {
        let work = temp_dir("empty");
        let output = work.join("align.png");
        let error = ab1_align(&[], &output, 8, 60, &mut |_| {}).unwrap_err();
        assert_eq!(error, "Provide at least one AB1 file.");
        let _ = fs::remove_dir_all(&work);
    }
}
