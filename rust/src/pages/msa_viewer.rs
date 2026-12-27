use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};
use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[MSAViewer]";

const fn rgb(value: u32) -> (f64, f64, f64) {
    (
        ((value >> 16) & 0xff) as f64 / 255.0,
        ((value >> 8) & 0xff) as f64 / 255.0,
        (value & 0xff) as f64 / 255.0,
    )
}

const NUCLEOTIDE_COLORS: &[(char, (f64, f64, f64))] = &[
    ('A', rgb(0x10d100)),
    ('C', rgb(0x0969a2)),
    ('G', rgb(0xff8c00)),
    ('T', rgb(0xfb0a0d)),
    ('U', rgb(0xfb0a0d)),
];

const AMINO_COLORS: &[(char, (f64, f64, f64))] = &[
    ('A', rgb(0x0969a2)),
    ('R', rgb(0xfb0a0d)),
    ('D', rgb(0x10d100)),
    ('C', rgb(0xff8c00)),
    ('Q', rgb(0x0969a2)),
    ('E', rgb(0xfb0a0d)),
    ('H', rgb(0x10d100)),
    ('I', rgb(0xff8c00)),
    ('G', rgb(0x0969a2)),
    ('N', rgb(0xfb0a0d)),
    ('L', rgb(0x10d100)),
    ('K', rgb(0xff8c00)),
    ('M', rgb(0x0969a2)),
    ('F', rgb(0xfb0a0d)),
    ('P', rgb(0x10d100)),
    ('S', rgb(0xff8c00)),
    ('T', rgb(0x0969a2)),
    ('W', rgb(0xfb0a0d)),
    ('Y', rgb(0x10d100)),
    ('V', rgb(0xff8c00)),
];

const WHITE: (f64, f64, f64) = (1.0, 1.0, 1.0);
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const DARK: (f64, f64, f64) = rgb(0x241f31);
const POSITION_COLOR: (f64, f64, f64) = rgb(0x5e5c64);
const FILL_GRAY: (f64, f64, f64) = rgb(0xdeddda);

#[derive(Clone, Copy)]
enum TextAlign {
    Center,
    Right,
}

#[derive(Debug, Clone)]
pub(crate) struct MsaStats {
    pub out_path: String,
    pub sequences: usize,
    pub length: usize,
    pub blocks: usize,
    pub kind: &'static str,
}

pub(crate) fn read_alignment(path: &Path) -> Result<Vec<(String, String)>, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let mut records: Vec<(String, String)> = Vec::new();
    let mut name: Option<String> = None;
    let mut chunks: Vec<String> = Vec::new();
    for line in text.lines() {
        if let Some(header) = line.strip_prefix('>') {
            if let Some(previous) = name.take() {
                records.push((previous, chunks.join("").to_uppercase()));
            }
            let header = header.trim();
            name = Some(if header.is_empty() {
                format!("sequence_{}", records.len() + 1)
            } else {
                header.to_string()
            });
            chunks.clear();
        } else if name.is_some() {
            chunks.push(line.trim().to_string());
        }
    }
    if let Some(previous) = name.take() {
        records.push((previous, chunks.join("").to_uppercase()));
    }
    if records.is_empty() {
        return Err("No FASTA records found (headers must start with >).".to_string());
    }
    let length = records[0].1.chars().count();
    if records
        .iter()
        .any(|(_name, sequence)| sequence.chars().count() != length)
    {
        return Err(
            "Sequences have different lengths; the input must be an alignment of equal-length sequences."
                .to_string(),
        );
    }
    Ok(records)
}

pub(crate) fn resolve_output_path(input: &Path, output: &str) -> PathBuf {
    let output = output.trim();
    let mut path = if output.is_empty() || Path::new(output).is_dir() {
        let directory = if output.is_empty() {
            input
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .unwrap_or_else(|| Path::new("."))
        } else {
            Path::new(output)
        };
        directory.join("MSAView.png")
    } else {
        PathBuf::from(output)
    };
    if !path
        .to_string_lossy()
        .to_ascii_lowercase()
        .ends_with(".png")
    {
        let mut value = path.into_os_string();
        value.push(".png");
        path = PathBuf::from(value);
    }
    path
}

fn palette_color(is_dna: bool, character: char) -> Option<(f64, f64, f64)> {
    let colors = if is_dna {
        NUCLEOTIDE_COLORS
    } else {
        AMINO_COLORS
    };
    colors
        .iter()
        .find(|(candidate, _color)| *candidate == character)
        .map(|(_candidate, color)| *color)
}

fn text_advance(context: &Context, value: &str, family: &str, size: f64) -> f64 {
    let _ = context.save();
    context.select_font_face(family, FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    let advance = context
        .text_extents(value)
        .map(|extents| extents.x_advance())
        .unwrap_or(0.0);
    let _ = context.restore();
    advance
}

fn draw_centered_text(
    context: &Context,
    value: &str,
    x: f64,
    y: f64,
    family: &str,
    size: f64,
    align: TextAlign,
    color: (f64, f64, f64),
) {
    let _ = context.save();
    context.select_font_face(family, FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let extents = context.text_extents(value).ok();
    let advance = extents.map(|value| value.x_advance()).unwrap_or(0.0);
    let start = match align {
        TextAlign::Center => x - advance / 2.0,
        TextAlign::Right => x - advance,
    };
    let baseline = match extents {
        Some(extents) => y - extents.y_bearing() - extents.height() / 2.0,
        None => y,
    };
    context.move_to(start, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

fn render_alignment_png(
    records: &[(String, String)],
    out_png: &Path,
    char_per_line: usize,
    color: bool,
    fill: bool,
    show_ids: bool,
    title: &str,
    is_dna: bool,
    blocks: usize,
) -> Result<(), String> {
    let rows = records.len();
    let total_rows = blocks * (rows + 2);
    let width_in = 7.0_f64.max(char_per_line as f64 * 0.13 + 3.0);
    let height_in = 2.5_f64.max((total_rows as f64 * 0.19 + 1.2).min(40.0));
    let width = (width_in * DPI).round() as i32;
    let height = (height_in * DPI).round() as i32;
    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let label_size = 6.0 * PT_TO_PX;
    let title_size = 12.0 * PT_TO_PX;
    let row_chars: Vec<Vec<char>> = records
        .iter()
        .map(|(_name, sequence)| sequence.chars().collect())
        .collect();
    let last_position = if blocks == 0 {
        1
    } else {
        (blocks - 1) * char_per_line + 1
    };
    let max_label = records
        .iter()
        .map(|(name, _sequence)| text_advance(&context, name, "Monospace", label_size))
        .fold(
            text_advance(
                &context,
                &last_position.to_string(),
                "Monospace",
                label_size,
            ),
            f64::max,
        );
    let right_margin = 0.08 * DPI;
    let max_left = (width as f64 - right_margin - 1.0).max(0.0);
    let left_margin = (max_label + 0.2 * DPI).max(0.35 * DPI).min(max_left);
    let top_margin = if title.is_empty() {
        0.12 * DPI
    } else {
        title_size + 0.25 * DPI
    };
    let bottom_margin = 0.08 * DPI;
    let available_width = (width as f64 - left_margin - right_margin).max(1.0);
    let available_height = (height as f64 - top_margin - bottom_margin).max(1.0);
    let x_min = -0.5 - records[0].0.chars().count() as f64 * 0.02 - 4.0;
    let x_max = char_per_line as f64 + 0.5;
    let x_span = (x_max - x_min).max(1.0);
    let y_span = total_rows as f64 + 0.5;
    let cell_width = available_width / x_span;
    let row_height = available_height / y_span;
    let map_x = |value: f64| left_margin + (value - x_min) / x_span * available_width;
    let map_y = |value: f64| height as f64 - top_margin - value / y_span * available_height;

    if !title.is_empty() {
        draw_centered_text(
            &context,
            title,
            width as f64 / 2.0,
            top_margin * 0.4,
            "Sans",
            title_size,
            TextAlign::Center,
            BLACK,
        );
    }

    let label_x = map_x(-0.6);
    for block in 0..blocks {
        let top = total_rows as f64 - block as f64 * (rows as f64 + 2.0);
        let start = block * char_per_line;
        draw_centered_text(
            &context,
            &(start + 1).to_string(),
            label_x,
            map_y(top - 1.0),
            "Monospace",
            label_size,
            TextAlign::Right,
            POSITION_COLOR,
        );
        for (row, characters) in row_chars.iter().enumerate() {
            let y_center = map_y(top - 2.0 - row as f64);
            if show_ids {
                draw_centered_text(
                    &context,
                    &records[row].0,
                    label_x,
                    y_center,
                    "Monospace",
                    label_size,
                    TextAlign::Right,
                    BLACK,
                );
            }
            let end = (start + char_per_line).min(characters.len());
            for (index, character) in characters
                .iter()
                .enumerate()
                .skip(start)
                .take(end.saturating_sub(start))
            {
                let offset = (index - start) as f64;
                let x_center = map_x(offset);
                let palette_color = palette_color(is_dna, *character);
                let mut text_color = DARK;
                if fill && palette_color.is_some() {
                    let face = if color {
                        palette_color.unwrap()
                    } else {
                        FILL_GRAY
                    };
                    context.set_source_rgb(face.0, face.1, face.2);
                    context.rectangle(
                        x_center - 0.45 * cell_width,
                        y_center - 0.42 * row_height,
                        0.9 * cell_width,
                        0.84 * row_height,
                    );
                    let _ = context.fill();
                    text_color = if color { WHITE } else { DARK };
                } else if color {
                    text_color = palette_color.unwrap_or(DARK);
                }
                draw_centered_text(
                    &context,
                    &character.to_string(),
                    x_center,
                    y_center,
                    "Monospace",
                    label_size,
                    TextAlign::Center,
                    text_color,
                );
            }
        }
    }

    drop(context);
    surface.flush();
    let mut file = File::create(out_png).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())
}

pub(crate) fn msa_viewer(
    path: &Path,
    out_png: &Path,
    char_per_line: i64,
    color: bool,
    fill: bool,
    show_ids: bool,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<MsaStats, String> {
    if !path.is_file() {
        return Err(format!("Alignment not found: {}", path.display()));
    }
    if char_per_line < 10 {
        return Err("Chars per line must be at least 10.".to_string());
    }
    let char_per_line = char_per_line as usize;
    let records = read_alignment(path)?;
    let length = records[0].1.chars().count();
    let is_dna = records.iter().all(|(_name, sequence)| {
        sequence
            .chars()
            .all(|character| "ACGTUN-.".contains(character))
    });
    let blocks = (length + char_per_line - 1) / char_per_line;
    render_alignment_png(
        &records,
        out_png,
        char_per_line,
        color,
        fill,
        show_ids,
        title,
        is_dna,
        blocks,
    )?;
    let kind = if is_dna { "nucleotide" } else { "protein" };
    log(&format!(
        "{PREFIX} {} sequence(s), length {} ({}, {} block(s))",
        records.len(),
        length,
        kind,
        blocks
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(MsaStats {
        out_path: out_png.to_string_lossy().into_owned(),
        sequences: records.len(),
        length,
        blocks,
        kind,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Simple MSA Viewer page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_button = widget::<gtk::Button>(builder, "input_btn")?;
    let per_line_spin = widget::<gtk::SpinButton>(builder, "per_line_spin")?;
    let color_check = widget::<gtk::CheckButton>(builder, "color_check")?;
    let fill_check = widget::<gtk::CheckButton>(builder, "fill_check")?;
    let ids_check = widget::<gtk::CheckButton>(builder, "ids_check")?;
    let title_entry = widget::<gtk::Entry>(builder, "title_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(
        &input_button,
        &input_entry,
        window,
        false,
        "Select Aligned FASTA",
    );
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        true,
        "Save MSA View PNG",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let input_text = input_entry.text().trim().to_string();
        if input_text.is_empty() || !Path::new(&input_text).is_file() {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: select an aligned FASTA file."),
            );
            return;
        }
        let input_path = PathBuf::from(&input_text);
        let output_path = resolve_output_path(&input_path, &output_entry.text());
        let char_per_line = per_line_spin.value_as_int() as i64;
        let color = color_check.is_active();
        let fill = fill_check.is_active();
        let show_ids = ids_check.is_active();
        let title = title_entry.text().trim().to_string();
        append_log(&log_view, &format!("{PREFIX} Drawing {input_text} ..."));

        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                msa_viewer(
                    &input_path,
                    &output_path,
                    char_per_line,
                    color,
                    fill,
                    show_ids,
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_for_done,
                        &format!(
                            "# Simple MSA Viewer\nSequences: {}\nAlignment length: {}\nMolecule: {}\nBlocks: {}\nOutput: {}\n",
                            stats.sequences,
                            stats.length,
                            stats.kind,
                            stats.blocks,
                            stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# Simple MSA Viewer\n\nError:\n{error}\n"),
                    );
                }
            },
        );
    });
    Ok(())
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

fn bind_file_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    save: bool,
    title: &'static str,
) {
    let entry = entry.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title(title);
        dialog.set_modal(true);
        let entry = entry.clone();
        if save {
            dialog.save(Some(&window), None::<&gio::Cancellable>, move |result| {
                if let Ok(file) = result {
                    if let Some(path) = file.path() {
                        entry.set_text(&path.to_string_lossy());
                    }
                }
            });
        } else {
            dialog.open(Some(&window), None::<&gio::Cancellable>, move |result| {
                if let Ok(file) = result {
                    if let Some(path) = file.path() {
                        entry.set_text(&path.to_string_lossy());
                    }
                }
            });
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

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-msa-viewer-{}-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos(),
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
    fn read_alignment_matches_python_names_and_errors() {
        let work = temp_dir("parse");
        let input = work.join("input.fa");
        fs::write(
            &input,
            "ignored before header\n>seq1 description\nacgt\nac\n>\nTTTT\nTT\n",
        )
        .unwrap();
        let records = read_alignment(&input).unwrap();
        assert_eq!(
            records,
            vec![
                ("seq1 description".to_string(), "ACGTAC".to_string()),
                ("sequence_2".to_string(), "TTTTTT".to_string()),
            ]
        );

        fs::write(&input, ">a\nAC\n>b\nAAA\n").unwrap();
        let error = read_alignment(&input).unwrap_err();
        assert!(
            error.contains("Sequences have different lengths"),
            "{error}"
        );
        fs::write(&input, "\n\n").unwrap();
        let error = read_alignment(&input).unwrap_err();
        assert!(error.contains("No FASTA records found"), "{error}");
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn output_paths_match_python_rules() {
        let work = temp_dir("output");
        let input = work.join("alignment.fa");
        assert_eq!(resolve_output_path(&input, ""), work.join("MSAView.png"));
        assert_eq!(
            resolve_output_path(&input, &work.to_string_lossy()),
            work.join("MSAView.png")
        );
        assert_eq!(
            resolve_output_path(&input, &work.join("custom").to_string_lossy()),
            work.join("custom.png")
        );
        assert_eq!(
            resolve_output_path(&input, &work.join("custom.PNG").to_string_lossy()),
            work.join("custom.PNG")
        );
        assert_eq!(
            resolve_output_path(Path::new("alignment.fa"), ""),
            PathBuf::from("./MSAView.png")
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn msa_viewer_renders_dna_and_protein_with_python_sizes() {
        let work = temp_dir("render");
        let dna = work.join("dna.fa");
        fs::write(&dna, ">seq1\nACGTACGT\n>seq2\nACGTTCGT\n>seq3\nACGTACGA\n").unwrap();
        let dna_png = work.join("dna.png");
        let mut logs = Vec::new();
        let stats = msa_viewer(
            &dna,
            &dna_png,
            20,
            true,
            true,
            true,
            "Test MSA",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.sequences, 3);
        assert_eq!(stats.length, 8);
        assert_eq!(stats.blocks, 1);
        assert_eq!(stats.kind, "nucleotide");
        assert_eq!(stats.out_path, dna_png.to_string_lossy());
        assert!(logs.contains(&format!(
            "{PREFIX} 3 sequence(s), length 8 (nucleotide, 1 block(s))"
        )));
        assert!(logs.contains(&format!("{PREFIX} Wrote {}", dna_png.display())));
        assert_eq!(png_dimensions(&dna_png), (1050, 375));

        let protein = work.join("protein.fa");
        fs::write(
            &protein,
            ">p1\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ\n>p2\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVA\n",
        )
        .unwrap();
        let protein_png = work.join("protein.png");
        let mut protein_logs = Vec::new();
        let stats = msa_viewer(
            &protein,
            &protein_png,
            10,
            true,
            true,
            false,
            "",
            &mut |message| protein_logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.kind, "protein");
        assert!(stats.blocks > 1);
        assert!(protein_logs[0].contains("(protein,"));
        let length = stats.length;
        let blocks = (length + 9) / 10;
        let total_rows = blocks * 4;
        let expected_height =
            (2.5_f64.max((total_rows as f64 * 0.19 + 1.2).min(40.0)) * DPI).round() as u32;
        assert_eq!(png_dimensions(&protein_png), (1050, expected_height));

        let error = msa_viewer(
            &dna,
            &work.join("bad.png"),
            9,
            true,
            true,
            true,
            "",
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(error, "Chars per line must be at least 10.");
        let _ = fs::remove_dir_all(work);
    }
}
