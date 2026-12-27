use std::ffi::OsString;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use gtk::glib;
use gtk::{gio, prelude::*};

use super::RunState;
use super::fasta_id_utils::{format_fasta_record, parse_fasta_text, read_fasta_file, split_header};
use super::orf_utils::{clean_sequence, longest_orf_from_frames, six_frame_translations};

const PREFIX: &str = "[SixFrame]";
const DISPLAY_LIMIT: usize = 1_000_000;

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct SixFrameOutcome {
    pub(crate) result_text: String,
    pub(crate) message: String,
    pub(crate) sequence_count: usize,
}

fn append_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut value: OsString = path.as_os_str().to_os_string();
    value.push(suffix);
    PathBuf::from(value)
}

fn append_preview(parts: &mut Vec<String>, shown: &mut usize, text: &str, truncated: &mut bool) {
    if *shown >= DISPLAY_LIMIT {
        *truncated = true;
        return;
    }
    let remaining = DISPLAY_LIMIT - *shown;
    let total = text.chars().count();
    if total <= remaining {
        parts.push(text.to_string());
        *shown += total;
    } else {
        let take: String = text.chars().take(remaining).collect();
        *shown += take.chars().count();
        parts.push(take);
        *truncated = true;
    }
}

fn run_six_frame_records(
    records: Vec<(String, String)>,
    output_path: Option<&Path>,
) -> Result<SixFrameOutcome, String> {
    let longest_path = output_path.map(|path| append_suffix(path, ".LongestORF"));
    let mut all_handle = match output_path {
        Some(path) => Some(BufWriter::new(File::create(path).map_err(|error| {
            format!("Could not create output file {}: {error}", path.display())
        })?)),
        None => None,
    };
    let mut longest_handle = match longest_path.as_deref() {
        Some(path) => Some(BufWriter::new(File::create(path).map_err(|error| {
            format!("Could not create output file {}: {error}", path.display())
        })?)),
        None => None,
    };
    let mut all_parts = Vec::new();
    let mut longest_parts = Vec::new();
    let mut all_shown = 0usize;
    let mut longest_shown = 0usize;
    let mut truncated = false;
    let mut seq_count = 0usize;

    for (header, raw_sequence) in records {
        seq_count += 1;
        let seq_id = split_header(&header).0;
        let sequence = clean_sequence(&raw_sequence);
        let frames = six_frame_translations(&sequence, true);
        for frame in &frames {
            let text =
                format_fasta_record(&format!("{seq_id} - frame {}", frame.frame), &frame.protein);
            if let Some(writer) = all_handle.as_mut() {
                writer
                    .write_all(text.as_bytes())
                    .map_err(|error| format!("Could not write output file: {error}"))?;
            }
            append_preview(&mut all_parts, &mut all_shown, &text, &mut truncated);
        }
        let (best_frame, best_peptide) = longest_orf_from_frames(&frames);
        let text = format_fasta_record(&format!("{seq_id} - frame {best_frame}"), &best_peptide);
        if let Some(writer) = longest_handle.as_mut() {
            writer
                .write_all(text.as_bytes())
                .map_err(|error| format!("Could not write output file: {error}"))?;
        }
        append_preview(
            &mut longest_parts,
            &mut longest_shown,
            &text,
            &mut truncated,
        );
    }
    if seq_count == 0 {
        return Err("No FASTA records found in input.".to_string());
    }
    if let Some(writer) = all_handle.as_mut() {
        writer
            .flush()
            .map_err(|error| format!("Could not flush output file: {error}"))?;
    }
    if let Some(writer) = longest_handle.as_mut() {
        writer
            .flush()
            .map_err(|error| format!("Could not flush output file: {error}"))?;
    }
    let mut result_text = format!(
        "# Six-frame translations ({seq_count} sequence(s))\n{}",
        all_parts.concat()
    );
    result_text.push_str(&format!(
        "\n# Longest ORF per sequence\n{}",
        longest_parts.concat()
    ));
    if truncated || result_text.chars().count() > DISPLAY_LIMIT {
        result_text = result_text.chars().take(DISPLAY_LIMIT).collect::<String>();
        result_text.push_str(
            "\n# ... Result truncated at 1,000,000 characters. Set an Output File to save both complete files. ...\n",
        );
    }
    let mut message = format!(
        "{PREFIX} Finished: {seq_count} sequence(s), {} frame translation record(s) and {seq_count} longest-ORF record(s).",
        seq_count * 6
    );
    if let Some(path) = output_path {
        message.push_str(&format!(
            "\n{PREFIX} Output files:\n  {}\n  {}",
            path.display(),
            append_suffix(path, ".LongestORF").display()
        ));
    }
    Ok(SixFrameOutcome {
        result_text,
        message,
        sequence_count: seq_count,
    })
}

pub(crate) fn run_six_frame_from_path(
    input_path: &Path,
    output_path: Option<&Path>,
) -> Result<SixFrameOutcome, String> {
    let records = read_fasta_file(input_path)?;
    run_six_frame_records(records, output_path)
}

pub(crate) fn run_six_frame_from_text(
    text: &str,
    output_path: Option<&Path>,
) -> Result<SixFrameOutcome, String> {
    let records = parse_fasta_text(text);
    run_six_frame_records(records, output_path)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Six Frame Translate page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_notebook = widget::<gtk::Notebook>(builder, "input_notebook")?;
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_browse_button = widget::<gtk::Button>(builder, "input_browse_btn")?;
    let input_textview = widget::<gtk::TextView>(builder, "input_textview")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_browse_button = widget::<gtk::Button>(builder, "output_browse_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(
        &input_browse_button,
        &input_entry,
        window,
        false,
        "Select Input Nucleotide Fasta File",
    );
    bind_file_chooser(
        &output_browse_button,
        &output_entry,
        window,
        true,
        "Save Six Frame Translations",
    );
    add_input_drop_target(&input_entry);
    add_output_drop_target(&output_entry, &input_entry);
    add_paste_drop_target(&input_textview, &log_view);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let mut input_path: Option<String> = None;
        let mut input_text: Option<String> = None;
        if input_notebook.current_page() == Some(0) {
            let path = input_entry.text().trim().to_string();
            if path.is_empty() || !Path::new(&path).is_file() {
                append_log(
                    &log_view,
                    &format!(
                        "{PREFIX} Error: Input FASTA file not found: {}",
                        if path.is_empty() { "(not set)" } else { &path }
                    ),
                );
                return;
            }
            input_path = Some(path);
        } else {
            let text = read_text(&input_textview);
            if text.trim().is_empty() {
                append_log(&log_view, &format!("{PREFIX} Error: Paste Input is empty."));
                return;
            }
            input_text = Some(text);
        }

        let mut output_path = output_entry.text().trim().to_string();
        if !output_path.is_empty() && Path::new(&output_path).is_dir() {
            let base = match input_path.as_deref() {
                Some(input) => format!(
                    "{}.six_frame.fa",
                    Path::new(input)
                        .file_stem()
                        .unwrap_or_default()
                        .to_string_lossy()
                ),
                None => "six_frame.fa".to_string(),
            };
            output_path = Path::new(&output_path)
                .join(base)
                .to_string_lossy()
                .into_owned();
            output_entry.set_text(&output_path);
        }
        if !output_path.is_empty() {
            let output = PathBuf::from(&output_path);
            let parent = absolute_parent(&output);
            if !parent.is_dir() {
                append_log(
                    &log_view,
                    &format!(
                        "{PREFIX} Error: Output directory does not exist: {}",
                        parent.display()
                    ),
                );
                return;
            }
            if let Some(input) = input_path.as_deref() {
                let input_real = real_path(Path::new(input));
                let outputs = [output.clone(), append_suffix(&output, ".LongestORF")];
                if outputs.iter().any(|path| real_path(path) == input_real) {
                    append_log(
                        &log_view,
                        &format!("{PREFIX} Error: Output files must not overwrite the input file."),
                    );
                    return;
                }
            }
        }
        let output = if output_path.is_empty() {
            None
        } else {
            Some(PathBuf::from(&output_path))
        };
        append_log(
            &log_view,
            &format!(
                "{PREFIX} Starting: {}{}",
                input_path.as_deref().unwrap_or("Paste Input"),
                output
                    .as_ref()
                    .map(|path| format!(" -> {}", path.display()))
                    .unwrap_or_else(|| " (Result only)".to_string())
            ),
        );

        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        let path_for_worker = input_path;
        let text_for_worker = input_text;
        state.run(
            move || match path_for_worker {
                Some(path) => run_six_frame_from_path(Path::new(&path), output.as_deref()),
                None => run_six_frame_from_text(
                    text_for_worker.as_deref().unwrap_or(""),
                    output.as_deref(),
                ),
            },
            move |outcome| match outcome {
                Ok(outcome) => {
                    append_log(&log_for_done, &outcome.message);
                    set_result(&result_for_done, &outcome.result_text);
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                }
            },
        );
    });
    Ok(())
}

fn absolute_parent(path: &Path) -> PathBuf {
    let absolute = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()
            .unwrap_or_else(|_| PathBuf::from("."))
            .join(path)
    };
    absolute
        .parent()
        .map(Path::to_path_buf)
        .unwrap_or_else(|| PathBuf::from("."))
}

fn real_path(path: &Path) -> PathBuf {
    if let Ok(canonical) = std::fs::canonicalize(path) {
        return canonical;
    }
    let absolute = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()
            .unwrap_or_else(|_| PathBuf::from("."))
            .join(path)
    };
    if let Some(parent) = absolute.parent() {
        if let Ok(canonical_parent) = std::fs::canonicalize(parent) {
            if let Some(name) = absolute.file_name() {
                return canonical_parent.join(name);
            }
        }
    }
    absolute
}

fn read_text(view: &gtk::TextView) -> String {
    let buffer = view.buffer();
    buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string()
}

fn read_lossy(path: &Path) -> Result<String, String> {
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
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

fn add_input_drop_target(entry: &gtk::Entry) {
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
        if path.is_dir() {
            return false;
        }
        drop_entry.set_text(&path.to_string_lossy());
        true
    });
    entry.add_controller(target);
}

fn add_output_drop_target(entry: &gtk::Entry, input_entry: &gtk::Entry) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_entry = entry.clone();
    let drop_input = input_entry.clone();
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
        if path.is_dir() {
            let input_file = drop_input.text().trim().to_string();
            let base = if input_file.is_empty() {
                "six_frame.fa".to_string()
            } else {
                format!(
                    "{}.six_frame.fa",
                    Path::new(&input_file)
                        .file_stem()
                        .unwrap_or_default()
                        .to_string_lossy()
                )
            };
            drop_entry.set_text(&path.join(base).to_string_lossy());
        } else {
            drop_entry.set_text(&path.to_string_lossy());
        }
        true
    });
    entry.add_controller(target);
}

fn add_paste_drop_target(textview: &gtk::TextView, log_view: &gtk::TextView) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_view = textview.clone();
    let drop_log = log_view.clone();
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
        if !path.is_file() {
            return false;
        }
        match read_lossy(&path) {
            Ok(content) => {
                drop_view.buffer().set_text(&content);
                append_log(
                    &drop_log,
                    &format!("{PREFIX} Loaded FASTA from: {}", path.display()),
                );
                true
            }
            Err(error) => {
                append_log(
                    &drop_log,
                    &format!(
                        "{PREFIX} Error reading dropped file '{}': {error}",
                        path.display()
                    ),
                );
                false
            }
        }
    });
    textview.add_controller(target);
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-six-frame-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        std::fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn writes_six_frames_and_longest_orf_like_python() {
        let work = temp_dir("run");
        let input = work.join("input.fa");
        std::fs::write(&input, ">seq1 description\nATGGCCACCGGTTAA\n").unwrap();
        let output = work.join("six.fa");
        let outcome = run_six_frame_from_path(&input, Some(&output)).unwrap();
        assert_eq!(outcome.sequence_count, 1);
        let expected_all = ">seq1 - frame 1\nMATG*\n>seq1 - frame 2\nWPPV\n>seq1 - frame 3\nGHRL\n>seq1 - frame -1\nLTGGH\n>seq1 - frame -2\n*PVA\n>seq1 - frame -3\nNRWP\n";
        let expected_longest = ">seq1 - frame -1\nLTGGH\n";
        assert_eq!(std::fs::read_to_string(&output).unwrap(), expected_all);
        assert_eq!(
            std::fs::read_to_string(format!("{}.LongestORF", output.display())).unwrap(),
            expected_longest
        );
        assert_eq!(
            outcome.result_text,
            format!(
                "# Six-frame translations (1 sequence(s))\n{expected_all}\n# Longest ORF per sequence\n{expected_longest}"
            )
        );
        assert_eq!(
            outcome.message,
            format!(
                "[SixFrame] Finished: 1 sequence(s), 6 frame translation record(s) and 1 longest-ORF record(s).\n[SixFrame] Output files:\n  {}\n  {}.LongestORF",
                output.display(),
                output.display()
            )
        );
        let _ = std::fs::remove_dir_all(work);
    }

    #[test]
    fn text_input_matches_file_input() {
        let work = temp_dir("text");
        let output = work.join("six.fa");
        let outcome = run_six_frame_from_text(">seq1\nATGGCCACCGGTTAA\n", Some(&output)).unwrap();
        assert_eq!(outcome.sequence_count, 1);
        assert!(
            outcome
                .result_text
                .starts_with("# Six-frame translations (1 sequence(s))\n>seq1 - frame 1\nMATG*\n")
        );
        let _ = std::fs::remove_dir_all(work);
    }

    #[test]
    fn empty_input_is_an_error() {
        let error = run_six_frame_from_text(" \n", None).unwrap_err();
        assert_eq!(error, "No FASTA records found in input.");
    }
}
