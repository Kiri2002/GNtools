use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::fasta_subseq::format_fasta_record;
use super::id_simplify::parse_fasta_headers;
use super::sequence_manipulate::{decode_utf8_ignore, python_abspath, split_universal_lines};
use super::table_cast::python_repr;

const DISPLAY_LIMIT: usize = 1_000_000;
const TRUNCATION_NOTE: &str = "\n# ... Result truncated at 1,000,000 characters. Set an Output File to save the full result. ...\n";

#[derive(Debug)]
pub struct PrefixOutcome {
    pub summary: String,
    pub result: String,
}

pub fn split_header(header: &str) -> (String, String) {
    let header = header.trim();
    if header.is_empty() {
        return ("Unnamed".to_string(), String::new());
    }
    for (index, character) in header.char_indices() {
        if character.is_whitespace() {
            return (header[..index].to_string(), header[index..].to_string());
        }
    }
    (header.to_string(), String::new())
}

fn read_file_text(path: &Path) -> Result<String, String> {
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    Ok(decode_utf8_ignore(&bytes))
}

pub fn prefix_records(
    input_path: &Path,
    prefix: &str,
    output_path: Option<&Path>,
) -> Result<PrefixOutcome, String> {
    let input_text = read_file_text(input_path)?;
    let records = parse_fasta_headers(split_universal_lines(&input_text));
    let output = output_path.filter(|path| !path.as_os_str().is_empty());
    let mut output_file = match output {
        Some(path) => Some(File::create(path).map_err(|error| error.to_string())?),
        None => None,
    };
    if records.is_empty() {
        return Err("No FASTA records found in input.".to_string());
    }

    let mut count = 0usize;
    let mut preview = String::new();
    let mut shown = 0usize;
    let mut truncated = false;
    for (header, sequence) in records {
        let (record_id, rest) = split_header(&header);
        let out_header = format!("{prefix}{record_id}{rest}");
        let line = format_fasta_record(&out_header, &sequence, 60);
        count += 1;
        if let Some(file) = output_file.as_mut() {
            file.write_all(line.as_bytes())
                .map_err(|error| error.to_string())?;
        }
        if shown < DISPLAY_LIMIT {
            let remaining = DISPLAY_LIMIT - shown;
            let mut characters = line.chars();
            let mut take = String::new();
            let mut taken = 0usize;
            for _ in 0..remaining {
                match characters.next() {
                    Some(character) => {
                        take.push(character);
                        taken += 1;
                    }
                    None => break,
                }
            }
            if characters.next().is_some() {
                truncated = true;
            }
            shown += taken;
            preview.push_str(&take);
        } else {
            truncated = true;
        }
    }
    if truncated {
        preview.push_str(TRUNCATION_NOTE);
    }
    let mut summary = format!("[Prefix] Finished: {count} sequence(s) prefixed with '{prefix}'.");
    if let Some(path) = output {
        summary.push_str(&format!("\n[Prefix] Output written to: {}", path.display()));
    }
    if truncated {
        summary.push_str("\n[Prefix] Warning: Result truncated at 1,000,000 characters.");
    }
    Ok(PrefixOutcome {
        summary,
        result: preview,
    })
}

fn directory_output_path(input_path: Option<&str>, directory: &str) -> String {
    let base = match input_path.and_then(|path| Path::new(path).file_stem()) {
        Some(stem) => format!("{}_prefixed", stem.to_string_lossy()),
        None => "prefixed".to_string(),
    };
    Path::new(directory)
        .join(format!("{base}.fasta"))
        .to_string_lossy()
        .into_owned()
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("ID Prefix page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_browse_btn = widget::<gtk::Button>(builder, "input_browse_btn")?;
    let prefix_entry = widget::<gtk::Entry>(builder, "prefix_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_browse_btn = widget::<gtk::Button>(builder, "output_browse_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_file_chooser(
        &input_browse_btn,
        &input_entry,
        window,
        ChooserMode::OpenFile,
        "Select Input Fasta File",
    );
    bind_file_chooser(
        &output_browse_btn,
        &output_entry,
        window,
        ChooserMode::SaveFile,
        "Save Output Fasta File",
    );
    attach_input_drop(&input_entry);
    attach_output_drop(&output_entry, &input_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_entry_for_run = input_entry.clone();
    let prefix_entry_for_run = prefix_entry.clone();
    let output_entry_for_run = output_entry.clone();
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    run_button.connect_clicked(move |_| {
        let input_path = input_entry_for_run.text().trim().to_string();
        if input_path.is_empty() || !Path::new(&input_path).is_file() {
            append_log(
                &log_for_run,
                &format!(
                    "Error: Input FASTA file not found: {}",
                    if input_path.is_empty() {
                        "(not set)"
                    } else {
                        &input_path
                    }
                ),
            );
            return;
        }
        let prefix = prefix_entry_for_run.text().trim().to_string();
        if prefix.is_empty() {
            append_log(&log_for_run, "Error: Prefix is required.");
            return;
        }
        if prefix.chars().any(char::is_whitespace) {
            append_log(&log_for_run, "Error: Prefix must not contain whitespace.");
            return;
        }

        let mut output_path = output_entry_for_run.text().trim().to_string();
        if !output_path.is_empty() && Path::new(&output_path).is_dir() {
            output_path = directory_output_path(Some(&input_path), &output_path);
            output_entry_for_run.set_text(&output_path);
        }
        if !output_path.is_empty() {
            let absolute = python_abspath(Path::new(&output_path));
            let out_dir = absolute
                .parent()
                .map(Path::to_path_buf)
                .unwrap_or_else(|| absolute.clone());
            if !out_dir.is_dir() {
                append_log(
                    &log_for_run,
                    &format!(
                        "Error: Output directory does not exist: {}",
                        out_dir.display()
                    ),
                );
                return;
            }
        }

        append_log(
            &log_for_run,
            &format!(
                "[Prefix] Starting: {input_path}{}",
                if output_path.is_empty() {
                    " (Result only)".to_string()
                } else {
                    format!(" -> {output_path}")
                }
            ),
        );
        append_log(
            &log_for_run,
            &format!("[Prefix] Prefix: {}", python_repr(&prefix)),
        );

        let input_for_worker = input_path;
        let output_for_worker = if output_path.is_empty() {
            None
        } else {
            Some(PathBuf::from(&output_path))
        };
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        state.run(
            move || {
                prefix_records(
                    Path::new(&input_for_worker),
                    &prefix,
                    output_for_worker.as_deref(),
                )
            },
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &result.summary);
                    set_result(&result_for_done, &result.result);
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[Prefix] Error: {error}"));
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

fn attach_input_drop(entry: &gtk::Entry) {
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

fn attach_output_drop(entry: &gtk::Entry, input_entry: &gtk::Entry) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_entry = entry.clone();
    let input_entry = input_entry.clone();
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
            let input_fa = input_entry.text().trim().to_string();
            let output = directory_output_path(
                if input_fa.is_empty() {
                    None
                } else {
                    Some(&input_fa)
                },
                &path.to_string_lossy(),
            );
            drop_entry.set_text(&output);
        } else {
            drop_entry.set_text(&path.to_string_lossy());
        }
        true
    });
    entry.add_controller(target);
}

fn bind_file_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    mode: ChooserMode,
    title: &'static str,
) {
    let entry = entry.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title(title);
        dialog.set_modal(true);
        let entry = entry.clone();
        let apply = move |file: gio::File| {
            if let Some(path) = file.path() {
                entry.set_text(&path.to_string_lossy());
            }
        };
        match mode {
            ChooserMode::OpenFile => {
                dialog.open(Some(&window), None::<&gio::Cancellable>, move |result| {
                    if let Ok(file) = result {
                        apply(file);
                    }
                });
            }
            ChooserMode::SaveFile => {
                dialog.save(Some(&window), None::<&gio::Cancellable>, move |result| {
                    if let Ok(file) = result {
                        apply(file);
                    }
                });
            }
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-prefix-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    #[test]
    fn header_splitting_matches_python() {
        let cases = [
            ("Gene1 desc", ("Gene1", " desc")),
            ("Gene1", ("Gene1", "")),
            ("", ("Unnamed", "")),
            ("   ", ("Unnamed", "")),
            ("Gene1\tdesc", ("Gene1", "\tdesc")),
            ("  spaced  desc  ", ("spaced", "  desc")),
            ("Gene1  two spaces", ("Gene1", "  two spaces")),
        ];
        for (header, expected) in cases {
            let (record_id, rest) = split_header(header);
            assert_eq!(record_id, expected.0, "{header:?}");
            assert_eq!(rest, expected.1, "{header:?}");
        }
    }

    #[test]
    fn prefixing_output_matches_python() {
        let root = temp_path("run");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("input.fa");
        let output = root.join("out.fa");
        std::fs::write(&input, ">Gene1 desc\nAC GT\n>Gene2\nTTTT\n").unwrap();
        let outcome = prefix_records(&input, "PRE_", Some(&output)).unwrap();
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            ">PRE_Gene1 desc\nACGT\n>PRE_Gene2\nTTTT\n"
        );
        assert_eq!(outcome.result, ">PRE_Gene1 desc\nACGT\n>PRE_Gene2\nTTTT\n");
        assert_eq!(
            outcome.summary,
            format!(
                "[Prefix] Finished: 2 sequence(s) prefixed with 'PRE_'.\n[Prefix] Output written to: {}",
                output.display()
            )
        );

        let empty_header = root.join("empty-header.fa");
        let empty_header_out = root.join("empty-header-out.fa");
        std::fs::write(&empty_header, ">\nAC\n").unwrap();
        let outcome = prefix_records(&empty_header, "PRE_", Some(&empty_header_out)).unwrap();
        assert_eq!(
            std::fs::read_to_string(&empty_header_out).unwrap(),
            ">PRE_Unnamed\nAC\n"
        );
        assert_eq!(outcome.result, ">PRE_Unnamed\nAC\n");

        let raw = root.join("raw.fa");
        let raw_out = root.join("raw-out.fa");
        std::fs::write(&raw, "AC GT\n").unwrap();
        let outcome = prefix_records(&raw, "PRE_", Some(&raw_out)).unwrap();
        assert_eq!(
            std::fs::read_to_string(&raw_out).unwrap(),
            ">PRE_Query\nACGT\n"
        );
        assert_eq!(outcome.result, ">PRE_Query\nACGT\n");

        let empty = root.join("empty.fa");
        let empty_out = root.join("empty-out.fa");
        std::fs::write(&empty, "").unwrap();
        let error = prefix_records(&empty, "PRE_", Some(&empty_out)).unwrap_err();
        assert_eq!(error, "No FASTA records found in input.");
        assert_eq!(std::fs::read_to_string(&empty_out).unwrap(), "");

        let big = root.join("big.fa");
        let big_out = root.join("big-out.fa");
        std::fs::write(&big, format!(">big\n{}\n", "A".repeat(1_000_005))).unwrap();
        let outcome = prefix_records(&big, "PRE_", Some(&big_out)).unwrap();
        assert!(
            outcome
                .summary
                .contains("Result truncated at 1,000,000 characters.")
        );
        assert!(outcome.result.ends_with(TRUNCATION_NOTE));
        assert_eq!(
            std::fs::read_to_string(&big_out).unwrap().len(),
            ">PRE_big\n".len() + 1_000_005 + (1_000_005_usize.div_ceil(60))
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn directory_output_paths_match_python() {
        let root = temp_path("dirname");
        std::fs::create_dir_all(&root).unwrap();
        let directory = root.to_string_lossy();
        assert_eq!(
            directory_output_path(Some("/tmp/in/sample.fa"), &directory),
            root.join("sample_prefixed.fasta").to_string_lossy()
        );
        assert_eq!(
            directory_output_path(None, &directory),
            root.join("prefixed.fasta").to_string_lossy()
        );
        let _ = std::fs::remove_dir_all(root);
    }
}
