use std::collections::HashMap;
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};

use gtk::prelude::*;
use gtk::{gio, glib};
use regex::Regex;

use super::RunState;
use super::fasta_subseq::format_fasta_record;
use super::id_simplify::{parse_fasta_headers, read_file_text};
use super::sequence_manipulate::{python_abspath, split_universal_lines};
use super::table_cast::python_repr;

const DISPLAY_LIMIT: usize = 1_000_000;
const TRUNCATION_NOTE: &str = "\n# ... Result truncated at 1,000,000 characters. Set an Output File to save the full result. ...\n";

#[derive(Debug)]
pub struct RepresentativeOutcome {
    pub summary: String,
    pub result: String,
}

fn compile_pattern(pattern: &str) -> Result<Regex, String> {
    Regex::new(pattern).map_err(|error| {
        format!(
            "Invalid ID Grouping Pattern {}: {error}",
            python_repr(pattern)
        )
    })
}

pub fn representative_records(
    input_path: &Path,
    pattern: &str,
    output_path: Option<&Path>,
) -> Result<RepresentativeOutcome, String> {
    let regex = compile_pattern(pattern)?;
    // Read the whole input before opening the output so using the same path is
    // safe.
    let text = read_file_text(input_path)?;
    let records = parse_fasta_headers(split_universal_lines(&text));
    let total = records.len();

    let output = output_path.filter(|path| !path.as_os_str().is_empty());
    let mut output_file = match output {
        Some(path) => Some(File::create(path).map_err(|error| error.to_string())?),
        None => None,
    };
    if total == 0 {
        return Err("No FASTA records found in input.".to_string());
    }

    let mut best: HashMap<String, (String, String)> = HashMap::new();
    let mut order: Vec<String> = Vec::new();
    let mut unmatched = 0usize;
    for (header, sequence) in records {
        let Some(captures) = regex.captures(&header) else {
            unmatched += 1;
            continue;
        };
        let key = captures
            .get(1)
            .or_else(|| captures.get(0))
            .map(|capture| capture.as_str())
            .unwrap_or("");
        if key.is_empty() {
            unmatched += 1;
            continue;
        }
        let key = key.to_string();
        let replace = match best.get(&key) {
            Some((_, existing_sequence)) => {
                sequence.chars().count() > existing_sequence.chars().count()
            }
            None => true,
        };
        if replace {
            if !best.contains_key(&key) {
                order.push(key.clone());
            }
            best.insert(key, (header, sequence));
        }
    }

    if best.is_empty() {
        let mut summary = format!(
            "[Representative] Warning: no sequence ID matched pattern {}; the output is empty.",
            python_repr(pattern)
        );
        if let Some(path) = output {
            summary.push_str(&format!(
                "\n[Representative] Output written to: {}",
                path.display()
            ));
        }
        return Ok(RepresentativeOutcome {
            summary,
            result: String::new(),
        });
    }

    let mut preview = String::new();
    let mut shown = 0usize;
    let mut truncated = false;
    for key in &order {
        let (header, sequence) = best
            .get(key)
            .expect("representative key must exist in the best map");
        let line = format_fasta_record(header, sequence, 60);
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

    let mut summary = format!(
        "[Representative] Finished: {total} input sequence(s), {} representative(s) written.",
        order.len()
    );
    if unmatched > 0 {
        summary.push_str(&format!(
            "\n[Representative] Warning: {unmatched} sequence(s) did not match the pattern and were skipped."
        ));
    }
    if let Some(path) = output {
        summary.push_str(&format!(
            "\n[Representative] Output written to: {}",
            path.display()
        ));
    }
    if truncated {
        summary.push_str("\n[Representative] Warning: Result truncated at 1,000,000 characters.");
    }
    Ok(RepresentativeOutcome {
        summary,
        result: preview,
    })
}

fn directory_output_path(input_path: Option<&str>, directory: &str) -> String {
    let base = match input_path.and_then(|path| Path::new(path).file_stem()) {
        Some(stem) => format!("{}_representative", stem.to_string_lossy()),
        None => "representative".to_string(),
    };
    Path::new(directory)
        .join(format!("{base}.fasta"))
        .to_string_lossy()
        .into_owned()
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Fasta Get Representative page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_browse_btn = widget::<gtk::Button>(builder, "input_browse_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_browse_btn = widget::<gtk::Button>(builder, "output_browse_btn")?;
    let group_pattern_entry = widget::<gtk::Entry>(builder, "group_pattern_entry")?;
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
        "Save Representative Fasta File",
    );
    attach_input_drop(&input_entry);
    attach_output_drop(&output_entry, &input_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_entry_for_run = input_entry.clone();
    let output_entry_for_run = output_entry.clone();
    let pattern_entry_for_run = group_pattern_entry.clone();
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

        let pattern = pattern_entry_for_run.text().trim().to_string();
        if pattern.is_empty() {
            append_log(&log_for_run, "Error: ID Grouping Pattern is required.");
            return;
        }
        if let Err(error) = compile_pattern(&pattern) {
            append_log(&log_for_run, &format!("Error: {error}"));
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

        let destination = if output_path.is_empty() {
            " (Result only)".to_string()
        } else {
            format!(" -> {output_path}")
        };
        append_log(
            &log_for_run,
            &format!(
                "[Representative] Starting: {input_path} | pattern={}{destination}",
                python_repr(&pattern)
            ),
        );

        let input_for_worker = PathBuf::from(&input_path);
        let output_for_worker = if output_path.is_empty() {
            None
        } else {
            Some(PathBuf::from(&output_path))
        };
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        state.run(
            move || {
                representative_records(&input_for_worker, &pattern, output_for_worker.as_deref())
            },
            move |outcome| match outcome {
                Ok(outcome) => {
                    append_log(&log_for_done, &outcome.summary);
                    set_result(&result_for_done, &outcome.result);
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[Representative] Error: {error}"));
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
            "gntools-rs-representative-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    #[test]
    fn representative_selection_and_logs_match_python() {
        let root = temp_path("run");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("input.fa");
        std::fs::write(
            &input,
            ">AT1.1 desc\nAC\n>AT1.2\nACGT\n>AT2.1\nGG\n>AT1.3\nTTTTTT\n>NoMatch\nAAA\n>AT3.1\nCCCC\n",
        )
        .unwrap();
        let expected = ">AT1.3\nTTTTTT\n>AT2.1\nGG\n>AT3.1\nCCCC\n";
        let output = root.join("representative.fa");
        let outcome = representative_records(&input, r"(\w+?)\.", Some(&output)).unwrap();
        assert_eq!(std::fs::read_to_string(&output).unwrap(), expected);
        assert_eq!(outcome.result, expected);
        assert_eq!(
            outcome.summary,
            format!(
                "[Representative] Finished: 6 input sequence(s), 3 representative(s) written.\n[Representative] Warning: 1 sequence(s) did not match the pattern and were skipped.\n[Representative] Output written to: {}",
                output.display()
            )
        );

        let outcome = representative_records(&input, r"AT(\d+)\.", None).unwrap();
        assert_eq!(outcome.result, expected);
        assert_eq!(
            outcome.summary,
            "[Representative] Finished: 6 input sequence(s), 3 representative(s) written.\n[Representative] Warning: 1 sequence(s) did not match the pattern and were skipped."
        );

        // Group 1 does not participate; Python falls back to the whole match.
        let outcome = representative_records(&input, r"(foo)|(AT)", None).unwrap();
        assert_eq!(outcome.result, ">AT1.3\nTTTTTT\n");
        assert_eq!(
            outcome.summary,
            "[Representative] Finished: 6 input sequence(s), 1 representative(s) written.\n[Representative] Warning: 1 sequence(s) did not match the pattern and were skipped."
        );

        let tie_input = root.join("tie.fa");
        std::fs::write(&tie_input, ">G1.1\nAAA\n>G1.2\nCCC\n>G1.3\nGG\n").unwrap();
        let outcome = representative_records(&tie_input, r"(\w+?)\.", None).unwrap();
        assert_eq!(outcome.result, ">G1.1\nAAA\n");

        let empty_match = representative_records(&input, r"(\d*)", None).unwrap();
        assert_eq!(empty_match.result, "");
        assert_eq!(
            empty_match.summary,
            "[Representative] Warning: no sequence ID matched pattern '(\\\\d*)'; the output is empty."
        );

        let no_match_output = root.join("empty.fa");
        let outcome = representative_records(&input, r"zzz(\d+)", Some(&no_match_output)).unwrap();
        assert_eq!(outcome.result, "");
        assert_eq!(std::fs::read_to_string(&no_match_output).unwrap(), "");
        assert_eq!(
            outcome.summary,
            format!(
                "[Representative] Warning: no sequence ID matched pattern 'zzz(\\\\d+)'; the output is empty.\n[Representative] Output written to: {}",
                no_match_output.display()
            )
        );

        let no_records = root.join("empty-input.fa");
        std::fs::write(&no_records, "").unwrap();
        let error = representative_records(&no_records, r"(\w+)", None).unwrap_err();
        assert_eq!(error, "No FASTA records found in input.");

        let invalid = representative_records(&input, "(", None).unwrap_err();
        assert!(
            invalid.starts_with("Invalid ID Grouping Pattern '(': "),
            "{invalid:?}"
        );

        let same_path = root.join("same.fa");
        std::fs::write(&same_path, ">G1.1\nAAA\n>G1.2\nCCCCC\n").unwrap();
        let outcome = representative_records(&same_path, r"(\w+?)\.", Some(&same_path)).unwrap();
        assert_eq!(
            std::fs::read_to_string(&same_path).unwrap(),
            ">G1.2\nCCCCC\n"
        );
        assert_eq!(outcome.result, ">G1.2\nCCCCC\n");
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn representative_preview_truncation_matches_python() {
        let root = temp_path("preview");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("big.fa");
        let output = root.join("big-out.fa");
        std::fs::write(&input, format!(">Big\n{}\n", "A".repeat(1_000_005))).unwrap();
        let outcome = representative_records(&input, r"(\w+)", Some(&output)).unwrap();
        assert_eq!(
            outcome.result.chars().count(),
            DISPLAY_LIMIT + TRUNCATION_NOTE.chars().count()
        );
        assert!(outcome.result.ends_with(TRUNCATION_NOTE));
        assert!(
            outcome
                .summary
                .contains("[Representative] Warning: Result truncated at 1,000,000 characters.")
        );
        assert_eq!(
            std::fs::read_to_string(&output).unwrap().len(),
            ">Big\n".len() + 1_000_005 + (1_000_005_usize.div_ceil(60))
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn directory_output_paths_match_python() {
        let root = temp_path("directory");
        std::fs::create_dir_all(&root).unwrap();
        let directory = root.to_string_lossy();
        assert_eq!(
            directory_output_path(Some("/tmp/in/sample.fa"), &directory),
            root.join("sample_representative.fasta").to_string_lossy()
        );
        assert_eq!(
            directory_output_path(None, &directory),
            root.join("representative.fasta").to_string_lossy()
        );
        let _ = std::fs::remove_dir_all(root);
    }
}
