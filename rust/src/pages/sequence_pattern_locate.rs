use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};

use gtk::prelude::*;
use gtk::{gio, glib};
use regex::{Regex, RegexBuilder};

use super::RunState;
use super::id_prefix::split_header;
use super::id_simplify::{parse_fasta_headers, read_file_text};
use super::sequence_manipulate::{python_abspath, split_universal_lines};
use super::table_cast::python_repr;

const DISPLAY_LIMIT: usize = 1_000_000;
const TRUNCATION_NOTE: &str = "\n# ... Result truncated at 1,000,000 characters. Set an Output File to save the full result. ...\n";

#[derive(Debug)]
pub struct PatternLocateOutcome {
    pub summary: String,
    pub result: String,
}

fn compile_pattern(pattern: &str, ignore_case: bool) -> Result<Regex, String> {
    RegexBuilder::new(pattern)
        .case_insensitive(ignore_case)
        .build()
        .map_err(|error| {
            format!(
                "Invalid regular expression {}: {error}",
                python_repr(pattern)
            )
        })
}

fn parse_max_pattern_kb(raw: &str) -> Result<f64, String> {
    let raw = raw.trim();
    let cleaned: String = raw.chars().filter(|character| *character != '_').collect();
    match cleaned.parse::<f64>() {
        Ok(value) if value.is_finite() && value > 0.0 => Ok(value),
        _ => Err(format!(
            "Max Sequence Pattern(kb) must be a positive number, got {}.",
            python_repr(raw)
        )),
    }
}

pub(crate) fn python_float_str(value: f64) -> String {
    let text = format!("{value:?}");
    if let Some((mantissa, exponent_text)) = text.split_once('e') {
        if let Ok(exponent) = exponent_text.parse::<i32>() {
            return format!("{mantissa}e{exponent:+03}");
        }
    }
    text
}

pub fn locate_pattern(
    input_path: &Path,
    pattern: &str,
    overlap: bool,
    ignore_case: bool,
    max_kb: f64,
    output_path: Option<&Path>,
) -> Result<PatternLocateOutcome, String> {
    let regex = compile_pattern(pattern, ignore_case)?;
    if !max_kb.is_finite() || max_kb <= 0.0 {
        return Err("Max Sequence Pattern(kb) must be a positive number.".to_string());
    }
    let max_length = ((max_kb * 1024.0).round_ties_even() as usize).max(1);

    // Read the complete input before opening the output so the same path can
    // be used for input and output.
    let text = read_file_text(input_path)?;
    let records = parse_fasta_headers(split_universal_lines(&text));
    let output = output_path.filter(|path| !path.as_os_str().is_empty());
    let mut output_file = match output {
        Some(path) => Some(File::create(path).map_err(|error| error.to_string())?),
        None => None,
    };
    if records.is_empty() {
        return Err("No FASTA records found in input.".to_string());
    }

    let mut preview = String::new();
    let mut shown = 0usize;
    let mut truncated = false;
    let mut total_matches = 0usize;
    let mut skipped_long = 0usize;
    let mut seq_count = 0usize;

    for (header, sequence) in records {
        seq_count += 1;
        let (seq_id, _) = split_header(&header);
        let mut offsets: Vec<usize> = sequence.char_indices().map(|(index, _)| index).collect();
        offsets.push(sequence.len());
        let length = offsets.len() - 1;
        let mut pos = 0usize;
        while pos <= length {
            let byte_pos = offsets[pos];
            let Some(matched) = regex.find_at(&sequence, byte_pos) else {
                break;
            };
            let start = offsets
                .binary_search(&matched.start())
                .expect("match start must be a character boundary");
            let end = offsets
                .binary_search(&matched.end())
                .expect("match end must be a character boundary");
            if start == end {
                pos = start + 1;
                continue;
            }
            let match_length = end - start;
            if match_length > max_length {
                skipped_long += 1;
            } else {
                total_matches += 1;
                let line = format!("{seq_id}\t{}\t{end}\t{}\n", start + 1, matched.as_str());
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
            if overlap {
                pos = start + 1;
            } else {
                pos = end;
            }
        }
    }
    if seq_count == 0 {
        return Err("No FASTA records found in input.".to_string());
    }
    if truncated {
        preview.push_str(TRUNCATION_NOTE);
    }

    let mut summary =
        format!("[PatternLocate] Finished: {total_matches} match(es) in {seq_count} sequence(s).");
    if skipped_long > 0 {
        summary.push_str(&format!(
            "\n[PatternLocate] Warning: {skipped_long} match(es) exceeded the Max Sequence Pattern limit and were skipped."
        ));
    }
    if let Some(path) = output {
        summary.push_str(&format!(
            "\n[PatternLocate] Output written to: {}",
            path.display()
        ));
    }
    if truncated {
        summary.push_str("\n[PatternLocate] Warning: Result truncated at 1,000,000 characters.");
    }
    Ok(PatternLocateOutcome {
        summary,
        result: preview,
    })
}

fn directory_output_path(input_path: Option<&str>, directory: &str) -> String {
    let base = match input_path.and_then(|path| Path::new(path).file_stem()) {
        Some(stem) => format!("{}_pattern_locate", stem.to_string_lossy()),
        None => "pattern_locate".to_string(),
    };
    Path::new(directory)
        .join(format!("{base}.tsv"))
        .to_string_lossy()
        .into_owned()
}

fn py_bool(value: bool) -> &'static str {
    if value { "True" } else { "False" }
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Sequence Pattern Locate page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_browse_btn = widget::<gtk::Button>(builder, "input_browse_btn")?;
    let pattern_entry = widget::<gtk::Entry>(builder, "pattern_entry")?;
    let overlap_check = widget::<gtk::CheckButton>(builder, "overlap_check")?;
    let ignore_case_check = widget::<gtk::CheckButton>(builder, "ignore_case_check")?;
    let max_pattern_entry = widget::<gtk::Entry>(builder, "max_pattern_entry")?;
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
        "Save Pattern Locate Result",
    );
    attach_input_drop(&input_entry);
    attach_output_drop(&output_entry, &input_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_entry_for_run = input_entry.clone();
    let pattern_entry_for_run = pattern_entry.clone();
    let overlap_check_for_run = overlap_check.clone();
    let ignore_case_check_for_run = ignore_case_check.clone();
    let max_pattern_entry_for_run = max_pattern_entry.clone();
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

        let pattern = pattern_entry_for_run.text().trim().to_string();
        if pattern.is_empty() {
            append_log(&log_for_run, "Error: Regular Expression Pattern is required.");
            return;
        }
        let ignore_case = ignore_case_check_for_run.is_active();
        if let Err(error) = compile_pattern(&pattern, ignore_case) {
            append_log(&log_for_run, &format!("Error: {error}"));
            return;
        }

        let raw_max = max_pattern_entry_for_run.text().trim().to_string();
        let max_kb = match parse_max_pattern_kb(&raw_max) {
            Ok(value) => value,
            Err(error) => {
                append_log(&log_for_run, &format!("Error: {error}"));
                return;
            }
        };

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

        let overlap = overlap_check_for_run.is_active();
        let destination = if output_path.is_empty() {
            " (Result only)".to_string()
        } else {
            format!(" -> {output_path}")
        };
        append_log(
            &log_for_run,
            &format!(
                "[PatternLocate] Starting: {input_path} | pattern={}, overlap={}, ignore_case={}, max_pattern={} kb{destination}",
                python_repr(&pattern),
                py_bool(overlap),
                py_bool(ignore_case),
                python_float_str(max_kb)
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
                locate_pattern(
                    &input_for_worker,
                    &pattern,
                    overlap,
                    ignore_case,
                    max_kb,
                    output_for_worker.as_deref(),
                )
            },
            move |outcome| match outcome {
                Ok(outcome) => {
                    append_log(&log_for_done, &outcome.summary);
                    set_result(&result_for_done, &outcome.result);
                }
                Err(error) => {
                    append_log(
                        &log_for_done,
                        &format!("[PatternLocate] Error: {error}"),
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
            "gntools-rs-pattern-locate-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    #[test]
    fn pattern_locate_outputs_and_logs_match_python() {
        let root = temp_path("run");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("input.fa");
        std::fs::write(&input, ">Seq1 desc\nATATAT\n>Seq2\nGGATCCGG\n>Seq3\nATAT\n").unwrap();
        let expected = "Seq1\t1\t2\tAT\nSeq1\t3\t4\tAT\nSeq1\t5\t6\tAT\nSeq2\t3\t4\tAT\nSeq3\t1\t2\tAT\nSeq3\t3\t4\tAT\n";
        let output = root.join("matches.tsv");
        let outcome = locate_pattern(&input, "AT", true, true, 2.0, Some(&output)).unwrap();
        assert_eq!(std::fs::read_to_string(&output).unwrap(), expected);
        assert_eq!(outcome.result, expected);
        assert_eq!(
            outcome.summary,
            format!(
                "[PatternLocate] Finished: 6 match(es) in 3 sequence(s).\n[PatternLocate] Output written to: {}",
                output.display()
            )
        );

        let outcome = locate_pattern(&input, "AT", false, true, 2.0, None).unwrap();
        assert_eq!(outcome.result, expected);
        assert_eq!(
            outcome.summary,
            "[PatternLocate] Finished: 6 match(es) in 3 sequence(s)."
        );

        let outcome = locate_pattern(&input, "at", true, false, 2.0, None).unwrap();
        assert_eq!(outcome.result, "");
        assert_eq!(
            outcome.summary,
            "[PatternLocate] Finished: 0 match(es) in 3 sequence(s)."
        );

        let outcome = locate_pattern(&input, "^AT", true, true, 2.0, None).unwrap();
        assert_eq!(outcome.result, "Seq1\t1\t2\tAT\nSeq3\t1\t2\tAT\n");

        let outcome = locate_pattern(&input, "A*", true, true, 2.0, None).unwrap();
        assert_eq!(
            outcome.result,
            "Seq1\t1\t1\tA\nSeq1\t3\t3\tA\nSeq1\t5\t5\tA\nSeq2\t3\t3\tA\nSeq3\t1\t1\tA\nSeq3\t3\t3\tA\n"
        );

        let overlap_input = root.join("overlap.fa");
        std::fs::write(&overlap_input, ">S\nAAAA\n").unwrap();
        let outcome = locate_pattern(&overlap_input, "AA", true, true, 2.0, None).unwrap();
        assert_eq!(outcome.result, "S\t1\t2\tAA\nS\t2\t3\tAA\nS\t3\t4\tAA\n");
        let outcome = locate_pattern(&overlap_input, "AA", false, true, 2.0, None).unwrap();
        assert_eq!(outcome.result, "S\t1\t2\tAA\nS\t3\t4\tAA\n");

        let outcome = locate_pattern(&overlap_input, "AA", true, true, 0.001, None).unwrap();
        assert_eq!(outcome.result, "");
        assert_eq!(
            outcome.summary,
            "[PatternLocate] Finished: 0 match(es) in 1 sequence(s).\n[PatternLocate] Warning: 3 match(es) exceeded the Max Sequence Pattern limit and were skipped."
        );

        let unicode_input = root.join("unicode.fa");
        std::fs::write(&unicode_input, ">U\nÄAÄA\n").unwrap();
        let outcome = locate_pattern(&unicode_input, "A", true, true, 2.0, None).unwrap();
        assert_eq!(outcome.result, "U\t2\t2\tA\nU\t4\t4\tA\n");

        let edge = root.join("edge.fa");
        std::fs::write(&edge, ">S1\n\n>S2\nAA\n").unwrap();
        let outcome = locate_pattern(&edge, "A", true, true, 2.0, None).unwrap();
        assert_eq!(outcome.result, "S2\t1\t1\tA\nS2\t2\t2\tA\n");
        assert_eq!(
            outcome.summary,
            "[PatternLocate] Finished: 2 match(es) in 2 sequence(s)."
        );

        let no_records = root.join("empty.fa");
        std::fs::write(&no_records, "").unwrap();
        let error = locate_pattern(&no_records, "A", true, true, 2.0, None).unwrap_err();
        assert_eq!(error, "No FASTA records found in input.");

        let invalid = locate_pattern(&input, "(", true, true, 2.0, None).unwrap_err();
        assert!(
            invalid.starts_with("Invalid regular expression '(': "),
            "{invalid:?}"
        );
        assert!(compile_pattern("(?=A)", false).is_err());

        let same_path = root.join("same.fa");
        std::fs::write(&same_path, ">S\nAT\n").unwrap();
        let outcome = locate_pattern(&same_path, "AT", true, true, 2.0, Some(&same_path)).unwrap();
        assert_eq!(
            std::fs::read_to_string(&same_path).unwrap(),
            "S\t1\t2\tAT\n"
        );
        assert_eq!(outcome.result, "S\t1\t2\tAT\n");
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn pattern_locate_preview_truncation_matches_python() {
        let root = temp_path("preview");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("big.fa");
        std::fs::write(&input, format!(">S\n{}\n", "A".repeat(150_000))).unwrap();
        let outcome = locate_pattern(&input, "A", true, true, 2.0, None).unwrap();
        assert_eq!(
            outcome.result.chars().count(),
            DISPLAY_LIMIT + TRUNCATION_NOTE.chars().count()
        );
        assert!(outcome.result.ends_with(TRUNCATION_NOTE));
        assert!(
            outcome
                .summary
                .contains("[PatternLocate] Warning: Result truncated at 1,000,000 characters.")
        );
        assert!(
            outcome
                .summary
                .starts_with("[PatternLocate] Finished: 150000 match(es) in 1 sequence(s).")
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn pattern_locate_helpers_match_python() {
        assert_eq!(parse_max_pattern_kb("2").unwrap(), 2.0);
        assert_eq!(parse_max_pattern_kb(" 0.5 ").unwrap(), 0.5);
        assert_eq!(parse_max_pattern_kb("1_000").unwrap(), 1000.0);
        assert_eq!(
            parse_max_pattern_kb("0").unwrap_err(),
            "Max Sequence Pattern(kb) must be a positive number, got '0'."
        );
        assert_eq!(
            parse_max_pattern_kb("x").unwrap_err(),
            "Max Sequence Pattern(kb) must be a positive number, got 'x'."
        );
        assert!(parse_max_pattern_kb("nan").is_err());
        assert_eq!(python_float_str(2.0), "2.0");
        assert_eq!(python_float_str(0.5), "0.5");
        assert_eq!(python_float_str(2.5), "2.5");
        assert_eq!(python_float_str(1000.0), "1000.0");
        assert_eq!(python_float_str(0.0001), "0.0001");
        assert_eq!(python_float_str(1e-5), "1e-05");
        assert_eq!(python_float_str(1e16), "1e+16");
        assert_eq!(python_float_str(1.234e20), "1.234e+20");
        assert_eq!(python_float_str(1e100), "1e+100");

        let root = temp_path("directory");
        std::fs::create_dir_all(&root).unwrap();
        let directory = root.to_string_lossy();
        assert_eq!(
            directory_output_path(Some("/tmp/in/sample.fa"), &directory),
            root.join("sample_pattern_locate.tsv").to_string_lossy()
        );
        assert_eq!(
            directory_output_path(None, &directory),
            root.join("pattern_locate.tsv").to_string_lossy()
        );
        let _ = std::fs::remove_dir_all(root);
    }
}
