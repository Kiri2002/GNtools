use std::collections::BTreeMap;
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::id_prefix::split_header;
use super::id_simplify::{parse_fasta_headers, read_file_text};
use super::sequence_manipulate::{python_abspath, split_universal_lines};
use super::sequence_pattern_locate::python_float_str;
use super::table_cast::{py_splitlines, python_repr};

const DISPLAY_LIMIT: usize = 1_000_000;
const TRUNCATION_NOTE: &str = "\n# ... Result truncated at 1,000,000 characters. Set an Output File to save the full result. ...\n";

#[derive(Debug)]
pub struct SsrOutcome {
    pub summary: String,
    pub result: String,
}

#[derive(Debug, Clone, PartialEq)]
struct SsrHit {
    start: usize,
    end: usize,
    unit: usize,
    motif: String,
    repeat_count: usize,
}

fn parse_digits(text: &str) -> Option<i128> {
    if text.is_empty() || !text.chars().all(|character| character.is_ascii_digit()) {
        return None;
    }
    text.parse::<i128>().ok()
}

fn parse_ssr_pattern(text: &str) -> (BTreeMap<usize, usize>, Vec<String>) {
    let raw = text.trim();
    if raw.is_empty() {
        return (BTreeMap::new(), vec!["SSR Pattern is empty.".to_string()]);
    }
    let mut specs = BTreeMap::new();
    let mut errors = Vec::new();
    for token in raw.split(|character| character == ';' || character == ':') {
        let token = token.trim();
        if token.is_empty() {
            continue;
        }
        let parsed = token
            .split_once('-')
            .and_then(|(left, right)| parse_digits(left.trim()).zip(parse_digits(right.trim())));
        let Some((unit, min_repeats)) = parsed else {
            errors.push(format!(
                "Malformed SSR pattern token {}; expected unit_length-min_repeats.",
                python_repr(token)
            ));
            continue;
        };
        if unit <= 0 || min_repeats <= 0 {
            errors.push(format!(
                "SSR pattern token {} must use positive integers.",
                python_repr(token)
            ));
            continue;
        }
        let (Ok(unit), Ok(min_repeats)) = (usize::try_from(unit), usize::try_from(min_repeats))
        else {
            errors.push(format!(
                "Malformed SSR pattern token {}; expected unit_length-min_repeats.",
                python_repr(token)
            ));
            continue;
        };
        if specs.contains_key(&unit) {
            errors.push(format!("Duplicate SSR pattern unit length: {unit}."));
            continue;
        }
        specs.insert(unit, min_repeats);
    }
    if specs.is_empty() && errors.is_empty() {
        errors.push("No SSR pattern pairs found.".to_string());
    }
    (specs, errors)
}

fn find_ssr_hits(
    sequence: &str,
    specs: &BTreeMap<usize, usize>,
    max_length: usize,
) -> (Vec<SsrHit>, usize) {
    let upper: Vec<char> = sequence.to_uppercase().chars().collect();
    let length = upper.len();
    let mut hits = Vec::new();
    let mut skipped_long = 0usize;

    for (&unit, &min_repeats) in specs {
        let mut pos = 0usize;
        while unit <= length - pos {
            let block = &upper[pos..pos + unit];
            if !block
                .iter()
                .all(|character| matches!(*character, 'A' | 'C' | 'G' | 'T'))
            {
                pos += 1;
                continue;
            }
            let mut count = 1usize;
            loop {
                let next_start = pos + count * unit;
                let Some(next_end) = next_start.checked_add(unit) else {
                    break;
                };
                if next_end > length {
                    break;
                }
                if &upper[next_start..next_end] == block {
                    count += 1;
                } else {
                    break;
                }
            }
            if count >= min_repeats {
                let end = pos + count * unit;
                let matched_length = end - pos;
                if matched_length > max_length {
                    skipped_long += 1;
                } else {
                    hits.push(SsrHit {
                        start: pos,
                        end,
                        unit,
                        motif: block.iter().collect(),
                        repeat_count: count,
                    });
                }
                pos = end;
            } else {
                pos += 1;
            }
        }
    }

    hits.sort_by(|left, right| {
        left.start
            .cmp(&right.start)
            .then(left.unit.cmp(&right.unit))
            .then((right.end - right.start).cmp(&(left.end - left.start)))
    });
    let mut kept: Vec<SsrHit> = Vec::new();
    for hit in hits {
        if kept
            .last()
            .is_some_and(|last: &SsrHit| hit.start < last.end)
        {
            continue;
        }
        kept.push(hit);
    }
    kept.sort_by(|left, right| {
        left.start
            .cmp(&right.start)
            .then(left.unit.cmp(&right.unit))
    });
    (kept, skipped_long)
}

pub fn mine_ssr(
    input_path: Option<&Path>,
    pasted_text: &str,
    specs: &BTreeMap<usize, usize>,
    max_kb: f64,
    output_path: Option<&Path>,
) -> Result<SsrOutcome, String> {
    if !max_kb.is_finite() || max_kb <= 0.0 {
        return Err("Max SSR Length(kb) must be a positive number.".to_string());
    }
    let max_length = ((max_kb * 1024.0).round_ties_even() as usize).max(1);

    // Read the full input before opening the output so the same path works.
    let from_file = input_path.is_some();
    let input_text = match input_path {
        Some(path) => read_file_text(path)?,
        None => pasted_text.to_string(),
    };
    let records = if from_file {
        parse_fasta_headers(split_universal_lines(&input_text))
    } else {
        parse_fasta_headers(py_splitlines(&input_text))
    };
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
    let mut total_hits = 0usize;
    let mut skipped_long = 0usize;
    let mut seq_count = 0usize;

    for (header, sequence) in records {
        seq_count += 1;
        let (seq_id, _) = split_header(&header);
        let (hits, skipped) = find_ssr_hits(&sequence, specs, max_length);
        skipped_long += skipped;
        for hit in hits {
            let line = format!(
                "{seq_id}\t{}\t{}\t{}\t{}\t{}\n",
                hit.start + 1,
                hit.end,
                hit.motif,
                hit.unit,
                hit.repeat_count
            );
            total_hits += 1;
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
    }
    if seq_count == 0 {
        return Err("No FASTA records found in input.".to_string());
    }
    if truncated {
        preview.push_str(TRUNCATION_NOTE);
    }

    let mut summary = format!("[SSR] Finished: {total_hits} SSR(s) in {seq_count} sequence(s).");
    if skipped_long > 0 {
        summary.push_str(&format!(
            "\n[SSR] Warning: {skipped_long} SSR(s) exceeded the Max SSR Length and were skipped."
        ));
    }
    if let Some(path) = output {
        summary.push_str(&format!("\n[SSR] Output written to: {}", path.display()));
    }
    if truncated {
        summary.push_str("\n[SSR] Warning: Result truncated at 1,000,000 characters.");
    }
    Ok(SsrOutcome {
        summary,
        result: preview,
    })
}

fn parse_max_ssr_kb(raw: &str) -> Result<f64, String> {
    let raw = raw.trim();
    let cleaned: String = raw.chars().filter(|character| *character != '_').collect();
    match cleaned.parse::<f64>() {
        Ok(value) if value.is_finite() && value > 0.0 => Ok(value),
        _ => Err(format!(
            "Max SSR Length(kb) must be a positive number, got {}.",
            python_repr(raw)
        )),
    }
}

fn directory_output_path(input_path: Option<&str>, directory: &str) -> String {
    let base = match input_path.and_then(|path| Path::new(path).file_stem()) {
        Some(stem) => format!("{}_SSR", stem.to_string_lossy()),
        None => "SSR".to_string(),
    };
    Path::new(directory)
        .join(format!("{base}.txt"))
        .to_string_lossy()
        .into_owned()
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("SSRminer page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_notebook = widget::<gtk::Notebook>(builder, "input_notebook")?;
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_browse_btn = widget::<gtk::Button>(builder, "input_browse_btn")?;
    let input_textview = widget::<gtk::TextView>(builder, "input_textview")?;
    let ssr_pattern_entry = widget::<gtk::Entry>(builder, "ssr_pattern_entry")?;
    let max_ssr_entry = widget::<gtk::Entry>(builder, "max_ssr_entry")?;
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
        "Save SSR Result",
    );
    attach_input_drop(&input_entry);
    attach_output_drop(&output_entry, &input_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_notebook_for_run = input_notebook.clone();
    let input_entry_for_run = input_entry.clone();
    let input_textview_for_run = input_textview.clone();
    let pattern_entry_for_run = ssr_pattern_entry.clone();
    let max_entry_for_run = max_ssr_entry.clone();
    let output_entry_for_run = output_entry.clone();
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    run_button.connect_clicked(move |_| {
        let mut input_path: Option<String> = None;
        let mut input_text = String::new();
        if input_notebook_for_run.current_page() == Some(0) {
            let path = input_entry_for_run.text().trim().to_string();
            if path.is_empty() || !Path::new(&path).is_file() {
                append_log(
                    &log_for_run,
                    &format!(
                        "Error: Input FASTA file not found: {}",
                        if path.is_empty() { "(not set)" } else { &path }
                    ),
                );
                return;
            }
            input_path = Some(path);
        } else {
            input_text = read_text(&input_textview_for_run);
            if input_text.trim().is_empty() {
                append_log(&log_for_run, "Error: Paste Input is empty.");
                return;
            }
        }

        let pattern_for_run = pattern_entry_for_run.text().trim().to_string();
        let (specs, errors) = parse_ssr_pattern(&pattern_for_run);
        if !errors.is_empty() {
            for error in errors {
                append_log(&log_for_run, &format!("[SSR] Error: {error}"));
            }
            return;
        }

        let raw_max = max_entry_for_run.text().trim().to_string();
        let max_kb = match parse_max_ssr_kb(&raw_max) {
            Ok(value) => value,
            Err(error) => {
                append_log(&log_for_run, &format!("Error: {error}"));
                return;
            }
        };

        let mut output_path = output_entry_for_run.text().trim().to_string();
        if !output_path.is_empty() && Path::new(&output_path).is_dir() {
            output_path = directory_output_path(input_path.as_deref(), &output_path);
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

        let source_label = input_path.as_deref().unwrap_or("Paste Input");
        let destination = if output_path.is_empty() {
            " (Result only)".to_string()
        } else {
            format!(" -> {output_path}")
        };
        append_log(
            &log_for_run,
            &format!(
                "[SSR] Starting: {source_label} | pattern={}, max_length={} kb{destination}",
                python_repr(&pattern_for_run),
                python_float_str(max_kb)
            ),
        );

        let input_for_worker = input_path.map(PathBuf::from);
        let output_for_worker = if output_path.is_empty() {
            None
        } else {
            Some(PathBuf::from(&output_path))
        };
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        state.run(
            move || {
                mine_ssr(
                    input_for_worker.as_deref(),
                    &input_text,
                    &specs,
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
                    append_log(&log_for_done, &format!("[SSR] Error: {error}"));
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

fn read_text(view: &gtk::TextView) -> String {
    let buffer = view.buffer();
    buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string()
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
            "gntools-rs-ssr-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn specs(pairs: &[(usize, usize)]) -> BTreeMap<usize, usize> {
        pairs.iter().copied().collect()
    }

    fn hit(start: usize, end: usize, unit: usize, motif: &str, repeat_count: usize) -> SsrHit {
        SsrHit {
            start,
            end,
            unit,
            motif: motif.to_string(),
            repeat_count,
        }
    }

    #[test]
    fn ssr_pattern_parsing_matches_python() {
        let (parsed, errors) = parse_ssr_pattern("1-10;2-6;3-5;4-5;5-5;6-5");
        assert_eq!(
            parsed,
            specs(&[(1, 10), (2, 6), (3, 5), (4, 5), (5, 5), (6, 5)])
        );
        assert!(errors.is_empty());
        assert_eq!(
            parse_ssr_pattern("1 - 10:2-6"),
            (specs(&[(1, 10), (2, 6)]), Vec::new())
        );

        let (parsed, errors) = parse_ssr_pattern("1-0;x;2-3;2-4;0-2;3-2;");
        assert_eq!(parsed, specs(&[(2, 3), (3, 2)]));
        assert_eq!(
            errors,
            vec![
                "SSR pattern token '1-0' must use positive integers.".to_string(),
                "Malformed SSR pattern token 'x'; expected unit_length-min_repeats.".to_string(),
                "Duplicate SSR pattern unit length: 2.".to_string(),
                "SSR pattern token '0-2' must use positive integers.".to_string(),
            ]
        );

        assert_eq!(
            parse_ssr_pattern(""),
            (BTreeMap::new(), vec!["SSR Pattern is empty.".to_string()])
        );
        assert_eq!(
            parse_ssr_pattern("  "),
            (BTreeMap::new(), vec!["SSR Pattern is empty.".to_string()])
        );
        assert_eq!(
            parse_ssr_pattern(";;"),
            (
                BTreeMap::new(),
                vec!["No SSR pattern pairs found.".to_string()]
            )
        );
        let (parsed, errors) = parse_ssr_pattern("1-10;bad;2-3");
        assert_eq!(parsed, specs(&[(1, 10), (2, 3)]));
        assert_eq!(
            errors,
            vec![
                "Malformed SSR pattern token 'bad'; expected unit_length-min_repeats.".to_string()
            ]
        );
    }

    #[test]
    fn ssr_hits_match_python() {
        assert_eq!(
            find_ssr_hits("AAAAA", &specs(&[(1, 3)]), 2048),
            (vec![hit(0, 5, 1, "A", 5)], 0)
        );
        assert_eq!(
            find_ssr_hits("ATATAT", &specs(&[(2, 3)]), 2048),
            (vec![hit(0, 6, 2, "AT", 3)], 0)
        );
        assert_eq!(
            find_ssr_hits("AATATAT", &specs(&[(2, 3)]), 2048),
            (vec![hit(1, 7, 2, "AT", 3)], 0)
        );
        assert_eq!(
            find_ssr_hits("ATATATAT", &specs(&[(2, 3), (4, 2)]), 2048),
            (vec![hit(0, 8, 2, "AT", 4)], 0)
        );
        assert_eq!(
            find_ssr_hits("ATATATGGGGGG", &specs(&[(1, 3), (2, 3)]), 2048),
            (vec![hit(0, 6, 2, "AT", 3), hit(6, 12, 1, "G", 6)], 0)
        );
        assert_eq!(
            find_ssr_hits("atatat", &specs(&[(2, 3)]), 2048),
            (vec![hit(0, 6, 2, "AT", 3)], 0)
        );
        assert_eq!(
            find_ssr_hits("AAAAAA", &specs(&[(1, 3), (2, 3)]), 2048),
            (vec![hit(0, 6, 1, "A", 6)], 0)
        );
        assert_eq!(
            find_ssr_hits("AAAAAAAAAA", &specs(&[(1, 3)]), 5),
            (Vec::new(), 1)
        );
        assert_eq!(
            find_ssr_hits("AAAAAAAAAATATATAT", &specs(&[(1, 3), (2, 3)]), 6),
            (vec![hit(10, 16, 2, "TA", 3)], 2)
        );
    }

    #[test]
    fn ssr_outputs_and_logs_match_python() {
        let root = temp_path("run");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("input.fa");
        let output = root.join("ssr.txt");
        std::fs::write(&input, ">Seq1 desc\nATATATGGGGGG\n>Seq2\nAAAAA\n").unwrap();
        let selected = specs(&[(1, 3), (2, 3)]);
        let expected = "Seq1\t1\t6\tAT\t2\t3\nSeq1\t7\t12\tG\t1\t6\nSeq2\t1\t5\tA\t1\t5\n";
        let outcome = mine_ssr(Some(&input), "", &selected, 2.0, Some(&output)).unwrap();
        assert_eq!(std::fs::read_to_string(&output).unwrap(), expected);
        assert_eq!(outcome.result, expected);
        assert_eq!(
            outcome.summary,
            format!(
                "[SSR] Finished: 3 SSR(s) in 2 sequence(s).\n[SSR] Output written to: {}",
                output.display()
            )
        );

        let pasted = mine_ssr(None, ">P\nATATAT\n", &selected, 2.0, None).unwrap();
        assert_eq!(pasted.result, "P\t1\t6\tAT\t2\t3\n");
        assert_eq!(pasted.summary, "[SSR] Finished: 1 SSR(s) in 1 sequence(s).");

        let no_hits = mine_ssr(None, ">P\nACGT\n", &selected, 2.0, None).unwrap();
        assert_eq!(no_hits.result, "");
        assert_eq!(
            no_hits.summary,
            "[SSR] Finished: 0 SSR(s) in 1 sequence(s)."
        );

        let skipped = mine_ssr(None, ">P\nAAAAAAAAAA\n", &specs(&[(1, 3)]), 0.001, None).unwrap();
        assert_eq!(skipped.result, "");
        assert_eq!(
            skipped.summary,
            "[SSR] Finished: 0 SSR(s) in 1 sequence(s).\n[SSR] Warning: 1 SSR(s) exceeded the Max SSR Length and were skipped."
        );

        let empty = root.join("empty.fa");
        std::fs::write(&empty, "").unwrap();
        let error = mine_ssr(Some(&empty), "", &selected, 2.0, None).unwrap_err();
        assert_eq!(error, "No FASTA records found in input.");

        let same_path = root.join("same.fa");
        std::fs::write(&same_path, ">S\nATATAT\n").unwrap();
        let outcome = mine_ssr(
            Some(&same_path),
            "",
            &specs(&[(2, 3)]),
            2.0,
            Some(&same_path),
        )
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(&same_path).unwrap(),
            "S\t1\t6\tAT\t2\t3\n"
        );
        assert_eq!(outcome.result, "S\t1\t6\tAT\t2\t3\n");
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn ssr_preview_truncation_matches_python() {
        let root = temp_path("preview");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("big.fa");
        let sequence = "ATATATN".repeat(70_000);
        std::fs::write(&input, format!(">S\n{sequence}\n")).unwrap();
        let outcome = mine_ssr(Some(&input), "", &specs(&[(2, 3)]), 2.0, None).unwrap();
        assert_eq!(
            outcome.result.chars().count(),
            DISPLAY_LIMIT + TRUNCATION_NOTE.chars().count()
        );
        assert!(outcome.result.ends_with(TRUNCATION_NOTE));
        assert!(
            outcome
                .summary
                .starts_with("[SSR] Finished: 70000 SSR(s) in 1 sequence(s).")
        );
        assert!(
            outcome
                .summary
                .contains("[SSR] Warning: Result truncated at 1,000,000 characters.")
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn ssr_helpers_match_python() {
        assert_eq!(parse_max_ssr_kb("2").unwrap(), 2.0);
        assert_eq!(parse_max_ssr_kb("1_000").unwrap(), 1000.0);
        assert_eq!(
            parse_max_ssr_kb("0").unwrap_err(),
            "Max SSR Length(kb) must be a positive number, got '0'."
        );
        assert_eq!(
            parse_max_ssr_kb("x").unwrap_err(),
            "Max SSR Length(kb) must be a positive number, got 'x'."
        );
        assert!(parse_max_ssr_kb("nan").is_err());

        let root = temp_path("directory");
        std::fs::create_dir_all(&root).unwrap();
        let directory = root.to_string_lossy();
        assert_eq!(
            directory_output_path(Some("/tmp/in/sample.fa"), &directory),
            root.join("sample_SSR.txt").to_string_lossy()
        );
        assert_eq!(
            directory_output_path(None, &directory),
            root.join("SSR.txt").to_string_lossy()
        );
        let _ = std::fs::remove_dir_all(root);
    }
}
