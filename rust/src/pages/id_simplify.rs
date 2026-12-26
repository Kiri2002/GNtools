use std::collections::HashSet;
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::{OnceLock, mpsc};

use gtk::prelude::*;
use gtk::{gio, glib};
use regex::Regex;

use super::RunState;
use super::fasta_subseq::format_fasta_record;
use super::sequence_manipulate::{decode_utf8_ignore, python_abspath, split_universal_lines};
use super::table_cast::{py_splitlines, python_repr};

const DISPLAY_LIMIT: usize = 1_000_000;
const TRUNCATION_NOTE: &str = "\n# ... Result truncated at 1,000,000 characters. Set an Output File to save the full result. ...\n";

#[derive(Debug)]
pub struct SimplifyOutcome {
    pub summary: String,
    pub result: String,
}

fn strip_version_suffix(text: &str) -> String {
    static VERSION_PATTERN: OnceLock<Regex> = OnceLock::new();
    let pattern = VERSION_PATTERN.get_or_init(|| Regex::new(r"\.\d+$").expect("version pattern"));
    pattern.replace(text, "").into_owned()
}

pub fn simplify_header(header: &str, remove_from: &str, remove_version: bool) -> String {
    let mut text = header.trim().to_string();
    if !remove_from.is_empty() {
        if let Some(index) = text.find(remove_from) {
            if index > 0 {
                text.truncate(index);
            } else {
                text = text[remove_from.len()..].to_string();
            }
        }
    }
    text = text.trim().to_string();
    if text.is_empty() {
        text = header.trim().to_string();
    }
    let mut simplified = text.split_whitespace().next().unwrap_or("").to_string();
    if simplified.is_empty() {
        return String::new();
    }
    if remove_version {
        let stripped = strip_version_suffix(&simplified);
        if !stripped.is_empty() {
            simplified = stripped;
        }
    }
    simplified
}

pub(crate) fn detect_format_from_lines<'a>(
    lines: impl IntoIterator<Item = &'a str>,
) -> &'static str {
    for raw in lines {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        return if line.starts_with('>') {
            "fasta"
        } else {
            "table"
        };
    }
    "fasta"
}

pub(crate) fn read_file_text(path: &Path) -> Result<String, String> {
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    Ok(decode_utf8_ignore(&bytes))
}

pub fn detect_input_format(
    input_path: Option<&Path>,
    pasted_text: &str,
) -> Result<&'static str, String> {
    if let Some(path) = input_path {
        let text = read_file_text(path)?;
        Ok(detect_format_from_lines(split_universal_lines(&text)))
    } else {
        Ok(detect_format_from_lines(py_splitlines(pasted_text)))
    }
}

pub(crate) fn parse_fasta_headers<'a>(
    lines: impl IntoIterator<Item = &'a str>,
) -> Vec<(String, String)> {
    let mut records = Vec::new();
    let mut header: Option<String> = None;
    let mut chunks = String::new();
    for raw in lines {
        let line = raw.trim();
        if line.is_empty() {
            continue;
        }
        if let Some(rest) = line.strip_prefix('>') {
            if let Some(current) = header.take() {
                records.push((current, std::mem::take(&mut chunks)));
            }
            header = Some(rest.trim().to_string());
            chunks.clear();
        } else {
            if header.is_none() {
                header = Some("Query".to_string());
            }
            for part in line.split_whitespace() {
                chunks.push_str(part);
            }
        }
    }
    if let Some(current) = header {
        records.push((current, chunks));
    }
    records
}

pub(crate) fn parse_table_records(text: &str) -> (Vec<(String, String)>, Vec<String>) {
    let mut records = Vec::new();
    let mut errors = Vec::new();
    for (index, raw) in py_splitlines(text).into_iter().enumerate() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<String> = if raw.contains('\t') {
            raw.split('\t')
                .map(|part| part.trim().to_string())
                .collect()
        } else if raw.contains(',') {
            raw.split(',').map(|part| part.trim().to_string()).collect()
        } else {
            line.split_whitespace().map(str::to_string).collect()
        };
        if parts.len() < 2 {
            errors.push(format!(
                "Line {}: table row needs at least 2 columns (ID ... sequence), got: {}",
                index + 1,
                python_repr(raw)
            ));
            continue;
        }
        let record_id = parts[0].clone();
        let sequence: String = parts
            .last()
            .map(|part| part.split_whitespace().collect())
            .unwrap_or_default();
        if record_id.is_empty() || sequence.is_empty() {
            errors.push(format!(
                "Line {}: ID and sequence columns must not be empty.",
                index + 1
            ));
            continue;
        }
        records.push((record_id, sequence));
    }
    (records, errors)
}

pub fn simplify_records<F>(
    input_path: Option<&Path>,
    pasted_text: &str,
    output_path: Option<&Path>,
    remove_from: &str,
    remove_version: bool,
    log: &mut F,
) -> Result<SimplifyOutcome, String>
where
    F: FnMut(&str),
{
    let (input_text, from_file) = match input_path {
        Some(path) => (read_file_text(path)?, true),
        None => (pasted_text.to_string(), false),
    };
    let output = output_path.filter(|path| !path.as_os_str().is_empty());
    let mut output_file = match output {
        Some(path) => Some(File::create(path).map_err(|error| error.to_string())?),
        None => None,
    };

    let input_format = if from_file {
        detect_format_from_lines(split_universal_lines(&input_text))
    } else {
        detect_format_from_lines(py_splitlines(&input_text))
    };
    let (records, table_errors) = if input_format == "fasta" {
        let records = if from_file {
            parse_fasta_headers(split_universal_lines(&input_text))
        } else {
            parse_fasta_headers(py_splitlines(&input_text))
        };
        (records, 0)
    } else {
        let (records, errors) = parse_table_records(&input_text);
        for error in &errors {
            log(&format!("[Simplify] {error}"));
        }
        (records, errors.len())
    };

    let mut count = 0usize;
    let mut seen_ids: HashSet<String> = HashSet::new();
    let mut duplicate_count = 0usize;
    let mut duplicate_logged = 0usize;
    let mut preview = String::new();
    let mut shown = 0usize;
    let mut truncated = false;
    for (header, sequence) in records {
        let simplified = simplify_header(&header, remove_from, remove_version);
        if simplified.is_empty() {
            log(&format!(
                "[Simplify] Warning: empty ID after simplification for header {}; skipped.",
                python_repr(&header)
            ));
            continue;
        }
        if !seen_ids.insert(simplified.clone()) {
            duplicate_count += 1;
            if duplicate_logged < 10 {
                log(&format!(
                    "[Simplify] Warning: duplicate simplified ID '{simplified}'."
                ));
                duplicate_logged += 1;
            }
        }
        let line = format_fasta_record(&simplified, &sequence, 60);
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
    if count == 0 {
        return Err("No sequence records found.".to_string());
    }
    if truncated {
        preview.push_str(TRUNCATION_NOTE);
    }
    let mut summary = format!("[Simplify] Finished: {count} sequence(s).");
    if duplicate_count > 0 {
        summary.push_str(&format!(
            "\n[Simplify] Warning: {duplicate_count} duplicate simplified ID(s)."
        ));
    }
    if table_errors > 0 {
        summary.push_str(&format!(
            "\n[Simplify] Warning: {table_errors} malformed table row(s) skipped."
        ));
    }
    if let Some(path) = output {
        summary.push_str(&format!(
            "\n[Simplify] Output written to: {}",
            path.display()
        ));
    }
    if truncated {
        summary.push_str("\n[Simplify] Warning: Result truncated at 1,000,000 characters.");
    }
    Ok(SimplifyOutcome {
        summary,
        result: preview,
    })
}

fn directory_output_path(input_path: Option<&str>, directory: &str) -> String {
    let base = match input_path.and_then(|path| Path::new(path).file_stem()) {
        Some(stem) => format!("{}_simplified", stem.to_string_lossy()),
        None => "simplified".to_string(),
    };
    Path::new(directory)
        .join(format!("{base}.fasta"))
        .to_string_lossy()
        .into_owned()
}

fn py_bool(value: bool) -> &'static str {
    if value { "True" } else { "False" }
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("ID Simplify page is missing widget #{name}"))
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
    let remove_from_entry = widget::<gtk::Entry>(builder, "remove_from_entry")?;
    let remove_version_check = widget::<gtk::CheckButton>(builder, "remove_version_check")?;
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
        "Select Input Fasta or Table File",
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
    let input_notebook_for_run = input_notebook.clone();
    let input_entry_for_run = input_entry.clone();
    let input_textview_for_run = input_textview.clone();
    let remove_from_for_run = remove_from_entry.clone();
    let remove_version_for_run = remove_version_check.clone();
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
                        "Error: Input FASTA/table file not found: {}",
                        if path.is_empty() { "(not set)" } else { &path }
                    ),
                );
                return;
            }
            input_path = Some(path);
        } else {
            input_text = read_text(&input_textview_for_run);
            if input_text.trim().is_empty() {
                append_log(&log_for_run, "Error: Seq Input is empty.");
                return;
            }
        }
        let input_format =
            match detect_input_format(input_path.as_deref().map(Path::new), &input_text) {
                Ok(format) => format,
                Err(error) => {
                    append_log(&log_for_run, &format!("[Simplify] Error: {error}"));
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

        let remove_from = remove_from_for_run.text().to_string();
        let remove_version = remove_version_for_run.is_active();
        let source_label = input_path.as_deref().unwrap_or("Seq Input");
        let destination = if output_path.is_empty() {
            " (Result only)".to_string()
        } else {
            format!(" -> {output_path}")
        };
        append_log(
            &log_for_run,
            &format!("[Simplify] Starting: {source_label} ({input_format}){destination}"),
        );
        append_log(
            &log_for_run,
            &format!(
                "[Simplify] Options: remove_from={}, remove_version={}",
                python_repr(&remove_from),
                py_bool(remove_version)
            ),
        );

        let input_for_worker = input_path.map(PathBuf::from);
        let output_for_worker = if output_path.is_empty() {
            None
        } else {
            Some(PathBuf::from(&output_path))
        };
        let log_for_update = log_for_run.clone();
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                simplify_records(
                    input_for_worker.as_deref(),
                    &input_text,
                    output_for_worker.as_deref(),
                    &remove_from,
                    remove_version,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &result.summary);
                    set_result(&result_for_done, &result.result);
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[Simplify] Error: {error}"));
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
            "gntools-rs-simplify-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    #[test]
    fn header_simplification_matches_python() {
        let cases = [
            (
                "sp|P12345|GENE_HUMAN description",
                "",
                false,
                "sp|P12345|GENE_HUMAN",
            ),
            (
                "sp|P12345|GENE_HUMAN description",
                "",
                true,
                "sp|P12345|GENE_HUMAN",
            ),
            ("Gene1.1", "", true, "Gene1"),
            ("Gene1.2.3", "", true, "Gene1.2"),
            ("Gene1.1", " ", true, "Gene1"),
            ("Gene1 desc", " ", true, "Gene1"),
            ("abcdef", "abc", false, "def"),
            ("abc", "abc", false, "abc"),
            ("Gene1.2 desc", "Gene", true, "1"),
            ("Gene1.2 desc", ".2", false, "Gene1"),
            ("Gene.with.dot.12", "", true, "Gene.with.dot"),
            (".1", "", true, ".1"),
            (".1", "", false, ".1"),
            ("   ", "", false, ""),
            ("  spaced  desc", "", false, "spaced"),
            ("Gene1.2 desc", "Gene1.2", true, "desc"),
        ];
        for (header, remove_from, remove_version, expected) in cases {
            assert_eq!(
                simplify_header(header, remove_from, remove_version),
                expected,
                "{header:?}, {remove_from:?}, {remove_version}"
            );
        }
    }

    #[test]
    fn format_detection_and_table_parsing_match_python() {
        assert_eq!(
            detect_format_from_lines(py_splitlines("# c\n\n>a\nAC\n")),
            "fasta"
        );
        assert_eq!(
            detect_format_from_lines(py_splitlines("# c\n\nA\tAC\n")),
            "table"
        );
        assert_eq!(detect_format_from_lines(py_splitlines("")), "fasta");

        let root = temp_path("detect");
        std::fs::create_dir_all(&root).unwrap();
        let table_file = root.join("table.tsv");
        std::fs::write(&table_file, "# c\nA\tAC\n").unwrap();
        assert_eq!(detect_input_format(Some(&table_file), "").unwrap(), "table");
        let fasta_file = root.join("fasta.fa");
        std::fs::write(&fasta_file, "# c\n>a\nAC\n").unwrap();
        assert_eq!(detect_input_format(Some(&fasta_file), "").unwrap(), "fasta");
        let empty_file = root.join("empty");
        std::fs::write(&empty_file, "# c\n\n").unwrap();
        assert_eq!(detect_input_format(Some(&empty_file), "").unwrap(), "fasta");

        let cases: Vec<(&str, Vec<(String, String)>, Vec<String>)> = vec![
            (
                "# c\nA\tACGT\nB\tTT TT\n",
                vec![
                    ("A".to_string(), "ACGT".to_string()),
                    ("B".to_string(), "TTTT".to_string()),
                ],
                Vec::new(),
            ),
            (
                "ID,Seq\nA,ACGT\nB,TTTT\n",
                vec![
                    ("ID".to_string(), "Seq".to_string()),
                    ("A".to_string(), "ACGT".to_string()),
                    ("B".to_string(), "TTTT".to_string()),
                ],
                Vec::new(),
            ),
            (
                "A ACGT\nB TTTT\n",
                vec![
                    ("A".to_string(), "ACGT".to_string()),
                    ("B".to_string(), "TTTT".to_string()),
                ],
                Vec::new(),
            ),
            (
                "# c\nA\tACGT\t\nB\t\nC\n",
                Vec::new(),
                vec![
                    "Line 2: ID and sequence columns must not be empty.".to_string(),
                    "Line 3: ID and sequence columns must not be empty.".to_string(),
                    "Line 4: table row needs at least 2 columns (ID ... sequence), got: 'C'"
                        .to_string(),
                ],
            ),
        ];
        for (text, records, errors) in cases {
            assert_eq!(parse_table_records(text), (records, errors));
        }
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn fasta_and_table_simplification_outputs_match_python() {
        let root = temp_path("run");
        std::fs::create_dir_all(&root).unwrap();
        let output = root.join("out.fa");
        let fasta = ">Gene1.2 desc\nAC GT\n>Gene2.3\nTTTT\n>Gene1.4\nGG\n";
        let mut logs = Vec::new();
        let outcome = simplify_records(None, fasta, Some(&output), "", true, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            ">Gene1\nACGT\n>Gene2\nTTTT\n>Gene1\nGG\n"
        );
        assert_eq!(outcome.result, ">Gene1\nACGT\n>Gene2\nTTTT\n>Gene1\nGG\n");
        assert_eq!(
            logs,
            vec!["[Simplify] Warning: duplicate simplified ID 'Gene1'.".to_string()]
        );
        assert_eq!(
            outcome.summary,
            format!(
                "[Simplify] Finished: 3 sequence(s).\n[Simplify] Warning: 1 duplicate simplified ID(s).\n[Simplify] Output written to: {}",
                output.display()
            )
        );

        let table_output = root.join("table.fa");
        let table = "ID\tSeq\nGene1.2 desc\tAC GT\nBAD\nGene2.1\tTTTT\n";
        let mut logs = Vec::new();
        let outcome =
            simplify_records(None, table, Some(&table_output), "", true, &mut |message| {
                logs.push(message.to_string())
            })
            .unwrap();
        assert_eq!(
            std::fs::read_to_string(&table_output).unwrap(),
            ">ID\nSeq\n>Gene1\nACGT\n>Gene2\nTTTT\n"
        );
        assert_eq!(
            logs,
            vec!["[Simplify] Line 3: table row needs at least 2 columns (ID ... sequence), got: 'BAD'".to_string()]
        );
        assert_eq!(
            outcome.summary,
            format!(
                "[Simplify] Finished: 3 sequence(s).\n[Simplify] Warning: 1 malformed table row(s) skipped.\n[Simplify] Output written to: {}",
                table_output.display()
            )
        );

        let empty_output = root.join("empty.fa");
        let error = simplify_records(
            None,
            ">   \nAC\n",
            Some(&empty_output),
            "",
            false,
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(error, "No sequence records found.");
        assert_eq!(std::fs::read_to_string(&empty_output).unwrap(), "");

        let big = format!(">big\n{}\n", "A".repeat(1_000_005));
        let big_output = root.join("big.fa");
        let outcome =
            simplify_records(None, &big, Some(&big_output), "", false, &mut |_| {}).unwrap();
        assert!(
            outcome
                .summary
                .contains("Result truncated at 1,000,000 characters.")
        );
        assert!(outcome.result.ends_with(TRUNCATION_NOTE));
        assert_eq!(
            std::fs::read_to_string(&big_output).unwrap().len(),
            ">big\n".len() + 1_000_005 + (1_000_005_usize.div_ceil(60))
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
            root.join("sample_simplified.fasta").to_string_lossy()
        );
        assert_eq!(
            directory_output_path(None, &directory),
            root.join("simplified.fasta").to_string_lossy()
        );
        let _ = std::fs::remove_dir_all(root);
    }
}
