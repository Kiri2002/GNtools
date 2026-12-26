use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::fasta_subseq::format_fasta_record;
use super::id_prefix::split_header;
use super::id_simplify::parse_fasta_headers;
use super::sequence_manipulate::{decode_utf8_ignore, python_abspath, split_universal_lines};
use super::table_cast::{py_splitlines, python_repr};

const DISPLAY_LIMIT: usize = 1_000_000;
const TRUNCATION_NOTE: &str = "\n# ... Result truncated at 1,000,000 characters. Set an Output File to save the full result. ...\n";
const DEFAULT_MAP_TEXT: &str = "# OldName\tNewName\n# Unigene_1\tNewGene_1\n";

#[derive(Debug)]
pub struct RenameOutcome {
    pub summary: String,
    pub result: String,
}

pub fn parse_rename_map(text: &str) -> (HashMap<String, String>, Vec<String>) {
    let mut mapping = HashMap::new();
    let mut errors = Vec::new();
    for (index, raw) in py_splitlines(text).into_iter().enumerate() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let (old_name, new_name) = if line.contains('\t') {
            let parts: Vec<&str> = line.split('\t').collect();
            (
                parts[0].trim().to_string(),
                parts
                    .get(1)
                    .map(|part| part.trim().to_string())
                    .unwrap_or_default(),
            )
        } else {
            let mut parts = line.splitn(2, char::is_whitespace);
            (
                parts.next().unwrap_or("").trim().to_string(),
                parts.next().unwrap_or("").trim().to_string(),
            )
        };
        if old_name.is_empty() || new_name.is_empty() {
            errors.push(format!(
                "Line {}: expected OldName<TAB>NewName, got: {}",
                index + 1,
                python_repr(raw)
            ));
            continue;
        }
        mapping.insert(old_name, new_name);
    }
    (mapping, errors)
}

fn read_file_text(path: &Path) -> Result<String, String> {
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    Ok(decode_utf8_ignore(&bytes))
}

fn read_rename_map_file(path: &Path) -> Result<String, String> {
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    Ok(String::from_utf8_lossy(&bytes)
        .replace("\r\n", "\n")
        .replace('\r', "\n"))
}

pub fn rename_records(
    input_path: &Path,
    mapping: &HashMap<String, String>,
    map_error_count: usize,
    output_path: Option<&Path>,
) -> Result<RenameOutcome, String> {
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
    let mut renamed_count = 0usize;
    let mut unmatched_count = 0usize;
    let mut duplicate_count = 0usize;
    let mut seen_ids: HashSet<String> = HashSet::new();
    let mut used: HashSet<String> = HashSet::new();
    let mut preview = String::new();
    let mut shown = 0usize;
    let mut truncated = false;
    for (header, sequence) in records {
        let (record_id, rest) = split_header(&header);
        let (out_header, out_id, renamed) = if let Some(new_id) = mapping.get(&record_id) {
            used.insert(record_id.clone());
            let out_header = format!("{new_id}{rest}");
            let out_id = split_header(&out_header).0;
            (out_header, out_id, true)
        } else {
            (header, record_id, false)
        };
        if renamed {
            renamed_count += 1;
        } else {
            unmatched_count += 1;
        }
        if !seen_ids.insert(out_id) {
            duplicate_count += 1;
        }
        count += 1;
        let line = format_fasta_record(&out_header, &sequence, 60);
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
    let unused = mapping.len().saturating_sub(used.len());
    let mut summary = format!(
        "[Rename] Finished: {count} sequence(s); {renamed_count} renamed, {unmatched_count} unchanged."
    );
    if unused > 0 {
        summary.push_str(&format!(
            "\n[Rename] Warning: {unused} rename map entry(ies) did not match any sequence ID."
        ));
    }
    if duplicate_count > 0 {
        summary.push_str(&format!(
            "\n[Rename] Warning: {duplicate_count} duplicate output ID(s) encountered."
        ));
    }
    if map_error_count > 0 {
        summary.push_str(&format!(
            "\n[Rename] Warning: {map_error_count} malformed map line(s)."
        ));
    }
    if let Some(path) = output {
        summary.push_str(&format!("\n[Rename] Output written to: {}", path.display()));
    }
    if truncated {
        summary.push_str("\n[Rename] Warning: Result truncated at 1,000,000 characters.");
    }
    Ok(RenameOutcome {
        summary,
        result: preview,
    })
}

fn directory_output_path(input_path: Option<&str>, directory: &str) -> String {
    let base = match input_path.and_then(|path| Path::new(path).file_stem()) {
        Some(stem) => format!("{}_renamed", stem.to_string_lossy()),
        None => "renamed".to_string(),
    };
    Path::new(directory)
        .join(format!("{base}.fasta"))
        .to_string_lossy()
        .into_owned()
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("ID Rename page is missing widget #{name}"))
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
    let map_browse_btn = widget::<gtk::Button>(builder, "map_browse_btn")?;
    let map_textview = widget::<gtk::TextView>(builder, "map_textview")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    map_textview.buffer().set_text(DEFAULT_MAP_TEXT);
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
    attach_map_browse(&map_browse_btn, &map_textview, &log_textview, window);
    attach_map_drop(&map_textview, &log_textview);

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_entry_for_run = input_entry.clone();
    let output_entry_for_run = output_entry.clone();
    let map_textview_for_run = map_textview.clone();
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

        let map_text = read_text(&map_textview_for_run);
        let (mapping, map_errors) = parse_rename_map(&map_text);
        for error in &map_errors {
            append_log(&log_for_run, &format!("[Rename] {error}"));
        }
        if mapping.is_empty() {
            append_log(
                &log_for_run,
                "Error: Rename map is empty. Expected lines: OldName<TAB>NewName",
            );
            return;
        }

        let destination = if output_path.is_empty() {
            " (Result only)".to_string()
        } else {
            format!(" -> {output_path}")
        };
        append_log(
            &log_for_run,
            &format!(
                "[Rename] Starting: {input_path}{destination} | {} map entries",
                mapping.len()
            ),
        );

        let input_for_worker = PathBuf::from(&input_path);
        let output_for_worker = if output_path.is_empty() {
            None
        } else {
            Some(PathBuf::from(&output_path))
        };
        let map_error_count = map_errors.len();
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        state.run(
            move || {
                rename_records(
                    &input_for_worker,
                    &mapping,
                    map_error_count,
                    output_for_worker.as_deref(),
                )
            },
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &result.summary);
                    set_result(&result_for_done, &result.result);
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[Rename] Error: {error}"));
                }
            },
        );
    });

    Ok(())
}

fn load_map_file(path: &str, map_textview: &gtk::TextView, log: &gtk::TextView) {
    match read_rename_map_file(Path::new(path)) {
        Ok(content) => {
            map_textview.buffer().set_text(&content);
            append_log(log, &format!("[Rename] Loaded rename map from: {path}"));
        }
        Err(error) => {
            append_log(
                log,
                &format!("[Rename] Error reading rename map '{path}': {error}"),
            );
        }
    }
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

fn attach_map_browse(
    button: &gtk::Button,
    map_textview: &gtk::TextView,
    log: &gtk::TextView,
    window: &gtk::Window,
) {
    let map_textview = map_textview.clone();
    let log = log.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title("Select Rename Map File");
        dialog.set_modal(true);
        let map_textview = map_textview.clone();
        let log = log.clone();
        dialog.open(Some(&window), None::<&gio::Cancellable>, move |result| {
            if let Ok(file) = result
                && let Some(path) = file.path()
            {
                load_map_file(&path.to_string_lossy(), &map_textview, &log);
            }
        });
    });
}

fn attach_map_drop(map_textview: &gtk::TextView, log: &gtk::TextView) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let map_view = map_textview.clone();
    let log = log.clone();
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
        load_map_file(&path.to_string_lossy(), &map_view, &log);
        true
    });
    map_textview.add_controller(target);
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
            "gntools-rs-rename-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    #[test]
    fn map_parsing_matches_python() {
        let cases = [
            (
                "# c\nOld1\tNew1\nOld2\tNew2\n",
                vec![("Old1", "New1"), ("Old2", "New2")],
                Vec::new(),
            ),
            (
                "Old1 New1\nOld2 New2 extra\n",
                vec![("Old1", "New1"), ("Old2", "New2 extra")],
                Vec::new(),
            ),
            (
                "Old1\tNew1\nOld1\tNew1b\n",
                vec![("Old1", "New1b")],
                Vec::new(),
            ),
            (
                "Old1\t\n\tNew1\nBad\nOld2\t New2 \n",
                vec![("Old2", "New2")],
                vec![
                    "Line 1: expected OldName<TAB>NewName, got: 'Old1\\t'".to_string(),
                    "Line 2: expected OldName<TAB>NewName, got: '\\tNew1'".to_string(),
                    "Line 3: expected OldName<TAB>NewName, got: 'Bad'".to_string(),
                ],
            ),
            ("Old1\tNew1\textra\n", vec![("Old1", "New1")], Vec::new()),
            ("Old1  New  Name\n", vec![("Old1", "New  Name")], Vec::new()),
        ];
        for (text, expected_pairs, expected_errors) in cases {
            let (mapping, errors) = parse_rename_map(text);
            for (old, new) in expected_pairs {
                assert_eq!(mapping.get(old).map(String::as_str), Some(new), "{text:?}");
            }
            assert_eq!(errors, expected_errors, "{text:?}");
        }
    }

    #[test]
    fn map_file_loading_replaces_invalid_utf8_and_newlines() {
        let root = temp_path("mapfile");
        std::fs::create_dir_all(&root).unwrap();
        let map = root.join("map.tsv");
        std::fs::write(&map, b"Old\tNew\r\nBad\t\xff\rTail\n").unwrap();
        let text = read_rename_map_file(&map).unwrap();
        assert_eq!(text, "Old\tNew\nBad\t\u{fffd}\nTail\n");
        let (mapping, errors) = parse_rename_map(&text);
        assert_eq!(mapping.get("Old").map(String::as_str), Some("New"));
        assert_eq!(mapping.get("Bad").map(String::as_str), Some("\u{fffd}"));
        assert_eq!(mapping.get("Tail").map(String::as_str), None);
        assert_eq!(errors.len(), 1);
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn renaming_outputs_and_summary_match_python() {
        let root = temp_path("run");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("input.fa");
        let output = root.join("out.fa");
        std::fs::write(
            &input,
            ">Old1 desc\nAC GT\n>Old2\nTTTT\n>Old3 desc\nGG\n>Old1 again\nAA\n",
        )
        .unwrap();
        let (mapping, errors) = parse_rename_map("Old1\tNew1\nOld2\tNew1\nUnused\tX\nbad\n");
        assert_eq!(errors.len(), 1);
        let outcome = rename_records(&input, &mapping, errors.len(), Some(&output)).unwrap();
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            ">New1 desc\nACGT\n>New1\nTTTT\n>Old3 desc\nGG\n>New1 again\nAA\n"
        );
        assert_eq!(
            outcome.result,
            ">New1 desc\nACGT\n>New1\nTTTT\n>Old3 desc\nGG\n>New1 again\nAA\n"
        );
        assert_eq!(
            outcome.summary,
            format!(
                "[Rename] Finished: 4 sequence(s); 3 renamed, 1 unchanged.\n[Rename] Warning: 1 rename map entry(ies) did not match any sequence ID.\n[Rename] Warning: 2 duplicate output ID(s) encountered.\n[Rename] Warning: 1 malformed map line(s).\n[Rename] Output written to: {}",
                output.display()
            )
        );

        let empty = root.join("empty.fa");
        let empty_out = root.join("empty-out.fa");
        std::fs::write(&empty, "").unwrap();
        let error = rename_records(&empty, &mapping, 0, Some(&empty_out)).unwrap_err();
        assert_eq!(error, "No FASTA records found in input.");
        assert_eq!(std::fs::read_to_string(&empty_out).unwrap(), "");

        let big = root.join("big.fa");
        let big_out = root.join("big-out.fa");
        std::fs::write(&big, format!(">Old\n{}\n", "A".repeat(1_000_005))).unwrap();
        let mapping: HashMap<String, String> = [("Old".to_string(), "New".to_string())]
            .into_iter()
            .collect();
        let outcome = rename_records(&big, &mapping, 0, Some(&big_out)).unwrap();
        assert!(
            outcome
                .summary
                .contains("Result truncated at 1,000,000 characters.")
        );
        assert!(outcome.result.ends_with(TRUNCATION_NOTE));
        assert_eq!(
            std::fs::read_to_string(&big_out).unwrap().len(),
            ">New\n".len() + 1_000_005 + (1_000_005_usize.div_ceil(60))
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
            root.join("sample_renamed.fasta").to_string_lossy()
        );
        assert_eq!(
            directory_output_path(None, &directory),
            root.join("renamed.fasta").to_string_lossy()
        );
        let _ = std::fs::remove_dir_all(root);
    }
}
