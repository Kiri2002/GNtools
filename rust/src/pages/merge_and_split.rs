use std::cell::Cell;
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::rc::Rc;

use gtk::prelude::*;
use gtk::{gio, glib};
use num_bigint::BigInt;

use super::RunState;
use super::fasta_subseq::format_fasta_record;
use super::id_simplify::{parse_fasta_headers, read_file_text};
use super::python_numeric::bigint_is_positive;
use super::sequence_manipulate::{python_abspath, split_universal_lines};
use super::table_cast::{py_splitlines, python_repr};

const DISPLAY_LIMIT: usize = 1_000_000;
const TRUNCATION_NOTE: &str = "\n# ... Result truncated at 1,000,000 characters. Set an Output File to save the full result. ...\n";
const FASTA_EXTENSIONS: [&str; 4] = [".fasta", ".fa", ".fna", ".fas"];

#[derive(Debug)]
pub struct MergeOutcome {
    pub summary: String,
    pub result: String,
}

#[derive(Debug)]
pub struct SplitOutcome {
    pub summary: String,
    pub result: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SplitMode {
    RecordPerFile,
    NumberOfFiles,
    SizeKb,
}

impl SplitMode {
    pub fn from_index(index: u32) -> Self {
        match index {
            1 => Self::NumberOfFiles,
            2 => Self::SizeKb,
            _ => Self::RecordPerFile,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::RecordPerFile => "Record Per file",
            Self::NumberOfFiles => "Number of File",
            Self::SizeKb => "Size(KB) per file",
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum SplitValue {
    Count(BigInt),
    SizeKb(f64),
}

fn records_from_path(path: &Path) -> Result<Vec<(String, String)>, String> {
    let text = read_file_text(path)?;
    Ok(parse_fasta_headers(split_universal_lines(&text)))
}

fn parse_positive_bigint(text: &str) -> Option<BigInt> {
    let value = super::python_numeric::parse_python_bigint(text)?;
    bigint_is_positive(&value).then_some(value)
}

fn parse_python_float(text: &str) -> Option<f64> {
    super::python_numeric::parse_python_float(text)
}

pub fn parse_split_value(mode: SplitMode, raw: &str) -> Result<SplitValue, String> {
    let raw = raw.trim();
    match mode {
        SplitMode::RecordPerFile | SplitMode::NumberOfFiles => match parse_positive_bigint(raw) {
            Some(value) => Ok(SplitValue::Count(value)),
            None => Err(format!(
                "Error: Split into must be a positive integer, got {}.",
                python_repr(raw)
            )),
        },
        SplitMode::SizeKb => match parse_python_float(raw) {
            Some(value) if value <= 0.0 => Err(format!(
                "Error: Split into must be a positive number (KB), got {}.",
                python_repr(raw)
            )),
            Some(value) => Ok(SplitValue::SizeKb(value)),
            None => Err(format!(
                "Error: Split into must be a positive number (KB), got {}.",
                python_repr(raw)
            )),
        },
    }
}

pub fn merge_records(paths: &[String], output_path: Option<&Path>) -> Result<MergeOutcome, String> {
    // Read and parse every input before opening the output so the output may
    // safely be one of the input files.
    let mut records = Vec::new();
    let mut empty_files = 0usize;
    for path in paths {
        let file_records = records_from_path(Path::new(path))?;
        if file_records.is_empty() {
            empty_files += 1;
        }
        records.extend(file_records);
    }

    let output = output_path.filter(|path| !path.as_os_str().is_empty());
    let mut output_file = match output {
        Some(path) => Some(File::create(path).map_err(|error| error.to_string())?),
        None => None,
    };
    let total = records.len();
    if total == 0 {
        return Err("No FASTA records found in the input file(s).".to_string());
    }

    let mut preview = String::new();
    let mut shown = 0usize;
    let mut truncated = false;
    for (header, sequence) in records {
        let line = format_fasta_record(&header, &sequence, 60);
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
        "[Merge] Finished: merged {} file(s), {total} record(s).",
        paths.len()
    );
    if empty_files > 0 {
        summary.push_str(&format!(
            "\n[Merge] Warning: {empty_files} input file(s) contained no FASTA records."
        ));
    }
    if let Some(path) = output {
        summary.push_str(&format!("\n[Merge] Output written to: {}", path.display()));
    }
    if truncated {
        summary.push_str("\n[Merge] Warning: Result truncated at 1,000,000 characters.");
    }
    Ok(MergeOutcome {
        summary,
        result: preview,
    })
}

pub fn split_records(
    input_path: &Path,
    prefix: &str,
    mode: SplitMode,
    value: SplitValue,
) -> Result<SplitOutcome, String> {
    // The input is read completely before any output file is created, so a
    // generated file may safely overwrite the input.
    let records = records_from_path(input_path)?;
    let total_records = records.len();
    let mut files_created: Vec<(String, usize)> = Vec::new();
    let mut total = 0usize;

    match mode {
        SplitMode::RecordPerFile => {
            let records_per_file = match value {
                SplitValue::Count(value) => value,
                SplitValue::SizeKb(_) => {
                    return Err("Invalid split value for Record Per file.".to_string());
                }
            };
            if !bigint_is_positive(&records_per_file) {
                return Err("Records per file must be positive.".to_string());
            }
            let mut current_file: Option<File> = None;
            for (header, sequence) in &records {
                let needs_new_file = current_file.is_none()
                    || files_created
                        .last()
                        .map(|(_, count)| BigInt::from(*count) >= records_per_file)
                        .unwrap_or(false);
                if needs_new_file {
                    let path = format!("{prefix}_{}.fasta", files_created.len() + 1);
                    let file = File::create(&path).map_err(|error| error.to_string())?;
                    files_created.push((path, 0));
                    current_file = Some(file);
                }
                let line = format_fasta_record(header, sequence, 60);
                current_file
                    .as_mut()
                    .expect("current split file")
                    .write_all(line.as_bytes())
                    .map_err(|error| error.to_string())?;
                if let Some(entry) = files_created.last_mut() {
                    entry.1 += 1;
                }
                total += 1;
            }
        }
        SplitMode::NumberOfFiles => {
            let number_of_files = match value {
                SplitValue::Count(value) => value,
                SplitValue::SizeKb(_) => {
                    return Err("Invalid split value for Number of File.".to_string());
                }
            };
            if total_records == 0 {
                return Err("No FASTA records found in input.".to_string());
            }
            if !bigint_is_positive(&number_of_files) {
                return Err("Number of files must be positive.".to_string());
            }
            if number_of_files > BigInt::from(total_records) {
                return Err(format!(
                    "Number of files ({number_of_files}) exceeds number of sequences ({total_records})."
                ));
            }
            let number_of_files = usize::try_from(&number_of_files).unwrap_or(total_records);
            let base = total_records / number_of_files;
            let remainder = total_records % number_of_files;
            let targets: Vec<usize> = (0..number_of_files)
                .map(|index| base + usize::from(index < remainder))
                .collect();
            let mut current_file: Option<File> = None;
            let mut file_index = 0usize;
            let mut written_in_file = 0usize;
            for (header, sequence) in &records {
                if current_file.is_none() {
                    let path = format!("{prefix}_{}.fasta", file_index + 1);
                    let file = File::create(&path).map_err(|error| error.to_string())?;
                    files_created.push((path, 0));
                    current_file = Some(file);
                }
                let line = format_fasta_record(header, sequence, 60);
                current_file
                    .as_mut()
                    .expect("current split file")
                    .write_all(line.as_bytes())
                    .map_err(|error| error.to_string())?;
                written_in_file += 1;
                if let Some(entry) = files_created.last_mut() {
                    entry.1 += 1;
                }
                total += 1;
                if written_in_file >= targets[file_index] {
                    current_file = None;
                    file_index += 1;
                    written_in_file = 0;
                }
            }
        }
        SplitMode::SizeKb => {
            let value = match value {
                SplitValue::SizeKb(value) => value,
                SplitValue::Count(_) => {
                    return Err("Invalid split value for Size(KB) per file.".to_string());
                }
            };
            if value.is_nan() {
                return Err("cannot convert float NaN to integer".to_string());
            }
            if value.is_infinite() {
                return Err("cannot convert float infinity to integer".to_string());
            }
            let target_bytes = ((value * 1024.0).round_ties_even() as usize).max(1);
            let mut current_file: Option<File> = None;
            let mut current_bytes = 0usize;
            for (header, sequence) in &records {
                let line = format_fasta_record(header, sequence, 60);
                let line_bytes = line.len();
                let current_count = files_created.last().map(|(_, count)| *count).unwrap_or(0);
                if current_file.is_none()
                    || (current_count > 0 && current_bytes + line_bytes > target_bytes)
                {
                    let path = format!("{prefix}_{}.fasta", files_created.len() + 1);
                    let file = File::create(&path).map_err(|error| error.to_string())?;
                    files_created.push((path, 0));
                    current_file = Some(file);
                    current_bytes = 0;
                }
                current_file
                    .as_mut()
                    .expect("current split file")
                    .write_all(line.as_bytes())
                    .map_err(|error| error.to_string())?;
                if let Some(entry) = files_created.last_mut() {
                    entry.1 += 1;
                }
                current_bytes += line_bytes;
                total += 1;
            }
        }
    }

    if total == 0 {
        return Err("No FASTA records found in input.".to_string());
    }

    let mut result = format!(
        "Split mode: {}\nInput: {}\nRecords split: {total}\nFiles created: {}\n\n",
        mode.name(),
        input_path.display(),
        files_created.len()
    );
    for (path, count) in files_created.iter().take(500) {
        result.push_str(&format!("{path}: {count} record(s)\n"));
    }
    if files_created.len() > 500 {
        result.push_str(&format!(
            "... ({} more file(s) not shown)\n",
            files_created.len() - 500
        ));
    }
    let mut summary = format!(
        "[Split] Finished: {total} record(s) -> {} file(s).",
        files_created.len()
    );
    if let Some((path, _)) = files_created.first() {
        summary.push_str(&format!("\n[Split] First file: {path}"));
    }
    Ok(SplitOutcome { summary, result })
}

fn parse_merge_list(text: &str) -> (Vec<String>, Vec<(usize, String)>) {
    let mut paths = Vec::new();
    let mut invalid = Vec::new();
    for (index, raw) in py_splitlines(text).into_iter().enumerate() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if Path::new(line).is_file() {
            paths.push(line.to_string());
        } else {
            invalid.push((index + 1, line.to_string()));
        }
    }
    (paths, invalid)
}

fn first_merge_path(text: &str) -> Option<String> {
    for raw in py_splitlines(text) {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if Path::new(line).is_file() {
            return Some(line.to_string());
        }
    }
    None
}

fn merge_directory_output(first_input: Option<&str>, directory: &str) -> String {
    let base = match first_input.map(super::python_stem::python_stem) {
        Some(stem) => format!("{}_merged", stem),
        None => "merged".to_string(),
    };
    Path::new(directory)
        .join(format!("{base}.fasta"))
        .to_string_lossy()
        .into_owned()
}

fn split_directory_prefix(input_path: Option<&str>, directory: &str) -> String {
    let base = match input_path.map(super::python_stem::python_stem) {
        Some(stem) => format!("{}_split", stem),
        None => "split".to_string(),
    };
    Path::new(directory)
        .join(base)
        .to_string_lossy()
        .into_owned()
}

fn normalize_prefix(path: &str) -> String {
    let path_object = Path::new(path);
    let extension = path_object
        .extension()
        .and_then(|extension| extension.to_str())
        .map(|extension| format!(".{}", extension.to_ascii_lowercase()));
    if let Some(extension) = extension {
        if FASTA_EXTENSIONS.contains(&extension.as_str()) {
            return path_object
                .with_extension("")
                .to_string_lossy()
                .into_owned();
        }
    }
    path.to_string()
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Merge and Split page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let merge_input_list_textview = widget::<gtk::TextView>(builder, "merge_input_list_textview")?;
    let merge_list_browse_btn = widget::<gtk::Button>(builder, "merge_list_browse_btn")?;
    let merge_output_entry = widget::<gtk::Entry>(builder, "merge_output_entry")?;
    let merge_output_browse_btn = widget::<gtk::Button>(builder, "merge_output_browse_btn")?;
    let merge_run_button = widget::<gtk::Button>(builder, "merge_run_button")?;
    let merge_progress_bar = widget::<gtk::ProgressBar>(builder, "merge_progress_bar")?;

    let split_input_entry = widget::<gtk::Entry>(builder, "split_input_entry")?;
    let split_input_browse_btn = widget::<gtk::Button>(builder, "split_input_browse_btn")?;
    let split_prefix_entry = widget::<gtk::Entry>(builder, "split_prefix_entry")?;
    let split_prefix_browse_btn = widget::<gtk::Button>(builder, "split_prefix_browse_btn")?;
    let split_count_entry = widget::<gtk::Entry>(builder, "split_count_entry")?;
    let split_mode_dropdown = widget::<gtk::DropDown>(builder, "split_mode_dropdown")?;
    let split_run_button = widget::<gtk::Button>(builder, "split_run_button")?;
    let split_progress_bar = widget::<gtk::ProgressBar>(builder, "split_progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_merge_list_chooser(&merge_list_browse_btn, &merge_input_list_textview, window);
    bind_save_chooser(
        &merge_output_browse_btn,
        &merge_output_entry,
        window,
        "Save Merged Fasta File",
    );
    bind_open_chooser(
        &split_input_browse_btn,
        &split_input_entry,
        window,
        "Select Input Fasta File",
    );
    bind_split_prefix_chooser(&split_prefix_browse_btn, &split_prefix_entry, window);

    attach_merge_list_drop(&merge_input_list_textview);
    attach_merge_output_drop(&merge_output_entry, &merge_input_list_textview);
    attach_split_input_drop(&split_input_entry);
    attach_split_prefix_drop(&split_prefix_entry, &split_input_entry);

    let merge_state = RunState::new(merge_run_button.clone(), merge_progress_bar);
    let split_state = RunState::new(split_run_button.clone(), split_progress_bar);
    let page_busy = Rc::new(Cell::new(false));

    {
        let merge_input_list_for_run = merge_input_list_textview.clone();
        let merge_output_entry_for_run = merge_output_entry.clone();
        let merge_state = merge_state.clone();
        let page_busy_for_merge = page_busy.clone();
        let page_busy_for_merge_done = page_busy.clone();
        let split_run_button_for_merge_disable = split_run_button.clone();
        let split_run_button_for_merge_done = split_run_button.clone();
        let log_for_merge = log_textview.clone();
        let log_for_merge_done = log_textview.clone();
        let result_for_merge = result_textview.clone();

        merge_run_button.connect_clicked(move |_| {
            let list_text = read_text(&merge_input_list_for_run);
            let (paths, invalid) = parse_merge_list(&list_text);
            if !invalid.is_empty() {
                for (line, path) in invalid {
                    append_log(
                        &log_for_merge,
                        &format!("[Merge] Error: line {line} is not a file: {path}"),
                    );
                }
                return;
            }
            if paths.is_empty() {
                append_log(
                    &log_for_merge,
                    "Error: Input fasta file list is empty (one file path per line).",
                );
                return;
            }

            let mut output_path = merge_output_entry_for_run.text().trim().to_string();
            if !output_path.is_empty() && Path::new(&output_path).is_dir() {
                output_path =
                    merge_directory_output(paths.first().map(String::as_str), &output_path);
                merge_output_entry_for_run.set_text(&output_path);
            }
            if !output_path.is_empty() {
                let absolute = python_abspath(Path::new(&output_path));
                let out_dir = absolute
                    .parent()
                    .map(Path::to_path_buf)
                    .unwrap_or_else(|| absolute.clone());
                if !out_dir.is_dir() {
                    append_log(
                        &log_for_merge,
                        &format!(
                            "Error: Output directory does not exist: {}",
                            out_dir.display()
                        ),
                    );
                    return;
                }
            }
            if page_busy_for_merge.replace(true) {
                return;
            }
            split_run_button_for_merge_disable.set_sensitive(false);
            let destination = if output_path.is_empty() {
                " (Result only)".to_string()
            } else {
                format!(" -> {output_path}")
            };
            append_log(
                &log_for_merge,
                &format!("[Merge] Starting: {} file(s){destination}", paths.len()),
            );

            let output_for_worker = if output_path.is_empty() {
                None
            } else {
                Some(PathBuf::from(&output_path))
            };
            let log_for_done = log_for_merge_done.clone();
            let result_for_done = result_for_merge.clone();
            let page_busy_for_done = page_busy_for_merge_done.clone();
            let split_run_button_for_done = split_run_button_for_merge_done.clone();
            merge_state.run(
                move || merge_records(&paths, output_for_worker.as_deref()),
                move |outcome| {
                    page_busy_for_done.set(false);
                    split_run_button_for_done.set_sensitive(true);
                    match outcome {
                        Ok(outcome) => {
                            append_log(&log_for_done, &outcome.summary);
                            set_result(&result_for_done, &outcome.result);
                        }
                        Err(error) => {
                            append_log(&log_for_done, &format!("[Merge] Error: {error}"));
                        }
                    }
                },
            );
        });
    }

    {
        let split_input_entry_for_run = split_input_entry.clone();
        let split_prefix_entry_for_run = split_prefix_entry.clone();
        let split_count_entry_for_run = split_count_entry.clone();
        let split_mode_dropdown_for_run = split_mode_dropdown.clone();
        let merge_run_button_for_split_disable = merge_run_button.clone();
        let merge_run_button_for_split_done = merge_run_button.clone();
        let split_state = split_state.clone();
        let page_busy_for_split = page_busy.clone();
        let page_busy_for_split_done = page_busy.clone();
        let log_for_split = log_textview.clone();
        let log_for_split_done = log_textview.clone();
        let result_for_split = result_textview.clone();

        split_run_button.connect_clicked(move |_| {
            let input_path = split_input_entry_for_run.text().trim().to_string();
            if input_path.is_empty() || !Path::new(&input_path).is_file() {
                append_log(
                    &log_for_split,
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

            let mut prefix = split_prefix_entry_for_run.text().trim().to_string();
            if prefix.is_empty() {
                append_log(
                    &log_for_split,
                    "Error: Output Fasta File Prefix is required.",
                );
                return;
            }
            if Path::new(&prefix).is_dir() {
                prefix = split_directory_prefix(Some(&input_path), &prefix);
                split_prefix_entry_for_run.set_text(&prefix);
            }
            let absolute = python_abspath(Path::new(&prefix));
            let out_dir = absolute
                .parent()
                .map(Path::to_path_buf)
                .unwrap_or_else(|| absolute.clone());
            if !out_dir.is_dir() {
                append_log(
                    &log_for_split,
                    &format!(
                        "Error: Output directory does not exist: {}",
                        out_dir.display()
                    ),
                );
                return;
            }

            let mode = SplitMode::from_index(split_mode_dropdown_for_run.selected());
            let raw_count = split_count_entry_for_run.text().trim().to_string();
            let value = match parse_split_value(mode, &raw_count) {
                Ok(value) => value,
                Err(error) => {
                    append_log(&log_for_split, &error);
                    return;
                }
            };
            if page_busy_for_split.replace(true) {
                return;
            }
            merge_run_button_for_split_disable.set_sensitive(false);
            append_log(
                &log_for_split,
                &format!(
                    "[Split] Starting: {input_path} | mode={}, value={raw_count}, prefix={}",
                    mode.name(),
                    python_repr(&prefix)
                ),
            );

            let input_for_worker = PathBuf::from(&input_path);
            let prefix_for_worker = prefix.clone();
            let log_for_done = log_for_split_done.clone();
            let result_for_done = result_for_split.clone();
            let page_busy_for_done = page_busy_for_split_done.clone();
            let merge_run_button_for_done = merge_run_button_for_split_done.clone();
            split_state.run(
                move || split_records(&input_for_worker, &prefix_for_worker, mode, value),
                move |outcome| {
                    page_busy_for_done.set(false);
                    merge_run_button_for_done.set_sensitive(true);
                    match outcome {
                        Ok(outcome) => {
                            append_log(&log_for_done, &outcome.summary);
                            set_result(&result_for_done, &outcome.result);
                        }
                        Err(error) => {
                            append_log(&log_for_done, &format!("[Split] Error: {error}"));
                        }
                    }
                },
            );
        });
    }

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

fn append_merge_paths(view: &gtk::TextView, paths: &[String]) {
    let current = read_text(view);
    let mut lines: Vec<String> = py_splitlines(&current)
        .into_iter()
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .map(str::to_string)
        .collect();
    for path in paths {
        if !lines.contains(path) {
            lines.push(path.clone());
        }
    }
    let text = if lines.is_empty() {
        String::new()
    } else {
        format!("{}\n", lines.join("\n"))
    };
    view.buffer().set_text(&text);
}

fn bind_merge_list_chooser(button: &gtk::Button, text_view: &gtk::TextView, window: &gtk::Window) {
    let text_view = text_view.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = super::file_chooser::create_dialog("Select Fasta Files");
        let text_view = text_view.clone();
        dialog.open_multiple(Some(&window), None::<&gio::Cancellable>, move |result| {
            let Ok(files) = result else {
                return;
            };
            let paths: Vec<String> = (0..files.n_items())
                .filter_map(|index| files.item(index))
                .filter_map(|object| object.downcast::<gio::File>().ok())
                .filter_map(|file| file.path())
                .map(|path| path.to_string_lossy().into_owned())
                .collect();
            if !paths.is_empty() {
                append_merge_paths(&text_view, &paths);
            }
        });
    });
}

fn bind_open_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    title: &'static str,
) {
    super::file_chooser::bind_entry_chooser(
        button,
        entry,
        window,
        super::file_chooser::ChooserMode::Open,
        title,
    );
}

fn bind_save_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    title: &'static str,
) {
    super::file_chooser::bind_entry_chooser(
        button,
        entry,
        window,
        super::file_chooser::ChooserMode::Save,
        title,
    );
}

fn bind_split_prefix_chooser(button: &gtk::Button, entry: &gtk::Entry, window: &gtk::Window) {
    let entry = entry.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = super::file_chooser::create_dialog("Set Output Fasta File Prefix");
        let entry = entry.clone();
        dialog.save(Some(&window), None::<&gio::Cancellable>, move |result| {
            if let Ok(file) = result {
                if let Some(path) = file.path() {
                    entry.set_text(&normalize_prefix(&path.to_string_lossy()));
                }
            }
        });
    });
}

fn attach_merge_list_drop(view: &gtk::TextView) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_view = view.clone();
    target.connect_drop(move |_target, value, _x, _y| {
        let Ok(file_list) = value.get::<gtk::gdk::FileList>() else {
            return false;
        };
        let paths: Vec<String> = file_list
            .files()
            .into_iter()
            .filter_map(|file| file.path())
            .filter(|path| path.is_file())
            .map(|path| path.to_string_lossy().into_owned())
            .collect();
        if paths.is_empty() {
            return false;
        }
        append_merge_paths(&drop_view, &paths);
        true
    });
    view.add_controller(target);
}

fn attach_merge_output_drop(entry: &gtk::Entry, list_view: &gtk::TextView) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_entry = entry.clone();
    let list_view = list_view.clone();
    target.connect_drop(move |_target, value, _x, _y| {
        let Ok(file_list) = value.get::<gtk::gdk::FileList>() else {
            return false;
        };
        let Some(path) = file_list
            .files()
            .into_iter()
            .next()
            .and_then(|file| file.path())
        else {
            return false;
        };
        if path.is_dir() {
            let list_text = read_text(&list_view);
            let first_input = first_merge_path(&list_text);
            let output = merge_directory_output(first_input.as_deref(), &path.to_string_lossy());
            drop_entry.set_text(&output);
        } else {
            drop_entry.set_text(&path.to_string_lossy());
        }
        true
    });
    entry.add_controller(target);
}

fn attach_split_input_drop(entry: &gtk::Entry) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_entry = entry.clone();
    target.connect_drop(move |_target, value, _x, _y| {
        let Ok(file_list) = value.get::<gtk::gdk::FileList>() else {
            return false;
        };
        let Some(path) = file_list
            .files()
            .into_iter()
            .next()
            .and_then(|file| file.path())
        else {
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

fn attach_split_prefix_drop(entry: &gtk::Entry, input_entry: &gtk::Entry) {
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
        let Some(path) = file_list
            .files()
            .into_iter()
            .next()
            .and_then(|file| file.path())
        else {
            return false;
        };
        if path.is_dir() {
            let input_path = input_entry.text().trim().to_string();
            let prefix = split_directory_prefix(
                if input_path.is_empty() {
                    None
                } else {
                    Some(&input_path)
                },
                &path.to_string_lossy(),
            );
            drop_entry.set_text(&prefix);
        } else {
            drop_entry.set_text(&normalize_prefix(&path.to_string_lossy()));
        }
        true
    });
    entry.add_controller(target);
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-merge-split-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    #[test]
    fn merge_list_and_directory_paths_match_python() {
        let root = temp_path("list");
        std::fs::create_dir_all(&root).unwrap();
        let first = root.join("first.fa");
        let second = root.join("second.fa");
        std::fs::write(&first, ">A\nAC\n").unwrap();
        std::fs::write(&second, ">B\nGT\n").unwrap();
        let missing = root.join("missing.fa");
        let text = format!(
            "# comment\n\n{}\n{}\n{}\n",
            first.display(),
            second.display(),
            missing.display()
        );
        let (paths, invalid) = parse_merge_list(&text);
        assert_eq!(
            paths,
            vec![
                first.to_string_lossy().into_owned(),
                second.to_string_lossy().into_owned()
            ]
        );
        assert_eq!(invalid, vec![(5, missing.to_string_lossy().into_owned())]);
        assert_eq!(
            first_merge_path(&text),
            Some(first.to_string_lossy().into_owned())
        );
        assert_eq!(first_merge_path("# comment\nmissing\n"), None);

        let directory = root.to_string_lossy();
        assert_eq!(
            merge_directory_output(Some("/tmp/in/sample.fa"), &directory),
            root.join("sample_merged.fasta").to_string_lossy()
        );
        assert_eq!(
            merge_directory_output(None, &directory),
            root.join("merged.fasta").to_string_lossy()
        );
        assert_eq!(
            split_directory_prefix(Some("/tmp/in/sample.fa"), &directory),
            root.join("sample_split").to_string_lossy()
        );
        assert_eq!(
            split_directory_prefix(None, &directory),
            root.join("split").to_string_lossy()
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn prefix_normalization_matches_python() {
        assert_eq!(normalize_prefix("/tmp/prefix"), "/tmp/prefix");
        assert_eq!(normalize_prefix("/tmp/prefix.fa"), "/tmp/prefix");
        assert_eq!(normalize_prefix("/tmp/prefix.FASTA"), "/tmp/prefix");
        assert_eq!(normalize_prefix("/tmp/prefix.fna"), "/tmp/prefix");
        assert_eq!(normalize_prefix("/tmp/prefix.fas"), "/tmp/prefix");
        assert_eq!(normalize_prefix("/tmp/prefix.txt"), "/tmp/prefix.txt");
        assert_eq!(normalize_prefix("/tmp/prefix.fa.gz"), "/tmp/prefix.fa.gz");
        assert_eq!(normalize_prefix("/tmp/.fasta"), "/tmp/.fasta");
    }

    #[test]
    fn merge_outputs_and_logs_match_python() {
        let root = temp_path("merge");
        std::fs::create_dir_all(&root).unwrap();
        let first = root.join("a.fa");
        let second = root.join("b.fa");
        let empty = root.join("empty.fa");
        let output = root.join("merged.fa");
        std::fs::write(&first, ">A desc\nAC GT\n>B\nTTTT\n").unwrap();
        std::fs::write(&second, ">C\nGG\n").unwrap();
        std::fs::write(&empty, "").unwrap();
        let paths = vec![
            first.to_string_lossy().into_owned(),
            second.to_string_lossy().into_owned(),
            empty.to_string_lossy().into_owned(),
        ];
        let outcome = merge_records(&paths, Some(&output)).unwrap();
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            ">A desc\nACGT\n>B\nTTTT\n>C\nGG\n"
        );
        assert_eq!(outcome.result, ">A desc\nACGT\n>B\nTTTT\n>C\nGG\n");
        assert_eq!(
            outcome.summary,
            format!(
                "[Merge] Finished: merged 3 file(s), 3 record(s).\n[Merge] Warning: 1 input file(s) contained no FASTA records.\n[Merge] Output written to: {}",
                output.display()
            )
        );

        let result_only = merge_records(&paths, None).unwrap();
        assert_eq!(
            result_only.summary,
            "[Merge] Finished: merged 3 file(s), 3 record(s).\n[Merge] Warning: 1 input file(s) contained no FASTA records."
        );

        let error = merge_records(&[empty.to_string_lossy().into_owned()], None).unwrap_err();
        assert_eq!(error, "No FASTA records found in the input file(s).");

        let same_path = root.join("same.fa");
        std::fs::write(&same_path, ">A\nAC\n").unwrap();
        let same_paths = vec![
            first.to_string_lossy().into_owned(),
            same_path.to_string_lossy().into_owned(),
        ];
        let outcome = merge_records(&same_paths, Some(&same_path)).unwrap();
        assert_eq!(
            std::fs::read_to_string(&same_path).unwrap(),
            ">A desc\nACGT\n>B\nTTTT\n>A\nAC\n"
        );
        assert_eq!(outcome.result, ">A desc\nACGT\n>B\nTTTT\n>A\nAC\n");
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn split_value_parsing_matches_python() {
        assert_eq!(
            parse_split_value(SplitMode::RecordPerFile, " 2 ").unwrap(),
            SplitValue::Count(2.into())
        );
        assert_eq!(
            parse_split_value(SplitMode::NumberOfFiles, "+3").unwrap(),
            SplitValue::Count(3.into())
        );
        assert_eq!(
            parse_split_value(SplitMode::RecordPerFile, "1_0").unwrap(),
            SplitValue::Count(10.into())
        );
        let huge = "340282366920938463463374607431768211456";
        match parse_split_value(SplitMode::RecordPerFile, huge).unwrap() {
            SplitValue::Count(value) => assert_eq!(value.to_string(), huge),
            SplitValue::SizeKb(_) => panic!("expected a count"),
        }
        assert_eq!(
            parse_split_value(SplitMode::RecordPerFile, "0").unwrap_err(),
            "Error: Split into must be a positive integer, got '0'."
        );
        assert_eq!(
            parse_split_value(SplitMode::RecordPerFile, "1.5").unwrap_err(),
            "Error: Split into must be a positive integer, got '1.5'."
        );
        assert_eq!(
            parse_split_value(SplitMode::SizeKb, "0.5").unwrap(),
            SplitValue::SizeKb(0.5)
        );
        assert_eq!(
            parse_split_value(SplitMode::SizeKb, "1e3").unwrap(),
            SplitValue::SizeKb(1000.0)
        );
        assert_eq!(
            parse_split_value(SplitMode::SizeKb, "0").unwrap_err(),
            "Error: Split into must be a positive number (KB), got '0'."
        );
        assert_eq!(
            parse_split_value(SplitMode::SizeKb, "x").unwrap_err(),
            "Error: Split into must be a positive number (KB), got 'x'."
        );
        assert!(matches!(
            parse_split_value(SplitMode::SizeKb, "nan").unwrap(),
            SplitValue::SizeKb(value) if value.is_nan()
        ));
    }

    #[test]
    fn split_modes_match_python() {
        let root = temp_path("split");
        std::fs::create_dir_all(&root).unwrap();
        let source = root.join("split.fa");
        let text: String = (1..=5)
            .map(|index| format!(">S{index} desc\n{}\n", "ACGT".repeat((index % 3) + 1)))
            .collect();
        std::fs::write(&source, text).unwrap();

        let prefix = root.join("mode0").to_string_lossy().into_owned();
        let outcome = split_records(
            &source,
            &prefix,
            SplitMode::RecordPerFile,
            SplitValue::Count(2.into()),
        )
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(format!("{prefix}_1.fasta")).unwrap(),
            ">S1 desc\nACGTACGT\n>S2 desc\nACGTACGTACGT\n"
        );
        assert_eq!(
            std::fs::read_to_string(format!("{prefix}_2.fasta")).unwrap(),
            ">S3 desc\nACGT\n>S4 desc\nACGTACGT\n"
        );
        assert_eq!(
            std::fs::read_to_string(format!("{prefix}_3.fasta")).unwrap(),
            ">S5 desc\nACGTACGTACGT\n"
        );
        assert_eq!(
            outcome.result,
            format!(
                "Split mode: Record Per file\nInput: {}\nRecords split: 5\nFiles created: 3\n\n{prefix}_1.fasta: 2 record(s)\n{prefix}_2.fasta: 2 record(s)\n{prefix}_3.fasta: 1 record(s)\n",
                source.display()
            )
        );
        assert_eq!(
            outcome.summary,
            format!(
                "[Split] Finished: 5 record(s) -> 3 file(s).\n[Split] First file: {prefix}_1.fasta"
            )
        );

        let prefix = root.join("mode1").to_string_lossy().into_owned();
        let outcome = split_records(
            &source,
            &prefix,
            SplitMode::NumberOfFiles,
            SplitValue::Count(3.into()),
        )
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(format!("{prefix}_1.fasta")).unwrap(),
            ">S1 desc\nACGTACGT\n>S2 desc\nACGTACGTACGT\n"
        );
        assert_eq!(
            std::fs::read_to_string(format!("{prefix}_2.fasta")).unwrap(),
            ">S3 desc\nACGT\n>S4 desc\nACGTACGT\n"
        );
        assert_eq!(
            std::fs::read_to_string(format!("{prefix}_3.fasta")).unwrap(),
            ">S5 desc\nACGTACGTACGT\n"
        );
        assert!(outcome.result.contains("Split mode: Number of File\n"));
        assert!(outcome.result.contains("Files created: 3\n"));

        let size_source = root.join("size.fa");
        let size_text: String = (1..=3)
            .map(|index| format!(">seq{index}\n{}\n", "A".repeat(40)))
            .collect();
        std::fs::write(&size_source, size_text).unwrap();
        let prefix = root.join("mode2").to_string_lossy().into_owned();
        let outcome = split_records(
            &size_source,
            &prefix,
            SplitMode::SizeKb,
            SplitValue::SizeKb(100.0 / 1024.0),
        )
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(format!("{prefix}_1.fasta")).unwrap(),
            format!(">seq1\n{}\n>seq2\n{}\n", "A".repeat(40), "A".repeat(40))
        );
        assert_eq!(
            std::fs::read_to_string(format!("{prefix}_2.fasta")).unwrap(),
            format!(">seq3\n{}\n", "A".repeat(40))
        );
        assert!(outcome.result.contains("Split mode: Size(KB) per file\n"));
        assert!(outcome.result.contains("Files created: 2\n"));

        let error = split_records(
            &source,
            &root.join("too_many").to_string_lossy(),
            SplitMode::NumberOfFiles,
            SplitValue::Count(6.into()),
        )
        .unwrap_err();
        assert_eq!(
            error,
            "Number of files (6) exceeds number of sequences (5)."
        );
        let huge = "340282366920938463463374607431768211456";
        let huge_count = match parse_split_value(SplitMode::NumberOfFiles, huge).unwrap() {
            SplitValue::Count(value) => value,
            SplitValue::SizeKb(_) => panic!("expected a count"),
        };
        let error = split_records(
            &source,
            &root.join("huge").to_string_lossy(),
            SplitMode::NumberOfFiles,
            SplitValue::Count(huge_count),
        )
        .unwrap_err();
        assert_eq!(
            error,
            format!("Number of files ({huge}) exceeds number of sequences (5).")
        );

        let empty = root.join("empty.fa");
        std::fs::write(&empty, "").unwrap();
        let error = split_records(
            &empty,
            &root.join("empty").to_string_lossy(),
            SplitMode::NumberOfFiles,
            SplitValue::Count(2.into()),
        )
        .unwrap_err();
        assert_eq!(error, "No FASTA records found in input.");

        let error = split_records(
            &source,
            &root.join("nan").to_string_lossy(),
            SplitMode::SizeKb,
            SplitValue::SizeKb(f64::NAN),
        )
        .unwrap_err();
        assert_eq!(error, "cannot convert float NaN to integer");

        let same_source = root.join("same_1.fasta");
        std::fs::write(&same_source, ">A\nAC\n>B\nGT\n").unwrap();
        let same_prefix = root.join("same").to_string_lossy().into_owned();
        split_records(
            &same_source,
            &same_prefix,
            SplitMode::RecordPerFile,
            SplitValue::Count(10.into()),
        )
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(&same_source).unwrap(),
            ">A\nAC\n>B\nGT\n"
        );
        let _ = std::fs::remove_dir_all(root);
    }
}
