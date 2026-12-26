use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};
use std::sync::{OnceLock, mpsc};

use gtk::prelude::*;
use gtk::{gio, glib};
use regex::Regex;

use super::RunState;
use super::table_cast::py_splitlines;
use super::table_collapse::{CollapseOptions, table_collapse_text};

const PREFIX: &str = "[Merge]";

#[derive(Clone)]
pub struct MergeOptions {
    pub key_index: isize,
    pub separator: String,
    pub header: bool,
    pub comment_prefix: String,
    pub na_value: String,
    pub add_file_name_row: bool,
    pub append_merged_keys: bool,
    pub remove_key_columns: bool,
    pub append_only: bool,
    pub auto_collapse: bool,
}

impl Default for MergeOptions {
    fn default() -> Self {
        Self {
            key_index: 0,
            separator: "tab".to_string(),
            header: true,
            comment_prefix: "#".to_string(),
            na_value: String::new(),
            add_file_name_row: true,
            append_merged_keys: true,
            remove_key_columns: true,
            append_only: false,
            auto_collapse: true,
        }
    }
}

#[derive(Clone, Copy)]
enum MergeSeparator {
    Tab,
    Comma,
    Space,
}

impl MergeSeparator {
    fn from_name(name: &str) -> Result<Self, String> {
        match name {
            "tab" => Ok(Self::Tab),
            "comma" => Ok(Self::Comma),
            "space" => Ok(Self::Space),
            _ => Err(format!("Unknown separator: {name}")),
        }
    }

    fn literal(self) -> &'static str {
        match self {
            Self::Tab => "\t",
            Self::Comma => ",",
            Self::Space => r"\s+",
        }
    }

    fn collapse_pattern(self) -> &'static str {
        match self {
            Self::Tab => r"\t",
            Self::Comma => ",",
            Self::Space => r"\\s\+",
        }
    }

    fn split(self, line: &str, keep_trailing: bool) -> Vec<String> {
        let mut parts: Vec<String> = match self {
            Self::Tab => line.split('\t').map(str::to_string).collect(),
            Self::Comma => line.split(',').map(str::to_string).collect(),
            Self::Space => whitespace_regex().split(line).map(str::to_string).collect(),
        };
        if !keep_trailing {
            while parts.last().is_some_and(|part| part.is_empty()) {
                parts.pop();
            }
        }
        parts
    }
}

fn whitespace_regex() -> &'static Regex {
    static PATTERN: OnceLock<Regex> = OnceLock::new();
    PATTERN.get_or_init(|| Regex::new(r"\s+").expect("whitespace separator must compile"))
}

fn basename(path: &Path) -> String {
    path.file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .unwrap_or_default()
}

fn read_file_text(path: &Path) -> Result<String, String> {
    let bytes =
        std::fs::read(path).map_err(|error| format!("Cannot read {}: {error}", path.display()))?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

fn strip_key(
    separator: MergeSeparator,
    line: &str,
    key_index: usize,
    keep_trailing: bool,
) -> String {
    let columns = separator.split(line, keep_trailing);
    if key_index >= columns.len() {
        return line.to_string();
    }
    let kept: Vec<&str> = columns
        .iter()
        .enumerate()
        .filter(|(index, _value)| *index != key_index)
        .map(|(_index, value)| value.as_str())
        .collect();
    kept.join(separator.literal())
}

pub fn table_merge<F>(
    files: &[PathBuf],
    out_path: Option<&Path>,
    options: &MergeOptions,
    log: &mut F,
) -> Result<String, String>
where
    F: FnMut(&str),
{
    if files.is_empty() {
        return Err("Select at least one table to merge.".to_string());
    }
    let mut unique: Vec<PathBuf> = Vec::new();
    for path in files {
        if !unique.contains(path) {
            unique.push(path.clone());
        }
    }
    let files = unique;
    for path in &files {
        if !path.is_file() {
            return Err(format!("Table not found: {}", path.display()));
        }
    }
    let separator = MergeSeparator::from_name(&options.separator)?;
    if options.key_index < 0 {
        return Err("The key column index must not be negative.".to_string());
    }
    let key_index = options.key_index as usize;

    let mut headers: HashMap<PathBuf, String> = HashMap::new();
    let mut column_counts: HashMap<PathBuf, usize> = HashMap::new();
    let mut merged: Vec<(String, HashMap<PathBuf, String>)> = Vec::new();
    let mut merged_positions: HashMap<String, usize> = HashMap::new();
    let first_file = files[0].clone();

    for path in &files {
        let text = read_file_text(path)?;
        let mut lines: Vec<String> = py_splitlines(&text)
            .into_iter()
            .map(str::to_string)
            .collect();
        let mut seen: HashSet<String> = HashSet::new();
        let mut duplicate = false;
        let mut max_columns = 0usize;
        for line in &lines {
            if line.starts_with(&options.comment_prefix) {
                continue;
            }
            let columns = separator.split(line, true);
            if key_index >= columns.len() {
                return Err(format!(
                    "Values in key column {key_index} are missing in {}.",
                    basename(path)
                ));
            }
            if !seen.insert(columns[key_index].clone()) {
                duplicate = true;
            }
            max_columns = max_columns.max(columns.len());
        }
        if duplicate {
            if !options.auto_collapse {
                return Err(format!(
                    "Duplicate keys are not unique in {}; enable auto-collapse.",
                    basename(path)
                ));
            }
            let collapse_options = CollapseOptions {
                key_index,
                separator: separator.collapse_pattern().to_string(),
                header: options.header,
                comment_prefix: options.comment_prefix.clone(),
                na_value: options.na_value.clone(),
                remove_empty: true,
                remove_duplicate: true,
                only_retain_first: false,
            };
            let mut ignore = |_message: &str| {};
            let collapsed_text = table_collapse_text(&text, &collapse_options, &mut ignore)?;
            lines = py_splitlines(&collapsed_text)
                .into_iter()
                .map(str::to_string)
                .collect();
            max_columns = 0;
            for line in &lines {
                max_columns = max_columns.max(separator.split(line, true).len());
            }
            log(&format!(
                "{PREFIX} Collapsed duplicate keys in {}",
                basename(path)
            ));
        }
        column_counts.insert(path.clone(), max_columns);

        let mut data_start = 0usize;
        if options.header {
            for (index, line) in lines.iter().enumerate() {
                if line.starts_with(&options.comment_prefix) {
                    continue;
                }
                let mut header_line = line.clone();
                let mut count = separator.split(&header_line, true).len();
                while count < max_columns {
                    header_line.push_str(separator.literal());
                    count += 1;
                }
                headers.insert(path.clone(), header_line);
                data_start = index + 1;
                break;
            }
        }

        for line in &lines[data_start..] {
            if line.starts_with(&options.comment_prefix) {
                continue;
            }
            let columns = separator.split(line, true);
            let mut padded = line.clone();
            for _missing in columns.len()..max_columns {
                padded.push_str(separator.literal());
            }
            let columns = separator.split(&padded, true);
            if key_index >= columns.len() {
                continue;
            }
            let key = columns[key_index].clone();
            let position = merged_positions.get(&key).copied().unwrap_or_else(|| {
                let index = merged.len();
                merged.push((key.clone(), HashMap::new()));
                merged_positions.insert(key.clone(), index);
                index
            });
            merged[position].1.insert(path.clone(), padded);
        }
    }

    let missing_cells = |path: &Path| {
        let count = column_counts
            .get(path)
            .copied()
            .unwrap_or(0)
            .saturating_sub(usize::from(options.remove_key_columns));
        (0..count).map(|_| options.na_value.clone())
    };

    let mut output: Vec<String> = Vec::new();
    if options.add_file_name_row {
        let mut cells: Vec<String> = Vec::new();
        for path in &files {
            let mut index = 0usize;
            for column in 0..column_counts.get(path).copied().unwrap_or(0) {
                if !options.remove_key_columns || column != key_index {
                    cells.push(format!("{}.V{index}", basename(path)));
                }
                index += 1;
            }
        }
        let mut row = cells.join(separator.literal());
        if options.append_merged_keys {
            row = format!("MergedKey{}{row}", separator.literal());
        }
        output.push(row);
    }
    if !headers.is_empty() {
        let mut cells: Vec<String> = Vec::new();
        for path in &files {
            if let Some(header) = headers.get(path) {
                if options.remove_key_columns {
                    cells.push(strip_key(separator, header, key_index, false));
                } else {
                    cells.push(header.clone());
                }
            } else {
                cells.extend(missing_cells(path));
            }
        }
        let mut row = cells.join(separator.literal());
        if options.append_merged_keys {
            row = format!("MergedKey{}{row}", separator.literal());
        }
        output.push(row);
    }
    for (key, per_file) in &merged {
        if options.append_only && !per_file.contains_key(&first_file) {
            continue;
        }
        let mut cells: Vec<String> = Vec::new();
        for path in &files {
            if let Some(line) = per_file.get(path) {
                if options.remove_key_columns {
                    cells.push(strip_key(separator, line, key_index, true));
                } else {
                    cells.push(line.clone());
                }
            } else {
                cells.extend(missing_cells(path));
            }
        }
        let mut row = cells.join(separator.literal());
        if options.append_merged_keys {
            row = format!("{key}{}{row}", separator.literal());
        }
        output.push(row);
    }

    let result: String = output.iter().map(|line| format!("{line}\n")).collect();
    if let Some(out_path) = out_path {
        std::fs::write(out_path, result.as_bytes()).map_err(|error| error.to_string())?;
        log(&format!("{PREFIX} Wrote {}", out_path.display()));
    }
    Ok(result)
}

fn resolve_output_path(files: &[PathBuf], output_text: &str) -> String {
    let trimmed = output_text.trim();
    if trimmed.is_empty() || Path::new(trimmed).is_dir() {
        let directory = if !trimmed.is_empty() {
            trimmed.to_string()
        } else {
            let parent = files[0].parent().unwrap_or_else(|| Path::new(""));
            let parent_text = parent.to_string_lossy();
            if parent_text.is_empty() {
                ".".to_string()
            } else {
                parent_text.into_owned()
            }
        };
        return Path::new(&directory)
            .join("MergedTable.tsv")
            .to_string_lossy()
            .into_owned();
    }
    trimmed.to_string()
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Table Merge page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let files_textview = widget::<gtk::TextView>(builder, "files_textview")?;
    let add_files_btn = widget::<gtk::Button>(builder, "add_files_btn")?;
    let key_spin = widget::<gtk::SpinButton>(builder, "key_spin")?;
    let sep_dropdown = widget::<gtk::DropDown>(builder, "sep_dropdown")?;
    let header_check = widget::<gtk::CheckButton>(builder, "header_check")?;
    let comment_entry = widget::<gtk::Entry>(builder, "comment_entry")?;
    let na_entry = widget::<gtk::Entry>(builder, "na_entry")?;
    let filename_check = widget::<gtk::CheckButton>(builder, "filename_check")?;
    let mergekey_check = widget::<gtk::CheckButton>(builder, "mergekey_check")?;
    let rmkey_check = widget::<gtk::CheckButton>(builder, "rmkey_check")?;
    let appendonly_check = widget::<gtk::CheckButton>(builder, "appendonly_check")?;
    let collapse_check = widget::<gtk::CheckButton>(builder, "collapse_check")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    add_drop_target(&files_textview);
    bind_add_files(&add_files_btn, &files_textview, window);
    bind_save_file_chooser(&output_btn, &output_entry, window);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let files: Vec<String> = py_splitlines(&read_text(&files_textview))
            .into_iter()
            .map(str::trim)
            .filter(|line| !line.is_empty())
            .map(str::to_string)
            .collect();
        if files.is_empty() {
            append_log(&log_textview, &format!("{PREFIX} Error: add at least one table."));
            return;
        }
        if let Some(missing) = files.iter().find(|path| !Path::new(path).is_file()) {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: file not found: {missing}"),
            );
            return;
        }
        let paths: Vec<PathBuf> = files.iter().map(PathBuf::from).collect();
        let out_path = resolve_output_path(&paths, &output_entry.text());
        let separator = match sep_dropdown.selected() {
            0 => "tab",
            1 => "comma",
            2 => "space",
            _ => "tab",
        }
        .to_string();
        let separator_summary = separator.clone();
        let options = MergeOptions {
            key_index: key_spin.value() as isize,
            separator,
            header: header_check.is_active(),
            comment_prefix: comment_entry.text().to_string(),
            na_value: na_entry.text().to_string(),
            add_file_name_row: filename_check.is_active(),
            append_merged_keys: mergekey_check.is_active(),
            remove_key_columns: rmkey_check.is_active(),
            append_only: appendonly_check.is_active(),
            auto_collapse: collapse_check.is_active(),
        };
        let file_count = paths.len();
        append_log(
            &log_textview,
            &format!("{PREFIX} Merging {file_count} table(s) ..."),
        );

        let out_for_worker = PathBuf::from(&out_path);
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        let key_spin_for_done = key_spin.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                table_merge(&paths, Some(&out_for_worker), &options, &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(_result) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Table Merge\nTables: {file_count}\nKey column: {}\nSeparator: {separator_summary}\nOutput: {out_path}\n",
                            key_spin_for_done.value() as isize
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Table Merge\n\nError:\n{error}\n"),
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

fn read_text(view: &gtk::TextView) -> String {
    let buffer = view.buffer();
    buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string()
}

fn append_paths(view: &gtk::TextView, paths: &[String]) {
    let existing = read_text(view);
    let mut lines: Vec<String> = py_splitlines(&existing)
        .into_iter()
        .filter(|line| !line.is_empty())
        .map(str::to_string)
        .collect();
    for path in paths {
        if !lines.contains(path) {
            lines.push(path.clone());
        }
    }
    view.buffer().set_text(&lines.join("\n"));
}

fn bind_add_files(button: &gtk::Button, text_view: &gtk::TextView, window: &gtk::Window) {
    let text_view = text_view.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title("Select Tables to Merge");
        dialog.set_modal(true);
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
                append_paths(&text_view, &paths);
            }
        });
    });
}

fn add_drop_target(view: &gtk::TextView) {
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
            .map(|path| path.to_string_lossy().into_owned())
            .collect();
        append_paths(&drop_view, &paths);
        true
    });
    view.add_controller(target);
}

fn bind_save_file_chooser(button: &gtk::Button, entry: &gtk::Entry, window: &gtk::Window) {
    let entry = entry.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title("Save Merged Table");
        dialog.set_modal(true);
        let entry = entry.clone();
        dialog.save(Some(&window), None::<&gio::Cancellable>, move |result| {
            if let Ok(file) = result {
                if let Some(path) = file.path() {
                    entry.set_text(&path.to_string_lossy());
                }
            }
        });
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-merge-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn write(name: &str, text: &str) -> PathBuf {
        let directory = temp_path("dir");
        std::fs::create_dir_all(&directory).unwrap();
        let path = directory.join(name);
        std::fs::write(&path, text).unwrap();
        path
    }

    fn cleanup(path: &Path) {
        let _ = std::fs::remove_file(path);
        if let Some(parent) = path.parent() {
            if parent
                .file_name()
                .is_some_and(|name| name.to_string_lossy().starts_with("gntools-rs-merge-"))
            {
                let _ = std::fs::remove_dir(parent);
            }
        }
    }

    fn run(
        files: &[PathBuf],
        options: MergeOptions,
    ) -> (Result<String, String>, Vec<String>, PathBuf) {
        let output = temp_path("out.tsv");
        let mut logs = Vec::new();
        let result = table_merge(files, Some(&output), &options, &mut |message| {
            logs.push(message.to_string())
        });
        (result, logs, output)
    }

    #[test]
    fn merge_basic_and_name_row_match_python() {
        let a = write("a.tsv", "Key\tA1\tA2\nK1\t1\t2\nK2\t3\t4\nK4\t9\t9\n");
        let b = write("b.tsv", "Key\tB1\nK1\t5\nK3\t6\n");
        let (result, logs, output_path) = run(&[a.clone(), b.clone()], MergeOptions::default());
        let expected = "MergedKey\ta.tsv.V1\ta.tsv.V2\tb.tsv.V1\nMergedKey\tA1\tA2\tB1\nK1\t1\t2\t5\nK2\t3\t4\t\nK4\t9\t9\t\nK3\t\t\t6\n";
        assert_eq!(result.unwrap(), expected);
        assert_eq!(std::fs::read_to_string(&output_path).unwrap(), expected);
        assert_eq!(
            logs,
            vec![format!("[Merge] Wrote {}", output_path.display())]
        );
        cleanup(&output_path);
        cleanup(&a);
        cleanup(&b);
    }

    #[test]
    fn merge_options_match_python() {
        let a = write("a.tsv", "Key\tA1\tA2\nK1\t1\t2\nK2\t3\t4\nK4\t9\t9\n");
        let b = write("b.tsv", "Key\tB1\nK1\t5\nK3\t6\n");
        let files = [a.clone(), b.clone()];
        let cases: Vec<(MergeOptions, &str)> = vec![
            (
                MergeOptions {
                    add_file_name_row: false,
                    ..MergeOptions::default()
                },
                "MergedKey\tA1\tA2\tB1\nK1\t1\t2\t5\nK2\t3\t4\t\nK4\t9\t9\t\nK3\t\t\t6\n",
            ),
            (
                MergeOptions {
                    append_merged_keys: false,
                    ..MergeOptions::default()
                },
                "a.tsv.V1\ta.tsv.V2\tb.tsv.V1\nA1\tA2\tB1\n1\t2\t5\n3\t4\t\n9\t9\t\n\t\t6\n",
            ),
            (
                MergeOptions {
                    remove_key_columns: false,
                    ..MergeOptions::default()
                },
                "MergedKey\ta.tsv.V0\ta.tsv.V1\ta.tsv.V2\tb.tsv.V0\tb.tsv.V1\nMergedKey\tKey\tA1\tA2\tKey\tB1\nK1\tK1\t1\t2\tK1\t5\nK2\tK2\t3\t4\t\t\nK4\tK4\t9\t9\t\t\nK3\t\t\t\tK3\t6\n",
            ),
            (
                MergeOptions {
                    append_only: true,
                    ..MergeOptions::default()
                },
                "MergedKey\ta.tsv.V1\ta.tsv.V2\tb.tsv.V1\nMergedKey\tA1\tA2\tB1\nK1\t1\t2\t5\nK2\t3\t4\t\nK4\t9\t9\t\n",
            ),
            (
                MergeOptions {
                    header: false,
                    ..MergeOptions::default()
                },
                "MergedKey\ta.tsv.V1\ta.tsv.V2\tb.tsv.V1\nKey\tA1\tA2\tB1\nK1\t1\t2\t5\nK2\t3\t4\t\nK4\t9\t9\t\nK3\t\t\t6\n",
            ),
            (
                MergeOptions {
                    na_value: "X".to_string(),
                    ..MergeOptions::default()
                },
                "MergedKey\ta.tsv.V1\ta.tsv.V2\tb.tsv.V1\nMergedKey\tA1\tA2\tB1\nK1\t1\t2\t5\nK2\t3\t4\tX\nK4\t9\t9\tX\nK3\tX\tX\t6\n",
            ),
            (
                MergeOptions {
                    comment_prefix: "//".to_string(),
                    ..MergeOptions::default()
                },
                "MergedKey\ta.tsv.V1\ta.tsv.V2\tb.tsv.V1\nMergedKey\tA1\tA2\tB1\nK1\t1\t2\t5\nK2\t3\t4\t\nK4\t9\t9\t\nK3\t\t\t6\n",
            ),
            (
                MergeOptions {
                    separator: "comma".to_string(),
                    ..MergeOptions::default()
                },
                "MergedKey,\nMergedKey,,\nK1\t1\t2,\nK2\t3\t4,\nK4\t9\t9,\nK1\t5,\nK3\t6,\n",
            ),
            (
                MergeOptions {
                    separator: "space".to_string(),
                    ..MergeOptions::default()
                },
                "MergedKey\\s+a.tsv.V1\\s+a.tsv.V2\\s+b.tsv.V1\nMergedKey\\s+A1\\s+A2\\s+B1\nK1\\s+1\\s+2\\s+5\nK2\\s+3\\s+4\\s+\nK4\\s+9\\s+9\\s+\nK3\\s+\\s+\\s+6\n",
            ),
        ];
        for (options, expected) in cases {
            let (result, logs, output_path) = run(&files, options);
            assert_eq!(result.unwrap(), expected);
            assert_eq!(std::fs::read_to_string(&output_path).unwrap(), expected);
            assert_eq!(
                logs,
                vec![format!("[Merge] Wrote {}", output_path.display())]
            );
            cleanup(&output_path);
        }
        cleanup(&a);
        cleanup(&b);
    }

    #[test]
    fn merge_auto_collapse_and_file_deduplication_match_python() {
        let a = write("a.tsv", "Key\tA1\tA2\nK1\t1\t2\nK2\t3\t4\nK4\t9\t9\n");
        let b = write("b.tsv", "Key\tB1\nK1\t5\nK3\t6\n");
        let c = write("c.tsv", "Key\tC1\tC2\nK2\t7\t8\nK3\t10\t11\n");
        let d = write("d.tsv", "Key\tV1\tV2\nK1\ta;b\t1\nK1\tc\t2\nK2\tx\t3\n");
        let e = write("e.tsv", "Key\tW\nK1\tz\n");

        let (result, logs, output_path) = run(&[d.clone(), e.clone()], MergeOptions::default());
        assert_eq!(
            result.unwrap(),
            "MergedKey\td.tsv.V1\td.tsv.V2\te.tsv.V1\nMergedKey\tV1\tV2\tW\nK1\ta;b;c\t1;2\tz\nK2\tx\t3\t\n"
        );
        assert_eq!(
            logs,
            vec![
                "[Merge] Collapsed duplicate keys in d.tsv".to_string(),
                format!("[Merge] Wrote {}", output_path.display())
            ]
        );
        cleanup(&output_path);

        let (result, logs, output_path) = run(
            &[d.clone()],
            MergeOptions {
                auto_collapse: false,
                ..MergeOptions::default()
            },
        );
        assert_eq!(
            result.unwrap_err(),
            "Duplicate keys are not unique in d.tsv; enable auto-collapse."
        );
        assert!(logs.is_empty());
        assert!(!output_path.exists());

        let (result, _logs, output_path) =
            run(&[a.clone(), b.clone(), c.clone()], MergeOptions::default());
        assert_eq!(
            result.unwrap(),
            "MergedKey\ta.tsv.V1\ta.tsv.V2\tb.tsv.V1\tc.tsv.V1\tc.tsv.V2\nMergedKey\tA1\tA2\tB1\tC1\tC2\nK1\t1\t2\t5\t\t\nK2\t3\t4\t\t7\t8\nK4\t9\t9\t\t\t\nK3\t\t\t6\t10\t11\n"
        );
        cleanup(&output_path);

        let (result, logs, output_path) =
            run(&[a.clone(), a.clone(), b.clone()], MergeOptions::default());
        assert_eq!(
            result.unwrap(),
            "MergedKey\ta.tsv.V1\ta.tsv.V2\tb.tsv.V1\nMergedKey\tA1\tA2\tB1\nK1\t1\t2\t5\nK2\t3\t4\t\nK4\t9\t9\t\nK3\t\t\t6\n"
        );
        assert_eq!(
            logs,
            vec![format!("[Merge] Wrote {}", output_path.display())]
        );
        cleanup(&output_path);
        cleanup(&a);
        cleanup(&b);
        cleanup(&c);
        cleanup(&d);
        cleanup(&e);
    }

    #[test]
    fn merge_reports_validation_errors_like_python() {
        let a = write("a.tsv", "Key\tV\nK1\t1\n");
        let sample = temp_path("placeholder");
        let cases: Vec<(Vec<PathBuf>, MergeOptions, String)> = vec![
            (
                Vec::new(),
                MergeOptions::default(),
                "Select at least one table to merge.".to_string(),
            ),
            (
                vec![a.clone(), sample.clone()],
                MergeOptions::default(),
                format!("Table not found: {}", sample.display()),
            ),
            (
                vec![a.clone()],
                MergeOptions {
                    separator: "pipe".to_string(),
                    ..MergeOptions::default()
                },
                "Unknown separator: pipe".to_string(),
            ),
            (
                vec![a.clone()],
                MergeOptions {
                    key_index: -1,
                    ..MergeOptions::default()
                },
                "The key column index must not be negative.".to_string(),
            ),
        ];
        for (files, options, expected) in cases {
            let (result, logs, output_path) = run(&files, options);
            assert_eq!(result.unwrap_err(), expected);
            assert!(logs.is_empty());
            assert!(!output_path.exists());
        }

        let short = write("short.tsv", "V1\tV2\n1\t2\n");
        let (result, logs, output_path) = run(
            &[short.clone()],
            MergeOptions {
                key_index: 2,
                ..MergeOptions::default()
            },
        );
        assert_eq!(
            result.unwrap_err(),
            "Values in key column 2 are missing in short.tsv."
        );
        assert!(logs.is_empty());
        assert!(!output_path.exists());
        cleanup(&a);
        cleanup(&short);
    }

    #[test]
    fn merge_comments_headers_ragged_rows_and_real_separators_match_python() {
        let x = write(
            "x.tsv",
            "#comment A\nKey\tA1\tA2\n#ignored\nK1\t1\t2\nK2\t3\t4\n",
        );
        let y = write("y.tsv", "K1\tY1\nK2\tY2\n");
        let (result, logs, output_path) = run(&[x.clone(), y.clone()], MergeOptions::default());
        assert_eq!(
            result.unwrap(),
            "MergedKey\tx.tsv.V1\tx.tsv.V2\ty.tsv.V1\nMergedKey\tA1\tA2\tY1\nK1\t1\t2\t\nK2\t3\t4\tY2\n"
        );
        assert_eq!(
            logs,
            vec![format!("[Merge] Wrote {}", output_path.display())]
        );
        cleanup(&output_path);
        cleanup(&x);
        cleanup(&y);

        let p = write("p.tsv", "A\tKey\tB\n1\tK1\t2\n3\tK2\t4\n");
        let q = write("q.tsv", "C\tKey\tD\n5\tK1\t6\n7\tK3\t8\n");
        let (result, _logs, output_path) = run(
            &[p.clone(), q.clone()],
            MergeOptions {
                key_index: 1,
                ..MergeOptions::default()
            },
        );
        assert_eq!(
            result.unwrap(),
            "MergedKey\tp.tsv.V0\tp.tsv.V2\tq.tsv.V0\tq.tsv.V2\nMergedKey\tA\tB\tC\tD\nK1\t1\t2\t5\t6\nK2\t3\t4\t\t\nK3\t\t\t7\t8\n"
        );
        cleanup(&output_path);
        cleanup(&p);
        cleanup(&q);

        let r = write("r.tsv", "A\tB\tC\n1\t2\n3\t4\t5\t6\n");
        let s = write("s.tsv", "A\tB\tC\n7\n8\t9\t10\n");
        let (result, _logs, output_path) = run(
            &[r.clone(), s.clone()],
            MergeOptions {
                na_value: "NA".to_string(),
                ..MergeOptions::default()
            },
        );
        assert_eq!(
            result.unwrap(),
            "MergedKey\tr.tsv.V1\tr.tsv.V2\tr.tsv.V3\ts.tsv.V1\ts.tsv.V2\nMergedKey\tB\tC\tB\tC\n1\t2\t\t\tNA\tNA\n3\t4\t5\t6\tNA\tNA\n7\tNA\tNA\tNA\t\t\n8\tNA\tNA\tNA\t9\t10\n"
        );
        cleanup(&output_path);
        cleanup(&r);
        cleanup(&s);

        let c1 = write("c1.csv", "Key,A,B\nK1,1,2\nK1,3,4\nK2,5,6\n");
        let c2 = write("c2.csv", "Key,C\nK1,7\nK3,8\n");
        let (result, logs, output_path) = run(
            &[c1.clone(), c2.clone()],
            MergeOptions {
                separator: "comma".to_string(),
                ..MergeOptions::default()
            },
        );
        assert_eq!(
            result.unwrap(),
            "MergedKey,c1.csv.V1,c1.csv.V2,c2.csv.V1\nMergedKey,A,B,C\nK1\t1;3\t2;4,,,\nK2\t5\t6,,,\nK1,,,7\nK3,,,8\n"
        );
        assert_eq!(
            logs,
            vec![
                "[Merge] Collapsed duplicate keys in c1.csv".to_string(),
                format!("[Merge] Wrote {}", output_path.display())
            ]
        );
        cleanup(&output_path);
        cleanup(&c1);
        cleanup(&c2);

        let s1 = write("s1.txt", "Key A B\nK1 1 2\nK1 3 4\nK2 5 6\n");
        let s2 = write("s2.txt", "Key C\nK1 7\nK3 8\n");
        let (result, logs, output_path) = run(
            &[s1.clone(), s2.clone()],
            MergeOptions {
                separator: "space".to_string(),
                ..MergeOptions::default()
            },
        );
        assert_eq!(
            result.unwrap(),
            "MergedKey\\s+s1.txt.V1\\s+s1.txt.V2\\s+s2.txt.V1\nMergedKey\\s+A\\s+B\\s+C\nK1\\s+3\\s+4\\s+7\nK2\\s+5\\s+6\\s+\nK3\\s+\\s+\\s+8\n"
        );
        assert_eq!(
            logs,
            vec![
                "[Merge] Collapsed duplicate keys in s1.txt".to_string(),
                format!("[Merge] Wrote {}", output_path.display())
            ]
        );
        cleanup(&output_path);
        cleanup(&s1);
        cleanup(&s2);
    }

    #[test]
    fn merge_default_output_dirs_match_python_path_rules() {
        let file = PathBuf::from("/tmp/example/input.tsv");
        assert_eq!(
            resolve_output_path(&[file.clone()], ""),
            "/tmp/example/MergedTable.tsv"
        );
        let directory = temp_path("merge-dir");
        std::fs::create_dir_all(&directory).unwrap();
        assert_eq!(
            resolve_output_path(&[file], &directory.to_string_lossy()),
            directory.join("MergedTable.tsv").to_string_lossy()
        );
        assert_eq!(
            resolve_output_path(&[PathBuf::from("input.tsv")], ""),
            "./MergedTable.tsv"
        );
        let _ = std::fs::remove_dir_all(directory);
    }
}
