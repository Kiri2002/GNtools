use std::collections::{HashMap, HashSet};
use std::path::Path;
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};
use regex::Regex;

use super::RunState;
use super::table_cast::{py_splitlines, python_repr};

const PREFIX: &str = "[Collapse]";

#[derive(Clone)]
pub struct CollapseOptions {
    pub key_index: usize,
    pub separator: String,
    pub header: bool,
    pub comment_prefix: String,
    pub na_value: String,
    pub remove_empty: bool,
    pub remove_duplicate: bool,
    pub only_retain_first: bool,
}

impl Default for CollapseOptions {
    fn default() -> Self {
        Self {
            key_index: 0,
            separator: "\\t".to_string(),
            header: true,
            comment_prefix: "#".to_string(),
            na_value: "NA".to_string(),
            remove_empty: true,
            remove_duplicate: true,
            only_retain_first: false,
        }
    }
}

/// Mirrors Python's `re.split`: captured groups become extra cells and
/// trailing empty fields are kept.
fn split_all(pattern: &Regex, line: &str) -> Vec<String> {
    let mut parts: Vec<String> = Vec::new();
    let mut last = 0;
    for captures in pattern.captures_iter(line) {
        let Some(whole) = captures.get(0) else {
            continue;
        };
        parts.push(line[last..whole.start()].to_string());
        for index in 1..captures.len() {
            parts.push(
                captures
                    .get(index)
                    .map(|group| group.as_str().to_string())
                    .unwrap_or_default(),
            );
        }
        last = whole.end();
    }
    parts.push(line[last..].to_string());
    parts
}

fn cleanup_cell(value: &str, options: &CollapseOptions) -> String {
    let mut seen: HashSet<&str> = HashSet::new();
    let mut kept: Vec<&str> = Vec::new();
    for part in value.split(';') {
        if options.remove_empty && part.is_empty() {
            continue;
        }
        if options.remove_duplicate && !seen.insert(part) {
            continue;
        }
        kept.push(part);
    }
    if kept.is_empty() {
        options.na_value.clone()
    } else {
        kept.join(";")
    }
}

pub fn table_collapse_text<F>(
    text: &str,
    options: &CollapseOptions,
    log: &mut F,
) -> Result<String, String>
where
    F: FnMut(&str),
{
    let pattern = Regex::new(&options.separator).map_err(|error| error.to_string())?;
    let lines = py_splitlines(text);
    let mut header_line = String::new();
    let mut max_columns = 0;
    let mut start = 0;

    if options.header {
        while start < lines.len() {
            let line = lines[start];
            start += 1;
            if line.starts_with(&options.comment_prefix) {
                continue;
            }
            header_line = line.to_string();
            max_columns = split_all(&pattern, line).len();
            break;
        }
    }
    for line in &lines[start..] {
        max_columns = max_columns.max(split_all(&pattern, line).len());
    }

    start = 0;
    if options.header {
        while start < lines.len() {
            let line = lines[start];
            start += 1;
            if line.starts_with(&options.comment_prefix) {
                continue;
            }
            header_line = line.to_string();
            break;
        }
    }

    let mut rows: HashMap<String, Vec<String>> = HashMap::new();
    let mut row_order: Vec<String> = Vec::new();
    for line in &lines[start..] {
        let columns = split_all(&pattern, line);
        if columns.len() <= options.key_index {
            let excerpt: String = line.chars().take(60).collect();
            log(&format!(
                "{PREFIX} Skip short line: {}",
                python_repr(&excerpt)
            ));
            continue;
        }
        let key = columns[options.key_index].clone();
        if let Some(original) = rows.get_mut(&key) {
            if options.only_retain_first {
                continue;
            }
            for index in 0..max_columns {
                if index == options.key_index {
                    continue;
                }
                let value = columns
                    .get(index)
                    .cloned()
                    .unwrap_or_else(|| options.na_value.clone());
                original[index].push(';');
                original[index].push_str(&value);
            }
            continue;
        }
        let row: Vec<String> = (0..max_columns)
            .map(|index| {
                columns
                    .get(index)
                    .cloned()
                    .unwrap_or_else(|| options.na_value.clone())
            })
            .collect();
        rows.insert(key.clone(), row);
        row_order.push(key);
    }

    let mut output = String::new();
    if options.header {
        output.push_str(&header_line);
        output.push('\n');
    }
    for key in &row_order {
        let row = rows
            .get(key)
            .expect("row order and row map should stay in sync");
        let cells: Vec<String> = row
            .iter()
            .map(|value| cleanup_cell(value, options))
            .collect();
        output.push_str(&cells.join("\t"));
        output.push('\n');
    }
    Ok(output)
}

pub fn table_collapse<F>(
    in_path: &Path,
    out_path: Option<&Path>,
    options: &CollapseOptions,
    log: &mut F,
) -> Result<String, String>
where
    F: FnMut(&str),
{
    if !in_path.is_file() {
        return Err(format!("Input table not found: {}", in_path.display()));
    }
    let bytes = std::fs::read(in_path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let result = table_collapse_text(&text, options, log)?;
    if let Some(out_path) = out_path {
        std::fs::write(out_path, result.as_bytes()).map_err(|error| error.to_string())?;
        log(&format!("{PREFIX} Wrote {}", out_path.display()));
    }
    Ok(result)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Table Collapse page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let key_spin = widget::<gtk::SpinButton>(builder, "key_spin")?;
    let sep_entry = widget::<gtk::Entry>(builder, "sep_entry")?;
    let comment_entry = widget::<gtk::Entry>(builder, "comment_entry")?;
    let na_entry = widget::<gtk::Entry>(builder, "na_entry")?;
    let header_check = widget::<gtk::CheckButton>(builder, "header_check")?;
    let empty_check = widget::<gtk::CheckButton>(builder, "empty_check")?;
    let dup_check = widget::<gtk::CheckButton>(builder, "dup_check")?;
    let first_check = widget::<gtk::CheckButton>(builder, "first_check")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_file_chooser(
        &input_btn,
        &input_entry,
        window,
        false,
        "Select Input Table",
    );
    bind_file_chooser(
        &output_btn,
        &output_entry,
        window,
        true,
        "Save Collapsed Table",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let in_path = input_entry.text().trim().to_string();
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select an input table file."),
            );
            return;
        }
        let out_path = output_entry.text().trim().to_string();
        append_log(&log_textview, &format!("{PREFIX} Collapsing {in_path} ..."));

        let separator = {
            let text = sep_entry.text().to_string();
            if text.is_empty() {
                "\\t".to_string()
            } else {
                text
            }
        };
        let na_value = {
            let text = na_entry.text().to_string();
            if text.is_empty() {
                "NA".to_string()
            } else {
                text
            }
        };
        let options = CollapseOptions {
            key_index: key_spin.value().max(0.0) as usize,
            separator,
            header: header_check.is_active(),
            comment_prefix: comment_entry.text().to_string(),
            na_value,
            remove_empty: empty_check.is_active(),
            remove_duplicate: dup_check.is_active(),
            only_retain_first: first_check.is_active(),
        };

        let out_for_worker = out_path.clone();
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                let out_path = if out_for_worker.is_empty() {
                    None
                } else {
                    Some(Path::new(&out_for_worker))
                };
                table_collapse(Path::new(&in_path), out_path, &options, &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let mut heading = "# Table Collapse\n".to_string();
                    if !out_path.is_empty() {
                        heading.push_str(&format!("Output: {out_path}\n\n"));
                    }
                    set_result(&result_view, &format!("{heading}{result}"));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Table Collapse\n\nError:\n{error}\n"),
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

    fn temp_path(name: &str) -> std::path::PathBuf {
        let unique = format!(
            "gntools-rs-collapse-{}-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos(),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn fixture() -> &'static str {
        "#comment\nid\tA\tB\nr1\tx;y\t1\nr2\tz\t2\nr1\tx\t3\nr1\ty;z\t4\nshort\n#notheader\ta\tb\nr1\t\t5\n"
    }

    #[test]
    fn collapse_merges_duplicates_and_cleans_cells_like_python() {
        let options = CollapseOptions::default();
        let result = table_collapse_text(fixture(), &options, &mut |_message| {}).unwrap();
        assert_eq!(
            result,
            "id\tA\tB\nr1\tx;y;z\t1;3;4;5\nr2\tz\t2\nshort\tNA\tNA\n#notheader\ta\tb\n"
        );
    }

    #[test]
    fn collapse_options_change_merge_and_cleanup_behavior() {
        let fixture = fixture();
        assert_eq!(
            table_collapse_text(
                fixture,
                &CollapseOptions {
                    only_retain_first: true,
                    ..CollapseOptions::default()
                },
                &mut |_| {}
            )
            .unwrap(),
            "id\tA\tB\nr1\tx;y\t1\nr2\tz\t2\nshort\tNA\tNA\n#notheader\ta\tb\n"
        );
        assert_eq!(
            table_collapse_text(
                fixture,
                &CollapseOptions {
                    remove_empty: false,
                    ..CollapseOptions::default()
                },
                &mut |_| {}
            )
            .unwrap(),
            "id\tA\tB\nr1\tx;y;z;\t1;3;4;5\nr2\tz\t2\nshort\tNA\tNA\n#notheader\ta\tb\n"
        );
        assert_eq!(
            table_collapse_text(
                fixture,
                &CollapseOptions {
                    remove_duplicate: false,
                    ..CollapseOptions::default()
                },
                &mut |_| {}
            )
            .unwrap(),
            "id\tA\tB\nr1\tx;y;x;y;z\t1;3;4;5\nr2\tz\t2\nshort\tNA\tNA\n#notheader\ta\tb\n"
        );
        assert_eq!(
            table_collapse_text(
                "id\tA\nr1\tx\nr2\ty\n",
                &CollapseOptions {
                    header: false,
                    ..CollapseOptions::default()
                },
                &mut |_| {}
            )
            .unwrap(),
            "id\tA\nr1\tx\nr2\ty\n"
        );
    }

    #[test]
    fn collapse_logs_short_lines_for_higher_key_indexes() {
        let mut logs = Vec::new();
        let result = table_collapse_text(
            "id\tA\tB\nr1\tx\t1\nshort\nr2\ty\t2\n",
            &CollapseOptions {
                key_index: 1,
                ..CollapseOptions::default()
            },
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(result, "id\tA\tB\nr1\tx\t1\nr2\ty\t2\n");
        assert_eq!(
            logs,
            vec!["[Collapse] Skip short line: 'short'".to_string()]
        );
    }

    #[test]
    fn collapse_file_writes_output_and_reports_missing_input() {
        let input = temp_path("input.tsv");
        let output = temp_path("output.tsv");
        std::fs::write(&input, "id\tA\tB\nr1\tx\t1\nr1\ty\t2\n").unwrap();
        let mut logs = Vec::new();
        let result = table_collapse(
            &input,
            Some(&output),
            &CollapseOptions::default(),
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(result, "id\tA\tB\nr1\tx;y\t1;2\n");
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            "id\tA\tB\nr1\tx;y\t1;2\n"
        );
        assert_eq!(logs, vec![format!("[Collapse] Wrote {}", output.display())]);

        let missing = temp_path("missing.tsv");
        assert_eq!(
            table_collapse(&missing, None, &CollapseOptions::default(), &mut |_| {}).unwrap_err(),
            format!("Input table not found: {}", missing.display())
        );
        let _ = std::fs::remove_file(input);
        let _ = std::fs::remove_file(output);
    }
}
