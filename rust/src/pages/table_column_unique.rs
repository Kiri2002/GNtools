use std::collections::HashMap;
use std::path::Path;
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};
use regex::Regex;

use super::RunState;
use super::table_cast::{py_splitlines, python_repr};

const PREFIX: &str = "[ColumnUnique]";

fn is_ascii_blank(line: &str) -> bool {
    line.chars()
        .all(|character| matches!(character, ' ' | '\t' | '\n' | '\r' | '\u{0b}' | '\u{0c}'))
}

/// Mirrors Python's `re.split`: captured groups are inserted as extra cells
/// and trailing empty cells are dropped before use.
fn split_regex(pattern: &Regex, line: &str) -> Vec<String> {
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
    while parts.last().is_some_and(|part| part.is_empty()) {
        parts.pop();
    }
    parts
}

#[allow(clippy::too_many_arguments)]
pub fn table_unique_text<F>(
    text: &str,
    column_index: usize,
    separator: &str,
    contain_header: bool,
    comment_string: &str,
    sort_by_freq: bool,
    show_counts: bool,
    log: &mut F,
) -> Result<String, String>
where
    F: FnMut(&str),
{
    let pattern = Regex::new(separator).map_err(|error| error.to_string())?;
    let lines = py_splitlines(text);
    let mut output = String::new();
    let mut start = 0;

    if contain_header {
        while start < lines.len() {
            let line = lines[start];
            start += 1;
            if is_ascii_blank(line) || line.starts_with(comment_string) {
                continue;
            }
            let columns = split_regex(&pattern, line);
            if columns.len() <= column_index {
                return Err(format!(
                    "The header line has no column at index {column_index}."
                ));
            }
            output.push_str(&columns[column_index]);
            if show_counts {
                output.push_str("\tCount");
            }
            output.push('\n');
            break;
        }
    }

    // TBtools does not skip comments or blank lines in the counting loop.
    let mut counts: HashMap<String, usize> = HashMap::new();
    let mut order: Vec<String> = Vec::new();
    for line in &lines[start..] {
        let columns = split_regex(&pattern, line);
        if columns.len() <= column_index {
            let excerpt: String = line.chars().take(60).collect();
            log(&format!(
                "{PREFIX} Skip short line: {}",
                python_repr(&excerpt)
            ));
            continue;
        }
        let value = &columns[column_index];
        if let Some(count) = counts.get_mut(value) {
            *count += 1;
        } else {
            counts.insert(value.clone(), 1);
            order.push(value.clone());
        }
    }

    let mut rows: Vec<(String, usize)> = order
        .into_iter()
        .map(|value| {
            let count = counts[&value];
            (value, count)
        })
        .collect();
    if sort_by_freq {
        rows.sort_by(|left, right| right.1.cmp(&left.1));
    }
    for (value, count) in rows {
        output.push_str(&value);
        if show_counts {
            output.push('\t');
            output.push_str(&count.to_string());
        }
        output.push('\n');
    }
    Ok(output)
}

#[allow(clippy::too_many_arguments)]
pub fn table_unique<F>(
    in_path: &Path,
    column_index: usize,
    out_path: Option<&Path>,
    separator: &str,
    contain_header: bool,
    comment_string: &str,
    sort_by_freq: bool,
    show_counts: bool,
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
    let result = table_unique_text(
        &text,
        column_index,
        separator,
        contain_header,
        comment_string,
        sort_by_freq,
        show_counts,
        log,
    )?;
    if let Some(out_path) = out_path {
        std::fs::write(out_path, result.as_bytes()).map_err(|error| error.to_string())?;
        log(&format!("{PREFIX} Wrote {}", out_path.display()));
    }
    Ok(result)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Table Column Unique page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_notebook = widget::<gtk::Notebook>(builder, "input_notebook")?;
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let paste_textview = widget::<gtk::TextView>(builder, "paste_textview")?;
    let column_spin = widget::<gtk::SpinButton>(builder, "column_spin")?;
    let separator_entry = widget::<gtk::Entry>(builder, "separator_entry")?;
    let comment_entry = widget::<gtk::Entry>(builder, "comment_entry")?;
    let header_check = widget::<gtk::CheckButton>(builder, "header_check")?;
    let sort_check = widget::<gtk::CheckButton>(builder, "sort_check")?;
    let count_check = widget::<gtk::CheckButton>(builder, "count_check")?;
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
        "Save Unique Table",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let column_index = column_spin.value().max(0.0) as usize;
        let separator = {
            let text = separator_entry.text().to_string();
            if text.is_empty() {
                "\\t".to_string()
            } else {
                text
            }
        };
        let comment_string = comment_entry.text().to_string();
        let contain_header = header_check.is_active();
        let sort_by_freq = sort_check.is_active();
        let show_counts = count_check.is_active();
        let out_path = output_entry.text().trim().to_string();
        let from_file = input_notebook.current_page() == Some(0);
        let in_path = input_entry.text().trim().to_string();
        let pasted = read_text(&paste_textview);

        if from_file {
            if in_path.is_empty() || !Path::new(&in_path).is_file() {
                append_log(
                    &log_textview,
                    &format!("{PREFIX} Error: select an existing table file."),
                );
                return;
            }
            append_log(
                &log_textview,
                &format!(
                    "{PREFIX} Counting column {column_index} of {in_path} (separator {}) ...",
                    python_repr(&separator)
                ),
            );
        } else {
            if pasted.trim().is_empty() {
                append_log(
                    &log_textview,
                    &format!("{PREFIX} Error: paste a table first."),
                );
                return;
            }
            append_log(
                &log_textview,
                &format!(
                    "{PREFIX} Counting column {column_index} of pasted text (separator {}) ...",
                    python_repr(&separator)
                ),
            );
        }

        let out_for_worker = out_path.clone();
        let separator_for_worker = separator;
        let comment_for_worker = comment_string;
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                if from_file {
                    let out_path = if out_for_worker.is_empty() {
                        None
                    } else {
                        Some(Path::new(&out_for_worker))
                    };
                    table_unique(
                        Path::new(&in_path),
                        column_index,
                        out_path,
                        &separator_for_worker,
                        contain_header,
                        &comment_for_worker,
                        sort_by_freq,
                        show_counts,
                        &mut emit,
                    )
                } else {
                    let result = table_unique_text(
                        &pasted,
                        column_index,
                        &separator_for_worker,
                        contain_header,
                        &comment_for_worker,
                        sort_by_freq,
                        show_counts,
                        &mut emit,
                    )?;
                    if !out_for_worker.is_empty() {
                        std::fs::write(&out_for_worker, result.as_bytes())
                            .map_err(|error| error.to_string())?;
                        emit(&format!("{PREFIX} Wrote {out_for_worker}"));
                    }
                    Ok(result)
                }
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let mut heading = "# Table Column Unique\n".to_string();
                    if !out_path.is_empty() {
                        heading.push_str(&format!("Output: {out_path}\n\n"));
                    }
                    set_result(&result_view, &format!("{heading}{result}"));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Table Column Unique\n\nError:\n{error}\n"),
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
            "gntools-rs-unique-{}-{}-{}",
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
        "#comment\nid\tgroup\tvalue\ng1\ta\t1\ng2\tb\t2\ng3\ta\t3\n\nshort\n#another\tx\ty\n"
    }

    #[test]
    fn unique_header_frequency_sort_matches_python() {
        let mut logs = Vec::new();
        let result =
            table_unique_text(fixture(), 1, "\\t", true, "#", true, true, &mut |message| {
                logs.push(message.to_string())
            })
            .unwrap();
        assert_eq!(result, "group\tCount\na\t2\nb\t1\nx\t1\n");
        assert_eq!(
            logs,
            vec![
                "[ColumnUnique] Skip short line: ''".to_string(),
                "[ColumnUnique] Skip short line: 'short'".to_string(),
            ]
        );
    }

    #[test]
    fn unique_without_header_keeps_first_seen_order_and_counts_comments() {
        let mut logs = Vec::new();
        let result = table_unique_text(
            fixture(),
            1,
            "\\t",
            false,
            "#",
            false,
            false,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(result, "group\na\nb\nx\n");
        assert_eq!(
            logs,
            vec![
                "[ColumnUnique] Skip short line: '#comment'".to_string(),
                "[ColumnUnique] Skip short line: ''".to_string(),
                "[ColumnUnique] Skip short line: 'short'".to_string(),
            ]
        );
    }

    #[test]
    fn unique_regex_capture_groups_and_header_error_match_python() {
        let mut no_log = |_message: &str| {};
        let result = table_unique_text(
            "a,1;b\na,2;c\n",
            1,
            r"([,;])",
            false,
            "#",
            true,
            true,
            &mut no_log,
        )
        .unwrap();
        assert_eq!(result, ",\t2\n");
        assert_eq!(
            table_unique_text(
                "a,1;b\na,2;c\n",
                1,
                r"[,;]",
                false,
                "#",
                true,
                true,
                &mut no_log,
            )
            .unwrap(),
            "1\t1\n2\t1\n"
        );
        assert_eq!(
            table_unique_text(
                "id\tgroup\nx\ty\n",
                5,
                "\\t",
                true,
                "#",
                true,
                true,
                &mut no_log,
            )
            .unwrap_err(),
            "The header line has no column at index 5."
        );
    }

    #[test]
    fn unique_file_writes_output_and_reports_missing_input() {
        let input = temp_path("input.tsv");
        let output = temp_path("output.tsv");
        std::fs::write(&input, "#comment\nid\tgroup\tvalue\ng1\ta\t1\ng2\tb\t2\n").unwrap();
        let mut logs = Vec::new();
        let result = table_unique(
            &input,
            1,
            Some(&output),
            "\\t",
            true,
            "#",
            true,
            true,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(result, "group\tCount\na\t1\nb\t1\n");
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            "group\tCount\na\t1\nb\t1\n"
        );
        assert_eq!(
            logs,
            vec![format!("[ColumnUnique] Wrote {}", output.display())]
        );

        let missing = temp_path("missing.tsv");
        assert_eq!(
            table_unique(
                &missing,
                0,
                None,
                "\\t",
                false,
                "#",
                true,
                true,
                &mut |_| {}
            )
            .unwrap_err(),
            format!("Input table not found: {}", missing.display())
        );
        let _ = std::fs::remove_file(input);
        let _ = std::fs::remove_file(output);
    }
}
