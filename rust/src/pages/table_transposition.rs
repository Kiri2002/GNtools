use std::path::Path;
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};
use regex::Regex;

use super::RunState;
use super::file_line_count::split_lines;
use super::table_cast::python_repr;
use super::table_column_select::split_regex;

const PREFIX: &str = "[Transpose]";

fn is_ascii_blank(line: &str) -> bool {
    line.chars()
        .all(|character| matches!(character, ' ' | '\t' | '\n' | '\r' | '\u{0b}' | '\u{0c}'))
}

fn normalize_separator(value: &str, output: bool) -> &str {
    if value.is_empty() {
        "\t"
    } else if output && value == "\\t" {
        "\t"
    } else {
        value
    }
}

pub fn read_table(in_path: &Path, separator: &str) -> Result<Vec<Vec<String>>, String> {
    let bytes = std::fs::read(in_path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let in_sep = normalize_separator(separator, false);
    let mut rows = Vec::new();
    let mut pattern: Option<Regex> = None;

    for line in split_lines(&text) {
        if line.starts_with('#') || is_ascii_blank(line) {
            continue;
        }
        if pattern.is_none() {
            pattern = Some(Regex::new(in_sep).map_err(|error| {
                format!(
                    "Invalid input separator {}: {error}",
                    python_repr(separator)
                )
            })?);
        }
        let regex = pattern.as_ref().expect("separator regex was compiled");
        let columns = split_regex(regex, line);
        if !columns.is_empty() {
            rows.push(columns);
        }
    }
    Ok(rows)
}

pub fn transpose_rows(rows: &[Vec<String>], out_sep: &str) -> Vec<String> {
    let max_columns = rows.iter().map(Vec::len).max().unwrap_or(0);
    let mut lines = Vec::new();
    for index in 0..max_columns {
        let mut text = String::new();
        for row in rows {
            if row.len() > index {
                text.push_str(&row[index]);
                text.push_str(out_sep);
            }
        }
        if !text.is_empty() {
            text.pop();
        }
        lines.push(text);
    }
    lines
}

pub fn transpose_table<F>(
    in_path: &Path,
    out_path: Option<&Path>,
    in_sep: &str,
    out_sep: &str,
    log: &mut F,
) -> Result<String, String>
where
    F: FnMut(&str),
{
    if !in_path.is_file() {
        return Err(format!("Input table not found: {}", in_path.display()));
    }
    let rows = read_table(in_path, in_sep)?;
    let output_sep = normalize_separator(out_sep, true);
    let lines = transpose_rows(&rows, output_sep);
    let text: String = lines.iter().map(|line| format!("{line}\n")).collect();
    if let Some(out_path) = out_path {
        std::fs::write(out_path, text.as_bytes()).map_err(|error| error.to_string())?;
        log(&format!(
            "{PREFIX} Wrote {} row(s) to {}",
            lines.len(),
            out_path.display()
        ));
    } else {
        log(&format!(
            "{PREFIX} {} input row(s), {} output row(s)",
            rows.len(),
            lines.len()
        ));
    }
    Ok(text)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Table Transposition page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let in_sep_entry = widget::<gtk::Entry>(builder, "in_sep_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let out_sep_entry = widget::<gtk::Entry>(builder, "out_sep_entry")?;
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
        "Save Transposed Table",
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
        let mut out_path = output_entry.text().trim().to_string();
        if !out_path.is_empty() && Path::new(&out_path).is_dir() {
            let stem = Path::new(&in_path)
                .file_stem()
                .map(|stem| stem.to_string_lossy().into_owned())
                .unwrap_or_default();
            out_path = Path::new(&out_path)
                .join(format!("{stem}.transposed.xls"))
                .to_string_lossy()
                .into_owned();
        }
        let in_sep = in_sep_entry.text().to_string();
        let out_sep = out_sep_entry.text().to_string();
        append_log(
            &log_textview,
            &format!(
                "{PREFIX} Input {in_path} (separator {}) ...",
                python_repr(&in_sep)
            ),
        );

        let out_for_worker = out_path.clone();
        let in_sep_for_worker = in_sep.clone();
        let out_sep_for_worker = out_sep.clone();
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                let out_for_worker = if out_for_worker.is_empty() {
                    None
                } else {
                    Some(Path::new(&out_for_worker))
                };
                transpose_table(
                    Path::new(&in_path),
                    out_for_worker,
                    &in_sep_for_worker,
                    &out_sep_for_worker,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let mut heading = "# Table Transposition\n".to_string();
                    if !out_path.is_empty() {
                        heading.push_str(&format!("Output: {out_path}\n\n"));
                    }
                    set_result(&result_view, &format!("{heading}{result}"));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Table Transposition\n\nError:\n{error}\n"),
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

    const FIXTURE: &str = "#comment\na\tb\tc\nd\te\nf\tg\th\ti\nj\t\tk\n\n";

    fn temp_path(name: &str) -> std::path::PathBuf {
        let unique = format!(
            "gntools-rs-transpose-{}-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos(),
            name
        );
        std::env::temp_dir().join(unique)
    }

    #[test]
    fn transpose_rows_match_python_including_separator_trim_quirk() {
        let input = temp_path("input.tsv");
        std::fs::write(&input, FIXTURE).unwrap();
        let mut logs = Vec::new();
        let result = transpose_table(&input, None, "\\t", "\\t", &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(result, "a\td\tf\tj\nb\te\tg\t\nc\th\tk\ni\n");
        assert_eq!(
            logs,
            vec!["[Transpose] 4 input row(s), 4 output row(s)".to_string()]
        );

        let output = temp_path("output.txt");
        let mut logs = Vec::new();
        let result = transpose_table(&input, Some(&output), "\\t", "::", &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(result, "a::d::f::j:\nb::e::g:::\nc::h::k:\ni:\n");
        assert_eq!(std::fs::read_to_string(&output).unwrap(), result);
        assert_eq!(
            logs,
            vec![format!(
                "[Transpose] Wrote 4 row(s) to {}",
                output.display()
            )]
        );
        let _ = std::fs::remove_file(&input);
        let _ = std::fs::remove_file(&output);
    }

    #[test]
    fn transpose_handles_comments_empty_input_and_comma_separator() {
        let input = temp_path("comma.txt");
        std::fs::write(&input, "a,b,c\nd,e\n").unwrap();
        let mut logs = Vec::new();
        let result = transpose_table(&input, None, ",", ",", &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(result, "a,d\nb,e\nc\n");
        assert_eq!(
            logs,
            vec!["[Transpose] 2 input row(s), 3 output row(s)".to_string()]
        );

        std::fs::write(&input, "#comment\n\n").unwrap();
        let mut logs = Vec::new();
        let result = transpose_table(&input, None, "\\t", "\\t", &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(result, "");
        assert_eq!(
            logs,
            vec!["[Transpose] 0 input row(s), 0 output row(s)".to_string()]
        );
        let _ = std::fs::remove_file(input);
    }

    #[test]
    fn transpose_reports_invalid_separator_and_missing_input() {
        let input = temp_path("invalid.tsv");
        std::fs::write(&input, "a\tb\n").unwrap();
        let error = transpose_table(&input, None, "[", "\\t", &mut |_| {}).unwrap_err();
        assert!(
            error.starts_with("Invalid input separator '[': "),
            "{error}"
        );
        let missing = temp_path("missing.tsv");
        assert_eq!(
            transpose_table(&missing, None, "\\t", "\\t", &mut |_| {}).unwrap_err(),
            format!("Input table not found: {}", missing.display())
        );
        let _ = std::fs::remove_file(input);
    }
}
