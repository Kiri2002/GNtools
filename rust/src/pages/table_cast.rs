use std::collections::HashMap;
use std::fmt::Write as _;
use std::path::Path;
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;

const PREFIX: &str = "[TableCast]";

fn is_python_linebreak(character: char) -> bool {
    matches!(
        character,
        '\n' | '\r'
            | '\u{0b}'
            | '\u{0c}'
            | '\u{1c}'
            | '\u{1d}'
            | '\u{1e}'
            | '\u{85}'
            | '\u{2028}'
            | '\u{2029}'
    )
}

/// Matches Python's `str.splitlines()` (all Unicode line boundaries, CRLF as
/// one break, no extra line after a trailing terminator).
pub fn py_splitlines(text: &str) -> Vec<&str> {
    let mut lines = Vec::new();
    let mut characters = text.char_indices().peekable();
    let mut start = 0;
    while let Some((index, character)) = characters.next() {
        if !is_python_linebreak(character) {
            continue;
        }
        lines.push(&text[start..index]);
        start = index + character.len_utf8();
        if character == '\r' {
            if let Some(&(next_index, '\n')) = characters.peek() {
                characters.next();
                start = next_index + 1;
            }
        }
    }
    if start < text.len() {
        lines.push(&text[start..]);
    }
    lines
}

pub(crate) fn split_tab(line: &str) -> Vec<&str> {
    let mut parts: Vec<&str> = line.split('\t').collect();
    while parts.last() == Some(&"") {
        parts.pop();
    }
    parts
}

pub(crate) fn python_repr(value: &str) -> String {
    let quote = if value.contains('\'') && !value.contains('"') {
        '"'
    } else {
        '\''
    };
    let mut repr = String::new();
    repr.push(quote);
    for character in value.chars() {
        match character {
            '\\' => repr.push_str("\\\\"),
            '\n' => repr.push_str("\\n"),
            '\r' => repr.push_str("\\r"),
            '\t' => repr.push_str("\\t"),
            current if current == quote => {
                repr.push('\\');
                repr.push(current);
            }
            current if current.is_control() => {
                let code = current as u32;
                if code <= 0xFF {
                    let _ = write!(repr, "\\x{code:02x}");
                } else if code <= 0xFFFF {
                    let _ = write!(repr, "\\u{code:04x}");
                } else {
                    let _ = write!(repr, "\\U{code:08x}");
                }
            }
            current => repr.push(current),
        }
    }
    repr.push(quote);
    repr
}

pub fn table_cast_text<F>(text: &str, na_value: &str, log: &mut F) -> String
where
    F: FnMut(&str),
{
    let mut column_names: Vec<String> = Vec::new();
    let mut row_order: Vec<String> = Vec::new();
    let mut rows: HashMap<String, HashMap<String, String>> = HashMap::new();

    for line in py_splitlines(text) {
        let columns = split_tab(line);
        if columns.len() < 3 {
            let excerpt: String = line.chars().take(60).collect();
            log(&format!(
                "{PREFIX} Skip short line: {}",
                python_repr(&excerpt)
            ));
            continue;
        }
        let row_key = columns[0].to_string();
        let column_key = columns[1].to_string();
        let value = columns[2].to_string();
        if !column_names.contains(&column_key) {
            column_names.push(column_key.clone());
        }
        if !rows.contains_key(&row_key) {
            row_order.push(row_key.clone());
        }
        let row_values = rows.entry(row_key).or_default();
        if let Some(existing) = row_values.get_mut(&column_key) {
            existing.push(';');
            existing.push_str(&value);
        } else {
            row_values.insert(column_key, value);
        }
    }

    let mut output = String::new();
    output.push('\t');
    output.push_str(&column_names.join("\t"));
    output.push('\n');
    for row_key in &row_order {
        let row_values = rows
            .get(row_key)
            .expect("row order and row map should stay in sync");
        let cells: Vec<&str> = column_names
            .iter()
            .map(|name| row_values.get(name).map(String::as_str).unwrap_or(na_value))
            .collect();
        output.push_str(row_key);
        output.push('\t');
        output.push_str(&cells.join("\t"));
        output.push('\n');
    }
    output
}

pub fn table_cast<F>(
    in_path: &Path,
    out_path: Option<&Path>,
    na_value: &str,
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
    let result = table_cast_text(&text, na_value, log);
    if let Some(out_path) = out_path {
        std::fs::write(out_path, result.as_bytes()).map_err(|error| error.to_string())?;
        log(&format!("{PREFIX} Wrote {}", out_path.display()));
    }
    Ok(result)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Table Cast page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_notebook = widget::<gtk::Notebook>(builder, "input_notebook")?;
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let paste_textview = widget::<gtk::TextView>(builder, "paste_textview")?;
    let na_entry = widget::<gtk::Entry>(builder, "na_entry")?;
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
    bind_file_chooser(&output_btn, &output_entry, window, true, "Save Cast Table");
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let na_value = {
            let text = na_entry.text().to_string();
            if text.is_empty() {
                "NA".to_string()
            } else {
                text
            }
        };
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
            append_log(&log_textview, &format!("{PREFIX} Casting {in_path} ..."));
        } else {
            if pasted.trim().is_empty() {
                append_log(
                    &log_textview,
                    &format!("{PREFIX} Error: paste a table first."),
                );
                return;
            }
            append_log(&log_textview, &format!("{PREFIX} Casting pasted text ..."));
        }

        let out_for_worker = out_path.clone();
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
                    table_cast(Path::new(&in_path), out_path, &na_value, &mut emit)
                } else {
                    let result = table_cast_text(&pasted, &na_value, &mut emit);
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
                    let mut heading = "# Table Cast\n".to_string();
                    if !out_path.is_empty() {
                        heading.push_str(&format!("Output: {out_path}\n\n"));
                    }
                    set_result(&result_view, &format!("{heading}{result}"));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(&result_view, &format!("# Table Cast\n\nError:\n{error}\n"));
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
            "gntools-rs-cast-{}-{}-{}",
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
    fn python_splitlines_handles_all_line_boundaries() {
        assert_eq!(
            py_splitlines("a\r\nb\rc\x0bd\x0ce\u{1c}f\u{1d}g\u{1e}h\u{85}i\u{2028}j\u{2029}k"),
            vec!["a", "b", "c", "d", "e", "f", "g", "h", "i", "j", "k"]
        );
        assert_eq!(py_splitlines("a\n\n"), vec!["a", ""]);
        assert!(py_splitlines("").is_empty());
    }

    #[test]
    fn table_cast_uses_first_seen_order_joins_duplicates_and_skips_short_lines() {
        let text = "r1\tc1\tv1\nr1\tc2\tv2\nr2\tc1\tv3\nr1\tc1\tv4\nextra\tcol\n";
        let mut logs = Vec::new();
        let result = table_cast_text(text, "NA", &mut |message| logs.push(message.to_string()));
        assert_eq!(result, "\tc1\tc2\nr1\tv1;v4\tv2\nr2\tv3\tNA\n");
        assert_eq!(
            logs,
            vec!["[TableCast] Skip short line: 'extra\\tcol'".to_string()]
        );
    }

    #[test]
    fn table_cast_ignores_extra_columns_and_trims_trailing_empty_fields() {
        let mut no_log = |_message: &str| {};
        assert_eq!(
            table_cast_text("r\tc\tv\textra\n", "NA", &mut no_log),
            "\tc\nr\tv\n"
        );
        assert_eq!(table_cast_text("r\tc\t\t\n", "NA", &mut no_log), "\t\n");
        assert_eq!(table_cast_text("", "NA", &mut no_log), "\t\n");
    }

    #[test]
    fn table_cast_file_writes_output_and_reports_missing_input() {
        let input = temp_path("input.tsv");
        let output = temp_path("output.tsv");
        std::fs::write(&input, b"r1\tc1\tv1\nr1\tc2\tv2\n").unwrap();
        let mut logs = Vec::new();
        let result = table_cast(&input, Some(&output), "NA", &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(result, "\tc1\tc2\nr1\tv1\tv2\n");
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            "\tc1\tc2\nr1\tv1\tv2\n"
        );
        assert_eq!(
            logs,
            vec![format!("[TableCast] Wrote {}", output.display())]
        );

        let missing = temp_path("missing.tsv");
        assert_eq!(
            table_cast(&missing, None, "NA", &mut |_| {}).unwrap_err(),
            format!("Input table not found: {}", missing.display())
        );
        let _ = std::fs::remove_file(input);
        let _ = std::fs::remove_file(output);
    }
}
