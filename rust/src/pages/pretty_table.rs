use std::path::Path;
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};
use regex::Regex;

use super::RunState;
use super::table_cast::{py_splitlines, python_repr};

const PREFIX: &str = "[PrettyTable]";

fn fix_gui_pattern(value: &str) -> String {
    value
        .replace("\\t", "\t")
        .replace("\\r", "\r")
        .replace("\\n", "\n")
}

fn split_regex_options(pattern: &Regex, line: &str, maxsplit: usize) -> Vec<Option<String>> {
    let mut parts: Vec<Option<String>> = Vec::new();
    let mut last = 0;
    let mut splits = 0;
    for captures in pattern.captures_iter(line) {
        if maxsplit != 0 && splits >= maxsplit {
            break;
        }
        let Some(whole) = captures.get(0) else {
            continue;
        };
        parts.push(Some(line[last..whole.start()].to_string()));
        for index in 1..captures.len() {
            parts.push(captures.get(index).map(|group| group.as_str().to_string()));
        }
        last = whole.end();
        splits += 1;
    }
    parts.push(Some(line[last..].to_string()));
    parts
}

fn split_columns(
    pattern: &Regex,
    line: &str,
    limit: usize,
    from_last: bool,
) -> Vec<Option<String>> {
    if limit == 0 {
        let mut columns = split_regex_options(pattern, line, 0);
        while matches!(columns.last(), Some(Some(value)) if value.is_empty()) {
            columns.pop();
        }
        return columns;
    }
    if !from_last {
        // Python's re.split treats maxsplit=0 as unlimited, so limit=1
        // also leaves the line unsplit.
        return split_regex_options(pattern, line, limit - 1);
    }

    let columns = split_regex_options(pattern, line, 0);
    let keep = limit - 1;
    if columns.len() > keep {
        let split_at = columns.len() - keep;
        let mut head = String::new();
        for column in &columns[..split_at] {
            head.push_str(column.as_deref().unwrap_or("null"));
        }
        let mut result = vec![Some(head)];
        result.extend(columns[split_at..].iter().cloned());
        result
    } else {
        let mut result = columns;
        result.resize(limit, Some(String::new()));
        result
    }
}

pub fn pretty_table_text(
    text: &str,
    in_sep: &str,
    out_sep: &str,
    limit: usize,
    from_last: bool,
) -> Result<String, String> {
    let output_sep = fix_gui_pattern(out_sep);
    let lines = py_splitlines(text);
    let mut pattern: Option<Regex> = None;
    let mut output = String::new();

    for line in &lines {
        if pattern.is_none() {
            pattern = Some(Regex::new(in_sep).map_err(|error| error.to_string())?);
        }
        let regex = pattern.as_ref().expect("separator regex was compiled");
        let columns = split_columns(regex, line, limit, from_last);
        let mut joined = String::new();
        for column in columns {
            joined.push_str(column.as_deref().unwrap_or("null"));
            joined.push_str(&output_sep);
        }
        if !joined.is_empty() {
            joined.pop();
        }
        output.push_str(&joined);
        output.push('\n');
    }
    Ok(output)
}

pub fn pretty_table<F>(
    in_path: &Path,
    out_path: Option<&Path>,
    in_sep: &str,
    out_sep: &str,
    limit: usize,
    from_last: bool,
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
    let result = pretty_table_text(&text, in_sep, out_sep, limit, from_last)?;
    if let Some(out_path) = out_path {
        std::fs::write(out_path, result.as_bytes()).map_err(|error| error.to_string())?;
        log(&format!("{PREFIX} Wrote {}", out_path.display()));
    }
    Ok(result)
}

enum InputSource {
    File(String),
    Paste(String),
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Pretty Table page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_notebook = widget::<gtk::Notebook>(builder, "input_notebook")?;
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let paste_textview = widget::<gtk::TextView>(builder, "paste_textview")?;
    let in_sep_entry = widget::<gtk::Entry>(builder, "in_sep_entry")?;
    let out_sep_entry = widget::<gtk::Entry>(builder, "out_sep_entry")?;
    let limit_spin = widget::<gtk::SpinButton>(builder, "limit_spin")?;
    let from_last_check = widget::<gtk::CheckButton>(builder, "from_last_check")?;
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
        "Save Pretty Table",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let mut in_sep = in_sep_entry.text().to_string();
        if in_sep.is_empty() {
            in_sep = "\\s+".to_string();
        }
        let mut out_sep = out_sep_entry.text().to_string();
        if out_sep.is_empty() {
            out_sep = "\\t".to_string();
        }
        let limit = limit_spin.value().max(0.0) as usize;
        let from_last = from_last_check.is_active();
        let out_path = output_entry.text().trim().to_string();
        let from_file = input_notebook.current_page() == Some(0);

        let source = if from_file {
            let in_path = input_entry.text().trim().to_string();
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
                    "{PREFIX} {in_path} (split {}, limit {limit}) ...",
                    python_repr(&in_sep)
                ),
            );
            InputSource::File(in_path)
        } else {
            let text = read_text(&paste_textview);
            if text.trim().is_empty() {
                append_log(
                    &log_textview,
                    &format!("{PREFIX} Error: paste a table first."),
                );
                return;
            }
            append_log(
                &log_textview,
                &format!(
                    "{PREFIX} Pasted text (split {}, limit {limit}) ...",
                    python_repr(&in_sep)
                ),
            );
            InputSource::Paste(text)
        };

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
                match source {
                    InputSource::File(in_path) => {
                        let out_for_worker = if out_for_worker.is_empty() {
                            None
                        } else {
                            Some(Path::new(&out_for_worker))
                        };
                        pretty_table(
                            Path::new(&in_path),
                            out_for_worker,
                            &in_sep_for_worker,
                            &out_sep_for_worker,
                            limit,
                            from_last,
                            &mut emit,
                        )
                    }
                    InputSource::Paste(text) => {
                        let result = pretty_table_text(
                            &text,
                            &in_sep_for_worker,
                            &out_sep_for_worker,
                            limit,
                            from_last,
                        )?;
                        if !out_for_worker.is_empty() {
                            std::fs::write(&out_for_worker, result.as_bytes())
                                .map_err(|error| error.to_string())?;
                            emit(&format!("{PREFIX} Wrote {out_for_worker}"));
                        }
                        Ok(result)
                    }
                }
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let mut heading = "# Pretty Table\n".to_string();
                    if !out_path.is_empty() {
                        heading.push_str(&format!("Output: {out_path}\n\n"));
                    }
                    set_result(&result_view, &format!("{heading}{result}"));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Pretty Table\n\nError:\n{error}\n"),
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
            "gntools-rs-pretty-{}-{}-{}",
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
    fn pretty_text_matches_python_defaults_and_separator_escapes() {
        assert_eq!(
            pretty_table_text("a  b\tc\nd e\n", "\\s+", "\\t", 0, false).unwrap(),
            "a\tb\tc\nd\te\n"
        );
        assert_eq!(
            pretty_table_text("a b\n\nc d\n", "\\s+", "\\t", 0, false).unwrap(),
            "a\tb\n\nc\td\n"
        );
        assert_eq!(
            pretty_table_text("#c  x\na b\n", "\\s+", "\\t", 0, false).unwrap(),
            "#c\tx\na\tb\n"
        );
        assert_eq!(
            pretty_table_text("a  b\nc\td\n", "\\s+", "\\t|\\n", 0, false).unwrap(),
            "a\t|\nb\t|\nc\t|\nd\t|\n"
        );
        assert_eq!(
            pretty_table_text("a b\n", "\\s+", "::", 0, false).unwrap(),
            "a::b:\n"
        );
        assert_eq!(pretty_table_text("", "\\s+", "\\t", 0, false).unwrap(), "");
        assert_eq!(
            pretty_table_text("\n", "\\s+", "\\t", 0, false).unwrap(),
            "\n"
        );
        assert!(pretty_table_text("", "[", "\\t", 0, false).is_ok());
        assert!(pretty_table_text("a b\n", "[", "\\t", 0, false).is_err());
    }

    #[test]
    fn pretty_text_limit_and_from_last_behaviour_match_python() {
        assert_eq!(
            pretty_table_text("a b c d\ne f\n", "\\s+", "\\t", 2, false).unwrap(),
            "a\tb c d\ne\tf\n"
        );
        assert_eq!(
            pretty_table_text("a b c d\n", "\\s+", "\\t", 1, false).unwrap(),
            "a\tb\tc\td\n"
        );
        assert_eq!(
            pretty_table_text("a b  \n", "\\s+", "\\t", 2, false).unwrap(),
            "a\tb  \n"
        );
        assert_eq!(
            pretty_table_text("a b c d\ne f\n", "\\s+", "\\t", 2, true).unwrap(),
            "abc\td\ne\tf\n"
        );
        assert_eq!(
            pretty_table_text("a b c d\n", "\\s+", "\\t", 1, true).unwrap(),
            "abcd\n"
        );
        assert_eq!(
            pretty_table_text("a b\n", "\\s+", "\\t", 3, true).unwrap(),
            "a\tb\t\n"
        );
        assert_eq!(
            pretty_table_text("b", "(a)|(b)", "\\t", 0, false).unwrap(),
            "\tnull\tb\n"
        );
        assert_eq!(
            pretty_table_text("a", "(x)?a", "\\t", 0, false).unwrap(),
            "\tnull\n"
        );
    }

    #[test]
    fn pretty_file_writes_output_and_reports_missing_input() {
        let input = temp_path("input.txt");
        let output = temp_path("output.txt");
        std::fs::write(&input, "a  b\tc\nd e\n").unwrap();
        let mut logs = Vec::new();
        let result = pretty_table(
            &input,
            Some(&output),
            "\\s+",
            "\\t",
            0,
            false,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(result, "a\tb\tc\nd\te\n");
        assert_eq!(std::fs::read_to_string(&output).unwrap(), result);
        assert_eq!(
            logs,
            vec![format!("[PrettyTable] Wrote {}", output.display())]
        );

        let missing = temp_path("missing.txt");
        assert_eq!(
            pretty_table(&missing, None, "\\s+", "\\t", 0, false, &mut |_| {},).unwrap_err(),
            format!("Input table not found: {}", missing.display())
        );
        let _ = std::fs::remove_file(input);
        let _ = std::fs::remove_file(output);
    }
}
