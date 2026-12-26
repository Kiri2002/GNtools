use std::path::Path;
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::file_line_count::split_lines;

const PREFIX: &str = "[Clean]";

/// ASCII `\s` only, matching Python's `re.ASCII` blank-line check.
fn is_ascii_blank(line: &str) -> bool {
    line.chars()
        .all(|character| matches!(character, ' ' | '\t' | '\n' | '\r' | '\u{0b}' | '\u{0c}'))
}

/// Returns `(cleaned_line, invalid_characters)` for one input line.
pub fn clean_line(line: &str) -> (String, Vec<char>) {
    let mut output = String::with_capacity(line.len());
    let mut invalid = Vec::new();
    for character in line.chars() {
        let code = character as u32;
        if character == '\t' || (0x20..=0x7E).contains(&code) {
            output.push(character);
            continue;
        }
        invalid.push(character);
        // Java works on UTF-16 code units: non-BMP characters count twice.
        if code <= 0xFFFF {
            output.push('_');
        } else {
            output.push_str("__");
        }
    }
    (output, invalid)
}

pub fn clean_lines<F>(lines: &[String], log: &mut F) -> Vec<String>
where
    F: FnMut(&str),
{
    let mut cleaned = Vec::new();
    for (index, line) in lines.iter().enumerate() {
        if is_ascii_blank(line) {
            continue;
        }
        let (text, invalid) = clean_line(line);
        if let Some(shown) = invalid.first() {
            let number = index + 1;
            log(&format!(
                "{PREFIX} Invalid Char: [{shown}] at line:{number}"
            ));
            log(&format!("{PREFIX} {line}"));
        }
        cleaned.push(text);
    }
    cleaned
}

pub fn clean_file<F>(in_path: &Path, out_path: Option<&Path>, log: &mut F) -> Result<String, String>
where
    F: FnMut(&str),
{
    if !in_path.is_file() {
        return Err(format!("Input file not found: {}", in_path.display()));
    }
    let bytes = std::fs::read(in_path).map_err(|error| error.to_string())?;
    let decoded = String::from_utf8_lossy(&bytes);
    let lines: Vec<String> = split_lines(&decoded)
        .into_iter()
        .map(str::to_string)
        .collect();
    let cleaned = clean_lines(&lines, log);

    let mut text = String::new();
    for line in &cleaned {
        text.push_str(line);
        text.push('\n');
    }
    if let Some(out_path) = out_path {
        std::fs::write(out_path, text.as_bytes()).map_err(|error| error.to_string())?;
        log(&format!(
            "{PREFIX} Wrote {} line(s) to {}",
            cleaned.len(),
            out_path.display()
        ));
    } else {
        log(&format!(
            "{PREFIX} Kept {} of {} line(s)",
            cleaned.len(),
            lines.len()
        ));
    }
    Ok(text)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Invalid Char Clean page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_file_chooser(&input_btn, &input_entry, window, false, "Select Input File");
    bind_file_chooser(
        &output_btn,
        &output_entry,
        window,
        true,
        "Save Cleaned File",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let in_path = input_entry.text().trim().to_string();
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select an input text file."),
            );
            return;
        }
        let out_path = output_entry.text().trim().to_string();
        append_log(&log_textview, &format!("{PREFIX} Cleaning {in_path} ..."));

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
                clean_file(Path::new(&in_path), out_path, &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(text) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let mut heading = "# Invalid Char Clean\n".to_string();
                    if !out_path.is_empty() {
                        heading.push_str(&format!("Output: {out_path}\n\n"));
                    }
                    set_result(&result_view, &format!("{heading}{text}"));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Invalid Char Clean\n\nError:\n{error}\n"),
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
            "gntools-rs-clean-{}-{}-{}",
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
    fn clean_line_replaces_invalid_characters_and_counts_utf16_units() {
        assert_eq!(clean_line("a\tb"), ("a\tb".to_string(), Vec::new()));
        assert_eq!(clean_line("aé😀"), ("a___".to_string(), vec!['é', '😀']));
        assert_eq!(clean_line(" ~\u{7f}"), (" ~_".to_string(), vec!['\u{7f}']));
    }

    #[test]
    fn clean_lines_skips_ascii_blank_lines_and_logs_once_per_line() {
        let lines: Vec<String> = ["", "  \t", "a b", "a\tb", "xé", "\u{00a0}"]
            .into_iter()
            .map(str::to_string)
            .collect();
        let mut logs = Vec::new();
        let cleaned = clean_lines(&lines, &mut |message| logs.push(message.to_string()));
        assert_eq!(cleaned, vec!["a b", "a\tb", "x_", "_"]);
        assert_eq!(
            logs,
            vec![
                "[Clean] Invalid Char: [é] at line:5".to_string(),
                "[Clean] xé".to_string(),
                "[Clean] Invalid Char: [\u{00a0}] at line:6".to_string(),
                "[Clean] \u{00a0}".to_string(),
            ]
        );
    }

    #[test]
    fn clean_file_normalizes_newlines_and_replaces_invalid_utf8() {
        let path = temp_path("input.txt");
        std::fs::write(&path, b"a\xffb\r\n\r\n\t\nok\n").unwrap();
        let mut logs = Vec::new();
        let text = clean_file(&path, None, &mut |message| logs.push(message.to_string())).unwrap();
        assert_eq!(text, "a_b\nok\n");
        assert_eq!(
            logs,
            vec![
                "[Clean] Invalid Char: [\u{fffd}] at line:1".to_string(),
                "[Clean] a\u{fffd}b".to_string(),
                "[Clean] Kept 2 of 4 line(s)".to_string(),
            ]
        );
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn clean_file_writes_optional_output_and_reports_missing_input() {
        let input = temp_path("input.txt");
        let output = temp_path("output.txt");
        std::fs::write(&input, "aé\n\n\t\nok\n").unwrap();
        let mut logs = Vec::new();
        let text = clean_file(&input, Some(&output), &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(text, "a_\nok\n");
        assert_eq!(std::fs::read_to_string(&output).unwrap(), "a_\nok\n");
        assert_eq!(
            logs,
            vec![
                "[Clean] Invalid Char: [é] at line:1".to_string(),
                "[Clean] aé".to_string(),
                format!("[Clean] Wrote 2 line(s) to {}", output.display()),
            ]
        );

        let missing = temp_path("missing.txt");
        let error = clean_file(&missing, None, &mut |_| {}).unwrap_err();
        assert_eq!(
            error,
            format!("Input file not found: {}", missing.display())
        );
        let _ = std::fs::remove_file(input);
        let _ = std::fs::remove_file(output);
    }
}
