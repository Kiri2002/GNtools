use std::path::Path;
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};
use regex::{Captures, Regex};

use super::RunState;
use super::file_line_count::split_lines;
use super::table_cast::py_splitlines;

const PREFIX: &str = "[Replace]";

fn read_text(path: &Path) -> Result<String, String> {
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

fn build_replacement(replacement: &str, captures: &Captures<'_>) -> String {
    let characters: Vec<char> = replacement.chars().collect();
    let mut output = String::new();
    let mut index = 0;
    while index < characters.len() {
        let character = characters[index];
        if character == '\\' && index + 1 < characters.len() {
            output.push(characters[index + 1]);
            index += 2;
            continue;
        }
        if character == '$' && index + 1 < characters.len() {
            let mut cursor = index + 1;
            let mut digits = String::new();
            while cursor < characters.len() && characters[cursor].is_ascii_digit() {
                digits.push(characters[cursor]);
                cursor += 1;
            }
            if !digits.is_empty() {
                if let Ok(group) = digits.parse::<usize>() {
                    if let Some(value) = captures.get(group) {
                        output.push_str(value.as_str());
                    }
                }
                index = cursor;
                continue;
            }
        }
        output.push(character);
        index += 1;
    }
    output
}

fn apply_replacement(pattern: &Regex, replacement: &str, text: &str) -> String {
    let mut output = String::new();
    let mut last = 0;
    for captures in pattern.captures_iter(text) {
        let Some(whole) = captures.get(0) else {
            continue;
        };
        output.push_str(&text[last..whole.start()]);
        output.push_str(&build_replacement(replacement, &captures));
        last = whole.end();
    }
    output.push_str(&text[last..]);
    output
}

fn parse_replacement_map<F>(text: &str, full_word_match: bool, log: &mut F) -> Vec<(Regex, String)>
where
    F: FnMut(&str),
{
    let mut entries = Vec::new();
    for (index, line) in py_splitlines(text).into_iter().enumerate() {
        let line = line.trim_end_matches('\r');
        if line.trim().is_empty() {
            continue;
        }
        let mut parts = line.split('\t');
        let Some(pattern_text) = parts.next() else {
            continue;
        };
        let Some(replacement) = parts.next() else {
            log(&format!(
                "{PREFIX} Skip map line {}: no tab-separated replacement.",
                index + 1
            ));
            continue;
        };
        let pattern_source = if full_word_match {
            format!("\\b{pattern_text}\\b")
        } else {
            pattern_text.to_string()
        };
        match Regex::new(&pattern_source) {
            Ok(pattern) => entries.push((pattern, replacement.to_string())),
            Err(error) => log(&format!("{PREFIX} Skip map line {}: {error}", index + 1)),
        }
    }
    entries
}

fn replace_lines(lines: Vec<String>, entries: &[(Regex, String)]) -> Vec<String> {
    lines
        .into_iter()
        .map(|mut line| {
            for (pattern, replacement) in entries {
                line = apply_replacement(pattern, replacement, &line);
            }
            line
        })
        .collect()
}

pub fn batch_replace<F>(
    in_path: &Path,
    map_path: &Path,
    out_path: Option<&Path>,
    full_word_match: bool,
    log: &mut F,
) -> Result<String, String>
where
    F: FnMut(&str),
{
    if !in_path.is_file() {
        return Err(format!("Input file not found: {}", in_path.display()));
    }
    if !map_path.is_file() {
        return Err(format!("Replacement map not found: {}", map_path.display()));
    }
    let map_text = read_text(map_path)?;
    let entries = parse_replacement_map(&map_text, full_word_match, log);
    if entries.is_empty() {
        return Err("The replacement map has no usable entries.".to_string());
    }
    log(&format!("{PREFIX} {} replacement rule(s).", entries.len()));

    let input_text = read_text(in_path)?;
    let lines: Vec<String> = split_lines(&input_text)
        .into_iter()
        .map(str::to_string)
        .collect();
    let line_count = lines.len();
    let replaced = replace_lines(lines, &entries);
    let result: String = replaced
        .into_iter()
        .map(|line| format!("{line}\n"))
        .collect();

    if let Some(out_path) = out_path {
        std::fs::write(out_path, result.as_bytes()).map_err(|error| error.to_string())?;
        log(&format!(
            "{PREFIX} Wrote {line_count} line(s) to {}",
            out_path.display()
        ));
    } else {
        log(&format!("{PREFIX} Processed {line_count} line(s)."));
    }
    Ok(result)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Batch String Replace page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let map_entry = widget::<gtk::Entry>(builder, "map_entry")?;
    let map_btn = widget::<gtk::Button>(builder, "map_btn")?;
    let fullword_check = widget::<gtk::CheckButton>(builder, "fullword_check")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_file_chooser(&input_btn, &input_entry, window, false, "Select Input File");
    bind_file_chooser(
        &map_btn,
        &map_entry,
        window,
        false,
        "Select Replacement Map",
    );
    bind_file_chooser(
        &output_btn,
        &output_entry,
        window,
        true,
        "Save Replaced Text",
    );
    add_drop_target(&input_entry);
    add_drop_target(&map_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let in_path = input_entry.text().trim().to_string();
        let map_path = map_entry.text().trim().to_string();
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select an input text file."),
            );
            return;
        }
        if map_path.is_empty() || !Path::new(&map_path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a replacement map file."),
            );
            return;
        }
        let out_path = output_entry.text().trim().to_string();
        let full_word = fullword_check.is_active();
        append_log(
            &log_textview,
            &format!(
                "{PREFIX} {in_path} with map {map_path} (full word: {}) ...",
                if full_word { "True" } else { "False" }
            ),
        );

        let out_for_worker = out_path.clone();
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
                batch_replace(
                    Path::new(&in_path),
                    Path::new(&map_path),
                    out_for_worker,
                    full_word,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let mut heading = "# Batch String Replace\n".to_string();
                    if !out_path.is_empty() {
                        heading.push_str(&format!("Output: {out_path}\n\n"));
                    }
                    set_result(&result_view, &format!("{heading}{result}"));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Batch String Replace\n\nError:\n{error}\n"),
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
    use std::sync::atomic::{AtomicU64, Ordering};

    const INPUT: &str = "abc ab a b c foo foobar\nAbC c bar\nfoo_bar\n";
    const MAP: &str = concat!(
        "a\tX\n",
        "b\t$0$0\n",
        "(c)\t[$1]\n",
        "foo\tbar\n",
        "ab\t<$1>\\$0\n",
        "bar\tBAZ\n",
        "no-tab-line\n",
        "[\tbad\n",
        "d\ttrail\\\n",
        "e\t\\$1\n",
        "(a)(b)\t$2$1\n",
    );

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> std::path::PathBuf {
        let unique = format!(
            "gntools-rs-replace-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn run(
        input_text: &str,
        map_text: &str,
        full_word: bool,
    ) -> (Result<String, String>, Vec<String>) {
        let input = temp_path("input.txt");
        let map = temp_path("map.txt");
        std::fs::write(&input, input_text).unwrap();
        std::fs::write(&map, map_text).unwrap();
        let mut logs = Vec::new();
        let result = batch_replace(&input, &map, None, full_word, &mut |message| {
            logs.push(message.to_string())
        });
        let _ = std::fs::remove_file(input);
        let _ = std::fs::remove_file(map);
        (result, logs)
    }

    #[test]
    fn replace_full_word_rules_order_and_map_logs_match_python() {
        let (result, logs) = run(INPUT, MAP, true);
        assert_eq!(
            result.unwrap(),
            "abc <>$0 X bb [c] BAZ foobar\nAbC [c] BAZ\nfoo_bar\n"
        );
        assert_eq!(
            logs[0],
            "[Replace] Skip map line 7: no tab-separated replacement."
        );
        assert!(
            logs[1].starts_with("[Replace] Skip map line 8: "),
            "{:?}",
            logs[1]
        );
        assert_eq!(logs[2], "[Replace] 9 replacement rule(s).");
        assert_eq!(logs[3], "[Replace] Processed 3 line(s).");

        let (result, logs) = run(INPUT, MAP, false);
        assert_eq!(
            result.unwrap(),
            "Xbb[c] Xbb X bb [c] BAZ BAZbbXr\nAbbC [c] bbXr\nBAZ_bbXr\n"
        );
        assert_eq!(logs[2], "[Replace] 9 replacement rule(s).");
        assert_eq!(logs[3], "[Replace] Processed 3 line(s).");
    }

    #[test]
    fn replace_handles_backreferences_escapes_and_missing_groups() {
        let map = concat!(
            "(a)(b)\t$2$1\n",
            "d\ttrail\\\n",
            "e\t\\$1\n",
            "f\t$0$0\n",
            "g\t$9\n",
        );
        let (result, logs) = run("ab d e f g abc\n", map, true);
        assert_eq!(result.unwrap(), "ba trail\\ $1 ff  abc\n");
        assert_eq!(logs[0], "[Replace] 5 replacement rule(s).");
        assert_eq!(logs[1], "[Replace] Processed 1 line(s).");
    }

    #[test]
    fn replace_file_writes_output_and_reports_errors() {
        let input = temp_path("input.txt");
        let map = temp_path("map.txt");
        let output = temp_path("output.txt");
        std::fs::write(&input, "a\n\n").unwrap();
        std::fs::write(&map, "a\tX\n").unwrap();
        let mut logs = Vec::new();
        let result = batch_replace(&input, &map, Some(&output), true, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(result, "X\n\n");
        assert_eq!(std::fs::read_to_string(&output).unwrap(), result);
        assert_eq!(
            logs,
            vec![
                "[Replace] 1 replacement rule(s).".to_string(),
                format!("[Replace] Wrote 2 line(s) to {}", output.display()),
            ]
        );

        let missing = temp_path("missing.txt");
        assert_eq!(
            batch_replace(&missing, &map, None, true, &mut |_| {}).unwrap_err(),
            format!("Input file not found: {}", missing.display())
        );
        let missing_map = temp_path("missing.map");
        assert_eq!(
            batch_replace(&input, &missing_map, None, true, &mut |_| {}).unwrap_err(),
            format!("Replacement map not found: {}", missing_map.display())
        );
        std::fs::write(&map, "\n  \n").unwrap();
        let mut logs = Vec::new();
        assert_eq!(
            batch_replace(&input, &map, None, true, &mut |message| {
                logs.push(message.to_string())
            })
            .unwrap_err(),
            "The replacement map has no usable entries."
        );
        assert!(logs.is_empty());
        let _ = std::fs::remove_file(input);
        let _ = std::fs::remove_file(map);
        let _ = std::fs::remove_file(output);
    }
}
