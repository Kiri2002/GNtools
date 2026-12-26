use std::collections::HashSet;
use std::path::Path;
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};
use regex::{Regex, RegexBuilder};

use super::RunState;
use super::table_cast::{py_splitlines, python_repr};
use super::table_column_select::{read_input_text, separator_pattern, split_regex};

const PREFIX: &str = "[ColBatch]";

#[allow(clippy::too_many_arguments)]
pub fn table_column_batch_select_text<F>(
    text: &str,
    patterns: &[String],
    separator: &str,
    match_mode: &str,
    case_sensitive: bool,
    sort_by_list: bool,
    log: &mut F,
) -> Result<String, String>
where
    F: FnMut(&str),
{
    if !matches!(match_mode, "Match" | "Contain") {
        return Err(format!("Unknown match mode: {match_mode}"));
    }

    let patterns: Vec<&str> = patterns
        .iter()
        .map(String::as_str)
        .filter(|value| !value.trim().is_empty())
        .collect();
    if patterns.is_empty() {
        return Err("The pattern list is empty.".to_string());
    }

    let mut compiled = Vec::with_capacity(patterns.len());
    for value in &patterns {
        compiled.push(
            RegexBuilder::new(value)
                .case_insensitive(!case_sensitive)
                .build()
                .map_err(|error| error.to_string())?,
        );
    }
    let separator_pattern =
        Regex::new(separator_pattern(separator)?).map_err(|error| error.to_string())?;

    let lines = py_splitlines(text);
    if lines.is_empty() {
        return Err("The input table is empty.".to_string());
    }
    let column_names = split_regex(&separator_pattern, lines[0]);

    let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); compiled.len()];
    let mut hit_columns: HashSet<usize> = HashSet::new();
    for (index, name) in column_names.iter().enumerate() {
        for (position, pattern) in compiled.iter().enumerate() {
            let matched = if match_mode == "Match" {
                pattern
                    .find(name)
                    .is_some_and(|m| m.start() == 0 && m.end() == name.len())
            } else {
                pattern.is_match(name)
            };
            if matched {
                buckets[position].push(index);
                hit_columns.insert(index);
                break;
            }
        }
    }
    if hit_columns.is_empty() {
        return Err("No column matched the pattern list.".to_string());
    }

    let ordered: Vec<usize> = if sort_by_list {
        buckets.into_iter().flatten().collect()
    } else {
        let mut ordered: Vec<usize> = hit_columns.into_iter().collect();
        ordered.sort_unstable();
        ordered
    };

    let mut output = String::new();
    let header: Vec<&str> = ordered
        .iter()
        .map(|&index| column_names[index].as_str())
        .collect();
    output.push_str(&header.join("\t"));
    output.push('\n');

    for line in &lines[1..] {
        let columns = split_regex(&separator_pattern, line);
        if let Some(&last) = ordered.last() {
            if last >= columns.len() {
                let excerpt: String = line.chars().take(60).collect();
                log(&format!(
                    "{PREFIX} Skip short line: {}",
                    python_repr(&excerpt)
                ));
                continue;
            }
        }
        // The Python page only checks the last ordered index before building
        // a row; an earlier out-of-range index raises IndexError. Report that
        // as an error instead of panicking.
        let mut cells = Vec::with_capacity(ordered.len());
        for &index in &ordered {
            let Some(cell) = columns.get(index) else {
                return Err("list index out of range".to_string());
            };
            cells.push(cell.as_str());
        }
        output.push_str(&cells.join("\t"));
        output.push('\n');
    }
    Ok(output)
}

#[allow(clippy::too_many_arguments)]
pub fn table_column_batch_select<F>(
    in_path: &Path,
    patterns: &[String],
    out_path: Option<&Path>,
    separator: &str,
    match_mode: &str,
    case_sensitive: bool,
    sort_by_list: bool,
    log: &mut F,
) -> Result<String, String>
where
    F: FnMut(&str),
{
    if !in_path.is_file() {
        return Err(format!("Input table not found: {}", in_path.display()));
    }
    let text = read_input_text(in_path)?;
    let result = table_column_batch_select_text(
        &text,
        patterns,
        separator,
        match_mode,
        case_sensitive,
        sort_by_list,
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
        .ok_or_else(|| format!("Table Column(Batch) Manipulate page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let sep_dropdown = widget::<gtk::DropDown>(builder, "sep_dropdown")?;
    let match_dropdown = widget::<gtk::DropDown>(builder, "match_dropdown")?;
    let case_check = widget::<gtk::CheckButton>(builder, "case_check")?;
    let sort_check = widget::<gtk::CheckButton>(builder, "sort_check")?;
    let patterns_textview = widget::<gtk::TextView>(builder, "patterns_textview")?;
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
        "Save Selected Columns",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let in_path = input_entry.text().trim().to_string();
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select an existing table file."),
            );
            return;
        }
        let patterns: Vec<String> = py_splitlines(&read_text(&patterns_textview))
            .into_iter()
            .filter(|line| !line.is_empty())
            .map(str::to_string)
            .collect();
        if patterns.is_empty() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: list at least one pattern."),
            );
            return;
        }
        let separator = match sep_dropdown.selected() {
            0 => "tab",
            1 => "comma",
            2 => "space",
            _ => "tab",
        }
        .to_string();
        let match_mode = match match_dropdown.selected() {
            1 => "Contain",
            _ => "Match",
        }
        .to_string();
        let case_sensitive = case_check.is_active();
        let sort_by_list = sort_check.is_active();
        let out_path = output_entry.text().trim().to_string();
        append_log(
            &log_textview,
            &format!(
                "{PREFIX} Selecting columns with {} pattern(s) ...",
                patterns.len()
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
                let out_path = if out_for_worker.is_empty() {
                    None
                } else {
                    Some(Path::new(&out_for_worker))
                };
                table_column_batch_select(
                    Path::new(&in_path),
                    &patterns,
                    out_path,
                    &separator,
                    &match_mode,
                    case_sensitive,
                    sort_by_list,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let mut heading = "# Table Column(Batch) Manipulate\n".to_string();
                    if !out_path.is_empty() {
                        heading.push_str(&format!("Output: {out_path}\n\n"));
                    }
                    set_result(&result_view, &format!("{heading}{result}"));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Table Column(Batch) Manipulate\n\nError:\n{error}\n"),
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
            "gntools-rs-colbatch-{}-{}-{}",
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
    fn batch_select_orders_and_first_match_ownership_match_python() {
        let text = "A\tB\tC\tD\n1\t2\t3\t4\n5\t6\t7\t8\n";
        let patterns = vec!["C".to_string(), "A".to_string()];
        let mut logs = Vec::new();
        assert_eq!(
            table_column_batch_select_text(
                text,
                &patterns,
                "tab",
                "Match",
                false,
                true,
                &mut |message| logs.push(message.to_string()),
            )
            .unwrap(),
            "C\tA\n3\t1\n7\t5\n"
        );
        assert!(logs.is_empty());
        assert_eq!(
            table_column_batch_select_text(
                text,
                &patterns,
                "tab",
                "Match",
                false,
                false,
                &mut |_| {},
            )
            .unwrap(),
            "A\tC\n1\t3\n5\t7\n"
        );
        assert_eq!(
            table_column_batch_select_text(
                text,
                &["c".to_string(), "a".to_string()],
                "tab",
                "Match",
                false,
                true,
                &mut |_| {},
            )
            .unwrap(),
            "C\tA\n3\t1\n7\t5\n"
        );
    }

    #[test]
    fn batch_select_match_modes_and_short_line_behavior_match_python() {
        assert_eq!(
            table_column_batch_select_text(
                "Alpha\tBeta\tC\n1\t2\t3\n",
                &["A".to_string(), "C".to_string()],
                "tab",
                "Contain",
                true,
                true,
                &mut |_| {},
            )
            .unwrap(),
            "Alpha\tC\n1\t3\n"
        );
        assert_eq!(
            table_column_batch_select_text(
                "Alpha\tBeta\tC\n1\t2\t3\n",
                &["A".to_string(), "C".to_string()],
                "tab",
                "Match",
                true,
                true,
                &mut |_| {},
            )
            .unwrap(),
            "C\n3\n"
        );

        let mut logs = Vec::new();
        assert_eq!(
            table_column_batch_select_text(
                "A\tB\tC\n1\t2\t3\n4\t5\n",
                &["A".to_string(), "C".to_string()],
                "tab",
                "Match",
                true,
                true,
                &mut |message| logs.push(message.to_string()),
            )
            .unwrap(),
            "A\tC\n1\t3\n"
        );
        assert_eq!(
            logs,
            vec!["[ColBatch] Skip short line: '4\\t5'".to_string()]
        );
        assert_eq!(
            table_column_batch_select_text(
                "A\tB\tC\n1\t2\t3\n4\t5\n",
                &["C".to_string(), "A".to_string()],
                "tab",
                "Match",
                true,
                true,
                &mut |_| {},
            )
            .unwrap_err(),
            "list index out of range"
        );
    }

    #[test]
    fn batch_select_reports_empty_and_invalid_inputs() {
        let text = "A\tB\n1\t2\n";
        assert_eq!(
            table_column_batch_select_text(text, &[], "tab", "Match", false, true, &mut |_| {},)
                .unwrap_err(),
            "The pattern list is empty."
        );
        assert_eq!(
            table_column_batch_select_text(
                text,
                &["   ".to_string()],
                "tab",
                "Match",
                false,
                true,
                &mut |_| {},
            )
            .unwrap_err(),
            "The pattern list is empty."
        );
        assert_eq!(
            table_column_batch_select_text(
                text,
                &["Z".to_string()],
                "tab",
                "Match",
                false,
                true,
                &mut |_| {},
            )
            .unwrap_err(),
            "No column matched the pattern list."
        );
        assert_eq!(
            table_column_batch_select_text(
                text,
                &["A".to_string()],
                "tab",
                "Nope",
                false,
                true,
                &mut |_| {},
            )
            .unwrap_err(),
            "Unknown match mode: Nope"
        );
        assert_eq!(
            table_column_batch_select_text(
                "",
                &["A".to_string()],
                "tab",
                "Match",
                false,
                true,
                &mut |_| {},
            )
            .unwrap_err(),
            "The input table is empty."
        );
    }

    #[test]
    fn batch_select_reads_gzip_and_writes_output() {
        use flate2::Compression;
        use flate2::write::GzEncoder;
        use std::io::Write;

        let input = temp_path("input.tsv.gz");
        let output = temp_path("output.tsv");
        let text = "A\tB\tC\n1\t2\t3\n4\t5\t6\n";
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(text.as_bytes()).unwrap();
        std::fs::write(&input, encoder.finish().unwrap()).unwrap();

        let mut logs = Vec::new();
        let result = table_column_batch_select(
            &input,
            &["C".to_string(), "A".to_string()],
            Some(&output),
            "tab",
            "Match",
            false,
            true,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(result, "C\tA\n3\t1\n6\t4\n");
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            "C\tA\n3\t1\n6\t4\n"
        );
        assert_eq!(logs, vec![format!("[ColBatch] Wrote {}", output.display())]);

        let missing = temp_path("missing.tsv");
        assert_eq!(
            table_column_batch_select(
                &missing,
                &["A".to_string()],
                None,
                "tab",
                "Match",
                false,
                true,
                &mut |_| {},
            )
            .unwrap_err(),
            format!("Input table not found: {}", missing.display())
        );
        let _ = std::fs::remove_file(input);
        let _ = std::fs::remove_file(output);
    }
}
