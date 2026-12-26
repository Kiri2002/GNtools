use std::collections::HashMap;
use std::collections::hash_map::Entry;
use std::path::Path;
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::table_cast::{py_splitlines, python_repr, split_tab};

const PREFIX: &str = "[Append]";

fn build_key_map<F>(
    lines: &[&str],
    key_index: usize,
    skip_index: usize,
    source_name: &str,
    log: &mut F,
) -> HashMap<String, String>
where
    F: FnMut(&str),
{
    let mut mapping: HashMap<String, String> = HashMap::new();
    for line in lines {
        let columns = split_tab(line);
        if columns.len() <= key_index {
            let excerpt: String = line.chars().take(60).collect();
            log(&format!(
                "{PREFIX} Warning: {source_name} has fewer than {} columns: {}",
                key_index + 1,
                python_repr(&excerpt)
            ));
            continue;
        }
        let key = columns[key_index].to_string();
        let joined = columns
            .iter()
            .enumerate()
            .filter(|(index, _)| *index != skip_index)
            .map(|(_, column)| *column)
            .collect::<Vec<_>>()
            .join("\t");
        match mapping.entry(key) {
            Entry::Occupied(mut entry) => {
                entry.get_mut().push(';');
                entry.get_mut().push_str(&joined);
            }
            Entry::Vacant(entry) => {
                entry.insert(joined);
            }
        }
    }
    mapping
}

pub fn table_append_text<F>(
    text1: &str,
    text2: &str,
    index1: usize,
    index2: usize,
    log: &mut F,
) -> String
where
    F: FnMut(&str),
{
    let mapping = build_key_map(&py_splitlines(text2), index2, index1, "second table", log);
    let mut output = String::new();
    for line in py_splitlines(text1) {
        let columns = split_tab(line);
        if columns.len() <= index1 {
            let excerpt: String = line.chars().take(60).collect();
            log(&format!(
                "{PREFIX} Warning: first table has fewer than {} columns: {}",
                index1 + 1,
                python_repr(&excerpt)
            ));
            continue;
        }
        output.push_str(line);
        output.push('\t');
        output.push_str(
            mapping
                .get(columns[index1])
                .map(String::as_str)
                .unwrap_or(""),
        );
        output.push('\n');
    }
    output
}

pub fn table_append<F>(
    in1: &Path,
    in2: &Path,
    index1: usize,
    index2: usize,
    out_path: Option<&Path>,
    log: &mut F,
) -> Result<String, String>
where
    F: FnMut(&str),
{
    if !in1.is_file() {
        return Err(format!("First table not found: {}", in1.display()));
    }
    if !in2.is_file() {
        return Err(format!("Second table not found: {}", in2.display()));
    }
    let bytes1 = std::fs::read(in1).map_err(|error| error.to_string())?;
    let bytes2 = std::fs::read(in2).map_err(|error| error.to_string())?;
    let text1 = String::from_utf8_lossy(&bytes1);
    let text2 = String::from_utf8_lossy(&bytes2);
    let result = table_append_text(&text1, &text2, index1, index2, log);
    if let Some(out_path) = out_path {
        std::fs::write(out_path, result.as_bytes()).map_err(|error| error.to_string())?;
        log(&format!("{PREFIX} Wrote {}", out_path.display()));
    }
    Ok(result)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Table Append page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input1_entry = widget::<gtk::Entry>(builder, "input1_entry")?;
    let input1_btn = widget::<gtk::Button>(builder, "input1_btn")?;
    let input2_entry = widget::<gtk::Entry>(builder, "input2_entry")?;
    let input2_btn = widget::<gtk::Button>(builder, "input2_btn")?;
    let index1_spin = widget::<gtk::SpinButton>(builder, "index1_spin")?;
    let index2_spin = widget::<gtk::SpinButton>(builder, "index2_spin")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_file_chooser(
        &input1_btn,
        &input1_entry,
        window,
        false,
        "Select First Table",
    );
    bind_file_chooser(
        &input2_btn,
        &input2_entry,
        window,
        false,
        "Select Second Table",
    );
    bind_file_chooser(
        &output_btn,
        &output_entry,
        window,
        true,
        "Save Appended Table",
    );
    add_drop_target(&input1_entry);
    add_drop_target(&input2_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let in1 = input1_entry.text().trim().to_string();
        if in1.is_empty() || !Path::new(&in1).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the first table file."),
            );
            return;
        }
        let in2 = input2_entry.text().trim().to_string();
        if in2.is_empty() || !Path::new(&in2).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the second table file."),
            );
            return;
        }
        let out_path = output_entry.text().trim().to_string();
        let index1 = index1_spin.value().max(0.0) as usize;
        let index2 = index2_spin.value().max(0.0) as usize;
        append_log(
            &log_textview,
            &format!("{PREFIX} {in1} (key {index1}) <- {in2} (key {index2}) ..."),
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
                table_append(
                    Path::new(&in1),
                    Path::new(&in2),
                    index1,
                    index2,
                    out_path,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let mut heading = "# Table Append\n".to_string();
                    if !out_path.is_empty() {
                        heading.push_str(&format!("Output: {out_path}\n\n"));
                    }
                    set_result(&result_view, &format!("{heading}{result}"));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Table Append\n\nError:\n{error}\n"),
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
            "gntools-rs-append-{}-{}-{}",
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
    fn table_append_matches_duplicate_key_and_column_skip_quirk() {
        let text1 = "name1\tid1\tA\nname2\tid2\tB\n";
        let text2 = "id1\tX\tY\nid1\tZ\tW\nid2\tP\tQ\n";
        let mut logs = Vec::new();
        let result = table_append_text(text1, text2, 1, 0, &mut |message| {
            logs.push(message.to_string())
        });
        assert_eq!(
            result,
            "name1\tid1\tA\tid1\tY;id1\tW\nname2\tid2\tB\tid2\tQ\n"
        );
        assert!(logs.is_empty());
    }

    #[test]
    fn table_append_warns_for_short_second_and_first_table_rows() {
        let mut logs = Vec::new();
        let result = table_append_text("k\tv\nshort\n", "a\tb\n", 1, 2, &mut |message| {
            logs.push(message.to_string())
        });
        assert_eq!(result, "k\tv\t\n");
        assert_eq!(
            logs,
            vec![
                "[Append] Warning: second table has fewer than 3 columns: 'a\\tb'".to_string(),
                "[Append] Warning: first table has fewer than 2 columns: 'short'".to_string(),
            ]
        );
    }

    #[test]
    fn table_append_file_writes_output_and_reports_missing_tables() {
        let first = temp_path("first.tsv");
        let second = temp_path("second.tsv");
        let output = temp_path("output.tsv");
        std::fs::write(&first, "name1\tid1\tA\nname2\tid2\tB\n").unwrap();
        std::fs::write(&second, "id1\tX\tY\nid2\tP\tQ\n").unwrap();
        let mut logs = Vec::new();
        let result = table_append(&first, &second, 1, 0, Some(&output), &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(result, "name1\tid1\tA\tid1\tY\nname2\tid2\tB\tid2\tQ\n");
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            "name1\tid1\tA\tid1\tY\nname2\tid2\tB\tid2\tQ\n"
        );
        assert_eq!(logs, vec![format!("[Append] Wrote {}", output.display())]);

        let missing = temp_path("missing.tsv");
        assert_eq!(
            table_append(&missing, &second, 0, 0, None, &mut |_| {}).unwrap_err(),
            format!("First table not found: {}", missing.display())
        );
        assert_eq!(
            table_append(&first, &missing, 0, 0, None, &mut |_| {}).unwrap_err(),
            format!("Second table not found: {}", missing.display())
        );
        let _ = std::fs::remove_file(first);
        let _ = std::fs::remove_file(second);
        let _ = std::fs::remove_file(output);
    }
}
