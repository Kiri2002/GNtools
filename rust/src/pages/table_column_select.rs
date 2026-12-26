use std::collections::HashMap;
use std::fs::File;
use std::io::{BufReader, Read};
use std::path::Path;
use std::sync::mpsc;

use flate2::read::MultiGzDecoder;
use gtk::prelude::*;
use gtk::{gio, glib};
use regex::Regex;

use super::RunState;
use super::table_cast::{py_splitlines, python_repr};

const PREFIX: &str = "[ColumnSelect]";

/// Python `re.split` semantics with captured groups and trailing empties
/// removed, matching the page's `_split`.
pub(crate) fn split_regex(pattern: &Regex, line: &str) -> Vec<String> {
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

pub(crate) fn python_index(index: isize, length: usize) -> Option<usize> {
    if index >= 0 {
        let index = usize::try_from(index).ok()?;
        (index < length).then_some(index)
    } else {
        let distance = index.checked_abs()? as usize;
        (distance > 0 && distance <= length).then_some(length - distance)
    }
}

pub(crate) fn separator_pattern(separator: &str) -> Result<&'static str, String> {
    match separator {
        "tab" => Ok("\t"),
        "comma" => Ok(","),
        "space" => Ok(r"\s+"),
        other => Err(format!("Unsupported separator: {other}")),
    }
}

pub fn table_column_select_text<F>(
    text: &str,
    selected_columns: &[String],
    separator: &str,
    contain_header: bool,
    comment_prefix: &str,
    log: &mut F,
) -> Result<String, String>
where
    F: FnMut(&str),
{
    let pattern = Regex::new(separator_pattern(separator)?).map_err(|error| error.to_string())?;
    let lines = py_splitlines(text);
    let mut indices: Vec<isize> = Vec::new();
    let mut start = 0;
    let mut output = String::new();

    if contain_header {
        while start < lines.len() {
            let line = lines[start];
            start += 1;
            if line.trim().is_empty() || line.starts_with(comment_prefix) {
                continue;
            }
            let columns = split_regex(&pattern, line);
            let mut positions: HashMap<String, usize> = HashMap::new();
            for (index, name) in columns.iter().enumerate() {
                positions.insert(name.clone(), index);
            }
            let missing: Vec<&str> = selected_columns
                .iter()
                .filter(|name| !positions.contains_key(name.as_str()))
                .map(String::as_str)
                .collect();
            if !missing.is_empty() {
                return Err(format!("Unknown column name(s): {}", missing.join(", ")));
            }
            indices = selected_columns
                .iter()
                .map(|name| positions[name.as_str()] as isize)
                .collect();
            let header_cells: Vec<&str> = selected_columns
                .iter()
                .map(|name| {
                    let index = positions[name.as_str()];
                    columns[index].as_str()
                })
                .collect();
            output.push_str(&header_cells.join("\t"));
            output.push('\n');
            break;
        }
    } else {
        let spaces = Regex::new(r"\s+").map_err(|error| error.to_string())?;
        for name in selected_columns {
            if !name.starts_with("Column") {
                log(&format!(
                    "{PREFIX} Ignore unnamed column: {}",
                    python_repr(name)
                ));
                continue;
            }
            let parts: Vec<&str> = spaces.split(name).collect();
            let Some(token) = parts.get(1) else {
                log(&format!(
                    "{PREFIX} Ignore malformed column: {}",
                    python_repr(name)
                ));
                continue;
            };
            match token.parse::<isize>() {
                Ok(index) => indices.push(index),
                Err(_) => {
                    log(&format!(
                        "{PREFIX} Ignore malformed column: {}",
                        python_repr(name)
                    ));
                }
            }
        }
    }

    if indices.is_empty() {
        return Err("No column was selected.".to_string());
    }

    for line in &lines[start..] {
        if line.trim().is_empty() || line.starts_with(comment_prefix) {
            continue;
        }
        let columns = split_regex(&pattern, line);
        let mut cells: Vec<&str> = Vec::with_capacity(indices.len());
        let mut valid = true;
        for &index in &indices {
            match python_index(index, columns.len()) {
                Some(position) => cells.push(columns[position].as_str()),
                None => {
                    valid = false;
                    break;
                }
            }
        }
        if !valid {
            let excerpt: String = line.chars().take(60).collect();
            log(&format!(
                "{PREFIX} Skip short line: {}",
                python_repr(&excerpt)
            ));
            continue;
        }
        output.push_str(&cells.join("\t"));
        output.push('\n');
    }
    Ok(output)
}

pub(crate) fn read_input_text(path: &Path) -> Result<String, String> {
    if path.to_string_lossy().ends_with(".gz") {
        let file = File::open(path).map_err(|error| error.to_string())?;
        let mut decoder = MultiGzDecoder::new(BufReader::new(file));
        let mut bytes = Vec::new();
        decoder
            .read_to_end(&mut bytes)
            .map_err(|error| error.to_string())?;
        Ok(String::from_utf8_lossy(&bytes).into_owned())
    } else {
        let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
        Ok(String::from_utf8_lossy(&bytes).into_owned())
    }
}

pub fn table_column_select<F>(
    in_path: &Path,
    selected_columns: &[String],
    out_path: Option<&Path>,
    separator: &str,
    contain_header: bool,
    comment_prefix: &str,
    log: &mut F,
) -> Result<String, String>
where
    F: FnMut(&str),
{
    if !in_path.is_file() {
        return Err(format!("Input table not found: {}", in_path.display()));
    }
    let text = read_input_text(in_path)?;
    let result = table_column_select_text(
        &text,
        selected_columns,
        separator,
        contain_header,
        comment_prefix,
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
        .ok_or_else(|| format!("Table Column(Simple) Manipulate page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let sep_dropdown = widget::<gtk::DropDown>(builder, "sep_dropdown")?;
    let comment_entry = widget::<gtk::Entry>(builder, "comment_entry")?;
    let header_check = widget::<gtk::CheckButton>(builder, "header_check")?;
    let columns_textview = widget::<gtk::TextView>(builder, "columns_textview")?;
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
        let selected_columns: Vec<String> = py_splitlines(&read_text(&columns_textview))
            .into_iter()
            .map(str::trim)
            .filter(|line| !line.is_empty())
            .map(str::to_string)
            .collect();
        if selected_columns.is_empty() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: list at least one column name."),
            );
            return;
        }
        let out_path = output_entry.text().trim().to_string();
        let separator = match sep_dropdown.selected() {
            0 => "tab",
            1 => "comma",
            2 => "space",
            _ => "tab",
        }
        .to_string();
        let contain_header = header_check.is_active();
        let comment_prefix = comment_entry.text().to_string();
        append_log(
            &log_textview,
            &format!(
                "{PREFIX} Keeping {} column(s) of {in_path} ...",
                selected_columns.len()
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
                table_column_select(
                    Path::new(&in_path),
                    &selected_columns,
                    out_path,
                    &separator,
                    contain_header,
                    &comment_prefix,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let mut heading = "# Table Column(Simple) Manipulate\n".to_string();
                    if !out_path.is_empty() {
                        heading.push_str(&format!("Output: {out_path}\n\n"));
                    }
                    set_result(&result_view, &format!("{heading}{result}"));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Table Column(Simple) Manipulate\n\nError:\n{error}\n"),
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
            "gntools-rs-select-{}-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos(),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn header_fixture() -> &'static str {
        "#comment\nA\tB\tC\nx\t1\tp\ny\t2\tq\nz\t3\nshort\tx\n\n#comment\trow\n"
    }

    #[test]
    fn column_select_header_names_and_comments_match_python() {
        let selected = vec!["B".to_string(), "A".to_string()];
        let mut logs = Vec::new();
        let result = table_column_select_text(
            header_fixture(),
            &selected,
            "tab",
            true,
            "#",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(result, "B\tA\n1\tx\n2\ty\n3\tz\nx\tshort\n");
        assert!(logs.is_empty());

        assert_eq!(
            table_column_select_text(
                "A\tB\tA\nx\ty\tz\n",
                &["A".to_string()],
                "tab",
                true,
                "#",
                &mut |_| {},
            )
            .unwrap(),
            "A\nz\n"
        );
        assert_eq!(
            table_column_select_text(
                "A\tB\nx\ty\n",
                &["A".to_string(), "Z".to_string(), "Q".to_string()],
                "tab",
                true,
                "#",
                &mut |_| {},
            )
            .unwrap_err(),
            "Unknown column name(s): Z, Q"
        );
    }

    #[test]
    fn column_select_index_names_and_separators_match_python() {
        let mut logs = Vec::new();
        assert_eq!(
            table_column_select_text(
                "a\tb\tc\nd\te\tf\n",
                &["Column 2".to_string(), "Column 0".to_string()],
                "tab",
                false,
                "#",
                &mut |message| logs.push(message.to_string()),
            )
            .unwrap(),
            "c\ta\nf\td\n"
        );
        assert!(logs.is_empty());
        assert_eq!(
            table_column_select_text(
                "a\tb\nc\td\n",
                &["Column -1".to_string()],
                "tab",
                false,
                "#",
                &mut |_| {},
            )
            .unwrap(),
            "b\nd\n"
        );
        assert_eq!(
            table_column_select_text(
                "a,b,c\n1,2,3\n",
                &["c".to_string(), "a".to_string()],
                "comma",
                true,
                "#",
                &mut |_| {},
            )
            .unwrap(),
            "c\ta\n3\t1\n"
        );
        assert_eq!(
            table_column_select_text(
                "A   B\n1   2\n",
                &["B".to_string(), "A".to_string()],
                "space",
                true,
                "#",
                &mut |_| {},
            )
            .unwrap(),
            "B\tA\n2\t1\n"
        );
    }

    #[test]
    fn column_select_logs_ignored_names_and_short_lines() {
        let mut logs = Vec::new();
        let result = table_column_select_text(
            "a\tb\nc\td\n",
            &[
                "Nope".to_string(),
                "Column 2".to_string(),
                "Column x".to_string(),
                "Column 0".to_string(),
            ],
            "tab",
            false,
            "#",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(result, "");
        assert_eq!(
            logs,
            vec![
                "[ColumnSelect] Ignore unnamed column: 'Nope'".to_string(),
                "[ColumnSelect] Ignore malformed column: 'Column x'".to_string(),
                "[ColumnSelect] Skip short line: 'a\\tb'".to_string(),
                "[ColumnSelect] Skip short line: 'c\\td'".to_string(),
            ]
        );

        let mut logs = Vec::new();
        assert_eq!(
            table_column_select_text(
                "a\tb\n",
                &["Nope".to_string(), "Column x".to_string()],
                "tab",
                false,
                "#",
                &mut |message| logs.push(message.to_string()),
            )
            .unwrap_err(),
            "No column was selected."
        );
        assert_eq!(logs.len(), 2);
    }

    #[test]
    fn column_select_reads_gzip_and_writes_output() {
        use flate2::Compression;
        use flate2::write::GzEncoder;
        use std::io::Write;

        let input = temp_path("input.tsv.gz");
        let output = temp_path("output.tsv");
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(header_fixture().as_bytes()).unwrap();
        std::fs::write(&input, encoder.finish().unwrap()).unwrap();

        let mut logs = Vec::new();
        let result = table_column_select(
            &input,
            &["B".to_string(), "A".to_string()],
            Some(&output),
            "tab",
            true,
            "#",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(result, "B\tA\n1\tx\n2\ty\n3\tz\nx\tshort\n");
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            "B\tA\n1\tx\n2\ty\n3\tz\nx\tshort\n"
        );
        assert_eq!(
            logs,
            vec![format!("[ColumnSelect] Wrote {}", output.display())]
        );

        let missing = temp_path("missing.tsv");
        assert_eq!(
            table_column_select(
                &missing,
                &["A".to_string()],
                None,
                "tab",
                true,
                "#",
                &mut |_| {},
            )
            .unwrap_err(),
            format!("Input table not found: {}", missing.display())
        );
        let _ = std::fs::remove_file(input);
        let _ = std::fs::remove_file(output);
    }
}
