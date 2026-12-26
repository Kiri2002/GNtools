use std::collections::{HashMap, HashSet};
use std::num::IntErrorKind;
use std::path::Path;
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};
use regex::{Regex, RegexBuilder};

use super::RunState;
use super::table_cast::{py_splitlines, python_repr};
use super::table_column_select::{python_index, read_input_text, separator_pattern, split_regex};

const PREFIX: &str = "[RowManipulate]";
const CONDITIONS: [&str; 5] = ["Match", "Contain", "Equal", "Bigger", "Smaller"];
const MODES: [&str; 2] = ["Extract", "Filter"];

fn python_capitalize(value: &str) -> String {
    let mut characters = value.chars();
    let Some(first) = characters.next() else {
        return String::new();
    };
    let mut result: String = first.to_uppercase().collect();
    result.push_str(&characters.as_str().to_lowercase());
    result
}

fn parse_python_int(text: &str) -> Result<isize, String> {
    let cleaned: String = text.trim().chars().filter(|ch| *ch != '_').collect();
    match cleaned.parse::<isize>() {
        Ok(value) => Ok(value),
        Err(error) if matches!(error.kind(), IntErrorKind::PosOverflow) => Ok(isize::MAX),
        Err(error) if matches!(error.kind(), IntErrorKind::NegOverflow) => Ok(isize::MIN),
        Err(_) => Err(format!("invalid literal for int() with base 10: '{text}'")),
    }
}

fn parse_python_float(text: &str) -> Option<f64> {
    let trimmed = text.trim();
    if trimmed.is_empty() {
        return None;
    }
    let lowered = trimmed.to_ascii_lowercase();
    match lowered.as_str() {
        "inf" | "+inf" | "infinity" | "+infinity" => return Some(f64::INFINITY),
        "-inf" | "-infinity" => return Some(f64::NEG_INFINITY),
        "nan" | "+nan" | "-nan" => return Some(f64::NAN),
        _ => {}
    }
    let cleaned: String = trimmed.chars().filter(|ch| *ch != '_').collect();
    cleaned.parse::<f64>().ok()
}

fn numeric_match(value: &str, target: &str, condition: &str) -> bool {
    let (Some(number), Some(bound)) = (parse_python_float(value), parse_python_float(target))
    else {
        return false;
    };
    match condition {
        "Bigger" => number > bound,
        "Smaller" => number < bound,
        _ => number == bound,
    }
}

fn fullmatch(pattern: &Regex, value: &str) -> bool {
    pattern
        .find(value)
        .is_some_and(|m| m.start() == 0 && m.end() == value.len())
}

#[allow(clippy::too_many_arguments)]
pub fn table_row_manipulate_text<F>(
    text: &str,
    id_list: &[String],
    selected_column: &str,
    separator: &str,
    contain_header: bool,
    case_sensitive: bool,
    regex_flag: bool,
    sort_by_id: bool,
    condition: &str,
    mode: &str,
    comment_prefix: &str,
    log: &mut F,
) -> Result<String, String>
where
    F: FnMut(&str),
{
    let condition = python_capitalize(condition);
    let mode = python_capitalize(mode);
    if !CONDITIONS.contains(&condition.as_str()) {
        return Err(format!("Unknown condition: {condition}"));
    }
    if !MODES.contains(&mode.as_str()) {
        return Err(format!("Unknown mode: {mode}"));
    }
    let separator_pattern =
        Regex::new(separator_pattern(separator)?).map_err(|error| error.to_string())?;
    let lines = py_splitlines(text);
    let mut selected_index: isize = 0;
    let mut output: Vec<&str> = Vec::new();
    let mut start = 0;

    if contain_header {
        while start < lines.len() {
            let line = lines[start];
            start += 1;
            if line.trim().is_empty() || line.starts_with(comment_prefix) {
                continue;
            }
            let columns = split_regex(&separator_pattern, line);
            output.push(line);
            for (index, name) in columns.iter().enumerate() {
                if name == selected_column {
                    selected_index = index as isize;
                    break;
                }
            }
            break;
        }
    } else {
        let name = if selected_column.starts_with("Column") {
            selected_column.split_whitespace().nth(1).unwrap_or("0")
        } else {
            selected_column
        };
        selected_index = parse_python_int(name)?;
    }

    let mut compiled: Vec<(Regex, String)> = Vec::new();
    if !case_sensitive || regex_flag {
        for value in id_list {
            compiled.push((
                RegexBuilder::new(value)
                    .case_insensitive(!case_sensitive)
                    .build()
                    .map_err(|error| error.to_string())?,
                value.clone(),
            ));
        }
    }
    let required: HashSet<String> = if case_sensitive && !regex_flag {
        id_list.iter().cloned().collect()
    } else {
        HashSet::new()
    };

    let mut id2lines: HashMap<String, Vec<&str>> = HashMap::new();
    for &line in &lines[start..] {
        if line.trim().is_empty() || line.starts_with(comment_prefix) {
            continue;
        }
        let columns = split_regex(&separator_pattern, line);
        if selected_index >= columns.len() as isize {
            let excerpt: String = line.chars().take(60).collect();
            log(&format!(
                "{PREFIX} Skip short line: {}",
                python_repr(&excerpt)
            ));
            continue;
        }
        let Some(value_index) = python_index(selected_index, columns.len()) else {
            return Err("list index out of range".to_string());
        };
        let value = columns[value_index].as_str();
        let mut hit: Option<&str> = None;

        if condition == "Match" {
            if case_sensitive && !regex_flag {
                if required.contains(value) {
                    hit = Some(value);
                }
            } else {
                for (pattern, source) in &compiled {
                    if fullmatch(pattern, value) {
                        hit = Some(source.as_str());
                        break;
                    }
                }
            }
        } else if condition == "Contain" {
            if case_sensitive && !regex_flag {
                for entry in id_list {
                    if value.contains(entry.as_str()) {
                        hit = Some(entry.as_str());
                        break;
                    }
                }
            } else {
                for (pattern, source) in &compiled {
                    if pattern.is_match(value) {
                        hit = Some(source.as_str());
                        break;
                    }
                }
            }
        } else if let Some(target) = id_list.first() {
            if numeric_match(value, target, &condition) {
                hit = Some(target.as_str());
            }
        }

        if mode == "Extract" {
            let Some(hit) = hit else {
                continue;
            };
            if sort_by_id {
                id2lines.entry(hit.to_string()).or_default().push(line);
            } else {
                output.push(line);
            }
        } else if hit.is_none() {
            output.push(line);
        }
    }

    if sort_by_id && mode == "Extract" {
        for entry in id_list {
            if let Some(matching) = id2lines.get(entry.as_str()) {
                output.extend(matching.iter().copied());
            }
        }
    }

    let mut result = String::new();
    for line in output {
        result.push_str(line);
        result.push('\n');
    }
    Ok(result)
}

#[allow(clippy::too_many_arguments)]
pub fn table_row_manipulate<F>(
    in_path: &Path,
    id_list: &[String],
    selected_column: &str,
    out_path: Option<&Path>,
    separator: &str,
    contain_header: bool,
    case_sensitive: bool,
    regex_flag: bool,
    sort_by_id: bool,
    condition: &str,
    mode: &str,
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
    let result = table_row_manipulate_text(
        &text,
        id_list,
        selected_column,
        separator,
        contain_header,
        case_sensitive,
        regex_flag,
        sort_by_id,
        condition,
        mode,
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
        .ok_or_else(|| format!("Table Row Manipulate page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let column_entry = widget::<gtk::Entry>(builder, "column_entry")?;
    let sep_dropdown = widget::<gtk::DropDown>(builder, "sep_dropdown")?;
    let cond_dropdown = widget::<gtk::DropDown>(builder, "cond_dropdown")?;
    let mode_dropdown = widget::<gtk::DropDown>(builder, "mode_dropdown")?;
    let comment_entry = widget::<gtk::Entry>(builder, "comment_entry")?;
    let header_check = widget::<gtk::CheckButton>(builder, "header_check")?;
    let case_check = widget::<gtk::CheckButton>(builder, "case_check")?;
    let regex_check = widget::<gtk::CheckButton>(builder, "regex_check")?;
    let sort_check = widget::<gtk::CheckButton>(builder, "sort_check")?;
    let ids_textview = widget::<gtk::TextView>(builder, "ids_textview")?;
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
        "Save Selected Rows",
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
        let id_list: Vec<String> = py_splitlines(&read_text(&ids_textview))
            .into_iter()
            .filter(|line| !line.is_empty())
            .map(str::to_string)
            .collect();
        if id_list.is_empty() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: list at least one ID or value."),
            );
            return;
        }
        let selected_column = column_entry.text().trim().to_string();
        if selected_column.is_empty() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: name the selected column."),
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
        let condition = match cond_dropdown.selected() {
            0 => "Match",
            1 => "Contain",
            2 => "Equal",
            3 => "Bigger",
            4 => "Smaller",
            _ => "Match",
        }
        .to_string();
        let mode = if mode_dropdown.selected() == 1 {
            "Filter"
        } else {
            "Extract"
        }
        .to_string();
        let contain_header = header_check.is_active();
        let case_sensitive = case_check.is_active();
        let regex_flag = regex_check.is_active();
        let sort_by_id = sort_check.is_active();
        let comment_prefix = comment_entry.text().to_string();
        let out_path = output_entry.text().trim().to_string();
        append_log(
            &log_textview,
            &format!("{PREFIX} {mode} rows by {condition} on {selected_column} ..."),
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
                table_row_manipulate(
                    Path::new(&in_path),
                    &id_list,
                    &selected_column,
                    out_path,
                    &separator,
                    contain_header,
                    case_sensitive,
                    regex_flag,
                    sort_by_id,
                    &condition,
                    &mode,
                    &comment_prefix,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let mut heading = "# Table Row Manipulate\n".to_string();
                    if !out_path.is_empty() {
                        heading.push_str(&format!("Output: {out_path}\n\n"));
                    }
                    set_result(&result_view, &format!("{heading}{result}"));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Table Row Manipulate\n\nError:\n{error}\n"),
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
            "gntools-rs-rowmanip-{}-{}-{}",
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
        "#comment\nID\tName\tScore\na\tAlpha\t1\nb\tBeta\t2\nc\tAlpha\t3\nd\tDelta\t4\ne\tEps\n"
    }

    fn strings(values: &[&str]) -> Vec<String> {
        values.iter().map(|value| (*value).to_string()).collect()
    }

    #[allow(clippy::too_many_arguments)]
    fn run(
        text: &str,
        ids: &[&str],
        column: &str,
        contain_header: bool,
        case_sensitive: bool,
        regex_flag: bool,
        sort_by_id: bool,
        condition: &str,
        mode: &str,
    ) -> Result<String, String> {
        table_row_manipulate_text(
            text,
            &strings(ids),
            column,
            "tab",
            contain_header,
            case_sensitive,
            regex_flag,
            sort_by_id,
            condition,
            mode,
            "#",
            &mut |_| {},
        )
    }

    #[test]
    fn row_match_extract_sorts_and_filters_like_python() {
        assert_eq!(
            run(
                fixture(),
                &["c", "a", "x"],
                "ID",
                true,
                true,
                false,
                true,
                "Match",
                "Extract"
            )
            .unwrap(),
            "ID\tName\tScore\nc\tAlpha\t3\na\tAlpha\t1\n"
        );
        assert_eq!(
            run(
                fixture(),
                &["Alp"],
                "Name",
                true,
                true,
                false,
                true,
                "Contain",
                "Filter"
            )
            .unwrap(),
            "ID\tName\tScore\nb\tBeta\t2\nd\tDelta\t4\ne\tEps\n"
        );
        assert_eq!(
            run(
                "ID\tV\na\t1\nb\t2\nc\t3\n",
                &["a|b"],
                "ID",
                true,
                false,
                false,
                true,
                "Match",
                "Extract",
            )
            .unwrap(),
            "ID\tV\na\t1\nb\t2\n"
        );
        assert_eq!(
            run(
                "ID\tV\nA\tx\na\ty\n",
                &["^a$"],
                "ID",
                true,
                false,
                true,
                true,
                "Match",
                "Extract",
            )
            .unwrap(),
            "ID\tV\nA\tx\na\ty\n"
        );
    }

    #[test]
    fn row_numeric_and_headerless_selection_match_python() {
        assert_eq!(
            run(
                fixture(),
                &["2", "100"],
                "Score",
                true,
                true,
                false,
                true,
                "Bigger",
                "Extract"
            )
            .unwrap(),
            "ID\tName\tScore\nc\tAlpha\t3\nd\tDelta\t4\n"
        );
        let mut logs = Vec::new();
        let result = table_row_manipulate_text(
            fixture(),
            &strings(&["2"]),
            "Score",
            "tab",
            true,
            true,
            false,
            true,
            "Bigger",
            "Filter",
            "#",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(result, "ID\tName\tScore\na\tAlpha\t1\nb\tBeta\t2\n");
        assert_eq!(
            logs,
            vec!["[RowManipulate] Skip short line: 'e\\tEps'".to_string()]
        );
        assert_eq!(
            run(
                "ID\tName\tScore\na\tAlpha\t1\nb\tBeta\t2\n",
                &["1"],
                "Column 2",
                false,
                true,
                false,
                true,
                "Match",
                "Extract",
            )
            .unwrap(),
            "a\tAlpha\t1\n"
        );
        assert_eq!(
            run(
                "X\tY\na\tb\n",
                &["a"],
                "Nope",
                true,
                true,
                false,
                true,
                "Match",
                "Extract"
            )
            .unwrap(),
            "X\tY\na\tb\n"
        );
    }

    #[test]
    fn row_reports_invalid_condition_mode_and_column_name() {
        assert_eq!(
            run(
                fixture(),
                &["A"],
                "ID",
                true,
                true,
                false,
                true,
                "Nope",
                "Extract"
            )
            .unwrap_err(),
            "Unknown condition: Nope"
        );
        assert_eq!(
            run(
                fixture(),
                &["A"],
                "ID",
                true,
                true,
                false,
                true,
                "Match",
                "Nope"
            )
            .unwrap_err(),
            "Unknown mode: Nope"
        );
        assert_eq!(
            run(
                fixture(),
                &["A"],
                "ID",
                false,
                true,
                false,
                true,
                "Match",
                "Extract"
            )
            .unwrap_err(),
            "invalid literal for int() with base 10: 'ID'"
        );
    }

    #[test]
    fn row_reads_gzip_and_writes_output() {
        use flate2::Compression;
        use flate2::write::GzEncoder;
        use std::io::Write;

        let input = temp_path("input.tsv.gz");
        let output = temp_path("output.tsv");
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(fixture().as_bytes()).unwrap();
        std::fs::write(&input, encoder.finish().unwrap()).unwrap();

        let mut logs = Vec::new();
        let result = table_row_manipulate(
            &input,
            &strings(&["c", "a"]),
            "ID",
            Some(&output),
            "tab",
            true,
            true,
            false,
            true,
            "Match",
            "Extract",
            "#",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(result, "ID\tName\tScore\nc\tAlpha\t3\na\tAlpha\t1\n");
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            "ID\tName\tScore\nc\tAlpha\t3\na\tAlpha\t1\n"
        );
        assert_eq!(
            logs,
            vec![format!("[RowManipulate] Wrote {}", output.display())]
        );

        let missing = temp_path("missing.tsv");
        assert_eq!(
            table_row_manipulate(
                &missing,
                &strings(&["a"]),
                "ID",
                None,
                "tab",
                true,
                true,
                false,
                true,
                "Match",
                "Extract",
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
