use std::collections::HashMap;
use std::fs;
use std::path::Path;
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::java_collections::JavaStringSet;
use super::python_numeric::parse_python_float;
use super::table_cast::{py_splitlines, python_repr};
use super::tau_calc::java_double_to_string;

const PREFIX: &str = "[ColCollapse]";
const TYPES: [&str; 6] = ["Mean", "Sum", "Max", "Min", "Var", "Std"];

fn parse_float(text: &str) -> Option<f64> {
    let lowered = text.trim().to_ascii_lowercase();
    match lowered.as_str() {
        "inf" | "+inf" | "infinity" | "+infinity" => Some(f64::INFINITY),
        "-inf" | "-infinity" => Some(f64::NEG_INFINITY),
        "nan" | "+nan" | "-nan" => Some(f64::NAN),
        _ => parse_python_float(text),
    }
}

fn sum(values: &[f64]) -> f64 {
    let mut total = 0.0;
    for value in values {
        if value.is_nan() {
            continue;
        }
        total += value;
    }
    total
}

fn mean(values: &[f64]) -> f64 {
    if values.is_empty() {
        return f64::NAN;
    }
    let mut size = values.iter().filter(|value| !value.is_nan()).count();
    if size == 0 {
        size = 1;
    }
    sum(values) / size as f64
}

fn maximum(values: &[f64]) -> f64 {
    let Some((&first, rest)) = values.split_first() else {
        return f64::NAN;
    };
    let mut maximum = first;
    for &value in rest {
        if value.is_nan() || !(maximum < value) {
            continue;
        }
        maximum = value;
    }
    maximum
}

fn minimum(values: &[f64]) -> f64 {
    let Some((&first, rest)) = values.split_first() else {
        return f64::NAN;
    };
    let mut minimum = first;
    for &value in rest {
        if !(minimum > value) {
            continue;
        }
        minimum = value;
    }
    minimum
}

fn variance(values: &[f64]) -> f64 {
    if values.is_empty() {
        return f64::NAN;
    }
    let mean = mean(values);
    let mut squares = 0.0;
    for &value in values {
        let difference = value - mean;
        let square = difference * difference;
        if square.is_nan() {
            continue;
        }
        squares += square;
    }
    squares / (values.len() - 1) as f64
}

fn standard_deviation(values: &[f64]) -> f64 {
    if values.is_empty() {
        return f64::NAN;
    }
    let mean = mean(values);
    let mut reported = false;
    let mut squares = 0.0;
    let mut count = 0usize;
    for &value in values {
        if !reported && value.is_nan() {
            reported = true;
            continue;
        }
        let difference = value - mean;
        let square = difference * difference;
        count += 1;
        if square.is_nan() {
            continue;
        }
        squares += square;
    }
    if squares == 0.0 {
        return 0.0;
    }
    (squares / (count - 1) as f64).sqrt()
}

fn aggregate(values: &[f64], collapse_type: &str) -> Result<f64, String> {
    match collapse_type {
        "Mean" => Ok(mean(values)),
        "Sum" => Ok(sum(values)),
        "Max" => Ok(maximum(values)),
        "Min" => Ok(minimum(values)),
        "Var" => Ok(variance(values)),
        "Std" => Ok(standard_deviation(values)),
        _ => Err(format!("Unknown collapse type: {collapse_type}")),
    }
}

struct GroupSamples {
    name: String,
    samples: JavaStringSet,
}

pub(crate) fn table_column_collapse_text(
    text: &str,
    group_text: &str,
    collapse_type: &str,
    log: &mut dyn FnMut(&str),
) -> Result<String, String> {
    if !TYPES.contains(&collapse_type) {
        return Err(format!("Unknown collapse type: {collapse_type}"));
    }

    let mut groups: Vec<GroupSamples> = Vec::new();
    let mut group_indexes: HashMap<String, usize> = HashMap::new();
    for line in py_splitlines(group_text) {
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 2 {
            let excerpt: String = line.chars().take(60).collect();
            log(&format!(
                "{PREFIX} Skip map line: {}",
                python_repr(&excerpt)
            ));
            continue;
        }
        let sample = columns[0];
        let group = columns[1];
        let index = match group_indexes.get(group) {
            Some(index) => *index,
            None => {
                let index = groups.len();
                groups.push(GroupSamples {
                    name: group.to_string(),
                    samples: JavaStringSet::new(),
                });
                group_indexes.insert(group.to_string(), index);
                index
            }
        };
        groups[index].samples.add(sample);
    }

    let lines = py_splitlines(text);
    let Some(header_line) = lines.first() else {
        return Err("The input table is empty.".to_string());
    };
    let column_names: Vec<&str> = header_line.split('\t').collect();
    let mut sample_columns: HashMap<&str, usize> = HashMap::new();
    for (index, name) in column_names.iter().enumerate() {
        sample_columns.insert(*name, index);
    }

    let mut output: Vec<String> = Vec::with_capacity(lines.len());
    output.push(format!(
        "\t{}",
        groups
            .iter()
            .map(|group| group.name.as_str())
            .collect::<Vec<_>>()
            .join("\t")
    ));
    for line in &lines[1..] {
        let columns: Vec<&str> = line.split('\t').collect();
        let gene = columns.first().copied().unwrap_or("");
        let mut cells = Vec::with_capacity(groups.len());
        for group in &groups {
            let mut values = Vec::new();
            for sample in group.samples.iteration_order() {
                let Some(&column) = sample_columns.get(sample.as_str()) else {
                    return Err(format!(
                        "Sample {} is not a column of the table.",
                        python_repr(&sample)
                    ));
                };
                let Some(text) = columns.get(column) else {
                    return Err(format!(
                        "Row has no column for sample {}.",
                        python_repr(&sample)
                    ));
                };
                let Some(value) = parse_float(text) else {
                    return Err(format!(
                        "could not convert string to float: {}",
                        python_repr(text)
                    ));
                };
                values.push(value);
            }
            cells.push(java_double_to_string(aggregate(&values, collapse_type)?));
        }
        output.push(format!("{gene}\t{}", cells.join("\t")));
    }
    Ok(output.into_iter().map(|line| format!("{line}\n")).collect())
}

pub(crate) fn table_column_collapse<F>(
    in_path: &Path,
    group_path: &Path,
    out_path: Option<&Path>,
    collapse_type: &str,
    log: &mut F,
) -> Result<String, String>
where
    F: FnMut(&str),
{
    if !in_path.is_file() {
        return Err(format!("Input table not found: {}", in_path.display()));
    }
    if !group_path.is_file() {
        return Err(format!("Group map not found: {}", group_path.display()));
    }
    let input_bytes = fs::read(in_path).map_err(|error| error.to_string())?;
    let group_bytes = fs::read(group_path).map_err(|error| error.to_string())?;
    let input_text = String::from_utf8_lossy(&input_bytes);
    let group_text = String::from_utf8_lossy(&group_bytes);
    let mut emit = |message: &str| log(message);
    let result = table_column_collapse_text(&input_text, &group_text, collapse_type, &mut emit)?;
    if let Some(out_path) = out_path {
        fs::write(out_path, result.as_bytes()).map_err(|error| error.to_string())?;
        log(&format!("{PREFIX} Wrote {}", out_path.display()));
    }
    Ok(result)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Table Column Collapse page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let group_entry = widget::<gtk::Entry>(builder, "group_entry")?;
    let group_btn = widget::<gtk::Button>(builder, "group_btn")?;
    let type_dropdown = widget::<gtk::DropDown>(builder, "type_dropdown")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;

    super::file_chooser::bind_entry_chooser(
        &input_btn,
        &input_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Input Table",
    );
    super::file_chooser::bind_entry_chooser(
        &group_btn,
        &group_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Sample-to-Group Map",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Collapsed Table",
    );
    for entry in [&input_entry, &group_entry, &output_entry] {
        add_drop_target(entry);
    }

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
        let group_path = group_entry.text().trim().to_string();
        if group_path.is_empty() || !Path::new(&group_path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a sample-to-group map."),
            );
            return;
        }
        let out_path = output_entry.text().trim().to_string();
        let selected = type_dropdown.selected();
        let collapse_type = TYPES
            .get(selected as usize)
            .copied()
            .unwrap_or("Mean")
            .to_string();
        append_log(
            &log_textview,
            &format!("{PREFIX} Collapsing {in_path} by {collapse_type} ..."),
        );

        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        let out_path_for_done = out_path.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                let output = if out_path.is_empty() {
                    None
                } else {
                    Some(Path::new(&out_path))
                };
                table_column_collapse(
                    Path::new(&in_path),
                    Path::new(&group_path),
                    output,
                    &collapse_type,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let mut heading = "# Table Column Collapse\n".to_string();
                    if !out_path_for_done.is_empty() {
                        heading.push_str(&format!("Output: {out_path_for_done}\n\n"));
                    }
                    set_result(&result_view, &format!("{heading}{result}"));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Table Column Collapse\n\nError:\n{error}\n"),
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
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-column-collapse-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    const TABLE: &str =
        "Gene\tS1\tS2\tS3\tS4\tS5\nr1\t1\t2\t3\t4\t5\nr2\tnan\t2\t3\t4\t5\nr3\t5\t4\t3\t2\t1\n";
    const GROUPS: &str = "S1\tA\nS2\tA\nS5\tA\nS3\tB\nS4\tB\nS2\tA\nbadline\n";

    #[test]
    fn aggregations_match_python_reference() {
        let expected = [
            (
                "Mean",
                "\tA\tB\nr1\t2.6666666666666665\t3.5\nr2\t3.5\t3.5\nr3\t3.3333333333333335\t2.5\n",
            ),
            ("Sum", "\tA\tB\nr1\t8.0\t7.0\nr2\t7.0\t7.0\nr3\t10.0\t5.0\n"),
            ("Max", "\tA\tB\nr1\t5.0\t4.0\nr2\t5.0\t4.0\nr3\t5.0\t3.0\n"),
            ("Min", "\tA\tB\nr1\t1.0\t3.0\nr2\t2.0\t3.0\nr3\t1.0\t2.0\n"),
            (
                "Var",
                "\tA\tB\nr1\t4.333333333333334\t0.5\nr2\t2.25\t0.5\nr3\t4.333333333333334\t0.5\n",
            ),
            (
                "Std",
                "\tA\tB\nr1\t2.081665999466133\t0.7071067811865476\nr2\t2.1213203435596424\t0.7071067811865476\nr3\t2.081665999466133\t0.7071067811865476\n",
            ),
        ];
        for (collapse_type, expected) in expected {
            let mut logs = Vec::new();
            let result = table_column_collapse_text(TABLE, GROUPS, collapse_type, &mut |message| {
                logs.push(message.to_string())
            })
            .unwrap();
            assert_eq!(result, expected, "{collapse_type}");
            assert_eq!(logs, vec!["[ColCollapse] Skip map line: 'badline'"]);
        }
    }

    #[test]
    fn sample_order_follows_java_hash_set_after_resize() {
        let header = format!(
            "Gene\t{}",
            (1..=15)
                .map(|index| format!("S{index}"))
                .collect::<Vec<_>>()
                .join("\t")
        );
        let row = format!(
            "r1\t{}",
            (1..=15)
                .map(|index| match index {
                    1 => "1.0".to_string(),
                    3 => "1e+16".to_string(),
                    5 => "-1e+16".to_string(),
                    _ => "0.0".to_string(),
                })
                .collect::<Vec<_>>()
                .join("\t")
        );
        let groups = (1..=15)
            .map(|index| format!("S{index}\t{}", if index % 2 == 0 { "A" } else { "B" }))
            .collect::<Vec<_>>()
            .join("\n");
        let result = table_column_collapse_text(
            &format!("{header}\n{row}\n"),
            &format!("{groups}\n"),
            "Mean",
            &mut |_| {},
        )
        .unwrap();
        assert_eq!(result, "\tB\tA\nr1\t0.125\t0.0\n");
    }

    #[test]
    fn file_wrapper_writes_output_and_reports_missing_samples() {
        let work = temp_dir("files");
        let input = work.join("table.tsv");
        let groups = work.join("groups.tsv");
        let output = work.join("out.tsv");
        fs::write(&input, TABLE).unwrap();
        fs::write(&groups, GROUPS).unwrap();
        let mut logs = Vec::new();
        let result =
            table_column_collapse(&input, &groups, Some(&output), "Mean", &mut |message| {
                logs.push(message.to_string())
            })
            .unwrap();
        assert_eq!(fs::read_to_string(&output).unwrap(), result);
        assert!(logs.iter().any(|line| line.contains("Wrote")));

        fs::write(&groups, "S9\tA\n").unwrap();
        let error = table_column_collapse(&input, &groups, None, "Mean", &mut |_| {}).unwrap_err();
        assert_eq!(error, "Sample 'S9' is not a column of the table.");
        let _ = fs::remove_dir_all(work);
    }
}
