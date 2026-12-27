use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::expression_plot::read_matrix;
use super::heatmap::render_cubic_heatmap_png;

const PREFIX: &str = "[CubicHeatMap]";

#[derive(Debug, Clone)]
pub(crate) struct CubicHeatMapStats {
    pub out_path: String,
    pub rows: usize,
    pub columns: usize,
}

fn read_order(path: Option<&Path>) -> Result<Vec<String>, String> {
    let Some(path) = path else {
        return Ok(Vec::new());
    };
    if !path.is_file() {
        return Err(format!("Arrangement file not found: {}", path.display()));
    }
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let raw = String::from_utf8_lossy(&bytes);
    let normalized = raw.replace("\r\n", "\n").replace('\r', "\n");
    let mut order = Vec::new();
    for line in normalized.split('\n') {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        order.push(line.trim().to_string());
    }
    Ok(order)
}

fn reorder(items: &[String], order: &[String]) -> (Vec<String>, Vec<String>) {
    if order.is_empty() {
        return (items.to_vec(), Vec::new());
    }
    let item_set: HashSet<&str> = items.iter().map(String::as_str).collect();
    let order_set: HashSet<&str> = order.iter().map(String::as_str).collect();
    let wanted: Vec<String> = order
        .iter()
        .filter(|name| item_set.contains(name.as_str()))
        .cloned()
        .collect();
    let rest: Vec<String> = items
        .iter()
        .filter(|name| !order_set.contains(name.as_str()))
        .cloned()
        .collect();
    let missing: Vec<String> = order
        .iter()
        .filter(|name| !item_set.contains(name.as_str()))
        .cloned()
        .collect();
    let mut ordered = wanted;
    ordered.extend(rest);
    (ordered, missing)
}

fn ordered_values(
    columns: &[String],
    row_names: &[String],
    values: &[Vec<f64>],
    row_order: &[String],
    column_order: &[String],
) -> Result<Vec<Vec<f64>>, String> {
    let mut rows: HashMap<&str, &[f64]> = HashMap::new();
    for (name, row) in row_names.iter().zip(values.iter()) {
        rows.insert(name.as_str(), row.as_slice());
    }
    let mut column_indices: HashMap<&str, usize> = HashMap::new();
    for (index, name) in columns.iter().enumerate() {
        column_indices.entry(name.as_str()).or_insert(index);
    }
    let mut data = Vec::with_capacity(row_order.len());
    for row in row_order {
        let row_values = rows
            .get(row.as_str())
            .ok_or_else(|| format!("Row not found: {row}"))?;
        let mut data_row = Vec::with_capacity(column_order.len());
        for column in column_order {
            let index = column_indices
                .get(column.as_str())
                .ok_or_else(|| format!("Column not found: {column}"))?;
            data_row.push(row_values[*index]);
        }
        data.push(data_row);
    }
    Ok(data)
}

pub(crate) fn cubic_heatmap(
    matrix_path: &Path,
    out_png: &Path,
    row_order_path: Option<&Path>,
    column_order_path: Option<&Path>,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<CubicHeatMapStats, String> {
    if !matrix_path.is_file() {
        return Err(format!("Matrix not found: {}", matrix_path.display()));
    }
    let (columns, row_names, values) = read_matrix(matrix_path)?;
    let requested_rows = read_order(row_order_path)?;
    let requested_columns = read_order(column_order_path)?;
    let (row_order, missing_rows) = reorder(&row_names, &requested_rows);
    let (column_order, missing_columns) = reorder(&columns, &requested_columns);
    if !missing_rows.is_empty() {
        log(&format!(
            "{PREFIX} {} arranged row(s) absent",
            missing_rows.len()
        ));
    }
    if !missing_columns.is_empty() {
        log(&format!(
            "{PREFIX} {} arranged column(s) absent",
            missing_columns.len()
        ));
    }
    let data = ordered_values(&columns, &row_names, &values, &row_order, &column_order)?;
    render_cubic_heatmap_png(&column_order, &row_order, &data, out_png, title)?;
    let stats = CubicHeatMapStats {
        out_path: out_png.to_string_lossy().into_owned(),
        rows: row_order.len(),
        columns: column_order.len(),
    };
    log(&format!(
        "{PREFIX} {} row(s) x {} column(s)",
        stats.rows, stats.columns
    ));
    log(&format!("{PREFIX} Wrote {}", stats.out_path));
    Ok(stats)
}

fn resolve_output_path(matrix: &Path, output: &str) -> PathBuf {
    let output = output.trim();
    let mut path = if output.is_empty() || Path::new(output).is_dir() {
        let directory = if output.is_empty() {
            matrix
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .unwrap_or_else(|| Path::new("."))
        } else {
            Path::new(output)
        };
        directory.join("CubicHeatMap.png")
    } else {
        PathBuf::from(output)
    };
    if !path
        .to_string_lossy()
        .to_ascii_lowercase()
        .ends_with(".png")
    {
        let mut value = path.into_os_string();
        value.push(".png");
        path = PathBuf::from(value);
    }
    path
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Cubic HeatMap page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_button = widget::<gtk::Button>(builder, "input_btn")?;
    let row_order_entry = widget::<gtk::Entry>(builder, "row_order_entry")?;
    let row_order_button = widget::<gtk::Button>(builder, "row_order_btn")?;
    let column_order_entry = widget::<gtk::Entry>(builder, "column_order_entry")?;
    let column_order_button = widget::<gtk::Button>(builder, "column_order_btn")?;
    let title_entry = widget::<gtk::Entry>(builder, "title_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(&input_button, &input_entry, window, false, "Select Matrix");
    bind_file_chooser(
        &row_order_button,
        &row_order_entry,
        window,
        false,
        "Select Row Arrangement",
    );
    bind_file_chooser(
        &column_order_button,
        &column_order_entry,
        window,
        false,
        "Select Column Arrangement",
    );
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        true,
        "Save Cubic HeatMap PNG",
    );
    add_drop_target(&input_entry);
    add_drop_target(&row_order_entry);
    add_drop_target(&column_order_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let matrix_text = input_entry.text().trim().to_string();
        if matrix_text.is_empty() || !Path::new(&matrix_text).is_file() {
            append_log(&log_view, &format!("{PREFIX} Error: select a matrix."));
            return;
        }
        let row_order_text = row_order_entry.text().trim().to_string();
        let column_order_text = column_order_entry.text().trim().to_string();
        let row_order_path = if row_order_text.is_empty() {
            None
        } else {
            if !Path::new(&row_order_text).is_file() {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Error: row arrangement not found."),
                );
                return;
            }
            Some(PathBuf::from(&row_order_text))
        };
        let column_order_path = if column_order_text.is_empty() {
            None
        } else {
            if !Path::new(&column_order_text).is_file() {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Error: column arrangement not found."),
                );
                return;
            }
            Some(PathBuf::from(&column_order_text))
        };
        let matrix_path = PathBuf::from(&matrix_text);
        let output_path = resolve_output_path(&matrix_path, &output_entry.text());
        let title = title_entry.text().trim().to_string();
        append_log(&log_view, &format!("{PREFIX} Drawing {matrix_text} ..."));

        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                cubic_heatmap(
                    &matrix_path,
                    &output_path,
                    row_order_path.as_deref(),
                    column_order_path.as_deref(),
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_for_done,
                        &format!(
                            "# Cubic HeatMap\nRows: {}\nColumns: {}\nOutput: {}\n",
                            stats.rows, stats.columns, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# Cubic HeatMap\n\nError:\n{error}\n"),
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

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-cubic-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn png_dimensions(path: &Path) -> (u32, u32) {
        let bytes = fs::read(path).unwrap();
        assert!(bytes.starts_with(&[0x89, b'P', b'N', b'G', 0x0d, 0x0a, 0x1a, 0x0a]));
        (
            u32::from_be_bytes(bytes[16..20].try_into().unwrap()),
            u32::from_be_bytes(bytes[20..24].try_into().unwrap()),
        )
    }

    fn fixture(work: &Path) -> PathBuf {
        let path = work.join("cubic.tsv");
        fs::write(
            &path,
            "gene\tS1\tS2\tS3\tS4\nG1\t1\t2\t3\t4\nG2\t4\t3\t2\t1\nG3\t2\t2\t2\t2\nG4\t5\t1\t4\t2\nG5\t3\t5\t2\t4\n",
        )
        .unwrap();
        path
    }

    fn strings(values: &[&str]) -> Vec<String> {
        values.iter().map(|value| (*value).to_string()).collect()
    }

    #[test]
    fn order_files_and_reordering_match_python() {
        let work = temp_dir("order");
        let path = work.join("order.txt");
        fs::write(
            &path,
            "# comment\n\n  G4  \nMISSING\nG1\nG4\n # not a comment\n",
        )
        .unwrap();
        let order = read_order(Some(&path)).unwrap();
        assert_eq!(
            order,
            strings(&["G4", "MISSING", "G1", "G4", "# not a comment"])
        );
        assert_eq!(read_order(None).unwrap(), Vec::<String>::new());
        let error = read_order(Some(&work.join("missing.txt"))).unwrap_err();
        assert!(error.starts_with("Arrangement file not found: "));

        let items = strings(&["G1", "G2", "G3", "G4", "G5"]);
        let (ordered, missing) = reorder(&items, &strings(&["G4", "G1", "MISSING"]));
        assert_eq!(ordered, strings(&["G4", "G1", "G2", "G3", "G5"]));
        assert_eq!(missing, strings(&["MISSING"]));
        assert_eq!(reorder(&items, &[]), (items.clone(), Vec::new()));

        let duplicates = strings(&["A", "B", "A"]);
        let (ordered, missing) = reorder(&duplicates, &strings(&["A", "B"]));
        assert_eq!(ordered, strings(&["A", "B"]));
        assert!(missing.is_empty());
        let (ordered, missing) = reorder(&duplicates, &strings(&["A", "X", "A"]));
        assert_eq!(ordered, strings(&["A", "A", "B"]));
        assert_eq!(missing, strings(&["X"]));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn ordered_values_match_python_first_column_last_row_rules() {
        let columns = strings(&["A", "B", "A"]);
        let row_names = strings(&["R1", "R2", "R1"]);
        let values = vec![
            vec![1.0, 2.0, 3.0],
            vec![4.0, 5.0, 6.0],
            vec![7.0, 8.0, 9.0],
        ];
        let data = ordered_values(
            &columns,
            &row_names,
            &values,
            &strings(&["R1", "R2", "R1"]),
            &strings(&["A", "B"]),
        )
        .unwrap();
        assert_eq!(data, vec![vec![7.0, 8.0], vec![4.0, 5.0], vec![7.0, 8.0]]);
    }

    #[test]
    fn validation_and_output_paths_match_python() {
        let work = temp_dir("validate");
        let matrix = fixture(&work);
        let output = work.join("out.png");
        let error = cubic_heatmap(
            &work.join("missing.tsv"),
            &output,
            None,
            None,
            "Cubic HeatMap",
            &mut |_| {},
        )
        .unwrap_err();
        assert!(error.starts_with("Matrix not found: "));
        let missing_order = work.join("missing-order.txt");
        let error = cubic_heatmap(
            &matrix,
            &output,
            Some(&missing_order),
            None,
            "Cubic HeatMap",
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(
            error,
            format!("Arrangement file not found: {}", missing_order.display())
        );
        assert_eq!(
            resolve_output_path(&matrix, ""),
            work.join("CubicHeatMap.png")
        );
        assert_eq!(
            resolve_output_path(&matrix, &work.to_string_lossy()),
            work.join("CubicHeatMap.png")
        );
        assert_eq!(
            resolve_output_path(&matrix, &work.join("custom").to_string_lossy()),
            work.join("custom.png")
        );
        assert_eq!(
            resolve_output_path(&matrix, &work.join("custom.PNG").to_string_lossy()),
            work.join("custom.PNG")
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn cubic_heatmap_logs_missing_names_and_writes_png() {
        let work = temp_dir("plot");
        let matrix = fixture(&work);
        let row_order = work.join("rows.txt");
        let column_order = work.join("columns.txt");
        fs::write(&row_order, "G4\nMISSING\nG1\n").unwrap();
        fs::write(&column_order, "S3\nUNKNOWN\nS1\n").unwrap();
        let output = work.join("plot.png");
        let mut logs = Vec::new();
        let stats = cubic_heatmap(
            &matrix,
            &output,
            Some(&row_order),
            Some(&column_order),
            "Cubic Plot",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.rows, 5);
        assert_eq!(stats.columns, 4);
        assert_eq!(stats.out_path, output.to_string_lossy());
        assert_eq!(
            logs,
            vec![
                format!("{PREFIX} 1 arranged row(s) absent"),
                format!("{PREFIX} 1 arranged column(s) absent"),
                format!("{PREFIX} 5 row(s) x 4 column(s)"),
                format!("{PREFIX} Wrote {}", output.display()),
            ]
        );
        assert_eq!(png_dimensions(&output), (720, 450));
        let _ = fs::remove_dir_all(work);
    }
}
