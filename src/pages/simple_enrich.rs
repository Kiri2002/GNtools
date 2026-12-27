use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::hypergeom::{padjust, tbttools_hypergeom_pvalue};
use super::table_cast::py_splitlines;
use super::tau_calc::java_double_to_string;

const PREFIX: &str = "[SimpleEnrich]";

#[derive(Clone, Debug)]
pub(crate) struct SimpleEnrichStats {
    pub(crate) out_path: String,
    pub(crate) rows: usize,
    pub(crate) header: bool,
}

pub(crate) fn simple_enrich(
    in_table: &Path,
    out_table: &Path,
    selected_hit_index: i64,
    selected_anno_index: i64,
    total_hit_index: i64,
    total_anno_index: i64,
    header: bool,
    log: &mut dyn FnMut(&str),
) -> Result<SimpleEnrichStats, String> {
    if !in_table.is_file() {
        return Err(format!("Input table not found: {}", in_table.display()));
    }
    let indexes = [
        ("selected hit", selected_hit_index),
        ("selected annotation", selected_anno_index),
        ("total hit", total_hit_index),
        ("total annotation", total_anno_index),
    ];
    if indexes.iter().any(|(_, value)| *value < 0) {
        return Err("Column indexes must not be negative.".to_string());
    }
    let max_index = indexes.iter().map(|(_, value)| *value).max().unwrap_or(0);
    let bytes = fs::read(in_table).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let mut lines: Vec<&str> = py_splitlines(&text).to_vec();
    let header_line = if header {
        if lines.is_empty() {
            return Err("The input table is empty.".to_string());
        }
        let first = lines[0].to_string();
        lines.remove(0);
        Some(first)
    } else {
        None
    };
    if lines.is_empty() {
        return Err("The input table has no data rows.".to_string());
    }
    let indexes = [
        selected_hit_index as usize,
        selected_anno_index as usize,
        total_hit_index as usize,
        total_anno_index as usize,
    ];
    let required = max_index as usize + 1;
    let mut rows: Vec<(f64, String)> = Vec::new();
    for line in lines {
        if line.is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < required {
            return Err(format!(
                "Row has {} columns, but index {} was requested: {line}",
                columns.len(),
                max_index
            ));
        }
        let mut values = [0u64; 4];
        for (slot, index) in indexes.iter().enumerate() {
            let value = columns[*index]
                .trim()
                .parse::<u64>()
                .map_err(|_| format!("Non-integer count in row: {line}"))?;
            values[slot] = value;
        }
        let p_value = tbttools_hypergeom_pvalue(values[0], values[3], values[2], values[1]);
        rows.push((p_value, line.to_string()));
    }
    rows.sort_by(|left, right| {
        left.0
            .partial_cmp(&right.0)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let p_values: Vec<f64> = rows.iter().map(|(value, _)| *value).collect();
    let adjusted = padjust(&p_values);
    let file = File::create(out_table).map_err(|error| error.to_string())?;
    let mut writer = BufWriter::new(file);
    if let Some(header_line) = &header_line {
        writeln!(writer, "{header_line}\tp_value\tp_adjust(BH method)")
            .map_err(|error| error.to_string())?;
    }
    for ((p_value, line), adjusted) in rows.iter().zip(adjusted.iter()) {
        writeln!(
            writer,
            "{line}\t{}\t{}",
            java_double_to_string(*p_value),
            java_double_to_string(*adjusted)
        )
        .map_err(|error| error.to_string())?;
    }
    writer.flush().map_err(|error| error.to_string())?;
    log(&format!(
        "{PREFIX} Wrote {} row(s) to {}",
        rows.len(),
        out_table.display()
    ));
    Ok(SimpleEnrichStats {
        out_path: out_table.to_string_lossy().into_owned(),
        rows: rows.len(),
        header,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Simple Enrich page is missing widget #{name}"))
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

fn preview_file(path: &str, limit: usize) -> String {
    let Ok(bytes) = fs::read(path) else {
        return String::new();
    };
    String::from_utf8_lossy(&bytes)
        .chars()
        .take(limit)
        .collect()
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let header_check = widget::<gtk::CheckButton>(builder, "header_check")?;
    let selected_hit_spin = widget::<gtk::SpinButton>(builder, "selected_hit_spin")?;
    let selected_anno_spin = widget::<gtk::SpinButton>(builder, "selected_anno_spin")?;
    let total_hit_spin = widget::<gtk::SpinButton>(builder, "total_hit_spin")?;
    let total_anno_spin = widget::<gtk::SpinButton>(builder, "total_anno_spin")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &input_btn,
        &input_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Count Table",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Enrichment Table",
    );

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let in_table = input_entry.text().trim().to_string();
        if in_table.is_empty() || !Path::new(&in_table).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: set a valid input table."),
            );
            return;
        }
        let mut output = output_entry.text().trim().to_string();
        if output.is_empty() || Path::new(&output).is_dir() {
            let directory = if output.is_empty() {
                Path::new(&in_table)
                    .parent()
                    .filter(|parent| !parent.as_os_str().is_empty())
                    .map(|parent| parent.to_string_lossy().into_owned())
                    .unwrap_or_else(|| ".".to_string())
            } else {
                output.clone()
            };
            output = Path::new(&directory)
                .join("SimpleEnrich.out.xls")
                .to_string_lossy()
                .into_owned();
        }
        append_log(&log_textview, &format!("{PREFIX} Starting -> {output}"));
        let selected_hit = selected_hit_spin.value() as i64;
        let selected_anno = selected_anno_spin.value() as i64;
        let total_hit = total_hit_spin.value() as i64;
        let total_anno = total_anno_spin.value() as i64;
        let header = header_check.is_active();
        let input_for_worker = in_table.clone();
        let output_for_worker = PathBuf::from(&output);
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                simple_enrich(
                    Path::new(&input_for_worker),
                    &output_for_worker,
                    selected_hit,
                    selected_anno,
                    total_hit,
                    total_anno,
                    header,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(
                        &log_for_done,
                        &format!("{PREFIX} Done: {} row(s).", stats.rows),
                    );
                    let preview = preview_file(&stats.out_path, 200_000);
                    set_result(
                        &result_view,
                        &format!(
                            "# Simple Enrich\nRows: {}\nHeader: {}\nOutput: {}\n\n{preview}",
                            stats.rows,
                            if stats.header { "yes" } else { "no" },
                            stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Simple Enrich\n\nError:\n{error}\n"),
                    );
                }
            },
        );
    });
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-simple-enrich-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn writes_sorted_pvalues_and_bh_adjustment() {
        let work = temp_dir("run");
        let input = work.join("counts.tsv");
        fs::write(
            &input,
            "Term\tSelectedHits\tSelectedAnno\tTotalHits\tTotalAnno\nA\t5\t10\t20\t100\nB\t4\t10\t20\t100\n",
        )
        .unwrap();
        let output = work.join("out.tsv");
        let mut logs = Vec::new();
        let stats = simple_enrich(&input, &output, 1, 2, 3, 4, true, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.rows, 2);
        assert!(stats.header);
        let text = fs::read_to_string(&output).unwrap();
        assert_eq!(
            text,
            "Term\tSelectedHits\tSelectedAnno\tTotalHits\tTotalAnno\tp_value\tp_adjust(BH method)\n\
             A\t5\t10\t20\t100\t0.025464546427043544\t0.05092909285408709\n\
             B\t4\t10\t20\t100\t0.1095718509592769\t0.1095718509592769\n"
        );
        assert!(
            logs.iter()
                .any(|line| line.contains("[SimpleEnrich] Wrote 2 row(s)"))
        );
        let _ = fs::remove_dir_all(work);
    }
}
