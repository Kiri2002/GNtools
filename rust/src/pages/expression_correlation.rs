use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::file_line_count::split_lines;
use super::table_cast::python_repr;

const PREFIX: &str = "[ExprCorr]";

#[derive(Debug)]
pub struct ExprCorrStats {
    pub out_path: String,
    pub samples: usize,
    pub genes: usize,
}

fn read_text(path: &Path) -> Result<String, String> {
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

fn java_split(line: &str) -> Vec<&str> {
    let mut parts: Vec<&str> = line.split('\t').collect();
    while parts.last().is_some_and(|part| part.is_empty()) {
        parts.pop();
    }
    parts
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
    let cleaned: String = trimmed
        .chars()
        .filter(|character| *character != '_')
        .collect();
    cleaned.parse::<f64>().ok()
}

fn divide(numerator: f64, denominator: f64) -> Result<f64, String> {
    if denominator == 0.0 {
        return Err("division by zero".to_string());
    }
    Ok(numerator / denominator)
}

fn mean(values: &[f64]) -> f64 {
    let mut total = 0.0;
    for value in values {
        if !value.is_nan() {
            total += *value;
        }
    }
    total / values.len() as f64
}

fn sd(values: &[f64]) -> Result<f64, String> {
    let mean = mean(values);
    let mut total = 0.0;
    for value in values {
        let difference = *value - mean;
        total += difference * difference;
    }
    if total == 0.0 {
        return Ok(0.0);
    }
    let variance = divide(total, values.len() as f64 - 1.0)?;
    Ok(variance.sqrt())
}

fn covariance(first: &[f64], second: &[f64]) -> Result<f64, String> {
    let mean_x = mean(first);
    let mean_y = mean(second);
    let mut total = 0.0;
    for index in 0..first.len() {
        total += (first[index] - mean_x) * (second[index] - mean_y);
    }
    divide(total, first.len() as f64 - 1.0)
}

fn pearson(first: &[f64], second: &[f64]) -> Result<f64, String> {
    let covariance = covariance(first, second)?;
    let sd_first = sd(first)?;
    let sd_second = sd(second)?;
    divide(covariance, sd_first * sd_second)
}

fn java_decimal(value: f64) -> String {
    if value.is_nan() {
        return "NaN".to_string();
    }
    if value.is_infinite() {
        return if value > 0.0 { "Infinity" } else { "-Infinity" }.to_string();
    }
    let formatted = format!("{value:.4}");
    let (negative, text) = match formatted.strip_prefix('-') {
        Some(rest) => (true, rest),
        None => (false, formatted.as_str()),
    };
    let (integer, fraction) = text.split_once('.').unwrap_or((text, "0"));
    let fraction = fraction.trim_end_matches('0');
    let fraction = if fraction.is_empty() { "0" } else { fraction };
    let integer = if integer == "0" { "" } else { integer };
    format!("{}{integer}.{fraction}", if negative { "-" } else { "" })
}

fn read_preview(path: &Path) -> Result<String, String> {
    let text = read_text(path)?;
    Ok(text.chars().take(100_000).collect())
}

pub fn expression_correlation<F>(
    matrix_path: &Path,
    out_path: &Path,
    log: &mut F,
) -> Result<ExprCorrStats, String>
where
    F: FnMut(&str),
{
    if !matrix_path.is_file() {
        return Err(format!("Matrix not found: {}", matrix_path.display()));
    }
    let text = read_text(matrix_path)?;
    let mut lines = split_lines(&text).into_iter();
    let header = lines.next().unwrap_or("");
    let columns = java_split(header);
    if columns.len() < 2 {
        return Err("The matrix needs a header and at least one sample.".to_string());
    }
    let samples: Vec<String> = columns[1..].iter().map(|s| (*s).to_string()).collect();
    let mut values = vec![Vec::<f64>::new(); samples.len()];
    let mut rows = 0usize;

    for line in lines {
        if line.is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < columns.len() {
            return Err(format!(
                "Row has {} column(s), expected {}",
                fields.len(),
                columns.len()
            ));
        }
        rows += 1;
        for index in 0..samples.len() {
            let field = fields[index + 1];
            let Some(value) = parse_python_float(field) else {
                return Err(format!(
                    "could not convert string to float: {}",
                    python_repr(field)
                ));
            };
            values[index].push(value);
        }
    }
    if rows == 0 {
        return Err("The matrix has no data rows.".to_string());
    }

    let mut matrix: Vec<Vec<f64>> = Vec::with_capacity(samples.len());
    for first in &values {
        let mut row = Vec::with_capacity(samples.len());
        for second in &values {
            row.push(pearson(first, second)?);
        }
        matrix.push(row);
    }

    let mut output = format!("\t{}\n", samples.join("\t"));
    for (index, sample) in samples.iter().enumerate() {
        output.push_str(sample);
        output.push('\t');
        for (column, value) in matrix[index].iter().enumerate() {
            if column > 0 {
                output.push('\t');
            }
            output.push_str(&java_decimal(*value));
        }
        output.push('\n');
    }
    std::fs::write(out_path, output.as_bytes()).map_err(|error| error.to_string())?;

    log(&format!(
        "{PREFIX} {rows} gene(s), {} sample(s)",
        samples.len()
    ));
    log(&format!("{PREFIX} Wrote {}", out_path.display()));
    Ok(ExprCorrStats {
        out_path: out_path.to_string_lossy().into_owned(),
        samples: samples.len(),
        genes: rows,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Expression Correlation Calc page is missing widget #{name}"))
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

    bind_file_chooser(
        &input_btn,
        &input_entry,
        window,
        false,
        "Select Expression Matrix",
    );
    bind_file_chooser(
        &output_btn,
        &output_entry,
        window,
        true,
        "Save Correlation Matrix",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let matrix = input_entry.text().trim().to_string();
        if matrix.is_empty() || !Path::new(&matrix).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select an expression matrix."),
            );
            return;
        }
        let mut output = output_entry.text().trim().to_string();
        if output.is_empty() || Path::new(&output).is_dir() {
            let directory = if output.is_empty() {
                match Path::new(&matrix).parent() {
                    Some(parent) if !parent.as_os_str().is_empty() => {
                        parent.to_path_buf()
                    }
                    _ => PathBuf::from("."),
                }
            } else {
                PathBuf::from(&output)
            };
            output = directory
                .join("CorrelationMatrix.tab")
                .to_string_lossy()
                .into_owned();
        }
        append_log(
            &log_textview,
            &format!("{PREFIX} Calculating correlations ..."),
        );

        let matrix_for_worker = matrix.clone();
        let output_for_worker = output.clone();
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                expression_correlation(
                    Path::new(&matrix_for_worker),
                    Path::new(&output_for_worker),
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    match read_preview(Path::new(&stats.out_path)) {
                        Ok(preview) => {
                            set_result(
                                &result_view,
                                &format!(
                                    "# Expression Correlation Calc\nGenes: {}\nSamples: {}\nOutput: {}\n\n{preview}",
                                    stats.genes, stats.samples, stats.out_path
                                ),
                            );
                        }
                        Err(error) => {
                            append_log(
                                &log_for_done,
                                &format!("{PREFIX} Error: {error}"),
                            );
                            set_result(
                                &result_view,
                                &format!(
                                    "# Expression Correlation Calc\n\nError:\n{error}\n"
                                ),
                            );
                        }
                    }
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Expression Correlation Calc\n\nError:\n{error}\n"),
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

    const MATRIX: &str =
        "GeneID\tS1\tS2\tS3\nG1\t1\t5\t2\nG2\t2\t4\t8\nG3\t3\t3\t5\nG4\t4\t2\t1\nG5\t5\t1\t9\n";
    const OUTPUT: &str =
        "\tS1\tS2\tS3\nS1\t1.0\t-1.0\t.313\nS2\t-1.0\t1.0\t-.313\nS3\t.313\t-.313\t1.0\n";

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-exprcorr-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn run(matrix_text: &str) -> (Result<ExprCorrStats, String>, Vec<String>, Option<String>) {
        let matrix = temp_path("matrix.tsv");
        let output = temp_path("corr.tab");
        std::fs::write(&matrix, matrix_text).unwrap();
        let mut logs = Vec::new();
        let result = expression_correlation(&matrix, &output, &mut |message| {
            logs.push(message.to_string())
        });
        let output_text = std::fs::read_to_string(&output).ok();
        let _ = std::fs::remove_file(matrix);
        let _ = std::fs::remove_file(output);
        (result, logs, output_text)
    }

    #[test]
    fn correlation_matches_python_outputs_and_logs() {
        let (result, logs, output) = run(MATRIX);
        let stats = result.unwrap();
        assert_eq!(stats.genes, 5);
        assert_eq!(stats.samples, 3);
        assert_eq!(output.unwrap(), OUTPUT);
        assert_eq!(
            logs,
            vec![
                "[ExprCorr] 5 gene(s), 3 sample(s)".to_string(),
                format!("[ExprCorr] Wrote {}", stats.out_path),
            ]
        );
    }

    #[test]
    fn correlation_handles_extra_fields_blank_lines_and_single_sample() {
        let matrix = "GeneID\tS1\tS2\t\n\nG1\t1\t2\t9\t\n\nG2\t2\t4\t5\n";
        let (result, logs, output) = run(matrix);
        let stats = result.unwrap();
        assert_eq!(stats.genes, 2);
        assert_eq!(stats.samples, 2);
        assert_eq!(output.unwrap(), "\tS1\tS2\nS1\t1.0\t1.0\nS2\t1.0\t1.0\n");
        assert_eq!(
            logs,
            vec![
                "[ExprCorr] 2 gene(s), 2 sample(s)".to_string(),
                format!("[ExprCorr] Wrote {}", stats.out_path),
            ]
        );

        let (result, logs, output) = run("GeneID\tS1\nG1\t1\nG2\t2\n");
        let stats = result.unwrap();
        assert_eq!(stats.samples, 1);
        assert_eq!(output.unwrap(), "\tS1\nS1\t1.0\n");
        assert_eq!(
            logs,
            vec![
                "[ExprCorr] 2 gene(s), 1 sample(s)".to_string(),
                format!("[ExprCorr] Wrote {}", stats.out_path),
            ]
        );
    }

    #[test]
    fn correlation_handles_nan_values_like_python() {
        let matrix = "GeneID\tS1\tS2\nG1\t1\tnan\nG2\t2\t4\nG3\t3\t6\n";
        let (result, logs, output) = run(matrix);
        let stats = result.unwrap();
        assert_eq!(output.unwrap(), "\tS1\tS2\nS1\t1.0\tNaN\nS2\tNaN\tNaN\n");
        assert_eq!(
            logs,
            vec![
                "[ExprCorr] 3 gene(s), 2 sample(s)".to_string(),
                format!("[ExprCorr] Wrote {}", stats.out_path),
            ]
        );
    }

    #[test]
    fn correlation_java_decimal_formatting_matches_python() {
        let cases = [
            (0.12345, ".1235"),
            (0.12344, ".1234"),
            (0.03125, ".0312"),
            (0.03135, ".0314"),
            (-0.03125, "-.0312"),
            (1.0, "1.0"),
            (1.23456, "1.2346"),
            (-0.00004, "-.0"),
            (0.0, ".0"),
            (-0.0, "-.0"),
            (f64::NAN, "NaN"),
            (f64::INFINITY, "Infinity"),
            (f64::NEG_INFINITY, "-Infinity"),
        ];
        for (value, expected) in cases {
            assert_eq!(java_decimal(value), expected, "{value:?}");
        }
    }

    #[test]
    fn correlation_reports_errors_like_python() {
        let missing = temp_path("missing.tsv");
        assert_eq!(
            expression_correlation(&missing, &temp_path("out.tab"), &mut |_| {}).unwrap_err(),
            format!("Matrix not found: {}", missing.display())
        );

        for (matrix, expected) in [
            (
                "GeneID\nG1\t1\n",
                "The matrix needs a header and at least one sample.",
            ),
            ("GeneID\tS1\tS2\n", "The matrix has no data rows."),
            ("GeneID\tS1\tS2\nG1\t1\n", "Row has 2 column(s), expected 3"),
            (
                "GeneID\tS1\tS2\nG1\t1\tx\n",
                "could not convert string to float: 'x'",
            ),
            (
                "GeneID\tS1\tS2\nG1\t1\t2\nG2\t1\t4\nG3\t1\t6\n",
                "division by zero",
            ),
            ("GeneID\tS1\tS2\nG1\t1\t2\n", "division by zero"),
        ] {
            let (result, logs, output) = run(matrix);
            assert_eq!(result.unwrap_err(), expected);
            assert!(logs.is_empty());
            assert!(output.is_none());
        }
    }
}
