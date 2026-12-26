use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::file_line_count::split_lines;
use super::tau_calc::java_double_to_string;

const PREFIX: &str = "[qPCR]";

#[derive(Debug)]
pub struct QpcrStats {
    pub out_path: String,
    pub samples: usize,
}

fn read_text(path: &Path) -> Result<String, String> {
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

fn is_number_text(text: &str) -> bool {
    !text.is_empty()
        && text
            .chars()
            .all(|character| character.is_ascii_digit() || character == '.' || character == ' ')
}

fn parse_number(text: &str) -> Option<f64> {
    text.trim().parse::<f64>().ok()
}

fn mean(values: &[f64]) -> f64 {
    let mut total = 0.0;
    for value in values {
        total += *value;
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
    let denominator = values.len() as f64 - 1.0;
    if denominator == 0.0 {
        return Err("division by zero".to_string());
    }
    Ok((total / denominator).powf(0.5))
}

fn read_preview(path: &Path) -> Result<String, String> {
    let text = read_text(path)?;
    Ok(text.chars().take(100_000).collect())
}

pub fn qpcr_summary<F>(input_path: &Path, out_path: &Path, log: &mut F) -> Result<QpcrStats, String>
where
    F: FnMut(&str),
{
    if !input_path.is_file() {
        return Err(format!("q-PCR table not found: {}", input_path.display()));
    }
    let text = read_text(input_path)?;
    let mut groups: HashMap<String, Vec<(f64, f64)>> = HashMap::new();
    let mut order: Vec<String> = Vec::new();

    for line in split_lines(&text) {
        if line.is_empty() {
            continue;
        }
        let mut columns: Vec<&str> = line.split('\t').collect();
        while columns.last().is_some_and(|value| value.is_empty()) {
            columns.pop();
        }
        if columns.len() < 3 {
            log(&format!("{PREFIX} Skip: {line}"));
            continue;
        }
        if !(is_number_text(columns[1]) && is_number_text(columns[2])) {
            log(&format!("{PREFIX} Skip: {line}"));
            continue;
        }
        let (Some(control), Some(experiment)) =
            (parse_number(columns[1]), parse_number(columns[2]))
        else {
            log(&format!("{PREFIX} Skip: {line}"));
            continue;
        };
        let name = columns[0].to_string();
        if !groups.contains_key(&name) {
            groups.insert(name.clone(), Vec::new());
            order.push(name.clone());
        }
        if let Some(rows) = groups.get_mut(&name) {
            rows.push((control, experiment));
        }
    }
    if order.is_empty() {
        return Err("No usable q-PCR rows were found.".to_string());
    }

    let mut delta_ct: Vec<Vec<f64>> = Vec::with_capacity(order.len());
    for name in &order {
        let rows = &groups[name];
        let mut total = 0.0;
        for (control, _) in rows {
            total += *control;
        }
        let mean_control = total / rows.len() as f64;
        delta_ct.push(
            rows.iter()
                .map(|(_, experiment)| *experiment - mean_control)
                .collect(),
        );
    }
    let reference = mean(&delta_ct[0]);
    let mut results: Vec<(String, f64, f64)> = Vec::with_capacity(order.len());
    for (index, name) in order.iter().enumerate() {
        let powers: Vec<f64> = delta_ct[index]
            .iter()
            .map(|value| 2.0_f64.powf(-(value - reference)))
            .collect();
        results.push((name.clone(), mean(&powers), sd(&powers)?));
    }

    let mut output = "Sample\tMean\tStdev\n".to_string();
    for (name, mean, sd) in &results {
        output.push_str(name);
        output.push('\t');
        output.push_str(&java_double_to_string(*mean));
        output.push('\t');
        output.push_str(&java_double_to_string(*sd));
        output.push('\n');
    }
    std::fs::write(out_path, output.as_bytes()).map_err(|error| error.to_string())?;

    let measurements: usize = groups.values().map(Vec::len).sum();
    log(&format!(
        "{PREFIX} {} sample(s), {measurements} measurement(s)",
        order.len()
    ));
    log(&format!("{PREFIX} Wrote {}", out_path.display()));
    Ok(QpcrStats {
        out_path: out_path.to_string_lossy().into_owned(),
        samples: order.len(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Simple q-PCR Summary page is missing widget #{name}"))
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
        "Select q-PCR Table",
    );
    bind_file_chooser(
        &output_btn,
        &output_entry,
        window,
        true,
        "Save q-PCR Summary",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let table = input_entry.text().trim().to_string();
        if table.is_empty() || !Path::new(&table).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a q-PCR result table."),
            );
            return;
        }
        let mut output = output_entry.text().trim().to_string();
        if output.is_empty() || Path::new(&output).is_dir() {
            let directory = if output.is_empty() {
                match Path::new(&table).parent() {
                    Some(parent) if !parent.as_os_str().is_empty() => parent.to_path_buf(),
                    _ => PathBuf::from("."),
                }
            } else {
                PathBuf::from(&output)
            };
            output = directory
                .join("qPCR_Summary.tab")
                .to_string_lossy()
                .into_owned();
        }
        append_log(&log_textview, &format!("{PREFIX} Summarising {table} ..."));

        let table_for_worker = table.clone();
        let output_for_worker = output.clone();
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                qpcr_summary(
                    Path::new(&table_for_worker),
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
                                    "# Simple q-PCR Summary\nSamples: {}\nOutput: {}\n\n{preview}",
                                    stats.samples, stats.out_path
                                ),
                            );
                        }
                        Err(error) => {
                            append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                            set_result(
                                &result_view,
                                &format!("# Simple q-PCR Summary\n\nError:\n{error}\n"),
                            );
                        }
                    }
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Simple q-PCR Summary\n\nError:\n{error}\n"),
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

    const FIXTURE: &str = "A\t20\t25\nA\t20.5\t26\nB\t21\t27\nB\t21.5\t27.5\nC\t22\t28\n";
    const OUTPUT: &str = "Sample\tMean\tStdev\nA\t1.0606601717798214\t0.5\nB\t0.6035533905932737\t0.14644660940672627\nC\t0.5946035575013605\t0.0\n";

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-qpcr-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn run(input_text: &str) -> (Result<QpcrStats, String>, Vec<String>, Option<String>) {
        let input = temp_path("input.tsv");
        let output = temp_path("summary.tab");
        std::fs::write(&input, input_text).unwrap();
        let mut logs = Vec::new();
        let result = qpcr_summary(&input, &output, &mut |message| {
            logs.push(message.to_string())
        });
        let output_text = std::fs::read_to_string(&output).ok();
        let _ = std::fs::remove_file(input);
        let _ = std::fs::remove_file(output);
        (result, logs, output_text)
    }

    #[test]
    fn qpcr_summary_matches_python_outputs_and_order() {
        let (result, logs, output) = run(FIXTURE);
        let stats = result.unwrap();
        assert_eq!(stats.samples, 3);
        assert_eq!(output.unwrap(), OUTPUT);
        assert_eq!(
            logs,
            vec![
                "[qPCR] 3 sample(s), 5 measurement(s)".to_string(),
                format!("[qPCR] Wrote {}", stats.out_path),
            ]
        );

        let (result, logs, output) = run("Z\t10\t11\nA\t10\t12\n");
        let stats = result.unwrap();
        assert_eq!(stats.samples, 2);
        assert_eq!(
            output.unwrap(),
            "Sample\tMean\tStdev\nZ\t1.0\t0.0\nA\t0.5\t0.0\n"
        );
        assert_eq!(
            logs,
            vec![
                "[qPCR] 2 sample(s), 2 measurement(s)".to_string(),
                format!("[qPCR] Wrote {}", stats.out_path),
            ]
        );
    }

    #[test]
    fn qpcr_summary_skips_invalid_lines_and_keeps_first_seen_groups() {
        let input = "#header\tct\tct\nA\t20\t25\nA\t20.5\nB\t21\tx\nB\t21.5\t27.5\t9\n\nA\t20\t25.5\n\t22\t28\nC\t-\t1\n";
        let (result, logs, output) = run(input);
        let stats = result.unwrap();
        assert_eq!(stats.samples, 3);
        assert_eq!(
            output.unwrap(),
            "Sample\tMean\tStdev\nA\t1.0150517651282178\t0.24629285775235402\nB\t0.5946035575013605\t0.0\n\t0.5946035575013605\t0.0\n"
        );
        assert_eq!(
            logs,
            vec![
                "[qPCR] Skip: #header\tct\tct".to_string(),
                "[qPCR] Skip: A\t20.5".to_string(),
                "[qPCR] Skip: B\t21\tx".to_string(),
                "[qPCR] Skip: C\t-\t1".to_string(),
                "[qPCR] 3 sample(s), 4 measurement(s)".to_string(),
                format!("[qPCR] Wrote {}", stats.out_path),
            ]
        );
    }

    #[test]
    fn qpcr_summary_handles_single_measurements_and_errors() {
        let (result, logs, output) = run("A\t20\t25\nB\t21\t27\n");
        let stats = result.unwrap();
        assert_eq!(
            output.unwrap(),
            "Sample\tMean\tStdev\nA\t1.0\t0.0\nB\t0.5\t0.0\n"
        );
        assert_eq!(
            logs,
            vec![
                "[qPCR] 2 sample(s), 2 measurement(s)".to_string(),
                format!("[qPCR] Wrote {}", stats.out_path),
            ]
        );

        let (result, logs, output) = run("");
        assert_eq!(result.unwrap_err(), "No usable q-PCR rows were found.");
        assert!(logs.is_empty());
        assert!(output.is_none());

        let (result, logs, output) = run("A\tx\t1\n");
        assert_eq!(result.unwrap_err(), "No usable q-PCR rows were found.");
        assert_eq!(logs, vec!["[qPCR] Skip: A\tx\t1".to_string()]);
        assert!(output.is_none());

        let missing = temp_path("missing.tsv");
        assert_eq!(
            qpcr_summary(&missing, &temp_path("out.tab"), &mut |_| {}).unwrap_err(),
            format!("q-PCR table not found: {}", missing.display())
        );
    }
}
