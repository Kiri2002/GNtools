use std::collections::HashMap;
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::file_line_count::split_lines;
use super::tau_calc::java_double_to_string;

const PREFIX: &str = "[ExprCalc]";

#[derive(Debug)]
pub struct ExprStats {
    pub out_path: String,
    pub mode: String,
    pub genes: usize,
    pub samples: usize,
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

fn read_lengths<F>(path: &Path, log: &mut F) -> Result<HashMap<String, f64>, String>
where
    F: FnMut(&str),
{
    if !path.is_file() {
        return Err(format!("Gene length table not found: {}", path.display()));
    }
    let text = read_text(path)?;
    let mut lengths = HashMap::new();
    for line in split_lines(&text) {
        let info = java_split(line);
        if info.len() < 2 {
            log(&format!("{PREFIX} Skip length line: [{line}] (<2 columns)"));
            continue;
        }
        let Some(length) = parse_python_float(info[1]) else {
            log(&format!("{PREFIX} Skip length line: [{line}] (no length)"));
            continue;
        };
        lengths.insert(info[0].to_string(), length);
    }
    if lengths.is_empty() {
        return Err("Gene length info is empty. Check that the delimiter is a tab.".to_string());
    }
    Ok(lengths)
}

fn write_row(writer: &mut File, name: &str, outputs: &[f64]) -> Result<(), String> {
    let mut line = String::new();
    line.push_str(name);
    line.push('\t');
    for (index, value) in outputs.iter().enumerate() {
        if index > 0 {
            line.push('\t');
        }
        line.push_str(&java_double_to_string(*value));
    }
    line.push('\n');
    writer
        .write_all(line.as_bytes())
        .map_err(|error| error.to_string())
}

pub fn calculate_expression<F>(
    counts_path: &Path,
    length_path: &Path,
    out_path: &Path,
    mode: &str,
    log: &mut F,
) -> Result<ExprStats, String>
where
    F: FnMut(&str),
{
    if !counts_path.is_file() {
        return Err(format!("Counts table not found: {}", counts_path.display()));
    }
    if !matches!(mode, "RPKM" | "TPM") {
        return Err(format!("Unsupported mode: {mode}"));
    }
    let lengths = read_lengths(length_path, log)?;

    let text = read_text(counts_path)?;
    let mut lines = split_lines(&text).into_iter();
    let header = lines.next().unwrap_or("");
    let header_columns = java_split(header);
    if header_columns.len() < 2 {
        return Err("The counts table needs at least one sample.".to_string());
    }
    let sample_num = header_columns.len() - 1;

    let mut rows: Vec<(String, Vec<f64>)> = Vec::new();
    for line in lines {
        let info = java_split(line);
        if info.len() < 2 {
            log(&format!("{PREFIX} Skip counts line: [{line}] (<2 columns)"));
            continue;
        }
        if info.len() - 1 < sample_num {
            return Err(format!(
                "Row has {} sample value(s), expected {}: {}",
                info.len() - 1,
                sample_num,
                info[0]
            ));
        }
        let mut values = Vec::with_capacity(sample_num);
        for text in &info[1..=sample_num] {
            let Some(value) = parse_python_float(text) else {
                return Err(format!("Non-numeric count for gene {}", info[0]));
            };
            values.push(value);
        }
        rows.push((info[0].to_string(), values));
    }

    let mut writer = File::create(out_path).map_err(|error| error.to_string())?;
    writer
        .write_all(header.as_bytes())
        .map_err(|error| error.to_string())?;
    writer.write_all(b"\n").map_err(|error| error.to_string())?;

    if mode == "RPKM" {
        let mut library = vec![0.0; sample_num];
        for (_, values) in &rows {
            for (index, value) in values.iter().enumerate() {
                library[index] += *value;
            }
        }
        for (name, values) in &rows {
            let Some(gene_length) = lengths.get(name).copied() else {
                log(&format!("{PREFIX} No length for gene {name}; skipped"));
                continue;
            };
            let mut outputs = Vec::with_capacity(sample_num);
            for (index, value) in values.iter().enumerate() {
                let after_library = divide(*value, library[index] / 1_000_000.0)?;
                let normalized = divide(after_library, gene_length / 1000.0)?;
                outputs.push(normalized);
            }
            write_row(&mut writer, name, &outputs)?;
        }
    } else {
        let mut library = vec![0.0; sample_num];
        let mut normalized: Vec<(String, Vec<f64>)> = Vec::new();
        for (name, values) in &rows {
            let Some(gene_length) = lengths.get(name).copied() else {
                log(&format!(
                    "{PREFIX} No usable length for gene {name}; skipped"
                ));
                continue;
            };
            if gene_length == 0.0 {
                log(&format!(
                    "{PREFIX} No usable length for gene {name}; skipped"
                ));
                continue;
            }
            let mut scaled = Vec::with_capacity(sample_num);
            for value in values {
                scaled.push(divide(*value, gene_length / 1000.0)?);
            }
            for (index, value) in scaled.iter().enumerate() {
                library[index] += *value;
            }
            normalized.push((name.clone(), scaled));
        }
        for (name, scaled) in &normalized {
            let mut outputs = Vec::with_capacity(sample_num);
            for (index, value) in scaled.iter().enumerate() {
                outputs.push(divide(*value, library[index] / 1_000_000.0)?);
            }
            write_row(&mut writer, name, &outputs)?;
        }
    }

    log(&format!(
        "{PREFIX} {mode}: {} gene(s), {sample_num} sample(s)",
        rows.len()
    ));
    log(&format!("{PREFIX} Wrote {}", out_path.display()));
    Ok(ExprStats {
        out_path: out_path.to_string_lossy().into_owned(),
        mode: mode.to_string(),
        genes: rows.len(),
        samples: sample_num,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder.object::<T>(name).ok_or_else(|| {
        format!("Expression Calculate (RPKM/FPKM/TPM) page is missing widget #{name}")
    })
}

#[allow(deprecated)]
pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let counts_entry = widget::<gtk::Entry>(builder, "counts_entry")?;
    let counts_btn = widget::<gtk::Button>(builder, "counts_btn")?;
    let length_entry = widget::<gtk::Entry>(builder, "length_entry")?;
    let length_btn = widget::<gtk::Button>(builder, "length_btn")?;
    let mode_combo = widget::<gtk::ComboBoxText>(builder, "mode_combo")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_file_chooser(
        &counts_btn,
        &counts_entry,
        window,
        false,
        "Select Counts Table",
    );
    bind_file_chooser(
        &length_btn,
        &length_entry,
        window,
        false,
        "Select Gene Length Table",
    );
    bind_file_chooser(
        &output_btn,
        &output_entry,
        window,
        true,
        "Save Expression Table",
    );
    add_drop_target(&counts_entry);
    add_drop_target(&length_entry);
    add_drop_target(&output_entry);

    mode_combo.append_text("RPKM / FPKM");
    mode_combo.append_text("TPM");
    mode_combo.set_active(Some(0));

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let counts = counts_entry.text().trim().to_string();
        let lengths = length_entry.text().trim().to_string();
        if counts.is_empty() || !Path::new(&counts).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a counts table."),
            );
            return;
        }
        if lengths.is_empty() || !Path::new(&lengths).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a gene length table."),
            );
            return;
        }
        let mut output = output_entry.text().trim().to_string();
        if output.is_empty() || Path::new(&output).is_dir() {
            let directory = if output.is_empty() {
                match Path::new(&counts).parent() {
                    Some(parent) if !parent.as_os_str().is_empty() => parent.to_path_buf(),
                    _ => PathBuf::from("."),
                }
            } else {
                PathBuf::from(&output)
            };
            output = directory
                .join("Expression_Normalized.tab")
                .to_string_lossy()
                .into_owned();
        }
        let mode = if mode_combo.active() == Some(1) {
            "TPM"
        } else {
            "RPKM"
        };
        append_log(&log_textview, &format!("{PREFIX} Calculating {mode} ..."));

        let counts_for_worker = counts.clone();
        let lengths_for_worker = lengths.clone();
        let output_for_worker = output.clone();
        let mode_for_worker = mode.to_string();
        let mode_for_done = mode.to_string();
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                calculate_expression(
                    Path::new(&counts_for_worker),
                    Path::new(&lengths_for_worker),
                    Path::new(&output_for_worker),
                    &mode_for_worker,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Expression Calculate ({})\nGenes: {}\nSamples: {}\nOutput: {}\n",
                            stats.mode, stats.genes, stats.samples, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Expression Calculate ({mode_for_done})\n\nError:\n{error}\n"),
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

    const COUNTS: &str = "GeneID\tS1\tS2\tS3\nG1\t10\t20\t30\nG2\t5\t0\t15\nG3\t100\t50\t0\n";
    const LENGTHS: &str = "G1\t1000\nG2\t500\nG3\t2000\n";

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-exprcalc-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn run(
        counts_text: &str,
        lengths_text: &str,
        mode: &str,
    ) -> (Result<ExprStats, String>, Vec<String>, Option<String>) {
        let counts = temp_path("counts.tsv");
        let lengths = temp_path("lengths.tsv");
        let output = temp_path("out.tab");
        std::fs::write(&counts, counts_text).unwrap();
        std::fs::write(&lengths, lengths_text).unwrap();
        let mut logs = Vec::new();
        let result = calculate_expression(&counts, &lengths, &output, mode, &mut |message| {
            logs.push(message.to_string())
        });
        let output_text = std::fs::read_to_string(&output).ok();
        let _ = std::fs::remove_file(counts);
        let _ = std::fs::remove_file(lengths);
        let _ = std::fs::remove_file(output);
        (result, logs, output_text)
    }

    #[test]
    fn expression_rpkm_and_tpm_match_python_outputs() {
        let (result, logs, output) = run(COUNTS, LENGTHS, "RPKM");
        let stats = result.unwrap();
        assert_eq!(stats.mode, "RPKM");
        assert_eq!(stats.genes, 3);
        assert_eq!(stats.samples, 3);
        assert_eq!(
            output.unwrap(),
            "GeneID\tS1\tS2\tS3\nG1\t86956.52173913043\t285714.28571428574\t666666.6666666666\nG2\t86956.52173913043\t0.0\t666666.6666666666\nG3\t434782.60869565216\t357142.85714285716\t0.0\n"
        );
        assert_eq!(
            logs,
            vec![
                "[ExprCalc] RPKM: 3 gene(s), 3 sample(s)".to_string(),
                format!("[ExprCalc] Wrote {}", stats.out_path),
            ]
        );

        let (result, logs, output) = run(COUNTS, LENGTHS, "TPM");
        let stats = result.unwrap();
        assert_eq!(stats.mode, "TPM");
        assert_eq!(stats.genes, 3);
        assert_eq!(stats.samples, 3);
        assert_eq!(
            output.unwrap(),
            "GeneID\tS1\tS2\tS3\nG1\t142857.14285714287\t444444.44444444444\t500000.0\nG2\t142857.14285714287\t0.0\t500000.0\nG3\t714285.7142857143\t555555.5555555555\t0.0\n"
        );
        assert_eq!(
            logs,
            vec![
                "[ExprCalc] TPM: 3 gene(s), 3 sample(s)".to_string(),
                format!("[ExprCalc] Wrote {}", stats.out_path),
            ]
        );
    }

    #[test]
    fn expression_skips_missing_and_zero_lengths_like_python() {
        let counts = "GeneID\tS1\tS2\nG1\t10\t20\nG2\t5\t0\nG3\t100\t50\nG4\t3\t4\n";
        let lengths = "G1\t1000\nG2\t0\nG4\t2000\n";
        let (result, logs, output) = run(counts, lengths, "TPM");
        let stats = result.unwrap();
        assert_eq!(stats.genes, 4);
        assert_eq!(stats.samples, 2);
        assert_eq!(
            output.unwrap(),
            "GeneID\tS1\tS2\nG1\t869565.2173913043\t909090.9090909091\nG4\t130434.78260869565\t90909.09090909091\n"
        );
        assert_eq!(
            logs,
            vec![
                "[ExprCalc] No usable length for gene G2; skipped".to_string(),
                "[ExprCalc] No usable length for gene G3; skipped".to_string(),
                "[ExprCalc] TPM: 4 gene(s), 2 sample(s)".to_string(),
                format!("[ExprCalc] Wrote {}", stats.out_path),
            ]
        );

        let (result, logs, output) = run(counts, lengths, "RPKM");
        assert_eq!(result.unwrap_err(), "division by zero");
        assert!(logs.is_empty());
        assert_eq!(
            output.unwrap(),
            "GeneID\tS1\tS2\nG1\t84745.76271186442\t270270.2702702703\n"
        );

        let lengths = "G1\t1000\nG2\t500\nG4\t2000\n";
        let (result, logs, output) = run(counts, lengths, "RPKM");
        let stats = result.unwrap();
        assert_eq!(
            output.unwrap(),
            "GeneID\tS1\tS2\nG1\t84745.76271186442\t270270.2702702703\nG2\t84745.76271186442\t0.0\nG4\t12711.864406779661\t27027.027027027027\n"
        );
        assert_eq!(
            logs,
            vec![
                "[ExprCalc] No length for gene G3; skipped".to_string(),
                "[ExprCalc] RPKM: 4 gene(s), 2 sample(s)".to_string(),
                format!("[ExprCalc] Wrote {}", stats.out_path),
            ]
        );
    }

    #[test]
    fn expression_handles_extra_columns_and_malformed_lines() {
        let counts = "Gene\tS1\tS2\t\t\nG1\t1\t2\t5\t6\n\nG2\t3\t4\n";
        let lengths = "G1\t1000\nG2\t1000\n";
        let (result, logs, output) = run(counts, lengths, "RPKM");
        let stats = result.unwrap();
        assert_eq!(stats.genes, 2);
        assert_eq!(stats.samples, 2);
        assert_eq!(
            output.unwrap(),
            "Gene\tS1\tS2\t\t\nG1\t250000.0\t333333.3333333333\nG2\t750000.0\t666666.6666666666\n"
        );
        assert_eq!(
            logs,
            vec![
                "[ExprCalc] Skip counts line: [] (<2 columns)".to_string(),
                "[ExprCalc] RPKM: 2 gene(s), 2 sample(s)".to_string(),
                format!("[ExprCalc] Wrote {}", stats.out_path),
            ]
        );

        let (result, logs, output) = run(
            "Gene\tS1\tS2\nG1\t1\t2\t99\nG2\t3\n\nG3\tx\t4\n",
            "G1\t1000\nbad\nG2\tabc\nG3\t0\n\n",
            "RPKM",
        );
        assert_eq!(
            result.unwrap_err(),
            "Row has 1 sample value(s), expected 2: G2"
        );
        assert_eq!(
            logs,
            vec![
                "[ExprCalc] Skip length line: [bad] (<2 columns)".to_string(),
                "[ExprCalc] Skip length line: [G2\tabc] (no length)".to_string(),
                "[ExprCalc] Skip length line: [] (<2 columns)".to_string(),
            ]
        );
        assert!(output.is_none());

        let (result, logs, output) =
            run("GeneID\tS1\nG1\t1\nG2\tx\n", "G1\t1000\nG2\t1000\n", "RPKM");
        assert_eq!(result.unwrap_err(), "Non-numeric count for gene G2");
        assert!(logs.is_empty());
        assert!(output.is_none());
    }

    #[test]
    fn expression_reports_validation_errors_and_header_only_input() {
        let (result, logs, output) = run(COUNTS, "\n\n", "RPKM");
        assert_eq!(
            result.unwrap_err(),
            "Gene length info is empty. Check that the delimiter is a tab."
        );
        assert_eq!(
            logs,
            vec![
                "[ExprCalc] Skip length line: [] (<2 columns)".to_string(),
                "[ExprCalc] Skip length line: [] (<2 columns)".to_string(),
            ]
        );
        assert!(output.is_none());

        let (result, _, _) = run("", LENGTHS, "RPKM");
        assert_eq!(
            result.unwrap_err(),
            "The counts table needs at least one sample."
        );
        let (result, _, _) = run(COUNTS, LENGTHS, "NOPE");
        assert_eq!(result.unwrap_err(), "Unsupported mode: NOPE");

        let (result, logs, output) = run("GeneID\tS1\tS2\n", LENGTHS, "RPKM");
        let stats = result.unwrap();
        assert_eq!(stats.genes, 0);
        assert_eq!(stats.samples, 2);
        assert_eq!(output.unwrap(), "GeneID\tS1\tS2\n");
        assert_eq!(
            logs,
            vec![
                "[ExprCalc] RPKM: 0 gene(s), 2 sample(s)".to_string(),
                format!("[ExprCalc] Wrote {}", stats.out_path),
            ]
        );

        let missing = temp_path("missing.tsv");
        let counts = temp_path("counts.tsv");
        std::fs::write(&counts, COUNTS).unwrap();
        assert_eq!(
            calculate_expression(
                &missing,
                &counts,
                &temp_path("out.tab"),
                "RPKM",
                &mut |_| {}
            )
            .unwrap_err(),
            format!("Counts table not found: {}", missing.display())
        );
        assert_eq!(
            calculate_expression(
                &counts,
                &missing,
                &temp_path("out.tab"),
                "RPKM",
                &mut |_| {}
            )
            .unwrap_err(),
            format!("Gene length table not found: {}", missing.display())
        );
        let _ = std::fs::remove_file(counts);
    }
}
