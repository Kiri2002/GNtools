use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::chromosome_common::read_text;
use super::python_numeric::parse_python_int_i64;
use super::python_stem::python_dirname;
use super::table_cast::py_splitlines;
use super::tau_calc::java_double_to_string;

const PREFIX: &str = "[PafCov]";

#[derive(Debug, Clone)]
pub(crate) struct PafRefCovStats {
    pub(crate) out_path: String,
    pub(crate) references: usize,
    pub(crate) records: usize,
}

fn extract_cigar(tags: &str) -> Option<&str> {
    let start = tags.find("cg:Z:")? + 5;
    let end = tags[start..]
        .find('\t')
        .map(|offset| start + offset)
        .unwrap_or(tags.len());
    Some(&tags[start..end])
}

fn parse_cigar_operations(cigar: &str) -> Vec<(i64, char)> {
    let mut operations = Vec::new();
    let mut digits = String::new();
    for character in cigar.chars() {
        if character.is_ascii_digit() {
            digits.push(character);
        } else {
            if !digits.is_empty() {
                if let Some(length) = parse_python_int_i64(&digits) {
                    operations.push((length, character));
                }
                digits.clear();
            }
        }
    }
    operations
}

fn merge_intervals(mut intervals: Vec<(i64, i64)>) -> Vec<(i64, i64)> {
    intervals.sort_by(|left, right| left.0.cmp(&right.0).then_with(|| right.1.cmp(&left.1)));
    let mut merged: Vec<(i64, i64)> = Vec::new();
    for interval in intervals {
        match merged.last_mut() {
            None => merged.push(interval),
            Some(last) => {
                if interval.0 <= last.1 {
                    if interval.1 > last.1 {
                        last.1 = interval.1;
                    }
                } else {
                    merged.push(interval);
                }
            }
        }
    }
    merged
}

fn resolve_output(input: &str, value: &str) -> PathBuf {
    let value = value.trim();
    if value.is_empty() || Path::new(value).is_dir() {
        let directory = if !value.is_empty() {
            value.to_string()
        } else {
            python_dirname(input)
        };
        let directory = if directory.is_empty() {
            ".".to_string()
        } else {
            directory
        };
        Path::new(&directory).join("PafRefCoverage.tab")
    } else {
        PathBuf::from(value)
    }
}

pub(crate) fn paf_ref_cov(
    paf_path: &Path,
    out_path: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<PafRefCovStats, String> {
    if !paf_path.is_file() {
        return Err(format!("PAF file not found: {}", paf_path.display()));
    }
    let content = read_text(paf_path)?;
    let mut ranges: HashMap<String, Vec<(i64, i64)>> = HashMap::new();
    let mut lengths: HashMap<String, i64> = HashMap::new();
    let mut order: Vec<String> = Vec::new();
    let mut records = 0usize;
    for line in py_splitlines(&content) {
        if line.is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.splitn(13, '\t').collect();
        if columns.len() < 13 {
            continue;
        }
        let target = columns[5].to_string();
        let (Some(target_length), Some(target_start)) = (
            parse_python_int_i64(columns[6]),
            parse_python_int_i64(columns[7]),
        ) else {
            continue;
        };
        let Some(cigar) = extract_cigar(columns[12]) else {
            continue;
        };
        records += 1;
        if !lengths.contains_key(&target) {
            order.push(target.clone());
            lengths.insert(target.clone(), target_length);
        }
        let position = ranges.entry(target).or_default();
        let mut cursor = target_start;
        for (length, flag) in parse_cigar_operations(cigar) {
            match flag {
                'M' => {
                    let start = cursor;
                    cursor = cursor.saturating_add(length);
                    position.push((start, cursor));
                }
                'D' => {
                    cursor = cursor.saturating_add(length);
                }
                _ => {}
            }
        }
    }
    if records == 0 {
        return Err("No PAF records with a cg:Z: CIGAR tag were found.".to_string());
    }

    let mut output = String::new();
    let mut references = 0usize;
    for reference in &order {
        let intervals = ranges.remove(reference).unwrap_or_default();
        let merged = merge_intervals(intervals);
        let cumulative: i64 = merged
            .iter()
            .map(|(start, end)| end.saturating_sub(*start))
            .sum();
        let reference_length = *lengths.get(reference).unwrap_or(&0);
        let percent = cumulative as f64 * 1.0 / reference_length as f64 * 100.0;
        output.push_str(&format!(
            "{reference}\t{cumulative}\t{reference_length}\t{}\n",
            java_double_to_string(percent)
        ));
        references += 1;
    }
    fs::write(out_path, output).map_err(|error| error.to_string())?;
    log(&format!(
        "{PREFIX} {records} alignment(s), {references} reference(s)"
    ));
    log(&format!("{PREFIX} Wrote {}", out_path.display()));
    Ok(PafRefCovStats {
        out_path: out_path.display().to_string(),
        references,
        records,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("PAF Ref. Cov Calc page is missing widget #{name}"))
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

fn bind_drop_target(entry: &gtk::Entry) {
    let target_entry = entry.clone();
    crate::file_drop::attach_file_drop_target(entry, move |files| {
        let Some(path) = files.into_iter().next().and_then(|file| file.path()) else {
            return false;
        };
        target_entry.set_text(&path.to_string_lossy());
        true
    });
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

    super::file_chooser::bind_entry_chooser(
        &input_btn,
        &input_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select PAF File",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Coverage Table",
    );
    for entry in [&input_entry, &output_entry] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let input = input_entry.text().trim().to_string();
        if input.is_empty() || !Path::new(&input).is_file() {
            append_log(&log_textview, &format!("{PREFIX} Error: select a PAF file."));
            return;
        }
        let output = resolve_output(&input, &output_entry.text());
        append_log(&log_textview, &format!("{PREFIX} Calculating coverage ..."));
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                paf_ref_cov(Path::new(&input), &output, &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<PafRefCovStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    match fs::read_to_string(&stats.out_path) {
                        Ok(preview) => {
                            let preview: String =
                                preview.chars().take(100_000).collect();
                            set_result(
                                &result_view,
                                &format!(
                                    "# PAF Ref. Cov Calc\nAlignments: {}\nReferences: {}\nOutput: {}\n\n{preview}",
                                    stats.records, stats.references, stats.out_path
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
                                    "# PAF Ref. Cov Calc\n\nError:\n{error}\n"
                                ),
                            );
                        }
                    }
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# PAF Ref. Cov Calc\n\nError:\n{error}\n"),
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
    use std::fs;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-paf-ref-cov-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn paf_record(
        query: &str,
        target: &str,
        target_length: &str,
        target_start: &str,
        tags: &str,
    ) -> String {
        format!(
            "{query}\t100\t0\t100\t+\t{target}\t{target_length}\t{target_start}\t60\t50\t50\t60\t{tags}"
        )
    }

    #[test]
    fn extracts_cigar_and_parses_operations() {
        assert_eq!(extract_cigar("NM:i:0\tcg:Z:10M5D\tAS:i:1"), Some("10M5D"));
        assert_eq!(extract_cigar("cg:Z:10M"), Some("10M"));
        assert_eq!(extract_cigar("NM:i:0"), None);
        assert_eq!(
            parse_cigar_operations("10M5I10M2D5M"),
            vec![(10, 'M'), (5, 'I'), (10, 'M'), (2, 'D'), (5, 'M')]
        );
        assert_eq!(parse_cigar_operations("M10"), Vec::new());
    }

    #[test]
    fn merges_intervals_like_python() {
        assert_eq!(
            merge_intervals(vec![(10, 20), (35, 40), (15, 30), (30, 35), (18, 22),]),
            vec![(10, 40)]
        );
        assert_eq!(
            merge_intervals(vec![(0, 10), (15, 25), (20, 30)]),
            vec![(0, 10), (15, 30)]
        );
    }

    #[test]
    fn writes_reference_coverage_table() {
        let work = temp_dir("coverage");
        let paf = work.join("alignments.paf");
        let content = [
            paf_record("q1", "chr1", "200", "10", "cg:Z:50M\tNM:i:0"),
            paf_record("q2", "chr1", "200", "50", "cg:Z:30M"),
            paf_record("q3", "chr2", "100", "0", "cg:Z:10M5D5M"),
            paf_record("q4", "chr2", "100", "0", "XX:Z:no-cigar"),
            "short\tline".to_string(),
            paf_record("q5", "chr2", "not-a-number", "0", "cg:Z:10M"),
        ]
        .join("\n");
        fs::write(&paf, format!("{content}\n")).unwrap();
        let output = work.join("coverage.tab");
        let mut logs = Vec::new();
        let stats =
            paf_ref_cov(&paf, &output, &mut |message| logs.push(message.to_string())).unwrap();
        assert_eq!(stats.records, 3);
        assert_eq!(stats.references, 2);
        assert_eq!(stats.out_path, output.display().to_string());
        assert_eq!(
            fs::read_to_string(&output).unwrap(),
            "chr1\t70\t200\t35.0\nchr2\t15\t100\t15.0\n"
        );
        assert_eq!(
            logs,
            vec![
                "[PafCov] 3 alignment(s), 2 reference(s)".to_string(),
                format!("[PafCov] Wrote {}", output.display()),
            ]
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn reports_paf_errors_and_resolves_default_output() {
        let work = temp_dir("errors");
        let missing = work.join("missing.paf");
        let output = work.join("out.tab");
        let error = paf_ref_cov(&missing, &output, &mut |_| {}).unwrap_err();
        assert_eq!(error, format!("PAF file not found: {}", missing.display()));

        let no_cigar = work.join("no-cigar.paf");
        fs::write(
            &no_cigar,
            "q1\t100\t0\t100\t+\tchr1\t200\t0\t60\t60\t60\t60\tNM:i:0\n",
        )
        .unwrap();
        let error = paf_ref_cov(&no_cigar, &output, &mut |_| {}).unwrap_err();
        assert_eq!(error, "No PAF records with a cg:Z: CIGAR tag were found.");

        assert_eq!(
            resolve_output("/data/alignment.paf", ""),
            PathBuf::from("/data/PafRefCoverage.tab")
        );
        assert_eq!(
            resolve_output("/data/alignment.paf", "custom.tab"),
            PathBuf::from("custom.tab")
        );
        let directory = work.join("out");
        fs::create_dir_all(&directory).unwrap();
        assert_eq!(
            resolve_output("", directory.to_str().unwrap()),
            directory.join("PafRefCoverage.tab")
        );
        let _ = fs::remove_dir_all(work);
    }
}
