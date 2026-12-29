use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::Path;
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::blast_reciprocal::reciprocal_blast;
use super::python_numeric::parse_python_float;
use super::python_stem::python_basename;
use super::table_cast::py_splitlines;

const PREFIX: &str = "[PPI]";
const RECIPROCAL_PREFIX: &str = "TBtools5599187596209721314RBH";
const QUALITY_ORDER: [&str; 5] = ["Excellent", "Good", "Average", "Fair", "Poor"];

#[derive(Debug, Clone)]
pub(crate) struct PpiStats {
    pub(crate) filtered_path: String,
    pub(crate) confidence_path: String,
    pub(crate) ppi_path: String,
    pub(crate) filtered_rows: usize,
    pub(crate) mapping_rows: usize,
    pub(crate) ppi_pairs: usize,
}

fn require_file(path: &Path, label: &str) -> Result<(), String> {
    if !path.is_file() {
        return Err(format!("{label} not found: {}", path.display()));
    }
    Ok(())
}

fn read_text_lossy(path: &Path) -> Result<String, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

fn path_basename(path: &Path) -> String {
    let text = path.to_string_lossy();
    python_basename(&text).to_string()
}

fn fasta_ids(path: &Path) -> Result<HashSet<String>, String> {
    let text = read_text_lossy(path)?;
    let mut identifiers = HashSet::new();
    for line in py_splitlines(&text) {
        let Some(header) = line.strip_prefix('>') else {
            continue;
        };
        if let Some(identifier) = header.split_whitespace().next() {
            identifiers.insert(identifier.to_string());
        }
    }
    Ok(identifiers)
}

fn filter_relationships(
    path: &Path,
    subject_ids: &HashSet<String>,
    min_score: i64,
    log: &mut dyn FnMut(&str),
) -> Result<Vec<Vec<String>>, String> {
    let text = read_text_lossy(path)?;
    let mut filtered = Vec::new();
    let mut skipped = 0usize;
    for line in py_splitlines(&text) {
        if line.trim().is_empty() || line.starts_with("protein1") {
            continue;
        }
        let columns: Vec<String> = line
            .split_whitespace()
            .map(std::string::ToString::to_string)
            .collect();
        if columns.len() < 2 {
            continue;
        }
        let Some(value) = columns.last().and_then(|token| parse_python_float(token)) else {
            skipped += 1;
            continue;
        };
        if !value.is_finite() {
            skipped += 1;
            continue;
        }
        if value.trunc() < min_score as f64 {
            continue;
        }
        if !subject_ids.contains(&columns[0]) || !subject_ids.contains(&columns[1]) {
            continue;
        }
        filtered.push(columns);
    }
    if skipped > 0 {
        log(&format!(
            "{PREFIX} Skipped {skipped} row(s) with a non-numeric score"
        ));
    }
    if filtered.is_empty() {
        return Err("No relationship passed the score filter; check that protein IDs match the subject FASTA (and lower the minimum score).".to_string());
    }
    Ok(filtered)
}

fn write_filtered_db(path: &Path, rows: &[Vec<String>]) -> Result<(), String> {
    let mut output = String::new();
    for columns in rows {
        output.push_str(&columns.join("\t"));
        output.push('\n');
    }
    fs::write(path, output).map_err(|error| error.to_string())
}

fn confidence_rows(mapping_text: &str) -> Vec<(String, String, String)> {
    let mapping_lines = py_splitlines(mapping_text);
    let mut seen = HashSet::new();
    let mut rows = Vec::new();
    for level in QUALITY_ORDER {
        for line in &mapping_lines {
            let columns: Vec<&str> = line.split('\t').collect();
            if columns[0] == "Query_ID" || columns.len() < 6 {
                continue;
            }
            let flag = if columns[5] == "Hit" {
                if columns[1] == "1" && columns[3] == "1" {
                    "Excellent"
                } else if columns[1] == "1" {
                    "Good"
                } else if columns[3] == "1" {
                    "Average"
                } else {
                    "Fair"
                }
            } else {
                "Poor"
            };
            if flag != level || seen.contains(columns[0]) {
                continue;
            }
            seen.insert(columns[0].to_string());
            rows.push((
                columns[0].to_string(),
                columns[2].to_string(),
                flag.to_string(),
            ));
        }
    }
    rows
}

fn write_confidence(rows: &[(String, String, String)], path: &Path) -> Result<(), String> {
    let mut output = String::new();
    for (query_id, subject_id, flag) in rows {
        output.push_str(&format!("{query_id}\t{subject_id}\t{flag}\n"));
    }
    fs::write(path, output).map_err(|error| error.to_string())
}

fn write_predictions(
    filtered: &[Vec<String>],
    confidence: &[(String, String, String)],
    path: &Path,
) -> Result<usize, String> {
    let mut subject_to_query: HashMap<String, Vec<String>> = HashMap::new();
    for (query_id, subject_id, flag) in confidence {
        subject_to_query
            .entry(subject_id.clone())
            .or_default()
            .push(format!("{query_id}:{flag}"));
    }
    let mut output = String::new();
    let mut pairs = 0usize;
    for columns in filtered {
        let Some(first_choices) = subject_to_query.get(&columns[0]) else {
            continue;
        };
        let Some(second_choices) = subject_to_query.get(&columns[1]) else {
            continue;
        };
        for first in first_choices {
            for second in second_choices {
                let mut row = columns.clone();
                row[0] = first.clone();
                row[1] = second.clone();
                output.push_str(&row.join("\t"));
                output.push('\n');
                pairs += 1;
            }
        }
    }
    fs::write(path, output).map_err(|error| error.to_string())?;
    Ok(pairs)
}

fn write_confidence_and_predictions(
    filtered: &[Vec<String>],
    mapping_text: &str,
    confidence_path: &Path,
    ppi_path: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<(usize, usize), String> {
    let confidence = confidence_rows(mapping_text);
    write_confidence(&confidence, confidence_path)?;
    log(&format!(
        "{PREFIX} {} protein mapping(s) with confidence",
        confidence.len()
    ));
    let pairs = write_predictions(filtered, &confidence, ppi_path)?;
    log(&format!("{PREFIX} Wrote {pairs} predicted interaction(s)"));
    log(&format!("{PREFIX} Wrote {}", ppi_path.display()));
    Ok((confidence.len(), pairs))
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn ppi_predict(
    query_pep: &Path,
    subject_pep: &Path,
    relationship: &Path,
    out_dir: &Path,
    min_score: i64,
    threads: usize,
    use_diamond: bool,
    log: &mut dyn FnMut(&str),
) -> Result<PpiStats, String> {
    require_file(query_pep, "query protein FASTA")?;
    require_file(subject_pep, "subject protein FASTA")?;
    require_file(relationship, "relationship table")?;
    if !out_dir.is_dir() {
        if out_dir.exists() {
            return Err(format!(
                "Working directory is not a directory: {}",
                out_dir.display()
            ));
        }
        fs::create_dir_all(out_dir).map_err(|error| error.to_string())?;
    }

    let subject_ids = fasta_ids(subject_pep)?;
    let filtered = filter_relationships(relationship, &subject_ids, min_score, log)?;
    let subject_name = path_basename(subject_pep);
    let filtered_path = out_dir.join(format!("{subject_name}.filteredDb"));
    write_filtered_db(&filtered_path, &filtered)?;
    log(&format!(
        "{PREFIX} {} relationship row(s) pass the score filter",
        filtered.len()
    ));

    let reciprocal_prefix = out_dir.join(RECIPROCAL_PREFIX);
    let reciprocal_prefix = reciprocal_prefix.to_string_lossy().into_owned();
    let reciprocal = reciprocal_blast(
        query_pep,
        subject_pep,
        &reciprocal_prefix,
        threads,
        "1e-5",
        "0",
        "0.33",
        "5",
        use_diamond,
        log,
    )
    .map_err(|error| format!("Reciprocal BLAST failed: {error}"))?;
    if reciprocal.status != "SUCCESS" {
        let detail = if reciprocal.error.trim().is_empty() {
            format!("status {}", reciprocal.status)
        } else {
            reciprocal.error
        };
        return Err(format!("Reciprocal BLAST failed: {detail}"));
    }

    let query_name = path_basename(query_pep);
    let output_base = format!("{query_name}.vs.{subject_name}");
    let confidence_path = out_dir.join(format!("{output_base}.mapping.confidence"));
    let ppi_path = out_dir.join(format!("{output_base}.PPI.prediction.tab"));
    let mapping_text = read_text_lossy(Path::new(&reciprocal.mapping_table))?;
    let (mapping_rows, ppi_pairs) = write_confidence_and_predictions(
        &filtered,
        &mapping_text,
        &confidence_path,
        &ppi_path,
        log,
    )?;

    Ok(PpiStats {
        filtered_path: filtered_path.display().to_string(),
        confidence_path: confidence_path.display().to_string(),
        ppi_path: ppi_path.display().to_string(),
        filtered_rows: filtered.len(),
        mapping_rows,
        ppi_pairs,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("PPI Predict page is missing widget #{name}"))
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
    let query_entry = widget::<gtk::Entry>(builder, "query_entry")?;
    let subject_entry = widget::<gtk::Entry>(builder, "subject_entry")?;
    let relation_entry = widget::<gtk::Entry>(builder, "relation_entry")?;
    let out_dir_entry = widget::<gtk::Entry>(builder, "out_dir_entry")?;
    let query_btn = widget::<gtk::Button>(builder, "query_btn")?;
    let subject_btn = widget::<gtk::Button>(builder, "subject_btn")?;
    let relation_btn = widget::<gtk::Button>(builder, "relation_btn")?;
    let out_dir_btn = widget::<gtk::Button>(builder, "out_dir_btn")?;
    let score_spin = widget::<gtk::SpinButton>(builder, "score_spin")?;
    let threads_spin = widget::<gtk::SpinButton>(builder, "threads_spin")?;
    let diamond_check = widget::<gtk::CheckButton>(builder, "diamond_check")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &query_btn,
        &query_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Query Protein FASTA",
    );
    super::file_chooser::bind_entry_chooser(
        &subject_btn,
        &subject_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Subject Protein FASTA",
    );
    super::file_chooser::bind_entry_chooser(
        &relation_btn,
        &relation_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Relationship Table",
    );
    super::file_chooser::bind_entry_chooser(
        &out_dir_btn,
        &out_dir_entry,
        window,
        super::file_chooser::ChooserMode::Folder,
        "Select Working Directory",
    );
    for entry in [
        &query_entry,
        &subject_entry,
        &relation_entry,
        &out_dir_entry,
    ] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let query = query_entry.text().trim().to_string();
        let subject = subject_entry.text().trim().to_string();
        let relationship = relation_entry.text().trim().to_string();
        for path in [&query, &subject, &relationship] {
            if path.is_empty() || !Path::new(path).is_file() {
                append_log(
                    &log_textview,
                    &format!(
                        "{PREFIX} Error: select query/subject FASTA and the relationship table."
                    ),
                );
                return;
            }
        }
        let out_dir = out_dir_entry.text().trim().to_string();
        if out_dir.is_empty() || !Path::new(&out_dir).is_dir() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select an existing working directory."),
            );
            return;
        }
        let min_score = score_spin.value().trunc() as i64;
        let threads = (threads_spin.value().trunc() as i64).max(1) as usize;
        let use_diamond = diamond_check.is_active();
        append_log(
            &log_textview,
            &format!("{PREFIX} Running reciprocal BLAST ..."),
        );

        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                ppi_predict(
                    Path::new(&query),
                    Path::new(&subject),
                    Path::new(&relationship),
                    Path::new(&out_dir),
                    min_score,
                    threads,
                    use_diamond,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<PpiStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# PPI Predict\nFiltered relationships: {}\nProtein mappings: {}\nPredicted interactions: {}\nFiltered DB: {}\nConfidence: {}\nPredictions: {}\n",
                            stats.filtered_rows,
                            stats.mapping_rows,
                            stats.ppi_pairs,
                            stats.filtered_path,
                            stats.confidence_path,
                            stats.ppi_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# PPI Predict\n\nError:\n{error}\n"),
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
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-ppi-predict-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn mapping_table() -> &'static str {
        concat!(
            "Query_ID\tSubject_Rank\tSubject_ID\tBackward_Rank\tBackward_Query_ID\tStatus\tSubject_Evalue\tSubject_IdentityPercent\tSubject_BitScore\tSubject_WeightedCov\tBackward_Query_Evalue\tBackward_Query_IdentityPercent\tQuery_BitScore\tBackward_Query_WeightedCov\n",
            "q1\t1\ts9\t0\tq1\tHit\t1e-5\t50\t100\t0.5\tnull\tnull\tnull\tnull\n",
            "q1\t1\ts1\t1\tq1\tHit\t1e-5\t90\t300\t0.9\t1e-5\t90\t300\t0.9\n",
            "q2\t1\ts1\t0\tq2\tHit\t1e-5\t80\t200\t0.8\tnull\tnull\tnull\tnull\n",
            "q3\t0\ts2\t1\tq3\tHit\t1e-5\t70\t180\t0.7\t1e-5\t70\t180\t0.7\n",
            "q4\t0\ts3\t0\tq4\tHit\t1e-5\t60\t160\t0.6\t1e-5\t60\t160\t0.6\n",
            "q5\t0\ts4\t0\tq5\tMiss\t1e-5\t50\t140\t0.5\t1e-5\t50\t140\t0.5\n",
            "short\trow\n"
        )
    }

    #[test]
    fn filters_relationship_rows_like_python() {
        let work = temp_dir("filter");
        let relationship = work.join("relations.txt");
        fs::write(
            &relationship,
            concat!(
                "protein1 protein2 score\n",
                "s1 s2 s3 950\n",
                "s1   s2\textra 900.9\n",
                "s1 s2 800\n",
                "s1 missing 950\n",
                "missing s2 950\n",
                "s1 s2 not-a-number\n",
                "s1 s2 900\n"
            ),
        )
        .unwrap();
        let subject_ids: HashSet<String> =
            ["s1", "s2", "s3"].into_iter().map(str::to_string).collect();
        let mut logs = Vec::new();
        let filtered = filter_relationships(&relationship, &subject_ids, 900, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(
            filtered,
            vec![
                vec![
                    "s1".to_string(),
                    "s2".to_string(),
                    "s3".to_string(),
                    "950".to_string()
                ],
                vec![
                    "s1".to_string(),
                    "s2".to_string(),
                    "extra".to_string(),
                    "900.9".to_string()
                ],
                vec!["s1".to_string(), "s2".to_string(), "900".to_string()]
            ]
        );
        assert_eq!(
            logs,
            vec!["[PPI] Skipped 1 row(s) with a non-numeric score".to_string()]
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn writes_confidence_tiers_and_prediction_cartesian_product() {
        let work = temp_dir("predictions");
        let filtered = vec![
            vec![
                "s1".to_string(),
                "s2".to_string(),
                "extra".to_string(),
                "900".to_string(),
            ],
            vec!["s1".to_string(), "s3".to_string(), "910".to_string()],
            vec!["s2".to_string(), "s1".to_string(), "920".to_string()],
            vec!["s1".to_string(), "s4".to_string(), "940".to_string()],
        ];
        let confidence_path = work.join("out.mapping.confidence");
        let ppi_path = work.join("out.PPI.prediction.tab");
        let mut logs = Vec::new();
        let (mapping_rows, pairs) = write_confidence_and_predictions(
            &filtered,
            mapping_table(),
            &confidence_path,
            &ppi_path,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(mapping_rows, 5);
        assert_eq!(pairs, 8);
        assert_eq!(
            fs::read_to_string(&confidence_path).unwrap(),
            concat!(
                "q1\ts1\tExcellent\n",
                "q2\ts1\tGood\n",
                "q3\ts2\tAverage\n",
                "q4\ts3\tFair\n",
                "q5\ts4\tPoor\n"
            )
        );
        assert_eq!(
            fs::read_to_string(&ppi_path).unwrap(),
            concat!(
                "q1:Excellent\tq3:Average\textra\t900\n",
                "q2:Good\tq3:Average\textra\t900\n",
                "q1:Excellent\tq4:Fair\t910\n",
                "q2:Good\tq4:Fair\t910\n",
                "q3:Average\tq1:Excellent\t920\n",
                "q3:Average\tq2:Good\t920\n",
                "q1:Excellent\tq5:Poor\t940\n",
                "q2:Good\tq5:Poor\t940\n"
            )
        );
        assert_eq!(
            logs,
            vec![
                "[PPI] 5 protein mapping(s) with confidence".to_string(),
                "[PPI] Wrote 8 predicted interaction(s)".to_string(),
                format!("[PPI] Wrote {}", ppi_path.display()),
            ]
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn reports_validation_and_empty_filter_errors() {
        let work = temp_dir("errors");
        let query = work.join("query.fa");
        let subject = work.join("subject.fa");
        let relationship = work.join("relations.txt");
        fs::write(&query, ">q1\nMKP\n").unwrap();
        fs::write(&subject, ">s1\nMKP\n").unwrap();
        fs::write(&relationship, "s1 s2 950\n").unwrap();
        let out_dir = work.join("out");
        let mut log = |_message: &str| {};

        assert_eq!(
            ppi_predict(
                &work.join("missing.fa"),
                &subject,
                &relationship,
                &out_dir,
                900,
                1,
                false,
                &mut log
            )
            .unwrap_err(),
            format!(
                "query protein FASTA not found: {}",
                work.join("missing.fa").display()
            )
        );
        assert_eq!(
            ppi_predict(
                &query,
                &work.join("missing.fa"),
                &relationship,
                &out_dir,
                900,
                1,
                false,
                &mut log
            )
            .unwrap_err(),
            format!(
                "subject protein FASTA not found: {}",
                work.join("missing.fa").display()
            )
        );
        assert_eq!(
            ppi_predict(
                &query,
                &subject,
                &work.join("missing.txt"),
                &out_dir,
                900,
                1,
                false,
                &mut log
            )
            .unwrap_err(),
            format!(
                "relationship table not found: {}",
                work.join("missing.txt").display()
            )
        );
        fs::write(&query, ">q1\nM\n").unwrap();
        let not_a_directory = work.join("file");
        fs::write(&not_a_directory, "x").unwrap();
        assert_eq!(
            ppi_predict(
                &query,
                &subject,
                &relationship,
                &not_a_directory,
                900,
                1,
                false,
                &mut log
            )
            .unwrap_err(),
            format!(
                "Working directory is not a directory: {}",
                not_a_directory.display()
            )
        );
        assert_eq!(
            ppi_predict(
                &query,
                &subject,
                &relationship,
                &out_dir,
                1000,
                1,
                false,
                &mut log
            )
            .unwrap_err(),
            "No relationship passed the score filter; check that protein IDs match the subject FASTA (and lower the minimum score)."
        );
        assert!(out_dir.is_dir());
        let _ = fs::remove_dir_all(work);
    }
}
