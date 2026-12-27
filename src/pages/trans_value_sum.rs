use std::collections::{HashMap, HashSet};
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

const PREFIX: &str = "[TransSum]";

fn parse_float(text: &str) -> Option<f64> {
    let lowered = text.trim().to_ascii_lowercase();
    match lowered.as_str() {
        "inf" | "+inf" | "infinity" | "+infinity" => Some(f64::INFINITY),
        "-inf" | "-infinity" => Some(f64::NEG_INFINITY),
        "nan" | "+nan" | "-nan" => Some(f64::NAN),
        _ => parse_python_float(text),
    }
}

fn java_split(line: &str) -> Vec<&str> {
    let mut parts: Vec<&str> = line.split('\t').collect();
    while parts.last().is_some_and(|part| part.is_empty()) {
        parts.pop();
    }
    parts
}

struct GeneTranscripts {
    gene: String,
    transcripts: JavaStringSet,
}

pub(crate) fn trans_value_sum_text(
    matrix_text: &str,
    map_text: &str,
    log: &mut dyn FnMut(&str),
) -> Result<String, String> {
    let mut genes: Vec<GeneTranscripts> = Vec::new();
    let mut gene_indexes: HashMap<String, usize> = HashMap::new();
    for line in py_splitlines(map_text) {
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 2 {
            let excerpt: String = line.chars().take(60).collect();
            log(&format!(
                "{PREFIX} Skip map line: {}",
                python_repr(&excerpt)
            ));
            continue;
        }
        let transcript = columns[0];
        let gene = columns[1];
        let index = match gene_indexes.get(gene) {
            Some(index) => *index,
            None => {
                let index = genes.len();
                genes.push(GeneTranscripts {
                    gene: gene.to_string(),
                    transcripts: JavaStringSet::new(),
                });
                gene_indexes.insert(gene.to_string(), index);
                index
            }
        };
        genes[index].transcripts.add(transcript);
    }

    let lines = py_splitlines(matrix_text);
    let Some(header_line) = lines.first() else {
        return Err("The expression matrix is empty.".to_string());
    };
    let header: Vec<&str> = header_line.split('\t').collect();
    let mut sample_values: HashMap<String, HashMap<String, f64>> = HashMap::new();
    for name in header.iter().skip(1) {
        sample_values.entry((*name).to_string()).or_default();
    }
    for line in &lines[1..] {
        let columns = java_split(line);
        let Some(transcript) = columns.first().copied() else {
            return Err("The expression matrix contains an empty row.".to_string());
        };
        for index in 1..header.len() {
            let Some(text) = columns.get(index) else {
                let excerpt: String = line.chars().take(60).collect();
                return Err(format!(
                    "The expression matrix has fewer columns than the header on line: {}",
                    python_repr(&excerpt)
                ));
            };
            let Some(value) = parse_float(text) else {
                return Err(format!(
                    "could not convert string to float: {}",
                    python_repr(text)
                ));
            };
            sample_values
                .entry(header[index].to_string())
                .or_default()
                .insert(transcript.to_string(), value);
        }
    }

    let mut output: Vec<String> = vec![header.join("\t")];
    let mut not_detected: HashSet<String> = HashSet::new();
    let mut reported = false;
    for gene in &genes {
        let mut cells = Vec::new();
        for index in 1..header.len() {
            let sample = header[index];
            let values = sample_values
                .get(sample)
                .expect("sample map was created from the header");
            let mut total = 0.0;
            for transcript in gene.transcripts.iteration_order() {
                if let Some(value) = values.get(&transcript) {
                    total += *value;
                } else {
                    if !reported {
                        log(&format!(
                            "{PREFIX} Warning: Expression Matrix do not cover transcript:[{transcript}]"
                        ));
                        reported = true;
                    }
                    not_detected.insert(transcript);
                }
            }
            cells.push(java_double_to_string(total));
        }
        output.push(format!("{}\t{}", gene.gene, cells.join("\t")));
    }
    log(&format!(
        "{PREFIX} {} transcripts are not detected.",
        not_detected.len()
    ));
    Ok(output.into_iter().map(|line| format!("{line}\n")).collect())
}

pub(crate) fn trans_value_sum<F>(
    matrix_path: &Path,
    map_path: &Path,
    out_path: Option<&Path>,
    log: &mut F,
) -> Result<String, String>
where
    F: FnMut(&str),
{
    if !matrix_path.is_file() {
        return Err(format!(
            "Expression matrix not found: {}",
            matrix_path.display()
        ));
    }
    if !map_path.is_file() {
        return Err(format!("Transcript map not found: {}", map_path.display()));
    }
    let matrix_bytes = fs::read(matrix_path).map_err(|error| error.to_string())?;
    let map_bytes = fs::read(map_path).map_err(|error| error.to_string())?;
    let matrix_text = String::from_utf8_lossy(&matrix_bytes);
    let map_text = String::from_utf8_lossy(&map_bytes);
    let mut emit = |message: &str| log(message);
    let result = trans_value_sum_text(&matrix_text, &map_text, &mut emit)?;
    if let Some(out_path) = out_path {
        fs::write(out_path, result.as_bytes()).map_err(|error| error.to_string())?;
        log(&format!("{PREFIX} Wrote {}", out_path.display()));
    }
    Ok(result)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Trans Value Sum page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let map_entry = widget::<gtk::Entry>(builder, "map_entry")?;
    let map_btn = widget::<gtk::Button>(builder, "map_btn")?;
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
        "Select Transcript Matrix",
    );
    super::file_chooser::bind_entry_chooser(
        &map_btn,
        &map_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Transcript-to-Gene Map",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Gene Matrix",
    );
    for entry in [&input_entry, &map_entry, &output_entry] {
        add_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let matrix = input_entry.text().trim().to_string();
        if matrix.is_empty() || !Path::new(&matrix).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a transcript matrix file."),
            );
            return;
        }
        let map_path = map_entry.text().trim().to_string();
        if map_path.is_empty() || !Path::new(&map_path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a transcript-to-gene map."),
            );
            return;
        }
        let out_path = output_entry.text().trim().to_string();
        append_log(&log_textview, &format!("{PREFIX} Summing {matrix} ..."));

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
                trans_value_sum(Path::new(&matrix), Path::new(&map_path), output, &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let mut heading = "# Trans Value Sum\n".to_string();
                    if !out_path_for_done.is_empty() {
                        heading.push_str(&format!("Output: {out_path_for_done}\n\n"));
                    }
                    set_result(&result_view, &format!("{heading}{result}"));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Trans Value Sum\n\nError:\n{error}\n"),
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
            "gntools-rs-trans-value-sum-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    const MATRIX: &str =
        "Transcript\tT1\tT2\tT3\nTX1\t1.5\t2\t3\nTX2\t2\t4\t6\nTX3\t3\t8\t9\nTX4\t4\t16\t12\n";
    const MAP: &str = "TX1\tG1\nTX2\tG1\nTX3\tG2\nTX4\tG3\nTX2\tG1\nbad\n";

    #[test]
    fn sums_match_python_reference_and_logs() {
        let mut logs = Vec::new();
        let result =
            trans_value_sum_text(MATRIX, MAP, &mut |message| logs.push(message.to_string()))
                .unwrap();
        assert_eq!(
            result,
            "Transcript\tT1\tT2\tT3\nG1\t3.5\t6.0\t9.0\nG2\t3.0\t8.0\t9.0\nG3\t4.0\t16.0\t12.0\n"
        );
        assert_eq!(
            logs,
            vec![
                "[TransSum] Skip map line: 'bad'",
                "[TransSum] 0 transcripts are not detected."
            ]
        );
    }

    #[test]
    fn missing_transcripts_report_once_and_last_row_wins() {
        let mut logs = Vec::new();
        let result = trans_value_sum_text(
            "Transcript\tT1\tT2\nTX1\t1\t2\nTX2\t3\t4\n",
            "TX1\tG1\nTX2\tG2\nTX3\tG3\n",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(
            result,
            "Transcript\tT1\tT2\nG1\t1.0\t2.0\nG2\t3.0\t4.0\nG3\t0.0\t0.0\n"
        );
        assert_eq!(
            logs,
            vec![
                "[TransSum] Warning: Expression Matrix do not cover transcript:[TX3]",
                "[TransSum] 1 transcripts are not detected."
            ]
        );

        let mut logs = Vec::new();
        let result = trans_value_sum_text(
            "Transcript\tT1\tT2\nTX1\t1\t2\tIGNORED\nTX2\t3\t4\tIGNORED\nTX1\t10\t20\tIGNORED\n",
            "TX1\tG1\nTX2\tG1\n",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(result, "Transcript\tT1\tT2\nG1\t13.0\t24.0\n");
        assert_eq!(logs, vec!["[TransSum] 0 transcripts are not detected."]);
    }

    #[test]
    fn short_rows_and_invalid_numbers_report_errors() {
        let error =
            trans_value_sum_text("Transcript\tT1\tT2\nTX1\t1\t\n", "TX1\tG1\n", &mut |_| {})
                .unwrap_err();
        assert_eq!(
            error,
            "The expression matrix has fewer columns than the header on line: 'TX1\\t1\\t'"
        );
        let error = trans_value_sum_text(
            "Transcript\tT1\nTX1\tnot-a-number\n",
            "TX1\tG1\n",
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(error, "could not convert string to float: 'not-a-number'");
    }

    #[test]
    fn file_wrapper_writes_output_and_reports_missing_inputs() {
        let work = temp_dir("files");
        let matrix = work.join("matrix.tsv");
        let map = work.join("map.tsv");
        let output = work.join("genes.tsv");
        fs::write(&matrix, MATRIX).unwrap();
        fs::write(&map, MAP).unwrap();
        let mut logs = Vec::new();
        let result = trans_value_sum(&matrix, &map, Some(&output), &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(fs::read_to_string(&output).unwrap(), result);
        assert!(logs.iter().any(|line| line.contains("Wrote")));

        let error =
            trans_value_sum(&work.join("missing.tsv"), &map, None, &mut |_| {}).unwrap_err();
        assert!(error.starts_with("Expression matrix not found:"));
        let _ = fs::remove_dir_all(work);
    }
}
