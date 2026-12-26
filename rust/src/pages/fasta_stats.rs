use std::collections::HashSet;
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::sequence_manipulate::{python_abspath, records_from_file, records_from_text};

const NUCLEIC: &str = "ACGTUNRYSWKMBDHV";
const PROTEIN_LETTERS: &str = "EFILPQZXJO";

#[derive(Debug, Clone, PartialEq)]
pub struct RecordFeatures {
    pub length: usize,
    pub gc_count: usize,
    pub atgc_count: usize,
    pub gc_content: f64,
    pub n_counts: usize,
    pub low_case_counts: usize,
    pub seq_type: String,
}

#[derive(Debug)]
pub struct FastaStatsOutcome {
    pub count: usize,
    pub total_len: u128,
    pub summary: String,
}

fn single_letter(letter: &str) -> Option<char> {
    let mut characters = letter.chars();
    match (characters.next(), characters.next()) {
        (Some(character), None) => Some(character),
        _ => None,
    }
}

pub fn detect_seq_type(sequence: &str) -> String {
    let letters: HashSet<String> = sequence
        .chars()
        .filter(|character| character.is_alphabetic())
        .map(|character| character.to_uppercase().collect::<String>())
        .collect();
    if letters.is_empty() {
        return "Unknown".to_string();
    }
    let letters_are_nucleic = letters
        .iter()
        .all(|letter| single_letter(letter).is_some_and(|character| NUCLEIC.contains(character)));
    let has_protein_letter = letters.iter().any(|letter| {
        single_letter(letter).is_some_and(|character| PROTEIN_LETTERS.contains(character))
    });
    if sequence.contains('*') || !letters_are_nucleic || has_protein_letter {
        return "Protein".to_string();
    }
    if letters.contains("U") && !letters.contains("T") {
        "RNA".to_string()
    } else {
        "DNA".to_string()
    }
}

pub fn record_features(sequence: &str) -> RecordFeatures {
    let upper: String = sequence
        .chars()
        .flat_map(|character| character.to_uppercase())
        .collect();
    let gc_count = upper.matches('G').count() + upper.matches('C').count();
    let atgc_count = gc_count
        + upper.matches('A').count()
        + upper.matches('T').count()
        + upper.matches('U').count();
    let gc_content = if atgc_count == 0 {
        0.0
    } else {
        gc_count as f64 / atgc_count as f64 * 100.0
    };
    RecordFeatures {
        length: sequence.chars().count(),
        gc_count,
        atgc_count,
        gc_content,
        n_counts: upper.matches('N').count(),
        low_case_counts: sequence
            .chars()
            .filter(|character| character.is_lowercase())
            .count(),
        seq_type: detect_seq_type(sequence),
    }
}

fn n50(lengths: &[usize]) -> usize {
    if lengths.is_empty() {
        return 0;
    }
    let total: u128 = lengths.iter().map(|length| *length as u128).sum();
    if total == 0 {
        return 0;
    }
    let mut ordered = lengths.to_vec();
    ordered.sort_unstable_by(|first, second| second.cmp(first));
    let mut running: u128 = 0;
    let half = total as f64 / 2.0;
    for length in ordered {
        running += length as u128;
        if running as f64 >= half {
            return length;
        }
    }
    0
}

fn median_length(lengths: &[usize]) -> f64 {
    if lengths.is_empty() {
        return 0.0;
    }
    let mut ordered = lengths.to_vec();
    ordered.sort_unstable();
    let middle = ordered.len() / 2;
    if ordered.len() % 2 == 1 {
        ordered[middle] as f64
    } else {
        (ordered[middle - 1] as u128 + ordered[middle] as u128) as f64 / 2.0
    }
}

fn fmt_number(value: f64) -> String {
    if (value - value.round()).abs() < 1e-9 {
        format!("{value:.0}")
    } else {
        format!("{value:.2}")
    }
}

pub fn fasta_stats(
    input_path: Option<&Path>,
    pasted_text: &str,
    output_path: Option<&Path>,
    keep_only_length: bool,
) -> Result<FastaStatsOutcome, String> {
    let records = match input_path {
        Some(path) => records_from_file(path)?,
        None => records_from_text(pasted_text),
    };
    let features: Vec<(String, RecordFeatures)> = records
        .into_iter()
        .map(|(record_id, sequence)| (record_id, record_features(&sequence)))
        .collect();

    let output = output_path.filter(|path| !path.as_os_str().is_empty());
    if let Some(path) = output {
        let mut file = File::create(path).map_err(|error| error.to_string())?;
        let header = if keep_only_length {
            "SeqID\tLength\n"
        } else {
            "SeqID\tLength\tGC_Content\tN_Counts\tSeq_Type\n"
        };
        file.write_all(header.as_bytes())
            .map_err(|error| error.to_string())?;
        for (record_id, feature) in &features {
            let line = if keep_only_length {
                format!("{record_id}\t{}\n", feature.length)
            } else {
                format!(
                    "{record_id}\t{}\t{:.2}\t{}\t{}\n",
                    feature.length, feature.gc_content, feature.n_counts, feature.seq_type
                )
            };
            file.write_all(line.as_bytes())
                .map_err(|error| error.to_string())?;
        }
    }
    if features.is_empty() {
        return Err("No FASTA records found in input.".to_string());
    }

    let mut lengths = Vec::with_capacity(features.len());
    let mut total_len: u128 = 0;
    let mut total_n: u128 = 0;
    let mut total_low: u128 = 0;
    let mut total_gc: u128 = 0;
    let mut total_atgc: u128 = 0;
    let mut min_len: Option<usize> = None;
    let mut max_len: Option<usize> = None;
    let mut min_id: Option<String> = None;
    let mut max_id: Option<String> = None;
    for (record_id, feature) in &features {
        lengths.push(feature.length);
        total_len += feature.length as u128;
        total_n += feature.n_counts as u128;
        total_low += feature.low_case_counts as u128;
        total_gc += feature.gc_count as u128;
        total_atgc += feature.atgc_count as u128;
        if min_len.is_none_or(|length| feature.length < length) {
            min_len = Some(feature.length);
            min_id = Some(record_id.clone());
        }
        if max_len.is_none_or(|length| feature.length > length) {
            max_len = Some(feature.length);
            max_id = Some(record_id.clone());
        }
    }
    let count = features.len();
    let min_len = min_len.expect("non-empty feature list has a minimum");
    let max_len = max_len.expect("non-empty feature list has a maximum");
    let mean_len = total_len as f64 / count as f64;
    let median_len = median_length(&lengths);
    let total_gc_content = if total_atgc == 0 {
        0.0
    } else {
        total_gc as f64 / total_atgc as f64 * 100.0
    };
    let summary = format!(
        "Total_Len: {total_len}\n\
         Total_Seq_Num: {count}\n\
         Total_N_Counts: {total_n}\n\
         Total_LowCase_Counts: {total_low}\n\
         Total_GC_content (%): {total_gc_content:.2}\n\
         Minimum Len: {min_len}\n\
         Maximum Len: {max_len}\n\
         Mean Len: {mean_len:.2}\n\
         Median Len: {}\n\
         N50: {}\n\
         Min Length ID: {}\n\
         Max Length ID: {}\n",
        fmt_number(median_len),
        n50(&lengths),
        min_id.expect("non-empty feature list has a minimum ID"),
        max_id.expect("non-empty feature list has a maximum ID")
    );
    Ok(FastaStatsOutcome {
        count,
        total_len,
        summary,
    })
}

fn directory_output_path(input_path: Option<&str>, directory: &str, pasted_base: &str) -> String {
    let base = match input_path.and_then(|path| Path::new(path).file_stem()) {
        Some(stem) => format!("{}.stat", stem.to_string_lossy()),
        None => pasted_base.to_string(),
    };
    Path::new(directory)
        .join(format!("{base}.tsv"))
        .to_string_lossy()
        .into_owned()
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Fasta Stats page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_notebook = widget::<gtk::Notebook>(builder, "input_notebook")?;
    let input_entry = widget::<gtk::Entry>(builder, "input_fasta_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_fasta_btn")?;
    let seq_textview = widget::<gtk::TextView>(builder, "seq_textview")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_stat_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_stat_btn")?;
    let keep_only_check = widget::<gtk::CheckButton>(builder, "keep_only_length_check")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_file_chooser(
        &input_btn,
        &input_entry,
        window,
        ChooserMode::OpenFile,
        "Select Input Fasta File",
    );
    bind_file_chooser(
        &output_btn,
        &output_entry,
        window,
        ChooserMode::SaveFile,
        "Save Output Stat File",
    );
    attach_input_drop(&input_entry);
    attach_output_drop(&output_entry, &input_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    let input_notebook_for_run = input_notebook.clone();
    let input_entry_for_run = input_entry.clone();
    let seq_textview_for_run = seq_textview.clone();
    let output_entry_for_run = output_entry.clone();
    let keep_only_for_run = keep_only_check.clone();
    run_button.connect_clicked(move |_| {
        let mut input_path: Option<String> = None;
        let mut pasted_text = String::new();
        if input_notebook_for_run.current_page() == Some(0) {
            let path = input_entry_for_run.text().trim().to_string();
            if path.is_empty() || !Path::new(&path).is_file() {
                append_log(
                    &log_for_run,
                    &format!(
                        "Error: Input FASTA file not found: {}",
                        if path.is_empty() { "(not set)" } else { &path }
                    ),
                );
                return;
            }
            input_path = Some(path);
        } else {
            pasted_text = read_text(&seq_textview_for_run);
            if pasted_text.trim().is_empty() {
                append_log(&log_for_run, "Error: Seq Input is empty.");
                return;
            }
        }

        let mut output_path = output_entry_for_run.text().trim().to_string();
        if !output_path.is_empty() && Path::new(&output_path).is_dir() {
            output_path =
                directory_output_path(input_path.as_deref(), &output_path, "pasted_sequences.stat");
            output_entry_for_run.set_text(&output_path);
        }
        if !output_path.is_empty() {
            let absolute = python_abspath(Path::new(&output_path));
            let out_dir = absolute
                .parent()
                .map(Path::to_path_buf)
                .unwrap_or_else(|| absolute.clone());
            if !out_dir.is_dir() {
                append_log(
                    &log_for_run,
                    &format!(
                        "Error: Output directory does not exist: {}",
                        out_dir.display()
                    ),
                );
                return;
            }
        }

        let keep_only = keep_only_for_run.is_active();
        let source_label = input_path.as_deref().unwrap_or("Seq Input");
        let destination = if output_path.is_empty() {
            " (no output file)".to_string()
        } else {
            format!(" -> {output_path}")
        };
        append_log(
            &log_for_run,
            &format!("[Stats] Starting: {source_label}{destination}"),
        );

        let input_for_worker = input_path.map(PathBuf::from);
        let output_for_worker = if output_path.is_empty() {
            None
        } else {
            Some(PathBuf::from(&output_path))
        };
        let output_for_done = output_path.clone();
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        state.run(
            move || {
                fasta_stats(
                    input_for_worker.as_deref(),
                    &pasted_text,
                    output_for_worker.as_deref(),
                    keep_only,
                )
            },
            move |outcome| match outcome {
                Ok(result) => {
                    let mut message = format!(
                        "[Stats] Finished: {} sequence(s), total length {}.",
                        result.count, result.total_len
                    );
                    if !output_for_done.is_empty() {
                        message.push_str(&format!(
                            "\n[Stats] Per-sequence stats written to: {output_for_done}"
                        ));
                    }
                    append_log(&log_for_done, &message);
                    set_result(&result_for_done, &result.summary);
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[Stats] Error: {error}"));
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

fn attach_input_drop(entry: &gtk::Entry) {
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
        if path.is_dir() {
            return false;
        }
        drop_entry.set_text(&path.to_string_lossy());
        true
    });
    entry.add_controller(target);
}

fn attach_output_drop(entry: &gtk::Entry, input_entry: &gtk::Entry) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_entry = entry.clone();
    let input_entry = input_entry.clone();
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
        if path.is_dir() {
            let input_fa = input_entry.text().trim().to_string();
            let output = directory_output_path(
                if input_fa.is_empty() {
                    None
                } else {
                    Some(&input_fa)
                },
                &path.to_string_lossy(),
                "fasta_stats",
            );
            drop_entry.set_text(&output);
        } else {
            drop_entry.set_text(&path.to_string_lossy());
        }
        true
    });
    entry.add_controller(target);
}

fn bind_file_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    mode: ChooserMode,
    title: &'static str,
) {
    let entry = entry.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title(title);
        dialog.set_modal(true);
        let entry = entry.clone();
        let apply = move |file: gio::File| {
            if let Some(path) = file.path() {
                entry.set_text(&path.to_string_lossy());
            }
        };
        match mode {
            ChooserMode::OpenFile => {
                dialog.open(Some(&window), None::<&gio::Cancellable>, move |result| {
                    if let Ok(file) = result {
                        apply(file);
                    }
                });
            }
            ChooserMode::SaveFile => {
                dialog.save(Some(&window), None::<&gio::Cancellable>, move |result| {
                    if let Ok(file) = result {
                        apply(file);
                    }
                });
            }
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-stats-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    const BASIC: &str = ">s1 desc\nACGTN\n>s2\nGGCCaa\n>s3\nACGU\n";
    const BASIC_SUMMARY: &str = "Total_Len: 15\nTotal_Seq_Num: 3\nTotal_N_Counts: 1\nTotal_LowCase_Counts: 2\nTotal_GC_content (%): 57.14\nMinimum Len: 4\nMaximum Len: 6\nMean Len: 5.00\nMedian Len: 5\nN50: 5\nMin Length ID: s3\nMax Length ID: s2\n";

    #[test]
    fn type_detection_and_record_features_match_python() {
        let features = record_features("ACGTN");
        assert_eq!(
            features,
            RecordFeatures {
                length: 5,
                gc_count: 2,
                atgc_count: 4,
                gc_content: 50.0,
                n_counts: 1,
                low_case_counts: 0,
                seq_type: "DNA".to_string()
            }
        );
        let features = record_features("GGCCaa");
        assert_eq!(features.length, 6);
        assert_eq!(features.gc_count, 4);
        assert_eq!(features.atgc_count, 6);
        assert!((features.gc_content - 66.66666666666666).abs() < 1e-12);
        assert_eq!(features.low_case_counts, 2);
        assert_eq!(features.seq_type, "DNA");
        assert_eq!(record_features("ACGU").seq_type, "RNA");
        assert_eq!(record_features("ACGTU").seq_type, "DNA");
        assert_eq!(record_features("NNNN").seq_type, "DNA");
        assert_eq!(record_features("").seq_type, "Unknown");
        assert_eq!(record_features("123").seq_type, "Unknown");
        assert_eq!(record_features("*").seq_type, "Unknown");
        assert_eq!(record_features("ACGT*").seq_type, "Protein");
        assert_eq!(record_features("EFIL").seq_type, "Protein");
        assert_eq!(record_features("B").seq_type, "DNA");
        assert_eq!(record_features("acgt").seq_type, "DNA");
        assert_eq!(record_features("acgt").low_case_counts, 4);
    }

    #[test]
    fn n50_median_and_number_format_match_python() {
        assert_eq!(n50(&[]), 0);
        assert_eq!(n50(&[1]), 1);
        assert_eq!(n50(&[1, 2]), 2);
        assert_eq!(n50(&[1, 2, 3, 4]), 3);
        assert_eq!(n50(&[5, 5, 5]), 5);
        assert_eq!(median_length(&[]), 0.0);
        assert_eq!(median_length(&[1]), 1.0);
        assert_eq!(median_length(&[1, 2]), 1.5);
        assert_eq!(median_length(&[1, 2, 3, 4]), 2.5);
        assert_eq!(fmt_number(0.0), "0");
        assert_eq!(fmt_number(1.0), "1");
        assert_eq!(fmt_number(1.5), "1.50");
        assert_eq!(fmt_number(1.234), "1.23");
        assert_eq!(fmt_number(1.235), "1.24");
        assert_eq!(fmt_number(1.005), "1.00");
        assert_eq!(fmt_number(2.675), "2.67");
    }

    #[test]
    fn stats_summary_and_output_modes_match_python() {
        let root = temp_path("summary");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("input.fa");
        std::fs::write(&input, BASIC).unwrap();
        let output = root.join("stats.tsv");
        let outcome = fasta_stats(Some(&input), "", Some(&output), false).unwrap();
        assert_eq!(outcome.count, 3);
        assert_eq!(outcome.total_len, 15);
        assert_eq!(outcome.summary, BASIC_SUMMARY);
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            "SeqID\tLength\tGC_Content\tN_Counts\tSeq_Type\ns1\t5\t50.00\t1\tDNA\ns2\t6\t66.67\t0\tDNA\ns3\t4\t50.00\t0\tRNA\n"
        );

        let lengths = root.join("lengths.tsv");
        let outcome = fasta_stats(None, BASIC, Some(&lengths), true).unwrap();
        assert_eq!(outcome.summary, BASIC_SUMMARY);
        assert_eq!(
            std::fs::read_to_string(&lengths).unwrap(),
            "SeqID\tLength\ns1\t5\ns2\t6\ns3\t4\n"
        );

        let empty = root.join("empty.tsv");
        let error = fasta_stats(None, "", Some(&empty), false).unwrap_err();
        assert_eq!(error, "No FASTA records found in input.");
        assert_eq!(
            std::fs::read_to_string(&empty).unwrap(),
            "SeqID\tLength\tGC_Content\tN_Counts\tSeq_Type\n"
        );
        let empty_lengths = root.join("empty-lengths.tsv");
        let error = fasta_stats(None, "\n\n", Some(&empty_lengths), true).unwrap_err();
        assert_eq!(error, "No FASTA records found in input.");
        assert_eq!(
            std::fs::read_to_string(&empty_lengths).unwrap(),
            "SeqID\tLength\n"
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn directory_output_paths_match_python() {
        let root = temp_path("dirname");
        std::fs::create_dir_all(&root).unwrap();
        let directory = root.to_string_lossy();
        assert_eq!(
            directory_output_path(Some("/tmp/in/sample.fa"), &directory, "x"),
            root.join("sample.stat.tsv").to_string_lossy()
        );
        assert_eq!(
            directory_output_path(None, &directory, "pasted_sequences.stat"),
            root.join("pasted_sequences.stat.tsv").to_string_lossy()
        );
        assert_eq!(
            directory_output_path(None, &directory, "fasta_stats"),
            root.join("fasta_stats.tsv").to_string_lossy()
        );
        let _ = std::fs::remove_dir_all(root);
    }
}
