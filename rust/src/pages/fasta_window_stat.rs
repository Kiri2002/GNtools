use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};

use gtk::glib;
use gtk::prelude::*;
use num_bigint::BigInt;

use super::RunState;
use super::id_prefix::split_header;
use super::id_simplify::{parse_fasta_headers, read_file_text};
use super::python_numeric::{bigint_is_negative, bigint_is_positive};
use super::sequence_manipulate::{python_abspath, split_universal_lines};
use super::table_cast::{py_splitlines, python_repr};

const DISPLAY_LIMIT: usize = 1_000_000;
const TRUNCATION_NOTE: &str = "\n# ... Result truncated at 1,000,000 characters. Set an output prefix to save the full result. ...\n";

#[derive(Debug)]
pub struct WindowOutcome {
    pub summary: String,
    pub result: String,
}

#[derive(Debug, Clone, PartialEq)]
struct WindowStat {
    start: usize,
    end: usize,
    gc_ratio: f64,
    gc_skew: f64,
    n_ratio: f64,
}

fn base_index(character: char) -> Option<usize> {
    match character {
        'A' => Some(0),
        'C' => Some(1),
        'G' => Some(2),
        'T' => Some(3),
        'N' => Some(4),
        _ => None,
    }
}

fn count_bases(characters: &[char]) -> [usize; 5] {
    let mut counts = [0usize; 5];
    for &character in characters {
        if let Some(index) = base_index(character) {
            counts[index] += 1;
        }
    }
    counts
}

struct WindowStatsIter {
    upper: Vec<char>,
    window_size: usize,
    step: usize,
    start: usize,
    end: usize,
    counts: [usize; 5],
    done: bool,
}

impl WindowStatsIter {
    fn new(sequence: &str, window_size: usize, overlap: usize) -> Result<Self, String> {
        if window_size == 0 {
            return Err("window_size must be positive".to_string());
        }
        if overlap >= window_size {
            return Err("overlap must be >= 0 and smaller than window_size".to_string());
        }
        let step = window_size - overlap;
        let upper: Vec<char> = sequence.to_uppercase().chars().collect();
        let length = upper.len();
        if length == 0 {
            return Ok(Self {
                upper,
                window_size,
                step,
                start: 0,
                end: 0,
                counts: [0; 5],
                done: true,
            });
        }
        let end = window_size.min(length);
        let counts = count_bases(&upper[..end]);
        Ok(Self {
            upper,
            window_size,
            step,
            start: 0,
            end,
            counts,
            done: false,
        })
    }
}

impl Iterator for WindowStatsIter {
    type Item = WindowStat;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let window_length = self.end - self.start;
        let a = self.counts[0];
        let c = self.counts[1];
        let g = self.counts[2];
        let t = self.counts[3];
        let n = self.counts[4];
        let atgc = a + c + g + t;
        let gc = c + g;
        let gc_ratio = if atgc > 0 {
            gc as f64 / atgc as f64
        } else {
            0.0
        };
        let gc_skew = if gc > 0 {
            (g as f64 - c as f64) / gc as f64
        } else {
            0.0
        };
        let n_ratio = if window_length > 0 {
            n as f64 / window_length as f64
        } else {
            0.0
        };
        let result = WindowStat {
            start: self.start,
            end: self.end,
            gc_ratio,
            gc_skew,
            n_ratio,
        };
        let length = self.upper.len();
        if self.end >= length {
            self.done = true;
            return Some(result);
        }
        let next_start = self.start + self.step;
        let next_end = next_start.saturating_add(self.window_size).min(length);
        let removed = count_bases(&self.upper[self.start..next_start]);
        let added = count_bases(&self.upper[self.end..next_end]);
        for index in 0..5 {
            self.counts[index] = self.counts[index] + added[index] - removed[index];
        }
        self.start = next_start;
        self.end = next_end;
        Some(result)
    }
}

#[allow(dead_code)]
pub fn window_stat_records(
    input_path: Option<&Path>,
    pasted_text: &str,
    window_size: usize,
    overlap: usize,
    prefix: Option<&str>,
) -> Result<WindowOutcome, String> {
    window_stat_records_exact(
        input_path,
        pasted_text,
        BigInt::from(window_size),
        BigInt::from(overlap),
        prefix,
    )
}

fn window_stat_records_exact(
    input_path: Option<&Path>,
    pasted_text: &str,
    window_size: BigInt,
    overlap: BigInt,
    prefix: Option<&str>,
) -> Result<WindowOutcome, String> {
    if !bigint_is_positive(&window_size) {
        return Err("window_size must be positive".to_string());
    }
    if bigint_is_negative(&overlap) {
        return Err("overlap must be >= 0 and smaller than window_size".to_string());
    }
    if overlap >= window_size {
        return Err("overlap must be >= 0 and smaller than window_size".to_string());
    }
    let step = &window_size - &overlap;
    let (iteration_window, iteration_overlap) = match usize::try_from(&window_size) {
        Ok(window) => (window, usize::try_from(&overlap).unwrap_or(usize::MAX)),
        // Python allows an arbitrarily large window. Since every in-memory
        // sequence is bounded by usize::MAX, it still produces one window
        // covering the sequence when overlap is smaller than window.
        Err(_) => (usize::MAX, 0),
    };

    // Read the full input before opening any output so an output suffix that
    // matches the input path is safe.
    let from_file = input_path.is_some();
    let input_text = match input_path {
        Some(path) => read_file_text(path)?,
        None => pasted_text.to_string(),
    };
    let records = if from_file {
        parse_fasta_headers(split_universal_lines(&input_text))
    } else {
        parse_fasta_headers(py_splitlines(&input_text))
    };
    let prefix = prefix.filter(|prefix| !prefix.is_empty());

    let mut gc_ratio_file = match prefix {
        Some(prefix) => {
            Some(File::create(format!("{prefix}.GCratio")).map_err(|error| error.to_string())?)
        }
        None => None,
    };
    let mut gc_skew_file = match prefix {
        Some(prefix) => {
            Some(File::create(format!("{prefix}.GCskew")).map_err(|error| error.to_string())?)
        }
        None => None,
    };
    let mut n_ratio_file = match prefix {
        Some(prefix) => {
            Some(File::create(format!("{prefix}.Nratio")).map_err(|error| error.to_string())?)
        }
        None => None,
    };
    if records.is_empty() {
        return Err("No FASTA records found in input.".to_string());
    }

    let mut preview = format!(
        "# Window size: {window_size}, overlap: {overlap}, step: {step}; coordinates are 0-based and end-exclusive\n#SeqID\tStart\tEnd\tGCratio\tGCskew\tNratio\n"
    );
    let mut shown = preview.chars().count();
    let mut truncated = false;
    let mut window_count = 0usize;
    let mut seq_count = 0usize;

    for (header, sequence) in records {
        seq_count += 1;
        let (seq_id, _) = split_header(&header);
        let windows = WindowStatsIter::new(&sequence, iteration_window, iteration_overlap)?;
        for stat in windows {
            window_count += 1;
            let gc_ratio = format!("{:.4}", stat.gc_ratio);
            let gc_skew = format!("{:.4}", stat.gc_skew);
            let n_ratio = format!("{:.4}", stat.n_ratio);
            if let Some(file) = gc_ratio_file.as_mut() {
                let line = format!("{seq_id}\t{}\t{}\t{gc_ratio}\n", stat.start, stat.end);
                file.write_all(line.as_bytes())
                    .map_err(|error| error.to_string())?;
            }
            if let Some(file) = gc_skew_file.as_mut() {
                let line = format!("{seq_id}\t{}\t{}\t{gc_skew}\n", stat.start, stat.end);
                file.write_all(line.as_bytes())
                    .map_err(|error| error.to_string())?;
            }
            if let Some(file) = n_ratio_file.as_mut() {
                let line = format!("{seq_id}\t{}\t{}\t{n_ratio}\n", stat.start, stat.end);
                file.write_all(line.as_bytes())
                    .map_err(|error| error.to_string())?;
            }
            let line = format!(
                "{seq_id}\t{}\t{}\t{gc_ratio}\t{gc_skew}\t{n_ratio}\n",
                stat.start, stat.end
            );
            if shown < DISPLAY_LIMIT {
                let remaining = DISPLAY_LIMIT - shown;
                let mut characters = line.chars();
                let mut take = String::new();
                let mut taken = 0usize;
                for _ in 0..remaining {
                    match characters.next() {
                        Some(character) => {
                            take.push(character);
                            taken += 1;
                        }
                        None => break,
                    }
                }
                if characters.next().is_some() {
                    truncated = true;
                }
                shown += taken;
                preview.push_str(&take);
            } else {
                truncated = true;
            }
        }
    }
    if seq_count == 0 {
        return Err("No FASTA records found in input.".to_string());
    }
    if window_count == 0 {
        return Err("No windows could be computed (empty sequence(s)).".to_string());
    }
    if truncated {
        preview.push_str(TRUNCATION_NOTE);
    }

    let mut summary =
        format!("[WindowStat] Finished: {window_count} window(s) from {seq_count} sequence(s).");
    if let Some(prefix) = prefix {
        summary.push_str(&format!(
            "\n[WindowStat] Output files:\n  {prefix}.GCratio\n  {prefix}.GCskew\n  {prefix}.Nratio"
        ));
    }
    if truncated {
        summary.push_str("\n[WindowStat] Warning: Result truncated at 1,000,000 characters.");
    }
    Ok(WindowOutcome {
        summary,
        result: preview,
    })
}

fn parse_python_int(text: &str) -> Option<BigInt> {
    super::python_numeric::parse_python_bigint(text)
}

fn directory_prefix(input_path: Option<&str>, directory: &str) -> String {
    let base = match input_path.map(super::python_stem::python_stem) {
        Some(stem) => stem,
        None => "pasted_sequence".to_string(),
    };
    Path::new(directory)
        .join(format!("{base}.Window.Stat"))
        .to_string_lossy()
        .into_owned()
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Fasta Window Stat page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    Folder,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_notebook = widget::<gtk::Notebook>(builder, "input_notebook")?;
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_browse_btn = widget::<gtk::Button>(builder, "input_browse_btn")?;
    let input_textview = widget::<gtk::TextView>(builder, "input_textview")?;
    let window_size_entry = widget::<gtk::Entry>(builder, "window_size_entry")?;
    let window_overlap_entry = widget::<gtk::Entry>(builder, "window_overlap_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_browse_btn = widget::<gtk::Button>(builder, "output_browse_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_file_chooser(
        &input_browse_btn,
        &input_entry,
        window,
        ChooserMode::OpenFile,
        "Select Input Fasta File",
    );
    bind_file_chooser(
        &output_browse_btn,
        &output_entry,
        window,
        ChooserMode::Folder,
        "Select Output Directory",
    );
    attach_input_drop(&input_entry);
    attach_output_drop(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_notebook_for_run = input_notebook.clone();
    let input_entry_for_run = input_entry.clone();
    let input_textview_for_run = input_textview.clone();
    let window_size_entry_for_run = window_size_entry.clone();
    let overlap_entry_for_run = window_overlap_entry.clone();
    let output_entry_for_run = output_entry.clone();
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    run_button.connect_clicked(move |_| {
        let mut input_path: Option<String> = None;
        let mut input_text = String::new();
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
            input_text = read_text(&input_textview_for_run);
            if input_text.trim().is_empty() {
                append_log(&log_for_run, "Error: Paste Input is empty.");
                return;
            }
        }

        let raw_window = window_size_entry_for_run.text().trim().to_string();
        let raw_overlap = overlap_entry_for_run.text().trim().to_string();
        let window_value = match parse_python_int(&raw_window)
            .filter(bigint_is_positive)
        {
            Some(value) => value,
            None => {
                append_log(
                    &log_for_run,
                    &format!(
                        "Error: Window Size must be a positive integer, got {}.",
                        python_repr(&raw_window)
                    ),
                );
                return;
            }
        };
        let overlap_value = match parse_python_int(&raw_overlap)
            .filter(|value| !bigint_is_negative(value))
        {
            Some(value) => value,
            None => {
                append_log(
                    &log_for_run,
                    &format!(
                        "Error: Window Overlap must be a non-negative integer, got {}.",
                        python_repr(&raw_overlap)
                    ),
                );
                return;
            }
        };
        if overlap_value >= window_value {
            append_log(
                &log_for_run,
                "Error: Window Overlap must be smaller than Window Size.",
            );
            return;
        }

        let output_raw = output_entry_for_run.text().trim().to_string();
        let mut prefix = String::new();
        if !output_raw.is_empty() {
            if Path::new(&output_raw).is_dir() {
                prefix = directory_prefix(input_path.as_deref(), &output_raw);
                output_entry_for_run.set_text(&prefix);
            } else {
                prefix = output_raw;
            }
            let absolute = python_abspath(Path::new(&prefix));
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

        let source_label = input_path.as_deref().unwrap_or("Paste Input");
        let destination = if prefix.is_empty() {
            " (Result only)".to_string()
        } else {
            format!(" -> prefix {prefix}")
        };
        append_log(
            &log_for_run,
            &format!(
                "[WindowStat] Starting: {source_label} | window={window_value}, overlap={overlap_value}{destination}"
            ),
        );

        let input_for_worker = input_path.map(PathBuf::from);
        let prefix_for_worker = prefix.clone();
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        state.run(
            move || {
                window_stat_records_exact(
                    input_for_worker.as_deref(),
                    &input_text,
                    window_value,
                    overlap_value,
                    if prefix_for_worker.is_empty() {
                        None
                    } else {
                        Some(prefix_for_worker.as_str())
                    },
                )
            },
            move |outcome| match outcome {
                Ok(outcome) => {
                    append_log(&log_for_done, &outcome.summary);
                    set_result(&result_for_done, &outcome.result);
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[WindowStat] Error: {error}"));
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

fn attach_output_drop(entry: &gtk::Entry) {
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

fn bind_file_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    mode: ChooserMode,
    title: &'static str,
) {
    let mode = match mode {
        ChooserMode::OpenFile => super::file_chooser::ChooserMode::Open,
        ChooserMode::Folder => super::file_chooser::ChooserMode::Folder,
    };
    super::file_chooser::bind_entry_chooser(button, entry, window, mode, title);
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-window-stat-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn formatted_windows(
        sequence: &str,
        window_size: usize,
        overlap: usize,
    ) -> Vec<(usize, usize, String, String, String)> {
        WindowStatsIter::new(sequence, window_size, overlap)
            .unwrap()
            .map(|stat| {
                (
                    stat.start,
                    stat.end,
                    format!("{:.4}", stat.gc_ratio),
                    format!("{:.4}", stat.gc_skew),
                    format!("{:.4}", stat.n_ratio),
                )
            })
            .collect()
    }

    #[test]
    fn window_stats_match_python() {
        let cases: Vec<(&str, usize, usize, Vec<(usize, usize, &str, &str, &str)>)> = vec![
            (
                "ACGTNACGTN",
                5,
                2,
                vec![
                    (0, 5, "0.5000", "0.0000", "0.2000"),
                    (3, 8, "0.5000", "0.0000", "0.2000"),
                    (6, 10, "0.6667", "0.0000", "0.2500"),
                ],
            ),
            (
                "GATTACAN",
                4,
                1,
                vec![
                    (0, 4, "0.2500", "1.0000", "0.0000"),
                    (3, 7, "0.2500", "-1.0000", "0.0000"),
                    (6, 8, "0.0000", "0.0000", "0.5000"),
                ],
            ),
            ("ACG", 5, 2, vec![(0, 3, "0.6667", "0.0000", "0.0000")]),
            ("", 5, 2, Vec::new()),
            ("ACGU", 5, 2, vec![(0, 4, "0.6667", "0.0000", "0.0000")]),
            ("NNNNN", 5, 0, vec![(0, 5, "0.0000", "0.0000", "1.0000")]),
            (
                "ACGTACGTAC",
                4,
                0,
                vec![
                    (0, 4, "0.5000", "0.0000", "0.0000"),
                    (4, 8, "0.5000", "0.0000", "0.0000"),
                    (8, 10, "0.5000", "-1.0000", "0.0000"),
                ],
            ),
            ("acgtn", 5, 0, vec![(0, 5, "0.5000", "0.0000", "0.2000")]),
        ];
        for (sequence, window, overlap, expected) in cases {
            let actual = formatted_windows(sequence, window, overlap);
            let expected: Vec<(usize, usize, String, String, String)> = expected
                .into_iter()
                .map(|(start, end, gc, skew, n)| {
                    (start, end, gc.to_string(), skew.to_string(), n.to_string())
                })
                .collect();
            assert_eq!(actual, expected, "{sequence:?}, {window}, {overlap}");
        }
        assert_eq!(
            WindowStatsIter::new("ACGT", 0, 0).err().unwrap(),
            "window_size must be positive"
        );
        assert_eq!(
            WindowStatsIter::new("ACGT", 4, 4).err().unwrap(),
            "overlap must be >= 0 and smaller than window_size"
        );
    }

    #[test]
    fn window_stat_outputs_and_logs_match_python() {
        let root = temp_path("run");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("input.fa");
        std::fs::write(&input, ">Seq1 desc\nACGTNACGTN\n>Seq2\nACG\n>Seq3\n\n").unwrap();
        let prefix = root.join("input.Window.Stat");
        let prefix_text = prefix.to_string_lossy().into_owned();
        let expected_ratio =
            "Seq1\t0\t5\t0.5000\nSeq1\t3\t8\t0.5000\nSeq1\t6\t10\t0.6667\nSeq2\t0\t3\t0.6667\n";
        let expected_skew =
            "Seq1\t0\t5\t0.0000\nSeq1\t3\t8\t0.0000\nSeq1\t6\t10\t0.0000\nSeq2\t0\t3\t0.0000\n";
        let expected_n =
            "Seq1\t0\t5\t0.2000\nSeq1\t3\t8\t0.2000\nSeq1\t6\t10\t0.2500\nSeq2\t0\t3\t0.0000\n";
        let expected_result = "# Window size: 5, overlap: 2, step: 3; coordinates are 0-based and end-exclusive\n#SeqID\tStart\tEnd\tGCratio\tGCskew\tNratio\nSeq1\t0\t5\t0.5000\t0.0000\t0.2000\nSeq1\t3\t8\t0.5000\t0.0000\t0.2000\nSeq1\t6\t10\t0.6667\t0.0000\t0.2500\nSeq2\t0\t3\t0.6667\t0.0000\t0.0000\n";
        let outcome = window_stat_records(Some(&input), "", 5, 2, Some(&prefix_text)).unwrap();
        assert_eq!(outcome.result, expected_result);
        assert_eq!(
            std::fs::read_to_string(format!("{prefix_text}.GCratio")).unwrap(),
            expected_ratio
        );
        assert_eq!(
            std::fs::read_to_string(format!("{prefix_text}.GCskew")).unwrap(),
            expected_skew
        );
        assert_eq!(
            std::fs::read_to_string(format!("{prefix_text}.Nratio")).unwrap(),
            expected_n
        );
        assert_eq!(
            outcome.summary,
            format!(
                "[WindowStat] Finished: 4 window(s) from 3 sequence(s).\n[WindowStat] Output files:\n  {prefix_text}.GCratio\n  {prefix_text}.GCskew\n  {prefix_text}.Nratio"
            )
        );

        let result_only = window_stat_records(Some(&input), "", 5, 2, None).unwrap();
        assert_eq!(result_only.result, expected_result);
        assert_eq!(
            result_only.summary,
            "[WindowStat] Finished: 4 window(s) from 3 sequence(s)."
        );

        let pasted = window_stat_records(None, ">P\nACGTN\n", 5, 2, None).unwrap();
        assert_eq!(
            pasted.result,
            "# Window size: 5, overlap: 2, step: 3; coordinates are 0-based and end-exclusive\n#SeqID\tStart\tEnd\tGCratio\tGCskew\tNratio\nP\t0\t5\t0.5000\t0.0000\t0.2000\n"
        );
        assert_eq!(
            pasted.summary,
            "[WindowStat] Finished: 1 window(s) from 1 sequence(s)."
        );

        let empty = root.join("empty.fa");
        std::fs::write(&empty, "").unwrap();
        assert_eq!(
            window_stat_records(Some(&empty), "", 5, 2, None).unwrap_err(),
            "No FASTA records found in input."
        );
        let empty_sequence = root.join("empty-sequence.fa");
        std::fs::write(&empty_sequence, ">E\n\n").unwrap();
        assert_eq!(
            window_stat_records(Some(&empty_sequence), "", 5, 2, None).unwrap_err(),
            "No windows could be computed (empty sequence(s))."
        );

        let same_path = root.join("same.GCratio");
        std::fs::write(&same_path, ">S\nACGTN\n").unwrap();
        let same_prefix = root.join("same").to_string_lossy().into_owned();
        window_stat_records(Some(&same_path), "", 5, 0, Some(&same_prefix)).unwrap();
        assert_eq!(
            std::fs::read_to_string(&same_path).unwrap(),
            "S\t0\t5\t0.5000\n"
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn window_stat_preview_truncation_matches_python() {
        let root = temp_path("preview");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("big.fa");
        std::fs::write(&input, format!(">S\n{}\n", "A".repeat(60_000))).unwrap();
        let outcome = window_stat_records(Some(&input), "", 1, 0, None).unwrap();
        assert_eq!(
            outcome.result.chars().count(),
            DISPLAY_LIMIT + TRUNCATION_NOTE.chars().count()
        );
        assert!(outcome.result.ends_with(TRUNCATION_NOTE));
        assert!(
            outcome
                .summary
                .starts_with("[WindowStat] Finished: 60000 window(s) from 1 sequence(s).")
        );
        assert!(
            outcome
                .summary
                .contains("[WindowStat] Warning: Result truncated at 1,000,000 characters.")
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn window_stat_helpers_match_python() {
        assert_eq!(parse_python_int("10000").unwrap().to_string(), "10000");
        assert_eq!(parse_python_int("1_000").unwrap().to_string(), "1000");
        assert_eq!(parse_python_int("-1").unwrap().to_string(), "-1");
        assert_eq!(parse_python_int("x"), None);
        let root = temp_path("directory");
        std::fs::create_dir_all(&root).unwrap();
        let directory = root.to_string_lossy();
        assert_eq!(
            directory_prefix(Some("/tmp/in/sample.fa"), &directory),
            root.join("sample.Window.Stat").to_string_lossy()
        );
        assert_eq!(
            directory_prefix(None, &directory),
            root.join("pasted_sequence.Window.Stat").to_string_lossy()
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn arbitrarily_large_window_and_overlap_are_reported_exactly() {
        let window = parse_python_int("340282366920938463463374607431768211456").unwrap();
        let overlap = parse_python_int("170141183460469231731687303715884105728").unwrap();
        let outcome =
            window_stat_records_exact(None, ">S\nACGTN\n", window, overlap, None).unwrap();
        assert!(outcome.result.starts_with(
            "# Window size: 340282366920938463463374607431768211456, overlap: 170141183460469231731687303715884105728, step: 170141183460469231731687303715884105728;"
        ));
        assert!(outcome.result.contains("S\t0\t5\t"));
    }
}
