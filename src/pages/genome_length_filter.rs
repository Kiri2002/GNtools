use std::collections::HashSet;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::chromosome_common::read_text;
use super::fasta_id_utils::format_fasta_record;
use super::python_stem::python_dirname;
use super::table_cast::py_splitlines;

const PREFIX: &str = "[LengthFilter]";

#[derive(Debug, Clone)]
pub(crate) struct GenomeLengthFilterStats {
    pub(crate) out_path: String,
    pub(crate) gxf_path: String,
    pub(crate) kept: usize,
    pub(crate) total: usize,
}

struct FastaRecord {
    header: String,
    sequence: String,
}

fn identifier(header: &str) -> String {
    header
        .split_whitespace()
        .next()
        .unwrap_or(header)
        .to_string()
}

fn read_fasta(path: &str, text: &str) -> Result<Vec<FastaRecord>, String> {
    let raw = if !path.is_empty() {
        if !Path::new(path).is_file() {
            return Err(format!("FASTA file not found: {path}"));
        }
        let bytes = fs::read(path).map_err(|error| error.to_string())?;
        String::from_utf8_lossy(&bytes).into_owned()
    } else {
        let mut raw = text.to_string();
        if !raw.is_empty() && !raw.trim_start().starts_with('>') {
            raw.insert_str(0, ">TBtoolsInSeq\n");
        }
        raw
    };

    let mut records = Vec::new();
    let mut header: Option<String> = None;
    let mut parts = String::new();
    for line in py_splitlines(&raw) {
        if let Some(rest) = line.strip_prefix('>') {
            if let Some(current) = header.take() {
                records.push(FastaRecord {
                    header: current,
                    sequence: std::mem::take(&mut parts),
                });
            }
            header = Some(rest.to_string());
        } else if header.is_some() {
            parts.push_str(line.trim());
        }
    }
    if let Some(current) = header {
        records.push(FastaRecord {
            header: current,
            sequence: parts,
        });
    }
    if records.is_empty() {
        return Err("No FASTA records were found.".to_string());
    }
    Ok(records)
}

fn sequence_lengths_with_log(
    path: &str,
    text: &str,
    log: &mut dyn FnMut(&str),
) -> Result<Vec<(String, usize)>, String> {
    let records = read_fasta(path, text)?;
    let mut lengths: Vec<(String, usize)> = records
        .iter()
        .map(|record| (identifier(&record.header), record.sequence.chars().count()))
        .collect();
    lengths.sort_by(|left, right| right.1.cmp(&left.1).then_with(|| left.0.cmp(&right.0)));
    log(&format!("{PREFIX} {} sequence(s)", lengths.len()));
    Ok(lengths)
}

fn append_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut value = path.as_os_str().to_os_string();
    value.push(suffix);
    PathBuf::from(value)
}

fn resolve_output(input: &str, value: &str) -> PathBuf {
    let value = value.trim();
    if value.is_empty() || Path::new(value).is_dir() {
        let directory = if !value.is_empty() {
            value.to_string()
        } else if !input.is_empty() {
            python_dirname(input)
        } else {
            String::new()
        };
        let directory = if directory.is_empty() {
            ".".to_string()
        } else {
            directory
        };
        Path::new(&directory).join("LengthFiltered.fasta")
    } else {
        PathBuf::from(value)
    }
}

pub(crate) fn sequence_lengths(
    path: &str,
    text: &str,
    log: &mut dyn FnMut(&str),
) -> Result<Vec<(String, usize)>, String> {
    sequence_lengths_with_log(path, text, log)
}

pub(crate) fn genome_length_filter(
    path: &str,
    output: &Path,
    min_length: i64,
    text: &str,
    gxf_path: &str,
    log: &mut dyn FnMut(&str),
) -> Result<GenomeLengthFilterStats, String> {
    let records = read_fasta(path, text)?;
    let retained: Vec<&FastaRecord> = records
        .iter()
        .filter(|record| record.sequence.chars().count() as i64 >= min_length)
        .collect();

    let mut written = String::new();
    for record in &retained {
        written.push_str(&format_fasta_record(
            &identifier(&record.header),
            &record.sequence,
        ));
    }
    fs::write(output, written).map_err(|error| error.to_string())?;

    let kept_ids: HashSet<String> = retained
        .iter()
        .map(|record| identifier(&record.header))
        .collect();
    let mut gxf_output = String::new();
    if !gxf_path.is_empty() {
        if !Path::new(gxf_path).is_file() {
            return Err(format!("GXF file not found: {gxf_path}"));
        }
        let filtered_path = append_suffix(output, ".gxf");
        let content = read_text(Path::new(gxf_path))?;
        let mut filtered = String::new();
        for line in content.split_inclusive('\n') {
            let chromosome = line.splitn(2, '\t').next().unwrap_or("").trim();
            if kept_ids.contains(chromosome) {
                filtered.push_str(line);
                if !line.ends_with('\n') {
                    filtered.push('\n');
                }
            }
        }
        fs::write(&filtered_path, filtered).map_err(|error| error.to_string())?;
        gxf_output = filtered_path.display().to_string();
    }

    log(&format!(
        "{PREFIX} Kept {} of {} sequence(s) >= {min_length} bp",
        retained.len(),
        records.len()
    ));
    log(&format!("{PREFIX} Wrote {}", output.display()));
    if !gxf_output.is_empty() {
        log(&format!("{PREFIX} Wrote {gxf_output}"));
    }
    Ok(GenomeLengthFilterStats {
        out_path: output.display().to_string(),
        gxf_path: gxf_output,
        kept: retained.len(),
        total: records.len(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Genome Length Filter page is missing widget #{name}"))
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

fn text_content(view: &gtk::TextView) -> String {
    let buffer = view.buffer();
    buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string()
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let input_textview = widget::<gtk::TextView>(builder, "input_textview")?;
    let lengths_button = widget::<gtk::Button>(builder, "lengths_button")?;
    let min_spin = widget::<gtk::SpinButton>(builder, "min_spin")?;
    let gxf_entry = widget::<gtk::Entry>(builder, "gxf_entry")?;
    let gxf_btn = widget::<gtk::Button>(builder, "gxf_btn")?;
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
        "Select Genome FASTA",
    );
    super::file_chooser::bind_entry_chooser(
        &gxf_btn,
        &gxf_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Optional GXF",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Filtered FASTA",
    );
    for entry in [&input_entry, &gxf_entry, &output_entry] {
        bind_drop_target(entry);
    }

    {
        let input_entry = input_entry.clone();
        let input_textview = input_textview.clone();
        let log_textview = log_textview.clone();
        let result_textview = result_textview.clone();
        lengths_button.connect_clicked(move |_| {
            let path = input_entry.text().trim().to_string();
            if !path.is_empty() && !Path::new(&path).is_file() {
                append_log(&log_textview, &format!("{PREFIX} Error: FASTA not found."));
                return;
            }
            let text = if path.is_empty() {
                text_content(&input_textview)
            } else {
                String::new()
            };
            let mut emit = |message: &str| append_log(&log_textview, message);
            match sequence_lengths(&path, &text, &mut emit) {
                Ok(lengths) => {
                    let preview = lengths
                        .iter()
                        .map(|(name, length)| format!("{name}\t{length}"))
                        .collect::<Vec<_>>()
                        .join("\n");
                    let preview: String = preview.chars().take(200_000).collect();
                    set_result(
                        &result_textview,
                        &format!(
                            "# Genome Length Filter\nSequences: {}\n\n{preview}",
                            lengths.len()
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_textview, &format!("{PREFIX} Error: {error}"));
                }
            }
        });
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let path = input_entry.text().trim().to_string();
        if !path.is_empty() && !Path::new(&path).is_file() {
            append_log(&log_textview, &format!("{PREFIX} Error: FASTA not found."));
            return;
        }
        let gxf = gxf_entry.text().trim().to_string();
        if !gxf.is_empty() && !Path::new(&gxf).is_file() {
            append_log(&log_textview, &format!("{PREFIX} Error: GXF not found."));
            return;
        }
        let output = resolve_output(&path, &output_entry.text());
        let min_length = min_spin.value() as i64;
        let text = if path.is_empty() {
            text_content(&input_textview)
        } else {
            String::new()
        };
        append_log(&log_textview, &format!("{PREFIX} Filtering ..."));
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                genome_length_filter(&path, &output, min_length, &text, &gxf, &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<GenomeLengthFilterStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let mut result = format!(
                        "# Genome Length Filter\nSequences kept: {} / {}\nOutput: {}\n",
                        stats.kept, stats.total, stats.out_path
                    );
                    if !stats.gxf_path.is_empty() {
                        result.push_str(&format!("GXF: {}\n", stats.gxf_path));
                    }
                    set_result(&result_view, &result);
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Genome Length Filter\n\nError:\n{error}\n"),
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
            "gntools-rs-genome-length-filter-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn reads_pasted_fasta_and_reports_sorted_lengths() {
        let mut logs = Vec::new();
        let lengths = sequence_lengths(
            "",
            ">seqB description\nAAAA\n>seqA\nTTTTTT\n",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(
            lengths,
            vec![("seqA".to_string(), 6), ("seqB".to_string(), 4)]
        );
        assert_eq!(logs, vec!["[LengthFilter] 2 sequence(s)"]);

        logs.clear();
        let lengths = sequence_lengths("", "ACGT\nTT\n", &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(lengths, vec![("TBtoolsInSeq".to_string(), 6)]);
        assert_eq!(logs, vec!["[LengthFilter] 1 sequence(s)"]);

        let missing = temp_dir("missing").join("missing.fa");
        let error = sequence_lengths(missing.to_str().unwrap(), "", &mut |_| {}).unwrap_err();
        assert_eq!(
            error,
            format!("FASTA file not found: {}", missing.display())
        );

        let source = temp_dir("empty").join("empty.fa");
        fs::write(&source, " \n\n").unwrap();
        let error = sequence_lengths(source.to_str().unwrap(), "", &mut |_| {}).unwrap_err();
        assert_eq!(error, "No FASTA records were found.");
    }

    #[test]
    fn filters_fasta_and_writes_optional_gxf_only_with_input() {
        let work = temp_dir("filter");
        let gxf = work.join("annotation.gff");
        fs::write(
            &gxf,
            "seqA\t1\t2\tgene\nseqB\t3\t4\tgene\nseqC\t5\t6\tgene\n",
        )
        .unwrap();
        let output = work.join("kept.fasta");
        let mut logs = Vec::new();
        let stats = genome_length_filter(
            "",
            &output,
            5,
            ">seqA\nAAAAAA\n>seqB description\nAAAA\n>seqC\nTTTTTTT\n",
            gxf.to_str().unwrap(),
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.kept, 2);
        assert_eq!(stats.total, 3);
        assert_eq!(stats.out_path, output.display().to_string());
        assert_eq!(stats.gxf_path, format!("{}.gxf", output.display()));
        assert_eq!(
            fs::read_to_string(&output).unwrap(),
            ">seqA\nAAAAAA\n>seqC\nTTTTTTT\n"
        );
        assert_eq!(
            fs::read_to_string(format!("{}.gxf", output.display())).unwrap(),
            "seqA\t1\t2\tgene\nseqC\t5\t6\tgene\n"
        );
        assert_eq!(
            logs,
            vec![
                "[LengthFilter] Kept 2 of 3 sequence(s) >= 5 bp".to_string(),
                format!("[LengthFilter] Wrote {}", output.display()),
                format!("[LengthFilter] Wrote {}.gxf", output.display()),
            ]
        );

        let plain_output = work.join("plain.fasta");
        logs.clear();
        let stats = genome_length_filter(
            "",
            &plain_output,
            5,
            ">seqA\nAAAAAA\n>seqB\nAAAA\n",
            "",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.kept, 1);
        assert_eq!(stats.gxf_path, "");
        assert!(!Path::new(&format!("{}.gxf", plain_output.display())).exists());
        assert_eq!(
            logs,
            vec![
                "[LengthFilter] Kept 1 of 2 sequence(s) >= 5 bp".to_string(),
                format!("[LengthFilter] Wrote {}", plain_output.display()),
            ]
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn validates_gxf_and_resolves_default_output_names() {
        let work = temp_dir("outputs");
        let gxf_missing = work.join("missing.gff");
        let output = work.join("filtered.fasta");
        let error = genome_length_filter(
            "",
            &output,
            1,
            ">seq\nACGT\n",
            gxf_missing.to_str().unwrap(),
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(
            error,
            format!("GXF file not found: {}", gxf_missing.display())
        );

        assert_eq!(
            resolve_output("", ""),
            PathBuf::from("./LengthFiltered.fasta")
        );
        assert_eq!(
            resolve_output("/data/genome.fa", ""),
            PathBuf::from("/data/LengthFiltered.fasta")
        );
        assert_eq!(
            resolve_output("/data/genome.fa", "custom.fa"),
            PathBuf::from("custom.fa")
        );
        let directory = work.join("out");
        fs::create_dir_all(&directory).unwrap();
        assert_eq!(
            resolve_output("", directory.to_str().unwrap()),
            directory.join("LengthFiltered.fasta")
        );
        let _ = fs::remove_dir_all(work);
    }
}
