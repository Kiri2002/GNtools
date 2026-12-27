use std::ffi::OsString;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use gtk::glib;
use gtk::{gio, prelude::*};

use super::RunState;
use super::fasta_id_utils::{format_fasta_record, read_fasta_file, split_header};
use super::orf_utils::{clean_sequence, find_orfs};

const PREFIX: &str = "[ORFBatch]";
const MIN_ORF_AA: usize = 33;
const DISPLAY_LIMIT: usize = 1_000_000;

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct OrfBatchOutcome {
    pub(crate) result_text: String,
    pub(crate) message: String,
    pub(crate) sequence_count: usize,
    pub(crate) predicted: usize,
    pub(crate) no_orf: usize,
}

fn append_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut value: OsString = path.as_os_str().to_os_string();
    value.push(suffix);
    PathBuf::from(value)
}

fn append_preview(parts: &mut Vec<String>, shown: &mut usize, text: &str, truncated: &mut bool) {
    if *shown >= DISPLAY_LIMIT {
        *truncated = true;
        return;
    }
    let remaining = DISPLAY_LIMIT - *shown;
    let total = text.chars().count();
    if total <= remaining {
        parts.push(text.to_string());
        *shown += total;
    } else {
        let take: String = text.chars().take(remaining).collect();
        *shown += take.chars().count();
        parts.push(take);
        *truncated = true;
    }
}

pub(crate) fn run_batch_orf(
    input_path: &Path,
    output_path: Option<&Path>,
) -> Result<OrfBatchOutcome, String> {
    let records = read_fasta_file(input_path)?;
    let pep_path = output_path.map(|path| append_suffix(path, ".Pep.fa"));
    let noorf_path = output_path.map(|path| append_suffix(path, ".NoORF"));
    let mut cds_handle = match output_path {
        Some(path) => Some(BufWriter::new(File::create(path).map_err(|error| {
            format!("Could not create output file {}: {error}", path.display())
        })?)),
        None => None,
    };
    let mut pep_handle = match pep_path.as_deref() {
        Some(path) => Some(BufWriter::new(File::create(path).map_err(|error| {
            format!("Could not create output file {}: {error}", path.display())
        })?)),
        None => None,
    };
    let mut noorf_handle = match noorf_path.as_deref() {
        Some(path) => Some(BufWriter::new(File::create(path).map_err(|error| {
            format!("Could not create output file {}: {error}", path.display())
        })?)),
        None => None,
    };

    let mut cds_parts = Vec::new();
    let mut pep_parts = Vec::new();
    let mut noorf_parts = Vec::new();
    let mut cds_shown = 0usize;
    let mut pep_shown = 0usize;
    let mut noorf_shown = 0usize;
    let mut truncated = false;
    let mut predicted = 0usize;
    let mut no_orf = 0usize;
    let mut seq_count = 0usize;

    for (header, raw_sequence) in &records {
        seq_count += 1;
        let seq_id = split_header(header).0;
        let sequence = clean_sequence(raw_sequence);
        let orfs = find_orfs(&sequence, true, true, MIN_ORF_AA, true);
        if orfs.is_empty() {
            no_orf += 1;
            let line = format!("{seq_id}\n");
            if let Some(writer) = noorf_handle.as_mut() {
                writer
                    .write_all(line.as_bytes())
                    .map_err(|error| format!("Could not write output file: {error}"))?;
            }
            append_preview(&mut noorf_parts, &mut noorf_shown, &line, &mut truncated);
            continue;
        }

        let mut best = &orfs[0];
        for orf in &orfs[1..] {
            if orf.length > best.length {
                best = orf;
            }
        }
        predicted += 1;
        let cds_text = format_fasta_record(&format!("{seq_id} predicted ORF"), &best.nt);
        let pep_text = format_fasta_record(&format!("{seq_id} predicted ORF protein"), &best.pep);
        if let Some(writer) = cds_handle.as_mut() {
            writer
                .write_all(cds_text.as_bytes())
                .map_err(|error| format!("Could not write output file: {error}"))?;
        }
        if let Some(writer) = pep_handle.as_mut() {
            writer
                .write_all(pep_text.as_bytes())
                .map_err(|error| format!("Could not write output file: {error}"))?;
        }
        append_preview(&mut cds_parts, &mut cds_shown, &cds_text, &mut truncated);
        append_preview(&mut pep_parts, &mut pep_shown, &pep_text, &mut truncated);
    }

    if seq_count == 0 {
        return Err("No FASTA records found in input.".to_string());
    }
    if let Some(writer) = cds_handle.as_mut() {
        writer
            .flush()
            .map_err(|error| format!("Could not flush output file: {error}"))?;
    }
    if let Some(writer) = pep_handle.as_mut() {
        writer
            .flush()
            .map_err(|error| format!("Could not flush output file: {error}"))?;
    }
    if let Some(writer) = noorf_handle.as_mut() {
        writer
            .flush()
            .map_err(|error| format!("Could not flush output file: {error}"))?;
    }

    let mut result_text = format!("# CDS ({predicted} record(s))\n{}", cds_parts.concat());
    result_text.push_str(&format!(
        "\n# Protein ({predicted} record(s))\n{}",
        pep_parts.concat()
    ));
    result_text.push_str(&format!(
        "\n# NoORF IDs ({no_orf})\n{}",
        noorf_parts.concat()
    ));
    if truncated || result_text.chars().count() > DISPLAY_LIMIT {
        result_text = result_text.chars().take(DISPLAY_LIMIT).collect::<String>();
        result_text.push_str(
            "\n# ... Result truncated at 1,000,000 characters. Set an Output File to save complete files. ...\n",
        );
    }
    let mut message = format!(
        "{PREFIX} Finished: {seq_count} sequence(s); {predicted} predicted ORF(s) and {no_orf} sequence(s) without a valid ORF. Minimum ORF length: {MIN_ORF_AA} aa."
    );
    if let Some(path) = output_path {
        message.push_str(&format!(
            "\n{PREFIX} Output files:\n  {}\n  {}\n  {}",
            path.display(),
            append_suffix(path, ".Pep.fa").display(),
            append_suffix(path, ".NoORF").display()
        ));
    }
    Ok(OrfBatchOutcome {
        result_text,
        message,
        sequence_count: seq_count,
        predicted,
        no_orf,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Complete ORF Predict (Batch Mode) page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_browse_button = widget::<gtk::Button>(builder, "input_browse_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_browse_button = widget::<gtk::Button>(builder, "output_browse_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(
        &input_browse_button,
        &input_entry,
        window,
        false,
        "Select Input Nucleotide Fasta File",
    );
    bind_file_chooser(
        &output_browse_button,
        &output_entry,
        window,
        true,
        "Save CDS Fasta File",
    );
    add_input_drop_target(&input_entry);
    add_output_drop_target(&output_entry, &input_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let input_path = input_entry.text().trim().to_string();
        if input_path.is_empty() || !Path::new(&input_path).is_file() {
            append_log(
                &log_view,
                &format!(
                    "{PREFIX} Error: Input FASTA file not found: {}",
                    if input_path.is_empty() {
                        "(not set)"
                    } else {
                        &input_path
                    }
                ),
            );
            return;
        }

        let mut output_path = output_entry.text().trim().to_string();
        if !output_path.is_empty() && Path::new(&output_path).is_dir() {
            let base = format!(
                "{}.ORF.fa",
                Path::new(&input_path)
                    .file_stem()
                    .unwrap_or_default()
                    .to_string_lossy()
            );
            output_path = Path::new(&output_path)
                .join(base)
                .to_string_lossy()
                .into_owned();
            output_entry.set_text(&output_path);
        }
        if !output_path.is_empty() {
            let output = PathBuf::from(&output_path);
            let parent = absolute_parent(&output);
            if !parent.is_dir() {
                append_log(
                    &log_view,
                    &format!(
                        "{PREFIX} Error: Output directory does not exist: {}",
                        parent.display()
                    ),
                );
                return;
            }
            let input_real = real_path(Path::new(&input_path));
            let outputs = [
                output.clone(),
                append_suffix(&output, ".Pep.fa"),
                append_suffix(&output, ".NoORF"),
            ];
            if outputs.iter().any(|path| real_path(path) == input_real) {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Error: Output files must not overwrite the input file."),
                );
                return;
            }
        }
        let output = if output_path.is_empty() {
            None
        } else {
            Some(PathBuf::from(&output_path))
        };
        append_log(
            &log_view,
            &format!(
                "{PREFIX} Starting: {input_path}, minimum ORF length={MIN_ORF_AA} aa{}",
                output
                    .as_ref()
                    .map(|path| format!(" -> {}", path.display()))
                    .unwrap_or_else(|| " (Result only)".to_string())
            ),
        );

        let input_for_worker = input_path.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run(
            move || run_batch_orf(Path::new(&input_for_worker), output.as_deref()),
            move |outcome| match outcome {
                Ok(outcome) => {
                    append_log(&log_for_done, &outcome.message);
                    set_result(&result_for_done, &outcome.result_text);
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                }
            },
        );
    });
    Ok(())
}

fn absolute_parent(path: &Path) -> PathBuf {
    let absolute = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()
            .unwrap_or_else(|_| PathBuf::from("."))
            .join(path)
    };
    absolute
        .parent()
        .map(Path::to_path_buf)
        .unwrap_or_else(|| PathBuf::from("."))
}

fn real_path(path: &Path) -> PathBuf {
    if let Ok(canonical) = std::fs::canonicalize(path) {
        return canonical;
    }
    let absolute = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()
            .unwrap_or_else(|_| PathBuf::from("."))
            .join(path)
    };
    if let Some(parent) = absolute.parent() {
        if let Ok(canonical_parent) = std::fs::canonicalize(parent) {
            if let Some(name) = absolute.file_name() {
                return canonical_parent.join(name);
            }
        }
    }
    absolute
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

fn add_input_drop_target(entry: &gtk::Entry) {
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

fn add_output_drop_target(entry: &gtk::Entry, input_entry: &gtk::Entry) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_entry = entry.clone();
    let drop_input = input_entry.clone();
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
            let input_file = drop_input.text().trim().to_string();
            let base = if input_file.is_empty() {
                "batch_orf".to_string()
            } else {
                format!(
                    "{}.ORF.fa",
                    Path::new(&input_file)
                        .file_stem()
                        .unwrap_or_default()
                        .to_string_lossy()
                )
            };
            drop_entry.set_text(&path.join(base).to_string_lossy());
        } else {
            drop_entry.set_text(&path.to_string_lossy());
        }
        true
    });
    entry.add_controller(target);
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-orf-batch-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        std::fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn writes_complete_orf_outputs_and_previews() {
        let work = temp_dir("run");
        let input = work.join("input.fa");
        let valid = format!("ATG{}TAA", "GCC".repeat(33));
        std::fs::write(
            &input,
            format!(">seq1 description\n{valid}\n>seq2\nCCCCCC\n"),
        )
        .unwrap();
        let output = work.join("out.fa");
        let outcome = run_batch_orf(&input, Some(&output)).unwrap();
        assert_eq!(outcome.sequence_count, 2);
        assert_eq!(outcome.predicted, 1);
        assert_eq!(outcome.no_orf, 1);
        let cds = std::fs::read_to_string(&output).unwrap();
        assert!(cds.starts_with(">seq1 predicted ORF\n"));
        let pep = std::fs::read_to_string(format!("{}.Pep.fa", output.display())).unwrap();
        assert!(pep.starts_with(">seq1 predicted ORF protein\n"));
        let noorf = std::fs::read_to_string(format!("{}.NoORF", output.display())).unwrap();
        assert_eq!(noorf, "seq2\n");
        assert!(
            outcome
                .result_text
                .starts_with("# CDS (1 record(s))\n>seq1 predicted ORF\n")
        );
        assert!(outcome.result_text.contains("\n# Protein (1 record(s))\n"));
        assert!(outcome.result_text.ends_with("\n# NoORF IDs (1)\nseq2\n"));
        assert!(outcome
            .message
            .contains("[ORFBatch] Finished: 2 sequence(s); 1 predicted ORF(s) and 1 sequence(s) without a valid ORF."));
        assert!(outcome.message.contains(&format!(
            "[ORFBatch] Output files:\n  {}\n  {}.Pep.fa\n  {}.NoORF",
            output.display(),
            output.display(),
            output.display()
        )));
        let _ = std::fs::remove_dir_all(work);
    }

    #[test]
    fn empty_input_is_an_error() {
        let work = temp_dir("empty");
        let input = work.join("empty.fa");
        std::fs::write(&input, "\n").unwrap();
        let output = work.join("out.fa");
        let error = run_batch_orf(&input, Some(&output)).unwrap_err();
        assert_eq!(error, "No FASTA records found in input.");
        assert!(output.is_file());
        let _ = std::fs::remove_dir_all(work);
    }
}
