use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use gtk::glib;
use gtk::{gio, prelude::*};

use super::RunState;
use super::fasta_id_utils::{format_fasta_record, read_fasta_file};
use super::orf_utils::{clean_sequence, translate_sequence};

const PREFIX: &str = "[TranslateCDS]";
const DISPLAY_LIMIT: usize = 1_000_000;

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct TranslateCdsOutcome {
    pub(crate) result_text: String,
    pub(crate) message: String,
    pub(crate) sequence_count: usize,
    pub(crate) partial_sequences: usize,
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

pub(crate) fn run_translate_cds(
    input_path: &Path,
    output_path: Option<&Path>,
) -> Result<TranslateCdsOutcome, String> {
    let mut out_handle = match output_path {
        Some(path) => Some(BufWriter::new(File::create(path).map_err(|error| {
            format!("Could not create output file {}: {error}", path.display())
        })?)),
        None => None,
    };
    let records = read_fasta_file(input_path)?;
    let mut parts = Vec::new();
    let mut shown = 0usize;
    let mut truncated = false;
    let mut seq_count = 0usize;
    let mut partial_sequences = 0usize;
    for (header, raw_sequence) in records {
        seq_count += 1;
        let sequence = clean_sequence(&raw_sequence);
        if sequence.chars().count() % 3 != 0 {
            partial_sequences += 1;
        }
        let protein = translate_sequence(&sequence);
        let header = if header.is_empty() { "Query" } else { &header };
        let text = format_fasta_record(header, &protein);
        if let Some(writer) = out_handle.as_mut() {
            writer
                .write_all(text.as_bytes())
                .map_err(|error| format!("Could not write output file: {error}"))?;
        }
        append_preview(&mut parts, &mut shown, &text, &mut truncated);
    }
    if seq_count == 0 {
        return Err("No FASTA records found in input.".to_string());
    }
    if let Some(writer) = out_handle.as_mut() {
        writer
            .flush()
            .map_err(|error| format!("Could not flush output file: {error}"))?;
    }
    let mut result_text = parts.concat();
    if truncated {
        result_text.push_str(
            "\n# ... Result truncated at 1,000,000 characters. Set an Output File to save the full result. ...\n",
        );
    }
    let mut message = format!("{PREFIX} Finished: {seq_count} sequence(s) translated.");
    if partial_sequences > 0 {
        message.push_str(&format!(
            "\n{PREFIX} Warning: {partial_sequences} sequence(s) had extra bases after the last complete codon; those bases were ignored."
        ));
    }
    if let Some(path) = output_path {
        message.push_str(&format!("\n{PREFIX} Output written to: {}", path.display()));
    }
    Ok(TranslateCdsOutcome {
        result_text,
        message,
        sequence_count: seq_count,
        partial_sequences,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Batch Translate CDS to Protein page is missing widget #{name}"))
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
        "Select Input CDS Fasta File",
    );
    bind_file_chooser(
        &output_browse_button,
        &output_entry,
        window,
        true,
        "Save Protein Fasta File",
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
                "{}_protein.fasta",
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
            if real_path(&output) == real_path(Path::new(&input_path)) {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Error: Output file must not overwrite the input file."),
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
                "{PREFIX} Starting: {input_path}{}",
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
            move || run_translate_cds(Path::new(&input_for_worker), output.as_deref()),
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
                "cds_protein.fasta".to_string()
            } else {
                format!(
                    "{}_protein.fasta",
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
            "gntools-rs-translate-cds-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        std::fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn translates_and_warns_about_partial_codons() {
        let work = temp_dir("run");
        let input = work.join("cds.fa");
        std::fs::write(
            &input,
            ">cds1 description\nATGGCCTAA\n>cds2\nATGGCCA\n>cds3\nATGGCC\n",
        )
        .unwrap();
        let output = work.join("protein.fa");
        let outcome = run_translate_cds(&input, Some(&output)).unwrap();
        assert_eq!(outcome.sequence_count, 3);
        assert_eq!(outcome.partial_sequences, 1);
        let expected = ">cds1 description\nMA*\n>cds2\nMA\n>cds3\nMA\n";
        assert_eq!(std::fs::read_to_string(&output).unwrap(), expected);
        assert_eq!(outcome.result_text, expected);
        assert_eq!(
            outcome.message,
            format!(
                "[TranslateCDS] Finished: 3 sequence(s) translated.\n[TranslateCDS] Warning: 1 sequence(s) had extra bases after the last complete codon; those bases were ignored.\n[TranslateCDS] Output written to: {}",
                output.display()
            )
        );
        let _ = std::fs::remove_dir_all(work);
    }

    #[test]
    fn raw_sequence_uses_query_header() {
        let work = temp_dir("query");
        let input = work.join("raw.fa");
        std::fs::write(&input, "ATGGCCTAA\n").unwrap();
        let outcome = run_translate_cds(&input, None).unwrap();
        assert_eq!(outcome.sequence_count, 1);
        assert_eq!(outcome.result_text, ">Query\nMA*\n");
        let _ = std::fs::remove_dir_all(work);
    }
}
