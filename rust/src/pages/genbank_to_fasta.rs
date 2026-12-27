use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::fasta_id_utils::{format_fasta_record, parse_fasta_text};
use super::genbank_utils::GenBankIdTracker;
use super::table_cast::py_splitlines;

const PREFIX: &str = "[GenBankToFasta]";
const DISPLAY_LIMIT: usize = 1_000_000;

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct GenBankToFastaOutcome {
    pub(crate) result_text: String,
    pub(crate) message: String,
    pub(crate) record_count: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct GenBankRecord {
    id: String,
    description: String,
    sequence: String,
}

struct GenBankBuilder {
    id_tracker: GenBankIdTracker,
    definition_parts: Vec<String>,
    sequence: String,
}

impl GenBankBuilder {
    fn finish(self) -> GenBankRecord {
        let mut description = self.definition_parts.join(" ").trim().to_string();
        if description.ends_with('.') {
            description.pop();
        }
        GenBankRecord {
            id: self.id_tracker.finish(),
            description: description.trim().to_string(),
            sequence: self.sequence,
        }
    }
}

pub(crate) fn detect_format_from_lines<'a>(
    lines: impl IntoIterator<Item = &'a str>,
) -> Option<&'static str> {
    for line in lines {
        let text = line.trim();
        if text.is_empty() {
            continue;
        }
        if text.starts_with('>') {
            return Some("fasta");
        }
        if text.starts_with("LOCUS") {
            return Some("genbank");
        }
        return None;
    }
    None
}

pub(crate) fn detect_file_format(path: &Path) -> Option<&'static str> {
    let bytes = std::fs::read(path).ok()?;
    let text = String::from_utf8_lossy(&bytes);
    let lines = py_splitlines(&text).into_iter().take(500);
    detect_format_from_lines(lines)
}

fn detect_text_format(text: &str) -> Option<&'static str> {
    detect_format_from_lines(py_splitlines(text))
}

fn parse_genbank_records(text: &str) -> Vec<GenBankRecord> {
    let mut records = Vec::new();
    let mut current: Option<GenBankBuilder> = None;
    let mut in_definition = false;
    let mut in_origin = false;
    for line in py_splitlines(text) {
        if line.starts_with("LOCUS") {
            if let Some(builder) = current.take() {
                records.push(builder.finish());
            }
            let locus = line
                .strip_prefix("LOCUS")
                .unwrap_or("")
                .split_whitespace()
                .next();
            let mut id_tracker = GenBankIdTracker::default();
            id_tracker.set_locus(locus);
            current = Some(GenBankBuilder {
                id_tracker,
                definition_parts: Vec::new(),
                sequence: String::new(),
            });
            in_definition = false;
            in_origin = false;
            continue;
        }
        let Some(builder) = current.as_mut() else {
            continue;
        };
        if in_origin {
            let trimmed = line.trim();
            if trimmed == "//" {
                if let Some(builder) = current.take() {
                    records.push(builder.finish());
                }
                in_origin = false;
                in_definition = false;
                continue;
            }
            if line.starts_with("CONTIG") {
                if let Some(builder) = current.take() {
                    records.push(builder.finish());
                }
                in_origin = false;
                in_definition = false;
                continue;
            }
            if trimmed.is_empty() {
                continue;
            }
            let mut characters: Vec<char> = line.chars().collect();
            if characters.len() > 9 && characters[9] != ' ' {
                characters.remove(0);
            }
            let sequence_part: String = characters
                .into_iter()
                .skip(10)
                .filter(|character| *character != ' ')
                .collect();
            builder.sequence.push_str(&sequence_part.to_uppercase());
            continue;
        }
        builder.id_tracker.feed_line(&line);
        if line.trim() == "//" {
            if let Some(builder) = current.take() {
                records.push(builder.finish());
            }
            in_definition = false;
            continue;
        }
        if let Some(rest) = line.strip_prefix("DEFINITION") {
            in_definition = true;
            let text = rest.trim();
            if !text.is_empty() {
                builder.definition_parts.push(text.to_string());
            }
            continue;
        }
        if in_definition {
            if line.chars().next().is_some_and(char::is_whitespace) {
                let text = line.trim();
                if !text.is_empty() {
                    builder.definition_parts.push(text.to_string());
                }
                continue;
            }
            in_definition = false;
        }
        if line.starts_with("ORIGIN") {
            in_origin = true;
        }
    }
    if let Some(builder) = current.take() {
        records.push(builder.finish());
    }
    records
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

fn convert_records(
    records: Vec<(String, String)>,
    output_path: Option<&Path>,
) -> Result<GenBankToFastaOutcome, String> {
    let mut out_handle = match output_path {
        Some(path) => Some(BufWriter::new(File::create(path).map_err(|error| {
            format!("Could not create output file {}: {error}", path.display())
        })?)),
        None => None,
    };
    if records.is_empty() {
        return Err("No GenBank/FASTA records found in input.".to_string());
    }
    let mut parts = Vec::new();
    let mut shown = 0usize;
    let mut truncated = false;
    let mut record_count = 0usize;
    for (header, sequence) in records {
        let text = format_fasta_record(&header, &sequence);
        record_count += 1;
        if let Some(writer) = out_handle.as_mut() {
            writer
                .write_all(text.as_bytes())
                .map_err(|error| format!("Could not write output file: {error}"))?;
        }
        append_preview(&mut parts, &mut shown, &text, &mut truncated);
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
    let mut message = format!("{PREFIX} Finished: {record_count} record(s) converted.");
    if let Some(path) = output_path {
        message.push_str(&format!("\n{PREFIX} Output written to: {}", path.display()));
    }
    Ok(GenBankToFastaOutcome {
        result_text,
        message,
        record_count,
    })
}

pub(crate) fn convert_genbank_to_fasta(
    input_path: Option<&Path>,
    input_text: Option<&str>,
    seq_format: &str,
    output_path: Option<&Path>,
) -> Result<GenBankToFastaOutcome, String> {
    let text = match input_path {
        Some(path) => {
            let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
            String::from_utf8_lossy(&bytes).into_owned()
        }
        None => input_text.unwrap_or("").to_string(),
    };
    let records: Vec<(String, String)> = if seq_format == "fasta" {
        parse_fasta_text(&text)
            .into_iter()
            .map(|(header, sequence)| {
                let header = header.trim();
                let header = if header.is_empty() { "Unnamed" } else { header };
                (header.to_string(), sequence)
            })
            .collect()
    } else {
        parse_genbank_records(&text)
            .into_iter()
            .map(|record| {
                let id = if record.id.is_empty() {
                    "Unnamed".to_string()
                } else {
                    record.id
                };
                let description = record.description.trim();
                let header = if !description.is_empty() && description != id {
                    if description.starts_with(&format!("{id} ")) {
                        description.to_string()
                    } else {
                        format!("{id} {description}")
                    }
                } else {
                    id
                };
                (header, record.sequence)
            })
            .collect()
    };
    convert_records(records, output_path)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GenBank to Fasta page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_notebook = widget::<gtk::Notebook>(builder, "input_notebook")?;
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_browse_button = widget::<gtk::Button>(builder, "input_browse_btn")?;
    let input_textview = widget::<gtk::TextView>(builder, "input_textview")?;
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
        "Select Input GenBank File",
    );
    bind_file_chooser(
        &output_browse_button,
        &output_entry,
        window,
        true,
        "Save Output Fasta File",
    );
    add_input_drop_target(&input_entry);
    add_output_drop_target(&output_entry, &input_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let mut input_path: Option<String> = None;
        let mut input_text: Option<String> = None;
        if input_notebook.current_page() == Some(0) {
            let path = input_entry.text().trim().to_string();
            if path.is_empty() || !Path::new(&path).is_file() {
                append_log(
                    &log_view,
                    &format!(
                        "{PREFIX} Error: Input file not found: {}",
                        if path.is_empty() { "(not set)" } else { &path }
                    ),
                );
                return;
            }
            input_path = Some(path);
        } else {
            let text = read_text(&input_textview);
            if text.trim().is_empty() {
                append_log(&log_view, &format!("{PREFIX} Error: Paste Input is empty."));
                return;
            }
            input_text = Some(text);
        }

        let mut output_path = output_entry.text().trim().to_string();
        if !output_path.is_empty() && Path::new(&output_path).is_dir() {
            let base = match input_path.as_deref() {
                Some(input) => format!(
                    "{}_from_genbank",
                    Path::new(input)
                        .file_stem()
                        .unwrap_or_default()
                        .to_string_lossy()
                ),
                None => "genbank".to_string(),
            };
            output_path = Path::new(&output_path)
                .join(format!("{base}.fasta"))
                .to_string_lossy()
                .into_owned();
            output_entry.set_text(&output_path);
        }
        if !output_path.is_empty() {
            let output = PathBuf::from(&output_path);
            let absolute = if output.is_absolute() {
                output.clone()
            } else {
                std::env::current_dir()
                    .unwrap_or_else(|_| PathBuf::from("."))
                    .join(&output)
            };
            let parent = absolute
                .parent()
                .map(Path::to_path_buf)
                .unwrap_or_else(|| PathBuf::from("."));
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
        }

        let detected = if let Some(path) = input_path.as_deref() {
            detect_file_format(Path::new(path))
        } else {
            detect_text_format(input_text.as_deref().unwrap_or(""))
        }
        .unwrap_or("genbank");
        let output_suffix = if output_path.is_empty() {
            " (Result only)".to_string()
        } else {
            format!(" -> {output_path}")
        };
        append_log(
            &log_view,
            &format!(
                "{PREFIX} Starting: {}{}",
                input_path.as_deref().unwrap_or("Paste Input"),
                format!(" (detected {detected}){output_suffix}")
            ),
        );

        let output = if output_path.is_empty() {
            None
        } else {
            Some(PathBuf::from(&output_path))
        };
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        let detect_string = detected.to_string();
        state.run(
            move || {
                convert_genbank_to_fasta(
                    input_path.as_deref().map(Path::new),
                    input_text.as_deref(),
                    &detect_string,
                    output.as_deref(),
                )
            },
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

fn read_text(view: &gtk::TextView) -> String {
    let buffer = view.buffer();
    buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string()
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
                "genbank".to_string()
            } else {
                format!(
                    "{}_from_genbank",
                    Path::new(&input_file)
                        .file_stem()
                        .unwrap_or_default()
                        .to_string_lossy()
                )
            };
            drop_entry.set_text(&path.join(format!("{base}.fasta")).to_string_lossy());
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
            "gntools-rs-genbank-to-fasta-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        std::fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn detects_formats_like_python() {
        assert_eq!(detect_format_from_lines(["\n", "  >seq"]), Some("fasta"));
        assert_eq!(
            detect_format_from_lines(["LOCUS       X 1 bp"]),
            Some("genbank")
        );
        assert_eq!(detect_format_from_lines(["random", "LOCUS X"]), None);
        assert_eq!(detect_format_from_lines(["", "  "]), None);
    }

    #[test]
    fn parses_genbank_records_like_biopython() {
        let text = "LOCUS       NM_000240.4              1234 bp    mRNA    linear   PRI 01-JAN-2020\nDEFINITION  Homo sapiens monoamine oxidase A (MAOA), transcript variant 1,\n            mRNA.\nACCESSION   NM_000240\nORIGIN      \n        1 atggccaccg gttaaatttt ccc\n//\nLOCUS       NP_001.1                   2 aa            linear   PRI 01-JAN-2020\nDEFINITION  Test protein.\nORIGIN\n        1 ma\n//\n";
        let records = parse_genbank_records(text);
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].id, "NM_000240");
        assert_eq!(
            records[0].description,
            "Homo sapiens monoamine oxidase A (MAOA), transcript variant 1, mRNA"
        );
        assert_eq!(records[0].sequence, "ATGGCCACCGGTTAAATTTTCCC");
        assert_eq!(records[1].id, "NP_001.1");
        assert_eq!(records[1].description, "Test protein");
        assert_eq!(records[1].sequence, "MA");
    }

    #[test]
    fn uses_versioned_accession_like_biopython() {
        let text = "LOCUS       NP_000240               2 aa            linear   PRI 01-JAN-2020\nDEFINITION  Versioned protein.\nACCESSION   NP_000240\nVERSION     NP_000240.1\nORIGIN\n        1 ma\n//\nLOCUS       LOCUSONLY               2 aa            linear   PRI 01-JAN-2020\nDEFINITION  Locus fallback.\nORIGIN\n        1 ma\n//\n";
        let records = parse_genbank_records(text);
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].id, "NP_000240.1");
        assert_eq!(records[1].id, "LOCUSONLY");
    }

    #[test]
    fn converts_genbank_and_fasta_headers() {
        let genbank = "LOCUS       NM_000240.4              6 bp    mRNA    linear   PRI 01-JAN-2020\nDEFINITION  Homo sapiens test.\nORIGIN\n        1 atggcc\n//\n";
        let outcome = convert_genbank_to_fasta(None, Some(genbank), "genbank", None).unwrap();
        assert_eq!(outcome.record_count, 1);
        assert_eq!(
            outcome.result_text,
            ">NM_000240.4 Homo sapiens test\nATGGCC\n"
        );
        assert_eq!(
            outcome.message,
            "[GenBankToFasta] Finished: 1 record(s) converted."
        );

        let outcome = convert_genbank_to_fasta(
            None,
            Some(">id1 desc here\nacgtACGT\n>id2\nTT\n"),
            "fasta",
            None,
        )
        .unwrap();
        assert_eq!(outcome.result_text, ">id1 desc here\nacgtACGT\n>id2\nTT\n");
    }

    #[test]
    fn writes_output_file() {
        let work = temp_dir("write");
        let output = work.join("out.fasta");
        let text = "LOCUS       X1 6 bp DNA\nDEFINITION  X1 X.\nORIGIN\n        1 atggcc\n//\n";
        let outcome = convert_genbank_to_fasta(None, Some(text), "genbank", Some(&output)).unwrap();
        assert_eq!(std::fs::read_to_string(&output).unwrap(), ">X1 X\nATGGCC\n");
        assert!(outcome.message.contains(&format!(
            "[GenBankToFasta] Output written to: {}",
            output.display()
        )));
        let _ = std::fs::remove_dir_all(work);
    }
}
