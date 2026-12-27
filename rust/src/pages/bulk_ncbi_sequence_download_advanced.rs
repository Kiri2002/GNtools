use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::ncbi_utils::{
    CurlNcbiHttp, NcbiClient, NcbiHttp, extract_record_ids, parse_id_list, search_sequence_id,
    sequence_rettype,
};

const PREFIX: &str = "[Advanced]";
const FORMATS: [&str; 2] = ["fasta", "genbank"];
const SEQ_TYPES: [&str; 2] = ["nuccore", "protein"];
const DISPLAY_LIMIT: usize = 1_000_000;

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct AdvancedDownload {
    pub(crate) result_text: String,
    pub(crate) finished_message: String,
    pub(crate) records: usize,
    pub(crate) succeeded: usize,
    pub(crate) failed: usize,
    pub(crate) truncated: bool,
    pub(crate) output_path: Option<String>,
}

fn py_bool(value: bool) -> &'static str {
    if value { "True" } else { "False" }
}

fn append_preview(result_text: &mut String, shown: &mut usize, text: &str) -> bool {
    if *shown >= DISPLAY_LIMIT {
        return true;
    }
    let remaining = DISPLAY_LIMIT - *shown;
    let total = text.chars().count();
    if total <= remaining {
        result_text.push_str(text);
        *shown += total;
        return false;
    }
    let take: String = text.chars().take(remaining).collect();
    *shown += take.chars().count();
    result_text.push_str(&take);
    true
}

fn ids_line(ids: &[String]) -> String {
    let mut line = ids.iter().take(5).cloned().collect::<Vec<_>>().join(", ");
    if ids.len() > 5 {
        line.push_str(", ...");
    }
    line
}

pub(crate) fn run_advanced_download(
    ids: &[String],
    seqtype: &str,
    seq_format: &str,
    greedy: bool,
    output_path: Option<&Path>,
    client: &mut NcbiClient,
    http: &mut dyn NcbiHttp,
    log: &mut dyn FnMut(&str),
) -> Result<AdvancedDownload, String> {
    let mut output = match output_path {
        Some(path) => Some(BufWriter::new(File::create(path).map_err(|error| {
            format!("Could not create output file {}: {error}", path.display())
        })?)),
        None => None,
    };
    let rettype = sequence_rettype(seqtype, seq_format);
    let mut result_text = String::new();
    let mut shown = 0usize;
    let mut truncated = false;
    let mut record_count = 0usize;
    let mut success_ids = 0usize;
    let mut failed_ids = 0usize;

    for raw_id in ids {
        let search = search_sequence_id(client, http, seqtype, raw_id, greedy, 5);
        let (uids, queries) = match search {
            Ok(found) => found,
            Err(error) => {
                failed_ids += 1;
                log(&format!("{PREFIX} {raw_id}: error: {error}"));
                continue;
            }
        };
        if uids.is_empty() {
            failed_ids += 1;
            let terms = queries
                .iter()
                .map(|(_db, term)| term.as_str())
                .collect::<Vec<_>>()
                .join(", ");
            log(&format!(
                "{PREFIX} {raw_id}: no {seqtype} record found (tried {terms})."
            ));
            continue;
        }
        let text = match client.efetch(http, seqtype, &uids, &rettype) {
            Ok(text) => text,
            Err(error) => {
                failed_ids += 1;
                log(&format!("{PREFIX} {raw_id}: error: {error}"));
                continue;
            }
        };
        let record_ids = extract_record_ids(&text, seq_format);
        if text.trim().is_empty() || record_ids.is_empty() {
            failed_ids += 1;
            log(&format!("{PREFIX} {raw_id}: NCBI returned no sequence."));
            continue;
        }
        success_ids += 1;
        record_count += record_ids.len();
        if let Some(writer) = output.as_mut() {
            writer
                .write_all(text.as_bytes())
                .map_err(|error| format!("Could not write output file: {error}"))?;
            if !text.ends_with('\n') {
                writer
                    .write_all(b"\n")
                    .map_err(|error| format!("Could not write output file: {error}"))?;
            }
        }
        if append_preview(&mut result_text, &mut shown, &text) {
            truncated = true;
        }
        log(&format!(
            "{PREFIX} {raw_id}: {} record(s) fetched ({}).",
            record_ids.len(),
            ids_line(&record_ids)
        ));
    }

    if let Some(writer) = output.as_mut() {
        writer
            .flush()
            .map_err(|error| format!("Could not flush output file: {error}"))?;
    }
    if truncated {
        result_text.push_str(
            "\n# ... Result truncated at 1,000,000 characters. Set an Output File to save the full result. ...\n",
        );
    }
    let output_text = output_path.map(|path| path.to_string_lossy().into_owned());
    let mut finished_message = format!(
        "{PREFIX} Finished: {record_count} record(s) from {success_ids} ID(s); {failed_ids} ID(s) failed."
    );
    if let Some(path) = &output_text {
        finished_message.push_str(&format!("\n{PREFIX} Output written to: {path}"));
    }
    if truncated {
        finished_message.push_str(&format!(
            "\n{PREFIX} Warning: Result truncated at 1,000,000 characters."
        ));
    }
    Ok(AdvancedDownload {
        result_text,
        finished_message,
        records: record_count,
        succeeded: success_ids,
        failed: failed_ids,
        truncated,
        output_path: output_text,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder.object::<T>(name).ok_or_else(|| {
        format!("Bulk NCBI Sequence Download (Advanced) page is missing widget #{name}")
    })
}

fn selected_string(dropdown: &gtk::DropDown, choices: &[&str]) -> String {
    let selected = dropdown.selected();
    let index = if selected == gtk::INVALID_LIST_POSITION || selected as usize >= choices.len() {
        0
    } else {
        selected as usize
    };
    choices[index].to_string()
}

fn read_lossy(path: &Path) -> Result<String, String> {
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let id_textview = widget::<gtk::TextView>(builder, "id_textview")?;
    let id_load_button = widget::<gtk::Button>(builder, "id_load_btn")?;
    let seqtype_dropdown = widget::<gtk::DropDown>(builder, "seqtype_dropdown")?;
    let format_dropdown = widget::<gtk::DropDown>(builder, "seqformat_dropdown")?;
    let greedy_check = widget::<gtk::CheckButton>(builder, "greedy_check")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_browse_button = widget::<gtk::Button>(builder, "output_browse_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_id_file_chooser(&id_load_button, &id_textview, &log_view, window);
    bind_file_chooser(
        &output_browse_button,
        &output_entry,
        window,
        true,
        "Save NCBI Sequences",
    );
    add_id_drop_target(&id_textview, &log_view);
    add_output_drop_target(&output_entry, &format_dropdown);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let (ids, duplicates) = parse_id_list(&read_text(&id_textview));
        if ids.is_empty() {
            append_log(&log_view, &format!("{PREFIX} Error: The ID list is empty."));
            return;
        }
        if duplicates > 0 {
            append_log(
                &log_view,
                &format!("{PREFIX} Dropped {duplicates} duplicate ID(s)."),
            );
        }

        let seqtype = selected_string(&seqtype_dropdown, &SEQ_TYPES);
        let seq_format = selected_string(&format_dropdown, &FORMATS);
        let greedy = greedy_check.is_active();
        let output_text = output_entry.text().trim().to_string();
        let mut output_path = if output_text.is_empty() {
            None
        } else {
            Some(PathBuf::from(&output_text))
        };
        if let Some(path) = output_path.as_ref() {
            if path.is_dir() {
                let extension = if seq_format == "genbank" {
                    "gb"
                } else {
                    "fasta"
                };
                let resolved = path.join(format!("ncbi_advanced.{extension}"));
                output_entry.set_text(&resolved.to_string_lossy());
                output_path = Some(resolved);
            }
        }
        if let Some(path) = output_path.as_ref() {
            let absolute = if path.is_absolute() {
                path.clone()
            } else {
                std::env::current_dir()
                    .unwrap_or_else(|_| PathBuf::from("."))
                    .join(path)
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

        append_log(
            &log_view,
            &format!(
                "{PREFIX} Starting: {} ID(s), seqtype={seqtype}, format={seq_format}, greedy={}{}",
                ids.len(),
                py_bool(greedy),
                output_path
                    .as_ref()
                    .map(|path| format!(" -> {}", path.display()))
                    .unwrap_or_else(|| " (Result only)".to_string())
            ),
        );

        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                let mut client = NcbiClient::from_config();
                let mut http = CurlNcbiHttp;
                run_advanced_download(
                    &ids,
                    &seqtype,
                    &seq_format,
                    greedy,
                    output_path.as_deref(),
                    &mut client,
                    &mut http,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(download) => {
                    append_log(&log_for_done, &download.finished_message);
                    set_result(&result_for_done, &download.result_text);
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

fn bind_id_file_chooser(
    button: &gtk::Button,
    textview: &gtk::TextView,
    log_view: &gtk::TextView,
    window: &gtk::Window,
) {
    let textview = textview.clone();
    let log_view = log_view.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title("Select ID List File");
        dialog.set_modal(true);
        let textview = textview.clone();
        let log_view = log_view.clone();
        dialog.open(Some(&window), None::<&gio::Cancellable>, move |result| {
            let Ok(file) = result else {
                return;
            };
            let Some(path) = file.path() else {
                return;
            };
            match read_lossy(&path) {
                Ok(content) => {
                    textview.buffer().set_text(&content);
                    append_log(
                        &log_view,
                        &format!("{PREFIX} Loaded ID list from: {}", path.display()),
                    );
                }
                Err(error) => {
                    append_log(
                        &log_view,
                        &format!(
                            "{PREFIX} Error reading ID list '{}': {error}",
                            path.display()
                        ),
                    );
                }
            }
        });
    });
}

fn add_id_drop_target(textview: &gtk::TextView, log_view: &gtk::TextView) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_view = textview.clone();
    let drop_log = log_view.clone();
    target.connect_drop(move |_target, value, _x, _y| {
        let Ok(file_list) = value.get::<gtk::gdk::FileList>() else {
            return false;
        };
        let mut parts = Vec::new();
        for file in file_list.files() {
            let Some(path) = file.path() else {
                continue;
            };
            if !path.is_file() {
                continue;
            }
            match read_lossy(&path) {
                Ok(content) => parts.push(content),
                Err(error) => append_log(
                    &drop_log,
                    &format!(
                        "{PREFIX} Error reading dropped file '{}': {error}",
                        path.display()
                    ),
                ),
            }
        }
        if parts.is_empty() {
            return false;
        }
        let count = parts.len();
        drop_view.buffer().set_text(&parts.join("\n"));
        append_log(
            &drop_log,
            &format!("{PREFIX} Loaded {count} ID list file(s) by drag and drop."),
        );
        true
    });
    textview.add_controller(target);
}

fn add_output_drop_target(entry: &gtk::Entry, format_dropdown: &gtk::DropDown) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_entry = entry.clone();
    let drop_format = format_dropdown.clone();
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
            let extension = if selected_string(&drop_format, &FORMATS) == "genbank" {
                "gb"
            } else {
                "fasta"
            };
            drop_entry.set_text(
                &path
                    .join(format!("ncbi_advanced.{extension}"))
                    .to_string_lossy(),
            );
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
    use std::collections::VecDeque;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    struct ScriptedHttp {
        responses: VecDeque<Result<String, String>>,
        calls: Vec<(String, Vec<(String, String)>)>,
    }

    impl NcbiHttp for ScriptedHttp {
        fn post(&mut self, url: &str, params: &[(String, String)]) -> Result<String, String> {
            self.calls.push((url.to_string(), params.to_vec()));
            self.responses
                .pop_front()
                .unwrap_or_else(|| Err("unexpected request".to_string()))
        }

        fn sleep(&mut self, _seconds: f64) {}
    }

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-ncbi-advanced-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        std::fs::create_dir_all(&path).unwrap();
        path
    }

    fn esearch(ids: &[&str]) -> String {
        let list = ids
            .iter()
            .map(|id| format!("\"{id}\""))
            .collect::<Vec<_>>()
            .join(",");
        format!(
            "{{\"esearchresult\":{{\"idlist\":[{list}],\"count\":\"{}\"}}}}",
            ids.len()
        )
    }

    fn param<'a>(call: &'a (String, Vec<(String, String)>), key: &str) -> &'a str {
        call.1
            .iter()
            .find(|(name, _value)| name == key)
            .map(|(_name, value)| value.as_str())
            .unwrap_or("")
    }

    #[test]
    fn supports_protein_gp_fetch_and_greedy_retry() {
        let work = temp_dir("protein");
        let output = work.join("result.gb");
        let record =
            "LOCUS       NP_001.1                 12 aa            linear   PLN 01-JAN-2020\n";
        let mut http = ScriptedHttp {
            responses: VecDeque::from([
                Ok(esearch(&[])),
                Ok(esearch(&[])),
                Ok(esearch(&["9"])),
                Ok(record.to_string()),
                Ok(esearch(&[])),
            ]),
            calls: Vec::new(),
        };
        let mut logs = Vec::new();
        let mut client = NcbiClient::new("", "");
        let download = run_advanced_download(
            &["NP_001.1".to_string(), "BADID".to_string()],
            "protein",
            "genbank",
            true,
            Some(&output),
            &mut client,
            &mut http,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(download.records, 1);
        assert_eq!(download.succeeded, 1);
        assert_eq!(download.failed, 1);
        assert!(logs.contains(&"[Advanced] NP_001.1: 1 record(s) fetched (NP_001.1).".to_string()));
        assert!(
            logs.contains(&"[Advanced] BADID: no protein record found (tried BADID).".to_string())
        );
        assert_eq!(http.calls.len(), 5);
        assert_eq!(param(&http.calls[2], "term"), "NP_001.1");
        assert_eq!(param(&http.calls[3], "db"), "protein");
        assert_eq!(param(&http.calls[3], "rettype"), "gp");
        assert!(http.calls[0].0.ends_with("esearch.fcgi"));
        assert_eq!(std::fs::read_to_string(&output).unwrap(), record);
        let _ = std::fs::remove_dir_all(work);
    }
}
