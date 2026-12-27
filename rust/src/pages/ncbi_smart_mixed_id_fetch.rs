use std::cell::RefCell;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::rc::Rc;
use std::sync::mpsc;
use std::time::{SystemTime, UNIX_EPOCH};

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::ncbi_utils::{
    CurlNcbiHttp, NcbiClient, NcbiHttp, SmartInfo, config_value, positive_integer,
    save_smart_config, smart_fetch_one, smart_max_records,
};
use super::table_cast::python_repr;

const PREFIX: &str = "[SmartFetch]";
const TARGET_DBS: [&str; 2] = ["protein", "nuccore"];
const FORMATS: [&str; 2] = ["fasta", "genbank"];
const DISPLAY_LIMIT: usize = 1_000_000;
const REPORT_HEADER: &str = "Input_ID\tDetected_Type\tSource_DB\tTarget_DB\tTarget_UIDs\tFetched_IDs\tRecords\tStatus\tMessage\n";

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct SmartFetchOutcome {
    pub(crate) result_text: String,
    pub(crate) message: String,
    pub(crate) records: usize,
    pub(crate) ok_ids: usize,
    pub(crate) failed_ids: usize,
    pub(crate) sequence_path: String,
    pub(crate) report_path: String,
    pub(crate) audit_path: String,
}

fn civil_from_days(days: i64) -> (i64, u32, u32) {
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1_460 + doe / 36_524 - doe / 146_096) / 365;
    let year = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    (
        if month <= 2 { year + 1 } else { year },
        month as u32,
        day as u32,
    )
}

fn utc_now() -> (i64, u32, u32, u32, u32, u32) {
    let seconds = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|duration| duration.as_secs() as i64)
        .unwrap_or(0);
    let days = seconds.div_euclid(86_400);
    let remainder = seconds.rem_euclid(86_400);
    let (year, month, day) = civil_from_days(days);
    (
        year,
        month,
        day,
        (remainder / 3_600) as u32,
        ((remainder % 3_600) / 60) as u32,
        (remainder % 60) as u32,
    )
}

fn timestamp_full() -> String {
    let (year, month, day, hour, minute, second) = utc_now();
    format!("{year:04}-{month:02}-{day:02} {hour:02}:{minute:02}:{second:02}")
}

fn timestamp_time() -> String {
    let (_year, _month, _day, hour, minute, second) = utc_now();
    format!("{hour:02}:{minute:02}:{second:02}")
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

fn error_info(raw_id: &str, target_db: &str, error: String) -> SmartInfo {
    SmartInfo {
        input: raw_id.to_string(),
        detected: String::new(),
        source_db: String::new(),
        target_db: target_db.to_string(),
        target_uids: Vec::new(),
        status: "ERROR".to_string(),
        message: error,
        queries: Vec::new(),
        fetched_ids: Vec::new(),
    }
}

pub(crate) fn run_smart_fetch(
    ids: &[String],
    target_db: &str,
    seq_format: &str,
    max_records: usize,
    output_dir: &Path,
    client: &mut NcbiClient,
    http: &mut dyn NcbiHttp,
    log: &mut dyn FnMut(&str),
) -> Result<SmartFetchOutcome, String> {
    let sequence_name = if seq_format == "genbank" {
        "smart_fetch.gb"
    } else {
        "smart_fetch.fa"
    };
    let sequence_path = output_dir.join(sequence_name);
    let report_path = output_dir.join("smart_fetch_report.tsv");
    let audit_path = output_dir.join("smart_fetch_audit.txt");
    let mut sequence_file = BufWriter::new(File::create(&sequence_path).map_err(|error| {
        format!(
            "Could not create output file {}: {error}",
            sequence_path.display()
        )
    })?);
    let mut report_file = BufWriter::new(File::create(&report_path).map_err(|error| {
        format!(
            "Could not create output file {}: {error}",
            report_path.display()
        )
    })?);
    let mut audit_file = BufWriter::new(File::create(&audit_path).map_err(|error| {
        format!(
            "Could not create output file {}: {error}",
            audit_path.display()
        )
    })?);

    let started = timestamp_full();
    let run_header = format!(
        "NCBI Smart Mixed-ID Sequence Fetch\nStarted: {started}\nInput IDs: {}\nTarget DB: {target_db}\nFormat: {seq_format}\nMax records per ID: {max_records}\n",
        ids.len()
    );
    audit_file
        .write_all(run_header.as_bytes())
        .map_err(|error| format!("Could not write audit file: {error}"))?;
    audit_file
        .write_all(format!("{}\n", "=".repeat(72)).as_bytes())
        .map_err(|error| format!("Could not write audit file: {error}"))?;
    report_file
        .write_all(REPORT_HEADER.as_bytes())
        .map_err(|error| format!("Could not write report file: {error}"))?;
    let mut report_text = REPORT_HEADER.to_string();
    let mut shown = REPORT_HEADER.chars().count();
    let mut truncated = false;
    let mut record_count = 0usize;
    let mut ok_ids = 0usize;
    let mut failed_ids = 0usize;

    for raw_id in ids {
        let (info, fetched) =
            match smart_fetch_one(client, http, raw_id, target_db, seq_format, max_records) {
                Ok(result) => result,
                Err(error) => (error_info(raw_id, target_db, error), String::new()),
            };
        let fetched_ids = info.fetched_ids.clone();
        if !fetched.is_empty() {
            sequence_file
                .write_all(fetched.as_bytes())
                .map_err(|error| format!("Could not write sequence file: {error}"))?;
            if !fetched.ends_with('\n') {
                sequence_file
                    .write_all(b"\n")
                    .map_err(|error| format!("Could not write sequence file: {error}"))?;
            }
            record_count += fetched_ids.len();
            ok_ids += 1;
        } else {
            failed_ids += 1;
        }

        let status = info.status.clone();
        let message = info.message.replace('\t', " ").replace('\n', " ");
        let target_uids = info.target_uids.join(";");
        let fetched_id_text = fetched_ids.join(";");
        let report_row = format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            info.input,
            info.detected,
            info.source_db,
            target_db,
            target_uids,
            fetched_id_text,
            fetched_ids.len(),
            status,
            message
        );
        report_file
            .write_all(report_row.as_bytes())
            .map_err(|error| format!("Could not write report file: {error}"))?;
        if append_preview(&mut report_text, &mut shown, &report_row) {
            truncated = true;
        }

        let query_text = info
            .queries
            .iter()
            .map(|(db, term)| format!("{db}:{term}"))
            .collect::<Vec<_>>()
            .join("; ");
        let audit_line = format!(
            "[{}] input={} detected={} source_db={} queries={} target_uids={} fetched_ids={} records={} status={} message={}\n",
            timestamp_time(),
            info.input,
            info.detected,
            info.source_db,
            query_text,
            target_uids,
            fetched_id_text,
            fetched_ids.len(),
            status,
            message
        );
        audit_file
            .write_all(audit_line.as_bytes())
            .map_err(|error| format!("Could not write audit file: {error}"))?;

        if !fetched.is_empty() {
            let mut line = format!(
                "{PREFIX} {raw_id}: {status}, {} record(s)",
                fetched_ids.len()
            );
            if !fetched_ids.is_empty() {
                let first = fetched_ids
                    .iter()
                    .take(3)
                    .map(String::as_str)
                    .collect::<Vec<_>>()
                    .join(", ");
                line.push_str(&format!(" ({first})"));
            }
            log(&line);
        } else {
            let mut line = format!("{PREFIX} {raw_id}: {status}");
            if !message.is_empty() {
                line.push_str(&format!(" - {message}"));
            }
            log(&line);
        }
    }

    let finished = timestamp_full();
    audit_file
        .write_all(format!("{}\n", "=".repeat(72)).as_bytes())
        .map_err(|error| format!("Could not write audit file: {error}"))?;
    audit_file
        .write_all(
            format!(
                "Finished: {finished}\nRecords fetched: {record_count}\nIDs with records: {ok_ids}\nIDs without records: {failed_ids}\nSequence file: {}\nReport: {}\n",
                sequence_path.display(),
                report_path.display()
            )
            .as_bytes(),
        )
        .map_err(|error| format!("Could not write audit file: {error}"))?;
    sequence_file
        .flush()
        .map_err(|error| format!("Could not flush sequence file: {error}"))?;
    report_file
        .flush()
        .map_err(|error| format!("Could not flush report file: {error}"))?;
    audit_file
        .flush()
        .map_err(|error| format!("Could not flush audit file: {error}"))?;

    let mut result_text = report_text;
    if truncated {
        result_text.push_str(
            "\n# ... Result truncated at 1,000,000 characters. See smart_fetch_report.tsv for the full report. ...\n",
        );
    }
    let mut message = format!(
        "{PREFIX} Finished: {record_count} record(s) from {ok_ids} ID(s); {failed_ids} ID(s) produced no sequence.\n{PREFIX} Files:\n  {}\n  {}\n  {}",
        sequence_path.display(),
        report_path.display(),
        audit_path.display()
    );
    if record_count == 0 {
        message.push_str(&format!("\n{PREFIX} Warning: no sequences were fetched."));
    }
    Ok(SmartFetchOutcome {
        result_text,
        message,
        records: record_count,
        ok_ids,
        failed_ids,
        sequence_path: sequence_path.to_string_lossy().into_owned(),
        report_path: report_path.to_string_lossy().into_owned(),
        audit_path: audit_path.to_string_lossy().into_owned(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder.object::<T>(name).ok_or_else(|| {
        format!("NCBI Smart Mixed-ID Fetch (Detect+Convert) page is missing widget #{name}")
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
    let output_dir_entry = widget::<gtk::Entry>(builder, "output_dir_entry")?;
    let output_dir_browse_button = widget::<gtk::Button>(builder, "output_dir_browse_btn")?;
    let target_db_dropdown = widget::<gtk::DropDown>(builder, "target_db_dropdown")?;
    let format_dropdown = widget::<gtk::DropDown>(builder, "format_dropdown")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let options_button = widget::<gtk::Button>(builder, "options_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    let default_text = r#"# Mixed ID examples (one per line; lines starting with # are skipped)
# Nucleotide accession: NM_000240
# Protein accession:  NP_000240
# Gene ID:            GeneID:7157
# GI number:          gi:7157
# Free text:          MAOA
"#;
    id_textview.buffer().set_text(default_text);

    bind_id_file_chooser(&id_load_button, &id_textview, &log_view, window);
    bind_output_dir_chooser(&output_dir_browse_button, &output_dir_entry, window);
    add_id_drop_target(&id_textview, &log_view);
    add_output_drop_target(&output_dir_entry);

    let options_store: Rc<RefCell<Option<gtk::Window>>> = Rc::new(RefCell::new(None));
    {
        let options_store = options_store.clone();
        let log_view = log_view.clone();
        let main_window = window.clone();
        options_button.connect_clicked(move |_| {
            let email_entry = gtk::Entry::new();
            email_entry.set_hexpand(true);
            email_entry.set_text(&config_value("ncbi_email", "GNTOOLS_NCBI_EMAIL"));
            let api_entry = gtk::Entry::new();
            api_entry.set_hexpand(true);
            api_entry.set_text(&config_value("ncbi_api_key", "GNTOOLS_NCBI_API_KEY"));
            let max_entry = gtk::Entry::new();
            max_entry.set_width_chars(8);
            max_entry.set_text(&smart_max_records().to_string());

            let grid = gtk::Grid::new();
            grid.set_column_spacing(8);
            grid.set_row_spacing(8);
            let email_label = gtk::Label::new(Some("NCBI email:"));
            email_label.set_halign(gtk::Align::Start);
            let api_label = gtk::Label::new(Some("NCBI API key:"));
            api_label.set_halign(gtk::Align::Start);
            let max_label = gtk::Label::new(Some("Max records per ID:"));
            max_label.set_halign(gtk::Align::Start);
            grid.attach(&email_label, 0, 0, 1, 1);
            grid.attach(&email_entry, 1, 0, 1, 1);
            grid.attach(&api_label, 0, 1, 1, 1);
            grid.attach(&api_entry, 1, 1, 1, 1);
            grid.attach(&max_label, 0, 2, 1, 1);
            grid.attach(&max_entry, 1, 2, 1, 1);

            let note = gtk::Label::new(Some(
                "Email and API key are optional and are used for all NCBI fetch pages. Max records per ID limits linked records fetched for one input ID.",
            ));
            note.set_wrap(true);
            note.set_halign(gtk::Align::Start);
            note.add_css_class("dim-label");

            let buttons = gtk::Box::new(gtk::Orientation::Horizontal, 8);
            buttons.set_halign(gtk::Align::End);
            let cancel_button = gtk::Button::with_label("Cancel");
            let save_button = gtk::Button::with_label("Save");
            buttons.append(&cancel_button);
            buttons.append(&save_button);

            let content = gtk::Box::new(gtk::Orientation::Vertical, 8);
            content.set_margin_top(12);
            content.set_margin_bottom(12);
            content.set_margin_start(12);
            content.set_margin_end(12);
            content.append(&grid);
            content.append(&note);
            content.append(&buttons);

            let options_window = gtk::Window::builder()
                .title("NCBI Options")
                .transient_for(&main_window)
                .modal(true)
                .default_width(520)
                .build();
            options_window.set_child(Some(&content));

            let cancel_window = options_window.clone();
            cancel_button.connect_clicked(move |_| cancel_window.close());

            let save_window = options_window.clone();
            let save_log = log_view.clone();
            save_button.connect_clicked(move |_| {
                let raw = max_entry.text().trim().to_string();
                let Some(max_records) = positive_integer(&raw) else {
                    append_log(
                        &save_log,
                        &format!(
                            "{PREFIX} Options error: Max records per ID must be a positive integer, got {}.",
                            python_repr(&raw)
                        ),
                    );
                    save_window.close();
                    return;
                };
                let email = email_entry.text().trim().to_string();
                let api_key = api_entry.text().trim().to_string();
                match save_smart_config(&email, &api_key, max_records) {
                    Ok(()) => append_log(
                        &save_log,
                        &format!(
                            "{PREFIX} Options saved (max records per ID: {max_records})."
                        ),
                    ),
                    Err(error) => append_log(
                        &save_log,
                        &format!("{PREFIX} Options error: could not save config: {error}"),
                    ),
                }
                save_window.close();
            });

            options_window.present();
            *options_store.borrow_mut() = Some(options_window);
        });
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let (ids, duplicates) = parse_id_list(&read_text(&id_textview));
        if ids.is_empty() {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: The mixed ID list is empty."),
            );
            return;
        }
        if duplicates > 0 {
            append_log(
                &log_view,
                &format!("{PREFIX} Dropped {duplicates} duplicate ID(s)."),
            );
        }
        let output_text = output_dir_entry.text().trim().to_string();
        if output_text.is_empty() || !Path::new(&output_text).is_dir() {
            append_log(
                &log_view,
                &format!(
                    "{PREFIX} Error: Output directory not found: {}",
                    if output_text.is_empty() {
                        "(not set)"
                    } else {
                        &output_text
                    }
                ),
            );
            return;
        }
        let target_db = selected_string(&target_db_dropdown, &TARGET_DBS);
        let seq_format = selected_string(&format_dropdown, &FORMATS);
        let max_records = smart_max_records();
        append_log(
            &log_view,
            &format!(
                "{PREFIX} Starting: {} ID(s), target={target_db}, format={seq_format}, max_records={max_records} -> {output_text}",
                ids.len()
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
                run_smart_fetch(
                    &ids,
                    &target_db,
                    &seq_format,
                    max_records,
                    Path::new(&output_text),
                    &mut client,
                    &mut http,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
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

fn parse_id_list(text: &str) -> (Vec<String>, usize) {
    super::ncbi_utils::parse_id_list(text)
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
        dialog.set_title("Select Mixed ID List File");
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

fn bind_output_dir_chooser(button: &gtk::Button, entry: &gtk::Entry, window: &gtk::Window) {
    let entry = entry.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title("Select Output Directory");
        dialog.set_modal(true);
        let entry = entry.clone();
        dialog.select_folder(Some(&window), None::<&gio::Cancellable>, move |result| {
            if let Ok(file) = result {
                if let Some(path) = file.path() {
                    entry.set_text(&path.to_string_lossy());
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

fn add_output_drop_target(entry: &gtk::Entry) {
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
            drop_entry.set_text(&path.to_string_lossy());
        } else if path.is_file() {
            if let Some(parent) = path.parent() {
                drop_entry.set_text(&parent.to_string_lossy());
            } else {
                return false;
            }
        } else {
            return false;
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

    fn temp_dir(name: &str) -> std::path::PathBuf {
        let unique = format!(
            "gntools-rs-smart-fetch-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        std::fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn writes_sequence_report_and_audit_files() {
        let work = temp_dir("run");
        let mut http = ScriptedHttp {
            responses: VecDeque::from([
                Ok("{\"esearchresult\":{\"idlist\":[\"7157\"]}}".to_string()),
                Ok("{\"linksets\":[{\"linksetdbs\":[{\"links\":[\"111\"]}]}]}".to_string()),
                Ok(">NP_000546.2 Test protein\nMEEPQ\n".to_string()),
                Ok("{\"esearchresult\":{\"idlist\":[]}}".to_string()),
                Ok("{\"esearchresult\":{\"idlist\":[]}}".to_string()),
            ]),
            calls: Vec::new(),
        };
        let mut logs = Vec::new();
        let mut client = NcbiClient::new("", "");
        let outcome = run_smart_fetch(
            &["GeneID:7157".to_string(), "BADID".to_string()],
            "protein",
            "fasta",
            10,
            &work,
            &mut client,
            &mut http,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(outcome.records, 1);
        assert_eq!(outcome.ok_ids, 1);
        assert_eq!(outcome.failed_ids, 1);
        assert_eq!(
            std::fs::read_to_string(&outcome.sequence_path).unwrap(),
            ">NP_000546.2 Test protein\nMEEPQ\n"
        );
        let report = std::fs::read_to_string(&outcome.report_path).unwrap();
        assert!(report.starts_with(REPORT_HEADER), "{report:?}");
        assert!(
            report.contains("GeneID:7157\tgene\tgene\tprotein\t111\tNP_000546.2\t1\tOK\t\n"),
            "{report:?}"
        );
        assert!(
            report.contains("BADID\ttext\t\tprotein\t\t\t0\tNO_HIT\tNo NCBI record found.\n"),
            "{report:?}"
        );
        assert_eq!(outcome.result_text, report);
        let audit = std::fs::read_to_string(&outcome.audit_path).unwrap();
        assert!(
            audit.starts_with("NCBI Smart Mixed-ID Sequence Fetch\n"),
            "{audit:?}"
        );
        assert!(
            audit.contains(
                "Input IDs: 2\nTarget DB: protein\nFormat: fasta\nMax records per ID: 10\n"
            )
        );
        assert!(audit.contains("Finished: "));
        assert!(
            audit.contains("Records fetched: 1\nIDs with records: 1\nIDs without records: 1\n")
        );
        assert!(audit.contains(&format!(
            "Sequence file: {}\nReport: {}\n",
            outcome.sequence_path, outcome.report_path
        )));
        assert_eq!(
            outcome.message.lines().next().unwrap(),
            "[SmartFetch] Finished: 1 record(s) from 1 ID(s); 1 ID(s) produced no sequence."
        );
        assert!(outcome.message.contains("[SmartFetch] Files:\n  "));
        assert!(
            logs.contains(&"[SmartFetch] GeneID:7157: OK, 1 record(s) (NP_000546.2)".to_string())
        );
        assert!(logs.contains(&"[SmartFetch] BADID: NO_HIT - No NCBI record found.".to_string()));
        let _ = std::fs::remove_dir_all(work);
    }
}
