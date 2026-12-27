#![allow(deprecated)]

use std::cell::{Cell, RefCell};
use std::collections::HashSet;
use std::fmt::Write as _;
use std::fs::{self, File};
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::rc::Rc;
use std::sync::mpsc;
use std::thread;
use std::time::Duration;

use gtk::prelude::*;
use gtk::{gio, glib, pango};
use regex::Regex;

use super::blast_defaults::{RESULT_PREVIEW_LINES, apply_blast_defaults, evalue_text, head_lines};
use super::sequence_manipulate::python_abspath;

const BASE_URL: &str = "https://www.ncbi.nlm.nih.gov/blast/Blast.cgi";
const RID_STATUS_URL: &str = "https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&RID={rid}";
const USER_AGENT: &str = "GNtools/0.1 (remote BLAST; +https://github.com/Kiri2002/GNtools)";
const BLAST_PROGRAMS: [&str; 5] = ["blastn", "blastp", "blastx", "tblastn", "tblastx"];

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct RemoteBlastRecord {
    pub id: String,
    pub sequence: String,
}

#[derive(Debug, Clone)]
pub(crate) struct RemoteBlastStats {
    #[allow(dead_code)]
    pub out_path: String,
    #[allow(dead_code)]
    pub log_path: String,
    pub records: usize,
    pub succeeded: usize,
    pub failed: usize,
    pub program: String,
    pub database: String,
    pub out_fmt: String,
    pub cancelled: bool,
}

pub(crate) trait RemoteHttp {
    fn get(&mut self, url: &str) -> Result<String, String>;
    fn sleep(&mut self, seconds: u64);
}

struct CurlHttp;

impl RemoteHttp for CurlHttp {
    fn get(&mut self, url: &str) -> Result<String, String> {
        let executable = std::env::var_os("GNTOOLS_REMOTE_BLAST_CURL")
            .unwrap_or_else(|| std::ffi::OsString::from("curl"));
        let output = Command::new(executable)
            .arg("--silent")
            .arg("--show-error")
            .arg("--location")
            .arg("--fail")
            .arg("--max-time")
            .arg("120")
            .arg("--user-agent")
            .arg(USER_AGENT)
            .arg(url)
            .output()
            .map_err(|error| format!("could not run curl: {error}"))?;
        if !output.status.success() {
            let stderr = String::from_utf8_lossy(&output.stderr).trim().to_string();
            if stderr.is_empty() {
                return Err(format!("HTTP request failed with {}", output.status));
            }
            return Err(stderr);
        }
        Ok(String::from_utf8_lossy(&output.stdout).into_owned())
    }

    fn sleep(&mut self, seconds: u64) {
        std::thread::sleep(Duration::from_secs(seconds));
    }
}

fn split_lines_python(text: &str) -> impl Iterator<Item = &str> {
    text.split(|character| {
        matches!(
            character,
            '\n' | '\r' | '\u{000B}' | '\u{000C}' | '\u{0085}' | '\u{2028}' | '\u{2029}'
        )
    })
}

pub(crate) fn parse_fasta_text(text: &str) -> Vec<RemoteBlastRecord> {
    let mut records = Vec::new();
    let mut current_id: Option<String> = None;
    let mut chunks: Vec<String> = Vec::new();
    for raw in split_lines_python(text) {
        let line = raw.trim();
        if line.is_empty() {
            continue;
        }
        if let Some(header) = line.strip_prefix('>') {
            if let Some(record_id) = current_id.take() {
                records.push(RemoteBlastRecord {
                    id: record_id,
                    sequence: chunks.concat(),
                });
                chunks.clear();
            }
            let header = header.trim();
            let record_id = header
                .split_whitespace()
                .next()
                .unwrap_or("Query")
                .to_string();
            current_id = Some(record_id);
        } else if current_id.is_some() {
            chunks.push(line.to_string());
        }
    }
    if let Some(record_id) = current_id {
        records.push(RemoteBlastRecord {
            id: record_id,
            sequence: chunks.concat(),
        });
    }
    records
}

fn records_type(records: &[RemoteBlastRecord]) -> String {
    let mut types: HashSet<String> = HashSet::new();
    for record in records {
        if record.sequence.is_empty() {
            continue;
        }
        types.insert(super::fasta_stats::detect_seq_type(&record.sequence));
    }
    if types.is_empty() {
        return "No sequence".to_string();
    }
    if types.iter().all(|value| value == "DNA" || value == "RNA") {
        if types.len() == 1 {
            return types.into_iter().next().unwrap();
        }
        return "Nucleic".to_string();
    }
    if types.len() == 1 {
        return types.into_iter().next().unwrap();
    }
    "Mixed".to_string()
}

fn nucleic_type(sequence_type: &str) -> bool {
    matches!(sequence_type, "DNA" | "RNA" | "Nucleic")
}

fn mode_issue(sequence_type: &str, program: &str, database: &str) -> String {
    if sequence_type == "No sequence" {
        return "Paste or load a FASTA sequence.".to_string();
    }
    if sequence_type == "Mixed" {
        return "Mixed protein/nucleotide records detected; submit the protein records and the nucleotide records as separate tasks.".to_string();
    }
    if sequence_type == "Unknown" {
        return "The sequence type could not be detected.".to_string();
    }
    if sequence_type == "Protein" {
        if program == "blastp" && database == "nr" {
            return String::new();
        }
        if program == "tblastn" && database == "nt" {
            return String::new();
        }
        return "Protein query: use blastp with nr, or tblastn with nt.".to_string();
    }
    if nucleic_type(sequence_type) {
        if program == "blastn" && database == "nt" {
            return String::new();
        }
        if program == "blastx" && database == "nr" {
            return String::new();
        }
        if program == "tblastx" && database == "nt" {
            return String::new();
        }
        return "Nucleotide query: use blastn/nt, blastx/nr, or tblastx/nt.".to_string();
    }
    "The sequence type could not be detected.".to_string()
}

fn percent_encode(text: &str) -> String {
    let mut encoded = String::new();
    for byte in text.as_bytes() {
        if byte.is_ascii_alphanumeric() || matches!(*byte, b'_' | b'.' | b'-' | b'~') {
            encoded.push(*byte as char);
        } else {
            let _ = write!(&mut encoded, "%{byte:02X}");
        }
    }
    encoded
}

fn send_url(
    record_id: &str,
    sequence: &str,
    program: &str,
    database: &str,
    evalue: &str,
    hits: &str,
    descriptions: &str,
    alignments: &str,
) -> String {
    let sequence: String = sequence
        .chars()
        .filter(|character| !character.is_whitespace())
        .collect();
    let query = percent_encode(&format!(">{record_id}\n{sequence}"));
    format!(
        "{BASE_URL}?CMD=Put&QUERY={query}&PROGRAM={}&FILTER=L&DATABASE={}&EXPECT={}&HITLIST_SIZE={}&DESCRIPTIONS={}&ALIGNMENTS={}",
        percent_encode(program),
        percent_encode(database),
        percent_encode(evalue),
        percent_encode(hits),
        percent_encode(descriptions),
        percent_encode(alignments),
    )
}

fn check_url(rid: &str) -> String {
    format!("{BASE_URL}?CMD=Get&RID={rid}&FORMAT_OBJECT=SearchInfo")
}

fn fetch_url(rid: &str, out_fmt: &str, hits: &str, descriptions: &str, alignments: &str) -> String {
    format!(
        "{BASE_URL}?CMD=Get&RID={rid}&FORMAT_OBJECT=Alignment&FORMAT_TYPE={out_fmt}&HITLIST_SIZE={hits}&DESCRIPTIONS={descriptions}&ALIGNMENTS={alignments}"
    )
}

fn rid_status_url(rid: &str) -> String {
    RID_STATUS_URL.replace("{rid}", &percent_encode(rid))
}

fn rid_from_response(text: &str) -> String {
    Regex::new(r"RID\s*=\s*(\S+)")
        .ok()
        .and_then(|pattern| {
            pattern
                .captures(text)
                .and_then(|captures| captures.get(1))
                .map(|value| value.as_str().to_string())
        })
        .unwrap_or_default()
}

fn status_from_response(text: &str) -> String {
    Regex::new(r"Status=(\S+)")
        .ok()
        .and_then(|pattern| {
            pattern
                .captures(text)
                .and_then(|captures| captures.get(1))
                .map(|value| value.as_str().to_string())
        })
        .unwrap_or_default()
}

fn mapped_out_format(out_fmt: &str) -> String {
    match out_fmt {
        "Tabular" => "Tabular".to_string(),
        "XML" => "XML2".to_string(),
        "JSON" => "JSON2".to_string(),
        other => other.to_string(),
    }
}

fn truncate_chars(text: &str, limit: usize) -> String {
    text.chars().take(limit).collect()
}

fn result_error(content: &str, out_fmt: &str) -> String {
    let text = content.trim();
    if text.is_empty() {
        return "empty response from NCBI".to_string();
    }
    let lowered = text.to_lowercase();
    if lowered.contains("an error has occurred on the server") {
        for line in text.lines() {
            if line
                .to_lowercase()
                .contains("an error has occurred on the server")
            {
                let clean = Regex::new(r"<[^>]+>")
                    .map(|pattern| pattern.replace_all(line, " ").into_owned())
                    .unwrap_or_else(|_| line.to_string());
                let clean = Regex::new(r"\s+")
                    .map(|pattern| pattern.replace_all(&clean, " ").into_owned())
                    .unwrap_or(clean);
                return truncate_chars(clean.trim(), 300);
            }
        }
        return "NCBI reported an error".to_string();
    }
    if out_fmt != "HTML" && (lowered.starts_with("<!doctype") || lowered.starts_with("<html")) {
        return "NCBI returned an HTML error page".to_string();
    }
    if lowered.starts_with("error:") || lowered.starts_with("warning:") {
        let first_line = text.lines().next().unwrap_or(text);
        return truncate_chars(first_line, 300);
    }
    if out_fmt == "XML" || out_fmt == "XML2" {
        if !text.contains("<BlastOutput") && !text.starts_with("<?xml") {
            return "response is not BLAST XML".to_string();
        }
    }
    if out_fmt == "JSON2" && !text.starts_with('{') && !text.starts_with('[') {
        return "response is not JSON".to_string();
    }
    String::new()
}

fn send_record(
    transport: &mut dyn RemoteHttp,
    record: &RemoteBlastRecord,
    program: &str,
    database: &str,
    evalue: &str,
    hits: &str,
    descriptions: &str,
    alignments: &str,
) -> Result<String, String> {
    let url = send_url(
        &record.id,
        &record.sequence,
        program,
        database,
        evalue,
        hits,
        descriptions,
        alignments,
    );
    let text = transport.get(&url)?;
    Ok(rid_from_response(&text))
}

fn check_record(transport: &mut dyn RemoteHttp, rid: &str) -> Result<String, String> {
    let text = transport.get(&check_url(rid))?;
    Ok(status_from_response(&text))
}

fn fetch_record(
    transport: &mut dyn RemoteHttp,
    rid: &str,
    out_fmt: &str,
    hits: &str,
    descriptions: &str,
    alignments: &str,
) -> Result<String, String> {
    transport.get(&fetch_url(rid, out_fmt, hits, descriptions, alignments))
}

pub(crate) fn remote_blast(
    records: &[RemoteBlastRecord],
    out_path: &Path,
    program: &str,
    database: &str,
    evalue: &str,
    hits: &str,
    descriptions: &str,
    alignments: &str,
    out_fmt: &str,
    retries: i64,
    log: &mut dyn FnMut(&str),
    should_stop: &mut dyn FnMut() -> bool,
) -> Result<RemoteBlastStats, String> {
    let mut transport = CurlHttp;
    remote_blast_with_http(
        &mut transport,
        records,
        out_path,
        program,
        database,
        evalue,
        hits,
        descriptions,
        alignments,
        out_fmt,
        retries,
        log,
        should_stop,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn remote_blast_with_http(
    transport: &mut dyn RemoteHttp,
    records: &[RemoteBlastRecord],
    out_path: &Path,
    program: &str,
    database: &str,
    evalue: &str,
    hits: &str,
    descriptions: &str,
    alignments: &str,
    out_fmt: &str,
    retries: i64,
    log: &mut dyn FnMut(&str),
    should_stop: &mut dyn FnMut() -> bool,
) -> Result<RemoteBlastStats, String> {
    if records.is_empty() {
        return Err("No FASTA records were provided.".to_string());
    }
    let out_fmt = mapped_out_format(out_fmt);
    if !BLAST_PROGRAMS.contains(&program) {
        return Err(format!("Unsupported BLAST program: {program}"));
    }
    let retries = retries.max(1);
    let mut log_path_os = out_path.as_os_str().to_os_string();
    log_path_os.push(".log");
    let log_path = PathBuf::from(log_path_os);
    let mut writer = File::create(out_path).map_err(|error| error.to_string())?;
    let mut log_writer = File::create(&log_path).map_err(|error| error.to_string())?;
    let mut succeeded = 0usize;
    let mut failed = 0usize;
    let mut cancelled = false;

    for (index, record) in records.iter().enumerate() {
        if should_stop() {
            cancelled = true;
            break;
        }
        log(&format!(
            "[RemoteBlast] {}/{} {} ({} bp) -> {}/{}",
            index + 1,
            records.len(),
            record.id,
            record.sequence.chars().count(),
            program,
            database
        ));
        let mut rid = String::new();
        for _ in 0..retries {
            if should_stop() {
                cancelled = true;
                break;
            }
            match send_record(
                transport,
                record,
                program,
                database,
                evalue,
                hits,
                descriptions,
                alignments,
            ) {
                Ok(value) => {
                    rid = value;
                }
                Err(error) => {
                    log(&format!("[RemoteBlast] Submit error: {error}"));
                    rid.clear();
                }
            }
            if !rid.is_empty() {
                break;
            }
            transport.sleep(2);
        }
        if cancelled {
            break;
        }
        if rid.is_empty() {
            let message = format!("Warning, Blast Failed for {}", record.id);
            writeln!(log_writer, "{message}").map_err(|error| error.to_string())?;
            log(&format!("[RemoteBlast] {message}"));
            failed += 1;
            continue;
        }
        log(&format!("[RemoteBlast] RID {rid}"));
        log(&format!(
            "[RemoteBlast] Check status: {}",
            rid_status_url(&rid)
        ));
        log("[RemoteBlast] Waiting for results...");
        let mut wait_count = 0u64;
        let mut bad_status = String::new();
        loop {
            if should_stop() {
                cancelled = true;
                break;
            }
            let status = match check_record(transport, &rid) {
                Ok(value) => value,
                Err(error) => {
                    log(&format!("[RemoteBlast] Status error: {error}"));
                    "UNKNOWN".to_string()
                }
            };
            if status == "READY" {
                break;
            }
            if matches!(status.as_str(), "FAILED" | "UNKNOWN" | "ERROR") {
                log(&format!(
                    "[RemoteBlast] Search status {status} for {}",
                    record.id
                ));
                bad_status = status;
                break;
            }
            wait_count += 1;
            if wait_count % 10 == 0 {
                let wait_status = if status.is_empty() {
                    "WAITING"
                } else {
                    &status
                };
                log(&format!(
                    "[RemoteBlast] Still {wait_status} ({wait_count}s)"
                ));
            }
            transport.sleep(1);
        }
        if cancelled {
            break;
        }
        if !bad_status.is_empty() {
            let message = format!(
                "Warning, Blast Failed for {}: search status {}",
                record.id, bad_status
            );
            writeln!(log_writer, "{message}").map_err(|error| error.to_string())?;
            log(&format!("[RemoteBlast] {message}"));
            failed += 1;
            continue;
        }
        let result = match fetch_record(transport, &rid, &out_fmt, hits, descriptions, alignments) {
            Ok(value) => value,
            Err(error) => {
                log(&format!("[RemoteBlast] Download error: {error}"));
                failed += 1;
                continue;
            }
        };
        let reason = result_error(&result, &out_fmt);
        if !reason.is_empty() {
            let message = format!("Warning, Blast Failed for {}: {reason}", record.id);
            writeln!(log_writer, "{message}").map_err(|error| error.to_string())?;
            log(&format!("[RemoteBlast] {message}"));
            failed += 1;
            continue;
        }
        writer
            .write_all(format!("{result}\n").as_bytes())
            .map_err(|error| error.to_string())?;
        succeeded += 1;
    }
    if cancelled {
        log("[RemoteBlast] Stopped by user.");
    }
    log(&format!(
        "[RemoteBlast] Finished: {succeeded} result(s), {failed} failure(s)."
    ));
    writer.flush().map_err(|error| error.to_string())?;
    log_writer.flush().map_err(|error| error.to_string())?;
    Ok(RemoteBlastStats {
        out_path: out_path.to_string_lossy().into_owned(),
        log_path: log_path.to_string_lossy().into_owned(),
        records: records.len(),
        succeeded,
        failed,
        program: program.to_string(),
        database: database.to_string(),
        out_fmt,
        cancelled,
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum TaskStatus {
    Queued,
    Running,
    Finished,
    Failed,
}

impl TaskStatus {
    fn key(self) -> &'static str {
        match self {
            TaskStatus::Queued => "queued",
            TaskStatus::Running => "running",
            TaskStatus::Finished => "finished",
            TaskStatus::Failed => "failed",
        }
    }
}

#[derive(Debug, Clone)]
struct RemoteTask {
    number: usize,
    records: Vec<RemoteBlastRecord>,
    program: String,
    database: String,
    evalue: String,
    hits: String,
    descriptions: String,
    alignments: String,
    out_fmt: String,
    retries: i64,
    output: String,
    status: TaskStatus,
    log: Vec<String>,
    stats: Option<RemoteBlastStats>,
    error: String,
}

impl RemoteTask {
    fn title(&self) -> String {
        let ids: Vec<&str> = self
            .records
            .iter()
            .map(|record| record.id.as_str())
            .collect();
        if ids.len() == 1 {
            return ids[0].to_string();
        }
        if ids.is_empty() {
            return String::new();
        }
        format!("{} +{} more", ids[0], ids.len() - 1)
    }

    fn short_output(&self) -> String {
        Path::new(&self.output)
            .file_name()
            .map(|name| name.to_string_lossy().into_owned())
            .unwrap_or_else(|| self.output.clone())
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LogMode {
    Global,
    Task,
}

enum WorkerEvent {
    Log {
        task: usize,
        line: String,
    },
    Finished {
        task: usize,
        result: Result<RemoteBlastStats, String>,
    },
}

struct RemoteState {
    tasks: Vec<RemoteTask>,
    next_number: usize,
    active_task: Option<usize>,
    selected_task: Option<usize>,
    log_mode: LogMode,
    global_log: Vec<String>,
    worker_tx: mpsc::Sender<WorkerEvent>,
    worker_rx: mpsc::Receiver<WorkerEvent>,
    poll_id: Option<glib::SourceId>,
    pulse_id: Option<glib::SourceId>,
}

#[derive(Clone)]
struct RemoteUi {
    input_view: gtk::TextView,
    load_button: gtk::Button,
    output_entry: gtk::Entry,
    output_button: gtk::Button,
    program_combo: gtk::ComboBoxText,
    database_combo: gtk::ComboBoxText,
    evalue_entry: gtk::Entry,
    hits_entry: gtk::Entry,
    descriptions_entry: gtk::Entry,
    alignments_entry: gtk::Entry,
    format_combo: gtk::ComboBoxText,
    retries_spin: gtk::SpinButton,
    mode_query_label: gtk::Label,
    mode_program_label: gtk::Label,
    mode_database_label: gtk::Label,
    mode_warning_label: gtk::Label,
    task_list: gtk::ListBox,
    task_count_label: gtk::Label,
    remove_finished_button: gtk::Button,
    remove_queued_button: gtk::Button,
    notebook: gtk::Notebook,
    run_button: gtk::Button,
    progress_bar: gtk::ProgressBar,
    result_view: gtk::TextView,
    log_view: gtk::TextView,
    popover: Rc<RefCell<Option<gtk::Popover>>>,
    detect_timeout: Rc<RefCell<Option<glib::SourceId>>>,
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Remote BLAST page is missing widget #{name}"))
}

fn set_view(view: &gtk::TextView, text: &str) {
    let buffer = view.buffer();
    buffer.set_text(text);
    let end = buffer.end_iter();
    let mark = buffer.create_mark(None, &end, false);
    view.scroll_mark_onscreen(&mark);
}

fn append_view_line(view: &gtk::TextView, line: &str) {
    let buffer = view.buffer();
    let mut end = buffer.end_iter();
    buffer.insert(&mut end, line);
    buffer.insert(&mut end, "\n");
    let mark_end = buffer.end_iter();
    let mark = buffer.create_mark(None, &mark_end, false);
    view.scroll_mark_onscreen(&mark);
}

fn render_log(ui: &RemoteUi, lines: &[String], header: &str) {
    let mut text = String::new();
    if !header.is_empty() {
        text.push_str(header.trim_end_matches('\n'));
        text.push('\n');
    }
    if !lines.is_empty() {
        text.push_str(&lines.join("\n"));
        text.push('\n');
    }
    set_view(&ui.log_view, &text);
}

fn render_global_log(state: &mut RemoteState, ui: &RemoteUi) {
    let lines = state.global_log.clone();
    render_log(ui, &lines, "");
}

fn append_global_log(state: &mut RemoteState, ui: &RemoteUi, line: &str) {
    state.global_log.push(line.to_string());
    if state.log_mode == LogMode::Global {
        append_view_line(&ui.log_view, line);
    }
}

fn log_error(state: &mut RemoteState, ui: &RemoteUi, text: &str) {
    state.global_log.push(text.to_string());
    state.selected_task = None;
    state.log_mode = LogMode::Global;
    render_global_log(state, ui);
    ui.notebook.set_current_page(Some(1));
}

fn append_task_log(state: &mut RemoteState, ui: &RemoteUi, number: usize, line: &str) {
    if let Some(task) = state.tasks.iter_mut().find(|task| task.number == number) {
        task.log.push(line.to_string());
    }
    if state.selected_task == Some(number) && state.log_mode == LogMode::Task {
        append_view_line(&ui.log_view, line);
    }
}

fn file_uri(path: &str) -> String {
    gio::File::for_path(Path::new(path)).uri().to_string()
}

fn render_task_log(state: &mut RemoteState, ui: &RemoteUi, number: usize) {
    let info = state
        .tasks
        .iter()
        .find(|task| task.number == number)
        .map(|task| {
            (
                task.number,
                task.title(),
                task.status.key(),
                file_uri(&task.output),
                task.log.clone(),
            )
        });
    let Some((number, title, status, uri, lines)) = info else {
        return;
    };
    let header = format!("# Task {number}: {title} — {status}\nOutput: {uri}\n");
    render_log(ui, &lines, &header);
}

fn show_task_result(state: &mut RemoteState, ui: &RemoteUi, number: usize) {
    state.selected_task = Some(number);
    let text = {
        let Some(task) = state.tasks.iter().find(|task| task.number == number) else {
            return;
        };
        let uri = file_uri(&task.output);
        let mut lines = vec![
            format!("# Task {}: {}", task.number, task.title()),
            format!("Status: {}", task.status.key()),
            format!("Output file: {uri}"),
            format!("Local path: {}", task.output),
        ];
        if let Some(stats) = &task.stats {
            lines.push(format!("Records: {}", stats.records));
            lines.push(format!("Succeeded: {}", stats.succeeded));
            lines.push(format!("Failed: {}", stats.failed));
        }
        if !task.error.is_empty() {
            lines.push(format!("Error: {}", task.error));
        }
        lines.push(String::new());
        if task.status == TaskStatus::Finished {
            lines.push("Result preview (first 500 lines):".to_string());
            lines.push(head_lines(Path::new(&task.output), RESULT_PREVIEW_LINES));
        } else {
            lines.push("Task log:".to_string());
            let start = task.log.len().saturating_sub(80);
            lines.extend(task.log[start..].iter().cloned());
        }
        format!("{}\n", lines.join("\n"))
    };
    set_view(&ui.result_view, &text);
    ui.notebook.set_current_page(Some(0));
}

fn show_task_log(state: &mut RemoteState, ui: &RemoteUi, number: usize) {
    state.selected_task = Some(number);
    state.log_mode = LogMode::Task;
    render_task_log(state, ui, number);
    ui.notebook.set_current_page(Some(1));
}

fn select_task(
    state: &mut RemoteState,
    state_rc: &Rc<RefCell<RemoteState>>,
    ui: &RemoteUi,
    number: usize,
) {
    state.selected_task = Some(number);
    let status = state
        .tasks
        .iter()
        .find(|task| task.number == number)
        .map(|task| task.status);
    match status {
        Some(TaskStatus::Finished) | Some(TaskStatus::Failed) => {
            show_task_result(state, ui, number);
        }
        Some(_) => {
            state.log_mode = LogMode::Task;
            render_task_log(state, ui, number);
            ui.notebook.set_current_page(Some(1));
        }
        None => {}
    }
    let _ = state_rc;
}

fn active_program(ui: &RemoteUi) -> String {
    ui.program_combo
        .active_id()
        .map(|value| value.to_string())
        .unwrap_or_else(|| "blastn".to_string())
}

fn active_database(ui: &RemoteUi) -> String {
    ui.database_combo
        .active_id()
        .map(|value| value.to_string())
        .unwrap_or_else(|| "nt".to_string())
}

fn active_format(ui: &RemoteUi) -> String {
    ui.format_combo
        .active_id()
        .map(|value| value.to_string())
        .unwrap_or_else(|| "Tabular".to_string())
}

fn validate_mode(ui: &RemoteUi, detected_type: &str) -> String {
    let program = active_program(ui);
    let database = active_database(ui);
    ui.mode_query_label
        .set_text(if detected_type == "No sequence" {
            "—"
        } else {
            detected_type
        });
    ui.mode_program_label.set_text(&program);
    let database_text = match database.as_str() {
        "nt" => "Nucleotide (nt)".to_string(),
        "nr" => "Protein (nr)".to_string(),
        other => other.to_string(),
    };
    ui.mode_database_label.set_text(&database_text);
    let issue = mode_issue(detected_type, &program, &database);
    ui.mode_warning_label.set_text(if issue.is_empty() {
        "Sequence type and BLAST settings are compatible."
    } else {
        &issue
    });
    ui.mode_warning_label.set_visible(!issue.is_empty());
    ui.run_button.set_sensitive(issue.is_empty());
    issue
}

fn current_records(ui: &RemoteUi) -> Vec<RemoteBlastRecord> {
    let buffer = ui.input_view.buffer();
    let text = buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string();
    parse_fasta_text(&text)
}

fn refresh_detection(
    ui: &RemoteUi,
    detected_type: &Rc<RefCell<String>>,
    auto_fixing: &Rc<Cell<bool>>,
    auto_fix: bool,
) {
    let records = current_records(ui);
    let sequence_type = records_type(&records);
    *detected_type.borrow_mut() = sequence_type.clone();
    if auto_fix
        && matches!(
            sequence_type.as_str(),
            "Protein" | "DNA" | "RNA" | "Nucleic"
        )
    {
        let issue = mode_issue(&sequence_type, &active_program(ui), &active_database(ui));
        if !issue.is_empty() {
            auto_fixing.set(true);
            if sequence_type == "Protein" {
                ui.program_combo.set_active_id(Some("blastp"));
                ui.database_combo.set_active_id(Some("nr"));
            } else {
                ui.program_combo.set_active_id(Some("blastn"));
                ui.database_combo.set_active_id(Some("nt"));
            }
            auto_fixing.set(false);
        }
    }
    validate_mode(ui, &sequence_type);
}

#[derive(Clone)]
struct TaskRowInfo {
    number: usize,
    title: String,
    subtitle: String,
    status: TaskStatus,
    tooltip: String,
}

fn status_visual(status: TaskStatus) -> (Option<&'static str>, &'static str, Option<&'static str>) {
    match status {
        TaskStatus::Running => (None, "Running", None),
        TaskStatus::Queued => (Some("content-loading-symbolic"), "Queued", None),
        TaskStatus::Finished => (Some("object-select-symbolic"), "Finished", Some("success")),
        TaskStatus::Failed => (Some("dialog-error-symbolic"), "Failed", Some("error")),
    }
}

fn start_pulse(state: &mut RemoteState, ui: &RemoteUi) {
    if state.pulse_id.is_some() {
        return;
    }
    let bar = ui.progress_bar.clone();
    let id = glib::timeout_add_local(Duration::from_millis(100), move || {
        bar.pulse();
        glib::ControlFlow::Continue
    });
    state.pulse_id = Some(id);
}

fn stop_pulse(state: &mut RemoteState, ui: &RemoteUi) {
    if let Some(id) = state.pulse_id.take() {
        id.remove();
        ui.progress_bar.set_fraction(0.0);
    }
}

fn show_task_context_menu(
    number: usize,
    row: &gtk::ListBoxRow,
    state_rc: &Rc<RefCell<RemoteState>>,
    ui: &RemoteUi,
) {
    let status = {
        let state = state_rc.borrow();
        state
            .tasks
            .iter()
            .find(|task| task.number == number)
            .map(|task| task.status)
    };
    let Some(status) = status else {
        return;
    };
    if let Some(previous) = ui.popover.borrow_mut().take() {
        previous.popdown();
        previous.unparent();
    }
    let popover = gtk::Popover::new();
    popover.set_parent(row);
    popover.set_has_arrow(true);
    let content = gtk::Box::new(gtk::Orientation::Vertical, 4);
    content.set_margin_top(6);
    content.set_margin_bottom(6);
    content.set_margin_start(6);
    content.set_margin_end(6);
    if status == TaskStatus::Queued {
        let button = gtk::Button::with_label("Cancel queued task");
        button.add_css_class("destructive-action");
        let state = state_rc.clone();
        let ui_for_button = ui.clone();
        let popover_for_button = popover.clone();
        button.connect_clicked(move |_| {
            popover_for_button.popdown();
            let mut state_ref = state.borrow_mut();
            cancel_queued_task(&mut state_ref, &state, &ui_for_button, number);
        });
        content.append(&button);
    } else if matches!(status, TaskStatus::Finished | TaskStatus::Failed) {
        let button = gtk::Button::with_label("Remove task");
        let state = state_rc.clone();
        let ui_for_button = ui.clone();
        let popover_for_button = popover.clone();
        button.connect_clicked(move |_| {
            popover_for_button.popdown();
            let mut state_ref = state.borrow_mut();
            remove_task(&mut state_ref, &state, &ui_for_button, number);
        });
        content.append(&button);
    } else {
        let label = gtk::Label::new(Some("Running — wait until it finishes"));
        label.add_css_class("dim-label");
        content.append(&label);
    }
    let log_button = gtk::Button::with_label("Show log");
    {
        let state = state_rc.clone();
        let ui_for_button = ui.clone();
        let popover_for_button = popover.clone();
        log_button.connect_clicked(move |_| {
            popover_for_button.popdown();
            let mut state_ref = state.borrow_mut();
            show_task_log(&mut state_ref, &ui_for_button, number);
        });
    }
    content.append(&log_button);
    if matches!(status, TaskStatus::Finished | TaskStatus::Failed) {
        let result_button = gtk::Button::with_label("Show result");
        let state = state_rc.clone();
        let ui_for_button = ui.clone();
        let popover_for_button = popover.clone();
        result_button.connect_clicked(move |_| {
            popover_for_button.popdown();
            let mut state_ref = state.borrow_mut();
            show_task_result(&mut state_ref, &ui_for_button, number);
        });
        content.append(&result_button);
    }
    popover.set_child(Some(&content));
    let popover_for_closed = popover.clone();
    popover.connect_closed(move |_| {
        popover_for_closed.unparent();
    });
    *ui.popover.borrow_mut() = Some(popover.clone());
    popover.popup();
}

fn rebuild_tasks(state: &mut RemoteState, state_rc: &Rc<RefCell<RemoteState>>, ui: &RemoteUi) {
    if let Some(previous) = ui.popover.borrow_mut().take() {
        previous.popdown();
        previous.unparent();
    }
    let rows: Vec<TaskRowInfo> = state
        .tasks
        .iter()
        .map(|task| {
            let (_, status_text, _) = status_visual(task.status);
            let last_log = task
                .log
                .last()
                .cloned()
                .unwrap_or_else(|| status_text.to_string());
            TaskRowInfo {
                number: task.number,
                title: task.title(),
                subtitle: format!(
                    "{}/{} · {} · {}",
                    task.program,
                    task.database,
                    task.out_fmt,
                    task.short_output()
                ),
                status: task.status,
                tooltip: format!("{status_text}: {last_log}"),
            }
        })
        .collect();
    let running = state
        .tasks
        .iter()
        .filter(|task| task.status == TaskStatus::Running)
        .count();
    let queued = state
        .tasks
        .iter()
        .filter(|task| task.status == TaskStatus::Queued)
        .count();
    let has_finished = state
        .tasks
        .iter()
        .any(|task| matches!(task.status, TaskStatus::Finished | TaskStatus::Failed));
    ui.task_count_label.set_text(&if state.tasks.is_empty() {
        "No submitted tasks".to_string()
    } else {
        format!(
            "{} task(s) · {running} running · {queued} queued",
            state.tasks.len()
        )
    });
    ui.remove_finished_button.set_sensitive(has_finished);
    ui.remove_queued_button.set_sensitive(queued > 0);
    if running > 0 {
        start_pulse(state, ui);
    } else {
        stop_pulse(state, ui);
    }
    while let Some(child) = ui.task_list.first_child() {
        ui.task_list.remove(&child);
    }
    for info in rows {
        let row = gtk::ListBoxRow::new();
        let row_box = gtk::Box::new(gtk::Orientation::Horizontal, 8);
        row_box.set_margin_top(6);
        row_box.set_margin_bottom(6);
        row_box.set_margin_start(6);
        row_box.set_margin_end(6);
        let text_box = gtk::Box::new(gtk::Orientation::Vertical, 2);
        text_box.set_hexpand(true);
        let title = gtk::Label::new(Some(&format!("#{}  {}", info.number, info.title)));
        title.set_xalign(0.0);
        title.set_ellipsize(pango::EllipsizeMode::End);
        title.set_width_chars(22);
        let subtitle = gtk::Label::new(Some(&info.subtitle));
        subtitle.set_xalign(0.0);
        subtitle.set_ellipsize(pango::EllipsizeMode::End);
        subtitle.set_width_chars(22);
        subtitle.add_css_class("dim-label");
        text_box.append(&title);
        text_box.append(&subtitle);
        let status_box = gtk::Box::new(gtk::Orientation::Vertical, 2);
        status_box.set_valign(gtk::Align::Center);
        let (icon_name, status_text, css_class) = status_visual(info.status);
        let icon: gtk::Widget = if let Some(icon_name) = icon_name {
            let image = gtk::Image::from_icon_name(icon_name);
            image.set_pixel_size(16);
            image.upcast()
        } else {
            let spinner = gtk::Spinner::new();
            spinner.set_size_request(16, 16);
            spinner.start();
            spinner.upcast()
        };
        if let Some(css_class) = css_class {
            icon.add_css_class(css_class);
        }
        let status_label = gtk::Label::new(Some(status_text));
        status_label.add_css_class("dim-label");
        if let Some(css_class) = css_class {
            status_label.add_css_class(css_class);
        }
        status_box.append(&icon);
        status_box.append(&status_label);
        row_box.append(&text_box);
        row_box.append(&status_box);
        row.set_child(Some(&row_box));
        row.set_tooltip_text(Some(&info.tooltip));
        let gesture = gtk::GestureClick::new();
        gesture.set_button(3);
        let state_for_click = state_rc.clone();
        let ui_for_click = ui.clone();
        let row_for_click = row.clone();
        let number = info.number;
        gesture.connect_pressed(move |_gesture, _n_press, _x, _y| {
            show_task_context_menu(number, &row_for_click, &state_for_click, &ui_for_click);
        });
        row.add_controller(gesture);
        ui.task_list.append(&row);
    }
}

fn pump_queue(state: &mut RemoteState, state_rc: &Rc<RefCell<RemoteState>>, ui: &RemoteUi) {
    if state.active_task.is_some() {
        return;
    }
    let Some(index) = state
        .tasks
        .iter()
        .position(|task| task.status == TaskStatus::Queued)
    else {
        return;
    };
    let number = state.tasks[index].number;
    state.tasks[index].status = TaskStatus::Running;
    state.active_task = Some(number);
    let records = state.tasks[index].records.clone();
    let program = state.tasks[index].program.clone();
    let database = state.tasks[index].database.clone();
    let evalue = state.tasks[index].evalue.clone();
    let hits = state.tasks[index].hits.clone();
    let descriptions = state.tasks[index].descriptions.clone();
    let alignments = state.tasks[index].alignments.clone();
    let out_fmt = state.tasks[index].out_fmt.clone();
    let retries = state.tasks[index].retries;
    let output = state.tasks[index].output.clone();
    let sender = state.worker_tx.clone();
    rebuild_tasks(state, state_rc, ui);
    if state.selected_task == Some(number) {
        render_task_log(state, ui, number);
    }
    thread::spawn(move || {
        let log_sender = sender.clone();
        let mut log = move |message: &str| {
            let _ = log_sender.send(WorkerEvent::Log {
                task: number,
                line: message.to_string(),
            });
        };
        let mut should_stop = || false;
        let result = remote_blast(
            &records,
            Path::new(&output),
            &program,
            &database,
            &evalue,
            &hits,
            &descriptions,
            &alignments,
            &out_fmt,
            retries,
            &mut log,
            &mut should_stop,
        );
        let _ = sender.send(WorkerEvent::Finished {
            task: number,
            result,
        });
    });
}

fn handle_worker_event(
    state: &mut RemoteState,
    state_rc: &Rc<RefCell<RemoteState>>,
    ui: &RemoteUi,
    event: WorkerEvent,
) {
    match event {
        WorkerEvent::Log { task, line } => {
            append_task_log(state, ui, task, &line);
        }
        WorkerEvent::Finished { task, result } => {
            if let Some(entry) = state.tasks.iter_mut().find(|entry| entry.number == task) {
                match result {
                    Ok(stats) => {
                        if stats.succeeded == 0 && stats.failed > 0 {
                            entry.status = TaskStatus::Failed;
                            entry.error = "All submitted records failed.".to_string();
                        } else {
                            entry.status = TaskStatus::Finished;
                        }
                        entry.stats = Some(stats);
                    }
                    Err(error) => {
                        entry.status = TaskStatus::Failed;
                        entry.error = error.clone();
                        entry.log.push(format!("[RemoteBlast] Error: {error}"));
                    }
                }
            }
            if state.active_task == Some(task) {
                state.active_task = None;
            }
            if state.selected_task == Some(task) {
                show_task_result(state, ui, task);
            }
            rebuild_tasks(state, state_rc, ui);
            pump_queue(state, state_rc, ui);
        }
    }
}

fn ensure_poll(state: &Rc<RefCell<RemoteState>>, ui: &RemoteUi) {
    if state.borrow().poll_id.is_some() {
        return;
    }
    let state_for_timeout = state.clone();
    let ui_for_timeout = ui.clone();
    let id = glib::timeout_add_local(Duration::from_millis(40), move || {
        let mut state_ref = state_for_timeout.borrow_mut();
        while let Ok(event) = state_ref.worker_rx.try_recv() {
            handle_worker_event(&mut state_ref, &state_for_timeout, &ui_for_timeout, event);
        }
        let keep_running = state_ref.active_task.is_some()
            || state_ref
                .tasks
                .iter()
                .any(|task| task.status == TaskStatus::Queued);
        if keep_running {
            glib::ControlFlow::Continue
        } else {
            state_ref.poll_id = None;
            glib::ControlFlow::Break
        }
    });
    state.borrow_mut().poll_id = Some(id);
}

fn cancel_queued_task(
    state: &mut RemoteState,
    state_rc: &Rc<RefCell<RemoteState>>,
    ui: &RemoteUi,
    number: usize,
) {
    let Some(task) = state.tasks.iter().find(|task| task.number == number) else {
        return;
    };
    if task.status != TaskStatus::Queued {
        return;
    }
    let output = task.output.clone();
    state.tasks.retain(|task| task.number != number);
    if let Ok(metadata) = fs::metadata(&output) {
        if metadata.len() == 0 {
            let _ = fs::remove_file(&output);
        }
    }
    if state.selected_task == Some(number) {
        state.selected_task = None;
        state.log_mode = LogMode::Global;
        render_global_log(state, ui);
    }
    rebuild_tasks(state, state_rc, ui);
}

fn remove_task(
    state: &mut RemoteState,
    state_rc: &Rc<RefCell<RemoteState>>,
    ui: &RemoteUi,
    number: usize,
) {
    let Some(task) = state.tasks.iter().find(|task| task.number == number) else {
        return;
    };
    if !matches!(task.status, TaskStatus::Finished | TaskStatus::Failed) {
        return;
    }
    state.tasks.retain(|task| task.number != number);
    if state.selected_task == Some(number) {
        state.selected_task = None;
        state.log_mode = LogMode::Global;
        render_global_log(state, ui);
    }
    rebuild_tasks(state, state_rc, ui);
}

fn remove_finished_tasks(
    state: &mut RemoteState,
    state_rc: &Rc<RefCell<RemoteState>>,
    ui: &RemoteUi,
) {
    state
        .tasks
        .retain(|task| !matches!(task.status, TaskStatus::Finished | TaskStatus::Failed));
    let selected_present = state
        .selected_task
        .is_some_and(|number| state.tasks.iter().any(|task| task.number == number));
    if !selected_present {
        state.selected_task = None;
        state.log_mode = LogMode::Global;
        render_global_log(state, ui);
    }
    rebuild_tasks(state, state_rc, ui);
}

fn remove_queued_tasks(
    state: &mut RemoteState,
    state_rc: &Rc<RefCell<RemoteState>>,
    ui: &RemoteUi,
) {
    state.tasks.retain(|task| task.status != TaskStatus::Queued);
    let selected_present = state
        .selected_task
        .is_some_and(|number| state.tasks.iter().any(|task| task.number == number));
    if !selected_present {
        state.selected_task = None;
        state.log_mode = LogMode::Global;
        render_global_log(state, ui);
    }
    rebuild_tasks(state, state_rc, ui);
}

fn expanduser_path(text: &str) -> PathBuf {
    if text == "~" {
        if let Ok(home) = std::env::var("HOME") {
            return PathBuf::from(home);
        }
    }
    if let Some(rest) = text.strip_prefix("~/") {
        if let Ok(home) = std::env::var("HOME") {
            return PathBuf::from(home).join(rest);
        }
    }
    PathBuf::from(text)
}

fn unique_default_output(tasks: &[RemoteTask]) -> String {
    let stamp = glib::DateTime::now_local()
        .ok()
        .and_then(|date| date.format("%Y%m%d_%H%M%S").ok())
        .map(|value| value.to_string())
        .unwrap_or_else(|| {
            format!(
                "{}",
                std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .map(|duration| duration.as_secs())
                    .unwrap_or(0)
            )
        });
    let home = std::env::var("HOME")
        .map(PathBuf::from)
        .unwrap_or_else(|_| PathBuf::from("."));
    let base = home.join(format!("remote_blast_result_{stamp}"));
    let base_text = base.to_string_lossy().into_owned();
    let mut path = format!("{base_text}.txt");
    let used: HashSet<String> = tasks.iter().map(|task| task.output.clone()).collect();
    let mut counter = 2;
    while used.contains(&path) || Path::new(&path).exists() {
        path = format!("{base_text}_{counter}.txt");
        counter += 1;
    }
    path
}

fn entry_text_or(entry: &gtk::Entry, default: &str) -> String {
    let text = entry.text().trim().to_string();
    if text.is_empty() {
        default.to_string()
    } else {
        text
    }
}

fn bind_save_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    title: &'static str,
) {
    let entry = entry.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title(title);
        dialog.set_modal(true);
        let entry = entry.clone();
        dialog.save(Some(&window), None::<&gio::Cancellable>, move |result| {
            if let Ok(file) = result {
                if let Some(path) = file.path() {
                    entry.set_text(&path.to_string_lossy());
                }
            }
        });
    });
}

fn add_drop_target_entry(entry: &gtk::Entry) {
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

fn add_drop_target_textview(view: &gtk::TextView) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_view = view.clone();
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
        let Ok(bytes) = fs::read(&path) else {
            return false;
        };
        let text = String::from_utf8_lossy(&bytes);
        drop_view.buffer().set_text(&text);
        true
    });
    view.add_controller(target);
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_view = widget::<gtk::TextView>(builder, "input_textview")?;
    let load_button = widget::<gtk::Button>(builder, "load_fasta_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_btn")?;
    let program_combo = widget::<gtk::ComboBoxText>(builder, "program_combo")?;
    let database_combo = widget::<gtk::ComboBoxText>(builder, "database_combo")?;
    let evalue_entry = widget::<gtk::Entry>(builder, "evalue_entry")?;
    let hits_entry = widget::<gtk::Entry>(builder, "hits_entry")?;
    let descriptions_entry = widget::<gtk::Entry>(builder, "descriptions_entry")?;
    let alignments_entry = widget::<gtk::Entry>(builder, "alignments_entry")?;
    let format_combo = widget::<gtk::ComboBoxText>(builder, "format_combo")?;
    let retries_spin = widget::<gtk::SpinButton>(builder, "retries_spin")?;
    let mode_query_label = widget::<gtk::Label>(builder, "mode_query_label")?;
    let mode_program_label = widget::<gtk::Label>(builder, "mode_program_label")?;
    let mode_database_label = widget::<gtk::Label>(builder, "mode_database_label")?;
    let mode_warning_label = widget::<gtk::Label>(builder, "mode_warning_label")?;
    let task_list = widget::<gtk::ListBox>(builder, "task_list")?;
    let task_count_label = widget::<gtk::Label>(builder, "task_count_label")?;
    let remove_finished_button = widget::<gtk::Button>(builder, "remove_finished_btn")?;
    let remove_queued_button = widget::<gtk::Button>(builder, "remove_queued_btn")?;
    let notebook = widget::<gtk::Notebook>(builder, "output_notebook")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    apply_blast_defaults(
        Some(&evalue_entry),
        Some(&hits_entry),
        Some(&alignments_entry),
    );
    let popover = Rc::new(RefCell::new(None));
    let detect_timeout = Rc::new(RefCell::new(None));
    let ui = RemoteUi {
        input_view,
        load_button,
        output_entry,
        output_button,
        program_combo,
        database_combo,
        evalue_entry,
        hits_entry,
        descriptions_entry,
        alignments_entry,
        format_combo,
        retries_spin,
        mode_query_label,
        mode_program_label,
        mode_database_label,
        mode_warning_label,
        task_list,
        task_count_label,
        remove_finished_button,
        remove_queued_button,
        notebook,
        run_button,
        progress_bar,
        result_view,
        log_view,
        popover,
        detect_timeout,
    };
    let (worker_tx, worker_rx) = mpsc::channel();
    let state = Rc::new(RefCell::new(RemoteState {
        tasks: Vec::new(),
        next_number: 1,
        active_task: None,
        selected_task: None,
        log_mode: LogMode::Global,
        global_log: Vec::new(),
        worker_tx,
        worker_rx,
        poll_id: None,
        pulse_id: None,
    }));
    let detected_type = Rc::new(RefCell::new("No sequence".to_string()));
    let auto_fixing = Rc::new(Cell::new(false));

    bind_save_chooser(
        &ui.output_button,
        &ui.output_entry,
        window,
        "Save BLAST Result",
    );
    add_drop_target_entry(&ui.output_entry);
    add_drop_target_textview(&ui.input_view);

    {
        let state_for_load = state.clone();
        let ui_for_load = ui.clone();
        let window_for_load = window.clone();
        let input_for_load = ui.input_view.clone();
        ui.load_button.connect_clicked(move |_| {
            let dialog = gtk::FileDialog::new();
            dialog.set_title("Load FASTA File");
            dialog.set_modal(true);
            let input_for_dialog = input_for_load.clone();
            let state_for_dialog = state_for_load.clone();
            let ui_for_dialog = ui_for_load.clone();
            dialog.open(
                Some(&window_for_load),
                None::<&gio::Cancellable>,
                move |result| {
                    let Ok(file) = result else {
                        return;
                    };
                    let Some(path) = file.path() else {
                        return;
                    };
                    match fs::read(&path) {
                        Ok(bytes) => {
                            let text = String::from_utf8_lossy(&bytes);
                            input_for_dialog.buffer().set_text(&text);
                            let mut state_ref = state_for_dialog.borrow_mut();
                            append_global_log(
                                &mut state_ref,
                                &ui_for_dialog,
                                &format!("[RemoteBlast] Loaded {}", path.display()),
                            );
                        }
                        Err(error) => {
                            let mut state_ref = state_for_dialog.borrow_mut();
                            append_global_log(
                                &mut state_ref,
                                &ui_for_dialog,
                                &format!("[RemoteBlast] Error: {error}"),
                            );
                        }
                    }
                },
            );
        });
    }

    {
        let ui_for_change = ui.clone();
        let detected_for_change = detected_type.clone();
        let auto_for_change = auto_fixing.clone();
        let timeout = ui.detect_timeout.clone();
        ui.input_view.buffer().connect_changed(move |_| {
            if let Some(id) = timeout.borrow_mut().take() {
                id.remove();
            }
            let ui_for_timeout = ui_for_change.clone();
            let detected_for_timeout = detected_for_change.clone();
            let auto_for_timeout = auto_for_change.clone();
            let timeout_for_timeout = timeout.clone();
            let id = glib::timeout_add_local(Duration::from_millis(300), move || {
                *timeout_for_timeout.borrow_mut() = None;
                refresh_detection(
                    &ui_for_timeout,
                    &detected_for_timeout,
                    &auto_for_timeout,
                    true,
                );
                glib::ControlFlow::Break
            });
            *timeout.borrow_mut() = Some(id);
        });
    }
    {
        let ui_for_choice = ui.clone();
        let detected_for_choice = detected_type.clone();
        let auto_for_choice = auto_fixing.clone();
        ui.program_combo.connect_changed(move |_| {
            if auto_for_choice.get() {
                return;
            }
            let detected = detected_for_choice.borrow().clone();
            validate_mode(&ui_for_choice, &detected);
        });
    }
    {
        let ui_for_choice = ui.clone();
        let detected_for_choice = detected_type.clone();
        let auto_for_choice = auto_fixing.clone();
        ui.database_combo.connect_changed(move |_| {
            if auto_for_choice.get() {
                return;
            }
            let detected = detected_for_choice.borrow().clone();
            validate_mode(&ui_for_choice, &detected);
        });
    }
    {
        let state_for_activate = state.clone();
        let ui_for_activate = ui.clone();
        ui.task_list.connect_row_activated(move |_list, row| {
            let index = row.index();
            if index < 0 {
                return;
            }
            let number = {
                let state_ref = state_for_activate.borrow();
                state_ref.tasks.get(index as usize).map(|task| task.number)
            };
            if let Some(number) = number {
                let mut state_ref = state_for_activate.borrow_mut();
                select_task(
                    &mut state_ref,
                    &state_for_activate,
                    &ui_for_activate,
                    number,
                );
            }
        });
    }
    {
        let state_for_remove = state.clone();
        let ui_for_remove = ui.clone();
        ui.remove_finished_button.connect_clicked(move |_| {
            let mut state_ref = state_for_remove.borrow_mut();
            remove_finished_tasks(&mut state_ref, &state_for_remove, &ui_for_remove);
        });
    }
    {
        let state_for_remove = state.clone();
        let ui_for_remove = ui.clone();
        ui.remove_queued_button.connect_clicked(move |_| {
            let mut state_ref = state_for_remove.borrow_mut();
            remove_queued_tasks(&mut state_ref, &state_for_remove, &ui_for_remove);
        });
    }
    {
        let state_for_run = state.clone();
        let ui_for_run = ui.clone();
        let detected_for_run = detected_type.clone();
        let auto_for_run = auto_fixing.clone();
        ui.run_button.connect_clicked(move |_| {
            if let Some(id) = ui_for_run.detect_timeout.borrow_mut().take() {
                id.remove();
            }
            refresh_detection(
                &ui_for_run,
                &detected_for_run,
                &auto_for_run,
                false,
            );
            let sequence_type = detected_for_run.borrow().clone();
            let issue = mode_issue(
                &sequence_type,
                &active_program(&ui_for_run),
                &active_database(&ui_for_run),
            );
            let mut state_ref = state_for_run.borrow_mut();
            if !issue.is_empty() {
                log_error(
                    &mut state_ref,
                    &ui_for_run,
                    &format!("[RemoteBlast] {issue}"),
                );
                return;
            }
            let records = current_records(&ui_for_run);
            if records.is_empty() {
                log_error(
                    &mut state_ref,
                    &ui_for_run,
                    "[RemoteBlast] Error: paste or load FASTA first.",
                );
                return;
            }
            let raw_output = ui_for_run.output_entry.text().trim().to_string();
            let out_path = if raw_output.is_empty()
                || Path::new(&raw_output).is_dir()
            {
                unique_default_output(&state_ref.tasks)
            } else {
                python_abspath(&expanduser_path(&raw_output))
                    .to_string_lossy()
                    .into_owned()
            };
            if let Some(owner_number) = state_ref
                .tasks
                .iter()
                .find(|task| task.output == out_path)
                .map(|task| task.number)
            {
                log_error(
                    &mut state_ref,
                    &ui_for_run,
                    &format!(
                        "[RemoteBlast] Output file is already used by task #{}: {} — choose another file name.",
                        owner_number, out_path
                    ),
                );
                return;
            }
            let parent = Path::new(&out_path)
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .unwrap_or_else(|| Path::new("."))
                .to_path_buf();
            if !parent.is_dir() {
                log_error(
                    &mut state_ref,
                    &ui_for_run,
                    &format!(
                        "[RemoteBlast] Output directory does not exist: {}",
                        parent.display()
                    ),
                );
                return;
            }
            let existed = Path::new(&out_path).exists();
            if let Err(error) = fs::OpenOptions::new()
                .append(true)
                .create(true)
                .open(&out_path)
            {
                log_error(
                    &mut state_ref,
                    &ui_for_run,
                    &format!("[RemoteBlast] Cannot create output file: {error}"),
                );
                return;
            }
            if existed {
                append_global_log(
                    &mut state_ref,
                    &ui_for_run,
                    &format!(
                        "[RemoteBlast] Note: {out_path} already exists and will be overwritten when the task runs."
                    ),
                );
            }
            let number = state_ref.next_number;
            state_ref.next_number += 1;
            let program = active_program(&ui_for_run);
            let database = active_database(&ui_for_run);
            let task = RemoteTask {
                number,
                records,
                program: program.clone(),
                database: database.clone(),
                evalue: evalue_text(&ui_for_run.evalue_entry),
                hits: entry_text_or(&ui_for_run.hits_entry, "50"),
                descriptions: entry_text_or(&ui_for_run.descriptions_entry, "10"),
                alignments: entry_text_or(&ui_for_run.alignments_entry, "10"),
                out_fmt: active_format(&ui_for_run),
                retries: ui_for_run.retries_spin.value() as i64,
                output: out_path.clone(),
                status: TaskStatus::Queued,
                log: Vec::new(),
                stats: None,
                error: String::new(),
            };
            let message = format!(
                "[RemoteBlast] Task #{number} queued: {} record(s), {program}/{database}, {} -> {out_path}",
                task.records.len(),
                task.out_fmt
            );
            let mut task = task;
            task.log.push(message.clone());
            state_ref.global_log.push(message);
            state_ref.tasks.push(task);
            select_task(
                &mut state_ref,
                &state_for_run,
                &ui_for_run,
                number,
            );
            rebuild_tasks(
                &mut state_ref,
                &state_for_run,
                &ui_for_run,
            );
            pump_queue(
                &mut state_ref,
                &state_for_run,
                &ui_for_run,
            );
            drop(state_ref);
            ensure_poll(&state_for_run, &ui_for_run);
        });
    }
    validate_mode(&ui, "No sequence");
    rebuild_tasks(&mut state.borrow_mut(), &state, &ui);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::VecDeque;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn fixture_dir() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/remote_blast")
    }

    fn work_dir(name: &str) -> PathBuf {
        let id = NEXT_ID.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "gntools-rs-remote-blast-{}-{}-{}",
            std::process::id(),
            name,
            id
        ));
        let _ = fs::remove_dir_all(&path);
        fs::create_dir_all(&path).unwrap();
        path
    }

    struct FakeHttp {
        responses: VecDeque<Result<String, String>>,
        requests: Vec<String>,
        sleeps: Vec<u64>,
    }

    impl FakeHttp {
        fn new(responses: Vec<Result<String, String>>) -> Self {
            Self {
                responses: responses.into(),
                requests: Vec::new(),
                sleeps: Vec::new(),
            }
        }
    }

    impl RemoteHttp for FakeHttp {
        fn get(&mut self, url: &str) -> Result<String, String> {
            self.requests.push(url.to_string());
            self.responses
                .pop_front()
                .unwrap_or_else(|| Err("unexpected HTTP request".to_string()))
        }

        fn sleep(&mut self, seconds: u64) {
            self.sleeps.push(seconds);
        }
    }

    #[test]
    fn fasta_parsing_and_record_types_match_python() {
        let path = fixture_dir().join("query.fa");
        let records = parse_fasta_text(&fs::read_to_string(path).unwrap());
        assert_eq!(
            records,
            vec![
                RemoteBlastRecord {
                    id: "query1".to_string(),
                    sequence: "ACGTACGTACGT".to_string(),
                },
                RemoteBlastRecord {
                    id: "query2".to_string(),
                    sequence: "TTTTGGGGCCCCAAAA".to_string(),
                }
            ]
        );
        assert!(parse_fasta_text("ACGT\n").is_empty());
        assert_eq!(
            parse_fasta_text("> first header\nAC GT\n>b\n\nTT\n"),
            vec![
                RemoteBlastRecord {
                    id: "first".to_string(),
                    sequence: "AC GT".to_string(),
                },
                RemoteBlastRecord {
                    id: "b".to_string(),
                    sequence: "TT".to_string(),
                }
            ]
        );
        assert_eq!(
            parse_fasta_text(">\nACGT\n"),
            vec![RemoteBlastRecord {
                id: "Query".to_string(),
                sequence: "ACGT".to_string(),
            }]
        );
        assert_eq!(records_type(&records), "DNA");
        assert_eq!(
            records_type(&[RemoteBlastRecord {
                id: "p".to_string(),
                sequence: "MKTAYIAK".to_string(),
            }]),
            "Protein"
        );
        assert_eq!(
            records_type(&[
                RemoteBlastRecord {
                    id: "d".to_string(),
                    sequence: "ACGT".to_string(),
                },
                RemoteBlastRecord {
                    id: "r".to_string(),
                    sequence: "ACGU".to_string(),
                }
            ]),
            "Nucleic"
        );
        assert_eq!(
            records_type(&[
                RemoteBlastRecord {
                    id: "d".to_string(),
                    sequence: "ACGT".to_string(),
                },
                RemoteBlastRecord {
                    id: "p".to_string(),
                    sequence: "MKTAYIAK".to_string(),
                }
            ]),
            "Mixed"
        );
        assert_eq!(
            records_type(&[RemoteBlastRecord {
                id: "e".to_string(),
                sequence: String::new(),
            }]),
            "No sequence"
        );
        assert_eq!(
            records_type(&[RemoteBlastRecord {
                id: "u".to_string(),
                sequence: "12345".to_string(),
            }]),
            "Unknown"
        );
    }

    #[test]
    fn mode_issue_messages_match_python() {
        assert_eq!(
            mode_issue("No sequence", "blastn", "nt"),
            "Paste or load a FASTA sequence."
        );
        assert_eq!(
            mode_issue("Mixed", "blastn", "nt"),
            "Mixed protein/nucleotide records detected; submit the protein records and the nucleotide records as separate tasks."
        );
        assert_eq!(
            mode_issue("Unknown", "blastn", "nt"),
            "The sequence type could not be detected."
        );
        assert_eq!(mode_issue("Protein", "blastp", "nr"), "");
        assert_eq!(mode_issue("Protein", "tblastn", "nt"), "");
        assert_eq!(
            mode_issue("Protein", "blastn", "nt"),
            "Protein query: use blastp with nr, or tblastn with nt."
        );
        assert_eq!(mode_issue("DNA", "blastn", "nt"), "");
        assert_eq!(mode_issue("RNA", "blastx", "nr"), "");
        assert_eq!(mode_issue("Nucleic", "tblastx", "nt"), "");
        assert_eq!(
            mode_issue("DNA", "blastp", "nr"),
            "Nucleotide query: use blastn/nt, blastx/nr, or tblastx/nt."
        );
    }

    #[test]
    fn result_errors_match_python() {
        let fixture = fixture_dir();
        assert_eq!(result_error("", "XML2"), "empty response from NCBI");
        assert_eq!(
            result_error(
                "<html>An error has occurred on the server: bad page</html>",
                "XML2"
            ),
            "An error has occurred on the server: bad page"
        );
        assert_eq!(
            result_error("<!DOCTYPE html><html>oops</html>", "XML2"),
            "NCBI returned an HTML error page"
        );
        assert_eq!(
            result_error("ERROR: bad request\nline2", "Tabular"),
            "ERROR: bad request"
        );
        assert_eq!(
            result_error("WARNING: something", "XML2"),
            "WARNING: something"
        );
        assert_eq!(result_error("not xml", "XML2"), "response is not BLAST XML");
        assert_eq!(
            result_error("<?xml version=\"1.0\"?><BlastOutput/>", "XML2"),
            ""
        );
        assert_eq!(result_error("not json", "JSON2"), "response is not JSON");
        assert_eq!(result_error("{}", "JSON2"), "");
        assert_eq!(result_error("not json", "Tabular"), "");
        let _ = fixture;
    }

    #[test]
    fn remote_loop_matches_python_baseline() {
        let fixture = fixture_dir();
        let records = parse_fasta_text(&fs::read_to_string(fixture.join("query.fa")).unwrap());
        let work = work_dir("baseline");
        let out_path = work.join("remote.out");
        let mut transport = FakeHttp::new(vec![
            Ok("RID = TEST1".to_string()),
            Ok("Status=READY".to_string()),
            Ok("<?xml version=\"1.0\"?><BlastOutput></BlastOutput>".to_string()),
            Err("boom".to_string()),
            Err("boom".to_string()),
            Err("boom".to_string()),
            Err("boom".to_string()),
            Err("boom".to_string()),
        ]);
        let mut logs = Vec::new();
        let mut should_stop = || false;
        let stats = remote_blast_with_http(
            &mut transport,
            &records,
            &out_path,
            "blastn",
            "nt",
            "0.00001",
            "500",
            "10",
            "250",
            "XML",
            5,
            &mut |message| logs.push(message.to_string()),
            &mut should_stop,
        )
        .unwrap();
        assert_eq!(stats.records, 2);
        assert_eq!(stats.succeeded, 1);
        assert_eq!(stats.failed, 1);
        assert_eq!(stats.program, "blastn");
        assert_eq!(stats.database, "nt");
        assert_eq!(stats.out_fmt, "XML2");
        assert!(!stats.cancelled);
        assert_eq!(
            transport.requests,
            vec![
                fs::read_to_string(fixture.join("send_url.txt"))
                    .unwrap()
                    .trim()
                    .to_string(),
                fs::read_to_string(fixture.join("check_url.txt"))
                    .unwrap()
                    .trim()
                    .to_string(),
                fs::read_to_string(fixture.join("fetch_url.txt"))
                    .unwrap()
                    .trim()
                    .to_string(),
                send_url(
                    "query2",
                    "TTTTGGGGCCCCAAAA",
                    "blastn",
                    "nt",
                    "0.00001",
                    "500",
                    "10",
                    "250"
                ),
                send_url(
                    "query2",
                    "TTTTGGGGCCCCAAAA",
                    "blastn",
                    "nt",
                    "0.00001",
                    "500",
                    "10",
                    "250"
                ),
                send_url(
                    "query2",
                    "TTTTGGGGCCCCAAAA",
                    "blastn",
                    "nt",
                    "0.00001",
                    "500",
                    "10",
                    "250"
                ),
                send_url(
                    "query2",
                    "TTTTGGGGCCCCAAAA",
                    "blastn",
                    "nt",
                    "0.00001",
                    "500",
                    "10",
                    "250"
                ),
                send_url(
                    "query2",
                    "TTTTGGGGCCCCAAAA",
                    "blastn",
                    "nt",
                    "0.00001",
                    "500",
                    "10",
                    "250"
                ),
            ]
        );
        assert_eq!(transport.sleeps, vec![2, 2, 2, 2, 2]);
        let expected_logs = fs::read_to_string(fixture.join("remote_blast_logs.txt")).unwrap();
        assert_eq!(format!("{}\n", logs.join("\n")), expected_logs);
        assert_eq!(
            fs::read_to_string(&out_path).unwrap(),
            fs::read_to_string(fixture.join("remote_blast_output.txt")).unwrap()
        );
        assert_eq!(
            fs::read_to_string(out_path.with_extension("out.log")).unwrap(),
            fs::read_to_string(fixture.join("remote_blast_expected_log.txt")).unwrap()
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn status_failure_download_error_and_cancellation_are_reported() {
        let records = vec![RemoteBlastRecord {
            id: "query1".to_string(),
            sequence: "ACGTACGTACGT".to_string(),
        }];
        let fixture = fixture_dir();
        // FAILED search status.
        let work = work_dir("status");
        let out_path = work.join("status.out");
        let mut transport = FakeHttp::new(vec![
            Ok("RID = TEST1".to_string()),
            Ok("Status=FAILED".to_string()),
        ]);
        let mut logs = Vec::new();
        let mut should_stop = || false;
        let stats = remote_blast_with_http(
            &mut transport,
            &records,
            &out_path,
            "blastn",
            "nt",
            "1e-5",
            "500",
            "10",
            "250",
            "XML",
            2,
            &mut |message| logs.push(message.to_string()),
            &mut should_stop,
        )
        .unwrap();
        assert_eq!(stats.failed, 1);
        assert!(logs.contains(&"[RemoteBlast] Search status FAILED for query1".to_string()));
        assert!(logs.contains(
            &"[RemoteBlast] Warning, Blast Failed for query1: search status FAILED".to_string()
        ));
        assert_eq!(
            fs::read_to_string(work.join("status.out.log")).unwrap(),
            "Warning, Blast Failed for query1: search status FAILED\n"
        );
        let _ = fs::remove_dir_all(&work);

        // Download error: failed without a .log line.
        let work = work_dir("download");
        let out_path = work.join("download.out");
        let mut transport = FakeHttp::new(vec![
            Ok("RID = TEST1".to_string()),
            Ok("Status=READY".to_string()),
            Err("download boom".to_string()),
        ]);
        let mut logs = Vec::new();
        let mut should_stop = || false;
        let stats = remote_blast_with_http(
            &mut transport,
            &records,
            &out_path,
            "blastn",
            "nt",
            "1e-5",
            "500",
            "10",
            "250",
            "Tabular",
            2,
            &mut |message| logs.push(message.to_string()),
            &mut should_stop,
        )
        .unwrap();
        assert_eq!(stats.failed, 1);
        assert!(logs.contains(&"[RemoteBlast] Download error: download boom".to_string()));
        assert_eq!(
            fs::read_to_string(work.join("download.out.log")).unwrap(),
            ""
        );
        let _ = fs::remove_dir_all(&work);

        // Immediate cancellation.
        let work = work_dir("cancel");
        let out_path = work.join("cancel.out");
        let mut transport = FakeHttp::new(vec![]);
        let mut logs = Vec::new();
        let mut should_stop = || true;
        let stats = remote_blast_with_http(
            &mut transport,
            &records,
            &out_path,
            "blastn",
            "nt",
            "1e-5",
            "500",
            "10",
            "250",
            "Tabular",
            2,
            &mut |message| logs.push(message.to_string()),
            &mut should_stop,
        )
        .unwrap();
        assert!(stats.cancelled);
        assert_eq!(stats.succeeded, 0);
        assert_eq!(stats.failed, 0);
        assert!(transport.requests.is_empty());
        assert_eq!(
            logs,
            vec![
                "[RemoteBlast] Stopped by user.".to_string(),
                "[RemoteBlast] Finished: 0 result(s), 0 failure(s).".to_string()
            ]
        );
        let _ = fs::remove_dir_all(&work);
        let _ = fixture;
    }
}
