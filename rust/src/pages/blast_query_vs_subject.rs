use std::cell::RefCell;
use std::ffi::OsString;
use std::fs;
use std::path::{Path, PathBuf};
use std::rc::Rc;
use std::sync::Mutex;
use std::sync::atomic::{AtomicU64, Ordering};

use gtk::gio;
use gtk::glib;
use gtk::prelude::*;
use losat::api::{Inputs, Program, Role, read_fasta, run_collect, run_makeblastdb, validate};

use super::RunState;
use super::blast_defaults::{
    RESULT_PREVIEW_LINES, apply_blast_defaults, blast_program_for_types, detect_fasta_type_default,
    detect_sequence_file_type_default, detect_sequence_text_type_default, evalue_text,
    fasta_from_text, fastq_to_fasta, head_lines, max_threads, sequence_file_format,
};
use super::blast_xml;

const TOOL_LABEL: &str = "BlastQueryVsSubject";
const BLAST_FASTA_SUFFIXES: [&str; 6] = [".fasta", ".fa", ".faa", ".fna", ".ffn", ".frn"];

static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);
static BLASTDB_LOCK: Mutex<()> = Mutex::new(());

struct TempWorkspace {
    path: PathBuf,
}

impl TempWorkspace {
    fn new() -> Result<Self, String> {
        let mut last_error = None;
        for _ in 0..100 {
            let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
            let path =
                std::env::temp_dir().join(format!("gntools-blast-{}-{}", std::process::id(), id));
            match fs::create_dir(&path) {
                Ok(()) => return Ok(Self { path }),
                Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {
                    last_error = Some(error);
                }
                Err(error) => return Err(error.to_string()),
            }
        }
        Err(last_error
            .map(|error| error.to_string())
            .unwrap_or_else(|| "could not create a temporary directory".to_string()))
    }

    fn path(&self) -> &Path {
        &self.path
    }

    fn join(&self, name: &str) -> PathBuf {
        self.path.join(name)
    }
}

impl Drop for TempWorkspace {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.path);
    }
}

struct BlastdbGuard {
    previous: Option<OsString>,
}

impl BlastdbGuard {
    fn new(path: &Path) -> Self {
        let previous = std::env::var_os("BLASTDB");
        unsafe {
            std::env::set_var("BLASTDB", path);
        }
        Self { previous }
    }
}

impl Drop for BlastdbGuard {
    fn drop(&mut self) {
        unsafe {
            match &self.previous {
                Some(value) => std::env::set_var("BLASTDB", value),
                None => std::env::remove_var("BLASTDB"),
            }
        }
    }
}

#[derive(Debug)]
struct SearchResult {
    blast_type: String,
    selected_formats: Vec<String>,
    output_paths: Vec<(String, PathBuf)>,
    primary_output: PathBuf,
    queries: usize,
    hits: usize,
    exit_code: i32,
}

#[derive(Default)]
struct OutputState {
    auto_base: String,
    updating: bool,
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("BLAST Query vs Subject page is missing widget #{name}"))
}

fn view_text(view: &gtk::TextView) -> String {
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

fn source_info(
    notebook: &gtk::Notebook,
    entry: &gtk::Entry,
    view: &gtk::TextView,
) -> (String, String, String) {
    if notebook.current_page() == Some(1) {
        let text = view_text(view);
        if text.trim().is_empty() {
            return ("Unknown".to_string(), "—".to_string(), "Paste".to_string());
        }
        let sequence_type = detect_sequence_text_type_default(&text);
        let label = if text.trim_start().starts_with('@') {
            format!("{sequence_type} (FastQ)")
        } else {
            sequence_type.clone()
        };
        return (sequence_type, label, "Paste".to_string());
    }
    let path_text = entry.text().trim().to_string();
    if path_text.is_empty() || !Path::new(&path_text).is_file() {
        return ("Unknown".to_string(), "—".to_string(), "File".to_string());
    }
    let file_type = detect_sequence_file_type_default(Path::new(&path_text));
    let label = if sequence_file_format(Path::new(&path_text)) == "FastQ" {
        format!("{file_type} (FastQ)")
    } else {
        file_type.clone()
    };
    (file_type, label, "File".to_string())
}

#[allow(clippy::too_many_arguments)]
fn refresh_detection(
    query_notebook: &gtk::Notebook,
    query_entry: &gtk::Entry,
    query_view: &gtk::TextView,
    subject_notebook: &gtk::Notebook,
    subject_entry: &gtk::Entry,
    subject_view: &gtk::TextView,
    query_type_label: &gtk::Label,
    subject_type_label: &gtk::Label,
    mode_hint_label: &gtk::Label,
    mode_warning_label: &gtk::Label,
    program_label: &gtk::Label,
    run_button: &gtk::Button,
) {
    let (query_type, query_label, query_mode) =
        source_info(query_notebook, query_entry, query_view);
    let (subject_type, subject_label, subject_mode) =
        source_info(subject_notebook, subject_entry, subject_view);
    query_type_label.set_text(&format!("Detected type: {query_label}"));
    subject_type_label.set_text(&format!("Detected type: {subject_label}"));
    if query_type == "Unknown" || subject_type == "Unknown" {
        mode_hint_label.set_text(
            "Select a query and a subject (file or paste) to auto-detect their types and choose the BLAST program.",
        );
        mode_warning_label.set_visible(false);
        program_label.set_text("Auto");
        run_button.set_sensitive(true);
        return;
    }
    let warning = if query_type == "Mixed" || subject_type == "Mixed" {
        "Mixed protein/nucleotide sequences detected; split them into separate inputs."
    } else {
        ""
    };
    let program = blast_program_for_types(&query_type, &subject_type);
    if !warning.is_empty() || program.is_none() {
        mode_hint_label.set_text(&format!("Query: {query_type} · Subject: {subject_type}"));
        mode_warning_label.set_text(if !warning.is_empty() {
            warning
        } else {
            "No supported program matches these types."
        });
        mode_warning_label.set_visible(true);
        program_label.set_text("Auto");
        run_button.set_sensitive(false);
        return;
    }
    let program = program.unwrap();
    let explanation = match program {
        "blastp" => "Direct protein–protein comparison",
        "blastn" => "Direct nucleotide–nucleotide comparison",
        "tblastn" => "Protein query vs translated DNA database",
        "blastx" => "Translated DNA query vs protein database",
        _ => program,
    };
    mode_hint_label.set_text(&format!(
        "Query: {query_type} ({query_mode}) · Subject: {subject_type} ({subject_mode}) → {program} ({explanation})"
    ));
    program_label.set_text(&format!("Auto ({program})"));
    mode_warning_label.set_visible(false);
    run_button.set_sensitive(true);
}

fn selected_formats(
    tabular: &gtk::CheckButton,
    xml: &gtk::CheckButton,
    json: &gtk::CheckButton,
    fasta: &gtk::CheckButton,
) -> Vec<String> {
    let mut formats = Vec::new();
    if tabular.is_active() {
        formats.push("tabular".to_string());
    }
    if xml.is_active() {
        formats.push("xml".to_string());
    }
    if json.is_active() {
        formats.push("json".to_string());
    }
    if fasta.is_active() {
        formats.push("fasta".to_string());
    }
    formats
}

fn python_split_ext(text: &str) -> (String, String) {
    let separator = text.rfind('/').map(|index| index + 1).unwrap_or(0);
    let base = &text[separator..];
    if let Some(dot) = base.rfind('.') {
        if dot > 0 {
            let split = separator + dot;
            return (text[..split].to_string(), text[split..].to_string());
        }
    }
    (text.to_string(), String::new())
}

fn basename_python(text: &str) -> String {
    text.rsplit('/').next().unwrap_or("").to_string()
}

fn cwd_string() -> String {
    std::env::current_dir()
        .map(|path| path.to_string_lossy().into_owned())
        .unwrap_or_else(|_| ".".to_string())
}

fn expand_tilde(text: &str) -> String {
    if text == "~" {
        return std::env::var("HOME").unwrap_or_else(|_| text.to_string());
    }
    if let Some(rest) = text.strip_prefix("~/") {
        if let Ok(home) = std::env::var("HOME") {
            return Path::new(&home).join(rest).to_string_lossy().into_owned();
        }
    }
    text.to_string()
}

fn absolute_path(text: &str) -> String {
    if text.is_empty() {
        return cwd_string();
    }
    match std::path::absolute(text) {
        Ok(path) => path.to_string_lossy().into_owned(),
        Err(_) => text.to_string(),
    }
}

fn output_query_info(
    notebook: &gtk::Notebook,
    entry: &gtk::Entry,
    view: &gtk::TextView,
) -> (Option<String>, String) {
    if notebook.current_page() == Some(1) {
        if view_text(view).trim().is_empty() {
            return (None, "query".to_string());
        }
        return (Some(cwd_string()), "query".to_string());
    }
    let query_file = entry.text().trim().to_string();
    if query_file.is_empty() {
        return (None, "query".to_string());
    }
    let absolute = absolute_path(&query_file);
    let directory = Path::new(&absolute)
        .parent()
        .map(|parent| parent.to_string_lossy().into_owned())
        .filter(|parent| !parent.is_empty())
        .unwrap_or_else(cwd_string);
    let basename = basename_python(&absolute);
    let stem = python_split_ext(&basename).0;
    let stem = if stem.is_empty() {
        "query".to_string()
    } else {
        stem
    };
    (Some(directory), stem)
}

fn subject_stem(notebook: &gtk::Notebook, entry: &gtk::Entry) -> String {
    if notebook.current_page() == Some(1) {
        return "subject".to_string();
    }
    let subject_file = entry.text().trim().to_string();
    let basename = basename_python(&subject_file);
    let stem = python_split_ext(&basename).0;
    if stem.is_empty() {
        "subject".to_string()
    } else {
        stem
    }
}

fn default_output_base(
    query_notebook: &gtk::Notebook,
    query_entry: &gtk::Entry,
    query_view: &gtk::TextView,
    subject_notebook: &gtk::Notebook,
    subject_entry: &gtk::Entry,
) -> String {
    let (directory, query_stem) = output_query_info(query_notebook, query_entry, query_view);
    let Some(directory) = directory else {
        return String::new();
    };
    let subject_stem = subject_stem(subject_notebook, subject_entry);
    Path::new(&directory)
        .join(format!("{query_stem}_blast_{subject_stem}"))
        .to_string_lossy()
        .into_owned()
}

fn blast_supported_suffix(extension: &str) -> Option<&'static str> {
    let lower = extension.to_lowercase();
    match lower.as_str() {
        ".tsv" => Some("tabular"),
        ".xml" => Some("xml"),
        ".json" => Some("json"),
        value if BLAST_FASTA_SUFFIXES.contains(&value) => Some("fasta"),
        _ => None,
    }
}

fn is_fasta_suffix(extension: &str) -> bool {
    BLAST_FASTA_SUFFIXES.contains(&extension.to_lowercase().as_str())
}

fn split_output_text(text: &str, auto_base: &str) -> (String, String, String) {
    let text = text.trim();
    if text.is_empty() {
        return (String::new(), String::new(), "empty".to_string());
    }
    if text == auto_base {
        return (text.to_string(), String::new(), "none".to_string());
    }
    let expanded = expand_tilde(text);
    if Path::new(&expanded).is_dir() {
        return (expanded, String::new(), "directory".to_string());
    }
    let (base, extension) = python_split_ext(text);
    if !extension.is_empty() {
        if let Some(kind) = blast_supported_suffix(&extension) {
            return (base, extension, kind.to_string());
        }
        return (text.to_string(), extension, "unsupported".to_string());
    }
    (text.to_string(), String::new(), "none".to_string())
}

fn output_suffixes(
    selected: &[String],
    typed_suffix: &str,
    typed_kind: Option<&str>,
) -> Vec<(String, String)> {
    let mut suffixes = Vec::new();
    for kind in selected {
        let suffix = match kind.as_str() {
            "tabular" => ".tsv".to_string(),
            "xml" => ".xml".to_string(),
            "json" => ".json".to_string(),
            "fasta" => {
                if typed_kind == Some("fasta") && is_fasta_suffix(typed_suffix) {
                    typed_suffix.to_string()
                } else {
                    ".fasta".to_string()
                }
            }
            _ => continue,
        };
        suffixes.push((kind.clone(), suffix));
    }
    suffixes
}

fn update_suffix_preview(
    label: &gtk::Label,
    output_entry: &gtk::Entry,
    state: &Rc<RefCell<OutputState>>,
    selected: &[String],
) {
    let auto_base = state.borrow().auto_base.clone();
    let (_, typed_suffix, typed_state) =
        split_output_text(&output_entry.text().to_string(), &auto_base);
    let typed_kind = if matches!(typed_state.as_str(), "tabular" | "xml" | "json" | "fasta") {
        Some(typed_state.as_str())
    } else {
        None
    };
    let suffixes = output_suffixes(selected, &typed_suffix, typed_kind);
    let mut text = suffixes
        .iter()
        .map(|(_, suffix)| suffix.as_str())
        .collect::<Vec<_>>()
        .join(" ");
    if text.is_empty() {
        text = "(no output selected)".to_string();
    }
    let color = if !typed_suffix.is_empty()
        && matches!(typed_state.as_str(), "tabular" | "xml" | "json" | "fasta")
    {
        "#26a269"
    } else if !typed_suffix.is_empty() && typed_state == "unsupported" {
        "#c01c28"
    } else {
        "#3584e4"
    };
    label.set_markup(&format!(
        "<span foreground=\"{color}\">{}</span>",
        glib::markup_escape_text(&text)
    ));
}

fn update_output_default(
    state: &Rc<RefCell<OutputState>>,
    output_entry: &gtk::Entry,
    query_notebook: &gtk::Notebook,
    query_entry: &gtk::Entry,
    query_view: &gtk::TextView,
    subject_notebook: &gtk::Notebook,
    subject_entry: &gtk::Entry,
) {
    if state.borrow().updating {
        return;
    }
    let default_base = default_output_base(
        query_notebook,
        query_entry,
        query_view,
        subject_notebook,
        subject_entry,
    );
    if default_base.is_empty() {
        return;
    }
    let current = output_entry.text().trim().to_string();
    let auto_base = state.borrow().auto_base.clone();
    if current.is_empty() || current == auto_base {
        state.borrow_mut().updating = true;
        output_entry.set_text(&default_base);
        state.borrow_mut().updating = false;
        state.borrow_mut().auto_base = default_base;
    }
}

fn materialize_source(
    notebook: &gtk::Notebook,
    entry: &gtk::Entry,
    view: &gtk::TextView,
    default_id: &str,
    workspace: &TempWorkspace,
) -> Result<(PathBuf, String), String> {
    if notebook.current_page() == Some(1) {
        let text = view_text(view).trim().to_string();
        if text.is_empty() {
            return Err(format!("{default_id} input is empty"));
        }
        let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
        let fasta_path = workspace.join(&format!(
            "gntools_{}_{}.fasta",
            default_id.to_lowercase(),
            id
        ));
        if text.starts_with('@') {
            let fastq_path =
                workspace.join(&format!("gntools_{}_{}.fq", default_id.to_lowercase(), id));
            fs::write(&fastq_path, format!("{text}\n")).map_err(|error| error.to_string())?;
            fastq_to_fasta(&fastq_path, &fasta_path)?;
            let _ = fs::remove_file(&fastq_path);
        } else {
            fs::write(&fasta_path, fasta_from_text(&text, default_id))
                .map_err(|error| error.to_string())?;
        }
        return Ok((fasta_path, "Paste".to_string()));
    }
    let path_text = entry.text().trim().to_string();
    if path_text.is_empty() || !Path::new(&path_text).is_file() {
        return Err(format!(
            "{default_id} file not found: {}",
            if path_text.is_empty() {
                "(not set)"
            } else {
                &path_text
            }
        ));
    }
    let path = PathBuf::from(&path_text);
    if sequence_file_format(&path) == "FastQ" {
        let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
        let fasta_path = workspace.join(&format!(
            "gntools_{}_{}.fasta",
            default_id.to_lowercase(),
            id
        ));
        fastq_to_fasta(&path, &fasta_path)?;
        return Ok((fasta_path, format!("FastQ: {path_text}")));
    }
    Ok((path, path_text))
}

fn losat_program(blast_type: &str) -> Option<Program> {
    match blast_type {
        "blastn" => Some(Program::Blastn),
        "blastp" => Some(Program::Blastp),
        "blastx" => Some(Program::Blastx),
        "tblastn" => Some(Program::Tblastn),
        _ => None,
    }
}

fn blastdb_type(program: Program) -> &'static str {
    match program {
        Program::Blastn | Program::Tblastn => "nucl",
        _ => "prot",
    }
}

fn execute_blast(
    query_path: &Path,
    subject_path: &Path,
    blast_type: &str,
    evalue: &str,
    num_hits: &str,
    threads: usize,
    selected_formats: &[String],
    output_paths: &[(String, PathBuf)],
    workspace: &TempWorkspace,
    log: &mut dyn FnMut(&str),
) -> Result<SearchResult, String> {
    let Some(program) = losat_program(blast_type) else {
        return Err(format!(
            "unsupported sequence type combination: {blast_type}"
        ));
    };
    let subject_name = subject_path
        .file_name()
        .and_then(|name| name.to_str())
        .filter(|name| !name.is_empty())
        .unwrap_or("subject")
        .to_string();
    let db_name = format!("{subject_name}.TBtoolsDB");
    let db_path = workspace.join(&db_name);
    let db_path_text = db_path.to_string_lossy().into_owned();
    let subject_path_text = subject_path.to_string_lossy().into_owned();
    let mut stdout = Vec::new();
    let mut stderr = Vec::new();
    let makeblastdb_args = [
        "-blastdb_version",
        "4",
        "-in",
        subject_path_text.as_str(),
        "-input_type",
        "fasta",
        "-dbtype",
        blastdb_type(program),
        "-out",
        db_path_text.as_str(),
    ];
    run_makeblastdb(
        &makeblastdb_args,
        &mut std::io::empty(),
        &mut stdout,
        &mut stderr,
    )
    .map_err(|error| error.to_string())?;
    let stdout_text = String::from_utf8_lossy(&stdout);
    let stderr_text = String::from_utf8_lossy(&stderr);
    for line in stdout_text.lines().chain(stderr_text.lines()) {
        if !line.trim().is_empty() {
            log(&format!("[BLAST] {line}"));
        }
    }

    let query_bytes = fs::read(query_path).map_err(|error| error.to_string())?;
    let query =
        read_fasta(program, Role::Query, &query_bytes).map_err(|error| error.to_string())?;
    let threads_text = threads.to_string();
    let mut search_args = vec![
        "-num_threads".to_string(),
        threads_text,
        "-evalue".to_string(),
        evalue.to_string(),
    ];
    if !num_hits.is_empty() {
        search_args.push("-max_target_seqs".to_string());
        search_args.push(num_hits.to_string());
    }
    let search_arg_refs: Vec<&str> = search_args.iter().map(String::as_str).collect();
    let search = validate(program, &search_arg_refs).map_err(|error| error.to_string())?;

    let _lock = BLASTDB_LOCK
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    let _blastdb = BlastdbGuard::new(workspace.path());
    let outcome = run_collect(&search, Inputs::database(&query, &db_name), &["5"])
        .map_err(|error| error.to_string())?;
    let diagnostics = String::from_utf8_lossy(&outcome.diagnostics);
    for line in diagnostics.lines() {
        if !line.trim().is_empty() {
            log(&format!("[BLAST] {line}"));
        }
    }
    let report = outcome
        .reports
        .first()
        .ok_or_else(|| "LOSAT returned no XML report".to_string())?;
    let xml_bytes = &report.bytes;
    let xml = blast_xml::parse(xml_bytes)?;
    let (queries, hits) = xml.counts();

    if let Some((_, path)) = output_paths.iter().find(|(kind, _)| kind == "xml") {
        fs::write(path, xml_bytes).map_err(|error| error.to_string())?;
    }
    if let Some((_, path)) = output_paths.iter().find(|(kind, _)| kind == "tabular") {
        let (table, rows) = xml.blast_table()?;
        fs::write(path, table.as_bytes()).map_err(|error| error.to_string())?;
        log(&format!(
            "[BlastXML] blast table written to {} ({rows} row{})",
            path.display(),
            if rows == 1 { "" } else { "s" }
        ));
    }
    if let Some((_, path)) = output_paths.iter().find(|(kind, _)| kind == "json") {
        let json = xml.json()?;
        fs::write(path, json.as_bytes()).map_err(|error| error.to_string())?;
        log(&format!(
            "[BlastXML] JSON result written to {}",
            path.display()
        ));
    }
    if let Some((_, path)) = output_paths.iter().find(|(kind, _)| kind == "fasta") {
        fs::copy(subject_path, path).map_err(|error| error.to_string())?;
        log(&format!(
            "[{TOOL_LABEL}] Subject FASTA written: {}",
            path.display()
        ));
    }
    let primary_output = ["tabular", "xml", "json", "fasta"]
        .iter()
        .find_map(|kind| {
            output_paths
                .iter()
                .find(|(candidate, _)| candidate == kind)
                .map(|(_, path)| path.clone())
        })
        .ok_or_else(|| "no BLAST output path was selected".to_string())?;
    Ok(SearchResult {
        blast_type: blast_type.to_string(),
        selected_formats: selected_formats.to_vec(),
        output_paths: output_paths.to_vec(),
        primary_output,
        queries,
        hits,
        exit_code: 0,
    })
}

fn build_result_text(stats: &SearchResult, query_source: &str, subject_source: &str) -> String {
    let mut lines = vec![
        "# BLAST Query vs Subject".to_string(),
        "Status: SUCCESS".to_string(),
        format!("Program: {}", stats.blast_type),
        format!("Output formats: {}", stats.selected_formats.join(", ")),
        format!("Query: {query_source}"),
        format!("Subject: {subject_source}"),
    ];
    for (kind, path) in &stats.output_paths {
        lines.push(format!("Output {kind}: {}", path.display()));
    }
    lines.push(format!("Query sequences: {}", stats.queries));
    lines.push(format!("Hits: {}", stats.hits));
    lines.push(format!("BLAST exit code: {}", stats.exit_code));
    lines.push(String::new());
    lines.push("Result preview (first 500 lines):".to_string());
    lines.push(head_lines(&stats.primary_output, RESULT_PREVIEW_LINES));
    format!("{}\n", lines.join("\n"))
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

fn attach_file_drop(entry: &gtk::Entry) {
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

#[allow(deprecated)]
pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let query_notebook = widget::<gtk::Notebook>(builder, "query_notebook")?;
    let query_entry = widget::<gtk::Entry>(builder, "query_fasta_entry")?;
    let query_button = widget::<gtk::Button>(builder, "query_fasta_btn")?;
    let query_view = widget::<gtk::TextView>(builder, "query_set_textview")?;
    let subject_notebook = widget::<gtk::Notebook>(builder, "subject_notebook")?;
    let subject_entry = widget::<gtk::Entry>(builder, "subject_fasta_entry")?;
    let subject_button = widget::<gtk::Button>(builder, "subject_fasta_btn")?;
    let subject_view = widget::<gtk::TextView>(builder, "subject_set_textview")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_blast_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_blast_btn")?;
    let output_suffix_label = widget::<gtk::Label>(builder, "output_suffix_label")?;
    let query_type_label = widget::<gtk::Label>(builder, "query_type_label")?;
    let subject_type_label = widget::<gtk::Label>(builder, "subject_type_label")?;
    let program_label = widget::<gtk::Label>(builder, "blast_program_label")?;
    let mode_hint_label = widget::<gtk::Label>(builder, "mode_hint_label")?;
    let mode_warning_label = widget::<gtk::Label>(builder, "mode_warning_label")?;
    let evalue_entry = widget::<gtk::Entry>(builder, "evalue_entry")?;
    let hits_entry = widget::<gtk::Entry>(builder, "num_hits_entry")?;
    let alignments_entry = widget::<gtk::Entry>(builder, "num_alignments_entry")?;
    let tabular_check = widget::<gtk::CheckButton>(builder, "outfmt_tabular_check")?;
    let xml_check = widget::<gtk::CheckButton>(builder, "outfmt_xml_check")?;
    let json_check = widget::<gtk::CheckButton>(builder, "outfmt_json_check")?;
    let fasta_check = widget::<gtk::CheckButton>(builder, "fasta_extract_check")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(
        &query_button,
        &query_entry,
        window,
        false,
        "Select Query FASTA/FastQ File",
    );
    bind_file_chooser(
        &subject_button,
        &subject_entry,
        window,
        false,
        "Select Subject FASTA/FastQ File",
    );
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        true,
        "Save BLAST Result",
    );
    attach_file_drop(&query_entry);
    attach_file_drop(&subject_entry);
    attach_file_drop(&output_entry);
    apply_blast_defaults(
        Some(&evalue_entry),
        Some(&hits_entry),
        Some(&alignments_entry),
    );

    let state = Rc::new(RefCell::new(OutputState::default()));
    let refresh_detection_ui: Rc<dyn Fn()> = {
        let query_notebook = query_notebook.clone();
        let query_entry = query_entry.clone();
        let query_view = query_view.clone();
        let subject_notebook = subject_notebook.clone();
        let subject_entry = subject_entry.clone();
        let subject_view = subject_view.clone();
        let query_type_label = query_type_label.clone();
        let subject_type_label = subject_type_label.clone();
        let mode_hint_label = mode_hint_label.clone();
        let mode_warning_label = mode_warning_label.clone();
        let program_label = program_label.clone();
        let run_button = run_button.clone();
        Rc::new(move || {
            refresh_detection(
                &query_notebook,
                &query_entry,
                &query_view,
                &subject_notebook,
                &subject_entry,
                &subject_view,
                &query_type_label,
                &subject_type_label,
                &mode_hint_label,
                &mode_warning_label,
                &program_label,
                &run_button,
            );
        })
    };
    let update_suffix_ui: Rc<dyn Fn()> = {
        let output_suffix_label = output_suffix_label.clone();
        let output_entry = output_entry.clone();
        let state = state.clone();
        let tabular_check = tabular_check.clone();
        let xml_check = xml_check.clone();
        let json_check = json_check.clone();
        let fasta_check = fasta_check.clone();
        Rc::new(move || {
            let selected = selected_formats(&tabular_check, &xml_check, &json_check, &fasta_check);
            update_suffix_preview(&output_suffix_label, &output_entry, &state, &selected);
        })
    };
    let update_output_ui: Rc<dyn Fn()> = {
        let state = state.clone();
        let output_entry = output_entry.clone();
        let query_notebook = query_notebook.clone();
        let query_entry = query_entry.clone();
        let query_view = query_view.clone();
        let subject_notebook = subject_notebook.clone();
        let subject_entry = subject_entry.clone();
        let update_suffix_ui = update_suffix_ui.clone();
        Rc::new(move || {
            update_output_default(
                &state,
                &output_entry,
                &query_notebook,
                &query_entry,
                &query_view,
                &subject_notebook,
                &subject_entry,
            );
            update_suffix_ui();
        })
    };
    let refresh_all_ui: Rc<dyn Fn()> = {
        let refresh_detection_ui = refresh_detection_ui.clone();
        let update_output_ui = update_output_ui.clone();
        Rc::new(move || {
            refresh_detection_ui();
            update_output_ui();
        })
    };

    {
        let state = state.clone();
        let update_suffix_ui = update_suffix_ui.clone();
        output_entry.connect_changed(move |_| {
            if state.borrow().updating {
                return;
            }
            state.borrow_mut().auto_base.clear();
            update_suffix_ui();
        });
    }
    for check in [&tabular_check, &xml_check, &json_check, &fasta_check] {
        let update_suffix_ui = update_suffix_ui.clone();
        check.connect_toggled(move |_| update_suffix_ui());
    }
    for notebook in [&query_notebook, &subject_notebook] {
        let refresh_all_ui = refresh_all_ui.clone();
        notebook.connect_switch_page(move |_, _, _| refresh_all_ui());
    }
    for entry in [&query_entry, &subject_entry] {
        let refresh_all_ui = refresh_all_ui.clone();
        entry.connect_changed(move |_| refresh_all_ui());
    }
    for view in [&query_view, &subject_view] {
        let refresh_all_ui = refresh_all_ui.clone();
        view.buffer().connect_changed(move |_| refresh_all_ui());
    }
    refresh_all_ui();

    let run_state = RunState::new(run_button.clone(), progress_bar.clone());
    let refresh_for_run = refresh_detection_ui.clone();
    run_button.connect_clicked(move |_| {
        refresh_for_run();
        if mode_warning_label.is_visible() {
            append_log(
                &log_view,
                &format!(
                    "[{TOOL_LABEL}] Error: {}",
                    mode_warning_label.text()
                ),
            );
            return;
        }
        let workspace = match TempWorkspace::new() {
            Ok(workspace) => workspace,
            Err(error) => {
                append_log(&log_view, &format!("[{TOOL_LABEL}] Error: {error}"));
                return;
            }
        };
        let (query_path, query_source) = match materialize_source(
            &query_notebook,
            &query_entry,
            &query_view,
            "Query",
            &workspace,
        ) {
            Ok(value) => value,
            Err(error) => {
                append_log(&log_view, &format!("[{TOOL_LABEL}] Error: {error}"));
                return;
            }
        };
        let (subject_path, subject_source) = match materialize_source(
            &subject_notebook,
            &subject_entry,
            &subject_view,
            "Subject",
            &workspace,
        ) {
            Ok(value) => value,
            Err(error) => {
                append_log(&log_view, &format!("[{TOOL_LABEL}] Error: {error}"));
                return;
            }
        };
        let query_type = detect_fasta_type_default(&query_path);
        let subject_type = detect_fasta_type_default(&subject_path);
        let Some(blast_type) = blast_program_for_types(&query_type, &subject_type) else {
            append_log(
                &log_view,
                &format!("[{TOOL_LABEL}] Error: unsupported sequence type combination"),
            );
            return;
        };
        let selected = selected_formats(
            &tabular_check,
            &xml_check,
            &json_check,
            &fasta_check,
        );
        if selected.is_empty() {
            append_log(
                &log_view,
                &format!(
                    "[{TOOL_LABEL}] Error: select at least one output format (Tabular, XML, JSON or Fasta extract)."
                ),
            );
            return;
        }
        let auto_base = state.borrow().auto_base.clone();
        let (typed_base, typed_suffix, typed_state) =
            split_output_text(&output_entry.text().to_string(), &auto_base);
        let default_base = default_output_base(
            &query_notebook,
            &query_entry,
            &query_view,
            &subject_notebook,
            &subject_entry,
        );
        let base_path = if typed_base.is_empty() {
            default_base
        } else if typed_state == "directory" {
            let name = basename_python(&default_base);
            Path::new(&typed_base)
                .join(name)
                .to_string_lossy()
                .into_owned()
        } else {
            typed_base
        };
        let base_path = absolute_path(&expand_tilde(&base_path));
        let typed_kind = if matches!(
            typed_state.as_str(),
            "tabular" | "xml" | "json" | "fasta"
        ) {
            Some(typed_state.as_str())
        } else {
            None
        };
        let output_paths: Vec<(String, PathBuf)> =
            output_suffixes(&selected, &typed_suffix, typed_kind)
                .into_iter()
                .map(|(kind, suffix)| {
                    (
                        kind,
                        PathBuf::from(format!("{base_path}{suffix}")),
                    )
                })
                .collect();
        let output_list = output_paths
            .iter()
            .map(|(_, path)| path.display().to_string())
            .collect::<Vec<_>>()
            .join(", ");
        append_log(
            &log_view,
            &format!(
                "[{TOOL_LABEL}] Starting: {blast_type} query={query_source} subject={subject_source} -> {output_list}"
            ),
        );
        let evalue = evalue_text(&evalue_entry);
        let num_hits = hits_entry.text().trim().to_string();
        let threads = max_threads();
        let selected_for_worker = selected.clone();
        let output_paths_for_worker = output_paths.clone();
        let query_source_for_done = query_source.clone();
        let subject_source_for_done = subject_source.clone();
        let result_view_for_done = result_view.clone();
        let log_view_for_update = log_view.clone();
        let log_view_for_done = log_view.clone();
        run_state.run_with_logs(
            move |logs| {
                execute_blast(
                    &query_path,
                    &subject_path,
                    blast_type,
                    &evalue,
                    &num_hits,
                    threads,
                    &selected_for_worker,
                    &output_paths_for_worker,
                    &workspace,
                    &mut |message| {
                        let _ = logs.send(message.to_string());
                    },
                )
            },
            move |message| append_log(&log_view_for_update, &message),
            move |outcome| match outcome {
                Err(error) => {
                    append_log(
                        &log_view_for_done,
                        &format!("[{TOOL_LABEL}] Error: {error}"),
                    );
                    set_result(
                        &result_view_for_done,
                        &format!("# BLAST Query vs Subject\n\nError:\n{error}\n"),
                    );
                }
                Ok(stats) => {
                    append_log(
                        &log_view_for_done,
                        &format!(
                            "[{TOOL_LABEL}] SUCCESS: {} query sequence(s), {} hit(s), exit {}.",
                            stats.queries, stats.hits, stats.exit_code
                        ),
                    );
                    for (kind, path) in &stats.output_paths {
                        append_log(
                            &log_view_for_done,
                            &format!(
                                "[{TOOL_LABEL}] {} output: {}",
                                kind.to_uppercase(),
                                path.display()
                            ),
                        );
                    }
                    append_log(
                        &log_view_for_done,
                        &format!(
                            "[{TOOL_LABEL}] Output: {}",
                            stats.primary_output.display()
                        ),
                    );
                    set_result(
                        &result_view_for_done,
                        &build_result_text(
                            &stats,
                            &query_source_for_done,
                            &subject_source_for_done,
                        ),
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
    use std::sync::atomic::AtomicU64;

    static TEST_COUNTER: AtomicU64 = AtomicU64::new(0);

    fn fixture(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/blast_query_vs_subject")
            .join(name)
    }

    fn temp_dir(name: &str) -> PathBuf {
        let id = TEST_COUNTER.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "gntools-rs-blast-{}-{}-{}",
            std::process::id(),
            id,
            name
        ));
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn read(path: &Path) -> String {
        fs::read_to_string(path).unwrap()
    }

    #[test]
    fn losat_search_matches_python_tables_and_json() {
        for (label, query, subject, blast_type, expected_version) in [
            (
                "dna",
                "dna_query.fa",
                "dna_subject.fa",
                "blastn",
                "BLASTN 2.18.0+",
            ),
            (
                "prot",
                "prot_query.fa",
                "prot_subject.fa",
                "blastp",
                "BLASTP 2.18.0+",
            ),
        ] {
            let background = TempWorkspace::new().unwrap();
            let out_dir = temp_dir(label);
            let selected = vec!["tabular".to_string(), "xml".to_string(), "json".to_string()];
            let output_paths = vec![
                ("tabular".to_string(), out_dir.join("result.tsv")),
                ("xml".to_string(), out_dir.join("result.xml")),
                ("json".to_string(), out_dir.join("result.json")),
            ];
            let mut logs = Vec::new();
            let result = execute_blast(
                &fixture(query),
                &fixture(subject),
                blast_type,
                "1e-5",
                "500",
                2,
                &selected,
                &output_paths,
                &background,
                &mut |message| logs.push(message.to_string()),
            )
            .unwrap();
            assert_eq!(result.queries, 2);
            assert_eq!(result.hits, 2);
            assert_eq!(result.exit_code, 0);
            assert_eq!(
                read(&out_dir.join("result.tsv")),
                read(&fixture(&format!("{label}.tsv")))
            );
            let expected_json = read(&fixture(&format!("{label}.json"))).replace(
                &format!("\"version\": \"{expected_version}\""),
                &format!(
                    "\"version\": \"{} (LOSAT {})\"",
                    blast_type.to_uppercase(),
                    losat::api::VERSION
                ),
            );
            assert_eq!(
                read(&out_dir.join("result.json")),
                expected_json,
                "json mismatch for {label}"
            );
            assert!(logs.iter().any(|line| line.contains("blast table written")));
            assert!(logs.iter().any(|line| line.contains("JSON result written")));
            drop(background);
            let _ = fs::remove_dir_all(out_dir);
        }
    }
}
