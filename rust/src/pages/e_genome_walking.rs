use std::cmp::Ordering;
use std::collections::HashMap;
use std::ffi::OsString;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};

use gtk::gio;
use gtk::prelude::*;
use losat::api::{Inputs, Program, Role, read_fasta, run_collect, run_makeblastdb, validate};

use super::RunState;
use super::blast_defaults::{
    BLASTDB_LOCK, RESULT_PREVIEW_LINES, apply_blast_defaults, evalue_text, head_lines, max_threads,
};
use super::blast_reciprocal::default_output_prefix;

static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

#[derive(Debug, Clone)]
pub(crate) struct WalkingStep {
    pub step: i64,
    pub read: String,
    pub added: usize,
    pub bitscore: f64,
}

#[derive(Debug, Clone)]
pub(crate) struct GenomeWalkingResult {
    pub out_fasta: String,
    pub sequence: String,
    pub original_length: usize,
    pub final_length: usize,
    pub extension_length: usize,
    pub steps: Vec<WalkingStep>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum FastxKind {
    Fasta,
    Fastq,
}

struct Hit {
    read: String,
    pident: f64,
    length: i64,
    mismatch: i64,
    qend: i64,
    sstart: i64,
    send: i64,
    bitscore: f64,
}

struct Candidate {
    read: String,
    bitscore: f64,
    extension: String,
}

struct TempWorkspace {
    path: PathBuf,
}

impl TempWorkspace {
    fn new() -> Result<Self, String> {
        let mut last_error = None;
        for _ in 0..100 {
            let id = NEXT_TEMP_ID.fetch_add(1, AtomicOrdering::Relaxed);
            let path =
                std::env::temp_dir().join(format!("gntools-walk-{}-{}", std::process::id(), id));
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
            .unwrap_or_else(|| "could not create a temporary workspace".to_string()))
    }

    fn path(&self) -> &Path {
        &self.path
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

fn java_split_tab(line: &str) -> Vec<String> {
    let mut parts: Vec<String> = line.split('\t').map(str::to_string).collect();
    while parts.last().is_some_and(String::is_empty) {
        parts.pop();
    }
    parts
}

fn whitespace_token(text: &str) -> String {
    text.split_whitespace().next().unwrap_or("").to_string()
}

fn read_fastx_lines(path: &Path) -> Result<Vec<String>, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    Ok(text.lines().map(str::to_string).collect())
}

fn detect_fastx_kind(lines: &[String]) -> Option<FastxKind> {
    for line in lines {
        if line.trim().is_empty() {
            continue;
        }
        if line.starts_with('@') {
            return Some(FastxKind::Fastq);
        }
        if line.starts_with('>') {
            return Some(FastxKind::Fasta);
        }
        return None;
    }
    None
}

fn parse_read_records(lines: &[String]) -> HashMap<String, String> {
    let mut records = HashMap::new();
    if lines.first().is_some_and(|line| line.starts_with('@')) {
        let mut index = 0usize;
        while index + 3 < lines.len() {
            let header_field = lines[index]
                .char_indices()
                .nth(1)
                .map(|(position, _)| &lines[index][position..])
                .unwrap_or("");
            let header = if header_field.trim().is_empty() {
                String::new()
            } else {
                whitespace_token(header_field)
            };
            if !header.is_empty() {
                records.insert(header, lines[index + 1].trim().to_string());
            }
            index += 4;
        }
        return records;
    }

    let mut name: Option<String> = None;
    let mut chunks = String::new();
    for line in lines {
        if let Some(rest) = line.strip_prefix('>') {
            if let Some(previous) = name.take() {
                records.insert(previous, chunks.clone());
            }
            name = Some(if rest.trim().is_empty() {
                "Seq".to_string()
            } else {
                whitespace_token(rest)
            });
            chunks.clear();
        } else if name.is_some() && !line.is_empty() {
            chunks.push_str(line.trim());
        }
    }
    if let Some(previous) = name {
        records.insert(previous, chunks);
    }
    records
}

fn fastq_to_fasta(lines: &[String]) -> String {
    let mut output = String::new();
    let mut index = 0usize;
    while index < lines.len() {
        let header = lines[index].replacen('@', ">", 1);
        let sequence = lines.get(index + 1).map(String::as_str).unwrap_or("null");
        output.push_str(&header);
        output.push('\n');
        output.push_str(sequence);
        output.push('\n');
        index += 4;
    }
    output
}

fn db_base_name(reads_path: &Path) -> String {
    let name = reads_path
        .file_name()
        .map(|value| value.to_string_lossy().into_owned())
        .unwrap_or_default();
    let mut output = String::new();
    let mut in_whitespace = false;
    for character in name.chars() {
        if matches!(character, ' ' | '\t' | '\n' | '\u{0b}' | '\u{0c}' | '\r') {
            if !in_whitespace {
                output.push('_');
                in_whitespace = true;
            }
        } else {
            output.push(character);
            in_whitespace = false;
        }
    }
    output
}

fn find_db_prefix(db_dir: &Path) -> Result<Option<PathBuf>, String> {
    let entries = match fs::read_dir(db_dir) {
        Ok(entries) => entries,
        Err(_) => return Ok(None),
    };
    let mut names = Vec::new();
    for entry in entries {
        let entry = entry.map_err(|error| error.to_string())?;
        let name = entry.file_name().to_string_lossy().into_owned();
        if name.ends_with(".nhr") {
            names.push(name);
        }
    }
    names.sort();
    for name in names {
        let mut stem = name.strip_suffix(".nhr").unwrap_or(&name).to_string();
        if let Some(dot) = stem.rfind('.') {
            let suffix = &stem[dot + 1..];
            if !suffix.is_empty() && suffix.chars().all(|character| character.is_ascii_digit()) {
                stem.truncate(dot);
            }
        }
        let prefix = db_dir.join(stem);
        return Ok(Some(prefix));
    }
    Ok(None)
}

fn ensure_blast_db(
    reads_path: &Path,
    db_dir: &Path,
    kind: Option<FastxKind>,
    lines: &[String],
    log: &mut dyn FnMut(&str),
) -> Result<PathBuf, String> {
    fs::create_dir_all(db_dir).map_err(|error| error.to_string())?;
    if let Some(prefix) = find_db_prefix(db_dir)? {
        return Ok(prefix);
    }
    log("[Walking] Building BLAST database from reads...");
    let kind = kind.ok_or_else(|| {
        format!(
            "Database build failed: FqTransformatToFaErr input is not FASTA or FASTQ: {}",
            reads_path.display()
        )
    })?;
    let mut prefix = db_dir.join(db_base_name(reads_path));
    if prefix.exists() {
        let mut value = prefix.into_os_string();
        value.push(".CJ");
        prefix = PathBuf::from(value);
    }

    let temporary = if kind == FastxKind::Fastq {
        Some(TempWorkspace::new()?)
    } else {
        None
    };
    let input_path = if let Some(workspace) = &temporary {
        let converted = workspace.path().join("reads.fa");
        fs::write(&converted, fastq_to_fasta(lines)).map_err(|error| error.to_string())?;
        converted
    } else {
        reads_path.to_path_buf()
    };
    let input_text = input_path.to_string_lossy().into_owned();
    let output_text = prefix.to_string_lossy().into_owned();
    let mut stdout = Vec::new();
    let mut stderr = Vec::new();
    run_makeblastdb(
        &[
            "-blastdb_version",
            "4",
            "-in",
            input_text.as_str(),
            "-input_type",
            "fasta",
            "-dbtype",
            "nucl",
            "-out",
            output_text.as_str(),
            "-parse_seqids",
        ],
        &mut std::io::empty(),
        &mut stdout,
        &mut stderr,
    )
    .map_err(|error| format!("Database build failed: {error}"))?;
    if let Some(prefix) = find_db_prefix(db_dir)? {
        return Ok(prefix);
    }
    Err(format!(
        "No BLAST database was created in {}",
        db_dir.display()
    ))
}

fn blast_hook(
    hook: &str,
    db_prefix: &Path,
    threads: usize,
    evalue: &str,
    log: &mut dyn FnMut(&str),
) -> Result<Vec<Hit>, String> {
    let db_dir = db_prefix.parent().unwrap_or_else(|| Path::new("."));
    let db_name = db_prefix
        .file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .ok_or_else(|| "BLAST database prefix has no name".to_string())?;
    let query_bytes = format!(">Hook Seq\n{hook}\n").into_bytes();
    let query = read_fasta(Program::Blastn, Role::Query, &query_bytes)
        .map_err(|error| error.to_string())?;
    let threads_text = threads.to_string();
    let search = validate(
        Program::Blastn,
        &[
            "-num_threads",
            threads_text.as_str(),
            "-evalue",
            evalue,
            "-max_target_seqs",
            "500",
        ],
    )
    .map_err(|error| error.to_string())?;
    let _lock = BLASTDB_LOCK
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    let _blastdb = BlastdbGuard::new(db_dir);
    log(&format!(
        "[Walking] blastn (in-process) against {}",
        db_prefix.display()
    ));
    let outcome = run_collect(&search, Inputs::database(&query, &db_name), &["6"])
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
        .ok_or_else(|| "LOSAT returned no tabular report".to_string())?;
    let text = String::from_utf8_lossy(&report.bytes);
    let mut hits = Vec::new();
    for line in text.lines() {
        let columns = java_split_tab(line);
        if columns.len() < 12 {
            continue;
        }
        hits.push(Hit {
            read: columns[1].clone(),
            pident: columns[2]
                .trim()
                .parse::<f64>()
                .map_err(|error| error.to_string())?,
            length: columns[3]
                .trim()
                .parse::<i64>()
                .map_err(|error| error.to_string())?,
            mismatch: columns[4]
                .trim()
                .parse::<i64>()
                .map_err(|error| error.to_string())?,
            qend: columns[7]
                .trim()
                .parse::<i64>()
                .map_err(|error| error.to_string())?,
            sstart: columns[8]
                .trim()
                .parse::<i64>()
                .map_err(|error| error.to_string())?,
            send: columns[9]
                .trim()
                .parse::<i64>()
                .map_err(|error| error.to_string())?,
            bitscore: columns[11]
                .trim()
                .parse::<f64>()
                .map_err(|error| error.to_string())?,
        });
    }
    Ok(hits)
}

fn reverse_complement(sequence: &str) -> String {
    let mut output = String::new();
    for character in sequence.chars().rev() {
        let mapped = match character {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            'N' => 'N',
            'a' => 't',
            'c' => 'g',
            'g' => 'c',
            't' => 'a',
            'n' => 'n',
            value => value,
        };
        output.push(mapped);
    }
    output
}

fn extension_for(
    hit: &Hit,
    hook_len: i64,
    read_seq: &str,
    max_query_start: i64,
    min_extension: i64,
    min_identity: f64,
    min_coverage: f64,
) -> Option<String> {
    if hit.qend < hook_len - max_query_start {
        return None;
    }
    if hit.pident < min_identity {
        return None;
    }
    if hit.mismatch > 3 {
        return None;
    }
    if (hit.length as f64) < 0.8 * (hook_len as f64) {
        return None;
    }
    if hook_len != 0 && ((hit.length as f64) / (hook_len as f64)) < min_coverage {
        return None;
    }
    let end = hit.sstart.max(hit.send);
    let oriented = if hit.sstart <= hit.send {
        read_seq.to_string()
    } else {
        reverse_complement(read_seq)
    };
    let characters: Vec<char> = oriented.chars().collect();
    let length = characters.len() as i64;
    let start = if end < 0 { (length + end).max(0) } else { end };
    let extension: String = if start >= length {
        String::new()
    } else {
        characters[start as usize..]
            .iter()
            .filter(|character| {
                matches!(
                    character,
                    'A' | 'C' | 'G' | 'T' | 'N' | 'a' | 'c' | 'g' | 't' | 'n'
                )
            })
            .collect()
    };
    if (extension.chars().count() as i64) < min_extension {
        return None;
    }
    Some(extension)
}

pub(crate) fn walk_genome(
    reads_path: &Path,
    db_dir: &Path,
    input_seq: &str,
    out_fasta: &Path,
    hook_len: i64,
    min_extension: i64,
    max_query_start: i64,
    threads: usize,
    evalue: &str,
    min_identity: f64,
    min_coverage: f64,
    max_steps: i64,
    log: &mut dyn FnMut(&str),
) -> Result<GenomeWalkingResult, String> {
    if !reads_path.is_file() {
        return Err(format!("Reads file not found: {}", reads_path.display()));
    }
    if input_seq.is_empty() {
        return Err("An input sequence is required.".to_string());
    }
    if hook_len < 10 {
        return Err("Hook length must be at least 10 bases.".to_string());
    }
    let absolute_db_dir = std::path::absolute(db_dir).map_err(|error| error.to_string())?;
    let lines = read_fastx_lines(reads_path)?;
    let kind = detect_fastx_kind(&lines);
    let reads = parse_read_records(&lines);
    let db_prefix = ensure_blast_db(reads_path, &absolute_db_dir, kind, &lines, log)?;

    let mut sequence = input_seq.trim().to_string();
    let original_length = sequence.chars().count();
    let mut steps = Vec::new();
    for step in 1..=max_steps {
        let current_chars: Vec<char> = sequence.chars().collect();
        if (current_chars.len() as i64) <= hook_len {
            log("[Walking] Sequence shorter than the hook; stopping.");
            break;
        }
        let hook: String = current_chars[current_chars.len() - hook_len as usize..]
            .iter()
            .collect();
        let hits = blast_hook(&hook, &db_prefix, threads, evalue, log)?;
        let mut candidates = Vec::new();
        for hit in hits {
            let Some(read_seq) = reads.get(&hit.read) else {
                continue;
            };
            if let Some(extension) = extension_for(
                &hit,
                hook_len,
                read_seq,
                max_query_start,
                min_extension,
                min_identity,
                min_coverage,
            ) {
                candidates.push(Candidate {
                    read: hit.read,
                    bitscore: hit.bitscore,
                    extension,
                });
            }
        }
        if candidates.is_empty() {
            log(&format!("[Walking] Step {step}: no extension found; done."));
            break;
        }
        candidates.sort_by(|left, right| {
            right
                .extension
                .chars()
                .count()
                .cmp(&left.extension.chars().count())
                .then_with(|| {
                    right
                        .bitscore
                        .partial_cmp(&left.bitscore)
                        .unwrap_or(Ordering::Equal)
                })
                .then_with(|| left.read.cmp(&right.read))
        });
        let candidate = candidates.remove(0);
        let added = candidate.extension.chars().count();
        sequence.push_str(&candidate.extension);
        let length = sequence.chars().count();
        steps.push(WalkingStep {
            step,
            read: candidate.read.clone(),
            added,
            bitscore: candidate.bitscore,
        });
        log(&format!(
            "[Walking] Step {step}: +{added} bp from {} (total {length} bp)",
            candidate.read
        ));
    }

    let mut output = String::from(">Extended_Sequence\n");
    let characters: Vec<char> = sequence.chars().collect();
    for chunk in characters.chunks(60) {
        output.push_str(&chunk.iter().collect::<String>());
        output.push('\n');
    }
    fs::write(out_fasta, output).map_err(|error| error.to_string())?;
    let final_length = sequence.chars().count();
    Ok(GenomeWalkingResult {
        out_fasta: out_fasta.to_string_lossy().into_owned(),
        sequence,
        original_length,
        final_length,
        extension_length: final_length - original_length,
        steps,
    })
}

fn default_extended_output(reads: &str) -> String {
    let directory = match reads.rfind('/') {
        Some(0) => "/",
        Some(index) => &reads[..index],
        None => ".",
    };
    Path::new(directory)
        .join("extended_sequence.fa")
        .to_string_lossy()
        .into_owned()
}

fn python_repr(text: &str) -> String {
    let mut output = String::from("'");
    for character in text.chars() {
        match character {
            '\\' => output.push_str("\\\\"),
            '\'' => output.push_str("\\'"),
            '\n' => output.push_str("\\n"),
            '\r' => output.push_str("\\r"),
            '\t' => output.push_str("\\t"),
            value if value < ' ' => output.push_str(&format!("\\x{:02x}", value as u32)),
            value => output.push(value),
        }
    }
    output.push('\'');
    output
}

fn parse_float_default(text: &str, default: f64) -> Result<f64, String> {
    let trimmed = text.trim();
    if trimmed.is_empty() {
        return Ok(default);
    }
    trimmed.parse::<f64>().map_err(|_| {
        format!(
            "could not convert string to float: {}",
            python_repr(trimmed)
        )
    })
}

fn clean_input_sequence(raw: &str) -> String {
    let mut sequence = String::new();
    for line in raw.lines() {
        if line.starts_with('>') {
            continue;
        }
        for character in line.chars() {
            if !character.is_whitespace() {
                sequence.push(character);
            }
        }
    }
    sequence
}

fn widget<T: IsA<gtk::glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("e-Genome Walking page is missing widget #{name}"))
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

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
    Folder,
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
            ChooserMode::Folder => {
                dialog.select_folder(Some(&window), None::<&gio::Cancellable>, move |result| {
                    if let Ok(file) = result {
                        apply(file);
                    }
                });
            }
        }
    });
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let reads_entry = widget::<gtk::Entry>(builder, "reads_entry")?;
    let reads_button = widget::<gtk::Button>(builder, "reads_btn")?;
    let db_entry = widget::<gtk::Entry>(builder, "db_dir_entry")?;
    let db_button = widget::<gtk::Button>(builder, "db_dir_btn")?;
    let input_view = widget::<gtk::TextView>(builder, "input_seq_textview")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_btn")?;
    let hook_spin = widget::<gtk::SpinButton>(builder, "hook_spin")?;
    let min_ext_spin = widget::<gtk::SpinButton>(builder, "min_ext_spin")?;
    let max_start_spin = widget::<gtk::SpinButton>(builder, "max_start_spin")?;
    let evalue_entry = widget::<gtk::Entry>(builder, "evalue_entry")?;
    let identity_entry = widget::<gtk::Entry>(builder, "identity_entry")?;
    let coverage_entry = widget::<gtk::Entry>(builder, "coverage_entry")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    apply_blast_defaults(Some(&evalue_entry), None, None);
    bind_file_chooser(
        &reads_button,
        &reads_entry,
        window,
        ChooserMode::OpenFile,
        "Select Reads FastQ/FASTA File",
    );
    bind_file_chooser(
        &db_button,
        &db_entry,
        window,
        ChooserMode::Folder,
        "Select BLAST Database Directory",
    );
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        ChooserMode::SaveFile,
        "Save Extended Sequence",
    );

    let run_state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let reads = reads_entry.text().trim().to_string();
        if reads.is_empty() || !Path::new(&reads).is_file() {
            append_log(
                &log_view,
                &format!(
                    "[Walking] Error: reads file not found: {}",
                    if reads.is_empty() {
                        "(not set)"
                    } else {
                        &reads
                    }
                ),
            );
            return;
        }
        let buffer = input_view.buffer();
        let raw = buffer
            .text(&buffer.start_iter(), &buffer.end_iter(), true)
            .to_string();
        let input_seq = clean_input_sequence(&raw);
        if input_seq.is_empty() {
            append_log(&log_view, "[Walking] Error: the input sequence is empty.");
            return;
        }
        let mut db_dir = db_entry.text().trim().to_string();
        if db_dir.is_empty() {
            db_dir = default_output_prefix(&reads, ".walkDB");
        }
        let mut output = output_entry.text().trim().to_string();
        if output.is_empty() || Path::new(&output).is_dir() {
            output = default_extended_output(&reads);
        }
        let seed_length = input_seq.chars().count();
        append_log(
            &log_view,
            &format!("[Walking] Starting: seed {seed_length} bp from {reads}"),
        );

        let threads = max_threads();
        let evalue = evalue_text(&evalue_entry);
        let identity_text = identity_entry.text().to_string();
        let coverage_text = coverage_entry.text().to_string();
        let hook_len = hook_spin.value() as i64;
        let min_extension = min_ext_spin.value() as i64;
        let max_query_start = max_start_spin.value() as i64;
        let reads_for_worker = PathBuf::from(&reads);
        let db_for_worker = PathBuf::from(&db_dir);
        let output_for_worker = PathBuf::from(&output);
        let reads_for_done = reads.clone();
        let result_view_for_done = result_view.clone();
        let log_view_for_update = log_view.clone();
        let log_view_for_done = log_view.clone();
        run_state.run_with_logs(
            move |logs| {
                let min_identity = parse_float_default(&identity_text, 90.0)?;
                let min_coverage = parse_float_default(&coverage_text, 0.1)?;
                walk_genome(
                    &reads_for_worker,
                    &db_for_worker,
                    &input_seq,
                    &output_for_worker,
                    hook_len,
                    min_extension,
                    max_query_start,
                    threads,
                    &evalue,
                    min_identity,
                    min_coverage,
                    1000,
                    &mut |message| {
                        let _ = logs.send(message.to_string());
                    },
                )
            },
            move |message| append_log(&log_view_for_update, &message),
            move |outcome| match outcome {
                Err(error) => {
                    append_log(&log_view_for_done, &format!("[Walking] Error: {error}"));
                    set_result(
                        &result_view_for_done,
                        &format!("# e-Genome Walking\n\nError:\n{error}\n"),
                    );
                }
                Ok(stats) => {
                    append_log(
                        &log_view_for_done,
                        &format!(
                            "[Walking] Finished: {} step(s), +{} bp.",
                            stats.steps.len(),
                            stats.extension_length
                        ),
                    );
                    append_log(
                        &log_view_for_done,
                        &format!("[Walking] Output: {}", stats.out_fasta),
                    );
                    let mut lines = vec![
                        "# e-Genome Walking / e-RACE".to_string(),
                        format!("Reads: {reads_for_done}"),
                        format!("Seed length: {}", stats.original_length),
                        format!("Final length: {}", stats.final_length),
                        format!("Extension: +{} bp", stats.extension_length),
                        format!("Steps: {}", stats.steps.len()),
                        format!("Output: {}", stats.out_fasta),
                        String::new(),
                        "Steps:".to_string(),
                    ];
                    for step in &stats.steps {
                        lines.push(format!(
                            "  {}: {} +{} bp (bitscore {:.1})",
                            step.step, step.read, step.added, step.bitscore
                        ));
                    }
                    lines.push(String::new());
                    lines.push("Final sequence:".to_string());
                    let characters: Vec<char> = stats.sequence.chars().collect();
                    for chunk in characters.chunks(60) {
                        lines.push(chunk.iter().collect());
                    }
                    lines.push(String::new());
                    lines.push("Result preview (first 500 lines):".to_string());
                    lines.push(head_lines(
                        Path::new(&stats.out_fasta),
                        RESULT_PREVIEW_LINES,
                    ));
                    set_result(&result_view_for_done, &format!("{}\n", lines.join("\n")));
                }
            },
        );
    });
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture_dir() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/e_genome_walking")
    }

    fn test_dir(name: &str) -> PathBuf {
        let id = NEXT_TEMP_ID.fetch_add(1, AtomicOrdering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "gntools-rs-walk-{}-{}-{}",
            std::process::id(),
            id,
            name
        ));
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn genome_walking_matches_python_for_fasta_and_fastq() {
        let fixture = fixture_dir();
        let seed = fs::read_to_string(fixture.join("seed.txt"))
            .unwrap()
            .trim()
            .to_string();
        let expected = fs::read_to_string(fixture.join("extended.fa")).unwrap();
        for (name, input_name) in [("fasta", "reads.fa"), ("fastq", "reads.fastq")] {
            let work = test_dir(name);
            let reads = work.join(input_name);
            fs::copy(fixture.join(input_name), &reads).unwrap();
            let db_dir = work.join("walkdb");
            let out = work.join("extended.fa");
            let mut logs = Vec::new();
            let result = walk_genome(
                &reads,
                &db_dir,
                &seed,
                &out,
                50,
                5,
                5,
                max_threads(),
                "1000",
                90.0,
                0.1,
                1000,
                &mut |message| logs.push(message.to_string()),
            )
            .unwrap();
            assert_eq!(result.original_length, 60);
            assert_eq!(result.final_length, 100);
            assert_eq!(result.extension_length, 40);
            assert_eq!(result.steps.len(), 3);
            assert_eq!(
                result
                    .steps
                    .iter()
                    .map(|step| step.read.as_str())
                    .collect::<Vec<_>>(),
                vec!["R1", "R2", "R3"]
            );
            assert_eq!(
                result
                    .steps
                    .iter()
                    .map(|step| step.added)
                    .collect::<Vec<_>>(),
                vec![15, 15, 10]
            );
            for step in &result.steps {
                assert!((step.bitscore - 93.5).abs() < 1e-6);
            }
            assert_eq!(fs::read_to_string(&out).unwrap(), expected);
            assert!(db_dir.join(format!("{input_name}.nhr")).is_file());
            assert!(
                logs.iter()
                    .any(|line| { line == "[Walking] Building BLAST database from reads..." })
            );
            for step in 1..=3 {
                assert!(
                    logs.iter()
                        .any(|line| line.starts_with(&format!("[Walking] Step {step}:")))
                );
            }
            assert!(
                logs.iter()
                    .any(|line| { line == "[Walking] Step 4: no extension found; done." })
            );

            let mut second_logs = Vec::new();
            let second = walk_genome(
                &reads,
                &db_dir,
                &seed,
                &out,
                50,
                5,
                5,
                max_threads(),
                "1000",
                90.0,
                0.1,
                1000,
                &mut |message| second_logs.push(message.to_string()),
            )
            .unwrap();
            assert_eq!(second.sequence, result.sequence);
            assert!(
                !second_logs
                    .iter()
                    .any(|line| { line == "[Walking] Building BLAST database from reads..." })
            );
            let _ = fs::remove_dir_all(work);
        }
    }

    #[test]
    fn genome_walking_validates_inputs() {
        let fixture = fixture_dir();
        let work = test_dir("validation");
        let reads = work.join("reads.fa");
        fs::copy(fixture.join("reads.fa"), &reads).unwrap();
        let seed = fs::read_to_string(fixture.join("seed.txt"))
            .unwrap()
            .trim()
            .to_string();
        let out = work.join("extended.fa");
        let missing = work.join("missing.fa");
        assert_eq!(
            walk_genome(
                &missing,
                &work.join("db"),
                &seed,
                &out,
                50,
                5,
                5,
                max_threads(),
                "1000",
                90.0,
                0.1,
                1000,
                &mut |_| {},
            )
            .unwrap_err(),
            format!("Reads file not found: {}", missing.display())
        );
        assert_eq!(
            walk_genome(
                &reads,
                &work.join("db"),
                "",
                &out,
                50,
                5,
                5,
                max_threads(),
                "1000",
                90.0,
                0.1,
                1000,
                &mut |_| {},
            )
            .unwrap_err(),
            "An input sequence is required."
        );
        assert_eq!(
            walk_genome(
                &reads,
                &work.join("db"),
                &seed,
                &out,
                9,
                5,
                5,
                max_threads(),
                "1000",
                90.0,
                0.1,
                1000,
                &mut |_| {},
            )
            .unwrap_err(),
            "Hook length must be at least 10 bases."
        );
        let _ = fs::remove_dir_all(work);
    }
}
