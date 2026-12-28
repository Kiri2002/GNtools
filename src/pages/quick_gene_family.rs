use std::collections::{BTreeSet, HashMap};
use std::ffi::OsString;
use std::fs::{self, OpenOptions};
use std::path::{Path, PathBuf};
use std::sync::OnceLock;
use std::sync::atomic::{AtomicU64, Ordering};

use gtk::gio;
use gtk::prelude::*;
use losat::api::{Inputs, Program, Role, read_fasta, run_collect, run_makeblastdb, validate};
use regex::Regex;

use super::RunState;
use super::blast_defaults::{BLASTDB_LOCK, RESULT_PREVIEW_LINES, head_lines, max_threads};
use super::blast_reciprocal::default_output_prefix;
use super::diamond::{self, OutputFormat};
use super::fasta_index::{
    IndexedSequence, append_suffix, common_nuc_format, first_token, java_trim, prepare_fasta_index,
    read_fasta_records,
};
use super::protein_align::{format_percent, similarity};
use super::tau_calc::java_double_to_string;

const TOOL_LABEL: &str = "QuickGeneFamily";
const QUICK_BLASTP_EVALUE: &str = "1e-5";
const QUICK_BLASTP_MAX_TARGETS: usize = 500;

static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

#[derive(Debug, Clone)]
pub(crate) struct QuickGeneFamilyResult {
    pub q2s_table: String,
    pub id_set_file: String,
    pub seq_file: String,
    pub ids: Vec<String>,
}

struct TempWorkspace {
    path: PathBuf,
}

impl TempWorkspace {
    fn new() -> Result<Self, String> {
        let mut last_error = None;
        for _ in 0..100 {
            let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
            let path = std::env::temp_dir().join(format!(
                "gntools-quick-family-{}-{}",
                std::process::id(),
                id
            ));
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

fn require_file<'a>(path: &'a Path, label: &str) -> Result<&'a Path, String> {
    if path.as_os_str().is_empty() {
        return Err(format!("{label} is required"));
    }
    if !path.is_file() {
        return Err(format!("{label} does not exist: {}", path.display()));
    }
    Ok(path)
}

fn java_split_tab(line: &str) -> Vec<String> {
    let mut parts: Vec<String> = line.split('\t').map(str::to_string).collect();
    while parts.last().is_some_and(String::is_empty) {
        parts.pop();
    }
    parts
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

fn python_set_repr(values: &BTreeSet<String>) -> String {
    if values.is_empty() {
        return "set()".to_string();
    }
    let items: Vec<String> = values.iter().map(|value| python_repr(value)).collect();
    format!("{{{}}}", items.join(", "))
}

fn python_list_repr(values: &[String]) -> String {
    let items: Vec<String> = values.iter().map(|value| python_repr(value)).collect();
    format!("[{}]", items.join(", "))
}

fn strip_whitespace(text: &str) -> String {
    text.chars()
        .filter(|character| !character.is_whitespace())
        .collect()
}

fn fasta_id_from_header(header: &str) -> String {
    let trimmed = java_trim(header);
    let trimmed = trimmed.strip_prefix('>').unwrap_or(&trimmed);
    first_token(trimmed)
}

fn read_family_ids(path: &Path) -> Result<BTreeSet<String>, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    Ok(text.lines().map(str::to_string).collect())
}

fn quick_blastp(
    query_pep: &Path,
    subject_pep: &Path,
    out_file: &Path,
    threads: usize,
    use_diamond: bool,
    diamond_program: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<(), String> {
    if use_diamond {
        return diamond::blastp(
            diamond_program,
            query_pep,
            subject_pep,
            out_file,
            threads,
            QUICK_BLASTP_MAX_TARGETS,
            QUICK_BLASTP_EVALUE,
            OutputFormat::Tabular,
            log,
        );
    }
    let workspace = TempWorkspace::new()?;
    let subject_text = subject_pep.to_string_lossy().into_owned();
    let db_name = "quick_family.TBtoolsDB";
    let db_path = workspace.path().join(db_name);
    let db_path_text = db_path.to_string_lossy().into_owned();
    let mut stdout = Vec::new();
    let mut stderr = Vec::new();
    run_makeblastdb(
        &[
            "-blastdb_version",
            "4",
            "-in",
            subject_text.as_str(),
            "-input_type",
            "fasta",
            "-dbtype",
            "prot",
            "-out",
            db_path_text.as_str(),
            "-parse_seqids",
        ],
        &mut std::io::empty(),
        &mut stdout,
        &mut stderr,
    )
    .map_err(|error| error.to_string())?;

    let query_bytes = fs::read(query_pep).map_err(|error| error.to_string())?;
    let query = read_fasta(Program::Blastp, Role::Query, &query_bytes)
        .map_err(|error| error.to_string())?;
    let threads_text = threads.to_string();
    let max_targets = QUICK_BLASTP_MAX_TARGETS.to_string();
    let search_args = [
        "-num_threads",
        threads_text.as_str(),
        "-evalue",
        QUICK_BLASTP_EVALUE,
        "-max_target_seqs",
        max_targets.as_str(),
    ];
    let search = validate(Program::Blastp, &search_args).map_err(|error| error.to_string())?;
    let _lock = BLASTDB_LOCK
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    let _blastdb = BlastdbGuard::new(workspace.path());
    log(&format!(
        "[BLAST] blastp (in-process): query={} subject={}",
        query_pep.display(),
        subject_pep.display()
    ));
    let outcome = run_collect(&search, Inputs::database(&query, db_name), &["6"])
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
    fs::write(out_file, &report.bytes).map_err(|error| error.to_string())
}

fn simplifier_patterns() -> &'static [Regex] {
    static PATTERNS: OnceLock<Vec<Regex>> = OnceLock::new();
    PATTERNS.get_or_init(|| {
        [
            r"^>transcript:(\S+)",
            r"^>gb\|(\S+)\|",
            r"^>emb\|(\S+)\|",
            r"^>dbj\|(\S+)\|",
            r"^>pir\|\|(\S+)",
            r"^>prf\|\|(\S+)",
            r"^>sp\|(\S+)\|",
            r"^>pdb\|(\S+)\|",
            r"^>pat\|\S+\|(\S+)",
            r"^>bbs\|(\S+)",
            r"^>gnl\|\S+\|(\S+)",
            r"^>ref\|(\S+)\|",
            r"^>lcl\|(\S+)",
            r"^>gi\|(\S+)\|",
            r"^>([-A-Za-z0-9_.:]+)",
        ]
        .into_iter()
        .map(|pattern| Regex::new(pattern).expect("valid FASTA ID simplifier pattern"))
        .collect()
    })
}

fn simplify_query_fasta(query: &Path, out: &Path) -> Result<(), String> {
    if fs::metadata(query)
        .map_err(|error| error.to_string())?
        .len()
        == 0
    {
        return Err(format!(
            "Cannot parse an empty FASTA file: {}",
            query.display()
        ));
    }
    let records = read_fasta_records(query)?;
    let mut output = String::new();
    for (header, sequence) in records {
        let input = format!(">{header}");
        let mut identifier = input.clone();
        for pattern in simplifier_patterns() {
            if let Some(captures) = pattern.captures(&input) {
                if let Some(capture) = captures.get(1) {
                    identifier = capture.as_str().to_string();
                    break;
                }
            }
        }
        output.push('>');
        output.push_str(&identifier);
        output.push('\n');
        output.push_str(&sequence);
        output.push('\n');
    }
    fs::write(out, output).map_err(|error| error.to_string())
}

fn process_previous_record(
    hit_ids: &mut Vec<String>,
    family_ids: &mut BTreeSet<String>,
    index: &HashMap<String, IndexedSequence>,
    previous_id: &str,
    family_sequences: &[String],
    min_sim: f64,
    log: &mut dyn FnMut(&str),
) -> Result<(), String> {
    if hit_ids.is_empty() {
        return Ok(());
    }
    let mut count = 0usize;
    if family_ids.len() > 1 {
        for cur_hit_id in &hit_ids[1..] {
            if family_ids.contains(cur_hit_id) {
                count += 1;
            }
        }
    }
    let denominator = hit_ids.len().min(family_ids.len());
    let keep_group = denominator > 0 && (count as f64) / (denominator as f64) > 0.5;
    if keep_group {
        let current = index
            .get(previous_id)
            .ok_or_else(|| format!("ID not found in reference protein file: {previous_id}"))?;
        let x_seq = strip_whitespace(&current.seq);
        let mut keep = false;
        for family_seq in family_sequences {
            let y_seq = strip_whitespace(family_seq);
            let current_similarity = similarity(&x_seq, &y_seq)? * 100.0_f32;
            if current_similarity as f64 >= min_sim {
                keep = true;
                break;
            }
        }
        if keep {
            log(&format!("Add New ID to Target Family:{previous_id}"));
            family_ids.insert(previous_id.to_string());
        }
    }
    hit_ids.clear();
    Ok(())
}

fn auto_fill_family_member(
    family_ids: &mut BTreeSet<String>,
    index: &HashMap<String, IndexedSequence>,
    blast_tab: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<bool, String> {
    let start_set = family_ids.len();
    log(&format!(
        "Start Set:[{}]{}",
        family_ids.len(),
        python_set_repr(family_ids)
    ));

    let mut target_records = Vec::new();
    let mut missing = BTreeSet::new();
    for cur_id in family_ids.iter() {
        match index.get(cur_id) {
            Some(record) => {
                target_records.push((record.name.clone(), record.seq.clone()));
            }
            None => {
                missing.insert(cur_id.clone());
            }
        }
    }
    if !missing.is_empty() {
        log(&format!(
            "Several IDs are not found in DB protein file: {}",
            python_set_repr(&missing)
        ));
        for cur_id in &missing {
            family_ids.remove(cur_id);
        }
    }

    let parsed: Vec<(String, String)> = target_records
        .iter()
        .map(|(name, sequence)| (fasta_id_from_header(name), strip_whitespace(sequence)))
        .collect();
    let mut min_sim = 100.0f64;
    if parsed.is_empty() {
        log("Skip the First Line:");
    } else {
        let identifiers: Vec<String> = parsed
            .iter()
            .map(|(identifier, _)| identifier.clone())
            .collect();
        log(&format!("Skip the First Line:\t{}", identifiers.join("\t")));
        for (_, x_sequence) in &parsed {
            for (_, y_sequence) in &parsed {
                let percentage = format_percent(similarity(x_sequence, y_sequence)? as f64 * 100.0);
                let value = percentage
                    .parse::<f64>()
                    .map_err(|error| error.to_string())?;
                if min_sim > value {
                    min_sim = value;
                }
            }
        }
    }
    log(&format!(
        "Min Target Protein Sim:{}",
        java_double_to_string(min_sim)
    ));

    let family_sequences: Vec<String> = target_records
        .iter()
        .map(|(_, sequence)| sequence.clone())
        .collect();
    let bytes = fs::read(blast_tab).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let mut hit_ids = Vec::new();
    let mut previous_id = String::new();
    for line in text.lines() {
        if line.is_empty() {
            continue;
        }
        let columns = java_split_tab(line);
        if columns.len() < 2 {
            continue;
        }
        let query_id = &columns[0];
        let subject_id = &columns[1];
        if family_ids.contains(query_id) {
            continue;
        }
        if previous_id != *query_id && !hit_ids.is_empty() {
            process_previous_record(
                &mut hit_ids,
                family_ids,
                index,
                &previous_id,
                &family_sequences,
                min_sim,
                log,
            )?;
        }
        if !hit_ids.iter().any(|hit| hit == subject_id) {
            hit_ids.push(subject_id.clone());
        }
        previous_id = query_id.clone();
    }
    if hit_ids.is_empty() {
        log("hitIds is Empty.:{}");
        return Err("!!!!! You should provide the full protein sequenc set of the species (maybe >20000 proteins) \njava.io.IOException: instead of only sequence of a specific family!!!!!".to_string());
    }
    process_previous_record(
        &mut hit_ids,
        family_ids,
        index,
        &previous_id,
        &family_sequences,
        min_sim,
        log,
    )?;

    let end_set = family_ids.len();
    log(&format!(
        "End Set:[{}]{}",
        end_set,
        python_set_repr(family_ids)
    ));
    Ok(end_set > start_set)
}

pub(crate) fn quick_gene_family_identification(
    query_pep: &Path,
    db_pep: &Path,
    family_id_list: &Path,
    out_prefix: &str,
    threads: usize,
    use_diamond: bool,
    auto_fill: i64,
    log: &mut dyn FnMut(&str),
) -> Result<QuickGeneFamilyResult, String> {
    let diamond_program = if use_diamond {
        diamond::program()
    } else {
        PathBuf::from("diamond")
    };
    quick_gene_family_identification_with_program(
        query_pep,
        db_pep,
        family_id_list,
        out_prefix,
        threads,
        use_diamond,
        auto_fill,
        &diamond_program,
        log,
    )
}

#[allow(clippy::too_many_arguments)]
fn quick_gene_family_identification_with_program(
    query_pep: &Path,
    db_pep: &Path,
    family_id_list: &Path,
    out_prefix: &str,
    threads: usize,
    use_diamond: bool,
    auto_fill: i64,
    diamond_program: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<QuickGeneFamilyResult, String> {
    let query_pep = require_file(query_pep, "query protein FASTA")?;
    let db_pep = require_file(db_pep, "reference protein FASTA")?;
    let family_id_list = require_file(family_id_list, "reference family ID list")?;
    if out_prefix.is_empty() {
        return Err("out_prefix is required".to_string());
    }
    if Path::new(out_prefix).is_dir() {
        return Err("out_prefix must be a file prefix, not a directory".to_string());
    }
    let absolute_prefix = std::path::absolute(out_prefix).map_err(|error| error.to_string())?;
    let parent = absolute_prefix
        .parent()
        .ok_or_else(|| "Output directory does not exist".to_string())?;
    if !parent.is_dir() {
        return Err(format!(
            "Output directory does not exist: {}",
            parent.display()
        ));
    }
    if threads == 0 {
        return Err("threads must be greater than 0".to_string());
    }
    let db_pep = std::path::absolute(db_pep).map_err(|error| error.to_string())?;
    let query_pep = std::path::absolute(query_pep).map_err(|error| error.to_string())?;

    let mut family_ids = read_family_ids(family_id_list)?;
    log(&format!(
        "Original Faimily ID:{}",
        python_set_repr(&family_ids)
    ));
    let index = prepare_fasta_index(&db_pep, false)?;

    let s2s_table = append_suffix(&db_pep, ".s2s");
    let finished = append_suffix(&s2s_table, ".finished");
    if s2s_table.exists() && finished.exists() {
        let s2s_name = s2s_table
            .file_name()
            .map(|name| name.to_string_lossy().into_owned())
            .unwrap_or_default();
        let finished_name = finished
            .file_name()
            .map(|name| name.to_string_lossy().into_owned())
            .unwrap_or_default();
        log(&format!("{s2s_name} Exists."));
        log(&format!("{finished_name} Exists."));
        log("Skip Subject 2 Subject Comparision...");
    } else {
        quick_blastp(
            &db_pep,
            &db_pep,
            &s2s_table,
            threads,
            use_diamond,
            diamond_program,
            log,
        )?;
        match OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&finished)
        {
            Ok(_) => {}
            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {}
            Err(error) => return Err(error.to_string()),
        }
    }

    let mut gain_new = true;
    let mut remaining = auto_fill;
    while remaining > 0 && gain_new {
        log(&format!("Auto Fill Family Iteration Remain:{remaining}"));
        gain_new = auto_fill_family_member(&mut family_ids, &index, &s2s_table, log)?;
        remaining -= 1;
    }

    let q2s_table = append_suffix(&absolute_prefix, ".q2s.tab.xls");
    let workspace = TempWorkspace::new()?;
    let simplified_query = workspace.path().join("query.fa");
    simplify_query_fasta(&query_pep, &simplified_query)?;
    quick_blastp(
        &simplified_query,
        &db_pep,
        &q2s_table,
        threads,
        use_diamond,
        diamond_program,
        log,
    )?;

    let mut obtained = Vec::new();
    let mut obtained_seen = BTreeSet::new();
    let mut previous_query_id = String::new();
    let bytes = fs::read(&q2s_table).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    for line in text.lines() {
        if line.is_empty() {
            continue;
        }
        let columns = java_split_tab(line);
        if columns.len() < 2 {
            continue;
        }
        let query_id = &columns[0];
        if *query_id == previous_query_id {
            continue;
        }
        previous_query_id = query_id.clone();
        let subject_id = &columns[1];
        if !family_ids.contains(subject_id) {
            continue;
        }
        if obtained_seen.insert(query_id.clone()) {
            obtained.push(query_id.clone());
        }
    }
    log(&format!(
        "Finally Obtain ID:{}",
        python_list_repr(&obtained)
    ));

    let id_set_file = append_suffix(&absolute_prefix, ".final.IDset.txt");
    let mut id_set_output = String::new();
    for cur_id in &obtained {
        id_set_output.push_str(cur_id);
        id_set_output.push('\n');
    }
    fs::write(&id_set_file, id_set_output).map_err(|error| error.to_string())?;

    let seq_file = append_suffix(&absolute_prefix, ".final.Seq.fasta");
    let query_index = prepare_fasta_index(&query_pep, false)?;
    let mut sequence_output = String::new();
    for cur_id in &obtained {
        let record = query_index
            .get(cur_id)
            .ok_or_else(|| format!("ID not found in query protein file: {cur_id}"))?;
        sequence_output.push('>');
        sequence_output.push_str(&first_token(&record.name));
        sequence_output.push('\n');
        sequence_output.push_str(&common_nuc_format(&record.seq));
        sequence_output.push('\n');
    }
    fs::write(&seq_file, sequence_output).map_err(|error| error.to_string())?;

    Ok(QuickGeneFamilyResult {
        q2s_table: q2s_table.to_string_lossy().into_owned(),
        id_set_file: id_set_file.to_string_lossy().into_owned(),
        seq_file: seq_file.to_string_lossy().into_owned(),
        ids: obtained,
    })
}

fn widget<T: IsA<gtk::glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Quick Gene Family Identification page is missing widget #{name}"))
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
    super::file_chooser::bind_entry_chooser(
        button,
        entry,
        window,
        if save {
            super::file_chooser::ChooserMode::Save
        } else {
            super::file_chooser::ChooserMode::Open
        },
        title,
    );
}

fn attach_drop_target(entry: &gtk::Entry, allow_directory: bool) {
    let drop_entry = entry.clone();
    let target = gtk::DropTarget::new(gio::File::static_type(), gtk::gdk::DragAction::COPY);
    target.connect_drop(move |_, value, _, _| {
        let Ok(file) = value.get::<gio::File>() else {
            return false;
        };
        let Some(path) = file.path() else {
            return false;
        };
        if path.is_dir() && !allow_directory {
            return false;
        }
        drop_entry.set_text(&path.to_string_lossy());
        true
    });
    entry.add_controller(target);
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let query_entry = widget::<gtk::Entry>(builder, "query_entry")?;
    let query_button = widget::<gtk::Button>(builder, "query_btn")?;
    let db_entry = widget::<gtk::Entry>(builder, "db_entry")?;
    let db_button = widget::<gtk::Button>(builder, "db_btn")?;
    let family_entry = widget::<gtk::Entry>(builder, "family_ids_entry")?;
    let family_button = widget::<gtk::Button>(builder, "family_ids_btn")?;
    let prefix_entry = widget::<gtk::Entry>(builder, "output_prefix_entry")?;
    let prefix_button = widget::<gtk::Button>(builder, "output_prefix_btn")?;
    let autofill_spin = widget::<gtk::SpinButton>(builder, "autofill_spin")?;
    let diamond_check = widget::<gtk::CheckButton>(builder, "use_diamond_check")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    diamond_check.set_active(false);
    diamond_check.set_tooltip_text(Some(
        "Use external DIAMOND blastp for both protein searches instead of in-process BLAST.",
    ));
    bind_file_chooser(
        &query_button,
        &query_entry,
        window,
        false,
        "Select Query Protein FASTA",
    );
    bind_file_chooser(
        &db_button,
        &db_entry,
        window,
        false,
        "Select Reference Protein FASTA",
    );
    bind_file_chooser(
        &family_button,
        &family_entry,
        window,
        false,
        "Select Reference Family ID List",
    );
    bind_file_chooser(
        &prefix_button,
        &prefix_entry,
        window,
        true,
        "Set Output Directory and Prefix",
    );
    attach_drop_target(&query_entry, false);
    attach_drop_target(&db_entry, false);
    attach_drop_target(&family_entry, false);
    attach_drop_target(&prefix_entry, true);

    let run_state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let query = query_entry.text().trim().to_string();
        let db_file = db_entry.text().trim().to_string();
        let family_ids = family_entry.text().trim().to_string();
        for (label, path) in [
            ("query", query.as_str()),
            ("reference", db_file.as_str()),
            ("family ID list", family_ids.as_str()),
        ] {
            if path.is_empty() || !Path::new(path).is_file() {
                append_log(
                    &log_view,
                    &format!(
                        "[{TOOL_LABEL}] Error: {label} file not found: {}",
                        if path.is_empty() { "(not set)" } else { path }
                    ),
                );
                return;
            }
        }
        let mut prefix = prefix_entry.text().trim().to_string();
        if prefix.is_empty() {
            prefix = default_output_prefix(&query, ".geneFamily");
        }
        let use_diamond = diamond_check.is_active();
        let auto_fill = autofill_spin.value() as i64;
        append_log(
            &log_view,
            &format!(
                "[{TOOL_LABEL}] Starting: {query} vs {db_file} -> {prefix} ({})",
                if use_diamond { "DIAMOND" } else { "BLASTP" }
            ),
        );

        let threads = max_threads();
        let query_for_worker = PathBuf::from(&query);
        let db_for_worker = PathBuf::from(&db_file);
        let family_for_worker = PathBuf::from(&family_ids);
        let prefix_for_worker = prefix.clone();
        let query_for_done = query.clone();
        let db_for_done = db_file.clone();
        let family_for_done = family_ids.clone();
        let result_view_for_done = result_view.clone();
        let log_view_for_update = log_view.clone();
        let log_view_for_done = log_view.clone();
        run_state.run_with_logs(
            move |logs| {
                quick_gene_family_identification(
                    &query_for_worker,
                    &db_for_worker,
                    &family_for_worker,
                    &prefix_for_worker,
                    threads,
                    use_diamond,
                    auto_fill,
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
                        &format!("# Quick Gene Family Identification\n\nError:\n{error}\n"),
                    );
                }
                Ok(stats) => {
                    let ids = stats.ids;
                    append_log(
                        &log_view_for_done,
                        &format!(
                            "[{TOOL_LABEL}] Finished: {} family member(s).",
                            ids.len()
                        ),
                    );
                    for path in [
                        stats.id_set_file.as_str(),
                        stats.seq_file.as_str(),
                        stats.q2s_table.as_str(),
                    ] {
                        append_log(
                            &log_view_for_done,
                            &format!("[{TOOL_LABEL}] Output: {path}"),
                        );
                    }
                    let joined: Vec<String> = ids.iter().take(50).cloned().collect();
                    let suffix = if ids.len() > 50 { " ..." } else { "" };
                    let preview = head_lines(
                        Path::new(&stats.q2s_table),
                        RESULT_PREVIEW_LINES,
                    );
                    set_result(
                        &result_view_for_done,
                        &format!(
                            "# Quick Gene Family Identification\nQuery: {query_for_done}\nReference: {db_for_done}\nFamily ID list: {family_for_done}\nMode: {}\nAuto-fill iterations: {auto_fill}\nFamily members: {}\nIDs: {}{suffix}\n\nOutput files:\n  {}\n  {}\n  {}\n\nResult preview (first 500 lines):\n{preview}\n",
                            if use_diamond { "DIAMOND" } else { "BLASTP" },
                            ids.len(),
                            joined.join(", "),
                            stats.id_set_file,
                            stats.seq_file,
                            stats.q2s_table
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

    fn fixture_dir() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/quick_gene_family")
    }

    fn test_dir(name: &str) -> PathBuf {
        let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "gntools-rs-quick-family-{}-{}-{}",
            std::process::id(),
            id,
            name
        ));
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn copy_inputs(work: &Path, fixture: &Path) {
        for name in ["db.fa", "query.fa", "family_ids.txt"] {
            fs::copy(fixture.join(name), work.join(name)).unwrap();
        }
    }

    #[test]
    fn quick_gene_family_matches_python_and_reuses_cache() {
        let work = test_dir("matches");
        let fixture = fixture_dir();
        copy_inputs(&work, &fixture);
        let query = work.join("query.fa");
        let db = work.join("db.fa");
        let family = work.join("family_ids.txt");
        let prefix = work.join("out");
        let prefix_text = prefix.to_string_lossy().into_owned();
        let mut logs = Vec::new();
        let result = quick_gene_family_identification(
            &query,
            &db,
            &family,
            &prefix_text,
            max_threads(),
            false,
            1,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(result.ids, vec!["outC".to_string(), "famA".to_string()]);
        assert_eq!(
            fs::read_to_string(&result.q2s_table).unwrap(),
            fs::read_to_string(fixture.join("out.q2s.tab.xls")).unwrap()
        );
        assert_eq!(
            fs::read_to_string(&result.id_set_file).unwrap(),
            fs::read_to_string(fixture.join("out.final.IDset.txt")).unwrap()
        );
        assert_eq!(
            fs::read_to_string(&result.seq_file).unwrap(),
            fs::read_to_string(fixture.join("out.final.Seq.fasta")).unwrap()
        );
        assert_eq!(
            fs::read(work.join("db.fa.s2s")).unwrap(),
            fs::read(fixture.join("db.fa.s2s")).unwrap()
        );
        assert!(work.join("db.fa.s2s.finished").is_file());
        for name in [
            "db.fa.TBtools.fa",
            "db.fa.TBtools.fa.fai",
            "query.fa.TBtools.fa",
            "query.fa.TBtools.fa.fai",
        ] {
            assert_eq!(
                fs::read(work.join(name)).unwrap(),
                fs::read(fixture.join(name)).unwrap(),
                "mismatch for {name}"
            );
        }
        assert!(
            logs.iter()
                .any(|line| line.starts_with("Original Faimily ID:"))
        );
        for message in [
            "Auto Fill Family Iteration Remain:1",
            "Skip the First Line:\tfamA\tfamB",
            "Min Target Protein Sim:94.59",
            "Add New ID to Target Family:outC",
            "Finally Obtain ID:['outC', 'famA']",
        ] {
            assert!(
                logs.iter().any(|line| line == message),
                "missing log line: {message}\nlogs: {logs:?}"
            );
        }

        let mut second_logs = Vec::new();
        let second = quick_gene_family_identification(
            &query,
            &db,
            &family,
            &prefix_text,
            max_threads(),
            false,
            1,
            &mut |message| second_logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(second.ids, result.ids);
        assert_eq!(
            fs::read_to_string(&second.q2s_table).unwrap(),
            fs::read_to_string(fixture.join("out.q2s.tab.xls")).unwrap()
        );
        for line in [
            "db.fa.s2s Exists.",
            "db.fa.s2s.finished Exists.",
            "Skip Subject 2 Subject Comparision...",
        ] {
            assert!(
                second_logs.iter().any(|message| message == line),
                "missing cached-run log: {line}"
            );
        }
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn quick_gene_family_validates_paths() {
        let work = test_dir("validation");
        let fixture = fixture_dir();
        copy_inputs(&work, &fixture);
        let query = work.join("query.fa");
        let db = work.join("db.fa");
        let family = work.join("family_ids.txt");
        assert_eq!(
            quick_gene_family_identification(
                &work.join("missing.fa"),
                &db,
                &family,
                "out",
                max_threads(),
                false,
                1,
                &mut |_| {},
            )
            .unwrap_err(),
            format!(
                "query protein FASTA does not exist: {}",
                work.join("missing.fa").display()
            )
        );
        assert_eq!(
            quick_gene_family_identification(
                &query,
                &db,
                &family,
                "",
                max_threads(),
                false,
                1,
                &mut |_| {},
            )
            .unwrap_err(),
            "out_prefix is required"
        );
        assert_eq!(
            quick_gene_family_identification(
                &query,
                &db,
                &family,
                &work.to_string_lossy(),
                max_threads(),
                false,
                1,
                &mut |_| {},
            )
            .unwrap_err(),
            "out_prefix must be a file prefix, not a directory"
        );
        let missing_parent = work.join("missing").join("out");
        assert_eq!(
            quick_gene_family_identification(
                &query,
                &db,
                &family,
                &missing_parent.to_string_lossy(),
                max_threads(),
                false,
                1,
                &mut |_| {},
            )
            .unwrap_err(),
            format!(
                "Output directory does not exist: {}",
                missing_parent.parent().unwrap().display()
            )
        );
        let _ = fs::remove_dir_all(work);
    }

    #[cfg(unix)]
    #[test]
    fn quick_gene_family_diamond_reads_diamond_tables() {
        use std::os::unix::fs::PermissionsExt;

        let work = test_dir("diamond");
        let fixture = fixture_dir();
        copy_inputs(&work, &fixture);
        let query = work.join("query.fa");
        let db = work.join("db.fa");
        let family = work.join("family_ids.txt");
        let prefix = work.join("out");
        let prefix_text = prefix.to_string_lossy().into_owned();
        let s2s = work.join("diamond_s2s.tsv");
        let q2s = work.join("diamond_q2s.tsv");
        fs::copy(fixture.join("diamond_s2s.tsv"), &s2s).unwrap();
        fs::copy(fixture.join("diamond_q2s.tsv"), &q2s).unwrap();
        let stub = work.join("diamond-stub");
        fs::write(
            &stub,
            format!(
                r#"#!/bin/sh
if [ "$1" = "makedb" ]; then
    exit 0
fi
if [ "$1" != "blastp" ]; then
    echo "unexpected DIAMOND stage: $1" >&2
    exit 8
fi
out=""
query=""
fmt=""
evalue=""
max_targets=""
while [ $# -gt 0 ]; do
    case "$1" in
        --out) out="$2"; shift 2 ;;
        --query) query="$2"; shift 2 ;;
        --outfmt) fmt="$2"; shift 2 ;;
        -e) evalue="$2"; shift 2 ;;
        --max-target-seqs) max_targets="$2"; shift 2 ;;
        *) shift ;;
    esac
done
if [ "$fmt" != "6" ] || [ "$evalue" != "1e-5" ] || [ "$max_targets" != "500" ]; then
    echo "unexpected DIAMOND arguments: outfmt=$fmt evalue=$evalue max=$max_targets" >&2
    exit 9
fi
case "$query" in
    */db.fa|db.fa) cp -- '{s2s}' "$out" ;;
    */query.fa|query.fa) cp -- '{q2s}' "$out" ;;
    *) echo "unexpected DIAMOND query: $query" >&2; exit 10 ;;
esac
"#,
                s2s = s2s.display(),
                q2s = q2s.display(),
            ),
        )
        .unwrap();
        let mut permissions = fs::metadata(&stub).unwrap().permissions();
        permissions.set_mode(0o755);
        fs::set_permissions(&stub, permissions).unwrap();

        let mut logs = Vec::new();
        let result = quick_gene_family_identification_with_program(
            &query,
            &db,
            &family,
            &prefix_text,
            max_threads(),
            true,
            1,
            &stub,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(result.ids, vec!["outC".to_string(), "famA".to_string()]);
        assert_eq!(
            fs::read(work.join("db.fa.s2s")).unwrap(),
            fs::read(&s2s).unwrap()
        );
        assert_eq!(
            fs::read(&result.q2s_table).unwrap(),
            fs::read(&q2s).unwrap()
        );
        assert_eq!(
            fs::read_to_string(&result.id_set_file).unwrap(),
            fs::read_to_string(fixture.join("out.final.IDset.txt")).unwrap()
        );
        assert_eq!(
            fs::read_to_string(&result.seq_file).unwrap(),
            fs::read_to_string(fixture.join("out.final.Seq.fasta")).unwrap()
        );
        assert!(work.join("db.fa.s2s.finished").is_file());
        assert!(
            logs.iter()
                .any(|message| message.starts_with("[DIAMOND] blastp:"))
        );
        let _ = fs::remove_dir_all(work);
    }
}
