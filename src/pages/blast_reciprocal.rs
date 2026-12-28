use std::collections::{HashMap, HashSet};
use std::ffi::OsString;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use gtk::prelude::*;
use losat::api::{Inputs, Program, Role, read_fasta, run_collect, run_makeblastdb, validate};

use super::RunState;
use super::blast_defaults::{
    BLASTDB_LOCK, RESULT_PREVIEW_LINES, apply_blast_defaults, evalue_text, head_lines, max_threads,
};
use super::blast_xml::{self, JavaHashMapOrder, python_float_repr};
use super::diamond::{self, OutputFormat};

const TOOL_LABEL: &str = "ReciprocalBlast";
const TABLE_MIN_QCOV: f64 = 0.0;
const TABLE_MAX_EVALUE: f64 = 1.0e-5;
const MAPPING_HEADER: &str = "Query_ID\tSubject_Rank\tSubject_ID\tBackward_Rank\tBackward_Query_ID\tStatus\tSubject_Evalue\tSubject_IdentityPercent\tSubject_BitScore\tSubject_WeightedCov\tBackward_Query_Evalue\tBackward_Query_IdentityPercent\tQuery_BitScore\tBackward_Query_WeightedCov";

static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

struct TempWorkspace {
    path: PathBuf,
}

impl TempWorkspace {
    fn new() -> Result<Self, String> {
        let mut last_error = None;
        for _ in 0..100 {
            let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
            let path = std::env::temp_dir().join(format!(
                "gntools-reciprocal-{}-{}",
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

#[derive(Debug, Clone)]
pub(crate) struct ReciprocalResult {
    pub(crate) status: String,
    pub(crate) out_prefix: String,
    pub(crate) query_vs_subject_xml: String,
    pub(crate) query_vs_subject_table: String,
    pub(crate) subject_vs_query_xml: String,
    pub(crate) subject_vs_query_table: String,
    pub(crate) mapping_table: String,
    pub(crate) use_diamond: bool,
    pub(crate) query_count: usize,
    pub(crate) hit_count: usize,
    pub(crate) mapping_rows: usize,
    pub(crate) error: String,
    pub(crate) id_converted_path: String,
    pub(crate) id_converted_rows: usize,
}

impl ReciprocalResult {
    fn new(prefix: &str, query: &Path, subject: &Path) -> Self {
        let query_name = query
            .file_name()
            .map(|name| name.to_string_lossy().into_owned())
            .unwrap_or_default();
        let subject_name = subject
            .file_name()
            .map(|name| name.to_string_lossy().into_owned())
            .unwrap_or_default();
        Self {
            status: "FAILED".to_string(),
            out_prefix: prefix.to_string(),
            query_vs_subject_xml: format!("{prefix}_{query_name}_vs_{subject_name}.xml"),
            query_vs_subject_table: format!(
                "{prefix}_{query_name}_vs_{subject_name}.TBtools.table.xls"
            ),
            subject_vs_query_xml: format!("{prefix}_{subject_name}_vs_{query_name}.xml"),
            subject_vs_query_table: format!(
                "{prefix}_{subject_name}_vs_{query_name}.TBtools.table.xls"
            ),
            mapping_table: format!(
                "{prefix}_{query_name}_and_{subject_name}.ID.Mapping.Result.xls"
            ),
            use_diamond: false,
            query_count: 0,
            hit_count: 0,
            mapping_rows: 0,
            error: String::new(),
            id_converted_path: String::new(),
            id_converted_rows: 0,
        }
    }
}

#[derive(Clone, Debug)]
struct SelfHit {
    hit_id: String,
    hit_accession: String,
    query_cov: String,
    min_evalue: String,
    max_identity: String,
    max_bits: String,
}

#[derive(Clone, Debug)]
struct SelfIteration {
    query_def: String,
    hits: Vec<SelfHit>,
}

fn java_trim(text: &str) -> String {
    text.trim_matches(|character: char| character <= ' ')
        .to_string()
}

fn first_token(text: &str) -> String {
    if text.starts_with(|character: char| character.is_ascii_whitespace()) {
        return String::new();
    }
    text.split_ascii_whitespace()
        .next()
        .unwrap_or("")
        .to_string()
}

fn dirname_python(text: &str) -> String {
    super::python_stem::python_dirname(text)
}

fn basename_python(text: &str) -> String {
    super::python_stem::python_basename(text).to_string()
}

fn python_split_ext(text: &str) -> (String, String) {
    let (base, extension) = super::python_stem::python_splitext(text);
    (base.to_string(), extension.to_string())
}

pub(crate) fn default_output_prefix(query: &str, suffix: &str) -> String {
    let directory = dirname_python(query);
    let directory = if directory.is_empty() {
        ".".to_string()
    } else {
        directory
    };
    let stem = python_split_ext(&basename_python(query)).0;
    Path::new(&directory)
        .join(format!("{stem}{suffix}"))
        .to_string_lossy()
        .into_owned()
}

fn java_split_tab(line: &str) -> Vec<String> {
    let mut parts: Vec<String> = line.split('\t').map(str::to_string).collect();
    while parts.last().is_some_and(String::is_empty) {
        parts.pop();
    }
    parts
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

fn parse_float(text: &str) -> Result<f64, String> {
    text.trim()
        .parse::<f64>()
        .map_err(|_| format!("could not convert string to float: {text:?}"))
}

fn read_fasta_records(path: &Path) -> Result<Vec<(String, String)>, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let mut records = Vec::new();
    let mut header: Option<String> = None;
    let mut sequence = String::new();
    let mut started = false;
    for line in text.lines() {
        if line.is_empty() || line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        if line.starts_with('>') {
            let trimmed = java_trim(line);
            if started {
                records.push((
                    header.take().unwrap_or_default(),
                    std::mem::take(&mut sequence),
                ));
            }
            header = Some(trimmed[1..].to_string());
            started = true;
            sequence.clear();
        } else if !started {
            header = Some(java_trim(line));
            started = true;
            sequence.clear();
        } else {
            sequence.push_str(line);
            sequence.push('\n');
        }
    }
    if started {
        records.push((header.unwrap_or_default(), sequence));
    }
    Ok(records)
}

fn fasta_query_ids(path: &Path) -> Result<Vec<String>, String> {
    Ok(read_fasta_records(path)?
        .into_iter()
        .map(|(header, _)| first_token(&header))
        .collect())
}

fn extract_fasta(ids: &HashSet<String>, source: &Path, destination: &Path) -> Result<(), String> {
    let records = read_fasta_records(source)?;
    let mut output = String::new();
    for (header, sequence) in records {
        if !ids.contains(&first_token(&header)) {
            continue;
        }
        output.push('>');
        output.push_str(&header);
        output.push('\n');
        output.push_str(&sequence);
    }
    fs::write(destination, output).map_err(|error| error.to_string())
}

fn guess_is_nucl(path: &Path) -> bool {
    let Ok(records) = read_fasta_records(path) else {
        return false;
    };
    let Some((_, sequence)) = records.first() else {
        return false;
    };
    let sequence: String = sequence
        .chars()
        .filter(|character| *character != '\n' && *character != '\r')
        .collect();
    if sequence.is_empty() {
        return false;
    }
    let length = sequence.chars().count();
    let mut limit = 2000usize.min(length.saturating_sub(1));
    if limit == 0 {
        limit = length;
    }
    let sample: String = sequence.chars().take(limit).collect();
    let mut total = 0usize;
    let mut nucleotide = 0usize;
    for character in sample.chars() {
        if character == '-' {
            continue;
        }
        total += 1;
        if "ACGTUNacgtun".contains(character) {
            nucleotide += 1;
        }
    }
    total > 0 && nucleotide as f64 / total as f64 >= 0.8
}

fn select_program(query: &Path, subject: &Path) -> Program {
    match (guess_is_nucl(query), guess_is_nucl(subject)) {
        (true, true) => Program::Blastn,
        (true, false) => Program::Blastx,
        (false, true) => Program::Tblastn,
        (false, false) => Program::Blastp,
    }
}

fn blastdb_type(program: Program) -> &'static str {
    match program {
        Program::Blastn | Program::Tblastn => "nucl",
        _ => "prot",
    }
}

fn run_search(
    query_path: &Path,
    subject_path: &Path,
    out_xml: &Path,
    evalue: &str,
    threads: usize,
    log: &mut dyn FnMut(&str),
) -> Result<(), String> {
    let program = select_program(query_path, subject_path);
    let workspace = TempWorkspace::new()?;
    let subject_text = subject_path.to_string_lossy().into_owned();
    let db_name = format!("{}.TBtoolsDB", basename_python(&subject_text));
    let db_path = workspace.join(&db_name);
    let db_path_text = db_path.to_string_lossy().into_owned();
    let mut stdout = Vec::new();
    let mut stderr = Vec::new();
    let makeblastdb_args = [
        "-blastdb_version",
        "4",
        "-in",
        subject_text.as_str(),
        "-input_type",
        "fasta",
        "-dbtype",
        blastdb_type(program),
        "-out",
        db_path_text.as_str(),
        "-parse_seqids",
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
    let search_args = [
        "-num_threads",
        threads_text.as_str(),
        "-evalue",
        evalue,
        "-max_target_seqs",
        "500",
    ];
    let search = validate(program, &search_args).map_err(|error| error.to_string())?;
    let _lock = BLASTDB_LOCK
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    let _blastdb = BlastdbGuard::new(workspace.path());
    log(&format!(
        "[BLAST] {} (in-process): query={} subject={}",
        program.name(),
        query_path.display(),
        subject_path.display()
    ));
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
    fs::write(out_xml, &report.bytes).map_err(|error| error.to_string())
}

fn run_comparison(
    query_path: &Path,
    subject_path: &Path,
    out_xml: &Path,
    evalue: &str,
    threads: usize,
    use_diamond: bool,
    diamond_program: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<(), String> {
    if !use_diamond {
        return run_search(query_path, subject_path, out_xml, evalue, threads, log);
    }
    if guess_is_nucl(query_path) || guess_is_nucl(subject_path) {
        return Err("DIAMOND mode requires protein query and subject FASTA sequences".to_string());
    }
    diamond::blastp(
        diamond_program,
        query_path,
        subject_path,
        out_xml,
        threads,
        500,
        evalue,
        OutputFormat::Xml,
        log,
    )
}

fn write_self_table(xml_path: &Path, table_path: &Path) -> Result<(), String> {
    let bytes = fs::read(xml_path).map_err(|error| error.to_string())?;
    let xml = blast_xml::parse(&bytes)?;
    let (table, _rows) = xml.tb_table(&mut |_| {})?;
    fs::write(table_path, table.as_bytes()).map_err(|error| error.to_string())
}

fn read_self_table(path: &Path) -> Result<Vec<SelfIteration>, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let mut by_query: HashMap<String, SelfIteration> = HashMap::new();
    let mut order = Vec::new();
    for line in text.lines() {
        if line.is_empty() {
            continue;
        }
        let info = java_split_tab(line);
        if info.len() < 18 {
            continue;
        }
        let query_def = info[0].clone();
        if query_def == "Query_def" {
            continue;
        }
        let Ok(weight_cov) = info[6].trim().parse::<f64>() else {
            continue;
        };
        let Ok(max_evalue) = info[9].trim().parse::<f64>() else {
            continue;
        };
        if weight_cov < TABLE_MIN_QCOV || max_evalue > TABLE_MAX_EVALUE {
            continue;
        }
        let hit = SelfHit {
            hit_id: info[2].clone(),
            hit_accession: info[4].clone(),
            query_cov: info[6].clone(),
            min_evalue: info[7].clone(),
            max_identity: info[14].clone(),
            max_bits: info[17].clone(),
        };
        if let Some(iteration) = by_query.get_mut(&query_def) {
            iteration.hits.push(hit);
        } else {
            by_query.insert(
                query_def.clone(),
                SelfIteration {
                    query_def: query_def.clone(),
                    hits: vec![hit],
                },
            );
            order.push(query_def);
        }
    }
    let mut map_order = JavaHashMapOrder::new();
    for key in order {
        map_order.add(key);
    }
    let mut iterations = Vec::new();
    for key in map_order.keys() {
        if let Some(iteration) = by_query.remove(&key) {
            iterations.push(iteration);
        }
    }
    Ok(iterations)
}

fn python_take(hits: &[SelfHit], retain: i64) -> &[SelfHit] {
    if retain >= 0 {
        let count = (retain as usize).min(hits.len());
        &hits[..count]
    } else {
        let remove = retain.unsigned_abs() as usize;
        let end = hits.len().saturating_sub(remove);
        &hits[..end]
    }
}

fn reciprocal_subject_id(hit: &SelfHit, use_diamond: bool) -> String {
    if use_diamond {
        return hit.hit_id.clone();
    }
    let prefix = format!("ref|{}.", hit.hit_accession);
    if hit.hit_id.starts_with(&prefix) {
        if let Some(rest) = hit.hit_id.strip_prefix("ref|") {
            if let Some(end) = rest.find('|') {
                return rest[..end].to_string();
            }
        }
        return hit.hit_id.clone();
    }
    hit.hit_accession.clone()
}

fn run_reciprocal_pipeline(
    result: &mut ReciprocalResult,
    query: &Path,
    subject: &Path,
    query_ids: &[String],
    evalue: &str,
    min_identity: f64,
    min_weighted_coverage: f64,
    retain_best_hit: i64,
    threads: usize,
    use_diamond: bool,
    diamond_program: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<(), String> {
    let query_vs_subject_xml = result.query_vs_subject_xml.clone();
    let query_vs_subject_table = result.query_vs_subject_table.clone();
    let subject_vs_query_xml = result.subject_vs_query_xml.clone();
    let subject_vs_query_table = result.subject_vs_query_table.clone();
    let mapping_table = result.mapping_table.clone();

    run_comparison(
        query,
        subject,
        Path::new(&query_vs_subject_xml),
        evalue,
        threads,
        use_diamond,
        diamond_program,
        log,
    )?;
    write_self_table(
        Path::new(&query_vs_subject_xml),
        Path::new(&query_vs_subject_table),
    )?;
    let forward_iterations = read_self_table(Path::new(&query_vs_subject_table))?;
    let mut query_to_multi_subject: HashMap<String, Vec<SelfHit>> = HashMap::new();
    let mut subject_hit_ids = Vec::new();
    for iteration in forward_iterations {
        let query_id = first_token(&iteration.query_def);
        for hit in python_take(&iteration.hits, retain_best_hit) {
            let max_identity = parse_float(&hit.max_identity)?;
            let query_cov = parse_float(&hit.query_cov)?;
            if max_identity < min_identity {
                continue;
            }
            if query_cov < min_weighted_coverage {
                continue;
            }
            let subject_hit_id = reciprocal_subject_id(hit, use_diamond);
            subject_hit_ids.push(subject_hit_id);
            query_to_multi_subject
                .entry(query_id.clone())
                .or_default()
                .push(hit.clone());
        }
    }
    result.query_count = query_ids.len();
    result.hit_count = subject_hit_ids.len();
    if subject_hit_ids.is_empty() {
        result.error = format!(
            "==========\n================= See Following Info ======================\n1. No hits with high quality with minIdentity>={} weightedCov>={}\n2. Please check it in file [{}]\n3. Possible solution : Set minIdentify,minWeightCov to smaller values.",
            python_float_repr(min_identity),
            python_float_repr(min_weighted_coverage),
            query_vs_subject_table
        );
        return Ok(());
    }
    let id_set: HashSet<String> = subject_hit_ids.iter().cloned().collect();
    let subset_workspace = TempWorkspace::new()?;
    let subset_path = subset_workspace.join("TBtools.subjectSubset");
    extract_fasta(&id_set, subject, &subset_path)?;
    run_comparison(
        &subset_path,
        query,
        Path::new(&subject_vs_query_xml),
        evalue,
        threads,
        use_diamond,
        diamond_program,
        log,
    )?;
    write_self_table(
        Path::new(&subject_vs_query_xml),
        Path::new(&subject_vs_query_table),
    )?;
    let reverse_iterations = read_self_table(Path::new(&subject_vs_query_table))?;
    let mut subject_to_multi_query: HashMap<String, Vec<SelfHit>> = HashMap::new();
    for iteration in reverse_iterations {
        let query_id = first_token(&iteration.query_def);
        for hit in python_take(&iteration.hits, retain_best_hit) {
            if parse_float(&hit.max_identity)? < min_identity {
                continue;
            }
            subject_to_multi_query
                .entry(query_id.clone())
                .or_default()
                .push(hit.clone());
        }
    }
    let rows = write_mapping(
        Path::new(&mapping_table),
        query_ids,
        &query_to_multi_subject,
        &subject_to_multi_query,
        use_diamond,
    )?;
    result.mapping_rows = rows;
    result.status = "SUCCESS".to_string();
    Ok(())
}

fn write_mapping(
    path: &Path,
    query_ids: &[String],
    query_to_multi_subject: &HashMap<String, Vec<SelfHit>>,
    subject_to_multi_query: &HashMap<String, Vec<SelfHit>>,
    use_diamond: bool,
) -> Result<usize, String> {
    let mut output = String::from(MAPPING_HEADER);
    output.push('\n');
    let mut rows = 0usize;
    for query_id in query_ids {
        let Some(subjects) = query_to_multi_subject.get(query_id) else {
            output.push_str(&format!("{query_id}\t0\tNo_Hit\t0\tNo_Hit\tMiss\t\t"));
            output.push_str("null\tnull\tnull\tnull\tnull\tnull\tnull\tnull\n");
            rows += 1;
            continue;
        };
        let mut query_count = 1usize;
        for cur_subject in subjects {
            let subject_id = reciprocal_subject_id(cur_subject, use_diamond);
            if let Some(returned_queries) = subject_to_multi_query.get(&subject_id) {
                let mut subject_count = 1usize;
                for cur_return in returned_queries {
                    let query_hit_accession = reciprocal_subject_id(cur_return, use_diamond);
                    let status = if query_id == &query_hit_accession {
                        "Hit"
                    } else {
                        "Miss"
                    };
                    output.push_str(&format!(
                        "{query_id}\t{query_count}\t{subject_id}\t{subject_count}\t{query_hit_accession}\t{status}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                        cur_subject.min_evalue,
                        cur_subject.max_identity,
                        cur_subject.max_bits,
                        cur_subject.query_cov,
                        cur_return.min_evalue,
                        cur_return.max_identity,
                        cur_return.max_bits,
                        cur_return.query_cov
                    ));
                    rows += 1;
                    subject_count += 1;
                }
                query_count += 1;
            } else {
                output.push_str(&format!(
                    "{query_id}\t{query_count}\t{subject_id}\t0\tNo_Hit\tMiss\t{}\t{}\t{}\t{}\tnull\tnull\tnull\tnull\n",
                    cur_subject.min_evalue,
                    cur_subject.max_identity,
                    cur_subject.max_bits,
                    cur_subject.query_cov
                ));
                rows += 1;
                query_count += 1;
            }
        }
    }
    fs::write(path, output).map_err(|error| error.to_string())?;
    Ok(rows)
}

pub(crate) fn reciprocal_blast(
    query_fasta: &Path,
    subject_fasta: &Path,
    out_prefix: &str,
    threads: usize,
    evalue: &str,
    min_identity: &str,
    min_weighted_coverage: &str,
    retain_best_hit: &str,
    use_diamond: bool,
    log: &mut dyn FnMut(&str),
) -> Result<ReciprocalResult, String> {
    let diamond_program = if use_diamond {
        diamond::program()
    } else {
        PathBuf::from("diamond")
    };
    reciprocal_blast_with_program(
        query_fasta,
        subject_fasta,
        out_prefix,
        threads,
        evalue,
        min_identity,
        min_weighted_coverage,
        retain_best_hit,
        use_diamond,
        &diamond_program,
        log,
    )
}

#[allow(clippy::too_many_arguments)]
fn reciprocal_blast_with_program(
    query_fasta: &Path,
    subject_fasta: &Path,
    out_prefix: &str,
    threads: usize,
    evalue: &str,
    min_identity: &str,
    min_weighted_coverage: &str,
    retain_best_hit: &str,
    use_diamond: bool,
    diamond_program: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<ReciprocalResult, String> {
    let query = require_file(query_fasta, "query FASTA")?;
    let subject = require_file(subject_fasta, "subject FASTA")?;
    if out_prefix.is_empty() {
        return Err("out_prefix is required".to_string());
    }
    if Path::new(out_prefix).is_dir() {
        return Err("out_prefix must be a file prefix, not a directory".to_string());
    }
    let evalue_number = parse_float(evalue)?;
    let _ = evalue_number;
    let min_identity_text = if min_identity.trim().is_empty() {
        "0.0".to_string()
    } else {
        min_identity.to_string()
    };
    let min_identity_value = parse_float(&min_identity_text)?;
    let min_weighted_coverage_text = if min_weighted_coverage.trim().is_empty() {
        "0.33".to_string()
    } else {
        min_weighted_coverage.to_string()
    };
    let min_weighted_coverage_value = parse_float(&min_weighted_coverage_text)?;
    let retain_best_hit_value = if retain_best_hit.trim().is_empty() {
        1i64
    } else {
        retain_best_hit
            .trim()
            .parse::<i64>()
            .map_err(|_| format!("invalid literal for int() with base 10: {retain_best_hit:?}"))?
    };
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
    let mut result = ReciprocalResult::new(out_prefix, query, subject);
    result.use_diamond = use_diamond;
    let query_ids = fasta_query_ids(query)?;
    let outcome = run_reciprocal_pipeline(
        &mut result,
        query,
        subject,
        &query_ids,
        evalue,
        min_identity_value,
        min_weighted_coverage_value,
        retain_best_hit_value,
        threads,
        use_diamond,
        diamond_program,
        log,
    );
    match outcome {
        Ok(()) => Ok(result),
        Err(error) => {
            result.error = error;
            Ok(result)
        }
    }
}

pub(crate) fn best_id_converter(
    query_fasta: &Path,
    subject_fasta: &Path,
    out_prefix: &str,
    threads: usize,
    use_diamond: bool,
    log: &mut dyn FnMut(&str),
) -> Result<ReciprocalResult, String> {
    let diamond_program = if use_diamond {
        diamond::program()
    } else {
        PathBuf::from("diamond")
    };
    best_id_converter_with_program(
        query_fasta,
        subject_fasta,
        out_prefix,
        threads,
        use_diamond,
        &diamond_program,
        log,
    )
}

#[allow(clippy::too_many_arguments)]
fn best_id_converter_with_program(
    query_fasta: &Path,
    subject_fasta: &Path,
    out_prefix: &str,
    threads: usize,
    use_diamond: bool,
    diamond_program: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<ReciprocalResult, String> {
    let mut result = reciprocal_blast_with_program(
        query_fasta,
        subject_fasta,
        out_prefix,
        threads,
        "1e-5",
        "0",
        "0.33",
        "5",
        use_diamond,
        diamond_program,
        log,
    )?;
    if result.status != "SUCCESS" {
        return Ok(result);
    }
    let mapping_text =
        fs::read_to_string(&result.mapping_table).map_err(|error| error.to_string())?;
    let lines: Vec<&str> = mapping_text.lines().collect();
    let quality_order = ["Excellent", "Good", "Average", "Fair", "Poor"];
    let mut seen: HashSet<String> = HashSet::new();
    let mut output = String::from("Query_ID\tSubject_ID\tQuality\n");
    let mut rows = 0usize;
    for level in quality_order {
        for line in &lines {
            let columns: Vec<&str> = line.split('\t').collect();
            if columns.is_empty() || columns[0] == "Query_ID" || columns.len() < 6 {
                continue;
            }
            let flag = if columns[5] == "Hit" {
                if columns[1] == "1" && columns[3] == "1" {
                    "Excellent"
                } else if columns[1] == "1" {
                    "Good"
                } else if columns[3] == "1" {
                    "Average"
                } else {
                    "Fair"
                }
            } else {
                "Poor"
            };
            if flag != level || seen.contains(columns[0]) {
                continue;
            }
            seen.insert(columns[0].to_string());
            output.push_str(&format!("{}\t{}\t{}\n", columns[0], columns[2], flag));
            rows += 1;
        }
    }
    let id_converted_path = format!("{out_prefix}.IDconverted.Result.xls");
    fs::write(&id_converted_path, output.as_bytes()).map_err(|error| error.to_string())?;
    result.id_converted_path = id_converted_path;
    result.id_converted_rows = rows;
    Ok(result)
}

fn widget<T: IsA<gtk::glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Reciprocal BLAST page is missing widget #{name}"))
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

fn attach_drop_target(entry: &gtk::Entry, is_output: bool) {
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
        if path.is_dir() && !is_output {
            return false;
        }
        drop_entry.set_text(&path.to_string_lossy());
        true
    });
    entry.add_controller(target);
}

fn build_result_text(stats: &ReciprocalResult, query: &str, subject: &str) -> String {
    let mut lines = vec![
        "# Reciprocal BLAST".to_string(),
        format!("Status: {}", stats.status),
        format!(
            "Mode: {}",
            if stats.use_diamond {
                "DIAMOND"
            } else {
                "BLAST"
            }
        ),
        format!("Query: {query}"),
        format!("Subject: {subject}"),
        format!("Output prefix: {}", stats.out_prefix),
        format!("Query sequences: {}", stats.query_count),
        format!("Reciprocal hits: {}", stats.hit_count),
        format!("Mapping rows: {}", stats.mapping_rows),
    ];
    if !stats.error.is_empty() {
        lines.push(format!("Error: {}", stats.error));
    }
    lines.push(String::new());
    lines.push("Output files:".to_string());
    for path in [
        &stats.query_vs_subject_xml,
        &stats.query_vs_subject_table,
        &stats.subject_vs_query_xml,
        &stats.subject_vs_query_table,
        &stats.mapping_table,
    ] {
        lines.push(format!("  {path}"));
    }
    lines.push(String::new());
    lines.push("Result preview (first 500 lines of the mapping table):".to_string());
    lines.push(head_lines(
        Path::new(&stats.mapping_table),
        RESULT_PREVIEW_LINES,
    ));
    format!("{}\n", lines.join("\n"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let query_entry = widget::<gtk::Entry>(builder, "query_fasta_entry")?;
    let query_button = widget::<gtk::Button>(builder, "query_fasta_btn")?;
    let subject_entry = widget::<gtk::Entry>(builder, "subject_fasta_entry")?;
    let subject_button = widget::<gtk::Button>(builder, "subject_fasta_btn")?;
    let prefix_entry = widget::<gtk::Entry>(builder, "output_prefix_entry")?;
    let prefix_button = widget::<gtk::Button>(builder, "output_prefix_btn")?;
    let evalue_entry = widget::<gtk::Entry>(builder, "evalue_entry")?;
    let identity_entry = widget::<gtk::Entry>(builder, "min_identity_entry")?;
    let coverage_entry = widget::<gtk::Entry>(builder, "min_coverage_entry")?;
    let retain_entry = widget::<gtk::Entry>(builder, "retain_hits_entry")?;
    let diamond_check = widget::<gtk::CheckButton>(builder, "use_diamond_check")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    apply_blast_defaults(Some(&evalue_entry), None, None);
    diamond_check.set_active(false);
    diamond_check.set_tooltip_text(Some(
        "Use external DIAMOND blastp for protein sequences. DNA searches use BLAST.",
    ));
    bind_file_chooser(
        &query_button,
        &query_entry,
        window,
        false,
        "Select Query FASTA File",
    );
    bind_file_chooser(
        &subject_button,
        &subject_entry,
        window,
        false,
        "Select Subject FASTA File",
    );
    bind_file_chooser(
        &prefix_button,
        &prefix_entry,
        window,
        true,
        "Set Output Directory and Prefix",
    );
    attach_drop_target(&query_entry, false);
    attach_drop_target(&subject_entry, false);
    attach_drop_target(&prefix_entry, true);

    let run_state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let query = query_entry.text().trim().to_string();
        let subject = subject_entry.text().trim().to_string();
        let mut prefix = prefix_entry.text().trim().to_string();
        if query.is_empty() || !Path::new(&query).is_file() {
            append_log(
                &log_view,
                &format!(
                    "[{TOOL_LABEL}] Error: query FASTA not found: {}",
                    if query.is_empty() {
                        "(not set)"
                    } else {
                        &query
                    }
                ),
            );
            return;
        }
        if subject.is_empty() || !Path::new(&subject).is_file() {
            append_log(
                &log_view,
                &format!(
                    "[{TOOL_LABEL}] Error: subject FASTA not found: {}",
                    if subject.is_empty() {
                        "(not set)"
                    } else {
                        &subject
                    }
                ),
            );
            return;
        }
        if prefix.is_empty() {
            prefix = default_output_prefix(&query, ".reciprocal");
        }
        let use_diamond = diamond_check.is_active();
        append_log(
            &log_view,
            &format!(
                "[{TOOL_LABEL}] Starting: {query} vs {subject} -> {prefix} ({})",
                if use_diamond { "DIAMOND" } else { "BLAST" }
            ),
        );
        let evalue = evalue_text(&evalue_entry);
        let min_identity = identity_entry.text().trim().to_string();
        let min_coverage = coverage_entry.text().trim().to_string();
        let retain = retain_entry.text().trim().to_string();
        let threads = max_threads();
        let query_for_worker = PathBuf::from(&query);
        let subject_for_worker = PathBuf::from(&subject);
        let prefix_for_worker = prefix.clone();
        let query_for_done = query.clone();
        let subject_for_done = subject.clone();
        let result_view_for_done = result_view.clone();
        let log_view_for_update = log_view.clone();
        let log_view_for_done = log_view.clone();
        run_state.run_with_logs(
            move |logs| {
                reciprocal_blast(
                    &query_for_worker,
                    &subject_for_worker,
                    &prefix_for_worker,
                    threads,
                    &evalue,
                    &min_identity,
                    &min_coverage,
                    &retain,
                    use_diamond,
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
                        &format!("# Reciprocal BLAST\n\nError:\n{error}\n"),
                    );
                }
                Ok(stats) => {
                    append_log(
                        &log_view_for_done,
                        &format!(
                            "[{TOOL_LABEL}] {}: {} query(s), {} hit(s), {} mapping row(s).",
                            stats.status, stats.query_count, stats.hit_count, stats.mapping_rows
                        ),
                    );
                    for path in [
                        &stats.query_vs_subject_table,
                        &stats.subject_vs_query_table,
                        &stats.mapping_table,
                    ] {
                        append_log(
                            &log_view_for_done,
                            &format!("[{TOOL_LABEL}] Output: {path}"),
                        );
                    }
                    set_result(
                        &result_view_for_done,
                        &build_result_text(&stats, &query_for_done, &subject_for_done),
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
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/reciprocal_blast")
    }

    fn test_dir(name: &str) -> PathBuf {
        let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "gntools-rs-reciprocal-{}-{}-{}",
            std::process::id(),
            id,
            name
        ));
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn reciprocal_outputs_match_python_for_dna_and_protein() {
        for label in ["dna", "prot"] {
            let work = test_dir(label);
            let fixture = fixture_dir();
            let query = work.join(format!("{label}_query.fa"));
            let subject = work.join(format!("{label}_subject.fa"));
            fs::copy(fixture.join(format!("{label}_query.fa")), &query).unwrap();
            fs::copy(fixture.join(format!("{label}_subject.fa")), &subject).unwrap();
            let prefix = work.join("case");
            let prefix_text = prefix.to_string_lossy().into_owned();
            let result = reciprocal_blast(
                &query,
                &subject,
                &prefix_text,
                max_threads(),
                "1e-5",
                "0",
                "0.33",
                "1",
                false,
                &mut |_| {},
            )
            .unwrap();
            assert_eq!(result.status, "SUCCESS", "{label}: {}", result.error);
            assert_eq!(result.query_count, 2);
            assert_eq!(result.hit_count, 2);
            assert_eq!(result.mapping_rows, 2);
            for field in [
                &result.query_vs_subject_table,
                &result.subject_vs_query_table,
                &result.mapping_table,
            ] {
                let expected_name = Path::new(field).file_name().unwrap().to_string_lossy();
                let expected = fixture.join(expected_name.as_ref());
                assert_eq!(
                    fs::read_to_string(field).unwrap(),
                    fs::read_to_string(&expected).unwrap(),
                    "mismatch for {}",
                    Path::new(field).display()
                );
            }
            assert!(Path::new(&result.query_vs_subject_xml).is_file());
            assert!(Path::new(&result.subject_vs_query_xml).is_file());
            let _ = fs::remove_dir_all(work);
        }
    }

    #[test]
    fn best_id_conversion_matches_python() {
        for label in ["dna", "prot"] {
            let work = test_dir(&format!("bestid-{label}"));
            let fixture = fixture_dir();
            let query = work.join(format!("{label}_query.fa"));
            let subject = work.join(format!("{label}_subject.fa"));
            fs::copy(fixture.join(format!("{label}_query.fa")), &query).unwrap();
            fs::copy(fixture.join(format!("{label}_subject.fa")), &subject).unwrap();
            let prefix = work.join(format!("bestid_{label}"));
            let prefix_text = prefix.to_string_lossy().into_owned();
            let result = best_id_converter(
                &query,
                &subject,
                &prefix_text,
                max_threads(),
                false,
                &mut |_| {},
            )
            .unwrap();
            assert_eq!(result.status, "SUCCESS", "{label}: {}", result.error);
            assert_eq!(result.id_converted_rows, 2);
            let expected = fixture.join(format!("bestid_{label}.IDconverted.Result.xls"));
            assert_eq!(
                fs::read_to_string(&result.id_converted_path).unwrap(),
                fs::read_to_string(expected).unwrap()
            );
            let _ = fs::remove_dir_all(work);
        }
    }

    #[cfg(unix)]
    fn write_diamond_stub(work: &Path, forward: &Path, reverse: &Path) -> PathBuf {
        use std::os::unix::fs::PermissionsExt;

        let stub = work.join("diamond-stub");
        let script = format!(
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
if [ "$fmt" != "5" ] || [ "$evalue" != "1e-5" ] || [ "$max_targets" != "500" ]; then
    echo "unexpected DIAMOND arguments: outfmt=$fmt evalue=$evalue max=$max_targets" >&2
    exit 9
fi
case "$query" in
    *prot_query.fa) cp -- '{forward}' "$out" ;;
    *TBtools.subjectSubset) cp -- '{reverse}' "$out" ;;
    *) echo "unexpected DIAMOND query: $query" >&2; exit 10 ;;
esac
"#,
            forward = forward.display(),
            reverse = reverse.display()
        );
        fs::write(&stub, script).unwrap();
        let mut permissions = fs::metadata(&stub).unwrap().permissions();
        permissions.set_mode(0o755);
        fs::set_permissions(&stub, permissions).unwrap();
        stub
    }

    #[cfg(unix)]
    fn copy_diamond_case(work: &Path, fixture: &Path) -> (PathBuf, PathBuf, PathBuf) {
        let query = work.join("prot_query.fa");
        let subject = work.join("prot_subject.fa");
        fs::copy(fixture.join("prot_query.fa"), &query).unwrap();
        fs::copy(fixture.join("prot_subject.fa"), &subject).unwrap();
        fs::copy(
            fixture.join("diamond_query_vs_subject.xml"),
            work.join("forward.xml"),
        )
        .unwrap();
        fs::copy(
            fixture.join("diamond_subject_vs_query.xml"),
            work.join("reverse.xml"),
        )
        .unwrap();
        let stub = write_diamond_stub(work, &work.join("forward.xml"), &work.join("reverse.xml"));
        (query, subject, stub)
    }

    #[cfg(unix)]
    #[test]
    fn reciprocal_diamond_pipeline_uses_external_diamond() {
        let work = test_dir("diamond");
        let fixture = fixture_dir();
        let (query, subject, stub) = copy_diamond_case(&work, &fixture);
        let prefix = work.join("diamond");
        let prefix_text = prefix.to_string_lossy().into_owned();
        let result = reciprocal_blast_with_program(
            &query,
            &subject,
            &prefix_text,
            max_threads(),
            "1e-5",
            "0",
            "0.33",
            "1",
            true,
            &stub,
            &mut |_| {},
        )
        .unwrap();
        assert_eq!(result.status, "SUCCESS", "{}", result.error);
        assert!(result.use_diamond);
        assert_eq!(result.query_count, 2);
        assert_eq!(result.hit_count, 2);
        assert_eq!(result.mapping_rows, 2);
        let mapping = fs::read_to_string(&result.mapping_table).unwrap();
        assert!(mapping.contains("p1\t1\tps1\t1\tp1\tHit"), "{mapping}");
        assert!(mapping.contains("p2\t1\tps2\t1\tp2\tHit"), "{mapping}");
        assert!(Path::new(&result.query_vs_subject_xml).is_file());
        assert!(Path::new(&result.subject_vs_query_xml).is_file());
        let _ = fs::remove_dir_all(work);
    }

    #[cfg(unix)]
    #[test]
    fn best_id_diamond_conversion_uses_external_diamond() {
        let work = test_dir("diamond-bestid");
        let fixture = fixture_dir();
        let (query, subject, stub) = copy_diamond_case(&work, &fixture);
        let prefix = work.join("diamond_bestid");
        let prefix_text = prefix.to_string_lossy().into_owned();
        let result = best_id_converter_with_program(
            &query,
            &subject,
            &prefix_text,
            max_threads(),
            true,
            &stub,
            &mut |_| {},
        )
        .unwrap();
        assert_eq!(result.status, "SUCCESS", "{}", result.error);
        assert!(result.use_diamond);
        assert_eq!(result.id_converted_rows, 2);
        let converted = fs::read_to_string(&result.id_converted_path).unwrap();
        assert!(converted.contains("p1\tps1\tExcellent"), "{converted}");
        assert!(converted.contains("p2\tps2\tExcellent"), "{converted}");
        let _ = fs::remove_dir_all(work);
    }
}
