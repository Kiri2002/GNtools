use std::cell::Cell;
use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::rc::Rc;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::{Duration, SystemTime, UNIX_EPOCH};

use flate2::read::GzDecoder;
use gtk::glib;
use regex::Regex;

use super::blast_defaults::{detect_fasta_type_default, max_threads};
use super::fasta_id_utils::{format_fasta_record, parse_fasta_text, read_fasta_file};
use super::fasta_stats::detect_seq_type;
use super::go_common::OrderedMap;
use super::ncbi_utils::{config_value, home_dir};
use super::orf_utils::translate_sequence;
use super::table_cast::py_splitlines;
use super::web_utils::http_get_text;

pub(crate) const EMAPPER_ENV: &str = "EGGNOG_MAPPER_BIN";
pub(crate) const DOWNLOADER_ENV: &str = "EGGNOG_DOWNLOADER_BIN";
const VERSION_URL: &str =
    "https://raw.githubusercontent.com/eggnogdb/eggnog-mapper/main/eggnogmapper/version.py";
const VERSION_USER_AGENT: &str = "GNtools/0.1.0";
const EGGNOG_CURL_ENV: &str = "GNTOOLS_EGGNOG_CURL";
const DB_REQUIRED_FILES: [&str; 5] = [
    "eggnog.db",
    "eggnog_proteins.dmnd",
    "eggnog.taxa.db",
    "eggnog.taxa.db.traverse.pkl",
    "go-basic.obo",
];
const DB_OPTIONAL_FILES: [&str; 3] = [
    "eggnog.db.annotcache",
    "eggnog.db.taxids.bin",
    "eggnog.db.fieldpresence.bin",
];
pub(crate) const OUTPUT_SUFFIXES: [(&str, &str); 3] = [
    ("tsv", ".emapper.annotations"),
    ("gff", ".emapper.gff"),
    ("bg", ".query2GO.tsv"),
];
pub(crate) const RECOGNIZED_SUFFIXES: [&str; 8] = [
    ".emapper.annotations",
    ".emapper.decorated.gff",
    ".emapper.gff",
    ".query2go.tsv",
    ".query2go.xls",
    ".annotations",
    ".gff",
    ".tsv",
];

#[derive(Clone, Debug, Default)]
pub(crate) struct MapperVersions {
    pub(crate) mapper_version: Option<String>,
    pub(crate) db_version: Option<String>,
}

#[derive(Clone, Debug, Default)]
pub(crate) struct LatestVersions {
    pub(crate) mapper_version: String,
    pub(crate) db_version: String,
}

#[derive(Clone, Debug, Default)]
pub(crate) struct DbInfo {
    pub(crate) path: String,
    pub(crate) exists: bool,
    pub(crate) missing: Vec<String>,
    pub(crate) optional_missing: Vec<String>,
    pub(crate) version: Option<String>,
    pub(crate) expected_version: Option<String>,
    pub(crate) compatible: Option<bool>,
    pub(crate) status: String,
}

#[derive(Clone, Debug)]
pub(crate) struct EggnogStatus {
    pub(crate) emapper_bin: Option<String>,
    pub(crate) mapper_version: Option<String>,
    pub(crate) expected_db_version: Option<String>,
    pub(crate) db: DbInfo,
    pub(crate) latest: Option<LatestVersions>,
    pub(crate) remote_checked: bool,
    pub(crate) remote_error: Option<String>,
}

#[derive(Clone, Debug, Default)]
pub(crate) struct PrepStats {
    pub(crate) input_type: String,
    pub(crate) translated: usize,
    pub(crate) kept: usize,
    pub(crate) skipped: usize,
    pub(crate) internal_stops: usize,
}

#[derive(Clone, Debug)]
pub(crate) struct AnnotationRunStats {
    pub(crate) outputs: Vec<String>,
    pub(crate) annotations_path: Option<String>,
    pub(crate) gff_path: Option<String>,
    pub(crate) bg_path: Option<String>,
    pub(crate) preview_path: Option<String>,
    pub(crate) rows: usize,
    pub(crate) gff_rows: usize,
    pub(crate) bg_rows: usize,
    pub(crate) db_path: String,
    pub(crate) db_version: Option<String>,
    pub(crate) mapper_version: Option<String>,
    pub(crate) input_type: String,
    pub(crate) translated: usize,
    pub(crate) internal_stops: usize,
    pub(crate) formats: Vec<String>,
}

#[derive(Clone, Debug)]
struct ProcessOutput {
    status_code: Option<i32>,
    stdout: String,
    stderr: String,
}

pub(crate) fn default_eggnog_db_dir() -> String {
    home_dir()
        .join(".local")
        .join("share")
        .join("gntools")
        .join("eggnog-mapper")
        .to_string_lossy()
        .into_owned()
}

pub(crate) fn configured_eggnog_db_dir() -> String {
    let configured = config_value("eggnog_db_dir", "GNTOOLS_EGGNOG_DB_DIR");
    if configured.trim().is_empty() {
        default_eggnog_db_dir()
    } else {
        configured
    }
}

fn default_emapper_path() -> PathBuf {
    home_dir()
        .join("Env")
        .join("python")
        .join("bio")
        .join("bin")
        .join("emapper.py")
}

pub(crate) fn default_emapper_path_display() -> String {
    default_emapper_path().to_string_lossy().into_owned()
}

fn expand_tilde(text: &str) -> PathBuf {
    let trimmed = text.trim();
    if trimmed == "~" {
        return home_dir();
    }
    if let Some(rest) = trimmed
        .strip_prefix("~/")
        .or_else(|| trimmed.strip_prefix("~\\"))
    {
        return home_dir().join(rest);
    }
    PathBuf::from(trimmed)
}

pub(crate) fn expand_tilde_path(text: &str) -> PathBuf {
    expand_tilde(text)
}

pub(crate) fn normalize_path(text: &str) -> PathBuf {
    absolute_path(&expand_tilde(text))
}

fn absolute_path(path: &Path) -> PathBuf {
    std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf())
}

fn is_executable(path: &Path) -> bool {
    let Ok(metadata) = fs::metadata(path) else {
        return false;
    };
    if !metadata.is_file() {
        return false;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        metadata.permissions().mode() & 0o111 != 0
    }
    #[cfg(not(unix))]
    {
        let _ = metadata;
        true
    }
}

fn which(name: &str) -> Option<PathBuf> {
    let path = std::env::var_os("PATH")?;
    let mut names = vec![name.to_string()];
    if cfg!(windows) && !name.contains('.') {
        for extension in ["exe", "bat", "cmd"] {
            names.push(format!("{name}.{extension}"));
        }
    }
    for directory in std::env::split_paths(&path) {
        for candidate_name in &names {
            let candidate = directory.join(candidate_name);
            if is_executable(&candidate) {
                return Some(fs::canonicalize(&candidate).unwrap_or(candidate));
            }
        }
    }
    None
}

pub(crate) fn find_emapper_executable() -> Option<PathBuf> {
    let mut candidates: Vec<PathBuf> = Vec::new();
    if let Some(value) = std::env::var_os(EMAPPER_ENV) {
        if !value.is_empty() {
            candidates.push(PathBuf::from(value));
        }
    }
    for name in ["emapper.py", "emapper", "eggnog-mapper"] {
        if let Some(found) = which(name) {
            candidates.push(found);
        }
    }
    candidates.push(default_emapper_path());
    for candidate in &candidates {
        if is_executable(candidate) {
            return Some(fs::canonicalize(candidate).unwrap_or_else(|_| candidate.clone()));
        }
    }
    for candidate in &candidates {
        if candidate.is_file() {
            return Some(fs::canonicalize(candidate).unwrap_or_else(|_| candidate.clone()));
        }
    }
    None
}

pub(crate) fn find_downloader_executable(emapper_bin: Option<&Path>) -> Option<PathBuf> {
    let mut candidates: Vec<PathBuf> = Vec::new();
    if let Some(value) = std::env::var_os(DOWNLOADER_ENV) {
        if !value.is_empty() {
            candidates.push(PathBuf::from(value));
        }
    }
    if let Some(emapper_bin) = emapper_bin {
        let resolved = fs::canonicalize(emapper_bin).unwrap_or_else(|_| emapper_bin.to_path_buf());
        if let Some(parent) = resolved.parent() {
            candidates.push(parent.join("download_eggnog_data.py"));
        }
    }
    if let Some(found) = which("download_eggnog_data.py") {
        candidates.push(found);
    }
    for candidate in candidates {
        if candidate.is_file() {
            return Some(fs::canonicalize(&candidate).unwrap_or(candidate));
        }
    }
    None
}

fn python_for_script(script: &Path) -> Option<PathBuf> {
    let script = fs::canonicalize(script).unwrap_or_else(|_| script.to_path_buf());
    if let Some(parent) = script.parent() {
        for name in ["python", "python3"] {
            let candidate = parent.join(name);
            if is_executable(&candidate) {
                return Some(candidate);
            }
        }
    }
    which("python3").or_else(|| which("python"))
}

fn script_command(script: &Path, binary: &Path) -> Vec<String> {
    if is_executable(binary) {
        return vec![binary.to_string_lossy().into_owned()];
    }
    match python_for_script(script) {
        Some(python) => vec![
            python.to_string_lossy().into_owned(),
            binary.to_string_lossy().into_owned(),
        ],
        None => vec![binary.to_string_lossy().into_owned()],
    }
}

fn parse_versions_from_text(text: &str) -> (Option<String>, Option<String>) {
    let mapper_regex = Regex::new(r"emapper-+v?([0-9][^\s/]*)").unwrap();
    let db_regex = Regex::new(r"eggNOG DB version:\s*([^\s/]+)").unwrap();
    let mapper = mapper_regex
        .captures(text)
        .and_then(|captures| captures.get(1))
        .map(|value| value.as_str().to_string());
    let db_version = db_regex
        .captures(text)
        .and_then(|captures| captures.get(1))
        .map(|value| value.as_str().to_string())
        .filter(|value| !value.eq_ignore_ascii_case("unknown"));
    (mapper, db_version)
}

pub(crate) fn read_mapper_versions(emapper_bin: &Path) -> MapperVersions {
    if !emapper_bin.is_file() {
        return MapperVersions::default();
    }
    let script = fs::canonicalize(emapper_bin).unwrap_or_else(|_| emapper_bin.to_path_buf());
    let command = script_command(&script, &script);
    let mut builder = Command::new(&command[0]);
    builder.args(&command[1..]).arg("--version");
    if let Ok(output) = builder.output() {
        let stdout = String::from_utf8_lossy(&output.stdout);
        let stderr = String::from_utf8_lossy(&output.stderr);
        let text = format!("{stdout}\n{stderr}");
        let (mapper, db_version) = parse_versions_from_text(&text);
        return MapperVersions {
            mapper_version: mapper,
            db_version,
        };
    }
    MapperVersions::default()
}

pub(crate) fn fetch_latest_versions() -> Result<LatestVersions, String> {
    let url = std::env::var("EGGNOG_VERSION_URL").unwrap_or_else(|_| VERSION_URL.to_string());
    let text = http_get_text(&url, 5, VERSION_USER_AGENT, &[], None, EGGNOG_CURL_ENV)?;
    let text: String = text.chars().take(128 * 1024).collect();
    let version_regex = Regex::new(r#"__VERSION__\s*=\s*['"]([^'"]+)['"]"#).unwrap();
    let db_regex = Regex::new(r#"__DB_VERSION__\s*=\s*['"]([^'"]+)['"]"#).unwrap();
    let version = version_regex
        .captures(&text)
        .and_then(|captures| captures.get(1))
        .map(|value| value.as_str().to_string());
    let db_version = db_regex
        .captures(&text)
        .and_then(|captures| captures.get(1))
        .map(|value| value.as_str().to_string());
    match (version, db_version) {
        (Some(mapper_version), Some(db_version)) => Ok(LatestVersions {
            mapper_version,
            db_version,
        }),
        _ => Err("could not parse upstream eggNOG-mapper version".to_string()),
    }
}

pub(crate) fn read_local_db_version(db_dir: &Path) -> Option<String> {
    let db_path = db_dir.join("eggnog.db");
    if !db_path.is_file() {
        return None;
    }
    let code = "import sqlite3,sys; con=sqlite3.connect('file:'+sys.argv[1]+'?mode=ro', uri=True); row=con.execute('SELECT * FROM version LIMIT 1').fetchone(); print(row[0] if row else '')";
    for python in [which("python3"), which("python")].into_iter().flatten() {
        if let Ok(output) = Command::new(python)
            .arg("-c")
            .arg(code)
            .arg(&db_path)
            .output()
        {
            if output.status.success() {
                let stdout = String::from_utf8_lossy(&output.stdout);
                let value = stdout.trim();
                return if value.is_empty() {
                    None
                } else {
                    Some(value.to_string())
                };
            }
        }
    }
    if let Some(sqlite3) = which("sqlite3") {
        if let Ok(output) = Command::new(sqlite3)
            .arg(&db_path)
            .arg("SELECT * FROM version LIMIT 1;")
            .output()
        {
            if output.status.success() {
                let stdout = String::from_utf8_lossy(&output.stdout);
                let value = stdout.lines().next().unwrap_or("").trim();
                if !value.is_empty() {
                    return Some(value.to_string());
                }
            }
        }
    }
    None
}

pub(crate) fn inspect_database(db_dir: &str, expected_db_version: Option<&str>) -> DbInfo {
    let path_buf = if db_dir.trim().is_empty() {
        PathBuf::from(".")
    } else {
        expand_tilde(db_dir)
    };
    let path = absolute_path(&path_buf);
    let mut info = DbInfo {
        path: path.to_string_lossy().into_owned(),
        exists: path.is_dir(),
        missing: Vec::new(),
        optional_missing: Vec::new(),
        version: None,
        expected_version: expected_db_version.map(str::to_string),
        compatible: None,
        status: "not_installed".to_string(),
    };
    if !info.exists {
        info.missing = DB_REQUIRED_FILES
            .iter()
            .map(|name| (*name).to_string())
            .collect();
        return info;
    }
    info.missing = DB_REQUIRED_FILES
        .iter()
        .filter(|name| !path.join(name).is_file())
        .map(|name| (*name).to_string())
        .collect();
    info.optional_missing = DB_OPTIONAL_FILES
        .iter()
        .filter(|name| !path.join(name).is_file())
        .map(|name| (*name).to_string())
        .collect();
    info.version = read_local_db_version(&path);
    info.status = if info.missing.is_empty() {
        "installed".to_string()
    } else {
        "incomplete".to_string()
    };
    if let (Some(expected), Some(version)) = (&info.expected_version, &info.version) {
        info.compatible = Some(version == expected);
    }
    info
}

pub(crate) fn compute_status(db_dir: &str, include_remote: bool) -> EggnogStatus {
    let emapper_bin = find_emapper_executable();
    let mapper_info = emapper_bin
        .as_ref()
        .map(|path| read_mapper_versions(path))
        .unwrap_or_default();
    let expected = mapper_info.db_version.clone();
    let db_info = inspect_database(db_dir, expected.as_deref());
    let mut latest = None;
    let mut remote_error = None;
    if include_remote {
        if std::env::var_os("GNTOOLS_EGGNOG_NO_REMOTE").is_some() {
            remote_error = Some("remote check disabled".to_string());
        } else {
            match fetch_latest_versions() {
                Ok(value) => latest = Some(value),
                Err(error) => remote_error = Some(error),
            }
        }
    }
    EggnogStatus {
        emapper_bin: emapper_bin.map(|path| path.to_string_lossy().into_owned()),
        mapper_version: mapper_info.mapper_version,
        expected_db_version: expected,
        db: db_info,
        latest,
        remote_checked: include_remote,
        remote_error,
    }
}

fn shell_join(args: &[String]) -> String {
    args.iter()
        .map(|arg| {
            if arg.is_empty()
                || arg.chars().any(|character| {
                    character.is_whitespace()
                        || matches!(
                            character,
                            '\'' | '"' | '$' | '`' | '\\' | '|' | '&' | ';' | '<' | '>'
                        )
                })
            {
                format!("'{}'", arg.replace('\'', "'\\''"))
            } else {
                arg.clone()
            }
        })
        .collect::<Vec<_>>()
        .join(" ")
}

fn log_process_output(stdout: &str, stderr: &str, log: &mut dyn FnMut(&str)) {
    for stream in [stdout, stderr] {
        let lines: Vec<&str> = stream.lines().collect();
        for line in lines.iter().take(800) {
            if !line.trim().is_empty() {
                log(&format!("[eggNOG-mapper] {}", line.trim_end()));
            }
        }
        if lines.len() > 800 {
            log(&format!(
                "[eggNOG-mapper] … {} more line(s); see the terminal output.",
                lines.len() - 800
            ));
        }
    }
}

fn run_process_cancellable(
    command: &[String],
    cwd: Option<&Path>,
    cancel: Option<&Arc<AtomicBool>>,
) -> Result<ProcessOutput, String> {
    if command.is_empty() {
        return Err("empty command".to_string());
    }
    let mut builder = Command::new(&command[0]);
    builder
        .args(&command[1..])
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    if let Some(cwd) = cwd {
        builder.current_dir(cwd);
    }
    let mut child = builder
        .spawn()
        .map_err(|error| format!("could not run command: {error}"))?;
    let stdout = child
        .stdout
        .take()
        .ok_or_else(|| "could not capture process stdout".to_string())?;
    let stderr = child
        .stderr
        .take()
        .ok_or_else(|| "could not capture process stderr".to_string())?;
    let stdout_thread = std::thread::spawn(move || {
        let mut reader = BufReader::new(stdout);
        let mut bytes = Vec::new();
        let _ = reader.read_to_end(&mut bytes);
        String::from_utf8_lossy(&bytes).into_owned()
    });
    let stderr_thread = std::thread::spawn(move || {
        let mut reader = BufReader::new(stderr);
        let mut bytes = Vec::new();
        let _ = reader.read_to_end(&mut bytes);
        String::from_utf8_lossy(&bytes).into_owned()
    });
    let mut cancelled = false;
    let status_code = loop {
        if cancel.is_some_and(|flag| flag.load(Ordering::Relaxed)) {
            cancelled = true;
            let _ = child.kill();
            let _ = child.wait();
            break None;
        }
        match child.try_wait() {
            Ok(Some(status)) => break status.code(),
            Ok(None) => std::thread::sleep(Duration::from_millis(100)),
            Err(error) => return Err(error.to_string()),
        }
    };
    let stdout = stdout_thread.join().unwrap_or_default();
    let stderr = stderr_thread.join().unwrap_or_default();
    if cancelled || cancel.is_some_and(|flag| flag.load(Ordering::Relaxed)) {
        return Err("Stopped by user.".to_string());
    }
    Ok(ProcessOutput {
        status_code,
        stdout,
        stderr,
    })
}

pub(crate) fn install_eggnog_database(
    db_dir: &str,
    emapper_bin: Option<&Path>,
    cancel: Option<&Arc<AtomicBool>>,
    log: &mut dyn FnMut(&str),
) -> Result<DbInfo, String> {
    let Some(downloader) = find_downloader_executable(emapper_bin) else {
        return Err("download_eggnog_data.py was not found next to eggNOG-mapper or on PATH; install the eggNOG-mapper package completely.".to_string());
    };
    let db_dir = absolute_path(&expand_tilde(db_dir));
    fs::create_dir_all(&db_dir).map_err(|error| error.to_string())?;
    let mut command = script_command(&downloader, &downloader);
    command.push("-y".to_string());
    command.push("--data_dir".to_string());
    command.push(db_dir.to_string_lossy().into_owned());
    log(&format!(
        "[GOAnno] Installing eggNOG database into {}",
        db_dir.display()
    ));
    log(&format!("[GOAnno] {}", shell_join(&command)));
    let output = run_process_cancellable(&command, Some(&db_dir), cancel)?;
    log_process_output(&output.stdout, &output.stderr, log);
    if output.status_code != Some(0) {
        return Err(format!(
            "Database installation failed with exit code {}. See the Log tab.",
            output.status_code.unwrap_or(-1)
        ));
    }
    let info = inspect_database(&db_dir.to_string_lossy(), None);
    if info.status != "installed" {
        let missing = if info.missing.is_empty() {
            "unknown files".to_string()
        } else {
            info.missing.join(", ")
        };
        return Err(format!(
            "The downloader finished but the database is incomplete; missing: {missing}"
        ));
    }
    log(&format!(
        "[GOAnno] Database installed: {} (version {})",
        db_dir.display(),
        info.version.as_deref().unwrap_or("unknown")
    ));
    Ok(info)
}

fn read_fasta_records_any(path: &Path) -> Result<Vec<(String, String)>, String> {
    if path.to_string_lossy().to_ascii_lowercase().ends_with(".gz") {
        let file = File::open(path).map_err(|error| error.to_string())?;
        let mut decoder = GzDecoder::new(BufReader::new(file));
        let mut bytes = Vec::new();
        decoder
            .read_to_end(&mut bytes)
            .map_err(|error| error.to_string())?;
        let text = String::from_utf8_lossy(&bytes);
        Ok(parse_fasta_text(&text))
    } else {
        read_fasta_file(path)
    }
}

fn combine_types(types: HashSet<String>) -> String {
    let types: HashSet<String> = types
        .into_iter()
        .filter(|value| value != "Unknown")
        .collect();
    if types.is_empty() {
        return "Unknown".to_string();
    }
    if types.iter().all(|value| value == "DNA" || value == "RNA") {
        return if types.len() == 1 {
            types.into_iter().next().unwrap_or_default()
        } else {
            "Nucleic".to_string()
        };
    }
    if types.len() == 1 {
        return types.into_iter().next().unwrap_or_default();
    }
    "Mixed".to_string()
}

fn detect_input_type(path: &Path) -> String {
    if !path.to_string_lossy().to_ascii_lowercase().ends_with(".gz") {
        return detect_fasta_type_default(path);
    }
    let Ok(records) = read_fasta_records_any(path) else {
        return "Unknown".to_string();
    };
    let mut types = HashSet::new();
    let mut seen = 0usize;
    for (_header, sequence) in records {
        let remaining = 200_000usize.saturating_sub(seen);
        let chunk: String = sequence.chars().take(remaining).collect();
        seen += chunk.chars().count();
        let found = detect_seq_type(&chunk);
        if found != "Unknown" {
            types.insert(found);
        }
        if seen >= 200_000 {
            break;
        }
    }
    combine_types(types)
}

fn prepare_emapper_input(
    input_path: &Path,
    temp_root: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<(PathBuf, PrepStats), String> {
    let input_type = detect_input_type(input_path);
    let mut stats = PrepStats {
        input_type: input_type.clone(),
        ..PrepStats::default()
    };
    if !matches!(input_type.as_str(), "DNA" | "RNA" | "Nucleic" | "Mixed") {
        log(&format!(
            "[GOAnno] Input detected as {input_type}; using it directly as protein FASTA."
        ));
        return Ok((input_path.to_path_buf(), stats));
    }
    let translated_path = temp_root.join("translated_proteins.faa");
    let mut writer =
        BufWriter::new(File::create(&translated_path).map_err(|error| error.to_string())?);
    let records = read_fasta_records_any(input_path)?;
    for (header, sequence) in records {
        let kind = detect_seq_type(&sequence);
        let translate = input_type != "Mixed" || kind == "DNA" || kind == "RNA";
        if translate {
            let mut protein = translate_sequence(&sequence);
            protein = protein.trim_end_matches('*').to_string();
            let stops = protein.matches('*').count();
            if stops > 0 {
                stats.internal_stops += stops;
                protein = protein.replace('*', "X");
            }
            if protein.is_empty() {
                stats.skipped += 1;
                continue;
            }
            writer
                .write_all(format_fasta_record(&header, &protein).as_bytes())
                .map_err(|error| error.to_string())?;
            stats.translated += 1;
        } else {
            writer
                .write_all(format_fasta_record(&header, &sequence).as_bytes())
                .map_err(|error| error.to_string())?;
            stats.kept += 1;
        }
    }
    writer.flush().map_err(|error| error.to_string())?;
    if stats.translated + stats.kept == 0 {
        return Err("No protein sequences could be prepared from the input.".to_string());
    }
    log(&format!(
        "[GOAnno] Input detected as {input_type}; translated {} nucleotide/CDS record(s) with the standard genetic code table ({} protein record(s) kept, {} skipped).",
        stats.translated, stats.kept, stats.skipped
    ));
    if stats.internal_stops > 0 {
        log(&format!(
            "[GOAnno] {} internal stop codon(s) were replaced with X after translation. Use protein input for reliable results.",
            stats.internal_stops
        ));
    }
    Ok((translated_path, stats))
}

fn count_data_lines(path: &Path) -> usize {
    let Ok(bytes) = fs::read(path) else {
        return 0;
    };
    String::from_utf8_lossy(&bytes)
        .lines()
        .filter(|line| !line.trim().is_empty() && !line.starts_with('#'))
        .count()
}

fn sequence_lengths(protein_fasta: &Path) -> HashMap<String, usize> {
    let mut lengths = HashMap::new();
    if let Ok(records) = read_fasta_records_any(protein_fasta) {
        for (header, sequence) in records {
            let query = header.split_whitespace().next().unwrap_or("Query");
            lengths.insert(query.to_string(), sequence.chars().count());
        }
    }
    lengths
}

fn gff_escape(value: &str) -> String {
    value
        .replace('%', "%25")
        .replace(';', "%3B")
        .replace('=', "%3D")
        .replace('&', "%26")
        .replace('\t', "%09")
        .replace('\n', "%0A")
        .replace('\r', "%0D")
}

fn annotation_rows(path: &Path) -> Result<Vec<HashMap<String, String>>, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let mut columns: Option<Vec<String>> = None;
    let mut rows = Vec::new();
    for line in py_splitlines(&text) {
        if line.trim().is_empty() {
            continue;
        }
        if line.starts_with('#') {
            let header = line.trim_start_matches('#');
            let parts: Vec<String> = header
                .split('\t')
                .map(|part| part.trim().to_string())
                .collect();
            if columns.is_none()
                && parts
                    .first()
                    .is_some_and(|part| part.eq_ignore_ascii_case("query"))
            {
                columns = Some(parts);
            }
            continue;
        }
        let parts: Vec<&str> = line.split('\t').collect();
        let Some(columns) = &columns else {
            continue;
        };
        let mut row = HashMap::new();
        for (index, name) in columns.iter().enumerate() {
            row.insert(
                name.clone(),
                parts.get(index).copied().unwrap_or("").to_string(),
            );
        }
        rows.push(row);
    }
    Ok(rows)
}

pub(crate) fn annotations_to_gff(
    annotations_path: &Path,
    gff_path: &Path,
    lengths: &HashMap<String, usize>,
    log: &mut dyn FnMut(&str),
) -> Result<usize, String> {
    let rows = annotation_rows(annotations_path)?;
    if rows.is_empty() {
        return Err(
            "The .emapper.annotations file contains no data rows to convert to GFF.".to_string(),
        );
    }
    let fields = [
        ("em_target", "seed_ortholog"),
        ("em_evalue", "evalue"),
        ("em_score", "score"),
        ("em_OGs", "eggNOG_OGs"),
        ("em_tax_ceiling", "tax_ceiling"),
        ("em_farthest_donor_lineage", "farthest_donor_lineage"),
        ("em_COG_cat", "COG_category"),
        ("em_GOs", "GOs"),
        ("em_EC", "EC"),
        ("em_KEGG_ko", "KEGG_ko"),
        ("em_KEGG_Pathway", "KEGG_Pathway"),
        ("em_KEGG_Module", "KEGG_Module"),
        ("em_KEGG_Reaction", "KEGG_Reaction"),
        ("em_KEGG_rclass", "KEGG_rclass"),
        ("em_BRITE", "BRITE"),
        ("em_KEGG_TC", "KEGG_TC"),
        ("em_CAZy", "CAZy"),
        ("em_BiGG_Reaction", "BiGG_Reaction"),
        ("em_PFAMs", "PFAMs"),
        ("em_annotation_confidence", "annotation_confidence"),
    ];
    let mut missing_lengths = HashSet::new();
    let mut writer = BufWriter::new(File::create(gff_path).map_err(|error| error.to_string())?);
    writeln!(writer, "##gff-version 3").map_err(|error| error.to_string())?;
    writeln!(
        writer,
        "## created by GNtools from the eggNOG-mapper annotations table"
    )
    .map_err(|error| error.to_string())?;
    for row in &rows {
        let query = row.get("query").map(|value| value.trim()).unwrap_or("");
        if query.is_empty() {
            continue;
        }
        let length = match lengths.get(query).copied().filter(|value| *value > 0) {
            Some(length) => length,
            None => {
                missing_lengths.insert(query.to_string());
                1
            }
        };
        let mut attrs = vec![format!("ID={}", gff_escape(query))];
        let preferred = row
            .get("Preferred_name")
            .map(|value| value.trim())
            .unwrap_or("");
        if !preferred.is_empty() && preferred != "-" {
            attrs.push(format!("Name={}", gff_escape(preferred)));
        }
        for (tag, column) in fields {
            let value = row.get(column).map(|value| value.trim()).unwrap_or("");
            if !value.is_empty() && value != "-" && value != "NA" {
                attrs.push(format!("{tag}={}", gff_escape(value)));
            }
        }
        let score = row
            .get("score")
            .map(|value| value.trim())
            .filter(|value| !value.is_empty())
            .unwrap_or(".");
        writeln!(
            writer,
            "{}\teggNOG-mapper\tCDS\t1\t{}\t{}\t.\t.\t{}",
            query,
            length,
            score,
            attrs.join(";")
        )
        .map_err(|error| error.to_string())?;
    }
    writer.flush().map_err(|error| error.to_string())?;
    if !missing_lengths.is_empty() {
        let mut missing: Vec<String> = missing_lengths.into_iter().collect();
        missing.sort();
        missing.truncate(10);
        log(&format!(
            "[GOAnno] Warning: no protein length found for {}; used end=1 for those GFF rows.",
            missing.join(", ")
        ));
    }
    log(&format!(
        "[GOAnno] Converted annotations to GFF: {} row(s) -> {}",
        rows.len(),
        gff_path.display()
    ));
    Ok(rows.len())
}

pub(crate) fn annotations_to_query2go(
    annotations_path: &Path,
    query2go_path: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<usize, String> {
    let rows = annotation_rows(annotations_path)?;
    let go_regex = Regex::new(r"GO:\d+").unwrap();
    let mut genes: OrderedMap<String, Vec<String>> = OrderedMap::new();
    for row in rows {
        let query = row.get("query").map(|value| value.trim()).unwrap_or("");
        if query.is_empty() {
            continue;
        }
        let gos = row.get("GOs").map(String::as_str).unwrap_or("");
        let go_ids: Vec<String> = go_regex
            .find_iter(gos)
            .map(|found| found.as_str().to_string())
            .collect();
        if go_ids.is_empty() {
            continue;
        }
        if !genes.contains_key(&query.to_string()) {
            genes.insert(query.to_string(), Vec::new());
        }
        let target = genes
            .get_mut(&query.to_string())
            .expect("just inserted gene");
        for go_id in go_ids {
            if !target.contains(&go_id) {
                target.push(go_id);
            }
        }
    }
    let mut writer =
        BufWriter::new(File::create(query2go_path).map_err(|error| error.to_string())?);
    for gene_id in genes.keys() {
        let go_ids = genes.get(gene_id).cloned().unwrap_or_default();
        writeln!(writer, "{gene_id}\t{}", go_ids.join(",")).map_err(|error| error.to_string())?;
    }
    writer.flush().map_err(|error| error.to_string())?;
    if genes.is_empty() {
        log(&format!(
            "[GOAnno] Warning: no GO annotations were found; background file is empty: {}",
            query2go_path.display()
        ));
    }
    log(&format!(
        "[GOAnno] Wrote GO Enrichment background: {} gene(s) -> {}",
        genes.len(),
        query2go_path.display()
    ));
    Ok(genes.len())
}

struct TempDirGuard(PathBuf);

impl Drop for TempDirGuard {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn make_temp_root() -> Result<PathBuf, String> {
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|duration| duration.as_nanos())
        .unwrap_or(0);
    let path =
        std::env::temp_dir().join(format!("gntools_eggnog_{}_{}", std::process::id(), unique));
    fs::create_dir_all(&path).map_err(|error| error.to_string())?;
    Ok(path)
}

fn move_file(source: &Path, destination: &Path) -> Result<(), String> {
    if let Some(parent) = destination.parent() {
        fs::create_dir_all(parent).map_err(|error| error.to_string())?;
    }
    if fs::rename(source, destination).is_ok() {
        return Ok(());
    }
    fs::copy(source, destination).map_err(|error| error.to_string())?;
    fs::remove_file(source).map_err(|error| error.to_string())
}

pub(crate) fn run_eggnog_annotation(
    input_path: &Path,
    output_base: &str,
    formats: &[String],
    db_dir: &str,
    emapper_bin: &Path,
    cancel: Option<&Arc<AtomicBool>>,
    log: &mut dyn FnMut(&str),
    cpu: Option<usize>,
    evalue: Option<f64>,
) -> Result<AnnotationRunStats, String> {
    if !input_path.is_file() {
        return Err(format!("Input FASTA not found: {}", input_path.display()));
    }
    if !emapper_bin.is_file() {
        return Err(format!(
            "eggNOG-mapper was not found. Expected {} or emapper.py on PATH.",
            default_emapper_path().display()
        ));
    }
    let formats: Vec<String> = formats
        .iter()
        .filter(|format| OUTPUT_SUFFIXES.iter().any(|(name, _)| name == format))
        .cloned()
        .collect();
    if formats.is_empty() {
        return Err("Select at least one output format: TSV, GFF, or background.".to_string());
    }
    let mapper_info = read_mapper_versions(emapper_bin);
    let expected = mapper_info.db_version.clone();
    let db_info = inspect_database(db_dir, expected.as_deref());
    if db_info.status != "installed" {
        let missing = if db_info.missing.is_empty() {
            "required database files".to_string()
        } else {
            db_info.missing.join(", ")
        };
        return Err(format!(
            "The eggNOG database is not installed completely. Missing: {missing}. Click Install Database first."
        ));
    }
    if db_info.compatible == Some(false) {
        return Err(format!(
            "Database version {} does not match eggNOG-mapper's expected version {}. Reinstall the database with the installed eggNOG-mapper.",
            db_info.version.as_deref().unwrap_or("unknown"),
            expected.as_deref().unwrap_or("unknown")
        ));
    }
    let temp_root = make_temp_root()?;
    let _guard = TempDirGuard(temp_root.clone());
    let (emapper_input, prep) = prepare_emapper_input(input_path, &temp_root, log)?;
    let work_dir = temp_root.join("work");
    let out_dir = temp_root.join("out");
    let tmp_dir = temp_root.join("tmp");
    for directory in [&work_dir, &out_dir, &tmp_dir] {
        fs::create_dir_all(directory).map_err(|error| error.to_string())?;
    }
    let prefix = "eggnog_run";
    let mut command = script_command(emapper_bin, emapper_bin);
    command.extend([
        "-i".to_string(),
        absolute_path(&emapper_input).to_string_lossy().into_owned(),
        "--itype".to_string(),
        "proteins".to_string(),
        "-o".to_string(),
        prefix.to_string(),
        "--output_dir".to_string(),
        out_dir.to_string_lossy().into_owned(),
        "--data_dir".to_string(),
        absolute_path(&expand_tilde(db_dir))
            .to_string_lossy()
            .into_owned(),
        "--cpu".to_string(),
        cpu.filter(|value| *value > 0)
            .unwrap_or_else(max_threads)
            .to_string(),
    ]);
    if let Some(evalue) = evalue {
        command.push("--evalue".to_string());
        command.push(evalue.to_string());
    }
    command.extend([
        "--temp_dir".to_string(),
        tmp_dir.to_string_lossy().into_owned(),
        "--override".to_string(),
    ]);
    log(&format!("[GOAnno] {}", shell_join(&command)));
    let output = run_process_cancellable(&command, Some(&work_dir), cancel)?;
    log_process_output(&output.stdout, &output.stderr, log);
    if output.status_code != Some(0) {
        return Err(format!(
            "eggNOG-mapper failed with exit code {}. See the Log tab.",
            output.status_code.unwrap_or(-1)
        ));
    }
    let annotations_src = out_dir.join(format!("{prefix}.emapper.annotations"));
    if !annotations_src.is_file() {
        return Err(
            "eggNOG-mapper finished but did not write the annotations TSV file.".to_string(),
        );
    }
    let mut gff_src = None;
    if formats.iter().any(|format| format == "gff") {
        let path = out_dir.join(format!("{prefix}.emapper.gff"));
        annotations_to_gff(
            &annotations_src,
            &path,
            &sequence_lengths(&emapper_input),
            log,
        )?;
        gff_src = Some(path);
    }
    let mut bg_src = None;
    if formats.iter().any(|format| format == "bg") {
        let path = out_dir.join(format!("{prefix}.query2GO.tsv"));
        annotations_to_query2go(&annotations_src, &path, log)?;
        bg_src = Some(path);
    }
    let rows = count_data_lines(&annotations_src);
    let gff_rows = gff_src.as_deref().map(count_data_lines).unwrap_or(0);
    let bg_rows = bg_src.as_deref().map(count_data_lines).unwrap_or(0);
    let output_base = absolute_path(&expand_tilde(output_base));
    if let Some(parent) = output_base.parent() {
        fs::create_dir_all(parent).map_err(|error| error.to_string())?;
    }
    let output_base_text = output_base.to_string_lossy().into_owned();
    let annotations_dest = format!("{output_base_text}{}", OUTPUT_SUFFIXES[0].1);
    let gff_dest = format!("{output_base_text}{}", OUTPUT_SUFFIXES[1].1);
    let bg_dest = format!("{output_base_text}{}", OUTPUT_SUFFIXES[2].1);
    let mut outputs = Vec::new();
    let mut annotations_path = None;
    let mut gff_path = None;
    let mut bg_path = None;
    if formats.iter().any(|format| format == "tsv") {
        move_file(&annotations_src, Path::new(&annotations_dest))?;
        outputs.push(annotations_dest.clone());
        annotations_path = Some(annotations_dest);
    }
    if formats.iter().any(|format| format == "gff") {
        if let Some(source) = &gff_src {
            move_file(source, Path::new(&gff_dest))?;
            outputs.push(gff_dest.clone());
            gff_path = Some(gff_dest);
        }
    }
    if formats.iter().any(|format| format == "bg") {
        if let Some(source) = &bg_src {
            move_file(source, Path::new(&bg_dest))?;
            outputs.push(bg_dest.clone());
            bg_path = Some(bg_dest);
        }
    }
    let preview_path = annotations_path
        .clone()
        .or_else(|| gff_path.clone())
        .or_else(|| bg_path.clone());
    for path in &outputs {
        log(&format!("[GOAnno] Output: {path}"));
    }
    let mut summary = format!("[GOAnno] Annotated {rows} query row(s)");
    if gff_path.is_some() {
        summary.push_str(&format!(", {gff_rows} GFF row(s)"));
    }
    if bg_path.is_some() {
        summary.push_str(&format!(", {bg_rows} background gene(s)"));
    }
    summary.push('.');
    log(&summary);
    Ok(AnnotationRunStats {
        outputs,
        annotations_path,
        gff_path,
        bg_path,
        preview_path,
        rows,
        gff_rows,
        bg_rows,
        db_path: absolute_path(&expand_tilde(db_dir))
            .to_string_lossy()
            .into_owned(),
        db_version: db_info.version,
        mapper_version: mapper_info.mapper_version,
        input_type: prep.input_type,
        translated: prep.translated,
        internal_stops: prep.internal_stops,
        formats,
    })
}

pub(crate) fn input_output_base(input_path: &str) -> String {
    let mut path = PathBuf::from(input_path.trim());
    let lower = path.to_string_lossy().to_ascii_lowercase();
    if lower.ends_with(".gz") || lower.ends_with(".bz2") {
        path.set_extension("");
    }
    if path.extension().is_some() {
        path.set_extension("");
    }
    path.to_string_lossy().into_owned()
}

fn set_label(label: &gtk::Label, text: &str, color: Option<&str>) {
    match color {
        Some(color) => label.set_markup(&format!(
            "<span foreground=\"{color}\">{}</span>",
            glib::markup_escape_text(text)
        )),
        None => label.set_text(text),
    }
}

fn render_status(
    mapper_label: &gtk::Label,
    db_label: &gtk::Label,
    version_label: &gtk::Label,
    latest_label: &gtk::Label,
    status: &EggnogStatus,
) {
    render_local_status(mapper_label, db_label, version_label, status);

    if status.remote_checked {
        if let Some(latest) = &status.latest {
            let mut text = format!(
                "Latest upstream: eggNOG-mapper {} / eggNOG DB {}",
                latest.mapper_version, latest.db_version
            );
            let color = match &status.mapper_version {
                Some(local_mapper) => {
                    if local_mapper == &latest.mapper_version {
                        text.push_str(" (mapper up to date");
                    } else {
                        text.push_str(" (mapper update available");
                    }
                    if let Some(local_db) = &status.db.version {
                        if local_db == &latest.db_version {
                            text.push_str("; database up to date)");
                        } else {
                            text.push_str("; database update available)");
                        }
                    } else {
                        text.push(')');
                    }
                    if status.mapper_version.as_ref() == Some(&latest.mapper_version)
                        && status
                            .db
                            .version
                            .as_ref()
                            .is_none_or(|local_db| local_db == &latest.db_version)
                    {
                        Some("#26a269")
                    } else {
                        Some("#c08a00")
                    }
                }
                None => None,
            };
            set_label(latest_label, &text, color);
        } else {
            let mut text = "Latest upstream: check unavailable".to_string();
            if let Some(error) = &status.remote_error {
                text.push_str(&format!(" ({error})"));
            }
            set_label(latest_label, &text, None);
        }
    }
}

fn render_local_status(
    mapper_label: &gtk::Label,
    db_label: &gtk::Label,
    version_label: &gtk::Label,
    status: &EggnogStatus,
) {
    let expected = status.expected_db_version.as_deref();
    match &status.emapper_bin {
        Some(emapper_bin) => {
            let mut text = format!(
                "eggNOG-mapper: {} at {emapper_bin}",
                status
                    .mapper_version
                    .as_deref()
                    .unwrap_or("version unknown")
            );
            if let Some(expected) = expected {
                text.push_str(&format!(" (expects eggNOG DB {expected})"));
            }
            set_label(
                mapper_label,
                &text,
                if status.mapper_version.is_some() {
                    Some("#26a269")
                } else {
                    None
                },
            );
        }
        None => set_label(
            mapper_label,
            &format!(
                "eggNOG-mapper: not found. Expected {} or emapper.py on PATH.",
                default_emapper_path().display()
            ),
            Some("#c01c28"),
        ),
    }

    match status.db.status.as_str() {
        "not_installed" => {
            set_label(
                db_label,
                "Database: not installed. Click Install Database to fetch the eggNOG 7 core data (~45 GB).",
                Some("#c01c28"),
            );
            set_label(version_label, "Database version: —", None);
        }
        "incomplete" => {
            let mut shown = status
                .db
                .missing
                .iter()
                .take(6)
                .cloned()
                .collect::<Vec<_>>()
                .join(", ");
            if status.db.missing.len() > 6 {
                shown.push_str(&format!(", … (+{})", status.db.missing.len() - 6));
            }
            set_label(
                db_label,
                &format!("Database: incomplete — missing {shown}"),
                Some("#c01c28"),
            );
            set_label(
                version_label,
                &format!(
                    "Database version: {}",
                    status.db.version.as_deref().unwrap_or("unknown")
                ),
                None,
            );
        }
        _ => {
            set_label(
                db_label,
                &format!("Database: installed at {}", status.db.path),
                Some("#26a269"),
            );
            if let Some(version) = &status.db.version {
                let mut text = format!("Database version: {version}");
                let color = if let Some(expected) = expected {
                    if status.db.compatible == Some(true) {
                        text.push_str(&format!(" — compatible with mapper (expects {expected})"));
                        Some("#26a269")
                    } else {
                        text.push_str(&format!(
                            " — incompatible; mapper expects {expected}. Reinstall the database."
                        ));
                        Some("#c01c28")
                    }
                } else {
                    None
                };
                set_label(version_label, &text, color);
            } else {
                set_label(
                    version_label,
                    "Database version: could not be read from eggnog.db",
                    Some("#c01c28"),
                );
            }
        }
    }
}

#[derive(Clone)]
pub(crate) struct EggnogStatusUi {
    mapper_label: gtk::Label,
    db_label: gtk::Label,
    version_label: gtk::Label,
    latest_label: gtk::Label,
    generation: Rc<Cell<u64>>,
}

impl EggnogStatusUi {
    pub(crate) fn new(
        mapper_label: gtk::Label,
        db_label: gtk::Label,
        version_label: gtk::Label,
        latest_label: gtk::Label,
    ) -> Self {
        Self {
            mapper_label,
            db_label,
            version_label,
            latest_label,
            generation: Rc::new(Cell::new(0)),
        }
    }

    pub(crate) fn refresh(&self, db_dir: String, include_remote: bool) {
        let generation = self.generation.get() + 1;
        self.generation.set(generation);
        self.db_label.set_text("Database: checking…");
        if include_remote {
            self.latest_label.set_text("Latest upstream: checking…");
        } else {
            self.latest_label
                .set_text("Latest upstream: click Check Status to compare upstream");
        }
        let mapper_label = self.mapper_label.clone();
        let db_label = self.db_label.clone();
        let version_label = self.version_label.clone();
        let latest_label = self.latest_label.clone();
        let current_generation = self.generation.clone();
        super::run_async(
            move || compute_status(&db_dir, include_remote),
            move |status| {
                if current_generation.get() == generation {
                    render_status(
                        &mapper_label,
                        &db_label,
                        &version_label,
                        &latest_label,
                        &status,
                    );
                }
            },
        );
    }

    /// Refresh mapper/database availability without clearing the last remote
    /// version comparison. Used when a cached page is shown again.
    pub(crate) fn refresh_local(&self, db_dir: String) {
        let generation = self.generation.get() + 1;
        self.generation.set(generation);
        self.db_label.set_text("Database: checking…");
        let mapper_label = self.mapper_label.clone();
        let db_label = self.db_label.clone();
        let version_label = self.version_label.clone();
        let current_generation = self.generation.clone();
        super::run_async(
            move || compute_status(&db_dir, false),
            move |status| {
                if current_generation.get() == generation {
                    render_local_status(&mapper_label, &db_label, &version_label, &status);
                }
            },
        );
    }
}

pub(crate) fn config_db_dir() -> String {
    configured_eggnog_db_dir()
}

pub(crate) fn persist_db_dir(db_dir: &str) -> Result<(), String> {
    super::ncbi_utils::save_eggnog_db_dir(db_dir)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-eggnog-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn annotations_fixture() -> String {
        [
            "#query",
            "seed_ortholog",
            "evalue",
            "score",
            "eggNOG_OGs",
            "tax_ceiling",
            "farthest_donor_lineage",
            "Description",
            "Preferred_name",
            "GOs",
            "EC",
            "KEGG_ko",
            "KEGG_Pathway",
            "KEGG_Module",
            "KEGG_Reaction",
            "KEGG_rclass",
            "BRITE",
            "KEGG_TC",
            "CAZy",
            "BiGG_Reaction",
            "PFAMs",
        ]
        .join("\t")
            + "\n"
            + &[
                "q1",
                "K00001",
                "1e-5",
                "10.0",
                "-",
                "-",
                "-",
                "desc",
                "Pref",
                "GO:0000001,GO:0000002",
                "1.1.1.1",
                "ko:K00001",
                "map00010",
                "-",
                "-",
                "-",
                "-",
                "-",
                "-",
                "-",
                "PF00001",
            ]
            .join("\t")
            + "\n"
    }

    #[test]
    fn converts_annotations_to_gff_and_go_background() {
        let work = temp_dir("convert");
        let annotations = work.join("test.emapper.annotations");
        fs::write(&annotations, annotations_fixture()).unwrap();
        let gff = work.join("test.gff");
        let mut lengths = HashMap::new();
        lengths.insert("q1".to_string(), 100);
        let mut logs = Vec::new();
        assert_eq!(
            annotations_to_gff(&annotations, &gff, &lengths, &mut |message| {
                logs.push(message.to_string())
            })
            .unwrap(),
            1
        );
        let gff_text = fs::read_to_string(&gff).unwrap();
        assert!(gff_text.starts_with("##gff-version 3\n"));
        assert!(gff_text.contains("q1\teggNOG-mapper\tCDS\t1\t100\t10.0\t.\t.\tID=q1;Name=Pref;"));
        assert!(gff_text.contains(";em_PFAMs=PF00001"));
        let query2go = work.join("query2go.tsv");
        assert_eq!(
            annotations_to_query2go(&annotations, &query2go, &mut |message| {
                logs.push(message.to_string())
            })
            .unwrap(),
            1
        );
        assert_eq!(
            fs::read_to_string(&query2go).unwrap(),
            "q1\tGO:0000001,GO:0000002\n"
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn detects_database_state_and_translates_nucleotide_input() {
        let work = temp_dir("db");
        let info = inspect_database(&work.to_string_lossy(), Some("5.0"));
        assert_eq!(info.status, "incomplete");
        assert_eq!(info.missing.len(), DB_REQUIRED_FILES.len());
        for name in DB_REQUIRED_FILES {
            fs::write(work.join(name), "").unwrap();
        }
        let info = inspect_database(&work.to_string_lossy(), Some("5.0"));
        assert_eq!(info.status, "installed");
        assert_eq!(info.missing.len(), 0);

        let input = work.join("cds.fa");
        fs::write(&input, ">q1\nATGAAATAA\n").unwrap();
        let temp = work.join("tmp");
        fs::create_dir_all(&temp).unwrap();
        let mut logs = Vec::new();
        let (prepared, stats) =
            prepare_emapper_input(&input, &temp, &mut |message| logs.push(message.to_string()))
                .unwrap();
        assert_eq!(stats.input_type, "DNA");
        assert_eq!(stats.translated, 1);
        assert_eq!(fs::read_to_string(prepared).unwrap(), ">q1\nMK\n");
        let _ = fs::remove_dir_all(work);
    }

    #[cfg(unix)]
    #[test]
    fn runs_a_stub_mapper_and_moves_selected_outputs() {
        use std::os::unix::fs::PermissionsExt;
        let work = temp_dir("mapper");
        let db = work.join("db");
        fs::create_dir_all(&db).unwrap();
        for name in DB_REQUIRED_FILES {
            fs::write(db.join(name), "").unwrap();
        }
        let emapper = work.join("emapper.py");
        fs::write(
            &emapper,
            r#"#!/bin/sh
out=""
prefix=""
while [ $# -gt 0 ]; do
  case "$1" in
    --version) echo "emapper-2.0"; echo "eggNOG DB version: 5.0"; exit 0;;
    --output_dir) out="$2"; shift 2;;
    -o) prefix="$2"; shift 2;;
    *) shift;;
  esac
done
mkdir -p "$out"
printf '%b\n' '#query\tseed_ortholog\tevalue\tscore\teggNOG_OGs\ttax_ceiling\tfarthest_donor_lineage\tDescription\tPreferred_name\tGOs\tEC\tKEGG_ko\tKEGG_Pathway\tKEGG_Module\tKEGG_Reaction\tKEGG_rclass\tBRITE\tKEGG_TC\tCAZy\tBiGG_Reaction\tPFAMs' 'q1\tK00001\t1e-5\t10.0\t-\t-\t-\tdesc\tPref\tGO:0000001,GO:0000002\t1.1.1.1\tko:K00001\tmap00010\t-\t-\t-\t-\t-\t-\t-\tPF00001' > "$out/$prefix.emapper.annotations"
"#,
        )
        .unwrap();
        let mut permissions = fs::metadata(&emapper).unwrap().permissions();
        permissions.set_mode(0o755);
        fs::set_permissions(&emapper, permissions).unwrap();
        let input = work.join("protein.fa");
        fs::write(&input, ">q1\nEFILPQ\n").unwrap();
        let output_base = work.join("out").join("result");
        let formats = vec!["tsv".to_string(), "gff".to_string(), "bg".to_string()];
        let mut logs = Vec::new();
        let stats = run_eggnog_annotation(
            &input,
            &output_base.to_string_lossy(),
            &formats,
            &db.to_string_lossy(),
            &emapper,
            None,
            &mut |message| logs.push(message.to_string()),
            Some(1),
            Some(0.001),
        )
        .unwrap();
        assert_eq!(stats.rows, 1);
        assert!(Path::new(stats.annotations_path.as_ref().unwrap()).is_file());
        assert!(Path::new(stats.gff_path.as_ref().unwrap()).is_file());
        assert!(Path::new(stats.bg_path.as_ref().unwrap()).is_file());
        assert_eq!(stats.outputs.len(), 3);
        assert!(logs.iter().any(|line| {
            line.contains("[GOAnno] Annotated 1 query row(s), 1 GFF row(s), 1 background gene(s).")
        }));
        let _ = fs::remove_dir_all(work);
    }
}
