use std::collections::HashSet;
use std::ffi::OsString;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{Duration, Instant};

use super::json::{self, Json};

pub(crate) const EUTILS_BASE: &str = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/";
const TOOL_NAME: &str = "GNtools";
const USER_AGENT: &str = "GNtools/GTK4 NCBI fetch";

const NUCLEOTIDE_PREFIXES: [&str; 10] = [
    "NM_", "NR_", "NC_", "NG_", "NT_", "NW_", "NZ_", "XM_", "XR_", "AC_",
];
const PROTEIN_PREFIXES: [&str; 5] = ["NP_", "XP_", "WP_", "YP_", "AP_"];

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum NcbiHttpError {
    Http { status: u16, body: String },
    Transport(String),
}

pub(crate) trait NcbiHttp {
    fn post(&mut self, url: &str, params: &[(String, String)]) -> Result<String, NcbiHttpError>;
    fn sleep(&mut self, seconds: f64);
}

pub(crate) struct CurlNcbiHttp;

impl NcbiHttp for CurlNcbiHttp {
    fn post(&mut self, url: &str, params: &[(String, String)]) -> Result<String, NcbiHttpError> {
        let executable =
            std::env::var_os("GNTOOLS_NCBI_CURL").unwrap_or_else(|| OsString::from("curl"));
        let mut command = Command::new(executable);
        command
            .arg("--silent")
            .arg("--show-error")
            .arg("--location")
            .arg("--max-time")
            .arg("40")
            .arg("--user-agent")
            .arg(USER_AGENT)
            .arg("--write-out")
            .arg("\n%{http_code}")
            .arg("--request")
            .arg("POST");
        for (key, value) in params {
            command
                .arg("--data-urlencode")
                .arg(format!("{key}={value}"));
        }
        command.arg(url);
        let output = command
            .output()
            .map_err(|error| NcbiHttpError::Transport(format!("could not run curl: {error}")))?;
        let stdout = String::from_utf8_lossy(&output.stdout).into_owned();
        if !output.status.success() {
            let stderr = String::from_utf8_lossy(&output.stderr);
            let message = stderr.trim();
            if message.is_empty() {
                return Err(NcbiHttpError::Transport(format!(
                    "curl exited with status {}",
                    output.status
                )));
            }
            return Err(NcbiHttpError::Transport(message.to_string()));
        }
        let (status, body) = split_curl_response(&stdout);
        if status >= 400 {
            return Err(NcbiHttpError::Http { status, body });
        }
        Ok(body)
    }

    fn sleep(&mut self, seconds: f64) {
        std::thread::sleep(Duration::from_secs_f64(seconds));
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum IdKind {
    Gene,
    Gi,
    Nucleotide,
    Protein,
    Accession,
    Text,
}

impl IdKind {
    pub(crate) fn as_str(&self) -> &'static str {
        match self {
            IdKind::Gene => "gene",
            IdKind::Gi => "gi",
            IdKind::Nucleotide => "nucleotide",
            IdKind::Protein => "protein",
            IdKind::Accession => "accession",
            IdKind::Text => "text",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ESearchResult {
    pub(crate) ids: Vec<String>,
    pub(crate) count: usize,
    pub(crate) translation: String,
}

pub(crate) struct NcbiClient {
    email: String,
    api_key: String,
    last_request: Option<Instant>,
}

impl NcbiClient {
    pub(crate) fn new(email: &str, api_key: &str) -> Self {
        Self {
            email: email.to_string(),
            api_key: api_key.to_string(),
            last_request: None,
        }
    }

    pub(crate) fn from_config() -> Self {
        Self::new(
            &config_value("ncbi_email", "GNTOOLS_NCBI_EMAIL"),
            &config_value("ncbi_api_key", "GNTOOLS_NCBI_API_KEY"),
        )
    }

    fn throttle(&mut self, http: &mut dyn NcbiHttp) {
        let interval = if self.api_key.is_empty() { 0.35 } else { 0.11 };
        if let Some(last) = self.last_request {
            let elapsed = last.elapsed().as_secs_f64();
            if elapsed < interval {
                http.sleep(interval - elapsed);
            }
        }
        self.last_request = Some(Instant::now());
    }

    fn request(
        &mut self,
        http: &mut dyn NcbiHttp,
        endpoint: &str,
        mut params: Vec<(String, String)>,
        retmode: &str,
    ) -> Result<String, String> {
        if !params.iter().any(|(key, _value)| key == "tool") {
            params.push(("tool".to_string(), TOOL_NAME.to_string()));
        }
        if !self.email.is_empty() && !params.iter().any(|(key, _value)| key == "email") {
            params.push(("email".to_string(), self.email.clone()));
        }
        if !self.api_key.is_empty() && !params.iter().any(|(key, _value)| key == "api_key") {
            params.push(("api_key".to_string(), self.api_key.clone()));
        }
        if !params.iter().any(|(key, _value)| key == "retmode") {
            params.push(("retmode".to_string(), retmode.to_string()));
        }

        let url = format!("{EUTILS_BASE}{endpoint}");
        let mut last_error = String::new();
        for attempt in 0..=2 {
            self.throttle(http);
            match http.post(&url, &params) {
                Ok(text) => {
                    if retmode == "json" {
                        if let Err(error) = json::parse(&text) {
                            last_error = error;
                            if attempt < 2 {
                                http.sleep(1.0 * (attempt + 1) as f64);
                            }
                            continue;
                        }
                    }
                    return Ok(text);
                }
                Err(NcbiHttpError::Http { status, body }) => {
                    let body: String = body.chars().take(400).collect();
                    last_error = format!("NCBI HTTP {status}: {body}");
                    if !matches!(status, 429 | 500 | 502 | 503 | 504) {
                        return Err(last_error);
                    }
                    if attempt < 2 {
                        http.sleep(1.5 * (attempt + 1) as f64);
                    }
                }
                Err(NcbiHttpError::Transport(message)) => {
                    last_error = message;
                    if attempt < 2 {
                        http.sleep(1.0 * (attempt + 1) as f64);
                    }
                }
            }
        }
        Err(last_error)
    }

    pub(crate) fn esearch(
        &mut self,
        http: &mut dyn NcbiHttp,
        db: &str,
        term: &str,
        retmax: usize,
        retstart: usize,
    ) -> Result<ESearchResult, String> {
        let text = self.request(
            http,
            "esearch.fcgi",
            vec![
                ("db".to_string(), db.to_string()),
                ("term".to_string(), term.to_string()),
                ("retmax".to_string(), retmax.to_string()),
                ("retstart".to_string(), retstart.to_string()),
            ],
            "json",
        )?;
        let parsed = json::parse(&text)?;
        let Some(result) = parsed.get("esearchresult") else {
            return Ok(ESearchResult {
                ids: Vec::new(),
                count: 0,
                translation: String::new(),
            });
        };
        if let Some(error) = result.get("ERROR").and_then(Json::as_str) {
            if !error.is_empty() {
                return Err(error.to_string());
            }
        }
        let ids = result
            .get("idlist")
            .and_then(Json::as_array)
            .map(|values| {
                values
                    .iter()
                    .filter_map(Json::scalar_string)
                    .collect::<Vec<_>>()
            })
            .unwrap_or_default();
        let count = result
            .get("count")
            .and_then(Json::scalar_string)
            .and_then(|value| value.parse::<usize>().ok())
            .unwrap_or(ids.len());
        let translation = result
            .get("querytranslation")
            .and_then(Json::as_str)
            .unwrap_or("")
            .to_string();
        Ok(ESearchResult {
            ids,
            count,
            translation,
        })
    }

    pub(crate) fn elink(
        &mut self,
        http: &mut dyn NcbiHttp,
        dbfrom: &str,
        db: &str,
        ids: &[String],
    ) -> Result<Vec<String>, String> {
        if ids.is_empty() {
            return Ok(Vec::new());
        }
        let text = self.request(
            http,
            "elink.fcgi",
            vec![
                ("dbfrom".to_string(), dbfrom.to_string()),
                ("db".to_string(), db.to_string()),
                ("id".to_string(), ids.join(",")),
            ],
            "json",
        )?;
        let parsed = json::parse(&text)?;
        let mut linked = Vec::new();
        let mut seen = HashSet::new();
        if let Some(linksets) = parsed.get("linksets").and_then(Json::as_array) {
            for linkset in linksets {
                let Some(linksetdbs) = linkset.get("linksetdbs").and_then(Json::as_array) else {
                    continue;
                };
                for linksetdb in linksetdbs {
                    let Some(links) = linksetdb.get("links").and_then(Json::as_array) else {
                        continue;
                    };
                    for item in links {
                        if let Some(item) = item.scalar_string() {
                            if seen.insert(item.clone()) {
                                linked.push(item);
                            }
                        }
                    }
                }
            }
        }
        Ok(linked)
    }

    pub(crate) fn efetch(
        &mut self,
        http: &mut dyn NcbiHttp,
        db: &str,
        ids: &[String],
        rettype: &str,
    ) -> Result<String, String> {
        if ids.is_empty() {
            return Ok(String::new());
        }
        let mut chunks = Vec::new();
        for chunk in ids.chunks(200) {
            let text = self.request(
                http,
                "efetch.fcgi",
                vec![
                    ("db".to_string(), db.to_string()),
                    ("id".to_string(), chunk.join(",")),
                    ("rettype".to_string(), rettype.to_string()),
                    ("retmode".to_string(), "text".to_string()),
                ],
                "text",
            )?;
            if !text.is_empty() {
                chunks.push(text);
            }
        }
        Ok(chunks.join("\n"))
    }
}

fn split_curl_response(output: &str) -> (u16, String) {
    if let Some((body, status)) = output.rsplit_once('\n') {
        if status.len() == 3
            && status.bytes().all(|byte| byte.is_ascii_digit())
            && let Ok(code) = status.parse::<u16>()
        {
            return (code, body.to_string());
        }
    }
    (0, output.to_string())
}

pub(crate) fn home_dir() -> PathBuf {
    if let Some(home) = std::env::var_os("HOME").filter(|value| !value.is_empty()) {
        return PathBuf::from(home);
    }
    if cfg!(target_os = "windows") {
        if let Some(profile) = std::env::var_os("USERPROFILE").filter(|value| !value.is_empty()) {
            return PathBuf::from(profile);
        }
        if let (Some(drive), Some(path)) = (
            std::env::var_os("HOMEDRIVE").filter(|value| !value.is_empty()),
            std::env::var_os("HOMEPATH").filter(|value| !value.is_empty()),
        ) {
            return PathBuf::from(format!(
                "{}{}",
                drive.to_string_lossy(),
                path.to_string_lossy()
            ));
        }
    }
    std::env::current_dir()
        .ok()
        .unwrap_or_else(|| PathBuf::from("."))
}

pub(crate) fn config_file_path() -> PathBuf {
    home_dir()
        .join(".config")
        .join("tbtools")
        .join("config.json")
}

fn read_config_json() -> Option<Json> {
    let text = fs::read_to_string(config_file_path()).ok()?;
    json::parse(&text).ok()
}

fn last_directory_from(path: &Path) -> Option<PathBuf> {
    let text = fs::read_to_string(path).ok()?;
    let parsed = json::parse(&text).ok()?;
    parsed
        .get("last_dir")
        .and_then(Json::as_str)
        .filter(|value| !value.is_empty())
        .map(PathBuf::from)
}

pub(crate) fn last_directory() -> Option<PathBuf> {
    match read_config_json() {
        Some(parsed) => match parsed.get("last_dir").and_then(Json::as_str) {
            Some(_) => last_directory_from(&config_file_path()),
            // Missing key: Python keeps its home-directory default.
            None => Some(home_dir()),
        },
        None => Some(home_dir()),
    }
}

pub(crate) fn config_value(key: &str, env_name: &str) -> String {
    if let Some(value) = std::env::var_os(env_name) {
        return value.to_string_lossy().into_owned();
    }
    read_config_json()
        .as_ref()
        .and_then(|parsed| parsed.get(key))
        .and_then(Json::as_str)
        .unwrap_or("")
        .to_string()
}

pub(crate) fn positive_integer(value: &str) -> Option<usize> {
    let value = super::python_numeric::parse_python_int(value)?;
    if value <= 0 {
        return None;
    }
    Some(usize::try_from(value).unwrap_or(usize::MAX))
}

pub(crate) fn smart_max_records() -> usize {
    if let Some(value) = std::env::var_os("GNTOOLS_SMART_MAX_RECORDS") {
        if let Some(value) = positive_integer(&value.to_string_lossy()) {
            return value;
        }
    }
    read_config_json()
        .as_ref()
        .and_then(|parsed| parsed.get("smart_max_records"))
        .and_then(Json::scalar_string)
        .and_then(|value| positive_integer(&value))
        .unwrap_or(10)
}

fn default_config_entries() -> Vec<(String, Json)> {
    let home = home_dir();
    let config_dir = home.join(".config").join("tbtools");
    vec![
        (
            "blast_db_dir".to_string(),
            Json::String(config_dir.join("blast_dbs").to_string_lossy().into_owned()),
        ),
        ("raxml_threads".to_string(), Json::Number("4".to_string())),
        (
            "last_dir".to_string(),
            Json::String(home.to_string_lossy().into_owned()),
        ),
        ("ncbi_email".to_string(), Json::String(String::new())),
        ("ncbi_api_key".to_string(), Json::String(String::new())),
        (
            "smart_max_records".to_string(),
            Json::Number("10".to_string()),
        ),
        (
            "eggnog_db_dir".to_string(),
            Json::String(
                home.join(".local")
                    .join("share")
                    .join("gntools")
                    .join("eggnog-mapper")
                    .to_string_lossy()
                    .into_owned(),
            ),
        ),
    ]
}

fn set_object_entry(entries: &mut [(String, Json)], key: &str, value: Json) {
    if let Some((_name, existing)) = entries.iter_mut().find(|(name, _existing)| name == key) {
        *existing = value;
    }
}

fn set_or_append_entry(entries: &mut Vec<(String, Json)>, key: &str, value: Json) {
    if let Some((_name, existing)) = entries.iter_mut().find(|(name, _existing)| name == key) {
        *existing = value;
    } else {
        entries.push((key.to_string(), value));
    }
}

fn update_config_at(path: &Path, key: &str, value: Json) -> Result<(), String> {
    let mut entries = default_config_entries();
    if let Ok(text) = fs::read_to_string(path) {
        if let Ok(Json::Object(loaded)) = json::parse(&text) {
            for (loaded_key, loaded_value) in loaded {
                set_or_append_entry(&mut entries, &loaded_key, loaded_value);
            }
        }
    }
    set_or_append_entry(&mut entries, key, value);
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).map_err(|error| error.to_string())?;
    }
    let text = json::to_pretty(&Json::Object(entries));
    fs::write(path, text).map_err(|error| error.to_string())
}

pub(crate) fn save_last_directory(directory: &Path) -> Result<(), String> {
    update_config_at(
        &config_file_path(),
        "last_dir",
        Json::String(directory.to_string_lossy().into_owned()),
    )
}

pub(crate) fn save_eggnog_db_dir(db_dir: &str) -> Result<(), String> {
    update_config_at(
        &config_file_path(),
        "eggnog_db_dir",
        Json::String(db_dir.to_string()),
    )?;
    fs::create_dir_all(db_dir).map_err(|error| error.to_string())
}

pub(crate) fn save_config_at(
    path: &Path,
    email: &str,
    api_key: &str,
    max_records: usize,
) -> Result<(), String> {
    let mut entries = default_config_entries();
    if let Ok(text) = fs::read_to_string(path) {
        if let Ok(Json::Object(loaded)) = json::parse(&text) {
            for (key, value) in loaded {
                set_or_append_entry(&mut entries, &key, value);
            }
        }
    }
    set_object_entry(&mut entries, "ncbi_email", Json::String(email.to_string()));
    set_object_entry(
        &mut entries,
        "ncbi_api_key",
        Json::String(api_key.to_string()),
    );
    set_object_entry(
        &mut entries,
        "smart_max_records",
        Json::Number(max_records.to_string()),
    );
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).map_err(|error| error.to_string())?;
    }
    let text = json::to_pretty(&Json::Object(entries));
    fs::write(path, text).map_err(|error| error.to_string())
}

pub(crate) fn save_smart_config(
    email: &str,
    api_key: &str,
    max_records: usize,
) -> Result<(), String> {
    save_config_at(&config_file_path(), email, api_key, max_records)
}

fn split_python_lines(text: &str) -> impl Iterator<Item = &str> {
    text.split(|character: char| {
        matches!(
            character,
            '\n' | '\r'
                | '\u{000B}'
                | '\u{000C}'
                | '\u{001C}'
                | '\u{001D}'
                | '\u{001E}'
                | '\u{0085}'
                | '\u{2028}'
                | '\u{2029}'
        )
    })
}

pub(crate) fn parse_id_list(text: &str) -> (Vec<String>, usize) {
    let mut ids = Vec::new();
    let mut seen = HashSet::new();
    let mut duplicates = 0;
    for raw in split_python_lines(text) {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let line = line.split('#').next().unwrap_or("").trim();
        if line.is_empty() {
            continue;
        }
        for token in line.split(|character: char| {
            character.is_whitespace() || character == ',' || character == ';'
        }) {
            let token = token.trim();
            if token.is_empty() {
                continue;
            }
            if seen.insert(token.to_string()) {
                ids.push(token.to_string());
            } else {
                duplicates += 1;
            }
        }
    }
    (ids, duplicates)
}

fn strip_version(value: &str) -> &str {
    let Some(position) = value.rfind('.') else {
        return value;
    };
    let suffix = &value[position + 1..];
    if !suffix.is_empty() && suffix.chars().all(|character| character.is_ascii_digit()) {
        &value[..position]
    } else {
        value
    }
}

fn is_accession(value: &str) -> bool {
    let base = strip_version(value);
    let prefix_len = base
        .bytes()
        .take_while(|byte| byte.is_ascii_alphabetic())
        .count();
    if !(1..=4).contains(&prefix_len) {
        return false;
    }
    let digits = &base[prefix_len..];
    digits.len() >= 5 && digits.bytes().all(|byte| byte.is_ascii_digit())
}

pub(crate) fn detect_id_kind(raw: &str) -> (IdKind, String) {
    let value = raw.trim();
    let lower = value.to_ascii_lowercase();
    if lower.starts_with("geneid") {
        let rest = value[6..].trim_start();
        if let Some(rest) = rest.strip_prefix(':').or_else(|| rest.strip_prefix('=')) {
            let rest = rest.trim_start();
            if !rest.is_empty() && !rest.chars().any(char::is_whitespace) {
                return (IdKind::Gene, rest.to_string());
            }
        }
    }
    if lower.starts_with("gi") {
        let rest = value[2..].trim_start();
        let rest = rest
            .strip_prefix(':')
            .or_else(|| rest.strip_prefix('='))
            .unwrap_or(rest)
            .trim_start();
        if !rest.is_empty() && rest.chars().all(|character| character.is_ascii_digit()) {
            return (IdKind::Gi, rest.to_string());
        }
    }
    if !value.is_empty() && value.chars().all(|character| character.is_ascii_digit()) {
        return (IdKind::Gi, value.to_string());
    }
    let base = strip_version(value);
    let upper = base.to_ascii_uppercase();
    if NUCLEOTIDE_PREFIXES
        .iter()
        .any(|prefix| upper.starts_with(prefix))
    {
        return (IdKind::Nucleotide, value.to_string());
    }
    if PROTEIN_PREFIXES
        .iter()
        .any(|prefix| upper.starts_with(prefix))
    {
        return (IdKind::Protein, value.to_string());
    }
    if is_accession(value) {
        return (IdKind::Accession, value.to_string());
    }
    (IdKind::Text, value.to_string())
}

pub(crate) fn sequence_rettype(db: &str, seq_format: &str) -> String {
    let format = seq_format.to_ascii_lowercase();
    if matches!(format.as_str(), "fasta" | "fa" | "fna" | "faa") {
        return "fasta".to_string();
    }
    if db.eq_ignore_ascii_case("protein") {
        return "gp".to_string();
    }
    "gb".to_string()
}

pub(crate) fn extract_record_ids(text: &str, seq_format: &str) -> Vec<String> {
    let format = seq_format.to_ascii_lowercase();
    let mut ids = Vec::new();
    if matches!(format.as_str(), "fasta" | "fa" | "fna" | "faa") {
        for line in text.lines() {
            if let Some(rest) = line.strip_prefix('>') {
                if let Some(id) = rest.split_whitespace().next() {
                    ids.push(id.to_string());
                }
            }
        }
    } else {
        ids.extend(super::genbank_utils::record_ids_from_genbank(text));
    }
    ids
}

fn search_accession(
    client: &mut NcbiClient,
    http: &mut dyn NcbiHttp,
    db: &str,
    raw_id: &str,
    retmax: usize,
    queries: &mut Vec<(String, String)>,
) -> Result<Vec<String>, String> {
    let mut term = format!("{raw_id}[ACCN]");
    queries.push((db.to_string(), term.clone()));
    let mut ids = client.esearch(http, db, &term, retmax, 0)?.ids;
    if ids.is_empty() {
        let base = strip_version(raw_id);
        if base != raw_id {
            term = format!("{base}[ACCN]");
            queries.push((db.to_string(), term.clone()));
            ids = client.esearch(http, db, &term, retmax, 0)?.ids;
        }
    }
    Ok(ids)
}

pub(crate) fn search_sequence_id(
    client: &mut NcbiClient,
    http: &mut dyn NcbiHttp,
    db: &str,
    raw_id: &str,
    greedy: bool,
    retmax: usize,
) -> Result<(Vec<String>, Vec<(String, String)>), String> {
    let (kind, value) = detect_id_kind(raw_id);
    let mut queries = Vec::new();
    let ids = match kind {
        IdKind::Gi => {
            let term = format!("{value}[GI]");
            queries.push((db.to_string(), term.clone()));
            client.esearch(http, db, &term, retmax, 0)?.ids
        }
        IdKind::Nucleotide | IdKind::Protein | IdKind::Accession => {
            search_accession(client, http, db, &value, retmax, &mut queries)?
        }
        IdKind::Gene | IdKind::Text => {
            queries.push((db.to_string(), raw_id.to_string()));
            client.esearch(http, db, raw_id, retmax, 0)?.ids
        }
    };
    if ids.is_empty() && greedy && queries.last().map(|(_db, term)| term.as_str()) != Some(raw_id) {
        queries.push((db.to_string(), raw_id.to_string()));
        return Ok((client.esearch(http, db, raw_id, retmax, 0)?.ids, queries));
    }
    Ok((ids, queries))
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct SmartInfo {
    pub(crate) input: String,
    pub(crate) detected: String,
    pub(crate) source_db: String,
    pub(crate) target_db: String,
    pub(crate) target_uids: Vec<String>,
    pub(crate) status: String,
    pub(crate) message: String,
    pub(crate) queries: Vec<(String, String)>,
    pub(crate) fetched_ids: Vec<String>,
}

fn finish_smart(
    mut info: SmartInfo,
    target_uids: Vec<String>,
    status: &str,
    message: String,
    max_records: usize,
) -> SmartInfo {
    let mut clean = Vec::new();
    let mut seen = HashSet::new();
    if max_records > 0 {
        for uid in target_uids {
            if seen.insert(uid.clone()) {
                clean.push(uid);
                if clean.len() >= max_records {
                    break;
                }
            }
        }
    }
    info.target_uids = clean;
    info.status = status.to_string();
    info.message = message;
    info
}

fn all_digits(value: &str) -> bool {
    !value.is_empty() && value.chars().all(|character| character.is_ascii_digit())
}

pub(crate) fn smart_resolve_id(
    client: &mut NcbiClient,
    http: &mut dyn NcbiHttp,
    raw_id: &str,
    target_db: &str,
    max_records: usize,
    retmax: usize,
) -> Result<SmartInfo, String> {
    let (kind, value) = detect_id_kind(raw_id);
    let mut info = SmartInfo {
        input: raw_id.to_string(),
        detected: kind.as_str().to_string(),
        source_db: String::new(),
        target_db: target_db.to_string(),
        target_uids: Vec::new(),
        status: "NO_HIT".to_string(),
        message: String::new(),
        queries: Vec::new(),
        fetched_ids: Vec::new(),
    };
    let other_db = if target_db == "protein" {
        "nuccore"
    } else {
        "protein"
    };

    match kind {
        IdKind::Gene => {
            let term = format!("{value}[UID]");
            info.queries.push(("gene".to_string(), term.clone()));
            let mut gene_ids = client.esearch(http, "gene", &term, retmax, 0)?.ids;
            if gene_ids.is_empty() && !all_digits(&value) {
                info.queries.push(("gene".to_string(), value.clone()));
                gene_ids = client.esearch(http, "gene", &value, retmax, 0)?.ids;
            }
            if gene_ids.is_empty() {
                return Ok(finish_smart(
                    info,
                    Vec::new(),
                    "NO_HIT",
                    "No gene record found.".to_string(),
                    max_records,
                ));
            }
            info.source_db = "gene".to_string();
            let target_uids = if target_db == "gene" {
                gene_ids
            } else {
                let slice = &gene_ids[..max_records.min(gene_ids.len())];
                client.elink(http, "gene", target_db, slice)?
            };
            if target_uids.is_empty() {
                return Ok(finish_smart(
                    info,
                    Vec::new(),
                    "NO_LINK",
                    format!("No linked {target_db} records found for this gene."),
                    max_records,
                ));
            }
            return Ok(finish_smart(
                info,
                target_uids,
                "OK",
                String::new(),
                max_records,
            ));
        }
        IdKind::Nucleotide | IdKind::Protein => {
            let source_db = if kind == IdKind::Nucleotide {
                "nuccore"
            } else {
                "protein"
            };
            if source_db == target_db {
                let ids =
                    search_accession(client, http, target_db, &value, retmax, &mut info.queries)?;
                if ids.is_empty() {
                    return Ok(finish_smart(
                        info,
                        Vec::new(),
                        "NO_HIT",
                        format!("No record found in {target_db}."),
                        max_records,
                    ));
                }
                info.source_db = source_db.to_string();
                return Ok(finish_smart(info, ids, "OK", String::new(), max_records));
            }
            let ids = search_accession(client, http, source_db, &value, retmax, &mut info.queries)?;
            if ids.is_empty() {
                return Ok(finish_smart(
                    info,
                    Vec::new(),
                    "NO_HIT",
                    format!("No record found in {source_db}."),
                    max_records,
                ));
            }
            info.source_db = source_db.to_string();
            let slice = &ids[..max_records.min(ids.len())];
            let target_uids = client.elink(http, source_db, target_db, slice)?;
            if target_uids.is_empty() {
                return Ok(finish_smart(
                    info,
                    Vec::new(),
                    "NO_LINK",
                    format!("No linked {target_db} records found for this {source_db} accession."),
                    max_records,
                ));
            }
            return Ok(finish_smart(
                info,
                target_uids,
                "OK",
                String::new(),
                max_records,
            ));
        }
        IdKind::Gi => {
            for source_db in [target_db, other_db] {
                let term = format!("{value}[GI]");
                info.queries.push((source_db.to_string(), term.clone()));
                let ids = client.esearch(http, source_db, &term, retmax, 0)?.ids;
                if ids.is_empty() {
                    continue;
                }
                info.source_db = source_db.to_string();
                if source_db == target_db {
                    return Ok(finish_smart(info, ids, "OK", String::new(), max_records));
                }
                let slice = &ids[..max_records.min(ids.len())];
                let target_uids = client.elink(http, source_db, target_db, slice)?;
                if !target_uids.is_empty() {
                    return Ok(finish_smart(
                        info,
                        target_uids,
                        "OK",
                        String::new(),
                        max_records,
                    ));
                }
                return Ok(finish_smart(
                    info,
                    Vec::new(),
                    "NO_LINK",
                    format!("No linked {target_db} records found for this GI."),
                    max_records,
                ));
            }
            return Ok(finish_smart(
                info,
                Vec::new(),
                "NO_HIT",
                "No record found for this GI in nuccore or protein.".to_string(),
                max_records,
            ));
        }
        IdKind::Accession | IdKind::Text => {
            for source_db in [target_db, other_db] {
                let ids = if kind == IdKind::Accession {
                    search_accession(client, http, source_db, &value, retmax, &mut info.queries)?
                } else {
                    info.queries.push((source_db.to_string(), value.clone()));
                    client.esearch(http, source_db, &value, retmax, 0)?.ids
                };
                if ids.is_empty() {
                    continue;
                }
                info.source_db = source_db.to_string();
                if source_db == target_db {
                    return Ok(finish_smart(info, ids, "OK", String::new(), max_records));
                }
                let slice = &ids[..max_records.min(ids.len())];
                let target_uids = client.elink(http, source_db, target_db, slice)?;
                if !target_uids.is_empty() {
                    return Ok(finish_smart(
                        info,
                        target_uids,
                        "OK",
                        String::new(),
                        max_records,
                    ));
                }
                return Ok(finish_smart(
                    info,
                    Vec::new(),
                    "NO_LINK",
                    format!("No linked {target_db} records found."),
                    max_records,
                ));
            }
            return Ok(finish_smart(
                info,
                Vec::new(),
                "NO_HIT",
                "No NCBI record found.".to_string(),
                max_records,
            ));
        }
    }
}

pub(crate) fn smart_fetch_one(
    client: &mut NcbiClient,
    http: &mut dyn NcbiHttp,
    raw_id: &str,
    target_db: &str,
    seq_format: &str,
    max_records: usize,
) -> Result<(SmartInfo, String), String> {
    let mut info = smart_resolve_id(client, http, raw_id, target_db, max_records, 20)?;
    if info.status != "OK" {
        return Ok((info, String::new()));
    }
    let rettype = sequence_rettype(target_db, seq_format);
    let text = match client.efetch(http, target_db, &info.target_uids, &rettype) {
        Ok(text) => text,
        Err(error) => {
            info.status = "FETCH_ERROR".to_string();
            info.message = error;
            return Ok((info, String::new()));
        }
    };
    let record_ids = extract_record_ids(&text, seq_format);
    if text.trim().is_empty() || record_ids.is_empty() {
        info.status = "EMPTY".to_string();
        info.message = "NCBI returned no sequence records.".to_string();
        return Ok((info, String::new()));
    }
    info.fetched_ids = record_ids;
    Ok((info, text))
}

#[cfg(test)]
mod tests {
    use super::*;

    struct ScriptedHttp {
        responses: std::collections::VecDeque<Result<String, NcbiHttpError>>,
        calls: Vec<(String, Vec<(String, String)>)>,
    }

    impl NcbiHttp for ScriptedHttp {
        fn post(
            &mut self,
            url: &str,
            params: &[(String, String)],
        ) -> Result<String, NcbiHttpError> {
            self.calls.push((url.to_string(), params.to_vec()));
            self.responses
                .pop_front()
                .unwrap_or_else(|| Err(NcbiHttpError::Transport("unexpected request".to_string())))
        }

        fn sleep(&mut self, _seconds: f64) {}
    }

    #[test]
    fn parses_python_style_id_lists() {
        let (ids, duplicates) =
            parse_id_list("# comment\nAB123, CD456;AB123  # inline\n\n  EF789  \n# tail\n");
        assert_eq!(ids, vec!["AB123", "CD456", "EF789"]);
        assert_eq!(duplicates, 1);
    }

    #[test]
    fn curl_response_splits_status_and_body() {
        assert_eq!(split_curl_response("\n200"), (200, String::new()));
        assert_eq!(
            split_curl_response("line1\nline2\n404"),
            (404, "line1\nline2".to_string())
        );
        assert_eq!(split_curl_response("body\n"), (0, "body\n".to_string()));
    }

    #[test]
    fn http_errors_include_truncated_bodies_and_retry_statuses() {
        let mut http = ScriptedHttp {
            responses: std::collections::VecDeque::from([Err(NcbiHttpError::Http {
                status: 404,
                body: "x".repeat(500),
            })]),
            calls: Vec::new(),
        };
        let mut client = NcbiClient::new("", "");
        let error = client.esearch(&mut http, "nuccore", "x", 5, 0).unwrap_err();
        assert_eq!(error, format!("NCBI HTTP 404: {}", "x".repeat(400)));
        assert_eq!(http.calls.len(), 1);

        let mut http = ScriptedHttp {
            responses: std::collections::VecDeque::from([
                Err(NcbiHttpError::Http {
                    status: 503,
                    body: "busy".to_string(),
                }),
                Err(NcbiHttpError::Http {
                    status: 503,
                    body: "busy".to_string(),
                }),
                Err(NcbiHttpError::Http {
                    status: 503,
                    body: "busy".to_string(),
                }),
            ]),
            calls: Vec::new(),
        };
        let error = client.esearch(&mut http, "nuccore", "x", 5, 0).unwrap_err();
        assert_eq!(error, "NCBI HTTP 503: busy");
        assert_eq!(http.calls.len(), 3);
    }

    #[test]
    fn json_errors_match_python_and_are_retried() {
        let mut http = ScriptedHttp {
            responses: std::collections::VecDeque::from([
                Ok("not json".to_string()),
                Ok("not json".to_string()),
                Ok("not json".to_string()),
            ]),
            calls: Vec::new(),
        };
        let mut client = NcbiClient::new("", "");
        let error = client.esearch(&mut http, "nuccore", "x", 5, 0).unwrap_err();
        assert_eq!(error, "Expecting value: line 1 column 1 (char 0)");
        assert_eq!(http.calls.len(), 3);
    }

    #[test]
    fn detects_identifiers_like_python() {
        assert_eq!(detect_id_kind("gi:123"), (IdKind::Gi, "123".to_string()));
        assert_eq!(detect_id_kind("12345"), (IdKind::Gi, "12345".to_string()));
        assert_eq!(
            detect_id_kind("NM_001.2"),
            (IdKind::Nucleotide, "NM_001.2".to_string())
        );
        assert_eq!(
            detect_id_kind("NP_001"),
            (IdKind::Protein, "NP_001".to_string())
        );
        assert_eq!(
            detect_id_kind("ABC12345"),
            (IdKind::Accession, "ABC12345".to_string())
        );
        assert_eq!(
            detect_id_kind("geneid: 456"),
            (IdKind::Gene, "456".to_string())
        );
        assert_eq!(
            detect_id_kind("some text"),
            (IdKind::Text, "some text".to_string())
        );
        assert_eq!(
            detect_id_kind("gi|123"),
            (IdKind::Text, "gi|123".to_string())
        );
    }

    #[test]
    fn rettypes_and_record_ids_match_python() {
        assert_eq!(sequence_rettype("nuccore", "Fasta"), "fasta");
        assert_eq!(sequence_rettype("nuccore", "GenBank"), "gb");
        assert_eq!(sequence_rettype("protein", "GenBank"), "gp");
        assert_eq!(
            extract_record_ids(">id1 description\nACGT\n>id2\nTT\n", "Fasta"),
            vec!["id1", "id2"]
        );
        assert_eq!(
            extract_record_ids(
                "LOCUS       NC_000001               100 bp    DNA\nORIGIN\n//\nLOCUS       NC_000002\n",
                "GenBank"
            ),
            vec!["NC_000001", "NC_000002"]
        );
        assert_eq!(
            extract_record_ids(
                "LOCUS       NM_000240               100 bp    DNA\nACCESSION   NM_000240\nVERSION     NM_000240.4\nORIGIN\n//\n",
                "GenBank"
            ),
            vec!["NM_000240.4"]
        );
    }

    #[test]
    fn esearch_parses_ids_and_errors() {
        let mut http = ScriptedHttp {
            responses: std::collections::VecDeque::from([
                Ok(
                    "{\"esearchresult\":{\"idlist\":[\"1\",\"2\"],\"count\":\"2\",\"querytranslation\":\"q\"}}"
                        .to_string(),
                ),
                Ok(
                    "{\"esearchresult\":{\"ERROR\":\"Invalid query\",\"idlist\":[]}}".to_string(),
                ),
            ]),
            calls: Vec::new(),
        };
        let mut client = NcbiClient::new("user@example.org", "key");
        let result = client
            .esearch(&mut http, "nuccore", "NM_001[ACCN]", 5, 0)
            .unwrap();
        assert_eq!(result.ids, vec!["1", "2"]);
        assert_eq!(result.count, 2);
        assert_eq!(result.translation, "q");
        assert_eq!(
            client
                .esearch(&mut http, "nuccore", "bad", 5, 0)
                .unwrap_err(),
            "Invalid query"
        );
        let (url, params) = &http.calls[0];
        assert!(url.ends_with("esearch.fcgi"));
        assert!(params.contains(&("tool".to_string(), "GNtools".to_string())));
        assert!(params.contains(&("email".to_string(), "user@example.org".to_string())));
        assert!(params.contains(&("api_key".to_string(), "key".to_string())));
        assert!(params.contains(&("retmode".to_string(), "json".to_string())));
    }

    #[test]
    fn search_retries_versioned_accessions() {
        let mut http = ScriptedHttp {
            responses: std::collections::VecDeque::from([
                Ok("{\"esearchresult\":{\"idlist\":[]}}".to_string()),
                Ok("{\"esearchresult\":{\"idlist\":[\"42\"]}}".to_string()),
            ]),
            calls: Vec::new(),
        };
        let mut client = NcbiClient::new("", "");
        let (ids, queries) =
            search_sequence_id(&mut client, &mut http, "nuccore", "NC_000001.1", false, 5).unwrap();
        assert_eq!(ids, vec!["42"]);
        assert_eq!(
            queries,
            vec![
                ("nuccore".to_string(), "NC_000001.1[ACCN]".to_string()),
                ("nuccore".to_string(), "NC_000001[ACCN]".to_string()),
            ]
        );
    }

    #[test]
    fn elink_parses_nested_links() {
        let mut http = ScriptedHttp {
            responses: std::collections::VecDeque::from([Ok(
                "{\"linksets\":[{\"linksetdbs\":[{\"links\":[\"11\",\"22\"]},{\"links\":[\"22\",\"33\"]}]}]}"
                    .to_string(),
            )]),
            calls: Vec::new(),
        };
        let mut client = NcbiClient::new("", "");
        let linked = client
            .elink(
                &mut http,
                "gene",
                "protein",
                &["1".to_string(), "2".to_string()],
            )
            .unwrap();
        assert_eq!(linked, vec!["11", "22", "33"]);
        assert!(http.calls[0].0.ends_with("elink.fcgi"));
        let params = &http.calls[0].1;
        assert!(params.contains(&("dbfrom".to_string(), "gene".to_string())));
        assert!(params.contains(&("db".to_string(), "protein".to_string())));
        assert!(params.contains(&("id".to_string(), "1,2".to_string())));
    }

    #[test]
    fn smart_gene_resolution_elinks_and_fetches() {
        let mut http = ScriptedHttp {
            responses: std::collections::VecDeque::from([
                Ok("{\"esearchresult\":{\"idlist\":[\"7157\"]}}".to_string()),
                Ok("{\"linksets\":[{\"linksetdbs\":[{\"links\":[\"111\",\"222\"]}]}]}".to_string()),
                Ok(">NP_000546.2 Cellular tumor antigen\nMEEPQSDPSV\n".to_string()),
            ]),
            calls: Vec::new(),
        };
        let mut client = NcbiClient::new("", "");
        let (info, text) = smart_fetch_one(
            &mut client,
            &mut http,
            "GeneID:7157",
            "protein",
            "fasta",
            10,
        )
        .unwrap();
        assert_eq!(info.status, "OK");
        assert_eq!(info.detected, "gene");
        assert_eq!(info.source_db, "gene");
        assert_eq!(info.target_db, "protein");
        assert_eq!(info.target_uids, vec!["111", "222"]);
        assert_eq!(info.fetched_ids, vec!["NP_000546.2"]);
        assert!(text.starts_with(">NP_000546.2"));
        assert!(
            http.calls[0]
                .1
                .contains(&("term".to_string(), "7157[UID]".to_string()))
        );
        assert!(http.calls[1].0.ends_with("elink.fcgi"));
        assert!(
            http.calls[2]
                .1
                .contains(&("rettype".to_string(), "fasta".to_string()))
        );
    }

    #[test]
    fn smart_cross_database_accession_uses_elink() {
        let mut http = ScriptedHttp {
            responses: std::collections::VecDeque::from([
                Ok("{\"esearchresult\":{\"idlist\":[\"111\"]}}".to_string()),
                Ok("{\"linksets\":[{\"linksetdbs\":[{\"links\":[\"222\"]}]}]}".to_string()),
                Ok(">NP_000240.1 Amine oxidase\nMAGA\n".to_string()),
            ]),
            calls: Vec::new(),
        };
        let mut client = NcbiClient::new("", "");
        let (info, _text) =
            smart_fetch_one(&mut client, &mut http, "NM_000240", "protein", "fasta", 10).unwrap();
        assert_eq!(info.status, "OK");
        assert_eq!(info.detected, "nucleotide");
        assert_eq!(info.source_db, "nuccore");
        assert_eq!(info.target_uids, vec!["222"]);
        assert_eq!(info.fetched_ids, vec!["NP_000240.1"]);
        assert!(
            http.calls[0]
                .1
                .contains(&("term".to_string(), "NM_000240[ACCN]".to_string()))
        );
        assert!(
            http.calls[1]
                .1
                .contains(&("dbfrom".to_string(), "nuccore".to_string()))
        );
        assert!(
            http.calls[1]
                .1
                .contains(&("db".to_string(), "protein".to_string()))
        );
    }

    #[test]
    fn saves_smart_config_preserving_other_keys() {
        let unique = format!(
            "gntools-rs-ncbi-config-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        );
        let directory = std::env::temp_dir().join(unique);
        std::fs::create_dir_all(&directory).unwrap();
        let path = directory.join("config.json");
        std::fs::write(
            &path,
            "{\"custom\": \"keep\", \"ncbi_email\": \"old@example.org\"}",
        )
        .unwrap();
        save_config_at(&path, "new@example.org", "key123", 7).unwrap();
        let parsed = json::parse(&std::fs::read_to_string(&path).unwrap()).unwrap();
        assert_eq!(parsed.get("custom").and_then(Json::as_str), Some("keep"));
        assert_eq!(
            parsed.get("ncbi_email").and_then(Json::as_str),
            Some("new@example.org")
        );
        assert_eq!(
            parsed.get("ncbi_api_key").and_then(Json::as_str),
            Some("key123")
        );
        assert_eq!(
            parsed
                .get("smart_max_records")
                .and_then(Json::scalar_string)
                .as_deref(),
            Some("7")
        );
        assert!(parsed.get("blast_db_dir").is_some());
        let _ = std::fs::remove_dir_all(directory);
    }

    #[test]
    fn last_directory_config_round_trips_and_preserves_other_keys() {
        let unique = format!(
            "gntools-rs-last-dir-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        );
        let directory = std::env::temp_dir().join(unique);
        std::fs::create_dir_all(&directory).unwrap();
        let path = directory.join("config.json");
        std::fs::write(&path, "{\"custom\": \"keep\", \"last_dir\": \"/old/path\"}").unwrap();
        update_config_at(&path, "last_dir", Json::String("/new/folder".to_string())).unwrap();
        let parsed = json::parse(&std::fs::read_to_string(&path).unwrap()).unwrap();
        assert_eq!(parsed.get("custom").and_then(Json::as_str), Some("keep"));
        assert_eq!(
            parsed.get("last_dir").and_then(Json::as_str),
            Some("/new/folder")
        );
        assert_eq!(
            last_directory_from(&path),
            Some(std::path::PathBuf::from("/new/folder"))
        );
        let _ = std::fs::remove_dir_all(directory);
    }
}
