use std::collections::HashSet;
use std::ffi::OsString;
use std::fs;
use std::path::PathBuf;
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

pub(crate) trait NcbiHttp {
    fn post(&mut self, url: &str, params: &[(String, String)]) -> Result<String, String>;
    fn sleep(&mut self, seconds: f64);
}

pub(crate) struct CurlNcbiHttp;

impl NcbiHttp for CurlNcbiHttp {
    fn post(&mut self, url: &str, params: &[(String, String)]) -> Result<String, String> {
        let executable =
            std::env::var_os("GNTOOLS_NCBI_CURL").unwrap_or_else(|| OsString::from("curl"));
        let mut command = Command::new(executable);
        command
            .arg("--silent")
            .arg("--show-error")
            .arg("--location")
            .arg("--fail")
            .arg("--max-time")
            .arg("40")
            .arg("--user-agent")
            .arg(USER_AGENT)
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
            .map_err(|error| format!("could not run curl: {error}"))?;
        if !output.status.success() {
            let stderr = String::from_utf8_lossy(&output.stderr);
            let message = stderr.trim();
            if message.is_empty() {
                return Err(format!("curl exited with status {}", output.status));
            }
            return Err(message.to_string());
        }
        Ok(String::from_utf8_lossy(&output.stdout).into_owned())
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
        let mut last_code = None;
        for attempt in 0..=2 {
            self.throttle(http);
            match http.post(&url, &params) {
                Ok(text) => {
                    if retmode == "json" {
                        if let Err(error) = json::parse(&text) {
                            last_error = format!("invalid NCBI JSON: {error}");
                            last_code = None;
                            if attempt < 2 {
                                http.sleep(1.0 * (attempt + 1) as f64);
                            }
                            continue;
                        }
                    }
                    return Ok(text);
                }
                Err(error) => {
                    last_code = http_status(&error);
                    last_error = error;
                    if let Some(code) = last_code {
                        if !matches!(code, 429 | 500 | 502 | 503 | 504) {
                            return Err(format!("NCBI HTTP {code}: {last_error}"));
                        }
                    }
                    if attempt < 2 {
                        let wait = if matches!(last_code, Some(429 | 500 | 502 | 503 | 504)) {
                            1.5 * (attempt + 1) as f64
                        } else {
                            1.0 * (attempt + 1) as f64
                        };
                        http.sleep(wait);
                    }
                }
            }
        }
        match last_code {
            Some(code) => Err(format!("NCBI HTTP {code}: {last_error}")),
            None => Err(last_error),
        }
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
        let parsed = json::parse(&text).map_err(|error| format!("invalid NCBI JSON: {error}"))?;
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

fn http_status(error: &str) -> Option<u16> {
    for token in error.split(|character: char| !character.is_ascii_digit()) {
        if token.len() == 3 {
            if let Ok(code) = token.parse::<u16>() {
                if (400..600).contains(&code) {
                    return Some(code);
                }
            }
        }
    }
    None
}

pub(crate) fn config_value(key: &str, env_name: &str) -> String {
    if let Some(value) = std::env::var_os(env_name) {
        return value.to_string_lossy().into_owned();
    }
    let home = std::env::var_os("HOME")
        .map(PathBuf::from)
        .or_else(|| std::env::current_dir().ok())
        .unwrap_or_else(|| PathBuf::from("."));
    let path = home.join(".config").join("tbtools").join("config.json");
    let Ok(text) = fs::read_to_string(path) else {
        return String::new();
    };
    let Ok(parsed) = json::parse(&text) else {
        return String::new();
    };
    parsed
        .get(key)
        .and_then(Json::as_str)
        .unwrap_or("")
        .to_string()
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
        for line in text.lines() {
            if let Some(rest) = line.strip_prefix("LOCUS") {
                if rest.chars().next().is_some_and(char::is_whitespace) {
                    if let Some(id) = rest.split_whitespace().next() {
                        ids.push(id.to_string());
                    }
                }
            }
        }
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

#[cfg(test)]
mod tests {
    use super::*;

    struct ScriptedHttp {
        responses: std::collections::VecDeque<Result<String, String>>,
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

    #[test]
    fn parses_python_style_id_lists() {
        let (ids, duplicates) =
            parse_id_list("# comment\nAB123, CD456;AB123  # inline\n\n  EF789  \n# tail\n");
        assert_eq!(ids, vec!["AB123", "CD456", "EF789"]);
        assert_eq!(duplicates, 1);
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
}
