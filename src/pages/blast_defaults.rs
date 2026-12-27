use std::cell::Cell;
use std::collections::HashSet;
use std::fs;
use std::path::Path;
use std::rc::Rc;
use std::sync::Mutex;

use gtk::prelude::*;
use regex::Regex;
use std::sync::OnceLock;

use super::fasta_stats::detect_seq_type;

pub const DEFAULT_EVALUE: &str = "1e-5";
pub const DEFAULT_MAX_TARGET_SEQS: &str = "500";
pub const DEFAULT_MAX_ALIGNMENTS: &str = "250";
pub const RESULT_PREVIEW_LINES: usize = 500;

const SAMPLE_LIMIT: usize = 200_000;

pub(crate) static BLASTDB_LOCK: Mutex<()> = Mutex::new(());

pub fn max_threads() -> usize {
    std::thread::available_parallelism()
        .map(|value| value.get())
        .unwrap_or(1)
        .clamp(1, 16)
}

fn pretty_evalue_pattern() -> &'static Regex {
    static PATTERN: OnceLock<Regex> = OnceLock::new();
    PATTERN.get_or_init(|| {
        Regex::new(r"(?i)^([+-]?\d+(?:\.\d+)?)\s*[x×]\s*10\s*([⁺⁻]?[⁰¹²³⁴⁵⁶⁷⁸⁹]+)$").unwrap()
    })
}

fn superscript_number(text: &str) -> Option<i32> {
    let mut digits = String::new();
    for character in text.chars() {
        match character {
            '⁰' => digits.push('0'),
            '¹' => digits.push('1'),
            '²' => digits.push('2'),
            '³' => digits.push('3'),
            '⁴' => digits.push('4'),
            '⁵' => digits.push('5'),
            '⁶' => digits.push('6'),
            '⁷' => digits.push('7'),
            '⁸' => digits.push('8'),
            '⁹' => digits.push('9'),
            '⁻' => digits.push('-'),
            '⁺' => digits.push('+'),
            _ => return None,
        }
    }
    digits.parse::<i32>().ok()
}

fn superscript_int(value: i32) -> String {
    value
        .to_string()
        .chars()
        .map(|character| match character {
            '0' => '⁰',
            '1' => '¹',
            '2' => '²',
            '3' => '³',
            '4' => '⁴',
            '5' => '⁵',
            '6' => '⁶',
            '7' => '⁷',
            '8' => '⁸',
            '9' => '⁹',
            '-' => '⁻',
            '+' => '⁺',
            other => other,
        })
        .collect()
}

pub fn parse_evalue(text: &str) -> Result<f64, String> {
    let raw = text.trim();
    if raw.is_empty() {
        return Err("empty e-value".to_string());
    }
    let value = if let Some(captures) = pretty_evalue_pattern().captures(raw) {
        let mantissa = captures[1]
            .parse::<f64>()
            .map_err(|_| format!("invalid e-value: {raw:?}"))?;
        let exponent =
            superscript_number(&captures[2]).ok_or_else(|| format!("invalid e-value: {raw:?}"))?;
        mantissa * 10f64.powi(exponent)
    } else {
        raw.parse::<f64>()
            .map_err(|_| format!("invalid e-value: {raw:?}"))?
    };
    if !value.is_finite() || value <= 0.0 {
        return Err(format!("invalid e-value: {raw:?}"));
    }
    Ok(value)
}

pub fn format_plain_evalue(value: f64) -> String {
    if value == 0.0 {
        return if value.is_sign_negative() {
            "-0".to_string()
        } else {
            "0".to_string()
        };
    }
    format!("{value}")
}

pub fn format_evalue(value: f64) -> String {
    if !value.is_finite() || value <= 0.0 {
        return "0".to_string();
    }
    let mut exponent = value.log10().floor() as i32;
    let mut mantissa = value / 10f64.powi(exponent);
    if mantissa.abs() >= 10.0 {
        mantissa /= 10.0;
        exponent += 1;
    }
    let mut mantissa_text = format!("{mantissa:.5}");
    if mantissa_text.contains('.') {
        mantissa_text = mantissa_text
            .trim_end_matches('0')
            .trim_end_matches('.')
            .to_string();
    }
    if mantissa_text.starts_with("10") {
        exponent += 1;
        mantissa_text = "1".to_string();
    }
    if exponent == 0 {
        mantissa_text
    } else {
        format!("{mantissa_text} × 10{}", superscript_int(exponent))
    }
}

pub fn evalue_text(entry: &gtk::Entry) -> String {
    let text = entry.text().trim().to_string();
    match parse_evalue(&text) {
        Ok(value) => format_plain_evalue(value),
        Err(_) => text,
    }
}

pub fn attach_evalue_entry(entry: &gtk::Entry, default: &str) {
    let initial = parse_evalue(&entry.text().to_string())
        .or_else(|_| parse_evalue(default))
        .unwrap_or(1e-5);
    let value = Rc::new(Cell::new(initial));
    entry.set_text(&format_evalue(initial));

    let focus = gtk::EventControllerFocus::new();
    let entry_enter = entry.clone();
    let value_enter = value.clone();
    focus.connect_enter(move |_| {
        let text = entry_enter.text().to_string();
        let parsed = parse_evalue(&text).unwrap_or_else(|_| value_enter.get());
        value_enter.set(parsed);
        entry_enter.set_text(&format_plain_evalue(parsed));
        entry_enter.select_region(0, -1);
        entry_enter.remove_css_class("error");
    });
    let entry_leave = entry.clone();
    let value_leave = value;
    focus.connect_leave(move |_| {
        let text = entry_leave.text().to_string();
        match parse_evalue(&text) {
            Ok(parsed) => {
                value_leave.set(parsed);
                entry_leave.remove_css_class("error");
                entry_leave.set_text(&format_evalue(parsed));
            }
            Err(_) => {
                entry_leave.add_css_class("error");
                entry_leave.set_text(&format_evalue(value_leave.get()));
            }
        }
    });
    entry.add_controller(focus);
}

pub fn apply_blast_defaults(
    evalue_entry: Option<&gtk::Entry>,
    hits_entry: Option<&gtk::Entry>,
    alignments_entry: Option<&gtk::Entry>,
) {
    if let Some(entry) = evalue_entry {
        attach_evalue_entry(entry, DEFAULT_EVALUE);
    }
    if let Some(entry) = hits_entry {
        entry.set_text(DEFAULT_MAX_TARGET_SEQS);
    }
    if let Some(entry) = alignments_entry {
        entry.set_text(DEFAULT_MAX_ALIGNMENTS);
    }
}

fn combine_types(types: HashSet<String>) -> String {
    let types: HashSet<&str> = types
        .iter()
        .map(String::as_str)
        .filter(|value| *value != "Unknown")
        .collect();
    if types.is_empty() {
        return "Unknown".to_string();
    }
    if types.iter().all(|value| matches!(*value, "DNA" | "RNA")) {
        if types.len() == 1 {
            return types.into_iter().next().unwrap().to_string();
        }
        return "Nucleic".to_string();
    }
    if types.len() == 1 {
        return types.into_iter().next().unwrap().to_string();
    }
    "Mixed".to_string()
}

fn classify_sequence(sequence: &str, types: &mut HashSet<String>, seen: &mut usize) {
    let found = detect_seq_type(sequence);
    if found != "Unknown" {
        types.insert(found);
    }
    *seen += sequence.len();
}

pub fn detect_fasta_type(path: &Path, sample_limit: usize) -> String {
    if !path.is_file() {
        return "Unknown".to_string();
    }
    let Ok(bytes) = fs::read(path) else {
        return "Unknown".to_string();
    };
    let text = String::from_utf8_lossy(&bytes);
    let mut types = HashSet::new();
    let mut seen = 0usize;
    let mut chunks = String::new();
    for line in text.lines() {
        if line.starts_with('>') {
            if !chunks.is_empty() {
                classify_sequence(&chunks, &mut types, &mut seen);
                chunks.clear();
            }
            if seen >= sample_limit {
                break;
            }
            continue;
        }
        let sequence = line.trim();
        if !sequence.is_empty() {
            chunks.push_str(sequence);
        }
    }
    if seen < sample_limit && !chunks.is_empty() {
        classify_sequence(&chunks, &mut types, &mut seen);
    }
    combine_types(types)
}

pub fn detect_fasta_type_default(path: &Path) -> String {
    detect_fasta_type(path, SAMPLE_LIMIT)
}

pub fn detect_sequence_text_type(text: &str, sample_limit: usize) -> String {
    let stripped = text.trim_start();
    if stripped.is_empty() {
        return "Unknown".to_string();
    }
    let lines: Vec<&str> = stripped.lines().collect();
    let first = lines.first().copied().unwrap_or("").trim();
    let mut types = HashSet::new();
    let mut seen = 0usize;
    if first.starts_with('@') {
        let mut index = 0usize;
        while index + 1 < lines.len() {
            let header = lines[index].trim();
            if !header.starts_with('@') {
                break;
            }
            let sequence = lines[index + 1].trim();
            if !sequence.is_empty() {
                classify_sequence(sequence, &mut types, &mut seen);
            }
            index += 4;
            if seen >= sample_limit {
                break;
            }
        }
        return combine_types(types);
    }
    let mut chunks = String::new();
    for line in lines {
        if line.starts_with('>') {
            if !chunks.is_empty() {
                classify_sequence(&chunks, &mut types, &mut seen);
                chunks.clear();
            }
            if seen >= sample_limit {
                break;
            }
            continue;
        }
        let sequence = line.trim();
        if !sequence.is_empty() {
            chunks.push_str(sequence);
        }
    }
    if seen < sample_limit && !chunks.is_empty() {
        classify_sequence(&chunks, &mut types, &mut seen);
    }
    combine_types(types)
}

pub fn detect_sequence_text_type_default(text: &str) -> String {
    detect_sequence_text_type(text, SAMPLE_LIMIT)
}

pub fn sequence_file_format(path: &Path) -> String {
    if !path.is_file() {
        return "Unknown".to_string();
    }
    let Ok(bytes) = fs::read(path) else {
        return "Unknown".to_string();
    };
    let text = String::from_utf8_lossy(&bytes);
    for line in text.lines() {
        let stripped = line.trim();
        if stripped.is_empty() {
            continue;
        }
        if stripped.starts_with('@') {
            return "FastQ".to_string();
        }
        if stripped.starts_with('>') {
            return "FASTA".to_string();
        }
        return "FASTA".to_string();
    }
    "Unknown".to_string()
}

pub fn detect_sequence_file_type(path: &Path, sample_limit: usize) -> String {
    if !path.is_file() {
        return "Unknown".to_string();
    }
    let Ok(bytes) = fs::read(path) else {
        return "Unknown".to_string();
    };
    let text = String::from_utf8_lossy(&bytes);
    let first = text
        .lines()
        .map(str::trim)
        .find(|line| !line.is_empty())
        .unwrap_or("");
    if !first.starts_with('@') {
        return detect_fasta_type(path, sample_limit);
    }
    let lines: Vec<&str> = text
        .split('\n')
        .map(|line| line.strip_suffix('\r').unwrap_or(line))
        .collect();
    let mut types = HashSet::new();
    let mut seen = 0usize;
    let mut index = 0usize;
    while index < lines.len() {
        let header = lines[index];
        if header.is_empty() {
            break;
        }
        if !header.starts_with('@') {
            let remainder = lines[index..].join("\n");
            return detect_sequence_text_type(&remainder, sample_limit);
        }
        let sequence = lines.get(index + 1).copied().unwrap_or("").trim();
        if !sequence.is_empty() {
            classify_sequence(sequence, &mut types, &mut seen);
        }
        index += 4;
        if seen >= sample_limit {
            break;
        }
    }
    combine_types(types)
}

pub fn detect_sequence_file_type_default(path: &Path) -> String {
    detect_sequence_file_type(path, SAMPLE_LIMIT)
}

pub fn fastq_to_fasta(fastq_path: &Path, fasta_path: &Path) -> Result<(), String> {
    let bytes = fs::read(fastq_path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let lines: Vec<&str> = text
        .split('\n')
        .map(|line| line.strip_suffix('\r').unwrap_or(line))
        .collect();
    let mut output = String::new();
    let mut index = 0usize;
    while index < lines.len() {
        let header = lines[index];
        if header.is_empty() {
            break;
        }
        let sequence = lines.get(index + 1).copied().unwrap_or("");
        if let Some(rest) = header.strip_prefix('@') {
            output.push('>');
            output.push_str(rest);
        } else if header.starts_with('>') {
            output.push_str(header);
        } else {
            output.push('>');
            output.push_str(header);
        }
        output.push('\n');
        output.push_str(sequence);
        output.push('\n');
        index += 4;
    }
    fs::write(fasta_path, output).map_err(|error| error.to_string())
}

pub fn fasta_from_text(text: &str, default_id: &str) -> String {
    let stripped = text.trim();
    if stripped.is_empty() {
        return String::new();
    }
    if stripped.lines().any(|line| line.starts_with('>')) {
        return format!("{stripped}\n");
    }
    format!(">{default_id}\n{stripped}\n")
}

pub fn blast_program_for_types(query_type: &str, subject_type: &str) -> Option<&'static str> {
    let nucleic = |value: &str| matches!(value, "DNA" | "RNA" | "Nucleic");
    if query_type == "Protein" && subject_type == "Protein" {
        return Some("blastp");
    }
    if nucleic(query_type) && nucleic(subject_type) {
        return Some("blastn");
    }
    if query_type == "Protein" && nucleic(subject_type) {
        return Some("tblastn");
    }
    if nucleic(query_type) && subject_type == "Protein" {
        return Some("blastx");
    }
    None
}

pub fn head_lines(path: &Path, limit: usize) -> String {
    let bytes = match fs::read(path) {
        Ok(bytes) => bytes,
        Err(error) => return format!("(could not read result file: {error})"),
    };
    let text = String::from_utf8_lossy(&bytes);
    let mut shown = Vec::new();
    let mut truncated = false;
    for (index, line) in text.lines().enumerate() {
        if index >= limit {
            truncated = true;
            break;
        }
        shown.push(line.to_string());
    }
    if shown.is_empty() {
        return "(output file is empty)".to_string();
    }
    let mut result = shown.join("\n");
    if truncated {
        result.push_str(&format!(
            "\n… (first {limit} lines shown; open {} for the full result)",
            path.display()
        ));
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn evalue_parsing_and_formatting_matches_python_helpers() {
        assert_eq!(parse_evalue("1e-5").unwrap(), 1e-5);
        assert_eq!(parse_evalue("0.00001").unwrap(), 1e-5);
        assert_eq!(parse_evalue("1 × 10⁻⁵").unwrap(), 1e-5);
        assert_eq!(parse_evalue("2.5 x 10⁺³").unwrap(), 2500.0);
        assert!(parse_evalue("").is_err());
        assert!(parse_evalue("abc").is_err());
        assert!(parse_evalue("0").is_err());
        assert!(parse_evalue("-1").is_err());
        assert_eq!(format_evalue(1e-5), "1 × 10⁻⁵");
        assert_eq!(format_evalue(100.0), "1 × 10²");
        assert_eq!(format_evalue(1.0), "1");
        assert_eq!(format_evalue(0.0), "0");
        assert_eq!(format_plain_evalue(1e-5), "0.00001");
        assert_eq!(format_plain_evalue(1.0), "1");
        assert_eq!(format_plain_evalue(-0.0), "-0");
    }

    #[test]
    fn sequence_type_detection_matches_python_rules() {
        assert_eq!(detect_sequence_text_type_default(">q\nACGTACGT\n"), "DNA");
        assert_eq!(detect_sequence_text_type_default(">q\nACGUACGU\n"), "RNA");
        assert_eq!(
            detect_sequence_text_type_default(">q\nEFILPQZX\n"),
            "Protein"
        );
        assert_eq!(
            detect_sequence_text_type_default(">q\nACGT\n>p\nEFIL\n"),
            "Mixed"
        );
        assert_eq!(
            detect_sequence_text_type_default("@q\nACGT\n+\nIIII\n"),
            "DNA"
        );
        assert_eq!(detect_sequence_text_type_default(""), "Unknown");
        assert_eq!(blast_program_for_types("DNA", "DNA"), Some("blastn"));
        assert_eq!(
            blast_program_for_types("Protein", "Protein"),
            Some("blastp")
        );
        assert_eq!(blast_program_for_types("Protein", "DNA"), Some("tblastn"));
        assert_eq!(blast_program_for_types("DNA", "Protein"), Some("blastx"));
        assert_eq!(blast_program_for_types("Mixed", "DNA"), None);
        assert!(max_threads() >= 1 && max_threads() <= 16);
    }
}
