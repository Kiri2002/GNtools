use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};

use losat::api::run_makeblastdb;
use regex::Regex;

use super::blast_defaults::{
    detect_sequence_file_type_default, fastq_to_fasta, sequence_file_format,
};
use super::blast_xml;
use super::python_unicode::is_alpha;

pub(crate) type DbGroups = Vec<(String, String)>;

pub(crate) fn blast_db_dir() -> PathBuf {
    if let Some(value) = std::env::var_os("GNTOOLS_BLAST_DB_DIR") {
        return PathBuf::from(value);
    }
    let home = std::env::var_os("HOME")
        .map(PathBuf::from)
        .or_else(|| std::env::current_dir().ok())
        .unwrap_or_else(|| PathBuf::from("."));
    let config_dir = home.join(".config").join("tbtools");
    let config_file = config_dir.join("config.json");
    if let Ok(text) = fs::read_to_string(&config_file) {
        if let Some(pairs) = parse_flat_json_strings(&text) {
            if let Some((_key, value)) = pairs
                .into_iter()
                .find(|(key, _value)| key == "blast_db_dir")
            {
                return PathBuf::from(value);
            }
        }
    }
    config_dir.join("blast_dbs")
}

fn skip_json_ws(bytes: &[u8], index: &mut usize) {
    while *index < bytes.len() && matches!(bytes[*index], b' ' | b'\t' | b'\r' | b'\n') {
        *index += 1;
    }
}

fn parse_json_string(bytes: &[u8], index: &mut usize) -> Option<String> {
    skip_json_ws(bytes, index);
    if bytes.get(*index) != Some(&b'"') {
        return None;
    }
    *index += 1;
    let mut output: Vec<u8> = Vec::new();
    while *index < bytes.len() {
        let byte = bytes[*index];
        *index += 1;
        match byte {
            b'"' => return String::from_utf8(output).ok(),
            b'\\' => {
                if *index >= bytes.len() {
                    return None;
                }
                let escaped = bytes[*index];
                *index += 1;
                match escaped {
                    b'"' => output.push(b'"'),
                    b'\\' => output.push(b'\\'),
                    b'/' => output.push(b'/'),
                    b'b' => output.push(8),
                    b'f' => output.push(12),
                    b'n' => output.push(b'\n'),
                    b'r' => output.push(b'\r'),
                    b't' => output.push(b'\t'),
                    b'u' => {
                        if *index + 4 > bytes.len() {
                            return None;
                        }
                        let hex = std::str::from_utf8(&bytes[*index..*index + 4]).ok()?;
                        let code = u32::from_str_radix(hex, 16).ok()?;
                        *index += 4;
                        let character = char::from_u32(code).unwrap_or('\u{FFFD}');
                        let mut buffer = [0u8; 4];
                        output.extend_from_slice(character.encode_utf8(&mut buffer).as_bytes());
                    }
                    _ => return None,
                }
            }
            value => output.push(value),
        }
    }
    None
}

fn skip_json_value(bytes: &[u8], index: &mut usize) {
    skip_json_ws(bytes, index);
    let Some(byte) = bytes.get(*index).copied() else {
        return;
    };
    if byte == b'"' {
        let _ = parse_json_string(bytes, index);
        return;
    }
    if byte == b'{' || byte == b'[' {
        let mut depth = 0usize;
        let mut in_string = false;
        let mut escaped = false;
        while *index < bytes.len() {
            let current = bytes[*index];
            *index += 1;
            if in_string {
                if escaped {
                    escaped = false;
                } else if current == b'\\' {
                    escaped = true;
                } else if current == b'"' {
                    in_string = false;
                }
                continue;
            }
            if current == b'"' {
                in_string = true;
            } else if current == b'{' || current == b'[' {
                depth += 1;
            } else if current == b'}' || current == b']' {
                depth = depth.saturating_sub(1);
                if depth == 0 {
                    return;
                }
            }
        }
        return;
    }
    while *index < bytes.len() && !matches!(bytes[*index], b',' | b'}' | b']') {
        *index += 1;
    }
}

fn parse_flat_json_strings(text: &str) -> Option<DbGroups> {
    let bytes = text.as_bytes();
    let mut index = 0usize;
    skip_json_ws(bytes, &mut index);
    if bytes.get(index) != Some(&b'{') {
        return None;
    }
    index += 1;
    let mut pairs = Vec::new();
    loop {
        skip_json_ws(bytes, &mut index);
        match bytes.get(index) {
            Some(b'}') => return Some(pairs),
            Some(b',') => {
                index += 1;
            }
            Some(b'"') => {
                let key = parse_json_string(bytes, &mut index)?;
                skip_json_ws(bytes, &mut index);
                if bytes.get(index) != Some(&b':') {
                    return None;
                }
                index += 1;
                skip_json_ws(bytes, &mut index);
                if bytes.get(index) == Some(&b'"') {
                    let value = parse_json_string(bytes, &mut index)?;
                    pairs.push((key, value));
                } else {
                    skip_json_value(bytes, &mut index);
                }
            }
            _ => return None,
        }
    }
}

fn json_escape(text: &str) -> String {
    let mut output = String::new();
    for character in text.chars() {
        match character {
            '"' => output.push_str("\\\""),
            '\\' => output.push_str("\\\\"),
            '\n' => output.push_str("\\n"),
            '\r' => output.push_str("\\r"),
            '\t' => output.push_str("\\t"),
            value if (value as u32) < 0x20 => {
                output.push_str(&format!("\\u{:04x}", value as u32));
            }
            value => output.push(value),
        }
    }
    output
}

pub(crate) fn load_db_groups(db_dir: &Path) -> DbGroups {
    let path = db_dir.join("db_groups.json");
    let Ok(text) = fs::read_to_string(path) else {
        return Vec::new();
    };
    parse_flat_json_strings(&text).unwrap_or_default()
}

pub(crate) fn save_db_groups(db_dir: &Path, groups: &DbGroups) -> Result<(), String> {
    let path = db_dir.join("db_groups.json");
    let mut output = String::new();
    if groups.is_empty() {
        output.push_str("{}");
    } else {
        output.push_str("{\n");
        for (index, (key, value)) in groups.iter().enumerate() {
            output.push_str("    \"");
            output.push_str(&json_escape(key));
            output.push_str("\": \"");
            output.push_str(&json_escape(value));
            output.push('"');
            if index + 1 < groups.len() {
                output.push(',');
            }
            output.push('\n');
        }
        output.push('}');
    }
    fs::write(path, output).map_err(|error| error.to_string())
}

pub(crate) fn group_get<'a>(groups: &'a DbGroups, key: &str) -> Option<&'a str> {
    groups
        .iter()
        .find(|(name, _value)| name == key)
        .map(|(_name, value)| value.as_str())
}

pub(crate) fn group_set(groups: &mut DbGroups, key: &str, value: &str) {
    if let Some(entry) = groups.iter_mut().find(|(name, _value)| name == key) {
        entry.1 = value.to_string();
    } else {
        groups.push((key.to_string(), value.to_string()));
    }
}

pub(crate) fn group_remove(groups: &mut DbGroups, key: &str) -> Option<String> {
    let position = groups.iter().position(|(name, _value)| name == key)?;
    Some(groups.remove(position).1)
}

pub(crate) fn group_rename_database(groups: &mut DbGroups, old_name: &str, new_name: &str) {
    if let Some((_old, value)) = groups
        .iter()
        .find(|(name, _value)| name == old_name)
        .cloned()
    {
        groups.retain(|(name, _value)| name != old_name);
        groups.push((new_name.to_string(), value));
    }
}

pub(crate) fn group_rename_group(groups: &mut DbGroups, old_name: &str, new_name: &str) {
    for (_key, value) in groups.iter_mut() {
        if value == old_name {
            *value = new_name.to_string();
        }
    }
}

pub(crate) fn group_remove_group(groups: &mut DbGroups, name: &str) {
    groups.retain(|(_key, value)| value != name);
}

pub(crate) fn compact_tree_name(name: &str, limit: usize) -> String {
    let characters: Vec<char> = name.chars().collect();
    if characters.len() <= limit {
        return name.to_string();
    }
    let take = limit.saturating_sub(1).max(1);
    let mut output: String = characters.into_iter().take(take).collect();
    output.push('…');
    output
}

pub(crate) fn detect_sequence_type_file(path: &Path) -> String {
    if !path.is_file() {
        return "nucl".to_string();
    }
    let Ok(bytes) = fs::read(path) else {
        return "nucl".to_string();
    };
    let text = String::from_utf8_lossy(&bytes);
    let mut sequence_chars: HashSet<char> = HashSet::new();
    let mut chars_read = 0usize;
    for line in text.lines() {
        if line.starts_with('>') {
            continue;
        }
        for character in line.trim().to_uppercase().chars() {
            if is_alpha(character) || character == '*' {
                sequence_chars.insert(character);
                chars_read += 1;
            }
        }
        if chars_read > 1000 {
            break;
        }
    }
    if sequence_chars.is_empty() {
        return "nucl".to_string();
    }
    let nucleic = "ATCGUNRYKMSWBDHV";
    let protein = "EFILPQZXJO*";
    if sequence_chars
        .iter()
        .any(|character| protein.contains(*character))
    {
        return "prot".to_string();
    }
    if sequence_chars
        .iter()
        .all(|character| nucleic.contains(*character))
    {
        return "nucl".to_string();
    }
    "prot".to_string()
}

pub(crate) fn sequence_kind(sequence: &str) -> String {
    let characters: HashSet<char> = sequence
        .to_uppercase()
        .chars()
        .filter(|character| !matches!(character, '-' | '.' | ' '))
        .collect();
    if characters.is_empty() {
        return "Protein".to_string();
    }
    if characters.contains(&'*')
        || characters
            .iter()
            .any(|character| "EFILPQZXJO*".contains(*character))
    {
        return "Protein".to_string();
    }
    if characters
        .iter()
        .all(|character| "ATCGUNRYKMSWBDHV".contains(*character))
    {
        return "DNA".to_string();
    }
    "Protein".to_string()
}

fn normalize_sequence(sequence: &str) -> String {
    sequence.to_uppercase().replace('U', "T")
}

fn complement_character(character: char) -> char {
    match character {
        'A' => 'T',
        'C' => 'G',
        'G' => 'C',
        'T' => 'A',
        'R' => 'Y',
        'Y' => 'R',
        'S' => 'S',
        'W' => 'W',
        'K' => 'M',
        'M' => 'K',
        'B' => 'V',
        'D' => 'H',
        'H' => 'D',
        'V' => 'B',
        'N' => 'N',
        other => other,
    }
}

fn reverse_complement(sequence: &str) -> String {
    sequence.chars().rev().map(complement_character).collect()
}

fn translate_codon(codon: &str) -> char {
    match codon {
        "TTT" | "TTC" => 'F',
        "TTA" | "TTG" | "CTT" | "CTC" | "CTA" | "CTG" => 'L',
        "ATT" | "ATC" | "ATA" => 'I',
        "ATG" => 'M',
        "GTT" | "GTC" | "GTA" | "GTG" => 'V',
        "TCT" | "TCC" | "TCA" | "TCG" | "AGT" | "AGC" => 'S',
        "CCT" | "CCC" | "CCA" | "CCG" => 'P',
        "ACT" | "ACC" | "ACA" | "ACG" => 'T',
        "GCT" | "GCC" | "GCA" | "GCG" => 'A',
        "TAT" | "TAC" => 'Y',
        "TAA" | "TAG" | "TGA" => '*',
        "CAT" | "CAC" => 'H',
        "CAA" | "CAG" => 'Q',
        "AAT" | "AAC" => 'N',
        "AAA" | "AAG" => 'K',
        "GAT" | "GAC" => 'D',
        "GAA" | "GAG" => 'E',
        "TGT" | "TGC" => 'C',
        "TGG" => 'W',
        "CGT" | "CGC" | "CGA" | "CGG" | "AGA" | "AGG" => 'R',
        "GGT" | "GGC" | "GGA" | "GGG" => 'G',
        _ => 'X',
    }
}

fn translate_frame(sequence: &str, offset: usize) -> String {
    let characters: Vec<char> = sequence.chars().collect();
    let mut protein = String::new();
    let mut index = offset;
    while index + 2 < characters.len() {
        let codon: String = characters[index..index + 3].iter().collect();
        protein.push(translate_codon(&codon));
        index += 3;
    }
    protein
}

pub(crate) fn longest_orf_peptide(sequence: &str) -> String {
    let normalized = normalize_sequence(sequence);
    let reverse = reverse_complement(&normalized);
    let mut best = String::new();
    for oriented in [&normalized, &reverse] {
        for offset in 0..3 {
            let protein = translate_frame(oriented, offset);
            for segment in protein.split('*') {
                if segment.chars().count() > best.chars().count() {
                    best = segment.to_string();
                }
            }
        }
    }
    best
}

pub(crate) fn write_unique_reference_fasta(
    fasta_paths: &[PathBuf],
    out_path: &Path,
    type_by_path: &HashMap<String, String>,
) -> Result<(usize, usize, HashMap<String, String>), String> {
    let mut seen: HashSet<String> = HashSet::new();
    let mut id_types: HashMap<String, String> = HashMap::new();
    let mut written = 0usize;
    let mut skipped = 0usize;
    let mut output = String::new();
    for path in fasta_paths {
        let source_type = type_by_path
            .get(&path.to_string_lossy().to_string())
            .cloned()
            .unwrap_or_default();
        let bytes = fs::read(path).map_err(|error| error.to_string())?;
        let text = String::from_utf8_lossy(&bytes);
        let mut record_id: Option<String> = None;
        let mut buffer: Vec<String> = Vec::new();
        let flush = |record_id: &str,
                     buffer: &mut Vec<String>,
                     seen: &mut HashSet<String>,
                     id_types: &mut HashMap<String, String>,
                     output: &mut String,
                     written: &mut usize,
                     skipped: &mut usize| {
            if seen.contains(record_id) {
                *skipped += 1;
            } else {
                seen.insert(record_id.to_string());
                id_types.insert(record_id.to_string(), source_type.clone());
                for line in buffer.iter() {
                    output.push_str(line);
                    output.push('\n');
                }
                *written += 1;
            }
            buffer.clear();
        };
        for line in text.lines() {
            if line.starts_with('>') {
                if let Some(previous) = record_id.take() {
                    flush(
                        &previous,
                        &mut buffer,
                        &mut seen,
                        &mut id_types,
                        &mut output,
                        &mut written,
                        &mut skipped,
                    );
                }
                let header = line[1..].trim();
                let name = header.split_whitespace().next().unwrap_or(">").to_string();
                record_id = Some(name);
                buffer.push(line.to_string());
            } else if record_id.is_some() {
                buffer.push(line.to_string());
            }
        }
        if let Some(previous) = record_id.take() {
            flush(
                &previous,
                &mut buffer,
                &mut seen,
                &mut id_types,
                &mut output,
                &mut written,
                &mut skipped,
            );
        }
    }
    fs::write(out_path, output).map_err(|error| error.to_string())?;
    Ok((written, skipped, id_types))
}

pub(crate) fn translate_fasta_to_protein(
    fasta_path: &Path,
    out_path: &Path,
    id_types: &HashMap<String, String>,
) -> Result<(usize, usize, usize), String> {
    let bytes = fs::read(fasta_path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let mut output = String::new();
    let mut translated = 0usize;
    let mut unchanged = 0usize;
    let mut skipped = 0usize;
    let mut emit = |header: &str, sequence: &str| {
        let record_id = if header.is_empty() {
            String::new()
        } else {
            header[1..]
                .trim()
                .split_whitespace()
                .next()
                .unwrap_or("")
                .to_string()
        };
        let mut sequence = sequence.trim().to_string();
        let kind = id_types
            .get(&record_id)
            .filter(|value| !value.is_empty())
            .cloned()
            .unwrap_or_else(|| sequence_kind(&sequence));
        if kind == "DNA" {
            let peptide = longest_orf_peptide(&sequence);
            if peptide.is_empty() {
                skipped += 1;
                return;
            }
            sequence = peptide;
            translated += 1;
        } else {
            unchanged += 1;
        }
        output.push_str(header);
        output.push('\n');
        let characters: Vec<char> = sequence.chars().collect();
        for chunk in characters.chunks(60) {
            output.extend(chunk);
            output.push('\n');
        }
    };
    let mut header: Option<String> = None;
    let mut parts: Vec<String> = Vec::new();
    for line in text.lines() {
        if line.starts_with('>') {
            if let Some(previous) = header.take() {
                emit(&previous, &parts.concat());
            }
            header = Some(line.to_string());
            parts.clear();
        } else if header.is_some() {
            parts.push(line.trim().to_string());
        }
    }
    if let Some(previous) = header.take() {
        emit(&previous, &parts.concat());
    }
    fs::write(out_path, output).map_err(|error| error.to_string())?;
    Ok((translated, unchanged, skipped))
}

pub(crate) fn fasta_record_count(path: &Path) -> usize {
    let Ok(bytes) = fs::read(path) else {
        return 0;
    };
    String::from_utf8_lossy(&bytes)
        .lines()
        .filter(|line| line.starts_with('>'))
        .count()
}

pub(crate) fn database_fasta_path(db_name: &str, db_dir: &Path) -> Option<PathBuf> {
    for suffix in [".fasta", ".fa"] {
        let candidate = db_dir.join(format!("{db_name}{suffix}"));
        if candidate.is_file() {
            return Some(candidate);
        }
    }
    None
}

pub(crate) fn build_blast_database(
    input_file: &Path,
    db_name: &str,
    db_dir: &Path,
    log: &mut dyn FnMut(&str),
) -> (bool, String) {
    let db_out_path = db_dir.join(db_name);
    let backup_fasta_path = db_dir.join(format!("{db_name}.fasta"));
    let prepare = if sequence_file_format(input_file) == "FastQ" {
        log(&format!(
            "[BLAST] FastQ input detected; converting to FASTA for {}",
            backup_fasta_path
                .file_name()
                .map(|name| name.to_string_lossy().into_owned())
                .unwrap_or_default()
        ));
        fastq_to_fasta(input_file, &backup_fasta_path).map_err(|error| error.to_string())
    } else {
        fs::copy(input_file, &backup_fasta_path)
            .map(|_copied| ())
            .map_err(|error| error.to_string())
    };
    if let Err(error) = prepare {
        return (false, format!("Failed to prepare FASTA backup: {error}"));
    }
    let sequence_type = detect_sequence_file_type_default(&backup_fasta_path);
    let db_type = if sequence_type == "Protein" {
        "prot"
    } else {
        "nucl"
    };
    let backup_text = backup_fasta_path.to_string_lossy().into_owned();
    let output_text = db_out_path.to_string_lossy().into_owned();
    let mut stdout = Vec::new();
    let mut stderr = Vec::new();
    match run_makeblastdb(
        &[
            "-blastdb_version",
            "4",
            "-in",
            backup_text.as_str(),
            "-input_type",
            "fasta",
            "-dbtype",
            db_type,
            "-out",
            output_text.as_str(),
        ],
        &mut std::io::empty(),
        &mut stdout,
        &mut stderr,
    ) {
        Ok(()) => (
            true,
            format!(
                "{}{}",
                String::from_utf8_lossy(&stdout),
                String::from_utf8_lossy(&stderr)
            ),
        ),
        Err(error) => {
            let stdout_text = String::from_utf8_lossy(&stdout);
            let stderr_text = String::from_utf8_lossy(&stderr);
            let diagnostics = format!("{stdout_text}{stderr_text}");
            if diagnostics.trim().is_empty() {
                (false, error.to_string())
            } else {
                (false, diagnostics)
            }
        }
    }
}

pub(crate) fn xml_hit_ids(xml_paths: &[PathBuf], limit: usize) -> Vec<String> {
    let mut ids: Vec<String> = Vec::new();
    let mut seen: HashSet<String> = HashSet::new();
    for path in xml_paths {
        let Ok(bytes) = fs::read(path) else {
            continue;
        };
        let Ok(xml) = blast_xml::parse(&bytes) else {
            continue;
        };
        for iteration in xml.plot_iterations() {
            for hit in iteration.hits {
                if ids.len() >= limit {
                    return ids;
                }
                let hit_id = hit.id.trim().to_string();
                let accession = hit.acc.trim().to_string();
                let definition = hit.def.trim().to_string();
                let def_first = definition
                    .split_whitespace()
                    .next()
                    .unwrap_or("")
                    .to_string();
                let mut candidates: Vec<String> = Vec::new();
                if !def_first.is_empty() && !def_first.starts_with("gnl|") {
                    candidates.push(def_first);
                }
                if !accession.is_empty() && accession != "0" {
                    candidates.push(accession);
                }
                if !hit_id.is_empty() && !hit_id.starts_with("gnl|BL_ORD_ID|") {
                    candidates.push(hit_id.clone());
                }
                if candidates.is_empty() && !hit_id.is_empty() {
                    candidates.push(hit_id);
                }
                let chosen = candidates.first().cloned().unwrap_or_default();
                if !chosen.is_empty() && seen.insert(chosen.clone()) {
                    ids.push(chosen);
                }
            }
        }
    }
    ids
}

pub(crate) fn merge_blast_xml(xml_paths: &[PathBuf], out_path: &Path) -> Result<(), String> {
    let first = xml_paths
        .first()
        .ok_or_else(|| "no BLAST XML files to merge".to_string())?;
    let mut base =
        String::from_utf8_lossy(&fs::read(first).map_err(|error| error.to_string())?).into_owned();
    let iteration_pattern = Regex::new(r"(?s)<Iteration(?:\s[^>]*)?>.*?</Iteration>")
        .map_err(|error| error.to_string())?;
    let mut blocks: Vec<String> = Vec::new();
    for path in xml_paths.iter().skip(1) {
        let bytes = fs::read(path).map_err(|error| error.to_string())?;
        let text = String::from_utf8_lossy(&bytes);
        for mat in iteration_pattern.find_iter(&text) {
            blocks.push(mat.as_str().to_string());
        }
    }
    if !blocks.is_empty() {
        let inserted = blocks.join("\n");
        if let Some(position) = base.rfind("</BlastOutput_iterations>") {
            base.insert_str(position, &format!("{inserted}\n"));
        } else if let Some(position) = base.find("<BlastOutput_iterations/>") {
            base.replace_range(
                position..position + "<BlastOutput_iterations/>".len(),
                &format!("<BlastOutput_iterations>\n{inserted}\n</BlastOutput_iterations>"),
            );
        } else if let Some(position) = base.rfind("</BlastOutput>") {
            base.insert_str(
                position,
                &format!("<BlastOutput_iterations>\n{inserted}\n</BlastOutput_iterations>\n"),
            );
        } else {
            return Err("could not find a place to merge BLAST iterations".to_string());
        }
    }
    fs::write(out_path, base).map_err(|error| error.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};
    use std::time::{SystemTime, UNIX_EPOCH};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn fixture_dir() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/blast_zone")
    }

    fn work_dir(name: &str) -> PathBuf {
        let id = NEXT_ID.fetch_add(1, Ordering::Relaxed);
        let timestamp = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map(|duration| duration.as_nanos())
            .unwrap_or(0);
        let path = std::env::temp_dir().join(format!(
            "gntools-rs-blast-zone-{}-{}-{}-{}",
            std::process::id(),
            name,
            id,
            timestamp
        ));
        let _ = fs::remove_dir_all(&path);
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn group_config_and_flat_json_round_trip() {
        let work = work_dir("groups");
        let groups = vec![
            ("__empty_group_Alpha".to_string(), "Alpha".to_string()),
            ("db1".to_string(), "Alpha".to_string()),
            ("db2".to_string(), "Beta".to_string()),
        ];
        save_db_groups(&work, &groups).unwrap();
        assert_eq!(load_db_groups(&work), groups);
        let text = fs::read_to_string(work.join("db_groups.json")).unwrap();
        assert!(text.starts_with("{\n    \"__empty_group_Alpha\": \"Alpha\""));
        let parsed = parse_flat_json_strings(
            r#"{"blast_db_dir": "/tmp/a \"b\"", "raxml_threads": 4, "flag": true}"#,
        )
        .unwrap();
        assert_eq!(
            parsed,
            vec![("blast_db_dir".to_string(), "/tmp/a \"b\"".to_string())]
        );
        let mut mutable = groups.clone();
        group_rename_group(&mut mutable, "Alpha", "Gamma");
        assert_eq!(group_get(&mutable, "db1"), Some("Gamma"));
        group_rename_database(&mut mutable, "db1", "db3");
        assert_eq!(group_get(&mutable, "db1"), None);
        assert_eq!(group_get(&mutable, "db3"), Some("Gamma"));
        group_remove_group(&mut mutable, "Beta");
        assert_eq!(group_get(&mut mutable, "db2"), None);
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn sequence_helpers_match_python_baseline() {
        let fixture = fixture_dir();
        assert_eq!(compact_tree_name("abcdefghij", 5), "abcd…");
        assert_eq!(detect_sequence_type_file(&fixture.join("query.fa")), "nucl");
        assert_eq!(
            detect_sequence_type_file(&fixture.join("protein.fasta")),
            "prot"
        );
        assert_eq!(sequence_kind("ACGTACGT"), "DNA");
        assert_eq!(sequence_kind("MKTAYIAK"), "Protein");
        assert_eq!(longest_orf_peptide("ATGAAATTTGGGCCCTAA"), "LGPKFH");
        assert_eq!(fasta_record_count(&fixture.join("db.fasta")), 3);
        assert_eq!(
            database_fasta_path("db", &fixture),
            Some(fixture.join("db.fasta"))
        );
    }

    #[test]
    fn reference_and_translation_helpers_match_python() {
        let fixture = fixture_dir();
        let work = work_dir("fasta");
        let unique_out = work.join("unique.fa");
        let mut type_by_path = HashMap::new();
        type_by_path.insert(
            fixture.join("refs_a.fa").to_string_lossy().to_string(),
            "DNA".to_string(),
        );
        type_by_path.insert(
            fixture.join("refs_b.fa").to_string_lossy().to_string(),
            "Protein".to_string(),
        );
        let (written, skipped, types) = write_unique_reference_fasta(
            &[fixture.join("refs_a.fa"), fixture.join("refs_b.fa")],
            &unique_out,
            &type_by_path,
        )
        .unwrap();
        assert_eq!((written, skipped), (3, 1));
        assert_eq!(types.get("r1").map(String::as_str), Some("DNA"));
        assert_eq!(types.get("r3").map(String::as_str), Some("Protein"));
        assert_eq!(
            fs::read_to_string(&unique_out).unwrap(),
            fs::read_to_string(fixture.join("unique_reference_expected.fa")).unwrap()
        );
        let translated_out = work.join("translated.fa");
        let mut id_types = HashMap::new();
        id_types.insert("dna1".to_string(), "DNA".to_string());
        id_types.insert("prot1".to_string(), "Protein".to_string());
        let counts =
            translate_fasta_to_protein(&fixture.join("tree_input.fa"), &translated_out, &id_types)
                .unwrap();
        assert_eq!(counts, (1, 1, 0));
        assert_eq!(
            fs::read_to_string(&translated_out).unwrap(),
            fs::read_to_string(fixture.join("translated_expected.fa")).unwrap()
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn xml_helpers_match_python_baseline() {
        let fixture = fixture_dir();
        let xml_dir =
            PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/blast_query_vs_subject");
        let dna = xml_dir.join("dna.xml");
        let prot = xml_dir.join("prot.xml");
        assert_eq!(
            xml_hit_ids(&[dna.clone(), prot.clone()], 5),
            vec!["s1", "s2", "ps1", "ps2"]
        );
        let work = work_dir("xml");
        let merged = work.join("merged.xml");
        merge_blast_xml(&[dna, prot], &merged).unwrap();
        let parsed = blast_xml::parse(&fs::read(&merged).unwrap()).unwrap();
        assert_eq!(parsed.counts(), (4, 4));
        let _ = fs::remove_dir_all(work);
        let _ = fixture;
    }

    #[test]
    fn database_build_uses_losat_and_backup_fasta() {
        let fixture = fixture_dir();
        let work = work_dir("db-build");
        let mut logs = Vec::new();
        let (success, output) = build_blast_database(
            &fixture.join("db.fasta"),
            "zone_db",
            &work,
            &mut |message| logs.push(message.to_string()),
        );
        assert!(success, "makeblastdb failed: {output}");
        assert!(work.join("zone_db.nin").is_file());
        assert_eq!(
            fs::read(work.join("zone_db.fasta")).unwrap(),
            fs::read(fixture.join("db.fasta")).unwrap()
        );
        assert!(logs.is_empty());
        let _ = fs::remove_dir_all(work);
    }
}
