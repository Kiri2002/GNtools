use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};
use std::sync::mpsc;
use std::time::{SystemTime, UNIX_EPOCH};

use gtk::glib;
use gtk::prelude::*;
use num_bigint::BigInt;
use num_traits::{Signed, ToPrimitive, Zero};

use super::RunState;
use super::gxf_io::{parse_python_bigint, parse_python_int};
use super::orf_utils::translate_sequence;
use super::table_cast::py_splitlines;

const SEP: &str = "#TBtools#";
const PREFIX: &str = "[GeneFamilyAssess]";
const MIN_SEQUENCE_IDENTITY: f64 = 25.0;
const HIGH_QUALITY_THRESHOLD: f64 = 80.0;
const MEDIUM_QUALITY_THRESHOLD: f64 = 50.0;
const DIAMOND_HITS: usize = 25;

static NEXT_TEMP: AtomicU64 = AtomicU64::new(0);

#[derive(Clone, Copy, PartialEq, Eq)]
enum GffType {
    Gff3,
    Gtf,
}

struct JavaHashOrder {
    capacity: usize,
    threshold: usize,
    buckets: Vec<Vec<String>>,
    size: usize,
    seen: HashSet<String>,
}

impl JavaHashOrder {
    fn new() -> Self {
        Self {
            capacity: 0,
            threshold: 0,
            buckets: Vec::new(),
            size: 0,
            seen: HashSet::new(),
        }
    }

    fn hash(key: &str) -> u32 {
        let mut value = 0u32;
        for character in key.chars() {
            value = value.wrapping_mul(31).wrapping_add(character as u32);
        }
        value ^ (value >> 16)
    }

    fn resize(&mut self) {
        let new_capacity = if self.capacity == 0 {
            16
        } else {
            self.capacity * 2
        };
        let mut new_buckets = vec![Vec::new(); new_capacity];
        if !self.buckets.is_empty() {
            for bucket in &self.buckets {
                for key in bucket {
                    let index = (Self::hash(key) as usize) & (new_capacity - 1);
                    new_buckets[index].push(key.clone());
                }
            }
        }
        self.capacity = new_capacity;
        self.threshold = new_capacity * 3 / 4;
        self.buckets = new_buckets;
    }

    fn add(&mut self, key: String) {
        if self.seen.contains(&key) {
            return;
        }
        if self.buckets.is_empty() || self.size + 1 > self.threshold {
            self.resize();
        }
        let index = (Self::hash(&key) as usize) & (self.capacity - 1);
        self.buckets[index].push(key.clone());
        self.seen.insert(key);
        self.size += 1;
    }

    fn keys(&self) -> Vec<String> {
        self.buckets.iter().flatten().cloned().collect()
    }
}

#[derive(Clone)]
struct GxfRecord {
    chr: String,
    feature: String,
    start: BigInt,
    end: BigInt,
    strand: String,
    attrs: Vec<(String, Vec<String>)>,
}

type Attributes = Vec<(String, Vec<String>)>;

fn read_text(path: &Path) -> Result<String, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

fn read_java_lines(path: &Path) -> Result<Vec<String>, String> {
    let text = read_text(path)?;
    Ok(py_splitlines(&text)
        .into_iter()
        .map(str::to_string)
        .collect())
}

fn split_file_lines(path: &Path) -> Result<Vec<String>, String> {
    let text = read_text(path)?;
    Ok(text.split('\n').map(str::to_string).collect())
}

fn parse_python_float(value: &str) -> Result<f64, String> {
    super::python_numeric::parse_python_float(value).ok_or_else(|| {
        format!(
            "could not convert string to float: {}",
            super::table_cast::python_repr(value)
        )
    })
}

fn set_attribute(attributes: &mut Attributes, key: String, values: Vec<String>) {
    if let Some((_name, existing)) = attributes.iter_mut().find(|(name, _existing)| *name == key) {
        *existing = values;
    } else {
        attributes.push((key, values));
    }
}

fn parse_gff3_attributes(attribute: &str) -> Result<Attributes, String> {
    let text = if attribute.starts_with('"') && attribute.ends_with('"') && attribute.len() >= 2 {
        &attribute[1..attribute.len() - 1]
    } else {
        attribute
    };
    let mut attributes = Vec::new();
    let mut previous_key = String::new();
    for chunk in text.split(';') {
        if chunk.is_empty() {
            continue;
        }
        if let Some((key, value_text)) = chunk.split_once('=') {
            let key = key.trim().to_string();
            let mut values = Vec::new();
            for value in value_text.split(',') {
                let value = value.trim().to_string();
                if !values.contains(&value) {
                    values.push(value);
                }
            }
            set_attribute(&mut attributes, key.clone(), values);
            previous_key = key;
        } else {
            if !attributes.iter().any(|(key, _values)| *key == previous_key) {
                return Err("Parent key is Empty".to_string());
            }
            let value = chunk.trim().to_string();
            if let Some((_key, values)) = attributes
                .iter_mut()
                .find(|(key, _values)| *key == previous_key)
            {
                if !values.contains(&value) {
                    values.push(value);
                }
            }
        }
    }
    Ok(attributes)
}

fn split_gtf_chunks(attribute: &str) -> Vec<String> {
    let mut chunks = Vec::new();
    let mut current = String::new();
    let mut in_quote = false;
    for character in attribute.chars() {
        match character {
            '"' => {
                in_quote = !in_quote;
                current.push(character);
            }
            ';' if !in_quote => {
                chunks.push(std::mem::take(&mut current));
            }
            _ => current.push(character),
        }
    }
    chunks.push(current);
    chunks
}

fn parse_gtf_attributes(attribute: &str) -> Result<Attributes, String> {
    let mut attributes = Vec::new();
    for chunk in split_gtf_chunks(attribute) {
        let chunk = chunk.trim();
        if chunk.is_empty() {
            continue;
        }
        let Some(position) = chunk.find(char::is_whitespace) else {
            return Err(format!("Invalid GTF attribute: {chunk}"));
        };
        let key = chunk[..position].to_string();
        let value = chunk[position..].trim_start();
        let value = value.strip_prefix('"').unwrap_or(value);
        let value = value.strip_suffix('"').unwrap_or(value);
        set_attribute(&mut attributes, key, vec![value.to_string()]);
    }
    Ok(attributes)
}

fn predict_file_type(path: &Path) -> Result<GffType, String> {
    for line in read_java_lines(path)? {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 9 {
            continue;
        }
        let first_flag = columns[8].split(';').next().unwrap_or("");
        return Ok(if first_flag.contains('=') {
            GffType::Gff3
        } else {
            GffType::Gtf
        });
    }
    Err("TBtools can not decide whether input file is GFF3 or GTF format....".to_string())
}

fn iter_gxf_records(path: &Path, file_type: GffType) -> Result<Vec<GxfRecord>, String> {
    let mut records = Vec::new();
    for line in read_java_lines(path)? {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 8 {
            return Err(format!(
                "Invalid GFF3/GTF line (expected at least 8 tab-separated columns): {line}"
            ));
        }
        let Ok(mut start) = parse_python_bigint(columns[3]) else {
            return Err(format!("Invalid GFF3/GTF start/end coordinate: {line}"));
        };
        let Ok(mut end) = parse_python_bigint(columns[4]) else {
            return Err(format!("Invalid GFF3/GTF start/end coordinate: {line}"));
        };
        if start > end {
            std::mem::swap(&mut start, &mut end);
        }
        let attrs = if columns.len() >= 9 {
            let parsed = match file_type {
                GffType::Gff3 => parse_gff3_attributes(columns[8]),
                GffType::Gtf => parse_gtf_attributes(columns[8]),
            };
            parsed.unwrap_or_default()
        } else {
            Vec::new()
        };
        records.push(GxfRecord {
            chr: columns[0].to_string(),
            feature: columns[2].to_string(),
            start,
            end,
            strand: columns[6].to_string(),
            attrs,
        });
    }
    Ok(records)
}

fn attribute_values<'a>(attributes: &'a Attributes, key: &str) -> Option<&'a Vec<String>> {
    attributes
        .iter()
        .find(|(name, _values)| name == key)
        .map(|(_name, values)| values)
}

fn predict_ids(
    records: &[GxfRecord],
    file_type: GffType,
    gff_path: &str,
) -> Result<(String, String), String> {
    let mut feature_keys = JavaHashOrder::new();
    let mut tags: HashMap<String, Vec<String>> = HashMap::new();
    for record in records {
        let feature = &record.feature;
        if !tags.contains_key(feature) {
            tags.insert(feature.clone(), Vec::new());
            feature_keys.add(feature.clone());
        }
        for (key, _values) in &record.attrs {
            let entry = format!("{feature}\t{key}");
            let entries = tags.get_mut(feature).unwrap();
            if !entries.contains(&entry) {
                entries.push(entry);
            }
        }
    }
    let mut feature_id = None;
    let mut uniq_id = None;
    for feature in feature_keys.keys() {
        if feature.to_lowercase() != "cds" {
            continue;
        }
        feature_id = Some(feature.clone());
        for feature_and_key in tags.get(&feature).cloned().unwrap_or_default() {
            let Some((_prefix, key)) = feature_and_key.split_once('\t') else {
                continue;
            };
            if file_type == GffType::Gff3 {
                if key.to_lowercase() == "parent" {
                    uniq_id = Some(key.to_string());
                }
            } else if key.to_lowercase() == "transcript_id" {
                uniq_id = Some(key.to_string());
            }
        }
    }
    match (feature_id, uniq_id) {
        (Some(feature_id), Some(uniq_id)) => Ok((feature_id, uniq_id)),
        _ => Err(format!(
            "Annotation file of {gff_path} do not posses CDS<=>Parent/transcript_id."
        )),
    }
}

#[derive(Clone)]
struct GenomeSequence {
    token: String,
    sequence: String,
}

fn flush_genome(
    current_header: &mut Option<String>,
    chunks: &mut Vec<String>,
    entries: &mut Vec<GenomeSequence>,
) {
    if let Some(header) = current_header.take() {
        let sequence: String = chunks
            .concat()
            .chars()
            .filter(|character| !matches!(character, ' ' | '\t'))
            .collect();
        let token = header.split_whitespace().next().unwrap_or("").to_string();
        if let Some(existing) = entries.iter_mut().find(|entry| entry.token == token) {
            existing.sequence = sequence;
        } else {
            entries.push(GenomeSequence { token, sequence });
        }
    }
    chunks.clear();
}

fn genome_sequences(path: &Path) -> Result<Vec<GenomeSequence>, String> {
    let mut entries = Vec::new();
    let mut current_header: Option<String> = None;
    let mut chunks: Vec<String> = Vec::new();
    for line in read_java_lines(path)? {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        if line.starts_with('>') {
            flush_genome(&mut current_header, &mut chunks, &mut entries);
            current_header = Some(line[1..].trim().to_string());
            chunks.clear();
        } else {
            chunks.push(line);
        }
    }
    flush_genome(&mut current_header, &mut chunks, &mut entries);
    Ok(entries)
}

fn genome_slice(sequence: &str, start: &BigInt, end: &BigInt) -> Result<String, String> {
    let zero = BigInt::from(0);
    let mut begin = start - 1;
    if begin < zero {
        begin = zero;
    }
    let characters: Vec<char> = sequence.chars().collect();
    let length = BigInt::from(characters.len());
    if begin > length {
        return Err(format!(
            "Feature start {start} is beyond the chromosome length {length}."
        ));
    }
    let end_position = end.min(&length).clone();
    if end_position <= begin {
        return Ok(String::new());
    }
    let begin = usize::try_from(&begin)
        .map_err(|_| "Feature coordinate exceeds the addressable sequence size.".to_string())?;
    let end_position = usize::try_from(&end_position)
        .map_err(|_| "Feature coordinate exceeds the addressable sequence size.".to_string())?;
    Ok(characters[begin..end_position].iter().collect())
}

fn gsaq_complement(character: char) -> Option<char> {
    match character {
        'A' => Some('T'),
        'a' => Some('t'),
        'T' => Some('A'),
        't' => Some('a'),
        'C' => Some('G'),
        'c' => Some('g'),
        'G' => Some('C'),
        'g' => Some('c'),
        'U' => Some('A'),
        'u' => Some('a'),
        _ => None,
    }
}

fn revcomp_gsaq(sequence: &str) -> String {
    let mut result = String::new();
    for character in sequence.chars().rev() {
        if let Some(mapped) = gsaq_complement(character) {
            result.push(mapped);
        } else if matches!(character, '\n' | '\r' | ' ') {
            continue;
        } else if character.is_lowercase() {
            result.push('n');
        } else {
            result.push('N');
        }
    }
    result
}

type CdsRecord = (String, String, String);

fn extract_cds_records(gff_path: &Path, genome_path: &Path) -> Result<Vec<CdsRecord>, String> {
    let file_type = predict_file_type(gff_path)?;
    let records = iter_gxf_records(gff_path, file_type)?;
    let (feature_id, uniq_id) = predict_ids(&records, file_type, &gff_path.to_string_lossy())?;
    let mut id_to_features: HashMap<String, Vec<(BigInt, BigInt, String)>> = HashMap::new();
    let mut chr_to_ids: HashMap<String, JavaHashOrder> = HashMap::new();
    for record in &records {
        if record.feature != feature_id {
            continue;
        }
        let Some(values) = attribute_values(&record.attrs, &uniq_id) else {
            continue;
        };
        if values.is_empty() {
            continue;
        }
        let mut identifier = values[0].clone();
        if file_type == GffType::Gff3 {
            identifier = format!("{}{}{}", record.chr, SEP, identifier);
        }
        id_to_features.entry(identifier.clone()).or_default().push((
            record.start.clone(),
            record.end.clone(),
            record.strand.clone(),
        ));
        chr_to_ids
            .entry(record.chr.clone())
            .or_insert_with(JavaHashOrder::new)
            .add(identifier);
    }
    let genome = genome_sequences(genome_path)?;
    let mut out = Vec::new();
    for entry in genome {
        let Some(order) = chr_to_ids.get(&entry.token) else {
            continue;
        };
        for identifier in order.keys() {
            let Some(features) = id_to_features.get(&identifier) else {
                continue;
            };
            if features.is_empty() {
                continue;
            }
            let display_id = if file_type == GffType::Gff3 {
                identifier
                    .split(SEP)
                    .nth(1)
                    .unwrap_or(&identifier)
                    .to_string()
            } else {
                identifier.clone()
            };
            let mut sorted = features.clone();
            sorted.sort_by_key(|feature| feature.0.clone());
            let strand = if sorted[0].2 == "-" { "-" } else { "+" };
            let mut cds = String::new();
            for (start, end, _strand) in &sorted {
                cds.push_str(&genome_slice(&entry.sequence, start, end)?);
            }
            if strand == "-" {
                cds = revcomp_gsaq(&cds);
            }
            out.push((display_id, strand.to_string(), cds));
        }
    }
    Ok(out)
}

fn remove_all_whitespace(sequence: &str) -> String {
    sequence
        .chars()
        .filter(|character| !character.is_whitespace())
        .collect()
}

fn wrap60(sequence: &str) -> String {
    let cleaned: String = sequence
        .chars()
        .filter(|character| !matches!(character, '\n' | '\r' | ' ' | '\t'))
        .collect();
    if cleaned.is_empty() {
        return String::new();
    }
    let characters: Vec<char> = cleaned.chars().collect();
    characters
        .chunks(60)
        .map(|chunk| chunk.iter().collect::<String>())
        .collect::<Vec<_>>()
        .join("\n")
}

fn cds_fasta_text(
    records: &[CdsRecord],
    cds_ids: Option<&HashSet<String>>,
) -> Result<String, String> {
    if let Some(ids) = cds_ids {
        let selected: Vec<&CdsRecord> = records
            .iter()
            .filter(|record| ids.contains(&record.0))
            .collect();
        if selected.is_empty() {
            return Err(
                "!!!! Input CDS List match no ID in extracted CDS File.\nPlease Check the Input Files. !!!!"
                    .to_string(),
            );
        }
        let mut output = String::new();
        for (identifier, _strand, sequence) in selected {
            output.push_str(&format!(
                ">{identifier}\n{}\n",
                remove_all_whitespace(sequence)
            ));
        }
        Ok(output)
    } else {
        let mut output = String::new();
        for (identifier, strand, sequence) in records {
            output.push_str(&format!(
                ">{identifier}\t{strand}\t\n{}\n",
                wrap60(sequence)
            ));
        }
        Ok(output)
    }
}

fn read_cds_id_set(path: &Path) -> Result<HashSet<String>, String> {
    if !path.is_file() {
        return Err(format!("Input CDS list file not found: {}", path.display()));
    }
    Ok(read_java_lines(path)?.into_iter().collect())
}

fn parse_fasta_text_gsaq(text: &str) -> Vec<(String, String)> {
    let mut records = Vec::new();
    let mut identifier: Option<String> = None;
    let mut chunks: Vec<String> = Vec::new();
    for line in py_splitlines(text) {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        if line.starts_with('>') {
            if let Some(current) = identifier.take() {
                records.push((current, remove_all_whitespace(&chunks.concat())));
            }
            let header = line[1..].trim();
            identifier = Some(header.split_whitespace().next().unwrap_or("").to_string());
            chunks.clear();
        } else if identifier.is_some() {
            chunks.push(line.to_string());
        }
    }
    if let Some(current) = identifier {
        records.push((current, remove_all_whitespace(&chunks.concat())));
    }
    records
}

fn translate_fasta_text(cds_text: &str) -> String {
    let mut output = String::new();
    for (identifier, sequence) in parse_fasta_text_gsaq(cds_text) {
        output.push_str(&format!(
            ">{identifier}\n{}\n",
            translate_sequence(&sequence)
        ));
    }
    output
}

struct TempDirectory {
    path: PathBuf,
}

impl TempDirectory {
    fn new() -> Result<Self, String> {
        for _ in 0..100 {
            let sequence = NEXT_TEMP.fetch_add(1, AtomicOrdering::Relaxed);
            let nanos = SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .map(|duration| duration.as_nanos())
                .unwrap_or(0);
            let path = std::env::temp_dir().join(format!(
                "gntools_gsaq_{}_{}_{}",
                std::process::id(),
                nanos,
                sequence
            ));
            match fs::create_dir(&path) {
                Ok(()) => return Ok(Self { path }),
                Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(error) => return Err(error.to_string()),
            }
        }
        Err("could not create a temporary directory".to_string())
    }
}

impl Drop for TempDirectory {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.path);
    }
}

fn run_diamond(
    protein_path: &Path,
    work_dir: &Path,
    threads: usize,
    diamond: &Path,
) -> Result<PathBuf, String> {
    let query_path = work_dir.join("query.link");
    let protein_text = fs::read(protein_path).map_err(|error| error.to_string())?;
    fs::write(&query_path, protein_text).map_err(|error| error.to_string())?;
    let run = |args: &[&str], stage: &str| -> Result<(), String> {
        let mut command = Command::new(diamond);
        command.args(args).current_dir(work_dir);
        #[cfg(target_os = "windows")]
        {
            use std::os::windows::process::CommandExt;
            command.creation_flags(0x0800_0000);
        }
        let output = command.output().map_err(|error| {
                if error.kind() == std::io::ErrorKind::NotFound {
                    "DIAMOND executable not found on PATH. Install diamond or make it available before running this tool."
                        .to_string()
                } else {
                    format!("DIAMOND {stage} failed: {error}")
                }
            })?;
        if !output.status.success() {
            let stderr = String::from_utf8_lossy(&output.stderr);
            let stdout = String::from_utf8_lossy(&output.stdout);
            let message = if stderr.trim().is_empty() {
                stdout.trim()
            } else {
                stderr.trim()
            };
            return Err(format!(
                "DIAMOND {stage} failed (exit={}): {message}",
                output.status.code().unwrap_or(1)
            ));
        }
        Ok(())
    };
    let threads_text = threads.to_string();
    run(
        &[
            "makedb",
            "--threads",
            &threads_text,
            "--db",
            "query.link",
            "--in",
            "query.link",
        ],
        "makedb",
    )?;
    let hits = DIAMOND_HITS.to_string();
    run(
        &[
            "blastp",
            "--outfmt",
            "6",
            "--threads",
            &threads_text,
            "--max-target-seqs",
            &hits,
            "-e",
            "0.001",
            "--db",
            "query.link",
            "--query",
            "query.link",
            "--out",
            "hits.tsv",
        ],
        "blastp",
    )?;
    Ok(work_dir.join("hits.tsv"))
}

#[derive(Clone)]
struct Cds {
    start: BigInt,
    end: BigInt,
    phase: i64,
}

impl Cds {
    fn length(&self) -> BigInt {
        &self.end - &self.start + 1
    }
}

#[derive(Clone)]
struct Gene {
    gene_id: String,
    cds: Vec<Cds>,
}

impl Gene {
    fn gene_type(&self) -> &'static str {
        match self.cds.len() {
            1 => "SINGLE_EXON",
            0 => "SINGLETON",
            _ => "MULTI_EXON",
        }
    }
}

fn extract_attribute(attributes: &str, name: &str) -> Option<String> {
    let prefix = format!("{name}=");
    for attribute in attributes.split(';') {
        if let Some(value) = attribute.strip_prefix(&prefix) {
            return Some(value.to_string());
        }
    }
    None
}

fn load_gene_structures(gff_path: &Path) -> Result<(HashMap<String, Gene>, usize), String> {
    let mut genes: HashMap<String, Gene> = HashMap::new();
    for line in split_file_lines(gff_path)? {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split('\t').collect();
        if parts.len() < 9 {
            continue;
        }
        let feature_type = parts[2].to_lowercase();
        if feature_type == "mrna" {
            let Some(gene_id) = extract_attribute(parts[8], "ID") else {
                continue;
            };
            let start = parse_python_bigint(parts[3])
                .map_err(|_| format!("Invalid mRNA coordinate in line: {line}"))?;
            let end = parse_python_bigint(parts[4])
                .map_err(|_| format!("Invalid mRNA coordinate in line: {line}"))?;
            genes.insert(
                gene_id.clone(),
                Gene {
                    gene_id,
                    cds: Vec::new(),
                },
            );
            let _ = (start, end);
            continue;
        }
        if feature_type != "cds" {
            continue;
        }
        let Some(parent_id) = extract_attribute(parts[8], "Parent") else {
            continue;
        };
        if !genes.contains_key(&parent_id) {
            continue;
        }
        let phase = parse_python_int(parts[7])
            .map_err(|_| format!("Invalid CDS phase value '{}' in line: {line}", parts[7]))?;
        let start = parse_python_bigint(parts[3])
            .map_err(|_| format!("Invalid CDS coordinate in line: {line}"))?;
        let end = parse_python_bigint(parts[4])
            .map_err(|_| format!("Invalid CDS coordinate in line: {line}"))?;
        if let Some(gene) = genes.get_mut(&parent_id) {
            gene.cds.push(Cds { start, end, phase });
        }
    }
    let parsed = genes.values().filter(|gene| !gene.cds.is_empty()).count();
    Ok((genes, parsed))
}

#[derive(Clone)]
struct HomologPair {
    pair_id: String,
    reference: Gene,
    query: Gene,
    identity: f64,
    alignment_length: i64,
    mismatches: i64,
    gap_opens: i64,
    query_start: i64,
    query_end: i64,
    subject_start: i64,
    subject_end: i64,
    e_value: String,
    bit_score: f64,
}

fn load_homologous_pairs(
    diamond_path: &Path,
    genes: &HashMap<String, Gene>,
) -> Result<Vec<HomologPair>, String> {
    let mut pairs = Vec::new();
    let mut pair_count = 0usize;
    for line in split_file_lines(diamond_path)? {
        if line.trim().is_empty() {
            continue;
        }
        let parts: Vec<&str> = line.split('\t').collect();
        if parts.len() < 12 {
            continue;
        }
        let query_gene = parts[0];
        let subject_gene = parts[1];
        let Ok(identity) = parse_python_float(parts[2]) else {
            continue;
        };
        let (Ok(alignment_length), Ok(mismatches), Ok(gap_opens)) = (
            parse_python_int(parts[3]),
            parse_python_int(parts[4]),
            parse_python_int(parts[5]),
        ) else {
            continue;
        };
        let (Ok(query_start), Ok(query_end), Ok(subject_start), Ok(subject_end)) = (
            parse_python_int(parts[6]),
            parse_python_int(parts[7]),
            parse_python_int(parts[8]),
            parse_python_int(parts[9]),
        ) else {
            continue;
        };
        let e_value = parts[10].to_string();
        let Ok(bit_score) = parse_python_float(parts[11]) else {
            continue;
        };
        if query_gene == subject_gene || identity < MIN_SEQUENCE_IDENTITY {
            continue;
        }
        let Some(reference) = genes.get(query_gene) else {
            continue;
        };
        let Some(query) = genes.get(subject_gene) else {
            continue;
        };
        if reference.cds.is_empty() || query.cds.is_empty() {
            continue;
        }
        pair_count += 1;
        pairs.push(HomologPair {
            pair_id: format!("pair_{pair_count:03}"),
            reference: reference.clone(),
            query: query.clone(),
            identity,
            alignment_length,
            mismatches,
            gap_opens,
            query_start,
            query_end,
            subject_start,
            subject_end,
            e_value,
            bit_score,
        });
    }
    Ok(pairs)
}

fn java_remainder(value: &BigInt, divisor: i64) -> BigInt {
    value % BigInt::from(divisor)
}

fn phase_consistent(cds: &Cds, next_cds: Option<&Cds>) -> bool {
    let Some(next_cds) = next_cds else {
        return true;
    };
    let shifted = cds.length() - BigInt::from(cds.phase);
    java_remainder(&shifted, 3) == BigInt::from(next_cds.phase)
}

fn levenshtein_int(a: &[i64], b: &[i64]) -> usize {
    let rows = a.len() + 1;
    let cols = b.len() + 1;
    let mut dp = vec![vec![0usize; cols]; rows];
    for (index, row) in dp.iter_mut().enumerate() {
        row[0] = index;
    }
    for (index, value) in dp[0].iter_mut().enumerate() {
        *value = index;
    }
    for i in 1..rows {
        for j in 1..cols {
            dp[i][j] = if a[i - 1] == b[j - 1] {
                dp[i - 1][j - 1]
            } else {
                1 + dp[i - 1][j].min(dp[i][j - 1]).min(dp[i - 1][j - 1])
            };
        }
    }
    dp[rows - 1][cols - 1]
}

fn levenshtein_str(a: &str, b: &str) -> usize {
    let a: Vec<char> = a.chars().collect();
    let b: Vec<char> = b.chars().collect();
    let rows = a.len() + 1;
    let cols = b.len() + 1;
    let mut dp = vec![vec![0usize; cols]; rows];
    for (index, row) in dp.iter_mut().enumerate() {
        row[0] = index;
    }
    for (index, value) in dp[0].iter_mut().enumerate() {
        *value = index;
    }
    for i in 1..rows {
        for j in 1..cols {
            dp[i][j] = if a[i - 1] == b[j - 1] {
                dp[i - 1][j - 1]
            } else {
                1 + dp[i - 1][j].min(dp[i][j - 1]).min(dp[i - 1][j - 1])
            };
        }
    }
    dp[rows - 1][cols - 1]
}

fn structure_count_similarity(reference: &[Cds], query: &[Cds]) -> f64 {
    if reference.is_empty() && query.is_empty() {
        return 0.0;
    }
    let ref_count = reference.len();
    let query_count = query.len();
    if ref_count == query_count {
        return 1.0;
    }
    let similarity =
        1.0 - (ref_count as f64 - query_count as f64).abs() / ref_count.max(query_count) as f64;
    similarity.max(0.0)
}

fn dtw_alignment(reference: &[BigInt], query: &[BigInt]) -> f64 {
    let ref_len = reference.len();
    let query_len = query.len();
    let mut dtw = vec![vec![0.0f64; query_len + 1]; ref_len + 1];
    for row in dtw.iter_mut().skip(1) {
        row[0] = f64::INFINITY;
    }
    for cell in dtw[0].iter_mut().skip(1) {
        *cell = f64::INFINITY;
    }
    dtw[0][0] = 0.0;
    for i in 1..=ref_len {
        for j in 1..=query_len {
            let maximum = reference[i - 1].clone().max(query[j - 1].clone());
            let cost = if maximum.is_zero() {
                0.0
            } else {
                let difference = (&reference[i - 1] - &query[j - 1]).abs();
                difference.to_f64().unwrap_or(f64::INFINITY)
                    / maximum.to_f64().unwrap_or(f64::INFINITY)
            };
            dtw[i][j] = cost + dtw[i - 1][j].min(dtw[i][j - 1]).min(dtw[i - 1][j - 1]);
        }
    }
    let max_possible_distance = (ref_len + query_len) as f64;
    (1.0 - dtw[ref_len][query_len] / max_possible_distance).max(0.0)
}

fn length_pattern_similarity(reference: &[Cds], query: &[Cds]) -> f64 {
    if reference.is_empty() || query.is_empty() {
        return 0.0;
    }
    let reference_lengths: Vec<BigInt> = reference.iter().map(Cds::length).collect();
    let query_lengths: Vec<BigInt> = query.iter().map(Cds::length).collect();
    dtw_alignment(&reference_lengths, &query_lengths)
}

fn total_length_similarity(reference: &[Cds], query: &[Cds]) -> f64 {
    let ref_total: BigInt = reference.iter().map(Cds::length).sum();
    let query_total: BigInt = query.iter().map(Cds::length).sum();
    if ref_total.is_zero() && query_total.is_zero() {
        return 0.0;
    }
    ref_total
        .clone()
        .min(query_total.clone())
        .to_f64()
        .unwrap_or(f64::INFINITY)
        / ref_total.max(query_total).to_f64().unwrap_or(f64::INFINITY)
}

fn phase_pattern_similarity(reference: &[i64], query: &[i64]) -> f64 {
    let max_len = reference.len().max(query.len());
    if max_len == 0 {
        return 1.0;
    }
    let distance = levenshtein_int(reference, query);
    (1.0 - distance as f64 / max_len as f64).max(0.0)
}

fn phase_transition_similarity(reference: &[Cds], query: &[Cds]) -> f64 {
    let min_size = reference.len().min(query.len());
    if min_size <= 1 {
        return 1.0;
    }
    let total = min_size - 1;
    let mut consistent = 0usize;
    for index in 0..total {
        let ref_consistent = phase_consistent(&reference[index], reference.get(index + 1));
        let query_consistent = phase_consistent(&query[index], query.get(index + 1));
        if ref_consistent == query_consistent {
            consistent += 1;
        }
    }
    if total > 0 {
        consistent as f64 / total as f64
    } else {
        1.0
    }
}

fn codon_phase_similarity(reference: &[Cds], query: &[Cds]) -> f64 {
    if reference.is_empty() || query.is_empty() {
        return 0.0;
    }
    let reference_phases: Vec<i64> = reference.iter().map(|cds| cds.phase).collect();
    let query_phases: Vec<i64> = query.iter().map(|cds| cds.phase).collect();
    let pattern = phase_pattern_similarity(&reference_phases, &query_phases);
    let transition = phase_transition_similarity(reference, query);
    (pattern + transition) / 2.0
}

fn categorize_length(length: BigInt) -> char {
    if length < BigInt::from(100) {
        'S'
    } else if length < BigInt::from(300) {
        'M'
    } else if length < BigInt::from(600) {
        'L'
    } else {
        'X'
    }
}

fn structure_pattern(cds_list: &[Cds]) -> String {
    let mut pattern = String::new();
    for cds in cds_list {
        pattern.push(categorize_length(cds.length()));
        pattern.push_str(&cds.phase.to_string());
    }
    pattern
}

fn structural_edit_distance_similarity(reference: &[Cds], query: &[Cds]) -> f64 {
    let ref_pattern = structure_pattern(reference);
    let query_pattern = structure_pattern(query);
    let distance = levenshtein_str(&ref_pattern, &query_pattern);
    let max_len = ref_pattern
        .chars()
        .count()
        .max(query_pattern.chars().count());
    let similarity = if max_len > 0 {
        1.0 - distance as f64 / max_len as f64
    } else {
        1.0
    };
    similarity.max(0.0)
}

fn special_case_adjustment(reference: &Gene, query: &Gene) -> f64 {
    let mut adjustment = 0.0;
    if reference.gene_type() == "SINGLE_EXON" && query.gene_type() == "SINGLE_EXON" {
        adjustment += 0.05;
    }
    if reference.gene_type() == "SINGLETON" || query.gene_type() == "SINGLETON" {
        adjustment -= 0.1;
    }
    adjustment
}

struct SimilarityScore {
    overall: f64,
    length_pattern: f64,
    codon_phase: f64,
    edit_distance: f64,
}

fn compare_homologs(reference: &Gene, query: &Gene) -> SimilarityScore {
    let structure_count = structure_count_similarity(&reference.cds, &query.cds);
    let length_pattern = length_pattern_similarity(&reference.cds, &query.cds);
    let total_length = total_length_similarity(&reference.cds, &query.cds);
    let codon_phase = codon_phase_similarity(&reference.cds, &query.cds);
    let edit_distance = structural_edit_distance_similarity(&reference.cds, &query.cds);
    let adjustment = special_case_adjustment(reference, query);
    let overall = (structure_count * 0.15
        + length_pattern * 0.25
        + total_length * 0.15
        + codon_phase * 0.3
        + edit_distance * 0.15
        + adjustment)
        * 100.0;
    SimilarityScore {
        overall,
        length_pattern,
        codon_phase,
        edit_distance,
    }
}

#[derive(Clone)]
struct AnalysisResult {
    pair_id: String,
    query_gene: String,
    subject_gene: String,
    sequence_identity: f64,
    alignment_length: i64,
    mismatches: i64,
    gap_opens: i64,
    query_start: i64,
    query_end: i64,
    subject_start: i64,
    subject_end: i64,
    e_value: String,
    bit_score: f64,
    overall: f64,
    category: String,
    codon_phase: f64,
    length_pattern: f64,
    edit_distance: f64,
}

fn perform_similarity_analysis(pairs: &[HomologPair]) -> Vec<AnalysisResult> {
    let mut results = Vec::new();
    for pair in pairs {
        let score = compare_homologs(&pair.reference, &pair.query);
        let category = if score.overall >= HIGH_QUALITY_THRESHOLD {
            "HIGH"
        } else if score.overall >= MEDIUM_QUALITY_THRESHOLD {
            "MEDIUM"
        } else {
            "LOW"
        };
        results.push(AnalysisResult {
            pair_id: pair.pair_id.clone(),
            query_gene: pair.reference.gene_id.clone(),
            subject_gene: pair.query.gene_id.clone(),
            sequence_identity: pair.identity,
            alignment_length: pair.alignment_length,
            mismatches: pair.mismatches,
            gap_opens: pair.gap_opens,
            query_start: pair.query_start,
            query_end: pair.query_end,
            subject_start: pair.subject_start,
            subject_end: pair.subject_end,
            e_value: pair.e_value.clone(),
            bit_score: pair.bit_score,
            overall: score.overall,
            category: category.to_string(),
            codon_phase: score.codon_phase,
            length_pattern: score.length_pattern,
            edit_distance: score.edit_distance,
        });
    }
    results
}

fn write_quality_distribution_tab(path: &str, results: &[AnalysisResult]) -> Result<(), String> {
    let mut lines = vec![
        "PairID\tQueryGene\tSubjectGene\tSequenceIdentity\tAlignmentLength\tMismatches\tGapOpens\tQueryStart\tQueryEnd\tSubjectStart\tSubjectEnd\tEValue\tBitScore\tOverallSimilarity\tQualityCategory\tCodonPhaseScore\tLengthPatternScore\tEditDistanceScore"
            .to_string(),
    ];
    for result in results {
        lines.push(format!(
            "{}\t{}\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.2}\t{}\t{:.3}\t{:.3}\t{:.3}",
            result.pair_id,
            result.query_gene,
            result.subject_gene,
            result.sequence_identity,
            result.alignment_length,
            result.mismatches,
            result.gap_opens,
            result.query_start,
            result.query_end,
            result.subject_start,
            result.subject_end,
            result.e_value,
            result.bit_score,
            result.overall,
            result.category,
            result.codon_phase,
            result.length_pattern,
            result.edit_distance
        ));
    }
    fs::write(path, format!("{}\n", lines.join("\n"))).map_err(|error| error.to_string())
}

struct GeneratedReports {
    tab: String,
    summary: String,
    detailed: String,
}

fn java_div(numerator: f64, denominator: f64) -> f64 {
    if denominator == 0.0 {
        if numerator == 0.0 {
            f64::NAN
        } else if numerator > 0.0 {
            f64::INFINITY
        } else {
            f64::NEG_INFINITY
        }
    } else {
        numerator / denominator
    }
}

fn java_fmt1(value: f64) -> String {
    if value.is_nan() {
        "NaN".to_string()
    } else if value.is_infinite() {
        if value > 0.0 {
            "Infinity".to_string()
        } else {
            "-Infinity".to_string()
        }
    } else {
        format!("{value:.1}")
    }
}

fn generate_reports(
    base_name: &str,
    results: &[AnalysisResult],
) -> Result<GeneratedReports, String> {
    let total_pairs = results.len();
    let mut high_count = 0usize;
    let mut medium_count = 0usize;
    let mut low_count = 0usize;
    let mut total_similarity = 0.0;
    for result in results {
        total_similarity += result.overall;
        if result.category == "HIGH" {
            high_count += 1;
        } else if result.category == "MEDIUM" {
            medium_count += 1;
        } else {
            low_count += 1;
        }
    }
    let average_similarity = if total_pairs > 0 {
        total_similarity / total_pairs as f64
    } else {
        0.0
    };
    let summary_path = format!("{base_name}_summary.txt");
    let summary_lines = vec![
        "Gene Annotation Quality Analysis - Summary Report".to_string(),
        "================================================".to_string(),
        String::new(),
        format!("Total Pairs: {total_pairs}"),
        format!("Average Similarity: {average_similarity:.2}%"),
        String::new(),
        "Quality Distribution:".to_string(),
        format!(
            "  High Quality Pairs: {} ({}%)",
            high_count,
            java_fmt1(java_div(100.0 * high_count as f64, total_pairs as f64))
        ),
        format!(
            "  Medium Quality Pairs: {} ({}%)",
            medium_count,
            java_fmt1(java_div(100.0 * medium_count as f64, total_pairs as f64))
        ),
        format!(
            "  Low Quality Pairs: {} ({}%)",
            low_count,
            java_fmt1(java_div(100.0 * low_count as f64, total_pairs as f64))
        ),
        String::new(),
        "Configuration Parameters:".to_string(),
        "  CDS as Exon Mode: Disabled".to_string(),
        format!("  Minimum Sequence Identity: {MIN_SEQUENCE_IDENTITY:.1}%"),
        format!("  High Quality Threshold: {HIGH_QUALITY_THRESHOLD:.1}%"),
        format!("  Medium Quality Threshold: {MEDIUM_QUALITY_THRESHOLD:.1}%"),
    ];
    fs::write(&summary_path, format!("{}\n", summary_lines.join("\n")))
        .map_err(|error| error.to_string())?;

    let detailed_path = format!("{base_name}_detailed_results.txt");
    let mut detailed_lines = vec![
        "Gene Annotation Quality Analysis - Detailed Report".to_string(),
        "=================================================".to_string(),
        String::new(),
    ];
    for result in results {
        detailed_lines.extend([
            format!("Pair ID: {}", result.pair_id),
            format!(
                "Gene Pair: {} <-> {}",
                result.query_gene, result.subject_gene
            ),
            format!(
                "Overall Similarity: {:.2}% ({} Quality)",
                result.overall, result.category
            ),
            format!("Codon Phase Score: {:.3}", result.codon_phase),
            format!("Length Pattern Score: {:.3}", result.length_pattern),
            format!("Edit Distance Score: {:.3}", result.edit_distance),
            "----------------------------------------".to_string(),
        ]);
    }
    fs::write(&detailed_path, format!("{}\n", detailed_lines.join("\n")))
        .map_err(|error| error.to_string())?;

    let high_path = format!("{base_name}_high_quality_pairs.txt");
    let mut high_results: Vec<&AnalysisResult> = results
        .iter()
        .filter(|result| result.category == "HIGH")
        .collect();
    high_results.sort_by(|a, b| b.overall.partial_cmp(&a.overall).unwrap_or(Ordering::Equal));
    let mut high_lines = vec![
        "High Quality Gene Pairs Analysis".to_string(),
        "===============================".to_string(),
        format!("Total High Quality Pairs: {}", high_results.len()),
        String::new(),
        "Top 20 Highest Quality Pairs:".to_string(),
        "PairID\tQueryGene\tSubjectGene\tSimilarity".to_string(),
        "-".repeat(60),
    ];
    for result in high_results.iter().take(20) {
        high_lines.push(format!(
            "{}\t{}\t{}\t{:.2}%",
            result.pair_id, result.query_gene, result.subject_gene, result.overall
        ));
    }
    fs::write(&high_path, format!("{}\n", high_lines.join("\n")))
        .map_err(|error| error.to_string())?;
    Ok(GeneratedReports {
        tab: format!("{base_name}_quality_distribution.tab"),
        summary: summary_path,
        detailed: detailed_path,
    })
}

fn parse_double(value: &str, default: f64) -> f64 {
    parse_python_float(value).unwrap_or(default)
}

fn parse_e_value(text: &str) -> f64 {
    if text == "N/A" || text.trim().is_empty() {
        return 1.0;
    }
    let Ok(value) = parse_python_float(text) else {
        return 1.0;
    };
    if value == 0.0 { 1.0e-300 } else { value }
}

fn average(values: &[f64]) -> f64 {
    if values.is_empty() {
        return 0.0;
    }
    let mut total = 0.0;
    for value in values {
        total += value;
    }
    total / values.len() as f64
}

#[derive(Clone)]
struct QualityStat {
    query_gene: String,
    sequence_identity: f64,
    e_value: f64,
    bit_score: f64,
    overall: f64,
    category: String,
    codon_phase: f64,
    dtw: f64,
    cds_count: f64,
    total_length: f64,
    edit_distance: f64,
}

fn parse_quality_distribution_file(path: &Path) -> Result<Vec<QualityStat>, String> {
    let lines = read_java_lines(path)?;
    let Some(header) = lines.first() else {
        return Err(format!("Empty file: {}", path.display()));
    };
    let headers: Vec<&str> = header.split('\t').collect();
    if headers.len() < 15 {
        return Err(format!(
            "Invalid header format. Expected at least 15 columns, found: {}",
            headers.len()
        ));
    }
    let mut stats = Vec::new();
    for line in lines.iter().skip(1) {
        if line.trim().is_empty() {
            continue;
        }
        let parts: Vec<&str> = line.split('\t').collect();
        if parts.len() < 15 {
            continue;
        }
        stats.push(QualityStat {
            query_gene: parts[1].to_string(),
            sequence_identity: parse_double(parts[3], 0.0),
            e_value: parse_e_value(parts[11]),
            bit_score: parse_double(parts[12], 0.0),
            overall: parse_double(parts[13], 0.0),
            category: parts[14].to_string(),
            codon_phase: if parts.len() > 15 {
                parse_double(parts[15], 0.0)
            } else {
                0.0
            },
            dtw: if parts.len() > 16 {
                parse_double(parts[16], 0.0)
            } else {
                0.0
            },
            cds_count: if parts.len() > 17 {
                parse_double(parts[17], 0.0)
            } else {
                0.0
            },
            total_length: if parts.len() > 18 {
                parse_double(parts[18], 0.0)
            } else {
                0.0
            },
            edit_distance: if parts.len() > 19 {
                parse_double(parts[19], 0.0)
            } else {
                0.0
            },
        });
    }
    Ok(stats)
}

fn normalize_percentage(percentage: f64) -> f64 {
    (percentage / 100.0).min(1.0)
}

fn normalize_bit_score(bit_score: f64) -> f64 {
    (bit_score / 1000.0).min(1.0)
}

fn normalize_e_value(e_value: f64) -> f64 {
    if e_value <= 1.0e-200 {
        return 1.0;
    }
    if e_value >= 1.0e-10 {
        return 0.0;
    }
    let log_e_value = e_value.log10();
    let log_min = 1.0e-200f64.log10();
    let log_max = 1.0e-10f64.log10();
    ((log_max - log_e_value) / (log_max - log_min)).max(0.0)
}

fn calculate_composite_score(pairs: &[QualityStat]) -> f64 {
    if pairs.is_empty() {
        return 0.0;
    }
    let avg_identity = average(
        &pairs
            .iter()
            .map(|pair| pair.sequence_identity)
            .collect::<Vec<_>>(),
    );
    let avg_bit_score = average(&pairs.iter().map(|pair| pair.bit_score).collect::<Vec<_>>());
    let positive_e_values: Vec<f64> = pairs
        .iter()
        .map(|pair| pair.e_value)
        .filter(|value| *value > 0.0)
        .collect();
    let avg_overall = average(&pairs.iter().map(|pair| pair.overall).collect::<Vec<_>>());
    let avg_codon = average(
        &pairs
            .iter()
            .map(|pair| pair.codon_phase)
            .collect::<Vec<_>>(),
    );
    let avg_dtw = average(&pairs.iter().map(|pair| pair.dtw).collect::<Vec<_>>());
    let avg_edit = average(
        &pairs
            .iter()
            .map(|pair| pair.edit_distance)
            .collect::<Vec<_>>(),
    );
    let avg_cds_count = average(&pairs.iter().map(|pair| pair.cds_count).collect::<Vec<_>>());
    let avg_total_length = average(
        &pairs
            .iter()
            .map(|pair| pair.total_length)
            .collect::<Vec<_>>(),
    );
    let best_e_value = positive_e_values
        .iter()
        .copied()
        .fold(None, |current: Option<f64>, value| {
            Some(current.map_or(value, |existing| existing.min(value)))
        })
        .unwrap_or(1.0e-10);
    let low_quality_count = pairs.iter().filter(|pair| pair.category == "LOW").count();
    let quality_penalty = low_quality_count as f64 / pairs.len() as f64;

    let seq_id_score = normalize_percentage(avg_identity) * 0.15;
    let bit_score_norm = normalize_bit_score(avg_bit_score) * 0.1;
    let e_value_norm = normalize_e_value(best_e_value) * 0.1;
    let overall_sim_score = normalize_percentage(avg_overall) * 0.15;
    let codon_phase_norm = avg_codon * 0.15;
    let dtw_score_norm = avg_dtw * 0.08;
    let edit_dist_norm = avg_edit * 0.12;
    let cds_count_norm = avg_cds_count * 0.08;
    let total_length_norm = avg_total_length * 0.07;
    let hit_count_adjustment = if pairs.len() < 5 {
        -0.15
    } else if pairs.len() < 10 {
        -0.05
    } else {
        (pairs.len() as f64 / 20.0).min(0.05)
    };
    let quality_adjustment = -quality_penalty * 0.1;
    let composite = seq_id_score
        + bit_score_norm
        + e_value_norm
        + overall_sim_score
        + codon_phase_norm
        + dtw_score_norm
        + edit_dist_norm
        + cds_count_norm
        + total_length_norm
        + hit_count_adjustment
        + quality_adjustment;
    composite.max(0.0).min(1.0)
}

#[derive(Clone)]
struct GeneQualityResult {
    query_gene: String,
    quality_score: f64,
    pair_count: usize,
}

fn calculate_gene_quality_scores(stats: &[QualityStat]) -> Vec<GeneQualityResult> {
    let mut groups = JavaHashOrder::new();
    let mut grouped: HashMap<String, Vec<QualityStat>> = HashMap::new();
    for stat in stats {
        let gene = stat.query_gene.clone();
        if !grouped.contains_key(&gene) {
            groups.add(gene.clone());
        }
        grouped.entry(gene).or_default().push(stat.clone());
    }
    let mut results = Vec::new();
    for gene in groups.keys() {
        let pairs = grouped.remove(&gene).unwrap_or_default();
        results.push(GeneQualityResult {
            query_gene: gene,
            quality_score: calculate_composite_score(&pairs),
            pair_count: pairs.len(),
        });
    }
    results.sort_by(|a, b| {
        b.quality_score
            .partial_cmp(&a.quality_score)
            .unwrap_or(Ordering::Equal)
    });
    results
}

fn write_gene_quality_results(path: &Path, results: &[GeneQualityResult]) -> Result<(), String> {
    let mut lines = vec!["QueryGene\tQualityScore\tPairCount\tRank".to_string()];
    for (index, result) in results.iter().enumerate() {
        lines.push(format!(
            "{}\t{:.6}\t{}\t{}",
            result.query_gene,
            result.quality_score,
            result.pair_count,
            index + 1
        ));
    }
    fs::write(path, format!("{}\n", lines.join("\n"))).map_err(|error| error.to_string())
}

fn build_comprehensive_summary(
    results: &[GeneQualityResult],
    total_genes: usize,
    average_score: f64,
    generated: &GeneratedReports,
    output_path: &str,
) -> String {
    let mut lines = vec![
        String::new(),
        "=== Comprehensive Gene Annotation Scoring Results ===".to_string(),
        "Input Files: GFF3 + Diamond alignment results".to_string(),
        format!("Total Query Genes Analyzed: {total_genes}"),
        format!("Average Quality Score: {average_score:.4}"),
        String::new(),
    ];
    if !results.is_empty() {
        let top = &results[0];
        let bottom = &results[results.len() - 1];
        let mut high = 0usize;
        let mut medium = 0usize;
        let mut low = 0usize;
        for result in results {
            if result.quality_score >= 0.7 {
                high += 1;
            } else if result.quality_score >= 0.4 {
                medium += 1;
            } else {
                low += 1;
            }
        }
        let high_pct = if total_genes > 0 {
            java_fmt1(100.0 * high as f64 / total_genes as f64)
        } else {
            "NaN".to_string()
        };
        let medium_pct = if total_genes > 0 {
            java_fmt1(100.0 * medium as f64 / total_genes as f64)
        } else {
            "NaN".to_string()
        };
        let low_pct = if total_genes > 0 {
            java_fmt1(100.0 * low as f64 / total_genes as f64)
        } else {
            "NaN".to_string()
        };
        lines.extend([
            format!(
                "Highest Quality Gene: {} (Score: {:.4}, Pairs: {})",
                top.query_gene, top.quality_score, top.pair_count
            ),
            format!(
                "Lowest Quality Gene: {} (Score: {:.4}, Pairs: {})",
                bottom.query_gene, bottom.quality_score, bottom.pair_count
            ),
            String::new(),
            "Quality Distribution:".to_string(),
            format!("  High Quality (≥0.7): {high} genes ({high_pct}%)"),
            format!("  Medium Quality (0.4-0.7): {medium} genes ({medium_pct}%)"),
            format!("  Low Quality (<0.4): {low} genes ({low_pct}%)"),
        ]);
    }
    lines.extend([
        String::new(),
        "Generated Files:".to_string(),
        format!("- Detailed similarity analysis: {}", generated.tab),
        format!("- Final gene quality rankings: {output_path}"),
    ]);
    if !generated.summary.is_empty() {
        lines.push(format!("- Summary report: {}", generated.summary));
    }
    if !generated.detailed.is_empty() {
        lines.push(format!(
            "- Detailed analysis report: {}",
            generated.detailed
        ));
    }
    format!("{}\n", lines.join("\n"))
}

fn build_results_summary_text(results: &[GeneQualityResult]) -> String {
    if results.is_empty() {
        return "No results to display.".to_string();
    }
    let average_score = average(
        &results
            .iter()
            .map(|result| result.quality_score)
            .collect::<Vec<_>>(),
    );
    let mut lines = vec![
        String::new(),
        "=== Gene Quality Scoring Results ===".to_string(),
        format!("Total Query Genes: {}", results.len()),
        format!("Average Quality Score: {average_score:.4}"),
    ];
    let best = &results[0];
    let worst = &results[results.len() - 1];
    lines.extend([
        format!(
            "Highest Quality Gene: {} (Score: {:.4}, Pairs: {})",
            best.query_gene, best.quality_score, best.pair_count
        ),
        format!(
            "Lowest Quality Gene: {} (Score: {:.4}, Pairs: {})",
            worst.query_gene, worst.quality_score, worst.pair_count
        ),
        String::new(),
        "Score Distribution:".to_string(),
    ]);
    let mut high = 0usize;
    let mut medium = 0usize;
    let mut low = 0usize;
    for result in results {
        if result.quality_score >= 0.7 {
            high += 1;
        } else if result.quality_score >= 0.4 {
            medium += 1;
        } else {
            low += 1;
        }
    }
    let count = results.len() as f64;
    lines.extend([
        format!(
            "  High (≥0.7): {high} genes ({:.1}%)",
            100.0 * high as f64 / count
        ),
        format!(
            "  Medium (0.4-0.7): {medium} genes ({:.1}%)",
            100.0 * medium as f64 / count
        ),
        format!(
            "  Low (<0.4): {low} genes ({:.1}%)",
            100.0 * low as f64 / count
        ),
        String::new(),
        "Top 10 Quality Genes:".to_string(),
        "Rank\tGene ID\t\tQuality Score\tPair Count".to_string(),
        "-".repeat(55),
    ]);
    for (index, result) in results.iter().take(10).enumerate() {
        lines.push(format!(
            "{}\t{}\t{:.4}\t\t{}",
            index + 1,
            result.query_gene,
            result.quality_score,
            result.pair_count
        ));
    }
    lines.join("\n")
}

pub(crate) struct GeneFamilyStats {
    pub(crate) table_path: String,
    pub(crate) records: usize,
    pub(crate) high: usize,
    pub(crate) medium: usize,
    pub(crate) low: usize,
    pub(crate) summary: String,
}

pub(crate) fn assess_structure_with_diamond(
    gff_path: &Path,
    genome_path: &Path,
    cds_list_path: Option<&Path>,
    out_table: &Path,
    threads: usize,
    diamond: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<GeneFamilyStats, String> {
    if !gff_path.is_file() {
        return Err(format!(
            "GFF3/GTF annotation file not found: {}",
            gff_path.display()
        ));
    }
    if !genome_path.is_file() {
        return Err(format!(
            "Genome FASTA file not found: {}",
            genome_path.display()
        ));
    }
    if let Some(path) = cds_list_path {
        if !path.is_file() {
            return Err(format!("Input CDS list file not found: {}", path.display()));
        }
    }
    if threads < 1 {
        return Err("threads must be a positive integer".to_string());
    }

    log("Extracting CDS sequences from the annotation and genome...");
    let records = extract_cds_records(gff_path, genome_path)?;
    if records.is_empty() {
        return Err(
            "No CDS sequences could be extracted from the annotation and genome. Please check that the CDS Parent/transcript_id values and chromosome names match the genome."
                .to_string(),
        );
    }
    let cds_ids = match cds_list_path {
        Some(path) => Some(read_cds_id_set(path)?),
        None => None,
    };
    let cds_text = cds_fasta_text(&records, cds_ids.as_ref())?;
    let selected_count = match &cds_ids {
        Some(ids) => records
            .iter()
            .filter(|record| ids.contains(&record.0))
            .count(),
        None => records.len(),
    };
    log(&format!("Extracted {selected_count} CDS sequence(s)."));

    let protein_text = translate_fasta_text(&cds_text);
    log("Translated CDS sequences to protein.");
    log(&format!(
        "Running DIAMOND self comparison (blastp, outfmt 6, evalue 0.001, max target sequences {DIAMOND_HITS})..."
    ));
    let temp = TempDirectory::new()?;
    let protein_path = temp.path.join("proteins.fasta");
    fs::write(&protein_path, protein_text).map_err(|error| error.to_string())?;
    let diamond_path = run_diamond(&protein_path, &temp.path, threads, diamond)?;

    log("DIAMOND search finished; scoring the gene annotation...");
    log("=== Gene Annotation Quality Scoring Workflow ===");
    log(&format!("GFF3 File: {}", gff_path.display()));
    log(&format!("Diamond File: {}", diamond_path.display()));
    log(&format!("Output File: {}", out_table.display()));
    log("");
    let (genes, parsed_genes) = load_gene_structures(gff_path)?;
    log(&format!(
        "Parsed {} genes, {} contain CDS sequences.",
        genes.len(),
        parsed_genes
    ));
    let pairs = load_homologous_pairs(&diamond_path, &genes)?;
    log(&format!(
        "Successfully loaded {} homologous gene pairs.",
        pairs.len()
    ));
    let analysis_results = perform_similarity_analysis(&pairs);

    let out_table_string = out_table.to_string_lossy().into_owned();
    let (table_dir, file_name) = match out_table_string.rfind('/') {
        Some(0) => ("/".to_string(), out_table_string[1..].to_string()),
        Some(index) => (
            out_table_string[..index].to_string(),
            out_table_string[index + 1..].to_string(),
        ),
        None => (String::new(), out_table_string.clone()),
    };
    let output_directory = if table_dir.is_empty() {
        "./".to_string()
    } else {
        table_dir
    };
    let prefix = match file_name.rfind('.') {
        Some(index) if index > 0 => file_name[..index].to_string(),
        _ => file_name,
    };
    let base_name = format!("{output_directory}/{prefix}");
    let generated = generate_reports(&base_name, &analysis_results)?;
    write_quality_distribution_tab(&generated.tab, &analysis_results)?;
    let stats = parse_quality_distribution_file(Path::new(&generated.tab))?;
    let quality_results = calculate_gene_quality_scores(&stats);
    write_gene_quality_results(out_table, &quality_results)?;

    log(&build_results_summary_text(&quality_results));
    let total_genes = quality_results.len();
    let average_score = average(
        &quality_results
            .iter()
            .map(|result| result.quality_score)
            .collect::<Vec<_>>(),
    );
    let summary = build_comprehensive_summary(
        &quality_results,
        total_genes,
        average_score,
        &generated,
        &out_table_string,
    );
    log(&summary);

    let mut high = 0usize;
    let mut medium = 0usize;
    let mut low = 0usize;
    for result in &quality_results {
        if result.quality_score >= 0.7 {
            high += 1;
        } else if result.quality_score >= 0.4 {
            medium += 1;
        } else {
            low += 1;
        }
    }
    Ok(GeneFamilyStats {
        table_path: out_table_string,
        records: quality_results.len(),
        high,
        medium,
        low,
        summary,
    })
}

fn adjacent_diamond(directory: &Path) -> Option<PathBuf> {
    let candidate = directory.join("diamond.exe");
    candidate.is_file().then_some(candidate)
}

fn diamond_program() -> PathBuf {
    if let Some(configured) = std::env::var_os("GNTOOLS_GENE_FAMILY_DIAMOND") {
        return PathBuf::from(configured);
    }
    if cfg!(target_os = "windows") {
        if let Ok(executable) = std::env::current_exe() {
            if let Some(directory) = executable.parent() {
                if let Some(adjacent) = adjacent_diamond(directory) {
                    return adjacent;
                }
            }
        }
    }
    PathBuf::from("diamond")
}

pub(crate) fn assess_structure(
    gff_path: &Path,
    genome_path: &Path,
    cds_list_path: Option<&Path>,
    out_table: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<GeneFamilyStats, String> {
    let diamond = diamond_program();
    assess_structure_with_diamond(
        gff_path,
        genome_path,
        cds_list_path,
        out_table,
        2,
        &diamond,
        log,
    )
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder.object::<T>(name).ok_or_else(|| {
        format!("Gene Family Gene Structure Error Detect page is missing widget #{name}")
    })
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

fn add_drop_target(entry: &gtk::Entry, allow_directory: bool) {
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
        if path.is_dir() && !allow_directory {
            return false;
        }
        drop_entry.set_text(&path.to_string_lossy());
        true
    });
    entry.add_controller(target);
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let gff_entry = widget::<gtk::Entry>(builder, "gff_entry")?;
    let gff_button = widget::<gtk::Button>(builder, "gff_btn")?;
    let genome_entry = widget::<gtk::Entry>(builder, "genome_entry")?;
    let genome_button = widget::<gtk::Button>(builder, "genome_btn")?;
    let list_entry = widget::<gtk::Entry>(builder, "cds_list_entry")?;
    let list_button = widget::<gtk::Button>(builder, "cds_list_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_table_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_table_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(
        &gff_button,
        &gff_entry,
        window,
        false,
        "Select GFF3/GTF File",
    );
    bind_file_chooser(
        &genome_button,
        &genome_entry,
        window,
        false,
        "Select Genome FASTA File",
    );
    bind_file_chooser(
        &list_button,
        &list_entry,
        window,
        false,
        "Select CDS ID List",
    );
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        true,
        "Save GSAQ Table",
    );
    add_drop_target(&gff_entry, false);
    add_drop_target(&genome_entry, false);
    add_drop_target(&list_entry, false);
    add_drop_target(&output_entry, true);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let gff_path = gff_entry.text().trim().to_string();
        let genome_path = genome_entry.text().trim().to_string();
        let list_text = list_entry.text().trim().to_string();
        let list_path = if list_text.is_empty() {
            None
        } else {
            Some(list_text)
        };
        let mut out_path = output_entry.text().trim().to_string();
        if gff_path.is_empty() || !Path::new(&gff_path).is_file() {
            append_log(
                &log_view,
                &format!(
                    "{PREFIX} Error: annotation file not found: {}",
                    if gff_path.is_empty() {
                        "(not set)"
                    } else {
                        &gff_path
                    }
                ),
            );
            return;
        }
        if genome_path.is_empty() || !Path::new(&genome_path).is_file() {
            append_log(
                &log_view,
                &format!(
                    "{PREFIX} Error: genome FASTA not found: {}",
                    if genome_path.is_empty() {
                        "(not set)"
                    } else {
                        &genome_path
                    }
                ),
            );
            return;
        }
        if let Some(path) = list_path.as_deref() {
            if !Path::new(path).is_file() {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Error: CDS ID list not found: {path}"),
                );
                return;
            }
        }
        let gff = Path::new(&gff_path);
        let stem = super::python_stem::python_stem(gff);
        if out_path.is_empty() {
            let directory = gff
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .unwrap_or_else(|| Path::new("."));
            out_path = directory
                .join(format!("{stem}.GSAQ.assess.txt"))
                .to_string_lossy()
                .into_owned();
        } else if Path::new(&out_path).is_dir() {
            out_path = Path::new(&out_path)
                .join(format!("{stem}.GSAQ.assess.txt"))
                .to_string_lossy()
                .into_owned();
        }
        append_log(
            &log_view,
            &format!("{PREFIX} Starting: {gff_path} + {genome_path} -> {out_path}"),
        );

        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        let gff_for_done = gff_path.clone();
        let genome_for_done = genome_path.clone();
        let list_for_done = list_path.clone();
        let list_for_run = list_path.clone();
        let out_for_run = out_path.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                assess_structure(
                    Path::new(&gff_path),
                    Path::new(&genome_path),
                    list_for_run.as_deref().map(Path::new),
                    Path::new(&out_for_run),
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(
                        &log_for_done,
                        &format!(
                            "{PREFIX} Finished: {} gene(s), high {}, medium {}, low {}.",
                            stats.records, stats.high, stats.medium, stats.low
                        ),
                    );
                    append_log(
                        &log_for_done,
                        &format!("{PREFIX} Table: {}", stats.table_path),
                    );
                    let result = format!(
                        "# Gene Family Gene Structure Error Detect\nAnnotation: {gff_for_done}\nGenome: {genome_for_done}\nCDS ID list: {}\nGSAQ table: {}\nGenes assessed: {}\nHigh quality: {}\nMedium quality: {}\nLow quality: {}\n\n{}\n",
                        list_for_done.as_deref().unwrap_or("(all transcripts)"),
                        stats.table_path,
                        stats.records,
                        stats.high,
                        stats.medium,
                        stats.low,
                        stats.summary
                    );
                    set_result(&result_for_done, &result);
                }
                Err(error) => {
                    append_log(
                        &log_for_done,
                        &format!("{PREFIX} Error: {error}"),
                    );
                    set_result(
                        &result_for_done,
                        &format!(
                            "# Gene Family Gene Structure Error Detect\n\nError:\n{error}\n"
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

    fn temp_directory(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-gsao-test-{}-{}-{}",
            std::process::id(),
            name,
            NEXT_TEMP.fetch_add(1, AtomicOrdering::Relaxed)
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn java_hash_order_matches_python() {
        let mut features = JavaHashOrder::new();
        for key in [
            "mRNA",
            "CDS",
            "gene",
            "exon",
            "five_prime_UTR",
            "transcript",
            "start_codon",
            "stop_codon",
        ] {
            features.add(key.to_string());
        }
        assert_eq!(
            features.keys(),
            vec![
                "CDS",
                "transcript",
                "gene",
                "stop_codon",
                "start_codon",
                "mRNA",
                "five_prime_UTR",
                "exon"
            ]
        );
        let mut genes = JavaHashOrder::new();
        for key in ["geneA", "geneB", "geneC", "geneD", "geneE", "geneF"] {
            genes.add(key.to_string());
        }
        assert_eq!(
            genes.keys(),
            vec!["geneD", "geneC", "geneB", "geneA", "geneF", "geneE"]
        );
    }

    #[test]
    fn extracts_cds_records_like_python() {
        let work = temp_directory("extract");
        let gff = work.join("test.gff3");
        let genome = work.join("genome.fa");
        fs::write(
            &gff,
            "##gff-version 3\nchr1\ttest\tmRNA\t1\t140\t.\t+\t.\tID=gene1\nchr1\ttest\tCDS\t1\t80\t.\t+\t0\tID=cds1;Parent=gene1\nchr1\ttest\tCDS\t101\t140\t.\t+\t0\tID=cds2;Parent=gene1\nchr2\ttest\tmRNA\t1\t130\t.\t+\t.\tID=gene2\nchr2\ttest\tCDS\t1\t70\t.\t+\t0\tID=cds3;Parent=gene2\nchr2\ttest\tCDS\t81\t130\t.\t+\t1\tID=cds4;Parent=gene2\n",
        )
        .unwrap();
        fs::write(
            &genome,
            format!(">chr1\n{}\n>chr2\n{}\n", "ATG".repeat(50), "CCC".repeat(50)),
        )
        .unwrap();
        let records = extract_cds_records(&gff, &genome).unwrap();
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].0, "gene1");
        assert_eq!(records[0].1, "+");
        assert_eq!(records[0].2.chars().count(), 120);
        assert_eq!(records[1].0, "gene2");
        assert_eq!(records[1].1, "+");
        let cds_text = cds_fasta_text(&records, None).unwrap();
        assert!(cds_text.starts_with(">gene1\t+\t\n"));
        assert!(cds_text.contains(">gene2\t+\t\n"));
        let protein_text = translate_fasta_text(&cds_text);
        assert!(protein_text.starts_with(">gene1\n"));
        assert!(protein_text.contains(">gene2\n"));
        let (genes, parsed) = load_gene_structures(&gff).unwrap();
        assert_eq!(genes.len(), 2);
        assert_eq!(parsed, 2);
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn scoring_matches_python() {
        let reference = Gene {
            gene_id: "ref".to_string(),
            cds: vec![
                Cds {
                    start: 1.into(),
                    end: 80.into(),
                    phase: 0,
                },
                Cds {
                    start: 101.into(),
                    end: 140.into(),
                    phase: 0,
                },
            ],
        };
        let query = Gene {
            gene_id: "qry".to_string(),
            cds: vec![
                Cds {
                    start: 1.into(),
                    end: 70.into(),
                    phase: 0,
                },
                Cds {
                    start: 81.into(),
                    end: 130.into(),
                    phase: 1,
                },
            ],
        };
        let score = compare_homologs(&reference, &query);
        assert!((score.overall - 71.71874999999999).abs() < 1e-12);
        assert!((structure_count_similarity(&reference.cds, &query.cds) - 1.0).abs() < 1e-12);
        assert!((score.length_pattern - 0.91875).abs() < 1e-12);
        assert!((total_length_similarity(&reference.cds, &query.cds) - 1.0).abs() < 1e-12);
        assert!((score.codon_phase - 0.25).abs() < 1e-12);
        assert!((score.edit_distance - 0.75).abs() < 1e-12);
        assert_eq!(java_fmt1(12.34), "12.3");
    }

    #[test]
    fn huge_gxf_coordinates_are_preserved_in_models() {
        let work = temp_directory("huge");
        std::fs::create_dir_all(&work).unwrap();
        let gff = work.join("huge.gff3");
        let start = "100000000000000000000000000000000000000000";
        let end = "100000000000000000000000000000000000000100";
        std::fs::write(
            &gff,
            format!(
                "##gff-version 3\nchr1\tsrc\tmRNA\t{start}\t{end}\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\tCDS\t{start}\t{end}\t.\t+\t0\tID=c1;Parent=t1\n"
            ),
        )
        .unwrap();
        let records = iter_gxf_records(&gff, GffType::Gff3).unwrap();
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].start.to_string(), start);
        assert_eq!(records[0].end.to_string(), end);
        let (genes, parsed) = load_gene_structures(&gff).unwrap();
        assert_eq!(parsed, 1);
        let gene = genes.get("t1").unwrap();
        assert_eq!(gene.cds[0].start.to_string(), start);
        assert_eq!(gene.cds[0].end.to_string(), end);
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn adjacent_diamond_lookup_requires_a_file() {
        let work = temp_directory("adjacent-diamond");
        assert_eq!(adjacent_diamond(&work), None);
        std::fs::write(work.join("diamond.exe"), "stub").unwrap();
        assert_eq!(adjacent_diamond(&work), Some(work.join("diamond.exe")));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn end_to_end_with_stub_diamond_matches_python_files() {
        use std::os::unix::fs::PermissionsExt;

        let work = temp_directory("pipeline");
        let gff = work.join("test.gff3");
        let genome = work.join("genome.fa");
        let output = work.join("out.GSAQ.assess.txt");
        fs::write(
            &gff,
            "##gff-version 3\nchr1\ttest\tmRNA\t1\t140\t.\t+\t.\tID=gene1\nchr1\ttest\tCDS\t1\t80\t.\t+\t0\tID=cds1;Parent=gene1\nchr1\ttest\tCDS\t101\t140\t.\t+\t0\tID=cds2;Parent=gene1\nchr2\ttest\tmRNA\t1\t130\t.\t+\t.\tID=gene2\nchr2\ttest\tCDS\t1\t70\t.\t+\t0\tID=cds3;Parent=gene2\nchr2\ttest\tCDS\t81\t130\t.\t+\t1\tID=cds4;Parent=gene2\n",
        )
        .unwrap();
        fs::write(
            &genome,
            format!(">chr1\n{}\n>chr2\n{}\n", "ATG".repeat(50), "CCC".repeat(50)),
        )
        .unwrap();
        let diamond = work.join("diamond");
        fs::write(
            &diamond,
            "#!/bin/sh\ncase \"$1\" in\n  makedb) exit 0 ;;\n  blastp) printf 'gene1\\tgene2\\t95.0\\t100\\t5\\t0\\t1\\t100\\t1\\t100\\t1e-50\\t200.0\\n' > hits.tsv; exit 0 ;;\n  *) exit 1 ;;\nesac\n",
        )
        .unwrap();
        fs::set_permissions(&diamond, fs::Permissions::from_mode(0o755)).unwrap();
        let mut logs = Vec::new();
        let stats = assess_structure_with_diamond(
            &gff,
            &genome,
            None,
            &output,
            2,
            &diamond,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.records, 1);
        assert_eq!(stats.high, 0);
        assert_eq!(stats.medium, 0);
        assert_eq!(stats.low, 1);
        assert_eq!(
            fs::read_to_string(&output).unwrap(),
            "QueryGene\tQualityScore\tPairCount\tRank\ngene1\t0.312153\t1\t1\n"
        );
        let tab =
            fs::read_to_string(work.join("out.GSAQ.assess_quality_distribution.tab")).unwrap();
        assert_eq!(
            tab,
            "PairID\tQueryGene\tSubjectGene\tSequenceIdentity\tAlignmentLength\tMismatches\tGapOpens\tQueryStart\tQueryEnd\tSubjectStart\tSubjectEnd\tEValue\tBitScore\tOverallSimilarity\tQualityCategory\tCodonPhaseScore\tLengthPatternScore\tEditDistanceScore\npair_001\tgene1\tgene2\t95.00\t100\t5\t0\t1\t100\t1\t100\t1e-50\t200.0\t71.72\tMEDIUM\t0.250\t0.919\t0.750\n"
        );
        assert_eq!(
            fs::read_to_string(work.join("out.GSAQ.assess_summary.txt")).unwrap(),
            "Gene Annotation Quality Analysis - Summary Report\n================================================\n\nTotal Pairs: 1\nAverage Similarity: 71.72%\n\nQuality Distribution:\n  High Quality Pairs: 0 (0.0%)\n  Medium Quality Pairs: 1 (100.0%)\n  Low Quality Pairs: 0 (0.0%)\n\nConfiguration Parameters:\n  CDS as Exon Mode: Disabled\n  Minimum Sequence Identity: 25.0%\n  High Quality Threshold: 80.0%\n  Medium Quality Threshold: 50.0%\n"
        );
        assert_eq!(
            fs::read_to_string(work.join("out.GSAQ.assess_detailed_results.txt")).unwrap(),
            "Gene Annotation Quality Analysis - Detailed Report\n=================================================\n\nPair ID: pair_001\nGene Pair: gene1 <-> gene2\nOverall Similarity: 71.72% (MEDIUM Quality)\nCodon Phase Score: 0.250\nLength Pattern Score: 0.919\nEdit Distance Score: 0.750\n----------------------------------------\n"
        );
        assert_eq!(
            fs::read_to_string(work.join("out.GSAQ.assess_high_quality_pairs.txt")).unwrap(),
            "High Quality Gene Pairs Analysis\n===============================\nTotal High Quality Pairs: 0\n\nTop 20 Highest Quality Pairs:\nPairID\tQueryGene\tSubjectGene\tSimilarity\n------------------------------------------------------------\n"
        );
        assert!(
            logs.iter()
                .any(|line| line == "Extracting CDS sequences from the annotation and genome...")
        );
        assert!(
            logs.iter()
                .any(|line| line == "Extracted 2 CDS sequence(s).")
        );
        assert!(
            logs.iter()
                .any(|line| line == "Translated CDS sequences to protein.")
        );
        assert!(
            logs.iter()
                .any(|line| line == "Parsed 2 genes, 2 contain CDS sequences.")
        );
        assert!(
            logs.iter()
                .any(|line| line == "Successfully loaded 1 homologous gene pairs.")
        );
        assert!(logs.iter().any(|line| line == "No results to display.") == false);
        let _ = fs::remove_dir_all(work);
    }
}
