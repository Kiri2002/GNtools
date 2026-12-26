use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::LazyLock;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};
use regex::Regex;

use super::RunState;
use super::gxf_io::{
    GxfRecord, GxfType, detect_gxf_type, parse_gff3_attributes, parse_gxf_records,
    parse_python_int, pop_attribute, read_gxf_text, set_attribute, set_parent_values,
    write_records,
};
use super::sequence_manipulate::python_abspath;
use super::table_cast::py_splitlines;

static GENE_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)gene").unwrap());
static MRNA_RE: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"(?i)(?:mRNA)|(?:transcript\b)|(?:miRNA\b)").unwrap());
static EXON_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)exon").unwrap());
static CDS_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)cds").unwrap());
static UTR_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)utr").unwrap());
static RECALL_EXON_RE: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"(?i)(?:exon)|(?:cds)|(?:utr)|(?:.*codon.*)").unwrap());
static SORT_GROUP_RE: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"(?i)(?:mRNA)|(?:transcript\b)|(?:gene)").unwrap());
static GTF_MRNA_RE: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"(?i)(?:mRNA)|(?:transcript\b)").unwrap());
static GTF_EXON_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)exon").unwrap());
static GTF_CDS_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)CDS").unwrap());
static GTF_UTR_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)UTR").unwrap());
static GTF_START_CODON_RE: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"(?i)start_codon").unwrap());
static GTF_STOP_CODON_RE: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"(?i)stop_codon").unwrap());

const REPEATED_ID_ATTR_KEYS: [&str; 6] = [
    "ID",
    "Parent",
    "Name",
    "Dbxref",
    "orig_transcript_id",
    "orig_protein_id",
];
const REPEATED_ID_PREFIX_THRESHOLD: f64 = 0.85;
const PHASE_ASSOCIATED_CDS: [&str; 9] = [
    "CDS",
    "exon",
    "UTR",
    "five_prime_UTR",
    "three_prime_UTR",
    "5_prime_utr",
    "3_prime_utr",
    "start_codon",
    "stop_codon",
];

static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

type Attributes = Vec<(String, Vec<String>)>;

enum Coord<'a> {
    Text(&'a str),
    Num(i64),
}

impl Coord<'_> {
    fn text(&self) -> String {
        match self {
            Self::Text(value) => (*value).to_string(),
            Self::Num(value) => value.to_string(),
        }
    }
}

fn java_string_hash(value: &str) -> u32 {
    let mut result = 0u32;
    for unit in value.encode_utf16() {
        result = result.wrapping_mul(31).wrapping_add(unit as u32);
    }
    result
}

fn java_spread(hash_value: u32) -> u32 {
    hash_value ^ (hash_value >> 16)
}

struct JavaHashSetOrder {
    capacity: usize,
    threshold: usize,
    buckets: Vec<Vec<String>>,
    members: HashSet<String>,
}

impl JavaHashSetOrder {
    fn new() -> Self {
        Self {
            capacity: 16,
            threshold: 12,
            buckets: vec![Vec::new(); 16],
            members: HashSet::new(),
        }
    }

    fn add(&mut self, value: String) {
        if self.members.contains(&value) {
            return;
        }
        let index = (java_spread(java_string_hash(&value)) as usize) & (self.capacity - 1);
        self.buckets[index].push(value.clone());
        self.members.insert(value);
        if self.members.len() > self.threshold {
            self.resize();
        }
    }

    fn resize(&mut self) {
        let old_buckets = std::mem::take(&mut self.buckets);
        self.capacity *= 2;
        self.threshold = self.capacity * 3 / 4;
        self.buckets = vec![Vec::new(); self.capacity];
        for bucket in old_buckets {
            for value in bucket {
                let index = (java_spread(java_string_hash(&value)) as usize) & (self.capacity - 1);
                self.buckets[index].push(value);
            }
        }
    }

    fn iteration_order(&self) -> Vec<String> {
        self.buckets.iter().flatten().cloned().collect()
    }
}

fn java_hashset_order(values: &[String]) -> Vec<String> {
    let mut ordered = JavaHashSetOrder::new();
    for value in values {
        ordered.add(value.clone());
    }
    ordered.iteration_order()
}

fn java_split(text: &str, separator: &str) -> Vec<String> {
    let mut parts: Vec<String> = text.split(separator).map(str::to_string).collect();
    while parts.last().is_some_and(String::is_empty) {
        parts.pop();
    }
    parts
}

fn add_unique(values: &mut Vec<String>, value: String) {
    if !values.contains(&value) {
        values.push(value);
    }
}

fn has_attribute(attributes: &Attributes, key: &str) -> bool {
    attributes
        .iter()
        .any(|(attribute_key, _)| attribute_key == key)
}

fn attribute_values<'a>(attributes: &'a Attributes, key: &str) -> Option<&'a [String]> {
    attributes
        .iter()
        .find(|(attribute_key, _)| attribute_key == key)
        .map(|(_, values)| values.as_slice())
}

fn first_attr(attributes: &Attributes, key: &str) -> Option<String> {
    attribute_values(attributes, key)
        .and_then(|values| values.first())
        .cloned()
}

fn make_record(
    columns: &[String],
    attributes: Attributes,
    original: String,
) -> Result<GxfRecord, String> {
    if columns.len() < 8 {
        return Err("Invalid GFF3 line".to_string());
    }
    Ok(GxfRecord {
        chr: columns[0].clone(),
        source: columns[1].clone(),
        feature: columns[2].clone(),
        start: columns[3].clone(),
        end: columns[4].clone(),
        score: columns[5].clone(),
        strand: columns[6].clone(),
        phase: columns[7].clone(),
        attributes,
        original,
    })
}

#[allow(clippy::too_many_arguments)]
fn fork_record(
    chr_id: &str,
    start: Coord<'_>,
    end: Coord<'_>,
    feature: &str,
    source: &str,
    strand: &str,
    score: &str,
    phase: &str,
    attributes: Attributes,
) -> GxfRecord {
    GxfRecord {
        chr: chr_id.to_string(),
        source: source.to_string(),
        feature: feature.to_string(),
        start: start.text(),
        end: end.text(),
        score: score.to_string(),
        strand: strand.to_string(),
        phase: phase.to_string(),
        attributes,
        original: String::new(),
    }
}

fn load(path: &Path) -> Result<(Vec<GxfRecord>, GxfType), String> {
    let text = read_gxf_text(path)?;
    let Some(gxf_type) = detect_gxf_type(&text) else {
        return Err(
            "TBtools can not decide whether input file is GFF3 or GTF format....".to_string(),
        );
    };
    let records = parse_gxf_records(&text, gxf_type)?;
    Ok((records, gxf_type))
}

fn copy_file(input: &Path, output: &Path) -> Result<(), String> {
    fs::copy(input, output)
        .map(|_| ())
        .map_err(|error| error.to_string())
}

fn gtf2gff(record: &mut GxfRecord) {
    let feature = record.feature.clone();
    if feature.eq_ignore_ascii_case("gene") {
        if let Some(values) = pop_attribute(&mut record.attributes, "gene_id") {
            set_attribute(&mut record.attributes, "ID".to_string(), values);
        }
        return;
    }
    if GTF_MRNA_RE.is_match(&feature) {
        record.feature = "mRNA".to_string();
        for key in ["gene_id", "geneID", "gene_name"] {
            if let Some(values) = pop_attribute(&mut record.attributes, key) {
                set_parent_values(&mut record.attributes, values);
                break;
            }
        }
        if let Some(values) = pop_attribute(&mut record.attributes, "transcript_id") {
            set_attribute(&mut record.attributes, "ID".to_string(), values);
        }
        return;
    }
    if !(GTF_EXON_RE.is_match(&feature)
        || GTF_CDS_RE.is_match(&feature)
        || GTF_UTR_RE.is_match(&feature)
        || GTF_START_CODON_RE.is_match(&feature)
        || GTF_STOP_CODON_RE.is_match(&feature))
    {
        return;
    }
    if let Some(values) = pop_attribute(&mut record.attributes, "transcript_id") {
        set_attribute(&mut record.attributes, "Parent".to_string(), values);
        return;
    }
    if GTF_EXON_RE.is_match(&feature) {
        if let Some(values) = pop_attribute(&mut record.attributes, "transcriptId") {
            set_attribute(&mut record.attributes, "Parent".to_string(), values);
        }
        return;
    }
    if GTF_CDS_RE.is_match(&feature) {
        if let Some(values) = pop_attribute(&mut record.attributes, "proteinId") {
            set_attribute(&mut record.attributes, "Parent".to_string(), values);
        }
        return;
    }
    if GTF_START_CODON_RE.is_match(&feature) || GTF_STOP_CODON_RE.is_match(&feature) {
        if let Some(values) = pop_attribute(&mut record.attributes, "transcriptId") {
            set_attribute(&mut record.attributes, "Parent".to_string(), values);
        } else if let Some(values) = pop_attribute(&mut record.attributes, "proteinId") {
            set_attribute(&mut record.attributes, "Parent".to_string(), values);
        } else if let Some(values) = pop_attribute(&mut record.attributes, "name") {
            set_parent_values(&mut record.attributes, values);
        }
    }
}

fn convert_if_gtf(record: &mut GxfRecord, gxf_type: GxfType) {
    if gxf_type == GxfType::Gtf {
        gtf2gff(record);
    }
}

fn position_key(line: &str) -> Result<(u8, String, i64, i64), String> {
    if line.starts_with('#') {
        return Ok((0, String::new(), 0, 0));
    }
    let columns = java_split(line, "\t");
    if columns.len() < 5 {
        return Err(format!("Invalid Line:{line}"));
    }
    let start = parse_python_int(&columns[3])?;
    let end = parse_python_int(&columns[4])?;
    Ok((1, columns[0].clone(), start, -end))
}

fn sort_by_pos_lines(lines: Vec<String>) -> Result<Vec<String>, String> {
    let mut keyed = Vec::with_capacity(lines.len());
    for line in lines {
        let key = position_key(&line)?;
        keyed.push((key, line));
    }
    keyed.sort_by(|left, right| left.0.cmp(&right.0));
    Ok(keyed.into_iter().map(|(_, line)| line).collect())
}

fn write_lines(path: &Path, lines: &[String]) -> Result<(), String> {
    let mut content = String::new();
    for line in lines {
        content.push_str(line);
        content.push('\n');
    }
    fs::write(path, content).map_err(|error| error.to_string())
}

fn sort_by_pos(input: &Path, output: &Path) -> Result<(), String> {
    let text = read_gxf_text(input)?;
    let lines: Vec<String> = py_splitlines(&text)
        .into_iter()
        .map(str::to_string)
        .collect();
    let lines = sort_by_pos_lines(lines)?;
    write_lines(output, &lines)
}

fn sort_gxf(input: &Path, output: &Path) -> Result<(), String> {
    let text = read_gxf_text(input)?;
    let mut lines = Vec::new();
    for line in py_splitlines(&text) {
        if line.trim().is_empty() || line.starts_with('#') {
            if !line.starts_with("##FASTA") {
                continue;
            }
            break;
        }
        let mut columns = java_split(line, "\t");
        if columns.len() < 4 {
            return Err(format!("Invalid Line:{line}"));
        }
        let start = parse_python_int(&columns[3])?;
        let end = parse_python_int(&columns[4])?;
        if start > end {
            columns.swap(3, 4);
        }
        lines.push(columns.join("\t"));
    }
    let lines = sort_by_pos_lines(lines)?;
    write_lines(output, &lines)
}

fn check_circulized_and_duplicated_id_parent(input: &Path, output: &Path) -> Result<(), String> {
    let (mut records, gxf_type) = load(input)?;
    let mut seen_transcript_ids: HashSet<String> = HashSet::new();
    let mut duplicated = Vec::new();
    for record in &mut records {
        convert_if_gtf(record, gxf_type);
        if !MRNA_RE.is_match(&record.feature) {
            continue;
        }
        if !has_attribute(&record.attributes, "ID") {
            return Err(format!("No ID Attr for mRNA:[{}]", record.original));
        }
        let current_id = first_attr(&record.attributes, "ID").unwrap_or_default();
        if !seen_transcript_ids.insert(current_id.clone()) {
            duplicated.push(format!("Duplicated Transcript ID:[{}]", record.original));
        }
        let current_parent = first_attr(&record.attributes, "Parent").unwrap_or_default();
        if current_id == current_parent {
            if let Some((_, values)) = record
                .attributes
                .iter_mut()
                .find(|(key, _)| key == "Parent")
            {
                *values = vec![format!("{current_parent}.gene")];
            } else {
                record
                    .attributes
                    .push(("Parent".to_string(), vec![format!("{current_parent}.gene")]));
            }
        }
    }
    write_records(output, &records, GxfType::Gff3, true, true)?;
    if !duplicated.is_empty() {
        return Err(format!(
            "\n============================================\n{}\n=======================================\n",
            duplicated.join("\n")
        ));
    }
    Ok(())
}

fn update_range(map: &mut HashMap<String, (i64, i64)>, id: String, start: i64, end: i64) {
    map.entry(id)
        .and_modify(|range| {
            if start < range.0 {
                range.0 = start;
            }
            if end > range.1 {
                range.1 = end;
            }
        })
        .or_insert((start, end));
}

fn fix_repeated_id_prefix(input: &Path, output: &Path) -> Result<(), String> {
    let (mut records, gxf_type) = load(input)?;
    let mut values = Vec::new();
    for record in &mut records {
        convert_if_gtf(record, gxf_type);
        for key in ["ID", "Parent"] {
            if let Some(attribute_values) = attribute_values(&record.attributes, key) {
                for value in attribute_values {
                    if !value.is_empty() && (value.contains(':') || value.contains('|')) {
                        values.push(value.clone());
                    }
                }
            }
        }
    }
    if values.is_empty() {
        return copy_file(input, output);
    }

    let total = values.len();
    let min_count = (REPEATED_ID_PREFIX_THRESHOLD * total as f64).ceil() as usize;
    let mut candidate_counts: HashMap<String, usize> = HashMap::new();
    let mut candidate_order = JavaHashSetOrder::new();
    for value in &values {
        let segments = java_split(value, "|");
        let mut index = None;
        for (position, segment) in segments.iter().enumerate() {
            if segment.contains(':') {
                index = Some(position);
                break;
            }
        }
        let Some(index) = index else {
            continue;
        };
        if index < 1 {
            continue;
        }
        let candidate = format!("|{}|", segments[1..=index].join("|"));
        if !candidate_counts.contains_key(&candidate) {
            candidate_counts.insert(candidate.clone(), 0);
            candidate_order.add(candidate.clone());
        }
        *candidate_counts.get_mut(&candidate).unwrap() += 1;
    }

    let mut repeated_substring: Option<String> = None;
    let mut repeated_length = 0usize;
    for candidate in candidate_order.iteration_order() {
        let count = values
            .iter()
            .filter(|value| value.contains(&candidate))
            .count();
        if count < min_count {
            continue;
        }
        let length = candidate.chars().count();
        if length <= repeated_length {
            continue;
        }
        repeated_substring = Some(candidate);
        repeated_length = length;
    }
    let Some(repeated_substring) = repeated_substring else {
        return copy_file(input, output);
    };

    let mut old_to_new: HashMap<String, String> = HashMap::new();
    let mut distinct_values = Vec::new();
    let mut seen = HashSet::new();
    for value in &values {
        if seen.insert(value.clone()) {
            distinct_values.push(value.clone());
        }
    }
    for value in &distinct_values {
        if let Some(index) = value.find(&repeated_substring) {
            let start = index + repeated_substring.len();
            old_to_new.insert(value.clone(), value[start..].to_string());
        }
    }

    for record in &mut records {
        for key in REPEATED_ID_ATTR_KEYS {
            let Some(existing) = attribute_values(&record.attributes, key).map(|v| v.to_vec())
            else {
                continue;
            };
            let mut modified = Vec::new();
            for value in existing {
                let replacement = old_to_new.get(&value).cloned().unwrap_or(value);
                add_unique(&mut modified, replacement);
            }
            set_attribute(&mut record.attributes, key.to_string(), modified);
        }
    }
    write_records(output, &records, GxfType::Gff3, true, true)
}

fn check_usage_of_gene_feature(input: &Path, output: &Path) -> Result<(), String> {
    let text = read_gxf_text(input)?;
    let lines: Vec<String> = py_splitlines(&text)
        .into_iter()
        .map(str::to_string)
        .collect();
    let mut has_mrna = false;
    for line in &lines {
        let columns = java_split(line, "\t");
        if columns.len() > 8 && columns[2] == "mRNA" {
            has_mrna = true;
        }
    }
    if has_mrna {
        return copy_file(input, output);
    }
    let mut output_text = String::new();
    for line in &lines {
        let columns = java_split(line, "\t");
        if columns.len() > 8 && columns[2] == "gene" {
            continue;
        }
        output_text.push_str(&columns.join("\t"));
        output_text.push('\n');
    }
    fs::write(output, output_text).map_err(|error| error.to_string())
}

fn recall_mrna(input: &Path, output: &Path) -> Result<(), String> {
    let (mut records, gxf_type) = load(input)?;
    let mut recall_mrna: HashMap<String, GxfRecord> = HashMap::new();
    let mut recall_order: Vec<String> = Vec::new();
    let mut existing_mrna_ids: HashSet<String> = HashSet::new();
    let mut output_records = Vec::new();
    for mut record in records.drain(..) {
        let chr_id = record.chr.clone();
        let start_text = record.start.clone();
        let end_text = record.end.clone();
        let start = parse_python_int(&start_text)?;
        let end = parse_python_int(&end_text)?;
        convert_if_gtf(&mut record, gxf_type);
        if !RECALL_EXON_RE.is_match(&record.feature) {
            if !has_attribute(&record.attributes, "ID") {
                return Err(format!("No ID attribute for feature: {}", record.original));
            }
            for value in attribute_values(&record.attributes, "ID").unwrap() {
                existing_mrna_ids.insert(value.clone());
            }
            output_records.push(record);
            continue;
        }
        if !has_attribute(&record.attributes, "Parent") {
            if !has_attribute(&record.attributes, "ID") {
                return Err(format!("No ID attribute for feature: {}", record.original));
            }
            let parents: Vec<String> = attribute_values(&record.attributes, "ID")
                .unwrap()
                .iter()
                .map(|value| format!("{value}-mRNA"))
                .collect();
            set_attribute(&mut record.attributes, "Parent".to_string(), parents);
        }
        let mrna_id = first_attr(&record.attributes, "Parent").unwrap_or_default();
        if let Some(mrna) = recall_mrna.get_mut(&mrna_id) {
            if parse_python_int(&mrna.start)? > start {
                mrna.start = start_text;
            }
            if parse_python_int(&mrna.end)? < end {
                mrna.end = end_text;
            }
        } else {
            let mut attributes = record.attributes.clone();
            pop_attribute(&mut attributes, "Parent");
            let gene_id_values =
                attribute_values(&attributes, "gene_id").map(|values| values.to_vec());
            let gene_name_values =
                attribute_values(&attributes, "gene_name").map(|values| values.to_vec());
            if let Some(gene_values) = gene_id_values {
                let mut parent_values = gene_values;
                if let Some(names) = gene_name_values {
                    for value in names {
                        add_unique(&mut parent_values, value);
                    }
                }
                set_attribute(&mut attributes, "Parent".to_string(), parent_values.clone());
                set_attribute(&mut attributes, "gene_id".to_string(), parent_values);
            } else if let Some(names) = gene_name_values {
                set_attribute(&mut attributes, "Parent".to_string(), names);
            }
            set_attribute(&mut attributes, "ID".to_string(), vec![mrna_id.clone()]);
            let mrna = GxfRecord {
                chr: chr_id,
                source: "Recall".to_string(),
                feature: "mRNA".to_string(),
                start: start_text,
                end: end_text,
                score: ".".to_string(),
                strand: record.strand.clone(),
                phase: ".".to_string(),
                attributes,
                original: String::new(),
            };
            recall_mrna.insert(mrna_id.clone(), mrna);
            recall_order.push(mrna_id);
        }
        output_records.push(record);
    }
    for mrna_id in recall_order {
        if existing_mrna_ids.contains(&mrna_id) {
            continue;
        }
        output_records.push(recall_mrna.remove(&mrna_id).unwrap());
    }
    write_records(output, &output_records, GxfType::Gff3, true, true)
}

fn utr_feature(plus: bool, five: bool) -> &'static str {
    match (plus, five) {
        (true, true) | (false, false) => "five_prime_UTR",
        _ => "three_prime_UTR",
    }
}

fn parent_attributes(values: &[String]) -> Attributes {
    vec![("Parent".to_string(), values.to_vec())]
}

fn fixed_utr(input: &Path, output: &Path) -> Result<(), String> {
    let sorted_path = PathBuf::from(format!("{}.sorted", output.to_string_lossy()));
    sort_gxf(input, &sorted_path)?;
    let (mut records, gxf_type) = load(&sorted_path)?;

    let mut mrna_ranges: HashMap<String, (i64, i64)> = HashMap::new();
    let mut cds_ranges: HashMap<String, (i64, i64)> = HashMap::new();
    let mut exon_ranges: HashMap<String, (i64, i64)> = HashMap::new();
    let mut contain_utr_set: HashSet<String> = HashSet::new();
    for record in &mut records {
        convert_if_gtf(record, gxf_type);
        let start = parse_python_int(&record.start)?;
        let end = parse_python_int(&record.end)?;
        if MRNA_RE.is_match(&record.feature) {
            if !has_attribute(&record.attributes, "ID") {
                return Err(format!("No ID Attr for mRNA:[{}]", record.original));
            }
            let id = first_attr(&record.attributes, "ID").unwrap_or_default();
            update_range(&mut mrna_ranges, id, start, end);
        }
        if CDS_RE.is_match(&record.feature) {
            if !has_attribute(&record.attributes, "Parent") {
                return Err(format!("No Parent Attr for mRNA:[{}]", record.original));
            }
            let id = first_attr(&record.attributes, "Parent").unwrap_or_default();
            update_range(&mut cds_ranges, id, start, end);
        }
        if EXON_RE.is_match(&record.feature) {
            if !has_attribute(&record.attributes, "Parent") {
                return Err(format!("No Parent Attr for mRNA:[{}]", record.original));
            }
            let id = first_attr(&record.attributes, "Parent").unwrap_or_default();
            update_range(&mut exon_ranges, id, start, end);
        }
        if !UTR_RE.is_match(&record.feature) {
            continue;
        }
        if !has_attribute(&record.attributes, "Parent") {
            return Err(format!("No Parent Attr for mRNA:[{}]", record.original));
        }
        let id = first_attr(&record.attributes, "Parent").unwrap_or_default();
        contain_utr_set.insert(id);
    }

    let mut output_records = Vec::new();
    for record in &records {
        output_records.push(record.clone());
        if MRNA_RE.is_match(&record.feature) && has_attribute(&record.attributes, "ID") {
            let id = first_attr(&record.attributes, "ID").unwrap_or_default();
            if !contain_utr_set.contains(&id)
                && !exon_ranges.contains_key(&id)
                && mrna_ranges.contains_key(&id)
                && cds_ranges.contains_key(&id)
            {
                let mrna_range = mrna_ranges[&id];
                let cds_range = cds_ranges[&id];
                if cds_range.0 <= cds_range.1 {
                    let plus = record.strand == "+";
                    if mrna_range.0 < cds_range.0 {
                        output_records.push(fork_record(
                            &record.chr,
                            Coord::Num(mrna_range.0),
                            Coord::Num(cds_range.0 - 1),
                            utr_feature(plus, true),
                            "TBtools",
                            &record.strand,
                            &record.score,
                            &record.phase,
                            parent_attributes(&[id.clone()]),
                        ));
                    }
                    if mrna_range.1 > cds_range.1 {
                        output_records.push(fork_record(
                            &record.chr,
                            Coord::Num(cds_range.1 + 1),
                            Coord::Num(mrna_range.1),
                            utr_feature(plus, false),
                            "TBtools",
                            &record.strand,
                            &record.score,
                            &record.phase,
                            parent_attributes(&[id.clone()]),
                        ));
                    }
                }
            }
        }
        if EXON_RE.is_match(&record.feature) {
            if !has_attribute(&record.attributes, "Parent") {
                return Err(format!("No Parent Attr for mRNA:[{}]", record.original));
            }
            let id = first_attr(&record.attributes, "Parent").unwrap_or_default();
            if contain_utr_set.contains(&id) {
                continue;
            }
            let exon_start = parse_python_int(&record.start)?;
            let exon_end = parse_python_int(&record.end)?;
            let Some(&cds_range) = cds_ranges.get(&id) else {
                continue;
            };
            if exon_start >= cds_range.0 && exon_end <= cds_range.1 {
                continue;
            }
            let plus = record.strand == "+";
            let parents = attribute_values(&record.attributes, "Parent").unwrap();
            if exon_end <= cds_range.0 {
                let fork_end = if exon_end == cds_range.0 {
                    Coord::Num(cds_range.0 - 1)
                } else {
                    Coord::Text(&record.end)
                };
                output_records.push(fork_record(
                    &record.chr,
                    Coord::Text(&record.start),
                    fork_end,
                    utr_feature(plus, true),
                    "TBtools",
                    &record.strand,
                    &record.score,
                    &record.phase,
                    parent_attributes(parents),
                ));
                continue;
            }
            if exon_start >= cds_range.1 {
                let fork_start = if exon_start == cds_range.1 {
                    Coord::Num(cds_range.1 + 1)
                } else {
                    Coord::Text(&record.start)
                };
                output_records.push(fork_record(
                    &record.chr,
                    fork_start,
                    Coord::Text(&record.end),
                    utr_feature(plus, false),
                    "TBtools",
                    &record.strand,
                    &record.score,
                    &record.phase,
                    parent_attributes(parents),
                ));
                continue;
            }
            let mut dispart = false;
            if exon_start < cds_range.0 {
                dispart = true;
                output_records.push(fork_record(
                    &record.chr,
                    Coord::Text(&record.start),
                    Coord::Num(cds_range.0 - 1),
                    utr_feature(plus, true),
                    "TBtools",
                    &record.strand,
                    &record.score,
                    &record.phase,
                    parent_attributes(parents),
                ));
            }
            if exon_end > cds_range.1 {
                dispart = true;
                output_records.push(fork_record(
                    &record.chr,
                    Coord::Num(cds_range.1 + 1),
                    Coord::Text(&record.end),
                    utr_feature(plus, false),
                    "TBtools",
                    &record.strand,
                    &record.score,
                    &record.phase,
                    parent_attributes(parents),
                ));
            }
            if dispart {
                continue;
            }
            return Err(
                "Out of range, contact CJ to check this file... ccj0410@gmail.com.".to_string(),
            );
        }
        if !MRNA_RE.is_match(&record.feature) {
            continue;
        }
        if !has_attribute(&record.attributes, "ID") {
            return Err(format!("No ID Attr for mRNA:[{}]", record.original));
        }
        let id = first_attr(&record.attributes, "ID").unwrap_or_default();
        if contain_utr_set.contains(&id)
            || exon_ranges.contains_key(&id)
            || !cds_ranges.contains_key(&id)
        {
            continue;
        }
        let cds_range = cds_ranges[&id];
        let cds_start = parse_python_int(&record.start)?;
        let cds_end = parse_python_int(&record.end)?;
        if cds_start >= cds_range.0 && cds_end <= cds_range.1 {
            continue;
        }
        let plus = record.strand == "+";
        let ids = attribute_values(&record.attributes, "ID").unwrap();
        if cds_start > cds_range.0 {
            output_records.push(fork_record(
                &record.chr,
                Coord::Num(cds_range.0),
                Coord::Num(cds_start - 1),
                utr_feature(plus, true),
                "TBtools",
                &record.strand,
                &record.score,
                &record.phase,
                parent_attributes(ids),
            ));
        }
        if cds_end >= cds_range.1 {
            continue;
        }
        output_records.push(fork_record(
            &record.chr,
            Coord::Num(cds_end + 1),
            Coord::Num(cds_range.1),
            utr_feature(plus, false),
            "TBtools",
            &record.strand,
            &record.score,
            &record.phase,
            parent_attributes(ids),
        ));
    }
    write_records(output, &output_records, GxfType::Gff3, true, true)
}

fn is_range_covered(existing: Option<&Vec<(i64, i64)>>, expected: (i64, i64)) -> bool {
    let Some(existing) = existing else {
        return false;
    };
    existing
        .iter()
        .any(|exon| exon.0 <= expected.0 && exon.1 >= expected.1)
}

fn fixed_exon(input: &Path, output: &Path) -> Result<(), String> {
    let sorted_path = PathBuf::from(format!("{}.sorted", output.to_string_lossy()));
    sort_gxf(input, &sorted_path)?;
    let (mut records, gxf_type) = load(&sorted_path)?;

    let mut existing_exon_ranges: HashMap<String, Vec<(i64, i64)>> = HashMap::new();
    let mut exon_range_arr: HashMap<String, Vec<(i64, i64)>> = HashMap::new();
    for record in &mut records {
        convert_if_gtf(record, gxf_type);
        if EXON_RE.is_match(&record.feature) {
            if !has_attribute(&record.attributes, "Parent") {
                continue;
            }
            let start = parse_python_int(&record.start)?;
            let end = parse_python_int(&record.end)?;
            for parent in attribute_values(&record.attributes, "Parent").unwrap() {
                existing_exon_ranges
                    .entry(parent.clone())
                    .or_default()
                    .push((start, end));
            }
            continue;
        }
        if !(CDS_RE.is_match(&record.feature) || UTR_RE.is_match(&record.feature)) {
            continue;
        }
        let start = parse_python_int(&record.start)?;
        let end = parse_python_int(&record.end)?;
        if !has_attribute(&record.attributes, "Parent") {
            return Err(format!("No Parent Attr for mRNA:[{}]", record.original));
        }
        let mrna_id = first_attr(&record.attributes, "Parent").unwrap_or_default();
        exon_range_arr
            .entry(mrna_id)
            .or_default()
            .push((start, end));
    }

    let mut output_records = Vec::new();
    for record in &records {
        output_records.push(record.clone());
        if !MRNA_RE.is_match(&record.feature) {
            continue;
        }
        if !has_attribute(&record.attributes, "ID") {
            continue;
        }
        let mrna_id = first_attr(&record.attributes, "ID").unwrap_or_default();
        let Some(current_arr) = exon_range_arr.get_mut(&mrna_id) else {
            continue;
        };
        current_arr.sort_by_key(|range| range.0);
        let mut merged = vec![current_arr[0]];
        for range in &current_arr[1..] {
            let last = merged.last_mut().unwrap();
            if last.1 + 1 >= range.0 {
                last.1 = range.1;
            } else {
                merged.push(*range);
            }
        }
        let existing = existing_exon_ranges.get(&mrna_id);
        for expected in merged {
            if is_range_covered(existing, expected) {
                continue;
            }
            output_records.push(fork_record(
                &record.chr,
                Coord::Num(expected.0),
                Coord::Num(expected.1),
                "exon",
                "TBtools",
                &record.strand,
                ".",
                ".",
                parent_attributes(&[mrna_id.clone()]),
            ));
        }
    }
    write_records(output, &output_records, GxfType::Gff3, true, true)
}

fn fixed_gene(input: &Path, output: &Path) -> Result<(), String> {
    let sorted_path = PathBuf::from(format!("{}.sorted", output.to_string_lossy()));
    sort_gxf(input, &sorted_path)?;
    let (mut sorted_records, gxf_type) = load(&sorted_path)?;

    let mut contain_genes: HashSet<String> = HashSet::new();
    let mut gene_range_map: HashMap<String, (i64, i64)> = HashMap::new();
    for record in &mut sorted_records {
        convert_if_gtf(record, gxf_type);
        if GENE_RE.is_match(&record.feature) {
            if !has_attribute(&record.attributes, "ID") {
                continue;
            }
            for id in attribute_values(&record.attributes, "ID").unwrap() {
                contain_genes.insert(id.clone());
            }
            continue;
        }
        if !MRNA_RE.is_match(&record.feature) {
            continue;
        }
        let start = parse_python_int(&record.start)?;
        let end = parse_python_int(&record.end)?;
        let gene_id = if has_attribute(&record.attributes, "Parent") {
            first_attr(&record.attributes, "Parent").unwrap_or_default()
        } else if has_attribute(&record.attributes, "geneID") {
            first_attr(&record.attributes, "geneID").unwrap_or_default()
        } else {
            format!(
                "{}.gene",
                first_attr(&record.attributes, "ID").unwrap_or_default()
            )
        };
        update_range(&mut gene_range_map, gene_id, start, end);
    }

    let (mut records, gxf_type) = load(input)?;
    let mut output_records = Vec::new();
    for record in &mut records {
        convert_if_gtf(record, gxf_type);
        if !MRNA_RE.is_match(&record.feature) {
            output_records.push(record.clone());
            continue;
        }
        let gene_id = if has_attribute(&record.attributes, "Parent") {
            first_attr(&record.attributes, "Parent").unwrap_or_default()
        } else if has_attribute(&record.attributes, "geneID") {
            first_attr(&record.attributes, "geneID").unwrap_or_default()
        } else {
            let gene_id = format!(
                "{}.gene",
                first_attr(&record.attributes, "ID").unwrap_or_default()
            );
            set_attribute(
                &mut record.attributes,
                "Parent".to_string(),
                vec![gene_id.clone()],
            );
            gene_id
        };
        if contain_genes.contains(&gene_id) {
            output_records.push(record.clone());
            continue;
        }
        let Some(gene_range) = gene_range_map.get(&gene_id) else {
            return Err(format!("No range recorded for gene: {gene_id}"));
        };
        output_records.push(fork_record(
            &record.chr,
            Coord::Num(gene_range.0),
            Coord::Num(gene_range.1),
            "gene",
            "TBtools",
            &record.strand,
            ".",
            ".",
            vec![("ID".to_string(), vec![gene_id.clone()])],
        ));
        contain_genes.insert(gene_id);
        output_records.push(record.clone());
    }
    write_records(output, &output_records, GxfType::Gff3, true, true)
}

fn fixed_duplicated_ids(input: &Path, output: &Path) -> Result<(), String> {
    let (mut records, gxf_type) = load(input)?;
    let mut duplicated_id_count: HashMap<String, usize> = HashMap::new();
    for record in &mut records {
        convert_if_gtf(record, gxf_type);
        if !(CDS_RE.is_match(&record.feature)
            || EXON_RE.is_match(&record.feature)
            || UTR_RE.is_match(&record.feature))
        {
            continue;
        }
        if !has_attribute(&record.attributes, "ID") {
            continue;
        }
        for id in attribute_values(&record.attributes, "ID").unwrap() {
            *duplicated_id_count.entry(id.clone()).or_insert(0) += 1;
        }
    }
    if duplicated_id_count.is_empty() {
        return copy_file(input, output);
    }
    let mut unique_count = 1usize;
    for record in &mut records {
        if (CDS_RE.is_match(&record.feature)
            || EXON_RE.is_match(&record.feature)
            || UTR_RE.is_match(&record.feature))
            && has_attribute(&record.attributes, "ID")
        {
            let ids = attribute_values(&record.attributes, "ID").unwrap();
            let is_duplicated = ids
                .iter()
                .any(|id| duplicated_id_count.get(id).copied().unwrap_or(0) > 1);
            if is_duplicated {
                let mut deduplicated = Vec::new();
                for id in ids {
                    add_unique(&mut deduplicated, format!("{id}.u{unique_count}"));
                    unique_count += 1;
                }
                set_attribute(&mut record.attributes, "ID".to_string(), deduplicated);
            }
        }
    }
    write_records(output, &records, GxfType::Gff3, true, true)
}

fn check_dangling_mrna(input: &Path) -> Result<HashSet<String>, String> {
    let (mut records, gxf_type) = load(input)?;
    let mut mrna_ids: HashSet<String> = HashSet::new();
    let mut exon_parents: HashSet<String> = HashSet::new();
    for record in &mut records {
        convert_if_gtf(record, gxf_type);
        if MRNA_RE.is_match(&record.feature) {
            if !has_attribute(&record.attributes, "ID") {
                return Err(format!("No ID Attr for mRNA:[{}]", record.original));
            }
            mrna_ids.insert(first_attr(&record.attributes, "ID").unwrap_or_default());
            continue;
        }
        if !(EXON_RE.is_match(&record.feature)
            || CDS_RE.is_match(&record.feature)
            || UTR_RE.is_match(&record.feature))
        {
            continue;
        }
        if !has_attribute(&record.attributes, "Parent") {
            continue;
        }
        exon_parents.insert(first_attr(&record.attributes, "Parent").unwrap_or_default());
    }
    Ok(mrna_ids.difference(&exon_parents).cloned().collect())
}

fn split_dangling_mrna(
    input: &Path,
    normal_output: &Path,
    dangling_output: &Path,
    dangling_ids: &HashSet<String>,
) -> Result<(), String> {
    let (mut records, gxf_type) = load(input)?;
    let mut parent_genes: HashSet<String> = HashSet::new();
    for record in &mut records {
        convert_if_gtf(record, gxf_type);
        if !MRNA_RE.is_match(&record.feature) {
            continue;
        }
        if !has_attribute(&record.attributes, "ID") || !has_attribute(&record.attributes, "Parent")
        {
            continue;
        }
        let id = first_attr(&record.attributes, "ID").unwrap_or_default();
        if dangling_ids.contains(&id) {
            if let Some(parent) = first_attr(&record.attributes, "Parent") {
                parent_genes.insert(parent);
            }
        }
    }
    let mut normal_records = Vec::new();
    let mut dangling_records = Vec::new();
    for record in &records {
        let mut is_dangling = false;
        if MRNA_RE.is_match(&record.feature) {
            if has_attribute(&record.attributes, "ID") {
                let id = first_attr(&record.attributes, "ID").unwrap_or_default();
                if dangling_ids.contains(&id) {
                    is_dangling = true;
                }
            }
        } else if GENE_RE.is_match(&record.feature) {
            if has_attribute(&record.attributes, "ID") {
                let id = first_attr(&record.attributes, "ID").unwrap_or_default();
                if parent_genes.contains(&id) {
                    is_dangling = true;
                }
            }
        } else if has_attribute(&record.attributes, "Parent") {
            let parent = first_attr(&record.attributes, "Parent").unwrap_or_default();
            if dangling_ids.contains(&parent) {
                is_dangling = true;
            }
        }
        if is_dangling {
            dangling_records.push(record.clone());
        } else {
            normal_records.push(record.clone());
        }
    }
    write_records(normal_output, &normal_records, GxfType::Gff3, true, true)?;
    write_records(
        dangling_output,
        &dangling_records,
        GxfType::Gff3,
        true,
        true,
    )
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum PhaseStatus {
    Valid,
    Corrected,
    InvalidLength,
}

#[derive(Debug, Clone)]
struct PhaseCds {
    start: i64,
    end: i64,
    phase: i64,
    cds_id: String,
}

impl PhaseCds {
    fn length(&self) -> i64 {
        self.end - self.start + 1
    }
}

struct PhaseTranscript {
    strand: String,
    cds_features: Vec<PhaseCds>,
}

impl PhaseTranscript {
    fn total_cds_length(&self) -> i64 {
        self.cds_features.iter().map(PhaseCds::length).sum()
    }

    fn ordered_indices(&self) -> Vec<usize> {
        let mut indices: Vec<usize> = (0..self.cds_features.len()).collect();
        if self.strand == "+" {
            indices.sort_by(|left, right| {
                self.cds_features[*left]
                    .start
                    .cmp(&self.cds_features[*right].start)
            });
        } else {
            indices.sort_by(|left, right| {
                self.cds_features[*right]
                    .end
                    .cmp(&self.cds_features[*left].end)
            });
        }
        indices
    }
}

fn phase_parse_strand(value: &str) -> String {
    match value.chars().next() {
        Some(character @ ('+' | '-')) => character.to_string(),
        _ => "+".to_string(),
    }
}

fn phase_parse_phase(value: &str) -> i64 {
    let trimmed = value.trim();
    if value == "." || trimmed.is_empty() {
        return -1;
    }
    match parse_python_int(trimmed) {
        Ok(phase) if (0..=2).contains(&phase) => phase,
        _ => -1,
    }
}

fn phase_cds_id(record: &GxfRecord) -> String {
    if let Some(value) = first_attr(&record.attributes, "ID") {
        value
    } else {
        format!("{}:{}-{}", record.chr, record.start, record.end)
    }
}

fn phase_associated_transcript(record: &GxfRecord) -> Option<String> {
    match record.feature.as_str() {
        "mRNA" | "transcript" => first_attr(&record.attributes, "ID"),
        feature if PHASE_ASSOCIATED_CDS.contains(&feature) => {
            first_attr(&record.attributes, "Parent")
        }
        _ => None,
    }
}

fn phase_expected_phases(transcript: &PhaseTranscript, ordered: &[usize]) -> Vec<i64> {
    let mut phases = Vec::with_capacity(ordered.len());
    let mut cumulative = 0i64;
    for (index, &cds_index) in ordered.iter().enumerate() {
        if index == 0 {
            phases.push(0);
        } else {
            let remainder = cumulative % 3;
            phases.push(if remainder == 0 { 0 } else { 3 - remainder });
        }
        cumulative += transcript.cds_features[cds_index].length();
    }
    phases
}

fn phase_validate_transcript(transcript: &mut PhaseTranscript) -> PhaseStatus {
    if transcript.cds_features.is_empty() {
        return PhaseStatus::InvalidLength;
    }
    let total = transcript.total_cds_length();
    if total % 3 != 0 {
        return PhaseStatus::InvalidLength;
    }
    let ordered = transcript.ordered_indices();
    let expected = phase_expected_phases(transcript, &ordered);
    let mut has_errors = false;
    for (&cds_index, wanted) in ordered.iter().zip(expected.iter()) {
        let cds = &transcript.cds_features[cds_index];
        if cds.phase == -1 || cds.phase != *wanted {
            has_errors = true;
        }
    }
    if has_errors {
        for (&cds_index, wanted) in ordered.iter().zip(expected) {
            transcript.cds_features[cds_index].phase = wanted;
        }
        return PhaseStatus::Corrected;
    }
    PhaseStatus::Valid
}

fn phase_process(
    input: &Path,
    main_path: &Path,
    corrected_path: &Path,
    problematic_path: &Path,
) -> Result<(usize, usize, usize), String> {
    let (mut records, gxf_type) = load(input)?;
    let mut transcripts: HashMap<String, PhaseTranscript> = HashMap::new();
    let mut gene_to_transcripts: HashMap<String, Vec<String>> = HashMap::new();
    for record in &mut records {
        convert_if_gtf(record, gxf_type);
        if record.feature == "CDS" {
            let Some(parent_id) = first_attr(&record.attributes, "Parent") else {
                continue;
            };
            let strand = phase_parse_strand(&record.strand);
            let transcript =
                transcripts
                    .entry(parent_id.clone())
                    .or_insert_with(|| PhaseTranscript {
                        strand: strand.clone(),
                        cds_features: Vec::new(),
                    });
            if strand != transcript.strand {
                return Err(format!(
                    "CDS feature strand does not match transcript strand: {strand} vs {}",
                    transcript.strand
                ));
            }
            transcript.cds_features.push(PhaseCds {
                start: parse_python_int(&record.start)?,
                end: parse_python_int(&record.end)?,
                phase: phase_parse_phase(&record.phase),
                cds_id: phase_cds_id(record),
            });
            continue;
        }
        if record.feature == "mRNA" || record.feature == "transcript" {
            let transcript_id = first_attr(&record.attributes, "ID");
            let gene_id = first_attr(&record.attributes, "Parent");
            if let (Some(transcript_id), Some(gene_id)) = (transcript_id, gene_id) {
                gene_to_transcripts
                    .entry(gene_id)
                    .or_default()
                    .push(transcript_id);
            }
        }
    }

    let mut validation_results: HashMap<String, PhaseStatus> = HashMap::new();
    let transcript_ids: Vec<String> = transcripts.keys().cloned().collect();
    for transcript_id in transcript_ids {
        let status = phase_validate_transcript(transcripts.get_mut(&transcript_id).unwrap());
        validation_results.insert(transcript_id, status);
    }

    let mut genes_with_corrected_child: HashSet<String> = HashSet::new();
    let mut genes_with_problematic_child: HashSet<String> = HashSet::new();
    for (gene_id, transcript_ids) in &gene_to_transcripts {
        for transcript_id in transcript_ids {
            let Some(status) = validation_results.get(transcript_id) else {
                continue;
            };
            if *status == PhaseStatus::Corrected {
                genes_with_corrected_child.insert(gene_id.clone());
            }
            if *status == PhaseStatus::InvalidLength {
                genes_with_problematic_child.insert(gene_id.clone());
            }
        }
    }

    let mut main_records = Vec::new();
    let mut corrected_records = Vec::new();
    let mut problematic_records = Vec::new();
    let mut main_count = 0usize;
    let mut corrected_count = 0usize;
    let mut problematic_count = 0usize;
    for mut record in records {
        let transcript_id = phase_associated_transcript(&record);
        let gene_id = if record.feature == "gene" {
            first_attr(&record.attributes, "ID")
        } else {
            None
        };
        let status = transcript_id
            .as_ref()
            .and_then(|transcript_id| validation_results.get(transcript_id))
            .copied();
        if record.feature == "CDS" && status == Some(PhaseStatus::Corrected) {
            if let Some(transcript) = transcript_id
                .as_ref()
                .and_then(|transcript_id| transcripts.get(transcript_id))
            {
                let cds_id = phase_cds_id(&record);
                for cds_index in transcript.ordered_indices() {
                    let feature = &transcript.cds_features[cds_index];
                    if feature.cds_id != cds_id {
                        continue;
                    }
                    record.phase = feature.phase.to_string();
                    break;
                }
            }
        }
        main_records.push(record.clone());
        main_count += 1;
        if (transcript_id.is_some() && status == Some(PhaseStatus::Corrected))
            || gene_id
                .as_ref()
                .is_some_and(|gene_id| genes_with_corrected_child.contains(gene_id))
        {
            corrected_records.push(record.clone());
            corrected_count += 1;
        }
        if (transcript_id.is_some() && status == Some(PhaseStatus::InvalidLength))
            || gene_id
                .as_ref()
                .is_some_and(|gene_id| genes_with_problematic_child.contains(gene_id))
        {
            problematic_records.push(record);
            problematic_count += 1;
        }
    }
    write_records(main_path, &main_records, gxf_type, false, true)?;
    write_records(corrected_path, &corrected_records, gxf_type, false, true)?;
    write_records(
        problematic_path,
        &problematic_records,
        gxf_type,
        false,
        true,
    )?;
    Ok((main_count, corrected_count, problematic_count))
}

fn parse_gff3_line(line: &str) -> Result<(GxfRecord, Vec<String>), String> {
    let columns = java_split(line, "\t");
    let attributes = if columns.len() >= 9 {
        parse_gff3_attributes(&columns[8])
    } else {
        Vec::new()
    };
    let record = make_record(&columns, attributes, line.to_string())?;
    Ok((record, columns))
}

fn pretty_emit(
    node: &str,
    tree: &HashMap<String, Vec<String>>,
    node2info: &HashMap<String, String>,
    output: &mut String,
) {
    let children = tree.get(node).cloned().unwrap_or_default();
    if node == "Root" || !node2info.contains_key(node) {
        for child in children {
            if let Some(line) = node2info.get(&child) {
                output.push_str(line);
                output.push('\n');
            }
            pretty_emit(&child, tree, node2info, output);
        }
        return;
    }
    for child in children {
        if let Some(line) = node2info.get(&child) {
            output.push_str(line);
            output.push('\n');
        }
        if tree
            .get(&child)
            .is_some_and(|children| !children.is_empty())
        {
            pretty_emit(&child, tree, node2info, output);
        }
    }
}

fn write_pretty_block(block: &[String], output: &mut String) -> Result<(), String> {
    let mut tree: HashMap<String, Vec<String>> = HashMap::new();
    let mut tree_keys = Vec::new();
    let mut node2info: HashMap<String, String> = HashMap::new();
    let mut fake_count = 0usize;
    for line in block {
        let (record, _columns) = parse_gff3_line(line)?;
        let parent_name =
            first_attr(&record.attributes, "Parent").unwrap_or_else(|| "Root".to_string());
        let child_name = match first_attr(&record.attributes, "ID") {
            Some(id) if id != "null" => id,
            _ => {
                let name = format!("Node.{fake_count}");
                fake_count += 1;
                name
            }
        };
        if !tree.contains_key(&parent_name) {
            tree_keys.push(parent_name.clone());
            tree.insert(parent_name.clone(), Vec::new());
        }
        let children = tree.get_mut(&parent_name).unwrap();
        if !children.contains(&child_name) {
            children.push(child_name.clone());
        }
        node2info.insert(child_name, line.clone());
    }
    let mut all_children = HashSet::new();
    for children in tree.values() {
        all_children.extend(children.iter().cloned());
    }
    let basal_nodes: Vec<String> = java_hashset_order(&tree_keys)
        .into_iter()
        .filter(|node| !all_children.contains(node))
        .collect();
    for node in basal_nodes {
        pretty_emit(&node, &tree, &node2info, output);
    }
    Ok(())
}

fn flush_pretty_block(block: &mut Vec<String>, output: &mut String) -> Result<(), String> {
    if !block.is_empty() {
        write_pretty_block(block, output)?;
        block.clear();
    }
    Ok(())
}

fn sort_by_pretty(input: &Path, output: &Path) -> Result<(), String> {
    let pos_sorted = PathBuf::from(format!("{}.posSorted", output.to_string_lossy()));
    sort_by_pos(input, &pos_sorted)?;
    let result = (|| -> Result<(), String> {
        let (mut records, gxf_type) = load(&pos_sorted)?;
        let mut output_text = String::from("##gff-version 3\n");
        let mut pre_chr = String::new();
        let mut current_start: Option<i64> = None;
        let mut current_end: Option<i64> = None;
        let mut block: Vec<String> = Vec::new();
        for record in &mut records {
            convert_if_gtf(record, gxf_type);
            let start = parse_python_int(&record.start)?;
            let end = parse_python_int(&record.end)?;
            if (start - end).abs() > 1_000_000 && !SORT_GROUP_RE.is_match(&record.feature) {
                output_text.push_str(&record.original);
                output_text.push('\n');
                continue;
            }
            if pre_chr != record.chr && !block.is_empty() {
                flush_pretty_block(&mut block, &mut output_text)?;
                current_start = Some(start);
                current_end = Some(end);
            } else if current_end.is_none_or(|range_end| range_end < start) {
                flush_pretty_block(&mut block, &mut output_text)?;
                current_start = Some(start);
                current_end = Some(end);
            } else {
                if current_start.is_none_or(|range_start| range_start > start) {
                    current_start = Some(start);
                }
                if current_end.is_none_or(|range_end| range_end < end) {
                    current_end = Some(end);
                }
            }
            pre_chr = record.chr.clone();
            block.push(record.original.clone());
        }
        flush_pretty_block(&mut block, &mut output_text)?;
        fs::write(output, output_text).map_err(|error| error.to_string())
    })();
    let _ = fs::remove_file(&pos_sorted);
    result
}

fn replace_suffix(name: &str, replacement: &str) -> String {
    for extension in ["gff3", "gtf", "gff"] {
        let suffix = format!(".{extension}");
        if name.ends_with(&suffix) {
            let stem = &name[..name.len() - suffix.len()];
            return format!("{stem}{replacement}.{extension}");
        }
    }
    format!("{name}{replacement}.gff3")
}

fn default_dangling_path(out_path: &Path) -> PathBuf {
    let directory = out_path.parent().unwrap_or_else(|| Path::new("."));
    let name = out_path
        .file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .unwrap_or_default();
    for extension in ["gff3", "gtf", "gff"] {
        let suffix = format!(".{extension}");
        if name.ends_with(&suffix) {
            let stem = &name[..name.len() - suffix.len()];
            return directory.join(format!("{stem}.dangling.{extension}"));
        }
    }
    directory.join(format!("{name}.dangling.gff3"))
}

fn unique_temp_dir() -> PathBuf {
    let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
    std::env::temp_dir().join(format!("TBtools{}-{}.gxfFix", std::process::id(), id))
}

#[derive(Debug)]
pub(crate) struct FixStats {
    out_path: String,
    records: usize,
    dangling_path: Option<String>,
    dangling_count: usize,
    phase_corrected_path: String,
    phase_corrected_records: usize,
    phase_problematic_path: String,
    phase_problematic_records: usize,
}

pub(crate) fn fix_gxf<F: FnMut(&str)>(
    in_path: &Path,
    out_path: &Path,
    dangling_path: Option<&Path>,
    fix_repeated_prefix: bool,
    mut log: F,
) -> Result<FixStats, String> {
    let in_path = python_abspath(in_path);
    let out_path = python_abspath(out_path);
    if !in_path.is_file() {
        return Err(in_path.to_string_lossy().into_owned());
    }
    let out_dir = out_path
        .parent()
        .map(Path::to_path_buf)
        .unwrap_or_else(|| PathBuf::from("."));
    if !out_dir.as_os_str().is_empty() && !out_dir.is_dir() {
        fs::create_dir_all(&out_dir).map_err(|error| error.to_string())?;
    }

    let out_name = out_path
        .file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .unwrap_or_default();
    let corrected_path = out_dir.join(replace_suffix(&out_name, "_phase_corrected"));
    let problematic_path = out_dir.join(replace_suffix(&out_name, "_phase_problematic"));
    let dangling_path = match dangling_path {
        Some(path) => python_abspath(path),
        None => default_dangling_path(&out_path),
    };

    let temp_dir = unique_temp_dir();
    fs::create_dir_all(&temp_dir).map_err(|error| error.to_string())?;
    let mut dangling_written = false;
    let mut dangling_count = 0usize;
    let pipeline = (|| -> Result<(usize, usize, usize), String> {
        let sorted_path = temp_dir.join("sorted.gff3");
        sort_gxf(&in_path, &sorted_path)?;

        log("Check Circulized or Duplicated ID-Parent...");
        let fixed_circulized_path = temp_dir.join("fixedCirculizedID.gff3");
        check_circulized_and_duplicated_id_parent(&sorted_path, &fixed_circulized_path)?;

        let mut input_for_gene_feature = fixed_circulized_path;
        if fix_repeated_prefix {
            log("Check and Fix repeated ID prefix (e.g. colon/pipe-separated)...");
            let id_prefix_path = temp_dir.join("idPrefixFixed.gff3");
            fix_repeated_id_prefix(&input_for_gene_feature, &id_prefix_path)?;
            input_for_gene_feature = id_prefix_path;
        }

        log("Check for Gene->mRNA Features...");
        let remrna_path = temp_dir.join("remRNAFixed.gff3");
        check_usage_of_gene_feature(&input_for_gene_feature, &remrna_path)?;

        log("Check and Fix mRNA Features...");
        let mrna_path = temp_dir.join("mRNAFixed.gff3");
        recall_mrna(&remrna_path, &mrna_path)?;

        log("Check and Fix UTR Features...");
        let utr_path = temp_dir.join("utrFixed.gff3");
        fixed_utr(&mrna_path, &utr_path)?;

        log("Check and Fix exon Features...");
        let exon_path = temp_dir.join("exonFixed.gff3");
        fixed_exon(&utr_path, &exon_path)?;

        log("Check and Fix gene Features...");
        let gene_path = temp_dir.join("geneFixed.gff3");
        fixed_gene(&exon_path, &gene_path)?;

        log("Check and Fix Duplicated IDs of CDS and Exon...");
        let deduplicated_path = temp_dir.join("deDup.gff3");
        fixed_duplicated_ids(&gene_path, &deduplicated_path)?;

        log("Check dangling mRNA features");
        let dangling_ids = check_dangling_mrna(&deduplicated_path)?;
        dangling_count = dangling_ids.len();
        let mut deduplicated_path = deduplicated_path;
        if !dangling_ids.is_empty() {
            let normal_path = temp_dir.join("normal.gff3");
            split_dangling_mrna(
                &deduplicated_path,
                &normal_path,
                &dangling_path,
                &dangling_ids,
            )?;
            deduplicated_path = normal_path;
            dangling_written = true;
            let basename = dangling_path
                .file_name()
                .map(|name| name.to_string_lossy().into_owned())
                .unwrap_or_default();
            log(&format!(
                "Found {} dangling mRNA features. Separated to: {basename}",
                dangling_ids.len()
            ));
        }

        log("Check and Fix CDS Phase...");
        let phase_fixed_path = temp_dir.join("phaseFixed.gff3");
        let counts = phase_process(
            &deduplicated_path,
            &phase_fixed_path,
            &corrected_path,
            &problematic_path,
        )?;

        log("Sorting GFF3 File...");
        sort_by_pretty(&phase_fixed_path, &out_path)?;
        Ok(counts)
    })();
    let _ = fs::remove_dir_all(&temp_dir);
    let (main_count, corrected_count, problematic_count) = pipeline?;

    Ok(FixStats {
        out_path: out_path.to_string_lossy().into_owned(),
        records: main_count,
        dangling_path: if dangling_written {
            Some(dangling_path.to_string_lossy().into_owned())
        } else {
            None
        },
        dangling_count,
        phase_corrected_path: corrected_path.to_string_lossy().into_owned(),
        phase_corrected_records: corrected_count,
        phase_problematic_path: problematic_path.to_string_lossy().into_owned(),
        phase_problematic_records: problematic_count,
    })
}

fn input_stem(input: &str) -> String {
    Path::new(input)
        .file_stem()
        .map(|stem| stem.to_string_lossy().into_owned())
        .unwrap_or_default()
}

fn resolve_output_path(input: &str, output: &str) -> String {
    let derived = format!("{}.fixed.gff3", input_stem(input));
    if !output.is_empty() {
        if Path::new(output).is_dir() {
            return Path::new(output)
                .join(&derived)
                .to_string_lossy()
                .into_owned();
        }
        return output.to_string();
    }
    let input_path = Path::new(input);
    let parent = input_path
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    parent.join(derived).to_string_lossy().into_owned()
}

fn python_bool(value: bool) -> &'static str {
    if value { "True" } else { "False" }
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GXF Fix page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_gxf_entry")?;
    let input_browse_btn = widget::<gtk::Button>(builder, "input_gxf_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_gxf_entry")?;
    let output_browse_btn = widget::<gtk::Button>(builder, "output_gxf_btn")?;
    let fix_prefix_check = widget::<gtk::CheckButton>(builder, "fix_prefix_check")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_file_chooser(
        &input_browse_btn,
        &input_entry,
        window,
        ChooserMode::OpenFile,
        "Select Input GXF File",
    );
    bind_file_chooser(
        &output_browse_btn,
        &output_entry,
        window,
        ChooserMode::SaveFile,
        "Save Fixed GFF3 File",
    );
    attach_input_drop(&input_entry);
    attach_output_drop(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_entry_for_run = input_entry.clone();
    let output_entry_for_run = output_entry.clone();
    let fix_prefix_for_run = fix_prefix_check.clone();
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    run_button.connect_clicked(move |_| {
        let in_path = input_entry_for_run.text().trim().to_string();
        let out_entry = output_entry_for_run.text().trim().to_string();
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_for_run,
                &format!(
                    "[GXFFix] Error: input GXF file not found: {}",
                    if in_path.is_empty() {
                        "(not set)"
                    } else {
                        &in_path
                    }
                ),
            );
            return;
        }
        let out_path = resolve_output_path(&in_path, &out_entry);
        let fix_prefix = fix_prefix_for_run.is_active();
        append_log(
            &log_for_run,
            &format!("[GXFFix] Starting: {in_path} -> {out_path}"),
        );
        append_log(
            &log_for_run,
            &format!(
                "[GXFFix] Remove repeated ID prefix: {}",
                python_bool(fix_prefix)
            ),
        );

        let input_for_worker = PathBuf::from(&in_path);
        let output_for_worker = PathBuf::from(&out_path);
        let log_for_update = log_for_run.clone();
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        let input_for_done = in_path;
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                fix_gxf(
                    &input_for_worker,
                    &output_for_worker,
                    None,
                    fix_prefix,
                    |message| {
                        let _ = logs.send(message.to_string());
                    },
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(
                        &log_for_done,
                        &format!("[GXFFix] Finished: {} record(s) written.", stats.records),
                    );
                    append_log(
                        &log_for_done,
                        &format!("[GXFFix] Output: {}", stats.out_path),
                    );
                    if let Some(dangling_path) = &stats.dangling_path {
                        append_log(
                            &log_for_done,
                            &format!(
                                "[GXFFix] Dangling mRNAs ({}): {dangling_path}",
                                stats.dangling_count
                            ),
                        );
                    }
                    append_log(
                        &log_for_done,
                        &format!(
                            "[GXFFix] Phase extras: {}, {}",
                            stats.phase_corrected_path, stats.phase_problematic_path
                        ),
                    );
                    let mut result = format!(
                        "# GXF Fix\nInput: {input_for_done}\nOutput (GFF3): {}\nRecords: {}\nRemove repeated ID prefix: {}\nDangling mRNAs: {}\nDangling output: {}\nPhase-corrected records: {}\nPhase-problematic records: {}\n\nExtra files:\n  {}\n  {}\n",
                        stats.out_path,
                        stats.records,
                        python_bool(fix_prefix),
                        stats.dangling_count,
                        stats
                            .dangling_path
                            .as_deref()
                            .unwrap_or("(none)"),
                        stats.phase_corrected_records,
                        stats.phase_problematic_records,
                        stats.phase_corrected_path,
                        stats.phase_problematic_path
                    );
                    if let Some(dangling_path) = &stats.dangling_path {
                        result.push_str(&format!("  {dangling_path}\n"));
                    }
                    set_result(&result_for_done, &result);
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[GXFFix] Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# GXF Fix\n\nError:\n{error}\n"),
                    );
                }
            },
        );
    });

    Ok(())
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

fn attach_input_drop(entry: &gtk::Entry) {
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
        if path.is_dir() {
            return false;
        }
        drop_entry.set_text(&path.to_string_lossy());
        true
    });
    entry.add_controller(target);
}

fn attach_output_drop(entry: &gtk::Entry) {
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
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_path(name: &str) -> PathBuf {
        let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
        std::env::temp_dir().join(format!(
            "gntools-rs-gxf-fix-{}-{}-{}",
            std::process::id(),
            id,
            name
        ))
    }

    fn assert_stage(
        name: &str,
        input: &str,
        expected: &str,
        stage: fn(&Path, &Path) -> Result<(), String>,
    ) {
        let root = temp_path(name);
        std::fs::create_dir_all(&root).unwrap();
        let input_path = root.join(format!("{name}.in.gff3"));
        let output_path = root.join("out.gff3");
        std::fs::write(&input_path, input).unwrap();
        stage(&input_path, &output_path).unwrap();
        assert_eq!(std::fs::read_to_string(&output_path).unwrap(), expected);
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn stage_outputs_match_python() {
        assert_stage(
            "repeated_prefix",
            include_str!("../../tests/fixtures/gxf_fix/repeated_prefix.in.gff3"),
            include_str!("../../tests/fixtures/gxf_fix/repeated_prefix.out.gff3"),
            fix_repeated_id_prefix,
        );
        assert_stage(
            "recall",
            include_str!("../../tests/fixtures/gxf_fix/recall.in.gff3"),
            include_str!("../../tests/fixtures/gxf_fix/recall.out.gff3"),
            recall_mrna,
        );
        assert_stage(
            "utr",
            include_str!("../../tests/fixtures/gxf_fix/utr.in.gff3"),
            include_str!("../../tests/fixtures/gxf_fix/utr.out.gff3"),
            fixed_utr,
        );
        assert_stage(
            "exon",
            include_str!("../../tests/fixtures/gxf_fix/exon.in.gff3"),
            include_str!("../../tests/fixtures/gxf_fix/exon.out.gff3"),
            fixed_exon,
        );
        assert_stage(
            "gene",
            include_str!("../../tests/fixtures/gxf_fix/gene.in.gff3"),
            include_str!("../../tests/fixtures/gxf_fix/gene.out.gff3"),
            fixed_gene,
        );
        assert_stage(
            "dup",
            include_str!("../../tests/fixtures/gxf_fix/dup.in.gff3"),
            include_str!("../../tests/fixtures/gxf_fix/dup.out.gff3"),
            fixed_duplicated_ids,
        );
        assert_stage(
            "pretty",
            include_str!("../../tests/fixtures/gxf_fix/pretty.in.gff3"),
            include_str!("../../tests/fixtures/gxf_fix/pretty.out.gff3"),
            sort_by_pretty,
        );
    }

    #[test]
    fn dangling_and_phase_stages_match_python() {
        let root = temp_path("dangling");
        std::fs::create_dir_all(&root).unwrap();
        let input_path = root.join("dangling.in.gff3");
        let normal_path = root.join("normal.gff3");
        let dangling_path = root.join("dangling.gff3");
        std::fs::write(
            &input_path,
            include_str!("../../tests/fixtures/gxf_fix/dangling.in.gff3"),
        )
        .unwrap();
        let ids = check_dangling_mrna(&input_path).unwrap();
        assert_eq!(ids.len(), 2);
        assert!(ids.contains("t1"));
        assert!(ids.contains("t2"));
        split_dangling_mrna(&input_path, &normal_path, &dangling_path, &ids).unwrap();
        assert_eq!(
            std::fs::read_to_string(&normal_path).unwrap(),
            include_str!("../../tests/fixtures/gxf_fix/dangling.normal.gff3")
        );
        assert_eq!(
            std::fs::read_to_string(&dangling_path).unwrap(),
            include_str!("../../tests/fixtures/gxf_fix/dangling.dangling.gff3")
        );
        let _ = std::fs::remove_dir_all(root);

        let root = temp_path("phase");
        std::fs::create_dir_all(&root).unwrap();
        let input_path = root.join("phase.in.gff3");
        let main_path = root.join("main.gff3");
        let corrected_path = root.join("corrected.gff3");
        let problematic_path = root.join("problematic.gff3");
        std::fs::write(
            &input_path,
            include_str!("../../tests/fixtures/gxf_fix/phase.in.gff3"),
        )
        .unwrap();
        let counts =
            phase_process(&input_path, &main_path, &corrected_path, &problematic_path).unwrap();
        assert_eq!(counts, (17, 5, 4));
        assert_eq!(
            std::fs::read_to_string(&main_path).unwrap(),
            include_str!("../../tests/fixtures/gxf_fix/phase.main.gff3")
        );
        assert_eq!(
            std::fs::read_to_string(&corrected_path).unwrap(),
            include_str!("../../tests/fixtures/gxf_fix/phase.corrected.gff3")
        );
        assert_eq!(
            std::fs::read_to_string(&problematic_path).unwrap(),
            include_str!("../../tests/fixtures/gxf_fix/phase.problematic.gff3")
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn full_pipelines_match_python() {
        let root = temp_path("full");
        std::fs::create_dir_all(&root).unwrap();
        let input_path = root.join("full.in.gff3");
        let output_path = root.join("full.fixed.gff3");
        std::fs::write(
            &input_path,
            include_str!("../../tests/fixtures/gxf_fix/full.in.gff3"),
        )
        .unwrap();
        let mut logs = Vec::new();
        let stats = fix_gxf(&input_path, &output_path, None, true, |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(&output_path).unwrap(),
            include_str!("../../tests/fixtures/gxf_fix/full.fixed.gff3")
        );
        assert_eq!(
            std::fs::read_to_string(&stats.phase_corrected_path).unwrap(),
            include_str!("../../tests/fixtures/gxf_fix/full.fixed_phase_corrected.gff3")
        );
        assert_eq!(
            std::fs::read_to_string(&stats.phase_problematic_path).unwrap(),
            include_str!("../../tests/fixtures/gxf_fix/full.fixed_phase_problematic.gff3")
        );
        assert_eq!(
            std::fs::read_to_string(stats.dangling_path.as_ref().unwrap()).unwrap(),
            include_str!("../../tests/fixtures/gxf_fix/full.fixed.dangling.gff3")
        );
        assert_eq!(
            format!(
                "records={}\ncorrected={}\nproblematic={}\ndangling_count={}\n",
                stats.records,
                stats.phase_corrected_records,
                stats.phase_problematic_records,
                stats.dangling_count
            ),
            include_str!("../../tests/fixtures/gxf_fix/full.stats.txt")
        );
        assert_eq!(
            logs,
            [
                "Check Circulized or Duplicated ID-Parent...",
                "Check and Fix repeated ID prefix (e.g. colon/pipe-separated)...",
                "Check for Gene->mRNA Features...",
                "Check and Fix mRNA Features...",
                "Check and Fix UTR Features...",
                "Check and Fix exon Features...",
                "Check and Fix gene Features...",
                "Check and Fix Duplicated IDs of CDS and Exon...",
                "Check dangling mRNA features",
                "Found 1 dangling mRNA features. Separated to: full.fixed.dangling.gff3",
                "Check and Fix CDS Phase...",
                "Sorting GFF3 File...",
            ]
        );
        let _ = std::fs::remove_dir_all(root);

        let root = temp_path("gtf");
        std::fs::create_dir_all(&root).unwrap();
        let input_path = root.join("gtf.in.gtf");
        let output_path = root.join("gtf.fixed.gff3");
        std::fs::write(
            &input_path,
            include_str!("../../tests/fixtures/gxf_fix/gtf.in.gtf"),
        )
        .unwrap();
        let stats = fix_gxf(&input_path, &output_path, None, true, |_| {}).unwrap();
        assert_eq!(
            std::fs::read_to_string(&output_path).unwrap(),
            include_str!("../../tests/fixtures/gxf_fix/gtf.fixed.gff3")
        );
        assert_eq!(
            std::fs::read_to_string(&stats.phase_corrected_path).unwrap(),
            include_str!("../../tests/fixtures/gxf_fix/gtf.fixed_phase_corrected.gff3")
        );
        assert_eq!(
            std::fs::read_to_string(&stats.phase_problematic_path).unwrap(),
            include_str!("../../tests/fixtures/gxf_fix/gtf.fixed_phase_problematic.gff3")
        );
        assert_eq!(
            format!(
                "records={}\ncorrected={}\nproblematic={}\ndangling_count={}\n",
                stats.records,
                stats.phase_corrected_records,
                stats.phase_problematic_records,
                stats.dangling_count
            ),
            include_str!("../../tests/fixtures/gxf_fix/gtf.stats.txt")
        );
        assert_eq!(stats.dangling_path, None);
        assert!(!root.join("gtf.fixed.dangling.gff3").exists());
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn edge_cases_match_python() {
        let root = temp_path("edges");
        std::fs::create_dir_all(&root).unwrap();

        let circular_input = root.join("circular.gff3");
        let circular_output = root.join("circular.out.gff3");
        std::fs::write(
            &circular_input,
            "chr1\tsrc\tmRNA\t1\t10\t.\t+\t.\tID=t1;Parent=t1\n",
        )
        .unwrap();
        check_circulized_and_duplicated_id_parent(&circular_input, &circular_output).unwrap();
        assert_eq!(
            std::fs::read_to_string(&circular_output).unwrap(),
            "##gff-version 3\nchr1\tsrc\tmRNA\t1\t10\t.\t+\t.\tID=t1;Parent=t1.gene\n"
        );

        let duplicate_input = root.join("duplicate.gff3");
        let duplicate_output = root.join("duplicate.out.gff3");
        std::fs::write(
            &duplicate_input,
            "chr1\tsrc\tmRNA\t1\t10\t.\t+\t.\tID=t1\nchr1\tsrc\tmRNA\t20\t30\t.\t+\t.\tID=t1\n",
        )
        .unwrap();
        assert_eq!(
            check_circulized_and_duplicated_id_parent(&duplicate_input, &duplicate_output)
                .unwrap_err(),
            "\n============================================\nDuplicated Transcript ID:[chr1\tsrc\tmRNA\t20\t30\t.\t+\t.\tID=t1]\n=======================================\n"
        );
        assert_eq!(
            std::fs::read_to_string(&duplicate_output).unwrap(),
            "##gff-version 3\nchr1\tsrc\tmRNA\t1\t10\t.\t+\t.\tID=t1\nchr1\tsrc\tmRNA\t20\t30\t.\t+\t.\tID=t1\n"
        );

        let no_mrna_input = root.join("nomrna.gff3");
        let no_mrna_output = root.join("nomrna.out.gff3");
        std::fs::write(
            &no_mrna_input,
            "##gff-version 3\nchr1\tsrc\tgene\t1\t10\t.\t+\t.\tID=g1\nchr1\tsrc\texon\t1\t5\t.\t+\t.\tID=e1;Parent=t1\n",
        )
        .unwrap();
        check_usage_of_gene_feature(&no_mrna_input, &no_mrna_output).unwrap();
        assert_eq!(
            std::fs::read_to_string(&no_mrna_output).unwrap(),
            "##gff-version 3\nchr1\tsrc\texon\t1\t5\t.\t+\t.\tID=e1;Parent=t1\n"
        );
        let with_mrna_input = root.join("withmrna.gff3");
        let with_mrna_output = root.join("withmrna.out.gff3");
        std::fs::write(
            &with_mrna_input,
            "chr1\tsrc\tgene\t1\t10\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t1\t10\t.\t+\t.\tID=t1;Parent=g1\n",
        )
        .unwrap();
        check_usage_of_gene_feature(&with_mrna_input, &with_mrna_output).unwrap();
        assert_eq!(
            std::fs::read_to_string(&with_mrna_output).unwrap(),
            "chr1\tsrc\tgene\t1\t10\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t1\t10\t.\t+\t.\tID=t1;Parent=g1\n"
        );

        let strand_input = root.join("strand.gff3");
        std::fs::write(
            &strand_input,
            "chr1\tsrc\tmRNA\t1\t10\t.\t+\t.\tID=t1\nchr1\tsrc\tCDS\t1\t3\t.\t+\t0\tParent=t1\nchr1\tsrc\tCDS\t4\t6\t.\t-\t0\tParent=t1\n",
        )
        .unwrap();
        assert_eq!(
            phase_process(
                &strand_input,
                &root.join("strand.main"),
                &root.join("strand.corrected"),
                &root.join("strand.problematic"),
            )
            .unwrap_err(),
            "CDS feature strand does not match transcript strand: - vs +"
        );

        let sort_input = root.join("sort.gff3");
        let sort_output = root.join("sort.out.gff3");
        std::fs::write(
            &sort_input,
            "##gff-version 3\n# c\nchr1\tsrc\tgene\t20\t10\t.\t+\t.\tID=g1\n\n##FASTA\n>x\nACGT\nchr2\tsrc\tgene\t1\t2\t.\t+\t.\tID=g2\n",
        )
        .unwrap();
        sort_gxf(&sort_input, &sort_output).unwrap();
        assert_eq!(
            std::fs::read_to_string(&sort_output).unwrap(),
            "chr1\tsrc\tgene\t10\t20\t.\t+\t.\tID=g1\n"
        );
        let _ = std::fs::remove_dir_all(root);
    }
}
