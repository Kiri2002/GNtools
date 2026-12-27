use std::fs::File;
use std::io::Write;
use std::path::Path;

use num_bigint::BigInt;

use super::python_unicode::is_alnum;
use super::table_cast::{py_splitlines, python_repr};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GxfType {
    Gff3,
    Gtf,
}

impl GxfType {
    pub fn name(self) -> &'static str {
        match self {
            Self::Gff3 => "GFF3",
            Self::Gtf => "GTF",
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct GxfRecord {
    pub chr: String,
    pub source: String,
    pub feature: String,
    pub start: String,
    pub end: String,
    pub score: String,
    pub strand: String,
    pub phase: String,
    pub attributes: Vec<(String, Vec<String>)>,
    pub original: String,
}

pub fn read_gxf_text(path: &Path) -> Result<String, String> {
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

pub fn detect_gxf_type(text: &str) -> Option<GxfType> {
    for line in py_splitlines(text) {
        if line.is_empty() || line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 9 {
            continue;
        }
        let first_flag = columns[8].split(';').next().unwrap_or("");
        return Some(if first_flag.contains('=') {
            GxfType::Gff3
        } else {
            GxfType::Gtf
        });
    }
    None
}

fn add_unique(values: &mut Vec<String>, value: String) {
    if !values.contains(&value) {
        values.push(value);
    }
}

pub(crate) fn set_attribute(
    attributes: &mut Vec<(String, Vec<String>)>,
    key: String,
    values: Vec<String>,
) {
    if let Some((_, existing)) = attributes
        .iter_mut()
        .find(|(existing_key, _)| *existing_key == key)
    {
        *existing = values;
    } else {
        attributes.push((key, values));
    }
}

pub(crate) fn parse_gff3_attributes(attribute: &str) -> Vec<(String, Vec<String>)> {
    let attribute =
        if attribute.starts_with('"') && attribute.ends_with('"') && attribute.len() >= 2 {
            &attribute[1..attribute.len() - 1]
        } else {
            attribute
        };
    let mut attributes: Vec<(String, Vec<String>)> = Vec::new();
    let mut previous = String::new();
    for chunk in attribute.split(';') {
        if chunk.is_empty() {
            continue;
        }
        if let Some((name, value)) = chunk.split_once('=') {
            let name = name.trim().to_string();
            let mut values = Vec::new();
            for item in value.split(',') {
                add_unique(&mut values, item.trim().to_string());
            }
            set_attribute(&mut attributes, name.clone(), values);
            previous = name;
        } else if !previous.is_empty()
            && attributes
                .iter()
                .any(|(existing_key, _)| *existing_key == previous)
        {
            if let Some((_, values)) = attributes
                .iter_mut()
                .find(|(existing_key, _)| *existing_key == previous)
            {
                add_unique(values, chunk.to_string());
            }
        }
    }
    attributes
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

fn parse_gtf_attributes(attribute: &str) -> Vec<(String, Vec<String>)> {
    let mut attributes: Vec<(String, Vec<String>)> = Vec::new();
    for chunk in split_gtf_chunks(attribute) {
        let chunk = chunk.trim();
        if chunk.is_empty() {
            continue;
        }
        let Some((key, value)) = chunk.split_once(' ') else {
            continue;
        };
        if value.is_empty() {
            continue;
        }
        let value = value.strip_prefix('"').unwrap_or(value);
        let value = value.strip_suffix('"').unwrap_or(value);
        set_attribute(&mut attributes, key.to_string(), vec![value.to_string()]);
    }
    attributes
}

fn parse_python_float(value: &str) -> Result<f64, String> {
    super::python_numeric::parse_python_float(value)
        .ok_or_else(|| format!("could not convert string to float: {}", python_repr(value)))
}

pub fn parse_python_int(value: &str) -> Result<i64, String> {
    super::python_numeric::parse_python_int_i64(value).ok_or_else(|| {
        format!(
            "invalid literal for int() with base 10: {}",
            python_repr(value)
        )
    })
}

pub fn parse_python_bigint(value: &str) -> Result<BigInt, String> {
    super::python_numeric::parse_python_bigint(value).ok_or_else(|| {
        format!(
            "invalid literal for int() with base 10: {}",
            python_repr(value)
        )
    })
}

pub fn parse_gxf_records(text: &str, gxf_type: GxfType) -> Result<Vec<GxfRecord>, String> {
    let mut records = Vec::new();
    for line in py_splitlines(text) {
        if line.is_empty() || line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 8 {
            continue;
        }
        let start = columns[3];
        let end = columns[4];
        if start.is_empty() || end.is_empty() {
            continue;
        }
        let start_value = parse_python_float(start)?;
        let end_value = parse_python_float(end)?;
        let (start, end) = if start_value > end_value {
            (end, start)
        } else {
            (start, end)
        };
        let attributes = if columns.len() >= 9 {
            match gxf_type {
                GxfType::Gff3 => parse_gff3_attributes(columns[8]),
                GxfType::Gtf => parse_gtf_attributes(columns[8]),
            }
        } else {
            Vec::new()
        };
        records.push(GxfRecord {
            chr: columns[0].to_string(),
            source: columns[1].to_string(),
            feature: columns[2].to_string(),
            start: start.to_string(),
            end: end.to_string(),
            score: columns[5].to_string(),
            strand: columns[6].to_string(),
            phase: columns[7].to_string(),
            attributes,
            original: line.to_string(),
        });
    }
    Ok(records)
}

pub(crate) fn pop_attribute(
    attributes: &mut Vec<(String, Vec<String>)>,
    key: &str,
) -> Option<Vec<String>> {
    let index = attributes
        .iter()
        .position(|(attribute_key, _)| attribute_key == key)?;
    Some(attributes.remove(index).1)
}

fn append_unique(values: &mut Vec<String>, additions: Vec<String>) {
    for value in additions {
        add_unique(values, value);
    }
}

pub(crate) fn set_parent_values(attributes: &mut Vec<(String, Vec<String>)>, values: Vec<String>) {
    if let Some((_, existing)) = attributes.iter_mut().find(|(key, _)| key == "Parent") {
        append_unique(existing, values);
    } else {
        attributes.push(("Parent".to_string(), values));
    }
}

fn contains_ci(text: &str, needle: &str) -> bool {
    text.to_ascii_lowercase().contains(needle)
}

fn has_transcript_word(text: &str) -> bool {
    let lower = text.to_ascii_lowercase();
    let mut offset = 0usize;
    while let Some(found) = lower[offset..].find("transcript") {
        let end = offset + found + "transcript".len();
        let boundary = match lower[end..].chars().next() {
            Some(character) => !(is_alnum(character) || character == '_'),
            None => true,
        };
        if boundary {
            return true;
        }
        offset = offset + found + 1;
    }
    false
}

fn starts_or_ends_with_codon(feature: &str, word: &str) -> bool {
    contains_ci(feature, word)
}

pub fn gtf_to_gff(record: &mut GxfRecord) {
    let feature = record.feature.clone();
    if feature.eq_ignore_ascii_case("gene") {
        if let Some(values) = pop_attribute(&mut record.attributes, "gene_id") {
            set_attribute(&mut record.attributes, "ID".to_string(), values);
        }
        return;
    }
    if contains_ci(&feature, "mrna") || has_transcript_word(&feature) {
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
    let is_exon = contains_ci(&feature, "exon");
    let is_cds = contains_ci(&feature, "cds");
    let is_utr = contains_ci(&feature, "utr");
    if !(is_exon
        || is_cds
        || is_utr
        || starts_or_ends_with_codon(&feature, "stop_codon")
        || starts_or_ends_with_codon(&feature, "start_codon"))
    {
        return;
    }
    if let Some(values) = pop_attribute(&mut record.attributes, "transcript_id") {
        set_attribute(&mut record.attributes, "Parent".to_string(), values);
    } else if is_exon {
        if let Some(values) = pop_attribute(&mut record.attributes, "transcriptId") {
            set_attribute(&mut record.attributes, "Parent".to_string(), values);
        }
    } else if is_cds {
        if let Some(values) = pop_attribute(&mut record.attributes, "proteinId") {
            set_attribute(&mut record.attributes, "Parent".to_string(), values);
        }
    } else if let Some(values) = pop_attribute(&mut record.attributes, "transcriptId") {
        set_attribute(&mut record.attributes, "Parent".to_string(), values);
    } else if let Some(values) = pop_attribute(&mut record.attributes, "proteinId") {
        set_attribute(&mut record.attributes, "Parent".to_string(), values);
    } else if let Some(values) = pop_attribute(&mut record.attributes, "name") {
        set_parent_values(&mut record.attributes, values);
    }
}

fn record_columns(record: &GxfRecord) -> Vec<&str> {
    vec![
        &record.chr,
        &record.source,
        &record.feature,
        &record.start,
        &record.end,
        &record.score,
        &record.strand,
        &record.phase,
    ]
}

pub(crate) fn format_gff3_record(record: &GxfRecord) -> String {
    let columns = record_columns(record).join("\t");
    let chunks: Vec<String> = record
        .attributes
        .iter()
        .map(|(key, values)| format!("{key}={}", values.join(",")))
        .collect();
    let mut attributes = chunks.join(";");
    while attributes.ends_with('\t') {
        attributes.pop();
    }
    format!("{columns}\t{attributes}")
}

fn format_gtf_record(record: &GxfRecord, quoted: bool) -> String {
    let columns = record_columns(record).join("\t");
    let chunks: Vec<String> = record
        .attributes
        .iter()
        .map(|(key, values)| {
            let value = values.join(",");
            if quoted {
                format!("{key} \"{value}\";")
            } else {
                format!("{key} {value};")
            }
        })
        .collect();
    let mut joined = chunks.concat();
    if joined.ends_with(';') {
        joined.pop();
    }
    format!("{columns}\t{joined}")
}

fn format_record(record: &GxfRecord, gxf_type: GxfType, quoted: bool) -> String {
    match gxf_type {
        GxfType::Gff3 => format_gff3_record(record),
        GxfType::Gtf => format_gtf_record(record, quoted),
    }
}

pub fn write_records(
    path: &Path,
    records: &[GxfRecord],
    gxf_type: GxfType,
    header: bool,
    quoted: bool,
) -> Result<(), String> {
    let mut file = File::create(path).map_err(|error| error.to_string())?;
    if header && gxf_type == GxfType::Gff3 {
        file.write_all(b"##gff-version 3\n")
            .map_err(|error| error.to_string())?;
    }
    for record in records {
        let line = format_record(record, gxf_type, quoted);
        file.write_all(line.as_bytes())
            .map_err(|error| error.to_string())?;
        file.write_all(b"\n").map_err(|error| error.to_string())?;
    }
    Ok(())
}
