use std::cell::{Cell, RefCell};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::rc::Rc;
use std::sync::LazyLock;

use gtk::glib;
use gtk::prelude::*;
use num_bigint::BigInt;
use regex::Regex;

use super::RunState;
use super::gxf_io::{GxfType, detect_gxf_type, parse_python_bigint, read_gxf_text};
use super::python_numeric::{bigint_is_negative, bigint_is_positive, bigint_is_zero};
use super::sequence_manipulate::{decode_utf8_ignore, python_abspath};
use super::table_cast::{py_splitlines, python_repr};

static SANITIZE_TAG_RE: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"[^A-Za-z0-9._-]+").unwrap());

#[derive(Clone, Debug)]
struct PositionRecord {
    chrom: String,
    feature: String,
    start: BigInt,
    end: BigInt,
    strand: String,
    attrs: Vec<(String, Vec<String>)>,
}

#[derive(Default)]
struct ExtractUiState {
    initialized: bool,
    initialized_path: Option<String>,
    gff_format: Option<GxfType>,
    feature_attrs: Vec<(String, Vec<String>)>,
}

#[derive(Debug)]
struct FeatureInventory {
    file_type: GxfType,
    feature_attrs: Vec<(String, Vec<String>)>,
    record_count: usize,
}

#[derive(Clone)]
struct Group {
    chrom: String,
    id: String,
    id_attr: String,
    features: Vec<PositionRecord>,
}

#[derive(Clone, Debug)]
struct ExtractOptions {
    max_counts: Option<BigInt>,
    min_counts: Option<BigInt>,
    upstream: BigInt,
    downstream: BigInt,
    retain_attrs: bool,
    retain_only: bool,
}

#[allow(dead_code)]
#[derive(Debug)]
struct SequenceExtractStats {
    extracted: usize,
    filtered: usize,
    missing_attribute: usize,
    missing_chrom_groups: usize,
    invalid: usize,
    truncated: bool,
    total_groups: usize,
    result_text: String,
    message: String,
}

fn set_attr(attrs: &mut Vec<(String, Vec<String>)>, key: &str, values: Vec<String>) {
    if let Some((_, existing)) = attrs
        .iter_mut()
        .find(|(existing_key, _)| existing_key == key)
    {
        *existing = values;
    } else {
        attrs.push((key.to_string(), values));
    }
}

fn append_unique(values: &mut Vec<String>, additions: &[String]) {
    for value in additions {
        if !values.contains(value) {
            values.push(value.clone());
        }
    }
}

fn parse_gff3_attrs(attribute: &str) -> Vec<(String, Vec<String>)> {
    let attribute =
        if attribute.starts_with('"') && attribute.ends_with('"') && attribute.len() >= 2 {
            &attribute[1..attribute.len() - 1]
        } else {
            attribute
        };
    let mut attrs: Vec<(String, Vec<String>)> = Vec::new();
    let mut previous_key: Option<String> = None;
    for part in attribute.split(';') {
        if part.is_empty() {
            continue;
        }
        if let Some((key, value_text)) = part.split_once('=') {
            let key = key.trim();
            if key.is_empty() {
                continue;
            }
            let mut values = Vec::new();
            for value in value_text.split(',') {
                let value = value.trim().to_string();
                if !values.contains(&value) {
                    values.push(value);
                }
            }
            set_attr(&mut attrs, key, values);
            previous_key = Some(key.to_string());
        } else if let Some(previous) = &previous_key {
            if let Some((_, values)) = attrs
                .iter_mut()
                .find(|(existing_key, _)| existing_key == previous)
            {
                let value = part.trim().to_string();
                if !values.contains(&value) {
                    values.push(value);
                }
            }
        }
    }
    attrs
}

fn split_gtf_fields(attribute: &str) -> Vec<String> {
    let mut fields = Vec::new();
    let mut buffer = String::new();
    let mut in_quotes = false;
    for character in attribute.chars() {
        if character == '"' {
            in_quotes = !in_quotes;
            buffer.push(character);
        } else if character == ';' && !in_quotes {
            fields.push(std::mem::take(&mut buffer));
        } else {
            buffer.push(character);
        }
    }
    if !buffer.is_empty() {
        fields.push(buffer);
    }
    fields
}

fn parse_gtf_attrs(attribute: &str) -> Vec<(String, Vec<String>)> {
    let mut attrs = Vec::new();
    for field in split_gtf_fields(attribute) {
        let field = field.trim();
        if field.is_empty() {
            continue;
        }
        let Some(index) = field.find(char::is_whitespace) else {
            continue;
        };
        let key = &field[..index];
        let mut value = field[index..].trim().to_string();
        if value.starts_with('"') && value.ends_with('"') && value.len() >= 2 {
            value = value[1..value.len() - 1].to_string();
        }
        set_attr(&mut attrs, key, vec![value]);
    }
    attrs
}

fn parse_records_with_type(text: &str, file_type: GxfType) -> Vec<PositionRecord> {
    let mut records = Vec::new();
    for line in py_splitlines(text) {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 8 {
            continue;
        }
        let Ok(mut start) = parse_python_bigint(columns[3]) else {
            continue;
        };
        let Ok(mut end) = parse_python_bigint(columns[4]) else {
            continue;
        };
        if start > end {
            std::mem::swap(&mut start, &mut end);
        }
        let attrs = if columns.len() >= 9 {
            match file_type {
                GxfType::Gff3 => parse_gff3_attrs(columns[8]),
                GxfType::Gtf => parse_gtf_attrs(columns[8]),
            }
        } else {
            Vec::new()
        };
        records.push(PositionRecord {
            chrom: columns[0].to_string(),
            feature: columns[2].to_string(),
            start,
            end,
            strand: columns[6].to_string(),
            attrs,
        });
    }
    records
}

fn read_records(input_path: &Path) -> Result<(GxfType, Vec<PositionRecord>), String> {
    let text = read_gxf_text(input_path)?;
    let file_type = detect_gxf_type(&text)
        .ok_or_else(|| "No GFF3/GTF records found in the input file.".to_string())?;
    Ok((file_type, parse_records_with_type(&text, file_type)))
}

fn read_records_with_type(
    input_path: &Path,
    file_type: GxfType,
) -> Result<Vec<PositionRecord>, String> {
    let text = read_gxf_text(input_path)?;
    Ok(parse_records_with_type(&text, file_type))
}

fn collect_feature_attributes(input_path: &Path) -> Result<FeatureInventory, String> {
    let (file_type, records) = read_records(input_path)?;
    let record_count = records.len();
    if record_count == 0 {
        return Err("No GFF3/GTF records found in the input file.".to_string());
    }
    let mut feature_attrs: Vec<(String, Vec<String>)> = Vec::new();
    let mut feature_index: HashMap<String, usize> = HashMap::new();
    for record in &records {
        if record.attrs.is_empty() {
            continue;
        }
        let index = if let Some(existing) = feature_index.get(&record.feature).copied() {
            existing
        } else {
            feature_index.insert(record.feature.clone(), feature_attrs.len());
            feature_attrs.push((record.feature.clone(), Vec::new()));
            feature_attrs.len() - 1
        };
        let keys = &mut feature_attrs[index].1;
        for (key, _) in &record.attrs {
            if !keys.contains(key) {
                keys.push(key.clone());
            }
        }
    }
    Ok(FeatureInventory {
        file_type,
        feature_attrs,
        record_count,
    })
}

fn attr_values<'a>(attrs: &'a [(String, Vec<String>)], key: &str) -> Option<&'a [String]> {
    attrs
        .iter()
        .find(|(existing_key, _)| existing_key == key)
        .map(|(_, values)| values.as_slice())
}

fn build_groups(
    input_path: &Path,
    file_type: GxfType,
    feature_tag: &str,
    id_attr: &str,
) -> Result<(Vec<Group>, usize), String> {
    let records = read_records_with_type(input_path, file_type)?;
    let mut groups: Vec<Group> = Vec::new();
    let mut group_index: HashMap<(String, String), usize> = HashMap::new();
    let mut missing_attribute = 0usize;
    for record in records {
        if record.feature != feature_tag {
            continue;
        }
        let values = attr_values(&record.attrs, id_attr);
        let Some(group_id) = values.and_then(|values| values.first()).cloned() else {
            missing_attribute += 1;
            continue;
        };
        if group_id.is_empty() {
            missing_attribute += 1;
            continue;
        }
        let key = (record.chrom.clone(), group_id.clone());
        if let Some(index) = group_index.get(&key).copied() {
            groups[index].features.push(record);
        } else {
            group_index.insert(key, groups.len());
            groups.push(Group {
                chrom: record.chrom.clone(),
                id: group_id,
                id_attr: id_attr.to_string(),
                features: vec![record],
            });
        }
    }
    Ok((groups, missing_attribute))
}

struct FastaRecord {
    header: String,
    sequence: Vec<char>,
}

fn parse_fasta(path: &Path) -> Result<Vec<FastaRecord>, String> {
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    let text = decode_utf8_ignore(&bytes);
    let mut records = Vec::new();
    let mut header: Option<String> = None;
    let mut sequence = String::new();
    for raw in py_splitlines(&text) {
        let line = raw.trim();
        if line.is_empty() {
            continue;
        }
        if let Some(metadata) = line.strip_prefix('>') {
            if let Some(previous) = header.take() {
                records.push(FastaRecord {
                    header: previous,
                    sequence: sequence.chars().collect(),
                });
                sequence.clear();
            }
            header = Some(metadata.trim().to_string());
        } else {
            if header.is_none() {
                header = Some("Query".to_string());
            }
            for character in line.chars().filter(|character| !character.is_whitespace()) {
                sequence.push(character);
            }
        }
    }
    if let Some(previous) = header {
        records.push(FastaRecord {
            header: previous,
            sequence: sequence.chars().collect(),
        });
    }
    Ok(records)
}

fn split_header_id(header: &str) -> String {
    let header = header.trim();
    if header.is_empty() {
        return "Unnamed".to_string();
    }
    header
        .split_whitespace()
        .next()
        .unwrap_or(header)
        .to_string()
}

fn lowercase(sequence: &[char]) -> Vec<char> {
    sequence
        .iter()
        .flat_map(|character| character.to_lowercase())
        .collect()
}

fn revcomp(sequence: &[char]) -> Vec<char> {
    sequence
        .iter()
        .rev()
        .map(|character| match character {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            'U' => 'A',
            'a' => 't',
            'c' => 'g',
            'g' => 'c',
            't' => 'a',
            'u' => 'a',
            'N' => 'N',
            'n' => 'n',
            other if other.is_lowercase() => 'n',
            _ => 'N',
        })
        .collect()
}

fn flank_usize(value: &BigInt) -> Result<usize, String> {
    usize::try_from(value)
        .map_err(|_| "Flank coordinates exceed the addressable sequence size.".to_string())
}

fn flank_low(
    sequence: &[char],
    anchor_start: &BigInt,
    bases: &BigInt,
    label: &str,
    force_text: &str,
) -> Result<(String, Vec<char>), String> {
    let zero = BigInt::from(0);
    if bases <= &zero {
        return Ok((String::new(), Vec::new()));
    }
    let chromosome_length = BigInt::from(sequence.len());
    let one = BigInt::from(1);
    let (field, mut raw) = if anchor_start - bases < zero {
        let (value, raw) = if anchor_start == &one {
            (zero, Vec::new())
        } else {
            let end = flank_usize(&(anchor_start - &one))?;
            (anchor_start.clone(), sequence[..end].to_vec())
        };
        (format!("\t{label}_Stream_Len {value} {force_text}"), raw)
    } else {
        let start_big = (anchor_start - bases - &one).max(zero);
        let end_big = (anchor_start - &one).min(chromosome_length);
        let start = flank_usize(&start_big)?;
        let end = flank_usize(&end_big)?;
        (
            format!("\t{label}_Stream_Len {bases}"),
            sequence[start..end].to_vec(),
        )
    };
    raw = lowercase(&raw);
    let raw_length = BigInt::from(raw.len());
    if &raw_length < bases {
        let padding = flank_usize(&(bases - &raw_length))?;
        let padding = vec!['N'; padding];
        raw = padding.into_iter().chain(raw).collect();
    }
    Ok((field, raw))
}

fn flank_high(
    sequence: &[char],
    anchor_end: &BigInt,
    bases: &BigInt,
    label: &str,
    force_text: &str,
) -> Result<(String, Vec<char>), String> {
    let zero = BigInt::from(0);
    if bases <= &zero {
        return Ok((String::new(), Vec::new()));
    }
    let chromosome_length = BigInt::from(sequence.len());
    let (field, mut raw) = if anchor_end + bases >= chromosome_length {
        let value = &chromosome_length - anchor_end;
        let start = flank_usize(anchor_end)?;
        let end = flank_usize(&chromosome_length)?;
        (
            format!("\t{label}_Stream_Len {value} {force_text}"),
            sequence[start..end].to_vec(),
        )
    } else {
        let end_big = anchor_end + bases;
        let start = flank_usize(anchor_end)?;
        let end = flank_usize(&end_big)?;
        (
            format!("\t{label}_Stream_Len {bases}"),
            sequence[start..end].to_vec(),
        )
    };
    raw = lowercase(&raw);
    let raw_length = BigInt::from(raw.len());
    if &raw_length < bases {
        let padding = flank_usize(&(bases - &raw_length))?;
        raw.extend(std::iter::repeat_n('N', padding));
    }
    Ok((field, raw))
}

fn format_fasta_record(header: &str, sequence: &[char]) -> String {
    let mut text = format!(">{header}\n");
    for chunk in sequence.chunks(60) {
        text.extend(chunk);
        text.push('\n');
    }
    text
}

fn merge_attributes(features: &[&PositionRecord]) -> Vec<(String, Vec<String>)> {
    let mut merged: Vec<(String, Vec<String>)> = Vec::new();
    for feature in features {
        for (key, values) in &feature.attrs {
            if let Some((_, existing)) = merged
                .iter_mut()
                .find(|(existing_key, _)| existing_key == key)
            {
                append_unique(existing, values);
            } else {
                merged.push((key.clone(), values.clone()));
            }
        }
    }
    merged
}

fn extract_group(
    group: &Group,
    genome_sequence: &[char],
    options: &ExtractOptions,
) -> Result<(String, Vec<char>), String> {
    let mut features: Vec<&PositionRecord> = group.features.iter().collect();
    features.sort_by_key(|feature| feature.start.clone());
    let chromosome_length = BigInt::from(genome_sequence.len());
    for feature in &features {
        if feature.start < BigInt::from(1)
            || feature.end > chromosome_length
            || feature.start > feature.end
        {
            return Err(format!(
                "feature {} has coordinates outside {}",
                group.id, group.chrom
            ));
        }
    }
    let first = features[0];
    let last = features[features.len() - 1];
    let reverse = first.strand == "-";
    let strand = if reverse { "-" } else { "+" };
    let mut header = format!("{}\t{}\t", group.id, strand);
    let mut intervals: Vec<BigInt> = Vec::new();
    let mut feature_chunks: Vec<Vec<char>> = Vec::new();
    if !options.retain_only {
        let mut previous_end = BigInt::from(0);
        for feature in &features {
            let start = flank_usize(&(&feature.start - 1))?;
            let end = flank_usize(&feature.end)?;
            feature_chunks.push(genome_sequence[start..end].to_vec());
            intervals.push(&feature.start - &previous_end);
            previous_end = feature.end.clone();
        }
        if !intervals.is_empty() {
            intervals.remove(0);
        }
    }
    let min_start = first.start.clone();
    let max_end = last.end.clone();
    let feature_text: Vec<char> = feature_chunks.iter().flatten().copied().collect();
    let mut chunks: Vec<Vec<char>> = Vec::new();
    let sequence;
    if reverse {
        if bigint_is_positive(&options.downstream) {
            let (field, raw) = flank_low(
                genome_sequence,
                &first.start,
                &options.downstream,
                "Down",
                "Force_Down_Stream_to_ChrLen",
            )?;
            header.push_str(&field);
            chunks.push(raw);
        }
        if !feature_text.is_empty() {
            chunks.push(feature_text);
        }
        if bigint_is_positive(&options.upstream) {
            let (field, raw) = flank_high(
                genome_sequence,
                &last.end,
                &options.upstream,
                "Up",
                "Force_Up_Stream_to_Chr_Start",
            )?;
            header.push_str(&field);
            chunks.push(raw);
        }
        let combined: Vec<char> = chunks.iter().flatten().copied().collect();
        sequence = revcomp(&combined);
    } else {
        if bigint_is_positive(&options.upstream) {
            let (field, raw) = flank_low(
                genome_sequence,
                &first.start,
                &options.upstream,
                "Up",
                "Force_Up_Stream_to_Chr_Start",
            )?;
            header.push_str(&field);
            chunks.push(raw);
        }
        if !feature_text.is_empty() {
            chunks.push(feature_text);
        }
        if bigint_is_positive(&options.downstream) {
            let (field, raw) = flank_high(
                genome_sequence,
                &last.end,
                &options.downstream,
                "Down",
                "Force_Down_Stream_to_ChrLen",
            )?;
            header.push_str(&field);
            chunks.push(raw);
        }
        sequence = chunks.iter().flatten().copied().collect();
    }

    if options.retain_attrs {
        let interval_text = format!(
            "[{}]",
            intervals
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(", ")
        );
        header.push_str(&format!(
            "\tLen={}\tFeature_Counts={}\tFeature_InteveralLen_Arr\t{}",
            sequence.len(),
            features.len(),
            interval_text
        ));
        let merged = merge_attributes(&features);
        let primary = group.id_attr.as_str();
        let mut ordered_keys: Vec<String> = Vec::new();
        if merged.iter().any(|(key, _)| key == primary) {
            ordered_keys.push(primary.to_string());
        }
        for (key, _) in &merged {
            if key != primary {
                ordered_keys.push(key.clone());
            }
        }
        let mut attribute_parts: Vec<String> = Vec::new();
        for key in ordered_keys {
            if let Some((_, values)) = merged.iter().find(|(existing_key, _)| *existing_key == key)
            {
                attribute_parts.push(format!("{key}={}", values.join(",")));
            }
        }
        if !options.retain_only {
            attribute_parts.push(format!(
                "Location={}:{} {}",
                group.chrom, min_start, max_end
            ));
        }
        if !attribute_parts.is_empty() {
            header.push('\t');
            header.push_str(&attribute_parts.join("\t"));
        }
    }
    Ok((header, sequence))
}

fn extract_sequences(
    input_path: &Path,
    file_type: GxfType,
    feature_tag: &str,
    id_attr: &str,
    genome_path: &Path,
    options: &ExtractOptions,
    output_path: Option<&Path>,
    display_limit: usize,
) -> Result<SequenceExtractStats, String> {
    let mut output = match output_path {
        Some(path) => Some(File::create(path).map_err(|error| error.to_string())?),
        None => None,
    };
    let (groups, missing_attribute) = build_groups(input_path, file_type, feature_tag, id_attr)?;
    let total_groups = groups.len();
    let mut groups_by_chrom: HashMap<String, Vec<Group>> = HashMap::new();
    for group in groups {
        groups_by_chrom
            .entry(group.chrom.clone())
            .or_default()
            .push(group);
    }
    let genome = parse_fasta(genome_path)?;
    let mut extracted = 0usize;
    let mut filtered = 0usize;
    let mut invalid = 0usize;
    let mut processed_chroms: HashSet<String> = HashSet::new();
    let mut preview_parts: Vec<String> = Vec::new();
    let mut preview_shown = 0usize;
    let mut truncated = false;

    for fasta in genome {
        let chrom = split_header_id(&fasta.header);
        if processed_chroms.contains(&chrom) {
            continue;
        }
        let Some(groups) = groups_by_chrom.get(&chrom) else {
            continue;
        };
        processed_chroms.insert(chrom);
        for group in groups {
            let count = group.features.len();
            if let Some(max_counts) = &options.max_counts {
                if &BigInt::from(count) > max_counts {
                    filtered += 1;
                    continue;
                }
            }
            if let Some(min_counts) = &options.min_counts {
                if &BigInt::from(count) < min_counts {
                    filtered += 1;
                    continue;
                }
            }
            let (header, sequence) = match extract_group(group, &fasta.sequence, options) {
                Ok(result) => result,
                Err(_) => {
                    invalid += 1;
                    continue;
                }
            };
            let text = format_fasta_record(&header, &sequence);
            if let Some(file) = &mut output {
                file.write_all(text.as_bytes())
                    .map_err(|error| error.to_string())?;
            }
            extracted += 1;
            let text_chars: Vec<char> = text.chars().collect();
            if preview_shown < display_limit {
                let remaining = display_limit - preview_shown;
                let take_length = remaining.min(text_chars.len());
                if take_length < text_chars.len() {
                    truncated = true;
                }
                preview_parts.push(text_chars[..take_length].iter().collect());
                preview_shown += take_length;
            } else {
                truncated = true;
            }
        }
    }
    let missing_chrom_groups: usize = groups_by_chrom
        .iter()
        .filter(|(chrom, _)| !processed_chroms.contains(*chrom))
        .map(|(_, groups)| groups.len())
        .sum();
    let result_text = if extracted == 0 {
        "No sequences were extracted with the selected feature, feature ID and filters.\n"
            .to_string()
    } else {
        let mut text = preview_parts.concat();
        if truncated {
            text.push_str(
                "\n# ... Result truncated at 1,000,000 characters. Set an Output File to save the complete result. ...\n",
            );
        }
        text
    };
    let mut message = format!(
        "[GXFExtract] Finished: {extracted} sequence(s) extracted from {total_groups} group(s); {filtered} group(s) filtered by feature counts; {missing_attribute} feature record(s) lacked the selected ID; {missing_chrom_groups} group(s) were on sequences absent from the genome; {invalid} group(s) had invalid coordinates."
    );
    if let Some(path) = output_path {
        message.push_str(&format!(
            "\n[GXFExtract] Output written to: {}",
            path.to_string_lossy()
        ));
    }
    if truncated {
        message.push_str("\n[GXFExtract] Warning: Result truncated at 1,000,000 characters.");
    }
    Ok(SequenceExtractStats {
        extracted,
        filtered,
        missing_attribute,
        missing_chrom_groups,
        invalid,
        truncated,
        total_groups,
        result_text,
        message,
    })
}

fn input_stem(input: &str) -> String {
    super::python_stem::python_stem(input)
}

fn sanitize_tag(tag: &str) -> String {
    let replaced = SANITIZE_TAG_RE.replace_all(tag, "_");
    let trimmed = replaced.trim_matches('_');
    if trimmed.is_empty() {
        "sequences".to_string()
    } else {
        trimmed.to_string()
    }
}

fn derived_output_path(input_path: &str, directory: &str, feature_tag: &str) -> String {
    let stem = if input_path.is_empty() {
        "features".to_string()
    } else {
        input_stem(input_path)
    };
    let tag = if feature_tag.is_empty() {
        "sequences"
    } else {
        feature_tag
    };
    Path::new(directory)
        .join(format!("{stem}_{}.fasta", sanitize_tag(tag)))
        .to_string_lossy()
        .into_owned()
}

fn real_path(path: &str) -> PathBuf {
    let path = Path::new(path);
    if let Ok(canonical) = std::fs::canonicalize(path) {
        return canonical;
    }
    let absolute = python_abspath(path);
    if let Some(parent) = absolute.parent() {
        if let Ok(canonical_parent) = std::fs::canonicalize(parent) {
            if let Some(name) = absolute.file_name() {
                return canonical_parent.join(name);
            }
        }
    }
    absolute
}

fn dropdown_text(dropdown: &gtk::DropDown) -> String {
    let selected = dropdown.selected();
    if selected == gtk::INVALID_LIST_POSITION {
        return String::new();
    }
    let Some(model) = dropdown.model() else {
        return String::new();
    };
    let Ok(list) = model.downcast::<gtk::StringList>() else {
        return String::new();
    };
    list.string(selected)
        .map(|value| value.to_string())
        .unwrap_or_default()
}

fn set_dropdown(dropdown: &gtk::DropDown, items: &[String]) {
    let refs: Vec<&str> = items.iter().map(String::as_str).collect();
    let list = gtk::StringList::new(&refs);
    dropdown.set_model(Some(&list));
    if items.is_empty() {
        dropdown.set_selected(gtk::INVALID_LIST_POSITION);
    } else {
        dropdown.set_selected(0);
    }
}

#[derive(Clone)]
struct Controls {
    state: Rc<RefCell<ExtractUiState>>,
    busy: Rc<Cell<bool>>,
    updating: Rc<Cell<bool>>,
    tag_dropdown: gtk::DropDown,
    id_dropdown: gtk::DropDown,
    initialize_button: gtk::Button,
    gff_entry: gtk::Entry,
    gff_browse: gtk::Button,
    run_button: gtk::Button,
}

impl Controls {
    fn tag(&self) -> String {
        dropdown_text(&self.tag_dropdown)
    }

    fn id(&self) -> String {
        dropdown_text(&self.id_dropdown)
    }

    fn update(&self) {
        let initialized = self.state.borrow().initialized;
        let busy = self.busy.get();
        let has_feature = !self.tag().is_empty();
        let has_id = !self.id().is_empty();
        self.tag_dropdown.set_sensitive(initialized && !busy);
        self.id_dropdown
            .set_sensitive(initialized && !busy && has_feature);
        self.initialize_button.set_sensitive(!busy);
        self.gff_entry.set_sensitive(!busy);
        self.gff_browse.set_sensitive(!busy);
        self.run_button
            .set_sensitive(initialized && !busy && has_feature && has_id);
    }

    fn populate_feature_ids(&self, tag: &str) {
        let attrs = self
            .state
            .borrow()
            .feature_attrs
            .iter()
            .find(|(existing_tag, _)| existing_tag == tag)
            .map(|(_, attrs)| attrs.clone())
            .unwrap_or_default();
        self.updating.set(true);
        set_dropdown(&self.id_dropdown, &attrs);
        self.updating.set(false);
        self.update();
    }
}

fn python_bool(value: bool) -> &'static str {
    if value { "True" } else { "False" }
}

fn parse_count_error(label: &str, raw: &str) -> String {
    format!(
        "{label} must be a non-negative integer, got {}.",
        python_repr(raw)
    )
}

fn parse_optional_count(entry: &gtk::Entry, label: &str) -> Result<Option<BigInt>, String> {
    let raw = entry.text().trim().to_string();
    if raw.is_empty() {
        return Ok(None);
    }
    let value = super::python_numeric::parse_python_bigint(&raw)
        .ok_or_else(|| parse_count_error(label, &raw))?;
    if bigint_is_negative(&value) {
        return Err(parse_count_error(label, &raw));
    }
    Ok(Some(value))
}

fn parse_nonnegative_int(entry: &gtk::Entry, label: &str) -> Result<BigInt, String> {
    let raw = entry.text().trim().to_string();
    let value = if raw.is_empty() {
        BigInt::from(0)
    } else {
        super::python_numeric::parse_python_bigint(&raw)
            .ok_or_else(|| parse_count_error(label, &raw))?
    };
    if bigint_is_negative(&value) {
        return Err(parse_count_error(label, &raw));
    }
    Ok(value)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GXF Sequences Extract page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_gff_entry = widget::<gtk::Entry>(builder, "input_gff_entry")?;
    let input_gff_browse_btn = widget::<gtk::Button>(builder, "input_gff_browse_btn")?;
    let feature_tag_dropdown = widget::<gtk::DropDown>(builder, "feature_tag_dropdown")?;
    let feature_id_dropdown = widget::<gtk::DropDown>(builder, "feature_id_dropdown")?;
    let initialize_button = widget::<gtk::Button>(builder, "initialize_button")?;
    let input_genome_entry = widget::<gtk::Entry>(builder, "input_genome_entry")?;
    let input_genome_browse_btn = widget::<gtk::Button>(builder, "input_genome_browse_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_browse_btn = widget::<gtk::Button>(builder, "output_browse_btn")?;
    let max_counts_entry = widget::<gtk::Entry>(builder, "max_counts_entry")?;
    let upstream_entry = widget::<gtk::Entry>(builder, "upstream_entry")?;
    let downstream_entry = widget::<gtk::Entry>(builder, "downstream_entry")?;
    let min_counts_entry = widget::<gtk::Entry>(builder, "min_counts_entry")?;
    let retain_attrs_check = widget::<gtk::CheckButton>(builder, "retain_attrs_check")?;
    let retain_only_check = widget::<gtk::CheckButton>(builder, "retain_only_check")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(
        &input_gff_browse_btn,
        &input_gff_entry,
        window,
        false,
        "Select Input GTF/GFF3 File",
    );
    bind_file_chooser(
        &input_genome_browse_btn,
        &input_genome_entry,
        window,
        false,
        "Select Genome FASTA File",
    );
    bind_file_chooser(
        &output_browse_btn,
        &output_entry,
        window,
        true,
        "Save Extracted FASTA File",
    );
    attach_input_drop(&input_gff_entry);
    attach_input_drop(&input_genome_entry);
    attach_output_drop(&output_entry, &input_gff_entry, &feature_tag_dropdown);

    let state = Rc::new(RefCell::new(ExtractUiState::default()));
    let busy = Rc::new(Cell::new(false));
    let updating = Rc::new(Cell::new(false));
    let controls = Controls {
        state: state.clone(),
        busy: busy.clone(),
        updating: updating.clone(),
        tag_dropdown: feature_tag_dropdown.clone(),
        id_dropdown: feature_id_dropdown.clone(),
        initialize_button: initialize_button.clone(),
        gff_entry: input_gff_entry.clone(),
        gff_browse: input_gff_browse_btn.clone(),
        run_button: run_button.clone(),
    };
    set_dropdown(&feature_tag_dropdown, &[]);
    set_dropdown(&feature_id_dropdown, &[]);
    controls.update();

    {
        let controls = controls.clone();
        let log_textview = log_textview.clone();
        input_gff_entry.connect_changed(move |_| {
            let was_initialized = {
                let mut state = controls.state.borrow_mut();
                if state.initialized {
                    state.initialized = false;
                    state.initialized_path = None;
                    state.gff_format = None;
                    state.feature_attrs.clear();
                    true
                } else {
                    false
                }
            };
            if was_initialized {
                controls.updating.set(true);
                set_dropdown(&controls.tag_dropdown, &[]);
                set_dropdown(&controls.id_dropdown, &[]);
                controls.updating.set(false);
                append_log(
                    &log_textview,
                    "[GXFExtract] Input annotation changed; click Initialize again.",
                );
            }
            controls.update();
        });
    }
    {
        let controls = controls.clone();
        feature_tag_dropdown.connect_selected_notify(move |_| {
            if controls.updating.get() {
                return;
            }
            if !controls.state.borrow().initialized {
                return;
            }
            let tag = controls.tag();
            controls.populate_feature_ids(&tag);
        });
    }

    let init_state = RunState::new(initialize_button.clone(), progress_bar.clone());
    {
        let controls = controls.clone();
        let log_textview = log_textview.clone();
        let input_gff_entry = input_gff_entry.clone();
        initialize_button.connect_clicked(move |_| {
            if controls.busy.get() {
                return;
            }
            let path = input_gff_entry.text().trim().to_string();
            if path.is_empty() || !Path::new(&path).is_file() {
                append_log(
                    &log_textview,
                    &format!(
                        "[GXFExtract] Error: Annotation file not found: {}",
                        if path.is_empty() { "(not set)" } else { &path }
                    ),
                );
                return;
            }
            controls.busy.set(true);
            controls.update();
            append_log(
                &log_textview,
                &format!("[GXFExtract] Initializing annotation: {path}"),
            );
            let path_for_worker = path.clone();
            let path_for_done = path.clone();
            let controls_done = controls.clone();
            let log_done = log_textview.clone();
            let input_done = input_gff_entry.clone();
            init_state.run(
                move || collect_feature_attributes(Path::new(&path_for_worker)),
                move |outcome| {
                    let controls = controls_done;
                    let log_textview = log_done;
                    let input_gff_entry = input_done;
                    match outcome {
                        Err(error) => {
                            controls.busy.set(false);
                            controls.update();
                            append_log(
                                &log_textview,
                                &format!("[GXFExtract] Initialization error: {error}"),
                            );
                        }
                        Ok(inventory) => {
                            let current = input_gff_entry.text().trim().to_string();
                            if current != path_for_done {
                                controls.busy.set(false);
                                controls.update();
                                append_log(
                                    &log_textview,
                                    "[GXFExtract] Initialization discarded because the annotation file changed.",
                                );
                                return;
                            }
                            if inventory.feature_attrs.is_empty() {
                                controls.busy.set(false);
                                controls.update();
                                append_log(
                                    &log_textview,
                                    "[GXFExtract] Initialization finished, but no feature tags with attributes were found.",
                                );
                                return;
                            }
                            let tags: Vec<String> = inventory
                                .feature_attrs
                                .iter()
                                .map(|(tag, _)| tag.clone())
                                .collect();
                            let first_attrs = inventory.feature_attrs[0].1.clone();
                            {
                                let mut state = controls.state.borrow_mut();
                                state.initialized = true;
                                state.initialized_path = Some(path_for_done.clone());
                                state.gff_format = Some(inventory.file_type);
                                state.feature_attrs = inventory.feature_attrs;
                            }
                            controls.updating.set(true);
                            set_dropdown(&controls.tag_dropdown, &tags);
                            set_dropdown(&controls.id_dropdown, &first_attrs);
                            controls.updating.set(false);
                            controls.busy.set(false);
                            controls.update();
                            append_log(
                                &log_textview,
                                &format!(
                                    "[GXFExtract] Initialization finished ({}, {} record(s)). Feature tags: {}",
                                    inventory.file_type.name(),
                                    inventory.record_count,
                                    tags.join(", ")
                                ),
                            );
                            if first_attrs.is_empty() {
                                append_log(
                                    &log_textview,
                                    "[GXFExtract] Warning: the selected Feature Tag has no attributes.",
                                );
                            }
                        }
                    }
                },
            );
        });
    }

    let run_state = RunState::new(run_button.clone(), progress_bar.clone());
    {
        let controls = controls.clone();
        let log_textview = log_textview.clone();
        let result_textview = result_textview.clone();
        let input_gff_entry = input_gff_entry.clone();
        let input_genome_entry = input_genome_entry.clone();
        let output_entry = output_entry.clone();
        let max_counts_entry = max_counts_entry.clone();
        let min_counts_entry = min_counts_entry.clone();
        let upstream_entry = upstream_entry.clone();
        let downstream_entry = downstream_entry.clone();
        let retain_attrs_check = retain_attrs_check.clone();
        let retain_only_check = retain_only_check.clone();
        run_button.connect_clicked(move |_| {
            if controls.busy.get() || !controls.state.borrow().initialized {
                return;
            }
            let gff_path = input_gff_entry.text().trim().to_string();
            let initialized_path = controls.state.borrow().initialized_path.clone();
            if Some(&gff_path) != initialized_path.as_ref() {
                append_log(
                    &log_textview,
                    "[GXFExtract] Error: annotation file changed; click Initialize again.",
                );
                return;
            }
            let feature_tag = controls.tag();
            let feature_id = controls.id();
            if feature_tag.is_empty() || feature_id.is_empty() {
                append_log(
                    &log_textview,
                    "[GXFExtract] Error: select both Feature Tag and Feature ID after Initialize.",
                );
                return;
            }
            let genome_path = input_genome_entry.text().trim().to_string();
            if genome_path.is_empty() || !Path::new(&genome_path).is_file() {
                append_log(
                    &log_textview,
                    &format!(
                        "[GXFExtract] Error: Genome FASTA file not found: {}",
                        if genome_path.is_empty() {
                            "(not set)"
                        } else {
                            &genome_path
                        }
                    ),
                );
                return;
            }
            let max_counts = match parse_optional_count(&max_counts_entry, "Max Feature Counts") {
                Ok(value) => value,
                Err(error) => {
                    append_log(&log_textview, &format!("[GXFExtract] Error: {error}"));
                    return;
                }
            };
            let min_counts = match parse_optional_count(&min_counts_entry, "Min Feature Counts") {
                Ok(value) => value,
                Err(error) => {
                    append_log(&log_textview, &format!("[GXFExtract] Error: {error}"));
                    return;
                }
            };
            let upstream = match parse_nonnegative_int(&upstream_entry, "Up Stream Bases") {
                Ok(value) => value,
                Err(error) => {
                    append_log(&log_textview, &format!("[GXFExtract] Error: {error}"));
                    return;
                }
            };
            let downstream = match parse_nonnegative_int(&downstream_entry, "Down Stream Bases") {
                Ok(value) => value,
                Err(error) => {
                    append_log(&log_textview, &format!("[GXFExtract] Error: {error}"));
                    return;
                }
            };
            let retain_attrs = retain_attrs_check.is_active();
            let retain_only = retain_only_check.is_active();
            if retain_only && bigint_is_zero(&upstream) && bigint_is_zero(&downstream) {
                append_log(
                    &log_textview,
                    "[GXFExtract] Error: Retain Only requires Up Stream Bases or Down Stream Bases to be greater than 0.",
                );
                return;
            }
            let output_raw = output_entry.text().trim().to_string();
            let output_path = if output_raw.is_empty() {
                None
            } else if Path::new(&output_raw).is_dir() {
                let derived = derived_output_path(&gff_path, &output_raw, &feature_tag);
                output_entry.set_text(&derived);
                Some(derived)
            } else {
                Some(output_raw)
            };
            if let Some(path) = &output_path {
                let absolute = python_abspath(Path::new(path));
                if let Some(parent) = absolute.parent() {
                    if !parent.is_dir() {
                        append_log(
                            &log_textview,
                            &format!(
                                "[GXFExtract] Error: Output directory does not exist: {}",
                                parent.display()
                            ),
                        );
                        return;
                    }
                }
                let output_real = real_path(path);
                if output_real == real_path(&gff_path) || output_real == real_path(&genome_path)
                {
                    append_log(
                        &log_textview,
                        "[GXFExtract] Error: Output file must not overwrite an input file.",
                    );
                    return;
                }
            }
            let mut starting = format!(
                "[GXFExtract] Starting: feature={feature_tag}, id={feature_id}, genome={genome_path}, up={upstream}, down={downstream}, retain_attrs={}, retain_only={}",
                python_bool(retain_attrs),
                python_bool(retain_only)
            );
            if let Some(path) = &output_path {
                starting.push_str(&format!(" -> {path}"));
            } else {
                starting.push_str(" (Result only)");
            }
            append_log(&log_textview, &starting);

            let file_type = controls.state.borrow().gff_format.unwrap();
            controls.busy.set(true);
            controls.update();
            let input_for_worker = PathBuf::from(&gff_path);
            let genome_for_worker = PathBuf::from(&genome_path);
            let output_for_worker = output_path.as_deref().map(PathBuf::from);
            let tag_for_worker = feature_tag;
            let id_for_worker = feature_id;
            let options = ExtractOptions {
                max_counts,
                min_counts,
                upstream,
                downstream,
                retain_attrs,
                retain_only,
            };
            let controls_done = controls.clone();
            let log_done = log_textview.clone();
            let result_done = result_textview.clone();
            run_state.run(
                move || {
                    extract_sequences(
                        &input_for_worker,
                        file_type,
                        &tag_for_worker,
                        &id_for_worker,
                        &genome_for_worker,
                        &options,
                        output_for_worker.as_deref(),
                        1_000_000,
                    )
                },
                move |outcome| {
                    controls_done.busy.set(false);
                    controls_done.update();
                    match outcome {
                        Ok(stats) => {
                            append_log(&log_done, &stats.message);
                            set_result(&result_done, &stats.result_text);
                        }
                        Err(error) => {
                            append_log(&log_done, &format!("[GXFExtract] Error: {error}"));
                        }
                    }
                },
            );
        });
    }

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

fn attach_output_drop(
    entry: &gtk::Entry,
    input_gff_entry: &gtk::Entry,
    feature_tag_dropdown: &gtk::DropDown,
) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_entry = entry.clone();
    let gff_entry = input_gff_entry.clone();
    let tag_dropdown = feature_tag_dropdown.clone();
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
            let gff_path = gff_entry.text().trim().to_string();
            let tag = dropdown_text(&tag_dropdown);
            let derived = derived_output_path(&gff_path, &path.to_string_lossy(), &tag);
            drop_entry.set_text(&derived);
        } else {
            drop_entry.set_text(&path.to_string_lossy());
        }
        true
    });
    entry.add_controller(target);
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

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
        std::env::temp_dir().join(format!(
            "gntools-rs-gxf-sequences-extract-{}-{}-{}",
            std::process::id(),
            id,
            name
        ))
    }

    fn fixture(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/gxf_sequences_extract")
            .join(name)
    }

    fn read_fixture(name: &str) -> String {
        std::fs::read_to_string(fixture(name)).unwrap()
    }

    fn stats_text(stats: &SequenceExtractStats) -> String {
        format!(
            "extracted={}\nfiltered={}\nmissing_attribute={}\nmissing_chrom_groups={}\ninvalid={}\ntruncated={}\ntotal_groups={}\n",
            stats.extracted,
            stats.filtered,
            stats.missing_attribute,
            stats.missing_chrom_groups,
            stats.invalid,
            if stats.truncated { "True" } else { "False" },
            stats.total_groups,
        )
    }

    fn inventory_text(inventory: &FeatureInventory) -> String {
        let tags: Vec<&str> = inventory
            .feature_attrs
            .iter()
            .map(|(tag, _)| tag.as_str())
            .collect();
        let mut text = format!(
            "format={}\nrecords={}\ntags={}\n",
            inventory.file_type.name(),
            inventory.record_count,
            tags.join(",")
        );
        for (tag, attrs) in &inventory.feature_attrs {
            text.push_str(&format!("{}:{}\n", tag, attrs.join(",")));
        }
        text
    }

    #[test]
    fn feature_inventory_matches_python() {
        let gff = collect_feature_attributes(&fixture("input.gff3")).unwrap();
        assert_eq!(inventory_text(&gff), read_fixture("gff.features.txt"));
        let gtf = collect_feature_attributes(&fixture("input.gtf")).unwrap();
        assert_eq!(inventory_text(&gtf), read_fixture("gtf.features.txt"));
    }

    #[test]
    fn extraction_outputs_previews_and_messages_match_python() {
        let base = ExtractOptions {
            max_counts: None,
            min_counts: None,
            upstream: 3.into(),
            downstream: 4.into(),
            retain_attrs: true,
            retain_only: false,
        };
        let flanks = ExtractOptions {
            retain_attrs: false,
            retain_only: true,
            upstream: 5.into(),
            downstream: 2.into(),
            ..base.clone()
        };
        let filters = ExtractOptions {
            max_counts: Some(BigInt::from(2)),
            ..base.clone()
        };
        let cases: Vec<(&str, &str, GxfType, ExtractOptions, usize)> = vec![
            (
                "basic",
                "input.gff3",
                GxfType::Gff3,
                base.clone(),
                1_000_000,
            ),
            (
                "flanks_only",
                "input.gff3",
                GxfType::Gff3,
                flanks,
                1_000_000,
            ),
            ("filters", "input.gff3", GxfType::Gff3, filters, 1_000_000),
            ("truncated", "input.gff3", GxfType::Gff3, base.clone(), 200),
            ("gtf", "input.gtf", GxfType::Gtf, base.clone(), 1_000_000),
        ];
        for (name, input, file_type, options, display_limit) in cases {
            let stats = extract_sequences(
                &fixture(input),
                file_type,
                "CDS",
                match file_type {
                    GxfType::Gff3 => "Parent",
                    GxfType::Gtf => "transcript_id",
                },
                &fixture("genome.fa"),
                &options,
                None,
                display_limit,
            )
            .unwrap();
            assert_eq!(
                stats.result_text,
                read_fixture(&format!("{name}.result.txt")),
                "{name} result"
            );
            assert_eq!(
                stats.message.trim_end(),
                read_fixture(&format!("{name}.message.txt")).trim_end(),
                "{name} message"
            );
            assert_eq!(
                stats_text(&stats),
                read_fixture(&format!("{name}.stats.txt")),
                "{name} stats"
            );

            let work_dir = temp_path(&format!("{name}-work"));
            std::fs::create_dir_all(&work_dir).unwrap();
            let output = work_dir.join("output.fasta");
            let written = extract_sequences(
                &fixture(input),
                file_type,
                "CDS",
                match file_type {
                    GxfType::Gff3 => "Parent",
                    GxfType::Gtf => "transcript_id",
                },
                &fixture("genome.fa"),
                &options,
                Some(&output),
                display_limit,
            )
            .unwrap();
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                read_fixture(&format!("{name}.fasta")),
                "{name} FASTA"
            );
            assert!(written.message.contains("[GXFExtract] Output written to: "));
            let _ = std::fs::remove_dir_all(work_dir);
        }
    }

    #[test]
    fn min_count_filter_no_results_and_path_helpers_match_python() {
        let options = ExtractOptions {
            max_counts: None,
            min_counts: Some(BigInt::from(3)),
            upstream: 0.into(),
            downstream: 0.into(),
            retain_attrs: false,
            retain_only: false,
        };
        let stats = extract_sequences(
            &fixture("input.gff3"),
            GxfType::Gff3,
            "CDS",
            "Parent",
            &fixture("genome.fa"),
            &options,
            None,
            1_000_000,
        )
        .unwrap();
        assert_eq!(stats.extracted, 1);
        assert_eq!(stats.filtered, 3);

        let zero = ExtractOptions {
            max_counts: Some(BigInt::from(0)),
            ..options
        };
        let stats = extract_sequences(
            &fixture("input.gff3"),
            GxfType::Gff3,
            "CDS",
            "Parent",
            &fixture("genome.fa"),
            &zero,
            None,
            1_000_000,
        )
        .unwrap();
        assert_eq!(stats.extracted, 0);
        assert_eq!(
            stats.result_text,
            "No sequences were extracted with the selected feature, feature ID and filters.\n"
        );
        assert!(stats.message.contains(
            "0 sequence(s) extracted from 5 group(s); 4 group(s) filtered by feature counts"
        ));

        assert_eq!(
            derived_output_path("dir/input.gff3", "/tmp/out", "A B"),
            "/tmp/out/input_A_B.fasta"
        );
        assert_eq!(
            derived_output_path("", "/tmp/out", ""),
            "/tmp/out/features_sequences.fasta"
        );
        assert_eq!(sanitize_tag("___"), "sequences");
        assert_eq!(sanitize_tag("a b/c"), "a_b_c");
    }

    #[test]
    fn genome_fasta_drops_invalid_utf8_like_python() {
        let root = temp_path("invalid-utf8");
        std::fs::create_dir_all(&root).unwrap();
        let genome = root.join("genome.fa");
        std::fs::write(&genome, b">chr1\nAC\xffGT\n").unwrap();
        let records = parse_fasta(&genome).unwrap();
        assert_eq!(records.len(), 1);
        assert_eq!(records[0].header, "chr1");
        assert_eq!(records[0].sequence.iter().collect::<String>(), "ACGT");
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn huge_gxf_coordinates_are_parsed_exactly_for_extraction() {
        let start = "100000000000000000000000000000000000000000";
        let end = "100000000000000000000000000000000000000100";
        let records = parse_records_with_type(
            &format!("chr1\tsrc\tCDS\t{start}\t{end}\t.\t+\t0\tID=c1;Parent=t1\n"),
            GxfType::Gff3,
        );
        assert_eq!(records.len(), 1);
        assert_eq!(records[0].start.to_string(), start);
        assert_eq!(records[0].end.to_string(), end);
    }
}
