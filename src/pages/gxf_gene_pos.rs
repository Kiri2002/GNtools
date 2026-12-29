use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::LazyLock;

use gtk::glib;
use gtk::prelude::*;
use num_bigint::BigInt;
use regex::Regex;

use super::RunState;
use super::gxf_io::{GxfType, detect_gxf_type, parse_python_bigint, read_gxf_text};
use super::python_regex::PythonRegex;
use super::sequence_manipulate::python_abspath;
use super::table_cast::{py_splitlines, python_repr};

static MRNA_SEARCH_RE: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"(?i)(?:mRNA)|(?:transcript\b)").unwrap());
static EXON_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)exon").unwrap());
static CDS_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)CDS").unwrap());
static UTR_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)UTR").unwrap());
static START_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)start_codon").unwrap());
static STOP_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)stop_codon").unwrap());

#[derive(Clone, Debug)]
struct PositionRecord {
    chrom: String,
    feature: String,
    start: BigInt,
    end: BigInt,
    strand: String,
    attrs: Vec<(String, Vec<String>)>,
}

#[derive(Debug)]
pub(crate) struct ExtractStats {
    primary_count: usize,
    fallback_count: usize,
    gene_count: usize,
    chr_count: usize,
    target_match_count: usize,
    missing_parent: usize,
    missing_id: usize,
    #[allow(dead_code)]
    gene_preview_truncated: bool,
    #[allow(dead_code)]
    chr_preview_truncated: bool,
    preview: String,
}

#[derive(Debug)]
struct Region {
    chrom: String,
    start: BigInt,
    end: BigInt,
}

struct PreviewBuffer {
    limit: usize,
    length: usize,
    parts: Vec<String>,
    truncated: bool,
}

impl PreviewBuffer {
    fn new(limit: usize) -> Self {
        Self {
            limit,
            length: 0,
            parts: Vec::new(),
            truncated: false,
        }
    }

    fn add_row(&mut self, row: &str) {
        if self.truncated {
            return;
        }
        let line = format!("{row}\n");
        let line_length = line.chars().count();
        if self.length + line_length > self.limit {
            self.truncated = true;
            return;
        }
        self.length += line_length;
        self.parts.push(line);
    }

    fn text(&self) -> String {
        self.parts.concat()
    }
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

fn pop_attr(attrs: &mut Vec<(String, Vec<String>)>, key: &str) -> Option<Vec<String>> {
    let index = attrs
        .iter()
        .position(|(existing_key, _)| existing_key == key)?;
    Some(attrs.remove(index).1)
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

fn read_records(input_path: &Path) -> Result<(GxfType, Vec<PositionRecord>), String> {
    let text = read_gxf_text(input_path)?;
    let file_type = detect_gxf_type(&text)
        .ok_or_else(|| "No GFF3/GTF records found in the input file.".to_string())?;
    let mut records = Vec::new();
    for line in py_splitlines(&text) {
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
    Ok((file_type, records))
}

fn first_value(attrs: &[(String, Vec<String>)], key: &str) -> Option<String> {
    attrs
        .iter()
        .find(|(existing_key, _)| existing_key == key)
        .and_then(|(_, values)| values.first())
        .cloned()
}

fn attr_values<'a>(attrs: &'a [(String, Vec<String>)], key: &str) -> Option<&'a [String]> {
    attrs
        .iter()
        .find(|(existing_key, _)| existing_key == key)
        .map(|(_, values)| values.as_slice())
}

fn merge_parent(attrs: &mut Vec<(String, Vec<String>)>, values: Vec<String>) {
    if let Some((_, parent_values)) = attrs
        .iter_mut()
        .find(|(existing_key, _)| existing_key == "Parent")
    {
        append_unique(parent_values, &values);
    } else {
        attrs.push(("Parent".to_string(), values));
    }
}

fn convert_gtf_to_gff(record: &PositionRecord) -> PositionRecord {
    let mut attrs = record.attrs.clone();
    let mut feature = record.feature.clone();
    if feature.eq_ignore_ascii_case("gene") {
        if let Some(values) = pop_attr(&mut attrs, "gene_id") {
            set_attr(&mut attrs, "ID", values);
        }
        return PositionRecord {
            chrom: record.chrom.clone(),
            feature,
            start: record.start.clone(),
            end: record.end.clone(),
            strand: record.strand.clone(),
            attrs,
        };
    }
    if MRNA_SEARCH_RE.is_match(&feature) {
        feature = "mRNA".to_string();
        if let Some(values) = pop_attr(&mut attrs, "gene_id") {
            merge_parent(&mut attrs, values);
        } else if let Some(values) = pop_attr(&mut attrs, "geneID") {
            merge_parent(&mut attrs, values);
        } else if let Some(values) = pop_attr(&mut attrs, "gene_name") {
            merge_parent(&mut attrs, values);
        }
        if let Some(values) = pop_attr(&mut attrs, "transcript_id") {
            set_attr(&mut attrs, "ID", values);
        }
        return PositionRecord {
            chrom: record.chrom.clone(),
            feature,
            start: record.start.clone(),
            end: record.end.clone(),
            strand: record.strand.clone(),
            attrs,
        };
    }
    let is_exon = EXON_RE.is_match(&feature);
    let is_cds = CDS_RE.is_match(&feature);
    let is_utr = UTR_RE.is_match(&feature);
    let is_stop = STOP_RE.is_match(&feature);
    let is_start = START_RE.is_match(&feature);
    if !(is_exon || is_cds || is_utr || is_stop || is_start) {
        return record.clone();
    }
    if let Some(values) = pop_attr(&mut attrs, "transcript_id") {
        set_attr(&mut attrs, "Parent", values);
    } else if is_exon {
        if let Some(values) = pop_attr(&mut attrs, "transcriptId") {
            set_attr(&mut attrs, "Parent", values);
        }
    } else if is_cds {
        if let Some(values) = pop_attr(&mut attrs, "proteinId") {
            set_attr(&mut attrs, "Parent", values);
        }
    } else if is_start || is_stop {
        if let Some(values) = pop_attr(&mut attrs, "transcriptId") {
            set_attr(&mut attrs, "Parent", values);
        } else if let Some(values) = pop_attr(&mut attrs, "proteinId") {
            set_attr(&mut attrs, "Parent", values);
        } else if let Some(values) = pop_attr(&mut attrs, "name") {
            merge_parent(&mut attrs, values);
        }
    }
    PositionRecord {
        chrom: record.chrom.clone(),
        feature,
        start: record.start.clone(),
        end: record.end.clone(),
        strand: record.strand.clone(),
        attrs,
    }
}

fn is_mrna_exact(feature: &str) -> bool {
    feature.eq_ignore_ascii_case("mRNA") || feature.eq_ignore_ascii_case("transcript")
}

fn compile_target_pattern(target_feature: &str) -> Result<PythonRegex, String> {
    let pattern = format!("^(?:{target_feature})$");
    PythonRegex::compile(&pattern, true).map_err(|error| error.to_string())
}

fn write_row(
    handle: &mut Option<File>,
    preview: &mut PreviewBuffer,
    row: &str,
) -> Result<(), String> {
    if let Some(file) = handle {
        file.write_all(row.as_bytes())
            .map_err(|error| error.to_string())?;
        file.write_all(b"\n").map_err(|error| error.to_string())?;
    }
    preview.add_row(row);
    Ok(())
}

pub(crate) fn extract_gene_position(
    input_path: &Path,
    target_feature: &str,
    gene_output_path: Option<&Path>,
    chr_output_path: Option<&Path>,
    display_limit: usize,
) -> Result<ExtractStats, String> {
    let target_pattern = compile_target_pattern(target_feature)?;
    let (file_type, records) = read_records(input_path)?;

    let mut mrna_attr_order = Vec::new();
    let mut seen_mrna_attrs = HashSet::new();
    for record in &records {
        if !is_mrna_exact(&record.feature) {
            continue;
        }
        let converted = if file_type == GxfType::Gtf {
            convert_gtf_to_gff(record)
        } else {
            record.clone()
        };
        for (key, _) in &converted.attrs {
            if seen_mrna_attrs.insert(key.clone()) {
                mrna_attr_order.push(key.clone());
            }
        }
    }

    let mut gene_handle = match gene_output_path {
        Some(path) => Some(File::create(path).map_err(|error| error.to_string())?),
        None => None,
    };
    let mut chr_handle = match chr_output_path {
        Some(path) => Some(File::create(path).map_err(|error| error.to_string())?),
        None => None,
    };

    let gene_limit = display_limit.saturating_sub(100_000);
    let mut gene_preview = PreviewBuffer::new(gene_limit);
    let mut primary_count = 0usize;
    let mut fallback_count = 0usize;
    let mut target_match_count = 0usize;
    let mut missing_parent = 0usize;
    let mut missing_id = 0usize;
    let mut target_parent_regions: Vec<(String, Region)> = Vec::new();
    let mut target_region_index: HashMap<String, usize> = HashMap::new();
    let mut process_gene_ids: HashSet<String> = HashSet::new();
    let mut chrom_lengths: Vec<(String, BigInt)> = Vec::new();
    let mut chrom_index: HashMap<String, usize> = HashMap::new();

    for record in &records {
        let record_max = if record.start >= record.end {
            record.start.clone()
        } else {
            record.end.clone()
        };
        if let Some(existing) = chrom_index.get(&record.chrom).copied() {
            if record_max > chrom_lengths[existing].1 {
                chrom_lengths[existing].1 = record_max;
            }
        } else {
            chrom_index.insert(record.chrom.clone(), chrom_lengths.len());
            chrom_lengths.push((record.chrom.clone(), record_max));
        }

        if target_pattern.is_match(&record.feature) {
            target_match_count += 1;
            let converted = if file_type == GxfType::Gtf {
                convert_gtf_to_gff(record)
            } else {
                record.clone()
            };
            let parent = first_value(&converted.attrs, "Parent");
            match parent {
                None => missing_parent += 1,
                Some(parent) => {
                    if let Some(index) = target_region_index.get(&parent).copied() {
                        let region = &mut target_parent_regions[index].1;
                        if record.start < region.start {
                            region.start = record.start.clone();
                        }
                        if record.end > region.end {
                            region.end = record.end.clone();
                        }
                    } else {
                        target_region_index.insert(parent.clone(), target_parent_regions.len());
                        target_parent_regions.push((
                            parent,
                            Region {
                                chrom: record.chrom.clone(),
                                start: record.start.clone(),
                                end: record.end.clone(),
                            },
                        ));
                    }
                }
            }
        }

        if is_mrna_exact(&record.feature) {
            let converted = if file_type == GxfType::Gtf {
                convert_gtf_to_gff(record)
            } else {
                record.clone()
            };
            let attrs = &converted.attrs;
            let Some(feature_id) = first_value(attrs, "ID") else {
                missing_id += 1;
                continue;
            };
            process_gene_ids.insert(feature_id.clone());
            let mut row_fields = vec![
                record.chrom.clone(),
                feature_id.clone(),
                record.start.to_string(),
                record.end.to_string(),
                record.strand.clone(),
            ];
            for key in &mrna_attr_order {
                let value_text = match attr_values(attrs, key) {
                    Some(values) => values.join(";;;"),
                    None => format!("{feature_id}-NA"),
                };
                row_fields.push(key.clone());
                row_fields.push(value_text);
            }
            write_row(&mut gene_handle, &mut gene_preview, &row_fields.join("\t"))?;
            primary_count += 1;
        }
    }

    for (parent_id, region) in &target_parent_regions {
        if process_gene_ids.contains(parent_id) {
            continue;
        }
        fallback_count += 1;
        write_row(
            &mut gene_handle,
            &mut gene_preview,
            &[
                region.chrom.clone(),
                parent_id.clone(),
                region.end.to_string(),
                region.start.to_string(),
            ]
            .join("\t"),
        )?;
    }
    drop(gene_handle.take());

    let gene_count = primary_count + fallback_count;
    let gene_preview_text = gene_preview.text();
    let chr_preview_limit = display_limit.saturating_sub(gene_preview_text.chars().count());
    let mut chr_preview = PreviewBuffer::new(chr_preview_limit);
    let mut chr_count = 0usize;
    for (chrom, max_end) in &chrom_lengths {
        write_row(
            &mut chr_handle,
            &mut chr_preview,
            &format!("{chrom}\t{max_end}"),
        )?;
        chr_count += 1;
    }
    drop(chr_handle.take());

    let chr_preview_text = chr_preview.text();
    let mut preview = String::from("# Gene Position\n");
    if gene_count == 0 {
        preview.push_str("(no rows)\n");
    } else if !gene_preview_text.is_empty() {
        preview.push_str(&gene_preview_text);
    }
    if gene_preview.truncated {
        preview.push_str(
            "# ... Gene Position preview truncated. Set an output file for the complete table. ...\n",
        );
    }
    preview.push_str("\n# Chr Length Info\n");
    if chr_count == 0 {
        preview.push_str("(no rows)\n");
    } else if !chr_preview_text.is_empty() {
        preview.push_str(&chr_preview_text);
    }
    if chr_preview.truncated {
        preview.push_str(
            "# ... Chr Length Info preview truncated. Set an output file for the complete table. ...\n",
        );
    }

    Ok(ExtractStats {
        primary_count,
        fallback_count,
        gene_count,
        chr_count,
        target_match_count,
        missing_parent,
        missing_id,
        gene_preview_truncated: gene_preview.truncated,
        chr_preview_truncated: chr_preview.truncated,
        preview,
    })
}

fn input_stem(input: &str) -> String {
    super::python_stem::python_stem(input)
}

fn derived_output_path(input_path: &str, directory: &str, suffix: &str) -> String {
    let stem = if input_path.is_empty() {
        "gxf".to_string()
    } else {
        input_stem(input_path)
    };
    Path::new(directory)
        .join(format!("{stem}{suffix}"))
        .to_string_lossy()
        .into_owned()
}

fn prepare_output_path(
    input_path: &str,
    raw: &str,
    suffix: &str,
    label: &str,
) -> Result<Option<String>, String> {
    if raw.is_empty() {
        return Ok(None);
    }
    let path = if Path::new(raw).is_dir() {
        derived_output_path(input_path, raw, suffix)
    } else {
        raw.to_string()
    };
    let absolute = python_abspath(Path::new(&path));
    if let Some(parent) = absolute.parent() {
        if !parent.is_dir() {
            return Err(format!(
                "{label} directory does not exist: {}",
                parent.display()
            ));
        }
    }
    Ok(Some(path))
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

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GXF Gene Position page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_gxf_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_gxf_browse_btn")?;
    let gene_entry = widget::<gtk::Entry>(builder, "output_gene_pos_entry")?;
    let gene_btn = widget::<gtk::Button>(builder, "output_gene_pos_browse_btn")?;
    let chr_entry = widget::<gtk::Entry>(builder, "output_chr_len_entry")?;
    let chr_btn = widget::<gtk::Button>(builder, "output_chr_len_browse_btn")?;
    let target_entry = widget::<gtk::Entry>(builder, "target_feature_entry")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_file_chooser(
        &input_btn,
        &input_entry,
        window,
        false,
        "Select Input GFF3/GTF File",
    );
    bind_file_chooser(
        &gene_btn,
        &gene_entry,
        window,
        true,
        "Save Gene Position File",
    );
    bind_file_chooser(
        &chr_btn,
        &chr_entry,
        window,
        true,
        "Save Optional Chr Length Info File",
    );
    attach_input_drop(&input_entry);
    attach_output_drop(&gene_entry, &input_entry, ".genePos.txt");
    attach_output_drop(&chr_entry, &input_entry, ".chrLenInfo.txt");

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_entry_for_run = input_entry.clone();
    let gene_entry_for_run = gene_entry.clone();
    let chr_entry_for_run = chr_entry.clone();
    let target_entry_for_run = target_entry.clone();
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    run_button.connect_clicked(move |_| {
        let input_path = input_entry_for_run.text().trim().to_string();
        if input_path.is_empty() || !Path::new(&input_path).is_file() {
            append_log(
                &log_for_run,
                &format!(
                    "[GXFGenePos] Error: Input GFF3/GTF file not found: {}",
                    if input_path.is_empty() {
                        "(not set)"
                    } else {
                        &input_path
                    }
                ),
            );
            return;
        }
        let target_feature = target_entry_for_run.text().trim().to_string();
        if let Err(error) = compile_target_pattern(&target_feature) {
            append_log(
                &log_for_run,
                &format!(
                    "[GXFGenePos] Error: invalid Target Feature regex {}: {error}",
                    python_repr(&target_feature)
                ),
            );
            return;
        }
        let gene_raw = gene_entry_for_run.text().trim().to_string();
        let chr_raw = chr_entry_for_run.text().trim().to_string();
        let gene_output_path = match prepare_output_path(
            &input_path,
            &gene_raw,
            ".genePos.txt",
            "Gene Position output",
        ) {
            Ok(path) => path,
            Err(error) => {
                append_log(&log_for_run, &format!("[GXFGenePos] Error: {error}"));
                return;
            }
        };
        if !gene_raw.is_empty() && Path::new(&gene_raw).is_dir() {
            if let Some(path) = &gene_output_path {
                gene_entry_for_run.set_text(path);
            }
        }
        let chr_output_path = match prepare_output_path(
            &input_path,
            &chr_raw,
            ".chrLenInfo.txt",
            "Chr Length output",
        ) {
            Ok(path) => path,
            Err(error) => {
                append_log(&log_for_run, &format!("[GXFGenePos] Error: {error}"));
                return;
            }
        };
        if !chr_raw.is_empty() && Path::new(&chr_raw).is_dir() {
            if let Some(path) = &chr_output_path {
                chr_entry_for_run.set_text(path);
            }
        }

        let input_real = real_path(&input_path);
        if let Some(gene_path) = &gene_output_path {
            if real_path(gene_path) == input_real {
                append_log(
                    &log_for_run,
                    "[GXFGenePos] Error: Gene Position output must not overwrite the input file.",
                );
                return;
            }
        }
        if let Some(chr_path) = &chr_output_path {
            if real_path(chr_path) == input_real {
                append_log(
                    &log_for_run,
                    "[GXFGenePos] Error: Chr Length output must not overwrite the input file.",
                );
                return;
            }
        }
        if let (Some(gene_path), Some(chr_path)) = (&gene_output_path, &chr_output_path) {
            if real_path(gene_path) == real_path(chr_path) {
                append_log(
                    &log_for_run,
                    "[GXFGenePos] Error: Gene Position and Chr Length outputs must be different files.",
                );
                return;
            }
        }

        append_log(
            &log_for_run,
            &format!(
                "[GXFGenePos] Starting: input={input_path}, target_feature={}, genePos={}, chrLen={}",
                python_repr(&target_feature),
                gene_output_path.as_deref().unwrap_or("(Result)"),
                chr_output_path.as_deref().unwrap_or("(none)")
            ),
        );

        let input_for_worker = PathBuf::from(&input_path);
        let target_for_worker = target_feature;
        let gene_for_worker = gene_output_path.clone();
        let chr_for_worker = chr_output_path.clone();
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        state.run(
            move || {
                extract_gene_position(
                    &input_for_worker,
                    &target_for_worker,
                    gene_for_worker.as_deref().map(Path::new),
                    chr_for_worker.as_deref().map(Path::new),
                    1_000_000,
                )
            },
            move |outcome| match outcome {
                Ok(stats) => {
                    let mut message = format!(
                        "[GXFGenePos] Finished: {} gene-position row(s) ({} mRNA/transcript, {} target-feature parent fallback), {} chromosome row(s); target-feature matches={}.",
                        stats.gene_count,
                        stats.primary_count,
                        stats.fallback_count,
                        stats.chr_count,
                        stats.target_match_count
                    );
                    if let Some(path) = &gene_output_path {
                        message.push_str(&format!(
                            "\n[GXFGenePos] Gene Position written to: {path}"
                        ));
                    }
                    if let Some(path) = &chr_output_path {
                        message.push_str(&format!(
                            "\n[GXFGenePos] Chr Length Info written to: {path}"
                        ));
                    }
                    append_log(&log_for_done, &message);
                    if stats.fallback_count > 0 {
                        append_log(
                            &log_for_done,
                            "[GXFGenePos] Fixed CDS to Parent Info. Automately.",
                        );
                    }
                    if stats.missing_parent > 0 {
                        append_log(
                            &log_for_done,
                            &format!(
                                "[GXFGenePos] Warning: {} target feature record(s) had no Parent attribute and were skipped.",
                                stats.missing_parent
                            ),
                        );
                    }
                    if stats.missing_id > 0 {
                        append_log(
                            &log_for_done,
                            &format!(
                                "[GXFGenePos] Warning: {} mRNA/transcript record(s) had no ID attribute and were skipped.",
                                stats.missing_id
                            ),
                        );
                    }
                    if stats.target_match_count == 0 {
                        append_log(
                            &log_for_done,
                            "[GXFGenePos] Note: no feature matched Target Feature; only mRNA/transcript rows were produced.",
                        );
                    }
                    set_result(&result_for_done, &stats.preview);
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[GXFGenePos] Error: {error}"));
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

fn attach_output_drop(entry: &gtk::Entry, input_entry: &gtk::Entry, suffix: &'static str) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_entry = entry.clone();
    let drop_input = input_entry.clone();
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
            let input_text = drop_input.text();
            let input_path = input_text.trim();
            let derived = derived_output_path(input_path, &path.to_string_lossy(), suffix);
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
            "gntools-rs-gxf-gene-pos-{}-{}-{}",
            std::process::id(),
            id,
            name
        ))
    }

    fn read(path: &Path) -> String {
        std::fs::read_to_string(path).unwrap()
    }

    fn fixture(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/gxf_gene_pos")
            .join(name)
    }

    fn stats_text(stats: &ExtractStats) -> String {
        format!(
            "primary_count={}\nfallback_count={}\ngene_count={}\nchr_count={}\ntarget_match_count={}\nmissing_parent={}\nmissing_id={}\ngene_preview_truncated={}\nchr_preview_truncated={}\n",
            stats.primary_count,
            stats.fallback_count,
            stats.gene_count,
            stats.chr_count,
            stats.target_match_count,
            stats.missing_parent,
            stats.missing_id,
            if stats.gene_preview_truncated {
                "True"
            } else {
                "False"
            },
            if stats.chr_preview_truncated {
                "True"
            } else {
                "False"
            },
        )
    }

    fn run_fixture(
        name: &str,
        ext: &str,
        input_text: &str,
        target: &str,
        display_limit: usize,
    ) -> ExtractStats {
        let root = temp_path(name);
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join(format!("{name}.{ext}"));
        std::fs::write(&input, input_text).unwrap();
        let gene_output = root.join(format!("{name}.genePos.txt"));
        let chr_output = root.join(format!("{name}.chrLenInfo.txt"));
        let stats = extract_gene_position(
            &input,
            target,
            Some(&gene_output),
            Some(&chr_output),
            display_limit,
        )
        .unwrap();
        assert_eq!(
            read(&gene_output),
            read(&fixture(&format!("{name}.genePos.txt")))
        );
        assert_eq!(
            read(&chr_output),
            read(&fixture(&format!("{name}.chrLenInfo.txt")))
        );
        assert_eq!(
            stats.preview,
            read(&fixture(&format!("{name}.preview.txt")))
        );
        assert_eq!(
            stats_text(&stats),
            read(&fixture(&format!("{name}.stats.txt")))
        );
        let _ = std::fs::remove_dir_all(root);
        stats
    }

    #[test]
    fn extract_outputs_previews_and_stats_match_python() {
        let gff = include_str!("../../tests/fixtures/gxf_gene_pos/gff.in.gff3");
        let stats = run_fixture("gff", "gff3", gff, "cds", 1_000_000);
        assert_eq!(stats.primary_count, 3);
        assert_eq!(stats.fallback_count, 1);
        assert_eq!(stats.gene_count, 4);
        assert_eq!(stats.chr_count, 2);
        assert_eq!(stats.target_match_count, 5);
        assert_eq!(stats.missing_parent, 1);
        assert_eq!(stats.missing_id, 1);

        let gtf = include_str!("../../tests/fixtures/gxf_gene_pos/gtf.in.gtf");
        let stats = run_fixture("gtf", "gtf", gtf, "cds", 1_000_000);
        assert_eq!(stats.primary_count, 2);
        assert_eq!(stats.gene_count, 2);
        assert_eq!(stats.fallback_count, 0);
        assert_eq!(stats.chr_count, 1);

        run_fixture("nomatch", "gff3", gff, "no_such_feature", 1_000_000);
        run_fixture("truncated", "gff3", gff, "cds", 300);
    }

    #[test]
    fn path_preparation_and_errors_match_python() {
        assert_eq!(
            derived_output_path("/tmp/in/sample.gff3", "/tmp/out", ".genePos.txt"),
            "/tmp/out/sample.genePos.txt"
        );
        assert_eq!(
            derived_output_path("", "/tmp/out", ".chrLenInfo.txt"),
            "/tmp/out/gxf.chrLenInfo.txt"
        );

        let root = temp_path("paths");
        std::fs::create_dir_all(&root).unwrap();
        assert_eq!(
            prepare_output_path(
                "/tmp/in/sample.gff3",
                "",
                ".genePos.txt",
                "Gene Position output"
            )
            .unwrap(),
            None
        );
        let directory = root.to_string_lossy();
        assert_eq!(
            prepare_output_path(
                "/tmp/in/sample.gff3",
                &directory,
                ".genePos.txt",
                "Gene Position output"
            )
            .unwrap(),
            Some(
                root.join("sample.genePos.txt")
                    .to_string_lossy()
                    .into_owned()
            )
        );
        let explicit = root.join("explicit.txt");
        assert_eq!(
            prepare_output_path(
                "/tmp/in/sample.gff3",
                &explicit.to_string_lossy(),
                ".genePos.txt",
                "Gene Position output"
            )
            .unwrap(),
            Some(explicit.to_string_lossy().into_owned())
        );
        let missing = root.join("missing").join("out.txt");
        let expected_parent = python_abspath(&root.join("missing"));
        assert_eq!(
            prepare_output_path(
                "/tmp/in/sample.gff3",
                &missing.to_string_lossy(),
                ".genePos.txt",
                "Gene Position output"
            )
            .unwrap_err(),
            format!(
                "Gene Position output directory does not exist: {}",
                expected_parent.display()
            )
        );

        let undetected = root.join("undetected.gff3");
        std::fs::write(&undetected, "# only comments\n").unwrap();
        assert_eq!(
            extract_gene_position(&undetected, "cds", None, None, 1_000_000).unwrap_err(),
            "No GFF3/GTF records found in the input file."
        );
        let input = root.join("input.gff3");
        std::fs::write(&input, "chr1\tsrc\tmRNA\t1\t2\t.\t+\t.\tID=t1\n").unwrap();
        assert!(extract_gene_position(&input, "[", None, None, 1_000_000).is_err());
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn huge_coordinates_are_preserved_in_gene_position_outputs() {
        let root = temp_path("huge");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("input.gff3");
        let start = "100000000000000000000000000000000000000000";
        let end = "100000000000000000000000000000000000000100";
        std::fs::write(
            &input,
            format!(
                "##gff-version 3\nchr1\tsrc\tgene\t{start}\t{end}\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t{start}\t{end}\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t{start}\t{end}\t.\t+\t.\tID=e1;Parent=t1\nchr1\tsrc\tCDS\t{start}\t{end}\t.\t+\t0\tID=c1;Parent=t1\n"
            ),
        )
        .unwrap();
        let gene_output = root.join("genes.txt");
        let chr_output = root.join("chr.txt");
        let stats = extract_gene_position(
            &input,
            "cds",
            Some(&gene_output),
            Some(&chr_output),
            1_000_000,
        )
        .unwrap();
        assert_eq!(stats.chr_count, 1);
        assert_eq!(read(&chr_output), format!("chr1\t{end}\n"));
        let text = read(&gene_output);
        assert!(text.contains(end), "{text}");
        assert!(!text.contains(&i64::MAX.to_string()));
        let _ = std::fs::remove_dir_all(root);
    }
}
