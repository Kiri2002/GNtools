use std::cell::Cell;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::rc::Rc;

use flate2::read::MultiGzDecoder;
use gtk::prelude::*;
use num_bigint::BigInt;
use num_traits::{Signed, ToPrimitive, Zero};

use super::RunState;
use super::gxf_io::parse_python_bigint;
use super::sequence_pattern_locate::python_float_str;
use super::table_cast::py_splitlines;
use super::tau_calc::java_double_to_string;

const SYNTENIC_ATTRIBUTE_KEYS: [&str; 13] = [
    "exact",
    "gene_boundary_changed",
    "utr_added",
    "utr_lost",
    "utr_exon_added",
    "utr_exon_removed",
    "utr_refined",
    "coding_exon_gain",
    "coding_exon_loss",
    "exon_boundary_refined",
    "cds_change",
    "cds_boundary_refined",
    "isoform_change",
];

const CHANGE_LOG_COLUMNS: [&str; 24] = [
    "before_gene",
    "after_gene",
    "seqid",
    "before_start",
    "before_end",
    "after_start",
    "after_end",
    "before_gene_start",
    "before_gene_end",
    "after_gene_start",
    "after_gene_end",
    "strand",
    "match_type",
    "change_subtype",
    "before_length",
    "after_length",
    "before_gene_length",
    "after_gene_length",
    "before_exons",
    "after_exons",
    "before_cds",
    "after_cds",
    "before_mrnas",
    "after_mrnas",
];

const CURATION_CORE_COLUMNS: [&str; 22] = [
    "species_id",
    "Species",
    "total_before_genes",
    "total_after_genes",
    "changed_before_genes",
    "changed_before_pct",
    "changed_after_genes",
    "changed_after_pct",
    "new_loci_no_overlap",
    "deleted_loci_no_overlap",
    "split_events",
    "merge_events",
    "rep_transcript_pairs",
    "rep_structural_changed",
    "rep_structural_changed_pct",
    "rep_exon_changed",
    "rep_exon_changed_before_pct",
    "rep_exon_changed_after_pct",
    "rep_exon_count_changed",
    "rep_exon_boundary_changed_same_count",
    "rep_cds_count_changed",
    "rep_cds_boundary_changed_same_count",
];

const CURATION_SUMMARY_COLUMNS: [&str; 8] = [
    "input_file_1",
    "input_file_2",
    "deleted_loci",
    "new_loci",
    "split_events",
    "merge_events",
    "exon_changes_in_file_1",
    "exon_changes_in_file_2",
];

const CURATION_SUMMARY_COLUMN_INFO_COLUMNS: [&str; 2] = ["column", "description"];

const MATCH_TYPE_COLORS: [(&str, &str); 8] = [
    ("syntenic", "65,105,225"),
    ("split", "245,133,24"),
    ("merge", "128,85,170"),
    ("complex", "214,39,40"),
    ("novel", "44,160,44"),
    ("deleted", "120,120,120"),
    ("unresolved_overlap_before", "150,95,50"),
    ("unresolved_overlap_after", "150,95,50"),
];
const DEFAULT_COLOR: &str = "80,80,80";

const KEEP_TYPES: [&str; 7] = [
    "gene",
    "mRNA",
    "transcript",
    "exon",
    "CDS",
    "five_prime_UTR",
    "three_prime_UTR",
];

#[allow(dead_code)]
#[derive(Clone, Debug)]
enum CsvValue {
    Empty,
    Bool(bool),
    Int(i64),
    BigInt(BigInt),
    Float(f64),
    Str(String),
}

impl CsvValue {
    fn value_str(&self) -> String {
        match self {
            Self::Empty => String::new(),
            Self::Bool(value) => if *value { "true" } else { "false" }.to_string(),
            Self::Int(value) => value.to_string(),
            Self::BigInt(value) => value.to_string(),
            Self::Float(value) => java_double_to_string(*value),
            Self::Str(value) => value.clone(),
        }
    }

    fn as_int(&self) -> i64 {
        match self {
            Self::Empty => 0,
            Self::Int(value) => *value,
            Self::BigInt(value) => {
                i64::try_from(value).unwrap_or(if value.sign() == num_bigint::Sign::Minus {
                    i64::MIN
                } else {
                    i64::MAX
                })
            }
            Self::Float(value) => *value as i64,
            Self::Bool(value) => {
                if *value {
                    1
                } else {
                    0
                }
            }
            Self::Str(value) => {
                if value.is_empty() {
                    0
                } else {
                    value
                        .parse::<f64>()
                        .map(|number| number as i64)
                        .unwrap_or(0)
                }
            }
        }
    }

    fn as_string_value(&self, default: &str) -> String {
        let text = self.value_str();
        if text.is_empty() {
            default.to_string()
        } else {
            text
        }
    }
}

fn shortest_decimal_parts(value: f64) -> (String, i32) {
    let text = format!("{:?}", value.abs());
    let lower = text.to_ascii_lowercase();
    let (mantissa, exponent) = if let Some(index) = lower.find('e') {
        let exponent = lower[index + 1..].parse::<i32>().unwrap_or(0);
        (&lower[..index], exponent)
    } else {
        (lower.as_str(), 0)
    };
    let (integer_part, fraction_part) = match mantissa.split_once('.') {
        Some((left, right)) => (left, right),
        None => (mantissa, ""),
    };
    let mut digits = format!("{integer_part}{fraction_part}");
    digits = digits.trim_start_matches('0').to_string();
    let mut exp10 = exponent - fraction_part.len() as i32;
    let stripped = digits.trim_end_matches('0').to_string();
    exp10 += (digits.len() - stripped.len()) as i32;
    let digits = if stripped.is_empty() {
        "0".to_string()
    } else {
        stripped
    };
    (digits, exp10)
}

fn java_fixed2(value: f64) -> String {
    if value.is_nan() {
        return "NaN".to_string();
    }
    if value.is_infinite() {
        return if value > 0.0 { "Infinity" } else { "-Infinity" }.to_string();
    }
    if value == 0.0 {
        return if value.is_sign_negative() {
            "-0.00"
        } else {
            "0.00"
        }
        .to_string();
    }
    let sign = if value < 0.0 { "-" } else { "" };
    let (digits, exp10) = shortest_decimal_parts(value);
    let exponent = exp10 + 2;
    let cents: i128;
    if exponent >= 0 {
        let base: i128 = digits.parse().unwrap_or(0);
        if exponent > 30 {
            cents = base.saturating_mul(10i128.saturating_pow(exponent as u32));
        } else {
            cents = base * 10i128.pow(exponent as u32);
        }
    } else {
        let shift = (-exponent) as usize;
        if shift > digits.len() {
            cents = 0;
        } else {
            let quotient = &digits[..digits.len() - shift];
            let mut result = if quotient.is_empty() {
                0
            } else {
                quotient.parse::<i128>().unwrap_or(0)
            };
            if digits.as_bytes()[digits.len() - shift] >= b'5' {
                result += 1;
            }
            cents = result;
        }
    }
    format!("{sign}{}.{:02}", cents / 100, cents % 100)
}

fn csv_escape(value: &str) -> String {
    if value.contains(',') || value.contains('"') || value.contains('\n') || value.contains('\r') {
        format!("\"{}\"", value.replace('"', "\"\""))
    } else {
        value.to_string()
    }
}

fn write_csv(path: &Path, columns: &[String], rows: &[Vec<CsvValue>]) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|error| error.to_string())?;
        }
    }
    let mut text = String::new();
    text.push_str(&columns.join(","));
    text.push('\n');
    for row in rows {
        let values: Vec<String> = row
            .iter()
            .map(|value| csv_escape(&value.value_str()))
            .collect();
        text.push_str(&values.join(","));
        text.push('\n');
    }
    std::fs::write(path, text).map_err(|error| error.to_string())
}

#[derive(Clone, Debug)]
struct UtrFeature {
    start: BigInt,
    end: BigInt,
    utr_type: String,
}

#[derive(Clone, Debug)]
struct MRNAModel {
    mrna_id: String,
    exons: Vec<(BigInt, BigInt)>,
    cds: Vec<(BigInt, BigInt)>,
    utrs: Vec<UtrFeature>,
    has_explicit_exon: bool,
    exons_are_inferred: bool,
}

impl MRNAModel {
    fn new(mrna_id: String) -> Self {
        Self {
            mrna_id,
            exons: Vec::new(),
            cds: Vec::new(),
            utrs: Vec::new(),
            has_explicit_exon: false,
            exons_are_inferred: false,
        }
    }

    fn exon_count(&self) -> usize {
        self.exons.len()
    }

    fn cds_length(&self) -> BigInt {
        self.cds.iter().map(|(start, end)| end - start + 1).sum()
    }

    fn has_five_prime_utr(&self) -> bool {
        self.utrs.iter().any(|utr| utr.utr_type == "five_prime_UTR")
    }

    fn has_three_prime_utr(&self) -> bool {
        self.utrs
            .iter()
            .any(|utr| utr.utr_type == "three_prime_UTR")
    }

    fn five_prime_utr_length(&self) -> BigInt {
        self.utrs
            .iter()
            .filter(|utr| utr.utr_type == "five_prime_UTR")
            .map(|utr| utr.end.clone() - &utr.start + 1)
            .sum()
    }

    fn three_prime_utr_length(&self) -> BigInt {
        self.utrs
            .iter()
            .filter(|utr| utr.utr_type == "three_prime_UTR")
            .map(|utr| utr.end.clone() - &utr.start + 1)
            .sum()
    }
}

#[derive(Clone, Debug)]
struct GeneModel {
    gene_id: String,
    seqid: String,
    start: BigInt,
    end: BigInt,
    strand: String,
    raw_start: BigInt,
    raw_end: BigInt,
    mrnas: Vec<MRNAModel>,
}

impl GeneModel {
    fn length(&self) -> BigInt {
        self.end.clone() - &self.start + 1
    }

    fn mrna_count(&self) -> usize {
        self.mrnas.len()
    }

    fn total_exon_count(&self) -> usize {
        self.mrnas.iter().map(MRNAModel::exon_count).sum()
    }

    fn total_cds_length(&self) -> BigInt {
        self.mrnas.iter().map(MRNAModel::cds_length).sum()
    }

    fn primary_mrna(&self) -> Option<&MRNAModel> {
        let mut best: Option<&MRNAModel> = None;
        for mrna in &self.mrnas {
            if let Some(current) = best {
                if mrna.cds_length() <= current.cds_length()
                    && (mrna.cds_length() != current.cds_length()
                        || mrna.exon_count() <= current.exon_count())
                {
                    continue;
                }
            }
            best = Some(mrna);
        }
        best
    }
}

struct GeneSet {
    genes: Vec<GeneModel>,
    #[allow(dead_code)]
    index: HashMap<String, usize>,
}

impl GeneSet {
    #[allow(dead_code)]
    fn get(&self, gene_id: &str) -> Option<&GeneModel> {
        self.index.get(gene_id).map(|index| &self.genes[*index])
    }
}

#[derive(Clone, Debug)]
struct RawFeature {
    seqid: String,
    feature_type: String,
    start: BigInt,
    end: BigInt,
    strand: String,
    attributes: HashMap<String, Vec<String>>,
}

fn read_gff3_text(path: &Path) -> Result<String, String> {
    let gzip = path
        .file_name()
        .map(|name| name.to_string_lossy().ends_with(".gz"))
        .unwrap_or(false);
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    if gzip {
        let mut decoder = MultiGzDecoder::new(&bytes[..]);
        let mut decoded = Vec::new();
        decoder
            .read_to_end(&mut decoded)
            .map_err(|error| error.to_string())?;
        Ok(String::from_utf8_lossy(&decoded).into_owned())
    } else {
        Ok(String::from_utf8_lossy(&bytes).into_owned())
    }
}

fn parse_attributes(attribute_text: &str) -> HashMap<String, Vec<String>> {
    let mut attributes: HashMap<String, Vec<String>> = HashMap::new();
    for raw_part in attribute_text.split(';') {
        let part = raw_part.trim();
        if part.is_empty() {
            continue;
        }
        let Some((key, value)) = part.split_once('=') else {
            continue;
        };
        attributes
            .entry(key.trim().to_string())
            .or_default()
            .push(value.trim().to_string());
    }
    attributes
}

fn attr_values<'a>(attributes: &'a HashMap<String, Vec<String>>, key: &str) -> &'a [String] {
    if let Some(values) = attributes.get(key) {
        return values.as_slice();
    }
    attributes
        .get(&key.to_lowercase())
        .map(Vec::as_slice)
        .unwrap_or(&[])
}

fn normalize_attribute_ids(values: &[String], prefixes: &[&str]) -> Vec<String> {
    let mut normalized = Vec::new();
    let mut seen = HashSet::new();
    for raw in values {
        for part in raw.split(',') {
            let mut item = part.trim();
            if item.is_empty() {
                continue;
            }
            for prefix in prefixes {
                if let Some(rest) = item.strip_prefix(prefix) {
                    item = rest;
                    break;
                }
            }
            if item.is_empty() || seen.contains(item) {
                continue;
            }
            seen.insert(item.to_string());
            normalized.push(item.to_string());
        }
    }
    normalized
}

fn normalize_attribute_id(values: &[String], prefixes: &[&str]) -> String {
    normalize_attribute_ids(values, prefixes)
        .into_iter()
        .next()
        .unwrap_or_default()
}

fn parse_gff3(path: &Path) -> Result<Vec<RawFeature>, String> {
    let text = read_gff3_text(path)?;
    let mut features = Vec::new();
    for line in py_splitlines(&text) {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != 9 {
            continue;
        }
        let start = parse_python_bigint(fields[3])?;
        let end = parse_python_bigint(fields[4])?;
        features.push(RawFeature {
            seqid: fields[0].to_string(),
            feature_type: fields[2].to_string(),
            start,
            end,
            strand: fields[6].to_string(),
            attributes: parse_attributes(fields[8]),
        });
    }
    Ok(features)
}

fn sort_mrna_features(mrna: &mut MRNAModel) {
    mrna.exons
        .sort_by_key(|exon| (exon.0.clone(), exon.1.clone()));
    mrna.cds.sort_by_key(|cds| (cds.0.clone(), cds.1.clone()));
    mrna.utrs.sort_by(|left, right| {
        (left.start.clone(), left.end.clone(), &left.utr_type).cmp(&(
            right.start.clone(),
            right.end.clone(),
            &right.utr_type,
        ))
    });
}

fn add_missing_utr(
    missing: &mut Vec<UtrFeature>,
    present_utr_types: &HashSet<String>,
    start: BigInt,
    end: BigInt,
    utr_type: &str,
) {
    if start <= end && !present_utr_types.contains(utr_type) {
        missing.push(UtrFeature {
            start,
            end,
            utr_type: utr_type.to_string(),
        });
    }
}

fn derive_missing_utrs(gene_strand: &str, mrna: &mut MRNAModel) {
    if mrna.cds.is_empty() {
        return;
    }
    let cds_start = mrna.cds.iter().map(|cds| cds.0.clone()).min().unwrap();
    let cds_end = mrna.cds.iter().map(|cds| cds.1.clone()).max().unwrap();
    let before_cds_type = if gene_strand == "-" {
        "three_prime_UTR"
    } else {
        "five_prime_UTR"
    };
    let after_cds_type = if gene_strand == "-" {
        "five_prime_UTR"
    } else {
        "three_prime_UTR"
    };
    let present_utr_types: HashSet<String> =
        mrna.utrs.iter().map(|utr| utr.utr_type.clone()).collect();
    let mut missing = Vec::new();
    if mrna.exons.is_empty() {
        return;
    }
    for (exon_start, exon_end) in &mrna.exons {
        if exon_end < &cds_start {
            add_missing_utr(
                &mut missing,
                &present_utr_types,
                exon_start.clone(),
                exon_end.clone(),
                before_cds_type,
            );
            continue;
        }
        if exon_start > &cds_end {
            add_missing_utr(
                &mut missing,
                &present_utr_types,
                exon_start.clone(),
                exon_end.clone(),
                after_cds_type,
            );
            continue;
        }
        add_missing_utr(
            &mut missing,
            &present_utr_types,
            exon_start.clone(),
            &cds_start - 1,
            before_cds_type,
        );
        add_missing_utr(
            &mut missing,
            &present_utr_types,
            &cds_end + 1,
            exon_end.clone(),
            after_cds_type,
        );
    }
    mrna.utrs.extend(missing);
    sort_mrna_features(mrna);
}

fn derive_missing_exons(mrna: &mut MRNAModel) {
    if !mrna.exons.is_empty() {
        return;
    }
    let mut intervals: Vec<(BigInt, BigInt)> = mrna.cds.clone();
    intervals.extend(
        mrna.utrs
            .iter()
            .map(|utr| (utr.start.clone(), utr.end.clone())),
    );
    if intervals.is_empty() {
        return;
    }
    intervals.sort_by_key(|interval| (interval.0.clone(), interval.1.clone()));
    let mut merged = vec![intervals[0].clone()];
    for current in &intervals[1..] {
        let last = merged.last_mut().unwrap();
        if current.0 <= &last.1 + 1 {
            last.1 = last.1.clone().max(current.1.clone());
            continue;
        }
        merged.push(current.clone());
    }
    mrna.exons = merged;
    mrna.exons_are_inferred = true;
}

struct GeneBuild {
    gene_id: String,
    seqid: String,
    start: BigInt,
    end: BigInt,
    strand: String,
    raw_start: BigInt,
    raw_end: BigInt,
    mrna_indices: Vec<usize>,
}

fn parse_gff3_to_models(path: &Path, gene_scope: &str) -> Result<GeneSet, String> {
    let features: Vec<RawFeature> = parse_gff3(path)?
        .into_iter()
        .filter(|feature| KEEP_TYPES.contains(&feature.feature_type.as_str()))
        .collect();

    let mut genes: Vec<GeneBuild> = Vec::new();
    let mut gene_index: HashMap<String, usize> = HashMap::new();
    for feature in &features {
        if feature.feature_type != "gene" {
            continue;
        }
        let gene_id = normalize_attribute_id(attr_values(&feature.attributes, "ID"), &["gene:"]);
        if gene_id.is_empty() {
            continue;
        }
        let build = GeneBuild {
            gene_id: gene_id.clone(),
            seqid: feature.seqid.clone(),
            start: feature.start.clone(),
            end: feature.end.clone(),
            strand: feature.strand.clone(),
            raw_start: feature.start.clone(),
            raw_end: feature.end.clone(),
            mrna_indices: Vec::new(),
        };
        if let Some(index) = gene_index.get(&gene_id).copied() {
            genes[index] = build;
        } else {
            gene_index.insert(gene_id, genes.len());
            genes.push(build);
        }
    }

    let mut mrnas: Vec<MRNAModel> = Vec::new();
    let mut mrna_index: HashMap<String, usize> = HashMap::new();
    for feature in &features {
        if feature.feature_type != "mRNA" && feature.feature_type != "transcript" {
            continue;
        }
        let mrna_id =
            normalize_attribute_id(attr_values(&feature.attributes, "ID"), &["transcript:"]);
        if mrna_id.is_empty() {
            continue;
        }
        if let Some(index) = mrna_index.get(&mrna_id).copied() {
            mrnas[index] = MRNAModel::new(mrna_id);
        } else {
            mrna_index.insert(mrna_id.clone(), mrnas.len());
            mrnas.push(MRNAModel::new(mrna_id));
        }
    }

    for feature in &features {
        if feature.feature_type != "mRNA" && feature.feature_type != "transcript" {
            continue;
        }
        let mrna_id =
            normalize_attribute_id(attr_values(&feature.attributes, "ID"), &["transcript:"]);
        let Some(mrna_index_value) = mrna_index.get(&mrna_id).copied() else {
            continue;
        };
        for gene_id in
            normalize_attribute_ids(attr_values(&feature.attributes, "Parent"), &["gene:"])
        {
            if let Some(gene_index_value) = gene_index.get(&gene_id).copied() {
                if !genes[gene_index_value]
                    .mrna_indices
                    .contains(&mrna_index_value)
                {
                    genes[gene_index_value].mrna_indices.push(mrna_index_value);
                }
            }
        }
    }

    for feature in &features {
        if feature.feature_type != "exon"
            && feature.feature_type != "CDS"
            && feature.feature_type != "five_prime_UTR"
            && feature.feature_type != "three_prime_UTR"
        {
            continue;
        }
        for mrna_id in
            normalize_attribute_ids(attr_values(&feature.attributes, "Parent"), &["transcript:"])
        {
            let Some(index) = mrna_index.get(&mrna_id).copied() else {
                continue;
            };
            let mrna = &mut mrnas[index];
            match feature.feature_type.as_str() {
                "exon" => {
                    mrna.exons
                        .push((feature.start.clone(), feature.end.clone()));
                    mrna.has_explicit_exon = true;
                }
                "CDS" => mrna.cds.push((feature.start.clone(), feature.end.clone())),
                "five_prime_UTR" | "three_prime_UTR" => {
                    mrna.utrs.push(UtrFeature {
                        start: feature.start.clone(),
                        end: feature.end.clone(),
                        utr_type: feature.feature_type.clone(),
                    });
                }
                _ => {}
            }
        }
    }

    for gene in &mut genes {
        let indices = gene.mrna_indices.clone();
        let strand = gene.strand.clone();
        for index in &indices {
            sort_mrna_features(&mut mrnas[*index]);
        }
        for index in &indices {
            derive_missing_utrs(&strand, &mut mrnas[*index]);
        }
        for index in &indices {
            derive_missing_exons(&mut mrnas[*index]);
        }
        for index in &indices {
            sort_mrna_features(&mut mrnas[*index]);
        }
        gene.mrna_indices.retain(|index| {
            let mrna = &mrnas[*index];
            mrna.has_explicit_exon || !mrna.cds.is_empty()
        });
        let mut starts = Vec::new();
        let mut ends = Vec::new();
        for index in &gene.mrna_indices {
            let mrna = &mrnas[*index];
            if !mrna.exons.is_empty() {
                starts.push(mrna.exons.iter().map(|exon| exon.0.clone()).min().unwrap());
                ends.push(mrna.exons.iter().map(|exon| exon.1.clone()).max().unwrap());
                continue;
            }
            if !mrna.cds.is_empty() {
                starts.push(mrna.cds.iter().map(|cds| cds.0.clone()).min().unwrap());
                ends.push(mrna.cds.iter().map(|cds| cds.1.clone()).max().unwrap());
                continue;
            }
            if mrna.utrs.is_empty() {
                continue;
            }
            starts.push(mrna.utrs.iter().map(|utr| utr.start.clone()).min().unwrap());
            ends.push(mrna.utrs.iter().map(|utr| utr.end.clone()).max().unwrap());
        }
        if starts.is_empty() {
            continue;
        }
        gene.start = starts.iter().min().unwrap().clone();
        gene.end = ends.iter().max().unwrap().clone();
    }

    let mut final_genes: Vec<GeneModel> = Vec::new();
    for gene in genes {
        if gene.mrna_indices.is_empty() {
            continue;
        }
        let keep = match gene_scope {
            "mrna" => !gene.mrna_indices.is_empty(),
            "coding" => {
                gene.mrna_indices
                    .iter()
                    .map(|index| mrnas[*index].cds_length())
                    .sum::<BigInt>()
                    > BigInt::from(0)
            }
            "all" => true,
            other => return Err(format!("Unsupported gene_scope: {other}")),
        };
        if !keep {
            continue;
        }
        let mrnas_for_gene = gene
            .mrna_indices
            .iter()
            .map(|index| mrnas[*index].clone())
            .collect();
        final_genes.push(GeneModel {
            gene_id: gene.gene_id,
            seqid: gene.seqid,
            start: gene.start,
            end: gene.end,
            strand: gene.strand,
            raw_start: gene.raw_start,
            raw_end: gene.raw_end,
            mrnas: mrnas_for_gene,
        });
    }
    let mut index = HashMap::new();
    for (position, gene) in final_genes.iter().enumerate() {
        index.insert(gene.gene_id.clone(), position);
    }
    Ok(GeneSet {
        genes: final_genes,
        index,
    })
}

fn overlap_len(a_start: &BigInt, a_end: &BigInt, b_start: &BigInt, b_end: &BigInt) -> BigInt {
    let overlap: BigInt = a_end.min(b_end) - a_start.max(b_start) + 1;
    overlap.max(BigInt::from(0))
}

fn merge_intervals(intervals: &[(BigInt, BigInt)]) -> Vec<(BigInt, BigInt)> {
    let mut valid: Vec<(BigInt, BigInt)> = intervals
        .iter()
        .cloned()
        .filter(|(start, end)| start > &BigInt::from(0) && end > &BigInt::from(0) && start <= end)
        .collect();
    valid.sort_by_key(|interval| (interval.0.clone(), interval.1.clone()));
    if valid.is_empty() {
        return valid;
    }
    let mut merged = vec![valid[0].clone()];
    for current in valid.iter().skip(1) {
        let last = merged.last_mut().unwrap();
        if current.0 <= &last.1 + 1 {
            last.1 = last.1.clone().max(current.1.clone());
            continue;
        }
        merged.push(current.clone());
    }
    merged
}

fn interval_total_length(intervals: &[(BigInt, BigInt)]) -> BigInt {
    merge_intervals(intervals)
        .iter()
        .map(|(start, end)| end - start + 1)
        .sum()
}

fn interval_overlap_length(
    left_intervals: &[(BigInt, BigInt)],
    right_intervals: &[(BigInt, BigInt)],
) -> BigInt {
    let left = merge_intervals(left_intervals);
    let right = merge_intervals(right_intervals);
    let mut total = BigInt::from(0);
    let mut left_index = 0;
    let mut right_index = 0;
    while left_index < left.len() && right_index < right.len() {
        let left_interval = &left[left_index];
        let right_interval = &right[right_index];
        total += overlap_len(
            &left_interval.0,
            &left_interval.1,
            &right_interval.0,
            &right_interval.1,
        );
        if left_interval.1 < right_interval.1 {
            left_index += 1;
            continue;
        }
        right_index += 1;
    }
    total
}

fn mrna_feature_intervals(mrna: &MRNAModel) -> Vec<(BigInt, BigInt)> {
    if !mrna.exons.is_empty() {
        return mrna.exons.clone();
    }
    let mut intervals = mrna.cds.clone();
    intervals.extend(
        mrna.utrs
            .iter()
            .map(|utr| (utr.start.clone(), utr.end.clone())),
    );
    intervals
}

fn gene_feature_intervals(gene: &GeneModel) -> Vec<(BigInt, BigInt)> {
    let mut intervals = Vec::new();
    for mrna in &gene.mrnas {
        intervals.extend(mrna_feature_intervals(mrna));
    }
    if !intervals.is_empty() {
        return merge_intervals(&intervals);
    }
    vec![(gene.start.clone(), gene.end.clone())]
}

fn mrna_cds_intervals(mrna: &MRNAModel) -> Vec<(BigInt, BigInt)> {
    mrna.cds.clone()
}

fn gene_lacks_explicit_exons(gene: &GeneModel) -> bool {
    for mrna in &gene.mrnas {
        if mrna.exons.is_empty() || mrna.exons_are_inferred {
            continue;
        }
        return false;
    }
    true
}

fn gene_transcript_interval_sets<'a>(
    gene: &'a GeneModel,
    cds_only: bool,
    fallback_to_gene_span: bool,
) -> Vec<(Option<&'a MRNAModel>, Vec<(BigInt, BigInt)>)> {
    let mut sets = Vec::new();
    for mrna in &gene.mrnas {
        let intervals = if cds_only {
            mrna_cds_intervals(mrna)
        } else {
            mrna_feature_intervals(mrna)
        };
        let intervals = merge_intervals(&intervals);
        if intervals.is_empty() {
            continue;
        }
        sets.push((Some(mrna), intervals));
    }
    if sets.is_empty() && fallback_to_gene_span {
        sets.push((None, vec![(gene.start.clone(), gene.end.clone())]));
    }
    sets
}

#[derive(Clone, Debug)]
struct TranscriptOverlapMetrics {
    score: f64,
    jaccard: f64,
    overlap: BigInt,
    left_length: BigInt,
    right_length: BigInt,
    left_id: String,
    right_id: String,
}

fn mrna_id(mrna: Option<&MRNAModel>) -> String {
    mrna.map(|value| value.mrna_id.clone()).unwrap_or_default()
}

fn compare_transcript_overlap_metrics(
    a: &TranscriptOverlapMetrics,
    b: &TranscriptOverlapMetrics,
) -> i32 {
    if a.score != b.score {
        return if a.score < b.score { -1 } else { 1 };
    }
    if a.jaccard != b.jaccard {
        return if a.jaccard < b.jaccard { -1 } else { 1 };
    }
    if a.overlap != b.overlap {
        return if a.overlap < b.overlap { -1 } else { 1 };
    }
    let left_delta = -(&a.left_length - &a.right_length).abs();
    let right_delta = -(&b.left_length - &b.right_length).abs();
    if left_delta != right_delta {
        return if left_delta < right_delta { -1 } else { 1 };
    }
    if a.left_id != b.left_id {
        return if a.left_id < b.left_id { -1 } else { 1 };
    }
    if a.right_id != b.right_id {
        return if a.right_id < b.right_id { -1 } else { 1 };
    }
    0
}

fn best_transcript_overlap_metrics(
    a: &GeneModel,
    b: &GeneModel,
    cds_only: bool,
    fallback_to_gene_span: bool,
) -> TranscriptOverlapMetrics {
    let mut best = TranscriptOverlapMetrics {
        score: 0.0,
        jaccard: 0.0,
        overlap: BigInt::from(0),
        left_length: BigInt::from(0),
        right_length: BigInt::from(0),
        left_id: String::new(),
        right_id: String::new(),
    };
    let left_sets = gene_transcript_interval_sets(a, cds_only, fallback_to_gene_span);
    let right_sets = gene_transcript_interval_sets(b, cds_only, fallback_to_gene_span);
    for (left_mrna, left_intervals) in &left_sets {
        let left_length = interval_total_length(left_intervals);
        if left_length.is_zero() {
            continue;
        }
        for (right_mrna, right_intervals) in &right_sets {
            let right_length = interval_total_length(right_intervals);
            if right_length.is_zero() {
                continue;
            }
            let overlap = interval_overlap_length(left_intervals, right_intervals);
            if overlap.is_zero() {
                continue;
            }
            let score = overlap.to_f64().unwrap_or(f64::INFINITY)
                / left_length
                    .clone()
                    .min(right_length.clone())
                    .to_f64()
                    .unwrap_or(f64::INFINITY);
            let union = &left_length + &right_length - &overlap;
            let jaccard = if union.is_zero() {
                0.0
            } else {
                overlap.to_f64().unwrap_or(f64::INFINITY) / union.to_f64().unwrap_or(f64::INFINITY)
            };
            let candidate = TranscriptOverlapMetrics {
                score,
                jaccard,
                overlap,
                left_length: left_length.clone(),
                right_length: right_length.clone(),
                left_id: mrna_id(*left_mrna),
                right_id: mrna_id(*right_mrna),
            };
            if compare_transcript_overlap_metrics(&candidate, &best) <= 0 {
                continue;
            }
            best = candidate;
        }
    }
    best
}

fn cds_compatible_reciprocal_overlap(a: &GeneModel, b: &GeneModel) -> f64 {
    if !gene_lacks_explicit_exons(a) && !gene_lacks_explicit_exons(b) {
        return 0.0;
    }
    best_transcript_overlap_metrics(a, b, true, false).score
}

fn cds_overlap_ratio(a: &GeneModel, b: &GeneModel) -> f64 {
    best_transcript_overlap_metrics(a, b, true, false).score
}

fn any_feature_overlap_len(a: &GeneModel, b: &GeneModel) -> BigInt {
    interval_overlap_length(&gene_feature_intervals(a), &gene_feature_intervals(b))
}

fn feature_overlap_len(a: &GeneModel, b: &GeneModel) -> BigInt {
    best_transcript_overlap_metrics(a, b, false, true).overlap
}

fn reciprocal_overlap(a: &GeneModel, b: &GeneModel) -> f64 {
    best_transcript_overlap_metrics(a, b, false, true)
        .score
        .max(cds_compatible_reciprocal_overlap(a, b))
}

fn containment_overlap(a: &GeneModel, b: &GeneModel) -> f64 {
    best_transcript_overlap_metrics(a, b, false, true).score
}

fn jaccard_overlap(a: &GeneModel, b: &GeneModel) -> f64 {
    best_transcript_overlap_metrics(a, b, false, true).jaccard
}

#[derive(Clone, Copy, Debug)]
struct Pair {
    before: usize,
    after: usize,
    score: f64,
    jaccard: f64,
}

#[derive(Default)]
struct Diagnostics {
    same_strand_overlaps: usize,
    containment_pairs_filtered_by_reciprocal: usize,
}

#[derive(Default)]
struct WeakRejected {
    before: HashSet<String>,
    after: HashSet<String>,
}

fn find_overlapping_pairs(
    before_list: &[usize],
    after_list: &[usize],
    before_genes: &GeneSet,
    after_genes: &GeneSet,
    min_reciprocal: f64,
    overlap_mode: &str,
    mut diagnostics: Option<&mut Diagnostics>,
    mut weak_rejected: Option<&mut WeakRejected>,
) -> Result<Vec<Pair>, String> {
    if overlap_mode != "reciprocal" && overlap_mode != "containment" {
        return Err(format!("Unsupported overlap_mode: {overlap_mode}"));
    }
    let mut pairs = Vec::new();
    let mut before_index = 0usize;
    let mut active_before: Vec<usize> = Vec::new();
    for after_index in after_list {
        let after = &after_genes.genes[*after_index];
        active_before.retain(|index| !(before_genes.genes[*index].end < after.start));
        while before_index < before_list.len()
            && before_genes.genes[before_list[before_index]].start <= after.end
        {
            active_before.push(before_list[before_index]);
            before_index += 1;
        }
        for before_index_value in &active_before {
            let before = &before_genes.genes[*before_index_value];
            if before.strand != after.strand {
                continue;
            }
            if feature_overlap_len(before, after).is_zero() {
                continue;
            }
            let reciprocal = reciprocal_overlap(before, after);
            let containment = containment_overlap(before, after);
            if let Some(diag) = diagnostics.as_deref_mut() {
                diag.same_strand_overlaps += 1;
            }
            if containment >= min_reciprocal && reciprocal < min_reciprocal {
                if let Some(diag) = diagnostics.as_deref_mut() {
                    diag.containment_pairs_filtered_by_reciprocal += 1;
                }
                if let Some(weak) = weak_rejected.as_deref_mut() {
                    weak.before.insert(before.gene_id.clone());
                    weak.after.insert(after.gene_id.clone());
                }
            }
            let score = if overlap_mode == "reciprocal" {
                reciprocal
            } else {
                containment
            };
            if !(score >= min_reciprocal) {
                continue;
            }
            pairs.push(Pair {
                before: *before_index_value,
                after: *after_index,
                score,
                jaccard: jaccard_overlap(before, after),
            });
        }
    }
    Ok(pairs)
}

fn group_by_seqid(genes: &GeneSet) -> Vec<(String, Vec<usize>)> {
    let mut groups: Vec<(String, Vec<usize>)> = Vec::new();
    let mut group_index: HashMap<String, usize> = HashMap::new();
    for (index, gene) in genes.genes.iter().enumerate() {
        if let Some(position) = group_index.get(&gene.seqid).copied() {
            groups[position].1.push(index);
        } else {
            group_index.insert(gene.seqid.clone(), groups.len());
            groups.push((gene.seqid.clone(), vec![index]));
        }
    }
    for (_, group) in &mut groups {
        group.sort_by(|left, right| {
            let left_gene = &genes.genes[*left];
            let right_gene = &genes.genes[*right];
            (
                left_gene.start.clone(),
                left_gene.end.clone(),
                &left_gene.gene_id,
            )
                .cmp(&(
                    right_gene.start.clone(),
                    right_gene.end.clone(),
                    &right_gene.gene_id,
                ))
        });
    }
    groups
}

fn count_without_overlap(
    query_groups: &[(String, Vec<usize>)],
    target_groups: &[(String, Vec<usize>)],
    query_genes: &GeneSet,
    target_genes: &GeneSet,
) -> usize {
    let target_map: HashMap<&str, &Vec<usize>> = target_groups
        .iter()
        .map(|(seqid, group)| (seqid.as_str(), group))
        .collect();
    let mut count = 0usize;
    for (seqid, query_group) in query_groups {
        let target_group = target_map.get(seqid.as_str()).copied();
        let empty: Vec<usize> = Vec::new();
        let target_group = target_group.unwrap_or(&empty);
        let mut active: Vec<usize> = Vec::new();
        let mut target_index = 0usize;
        for query_index in query_group {
            let query = &query_genes.genes[*query_index];
            active.retain(|index| !(target_genes.genes[*index].end < query.start));
            while target_index < target_group.len()
                && target_genes.genes[target_group[target_index]].start <= query.end
            {
                active.push(target_group[target_index]);
                target_index += 1;
            }
            let mut has_overlap = false;
            for target_index_value in &active {
                if !any_feature_overlap_len(query, &target_genes.genes[*target_index_value])
                    .is_positive()
                {
                    continue;
                }
                has_overlap = true;
                break;
            }
            if !has_overlap {
                count += 1;
            }
        }
    }
    count
}

fn count_no_overlap_loci(before_genes: &GeneSet, after_genes: &GeneSet) -> (usize, usize) {
    let before_by_seq = group_by_seqid(before_genes);
    let after_by_seq = group_by_seqid(after_genes);
    let no_overlap_after =
        count_without_overlap(&after_by_seq, &before_by_seq, after_genes, before_genes);
    let no_overlap_before =
        count_without_overlap(&before_by_seq, &after_by_seq, before_genes, after_genes);
    (no_overlap_after, no_overlap_before)
}

fn compare_pair_quality(a: &Pair, b: &Pair, before_genes: &GeneSet, after_genes: &GeneSet) -> i32 {
    let a_cds = cds_overlap_ratio(&before_genes.genes[a.before], &after_genes.genes[a.after]);
    let b_cds = cds_overlap_ratio(&before_genes.genes[b.before], &after_genes.genes[b.after]);
    let a_flag = a_cds >= 0.5;
    let b_flag = b_cds >= 0.5;
    if a_flag != b_flag {
        return if a_flag { 1 } else { -1 };
    }
    if a_cds != b_cds {
        return if a_cds < b_cds { -1 } else { 1 };
    }
    if a.jaccard != b.jaccard {
        return if a.jaccard < b.jaccard { -1 } else { 1 };
    }
    if a.score != b.score {
        return if a.score < b.score { -1 } else { 1 };
    }
    0
}

fn prune_containment_bridge_edges(
    containment_pairs: &[Pair],
    reciprocal_pairs: &[Pair],
    before_genes: &GeneSet,
    after_genes: &GeneSet,
) -> (Vec<Pair>, usize) {
    let mut all_pairs: Vec<Pair> = Vec::new();
    let mut seen: HashSet<(usize, usize)> = HashSet::new();
    for pair in containment_pairs.iter().chain(reciprocal_pairs.iter()) {
        let key = (pair.before, pair.after);
        if seen.contains(&key) {
            continue;
        }
        seen.insert(key);
        all_pairs.push(*pair);
    }
    let mut best_after_by_before: HashMap<usize, usize> = HashMap::new();
    let mut best_before_by_after: HashMap<usize, usize> = HashMap::new();
    for (pair_index, pair) in all_pairs.iter().enumerate() {
        match best_after_by_before.get(&pair.before).copied() {
            None => {
                best_after_by_before.insert(pair.before, pair_index);
            }
            Some(best_index) => {
                if compare_pair_quality(pair, &all_pairs[best_index], before_genes, after_genes) > 0
                {
                    best_after_by_before.insert(pair.before, pair_index);
                }
            }
        }
        if let Some(best_index) = best_before_by_after.get(&pair.after).copied() {
            if compare_pair_quality(pair, &all_pairs[best_index], before_genes, after_genes) <= 0 {
                continue;
            }
        }
        best_before_by_after.insert(pair.after, pair_index);
    }
    let mut mutual_anchor_after_by_before: HashMap<usize, usize> = HashMap::new();
    let mut mutual_anchor_before_by_after: HashMap<usize, usize> = HashMap::new();
    for (pair_index, pair) in all_pairs.iter().enumerate() {
        if best_after_by_before.get(&pair.before).copied() != Some(pair_index)
            || best_before_by_after.get(&pair.after).copied() != Some(pair_index)
        {
            continue;
        }
        if cds_overlap_ratio(
            &before_genes.genes[pair.before],
            &after_genes.genes[pair.after],
        ) < 0.5
            && pair.jaccard < 0.5
            && pair.score < 0.95
        {
            continue;
        }
        mutual_anchor_after_by_before.insert(pair.before, pair.after);
        mutual_anchor_before_by_after.insert(pair.after, pair.before);
    }
    let mut pruned = Vec::new();
    let mut pruned_count = 0usize;
    for pair in containment_pairs {
        let before_anchor = mutual_anchor_after_by_before.get(&pair.before).copied();
        let after_anchor = mutual_anchor_before_by_after.get(&pair.after).copied();
        let bridges = before_anchor.is_some()
            && after_anchor.is_some()
            && before_anchor != Some(pair.after)
            && after_anchor != Some(pair.before);
        let low_support = cds_overlap_ratio(
            &before_genes.genes[pair.before],
            &after_genes.genes[pair.after],
        ) < 0.5
            && pair.jaccard < 0.25;
        if bridges && low_support {
            pruned_count += 1;
            continue;
        }
        pruned.push(*pair);
    }
    (pruned, pruned_count)
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum Node {
    Before(usize),
    After(usize),
}

#[derive(Clone, Copy)]
struct GenePair {
    before: usize,
    after: usize,
}

struct SplitEvent {
    before: usize,
    afters: Vec<usize>,
}

struct MergeEvent {
    befores: Vec<usize>,
    after: usize,
}

struct ComplexEvent {
    befores: Vec<usize>,
    afters: Vec<usize>,
    edge_pairs: Vec<GenePair>,
}

#[derive(Default)]
struct ResolvedMatches {
    syntenic: Vec<GenePair>,
    split: Vec<SplitEvent>,
    merge: Vec<MergeEvent>,
    complex: Vec<ComplexEvent>,
    novel: Vec<usize>,
    deleted: Vec<usize>,
}

fn resolve_matches(
    pairs: &[Pair],
    before_genes: &GeneSet,
    after_genes: &GeneSet,
) -> ResolvedMatches {
    let mut adjacency: HashMap<Node, Vec<Node>> = HashMap::new();
    let mut before_nodes: Vec<Node> = Vec::new();
    let mut after_nodes: Vec<Node> = Vec::new();
    let mut direct_pair_ids: HashSet<(usize, usize)> = HashSet::new();
    for pair in pairs {
        let before_node = Node::Before(pair.before);
        let after_node = Node::After(pair.after);
        adjacency.entry(before_node).or_default().push(after_node);
        adjacency.entry(after_node).or_default().push(before_node);
        if !before_nodes.contains(&before_node) {
            before_nodes.push(before_node);
        }
        if !after_nodes.contains(&after_node) {
            after_nodes.push(after_node);
        }
        direct_pair_ids.insert((pair.before, pair.after));
    }
    let mut all_nodes = before_nodes;
    all_nodes.extend(after_nodes);
    let mut visited: HashSet<Node> = HashSet::new();
    let mut loci: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();
    for node in all_nodes {
        if visited.contains(&node) {
            continue;
        }
        let mut component = Vec::new();
        let mut stack = vec![node];
        while let Some(current) = stack.pop() {
            if visited.contains(&current) {
                continue;
            }
            visited.insert(current);
            component.push(current);
            if let Some(neighbors) = adjacency.get(&current) {
                for neighbor in neighbors {
                    if visited.contains(neighbor) {
                        continue;
                    }
                    stack.push(*neighbor);
                }
            }
        }
        let mut component_before: Vec<usize> = component
            .iter()
            .filter_map(|node| match node {
                Node::Before(index) => Some(*index),
                Node::After(_) => None,
            })
            .collect();
        let mut component_after: Vec<usize> = component
            .iter()
            .filter_map(|node| match node {
                Node::Before(_) => None,
                Node::After(index) => Some(*index),
            })
            .collect();
        component_before.sort_by(|left, right| {
            before_genes.genes[*left]
                .gene_id
                .cmp(&before_genes.genes[*right].gene_id)
        });
        component_after.sort_by(|left, right| {
            after_genes.genes[*left]
                .gene_id
                .cmp(&after_genes.genes[*right].gene_id)
        });
        if component_before.is_empty() && component_after.is_empty() {
            continue;
        }
        loci.push((component_before, component_after));
    }
    let mut resolved = ResolvedMatches::default();
    let mut matched_before: HashSet<usize> = HashSet::new();
    let mut matched_after: HashSet<usize> = HashSet::new();
    for (component_before, component_after) in loci {
        let nb = component_before.len();
        let na = component_after.len();
        if nb == 1 && na == 1 {
            resolved.syntenic.push(GenePair {
                before: component_before[0],
                after: component_after[0],
            });
            matched_before.insert(component_before[0]);
            matched_after.insert(component_after[0]);
            continue;
        }
        if nb == 1 && na >= 2 {
            let before = component_before[0];
            for after in &component_after {
                matched_after.insert(*after);
            }
            resolved.split.push(SplitEvent {
                before,
                afters: component_after,
            });
            matched_before.insert(before);
            continue;
        }
        if nb >= 2 && na == 1 {
            for before in &component_before {
                matched_before.insert(*before);
            }
            let after = component_after[0];
            resolved.merge.push(MergeEvent {
                befores: component_before,
                after,
            });
            matched_after.insert(after);
            continue;
        }
        if nb < 2 || na < 2 {
            continue;
        }
        for before in &component_before {
            matched_before.insert(*before);
        }
        for after in &component_after {
            matched_after.insert(*after);
        }
        let mut edge_pairs = Vec::new();
        for before in &component_before {
            for after in &component_after {
                if !direct_pair_ids.contains(&(*before, *after)) {
                    continue;
                }
                edge_pairs.push(GenePair {
                    before: *before,
                    after: *after,
                });
            }
        }
        resolved.complex.push(ComplexEvent {
            befores: component_before,
            afters: component_after,
            edge_pairs,
        });
    }
    for (after_index, _) in after_genes.genes.iter().enumerate() {
        if matched_after.contains(&after_index) {
            continue;
        }
        resolved.novel.push(after_index);
    }
    for (before_index, _) in before_genes.genes.iter().enumerate() {
        if matched_before.contains(&before_index) {
            continue;
        }
        resolved.deleted.push(before_index);
    }
    resolved
}

fn exon_signature(mrna: &MRNAModel) -> String {
    let mut parts: Vec<String> = mrna
        .exons
        .iter()
        .map(|(start, end)| format!("{start}:{end}"))
        .collect();
    parts.sort();
    parts.join("|")
}

fn cds_signature(mrna: &MRNAModel) -> String {
    let mut parts: Vec<String> = mrna
        .cds
        .iter()
        .map(|(start, end)| format!("{start}:{end}"))
        .collect();
    parts.sort();
    parts.join("|")
}

fn utr_signature(mrna: &MRNAModel) -> String {
    let mut parts: Vec<String> = mrna
        .utrs
        .iter()
        .map(|utr| format!("{}:{}:{}", utr.start, utr.end, utr.utr_type))
        .collect();
    parts.sort();
    parts.join("|")
}

fn transcript_signature(mrna: &MRNAModel) -> String {
    format!(
        "({})({})({})",
        exon_signature(mrna),
        cds_signature(mrna),
        utr_signature(mrna)
    )
}

fn gene_structure_signature(gene: &GeneModel) -> String {
    let mut parts: Vec<String> = gene.mrnas.iter().map(transcript_signature).collect();
    parts.sort();
    parts.join("||")
}

fn exon_overlaps_cds(exon: &(BigInt, BigInt), cds_features: &[(BigInt, BigInt)]) -> bool {
    for cds in cds_features {
        if !overlap_len(&exon.0, &exon.1, &cds.0, &cds.1).is_positive() {
            continue;
        }
        return true;
    }
    false
}

fn coding_exon_count(mrna: &MRNAModel) -> usize {
    if !mrna.exons.is_empty() {
        return mrna
            .exons
            .iter()
            .filter(|exon| exon_overlaps_cds(exon, &mrna.cds))
            .count();
    }
    mrna.cds.len()
}

fn utr_only_exon_count(mrna: &MRNAModel) -> usize {
    if !mrna.exons.is_empty() {
        return mrna
            .exons
            .iter()
            .filter(|exon| !exon_overlaps_cds(exon, &mrna.cds))
            .count();
    }
    if mrna.utrs.is_empty() {
        0
    } else {
        mrna.utrs.len()
    }
}

fn signature_set(signature: &str) -> HashSet<String> {
    if signature.is_empty() {
        return HashSet::new();
    }
    signature.split('|').map(str::to_string).collect()
}

fn intersection_size(a: &HashSet<String>, b: &HashSet<String>) -> usize {
    a.iter().filter(|item| b.contains(*item)).count()
}

#[derive(Clone)]
struct TranscriptScore {
    exact: bool,
    cds_equal: bool,
    exons_equal: bool,
    utrs_equal: bool,
    common_cds: usize,
    common_exons: usize,
    common_utrs: usize,
    cds_length_delta_neg: BigInt,
    exon_count_delta_neg: i64,
    after_cds_length: BigInt,
    after_exon_count: i64,
    after_mrna_id: String,
}

impl TranscriptScore {
    fn compare_to(&self, other: &Self) -> i32 {
        for (left, right) in [
            (self.exact, other.exact),
            (self.cds_equal, other.cds_equal),
            (self.exons_equal, other.exons_equal),
            (self.utrs_equal, other.utrs_equal),
        ] {
            if left != right {
                return if left { 1 } else { -1 };
            }
        }
        for (left, right) in [
            (
                BigInt::from(self.common_cds),
                BigInt::from(other.common_cds),
            ),
            (
                BigInt::from(self.common_exons),
                BigInt::from(other.common_exons),
            ),
            (
                BigInt::from(self.common_utrs),
                BigInt::from(other.common_utrs),
            ),
            (
                self.cds_length_delta_neg.clone(),
                other.cds_length_delta_neg.clone(),
            ),
        ] {
            if left != right {
                return if left < right { -1 } else { 1 };
            }
        }
        if self.exon_count_delta_neg != other.exon_count_delta_neg {
            return if self.exon_count_delta_neg < other.exon_count_delta_neg {
                -1
            } else {
                1
            };
        }
        if self.after_cds_length != other.after_cds_length {
            return if self.after_cds_length < other.after_cds_length {
                -1
            } else {
                1
            };
        }
        if self.after_exon_count != other.after_exon_count {
            return if self.after_exon_count < other.after_exon_count {
                -1
            } else {
                1
            };
        }
        if self.after_mrna_id != other.after_mrna_id {
            return if self.after_mrna_id < other.after_mrna_id {
                -1
            } else {
                1
            };
        }
        0
    }
}

fn transcript_match_score(before: &MRNAModel, after: &MRNAModel) -> TranscriptScore {
    let b_exons = exon_signature(before);
    let a_exons = exon_signature(after);
    let b_cds = cds_signature(before);
    let a_cds = cds_signature(after);
    let b_utrs = utr_signature(before);
    let a_utrs = utr_signature(after);
    TranscriptScore {
        exact: b_exons == a_exons && b_cds == a_cds && b_utrs == a_utrs,
        cds_equal: b_cds == a_cds,
        exons_equal: b_exons == a_exons,
        utrs_equal: b_utrs == a_utrs,
        common_cds: intersection_size(&signature_set(&b_cds), &signature_set(&a_cds)),
        common_exons: intersection_size(&signature_set(&b_exons), &signature_set(&a_exons)),
        common_utrs: intersection_size(&signature_set(&b_utrs), &signature_set(&a_utrs)),
        cds_length_delta_neg: -(before.cds_length() - after.cds_length()).abs(),
        exon_count_delta_neg: -(before.exon_count() as i64 - after.exon_count() as i64).abs(),
        after_cds_length: after.cds_length(),
        after_exon_count: after.exon_count() as i64,
        after_mrna_id: after.mrna_id.clone(),
    }
}

fn select_representative_mrna_pair<'a>(
    before_gene: &'a GeneModel,
    after_gene: &'a GeneModel,
) -> (Option<&'a MRNAModel>, Option<&'a MRNAModel>) {
    if before_gene.mrnas.is_empty() || after_gene.mrnas.is_empty() {
        return (before_gene.primary_mrna(), after_gene.primary_mrna());
    }
    let before = before_gene.primary_mrna();
    let Some(before_mrna) = before else {
        return (before_gene.primary_mrna(), after_gene.primary_mrna());
    };
    let mut best: Option<&MRNAModel> = None;
    let mut best_score: Option<TranscriptScore> = None;
    for candidate in &after_gene.mrnas {
        let score = transcript_match_score(before_mrna, candidate);
        if let (Some(_), Some(current_score)) = (best, best_score.as_ref()) {
            if score.compare_to(current_score) <= 0 {
                continue;
            }
        }
        best = Some(candidate);
        best_score = Some(score);
    }
    (Some(before_mrna), best)
}

#[derive(Default)]
struct RepSummary {
    rep_transcript_pairs: usize,
    rep_structural_changed: usize,
    rep_exon_count_changed: usize,
    rep_exon_boundary_changed_same_count: usize,
    rep_cds_count_changed: usize,
    rep_cds_boundary_changed_same_count: usize,
}

fn summarize_representative_transcript_changes(
    syntenic_pairs: &[GenePair],
    before_genes: &GeneSet,
    after_genes: &GeneSet,
) -> RepSummary {
    let mut summary = RepSummary::default();
    for pair in syntenic_pairs {
        let before_gene = &before_genes.genes[pair.before];
        let after_gene = &after_genes.genes[pair.after];
        let (before, after) = select_representative_mrna_pair(before_gene, after_gene);
        let (Some(before), Some(after)) = (before, after) else {
            continue;
        };
        summary.rep_transcript_pairs += 1;
        let mut exon_changed = false;
        let mut cds_changed = false;
        if before.exon_count() != after.exon_count() {
            summary.rep_exon_count_changed += 1;
            exon_changed = true;
        } else if exon_signature(before) != exon_signature(after) {
            summary.rep_exon_boundary_changed_same_count += 1;
            exon_changed = true;
        }
        if before.cds.len() != after.cds.len() {
            summary.rep_cds_count_changed += 1;
            cds_changed = true;
        } else if cds_signature(before) != cds_signature(after) {
            summary.rep_cds_boundary_changed_same_count += 1;
            cds_changed = true;
        }
        if !exon_changed && !cds_changed {
            continue;
        }
        summary.rep_structural_changed += 1;
    }
    summary
}

fn gene_boundary_changed(before: &GeneModel, after: &GeneModel, boundary_tol: &BigInt) -> bool {
    (&before.start - &after.start).abs() > *boundary_tol
        || (&before.end - &after.end).abs() > *boundary_tol
}

fn relative_change(before: &BigInt, after: &BigInt) -> f64 {
    if before.is_positive() {
        (after - before).abs().to_f64().unwrap_or(f64::INFINITY)
            / before.to_f64().unwrap_or(f64::INFINITY)
    } else if after.is_positive() {
        1.0
    } else {
        0.0
    }
}

fn compute_syntenic_attributes(
    before: &GeneModel,
    after: &GeneModel,
    boundary_tol: &BigInt,
    cds_change_pct: f64,
    utr_change_pct: f64,
) -> HashMap<&'static str, bool> {
    let mut attrs: HashMap<&'static str, bool> = SYNTENIC_ATTRIBUTE_KEYS
        .iter()
        .map(|key| (*key, false))
        .collect();
    let boundary_changed = gene_boundary_changed(before, after, boundary_tol);
    attrs.insert("gene_boundary_changed", boundary_changed);
    let before_mrna = select_representative_mrna_pair(before, after).0;
    let after_mrna = select_representative_mrna_pair(before, after).1;
    if before_mrna.is_none() || after_mrna.is_none() {
        attrs.insert("exact", !boundary_changed);
        return attrs;
    }
    let before_mrna = before_mrna.unwrap();
    let after_mrna = after_mrna.unwrap();
    let exact_boundaries = !boundary_changed;
    let exon_diff = after_mrna.exon_count() as i64 - before_mrna.exon_count() as i64;
    let coding_exon_diff =
        coding_exon_count(after_mrna) as i64 - coding_exon_count(before_mrna) as i64;
    let utr_only_exon_diff =
        utr_only_exon_count(after_mrna) as i64 - utr_only_exon_count(before_mrna) as i64;
    let primary_exon_coords_changed = exon_signature(before_mrna) != exon_signature(after_mrna);
    let b_cds = before_mrna.cds_length();
    let a_cds = after_mrna.cds_length();
    let primary_cds_coords_changed = cds_signature(before_mrna) != cds_signature(after_mrna);
    let cds_change = relative_change(&b_cds, &a_cds);
    let cds_changed = cds_change >= cds_change_pct || primary_cds_coords_changed;
    let b_utr5 = before_mrna.has_five_prime_utr();
    let b_utr3 = before_mrna.has_three_prime_utr();
    let a_utr5 = after_mrna.has_five_prime_utr();
    let a_utr3 = after_mrna.has_three_prime_utr();
    let utr_added = (!b_utr5 && a_utr5) || (!b_utr3 && a_utr3);
    let utr_lost = (b_utr5 && !a_utr5) || (b_utr3 && !a_utr3);
    attrs.insert("utr_added", utr_added);
    attrs.insert("utr_lost", utr_lost);
    let primary_utr_coords_changed = utr_signature(before_mrna) != utr_signature(after_mrna);
    let mut utr5_refined = false;
    let mut utr3_refined = false;
    if b_utr5 && a_utr5 && before_mrna.five_prime_utr_length().is_positive() {
        let delta = before_mrna.five_prime_utr_length();
        utr5_refined =
            relative_change(&delta, &after_mrna.five_prime_utr_length()) >= utr_change_pct;
    }
    if b_utr3 && a_utr3 && before_mrna.three_prime_utr_length().is_positive() {
        let delta = before_mrna.three_prime_utr_length();
        utr3_refined =
            relative_change(&delta, &after_mrna.three_prime_utr_length()) >= utr_change_pct;
    }
    attrs.insert(
        "utr_refined",
        utr5_refined || utr3_refined || (primary_utr_coords_changed && !utr_added && !utr_lost),
    );
    attrs.insert("coding_exon_gain", coding_exon_diff > 0);
    attrs.insert("coding_exon_loss", coding_exon_diff < 0);
    attrs.insert("utr_exon_added", utr_only_exon_diff > 0);
    attrs.insert("utr_exon_removed", utr_only_exon_diff < 0);
    attrs.insert(
        "exon_boundary_refined",
        coding_exon_diff == 0
            && utr_only_exon_diff == 0
            && exon_diff == 0
            && primary_exon_coords_changed,
    );
    attrs.insert("cds_change", cds_changed);
    attrs.insert("cds_boundary_refined", cds_changed && a_cds == b_cds);
    let mrna_count_changed = before.mrna_count() != after.mrna_count();
    let total_exon_diff =
        (after.total_exon_count() as i64 - before.total_exon_count() as i64).abs();
    let b_total_cds = before.total_cds_length();
    let a_total_cds = after.total_cds_length();
    let total_cds_change = relative_change(&b_total_cds, &a_total_cds);
    let isoform_restructured = (total_exon_diff > 0 && total_exon_diff != exon_diff.abs())
        || (total_cds_change >= cds_change_pct && (total_cds_change - cds_change).abs() > 0.001)
        || (gene_structure_signature(before) != gene_structure_signature(after)
            && !primary_exon_coords_changed
            && !primary_cds_coords_changed
            && !primary_utr_coords_changed);
    let isoform_change = mrna_count_changed || isoform_restructured;
    attrs.insert("isoform_change", isoform_change);
    attrs.insert(
        "exact",
        exact_boundaries
            && gene_structure_signature(before) == gene_structure_signature(after)
            && !utr_added
            && !utr_lost
            && !attrs.get("utr_refined").copied().unwrap_or(false)
            && !isoform_change,
    );
    attrs
}

fn classify_syntenic_change(
    before: &GeneModel,
    after: &GeneModel,
    boundary_tol: &BigInt,
    cds_change_pct: f64,
    utr_change_pct: f64,
) -> String {
    let (before_mrna, after_mrna) = select_representative_mrna_pair(before, after);
    let (Some(before_mrna), Some(after_mrna)) = (before_mrna, after_mrna) else {
        if !gene_boundary_changed(before, after, boundary_tol) {
            return "exact".to_string();
        }
        return "boundary_refined".to_string();
    };
    let exact_boundaries = !gene_boundary_changed(before, after, boundary_tol);
    let exon_diff = after_mrna.exon_count() as i64 - before_mrna.exon_count() as i64;
    let coding_exon_diff =
        coding_exon_count(after_mrna) as i64 - coding_exon_count(before_mrna) as i64;
    let utr_only_exon_diff =
        utr_only_exon_count(after_mrna) as i64 - utr_only_exon_count(before_mrna) as i64;
    let primary_exon_coords_changed = exon_signature(before_mrna) != exon_signature(after_mrna);
    let b_cds = before_mrna.cds_length();
    let a_cds = after_mrna.cds_length();
    let primary_cds_coords_changed = cds_signature(before_mrna) != cds_signature(after_mrna);
    let cds_change = relative_change(&b_cds, &a_cds);
    let b_utr5 = before_mrna.has_five_prime_utr();
    let b_utr3 = before_mrna.has_three_prime_utr();
    let a_utr5 = after_mrna.has_five_prime_utr();
    let a_utr3 = after_mrna.has_three_prime_utr();
    let utr5_gained = !b_utr5 && a_utr5;
    let utr5_lost = b_utr5 && !a_utr5;
    let utr3_gained = !b_utr3 && a_utr3;
    let utr3_lost = b_utr3 && !a_utr3;
    let any_utr_gained = utr5_gained || utr3_gained;
    let any_utr_lost = utr5_lost || utr3_lost;
    let any_utr_type_changed = any_utr_gained || any_utr_lost;
    let primary_utr_coords_changed = utr_signature(before_mrna) != utr_signature(after_mrna);
    let mut utr5_refined = false;
    let mut utr3_refined = false;
    if b_utr5 && a_utr5 && before_mrna.five_prime_utr_length().is_positive() {
        let delta = before_mrna.five_prime_utr_length();
        utr5_refined =
            relative_change(&delta, &after_mrna.five_prime_utr_length()) >= utr_change_pct;
    }
    if b_utr3 && a_utr3 && before_mrna.three_prime_utr_length().is_positive() {
        let delta = before_mrna.three_prime_utr_length();
        utr3_refined =
            relative_change(&delta, &after_mrna.three_prime_utr_length()) >= utr_change_pct;
    }
    let utr_boundary_refined =
        utr5_refined || utr3_refined || (primary_utr_coords_changed && !any_utr_type_changed);
    let mrna_count_changed = before.mrna_count() != after.mrna_count();
    let total_exon_diff =
        (after.total_exon_count() as i64 - before.total_exon_count() as i64).abs();
    let b_total_cds = before.total_cds_length();
    let a_total_cds = after.total_cds_length();
    let total_cds_change = relative_change(&b_total_cds, &a_total_cds);
    let isoform_restructured = (total_exon_diff > 0 && total_exon_diff != exon_diff.abs())
        || (total_cds_change >= cds_change_pct && (total_cds_change - cds_change).abs() > 0.001)
        || (gene_structure_signature(before) != gene_structure_signature(after)
            && !primary_exon_coords_changed
            && !primary_cds_coords_changed
            && !primary_utr_coords_changed);
    let isoform_changed = mrna_count_changed || isoform_restructured;
    let cds_changed = cds_change >= cds_change_pct || primary_cds_coords_changed;
    if exact_boundaries
        && gene_structure_signature(before) == gene_structure_signature(after)
        && !any_utr_type_changed
        && !utr_boundary_refined
        && !isoform_changed
    {
        return "exact".to_string();
    }
    let mut changes: Vec<String> = Vec::new();
    if coding_exon_diff > 0 {
        changes.push("exon_gain".to_string());
    } else if coding_exon_diff < 0 {
        changes.push("exon_loss".to_string());
    }
    if utr_only_exon_diff > 0 {
        changes.push("utr_exon_added".to_string());
    } else if utr_only_exon_diff < 0 {
        changes.push("utr_exon_removed".to_string());
    }
    if coding_exon_diff == 0
        && utr_only_exon_diff == 0
        && exon_diff == 0
        && primary_exon_coords_changed
    {
        changes.push("exon_boundary_refined".to_string());
    }
    if cds_changed {
        if a_cds > b_cds {
            changes.push("cds_extended".to_string());
        } else if a_cds < b_cds {
            changes.push("cds_truncated".to_string());
        } else {
            changes.push("cds_boundary_refined".to_string());
        }
    }
    let has_exon_utr_change = changes
        .iter()
        .any(|change| change == "utr_exon_added" || change == "utr_exon_removed");
    if !has_exon_utr_change {
        if any_utr_gained {
            changes.push("utr_added".to_string());
        }
        if any_utr_lost {
            changes.push("utr_lost".to_string());
        }
        if utr_boundary_refined && !any_utr_type_changed {
            changes.push("utr_refined".to_string());
        }
    }
    if isoform_changed {
        let mut isoform_tags = Vec::new();
        if mrna_count_changed {
            isoform_tags.push(format!(
                "mrna_{}x{}",
                before.mrna_count(),
                after.mrna_count()
            ));
        }
        if isoform_restructured {
            isoform_tags.push("restructured".to_string());
        }
        changes.push(format!("isoform_{}", isoform_tags.join("_")));
    }
    if changes.is_empty() {
        return if exact_boundaries {
            "exact".to_string()
        } else {
            "boundary_refined".to_string()
        };
    }
    changes.join("_")
}

fn group_by_locus(genes: &GeneSet) -> Vec<(String, Vec<usize>)> {
    let mut groups: Vec<(String, Vec<usize>)> = Vec::new();
    let mut group_index: HashMap<String, usize> = HashMap::new();
    for (index, gene) in genes.genes.iter().enumerate() {
        let key = format!("{}\0{}", gene.seqid, gene.strand);
        if let Some(position) = group_index.get(&key).copied() {
            groups[position].1.push(index);
        } else {
            group_index.insert(key.clone(), groups.len());
            groups.push((key, vec![index]));
        }
    }
    for (_, group) in &mut groups {
        group.sort_by(|left, right| {
            let left_gene = &genes.genes[*left];
            let right_gene = &genes.genes[*right];
            (left_gene.start.clone(), &left_gene.gene_id)
                .cmp(&(right_gene.start.clone(), &right_gene.gene_id))
        });
    }
    groups
}

fn seqs_from_groups(groups: &[(String, Vec<usize>)]) -> HashSet<String> {
    groups
        .iter()
        .map(|(key, _)| key.split('\0').next().unwrap_or("").to_string())
        .collect()
}

#[derive(Clone)]
struct ChangeLogRow {
    before_gene: String,
    after_gene: String,
    seqid: String,
    before_start: BigInt,
    before_end: BigInt,
    after_start: BigInt,
    after_end: BigInt,
    before_gene_start: BigInt,
    before_gene_end: BigInt,
    after_gene_start: BigInt,
    after_gene_end: BigInt,
    strand: String,
    match_type: String,
    change_subtype: String,
    before_length: BigInt,
    after_length: BigInt,
    before_gene_length: BigInt,
    after_gene_length: BigInt,
    before_exons: i64,
    after_exons: i64,
    before_cds: BigInt,
    after_cds: BigInt,
    before_mrnas: i64,
    after_mrnas: i64,
}

impl ChangeLogRow {
    fn values(&self) -> Vec<CsvValue> {
        vec![
            CsvValue::Str(self.before_gene.clone()),
            CsvValue::Str(self.after_gene.clone()),
            CsvValue::Str(self.seqid.clone()),
            CsvValue::BigInt(self.before_start.clone()),
            CsvValue::BigInt(self.before_end.clone()),
            CsvValue::BigInt(self.after_start.clone()),
            CsvValue::BigInt(self.after_end.clone()),
            CsvValue::BigInt(self.before_gene_start.clone()),
            CsvValue::BigInt(self.before_gene_end.clone()),
            CsvValue::BigInt(self.after_gene_start.clone()),
            CsvValue::BigInt(self.after_gene_end.clone()),
            CsvValue::Str(self.strand.clone()),
            CsvValue::Str(self.match_type.clone()),
            CsvValue::Str(self.change_subtype.clone()),
            CsvValue::BigInt(self.before_length.clone()),
            CsvValue::BigInt(self.after_length.clone()),
            CsvValue::BigInt(self.before_gene_length.clone()),
            CsvValue::BigInt(self.after_gene_length.clone()),
            CsvValue::Int(self.before_exons),
            CsvValue::Int(self.after_exons),
            CsvValue::BigInt(self.before_cds.clone()),
            CsvValue::BigInt(self.after_cds.clone()),
            CsvValue::Int(self.before_mrnas),
            CsvValue::Int(self.after_mrnas),
        ]
    }
}

fn make_change_log_row(
    before: Option<&GeneModel>,
    after: Option<&GeneModel>,
    match_type: &str,
    change_subtype: &str,
) -> ChangeLogRow {
    let anchor = before.or(after);
    ChangeLogRow {
        before_gene: before.map(|gene| gene.gene_id.clone()).unwrap_or_default(),
        after_gene: after.map(|gene| gene.gene_id.clone()).unwrap_or_default(),
        seqid: anchor.map(|gene| gene.seqid.clone()).unwrap_or_default(),
        before_start: before.map(|gene| gene.start.clone()).unwrap_or_default(),
        before_end: before.map(|gene| gene.end.clone()).unwrap_or_default(),
        after_start: after.map(|gene| gene.start.clone()).unwrap_or_default(),
        after_end: after.map(|gene| gene.end.clone()).unwrap_or_default(),
        before_gene_start: before
            .map(|gene| gene.raw_start.clone())
            .unwrap_or_default(),
        before_gene_end: before.map(|gene| gene.raw_end.clone()).unwrap_or_default(),
        after_gene_start: after.map(|gene| gene.raw_start.clone()).unwrap_or_default(),
        after_gene_end: after.map(|gene| gene.raw_end.clone()).unwrap_or_default(),
        strand: anchor.map(|gene| gene.strand.clone()).unwrap_or_default(),
        match_type: match_type.to_string(),
        change_subtype: change_subtype.to_string(),
        before_length: before.map(GeneModel::length).unwrap_or_default(),
        after_length: after.map(GeneModel::length).unwrap_or_default(),
        before_gene_length: before
            .map(|gene| gene.raw_end.clone() - &gene.raw_start + 1)
            .unwrap_or_default(),
        after_gene_length: after
            .map(|gene| gene.raw_end.clone() - &gene.raw_start + 1)
            .unwrap_or_default(),
        before_exons: before.map(GeneModel::total_exon_count).unwrap_or(0) as i64,
        after_exons: after.map(GeneModel::total_exon_count).unwrap_or(0) as i64,
        before_cds: before.map(GeneModel::total_cds_length).unwrap_or_default(),
        after_cds: after.map(GeneModel::total_cds_length).unwrap_or_default(),
        before_mrnas: before.map(GeneModel::mrna_count).unwrap_or(0) as i64,
        after_mrnas: after.map(GeneModel::mrna_count).unwrap_or(0) as i64,
    }
}

#[derive(Default)]
struct Summary {
    entries: Vec<(String, CsvValue)>,
}

impl Summary {
    fn push(&mut self, key: &str, value: CsvValue) {
        self.entries.push((key.to_string(), value));
    }

    fn get(&self, key: &str) -> Option<&CsvValue> {
        self.entries
            .iter()
            .find(|(existing, _)| existing == key)
            .map(|(_, value)| value)
    }

    fn columns(&self) -> Vec<String> {
        self.entries.iter().map(|(key, _)| key.clone()).collect()
    }

    fn values(&self) -> Vec<CsvValue> {
        self.entries
            .iter()
            .map(|(_, value)| value.clone())
            .collect()
    }
}

struct ComparisonResult {
    summary: Summary,
    change_log: Vec<ChangeLogRow>,
}

fn add_counter(counters: &mut Vec<(String, usize)>, key: &str) {
    if let Some((_, count)) = counters.iter_mut().find(|(existing, _)| existing == key) {
        *count += 1;
    } else {
        counters.push((key.to_string(), 1));
    }
}

fn compare_annotations(
    before_gff: &Path,
    after_gff: &Path,
    min_reciprocal: f64,
    boundary_tol: BigInt,
    cds_change_pct: f64,
    utr_change_pct: f64,
    gene_scope: &str,
    overlap_mode: &str,
    logger: &mut impl FnMut(&str),
) -> Result<Option<ComparisonResult>, String> {
    if overlap_mode != "reciprocal" && overlap_mode != "containment" && overlap_mode != "hybrid" {
        return Err(format!("Unsupported overlap_mode: {overlap_mode}"));
    }
    logger(&format!("Parsing before: {}", before_gff.display()));
    let before_genes = parse_gff3_to_models(before_gff, gene_scope)?;
    logger(&format!("  Found {} gene models", before_genes.genes.len()));
    logger(&format!("Parsing after: {}", after_gff.display()));
    let after_genes = parse_gff3_to_models(after_gff, gene_scope)?;
    logger(&format!("  Found {} gene models", after_genes.genes.len()));
    let before_groups = group_by_locus(&before_genes);
    let after_groups = group_by_locus(&after_genes);
    let before_seqs = seqs_from_groups(&before_groups);
    let after_seqs = seqs_from_groups(&after_groups);
    let common_seqs: HashSet<String> = before_seqs.intersection(&after_seqs).cloned().collect();
    if common_seqs.is_empty() {
        logger("  FATAL: No common seqids between before and after!");
        return Ok(None);
    }
    logger(&format!("  Common seqids: {}", common_seqs.len()));
    let after_group_map: HashMap<&str, &Vec<usize>> = after_groups
        .iter()
        .map(|(key, group)| (key.as_str(), group))
        .collect();
    let mut reciprocal_pairs: Vec<Pair> = Vec::new();
    let mut containment_pairs: Vec<Pair> = Vec::new();
    let mut diagnostics = Diagnostics::default();
    let mut weak_rejected = WeakRejected::default();
    for (key, before_list) in &before_groups {
        let seqid = key.split('\0').next().unwrap_or("");
        if !after_seqs.contains(seqid) {
            continue;
        }
        let empty: Vec<usize> = Vec::new();
        let after_list = after_group_map.get(key.as_str()).copied().unwrap_or(&empty);
        if before_list.is_empty() || after_list.is_empty() {
            continue;
        }
        let strict_mode = if overlap_mode == "hybrid" {
            "reciprocal"
        } else {
            overlap_mode
        };
        let pairs = find_overlapping_pairs(
            before_list,
            after_list,
            &before_genes,
            &after_genes,
            min_reciprocal,
            strict_mode,
            Some(&mut diagnostics),
            Some(&mut weak_rejected),
        )?;
        if overlap_mode == "hybrid" {
            reciprocal_pairs.extend(pairs);
            let containment = find_overlapping_pairs(
                before_list,
                after_list,
                &before_genes,
                &after_genes,
                min_reciprocal,
                "containment",
                None,
                None,
            )?;
            containment_pairs.extend(containment);
            continue;
        }
        reciprocal_pairs.extend(pairs);
    }
    let mut reciprocal_pair_keys: HashSet<(usize, usize)> = HashSet::new();
    let mut pruned_containment_bridge_edges = 0usize;
    let graph_pairs: Vec<Pair>;
    if overlap_mode == "hybrid" {
        let (pairs, pruned) = prune_containment_bridge_edges(
            &containment_pairs,
            &reciprocal_pairs,
            &before_genes,
            &after_genes,
        );
        graph_pairs = pairs;
        pruned_containment_bridge_edges = pruned;
        for pair in &graph_pairs {
            reciprocal_pair_keys.insert((pair.before, pair.after));
        }
        logger(&format!(
            "  Found {} strict reciprocal candidate pairs",
            reciprocal_pairs.len()
        ));
        logger(&format!(
            "  Found {} containment candidate pairs",
            containment_pairs.len()
        ));
        logger(&format!(
            "  Pruned weak bridge edges between strong 1:1 anchors: {pruned_containment_bridge_edges}"
        ));
    } else {
        graph_pairs = reciprocal_pairs.clone();
        logger(&format!(
            "  Found {} candidate matching pairs",
            graph_pairs.len()
        ));
    }
    let graph_resolved = resolve_matches(&graph_pairs, &before_genes, &after_genes);
    let weak_one_to_one: Vec<GenePair>;
    let resolved: ResolvedMatches;
    if overlap_mode == "hybrid" {
        let mut strict = ResolvedMatches::default();
        let mut weak = Vec::new();
        for pair in graph_resolved.syntenic {
            if reciprocal_pair_keys.contains(&(pair.before, pair.after)) {
                strict.syntenic.push(pair);
            } else {
                weak.push(pair);
            }
        }
        strict.split = graph_resolved.split;
        strict.merge = graph_resolved.merge;
        strict.complex = graph_resolved.complex;
        strict.novel = graph_resolved.novel;
        strict.deleted = graph_resolved.deleted;
        resolved = strict;
        weak_one_to_one = weak;
    } else {
        resolved = graph_resolved;
        weak_one_to_one = Vec::new();
    }
    let (no_overlap_after, no_overlap_before) = count_no_overlap_loci(&before_genes, &after_genes);
    let mut strict_novel: Vec<usize> = Vec::new();
    let mut strict_deleted: Vec<usize> = Vec::new();
    let mut unresolved_novel: Vec<usize> = Vec::new();
    let mut unresolved_deleted: Vec<usize> = Vec::new();
    if overlap_mode == "hybrid" {
        strict_novel.extend(resolved.novel.iter().copied());
        strict_deleted.extend(resolved.deleted.iter().copied());
        for pair in &weak_one_to_one {
            unresolved_deleted.push(pair.before);
            unresolved_novel.push(pair.after);
        }
    } else {
        for gene_index in &resolved.novel {
            let gene = &after_genes.genes[*gene_index];
            if weak_rejected.after.contains(&gene.gene_id) {
                unresolved_novel.push(*gene_index);
                continue;
            }
            strict_novel.push(*gene_index);
        }
        for gene_index in &resolved.deleted {
            let gene = &before_genes.genes[*gene_index];
            if weak_rejected.before.contains(&gene.gene_id) {
                unresolved_deleted.push(*gene_index);
                continue;
            }
            strict_deleted.push(*gene_index);
        }
    }
    let mut change_log: Vec<ChangeLogRow> = Vec::new();
    let mut syntenic_by_subtype: Vec<(String, usize)> = Vec::new();
    let mut attribute_counts: HashMap<&'static str, usize> = SYNTENIC_ATTRIBUTE_KEYS
        .iter()
        .map(|key| (*key, 0))
        .collect();
    let representative = summarize_representative_transcript_changes(
        &resolved.syntenic,
        &before_genes,
        &after_genes,
    );
    for pair in &resolved.syntenic {
        let before_gene = &before_genes.genes[pair.before];
        let after_gene = &after_genes.genes[pair.after];
        let subtype = classify_syntenic_change(
            before_gene,
            after_gene,
            &boundary_tol,
            cds_change_pct,
            utr_change_pct,
        );
        add_counter(&mut syntenic_by_subtype, &subtype);
        let attrs = compute_syntenic_attributes(
            before_gene,
            after_gene,
            &boundary_tol,
            cds_change_pct,
            utr_change_pct,
        );
        for key in SYNTENIC_ATTRIBUTE_KEYS {
            if attrs.get(key).copied().unwrap_or(false) {
                *attribute_counts.entry(key).or_insert(0) += 1;
            }
        }
        change_log.push(make_change_log_row(
            Some(before_gene),
            Some(after_gene),
            "syntenic",
            &subtype,
        ));
    }
    for event in &resolved.split {
        let before_gene = &before_genes.genes[event.before];
        for after_index in &event.afters {
            let after_gene = &after_genes.genes[*after_index];
            change_log.push(make_change_log_row(
                Some(before_gene),
                Some(after_gene),
                "split",
                &format!("split_into_{}", event.afters.len()),
            ));
        }
    }
    for event in &resolved.merge {
        let after_gene = &after_genes.genes[event.after];
        for before_index in &event.befores {
            let before_gene = &before_genes.genes[*before_index];
            change_log.push(make_change_log_row(
                Some(before_gene),
                Some(after_gene),
                "merge",
                &format!("merge_from_{}", event.befores.len()),
            ));
        }
    }
    for event in &resolved.complex {
        for pair in &event.edge_pairs {
            change_log.push(make_change_log_row(
                Some(&before_genes.genes[pair.before]),
                Some(&after_genes.genes[pair.after]),
                "complex",
                &format!("complex_{}x{}", event.befores.len(), event.afters.len()),
            ));
        }
    }
    for gene_index in &strict_novel {
        change_log.push(make_change_log_row(
            None,
            Some(&after_genes.genes[*gene_index]),
            "novel",
            "new_gene",
        ));
    }
    for gene_index in &strict_deleted {
        change_log.push(make_change_log_row(
            Some(&before_genes.genes[*gene_index]),
            None,
            "deleted",
            "lost_gene",
        ));
    }
    for gene_index in &unresolved_novel {
        change_log.push(make_change_log_row(
            None,
            Some(&after_genes.genes[*gene_index]),
            "unresolved_overlap_after",
            "weak_overlap_new_gene",
        ));
    }
    for gene_index in &unresolved_deleted {
        change_log.push(make_change_log_row(
            Some(&before_genes.genes[*gene_index]),
            None,
            "unresolved_overlap_before",
            "weak_overlap_lost_gene",
        ));
    }

    let total_before = before_genes.genes.len();
    let total_after = after_genes.genes.len();
    let exact_count = attribute_counts.get("exact").copied().unwrap_or(0);
    let changed_before = total_before.saturating_sub(exact_count);
    let changed_after = total_after.saturating_sub(exact_count);
    let changed_before_pct = if total_before == 0 {
        0.0
    } else {
        changed_before as f64 / total_before as f64 * 100.0
    };
    let changed_after_pct = if total_after == 0 {
        0.0
    } else {
        changed_after as f64 / total_after as f64 * 100.0
    };
    let mut summary = Summary::default();
    summary.push("gene_scope", CsvValue::Str(gene_scope.to_string()));
    summary.push("overlap_mode", CsvValue::Str(overlap_mode.to_string()));
    summary.push("overlap_threshold", CsvValue::Float(min_reciprocal));
    summary.push(
        "boundary_tolerance_bp",
        CsvValue::BigInt(boundary_tol.clone()),
    );
    summary.push("cds_change_threshold", CsvValue::Float(cds_change_pct));
    summary.push("utr_change_threshold", CsvValue::Float(utr_change_pct));
    summary.push(
        "candidate_pairs",
        CsvValue::Int(if overlap_mode == "hybrid" {
            reciprocal_pairs.len() as i64
        } else {
            graph_pairs.len() as i64
        }),
    );
    summary.push(
        "same_strand_overlaps",
        CsvValue::Int(diagnostics.same_strand_overlaps as i64),
    );
    summary.push(
        "containment_pairs_filtered_by_reciprocal",
        CsvValue::Int(diagnostics.containment_pairs_filtered_by_reciprocal as i64),
    );
    summary.push(
        "containment_candidate_pairs",
        if overlap_mode == "hybrid" {
            CsvValue::Int(containment_pairs.len() as i64)
        } else {
            CsvValue::Str(String::new())
        },
    );
    summary.push(
        "containment_bridge_edges_pruned",
        CsvValue::Int(pruned_containment_bridge_edges as i64),
    );
    summary.push("total_before_genes", CsvValue::Int(total_before as i64));
    summary.push("total_after_genes", CsvValue::Int(total_after as i64));
    summary.push(
        "syntenic_total",
        CsvValue::Int(resolved.syntenic.len() as i64),
    );
    summary.push("changed_before_genes", CsvValue::Int(changed_before as i64));
    summary.push("changed_before_pct", CsvValue::Float(changed_before_pct));
    summary.push("changed_after_genes", CsvValue::Int(changed_after as i64));
    summary.push("changed_after_pct", CsvValue::Float(changed_after_pct));
    summary.push(
        "no_overlap_after_loci",
        CsvValue::Int(no_overlap_after as i64),
    );
    summary.push(
        "no_overlap_before_loci",
        CsvValue::Int(no_overlap_before as i64),
    );
    summary.push(
        "rep_transcript_pairs",
        CsvValue::Int(representative.rep_transcript_pairs as i64),
    );
    summary.push(
        "rep_structural_changed",
        CsvValue::Int(representative.rep_structural_changed as i64),
    );
    summary.push(
        "rep_exon_count_changed",
        CsvValue::Int(representative.rep_exon_count_changed as i64),
    );
    summary.push(
        "rep_exon_boundary_changed_same_count",
        CsvValue::Int(representative.rep_exon_boundary_changed_same_count as i64),
    );
    summary.push(
        "rep_cds_count_changed",
        CsvValue::Int(representative.rep_cds_count_changed as i64),
    );
    summary.push(
        "rep_cds_boundary_changed_same_count",
        CsvValue::Int(representative.rep_cds_boundary_changed_same_count as i64),
    );
    summary.push(
        "rep_structural_changed_pct",
        CsvValue::Float(if representative.rep_transcript_pairs == 0 {
            0.0
        } else {
            representative.rep_structural_changed as f64
                / representative.rep_transcript_pairs as f64
                * 100.0
        }),
    );
    summary.push("split_events", CsvValue::Int(resolved.split.len() as i64));
    summary.push("merge_events", CsvValue::Int(resolved.merge.len() as i64));
    summary.push(
        "complex_events",
        CsvValue::Int(resolved.complex.len() as i64),
    );
    summary.push(
        "unresolved_overlap_after_genes",
        CsvValue::Int(unresolved_novel.len() as i64),
    );
    summary.push(
        "unresolved_overlap_before_genes",
        CsvValue::Int(unresolved_deleted.len() as i64),
    );
    summary.push("novel_genes", CsvValue::Int(strict_novel.len() as i64));
    summary.push("deleted_genes", CsvValue::Int(strict_deleted.len() as i64));
    for key in SYNTENIC_ATTRIBUTE_KEYS {
        summary.push(
            &format!("one_to_one_{key}"),
            CsvValue::Int(attribute_counts.get(key).copied().unwrap_or(0) as i64),
        );
    }
    for (subtype, count) in &syntenic_by_subtype {
        summary.push(&format!("syntenic_{subtype}"), CsvValue::Int(*count as i64));
    }
    summary.push(
        "before_in_splits",
        CsvValue::Int(resolved.split.len() as i64),
    );
    summary.push(
        "before_in_merges",
        CsvValue::Int(
            resolved
                .merge
                .iter()
                .map(|event| event.befores.len())
                .sum::<usize>() as i64,
        ),
    );
    summary.push(
        "before_in_complex",
        CsvValue::Int(
            resolved
                .complex
                .iter()
                .map(|event| event.befores.len())
                .sum::<usize>() as i64,
        ),
    );
    summary.push(
        "after_in_splits",
        CsvValue::Int(
            resolved
                .split
                .iter()
                .map(|event| event.afters.len())
                .sum::<usize>() as i64,
        ),
    );
    summary.push(
        "after_in_merges",
        CsvValue::Int(resolved.merge.len() as i64),
    );
    summary.push(
        "after_in_complex",
        CsvValue::Int(
            resolved
                .complex
                .iter()
                .map(|event| event.afters.len())
                .sum::<usize>() as i64,
        ),
    );
    Ok(Some(ComparisonResult {
        summary,
        change_log,
    }))
}

fn clean_value(value: &str, missing: &str) -> String {
    let text = value.trim();
    if text.is_empty() {
        missing.to_string()
    } else {
        text.to_string()
    }
}

fn safe_token(value: &str) -> String {
    let text = clean_value(value, "NA");
    let mut result = String::new();
    let mut previous_invalid = false;
    for character in text.chars() {
        let valid = character.is_ascii_alphanumeric() || matches!(character, '_' | '.' | ':' | '-');
        if valid {
            result.push(character);
            previous_invalid = false;
        } else if !previous_invalid {
            result.push('_');
            previous_invalid = true;
        }
    }
    result
}

fn interval_from_row(row: &ChangeLogRow, prefix: &str) -> Option<(BigInt, BigInt)> {
    let (start, end) = if prefix == "before" {
        (&row.before_start, &row.before_end)
    } else {
        (&row.after_start, &row.after_end)
    };
    if start <= &BigInt::from(0) || end < start {
        None
    } else {
        Some((start.clone(), end.clone()))
    }
}

fn event_interval(row: &ChangeLogRow) -> Result<(BigInt, BigInt), String> {
    let mut intervals = Vec::new();
    if let Some(interval) = interval_from_row(row, "before") {
        intervals.push(interval);
    }
    if let Some(interval) = interval_from_row(row, "after") {
        intervals.push(interval);
    }
    if intervals.is_empty() {
        return Err("Row has no valid before/after interval".to_string());
    }
    let minimum = intervals
        .iter()
        .map(|interval| interval.0.clone())
        .min()
        .unwrap();
    let maximum = intervals
        .iter()
        .map(|interval| interval.1.clone())
        .max()
        .unwrap();
    Ok((minimum, maximum))
}

fn write_annotation_changes_bed(path: &Path, change_log: &[ChangeLogRow]) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|error| error.to_string())?;
        }
    }
    let mut writer = File::create(path).map_err(|error| error.to_string())?;
    for row in change_log {
        let seqid = clean_value(&row.seqid, "NA");
        let strand = clean_value(&row.strand, ".");
        let (start, end) = event_interval(row)?;
        let bed_start = start - 1;
        let bed_end = end;
        let match_type = clean_value(&row.match_type, "unknown");
        let name = format!(
            "{}|{}|{}->{}",
            safe_token(&row.match_type),
            safe_token(&row.change_subtype),
            safe_token(&row.before_gene),
            safe_token(&row.after_gene)
        );
        let color = MATCH_TYPE_COLORS
            .iter()
            .find(|(key, _)| *key == match_type)
            .map(|(_, color)| *color)
            .unwrap_or(DEFAULT_COLOR);
        writeln!(
            writer,
            "{seqid}\t{bed_start}\t{bed_end}\t{name}\t0\t{strand}\t{bed_start}\t{bed_end}\t{color}"
        )
        .map_err(|error| error.to_string())?;
    }
    writer.flush().map_err(|error| error.to_string())
}

fn file_name(path: &Path) -> String {
    path.file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .unwrap_or_default()
}

fn format_ratio(count: i64, denominator: i64) -> String {
    let percent = if denominator == 0 {
        0.0
    } else {
        count as f64 / denominator as f64 * 100.0
    };
    format!("{}% ({count}/{denominator})", java_fixed2(percent))
}

fn summary_int(summary: &Summary, key: &str) -> i64 {
    summary.get(key).map(CsvValue::as_int).unwrap_or(0)
}

fn summary_string(summary: &Summary, key: &str, default: &str) -> String {
    summary
        .get(key)
        .map(|value| value.as_string_value(default))
        .unwrap_or_else(|| default.to_string())
}

fn build_curation_summary_row(
    summary: &Summary,
    before_gff: &Path,
    after_gff: &Path,
) -> Vec<CsvValue> {
    let total_before = summary_int(summary, "total_before_genes");
    let total_after = summary_int(summary, "total_after_genes");
    let rep_exon_changed = summary_int(summary, "rep_exon_count_changed")
        + summary_int(summary, "rep_exon_boundary_changed_same_count");
    vec![
        CsvValue::Str(file_name(before_gff)),
        CsvValue::Str(file_name(after_gff)),
        CsvValue::Int(summary_int(summary, "no_overlap_before_loci")),
        CsvValue::Int(summary_int(summary, "no_overlap_after_loci")),
        CsvValue::Int(summary_int(summary, "split_events")),
        CsvValue::Int(summary_int(summary, "merge_events")),
        CsvValue::Str(format_ratio(rep_exon_changed, total_before)),
        CsvValue::Str(format_ratio(rep_exon_changed, total_after)),
    ]
}

fn build_curation_core_metrics_row(
    summary: &Summary,
    species_id: &str,
    species_label: &str,
    _before_gff: &Path,
    _after_gff: &Path,
) -> Vec<CsvValue> {
    let total_before = summary_int(summary, "total_before_genes");
    let total_after = summary_int(summary, "total_after_genes");
    let rep_exon_changed = summary_int(summary, "rep_exon_count_changed")
        + summary_int(summary, "rep_exon_boundary_changed_same_count");
    let species = if species_label.trim().is_empty() {
        species_id
    } else {
        species_label
    };
    vec![
        CsvValue::Str(species_id.to_string()),
        CsvValue::Str(species.to_string()),
        CsvValue::Int(total_before),
        CsvValue::Int(total_after),
        CsvValue::Int(summary_int(summary, "changed_before_genes")),
        CsvValue::Str(summary_string(summary, "changed_before_pct", "0")),
        CsvValue::Int(summary_int(summary, "changed_after_genes")),
        CsvValue::Str(summary_string(summary, "changed_after_pct", "0")),
        CsvValue::Int(summary_int(summary, "no_overlap_after_loci")),
        CsvValue::Int(summary_int(summary, "no_overlap_before_loci")),
        CsvValue::Int(summary_int(summary, "split_events")),
        CsvValue::Int(summary_int(summary, "merge_events")),
        CsvValue::Int(summary_int(summary, "rep_transcript_pairs")),
        CsvValue::Int(summary_int(summary, "rep_structural_changed")),
        CsvValue::Str(summary_string(summary, "rep_structural_changed_pct", "0")),
        CsvValue::Int(rep_exon_changed),
        CsvValue::Float(if total_before == 0 {
            0.0
        } else {
            rep_exon_changed as f64 / total_before as f64 * 100.0
        }),
        CsvValue::Float(if total_after == 0 {
            0.0
        } else {
            rep_exon_changed as f64 / total_after as f64 * 100.0
        }),
        CsvValue::Int(summary_int(summary, "rep_exon_count_changed")),
        CsvValue::Int(summary_int(summary, "rep_exon_boundary_changed_same_count")),
        CsvValue::Int(summary_int(summary, "rep_cds_count_changed")),
        CsvValue::Int(summary_int(summary, "rep_cds_boundary_changed_same_count")),
    ]
}

fn curation_summary_column_info_rows() -> Vec<Vec<CsvValue>> {
    let rows = [
        (
            "input_file_1",
            "File name of the original annotation input.",
        ),
        ("input_file_2", "File name of the revised annotation input."),
        (
            "deleted_loci",
            "Number of loci in input_file_1 with no feature overlap in input_file_2.",
        ),
        (
            "new_loci",
            "Number of loci in input_file_2 with no feature overlap in input_file_1.",
        ),
        (
            "split_events",
            "Number of non-1:1 events where one input_file_1 locus maps to multiple input_file_2 loci.",
        ),
        (
            "merge_events",
            "Number of non-1:1 events where multiple input_file_1 loci map to one input_file_2 locus.",
        ),
        (
            "exon_changes_in_file_1",
            "Representative-transcript exon changes formatted as percent (changed loci / total input_file_1 loci).",
        ),
        (
            "exon_changes_in_file_2",
            "Representative-transcript exon changes formatted as percent (changed loci / total input_file_2 loci).",
        ),
    ];
    rows.iter()
        .map(|(column, description)| {
            vec![
                CsvValue::Str((*column).to_string()),
                CsvValue::Str((*description).to_string()),
            ]
        })
        .collect()
}

fn infer_name(before: &Path) -> String {
    let file_name = file_name(before);
    if let Some(index) = file_name.find(".before") {
        return file_name[..index].to_string();
    }
    let last_dot = file_name.rfind('.');
    match last_dot {
        Some(index) if index > 0 => file_name[..index].to_string(),
        _ => file_name,
    }
}

fn resolve_run_name(configured_name: Option<&str>, before: &Path) -> String {
    if let Some(value) = configured_name {
        if !value.trim().is_empty() {
            return value.trim().to_string();
        }
    }
    infer_name(before)
}

#[derive(Debug)]
struct CompareStats {
    run_name: String,
    change_log_entries: usize,
    summary_path: PathBuf,
    change_log_path: PathBuf,
    annotation_changes_bed_path: PathBuf,
    curation_summary_table_path: PathBuf,
    curation_summary_columns_path: PathBuf,
    curation_core_metrics_path: PathBuf,
}

fn struct_compare(
    before_gff: &Path,
    after_gff: &Path,
    out_dir: &Path,
    run_name: Option<&str>,
    reciprocal_overlap: f64,
    boundary_tol: BigInt,
    cds_change_pct: f64,
    utr_change_pct: f64,
    gene_scope: &str,
    overlap_mode: &str,
    mut log: impl FnMut(&str),
) -> Result<CompareStats, String> {
    if !before_gff.is_file() {
        return Err(format!("Before file not found: {}", before_gff.display()));
    }
    if !after_gff.is_file() {
        return Err(format!("After file not found: {}", after_gff.display()));
    }
    let name = resolve_run_name(run_name, before_gff);
    log("============================================================");
    log(&format!("Run name: {name}"));
    log(&format!("  Before: {}", before_gff.display()));
    log(&format!("  After:  {}", after_gff.display()));
    log(&format!("  Gene scope: {gene_scope}"));
    log(&format!("  Overlap mode: {overlap_mode}"));
    log(&format!(
        "  Reciprocal overlap threshold: {}",
        java_double_to_string(reciprocal_overlap)
    ));
    log("  Generate visualization: False");
    log("============================================================");
    let Some(result) = compare_annotations(
        before_gff,
        after_gff,
        reciprocal_overlap,
        boundary_tol,
        cds_change_pct,
        utr_change_pct,
        gene_scope,
        overlap_mode,
        &mut log,
    )?
    else {
        return Err("No common seqids between before and after annotation files.".to_string());
    };
    let output_dir = out_dir;
    std::fs::create_dir_all(output_dir).map_err(|error| error.to_string())?;
    let summary_path = output_dir.join(format!("{name}_change_summary.csv"));
    let change_log_path = output_dir.join(format!("{name}_change_log.csv"));
    write_csv(
        &summary_path,
        &result.summary.columns(),
        &[result.summary.values()],
    )?;
    let change_log_columns: Vec<String> = CHANGE_LOG_COLUMNS
        .iter()
        .map(|column| (*column).to_string())
        .collect();
    let change_log_rows: Vec<Vec<CsvValue>> =
        result.change_log.iter().map(ChangeLogRow::values).collect();
    write_csv(&change_log_path, &change_log_columns, &change_log_rows)?;
    let tracks_dir = output_dir.join("tracks");
    std::fs::create_dir_all(&tracks_dir).map_err(|error| error.to_string())?;
    let annotation_changes_bed_path = tracks_dir.join(format!("{name}_annotation_changes.bed"));
    write_annotation_changes_bed(&annotation_changes_bed_path, &result.change_log)?;
    log(&format!(
        "Annotation changes BED saved: {}",
        annotation_changes_bed_path.display()
    ));
    let curation_summary_path = output_dir.join("curation_summary_table.csv");
    let curation_summary_columns_path = output_dir.join("curation_summary_table_columns.csv");
    let curation_summary_columns: Vec<String> = CURATION_SUMMARY_COLUMNS
        .iter()
        .map(|column| (*column).to_string())
        .collect();
    write_csv(
        &curation_summary_path,
        &curation_summary_columns,
        &[build_curation_summary_row(
            &result.summary,
            before_gff,
            after_gff,
        )],
    )?;
    let curation_info_columns: Vec<String> = CURATION_SUMMARY_COLUMN_INFO_COLUMNS
        .iter()
        .map(|column| (*column).to_string())
        .collect();
    write_csv(
        &curation_summary_columns_path,
        &curation_info_columns,
        &curation_summary_column_info_rows(),
    )?;
    let curation_core_metrics_path = output_dir.join("curation_core_metrics.csv");
    let curation_core_columns: Vec<String> = CURATION_CORE_COLUMNS
        .iter()
        .map(|column| (*column).to_string())
        .collect();
    write_csv(
        &curation_core_metrics_path,
        &curation_core_columns,
        &[build_curation_core_metrics_row(
            &result.summary,
            &name,
            &name,
            before_gff,
            after_gff,
        )],
    )?;
    log(&format!("Summary saved: {}", summary_path.display()));
    log(&format!(
        "Change log saved: {} ({} entries)",
        change_log_path.display(),
        result.change_log.len()
    ));
    log(&format!(
        "Curation summary saved: {}",
        curation_summary_path.display()
    ));
    log(&format!(
        "Curation summary columns saved: {}",
        curation_summary_columns_path.display()
    ));
    log(&format!(
        "Curation core metrics saved: {}",
        curation_core_metrics_path.display()
    ));
    Ok(CompareStats {
        run_name: name,
        change_log_entries: result.change_log.len(),
        summary_path,
        change_log_path,
        annotation_changes_bed_path,
        curation_summary_table_path: curation_summary_path,
        curation_summary_columns_path,
        curation_core_metrics_path,
    })
}

fn parse_number_float(entry: &gtk::Entry, label: &str, default: f64) -> Result<f64, String> {
    let text = entry.text().trim().to_string();
    if text.is_empty() {
        return Ok(default);
    }
    super::python_numeric::parse_python_float(&text)
        .ok_or_else(|| format!("{label} is not a valid number: {text}"))
}

fn parse_number_int(entry: &gtk::Entry, label: &str, default: i64) -> Result<BigInt, String> {
    let text = entry.text().trim().to_string();
    if text.is_empty() {
        return Ok(BigInt::from(default));
    }
    parse_python_bigint(&text).map_err(|_| format!("{label} is not a valid number: {text}"))
}

fn file_stem(path: &str) -> String {
    super::python_stem::python_stem(path)
}

fn derived_output_dir(before: &str) -> String {
    let name = format!("{}_structCompare", file_stem(before));
    let parent = Path::new(before).parent();
    let parent = match parent {
        Some(parent) if !parent.as_os_str().is_empty() => parent,
        _ => Path::new("."),
    };
    parent.join(name).to_string_lossy().into_owned()
}

fn build_result_text(
    stats: &CompareStats,
    before: &str,
    after: &str,
    scope: &str,
    overlap: &str,
) -> String {
    format!(
        "# GXF Struct. Anno. Compare\nBefore: {before}\nAfter: {after}\nRun name: {}\nGene scope: {scope}\nOverlap mode: {overlap}\nChange-log entries: {}\n\nOutput files:\n  {}\n  {}\n  {}\n  {}\n  {}\n  {}\n",
        stats.run_name,
        stats.change_log_entries,
        stats.summary_path.display(),
        stats.change_log_path.display(),
        stats.annotation_changes_bed_path.display(),
        stats.curation_summary_table_path.display(),
        stats.curation_summary_columns_path.display(),
        stats.curation_core_metrics_path.display(),
    )
}

fn widget<T: IsA<gtk::glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GXF Struct. Anno. Compare page is missing widget #{name}"))
}

#[allow(deprecated)]
pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let before_entry = widget::<gtk::Entry>(builder, "before_gxf_entry")?;
    let before_btn = widget::<gtk::Button>(builder, "before_gxf_btn")?;
    let after_entry = widget::<gtk::Entry>(builder, "after_gxf_entry")?;
    let after_btn = widget::<gtk::Button>(builder, "after_gxf_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_dir_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_dir_btn")?;
    let run_name_entry = widget::<gtk::Entry>(builder, "run_name_entry")?;
    let reciprocal_entry = widget::<gtk::Entry>(builder, "reciprocal_entry")?;
    let boundary_entry = widget::<gtk::Entry>(builder, "boundary_entry")?;
    let cds_entry = widget::<gtk::Entry>(builder, "cds_change_entry")?;
    let utr_entry = widget::<gtk::Entry>(builder, "utr_change_entry")?;
    let scope_combo = widget::<gtk::ComboBoxText>(builder, "gene_scope_combo")?;
    let overlap_combo = widget::<gtk::ComboBoxText>(builder, "overlap_mode_combo")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(
        &before_btn,
        &before_entry,
        window,
        false,
        "Select GFF3 File",
    );
    bind_file_chooser(&after_btn, &after_entry, window, false, "Select GFF3 File");
    bind_folder_chooser(
        &output_btn,
        &output_entry,
        window,
        "Select Output Directory",
    );
    attach_drop_target(&before_entry, false);
    attach_drop_target(&after_entry, false);
    attach_drop_target(&output_entry, true);

    let busy = Rc::new(Cell::new(false));
    let run_state = RunState::new(run_button.clone(), progress_bar.clone());
    {
        let busy = busy.clone();
        let before_entry = before_entry.clone();
        let after_entry = after_entry.clone();
        let output_entry = output_entry.clone();
        let run_name_entry = run_name_entry.clone();
        let reciprocal_entry = reciprocal_entry.clone();
        let boundary_entry = boundary_entry.clone();
        let cds_entry = cds_entry.clone();
        let utr_entry = utr_entry.clone();
        let scope_combo = scope_combo.clone();
        let overlap_combo = overlap_combo.clone();
        let result_textview = result_textview.clone();
        let log_textview = log_textview.clone();
        run_button.connect_clicked(move |_| {
            if busy.get() {
                return;
            }
            let before = before_entry.text().trim().to_string();
            let after = after_entry.text().trim().to_string();
            let mut out_dir = output_entry.text().trim().to_string();
            if before.is_empty() || !Path::new(&before).is_file() {
                append_log(
                    &log_textview,
                    &format!(
                        "[GXFStructCompare] Error: before GFF3 file not found: {}",
                        if before.is_empty() {
                            "(not set)"
                        } else {
                            &before
                        }
                    ),
                );
                return;
            }
            if after.is_empty() || !Path::new(&after).is_file() {
                append_log(
                    &log_textview,
                    &format!(
                        "[GXFStructCompare] Error: after GFF3 file not found: {}",
                        if after.is_empty() {
                            "(not set)"
                        } else {
                            &after
                        }
                    ),
                );
                return;
            }
            let reciprocal = match parse_number_float(
                &reciprocal_entry,
                "Reciprocal overlap",
                0.5,
            ) {
                Ok(value) => value,
                Err(error) => {
                    append_log(&log_textview, &format!("[GXFStructCompare] Error: {error}"));
                    return;
                }
            };
            let boundary = match parse_number_int(
                &boundary_entry,
                "Boundary tolerance",
                10,
            ) {
                Ok(value) => value,
                Err(error) => {
                    append_log(&log_textview, &format!("[GXFStructCompare] Error: {error}"));
                    return;
                }
            };
            let cds_change = match parse_number_float(
                &cds_entry,
                "CDS change threshold",
                0.1,
            ) {
                Ok(value) => value,
                Err(error) => {
                    append_log(&log_textview, &format!("[GXFStructCompare] Error: {error}"));
                    return;
                }
            };
            let utr_change = match parse_number_float(
                &utr_entry,
                "UTR change threshold",
                0.1,
            ) {
                Ok(value) => value,
                Err(error) => {
                    append_log(&log_textview, &format!("[GXFStructCompare] Error: {error}"));
                    return;
                }
            };
            if out_dir.is_empty() {
                out_dir = derived_output_dir(&before);
            }
            let run_name = {
                let value = run_name_entry.text().trim().to_string();
                if value.is_empty() {
                    None
                } else {
                    Some(value)
                }
            };
            let scope = scope_combo
                .active_id()
                .map(|value| value.to_string())
                .filter(|value| !value.is_empty())
                .unwrap_or_else(|| "mrna".to_string());
            let overlap = overlap_combo
                .active_id()
                .map(|value| value.to_string())
                .filter(|value| !value.is_empty())
                .unwrap_or_else(|| "hybrid".to_string());

            append_log(
                &log_textview,
                &format!(
                    "[GXFStructCompare] Starting: {before} vs {after} -> {out_dir}"
                ),
            );
            append_log(
                &log_textview,
                &format!(
                    "[GXFStructCompare] scope={scope} overlap={overlap} reciprocal={} boundary={boundary} cds={} utr={}",
                    python_float_str(reciprocal),
                    python_float_str(cds_change),
                    python_float_str(utr_change)
                ),
            );
            busy.set(true);

            let before_for_worker = PathBuf::from(&before);
            let after_for_worker = PathBuf::from(&after);
            let out_dir_for_worker = PathBuf::from(&out_dir);
            let run_name_for_worker = run_name.clone();
            let scope_for_worker = scope.clone();
            let overlap_for_worker = overlap.clone();
            let result_textview_done = result_textview.clone();
            let log_textview_done = log_textview.clone();
            let log_textview_for_done = log_textview.clone();
            let busy_done = busy.clone();
            run_state.run_with_logs(
                move |logs| {
                    struct_compare(
                        &before_for_worker,
                        &after_for_worker,
                        &out_dir_for_worker,
                        run_name_for_worker.as_deref(),
                        reciprocal,
                        boundary,
                        cds_change,
                        utr_change,
                        &scope_for_worker,
                        &overlap_for_worker,
                        |message| {
                            let _ = logs.send(message.to_string());
                        },
                    )
                },
                move |message| append_log(&log_textview_done, &message),
                move |outcome| {
                    busy_done.set(false);
                    match outcome {
                        Err(error) => {
                            append_log(
                                &log_textview_for_done,
                                &format!("[GXFStructCompare] Error: {error}"),
                            );
                            set_result(
                                &result_textview_done,
                                &format!(
                                    "# GXF Struct. Anno. Compare\n\nError:\n{error}\n"
                                ),
                            );
                        }
                        Ok(stats) => {
                            append_log(
                                &log_textview_for_done,
                                &format!(
                                    "[GXFStructCompare] Finished: {} change-log entries.",
                                    stats.change_log_entries
                                ),
                            );
                            for path in [
                                &stats.summary_path,
                                &stats.change_log_path,
                                &stats.annotation_changes_bed_path,
                                &stats.curation_summary_table_path,
                                &stats.curation_summary_columns_path,
                                &stats.curation_core_metrics_path,
                            ] {
                                append_log(
                                    &log_textview_for_done,
                                    &format!("[GXFStructCompare] Output: {}", path.display()),
                                );
                            }
                            set_result(
                                &result_textview_done,
                                &build_result_text(&stats, &before, &after, &scope, &overlap),
                            );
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

fn attach_drop_target(entry: &gtk::Entry, is_output: bool) {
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
        if path.is_dir() && !is_output {
            return false;
        }
        drop_entry.set_text(&path.to_string_lossy());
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

fn bind_folder_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    title: &'static str,
) {
    super::file_chooser::bind_entry_chooser(
        button,
        entry,
        window,
        super::file_chooser::ChooserMode::Folder,
        title,
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::Compression;
    use flate2::write::GzEncoder;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_TEST_TEMP: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let id = NEXT_TEST_TEMP.fetch_add(1, Ordering::Relaxed);
        std::env::temp_dir().join(format!(
            "gntools-rs-gxf-struct-compare-{}-{}-{}",
            std::process::id(),
            id,
            name
        ))
    }

    fn fixture(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/gxf_struct_compare")
            .join(name)
    }

    fn read_fixture(name: &str) -> String {
        std::fs::read_to_string(fixture(name)).unwrap()
    }

    fn case_params(case: &str) -> (&'static str, &'static str, f64, BigInt, f64, f64) {
        match case {
            "hybrid" => ("mrna", "hybrid", 0.5, BigInt::from(10), 0.1, 0.1),
            "reciprocal" => ("mrna", "reciprocal", 0.5, BigInt::from(10), 0.1, 0.1),
            "containment" => ("mrna", "containment", 0.5, BigInt::from(10), 0.1, 0.1),
            "coding" => ("coding", "hybrid", 0.5, BigInt::from(10), 0.1, 0.1),
            "strict" => ("all", "hybrid", 0.75, BigInt::from(0), 0.5, 0.5),
            _ => panic!("unknown case {case}"),
        }
    }

    fn assert_case_files(case: &str, stats: &CompareStats) {
        let expected = read_fixture(&format!("{case}/stats.txt"));
        assert_eq!(
            format!(
                "run_name={}\nchange_log_entries={}\n",
                stats.run_name, stats.change_log_entries
            ),
            expected
        );
        let pairs = [
            (
                format!("{case}/case_change_summary.csv"),
                &stats.summary_path,
            ),
            (
                format!("{case}/case_change_log.csv"),
                &stats.change_log_path,
            ),
            (
                format!("{case}/tracks/case_annotation_changes.bed"),
                &stats.annotation_changes_bed_path,
            ),
            (
                format!("{case}/curation_summary_table.csv"),
                &stats.curation_summary_table_path,
            ),
            (
                format!("{case}/curation_summary_table_columns.csv"),
                &stats.curation_summary_columns_path,
            ),
            (
                format!("{case}/curation_core_metrics.csv"),
                &stats.curation_core_metrics_path,
            ),
        ];
        for (fixture_name, actual_path) in pairs {
            assert_eq!(
                std::fs::read_to_string(actual_path).unwrap(),
                read_fixture(&fixture_name),
                "{case} mismatch for {fixture_name}"
            );
        }
    }

    #[test]
    fn struct_compare_matches_python_for_all_fixture_modes() {
        for case in ["hybrid", "reciprocal", "containment", "coding", "strict"] {
            let out_dir = temp_path(case);
            let (scope, overlap, reciprocal, boundary, cds_change, utr_change) = case_params(case);
            let stats = struct_compare(
                &fixture("before.gff3"),
                &fixture("after.gff3"),
                &out_dir,
                Some("case"),
                reciprocal,
                boundary,
                cds_change,
                utr_change,
                scope,
                overlap,
                |_| {},
            )
            .unwrap();
            assert_case_files(case, &stats);
            let _ = std::fs::remove_dir_all(out_dir);
        }
    }

    #[test]
    fn gzip_inputs_match_plain_inputs() {
        let work_dir = temp_path("gzip");
        std::fs::create_dir_all(&work_dir).unwrap();
        let before_gz = work_dir.join("before.gff3.gz");
        let after_gz = work_dir.join("after.gff3.gz");
        for (source, target) in [
            (fixture("before.gff3"), &before_gz),
            (fixture("after.gff3"), &after_gz),
        ] {
            let bytes = std::fs::read(source).unwrap();
            let file = File::create(target).unwrap();
            let mut encoder = GzEncoder::new(file, Compression::default());
            encoder.write_all(&bytes).unwrap();
            encoder.finish().unwrap();
        }
        let out_dir = work_dir.join("out");
        let stats = struct_compare(
            &before_gz,
            &after_gz,
            &out_dir,
            Some("case"),
            0.5,
            BigInt::from(10),
            0.1,
            0.1,
            "mrna",
            "hybrid",
            |_| {},
        )
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(&stats.summary_path).unwrap(),
            read_fixture("hybrid/case_change_summary.csv")
        );
        assert_eq!(
            std::fs::read_to_string(&stats.change_log_path).unwrap(),
            read_fixture("hybrid/case_change_log.csv")
        );
        assert_eq!(
            std::fs::read_to_string(&stats.annotation_changes_bed_path).unwrap(),
            read_fixture("hybrid/tracks/case_annotation_changes.bed")
        );
        assert_eq!(
            std::fs::read_to_string(&stats.curation_core_metrics_path).unwrap(),
            read_fixture("hybrid/curation_core_metrics.csv")
        );
        let expected_curation = read_fixture("hybrid/curation_summary_table.csv")
            .replace("before.gff3", "before.gff3.gz")
            .replace("after.gff3", "after.gff3.gz");
        assert_eq!(
            std::fs::read_to_string(&stats.curation_summary_table_path).unwrap(),
            expected_curation
        );
        let _ = std::fs::remove_dir_all(work_dir);
    }

    #[test]
    fn helpers_errors_and_run_name_inference_match_python() {
        let cases = [
            (0.0, "0.00"),
            (-0.0, "-0.00"),
            (14.285714285714285, "14.29"),
            (33.33333333333333, "33.33"),
            (70.58823529411765, "70.59"),
            (0.005, "0.01"),
            (-0.005, "-0.01"),
            (100.0, "100.00"),
        ];
        for (value, expected) in cases {
            assert_eq!(java_fixed2(value), expected, "{value:?}");
        }
        assert_eq!(safe_token("a b/c"), "a_b_c");
        assert_eq!(safe_token(""), "NA");
        assert_eq!(csv_escape("a,b"), "\"a,b\"");
        assert_eq!(csv_escape("a\"b"), "\"a\"\"b\"");
        assert_eq!(infer_name(Path::new("sample.before.gff3")), "sample");
        assert_eq!(infer_name(Path::new("sample.gff3")), "sample");
        assert_eq!(infer_name(Path::new(".hidden")), ".hidden");
        assert_eq!(
            resolve_run_name(Some("  custom "), Path::new("a.before.gff3")),
            "custom"
        );
        assert_eq!(derived_output_dir("input.gff3"), "./input_structCompare");
        assert_eq!(
            derived_output_dir("dir/input.gff3"),
            "dir/input_structCompare"
        );

        let work_dir = temp_path("errors");
        std::fs::create_dir_all(&work_dir).unwrap();
        let before = work_dir.join("before.gff3");
        let after = work_dir.join("after.gff3");
        std::fs::write(
            &before,
            "chrA\tsrc\tgene\t1\t100\t.\t+\t.\tID=g1\n\
             chrA\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=t1;Parent=g1\n\
             chrA\tsrc\texon\t1\t100\t.\t+\t.\tID=e1;Parent=t1\n",
        )
        .unwrap();
        std::fs::write(
            &after,
            "chrB\tsrc\tgene\t1\t100\t.\t+\t.\tID=g2\n\
             chrB\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=t2;Parent=g2\n\
             chrB\tsrc\texon\t1\t100\t.\t+\t.\tID=e2;Parent=t2\n",
        )
        .unwrap();
        assert_eq!(
            struct_compare(
                &before,
                &after,
                &work_dir.join("out"),
                None,
                0.5,
                BigInt::from(10),
                0.1,
                0.1,
                "mrna",
                "hybrid",
                |_| {},
            )
            .unwrap_err(),
            "No common seqids between before and after annotation files."
        );
        assert_eq!(
            struct_compare(
                &fixture("before.gff3"),
                &fixture("after.gff3"),
                &work_dir.join("out2"),
                None,
                0.5,
                BigInt::from(10),
                0.1,
                0.1,
                "mrna",
                "bad",
                |_| {},
            )
            .unwrap_err(),
            "Unsupported overlap_mode: bad"
        );
        assert_eq!(
            struct_compare(
                &fixture("before.gff3"),
                &fixture("after.gff3"),
                &work_dir.join("out3"),
                None,
                0.5,
                BigInt::from(10),
                0.1,
                0.1,
                "bad",
                "hybrid",
                |_| {},
            )
            .unwrap_err(),
            "Unsupported gene_scope: bad"
        );
        assert_eq!(
            struct_compare(
                &work_dir.join("missing.gff3"),
                &after,
                &work_dir.join("out4"),
                None,
                0.5,
                BigInt::from(10),
                0.1,
                0.1,
                "mrna",
                "hybrid",
                |_| {},
            )
            .unwrap_err(),
            format!(
                "Before file not found: {}",
                work_dir.join("missing.gff3").display()
            )
        );
        let _ = std::fs::remove_dir_all(work_dir);
    }

    #[test]
    fn cr_only_line_endings_match_python() {
        let work_dir = temp_path("cr-only");
        std::fs::create_dir_all(&work_dir).unwrap();
        let input = work_dir.join("input.gff3");
        std::fs::write(
            &input,
            "chr1\tsrc\tgene\t1\t10\t.\t+\t.\tID=g1\rchr1\tsrc\tmRNA\t1\t10\t.\t+\t.\tID=t1;Parent=g1\r",
        )
        .unwrap();
        let features = parse_gff3(&input).unwrap();
        assert_eq!(features.len(), 2);
        assert_eq!(features[0].seqid, "chr1");
        assert_eq!(features[0].start, BigInt::from(1));
        assert_eq!(features[1].feature_type, "mRNA");
        let _ = std::fs::remove_dir_all(work_dir);
    }

    #[test]
    fn huge_coordinates_are_preserved_in_models_and_change_logs() {
        let work_dir = temp_path("huge");
        std::fs::create_dir_all(&work_dir).unwrap();
        let start = "100000000000000000000000000000000000000000";
        let end_before = "100000000000000000000000000000000000000100";
        let end_after = "100000000000000000000000000000000000000200";
        let write_gff = |path: &Path, end: &str| {
            std::fs::write(
                path,
                format!(
                    "##gff-version 3\nchr1\tsrc\tgene\t{start}\t{end}\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t{start}\t{end}\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t{start}\t{end}\t.\t+\t.\tID=e1;Parent=t1\nchr1\tsrc\tCDS\t{start}\t{end}\t.\t+\t0\tID=c1;Parent=t1\n"
                ),
            )
            .unwrap();
        };
        let before = work_dir.join("before.gff3");
        let after = work_dir.join("after.gff3");
        write_gff(&before, end_before);
        write_gff(&after, end_after);

        let models = parse_gff3_to_models(&before, "mrna").unwrap();
        assert_eq!(models.genes.len(), 1);
        assert_eq!(models.genes[0].start.to_string(), start);
        assert_eq!(models.genes[0].end.to_string(), end_before);

        let out_dir = work_dir.join("out");
        let stats = struct_compare(
            &before,
            &after,
            &out_dir,
            Some("case"),
            0.5,
            BigInt::from(10),
            0.1,
            0.1,
            "mrna",
            "hybrid",
            |_| {},
        )
        .unwrap();
        let change_log = std::fs::read_to_string(&stats.change_log_path).unwrap();
        assert!(change_log.contains(start), "{change_log}");
        assert!(change_log.contains(end_before), "{change_log}");
        assert!(change_log.contains(end_after), "{change_log}");
        assert!(!change_log.contains(&i64::MAX.to_string()));
        let _ = std::fs::remove_dir_all(work_dir);
    }
}
