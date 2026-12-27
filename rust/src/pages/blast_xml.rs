use std::collections::{HashMap, HashSet};
use std::fmt::Write as _;
use std::sync::OnceLock;

use regex::Regex;

use super::tau_calc::java_double_to_string;

const BLAST_HEADER: &str = "QueryID\tSubjectID\tIdentity\tAlignmentLen\tMismatch\tGapOpen\tQueryStart\tQueryEnd\tSubjectStart\tSubjectEnd\tE-value\tBitScore\tSubjectDefID\tSubjectDef";
const TB_HEADER: &str = "Query_def\tQuery_len\tSubject_id\tSubject_def\tSubject_accession\tSubject_Len\tWeightCoverage\tSubject_Min_evalue\tSubject_Mean_evalue\tSubject_Max_evalue\tQuery_Start\tQuery_End\tSubject_Start\tSubject_End\tMin_Identity\tMax_Identity\tMin_BitScore\tMax_BitScore\tQuery_NonOverlapped_Hsp_Num\tSubject_NonOverlapped_Hsp_Num\tQuery_Confident_AlignLen\tSubject_Confident_AlignLen";

#[derive(Debug, Clone, Default)]
struct Node {
    name: String,
    text: String,
    children: Vec<Node>,
}

fn find_byte(bytes: &[u8], start: usize, needle: u8) -> Option<usize> {
    bytes
        .get(start..)?
        .iter()
        .position(|value| *value == needle)
        .map(|offset| start + offset)
}

fn find_tag_end(bytes: &[u8], start: usize) -> Option<usize> {
    let mut quote = None;
    let mut index = start;
    while index < bytes.len() {
        let byte = bytes[index];
        if let Some(active) = quote {
            if byte == active {
                quote = None;
            }
        } else if byte == b'"' || byte == b'\'' {
            quote = Some(byte);
        } else if byte == b'>' {
            return Some(index);
        }
        index += 1;
    }
    None
}

fn find_doctype_end(bytes: &[u8], start: usize) -> Option<usize> {
    let mut quote = None;
    let mut bracket_depth = 0usize;
    let mut index = start;
    while index < bytes.len() {
        let byte = bytes[index];
        if let Some(active) = quote {
            if byte == active {
                quote = None;
            }
        } else if byte == b'"' || byte == b'\'' {
            quote = Some(byte);
        } else if byte == b'[' {
            bracket_depth += 1;
        } else if byte == b']' {
            bracket_depth = bracket_depth.saturating_sub(1);
        } else if byte == b'>' && bracket_depth == 0 {
            return Some(index);
        }
        index += 1;
    }
    None
}

fn decode_entity(entity: &str) -> Option<String> {
    match entity {
        "amp" => Some("&".to_string()),
        "lt" => Some("<".to_string()),
        "gt" => Some(">".to_string()),
        "quot" => Some("\"".to_string()),
        "apos" => Some("'".to_string()),
        _ if entity.starts_with('#') => {
            let digits = &entity[1..];
            let (radix, value) = if let Some(hex) = digits.strip_prefix(['x', 'X']) {
                (16, hex)
            } else {
                (10, digits)
            };
            let parsed = u32::from_str_radix(value, radix).ok()?;
            char::from_u32(parsed).map(|character| character.to_string())
        }
        _ => None,
    }
}

fn decode_entities(text: &str) -> String {
    let mut output = String::with_capacity(text.len());
    let mut chars = text.chars().peekable();
    while let Some(character) = chars.next() {
        if character != '&' {
            output.push(character);
            continue;
        }
        let mut entity = String::new();
        let mut closed = false;
        while let Some(&next) = chars.peek() {
            if next == ';' {
                chars.next();
                closed = true;
                break;
            }
            if next == '&' || entity.len() >= 32 {
                break;
            }
            if let Some(value) = chars.next() {
                entity.push(value);
            }
        }
        if closed {
            if let Some(decoded) = decode_entity(&entity) {
                output.push_str(&decoded);
                continue;
            }
        }
        output.push('&');
        output.push_str(&entity);
        if closed {
            output.push(';');
        }
    }
    output
}

fn attach_node(stack: &mut Vec<Node>, root: &mut Option<Node>, node: Node) -> Result<(), String> {
    if let Some(parent) = stack.last_mut() {
        parent.children.push(node);
    } else if root.is_none() {
        *root = Some(node);
    } else {
        return Err("BLAST XML has multiple root elements".to_string());
    }
    Ok(())
}

fn parse_tree(input: &[u8]) -> Result<Node, String> {
    let text = String::from_utf8_lossy(input);
    let bytes = text.as_bytes();
    let length = bytes.len();
    let mut stack: Vec<Node> = Vec::new();
    let mut root: Option<Node> = None;
    let mut index = 0usize;
    while index < length {
        if bytes[index] != b'<' {
            let end = find_byte(bytes, index, b'<').unwrap_or(length);
            if let Some(current) = stack.last_mut() {
                current
                    .text
                    .push_str(&decode_entities(&String::from_utf8_lossy(
                        &bytes[index..end],
                    )));
            }
            index = end;
            continue;
        }
        if bytes[index..].starts_with(b"<!--") {
            let end = bytes[index + 4..]
                .windows(3)
                .position(|window| window == b"-->")
                .map(|offset| index + 4 + offset)
                .ok_or_else(|| "unterminated XML comment".to_string())?;
            index = end + 3;
            continue;
        }
        if bytes[index..].starts_with(b"<?") {
            let end = bytes[index + 2..]
                .windows(2)
                .position(|window| window == b"?>")
                .map(|offset| index + 2 + offset)
                .ok_or_else(|| "unterminated XML processing instruction".to_string())?;
            index = end + 2;
            continue;
        }
        if bytes[index..].starts_with(b"<![CDATA[") {
            let end = bytes[index + 9..]
                .windows(3)
                .position(|window| window == b"]]>")
                .map(|offset| index + 9 + offset)
                .ok_or_else(|| "unterminated XML CDATA".to_string())?;
            if let Some(current) = stack.last_mut() {
                current
                    .text
                    .push_str(&String::from_utf8_lossy(&bytes[index + 9..end]));
            }
            index = end + 3;
            continue;
        }
        if bytes[index..].starts_with(b"<!") {
            let end = find_doctype_end(bytes, index + 2)
                .ok_or_else(|| "unterminated XML declaration".to_string())?;
            index = end + 1;
            continue;
        }
        if bytes[index..].starts_with(b"</") {
            let end = find_byte(bytes, index + 2, b'>')
                .ok_or_else(|| "unterminated XML closing tag".to_string())?;
            let name = String::from_utf8_lossy(&bytes[index + 2..end])
                .trim()
                .to_string();
            if name.is_empty() {
                return Err("XML closing tag has no name".to_string());
            }
            let node = stack
                .pop()
                .ok_or_else(|| format!("unexpected XML closing tag </{name}>"))?;
            if node.name != name {
                return Err(format!(
                    "XML closing tag </{name}> does not match <{}>",
                    node.name
                ));
            }
            attach_node(&mut stack, &mut root, node)?;
            index = end + 1;
            continue;
        }
        let end = find_tag_end(bytes, index + 1)
            .ok_or_else(|| "unterminated XML opening tag".to_string())?;
        let mut content = String::from_utf8_lossy(&bytes[index + 1..end])
            .trim()
            .to_string();
        let mut self_closing = false;
        if let Some(stripped) = content.strip_suffix('/') {
            self_closing = true;
            content = stripped.trim_end().to_string();
        }
        let name = content.split_whitespace().next().unwrap_or("").to_string();
        if name.is_empty() {
            return Err("XML opening tag has no name".to_string());
        }
        let node = Node {
            name,
            text: String::new(),
            children: Vec::new(),
        };
        if self_closing {
            attach_node(&mut stack, &mut root, node)?;
        } else {
            stack.push(node);
        }
        index = end + 1;
    }
    if !stack.is_empty() {
        return Err("BLAST XML has an unterminated element".to_string());
    }
    root.ok_or_else(|| "BLAST XML has no root element".to_string())
}

fn child<'a>(node: &'a Node, name: &str) -> Option<&'a Node> {
    node.children.iter().find(|child| child.name == name)
}

fn child_text(node: &Node, name: &str) -> Option<String> {
    child(node, name).map(|child| child.text.clone())
}

#[derive(Debug, Clone, Default)]
struct HspXml {
    num: Option<String>,
    bit_score: Option<String>,
    score: Option<String>,
    evalue: Option<String>,
    identity: Option<String>,
    positive: Option<String>,
    query_from: Option<String>,
    query_to: Option<String>,
    hit_from: Option<String>,
    hit_to: Option<String>,
    query_frame: Option<String>,
    hit_frame: Option<String>,
    align_len: Option<String>,
    gaps: Option<String>,
    query_seq: Option<String>,
    hit_seq: Option<String>,
    midline: Option<String>,
}

#[derive(Debug, Clone, Default)]
struct HitXml {
    num: Option<String>,
    id: Option<String>,
    def: Option<String>,
    accession: Option<String>,
    len: Option<String>,
    hsps: Vec<HspXml>,
}

#[derive(Debug, Clone, Default)]
struct IterationXml {
    num: Option<String>,
    query_id: Option<String>,
    query_title: Option<String>,
    query_len: Option<String>,
    hits: Vec<HitXml>,
}

#[derive(Debug, Clone, Default)]
pub(crate) struct BlastXml {
    program: Option<String>,
    version: String,
    reference: String,
    db: String,
    iterations: Vec<IterationXml>,
}

fn parse_hsp(node: &Node) -> HspXml {
    HspXml {
        num: child_text(node, "Hsp_num"),
        bit_score: child_text(node, "Hsp_bit-score"),
        score: child_text(node, "Hsp_score"),
        evalue: child_text(node, "Hsp_evalue"),
        identity: child_text(node, "Hsp_identity"),
        positive: child_text(node, "Hsp_positive"),
        query_from: child_text(node, "Hsp_query-from"),
        query_to: child_text(node, "Hsp_query-to"),
        hit_from: child_text(node, "Hsp_hit-from"),
        hit_to: child_text(node, "Hsp_hit-to"),
        query_frame: child_text(node, "Hsp_query-frame"),
        hit_frame: child_text(node, "Hsp_hit-frame"),
        align_len: child_text(node, "Hsp_align-len"),
        gaps: child_text(node, "Hsp_gaps"),
        query_seq: child_text(node, "Hsp_qseq"),
        hit_seq: child_text(node, "Hsp_hseq"),
        midline: child_text(node, "Hsp_midline"),
    }
}

fn parse_hit(node: &Node) -> HitXml {
    let hsps = child(node, "Hit_hsps")
        .map(|container| {
            container
                .children
                .iter()
                .filter(|child| child.name == "Hsp")
                .map(parse_hsp)
                .collect()
        })
        .unwrap_or_default();
    HitXml {
        num: child_text(node, "Hit_num"),
        id: child_text(node, "Hit_id"),
        def: child_text(node, "Hit_def"),
        accession: child_text(node, "Hit_accession"),
        len: child_text(node, "Hit_len"),
        hsps,
    }
}

fn parse_iteration(node: &Node) -> IterationXml {
    let hits = child(node, "Iteration_hits")
        .map(|container| {
            container
                .children
                .iter()
                .filter(|child| child.name == "Hit")
                .map(parse_hit)
                .collect()
        })
        .unwrap_or_default();
    IterationXml {
        num: child_text(node, "Iteration_iter-num"),
        query_id: child_text(node, "Iteration_query-ID"),
        query_title: child_text(node, "Iteration_query-def"),
        query_len: child_text(node, "Iteration_query-len"),
        hits,
    }
}

pub(crate) fn parse(xml_bytes: &[u8]) -> Result<BlastXml, String> {
    let root = parse_tree(xml_bytes)?;
    if root.name != "BlastOutput" {
        return Err("BLAST XML root element is not <BlastOutput>".to_string());
    }
    let mut iterations = Vec::new();
    for container in root
        .children
        .iter()
        .filter(|child| child.name == "BlastOutput_iterations")
    {
        for iteration in container
            .children
            .iter()
            .filter(|child| child.name == "Iteration")
        {
            iterations.push(parse_iteration(iteration));
        }
    }
    Ok(BlastXml {
        program: child_text(&root, "BlastOutput_program"),
        version: child_text(&root, "BlastOutput_version").unwrap_or_default(),
        reference: child_text(&root, "BlastOutput_reference").unwrap_or_default(),
        db: child_text(&root, "BlastOutput_db").unwrap_or_default(),
        iterations,
    })
}

fn is_java_whitespace(byte: u8) -> bool {
    matches!(byte, b' ' | b'\t' | b'\n' | 0x0B | 0x0C | b'\r')
}

fn java_split_ws(text: &str, limit: usize) -> Vec<String> {
    if text.is_empty() {
        return vec![String::new()];
    }
    let bytes = text.as_bytes();
    let mut parts = Vec::new();
    let mut start = 0usize;
    let mut index = 0usize;
    while index < bytes.len() {
        if is_java_whitespace(bytes[index]) {
            parts.push(text[start..index].to_string());
            while index < bytes.len() && is_java_whitespace(bytes[index]) {
                index += 1;
            }
            start = index;
            if limit > 0 && parts.len() == limit - 1 {
                break;
            }
        } else {
            index += 1;
        }
    }
    parts.push(text[start..].to_string());
    if limit == 0 {
        while parts.last().is_some_and(|part| part.is_empty()) {
            parts.pop();
        }
    }
    parts
}

fn java_decimal_format(value: f64, max_fraction_digits: usize) -> String {
    if value.is_nan() {
        return "NaN".to_string();
    }
    if value.is_infinite() {
        return if value > 0.0 { "∞" } else { "-∞" }.to_string();
    }
    let mut text = format!("{value:.max_fraction_digits$}");
    if max_fraction_digits > 0 {
        if let Some(dot) = text.find('.') {
            let fraction = text[dot + 1..].trim_end_matches('0').len();
            if fraction == 0 {
                text.truncate(dot);
            } else {
                text.truncate(dot + 1 + fraction);
            }
        }
    }
    text
}

fn required<'a>(value: &'a Option<String>, field: &str, mode: &str) -> Result<&'a str, String> {
    value.as_deref().ok_or_else(|| {
        format!("BLAST XML is missing <{field}> required by the '{mode}' output mode")
    })
}

#[derive(Clone, Copy)]
struct Position {
    start: i64,
    end: i64,
}

fn overlaps(position: &Position, seen_positions: &[Position]) -> bool {
    for seen in seen_positions {
        let min_start = position.start.min(seen.start);
        let max_end = position.end.max(seen.end);
        if max_end - min_start > (position.end - position.start) + (seen.end - seen.start) {
            continue;
        }
        return true;
    }
    false
}

struct HitStatistics {
    confidence_query_coverage: f64,
    confidence_subject_coverage: f64,
    min_evalue: f64,
    max_evalue: f64,
    min_bit_score: f64,
    max_bit_score: f64,
    min_identity_percent: f64,
    max_identity_percent: f64,
    min_query_start: i64,
    max_query_end: i64,
    min_subject_start: i64,
    max_subject_end: i64,
    query_non_overlapped_hsp_num: usize,
    subject_non_overlapped_hsp_num: usize,
    cumulate_query_confidence_alignment_len: i64,
    cumulate_subject_confidence_alignment_len: i64,
}

fn float_value(value: Option<&str>) -> Option<f64> {
    value.and_then(|text| text.trim().parse::<f64>().ok())
}

fn integer_value(value: Option<&str>) -> Option<i64> {
    value.and_then(|text| text.trim().parse::<i64>().ok())
}

fn hit_statistics(hit: &HitXml, query_len: Option<&str>) -> Result<HitStatistics, String> {
    let total = hit.hsps.len();
    if total == 0 {
        return Err("hit has no HSPs".to_string());
    }
    let mut subject_positions = Vec::with_capacity(total);
    let mut query_positions = Vec::with_capacity(total);
    let mut min_evalue = f64::MAX;
    let mut max_evalue = -f64::MAX;
    let mut min_bit_score = f64::MAX;
    let mut max_bit_score = -f64::MAX;
    let mut min_identity = f64::MAX;
    let mut max_identity = -f64::MAX;
    for hsp in &hit.hsps {
        let evalue =
            float_value(hsp.evalue.as_deref()).ok_or_else(|| "invalid e-value".to_string())?;
        let bit_score =
            float_value(hsp.bit_score.as_deref()).ok_or_else(|| "invalid bit score".to_string())?;
        let positive = float_value(hsp.positive.as_deref())
            .ok_or_else(|| "invalid positive count".to_string())?;
        let align_len = float_value(hsp.align_len.as_deref())
            .ok_or_else(|| "invalid alignment length".to_string())?;
        let identity = positive / align_len;
        if min_identity > identity {
            min_identity = identity;
        }
        if max_identity < identity {
            max_identity = identity;
        }
        if min_evalue > evalue {
            min_evalue = evalue;
        }
        if max_evalue < evalue {
            max_evalue = evalue;
        }
        if min_bit_score > bit_score {
            min_bit_score = bit_score;
        }
        if max_bit_score < bit_score {
            max_bit_score = bit_score;
        }
        let mut query_start = integer_value(hsp.query_from.as_deref())
            .ok_or_else(|| "invalid query start".to_string())?;
        let mut query_end = integer_value(hsp.query_to.as_deref())
            .ok_or_else(|| "invalid query end".to_string())?;
        let mut subject_start = integer_value(hsp.hit_from.as_deref())
            .ok_or_else(|| "invalid subject start".to_string())?;
        let mut subject_end = integer_value(hsp.hit_to.as_deref())
            .ok_or_else(|| "invalid subject end".to_string())?;
        if query_start > query_end {
            std::mem::swap(&mut query_start, &mut query_end);
        }
        if subject_start > subject_end {
            std::mem::swap(&mut subject_start, &mut subject_end);
        }
        query_positions.push(Position {
            start: query_start,
            end: query_end,
        });
        subject_positions.push(Position {
            start: subject_start,
            end: subject_end,
        });
    }
    subject_positions.sort_by_key(|position| (-(position.end - position.start), position.start));
    query_positions.sort_by_key(|position| (-(position.end - position.start), position.start));

    let mut min_query_start = i64::MAX;
    let mut max_query_end = i64::MIN;
    let mut min_subject_start = i64::MAX;
    let mut max_subject_end = i64::MIN;
    let mut query_non_overlap = 0usize;
    let mut subject_non_overlap = 0usize;

    let previous_subject = subject_positions[0];
    let previous_query = query_positions[0];
    let mut cumulate_query_len = previous_query.end - previous_query.start + 1;
    let mut cumulate_subject_len = previous_subject.end - previous_subject.start + 1;
    if min_subject_start > previous_subject.start {
        min_subject_start = previous_subject.start;
    }
    if max_subject_end < previous_subject.end {
        max_subject_end = previous_subject.end;
    }
    if min_query_start > previous_query.start {
        min_query_start = previous_query.start;
    }
    if max_query_end < previous_query.end {
        max_query_end = previous_query.end;
    }
    query_non_overlap += 1;
    subject_non_overlap += 1;
    let mut seen_subject = vec![previous_subject];
    let mut seen_query = vec![previous_query];
    for index in 1..total {
        let current_subject = subject_positions[index];
        if !overlaps(&current_subject, &seen_subject) {
            cumulate_subject_len += current_subject.end - current_subject.start + 1;
            seen_subject.push(current_subject);
            if min_subject_start > current_subject.start {
                min_subject_start = current_subject.start;
            }
            if max_subject_end < current_subject.end {
                max_subject_end = current_subject.end;
            }
            subject_non_overlap += 1;
        }
        let current_query = query_positions[index];
        if overlaps(&current_query, &seen_query) {
            continue;
        }
        cumulate_query_len += current_query.end - current_query.start + 1;
        seen_query.push(current_query);
        if min_query_start > current_query.start {
            min_query_start = current_query.start;
        }
        if max_query_end < current_query.end {
            max_query_end = current_query.end;
        }
        query_non_overlap += 1;
    }
    let parsed_query_len =
        float_value(query_len).ok_or_else(|| "invalid query length".to_string())?;
    let (confidence_query_coverage, confidence_subject_coverage) = if parsed_query_len <= 0.0 {
        (-10.0, -10.0)
    } else {
        let subject_len =
            float_value(hit.len.as_deref()).ok_or_else(|| "invalid subject length".to_string())?;
        (
            cumulate_query_len as f64 / parsed_query_len,
            cumulate_subject_len as f64 / subject_len,
        )
    };
    Ok(HitStatistics {
        confidence_query_coverage,
        confidence_subject_coverage,
        min_evalue,
        max_evalue,
        min_bit_score,
        max_bit_score,
        min_identity_percent: min_identity,
        max_identity_percent: max_identity,
        min_query_start,
        max_query_end,
        min_subject_start,
        max_subject_end,
        query_non_overlapped_hsp_num: query_non_overlap,
        subject_non_overlapped_hsp_num: subject_non_overlap,
        cumulate_query_confidence_alignment_len: cumulate_query_len,
        cumulate_subject_confidence_alignment_len: cumulate_subject_len,
    })
}

fn java_trim(text: &str) -> String {
    text.trim_matches(|character: char| character <= ' ')
        .to_string()
}

fn hit_log_value(value: Option<&str>) -> &str {
    value.unwrap_or("None")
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

pub(crate) struct JavaHashMapOrder {
    capacity: usize,
    threshold: usize,
    buckets: Vec<Vec<String>>,
    members: HashSet<String>,
}

impl JavaHashMapOrder {
    pub(crate) fn new() -> Self {
        Self {
            capacity: 16,
            threshold: 12,
            buckets: vec![Vec::new(); 16],
            members: HashSet::new(),
        }
    }

    pub(crate) fn add(&mut self, value: String) {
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

    pub(crate) fn keys(&self) -> Vec<String> {
        self.buckets.iter().flatten().cloned().collect()
    }
}

fn bracket_pattern() -> &'static Regex {
    static PATTERN: OnceLock<Regex> = OnceLock::new();
    PATTERN.get_or_init(|| Regex::new(r"\[[^ \t\n\x0B\f\r]+ [^ \t\n\x0B\f\r]+\]").unwrap())
}

fn filtered_word(word: &str) -> bool {
    matches!(
        word.to_lowercase().as_str(),
        "protein"
            | "proteins"
            | "predicted"
            | "putative"
            | "like"
            | "of"
            | "probable"
            | "from"
            | "isoform"
            | "the"
            | "to"
            | "member"
            | "recname:"
            | "altname:"
            | "flags:"
            | "precursor"
    )
}

fn diamond_hit_definition(hit: &HitXml, definition: &str) -> String {
    if let Some(id) = hit.id.as_deref() {
        if let Some(rest) = definition.strip_prefix(id) {
            if rest.is_empty() {
                return String::new();
            }
            let mut characters = rest.chars();
            if characters
                .next()
                .is_some_and(|character| character.is_whitespace())
            {
                return characters.as_str().to_string();
            }
        }
    }
    definition.to_string()
}

#[derive(Debug, Clone, Default)]
pub(crate) struct PlotHsp {
    pub qstart: i64,
    pub qend: i64,
    pub qframe: i64,
    pub sstart: i64,
    pub send: i64,
    pub sframe: i64,
    pub evalue: String,
    pub bitscore: f64,
    pub pident: f64,
    pub qseq: String,
    pub hseq: String,
    pub midline: String,
}

#[derive(Debug, Clone, Default)]
pub(crate) struct PlotHit {
    pub id: String,
    pub def: String,
    pub acc: String,
    pub len: i64,
    pub hsps: Vec<PlotHsp>,
}

#[derive(Debug, Clone, Default)]
pub(crate) struct PlotIteration {
    pub query_id: String,
    pub query_def: String,
    pub query_len: i64,
    pub hits: Vec<PlotHit>,
}

fn plot_int(value: Option<&str>, default: i64) -> i64 {
    value
        .and_then(|text| text.trim().parse::<i64>().ok())
        .unwrap_or(default)
}

fn plot_float(value: Option<&str>, default: f64) -> f64 {
    value
        .and_then(|text| text.trim().parse::<f64>().ok())
        .unwrap_or(default)
}

fn plot_frame(value: Option<&str>) -> i64 {
    let frame = plot_int(value, 1);
    if frame == 0 { 1 } else { frame }
}

impl BlastXml {
    pub(crate) fn plot_iterations(&self) -> Vec<PlotIteration> {
        self.iterations
            .iter()
            .map(|iteration| PlotIteration {
                query_id: iteration.query_id.clone().unwrap_or_default(),
                query_def: iteration.query_title.clone().unwrap_or_default(),
                query_len: plot_int(iteration.query_len.as_deref(), 0),
                hits: iteration
                    .hits
                    .iter()
                    .map(|hit| PlotHit {
                        id: hit.id.clone().unwrap_or_default(),
                        def: hit.def.clone().unwrap_or_default(),
                        acc: hit.accession.clone().unwrap_or_default(),
                        len: plot_int(hit.len.as_deref(), 0),
                        hsps: hit
                            .hsps
                            .iter()
                            .map(|hsp| PlotHsp {
                                qstart: plot_int(hsp.query_from.as_deref(), 0),
                                qend: plot_int(hsp.query_to.as_deref(), 0),
                                qframe: plot_frame(hsp.query_frame.as_deref()),
                                sstart: plot_int(hsp.hit_from.as_deref(), 0),
                                send: plot_int(hsp.hit_to.as_deref(), 0),
                                sframe: plot_frame(hsp.hit_frame.as_deref()),
                                evalue: hsp
                                    .evalue
                                    .clone()
                                    .filter(|value| !value.is_empty())
                                    .unwrap_or_else(|| "0".to_string()),
                                bitscore: plot_float(hsp.bit_score.as_deref(), 0.0),
                                pident: plot_float(hsp.identity.as_deref(), 0.0),
                                qseq: hsp.query_seq.clone().unwrap_or_default(),
                                hseq: hsp.hit_seq.clone().unwrap_or_default(),
                                midline: hsp.midline.clone().unwrap_or_default(),
                            })
                            .collect(),
                    })
                    .collect(),
            })
            .collect()
    }

    pub(crate) fn counts(&self) -> (usize, usize) {
        (
            self.iterations.len(),
            self.iterations
                .iter()
                .map(|iteration| iteration.hits.len())
                .sum(),
        )
    }

    pub(crate) fn blast_table(&self) -> Result<(String, usize), String> {
        let mut output = String::from(BLAST_HEADER);
        output.push('\n');
        let mut rows = 0usize;
        for iteration in &self.iterations {
            let query_def = required(&iteration.query_title, "Iteration_query-def", "blast")?;
            let query_id = java_split_ws(query_def, 0)
                .into_iter()
                .next()
                .unwrap_or_default();
            for hit in &iteration.hits {
                let subject_id = hit.id.clone().unwrap_or_else(|| "null".to_string());
                let hit_def = required(&hit.def, "Hit_def", "blast")?;
                let hit_def_parts = java_split_ws(hit_def, 2);
                let hit_def_id = hit_def_parts.first().cloned().unwrap_or_default();
                let hit_def_text = if hit_def_parts.len() == 2 {
                    hit_def_parts[1].clone()
                } else {
                    "-".to_string()
                };
                for hsp in &hit.hsps {
                    let align_len_text = required(&hsp.align_len, "Hsp_align-len", "blast")?;
                    let identity_text = required(&hsp.identity, "Hsp_identity", "blast")?;
                    let bit_score_text = required(&hsp.bit_score, "Hsp_bit-score", "blast")?;
                    let align_len = align_len_text.trim().parse::<i64>().map_err(|_| {
                        format!("invalid literal for int() with base 10: {align_len_text:?}")
                    })?;
                    let identity = identity_text.trim().parse::<i64>().map_err(|_| {
                        format!("invalid literal for int() with base 10: {identity_text:?}")
                    })?;
                    let bit_score = bit_score_text.trim().parse::<f64>().map_err(|_| {
                        format!("could not convert string to float: {bit_score_text:?}")
                    })?;
                    let pident = identity as f64 / align_len as f64 * 100.0;
                    let columns = [
                        query_id.clone(),
                        subject_id.clone(),
                        java_decimal_format(pident, 3),
                        align_len.to_string(),
                        (align_len - identity).to_string(),
                        hsp.gaps.clone().unwrap_or_else(|| "null".to_string()),
                        hsp.query_from.clone().unwrap_or_else(|| "null".to_string()),
                        hsp.query_to.clone().unwrap_or_else(|| "null".to_string()),
                        hsp.hit_from.clone().unwrap_or_else(|| "null".to_string()),
                        hsp.hit_to.clone().unwrap_or_else(|| "null".to_string()),
                        hsp.evalue.clone().unwrap_or_else(|| "null".to_string()),
                        java_decimal_format(bit_score - 1.0, 0),
                        hit_def_id.clone(),
                        hit_def_text.clone(),
                    ];
                    output.push_str(&columns.join("\t"));
                    output.push('\n');
                    rows += 1;
                }
            }
        }
        Ok((output, rows))
    }

    #[allow(dead_code)]
    pub(crate) fn tb_table(&self, log: &mut dyn FnMut(&str)) -> Result<(String, usize), String> {
        let program = self.program.as_deref().ok_or_else(|| {
            "Input BLAST XML file contains no header info before <Iteration> (missing <BlastOutput_program>)".to_string()
        })?;
        let lowered = program.to_lowercase();
        if !["blastn", "blastp", "blastx", "tblastn", "tblastx"].contains(&lowered.as_str()) {
            return Err(format!(
                "Unsupported BLAST program '{program}' in BlastOutput_program; expected one of blastn, blastp, blastx, tblastn, tblastx"
            ));
        }
        let mut output = String::from(TB_HEADER);
        output.push('\n');
        let mut rows = 0usize;
        for iteration in &self.iterations {
            let prefix = format!(
                "{}\t{}\t",
                iteration.query_title.as_deref().unwrap_or("null"),
                iteration.query_len.as_deref().unwrap_or("null")
            );
            for hit in &iteration.hits {
                match hit_statistics(hit, iteration.query_len.as_deref()) {
                    Ok(stats) => {
                        let columns = [
                            format!("{prefix}{}", hit.id.as_deref().unwrap_or("null")),
                            hit.def.clone().unwrap_or_else(|| "null".to_string()),
                            hit.accession.clone().unwrap_or_else(|| "null".to_string()),
                            hit.len.clone().unwrap_or_else(|| "null".to_string()),
                            java_double_to_string(
                                stats
                                    .confidence_query_coverage
                                    .max(stats.confidence_subject_coverage),
                            ),
                            java_double_to_string(stats.min_evalue),
                            java_double_to_string((stats.min_evalue + stats.max_evalue) / 2.0),
                            java_double_to_string(stats.max_evalue),
                            stats.min_query_start.to_string(),
                            stats.max_query_end.to_string(),
                            stats.min_subject_start.to_string(),
                            stats.max_subject_end.to_string(),
                            java_double_to_string(stats.min_identity_percent),
                            java_double_to_string(stats.max_identity_percent),
                            java_double_to_string(stats.min_bit_score),
                            java_double_to_string(stats.max_bit_score),
                            stats.query_non_overlapped_hsp_num.to_string(),
                            stats.subject_non_overlapped_hsp_num.to_string(),
                            stats.cumulate_query_confidence_alignment_len.to_string(),
                            stats.cumulate_subject_confidence_alignment_len.to_string(),
                        ];
                        output.push_str(&java_trim(&columns.join("\t")));
                        output.push('\n');
                        rows += 1;
                    }
                    Err(_) => log(&format!(
                        "[BlastXML] Can not process Hit:==> Hit{{hitNum={}, hitId={}, hitDef={}, hitAccession={}, hitLen={}}}",
                        hit_log_value(hit.num.as_deref()),
                        hit_log_value(hit.id.as_deref()),
                        hit_log_value(hit.def.as_deref()),
                        hit_log_value(hit.accession.as_deref()),
                        hit_log_value(hit.len.as_deref()),
                    )),
                }
            }
        }
        Ok((output, rows))
    }

    #[allow(dead_code)]
    pub(crate) fn summary_table(&self, hit_num: usize) -> Result<(String, usize), String> {
        self.summary_table_impl(hit_num, false)
    }

    pub(crate) fn diamond_summary_table(&self, hit_num: usize) -> Result<(String, usize), String> {
        self.summary_table_impl(hit_num, true)
    }

    fn summary_table_impl(
        &self,
        hit_num: usize,
        diamond_definitions: bool,
    ) -> Result<(String, usize), String> {
        let mut output = String::new();
        let mut rows = 0usize;
        for iteration in &self.iterations {
            let query_def = required(&iteration.query_title, "Iteration_query-def", "summary")?;
            let query_def = java_split_ws(query_def, 0)
                .into_iter()
                .next()
                .unwrap_or_default();
            let lines: Vec<Option<String>> = iteration
                .hits
                .iter()
                .take(hit_num)
                .map(|hit| {
                    hit.def.as_deref().map(|def| {
                        if diamond_definitions {
                            diamond_hit_definition(hit, def)
                        } else {
                            def.to_string()
                        }
                    })
                })
                .collect();
            if lines.is_empty() {
                output.push_str(&query_def);
                output.push_str("\tNo Hit Found\tNA");
                for _ in 0..6 {
                    output.push_str("\tNA");
                }
                output.push('\n');
                rows += 1;
                continue;
            }
            let mut counts: HashMap<String, i64> = HashMap::new();
            let mut order = JavaHashMapOrder::new();
            for line in &lines {
                let Some(line) = line.as_deref() else {
                    return Err(
                        "BLAST XML is missing <Hit_def> required by the 'summary' output mode"
                            .to_string(),
                    );
                };
                let mut text = line;
                if let Some(index) = text.find("OS=") {
                    text = &text[..index];
                }
                let replaced = text.replace("Full=", "");
                let cleaned = bracket_pattern().replace_all(&replaced, "");
                for word in java_split_ws(&cleaned, 0) {
                    if word.chars().count() < 2 || filtered_word(&word) {
                        continue;
                    }
                    if let Some(count) = counts.get_mut(&word) {
                        *count += 1;
                        continue;
                    }
                    counts.insert(word.clone(), 1);
                    order.add(word);
                }
            }
            let mut ordered = order.keys();
            ordered.sort_by(|left, right| counts[right].cmp(&counts[left]));
            if ordered.is_empty() {
                return Err(format!(
                    "Cannot build the 'summary' table: query '{query_def}' has hit definitions without any usable word"
                ));
            }
            if ordered.len() < 2 {
                output.push_str(&format!(
                    "{query_def}\t{}({})\t",
                    ordered[0], counts[&ordered[0]]
                ));
            } else {
                output.push_str(&format!(
                    "{query_def}\t{}({})\t{}({})",
                    ordered[0], counts[&ordered[0]], ordered[1], counts[&ordered[1]]
                ));
            }
            let mut index = 5i32;
            for line in &lines {
                if index < 0 {
                    break;
                }
                index -= 1;
                output.push('\t');
                output.push_str(line.as_deref().unwrap_or("None"));
            }
            while index > 0 {
                index -= 1;
                output.push_str("\tNA");
            }
            output.push('\n');
            rows += 1;
        }
        Ok((output, rows))
    }

    pub(crate) fn json(&self) -> Result<String, String> {
        let iterations = self
            .iterations
            .iter()
            .map(|iteration| {
                let hits = iteration
                    .hits
                    .iter()
                    .map(|hit| {
                        let hsps = hit
                            .hsps
                            .iter()
                            .map(|hsp| {
                                let query_frame = json_int(hsp.query_frame.as_deref(), 1);
                                let hit_frame = json_int(hsp.hit_frame.as_deref(), 1);
                                object(vec![
                                    (
                                        "num",
                                        Json::Number(json_int(hsp.num.as_deref(), 0).to_string()),
                                    ),
                                    (
                                        "bit_score",
                                        Json::Number(python_float_repr(json_float(
                                            hsp.bit_score.as_deref(),
                                            0.0,
                                        ))),
                                    ),
                                    (
                                        "score",
                                        Json::Number(json_int(hsp.score.as_deref(), 0).to_string()),
                                    ),
                                    (
                                        "evalue",
                                        Json::Number(python_float_repr(json_float(
                                            hsp.evalue.as_deref(),
                                            0.0,
                                        ))),
                                    ),
                                    (
                                        "identity",
                                        Json::Number(
                                            json_int(hsp.identity.as_deref(), 0).to_string(),
                                        ),
                                    ),
                                    (
                                        "positive",
                                        Json::Number(
                                            json_int(hsp.positive.as_deref(), 0).to_string(),
                                        ),
                                    ),
                                    (
                                        "query_from",
                                        Json::Number(
                                            json_int(hsp.query_from.as_deref(), 0).to_string(),
                                        ),
                                    ),
                                    (
                                        "query_to",
                                        Json::Number(
                                            json_int(hsp.query_to.as_deref(), 0).to_string(),
                                        ),
                                    ),
                                    (
                                        "hit_from",
                                        Json::Number(
                                            json_int(hsp.hit_from.as_deref(), 0).to_string(),
                                        ),
                                    ),
                                    (
                                        "hit_to",
                                        Json::Number(
                                            json_int(hsp.hit_to.as_deref(), 0).to_string(),
                                        ),
                                    ),
                                    (
                                        "query_strand",
                                        Json::String(
                                            if query_frame >= 0 { "plus" } else { "minus" }
                                                .to_string(),
                                        ),
                                    ),
                                    (
                                        "hit_strand",
                                        Json::String(
                                            if hit_frame >= 0 { "plus" } else { "minus" }
                                                .to_string(),
                                        ),
                                    ),
                                    (
                                        "align_len",
                                        Json::Number(
                                            json_int(hsp.align_len.as_deref(), 0).to_string(),
                                        ),
                                    ),
                                    (
                                        "gaps",
                                        Json::Number(json_int(hsp.gaps.as_deref(), 0).to_string()),
                                    ),
                                    (
                                        "query_seq",
                                        Json::String(hsp.query_seq.clone().unwrap_or_default()),
                                    ),
                                    (
                                        "hit_seq",
                                        Json::String(hsp.hit_seq.clone().unwrap_or_default()),
                                    ),
                                    (
                                        "midline",
                                        Json::String(hsp.midline.clone().unwrap_or_default()),
                                    ),
                                ])
                            })
                            .collect();
                        object(vec![
                            (
                                "num",
                                Json::Number(json_int(hit.num.as_deref(), 0).to_string()),
                            ),
                            ("id", Json::String(hit.id.clone().unwrap_or_default())),
                            ("def", Json::String(hit.def.clone().unwrap_or_default())),
                            (
                                "accession",
                                Json::String(hit.accession.clone().unwrap_or_default()),
                            ),
                            (
                                "len",
                                Json::Number(json_int(hit.len.as_deref(), 0).to_string()),
                            ),
                            ("hsps", Json::Array(hsps)),
                        ])
                    })
                    .collect();
                object(vec![
                    (
                        "num",
                        Json::Number(json_int(iteration.num.as_deref(), 0).to_string()),
                    ),
                    (
                        "query_id",
                        Json::String(iteration.query_id.clone().unwrap_or_default()),
                    ),
                    (
                        "query_title",
                        Json::String(iteration.query_title.clone().unwrap_or_default()),
                    ),
                    (
                        "query_len",
                        Json::Number(json_int(iteration.query_len.as_deref(), 0).to_string()),
                    ),
                    ("hits", Json::Array(hits)),
                ])
            })
            .collect();
        let report = object(vec![
            (
                "program",
                Json::String(self.program.clone().unwrap_or_default()),
            ),
            ("version", Json::String(self.version.clone())),
            ("reference", Json::String(self.reference.clone())),
            (
                "search_target",
                object(vec![("db", Json::String(self.db.clone()))]),
            ),
            ("iterations", Json::Array(iterations)),
        ]);
        let payload = object(vec![(
            "BlastOutput2",
            Json::Array(vec![object(vec![("report", report)])]),
        )]);
        let mut output = String::new();
        payload.serialize(&mut output, 0);
        output.push('\n');
        Ok(output)
    }
}

fn json_int(value: Option<&str>, default: i64) -> i64 {
    value
        .and_then(|text| text.trim().parse::<i64>().ok())
        .unwrap_or(default)
}

fn json_float(value: Option<&str>, default: f64) -> f64 {
    value
        .and_then(|text| text.trim().parse::<f64>().ok())
        .unwrap_or(default)
}

pub(crate) fn python_float_repr(value: f64) -> String {
    if value.is_nan() {
        return "NaN".to_string();
    }
    if value.is_infinite() {
        return if value > 0.0 {
            "Infinity".to_string()
        } else {
            "-Infinity".to_string()
        };
    }
    let text = format!("{value:?}");
    if let Some(index) = text.find('e') {
        let (mantissa, exponent_text) = text.split_at(index);
        let exponent = exponent_text[1..].parse::<i32>().unwrap_or(0);
        return format!("{mantissa}e{exponent:+03}");
    }
    text
}

fn escape_json(text: &str) -> String {
    let mut output = String::with_capacity(text.len() + 2);
    for character in text.chars() {
        match character {
            '"' => output.push_str("\\\""),
            '\\' => output.push_str("\\\\"),
            '\u{08}' => output.push_str("\\b"),
            '\u{0C}' => output.push_str("\\f"),
            '\n' => output.push_str("\\n"),
            '\r' => output.push_str("\\r"),
            '\t' => output.push_str("\\t"),
            character if (character as u32) < 0x20 => {
                let _ = write!(output, "\\u{:04x}", character as u32);
            }
            character if (character as u32) <= 0x7E => output.push(character),
            character => {
                let code = character as u32;
                if code <= 0xFFFF {
                    let _ = write!(output, "\\u{code:04x}");
                } else {
                    let adjusted = code - 0x10000;
                    let high = 0xD800 + (adjusted >> 10);
                    let low = 0xDC00 + (adjusted & 0x3FF);
                    let _ = write!(output, "\\u{high:04x}\\u{low:04x}");
                }
            }
        }
    }
    output
}

enum Json {
    String(String),
    Number(String),
    Array(Vec<Json>),
    Object(Vec<(String, Json)>),
}

fn object(pairs: Vec<(&str, Json)>) -> Json {
    Json::Object(
        pairs
            .into_iter()
            .map(|(key, value)| (key.to_string(), value))
            .collect(),
    )
}

impl Json {
    fn serialize(&self, output: &mut String, level: usize) {
        match self {
            Json::String(value) => {
                output.push('"');
                output.push_str(&escape_json(value));
                output.push('"');
            }
            Json::Number(value) => output.push_str(value),
            Json::Array(items) => {
                if items.is_empty() {
                    output.push_str("[]");
                    return;
                }
                output.push_str("[\n");
                for (index, item) in items.iter().enumerate() {
                    output.push_str(&"  ".repeat(level + 1));
                    item.serialize(output, level + 1);
                    if index + 1 < items.len() {
                        output.push(',');
                    }
                    output.push('\n');
                }
                output.push_str(&"  ".repeat(level));
                output.push(']');
            }
            Json::Object(pairs) => {
                if pairs.is_empty() {
                    output.push_str("{}");
                    return;
                }
                output.push_str("{\n");
                for (index, (key, value)) in pairs.iter().enumerate() {
                    output.push_str(&"  ".repeat(level + 1));
                    output.push('"');
                    output.push_str(&escape_json(key));
                    output.push_str("\": ");
                    value.serialize(output, level + 1);
                    if index + 1 < pairs.len() {
                        output.push(',');
                    }
                    output.push('\n');
                }
                output.push_str(&"  ".repeat(level));
                output.push('}');
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn fixture(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/blast_query_vs_subject")
            .join(name)
    }

    #[test]
    fn table_conversion_matches_python_fixtures() {
        for label in ["dna", "prot"] {
            let xml = std::fs::read(fixture(&format!("{label}.xml"))).unwrap();
            let expected = std::fs::read_to_string(fixture(&format!("{label}.tsv"))).unwrap();
            let parsed = parse(&xml).unwrap();
            let (table, rows) = parsed.blast_table().unwrap();
            assert_eq!(table, expected, "table mismatch for {label}");
            assert!(rows > 0);
            assert_eq!(parsed.counts().0, 2);
            assert_eq!(parsed.counts().1, 2);
        }
    }

    #[test]
    fn json_conversion_matches_python_fixtures() {
        for label in ["dna", "prot"] {
            let xml = std::fs::read(fixture(&format!("{label}.xml"))).unwrap();
            let expected = std::fs::read_to_string(fixture(&format!("{label}.json"))).unwrap();
            let parsed = parse(&xml).unwrap();
            assert_eq!(
                parsed.json().unwrap(),
                expected,
                "json mismatch for {label}"
            );
        }
    }

    #[test]
    fn tb_and_summary_conversions_match_python_fixtures() {
        for label in ["dna", "prot"] {
            let xml = std::fs::read(fixture(&format!("{label}.xml"))).unwrap();
            let parsed = parse(&xml).unwrap();
            let mut logs = Vec::new();
            let (table, rows) = parsed
                .tb_table(&mut |message| logs.push(message.to_string()))
                .unwrap();
            assert_eq!(
                table,
                std::fs::read_to_string(fixture(&format!("{label}_tb.tsv"))).unwrap(),
                "tb mismatch for {label}"
            );
            assert_eq!(rows, 2);
            assert!(logs.is_empty());

            let (summary, rows) = parsed.summary_table(20).unwrap();
            assert_eq!(
                summary,
                std::fs::read_to_string(fixture(&format!("{label}_summary.tsv"))).unwrap(),
                "summary mismatch for {label}"
            );
            assert_eq!(rows, 2);
        }
    }

    #[test]
    fn tb_and_summary_edge_cases_match_python() {
        let no_hits = b"<BlastOutput><BlastOutput_program>blastn</BlastOutput_program><BlastOutput_iterations><Iteration><Iteration_query-def>q1 query one</Iteration_query-def><Iteration_query-len>10</Iteration_query-len><Iteration_hits></Iteration_hits></Iteration></BlastOutput_iterations></BlastOutput>";
        let parsed = parse(no_hits).unwrap();
        let (summary, rows) = parsed.summary_table(20).unwrap();
        assert_eq!(summary, "q1\tNo Hit Found\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n");
        assert_eq!(rows, 1);

        let missing_program = b"<BlastOutput><BlastOutput_iterations><Iteration><Iteration_query-def>q1</Iteration_query-def><Iteration_query-len>10</Iteration_query-len><Iteration_hits></Iteration_hits></Iteration></BlastOutput_iterations></BlastOutput>";
        let parsed = parse(missing_program).unwrap();
        assert_eq!(
            parsed.tb_table(&mut |_| {}).unwrap_err(),
            "Input BLAST XML file contains no header info before <Iteration> (missing <BlastOutput_program>)"
        );
        assert_eq!(
            parsed.summary_table(20).unwrap().0,
            "q1\tNo Hit Found\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n"
        );
    }

    #[test]
    fn diamond_summary_definitions_match_python() {
        let xml = b"<BlastOutput><BlastOutput_program>blastp</BlastOutput_program><BlastOutput_iterations><Iteration><Iteration_query-def>qonly</Iteration_query-def><Iteration_query-len>10</Iteration_query-len><Iteration_hits><Hit><Hit_num>1</Hit_num><Hit_id>dbonly</Hit_id><Hit_def>dbonly</Hit_def><Hit_accession>dbonly</Hit_accession><Hit_len>10</Hit_len></Hit><Hit><Hit_num>2</Hit_num><Hit_id>dbwith</Hit_id><Hit_def>dbwith description here</Hit_def><Hit_accession>dbwith</Hit_accession><Hit_len>10</Hit_len></Hit><Hit><Hit_num>3</Hit_num><Hit_id>dbmulti</Hit_id><Hit_def>dbmulti   description\tafter</Hit_def><Hit_accession>dbmulti</Hit_accession><Hit_len>10</Hit_len></Hit></Iteration_hits></Iteration></BlastOutput_iterations></BlastOutput>";
        let parsed = parse(xml).unwrap();
        assert_eq!(
            parsed.summary_table(20).unwrap().0,
            "qonly\tdescription(2)\there(1)\tdbonly\tdbwith description here\tdbmulti   description\tafter\tNA\tNA\n"
        );
        assert_eq!(
            parsed.diamond_summary_table(20).unwrap().0,
            "qonly\tdescription(2)\there(1)\t\tdescription here\t  description\tafter\tNA\tNA\n"
        );
    }

    #[test]
    fn java_formatting_and_json_floats_match_python() {
        assert_eq!(java_decimal_format(0.5, 3), "0.5");
        assert_eq!(java_decimal_format(0.12344, 3), "0.123");
        assert_eq!(java_decimal_format(0.03125, 3), "0.031");
        assert_eq!(java_decimal_format(0.03135, 3), "0.031");
        assert_eq!(java_decimal_format(100.0, 0), "100");
        assert_eq!(java_decimal_format(157.086, 0), "157");
        assert_eq!(java_decimal_format(-0.0, 0), "-0");
        assert_eq!(python_float_repr(1e-5), "1e-05");
        assert_eq!(python_float_repr(1e16), "1e+16");
        assert_eq!(python_float_repr(158.086), "158.086");
        assert_eq!(java_split_ws("q1 query one", 0)[0], "q1");
        assert_eq!(
            java_split_ws("s1 subject one", 2),
            vec!["s1".to_string(), "subject one".to_string()]
        );
        assert_eq!(java_split_ws("s1", 2), vec!["s1".to_string()]);
    }

    #[test]
    fn xml_entities_and_missing_required_fields_are_reported() {
        let xml = b"<BlastOutput><BlastOutput_program>blastn</BlastOutput_program><BlastOutput_iterations><Iteration><Iteration_query-def>q&amp;1</Iteration_query-def><Iteration_hits><Hit><Hit_id>s</Hit_id><Hit_def>x &lt; y</Hit_def><Hit_hsps><Hsp><Hsp_align-len>4</Hsp_align-len><Hsp_identity>4</Hsp_identity><Hsp_bit-score>5.0</Hsp_bit-score><Hsp_evalue>1e-5</Hsp_evalue></Hsp></Hit_hsps></Hit></Iteration_hits></Iteration></BlastOutput_iterations></BlastOutput>";
        let parsed = parse(xml).unwrap();
        let (table, _) = parsed.blast_table().unwrap();
        assert!(table.contains("q&1\ts\t100\t4"));
        assert!(table.contains("\tx\t< y\n"));

        let missing = b"<BlastOutput><BlastOutput_iterations><Iteration><Iteration_hits><Hit><Hit_def>s</Hit_def><Hit_hsps><Hsp><Hsp_align-len>4</Hsp_align-len><Hsp_identity>4</Hsp_identity><Hsp_bit-score>5.0</Hsp_bit-score></Hsp></Hit_hsps></Hit></Iteration_hits></Iteration></BlastOutput_iterations></BlastOutput>";
        let parsed = parse(missing).unwrap();
        assert_eq!(
            parsed.blast_table().unwrap_err(),
            "BLAST XML is missing <Iteration_query-def> required by the 'blast' output mode"
        );
    }
}
