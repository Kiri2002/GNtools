use std::fmt::Write as _;

const BLAST_HEADER: &str = "QueryID\tSubjectID\tIdentity\tAlignmentLen\tMismatch\tGapOpen\tQueryStart\tQueryEnd\tSubjectStart\tSubjectEnd\tE-value\tBitScore\tSubjectDefID\tSubjectDef";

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
    program: String,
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
        program: child_text(&root, "BlastOutput_program").unwrap_or_default(),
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

fn required<'a>(value: &'a Option<String>, field: &str) -> Result<&'a str, String> {
    value.as_deref().ok_or_else(|| {
        format!("BLAST XML is missing <{field}> required by the 'blast' output mode")
    })
}

impl BlastXml {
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
            let query_def = required(&iteration.query_title, "Iteration_query-def")?;
            let query_id = java_split_ws(query_def, 0)
                .into_iter()
                .next()
                .unwrap_or_default();
            for hit in &iteration.hits {
                let subject_id = hit.id.clone().unwrap_or_else(|| "null".to_string());
                let hit_def = required(&hit.def, "Hit_def")?;
                let hit_def_parts = java_split_ws(hit_def, 2);
                let hit_def_id = hit_def_parts.first().cloned().unwrap_or_default();
                let hit_def_text = if hit_def_parts.len() == 2 {
                    hit_def_parts[1].clone()
                } else {
                    "-".to_string()
                };
                for hsp in &hit.hsps {
                    let align_len_text = required(&hsp.align_len, "Hsp_align-len")?;
                    let identity_text = required(&hsp.identity, "Hsp_identity")?;
                    let bit_score_text = required(&hsp.bit_score, "Hsp_bit-score")?;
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
            ("program", Json::String(self.program.clone())),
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

fn python_float_repr(value: f64) -> String {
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
