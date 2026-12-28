use std::fs;
use std::path::Path;

use roxmltree::{Document, Node};

use super::python_numeric::{parse_python_float, parse_python_int_i64};

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct MastHit {
    pub(crate) index: String,
    pub(crate) start: i64,
    pub(crate) length: usize,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct MastSequence {
    pub(crate) name: String,
    pub(crate) length: i64,
    pub(crate) hits: Vec<MastHit>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct MastDocument {
    pub(crate) root_tag: String,
    pub(crate) sequences: Vec<MastSequence>,
    pub(crate) motif_count: usize,
}

fn direct_child<'a, 'input>(node: Node<'a, 'input>, name: &str) -> Option<Node<'a, 'input>> {
    node.children()
        .find(|child| child.is_element() && child.tag_name().name() == name)
}

pub(crate) fn parse_mast_document(path: &Path) -> Result<MastDocument, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let document = Document::parse(&text).map_err(|error| format!("Invalid XML: {error}"))?;
    let root = document.root_element();
    let root_tag = root.tag_name().name().to_string();
    let sequences_node = direct_child(root, "sequences")
        .ok_or_else(|| "No <sequences> section found in the MAST XML.".to_string())?;
    let mut sequences = Vec::new();
    for sequence in sequences_node
        .children()
        .filter(|child| child.is_element() && child.tag_name().name() == "sequence")
    {
        let name = sequence.attribute("name").unwrap_or("").to_string();
        let length = sequence
            .attribute("length")
            .and_then(parse_python_int_i64)
            .unwrap_or(0);
        let mut hits = Vec::new();
        for segment in sequence
            .children()
            .filter(|child| child.is_element() && child.tag_name().name() == "seg")
        {
            for hit in segment
                .children()
                .filter(|child| child.is_element() && child.tag_name().name() == "hit")
            {
                let (Some(position), Some(index)) = (hit.attribute("pos"), hit.attribute("idx"))
                else {
                    continue;
                };
                let Some(start) = parse_python_int_i64(position) else {
                    continue;
                };
                hits.push(MastHit {
                    index: index.to_string(),
                    start,
                    length: hit.attribute("match").unwrap_or("").chars().count(),
                });
            }
        }
        sequences.push(MastSequence { name, length, hits });
    }
    let mut motif_count = 0;
    if let Some(motifs_node) = direct_child(root, "motifs") {
        for motif in motifs_node.children().filter(|child| child.is_element()) {
            let length_ok =
                parse_python_int_i64(motif.attribute("length").unwrap_or("0")).is_some();
            let nsites_ok =
                parse_python_int_i64(motif.attribute("nsites").unwrap_or("0")).is_some();
            let evalue_ok = parse_python_float(motif.attribute("evalue").unwrap_or("0")).is_some();
            if length_ok && nsites_ok && evalue_ok {
                motif_count += 1;
            }
        }
    }
    Ok(MastDocument {
        root_tag,
        sequences,
        motif_count,
    })
}
