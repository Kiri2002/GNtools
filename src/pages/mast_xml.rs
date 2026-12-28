use std::collections::HashMap;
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

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct MotifHit {
    pub(crate) start: i64,
    pub(crate) length: i64,
    pub(crate) index: i64,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct MotifSequence {
    pub(crate) name: String,
    pub(crate) length: i64,
    pub(crate) hits: Vec<MotifHit>,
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

pub(crate) fn parse_motif_hits(
    path: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<(Vec<MotifSequence>, i64), String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let document = Document::parse(&text).map_err(|error| error.to_string())?;
    let root = document.root_element();
    let root_tag = root.tag_name().name();
    let mut sequences = Vec::new();
    let mut max_motif = 0i64;
    match root_tag {
        "MAST" => {
            let sequences_node = direct_child(root, "sequences")
                .ok_or_else(|| "No <sequences> section in the MAST XML.".to_string())?;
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
                        let Some(start) = hit.attribute("pos").and_then(parse_python_int_i64)
                        else {
                            continue;
                        };
                        let Some(index) = hit.attribute("idx").and_then(parse_python_int_i64)
                        else {
                            continue;
                        };
                        hits.push(MotifHit {
                            start,
                            length: hit.attribute("match").unwrap_or("").chars().count() as i64,
                            index,
                        });
                        max_motif = max_motif.max(index);
                    }
                }
                sequences.push(MotifSequence { name, length, hits });
            }
        }
        "MEME" => {
            let mut lengths: HashMap<Option<String>, i64> = HashMap::new();
            let mut names: HashMap<Option<String>, String> = HashMap::new();
            if let Some(training) = direct_child(root, "training_set") {
                for sequence in training
                    .children()
                    .filter(|child| child.is_element() && child.tag_name().name() == "sequence")
                {
                    let id = sequence.attribute("id").map(str::to_string);
                    let name = sequence.attribute("name").unwrap_or("").to_string();
                    let length = sequence
                        .attribute("length")
                        .and_then(parse_python_int_i64)
                        .unwrap_or(0);
                    lengths.insert(id.clone(), length);
                    names.insert(id, name);
                }
            }
            let mut widths: HashMap<Option<String>, i64> = HashMap::new();
            if let Some(motifs) = direct_child(root, "motifs") {
                for motif in motifs.children().filter(|child| child.is_element()) {
                    let id = motif.attribute("id").map(str::to_string);
                    let width = motif
                        .attribute("width")
                        .and_then(parse_python_int_i64)
                        .unwrap_or(0);
                    widths.insert(id, width);
                }
            }
            let summary = direct_child(root, "scanned_sites_summary")
                .ok_or_else(|| "No <scanned_sites_summary> section in the MEME XML.".to_string())?;
            for sequence in summary.children().filter(|child| {
                child.is_element() && child.tag_name().name() == "scanned_site_sequence"
            }) {
                let sequence_id = sequence.attribute("sequence_id").map(str::to_string);
                let mut hits = Vec::new();
                for site in sequence
                    .children()
                    .filter(|child| child.is_element() && child.tag_name().name() == "scanned_site")
                {
                    let motif_id = site.attribute("motif_id").unwrap_or("").to_string();
                    let Some(position) = site.attribute("position").and_then(parse_python_int_i64)
                    else {
                        continue;
                    };
                    let pvalue_text = site.attribute("pvalue").unwrap_or("1");
                    let Some(pvalue) = parse_python_float(pvalue_text) else {
                        continue;
                    };
                    if pvalue > 1.0e-5 {
                        continue;
                    }
                    let digits: String = motif_id
                        .chars()
                        .filter(|character| character.is_ascii_digit())
                        .collect();
                    let index = if digits.is_empty() {
                        0
                    } else {
                        parse_python_int_i64(&digits).unwrap_or(0) - 1
                    };
                    let length = widths.get(&Some(motif_id.clone())).copied().unwrap_or(0);
                    hits.push(MotifHit {
                        start: position,
                        length,
                        index,
                    });
                    max_motif = max_motif.max(index);
                }
                let name = names
                    .get(&sequence_id)
                    .cloned()
                    .unwrap_or_else(|| sequence_id.clone().unwrap_or_default());
                let length = lengths.get(&sequence_id).copied().unwrap_or(0);
                sequences.push(MotifSequence { name, length, hits });
            }
        }
        _ => {
            return Err(format!(
                "Unsupported root element <{root_tag}> (expected MAST or MEME)."
            ));
        }
    }
    if sequences.is_empty() {
        return Err("No sequences with motif hits were found.".to_string());
    }
    log(&format!(
        "[MotifPattern] {} sequence(s), {} motif(s)",
        sequences.len(),
        max_motif + 1
    ));
    Ok((sequences, max_motif))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-motif-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    #[test]
    fn parses_mast_and_meme_motif_hits() {
        let work = temp_path("parse");
        fs::create_dir_all(&work).unwrap();
        let mast = work.join("mast.xml");
        fs::write(
            &mast,
            concat!(
                "<MAST version=\"5\"><sequences>",
                "<sequence name=\"SeqA\" length=\"120\"><seg>",
                "<hit pos=\"10\" idx=\"1\" match=\"ACGT\"/>",
                "<hit pos=\"bad\" idx=\"2\" match=\"AA\"/>",
                "<hit pos=\"30\" idx=\"0\" match=\"AC\"/>",
                "</seg></sequence>",
                "<sequence name=\"SeqB\" length=\"not-a-number\"></sequence>",
                "</sequences></MAST>"
            ),
        )
        .unwrap();
        let mut logs = Vec::new();
        let (sequences, max_motif) =
            parse_motif_hits(&mast, &mut |message| logs.push(message.to_string())).unwrap();
        assert_eq!(sequences.len(), 2);
        assert_eq!(sequences[0].name, "SeqA");
        assert_eq!(sequences[0].length, 120);
        assert_eq!(
            sequences[0].hits,
            vec![
                MotifHit {
                    start: 10,
                    length: 4,
                    index: 1
                },
                MotifHit {
                    start: 30,
                    length: 2,
                    index: 0
                },
            ]
        );
        assert_eq!(sequences[1].name, "SeqB");
        assert_eq!(sequences[1].length, 0);
        assert_eq!(max_motif, 1);
        assert_eq!(logs, vec!["[MotifPattern] 2 sequence(s), 2 motif(s)"]);

        let meme = work.join("meme.xml");
        fs::write(
            &meme,
            concat!(
                "<MEME version=\"5\"><training_set>",
                "<sequence id=\"s1\" name=\"SeqA\" length=\"100\"/>",
                "<sequence id=\"s2\" name=\"SeqB\" length=\"oops\"/>",
                "</training_set><motifs>",
                "<motif id=\"MEME-1\" width=\"5\"/>",
                "<motif id=\"MEME-2\" width=\"0\"/>",
                "</motifs><scanned_sites_summary>",
                "<scanned_site_sequence sequence_id=\"s1\">",
                "<scanned_site motif_id=\"MEME-1\" position=\"10\" pvalue=\"1e-7\"/>",
                "<scanned_site motif_id=\"MEME-2\" position=\"20\" pvalue=\"1e-4\"/>",
                "<scanned_site motif_id=\"MEME-2\" position=\"bad\" pvalue=\"0\"/>",
                "<scanned_site motif_id=\"MEME-2\" position=\"20\" pvalue=\"bad\"/>",
                "</scanned_site_sequence>",
                "<scanned_site_sequence sequence_id=\"s2\">",
                "<scanned_site motif_id=\"MEME-2\" position=\"7\" pvalue=\"0\"/>",
                "</scanned_site_sequence>",
                "<scanned_site_sequence sequence_id=\"unknown\">",
                "<scanned_site motif_id=\"no-digits\" position=\"1\" pvalue=\"1e-9\"/>",
                "</scanned_site_sequence>",
                "</scanned_sites_summary></MEME>"
            ),
        )
        .unwrap();
        logs.clear();
        let (sequences, max_motif) =
            parse_motif_hits(&meme, &mut |message| logs.push(message.to_string())).unwrap();
        assert_eq!(sequences.len(), 3);
        assert_eq!(sequences[0].name, "SeqA");
        assert_eq!(sequences[0].length, 100);
        assert_eq!(
            sequences[0].hits,
            vec![MotifHit {
                start: 10,
                length: 5,
                index: 0
            }]
        );
        assert_eq!(sequences[1].name, "SeqB");
        assert_eq!(sequences[1].length, 0);
        assert_eq!(
            sequences[1].hits,
            vec![MotifHit {
                start: 7,
                length: 0,
                index: 1
            }]
        );
        assert_eq!(sequences[2].name, "unknown");
        assert_eq!(sequences[2].length, 0);
        assert_eq!(
            sequences[2].hits,
            vec![MotifHit {
                start: 1,
                length: 0,
                index: 0
            }]
        );
        assert_eq!(max_motif, 1);
        assert_eq!(logs, vec!["[MotifPattern] 3 sequence(s), 2 motif(s)"]);
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn reports_motif_xml_errors() {
        let work = temp_path("errors");
        fs::create_dir_all(&work).unwrap();
        let mut log = |_message: &str| {};
        let unsupported = work.join("other.xml");
        fs::write(&unsupported, "<OTHER></OTHER>").unwrap();
        assert_eq!(
            parse_motif_hits(&unsupported, &mut log).unwrap_err(),
            "Unsupported root element <OTHER> (expected MAST or MEME)."
        );
        let no_sequences = work.join("no-sequences.xml");
        fs::write(&no_sequences, "<MAST></MAST>").unwrap();
        assert_eq!(
            parse_motif_hits(&no_sequences, &mut log).unwrap_err(),
            "No <sequences> section in the MAST XML."
        );
        let no_summary = work.join("no-summary.xml");
        fs::write(&no_summary, "<MEME><training_set></training_set></MEME>").unwrap();
        assert_eq!(
            parse_motif_hits(&no_summary, &mut log).unwrap_err(),
            "No <scanned_sites_summary> section in the MEME XML."
        );
        let empty = work.join("empty.xml");
        fs::write(&empty, "<MAST><sequences></sequences></MAST>").unwrap();
        assert_eq!(
            parse_motif_hits(&empty, &mut log).unwrap_err(),
            "No sequences with motif hits were found."
        );
        let _ = fs::remove_dir_all(work);
    }
}
