use std::collections::HashMap;
use std::path::Path;

use super::gxf_io::{GxfRecord, GxfType, detect_gxf_type, parse_gxf_records, read_gxf_text};
use super::python_numeric::parse_python_float;

#[derive(Debug, Clone, PartialEq)]
pub(crate) struct GeneModel {
    pub(crate) id: String,
    pub(crate) gene: String,
    pub(crate) chr: String,
    pub(crate) strand: String,
    pub(crate) start: i64,
    pub(crate) end: i64,
    pub(crate) exons: Vec<(i64, i64)>,
}

fn attribute<'a>(record: &'a GxfRecord, keys: &[&str]) -> &'a str {
    for key in keys {
        if let Some((_, values)) = record
            .attributes
            .iter()
            .find(|(attribute_key, _)| attribute_key == key)
        {
            if let Some(value) = values.first() {
                return value;
            }
        }
    }
    ""
}

fn coordinate(value: &str) -> Result<i64, String> {
    parse_python_float(value)
        .map(|value| value as i64)
        .ok_or_else(|| format!("Could not parse coordinate: {value}"))
}

pub(crate) fn load_models(path: &Path) -> Result<Vec<GeneModel>, String> {
    let text = read_gxf_text(path)?;
    let gxf_type = detect_gxf_type(&text).unwrap_or(GxfType::Gtf);
    let records = parse_gxf_records(&text, gxf_type)?;
    let mut models: Vec<GeneModel> = Vec::new();
    let mut indices: HashMap<String, usize> = HashMap::new();
    for record in records {
        let feature = record.feature.to_lowercase();
        if feature == "mrna" || feature == "transcript" {
            let transcript_id = attribute(&record, &["ID", "transcript_id", "Name"]);
            if transcript_id.is_empty() {
                continue;
            }
            if !indices.contains_key(transcript_id) {
                let gene = attribute(&record, &["Parent", "gene_id", "gene"]);
                let start = coordinate(&record.start)?;
                let end = coordinate(&record.end)?;
                let gene = if gene.is_empty() {
                    transcript_id.to_string()
                } else {
                    gene.to_string()
                };
                indices.insert(transcript_id.to_string(), models.len());
                models.push(GeneModel {
                    id: transcript_id.to_string(),
                    gene,
                    chr: record.chr.clone(),
                    strand: record.strand.clone(),
                    start,
                    end,
                    exons: Vec::new(),
                });
            }
            continue;
        }
        if feature != "exon" && feature != "cds" {
            continue;
        }
        let transcript_id = attribute(&record, &["transcript_id", "Parent"]);
        if transcript_id.is_empty() {
            continue;
        }
        let start = coordinate(&record.start)?;
        let end = coordinate(&record.end)?;
        if !indices.contains_key(transcript_id) {
            let gene = attribute(&record, &["gene_id", "gene"]);
            let gene = if gene.is_empty() {
                transcript_id.to_string()
            } else {
                gene.to_string()
            };
            indices.insert(transcript_id.to_string(), models.len());
            models.push(GeneModel {
                id: transcript_id.to_string(),
                gene,
                chr: record.chr.clone(),
                strand: record.strand.clone(),
                start,
                end,
                exons: Vec::new(),
            });
        }
        if let Some(&index) = indices.get(transcript_id) {
            let model = &mut models[index];
            model.start = model.start.min(start);
            model.end = model.end.max(end);
            if feature == "exon" {
                model.exons.push((start, end));
            }
            if (record.strand == "+" || record.strand == "-") && model.strand.is_empty() {
                model.strand = record.strand.clone();
            }
        }
    }
    if models.is_empty() {
        return Err("No genes or transcripts found in the annotation.".to_string());
    }
    for model in &mut models {
        if model.exons.is_empty() {
            model.exons.push((model.start, model.end));
        }
        model.exons.sort();
    }
    Ok(models)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-gene-structure-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn loads_gff3_and_gtf_transcript_models() {
        let work = temp_dir("models");
        let gff3 = work.join("annotation.gff3");
        fs::write(
            &gff3,
            concat!(
                "##gff-version 3\n",
                "chr1\t.\tgene\t100\t500\t.\t+\t.\tID=gene1\n",
                "chr1\t.\tmRNA\t100\t500\t.\t+\t.\tID=tx1;Parent=gene1\n",
                "chr1\t.\texon\t300\t500\t.\t+\t.\tParent=tx1\n",
                "chr1\t.\texon\t100\t200\t.\t+\t.\tParent=tx1\n",
                "chr1\t.\tCDS\t150\t180\t.\t+\t0\tParent=tx1\n",
            ),
        )
        .unwrap();
        let models = load_models(&gff3).unwrap();
        assert_eq!(models.len(), 1);
        let model = &models[0];
        assert_eq!(model.id, "tx1");
        assert_eq!(model.gene, "gene1");
        assert_eq!(model.chr, "chr1");
        assert_eq!(model.strand, "+");
        assert_eq!((model.start, model.end), (100, 500));
        assert_eq!(model.exons, vec![(100, 200), (300, 500)]);

        let gtf = work.join("annotation.gtf");
        fs::write(
            &gtf,
            concat!(
                "chr2\t.\ttranscript\t200\t600\t.\t-\t.\tgene_id \"g2\"; transcript_id \"t2\";\n",
                "chr2\t.\texon\t400\t600\t.\t-\t.\tgene_id \"g2\"; transcript_id \"t2\";\n",
                "chr2\t.\texon\t200\t300\t.\t-\t.\tgene_id \"g2\"; transcript_id \"t2\";\n",
                "chr2\t.\tCDS\t50\t90\t.\t-\t0\tgene_id \"g2\"; transcript_id \"t2\";\n",
            ),
        )
        .unwrap();
        let models = load_models(&gtf).unwrap();
        assert_eq!(models.len(), 1);
        let model = &models[0];
        assert_eq!(model.id, "t2");
        assert_eq!(model.gene, "g2");
        assert_eq!(model.strand, "-");
        assert_eq!((model.start, model.end), (50, 600));
        assert_eq!(model.exons, vec![(200, 300), (400, 600)]);

        let cds_only = work.join("cds.gff3");
        fs::write(&cds_only, "chr3\t.\tCDS\t10\t20\t.\t+\t0\tParent=tx3\n").unwrap();
        let models = load_models(&cds_only).unwrap();
        assert_eq!(models[0].exons, vec![(10, 20)]);
        let empty = work.join("empty.gff3");
        fs::write(&empty, "##gff-version 3\n").unwrap();
        assert_eq!(
            load_models(&empty).unwrap_err(),
            "No genes or transcripts found in the annotation."
        );
        let _ = fs::remove_dir_all(work);
    }
}
