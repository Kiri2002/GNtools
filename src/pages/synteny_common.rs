use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;

use gtk::cairo::Context;

use super::chromosome_common::read_text;
use super::python_numeric::parse_python_float;
use super::table_cast::py_splitlines;

#[derive(Debug, Clone)]
pub(crate) struct SimplifiedGene {
    pub(crate) chromosome: String,
    pub(crate) start: f64,
    pub(crate) end: f64,
    pub(crate) strand: String,
}

#[derive(Debug, Clone, Default)]
pub(crate) struct SimplifiedGff {
    pub(crate) genes: HashMap<String, SimplifiedGene>,
    pub(crate) order: HashMap<String, Vec<String>>,
    pub(crate) starts: HashMap<String, f64>,
    pub(crate) ends: HashMap<String, f64>,
}

#[derive(Debug, Clone)]
pub(crate) struct GenomeLayout {
    pub(crate) name: String,
    pub(crate) chromosomes: Vec<String>,
    pub(crate) color: Option<String>,
    pub(crate) reversed: HashSet<String>,
}

fn split_columns(line: &str) -> Vec<&str> {
    let columns: Vec<&str> = line.split('\t').collect();
    if columns.len() >= 4 {
        columns
    } else {
        line.split_whitespace().collect()
    }
}

pub(crate) fn read_simplified_gff(path: &Path) -> Result<SimplifiedGff, String> {
    if !path.is_file() {
        return Err(format!("Simplified GFF not found: {}", path.display()));
    }
    let content = read_text(path)?;
    let mut gff = SimplifiedGff::default();
    for line in py_splitlines(&content) {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns = split_columns(&line);
        if columns.len() < 4 {
            continue;
        }
        let (Some(start), Some(end)) = (
            parse_python_float(columns[2]),
            parse_python_float(columns[3]),
        ) else {
            continue;
        };
        let (start, end) = if end < start {
            (end, start)
        } else {
            (start, end)
        };
        let chromosome = columns[0].to_string();
        let name = columns[1].to_string();
        let strand = columns
            .get(4)
            .map(|value| (*value).to_string())
            .unwrap_or_else(|| "+".to_string());
        gff.order
            .entry(chromosome.clone())
            .or_default()
            .push(name.clone());
        gff.starts
            .entry(chromosome.clone())
            .and_modify(|value| *value = value.min(start))
            .or_insert(start);
        gff.ends
            .entry(chromosome.clone())
            .and_modify(|value| *value = value.max(end))
            .or_insert(end);
        gff.genes.insert(
            name.clone(),
            SimplifiedGene {
                chromosome,
                start,
                end,
                strand,
            },
        );
    }
    if gff.genes.is_empty() {
        return Err("The simplified GFF has no usable gene rows.".to_string());
    }
    for names in gff.order.values_mut() {
        names.sort_by(|left, right| {
            let left_start = gff.genes.get(left).map(|gene| gene.start).unwrap_or(0.0);
            let right_start = gff.genes.get(right).map(|gene| gene.start).unwrap_or(0.0);
            left_start.total_cmp(&right_start)
        });
    }
    Ok(gff)
}

pub(crate) fn read_file_list(list_path: &str, text: &str) -> Result<Vec<String>, String> {
    let raw = if list_path.is_empty() {
        text.to_string()
    } else {
        if !Path::new(list_path).is_file() {
            return Err(format!("File list not found: {list_path}"));
        }
        read_text(Path::new(list_path))?
    };
    Ok(py_splitlines(&raw)
        .into_iter()
        .map(|line| line.trim().to_string())
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .collect())
}

pub(crate) fn read_gene_list(text: &str) -> Vec<String> {
    py_splitlines(text)
        .into_iter()
        .map(|line| line.trim().to_string())
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .collect()
}

pub(crate) fn read_gene_pairs_optional(path: &str) -> Result<Vec<(String, String)>, String> {
    if path.is_empty() {
        return Ok(Vec::new());
    }
    if !Path::new(path).is_file() {
        return Err(format!("Gene pair file not found: {path}"));
    }
    let content = read_text(Path::new(path))?;
    let mut pairs = Vec::new();
    for line in py_splitlines(&content) {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        let columns = if columns.len() >= 2 {
            columns
        } else {
            line.split_whitespace().collect()
        };
        if columns.len() >= 2 {
            pairs.push((columns[0].to_string(), columns[1].to_string()));
        }
    }
    Ok(pairs)
}

pub(crate) fn read_collinear_pairs(path: &Path) -> Result<Vec<(String, String)>, String> {
    if !path.is_file() {
        return Err(format!("Collinearity file not found: {}", path.display()));
    }
    let content = read_text(path)?;
    let mut pairs = Vec::new();
    for line in py_splitlines(&content) {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        if line.contains('\t') {
            let columns: Vec<String> = line
                .split('\t')
                .map(|value| value.trim().to_string())
                .collect();
            if columns.len() >= 3 {
                pairs.push((columns[1].clone(), columns[2].clone()));
            }
        } else {
            let columns: Vec<&str> = line.split_whitespace().collect();
            if columns.len() >= 4 {
                pairs.push((columns[2].to_string(), columns[3].to_string()));
            }
        }
    }
    Ok(pairs)
}

pub(crate) fn read_collinear_blocks(
    path: &Path,
) -> Result<BTreeMap<i64, Vec<(String, String)>>, String> {
    if !path.is_file() {
        return Err(format!("Collinearity file not found: {}", path.display()));
    }
    let content = read_text(path)?;
    let mut blocks: BTreeMap<i64, Vec<(String, String)>> = BTreeMap::new();
    for line in py_splitlines(&content) {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let (prefix, first, second) = if line.contains('\t') {
            let columns: Vec<&str> = line.split('\t').map(str::trim).collect();
            if columns.len() < 3 {
                continue;
            }
            (columns[0], columns[1], columns[2])
        } else {
            let columns: Vec<&str> = line.split_whitespace().collect();
            if columns.len() < 4 || !columns[1].contains(':') {
                continue;
            }
            (columns[1], columns[2], columns[3])
        };
        let Some(block) = prefix
            .split('-')
            .next()
            .and_then(|value| value.parse::<i64>().ok())
        else {
            continue;
        };
        blocks
            .entry(block)
            .or_default()
            .push((first.to_string(), second.to_string()));
    }
    Ok(blocks)
}

pub(crate) fn read_layout(path: &Path) -> Result<Vec<GenomeLayout>, String> {
    if !path.is_file() {
        return Err(format!("Chromosome layout not found: {}", path.display()));
    }
    let content = read_text(path)?;
    let mut genomes = Vec::new();
    for line in py_splitlines(&content) {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let Some((name, rest)) = line.split_once(':') else {
            continue;
        };
        let name = name.trim().to_string();
        let mut rest: Vec<String> = rest
            .split_whitespace()
            .map(|value| value.to_string())
            .collect();
        let mut color = None;
        if rest
            .first()
            .is_some_and(|value| value.chars().filter(|character| *character == ',').count() == 2)
        {
            color = rest.first().cloned();
            rest.remove(0);
        }
        let mut chromosomes = Vec::new();
        let mut reversed = HashSet::new();
        for chromosome in rest {
            if let Some(stripped) = chromosome.strip_prefix('-') {
                chromosomes.push(stripped.to_string());
                reversed.insert(stripped.to_string());
            } else {
                chromosomes.push(chromosome);
            }
        }
        if !chromosomes.is_empty() {
            genomes.push(GenomeLayout {
                name,
                chromosomes,
                color,
                reversed,
            });
        }
    }
    if genomes.is_empty() {
        return Err("No genome layout lines were found.".to_string());
    }
    Ok(genomes)
}

pub(crate) fn arc3_control(start: (f64, f64), end: (f64, f64), rad: f64) -> (f64, f64) {
    let midpoint = ((start.0 + end.0) / 2.0, (start.1 + end.1) / 2.0);
    let dx = end.0 - start.0;
    let dy = end.1 - start.1;
    (midpoint.0 + rad * dy, midpoint.1 - rad * dx)
}

pub(crate) fn draw_arc3(
    context: &Context,
    start: (f64, f64),
    end: (f64, f64),
    rad: f64,
    color: (f64, f64, f64),
    alpha: f64,
    width: f64,
) {
    let control = arc3_control(start, end, rad);
    context.set_source_rgba(color.0, color.1, color.2, alpha);
    context.set_line_width(width);
    context.move_to(start.0, start.1);
    context.curve_to(
        start.0 + (control.0 - start.0) * 2.0 / 3.0,
        start.1 + (control.1 - start.1) * 2.0 / 3.0,
        end.0 + (control.0 - end.0) * 2.0 / 3.0,
        end.1 + (control.1 - end.1) * 2.0 / 3.0,
        end.0,
        end.1,
    );
    let _ = context.stroke();
}

pub(crate) fn draw_arrowhead(context: &Context, from: (f64, f64), tip: (f64, f64), size: f64) {
    let angle = (tip.1 - from.1).atan2(tip.0 - from.0);
    let left = (
        tip.0 - size * (angle - 0.4).cos(),
        tip.1 - size * (angle - 0.4).sin(),
    );
    let right = (
        tip.0 - size * (angle + 0.4).cos(),
        tip.1 - size * (angle + 0.4).sin(),
    );
    context.move_to(tip.0, tip.1);
    context.line_to(left.0, left.1);
    context.line_to(right.0, right.1);
    context.close_path();
    let _ = context.fill();
}

pub(crate) fn csv_rgb(text: &str) -> Option<(f64, f64, f64)> {
    let parts: Vec<&str> = text.split(',').collect();
    if parts.len() != 3 {
        return None;
    }
    let mut values = [0.0; 3];
    for (index, part) in parts.iter().enumerate() {
        values[index] = part.trim().parse::<f64>().ok()? / 255.0;
    }
    Some((values[0], values[1], values[2]))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> std::path::PathBuf {
        std::env::temp_dir().join(format!(
            "gntools-rs-synteny-common-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        ))
    }

    #[test]
    fn parses_simplified_gff_i_and_orders_genes() {
        let work = temp_path("gff");
        fs::create_dir_all(&work).unwrap();
        let gff = work.join("genes.gff");
        fs::write(
            &gff,
            "# comment\nchr1\tGeneB\t200\t300\t-\tDisplayB\nchr1\tGeneA\t50\t100\t+\nchr2\tGeneC\t10\t20\n",
        )
        .unwrap();
        let parsed = read_simplified_gff(&gff).unwrap();
        assert_eq!(parsed.genes.len(), 3);
        assert_eq!(
            parsed.order["chr1"],
            vec!["GeneA".to_string(), "GeneB".to_string()]
        );
        assert_eq!(parsed.genes["GeneB"].strand, "-");
        assert_eq!(parsed.starts["chr1"], 50.0);
        assert_eq!(parsed.ends["chr1"], 300.0);
        assert_eq!(
            read_simplified_gff(&work.join("missing.gff")).unwrap_err(),
            format!(
                "Simplified GFF not found: {}",
                work.join("missing.gff").display()
            )
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn parses_pairs_blocks_layouts_and_lists() {
        let work = temp_path("pairs");
        fs::create_dir_all(&work).unwrap();
        let pairs = work.join("pairs.txt");
        fs::write(&pairs, "g1\tg2\n# c\ng3 g4\n").unwrap();
        assert_eq!(
            read_gene_pairs_optional(&pairs.to_string_lossy()).unwrap(),
            vec![
                ("g1".to_string(), "g2".to_string()),
                ("g3".to_string(), "g4".to_string())
            ]
        );
        let collinear = work.join("collinear.txt");
        fs::write(&collinear, "0-0\tg1\tg2\n0-1\tg3\tg4\n1-0\tg5\tg6\n").unwrap();
        let blocks = read_collinear_blocks(&collinear).unwrap();
        assert_eq!(blocks[&0].len(), 2);
        assert_eq!(blocks[&1], vec![("g5".to_string(), "g6".to_string())]);
        let layout = work.join("layout.txt");
        fs::write(&layout, "GenomeA: 255,0,0 chr1 -chr2\nGenomeB: chr3\n").unwrap();
        let genomes = read_layout(&layout).unwrap();
        assert_eq!(genomes[0].name, "GenomeA");
        assert_eq!(genomes[0].chromosomes, vec!["chr1", "chr2"]);
        assert_eq!(genomes[0].color.as_deref(), Some("255,0,0"));
        assert!(genomes[0].reversed.contains("chr2"));
        let list = work.join("list.txt");
        fs::write(&list, "a\n# x\nb\n").unwrap();
        assert_eq!(
            read_file_list(&list.to_string_lossy(), "").unwrap(),
            vec!["a".to_string(), "b".to_string()]
        );
        let _ = fs::remove_dir_all(work);
    }
}
