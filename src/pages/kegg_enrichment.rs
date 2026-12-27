use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::hypergeom::{padjust, tbttools_hypergeom_pvalue};
use super::ncbi_utils::home_dir;
use super::table_cast::py_splitlines;
use super::tau_calc::java_double_to_string;
use super::web_utils::http_get_text;

const PREFIX: &str = "[KEGGEnrich]";
const KEGG_BASE: &str = "https://rest.kegg.jp";
const KEGG_USER_AGENT: &str = "GNtools/0.1 (KEGG enrichment)";
const KEGG_CURL_ENV: &str = "GNTOOLS_KEGG_CURL";

#[derive(Clone, Debug)]
pub(crate) struct KeggEnrichmentStats {
    pub(crate) out_path: String,
    pub(crate) pathways: usize,
    pub(crate) selection: usize,
    pub(crate) background: usize,
    pub(crate) organism: String,
}

#[derive(Clone, Debug, Default)]
pub(crate) struct KeggAnnotationData {
    pub(crate) gene2pathways: HashMap<String, HashSet<String>>,
    pub(crate) pathway2genes: HashMap<String, HashSet<String>>,
    pub(crate) names: HashMap<String, String>,
}

struct KeggRow {
    pathway: String,
    name: String,
    hits: usize,
    pathway_size: usize,
    selection_size: usize,
    background_size: usize,
    p_value: f64,
    padjust: f64,
    genes: Vec<String>,
}

fn percent_encode(value: &str) -> String {
    let mut encoded = String::new();
    for byte in value.as_bytes() {
        if byte.is_ascii_alphanumeric() || matches!(*byte, b'-' | b'_' | b'.' | b'~') {
            encoded.push(*byte as char);
        } else {
            encoded.push_str(&format!("%{byte:02X}"));
        }
    }
    encoded
}

fn parse_links(
    links: &str,
) -> (
    HashMap<String, HashSet<String>>,
    HashMap<String, HashSet<String>>,
) {
    let mut gene2pathways: HashMap<String, HashSet<String>> = HashMap::new();
    let mut pathway2genes: HashMap<String, HashSet<String>> = HashMap::new();
    for line in links.lines() {
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 2 {
            continue;
        }
        let mut gene = columns[0].trim();
        let mut pathway = columns[1].trim();
        if gene.is_empty() || pathway.is_empty() {
            continue;
        }
        if let Some(stripped) = pathway.strip_prefix("path:") {
            pathway = stripped;
        }
        gene = gene.trim();
        gene2pathways
            .entry(gene.to_string())
            .or_default()
            .insert(pathway.to_string());
        pathway2genes
            .entry(pathway.to_string())
            .or_default()
            .insert(gene.to_string());
    }
    (gene2pathways, pathway2genes)
}

fn parse_listing(listing: &str) -> HashMap<String, String> {
    let mut names = HashMap::new();
    for line in listing.lines() {
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 2 {
            continue;
        }
        let pathway = columns[0]
            .trim()
            .strip_prefix("path:")
            .unwrap_or_else(|| columns[0].trim());
        names.insert(pathway.to_string(), columns[1].trim().to_string());
    }
    names
}

pub(crate) fn fetch_kegg_annotations_with<F>(
    organism: &str,
    fetch: &mut F,
    log: &mut dyn FnMut(&str),
) -> Result<KeggAnnotationData, String>
where
    F: FnMut(&str) -> Result<String, String>,
{
    let organism = organism.trim();
    if organism.is_empty() {
        return Err("A KEGG organism code is required (for example ath).".to_string());
    }
    log(&format!(
        "{PREFIX} Fetching gene-pathway links for {organism} ..."
    ));
    let encoded = percent_encode(organism);
    let links = fetch(&format!("/link/pathway/{encoded}"))?;
    let (gene2pathways, pathway2genes) = parse_links(&links);
    if gene2pathways.is_empty() {
        return Err(format!(
            "No KEGG pathway links were returned for organism '{organism}'. Check the KEGG organism code."
        ));
    }
    log(&format!(
        "{PREFIX} {} genes, {} pathways.",
        gene2pathways.len(),
        pathway2genes.len()
    ));
    let names = match fetch(&format!("/list/pathway/{encoded}")) {
        Ok(listing) => parse_listing(&listing),
        Err(error) => {
            log(&format!(
                "{PREFIX} Warning: pathway names unavailable ({error})"
            ));
            HashMap::new()
        }
    };
    Ok(KeggAnnotationData {
        gene2pathways,
        pathway2genes,
        names,
    })
}

fn fetch_kegg_path(path: &str) -> Result<String, String> {
    http_get_text(
        &format!("{KEGG_BASE}{path}"),
        120,
        KEGG_USER_AGENT,
        &[],
        None,
        KEGG_CURL_ENV,
    )
}

fn normalize_ids(ids: &[String], organism: &str) -> HashSet<String> {
    let mut normalized = HashSet::new();
    for value in ids {
        let value = value.trim();
        if value.is_empty() {
            continue;
        }
        if value.contains(':') {
            normalized.insert(value.to_string());
        } else {
            normalized.insert(format!("{organism}:{value}"));
        }
    }
    normalized
}

fn kegg_enrichment_with_data(
    organism: &str,
    selection_ids: &[String],
    background_ids: Option<&[String]>,
    out_path: Option<&Path>,
    data: &KeggAnnotationData,
    log: &mut dyn FnMut(&str),
) -> Result<KeggEnrichmentStats, String> {
    if selection_ids.is_empty() {
        return Err("The selection gene list is empty.".to_string());
    }
    let organism = organism.trim();
    let selected: HashSet<String> = normalize_ids(selection_ids, organism)
        .into_iter()
        .filter(|gene| data.gene2pathways.contains_key(gene))
        .collect();
    let background: HashSet<String> = if background_ids.is_some_and(|ids| !ids.is_empty()) {
        let normalized = normalize_ids(background_ids.unwrap_or(&[]), organism);
        let filtered: HashSet<String> = normalized
            .into_iter()
            .filter(|gene| data.gene2pathways.contains_key(gene))
            .collect();
        if filtered.is_empty() {
            return Err("No background gene is annotated in KEGG.".to_string());
        }
        filtered
    } else {
        data.gene2pathways.keys().cloned().collect()
    };
    log(&format!(
        "{PREFIX} Selection: {} annotated genes; background: {} genes.",
        selected.len(),
        background.len()
    ));
    if selected.is_empty() {
        return Err(format!(
            "None of the selected genes has a KEGG pathway annotation for {organism}."
        ));
    }
    let mut rows: Vec<KeggRow> = Vec::new();
    for (pathway, genes) in &data.pathway2genes {
        let members: Vec<&String> = genes
            .iter()
            .filter(|gene| background.contains(*gene))
            .collect();
        if members.is_empty() {
            continue;
        }
        let hits: Vec<String> = members
            .iter()
            .filter(|gene| selected.contains(**gene))
            .map(|gene| (**gene).to_string())
            .collect();
        if hits.is_empty() {
            continue;
        }
        let mut hits = hits;
        hits.sort();
        let p_value = tbttools_hypergeom_pvalue(
            hits.len() as u64,
            background.len() as u64,
            members.len() as u64,
            selected.len() as u64,
        );
        rows.push(KeggRow {
            pathway: pathway.clone(),
            name: data
                .names
                .get(pathway)
                .cloned()
                .unwrap_or_else(|| pathway.clone()),
            hits: hits.len(),
            pathway_size: members.len(),
            selection_size: selected.len(),
            background_size: background.len(),
            p_value,
            padjust: 0.0,
            genes: hits,
        });
    }
    if rows.is_empty() {
        return Err("No pathway is enriched in the selected gene set.".to_string());
    }
    rows.sort_by(|left, right| {
        left.p_value
            .partial_cmp(&right.p_value)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| left.pathway.cmp(&right.pathway))
    });
    let adjusted = padjust(&rows.iter().map(|row| row.p_value).collect::<Vec<_>>());
    for (row, padjust) in rows.iter_mut().zip(adjusted.iter()) {
        row.padjust = *padjust;
    }
    let output_path = match out_path {
        Some(path) if !path.as_os_str().is_empty() => path.to_path_buf(),
        _ => home_dir().join(format!("KEGG.{organism}.enrichment.xls")),
    };
    let file = File::create(&output_path).map_err(|error| error.to_string())?;
    let mut writer = BufWriter::new(file);
    writeln!(
        writer,
        "Pathway_ID\tPathway_Name\tHitsGenesCountsInSelectedSet\tHitsGenesInBackground\tAllGenesCountsInSelectedSet\tAllGenesCountsInBackground\tP_value\tcorrected p-value(BH method)\tGenes"
    )
    .map_err(|error| error.to_string())?;
    for row in &rows {
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            row.pathway,
            row.name,
            row.hits,
            row.pathway_size,
            row.selection_size,
            row.background_size,
            java_double_to_string(row.p_value),
            java_double_to_string(row.padjust),
            row.genes.join(",")
        )
        .map_err(|error| error.to_string())?;
    }
    writer.flush().map_err(|error| error.to_string())?;
    log(&format!(
        "{PREFIX} Wrote {} pathway(s) to {}",
        rows.len(),
        output_path.display()
    ));
    Ok(KeggEnrichmentStats {
        out_path: output_path.to_string_lossy().into_owned(),
        pathways: rows.len(),
        selection: selected.len(),
        background: background.len(),
        organism: organism.to_string(),
    })
}

pub(crate) fn kegg_enrichment(
    organism: &str,
    selection_ids: &[String],
    background_ids: Option<&[String]>,
    out_path: Option<&Path>,
    log: &mut dyn FnMut(&str),
) -> Result<KeggEnrichmentStats, String> {
    if selection_ids.is_empty() {
        return Err("The selection gene list is empty.".to_string());
    }
    let data = fetch_kegg_annotations_with(organism, &mut fetch_kegg_path, log)?;
    kegg_enrichment_with_data(
        organism,
        selection_ids,
        background_ids,
        out_path,
        &data,
        log,
    )
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("KEGG Enrichment page is missing widget #{name}"))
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

fn read_lines(view: &gtk::TextView) -> Vec<String> {
    let buffer = view.buffer();
    let text = buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string();
    py_splitlines(&text)
        .into_iter()
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .map(str::to_string)
        .collect()
}

fn preview_file(path: &str, limit: usize) -> String {
    let Ok(bytes) = fs::read(path) else {
        return String::new();
    };
    String::from_utf8_lossy(&bytes)
        .chars()
        .take(limit)
        .collect()
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let organism_entry = widget::<gtk::Entry>(builder, "organism_entry")?;
    let selection_view = widget::<gtk::TextView>(builder, "selection_textview")?;
    let background_view = widget::<gtk::TextView>(builder, "background_textview")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save KEGG Enrichment Table",
    );

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let organism = organism_entry.text().trim().to_string();
        if organism.is_empty() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: set a KEGG organism code."),
            );
            return;
        }
        let selection = read_lines(&selection_view);
        if selection.is_empty() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: the selection list is empty."),
            );
            return;
        }
        let background = read_lines(&background_view);
        let background = if background.is_empty() {
            None
        } else {
            Some(background)
        };
        let mut output = output_entry.text().trim().to_string();
        if output.is_empty() || Path::new(&output).is_dir() {
            output = home_dir()
                .join(format!("KEGG.{organism}.enrichment.xls"))
                .to_string_lossy()
                .into_owned();
        }
        append_log(
            &log_textview,
            &format!(
                "{PREFIX} Starting: {} gene(s), organism {organism} -> {output}",
                selection.len()
            ),
        );
        let organism_for_worker = organism.clone();
        let selection_for_worker = selection.clone();
        let background_for_worker = background.clone();
        let output_for_worker = PathBuf::from(&output);
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                kegg_enrichment(
                    &organism_for_worker,
                    &selection_for_worker,
                    background_for_worker.as_deref(),
                    Some(&output_for_worker),
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(
                        &log_for_done,
                        &format!("{PREFIX} Done: {} pathway(s).", stats.pathways),
                    );
                    let preview = preview_file(&stats.out_path, 200_000);
                    set_result(
                        &result_view,
                        &format!(
                            "# KEGG Enrichment Analyse\nOrganism: {}\nAnnotated selection: {}\nBackground genes: {}\nEnriched pathways: {}\nOutput: {}\n\n{preview}",
                            stats.organism,
                            stats.selection,
                            stats.background,
                            stats.pathways,
                            stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# KEGG Enrichment Analyse\n\nError:\n{error}\n"),
                    );
                }
            },
        );
    });
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-kegg-enrich-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn parses_rest_links_and_enriches_selected_genes() {
        let work = temp_dir("run");
        let links = "ath:g1\tpath:map00010\nath:g2\tpath:map00010\nath:g1\tpath:map00020\nath:g3\tpath:map00020\nath:g4\tpath:map00030\n";
        let listing = "path:map00010\tGlycolysis\npath:map00020\tCitrate cycle\n";
        let mut fetch = |path: &str| -> Result<String, String> {
            if path.starts_with("/link/") {
                Ok(links.to_string())
            } else {
                Ok(listing.to_string())
            }
        };
        let mut logs = Vec::new();
        let data = fetch_kegg_annotations_with("ath", &mut fetch, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(data.gene2pathways.len(), 4);
        assert_eq!(data.pathway2genes.len(), 3);
        assert_eq!(data.names.get("map00010").unwrap(), "Glycolysis");
        let output = work.join("out.xls");
        let selection = vec!["g1".to_string(), "g2".to_string()];
        let stats = kegg_enrichment_with_data(
            "ath",
            &selection,
            None,
            Some(&output),
            &data,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.pathways, 2);
        assert_eq!(stats.selection, 2);
        assert_eq!(stats.background, 4);
        let text = fs::read_to_string(&output).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines.len(), 3);
        assert!(lines[0].starts_with("Pathway_ID\tPathway_Name\t"));
        assert!(lines[1].starts_with("map00010\tGlycolysis\t2\t2\t"));
        assert!(lines[2].starts_with("map00020\tCitrate cycle\t1\t2\t"));
        let p1: f64 = lines[1].split('\t').nth(6).unwrap().parse().unwrap();
        let p2: f64 = lines[2].split('\t').nth(6).unwrap().parse().unwrap();
        assert!((p1 - 1.0 / 6.0).abs() < 1e-12, "{p1}");
        assert!((p2 - 5.0 / 6.0).abs() < 1e-12, "{p2}");
        let _ = fs::remove_dir_all(work);
    }
}
