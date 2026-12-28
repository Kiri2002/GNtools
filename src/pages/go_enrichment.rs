use std::cell::{Cell, RefCell};
use std::cmp::Ordering;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::rc::Rc;
use std::sync::mpsc;
use std::time::{SystemTime, UNIX_EPOCH};

use gtk::gio;
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::go_common::{
    GoAnnotations, GoDatabase, OrderedMap, format_go_num, java_int_order, java_string_order,
    resolve_namespace,
};
use super::hypergeom::{hypergeom_survival, java_divide, padjust};
use super::ncbi_utils::home_dir;
use super::table_cast::py_splitlines;
use super::tau_calc::java_double_to_string;
use super::web_utils::{http_download, http_get_text};

const PREFIX: &str = "[GOEnrich]";
const RESULT_PREVIEW_LIMIT: usize = 200_000;
const GO_BASIC_URL: &str = "https://purl.obolibrary.org/obo/go/go-basic.obo";
const GO_BASIC_USER_AGENT: &str = "GNtools/0.1.0";
const GO_CURL_ENV: &str = "GNTOOLS_GO_CURL";

const ENRICH_HEADER: &str = "GO_Name\tGO_ID\tGO_Level\tP_value\tEnrichmentScore\tHitsGenesCountsInSelectedSet\tHitsGenesCountsInBackground\tAllGenesCountsInSelectedSet\tAllGenesCountsInBackground\tGenesOfSelectedSetInGOterm";

#[derive(Clone, Debug)]
pub(crate) struct NamespaceStats {
    pub(crate) namespace: String,
    pub(crate) enrich_file: String,
    pub(crate) padjust_file: String,
    pub(crate) rows: usize,
}

#[derive(Clone, Debug)]
pub(crate) struct GoEnrichmentStats {
    pub(crate) namespaces: Vec<NamespaceStats>,
    pub(crate) merged_rows: usize,
    pub(crate) final_file: String,
    pub(crate) parsed_go_file: String,
    pub(crate) background_genes: usize,
    pub(crate) background_terms: usize,
    pub(crate) selected_genes: usize,
    pub(crate) annotated_selected: usize,
    pub(crate) go_slim: Option<String>,
}

#[derive(Clone)]
struct GoEnricher {
    all_balls: usize,
    all_select_balls: usize,
    all_white_balls: usize,
    all_select_white_balls: usize,
    p_value: f64,
    enrichment: f64,
}

impl GoEnricher {
    fn new(
        all_balls: usize,
        all_select_balls: usize,
        all_white_balls: usize,
        all_select_white_balls: usize,
    ) -> Self {
        let mut p_value = hypergeom_survival(
            all_select_white_balls as u64,
            all_balls as u64,
            all_white_balls as u64,
            all_select_balls as u64,
        );
        if p_value < 0.0 {
            p_value = 0.0;
        }
        let enrichment = java_divide(
            java_divide(all_select_white_balls as f64, all_select_balls as f64),
            java_divide(all_white_balls as f64, all_balls as f64),
        );
        Self {
            all_balls,
            all_select_balls,
            all_white_balls,
            all_select_white_balls,
            p_value,
            enrichment,
        }
    }
}

struct AutoEnrichStats {
    namespaces: Vec<NamespaceStats>,
    merged_rows: usize,
    final_file: String,
}

fn expand_tilde_text(text: &str) -> String {
    let trimmed = text.trim();
    if trimmed == "~" {
        return home_dir().to_string_lossy().into_owned();
    }
    if let Some(rest) = trimmed
        .strip_prefix("~/")
        .or_else(|| trimmed.strip_prefix("~\\"))
    {
        return home_dir().join(rest).to_string_lossy().into_owned();
    }
    trimmed.to_string()
}

fn absolute_path(path: &Path) -> PathBuf {
    std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf())
}

fn default_go_basic_path() -> PathBuf {
    home_dir()
        .join(".local")
        .join("share")
        .join("gntools")
        .join("go-basic.obo")
}

fn split_java_tab(line: &str) -> Vec<String> {
    let mut parts: Vec<String> = line.split('\t').map(str::to_string).collect();
    while parts.last().is_some_and(String::is_empty) {
        parts.pop();
    }
    parts
}

fn parse_float(text: &str) -> Option<f64> {
    match text {
        "NaN" => Some(f64::NAN),
        "Infinity" => Some(f64::INFINITY),
        "-Infinity" => Some(f64::NEG_INFINITY),
        _ => text.parse::<f64>().ok(),
    }
}

fn split_to_part(
    database: &GoDatabase,
    go2genes: &OrderedMap<u32, OrderedMap<String, ()>>,
    namespace_name: &str,
    log: &mut dyn FnMut(&str),
) -> Result<GoAnnotations, String> {
    let namespace = resolve_namespace(namespace_name)?;
    let mut current_go2genes: OrderedMap<u32, OrderedMap<String, ()>> = OrderedMap::new();
    for go_num in go2genes.keys().to_vec() {
        let Some(term) = database.get(go_num) else {
            log(&format!(
                "[GOEnrich] Skip GO:{go_num:07}: not in the OBO file"
            ));
            continue;
        };
        if term.namespace != namespace {
            continue;
        }
        if let Some(genes) = go2genes.get(&go_num) {
            current_go2genes.insert(go_num, genes.clone());
        }
    }
    let mut result = GoAnnotations::new();
    result.set_go2genes(current_go2genes);
    let gene_count = result.gene2go.len();
    let gene2go = result.gene2go.clone();
    result.set_gene2go(gene2go);
    log(&format!(
        "[GOEnrich] {namespace}: {gene_count} genes in the selected namespace"
    ));
    result.parse_all_go(database, None, log);
    Ok(result)
}

fn do_enrichment(
    database: &GoDatabase,
    background: &GoAnnotations,
    selection: &[String],
    mode: &str,
    log: &mut dyn FnMut(&str),
) -> Result<OrderedMap<u32, GoEnricher>, String> {
    let mut current_gene2go: OrderedMap<String, OrderedMap<u32, ()>> = OrderedMap::new();
    for gene_id in selection {
        if let Some(gene_gos) = background.parsed_gene2go.get(gene_id) {
            current_gene2go.insert(gene_id.clone(), gene_gos.clone());
        } else {
            log(&format!(
                "[GOEnrich] Skip selected gene without GO annotation: {gene_id}"
            ));
        }
    }
    let mut current = GoAnnotations::new();
    current.set_gene2go(current_gene2go);
    current.parse_all_go(database, None, log);

    let mut results: OrderedMap<u32, GoEnricher> = OrderedMap::new();
    if mode == "Mix" {
        let all_balls = background.parsed_gene2go.len();
        let all_select_balls = current.parsed_gene2go.len();
        for go_num in java_int_order(current.parsed_go2genes.keys()) {
            let all_white_balls = background
                .parsed_go2genes
                .get(&go_num)
                .map(OrderedMap::len)
                .unwrap_or(0);
            let all_select_white_balls = current
                .parsed_go2genes
                .get(&go_num)
                .map(OrderedMap::len)
                .unwrap_or(0);
            results.insert(
                go_num,
                GoEnricher::new(
                    all_balls,
                    all_select_balls,
                    all_white_balls,
                    all_select_white_balls,
                ),
            );
        }
        return Ok(results);
    }

    let all_with_mode = split_to_part(database, &background.parsed_go2genes, mode, log)?;
    let selected_with_mode = split_to_part(database, &current.parsed_go2genes, mode, log)?;
    let all_balls = all_with_mode.parsed_gene2go.len();
    let all_select_balls = selected_with_mode.parsed_gene2go.len();
    for go_num in java_int_order(selected_with_mode.parsed_go2genes.keys()) {
        let background_genes = all_with_mode
            .parsed_go2genes
            .get(&go_num)
            .map(OrderedMap::len)
            .unwrap_or(0);
        let selected_genes = selected_with_mode
            .parsed_go2genes
            .get(&go_num)
            .map(OrderedMap::len)
            .unwrap_or(0);
        results.insert(
            go_num,
            GoEnricher::new(
                all_balls,
                all_select_balls,
                background_genes,
                selected_genes,
            ),
        );
    }
    Ok(results)
}

fn write_table(path: &Path, header: &str, rows: &[Vec<String>]) -> Result<(), String> {
    let file = File::create(path).map_err(|error| error.to_string())?;
    let mut writer = BufWriter::new(file);
    writeln!(writer, "{header}").map_err(|error| error.to_string())?;
    for row in rows {
        writeln!(writer, "{}", row.join("\t")).map_err(|error| error.to_string())?;
    }
    writer.flush().map_err(|error| error.to_string())
}

fn read_table(path: &Path) -> Result<(Vec<String>, Vec<Vec<String>>), String> {
    let text = fs::read_to_string(path).map_err(|error| error.to_string())?;
    let lines = py_splitlines(&text);
    if lines.is_empty() {
        return Ok((Vec::new(), Vec::new()));
    }
    let header = split_java_tab(lines[0]);
    let rows = lines[1..]
        .iter()
        .filter(|line| !line.is_empty())
        .map(|line| split_java_tab(line))
        .collect();
    Ok((header, rows))
}

fn write_enrich_result(
    database: &mut GoDatabase,
    background: &GoAnnotations,
    selection: &[String],
    results: &OrderedMap<u32, GoEnricher>,
    path: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<Vec<Vec<String>>, String> {
    let mut rows: Vec<Vec<String>> = Vec::new();
    for go_num in java_int_order(results.keys()) {
        let Some(enricher) = results.get(&go_num) else {
            continue;
        };
        let mut genes = String::new();
        for gene_id in selection {
            if let Some(gene_gos) = background.parsed_gene2go.get(gene_id) {
                if gene_gos.contains_key(&go_num) {
                    genes.push_str(gene_id);
                    genes.push(',');
                }
            }
        }
        if genes.is_empty() {
            continue;
        }
        let Some(term) = database.get(go_num) else {
            continue;
        };
        let term_name = term.name.clone();
        let level = database.get_level(go_num)?;
        rows.push(vec![
            term_name,
            format_go_num(go_num),
            level.to_string(),
            java_double_to_string(enricher.p_value),
            java_double_to_string(enricher.enrichment),
            enricher.all_select_white_balls.to_string(),
            enricher.all_white_balls.to_string(),
            enricher.all_select_balls.to_string(),
            enricher.all_balls.to_string(),
            genes,
        ]);
    }
    let file = File::create(path).map_err(|error| error.to_string())?;
    let mut writer = BufWriter::new(file);
    writeln!(writer, "{ENRICH_HEADER}\t").map_err(|error| error.to_string())?;
    for row in &rows {
        writeln!(writer, "{}", row.join("\t")).map_err(|error| error.to_string())?;
    }
    writer.flush().map_err(|error| error.to_string())?;
    log(&format!(
        "[GOEnrich] Wrote {} rows -> {}",
        rows.len(),
        path.display()
    ));
    Ok(rows)
}

fn auto_enrich(
    database: &mut GoDatabase,
    background: &GoAnnotations,
    selection_file: &Path,
    out_dir: &Path,
    namespaces: &[&str],
    clean_tmp: bool,
    log: &mut dyn FnMut(&str),
) -> Result<AutoEnrichStats, String> {
    let text = fs::read_to_string(selection_file).map_err(|error| error.to_string())?;
    let raw_ids: Vec<String> = py_splitlines(&text)
        .into_iter()
        .map(|line| line.trim().to_string())
        .collect();
    let selection = java_string_order(&raw_ids);
    let selection_name = selection_file
        .file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .unwrap_or_else(|| "selection.enrich.temp".to_string());
    let mut namespace_stats: Vec<NamespaceStats> = Vec::new();
    let mut class_files: Vec<(String, PathBuf)> = Vec::new();
    let mut temporary: Vec<String> = Vec::new();
    let enrich_header = format!("{ENRICH_HEADER}\t");
    let padjust_header = format!("{ENRICH_HEADER}\tcorrected p-value(BH method)");

    for namespace in namespaces {
        log(&format!("[GOEnrich] Enriching in {namespace} ..."));
        let results = do_enrichment(database, background, &selection, namespace, log)?;
        let result_path = out_dir.join(format!("{selection_name}.{namespace}_EnrichResult.xls"));
        let rows = write_enrich_result(
            database,
            background,
            &selection,
            &results,
            &result_path,
            log,
        )?;
        temporary.push(result_path.to_string_lossy().into_owned());
        let mut sorted_rows = rows.clone();
        sorted_rows.sort_by(|left, right| {
            let left_value = parse_float(&left[3]).unwrap_or(f64::NAN);
            let right_value = parse_float(&right[3]).unwrap_or(f64::NAN);
            left_value
                .partial_cmp(&right_value)
                .unwrap_or(Ordering::Equal)
        });
        let sorted_path = PathBuf::from(format!("{}.sorted.xls", result_path.display()));
        write_table(&sorted_path, &enrich_header, &sorted_rows)?;
        let p_values: Vec<f64> = sorted_rows
            .iter()
            .map(|row| parse_float(&row[3]).unwrap_or(f64::NAN))
            .collect();
        let adjusted = padjust(&p_values);
        let padjust_path = PathBuf::from(format!("{}.sorted.padjust.xls", result_path.display()));
        let padjust_rows: Vec<Vec<String>> = sorted_rows
            .iter()
            .zip(adjusted.iter())
            .map(|(row, value)| {
                let mut row = row.clone();
                row.push(java_double_to_string(*value));
                row
            })
            .collect();
        write_table(&padjust_path, &padjust_header, &padjust_rows)?;
        let fixed_rows: Vec<Vec<String>> = padjust_rows
            .iter()
            .map(|row| {
                let mut row = row.clone();
                for index in [3usize, 10usize] {
                    if let Some(value) = row.get(index).and_then(|text| parse_float(text)) {
                        if value < 0.0 {
                            row[index] = "0".to_string();
                        } else if value > 1.0 {
                            row[index] = "1".to_string();
                        }
                    }
                }
                row
            })
            .collect();
        write_table(&padjust_path, &padjust_header, &fixed_rows)?;
        let _ = fs::remove_file(&sorted_path);
        class_files.push((namespace.to_string(), padjust_path.clone()));
        temporary.push(padjust_path.to_string_lossy().into_owned());
        namespace_stats.push(NamespaceStats {
            namespace: namespace.to_string(),
            enrich_file: result_path.to_string_lossy().into_owned(),
            padjust_file: padjust_path.to_string_lossy().into_owned(),
            rows: rows.len(),
        });
        log(&format!(
            "[GOEnrich] {namespace}: {} enriched terms, {} after sorting",
            rows.len(),
            fixed_rows.len()
        ));
    }

    let final_path = out_dir.join(format!("{selection_name}.GO.Enrichment.final.xls"));
    let mut merged_rows: Vec<Vec<String>> = Vec::new();
    for (namespace, path) in &class_files {
        let (_header, rows) = read_table(path)?;
        let label = match namespace.as_str() {
            "MF" => "Molecular function",
            "CC" => "Cellular component",
            "BP" => "Biological process",
            _ => "NA",
        };
        for row in rows {
            if row.len() < 6 {
                continue;
            }
            let p_value = parse_float(&row[3]).unwrap_or(f64::NAN);
            let hits = parse_float(&row[5]).unwrap_or(f64::NAN);
            if p_value > 0.05 || hits < 5.0 {
                continue;
            }
            let mut merged = vec![label.to_string()];
            merged.extend(row);
            merged_rows.push(merged);
        }
    }
    let final_header = format!("Class\t{padjust_header}");
    write_table(&final_path, &final_header, &merged_rows)?;
    log(&format!(
        "[GOEnrich] Merged final table: {} rows -> {}",
        merged_rows.len(),
        final_path.display()
    ));
    if clean_tmp {
        for path in &temporary {
            let _ = fs::remove_file(path);
        }
    }
    Ok(AutoEnrichStats {
        namespaces: namespace_stats,
        merged_rows: merged_rows.len(),
        final_file: final_path.to_string_lossy().into_owned(),
    })
}

pub(crate) fn go_enrichment(
    obo_path: &Path,
    query2go_path: &Path,
    selection_ids: &[String],
    out_dir: &Path,
    namespaces: &[&str],
    go_slim: Option<&str>,
    selection_name: &str,
    clean_tmp: bool,
    log: &mut dyn FnMut(&str),
) -> Result<GoEnrichmentStats, String> {
    if !obo_path.is_file() {
        return Err(format!(
            "go-basic.obo file not found: {}",
            obo_path.display()
        ));
    }
    if !query2go_path.is_file() {
        return Err(format!(
            "query2GO background file not found: {}",
            query2go_path.display()
        ));
    }
    let ids: Vec<String> = selection_ids
        .iter()
        .map(|value| value.trim())
        .filter(|value| !value.is_empty())
        .map(str::to_string)
        .collect();
    if ids.is_empty() {
        return Err("selection set is empty (one gene ID per line)".to_string());
    }
    if out_dir.is_file() {
        return Err(format!(
            "output path is a file, not a directory: {}",
            out_dir.display()
        ));
    }
    fs::create_dir_all(out_dir).map_err(|error| error.to_string())?;
    let selection_file = out_dir.join(format!("{selection_name}.enrich.temp"));
    {
        let mut writer =
            BufWriter::new(File::create(&selection_file).map_err(|error| error.to_string())?);
        for gene_id in &ids {
            writeln!(writer, "{gene_id}").map_err(|error| error.to_string())?;
        }
        writer.flush().map_err(|error| error.to_string())?;
    }

    log("[GOEnrich] Parsing GO obo database file ...");
    let mut database = GoDatabase::parse_obo(obo_path)?;
    log("[GOEnrich] Parsing background file ...");
    let mut annotations = GoAnnotations::new();
    annotations.read_gene2go(query2go_path, log)?;
    log("[GOEnrich] Parsing all GO terms ...");
    annotations.parse_all_go(&database, go_slim, log);
    let parsed_path = PathBuf::from(format!(
        "{}_ParsedAllGO.xls",
        absolute_path(query2go_path).display()
    ));
    annotations.write_parsed_go(&database, &parsed_path, log)?;
    log(&format!(
        "[GOEnrich] Wrote parsed GO map: {}",
        parsed_path.display()
    ));

    let auto = auto_enrich(
        &mut database,
        &annotations,
        &selection_file,
        out_dir,
        namespaces,
        clean_tmp,
        log,
    )?;
    if clean_tmp {
        let _ = fs::remove_file(&parsed_path);
        let _ = fs::remove_file(&selection_file);
    }
    Ok(GoEnrichmentStats {
        namespaces: auto.namespaces,
        merged_rows: auto.merged_rows,
        final_file: auto.final_file,
        parsed_go_file: parsed_path.to_string_lossy().into_owned(),
        background_genes: annotations.gene2go.len(),
        background_terms: annotations.go2genes.len(),
        selected_genes: ids.len(),
        annotated_selected: ids
            .iter()
            .filter(|gene| annotations.parsed_gene2go.get(*gene).is_some())
            .count(),
        go_slim: go_slim.map(str::to_string),
    })
}

#[derive(Clone, Debug, Default)]
pub(crate) struct GoBasicLocal {
    pub(crate) path: String,
    pub(crate) version: Option<String>,
    pub(crate) mtime: Option<f64>,
    pub(crate) size: Option<u64>,
}

#[derive(Clone, Debug)]
pub(crate) struct GoBasicRemote {
    pub(crate) version: Option<String>,
}

#[derive(Clone, Debug, Default)]
struct OboRemoteSnapshot {
    remote: Option<GoBasicRemote>,
    error: Option<String>,
}

#[derive(Clone, Debug)]
pub(crate) struct GoBasicStatus {
    pub(crate) path: String,
    pub(crate) local: Option<GoBasicLocal>,
    pub(crate) remote: Option<GoBasicRemote>,
    pub(crate) remote_error: Option<String>,
    pub(crate) update_available: Option<bool>,
}

fn version_from_text(text: &str) -> Option<String> {
    for line in text.lines() {
        if let Some(rest) = line.strip_prefix("data-version:") {
            let version = rest.trim();
            if !version.is_empty() {
                return Some(version.to_string());
            }
        }
    }
    None
}

pub(crate) fn local_go_basic_info(path: &Path) -> Option<GoBasicLocal> {
    if !path.is_file() {
        return None;
    }
    let version = File::open(path).ok().and_then(|file| {
        let reader = BufReader::new(file);
        for line in reader.lines().take(201).map_while(Result::ok) {
            if let Some(rest) = line.strip_prefix("data-version:") {
                return Some(rest.trim().to_string());
            }
        }
        None
    });
    let (mtime, size) = match fs::metadata(path) {
        Ok(metadata) => (
            metadata
                .modified()
                .ok()
                .and_then(|time| time.duration_since(UNIX_EPOCH).ok())
                .map(|duration| duration.as_secs_f64()),
            Some(metadata.len()),
        ),
        Err(_) => (None, None),
    };
    Some(GoBasicLocal {
        path: path.to_string_lossy().into_owned(),
        version,
        mtime,
        size,
    })
}

pub(crate) fn fetch_remote_go_basic_info() -> Result<GoBasicRemote, String> {
    let text = http_get_text(
        GO_BASIC_URL,
        20,
        GO_BASIC_USER_AGENT,
        &[],
        Some((0, 65_535)),
        GO_CURL_ENV,
    )?;
    Ok(GoBasicRemote {
        version: version_from_text(&text),
    })
}

fn go_basic_update_available(
    local: &Option<GoBasicLocal>,
    remote: &Option<GoBasicRemote>,
) -> Option<bool> {
    match (local, remote) {
        (Some(local), Some(remote)) => match (&local.version, &remote.version) {
            (Some(local), Some(remote)) => Some(local != remote),
            _ => None,
        },
        _ => None,
    }
}

pub(crate) fn inspect_go_basic(path: &Path, include_remote: bool) -> GoBasicStatus {
    let path = absolute_path(path);
    let local = local_go_basic_info(&path);
    let mut remote = None;
    let mut remote_error = None;
    if include_remote {
        match fetch_remote_go_basic_info() {
            Ok(info) => remote = Some(info),
            Err(error) => remote_error = Some(error),
        }
    }
    let update_available = go_basic_update_available(&local, &remote);
    GoBasicStatus {
        path: path.to_string_lossy().into_owned(),
        local,
        remote,
        remote_error,
        update_available,
    }
}

pub(crate) fn download_go_basic(
    destination: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<Option<GoBasicLocal>, String> {
    let destination = absolute_path(destination);
    if let Some(parent) = destination.parent() {
        fs::create_dir_all(parent).map_err(|error| error.to_string())?;
    }
    log(&format!(
        "[GOEnrich] Downloading latest go-basic.obo -> {}",
        destination.display()
    ));
    let directory = destination.parent().unwrap_or_else(|| Path::new("."));
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|duration| duration.as_nanos())
        .unwrap_or(0);
    let temp_path = directory.join(format!(".go-basic-{}-{unique}.part", std::process::id()));
    if let Err(error) = http_download(
        GO_BASIC_URL,
        &temp_path,
        60,
        GO_BASIC_USER_AGENT,
        GO_CURL_ENV,
    ) {
        let _ = fs::remove_file(&temp_path);
        return Err(error);
    }
    if let Err(error) = fs::rename(&temp_path, &destination) {
        let _ = fs::remove_file(&temp_path);
        return Err(error.to_string());
    }
    let info = local_go_basic_info(&destination);
    let version = info
        .as_ref()
        .and_then(|info| info.version.clone())
        .unwrap_or_else(|| "version unknown".to_string());
    log(&format!(
        "[GOEnrich] Saved go-basic.obo ({version}) -> {}",
        destination.display()
    ));
    Ok(info)
}

fn format_timestamp(timestamp: Option<f64>) -> Option<String> {
    let timestamp = timestamp?;
    if !timestamp.is_finite() {
        return None;
    }
    glib::DateTime::from_unix_local(timestamp as i64)
        .ok()?
        .format("%Y-%m-%d")
        .ok()
        .map(|value| value.to_string())
}

fn set_status_label(label: &gtk::Label, text: &str, color: Option<&str>) {
    match color {
        Some(color) => label.set_markup(&format!(
            "<span foreground=\"{color}\">{}</span>",
            glib::markup_escape_text(text)
        )),
        None => label.set_text(text),
    }
}

fn merge_remote_snapshot(mut status: GoBasicStatus, snapshot: &OboRemoteSnapshot) -> GoBasicStatus {
    status.remote = snapshot.remote.clone();
    status.remote_error = snapshot.error.clone();
    status.update_available = go_basic_update_available(&status.local, &status.remote);
    status
}

fn render_obo_status(label: &gtk::Label, status: &GoBasicStatus) {
    let latest = status.remote.as_ref().map(|remote| {
        remote
            .version
            .clone()
            .unwrap_or_else(|| "version unknown".to_string())
    });
    let Some(local) = status.local.as_ref() else {
        let mut text = format!("GO basic: not downloaded — {}", status.path);
        if let Some(latest) = &latest {
            text.push_str(&format!(". Latest upstream: {latest}"));
        }
        if let Some(error) = &status.remote_error {
            text.push_str(&format!(". Upstream check failed: {error}"));
        }
        set_status_label(label, &text, Some("#c01c28"));
        return;
    };

    let mut text = format!(
        "GO basic: downloaded at {} — {}",
        local.path,
        local.version.as_deref().unwrap_or("version unknown")
    );
    if let Some(size) = local.size.filter(|size| *size > 0) {
        text.push_str(&format!(", {:.1} MB", size as f64 / 1024.0 / 1024.0));
    }
    if let Some(saved) = format_timestamp(local.mtime) {
        text.push_str(&format!(", saved {saved}"));
    }
    let mut color = None;
    match status.update_available {
        Some(true) => {
            text.push_str("; update available");
            if let Some(latest) = &latest {
                text.push_str(&format!(" (latest upstream {latest})"));
            }
            color = Some("#c08a00");
        }
        Some(false) => {
            text.push_str("; up to date");
            color = Some("#26a269");
        }
        None => {
            if let Some(latest) = &latest {
                text.push_str(&format!("; latest upstream {latest}"));
            } else if let Some(error) = &status.remote_error {
                text.push_str(&format!("; upstream check failed: {error}"));
            } else {
                text.push_str("; click Check Status to compare upstream");
            }
        }
    }
    set_status_label(label, &text, color);
}

#[derive(Clone)]
struct OboStatusUi {
    label: gtk::Label,
    generation: Rc<Cell<u64>>,
    remote_in_flight: Rc<Cell<bool>>,
    last_remote: Rc<RefCell<OboRemoteSnapshot>>,
}

impl OboStatusUi {
    fn new(label: gtk::Label) -> Self {
        Self {
            label,
            generation: Rc::new(Cell::new(0)),
            remote_in_flight: Rc::new(Cell::new(false)),
            last_remote: Rc::new(RefCell::new(OboRemoteSnapshot::default())),
        }
    }

    fn refresh(&self, path: String, include_remote: bool) {
        let generation = self.generation.get() + 1;
        self.generation.set(generation);
        self.remote_in_flight.set(include_remote);
        if include_remote {
            self.label
                .set_text("GO basic: checking local and upstream…");
        } else {
            self.label.set_text("GO basic: checking…");
        }
        let label = self.label.clone();
        let current_generation = self.generation.clone();
        let remote_in_flight = self.remote_in_flight.clone();
        let last_remote = self.last_remote.clone();
        super::run_async(
            move || inspect_go_basic(Path::new(&path), include_remote),
            move |mut status| {
                if current_generation.get() == generation {
                    if include_remote {
                        *last_remote.borrow_mut() = OboRemoteSnapshot {
                            remote: status.remote.clone(),
                            error: status.remote_error.clone(),
                        };
                        remote_in_flight.set(false);
                    } else {
                        let snapshot = last_remote.borrow().clone();
                        status = merge_remote_snapshot(status, &snapshot);
                    }
                    render_obo_status(&label, &status);
                }
            },
        );
    }

    /// Refresh local OBO availability without clearing the last upstream
    /// comparison. Used when a cached page is shown again.
    fn refresh_local(&self, path: String) {
        if self.remote_in_flight.get() {
            return;
        }
        let generation = self.generation.get() + 1;
        self.generation.set(generation);
        self.label.set_text("GO basic: checking…");
        let label = self.label.clone();
        let current_generation = self.generation.clone();
        let last_remote = self.last_remote.clone();
        super::run_async(
            move || inspect_go_basic(Path::new(&path), false),
            move |status| {
                if current_generation.get() == generation {
                    let snapshot = last_remote.borrow().clone();
                    let status = merge_remote_snapshot(status, &snapshot);
                    render_obo_status(&label, &status);
                }
            },
        );
    }
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GO Enrichment page is missing widget #{name}"))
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

fn read_text(view: &gtk::TextView) -> String {
    let buffer = view.buffer();
    buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), false)
        .to_string()
}

fn preview_file(path: &str, limit: usize) -> String {
    let Ok(bytes) = fs::read(path) else {
        return String::new();
    };
    let text = String::from_utf8_lossy(&bytes);
    let mut preview: String = text.chars().take(limit + 1).collect();
    if preview.chars().count() > limit {
        preview = preview.chars().take(limit).collect();
        preview.push_str(
            "\n[Preview truncated at 200000 characters; open the output file for the full table.]",
        );
    }
    preview
}

fn load_selection_file(selection_textview: &gtk::TextView, log_view: &gtk::TextView, path: &Path) {
    match fs::read_to_string(path) {
        Ok(content) => {
            selection_textview.buffer().set_text(&content);
            append_log(
                log_view,
                &format!("[GOEnrich] Loaded selection set: {}", path.display()),
            );
        }
        Err(error) => {
            append_log(
                log_view,
                &format!("[GOEnrich] Cannot read selection file: {error}"),
            );
        }
    }
}

#[allow(deprecated)]
pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let obo_entry = widget::<gtk::Entry>(builder, "obo_entry")?;
    let obo_btn = widget::<gtk::Button>(builder, "obo_btn")?;
    let obo_check_btn = widget::<gtk::Button>(builder, "obo_check_btn")?;
    let obo_download_btn = widget::<gtk::Button>(builder, "obo_download_btn")?;
    let obo_status_label = widget::<gtk::Label>(builder, "obo_status_label")?;
    let slim_combo = widget::<gtk::ComboBoxText>(builder, "slim_combo")?;
    let clean_check = widget::<gtk::CheckButton>(builder, "clean_check")?;
    let query2go_entry = widget::<gtk::Entry>(builder, "query2go_entry")?;
    let query2go_btn = widget::<gtk::Button>(builder, "query2go_btn")?;
    let selection_btn = widget::<gtk::Button>(builder, "selection_btn")?;
    let selection_textview = widget::<gtk::TextView>(builder, "selection_textview")?;
    let output_dir_entry = widget::<gtk::Entry>(builder, "output_dir_entry")?;
    let output_dir_btn = widget::<gtk::Button>(builder, "output_dir_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    if slim_combo.active_id().is_none() {
        slim_combo.set_active_id(Some("default"));
    }
    super::file_chooser::bind_entry_chooser(
        &obo_btn,
        &obo_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select go-basic.obo File",
    );
    super::file_chooser::bind_entry_chooser(
        &query2go_btn,
        &query2go_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select query2GO Background File",
    );
    super::file_chooser::bind_entry_chooser(
        &output_dir_btn,
        &output_dir_entry,
        window,
        super::file_chooser::ChooserMode::Folder,
        "Select Output Directory",
    );
    {
        let entry = obo_entry.clone();
        crate::file_drop::attach_file_drop_target(&obo_entry, move |files| {
            let Some(path) = files.into_iter().next().and_then(|file| file.path()) else {
                return false;
            };
            if path.is_dir() {
                return false;
            }
            entry.set_text(&path.to_string_lossy());
            true
        });
    }
    {
        let entry = query2go_entry.clone();
        crate::file_drop::attach_file_drop_target(&query2go_entry, move |files| {
            let Some(path) = files.into_iter().next().and_then(|file| file.path()) else {
                return false;
            };
            if path.is_dir() {
                return false;
            }
            entry.set_text(&path.to_string_lossy());
            true
        });
    }
    {
        let entry = output_dir_entry.clone();
        crate::file_drop::attach_file_drop_target(&output_dir_entry, move |files| {
            let Some(path) = files.into_iter().next().and_then(|file| file.path()) else {
                return false;
            };
            let directory = if path.is_dir() {
                path
            } else {
                path.parent().map(Path::to_path_buf).unwrap_or(path)
            };
            entry.set_text(&directory.to_string_lossy());
            true
        });
    }
    {
        let selection = selection_textview.clone();
        let log_view = log_textview.clone();
        crate::file_drop::attach_file_drop_target(&selection_textview, move |files| {
            let Some(path) = files.into_iter().next().and_then(|file| file.path()) else {
                return false;
            };
            if !path.is_file() {
                return false;
            }
            load_selection_file(&selection, &log_view, &path);
            true
        });
        let buffer = selection_textview.buffer();
        let text_target = gtk::DropTarget::new(glib::Type::STRING, gtk::gdk::DragAction::COPY);
        text_target.connect_drop(move |_target, value, _x, _y| {
            let Ok(text) = value.get::<String>() else {
                return false;
            };
            let text = text.trim();
            if text.is_empty() {
                return false;
            }
            buffer.set_text(text);
            true
        });
        selection_textview.add_controller(text_target);
    }

    let default_obo = default_go_basic_path();
    if obo_entry.text().trim().is_empty() && default_obo.is_file() {
        obo_entry.set_text(&default_obo.to_string_lossy());
    }
    let status_ui = OboStatusUi::new(obo_status_label.clone());
    {
        let status_ui = status_ui.clone();
        let entry = obo_entry.clone();
        obo_entry.connect_changed(move |_| {
            let path = entry.text().trim().to_string();
            let path = if path.is_empty() {
                default_go_basic_path().to_string_lossy().into_owned()
            } else {
                path
            };
            status_ui.refresh(path, false);
        });
    }
    {
        let status_ui = status_ui.clone();
        let entry = obo_entry.clone();
        obo_check_btn.connect_clicked(move |_| {
            let path = entry.text().trim().to_string();
            let path = if path.is_empty() {
                default_go_basic_path().to_string_lossy().into_owned()
            } else {
                path
            };
            status_ui.refresh(path, true);
        });
    }

    // Auto-fill the output directory from the query2GO background file.
    {
        let entry = query2go_entry.clone();
        let output = output_dir_entry.clone();
        let auto_output = Rc::new(RefCell::new(String::new()));
        let updating = Rc::new(Cell::new(false));
        {
            let updating = updating.clone();
            let auto_output = auto_output.clone();
            output_dir_entry.connect_changed(move |_| {
                if !updating.get() {
                    *auto_output.borrow_mut() = String::new();
                }
            });
        }
        entry.clone().connect_changed(move |_| {
            let path = entry.text().trim().to_string();
            let path = Path::new(&path);
            if !path.is_file() {
                return;
            }
            let default_dir = absolute_path(path)
                .parent()
                .map(|parent| parent.to_string_lossy().into_owned())
                .unwrap_or_else(|| ".".to_string());
            let current = output.text().trim().to_string();
            if current.is_empty() || current == *auto_output.borrow() {
                updating.set(true);
                output.set_text(&default_dir);
                updating.set(false);
                *auto_output.borrow_mut() = default_dir;
            }
        });
    }

    {
        let selection_textview = selection_textview.clone();
        let log_view = log_textview.clone();
        let window = window.clone();
        selection_btn.connect_clicked(move |_| {
            let dialog = super::file_chooser::create_dialog("Select Selection Set File");
            let selection_textview = selection_textview.clone();
            let log_view = log_view.clone();
            dialog.open(Some(&window), None::<&gio::Cancellable>, move |result| {
                let Ok(file) = result else {
                    return;
                };
                let Some(path) = file.path() else {
                    return;
                };
                load_selection_file(&selection_textview, &log_view, &path);
            });
        });
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    {
        let state = state.clone();
        let obo_entry = obo_entry.clone();
        let obo_check_btn = obo_check_btn.clone();
        let obo_download_btn = obo_download_btn.clone();
        let obo_status_label = obo_status_label.clone();
        let status_ui = status_ui.clone();
        let log_view = log_textview.clone();
        obo_download_btn.clone().connect_clicked(move |_| {
            if state.is_busy() {
                return;
            }
            let raw = obo_entry.text().trim().to_string();
            let mut update_entry = raw.is_empty();
            let destination = if raw.is_empty() {
                default_go_basic_path()
            } else {
                let expanded = expand_tilde_text(&raw);
                let mut candidate = PathBuf::from(&expanded);
                if candidate.is_dir() || raw.ends_with('/') || raw.ends_with('\\') {
                    candidate = candidate.join("go-basic.obo");
                    update_entry = true;
                }
                absolute_path(&candidate)
            };
            obo_check_btn.set_sensitive(false);
            obo_download_btn.set_sensitive(false);
            set_status_label(
                &obo_status_label,
                &format!(
                    "GO basic: downloading latest go-basic.obo to {}…",
                    destination.display()
                ),
                None,
            );
            let destination_for_worker = destination.clone();
            let check_button = obo_check_btn.clone();
            let download_button = obo_download_btn.clone();
            let label = obo_status_label.clone();
            let entry_for_done = obo_entry.clone();
            let status_ui_for_done = status_ui.clone();
            let log_for_done = log_view.clone();
            state.run_with_logs(
                move |logs: mpsc::Sender<String>| {
                    let mut emit = |message: &str| {
                        let _ = logs.send(message.to_string());
                    };
                    download_go_basic(&destination_for_worker, &mut emit)
                },
                {
                    let log_view = log_view.clone();
                    move |message| append_log(&log_view, &message)
                },
                move |outcome| {
                    check_button.set_sensitive(true);
                    download_button.set_sensitive(true);
                    match outcome {
                        Ok(_info) => {
                            if update_entry {
                                entry_for_done.set_text(&destination.to_string_lossy());
                            }
                            append_log(
                                &log_for_done,
                                &format!(
                                    "[GOEnrich] go-basic.obo ready: {}",
                                    destination.display()
                                ),
                            );
                            status_ui_for_done
                                .refresh(destination.to_string_lossy().into_owned(), true);
                        }
                        Err(error) => {
                            append_log(&log_for_done, &format!("[GOEnrich] Error: {error}"));
                            set_status_label(
                                &label,
                                &format!("GO basic: download failed — {error}"),
                                Some("#c01c28"),
                            );
                        }
                    }
                },
            );
        });
    }

    {
        let obo_entry = obo_entry.clone();
        let query2go_entry = query2go_entry.clone();
        let selection_textview = selection_textview.clone();
        let output_dir_entry = output_dir_entry.clone();
        let slim_combo = slim_combo.clone();
        let clean_check = clean_check.clone();
        let log_view = log_textview.clone();
        run_button.connect_clicked(move |_| {
            let obo_path = obo_entry.text().trim().to_string();
            let query_path = query2go_entry.text().trim().to_string();
            let out_dir = output_dir_entry.text().trim().to_string();
            let selection_ids: Vec<String> = py_splitlines(&read_text(&selection_textview))
                .into_iter()
                .map(str::trim)
                .filter(|line| !line.is_empty())
                .map(str::to_string)
                .collect();
            let slim = slim_combo
                .active_id()
                .map(|value| value.to_string())
                .unwrap_or_else(|| "default".to_string());
            let go_slim = if slim.is_empty() || slim == "default" {
                None
            } else {
                Some(slim)
            };
            let clean_tmp = clean_check.is_active();
            if obo_path.is_empty() || !Path::new(&obo_path).is_file() {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Error: set a valid go-basic.obo file."),
                );
                return;
            }
            if query_path.is_empty() || !Path::new(&query_path).is_file() {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Error: set a valid query2GO file."),
                );
                return;
            }
            if selection_ids.is_empty() {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Error: paste at least one gene ID (one per line)."),
                );
                return;
            }
            if out_dir.is_empty() {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Error: set an output directory."),
                );
                return;
            }
            if Path::new(&out_dir).is_file() {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Error: output path is a file: {out_dir}"),
                );
                return;
            }
            let mut start = format!(
                "{PREFIX} Start: {} selected genes, namespace order MF, CC, BP",
                selection_ids.len()
            );
            if let Some(slim) = &go_slim {
                start.push_str(&format!(", GO slim {slim}"));
            }
            append_log(&log_view, &start);

            let obo_for_worker = obo_path.clone();
            let query_for_worker = query_path.clone();
            let out_for_worker = PathBuf::from(&out_dir);
            let selection_for_worker = selection_ids.clone();
            let slim_for_worker = go_slim.clone();
            let log_for_update = log_textview.clone();
            let log_for_done = log_textview.clone();
            let result_view = result_textview.clone();
            state.run_with_logs(
                move |logs: mpsc::Sender<String>| {
                    let mut emit = |message: &str| {
                        let _ = logs.send(message.to_string());
                    };
                    go_enrichment(
                        Path::new(&obo_for_worker),
                        Path::new(&query_for_worker),
                        &selection_for_worker,
                        &out_for_worker,
                        &["MF", "CC", "BP"],
                        slim_for_worker.as_deref(),
                        "selection",
                        clean_tmp,
                        &mut emit,
                    )
                },
                move |message| append_log(&log_for_update, &message),
                move |outcome| match outcome {
                    Ok(stats) => {
                        let mut lines = vec![
                            "# GO Enrichment".to_string(),
                            format!("Background genes: {}", stats.background_genes),
                            format!("Background GO terms: {}", stats.background_terms),
                            format!(
                                "Selected genes: {} (annotated: {})",
                                stats.selected_genes, stats.annotated_selected
                            ),
                        ];
                        if let Some(slim) = &stats.go_slim {
                            lines.push(format!("GO slim: {slim}"));
                        }
                        lines.push(String::new());
                        lines.push("Namespace results:".to_string());
                        for namespace in &stats.namespaces {
                            lines.push(format!(
                                "  {}: {} enriched terms",
                                namespace.namespace, namespace.rows
                            ));
                        }
                        lines.push(format!("Merged rows: {}", stats.merged_rows));
                        lines.push(String::new());
                        lines.push("Files:".to_string());
                        lines.push(format!("  {}", stats.parsed_go_file));
                        for namespace in &stats.namespaces {
                            lines.push(format!("  {}", namespace.enrich_file));
                            lines.push(format!("  {}", namespace.padjust_file));
                        }
                        lines.push(format!("  {}", stats.final_file));
                        lines.push(String::new());
                        let preview = preview_file(&stats.final_file, RESULT_PREVIEW_LIMIT);
                        set_result(&result_view, &format!("{}\n\n{preview}", lines.join("\n")));
                        append_log(
                            &log_for_done,
                            &format!(
                                "{PREFIX} Done: {} merged rows -> {}",
                                stats.merged_rows, stats.final_file
                            ),
                        );
                    }
                    Err(error) => {
                        append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                        set_result(
                            &result_view,
                            &format!("# GO Enrichment\n\nError:\n{error}\n"),
                        );
                    }
                },
            );
        });
    }
    let initial = {
        let path = obo_entry.text().trim().to_string();
        if path.is_empty() {
            default_go_basic_path().to_string_lossy().into_owned()
        } else {
            path
        }
    };
    status_ui.refresh(initial, false);
    let page_root = widget::<gtk::Widget>(builder, "page_root")?;
    let first_map = Rc::new(Cell::new(true));
    let map_obo_entry = obo_entry.clone();
    let map_status_ui = status_ui.clone();
    page_root.connect_map(move |_| {
        if first_map.replace(false) {
            return;
        }
        let path = map_obo_entry.text().trim().to_string();
        let path = if path.is_empty() {
            default_go_basic_path().to_string_lossy().into_owned()
        } else {
            path
        };
        map_status_ui.refresh_local(path);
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
            "gntools-rs-go-enrich-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn enriches_namespaces_and_writes_final_table() {
        let work = temp_dir("run");
        let (obo, query) = super::super::go_common::tests::write_fixtures(&work);
        let ids = vec!["A".to_string(), "B".to_string()];
        let mut logs = Vec::new();
        let stats = go_enrichment(
            &obo,
            &query,
            &ids,
            &work,
            &["MF", "CC", "BP"],
            None,
            "selection",
            false,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.background_genes, 3);
        assert_eq!(stats.background_terms, 3);
        assert_eq!(stats.selected_genes, 2);
        assert_eq!(stats.annotated_selected, 2);
        assert_eq!(stats.namespaces.len(), 3);
        assert_eq!(stats.namespaces[0].namespace, "MF");
        assert_eq!(stats.namespaces[1].namespace, "CC");
        assert_eq!(stats.namespaces[2].namespace, "BP");
        let final_text = fs::read_to_string(&stats.final_file).unwrap();
        assert!(final_text.starts_with(
            "Class\tGO_Name\tGO_ID\tGO_Level\tP_value\tEnrichmentScore\tHitsGenesCountsInSelectedSet\tHitsGenesCountsInBackground\tAllGenesCountsInSelectedSet\tAllGenesCountsInBackground\tGenesOfSelectedSetInGOterm\tcorrected p-value(BH method)\n"
        ));
        assert!(
            logs.iter()
                .any(|line| line.contains("[GOEnrich] Merged final table:"))
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn rejects_empty_selection_and_detects_local_obo_version() {
        let work = temp_dir("validate");
        let (obo, query) = super::super::go_common::tests::write_fixtures(&work);
        let error = go_enrichment(
            &obo,
            &query,
            &[],
            &work,
            &["MF", "CC", "BP"],
            None,
            "selection",
            false,
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(error, "selection set is empty (one gene ID per line)");
        let info = local_go_basic_info(&obo).unwrap();
        assert_eq!(info.version, None);
        let status = inspect_go_basic(&obo, false);
        assert!(status.local.is_some());
        assert_eq!(status.update_available, None);
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn writes_enriched_final_table_matching_python_counts_and_order() {
        let work = temp_dir("enriched");
        let obo = work.join("go-basic.obo");
        let query = work.join("query2GO.tsv");
        fs::write(
            &obo,
            "format-version: 1.2\n\n[Term]\nid: GO:0008150\nname: biological_process\nnamespace: biological_process\n\n[Term]\nid: GO:0000001\nname: parent term\nnamespace: biological_process\nis_a: GO:0008150\n\n[Term]\nid: GO:0000002\nname: enriched term\nnamespace: biological_process\nis_a: GO:0000001\n\n[Term]\nid: GO:0000003\nname: other term\nnamespace: biological_process\nis_a: GO:0000001\n\n[Typedef]\nid: part_of\n",
        )
        .unwrap();
        let mut query_text = String::new();
        for index in 1..=5 {
            query_text.push_str(&format!("g{index}\tGO:0000002\n"));
        }
        for index in 6..=10 {
            query_text.push_str(&format!("g{index}\tGO:0000003\n"));
        }
        fs::write(&query, query_text).unwrap();
        let ids: Vec<String> = (1..=5).map(|index| format!("g{index}")).collect();
        let mut logs = Vec::new();
        let stats = go_enrichment(
            &obo,
            &query,
            &ids,
            &work,
            &["MF", "CC", "BP"],
            None,
            "selection",
            false,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.background_genes, 10);
        assert_eq!(stats.background_terms, 2);
        assert_eq!(stats.selected_genes, 5);
        assert_eq!(stats.annotated_selected, 5);
        assert_eq!(stats.namespaces[0].rows, 0);
        assert_eq!(stats.namespaces[1].rows, 0);
        assert_eq!(stats.namespaces[2].rows, 3);
        assert_eq!(stats.merged_rows, 1);
        let final_text = fs::read_to_string(&stats.final_file).unwrap();
        let lines: Vec<&str> = final_text.lines().collect();
        assert_eq!(lines.len(), 2);
        assert_eq!(
            lines[0],
            "Class\tGO_Name\tGO_ID\tGO_Level\tP_value\tEnrichmentScore\tHitsGenesCountsInSelectedSet\tHitsGenesCountsInBackground\tAllGenesCountsInSelectedSet\tAllGenesCountsInBackground\tGenesOfSelectedSetInGOterm\tcorrected p-value(BH method)"
        );
        let fields: Vec<&str> = lines[1].split('\t').collect();
        assert_eq!(
            &fields[0..4],
            &["Biological process", "enriched term", "GO:0000002", "3"]
        );
        assert_eq!(fields[5], "2.0");
        assert_eq!(&fields[6..10], &["5", "5", "5", "10"]);
        assert_eq!(fields[10], "g1,g2,g3,g4,g5,");
        let p_value: f64 = fields[4].parse().unwrap();
        let adjusted: f64 = fields[11].parse().unwrap();
        assert!((p_value - 1.0 / 252.0).abs() < 1e-12, "{p_value}");
        assert!((adjusted - p_value * 3.0).abs() < 1e-12, "{adjusted}");
        assert!(
            logs.iter()
                .any(|line| line.contains("[GOEnrich] Merged final table: 1 rows"))
        );
        let _ = fs::remove_dir_all(work);
    }
}
