//! Built-in eggNOG protein annotation engine.
//!
//! This is a focused Rust port of the protein-input annotation path of
//! eggNOG-mapper v2.1.14. It runs the external DIAMOND program, reads
//! `eggnog.db` with bundled SQLite, and writes the standard 21-column
//! `.emapper.annotations` table. Genome/metagenome prediction, HMMER,
//! MMseqs2, Pfam realignment, GFF decoration, ortholog reports, cache/resume
//! modes and the later eggNOG-mapper 3 features are intentionally out of scope.
//!
//! The annotation algorithm and taxonomy data are derived from eggNOG-mapper.
//! See `LICENSES/eggNOG-mapper-NOTICE.md` and
//! `LICENSES/eggNOG-mapper-LICENSE.txt`.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, OnceLock};

use rusqlite::{Connection, OpenFlags, OptionalExtension, params};

use super::diamond;
use super::eggnog_process::{self, ProcessOutput};
use super::go_common::OrderedMap;
use super::sequence_pattern_locate::python_float_str;

pub(crate) const EGGNOG_DB_VERSION: &str = "5.0.2";
pub(crate) const COMPATIBLE_MAPPER_VERSION: &str = "2.1.14";
pub(crate) const ENGINE_VERSION: &str = "2.1.14-compatible (built-in Rust engine)";
pub(crate) const ENGINE_LABEL: &str = "built-in Rust engine (v2.1.14-compatible)";

const TAXONOMY_TABLE: &str = include_str!("eggnog_taxonomy.tsv");
const DEFAULT_SEED_ORTHOLOG_EVALUE: f64 = 0.001;
const GO_EXCLUDED_EVIDENCE: [&str; 2] = ["ND", "IEA"];
const PFAM_MIN_COUNT: usize = 1;
const PFAM_MIN_RATE: f64 = 0.05;

const HIT_HEADER: [&str; 8] = [
    "query",
    "seed_ortholog",
    "evalue",
    "score",
    "eggNOG_OGs",
    "max_annot_lvl",
    "COG_category",
    "Description",
];
const ANNOTATIONS_HEADER: [&str; 13] = [
    "Preferred_name",
    "GOs",
    "EC",
    "KEGG_ko",
    "KEGG_Pathway",
    "KEGG_Module",
    "KEGG_Reaction",
    "KEGG_rclass",
    "BRITE",
    "KEGG_TC",
    "CAZy",
    "BiGG_Reaction",
    "PFAMs",
];

#[derive(Clone, Debug)]
pub(crate) struct EngineOutcome {
    pub(crate) annotation_path: PathBuf,
    pub(crate) hit_queries: usize,
    pub(crate) annotated_rows: usize,
}

#[derive(Clone, Debug)]
struct Nog {
    id: String,
    tax_id: String,
    name: String,
    depth: i32,
}

struct Taxonomy {
    names: HashMap<String, String>,
    depths: HashMap<String, i32>,
    auto_scope: HashSet<String>,
}

static TAXONOMY: OnceLock<Result<Taxonomy, String>> = OnceLock::new();

fn taxonomy() -> Result<&'static Taxonomy, String> {
    match TAXONOMY.get_or_init(|| load_taxonomy(TAXONOMY_TABLE)) {
        Ok(taxonomy) => Ok(taxonomy),
        Err(error) => Err(error.clone()),
    }
}

fn load_taxonomy(text: &str) -> Result<Taxonomy, String> {
    let mut names = HashMap::new();
    let mut depths = HashMap::new();
    let mut auto_scope = HashSet::new();
    for (line_index, line) in text.lines().enumerate() {
        let line = line.trim_end_matches('\r');
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != 4 {
            return Err(format!(
                "embedded eggNOG taxonomy line {} has {} fields (expected 4)",
                line_index + 1,
                fields.len()
            ));
        }
        let (tax_id, depth_text, auto_text, name) = (fields[0], fields[1], fields[2], fields[3]);
        if tax_id.is_empty() || name.is_empty() {
            return Err(format!(
                "embedded eggNOG taxonomy line {} has an empty taxid or name",
                line_index + 1
            ));
        }
        let depth: i32 = depth_text.parse().map_err(|_| {
            format!(
                "embedded eggNOG taxonomy line {} has an invalid depth {depth_text:?}",
                line_index + 1
            )
        })?;
        if names.insert(tax_id.to_string(), name.to_string()).is_some() {
            return Err(format!(
                "embedded eggNOG taxonomy contains duplicate taxid {tax_id}"
            ));
        }
        depths.insert(tax_id.to_string(), depth);
        match auto_text {
            "0" => {}
            "1" => {
                auto_scope.insert(tax_id.to_string());
            }
            _ => {
                return Err(format!(
                    "embedded eggNOG taxonomy line {} has an invalid auto-scope flag {auto_text:?}",
                    line_index + 1
                ));
            }
        }
    }
    if names.is_empty() || auto_scope.is_empty() {
        return Err("embedded eggNOG taxonomy table is empty".to_string());
    }
    Ok(Taxonomy {
        names,
        depths,
        auto_scope,
    })
}

/// Resolve DIAMOND and run the built-in eggNOG annotation pipeline.
pub(crate) fn annotate_proteins(
    protein_fasta: &Path,
    db_dir: &Path,
    out_dir: &Path,
    work_dir: &Path,
    tmp_dir: &Path,
    prefix: &str,
    cpu: usize,
    evalue: Option<f64>,
    cancel: Option<&Arc<AtomicBool>>,
    log: &mut dyn FnMut(&str),
) -> Result<EngineOutcome, String> {
    let diamond_program = diamond::find_program().ok_or_else(|| {
        "DIAMOND executable not found. Install DIAMOND or put it on PATH.".to_string()
    })?;
    annotate_proteins_with_diamond(
        &diamond_program,
        protein_fasta,
        db_dir,
        out_dir,
        work_dir,
        tmp_dir,
        prefix,
        cpu,
        evalue,
        cancel,
        log,
    )
}

/// Same pipeline with an explicit DIAMOND executable. Used by unit tests and
/// by the GNtools eggNOG wrapper so the program can be selected once.
#[allow(clippy::too_many_arguments)]
pub(crate) fn annotate_proteins_with_diamond(
    diamond_program: &Path,
    protein_fasta: &Path,
    db_dir: &Path,
    out_dir: &Path,
    work_dir: &Path,
    tmp_dir: &Path,
    prefix: &str,
    cpu: usize,
    evalue: Option<f64>,
    cancel: Option<&Arc<AtomicBool>>,
    log: &mut dyn FnMut(&str),
) -> Result<EngineOutcome, String> {
    if !protein_fasta.is_file() {
        return Err(format!(
            "Protein FASTA not found: {}",
            protein_fasta.display()
        ));
    }
    let db_path = db_dir.join("eggnog.db");
    if !db_path.is_file() {
        return Err(format!(
            "eggNOG annotation database not found: {}",
            db_path.display()
        ));
    }
    let dmnd_path = db_dir.join("eggnog_proteins.dmnd");
    if !dmnd_path.is_file() {
        return Err(format!(
            "eggNOG DIAMOND database not found: {}",
            dmnd_path.display()
        ));
    }
    for directory in [out_dir, work_dir, tmp_dir] {
        fs::create_dir_all(directory).map_err(|error| error.to_string())?;
    }
    let evalue = evalue.unwrap_or(DEFAULT_SEED_ORTHOLOG_EVALUE);
    if !evalue.is_finite() || evalue <= 0.0 {
        return Err("E-value must be a positive number.".to_string());
    }
    let cpu = cpu.max(1);
    let taxonomy = taxonomy()?;

    log(&format!(
        "Running built-in eggNOG engine: DIAMOND blastp with {cpu} thread(s), search E-value {}, against eggNOG DB {}.",
        python_float_str(evalue),
        EGGNOG_DB_VERSION
    ));
    let hits_path = work_dir.join("diamond_hits.tsv");
    let command = vec![
        diamond_program.to_string_lossy().into_owned(),
        "blastp".to_string(),
        "--db".to_string(),
        dmnd_path.to_string_lossy().into_owned(),
        "--query".to_string(),
        protein_fasta.to_string_lossy().into_owned(),
        "--threads".to_string(),
        cpu.to_string(),
        "--out".to_string(),
        hits_path.to_string_lossy().into_owned(),
        "--tmpdir".to_string(),
        tmp_dir.to_string_lossy().into_owned(),
        "--sensitive".to_string(),
        "--iterate".to_string(),
        "--top".to_string(),
        "3".to_string(),
        "-e".to_string(),
        python_float_str(evalue),
        "--outfmt".to_string(),
        "6".to_string(),
        "qseqid".to_string(),
        "sseqid".to_string(),
        "evalue".to_string(),
        "bitscore".to_string(),
    ];
    let output = eggnog_process::run_cancellable(&command, Some(work_dir), cancel)?;
    log_diamond_output(&output, log);
    if output.status_code != Some(0) {
        let code = output
            .status_code
            .map(|value| value.to_string())
            .unwrap_or_else(|| "terminated by signal".to_string());
        let detail = stderr_summary(&output.stderr);
        return Err(if detail.is_empty() {
            format!("DIAMOND search failed with exit code {code}.")
        } else {
            format!("DIAMOND search failed with exit code {code}: {detail}")
        });
    }
    if !hits_path.is_file() {
        return Err(format!(
            "DIAMOND finished but did not write its hit table: {}",
            hits_path.display()
        ));
    }
    log("DIAMOND search finished; annotating seed hits.");

    let connection = Connection::open_with_flags(&db_path, OpenFlags::SQLITE_OPEN_READ_ONLY)
        .map_err(|error| {
            format!(
                "could not open eggNOG database {}: {error}",
                db_path.display()
            )
        })?;
    let annotations_path = out_dir.join(format!("{prefix}.emapper.annotations"));
    let annotation_file = File::create(&annotations_path).map_err(|error| {
        format!(
            "could not create annotation output {}: {error}",
            annotations_path.display()
        )
    })?;
    let mut writer = BufWriter::new(annotation_file);
    write_annotation_header(&mut writer)?;

    let hits_file = File::open(&hits_path).map_err(|error| error.to_string())?;
    let reader = BufReader::new(hits_file);
    let mut previous_query: Option<String> = None;
    let mut hit_queries = 0usize;
    let mut annotated_rows = 0usize;
    for (line_index, line) in reader.lines().enumerate() {
        if cancel.is_some_and(|flag| flag.load(Ordering::Relaxed)) {
            return Err("Stopped by user.".to_string());
        }
        let line = line.map_err(|error| error.to_string())?;
        let line = line.trim_end_matches('\r');
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').map(str::trim).collect();
        if fields.len() < 4 {
            return Err(format!(
                "DIAMOND hit table line {} has {} columns (expected at least 4).",
                line_index + 1,
                fields.len()
            ));
        }
        let query = fields[0];
        if previous_query.as_deref() == Some(query) {
            continue;
        }
        previous_query = Some(query.to_string());
        hit_queries += 1;
        let target = fields[1];
        let hit_evalue = parse_hit_number(fields[2], "E-value", line_index + 1)?;
        let score = parse_hit_number(fields[3], "score", line_index + 1)?;
        if target == "-" || target == "ERROR" || hit_evalue > DEFAULT_SEED_ORTHOLOG_EVALUE {
            continue;
        }
        if let Some(row) = annotate_hit(query, target, hit_evalue, score, &connection, taxonomy)? {
            writeln!(writer, "{row}").map_err(|error| error.to_string())?;
            annotated_rows += 1;
        }
        if hit_queries % 10_000 == 0 {
            log(&format!(
                "Processed {hit_queries} query hit(s); wrote {annotated_rows} annotation row(s)."
            ));
        }
    }
    writer.flush().map_err(|error| error.to_string())?;
    log(&format!(
        "Engine finished: {hit_queries} query hit(s), {annotated_rows} annotation row(s)."
    ));
    Ok(EngineOutcome {
        annotation_path: annotations_path,
        hit_queries,
        annotated_rows,
    })
}

fn write_annotation_header(writer: &mut impl Write) -> Result<(), String> {
    writeln!(
        writer,
        "## eggNOG-mapper {COMPATIBLE_MAPPER_VERSION}-compatible annotations written by the GNtools built-in Rust engine"
    )
    .map_err(|error| error.to_string())?;
    writeln!(
        writer,
        "## Derived from eggNOG-mapper; see LICENSES/eggNOG-mapper-NOTICE.md"
    )
    .map_err(|error| error.to_string())?;
    writeln!(writer, "## Expected eggNOG DB version: {EGGNOG_DB_VERSION}")
        .map_err(|error| error.to_string())?;
    writeln!(writer, "##").map_err(|error| error.to_string())?;
    write!(writer, "#").map_err(|error| error.to_string())?;
    for (index, name) in HIT_HEADER
        .iter()
        .chain(ANNOTATIONS_HEADER.iter())
        .enumerate()
    {
        if index > 0 {
            write!(writer, "\t").map_err(|error| error.to_string())?;
        }
        write!(writer, "{name}").map_err(|error| error.to_string())?;
    }
    writeln!(writer).map_err(|error| error.to_string())?;
    Ok(())
}

fn log_diamond_output(output: &ProcessOutput, log: &mut dyn FnMut(&str)) {
    let mut count = 0usize;
    for line in output.stdout.lines().chain(output.stderr.lines()) {
        let line = line.trim_end();
        if line.trim().is_empty() {
            continue;
        }
        if count >= 80 {
            log("[DIAMOND] additional output suppressed.");
            break;
        }
        log(&format!("[DIAMOND] {line}"));
        count += 1;
    }
}

fn stderr_summary(stderr: &str) -> String {
    let lines: Vec<&str> = stderr
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .collect();
    let start = lines.len().saturating_sub(3);
    lines[start..].join(" | ")
}

fn parse_hit_number(text: &str, label: &str, line_index: usize) -> Result<f64, String> {
    let value = text.parse::<f64>().map_err(|_| {
        format!(
            "invalid DIAMOND {label} value {text:?} on hit-table line {}",
            line_index + 1
        )
    })?;
    if !value.is_finite() || value < 0.0 {
        return Err(format!(
            "invalid DIAMOND {label} value {text:?} on hit-table line {}",
            line_index + 1
        ));
    }
    Ok(value)
}

fn annotate_hit(
    query: &str,
    target: &str,
    hit_evalue: f64,
    score: f64,
    connection: &Connection,
    taxonomy: &Taxonomy,
) -> Result<Option<String>, String> {
    let Some(ogs_text) = member_ogs(connection, target)? else {
        return Ok(None);
    };
    let nogs = parse_match_nogs(&ogs_text, taxonomy)
        .map_err(|error| format!("{error} (seed ortholog {target})"))?;
    if nogs.is_empty() {
        return Ok(None);
    }
    let Some(best_indices) = select_best_ogs(&nogs, taxonomy) else {
        return Ok(None);
    };
    let (orthologs, max_annot_lvl) =
        all_orthologs_and_level(target, &nogs, &best_indices, connection).map_err(|error| {
            format!("orthology retrieval failed for seed ortholog {target}: {error}")
        })?;
    let annotations = summarize_annotations(connection, &orthologs)
        .map_err(|error| format!("annotation aggregation failed for {target}: {error}"))?;
    let (cog_category, description) = ogs_description(&nogs, connection)
        .map_err(|error| format!("description lookup failed for {target}: {error}"))?;
    let mut columns = Vec::with_capacity(HIT_HEADER.len() + ANNOTATIONS_HEADER.len());
    columns.push(query.to_string());
    columns.push(target.to_string());
    columns.push(python_float_str(hit_evalue));
    columns.push(python_float_str(score));
    columns.push(
        nogs.iter()
            .map(|nog| nog.name.clone())
            .collect::<Vec<_>>()
            .join(","),
    );
    columns.push(max_annot_lvl);
    columns.push(cog_category.unwrap_or_else(|| "-".to_string()));
    columns.push(description.unwrap_or_else(|| "-".to_string()));
    columns.extend(annotations);
    debug_assert_eq!(columns.len(), HIT_HEADER.len() + ANNOTATIONS_HEADER.len());
    Ok(Some(
        columns
            .into_iter()
            .map(|value| {
                if value.trim().is_empty() {
                    "-".to_string()
                } else {
                    value
                }
            })
            .collect::<Vec<_>>()
            .join("\t"),
    ))
}

fn member_ogs(connection: &Connection, target: &str) -> Result<Option<String>, String> {
    connection
        .query_row(
            "SELECT ogs FROM prots WHERE name = ?1",
            params![target],
            |row| row.get::<_, Option<String>>(0),
        )
        .optional()
        .map_err(|error| format!("could not query prots for {target}: {error}"))
        .map(|row| row.flatten().filter(|value| !value.trim().is_empty()))
}

fn parse_match_nogs(ogs: &str, taxonomy: &Taxonomy) -> Result<Vec<Nog>, String> {
    let mut nogs = Vec::new();
    for raw in ogs.split(',') {
        let raw = raw.trim();
        if raw.is_empty() {
            continue;
        }
        let mut parts = raw.split('@');
        let id = parts.next().unwrap_or("");
        let tax_id = parts
            .next()
            .ok_or_else(|| format!("malformed eggNOG ortholog group {raw:?}"))?;
        if parts.next().is_some() || id.is_empty() || tax_id.is_empty() {
            return Err(format!("malformed eggNOG ortholog group {raw:?}"));
        }
        let depth = *taxonomy
            .depths
            .get(tax_id)
            .ok_or_else(|| format!("unknown eggNOG taxonomic level {tax_id:?} in {raw:?}"))?;
        let tax_name = taxonomy
            .names
            .get(tax_id)
            .map(String::as_str)
            .unwrap_or(tax_id)
            .replace(',', " ");
        nogs.push(Nog {
            id: id.to_string(),
            tax_id: tax_id.to_string(),
            name: format!("{raw}|{tax_name}"),
            depth,
        });
    }
    nogs.sort_by(|left, right| {
        (left.depth, left.name.as_str()).cmp(&(right.depth, right.name.as_str()))
    });
    Ok(nogs)
}

fn select_best_ogs(nogs: &[Nog], taxonomy: &Taxonomy) -> Option<Vec<usize>> {
    let max_depth = nogs
        .iter()
        .filter(|nog| taxonomy.auto_scope.contains(&nog.tax_id))
        .map(|nog| nog.depth)
        .max()?;
    let indices: Vec<usize> = nogs
        .iter()
        .enumerate()
        .filter(|(_, nog)| nog.depth == max_depth)
        .map(|(index, _)| index)
        .collect();
    (!indices.is_empty()).then_some(indices)
}

fn nog_annotation_level(nog: &Nog) -> String {
    nog.name
        .split_once('@')
        .map(|(_, level)| level.to_string())
        .unwrap_or_else(|| nog.name.clone())
}

fn all_orthologs_and_level(
    member: &str,
    nogs: &[Nog],
    best_indices: &[usize],
    connection: &Connection,
) -> Result<(BTreeSet<String>, String), String> {
    let best_pos = best_indices
        .iter()
        .copied()
        .min()
        .ok_or_else(|| "no best ortholog group was selected".to_string())?;
    let initial_level = nogs
        .get(best_pos)
        .map(nog_annotation_level)
        .unwrap_or_else(|| format!("{member}|-"));
    let (all, found) = member_orthologs(member, &nogs[best_pos..], connection)?;
    if found {
        return Ok((all, initial_level));
    }
    for candidate_index in (0..best_pos).rev() {
        let (candidate_all, candidate_found) = member_orthologs(
            member,
            std::slice::from_ref(&nogs[candidate_index]),
            connection,
        )?;
        if candidate_found {
            return Ok((candidate_all, nog_annotation_level(&nogs[candidate_index])));
        }
    }
    Ok((BTreeSet::from([member.to_string()]), format!("{member}|-")))
}

fn member_orthologs(
    member: &str,
    nogs: &[Nog],
    connection: &Connection,
) -> Result<(BTreeSet<String>, bool), String> {
    if nogs.is_empty() {
        return Ok((BTreeSet::new(), false));
    }
    let orthoindex = connection
        .query_row(
            "SELECT orthoindex FROM prots WHERE name = ?1",
            params![member],
            |row| row.get::<_, Option<String>>(0),
        )
        .optional()
        .map_err(|error| format!("could not query orthoindex for {member}: {error}"))?;
    let Some(Some(orthoindex)) = orthoindex else {
        return Ok((BTreeSet::new(), false));
    };
    let mut event_indexes = Vec::new();
    let mut seen_indexes = HashSet::new();
    for raw in orthoindex.split(',') {
        let raw = raw.trim();
        if raw.is_empty() {
            continue;
        }
        let index: i64 = raw
            .parse()
            .map_err(|_| format!("invalid orthoindex {raw:?} for {member}"))?;
        if seen_indexes.insert(index) {
            event_indexes.push(index);
        }
    }
    if event_indexes.is_empty() {
        return Ok((BTreeSet::new(), false));
    }
    let target_levels: BTreeSet<&str> = nogs.iter().map(|nog| nog.tax_id.as_str()).collect();
    let mut statement = connection
        .prepare("SELECT level, side1, side2 FROM event WHERE i = ?1")
        .map_err(|error| format!("could not query orthology events: {error}"))?;
    let mut all = BTreeSet::new();
    let mut found = false;
    for index in event_indexes {
        let mut rows = statement
            .query(params![index])
            .map_err(|error| format!("could not query orthology event {index}: {error}"))?;
        while let Some(row) = rows
            .next()
            .map_err(|error| format!("could not read orthology event {index}: {error}"))?
        {
            let level: String = row
                .get(0)
                .map_err(|error| format!("invalid event level for event {index}: {error}"))?;
            if !target_levels.contains(level.as_str()) {
                continue;
            }
            let side1: Option<String> = row
                .get(1)
                .map_err(|error| format!("invalid event side1 for event {index}: {error}"))?;
            let side2: Option<String> = row
                .get(2)
                .map_err(|error| format!("invalid event side2 for event {index}: {error}"))?;
            let side1 = side1.ok_or_else(|| format!("event {index} has no side1 data"))?;
            let side2 = side2.ok_or_else(|| format!("event {index} has no side2 data"))?;
            if add_event_orthologs(&side1, &side2, member, &mut all)? {
                found = true;
            }
        }
    }
    Ok((all, found))
}

fn add_event_orthologs(
    side1: &str,
    side2: &str,
    member: &str,
    all: &mut BTreeSet<String>,
) -> Result<bool, String> {
    let side1_groups = side_groups(side1)?;
    let side2_groups = side_groups(side2)?;
    let mut found = false;
    add_direction(&side1_groups, &side2_groups, member, all, &mut found);
    add_direction(&side2_groups, &side1_groups, member, all, &mut found);
    Ok(found)
}

fn side_groups(side: &str) -> Result<BTreeMap<String, BTreeSet<String>>, String> {
    let mut groups: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for item in side.split(',') {
        let item = item.trim();
        if item.is_empty() {
            continue;
        }
        let (tax_id, _) = item
            .split_once('.')
            .ok_or_else(|| format!("malformed ortholog member {item:?}"))?;
        if tax_id.is_empty() {
            return Err(format!("malformed ortholog member {item:?}"));
        }
        groups
            .entry(tax_id.to_string())
            .or_default()
            .insert(item.to_string());
    }
    Ok(groups)
}

fn add_direction(
    target_groups: &BTreeMap<String, BTreeSet<String>>,
    opposite_groups: &BTreeMap<String, BTreeSet<String>>,
    member: &str,
    all: &mut BTreeSet<String>,
    found: &mut bool,
) {
    if opposite_groups.is_empty() {
        return;
    }
    for group in target_groups.values() {
        if !group.contains(member) {
            continue;
        }
        *found = true;
        all.extend(group.iter().cloned());
        for opposite in opposite_groups.values() {
            all.extend(opposite.iter().cloned());
        }
    }
}

fn summarize_annotations(
    connection: &Connection,
    names: &BTreeSet<String>,
) -> Result<Vec<String>, String> {
    let mut statement = connection
        .prepare(
            "SELECT pname, gos, kegg_ec, kegg_ko, kegg_pathway, kegg_module, kegg_reaction, \
             kegg_rclass, kegg_brite, kegg_tc, kegg_cazy, bigg_reaction, pfam \
             FROM prots WHERE name = ?1",
        )
        .map_err(|error| format!("could not prepare annotation query: {error}"))?;
    let mut counters: Vec<Option<OrderedMap<String, usize>>> =
        (0..ANNOTATIONS_HEADER.len()).map(|_| None).collect();
    for name in names {
        let mut rows = statement
            .query(params![name])
            .map_err(|error| format!("could not query annotations for {name}: {error}"))?;
        let Some(row) = rows
            .next()
            .map_err(|error| format!("could not read annotations for {name}: {error}"))?
        else {
            continue;
        };
        for (index, field) in ANNOTATIONS_HEADER.iter().enumerate() {
            let raw: Option<String> = row
                .get(index)
                .map_err(|error| format!("could not read {field} for {name}: {error}"))?;
            let Some(raw) = raw else {
                continue;
            };
            if raw.is_empty() {
                continue;
            }
            let tokens: Vec<String> = if *field == "GOs" {
                parse_gos(&raw)?
            } else if *field == "Preferred_name" {
                let value = clean_cell(raw.trim());
                if value.is_empty() {
                    Vec::new()
                } else {
                    vec![value]
                }
            } else {
                raw.split(',')
                    .map(|token| clean_cell(token.trim()))
                    .filter(|token| !token.is_empty())
                    .collect()
            };
            if tokens.is_empty() {
                continue;
            }
            let counter = counters[index].get_or_insert_with(OrderedMap::new);
            for token in tokens {
                if let Some(count) = counter.get_mut(&token) {
                    *count += 1;
                } else {
                    counter.insert(token, 1);
                }
            }
        }
    }

    let total_sequences = names.len();
    let mut values = Vec::with_capacity(ANNOTATIONS_HEADER.len());
    for (index, field) in ANNOTATIONS_HEADER.iter().enumerate() {
        let counter = counters[index].as_ref();
        let value = match counter {
            None => String::new(),
            Some(counter) if *field == "Preferred_name" => {
                let mut best: Option<(&str, usize)> = None;
                for key in counter.keys() {
                    let count = *counter.get(key).unwrap_or(&0);
                    if best.is_none_or(|(_, best_count)| count > best_count) {
                        best = Some((key.as_str(), count));
                    }
                }
                match best {
                    Some((name, count)) if count >= 2 => name.to_string(),
                    _ => String::new(),
                }
            }
            Some(counter) if *field == "PFAMs" => {
                let mut retained: Vec<String> = counter
                    .keys()
                    .iter()
                    .filter(|key| {
                        let count = *counter.get(key).unwrap_or(&0);
                        let rate = if total_sequences == 0 {
                            0.0
                        } else {
                            count as f64 / total_sequences as f64
                        };
                        count > PFAM_MIN_COUNT && rate > PFAM_MIN_RATE
                    })
                    .cloned()
                    .collect();
                retained.sort();
                retained.join(",")
            }
            Some(counter) => {
                let mut keys: Vec<String> = counter.keys().to_vec();
                keys.sort();
                keys.join(",")
            }
        };
        values.push(if value.is_empty() {
            "-".to_string()
        } else {
            value
        });
    }
    Ok(values)
}

fn parse_gos(value: &str) -> Result<Vec<String>, String> {
    let mut selected = BTreeSet::new();
    for entry in value.trim().split(',') {
        if entry.is_empty() {
            continue;
        }
        let parts: Vec<&str> = entry.trim().split('|').collect();
        if parts.len() != 3 {
            return Err(format!("invalid GO annotation token {entry:?}"));
        }
        let evidence = parts[2];
        if !GO_EXCLUDED_EVIDENCE.contains(&evidence) {
            selected.insert(clean_cell(parts[1].trim()));
        }
    }
    Ok(selected.into_iter().collect())
}

fn clean_cell(text: &str) -> String {
    text.replace(['\n', '\r'], "").replace('\t', " ")
}

fn ogs_description(
    nogs: &[Nog],
    connection: &Connection,
) -> Result<(Option<String>, Option<String>), String> {
    let mut statement = connection
        .prepare("SELECT description, COG_categories FROM og WHERE og = ?1 AND level = ?2")
        .map_err(|error| format!("could not prepare OG-description query: {error}"))?;
    for nog in nogs.iter().rev() {
        let mut rows = statement
            .query(params![nog.id, nog.tax_id])
            .map_err(|error| {
                format!(
                    "could not query OG {} at level {}: {error}",
                    nog.id, nog.tax_id
                )
            })?;
        while let Some(row) = rows.next().map_err(|error| {
            format!(
                "could not read OG {} at level {}: {error}",
                nog.id, nog.tax_id
            )
        })? {
            let description: Option<String> = row
                .get(0)
                .map_err(|error| format!("invalid description for OG {}: {error}", nog.id))?;
            let Some(description) = description else {
                continue;
            };
            let description = clean_cell(description.trim());
            if description.is_empty() || description == "N/A" || description == "NA" {
                continue;
            }
            let category: Option<String> = row
                .get(1)
                .map_err(|error| format!("invalid COG category for OG {}: {error}", nog.id))?;
            return Ok((category.map(|value| clean_cell(&value)), Some(description)));
        }
    }
    Ok((None, None))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rusqlite::params;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-eggnog-engine-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn create_test_db(path: &Path) -> Connection {
        let connection = Connection::open(path).unwrap();
        connection
            .execute_batch(
                r#"
CREATE TABLE version (version VARCHAR(16) PRIMARY KEY) WITHOUT ROWID;
CREATE TABLE prots (
  name TEXT, bigg_reaction TEXT, gos TEXT, pfam TEXT, pname TEXT, ogs TEXT,
  orthoindex TEXT, kegg_ko TEXT, kegg_cog TEXT, kegg_disease TEXT, kegg_ec TEXT,
  kegg_brite TEXT, kegg_rclass TEXT, kegg_tc TEXT, kegg_cazy TEXT,
  kegg_pathway TEXT, kegg_module TEXT, kegg_reaction TEXT, kegg_go TEXT,
  kegg_drug TEXT, kegg_pubmed TEXT, kegg_network TEXT
);
CREATE TABLE og (og TEXT, level TEXT, nm INT, description TEXT, COG_categories TEXT);
CREATE TABLE event (i INT, level TEXT, og TEXT, side1 TEXT, side2 TEXT);
"#,
            )
            .unwrap();
        connection
            .execute(
                "INSERT INTO version (version) VALUES (?1)",
                params!["5.0.2"],
            )
            .unwrap();
        connection
    }

    #[allow(clippy::too_many_arguments)]
    fn insert_prot(
        connection: &Connection,
        name: &str,
        ogs: Option<&str>,
        orthoindex: Option<&str>,
        pname: Option<&str>,
        gos: Option<&str>,
        pfam: Option<&str>,
        kegg_ko: Option<&str>,
        kegg_ec: Option<&str>,
    ) {
        connection
            .execute(
                "INSERT INTO prots \
                 (name, gos, pfam, pname, ogs, orthoindex, kegg_ko, kegg_ec) \
                 VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8)",
                params![name, gos, pfam, pname, ogs, orthoindex, kegg_ko, kegg_ec],
            )
            .unwrap();
    }

    const SEED_OGS: &str = "COG0012@1,COG0012@2,1MVM4@1224,2VJ1W@28216,2KUD2@206389";

    #[test]
    fn embedded_taxonomy_matches_default_auto_scope_and_best_og_selection() {
        let taxonomy = taxonomy().unwrap();
        assert_eq!(
            taxonomy.names.get("206389").map(String::as_str),
            Some("Rhodocyclales")
        );
        assert_eq!(taxonomy.depths.get("206389").copied(), Some(6));
        assert!(taxonomy.auto_scope.contains("206389"));
        assert!(!taxonomy.auto_scope.contains("561"));
        assert_eq!(
            taxonomy.names.get("561").map(String::as_str),
            Some("Escherichia")
        );

        let nogs = parse_match_nogs(SEED_OGS, taxonomy).unwrap();
        let taxids: Vec<&str> = nogs.iter().map(|nog| nog.tax_id.as_str()).collect();
        assert_eq!(taxids, vec!["1", "2", "1224", "28216", "206389"]);
        assert_eq!(select_best_ogs(&nogs, taxonomy).unwrap(), vec![4]);
        assert_eq!(nog_annotation_level(&nogs[4]), "206389|Rhodocyclales");

        let second = parse_match_nogs(
            "COG0417@1,COG0417@2,1MVY9@1224,1RMQ1@1236,3XPER@561",
            taxonomy,
        )
        .unwrap();
        assert_eq!(select_best_ogs(&second, taxonomy).unwrap(), vec![3]);
        assert_eq!(nog_annotation_level(&second[3]), "1236|Gammaproteobacteria");

        let not_auto = parse_match_nogs("COG9999@561", taxonomy).unwrap();
        assert!(select_best_ogs(&not_auto, taxonomy).is_none());
    }

    #[test]
    fn annotates_co_orthologs_and_filters_go_and_pfam_annotations() {
        let work = temp_dir("annotate");
        let connection = create_test_db(&work.join("eggnog.db"));
        insert_prot(
            &connection,
            "1000565.SEED",
            Some(SEED_OGS),
            Some("1"),
            Some("shared"),
            Some("P|GO:0000001|IDA,P|GO:0000002|IEA,P|GO:0000003|ND"),
            Some("PF00001,PF00002"),
            Some("ko:K2,ko:K1"),
            Some("1.1.1.1"),
        );
        insert_prot(
            &connection,
            "1000565.COA",
            None,
            None,
            Some("shared"),
            Some("P|GO:0000001|IEA"),
            Some("PF00001"),
            Some("ko:K1"),
            None,
        );
        insert_prot(
            &connection,
            "561.ORTH1",
            None,
            None,
            Some("other"),
            Some("P|GO:0000004|IDA"),
            Some("PF00003"),
            None,
            None,
        );
        insert_prot(
            &connection,
            "561.ORTH2",
            None,
            None,
            Some("other"),
            None,
            Some("PF00004"),
            None,
            None,
        );
        connection
            .execute(
                "INSERT INTO event (i, level, og, side1, side2) VALUES (?1, ?2, ?3, ?4, ?5)",
                params![
                    1,
                    "206389",
                    "2KUD2",
                    "1000565.SEED,1000565.COA",
                    "561.ORTH1,561.ORTH2"
                ],
            )
            .unwrap();
        connection
            .execute(
                "INSERT INTO og (og, level, nm, description, COG_categories) VALUES (?1, ?2, ?3, ?4, ?5)",
                params!["2KUD2", "206389", 0, "deep description", "J"],
            )
            .unwrap();

        let taxonomy = taxonomy().unwrap();
        let nogs = parse_match_nogs(SEED_OGS, taxonomy).unwrap();
        let (members, found) =
            member_orthologs("1000565.SEED", &nogs[nogs.len() - 1..], &connection).unwrap();
        assert!(found);
        assert_eq!(
            members.iter().map(String::as_str).collect::<Vec<_>>(),
            vec!["1000565.COA", "1000565.SEED", "561.ORTH1", "561.ORTH2"]
        );

        let row = annotate_hit("q1", "1000565.SEED", 1e-5, 500.0, &connection, taxonomy)
            .unwrap()
            .expect("seed ortholog should be annotated");
        let fields: Vec<&str> = row.split('\t').collect();
        assert_eq!(fields.len(), 21);
        assert_eq!(fields[0], "q1");
        assert_eq!(fields[1], "1000565.SEED");
        assert_eq!(fields[2], "1e-05");
        assert_eq!(fields[3], "500.0");
        assert_eq!(
            fields[4],
            "COG0012@1|root,COG0012@2|Bacteria,1MVM4@1224|Proteobacteria,2VJ1W@28216|Betaproteobacteria,2KUD2@206389|Rhodocyclales"
        );
        assert_eq!(fields[5], "206389|Rhodocyclales");
        assert_eq!(fields[6], "J");
        assert_eq!(fields[7], "deep description");
        assert_eq!(fields[8], "shared");
        assert_eq!(fields[9], "GO:0000001,GO:0000004");
        assert_eq!(fields[10], "1.1.1.1");
        assert_eq!(fields[11], "ko:K1,ko:K2");
        assert_eq!(fields[12], "-");
        assert_eq!(fields[20], "PF00001");
        assert!(
            annotate_hit("q2", "missing", 0.0, 0.0, &connection, taxonomy)
                .unwrap()
                .is_none()
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn description_lookup_prefers_the_narrowest_valid_entry() {
        let work = temp_dir("description");
        let connection = create_test_db(&work.join("eggnog.db"));
        connection
            .execute(
                "INSERT INTO og (og, level, nm, description, COG_categories) VALUES (?1, ?2, ?3, ?4, ?5)",
                params!["2KUD2", "206389", 0, "N/A", "J"],
            )
            .unwrap();
        connection
            .execute(
                "INSERT INTO og (og, level, nm, description, COG_categories) VALUES (?1, ?2, ?3, ?4, ?5)",
                params!["2VJ1W", "28216", 0, "fallback description", "K"],
            )
            .unwrap();
        let taxonomy = taxonomy().unwrap();
        let nogs = parse_match_nogs(SEED_OGS, taxonomy).unwrap();
        assert_eq!(
            ogs_description(&nogs, &connection).unwrap(),
            (
                Some("K".to_string()),
                Some("fallback description".to_string())
            )
        );
        let _ = fs::remove_dir_all(work);
    }

    #[cfg(unix)]
    #[test]
    #[ignore = "set GNTOOLS_EGGNOG_FIXTURE_DIR to eggNOG-mapper v2.1.14 tests/fixtures"]
    fn matches_the_upstream_v2114_annotation_fixture() {
        use std::os::unix::fs::PermissionsExt;

        let fixture = PathBuf::from(
            std::env::var_os("GNTOOLS_EGGNOG_FIXTURE_DIR")
                .expect("GNTOOLS_EGGNOG_FIXTURE_DIR must point to eggNOG-mapper tests/fixtures"),
        );
        for required in [
            "eggnog.db",
            "eggnog_proteins.dmnd",
            "test_queries.fa",
            "test_output.emapper.annotations",
            "test_output.emapper.seed_orthologs",
        ] {
            assert!(
                fixture.join(required).is_file(),
                "missing fixture file {}",
                fixture.join(required).display()
            );
        }
        let work = temp_dir("upstream");
        let seed_text =
            fs::read_to_string(fixture.join("test_output.emapper.seed_orthologs")).unwrap();
        let hits: Vec<String> = seed_text
            .lines()
            .filter(|line| !line.trim().is_empty())
            .map(|line| {
                let fields: Vec<&str> = line.split('\t').collect();
                format!("{}\t{}\t{}\t{}", fields[0], fields[1], fields[2], fields[3])
            })
            .collect();
        let hits_path = work.join("seed_hits.tsv");
        fs::write(&hits_path, format!("{}\n", hits.join("\n"))).unwrap();
        let quoted_hits = hits_path.to_string_lossy().replace('\'', "'\\''");
        let diamond = work.join("diamond");
        fs::write(
            &diamond,
            format!(
                "#!/bin/sh\nout=\"\"\nwhile [ $# -gt 0 ]; do\n  case \"$1\" in\n    --out) out=\"$2\"; shift 2;;\n    *) shift;;\n  esac\ndone\ncat '{}' > \"$out\"\n",
                quoted_hits
            ),
        )
        .unwrap();
        let mut permissions = fs::metadata(&diamond).unwrap().permissions();
        permissions.set_mode(0o755);
        fs::set_permissions(&diamond, permissions).unwrap();
        let out_dir = work.join("out");
        let work_dir = work.join("work");
        let tmp_dir = work.join("tmp");
        let outcome = annotate_proteins_with_diamond(
            &diamond,
            &fixture.join("test_queries.fa"),
            &fixture,
            &out_dir,
            &work_dir,
            &tmp_dir,
            "test_output",
            1,
            Some(0.001),
            None,
            &mut |_| {},
        )
        .unwrap();
        let actual = fs::read_to_string(&outcome.annotation_path).unwrap();
        let actual_rows: Vec<&str> = actual
            .lines()
            .filter(|line| !line.is_empty() && !line.starts_with('#'))
            .collect();
        let expected = fs::read_to_string(fixture.join("test_output.emapper.annotations")).unwrap();
        let expected_rows: Vec<&str> = expected
            .lines()
            .filter(|line| !line.is_empty() && !line.starts_with('#'))
            .collect();
        assert_eq!(actual_rows, expected_rows);
        let _ = fs::remove_dir_all(work);
    }
}
