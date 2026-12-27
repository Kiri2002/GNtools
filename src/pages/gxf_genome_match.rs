use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};
use std::sync::LazyLock;

use gtk::glib;
use gtk::prelude::*;
use num_bigint::BigInt;
use regex::Regex;

use super::RunState;
use super::gxf_io::{parse_python_bigint, read_gxf_text};
use super::python_numeric::bigint_is_positive;
use super::table_cast::py_splitlines;

static NORMALIZE_PREFIX_RE: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"^(?:chromosome|chrom|chr)[_\-\s]*").unwrap());

const FASTA_EXTENSIONS: &[&str] = &["fa", "fasta", "fna", "faa", "fas", "fsa", "ffn", "frn"];
const GXF_EXTENSIONS: &[&str] = &["gff", "gff2", "gff3", "gtf"];

#[derive(Clone)]
enum InputSource {
    File(PathBuf),
    Paste(String),
}

impl InputSource {
    fn lines(&self) -> Result<Vec<String>, String> {
        match self {
            Self::File(path) => {
                let text = read_gxf_text(path)?;
                Ok(py_splitlines(&text)
                    .into_iter()
                    .map(str::to_string)
                    .collect())
            }
            Self::Paste(text) => Ok(py_splitlines(text)
                .into_iter()
                .map(str::to_string)
                .collect()),
        }
    }

    fn label(&self) -> String {
        match self {
            Self::File(path) => format!("file: {}", path.display()),
            Self::Paste(_) => "pasted text".to_string(),
        }
    }

    fn path(&self) -> Option<&Path> {
        match self {
            Self::File(path) => Some(path),
            Self::Paste(_) => None,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ContentKind {
    Fasta,
    Gxf,
    Unknown,
}

impl ContentKind {
    fn name(self) -> &'static str {
        match self {
            Self::Fasta => "fasta",
            Self::Gxf => "gxf",
            Self::Unknown => "unknown",
        }
    }
}

#[derive(Debug)]
struct GenomeInfo {
    lengths: HashMap<String, BigInt>,
    order: Vec<String>,
    duplicates: usize,
    sequence_count: usize,
    total_length: BigInt,
}

#[derive(Debug)]
struct OutOfRangeExample {
    seqid: String,
    start: BigInt,
    end: BigInt,
    length: BigInt,
    overrun: BigInt,
}

#[derive(Debug)]
struct GxfInfo {
    seqids: HashSet<String>,
    record_count: usize,
    malformed_lines: usize,
    invalid_coordinates: usize,
    out_of_range_count: usize,
    out_of_range_examples: Vec<OutOfRangeExample>,
    max_overrun: BigInt,
}

#[derive(Debug)]
struct MatchAnalysis {
    verdict: &'static str,
    is_match: bool,
    exact_match_count: usize,
    gxf_difference_ids: Vec<String>,
    fasta_difference_ids: Vec<String>,
    normalized_only_match_count: usize,
    normalized_examples: Vec<(String, String)>,
    normalized_missing_ids: Vec<String>,
}

#[derive(Clone, Copy)]
struct FieldMap {
    gxf: &'static str,
    genome: &'static str,
}

fn detect_source_kind(source: &InputSource) -> Result<ContentKind, String> {
    let lines = source.lines()?;
    for line in &lines {
        let stripped = line.trim();
        if stripped.is_empty() || stripped.starts_with('#') {
            continue;
        }
        if stripped.starts_with('>') {
            return Ok(ContentKind::Fasta);
        }
        if line
            .trim_end_matches(|character| character == '\r' || character == '\n')
            .split('\t')
            .count()
            >= 8
        {
            return Ok(ContentKind::Gxf);
        }
        break;
    }
    if let Some(path) = source.path() {
        if let Some(extension) = path
            .extension()
            .and_then(|extension| extension.to_str())
            .map(|extension| extension.to_ascii_lowercase())
        {
            if FASTA_EXTENSIONS.contains(&extension.as_str()) {
                return Ok(ContentKind::Fasta);
            }
            if GXF_EXTENSIONS.contains(&extension.as_str()) {
                return Ok(ContentKind::Gxf);
            }
        }
    }
    Ok(ContentKind::Unknown)
}

fn normalize_id(value: &str) -> String {
    let lowered = value.trim().to_lowercase();
    let mut normalized = NORMALIZE_PREFIX_RE.replace(&lowered, "").into_owned();
    if let Some(value) = super::python_numeric::normalize_python_digits(&normalized) {
        normalized = value;
    }
    normalized
}

fn finalize_genome_sequence(
    current_id: &Option<String>,
    current_length: BigInt,
    lengths: &mut HashMap<String, BigInt>,
    order: &mut Vec<String>,
    duplicates: &mut usize,
) {
    let Some(current_id) = current_id else {
        return;
    };
    if lengths.contains_key(current_id) {
        *duplicates += 1;
    } else {
        lengths.insert(current_id.clone(), current_length);
        order.push(current_id.clone());
    }
}

fn parse_genome(source: &InputSource) -> Result<GenomeInfo, String> {
    let lines = source.lines()?;
    let mut lengths: HashMap<String, BigInt> = HashMap::new();
    let mut order: Vec<String> = Vec::new();
    let mut duplicates = 0usize;
    let mut sequence_count = 0usize;
    let mut current_id: Option<String> = None;
    let mut current_length = BigInt::from(0);
    for raw in &lines {
        let line = raw.trim_end_matches(|character| character == '\r' || character == '\n');
        if line.starts_with('>') {
            finalize_genome_sequence(
                &current_id,
                current_length,
                &mut lengths,
                &mut order,
                &mut duplicates,
            );
            let header = line[1..].trim();
            let next_id = header.split_whitespace().next().unwrap_or("").to_string();
            current_id = Some(next_id);
            current_length = BigInt::from(0);
            sequence_count += 1;
        } else if current_id.is_some() {
            current_length += BigInt::from(
                line.chars()
                    .filter(|character| !character.is_whitespace())
                    .count(),
            );
        }
    }
    finalize_genome_sequence(
        &current_id,
        current_length,
        &mut lengths,
        &mut order,
        &mut duplicates,
    );
    if lengths.is_empty() {
        return Err("No FASTA sequences found in the genome input.".to_string());
    }
    let total_length = lengths.values().sum();
    Ok(GenomeInfo {
        lengths,
        order,
        duplicates,
        sequence_count,
        total_length,
    })
}

fn parse_gxf(
    source: &InputSource,
    genome_lengths: &HashMap<String, BigInt>,
    normalized_genome_lengths: &HashMap<String, BigInt>,
) -> Result<GxfInfo, String> {
    let lines = source.lines()?;
    let mut seqids: HashSet<String> = HashSet::new();
    let mut record_count = 0usize;
    let mut malformed_lines = 0usize;
    let mut invalid_coordinates = 0usize;
    let mut out_of_range_count = 0usize;
    let mut out_of_range_examples: Vec<OutOfRangeExample> = Vec::new();
    let mut max_overrun = BigInt::from(0);
    for raw in &lines {
        let line = raw.trim_end_matches(|character| character == '\r' || character == '\n');
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 8 {
            malformed_lines += 1;
            continue;
        }
        let seqid = columns[0].trim().to_string();
        let Ok(mut start) = parse_python_bigint(columns[3]) else {
            malformed_lines += 1;
            continue;
        };
        let Ok(mut end) = parse_python_bigint(columns[4]) else {
            malformed_lines += 1;
            continue;
        };
        if start > end {
            std::mem::swap(&mut start, &mut end);
        }
        record_count += 1;
        seqids.insert(seqid.clone());
        if !bigint_is_positive(&start) || !bigint_is_positive(&end) {
            invalid_coordinates += 1;
            continue;
        }
        let mut length = genome_lengths.get(&seqid).cloned();
        if length.is_none() {
            length = normalized_genome_lengths
                .get(&normalize_id(&seqid))
                .cloned();
        }
        if let Some(length) = length {
            if end > length {
                out_of_range_count += 1;
                let overrun = &end - &length;
                if overrun > max_overrun {
                    max_overrun = overrun.clone();
                }
                if out_of_range_examples.len() < 10 {
                    out_of_range_examples.push(OutOfRangeExample {
                        seqid,
                        start,
                        end,
                        length,
                        overrun,
                    });
                }
            }
        }
    }
    if record_count == 0 {
        return Err("No GFF3/GTF feature records found in the GXF input.".to_string());
    }
    Ok(GxfInfo {
        seqids,
        record_count,
        malformed_lines,
        invalid_coordinates,
        out_of_range_count,
        out_of_range_examples,
        max_overrun,
    })
}

fn analyze_match(genome: &GenomeInfo, gxf: &GxfInfo) -> MatchAnalysis {
    let genome_ids: HashSet<&str> = genome.lengths.keys().map(String::as_str).collect();
    let mut exact_match_count = 0usize;
    let mut exact_missing = Vec::new();
    for gxf_id in &gxf.seqids {
        if genome_ids.contains(gxf_id.as_str()) {
            exact_match_count += 1;
        } else {
            exact_missing.push(gxf_id.clone());
        }
    }
    exact_missing.sort();
    let fasta_difference_ids: Vec<String> = genome
        .order
        .iter()
        .filter(|genome_id| !gxf.seqids.contains(*genome_id))
        .cloned()
        .collect();

    let mut normalized_genome: HashMap<String, Vec<String>> = HashMap::new();
    for genome_id in &genome.order {
        normalized_genome
            .entry(normalize_id(genome_id))
            .or_default()
            .push(genome_id.clone());
    }
    let mut sorted_gxf_ids: Vec<String> = gxf.seqids.iter().cloned().collect();
    sorted_gxf_ids.sort();
    let mut normalized_match_count = 0usize;
    for gxf_id in &gxf.seqids {
        if normalized_genome.contains_key(&normalize_id(gxf_id)) {
            normalized_match_count += 1;
        }
    }
    let mut normalized_examples = Vec::new();
    let mut normalized_missing_ids = Vec::new();
    for gxf_id in &sorted_gxf_ids {
        let normalized = normalize_id(gxf_id);
        let Some(targets) = normalized_genome.get(&normalized) else {
            normalized_missing_ids.push(gxf_id.clone());
            continue;
        };
        if !genome_ids.contains(gxf_id.as_str()) {
            normalized_examples.push((gxf_id.clone(), targets[0].clone()));
        }
    }
    normalized_missing_ids.sort();

    let is_match = exact_missing.is_empty() && exact_match_count > 0;
    MatchAnalysis {
        verdict: if is_match { "MATCH" } else { "MISMATCH" },
        is_match,
        exact_match_count,
        gxf_difference_ids: exact_missing,
        fasta_difference_ids,
        normalized_only_match_count: normalized_match_count - exact_match_count,
        normalized_examples,
        normalized_missing_ids,
    }
}

fn format_examples(items: &[String]) -> String {
    if items.is_empty() {
        return "(none)".to_string();
    }
    let shown = items
        .iter()
        .take(10)
        .cloned()
        .collect::<Vec<_>>()
        .join(", ");
    if items.len() > 10 {
        format!("{shown}, ... ({} more)", items.len() - 10)
    } else {
        shown
    }
}

fn build_report(
    genome: &GenomeInfo,
    gxf: &GxfInfo,
    genome_source: &InputSource,
    gxf_source: &InputSource,
    field_map: FieldMap,
    analysis: &MatchAnalysis,
) -> String {
    let match_message = if analysis.is_match {
        "Congratulation!\nThe input files are matched."
    } else {
        "Sorry.\nIt seems that these two files are NOT matched."
    };
    let mut lines = vec![
        "# GXF Genome Match Test".to_string(),
        format!("Result: {}", analysis.verdict),
        match_message.to_string(),
        String::new(),
        "Rule: all GXF chromosome IDs must be present in the genome, with at least one shared ID."
            .to_string(),
        String::new(),
        format!("GXF input: {} ({})", gxf_source.label(), field_map.gxf),
        format!(
            "Genome input: {} ({})",
            genome_source.label(),
            field_map.genome
        ),
        format!("Intersection Size: {}", analysis.exact_match_count),
        format!(
            "Difference (GXF - Fasta) Size: {}",
            analysis.gxf_difference_ids.len()
        ),
        format!(
            "Difference (Fasta - GXF) Size: {}",
            analysis.fasta_difference_ids.len()
        ),
        String::new(),
        format!(
            "Genome sequences: {} ({} unique ID(s), {} bp)",
            genome.sequence_count,
            genome.lengths.len(),
            genome.total_length
        ),
        format!(
            "GXF feature records: {} ({} unique sequence ID(s))",
            gxf.record_count,
            gxf.seqids.len()
        ),
    ];
    if !analysis.gxf_difference_ids.is_empty() {
        lines.push(String::new());
        lines.push(format!(
            "GXF IDs not found in the genome: {}",
            format_examples(&analysis.gxf_difference_ids)
        ));
    }
    if !analysis.fasta_difference_ids.is_empty() {
        lines.push(format!(
            "Genome IDs not used by the GXF: {}",
            format_examples(&analysis.fasta_difference_ids)
        ));
    }

    let mut diagnostics = Vec::new();
    if analysis.normalized_only_match_count > 0 {
        diagnostics.push(format!(
            "GXF IDs matching only after normalizing chr prefixes, case and leading zeros: {}",
            analysis.normalized_only_match_count
        ));
    }
    if !analysis.normalized_examples.is_empty() {
        let examples: Vec<String> = analysis
            .normalized_examples
            .iter()
            .map(|(source, target)| format!("{source} -> {target}"))
            .collect();
        diagnostics.push(format!(
            "Normalized ID examples: {}",
            format_examples(&examples)
        ));
    }
    if !analysis.normalized_missing_ids.is_empty() {
        diagnostics.push(format!(
            "GXF IDs still missing after normalization: {} ({})",
            analysis.normalized_missing_ids.len(),
            format_examples(&analysis.normalized_missing_ids)
        ));
    }
    if gxf.out_of_range_count > 0 {
        diagnostics.push(format!(
            "GXF features extending beyond genome sequence lengths: {}",
            gxf.out_of_range_count
        ));
        if !gxf.out_of_range_examples.is_empty() {
            let examples: Vec<String> = gxf
                .out_of_range_examples
                .iter()
                .map(|example| {
                    format!(
                        "{}:{}-{} > {} (overrun {})",
                        example.seqid, example.start, example.end, example.length, example.overrun
                    )
                })
                .collect();
            diagnostics.push(format!(
                "Out-of-range examples: {}",
                format_examples(&examples)
            ));
        }
        diagnostics.push(format!(
            "Maximum coordinate overrun: {} bp",
            gxf.max_overrun
        ));
    }
    if gxf.malformed_lines > 0 {
        diagnostics.push(format!(
            "Malformed GXF lines skipped: {}",
            gxf.malformed_lines
        ));
    }
    if gxf.invalid_coordinates > 0 {
        diagnostics.push(format!(
            "GXF features with invalid coordinates skipped: {}",
            gxf.invalid_coordinates
        ));
    }
    if genome.duplicates > 0 {
        diagnostics.push(format!(
            "Duplicate genome sequence IDs: {}",
            genome.duplicates
        ));
    }
    if !diagnostics.is_empty() {
        lines.push(String::new());
        lines.push(
            "Additional diagnostics (informational; they do not change the TBtools match result above):"
                .to_string(),
        );
        lines.extend(diagnostics);
    }
    let mut text = lines.join("\n");
    text.push('\n');
    text
}

fn analyze_sources(
    gxf_source: &InputSource,
    genome_source: &InputSource,
    field_map: FieldMap,
) -> Result<(String, String), String> {
    let genome = parse_genome(genome_source)?;
    let mut normalized_genome_lengths = HashMap::new();
    for genome_id in &genome.order {
        normalized_genome_lengths.insert(
            normalize_id(genome_id),
            genome.lengths.get(genome_id).cloned().unwrap_or_default(),
        );
    }
    let gxf = parse_gxf(gxf_source, &genome.lengths, &normalized_genome_lengths)?;
    let analysis = analyze_match(&genome, &gxf);
    let report = build_report(
        &genome,
        &gxf,
        genome_source,
        gxf_source,
        field_map,
        &analysis,
    );
    let summary = format!(
        "[GXFMatch] Finished: {} (GXF records={}, GXF IDs={}, genome sequences={}, intersection={}, GXF-Fasta={}, Fasta-GXF={}, out-of-range features={}).",
        analysis.verdict,
        gxf.record_count,
        gxf.seqids.len(),
        genome.lengths.len(),
        analysis.exact_match_count,
        analysis.gxf_difference_ids.len(),
        analysis.fasta_difference_ids.len(),
        gxf.out_of_range_count
    );
    Ok((summary, report))
}

fn read_input(
    notebook: &gtk::Notebook,
    entry: &gtk::Entry,
    source_view: &gtk::TextView,
    label: &str,
) -> Result<InputSource, String> {
    if notebook.current_page() == Some(0) {
        let path = entry.text().trim().to_string();
        if path.is_empty() || !Path::new(&path).is_file() {
            return Err(format!(
                "{label} file not found: {}",
                if path.is_empty() { "(not set)" } else { &path }
            ));
        }
        return Ok(InputSource::File(PathBuf::from(path)));
    }
    let buffer = source_view.buffer();
    let text = buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string();
    if text.trim().is_empty() {
        return Err(format!("{label} Paste Input is empty."));
    }
    Ok(InputSource::Paste(text))
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GXF Genome Match Test page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let gxf_notebook = widget::<gtk::Notebook>(builder, "gxf_notebook")?;
    let gxf_entry = widget::<gtk::Entry>(builder, "gxf_entry")?;
    let gxf_browse_btn = widget::<gtk::Button>(builder, "gxf_browse_btn")?;
    let gxf_textview = widget::<gtk::TextView>(builder, "gxf_textview")?;
    let genome_notebook = widget::<gtk::Notebook>(builder, "genome_notebook")?;
    let genome_entry = widget::<gtk::Entry>(builder, "genome_entry")?;
    let genome_browse_btn = widget::<gtk::Button>(builder, "genome_browse_btn")?;
    let genome_textview = widget::<gtk::TextView>(builder, "genome_textview")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_file_chooser(&gxf_browse_btn, &gxf_entry, window, "Select Input GXF File");
    bind_file_chooser(
        &genome_browse_btn,
        &genome_entry,
        window,
        "Select Input Genome FASTA File",
    );
    attach_drop(&gxf_entry);
    attach_drop(&genome_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    let gxf_notebook_for_run = gxf_notebook.clone();
    let gxf_entry_for_run = gxf_entry.clone();
    let gxf_textview_for_run = gxf_textview.clone();
    let genome_notebook_for_run = genome_notebook.clone();
    let genome_entry_for_run = genome_entry.clone();
    let genome_textview_for_run = genome_textview.clone();
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    run_button.connect_clicked(move |_| {
        let first = match read_input(
            &gxf_notebook_for_run,
            &gxf_entry_for_run,
            &gxf_textview_for_run,
            "GXF input",
        ) {
            Ok(source) => source,
            Err(error) => {
                append_log(&log_for_run, &format!("[GXFMatch] Error: {error}"));
                return;
            }
        };
        let second = match read_input(
            &genome_notebook_for_run,
            &genome_entry_for_run,
            &genome_textview_for_run,
            "Genome input",
        ) {
            Ok(source) => source,
            Err(error) => {
                append_log(&log_for_run, &format!("[GXFMatch] Error: {error}"));
                return;
            }
        };
        let first_kind = match detect_source_kind(&first) {
            Ok(kind) => kind,
            Err(error) => {
                append_log(&log_for_run, &format!("[GXFMatch] Error: {error}"));
                return;
            }
        };
        let second_kind = match detect_source_kind(&second) {
            Ok(kind) => kind,
            Err(error) => {
                append_log(&log_for_run, &format!("[GXFMatch] Error: {error}"));
                return;
            }
        };
        let (gxf_source, genome_source, field_map, swapped) =
            match (first_kind, second_kind) {
                (ContentKind::Gxf, ContentKind::Fasta) => (
                    first,
                    second,
                    FieldMap {
                        gxf: "field 1",
                        genome: "field 2",
                    },
                    false,
                ),
                (ContentKind::Fasta, ContentKind::Gxf) => (
                    second,
                    first,
                    FieldMap {
                        gxf: "field 2",
                        genome: "field 1",
                    },
                    true,
                ),
                _ => {
                    append_log(
                        &log_for_run,
                        &format!(
                            "[GXFMatch] Error: could not detect one GXF and one genome FASTA input (field 1={}, field 2={}).",
                            first_kind.name(),
                            second_kind.name()
                        ),
                    );
                    return;
                }
            };
        let mut start_line = format!(
            "[GXFMatch] Starting: GXF={} ({}), genome={} ({})",
            gxf_source.label(),
            field_map.gxf,
            genome_source.label(),
            field_map.genome
        );
        if swapped {
            start_line.push_str(" [field order auto-detected/swapped]");
        }
        append_log(&log_for_run, &start_line);

        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        state.run(
            move || analyze_sources(&gxf_source, &genome_source, field_map),
            move |outcome| match outcome {
                Ok((summary, report)) => {
                    append_log(&log_for_done, &summary);
                    set_result(&result_for_done, &report);
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[GXFMatch] Error: {error}"));
                }
            },
        );
    });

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

fn attach_drop(entry: &gtk::Entry) {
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
        if path.is_dir() {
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
    title: &'static str,
) {
    super::file_chooser::bind_entry_chooser(
        button,
        entry,
        window,
        super::file_chooser::ChooserMode::Open,
        title,
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
        std::env::temp_dir().join(format!(
            "gntools-rs-gxf-match-{}-{}-{}",
            std::process::id(),
            id,
            name
        ))
    }

    fn paste(text: &str) -> InputSource {
        InputSource::Paste(text.to_string())
    }

    #[test]
    fn match_reports_and_summaries_match_python() {
        let field_map = FieldMap {
            gxf: "field 1",
            genome: "field 2",
        };
        let (summary, report) = analyze_sources(
            &paste(include_str!(
                "../../tests/fixtures/gxf_genome_match/match.gxf.txt"
            )),
            &paste(include_str!(
                "../../tests/fixtures/gxf_genome_match/match.genome.txt"
            )),
            field_map,
        )
        .unwrap();
        assert_eq!(
            report,
            include_str!("../../tests/fixtures/gxf_genome_match/match.report.txt")
        );
        assert_eq!(
            format!("{summary}\n"),
            include_str!("../../tests/fixtures/gxf_genome_match/match.summary.txt")
        );

        let (summary, report) = analyze_sources(
            &paste(include_str!(
                "../../tests/fixtures/gxf_genome_match/mismatch.gxf.txt"
            )),
            &paste(include_str!(
                "../../tests/fixtures/gxf_genome_match/mismatch.genome.txt"
            )),
            field_map,
        )
        .unwrap();
        assert_eq!(
            report,
            include_str!("../../tests/fixtures/gxf_genome_match/mismatch.report.txt")
        );
        assert_eq!(
            format!("{summary}\n"),
            include_str!("../../tests/fixtures/gxf_genome_match/mismatch.summary.txt")
        );
    }

    #[test]
    fn detection_normalization_examples_and_errors_match_python() {
        let fasta = paste(">chr1\nACGT\n");
        assert_eq!(detect_source_kind(&fasta).unwrap(), ContentKind::Fasta);
        let gxf = paste("chr1\t.\tgene\t1\t2\t.\t+\t.\tID=x\n");
        assert_eq!(detect_source_kind(&gxf).unwrap(), ContentKind::Gxf);
        let unknown = paste("# only comment\n");
        assert_eq!(detect_source_kind(&unknown).unwrap(), ContentKind::Unknown);

        let root = temp_path("extensions");
        std::fs::create_dir_all(&root).unwrap();
        let fasta_file = root.join("genome.fa");
        std::fs::write(&fasta_file, "not fasta content\n").unwrap();
        assert_eq!(
            detect_source_kind(&InputSource::File(fasta_file)).unwrap(),
            ContentKind::Fasta
        );
        let gxf_file = root.join("input.gff3");
        std::fs::write(&gxf_file, "not gxf content\n").unwrap();
        assert_eq!(
            detect_source_kind(&InputSource::File(gxf_file)).unwrap(),
            ContentKind::Gxf
        );
        let _ = std::fs::remove_dir_all(root);

        let cases = [
            ("chr1", "1"),
            ("CHR_001", "1"),
            ("chromosome-5", "5"),
            ("chr X", "x"),
            ("Chr 001", "1"),
            ("scaffold2", "scaffold2"),
            ("000", "0"),
            ("chr", ""),
            ("", ""),
            ("  chr_00012  ", "12"),
            ("chr１２", "12"),
        ];
        for (input, expected) in cases {
            assert_eq!(normalize_id(input), expected);
        }
        let items: Vec<String> = (1..=12).map(|value| value.to_string()).collect();
        assert_eq!(
            format_examples(&items),
            "1, 2, 3, 4, 5, 6, 7, 8, 9, 10, ... (2 more)"
        );

        assert_eq!(
            parse_genome(&paste("")).unwrap_err(),
            "No FASTA sequences found in the genome input."
        );
        let genome = parse_genome(&paste(">chr1\nA\n")).unwrap();
        assert_eq!(
            parse_gxf(&paste("# only comment\n"), &genome.lengths, &HashMap::new()).unwrap_err(),
            "No GFF3/GTF feature records found in the GXF input."
        );
    }

    #[test]
    fn huge_gxf_coordinates_report_exact_overruns() {
        let huge = "340282366920938463463374607431768211456";
        let field_map = FieldMap {
            gxf: "field 1",
            genome: "field 2",
        };
        let (_, report) = analyze_sources(
            &paste(&format!("chr1\tsrc\tgene\t1\t{huge}\t.\t+\t.\tID=g1\n")),
            &paste(">chr1\nACGT\n"),
            field_map,
        )
        .unwrap();
        let overrun = (crate::pages::python_numeric::parse_python_bigint(huge).unwrap()
            - BigInt::from(4))
        .to_string();
        assert!(report.contains(&format!("chr1:1-{huge} > 4 (overrun {overrun})")));
        assert!(report.contains(&format!("Maximum coordinate overrun: {overrun} bp")));
    }
}
