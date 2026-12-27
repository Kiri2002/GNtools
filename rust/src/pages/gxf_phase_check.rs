use std::collections::HashMap;
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::gxf_io::{
    GxfRecord, GxfType, detect_gxf_type, gtf_to_gff, parse_gxf_records, parse_python_int,
    read_gxf_text, write_records,
};
use super::sequence_manipulate::python_abspath;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum PhaseStatus {
    Valid,
    Corrected,
    InvalidLength,
    Uncorrectable,
}

impl PhaseStatus {
    fn description(self, total_length: i64) -> String {
        match self {
            Self::Valid => "All CDS phases are correct".to_string(),
            Self::Corrected => "Phase errors corrected".to_string(),
            Self::InvalidLength => {
                format!("Total CDS length ({total_length}) is not divisible by 3")
            }
            Self::Uncorrectable => "Phase errors cannot be corrected".to_string(),
        }
    }

    fn problematic(self) -> bool {
        matches!(self, Self::InvalidLength | Self::Uncorrectable)
    }

    fn valid(self) -> bool {
        matches!(self, Self::Valid | Self::Corrected)
    }
}

#[derive(Debug, Clone)]
struct Cds {
    start: i64,
    end: i64,
    phase: i64,
    cds_id: String,
}

impl Cds {
    fn length(&self) -> i64 {
        self.end - self.start + 1
    }

    fn missing_phase(&self) -> bool {
        self.phase == -1
    }
}

struct Transcript {
    strand: String,
    cds: Vec<Cds>,
}

impl Transcript {
    fn ordered_indices(&self) -> Vec<usize> {
        let mut indices: Vec<usize> = (0..self.cds.len()).collect();
        if self.strand == "-" {
            indices.sort_by(|left, right| self.cds[*right].end.cmp(&self.cds[*left].end));
        } else {
            indices.sort_by(|left, right| self.cds[*left].start.cmp(&self.cds[*right].start));
        }
        indices
    }

    fn total_length(&self) -> i64 {
        self.cds.iter().map(Cds::length).sum()
    }
}

struct PhaseResult {
    status: PhaseStatus,
    problems: Vec<String>,
    corrections: Vec<String>,
    total_length: i64,
}

impl PhaseResult {
    fn new(status: PhaseStatus, total_length: i64) -> Self {
        Self {
            status,
            problems: Vec::new(),
            corrections: Vec::new(),
            total_length,
        }
    }

    fn problematic(&self) -> bool {
        self.status.problematic()
    }

    fn valid(&self) -> bool {
        self.status.valid()
    }
}

#[derive(Debug)]
struct PhaseStats {
    gxf_type: GxfType,
    transcripts: usize,
    valid: usize,
    problematic: usize,
    corrected: usize,
    corrected_records: usize,
    problem_records: usize,
    corrected_path: String,
    problems_path: String,
    report_path: String,
    summary_path: String,
}

fn attribute_values<'a>(record: &'a GxfRecord, key: &str) -> Option<&'a [String]> {
    record
        .attributes
        .iter()
        .find(|(attribute_key, _)| attribute_key == key)
        .map(|(_, values)| values.as_slice())
}

fn first_attr(record: &GxfRecord, key: &str) -> Option<String> {
    attribute_values(record, key)
        .and_then(|values| values.first())
        .cloned()
}

fn strand(record: &GxfRecord) -> String {
    match record.strand.chars().next() {
        Some(character @ ('+' | '-')) => character.to_string(),
        _ => "+".to_string(),
    }
}

fn parse_phase(value: &str) -> i64 {
    let trimmed = value.trim();
    if value == "." || trimmed.is_empty() {
        return -1;
    }
    match parse_python_int(trimmed) {
        Ok(phase) if (0..=2).contains(&phase) => phase,
        _ => -1,
    }
}

fn cds_id(record: &GxfRecord) -> String {
    if let Some(value) = first_attr(record, "ID").filter(|value| !value.is_empty()) {
        return value;
    }
    format!("{}:{}-{}", record.chr, record.start, record.end)
}

fn associated_transcript(record: &GxfRecord) -> Option<String> {
    let key = match record.feature.as_str() {
        "mRNA" | "transcript" => "ID",
        "CDS" | "exon" | "UTR" | "five_prime_UTR" | "three_prime_UTR" | "5_prime_utr"
        | "3_prime_utr" | "start_codon" | "stop_codon" => "Parent",
        _ => return None,
    };
    first_attr(record, key).filter(|value| !value.is_empty())
}

fn expected_phases(transcript: &Transcript, ordered: &[usize]) -> Vec<i64> {
    let mut phases = Vec::with_capacity(ordered.len());
    let mut cumulative = 0i64;
    for (index, &cds_index) in ordered.iter().enumerate() {
        if index == 0 {
            phases.push(0);
        } else {
            let remainder = cumulative % 3;
            phases.push(if remainder == 0 { 0 } else { 3 - remainder });
        }
        cumulative += transcript.cds[cds_index].length();
    }
    phases
}

fn validate_transcript(transcript: &Transcript) -> PhaseResult {
    if transcript.cds.is_empty() {
        let mut result = PhaseResult::new(PhaseStatus::InvalidLength, 0);
        result
            .problems
            .push("Transcript has no CDS features".to_string());
        return result;
    }
    let total = transcript.total_length();
    if total % 3 != 0 {
        let mut result = PhaseResult::new(PhaseStatus::InvalidLength, total);
        result
            .problems
            .push(format!("Total CDS length ({total}) is not divisible by 3"));
        return result;
    }
    let ordered = transcript.ordered_indices();
    let expected = expected_phases(transcript, &ordered);
    let mut result = PhaseResult::new(PhaseStatus::Valid, total);
    let mut has_errors = false;
    for (&cds_index, want) in ordered.iter().zip(expected) {
        let cds = &transcript.cds[cds_index];
        if cds.missing_phase() {
            has_errors = true;
            result.problems.push(format!(
                "CDS {}: missing phase information, expected {want} (position {}-{})",
                cds.cds_id, cds.start, cds.end
            ));
            result.corrections.push(format!(
                "CDS {}: set phase to {want} (was missing)",
                cds.cds_id
            ));
        } else if cds.phase != want {
            has_errors = true;
            result.problems.push(format!(
                "CDS {}: expected phase {want}, found {} (position {}-{})",
                cds.cds_id, cds.phase, cds.start, cds.end
            ));
            result.corrections.push(format!(
                "CDS {}: corrected phase from {} to {want}",
                cds.cds_id, cds.phase
            ));
        }
    }
    if has_errors {
        result.status = PhaseStatus::Corrected;
    }
    result
}

fn correct_transcript(transcript: &mut Transcript) -> PhaseResult {
    let result = validate_transcript(transcript);
    if result.status != PhaseStatus::Corrected {
        return result;
    }
    let ordered = transcript.ordered_indices();
    let expected = expected_phases(transcript, &ordered);
    for (&cds_index, want) in ordered.iter().zip(expected) {
        transcript.cds[cds_index].phase = want;
    }
    result
}

fn write_details(writer: &mut String, transcript_id: &str, result: &PhaseResult) {
    writer.push_str(&format!("Transcript ID: {transcript_id}\n"));
    writer.push_str(&format!(
        "Status: {}\n",
        result.status.description(result.total_length)
    ));
    writer.push_str(&format!("Total CDS Length: {} bp\n", result.total_length));
    if !result.problems.is_empty() {
        writer.push_str("Problems Found:\n");
        for problem in &result.problems {
            writer.push_str(&format!("  - {problem}\n"));
        }
    }
    if !result.corrections.is_empty() {
        writer.push_str("Corrections Applied:\n");
        for correction in &result.corrections {
            writer.push_str(&format!("  - {correction}\n"));
        }
    }
}

fn result_counts(
    results: &HashMap<String, PhaseResult>,
) -> (usize, usize, usize, usize, usize, usize) {
    let total = results.len();
    let valid = results.values().filter(|result| result.valid()).count();
    let problematic = results
        .values()
        .filter(|result| result.problematic())
        .count();
    let corrected = results
        .values()
        .filter(|result| result.status == PhaseStatus::Corrected)
        .count();
    let invalid = results
        .values()
        .filter(|result| result.status == PhaseStatus::InvalidLength)
        .count();
    let uncorrectable = results
        .values()
        .filter(|result| result.status == PhaseStatus::Uncorrectable)
        .count();
    (total, valid, problematic, corrected, invalid, uncorrectable)
}

fn write_report(
    path: &Path,
    results: &HashMap<String, PhaseResult>,
    order: &[String],
    stamp: Option<&str>,
) -> Result<(), String> {
    let (total, valid, problematic, corrected, invalid, uncorrectable) = result_counts(results);
    let stamp = stamp.map(str::to_string).unwrap_or_else(local_timestamp);
    let mut content = String::new();
    content.push_str("# GFF3/GTF CDS Phase Correction Report\n");
    content.push_str(&format!("# Generated on: {stamp}\n"));
    content.push_str(&format!(
        "# Report File: {}\n",
        python_abspath(path).display()
    ));
    content.push_str("\n## Summary Statistics\n======================\n\n");
    content.push_str(&format!("Total Transcripts Processed: {total}\n"));
    if total == 0 {
        let mut file = File::create(path).map_err(|error| error.to_string())?;
        file.write_all(content.as_bytes())
            .map_err(|error| error.to_string())?;
        file.flush().map_err(|error| error.to_string())?;
        return Err("division by zero".to_string());
    }
    content.push_str(&format!(
        "Valid Transcripts: {valid} ({:.2}%)\n",
        100.0 * valid as f64 / total as f64
    ));
    content.push_str(&format!(
        "Problematic Transcripts: {problematic} ({:.2}%)\n",
        100.0 * problematic as f64 / total as f64
    ));
    content.push_str("\nBreakdown by Status:\n");
    content.push_str(&format!(
        "- Valid (no changes needed): {}\n",
        valid - corrected
    ));
    content.push_str(&format!("- Corrected (phase errors fixed): {corrected}\n"));
    content.push_str(&format!(
        "- Invalid Length (CDS length not divisible by 3): {invalid}\n"
    ));
    content.push_str(&format!(
        "- Uncorrectable (phase errors could not be fixed): {uncorrectable}\n"
    ));
    content.push_str("\n## Detailed Results\n===================\n\n");
    content.push_str("### Problematic Transcripts\n----------------------------\n\n");
    let mut found = false;
    for transcript_id in order {
        let result = &results[transcript_id];
        if !result.problematic() {
            continue;
        }
        found = true;
        write_details(&mut content, transcript_id, result);
        content.push('\n');
    }
    if !found {
        content.push_str("No problematic transcripts found.\n\n");
    }
    content.push_str("### Corrected Transcripts\n-------------------------\n\n");
    found = false;
    for transcript_id in order {
        let result = &results[transcript_id];
        if result.status != PhaseStatus::Corrected {
            continue;
        }
        found = true;
        write_details(&mut content, transcript_id, result);
        content.push('\n');
    }
    if !found {
        content.push_str("No transcripts required phase corrections.\n\n");
    }
    let mut file = File::create(path).map_err(|error| error.to_string())?;
    file.write_all(content.as_bytes())
        .map_err(|error| error.to_string())?;
    file.flush().map_err(|error| error.to_string())?;
    Ok(())
}

fn write_summary(
    path: &Path,
    results: &HashMap<String, PhaseResult>,
    order: &[String],
) -> Result<(), String> {
    let mut content = String::from(
        "# Problematic Transcript IDs\n# One transcript ID per line\n# Format: TranscriptID\\tProblemDescription\n\n",
    );
    for transcript_id in order {
        let result = &results[transcript_id];
        if !result.problematic() {
            continue;
        }
        content.push_str(&format!(
            "{transcript_id}\t{}\n",
            result.status.description(result.total_length)
        ));
    }
    let mut file = File::create(path).map_err(|error| error.to_string())?;
    file.write_all(content.as_bytes())
        .map_err(|error| error.to_string())?;
    file.flush().map_err(|error| error.to_string())?;
    Ok(())
}

fn local_timestamp() -> String {
    match glib::DateTime::now_local() {
        Ok(date_time) => date_time
            .format("%Y-%m-%d %H:%M:%S")
            .map(|value| value.to_string())
            .unwrap_or_default(),
        Err(_) => String::new(),
    }
}

fn phase_check_inner(
    input_path: &Path,
    out_dir: &str,
    stamp: Option<&str>,
) -> Result<PhaseStats, String> {
    let text = read_gxf_text(input_path)?;
    let Some(gxf_type) = detect_gxf_type(&text) else {
        return Err("Cannot decide whether the input file is GFF3 or GTF format.".to_string());
    };
    let is_gtf = gxf_type == GxfType::Gtf;
    let mut records = parse_gxf_records(&text, gxf_type)?;
    if is_gtf {
        for record in &mut records {
            gtf_to_gff(record);
        }
    }

    let mut transcripts: HashMap<String, Transcript> = HashMap::new();
    let mut transcript_order: Vec<String> = Vec::new();
    for record in &records {
        if record.feature != "CDS" {
            continue;
        }
        let Some(parent) = first_attr(record, "Parent").filter(|value| !value.is_empty()) else {
            continue;
        };
        if !transcripts.contains_key(&parent) {
            transcript_order.push(parent.clone());
            transcripts.insert(
                parent.clone(),
                Transcript {
                    strand: strand(record),
                    cds: Vec::new(),
                },
            );
        }
        let (start, end) = match (
            parse_python_int(&record.start),
            parse_python_int(&record.end),
        ) {
            (Ok(start), Ok(end)) => (start, end),
            _ => (0, 0),
        };
        let cds = Cds {
            start,
            end,
            phase: parse_phase(&record.phase),
            cds_id: cds_id(record),
        };
        transcripts.get_mut(&parent).unwrap().cds.push(cds);
    }

    let mut results: HashMap<String, PhaseResult> = HashMap::new();
    let mut results_order: Vec<String> = Vec::new();
    for transcript_id in &transcript_order {
        let result = correct_transcript(transcripts.get_mut(transcript_id).unwrap());
        results.insert(transcript_id.clone(), result);
        results_order.push(transcript_id.clone());
    }

    let base = input_stem(input_path);
    let out_dir_path = Path::new(out_dir);
    let corrected_path = out_dir_path.join(format!("{base}_corrected.gff3"));
    let problems_path = out_dir_path.join(format!("{base}_problems.gff3"));
    let report_path = out_dir_path.join(format!("{base}_report.txt"));
    let summary_path = out_dir_path.join(format!("{base}_problematic_summary.txt"));

    let mut corrected_records = Vec::new();
    let mut problem_records = Vec::new();
    for mut record in records {
        let transcript_id = associated_transcript(&record);
        let result = transcript_id
            .as_ref()
            .and_then(|transcript_id| results.get(transcript_id));
        let problematic = result.is_some_and(PhaseResult::problematic);
        if record.feature == "CDS" {
            if let Some(result) = result {
                if result.status == PhaseStatus::Corrected {
                    let transcript_id = transcript_id.as_ref().unwrap();
                    let transcript = transcripts.get(transcript_id).unwrap();
                    let target = cds_id(&record);
                    for cds_index in transcript.ordered_indices() {
                        let cds = &transcript.cds[cds_index];
                        if cds.cds_id == target {
                            record.phase = cds.phase.to_string();
                            break;
                        }
                    }
                }
            }
        }
        if problematic {
            problem_records.push(record);
        } else {
            corrected_records.push(record);
        }
    }

    write_records(&corrected_path, &corrected_records, gxf_type, false, true)?;
    write_records(&problems_path, &problem_records, gxf_type, false, true)?;
    write_report(&report_path, &results, &results_order, stamp)?;
    write_summary(&summary_path, &results, &results_order)?;

    let (transcripts_count, valid, problematic, corrected, _, _) = result_counts(&results);
    Ok(PhaseStats {
        gxf_type,
        transcripts: transcripts_count,
        valid,
        problematic,
        corrected,
        corrected_records: corrected_records.len(),
        problem_records: problem_records.len(),
        corrected_path: corrected_path.to_string_lossy().into_owned(),
        problems_path: problems_path.to_string_lossy().into_owned(),
        report_path: report_path.to_string_lossy().into_owned(),
        summary_path: summary_path.to_string_lossy().into_owned(),
    })
}

fn phase_check(input_path: &Path, out_dir: &str) -> Result<PhaseStats, String> {
    phase_check_inner(input_path, out_dir, None)
}

#[cfg(test)]
fn phase_check_with_stamp(
    input_path: &Path,
    out_dir: &str,
    stamp: &str,
) -> Result<PhaseStats, String> {
    phase_check_inner(input_path, out_dir, Some(stamp))
}

fn input_stem(input: &Path) -> String {
    input
        .file_stem()
        .map(|stem| stem.to_string_lossy().into_owned())
        .unwrap_or_default()
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GXF Phase Check page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    Folder,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_gxf_entry")?;
    let input_browse_btn = widget::<gtk::Button>(builder, "input_gxf_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_dir_entry")?;
    let output_browse_btn = widget::<gtk::Button>(builder, "output_dir_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_file_chooser(
        &input_browse_btn,
        &input_entry,
        window,
        ChooserMode::OpenFile,
        "Select Input GFF3/GTF File",
    );
    bind_file_chooser(
        &output_browse_btn,
        &output_entry,
        window,
        ChooserMode::Folder,
        "Select Output Directory",
    );
    attach_input_drop(&input_entry);
    attach_output_drop(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_entry_for_run = input_entry.clone();
    let output_entry_for_run = output_entry.clone();
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    run_button.connect_clicked(move |_| {
        let in_path = input_entry_for_run.text().trim().to_string();
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_for_run,
                &format!(
                    "[GXFPhase] Error: input GXF file not found: {}",
                    if in_path.is_empty() {
                        "(not set)"
                    } else {
                        &in_path
                    }
                ),
            );
            return;
        }
        let out_entry = output_entry_for_run.text().trim().to_string();
        let out_dir = if out_entry.is_empty() {
            Path::new(&in_path)
                .parent()
                .filter(|path| !path.as_os_str().is_empty())
                .unwrap_or_else(|| Path::new("."))
                .to_string_lossy()
                .into_owned()
        } else {
            out_entry
        };
        if !Path::new(&out_dir).is_dir() {
            append_log(
                &log_for_run,
                &format!("[GXFPhase] Error: output directory not found: {out_dir}"),
            );
            return;
        }

        append_log(
            &log_for_run,
            &format!("[GXFPhase] Starting: {in_path} -> {out_dir}"),
        );
        append_log(
            &log_for_run,
            "[GXFPhase] Corrected CDS phases go to <input>_corrected.gff3; problematic transcripts to <input>_problems.gff3.",
        );

        let input_for_worker = PathBuf::from(&in_path);
        let out_dir_for_worker = out_dir.clone();
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        let input_for_done = in_path;
        let output_for_done = out_dir;
        state.run(
            move || phase_check(&input_for_worker, &out_dir_for_worker),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(
                        &log_for_done,
                        &format!(
                            "[GXFPhase] Finished: {} transcript(s), {} valid, {} problematic, {} corrected.",
                            stats.transcripts, stats.valid, stats.problematic, stats.corrected
                        ),
                    );
                    for path in [
                        &stats.corrected_path,
                        &stats.problems_path,
                        &stats.report_path,
                        &stats.summary_path,
                    ] {
                        append_log(&log_for_done, &format!("[GXFPhase] Output: {path}"));
                    }
                    set_result(
                        &result_for_done,
                        &format!(
                            "# GXF Phase Check\nInput: {input_for_done}\nOutput directory: {output_for_done}\nInput format: {}\nTranscripts: {}\nValid: {}\nCorrected: {}\nProblematic: {}\nRecords written to _corrected: {}\nRecords written to _problems: {}\n\nFiles:\n  {}\n  {}\n  {}\n  {}\n",
                            stats.gxf_type.name(),
                            stats.transcripts,
                            stats.valid,
                            stats.corrected,
                            stats.problematic,
                            stats.corrected_records,
                            stats.problem_records,
                            stats.corrected_path,
                            stats.problems_path,
                            stats.report_path,
                            stats.summary_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[GXFPhase] Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# GXF Phase Check\n\nError:\n{error}\n"),
                    );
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

fn attach_input_drop(entry: &gtk::Entry) {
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

fn attach_output_drop(entry: &gtk::Entry) {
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
        drop_entry.set_text(&path.to_string_lossy());
        true
    });
    entry.add_controller(target);
}

fn bind_file_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    mode: ChooserMode,
    title: &'static str,
) {
    let entry = entry.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title(title);
        dialog.set_modal(true);
        let entry = entry.clone();
        let apply = move |file: gio::File| {
            if let Some(path) = file.path() {
                entry.set_text(&path.to_string_lossy());
            }
        };
        match mode {
            ChooserMode::OpenFile => {
                dialog.open(Some(&window), None::<&gio::Cancellable>, move |result| {
                    if let Ok(file) = result {
                        apply(file);
                    }
                });
            }
            ChooserMode::Folder => {
                dialog.select_folder(Some(&window), None::<&gio::Cancellable>, move |result| {
                    if let Ok(file) = result {
                        apply(file);
                    }
                });
            }
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);
    const STAMP: &str = "2026-01-02 03:04:05";

    fn temp_path(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-gxf-phase-check-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn run(name: &str, gxf: &str) -> (PathBuf, PhaseStats) {
        let root = temp_path(name);
        std::fs::create_dir_all(&root).unwrap();
        let input_path = root.join("input.gxf");
        std::fs::write(&input_path, gxf).unwrap();
        let out_dir = root.join("out");
        std::fs::create_dir_all(&out_dir).unwrap();
        let stats = phase_check_with_stamp(&input_path, &out_dir.to_string_lossy(), STAMP).unwrap();
        (root, stats)
    }

    fn normalize_report(path: &str, text: &str) -> String {
        let line = format!(
            "# Report File: {}\n",
            python_abspath(Path::new(path)).display()
        );
        text.replace(&line, "# Report File: <REPORT>\n")
    }

    #[test]
    fn phase_helpers_match_python() {
        assert_eq!(parse_phase("."), -1);
        assert_eq!(parse_phase(""), -1);
        assert_eq!(parse_phase("  "), -1);
        assert_eq!(parse_phase("abc"), -1);
        assert_eq!(parse_phase("3"), -1);
        assert_eq!(parse_phase("-1"), -1);
        assert_eq!(parse_phase(" 1 "), 1);
        assert_eq!(parse_phase("+2"), 2);
        assert_eq!(parse_phase("00"), 0);
    }

    #[test]
    fn phase_check_outputs_and_reports_match_python() {
        let (root, stats) = run(
            "mixed",
            "# comment\nchr1\tsrc\tgene\t1\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tregion\t1\t10\t.\t+\t.\tID=r1\nchr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t1\t300\t.\t+\t.\tID=e1;Parent=t1\nchr1\tsrc\tCDS\t1\t99\t.\t+\t0\tID=c1;Parent=t1\nchr1\tsrc\tmRNA\t400\t700\t.\t+\t.\tID=t2;Parent=g1\nchr1\tsrc\texon\t400\t700\t.\t+\t.\tID=e2;Parent=t2\nchr1\tsrc\tCDS\t400\t498\t.\t+\t0\tID=c2;Parent=t2\nchr1\tsrc\tCDS\t499\t597\t.\t+\t1\tID=c3;Parent=t2\nchr1\tsrc\tmRNA\t800\t1000\t.\t-\t.\tID=t3;Parent=g1\nchr1\tsrc\tfive_prime_UTR\t800\t900\t.\t-\t.\tID=u3;Parent=t3\nchr1\tsrc\texon\t800\t1000\t.\t-\t.\tID=e3;Parent=t3\nchr1\tsrc\tCDS\t800\t899\t.\t-\t0\tID=d1;Parent=t3\nchr1\tsrc\tmRNA\t1200\t1500\t.\t+\t.\tID=t4;Parent=g1\nchr1\tsrc\texon\t1200\t1500\t.\t+\t.\tID=e4;Parent=t4\nchr1\tsrc\tCDS\t1200\t1298\t.\t+\t.\tParent=t4\nchr1\tsrc\tmRNA\t1600\t1800\t.\t-\t.\tID=tm;Parent=g1\nchr1\tsrc\tCDS\t1601\t1650\t.\t-\t2\tID=dm1;Parent=tm\nchr1\tsrc\tCDS\t1701\t1750\t.\t-\t1\tID=dm2;Parent=tm\nchr1\tsrc\tCDS\t1801\t1850\t.\t-\t0\tID=dm3;Parent=tm\nchr1\tsrc\tCDS\t1900\t1980\t.\t+\t0\tName=noParent\n",
        );
        assert_eq!(
            std::fs::read_to_string(&stats.corrected_path).unwrap(),
            "chr1\tsrc\tgene\t1\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tregion\t1\t10\t.\t+\t.\tID=r1\nchr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t1\t300\t.\t+\t.\tID=e1;Parent=t1\nchr1\tsrc\tCDS\t1\t99\t.\t+\t0\tID=c1;Parent=t1\nchr1\tsrc\tmRNA\t400\t700\t.\t+\t.\tID=t2;Parent=g1\nchr1\tsrc\texon\t400\t700\t.\t+\t.\tID=e2;Parent=t2\nchr1\tsrc\tCDS\t400\t498\t.\t+\t0\tID=c2;Parent=t2\nchr1\tsrc\tCDS\t499\t597\t.\t+\t0\tID=c3;Parent=t2\nchr1\tsrc\tmRNA\t1200\t1500\t.\t+\t.\tID=t4;Parent=g1\nchr1\tsrc\texon\t1200\t1500\t.\t+\t.\tID=e4;Parent=t4\nchr1\tsrc\tCDS\t1200\t1298\t.\t+\t0\tParent=t4\nchr1\tsrc\tmRNA\t1600\t1800\t.\t-\t.\tID=tm;Parent=g1\nchr1\tsrc\tCDS\t1601\t1650\t.\t-\t2\tID=dm1;Parent=tm\nchr1\tsrc\tCDS\t1701\t1750\t.\t-\t1\tID=dm2;Parent=tm\nchr1\tsrc\tCDS\t1801\t1850\t.\t-\t0\tID=dm3;Parent=tm\nchr1\tsrc\tCDS\t1900\t1980\t.\t+\t0\tName=noParent\n"
        );
        assert_eq!(
            std::fs::read_to_string(&stats.problems_path).unwrap(),
            "chr1\tsrc\tmRNA\t800\t1000\t.\t-\t.\tID=t3;Parent=g1\nchr1\tsrc\tfive_prime_UTR\t800\t900\t.\t-\t.\tID=u3;Parent=t3\nchr1\tsrc\texon\t800\t1000\t.\t-\t.\tID=e3;Parent=t3\nchr1\tsrc\tCDS\t800\t899\t.\t-\t0\tID=d1;Parent=t3\n"
        );
        assert_eq!(
            std::fs::read_to_string(&stats.summary_path).unwrap(),
            "# Problematic Transcript IDs\n# One transcript ID per line\n# Format: TranscriptID\\tProblemDescription\n\nt3\tTotal CDS length (100) is not divisible by 3\n"
        );
        let report = std::fs::read_to_string(&stats.report_path).unwrap();
        let report = normalize_report(&stats.report_path, &report);
        assert_eq!(
            report,
            "# GFF3/GTF CDS Phase Correction Report\n# Generated on: 2026-01-02 03:04:05\n# Report File: <REPORT>\n\n## Summary Statistics\n======================\n\nTotal Transcripts Processed: 5\nValid Transcripts: 4 (80.00%)\nProblematic Transcripts: 1 (20.00%)\n\nBreakdown by Status:\n- Valid (no changes needed): 2\n- Corrected (phase errors fixed): 2\n- Invalid Length (CDS length not divisible by 3): 1\n- Uncorrectable (phase errors could not be fixed): 0\n\n## Detailed Results\n===================\n\n### Problematic Transcripts\n----------------------------\n\nTranscript ID: t3\nStatus: Total CDS length (100) is not divisible by 3\nTotal CDS Length: 100 bp\nProblems Found:\n  - Total CDS length (100) is not divisible by 3\n\n### Corrected Transcripts\n-------------------------\n\nTranscript ID: t2\nStatus: Phase errors corrected\nTotal CDS Length: 198 bp\nProblems Found:\n  - CDS c3: expected phase 0, found 1 (position 499-597)\nCorrections Applied:\n  - CDS c3: corrected phase from 1 to 0\n\nTranscript ID: t4\nStatus: Phase errors corrected\nTotal CDS Length: 99 bp\nProblems Found:\n  - CDS chr1:1200-1298: missing phase information, expected 0 (position 1200-1298)\nCorrections Applied:\n  - CDS chr1:1200-1298: set phase to 0 (was missing)\n\n"
        );
        assert_eq!(stats.gxf_type, GxfType::Gff3);
        assert_eq!(stats.transcripts, 5);
        assert_eq!(stats.valid, 4);
        assert_eq!(stats.problematic, 1);
        assert_eq!(stats.corrected, 2);
        assert_eq!(stats.corrected_records, 17);
        assert_eq!(stats.problem_records, 4);
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn gtf_outputs_match_python() {
        let (root, stats) = run(
            "gtf",
            "chr1\tsrc\tgene\t1\t1000\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tsrc\texon\t1\t300\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tsrc\tCDS\t1\t98\t.\t+\t0\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tsrc\tgene\t2000\t3000\t.\t+\t.\tgene_id \"g2\"; transcript_id \"t2\";\nchr1\tsrc\tmRNA\t2000\t2300\t.\t+\t.\tgene_id \"g2\"; transcript_id \"t2\";\nchr1\tsrc\texon\t2000\t2300\t.\t+\t.\tgene_id \"g2\"; transcript_id \"t2\";\nchr1\tsrc\tCDS\t2000\t2097\t.\t+\t0\tgene_id \"g2\"; transcript_id \"t2\";\nchr1\tsrc\tCDS\t2098\t2196\t.\t+\t1\tgene_id \"g2\"; transcript_id \"t2\";\n",
        );
        assert_eq!(
            std::fs::read_to_string(&stats.corrected_path).unwrap(),
            "chr1\tsrc\tgene\t1\t1000\t.\t+\t.\ttranscript_id \"t1\";ID \"g1\"\nchr1\tsrc\tgene\t2000\t3000\t.\t+\t.\ttranscript_id \"t2\";ID \"g2\"\n"
        );
        assert_eq!(
            std::fs::read_to_string(&stats.problems_path).unwrap(),
            "chr1\tsrc\tmRNA\t1\t300\t.\t+\t.\tParent \"g1\";ID \"t1\"\nchr1\tsrc\texon\t1\t300\t.\t+\t.\tgene_id \"g1\";Parent \"t1\"\nchr1\tsrc\tCDS\t1\t98\t.\t+\t0\tgene_id \"g1\";Parent \"t1\"\nchr1\tsrc\tmRNA\t2000\t2300\t.\t+\t.\tParent \"g2\";ID \"t2\"\nchr1\tsrc\texon\t2000\t2300\t.\t+\t.\tgene_id \"g2\";Parent \"t2\"\nchr1\tsrc\tCDS\t2000\t2097\t.\t+\t0\tgene_id \"g2\";Parent \"t2\"\nchr1\tsrc\tCDS\t2098\t2196\t.\t+\t1\tgene_id \"g2\";Parent \"t2\"\n"
        );
        assert_eq!(
            std::fs::read_to_string(&stats.summary_path).unwrap(),
            "# Problematic Transcript IDs\n# One transcript ID per line\n# Format: TranscriptID\\tProblemDescription\n\nt1\tTotal CDS length (98) is not divisible by 3\nt2\tTotal CDS length (197) is not divisible by 3\n"
        );
        let report = std::fs::read_to_string(&stats.report_path).unwrap();
        assert!(report.contains("No transcripts required phase corrections.\n"));
        assert_eq!(stats.gxf_type, GxfType::Gtf);
        assert_eq!(stats.transcripts, 2);
        assert_eq!(stats.valid, 0);
        assert_eq!(stats.problematic, 2);
        assert_eq!(stats.corrected, 0);
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn no_cds_quirk_and_errors_match_python() {
        let root = temp_path("nocds");
        std::fs::create_dir_all(&root).unwrap();
        let input_path = root.join("input.gxf");
        std::fs::write(&input_path, "chr1\tsrc\tgene\t1\t10\t.\t+\t.\tID=g1\n").unwrap();
        let out_dir = root.join("out");
        std::fs::create_dir_all(&out_dir).unwrap();
        assert_eq!(
            phase_check_with_stamp(&input_path, &out_dir.to_string_lossy(), STAMP).unwrap_err(),
            "division by zero"
        );
        assert_eq!(
            std::fs::read_to_string(out_dir.join("input_corrected.gff3")).unwrap(),
            "chr1\tsrc\tgene\t1\t10\t.\t+\t.\tID=g1\n"
        );
        assert_eq!(
            std::fs::read_to_string(out_dir.join("input_problems.gff3")).unwrap(),
            ""
        );
        let report = std::fs::read_to_string(out_dir.join("input_report.txt")).unwrap();
        let report_path = out_dir.join("input_report.txt");
        let report = normalize_report(&report_path.to_string_lossy(), &report);
        assert_eq!(
            report,
            "# GFF3/GTF CDS Phase Correction Report\n# Generated on: 2026-01-02 03:04:05\n# Report File: <REPORT>\n\n## Summary Statistics\n======================\n\nTotal Transcripts Processed: 0\n"
        );
        assert!(!out_dir.join("input_problematic_summary.txt").exists());

        let undetected = root.join("undetected.gff3");
        std::fs::write(&undetected, "chr1\tsrc\tgene\t1\t2\t.\t+\t.\n").unwrap();
        assert_eq!(
            phase_check_with_stamp(&undetected, &out_dir.to_string_lossy(), STAMP).unwrap_err(),
            "Cannot decide whether the input file is GFF3 or GTF format."
        );
        let _ = std::fs::remove_dir_all(root);
    }
}
