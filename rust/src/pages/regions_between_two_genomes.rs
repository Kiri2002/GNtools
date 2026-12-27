use std::collections::HashMap;
use std::ffi::OsString;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use gtk::gio;
use gtk::prelude::*;
use losat::api::{Inputs, Program, Role, read_fasta, run_collect, run_makeblastdb, validate};

use super::RunState;
use super::blast_defaults::{
    BLASTDB_LOCK, RESULT_PREVIEW_LINES, apply_blast_defaults, evalue_text, head_lines, max_threads,
};
use super::blast_reciprocal::default_output_prefix;
use super::fasta_index::{IndexedSequence, common_nuc_format, java_trim, prepare_fasta_index};
use super::tau_calc::java_double_to_string;

const TOOL_LABEL: &str = "GenomeRegions";
const BLAST_LABEL: &str = "RegionBlast";

static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

#[derive(Debug, Clone)]
pub(crate) struct RegionBlastResult {
    pub out_path: String,
    pub regions: usize,
    pub rows: usize,
}

struct TempWorkspace {
    path: PathBuf,
}

impl TempWorkspace {
    fn new() -> Result<Self, String> {
        let mut last_error = None;
        for _ in 0..100 {
            let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
            let path =
                std::env::temp_dir().join(format!("gntools-regions-{}-{}", std::process::id(), id));
            match fs::create_dir(&path) {
                Ok(()) => return Ok(Self { path }),
                Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {
                    last_error = Some(error);
                }
                Err(error) => return Err(error.to_string()),
            }
        }
        Err(last_error
            .map(|error| error.to_string())
            .unwrap_or_else(|| "could not create a temporary workspace".to_string()))
    }

    fn path(&self) -> &Path {
        &self.path
    }
}

impl Drop for TempWorkspace {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.path);
    }
}

struct BlastdbGuard {
    previous: Option<OsString>,
}

impl BlastdbGuard {
    fn new(path: &Path) -> Self {
        let previous = std::env::var_os("BLASTDB");
        unsafe {
            std::env::set_var("BLASTDB", path);
        }
        Self { previous }
    }
}

impl Drop for BlastdbGuard {
    fn drop(&mut self) {
        unsafe {
            match &self.previous {
                Some(value) => std::env::set_var("BLASTDB", value),
                None => std::env::remove_var("BLASTDB"),
            }
        }
    }
}

fn java_split_tab(line: &str) -> Vec<String> {
    let mut parts: Vec<String> = line.split('\t').map(str::to_string).collect();
    while parts.last().is_some_and(String::is_empty) {
        parts.pop();
    }
    parts
}

fn python_repr(text: &str) -> String {
    let mut output = String::from("'");
    for character in text.chars() {
        match character {
            '\\' => output.push_str("\\\\"),
            '\'' => output.push_str("\\'"),
            '\n' => output.push_str("\\n"),
            '\r' => output.push_str("\\r"),
            '\t' => output.push_str("\\t"),
            value if value < ' ' => output.push_str(&format!("\\x{:02x}", value as u32)),
            value => output.push(value),
        }
    }
    output.push('\'');
    output
}

fn require_file<'a>(path: &'a Path, label: &str) -> Result<&'a Path, String> {
    if path.as_os_str().is_empty() {
        return Err(format!("{label} is required"));
    }
    if !path.is_file() {
        return Err(format!("{label} does not exist: {}", path.display()));
    }
    Ok(path)
}

fn reverse_complement(sequence: &str) -> String {
    let mut output = String::new();
    for character in sequence.chars().rev() {
        match character {
            'A' => output.push('T'),
            'a' => output.push('t'),
            'T' => output.push('A'),
            't' => output.push('a'),
            'C' => output.push('G'),
            'c' => output.push('g'),
            'G' => output.push('C'),
            'g' => output.push('c'),
            'U' => output.push('A'),
            'u' => output.push('a'),
            ' ' | '\t' | '\r' | '\n' => {}
            value if value.is_lowercase() => output.push('n'),
            _ => output.push('N'),
        }
    }
    output
}

fn extract_subsequence(
    entries: &HashMap<String, IndexedSequence>,
    name: &str,
    start: i64,
    end: i64,
) -> Option<(String, String)> {
    let reverse = start > end;
    let (low_raw, high_raw) = if reverse { (end, start) } else { (start, end) };
    let entry = entries.get(name)?;
    let low = low_raw.max(0);
    let mut high_end = high_raw - 1;
    if low > entry.length as i64 {
        return None;
    }
    if high_end >= entry.length as i64 {
        high_end = entry.length as i64 - 1;
    }
    let characters: Vec<char> = entry.seq.chars().collect();
    let piece = if high_end + 1 < low {
        String::new()
    } else {
        let start_index = low as usize;
        let end_index = (high_end + 1) as usize;
        if end_index <= characters.len() && start_index <= end_index {
            characters[start_index..end_index].iter().collect()
        } else {
            return None;
        }
    };
    let coordinates = if reverse {
        format!("{} {}", high_end + 1, low + 1)
    } else {
        format!("{} {}", low + 1, high_end + 1)
    };
    let header = java_trim(&format!("{} {coordinates}", entry.name));
    if reverse {
        Some((header, common_nuc_format(&reverse_complement(&piece))))
    } else {
        Some((header, common_nuc_format(&piece)))
    }
}

fn blastdb_type(program: Program) -> &'static str {
    match program {
        Program::Blastn | Program::Tblastn | Program::Tblastx => "nucl",
        _ => "prot",
    }
}

fn run_region_search(
    program: Program,
    query_id: &str,
    query_header: &str,
    query_sequence: &str,
    subject_id: &str,
    subject_header: &str,
    subject_sequence: &str,
    evalue: &str,
    threads: usize,
    log: &mut dyn FnMut(&str),
) -> Result<Vec<u8>, String> {
    let workspace = TempWorkspace::new()?;
    let subject_path = workspace.path().join("subject.fa");
    let subject_fasta = format!(">{subject_id} {subject_header}\n{subject_sequence}\n");
    fs::write(&subject_path, subject_fasta).map_err(|error| error.to_string())?;
    let db_name = "region.TBtoolsDB";
    let db_path = workspace.path().join(db_name);
    let subject_text = subject_path.to_string_lossy().into_owned();
    let db_path_text = db_path.to_string_lossy().into_owned();
    let mut stdout = Vec::new();
    let mut stderr = Vec::new();
    run_makeblastdb(
        &[
            "-blastdb_version",
            "4",
            "-in",
            subject_text.as_str(),
            "-input_type",
            "fasta",
            "-dbtype",
            blastdb_type(program),
            "-out",
            db_path_text.as_str(),
        ],
        &mut std::io::empty(),
        &mut stdout,
        &mut stderr,
    )
    .map_err(|error| error.to_string())?;

    let query_fasta = format!(">{query_id} {query_header}\n{query_sequence}\n");
    let query = read_fasta(program, Role::Query, query_fasta.as_bytes())
        .map_err(|error| error.to_string())?;
    let threads_text = threads.to_string();
    let search_args = ["-num_threads", threads_text.as_str(), "-evalue", evalue];
    let search = validate(program, &search_args).map_err(|error| error.to_string())?;
    let _lock = BLASTDB_LOCK
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    let _blastdb = BlastdbGuard::new(workspace.path());
    let outcome = run_collect(&search, Inputs::database(&query, db_name), &["6"])
        .map_err(|error| error.to_string())?;
    let diagnostics = String::from_utf8_lossy(&outcome.diagnostics);
    for line in diagnostics.lines() {
        if !line.trim().is_empty() {
            log(&format!("[BLAST] {line}"));
        }
    }
    outcome
        .reports
        .first()
        .map(|report| report.bytes.clone())
        .ok_or_else(|| "LOSAT returned no tabular report".to_string())
}

pub(crate) fn regions_blast(
    genome_a: &Path,
    genome_b: &Path,
    region_info: &Path,
    out_tab6: &str,
    blast_type: &str,
    evalue: &str,
    threads: usize,
    log: &mut dyn FnMut(&str),
) -> Result<RegionBlastResult, String> {
    let genome_a = require_file(genome_a, "genome A")?;
    let genome_b = require_file(genome_b, "genome B")?;
    let region_info = require_file(region_info, "region info table")?;
    if out_tab6.is_empty() {
        return Err("out_tab6 is required".to_string());
    }
    if Path::new(out_tab6).is_dir() {
        return Err(format!("out_tab6 is a directory: {out_tab6}"));
    }
    let program = match blast_type {
        "blastn" => Program::Blastn,
        "tblastx" => Program::Tblastx,
        other => return Err(format!("Unsupported blast type: {}", python_repr(other))),
    };
    let evalue_value = evalue
        .trim()
        .parse::<f64>()
        .map_err(|_| format!("Invalid e-value: {}", python_repr(evalue)))?;
    let evalue_text = java_double_to_string(evalue_value);

    let entries_a = prepare_fasta_index(genome_a, true)?;
    let entries_b = prepare_fasta_index(genome_b, true)?;

    let absolute_out = std::path::absolute(out_tab6).map_err(|error| error.to_string())?;
    if let Some(parent) = absolute_out.parent() {
        fs::create_dir_all(parent).map_err(|error| error.to_string())?;
    }
    let output_file = File::create(out_tab6).map_err(|error| error.to_string())?;
    let mut writer = BufWriter::new(output_file);
    let region_bytes = fs::read(region_info).map_err(|error| error.to_string())?;
    let region_text = String::from_utf8_lossy(&region_bytes);
    let mut regions = 0usize;
    let mut rows = 0usize;

    for line in region_text.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let columns = java_split_tab(line);
        if columns.len() < 6 {
            log(&format!(
                "[{BLAST_LABEL}] [Warning]: Skip line:[{line}] which contains less than six columns..."
            ));
            continue;
        }
        let chr_a = &columns[0];
        let (start_a, end_a, start_b, end_b) = match (
            columns[1].trim().parse::<i64>(),
            columns[2].trim().parse::<i64>(),
            columns[4].trim().parse::<i64>(),
            columns[5].trim().parse::<i64>(),
        ) {
            (Ok(start_a), Ok(end_a), Ok(start_b), Ok(end_b)) => (start_a, end_a, start_b, end_b),
            _ => {
                return Err(format!(
                    "Invalid region-info coordinates in line: {}",
                    python_repr(line)
                ));
            }
        };
        let chr_b = &columns[3];
        let fasta_a = extract_subsequence(&entries_a, chr_a, start_a, end_a).ok_or_else(|| {
            format!("Region sequence not found in genome A: {chr_a} {start_a} {end_a}")
        })?;
        let fasta_b = extract_subsequence(&entries_b, chr_b, start_b, end_b).ok_or_else(|| {
            format!("Region sequence not found in genome B: {chr_b} {start_b} {end_b}")
        })?;
        let query_id = format!("{chr_a}#==#{start_a}#==#{end_a}");
        let subject_id = format!("{chr_b}#==#{start_b}#==#{end_b}");
        let report = run_region_search(
            program,
            &query_id,
            &fasta_a.0,
            &fasta_a.1,
            &subject_id,
            &fasta_b.0,
            &fasta_b.1,
            &evalue_text,
            threads,
            log,
        )
        .map_err(|error| {
            format!(
                "BLAST failed for region {chr_a}:{start_a}-{end_a} vs {chr_b}:{start_b}-{end_b}: FAILED {error}"
            )
        })?;
        let report_text = String::from_utf8_lossy(&report);
        for result_line in report_text.lines() {
            let mut blast_columns = java_split_tab(result_line);
            if blast_columns.len() < 10 {
                continue;
            }
            let query_region = blast_columns[0].clone();
            let subject_region = blast_columns[1].clone();
            let region_a: Vec<&str> = query_region.split("#==#").collect();
            let region_b: Vec<&str> = subject_region.split("#==#").collect();
            if region_a.len() < 2 || region_b.len() < 2 {
                continue;
            }
            let offset_a = region_a[1]
                .trim()
                .parse::<i64>()
                .map_err(|error| error.to_string())?;
            let offset_b = region_b[1]
                .trim()
                .parse::<i64>()
                .map_err(|error| error.to_string())?;
            blast_columns[0] = region_a[0].to_string();
            blast_columns[1] = region_b[0].to_string();
            for index in 6..=9 {
                let value = blast_columns[index]
                    .trim()
                    .parse::<i64>()
                    .map_err(|error| error.to_string())?;
                let offset = if index <= 7 { offset_a } else { offset_b };
                blast_columns[index] = (value + offset).to_string();
            }
            let output = format!("{}\n", blast_columns.join("\t"));
            writer
                .write_all(output.as_bytes())
                .map_err(|error| error.to_string())?;
            rows += 1;
        }
        writer.flush().map_err(|error| error.to_string())?;
        regions += 1;
    }
    writer.flush().map_err(|error| error.to_string())?;
    Ok(RegionBlastResult {
        out_path: out_tab6.to_string(),
        regions,
        rows,
    })
}

fn widget<T: IsA<gtk::glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Regions Between Two Genomes page is missing widget #{name}"))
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

fn bind_file_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    save: bool,
    title: &'static str,
) {
    let entry = entry.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title(title);
        dialog.set_modal(true);
        let entry = entry.clone();
        if save {
            dialog.save(Some(&window), gio::Cancellable::NONE, move |result| {
                if let Ok(file) = result {
                    if let Some(path) = file.path() {
                        entry.set_text(&path.to_string_lossy());
                    }
                }
            });
        } else {
            dialog.open(Some(&window), gio::Cancellable::NONE, move |result| {
                if let Ok(file) = result {
                    if let Some(path) = file.path() {
                        entry.set_text(&path.to_string_lossy());
                    }
                }
            });
        }
    });
}

fn attach_drop_target(entry: &gtk::Entry, allow_directory: bool) {
    let drop_entry = entry.clone();
    let target = gtk::DropTarget::new(gio::File::static_type(), gtk::gdk::DragAction::COPY);
    target.connect_drop(move |_, value, _, _| {
        let Ok(file) = value.get::<gio::File>() else {
            return false;
        };
        let Some(path) = file.path() else {
            return false;
        };
        if path.is_dir() && !allow_directory {
            return false;
        }
        drop_entry.set_text(&path.to_string_lossy());
        true
    });
    entry.add_controller(target);
}

#[allow(deprecated)]
pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let genome_a_entry = widget::<gtk::Entry>(builder, "genome_a_entry")?;
    let genome_a_button = widget::<gtk::Button>(builder, "genome_a_btn")?;
    let genome_b_entry = widget::<gtk::Entry>(builder, "genome_b_entry")?;
    let genome_b_button = widget::<gtk::Button>(builder, "genome_b_btn")?;
    let region_entry = widget::<gtk::Entry>(builder, "region_info_entry")?;
    let region_button = widget::<gtk::Button>(builder, "region_info_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_tab6_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_tab6_btn")?;
    let blast_combo = widget::<gtk::ComboBoxText>(builder, "blast_type_combo")?;
    let evalue_entry = widget::<gtk::Entry>(builder, "evalue_entry")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    apply_blast_defaults(Some(&evalue_entry), None, None);

    bind_file_chooser(
        &genome_a_button,
        &genome_a_entry,
        window,
        false,
        "Select Genome A FASTA",
    );
    bind_file_chooser(
        &genome_b_button,
        &genome_b_entry,
        window,
        false,
        "Select Genome B FASTA",
    );
    bind_file_chooser(
        &region_button,
        &region_entry,
        window,
        false,
        "Select Region Info Table",
    );
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        true,
        "Save Tab6 Table",
    );
    attach_drop_target(&genome_a_entry, false);
    attach_drop_target(&genome_b_entry, false);
    attach_drop_target(&region_entry, false);
    attach_drop_target(&output_entry, true);

    let run_state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let genome_a = genome_a_entry.text().trim().to_string();
        let genome_b = genome_b_entry.text().trim().to_string();
        let region_info = region_entry.text().trim().to_string();
        for (label, path) in [
            ("genome A", genome_a.as_str()),
            ("genome B", genome_b.as_str()),
            ("region info", region_info.as_str()),
        ] {
            if path.is_empty() || !Path::new(path).is_file() {
                append_log(
                    &log_view,
                    &format!(
                        "[{TOOL_LABEL}] Error: {label} file not found: {}",
                        if path.is_empty() { "(not set)" } else { path }
                    ),
                );
                return;
            }
        }
        let mut out_path = output_entry.text().trim().to_string();
        if out_path.is_empty() || Path::new(&out_path).is_dir() {
            out_path = default_output_prefix(&genome_a, ".regions.blast.txt");
        }
        let blast_type = blast_combo
            .active_id()
            .map(|value| value.to_string())
            .filter(|value| !value.is_empty())
            .unwrap_or_else(|| "blastn".to_string());
        append_log(
            &log_view,
            &format!(
                "[{TOOL_LABEL}] Starting: {blast_type} {genome_a} vs {genome_b} -> {out_path}"
            ),
        );

        let threads = max_threads();
        let evalue = evalue_text(&evalue_entry);
        let genome_a_for_worker = PathBuf::from(&genome_a);
        let genome_b_for_worker = PathBuf::from(&genome_b);
        let region_for_worker = PathBuf::from(&region_info);
        let out_for_worker = out_path.clone();
        let blast_type_for_worker = blast_type.clone();
        let genome_a_for_done = genome_a.clone();
        let genome_b_for_done = genome_b.clone();
        let region_for_done = region_info.clone();
        let blast_type_for_done = blast_type.clone();
        let result_view_for_done = result_view.clone();
        let log_view_for_update = log_view.clone();
        let log_view_for_done = log_view.clone();
        run_state.run_with_logs(
            move |logs| {
                regions_blast(
                    &genome_a_for_worker,
                    &genome_b_for_worker,
                    &region_for_worker,
                    &out_for_worker,
                    &blast_type_for_worker,
                    &evalue,
                    threads,
                    &mut |message| {
                        let _ = logs.send(message.to_string());
                    },
                )
            },
            move |message| append_log(&log_view_for_update, &message),
            move |outcome| match outcome {
                Err(error) => {
                    append_log(
                        &log_view_for_done,
                        &format!("[{TOOL_LABEL}] Error: {error}"),
                    );
                    set_result(
                        &result_view_for_done,
                        &format!("# Regions Between Two Genomes\n\nError:\n{error}\n"),
                    );
                }
                Ok(stats) => {
                    append_log(
                        &log_view_for_done,
                        &format!(
                            "[{TOOL_LABEL}] Finished: {} region(s), {} row(s).",
                            stats.regions, stats.rows
                        ),
                    );
                    append_log(
                        &log_view_for_done,
                        &format!("[{TOOL_LABEL}] Output: {}", stats.out_path),
                    );
                    let preview = head_lines(
                        Path::new(&stats.out_path),
                        RESULT_PREVIEW_LINES,
                    );
                    set_result(
                        &result_view_for_done,
                        &format!(
                            "# Regions Between Two Genomes\nGenome A: {genome_a_for_done}\nGenome B: {genome_b_for_done}\nRegion info: {region_for_done}\nProgram: {blast_type_for_done}\nOutput table: {}\nRegions: {}\nRows: {}\n\nResult preview (first 500 lines):\n{preview}\n",
                            stats.out_path, stats.regions, stats.rows
                        ),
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

    fn fixture_dir() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/regions_between_two_genomes")
    }

    fn test_dir(name: &str) -> PathBuf {
        let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "gntools-rs-regions-{}-{}-{}",
            std::process::id(),
            id,
            name
        ));
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn copy_inputs(work: &Path, fixture: &Path) {
        for name in ["genome_a.fa", "genome_b.fa", "regions.tsv"] {
            fs::copy(fixture.join(name), work.join(name)).unwrap();
        }
    }

    #[test]
    fn regions_outputs_match_python_for_blastn_and_tblastx() {
        for (blast_type, expected_rows) in [("blastn", 3usize), ("tblastx", 18usize)] {
            let work = test_dir(blast_type);
            let fixture = fixture_dir();
            copy_inputs(&work, &fixture);
            let genome_a = work.join("genome_a.fa");
            let genome_b = work.join("genome_b.fa");
            let regions = work.join("regions.tsv");
            let out = work.join(format!("regions_{blast_type}.tsv"));
            let out_text = out.to_string_lossy().into_owned();
            let result = regions_blast(
                &genome_a,
                &genome_b,
                &regions,
                &out_text,
                blast_type,
                "1e-5",
                max_threads(),
                &mut |_| {},
            )
            .unwrap();
            assert_eq!(result.regions, 4);
            assert_eq!(result.rows, expected_rows);
            assert_eq!(
                fs::read_to_string(&out).unwrap(),
                fs::read_to_string(fixture.join(format!("regions_{blast_type}.tsv"))).unwrap()
            );
            for name in [
                "genome_a.fa.TBtools.fa",
                "genome_a.fa.TBtools.fa.fai",
                "genome_b.fa.TBtools.fa",
                "genome_b.fa.TBtools.fa.fai",
            ] {
                assert_eq!(
                    fs::read(work.join(name)).unwrap(),
                    fs::read(fixture.join(name)).unwrap(),
                    "mismatch for {name}"
                );
            }

            let existing_index = fs::read(work.join("genome_a.fa.TBtools.fa.fai")).unwrap();
            let _ = regions_blast(
                &genome_a,
                &genome_b,
                &regions,
                &out_text,
                blast_type,
                "1e-5",
                max_threads(),
                &mut |_| {},
            )
            .unwrap();
            assert_eq!(
                fs::read(work.join("genome_a.fa.TBtools.fa.fai")).unwrap(),
                existing_index
            );
            let _ = fs::remove_dir_all(work);
        }
    }

    #[test]
    fn region_warnings_and_errors_match_python() {
        let work = test_dir("edges");
        let fixture = fixture_dir();
        copy_inputs(&work, &fixture);
        let genome_a = work.join("genome_a.fa");
        let genome_b = work.join("genome_b.fa");
        let out = work.join("out.tsv");
        let out_text = out.to_string_lossy().into_owned();

        let short_regions = work.join("short.tsv");
        fs::write(&short_regions, "# comment\n\nchrA1\t10\t100\n").unwrap();
        let mut warnings = Vec::new();
        let result = regions_blast(
            &genome_a,
            &genome_b,
            &short_regions,
            &out_text,
            "blastn",
            "1e-5",
            max_threads(),
            &mut |message| warnings.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(result.regions, 0);
        assert_eq!(result.rows, 0);
        assert_eq!(
            warnings,
            vec![
                "[RegionBlast] [Warning]: Skip line:[chrA1\t10\t100] which contains less than six columns..."
            ]
        );
        assert_eq!(fs::read_to_string(&out).unwrap(), "");

        let missing_regions = work.join("missing.tsv");
        fs::write(&missing_regions, "chrX\t0\t10\tchrB1\t0\t10\n").unwrap();
        assert_eq!(
            regions_blast(
                &genome_a,
                &genome_b,
                &missing_regions,
                &out_text,
                "blastn",
                "1e-5",
                max_threads(),
                &mut |_| {},
            )
            .unwrap_err(),
            "Region sequence not found in genome A: chrX 0 10"
        );

        let invalid_regions = work.join("invalid.tsv");
        fs::write(&invalid_regions, "chrA1\tbad\t100\tchrB1\t0\t10\n").unwrap();
        assert_eq!(
            regions_blast(
                &genome_a,
                &genome_b,
                &invalid_regions,
                &out_text,
                "blastn",
                "1e-5",
                max_threads(),
                &mut |_| {},
            )
            .unwrap_err(),
            "Invalid region-info coordinates in line: 'chrA1\\tbad\\t100\\tchrB1\\t0\\t10'"
        );
        assert_eq!(
            regions_blast(
                &genome_a,
                &genome_b,
                &short_regions,
                &out_text,
                "blastp",
                "1e-5",
                max_threads(),
                &mut |_| {},
            )
            .unwrap_err(),
            "Unsupported blast type: 'blastp'"
        );
        assert_eq!(
            regions_blast(
                &genome_a,
                &genome_b,
                &short_regions,
                &out_text,
                "blastn",
                "bad",
                max_threads(),
                &mut |_| {},
            )
            .unwrap_err(),
            "Invalid e-value: 'bad'"
        );
        let _ = fs::remove_dir_all(work);
    }
}
