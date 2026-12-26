use std::collections::HashMap;
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::gxf_io::{
    GxfRecord, GxfType, detect_gxf_type, gtf_to_gff, parse_gxf_records, parse_python_int,
    read_gxf_text,
};

const MIN_CDS_NT: i64 = 90;
const MAX_CDS_NT: i64 = 10_500;
const UTR5_FRAC_MAX: f64 = 0.15;
const UTR3_FRAC_MAX: f64 = 0.3;
const UTR5_TYPES: [&str; 3] = ["five_prime_utr", "five_prime_utr_region", "5'utr"];
const UTR3_TYPES: [&str; 3] = ["three_prime_utr", "three_prime_utr_region", "3'utr"];

#[derive(Debug)]
struct DiagnosisStats {
    gxf_type: GxfType,
    transcripts: usize,
    issues: usize,
}

#[derive(Debug, Clone)]
struct Agg {
    id: String,
    cds: i64,
    utr5: i64,
    utr3: i64,
    trans_start: Option<i64>,
    trans_end: Option<i64>,
    min_span: Option<i64>,
    max_span: Option<i64>,
}

impl Agg {
    fn new(id: String) -> Self {
        Self {
            id,
            cds: 0,
            utr5: 0,
            utr3: 0,
            trans_start: None,
            trans_end: None,
            min_span: None,
            max_span: None,
        }
    }

    fn update_span(&mut self, start: i64, end: i64) {
        self.min_span = Some(match self.min_span {
            Some(existing) if existing <= start => existing,
            _ => start,
        });
        self.max_span = Some(match self.max_span {
            Some(existing) if existing >= end => existing,
            _ => end,
        });
    }

    fn transcript_len(&self) -> i64 {
        if let (Some(start), Some(end)) = (self.trans_start, self.trans_end) {
            if end >= start {
                return end - start + 1;
            }
        }
        if let (Some(min), Some(max)) = (self.min_span, self.max_span) {
            if max >= min {
                return max - min + 1;
            }
        }
        -1
    }
}

fn attribute_values<'a>(record: &'a GxfRecord, key: &str) -> Option<&'a [String]> {
    record
        .attributes
        .iter()
        .find(|(attribute_key, _)| attribute_key == key)
        .map(|(_, values)| values.as_slice())
}

fn first_attr(record: &GxfRecord, key: &str) -> Option<String> {
    let values = attribute_values(record, key)?;
    let value = values.first()?.trim();
    if value.is_empty() {
        None
    } else {
        Some(value.split(',').next().unwrap_or("").to_string())
    }
}

struct CdsRecord {
    start: i64,
    end: i64,
    strand: String,
    phase: i64,
}

fn phase_issues(records: &[GxfRecord]) -> Vec<(Option<String>, String)> {
    let mut issues = Vec::new();
    let mut parent_to_cds: HashMap<String, Vec<CdsRecord>> = HashMap::new();
    let mut parent_order: Vec<String> = Vec::new();
    for record in records {
        if record.feature.to_lowercase() != "cds" {
            continue;
        }
        let parent = first_attr(record, "Parent");
        let Some(parent) = parent else {
            issues.push((None, "Missing Parent attribute".to_string()));
            continue;
        };
        if parent.is_empty() {
            issues.push((None, "Missing Parent attribute".to_string()));
            continue;
        }
        let (start, end) = match (
            parse_python_int(&record.start),
            parse_python_int(&record.end),
        ) {
            (Ok(start), Ok(end)) => (start, end),
            _ => {
                issues.push((
                    Some(parent.clone()),
                    format!("Invalid start/end: {}-{}", record.start, record.end),
                ));
                continue;
            }
        };
        if start <= 0 || end <= 0 || end < start {
            issues.push((
                Some(parent.clone()),
                format!("Invalid start/end: {}-{}", record.start, record.end),
            ));
            continue;
        }
        if record.strand != "+" && record.strand != "-" {
            issues.push((
                Some(parent.clone()),
                format!("Invalid strand: {}", record.strand),
            ));
            continue;
        }
        let phase = match record.phase.as_str() {
            "0" => 0,
            "1" => 1,
            "2" => 2,
            _ => {
                issues.push((
                    Some(parent.clone()),
                    format!("Invalid phase: {}", record.phase),
                ));
                continue;
            }
        };
        if !parent_to_cds.contains_key(&parent) {
            parent_order.push(parent.clone());
        }
        parent_to_cds.entry(parent).or_default().push(CdsRecord {
            start,
            end,
            strand: record.strand.clone(),
            phase,
        });
    }

    for parent in parent_order {
        let cds_list = parent_to_cds.get_mut(&parent).unwrap();
        let minus_strand = cds_list[0].strand == "-";
        if minus_strand {
            cds_list.sort_by(|left, right| right.start.cmp(&left.start));
        } else {
            cds_list.sort_by(|left, right| left.start.cmp(&right.start));
        }
        let mut cum = 0i64;
        for cds in cds_list.iter() {
            let expected = (3 - cum % 3) % 3;
            if cds.phase != expected {
                issues.push((
                    Some(parent.clone()),
                    format!("Phase={} but expected={expected}, cumLen={cum}", cds.phase),
                ));
            }
            cum += (cds.end - cds.start + 1).max(0);
        }
        if cum % 3 != 0 {
            issues.push((
                Some(parent.clone()),
                format!("Total CDS length not multiple of 3: {cum}"),
            ));
        }
    }
    issues
}

fn length_issues(records: &[GxfRecord], relax: f64) -> Vec<(String, String)> {
    let mut id_to_agg: HashMap<String, Agg> = HashMap::new();
    for record in records {
        let (Ok(start), Ok(end)) = (
            parse_python_int(&record.start),
            parse_python_int(&record.end),
        ) else {
            continue;
        };
        if start <= 0 || end <= 0 || end < start {
            continue;
        }
        let type_lc = record.feature.to_lowercase();
        if type_lc == "mrna" || type_lc == "transcript" {
            let Some(trans_id) = first_attr(record, "ID").filter(|value| !value.is_empty()) else {
                continue;
            };
            let agg = id_to_agg
                .entry(trans_id.clone())
                .or_insert_with(|| Agg::new(trans_id));
            agg.trans_start = Some(start);
            agg.trans_end = Some(end);
            agg.update_span(start, end);
            continue;
        }
        let Some(parents) = attribute_values(record, "Parent").filter(|values| !values.is_empty())
        else {
            continue;
        };
        for parent in parents {
            let parent = parent.trim();
            if parent.is_empty() {
                continue;
            }
            let agg = id_to_agg
                .entry(parent.to_string())
                .or_insert_with(|| Agg::new(parent.to_string()));
            agg.update_span(start, end);
            if type_lc == "cds" {
                agg.cds += end - start + 1;
            } else if UTR5_TYPES.contains(&type_lc.as_str()) {
                agg.utr5 += end - start + 1;
            } else if UTR3_TYPES.contains(&type_lc.as_str()) {
                agg.utr3 += end - start + 1;
            }
        }
    }

    let utr5_max = UTR5_FRAC_MAX * (1.0 + relax.max(0.0));
    let utr3_max = UTR3_FRAC_MAX * (1.0 + relax.max(0.0));
    let mut issues = Vec::new();
    for agg in id_to_agg.values() {
        if agg.cds > 0 && agg.cds < MIN_CDS_NT {
            issues.push((
                agg.id.clone(),
                format!("CDS too short: {} nt (< {MIN_CDS_NT})", agg.cds),
            ));
        }
        if agg.cds > MAX_CDS_NT {
            issues.push((
                agg.id.clone(),
                format!("CDS too long: {} nt (> {MAX_CDS_NT})", agg.cds),
            ));
        }
        let tlen = agg.transcript_len();
        if tlen <= 0 {
            continue;
        }
        if agg.utr5 > 0 && agg.utr5 as f64 / tlen as f64 > utr5_max {
            issues.push((
                agg.id.clone(),
                format!(
                    "5'UTR fraction {:.2}% exceeds {:.2}% (utr5={}, transcript={tlen})",
                    100.0 * agg.utr5 as f64 / tlen as f64,
                    100.0 * utr5_max,
                    agg.utr5
                ),
            ));
        }
        if agg.utr3 > 0 && agg.utr3 as f64 / tlen as f64 > utr3_max {
            issues.push((
                agg.id.clone(),
                format!(
                    "3'UTR fraction {:.2}% exceeds {:.2}% (utr3={}, transcript={tlen})",
                    100.0 * agg.utr3 as f64 / tlen as f64,
                    100.0 * utr3_max,
                    agg.utr3
                ),
            ));
        }
    }
    issues.sort_by(|left, right| left.0.cmp(&right.0));
    issues
}

fn short_problem(message: &str) -> &str {
    if message.contains("Invalid phase: .") {
        "NO PHASE"
    } else if message.contains("Phase=") {
        "INVALID PHASE"
    } else if message.contains("CDS") {
        "CDS"
    } else if message.contains("5'UTR") {
        "5'UTR"
    } else if message.contains("3'UTR") {
        "3'UTR"
    } else {
        message
    }
}

fn diagnose_gxf(
    input_path: &Path,
    output_path: &Path,
    check_utr: bool,
    relax: f64,
) -> Result<DiagnosisStats, String> {
    let text = read_gxf_text(input_path)?;
    let Some(gxf_type) = detect_gxf_type(&text) else {
        return Err("Cannot decide whether the input file is GFF3 or GTF format.".to_string());
    };
    let mut records = parse_gxf_records(&text, gxf_type)?;
    if gxf_type == GxfType::Gtf {
        for record in &mut records {
            gtf_to_gff(record);
        }
    }

    let mut problems: HashMap<Option<String>, Vec<String>> = HashMap::new();
    let mut order: Vec<Option<String>> = Vec::new();
    for (trans_id, message) in length_issues(&records, relax) {
        if !check_utr && message.contains("UTR fraction") {
            continue;
        }
        let key = Some(trans_id);
        if !problems.contains_key(&key) {
            order.push(key.clone());
            problems.insert(key.clone(), Vec::new());
        }
        problems.get_mut(&key).unwrap().push(message);
    }
    for (trans_id, message) in phase_issues(&records) {
        if !problems.contains_key(&trans_id) {
            order.push(trans_id.clone());
            problems.insert(trans_id.clone(), Vec::new());
        }
        problems.get_mut(&trans_id).unwrap().push(message);
    }

    let mut writer = File::create(output_path).map_err(|error| error.to_string())?;
    writer
        .write_all(
            format!(
                "#Found totally {} transcripts with potential annotation issues.\n",
                problems.len()
            )
            .as_bytes(),
        )
        .map_err(|error| error.to_string())?;
    for trans_id in &order {
        let messages = problems.get(trans_id).unwrap();
        let text: String = messages
            .iter()
            .map(|message| format!("{};", short_problem(message)))
            .collect();
        writer
            .write_all(format!("{}\t{text}\n", trans_id.as_deref().unwrap_or("None")).as_bytes())
            .map_err(|error| error.to_string())?;
    }
    writer.flush().map_err(|error| error.to_string())?;
    Ok(DiagnosisStats {
        gxf_type,
        transcripts: problems.len(),
        issues: problems.values().map(Vec::len).sum(),
    })
}

fn input_stem(input: &str) -> String {
    Path::new(input)
        .file_stem()
        .map(|stem| stem.to_string_lossy().into_owned())
        .unwrap_or_default()
}

fn resolve_output_path(input: &str, output: &str) -> String {
    let derived = format!("{}.diagnosis.xls", input_stem(input));
    if !output.is_empty() {
        if Path::new(output).is_dir() {
            return Path::new(output)
                .join(&derived)
                .to_string_lossy()
                .into_owned();
        }
        return output.to_string();
    }
    let input_path = Path::new(input);
    let parent = input_path
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    parent.join(derived).to_string_lossy().into_owned()
}

fn python_bool(value: bool) -> &'static str {
    if value { "True" } else { "False" }
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GXF Quick Diagnosis page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_gxf_entry")?;
    let input_browse_btn = widget::<gtk::Button>(builder, "input_gxf_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_table_entry")?;
    let output_browse_btn = widget::<gtk::Button>(builder, "output_table_btn")?;
    let check_utr_check = widget::<gtk::CheckButton>(builder, "check_utr_check")?;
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
        ChooserMode::SaveFile,
        "Save Diagnosis Table",
    );
    attach_input_drop(&input_entry);
    attach_output_drop(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_entry_for_run = input_entry.clone();
    let output_entry_for_run = output_entry.clone();
    let check_utr_for_run = check_utr_check.clone();
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    run_button.connect_clicked(move |_| {
        let in_path = input_entry_for_run.text().trim().to_string();
        let out_entry = output_entry_for_run.text().trim().to_string();
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_for_run,
                &format!(
                    "[GXFDiagnosis] Error: input GXF file not found: {}",
                    if in_path.is_empty() {
                        "(not set)"
                    } else {
                        &in_path
                    }
                ),
            );
            return;
        }
        let check_utr = check_utr_for_run.is_active();
        let out_path = resolve_output_path(&in_path, &out_entry);
        append_log(
            &log_for_run,
            &format!("[GXFDiagnosis] Starting: {in_path} -> {out_path}"),
        );
        append_log(
            &log_for_run,
            &format!(
                "[GXFDiagnosis] Check UTR fractions: {}",
                python_bool(check_utr)
            ),
        );

        let input_for_worker = PathBuf::from(&in_path);
        let output_for_worker = PathBuf::from(&out_path);
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        let input_for_done = in_path;
        let output_for_done = out_path;
        state.run(
            move || {
                diagnose_gxf(
                    &input_for_worker,
                    &output_for_worker,
                    check_utr,
                    0.5,
                )
            },
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(
                        &log_for_done,
                        &format!(
                            "[GXFDiagnosis] Finished: {} transcript(s) with {} issue(s).",
                            stats.transcripts, stats.issues
                        ),
                    );
                    append_log(
                        &log_for_done,
                        &format!("[GXFDiagnosis] Output: {output_for_done}"),
                    );
                    set_result(
                        &result_for_done,
                        &format!(
                            "# GXF Quick Diagnosis\nInput: {input_for_done}\nOutput: {output_for_done}\nInput format: {}\nCheck UTR fractions: {}\nTranscripts with issues: {}\nTotal issues: {}\n\nNote: CDS phase and length/UTR checks are included; the optional CPC2 coding-potential check is not available.\n",
                            stats.gxf_type.name(),
                            python_bool(check_utr),
                            stats.transcripts,
                            stats.issues
                        ),
                    );
                }
                Err(error) => {
                    append_log(
                        &log_for_done,
                        &format!("[GXFDiagnosis] Error: {error}"),
                    );
                    set_result(
                        &result_for_done,
                        &format!("# GXF Quick Diagnosis\n\nError:\n{error}\n"),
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
            ChooserMode::SaveFile => {
                dialog.save(Some(&window), None::<&gio::Cancellable>, move |result| {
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

    fn temp_path(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-gxf-quick-diagnosis-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn run(name: &str, gxf: &str, check_utr: bool, relax: f64) -> (String, DiagnosisStats) {
        let root = temp_path(name);
        std::fs::create_dir_all(&root).unwrap();
        let input_path = root.join("input.gxf");
        let output_path = root.join("output.xls");
        std::fs::write(&input_path, gxf).unwrap();
        let stats = diagnose_gxf(&input_path, &output_path, check_utr, relax).unwrap();
        let output = std::fs::read_to_string(&output_path).unwrap();
        let _ = std::fs::remove_dir_all(root);
        (output, stats)
    }

    #[test]
    fn diagnosis_tables_and_counts_match_python() {
        let (output, stats) = run(
            "phase",
            "chr1\tsrc\tgene\t1\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t1\t1000\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\tCDS\t1\t100\t.\t+\t0\tParent=t1\nchr1\tsrc\tCDS\t101\t200\t.\t+\t0\tParent=t1\n",
            false,
            0.5,
        );
        assert_eq!(
            output,
            "#Found totally 1 transcripts with potential annotation issues.\nt1\tINVALID PHASE;CDS;\n"
        );
        assert_eq!(stats.gxf_type, GxfType::Gff3);
        assert_eq!(stats.transcripts, 1);
        assert_eq!(stats.issues, 2);

        let (output, stats) = run(
            "utr_false",
            "chr1\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=t2\nchr1\tsrc\tfive_prime_utr\t1\t25\t.\t+\t.\tParent=t2\nchr1\tsrc\tthree_prime_utr\t51\t100\t.\t+\t.\tParent=t2\n",
            false,
            0.5,
        );
        assert_eq!(
            output,
            "#Found totally 0 transcripts with potential annotation issues.\n"
        );
        assert_eq!(stats.transcripts, 0);
        assert_eq!(stats.issues, 0);

        let (output, stats) = run(
            "utr_true",
            "chr1\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=t2\nchr1\tsrc\tfive_prime_utr\t1\t25\t.\t+\t.\tParent=t2\nchr1\tsrc\tthree_prime_utr\t51\t100\t.\t+\t.\tParent=t2\n",
            true,
            0.5,
        );
        assert_eq!(
            output,
            "#Found totally 1 transcripts with potential annotation issues.\nt2\t5'UTR;3'UTR;\n"
        );
        assert_eq!(stats.transcripts, 1);
        assert_eq!(stats.issues, 2);

        let (output, stats) = run(
            "gtf",
            "chr1\tsrc\tgene\t1\t100\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tsrc\tmRNA\t1\t100\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tsrc\tCDS\t1\t4\t.\t+\t0\tgene_id \"g1\"; transcript_id \"t1\";\n",
            false,
            0.5,
        );
        assert_eq!(
            output,
            "#Found totally 1 transcripts with potential annotation issues.\nt1\tCDS;CDS;\n"
        );
        assert_eq!(stats.gxf_type, GxfType::Gtf);
        assert_eq!(stats.transcripts, 1);
        assert_eq!(stats.issues, 2);

        let (output, stats) = run(
            "invalid",
            "chr1\tsrc\tCDS\t1\t10\t.\t+\t0\tName=noParent\nchr1\tsrc\tCDS\t1.5\t10\t.\t+\t0\tParent=t1\nchr1\tsrc\tCDS\t1\t10\t.\t.\t0\tParent=t2\nchr1\tsrc\tCDS\t1\t10\t.\t+\t.\tParent=t3\nchr1\tsrc\tCDS\t1\t10\t.\t+\t3\tParent=t4\nchr1\tsrc\tCDS\t0\t10\t.\t+\t0\tParent=t5\n",
            false,
            0.5,
        );
        assert_eq!(
            output,
            "#Found totally 6 transcripts with potential annotation issues.\nt2\tCDS;Invalid strand: .;\nt3\tCDS;NO PHASE;\nt4\tCDS;Invalid phase: 3;\nNone\tMissing Parent attribute;\nt1\tInvalid start/end: 1.5-10;\nt5\tInvalid start/end: 0-10;\n"
        );
        assert_eq!(stats.transcripts, 6);
        assert_eq!(stats.issues, 9);

        let (output, stats) = run(
            "minus",
            "chr1\tsrc\tmRNA\t1\t300\t.\t-\t.\tID=tm\nchr1\tsrc\tCDS\t1\t100\t.\t-\t1\tParent=tm\nchr1\tsrc\tCDS\t101\t200\t.\t-\t2\tParent=tm\nchr1\tsrc\tCDS\t201\t300\t.\t-\t0\tParent=tm\n",
            false,
            0.5,
        );
        assert_eq!(
            output,
            "#Found totally 0 transcripts with potential annotation issues.\n"
        );
        assert_eq!(stats.transcripts, 0);

        let (output, stats) = run(
            "minus_wrong",
            "chr1\tsrc\tmRNA\t1\t300\t.\t-\t.\tID=tm\nchr1\tsrc\tCDS\t1\t100\t.\t-\t0\tParent=tm\nchr1\tsrc\tCDS\t101\t200\t.\t-\t0\tParent=tm\nchr1\tsrc\tCDS\t201\t300\t.\t-\t0\tParent=tm\n",
            false,
            0.5,
        );
        assert_eq!(
            output,
            "#Found totally 1 transcripts with potential annotation issues.\ntm\tINVALID PHASE;INVALID PHASE;\n"
        );
        assert_eq!(stats.issues, 2);

        let (output, stats) = run(
            "order",
            "chr1\tsrc\tCDS\t1\t10\t.\t+\t0\tParent=z\nchr1\tsrc\tCDS\t1\t10\t.\t+\t0\tParent=m\nchr1\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=b\nchr1\tsrc\tfive_prime_utr\t1\t100\t.\t+\t.\tParent=c\nchr1\tsrc\tCDS\t1\t100\t.\t+\t0\tParent=a\nchr1\tsrc\tCDS\t1\t10\t.\t+\t0\tParent=a\n",
            true,
            0.5,
        );
        assert_eq!(
            output,
            "#Found totally 4 transcripts with potential annotation issues.\nc\t5'UTR;\nm\tCDS;CDS;\nz\tCDS;CDS;\na\tINVALID PHASE;CDS;\n"
        );
        assert_eq!(stats.transcripts, 4);
        assert_eq!(stats.issues, 7);

        let (output, stats) = run(
            "lengths",
            "chr1\tsrc\tmRNA\t1\t20000\t.\t+\t.\tID=short\nchr1\tsrc\tCDS\t1\t89\t.\t+\t0\tParent=short\nchr1\tsrc\tmRNA\t1\t20000\t.\t+\t.\tID=long\nchr1\tsrc\tCDS\t1\t10501\t.\t+\t0\tParent=long\nchr1\tsrc\tmRNA\t1\t20000\t.\t+\t.\tID=ok\nchr1\tsrc\tCDS\t1\t90\t.\t+\t0\tParent=ok\nchr1\tsrc\tmRNA\t1\t20000\t.\t+\t.\tID=ok2\nchr1\tsrc\tCDS\t1\t10500\t.\t+\t0\tParent=ok2\n",
            false,
            0.5,
        );
        assert_eq!(
            output,
            "#Found totally 2 transcripts with potential annotation issues.\nlong\tCDS;CDS;\nshort\tCDS;CDS;\n"
        );
        assert_eq!(stats.issues, 4);

        let (output, stats) = run(
            "parents",
            "chr1\tsrc\tCDS\t1\t10\t.\t+\t0\tParent=t1,t2\nchr1\tsrc\tCDS\t1\t10\t.\t+\t0\tParent= t1 \n",
            false,
            0.5,
        );
        assert_eq!(
            output,
            "#Found totally 2 transcripts with potential annotation issues.\nt1\tCDS;INVALID PHASE;CDS;\nt2\tCDS;\n"
        );
        assert_eq!(stats.issues, 4);

        let (output, stats) = run(
            "clean",
            "chr1\tsrc\tgene\t1\t100\t.\t+\t.\tID=g1\n",
            false,
            0.5,
        );
        assert_eq!(
            output,
            "#Found totally 0 transcripts with potential annotation issues.\n"
        );
        assert_eq!(stats.issues, 0);
    }

    #[test]
    fn errors_and_output_paths_match_python() {
        let root = temp_path("errors");
        std::fs::create_dir_all(&root).unwrap();
        let undetected = root.join("undetected.gff3");
        let output = root.join("output.xls");
        std::fs::write(&undetected, "chr1\tsrc\tgene\t1\t2\t.\t+\t.\n").unwrap();
        assert_eq!(
            diagnose_gxf(&undetected, &output, false, 0.5).unwrap_err(),
            "Cannot decide whether the input file is GFF3 or GTF format."
        );

        let directory = root.to_string_lossy();
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", ""),
            "/tmp/in/sample.diagnosis.xls"
        );
        assert_eq!(
            resolve_output_path("sample.gff3", ""),
            "./sample.diagnosis.xls"
        );
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", &directory),
            root.join("sample.diagnosis.xls").to_string_lossy()
        );
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", "/tmp/explicit.xls"),
            "/tmp/explicit.xls"
        );
        let _ = std::fs::remove_dir_all(root);
    }
}
