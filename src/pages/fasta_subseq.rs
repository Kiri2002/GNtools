use std::collections::{BTreeSet, HashMap, HashSet};
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;
use num_bigint::BigInt;

use super::RunState;
use super::sequence_manipulate::{
    complement_sequence, decode_utf8_ignore, python_abspath, split_universal_lines,
};
use super::table_cast::{py_splitlines, python_repr};

const PREVIEW_LIMIT: usize = 20_000;
const DEFAULT_REGION_TEXT: &str = "# Example Input\n# GeneID\tScaffoldId\tStartBp\tEndBp\nGene1\tScaffold_1\t100000\t120000\nGene2\tScaffold_1\t143251\t132412\nGene3\tScaffold_5\t1254533\t1196524\n";

#[derive(Debug, Clone, PartialEq)]
pub struct Region {
    pub gene_id: String,
    pub scaffold_id: String,
    pub start: BigInt,
    pub end: BigInt,
}

#[derive(Debug)]
pub struct SubseqOutcome {
    pub summary: String,
    pub result: String,
}

fn parse_python_bigint(text: &str) -> Option<BigInt> {
    super::python_numeric::parse_python_bigint(text)
}

pub fn parse_region_lines(text: &str) -> (Vec<Region>, Vec<String>) {
    let mut regions = Vec::new();
    let mut errors = Vec::new();
    for (index, raw) in py_splitlines(text).into_iter().enumerate() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<String> = if line.contains('\t') {
            line.split('\t')
                .map(|part| part.trim().to_string())
                .collect()
        } else {
            line.split_whitespace().map(str::to_string).collect()
        };
        if parts.len() < 4 {
            errors.push(format!(
                "Line {}: expected 4 tab-separated fields (GeneId, ScaffoldId, StartBp, EndBp), got: {}",
                index + 1,
                python_repr(raw)
            ));
            continue;
        }
        let gene_id = parts[0].clone();
        let scaffold_id = parts[1].clone();
        let start_text = &parts[2];
        let end_text = &parts[3];
        if gene_id.is_empty() || scaffold_id.is_empty() {
            errors.push(format!(
                "Line {}: GeneId and ScaffoldId must not be empty.",
                index + 1
            ));
            continue;
        }
        let Some(start) = parse_python_bigint(start_text) else {
            errors.push(format!(
                "Line {}: StartBp and EndBp must be integers, got {}, {}.",
                index + 1,
                python_repr(start_text),
                python_repr(end_text)
            ));
            continue;
        };
        let Some(end) = parse_python_bigint(end_text) else {
            errors.push(format!(
                "Line {}: StartBp and EndBp must be integers, got {}, {}.",
                index + 1,
                python_repr(start_text),
                python_repr(end_text)
            ));
            continue;
        };
        regions.push(Region {
            gene_id,
            scaffold_id,
            start,
            end,
        });
    }
    (regions, errors)
}

pub fn read_fasta_records(
    fasta_path: &Path,
    wanted_ids: &HashSet<String>,
) -> Result<HashMap<String, String>, String> {
    let bytes = std::fs::read(fasta_path).map_err(|error| error.to_string())?;
    let text = decode_utf8_ignore(&bytes);
    let mut records: HashMap<String, String> = HashMap::new();
    let mut current_id: Option<String> = None;
    let mut chunks = String::new();
    for raw in split_universal_lines(&text) {
        let line = raw.trim();
        if let Some(header) = line.strip_prefix('>') {
            if let Some(record_id) = current_id.take() {
                records.insert(record_id, std::mem::take(&mut chunks));
            }
            let header = header.trim();
            let record_id = header.split_whitespace().next().unwrap_or("");
            if !record_id.is_empty()
                && wanted_ids.contains(record_id)
                && !records.contains_key(record_id)
            {
                current_id = Some(record_id.to_string());
            } else {
                current_id = None;
            }
            chunks.clear();
        } else if current_id.is_some() && !line.is_empty() {
            chunks.push_str(line);
        }
    }
    if let Some(record_id) = current_id {
        records.insert(record_id, chunks);
    }
    Ok(records)
}

pub fn reverse_complement(sequence: &str) -> String {
    let reversed: String = sequence.chars().rev().collect();
    complement_sequence(&reversed)
}

pub fn extract_subsequence(sequence: &str, start: BigInt, end: BigInt) -> Result<String, String> {
    if start < BigInt::from(1) || end < BigInt::from(1) {
        return Err("StartBp and EndBp must be >= 1".to_string());
    }
    let (low, high) = if start <= end {
        (start.clone(), end.clone())
    } else {
        (end.clone(), start.clone())
    };
    let length = BigInt::from(sequence.chars().count());
    if high > length {
        return Err(format!(
            "region {start}-{end} exceeds sequence length {length}"
        ));
    }
    let subsequence: String = sequence
        .chars()
        .skip(usize::try_from(&low - 1).unwrap_or(0))
        .take(usize::try_from(&high - &low + 1).unwrap_or(0))
        .collect();
    if start > end {
        Ok(reverse_complement(&subsequence))
    } else {
        Ok(subsequence)
    }
}

pub fn format_fasta_record(record_id: &str, sequence: &str, width: usize) -> String {
    let width = width.max(1);
    let mut output = format!(">{record_id}\n");
    let characters: Vec<char> = sequence.chars().collect();
    for chunk in characters.chunks(width) {
        output.extend(chunk.iter());
        output.push('\n');
    }
    output
}

pub fn extract_regions<F>(
    input_fa: &Path,
    output_fa: &Path,
    regions: &[Region],
    parse_error_count: usize,
    log: &mut F,
) -> Result<SubseqOutcome, String>
where
    F: FnMut(&str),
{
    let needed: BTreeSet<String> = regions
        .iter()
        .map(|region| region.scaffold_id.clone())
        .collect();
    log(&format!(
        "[Subseq] Reading FASTA records for {} scaffold(s)...",
        needed.len()
    ));
    let wanted: HashSet<String> = needed.iter().cloned().collect();
    let records = read_fasta_records(input_fa, &wanted)?;
    for scaffold in &needed {
        if !records.contains_key(scaffold) {
            log(&format!(
                "[Subseq] Warning: Scaffold not found in input FASTA: {scaffold}"
            ));
        }
    }

    let mut extracted: Vec<(String, String)> = Vec::new();
    let mut error_count = 0usize;
    let mut total_bases: u128 = 0;
    let mut preview = String::new();
    let mut preview_len = 0usize;
    for region in regions {
        let Some(sequence) = records.get(&region.scaffold_id) else {
            log(&format!(
                "[Subseq] Skip {}: scaffold '{}' not found.",
                region.gene_id, region.scaffold_id
            ));
            error_count += 1;
            continue;
        };
        match extract_subsequence(sequence, region.start.clone(), region.end.clone()) {
            Err(error) => {
                log(&format!(
                    "[Subseq] Skip {} ({}:{}-{}): {error}",
                    region.gene_id, region.scaffold_id, region.start, region.end
                ));
                error_count += 1;
            }
            Ok(subsequence) => {
                let bases = subsequence.chars().count();
                total_bases += bases as u128;
                log(&format!(
                    "[Subseq] {} <- {}:{}-{} ({bases} bp)",
                    region.gene_id, region.scaffold_id, region.start, region.end
                ));
                if preview_len < PREVIEW_LIMIT {
                    let text = format_fasta_record(&region.gene_id, &subsequence, 60);
                    let piece: String = text.chars().take(PREVIEW_LIMIT - preview_len).collect();
                    preview_len += piece.chars().count();
                    preview.push_str(&piece);
                }
                extracted.push((region.gene_id.clone(), subsequence));
            }
        }
    }

    let mut file = File::create(output_fa).map_err(|error| error.to_string())?;
    for (gene_id, subsequence) in &extracted {
        file.write_all(format_fasta_record(gene_id, subsequence, 60).as_bytes())
            .map_err(|error| error.to_string())?;
    }

    let mut result = format!(
        "Extraction finished.\nRegions in input: {}\nSequences written: {}\nSkipped/errors: {}\nTotal bases: {total_bases}\nOutput: {}\n",
        regions.len(),
        extracted.len(),
        error_count + parse_error_count,
        output_fa.display()
    );
    if !preview.is_empty() {
        result.push_str("\n--- Preview of output FASTA (first 20000 characters) ---\n");
        result.push_str(&preview);
        if preview_len >= PREVIEW_LIMIT {
            result.push_str("\n... (preview truncated)\n");
        }
    }
    let summary = format!(
        "[Subseq] Finished: {} sequence(s) written, {error_count} skipped, {total_bases} bases total.",
        extracted.len()
    );
    Ok(SubseqOutcome { summary, result })
}

fn directory_output_path(input_path: Option<&str>, directory: &str) -> String {
    let base = match input_path.map(super::python_stem::python_stem) {
        Some(stem) => format!("{}_subseq", stem),
        None => "subseq".to_string(),
    };
    Path::new(directory)
        .join(format!("{base}.fasta"))
        .to_string_lossy()
        .into_owned()
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Fasta Subseq page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_fasta_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_fasta_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_fasta_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_fasta_btn")?;
    let region_textview = widget::<gtk::TextView>(builder, "region_textview")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    region_textview.buffer().set_text(DEFAULT_REGION_TEXT);
    bind_file_chooser(
        &input_btn,
        &input_entry,
        window,
        ChooserMode::OpenFile,
        "Select Input Fasta File",
    );
    bind_file_chooser(
        &output_btn,
        &output_entry,
        window,
        ChooserMode::SaveFile,
        "Save Output Fasta File",
    );
    attach_input_drop(&input_entry);
    attach_output_drop(&output_entry, &input_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_entry_for_run = input_entry.clone();
    let output_entry_for_run = output_entry.clone();
    let region_textview_for_run = region_textview.clone();
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    run_button.connect_clicked(move |_| {
        let input_fa = input_entry_for_run.text().trim().to_string();
        let output_fa = output_entry_for_run.text().trim().to_string();
        let raw_regions = read_text(&region_textview_for_run);
        if input_fa.is_empty() || !Path::new(&input_fa).is_file() {
            append_log(
                &log_for_run,
                &format!(
                    "Error: Input FASTA file not found: {}",
                    if input_fa.is_empty() {
                        "(not set)"
                    } else {
                        &input_fa
                    }
                ),
            );
            return;
        }
        if output_fa.is_empty() {
            append_log(&log_for_run, "Error: Output FASTA file is not set.");
            return;
        }
        if python_abspath(Path::new(&input_fa)) == python_abspath(Path::new(&output_fa)) {
            append_log(
                &log_for_run,
                "Error: Output file must be different from the input file.",
            );
            return;
        }
        let absolute_output = python_abspath(Path::new(&output_fa));
        let out_dir = absolute_output
            .parent()
            .map(Path::to_path_buf)
            .unwrap_or_else(|| absolute_output.clone());
        if !out_dir.is_dir() {
            append_log(
                &log_for_run,
                &format!(
                    "Error: Output directory does not exist: {}",
                    out_dir.display()
                ),
            );
            return;
        }

        let (regions, parse_errors) = parse_region_lines(&raw_regions);
        for error in &parse_errors {
            append_log(&log_for_run, &format!("[Subseq] {error}"));
        }
        if regions.is_empty() {
            append_log(
                &log_for_run,
                "Error: No valid region lines found. Expected: GeneId<TAB>ScaffoldId<TAB>StartBp<TAB>EndBp",
            );
            return;
        }
        append_log(
            &log_for_run,
            &format!(
                "[Subseq] Starting extraction: {} region(s) from {input_fa} -> {output_fa}",
                regions.len()
            ),
        );

        let input_for_worker = PathBuf::from(&input_fa);
        let output_for_worker = PathBuf::from(&output_fa);
        let parse_error_count = parse_errors.len();
        let log_for_update = log_for_run.clone();
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                extract_regions(
                    &input_for_worker,
                    &output_for_worker,
                    &regions,
                    parse_error_count,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &result.summary);
                    set_result(&result_for_done, &result.result);
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[Subseq] Error: {error}"));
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

fn read_text(view: &gtk::TextView) -> String {
    let buffer = view.buffer();
    buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string()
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

fn attach_output_drop(entry: &gtk::Entry, input_entry: &gtk::Entry) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_entry = entry.clone();
    let input_entry = input_entry.clone();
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
            let input_fa = input_entry.text().trim().to_string();
            let output = directory_output_path(
                if input_fa.is_empty() {
                    None
                } else {
                    Some(&input_fa)
                },
                &path.to_string_lossy(),
            );
            drop_entry.set_text(&output);
        } else {
            drop_entry.set_text(&path.to_string_lossy());
        }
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
    let mode = match mode {
        ChooserMode::OpenFile => super::file_chooser::ChooserMode::Open,
        ChooserMode::SaveFile => super::file_chooser::ChooserMode::Save,
    };
    super::file_chooser::bind_entry_chooser(button, entry, window, mode, title);
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-subseq-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn wanted(ids: &[&str]) -> HashSet<String> {
        ids.iter().map(|id| (*id).to_string()).collect()
    }

    #[test]
    fn region_parsing_and_errors_match_python() {
        let region_text = "# comment\nGene1\tScaffold_1\t2\t4\nGene2\tScaffold_1\t5\t2\nGene3 Scaffold_2 1 3\nGene4\tScaffold_1\t0\t2\nGene5\tScaffold_1\t100\t200\nbadline\n\tScaffold\t1\t2\nG\tX\tnot\t3\nG2\tX\t3\n";
        let (regions, errors) = parse_region_lines(region_text);
        assert_eq!(
            regions,
            vec![
                Region {
                    gene_id: "Gene1".to_string(),
                    scaffold_id: "Scaffold_1".to_string(),
                    start: 2.into(),
                    end: 4.into()
                },
                Region {
                    gene_id: "Gene2".to_string(),
                    scaffold_id: "Scaffold_1".to_string(),
                    start: 5.into(),
                    end: 2.into()
                },
                Region {
                    gene_id: "Gene3".to_string(),
                    scaffold_id: "Scaffold_2".to_string(),
                    start: 1.into(),
                    end: 3.into()
                },
                Region {
                    gene_id: "Gene4".to_string(),
                    scaffold_id: "Scaffold_1".to_string(),
                    start: 0.into(),
                    end: 2.into()
                },
                Region {
                    gene_id: "Gene5".to_string(),
                    scaffold_id: "Scaffold_1".to_string(),
                    start: 100.into(),
                    end: 200.into()
                }
            ]
        );
        assert_eq!(
            errors,
            vec![
                "Line 7: expected 4 tab-separated fields (GeneId, ScaffoldId, StartBp, EndBp), got: 'badline'".to_string(),
                "Line 8: expected 4 tab-separated fields (GeneId, ScaffoldId, StartBp, EndBp), got: '\\tScaffold\\t1\\t2'".to_string(),
                "Line 9: StartBp and EndBp must be integers, got 'not', '3'.".to_string(),
                "Line 10: expected 4 tab-separated fields (GeneId, ScaffoldId, StartBp, EndBp), got: 'G2\\tX\\t3'".to_string()
            ]
        );
        assert_eq!(
            parse_region_lines("G\tS\t1_0\t+12\n"),
            (
                vec![Region {
                    gene_id: "G".to_string(),
                    scaffold_id: "S".to_string(),
                    start: 10.into(),
                    end: 12.into()
                }],
                Vec::new()
            )
        );
    }

    #[test]
    fn fasta_reader_subsequence_and_formatting_match_python() {
        let root = temp_path("reader");
        std::fs::create_dir_all(&root).unwrap();
        let fasta = root.join("in.fa");
        std::fs::write(
            &fasta,
            ">S1\tfirst\nA C\nGG\n> S1 duplicate\nTTTT\n> S2 desc\nACGT\n>S3\nNN\n",
        )
        .unwrap();
        let records = read_fasta_records(&fasta, &wanted(&["S1", "S2"])).unwrap();
        assert_eq!(records.get("S1").map(String::as_str), Some("A CGG"));
        assert_eq!(records.get("S2").map(String::as_str), Some("ACGT"));
        assert!(!records.contains_key("S3"));
        let duplicate = read_fasta_records(&fasta, &wanted(&["S1"])).unwrap();
        assert_eq!(duplicate.get("S1").map(String::as_str), Some("A CGG"));

        assert_eq!(
            extract_subsequence("ACGTN", 2.into(), 4.into()).unwrap(),
            "CGT"
        );
        assert_eq!(
            extract_subsequence("ACGTN", 5.into(), 2.into()).unwrap(),
            "NACG"
        );
        assert_eq!(
            extract_subsequence("ACGTN", 1.into(), 0.into()).unwrap_err(),
            "StartBp and EndBp must be >= 1"
        );
        assert_eq!(
            extract_subsequence("ACGTN", 1.into(), 6.into()).unwrap_err(),
            "region 1-6 exceeds sequence length 5"
        );
        assert_eq!(format_fasta_record("id", "", 60), ">id\n");
        assert_eq!(format_fasta_record("id", "ACGTN", 60), ">id\nACGTN\n");
        assert_eq!(
            format_fasta_record("id", &"A".repeat(65), 60),
            format!(">id\n{}\nAAAAA\n", "A".repeat(60))
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn extraction_output_logs_and_preview_match_python() {
        let root = temp_path("extract");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("in.fa");
        let output = root.join("out.fa");
        std::fs::write(
            &input,
            ">Scaffold_1 description\nA C G T N\n>Scaffold_2\nTTTTT\n",
        )
        .unwrap();
        let regions = vec![
            Region {
                gene_id: "Gene1".to_string(),
                scaffold_id: "Scaffold_1".to_string(),
                start: 2.into(),
                end: 4.into(),
            },
            Region {
                gene_id: "Gene2".to_string(),
                scaffold_id: "Scaffold_1".to_string(),
                start: 5.into(),
                end: 2.into(),
            },
            Region {
                gene_id: "Gene3".to_string(),
                scaffold_id: "Scaffold_2".to_string(),
                start: 1.into(),
                end: 3.into(),
            },
            Region {
                gene_id: "Gene4".to_string(),
                scaffold_id: "Missing".to_string(),
                start: 1.into(),
                end: 2.into(),
            },
        ];
        let mut logs = Vec::new();
        let outcome = extract_regions(&input, &output, &regions, 0, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(
            logs,
            vec![
                "[Subseq] Reading FASTA records for 3 scaffold(s)...".to_string(),
                "[Subseq] Warning: Scaffold not found in input FASTA: Missing".to_string(),
                "[Subseq] Gene1 <- Scaffold_1:2-4 (3 bp)".to_string(),
                "[Subseq] Gene2 <- Scaffold_1:5-2 (4 bp)".to_string(),
                "[Subseq] Gene3 <- Scaffold_2:1-3 (3 bp)".to_string(),
                "[Subseq] Skip Gene4: scaffold 'Missing' not found.".to_string()
            ]
        );
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            ">Gene1\n C \n>Gene2\nC G \n>Gene3\nTTT\n"
        );
        assert_eq!(
            outcome.summary,
            "[Subseq] Finished: 3 sequence(s) written, 1 skipped, 10 bases total."
        );
        assert_eq!(
            outcome.result,
            format!(
                "Extraction finished.\nRegions in input: 4\nSequences written: 3\nSkipped/errors: 1\nTotal bases: 10\nOutput: {}\n\n--- Preview of output FASTA (first 20000 characters) ---\n>Gene1\n C \n>Gene2\nC G \n>Gene3\nTTT\n",
                output.display()
            )
        );

        let long_output = root.join("long.fa");
        let long_regions = vec![Region {
            gene_id: "Long".to_string(),
            scaffold_id: "S".to_string(),
            start: 1.into(),
            end: 20_001.into(),
        }];
        let long_input = root.join("long-input.fa");
        std::fs::write(&long_input, format!(">S\n{}\n", "A".repeat(20_001))).unwrap();
        let outcome =
            extract_regions(&long_input, &long_output, &long_regions, 2, &mut |_| {}).unwrap();
        assert!(outcome.result.ends_with("\n... (preview truncated)\n"));
        assert!(outcome.result.contains("Skipped/errors: 2\n"));
        assert_eq!(
            std::fs::read_to_string(&long_output)
                .unwrap()
                .chars()
                .count(),
            ">Long\n".chars().count() + 20_001 + (20_001_usize.div_ceil(60))
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn directory_output_paths_match_python() {
        let root = temp_path("dirname");
        std::fs::create_dir_all(&root).unwrap();
        let directory = root.to_string_lossy();
        assert_eq!(
            directory_output_path(Some("/tmp/in/sample.fa"), &directory),
            root.join("sample_subseq.fasta").to_string_lossy()
        );
        assert_eq!(
            directory_output_path(None, &directory),
            root.join("subseq.fasta").to_string_lossy()
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn huge_region_coordinates_are_not_saturated() {
        let huge = "340282366920938463463374607431768211456";
        let (regions, errors) = parse_region_lines(&format!("G\tS\t1\t{huge}\n"));
        assert!(errors.is_empty());
        assert_eq!(regions[0].end.to_string(), huge);
        assert_eq!(
            extract_subsequence("ACGTN", 1.into(), huge.parse().unwrap()).unwrap_err(),
            format!("region 1-{huge} exceeds sequence length 5")
        );
    }
}
