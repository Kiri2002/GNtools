use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::LazyLock;
use std::sync::atomic::{AtomicU64, Ordering};

use gtk::glib;
use gtk::prelude::*;
use num_bigint::BigInt;
use regex::Regex;

use super::RunState;
use super::gxf_fix::fix_gxf;
use super::gxf_io::{
    GxfRecord, GxfType, detect_gxf_type, gtf_to_gff, parse_gxf_records, parse_python_bigint,
    read_gxf_text,
};

static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);
static MRNA_RE: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"(?i)(?:mRNA)|(?:transcript\b)").unwrap());
static CDS_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)cds").unwrap());
static EXON_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"(?i)exon").unwrap());

const KEEP_FEATURES: &[&str] = &[
    "mRNA",
    "antisense lncRNA",
    "antisense RNA",
    "ncRNA",
    "pseudogenic_transcript",
    "transcript",
    "lncRNA",
    "miRNA",
    "miRNA_primary_transcript",
    "PHAS21",
    "PHAS24",
];

#[derive(Debug)]
struct SplitStats {
    files: Vec<String>,
    genes: usize,
    genes_per_file: usize,
    records: usize,
}

#[derive(Debug, Clone)]
struct SplitEntry {
    chr: String,
    start: BigInt,
    end: BigInt,
    feature: String,
    parent: Option<String>,
    line: String,
}

fn keep_feature(feature: &str) -> bool {
    KEEP_FEATURES.contains(&feature) || CDS_RE.is_match(feature) || EXON_RE.is_match(feature)
}

fn collect_attr_order(input_path: &Path) -> Result<Vec<String>, String> {
    let text = read_gxf_text(input_path)?;
    let gxf_type = detect_gxf_type(&text)
        .ok_or_else(|| "Cannot decide whether the input file is GFF3 or GTF format.".to_string())?;
    let mut records = parse_gxf_records(&text, gxf_type)?;
    if gxf_type == GxfType::Gtf {
        for record in &mut records {
            gtf_to_gff(record);
        }
    }
    let mut order = Vec::new();
    let mut seen = HashSet::new();
    for record in &records {
        for (key, _) in &record.attributes {
            if seen.insert(key.clone()) {
                order.push(key.clone());
            }
        }
    }
    Ok(order)
}

fn joined(attributes: &[(String, Vec<String>)], key: &str) -> Option<String> {
    attributes
        .iter()
        .find(|(attribute_key, _)| attribute_key == key)
        .and_then(|(_, values)| {
            if values.is_empty() {
                None
            } else {
                Some(values.join(","))
            }
        })
}

fn decollapsed_line(
    record: &GxfRecord,
    attributes: &[(String, Vec<String>)],
    attr_order: &[String],
) -> String {
    let mut columns = vec![
        record.chr.clone(),
        record.source.clone(),
        record.feature.clone(),
        record.start.clone(),
        record.end.clone(),
        if record.score.is_empty() {
            ".".to_string()
        } else {
            record.score.clone()
        },
        if record.strand.is_empty() {
            ".".to_string()
        } else {
            record.strand.clone()
        },
        if record.phase.is_empty() {
            ".".to_string()
        } else {
            record.phase.clone()
        },
    ];
    columns.push(String::new());
    let mut text = columns.join("\t");
    for key in attr_order {
        let Some(value) = joined(attributes, key) else {
            continue;
        };
        text.push_str(&format!("{key}={value};"));
    }
    text.pop();
    text
}

fn make_entry(
    record: &GxfRecord,
    attributes: &[(String, Vec<String>)],
    attr_order: &[String],
) -> Result<SplitEntry, String> {
    let parent = attributes
        .iter()
        .find(|(key, _)| key == "Parent")
        .and_then(|(_, values)| values.first())
        .cloned();
    Ok(SplitEntry {
        chr: record.chr.clone(),
        start: parse_python_bigint(&record.start)?,
        end: parse_python_bigint(&record.end)?,
        feature: record.feature.clone(),
        parent,
        line: decollapsed_line(record, attributes, attr_order),
    })
}

fn prepare(
    input_path: &Path,
    work_dir: &Path,
    attr_order: &[String],
) -> Result<Vec<SplitEntry>, String> {
    let fixed_path = work_dir.join("fixed.gff3");
    fix_gxf(input_path, &fixed_path, None, true, |_: &str| {})?;
    let text = read_gxf_text(&fixed_path)?;
    let records = parse_gxf_records(&text, GxfType::Gff3)?;
    let mut decollapsed = Vec::new();
    for mut record in records {
        record.start = parse_python_bigint(&record.start)?.to_string();
        record.end = parse_python_bigint(&record.end)?.to_string();
        if !keep_feature(&record.feature) {
            continue;
        }
        if record.source.contains("TBtools") {
            continue;
        }
        let parents = record
            .attributes
            .iter()
            .find(|(key, _)| key == "Parent")
            .map(|(_, values)| values.clone())
            .unwrap_or_default();
        if parents.len() > 1 {
            for parent in parents {
                let mut attributes = record.attributes.clone();
                if let Some((_, values)) = attributes.iter_mut().find(|(key, _)| key == "Parent") {
                    *values = vec![parent];
                }
                decollapsed.push(make_entry(&record, &attributes, attr_order)?);
            }
        } else {
            decollapsed.push(make_entry(&record, &record.attributes, attr_order)?);
        }
    }
    Ok(decollapsed)
}

fn compare_entries(left: &SplitEntry, right: &SplitEntry) -> std::cmp::Ordering {
    left.chr
        .cmp(&right.chr)
        .then_with(|| left.start.cmp(&right.start))
        .then_with(|| right.end.cmp(&left.end))
        .then_with(|| left.feature.cmp(&right.feature))
}

fn gene_ids<'a>(entries: impl IntoIterator<Item = &'a SplitEntry>) -> HashSet<String> {
    let mut genes = HashSet::new();
    for entry in entries {
        if MRNA_RE.is_match(&entry.feature)
            && let Some(parent) = &entry.parent
        {
            genes.insert(parent.clone());
        }
    }
    genes
}

fn split_gxf<F: FnMut(&str)>(
    input_path: &Path,
    out_prefix: &str,
    num_of_file: i64,
    mut log: F,
) -> Result<SplitStats, String> {
    if !input_path.is_file() {
        return Err(format!(
            "Input GXF file not found: {}",
            input_path.to_string_lossy()
        ));
    }
    let num_of_file = num_of_file.max(1);
    let attr_order = collect_attr_order(input_path)?;
    let temp_id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
    let work_dir = std::env::temp_dir().join(format!(
        "TBtools.GXFsplit_{}_{}",
        std::process::id(),
        temp_id
    ));
    std::fs::create_dir_all(&work_dir).map_err(|error| error.to_string())?;
    let result = (|| -> Result<SplitStats, String> {
        log("[GXFSplit] Running GXF Fix first...");
        let entries = prepare(input_path, &work_dir, &attr_order)?;
        let mut sorted_entries = entries.clone();
        sorted_entries.sort_by(compare_entries);

        let mut chr2groups: Vec<(String, Vec<(BigInt, BigInt)>)> = Vec::new();
        let mut chr_index: HashMap<String, usize> = HashMap::new();
        for entry in &sorted_entries {
            let chr_position = if let Some(existing) = chr_index.get(&entry.chr).copied() {
                existing
            } else {
                chr_index.insert(entry.chr.clone(), chr2groups.len());
                chr2groups.push((entry.chr.clone(), Vec::new()));
                chr2groups.len() - 1
            };
            let groups = &mut chr2groups[chr_position].1;
            if groups.is_empty() {
                groups.push((entry.start.clone(), entry.end.clone()));
                continue;
            }
            let last = groups.last_mut().unwrap();
            if entry.start > last.1 {
                groups.push((entry.start.clone(), entry.end.clone()));
            } else if last.1 >= entry.end {
                continue;
            } else {
                last.1 = entry.end.clone();
            }
        }

        let total_genes = gene_ids(entries.iter()).len();
        let genes_per_file = total_genes / num_of_file as usize;
        log(&format!("[GXFSplit] Total genes: {total_genes}"));
        log(&format!("[GXFSplit] Genes per file: {genes_per_file}"));

        let mut files = Vec::new();
        let mut split_index = 1usize;
        let mut current_path = format!("{out_prefix}.split.{split_index}.gxf");
        let mut current = File::create(&current_path).map_err(|error| error.to_string())?;
        current
            .write_all(b"##gff-version 3\n")
            .map_err(|error| error.to_string())?;
        files.push(current_path.clone());
        let mut cumulative = 0usize;
        let mut cursor = 0usize;
        let usable = entries.len().saturating_sub(1);
        for (chr_id, groups) in &chr2groups {
            for (_group_start, group_end) in groups {
                let mut group_entries: Vec<&SplitEntry> = Vec::new();
                while cursor < usable {
                    let candidate = &entries[cursor];
                    if candidate.chr != *chr_id {
                        break;
                    }
                    if &candidate.start > group_end {
                        break;
                    }
                    group_entries.push(candidate);
                    cursor += 1;
                }
                group_entries.sort_by(|left, right| compare_entries(left, right));
                for entry in &group_entries {
                    current
                        .write_all(entry.line.as_bytes())
                        .map_err(|error| error.to_string())?;
                    current
                        .write_all(b"\n")
                        .map_err(|error| error.to_string())?;
                }
                cumulative += gene_ids(group_entries.iter().copied()).len();
                if cumulative <= genes_per_file {
                    continue;
                }
                current.flush().map_err(|error| error.to_string())?;
                cumulative = 0;
                split_index += 1;
                current_path = format!("{out_prefix}.split.{split_index}.gxf");
                current = File::create(&current_path).map_err(|error| error.to_string())?;
                current
                    .write_all(b"##gff-version 3\n")
                    .map_err(|error| error.to_string())?;
                files.push(current_path.clone());
            }
        }
        current.flush().map_err(|error| error.to_string())?;
        log(&format!("[GXFSplit] Wrote {} file(s).", files.len()));
        Ok(SplitStats {
            files,
            genes: total_genes,
            genes_per_file,
            records: entries.len(),
        })
    })();
    let _ = std::fs::remove_dir_all(&work_dir);
    result
}

fn input_stem(input: &str) -> String {
    super::python_stem::python_stem(input)
}

fn default_output_prefix(input: &str, output: &str) -> String {
    let derived = format!("{}.split", input_stem(input));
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

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GXF Split page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_gxf_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_gxf_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_prefix_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_prefix_btn")?;
    let num_spin = widget::<gtk::SpinButton>(builder, "num_files_spin")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_open_file_chooser(
        &input_btn,
        &input_entry,
        window,
        "Select Input GFF3/GTF File",
    );
    bind_save_file_chooser(&output_btn, &output_entry, window, "Set Output File Prefix");
    attach_input_drop(&input_entry);
    attach_output_drop(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_entry_for_run = input_entry.clone();
    let output_entry_for_run = output_entry.clone();
    let num_spin_for_run = num_spin.clone();
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    run_button.connect_clicked(move |_| {
        let in_path = input_entry_for_run.text().trim().to_string();
        let out_entry = output_entry_for_run.text().trim().to_string();
        let num_of_file = num_spin_for_run.value() as i64;
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_for_run,
                &format!(
                    "[GXFSplit] Error: input GXF file not found: {}",
                    if in_path.is_empty() {
                        "(not set)"
                    } else {
                        &in_path
                    }
                ),
            );
            return;
        }
        let out_prefix = default_output_prefix(&in_path, &out_entry);
        append_log(
            &log_for_run,
            &format!(
                "[GXFSplit] Starting: {in_path} -> {out_prefix}.split.*.gxf ({num_of_file} file(s))"
            ),
        );

        let input_for_worker = PathBuf::from(&in_path);
        let prefix_for_worker = out_prefix.clone();
        let log_for_update = log_for_run.clone();
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        let input_for_done = in_path;
        state.run_with_logs(
            move |logs: std::sync::mpsc::Sender<String>| {
                split_gxf(
                    &input_for_worker,
                    &prefix_for_worker,
                    num_of_file,
                    |message| {
                        let _ = logs.send(message.to_string());
                    },
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(
                        &log_for_done,
                        &format!(
                            "[GXFSplit] Finished: {} gene(s), {} record(s), {} file(s).",
                            stats.genes,
                            stats.records,
                            stats.files.len()
                        ),
                    );
                    let mut lines = vec![
                        "# GXF Split".to_string(),
                        format!("Input: {input_for_done}"),
                        format!("Genes: {}", stats.genes),
                        format!("Genes per file: {}", stats.genes_per_file),
                        format!("Records: {}", stats.records),
                        String::new(),
                        "Output files:".to_string(),
                    ];
                    lines.extend(stats.files.iter().map(|path| format!("  {path}")));
                    let mut text = lines.join("\n");
                    text.push('\n');
                    set_result(&result_for_done, &text);
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[GXFSplit] Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# GXF Split\n\nError:\n{error}\n"),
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

fn bind_save_file_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    title: &'static str,
) {
    super::file_chooser::bind_entry_chooser(
        button,
        entry,
        window,
        super::file_chooser::ChooserMode::Save,
        title,
    );
}

fn bind_open_file_chooser(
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

    fn temp_path(name: &str) -> PathBuf {
        let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
        std::env::temp_dir().join(format!(
            "gntools-rs-gxf-split-{}-{}-{}",
            std::process::id(),
            id,
            name
        ))
    }

    fn run_and_check(
        input: &Path,
        prefix: &Path,
        num: i64,
        log_fixture: &str,
        stats_fixture: &str,
        output_fixtures: &[&str],
    ) -> SplitStats {
        let mut logs = Vec::new();
        let stats = split_gxf(input, &prefix.to_string_lossy(), num, |message| {
            logs.push(message.to_string());
        })
        .unwrap();
        let mut log_text = logs.join("\n");
        log_text.push('\n');
        assert_eq!(log_text, log_fixture);
        let stats_text = format!(
            "genes={}\ngenes_per_file={}\nrecords={}\nfiles={}\n",
            stats.genes,
            stats.genes_per_file,
            stats.records,
            stats.files.len()
        );
        assert_eq!(stats_text, stats_fixture);
        assert_eq!(stats.files.len(), output_fixtures.len());
        for (index, expected) in output_fixtures.iter().enumerate() {
            assert_eq!(
                stats.files[index],
                format!("{}.split.{}.gxf", prefix.to_string_lossy(), index + 1)
            );
            assert_eq!(
                std::fs::read_to_string(&stats.files[index]).unwrap(),
                *expected
            );
        }
        stats
    }

    #[test]
    fn split_outputs_logs_and_stats_match_python() {
        let root = temp_path("gff");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("gff.gff3");
        std::fs::write(
            &input,
            include_str!("../../tests/fixtures/gxf_split/gff.in.gff3"),
        )
        .unwrap();
        let prefix = root.join("gff");
        let stats = run_and_check(
            &input,
            &prefix,
            2,
            include_str!("../../tests/fixtures/gxf_split/gff.logs.txt"),
            include_str!("../../tests/fixtures/gxf_split/gff.stats.txt"),
            &[
                include_str!("../../tests/fixtures/gxf_split/gff.split.1.gxf"),
                include_str!("../../tests/fixtures/gxf_split/gff.split.2.gxf"),
                include_str!("../../tests/fixtures/gxf_split/gff.split.3.gxf"),
            ],
        );
        assert_eq!(stats.genes, 3);
        assert_eq!(stats.genes_per_file, 1);
        assert_eq!(stats.records, 13);
        assert_eq!(
            std::fs::read_to_string(stats.files.last().unwrap()).unwrap(),
            "##gff-version 3\n"
        );
        let _ = std::fs::remove_dir_all(root);

        let root = temp_path("gtf");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("gtf.gtf");
        std::fs::write(
            &input,
            include_str!("../../tests/fixtures/gxf_split/gtf.in.gtf"),
        )
        .unwrap();
        let prefix = root.join("gtf");
        let stats = run_and_check(
            &input,
            &prefix,
            1,
            include_str!("../../tests/fixtures/gxf_split/gtf.logs.txt"),
            include_str!("../../tests/fixtures/gxf_split/gtf.stats.txt"),
            &[include_str!(
                "../../tests/fixtures/gxf_split/gtf.split.1.gxf"
            )],
        );
        assert_eq!(stats.genes, 2);
        assert_eq!(stats.genes_per_file, 2);
        assert_eq!(stats.records, 7);

        let zero_prefix = root.join("gtf0");
        run_and_check(
            &input,
            &zero_prefix,
            0,
            include_str!("../../tests/fixtures/gxf_split/gtf.logs.txt"),
            include_str!("../../tests/fixtures/gxf_split/gtf.stats.txt"),
            &[include_str!(
                "../../tests/fixtures/gxf_split/gtf.split.1.gxf"
            )],
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn split_errors_and_default_prefixes_match_python() {
        let root = temp_path("errors");
        std::fs::create_dir_all(&root).unwrap();
        let missing = root.join("missing.gff3");
        let prefix = root.join("out");
        assert_eq!(
            split_gxf(&missing, &prefix.to_string_lossy(), 2, |_| {}).unwrap_err(),
            format!("Input GXF file not found: {}", missing.display())
        );
        let undetected = root.join("undetected.gff3");
        std::fs::write(&undetected, "chr1\tsrc\tgene\t1\t2\t.\t+\t.\n").unwrap();
        assert_eq!(
            split_gxf(&undetected, &prefix.to_string_lossy(), 2, |_| {}).unwrap_err(),
            "Cannot decide whether the input file is GFF3 or GTF format."
        );
        assert_eq!(
            default_output_prefix("/tmp/in/sample.gff3", ""),
            "/tmp/in/sample.split"
        );
        assert_eq!(default_output_prefix("sample.gff3", ""), "./sample.split");
        let directory = root.to_string_lossy();
        assert_eq!(
            default_output_prefix("/tmp/in/sample.gff3", &directory),
            root.join("sample.split").to_string_lossy()
        );
        assert_eq!(
            default_output_prefix("/tmp/in/sample.gff3", "/tmp/explicit"),
            "/tmp/explicit"
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn huge_coordinates_round_trip_through_fix_and_split() {
        let root = temp_path("huge");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("huge.gff3");
        let start = "100000000000000000000000000000000000000000";
        let end = "100000000000000000000000000000000000000100";
        let gff = format!(
            "##gff-version 3\nchr1\tsrc\tgene\t{start}\t{end}\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t{start}\t{end}\t.\t+\t.\tID=m1;Parent=g1\nchr1\tsrc\texon\t{start}\t{end}\t.\t+\t.\tID=e1;Parent=m1\nchr1\tsrc\tCDS\t{start}\t{end}\t.\t+\t0\tID=c1;Parent=m1\n"
        );
        std::fs::write(&input, gff).unwrap();
        let prefix = root.join("huge.out");
        let stats = split_gxf(&input, &prefix.to_string_lossy(), 1, |_| {}).unwrap();
        let output: String = stats
            .files
            .iter()
            .map(|path| std::fs::read_to_string(path).unwrap())
            .collect();
        assert!(output.contains(start), "{output}");
        assert!(output.contains(end), "{output}");
        assert!(!output.contains(&i64::MAX.to_string()));
        let _ = std::fs::remove_dir_all(root);
    }
}
