use std::collections::{HashMap, HashSet};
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
struct PatchStats {
    records: usize,
    deleted: usize,
    conflict_patch: usize,
    conflict_id: usize,
    deleted_path: String,
    conflict_patch_path: String,
    conflict_id_path: String,
}

#[derive(Debug, Clone)]
struct PatchEntry {
    chr: String,
    start: BigInt,
    end: BigInt,
    feature: String,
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

fn line_for(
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

fn parse_ids_parents(line: &str) -> (Vec<String>, Vec<String>) {
    let Some(attribute_text) = line.split('\t').nth(8) else {
        return (Vec::new(), Vec::new());
    };
    let mut ids = Vec::new();
    let mut parents = Vec::new();
    for item in attribute_text.split(';') {
        let Some((key, value)) = item.split_once('=') else {
            continue;
        };
        if key == "ID" {
            ids = value.split(',').map(str::to_string).collect();
        } else if key == "Parent" {
            parents = value.split(',').map(str::to_string).collect();
        }
    }
    (ids, parents)
}

fn make_entry(
    record: &GxfRecord,
    attributes: &[(String, Vec<String>)],
    attr_order: &[String],
) -> Result<PatchEntry, String> {
    let line = line_for(record, attributes, attr_order);
    Ok(PatchEntry {
        chr: record.chr.clone(),
        start: parse_python_bigint(&record.start)?,
        end: parse_python_bigint(&record.end)?,
        feature: record.feature.clone(),
        line,
    })
}

fn prepare(
    input_path: &Path,
    work_dir: &Path,
    attr_order: &[String],
    label: &str,
) -> Result<Vec<PatchEntry>, String> {
    let fixed_path = work_dir.join(format!("{label}.fixed.gff3"));
    fix_gxf(input_path, &fixed_path, None, true, |_: &str| {})?;
    let text = read_gxf_text(&fixed_path)?;
    let records = parse_gxf_records(&text, GxfType::Gff3)?;
    let mut entries = Vec::new();
    for mut record in records {
        record.start = parse_python_bigint(&record.start)?.to_string();
        record.end = parse_python_bigint(&record.end)?.to_string();
        if !keep_feature(&record.feature) || record.source.contains("TBtools") {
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
                entries.push(make_entry(&record, &attributes, attr_order)?);
            }
        } else {
            entries.push(make_entry(&record, &record.attributes, attr_order)?);
        }
    }
    Ok(entries)
}

fn compare_entries(left: &PatchEntry, right: &PatchEntry) -> std::cmp::Ordering {
    left.chr
        .cmp(&right.chr)
        .then_with(|| left.start.cmp(&right.start))
        .then_with(|| right.end.cmp(&left.end))
        .then_with(|| left.feature.cmp(&right.feature))
}

fn compare_regions(left: &PatchEntry, right: &PatchEntry) -> std::cmp::Ordering {
    left.chr
        .cmp(&right.chr)
        .then_with(|| left.start.cmp(&right.start))
        .then_with(|| right.end.cmp(&left.end))
}

fn region_groups(entries: &[&PatchEntry]) -> Vec<(String, Vec<(BigInt, BigInt)>)> {
    let mut sorted = entries.to_vec();
    sorted.sort_by(|left, right| compare_regions(left, right));
    let mut chr2groups: Vec<(String, Vec<(BigInt, BigInt)>)> = Vec::new();
    let mut chr_index: HashMap<String, usize> = HashMap::new();
    for entry in sorted {
        let position = if let Some(existing) = chr_index.get(&entry.chr).copied() {
            existing
        } else {
            chr_index.insert(entry.chr.clone(), chr2groups.len());
            chr2groups.push((entry.chr.clone(), Vec::new()));
            chr2groups.len() - 1
        };
        let groups = &mut chr2groups[position].1;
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
    chr2groups
}

fn write_lines(path: &str, lines: &[String]) -> Result<(), String> {
    let mut text = String::new();
    for line in lines {
        text.push_str(line);
        text.push('\n');
    }
    std::fs::write(path, text).map_err(|error| error.to_string())
}

fn clean_timestamp() -> String {
    glib::DateTime::now_local()
        .or_else(|_| glib::DateTime::now_utc())
        .and_then(|date_time| date_time.format("%Y%m%d%H%M%S"))
        .map(|value| value.to_string())
        .unwrap_or_default()
}

fn patch_gxf<F: FnMut(&str)>(
    ref_path: &Path,
    patch_path: &Path,
    out_path: &Path,
    log: F,
) -> Result<PatchStats, String> {
    let stamp = clean_timestamp();
    patch_gxf_with_stamp(ref_path, patch_path, out_path, &stamp, log)
}

fn patch_gxf_with_stamp<F: FnMut(&str)>(
    ref_path: &Path,
    patch_path: &Path,
    out_path: &Path,
    stamp: &str,
    mut log: F,
) -> Result<PatchStats, String> {
    for path in [ref_path, patch_path] {
        if !path.is_file() {
            return Err(format!("Input GXF file not found: {}", path.display()));
        }
    }
    let mut attr_order = Vec::new();
    let mut seen = HashSet::new();
    for path in [ref_path, patch_path] {
        for key in collect_attr_order(path)? {
            if seen.insert(key.clone()) {
                attr_order.push(key);
            }
        }
    }

    let temp_id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
    let work_dir = std::env::temp_dir().join(format!(
        "TBtools.GXFpatch_{}_{}",
        std::process::id(),
        temp_id
    ));
    std::fs::create_dir_all(&work_dir).map_err(|error| error.to_string())?;
    let result = (|| -> Result<PatchStats, String> {
        log("[GXFPatch] Running GXF Fix on both inputs...");
        let ref_entries = prepare(ref_path, &work_dir, &attr_order, "ref")?;
        let patch_entries = prepare(patch_path, &work_dir, &attr_order, "patch")?;

        let combined: Vec<&PatchEntry> = ref_entries.iter().chain(patch_entries.iter()).collect();
        let chr2groups = region_groups(&combined);

        let out_text = out_path.to_string_lossy().into_owned();
        let success_path = format!("{out_text}.region.success.tmp");
        let deleted_path = format!("{out_text}.region.deleted.gff3");
        let conflict_patch_path = format!("{out_text}.region.conflict.patch.gff3");
        let conflict_id_path = format!("{out_text}.region.conflict.ID.gff3");

        let marker_gt = ">".repeat(66);
        let marker_eq = "=".repeat(66);
        let marker_lt = "<".repeat(66);
        let mut success: Vec<String> = Vec::new();
        let mut deleted: Vec<String> = Vec::new();
        let mut conflicts: Vec<String> = Vec::new();
        let mut cursor_ref = 0usize;
        let mut cursor_patch = 0usize;
        let usable_ref = ref_entries.len().saturating_sub(1);
        let usable_patch = patch_entries.len().saturating_sub(1);
        for (chr_id, groups) in &chr2groups {
            for (_group_start, group_end) in groups {
                let mut group_ref: Vec<&PatchEntry> = Vec::new();
                while cursor_ref < usable_ref {
                    let candidate = &ref_entries[cursor_ref];
                    if candidate.chr != *chr_id || &candidate.start > group_end {
                        break;
                    }
                    group_ref.push(candidate);
                    cursor_ref += 1;
                }
                let mut group_patch: Vec<&PatchEntry> = Vec::new();
                while cursor_patch < usable_patch {
                    let candidate = &patch_entries[cursor_patch];
                    if candidate.chr != *chr_id || &candidate.start > group_end {
                        break;
                    }
                    group_patch.push(candidate);
                    cursor_patch += 1;
                }

                if group_ref.is_empty() && group_patch.is_empty() {
                    continue;
                }
                if group_ref.is_empty() {
                    for entry in &group_patch {
                        success.push(format!("{};gsaman=\"novel:{stamp}\"", entry.line));
                    }
                    continue;
                }
                if group_patch.is_empty() {
                    for entry in &group_ref {
                        deleted.push(format!("{};gsaman=\"delete:{stamp}\"", entry.line));
                    }
                    continue;
                }

                group_ref.sort_by(|left, right| compare_entries(left, right));
                group_patch.sort_by(|left, right| compare_entries(left, right));
                let ref_text = group_ref
                    .iter()
                    .map(|entry| entry.line.as_str())
                    .collect::<String>();
                let patch_text = group_patch
                    .iter()
                    .map(|entry| entry.line.as_str())
                    .collect::<String>();
                if ref_text == patch_text {
                    for entry in &group_patch {
                        success.push(entry.line.clone());
                    }
                    continue;
                }
                if !ref_text.contains("gsaman=\"patch:") {
                    for entry in &group_patch {
                        success.push(format!("{};gsaman=\"patch:{stamp}\"", entry.line));
                    }
                    continue;
                }
                conflicts.push(format!("{marker_gt}{}", group_ref[0].line));
                for entry in &group_ref[1..] {
                    conflicts.push(entry.line.clone());
                }
                conflicts.push(marker_eq.clone());
                for entry in &group_ref {
                    conflicts.push(format!("{};gsaman=\"patch:{stamp}\"", entry.line));
                }
                conflicts.push(marker_lt.clone());
            }
        }

        write_lines(&success_path, &success)?;
        write_lines(&deleted_path, &deleted)?;
        write_lines(&conflict_patch_path, &conflicts)?;

        let mut seed_ids: HashSet<String> = HashSet::new();
        let mut conflict_ids: HashSet<String> = HashSet::new();
        for line in &success {
            let (ids, _) = parse_ids_parents(line);
            for id in ids {
                if !seed_ids.insert(id.clone()) {
                    conflict_ids.insert(id);
                }
            }
        }
        let mut conflict_id_lines = Vec::new();
        let mut final_lines = Vec::new();
        for line in &success {
            let (ids, parents) = parse_ids_parents(line);
            let is_conflict = ids.iter().any(|id| conflict_ids.contains(id))
                || parents.iter().any(|parent| conflict_ids.contains(parent));
            if is_conflict {
                conflict_id_lines.push(line.clone());
            } else {
                final_lines.push(line.clone());
            }
        }
        write_lines(&conflict_id_path, &conflict_id_lines)?;
        write_lines(&out_text, &final_lines)?;
        std::fs::remove_file(&success_path).map_err(|error| error.to_string())?;
        log(&format!(
            "[GXFPatch] Finished: {} record(s) written.",
            final_lines.len()
        ));
        Ok(PatchStats {
            records: final_lines.len(),
            deleted: deleted.len(),
            conflict_patch: conflicts.len(),
            conflict_id: conflict_id_lines.len(),
            deleted_path,
            conflict_patch_path,
            conflict_id_path,
        })
    })();
    let _ = std::fs::remove_dir_all(&work_dir);
    result
}

fn input_stem(input: &str) -> String {
    super::python_stem::python_stem(input)
}

fn default_output_path(ref_path: &str, output: &str) -> String {
    let derived = format!("{}.patched.gff3", input_stem(ref_path));
    if !output.is_empty() {
        if Path::new(output).is_dir() {
            return Path::new(output)
                .join(&derived)
                .to_string_lossy()
                .into_owned();
        }
        return output.to_string();
    }
    let ref_file = Path::new(ref_path);
    let parent = ref_file
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    parent.join(derived).to_string_lossy().into_owned()
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GXF Patch page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let ref_entry = widget::<gtk::Entry>(builder, "ref_gxf_entry")?;
    let ref_btn = widget::<gtk::Button>(builder, "ref_gxf_btn")?;
    let patch_entry = widget::<gtk::Entry>(builder, "patch_gxf_entry")?;
    let patch_btn = widget::<gtk::Button>(builder, "patch_gxf_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_gxf_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_gxf_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_file_chooser(
        &ref_btn,
        &ref_entry,
        window,
        false,
        "Select Reference GXF File",
    );
    bind_file_chooser(
        &patch_btn,
        &patch_entry,
        window,
        false,
        "Select Patch GXF File",
    );
    bind_file_chooser(
        &output_btn,
        &output_entry,
        window,
        true,
        "Save Patched GXF File",
    );
    attach_drop(&ref_entry, false);
    attach_drop(&patch_entry, false);
    attach_drop(&output_entry, true);

    let state = RunState::new(run_button.clone(), progress_bar);
    let ref_entry_for_run = ref_entry.clone();
    let patch_entry_for_run = patch_entry.clone();
    let output_entry_for_run = output_entry.clone();
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    run_button.connect_clicked(move |_| {
        let ref_path = ref_entry_for_run.text().trim().to_string();
        let patch_path = patch_entry_for_run.text().trim().to_string();
        let out_entry = output_entry_for_run.text().trim().to_string();
        if ref_path.is_empty() || !Path::new(&ref_path).is_file() {
            append_log(
                &log_for_run,
                &format!(
                    "[GXFPatch] Error: reference GXF file not found: {}",
                    if ref_path.is_empty() {
                        "(not set)"
                    } else {
                        &ref_path
                    }
                ),
            );
            return;
        }
        if patch_path.is_empty() || !Path::new(&patch_path).is_file() {
            append_log(
                &log_for_run,
                &format!(
                    "[GXFPatch] Error: patch GXF file not found: {}",
                    if patch_path.is_empty() {
                        "(not set)"
                    } else {
                        &patch_path
                    }
                ),
            );
            return;
        }
        let out_path = default_output_path(&ref_path, &out_entry);
        append_log(
            &log_for_run,
            &format!("[GXFPatch] Starting: {ref_path} + {patch_path} -> {out_path}"),
        );

        let ref_for_worker = PathBuf::from(&ref_path);
        let patch_for_worker = PathBuf::from(&patch_path);
        let output_for_worker = PathBuf::from(&out_path);
        let log_for_update = log_for_run.clone();
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        let ref_for_done = ref_path;
        let patch_for_done = patch_path;
        let output_for_done = out_path;
        state.run_with_logs(
            move |logs: std::sync::mpsc::Sender<String>| {
                patch_gxf(
                    &ref_for_worker,
                    &patch_for_worker,
                    &output_for_worker,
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
                            "[GXFPatch] Finished: {} record(s), {} deleted, {} conflict-ID record(s).",
                            stats.records, stats.deleted, stats.conflict_id
                        ),
                    );
                    for path in [
                        &stats.deleted_path,
                        &stats.conflict_patch_path,
                        &stats.conflict_id_path,
                    ] {
                        append_log(&log_for_done, &format!("[GXFPatch] Output: {path}"));
                    }
                    set_result(
                        &result_for_done,
                        &format!(
                            "# GXF Patch\nReference: {ref_for_done}\nPatch: {patch_for_done}\nOutput: {output_for_done}\nRecords: {}\nDeleted records: {}\nConflict patch lines: {}\nConflict-ID records: {}\n\nExtra files:\n  {}\n  {}\n  {}\n",
                            stats.records,
                            stats.deleted,
                            stats.conflict_patch,
                            stats.conflict_id,
                            stats.deleted_path,
                            stats.conflict_patch_path,
                            stats.conflict_id_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[GXFPatch] Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# GXF Patch\n\nError:\n{error}\n"),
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

fn attach_drop(entry: &gtk::Entry, allow_directory: bool) {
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
        if path.is_dir() && !allow_directory {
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
    save: bool,
    title: &'static str,
) {
    super::file_chooser::bind_entry_chooser(
        button,
        entry,
        window,
        if save {
            super::file_chooser::ChooserMode::Save
        } else {
            super::file_chooser::ChooserMode::Open
        },
        title,
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    const STAMP: &str = "20260102030405";

    fn temp_path(name: &str) -> PathBuf {
        let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
        std::env::temp_dir().join(format!(
            "gntools-rs-gxf-patch-{}-{}-{}",
            std::process::id(),
            id,
            name
        ))
    }

    fn read(path: &Path) -> String {
        std::fs::read_to_string(path).unwrap()
    }

    #[test]
    fn patch_outputs_logs_and_stats_match_python() {
        let root = temp_path("main");
        std::fs::create_dir_all(&root).unwrap();
        let ref_path = root.join("ref.gff3");
        let patch_path = root.join("patch.gff3");
        std::fs::write(
            &ref_path,
            include_str!("../../tests/fixtures/gxf_patch/main.ref.in.gff3"),
        )
        .unwrap();
        std::fs::write(
            &patch_path,
            include_str!("../../tests/fixtures/gxf_patch/main.patch.in.gff3"),
        )
        .unwrap();
        let output = root.join("main.patched.gff3");
        let mut logs = Vec::new();
        let stats = patch_gxf_with_stamp(&ref_path, &patch_path, &output, STAMP, |message| {
            logs.push(message.to_string());
        })
        .unwrap();
        assert_eq!(
            read(&output),
            include_str!("../../tests/fixtures/gxf_patch/main.out.gff3")
        );
        assert_eq!(
            read(Path::new(&stats.deleted_path)),
            include_str!("../../tests/fixtures/gxf_patch/main.deleted.gff3")
        );
        assert_eq!(
            read(Path::new(&stats.conflict_patch_path)),
            include_str!("../../tests/fixtures/gxf_patch/main.conflict.patch.gff3")
        );
        assert_eq!(
            read(Path::new(&stats.conflict_id_path)),
            include_str!("../../tests/fixtures/gxf_patch/main.conflict.id.gff3")
        );
        let mut log_text = logs.join("\n");
        log_text.push('\n');
        assert_eq!(
            log_text,
            include_str!("../../tests/fixtures/gxf_patch/main.logs.txt")
        );
        assert_eq!(stats.records, 7);
        assert_eq!(stats.deleted, 2);
        assert_eq!(stats.conflict_patch, 4);
        assert_eq!(stats.conflict_id, 3);
        let stats_text = format!(
            "records={}\ndeleted={}\nconflict_patch={}\nconflict_id={}\n",
            stats.records, stats.deleted, stats.conflict_patch, stats.conflict_id
        );
        assert_eq!(
            stats_text,
            include_str!("../../tests/fixtures/gxf_patch/main.stats.txt")
        );
        let _ = std::fs::remove_dir_all(root);

        let root = temp_path("same");
        std::fs::create_dir_all(&root).unwrap();
        let ref_path = root.join("same.gff3");
        let patch_path = root.join("same_patch.gff3");
        let content = include_str!("../../tests/fixtures/gxf_patch/same.ref.in.gff3");
        std::fs::write(&ref_path, content).unwrap();
        std::fs::write(&patch_path, content).unwrap();
        let output = root.join("same.patched.gff3");
        let mut logs = Vec::new();
        let stats = patch_gxf_with_stamp(&ref_path, &patch_path, &output, STAMP, |message| {
            logs.push(message.to_string());
        })
        .unwrap();
        assert_eq!(
            read(&output),
            include_str!("../../tests/fixtures/gxf_patch/same.out.gff3")
        );
        let mut log_text = logs.join("\n");
        log_text.push('\n');
        assert_eq!(
            log_text,
            include_str!("../../tests/fixtures/gxf_patch/same.logs.txt")
        );
        assert_eq!(stats.records, 3);
        assert_eq!(stats.deleted, 0);
        assert_eq!(stats.conflict_patch, 0);
        assert_eq!(stats.conflict_id, 0);
        assert_eq!(read(Path::new(&stats.deleted_path)), "");
        assert_eq!(read(Path::new(&stats.conflict_patch_path)), "");
        assert_eq!(read(Path::new(&stats.conflict_id_path)), "");
        let _ = std::fs::remove_dir_all(root);

        let root = temp_path("gtf");
        std::fs::create_dir_all(&root).unwrap();
        let ref_path = root.join("ref.gtf");
        let patch_path = root.join("patch.gtf");
        let content = include_str!("../../tests/fixtures/gxf_patch/gtf.ref.in.gtf");
        std::fs::write(&ref_path, content).unwrap();
        std::fs::write(&patch_path, content).unwrap();
        let output = root.join("gtf.patched.gff3");
        let mut logs = Vec::new();
        let stats = patch_gxf_with_stamp(&ref_path, &patch_path, &output, STAMP, |message| {
            logs.push(message.to_string());
        })
        .unwrap();
        assert_eq!(
            read(&output),
            include_str!("../../tests/fixtures/gxf_patch/gtf.out.gff3")
        );
        let mut log_text = logs.join("\n");
        log_text.push('\n');
        assert_eq!(
            log_text,
            include_str!("../../tests/fixtures/gxf_patch/gtf.logs.txt")
        );
        assert_eq!(stats.records, 4);
        assert_eq!(read(Path::new(&stats.deleted_path)), "");
        assert_eq!(read(Path::new(&stats.conflict_patch_path)), "");
        assert_eq!(read(Path::new(&stats.conflict_id_path)), "");
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn patch_errors_and_default_paths_match_python() {
        let root = temp_path("errors");
        std::fs::create_dir_all(&root).unwrap();
        let missing = root.join("missing.gff3");
        let patch = root.join("patch.gff3");
        let output = root.join("out.gff3");
        assert_eq!(
            patch_gxf_with_stamp(&missing, &patch, &output, STAMP, |_| {}).unwrap_err(),
            format!("Input GXF file not found: {}", missing.display())
        );
        std::fs::write(&patch, "chr1\tsrc\tmRNA\t1\t2\t.\t+\t.\tID=t1\n").unwrap();
        assert_eq!(
            patch_gxf_with_stamp(&patch, &missing, &output, STAMP, |_| {}).unwrap_err(),
            format!("Input GXF file not found: {}", missing.display())
        );
        let undetected = root.join("undetected.gff3");
        std::fs::write(&undetected, "chr1\tsrc\tgene\t1\t2\t.\t+\t.\n").unwrap();
        assert_eq!(
            patch_gxf_with_stamp(&patch, &undetected, &output, STAMP, |_| {}).unwrap_err(),
            "Cannot decide whether the input file is GFF3 or GTF format."
        );
        assert_eq!(
            default_output_path("/tmp/in/sample.gff3", ""),
            "/tmp/in/sample.patched.gff3"
        );
        assert_eq!(
            default_output_path("sample.gff3", ""),
            "./sample.patched.gff3"
        );
        let directory = root.to_string_lossy();
        assert_eq!(
            default_output_path("/tmp/in/sample.gff3", &directory),
            root.join("sample.patched.gff3").to_string_lossy()
        );
        assert_eq!(
            default_output_path("/tmp/in/sample.gff3", "/tmp/explicit.gff3"),
            "/tmp/explicit.gff3"
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn huge_coordinates_round_trip_through_patch() {
        let root = temp_path("huge");
        std::fs::create_dir_all(&root).unwrap();
        let start = "100000000000000000000000000000000000000000";
        let end = "100000000000000000000000000000000000000100";
        let gff = format!(
            "##gff-version 3\nchr1\tsrc\tgene\t{start}\t{end}\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t{start}\t{end}\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t{start}\t{end}\t.\t+\t.\tID=e1;Parent=t1\n"
        );
        let reference = root.join("ref.gff3");
        let patch = root.join("patch.gff3");
        let output = root.join("out.gff3");
        std::fs::write(&reference, &gff).unwrap();
        std::fs::write(&patch, &gff).unwrap();
        patch_gxf_with_stamp(&reference, &patch, &output, STAMP, |_| {}).unwrap();
        let text = read(&output);
        assert!(text.contains(start), "{text}");
        assert!(text.contains(end), "{text}");
        assert!(!text.contains(&i64::MAX.to_string()));
        let _ = std::fs::remove_dir_all(root);
    }
}
