use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::LazyLock;
use std::sync::atomic::{AtomicU64, Ordering};

use gtk::prelude::*;
use gtk::{gio, glib};
use num_bigint::BigInt;
use regex::Regex;

use super::RunState;
use super::gxf_fix::fix_gxf;
use super::gxf_io::{
    GxfRecord, GxfType, format_gff3_record, parse_gxf_records, parse_python_bigint, read_gxf_text,
    set_attribute, write_records,
};
use super::sequence_manipulate::python_abspath;
use super::table_cast::py_splitlines;

static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);
static SOURCE_RE: LazyLock<Regex> = LazyLock::new(|| Regex::new(r".GXFcat.*$").unwrap());
static CONFLICT_SUFFIX_RE: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"\.(gff3|gtf|gff)$").unwrap());

#[derive(Debug)]
struct CatStats {
    inputs: usize,
    records: usize,
    conflict_files: Vec<String>,
    conflict_records: usize,
}

fn first_attr(record: &GxfRecord, key: &str) -> Option<String> {
    record
        .attributes
        .iter()
        .find(|(attribute_key, _)| attribute_key == key)
        .and_then(|(_, values)| values.first())
        .cloned()
}

fn update_range(
    ranges: &mut Vec<(String, (BigInt, BigInt))>,
    index: &mut HashMap<String, usize>,
    chr_id: &str,
    start: BigInt,
    end: BigInt,
) {
    if let Some(existing) = index.get(chr_id).copied() {
        let span = &mut ranges[existing].1;
        if start < span.0 {
            span.0 = start;
        }
        if end > span.1 {
            span.1 = end;
        }
    } else {
        index.insert(chr_id.to_string(), ranges.len());
        ranges.push((chr_id.to_string(), (start, end)));
    }
}

fn conflict_ranges(ranges: &mut [(BigInt, BigInt)]) -> Vec<(BigInt, BigInt)> {
    ranges.sort_by(|left, right| left.0.cmp(&right.0).then_with(|| right.1.cmp(&left.1)));
    let mut overlaps = Vec::new();
    let mut previous_end = ranges[0].1.clone();
    for (start, end) in &ranges[1..] {
        if &previous_end < start {
            previous_end = end.clone();
        } else if &previous_end >= end {
            overlaps.push((start.clone(), end.clone()));
        } else {
            overlaps.push((start.clone(), previous_end.clone()));
            previous_end = end.clone();
        }
    }
    let mut merged: Vec<(BigInt, BigInt)> = Vec::new();
    if !overlaps.is_empty() {
        merged.push(overlaps[0].clone());
        for (start, end) in &overlaps[1..] {
            let last = merged.last_mut().unwrap();
            if &last.1 < start {
                merged.push((start.clone(), end.clone()));
            } else if &last.1 >= end {
                continue;
            } else {
                last.1 = end.clone();
            }
        }
    }
    merged
}

fn source_name(path: &Path) -> String {
    let name = path
        .file_name()
        .map(|name| name.to_string_lossy())
        .unwrap_or_default();
    SOURCE_RE.replace(name.as_ref(), "").into_owned()
}

fn cat_gxf<F: FnMut(&str)>(
    in_paths: &[String],
    out_path: &Path,
    conflict_prefix: &str,
    mut log: F,
) -> Result<CatStats, String> {
    let in_paths: Vec<PathBuf> = in_paths
        .iter()
        .map(|path| python_abspath(Path::new(path)))
        .collect();
    if in_paths.is_empty() {
        return Err("No input GXF files were provided.".to_string());
    }
    for path in &in_paths {
        if !path.is_file() {
            return Err(format!("Input GXF file not found: {}", path.display()));
        }
    }

    let temp_id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
    let work_dir =
        std::env::temp_dir().join(format!("TBtools.FixGxf_{}_{}", std::process::id(), temp_id));
    std::fs::create_dir_all(&work_dir).map_err(|error| error.to_string())?;
    let result = (|| -> Result<CatStats, String> {
        let mut fixed_paths = Vec::new();
        let mut dedup_paths = Vec::new();
        for path in &in_paths {
            let basename = path
                .file_name()
                .map(|name| name.to_string_lossy().into_owned())
                .unwrap_or_default();
            log(&format!("[GXFCat] Check and fix {basename}"));
            let fixed_name = format!("{basename}.GXFcat.fixed");
            let fixed_path = work_dir.join(&fixed_name);
            fix_gxf(path, &fixed_path, None, true, |_: &str| {})?;
            fixed_paths.push(fixed_path);
            dedup_paths.push(work_dir.join(format!("{fixed_name}.GXFcat.DuplicatedID.fixed")));
        }

        let mut seen_ids = HashSet::new();
        for (index, fixed_path) in fixed_paths.iter().enumerate() {
            let dup_flag = format!(".dupflag.{}", index + 1);
            let mut local_ids = HashSet::new();
            let text = read_gxf_text(fixed_path)?;
            let mut records = parse_gxf_records(&text, GxfType::Gff3)?;
            for record in &mut records {
                if let Some(cur_id) = first_attr(record, "ID") {
                    local_ids.insert(cur_id.clone());
                    if seen_ids.contains(&cur_id) {
                        set_attribute(
                            &mut record.attributes,
                            "ID".to_string(),
                            vec![format!("{cur_id}{dup_flag}")],
                        );
                    }
                }
                if let Some(cur_parent) = first_attr(record, "Parent") {
                    local_ids.insert(cur_parent.clone());
                    if seen_ids.contains(&cur_parent) {
                        set_attribute(
                            &mut record.attributes,
                            "Parent".to_string(),
                            vec![format!("{cur_parent}{dup_flag}")],
                        );
                    }
                }
            }
            write_records(&dedup_paths[index], &records, GxfType::Gff3, true, true)?;
            seen_ids.extend(local_ids);
        }

        let mut chr2ranges: Vec<(String, Vec<(BigInt, BigInt)>)> = Vec::new();
        let mut chr_index: HashMap<String, usize> = HashMap::new();
        for path in &dedup_paths {
            let text = read_gxf_text(path)?;
            let records = parse_gxf_records(&text, GxfType::Gff3)?;
            let mut file_ranges: Vec<(String, (BigInt, BigInt))> = Vec::new();
            let mut file_index: HashMap<String, usize> = HashMap::new();
            for record in &records {
                let start = parse_python_bigint(&record.start)?;
                let end = parse_python_bigint(&record.end)?;
                update_range(&mut file_ranges, &mut file_index, &record.chr, start, end);
            }
            for (chr_id, span) in file_ranges {
                if let Some(existing) = chr_index.get(&chr_id).copied() {
                    chr2ranges[existing].1.push(span);
                } else {
                    chr_index.insert(chr_id.clone(), chr2ranges.len());
                    chr2ranges.push((chr_id, vec![span]));
                }
            }
        }

        let mut conflict_by_chr: HashMap<String, Vec<(BigInt, BigInt)>> = HashMap::new();
        let mut conflict_lookup: HashMap<(String, BigInt, BigInt), usize> = HashMap::new();
        let mut conflict_paths = Vec::new();
        let mut conflict_writers: Vec<BufWriter<File>> = Vec::new();
        for (chr_id, mut ranges) in chr2ranges {
            for (start, end) in conflict_ranges(&mut ranges) {
                let path = format!("{conflict_prefix}.{chr_id}.{start}.{end}");
                let file = File::create(&path).map_err(|error| error.to_string())?;
                let mut writer = BufWriter::new(file);
                writer
                    .write_all(b"##gff-version 3\n")
                    .map_err(|error| error.to_string())?;
                let index = conflict_paths.len();
                conflict_paths.push(path);
                conflict_lookup.insert((chr_id.clone(), start.clone(), end.clone()), index);
                conflict_by_chr
                    .entry(chr_id.clone())
                    .or_default()
                    .push((start, end));
                conflict_writers.push(writer);
            }
        }

        let mut merged_records = Vec::new();
        let mut conflict_record_count = 0usize;
        for path in &dedup_paths {
            let source = source_name(path);
            let text = read_gxf_text(path)?;
            let records = parse_gxf_records(&text, GxfType::Gff3)?;
            for mut record in records {
                let chr_id = record.chr.clone();
                let start = parse_python_bigint(&record.start)?;
                let end = parse_python_bigint(&record.end)?;
                let mut target = None;
                if let Some(ranges) = conflict_by_chr.get(&chr_id) {
                    for (conflict_start, conflict_end) in ranges {
                        if &start > conflict_end || &end < conflict_start {
                            continue;
                        }
                        target = Some((conflict_start.clone(), conflict_end.clone()));
                        break;
                    }
                }
                if let Some((conflict_start, conflict_end)) = target {
                    set_attribute(
                        &mut record.attributes,
                        "DupSource".to_string(),
                        vec![source.clone()],
                    );
                    let target_index = *conflict_lookup
                        .get(&(chr_id.clone(), conflict_start.clone(), conflict_end.clone()))
                        .unwrap();
                    let line = format_gff3_record(&record);
                    let writer = &mut conflict_writers[target_index];
                    writer
                        .write_all(line.as_bytes())
                        .map_err(|error| error.to_string())?;
                    writer.write_all(b"\n").map_err(|error| error.to_string())?;
                    conflict_record_count += 1;
                } else {
                    merged_records.push(record);
                }
            }
        }
        for writer in &mut conflict_writers {
            writer.flush().map_err(|error| error.to_string())?;
        }

        write_records(out_path, &merged_records, GxfType::Gff3, true, true)?;
        log(&format!("[GXFCat] Merged {} file(s).", in_paths.len()));
        if !conflict_paths.is_empty() {
            log(&format!(
                "[GXFCat] {} conflict region file(s) written.",
                conflict_paths.len()
            ));
        }
        Ok(CatStats {
            inputs: in_paths.len(),
            records: merged_records.len(),
            conflict_files: conflict_paths,
            conflict_records: conflict_record_count,
        })
    })();
    let _ = std::fs::remove_dir_all(&work_dir);
    result
}

fn input_stem(input: &str) -> String {
    super::python_stem::python_stem(input)
}

fn default_output_path(first_input: &str, output: &str) -> String {
    let derived = format!("{}.merged.gff3", input_stem(first_input));
    if !output.is_empty() {
        if Path::new(output).is_dir() {
            return Path::new(output)
                .join(&derived)
                .to_string_lossy()
                .into_owned();
        }
        return output.to_string();
    }
    let first_path = Path::new(first_input);
    let parent = first_path
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    parent.join(derived).to_string_lossy().into_owned()
}

fn default_conflict_prefix(output: &str) -> String {
    format!("{}.conflict", CONFLICT_SUFFIX_RE.replace(output, ""))
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GXF Cat page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_textview = widget::<gtk::TextView>(builder, "input_list_textview")?;
    let add_files_btn = widget::<gtk::Button>(builder, "add_files_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_gxf_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_gxf_btn")?;
    let conflict_entry = widget::<gtk::Entry>(builder, "conflict_prefix_entry")?;
    let conflict_btn = widget::<gtk::Button>(builder, "conflict_prefix_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_multi_file_chooser(&add_files_btn, &input_textview, window, "Select GXF Files");
    bind_save_file_chooser(&output_btn, &output_entry, window, "Save Merged GXF File");
    bind_save_file_chooser(
        &conflict_btn,
        &conflict_entry,
        window,
        "Set Conflict File Prefix",
    );
    attach_input_drop(&input_textview);

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_textview_for_run = input_textview.clone();
    let output_entry_for_run = output_entry.clone();
    let conflict_entry_for_run = conflict_entry.clone();
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    run_button.connect_clicked(move |_| {
        let in_paths = input_paths(&input_textview_for_run);
        let mut out_path = output_entry_for_run.text().trim().to_string();
        let mut conflict_prefix = conflict_entry_for_run.text().trim().to_string();
        if in_paths.is_empty() {
            append_log(
                &log_for_run,
                "[GXFCat] Error: add at least one input GXF file.",
            );
            return;
        }
        let missing: Vec<&str> = in_paths
            .iter()
            .filter(|path| !Path::new(path).is_file())
            .map(String::as_str)
            .take(3)
            .collect();
        if !missing.is_empty() {
            append_log(
                &log_for_run,
                &format!(
                    "[GXFCat] Error: input file(s) not found: {}",
                    missing.join(", ")
                ),
            );
            return;
        }
        out_path = default_output_path(&in_paths[0], &out_path);
        if conflict_prefix.is_empty() {
            conflict_prefix = default_conflict_prefix(&out_path);
        }
        append_log(
            &log_for_run,
            &format!(
                "[GXFCat] Starting: {} file(s) -> {out_path}",
                in_paths.len()
            ),
        );
        append_log(
            &log_for_run,
            &format!("[GXFCat] Conflict prefix: {conflict_prefix}"),
        );

        let paths_for_worker = in_paths.clone();
        let output_for_worker = PathBuf::from(&out_path);
        let prefix_for_worker = conflict_prefix.clone();
        let log_for_update = log_for_run.clone();
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        state.run_with_logs(
            move |logs: std::sync::mpsc::Sender<String>| {
                cat_gxf(
                    &paths_for_worker,
                    &output_for_worker,
                    &prefix_for_worker,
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
                            "[GXFCat] Finished: {} merged record(s), {} conflict file(s) with {} record(s).",
                            stats.records,
                            stats.conflict_files.len(),
                            stats.conflict_records
                        ),
                    );
                    append_log(
                        &log_for_done,
                        &format!("[GXFCat] Merged output: {out_path}"),
                    );
                    let mut lines = vec![
                        "# GXF Cat".to_string(),
                        format!("Input files: {}", stats.inputs),
                        format!("Merged output: {out_path}"),
                        format!("Merged records: {}", stats.records),
                        format!("Conflict files: {}", stats.conflict_files.len()),
                        format!("Conflict records: {}", stats.conflict_records),
                    ];
                    if !stats.conflict_files.is_empty() {
                        lines.push(String::new());
                        lines.push("Conflict region files:".to_string());
                        lines.extend(stats.conflict_files.iter().map(|path| format!("  {path}")));
                    }
                    let mut text = lines.join("\n");
                    text.push('\n');
                    set_result(&result_for_done, &text);
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[GXFCat] Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# GXF Cat\n\nError:\n{error}\n"),
                    );
                }
            },
        );
    });

    Ok(())
}

fn input_paths(view: &gtk::TextView) -> Vec<String> {
    let buffer = view.buffer();
    let text = buffer.text(&buffer.start_iter(), &buffer.end_iter(), true);
    py_splitlines(text.as_str())
        .into_iter()
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .map(str::to_string)
        .collect()
}

fn append_paths(view: &gtk::TextView, paths: &[String]) {
    let buffer = view.buffer();
    let current = buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string();
    let prefix = if current.is_empty() || current.ends_with('\n') {
        ""
    } else {
        "\n"
    };
    let addition = format!("{prefix}{}\n", paths.join("\n"));
    buffer.insert(&mut buffer.end_iter(), &addition);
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

fn attach_input_drop(view: &gtk::TextView) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_view = view.clone();
    target.connect_drop(move |_target, value, _x, _y| {
        let Ok(file_list) = value.get::<gtk::gdk::FileList>() else {
            return false;
        };
        let paths: Vec<String> = file_list
            .files()
            .into_iter()
            .filter_map(|file| file.path())
            .filter(|path| path.is_file())
            .map(|path| path.to_string_lossy().into_owned())
            .collect();
        if paths.is_empty() {
            return false;
        }
        append_paths(&drop_view, &paths);
        true
    });
    view.add_controller(target);
}

fn bind_multi_file_chooser(
    button: &gtk::Button,
    text_view: &gtk::TextView,
    window: &gtk::Window,
    title: &'static str,
) {
    let text_view = text_view.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = super::file_chooser::create_dialog(title);
        let text_view = text_view.clone();
        dialog.open_multiple(Some(&window), None::<&gio::Cancellable>, move |result| {
            let Ok(files) = result else {
                return;
            };
            let paths: Vec<String> = (0..files.n_items())
                .filter_map(|index| files.item(index))
                .filter_map(|object| object.downcast::<gio::File>().ok())
                .filter_map(|file| file.path())
                .map(|path| path.to_string_lossy().into_owned())
                .collect();
            if !paths.is_empty() {
                append_paths(&text_view, &paths);
            }
        });
    });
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

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_path(name: &str) -> PathBuf {
        let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
        std::env::temp_dir().join(format!(
            "gntools-rs-gxf-cat-{}-{}-{}",
            std::process::id(),
            id,
            name
        ))
    }

    #[test]
    fn cat_outputs_logs_and_stats_match_python() {
        let root = temp_path("dup");
        std::fs::create_dir_all(&root).unwrap();
        let inputs = [
            include_str!("../../tests/fixtures/gxf_cat/dup_0.in.gff3"),
            include_str!("../../tests/fixtures/gxf_cat/dup_1.in.gff3"),
            include_str!("../../tests/fixtures/gxf_cat/dup_2.in.gff3"),
        ];
        let paths: Vec<String> = inputs
            .iter()
            .enumerate()
            .map(|(index, input)| {
                let path = root.join(format!("dup_{index}.gff3"));
                std::fs::write(&path, input).unwrap();
                path.to_string_lossy().into_owned()
            })
            .collect();
        let output = root.join("dup.merged.gff3");
        let prefix = root.join("conflict");
        let mut logs = Vec::new();
        let stats = cat_gxf(&paths, &output, &prefix.to_string_lossy(), |message| {
            logs.push(message.to_string());
        })
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            include_str!("../../tests/fixtures/gxf_cat/dup.merged.gff3")
        );
        let mut log_text = logs.join("\n");
        log_text.push('\n');
        assert_eq!(
            log_text,
            include_str!("../../tests/fixtures/gxf_cat/dup.logs.txt")
        );
        assert_eq!(stats.inputs, 3);
        assert_eq!(stats.records, 12);
        assert!(stats.conflict_files.is_empty());
        assert_eq!(stats.conflict_records, 0);
        let stats_text = format!(
            "inputs={}\nmerged={}\nconflict_files={}\nconflict_records={}\n",
            stats.inputs,
            stats.records,
            stats.conflict_files.len(),
            stats.conflict_records
        );
        assert_eq!(
            stats_text,
            include_str!("../../tests/fixtures/gxf_cat/dup.stats.txt")
        );
        let _ = std::fs::remove_dir_all(root);

        let root = temp_path("conflict");
        std::fs::create_dir_all(&root).unwrap();
        let inputs = [
            include_str!("../../tests/fixtures/gxf_cat/conflict_0.in.gff3"),
            include_str!("../../tests/fixtures/gxf_cat/conflict_1.in.gff3"),
        ];
        let paths: Vec<String> = inputs
            .iter()
            .enumerate()
            .map(|(index, input)| {
                let path = root.join(format!("conflict_{index}.gff3"));
                std::fs::write(&path, input).unwrap();
                path.to_string_lossy().into_owned()
            })
            .collect();
        let output = root.join("conflict.merged.gff3");
        let prefix = root.join("conflict");
        let prefix_text = prefix.to_string_lossy().into_owned();
        let mut logs = Vec::new();
        let stats = cat_gxf(&paths, &output, &prefix_text, |message| {
            logs.push(message.to_string());
        })
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            include_str!("../../tests/fixtures/gxf_cat/conflict.merged.gff3")
        );
        let mut log_text = logs.join("\n");
        log_text.push('\n');
        assert_eq!(
            log_text,
            include_str!("../../tests/fixtures/gxf_cat/conflict.logs.txt")
        );
        assert_eq!(stats.inputs, 2);
        assert_eq!(stats.records, 2);
        assert_eq!(stats.conflict_records, 6);
        assert_eq!(stats.conflict_files.len(), 1);
        let conflict_path = format!("{prefix_text}.chr1.300.400");
        assert_eq!(stats.conflict_files[0], conflict_path);
        assert_eq!(
            std::fs::read_to_string(&conflict_path).unwrap(),
            include_str!("../../tests/fixtures/gxf_cat/conflict.conflict.chr1.300.400")
        );
        let stats_text = format!(
            "inputs={}\nmerged={}\nconflict_files={}\nconflict_records={}\n",
            stats.inputs,
            stats.records,
            stats.conflict_files.len(),
            stats.conflict_records
        );
        assert_eq!(
            stats_text,
            include_str!("../../tests/fixtures/gxf_cat/conflict.stats.txt")
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn conflict_ranges_output_paths_and_errors_match_python() {
        fn check(ranges: &mut [(i64, i64)], expected: &[(i64, i64)]) {
            let mut large_ranges: Vec<(BigInt, BigInt)> = ranges
                .iter()
                .map(|(start, end)| (BigInt::from(*start), BigInt::from(*end)))
                .collect();
            let large_expected: Vec<(BigInt, BigInt)> = expected
                .iter()
                .map(|(start, end)| (BigInt::from(*start), BigInt::from(*end)))
                .collect();
            assert_eq!(conflict_ranges(&mut large_ranges), large_expected);
        }
        check(&mut [(1, 10), (5, 8)], &[(5, 8)]);
        check(&mut [(1, 10), (5, 20), (15, 30)], &[(5, 10), (15, 20)]);
        check(&mut [(1, 10), (11, 20)], &[]);
        check(
            &mut [(1, 100), (20, 30), (40, 60), (70, 90)],
            &[(20, 30), (40, 60), (70, 90)],
        );
        check(
            &mut [(1, 100), (50, 150), (120, 200), (180, 250)],
            &[(50, 100), (120, 150), (180, 200)],
        );
        check(&mut [(1, 100)], &[]);
        let root = temp_path("errors");
        std::fs::create_dir_all(&root).unwrap();
        let directory = root.to_string_lossy();
        assert_eq!(
            default_output_path("/tmp/in/sample.gff3", ""),
            "/tmp/in/sample.merged.gff3"
        );
        assert_eq!(
            default_output_path("sample.gff3", ""),
            "./sample.merged.gff3"
        );
        assert_eq!(
            default_output_path("/tmp/in/sample.gff3", &directory),
            root.join("sample.merged.gff3").to_string_lossy()
        );
        assert_eq!(
            default_output_path("/tmp/in/sample.gff3", "/tmp/explicit.gff3"),
            "/tmp/explicit.gff3"
        );
        assert_eq!(
            default_conflict_prefix("/tmp/in/sample.merged.gff3"),
            "/tmp/in/sample.merged.conflict"
        );
        assert_eq!(
            default_conflict_prefix("/tmp/in/sample.gtf"),
            "/tmp/in/sample.conflict"
        );
        assert_eq!(
            default_conflict_prefix("sample.merged"),
            "sample.merged.conflict"
        );

        let output = root.join("out.gff3");
        assert_eq!(
            cat_gxf(&[], &output, "conflict", |_| {}).unwrap_err(),
            "No input GXF files were provided."
        );
        let missing = root.join("missing.gff3");
        assert_eq!(
            cat_gxf(
                &[missing.to_string_lossy().into_owned()],
                &output,
                "conflict",
                |_| {}
            )
            .unwrap_err(),
            format!("Input GXF file not found: {}", missing.display())
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn huge_coordinates_round_trip_through_cat() {
        let root = temp_path("huge");
        std::fs::create_dir_all(&root).unwrap();
        let start = "100000000000000000000000000000000000000000";
        let end = "100000000000000000000000000000000000000100";
        let input = root.join("input.gff3");
        std::fs::write(
            &input,
            format!(
                "##gff-version 3\nchr1\tsrc\tgene\t{start}\t{end}\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t{start}\t{end}\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t{start}\t{end}\t.\t+\t.\tID=e1;Parent=t1\n"
            ),
        )
        .unwrap();
        let output = root.join("out.gff3");
        cat_gxf(
            &[input.to_string_lossy().into_owned()],
            &output,
            &root.join("conflict").to_string_lossy(),
            |_| {},
        )
        .unwrap();
        let text = std::fs::read_to_string(&output).unwrap();
        assert!(text.contains(start), "{text}");
        assert!(text.contains(end), "{text}");
        assert!(!text.contains(&i64::MAX.to_string()));
        let _ = std::fs::remove_dir_all(root);
    }
}
