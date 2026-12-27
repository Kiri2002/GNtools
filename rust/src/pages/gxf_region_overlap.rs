use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};

use gtk::glib;
use gtk::prelude::*;
use num_bigint::BigInt;

use super::RunState;
use super::gxf_io::{
    GxfRecord, GxfType, detect_gxf_type, gtf_to_gff, parse_gxf_records, parse_python_bigint,
    read_gxf_text,
};
use super::python_numeric::{
    bigint_is_negative, parse_python_bigint as parse_python_bigint_literal,
};
use super::table_cast::py_splitlines;

const ROOT: &str = "TBtools_Root";

#[derive(Debug, Clone)]
struct Region {
    start: BigInt,
    end: BigInt,
    strand: String,
    original: String,
}

#[derive(Debug)]
struct OverlapStats {
    gxf_type: GxfType,
    records: usize,
    regions: usize,
    chromosomes: usize,
}

fn parse_regions(text: &str, extend: &BigInt) -> Result<HashMap<String, Vec<Region>>, String> {
    let mut chr2regions: HashMap<String, Vec<Region>> = HashMap::new();
    for line in py_splitlines(text) {
        if line.is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.splitn(6, '\t').collect();
        if columns.len() < 4 {
            continue;
        }
        let start = parse_python_bigint(columns[2])? - extend;
        let end = parse_python_bigint(columns[3])? + extend;
        chr2regions
            .entry(columns[0].to_string())
            .or_default()
            .push(Region {
                start,
                end,
                strand: columns[1].to_string(),
                original: line.to_string(),
            });
    }
    Ok(chr2regions)
}

fn attribute_values<'a>(record: &'a GxfRecord, key: &str) -> Option<&'a [String]> {
    record
        .attributes
        .iter()
        .find(|(attribute_key, _)| attribute_key == key)
        .map(|(_, values)| values.as_slice())
}

fn match_record(
    record: &GxfRecord,
    chr2regions: &HashMap<String, Vec<Region>>,
    ignore_strand: bool,
) -> Result<Option<String>, String> {
    if record.feature == "chromosome" || record.feature == "polypeptide" {
        return Ok(None);
    }
    let Some(regions) = chr2regions.get(&record.chr) else {
        return Ok(None);
    };
    let mut cur_start = parse_python_bigint(&record.start)?;
    let mut cur_end = parse_python_bigint(&record.end)?;
    if cur_start > cur_end {
        std::mem::swap(&mut cur_start, &mut cur_end);
    }
    for region in regions {
        if !ignore_strand && region.strand != record.strand {
            continue;
        }
        if region.end < cur_start || region.start > cur_end {
            continue;
        }
        return Ok(Some(region.original.clone()));
    }
    Ok(None)
}

fn add_children(
    parent2children: &mut HashMap<String, Vec<String>>,
    parent_order: &mut Vec<String>,
    parent: String,
    children: &[String],
) {
    if !parent2children.contains_key(&parent) {
        parent_order.push(parent.clone());
    }
    parent2children
        .entry(parent)
        .or_default()
        .extend(children.iter().cloned());
}

#[allow(clippy::too_many_arguments)]
fn recurse(
    parent: &str,
    print_or_not: bool,
    id2record: &HashMap<String, (String, GxfRecord)>,
    parent2children: &HashMap<String, Vec<String>>,
    chr2regions: &HashMap<String, Vec<Region>>,
    ignore_strand: bool,
    writer: &mut File,
    printed: &mut usize,
) -> Result<(), String> {
    let mut print_or_not = print_or_not;
    if parent != ROOT {
        if let Some((original, record)) = id2record.get(parent) {
            if !print_or_not {
                if let Some(marker) = match_record(record, chr2regions, ignore_strand)? {
                    writer
                        .write_all(format!("# {marker}\n").as_bytes())
                        .map_err(|error| error.to_string())?;
                    print_or_not = true;
                }
            }
            if print_or_not {
                writer
                    .write_all(original.as_bytes())
                    .map_err(|error| error.to_string())?;
                writer.write_all(b"\n").map_err(|error| error.to_string())?;
                *printed += 1;
            }
        }
    }
    if let Some(children) = parent2children.get(parent) {
        let mut seen = HashSet::new();
        for child in children {
            let Some((original, _)) = id2record.get(child) else {
                continue;
            };
            if !seen.insert(original.clone()) {
                continue;
            }
            recurse(
                child,
                print_or_not,
                id2record,
                parent2children,
                chr2regions,
                ignore_strand,
                writer,
                printed,
            )?;
        }
    }
    Ok(())
}

fn overlap_gxf(
    input_path: &Path,
    region_text: &str,
    output_path: &Path,
    extend: BigInt,
    ignore_strand: bool,
) -> Result<OverlapStats, String> {
    let text = read_gxf_text(input_path)?;
    let Some(gxf_type) = detect_gxf_type(&text) else {
        return Err("Cannot decide whether the input file is GFF3 or GTF format.".to_string());
    };
    let is_gtf = gxf_type == GxfType::Gtf;
    let chr2regions = parse_regions(region_text, &extend)?;
    let records = parse_gxf_records(&text, gxf_type)?;

    let mut id2record: HashMap<String, (String, GxfRecord)> = HashMap::new();
    let mut parent2children: HashMap<String, Vec<String>> = HashMap::new();
    let mut parent_order: Vec<String> = Vec::new();
    let mut all_children: HashSet<String> = HashSet::new();
    let mut fix_count = 0usize;
    let mut fake_id = 1u64;

    for record in records {
        let original = record.original.clone();
        let mut converted = record;
        if is_gtf {
            gtf_to_gff(&mut converted);
        }
        let ids = attribute_values(&converted, "ID").map(|values| values.to_vec());
        let mut child_ids = Vec::new();
        if let Some(ids) = ids.filter(|values| !values.is_empty()) {
            for value in ids {
                let mut child_id = value.clone();
                if id2record.contains_key(&child_id) {
                    child_id = format!("{value}{fix_count}");
                    fix_count += 1;
                }
                child_ids.push(child_id.clone());
                id2record.insert(child_id, (original.clone(), converted.clone()));
            }
        } else {
            let child_id = format!("TBtool_ID.{fake_id}");
            fake_id += 1;
            child_ids.push(child_id.clone());
            id2record.insert(child_id, (original.clone(), converted.clone()));
        }

        let parent = attribute_values(&converted, "Parent")
            .filter(|values| !values.is_empty())
            .or_else(|| {
                attribute_values(&converted, "Derives_from").filter(|values| !values.is_empty())
            })
            .and_then(|values| values.first())
            .cloned()
            .unwrap_or_else(|| ROOT.to_string());
        all_children.extend(child_ids.iter().cloned());
        add_children(&mut parent2children, &mut parent_order, parent, &child_ids);
    }

    let mut writer = File::create(output_path).map_err(|error| error.to_string())?;
    let mut printed = 0usize;
    for parent in &parent_order {
        if all_children.contains(parent) {
            continue;
        }
        recurse(
            parent,
            false,
            &id2record,
            &parent2children,
            &chr2regions,
            ignore_strand,
            &mut writer,
            &mut printed,
        )?;
    }
    writer.flush().map_err(|error| error.to_string())?;

    Ok(OverlapStats {
        gxf_type,
        records: printed,
        regions: chr2regions.values().map(Vec::len).sum(),
        chromosomes: chr2regions.len(),
    })
}

fn input_stem(input: &str) -> String {
    super::python_stem::python_stem(input)
}

fn resolve_output_path(input: &str, output: &str) -> String {
    let derived = format!("{}.overlapping.gxf", input_stem(input));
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
        .ok_or_else(|| format!("GXF Region Overlap page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_gxf_entry")?;
    let input_browse_btn = widget::<gtk::Button>(builder, "input_gxf_btn")?;
    let region_entry = widget::<gtk::Entry>(builder, "region_file_entry")?;
    let region_browse_btn = widget::<gtk::Button>(builder, "region_file_btn")?;
    let region_textview = widget::<gtk::TextView>(builder, "region_textview")?;
    let extend_entry = widget::<gtk::Entry>(builder, "extend_entry")?;
    let ignore_strand_check = widget::<gtk::CheckButton>(builder, "ignore_strand_check")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_gxf_entry")?;
    let output_browse_btn = widget::<gtk::Button>(builder, "output_gxf_btn")?;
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
        &region_browse_btn,
        &region_entry,
        window,
        ChooserMode::OpenFile,
        "Select Region File",
    );
    bind_file_chooser(
        &output_browse_btn,
        &output_entry,
        window,
        ChooserMode::SaveFile,
        "Save Overlapping GXF File",
    );
    attach_input_drop(&input_entry);
    attach_input_drop(&region_entry);
    attach_output_drop(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_entry_for_run = input_entry.clone();
    let region_entry_for_run = region_entry.clone();
    let region_textview_for_run = region_textview.clone();
    let extend_entry_for_run = extend_entry.clone();
    let ignore_strand_for_run = ignore_strand_check.clone();
    let output_entry_for_run = output_entry.clone();
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    run_button.connect_clicked(move |_| {
        let in_path = input_entry_for_run.text().trim().to_string();
        let out_entry = output_entry_for_run.text().trim().to_string();
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_for_run,
                &format!(
                    "[GXFOverlap] Error: input GXF file not found: {}",
                    if in_path.is_empty() {
                        "(not set)"
                    } else {
                        &in_path
                    }
                ),
            );
            return;
        }
        let extend = match parse_python_bigint_literal(&extend_entry_for_run.text().trim()) {
            Some(value) if !bigint_is_negative(&value) => value,
            _ => {
                append_log(
                    &log_for_run,
                    "[GXFOverlap] Error: Extend Length must be a non-negative integer.",
                );
                return;
            }
        };

        let buffer = region_textview_for_run.buffer();
        let pasted = buffer.text(&buffer.start_iter(), &buffer.end_iter(), true);
        let (region_text, region_source) = if !pasted.trim().is_empty() {
            (pasted.to_string(), "paste".to_string())
        } else {
            let region_path = region_entry_for_run.text().trim().to_string();
            if region_path.is_empty() || !Path::new(&region_path).is_file() {
                append_log(
                    &log_for_run,
                    &format!(
                        "[GXFOverlap] Error: region file not found: {}",
                        if region_path.is_empty() {
                            "(not set)"
                        } else {
                            &region_path
                        }
                    ),
                );
                return;
            }
            match read_gxf_text(Path::new(&region_path)) {
                Ok(text) => (text, region_path),
                Err(error) => {
                    append_log(&log_for_run, &format!("[GXFOverlap] Error: {error}"));
                    return;
                }
            }
        };

        let out_path = resolve_output_path(&in_path, &out_entry);
        let ignore_strand = ignore_strand_for_run.is_active();
        append_log(
            &log_for_run,
            &format!("[GXFOverlap] Starting: {in_path} -> {out_path}"),
        );
        append_log(
            &log_for_run,
            &format!(
                "[GXFOverlap] Regions: {region_source}, extend {extend}, ignore strand: {}",
                python_bool(ignore_strand)
            ),
        );

        let input_for_worker = PathBuf::from(&in_path);
        let output_for_worker = PathBuf::from(&out_path);
        let regions_for_worker = region_text.clone();
        let extend_for_worker = extend.clone();
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        let input_for_done = in_path;
        let output_for_done = out_path;
        state.run(
            move || {
                overlap_gxf(
                    &input_for_worker,
                    &regions_for_worker,
                    &output_for_worker,
                    extend_for_worker,
                    ignore_strand,
                )
            },
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(
                        &log_for_done,
                        &format!(
                            "[GXFOverlap] Finished: {} record(s) written from {} region(s) on {} chromosome(s).",
                            stats.records, stats.regions, stats.chromosomes
                        ),
                    );
                    append_log(
                        &log_for_done,
                        &format!("[GXFOverlap] Output: {output_for_done}"),
                    );
                    set_result(
                        &result_for_done,
                        &format!(
                            "# GXF Region Overlap\nInput: {input_for_done}\nOutput: {output_for_done}\nInput format: {}\nRegions: {} on {} chromosome(s)\nExtend length: {extend}\nIgnore strand: {}\nRecords written: {}\n",
                            stats.gxf_type.name(),
                            stats.regions,
                            stats.chromosomes,
                            python_bool(ignore_strand),
                            stats.records
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[GXFOverlap] Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# GXF Region Overlap\n\nError:\n{error}\n"),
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
            "gntools-rs-gxf-region-overlap-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn run(
        name: &str,
        input: &str,
        regions: &str,
        extend: i64,
        ignore_strand: bool,
    ) -> (String, OverlapStats) {
        let root = temp_path(name);
        std::fs::create_dir_all(&root).unwrap();
        let input_path = root.join("input.gxf");
        let output_path = root.join("output.gxf");
        std::fs::write(&input_path, input).unwrap();
        let stats = overlap_gxf(
            &input_path,
            regions,
            &output_path,
            BigInt::from(extend),
            ignore_strand,
        )
        .unwrap();
        let output = std::fs::read_to_string(&output_path).unwrap();
        let _ = std::fs::remove_dir_all(root);
        (output, stats)
    }

    #[test]
    fn region_parsing_matches_python() {
        let regions = parse_regions(
            "chr1\t+\t100\t200\tfoo\n\nbad\nchr1\t-\t300\t300\n",
            &BigInt::from(10),
        )
        .unwrap();
        let chr1 = &regions["chr1"];
        assert_eq!(chr1.len(), 2);
        assert_eq!(chr1[0].start, BigInt::from(90));
        assert_eq!(chr1[0].end, BigInt::from(210));
        assert_eq!(chr1[0].strand, "+");
        assert_eq!(chr1[0].original, "chr1\t+\t100\t200\tfoo");
        assert_eq!(chr1[1].start, BigInt::from(290));
        assert_eq!(chr1[1].end, BigInt::from(310));
        assert_eq!(chr1[1].strand, "-");
    }

    #[test]
    fn overlap_outputs_and_counts_match_python() {
        let (output, stats) = run(
            "hierarchy",
            "chr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t100\t1000\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tID=e1;Parent=t1\nchr1\tsrc\tgene\t5000\t6000\t.\t+\t.\tID=g2\nchr1\tsrc\tmRNA\t5000\t6000\t.\t+\t.\tID=t2;Parent=g2\n",
            "chr1\t+\t150\t150\n",
            0,
            false,
        );
        assert_eq!(
            output,
            "# chr1\t+\t150\t150\nchr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t100\t1000\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tID=e1;Parent=t1\n"
        );
        assert_eq!(stats.gxf_type, GxfType::Gff3);
        assert_eq!(stats.records, 3);
        assert_eq!(stats.regions, 1);
        assert_eq!(stats.chromosomes, 1);

        let (output, stats) = run(
            "child_only",
            "chr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t100\t1000\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tID=e1;Parent=t1\n",
            "chr1\t+\t220\t220\n",
            0,
            false,
        );
        assert_eq!(
            output,
            "# chr1\t+\t220\t220\nchr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t100\t1000\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tID=e1;Parent=t1\n"
        );
        assert_eq!(stats.records, 3);

        let (output, stats) = run(
            "no_id",
            "chr1\tsrc\tgene\t100\t1000\t.\t+\t.\tName=g1\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tParent=TBtool_ID.1\n",
            "chr1\t+\t150\t150\n",
            0,
            false,
        );
        assert_eq!(
            output,
            "# chr1\t+\t150\t150\nchr1\tsrc\tgene\t100\t1000\t.\t+\t.\tName=g1\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tParent=TBtool_ID.1\n"
        );
        assert_eq!(stats.records, 2);

        let (output, stats) = run(
            "dups",
            "chr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tgene\t2000\t3000\t.\t+\t.\tID=g1\nchr1\tsrc\texon\t2100\t2200\t.\t+\t.\tParent=g10\n",
            "chr1\t+\t150\t150\n",
            0,
            false,
        );
        assert_eq!(
            output,
            "# chr1\t+\t150\t150\nchr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\n"
        );
        assert_eq!(stats.records, 1);

        let (output, stats) = run(
            "two_regions",
            "chr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tgene\t2000\t3000\t.\t+\t.\tID=g2\nchr1\tsrc\tgene\t4000\t5000\t.\t+\t.\tID=g3\n",
            "chr1\t-\t150\t150\tx\ty\nchr1\t+\t2100\t2100\nchr1\t-\t4200\t4200\nchr1\t+\t150\t150\n",
            0,
            false,
        );
        assert_eq!(
            output,
            "# chr1\t+\t150\t150\nchr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\n# chr1\t+\t2100\t2100\nchr1\tsrc\tgene\t2000\t3000\t.\t+\t.\tID=g2\n"
        );
        assert_eq!(stats.records, 2);
        assert_eq!(stats.regions, 4);

        let (output, stats) = run(
            "ignore_strand",
            "chr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\n",
            "chr1\t-\t150\t150\n",
            0,
            true,
        );
        assert_eq!(
            output,
            "# chr1\t-\t150\t150\nchr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\n"
        );
        assert_eq!(stats.records, 1);

        let (output, stats) = run(
            "extend",
            "chr1\tsrc\tgene\t5000\t6000\t.\t+\t.\tID=g1\n",
            "chr1\t+\t1000\t1000\n",
            4000,
            false,
        );
        assert_eq!(
            output,
            "# chr1\t+\t1000\t1000\nchr1\tsrc\tgene\t5000\t6000\t.\t+\t.\tID=g1\n"
        );
        assert_eq!(stats.records, 1);

        let (output, stats) = run(
            "features",
            "chr1\tsrc\tchromosome\t1\t10000\t.\t+\t.\tID=c1\nchr1\tsrc\tpolypeptide\t100\t200\t.\t+\t.\tID=p1\nchr1\tsrc\tgene\t300\t400\t.\t+\t.\tID=g1\n",
            "chr1\t+\t1\t10000\nchr1\t+\t150\t150\n",
            0,
            false,
        );
        assert_eq!(
            output,
            "# chr1\t+\t1\t10000\nchr1\tsrc\tgene\t300\t400\t.\t+\t.\tID=g1\n"
        );
        assert_eq!(stats.records, 1);
        assert_eq!(stats.regions, 2);

        let (output, stats) = run(
            "gtf",
            "chr1\tsrc\tgene\t100\t1000\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tsrc\tmRNA\t100\t1000\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tsrc\tCDS\t250\t350\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr2\tsrc\tgene\t1\t10\t.\t+\t.\tgene_id \"g2\"; transcript_id \"t2\";\n",
            "chr1\t+\t220\t220\n",
            0,
            false,
        );
        assert_eq!(
            output,
            "# chr1\t+\t220\t220\nchr1\tsrc\tgene\t100\t1000\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tsrc\tmRNA\t100\t1000\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tsrc\tCDS\t250\t350\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\n"
        );
        assert_eq!(stats.gxf_type, GxfType::Gtf);
        assert_eq!(stats.records, 4);

        let (output, stats) = run(
            "derives",
            "chr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t100\t1000\t.\t+\t.\tID=t1;Derives_from=g1\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tID=e1;Parent=t1\n",
            "chr1\t+\t150\t150\n",
            0,
            false,
        );
        assert_eq!(
            output,
            "# chr1\t+\t150\t150\nchr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t100\t1000\t.\t+\t.\tID=t1;Derives_from=g1\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tID=e1;Parent=t1\n"
        );
        assert_eq!(stats.records, 3);

        let (output, stats) = run(
            "dedup_original",
            "chr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t100\t1000\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tID=e1;Parent=t1\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tID=e1;Parent=t1\n",
            "chr1\t+\t150\t150\n",
            0,
            false,
        );
        assert_eq!(
            output,
            "# chr1\t+\t150\t150\nchr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t100\t1000\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tID=e1;Parent=t1\n"
        );
        assert_eq!(stats.records, 3);

        let (output, stats) = run(
            "no_regions",
            "chr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\n",
            "#just comment\nbad\tline\n",
            0,
            false,
        );
        assert_eq!(output, "");
        assert_eq!(stats.records, 0);
        assert_eq!(stats.regions, 0);
        assert_eq!(stats.chromosomes, 0);
    }

    #[test]
    fn errors_and_output_paths_match_python() {
        let root = temp_path("errors");
        std::fs::create_dir_all(&root).unwrap();
        let undetected = root.join("undetected.gff3");
        let output = root.join("output.gxf");
        std::fs::write(&undetected, "chr1\tsrc\tgene\t1\t2\t.\t+\t.\n").unwrap();
        assert_eq!(
            overlap_gxf(
                &undetected,
                "chr1\t+\t1\t2\n",
                &output,
                BigInt::from(0),
                false
            )
            .unwrap_err(),
            "Cannot decide whether the input file is GFF3 or GTF format."
        );

        let directory = root.to_string_lossy();
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", ""),
            "/tmp/in/sample.overlapping.gxf"
        );
        assert_eq!(
            resolve_output_path("sample.gff3", ""),
            "./sample.overlapping.gxf"
        );
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", &directory),
            root.join("sample.overlapping.gxf").to_string_lossy()
        );
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", "/tmp/explicit.gxf"),
            "/tmp/explicit.gxf"
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn huge_coordinates_and_extend_length_match_exactly() {
        let start = "100000000000000000000000000000000000000000";
        let end = "100000000000000000000000000000000000000100";
        let extend = BigInt::parse_bytes(b"1000000000000000000000000000000", 10).unwrap();
        let regions = parse_regions(&format!("chr1\t+\t{start}\t{end}\n"), &extend).unwrap();
        assert_eq!(
            regions["chr1"][0].start.to_string(),
            (parse_python_bigint(start).unwrap() - &extend).to_string()
        );
        assert_eq!(
            regions["chr1"][0].end.to_string(),
            (parse_python_bigint(end).unwrap() + &extend).to_string()
        );
        assert!(regions["chr1"][0].start.to_string().len() > 19);

        let root = temp_path("huge");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("input.gff3");
        let output = root.join("output.gxf");
        let gff = format!("chr1\tsrc\tgene\t{start}\t{end}\t.\t+\t.\tID=g1\n");
        std::fs::write(&input, gff).unwrap();
        let stats = overlap_gxf(
            &input,
            &format!("chr1\t+\t{start}\t{end}\n"),
            &output,
            BigInt::from(0),
            false,
        )
        .unwrap();
        let text = std::fs::read_to_string(&output).unwrap();
        assert!(text.contains(start), "{text}");
        assert!(text.contains(end), "{text}");
        assert!(!text.contains(&i64::MAX.to_string()));
        assert_eq!(stats.records, 1);
        let _ = std::fs::remove_dir_all(root);
    }
}
