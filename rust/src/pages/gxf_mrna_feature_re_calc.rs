use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::gxf_io::{
    GxfRecord, GxfType, detect_gxf_type, gtf_to_gff, parse_gxf_records, parse_python_int,
    pop_attribute, read_gxf_text, set_attribute, set_parent_values, write_records,
};

#[derive(Debug)]
struct RecallStats {
    input_type: GxfType,
    records: usize,
    mrna_created: usize,
    mrna_added: usize,
    skipped: usize,
}

fn attribute_values<'a>(record: &'a GxfRecord, key: &str) -> Option<&'a [String]> {
    record
        .attributes
        .iter()
        .find(|(attribute_key, _)| attribute_key == key)
        .map(|(_, values)| values.as_slice())
}

fn is_exon_like(feature: &str) -> bool {
    let lower = feature.to_lowercase();
    lower.contains("exon")
        || lower.contains("cds")
        || lower.contains("utr")
        || lower.contains("codon")
}

fn recall_mrna_features(input_path: &Path, output_path: &Path) -> Result<RecallStats, String> {
    let text = read_gxf_text(input_path)?;
    let Some(gxf_type) = detect_gxf_type(&text) else {
        return Err("Cannot decide whether the input file is GFF3 or GTF format.".to_string());
    };
    let is_gtf = gxf_type == GxfType::Gtf;
    let records = parse_gxf_records(&text, gxf_type)?;
    let mut output_records = Vec::new();
    let mut recalled: HashMap<String, GxfRecord> = HashMap::new();
    let mut recalled_order: Vec<String> = Vec::new();
    let mut existing_ids: HashSet<String> = HashSet::new();
    let mut created = 0usize;
    let mut skipped = 0usize;

    for mut record in records {
        if is_gtf {
            gtf_to_gff(&mut record);
        }
        if !is_exon_like(&record.feature) {
            if let Some(ids) = attribute_values(&record, "ID").filter(|values| !values.is_empty()) {
                existing_ids.extend(ids.iter().cloned());
            } else {
                skipped += 1;
            }
            output_records.push(record);
            continue;
        }

        let mut parents = attribute_values(&record, "Parent").map(|values| values.to_vec());
        if parents.as_ref().is_none_or(|values| values.is_empty()) {
            let self_ids = attribute_values(&record, "ID")
                .map(|values| values.to_vec())
                .unwrap_or_default();
            let derived: Vec<String> = self_ids
                .into_iter()
                .map(|value| format!("{value}-mRNA"))
                .collect();
            set_attribute(
                &mut record.attributes,
                "Parent".to_string(),
                derived.clone(),
            );
            parents = Some(derived);
        }
        let parents = parents.unwrap_or_default();
        if parents.is_empty() {
            skipped += 1;
            output_records.push(record);
            continue;
        }
        let mrna_id = parents[0].clone();

        if !recalled.contains_key(&mrna_id) {
            let mut mrna = record.clone();
            mrna.feature = "mRNA".to_string();
            mrna.source = "Recall".to_string();
            mrna.score = ".".to_string();
            mrna.phase = ".".to_string();
            let mut attributes = record.attributes.clone();
            pop_attribute(&mut attributes, "Parent");
            if let Some(values) = attribute_values(&record, "gene_id") {
                set_attribute(&mut attributes, "Parent".to_string(), values.to_vec());
            }
            if let Some(values) = attribute_values(&record, "gene_name") {
                set_parent_values(&mut attributes, values.to_vec());
            }
            set_attribute(&mut attributes, "ID".to_string(), vec![mrna_id.clone()]);
            mrna.attributes = attributes;
            recalled.insert(mrna_id.clone(), mrna);
            recalled_order.push(mrna_id);
            created += 1;
        } else {
            let current = recalled.get_mut(&mrna_id).unwrap();
            let current_start = parse_python_int(&current.start)?;
            let record_start = parse_python_int(&record.start)?;
            if current_start > record_start {
                current.start = record.start.clone();
            }
            let current_end = parse_python_int(&current.end)?;
            let record_end = parse_python_int(&record.end)?;
            if current_end < record_end {
                current.end = record.end.clone();
            }
        }
        output_records.push(record);
    }

    let mut added = 0usize;
    for mrna_id in recalled_order {
        if existing_ids.contains(&mrna_id) {
            continue;
        }
        output_records.push(recalled.remove(&mrna_id).unwrap());
        added += 1;
    }
    write_records(output_path, &output_records, GxfType::Gff3, true, true)?;
    Ok(RecallStats {
        input_type: gxf_type,
        records: output_records.len(),
        mrna_created: created,
        mrna_added: added,
        skipped,
    })
}

fn input_stem(input: &str) -> String {
    Path::new(input)
        .file_stem()
        .map(|stem| stem.to_string_lossy().into_owned())
        .unwrap_or_default()
}

fn resolve_output_path(input: &str, output: &str) -> String {
    let derived = format!("{}.recalled.gff3", input_stem(input));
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
        .ok_or_else(|| format!("GXF mRNA Feature Re-calc page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_gxf_entry")?;
    let input_browse_btn = widget::<gtk::Button>(builder, "input_gxf_btn")?;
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
        &output_browse_btn,
        &output_entry,
        window,
        ChooserMode::SaveFile,
        "Save Output GFF3 File",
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
        let out_entry = output_entry_for_run.text().trim().to_string();
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_for_run,
                &format!(
                    "[GXFRecall] Error: input GXF file not found: {}",
                    if in_path.is_empty() {
                        "(not set)"
                    } else {
                        &in_path
                    }
                ),
            );
            return;
        }
        let out_path = resolve_output_path(&in_path, &out_entry);
        append_log(
            &log_for_run,
            &format!("[GXFRecall] Starting: {in_path} -> {out_path}"),
        );
        append_log(
            &log_for_run,
            "[GXFRecall] Adding an mRNA feature for every exon-like group that has none.",
        );

        let input_for_worker = PathBuf::from(&in_path);
        let output_for_worker = PathBuf::from(&out_path);
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        let input_for_done = in_path;
        let output_for_done = out_path;
        state.run(
            move || recall_mrna_features(&input_for_worker, &output_for_worker),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(
                        &log_for_done,
                        &format!(
                            "[GXFRecall] Finished: {} mRNA feature(s) derived, {} appended, {} record(s) written.",
                            stats.mrna_created, stats.mrna_added, stats.records
                        ),
                    );
                    append_log(
                        &log_for_done,
                        &format!("[GXFRecall] Output: {output_for_done}"),
                    );
                    if stats.skipped > 0 {
                        append_log(
                            &log_for_done,
                            &format!(
                                "[GXFRecall] Warning: {} record(s) without an ID were left unchanged.",
                                stats.skipped
                            ),
                        );
                    }
                    set_result(
                        &result_for_done,
                        &format!(
                            "# GXF mRNA Feature Re-calc\nInput: {input_for_done}\nOutput: {output_for_done}\nInput format: {}\nRecords written: {}\nmRNA features derived: {}\nmRNA features appended: {}\nRecords without ID: {}\nOutput format: GFF3\n",
                            stats.input_type.name(),
                            stats.records,
                            stats.mrna_created,
                            stats.mrna_added,
                            stats.skipped
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[GXFRecall] Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!(
                            "# GXF mRNA Feature Re-calc\n\nError:\n{error}\n"
                        ),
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
            "gntools-rs-gxf-mrna-recalc-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn run(name: &str, gxf: &str) -> (String, RecallStats) {
        let root = temp_path(name);
        std::fs::create_dir_all(&root).unwrap();
        let input_path = root.join("input.gxf");
        let output_path = root.join("output.gff3");
        std::fs::write(&input_path, gxf).unwrap();
        let stats = recall_mrna_features(&input_path, &output_path).unwrap();
        let output = std::fs::read_to_string(&output_path).unwrap();
        let _ = std::fs::remove_dir_all(root);
        (output, stats)
    }

    #[test]
    fn recalled_outputs_and_counts_match_python() {
        let (output, stats) = run(
            "basic",
            "##gff-version 3\n# comment\nchr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t100\t1000\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tID=e1;Parent=t1\nchr1\tsrc\tgene\t2000\t3000\t.\t+\t.\tID=g2;Name=G2\nchr1\tsrc\texon\t2100\t2200\t.\t+\t.\tID=e2;Parent=t2;gene_id=g2;gene_name=G2\nchr1\tsrc\texon\t2500\t2600\t.\t+\t.\tID=e3;Parent=t2\n",
        );
        assert_eq!(
            output,
            "##gff-version 3\nchr1\tsrc\tgene\t100\t1000\t.\t+\t.\tID=g1\nchr1\tsrc\tmRNA\t100\t1000\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tID=e1;Parent=t1\nchr1\tsrc\tgene\t2000\t3000\t.\t+\t.\tID=g2;Name=G2\nchr1\tsrc\texon\t2100\t2200\t.\t+\t.\tID=e2;Parent=t2;gene_id=g2;gene_name=G2\nchr1\tsrc\texon\t2500\t2600\t.\t+\t.\tID=e3;Parent=t2\nchr1\tRecall\tmRNA\t2100\t2600\t.\t+\t.\tID=t2;gene_id=g2;gene_name=G2;Parent=g2,G2\n"
        );
        assert_eq!(stats.input_type, GxfType::Gff3);
        assert_eq!(stats.records, 7);
        assert_eq!(stats.mrna_created, 2);
        assert_eq!(stats.mrna_added, 1);
        assert_eq!(stats.skipped, 0);

        let (output, stats) = run(
            "self_and_skips",
            "chr1\tsrc\tgene\t100\t1000\t.\t+\t.\tName=noID\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tID=e1;Name=Exon1\nchr1\tsrc\tCDS\t400\t500\t.\t+\t0\tName=NoParentNoID\nchr1\tsrc\tregion\t600\t700\t.\t+\t.\tID=r1;Note=x\n",
        );
        assert_eq!(
            output,
            "##gff-version 3\nchr1\tsrc\tgene\t100\t1000\t.\t+\t.\tName=noID\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tID=e1;Name=Exon1;Parent=e1-mRNA\nchr1\tsrc\tCDS\t400\t500\t.\t+\t0\tName=NoParentNoID;Parent=\nchr1\tsrc\tregion\t600\t700\t.\t+\t.\tID=r1;Note=x\nchr1\tRecall\tmRNA\t200\t300\t.\t+\t.\tID=e1-mRNA;Name=Exon1\n"
        );
        assert_eq!(stats.records, 5);
        assert_eq!(stats.mrna_created, 1);
        assert_eq!(stats.mrna_added, 1);
        assert_eq!(stats.skipped, 2);

        let (output, stats) = run(
            "gtf",
            "chr1\tsrc\tgene\t100\t1000\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tsrc\tmRNA\t100\t1000\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tsrc\texon\t400\t500\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tsrc\tgene\t2000\t3000\t.\t+\t.\tgene_id \"g2\";\nchr1\tsrc\texon\t2100\t2200\t.\t+\t.\tgene_id \"g2\"; transcript_id \"t2\";\nchr1\tsrc\tCDS\t2500\t2600\t.\t+\t0\tgene_id \"g2\"; transcript_id \"t2\";\n",
        );
        assert_eq!(
            output,
            "##gff-version 3\nchr1\tsrc\tgene\t100\t1000\t.\t+\t.\ttranscript_id=t1;ID=g1\nchr1\tsrc\tmRNA\t100\t1000\t.\t+\t.\tParent=g1;ID=t1\nchr1\tsrc\texon\t200\t300\t.\t+\t.\tgene_id=g1;Parent=t1\nchr1\tsrc\texon\t400\t500\t.\t+\t.\tgene_id=g1;Parent=t1\nchr1\tsrc\tgene\t2000\t3000\t.\t+\t.\tID=g2\nchr1\tsrc\texon\t2100\t2200\t.\t+\t.\tgene_id=g2;Parent=t2\nchr1\tsrc\tCDS\t2500\t2600\t.\t+\t0\tgene_id=g2;Parent=t2\nchr1\tRecall\tmRNA\t2100\t2600\t.\t+\t.\tgene_id=g2;Parent=g2;ID=t2\n"
        );
        assert_eq!(stats.input_type, GxfType::Gtf);
        assert_eq!(stats.records, 8);
        assert_eq!(stats.mrna_created, 2);
        assert_eq!(stats.mrna_added, 1);
        assert_eq!(stats.skipped, 0);

        let (output, stats) = run(
            "attrs",
            "chr2\tsrc\tgene\t100\t1000\t.\t-\t.\tID=g1\nchr2\tsrc\tmRNA\t100\t1000\t.\t-\t.\tID=t1;Parent=g1\nchr2\tsrc\texon\t200\t300\t.\t-\t.\tID=e1;Parent=t2;gene_id=g1;gene_name=G1;Name=Ex\nchr2\tsrc\texon\t900\t1000\t.\t-\t.\tID=e2;Parent=t2;Note=Second\nchr2\tsrc\texon\t150\t250\t.\t-\t.\tID=e3;Parent=t2\n",
        );
        assert_eq!(
            output,
            "##gff-version 3\nchr2\tsrc\tgene\t100\t1000\t.\t-\t.\tID=g1\nchr2\tsrc\tmRNA\t100\t1000\t.\t-\t.\tID=t1;Parent=g1\nchr2\tsrc\texon\t200\t300\t.\t-\t.\tID=e1;Parent=t2;gene_id=g1;gene_name=G1;Name=Ex\nchr2\tsrc\texon\t900\t1000\t.\t-\t.\tID=e2;Parent=t2;Note=Second\nchr2\tsrc\texon\t150\t250\t.\t-\t.\tID=e3;Parent=t2\nchr2\tRecall\tmRNA\t150\t1000\t.\t-\t.\tID=t2;gene_id=g1;gene_name=G1;Name=Ex;Parent=g1,G1\n"
        );
        assert_eq!(stats.mrna_created, 1);
        assert_eq!(stats.mrna_added, 1);

        let (output, stats) = run(
            "collision",
            "chr1\tsrc\tregion\t1\t10\t.\t+\t.\tID=t1\nchr1\tsrc\texon\t100\t200\t.\t+\t.\tID=e1;Parent=t1,t9\nchr1\tsrc\texon\t300\t400\t.\t+\t.\tID=e2;Parent=t9\n",
        );
        assert_eq!(
            output,
            "##gff-version 3\nchr1\tsrc\tregion\t1\t10\t.\t+\t.\tID=t1\nchr1\tsrc\texon\t100\t200\t.\t+\t.\tID=e1;Parent=t1,t9\nchr1\tsrc\texon\t300\t400\t.\t+\t.\tID=e2;Parent=t9\nchr1\tRecall\tmRNA\t300\t400\t.\t+\t.\tID=t9\n"
        );
        assert_eq!(stats.records, 4);
        assert_eq!(stats.mrna_created, 2);
        assert_eq!(stats.mrna_added, 1);

        let (output, stats) = run(
            "empty",
            "chr1\tsrc\texon\t1\t10\t.\t+\t.\tID=\nchr1\tsrc\texon\t20\t30\t.\t+\t.\tID=;Parent=\nchr1\tsrc\tgene\t40\t50\t.\t+\t.\tID=\n",
        );
        assert_eq!(
            output,
            "##gff-version 3\nchr1\tsrc\texon\t1\t10\t.\t+\t.\tID=;Parent=-mRNA\nchr1\tsrc\texon\t20\t30\t.\t+\t.\tID=;Parent=\nchr1\tsrc\tgene\t40\t50\t.\t+\t.\tID=\nchr1\tRecall\tmRNA\t1\t10\t.\t+\t.\tID=-mRNA\n"
        );
        assert_eq!(stats.records, 4);
        assert_eq!(stats.mrna_created, 2);
        assert_eq!(stats.mrna_added, 1);

        let (output, stats) = run(
            "codon",
            "chr1\tsrc\tstart_codon\t1\t3\t.\t+\t0\tParent=t1\nchr1\tsrc\tstop_codon\t10\t12\t.\t+\t0\tParent=t1\nchr1\tsrc\tCDS\t4\t9\t.\t+\t0\tParent=t1\n",
        );
        assert_eq!(
            output,
            "##gff-version 3\nchr1\tsrc\tstart_codon\t1\t3\t.\t+\t0\tParent=t1\nchr1\tsrc\tstop_codon\t10\t12\t.\t+\t0\tParent=t1\nchr1\tsrc\tCDS\t4\t9\t.\t+\t0\tParent=t1\nchr1\tRecall\tmRNA\t1\t12\t.\t+\t.\tID=t1\n"
        );
        assert_eq!(stats.records, 4);
        assert_eq!(stats.mrna_created, 1);
        assert_eq!(stats.mrna_added, 1);
    }

    #[test]
    fn errors_and_output_paths_match_python() {
        let root = temp_path("errors");
        std::fs::create_dir_all(&root).unwrap();
        let undetected = root.join("undetected.gff3");
        let output = root.join("output.gff3");
        std::fs::write(&undetected, "chr1\tsrc\tgene\t1\t2\t.\t+\t.\n").unwrap();
        assert_eq!(
            recall_mrna_features(&undetected, &output).unwrap_err(),
            "Cannot decide whether the input file is GFF3 or GTF format."
        );

        let directory = root.to_string_lossy();
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", ""),
            "/tmp/in/sample.recalled.gff3"
        );
        assert_eq!(
            resolve_output_path("sample.gff3", ""),
            "./sample.recalled.gff3"
        );
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", &directory),
            root.join("sample.recalled.gff3").to_string_lossy()
        );
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", "/tmp/explicit.gff3"),
            "/tmp/explicit.gff3"
        );
        let _ = std::fs::remove_dir_all(root);
    }
}
