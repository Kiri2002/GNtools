use std::cell::Cell;
use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};
use std::rc::Rc;

use gtk::prelude::*;
use num_bigint::BigInt;
use num_traits::Signed;

use super::RunState;
use super::gxf_io::{
    GxfType, detect_gxf_type, gtf_to_gff, parse_gxf_records, parse_python_bigint, read_gxf_text,
};
use super::python_regex::PythonRegex;

const SEP: &str = "#TBtools#";
const GENE_KEYS: &[&str] = &[
    "Parent", "parent", "gene_id", "geneID", "gene", "Gene_id", "Name", "name",
];

#[derive(Debug)]
pub(crate) struct RepStats {
    file_type: GxfType,
    rows: usize,
    genes: usize,
    transcripts: usize,
    no_parent: usize,
    warnings: Vec<String>,
}

fn attr_values<'a>(attributes: &'a [(String, Vec<String>)], key: &str) -> Option<&'a [String]> {
    attributes
        .iter()
        .find(|(existing_key, _)| existing_key == key)
        .map(|(_, values)| values.as_slice())
}

fn is_mrna_feature(feature: &str) -> bool {
    feature.eq_ignore_ascii_case("mRNA") || feature.eq_ignore_ascii_case("transcript")
}

fn last_segment(value: &str) -> &str {
    value.rsplit(SEP).next().unwrap_or(value)
}

fn add_gene_transcript(
    gene2trans: &mut Vec<(String, Vec<String>)>,
    gene_index: &mut HashMap<String, usize>,
    gene_id: String,
    trans_id: String,
) {
    if let Some(index) = gene_index.get(&gene_id).copied() {
        gene2trans[index].1.push(trans_id);
    } else {
        gene_index.insert(gene_id.clone(), gene2trans.len());
        gene2trans.push((gene_id, vec![trans_id]));
    }
}

fn ensure_transcript(
    trans_len: &mut Vec<(String, BigInt)>,
    trans_index: &mut HashMap<String, usize>,
    trans_id: &str,
) -> usize {
    if let Some(index) = trans_index.get(trans_id).copied() {
        index
    } else {
        let index = trans_len.len();
        trans_index.insert(trans_id.to_string(), index);
        trans_len.push((trans_id.to_string(), BigInt::from(0)));
        index
    }
}

pub(crate) fn representative_ids(
    in_path: &Path,
    out_path: &Path,
    feature_pattern: &str,
) -> Result<RepStats, String> {
    let text = read_gxf_text(in_path)?;
    let Some(gxf_type) = detect_gxf_type(&text) else {
        return Err("Cannot decide whether the input file is GFF3 or GTF format.".to_string());
    };
    let is_gtf = gxf_type == GxfType::Gtf;
    let feature_re = PythonRegex::compile(&format!("^(?:{feature_pattern})$"), true)
        .map_err(|error| format!("Invalid feature pattern: {error}"))?;

    let records = parse_gxf_records(&text, gxf_type)?;
    let mut gene2trans: Vec<(String, Vec<String>)> = Vec::new();
    let mut gene_index: HashMap<String, usize> = HashMap::new();
    let mut trans_len: Vec<(String, BigInt)> = Vec::new();
    let mut trans_index: HashMap<String, usize> = HashMap::new();
    let mut warnings: Vec<String> = Vec::new();

    for mut record in records {
        let start = parse_python_bigint(&record.start)?;
        let end = parse_python_bigint(&record.end)?;
        if is_mrna_feature(&record.feature) {
            if is_gtf {
                gtf_to_gff(&mut record);
            }
            let Some(ids) = attr_values(&record.attributes, "ID") else {
                continue;
            };
            let Some(first_id) = ids.first() else {
                continue;
            };
            let trans_id = format!("{}{}{}", record.chr, SEP, first_id);
            let mut gene_id: Option<String> = None;
            for key in GENE_KEYS {
                if let Some(values) = attr_values(&record.attributes, key) {
                    if let Some(value) = values.first() {
                        gene_id = Some(format!("{}{}{}", record.chr, SEP, value));
                        break;
                    }
                }
            }
            if gene_id.is_none() || gene_id.as_deref() == Some(trans_id.as_str()) {
                if warnings.is_empty() {
                    warnings.push(format!(
                        "Record without a usable parent attribute: {}",
                        record.original
                    ));
                }
                gene_id = Some(trans_id.clone());
            }
            add_gene_transcript(&mut gene2trans, &mut gene_index, gene_id.unwrap(), trans_id);
            continue;
        }

        if !feature_re.is_match(&record.feature) {
            continue;
        }
        if is_gtf {
            gtf_to_gff(&mut record);
        }
        let Some(parents) = attr_values(&record.attributes, "Parent") else {
            continue;
        };
        let Some(parent) = parents.first() else {
            continue;
        };
        let trans_id = format!("{}{}{}", record.chr, SEP, parent);
        let current_len = (end - start).abs() + 1;
        let index = ensure_transcript(&mut trans_len, &mut trans_index, &trans_id);
        trans_len[index].1 += current_len;
    }

    if gene2trans.is_empty() {
        for (trans_id, _) in &trans_len {
            add_gene_transcript(
                &mut gene2trans,
                &mut gene_index,
                trans_id.clone(),
                trans_id.clone(),
            );
        }
    }

    let mut rows: Vec<String> = Vec::new();
    for (gene_id, trans_ids) in &gene2trans {
        let possess = trans_ids
            .iter()
            .any(|trans_id| trans_index.contains_key(trans_id));
        for trans_id in trans_ids {
            ensure_transcript(&mut trans_len, &mut trans_index, trans_id);
        }
        if !possess {
            continue;
        }
        let mut ordered = trans_ids.clone();
        ordered.sort_by_key(|trans_id| {
            let length = trans_index
                .get(trans_id)
                .map(|index| trans_len[*index].1.clone())
                .unwrap_or_default();
            -length
        });
        let best = &ordered[0];
        let best_len = trans_index
            .get(best)
            .map(|index| trans_len[*index].1.clone())
            .unwrap_or_default();
        rows.push(format!(
            "{}\t{}\t{}",
            last_segment(best),
            last_segment(gene_id),
            best_len
        ));
    }

    let mut with_parents: HashSet<String> = HashSet::new();
    for (_, trans_ids) in &gene2trans {
        with_parents.extend(trans_ids.iter().cloned());
    }
    for (trans_id, length) in &trans_len {
        if with_parents.contains(trans_id) {
            continue;
        }
        rows.push(format!(
            "{}\t{}\t{}\tNo Valid Parent.",
            last_segment(trans_id),
            last_segment(trans_id),
            length
        ));
    }

    let output: String = rows.iter().map(|row| format!("{row}\n")).collect();
    std::fs::write(out_path, output).map_err(|error| error.to_string())?;
    let no_parent = rows
        .iter()
        .filter(|row| row.ends_with("No Valid Parent."))
        .count();

    Ok(RepStats {
        file_type: gxf_type,
        rows: rows.len(),
        genes: gene2trans.len(),
        transcripts: trans_len.len(),
        no_parent,
        warnings,
    })
}

fn file_stem(path: &str) -> String {
    super::python_stem::python_stem(path)
}

fn derived_output(in_path: &str) -> String {
    let name = format!("{}.representativeIDs.txt", file_stem(in_path));
    let parent = Path::new(in_path).parent();
    let parent = match parent {
        Some(parent) if !parent.as_os_str().is_empty() => parent,
        _ => Path::new("."),
    };
    parent.join(name).to_string_lossy().into_owned()
}

fn build_result_text(stats: &RepStats, in_path: &str, out_path: &str, pattern: &str) -> String {
    format!(
        "# GXF Representative mRNA ID Select\nInput: {in_path}\nOutput: {out_path}\nInput format: {}\nTarget feature: {pattern}\nGenes: {}\nTranscripts: {}\nRows: {}\nNo valid parent rows: {}\n",
        stats.file_type.name(),
        stats.genes,
        stats.transcripts,
        stats.rows,
        stats.no_parent,
    )
}

fn widget<T: IsA<gtk::glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GXF Representative mRNA ID Select page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_gxf_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_gxf_btn")?;
    let feature_entry = widget::<gtk::Entry>(builder, "feature_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_table_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_table_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(
        &input_btn,
        &input_entry,
        window,
        false,
        "Select Input GFF3/GTF File",
    );
    bind_file_chooser(
        &output_btn,
        &output_entry,
        window,
        true,
        "Save Representative ID Table",
    );
    attach_drop_target(&input_entry, false);
    attach_drop_target(&output_entry, true);

    let busy = Rc::new(Cell::new(false));
    let run_state = RunState::new(run_button.clone(), progress_bar.clone());
    {
        let busy = busy.clone();
        let input_entry = input_entry.clone();
        let feature_entry = feature_entry.clone();
        let output_entry = output_entry.clone();
        let result_textview = result_textview.clone();
        let log_textview = log_textview.clone();
        run_button.connect_clicked(move |_| {
            if busy.get() {
                return;
            }
            let in_path = input_entry.text().trim().to_string();
            if in_path.is_empty() || !Path::new(&in_path).is_file() {
                append_log(
                    &log_textview,
                    &format!(
                        "[GXFRepID] Error: input GXF file not found: {}",
                        if in_path.is_empty() {
                            "(not set)"
                        } else {
                            &in_path
                        }
                    ),
                );
                return;
            }
            let pattern = {
                let value = feature_entry.text().trim().to_string();
                if value.is_empty() {
                    "CDS".to_string()
                } else {
                    value
                }
            };
            let mut out_path = output_entry.text().trim().to_string();
            if out_path.is_empty() {
                out_path = derived_output(&in_path);
            } else if Path::new(&out_path).is_dir() {
                out_path = Path::new(&out_path)
                    .join(format!(
                        "{}.representativeIDs.txt",
                        file_stem(&in_path)
                    ))
                    .to_string_lossy()
                    .into_owned();
            }

            append_log(
                &log_textview,
                &format!("[GXFRepID] Starting: {in_path} -> {out_path}"),
            );
            append_log(
                &log_textview,
                &format!("[GXFRepID] Target feature pattern: {pattern}"),
            );
            busy.set(true);

            let input_for_worker = PathBuf::from(&in_path);
            let output_for_worker = PathBuf::from(&out_path);
            let pattern_for_worker = pattern.clone();
            let result_textview_done = result_textview.clone();
            let log_textview_done = log_textview.clone();
            let busy_done = busy.clone();
            run_state.run(
                move || {
                    representative_ids(
                        &input_for_worker,
                        &output_for_worker,
                        &pattern_for_worker,
                    )
                },
                move |outcome| {
                    busy_done.set(false);
                    match outcome {
                        Err(error) => {
                            append_log(
                                &log_textview_done,
                                &format!("[GXFRepID] Error: {error}"),
                            );
                            set_result(
                                &result_textview_done,
                                &format!(
                                    "# GXF Representative mRNA ID Select\n\nError:\n{error}\n"
                                ),
                            );
                        }
                        Ok(stats) => {
                            for warning in &stats.warnings {
                                append_log(
                                    &log_textview_done,
                                    &format!("[GXFRepID] Warning: {warning}"),
                                );
                            }
                            append_log(
                                &log_textview_done,
                                &format!(
                                    "[GXFRepID] Finished: {} row(s), {} gene(s), {} transcript(s), {} without a valid parent.",
                                    stats.rows, stats.genes, stats.transcripts, stats.no_parent
                                ),
                            );
                            append_log(
                                &log_textview_done,
                                &format!("[GXFRepID] Output: {out_path}"),
                            );
                            set_result(
                                &result_textview_done,
                                &build_result_text(&stats, &in_path, &out_path, &pattern),
                            );
                        }
                    }
                },
            );
        });
    }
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

fn attach_drop_target(entry: &gtk::Entry, is_output: bool) {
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
        if path.is_dir() && !is_output {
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
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
        std::env::temp_dir().join(format!(
            "gntools-rs-gxf-representative-id-{}-{}-{}",
            std::process::id(),
            id,
            name
        ))
    }

    fn fixture(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/gxf_representative_id")
            .join(name)
    }

    fn read_fixture(name: &str) -> String {
        std::fs::read_to_string(fixture(name)).unwrap()
    }

    fn stats_text(stats: &RepStats) -> String {
        let mut text = format!(
            "type={}\nrows={}\ngenes={}\ntranscripts={}\nno_parent={}\nwarnings={}\n",
            stats.file_type.name(),
            stats.rows,
            stats.genes,
            stats.transcripts,
            stats.no_parent,
            stats.warnings.len()
        );
        for warning in &stats.warnings {
            text.push_str(&format!("warning={warning}\n"));
        }
        text
    }

    #[test]
    fn representative_ids_match_python_for_gff3_and_gtf() {
        for (name, input, pattern, result_input) in [
            ("gff3", "gff3.input.gff3", "CDS", "gff3.input.gff3"),
            ("gtf", "gtf.input.gtf", "CDS", "gtf.input.gtf"),
        ] {
            let work_dir = temp_path(name);
            std::fs::create_dir_all(&work_dir).unwrap();
            let output = work_dir.join("out.txt");
            let stats = representative_ids(&fixture(input), &output, pattern).unwrap();
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                read_fixture(&format!("{name}.output.txt")),
                "{name} output"
            );
            assert_eq!(
                stats_text(&stats),
                read_fixture(&format!("{name}.stats.txt")),
                "{name} stats"
            );
            assert_eq!(
                build_result_text(&stats, result_input, "out.txt", pattern),
                read_fixture(&format!("{name}.result.txt")),
                "{name} result"
            );

            let case_output = work_dir.join("case.txt");
            let case_stats = representative_ids(&fixture(input), &case_output, "cds").unwrap();
            assert_eq!(
                std::fs::read_to_string(&case_output).unwrap(),
                read_fixture(&format!("{name}.output.txt"))
            );
            assert_eq!(case_stats.rows, stats.rows);
            assert_eq!(case_stats.genes, stats.genes);
            let _ = std::fs::remove_dir_all(work_dir);
        }
    }

    #[test]
    fn pattern_errors_fallbacks_and_paths_match_python() {
        let work_dir = temp_path("fallback");
        std::fs::create_dir_all(&work_dir).unwrap();
        let output = work_dir.join("out.txt");
        let error = representative_ids(&fixture("gff3.input.gff3"), &output, "(").unwrap_err();
        assert!(error.starts_with("Invalid feature pattern: "), "{error:?}");

        let comment_only = work_dir.join("comments.gff3");
        std::fs::write(&comment_only, "##gff-version 3\n# no records\n").unwrap();
        assert_eq!(
            representative_ids(&comment_only, &output, "CDS").unwrap_err(),
            "Cannot decide whether the input file is GFF3 or GTF format."
        );

        let no_mrna = work_dir.join("nomrna.gff3");
        std::fs::write(
            &no_mrna,
            "chr1\tsrc\tCDS\t1\t100\t.\t+\t0\tID=c1;Parent=t1\n\
             chr1\tsrc\tCDS\t10\t59\t.\t+\t0\tID=c2;Parent=t2\n",
        )
        .unwrap();
        let fallback_output = work_dir.join("fallback.txt");
        let stats = representative_ids(&no_mrna, &fallback_output, "CDS").unwrap();
        assert_eq!(stats.rows, 2);
        assert_eq!(stats.genes, 2);
        assert_eq!(stats.transcripts, 2);
        assert_eq!(stats.no_parent, 0);
        assert_eq!(
            std::fs::read_to_string(&fallback_output).unwrap(),
            "t1\tt1\t100\nt2\tt2\t50\n"
        );

        assert_eq!(
            derived_output("input.gff3"),
            "./input.representativeIDs.txt"
        );
        assert_eq!(
            derived_output("dir/input.gff3"),
            "dir/input.representativeIDs.txt"
        );
        assert_eq!(file_stem("dir/foo.bar.gff3"), "foo.bar");
        let _ = std::fs::remove_dir_all(work_dir);
    }

    #[test]
    fn huge_cds_lengths_round_trip_exactly() {
        let work_dir = temp_path("huge");
        std::fs::create_dir_all(&work_dir).unwrap();
        let input = work_dir.join("huge.gff3");
        let start = "100000000000000000000000000000000000000000";
        let end = "200000000000000000000000000000000000000000";
        let gff = format!(
            "##gff-version 3\nchr1\tsrc\tmRNA\t{start}\t{end}\t.\t+\t.\tID=t1\nchr1\tsrc\tCDS\t{start}\t{end}\t.\t+\t0\tParent=t1\n"
        );
        std::fs::write(&input, gff).unwrap();
        let output = work_dir.join("out.txt");
        let stats = representative_ids(&input, &output, "CDS").unwrap();
        assert_eq!(stats.rows, 1);
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            "t1\tt1\t100000000000000000000000000000000000000001\n"
        );
        let _ = std::fs::remove_dir_all(work_dir);
    }
}
