use std::cell::Cell;
use std::collections::HashSet;
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::rc::Rc;
use std::sync::atomic::{AtomicU64, Ordering};

use gtk::gio;
use gtk::prelude::*;
use regex::RegexBuilder;

use super::RunState;
use super::gxf_io::{GxfType, detect_gxf_type, gtf_to_gff, parse_gxf_records, read_gxf_text};
use super::gxf_representative_id::representative_ids;
use super::table_cast::{py_splitlines, python_repr};

static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

#[derive(Debug)]
pub(crate) struct RepGxfStats {
    file_type: GxfType,
    kept: usize,
    total: usize,
    transcripts: usize,
    genes: usize,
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

fn temp_ids_path() -> PathBuf {
    let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
    std::env::temp_dir().join(format!("gntools_repgxf_{}_{}.ids", std::process::id(), id))
}

fn read_representative_sets(
    in_path: &Path,
    feature_pattern: &str,
) -> Result<(HashSet<String>, HashSet<String>), String> {
    let ids_path = temp_ids_path();
    let ids_result = representative_ids(in_path, &ids_path, feature_pattern);
    let rows_result = match ids_result {
        Ok(_) => std::fs::read_to_string(&ids_path).map_err(|error| error.to_string()),
        Err(error) => Err(error),
    };
    let _ = std::fs::remove_file(&ids_path);
    let rows = rows_result?;
    let mut mrna_ids = HashSet::new();
    let mut gene_ids = HashSet::new();
    for line in py_splitlines(&rows) {
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 2 {
            continue;
        }
        mrna_ids.insert(columns[0].to_string());
        gene_ids.insert(columns[1].to_string());
    }
    Ok((mrna_ids, gene_ids))
}

pub(crate) fn representative_gxf(
    in_path: &Path,
    out_path: &Path,
    feature_pattern: &str,
    attach_pattern: &str,
) -> Result<RepGxfStats, String> {
    let text = read_gxf_text(in_path)?;
    let Some(gxf_type) = detect_gxf_type(&text) else {
        return Err("Cannot decide whether the input file is GFF3 or GTF format.".to_string());
    };
    let is_gtf = gxf_type == GxfType::Gtf;
    let mut attach_pattern = attach_pattern;
    if attach_pattern.trim().to_lowercase() == feature_pattern.trim().to_lowercase() {
        attach_pattern = "";
    }
    let target_re = RegexBuilder::new(&format!("^(?:{feature_pattern})$"))
        .case_insensitive(true)
        .build()
        .map_err(|error| format!("Invalid target feature pattern: {error}"))?;
    let attach_re = if attach_pattern.is_empty() {
        None
    } else {
        Some(
            RegexBuilder::new(attach_pattern)
                .case_insensitive(true)
                .build()
                .map_err(|error| format!("Invalid attaching feature pattern: {error}"))?,
        )
    };

    let (mrna_ids, gene_ids) = read_representative_sets(in_path, feature_pattern)?;
    let records = parse_gxf_records(&text, gxf_type)?;
    let mut writer = File::create(out_path).map_err(|error| error.to_string())?;
    let mut kept = 0usize;
    let mut total = 0usize;

    for record in records {
        total += 1;
        let mut converted = record.clone();
        if is_gtf {
            gtf_to_gff(&mut converted);
        }
        let attributes = &converted.attributes;
        if is_mrna_feature(&converted.feature) {
            if let Some(id) = attr_values(attributes, "ID").and_then(|ids| ids.first()) {
                if mrna_ids.contains(id) {
                    writer
                        .write_all(format!("{}\n", record.original).as_bytes())
                        .map_err(|error| error.to_string())?;
                    kept += 1;
                }
            }
            continue;
        }
        if target_re.is_match(&converted.feature) {
            if let Some(parent) =
                attr_values(attributes, "Parent").and_then(|parents| parents.first())
            {
                if mrna_ids.contains(parent) {
                    writer
                        .write_all(format!("{}\n", record.original).as_bytes())
                        .map_err(|error| error.to_string())?;
                    kept += 1;
                }
            }
            continue;
        }
        if let Some(attach_re) = &attach_re {
            if attach_re.is_match(&converted.feature) {
                if let Some(parent) =
                    attr_values(attributes, "Parent").and_then(|parents| parents.first())
                {
                    if mrna_ids.contains(parent) {
                        writer
                            .write_all(format!("{}\n", record.original).as_bytes())
                            .map_err(|error| error.to_string())?;
                        kept += 1;
                    }
                }
                continue;
            }
        }
        if let Some(id) = attr_values(attributes, "ID").and_then(|ids| ids.first()) {
            if gene_ids.contains(id) {
                writer
                    .write_all(format!("{}\n", record.original).as_bytes())
                    .map_err(|error| error.to_string())?;
                kept += 1;
            }
        }
    }
    writer.flush().map_err(|error| error.to_string())?;
    Ok(RepGxfStats {
        file_type: gxf_type,
        kept,
        total,
        transcripts: mrna_ids.len(),
        genes: gene_ids.len(),
    })
}

fn file_stem(path: &str) -> String {
    Path::new(path)
        .file_stem()
        .map(|stem| stem.to_string_lossy().into_owned())
        .unwrap_or_default()
}

fn derived_output(in_path: &str) -> String {
    let name = format!("{}.representative.gxf", file_stem(in_path));
    let parent = Path::new(in_path).parent();
    let parent = match parent {
        Some(parent) if !parent.as_os_str().is_empty() => parent,
        _ => Path::new("."),
    };
    parent.join(name).to_string_lossy().into_owned()
}

fn build_result_text(
    stats: &RepGxfStats,
    in_path: &str,
    out_path: &str,
    feature: &str,
    attach: &str,
) -> String {
    format!(
        "# Representative GXF Obtain\nInput: {in_path}\nOutput: {out_path}\nInput format: {}\nTarget feature: {feature}\nAttaching feature: {}\nGenes: {}\nRepresentative transcripts: {}\nRecords kept: {} / {}\n",
        stats.file_type.name(),
        if attach.is_empty() {
            "(disabled)"
        } else {
            attach
        },
        stats.genes,
        stats.transcripts,
        stats.kept,
        stats.total,
    )
}

fn widget<T: IsA<gtk::glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Representative GXF Obtain page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_gxf_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_gxf_btn")?;
    let feature_entry = widget::<gtk::Entry>(builder, "feature_entry")?;
    let attach_entry = widget::<gtk::Entry>(builder, "attach_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_gxf_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_gxf_btn")?;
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
        "Save Representative GXF File",
    );
    attach_drop_target(&input_entry, false);
    attach_drop_target(&output_entry, true);

    let busy = Rc::new(Cell::new(false));
    let run_state = RunState::new(run_button.clone(), progress_bar.clone());
    {
        let busy = busy.clone();
        let input_entry = input_entry.clone();
        let feature_entry = feature_entry.clone();
        let attach_entry = attach_entry.clone();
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
                        "[GXFRepGXF] Error: input GXF file not found: {}",
                        if in_path.is_empty() {
                            "(not set)"
                        } else {
                            &in_path
                        }
                    ),
                );
                return;
            }
            let feature = {
                let value = feature_entry.text().trim().to_string();
                if value.is_empty() {
                    "CDS".to_string()
                } else {
                    value
                }
            };
            let attach = attach_entry.text().trim().to_string();
            let mut out_path = output_entry.text().trim().to_string();
            if out_path.is_empty() {
                out_path = derived_output(&in_path);
            } else if Path::new(&out_path).is_dir() {
                out_path = Path::new(&out_path)
                    .join(format!("{}.representative.gxf", file_stem(&in_path)))
                    .to_string_lossy()
                    .into_owned();
            }

            append_log(
                &log_textview,
                &format!("[GXFRepGXF] Starting: {in_path} -> {out_path}"),
            );
            append_log(
                &log_textview,
                &format!(
                    "[GXFRepGXF] Target feature: {}, attaching feature: {}",
                    python_repr(&feature),
                    python_repr(&attach)
                ),
            );
            busy.set(true);

            let input_for_worker = PathBuf::from(&in_path);
            let output_for_worker = PathBuf::from(&out_path);
            let feature_for_worker = feature.clone();
            let attach_for_worker = attach.clone();
            let result_textview_done = result_textview.clone();
            let log_textview_done = log_textview.clone();
            let busy_done = busy.clone();
            run_state.run(
                move || {
                    representative_gxf(
                        &input_for_worker,
                        &output_for_worker,
                        &feature_for_worker,
                        &attach_for_worker,
                    )
                },
                move |outcome| {
                    busy_done.set(false);
                    match outcome {
                        Err(error) => {
                            append_log(
                                &log_textview_done,
                                &format!("[GXFRepGXF] Error: {error}"),
                            );
                            set_result(
                                &result_textview_done,
                                &format!(
                                    "# Representative GXF Obtain\n\nError:\n{error}\n"
                                ),
                            );
                        }
                        Ok(stats) => {
                            append_log(
                                &log_textview_done,
                                &format!(
                                    "[GXFRepGXF] Finished: {} of {} record(s) kept for {} representative transcript(s) in {} gene(s).",
                                    stats.kept, stats.total, stats.transcripts, stats.genes
                                ),
                            );
                            append_log(
                                &log_textview_done,
                                &format!("[GXFRepGXF] Output: {out_path}"),
                            );
                            set_result(
                                &result_textview_done,
                                &build_result_text(
                                    &stats, &in_path, &out_path, &feature, &attach,
                                ),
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
    let entry = entry.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title(title);
        dialog.set_modal(true);
        let entry = entry.clone();
        if save {
            dialog.save(Some(&window), None::<&gio::Cancellable>, move |result| {
                if let Ok(file) = result {
                    if let Some(path) = file.path() {
                        entry.set_text(&path.to_string_lossy());
                    }
                }
            });
        } else {
            dialog.open(Some(&window), None::<&gio::Cancellable>, move |result| {
                if let Ok(file) = result {
                    if let Some(path) = file.path() {
                        entry.set_text(&path.to_string_lossy());
                    }
                }
            });
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    const DEFAULT_ATTACH: &str = "(.*exon.*)|(.*UTR.*)";
    static TEST_TEMP_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let id = TEST_TEMP_ID.fetch_add(1, Ordering::Relaxed);
        std::env::temp_dir().join(format!(
            "gntools-rs-gxf-representative-gxf-{}-{}-{}",
            std::process::id(),
            id,
            name
        ))
    }

    fn fixture(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/gxf_representative_gxf")
            .join(name)
    }

    fn read_fixture(name: &str) -> String {
        std::fs::read_to_string(fixture(name)).unwrap()
    }

    fn stats_text(stats: &RepGxfStats) -> String {
        format!(
            "type={}\nkept={}\ntotal={}\ntranscripts={}\ngenes={}\n",
            stats.file_type.name(),
            stats.kept,
            stats.total,
            stats.transcripts,
            stats.genes
        )
    }

    #[test]
    fn representative_gxf_matches_python_for_gff3_and_gtf() {
        for (name, input) in [("gff3", "gff3.input.gff3"), ("gtf", "gtf.input.gtf")] {
            let work_dir = temp_path(name);
            std::fs::create_dir_all(&work_dir).unwrap();
            let output = work_dir.join("out.gxf");
            let stats =
                representative_gxf(&fixture(input), &output, "CDS", DEFAULT_ATTACH).unwrap();
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                read_fixture(&format!("{name}.representative.gxf")),
                "{name} output"
            );
            assert_eq!(
                stats_text(&stats),
                read_fixture(&format!("{name}.stats.txt")),
                "{name} stats"
            );
            assert_eq!(
                build_result_text(&stats, input, "out.gxf", "CDS", DEFAULT_ATTACH),
                read_fixture(&format!("{name}.result.txt")),
                "{name} result"
            );
            let _ = std::fs::remove_dir_all(work_dir);
        }
    }

    #[test]
    fn attach_equality_blank_and_pattern_errors_match_python() {
        let work_dir = temp_path("attach");
        std::fs::create_dir_all(&work_dir).unwrap();
        let no_attach = work_dir.join("noattach.gxf");
        let stats =
            representative_gxf(&fixture("gff3.input.gff3"), &no_attach, "CDS", "CDS").unwrap();
        assert_eq!(
            std::fs::read_to_string(&no_attach).unwrap(),
            read_fixture("gff3.noattach.gxf")
        );
        assert_eq!(stats_text(&stats), read_fixture("gff3.noattach.stats.txt"));
        assert_eq!(
            build_result_text(&stats, "gff3.input.gff3", "out.gxf", "CDS", "CDS"),
            read_fixture("gff3.blankattach.result.txt")
                .replace("Attaching feature: (disabled)", "Attaching feature: CDS")
        );

        let blank_attach = work_dir.join("blank.gxf");
        let stats =
            representative_gxf(&fixture("gff3.input.gff3"), &blank_attach, "CDS", "").unwrap();
        assert_eq!(
            std::fs::read_to_string(&blank_attach).unwrap(),
            read_fixture("gff3.noattach.gxf")
        );
        assert_eq!(stats_text(&stats), read_fixture("gff3.noattach.stats.txt"));
        assert_eq!(
            build_result_text(&stats, "gff3.input.gff3", "out.gxf", "CDS", ""),
            read_fixture("gff3.blankattach.result.txt")
        );

        let output = work_dir.join("error.gxf");
        let target_error =
            representative_gxf(&fixture("gff3.input.gff3"), &output, "(", DEFAULT_ATTACH)
                .unwrap_err();
        assert!(
            target_error.starts_with("Invalid target feature pattern: "),
            "{target_error:?}"
        );
        let attach_error =
            representative_gxf(&fixture("gff3.input.gff3"), &output, "CDS", "(").unwrap_err();
        assert!(
            attach_error.starts_with("Invalid attaching feature pattern: "),
            "{attach_error:?}"
        );
        let both_error =
            representative_gxf(&fixture("gff3.input.gff3"), &output, "(", "(").unwrap_err();
        assert!(
            both_error.starts_with("Invalid target feature pattern: "),
            "{both_error:?}"
        );

        let comments = work_dir.join("comments.gff3");
        std::fs::write(&comments, "# no records\n").unwrap();
        assert_eq!(
            representative_gxf(&comments, &output, "CDS", DEFAULT_ATTACH).unwrap_err(),
            "Cannot decide whether the input file is GFF3 or GTF format."
        );
        assert_eq!(derived_output("input.gff3"), "./input.representative.gxf");
        assert_eq!(
            derived_output("dir/input.gff3"),
            "dir/input.representative.gxf"
        );
        assert_eq!(file_stem("dir/foo.bar.gff3"), "foo.bar");
        let _ = std::fs::remove_dir_all(work_dir);
    }
}
