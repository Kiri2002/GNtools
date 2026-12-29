use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::chromosome_common::read_text;
use super::python_stem::python_dirname;

const PREFIX: &str = "[MicroSynteny]";
const INPUT_FORMATS: [&str; 2] = ["GenePair", "BlastTab6"];
const DEFAULT_OUTPUT_NAME: &str = "LinkedRegion.txt";

#[derive(Debug, Clone)]
pub(crate) struct MicroSyntenyStats {
    pub(crate) out_path: String,
    pub(crate) written: usize,
    pub(crate) skipped: usize,
}

fn resolve_output_path(input_path: &str, output_text: &str) -> String {
    let value = output_text.trim();
    if value.is_empty() || Path::new(value).is_dir() {
        let directory = if !value.is_empty() {
            value.to_string()
        } else {
            let directory = python_dirname(input_path);
            if directory.is_empty() {
                ".".to_string()
            } else {
                directory
            }
        };
        Path::new(&directory)
            .join(DEFAULT_OUTPUT_NAME)
            .to_string_lossy()
            .into_owned()
    } else {
        value.to_string()
    }
}

fn read_gene_index(path: &str) -> Result<HashMap<String, Vec<String>>, String> {
    if !Path::new(path).is_file() {
        return Err(format!("Simplified GFF not found: {path}"));
    }
    let content = read_text(Path::new(path))?;
    let mut genes: HashMap<String, Vec<String>> = HashMap::new();
    for line in content.split('\n') {
        if line.is_empty() || line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let columns: Vec<String> = line.split('\t').map(str::to_string).collect();
        if columns.len() < 2 {
            continue;
        }
        genes.insert(columns[1].clone(), columns);
    }
    Ok(genes)
}

fn gene_field<'a>(columns: &'a [String], index: usize, gene: &str) -> Result<&'a str, String> {
    columns.get(index).map(String::as_str).ok_or_else(|| {
        format!("Simplified GFF row for gene '{gene}' has fewer than 4 tab-separated columns.")
    })
}

pub(crate) fn transform_micro_synteny(
    in_path: &str,
    out_path: &str,
    input_format: &str,
    gff_path: &str,
    log: &mut dyn FnMut(&str),
) -> Result<MicroSyntenyStats, String> {
    if !Path::new(in_path).is_file() {
        return Err(format!("Input table not found: {in_path}"));
    }
    let mut written = 0usize;
    let mut skipped = 0usize;
    if input_format == "BlastTab6" {
        let content = read_text(Path::new(in_path))?;
        let handle = File::create(out_path).map_err(|error| error.to_string())?;
        let mut writer = BufWriter::new(handle);
        for line in content.split('\n') {
            if line.starts_with('#') || line.trim().is_empty() {
                continue;
            }
            let columns: Vec<&str> = line.split('\t').collect();
            if columns.len() < 12 {
                skipped += 1;
                continue;
            }
            let fields = [
                columns[0],
                columns[6],
                columns[7],
                columns[1],
                columns[8],
                columns[9],
                columns[11],
                columns[10],
            ];
            writer
                .write_all(fields.join("\t").as_bytes())
                .map_err(|error| error.to_string())?;
            writer.write_all(b"\n").map_err(|error| error.to_string())?;
            written += 1;
        }
        writer.flush().map_err(|error| error.to_string())?;
    } else {
        if gff_path.is_empty() {
            return Err("A simplified GFF file is required for GenePair input.".to_string());
        }
        let genes = read_gene_index(gff_path)?;
        let content = read_text(Path::new(in_path))?;
        let handle = File::create(out_path).map_err(|error| error.to_string())?;
        let mut writer = BufWriter::new(handle);
        for line in content.split('\n') {
            if line.starts_with('#') || line.trim().is_empty() {
                continue;
            }
            let columns: Vec<&str> = line.split('\t').collect();
            if columns.len() < 2 {
                continue;
            }
            let (Some(first), Some(second)) = (genes.get(columns[0]), genes.get(columns[1])) else {
                skipped += 1;
                continue;
            };
            let mut fields = vec![
                gene_field(first, 0, columns[0])?,
                gene_field(first, 2, columns[0])?,
                gene_field(first, 3, columns[0])?,
                gene_field(second, 0, columns[1])?,
                gene_field(second, 2, columns[1])?,
                gene_field(second, 3, columns[1])?,
            ];
            if columns.len() > 2 {
                fields.push(columns[2]);
            }
            writer
                .write_all(fields.join("\t").as_bytes())
                .map_err(|error| error.to_string())?;
            writer.write_all(b"\n").map_err(|error| error.to_string())?;
            written += 1;
        }
        writer.flush().map_err(|error| error.to_string())?;
    }
    let mut message = format!("{PREFIX} {written} linked region(s)");
    if skipped > 0 {
        message.push_str(&format!(", {skipped} skipped"));
    }
    log(&message);
    log(&format!("{PREFIX} Wrote {out_path}"));
    Ok(MicroSyntenyStats {
        out_path: out_path.to_string(),
        written,
        skipped,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder.object::<T>(name).ok_or_else(|| {
        format!("Text Transformat for Micro-Synteny View page is missing widget #{name}")
    })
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

fn bind_drop_target(entry: &gtk::Entry) {
    let target_entry = entry.clone();
    crate::file_drop::attach_file_drop_target(entry, move |files| {
        let Some(path) = files.into_iter().next().and_then(|file| file.path()) else {
            return false;
        };
        target_entry.set_text(&path.to_string_lossy());
        true
    });
}

#[allow(deprecated)]
pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let gff_entry = widget::<gtk::Entry>(builder, "gff_entry")?;
    let gff_btn = widget::<gtk::Button>(builder, "gff_btn")?;
    let format_combo = widget::<gtk::ComboBoxText>(builder, "format_combo")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &input_btn,
        &input_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Input Table",
    );
    super::file_chooser::bind_entry_chooser(
        &gff_btn,
        &gff_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Simplified GFF",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Linked Region Table",
    );
    for entry in [&input_entry, &gff_entry, &output_entry] {
        bind_drop_target(entry);
    }
    for input_format in INPUT_FORMATS {
        format_combo.append_text(input_format);
    }
    format_combo.set_active(Some(0));

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let path = input_entry.text().trim().to_string();
        if path.is_empty() || !Path::new(&path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the input table."),
            );
            return;
        }
        let mode = format_combo
            .active_text()
            .map(|value| value.to_string())
            .unwrap_or_else(|| "GenePair".to_string());
        let gff = gff_entry.text().trim().to_string();
        if mode == "GenePair" && (gff.is_empty() || !Path::new(&gff).is_file()) {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the simplified GFF."),
            );
            return;
        }
        let output = resolve_output_path(&path, &output_entry.text());
        append_log(&log_textview, &format!("{PREFIX} Transforming ..."));

        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                transform_micro_synteny(&path, &output, &mode, &gff, &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<MicroSyntenyStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Text Transformat for Micro-Synteny View\nLinked regions: {}\nSkipped: {}\nOutput: {}\n",
                            stats.written, stats.skipped, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!(
                            "# Text Transformat for Micro-Synteny View\n\nError:\n{error}\n"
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
    use std::fs;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-micro-synteny-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn collect_logs(call: impl FnOnce(&mut dyn FnMut(&str))) -> Vec<String> {
        let mut logs = Vec::new();
        call(&mut |message| logs.push(message.to_string()));
        logs
    }

    #[test]
    fn transforms_gene_pairs_using_the_simplified_gff() {
        let work = temp_dir("gene-pair");
        let gff = work.join("genes.gff");
        let input = work.join("pairs.txt");
        let output = work.join("linked.txt");
        fs::write(
            &gff,
            concat!(
                "# chr\tgene\tstart\tend\n",
                "chr1\tGeneA\t100\t200\n",
                "chr1\tGeneB\t300\t400\t-\n",
                "chr2\tGeneC\t50\t75\t+\tDisplayC\n",
            ),
        )
        .unwrap();
        fs::write(
            &input,
            concat!(
                "# header\n",
                "\n",
                "GeneA\tGeneB\n",
                "GeneA\tGeneB\textra\n",
                "GeneA\tGeneC\tX\tY\n",
                "GeneA\tUnknown\n",
                "short\n",
                "GeneC\tGeneA\tZ\n",
            ),
        )
        .unwrap();
        let logs = collect_logs(|log| {
            transform_micro_synteny(
                &input.to_string_lossy(),
                &output.to_string_lossy(),
                "GenePair",
                &gff.to_string_lossy(),
                log,
            )
            .unwrap();
        });
        assert_eq!(
            fs::read_to_string(&output).unwrap(),
            concat!(
                "chr1\t100\t200\tchr1\t300\t400\n",
                "chr1\t100\t200\tchr1\t300\t400\textra\n",
                "chr1\t100\t200\tchr2\t50\t75\tX\n",
                "chr2\t50\t75\tchr1\t100\t200\tZ\n",
            )
        );
        assert_eq!(
            logs,
            vec![
                "[MicroSynteny] 4 linked region(s), 1 skipped".to_string(),
                format!("[MicroSynteny] Wrote {}", output.display()),
            ]
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn transforms_blast_tab6_columns() {
        let work = temp_dir("blast");
        let input = work.join("hits.tsv");
        let output = work.join("linked.txt");
        fs::write(
            &input,
            concat!(
                "# comment\n",
                "q1\ts1\t99\t100\t0\t0\t10\t20\t30\t40\t1e-5\t55\n",
                "q2\ts2\t90\t80\t1\t2\t5\t6\t7\t8\t0.1\t9\textra\n",
                "short\trow\n",
                "\n",
                "   \n",
                "q3\ts3\t90\t80\t1\t2\t5\t6\t7\t8\t0.1\n",
            ),
        )
        .unwrap();
        let logs = collect_logs(|log| {
            transform_micro_synteny(
                &input.to_string_lossy(),
                &output.to_string_lossy(),
                "BlastTab6",
                "",
                log,
            )
            .unwrap();
        });
        assert_eq!(
            fs::read_to_string(&output).unwrap(),
            concat!(
                "q1\t10\t20\ts1\t30\t40\t55\t1e-5\n",
                "q2\t5\t6\ts2\t7\t8\t9\t0.1\n",
            )
        );
        assert_eq!(
            logs,
            vec![
                "[MicroSynteny] 2 linked region(s), 2 skipped".to_string(),
                format!("[MicroSynteny] Wrote {}", output.display()),
            ]
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn reports_missing_inputs_and_gff_requirements() {
        let work = temp_dir("errors");
        let input = work.join("pairs.txt");
        fs::write(&input, "GeneA\tGeneB\n").unwrap();
        let output = work.join("out.txt");
        let mut log = |_message: &str| {};
        let missing = work.join("missing.txt");
        assert_eq!(
            transform_micro_synteny(
                &missing.to_string_lossy(),
                &output.to_string_lossy(),
                "GenePair",
                "",
                &mut log,
            )
            .unwrap_err(),
            format!("Input table not found: {}", missing.display())
        );
        assert_eq!(
            transform_micro_synteny(
                &input.to_string_lossy(),
                &output.to_string_lossy(),
                "GenePair",
                "",
                &mut log,
            )
            .unwrap_err(),
            "A simplified GFF file is required for GenePair input."
        );
        let missing_gff = work.join("missing.gff");
        assert_eq!(
            transform_micro_synteny(
                &input.to_string_lossy(),
                &output.to_string_lossy(),
                "GenePair",
                &missing_gff.to_string_lossy(),
                &mut log,
            )
            .unwrap_err(),
            format!("Simplified GFF not found: {}", missing_gff.display())
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn logs_without_skipped_suffix_and_resolves_default_outputs() {
        let work = temp_dir("defaults");
        let gff = work.join("genes.gff");
        let input = work.join("pairs.txt");
        let output = work.join("linked.txt");
        fs::write(&gff, "chr1\tGeneA\t100\t200\nchr1\tGeneB\t300\t400\n").unwrap();
        fs::write(&input, "GeneA\tGeneB\n").unwrap();
        let logs = collect_logs(|log| {
            transform_micro_synteny(
                &input.to_string_lossy(),
                &output.to_string_lossy(),
                "GenePair",
                &gff.to_string_lossy(),
                log,
            )
            .unwrap();
        });
        assert_eq!(
            logs,
            vec![
                "[MicroSynteny] 1 linked region(s)".to_string(),
                format!("[MicroSynteny] Wrote {}", output.display()),
            ]
        );
        let input_text = input.to_string_lossy();
        assert_eq!(
            resolve_output_path(&input_text, ""),
            work.join(DEFAULT_OUTPUT_NAME)
                .to_string_lossy()
                .into_owned()
        );
        assert_eq!(
            resolve_output_path(&input_text, &work.to_string_lossy()),
            work.join(DEFAULT_OUTPUT_NAME)
                .to_string_lossy()
                .into_owned()
        );
        let explicit = work.join("explicit.txt");
        assert_eq!(
            resolve_output_path(&input_text, &explicit.to_string_lossy()),
            explicit.to_string_lossy()
        );
        let _ = fs::remove_dir_all(work);
    }
}
