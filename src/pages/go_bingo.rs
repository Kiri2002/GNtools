use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::table_cast::py_splitlines;

const PREFIX: &str = "[BiNGO]";
const HEADER: &str =
    "(species=Non-model)(type=All)(curator=TBtools-Feaure request from www.OmicShare.com-)\n";

#[derive(Clone, Debug)]
pub(crate) struct BingoStats {
    pub(crate) out_path: String,
    pub(crate) rows: usize,
    pub(crate) genes: usize,
    pub(crate) skipped: usize,
}

fn clean_go_text(text: &str) -> String {
    text.chars()
        .filter(|character| matches!(character, 'G' | 'O' | ':' | '0'..='9'))
        .collect()
}

pub(crate) fn format_go_annotation_for_bingo(
    query2go_path: &Path,
    out_path: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<BingoStats, String> {
    if !query2go_path.is_file() {
        return Err(format!(
            "query2GO file not found: {}",
            query2go_path.display()
        ));
    }
    let bytes = fs::read(query2go_path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let mut rows = 0usize;
    let mut genes = 0usize;
    let mut skipped = 0usize;
    let file = File::create(out_path).map_err(|error| error.to_string())?;
    let mut writer = BufWriter::new(file);
    writer
        .write_all(HEADER.as_bytes())
        .map_err(|error| error.to_string())?;
    for line in py_splitlines(&text) {
        let info: Vec<&str> = line.split('\t').collect();
        if info.len() < 2 || info[1].is_empty() {
            continue;
        }
        let gene_ids: Vec<&str> = info[0].split(',').collect();
        let go_ids: Vec<&str> = if info.len() > 2 {
            info[1..]
                .iter()
                .copied()
                .filter(|value| !value.is_empty())
                .collect()
        } else {
            info[1]
                .split(',')
                .filter(|value| !value.is_empty())
                .collect()
        };
        for gene_id in gene_ids {
            for go_id in &go_ids {
                let cleaned = clean_go_text(go_id);
                if cleaned.is_empty() {
                    log(&format!("[BiNGO] Malformed annotation line: {line}"));
                    skipped += 1;
                    continue;
                }
                let goid = if cleaned.starts_with("GO:") {
                    cleaned.split(':').nth(1).unwrap_or("").to_string()
                } else if cleaned.chars().count() == 7 {
                    cleaned
                } else if cleaned.chars().count() < 7 {
                    format!("{}{}", "0".repeat(7 - cleaned.chars().count()), cleaned)
                } else {
                    String::new()
                };
                if goid.is_empty() {
                    skipped += 1;
                }
                writeln!(writer, "{gene_id} = {goid}").map_err(|error| error.to_string())?;
                rows += 1;
            }
            genes += 1;
        }
    }
    writer.flush().map_err(|error| error.to_string())?;
    log(&format!(
        "[BiNGO] Wrote {rows} annotation row(s) for {genes} gene record(s) to {}",
        out_path.display()
    ));
    Ok(BingoStats {
        out_path: out_path.to_string_lossy().into_owned(),
        rows,
        genes,
        skipped,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("BiNGO page is missing widget #{name}"))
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

fn preview_file(path: &str, limit: usize) -> String {
    let Ok(bytes) = fs::read(path) else {
        return String::new();
    };
    String::from_utf8_lossy(&bytes)
        .chars()
        .take(limit)
        .collect()
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let query2go_entry = widget::<gtk::Entry>(builder, "query2go_entry")?;
    let query2go_btn = widget::<gtk::Button>(builder, "query2go_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &query2go_btn,
        &query2go_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select query2GO File",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save BiNGO Annotation File",
    );

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let query2go = query2go_entry.text().trim().to_string();
        if query2go.is_empty() || !Path::new(&query2go).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: set a valid query2GO file."),
            );
            return;
        }
        let mut output = output_entry.text().trim().to_string();
        if output.is_empty() || Path::new(&output).is_dir() {
            let directory = if output.is_empty() {
                Path::new(&query2go)
                    .parent()
                    .filter(|parent| !parent.as_os_str().is_empty())
                    .map(|parent| parent.to_string_lossy().into_owned())
                    .unwrap_or_else(|| ".".to_string())
            } else {
                output.clone()
            };
            output = Path::new(&directory)
                .join("GOanotationForBinGO.txt")
                .to_string_lossy()
                .into_owned();
        }
        append_log(&log_textview, &format!("{PREFIX} Starting -> {output}"));

        let query_for_worker = query2go.clone();
        let output_for_worker = PathBuf::from(&output);
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                format_go_annotation_for_bingo(
                    Path::new(&query_for_worker),
                    &output_for_worker,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(
                        &log_for_done,
                        &format!(
                            "{PREFIX} Done: {} rows, {} genes.",
                            stats.rows, stats.genes
                        ),
                    );
                    let preview = preview_file(&stats.out_path, 200_000);
                    set_result(
                        &result_view,
                        &format!(
                            "# Prepare GO Annotation for BiNGO in Cytoscape\nRows: {}\nGene records: {}\nSkipped entries: {}\nOutput: {}\n\n{preview}",
                            stats.rows, stats.genes, stats.skipped, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!(
                            "# Prepare GO Annotation for BiNGO\n\nError:\n{error}\n"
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
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-bingo-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn writes_bingo_rows_with_tbttools_quirks() {
        let work = temp_dir("run");
        let query = work.join("query2go.tsv");
        fs::write(
            &query,
            "A\tGO:0000001\nB\tGO:0000002,0000003\nC\t0000004\tGO:0000005\n",
        )
        .unwrap();
        let output = work.join("out.txt");
        let mut logs = Vec::new();
        let stats = format_go_annotation_for_bingo(&query, &output, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.rows, 5);
        assert_eq!(stats.genes, 3);
        assert_eq!(stats.skipped, 0);
        assert_eq!(
            fs::read_to_string(&output).unwrap(),
            format!("{HEADER}A = 0000001\nB = 0000002\nB = 0000003\nC = 0000004\nC = 0000005\n")
        );
        assert!(logs.iter().any(|line| line.contains(
            "[BiNGO] Wrote 5 annotation row(s) for 3 gene record(s)"
        )));
        let _ = fs::remove_dir_all(work);
    }
}
