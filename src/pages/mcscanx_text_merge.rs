use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::chromosome_common::read_text;
use super::gxf_gene_pos::extract_gene_position;
use super::python_numeric::parse_python_int_i64;
use super::python_stem::python_dirname;
use super::synteny_common::read_file_list;

const PREFIX: &str = "[MCScanXMerge]";
const MERGE_MODES: [&str; 3] = ["PlainText", "GtfGff2SimGxf", "Collinear"];
const DEFAULT_OUTPUT_NAME: &str = "MergedMCScanX.txt";

static TEMP_COUNTER: AtomicU64 = AtomicU64::new(0);

#[derive(Debug, Clone)]
pub(crate) struct McscanxMergeStats {
    pub(crate) out_path: String,
    pub(crate) files: usize,
    pub(crate) mode: String,
}

#[derive(Default)]
struct TemporaryFiles {
    paths: Vec<PathBuf>,
}

impl Drop for TemporaryFiles {
    fn drop(&mut self) {
        for path in &self.paths {
            let _ = fs::remove_file(path);
        }
    }
}

fn temporary_position_path(index: usize) -> PathBuf {
    let id = TEMP_COUNTER.fetch_add(1, Ordering::Relaxed);
    std::env::temp_dir().join(format!(
        "gntools-mcscanx-{}-{}-{}.pos",
        std::process::id(),
        id,
        index
    ))
}

fn resolve_output_path(files: &[String], output_text: &str) -> String {
    let value = output_text.trim();
    if value.is_empty() || Path::new(value).is_dir() {
        let directory = if !value.is_empty() {
            value.to_string()
        } else {
            let directory = files
                .first()
                .map(|path| python_dirname(path))
                .unwrap_or_default();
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

pub(crate) fn merge_plain_text(
    files: &[String],
    out_path: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<(), String> {
    for path in files {
        if !Path::new(path).is_file() {
            return Err(format!("Input file not found: {path}"));
        }
    }
    let handle = File::create(out_path).map_err(|error| error.to_string())?;
    let mut writer = BufWriter::new(handle);
    for path in files {
        let content = read_text(Path::new(path))?;
        for line in content.split('\n') {
            if line.starts_with("^#") || line.chars().all(char::is_whitespace) {
                continue;
            }
            writer
                .write_all(line.as_bytes())
                .map_err(|error| error.to_string())?;
            writer.write_all(b"\n").map_err(|error| error.to_string())?;
        }
    }
    writer.flush().map_err(|error| error.to_string())?;
    log(&format!(
        "{PREFIX} Merged {} file(s) as plain text",
        files.len()
    ));
    log(&format!("{PREFIX} Wrote {}", out_path.display()));
    Ok(())
}

pub(crate) fn merge_gxf(
    files: &[String],
    out_path: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<(), String> {
    let mut temporary = TemporaryFiles::default();
    for (index, path) in files.iter().enumerate() {
        if !Path::new(path).is_file() {
            return Err(format!("Input GXF not found: {path}"));
        }
        let temp_path = temporary_position_path(index);
        temporary.paths.push(temp_path.clone());
        extract_gene_position(Path::new(path), "cds", Some(&temp_path), None, 1)?;
    }
    let temp_files: Vec<String> = temporary
        .paths
        .iter()
        .map(|path| path.to_string_lossy().into_owned())
        .collect();
    merge_plain_text(&temp_files, out_path, log)
}

pub(crate) fn merge_collinear(
    files: &[String],
    out_path: &Path,
    min_block_size: i64,
    log: &mut dyn FnMut(&str),
) -> Result<(), String> {
    let mut blocks: BTreeMap<i64, Vec<(String, String)>> = BTreeMap::new();
    for path in files {
        if !Path::new(path).is_file() {
            return Err(format!("Collinear file not found: {path}"));
        }
        let content = read_text(Path::new(path))?;
        for line in content.split('\n') {
            if line.starts_with('#') {
                continue;
            }
            let columns: Vec<&str> = line.trim_start().split('\t').collect();
            if columns.len() < 3 {
                continue;
            }
            let Some(block) = columns[0].split('-').next().and_then(parse_python_int_i64) else {
                continue;
            };
            blocks
                .entry(block)
                .or_default()
                .push((columns[1].to_string(), columns[2].to_string()));
        }
    }
    let handle = File::create(out_path).map_err(|error| error.to_string())?;
    let mut writer = BufWriter::new(handle);
    let mut kept_blocks = 0usize;
    let mut written = 0usize;
    for pairs in blocks.values() {
        if (pairs.len() as i64) < min_block_size {
            continue;
        }
        kept_blocks += 1;
        for (first, second) in pairs {
            writeln!(writer, "{first}\t{second}").map_err(|error| error.to_string())?;
            written += 1;
        }
    }
    writer.flush().map_err(|error| error.to_string())?;
    log(&format!(
        "{PREFIX} Kept {kept_blocks} block(s), {written} pair(s)"
    ));
    log(&format!("{PREFIX} Wrote {}", out_path.display()));
    Ok(())
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Text Merge for MCScanX page is missing widget #{name}"))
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
    let list_entry = widget::<gtk::Entry>(builder, "list_entry")?;
    let list_btn = widget::<gtk::Button>(builder, "list_btn")?;
    let files_textview = widget::<gtk::TextView>(builder, "files_textview")?;
    let mode_combo = widget::<gtk::ComboBoxText>(builder, "mode_combo")?;
    let block_spin = widget::<gtk::SpinButton>(builder, "block_spin")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &list_btn,
        &list_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select File List",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Merged File",
    );
    for entry in [&list_entry, &output_entry] {
        bind_drop_target(entry);
    }
    for mode in MERGE_MODES {
        mode_combo.append_text(mode);
    }
    mode_combo.set_active(Some(0));

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let list_path = list_entry.text().trim().to_string();
        if !list_path.is_empty() && !Path::new(&list_path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: file list not found."),
            );
            return;
        }
        let text = {
            let buffer = files_textview.buffer();
            buffer
                .text(&buffer.start_iter(), &buffer.end_iter(), true)
                .to_string()
        };
        let files = match read_file_list(&list_path, if list_path.is_empty() { &text } else { "" })
        {
            Ok(files) => files,
            Err(error) => {
                append_log(&log_textview, &format!("{PREFIX} Error: {error}"));
                return;
            }
        };
        if files.is_empty() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: provide a file list or paste paths."),
            );
            return;
        }
        let output = resolve_output_path(&files, &output_entry.text());
        let mode = mode_combo
            .active_text()
            .map(|value| value.to_string())
            .unwrap_or_else(|| "PlainText".to_string());
        let min_block_size = block_spin.value().trunc() as i64;
        append_log(
            &log_textview,
            &format!("{PREFIX} Merging {} file(s) ({mode}) ...", files.len()),
        );

        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        let files_for_work = files;
        let output_for_work = output;
        let mode_for_work = mode;
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                let result = match mode_for_work.as_str() {
                    "GtfGff2SimGxf" => {
                        merge_gxf(&files_for_work, Path::new(&output_for_work), &mut emit)
                    }
                    "Collinear" => merge_collinear(
                        &files_for_work,
                        Path::new(&output_for_work),
                        min_block_size,
                        &mut emit,
                    ),
                    _ => merge_plain_text(&files_for_work, Path::new(&output_for_work), &mut emit),
                };
                result.map(|()| McscanxMergeStats {
                    out_path: output_for_work.clone(),
                    files: files_for_work.len(),
                    mode: mode_for_work.clone(),
                })
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<McscanxMergeStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Text Merge for MCScanX\nFiles: {}\nMode: {}\nOutput: {}\n",
                            stats.files, stats.mode, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Text Merge for MCScanX\n\nError:\n{error}\n"),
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
            "gntools-rs-mcscanx-merge-{}-{}-{}",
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
    fn merges_plain_text_and_skips_caret_comments_and_blank_lines() {
        let work = temp_dir("plain");
        let first = work.join("first.txt");
        let second = work.join("second.txt");
        let output = work.join("merged.txt");
        fs::write(
            &first,
            "# keep this\n^# literal caret comment\n\n   \nrow1\r\nrow2\n",
        )
        .unwrap();
        fs::write(&second, "^#drop\nrow3\n").unwrap();
        let files = vec![
            first.to_string_lossy().into_owned(),
            second.to_string_lossy().into_owned(),
        ];
        let logs = collect_logs(|log| merge_plain_text(&files, &output, log).unwrap());
        assert_eq!(
            fs::read_to_string(&output).unwrap(),
            "# keep this\nrow1\nrow2\nrow3\n"
        );
        assert_eq!(
            logs,
            vec![
                "[MCScanXMerge] Merged 2 file(s) as plain text".to_string(),
                format!("[MCScanXMerge] Wrote {}", output.display()),
            ]
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn merges_gxf_through_gene_position_extraction() {
        let work = temp_dir("gxf");
        let input = work.join("annotation.gff3");
        let output = work.join("merged.txt");
        fs::write(
            &input,
            concat!(
                "##gff-version 3\n",
                "chr1\tsrc\tmRNA\t10\t90\t.\t+\t.\tID=t1;Parent=g1\n",
                "chr1\tsrc\tCDS\t10\t90\t.\t+\t0\tID=c1;Parent=t1\n",
            ),
        )
        .unwrap();
        let files = vec![input.to_string_lossy().into_owned()];
        let logs = collect_logs(|log| merge_gxf(&files, &output, log).unwrap());
        assert_eq!(
            fs::read_to_string(&output).unwrap(),
            "chr1\tt1\t10\t90\t+\tID\tt1\tParent\tg1\n"
        );
        assert_eq!(
            logs,
            vec![
                "[MCScanXMerge] Merged 1 file(s) as plain text".to_string(),
                format!("[MCScanXMerge] Wrote {}", output.display()),
            ]
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn merges_collinear_blocks_in_sorted_order_and_filters_by_size() {
        let work = temp_dir("collinear");
        let first = work.join("first.txt");
        let second = work.join("second.txt");
        let output = work.join("pairs.txt");
        fs::write(
            &first,
            concat!(
                "# comment\n",
                "2-0\tg5\tg6\n",
                " 1-0\tg1\tg2\n",
                "1-1\tg3\tg4\n",
                "bad\tx\ty\n",
                "1-2\tonlyone\n",
            ),
        )
        .unwrap();
        fs::write(
            &second,
            concat!(
                "0-0\tg0\tgA\n",
                "0-1\tgB\tgC\n",
                "0-2\tgD\tgE\n",
                "1-2\tg9\tg10\n",
            ),
        )
        .unwrap();
        let files = vec![
            first.to_string_lossy().into_owned(),
            second.to_string_lossy().into_owned(),
        ];
        let logs = collect_logs(|log| merge_collinear(&files, &output, 3, log).unwrap());
        assert_eq!(
            fs::read_to_string(&output).unwrap(),
            concat!(
                "g0\tgA\n",
                "gB\tgC\n",
                "gD\tgE\n",
                "g1\tg2\n",
                "g3\tg4\n",
                "g9\tg10\n",
            )
        );
        assert_eq!(
            logs,
            vec![
                "[MCScanXMerge] Kept 2 block(s), 6 pair(s)".to_string(),
                format!("[MCScanXMerge] Wrote {}", output.display()),
            ]
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn reports_missing_merge_inputs_and_resolves_default_outputs() {
        let work = temp_dir("errors");
        let output = work.join("out.txt");
        let missing = work.join("missing.txt");
        let missing_text = missing.to_string_lossy().into_owned();
        let mut log = |_message: &str| {};
        assert_eq!(
            merge_plain_text(&[missing_text.clone()], &output, &mut log).unwrap_err(),
            format!("Input file not found: {}", missing.display())
        );
        assert_eq!(
            merge_gxf(&[missing_text.clone()], &output, &mut log).unwrap_err(),
            format!("Input GXF not found: {}", missing.display())
        );
        assert_eq!(
            merge_collinear(&[missing_text], &output, 5, &mut log).unwrap_err(),
            format!("Collinear file not found: {}", missing.display())
        );

        let input = work.join("input.txt");
        let files = vec![input.to_string_lossy().into_owned()];
        assert_eq!(
            resolve_output_path(&files, ""),
            work.join(DEFAULT_OUTPUT_NAME)
                .to_string_lossy()
                .into_owned()
        );
        assert_eq!(
            resolve_output_path(&files, &work.to_string_lossy()),
            work.join(DEFAULT_OUTPUT_NAME)
                .to_string_lossy()
                .into_owned()
        );
        let explicit = work.join("explicit.txt");
        assert_eq!(
            resolve_output_path(&files, &explicit.to_string_lossy()),
            explicit.to_string_lossy()
        );
        let _ = fs::remove_dir_all(work);
    }
}
