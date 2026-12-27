use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::gio;
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::go_charts::render_level_compare_chart;
use super::go_common::{GoAnnotations, GoCompareRow, GoDatabase, format_go_num};

const PREFIX: &str = "[LevelCompare]";

#[derive(Clone, Debug)]
pub(crate) struct LevelCompareStats {
    pub(crate) table_path: String,
    pub(crate) chart_path: String,
    pub(crate) rows: usize,
    pub(crate) files: usize,
    pub(crate) level: i64,
}

pub(crate) fn go_level_compare(
    obo_path: &Path,
    query2go_paths: &[String],
    labels: &[String],
    out_dir: &Path,
    level: i64,
    width: u32,
    height: u32,
    log: &mut dyn FnMut(&str),
) -> Result<LevelCompareStats, String> {
    if !obo_path.is_file() {
        return Err(format!(
            "go-basic.obo file not found: {}",
            obo_path.display()
        ));
    }
    let paths: Vec<String> = query2go_paths
        .iter()
        .map(|path| path.trim())
        .filter(|path| !path.is_empty())
        .map(str::to_string)
        .collect();
    let labels: Vec<String> = labels
        .iter()
        .map(|label| label.trim())
        .filter(|label| !label.is_empty())
        .map(str::to_string)
        .collect();
    if paths.is_empty() {
        return Err("At least one query2GO file is required.".to_string());
    }
    for path in &paths {
        if !Path::new(path).is_file() {
            return Err(format!("query2GO file not found: {path}"));
        }
    }
    if labels.len() != paths.len() {
        return Err(format!(
            "The number of labels ({}) must match the number of query2GO files ({}).",
            labels.len(),
            paths.len()
        ));
    }
    if level < 1 {
        return Err("The GO level must be at least 1.".to_string());
    }
    fs::create_dir_all(out_dir).map_err(|error| error.to_string())?;

    log("[LevelCompare] Parsing GO obo database file ...");
    let mut database = GoDatabase::parse_obo(obo_path)?;
    let mut combined: Vec<GoCompareRow> = Vec::new();
    for (path, label) in paths.iter().zip(labels.iter()) {
        let mut annotations = GoAnnotations::new();
        annotations.read_gene2go(Path::new(path), log)?;
        annotations.parse_all_go(&database, None, log);
        let annotated = annotations.parsed_gene2go.len();
        for go_num in annotations.parsed_go2genes.keys().to_vec() {
            if i64::from(database.get_level(go_num)?) != level {
                continue;
            }
            let Some(term) = database.get(go_num) else {
                continue;
            };
            let counts = annotations
                .parsed_go2genes
                .get(&go_num)
                .map(|genes| genes.len())
                .unwrap_or(0);
            let percent = if annotated > 0 {
                counts as f64 / annotated as f64 * 100.0
            } else {
                0.0
            };
            combined.push(GoCompareRow {
                namespace: term.namespace.clone(),
                counts,
                label: label.clone(),
                name: term.name.clone(),
                percent,
                annotated,
                go_num,
            });
        }
    }
    combined.sort_by(|left, right| {
        left.namespace
            .cmp(&right.namespace)
            .then_with(|| left.counts.cmp(&right.counts))
            .then_with(|| left.label.cmp(&right.label))
    });

    let table_path = out_dir.join(format!("GOcompare.at.Level.{level}.xls"));
    {
        let file = File::create(&table_path).map_err(|error| error.to_string())?;
        let mut writer = BufWriter::new(file);
        writeln!(
            writer,
            "GOid\tDescription\tClass\tCounts\tSpecies\tAnnotatedGeneCounts"
        )
        .map_err(|error| error.to_string())?;
        for row in &combined {
            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}\t{}",
                format_go_num(row.go_num),
                row.name,
                row.namespace,
                row.counts,
                row.label,
                row.annotated
            )
            .map_err(|error| error.to_string())?;
        }
        writer.flush().map_err(|error| error.to_string())?;
    }
    log(&format!(
        "[LevelCompare] Combined table: {} ({} rows)",
        table_path.display(),
        combined.len()
    ));

    let chart_path = out_dir.join(format!("GOcompare.at.Level.{level}.png"));
    render_level_compare_chart(&combined, level, &chart_path, width, height)?;
    log(&format!(
        "[LevelCompare] Chart written: {}",
        chart_path.display()
    ));

    Ok(LevelCompareStats {
        table_path: table_path.to_string_lossy().into_owned(),
        chart_path: chart_path.to_string_lossy().into_owned(),
        rows: combined.len(),
        files: paths.len(),
        level,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GO Level Compare page is missing widget #{name}"))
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

fn read_text(view: &gtk::TextView) -> String {
    let buffer = view.buffer();
    buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string()
}

fn append_line(view: &gtk::TextView, line: &str) {
    let buffer = view.buffer();
    let mut existing = read_text(view);
    while existing.ends_with('\n') {
        existing.pop();
    }
    let text = if existing.is_empty() {
        line.to_string()
    } else {
        format!("{existing}\n{line}")
    };
    buffer.set_text(text.trim());
}

fn preview_file(path: &str, limit: usize) -> String {
    match fs::read(path) {
        Ok(bytes) => String::from_utf8_lossy(&bytes)
            .chars()
            .take(limit)
            .collect(),
        Err(_) => String::new(),
    }
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let obo_entry = widget::<gtk::Entry>(builder, "obo_entry")?;
    let obo_btn = widget::<gtk::Button>(builder, "obo_btn")?;
    let files_view = widget::<gtk::TextView>(builder, "files_textview")?;
    let add_file_btn = widget::<gtk::Button>(builder, "add_file_btn")?;
    let load_files_btn = widget::<gtk::Button>(builder, "load_files_btn")?;
    let labels_view = widget::<gtk::TextView>(builder, "labels_textview")?;
    let output_dir_entry = widget::<gtk::Entry>(builder, "output_dir_entry")?;
    let output_dir_btn = widget::<gtk::Button>(builder, "output_dir_btn")?;
    let level_spin = widget::<gtk::SpinButton>(builder, "level_spin")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &obo_btn,
        &obo_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select go-basic.obo File",
    );
    super::file_chooser::bind_entry_chooser(
        &output_dir_btn,
        &output_dir_entry,
        window,
        super::file_chooser::ChooserMode::Folder,
        "Select Output Directory",
    );

    {
        let files_view = files_view.clone();
        let window = window.clone();
        add_file_btn.connect_clicked(move |_| {
            let dialog = super::file_chooser::create_dialog("Add query2GO File");
            let files_view = files_view.clone();
            dialog.open(Some(&window), None::<&gio::Cancellable>, move |result| {
                let Ok(file) = result else {
                    return;
                };
                if let Some(path) = file.path() {
                    append_line(&files_view, &path.to_string_lossy());
                }
            });
        });
    }
    {
        let files_view = files_view.clone();
        let log_view = log_textview.clone();
        let window = window.clone();
        load_files_btn.connect_clicked(move |_| {
            let dialog = super::file_chooser::create_dialog("Load query2GO File List");
            let files_view = files_view.clone();
            let log_view = log_view.clone();
            dialog.open(Some(&window), None::<&gio::Cancellable>, move |result| {
                let Ok(file) = result else {
                    return;
                };
                let Some(path) = file.path() else {
                    return;
                };
                match fs::read(&path) {
                    Ok(bytes) => {
                        let text = String::from_utf8_lossy(&bytes);
                        files_view.buffer().set_text(text.trim());
                    }
                    Err(error) => {
                        append_log(&log_view, &format!("{PREFIX} Error: {error}"));
                    }
                }
            });
        });
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let obo_path = obo_entry.text().trim().to_string();
        if obo_path.is_empty() || !Path::new(&obo_path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: set a valid go-basic.obo."),
            );
            return;
        }
        let files_text = read_text(&files_view);
        let paths: Vec<String> = files_text
            .lines()
            .map(str::trim)
            .filter(|line| !line.is_empty())
            .map(str::to_string)
            .collect();
        if paths.is_empty() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: add query2GO files."),
            );
            return;
        }
        let labels_text = read_text(&labels_view);
        let labels: Vec<String> = labels_text
            .lines()
            .map(str::trim)
            .filter(|line| !line.is_empty())
            .map(str::to_string)
            .collect();
        if labels.len() != paths.len() {
            append_log(
                &log_textview,
                &format!(
                    "{PREFIX} Error: {} labels for {} files.",
                    labels.len(),
                    paths.len()
                ),
            );
            return;
        }
        let mut out_dir = output_dir_entry.text().trim().to_string();
        if out_dir.is_empty() {
            out_dir = Path::new(&paths[0])
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .map(|parent| parent.to_string_lossy().into_owned())
                .unwrap_or_else(|| ".".to_string());
        }
        append_log(&log_textview, &format!("{PREFIX} Starting -> {out_dir}"));
        let level = level_spin.value() as i64;

        let obo_for_worker = obo_path.clone();
        let paths_for_worker = paths.clone();
        let labels_for_worker = labels.clone();
        let out_for_worker = PathBuf::from(&out_dir);
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                go_level_compare(
                    Path::new(&obo_for_worker),
                    &paths_for_worker,
                    &labels_for_worker,
                    &out_for_worker,
                    level,
                    1200,
                    400,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(
                        &log_for_done,
                        &format!(
                            "{PREFIX} Done: {} files, {} rows.",
                            stats.files, stats.rows
                        ),
                    );
                    let preview = preview_file(&stats.table_path, 200_000);
                    set_result(
                        &result_view,
                        &format!(
                            "# GO Level Compare\nGO level: {}\nFiles: {}\nRows: {}\nTable: {}\nChart: {}\n\n{preview}",
                            stats.level,
                            stats.files,
                            stats.rows,
                            stats.table_path,
                            stats.chart_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# GO Level Compare\n\nError:\n{error}\n"),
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
            "gntools-rs-go-level-compare-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn png_dimensions(path: &Path) -> (u32, u32) {
        let bytes = fs::read(path).unwrap();
        assert!(bytes.starts_with(&[0x89, b'P', b'N', b'G', 0x0d, 0x0a, 0x1a, 0x0a]));
        (
            u32::from_be_bytes(bytes[16..20].try_into().unwrap()),
            u32::from_be_bytes(bytes[20..24].try_into().unwrap()),
        )
    }

    #[test]
    fn writes_combined_table_and_grouped_chart() {
        let work = temp_dir("run");
        let (obo, query) = super::super::go_common::tests::write_fixtures(&work);
        let second = work.join("second.tsv");
        fs::write(&second, "A\tGO:0000002\nB\tGO:0000002\n").unwrap();
        let mut logs = Vec::new();
        let stats = go_level_compare(
            &obo,
            &[
                query.to_string_lossy().into_owned(),
                second.to_string_lossy().into_owned(),
            ],
            &["First".to_string(), "Second".to_string()],
            &work,
            2,
            1200,
            400,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.files, 2);
        assert_eq!(stats.rows, 2);
        assert_eq!(
            fs::read_to_string(&stats.table_path).unwrap(),
            "GOid\tDescription\tClass\tCounts\tSpecies\tAnnotatedGeneCounts\n\
             GO:0000001\tgene one\tbiological_process\t2\tSecond\t2\n\
             GO:0000001\tgene one\tbiological_process\t3\tFirst\t3\n"
        );
        assert_eq!(png_dimensions(Path::new(&stats.chart_path)), (1200, 400));
        assert!(
            logs.iter()
                .any(|line| line.contains("[LevelCompare] Combined table:"))
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn validates_file_and_label_counts() {
        let work = temp_dir("validate");
        let (obo, query) = super::super::go_common::tests::write_fixtures(&work);
        let query_text = query.to_string_lossy().into_owned();
        let error = go_level_compare(
            &obo,
            &[query_text.clone()],
            &["First".to_string(), "Second".to_string()],
            &work,
            2,
            1200,
            400,
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(
            error,
            "The number of labels (2) must match the number of query2GO files (1)."
        );
        let error = go_level_compare(
            &obo,
            &[work.join("missing.tsv").to_string_lossy().into_owned()],
            &["First".to_string()],
            &work,
            2,
            1200,
            400,
            &mut |_| {},
        )
        .unwrap_err();
        assert!(error.starts_with("query2GO file not found:"));
        let _ = fs::remove_dir_all(work);
    }
}
