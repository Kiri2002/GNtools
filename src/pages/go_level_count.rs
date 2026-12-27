use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::go_charts::render_level_count_chart;
use super::go_common::{GoAnnotations, GoDatabase, GoLevelRow, format_go_num};

const PREFIX: &str = "[LevelCount]";

#[derive(Clone, Debug)]
pub(crate) struct LevelCountStats {
    pub(crate) out_path: String,
    pub(crate) chart_path: Option<String>,
    pub(crate) rows: usize,
    pub(crate) level: i64,
    pub(crate) terms: usize,
    pub(crate) genes: usize,
}

pub(crate) fn go_level_count(
    obo_path: &Path,
    query2go_path: &Path,
    out_dir: &Path,
    level: i64,
    make_chart: bool,
    width: u32,
    height: u32,
    log: &mut dyn FnMut(&str),
) -> Result<LevelCountStats, String> {
    if !obo_path.is_file() {
        return Err(format!(
            "go-basic.obo file not found: {}",
            obo_path.display()
        ));
    }
    if !query2go_path.is_file() {
        return Err(format!(
            "query2GO file not found: {}",
            query2go_path.display()
        ));
    }
    if level < 1 {
        return Err("The GO level must be at least 1.".to_string());
    }
    fs::create_dir_all(out_dir).map_err(|error| error.to_string())?;

    log("[LevelCount] Parsing GO obo database file ...");
    let mut database = GoDatabase::parse_obo(obo_path)?;
    log("[LevelCount] Parsing query2GO background file ...");
    let mut annotations = GoAnnotations::new();
    annotations.read_gene2go(query2go_path, log)?;
    annotations.parse_all_go(&database, None, log);

    let mut rows = Vec::new();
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
        rows.push(GoLevelRow {
            go_num,
            name: term.name.clone(),
            namespace: term.namespace.clone(),
            counts,
        });
    }
    rows.sort_by(|left, right| {
        left.namespace
            .cmp(&right.namespace)
            .then_with(|| left.name.cmp(&right.name))
    });

    let basename = query2go_path
        .file_name()
        .map(|value| value.to_string_lossy().into_owned())
        .unwrap_or_else(|| "query2GO".to_string());
    let out_path = out_dir.join(format!("{basename}.Level{level}.count.xls"));
    let total_go = annotations.parsed_go2genes.len();
    let total_genes = annotations.parsed_gene2go.len();
    {
        let file = File::create(&out_path).map_err(|error| error.to_string())?;
        let mut writer = BufWriter::new(file);
        writeln!(
            writer,
            "GOid\tDescription\tClass\tCounts\tTotalGOid\tTotalGeneAnnotated"
        )
        .map_err(|error| error.to_string())?;
        for row in &rows {
            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}\t{}",
                format_go_num(row.go_num),
                row.name,
                row.namespace,
                row.counts,
                total_go,
                total_genes
            )
            .map_err(|error| error.to_string())?;
        }
        writer.flush().map_err(|error| error.to_string())?;
    }
    log(&format!(
        "[LevelCount] Wrote {} GO terms at level {level} -> {}",
        rows.len(),
        out_path.display()
    ));

    let mut chart_path = None;
    if make_chart && !rows.is_empty() {
        let path = PathBuf::from(format!("{}.png", out_path.display()));
        render_level_count_chart(&rows, level, &path, width, height)?;
        log(&format!("[LevelCount] Chart written: {}", path.display()));
        chart_path = Some(path.to_string_lossy().into_owned());
    }

    Ok(LevelCountStats {
        out_path: out_path.to_string_lossy().into_owned(),
        chart_path,
        rows: rows.len(),
        level,
        terms: total_go,
        genes: total_genes,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GO Level Count page is missing widget #{name}"))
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
    let query2go_entry = widget::<gtk::Entry>(builder, "query2go_entry")?;
    let query2go_btn = widget::<gtk::Button>(builder, "query2go_btn")?;
    let output_dir_entry = widget::<gtk::Entry>(builder, "output_dir_entry")?;
    let output_dir_btn = widget::<gtk::Button>(builder, "output_dir_btn")?;
    let level_spin = widget::<gtk::SpinButton>(builder, "level_spin")?;
    let chart_check = widget::<gtk::CheckButton>(builder, "chart_check")?;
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
        &query2go_btn,
        &query2go_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select query2GO File",
    );
    super::file_chooser::bind_entry_chooser(
        &output_dir_btn,
        &output_dir_entry,
        window,
        super::file_chooser::ChooserMode::Folder,
        "Select Output Directory",
    );

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let obo_path = obo_entry.text().trim().to_string();
        if obo_path.is_empty() || !Path::new(&obo_path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: set a valid go-basic.obo file."),
            );
            return;
        }
        let query_path = query2go_entry.text().trim().to_string();
        if query_path.is_empty() || !Path::new(&query_path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: set a valid query2GO file."),
            );
            return;
        }
        let mut out_dir = output_dir_entry.text().trim().to_string();
        if out_dir.is_empty() {
            out_dir = Path::new(&query_path)
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .map(|parent| parent.to_string_lossy().into_owned())
                .unwrap_or_else(|| ".".to_string());
        }
        append_log(&log_textview, &format!("{PREFIX} Starting -> {out_dir}"));
        let level = level_spin.value() as i64;
        let make_chart = chart_check.is_active();

        let obo_for_worker = obo_path.clone();
        let query_for_worker = query_path.clone();
        let out_for_worker = PathBuf::from(&out_dir);
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                go_level_count(
                    Path::new(&obo_for_worker),
                    Path::new(&query_for_worker),
                    &out_for_worker,
                    level,
                    make_chart,
                    1400,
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
                            "{PREFIX} Done: {} terms at level {}.",
                            stats.rows, stats.level
                        ),
                    );
                    let preview = preview_file(&stats.out_path, 200_000);
                    let chart = stats
                        .chart_path
                        .as_deref()
                        .unwrap_or("(not generated)");
                    set_result(
                        &result_view,
                        &format!(
                            "# GO Level Count\nGO level: {}\nTerms at level: {}\nTotal terms: {}\nTotal annotated genes: {}\nTable: {}\nChart: {}\n\n{preview}",
                            stats.level,
                            stats.rows,
                            stats.terms,
                            stats.genes,
                            stats.out_path,
                            chart
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# GO Level Count\n\nError:\n{error}\n"),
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
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-go-level-count-{}-{}-{}",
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
    fn writes_level_two_and_three_tables() {
        let work = temp_dir("tables");
        let (obo, query) = super::super::go_common::tests::write_fixtures(&work);
        let mut logs = Vec::new();
        let stats = go_level_count(&obo, &query, &work, 2, false, 1400, 400, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.rows, 1);
        assert_eq!(stats.terms, 4);
        assert_eq!(stats.genes, 3);
        assert!(stats.chart_path.is_none());
        assert_eq!(
            fs::read_to_string(&stats.out_path).unwrap(),
            "GOid\tDescription\tClass\tCounts\tTotalGOid\tTotalGeneAnnotated\n\
             GO:0000001\tgene one\tbiological_process\t3\t4\t3\n"
        );

        let stats = go_level_count(&obo, &query, &work, 3, false, 1400, 400, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.rows, 1);
        assert_eq!(
            fs::read_to_string(&stats.out_path).unwrap(),
            "GOid\tDescription\tClass\tCounts\tTotalGOid\tTotalGeneAnnotated\n\
             GO:0000002\tgene two\tbiological_process\t3\t4\t3\n"
        );
        assert!(
            logs.iter()
                .any(|line| line.contains("[LevelCount] Wrote 1 GO terms at level 3"))
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn writes_log_scale_chart_and_validates_level() {
        let work = temp_dir("chart");
        let (obo, query) = super::super::go_common::tests::write_fixtures(&work);
        let stats = go_level_count(&obo, &query, &work, 3, true, 1400, 400, &mut |_| {}).unwrap();
        let chart = stats.chart_path.unwrap();
        assert!(chart.ends_with(".png"));
        assert_eq!(png_dimensions(Path::new(&chart)), (1400, 400));

        let error =
            go_level_count(&obo, &query, &work, 0, true, 1400, 400, &mut |_| {}).unwrap_err();
        assert_eq!(error, "The GO level must be at least 1.");
        let _ = fs::remove_dir_all(work);
    }
}
