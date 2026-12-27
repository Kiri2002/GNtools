use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::go_common::{
    GoAnnotations, GoDatabase, format_go_num, java_int_order, java_string_order,
};

const PREFIX: &str = "[TermParse]";

#[derive(Clone, Debug)]
pub(crate) struct TermParseStats {
    pub(crate) gene2go_path: PathBuf,
    pub(crate) go2gene_path: PathBuf,
    pub(crate) gene_rows: usize,
    pub(crate) go_rows: usize,
    pub(crate) genes: usize,
    pub(crate) terms: usize,
}

fn term_text<'a>(
    database: &'a GoDatabase,
    go_num: u32,
    log: &mut dyn FnMut(&str),
) -> Option<(&'a str, &'a str)> {
    match database.get(go_num) {
        Some(term) => Some((term.namespace.as_str(), term.name.as_str())),
        None => {
            log(&format!(
                "[TermParse] Skip GO:{go_num:07}: not present in the OBO file."
            ));
            None
        }
    }
}

pub(crate) fn parse_go_terms(
    obo_path: &Path,
    query2go_path: &Path,
    out_dir: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<TermParseStats, String> {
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
    fs::create_dir_all(out_dir).map_err(|error| error.to_string())?;

    log("[TermParse] Parsing GO obo database file ...");
    let database = GoDatabase::parse_obo(obo_path)?;
    let mut annotations = GoAnnotations::new();
    log("[TermParse] Parsing query2GO background file ...");
    annotations.read_gene2go(query2go_path, log)?;
    log("[TermParse] Propagating annotations to ancestors ...");
    annotations.parse_all_go(&database, None, log);

    let basename = query2go_path
        .file_name()
        .map(|value| value.to_string_lossy().into_owned())
        .unwrap_or_else(|| "query2GO".to_string());
    let gene2go_path = out_dir.join(format!("{basename}.Parsed.Gene2Go.xls"));
    let go2gene_path = out_dir.join(format!("{basename}.Parsed.Go2Gene.xls"));

    let mut gene_rows = 0usize;
    {
        let file = File::create(&gene2go_path).map_err(|error| error.to_string())?;
        let mut writer = BufWriter::new(file);
        writeln!(writer, "GeneId\tGoId\tGoNameSpace\tGoName").map_err(|error| error.to_string())?;
        for gene_id in java_string_order(annotations.parsed_gene2go.keys()) {
            let Some(go_set) = annotations.parsed_gene2go.get(&gene_id) else {
                continue;
            };
            for go_num in java_int_order(go_set.keys()) {
                let Some((namespace, name)) = term_text(&database, go_num, log) else {
                    continue;
                };
                writeln!(
                    writer,
                    "{gene_id}\t{}\t{namespace}\t{name}\t",
                    format_go_num(go_num)
                )
                .map_err(|error| error.to_string())?;
                gene_rows += 1;
            }
        }
        writer.flush().map_err(|error| error.to_string())?;
    }

    let mut go_rows = 0usize;
    {
        let file = File::create(&go2gene_path).map_err(|error| error.to_string())?;
        let mut writer = BufWriter::new(file);
        writeln!(writer, "GoId\tGoNameSpace\tGoName\tGeneId").map_err(|error| error.to_string())?;
        for go_num in java_int_order(annotations.parsed_go2genes.keys()) {
            let Some((namespace, name)) = term_text(&database, go_num, log) else {
                continue;
            };
            let go_id = format_go_num(go_num);
            let Some(genes) = annotations.parsed_go2genes.get(&go_num) else {
                continue;
            };
            for gene_id in java_string_order(genes.keys()) {
                writeln!(writer, "{go_id}\t{namespace}\t{name}\t{gene_id}")
                    .map_err(|error| error.to_string())?;
                go_rows += 1;
            }
        }
        writer.flush().map_err(|error| error.to_string())?;
    }

    log(&format!(
        "[TermParse] Wrote {gene_rows} gene-to-GO rows and {go_rows} GO-to-gene rows."
    ));

    Ok(TermParseStats {
        gene2go_path,
        go2gene_path,
        gene_rows,
        go_rows,
        genes: annotations.parsed_gene2go.len(),
        terms: annotations.parsed_go2genes.len(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GO Term Parse page is missing widget #{name}"))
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

fn preview_file(path: &Path, limit: usize) -> String {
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
        } else if !Path::new(&out_dir).is_dir() {
            out_dir = Path::new(&out_dir)
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .map(|parent| parent.to_string_lossy().into_owned())
                .unwrap_or_else(|| ".".to_string());
        }
        append_log(&log_textview, &format!("{PREFIX} Starting -> {out_dir}"));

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
                parse_go_terms(
                    Path::new(&obo_for_worker),
                    Path::new(&query_for_worker),
                    &out_for_worker,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(
                        &log_for_done,
                        &format!(
                            "{PREFIX} Done: {} genes, {} terms.",
                            stats.genes, stats.terms
                        ),
                    );
                    let preview = preview_file(&stats.gene2go_path, 100_000);
                    set_result(
                        &result_view,
                        &format!(
                            "# GO Term Parse\nGenes: {}\nTerms: {}\nGene-to-GO rows: {}\nGO-to-gene rows: {}\nGene-to-GO table: {}\nGO-to-gene table: {}\n\n{preview}",
                            stats.genes,
                            stats.terms,
                            stats.gene_rows,
                            stats.go_rows,
                            stats.gene2go_path.display(),
                            stats.go2gene_path.display()
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# GO Term Parse\n\nError:\n{error}\n"),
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
            "gntools-rs-go-term-parse-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn writes_gene_and_go_tables_with_python_order_and_trailing_tab() {
        let work = temp_dir("run");
        let (obo, query) = super::super::go_common::tests::write_fixtures(&work);
        let mut logs = Vec::new();
        let stats = parse_go_terms(&obo, &query, &work, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.genes, 3);
        assert_eq!(stats.terms, 4);
        assert_eq!(stats.gene_rows, 10);
        assert_eq!(stats.go_rows, 10);
        let gene_text = fs::read_to_string(&stats.gene2go_path).unwrap();
        assert_eq!(
            gene_text,
            "GeneId\tGoId\tGoNameSpace\tGoName\n\
             A\tGO:0000001\tbiological_process\tgene one\t\n\
             A\tGO:0000002\tbiological_process\tgene two\t\n\
             A\tGO:0008150\tbiological_process\tbiological_process\t\n\
             B\tGO:0000001\tbiological_process\tgene one\t\n\
             B\tGO:0000002\tbiological_process\tgene two\t\n\
             B\tGO:0008150\tbiological_process\tbiological_process\t\n\
             C\tGO:0000001\tbiological_process\tgene one\t\n\
             C\tGO:0000002\tbiological_process\tgene two\t\n\
             C\tGO:0000003\tbiological_process\tobsolete one\t\n\
             C\tGO:0008150\tbiological_process\tbiological_process\t\n"
        );
        let go_text = fs::read_to_string(&stats.go2gene_path).unwrap();
        assert_eq!(
            go_text,
            "GoId\tGoNameSpace\tGoName\tGeneId\n\
             GO:0000001\tbiological_process\tgene one\tA\n\
             GO:0000001\tbiological_process\tgene one\tB\n\
             GO:0000001\tbiological_process\tgene one\tC\n\
             GO:0000002\tbiological_process\tgene two\tA\n\
             GO:0000002\tbiological_process\tgene two\tB\n\
             GO:0000002\tbiological_process\tgene two\tC\n\
             GO:0000003\tbiological_process\tobsolete one\tC\n\
             GO:0008150\tbiological_process\tbiological_process\tA\n\
             GO:0008150\tbiological_process\tbiological_process\tB\n\
             GO:0008150\tbiological_process\tbiological_process\tC\n"
        );
        assert!(logs.iter().any(|line| {
            line.contains("[TermParse] Wrote 10 gene-to-GO rows and 10 GO-to-gene rows.")
        }));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn rejects_missing_inputs() {
        let work = temp_dir("missing");
        let mut log = |_: &str| {};
        let error = parse_go_terms(
            &work.join("missing.obo"),
            &work.join("missing.tsv"),
            &work,
            &mut log,
        )
        .unwrap_err();
        assert!(error.contains("go-basic.obo file not found"));
        let _ = fs::remove_dir_all(work);
    }
}
