use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::table_cast::py_splitlines;

const PREFIX: &str = "[EggNOGHelper]";
const COLUMNS: usize = 21;

#[derive(Clone, Debug)]
pub(crate) struct EggnogHelperStats {
    pub(crate) files: Vec<(String, String)>,
    pub(crate) records: usize,
    pub(crate) skipped: usize,
}

struct HelperWriters {
    description: BufWriter<File>,
    go: BufWriter<File>,
    ec: BufWriter<File>,
    knum: BufWriter<File>,
    pathway: BufWriter<File>,
    pfam: BufWriter<File>,
}

fn write_items(writer: &mut impl Write, query: &str, field: &str) -> Result<(), String> {
    if field == "-" {
        return Ok(());
    }
    for item in field.split(',') {
        writeln!(writer, "{query}\t{item}").map_err(|error| error.to_string())?;
    }
    Ok(())
}

pub(crate) fn eggnog_helper(
    annotation_path: &Path,
    out_dir: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<EggnogHelperStats, String> {
    if !annotation_path.is_file() {
        return Err(format!(
            "emapper annotation file not found: {}",
            annotation_path.display()
        ));
    }
    fs::create_dir_all(out_dir).map_err(|error| error.to_string())?;
    let name = annotation_path
        .file_name()
        .map(|value| value.to_string_lossy().into_owned())
        .unwrap_or_else(|| "emapper.annotations".to_string());
    let targets = [
        (
            "description",
            out_dir.join(format!("{name}.description.txt")),
        ),
        ("go", out_dir.join(format!("{name}.GO.txt"))),
        ("ec", out_dir.join(format!("{name}.KEGG_EC.txt"))),
        ("knum", out_dir.join(format!("{name}.KEGG_Knum.txt"))),
        ("pathway", out_dir.join(format!("{name}.KEGG_Pathway.txt"))),
        ("pfam", out_dir.join(format!("{name}.pfam.domain.txt"))),
    ];
    let mut writers = HelperWriters {
        description: BufWriter::new(
            File::create(&targets[0].1).map_err(|error| error.to_string())?,
        ),
        go: BufWriter::new(File::create(&targets[1].1).map_err(|error| error.to_string())?),
        ec: BufWriter::new(File::create(&targets[2].1).map_err(|error| error.to_string())?),
        knum: BufWriter::new(File::create(&targets[3].1).map_err(|error| error.to_string())?),
        pathway: BufWriter::new(File::create(&targets[4].1).map_err(|error| error.to_string())?),
        pfam: BufWriter::new(File::create(&targets[5].1).map_err(|error| error.to_string())?),
    };
    let bytes = fs::read(annotation_path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let mut records = 0usize;
    let mut skipped = 0usize;
    for line in py_splitlines(&text) {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < COLUMNS {
            skipped += 1;
            log(&format!(
                "[EggNOGHelper] Skip a line with {} columns (expected {COLUMNS}).",
                columns.len()
            ));
            continue;
        }
        let query = columns[0];
        let description = columns[7];
        let preferred = columns[8];
        if preferred == "-" {
            writeln!(writers.description, "{query}\t{description}")
                .map_err(|error| error.to_string())?;
        } else {
            writeln!(writers.description, "{query}\t{description}({preferred})")
                .map_err(|error| error.to_string())?;
        }
        write_items(&mut writers.go, query, columns[9])?;
        write_items(&mut writers.ec, query, columns[10])?;
        if columns[11] != "-" {
            for item in columns[11].split(',') {
                writeln!(writers.knum, "{query}\t{}", item.replacen("ko:", "", 1))
                    .map_err(|error| error.to_string())?;
            }
        }
        write_items(&mut writers.pathway, query, columns[12])?;
        write_items(&mut writers.pfam, query, columns[20])?;
        records += 1;
    }
    writers
        .description
        .flush()
        .map_err(|error| error.to_string())?;
    writers.go.flush().map_err(|error| error.to_string())?;
    writers.ec.flush().map_err(|error| error.to_string())?;
    writers.knum.flush().map_err(|error| error.to_string())?;
    writers.pathway.flush().map_err(|error| error.to_string())?;
    writers.pfam.flush().map_err(|error| error.to_string())?;
    log(&format!(
        "[EggNOGHelper] Wrote {records} record(s) to six tables in {}",
        out_dir.display()
    ));
    Ok(EggnogHelperStats {
        files: targets
            .iter()
            .map(|(key, path)| ((*key).to_string(), path.to_string_lossy().into_owned()))
            .collect(),
        records,
        skipped,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("eggNOG-mapper Helper page is missing widget #{name}"))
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

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let output_dir_entry = widget::<gtk::Entry>(builder, "output_dir_entry")?;
    let output_dir_btn = widget::<gtk::Button>(builder, "output_dir_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &input_btn,
        &input_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select emapper.annotations File",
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
        let annotation = input_entry.text().trim().to_string();
        if annotation.is_empty() || !Path::new(&annotation).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: set a valid emapper annotations file."),
            );
            return;
        }
        let mut out_dir = output_dir_entry.text().trim().to_string();
        if out_dir.is_empty() {
            out_dir = Path::new(&annotation)
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .map(|parent| parent.to_string_lossy().into_owned())
                .unwrap_or_else(|| ".".to_string());
        }
        append_log(&log_textview, &format!("{PREFIX} Starting -> {out_dir}"));

        let annotation_for_worker = annotation.clone();
        let out_for_worker = PathBuf::from(&out_dir);
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                eggnog_helper(
                    Path::new(&annotation_for_worker),
                    &out_for_worker,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(
                        &log_for_done,
                        &format!("{PREFIX} Done: {} record(s).", stats.records),
                    );
                    let mut lines = vec![
                        "# eggNOG-mapper Helper".to_string(),
                        format!("Records: {}", stats.records),
                        format!("Skipped rows: {}", stats.skipped),
                        String::new(),
                        "Output files:".to_string(),
                    ];
                    for (key, path) in &stats.files {
                        lines.push(format!("  {key}: {path}"));
                    }
                    set_result(&result_view, &(lines.join("\n") + "\n"));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# eggNOG-mapper Helper\n\nError:\n{error}\n"),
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
            "gntools-rs-eggnog-helper-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn fixture() -> String {
        let mut columns = vec!["-".to_string(); 21];
        columns[0] = "geneA".to_string();
        columns[7] = "description here".to_string();
        columns[8] = "Pref".to_string();
        columns[9] = "GO:0000001,GO:0000002".to_string();
        columns[10] = "1.1.1.1".to_string();
        columns[11] = "ko:K00001,ko:K00002".to_string();
        columns[12] = "map00010,map00020".to_string();
        columns[20] = "PF00001,PF00002".to_string();
        columns.join("\t")
    }

    #[test]
    fn writes_six_helper_tables_in_python_order() {
        let work = temp_dir("run");
        let input = work.join("test.emapper.annotations");
        fs::write(&input, format!("{}\n", fixture())).unwrap();
        let mut logs = Vec::new();
        let stats =
            eggnog_helper(&input, &work, &mut |message| logs.push(message.to_string())).unwrap();
        assert_eq!(stats.records, 1);
        assert_eq!(stats.skipped, 0);
        assert_eq!(stats.files.len(), 6);
        let map: std::collections::HashMap<_, _> = stats.files.into_iter().collect();
        assert_eq!(
            fs::read_to_string(&map["description"]).unwrap(),
            "geneA\tdescription here(Pref)\n"
        );
        assert_eq!(
            fs::read_to_string(&map["go"]).unwrap(),
            "geneA\tGO:0000001\ngeneA\tGO:0000002\n"
        );
        assert_eq!(fs::read_to_string(&map["ec"]).unwrap(), "geneA\t1.1.1.1\n");
        assert_eq!(
            fs::read_to_string(&map["knum"]).unwrap(),
            "geneA\tK00001\ngeneA\tK00002\n"
        );
        assert_eq!(
            fs::read_to_string(&map["pathway"]).unwrap(),
            "geneA\tmap00010\ngeneA\tmap00020\n"
        );
        assert_eq!(
            fs::read_to_string(&map["pfam"]).unwrap(),
            "geneA\tPF00001\ngeneA\tPF00002\n"
        );
        assert!(
            logs.iter()
                .any(|line| line.contains("[EggNOGHelper] Wrote 1 record(s) to six tables"))
        );
        let _ = fs::remove_dir_all(work);
    }
}
