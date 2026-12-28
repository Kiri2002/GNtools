use std::ffi::OsString;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use gtk::gio;
use gtk::prelude::*;
use losat::api::{Inputs, Program, Role, read_fasta, run_collect, run_makeblastdb, validate};

use super::RunState;
use super::blast_defaults::{RESULT_PREVIEW_LINES, head_lines, max_threads};
use super::blast_reciprocal::default_output_prefix;
use super::blast_xml;
use super::diamond::{self, OutputFormat};
use super::tau_calc::java_double_to_string;

const TOOL_LABEL: &str = "QuickProteinAnno";
const QUICK_ANNO_EVALUE: f64 = 0.001;

static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

#[derive(Debug, Clone)]
pub(crate) struct QuickProteinAnnoResult {
    pub out_table: String,
    pub rows: usize,
}

struct TempWorkspace {
    path: PathBuf,
}

impl TempWorkspace {
    fn new() -> Result<Self, String> {
        let mut last_error = None;
        for _ in 0..100 {
            let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
            let path = std::env::temp_dir().join(format!(
                "gntools-quick-anno-{}-{}",
                std::process::id(),
                id
            ));
            match fs::create_dir(&path) {
                Ok(()) => return Ok(Self { path }),
                Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {
                    last_error = Some(error);
                }
                Err(error) => return Err(error.to_string()),
            }
        }
        Err(last_error
            .map(|error| error.to_string())
            .unwrap_or_else(|| "could not create a temporary workspace".to_string()))
    }

    fn path(&self) -> &Path {
        &self.path
    }
}

impl Drop for TempWorkspace {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.path);
    }
}

struct BlastdbGuard {
    previous: Option<OsString>,
}

impl BlastdbGuard {
    fn new(path: &Path) -> Self {
        let previous = std::env::var_os("BLASTDB");
        unsafe {
            std::env::set_var("BLASTDB", path);
        }
        Self { previous }
    }
}

impl Drop for BlastdbGuard {
    fn drop(&mut self) {
        unsafe {
            match &self.previous {
                Some(value) => std::env::set_var("BLASTDB", value),
                None => std::env::remove_var("BLASTDB"),
            }
        }
    }
}

fn require_file<'a>(path: &'a Path, label: &str) -> Result<&'a Path, String> {
    if path.as_os_str().is_empty() {
        return Err(format!("{label} is required"));
    }
    if !path.is_file() {
        return Err(format!("{label} does not exist: {}", path.display()));
    }
    Ok(path)
}

fn append_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut value = path.as_os_str().to_os_string();
    value.push(suffix);
    PathBuf::from(value)
}

fn run_search(
    db_file: &Path,
    protein_fasta: &Path,
    out_xml: &Path,
    threads: usize,
    hits: usize,
    log: &mut dyn FnMut(&str),
) -> Result<(), String> {
    let workspace = TempWorkspace::new()?;
    let db_text = db_file.to_string_lossy().into_owned();
    let db_name = "quick_anno.TBtoolsDB";
    let db_path = workspace.path().join(db_name);
    let db_path_text = db_path.to_string_lossy().into_owned();
    let mut stdout = Vec::new();
    let mut stderr = Vec::new();
    run_makeblastdb(
        &[
            "-blastdb_version",
            "4",
            "-in",
            db_text.as_str(),
            "-input_type",
            "fasta",
            "-dbtype",
            "prot",
            "-out",
            db_path_text.as_str(),
            "-parse_seqids",
        ],
        &mut std::io::empty(),
        &mut stdout,
        &mut stderr,
    )
    .map_err(|error| error.to_string())?;
    let stdout_text = String::from_utf8_lossy(&stdout);
    let stderr_text = String::from_utf8_lossy(&stderr);
    for line in stdout_text.lines().chain(stderr_text.lines()) {
        if !line.trim().is_empty() {
            log(&format!("[BLAST] {line}"));
        }
    }

    let query_bytes = fs::read(protein_fasta).map_err(|error| error.to_string())?;
    let query = read_fasta(Program::Blastp, Role::Query, &query_bytes)
        .map_err(|error| error.to_string())?;
    let threads_text = threads.to_string();
    let hits_text = hits.to_string();
    let evalue = java_double_to_string(QUICK_ANNO_EVALUE);
    let search_args = [
        "-num_threads",
        threads_text.as_str(),
        "-evalue",
        evalue.as_str(),
        "-max_target_seqs",
        hits_text.as_str(),
    ];
    let search = validate(Program::Blastp, &search_args).map_err(|error| error.to_string())?;
    let _lock = super::blast_defaults::BLASTDB_LOCK
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    let _blastdb = BlastdbGuard::new(workspace.path());
    log(&format!(
        "[BLAST] blastp (in-process): query={} subject={}",
        protein_fasta.display(),
        db_file.display()
    ));
    let outcome = run_collect(&search, Inputs::database(&query, db_name), &["5"])
        .map_err(|error| error.to_string())?;
    let diagnostics = String::from_utf8_lossy(&outcome.diagnostics);
    for line in diagnostics.lines() {
        if !line.trim().is_empty() {
            log(&format!("[BLAST] {line}"));
        }
    }
    let report = outcome
        .reports
        .first()
        .ok_or_else(|| "LOSAT returned no XML report".to_string())?;
    fs::write(out_xml, &report.bytes).map_err(|error| error.to_string())
}

pub(crate) fn quick_protein_anno(
    db_file: &Path,
    protein_fasta: &Path,
    out_table: &str,
    threads: usize,
    hits: i64,
    log: &mut dyn FnMut(&str),
) -> Result<QuickProteinAnnoResult, String> {
    let diamond_program = diamond::find_program();
    quick_protein_anno_with_program(
        db_file,
        protein_fasta,
        out_table,
        threads,
        hits,
        diamond_program.as_deref(),
        log,
    )
}

#[allow(clippy::too_many_arguments)]
fn quick_protein_anno_with_program(
    db_file: &Path,
    protein_fasta: &Path,
    out_table: &str,
    threads: usize,
    hits: i64,
    diamond_program: Option<&Path>,
    log: &mut dyn FnMut(&str),
) -> Result<QuickProteinAnnoResult, String> {
    let db_file = require_file(db_file, "SwissProt database FASTA")?;
    let protein_fasta = require_file(protein_fasta, "protein FASTA")?;
    if out_table.is_empty() {
        return Err("out_table is required".to_string());
    }
    if Path::new(out_table).is_dir() {
        return Err(format!("out_table is a directory: {out_table}"));
    }
    let absolute_out = std::path::absolute(out_table).map_err(|error| error.to_string())?;
    let parent = absolute_out
        .parent()
        .ok_or_else(|| "Output directory does not exist".to_string())?;
    if !parent.is_dir() {
        return Err(format!(
            "Output directory does not exist: {}",
            parent.display()
        ));
    }
    if threads == 0 {
        return Err("threads must be greater than 0".to_string());
    }
    if hits <= 0 {
        return Err("hits must be greater than 0".to_string());
    }
    let xml_path = append_suffix(&absolute_out, ".xml");
    log(&format!(
        "[{TOOL_LABEL}] Aligning {} against {}",
        protein_fasta.display(),
        db_file.display()
    ));
    if let Some(program) = diamond_program {
        log(&format!(
            "[{TOOL_LABEL}] Using DIAMOND: {}",
            program.display()
        ));
        let evalue = java_double_to_string(QUICK_ANNO_EVALUE);
        diamond::blastp(
            program,
            protein_fasta,
            db_file,
            &xml_path,
            threads,
            hits as usize,
            &evalue,
            OutputFormat::Xml,
            log,
        )?;
    } else {
        log(&format!(
            "[{TOOL_LABEL}] DIAMOND executable not found; using in-process BLASTP."
        ));
        run_search(
            db_file,
            protein_fasta,
            &xml_path,
            threads,
            hits as usize,
            log,
        )?;
    }
    log(&format!("[{TOOL_LABEL}] Building the summary table"));
    let xml_bytes = fs::read(&xml_path).map_err(|error| error.to_string())?;
    let parsed = blast_xml::parse(&xml_bytes)?;
    let (table, rows) = parsed.diamond_summary_table(hits as usize)?;
    fs::write(out_table, table.as_bytes()).map_err(|error| error.to_string())?;
    log(&format!(
        "[BlastXML] summary table written to {out_table} ({rows} row{})",
        if rows == 1 { "" } else { "s" }
    ));
    Ok(QuickProteinAnnoResult {
        out_table: out_table.to_string(),
        rows,
    })
}

fn widget<T: IsA<gtk::glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Quick Protein Anno page is missing widget #{name}"))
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

fn attach_drop_target(entry: &gtk::Entry, allow_directory: bool) {
    let drop_entry = entry.clone();
    let target = gtk::DropTarget::new(gio::File::static_type(), gtk::gdk::DragAction::COPY);
    target.connect_drop(move |_, value, _, _| {
        let Ok(file) = value.get::<gio::File>() else {
            return false;
        };
        let Some(path) = file.path() else {
            return false;
        };
        if path.is_dir() && !allow_directory {
            return false;
        }
        drop_entry.set_text(&path.to_string_lossy());
        true
    });
    entry.add_controller(target);
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let db_entry = widget::<gtk::Entry>(builder, "db_entry")?;
    let db_button = widget::<gtk::Button>(builder, "db_btn")?;
    let protein_entry = widget::<gtk::Entry>(builder, "protein_entry")?;
    let protein_button = widget::<gtk::Button>(builder, "protein_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_table_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_table_btn")?;
    let hits_spin = widget::<gtk::SpinButton>(builder, "hits_spin")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(
        &db_button,
        &db_entry,
        window,
        false,
        "Select SwissProt Database FASTA",
    );
    bind_file_chooser(
        &protein_button,
        &protein_entry,
        window,
        false,
        "Select Protein FASTA",
    );
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        true,
        "Save Summary Table",
    );
    attach_drop_target(&db_entry, false);
    attach_drop_target(&protein_entry, false);
    attach_drop_target(&output_entry, true);

    let run_state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let db_file = db_entry.text().trim().to_string();
        let protein = protein_entry.text().trim().to_string();
        for (label, path) in [
            ("database", db_file.as_str()),
            ("protein", protein.as_str()),
        ] {
            if path.is_empty() || !Path::new(path).is_file() {
                append_log(
                    &log_view,
                    &format!(
                        "[{TOOL_LABEL}] Error: {label} file not found: {}",
                        if path.is_empty() { "(not set)" } else { path }
                    ),
                );
                return;
            }
        }
        let mut out_table = output_entry.text().trim().to_string();
        if out_table.is_empty() || Path::new(&out_table).is_dir() {
            out_table = default_output_prefix(&protein, ".proteinAnno.xls");
        }
        let hits = hits_spin.value() as i64;
        append_log(
            &log_view,
            &format!(
                "[{TOOL_LABEL}] Starting: {protein} vs {db_file} -> {out_table}"
            ),
        );

        let threads = max_threads();
        let db_for_worker = PathBuf::from(&db_file);
        let protein_for_worker = PathBuf::from(&protein);
        let out_for_worker = out_table.clone();
        let db_for_done = db_file.clone();
        let protein_for_done = protein.clone();
        let result_view_for_done = result_view.clone();
        let log_view_for_update = log_view.clone();
        let log_view_for_done = log_view.clone();
        run_state.run_with_logs(
            move |logs| {
                quick_protein_anno(
                    &db_for_worker,
                    &protein_for_worker,
                    &out_for_worker,
                    threads,
                    hits,
                    &mut |message| {
                        let _ = logs.send(message.to_string());
                    },
                )
            },
            move |message| append_log(&log_view_for_update, &message),
            move |outcome| match outcome {
                Err(error) => {
                    append_log(
                        &log_view_for_done,
                        &format!("[{TOOL_LABEL}] Error: {error}"),
                    );
                    set_result(
                        &result_view_for_done,
                        &format!("# Quick Protein Anno\n\nError:\n{error}\n"),
                    );
                }
                Ok(stats) => {
                    append_log(
                        &log_view_for_done,
                        &format!("[{TOOL_LABEL}] Finished: {} row(s).", stats.rows),
                    );
                    let preview = head_lines(
                        Path::new(&stats.out_table),
                        RESULT_PREVIEW_LINES,
                    );
                    set_result(
                        &result_view_for_done,
                        &format!(
                            "# Quick Protein Anno\nDatabase: {db_for_done}\nProtein FASTA: {protein_for_done}\nOutput table: {}\nRows: {}\nHits: {hits}\n\nResult preview (first 500 lines):\n{preview}",
                            stats.out_table, stats.rows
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

    fn fixture_dir() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/quick_protein_anno")
    }

    fn test_dir(name: &str) -> PathBuf {
        let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "gntools-rs-quick-anno-{}-{}-{}",
            std::process::id(),
            id,
            name
        ));
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn quick_protein_anno_matches_python_summary() {
        let work = test_dir("summary");
        let fixture = fixture_dir();
        let query = work.join("prot_query.fa");
        let subject = work.join("prot_subject.fa");
        fs::copy(fixture.join("prot_query.fa"), &query).unwrap();
        fs::copy(fixture.join("prot_subject.fa"), &subject).unwrap();
        let out = work.join("quick_protein.tsv");
        let out_text = out.to_string_lossy().into_owned();
        let mut logs = Vec::new();
        let result = quick_protein_anno_with_program(
            &subject,
            &query,
            &out_text,
            max_threads(),
            20,
            None,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(result.rows, 2);
        assert_eq!(result.out_table, out_text);
        assert_eq!(
            fs::read_to_string(&out).unwrap(),
            fs::read_to_string(fixture.join("quick_protein.tsv")).unwrap()
        );
        let xml_path = append_suffix(&std::path::absolute(&out).unwrap(), ".xml");
        assert!(xml_path.is_file());
        let xml = fs::read_to_string(xml_path).unwrap();
        assert!(xml.contains("<BlastOutput_program>blastp</BlastOutput_program>"));
        assert!(
            logs.iter()
                .any(|message| { message.starts_with("[QuickProteinAnno] Aligning ") })
        );
        assert!(
            logs.iter()
                .any(|message| { message == "[QuickProteinAnno] Building the summary table" })
        );
        assert!(logs.iter().any(|message| {
            message.starts_with("[BlastXML] summary table written to ")
                && message.ends_with("(2 rows)")
        }));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn quick_protein_anno_validates_output_and_hits() {
        let work = test_dir("validation");
        let fixture = fixture_dir();
        let query = work.join("prot_query.fa");
        let subject = work.join("prot_subject.fa");
        fs::copy(fixture.join("prot_query.fa"), &query).unwrap();
        fs::copy(fixture.join("prot_subject.fa"), &subject).unwrap();
        let out = work.join("quick_protein.tsv");
        let out_text = out.to_string_lossy().into_owned();
        assert_eq!(
            quick_protein_anno_with_program(
                &subject,
                &query,
                &out_text,
                max_threads(),
                0,
                None,
                &mut |_| {},
            )
            .unwrap_err(),
            "hits must be greater than 0"
        );
        let missing_parent = work.join("missing").join("quick_protein.tsv");
        let missing_text = missing_parent.to_string_lossy().into_owned();
        assert_eq!(
            quick_protein_anno_with_program(
                &subject,
                &query,
                &missing_text,
                max_threads(),
                20,
                None,
                &mut |_| {},
            )
            .unwrap_err(),
            format!(
                "Output directory does not exist: {}",
                missing_parent.parent().unwrap().display()
            )
        );
        let _ = fs::remove_dir_all(work);
    }

    #[cfg(unix)]
    #[test]
    fn quick_protein_anno_uses_diamond_when_available() {
        use std::os::unix::fs::PermissionsExt;

        let work = test_dir("diamond");
        let fixture = fixture_dir();
        let query = work.join("prot_query.fa");
        let subject = work.join("prot_subject.fa");
        fs::copy(fixture.join("prot_query.fa"), &query).unwrap();
        fs::copy(fixture.join("prot_subject.fa"), &subject).unwrap();
        let xml = work.join("diamond.xml");
        fs::copy(fixture.join("diamond.xml"), &xml).unwrap();
        let out = work.join("quick_protein.tsv");
        let out_text = out.to_string_lossy().into_owned();
        let stub = work.join("diamond-stub");
        fs::write(
            &stub,
            format!(
                r#"#!/bin/sh
if [ "$1" = "makedb" ]; then
    exit 0
fi
if [ "$1" != "blastp" ]; then
    echo "unexpected DIAMOND stage: $1" >&2
    exit 8
fi
out=""
query=""
fmt=""
evalue=""
max_targets=""
while [ $# -gt 0 ]; do
    case "$1" in
        --out) out="$2"; shift 2 ;;
        --query) query="$2"; shift 2 ;;
        --outfmt) fmt="$2"; shift 2 ;;
        -e) evalue="$2"; shift 2 ;;
        --max-target-seqs) max_targets="$2"; shift 2 ;;
        *) shift ;;
    esac
done
if [ "$fmt" != "5" ] || [ "$evalue" != "0.001" ] || [ "$max_targets" != "20" ]; then
    echo "unexpected DIAMOND arguments: outfmt=$fmt evalue=$evalue max=$max_targets" >&2
    exit 9
fi
case "$query" in
    *prot_query.fa) cp -- '{xml}' "$out" ;;
    *) echo "unexpected DIAMOND query: $query" >&2; exit 10 ;;
esac
"#,
                xml = xml.display()
            ),
        )
        .unwrap();
        let mut permissions = fs::metadata(&stub).unwrap().permissions();
        permissions.set_mode(0o755);
        fs::set_permissions(&stub, permissions).unwrap();

        let mut logs = Vec::new();
        let result = quick_protein_anno_with_program(
            &subject,
            &query,
            &out_text,
            max_threads(),
            20,
            Some(&stub),
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(result.rows, 2);
        assert_eq!(
            fs::read_to_string(&out).unwrap(),
            fs::read_to_string(fixture.join("quick_protein.tsv")).unwrap()
        );
        let xml_text =
            fs::read_to_string(append_suffix(&std::path::absolute(&out).unwrap(), ".xml")).unwrap();
        assert!(xml_text.contains("<BlastOutput_version>diamond 2.2.9</BlastOutput_version>"));
        assert!(
            logs.iter()
                .any(|message| { message.starts_with("[QuickProteinAnno] Using DIAMOND:") })
        );
        assert!(
            logs.iter()
                .any(|message| { message.starts_with("[DIAMOND] blastp:") })
        );
        let _ = fs::remove_dir_all(work);
    }
}
