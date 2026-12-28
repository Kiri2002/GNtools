use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use super::external_tools;

static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum OutputFormat {
    Xml,
    Tabular,
}

impl OutputFormat {
    fn argument(self) -> &'static str {
        match self {
            Self::Xml => "5",
            Self::Tabular => "6",
        }
    }
}

struct TempWorkspace {
    path: PathBuf,
}

impl TempWorkspace {
    fn new() -> Result<Self, String> {
        let mut last_error = None;
        for _ in 0..100 {
            let id = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
            let path =
                std::env::temp_dir().join(format!("gntools-diamond-{}-{}", std::process::id(), id));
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
            .unwrap_or_else(|| "could not create a temporary directory".to_string()))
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

pub(crate) fn find_program() -> Option<PathBuf> {
    external_tools::configured_path(&["GNTOOLS_DIAMOND", "GNTOOLS_GENE_FAMILY_DIAMOND"])
        .or_else(|| external_tools::bundled_on_windows("diamond"))
        .or_else(|| external_tools::find_in_path("diamond"))
}

pub(crate) fn program() -> PathBuf {
    find_program().unwrap_or_else(|| PathBuf::from("diamond"))
}

fn run_stage(
    command: &mut std::process::Command,
    stage: &str,
    log: &mut dyn FnMut(&str),
) -> Result<(), String> {
    let output = command.output().map_err(|error| {
        if error.kind() == std::io::ErrorKind::NotFound {
            format!(
                "DIAMOND executable not found: {}. Install Diamond or put it on PATH.",
                command.get_program().to_string_lossy()
            )
        } else {
            format!("DIAMOND {stage} failed: {error}")
        }
    })?;
    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    for line in stdout.lines().chain(stderr.lines()) {
        if !line.trim().is_empty() {
            log(&format!("[DIAMOND] {line}"));
        }
    }
    if !output.status.success() {
        let message = if stderr.trim().is_empty() {
            stdout.trim()
        } else {
            stderr.trim()
        };
        return Err(format!(
            "DIAMOND {stage} failed (exit={}): {message}",
            output.status.code().unwrap_or(1)
        ));
    }
    Ok(())
}

/// Run a protein `diamond makedb` + `diamond blastp` pair.
///
/// The database lives in a private temporary directory so it does not modify
/// the user's subject FASTA directory.
pub(crate) fn blastp(
    program: &Path,
    query: &Path,
    subject: &Path,
    out: &Path,
    threads: usize,
    max_target_seqs: usize,
    evalue: &str,
    format: OutputFormat,
    log: &mut dyn FnMut(&str),
) -> Result<(), String> {
    let query = std::path::absolute(query).map_err(|error| error.to_string())?;
    let subject = std::path::absolute(subject).map_err(|error| error.to_string())?;
    let out = std::path::absolute(out).map_err(|error| error.to_string())?;
    let workspace = TempWorkspace::new()?;
    let database = workspace.path().join("subject");
    let threads = threads.to_string();
    let max_target_seqs = max_target_seqs.to_string();

    let mut make_database = external_tools::command(program);
    make_database
        .current_dir(workspace.path())
        .arg("makedb")
        .arg("--threads")
        .arg(&threads)
        .arg("--db")
        .arg(&database)
        .arg("--in")
        .arg(&subject);
    log(&format!(
        "[DIAMOND] makedb: query database {}",
        subject.display()
    ));
    run_stage(&mut make_database, "makedb", log)?;

    let mut search = external_tools::command(program);
    search
        .current_dir(workspace.path())
        .arg("blastp")
        .arg("--outfmt")
        .arg(format.argument())
        .arg("--threads")
        .arg(&threads)
        .arg("--max-target-seqs")
        .arg(&max_target_seqs)
        .arg("-e")
        .arg(evalue)
        .arg("--db")
        .arg(&database)
        .arg("--query")
        .arg(&query)
        .arg("--out")
        .arg(&out);
    log(&format!(
        "[DIAMOND] blastp: query={} subject={}",
        query.display(),
        subject.display()
    ));
    run_stage(&mut search, "blastp", log)
}
