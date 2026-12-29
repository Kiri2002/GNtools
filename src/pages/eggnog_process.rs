//! Cancellable child-process helper shared by the built-in eggNOG engine.
//!
//! This is derived from GNtools' previous eggNOG wrapper helper, not from
//! eggNOG-mapper itself. See `LICENSES/eggNOG-mapper-NOTICE.md` for the
//! licensing of the eggNOG-derived pipeline.

use std::io::{BufReader, Read};
use std::path::Path;
use std::process::Stdio;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::Duration;

use super::external_tools;

#[derive(Clone, Debug)]
pub(crate) struct ProcessOutput {
    pub(crate) status_code: Option<i32>,
    pub(crate) stdout: String,
    pub(crate) stderr: String,
}

/// Run a child process and capture its standard output and error.
///
/// The child is polled so long-running DIAMOND searches and database downloads
/// can be stopped by the page's Cancel/Stop control. Windows builds start the
/// child through [`external_tools::command`], which suppresses a console window.
pub(crate) fn run_cancellable(
    command: &[String],
    cwd: Option<&Path>,
    cancel: Option<&Arc<AtomicBool>>,
) -> Result<ProcessOutput, String> {
    if command.is_empty() {
        return Err("empty command".to_string());
    }
    let mut builder = external_tools::command(Path::new(&command[0]));
    builder
        .args(&command[1..])
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    if let Some(cwd) = cwd {
        builder.current_dir(cwd);
    }
    let mut child = builder
        .spawn()
        .map_err(|error| format!("could not run {}: {error}", command[0]))?;
    let stdout = child
        .stdout
        .take()
        .ok_or_else(|| "could not capture process stdout".to_string())?;
    let stderr = child
        .stderr
        .take()
        .ok_or_else(|| "could not capture process stderr".to_string())?;
    let stdout_thread = std::thread::spawn(move || read_all(stdout));
    let stderr_thread = std::thread::spawn(move || read_all(stderr));
    let mut cancelled = false;
    let status_code = loop {
        if cancel.is_some_and(|flag| flag.load(Ordering::Relaxed)) {
            cancelled = true;
            let _ = child.kill();
            let _ = child.wait();
            break None;
        }
        match child.try_wait() {
            Ok(Some(status)) => break status.code(),
            Ok(None) => std::thread::sleep(Duration::from_millis(100)),
            Err(error) => {
                let _ = child.kill();
                let _ = child.wait();
                return Err(error.to_string());
            }
        }
    };
    let stdout = stdout_thread.join().unwrap_or_default();
    let stderr = stderr_thread.join().unwrap_or_default();
    if cancelled || cancel.is_some_and(|flag| flag.load(Ordering::Relaxed)) {
        return Err("Stopped by user.".to_string());
    }
    Ok(ProcessOutput {
        status_code,
        stdout,
        stderr,
    })
}

fn read_all(pipe: impl Read) -> String {
    let mut reader = BufReader::new(pipe);
    let mut bytes = Vec::new();
    let _ = reader.read_to_end(&mut bytes);
    String::from_utf8_lossy(&bytes).into_owned()
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;
    use std::sync::atomic::AtomicBool;

    #[test]
    fn captures_output_and_honours_cancellation() {
        let command = vec![
            "sh".to_string(),
            "-c".to_string(),
            "printf out; printf err >&2".to_string(),
        ];
        let output = run_cancellable(&command, None, None).unwrap();
        assert_eq!(output.status_code, Some(0));
        assert_eq!(output.stdout, "out");
        assert_eq!(output.stderr, "err");

        let cancelled = Arc::new(AtomicBool::new(true));
        let command = vec!["sh".to_string(), "-c".to_string(), "sleep 5".to_string()];
        let error = run_cancellable(&command, None, Some(&cancelled)).unwrap_err();
        assert_eq!(error, "Stopped by user.");
    }
}
