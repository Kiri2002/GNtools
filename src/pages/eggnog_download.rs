//! Built-in eggNOG database downloader.
//!
//! Downloads the three files used by the focused eggNOG 5.0.2 engine:
//! `eggnog.db`, `eggnog_proteins.dmnd`, and the two taxonomy files packed in
//! `eggnog.taxa.tar.gz`. It intentionally does not fetch the GO OBO file,
//! prebuilt caches, Pfam/MMseqs2/HMMER databases or novel-family data.
//!
//! The download layout follows eggNOG-mapper v2.1.14's
//! `download_eggnog_data.py`; see `LICENSES/eggNOG-mapper-NOTICE.md`.

use std::collections::HashSet;
use std::fs::{self, File};
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

use flate2::read::GzDecoder;
use tar::Archive;

use super::eggnog_engine::EGGNOG_DB_VERSION;
use super::eggnog_process;
use super::external_tools;

const DOWNLOAD_USER_AGENT: &str = "GNtools/0.1.0";
const TAXA_FILES: [&str; 2] = ["eggnog.taxa.db", "eggnog.taxa.db.traverse.pkl"];

struct TempDownloadDir(PathBuf);

impl Drop for TempDownloadDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn base_url() -> String {
    format!("https://eggnog5.embl.de/download/emapperdb-{EGGNOG_DB_VERSION}")
}

fn make_temp_dir(db_dir: &Path) -> Result<TempDownloadDir, String> {
    let unique = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|duration| duration.as_nanos())
        .unwrap_or(0);
    let path = db_dir.join(format!(".eggnog-install-{}-{unique}", std::process::id()));
    fs::create_dir_all(&path).map_err(|error| {
        format!(
            "could not create temporary download folder {}: {error}",
            path.display()
        )
    })?;
    Ok(TempDownloadDir(path))
}

/// Download any missing core database files into `db_dir`.
pub(crate) fn install_database(
    db_dir: &Path,
    cancel: Option<&Arc<AtomicBool>>,
    log: &mut dyn FnMut(&str),
) -> Result<(), String> {
    fs::create_dir_all(db_dir).map_err(|error| {
        format!(
            "could not create eggNOG database folder {}: {error}",
            db_dir.display()
        )
    })?;
    log(&format!(
        "Installing eggNOG DB {} into {} (large download; several files are skipped when already present).",
        EGGNOG_DB_VERSION,
        db_dir.display()
    ));
    let guard = make_temp_dir(db_dir)?;
    let temp_dir = guard.0.as_path();
    let base = base_url();

    for (remote_name, local_name) in [
        ("eggnog.db.gz", "eggnog.db"),
        ("eggnog_proteins.dmnd.gz", "eggnog_proteins.dmnd"),
    ] {
        let destination = db_dir.join(local_name);
        if destination.is_file() {
            log(&format!(
                "Skipping {local_name} (already present; remove it to download again)."
            ));
            continue;
        }
        let archive = temp_dir.join(remote_name);
        let extracted = temp_dir.join(local_name);
        let url = format!("{base}/{remote_name}");
        log(&format!("Downloading {remote_name} from {url}"));
        download_url_to_file(&url, &archive, cancel)?;
        log(&format!("Decompressing {remote_name} -> {local_name}"));
        decompress_gzip(&archive, &extracted, cancel)?;
        let _ = fs::remove_file(&archive);
        move_into_place(&extracted, &destination)?;
        log(&format!("Ready: {}", destination.display()));
        if cancel.is_some_and(|flag| flag.load(Ordering::Relaxed)) {
            return Err("Stopped by user.".to_string());
        }
    }

    if TAXA_FILES.iter().all(|name| db_dir.join(name).is_file()) {
        log(
            "Skipping eggnog.taxa.db and eggnog.taxa.db.traverse.pkl (already present; remove them to download again).",
        );
    } else {
        let archive = temp_dir.join("eggnog.taxa.tar.gz");
        let url = format!("{base}/eggnog.taxa.tar.gz");
        log(&format!("Downloading eggnog.taxa.tar.gz from {url}"));
        download_url_to_file(&url, &archive, cancel)?;
        let extracted_dir = temp_dir.join("taxa");
        fs::create_dir_all(&extracted_dir).map_err(|error| error.to_string())?;
        log("Extracting eggnog.taxa.tar.gz");
        extract_taxa_archive(&archive, &extracted_dir, cancel)?;
        let _ = fs::remove_file(&archive);
        for name in TAXA_FILES {
            let source = extracted_dir.join(name);
            let destination = db_dir.join(name);
            move_into_place(&source, &destination)?;
            log(&format!("Ready: {}", destination.display()));
        }
    }
    Ok(())
}

fn download_url_to_file(
    url: &str,
    destination: &Path,
    cancel: Option<&Arc<AtomicBool>>,
) -> Result<(), String> {
    let curl = external_tools::curl_executable("GNTOOLS_EGGNOG_CURL");
    let command = vec![
        curl.to_string_lossy().into_owned(),
        "--silent".to_string(),
        "--show-error".to_string(),
        "--location".to_string(),
        "--fail".to_string(),
        "--retry".to_string(),
        "3".to_string(),
        "--retry-delay".to_string(),
        "2".to_string(),
        "--connect-timeout".to_string(),
        "30".to_string(),
        "--user-agent".to_string(),
        DOWNLOAD_USER_AGENT.to_string(),
        "--output".to_string(),
        destination.to_string_lossy().into_owned(),
        url.to_string(),
    ];
    let output = eggnog_process::run_cancellable(&command, None, cancel)?;
    if output.status_code != Some(0) {
        let _ = fs::remove_file(destination);
        let code = output
            .status_code
            .map(|value| value.to_string())
            .unwrap_or_else(|| "terminated by signal".to_string());
        let stderr = output.stderr.trim();
        return Err(if stderr.is_empty() {
            format!("database download failed with exit code {code}: {url}")
        } else {
            format!("database download failed with exit code {code}: {stderr}")
        });
    }
    if !destination.is_file() {
        return Err(format!(
            "database download finished but {url} was not written to {}",
            destination.display()
        ));
    }
    Ok(())
}

fn move_into_place(source: &Path, destination: &Path) -> Result<(), String> {
    if destination.exists() {
        fs::remove_file(destination).map_err(|error| {
            format!(
                "could not replace existing database file {}: {error}",
                destination.display()
            )
        })?;
    }
    fs::rename(source, destination).map_err(|error| {
        format!(
            "could not move {} to {}: {error}",
            source.display(),
            destination.display()
        )
    })
}

fn decompress_gzip(
    source: &Path,
    destination: &Path,
    cancel: Option<&Arc<AtomicBool>>,
) -> Result<(), String> {
    let file = File::open(source).map_err(|error| {
        format!(
            "could not open compressed file {}: {error}",
            source.display()
        )
    })?;
    let mut decoder = GzDecoder::new(BufReader::new(file));
    let output = File::create(destination).map_err(|error| {
        format!(
            "could not create decompressed file {}: {error}",
            destination.display()
        )
    })?;
    let mut writer = BufWriter::new(output);
    let mut buffer = [0u8; 1024 * 1024];
    loop {
        if cancel.is_some_and(|flag| flag.load(Ordering::Relaxed)) {
            return Err("Stopped by user.".to_string());
        }
        let read = decoder
            .read(&mut buffer)
            .map_err(|error| format!("could not decompress {}: {error}", source.display()))?;
        if read == 0 {
            break;
        }
        writer.write_all(&buffer[..read]).map_err(|error| {
            format!(
                "could not write decompressed file {}: {error}",
                destination.display()
            )
        })?;
    }
    writer.flush().map_err(|error| {
        format!(
            "could not flush decompressed file {}: {error}",
            destination.display()
        )
    })?;
    Ok(())
}

fn extract_taxa_archive(
    archive_path: &Path,
    output_dir: &Path,
    cancel: Option<&Arc<AtomicBool>>,
) -> Result<(), String> {
    let file = File::open(archive_path).map_err(|error| {
        format!(
            "could not open taxonomy archive {}: {error}",
            archive_path.display()
        )
    })?;
    let decoder = GzDecoder::new(BufReader::new(file));
    let mut archive = Archive::new(decoder);
    let entries = archive
        .entries()
        .map_err(|error| format!("could not read taxonomy archive: {error}"))?;
    let expected: HashSet<&str> = TAXA_FILES.into_iter().collect();
    let mut found = HashSet::new();
    for entry in entries {
        let mut entry =
            entry.map_err(|error| format!("could not read taxonomy archive entry: {error}"))?;
        let entry_type = entry.header().entry_type();
        if !entry_type.is_file() {
            continue;
        }
        let name = {
            let path = entry
                .path()
                .map_err(|error| format!("invalid taxonomy archive path: {error}"))?;
            path.file_name()
                .and_then(|value| value.to_str())
                .map(str::to_string)
        };
        let Some(name) = name else {
            continue;
        };
        if !expected.contains(name.as_str()) {
            continue;
        }
        let destination = output_dir.join(&name);
        let output = File::create(&destination).map_err(|error| {
            format!(
                "could not create extracted file {}: {error}",
                destination.display()
            )
        })?;
        let mut writer = BufWriter::new(output);
        copy_with_cancellation(&mut entry, &mut writer, cancel)?;
        writer.flush().map_err(|error| error.to_string())?;
        found.insert(name);
    }
    if found.len() != TAXA_FILES.len() {
        let missing: Vec<&str> = TAXA_FILES
            .iter()
            .copied()
            .filter(|name| !found.contains(*name))
            .collect();
        return Err(format!(
            "taxonomy archive is incomplete; missing: {}",
            missing.join(", ")
        ));
    }
    Ok(())
}

fn copy_with_cancellation(
    source: &mut impl Read,
    destination: &mut impl Write,
    cancel: Option<&Arc<AtomicBool>>,
) -> Result<(), String> {
    let mut buffer = [0u8; 1024 * 1024];
    loop {
        if cancel.is_some_and(|flag| flag.load(Ordering::Relaxed)) {
            return Err("Stopped by user.".to_string());
        }
        let read = source
            .read(&mut buffer)
            .map_err(|error| error.to_string())?;
        if read == 0 {
            return Ok(());
        }
        destination
            .write_all(&buffer[..read])
            .map_err(|error| error.to_string())?;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::Compression;
    use flate2::write::GzEncoder;
    use std::sync::atomic::AtomicU64;

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-eggnog-download-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn decompresses_gzip_and_can_stop_early() {
        let work = temp_dir("gunzip");
        let compressed = work.join("sample.gz");
        let encoder_file = File::create(&compressed).unwrap();
        let mut encoder = GzEncoder::new(encoder_file, Compression::default());
        encoder.write_all(b"hello\n").unwrap();
        encoder.finish().unwrap();

        let output = work.join("sample.txt");
        decompress_gzip(&compressed, &output, None).unwrap();
        assert_eq!(fs::read_to_string(&output).unwrap(), "hello\n");

        let cancelled = Arc::new(AtomicBool::new(true));
        let stopped = decompress_gzip(&compressed, &output, Some(&cancelled)).unwrap_err();
        assert_eq!(stopped, "Stopped by user.");
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn extracts_only_the_expected_taxonomy_files() {
        let work = temp_dir("taxa");
        let archive = work.join("eggnog.taxa.tar.gz");
        let archive_file = File::create(&archive).unwrap();
        let encoder = GzEncoder::new(archive_file, Compression::default());
        let mut builder = tar::Builder::new(encoder);
        for (name, data) in [
            ("./eggnog.taxa.db", b"db-content".as_slice()),
            ("./eggnog.taxa.db.traverse.pkl", b"pkl-content".as_slice()),
            ("./unrelated.txt", b"ignore-me".as_slice()),
        ] {
            let mut header = tar::Header::new_gnu();
            header.set_size(data.len() as u64);
            header.set_mode(0o644);
            header.set_cksum();
            builder.append_data(&mut header, name, data).unwrap();
        }
        builder.into_inner().unwrap().finish().unwrap();

        let output = work.join("out");
        fs::create_dir_all(&output).unwrap();
        extract_taxa_archive(&archive, &output, None).unwrap();
        assert_eq!(
            fs::read_to_string(output.join("eggnog.taxa.db")).unwrap(),
            "db-content"
        );
        assert_eq!(
            fs::read_to_string(output.join("eggnog.taxa.db.traverse.pkl")).unwrap(),
            "pkl-content"
        );
        assert!(!output.join("unrelated.txt").exists());

        let missing_work = temp_dir("taxa-missing");
        let incomplete = missing_work.join("incomplete.tar.gz");
        let incomplete_file = File::create(&incomplete).unwrap();
        let encoder = GzEncoder::new(incomplete_file, Compression::default());
        let mut builder = tar::Builder::new(encoder);
        let mut header = tar::Header::new_gnu();
        header.set_size(8);
        header.set_mode(0o644);
        header.set_cksum();
        builder
            .append_data(&mut header, "./eggnog.taxa.db", b"only-one".as_slice())
            .unwrap();
        builder.into_inner().unwrap().finish().unwrap();
        let error = extract_taxa_archive(&incomplete, &output, None).unwrap_err();
        assert!(error.contains("taxonomy archive is incomplete"), "{error}");
        let _ = fs::remove_dir_all(work);
        let _ = fs::remove_dir_all(missing_work);
    }
}
