use std::fmt::Write as _;
use std::fs::File;
use std::io::Read;
use std::path::Path;
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};
use md5::{Digest, Md5};

use super::RunState;

const PREFIX: &str = "[MD5]";

/// Splits a path list on newline runs and drops blank entries, like
/// `parse_path_list` in the Python page.
pub fn parse_path_list(text: &str) -> Vec<String> {
    let mut result = Vec::new();
    let mut current = String::new();
    for character in text.chars() {
        if character == '\r' || character == '\n' {
            if !current.trim().is_empty() {
                result.push(std::mem::take(&mut current));
            } else {
                current.clear();
            }
        } else {
            current.push(character);
        }
    }
    if !current.trim().is_empty() {
        result.push(current);
    }
    result
}

fn checksum_from_digest(digest: &[u8]) -> String {
    let mut full = String::with_capacity(digest.len() * 2);
    for byte in digest {
        let _ = write!(full, "{byte:02x}");
    }
    // TBtools formats the digest as BigInteger(1, digest).toString(16), which
    // drops leading zero nibbles; keep that quirk for byte compatibility.
    let trimmed = full.trim_start_matches('0');
    if trimmed.is_empty() {
        "0".to_string()
    } else {
        trimmed.to_string()
    }
}

/// Returns the lowercase hex MD5 of a file, without leading zero nibbles.
pub fn md5_hex(path: &Path) -> Result<String, String> {
    let mut file = File::open(path).map_err(|error| error.to_string())?;
    let mut hasher = Md5::new();
    let mut buffer = [0u8; 8192];
    loop {
        let read = file.read(&mut buffer).map_err(|error| error.to_string())?;
        if read == 0 {
            break;
        }
        hasher.update(&buffer[..read]);
    }
    Ok(checksum_from_digest(&hasher.finalize()))
}

pub fn md5sum_paths<F>(paths: &[String], log: &mut F) -> Result<Vec<(String, String)>, String>
where
    F: FnMut(&str),
{
    let mut rows = Vec::new();
    for raw_path in paths {
        let path = raw_path.trim();
        if path.is_empty() {
            continue;
        }
        if !Path::new(path).is_file() {
            log(&format!("{PREFIX} Skip (not a file): {path}"));
            continue;
        }
        let checksum = md5_hex(Path::new(path))?;
        rows.push((path.to_string(), checksum));
        log(&format!("{PREFIX} {path}"));
    }
    Ok(rows)
}

pub fn format_md5_table(rows: &[(String, String)]) -> String {
    let mut table = String::new();
    for (path, checksum) in rows {
        table.push_str(path);
        table.push('\t');
        table.push_str(checksum);
        table.push('\n');
    }
    table
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("File MD5Sum page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_textview = widget::<gtk::TextView>(builder, "input_textview")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    add_drop_target(&input_textview);
    bind_add_files(&input_btn, &input_textview, window);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let paths = parse_path_list(&read_text(&input_textview));
        if paths.is_empty() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: add at least one file."),
            );
            return;
        }
        append_log(
            &log_textview,
            &format!("{PREFIX} Checksumming {} file(s) ...", paths.len()),
        );

        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                md5sum_paths(&paths, &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(rows) => {
                    let table = format_md5_table(&rows);
                    append_log(
                        &log_for_done,
                        &format!("{PREFIX} Done: {} file(s).", rows.len()),
                    );
                    set_result(&result_view, &format!("# File MD5Sum\n{table}"));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(&result_view, &format!("# File MD5Sum\n\nError:\n{error}\n"));
                }
            },
        );
    });

    Ok(())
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

fn append_paths(view: &gtk::TextView, paths: &[String]) {
    let buffer = view.buffer();
    let mut text = read_text(view);
    if !text.is_empty() && !text.ends_with('\n') {
        text.push('\n');
    }
    for path in paths {
        text.push_str(path);
        text.push('\n');
    }
    buffer.set_text(&text);
}

fn bind_add_files(button: &gtk::Button, text_view: &gtk::TextView, window: &gtk::Window) {
    let text_view = text_view.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title("Add Files");
        dialog.set_modal(true);
        let text_view = text_view.clone();
        dialog.open_multiple(Some(&window), None::<&gio::Cancellable>, move |result| {
            let Ok(files) = result else {
                return;
            };
            let paths: Vec<String> = (0..files.n_items())
                .filter_map(|index| files.item(index))
                .filter_map(|object| object.downcast::<gio::File>().ok())
                .filter_map(|file| file.path())
                .map(|path| path.to_string_lossy().into_owned())
                .collect();
            if !paths.is_empty() {
                append_paths(&text_view, &paths);
            }
        });
    });
}

fn add_drop_target(view: &gtk::TextView) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_view = view.clone();
    target.connect_drop(move |_target, value, _x, _y| {
        let Ok(file_list) = value.get::<gtk::gdk::FileList>() else {
            return false;
        };
        let paths: Vec<String> = file_list
            .files()
            .into_iter()
            .filter_map(|file| file.path())
            .map(|path| path.to_string_lossy().into_owned())
            .collect();
        if paths.is_empty() {
            return false;
        }
        append_paths(&drop_view, &paths);
        true
    });
    view.add_controller(target);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_path(name: &str) -> std::path::PathBuf {
        let unique = format!(
            "gntools-rs-md5-{}-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos(),
            name
        );
        std::env::temp_dir().join(unique)
    }

    #[test]
    fn parse_path_list_matches_python_semantics() {
        assert_eq!(
            parse_path_list(" a \n\n b\r\n  \n c "),
            vec![" a ", " b", " c "]
        );
        assert!(parse_path_list(" \n\t\n").is_empty());
        assert!(parse_path_list("").is_empty());
    }

    #[test]
    fn md5_checksums_drop_leading_zero_nibbles() {
        let path = temp_path("a.txt");
        std::fs::write(&path, b"a").unwrap();
        assert_eq!(md5_hex(&path).unwrap(), "cc175b9c0f1b6a831c399e269772661");
        std::fs::write(&path, b"abc").unwrap();
        assert_eq!(md5_hex(&path).unwrap(), "900150983cd24fb0d6963f7d28e17f72");
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn md5sum_skips_missing_files_and_logs_in_order() {
        let present = temp_path("present.txt");
        let missing = temp_path("missing.txt");
        std::fs::write(&present, b"a").unwrap();
        let paths = vec![
            format!(" {} ", present.display()),
            missing.to_string_lossy().into_owned(),
        ];
        let mut logs = Vec::new();
        let rows = md5sum_paths(&paths, &mut |message| logs.push(message.to_string())).unwrap();
        assert_eq!(
            rows,
            vec![(
                present.to_string_lossy().into_owned(),
                "cc175b9c0f1b6a831c399e269772661".to_string(),
            )]
        );
        assert_eq!(
            logs,
            vec![
                format!("[MD5] {}", present.display()),
                format!("[MD5] Skip (not a file): {}", missing.display()),
            ]
        );
        let _ = std::fs::remove_file(present);
    }

    #[test]
    fn md5_table_uses_tabs_and_newlines() {
        let rows = vec![
            ("a".to_string(), "0cc".to_string()),
            ("b".to_string(), "abc".to_string()),
        ];
        assert_eq!(format_md5_table(&rows), "a\t0cc\nb\tabc\n");
    }
}
