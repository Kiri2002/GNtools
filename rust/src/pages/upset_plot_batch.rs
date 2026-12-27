use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, OpenOptions};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::table_cast::python_repr;
use super::upset_plot::{UpSetStats, upset_plot};

const PREFIX: &str = "[UpSetBatch]";
static NEXT_TEMP: AtomicU64 = AtomicU64::new(0);

fn read_file_paths(list_path: Option<&Path>, text: &str) -> Result<Vec<String>, String> {
    let raw = if let Some(list_path) = list_path {
        if !list_path.is_file() {
            return Err(format!("File list not found: {}", list_path.display()));
        }
        let bytes = fs::read(list_path).map_err(|error| error.to_string())?;
        String::from_utf8_lossy(&bytes).into_owned()
    } else {
        text.to_string()
    };
    let normalized = raw.replace("\r\n", "\n").replace('\r', "\n");
    let mut files = Vec::new();
    for line in normalized.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        files.push(line.to_string());
    }
    Ok(files)
}

fn read_members(path: &Path) -> Result<BTreeSet<String>, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let raw = String::from_utf8_lossy(&bytes);
    let normalized = raw.replace("\r\n", "\n").replace('\r', "\n");
    let mut members = BTreeSet::new();
    for line in normalized.lines() {
        let line = line.trim();
        if !line.is_empty() {
            members.insert(line.to_string());
        }
    }
    Ok(members)
}

fn temporary_sets_path() -> Result<PathBuf, String> {
    for _ in 0..100 {
        let path = std::env::temp_dir().join(format!(
            "gntools-upset-{}-{}.sets",
            std::process::id(),
            NEXT_TEMP.fetch_add(1, Ordering::Relaxed)
        ));
        match OpenOptions::new().write(true).create_new(true).open(&path) {
            Ok(_) => return Ok(path),
            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(error) => return Err(error.to_string()),
        }
    }
    Err("Could not create a temporary set file.".to_string())
}

pub(crate) fn upset_plot_batch(
    files: &[String],
    out_png: &Path,
    min_sets: i64,
    max_intersections: i64,
    log: &mut dyn FnMut(&str),
) -> Result<UpSetStats, String> {
    if files.len() < 2 {
        return Err("UpSet Plot (Batch) needs at least two files.".to_string());
    }
    let mut order: Vec<String> = Vec::new();
    let mut sets: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for file in files {
        let path = Path::new(file);
        if !path.is_file() {
            return Err(format!("ID list not found: {file}"));
        }
        let name = path
            .file_name()
            .map(|name| name.to_string_lossy().into_owned())
            .unwrap_or_default();
        let members = read_members(path)?;
        if sets.contains_key(&name) {
            log(&format!(
                "{PREFIX} Duplicate set name {}: last file wins.",
                python_repr(&name)
            ));
        } else {
            order.push(name.clone());
        }
        log(&format!("{PREFIX} {name}: {} ID(s)", members.len()));
        sets.insert(name, members);
    }

    let mut content = String::new();
    for name in &order {
        content.push('#');
        content.push_str(name);
        content.push('\n');
        if let Some(members) = sets.get(name) {
            for identifier in members {
                content.push_str(identifier);
                content.push('\n');
            }
        }
        content.push('\n');
    }
    let temp_path = temporary_sets_path()?;
    let result = (|| {
        fs::write(&temp_path, content).map_err(|error| error.to_string())?;
        upset_plot(&temp_path, out_png, min_sets, max_intersections, log)
    })();
    let _ = fs::remove_file(&temp_path);
    result
}

fn resolve_output_path(first_file: &str, output: &str) -> PathBuf {
    let output = output.trim();
    let mut path = if output.is_empty() || Path::new(output).is_dir() {
        let directory = if output.is_empty() {
            Path::new(first_file)
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .unwrap_or_else(|| Path::new("."))
        } else {
            Path::new(output)
        };
        directory.join("UpSetBatch.png")
    } else {
        PathBuf::from(output)
    };
    if !path
        .to_string_lossy()
        .to_ascii_lowercase()
        .ends_with(".png")
    {
        let mut value = path.into_os_string();
        value.push(".png");
        path = PathBuf::from(value);
    }
    path
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("UpSet Plot (Batch) page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let list_entry = widget::<gtk::Entry>(builder, "list_entry")?;
    let list_button = widget::<gtk::Button>(builder, "list_btn")?;
    let files_view = widget::<gtk::TextView>(builder, "files_textview")?;
    let min_spin = widget::<gtk::SpinButton>(builder, "min_spin")?;
    let max_spin = widget::<gtk::SpinButton>(builder, "max_spin")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(&list_button, &list_entry, window, false, "Select File List");
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        true,
        "Save UpSet Plot",
    );
    add_drop_target(&list_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let list_text = list_entry.text().trim().to_string();
        if !list_text.is_empty() && !Path::new(&list_text).is_file() {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: file list not found."),
            );
            return;
        }
        let buffer = files_view.buffer();
        let pasted = buffer
            .text(&buffer.start_iter(), &buffer.end_iter(), true)
            .to_string();
        let list_path = if list_text.is_empty() {
            None
        } else {
            Some(PathBuf::from(&list_text))
        };
        let files = match read_file_paths(list_path.as_deref(), &pasted) {
            Ok(files) => files,
            Err(error) => {
                append_log(&log_view, &format!("{PREFIX} Error: {error}"));
                return;
            }
        };
        if files.len() < 2 {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: provide at least two ID list files."),
            );
            return;
        }
        let output_path = resolve_output_path(&files[0], &output_entry.text());
        let min_sets = min_spin.value().trunc() as i64;
        let max_intersections = max_spin.value().trunc() as i64;
        append_log(
            &log_view,
            &format!("{PREFIX} Building {} set(s) ...", files.len()),
        );

        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                upset_plot_batch(
                    &files,
                    &output_path,
                    min_sets,
                    max_intersections,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_for_done,
                        &format!(
                            "# UpSet Plot (Batch)\nSets: {}\nCombinations: {}\nIntersections shown: {}\nIDs: {}\nOutput: {}\n",
                            stats.sets, stats.combinations, stats.shown, stats.ids, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# UpSet Plot (Batch)\n\nError:\n{error}\n"),
                    );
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

fn bind_file_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    save: bool,
    title: &'static str,
) {
    let entry = entry.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title(title);
        dialog.set_modal(true);
        let entry = entry.clone();
        if save {
            dialog.save(Some(&window), None::<&gio::Cancellable>, move |result| {
                if let Ok(file) = result {
                    if let Some(path) = file.path() {
                        entry.set_text(&path.to_string_lossy());
                    }
                }
            });
        } else {
            dialog.open(Some(&window), None::<&gio::Cancellable>, move |result| {
                if let Ok(file) = result {
                    if let Some(path) = file.path() {
                        entry.set_text(&path.to_string_lossy());
                    }
                }
            });
        }
    });
}

fn add_drop_target(entry: &gtk::Entry) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_entry = entry.clone();
    target.connect_drop(move |_target, value, _x, _y| {
        let Ok(file_list) = value.get::<gtk::gdk::FileList>() else {
            return false;
        };
        let Some(file) = file_list.files().into_iter().next() else {
            return false;
        };
        let Some(path) = file.path() else {
            return false;
        };
        drop_entry.set_text(&path.to_string_lossy());
        true
    });
    entry.add_controller(target);
}

#[cfg(test)]
mod tests {
    use super::*;

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-upset-batch-{}-{}-{}",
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

    fn write_set(path: &Path, ids: &[&str]) {
        fs::write(path, ids.join("\n") + "\n").unwrap();
    }

    #[test]
    fn file_paths_match_python_list_and_text_modes() {
        let work = temp_dir("paths");
        let list = work.join("files.txt");
        fs::write(&list, "# comment\n\n  one.txt  \ntwo.txt\n#ignored\n").unwrap();
        assert_eq!(
            read_file_paths(Some(&list), "ignored.txt").unwrap(),
            vec!["one.txt".to_string(), "two.txt".to_string()]
        );
        assert_eq!(
            read_file_paths(None, "# comment\n one.txt\n\ntwo.txt\n").unwrap(),
            vec!["one.txt".to_string(), "two.txt".to_string()]
        );
        let missing = work.join("missing.txt");
        assert_eq!(
            read_file_paths(Some(&missing), "").unwrap_err(),
            format!("File list not found: {}", missing.display())
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn batch_logs_sets_and_uses_the_upset_renderer() {
        let work = temp_dir("plot");
        let first = work.join("A.txt");
        let second = work.join("B.txt");
        write_set(&first, &["a", "b", "c"]);
        write_set(&second, &["b", "c", "d"]);
        let output = work.join("out.png");
        let mut logs = Vec::new();
        let stats = upset_plot_batch(
            &[
                first.to_string_lossy().into_owned(),
                second.to_string_lossy().into_owned(),
            ],
            &output,
            1,
            20,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.sets, 2);
        assert_eq!(stats.ids, 4);
        assert_eq!(stats.combinations, 3);
        assert_eq!(stats.shown, 3);
        assert_eq!(
            logs,
            vec![
                "[UpSetBatch] A.txt: 3 ID(s)".to_string(),
                "[UpSetBatch] B.txt: 3 ID(s)".to_string(),
                "[UpSet] 2 sets, 3 combinations, 3 shown".to_string(),
                format!("[UpSet] Wrote {}", output.display()),
            ]
        );
        assert_eq!(png_dimensions(&output), (1050, 900));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn duplicate_basenames_keep_the_last_file() {
        let work = temp_dir("duplicate");
        let d1 = work.join("one");
        let d2 = work.join("two");
        fs::create_dir_all(&d1).unwrap();
        fs::create_dir_all(&d2).unwrap();
        let dup1 = d1.join("dup.txt");
        let dup2 = d2.join("dup.txt");
        let other = work.join("other.txt");
        write_set(&dup1, &["a"]);
        write_set(&dup2, &["b"]);
        write_set(&other, &["a", "b"]);
        let output = work.join("out.png");
        let mut logs = Vec::new();
        let stats = upset_plot_batch(
            &[
                dup1.to_string_lossy().into_owned(),
                dup2.to_string_lossy().into_owned(),
                other.to_string_lossy().into_owned(),
            ],
            &output,
            1,
            20,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.sets, 2);
        assert_eq!(stats.ids, 2);
        assert_eq!(stats.combinations, 2);
        assert_eq!(stats.shown, 2);
        assert_eq!(
            logs,
            vec![
                "[UpSetBatch] dup.txt: 1 ID(s)".to_string(),
                "[UpSetBatch] Duplicate set name 'dup.txt': last file wins.".to_string(),
                "[UpSetBatch] dup.txt: 1 ID(s)".to_string(),
                "[UpSetBatch] other.txt: 2 ID(s)".to_string(),
                "[UpSet] 2 sets, 2 combinations, 2 shown".to_string(),
                format!("[UpSet] Wrote {}", output.display()),
            ]
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn validation_and_output_paths_match_python() {
        let work = temp_dir("validate");
        let first = work.join("A.txt");
        let second = work.join("B.txt");
        write_set(&first, &["a"]);
        write_set(&second, &["a"]);
        let output = work.join("out.png");
        assert_eq!(
            upset_plot_batch(&[], &output, 1, 20, &mut |_| {}).unwrap_err(),
            "UpSet Plot (Batch) needs at least two files."
        );
        assert_eq!(
            upset_plot_batch(
                &[first.to_string_lossy().into_owned()],
                &output,
                1,
                20,
                &mut |_| {},
            )
            .unwrap_err(),
            "UpSet Plot (Batch) needs at least two files."
        );
        let missing = work.join("missing.txt");
        assert_eq!(
            upset_plot_batch(
                &[
                    first.to_string_lossy().into_owned(),
                    missing.to_string_lossy().into_owned(),
                ],
                &output,
                1,
                20,
                &mut |_| {},
            )
            .unwrap_err(),
            format!("ID list not found: {}", missing.display())
        );
        assert_eq!(
            resolve_output_path(&first.to_string_lossy(), ""),
            work.join("UpSetBatch.png")
        );
        assert_eq!(
            resolve_output_path(&first.to_string_lossy(), &work.to_string_lossy()),
            work.join("UpSetBatch.png")
        );
        assert_eq!(
            resolve_output_path(
                &first.to_string_lossy(),
                &work.join("custom").to_string_lossy()
            ),
            work.join("custom.png")
        );
        assert_eq!(
            resolve_output_path(
                &first.to_string_lossy(),
                &work.join("custom.PNG").to_string_lossy()
            ),
            work.join("custom.PNG")
        );
        let _ = fs::remove_dir_all(work);
    }
}
