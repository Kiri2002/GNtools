use std::fs::File;
use std::path::{Component, Path, PathBuf};
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};
use zip::result::ZipError;
use zip::write::SimpleFileOptions;
use zip::{CompressionMethod, ZipArchive, ZipWriter};

use super::RunState;

const PREFIX: &str = "[Zip]";

#[derive(Debug)]
pub struct ZipStats {
    pub out_path: String,
    pub files: usize,
}

fn python_abspath(path: &Path) -> PathBuf {
    let absolute = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()
            .map(|cwd| cwd.join(path))
            .unwrap_or_else(|_| path.to_path_buf())
    };
    normalize_path(&absolute)
}

/// Lexically normalises an absolute path like Python's `os.path.abspath`.
/// This intentionally does not resolve symlinks.
fn normalize_path(path: &Path) -> PathBuf {
    let mut result = PathBuf::new();
    for component in path.components() {
        match component {
            Component::Prefix(prefix) => result.push(prefix.as_os_str()),
            Component::RootDir => result.push(Component::RootDir.as_os_str()),
            Component::CurDir => {}
            Component::ParentDir => {
                result.pop();
            }
            Component::Normal(part) => result.push(part),
        }
    }
    if result.as_os_str().is_empty() {
        result.push(".");
    }
    result
}

fn archive_entry_name(path: &Path) -> String {
    path.components()
        .filter_map(|component| match component {
            Component::Normal(part) => Some(part.to_string_lossy().into_owned()),
            _ => None,
        })
        .collect::<Vec<String>>()
        .join("/")
}

fn collect_files(
    current: &Path,
    entries: &mut Vec<PathBuf>,
    skip_archive: &Path,
) -> Result<(), String> {
    let read_dir = std::fs::read_dir(current).map_err(|error| error.to_string())?;
    let mut children = Vec::new();
    for entry in read_dir {
        children.push(entry.map_err(|error| error.to_string())?);
    }
    children.sort_by_key(|entry| entry.file_name());

    for entry in children {
        let path = entry.path();
        let file_type = entry.file_type().map_err(|error| error.to_string())?;
        if file_type.is_dir() {
            collect_files(&path, entries, skip_archive)?;
            continue;
        }
        if file_type.is_symlink()
            && std::fs::metadata(&path)
                .map(|metadata| metadata.is_dir())
                .unwrap_or(false)
        {
            // Like os.walk(followlinks=False), do not follow directory links
            // and do not add them as file entries.
            continue;
        }
        if python_abspath(&path) == skip_archive {
            // Python's ZipFile opens the archive before os.walk, so an
            // archive written inside the source tree gets packed into itself.
            // Excluding it avoids self-corruption.
            continue;
        }
        entries.push(path);
    }
    Ok(())
}

fn zip_open_error(error: ZipError) -> String {
    match error {
        ZipError::InvalidArchive(_) => "File is not a zip file".to_string(),
        other => other.to_string(),
    }
}

pub fn pack_directory<F>(
    directory: &Path,
    out_path: Option<&Path>,
    log: &mut F,
) -> Result<ZipStats, String>
where
    F: FnMut(&str),
{
    if !directory.is_dir() {
        return Err(format!("Directory not found: {}", directory.display()));
    }
    let directory_abs = python_abspath(directory);
    let base = directory_abs
        .parent()
        .map(Path::to_path_buf)
        .unwrap_or_else(|| directory_abs.clone());
    let provided = out_path.filter(|path| !path.as_os_str().is_empty());
    let (out_fs, out_display) = if let Some(path) = provided {
        (path.to_path_buf(), path.to_string_lossy().into_owned())
    } else {
        let default = PathBuf::from(format!("{}.zip", directory_abs.to_string_lossy()));
        (default.clone(), default.to_string_lossy().into_owned())
    };
    let out_abs = python_abspath(&out_fs);
    if out_abs == directory_abs {
        return Err("The archive cannot overwrite the directory.".to_string());
    }

    let mut entries = Vec::new();
    collect_files(&directory_abs, &mut entries, &out_abs)?;
    entries
        .sort_by_key(|path| archive_entry_name(path.strip_prefix(&base).unwrap_or(path.as_path())));

    let file = File::create(&out_fs).map_err(|error| error.to_string())?;
    let mut writer = ZipWriter::new(file);
    let options = SimpleFileOptions::default().compression_method(CompressionMethod::Deflated);
    let mut count = 0usize;
    for full in &entries {
        let relative = full
            .strip_prefix(&base)
            .map_err(|error| error.to_string())?;
        let name = archive_entry_name(relative);
        writer
            .start_file(name, options)
            .map_err(|error| error.to_string())?;
        let mut source = File::open(full).map_err(|error| error.to_string())?;
        std::io::copy(&mut source, &mut writer).map_err(|error| error.to_string())?;
        count += 1;
    }
    writer.finish().map_err(|error| error.to_string())?;

    log(&format!(
        "{PREFIX} Packed {count} file(s) into {out_display}"
    ));
    Ok(ZipStats {
        out_path: out_display,
        files: count,
    })
}

pub fn unpack_archive<F>(
    zip_path: &Path,
    out_dir: Option<&Path>,
    log: &mut F,
) -> Result<ZipStats, String>
where
    F: FnMut(&str),
{
    if !zip_path.is_file() {
        return Err(format!("Archive not found: {}", zip_path.display()));
    }
    let provided = out_dir.filter(|path| !path.as_os_str().is_empty());
    let (out_fs, out_display) = if let Some(path) = provided {
        (path.to_path_buf(), path.to_string_lossy().into_owned())
    } else {
        let zip_abs = python_abspath(zip_path);
        let parent = zip_abs
            .parent()
            .map(Path::to_path_buf)
            .unwrap_or_else(|| zip_abs.clone());
        (parent.clone(), parent.to_string_lossy().into_owned())
    };
    let target_root = python_abspath(&out_fs);
    std::fs::create_dir_all(&target_root).map_err(|error| error.to_string())?;

    let file = File::open(zip_path).map_err(|error| error.to_string())?;
    let mut archive = ZipArchive::new(file).map_err(zip_open_error)?;
    let mut count = 0usize;
    for index in 0..archive.len() {
        let mut member = archive.by_index(index).map_err(|error| error.to_string())?;
        if member.is_dir() {
            continue;
        }
        let name = member
            .name()
            .map_err(|error| error.to_string())?
            .into_owned();
        let destination = python_abspath(&target_root.join(&name));
        if !(destination == target_root || destination.starts_with(&target_root)) {
            return Err(format!("Refusing unsafe archive member: {name}"));
        }
        if let Some(parent) = destination.parent() {
            std::fs::create_dir_all(parent).map_err(|error| error.to_string())?;
        }
        let mut sink = File::create(&destination).map_err(|error| error.to_string())?;
        std::io::copy(&mut member, &mut sink).map_err(|error| error.to_string())?;
        count += 1;
    }

    log(&format!(
        "{PREFIX} Unpacked {count} file(s) into {out_display}"
    ));
    Ok(ZipStats {
        out_path: out_display,
        files: count,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Zip Utils page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
    Folder,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let pack_dir_entry = widget::<gtk::Entry>(builder, "pack_dir_entry")?;
    let pack_dir_btn = widget::<gtk::Button>(builder, "pack_dir_btn")?;
    let pack_out_entry = widget::<gtk::Entry>(builder, "pack_out_entry")?;
    let pack_out_btn = widget::<gtk::Button>(builder, "pack_out_btn")?;
    let pack_btn = widget::<gtk::Button>(builder, "pack_btn")?;
    let unpack_entry = widget::<gtk::Entry>(builder, "unpack_entry")?;
    let unpack_open_btn = widget::<gtk::Button>(builder, "unpack_open_btn")?;
    let unpack_out_entry = widget::<gtk::Entry>(builder, "unpack_out_entry")?;
    let unpack_out_btn = widget::<gtk::Button>(builder, "unpack_out_btn")?;
    let unpack_run_btn = widget::<gtk::Button>(builder, "unpack_run_btn")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;

    for entry in [
        &pack_dir_entry,
        &pack_out_entry,
        &unpack_entry,
        &unpack_out_entry,
    ] {
        add_drop_target(entry);
    }
    bind_file_chooser(
        &pack_dir_btn,
        &pack_dir_entry,
        window,
        ChooserMode::Folder,
        "Select Directory to Pack",
    );
    bind_file_chooser(
        &pack_out_btn,
        &pack_out_entry,
        window,
        ChooserMode::SaveFile,
        "Save Zip Archive",
    );
    bind_file_chooser(
        &unpack_open_btn,
        &unpack_entry,
        window,
        ChooserMode::OpenFile,
        "Select Zip Archive",
    );
    bind_file_chooser(
        &unpack_out_btn,
        &unpack_out_entry,
        window,
        ChooserMode::Folder,
        "Select Unpack Directory",
    );

    // The page has separate Pack and Unpack buttons and no visible progress
    // bar. A shared RunState still supplies the busy guard and log delivery.
    let state = RunState::new(gtk::Button::new(), gtk::ProgressBar::new());

    let pack_state = state.clone();
    let pack_result_view = result_textview.clone();
    let pack_log_view = log_textview.clone();
    let pack_dir_entry_for_click = pack_dir_entry.clone();
    let pack_out_entry_for_click = pack_out_entry.clone();
    pack_btn.connect_clicked(move |_| {
        let directory = pack_dir_entry_for_click.text().trim().to_string();
        if directory.is_empty() || !Path::new(&directory).is_dir() {
            append_log(
                &pack_log_view,
                &format!("{PREFIX} Error: select an existing directory."),
            );
            return;
        }
        let out_text = pack_out_entry_for_click.text().trim().to_string();
        let out_path = if out_text.is_empty() {
            None
        } else {
            Some(PathBuf::from(out_text))
        };
        append_log(&pack_log_view, &format!("{PREFIX} Packing {directory} ..."));

        let log_for_update = pack_log_view.clone();
        let log_for_done = pack_log_view.clone();
        let result_view = pack_result_view.clone();
        pack_state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                pack_directory(Path::new(&directory), out_path.as_deref(), &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Pack done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Zip Utils\n\nPacked: {} file(s)\nArchive: {}\n",
                            stats.files, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Zip Utils\n\nPack error:\n{error}\n"),
                    );
                }
            },
        );
    });

    let unpack_state = state.clone();
    let unpack_result_view = result_textview.clone();
    let unpack_log_view = log_textview.clone();
    let unpack_entry_for_click = unpack_entry.clone();
    let unpack_out_entry_for_click = unpack_out_entry.clone();
    unpack_run_btn.connect_clicked(move |_| {
        let archive = unpack_entry_for_click.text().trim().to_string();
        if archive.is_empty() || !Path::new(&archive).is_file() {
            append_log(
                &unpack_log_view,
                &format!("{PREFIX} Error: select an existing zip archive."),
            );
            return;
        }
        let out_text = unpack_out_entry_for_click.text().trim().to_string();
        let out_dir = if out_text.is_empty() {
            None
        } else {
            Some(PathBuf::from(out_text))
        };
        append_log(
            &unpack_log_view,
            &format!("{PREFIX} Unpacking {archive} ..."),
        );

        let log_for_update = unpack_log_view.clone();
        let log_for_done = unpack_log_view.clone();
        let result_view = unpack_result_view.clone();
        unpack_state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                unpack_archive(Path::new(&archive), out_dir.as_deref(), &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Unpack done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Zip Utils\n\nUnpacked: {} file(s)\nDirectory: {}\n",
                            stats.files, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Zip Utils\n\nUnpack error:\n{error}\n"),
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

fn bind_file_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    mode: ChooserMode,
    title: &'static str,
) {
    let entry = entry.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title(title);
        dialog.set_modal(true);
        let entry = entry.clone();
        let apply = move |file: gio::File| {
            if let Some(path) = file.path() {
                entry.set_text(&path.to_string_lossy());
            }
        };
        match mode {
            ChooserMode::OpenFile => {
                dialog.open(Some(&window), None::<&gio::Cancellable>, move |result| {
                    if let Ok(file) = result {
                        apply(file);
                    }
                });
            }
            ChooserMode::SaveFile => {
                dialog.save(Some(&window), None::<&gio::Cancellable>, move |result| {
                    if let Ok(file) = result {
                        apply(file);
                    }
                });
            }
            ChooserMode::Folder => {
                dialog.select_folder(Some(&window), None::<&gio::Cancellable>, move |result| {
                    if let Ok(file) = result {
                        apply(file);
                    }
                });
            }
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;
    use std::io::Write;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_root(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-zip-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn write_file(path: &Path, contents: &str) {
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent).unwrap();
        }
        std::fs::write(path, contents).unwrap();
    }

    fn zip_entries(path: &Path) -> Vec<String> {
        let file = File::open(path).unwrap();
        let mut archive = ZipArchive::new(file).unwrap();
        let mut names = Vec::new();
        for index in 0..archive.len() {
            let entry = archive.by_index(index).unwrap();
            names.push(entry.name().unwrap().into_owned());
        }
        names.sort();
        names
    }

    fn decode_hex(text: &str) -> Vec<u8> {
        fn nibble(byte: u8) -> u8 {
            match byte {
                b'0'..=b'9' => byte - b'0',
                b'a'..=b'f' => byte - b'a' + 10,
                b'A'..=b'F' => byte - b'A' + 10,
                _ => panic!("invalid hex digit"),
            }
        }
        let bytes = text.as_bytes();
        bytes
            .chunks(2)
            .map(|pair| (nibble(pair[0]) << 4) | nibble(pair[1]))
            .collect()
    }

    fn write_zip(path: &Path, entries: &[(&str, &str)]) {
        write_zip_with_compression(path, entries, CompressionMethod::Deflated);
    }

    fn write_zip_with_compression(
        path: &Path,
        entries: &[(&str, &str)],
        method: CompressionMethod,
    ) {
        let file = File::create(path).unwrap();
        let mut writer = ZipWriter::new(file);
        let options = SimpleFileOptions::default().compression_method(method);
        for (name, contents) in entries {
            writer.start_file(*name, options).unwrap();
            writer.write_all(contents.as_bytes()).unwrap();
        }
        writer.finish().unwrap();
    }

    #[test]
    fn pack_and_unpack_archives_match_python() {
        let root = temp_root("pack");
        let source = root.join("mydir");
        write_file(&source.join("a.txt"), "A\n");
        write_file(&source.join("sub").join("b.txt"), "B\n");
        write_file(&source.join("unicode-é.txt"), "U");
        std::fs::create_dir_all(source.join("empty")).unwrap();

        let mut logs = Vec::new();
        let stats =
            pack_directory(&source, None, &mut |message| logs.push(message.to_string())).unwrap();
        let default_archive = PathBuf::from(format!("{}.zip", source.to_string_lossy()));
        assert_eq!(stats.out_path, default_archive.to_string_lossy());
        assert_eq!(stats.files, 3);
        assert_eq!(
            logs,
            vec![format!(
                "[Zip] Packed 3 file(s) into {}",
                default_archive.display()
            )]
        );
        assert_eq!(
            zip_entries(&default_archive),
            vec![
                "mydir/a.txt".to_string(),
                "mydir/sub/b.txt".to_string(),
                "mydir/unicode-é.txt".to_string()
            ]
        );

        let out_dir = root.join("out");
        std::fs::create_dir_all(&out_dir).unwrap();
        let explicit = out_dir.join("custom.zip");
        let mut logs = Vec::new();
        let stats = pack_directory(&source, Some(&explicit), &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.out_path, explicit.to_string_lossy());
        assert_eq!(stats.files, 3);
        assert_eq!(
            logs,
            vec![format!(
                "[Zip] Packed 3 file(s) into {}",
                explicit.display()
            )]
        );
        assert_eq!(
            zip_entries(&explicit).into_iter().collect::<BTreeSet<_>>(),
            ["mydir/a.txt", "mydir/sub/b.txt", "mydir/unicode-é.txt"]
                .into_iter()
                .map(str::to_string)
                .collect::<BTreeSet<_>>()
        );

        let target = root.join("unpacked");
        let mut logs = Vec::new();
        let stats = unpack_archive(&explicit, Some(&target), &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.out_path, target.to_string_lossy());
        assert_eq!(stats.files, 3);
        assert_eq!(
            logs,
            vec![format!(
                "[Zip] Unpacked 3 file(s) into {}",
                target.display()
            )]
        );
        assert_eq!(
            std::fs::read_to_string(target.join("mydir").join("a.txt")).unwrap(),
            "A\n"
        );
        assert_eq!(
            std::fs::read_to_string(target.join("mydir").join("sub").join("b.txt")).unwrap(),
            "B\n"
        );
        assert_eq!(
            std::fs::read_to_string(target.join("mydir").join("unicode-é.txt")).unwrap(),
            "U"
        );

        let mut logs = Vec::new();
        let stats = unpack_archive(&explicit, None, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.out_path, out_dir.to_string_lossy());
        assert_eq!(stats.files, 3);
        assert_eq!(
            logs,
            vec![format!(
                "[Zip] Unpacked 3 file(s) into {}",
                out_dir.display()
            )]
        );
        assert!(out_dir.join("mydir").join("a.txt").is_file());

        let mut logs = Vec::new();
        let stats = pack_directory(&source, Some(Path::new("")), &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.out_path, default_archive.to_string_lossy());
        assert_eq!(stats.files, 3);
        let mut logs = Vec::new();
        let stats = unpack_archive(&explicit, Some(Path::new("")), &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.out_path, out_dir.to_string_lossy());
        assert_eq!(stats.files, 3);
        let _ = logs;

        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn pack_excludes_an_archive_written_inside_the_source_directory() {
        let root = temp_root("inside");
        let source = root.join("source");
        write_file(&source.join("a.txt"), "A");
        let archive = source.join("inside.zip");
        let mut logs = Vec::new();
        let stats = pack_directory(&source, Some(&archive), &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.files, 1);
        assert_eq!(zip_entries(&archive), vec!["source/a.txt".to_string()]);
        assert_eq!(
            logs,
            vec![format!("[Zip] Packed 1 file(s) into {}", archive.display())]
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn unpack_reads_stored_deflate_bzip2_and_lzma_archives() {
        let root = temp_root("compression");
        std::fs::create_dir_all(&root).unwrap();
        let methods = [
            ("stored", CompressionMethod::Stored),
            ("deflate", CompressionMethod::Deflated),
            ("bzip2", CompressionMethod::Bzip2),
        ];
        for (label, method) in methods {
            let archive = root.join(format!("{label}.zip"));
            write_zip_with_compression(&archive, &[("dir/file.txt", "DATA")], method);
            let target = root.join(label);
            let stats = unpack_archive(&archive, Some(&target), &mut |_| {}).unwrap();
            assert_eq!(stats.files, 1, "{label}");
            assert_eq!(
                std::fs::read_to_string(target.join("dir").join("file.txt")).unwrap(),
                "DATA",
                "{label}"
            );
        }

        // Produced by Python's zipfile with ZIP_LZMA. The zip crate can read
        // LZMA entries but cannot write them.
        let lzma_zip = decode_hex(
            "504b03043f0002000e00c52d9b5dd71e669b17000000040000000c0000006469722f66696c652e747874090405005d0000800000221046cd69a53c7ffffa6fe000504b01023f033f0002000e00c52d9b5dd71e669b17000000040000000c00000000000000000000008001000000006469722f66696c652e747874504b050600000000010001003a000000410000000000",
        );
        let archive = root.join("lzma.zip");
        std::fs::write(&archive, lzma_zip).unwrap();
        let target = root.join("lzma");
        let stats = unpack_archive(&archive, Some(&target), &mut |_| {}).unwrap();
        assert_eq!(stats.files, 1);
        assert_eq!(
            std::fs::read_to_string(target.join("dir").join("file.txt")).unwrap(),
            "DATA"
        );

        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn unsafe_members_are_refused_and_missing_inputs_are_reported() {
        let root = temp_root("errors");
        std::fs::create_dir_all(&root).unwrap();
        let archive = root.join("unsafe.zip");
        write_zip(&archive, &[("ok.txt", "OK"), ("../evil.txt", "EVIL")]);
        let target = root.join("safe");
        let mut logs = Vec::new();
        let error = unpack_archive(&archive, Some(&target), &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap_err();
        assert_eq!(error, "Refusing unsafe archive member: ../evil.txt");
        assert_eq!(logs, Vec::<String>::new());
        assert_eq!(
            std::fs::read_to_string(target.join("ok.txt")).unwrap(),
            "OK"
        );
        assert!(!root.join("evil.txt").exists());

        let absolute_member = format!("{}/abs-evil.txt", root.display());
        let absolute_archive = root.join("absolute.zip");
        write_zip(
            &absolute_archive,
            &[("ok.txt", "OK"), (absolute_member.as_str(), "EVIL")],
        );
        let absolute_target = root.join("safe-abs");
        let error =
            unpack_archive(&absolute_archive, Some(&absolute_target), &mut |_| {}).unwrap_err();
        assert_eq!(
            error,
            format!("Refusing unsafe archive member: {absolute_member}")
        );
        assert!(!root.join("abs-evil.txt").exists());

        let missing_dir = root.join("missing-dir");
        assert_eq!(
            pack_directory(&missing_dir, None, &mut |_| {}).unwrap_err(),
            format!("Directory not found: {}", missing_dir.display())
        );
        let missing_zip = root.join("missing.zip");
        assert_eq!(
            unpack_archive(&missing_zip, None, &mut |_| {}).unwrap_err(),
            format!("Archive not found: {}", missing_zip.display())
        );
        assert_eq!(
            pack_directory(&root, Some(&root), &mut |_| {}).unwrap_err(),
            "The archive cannot overwrite the directory."
        );

        let bad_zip = root.join("bad.zip");
        std::fs::write(&bad_zip, "not zip").unwrap();
        let bad_target = root.join("bad-out");
        assert_eq!(
            unpack_archive(&bad_zip, Some(&bad_target), &mut |_| {}).unwrap_err(),
            "File is not a zip file"
        );
        assert!(bad_target.is_dir());
        let _ = std::fs::remove_dir_all(root);
    }
}
