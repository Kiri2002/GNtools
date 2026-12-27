use std::path::{Path, PathBuf};

use gtk::gio;
use gtk::prelude::*;

use super::ncbi_utils;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ChooserMode {
    Open,
    Save,
    Folder,
}

fn directory_for_selection(path: &Path, mode: ChooserMode) -> Option<PathBuf> {
    match mode {
        ChooserMode::Folder => Some(path.to_path_buf()),
        ChooserMode::Open | ChooserMode::Save => path.parent().map(Path::to_path_buf),
    }
}

fn create_managed_dialog(title: &str) -> gtk::FileDialog {
    let dialog = gtk::FileDialog::new();
    dialog.set_title(title);
    dialog.set_modal(true);
    if let Some(initial) = ncbi_utils::last_directory() {
        if !initial.as_os_str().is_empty() {
            dialog.set_initial_folder(Some(&gio::File::for_path(&initial)));
        }
    }
    dialog
}

/// A plain custom dialog. Python's custom multi-file and loader dialogs do not
/// read or update `last_dir`; only the shared entry chooser does.
pub(crate) fn create_dialog(title: &str) -> gtk::FileDialog {
    let dialog = gtk::FileDialog::new();
    dialog.set_title(title);
    dialog.set_modal(true);
    dialog
}

pub(crate) fn remember_selection(file: &gio::File, mode: ChooserMode) {
    let Some(path) = file.path() else {
        return;
    };
    let Some(directory) = directory_for_selection(&path, mode) else {
        return;
    };
    let _ = ncbi_utils::save_last_directory(&directory);
}

fn apply_selection(entry: &gtk::Entry, file: &gio::File, mode: ChooserMode) {
    if let Some(path) = file.path() {
        entry.set_text(&path.to_string_lossy());
    }
    remember_selection(file, mode);
}

pub(crate) fn bind_entry_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    mode: ChooserMode,
    title: &'static str,
) {
    let entry = entry.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = create_managed_dialog(title);
        let entry = entry.clone();
        match mode {
            ChooserMode::Open => {
                dialog.open(Some(&window), None::<&gio::Cancellable>, move |result| {
                    if let Ok(file) = result {
                        apply_selection(&entry, &file, mode);
                    }
                });
            }
            ChooserMode::Save => {
                dialog.save(Some(&window), None::<&gio::Cancellable>, move |result| {
                    if let Ok(file) = result {
                        apply_selection(&entry, &file, mode);
                    }
                });
            }
            ChooserMode::Folder => {
                dialog.select_folder(Some(&window), None::<&gio::Cancellable>, move |result| {
                    if let Ok(file) = result {
                        apply_selection(&entry, &file, mode);
                    }
                });
            }
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn remembers_file_parent_for_files_and_folder_itself_for_directories() {
        assert_eq!(
            directory_for_selection(Path::new("/tmp/example/input.fa"), ChooserMode::Open),
            Some(PathBuf::from("/tmp/example"))
        );
        assert_eq!(
            directory_for_selection(Path::new("/tmp/example/out.fa"), ChooserMode::Save),
            Some(PathBuf::from("/tmp/example"))
        );
        assert_eq!(
            directory_for_selection(Path::new("/tmp/example"), ChooserMode::Folder),
            Some(PathBuf::from("/tmp/example"))
        );
    }
}
