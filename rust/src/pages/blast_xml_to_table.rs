use std::cell::RefCell;
use std::fs;
use std::path::Path;
use std::rc::Rc;

use gtk::gio;
use gtk::prelude::*;

use super::RunState;
use super::blast_defaults::head_lines;
use super::blast_xml;

const TOOL_LABEL: &str = "BlastXmlTable";

#[derive(Debug)]
struct TableStats {
    out_path: String,
    rows: usize,
}

fn widget<T: IsA<gtk::glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("BLASTXML to Table page is missing widget #{name}"))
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

fn dirname_python(text: &str) -> String {
    match text.rfind('/') {
        Some(0) => "/".to_string(),
        Some(index) => text[..index].to_string(),
        None => String::new(),
    }
}

fn basename_python(text: &str) -> String {
    text.rsplit('/').next().unwrap_or("").to_string()
}

fn python_split_ext(text: &str) -> (String, String) {
    let separator = text.rfind('/').map(|index| index + 1).unwrap_or(0);
    let base = &text[separator..];
    if let Some(dot) = base.rfind('.') {
        if dot > 0 {
            let split = separator + dot;
            return (text[..split].to_string(), text[split..].to_string());
        }
    }
    (text.to_string(), String::new())
}

fn default_output_path(in_path: &str) -> String {
    let directory = dirname_python(in_path);
    let directory = if directory.is_empty() {
        ".".to_string()
    } else {
        directory
    };
    let basename = basename_python(in_path);
    let stem = python_split_ext(&basename).0;
    Path::new(&directory)
        .join(format!("{stem}_blast.tsv"))
        .to_string_lossy()
        .into_owned()
}

fn convert_xml(
    in_path: &str,
    out_path: &str,
    log: &mut dyn FnMut(&str),
) -> Result<TableStats, String> {
    let bytes = fs::read(in_path).map_err(|error| error.to_string())?;
    let xml = blast_xml::parse(&bytes)?;
    let (table, rows) = xml.blast_table()?;
    fs::write(out_path, table.as_bytes()).map_err(|error| error.to_string())?;
    log(&format!(
        "[BlastXML] blast table written to {out_path} ({rows} row{})",
        if rows == 1 { "" } else { "s" }
    ));
    Ok(TableStats {
        out_path: out_path.to_string(),
        rows,
    })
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

fn attach_drop_target(entry: &gtk::Entry, is_output: bool) {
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
        if path.is_dir() && !is_output {
            return false;
        }
        drop_entry.set_text(&path.to_string_lossy());
        true
    });
    entry.add_controller(target);
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_xml_entry")?;
    let input_button = widget::<gtk::Button>(builder, "input_xml_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_table_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_table_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(
        &input_button,
        &input_entry,
        window,
        false,
        "Select BLAST XML File",
    );
    bind_file_chooser(&output_button, &output_entry, window, true, "Save Table");
    attach_drop_target(&input_entry, false);
    attach_drop_target(&output_entry, true);

    let auto_output = Rc::new(RefCell::new(String::new()));
    {
        let input_entry_changed = input_entry.clone();
        let output_entry_changed = output_entry.clone();
        let auto_output_changed = auto_output.clone();
        input_entry.connect_changed(move |_| {
            let in_path = input_entry_changed.text().trim().to_string();
            if in_path.is_empty() || !Path::new(&in_path).is_file() {
                return;
            }
            let default_output = default_output_path(&in_path);
            let current = output_entry_changed.text().trim().to_string();
            if current.is_empty() || current == *auto_output_changed.borrow() {
                output_entry_changed.set_text(&default_output);
                *auto_output_changed.borrow_mut() = default_output;
            }
        });
    }

    let run_state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let in_path = input_entry.text().trim().to_string();
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_view,
                &format!(
                    "[{TOOL_LABEL}] Error: BLAST XML file not found: {}",
                    if in_path.is_empty() {
                        "(not set)"
                    } else {
                        &in_path
                    }
                ),
            );
            return;
        }
        let mut out_path = output_entry.text().trim().to_string();
        if out_path.is_empty() || Path::new(&out_path).is_dir() {
            out_path = default_output_path(&in_path);
        }
        append_log(
            &log_view,
            &format!(
                "[{TOOL_LABEL}] Starting: {in_path} (Blast+ tabular) -> {out_path}"
            ),
        );
        let result_view_for_done = result_view.clone();
        let log_view_for_update = log_view.clone();
        let log_view_for_done = log_view.clone();
        let in_path_for_worker = in_path.clone();
        let out_path_for_worker = out_path.clone();
        run_state.run_with_logs(
            move |logs| {
                convert_xml(
                    &in_path_for_worker,
                    &out_path_for_worker,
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
                        &format!("# BLASTXML to Table\n\nError:\n{error}\n"),
                    );
                }
                Ok(stats) => {
                    append_log(
                        &log_view_for_done,
                        &format!("[{TOOL_LABEL}] Finished: {} row(s).", stats.rows),
                    );
                    append_log(
                        &log_view_for_done,
                        &format!("[{TOOL_LABEL}] Output: {}", stats.out_path),
                    );
                    let preview =
                        head_lines(Path::new(&stats.out_path), 500);
                    set_result(
                        &result_view_for_done,
                        &format!(
                            "# BLASTXML to Table\nInput: {in_path}\nFormat: BLAST tabular (outfmt 6)\nOutput: {}\nRows: {}\n\n{preview}",
                            stats.out_path, stats.rows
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

    #[test]
    fn default_output_paths_match_python() {
        assert_eq!(default_output_path("foo.xml"), "./foo_blast.tsv");
        assert_eq!(default_output_path("dir/foo.xml"), "dir/foo_blast.tsv");
        assert_eq!(
            default_output_path("/tmp/foo.bar.xml"),
            "/tmp/foo.bar_blast.tsv"
        );
        assert_eq!(default_output_path("foo"), "./foo_blast.tsv");
        assert_eq!(dirname_python("foo.xml"), "");
        assert_eq!(dirname_python("dir/foo.xml"), "dir");
        assert_eq!(basename_python("dir/foo.xml"), "foo.xml");
    }
}
