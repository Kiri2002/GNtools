use std::path::{Path, PathBuf};

use gtk::gio;
use gtk::prelude::*;

use super::RunState;
use super::blast_defaults::{RESULT_PREVIEW_LINES, head_lines, max_threads};
use super::blast_reciprocal::{best_id_converter, default_output_prefix};

const TOOL_LABEL: &str = "BestIDConverter";

fn widget<T: IsA<gtk::glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("The Best ID Converter page is missing widget #{name}"))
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
    let query_entry = widget::<gtk::Entry>(builder, "query_fasta_entry")?;
    let query_button = widget::<gtk::Button>(builder, "query_fasta_btn")?;
    let subject_entry = widget::<gtk::Entry>(builder, "subject_fasta_entry")?;
    let subject_button = widget::<gtk::Button>(builder, "subject_fasta_btn")?;
    let prefix_entry = widget::<gtk::Entry>(builder, "output_prefix_entry")?;
    let prefix_button = widget::<gtk::Button>(builder, "output_prefix_btn")?;
    let diamond_check = widget::<gtk::CheckButton>(builder, "use_diamond_check")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    diamond_check.set_active(false);
    diamond_check.set_sensitive(false);
    diamond_check.set_tooltip_text(Some(
        "DIAMOND mode is unavailable in the Rust port; BLAST runs through LOSAT in-process.",
    ));
    bind_file_chooser(
        &query_button,
        &query_entry,
        window,
        false,
        "Select Query Protein FASTA",
    );
    bind_file_chooser(
        &subject_button,
        &subject_entry,
        window,
        false,
        "Select Subject Protein FASTA",
    );
    bind_file_chooser(
        &prefix_button,
        &prefix_entry,
        window,
        true,
        "Set Output File Prefix",
    );
    attach_drop_target(&query_entry, false);
    attach_drop_target(&subject_entry, false);
    attach_drop_target(&prefix_entry, true);

    let run_state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let query = query_entry.text().trim().to_string();
        let subject = subject_entry.text().trim().to_string();
        let mut prefix = prefix_entry.text().trim().to_string();
        if query.is_empty() || !Path::new(&query).is_file() {
            append_log(
                &log_view,
                &format!(
                    "[{TOOL_LABEL}] Error: query protein FASTA not found: {}",
                    if query.is_empty() {
                        "(not set)"
                    } else {
                        &query
                    }
                ),
            );
            return;
        }
        if subject.is_empty() || !Path::new(&subject).is_file() {
            append_log(
                &log_view,
                &format!(
                    "[{TOOL_LABEL}] Error: subject protein FASTA not found: {}",
                    if subject.is_empty() {
                        "(not set)"
                    } else {
                        &subject
                    }
                ),
            );
            return;
        }
        if prefix.is_empty() {
            prefix = default_output_prefix(&query, ".bestID");
        }
        if diamond_check.is_active() {
            append_log(
                &log_view,
                &format!(
                    "[{TOOL_LABEL}] Error: DIAMOND mode is unavailable in the Rust port; BLAST runs through LOSAT in-process."
                ),
            );
            return;
        }
        append_log(
            &log_view,
            &format!("[{TOOL_LABEL}] Starting: {query} vs {subject} -> {prefix}"),
        );
        let threads = max_threads();
        let query_for_worker = PathBuf::from(&query);
        let subject_for_worker = PathBuf::from(&subject);
        let prefix_for_worker = prefix.clone();
        let query_for_done = query.clone();
        let subject_for_done = subject.clone();
        let result_view_for_done = result_view.clone();
        let log_view_for_update = log_view.clone();
        let log_view_for_done = log_view.clone();
        run_state.run_with_logs(
            move |logs| {
                best_id_converter(
                    &query_for_worker,
                    &subject_for_worker,
                    &prefix_for_worker,
                    threads,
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
                        &format!("# The Best ID Converter\n\nError:\n{error}\n"),
                    );
                }
                Ok(stats) => {
                    if stats.status != "SUCCESS" {
                        let message = if stats.error.is_empty() {
                            stats.status.clone()
                        } else {
                            stats.error.clone()
                        };
                        append_log(
                            &log_view_for_done,
                            &format!("[{TOOL_LABEL}] Failed: {message}"),
                        );
                        set_result(
                            &result_view_for_done,
                            &format!(
                                "# The Best ID Converter\nStatus: {}\nError: {message}\n",
                                stats.status
                            ),
                        );
                        return;
                    }
                    append_log(
                        &log_view_for_done,
                        &format!(
                            "[{TOOL_LABEL}] Finished: {} row(s).",
                            stats.id_converted_rows
                        ),
                    );
                    append_log(
                        &log_view_for_done,
                        &format!(
                            "[{TOOL_LABEL}] Output: {}",
                            stats.id_converted_path
                        ),
                    );
                    let preview = head_lines(
                        Path::new(&stats.id_converted_path),
                        RESULT_PREVIEW_LINES,
                    );
                    set_result(
                        &result_view_for_done,
                        &format!(
                            "# The Best ID Converter\nQuery: {query_for_done}\nSubject: {subject_for_done}\nMode: {}\nOutput prefix: {}\nReciprocal hits: {}\n\nOutput files:\n  {}\n\nResult preview (first 500 lines):\n{preview}\n  {}\n",
                            if stats.use_diamond {
                                "DIAMOND"
                            } else {
                                "BLAST"
                            },
                            stats.out_prefix,
                            stats.hit_count,
                            stats.id_converted_path,
                            stats.mapping_table
                        ),
                    );
                }
            },
        );
    });
    Ok(())
}
