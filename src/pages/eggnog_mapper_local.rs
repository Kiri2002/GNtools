use std::cell::{Cell, RefCell};
use std::fs;
use std::path::Path;
use std::rc::Rc;
use std::sync::atomic::AtomicBool;
use std::sync::{Arc, mpsc};

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::blast_defaults::max_threads;
use super::eggnog_annotation::{
    AnnotationRunStats, EggnogStatusUi, config_db_dir, default_emapper_path_display,
    find_emapper_executable, normalize_path, persist_db_dir, run_eggnog_annotation,
};
use super::eggnog_helper::{EggnogHelperStats, eggnog_helper};
use super::go_annotation::wire_db_controls;

const PREFIX: &str = "[EggNOG]";
const RESULT_PREVIEW_LIMIT: usize = 200_000;

struct LocalOutcome {
    mapper: AnnotationRunStats,
    helper: Option<EggnogHelperStats>,
    helper_error: Option<String>,
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("eggNOG-mapper local page is missing widget #{name}"))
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

fn format_general(value: f64) -> String {
    if value == 0.0 {
        return "0".to_string();
    }
    let absolute = value.abs();
    if (1e-4..1e6).contains(&absolute) {
        value.to_string()
    } else {
        format!("{value:e}")
    }
}

fn preview_with_note(path: &str) -> String {
    let Ok(bytes) = fs::read(path) else {
        return String::new();
    };
    let text = String::from_utf8_lossy(&bytes);
    let mut preview: String = text.chars().take(RESULT_PREVIEW_LIMIT + 1).collect();
    if preview.chars().count() > RESULT_PREVIEW_LIMIT {
        preview = preview.chars().take(RESULT_PREVIEW_LIMIT).collect();
        preview.push_str(
            "\n[Preview truncated at 200000 characters; open the output file for the full table.]",
        );
    }
    preview
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let output_dir_entry = widget::<gtk::Entry>(builder, "output_dir_entry")?;
    let output_dir_btn = widget::<gtk::Button>(builder, "output_dir_btn")?;
    let output_prefix_entry = widget::<gtk::Entry>(builder, "output_prefix_entry")?;
    let cpu_spin = widget::<gtk::SpinButton>(builder, "cpu_spin")?;
    let evalue_entry = widget::<gtk::Entry>(builder, "evalue_entry")?;
    let auto_parse_check = widget::<gtk::CheckButton>(builder, "auto_parse_check")?;
    let db_dir_entry = widget::<gtk::Entry>(builder, "db_dir_entry")?;
    let db_dir_btn = widget::<gtk::Button>(builder, "db_dir_btn")?;
    let install_btn = widget::<gtk::Button>(builder, "install_db_button")?;
    let check_status_btn = widget::<gtk::Button>(builder, "check_status_button")?;
    let mapper_status_label = widget::<gtk::Label>(builder, "mapper_status_label")?;
    let db_status_label = widget::<gtk::Label>(builder, "db_status_label")?;
    let db_version_label = widget::<gtk::Label>(builder, "db_version_label")?;
    let latest_label = widget::<gtk::Label>(builder, "latest_label")?;
    let stop_button = widget::<gtk::Button>(builder, "stop_button")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &input_btn,
        &input_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Protein FASTA",
    );
    super::file_chooser::bind_entry_chooser(
        &output_dir_btn,
        &output_dir_entry,
        window,
        super::file_chooser::ChooserMode::Folder,
        "Select Output Directory",
    );
    super::file_chooser::bind_entry_chooser(
        &db_dir_btn,
        &db_dir_entry,
        window,
        super::file_chooser::ChooserMode::Folder,
        "Select eggNOG Database Folder",
    );
    {
        let entry = input_entry.clone();
        crate::file_drop::attach_file_drop_target(&input_entry, move |files| {
            let Some(path) = files.into_iter().next().and_then(|file| file.path()) else {
                return false;
            };
            if path.is_dir() {
                return false;
            }
            entry.set_text(&path.to_string_lossy());
            true
        });
    }
    {
        let entry = output_dir_entry.clone();
        crate::file_drop::attach_file_drop_target(&output_dir_entry, move |files| {
            let Some(path) = files.into_iter().next().and_then(|file| file.path()) else {
                return false;
            };
            let directory = if path.is_dir() {
                path
            } else {
                path.parent().map(Path::to_path_buf).unwrap_or(path)
            };
            entry.set_text(&directory.to_string_lossy());
            true
        });
    }
    stop_button.set_sensitive(false);
    cpu_spin.set_value(max_threads() as f64);

    let status_ui = EggnogStatusUi::new(
        mapper_status_label,
        db_status_label,
        db_version_label,
        latest_label,
    );
    db_dir_entry.set_text(&config_db_dir());
    {
        let auto_output_dir = Rc::new(RefCell::new(String::new()));
        let updating = Rc::new(Cell::new(false));
        let entry = input_entry.clone();
        let output = output_dir_entry.clone();
        let auto_for_output = auto_output_dir.clone();
        let updating_for_output = updating.clone();
        output_dir_entry.connect_changed(move |_| {
            if !updating_for_output.get() {
                *auto_for_output.borrow_mut() = String::new();
            }
        });
        let auto_for_input = auto_output_dir;
        let updating_for_input = updating;
        entry.clone().connect_changed(move |_| {
            let path = entry.text().trim().to_string();
            if path.is_empty() || !Path::new(&path).is_file() {
                return;
            }
            let absolute = normalize_path(&path);
            let default_dir = absolute
                .parent()
                .map(|parent| parent.to_string_lossy().into_owned())
                .unwrap_or_else(|| ".".to_string());
            let current = output.text().trim().to_string();
            if current.is_empty() || current == *auto_for_input.borrow() {
                updating_for_input.set(true);
                output.set_text(&default_dir);
                updating_for_input.set(false);
                *auto_for_input.borrow_mut() = default_dir;
            }
        });
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    let cancel_slot: Rc<RefCell<Option<Arc<AtomicBool>>>> = Rc::new(RefCell::new(None));
    wire_db_controls(
        &install_btn,
        &check_status_btn,
        &stop_button,
        &db_dir_entry,
        &status_ui,
        &state,
        &cancel_slot,
        &log_textview,
        &result_textview,
    );

    {
        let state = state.clone();
        let input_entry = input_entry.clone();
        let output_dir_entry = output_dir_entry.clone();
        let output_prefix_entry = output_prefix_entry.clone();
        let cpu_spin = cpu_spin.clone();
        let evalue_entry = evalue_entry.clone();
        let auto_parse_check = auto_parse_check.clone();
        let db_dir_entry = db_dir_entry.clone();
        let install_btn = install_btn.clone();
        let check_status_btn = check_status_btn.clone();
        let stop_button = stop_button.clone();
        let log_view = log_textview.clone();
        let cancel_slot = cancel_slot.clone();
        run_button.connect_clicked(move |_| {
            if state.is_busy() {
                return;
            }
            let input = input_entry.text().trim().to_string();
            if input.is_empty() || !Path::new(&input).is_file() {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Error: set a valid protein FASTA file."),
                );
                return;
            }
            let mut out_dir = output_dir_entry.text().trim().to_string();
            if out_dir.is_empty() {
                out_dir = normalize_path(&input)
                    .parent()
                    .map(|parent| parent.to_string_lossy().into_owned())
                    .unwrap_or_else(|| ".".to_string());
            }
            if Path::new(&out_dir).exists() && !Path::new(&out_dir).is_dir() {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Error: output path is a file: {out_dir}"),
                );
                return;
            }
            let prefix = output_prefix_entry.text().trim().to_string();
            if prefix.is_empty() {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Error: set an output prefix (-o)."),
                );
                return;
            }
            if prefix.contains('/')
                || prefix.contains('\\')
                || prefix == "."
                || prefix == ".."
            {
                append_log(
                    &log_view,
                    &format!(
                        "{PREFIX} Error: output prefix must be a file name, not a path."
                    ),
                );
                return;
            }
            let evalue_text = {
                let value = evalue_entry.text().trim().to_string();
                if value.is_empty() {
                    "0.001".to_string()
                } else {
                    value
                }
            };
            let evalue: f64 = match evalue_text.parse::<f64>() {
                Ok(value) if value.is_finite() => value,
                _ => {
                    append_log(
                        &log_view,
                        &format!("{PREFIX} Error: invalid E-value: {evalue_text}"),
                    );
                    return;
                }
            };
            if evalue <= 0.0 {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Error: E-value must be greater than 0."),
                );
                return;
            }
            let cpu = (cpu_spin.value() as usize).max(1);
            let db_dir = normalize_path(&db_dir_entry.text().trim())
                .to_string_lossy()
                .into_owned();
            if db_dir.is_empty() || !Path::new(&db_dir).is_dir() {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Error: database folder not found: {db_dir}"),
                );
                return;
            }
            let Some(emapper_bin) = find_emapper_executable() else {
                append_log(
                    &log_view,
                    &format!(
                        "{PREFIX} Error: eggNOG-mapper was not found. Expected {} or emapper.py on PATH.",
                        default_emapper_path_display()
                    ),
                );
                return;
            };
            let auto_parse = auto_parse_check.is_active();
            if let Err(error) = fs::create_dir_all(&out_dir) {
                append_log(
                    &log_view,
                    &format!(
                        "{PREFIX} Error: cannot create output directory: {error}"
                    ),
                );
                return;
            }
            if let Err(error) = persist_db_dir(&db_dir) {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Could not save database folder in config: {error}"),
                );
            }
            let output_base = Path::new(&out_dir).join(&prefix);
            append_log(
                &log_view,
                &format!(
                    "{PREFIX} Starting: {input} -> {}.emapper.annotations (CPU={cpu}, E-value={evalue_text})",
                    output_base.to_string_lossy()
                ),
            );
            install_btn.set_sensitive(false);
            check_status_btn.set_sensitive(false);
            let cancel = Arc::new(AtomicBool::new(false));
            *cancel_slot.borrow_mut() = Some(cancel.clone());
            stop_button.set_sensitive(true);
            let input_for_worker = input.clone();
            let output_base_for_worker = output_base.to_string_lossy().into_owned();
            let out_dir_for_worker = out_dir.clone();
            let db_for_worker = db_dir.clone();
            let emapper_for_worker = emapper_bin.clone();
            let log_for_update = log_textview.clone();
            let log_for_done = log_textview.clone();
            let result_view = result_textview.clone();
            let install_button = install_btn.clone();
            let check_button = check_status_btn.clone();
            let stop_button_for_done = stop_button.clone();
            let cancel_slot_for_done = cancel_slot.clone();
            let input_for_done = input.clone();
            state.run_with_logs(
                move |logs: mpsc::Sender<String>| {
                    let mapper = {
                        let mut emit = |message: &str| {
                            let converted =
                                if let Some(rest) = message.strip_prefix("[GOAnno]") {
                                    format!("[EggNOG]{rest}")
                                } else {
                                    message.to_string()
                                };
                            let _ = logs.send(converted);
                        };
                        run_eggnog_annotation(
                            Path::new(&input_for_worker),
                            &output_base_for_worker,
                            &["tsv".to_string()],
                            &db_for_worker,
                            &emapper_for_worker,
                            Some(&cancel),
                            &mut emit,
                            Some(cpu),
                            Some(evalue),
                        )?
                    };
                    let mut helper = None;
                    let mut helper_error = None;
                    if auto_parse {
                        let annotations_path = mapper.annotations_path.clone().unwrap_or_default();
                        match eggnog_helper(
                            Path::new(&annotations_path),
                            Path::new(&out_dir_for_worker),
                            &mut |message| {
                                let _ = logs.send(message.to_string());
                            },
                        ) {
                            Ok(stats) => helper = Some(stats),
                            Err(error) => helper_error = Some(error),
                        }
                    }
                    Ok(LocalOutcome {
                        mapper,
                        helper,
                        helper_error,
                    })
                },
                move |message| append_log(&log_for_update, &message),
                move |outcome| {
                    install_button.set_sensitive(true);
                    check_button.set_sensitive(true);
                    stop_button_for_done.set_sensitive(false);
                    *cancel_slot_for_done.borrow_mut() = None;
                    match outcome {
                        Ok(result) => {
                            let mapper = result.mapper;
                            let helper = result.helper;
                            let helper_error = result.helper_error;
                            append_log(
                                &log_for_done,
                                &format!(
                                    "{PREFIX} Finished: {} annotated query row(s) -> {}",
                                    mapper.rows,
                                    mapper.annotations_path.as_deref().unwrap_or("")
                                ),
                            );
                            let mut lines = vec![
                                "# eggNOG-mapper (local)".to_string(),
                                format!("Input: {input_for_done}"),
                                format!("Input type: {}", mapper.input_type),
                                format!("CPU threads: {cpu}"),
                                format!("E-value: {}", format_general(evalue)),
                            ];
                            if mapper.translated > 0 {
                                lines.push(format!(
                                    "Translated nucleotide/CDS records: {} (standard genetic code table). Translation may be incorrect; use protein FASTA for reliable results.",
                                    mapper.translated
                                ));
                            }
                            if mapper.internal_stops > 0 {
                                lines.push(format!(
                                    "Internal stop codons replaced with X: {}",
                                    mapper.internal_stops
                                ));
                            }
                            lines.push(format!(
                                "Database: {} (version {})",
                                mapper.db_path,
                                mapper.db_version.as_deref().unwrap_or("unknown")
                            ));
                            if let Some(version) = &mapper.mapper_version {
                                lines.push(format!("eggNOG-mapper: {version}"));
                            }
                            lines.push(format!(
                                "Output: {}",
                                mapper.annotations_path.as_deref().unwrap_or("")
                            ));
                            lines.push(format!("Annotation rows: {}", mapper.rows));
                            if let Some(helper) = &helper {
                                lines.push(format!(
                                    "Helper tables: {} record(s)",
                                    helper.records
                                ));
                                for (name, path) in &helper.files {
                                    lines.push(format!("  {name}: {path}"));
                                }
                            } else if let Some(error) = &helper_error {
                                lines.push(format!("Helper tables failed: {error}"));
                                append_log(
                                    &log_for_done,
                                    &format!(
                                        "{PREFIX} Warning: Helper tables were not written: {error}"
                                    ),
                                );
                            }
                            lines.push(String::new());
                            let preview = mapper
                                .preview_path
                                .as_deref()
                                .map(preview_with_note)
                                .unwrap_or_default();
                            set_result(
                                &result_view,
                                &format!("{}\n\n{preview}", lines.join("\n")),
                            );
                        }
                        Err(error) => {
                            append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                            set_result(
                                &result_view,
                                &format!("# eggNOG-mapper (local)\n\nError:\n{error}\n"),
                            );
                        }
                    }
                },
            );
        });
    }

    status_ui.refresh(db_dir_entry.text().trim().to_string(), false);
    let page_root = widget::<gtk::Widget>(builder, "page_root")?;
    let first_map = Rc::new(Cell::new(true));
    let map_db_dir_entry = db_dir_entry.clone();
    let map_status_ui = status_ui.clone();
    page_root.connect_map(move |_| {
        if first_map.replace(false) {
            return;
        }
        map_status_ui.refresh_local(map_db_dir_entry.text().trim().to_string());
    });
    Ok(())
}
