use std::cell::{Cell, RefCell};
use std::fs;
use std::path::Path;
use std::rc::Rc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, mpsc};

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::eggnog_annotation::{
    AnnotationRunStats, EggnogStatusUi, OUTPUT_SUFFIXES, RECOGNIZED_SUFFIXES, config_db_dir,
    default_emapper_path_display, expand_tilde_path, find_downloader_executable,
    find_emapper_executable, input_output_base, inspect_database, install_eggnog_database,
    normalize_path, persist_db_dir, run_eggnog_annotation,
};
use super::python_stem::{python_basename, python_splitext};

const PREFIX: &str = "[GOAnno]";
const RESULT_PREVIEW_LIMIT: usize = 200_000;

#[derive(Clone)]
struct OutputUi {
    entry: gtk::Entry,
    suffix_label: gtk::Label,
    tsv_check: gtk::CheckButton,
    gff_check: gtk::CheckButton,
    bg_check: gtk::CheckButton,
    auto_base: Rc<RefCell<String>>,
    updating: Rc<Cell<bool>>,
}

impl OutputUi {
    fn new(
        entry: gtk::Entry,
        suffix_label: gtk::Label,
        tsv_check: gtk::CheckButton,
        gff_check: gtk::CheckButton,
        bg_check: gtk::CheckButton,
    ) -> Self {
        Self {
            entry,
            suffix_label,
            tsv_check,
            gff_check,
            bg_check,
            auto_base: Rc::new(RefCell::new(String::new())),
            updating: Rc::new(Cell::new(false)),
        }
    }

    fn selected_formats(&self) -> Vec<String> {
        let mut formats = Vec::new();
        if self.tsv_check.is_active() {
            formats.push("tsv".to_string());
        }
        if self.gff_check.is_active() {
            formats.push("gff".to_string());
        }
        if self.bg_check.is_active() {
            formats.push("bg".to_string());
        }
        formats
    }

    fn split(&self, text: &str) -> (String, String, String) {
        let text = text.trim();
        if text.is_empty() {
            return (String::new(), String::new(), "empty".to_string());
        }
        if text == *self.auto_base.borrow() {
            return (text.to_string(), String::new(), "none".to_string());
        }
        let expanded = expand_tilde_path(text);
        if expanded.is_dir() {
            return (
                expanded.to_string_lossy().into_owned(),
                String::new(),
                "directory".to_string(),
            );
        }
        let lower = text.to_ascii_lowercase();
        for suffix in RECOGNIZED_SUFFIXES {
            if lower.ends_with(suffix) {
                let split_at = text.len() - suffix.len();
                return (
                    text[..split_at].to_string(),
                    text[split_at..].to_string(),
                    "recognized".to_string(),
                );
            }
        }
        let basename = python_basename(text);
        let (_stem, extension) = python_splitext(basename);
        if !extension.is_empty() {
            let split_at = text.len() - extension.len();
            return (
                text[..split_at].to_string(),
                extension.to_string(),
                "unsupported".to_string(),
            );
        }
        (text.to_string(), String::new(), "none".to_string())
    }

    fn update(&self) {
        let formats = self.selected_formats();
        let text = if formats.is_empty() {
            "(no output selected)".to_string()
        } else {
            formats
                .iter()
                .filter_map(|name| {
                    OUTPUT_SUFFIXES
                        .iter()
                        .find(|(key, _)| key == name)
                        .map(|(_, suffix)| *suffix)
                })
                .collect::<Vec<_>>()
                .join(" ")
        };
        let (_, typed_suffix, typed_state) = self.split(&self.entry.text());
        let color = if !typed_suffix.is_empty() && typed_state == "recognized" {
            "#26a269"
        } else if !typed_suffix.is_empty() && typed_state == "unsupported" {
            "#c01c28"
        } else {
            "#3584e4"
        };
        self.suffix_label.set_markup(&format!(
            "<span foreground=\"{color}\">{}</span>",
            glib::markup_escape_text(&text)
        ));
    }

    fn output_base(&self, input_path: &str) -> String {
        let (typed_base, _suffix, state) = self.split(&self.entry.text());
        let default_base = input_output_base(input_path);
        let base = if typed_base.is_empty() {
            default_base.clone()
        } else if state == "directory" {
            Path::new(&typed_base)
                .join(python_basename(&default_base))
                .to_string_lossy()
                .into_owned()
        } else {
            typed_base
        };
        normalize_path(&base).to_string_lossy().into_owned()
    }
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GO Annotation page is missing widget #{name}"))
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

fn preview_file(path: &str, limit: usize) -> String {
    let Ok(bytes) = fs::read(path) else {
        return String::new();
    };
    String::from_utf8_lossy(&bytes)
        .chars()
        .take(limit)
        .collect()
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let db_dir_entry = widget::<gtk::Entry>(builder, "db_dir_entry")?;
    let db_dir_btn = widget::<gtk::Button>(builder, "db_dir_btn")?;
    let install_btn = widget::<gtk::Button>(builder, "install_db_button")?;
    let check_status_btn = widget::<gtk::Button>(builder, "check_status_button")?;
    let mapper_status_label = widget::<gtk::Label>(builder, "mapper_status_label")?;
    let db_status_label = widget::<gtk::Label>(builder, "db_status_label")?;
    let db_version_label = widget::<gtk::Label>(builder, "db_version_label")?;
    let latest_label = widget::<gtk::Label>(builder, "latest_label")?;
    let outfmt_tsv_check = widget::<gtk::CheckButton>(builder, "outfmt_tsv_check")?;
    let outfmt_gff_check = widget::<gtk::CheckButton>(builder, "outfmt_gff_check")?;
    let outfmt_bg_check = widget::<gtk::CheckButton>(builder, "outfmt_bg_check")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_suffix_label = widget::<gtk::Label>(builder, "output_suffix_label")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let stop_button = widget::<gtk::Button>(builder, "stop_button")?;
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
        &db_dir_btn,
        &db_dir_entry,
        window,
        super::file_chooser::ChooserMode::Folder,
        "Select eggNOG Database Folder",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save GO Annotation",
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
        let entry = output_entry.clone();
        crate::file_drop::attach_file_drop_target(&output_entry, move |files| {
            let Some(path) = files.into_iter().next().and_then(|file| file.path()) else {
                return false;
            };
            entry.set_text(&path.to_string_lossy());
            true
        });
    }
    stop_button.set_sensitive(false);

    let output_ui = OutputUi::new(
        output_entry.clone(),
        output_suffix_label.clone(),
        outfmt_tsv_check.clone(),
        outfmt_gff_check.clone(),
        outfmt_bg_check.clone(),
    );
    {
        let ui = output_ui.clone();
        let input_for_changed = input_entry.clone();
        input_entry.connect_changed(move |_| {
            let input = input_for_changed.text().trim().to_string();
            if input.is_empty() || !Path::new(&input).is_file() {
                ui.update();
                return;
            }
            let default_base = input_output_base(&input);
            let current = ui.entry.text().trim().to_string();
            if current.is_empty() || current == *ui.auto_base.borrow() {
                ui.updating.set(true);
                ui.entry.set_text(&default_base);
                ui.updating.set(false);
                *ui.auto_base.borrow_mut() = default_base;
            }
            ui.update();
        });
    }
    {
        let ui = output_ui.clone();
        output_entry.connect_changed(move |_| {
            if ui.updating.get() {
                return;
            }
            *ui.auto_base.borrow_mut() = String::new();
            ui.update();
        });
    }
    for check in [&outfmt_tsv_check, &outfmt_gff_check, &outfmt_bg_check] {
        let ui = output_ui.clone();
        check.connect_toggled(move |_| ui.update());
    }
    output_ui.update();

    let status_ui = EggnogStatusUi::new(
        mapper_status_label,
        db_status_label,
        db_version_label,
        latest_label,
    );
    db_dir_entry.set_text(&config_db_dir());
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
        let db_dir_entry = db_dir_entry.clone();
        let install_btn = install_btn.clone();
        let check_status_btn = check_status_btn.clone();
        let stop_button = stop_button.clone();
        let log_view = log_textview.clone();
        let result_view = result_textview.clone();
        let output_ui = output_ui.clone();
        let cancel_slot = cancel_slot.clone();
        run_button.connect_clicked(move |_| {
            if state.is_busy() {
                return;
            }
            let input_path = input_entry.text().trim().to_string();
            if input_path.is_empty() || !Path::new(&input_path).is_file() {
                append_log(
                    &log_view,
                    &format!(
                        "{PREFIX} Error: input FASTA file not found: {}",
                        if input_path.is_empty() {
                            "(not set)"
                        } else {
                            &input_path
                        }
                    ),
                );
                return;
            }
            let formats = output_ui.selected_formats();
            if formats.is_empty() {
                append_log(
                    &log_view,
                    &format!(
                        "{PREFIX} Error: select at least one output format: TSV, GFF, or background."
                    ),
                );
                return;
            }
            let db_dir = normalize_path(&db_dir_entry.text().trim()).to_string_lossy().into_owned();
            let emapper_bin = find_emapper_executable();
            let Some(emapper_bin) = emapper_bin else {
                append_log(
                    &log_view,
                    &format!(
                        "{PREFIX} Error: eggNOG-mapper was not found. Expected {} or emapper.py on PATH.",
                        default_emapper_path_display()
                    ),
                );
                return;
            };
            let db_info = inspect_database(&db_dir, None);
            if db_info.status != "installed" {
                let missing = if db_info.missing.is_empty() {
                    "required files".to_string()
                } else {
                    db_info.missing.join(", ")
                };
                append_log(
                    &log_view,
                    &format!(
                        "{PREFIX} Error: database is not completely installed; missing: {missing}. Click Install Database first."
                    ),
                );
                return;
            }
            let base = output_ui.output_base(&input_path);
            if let Err(error) = persist_db_dir(&db_dir) {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Could not save database folder in config: {error}"),
                );
            }
            let destination_summary = formats
                .iter()
                .filter_map(|name| {
                    OUTPUT_SUFFIXES
                        .iter()
                        .find(|(key, _)| key == name)
                        .map(|(_, suffix)| format!("{base}{suffix}"))
                })
                .collect::<Vec<_>>()
                .join(", ");
            append_log(
                &log_view,
                &format!("{PREFIX} Starting: {input_path} -> {destination_summary}"),
            );
            install_btn.set_sensitive(false);
            check_status_btn.set_sensitive(false);
            let cancel = Arc::new(AtomicBool::new(false));
            *cancel_slot.borrow_mut() = Some(cancel.clone());
            stop_button.set_sensitive(true);
            let input_for_worker = input_path.clone();
            let base_for_worker = base.clone();
            let formats_for_worker = formats.clone();
            let db_for_worker = db_dir.clone();
            let emapper_for_worker = emapper_bin.clone();
            let log_for_update = log_textview.clone();
            let log_for_done = log_textview.clone();
            let result_view = result_view.clone();
            let install_button = install_btn.clone();
            let check_button = check_status_btn.clone();
            let stop_button_for_done = stop_button.clone();
            let cancel_slot_for_done = cancel_slot.clone();
            let input_for_done = input_path.clone();
            state.run_with_logs(
                move |logs: mpsc::Sender<String>| {
                    let mut emit = |message: &str| {
                        let _ = logs.send(message.to_string());
                    };
                    run_eggnog_annotation(
                        Path::new(&input_for_worker),
                        &base_for_worker,
                        &formats_for_worker,
                        &db_for_worker,
                        &emapper_for_worker,
                        Some(&cancel),
                        &mut emit,
                        None,
                        None,
                    )
                },
                move |message| append_log(&log_for_update, &message),
                move |outcome| {
                    install_button.set_sensitive(true);
                    check_button.set_sensitive(true);
                    stop_button_for_done.set_sensitive(false);
                    *cancel_slot_for_done.borrow_mut() = None;
                    match outcome {
                        Ok(stats) => {
                            append_log(
                                &log_for_done,
                                &format!(
                                    "{PREFIX} Finished: {} annotated query row(s).",
                                    stats.rows
                                ),
                            );
                            let text = format_annotation_result(&input_for_done, &stats);
                            set_result(&result_view, &text);
                        }
                        Err(error) => {
                            append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                            set_result(
                                &result_view,
                                &format!("# GO Annotation\n\nError:\n{error}\n"),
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

fn format_annotation_result(input_path: &str, stats: &AnnotationRunStats) -> String {
    let mut lines = vec![
        "# GO Annotation (eggNOG-mapper)".to_string(),
        format!("Input: {input_path}"),
        format!("Input type: {}", stats.input_type),
    ];
    if stats.translated > 0 {
        lines.push(format!(
            "Translated nucleotide/CDS records: {} (standard genetic code table). Translation may be incorrect; use protein FASTA for reliable results.",
            stats.translated
        ));
    }
    if stats.internal_stops > 0 {
        lines.push(format!(
            "Internal stop codons replaced with X: {}",
            stats.internal_stops
        ));
    }
    lines.push(format!(
        "Database: {} (version {})",
        stats.db_path,
        stats.db_version.as_deref().unwrap_or("unknown")
    ));
    if let Some(version) = &stats.mapper_version {
        lines.push(format!("eggNOG-mapper: {version}"));
    }
    let format_labels: Vec<String> = stats
        .formats
        .iter()
        .map(|name| match name.as_str() {
            "tsv" => "TSV".to_string(),
            "gff" => "GFF".to_string(),
            "bg" => "Background".to_string(),
            other => other.to_uppercase(),
        })
        .collect();
    lines.push(format!("Output formats: {}", format_labels.join(", ")));
    for path in &stats.outputs {
        lines.push(format!("Output: {path}"));
    }
    lines.push(format!("Annotation rows: {}", stats.rows));
    if stats.gff_path.is_some() {
        lines.push(format!("GFF rows: {}", stats.gff_rows));
    }
    if stats.bg_path.is_some() {
        lines.push(format!("Background genes: {}", stats.bg_rows));
    }
    lines.push(String::new());
    if let Some(path) = &stats.preview_path {
        lines.push(preview_file(path, RESULT_PREVIEW_LIMIT));
    }
    lines.join("\n")
}

pub(crate) fn wire_db_controls(
    install_btn: &gtk::Button,
    check_status_btn: &gtk::Button,
    stop_button: &gtk::Button,
    db_dir_entry: &gtk::Entry,
    status_ui: &EggnogStatusUi,
    state: &RunState,
    cancel_slot: &Rc<RefCell<Option<Arc<AtomicBool>>>>,
    log_view: &gtk::TextView,
    result_view: &gtk::TextView,
) {
    let status_ui_for_check = status_ui.clone();
    let db_dir_for_check = db_dir_entry.clone();
    check_status_btn.clone().connect_clicked(move |_| {
        status_ui_for_check.refresh(db_dir_for_check.text().trim().to_string(), true);
    });
    {
        let cancel_slot = cancel_slot.clone();
        stop_button.clone().connect_clicked(move |_| {
            if let Some(flag) = cancel_slot.borrow().as_ref() {
                flag.store(true, Ordering::Relaxed);
            }
        });
    }
    let state = state.clone();
    let db_dir_entry = db_dir_entry.clone();
    let install_btn = install_btn.clone();
    let check_status_btn = check_status_btn.clone();
    let stop_button = stop_button.clone();
    let log_view = log_view.clone();
    let result_view = result_view.clone();
    let status_ui = status_ui.clone();
    let cancel_slot = cancel_slot.clone();
    install_btn.clone().connect_clicked(move |_| {
        if state.is_busy() {
            return;
        }
        let db_dir = normalize_path(&db_dir_entry.text().trim())
            .to_string_lossy()
            .into_owned();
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
        if find_downloader_executable(Some(&emapper_bin)).is_none() {
            append_log(
                &log_view,
                &format!(
                    "{PREFIX} Error: download_eggnog_data.py was not found next to eggNOG-mapper or on PATH."
                ),
            );
            return;
        }
        if let Err(error) = persist_db_dir(&db_dir) {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: cannot create database folder: {error}"),
            );
            return;
        }
        append_log(
            &log_view,
            &format!(
                "{PREFIX} Warning: annotation is RAM-heavy. The ~22 GB eggnog.db annotcache/annotation phase can run out of memory even without --dbmem; 16 GB RAM is not sufficient for large runs."
            ),
        );
        install_btn.set_sensitive(false);
        check_status_btn.set_sensitive(false);
        let cancel = Arc::new(AtomicBool::new(false));
        *cancel_slot.borrow_mut() = Some(cancel.clone());
        stop_button.set_sensitive(true);
        let db_for_worker = db_dir.clone();
        let emapper_for_worker = emapper_bin.clone();
        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_view = result_view.clone();
        let install_button = install_btn.clone();
        let check_button = check_status_btn.clone();
        let stop_button_for_done = stop_button.clone();
        let cancel_slot_for_done = cancel_slot.clone();
        let status_ui_for_done = status_ui.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                install_eggnog_database(
                    &db_for_worker,
                    Some(&emapper_for_worker),
                    Some(&cancel),
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| {
                install_button.set_sensitive(true);
                check_button.set_sensitive(true);
                stop_button_for_done.set_sensitive(false);
                *cancel_slot_for_done.borrow_mut() = None;
                match outcome {
                    Ok(info) => {
                        append_log(
                            &log_for_done,
                            &format!(
                                "{PREFIX} Database ready at {db_dir} (version {}).",
                                info.version.as_deref().unwrap_or("unknown")
                            ),
                        );
                        set_result(
                            &result_view,
                            &format!(
                                "# GO Annotation — database installation\n\nDatabase folder: {db_dir}\nDatabase version: {}\nStatus: installed\n",
                                info.version.as_deref().unwrap_or("unknown")
                            ),
                        );
                        status_ui_for_done.refresh(db_dir.clone(), true);
                    }
                    Err(error) => {
                        append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                        set_result(
                            &result_view,
                            &format!(
                                "# GO Annotation — database installation\n\nError:\n{error}\n"
                            ),
                        );
                        status_ui_for_done.refresh(db_dir.clone(), false);
                    }
                }
            },
        );
    });
}
