use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::blast_defaults::{apply_blast_defaults, parse_evalue};
use super::mcscanx_common::{
    Engine, McscanxRun, OneStepResult, one_step_mcscanx, quick_run_mcscanx,
};

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("MCScanX page is missing widget #{name}"))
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

fn bind_drop_target(entry: &gtk::Entry) {
    let target_entry = entry.clone();
    crate::file_drop::attach_file_drop_target(entry, move |files| {
        let Some(path) = files.into_iter().next().and_then(|file| file.path()) else {
            return false;
        };
        target_entry.set_text(&path.to_string_lossy());
        true
    });
}

fn default_output_dir(input: &str) -> PathBuf {
    let parent = Path::new(input)
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    parent.join("MCScanX")
}

pub(crate) fn setup_quick(
    builder: &gtk::Builder,
    window: &gtk::Window,
    title: &'static str,
    engine: Engine,
) -> Result<(), String> {
    let blast_entry = widget::<gtk::Entry>(builder, "blast_entry")?;
    let blast_btn = widget::<gtk::Button>(builder, "blast_btn")?;
    let gff_entry = widget::<gtk::Entry>(builder, "gff_entry")?;
    let gff_btn = widget::<gtk::Button>(builder, "gff_btn")?;
    let out_dir_entry = widget::<gtk::Entry>(builder, "out_dir_entry")?;
    let out_dir_btn = widget::<gtk::Button>(builder, "out_dir_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &blast_btn,
        &blast_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Merged BLAST Table",
    );
    super::file_chooser::bind_entry_chooser(
        &gff_btn,
        &gff_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Merged GFF",
    );
    super::file_chooser::bind_entry_chooser(
        &out_dir_btn,
        &out_dir_entry,
        window,
        super::file_chooser::ChooserMode::Folder,
        "Select Output Directory",
    );
    for entry in [&blast_entry, &gff_entry, &out_dir_entry] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let blast = blast_entry.text().trim().to_string();
        let gff = gff_entry.text().trim().to_string();
        if blast.is_empty() || !Path::new(&blast).is_file() {
            append_log(
                &log_textview,
                "[MCScanX] Error: select the merged BLAST table.",
            );
            return;
        }
        if gff.is_empty() || !Path::new(&gff).is_file() {
            append_log(
                &log_textview,
                "[MCScanX] Error: select the merged simplified GFF.",
            );
            return;
        }
        let output_dir = {
            let text = out_dir_entry.text().trim().to_string();
            if text.is_empty() {
                default_output_dir(&gff)
            } else {
                PathBuf::from(text)
            }
        };
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                quick_run_mcscanx(
                    Path::new(&blast),
                    Path::new(&gff),
                    &output_dir,
                    engine,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<McscanxRun, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, "[MCScanX] Done.");
                    set_result(
                        &result_view,
                        &format!(
                            "# {title}\nEngine: {}\nOutput directory: {}\nCollinearity: {}\n",
                            stats.engine, stats.output_dir, stats.collinearity
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[MCScanX] Error: {error}"));
                    set_result(&result_view, &format!("# {title}\n\nError:\n{error}\n"));
                }
            },
        );
    });
    Ok(())
}

pub(crate) fn setup_one_step(
    builder: &gtk::Builder,
    window: &gtk::Window,
    title: &'static str,
    engine: Engine,
) -> Result<(), String> {
    let genome_1_entry = widget::<gtk::Entry>(builder, "genome_1_entry")?;
    let genome_1_btn = widget::<gtk::Button>(builder, "genome_1_btn")?;
    let gff_1_entry = widget::<gtk::Entry>(builder, "gff_1_entry")?;
    let gff_1_btn = widget::<gtk::Button>(builder, "gff_1_btn")?;
    let prefix_1_entry = widget::<gtk::Entry>(builder, "prefix_1_entry")?;
    let genome_2_entry = widget::<gtk::Entry>(builder, "genome_2_entry")?;
    let genome_2_btn = widget::<gtk::Button>(builder, "genome_2_btn")?;
    let gff_2_entry = widget::<gtk::Entry>(builder, "gff_2_entry")?;
    let gff_2_btn = widget::<gtk::Button>(builder, "gff_2_btn")?;
    let prefix_2_entry = widget::<gtk::Entry>(builder, "prefix_2_entry")?;
    let evalue_entry = widget::<gtk::Entry>(builder, "evalue_entry")?;
    let threads_spin = widget::<gtk::SpinButton>(builder, "threads_spin")?;
    let hits_spin = widget::<gtk::SpinButton>(builder, "hits_spin")?;
    let out_dir_entry = widget::<gtk::Entry>(builder, "out_dir_entry")?;
    let out_dir_btn = widget::<gtk::Button>(builder, "out_dir_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    apply_blast_defaults(Some(&evalue_entry), None, None);
    super::file_chooser::bind_entry_chooser(
        &genome_1_btn,
        &genome_1_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Species 1 Genome FASTA",
    );
    super::file_chooser::bind_entry_chooser(
        &gff_1_btn,
        &gff_1_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Species 1 GFF3/GTF",
    );
    super::file_chooser::bind_entry_chooser(
        &genome_2_btn,
        &genome_2_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Species 2 Genome FASTA",
    );
    super::file_chooser::bind_entry_chooser(
        &gff_2_btn,
        &gff_2_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Species 2 GFF3/GTF",
    );
    super::file_chooser::bind_entry_chooser(
        &out_dir_btn,
        &out_dir_entry,
        window,
        super::file_chooser::ChooserMode::Folder,
        "Select Output Directory",
    );
    for entry in [
        &genome_1_entry,
        &gff_1_entry,
        &genome_2_entry,
        &gff_2_entry,
        &out_dir_entry,
    ] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let genome_1 = genome_1_entry.text().trim().to_string();
        let gff_1 = gff_1_entry.text().trim().to_string();
        let genome_2 = genome_2_entry.text().trim().to_string();
        let gff_2 = gff_2_entry.text().trim().to_string();
        for path in [&genome_1, &gff_1, &genome_2, &gff_2] {
            if path.is_empty() || !Path::new(path).is_file() {
                append_log(
                    &log_textview,
                    "[MCScanX] Error: select the two genome FASTA files and the two GFF3/GTF annotations.",
                );
                return;
            }
        }
        let prefix_1 = prefix_1_entry.text().trim().to_string();
        let prefix_2 = prefix_2_entry.text().trim().to_string();
        if prefix_1.is_empty() || prefix_2.is_empty() {
            append_log(
                &log_textview,
                "[MCScanX] Error: enter prefixes for both species.",
            );
            return;
        }
        if prefix_1 == prefix_2 {
            append_log(
                &log_textview,
                "[MCScanX] Error: species prefixes must be different.",
            );
            return;
        }
        let evalue = match parse_evalue(&evalue_entry.text().to_string()) {
            Ok(value) => value,
            Err(_) => {
                append_log(
                    &log_textview,
                    "[MCScanX] Error: invalid E-value.",
                );
                return;
            }
        };
        let output_dir = {
            let text = out_dir_entry.text().trim().to_string();
            if text.is_empty() {
                default_output_dir(&genome_1)
            } else {
                PathBuf::from(text)
            }
        };
        let threads = threads_spin.value().max(1.0) as usize;
        let hits = hits_spin.value().max(1.0) as usize;
        append_log(
            &log_textview,
            "[MCScanX] Preparing genome files ...",
        );
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                one_step_mcscanx(
                    Path::new(&genome_1),
                    Path::new(&gff_1),
                    &prefix_1,
                    Path::new(&genome_2),
                    Path::new(&gff_2),
                    &prefix_2,
                    &output_dir,
                    evalue,
                    threads,
                    hits,
                    engine,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<OneStepResult, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, "[MCScanX] Done.");
                    set_result(
                        &result_view,
                        &format!(
                            "# {title}\nEngine: {}\nSpecies 1: {} ({} gene(s))\nSpecies 2: {} ({} gene(s))\nBLAST hits: {}\nCollinearity: {}\nOutput directory: {}\n",
                            stats.engine,
                            stats.prefix1,
                            stats.species1_genes,
                            stats.prefix2,
                            stats.species2_genes,
                            stats.blast_hits,
                            stats.collinearity,
                            stats.output_dir
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[MCScanX] Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# {title}\n\nError:\n{error}\n"),
                    );
                }
            },
        );
    });
    Ok(())
}
