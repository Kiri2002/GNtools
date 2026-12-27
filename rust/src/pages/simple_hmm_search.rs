use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Cursor, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};
use hmmer_pure_rs::alphabet::AlphabetType;
use hmmer_pure_rs::hmmfile;
use hmmer_pure_rs::profile::{P7_LOCAL, profile_config};
use hmmer_pure_rs::sequence::{SeqFile, open_fasta_seq_file};
use hmmer_pure_rs::subcmd::hmmsearch::{write_pfamtblout, write_table_footer};
use hmmer_pure_rs::tophits::P7_IS_REPORTED;
use hmmer_pure_rs::{Alphabet, Bg, Hmm, OProfile, Pipeline, Profile, Sequence, TopHits};

use super::RunState;

const PREFIX: &str = "[HMMSearch]";
const DEFAULT_OUTPUT: &str = "TBtools.SimpleHMM.Result.xls";

#[derive(Debug, Clone)]
pub(crate) struct HmmSearchStats {
    pub out_path: String,
    pub requested_ids: usize,
    pub matched_ids: usize,
    pub models: usize,
    pub sequences: usize,
    pub hits: usize,
    pub domains: usize,
}

struct SelectedHmms {
    models: Vec<Hmm>,
    matched: Vec<bool>,
}

fn read_ids(path: &Path) -> Result<Vec<String>, String> {
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let mut ids: Vec<String> = Vec::new();
    for line in text.lines() {
        let value = line.trim();
        if value.is_empty() || ids.iter().any(|existing| existing == value) {
            continue;
        }
        ids.push(value.to_string());
    }
    if ids.is_empty() {
        return Err("The Pfam ID list is empty.".to_string());
    }
    Ok(ids)
}

/// Streams HMMER3 ASCII records and keeps only records whose NAME, ACC or DESC
/// line contains a requested ID (case-insensitively). This mirrors TBtools'
/// block extraction without parsing the whole Pfam-A.hmm into memory first.
fn select_hmms(path: &Path, ids: &[String]) -> Result<SelectedHmms, String> {
    let file = File::open(path).map_err(|error| error.to_string())?;
    let reader = BufReader::new(file);
    let lowered: Vec<String> = ids.iter().map(|id| id.to_ascii_lowercase()).collect();
    let mut matched = vec![false; ids.len()];
    let mut records = 0usize;
    let mut selected_text = String::new();
    let mut record = String::new();
    let mut header = String::new();
    let mut in_record = false;

    for line in reader.lines() {
        let line = line.map_err(|error| error.to_string())?;
        if line.starts_with("HMMER3") {
            if in_record {
                return Err(format!(
                    "Malformed HMM database {}: an HMM record is missing its closing '//'.",
                    path.display()
                ));
            }
            in_record = true;
            records += 1;
            record.clear();
            header.clear();
            record.push_str(&line);
            record.push('\n');
            continue;
        }
        if !in_record {
            continue;
        }
        record.push_str(&line);
        record.push('\n');
        if line.starts_with("NAME") || line.starts_with("ACC") || line.starts_with("DESC") {
            header.push_str(&line);
            header.push('\n');
        }
        if line.trim() == "//" {
            let lower_header = header.to_ascii_lowercase();
            let mut keep = false;
            for (index, id) in lowered.iter().enumerate() {
                if lower_header.contains(id) {
                    matched[index] = true;
                    keep = true;
                }
            }
            if keep {
                selected_text.push_str(&record);
            }
            in_record = false;
        }
    }

    if in_record {
        return Err(format!(
            "Malformed HMM database {}: the final HMM record is missing its closing '//'.",
            path.display()
        ));
    }
    if records == 0 {
        return Err(format!("No HMMER3 records found in {}.", path.display()));
    }
    if selected_text.is_empty() {
        return Ok(SelectedHmms {
            models: Vec::new(),
            matched,
        });
    }

    let parser = BufReader::new(Cursor::new(selected_text.into_bytes()));
    let models = hmmfile::read_hmms_auto(parser)
        .map_err(|error| format!("Failed to read HMM database: {error}"))?;
    Ok(SelectedHmms { models, matched })
}

fn read_targets(protein: &Path, alphabet: &Alphabet) -> Result<Vec<Sequence>, String> {
    let mut reader: SeqFile<Box<dyn std::io::Read>> = open_fasta_seq_file(protein, alphabet)
        .map_err(|error| format!("Failed to open protein FASTA: {error}"))?;
    let mut sequence = Sequence::new();
    let mut targets = Vec::new();
    loop {
        let read = reader
            .read(&mut sequence)
            .map_err(|error| format!("Failed to read protein FASTA: {error}"))?;
        if !read {
            break;
        }
        targets.push(sequence.clone());
        sequence.reuse();
    }
    if targets.is_empty() {
        return Err(format!(
            "No protein sequences found in {}.",
            protein.display()
        ));
    }
    Ok(targets)
}

pub(crate) fn simple_hmm_search(
    protein: &Path,
    id_list: &Path,
    hmm_file: &Path,
    out_path: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<HmmSearchStats, String> {
    if !protein.is_file() {
        return Err(format!(
            "Input protein file not found: {}",
            protein.display()
        ));
    }
    if !id_list.is_file() {
        return Err(format!(
            "Pfam ID list file not found: {}",
            id_list.display()
        ));
    }
    if !hmm_file.is_file() {
        return Err(format!(
            "HMM database file not found: {}",
            hmm_file.display()
        ));
    }

    let ids = read_ids(id_list)?;
    let selection = select_hmms(hmm_file, &ids)?;
    let matched_ids = selection.matched.iter().filter(|matched| **matched).count();
    for (index, id) in ids.iter().enumerate() {
        if !selection.matched[index] {
            log(&format!(
                "{PREFIX} Warning: no HMM record matched Pfam ID '{id}'."
            ));
        }
    }
    if selection.models.is_empty() {
        return Err("No HMM models matched the Pfam ID list.".to_string());
    }
    if selection
        .models
        .iter()
        .any(|hmm| hmm.abc_type != AlphabetType::Amino)
    {
        return Err(
            "Only amino-acid HMM models can be searched against a protein FASTA file.".to_string(),
        );
    }

    let alphabet = Alphabet::new(AlphabetType::Amino);
    let targets = read_targets(protein, &alphabet)?;
    log(&format!(
        "{PREFIX} Matched {matched_ids} of {} Pfam ID(s) to {} HMM model(s).",
        ids.len(),
        selection.models.len()
    ));
    log(&format!(
        "{PREFIX} Read {} protein sequence(s).",
        targets.len()
    ));

    let file = File::create(out_path)
        .map_err(|error| format!("Failed to create {}: {error}", out_path.display()))?;
    let mut writer = BufWriter::new(file);
    let command = format!(
        "hmmsearch --pfamtblout {} {} {} (in-process hmmer-pure-rs; Pfam ID list {})",
        out_path.display(),
        hmm_file.display(),
        protein.display(),
        id_list.display()
    );
    let mut total_hits = 0usize;
    let mut total_domains = 0usize;

    for hmm in &selection.models {
        let model_alphabet = Alphabet::new(hmm.abc_type);
        let mut background = Bg::new(&model_alphabet);
        let mut profile = Profile::new(hmm.m, &model_alphabet);
        profile_config(hmm, &background, &mut profile, 100, P7_LOCAL);
        background.set_filter(hmm.m, &hmm.compo);
        let mut oprofile = OProfile::convert(&profile);
        let mut pipeline = Pipeline::new();
        pipeline.new_model(&profile);
        let mut hits = TopHits::new();

        for target in &targets {
            background.set_length(target.n);
            let _ = pipeline.run(
                &mut profile,
                &mut oprofile,
                &background,
                hmm,
                target,
                &mut hits,
            );
        }

        let z = pipeline.n_targets as f64;
        hits.sort_by_sortkey();
        hits.threshold(&pipeline, z, z);
        let domz = hits.nreported as f64;
        if domz != z {
            hits.threshold(&pipeline, z, domz);
        }
        let model_hits = hits.nreported;
        let model_domains: usize = hits
            .hits
            .iter()
            .filter(|hit| hit.flags & P7_IS_REPORTED != 0)
            .map(|hit| hit.dcl.iter().filter(|domain| domain.is_reported).count())
            .sum();
        total_hits += model_hits;
        total_domains += model_domains;
        log(&format!(
            "{PREFIX} {}: {} hit(s), {} domain(s).",
            hmm.name, model_hits, model_domains
        ));

        write_pfamtblout(
            &mut writer,
            &hmm.name,
            hmm.acc.as_deref(),
            hmm.m,
            &hits,
            z,
            domz,
        );
    }

    write_table_footer(
        &mut writer,
        "hmmsearch",
        "SEARCH",
        hmm_file,
        protein,
        &command,
    );
    writer
        .flush()
        .map_err(|error| format!("Failed to write {}: {error}", out_path.display()))?;

    let stats = HmmSearchStats {
        out_path: out_path.to_string_lossy().into_owned(),
        requested_ids: ids.len(),
        matched_ids,
        models: selection.models.len(),
        sequences: targets.len(),
        hits: total_hits,
        domains: total_domains,
    };
    log(&format!(
        "{PREFIX} {} model(s), {} sequence(s), {} hit(s), {} domain(s)",
        stats.models, stats.sequences, stats.hits, stats.domains
    ));
    log(&format!("{PREFIX} Wrote {}", stats.out_path));
    Ok(stats)
}

fn resolve_output_path(protein: &Path, output: &str) -> PathBuf {
    let output = output.trim();
    if output.is_empty() {
        let directory = protein
            .parent()
            .filter(|parent| !parent.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        return directory.join(DEFAULT_OUTPUT);
    }
    let path = Path::new(output);
    if path.is_dir() {
        path.join(DEFAULT_OUTPUT)
    } else {
        path.to_path_buf()
    }
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Simple HMM Search page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let protein_entry = widget::<gtk::Entry>(builder, "protein_entry")?;
    let protein_button = widget::<gtk::Button>(builder, "protein_btn")?;
    let id_list_entry = widget::<gtk::Entry>(builder, "id_list_entry")?;
    let id_list_button = widget::<gtk::Button>(builder, "id_list_btn")?;
    let hmm_entry = widget::<gtk::Entry>(builder, "hmm_entry")?;
    let hmm_button = widget::<gtk::Button>(builder, "hmm_btn")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(
        &protein_button,
        &protein_entry,
        window,
        false,
        "Select Protein FASTA",
    );
    bind_file_chooser(
        &id_list_button,
        &id_list_entry,
        window,
        false,
        "Select Pfam ID List",
    );
    bind_file_chooser(
        &hmm_button,
        &hmm_entry,
        window,
        false,
        "Select HMM Database",
    );
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        true,
        "Save HMMER Table",
    );
    add_drop_target(&protein_entry);
    add_drop_target(&id_list_entry);
    add_drop_target(&hmm_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let protein_text = protein_entry.text().trim().to_string();
        let id_text = id_list_entry.text().trim().to_string();
        let hmm_text = hmm_entry.text().trim().to_string();
        if protein_text.is_empty() || !Path::new(&protein_text).is_file() {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: select a protein FASTA file."),
            );
            return;
        }
        if id_text.is_empty() || !Path::new(&id_text).is_file() {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: select a Pfam ID list file."),
            );
            return;
        }
        if hmm_text.is_empty() || !Path::new(&hmm_text).is_file() {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: select a Pfam-A.hmm file."),
            );
            return;
        }

        let protein = PathBuf::from(&protein_text);
        let id_list = PathBuf::from(&id_text);
        let hmm_file = PathBuf::from(&hmm_text);
        let out_path = resolve_output_path(&protein, &output_entry.text());
        append_log(
            &log_view,
            &format!(
                "{PREFIX} Searching {protein_text} with {hmm_text} ..."
            ),
        );

        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                simple_hmm_search(&protein, &id_list, &hmm_file, &out_path, &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_for_done,
                        &format!(
                            "# Simple HMM Search\nPfam IDs: {}/{}\nModels: {}\nSequences: {}\nHits: {}\nDomains: {}\nOutput: {}\n",
                            stats.matched_ids,
                            stats.requested_ids,
                            stats.models,
                            stats.sequences,
                            stats.hits,
                            stats.domains,
                            stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# Simple HMM Search\n\nError:\n{error}\n"),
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
    use std::fs;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-hmm-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn fixture(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join("fixtures")
            .join("simple_hmm_search")
            .join(name)
    }

    fn combined_hmms(work: &Path) -> PathBuf {
        let path = work.join("combined.hmm");
        let aaa = fs::read_to_string(fixture("AAA_pfam.hmm")).unwrap();
        let ank = fs::read_to_string(fixture("Ank_pfam.hmm")).unwrap();
        fs::write(&path, format!("{aaa}\n{ank}")).unwrap();
        path
    }

    fn id_list(work: &Path, text: &str) -> PathBuf {
        let path = work.join("ids.txt");
        fs::write(&path, text).unwrap();
        path
    }

    #[test]
    fn filters_models_and_writes_pfam_table() {
        let work = temp_dir("main");
        let protein = fixture("proteins.faa");
        let hmms = combined_hmms(&work);
        let ids = id_list(&work, "PF00004\nPF99999\n");
        let output = work.join("hits.xls");
        let mut logs = Vec::new();
        let stats = simple_hmm_search(&protein, &ids, &hmms, &output, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.requested_ids, 2);
        assert_eq!(stats.matched_ids, 1);
        assert_eq!(stats.models, 1);
        assert_eq!(stats.sequences, 5);
        assert_eq!(stats.hits, 3);
        assert_eq!(stats.domains, 4);
        assert_eq!(stats.out_path, output.to_string_lossy());
        let table = fs::read_to_string(&output).unwrap();
        assert_eq!(table.matches("# Sequence scores").count(), 1);
        assert!(table.contains("CP157504.1_4784"));
        assert!(table.contains("CP157504.1_4830"));
        assert!(table.contains("CP157504.1_3832"));
        assert!(table.contains("77.7"));
        assert!(table.contains("# Domain scores"));
        assert!(table.contains("# Program:         hmmsearch"));
        assert!(table.contains(&format!("# Query file:      {}", hmms.display())));
        assert!(table.contains(&format!("# Target file:     {}", protein.display())));
        assert!(logs.iter().any(|line| {
            line == "[HMMSearch] Warning: no HMM record matched Pfam ID 'PF99999'."
        }));
        assert!(
            logs.iter()
                .any(|line| line == "[HMMSearch] Matched 1 of 2 Pfam ID(s) to 1 HMM model(s).")
        );
        assert!(
            logs.iter()
                .any(|line| line == "[HMMSearch] AAA: 3 hit(s), 4 domain(s).")
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn case_insensitive_ids_can_select_multiple_models() {
        let work = temp_dir("multi");
        let protein = fixture("proteins.faa");
        let hmms = combined_hmms(&work);
        let ids = id_list(&work, "pf00004\nPF00023\n");
        let output = work.join("hits.xls");
        let stats = simple_hmm_search(&protein, &ids, &hmms, &output, &mut |_| {}).unwrap();
        assert_eq!(stats.requested_ids, 2);
        assert_eq!(stats.matched_ids, 2);
        assert_eq!(stats.models, 2);
        assert_eq!(stats.hits, 3);
        assert_eq!(stats.domains, 4);
        let table = fs::read_to_string(&output).unwrap();
        assert_eq!(table.matches("# Sequence scores").count(), 2);
        assert_eq!(table.matches("# Program:         hmmsearch").count(), 1);
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn no_hits_still_writes_a_table_and_ank_is_excluded() {
        let work = temp_dir("no-hits");
        let protein = fixture("proteins.faa");
        let hmms = combined_hmms(&work);
        let ids = id_list(&work, "PF00023\n");
        let output = work.join("hits.xls");
        let stats = simple_hmm_search(&protein, &ids, &hmms, &output, &mut |_| {}).unwrap();
        assert_eq!(stats.models, 1);
        assert_eq!(stats.hits, 0);
        assert_eq!(stats.domains, 0);
        let table = fs::read_to_string(&output).unwrap();
        assert_eq!(table.matches("# Sequence scores").count(), 1);
        assert!(table.contains("# Sequence scores"));
        assert!(table.contains("# Domain scores"));
        assert!(table.contains("# [ok]"));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn validation_and_output_paths_match_python_style() {
        let work = temp_dir("validate");
        let protein = fixture("proteins.faa");
        let hmms = combined_hmms(&work);
        let ids = id_list(&work, "PF00004\n");
        let output = work.join("hits.xls");

        assert!(
            simple_hmm_search(&work.join("missing.faa"), &ids, &hmms, &output, &mut |_| {},)
                .unwrap_err()
                .starts_with("Input protein file not found: ")
        );
        assert!(
            simple_hmm_search(
                &protein,
                &work.join("missing.ids"),
                &hmms,
                &output,
                &mut |_| {},
            )
            .unwrap_err()
            .starts_with("Pfam ID list file not found: ")
        );
        assert!(
            simple_hmm_search(
                &protein,
                &ids,
                &work.join("missing.hmm"),
                &output,
                &mut |_| {},
            )
            .unwrap_err()
            .starts_with("HMM database file not found: ")
        );
        let empty_ids = id_list(&work, "\n  \n");
        assert_eq!(
            simple_hmm_search(&protein, &empty_ids, &hmms, &output, &mut |_| {}).unwrap_err(),
            "The Pfam ID list is empty."
        );
        let unknown_ids = id_list(&work, "PF99999\n");
        assert_eq!(
            simple_hmm_search(&protein, &unknown_ids, &hmms, &output, &mut |_| {}).unwrap_err(),
            "No HMM models matched the Pfam ID list."
        );
        let empty_hmms = work.join("empty.hmm");
        fs::write(&empty_hmms, "").unwrap();
        assert!(
            simple_hmm_search(&protein, &ids, &empty_hmms, &output, &mut |_| {})
                .unwrap_err()
                .starts_with("No HMMER3 records found in ")
        );

        assert_eq!(
            resolve_output_path(&protein, ""),
            protein.parent().unwrap().join(DEFAULT_OUTPUT)
        );
        assert_eq!(
            resolve_output_path(&protein, &work.to_string_lossy()),
            work.join(DEFAULT_OUTPUT)
        );
        assert_eq!(
            resolve_output_path(&protein, &work.join("custom.table").to_string_lossy()),
            work.join("custom.table")
        );
        let _ = fs::remove_dir_all(work);
    }
}
