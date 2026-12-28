use std::collections::HashSet;
use std::path::Path;
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::biosequence_common::{
    SequenceTrack, TrackStyle, read_domains, read_renaming, read_sequences, read_tree_order,
    render_sequence_tracks, resolve_png_output,
};

const PREFIX: &str = "[Bioseq]";

#[derive(Debug, Clone)]
pub(crate) struct BioseqStats {
    pub(crate) out_path: String,
    pub(crate) sequences: usize,
    pub(crate) domains: usize,
    pub(crate) max_length: i64,
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn biosequence_view(
    sequence_file: &str,
    out_png: &Path,
    domain_file: &str,
    domain_text: &str,
    renaming_file: &str,
    tree_file: &str,
    max_sequences: usize,
    line_style: &str,
    shape: &str,
    gradient: bool,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<BioseqStats, String> {
    let sequences = read_sequences(sequence_file)?;
    let renaming = read_renaming(renaming_file)?;
    let domains = read_domains(domain_file, domain_text)?;
    let tree_order = read_tree_order(tree_file)?;

    let mut ordered: Vec<(String, i64)> = Vec::new();
    let mut seen: HashSet<String> = HashSet::new();
    for name in &tree_order {
        for (identifier, length) in &sequences {
            if identifier == name
                || renaming.get(identifier).map(String::as_str) == Some(name.as_str())
            {
                if seen.insert(identifier.clone()) {
                    ordered.push((identifier.clone(), *length));
                }
                break;
            }
        }
    }
    for (identifier, length) in &sequences {
        if seen.insert(identifier.clone()) {
            ordered.push((identifier.clone(), *length));
        }
    }
    if ordered.len() > max_sequences {
        log(&format!(
            "{PREFIX} Keeping the first {max_sequences} sequences"
        ));
        ordered.truncate(max_sequences);
    }
    let domain_count = ordered
        .iter()
        .map(|(identifier, _length)| domains.get(identifier).map_or(0, |items| items.len()))
        .sum::<usize>();
    let raw_max_length = ordered
        .iter()
        .map(|(_identifier, length)| *length)
        .max()
        .unwrap_or(0);
    let max_length = if raw_max_length == 0 {
        1
    } else {
        raw_max_length
    };
    let tracks: Vec<SequenceTrack> = ordered
        .iter()
        .map(|(identifier, length)| {
            let name = renaming
                .get(identifier)
                .cloned()
                .unwrap_or_else(|| identifier.clone());
            let domains = domains.get(identifier).cloned().unwrap_or_default();
            SequenceTrack {
                name,
                length: *length as f64,
                domains,
            }
        })
        .collect();
    if tracks.is_empty() {
        return Err("No sequences were found.".to_string());
    }
    let style = TrackStyle {
        title,
        x_label: "Sequence position (bp)",
        shape,
        line_style,
        gradient,
    };
    render_sequence_tracks(&tracks, out_png, &style)?;
    log(&format!(
        "{PREFIX} {} sequence(s), {domain_count} domain(s)",
        ordered.len()
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(BioseqStats {
        out_path: out_png.to_string_lossy().into_owned(),
        sequences: ordered.len(),
        domains: domain_count,
        max_length,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Basic Biosequence View page is missing widget #{name}"))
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

#[allow(deprecated)]
fn combo_text(combo: &gtk::ComboBoxText, default: &str) -> String {
    combo
        .active_text()
        .map(|text| text.to_string())
        .filter(|text| !text.is_empty())
        .unwrap_or_else(|| default.to_string())
}

#[allow(deprecated)]
pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let sequence_entry = widget::<gtk::Entry>(builder, "sequence_entry")?;
    let sequence_btn = widget::<gtk::Button>(builder, "sequence_btn")?;
    let domain_entry = widget::<gtk::Entry>(builder, "domain_entry")?;
    let domain_btn = widget::<gtk::Button>(builder, "domain_btn")?;
    let domain_textview = widget::<gtk::TextView>(builder, "domain_textview")?;
    let renaming_entry = widget::<gtk::Entry>(builder, "renaming_entry")?;
    let renaming_btn = widget::<gtk::Button>(builder, "renaming_btn")?;
    let tree_entry = widget::<gtk::Entry>(builder, "tree_entry")?;
    let tree_btn = widget::<gtk::Button>(builder, "tree_btn")?;
    let max_spin = widget::<gtk::SpinButton>(builder, "max_spin")?;
    let line_combo = widget::<gtk::ComboBoxText>(builder, "line_combo")?;
    let shape_combo = widget::<gtk::ComboBoxText>(builder, "shape_combo")?;
    let gradient_check = widget::<gtk::CheckButton>(builder, "gradient_check")?;
    let title_entry = widget::<gtk::Entry>(builder, "title_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &sequence_btn,
        &sequence_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Sequence File",
    );
    super::file_chooser::bind_entry_chooser(
        &domain_btn,
        &domain_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Domain List",
    );
    super::file_chooser::bind_entry_chooser(
        &renaming_btn,
        &renaming_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Renaming Map",
    );
    super::file_chooser::bind_entry_chooser(
        &tree_btn,
        &tree_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Newick Tree",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Figure",
    );
    for name in ["Middle", "Down", "Up", "Splice"] {
        line_combo.append_text(name);
    }
    line_combo.set_active(Some(0));
    for name in ["RoundRect", "Rect"] {
        shape_combo.append_text(name);
    }
    shape_combo.set_active(Some(0));
    for entry in [
        &sequence_entry,
        &domain_entry,
        &renaming_entry,
        &tree_entry,
        &output_entry,
    ] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let sequence_file = sequence_entry.text().trim().to_string();
        if sequence_file.is_empty() || !Path::new(&sequence_file).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a sequence file."),
            );
            return;
        }
        let domain_file = domain_entry.text().trim().to_string();
        if !domain_file.is_empty() && !Path::new(&domain_file).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: domain file not found."),
            );
            return;
        }
        let buffer = domain_textview.buffer();
        let mut domain_text = buffer
            .text(&buffer.start_iter(), &buffer.end_iter(), true)
            .to_string();
        if !domain_file.is_empty() {
            domain_text.clear();
        }
        let renaming_file = renaming_entry.text().trim().to_string();
        if !renaming_file.is_empty() && !Path::new(&renaming_file).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: renaming file not found."),
            );
            return;
        }
        let tree_file = tree_entry.text().trim().to_string();
        if !tree_file.is_empty() && !Path::new(&tree_file).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: tree file not found."),
            );
            return;
        }
        let output = resolve_png_output(
            Path::new(&sequence_file),
            &output_entry.text(),
            "BiosequenceView.png",
        );
        let max_sequences = max_spin.value().max(0.0) as usize;
        let line_style = combo_text(&line_combo, "Middle");
        let shape = combo_text(&shape_combo, "RoundRect");
        let gradient = gradient_check.is_active();
        let title = title_entry.text().trim().to_string();
        append_log(&log_textview, &format!("{PREFIX} Drawing ..."));
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                biosequence_view(
                    &sequence_file,
                    &output,
                    &domain_file,
                    &domain_text,
                    &renaming_file,
                    &tree_file,
                    max_sequences,
                    &line_style,
                    &shape,
                    gradient,
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<BioseqStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Basic Biosequence View\nSequences: {}\nDomains: {}\nLongest sequence: {}\nOutput: {}\n",
                            stats.sequences,
                            stats.domains,
                            stats.max_length,
                            stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Basic Biosequence View\n\nError:\n{error}\n"),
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
    use std::fs;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-bioseq-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn orders_limits_and_renders_sequences() {
        let work = temp_dir("render");
        let sequence = work.join("sequences.tsv");
        fs::write(&sequence, "A\t4\nB\t6\nC\t2\n").unwrap();
        let domains = work.join("domains.tsv");
        fs::write(&domains, "C 1 2 Cdom\nA 1 2 Adom\nB 1 2 Bdom\n").unwrap();
        let renaming = work.join("renaming.tsv");
        fs::write(&renaming, "A\tAlpha\n").unwrap();
        let tree = work.join("tree.nwk");
        fs::write(&tree, "(C:0.1,A:0.2);").unwrap();
        let output = work.join("view.png");
        let mut logs = Vec::new();
        let stats = biosequence_view(
            &sequence.to_string_lossy(),
            &output,
            &domains.to_string_lossy(),
            "",
            &renaming.to_string_lossy(),
            &tree.to_string_lossy(),
            2,
            "Down",
            "Rect",
            false,
            "Test View",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.sequences, 2);
        assert_eq!(stats.domains, 2);
        assert_eq!(stats.max_length, 4);
        assert_eq!(stats.out_path, output.to_string_lossy());
        assert!(output.is_file());
        assert_eq!(
            logs,
            vec![
                "[Bioseq] Keeping the first 2 sequences".to_string(),
                "[Bioseq] 2 sequence(s), 2 domain(s)".to_string(),
                format!("[Bioseq] Wrote {}", output.display()),
            ]
        );

        let missing_tree = work.join("missing.nwk");
        let error = biosequence_view(
            &sequence.to_string_lossy(),
            &work.join("bad.png"),
            "",
            "",
            "",
            &missing_tree.to_string_lossy(),
            10,
            "Middle",
            "RoundRect",
            true,
            "",
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(
            error,
            format!("Tree file not found: {}", missing_tree.display())
        );
        let _ = fs::remove_dir_all(work);
    }
}
