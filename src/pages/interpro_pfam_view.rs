use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::Path;
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::biosequence_common::{
    Domain, SequenceTrack, TrackStyle, render_sequence_tracks, resolve_png_output,
    split_filter_text,
};
use super::python_numeric::parse_python_int_i64;

const PREFIX: &str = "[PfamView]";

#[derive(Debug, Clone)]
pub(crate) struct PfamStats {
    pub(crate) out_path: String,
    pub(crate) sequences: usize,
    pub(crate) domains: usize,
}

#[derive(Debug, Clone)]
pub(crate) struct InterproSequence {
    pub(crate) length: i64,
    pub(crate) domains: Vec<Domain>,
}

pub(crate) fn read_interpro(
    path: &Path,
    retained: &[String],
    keep_all: bool,
    log: &mut dyn FnMut(&str),
) -> Result<(Vec<String>, HashMap<String, InterproSequence>), String> {
    if !path.is_file() {
        return Err(format!("InterProScan TSV not found: {}", path.display()));
    }
    let retained: HashSet<&str> = retained.iter().map(String::as_str).collect();
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes)
        .replace("\r\n", "\n")
        .replace('\r', "\n");
    let mut order: Vec<String> = Vec::new();
    let mut sequences: HashMap<String, InterproSequence> = HashMap::new();
    for line in text.lines() {
        if line.is_empty() || line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 8 {
            continue;
        }
        let identifier = columns[0];
        let Some(length) = parse_python_int_i64(columns[2]) else {
            continue;
        };
        let Some(start) = parse_python_int_i64(columns[6]) else {
            continue;
        };
        let Some(end) = parse_python_int_i64(columns[7]) else {
            continue;
        };
        let label = if !columns[5].is_empty() {
            columns[5]
        } else if columns.len() > 11 {
            columns[11]
        } else {
            "domain"
        };
        if !retained.is_empty() && !retained.contains(label) {
            continue;
        }
        if !sequences.contains_key(identifier) {
            order.push(identifier.to_string());
            sequences.insert(
                identifier.to_string(),
                InterproSequence {
                    length,
                    domains: Vec::new(),
                },
            );
        }
        if let Some(sequence) = sequences.get_mut(identifier) {
            sequence.domains.push(Domain {
                start,
                end,
                label: label.to_string(),
            });
        }
    }
    if sequences.is_empty() && !keep_all {
        return Err("The InterProScan file has no usable hits.".to_string());
    }
    if !keep_all {
        order.retain(|name| {
            sequences
                .get(name)
                .is_some_and(|sequence| !sequence.domains.is_empty())
        });
    }
    let hit_count: usize = order
        .iter()
        .filter_map(|name| sequences.get(name))
        .map(|sequence| sequence.domains.len())
        .sum();
    log(&format!(
        "{PREFIX} {} sequence track(s), {hit_count} hit(s)",
        order.len()
    ));
    Ok((order, sequences))
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn interpro_pfam_view(
    tsv_path: &Path,
    out_png: &Path,
    retained: &[String],
    keep_all: bool,
    max_sequences: usize,
    shape: &str,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<PfamStats, String> {
    let (order, sequences) = read_interpro(tsv_path, retained, keep_all, log)?;
    let names: Vec<String> = order.into_iter().take(max_sequences).collect();
    if names.is_empty() {
        return Err("No sequences to draw.".to_string());
    }
    let tracks: Vec<SequenceTrack> = names
        .iter()
        .filter_map(|name| sequences.get(name).map(|sequence| (name, sequence)))
        .map(|(name, sequence)| SequenceTrack {
            name: name.clone(),
            length: sequence.length as f64,
            domains: sequence.domains.clone(),
        })
        .collect();
    let hits: usize = tracks.iter().map(|track| track.domains.len()).sum();
    let style = TrackStyle {
        title,
        x_label: "Sequence position (aa)",
        shape,
        line_style: "Middle",
        gradient: false,
    };
    render_sequence_tracks(&tracks, out_png, &style)?;
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(PfamStats {
        out_path: out_png.to_string_lossy().into_owned(),
        sequences: names.len(),
        domains: hits,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("InterPro Pfam View page is missing widget #{name}"))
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
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let domain_entry = widget::<gtk::Entry>(builder, "domain_entry")?;
    let max_spin = widget::<gtk::SpinButton>(builder, "max_spin")?;
    let shape_combo = widget::<gtk::ComboBoxText>(builder, "shape_combo")?;
    let keep_check = widget::<gtk::CheckButton>(builder, "keep_check")?;
    let title_entry = widget::<gtk::Entry>(builder, "title_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &input_btn,
        &input_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select InterProScan TSV",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Figure",
    );
    for name in ["RoundRect", "Rect"] {
        shape_combo.append_text(name);
    }
    shape_combo.set_active(Some(0));
    bind_drop_target(&input_entry);
    bind_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let path = input_entry.text().trim().to_string();
        if path.is_empty() || !Path::new(&path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the TSV file."),
            );
            return;
        }
        let output = resolve_png_output(
            Path::new(&path),
            &output_entry.text(),
            "InterProPfamPattern.png",
        );
        let retained = split_filter_text(&domain_entry.text());
        let keep_all = keep_check.is_active();
        let max_sequences = max_spin.value().max(0.0) as usize;
        let shape = combo_text(&shape_combo, "RoundRect");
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
                interpro_pfam_view(
                    Path::new(&path),
                    &output,
                    &retained,
                    keep_all,
                    max_sequences,
                    &shape,
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<PfamStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Visualize Pfam Result (from InterPro Web)\nSequences: {}\nDomains: {}\nOutput: {}\n",
                            stats.sequences, stats.domains, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!(
                            "# Visualize Pfam Result (from InterPro Web)\n\nError:\n{error}\n"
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
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-pfam-{}-{}-{}",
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

    fn sample_tsv(work: &Path) -> PathBuf {
        let path = work.join("interpro.tsv");
        fs::write(
            &path,
            concat!(
                "#comment\n",
                "A\tc1\t100\tc3\tc4\tKinase\t10\t20\n",
                "A\tc1\t100\tc3\tc4\tKinase\t30\t40\n",
                "B\tc1\t80\tc3\tc4\tOther\t5\t15\n",
                "C\tc1\t50\tc3\tc4\t\t1\t5\n",
                "D\tc1\t70\tc3\tc4\t\t1\t5\tc8\tc9\tc10\tFallback\n",
                "short\n",
                "bad\tc1\tbad\tc3\tc4\tX\t1\t2\n",
                "\n",
            ),
        )
        .unwrap();
        path
    }

    #[test]
    fn reads_interpro_hits_and_renders_selected_and_all_sequences() {
        let work = temp_dir("render");
        let tsv = sample_tsv(&work);
        let output = work.join("all.png");
        let mut logs = Vec::new();
        let stats = interpro_pfam_view(
            &tsv,
            &output,
            &[],
            true,
            10,
            "RoundRect",
            "Pfam Test",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.sequences, 4);
        assert_eq!(stats.domains, 5);
        assert_eq!(stats.out_path, output.to_string_lossy());
        assert_eq!(png_dimensions(&output), (1500, 402));
        assert_eq!(
            logs,
            vec![
                "[PfamView] 4 sequence track(s), 5 hit(s)".to_string(),
                format!("[PfamView] Wrote {}", output.display()),
            ]
        );

        let selected = work.join("selected.png");
        let mut selected_logs = Vec::new();
        let stats = interpro_pfam_view(
            &tsv,
            &selected,
            &["Kinase".to_string()],
            false,
            10,
            "Rect",
            "Pfam Test",
            &mut |message| selected_logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.sequences, 1);
        assert_eq!(stats.domains, 2);
        assert_eq!(
            selected_logs,
            vec![
                "[PfamView] 1 sequence track(s), 2 hit(s)".to_string(),
                format!("[PfamView] Wrote {}", selected.display()),
            ]
        );

        let error = interpro_pfam_view(
            &tsv,
            &work.join("none.png"),
            &["Missing".to_string()],
            false,
            10,
            "RoundRect",
            "",
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(error, "The InterProScan file has no usable hits.");
        let error = read_interpro(&work.join("missing.tsv"), &[], true, &mut |_| {}).unwrap_err();
        assert_eq!(
            error,
            format!(
                "InterProScan TSV not found: {}",
                work.join("missing.tsv").display()
            )
        );
        let _ = fs::remove_dir_all(work);
    }
}
