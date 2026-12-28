use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::Path;
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::biosequence_common::{
    Domain, SequenceTrack, TrackStyle, read_fasta_lengths, render_sequence_tracks,
    resolve_png_output, split_filter_text,
};
use super::python_numeric::parse_python_int_i64;

const PREFIX: &str = "[CDDView]";

#[derive(Debug, Clone)]
pub(crate) struct CddStats {
    pub(crate) out_path: String,
    pub(crate) sequences: usize,
    pub(crate) domains: usize,
}

fn strip_query_prefix(text: &str) -> &str {
    let Some(rest) = text.strip_prefix("Q#") else {
        return text;
    };
    let digits = rest.bytes().take_while(u8::is_ascii_digit).count();
    if digits == 0 {
        return text;
    }
    rest[digits..].strip_prefix(" - >").unwrap_or(text)
}

pub(crate) fn parse_cdd_hits(
    path: &Path,
    retained: &[String],
    log: &mut dyn FnMut(&str),
) -> Result<HashMap<String, Vec<Domain>>, String> {
    if !path.is_file() {
        return Err(format!("CDD hit table not found: {}", path.display()));
    }
    let retained: HashSet<&str> = retained.iter().map(String::as_str).collect();
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes)
        .replace("\r\n", "\n")
        .replace('\r', "\n");
    let mut hits: HashMap<String, Vec<Domain>> = HashMap::new();
    for line in text.lines() {
        if line.is_empty() || line.starts_with('#') || line.starts_with("Query") {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 9 {
            continue;
        }
        let title = strip_query_prefix(columns[0]);
        let title = title.split_whitespace().next().unwrap_or(title);
        if title.is_empty() {
            continue;
        }
        let short_name = columns[8];
        if !retained.is_empty() && !retained.contains(short_name) {
            continue;
        }
        let Some(start) = parse_python_int_i64(columns[3]) else {
            continue;
        };
        let Some(end) = parse_python_int_i64(columns[4]) else {
            continue;
        };
        hits.entry(title.to_string()).or_default().push(Domain {
            start,
            end,
            label: short_name.to_string(),
        });
    }
    let hit_count: usize = hits.values().map(Vec::len).sum();
    log(&format!("{PREFIX} {hit_count} domain hit(s)"));
    Ok(hits)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn cdd_domain_view(
    fasta_path: &Path,
    cdd_path: &Path,
    out_png: &Path,
    retained: &[String],
    keep_all: bool,
    max_sequences: usize,
    shape: &str,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<CddStats, String> {
    let (order, lengths) = read_fasta_lengths(fasta_path)?;
    let hits = parse_cdd_hits(cdd_path, retained, log)?;
    let mut names: Vec<String> = order
        .into_iter()
        .filter(|name| keep_all || hits.contains_key(name))
        .collect();
    if names.is_empty() {
        return Err("No sequences with CDD hits were found.".to_string());
    }
    names.truncate(max_sequences);
    if names.is_empty() {
        return Err("No sequences to draw.".to_string());
    }
    let tracks: Vec<SequenceTrack> = names
        .iter()
        .map(|name| SequenceTrack {
            name: name.clone(),
            length: lengths.get(name).copied().unwrap_or(0) as f64,
            domains: hits.get(name).cloned().unwrap_or_default(),
        })
        .collect();
    let domain_count: usize = tracks.iter().map(|track| track.domains.len()).sum();
    let style = TrackStyle {
        title,
        x_label: "Sequence position (aa)",
        shape,
        line_style: "Middle",
        gradient: false,
    };
    render_sequence_tracks(&tracks, out_png, &style)?;
    log(&format!(
        "{PREFIX} {} sequence(s), {domain_count} domain(s)",
        names.len()
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(CddStats {
        out_path: out_png.to_string_lossy().into_owned(),
        sequences: names.len(),
        domains: domain_count,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("CDD Domain View page is missing widget #{name}"))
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
    let fasta_entry = widget::<gtk::Entry>(builder, "fasta_entry")?;
    let fasta_btn = widget::<gtk::Button>(builder, "fasta_btn")?;
    let cdd_entry = widget::<gtk::Entry>(builder, "cdd_entry")?;
    let cdd_btn = widget::<gtk::Button>(builder, "cdd_btn")?;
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
        &fasta_btn,
        &fasta_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Protein FASTA",
    );
    super::file_chooser::bind_entry_chooser(
        &cdd_btn,
        &cdd_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select CDD Hit Table",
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
    for entry in [&fasta_entry, &cdd_entry, &output_entry] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let fasta = fasta_entry.text().trim().to_string();
        let cdd = cdd_entry.text().trim().to_string();
        if fasta.is_empty() || !Path::new(&fasta).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the protein FASTA."),
            );
            return;
        }
        if cdd.is_empty() || !Path::new(&cdd).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the CDD hit table."),
            );
            return;
        }
        let output = resolve_png_output(
            Path::new(&fasta),
            &output_entry.text(),
            "CDDDomainPattern.png",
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
                cdd_domain_view(
                    Path::new(&fasta),
                    Path::new(&cdd),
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
            move |outcome: Result<CddStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Visualize Domain Pattern (from NCBI Batch-CDD)\nSequences: {}\nDomains: {}\nOutput: {}\n",
                            stats.sequences, stats.domains, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!(
                            "# Visualize Domain Pattern (from NCBI Batch-CDD)\n\nError:\n{error}\n"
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
            "gntools-rs-cdd-{}-{}-{}",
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

    fn row(title: &str, start: &str, end: &str, short_name: &str) -> String {
        format!("{title}\tc1\tc2\t{start}\t{end}\tc5\tc6\tc7\t{short_name}\n")
    }

    #[test]
    fn parses_hits_and_renders_selected_and_all_sequences() {
        let work = temp_dir("render");
        let fasta = work.join("protein.fa");
        fs::write(
            &fasta,
            format!(
                ">A first\n{}\n>B\n{}\n>C\n{}\n",
                "A".repeat(10),
                "B".repeat(20),
                "C".repeat(30)
            ),
        )
        .unwrap();
        let cdd = work.join("hits.txt");
        fs::write(
            &cdd,
            [
                "Query\tx\n".to_string(),
                row("Q#1 - >A", "1", "5", "Kinase"),
                row("Q#2 - >A", "6", "9", "Kinase"),
                row("Q#3 - >B", "1", "10", "Other"),
                "bad\n".to_string(),
            ]
            .concat(),
        )
        .unwrap();

        let output = work.join("all.png");
        let mut logs = Vec::new();
        let stats = cdd_domain_view(
            &fasta,
            &cdd,
            &output,
            &[],
            true,
            10,
            "RoundRect",
            "CDD Test",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.sequences, 3);
        assert_eq!(stats.domains, 3);
        assert_eq!(stats.out_path, output.to_string_lossy());
        assert_eq!(png_dimensions(&output), (1500, 375));
        assert_eq!(
            logs,
            vec![
                "[CDDView] 3 domain hit(s)".to_string(),
                "[CDDView] 3 sequence(s), 3 domain(s)".to_string(),
                format!("[CDDView] Wrote {}", output.display()),
            ]
        );

        let selected = work.join("selected.png");
        let mut selected_logs = Vec::new();
        let stats = cdd_domain_view(
            &fasta,
            &cdd,
            &selected,
            &["Kinase".to_string()],
            false,
            10,
            "Rect",
            "CDD Test",
            &mut |message| selected_logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.sequences, 1);
        assert_eq!(stats.domains, 2);
        assert_eq!(
            selected_logs,
            vec![
                "[CDDView] 2 domain hit(s)".to_string(),
                "[CDDView] 1 sequence(s), 2 domain(s)".to_string(),
                format!("[CDDView] Wrote {}", selected.display()),
            ]
        );

        let error = cdd_domain_view(
            &fasta,
            &cdd,
            &work.join("none.png"),
            &["Missing".to_string()],
            false,
            10,
            "RoundRect",
            "",
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(error, "No sequences with CDD hits were found.");
        let _ = fs::remove_dir_all(work);
    }
}
