use std::fs;
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::mast_xml::parse_mast_document;
use super::python_stem::python_splitext;

const PREFIX: &str = "[MastParse]";

#[derive(Debug, Clone)]
pub(crate) struct MastTablesStats {
    pub(crate) sequences: usize,
    pub(crate) regions: usize,
    pub(crate) motifs: usize,
    pub(crate) region_path: String,
    pub(crate) sequence_path: String,
}

fn resolve_table_output(
    xml_path: &Path,
    value: &str,
    directory_default: &str,
    stem_suffix: &str,
) -> PathBuf {
    let value = value.trim();
    if !value.is_empty() {
        let path = Path::new(value);
        if path.is_dir() {
            return path.join(directory_default);
        }
        return PathBuf::from(value);
    }
    let xml_text = xml_path.to_string_lossy();
    let (stem, _extension) = python_splitext(&xml_text);
    PathBuf::from(format!("{stem}_{stem_suffix}"))
}

pub(crate) fn write_mast_tables(
    xml_path: &Path,
    region_path: Option<&Path>,
    sequence_path: Option<&Path>,
    log: &mut dyn FnMut(&str),
) -> Result<MastTablesStats, String> {
    if !xml_path.is_file() {
        return Err(format!("MAST XML not found: {}", xml_path.display()));
    }
    let document = parse_mast_document(xml_path)?;
    if document.root_tag != "MAST" {
        log(&format!(
            "{PREFIX} Warning: root element is <{}>, not <MAST>",
            document.root_tag
        ));
    }
    let mut region_text = String::new();
    let mut sequence_text = String::from("SeqID\tSeqLength\tMotifId\tStart\tLength\n");
    let mut sequence_hits = 0usize;
    for sequence in &document.sequences {
        for hit in &sequence.hits {
            sequence_text.push_str(&format!(
                "{}\t{}\t{}\t{}\t{}\n",
                sequence.name, sequence.length, hit.index, hit.start, hit.length
            ));
            region_text.push_str(&format!(
                "{}\t{}\t{}\tMotif-{}\n",
                sequence.name,
                hit.start,
                hit.start + hit.length as i64 - 1,
                hit.index
            ));
            sequence_hits += 1;
        }
    }
    log(&format!(
        "{PREFIX} {} sequence(s), {} motif(s), {} hit(s)",
        document.sequences.len(),
        document.motif_count,
        sequence_hits
    ));
    if let Some(path) = region_path {
        fs::write(path, region_text).map_err(|error| error.to_string())?;
        log(&format!("{PREFIX} Wrote {}", path.display()));
    }
    if let Some(path) = sequence_path {
        fs::write(path, sequence_text).map_err(|error| error.to_string())?;
        log(&format!("{PREFIX} Wrote {}", path.display()));
    }
    Ok(MastTablesStats {
        sequences: sequence_hits,
        regions: sequence_hits,
        motifs: document.motif_count,
        region_path: region_path
            .map(|path| path.to_string_lossy().into_owned())
            .unwrap_or_default(),
        sequence_path: sequence_path
            .map(|path| path.to_string_lossy().into_owned())
            .unwrap_or_default(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Parse MAST XML page is missing widget #{name}"))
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

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let region_entry = widget::<gtk::Entry>(builder, "region_entry")?;
    let region_btn = widget::<gtk::Button>(builder, "region_btn")?;
    let sequence_entry = widget::<gtk::Entry>(builder, "sequence_entry")?;
    let sequence_btn = widget::<gtk::Button>(builder, "sequence_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &input_btn,
        &input_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select MAST XML",
    );
    super::file_chooser::bind_entry_chooser(
        &region_btn,
        &region_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Motif Region Table",
    );
    super::file_chooser::bind_entry_chooser(
        &sequence_btn,
        &sequence_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Sequence / Motif Table",
    );
    for entry in [&input_entry, &region_entry, &sequence_entry] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let xml_path = input_entry.text().trim().to_string();
        if xml_path.is_empty() || !Path::new(&xml_path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a MAST XML file."),
            );
            return;
        }
        let region_path = resolve_table_output(
            Path::new(&xml_path),
            &region_entry.text(),
            "MastMotifRegion.tab",
            "MotifRegion.tab",
        );
        let sequence_path = resolve_table_output(
            Path::new(&xml_path),
            &sequence_entry.text(),
            "MastSequenceInfo.tab",
            "SequenceInfo.tab",
        );
        append_log(
            &log_textview,
            &format!("{PREFIX} Parsing {xml_path} ..."),
        );
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                write_mast_tables(
                    Path::new(&xml_path),
                    Some(&region_path),
                    Some(&sequence_path),
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<MastTablesStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Parse MAST XML File\nSequence hits: {}\nMotif regions: {}\nMotifs: {}\nMotif region table: {}\nSequence info table: {}\n",
                            stats.sequences,
                            stats.regions,
                            stats.motifs,
                            stats.region_path,
                            stats.sequence_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Parse MAST XML\n\nError:\n{error}\n"),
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
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-mast-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn sample_xml(work: &Path) -> PathBuf {
        let path = work.join("result.xml");
        fs::write(
            &path,
            r#"<MAST version="5">
  <sequences>
    <sequence name="seq1" length="100">
      <seg from="1" to="100">
        <hit pos="10" idx="1" match="ACGT"/>
        <hit pos="20" idx="2" match="ACGTAC"/>
      </seg>
    </sequence>
    <sequence name="seq2" length="bad">
      <seg><hit pos="5" idx="3" match="A"/></seg>
    </sequence>
    <sequence name="no_hits" length="50"/>
  </sequences>
  <motifs>
    <motif db="db" id="m1" alt="m1" length="4" nsites="2" evalue="1e-5"/>
    <motif db="db" id="bad" length="x" nsites="1" evalue="0"/>
  </motifs>
</MAST>
"#,
        )
        .unwrap();
        path
    }

    #[test]
    fn writes_region_and_sequence_tables() {
        let work = temp_dir("tables");
        let xml = sample_xml(&work);
        let region = work.join("regions.tab");
        let sequence = work.join("sequences.tab");
        let mut logs = Vec::new();
        let stats = write_mast_tables(&xml, Some(&region), Some(&sequence), &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.sequences, 3);
        assert_eq!(stats.regions, 3);
        assert_eq!(stats.motifs, 1);
        assert_eq!(stats.region_path, region.to_string_lossy());
        assert_eq!(stats.sequence_path, sequence.to_string_lossy());
        assert_eq!(
            fs::read_to_string(&region).unwrap(),
            "seq1\t10\t13\tMotif-1\nseq1\t20\t25\tMotif-2\nseq2\t5\t5\tMotif-3\n"
        );
        assert_eq!(
            fs::read_to_string(&sequence).unwrap(),
            "SeqID\tSeqLength\tMotifId\tStart\tLength\nseq1\t100\t1\t10\t4\nseq1\t100\t2\t20\t6\nseq2\t0\t3\t5\t1\n"
        );
        assert_eq!(
            logs,
            vec![
                "[MastParse] 3 sequence(s), 1 motif(s), 3 hit(s)".to_string(),
                format!("[MastParse] Wrote {}", region.display()),
                format!("[MastParse] Wrote {}", sequence.display()),
            ]
        );

        let warning_xml = work.join("warning.xml");
        fs::write(
            &warning_xml,
            "<OTHER><sequences><sequence name=\"s\" length=\"1\"/></sequences></OTHER>",
        )
        .unwrap();
        let mut warning_logs = Vec::new();
        write_mast_tables(&warning_xml, None, None, &mut |message| {
            warning_logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(
            warning_logs[0],
            "[MastParse] Warning: root element is <OTHER>, not <MAST>"
        );

        let missing_section = work.join("missing-section.xml");
        fs::write(&missing_section, "<MAST></MAST>").unwrap();
        let error = write_mast_tables(&missing_section, None, None, &mut |_| {}).unwrap_err();
        assert_eq!(error, "No <sequences> section found in the MAST XML.");
        let invalid = work.join("invalid.xml");
        fs::write(&invalid, "<MAST>").unwrap();
        assert!(
            write_mast_tables(&invalid, None, None, &mut |_| {})
                .unwrap_err()
                .starts_with("Invalid XML:")
        );
        let error =
            write_mast_tables(&work.join("missing.xml"), None, None, &mut |_| {}).unwrap_err();
        assert_eq!(
            error,
            format!("MAST XML not found: {}", work.join("missing.xml").display())
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn output_paths_default_to_stem_and_allow_directories() {
        let work = temp_dir("paths");
        let xml = work.join("result.xml");
        assert_eq!(
            resolve_table_output(&xml, "", "MastMotifRegion.tab", "MotifRegion.tab"),
            work.join("result_MotifRegion.tab")
        );
        assert_eq!(
            resolve_table_output(
                &xml,
                &work.to_string_lossy(),
                "MastMotifRegion.tab",
                "MotifRegion.tab"
            ),
            work.join("MastMotifRegion.tab")
        );
        assert_eq!(
            resolve_table_output(
                &xml,
                &work.join("custom.tab").to_string_lossy(),
                "MastMotifRegion.tab",
                "MotifRegion.tab"
            ),
            work.join("custom.tab")
        );
        let _ = fs::remove_dir_all(work);
    }
}
