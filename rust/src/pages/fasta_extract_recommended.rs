use std::cell::RefCell;
use std::collections::HashSet;
use std::fs::File;
use std::io::{BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;
use std::rc::Rc;

use bzip2::read::MultiBzDecoder;
use gtk::prelude::*;
use gtk::{gio, glib};
use lzma_rust2::XzReader;
use regex::{Regex, RegexBuilder};

use super::RunState;
use super::table_cast::py_splitlines;

const DEFAULT_ID_TEXT: &str = "# One ID per line (lines starting with # are ignored), e.g.\n# Unigene_1\n# Unigene_2\n# Or a chromosomal range:  ID, start, end\n# Chr_1, 100000, 102000\n";
const ID_FILE_LINE_LIMIT: usize = 10_000;
const DIALOG_PREVIEW_CHARS: usize = 50_000;

fn sanitize_ids(raw_text: &str) -> Vec<String> {
    let mut clean_ids = Vec::new();
    for raw_line in py_splitlines(raw_text) {
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if line.contains(',') {
            clean_ids.push(line.to_string());
            continue;
        }
        let line = line
            .trim_start_matches(|character| character == '>' || character == '<')
            .trim();
        let Some(token) = line.split_whitespace().next() else {
            continue;
        };
        let mut seq_id = token.to_string();
        if seq_id.starts_with("sp|") || seq_id.starts_with("tr|") {
            let parts: Vec<&str> = seq_id.split('|').collect();
            if parts.len() >= 2 {
                seq_id = parts[1].to_string();
            }
        }
        clean_ids.push(seq_id);
    }
    clean_ids
}

enum PatternMatcher {
    Exact(HashSet<Vec<u8>>),
    Folded(HashSet<String>),
    Regex(Vec<Regex>),
}

fn same_file(input: &Path, output: &Path) -> bool {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if let (Ok(input_meta), Ok(output_meta)) =
            (std::fs::metadata(input), std::fs::metadata(output))
        {
            if input_meta.dev() == output_meta.dev() && input_meta.ino() == output_meta.ino() {
                return true;
            }
        }
    }
    match (std::fs::canonicalize(input), std::fs::canonicalize(output)) {
        (Ok(input_path), Ok(output_path)) => input_path == output_path,
        _ => false,
    }
}

fn open_fasta_reader(path: &Path) -> Result<mmft::Reader, String> {
    let mut file = File::open(path).map_err(|error| error.to_string())?;
    let mut magic = [0u8; 6];
    let bytes = file.read(&mut magic).map_err(|error| error.to_string())?;
    file.seek(SeekFrom::Start(0))
        .map_err(|error| error.to_string())?;
    if bytes >= 3 && &magic[..3] == b"BZh" {
        return Ok(mmft::Reader::new(MultiBzDecoder::new(file)));
    }
    if bytes >= 6 && &magic[..6] == b"\xfd7zXZ\0" {
        return Ok(mmft::Reader::new(XzReader::new(file, true)));
    }
    mmft::open(path).map_err(|error| error.to_string())
}

fn run_extraction(
    input: &str,
    output: &str,
    ids: &[String],
    filter: bool,
    contain: bool,
    case_insensitive: bool,
) -> Result<String, String> {
    let input_path = Path::new(input);
    let output_path = Path::new(output);
    if same_file(input_path, output_path) {
        return Err("input and output files cannot be the same".to_string());
    }
    let pattern_ids: Vec<String> = ids.iter().filter(|id| !id.is_empty()).cloned().collect();
    let patterns = if contain {
        let mut regexes = Vec::with_capacity(pattern_ids.len());
        for id in &pattern_ids {
            let translated = super::go_regex::translate(id);
            match RegexBuilder::new(&translated)
                .case_insensitive(case_insensitive)
                .build()
            {
                Ok(regex) => regexes.push(regex),
                Err(error) => {
                    return Err(format!("invalid regular expression '{id}': {error}"));
                }
            }
        }
        PatternMatcher::Regex(regexes)
    } else if case_insensitive {
        PatternMatcher::Folded(pattern_ids.iter().map(|id| id.to_lowercase()).collect())
    } else {
        PatternMatcher::Exact(
            pattern_ids
                .iter()
                .map(|id| id.as_bytes().to_vec())
                .collect(),
        )
    };
    let mut reader = open_fasta_reader(input_path)?;
    let output_file = File::create(output_path).map_err(|error| error.to_string())?;
    let mut writer = BufWriter::new(output_file);
    while let Some(record) = reader.next().map_err(|error| error.to_string())? {
        let matched = match &patterns {
            PatternMatcher::Exact(ids) => ids.contains(record.id()),
            PatternMatcher::Folded(ids) => {
                ids.contains(&String::from_utf8_lossy(record.id()).to_lowercase())
            }
            PatternMatcher::Regex(regexes) => {
                let record_id = String::from_utf8_lossy(record.id());
                regexes.iter().any(|regex| regex.is_match(&record_id))
            }
        };
        if matched == filter {
            continue;
        }
        if let Some(qual) = record.qual {
            writer.write_all(b"@").map_err(|error| error.to_string())?;
            writer
                .write_all(record.head)
                .map_err(|error| error.to_string())?;
            writer.write_all(b"\n").map_err(|error| error.to_string())?;
            writer
                .write_all(record.raw)
                .map_err(|error| error.to_string())?;
            writer
                .write_all(b"\n+\n")
                .map_err(|error| error.to_string())?;
            writer.write_all(qual).map_err(|error| error.to_string())?;
            writer.write_all(b"\n").map_err(|error| error.to_string())?;
        } else {
            write_seqkit_fasta(&mut writer, record.head, record.raw)
                .map_err(|error| error.to_string())?;
        }
    }
    writer.flush().map_err(|error| error.to_string())?;
    if pattern_ids.is_empty() {
        Ok("[WARN] 0 patterns loaded from file\n".to_string())
    } else {
        Ok(format!(
            "[INFO] {} patterns loaded from file\n",
            pattern_ids.len()
        ))
    }
}

fn write_seqkit_fasta(
    writer: &mut impl Write,
    head: &[u8],
    raw_sequence: &[u8],
) -> std::io::Result<()> {
    writer.write_all(b">")?;
    writer.write_all(head)?;
    writer.write_all(b"\n")?;
    let sequence: Vec<u8> = raw_sequence
        .iter()
        .copied()
        .filter(|byte| *byte != b'\n' && *byte != b'\r')
        .collect();
    if sequence.is_empty() {
        writer.write_all(b"\n")?;
        return Ok(());
    }
    for chunk in sequence.chunks(60) {
        writer.write_all(chunk)?;
        writer.write_all(b"\n")?;
    }
    Ok(())
}

fn id_list_file_text(path: &Path) -> Result<String, String> {
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    let raw = String::from_utf8_lossy(&bytes);
    let normalized = raw.replace("\r\n", "\n").replace('\r', "\n");
    let mut output = String::new();
    for (index, line) in normalized.split_inclusive('\n').enumerate() {
        if index >= ID_FILE_LINE_LIMIT {
            output.push_str("\n# ... (Truncated to first 10000 lines) ...\n");
            break;
        }
        output.push_str(line);
    }
    Ok(output)
}

fn output_preview(path: &Path) -> Result<(String, bool), String> {
    let max_bytes = DIALOG_PREVIEW_CHARS * 4;
    let mut limited = File::open(path)
        .map_err(|error| error.to_string())?
        .take(max_bytes as u64);
    let mut buffer = Vec::new();
    limited
        .read_to_end(&mut buffer)
        .map_err(|error| error.to_string())?;
    let hit_cap = buffer.len() == max_bytes;
    let text = match String::from_utf8(buffer) {
        Ok(text) => text,
        Err(error) => {
            let utf8_error = error.utf8_error();
            let valid_up_to = utf8_error.valid_up_to();
            let incomplete = utf8_error.error_len().is_none();
            let bytes = error.into_bytes();
            if incomplete && hit_cap {
                String::from_utf8_lossy(&bytes[..valid_up_to]).into_owned()
            } else {
                return Err("stream did not contain valid UTF-8".to_string());
            }
        }
    };
    let truncated = text.chars().count() >= DIALOG_PREVIEW_CHARS;
    let preview = text.chars().take(DIALOG_PREVIEW_CHARS).collect();
    Ok((preview, truncated))
}

fn show_result_dialog(
    window: &gtk::Window,
    output_path: &Path,
    dialog_slot: &Rc<RefCell<Option<gtk::Window>>>,
) {
    let content = match output_preview(output_path) {
        Ok((mut text, truncated)) => {
            if truncated {
                text.push_str("\n\n... (Preview truncated)");
            }
            text
        }
        Err(error) => format!("Failed to read output: {error}"),
    };
    let dialog = gtk::Window::new();
    dialog.set_title(Some("Extraction Results"));
    dialog.set_transient_for(Some(window));
    dialog.set_modal(true);
    dialog.set_default_size(600, 400);
    let scrolled = gtk::ScrolledWindow::new();
    let textview = gtk::TextView::new();
    textview.set_editable(false);
    textview.set_monospace(true);
    textview.buffer().set_text(&content);
    scrolled.set_child(Some(&textview));
    dialog.set_child(Some(&scrolled));
    *dialog_slot.borrow_mut() = Some(dialog.clone());
    dialog.present();
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Fasta Extract page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_fasta_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_fasta_entry")?;
    let input_browse_btn = widget::<gtk::Button>(builder, "input_fasta_btn")?;
    let output_browse_btn = widget::<gtk::Button>(builder, "output_fasta_btn")?;
    let id_textview = widget::<gtk::TextView>(builder, "id_list_textview")?;
    let id_list_btn = widget::<gtk::Button>(builder, "id_list_file_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let opt_show_dialog = widget::<gtk::CheckButton>(builder, "opt_show_dialog")?;
    let mode_extract = widget::<gtk::CheckButton>(builder, "mode_extract")?;
    let mode_filter = widget::<gtk::CheckButton>(builder, "mode_filter")?;
    let match_mode = widget::<gtk::CheckButton>(builder, "match_mode")?;
    let contain_mode = widget::<gtk::CheckButton>(builder, "contain_mode")?;
    let opt_full_word = widget::<gtk::CheckButton>(builder, "opt_full_word")?;
    let opt_case_insensitive = widget::<gtk::CheckButton>(builder, "opt_case_insensitive")?;

    id_textview.buffer().set_text(DEFAULT_ID_TEXT);
    mode_extract.set_active(true);
    match_mode.set_active(true);
    // The Python controller enables this checkbox but never passes a
    // full-word option to the extraction matcher.
    opt_full_word.set_active(true);

    bind_file_chooser(
        &input_browse_btn,
        &input_entry,
        window,
        ChooserMode::OpenFile,
        "Select Input Fasta",
    );
    bind_file_chooser(
        &output_browse_btn,
        &output_entry,
        window,
        ChooserMode::SaveFile,
        "Save Output Fasta",
    );

    {
        let window = window.clone();
        let id_textview = id_textview.clone();
        let log_textview = log_textview.clone();
        id_list_btn.connect_clicked(move |_| {
            let dialog = super::file_chooser::create_dialog("Select ID List File");
            let id_textview = id_textview.clone();
            let log_textview = log_textview.clone();
            dialog.open(Some(&window), None::<&gio::Cancellable>, move |result| {
                let Ok(file) = result else {
                    return;
                };
                let Some(path) = file.path() else {
                    return;
                };
                match id_list_file_text(&path) {
                    Ok(text) => id_textview.buffer().set_text(&text),
                    Err(error) => set_log(
                        &log_textview,
                        &format!("Error: Failed to read ID list file: {error}"),
                    ),
                }
            });
        });
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_entry_for_run = input_entry.clone();
    let output_entry_for_run = output_entry.clone();
    let id_textview_for_run = id_textview.clone();
    let log_for_run = log_textview.clone();
    let mode_filter_for_run = mode_filter.clone();
    let contain_mode_for_run = contain_mode.clone();
    let case_insensitive_for_run = opt_case_insensitive.clone();
    let show_dialog_for_run = opt_show_dialog.clone();
    let window_for_run = window.clone();
    let dialog_slot = Rc::new(RefCell::new(None::<gtk::Window>));
    run_button.connect_clicked(move |_| {
        let input_fasta = input_entry_for_run.text().trim().to_string();
        let output_fasta = output_entry_for_run.text().trim().to_string();
        let raw_id_text = read_text(&id_textview_for_run).trim().to_string();
        if input_fasta.is_empty() || output_fasta.is_empty() || raw_id_text.is_empty() {
            set_log(
                &log_for_run,
                "Error: Input Fasta, Output Fasta, or ID list is missing.",
            );
            return;
        }
        let clean_ids = sanitize_ids(&raw_id_text);
        if clean_ids.is_empty() {
            set_log(&log_for_run, "Error: No valid IDs found after parsing.");
            return;
        }

        let filter = mode_filter_for_run.is_active();
        let contain = contain_mode_for_run.is_active();
        let case_insensitive = case_insensitive_for_run.is_active();
        let log_for_done = log_for_run.clone();
        let show_dialog_for_done = show_dialog_for_run.clone();
        let window_for_done = window_for_run.clone();
        let output_for_done = output_fasta.clone();
        let dialog_slot_for_done = dialog_slot.clone();
        state.run(
            move || {
                run_extraction(
                    &input_fasta,
                    &output_fasta,
                    &clean_ids,
                    filter,
                    contain,
                    case_insensitive,
                )
            },
            move |result| match result {
                Ok(output) => {
                    set_log(
                        &log_for_done,
                        &format!("Extraction completed successfully.\n{output}"),
                    );
                    if show_dialog_for_done.is_active() {
                        show_result_dialog(
                            &window_for_done,
                            Path::new(&output_for_done),
                            &dialog_slot_for_done,
                        );
                    }
                }
                Err(error) => {
                    set_log(&log_for_done, &format!("Error during extraction:\n{error}"));
                }
            },
        );
    });

    Ok(())
}

fn set_log(view: &gtk::TextView, text: &str) {
    view.buffer().set_text(text);
}

fn read_text(view: &gtk::TextView) -> String {
    let buffer = view.buffer();
    buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string()
}

fn bind_file_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    mode: ChooserMode,
    title: &'static str,
) {
    let mode = match mode {
        ChooserMode::OpenFile => super::file_chooser::ChooserMode::Open,
        ChooserMode::SaveFile => super::file_chooser::ChooserMode::Save,
    };
    super::file_chooser::bind_entry_chooser(button, entry, window, mode, title);
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-extract-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    #[test]
    fn sanitize_ids_matches_python() {
        let raw = "# comment\nUnigene_1\n>Unigene_2 desc\n><Unigene_3\nsp|P12345|GENE desc\ntr|Q9XYZ|X\nChr_1, 100000, 102000\n>Chr_2, 1, 2\nsp|\n>\n   spaced   desc\nACGT\n#comma, ignored\n";
        assert_eq!(
            sanitize_ids(raw),
            vec![
                "Unigene_1",
                "Unigene_2",
                "Unigene_3",
                "P12345",
                "Q9XYZ",
                "Chr_1, 100000, 102000",
                ">Chr_2, 1, 2",
                "",
                "spaced",
                "ACGT"
            ]
        );
        assert!(sanitize_ids(DEFAULT_ID_TEXT).is_empty());
    }

    #[test]
    fn id_list_file_truncates_like_python() {
        let root = temp_path("ids");
        std::fs::create_dir_all(&root).unwrap();
        let file = root.join("ids.txt");
        let text: String = (0..10_001).map(|index| format!("ID{index}\n")).collect();
        std::fs::write(&file, text).unwrap();
        let loaded = id_list_file_text(&file).unwrap();
        assert!(loaded.starts_with("ID0\nID1\n"));
        assert!(loaded.ends_with("\n# ... (Truncated to first 10000 lines) ...\n"));
        assert!(!loaded.contains("ID10000"));
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn output_preview_matches_python() {
        let root = temp_path("preview");
        std::fs::create_dir_all(&root).unwrap();
        let exact = root.join("exact.fa");
        std::fs::write(&exact, "A".repeat(DIALOG_PREVIEW_CHARS)).unwrap();
        let (preview, truncated) = output_preview(&exact).unwrap();
        assert_eq!(preview.chars().count(), DIALOG_PREVIEW_CHARS);
        assert!(truncated);
        let short = root.join("short.fa");
        std::fs::write(&short, "A".repeat(DIALOG_PREVIEW_CHARS - 1)).unwrap();
        let (preview, truncated) = output_preview(&short).unwrap();
        assert_eq!(preview.chars().count(), DIALOG_PREVIEW_CHARS - 1);
        assert!(!truncated);
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn mmft_extraction_matches_seqkit_exact_filter_regex_and_case_rules() {
        let root = temp_path("mmft");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("input.fa");
        let output = root.join("output.fa");
        std::fs::write(&input, ">Seq1 desc\nACGT\n>Seq2\nTTTT\n>Seq3\nGGGG\n").unwrap();
        let info = run_extraction(
            &input.to_string_lossy(),
            &output.to_string_lossy(),
            &["Seq1".to_string(), "Seq3".to_string()],
            false,
            false,
            false,
        )
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            ">Seq1 desc\nACGT\n>Seq3\nGGGG\n"
        );
        assert_eq!(info, "[INFO] 2 patterns loaded from file\n");

        let filtered = root.join("filtered.fa");
        run_extraction(
            &input.to_string_lossy(),
            &filtered.to_string_lossy(),
            &["Seq1".to_string()],
            true,
            false,
            false,
        )
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(&filtered).unwrap(),
            ">Seq2\nTTTT\n>Seq3\nGGGG\n"
        );

        let regex_out = root.join("regex.fa");
        run_extraction(
            &input.to_string_lossy(),
            &regex_out.to_string_lossy(),
            &["Seq".to_string()],
            false,
            true,
            false,
        )
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(&regex_out).unwrap(),
            ">Seq1 desc\nACGT\n>Seq2\nTTTT\n>Seq3\nGGGG\n"
        );

        let case_out = root.join("case.fa");
        run_extraction(
            &input.to_string_lossy(),
            &case_out.to_string_lossy(),
            &["seq1".to_string()],
            false,
            false,
            true,
        )
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(&case_out).unwrap(),
            ">Seq1 desc\nACGT\n"
        );

        let no_case_out = root.join("no-case.fa");
        run_extraction(
            &input.to_string_lossy(),
            &no_case_out.to_string_lossy(),
            &["seq1".to_string()],
            false,
            false,
            false,
        )
        .unwrap();
        assert_eq!(std::fs::read_to_string(&no_case_out).unwrap(), "");

        let regex_case_out = root.join("regex-case.fa");
        run_extraction(
            &input.to_string_lossy(),
            &regex_case_out.to_string_lossy(),
            &["seq".to_string()],
            false,
            true,
            true,
        )
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(&regex_case_out).unwrap(),
            ">Seq1 desc\nACGT\n>Seq2\nTTTT\n>Seq3\nGGGG\n"
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn mmft_extraction_preserves_fastq_and_refuses_same_path() {
        let root = temp_path("mmft-fastq");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("input.fq");
        let output = root.join("output.fq");
        std::fs::write(&input, "@r1 desc\nACGT\n+\nIIII\n@r2\nTTTT\n+\nIIII\n").unwrap();
        run_extraction(
            &input.to_string_lossy(),
            &output.to_string_lossy(),
            &["r1".to_string()],
            false,
            false,
            false,
        )
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            "@r1 desc\nACGT\n+\nIIII\n"
        );

        let original = ">Seq1\nACGT\n>Seq2\nTTTT\n";
        std::fs::write(&input, original).unwrap();
        let error = run_extraction(
            &input.to_string_lossy(),
            &input.to_string_lossy(),
            &["Seq1".to_string()],
            false,
            false,
            false,
        )
        .unwrap_err();
        assert_eq!(error, "input and output files cannot be the same");
        assert_eq!(std::fs::read_to_string(&input).unwrap(), original);

        let invalid = run_extraction(
            &input.to_string_lossy(),
            &output.to_string_lossy(),
            &["(".to_string()],
            false,
            true,
            false,
        )
        .unwrap_err();
        assert!(invalid.contains("invalid regular expression"), "{invalid}");
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn fasta_output_preserves_spaces_empty_records_and_seqkit_wrapping() {
        let root = temp_path("seqkit-fasta-format");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("input.fa");
        let output = root.join("output.fa");
        let long = "A".repeat(70);
        std::fs::write(
            &input,
            format!(">Space\nAC GT\tTT\n>Empty\n\n>Long\n{long}\n>Multi\nACGT\nTTAA\n"),
        )
        .unwrap();
        run_extraction(
            &input.to_string_lossy(),
            &output.to_string_lossy(),
            &[
                "Space".to_string(),
                "Empty".to_string(),
                "Long".to_string(),
                "Multi".to_string(),
            ],
            false,
            false,
            false,
        )
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(&output).unwrap(),
            format!(
                ">Space\nAC GT\tTT\n>Empty\n\n>Long\n{}\n{}\n>Multi\nACGTTTAA\n",
                "A".repeat(60),
                "A".repeat(10)
            )
        );

        let empty_patterns = root.join("empty-patterns.fa");
        let info = run_extraction(
            &input.to_string_lossy(),
            &empty_patterns.to_string_lossy(),
            &[String::new()],
            false,
            false,
            false,
        )
        .unwrap();
        assert_eq!(info, "[WARN] 0 patterns loaded from file\n");
        assert_eq!(std::fs::read_to_string(&empty_patterns).unwrap(), "");
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn reads_bzip2_xz_and_zstd_inputs_like_seqkit() {
        use std::io::Write;

        let root = temp_path("compressed");
        std::fs::create_dir_all(&root).unwrap();
        let data = b">S1\nACGT\n>S2\nTTTT\n";

        let bzip_input = root.join("input.fa.bz2");
        let mut bzip = bzip2::write::BzEncoder::new(
            std::fs::File::create(&bzip_input).unwrap(),
            bzip2::Compression::best(),
        );
        bzip.write_all(data).unwrap();
        bzip.finish().unwrap();
        let bzip_output = root.join("bzip.fa");
        run_extraction(
            &bzip_input.to_string_lossy(),
            &bzip_output.to_string_lossy(),
            &["S1".to_string()],
            false,
            false,
            false,
        )
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(&bzip_output).unwrap(),
            ">S1\nACGT\n"
        );

        let xz_input = root.join("input.fa.xz");
        let mut xz = lzma_rust2::XzWriter::new(
            std::fs::File::create(&xz_input).unwrap(),
            lzma_rust2::XzOptions::with_preset(6),
        )
        .unwrap();
        xz.write_all(data).unwrap();
        xz.finish().unwrap();
        let xz_output = root.join("xz.fa");
        run_extraction(
            &xz_input.to_string_lossy(),
            &xz_output.to_string_lossy(),
            &["S2".to_string()],
            false,
            false,
            false,
        )
        .unwrap();
        assert_eq!(std::fs::read_to_string(&xz_output).unwrap(), ">S2\nTTTT\n");

        let zstd_input = root.join("input.fa.zst");
        std::fs::write(&zstd_input, zstd::encode_all(&data[..], 3).unwrap()).unwrap();
        let zstd_output = root.join("zstd.fa");
        run_extraction(
            &zstd_input.to_string_lossy(),
            &zstd_output.to_string_lossy(),
            &["S1".to_string()],
            false,
            false,
            false,
        )
        .unwrap();
        assert_eq!(
            std::fs::read_to_string(&zstd_output).unwrap(),
            ">S1\nACGT\n"
        );
        let _ = std::fs::remove_dir_all(root);
    }
}
