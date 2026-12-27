use std::fs::File;
use std::io::Write;
use std::path::{Component, Path, PathBuf};

use gtk::glib;
use gtk::prelude::*;
use num_bigint::BigInt;

use super::RunState;
use super::python_numeric::{bigint_is_positive, bigint_to_usize_saturating};
use super::python_unicode::python_lower;
use super::table_cast::{py_splitlines, python_repr};

const DISPLAY_LIMIT: usize = 1_000_000;
const TRUNCATION_NOTE: &str = "\n# ... Result truncated at 1,000,000 characters. Set an Output File to save the full result. ...\n";

#[derive(Clone, Debug)]
pub struct ManipulateOptions {
    pub reverse: bool,
    pub complement: bool,
    pub rna: bool,
    pub uppercase: bool,
    pub lowercase: bool,
    pub only_ids: bool,
    pub only_seqs: bool,
    pub one_line: bool,
    pub bases_per_line: usize,
}

impl Default for ManipulateOptions {
    fn default() -> Self {
        Self {
            reverse: false,
            complement: false,
            rna: false,
            uppercase: false,
            lowercase: false,
            only_ids: false,
            only_seqs: false,
            one_line: true,
            bases_per_line: 60,
        }
    }
}

#[derive(Debug)]
pub struct ManipulateOutcome {
    pub count: usize,
    pub preview: String,
    pub truncated: bool,
}

fn complement_base(base: char) -> char {
    match base {
        'A' => 'T',
        'C' => 'G',
        'G' => 'C',
        'T' => 'A',
        'U' => 'A',
        'N' => 'N',
        'R' => 'Y',
        'Y' => 'R',
        'S' => 'S',
        'W' => 'W',
        'K' => 'M',
        'M' => 'K',
        'B' => 'V',
        'V' => 'B',
        'D' => 'H',
        'H' => 'D',
        'a' => 't',
        'c' => 'g',
        'g' => 'c',
        't' => 'a',
        'u' => 'a',
        'n' => 'n',
        'r' => 'y',
        'y' => 'r',
        's' => 's',
        'w' => 'w',
        'k' => 'm',
        'm' => 'k',
        'b' => 'v',
        'v' => 'b',
        'd' => 'h',
        'h' => 'd',
        other => other,
    }
}

pub fn complement_sequence(sequence: &str) -> String {
    sequence.chars().map(complement_base).collect()
}

pub fn transform_record(record_id: &str, sequence: &str, options: &ManipulateOptions) -> String {
    let mut result = sequence.to_string();
    if options.reverse {
        result = result.chars().rev().collect();
    }
    if options.complement {
        result = complement_sequence(&result);
    }
    if options.rna {
        result = result.replace('T', "U").replace('t', "u");
    }
    if options.uppercase {
        result = result
            .chars()
            .flat_map(|character| character.to_uppercase())
            .collect();
    } else if options.lowercase {
        result = python_lower(&result);
    }

    if options.only_ids {
        return format!(">{record_id}");
    }
    let body = if options.one_line {
        result
    } else {
        let width = options.bases_per_line.max(1);
        let characters: Vec<char> = result.chars().collect();
        characters
            .chunks(width)
            .map(|chunk| chunk.iter().collect::<String>())
            .collect::<Vec<String>>()
            .join("\n")
    };
    if options.only_seqs {
        body
    } else {
        format!(">{record_id}\n{body}")
    }
}

pub(crate) fn decode_utf8_ignore(bytes: &[u8]) -> String {
    let mut output = String::new();
    let mut remaining = bytes;
    loop {
        match std::str::from_utf8(remaining) {
            Ok(valid) => {
                output.push_str(valid);
                break;
            }
            Err(error) => {
                let valid_up_to = error.valid_up_to();
                if valid_up_to > 0 {
                    if let Ok(valid) = std::str::from_utf8(&remaining[..valid_up_to]) {
                        output.push_str(valid);
                    }
                }
                let invalid_length = error.error_len().unwrap_or(remaining.len() - valid_up_to);
                remaining = &remaining[valid_up_to + invalid_length..];
                if remaining.is_empty() {
                    break;
                }
            }
        }
    }
    output
}

pub(crate) fn split_universal_lines(text: &str) -> Vec<&str> {
    let mut lines = Vec::new();
    let mut start = 0usize;
    let mut characters = text.char_indices().peekable();
    while let Some((index, character)) = characters.next() {
        if character != '\n' && character != '\r' {
            continue;
        }
        lines.push(&text[start..index]);
        start = index + character.len_utf8();
        if character == '\r'
            && let Some(&(next_index, '\n')) = characters.peek()
        {
            characters.next();
            start = next_index + 1;
        }
    }
    if start < text.len() {
        lines.push(&text[start..]);
    }
    lines
}

fn records_from_lines<'a>(lines: impl IntoIterator<Item = &'a str>) -> Vec<(String, String)> {
    let mut records: Vec<(String, String)> = Vec::new();
    let mut current_id: Option<String> = None;
    let mut sequence = String::new();
    for raw in lines {
        let line = raw.trim();
        if line.is_empty() {
            continue;
        }
        if let Some(header) = line.strip_prefix('>') {
            if let Some(record_id) = current_id.take() {
                records.push((record_id, std::mem::take(&mut sequence)));
            }
            let header = header.trim();
            let record_id = header.split_whitespace().next().unwrap_or("Unnamed");
            current_id = Some(record_id.to_string());
        } else {
            if current_id.is_none() {
                current_id = Some("Query".to_string());
            }
            for part in line.split_whitespace() {
                sequence.push_str(part);
            }
        }
    }
    if let Some(record_id) = current_id {
        records.push((record_id, sequence));
    }
    records
}

pub(crate) fn records_from_file(path: &Path) -> Result<Vec<(String, String)>, String> {
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    let text = decode_utf8_ignore(&bytes);
    Ok(records_from_lines(split_universal_lines(&text)))
}

pub(crate) fn records_from_text(text: &str) -> Vec<(String, String)> {
    records_from_lines(py_splitlines(text))
}

pub fn manipulate_sequences(
    input_path: Option<&Path>,
    pasted_text: &str,
    output_path: Option<&Path>,
    options: &ManipulateOptions,
) -> Result<ManipulateOutcome, String> {
    let records = match input_path {
        Some(path) => records_from_file(path)?,
        None => records_from_text(pasted_text),
    };
    let output = output_path.filter(|path| !path.as_os_str().is_empty());
    let mut output_file = match output {
        Some(path) => Some(File::create(path).map_err(|error| error.to_string())?),
        None => None,
    };
    if records.is_empty() {
        return Err("No FASTA records found in input.".to_string());
    }

    let mut preview = String::new();
    let mut shown = 0usize;
    let mut truncated = false;
    for (record_id, sequence) in &records {
        let text = transform_record(record_id, sequence, options);
        let line = format!("{text}\n");
        if let Some(file) = output_file.as_mut() {
            file.write_all(line.as_bytes())
                .map_err(|error| error.to_string())?;
        }
        if shown < DISPLAY_LIMIT {
            let remaining = DISPLAY_LIMIT - shown;
            let mut characters = line.chars();
            let mut take = String::new();
            let mut taken = 0usize;
            for _ in 0..remaining {
                match characters.next() {
                    Some(character) => {
                        take.push(character);
                        taken += 1;
                    }
                    None => break,
                }
            }
            if characters.next().is_some() {
                truncated = true;
            }
            shown += taken;
            preview.push_str(&take);
        } else {
            truncated = true;
        }
    }
    if truncated {
        preview.push_str(TRUNCATION_NOTE);
    }
    Ok(ManipulateOutcome {
        count: records.len(),
        preview,
        truncated,
    })
}

pub(crate) fn python_abspath(path: &Path) -> PathBuf {
    let absolute = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()
            .map(|cwd| cwd.join(path))
            .unwrap_or_else(|_| path.to_path_buf())
    };
    normalize_path(&absolute)
}

fn normalize_path(path: &Path) -> PathBuf {
    let mut result = PathBuf::new();
    for component in path.components() {
        match component {
            Component::Prefix(prefix) => result.push(prefix.as_os_str()),
            Component::RootDir => result.push(Component::RootDir.as_os_str()),
            Component::CurDir => {}
            Component::ParentDir => {
                result.pop();
            }
            Component::Normal(part) => result.push(part),
        }
    }
    if result.as_os_str().is_empty() {
        result.push(".");
    }
    result
}

fn directory_output_path(input_path: Option<&str>, directory: &str) -> String {
    let name = match input_path.map(super::python_stem::python_stem) {
        Some(stem) => format!("{}_manipulated.fasta", stem),
        None => "manipulated.fasta".to_string(),
    };
    Path::new(directory)
        .join(name)
        .to_string_lossy()
        .into_owned()
}

#[allow(dead_code)]
fn parse_positive_width(raw: &str) -> Result<usize, String> {
    Ok(bigint_to_usize_saturating(&parse_positive_width_exact(
        raw,
    )?))
}

fn parse_positive_width_exact(raw: &str) -> Result<BigInt, String> {
    let value = super::python_numeric::parse_python_bigint(raw).ok_or_else(|| {
        format!(
            "Error: Bases per Line must be a positive integer, got {}.",
            python_repr(raw)
        )
    })?;
    if !bigint_is_positive(&value) {
        return Err(format!(
            "Error: Bases per Line must be a positive integer, got {}.",
            python_repr(raw)
        ));
    }
    Ok(value)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Sequence Manipulate page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_notebook = widget::<gtk::Notebook>(builder, "input_notebook")?;
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_browse_btn = widget::<gtk::Button>(builder, "input_browse_btn")?;
    let input_textview = widget::<gtk::TextView>(builder, "input_textview")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_browse_btn = widget::<gtk::Button>(builder, "output_browse_btn")?;
    let reverse_check = widget::<gtk::CheckButton>(builder, "reverse_check")?;
    let complement_check = widget::<gtk::CheckButton>(builder, "complement_check")?;
    let rna_check = widget::<gtk::CheckButton>(builder, "rna_check")?;
    let only_ids_check = widget::<gtk::CheckButton>(builder, "only_ids_check")?;
    let only_seqs_check = widget::<gtk::CheckButton>(builder, "only_seqs_check")?;
    let uppercase_check = widget::<gtk::CheckButton>(builder, "uppercase_check")?;
    let lowercase_check = widget::<gtk::CheckButton>(builder, "lowercase_check")?;
    let one_line_check = widget::<gtk::CheckButton>(builder, "one_line_check")?;
    let bases_per_line_entry = widget::<gtk::Entry>(builder, "bases_per_line_entry")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let clean_button = widget::<gtk::Button>(builder, "clean_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let output_notebook = widget::<gtk::Notebook>(builder, "output_notebook")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(
        &input_browse_btn,
        &input_entry,
        window,
        ChooserMode::OpenFile,
        "Select Input Fasta File",
    );
    bind_file_chooser(
        &output_browse_btn,
        &output_entry,
        window,
        ChooserMode::SaveFile,
        "Save Output Fasta File",
    );
    attach_input_drop(&input_entry);
    attach_output_drop(&output_entry, &input_entry);

    make_exclusive(&only_ids_check, &only_seqs_check);
    make_exclusive(&uppercase_check, &lowercase_check);
    let bases_for_one_line = bases_per_line_entry.clone();
    one_line_check.connect_toggled(move |button| {
        bases_for_one_line.set_sensitive(!button.is_active());
    });
    bases_per_line_entry.set_sensitive(!one_line_check.is_active());

    let result_for_clean = result_textview.clone();
    let log_for_clean = log_textview.clone();
    let progress_for_clean = progress_bar.clone();
    clean_button.connect_clicked(move |_| {
        set_result(&result_for_clean, "");
        log_for_clean.buffer().set_text("");
        progress_for_clean.set_fraction(0.0);
    });

    let state = RunState::new(run_button.clone(), progress_bar);
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    let notebook_for_run = output_notebook.clone();
    let clean_for_run = clean_button.clone();
    run_button.connect_clicked(move |_| {
        let mut input_path: Option<String> = None;
        let mut pasted_text = String::new();
        if input_notebook.current_page() == Some(0) {
            let path = input_entry.text().trim().to_string();
            if path.is_empty() || !Path::new(&path).is_file() {
                append_log(
                    &log_for_run,
                    &format!(
                        "Error: Input FASTA file not found: {}",
                        if path.is_empty() { "(not set)" } else { &path }
                    ),
                );
                return;
            }
            input_path = Some(path);
        } else {
            pasted_text = read_text(&input_textview);
            if pasted_text.trim().is_empty() {
                append_log(&log_for_run, "Error: Paste Input is empty.");
                return;
            }
        }

        let mut output_path = output_entry.text().trim().to_string();
        if !output_path.is_empty() && Path::new(&output_path).is_dir() {
            output_path = directory_output_path(input_path.as_deref(), &output_path);
            output_entry.set_text(&output_path);
        }
        if !output_path.is_empty() {
            let absolute = python_abspath(Path::new(&output_path));
            let out_dir = absolute
                .parent()
                .map(Path::to_path_buf)
                .unwrap_or_else(|| absolute.clone());
            if !out_dir.is_dir() {
                append_log(
                    &log_for_run,
                    &format!(
                        "Error: Output directory does not exist: {}",
                        out_dir.display()
                    ),
                );
                return;
            }
        }

        let one_line = one_line_check.is_active();
        let (bases_per_line, bases_per_line_text) = if one_line {
            (60, "60".to_string())
        } else {
            let raw_width = bases_per_line_entry.text().trim().to_string();
            match parse_positive_width_exact(&raw_width) {
                Ok(width) => (
                    bigint_to_usize_saturating(&width),
                    width.to_string(),
                ),
                Err(error) => {
                    append_log(&log_for_run, &error);
                    return;
                }
            }
        };
        let options = ManipulateOptions {
            reverse: reverse_check.is_active(),
            complement: complement_check.is_active(),
            rna: rna_check.is_active(),
            uppercase: uppercase_check.is_active(),
            lowercase: lowercase_check.is_active(),
            only_ids: only_ids_check.is_active(),
            only_seqs: only_seqs_check.is_active(),
            one_line,
            bases_per_line,
        };
        let source_label = input_path.as_deref().unwrap_or("Paste Input");
        let destination = if output_path.is_empty() {
            " (Result only)".to_string()
        } else {
            format!(" -> {output_path}")
        };
        append_log(
            &log_for_run,
            &format!("[Manipulate] Starting: {source_label}{destination}"),
        );
        append_log(
            &log_for_run,
            &format!(
                "[Manipulate] Options: reverse={}, complement={}, rna={}, uppercase={}, lowercase={}, only_ids={}, only_seqs={}, one_line={}, bases_per_line={}",
                py_bool(options.reverse),
                py_bool(options.complement),
                py_bool(options.rna),
                py_bool(options.uppercase),
                py_bool(options.lowercase),
                py_bool(options.only_ids),
                py_bool(options.only_seqs),
                py_bool(options.one_line),
                bases_per_line_text
            ),
        );

        let input_for_worker = input_path.map(PathBuf::from);
        let output_for_worker = if output_path.is_empty() {
            None
        } else {
            Some(PathBuf::from(&output_path))
        };
        let output_for_done = output_path.clone();
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        let notebook_for_done = notebook_for_run.clone();
        let clean_for_done = clean_for_run.clone();
        clean_for_run.set_sensitive(false);
        state.run(
            move || {
                manipulate_sequences(
                    input_for_worker.as_deref(),
                    &pasted_text,
                    output_for_worker.as_deref(),
                    &options,
                )
            },
            move |outcome| {
                clean_for_done.set_sensitive(true);
                match outcome {
                    Ok(result) => {
                        let mut message = format!(
                            "[Manipulate] Finished: {} sequence(s).",
                            result.count
                        );
                        if !output_for_done.is_empty() {
                            message.push_str(&format!(
                                "\n[Manipulate] Output written to: {output_for_done}"
                            ));
                        }
                        if result.truncated {
                            message.push_str(
                                "\n[Manipulate] Warning: Result truncated at 1,000,000 characters.",
                            );
                        }
                        append_log(&log_for_done, &message);
                        set_result(&result_for_done, &result.preview);
                        notebook_for_done.set_current_page(Some(0));
                    }
                    Err(error) => {
                        append_log(&log_for_done, &format!("[Manipulate] Error: {error}"));
                    }
                }
            },
        );
    });

    Ok(())
}

fn py_bool(value: bool) -> &'static str {
    if value { "True" } else { "False" }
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

fn read_text(view: &gtk::TextView) -> String {
    let buffer = view.buffer();
    buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string()
}

fn make_exclusive(first: &gtk::CheckButton, second: &gtk::CheckButton) {
    let second_for_first = second.clone();
    first.connect_toggled(move |button| {
        if button.is_active() {
            second_for_first.set_active(false);
        }
    });
    let first_for_second = first.clone();
    second.connect_toggled(move |button| {
        if button.is_active() {
            first_for_second.set_active(false);
        }
    });
}

fn attach_input_drop(entry: &gtk::Entry) {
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
        if path.is_dir() {
            return false;
        }
        drop_entry.set_text(&path.to_string_lossy());
        true
    });
    entry.add_controller(target);
}

fn attach_output_drop(entry: &gtk::Entry, input_entry: &gtk::Entry) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_entry = entry.clone();
    let input_entry = input_entry.clone();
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
        if path.is_dir() {
            let input_fa = input_entry.text().trim().to_string();
            let output = directory_output_path(
                if input_fa.is_empty() {
                    None
                } else {
                    Some(&input_fa)
                },
                &path.to_string_lossy(),
            );
            drop_entry.set_text(&output);
        } else {
            drop_entry.set_text(&path.to_string_lossy());
        }
        true
    });
    entry.add_controller(target);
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
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-manipulate-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    #[test]
    fn parser_and_record_transforms_match_python() {
        assert_eq!(
            records_from_text(">seq1 description here\nACGTN\n>seq2\nacgtu\n"),
            vec![
                ("seq1".to_string(), "ACGTN".to_string()),
                ("seq2".to_string(), "acgtu".to_string())
            ]
        );
        assert_eq!(
            records_from_text("  AC GT \nNN\n"),
            vec![("Query".to_string(), "ACGTNN".to_string())]
        );
        assert_eq!(
            records_from_text(">\nAAA\n>   spaced desc\nCCC\n"),
            vec![
                ("Unnamed".to_string(), "AAA".to_string()),
                ("spaced".to_string(), "CCC".to_string())
            ]
        );
        assert_eq!(
            records_from_text(">empty\n>next\nA\n"),
            vec![
                ("empty".to_string(), String::new()),
                ("next".to_string(), "A".to_string())
            ]
        );

        let options = ManipulateOptions {
            reverse: true,
            complement: true,
            rna: true,
            uppercase: true,
            one_line: false,
            bases_per_line: 4,
            ..ManipulateOptions::default()
        };
        assert_eq!(
            transform_record("seq1", "ACGTN", &options),
            ">seq1\nNACG\nU"
        );
        let options = ManipulateOptions {
            reverse: true,
            complement: true,
            rna: true,
            lowercase: true,
            ..ManipulateOptions::default()
        };
        assert_eq!(transform_record("seq2", "acgtu", &options), ">seq2\naacgu");
        let options = ManipulateOptions {
            complement: true,
            ..ManipulateOptions::default()
        };
        assert_eq!(
            transform_record("x", "ACGTNacgtnRYSWKMBDHVUT", &options),
            ">x\nTGCANtgcanYRSWMKVHDBAA"
        );
        let options = ManipulateOptions {
            only_ids: true,
            only_seqs: true,
            ..ManipulateOptions::default()
        };
        assert_eq!(transform_record("seq1", "ACGT", &options), ">seq1");
        let options = ManipulateOptions {
            only_seqs: true,
            ..ManipulateOptions::default()
        };
        assert_eq!(transform_record("seq1", "", &options), "");
        let options = ManipulateOptions {
            only_ids: true,
            ..ManipulateOptions::default()
        };
        assert_eq!(transform_record("seq1", "", &options), ">seq1");
        let options = ManipulateOptions {
            one_line: false,
            bases_per_line: 0,
            ..ManipulateOptions::default()
        };
        assert_eq!(
            transform_record("x", "ABCDE", &options),
            ">x\nA\nB\nC\nD\nE"
        );
    }

    #[test]
    fn file_reading_matches_python_ignore_and_newline_semantics() {
        let root = temp_path("parse");
        std::fs::create_dir_all(&root).unwrap();
        let input = root.join("input.fa");
        std::fs::write(&input, b">one desc\r\nAC\xff GT\r>two\rA\r\nC\n").unwrap();
        assert_eq!(
            records_from_file(&input).unwrap(),
            vec![
                ("one".to_string(), "ACGT".to_string()),
                ("two".to_string(), "AC".to_string())
            ]
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn manipulation_writes_output_and_truncates_preview() {
        let root = temp_path("run");
        std::fs::create_dir_all(&root).unwrap();
        let output = root.join("out.fa");
        let text = ">seq1 desc\nACGTN\n>seq2\nacgtu\n";
        let options = ManipulateOptions {
            reverse: true,
            complement: true,
            rna: true,
            uppercase: true,
            one_line: false,
            bases_per_line: 4,
            ..ManipulateOptions::default()
        };
        let outcome = manipulate_sequences(None, text, Some(&output), &options).unwrap();
        assert_eq!(outcome.count, 2);
        assert!(!outcome.truncated);
        assert_eq!(outcome.preview, ">seq1\nNACG\nU\n>seq2\nAACG\nU\n");
        assert_eq!(std::fs::read_to_string(&output).unwrap(), outcome.preview);

        let empty_output = root.join("empty.fa");
        let error =
            manipulate_sequences(None, "", Some(&empty_output), &ManipulateOptions::default())
                .unwrap_err();
        assert_eq!(error, "No FASTA records found in input.");
        assert_eq!(std::fs::read_to_string(&empty_output).unwrap(), "");

        let big = format!(">big\n{}\n", "A".repeat(1_000_005));
        let big_output = root.join("big.fa");
        let options = ManipulateOptions {
            only_seqs: true,
            ..ManipulateOptions::default()
        };
        let outcome = manipulate_sequences(None, &big, Some(&big_output), &options).unwrap();
        assert!(outcome.truncated);
        assert!(outcome.preview.ends_with(TRUNCATION_NOTE));
        assert_eq!(
            outcome.preview.chars().take(DISPLAY_LIMIT).count(),
            DISPLAY_LIMIT
        );
        assert_eq!(
            std::fs::read_to_string(&big_output).unwrap().len(),
            1_000_006
        );

        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn output_paths_and_directory_derivation_match_python() {
        let root = temp_path("dirname");
        std::fs::create_dir_all(&root).unwrap();
        assert_eq!(
            directory_output_path(Some("/tmp/in/sample.fa"), &root.to_string_lossy()),
            root.join("sample_manipulated.fasta").to_string_lossy()
        );
        assert_eq!(
            directory_output_path(None, &root.to_string_lossy()),
            root.join("manipulated.fasta").to_string_lossy()
        );
        assert_eq!(parse_positive_width("1_0").unwrap(), 10);
        assert_eq!(
            parse_positive_width("0").unwrap_err(),
            "Error: Bases per Line must be a positive integer, got '0'."
        );
        assert_eq!(
            parse_positive_width("abc").unwrap_err(),
            "Error: Bases per Line must be a positive integer, got 'abc'."
        );
        let huge = "100000000000000000000000000000000000000000";
        assert_eq!(parse_positive_width_exact(huge).unwrap().to_string(), huge);
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn lowercase_uses_python_final_sigma_rules() {
        let options = ManipulateOptions {
            lowercase: true,
            ..ManipulateOptions::default()
        };
        assert_eq!(transform_record("seq", "ΟΣ", &options), ">seq\nος");
        assert_eq!(transform_record("seq", "ΟΣΑ", &options), ">seq\nοσα");
    }
}
