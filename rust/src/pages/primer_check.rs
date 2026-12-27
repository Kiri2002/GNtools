use std::collections::HashSet;
use std::path::Path;
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::fasta_id_utils::{parse_fasta_text, read_fasta_file, split_header};
use super::orf_utils::{clean_sequence, normalize_sequence, reverse_complement};
use super::table_cast::{py_splitlines, python_repr};

const PREFIX: &str = "[PrimerCheck]";
const DISPLAY_LIMIT: usize = 1_000_000;
const IUPAC: &str = "ACGTNRYSWKMBDHV";

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct PrimerPair {
    pub(crate) index: usize,
    pub(crate) f_id: String,
    pub(crate) f_seq: String,
    pub(crate) r_id: String,
    pub(crate) r_seq: String,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct Product {
    subject_id: String,
    start: usize,
    end: usize,
    interior: usize,
    left: String,
    right: String,
    f_mismatches: usize,
    r_mismatches: usize,
}

fn clean_primer_sequence(sequence: &str) -> String {
    let without_whitespace: String = sequence
        .chars()
        .filter(|character| !character.is_whitespace())
        .collect();
    normalize_sequence(&without_whitespace)
}

fn complement_base(character: char) -> char {
    match character {
        'A' => 'T',
        'C' => 'G',
        'G' => 'C',
        'T' => 'A',
        'N' => 'N',
        'R' => 'Y',
        'Y' => 'R',
        'S' => 'S',
        'W' => 'W',
        'K' => 'M',
        'M' => 'K',
        'B' => 'V',
        'D' => 'H',
        'H' => 'D',
        'V' => 'B',
        other => other,
    }
}

fn complement_sequence(sequence: &str) -> String {
    normalize_sequence(sequence)
        .chars()
        .map(complement_base)
        .collect()
}

fn valid_primer(sequence: &str) -> bool {
    sequence.chars().all(|character| IUPAC.contains(character))
}

fn split_tabular_line(line: &str) -> Vec<String> {
    if let Some((first, rest)) = line.split_once('\t') {
        return vec![first.to_string(), rest.to_string()];
    }
    let Some(position) = line.find(char::is_whitespace) else {
        return vec![line.to_string()];
    };
    vec![
        line[..position].to_string(),
        line[position..].trim_start().to_string(),
    ]
}

pub(crate) fn parse_primer_pairs(text: &str) -> (Vec<PrimerPair>, Vec<String>) {
    let raw_lines = py_splitlines(text);
    let filtered_lines: Vec<&str> = raw_lines
        .iter()
        .copied()
        .filter(|line| !line.trim_start().starts_with('#'))
        .collect();
    let is_fasta = filtered_lines
        .iter()
        .any(|line| line.trim_start().starts_with('>'));
    let mut entries: Vec<(usize, String, String)> = Vec::new();
    let mut errors = Vec::new();
    if is_fasta {
        let joined = filtered_lines.join("\n");
        let records = parse_fasta_text(&joined);
        for (index, (header, raw_sequence)) in records.into_iter().enumerate() {
            let sequence = clean_primer_sequence(&raw_sequence);
            let primer_id = split_header(&header).0;
            if sequence.is_empty() {
                errors.push(format!(
                    "Primer record {} ({primer_id}): missing sequence.",
                    index + 1
                ));
                continue;
            }
            if !valid_primer(&sequence) {
                errors.push(format!(
                    "Primer record {} ({primer_id}): primer sequence contains invalid characters.",
                    index + 1
                ));
                continue;
            }
            entries.push((index + 1, primer_id, sequence));
        }
    } else {
        for (index, raw) in raw_lines.iter().enumerate() {
            let line = raw.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let parts = split_tabular_line(line);
            if parts.len() < 2 {
                errors.push(format!(
                    "Line {}: expected primer_ID<TAB>sequence, got {}.",
                    index + 1,
                    python_repr(raw)
                ));
                continue;
            }
            let primer_id = parts[0].trim().to_string();
            let sequence = clean_primer_sequence(&parts[1]);
            if primer_id.is_empty() {
                errors.push(format!("Line {}: missing primer ID.", index + 1));
                continue;
            }
            if sequence.is_empty() {
                errors.push(format!("Line {}: missing primer sequence.", index + 1));
                continue;
            }
            if !valid_primer(&sequence) {
                errors.push(format!(
                    "Line {}: primer sequence contains invalid characters: {}.",
                    index + 1,
                    python_repr(&parts[1])
                ));
                continue;
            }
            entries.push((index + 1, primer_id, sequence));
        }
    }

    let mut pairs = Vec::new();
    if !errors.is_empty() {
        return (pairs, errors);
    }
    if entries.is_empty() {
        return (pairs, vec!["No primer records found.".to_string()]);
    }
    if entries.len() % 2 != 0 {
        return (
            pairs,
            vec![
                "Primer input must contain an even number of primers (two lines per pair)."
                    .to_string(),
            ],
        );
    }
    for index in (0..entries.len()).step_by(2) {
        let (_first_index, f_id, f_seq) = entries[index].clone();
        let (_second_index, r_id, r_seq) = entries[index + 1].clone();
        pairs.push(PrimerPair {
            index: index / 2 + 1,
            f_id,
            f_seq,
            r_id,
            r_seq,
        });
    }
    (pairs, errors)
}

fn mismatch_count(subject: &[char], primer: &[char], start: usize, limit: usize) -> usize {
    let mut mismatches = 0usize;
    for (offset, base) in primer.iter().enumerate() {
        if *base != subject[start + offset] {
            mismatches += 1;
            if mismatches > limit {
                break;
            }
        }
    }
    mismatches
}

fn find_subslice(haystack: &[char], needle: &[char], start: usize) -> Option<usize> {
    if needle.is_empty() {
        return Some(start);
    }
    if start + needle.len() > haystack.len() {
        return None;
    }
    (start..=haystack.len() - needle.len())
        .find(|index| haystack[*index..*index + needle.len()] == *needle)
}

pub(crate) fn find_sites(subject: &str, primer: &str, max_mismatch: usize) -> Vec<(usize, usize)> {
    let subject = normalize_sequence(subject);
    let primer = normalize_sequence(primer);
    let subject_chars: Vec<char> = subject.chars().collect();
    let primer_chars: Vec<char> = primer.chars().collect();
    if primer_chars.is_empty() || primer_chars.len() > subject_chars.len() {
        return Vec::new();
    }
    let primer_length = primer_chars.len();
    let last_start = subject_chars.len() - primer_length;
    if max_mismatch == 0 {
        let mut sites = Vec::new();
        let mut position = 0usize;
        while let Some(found) = find_subslice(&subject_chars, &primer_chars, position) {
            sites.push((found, 0));
            position = found + 1;
        }
        return sites;
    }
    if max_mismatch >= primer_length {
        return (0..=last_start)
            .map(|position| {
                (
                    position,
                    mismatch_count(&subject_chars, &primer_chars, position, primer_length),
                )
            })
            .collect();
    }

    let chunk_count = max_mismatch + 1;
    let mut chunks = Vec::new();
    for chunk_index in 0..chunk_count {
        let start = (chunk_index * primer_length) / chunk_count;
        let end = ((chunk_index + 1) * primer_length) / chunk_count;
        if end > start {
            chunks.push((start, primer_chars[start..end].to_vec()));
        }
    }

    let mut seen = HashSet::new();
    let mut sites = Vec::new();
    for (chunk_start, chunk) in chunks {
        let mut search_position = 0usize;
        while let Some(occurrence) = find_subslice(&subject_chars, &chunk, search_position) {
            if occurrence >= chunk_start {
                let candidate = occurrence - chunk_start;
                if candidate <= last_start && seen.insert(candidate) {
                    let mismatches =
                        mismatch_count(&subject_chars, &primer_chars, candidate, max_mismatch);
                    if mismatches <= max_mismatch {
                        sites.push((candidate, mismatches));
                    }
                }
            }
            search_position = occurrence + 1;
        }
    }
    sites.sort();
    sites
}

fn find_amplicons(
    pair: &PrimerPair,
    subject_id: &str,
    subject: &str,
    max_mismatch: usize,
) -> Vec<Product> {
    let subject = normalize_sequence(subject);
    let subject_chars: Vec<char> = subject.chars().collect();
    let f_sites = find_sites(&subject, &pair.f_seq, max_mismatch);
    let r_target = reverse_complement(&pair.r_seq);
    let r_sites = find_sites(&subject, &r_target, max_mismatch);
    if f_sites.is_empty() || r_sites.is_empty() {
        return Vec::new();
    }
    let f_length = pair.f_seq.chars().count();
    let r_length = pair.r_seq.chars().count();
    let mut products = Vec::new();
    for (f_start, f_mismatches) in f_sites {
        let f_end = f_start + f_length;
        for (r_start, r_mismatches) in &r_sites {
            if *r_start < f_end {
                continue;
            }
            let interior = *r_start - f_end;
            let end = *r_start + r_length;
            products.push(Product {
                subject_id: subject_id.to_string(),
                start: f_start,
                end,
                interior,
                left: subject_chars[f_start..f_end].iter().collect(),
                right: subject_chars[*r_start..*r_start + r_length]
                    .iter()
                    .collect(),
                f_mismatches,
                r_mismatches: *r_mismatches,
            });
        }
    }
    products.sort_by_key(|product| (product.start, product.end));
    products
}

fn format_product(pair: &PrimerPair, product: &Product) -> String {
    let f_line = format!(
        "{}\t{}\t+\t{}--{}-->>>>>>>--{}-->>>>>>>--{}--{}",
        pair.f_id,
        product.subject_id,
        product.start,
        product.left,
        product.interior,
        product.right,
        product.end
    );
    let r_line = format!(
        "{}\t{}\t+\t{}--{}--<<<<<<<--{}--<<<<<<<--{}--{}",
        pair.r_id,
        product.subject_id,
        product.start,
        complement_sequence(&product.left),
        product.interior,
        complement_sequence(&product.right),
        product.end
    );
    format!("{f_line}\n{r_line}\n{}\n", "=".repeat(80))
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct PrimerCheckOutcome {
    pub(crate) result_text: String,
    pub(crate) message: String,
    pub(crate) total_products: usize,
    pub(crate) hit_pairs: usize,
    pub(crate) pair_count: usize,
}

fn append_preview(parts: &mut Vec<String>, shown: &mut usize, text: &str, truncated: &mut bool) {
    if *shown >= DISPLAY_LIMIT {
        *truncated = true;
        return;
    }
    let remaining = DISPLAY_LIMIT - *shown;
    let total = text.chars().count();
    if total <= remaining {
        parts.push(text.to_string());
        *shown += total;
    } else {
        let take: String = text.chars().take(remaining).collect();
        *shown += take.chars().count();
        parts.push(take);
        *truncated = true;
    }
}

pub(crate) fn run_primer_check(
    pairs: &[PrimerPair],
    subject_path: &Path,
    max_mismatch: usize,
    log: &mut dyn FnMut(&str),
) -> Result<PrimerCheckOutcome, String> {
    let mut subjects = Vec::new();
    for (header, raw_sequence) in read_fasta_file(subject_path)? {
        let sequence = clean_sequence(&raw_sequence);
        if !sequence.is_empty() {
            subjects.push((split_header(&header).0, sequence));
        }
    }
    if subjects.is_empty() {
        return Err("No subject sequences found in input.".to_string());
    }
    let mut result_parts = Vec::new();
    let mut shown = 0usize;
    let mut truncated = false;
    let mut total_products = 0usize;
    let mut hit_pairs = 0usize;
    for pair in pairs {
        let mut pair_products = 0usize;
        for (subject_id, sequence) in &subjects {
            let products = find_amplicons(pair, subject_id, sequence, max_mismatch);
            pair_products += products.len();
            total_products += products.len();
            for product in &products {
                let text = format_product(pair, product);
                append_preview(&mut result_parts, &mut shown, &text, &mut truncated);
                if product.f_mismatches != 0 || product.r_mismatches != 0 {
                    log(&format!(
                        "{PREFIX} Mismatch hits: {}/{} on {} [{},{}): F={}, R={}",
                        pair.f_id,
                        pair.r_id,
                        product.subject_id,
                        product.start,
                        product.end,
                        product.f_mismatches,
                        product.r_mismatches
                    ));
                }
            }
        }
        if pair_products > 0 {
            hit_pairs += 1;
        }
        log(&format!(
            "{PREFIX} {}/{}: {pair_products} product(s).",
            pair.f_id, pair.r_id
        ));
    }
    let (result_text, message) = if total_products == 0 {
        (
            "Sorry, no result found for all primers.".to_string(),
            format!("{PREFIX} No result found for all primers."),
        )
    } else {
        let mut result_text = result_parts.concat();
        if truncated {
            result_text.push_str("\n# ... Result truncated at 1,000,000 characters. ...\n");
        }
        (
            result_text,
            format!(
                "{PREFIX} Finished: {total_products} product(s) from {hit_pairs} of {} primer pair(s).",
                pairs.len()
            ),
        )
    };
    Ok(PrimerCheckOutcome {
        result_text,
        message,
        total_products,
        hit_pairs,
        pair_count: pairs.len(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Primer Check (Simple e-PCR) page is missing widget #{name}"))
}

fn read_lossy(path: &Path) -> Result<String, String> {
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

fn nonnegative_integer(value: &str) -> Option<usize> {
    let cleaned: String = value
        .chars()
        .filter(|character| *character != '_')
        .collect();
    let value = cleaned.parse::<i128>().ok()?;
    if value < 0 {
        return None;
    }
    Some(usize::try_from(value).unwrap_or(usize::MAX))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let primer_textview = widget::<gtk::TextView>(builder, "primer_textview")?;
    let primer_load_button = widget::<gtk::Button>(builder, "primer_load_btn")?;
    let subject_entry = widget::<gtk::Entry>(builder, "subject_entry")?;
    let subject_browse_button = widget::<gtk::Button>(builder, "subject_browse_btn")?;
    let max_mismatch_entry = widget::<gtk::Entry>(builder, "max_mismatch_entry")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    let default_text = "# Two lines per primer pair: primer_ID<TAB>sequence\n# primer_1_F\tTCAAGCCGGGATTAGGAGCC\n# primer_1_R\tATGGCATTGATGCTTTAGA\n";
    primer_textview.buffer().set_text(default_text);

    bind_primer_file_chooser(&primer_load_button, &primer_textview, &log_view, window);
    bind_file_chooser(
        &subject_browse_button,
        &subject_entry,
        window,
        false,
        "Select Subject Sequences FASTA File",
    );
    add_primer_drop_target(&primer_textview, &log_view);
    add_subject_drop_target(&subject_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let primer_text = read_text(&primer_textview);
        let (pairs, errors) = parse_primer_pairs(&primer_text);
        if !errors.is_empty() {
            for error in errors {
                append_log(&log_view, &format!("{PREFIX} Error: {error}"));
            }
            return;
        }
        if pairs.is_empty() {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: No primer pairs found."),
            );
            return;
        }
        let subject_path = subject_entry.text().trim().to_string();
        if subject_path.is_empty() || !Path::new(&subject_path).is_file() {
            append_log(
                &log_view,
                &format!(
                    "{PREFIX} Error: Subject FASTA file not found: {}",
                    if subject_path.is_empty() {
                        "(not set)"
                    } else {
                        &subject_path
                    }
                ),
            );
            return;
        }
        let raw_max = max_mismatch_entry.text().trim().to_string();
        let Some(max_mismatch) = nonnegative_integer(&raw_max) else {
            append_log(
                &log_view,
                &format!(
                    "{PREFIX} Error: Max Mismatch in Each Primer must be a non-negative integer, got {}.",
                    python_repr(&raw_max)
                ),
            );
            return;
        };
        append_log(
            &log_view,
            &format!(
                "{PREFIX} Starting: {} primer pair(s), subject file={subject_path}, max mismatch={max_mismatch}",
                pairs.len()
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
                run_primer_check(
                    &pairs,
                    Path::new(&subject_path),
                    max_mismatch,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(outcome) => {
                    append_log(&log_for_done, &outcome.message);
                    set_result(&result_for_done, &outcome.result_text);
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                }
            },
        );
    });
    Ok(())
}

fn read_text(view: &gtk::TextView) -> String {
    let buffer = view.buffer();
    buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string()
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

fn bind_primer_file_chooser(
    button: &gtk::Button,
    textview: &gtk::TextView,
    log_view: &gtk::TextView,
    window: &gtk::Window,
) {
    let textview = textview.clone();
    let log_view = log_view.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title("Select Primer Info File");
        dialog.set_modal(true);
        let textview = textview.clone();
        let log_view = log_view.clone();
        dialog.open(Some(&window), None::<&gio::Cancellable>, move |result| {
            let Ok(file) = result else {
                return;
            };
            let Some(path) = file.path() else {
                return;
            };
            match read_lossy(&path) {
                Ok(content) => {
                    textview.buffer().set_text(&content);
                    append_log(
                        &log_view,
                        &format!("{PREFIX} Loaded primer info from: {}", path.display()),
                    );
                }
                Err(error) => {
                    append_log(
                        &log_view,
                        &format!(
                            "{PREFIX} Error reading primer file '{}': {error}",
                            path.display()
                        ),
                    );
                }
            }
        });
    });
}

fn add_primer_drop_target(textview: &gtk::TextView, log_view: &gtk::TextView) {
    let target = gtk::DropTarget::new(
        gtk::gdk::FileList::static_type(),
        gtk::gdk::DragAction::COPY,
    );
    let drop_view = textview.clone();
    let drop_log = log_view.clone();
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
        if !path.is_file() {
            return false;
        }
        match read_lossy(&path) {
            Ok(content) => {
                drop_view.buffer().set_text(&content);
                append_log(
                    &drop_log,
                    &format!("{PREFIX} Loaded primer info from: {}", path.display()),
                );
                true
            }
            Err(error) => {
                append_log(
                    &drop_log,
                    &format!(
                        "{PREFIX} Error reading primer file '{}': {error}",
                        path.display()
                    ),
                );
                true
            }
        }
    });
    textview.add_controller(target);
}

fn add_subject_drop_target(entry: &gtk::Entry) {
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

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> std::path::PathBuf {
        let unique = format!(
            "gntools-rs-primer-check-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        std::fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn parses_tabular_and_fasta_primers() {
        let (pairs, errors) = parse_primer_pairs("F1\tACGT\nR1\tccgg\n");
        assert!(errors.is_empty());
        assert_eq!(
            pairs,
            vec![PrimerPair {
                index: 1,
                f_id: "F1".to_string(),
                f_seq: "ACGT".to_string(),
                r_id: "R1".to_string(),
                r_seq: "CCGG".to_string(),
            }]
        );
        let (pairs, errors) = parse_primer_pairs(">F1 forward\nACGT\n>R1 reverse\nCCGG\n");
        assert!(errors.is_empty());
        assert_eq!(pairs.len(), 1);
        assert_eq!(pairs[0].f_id, "F1");
        assert_eq!(pairs[0].r_id, "R1");

        let (pairs, errors) = parse_primer_pairs("F1\tACGT\n");
        assert!(pairs.is_empty());
        assert_eq!(
            errors,
            vec!["Primer input must contain an even number of primers (two lines per pair)."]
        );
        let (pairs, errors) = parse_primer_pairs("F1\tACGU!\nR1\tACGT\n");
        assert!(pairs.is_empty());
        assert_eq!(
            errors,
            vec!["Line 1: primer sequence contains invalid characters: 'ACGU!'."]
        );
    }

    #[test]
    fn finds_exact_and_mismatch_sites_and_products() {
        assert_eq!(
            find_sites("TTTTACGTACGTGGGG", "ACGT", 0),
            vec![(4, 0), (8, 0)]
        );
        assert_eq!(
            find_sites("TTTTACGTACGTGGGG", "ACGA", 1),
            vec![(4, 1), (8, 1)]
        );

        let pair = PrimerPair {
            index: 1,
            f_id: "F1".to_string(),
            f_seq: "ACGT".to_string(),
            r_id: "R1".to_string(),
            r_seq: "CCCC".to_string(),
        };
        let products = find_amplicons(&pair, "subj1", "TTTTACGTACGTGGGG", 0);
        assert_eq!(products.len(), 2);
        assert_eq!(products[0].start, 4);
        assert_eq!(products[0].end, 16);
        assert_eq!(products[0].interior, 4);
        assert_eq!(products[0].left, "ACGT");
        assert_eq!(products[0].right, "GGGG");
        assert_eq!(
            format_product(&pair, &products[0]),
            "F1\tsubj1\t+\t4--ACGT-->>>>>>>--4-->>>>>>>--GGGG--16\nR1\tsubj1\t+\t4--TGCA--<<<<<<<--4--<<<<<<<--CCCC--16\n================================================================================\n"
        );
    }

    #[test]
    fn runs_epcr_and_logs_products() {
        let work = temp_dir("run");
        let subject = work.join("subject.fa");
        std::fs::write(&subject, ">subject one\nTTTTACGTACGTGGGG\n").unwrap();
        let pairs = vec![PrimerPair {
            index: 1,
            f_id: "F1".to_string(),
            f_seq: "ACGT".to_string(),
            r_id: "R1".to_string(),
            r_seq: "CCCC".to_string(),
        }];
        let mut logs = Vec::new();
        let outcome = run_primer_check(&pairs, &subject, 0, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(outcome.total_products, 2);
        assert_eq!(outcome.hit_pairs, 1);
        assert!(outcome.result_text.starts_with("F1\tsubject\t+\t4--ACGT"));
        assert!(
            outcome
                .result_text
                .contains("R1\tsubject\t+\t8--TGCA--<<<<<<<--0--<<<<<<<--CCCC--16\n")
        );
        assert_eq!(
            outcome.message,
            "[PrimerCheck] Finished: 2 product(s) from 1 of 1 primer pair(s)."
        );
        assert_eq!(logs, vec!["[PrimerCheck] F1/R1: 2 product(s)."]);
        let _ = std::fs::remove_dir_all(work);
    }

    #[test]
    fn reports_no_products() {
        let work = temp_dir("none");
        let subject = work.join("subject.fa");
        std::fs::write(&subject, ">subject\nAAAA\n").unwrap();
        let pairs = vec![PrimerPair {
            index: 1,
            f_id: "F1".to_string(),
            f_seq: "ACGT".to_string(),
            r_id: "R1".to_string(),
            r_seq: "CCCC".to_string(),
        }];
        let outcome = run_primer_check(&pairs, &subject, 0, &mut |_| {}).unwrap();
        assert_eq!(outcome.total_products, 0);
        assert_eq!(
            outcome.result_text,
            "Sorry, no result found for all primers."
        );
        assert_eq!(
            outcome.message,
            "[PrimerCheck] No result found for all primers."
        );
        let _ = std::fs::remove_dir_all(work);
    }
}
