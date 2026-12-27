use gtk::glib;
use gtk::prelude::*;
use num_bigint::BigInt;

use super::RunState;
use super::fasta_id_utils::parse_fasta_text;
use super::orf_utils::{Orf, clean_sequence, find_orfs, wrap_sequence};
use super::python_numeric::bigint_is_positive;
use super::table_cast::python_repr;

const PREFIX: &str = "[ORFSingle]";
const DISPLAY_LIMIT: usize = 1_000_000;

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct OrfSingleOptions {
    pub(crate) require_start: bool,
    pub(crate) require_stop: bool,
    pub(crate) min_pep_len: BigInt,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct OrfSingleOutcome {
    pub(crate) result_text: String,
    pub(crate) message: String,
    pub(crate) orf_count: usize,
    pub(crate) header: String,
}

fn py_bool(value: bool) -> &'static str {
    if value { "True" } else { "False" }
}

fn orf_block(orf: &Orf) -> String {
    format!(
        "#ORF info\nORF{{start={}, end={}, frame={}, length={}, info={}, pep={}}}\n>nt\n{}\n>aa\n{}\n",
        orf.start,
        orf.end,
        orf.frame,
        orf.length,
        orf.info,
        orf.pep,
        wrap_sequence(&orf.nt, 60),
        wrap_sequence(&orf.pep, 60)
    )
}

pub(crate) fn build_single_outcome(
    header: &str,
    sequence: &str,
    options: &OrfSingleOptions,
) -> OrfSingleOutcome {
    let min_pep_limit = usize::try_from(&options.min_pep_len).unwrap_or(usize::MAX);
    let orfs = find_orfs(
        sequence,
        options.require_start,
        options.require_stop,
        min_pep_limit,
        true,
    );
    let summary = format!(
        "# Sequence: {header} ({} bp); startCodon={}; stopCodon={}; min_pep_len={}; ORFs={}\n",
        sequence.chars().count(),
        py_bool(options.require_start),
        py_bool(options.require_stop),
        options.min_pep_len,
        orfs.len()
    );
    let mut result_text = if orfs.is_empty() {
        format!("{summary}No ORF found with the selected parameters.\n")
    } else {
        let body = orfs.iter().map(orf_block).collect::<Vec<_>>().join("\n");
        format!("{summary}\n{body}")
    };
    if result_text.chars().count() > DISPLAY_LIMIT {
        result_text = result_text.chars().take(DISPLAY_LIMIT).collect::<String>()
            + "\n# ... Result truncated at 1,000,000 characters. ...\n";
    }
    let message = format!(
        "{PREFIX} Finished: {} ORF(s) found in {header}.",
        orfs.len()
    );
    OrfSingleOutcome {
        result_text,
        message,
        orf_count: orfs.len(),
        header: header.to_string(),
    }
}

fn plan_positive_min_pep(text: &str) -> Option<BigInt> {
    let value = super::python_numeric::parse_python_bigint(text)?;
    if !bigint_is_positive(&value) {
        return None;
    }
    Some(value)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder.object::<T>(name).ok_or_else(|| {
        format!("Complete/Partial ORF Predict (Single Mode) page is missing widget #{name}")
    })
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_textview = widget::<gtk::TextView>(builder, "input_textview")?;
    let start_codon_check = widget::<gtk::CheckButton>(builder, "start_codon_check")?;
    let stop_codon_check = widget::<gtk::CheckButton>(builder, "stop_codon_check")?;
    let min_pep_entry = widget::<gtk::Entry>(builder, "min_pep_entry")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;
    let _ = window;

    add_input_drop_target(&input_textview, &log_view);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let text = read_text(&input_textview);
        if text.trim().is_empty() {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: Input sequence is empty."),
            );
            return;
        }
        let records = parse_fasta_text(&text);
        if records.is_empty() {
            append_log(&log_view, &format!("{PREFIX} Error: No sequence found."));
            return;
        }
        let (header, raw_sequence) = &records[0];
        let sequence = clean_sequence(raw_sequence);
        if sequence.is_empty() {
            append_log(
                &log_view,
                &format!(
                    "{PREFIX} Error: Input sequence contains no nucleotide letters."
                ),
            );
            return;
        }
        if records.len() > 1 {
            append_log(
                &log_view,
                &format!(
                    "{PREFIX} Warning: {} FASTA records found; Single Mode uses only the first record.",
                    records.len()
                ),
            );
        }

        let raw_min = min_pep_entry.text().trim().to_string();
        let Some(min_pep_len) = plan_positive_min_pep(&raw_min) else {
            append_log(
                &log_view,
                &format!(
                    "{PREFIX} Error: Min Pep Len must be a positive integer, got {}.",
                    python_repr(&raw_min)
                ),
            );
            return;
        };
        let require_start = start_codon_check.is_active();
        let require_stop = stop_codon_check.is_active();
        append_log(
            &log_view,
            &format!(
                "{PREFIX} Starting: {header} ({} nt), startCodon={}, stopCodon={}, min_pep_len={min_pep_len}",
                sequence.chars().count(),
                py_bool(require_start),
                py_bool(require_stop)
            ),
        );

        let options = OrfSingleOptions {
            require_start,
            require_stop,
            min_pep_len,
        };
        let header_for_worker = header.clone();
        let sequence_for_worker = sequence.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run(
            move || {
                Ok(build_single_outcome(
                    &header_for_worker,
                    &sequence_for_worker,
                    &options,
                ))
            },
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

fn read_lossy(path: &std::path::Path) -> Result<String, String> {
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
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

fn add_input_drop_target(textview: &gtk::TextView, log_view: &gtk::TextView) {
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
                    &format!("{PREFIX} Loaded sequence from: {}", path.display()),
                );
                true
            }
            Err(error) => {
                append_log(
                    &drop_log,
                    &format!(
                        "{PREFIX} Error reading dropped file '{}': {error}",
                        path.display()
                    ),
                );
                false
            }
        }
    });
    textview.add_controller(target);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formats_single_orfs_like_python() {
        let options = OrfSingleOptions {
            require_start: true,
            require_stop: true,
            min_pep_len: 3.into(),
        };
        let outcome = build_single_outcome("test", "ATGGCCACCGGTTAA", &options);
        assert_eq!(outcome.orf_count, 1);
        assert_eq!(
            outcome.result_text,
            "# Sequence: test (15 bp); startCodon=True; stopCodon=True; min_pep_len=3; ORFs=1\n\n#ORF info\nORF{start=0, end=15, frame=1, length=15, info=, pep=MATG*}\n>nt\nATGGCCACCGGTTAA\n>aa\nMATG*\n"
        );
        assert_eq!(
            outcome.message,
            "[ORFSingle] Finished: 1 ORF(s) found in test."
        );

        let empty_options = OrfSingleOptions {
            min_pep_len: 30.into(),
            ..options
        };
        let outcome = build_single_outcome("test", "ATGGCCACCGGTTAA", &empty_options);
        assert_eq!(
            outcome.result_text,
            "# Sequence: test (15 bp); startCodon=True; stopCodon=True; min_pep_len=30; ORFs=0\nNo ORF found with the selected parameters.\n"
        );
        assert_eq!(outcome.orf_count, 0);
    }

    #[test]
    fn validates_minimum_peptide_lengths() {
        assert_eq!(plan_positive_min_pep("30").unwrap().to_string(), "30");
        assert_eq!(plan_positive_min_pep("1_000").unwrap().to_string(), "1000");
        assert_eq!(plan_positive_min_pep("+5").unwrap().to_string(), "5");
        assert_eq!(plan_positive_min_pep("0"), None);
        assert_eq!(plan_positive_min_pep("-1"), None);
        assert_eq!(plan_positive_min_pep("abc"), None);
        assert_eq!(plan_positive_min_pep(""), None);

        let huge = "340282366920938463463374607431768211456";
        let options = OrfSingleOptions {
            require_start: true,
            require_stop: true,
            min_pep_len: plan_positive_min_pep(huge).unwrap(),
        };
        let outcome = build_single_outcome("test", "ATGGCCACCGGTTAA", &options);
        assert_eq!(outcome.orf_count, 0);
        assert!(
            outcome
                .result_text
                .contains(&format!("min_pep_len={huge}; ORFs=0")),
            "{}",
            outcome.result_text
        );
    }
}
