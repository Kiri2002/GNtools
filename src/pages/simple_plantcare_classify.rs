use std::fs;
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::plantcare_classes::classify_plantcare as lookup_plantcare;
use super::python_stem::python_dirname;

const PREFIX: &str = "[PlantCARE]";

#[derive(Debug, Clone)]
pub(crate) struct PlantCareStats {
    pub(crate) out_path: String,
    pub(crate) rows: usize,
    pub(crate) unmatched: usize,
    pub(crate) short: usize,
}

fn resolve_output_path(input: &Path, value: &str) -> PathBuf {
    let value = value.trim();
    if value.is_empty() || Path::new(value).is_dir() {
        let directory = if value.is_empty() {
            let directory = python_dirname(&input.to_string_lossy());
            if directory.is_empty() {
                ".".to_string()
            } else {
                directory
            }
        } else {
            value.to_string()
        };
        Path::new(&directory).join("PlantCARE_Classified.tab")
    } else {
        PathBuf::from(value)
    }
}

pub(crate) fn classify_plantcare(
    input_path: &Path,
    output_path: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<PlantCareStats, String> {
    if !input_path.is_file() {
        return Err(format!(
            "PlantCARE result not found: {}",
            input_path.display()
        ));
    }
    let bytes = fs::read(input_path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes)
        .replace("\r\n", "\n")
        .replace('\r', "\n");
    let mut lines: Vec<&str> = Vec::new();
    if !text.is_empty() {
        lines = text.split('\n').collect();
        if text.ends_with('\n') {
            lines.pop();
        }
    }
    let mut output = String::new();
    let mut written = 0usize;
    let mut unmatched = 0usize;
    let mut short = 0usize;
    for line in lines {
        let columns: Vec<&str> = line.split('\t').collect();
        let entry = if columns.len() > 7 {
            lookup_plantcare(columns[7])
        } else {
            short += 1;
            None
        };
        if let Some((category, subcategory)) = entry {
            output.push_str(line);
            output.push('\t');
            output.push_str(category);
            output.push('\t');
            output.push_str(subcategory);
            output.push('\n');
        } else {
            if columns.len() > 7 {
                unmatched += 1;
            }
            output.push_str(line);
            output.push_str("\tNA\tNA\n");
        }
        written += 1;
    }
    fs::write(output_path, output).map_err(|error| error.to_string())?;
    log(&format!(
        "{PREFIX} {written} row(s) classified ({unmatched} unmatched, {short} short)"
    ));
    log(&format!("{PREFIX} Wrote {}", output_path.display()));
    Ok(PlantCareStats {
        out_path: output_path.to_string_lossy().into_owned(),
        rows: written,
        unmatched,
        short,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Simple PlantCARE Classify page is missing widget #{name}"))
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
        "Select PlantCARE Result Table",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Classified Table",
    );
    bind_drop_target(&input_entry);
    bind_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let table = input_entry.text().trim().to_string();
        if table.is_empty() || !Path::new(&table).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a PlantCARE result table."),
            );
            return;
        }
        let output = resolve_output_path(Path::new(&table), &output_entry.text());
        append_log(
            &log_textview,
            &format!("{PREFIX} Classifying {table} ..."),
        );
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                classify_plantcare(Path::new(&table), &output, &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<PlantCareStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Simple PlantCARE Classify\nRows: {}\nUnmatched: {}\nShort rows: {}\nOutput: {}\n",
                            stats.rows, stats.unmatched, stats.short, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Simple PlantCARE Classify\n\nError:\n{error}\n"),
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
            "gntools-rs-plantcare-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn classifies_rows_and_counts_unknown_and_short_rows() {
        let work = temp_dir("classify");
        let input = work.join("plantcare.tab");
        let output = work.join("classified.tab");
        fs::write(
            &input,
            concat!(
                "a\tb\tc\td\te\tf\tg\tauxin-responsive element\r\n",
                "h\ti\tj\tk\tl\tm\tn\tunknown element\n",
                "short\trow\n",
                "\n",
                "x\ty\tz\t1\t2\t3\t4\tpart of a light responsive element\textra\n",
            ),
        )
        .unwrap();
        let mut logs = Vec::new();
        let stats = classify_plantcare(&input, &output, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.rows, 5);
        assert_eq!(stats.unmatched, 1);
        assert_eq!(stats.short, 2);
        assert_eq!(stats.out_path, output.to_string_lossy());
        assert_eq!(
            fs::read_to_string(&output).unwrap(),
            concat!(
                "a\tb\tc\td\te\tf\tg\tauxin-responsive element\tPhytohormone\tAuxin\n",
                "h\ti\tj\tk\tl\tm\tn\tunknown element\tNA\tNA\n",
                "short\trow\tNA\tNA\n",
                "\tNA\tNA\n",
                "x\ty\tz\t1\t2\t3\t4\tpart of a light responsive element\textra\tEnvironment\tLight\n",
            )
        );
        assert_eq!(
            logs,
            vec![
                "[PlantCARE] 5 row(s) classified (1 unmatched, 2 short)".to_string(),
                format!("[PlantCARE] Wrote {}", output.display()),
            ]
        );

        let error =
            classify_plantcare(&work.join("missing.tab"), &output, &mut |_| {}).unwrap_err();
        assert_eq!(
            error,
            format!(
                "PlantCARE result not found: {}",
                work.join("missing.tab").display()
            )
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn output_paths_use_default_name_in_empty_or_directory_entries() {
        let work = temp_dir("paths");
        let input = work.join("plantcare.tab");
        assert_eq!(
            resolve_output_path(&input, ""),
            work.join("PlantCARE_Classified.tab")
        );
        assert_eq!(
            resolve_output_path(&input, &work.to_string_lossy()),
            work.join("PlantCARE_Classified.tab")
        );
        assert_eq!(
            resolve_output_path(&input, &work.join("custom.tab").to_string_lossy()),
            work.join("custom.tab")
        );
        let _ = fs::remove_dir_all(work);
    }
}
