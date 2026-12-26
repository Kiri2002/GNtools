use std::path::Path;
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};
use regex::{Regex, RegexBuilder};

use super::RunState;
use super::table_cast::{py_splitlines, python_repr};

const PREFIX: &str = "[TextBlock]";

fn read_text(path: &Path) -> Result<String, String> {
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

fn split_blocks<'a>(
    text: &'a str,
    pattern: &Regex,
    keep_header: bool,
) -> (Vec<&'a str>, Vec<Vec<&'a str>>) {
    let lines = py_splitlines(text);
    let mut header = Vec::new();
    let mut index = 0;
    if keep_header {
        while index < lines.len() && !pattern.is_match(lines[index]) {
            header.push(lines[index]);
            index += 1;
        }
    }
    let mut blocks = Vec::new();
    while index < lines.len() {
        let mut block = vec![lines[index]];
        index += 1;
        while index < lines.len() && !pattern.is_match(lines[index]) {
            block.push(lines[index]);
            index += 1;
        }
        blocks.push(block);
    }
    (header, blocks)
}

fn block_text(block: &[&str]) -> String {
    block.iter().map(|line| format!("{line}\n")).collect()
}

fn block_matches(text: &str, ids: &[String], match_mode: &str, case_sensitive: bool) -> bool {
    if match_mode == "match" {
        if case_sensitive {
            return ids.iter().any(|value| text == value.as_str());
        }
        for value in ids {
            if let Ok(pattern) = RegexBuilder::new(value).case_insensitive(true).build() {
                if pattern
                    .find(text)
                    .is_some_and(|matched| matched.start() == 0 && matched.end() == text.len())
                {
                    return true;
                }
            }
        }
        return false;
    }
    if case_sensitive {
        return ids.iter().any(|value| text.contains(value.as_str()));
    }
    for value in ids {
        if let Ok(pattern) = RegexBuilder::new(value).case_insensitive(true).build() {
            if pattern.is_match(text) {
                return true;
            }
        }
    }
    false
}

fn extract_with_pattern<F>(
    text: &str,
    ids: &[String],
    pattern: &Regex,
    match_mode: &str,
    selected_mode: &str,
    case_sensitive: bool,
    keep_header: bool,
    log: &mut F,
) -> String
where
    F: FnMut(&str),
{
    let (header, blocks) = split_blocks(text, pattern, keep_header);
    let block_count = blocks.len();
    let mut output: Vec<String> = Vec::new();
    if keep_header {
        output.extend(header.iter().map(|line| line.to_string()));
    }
    let mut kept = 0;
    for block in blocks {
        let content = block_text(&block);
        let matched = block_matches(&content, ids, match_mode, case_sensitive);
        let keep = if selected_mode == "extract" {
            matched
        } else {
            !matched
        };
        if keep {
            kept += 1;
            output.push(content.trim_end_matches('\n').to_string());
        }
    }
    log(&format!("{PREFIX} {} block(s), kept {kept}.", block_count));
    output.into_iter().map(|line| format!("{line}\n")).collect()
}

pub fn text_block_extract_text<F>(
    text: &str,
    ids: &[String],
    flag_pattern: &str,
    match_mode: &str,
    selected_mode: &str,
    case_sensitive: bool,
    keep_header: bool,
    log: &mut F,
) -> Result<String, String>
where
    F: FnMut(&str),
{
    let pattern = Regex::new(flag_pattern).map_err(|error| error.to_string())?;
    Ok(extract_with_pattern(
        text,
        ids,
        &pattern,
        match_mode,
        selected_mode,
        case_sensitive,
        keep_header,
        log,
    ))
}

pub fn text_block_extract<F>(
    in_path: &Path,
    ids: &[String],
    flag_pattern: &str,
    out_path: Option<&Path>,
    match_mode: &str,
    selected_mode: &str,
    case_sensitive: bool,
    keep_header: bool,
    log: &mut F,
) -> Result<String, String>
where
    F: FnMut(&str),
{
    if !in_path.is_file() {
        return Err(format!("Input file not found: {}", in_path.display()));
    }
    let _ =
        Regex::new(flag_pattern).map_err(|error| format!("Invalid block flag regex: {error}"))?;
    if ids.is_empty() {
        return Err("The condition ID list is empty.".to_string());
    }
    let text = read_text(in_path)?;
    let result = text_block_extract_text(
        &text,
        ids,
        flag_pattern,
        match_mode,
        selected_mode,
        case_sensitive,
        keep_header,
        log,
    )?;
    if let Some(out_path) = out_path {
        std::fs::write(out_path, result.as_bytes()).map_err(|error| error.to_string())?;
        log(&format!("{PREFIX} Wrote {}", out_path.display()));
    }
    Ok(result)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Text Block Extract page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let flag_entry = widget::<gtk::Entry>(builder, "flag_entry")?;
    let id_textview = widget::<gtk::TextView>(builder, "id_textview")?;
    let contain_check = widget::<gtk::CheckButton>(builder, "contain_check")?;
    let match_check = widget::<gtk::CheckButton>(builder, "match_check")?;
    let extract_check = widget::<gtk::CheckButton>(builder, "extract_check")?;
    let filter_check = widget::<gtk::CheckButton>(builder, "filter_check")?;
    let case_check = widget::<gtk::CheckButton>(builder, "case_check")?;
    let header_check = widget::<gtk::CheckButton>(builder, "header_check")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_file_chooser(&input_btn, &input_entry, window, false, "Select Input File");
    bind_file_chooser(
        &output_btn,
        &output_entry,
        window,
        true,
        "Save Extracted Text",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let match_for_contain = match_check.clone();
    contain_check.connect_toggled(move |button| {
        if button.is_active() {
            match_for_contain.set_active(false);
        }
    });
    let contain_for_match = contain_check.clone();
    match_check.connect_toggled(move |button| {
        if button.is_active() {
            contain_for_match.set_active(false);
        }
    });
    let filter_for_extract = filter_check.clone();
    extract_check.connect_toggled(move |button| {
        if button.is_active() {
            filter_for_extract.set_active(false);
        }
    });
    let extract_for_filter = extract_check.clone();
    filter_check.connect_toggled(move |button| {
        if button.is_active() {
            extract_for_filter.set_active(false);
        }
    });

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let in_path = input_entry.text().trim().to_string();
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select an input text file."),
            );
            return;
        }
        let ids = read_ids(&id_textview);
        if ids.is_empty() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: the condition ID list is empty."),
            );
            return;
        }
        let flag = flag_entry.text().to_string();
        let match_mode = if match_check.is_active() {
            "match"
        } else {
            "contain"
        };
        let selected_mode = if filter_check.is_active() {
            "filter"
        } else {
            "extract"
        };
        let case_sensitive = case_check.is_active();
        let keep_header = header_check.is_active();
        let out_path = output_entry.text().trim().to_string();
        append_log(
            &log_textview,
            &format!(
                "{PREFIX} {in_path} (flag {}, {match_mode}/{selected_mode}, {} ID(s)) ...",
                python_repr(&flag),
                ids.len()
            ),
        );

        let out_for_worker = out_path.clone();
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                let out_for_worker = if out_for_worker.is_empty() {
                    None
                } else {
                    Some(Path::new(&out_for_worker))
                };
                text_block_extract(
                    Path::new(&in_path),
                    &ids,
                    &flag,
                    out_for_worker,
                    match_mode,
                    selected_mode,
                    case_sensitive,
                    keep_header,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let mut heading = "# Text Block Extract\n".to_string();
                    if !out_path.is_empty() {
                        heading.push_str(&format!("Output: {out_path}\n\n"));
                    }
                    set_result(&result_view, &format!("{heading}{result}"));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Text Block Extract\n\nError:\n{error}\n"),
                    );
                }
            },
        );
    });
    Ok(())
}

fn read_ids(view: &gtk::TextView) -> Vec<String> {
    let buffer = view.buffer();
    let text = buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string();
    py_splitlines(&text)
        .into_iter()
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .map(str::to_string)
        .collect()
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
    use std::sync::atomic::{AtomicU64, Ordering};

    const FIXTURE: &str = "# header line\n>block1 alpha\nline a\n>block2 beta\nline b\nline c\n>block3 gamma\n>block4 delta\nline d\n";

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> std::path::PathBuf {
        let unique = format!(
            "gntools-rs-textblock-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn ids(values: &[&str]) -> Vec<String> {
        values.iter().map(|value| (*value).to_string()).collect()
    }

    fn run_text(
        text: &str,
        ids: &[String],
        flag: &str,
        match_mode: &str,
        selected_mode: &str,
        case_sensitive: bool,
        keep_header: bool,
    ) -> (String, Vec<String>) {
        let mut logs = Vec::new();
        let result = text_block_extract_text(
            text,
            ids,
            flag,
            match_mode,
            selected_mode,
            case_sensitive,
            keep_header,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        (result, logs)
    }

    #[test]
    fn block_extract_modes_and_headers_match_python() {
        let (result, logs) = run_text(
            FIXTURE,
            &ids(&["alpha", "beta"]),
            ">",
            "contain",
            "extract",
            true,
            true,
        );
        assert_eq!(
            result,
            "# header line\n>block1 alpha\nline a\n>block2 beta\nline b\nline c\n"
        );
        assert_eq!(logs, vec!["[TextBlock] 4 block(s), kept 2.".to_string()]);

        let (result, _) = run_text(
            FIXTURE,
            &ids(&["alpha", "beta"]),
            ">",
            "contain",
            "filter",
            true,
            true,
        );
        assert_eq!(
            result,
            "# header line\n>block3 gamma\n>block4 delta\nline d\n"
        );

        let (result, _) = run_text(
            FIXTURE,
            &ids(&["alpha", "BETA"]),
            ">",
            "contain",
            "extract",
            true,
            true,
        );
        assert_eq!(result, "# header line\n>block1 alpha\nline a\n");

        let (result, _) = run_text(
            FIXTURE,
            &ids(&["alpha", "BETA"]),
            ">",
            "contain",
            "extract",
            false,
            true,
        );
        assert_eq!(
            result,
            "# header line\n>block1 alpha\nline a\n>block2 beta\nline b\nline c\n"
        );

        let (result, logs) = run_text(
            FIXTURE,
            &ids(&["# header"]),
            ">",
            "contain",
            "extract",
            true,
            false,
        );
        assert_eq!(result, "# header line\n");
        assert_eq!(logs, vec!["[TextBlock] 5 block(s), kept 1.".to_string()]);
    }

    #[test]
    fn block_extract_match_regex_and_edge_cases_match_python() {
        let (result, _) = run_text(
            FIXTURE,
            &ids(&[">block3 gamma\n"]),
            ">",
            "match",
            "extract",
            true,
            true,
        );
        assert_eq!(result, "# header line\n>block3 gamma\n");

        let (result, _) = run_text(
            FIXTURE,
            &ids(&[">BLOCK3 GAMMA\n"]),
            ">",
            "match",
            "extract",
            false,
            true,
        );
        assert_eq!(result, "# header line\n>block3 gamma\n");

        let (result, logs) = run_text(
            FIXTURE,
            &ids(&["["]),
            ">",
            "contain",
            "extract",
            false,
            true,
        );
        assert_eq!(result, "# header line\n");
        assert_eq!(logs, vec!["[TextBlock] 4 block(s), kept 0.".to_string()]);

        let (result, _) = run_text(
            ">x [\n",
            &ids(&["["]),
            ">",
            "contain",
            "extract",
            true,
            true,
        );
        assert_eq!(result, ">x [\n");

        let (result, _) = run_text(
            "# h\n>one\n\n>two\nx\n",
            &ids(&["one"]),
            ">",
            "contain",
            "extract",
            true,
            true,
        );
        assert_eq!(result, "# h\n>one\n");

        assert_eq!(
            run_text("", &ids(&["a"]), ">", "contain", "extract", true, true).0,
            ""
        );
        assert_eq!(
            run_text(
                "a\nb\n",
                &ids(&["a"]),
                ">",
                "contain",
                "extract",
                true,
                true
            )
            .0,
            "a\nb\n"
        );
        assert_eq!(
            run_text(
                "a\nb\n",
                &ids(&["a"]),
                ">",
                "contain",
                "extract",
                true,
                false
            )
            .0,
            "a\nb\n"
        );
        let (result, logs) = run_text(FIXTURE, &ids(&["a"]), "", "contain", "extract", true, true);
        assert_eq!(
            result,
            "# header line\n>block1 alpha\nline a\n>block2 beta\n>block3 gamma\n>block4 delta\n"
        );
        assert_eq!(logs, vec!["[TextBlock] 9 block(s), kept 6.".to_string()]);
    }

    #[test]
    fn block_file_writes_output_and_reports_errors() {
        let input = temp_path("input.txt");
        let output = temp_path("output.txt");
        std::fs::write(&input, FIXTURE).unwrap();
        let mut logs = Vec::new();
        let result = text_block_extract(
            &input,
            &ids(&["alpha", "beta"]),
            ">",
            Some(&output),
            "contain",
            "extract",
            true,
            true,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(
            result,
            "# header line\n>block1 alpha\nline a\n>block2 beta\nline b\nline c\n"
        );
        assert_eq!(std::fs::read_to_string(&output).unwrap(), result);
        assert_eq!(
            logs,
            vec![
                "[TextBlock] 4 block(s), kept 2.".to_string(),
                format!("[TextBlock] Wrote {}", output.display()),
            ]
        );

        let missing = temp_path("missing.txt");
        assert_eq!(
            text_block_extract(
                &missing,
                &ids(&["a"]),
                ">",
                None,
                "contain",
                "extract",
                true,
                true,
                &mut |_| {},
            )
            .unwrap_err(),
            format!("Input file not found: {}", missing.display())
        );
        assert!(
            text_block_extract(
                &input,
                &ids(&["a"]),
                "[",
                None,
                "contain",
                "extract",
                true,
                true,
                &mut |_| {},
            )
            .unwrap_err()
            .starts_with("Invalid block flag regex: ")
        );
        assert_eq!(
            text_block_extract(
                &input,
                &[],
                ">",
                None,
                "contain",
                "extract",
                true,
                true,
                &mut |_| {},
            )
            .unwrap_err(),
            "The condition ID list is empty."
        );
        let _ = std::fs::remove_file(input);
        let _ = std::fs::remove_file(output);
    }
}
