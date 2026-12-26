use std::fs::File;
use std::io::{BufReader, Read};
use std::path::Path;

use flate2::read::MultiGzDecoder;
use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;

const PREFIX: &str = "[LineCount]";

/// Mirrors `src/tools/file_line_count.py:split_lines` (Java
/// `BufferedReader.readLine` semantics for `\r\n`, `\r` and `\n`).
pub fn split_lines(text: &str) -> Vec<&str> {
    if text.is_empty() {
        return Vec::new();
    }
    let bytes = text.as_bytes();
    let mut lines = Vec::new();
    let mut start = 0;
    let mut index = 0;
    while index < bytes.len() {
        match bytes[index] {
            b'\r' => {
                lines.push(&text[start..index]);
                if index + 1 < bytes.len() && bytes[index + 1] == b'\n' {
                    index += 2;
                } else {
                    index += 1;
                }
                start = index;
            }
            b'\n' => {
                lines.push(&text[start..index]);
                index += 1;
                start = index;
            }
            _ => index += 1,
        }
    }
    if start < bytes.len() {
        lines.push(&text[start..]);
    }
    lines
}

/// Java's regex `\s` is ASCII-only, so non-ASCII spaces are not empty lines.
fn is_ascii_blank(line: &str) -> bool {
    line.chars()
        .all(|character| matches!(character, ' ' | '\t' | '\n' | '\r' | '\u{0b}' | '\u{0c}'))
}

pub fn count_lines<'a, I>(lines: I, remove_empty: bool, anno_flag: &str) -> usize
where
    I: IntoIterator<Item = &'a str>,
{
    let mut count = 0;
    for line in lines {
        if remove_empty && is_ascii_blank(line) {
            continue;
        }
        if !anno_flag.is_empty() && line.starts_with(anno_flag) {
            continue;
        }
        count += 1;
    }
    count
}

fn counts_line(line: &str, remove_empty: bool, anno_flag: &str) -> bool {
    if remove_empty && is_ascii_blank(line) {
        return false;
    }
    if !anno_flag.is_empty() && line.starts_with(anno_flag) {
        return false;
    }
    true
}

/// Streams text with the same universal-newline and UTF-8 replacement
/// behaviour as Python's `open(..., newline=None, errors="replace")`.
fn count_reader<R: Read>(reader: R, remove_empty: bool, anno_flag: &str) -> Result<usize, String> {
    let mut reader = BufReader::new(reader);
    let mut buffer = [0u8; 64 * 1024];
    let mut pending: Vec<u8> = Vec::new();
    let mut count = 0;
    let mut skip_lf = false;

    loop {
        let read = reader
            .read(&mut buffer)
            .map_err(|error| error.to_string())?;
        if read == 0 {
            break;
        }
        for &byte in &buffer[..read] {
            if skip_lf {
                skip_lf = false;
                if byte == b'\n' {
                    continue;
                }
            }
            match byte {
                b'\r' => {
                    let line = String::from_utf8_lossy(&pending);
                    if counts_line(&line, remove_empty, anno_flag) {
                        count += 1;
                    }
                    pending.clear();
                    skip_lf = true;
                }
                b'\n' => {
                    let line = String::from_utf8_lossy(&pending);
                    if counts_line(&line, remove_empty, anno_flag) {
                        count += 1;
                    }
                    pending.clear();
                }
                _ => pending.push(byte),
            }
        }
    }

    if !pending.is_empty() {
        let line = String::from_utf8_lossy(&pending);
        if counts_line(&line, remove_empty, anno_flag) {
            count += 1;
        }
    }
    Ok(count)
}

pub fn count_file_lines(path: &Path, remove_empty: bool, anno_flag: &str) -> Result<usize, String> {
    if !path.is_file() {
        return Err(format!("Input file not found: {}", path.display()));
    }
    let file = File::open(path).map_err(|error| error.to_string())?;
    if path.to_string_lossy().ends_with(".gz") {
        let decoder = MultiGzDecoder::new(BufReader::new(file));
        count_reader(decoder, remove_empty, anno_flag)
    } else {
        count_reader(BufReader::new(file), remove_empty, anno_flag)
    }
}

/// TBtools writes exactly this line, without a space after the colon.
pub fn format_line_count(count: usize) -> String {
    format!("Number of Line:{count}")
}

pub fn write_line_count(count: usize, out_path: Option<&Path>) -> Result<String, String> {
    let mut text = format_line_count(count);
    text.push('\n');
    if let Some(path) = out_path {
        std::fs::write(path, text.as_bytes()).map_err(|error| error.to_string())?;
    }
    Ok(text)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("File Line Count page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_notebook = widget::<gtk::Notebook>(builder, "input_notebook")?;
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let paste_textview = widget::<gtk::TextView>(builder, "paste_textview")?;
    let remove_empty_check = widget::<gtk::CheckButton>(builder, "remove_empty_check")?;
    let anno_flag_entry = widget::<gtk::Entry>(builder, "anno_flag_entry")?;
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
        "Save Line Count Result",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let remove_empty = remove_empty_check.is_active();
        let anno_flag = anno_flag_entry.text().to_string();
        let output = output_entry.text().trim().to_string();
        let from_file = input_notebook.current_page() == Some(0);

        if from_file {
            let path = input_entry.text().trim().to_string();
            if path.is_empty() || !Path::new(&path).is_file() {
                append_log(
                    &log_textview,
                    &format!("{PREFIX} Error: select an existing input file."),
                );
                return;
            }
            append_log(
                &log_textview,
                &format!(
                    "{PREFIX} Counting {} (remove empty: {}, anno flag: {}) ...",
                    path,
                    py_bool(remove_empty),
                    py_repr(&anno_flag)
                ),
            );
            let flag = anno_flag;
            let log_view = log_textview.clone();
            let result_view = result_textview.clone();
            state.run(
                move || count_file_lines(Path::new(&path), remove_empty, &flag),
                move |outcome| {
                    finish_run(&log_view, &result_view, &output, outcome);
                },
            );
        } else {
            let text = read_paste(&paste_textview);
            if text.trim().is_empty() {
                append_log(
                    &log_textview,
                    &format!("{PREFIX} Error: paste some text first."),
                );
                return;
            }
            append_log(
                &log_textview,
                &format!(
                    "{PREFIX} Counting pasted text (remove empty: {}, anno flag: {}) ...",
                    py_bool(remove_empty),
                    py_repr(&anno_flag)
                ),
            );
            let log_view = log_textview.clone();
            let result_view = result_textview.clone();
            state.run(
                move || -> Result<usize, String> {
                    Ok(count_lines(split_lines(&text), remove_empty, &anno_flag))
                },
                move |outcome| {
                    finish_run(&log_view, &result_view, &output, outcome);
                },
            );
        }
    });

    Ok(())
}

fn finish_run(
    log_view: &gtk::TextView,
    result_view: &gtk::TextView,
    output: &str,
    outcome: Result<usize, String>,
) {
    let count = match outcome {
        Ok(count) => count,
        Err(error) => {
            append_log(log_view, &format!("{PREFIX} Error: {error}"));
            set_result(
                result_view,
                &format!("# File Line Count\n\nError:\n{error}\n"),
            );
            return;
        }
    };

    let line = format_line_count(count);
    if !output.is_empty() {
        if let Err(error) = write_line_count(count, Some(Path::new(output))) {
            append_log(log_view, &format!("{PREFIX} Error: {error}"));
            set_result(
                result_view,
                &format!(
                    "# File Line Count\n\nNumber of lines: {count}\n\n\
                     Could not write the output file: {error}\n"
                ),
            );
            return;
        }
        append_log(log_view, &format!("{PREFIX} Wrote {output}"));
    }
    append_log(log_view, &format!("{PREFIX} Done: {count} line(s)."));
    let mut result = format!("# File Line Count\n{line}\n");
    if !output.is_empty() {
        result.push_str(&format!("Output: {output}\n"));
    }
    set_result(result_view, &result);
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

fn read_paste(view: &gtk::TextView) -> String {
    let buffer = view.buffer();
    buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string()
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

fn py_bool(value: bool) -> &'static str {
    if value { "True" } else { "False" }
}

fn py_repr(value: &str) -> String {
    let quote = if value.contains('\'') && !value.contains('"') {
        '"'
    } else {
        '\''
    };
    let mut repr = String::new();
    repr.push(quote);
    for character in value.chars() {
        match character {
            '\\' => repr.push_str("\\\\"),
            '\n' => repr.push_str("\\n"),
            '\r' => repr.push_str("\\r"),
            '\t' => repr.push_str("\\t"),
            current if current == quote => {
                repr.push('\\');
                repr.push(current);
            }
            current => repr.push(current),
        }
    }
    repr.push(quote);
    repr
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_path(name: &str) -> std::path::PathBuf {
        let unique = format!(
            "gntools-rs-{}-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos(),
            name
        );
        std::env::temp_dir().join(unique)
    }

    #[test]
    fn split_lines_matches_python_semantics() {
        assert!(split_lines("").is_empty());
        assert_eq!(split_lines("a\n"), vec!["a"]);
        assert_eq!(split_lines("a\n\n"), vec!["a", ""]);
        assert_eq!(split_lines("a\r\nb\rc\n"), vec!["a", "b", "c"]);
        assert_eq!(split_lines("a\r"), vec!["a"]);
        assert_eq!(split_lines("\n"), vec![""]);
        assert_eq!(split_lines("a\nb"), vec!["a", "b"]);
    }

    #[test]
    fn count_lines_skips_empty_and_annotation_lines() {
        let lines = vec!["a", "   ", "#x", "", "b", "\t"];
        assert_eq!(count_lines(lines.clone(), false, ""), 6);
        assert_eq!(count_lines(lines.clone(), true, ""), 3);
        assert_eq!(count_lines(lines.clone(), false, "#"), 5);
        assert_eq!(count_lines(lines, true, "#"), 2);
    }

    #[test]
    fn empty_lines_use_ascii_whitespace_only() {
        let lines = vec![" \t\u{0b}\u{0c}", "\u{00a0}"];
        assert_eq!(count_lines(lines.clone(), true, ""), 1);
        assert_eq!(count_lines(lines, false, ""), 2);
    }

    #[test]
    fn line_count_format_and_output_match_tbtools() {
        assert_eq!(format_line_count(0), "Number of Line:0");
        let path = temp_path("count.txt");
        assert_eq!(
            write_line_count(7, Some(&path)).unwrap(),
            "Number of Line:7\n"
        );
        assert_eq!(
            std::fs::read_to_string(&path).unwrap(),
            "Number of Line:7\n"
        );
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn file_count_reads_plain_and_gzip_files() {
        use flate2::Compression;
        use flate2::write::GzEncoder;
        use std::io::Write;

        let plain_path = temp_path("lines.txt");
        let gzip_path = temp_path("lines.txt.gz");
        let content = "a\r\n\r\n#note\r\nb\nlast";
        std::fs::write(&plain_path, content).unwrap();

        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(content.as_bytes()).unwrap();
        std::fs::write(&gzip_path, encoder.finish().unwrap()).unwrap();

        assert_eq!(count_file_lines(&plain_path, false, "").unwrap(), 5);
        assert_eq!(count_file_lines(&plain_path, true, "").unwrap(), 4);
        assert_eq!(count_file_lines(&plain_path, false, "#").unwrap(), 4);
        assert_eq!(count_file_lines(&gzip_path, false, "").unwrap(), 5);
        assert_eq!(count_file_lines(&gzip_path, true, "#").unwrap(), 3);

        let _ = std::fs::remove_file(plain_path);
        let _ = std::fs::remove_file(gzip_path);
    }

    #[test]
    fn missing_file_reports_python_error_text() {
        let path = temp_path("missing.txt");
        assert_eq!(
            count_file_lines(&path, false, "").unwrap_err(),
            format!("Input file not found: {}", path.display())
        );
    }

    #[test]
    fn gtk_page_counts_pasted_text_headlessly() {
        if gtk::init().is_err() {
            eprintln!("skipping GTK test: no display available");
            return;
        }
        let resource = gio::Resource::from_data(&glib::Bytes::from_static(include_bytes!(
            concat!(env!("OUT_DIR"), "/gntools.gresource")
        )))
        .expect("failed to load gntools.gresource");
        gio::resources_register(&resource);

        let window = gtk::Window::new();
        let loaded = crate::page_loader::load(
            &[
                "Others".to_string(),
                "Table/Text File Manipulator".to_string(),
            ],
            "File Line Count",
        )
        .expect("page should load from the embedded gresource");
        setup(&loaded.builder, &window).expect("page setup should find all widgets");

        let paste: gtk::TextView = loaded.builder.object("paste_textview").unwrap();
        paste.buffer().set_text("a\n\n#note\nb\n");
        let input_notebook: gtk::Notebook = loaded.builder.object("input_notebook").unwrap();
        input_notebook.set_current_page(Some(1));
        let remove_empty_check: gtk::CheckButton =
            loaded.builder.object("remove_empty_check").unwrap();
        remove_empty_check.set_active(true);
        let anno_flag_entry: gtk::Entry = loaded.builder.object("anno_flag_entry").unwrap();
        anno_flag_entry.set_text("#");
        let result_view: gtk::TextView = loaded.builder.object("result_textview").unwrap();
        let log_view: gtk::TextView = loaded.builder.object("log_textview").unwrap();
        let run_button: gtk::Button = loaded.builder.object("run_button").unwrap();

        run_button.emit_clicked();

        let context = glib::MainContext::default();
        let deadline = std::time::Instant::now() + std::time::Duration::from_secs(5);
        let mut result = String::new();
        while std::time::Instant::now() < deadline {
            while context.iteration(false) {}
            let result_buffer = result_view.buffer();
            result = result_buffer
                .text(&result_buffer.start_iter(), &result_buffer.end_iter(), true)
                .to_string();
            if result.contains("Number of Line:") {
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(10));
        }

        assert_eq!(result, "# File Line Count\nNumber of Line:2\n");
        let log_buffer = log_view.buffer();
        let log = log_buffer
            .text(&log_buffer.start_iter(), &log_buffer.end_iter(), true)
            .to_string();
        assert!(log.contains("Counting pasted text"), "{log:?}");
        assert!(log.contains("Done: 2 line(s)."), "{log:?}");
        assert!(run_button.is_sensitive());
    }
}
