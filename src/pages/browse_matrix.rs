use std::cell::Cell;
use std::fs::File;
use std::io::{BufReader, Read};
use std::path::Path;
use std::rc::Rc;
use std::sync::mpsc;

use flate2::read::MultiGzDecoder;
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::python_regex::PythonRegex;

const PREFIX: &str = "[BrowseMatrix]";
const MAX_TABLE_COLUMNS: usize = 40;

fn for_each_universal_line<R: Read, F: FnMut(&str) -> bool>(
    reader: R,
    mut on_line: F,
) -> Result<(), String> {
    let mut reader = BufReader::new(reader);
    let mut buffer = [0u8; 64 * 1024];
    let mut pending: Vec<u8> = Vec::new();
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
                    if !on_line(&line) {
                        return Ok(());
                    }
                    pending.clear();
                    skip_lf = true;
                }
                b'\n' => {
                    let line = String::from_utf8_lossy(&pending);
                    if !on_line(&line) {
                        return Ok(());
                    }
                    pending.clear();
                }
                _ => pending.push(byte),
            }
        }
    }
    if !pending.is_empty() {
        let line = String::from_utf8_lossy(&pending);
        on_line(&line);
    }
    Ok(())
}

fn split_regex(pattern: &PythonRegex, line: &str) -> Vec<String> {
    let mut parts = Vec::new();
    let mut last = 0;
    for captures in pattern.captures_iter(line) {
        let Some(whole) = captures.get(0) else {
            continue;
        };
        parts.push(line[last..whole.start()].to_string());
        for index in 1..captures.len() {
            parts.push(
                captures
                    .get(index)
                    .map(|group| group.as_str().to_string())
                    .unwrap_or_default(),
            );
        }
        last = whole.end();
    }
    parts.push(line[last..].to_string());
    parts
}

pub(crate) fn table_page(
    path: &Path,
    page: i64,
    separator: &str,
    skip_prefix: &str,
    rows_per_page: i64,
) -> Result<(String, bool), String> {
    let page = page.max(0) as usize;
    let per_page = rows_per_page.max(1) as usize;
    let skip_count = page.saturating_mul(per_page);
    let mut header: Option<String> = None;
    let mut rows: Vec<String> = Vec::new();
    let mut has_next = false;
    let mut skipped = 0usize;

    let mut process_line = |line: &str| -> bool {
        if !skip_prefix.is_empty() && line.starts_with(skip_prefix) {
            return true;
        }
        if header.is_none() {
            header = Some(line.to_string());
            return true;
        }
        if skipped < skip_count {
            skipped += 1;
            return true;
        }
        if rows.len() < per_page {
            rows.push(line.to_string());
            return true;
        }
        has_next = true;
        false
    };

    let path_text = path.to_string_lossy();
    let reader: Box<dyn Read> = if path_text.ends_with(".gz") {
        let file = File::open(path).map_err(|error| error.to_string())?;
        Box::new(MultiGzDecoder::new(BufReader::new(file)))
    } else {
        let file = File::open(path).map_err(|error| error.to_string())?;
        Box::new(file)
    };
    for_each_universal_line(reader, &mut process_line)?;

    let Some(header) = header else {
        return Ok((String::new(), false));
    };
    if separator.is_empty() {
        return Err("empty separator".to_string());
    }
    let pattern = PythonRegex::compile(separator, false).map_err(|error| error.to_string())?;

    let mut all_rows = Vec::with_capacity(rows.len() + 1);
    all_rows.push(header);
    all_rows.extend(rows);
    let split_rows: Vec<Vec<String>> = all_rows
        .iter()
        .map(|row| split_regex(&pattern, row))
        .collect();
    let column_count = split_rows
        .iter()
        .map(Vec::len)
        .max()
        .unwrap_or(0)
        .min(MAX_TABLE_COLUMNS);
    let mut widths = vec![0usize; column_count];
    for row in &split_rows {
        for (index, cell) in row.iter().take(column_count).enumerate() {
            widths[index] = widths[index].max(cell.chars().count());
        }
    }

    let mut text = String::new();
    for row in split_rows {
        let mut cells = Vec::with_capacity(column_count);
        for (index, width) in widths.iter().enumerate() {
            let mut cell = row.get(index).cloned().unwrap_or_default();
            let length = cell.chars().count();
            if length < *width {
                cell.push_str(&" ".repeat(width - length));
            }
            cells.push(cell);
        }
        let line = cells.join("  ");
        text.push_str(line.trim_end());
        text.push('\n');
    }
    Ok((text, has_next))
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Browse Matrix page is missing widget #{name}"))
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

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let sep_entry = widget::<gtk::Entry>(builder, "sep_entry")?;
    let skip_entry = widget::<gtk::Entry>(builder, "skip_entry")?;
    let rows_spin = widget::<gtk::SpinButton>(builder, "rows_spin")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let prev_button = widget::<gtk::Button>(builder, "prev_button")?;
    let next_button = widget::<gtk::Button>(builder, "next_button")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &input_btn,
        &input_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select a File to Preview",
    );
    {
        let entry = input_entry.clone();
        crate::file_drop::attach_file_drop_target(&input_entry, move |files| {
            let Some(path) = files.into_iter().next().and_then(|file| file.path()) else {
                return false;
            };
            entry.set_text(&path.to_string_lossy());
            true
        });
    }

    let state = Rc::new(RunState::new(run_button.clone(), progress_bar));
    let page = Rc::new(Cell::new(0usize));
    let has_next = Rc::new(Cell::new(false));
    let load_page = {
        let input_entry = input_entry.clone();
        let sep_entry = sep_entry.clone();
        let skip_entry = skip_entry.clone();
        let rows_spin = rows_spin.clone();
        let prev_button = prev_button.clone();
        let next_button = next_button.clone();
        let log_textview = log_textview.clone();
        let result_textview = result_textview.clone();
        let state = state.clone();
        let page = page.clone();
        let has_next = has_next.clone();
        Rc::new(move || {
            if state.is_busy() {
                return;
            }
            let path_text = input_entry.text().trim().to_string();
            if path_text.is_empty() || !Path::new(&path_text).is_file() {
                append_log(&log_textview, "Error: select an existing file.");
                return;
            }
            let page_number = page.get();
            let separator_text = sep_entry.text().to_string();
            let separator = if separator_text.is_empty() {
                "\\t".to_string()
            } else {
                separator_text
            };
            let skip_prefix = skip_entry.text().to_string();
            let rows = rows_spin.value() as i64;
            append_log(
                &log_textview,
                &format!("{PREFIX} Page {} ...", page_number + 1),
            );
            let log_for_update = log_textview.clone();
            let log_for_done = log_textview.clone();
            let result_for_done = result_textview.clone();
            let prev_for_done = prev_button.clone();
            let next_for_done = next_button.clone();
            let has_next_for_done = has_next.clone();
            let page_for_done = page.clone();
            state.run_with_logs(
                move |logs: mpsc::Sender<String>| {
                    let _ = logs;
                    table_page(
                        Path::new(&path_text),
                        page_number as i64,
                        &separator,
                        &skip_prefix,
                        rows,
                    )
                },
                move |message| append_log(&log_for_update, &message),
                move |outcome| match outcome {
                    Ok((text, has_next_value)) => {
                        has_next_for_done.set(has_next_value);
                        prev_for_done.set_sensitive(page_for_done.get() > 0);
                        next_for_done.set_sensitive(has_next_value);
                        append_log(
                            &log_for_done,
                            &format!(
                                "{PREFIX} Page {} shown{}",
                                page_number + 1,
                                if has_next_value {
                                    " (more available)."
                                } else {
                                    " (end of file)."
                                }
                            ),
                        );
                        set_result(
                            &result_for_done,
                            &format!("# Browse Matrix — page {}\n\n{text}", page_number + 1),
                        );
                    }
                    Err(error) => {
                        append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                        set_result(
                            &result_for_done,
                            &format!("# Browse Matrix\n\nError:\n{error}\n"),
                        );
                    }
                },
            );
        })
    };

    {
        let load_page = load_page.clone();
        let page = page.clone();
        let state = state.clone();
        run_button.connect_clicked(move |_| {
            if state.is_busy() {
                return;
            }
            page.set(0);
            load_page();
        });
    }
    {
        let load_page = load_page.clone();
        let page = page.clone();
        let state = state.clone();
        prev_button.connect_clicked(move |_| {
            if state.is_busy() {
                return;
            }
            let current = page.get();
            if current > 0 {
                page.set(current - 1);
                load_page();
            }
        });
    }
    {
        let load_page = load_page.clone();
        let page = page.clone();
        let has_next = has_next.clone();
        let state = state.clone();
        next_button.connect_clicked(move |_| {
            if state.is_busy() {
                return;
            }
            if has_next.get() {
                page.set(page.get() + 1);
                load_page();
            }
        });
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::Compression;
    use flate2::write::GzEncoder;
    use std::fs;
    use std::io::Write;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-browse-matrix-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn sample_table(path: &Path) {
        fs::write(
            path,
            "#comment\nname\tvalue\textra\nalpha\t1\nbeta\t22\tx\ngamma\t3\textra-long\n",
        )
        .unwrap();
    }

    #[test]
    fn aligns_rows_and_pages_like_python() {
        let work = temp_dir("pages");
        let input = work.join("matrix.tsv");
        sample_table(&input);
        let (page0, has_next) = table_page(&input, 0, "\\t", "#", 2).unwrap();
        assert_eq!(page0, "name   value  extra\nalpha  1\nbeta   22     x\n");
        assert!(has_next);
        let (page1, has_next) = table_page(&input, 1, "\\t", "#", 2).unwrap();
        assert_eq!(page1, "name   value  extra\ngamma  3      extra-long\n");
        assert!(!has_next);
        let (page2, has_next) = table_page(&input, 2, "\\t", "#", 2).unwrap();
        assert_eq!(page2, "name  value  extra\n");
        assert!(!has_next);
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn handles_gzip_crlf_commas_and_empty_files() {
        let work = temp_dir("formats");
        let plain = work.join("plain.tsv");
        std::fs::write(&plain, b"#c\r\nname\tvalue\r\nalpha\t1\r\nbeta\t22\r\n").unwrap();
        let (text, has_next) = table_page(&plain, 0, "\\t", "#", 50).unwrap();
        assert_eq!(text, "name   value\nalpha  1\nbeta   22\n");
        assert!(!has_next);

        let gz_path = work.join("plain.tsv.gz");
        let mut encoder = GzEncoder::new(File::create(&gz_path).unwrap(), Compression::default());
        encoder
            .write_all(b"#comment\nname,value\na,1\nb,22\n")
            .unwrap();
        encoder.finish().unwrap();
        let (text, _) = table_page(&gz_path, 0, ",", "#", 50).unwrap();
        assert_eq!(text, "name  value\na     1\nb     22\n");

        let empty = work.join("empty.tsv");
        fs::write(&empty, "#only\n#two\n").unwrap();
        assert_eq!(
            table_page(&empty, 0, "\\t", "#", 50).unwrap(),
            (String::new(), false)
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn regex_split_keeps_capture_groups_and_trailing_fields() {
        let pattern = PythonRegex::compile("(,)", false).unwrap();
        assert_eq!(split_regex(&pattern, "a,b,"), vec!["a", ",", "b", ",", ""]);
        let pattern = PythonRegex::compile("\\t", false).unwrap();
        assert_eq!(split_regex(&pattern, "a\tb\t"), vec!["a", "b", ""]);
    }
}
