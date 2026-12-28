use std::collections::HashMap;
use std::fs;
use std::path::Path;
use std::sync::mpsc;

use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::python_stem::{python_basename, python_dirname, python_splitext};

const PREFIX: &str = "[ColorScheme]";
const GOLDEN_ANGLE: f64 = 0.618033988749895;

fn hsv_to_rgb(hue: f64, saturation: f64, value: f64) -> (f64, f64, f64) {
    if saturation == 0.0 {
        return (value, value, value);
    }
    let sector = (hue * 6.0) as i64;
    let fraction = hue * 6.0 - sector as f64;
    let p = value * (1.0 - saturation);
    let q = value * (1.0 - saturation * fraction);
    let t = value * (1.0 - saturation * (1.0 - fraction));
    match sector.rem_euclid(6) {
        0 => (value, t, p),
        1 => (q, value, p),
        2 => (p, value, t),
        3 => (p, q, value),
        4 => (t, p, value),
        _ => (value, p, q),
    }
}

fn palette_color(index: usize) -> (u8, u8, u8) {
    let index = index as f64;
    let hue = (index * GOLDEN_ANGLE) % 1.0;
    let saturation = 0.65 + 0.2 * ((index * 7.0) % 3.0) / 2.0;
    let value = 0.95 - 0.1 * ((index * 5.0) % 4.0) / 3.0;
    let (red, green, blue) = hsv_to_rgb(hue, saturation, value);
    let channel = |component: f64| -> u8 { (component * 255.0).round().clamp(0.0, 255.0) as u8 };
    (channel(red), channel(green), channel(blue))
}

pub(crate) fn discrete_color_scheme(
    in_path: &Path,
    out_path: Option<&Path>,
    column: i64,
    log: &mut dyn FnMut(&str),
) -> Result<String, String> {
    if !in_path.is_file() {
        return Err(format!("Table not found: {}", in_path.display()));
    }
    if column < 0 {
        return Err("The colour column index must not be negative.".to_string());
    }
    let column = column as usize;

    let bytes = fs::read(in_path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    // Python opens the file in universal-newline mode.
    let text = text.replace("\r\n", "\n").replace('\r', "\n");
    let mut lines: Vec<&str> = text.split('\n').collect();
    if text.ends_with('\n') {
        lines.pop();
    }

    let mut assigned: HashMap<String, (u8, u8, u8)> = HashMap::new();
    let mut output: Vec<String> = Vec::with_capacity(lines.len());
    for (index, line) in lines.into_iter().enumerate() {
        if line.is_empty() {
            output.push(String::new());
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if column >= columns.len() {
            log(&format!("{PREFIX} Skip short line {}", index + 1));
            output.push(line.to_string());
            continue;
        }
        let key = columns[column];
        let rgb = if let Some(&rgb) = assigned.get(key) {
            rgb
        } else {
            let rgb = palette_color(assigned.len());
            assigned.insert(key.to_string(), rgb);
            rgb
        };
        output.push(format!("{line}\t{},{},{}", rgb.0, rgb.1, rgb.2));
    }

    let result = format!("{}\n", output.join("\n"));
    if let Some(path) = out_path {
        fs::write(path, result.as_bytes()).map_err(|error| error.to_string())?;
        log(&format!("{PREFIX} Wrote {}", path.display()));
    }
    log(&format!("{PREFIX} {} unique value(s)", assigned.len()));
    Ok(result)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Discrete Color Scheme page is missing widget #{name}"))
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

fn default_output_path(input: &str, output: &str) -> String {
    let directory = if output.is_empty() {
        let directory = python_dirname(input);
        if directory.is_empty() {
            ".".to_string()
        } else {
            directory
        }
    } else {
        output.to_string()
    };
    let stem = python_splitext(python_basename(input)).0;
    Path::new(&directory)
        .join(format!("{stem}_colored.tsv"))
        .to_string_lossy()
        .into_owned()
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let column_spin = widget::<gtk::SpinButton>(builder, "column_spin")?;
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
        "Select Table",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Coloured Table",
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
    {
        let entry = output_entry.clone();
        crate::file_drop::attach_file_drop_target(&output_entry, move |files| {
            let Some(path) = files.into_iter().next().and_then(|file| file.path()) else {
                return false;
            };
            entry.set_text(&path.to_string_lossy());
            true
        });
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let in_path = input_entry.text().trim().to_string();
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a table file."),
            );
            return;
        }
        let mut out_path = output_entry.text().trim().to_string();
        if out_path.is_empty() || Path::new(&out_path).is_dir() {
            out_path = default_output_path(&in_path, &out_path);
        }
        append_log(&log_textview, &format!("{PREFIX} Annotating {in_path} ..."));
        let column = column_spin.value() as i64;
        let input_for_worker = in_path.clone();
        let output_for_worker = out_path.clone();
        let output_for_done = out_path.clone();
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                discrete_color_scheme(
                    Path::new(&input_for_worker),
                    Some(Path::new(&output_for_worker)),
                    column,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let preview: String = result.chars().take(100_000).collect();
                    set_result(
                        &result_view,
                        &format!("# Discrete Color Scheme\nOutput: {output_for_done}\n\n{preview}"),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Discrete Color Scheme\n\nError:\n{error}\n"),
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
            "gntools-rs-color-scheme-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn palette_matches_python_golden_angle_colors() {
        let expected = [
            (242, 85, 85),
            (58, 110, 234),
            (146, 225, 34),
            (217, 76, 199),
            (61, 242, 212),
            (234, 143, 35),
            (115, 79, 225),
            (61, 217, 54),
            (242, 36, 105),
            (82, 177, 234),
            (211, 225, 56),
            (178, 33, 217),
        ];
        for (index, color) in expected.into_iter().enumerate() {
            assert_eq!(palette_color(index), color, "index {index}");
        }
    }

    #[test]
    fn annotates_unique_values_with_python_newlines_and_short_line_skips() {
        let work = temp_dir("run");
        let input = work.join("table.tsv");
        let output = work.join("out.tsv");
        fs::write(&input, "A\tx\r\n\r\nB\ty\r\nA\tx\r\nshort\r\n").unwrap();
        let mut logs = Vec::new();
        let result = discrete_color_scheme(&input, Some(&output), 1, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        let expected = "A\tx\t242,85,85\n\nB\ty\t58,110,234\nA\tx\t242,85,85\nshort\n";
        assert_eq!(result, expected);
        assert_eq!(fs::read_to_string(&output).unwrap(), expected);
        assert_eq!(
            logs,
            vec![
                "[ColorScheme] Skip short line 5".to_string(),
                format!("[ColorScheme] Wrote {}", output.display()),
                "[ColorScheme] 2 unique value(s)".to_string(),
            ]
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn rejects_negative_columns_and_missing_tables() {
        let work = temp_dir("errors");
        let input = work.join("table.tsv");
        fs::write(&input, "A\tx\n").unwrap();
        assert_eq!(
            discrete_color_scheme(&input, None, -1, &mut |_| {}).unwrap_err(),
            "The colour column index must not be negative."
        );
        let missing = work.join("missing.tsv");
        assert_eq!(
            discrete_color_scheme(&missing, None, 0, &mut |_| {}).unwrap_err(),
            format!("Table not found: {}", missing.display())
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn default_output_path_uses_python_dirname_and_stem() {
        assert_eq!(
            default_output_path("data/table.tsv", ""),
            "data/table_colored.tsv"
        );
        assert_eq!(default_output_path("table", ""), "./table_colored.tsv");
        assert_eq!(
            default_output_path("data/table.tsv", "out"),
            "out/table_colored.tsv"
        );
    }
}
