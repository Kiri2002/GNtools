use std::path::Path;
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::table_cast::{py_splitlines, python_repr};

const PREFIX: &str = "[TAU]";

fn is_number(value: &str) -> bool {
    let trimmed = value.trim();
    !trimmed.is_empty()
        && trimmed.chars().all(|character| {
            character.is_ascii_digit() || matches!(character, '-' | '+' | '.' | 'e' | 'E')
        })
}

fn parse_number(value: &str) -> Result<f64, String> {
    value
        .trim()
        .parse::<f64>()
        .map_err(|_| format!("could not convert string to float: {}", python_repr(value)))
}

fn java_shortest_digits(value: f64) -> (String, i32) {
    let magnitude = value.abs();
    if magnitude == 0.0 {
        return ("0".to_string(), 0);
    }
    if magnitude.fract() == 0.0 && magnitude < 9_223_372_036_854_775_808.0 {
        let exact = magnitude as u64;
        let binary_exponent = 63 - exact.leading_zeros();
        let extra = binary_exponent as i32 - 53 - 1;
        let mut insignificant = 0u32;
        if extra > 1 {
            let power_value = 1u64 << extra as u32;
            insignificant = power_value.to_string().len() as u32 - 1;
        }
        let power = 10u64.pow(insignificant);
        let scaled = (exact + power / 2) / power;
        let text = scaled.to_string();
        let exponent = text.len() as i32 - 1 + insignificant as i32;
        let digits = text.trim_end_matches('0');
        let digits = if digits.is_empty() { "0" } else { digits };
        return (digits.to_string(), exponent);
    }

    let text = format!("{magnitude:?}");
    let (mantissa, exp10) = match text.find(['e', 'E']) {
        Some(index) => (
            text[..index].to_string(),
            text[index + 1..].parse::<i32>().unwrap_or(0),
        ),
        None => (text, 0),
    };
    let (int_part, frac_part) = mantissa.split_once('.').unwrap_or((&mantissa, ""));
    let mut digits = format!("{int_part}{frac_part}");
    let mut point = int_part.len() as i32;
    let mut lead = 0;
    while lead < digits.len() - 1 && digits.as_bytes()[lead] == b'0' {
        lead += 1;
    }
    point -= lead as i32;
    digits = digits[lead..].trim_end_matches('0').to_string();
    if digits.is_empty() {
        digits.push('0');
    }
    (digits, point - 1 + exp10)
}

/// Matches JDK 17's `Double.toString`, including its integral-double fast path.
pub(crate) fn java_double_to_string(value: f64) -> String {
    if value.is_nan() {
        return "NaN".to_string();
    }
    if value.is_infinite() {
        return if value > 0.0 { "Infinity" } else { "-Infinity" }.to_string();
    }
    if value == 0.0 {
        return if value.is_sign_negative() {
            "-0.0"
        } else {
            "0.0"
        }
        .to_string();
    }

    let sign = if value < 0.0 { "-" } else { "" };
    let (digits, exponent) = java_shortest_digits(value);
    if (-3..7).contains(&exponent) {
        let (int_digits, frac_digits) = if exponent >= 0 {
            let int_len = (exponent + 1) as usize;
            if digits.len() <= int_len {
                (
                    format!("{digits}{}", "0".repeat(int_len - digits.len())),
                    "0".to_string(),
                )
            } else {
                let rest = &digits[int_len..];
                (
                    digits[..int_len].to_string(),
                    if rest.is_empty() {
                        "0".to_string()
                    } else {
                        rest.to_string()
                    },
                )
            }
        } else {
            (
                "0".to_string(),
                format!("{}{digits}", "0".repeat((-exponent - 1) as usize)),
            )
        };
        format!("{sign}{int_digits}.{frac_digits}")
    } else {
        let rest = if digits.len() > 1 { &digits[1..] } else { "0" };
        format!("{sign}{}.{rest}E{exponent}", &digits[..1])
    }
}

fn tau(values: &[&str]) -> Result<f64, String> {
    let mut numbers = Vec::new();
    let mut maximum = f64::NEG_INFINITY;
    for &value in values {
        if !is_number(value) {
            return Ok(f64::NAN);
        }
        let number = parse_number(value)?;
        if number < 0.0 {
            return Ok(f64::NAN);
        }
        maximum = maximum.max(number);
        numbers.push(number);
    }
    if maximum == 0.0 {
        return Ok(0.0);
    }
    if numbers.len() == 1 {
        return Ok(f64::NAN);
    }
    let mut total = 0.0;
    for number in &numbers {
        total += 1.0 - number / maximum;
    }
    Ok(total / (values.len() as f64 - 1.0))
}

pub fn tau_table<F>(text: &str, log: &mut F) -> Result<String, String>
where
    F: FnMut(&str),
{
    let lines = py_splitlines(text);
    if lines.is_empty() {
        return Err("The expression matrix is empty.".to_string());
    }
    let col_names: Vec<&str> = lines[0].split('\t').collect();
    let mut output = vec![format!(
        "Preferred Sample\tTAU Index\t{}",
        col_names.join("\t")
    )];

    for &line in &lines[1..] {
        let columns: Vec<&str> = line.split('\t').collect();
        let tau_index = tau(&columns[1..])?;
        let mut invalid = false;
        let mut max_value = f64::NEG_INFINITY;
        let mut max_index = -1isize;
        for (index, &value) in columns.iter().enumerate().skip(1) {
            if !is_number(value) {
                invalid = true;
                break;
            }
            let number = parse_number(value)?;
            if max_value < number {
                max_value = number;
                max_index = index as isize;
            }
        }
        if invalid {
            let excerpt: String = line.chars().take(60).collect();
            log(&format!(
                "{PREFIX} Invalid value in line: {}",
                python_repr(&excerpt)
            ));
            output.push(format!("NA\tNA\t{line}"));
            continue;
        }
        let Some(preferred_index) =
            super::table_column_select::python_index(max_index, col_names.len())
        else {
            return Err("list index out of range".to_string());
        };
        let preferred = col_names[preferred_index];
        output.push(format!(
            "{preferred}\t{}\t{line}",
            java_double_to_string(tau_index)
        ));
    }

    Ok(output.into_iter().map(|line| format!("{line}\n")).collect())
}

pub fn tau_calc<F>(in_path: &Path, out_path: Option<&Path>, log: &mut F) -> Result<String, String>
where
    F: FnMut(&str),
{
    if !in_path.is_file() {
        return Err(format!("Input table not found: {}", in_path.display()));
    }
    let bytes = std::fs::read(in_path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let result = tau_table(&text, log)?;
    if let Some(out_path) = out_path {
        std::fs::write(out_path, result.as_bytes()).map_err(|error| error.to_string())?;
        log(&format!("{PREFIX} Wrote {}", out_path.display()));
    }
    Ok(result)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("TAU Calc page is missing widget #{name}"))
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

    bind_file_chooser(
        &input_btn,
        &input_entry,
        window,
        false,
        "Select Expression Matrix",
    );
    bind_file_chooser(&output_btn, &output_entry, window, true, "Save TAU Table");
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let in_path = input_entry.text().trim().to_string();
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select an existing matrix file."),
            );
            return;
        }
        let out_path = output_entry.text().trim().to_string();
        append_log(
            &log_textview,
            &format!("{PREFIX} Computing TAU for {in_path} ..."),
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
                tau_calc(Path::new(&in_path), out_for_worker, &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let mut heading = "# TAU Calc\n".to_string();
                    if !out_path.is_empty() {
                        heading.push_str(&format!("Output: {out_path}\n\n"));
                    }
                    set_result(&result_view, &format!("{heading}{result}"));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(&result_view, &format!("# TAU Calc\n\nError:\n{error}\n"));
                }
            },
        );
    });
    Ok(())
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

    fn temp_path(name: &str) -> std::path::PathBuf {
        let unique = format!(
            "gntools-rs-tau-{}-{}-{}",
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
    fn tau_table_matches_python_outputs_and_logs() {
        let normal = "Gene\tS1\tS2\tS3\nG1\t1\t3\t2\nG2\t0\t0\t0\nG3\t2\t2\t2\n";
        let mut logs = Vec::new();
        let result = tau_table(normal, &mut |message| logs.push(message.to_string())).unwrap();
        assert_eq!(
            result,
            "Preferred Sample\tTAU Index\tGene\tS1\tS2\tS3\nS2\t0.5\tG1\t1\t3\t2\nS1\t0.0\tG2\t0\t0\t0\nS1\t0.0\tG3\t2\t2\t2\n"
        );
        assert!(logs.is_empty());

        let invalid = "Gene\tS1\tS2\tS3\nG1\t1\t-2\t3\nG2\t1\tx\t2\nG3\t1\t\t2\n";
        let mut logs = Vec::new();
        let result = tau_table(invalid, &mut |message| logs.push(message.to_string())).unwrap();
        assert_eq!(
            result,
            "Preferred Sample\tTAU Index\tGene\tS1\tS2\tS3\nS3\tNaN\tG1\t1\t-2\t3\nNA\tNA\tG2\t1\tx\t2\nNA\tNA\tG3\t1\t\t2\n"
        );
        assert_eq!(
            logs,
            vec![
                "[TAU] Invalid value in line: 'G2\\t1\\tx\\t2'".to_string(),
                "[TAU] Invalid value in line: 'G3\\t1\\t\\t2'".to_string(),
            ]
        );

        let mut logs = Vec::new();
        let result = tau_table("Gene\tS1\tS2\nG1\n", &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(
            result,
            "Preferred Sample\tTAU Index\tGene\tS1\tS2\nS2\t-0.0\tG1\n"
        );
        assert!(logs.is_empty());
        assert_eq!(
            tau_table("Gene\tS1\tS2\n", &mut |_| {}).unwrap(),
            "Preferred Sample\tTAU Index\tGene\tS1\tS2\n"
        );
        assert_eq!(
            tau_table("Gene\tS1\nG1\t5\n", &mut |_| {}).unwrap(),
            "Preferred Sample\tTAU Index\tGene\tS1\nS1\tNaN\tG1\t5\n"
        );
        assert_eq!(
            tau_table("Gene\tS1\tS2\nG1\t-1\t-2\n", &mut |_| {}).unwrap(),
            "Preferred Sample\tTAU Index\tGene\tS1\tS2\nS1\tNaN\tG1\t-1\t-2\n"
        );
    }

    #[test]
    fn tau_reports_empty_matrix_and_float_errors_like_python() {
        let mut logs = Vec::new();
        assert_eq!(
            tau_table("", &mut |message| logs.push(message.to_string())).unwrap_err(),
            "The expression matrix is empty."
        );
        assert!(logs.is_empty());
        assert_eq!(
            tau_table("Gene\tS1\nX\t.\n", &mut |_| {}).unwrap_err(),
            "could not convert string to float: '.'"
        );
        assert_eq!(tau(&[]).unwrap(), -0.0);
        assert_eq!(tau(&["0"]).unwrap(), 0.0);
        assert!(tau(&["1e999", "1"]).unwrap().is_nan());
        assert_eq!(tau(&["1", "2", "3"]).unwrap(), 0.5);
        assert!(
            tau(&["0.1", "0.2", "0.3"]).unwrap().to_bits() == 0.49999999999999994_f64.to_bits()
        );
    }

    #[test]
    fn tau_java_double_formatting_matches_jdk17() {
        let cases = [
            (0.0, "0.0"),
            (-0.0, "-0.0"),
            (1.0, "1.0"),
            (0.1, "0.1"),
            (1.0 / 3.0, "0.3333333333333333"),
            (2.0 / 3.0, "0.6666666666666666"),
            (1e20, "1.0E20"),
            (1e-7, "1.0E-7"),
            (1.2345678901234567, "1.2345678901234567"),
            (123456.0, "123456.0"),
            (0.49999999999999994, "0.49999999999999994"),
            (0.33333333333333337, "0.33333333333333337"),
            (5e-324, "5.0E-324"),
            (1.7976931348623157e308, "1.7976931348623157E308"),
            (9007199254740992.0, "9.007199254740992E15"),
            (1e16, "1.0E16"),
            (0.001234, "0.001234"),
            (0.0001234, "1.234E-4"),
            (9999999.0, "9999999.0"),
            (f64::NAN, "NaN"),
            (f64::INFINITY, "Infinity"),
            (f64::NEG_INFINITY, "-Infinity"),
        ];
        for (value, expected) in cases {
            assert_eq!(java_double_to_string(value), expected, "{value:?}");
        }
    }

    #[test]
    fn tau_reads_file_writes_output_and_reports_missing_input() {
        let input = temp_path("input.tsv");
        let output = temp_path("output.tsv");
        std::fs::write(&input, "Gene\tS1\tS2\nG1\t1\t3\n").unwrap();
        let mut logs = Vec::new();
        let result = tau_calc(&input, Some(&output), &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(
            result,
            "Preferred Sample\tTAU Index\tGene\tS1\tS2\nS2\t0.6666666666666667\tG1\t1\t3\n"
        );
        assert_eq!(std::fs::read_to_string(&output).unwrap(), result);
        assert_eq!(logs, vec![format!("[TAU] Wrote {}", output.display())]);

        let missing = temp_path("missing.tsv");
        assert_eq!(
            tau_calc(&missing, None, &mut |_| {}).unwrap_err(),
            format!("Input table not found: {}", missing.display())
        );
        let _ = std::fs::remove_file(input);
        let _ = std::fs::remove_file(output);
    }
}
