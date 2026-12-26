use std::collections::HashMap;
use std::path::Path;
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::table_cast::py_splitlines;
use super::table_column_select::read_input_text;

const PREFIX: &str = "[GenbankInfo]";
const HEADERS: [&str; 18] = [
    "locus",
    "definition",
    "accession",
    "version",
    "keyword",
    "source",
    "source_organism",
    "feature_source_organism",
    "feature_source_mol_type",
    "feature_source_strain",
    "feature_source_isolate",
    "feature_source_isolation_source",
    "feature_source_db_xerf",
    "feature_source_lab_host",
    "feature_source_country",
    "feature_source_collection_date",
    "feature_source_collected_by",
    "feature_source_identified_by",
];

const FEATURE_FIELDS: [(&str, &str); 11] = [
    ("/organism=", "feature_source_organism"),
    ("/mol_type=", "feature_source_mol_type"),
    ("/strain=", "feature_source_strain"),
    ("/isolate=", "feature_source_isolate"),
    ("/isolation_source=", "feature_source_isolation_source"),
    ("/db_xref=", "feature_source_db_xerf"),
    ("/lab_host=", "feature_source_lab_host"),
    ("/country=", "feature_source_country"),
    ("/collection_date=", "feature_source_collection_date"),
    ("/collected_by=", "feature_source_collected_by"),
    ("/identified_by=", "feature_source_identified_by"),
];

fn is_ascii_blank(line: &str) -> bool {
    line.chars()
        .all(|character| matches!(character, ' ' | '\t' | '\n' | '\r' | '\u{0b}' | '\u{0c}'))
}

/// Mirrors Python's `re.split(r"\s+", line, maxsplit=1)`.
fn split_ws_once(line: &str) -> (&str, Option<&str>) {
    let Some(start) = line
        .char_indices()
        .find(|(_, character)| character.is_whitespace())
        .map(|(index, _)| index)
    else {
        return (line, None);
    };
    let rest = &line[start..];
    let run_len = rest
        .find(|character: char| !character.is_whitespace())
        .unwrap_or(rest.len());
    let end = start + run_len;
    (&line[..start], Some(&line[end..]))
}

fn read_entries<'a>(lines: &[&'a str]) -> Vec<Vec<&'a str>> {
    let mut entries = Vec::new();
    let mut index = 0;
    let total = lines.len();
    while index < total && (is_ascii_blank(lines[index]) || lines[index].starts_with(' ')) {
        index += 1;
    }
    while index < total {
        let mut entry = vec![lines[index]];
        index += 1;
        while index < total {
            let line = lines[index];
            if is_ascii_blank(line) {
                index += 1;
                continue;
            }
            if !line.starts_with(' ') {
                break;
            }
            entry.push(line);
            index += 1;
        }
        entries.push(entry);
    }
    entries
}

fn java_list_to_string(entry: &[&str]) -> String {
    format!("[{}]", entry.join(", "))
}

fn extract_record(entry: &[&str]) -> HashMap<String, String> {
    let mut record = HashMap::new();
    let (part, rest) = split_ws_once(entry[0]);
    let rest = rest.unwrap_or("");

    if part.starts_with("LOCUS") {
        let (locus, _) = split_ws_once(rest);
        record.insert("locus".to_string(), locus.to_string());
    } else if part.starts_with("DEFINITION") {
        let mut value = format!("{rest} ");
        for _line in &entry[1..] {
            value.push_str(&java_list_to_string(entry));
            value.push(' ');
        }
        value.pop();
        record.insert("definition".to_string(), value);
    } else if part.starts_with("ACCESSION") {
        let mut value = format!("{rest} ");
        for _line in &entry[1..] {
            value.push_str(&java_list_to_string(entry));
            value.push(' ');
        }
        value.pop();
        record.insert("accession".to_string(), value);
    } else if part.starts_with("VERSION") {
        let mut value = format!("{rest} ");
        for _line in &entry[1..] {
            value.push_str(&java_list_to_string(entry));
            value.push(' ');
        }
        value.pop();
        record.insert("version".to_string(), value);
    } else if part.starts_with("KEYWORDS") {
        let mut value = format!("{rest} ");
        for _line in &entry[1..] {
            value.push_str(&java_list_to_string(entry));
            value.push(' ');
        }
        value.pop();
        record.insert("keyword".to_string(), value);
    } else if part.starts_with("SOURCE") {
        record.insert("source".to_string(), rest.to_string());
        let mut organism = " ".to_string();
        for line in &entry[1..] {
            if line.contains("ORGANISM") {
                let (_, value) = split_ws_once(line);
                if let Some(value) = value {
                    organism.push_str(value);
                    organism.push(' ');
                }
            } else {
                organism.push_str(line);
                organism.push(' ');
            }
        }
        organism.pop();
        record.insert("source_organism".to_string(), organism);
    } else if part.starts_with("FEATURES") {
        for line in &entry[1..] {
            for (marker, field) in FEATURE_FIELDS {
                if line.contains(marker) {
                    if let Some((_, value)) = line.split_once('=') {
                        record.insert(field.to_string(), value.replace('"', ""));
                    }
                    break;
                }
            }
        }
    }
    record
}

pub fn genbank_info_table<F>(text: &str, log: &mut F) -> String
where
    F: FnMut(&str),
{
    let lines = py_splitlines(text);
    let entries = read_entries(&lines);
    let mut rows: Vec<Vec<String>> = Vec::new();
    let mut current: HashMap<String, String> = HashMap::new();

    for entry in &entries {
        let (part, _) = split_ws_once(entry[0]);
        let update = extract_record(entry);
        if part.starts_with("LOCUS") {
            current = update;
        } else if part != "//" {
            current.extend(update);
        } else if current.is_empty() {
            log(&format!("{PREFIX} Skip terminator without a record."));
        } else {
            rows.push(
                HEADERS
                    .iter()
                    .map(|name| current.get(*name).cloned().unwrap_or_default())
                    .collect(),
            );
            let locus = current.get("locus").map(String::as_str).unwrap_or("");
            log(&format!("{PREFIX} {locus}"));
            current.clear();
        }
    }

    let mut output = format!("{}\n", HEADERS.join("\t"));
    for row in rows {
        output.push_str(&row.join("\t"));
        output.push_str("\t\n");
    }
    output
}

pub fn genbank_info_extract<F>(
    in_path: &Path,
    out_path: Option<&Path>,
    log: &mut F,
) -> Result<String, String>
where
    F: FnMut(&str),
{
    if !in_path.is_file() {
        return Err(format!("Input file not found: {}", in_path.display()));
    }
    let text = read_input_text(in_path)?;
    let result = genbank_info_table(&text, log);
    if let Some(out_path) = out_path {
        std::fs::write(out_path, result.as_bytes()).map_err(|error| error.to_string())?;
        log(&format!("{PREFIX} Wrote {}", out_path.display()));
    }
    Ok(result)
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Genbank Info. Extract page is missing widget #{name}"))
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
        "Select GenBank File",
    );
    bind_file_chooser(&output_btn, &output_entry, window, true, "Save Info Table");
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let in_path = input_entry.text().trim().to_string();
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select an existing GenBank file."),
            );
            return;
        }
        let out_path = output_entry.text().trim().to_string();
        append_log(&log_textview, &format!("{PREFIX} Parsing {in_path} ..."));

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
                genbank_info_extract(Path::new(&in_path), out_for_worker, &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(result) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    let mut heading = "# Genbank Info. Extract\n".to_string();
                    if !out_path.is_empty() {
                        heading.push_str(&format!("Output: {out_path}\n\n"));
                    }
                    set_result(&result_view, &format!("{heading}{result}"));
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Genbank Info. Extract\n\nError:\n{error}\n"),
                    );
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

    const FIXTURE: &str = "LOCUS       seq1 123 bp DNA linear BCT 01-JAN-2020\nDEFINITION  First record.\n            Second line.\nACCESSION   ABC123\nVERSION     ABC123.1\nKEYWORDS    .\nSOURCE      Escherichia coli\n  ORGANISM  Escherichia coli\n            Bacteria; Proteobacteria.\nFEATURES             Location/Qualifiers\n     source          1..123\n                     /organism=\"Escherichia coli\"\n                     /mol_type=\"genomic DNA\"\n                     /strain=\"K12\"\n                     /db_xref=\"taxon:562\"\nORIGIN\n        1 atgc\n//\nLOCUS       seq2 4 bp DNA linear\nDEFINITION  Second\nACCESSION   DEF456\n//\nDEFINITION  Orphan definition\n//\n//\n";

    fn temp_path(name: &str) -> std::path::PathBuf {
        let unique = format!(
            "gntools-rs-genbank-{}-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos(),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn expected_full() -> String {
        format!(
            "{}\nseq1\tFirst record. [DEFINITION  First record.,             Second line.]\tABC123\tABC123.1\t.\tEscherichia coli\t ORGANISM  Escherichia coli             Bacteria; Proteobacteria.\tEscherichia coli\tgenomic DNA\tK12\t\t\ttaxon:562\t\t\t\t\t\t\nseq2\tSecond\tDEF456\t\t\t\t\t\t\t\t\t\t\t\t\t\t\t\t\n\tOrphan definition\t\t\t\t\t\t\t\t\t\t\t\t\t\t\t\t\t\n",
            HEADERS.join("\t")
        )
    }

    #[test]
    fn genbank_table_matches_python_quirks_and_logs() {
        let mut logs = Vec::new();
        let result = genbank_info_table(FIXTURE, &mut |message| logs.push(message.to_string()));
        assert_eq!(result, expected_full());
        assert_eq!(
            logs,
            vec![
                "[GenbankInfo] seq1".to_string(),
                "[GenbankInfo] seq2".to_string(),
                "[GenbankInfo] ".to_string(),
                "[GenbankInfo] Skip terminator without a record.".to_string(),
            ]
        );

        assert_eq!(
            genbank_info_table("", &mut |_| {}),
            format!("{}\n", HEADERS.join("\t"))
        );
        let mut logs = Vec::new();
        assert_eq!(
            genbank_info_table("//\n", &mut |message| { logs.push(message.to_string()) }),
            format!("{}\n", HEADERS.join("\t"))
        );
        assert_eq!(
            logs,
            vec!["[GenbankInfo] Skip terminator without a record.".to_string()]
        );
    }

    #[test]
    fn genbank_reads_gzip_writes_output_and_reports_missing_input() {
        use flate2::Compression;
        use flate2::write::GzEncoder;
        use std::io::Write;

        let input = temp_path("input.gb.gz");
        let output = temp_path("output.tsv");
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(FIXTURE.as_bytes()).unwrap();
        std::fs::write(&input, encoder.finish().unwrap()).unwrap();
        let mut logs = Vec::new();
        let result = genbank_info_extract(&input, Some(&output), &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(result, expected_full());
        assert_eq!(std::fs::read_to_string(&output).unwrap(), result);
        assert_eq!(
            logs,
            vec![
                "[GenbankInfo] seq1".to_string(),
                "[GenbankInfo] seq2".to_string(),
                "[GenbankInfo] ".to_string(),
                "[GenbankInfo] Skip terminator without a record.".to_string(),
                format!("[GenbankInfo] Wrote {}", output.display()),
            ]
        );

        let missing = temp_path("missing.gb");
        assert_eq!(
            genbank_info_extract(&missing, None, &mut |_| {}).unwrap_err(),
            format!("Input file not found: {}", missing.display())
        );
        let _ = std::fs::remove_file(input);
        let _ = std::fs::remove_file(output);
    }
}
