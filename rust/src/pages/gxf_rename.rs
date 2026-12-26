use std::collections::HashMap;
use std::path::{Path, PathBuf};

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::gxf_io::{GxfType, detect_gxf_type, parse_gxf_records, read_gxf_text, write_records};
use super::table_cast::{py_splitlines, python_repr};

const RENAME_KEYS: [&str; 5] = ["ID", "Parent", "gene_id", "transcript_id", "name"];

#[derive(Debug)]
struct RenameStats {
    gxf_type: GxfType,
    records: usize,
    renamed: usize,
    map_size: usize,
}

fn parse_rename_map(text: &str) -> Result<HashMap<String, String>, String> {
    let mut mapping = HashMap::new();
    for line in py_splitlines(text) {
        if line.trim().is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 2 {
            return Err(format!(
                "Invalid rename map line (expected OldName<TAB>NewName): {}",
                python_repr(line)
            ));
        }
        mapping.insert(columns[0].trim().to_string(), columns[1].trim().to_string());
    }
    Ok(mapping)
}

fn rename_gxf(
    input_path: &Path,
    output_path: &Path,
    map_text: &str,
) -> Result<RenameStats, String> {
    let text = read_gxf_text(input_path)?;
    let Some(gxf_type) = detect_gxf_type(&text) else {
        return Err("Cannot decide whether the input file is GFF3 or GTF format.".to_string());
    };
    let mapping = parse_rename_map(map_text)?;
    let mut records = parse_gxf_records(&text, gxf_type)?;
    let mut renamed = 0usize;
    for record in &mut records {
        for (key, values) in &mut record.attributes {
            if !RENAME_KEYS.contains(&key.as_str()) {
                continue;
            }
            for value in values {
                if let Some(replacement) = mapping.get(value) {
                    *value = replacement.clone();
                    renamed += 1;
                }
            }
        }
    }
    write_records(output_path, &records, gxf_type, false, true)?;
    Ok(RenameStats {
        gxf_type,
        records: records.len(),
        renamed,
        map_size: mapping.len(),
    })
}

fn input_stem(input: &str) -> String {
    Path::new(input)
        .file_stem()
        .map(|stem| stem.to_string_lossy().into_owned())
        .unwrap_or_default()
}

fn resolve_output_path(input: &str, output: &str) -> String {
    let derived = format!("{}.renamed.gxf", input_stem(input));
    if !output.is_empty() {
        if Path::new(output).is_dir() {
            return Path::new(output)
                .join(&derived)
                .to_string_lossy()
                .into_owned();
        }
        return output.to_string();
    }
    let input_path = Path::new(input);
    let parent = input_path
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    parent.join(derived).to_string_lossy().into_owned()
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GXF Rename page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_gxf_entry")?;
    let input_browse_btn = widget::<gtk::Button>(builder, "input_gxf_btn")?;
    let map_entry = widget::<gtk::Entry>(builder, "map_file_entry")?;
    let map_browse_btn = widget::<gtk::Button>(builder, "map_file_btn")?;
    let map_textview = widget::<gtk::TextView>(builder, "map_textview")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_gxf_entry")?;
    let output_browse_btn = widget::<gtk::Button>(builder, "output_gxf_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    bind_file_chooser(
        &input_browse_btn,
        &input_entry,
        window,
        ChooserMode::OpenFile,
        "Select Input GFF3/GTF File",
    );
    bind_file_chooser(
        &map_browse_btn,
        &map_entry,
        window,
        ChooserMode::OpenFile,
        "Select Rename Map File",
    );
    bind_file_chooser(
        &output_browse_btn,
        &output_entry,
        window,
        ChooserMode::SaveFile,
        "Save Output GXF File",
    );
    attach_input_drop(&input_entry);
    attach_input_drop(&map_entry);
    attach_output_drop(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_entry_for_run = input_entry.clone();
    let map_entry_for_run = map_entry.clone();
    let map_textview_for_run = map_textview.clone();
    let output_entry_for_run = output_entry.clone();
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    run_button.connect_clicked(move |_| {
        let in_path = input_entry_for_run.text().trim().to_string();
        let out_entry = output_entry_for_run.text().trim().to_string();
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_for_run,
                &format!(
                    "[GXFRename] Error: input GXF file not found: {}",
                    if in_path.is_empty() {
                        "(not set)"
                    } else {
                        &in_path
                    }
                ),
            );
            return;
        }

        let buffer = map_textview_for_run.buffer();
        let pasted = buffer.text(
            &buffer.start_iter(),
            &buffer.end_iter(),
            true,
        );
        let (map_text, map_source) = if !pasted.trim().is_empty() {
            (pasted.to_string(), "paste".to_string())
        } else {
            let map_path = map_entry_for_run.text().trim().to_string();
            if map_path.is_empty() || !Path::new(&map_path).is_file() {
                append_log(
                    &log_for_run,
                    &format!(
                        "[GXFRename] Error: rename map neither pasted nor found: {}",
                        if map_path.is_empty() {
                            "(not set)"
                        } else {
                            &map_path
                        }
                    ),
                );
                return;
            }
            match read_gxf_text(Path::new(&map_path)) {
                Ok(text) => (text, map_path),
                Err(error) => {
                    append_log(&log_for_run, &format!("[GXFRename] Error: {error}"));
                    return;
                }
            }
        };

        let out_path = resolve_output_path(&in_path, &out_entry);
        append_log(
            &log_for_run,
            &format!("[GXFRename] Starting: {in_path} -> {out_path}"),
        );
        append_log(
            &log_for_run,
            &format!("[GXFRename] Rename map: {map_source}"),
        );

        let input_for_worker = PathBuf::from(&in_path);
        let output_for_worker = PathBuf::from(&out_path);
        let map_for_worker = map_text.clone();
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        let input_for_done = in_path;
        let output_for_done = out_path;
        state.run(
            move || {
                rename_gxf(
                    &input_for_worker,
                    &output_for_worker,
                    &map_for_worker,
                )
            },
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(
                        &log_for_done,
                        &format!(
                            "[GXFRename] Finished: {} record(s), {} attribute value(s) renamed, {} map entr(ies).",
                            stats.records, stats.renamed, stats.map_size
                        ),
                    );
                    append_log(
                        &log_for_done,
                        &format!("[GXFRename] Output: {output_for_done}"),
                    );
                    set_result(
                        &result_for_done,
                        &format!(
                            "# GXF Rename\nInput: {input_for_done}\nOutput: {output_for_done}\nFormat: {}\nRecords: {}\nRenamed values: {}\nMap entries: {}\n",
                            stats.gxf_type.name(),
                            stats.records,
                            stats.renamed,
                            stats.map_size
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[GXFRename] Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# GXF Rename\n\nError:\n{error}\n"),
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

fn attach_output_drop(entry: &gtk::Entry) {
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

fn bind_file_chooser(
    button: &gtk::Button,
    entry: &gtk::Entry,
    window: &gtk::Window,
    mode: ChooserMode,
    title: &'static str,
) {
    let entry = entry.clone();
    let window = window.clone();
    button.connect_clicked(move |_| {
        let dialog = gtk::FileDialog::new();
        dialog.set_title(title);
        dialog.set_modal(true);
        let entry = entry.clone();
        let apply = move |file: gio::File| {
            if let Some(path) = file.path() {
                entry.set_text(&path.to_string_lossy());
            }
        };
        match mode {
            ChooserMode::OpenFile => {
                dialog.open(Some(&window), None::<&gio::Cancellable>, move |result| {
                    if let Ok(file) = result {
                        apply(file);
                    }
                });
            }
            ChooserMode::SaveFile => {
                dialog.save(Some(&window), None::<&gio::Cancellable>, move |result| {
                    if let Ok(file) = result {
                        apply(file);
                    }
                });
            }
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-gxf-rename-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn map(entries: &[(&str, &str)]) -> HashMap<String, String> {
        entries
            .iter()
            .map(|(key, value)| ((*key).to_string(), (*value).to_string()))
            .collect()
    }

    #[test]
    fn rename_map_parsing_matches_python() {
        assert_eq!(parse_rename_map("g1\tG1\n").unwrap(), map(&[("g1", "G1")]));
        assert_eq!(
            parse_rename_map(" g1 \t G1 \n\n").unwrap(),
            map(&[("g1", "G1")])
        );
        assert_eq!(
            parse_rename_map("g1\tG1\n g1 \tG2\n").unwrap(),
            map(&[("g1", "G2")])
        );
        assert_eq!(
            parse_rename_map("g1\tG1\tcomment\n").unwrap(),
            map(&[("g1", "G1")])
        );
        assert_eq!(parse_rename_map("\n  \n").unwrap(), map(&[]));
        assert_eq!(parse_rename_map("g1\t\n").unwrap(), map(&[("g1", "")]));
        assert_eq!(
            parse_rename_map("g1\tG1\r\n").unwrap(),
            map(&[("g1", "G1")])
        );
        assert_eq!(
            parse_rename_map("g1\tG1\nbad\n").unwrap_err(),
            "Invalid rename map line (expected OldName<TAB>NewName): 'bad'"
        );
        assert_eq!(
            parse_rename_map("g1\tG1\nbad\tline\twith extra\n").unwrap(),
            map(&[("g1", "G1"), ("bad", "line")])
        );
    }

    #[test]
    fn rename_outputs_and_counts_match_python() {
        let root = temp_path("run");
        std::fs::create_dir_all(&root).unwrap();
        let gff3 = root.join("input.gff3");
        let gff3_output = root.join("output.gff3");
        std::fs::write(
            &gff3,
            "# c\nchr1\tsrc\tgene\t1\t2\t.\t+\t.\tID=g1;Name=Gene1;name=n1;gene_id=g1\nchr1\tsrc\tmRNA\t1\t2\t.\t+\t.\tID=t1;Parent=g1;name=n1\n",
        )
        .unwrap();
        let stats = rename_gxf(&gff3, &gff3_output, "g1\tG1\nt1\tT1\nn1\tN1\n").unwrap();
        assert_eq!(
            std::fs::read_to_string(&gff3_output).unwrap(),
            "chr1\tsrc\tgene\t1\t2\t.\t+\t.\tID=G1;Name=Gene1;name=N1;gene_id=G1\nchr1\tsrc\tmRNA\t1\t2\t.\t+\t.\tID=T1;Parent=G1;name=N1\n"
        );
        assert_eq!(stats.gxf_type, GxfType::Gff3);
        assert_eq!(stats.records, 2);
        assert_eq!(stats.renamed, 6);
        assert_eq!(stats.map_size, 3);

        let gtf = root.join("input.gtf");
        let gtf_output = root.join("output.gtf");
        std::fs::write(
            &gtf,
            "# c\nchr1\tsrc\tgene\t1\t2\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\"; name \"n1\"; Name \"N2\";\n",
        )
        .unwrap();
        let stats = rename_gxf(&gtf, &gtf_output, "g1\tG1\nt1\tT1\nn1\tN1\nN2\tNN2\n").unwrap();
        assert_eq!(
            std::fs::read_to_string(&gtf_output).unwrap(),
            "chr1\tsrc\tgene\t1\t2\t.\t+\t.\tgene_id \"G1\";transcript_id \"T1\";name \"N1\";Name \"N2\"\n"
        );
        assert_eq!(stats.gxf_type, GxfType::Gtf);
        assert_eq!(stats.records, 1);
        assert_eq!(stats.renamed, 3);
        assert_eq!(stats.map_size, 4);

        let duplicate = root.join("duplicate.gff3");
        let duplicate_output = root.join("duplicate.out");
        std::fs::write(
            &duplicate,
            "chr1\tsrc\tgene\t1\t2\t.\t+\t.\tID=g1;Parent=g1;Name=g1\n",
        )
        .unwrap();
        let stats = rename_gxf(&duplicate, &duplicate_output, "g1\tG1\n").unwrap();
        assert_eq!(
            std::fs::read_to_string(&duplicate_output).unwrap(),
            "chr1\tsrc\tgene\t1\t2\t.\t+\t.\tID=G1;Parent=G1;Name=g1\n"
        );
        assert_eq!(stats.renamed, 2);

        let empty_value = root.join("empty.gff3");
        let empty_output = root.join("empty.out");
        std::fs::write(
            &empty_value,
            "chr1\tsrc\tgene\t1\t2\t.\t+\t.\tID=g1;Parent=g1\n",
        )
        .unwrap();
        let stats = rename_gxf(&empty_value, &empty_output, "g1\t\n").unwrap();
        assert_eq!(
            std::fs::read_to_string(&empty_output).unwrap(),
            "chr1\tsrc\tgene\t1\t2\t.\t+\t.\tID=;Parent=\n"
        );
        assert_eq!(stats.renamed, 2);

        let undetected = root.join("undetected.gff3");
        std::fs::write(&undetected, "chr1\tsrc\tgene\t1\t2\t.\t+\t.\n").unwrap();
        assert_eq!(
            rename_gxf(&undetected, &gff3_output, "P_\tX\n").unwrap_err(),
            "Cannot decide whether the input file is GFF3 or GTF format."
        );
        let _ = std::fs::remove_dir_all(root);
    }

    #[test]
    fn output_paths_match_python() {
        let root = temp_path("paths");
        std::fs::create_dir_all(&root).unwrap();
        let directory = root.to_string_lossy();
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", ""),
            "/tmp/in/sample.renamed.gxf"
        );
        assert_eq!(
            resolve_output_path("sample.gff3", ""),
            "./sample.renamed.gxf"
        );
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", &directory),
            root.join("sample.renamed.gxf").to_string_lossy()
        );
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", "/tmp/explicit.gxf"),
            "/tmp/explicit.gxf"
        );
        let _ = std::fs::remove_dir_all(root);
    }
}
