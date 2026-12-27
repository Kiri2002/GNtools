use std::collections::HashSet;
use std::path::{Path, PathBuf};

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::gxf_io::{GxfType, detect_gxf_type, parse_gxf_records, read_gxf_text, write_records};
use super::table_cast::py_splitlines;

#[derive(Debug)]
struct SelectStats {
    gxf_type: GxfType,
    records: usize,
    ids: usize,
}

fn parse_id_list(text: &str) -> HashSet<String> {
    py_splitlines(text)
        .into_iter()
        .filter(|line| !line.is_empty())
        .map(str::to_string)
        .collect()
}

fn select_gxf(input_path: &Path, output_path: &Path, id_text: &str) -> Result<SelectStats, String> {
    let text = read_gxf_text(input_path)?;
    let Some(gxf_type) = detect_gxf_type(&text) else {
        return Err("Cannot decide whether the input file is GFF3 or GTF format.".to_string());
    };
    let id_set = parse_id_list(id_text);
    let keys: &[&str] = match gxf_type {
        GxfType::Gff3 => &["ID", "Parent"],
        GxfType::Gtf => &["transcript_id", "gene_id"],
    };
    let records = parse_gxf_records(&text, gxf_type)?;
    let kept: Vec<_> = records
        .into_iter()
        .filter(|record| {
            keys.iter().any(|key| {
                record
                    .attributes
                    .iter()
                    .find(|(attribute_key, _)| attribute_key == key)
                    .is_some_and(|(_, values)| values.iter().any(|value| id_set.contains(value)))
            })
        })
        .collect();
    let count = kept.len();
    write_records(
        output_path,
        &kept,
        gxf_type,
        gxf_type == GxfType::Gff3,
        false,
    )?;
    Ok(SelectStats {
        gxf_type,
        records: count,
        ids: id_set.len(),
    })
}

fn input_stem(input: &str) -> String {
    Path::new(input)
        .file_stem()
        .map(|stem| stem.to_string_lossy().into_owned())
        .unwrap_or_default()
}

fn resolve_output_path(input: &str, output: &str) -> String {
    let derived = format!("{}.selected.gxf", input_stem(input));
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
        .ok_or_else(|| format!("GXF Select page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_gxf_entry")?;
    let input_browse_btn = widget::<gtk::Button>(builder, "input_gxf_btn")?;
    let id_entry = widget::<gtk::Entry>(builder, "id_list_entry")?;
    let id_browse_btn = widget::<gtk::Button>(builder, "id_list_btn")?;
    let id_textview = widget::<gtk::TextView>(builder, "id_textview")?;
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
        &id_browse_btn,
        &id_entry,
        window,
        ChooserMode::OpenFile,
        "Select ID List File",
    );
    bind_file_chooser(
        &output_browse_btn,
        &output_entry,
        window,
        ChooserMode::SaveFile,
        "Save Selected GXF File",
    );
    attach_input_drop(&input_entry);
    attach_input_drop(&id_entry);
    attach_output_drop(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_entry_for_run = input_entry.clone();
    let id_entry_for_run = id_entry.clone();
    let id_textview_for_run = id_textview.clone();
    let output_entry_for_run = output_entry.clone();
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    run_button.connect_clicked(move |_| {
        if state.is_busy() {
            return;
        }
        let in_path = input_entry_for_run.text().trim().to_string();
        let out_entry = output_entry_for_run.text().trim().to_string();
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_for_run,
                &format!(
                    "[GXFSelect] Error: input GXF file not found: {}",
                    if in_path.is_empty() {
                        "(not set)"
                    } else {
                        &in_path
                    }
                ),
            );
            return;
        }

        let buffer = id_textview_for_run.buffer();
        let pasted = buffer.text(&buffer.start_iter(), &buffer.end_iter(), true);
        let (id_text, id_source) = if !pasted.trim().is_empty() {
            (pasted.to_string(), "paste".to_string())
        } else {
            let id_path = id_entry_for_run.text().trim().to_string();
            if id_path.is_empty() || !Path::new(&id_path).is_file() {
                append_log(
                    &log_for_run,
                    &format!(
                        "[GXFSelect] Error: ID list neither pasted nor found: {}",
                        if id_path.is_empty() {
                            "(not set)"
                        } else {
                            &id_path
                        }
                    ),
                );
                return;
            }
            match read_gxf_text(Path::new(&id_path)) {
                Ok(text) => (text, id_path),
                Err(error) => {
                    append_log(&log_for_run, &format!("[GXFSelect] Error: {error}"));
                    return;
                }
            }
        };

        let out_path = resolve_output_path(&in_path, &out_entry);
        append_log(
            &log_for_run,
            &format!("[GXFSelect] Starting: {in_path} -> {out_path}"),
        );
        append_log(
            &log_for_run,
            &format!("[GXFSelect] ID list: {id_source}"),
        );

        let input_for_worker = PathBuf::from(&in_path);
        let output_for_worker = PathBuf::from(&out_path);
        let ids_for_worker = id_text.clone();
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        let input_for_done = in_path;
        let output_for_done = out_path;
        state.run(
            move || {
                select_gxf(
                    &input_for_worker,
                    &output_for_worker,
                    &ids_for_worker,
                )
            },
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(
                        &log_for_done,
                        &format!(
                            "[GXFSelect] Finished: {} record(s) kept from a {}-ID list ({}).",
                            stats.records,
                            stats.ids,
                            stats.gxf_type.name()
                        ),
                    );
                    append_log(
                        &log_for_done,
                        &format!("[GXFSelect] Output: {output_for_done}"),
                    );
                    set_result(
                        &result_for_done,
                        &format!(
                            "# GXF Select\nInput: {input_for_done}\nOutput: {output_for_done}\nFormat: {}\nID list entries: {}\nRecords kept: {}\n",
                            stats.gxf_type.name(),
                            stats.ids,
                            stats.records
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("[GXFSelect] Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# GXF Select\n\nError:\n{error}\n"),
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
            "gntools-rs-gxf-select-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    fn strings(values: &[&str]) -> HashSet<String> {
        values.iter().map(|value| (*value).to_string()).collect()
    }

    #[test]
    fn id_list_parsing_matches_python() {
        assert_eq!(parse_id_list("g1\nt1\n"), strings(&["g1", "t1"]));
        assert_eq!(parse_id_list("g1\r\nt1\r\n"), strings(&["g1", "t1"]));
        assert_eq!(parse_id_list("g1\n\nt1\n"), strings(&["g1", "t1"]));
        assert_eq!(parse_id_list("g1\n \nt1\n"), strings(&["g1", " ", "t1"]));
        assert_eq!(parse_id_list("g1\ng1\n"), strings(&["g1"]));
    }

    #[test]
    fn selection_outputs_and_counts_match_python() {
        let root = temp_path("run");
        std::fs::create_dir_all(&root).unwrap();
        let gff3 = root.join("input.gff3");
        let gff3_output = root.join("output.gff3");
        std::fs::write(
            &gff3,
            "# comment\nchr1\tsrc\tgene\t100\t200\t.\t+\t.\tID=g1;Name=Gene1\nchr1\tsrc\tmRNA\t100\t200\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t150\t200\t.\t+\t.\tID=e1;Parent=t1\nchr2\tsrc\tregion\t1\t10\t.\t-\t.\tName=RegionOnly\n",
        )
        .unwrap();
        let stats = select_gxf(&gff3, &gff3_output, "g1\n").unwrap();
        assert_eq!(
            std::fs::read_to_string(&gff3_output).unwrap(),
            "##gff-version 3\nchr1\tsrc\tgene\t100\t200\t.\t+\t.\tID=g1;Name=Gene1\nchr1\tsrc\tmRNA\t100\t200\t.\t+\t.\tID=t1;Parent=g1\n"
        );
        assert_eq!(stats.gxf_type, GxfType::Gff3);
        assert_eq!(stats.records, 2);
        assert_eq!(stats.ids, 1);

        let stats = select_gxf(&gff3, &gff3_output, "\n").unwrap();
        assert_eq!(
            std::fs::read_to_string(&gff3_output).unwrap(),
            "##gff-version 3\n"
        );
        assert_eq!(stats.records, 0);
        assert_eq!(stats.ids, 0);

        let stats = select_gxf(&gff3, &gff3_output, "g1 \n").unwrap();
        assert_eq!(
            std::fs::read_to_string(&gff3_output).unwrap(),
            "##gff-version 3\n"
        );
        assert_eq!(stats.records, 0);
        assert_eq!(stats.ids, 1);

        let gtf = root.join("input.gtf");
        let gtf_output = root.join("output.gtf");
        std::fs::write(
            &gtf,
            "# comment\nchr1\tsrc\tgene\t1\t2\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tsrc\texon\t1\t2\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr2\tsrc\tregion\t3\t4\t.\t-\t.\tgene_id \"g2\"; transcript_id \"t2\";\n",
        )
        .unwrap();
        let stats = select_gxf(&gtf, &gtf_output, "t1\n").unwrap();
        assert_eq!(
            std::fs::read_to_string(&gtf_output).unwrap(),
            "chr1\tsrc\tgene\t1\t2\t.\t+\t.\tgene_id g1;transcript_id t1\nchr1\tsrc\texon\t1\t2\t.\t+\t.\tgene_id g1;transcript_id t1\n"
        );
        assert_eq!(stats.gxf_type, GxfType::Gtf);
        assert_eq!(stats.records, 2);
        assert_eq!(stats.ids, 1);

        let stats = select_gxf(&gtf, &gtf_output, "g2\n").unwrap();
        assert_eq!(
            std::fs::read_to_string(&gtf_output).unwrap(),
            "chr2\tsrc\tregion\t3\t4\t.\t-\t.\tgene_id g2;transcript_id t2\n"
        );
        assert_eq!(stats.records, 1);

        let undetected = root.join("undetected.gff3");
        std::fs::write(&undetected, "chr1\tsrc\tgene\t1\t2\t.\t+\t.\n").unwrap();
        assert_eq!(
            select_gxf(&undetected, &gff3_output, "a\n").unwrap_err(),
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
            "/tmp/in/sample.selected.gxf"
        );
        assert_eq!(
            resolve_output_path("sample.gff3", ""),
            "./sample.selected.gxf"
        );
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", &directory),
            root.join("sample.selected.gxf").to_string_lossy()
        );
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", "/tmp/explicit.gxf"),
            "/tmp/explicit.gxf"
        );
        let _ = std::fs::remove_dir_all(root);
    }
}
