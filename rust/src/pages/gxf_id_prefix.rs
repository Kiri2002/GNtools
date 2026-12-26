use std::path::{Path, PathBuf};

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::gxf_io::{GxfType, detect_gxf_type, parse_gxf_records, read_gxf_text, write_records};
use super::table_cast::python_repr;

#[derive(Debug)]
struct PrefixStats {
    gxf_type: GxfType,
    records: usize,
    keys: Vec<String>,
}

fn prefix_gxf(input_path: &Path, output_path: &Path, prefix: &str) -> Result<PrefixStats, String> {
    let text = read_gxf_text(input_path)?;
    let Some(gxf_type) = detect_gxf_type(&text) else {
        return Err("Cannot decide whether the input file is GFF3 or GTF format.".to_string());
    };
    let mut records = parse_gxf_records(&text, gxf_type)?;
    let keys: &[&str] = match gxf_type {
        GxfType::Gff3 => &["ID", "Parent"],
        GxfType::Gtf => &["gene_id", "transcript_id"],
    };
    for record in &mut records {
        record.chr = format!("{prefix}{}", record.chr);
        for (key, values) in &mut record.attributes {
            if keys.contains(&key.as_str()) {
                for value in values {
                    *value = format!("{prefix}{value}");
                }
            }
        }
    }
    write_records(output_path, &records, gxf_type, false, true)?;
    Ok(PrefixStats {
        gxf_type,
        records: records.len(),
        keys: keys.iter().map(|key| (*key).to_string()).collect(),
    })
}

fn input_stem(input: &str) -> String {
    Path::new(input)
        .file_stem()
        .map(|stem| stem.to_string_lossy().into_owned())
        .unwrap_or_default()
}

fn resolve_output_path(input: &str, output: &str) -> String {
    if !output.is_empty() {
        if Path::new(output).is_dir() {
            return Path::new(output)
                .join(format!("{}.prefixed.gxf", input_stem(input)))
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
    parent
        .join(format!("{}.prefixed.gxf", input_stem(input)))
        .to_string_lossy()
        .into_owned()
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GXF ID Prefix page is missing widget #{name}"))
}

#[derive(Clone, Copy)]
enum ChooserMode {
    OpenFile,
    SaveFile,
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_gxf_entry")?;
    let input_browse_btn = widget::<gtk::Button>(builder, "input_gxf_btn")?;
    let prefix_entry = widget::<gtk::Entry>(builder, "prefix_entry")?;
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
        &output_browse_btn,
        &output_entry,
        window,
        ChooserMode::SaveFile,
        "Save Output GXF File",
    );
    attach_input_drop(&input_entry);
    attach_output_drop(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    let input_entry_for_run = input_entry.clone();
    let prefix_entry_for_run = prefix_entry.clone();
    let output_entry_for_run = output_entry.clone();
    let log_for_run = log_textview.clone();
    let result_for_run = result_textview.clone();
    run_button.connect_clicked(move |_| {
        let in_path = input_entry_for_run.text().trim().to_string();
        let prefix = prefix_entry_for_run.text().trim().to_string();
        let out_entry = output_entry_for_run.text().trim().to_string();
        if in_path.is_empty() || !Path::new(&in_path).is_file() {
            append_log(
                &log_for_run,
                &format!(
                    "[GXFIDPrefix] Error: input GXF file not found: {}",
                    if in_path.is_empty() {
                        "(not set)"
                    } else {
                        &in_path
                    }
                ),
            );
            return;
        }
        if prefix.is_empty() {
            append_log(&log_for_run, "[GXFIDPrefix] Error: the prefix is empty.");
            return;
        }
        let out_path = resolve_output_path(&in_path, &out_entry);
        append_log(
            &log_for_run,
            &format!("[GXFIDPrefix] Starting: {in_path} -> {out_path}"),
        );
        append_log(
            &log_for_run,
            &format!("[GXFIDPrefix] Prefix: {}", python_repr(&prefix)),
        );

        let input_for_worker = PathBuf::from(&in_path);
        let output_for_worker = PathBuf::from(&out_path);
        let prefix_for_worker = prefix.clone();
        let log_for_done = log_for_run.clone();
        let result_for_done = result_for_run.clone();
        let input_for_done = in_path;
        let output_for_done = out_path;
        let prefix_for_done = prefix;
        state.run(
            move || {
                prefix_gxf(
                    &input_for_worker,
                    &output_for_worker,
                    &prefix_for_worker,
                )
            },
            move |outcome| match outcome {
                Ok(stats) => {
                    let keys = stats.keys.join(", ");
                    append_log(
                        &log_for_done,
                        &format!(
                            "[GXFIDPrefix] Finished: {} record(s), format {}, keys {keys}.",
                            stats.records,
                            stats.gxf_type.name()
                        ),
                    );
                    append_log(
                        &log_for_done,
                        &format!("[GXFIDPrefix] Output: {output_for_done}"),
                    );
                    set_result(
                        &result_for_done,
                        &format!(
                            "# GXF ID Prefix\nInput: {input_for_done}\nOutput: {output_for_done}\nFormat: {}\nRecords: {}\nPrefix: {prefix_for_done}\nPrefixed attributes: {keys}\n",
                            stats.gxf_type.name(),
                            stats.records
                        ),
                    );
                }
                Err(error) => {
                    append_log(
                        &log_for_done,
                        &format!("[GXFIDPrefix] Error: {error}"),
                    );
                    set_result(
                        &result_for_done,
                        &format!("# GXF ID Prefix\n\nError:\n{error}\n"),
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
            "gntools-rs-gxf-id-prefix-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    #[test]
    fn prefix_gxf_outputs_match_python() {
        let root = temp_path("run");
        std::fs::create_dir_all(&root).unwrap();
        let gff3 = root.join("input.gff3");
        let gff3_output = root.join("output.gff3");
        std::fs::write(
            &gff3,
            "##gff-version 3\n# comment\nchr1\tsrc\tgene\t100\t200\t.\t+\t.\tID=g1;Name=Gene1\nchr1\tsrc\tmRNA\t100\t200\t.\t+\t.\tID=t1;Parent=g1\nchr1\tsrc\texon\t200\t150\t.\t+\t.\tID=e1;Parent=t1;Note=a,b\nchr2\tsrc\tregion\t1\t10\t.\t-\t.\tName=RegionOnly\nchr3\tsrc\tregion\t3\t4\t.\t-\t.\n",
        )
        .unwrap();
        let stats = prefix_gxf(&gff3, &gff3_output, "Sp_").unwrap();
        assert_eq!(
            std::fs::read_to_string(&gff3_output).unwrap(),
            "Sp_chr1\tsrc\tgene\t100\t200\t.\t+\t.\tID=Sp_g1;Name=Gene1\nSp_chr1\tsrc\tmRNA\t100\t200\t.\t+\t.\tID=Sp_t1;Parent=Sp_g1\nSp_chr1\tsrc\texon\t150\t200\t.\t+\t.\tID=Sp_e1;Parent=Sp_t1;Note=a,b\nSp_chr2\tsrc\tregion\t1\t10\t.\t-\t.\tName=RegionOnly\nSp_chr3\tsrc\tregion\t3\t4\t.\t-\t.\t\n"
        );
        assert_eq!(stats.gxf_type, GxfType::Gff3);
        assert_eq!(stats.records, 5);
        assert_eq!(stats.keys, vec!["ID", "Parent"]);

        let gtf = root.join("input.gtf");
        let gtf_output = root.join("output.gtf");
        std::fs::write(
            &gtf,
            "##gtf-version 2\n# comment\nchr1\tsrc\tgene\t100\t200\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\"; extra \"a;b\";\nchr1\tsrc\ttranscript\t100\t200\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr1\tsrc\texon\t100\t150\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\nchr2\tsrc\tregion\t1\t10\t.\t-\t.\n",
        )
        .unwrap();
        let stats = prefix_gxf(&gtf, &gtf_output, "Sp_").unwrap();
        assert_eq!(
            std::fs::read_to_string(&gtf_output).unwrap(),
            "Sp_chr1\tsrc\tgene\t100\t200\t.\t+\t.\tgene_id \"Sp_g1\";transcript_id \"Sp_t1\";extra \"a;b\"\nSp_chr1\tsrc\ttranscript\t100\t200\t.\t+\t.\tgene_id \"Sp_g1\";transcript_id \"Sp_t1\"\nSp_chr1\tsrc\texon\t100\t150\t.\t+\t.\tgene_id \"Sp_g1\";transcript_id \"Sp_t1\"\nSp_chr2\tsrc\tregion\t1\t10\t.\t-\t.\t\n"
        );
        assert_eq!(stats.gxf_type, GxfType::Gtf);
        assert_eq!(stats.records, 4);
        assert_eq!(stats.keys, vec!["gene_id", "transcript_id"]);

        let undetected = root.join("undetected.gff3");
        std::fs::write(&undetected, "chr1\tsrc\tgene\t1\t2\t.\t+\t.\n").unwrap();
        assert_eq!(
            prefix_gxf(&undetected, &gff3_output, "P_").unwrap_err(),
            "Cannot decide whether the input file is GFF3 or GTF format."
        );

        assert_eq!(detect_gxf_type(""), None);
        assert_eq!(
            detect_gxf_type("chr1\tsrc\tgene\t1\t2\t.\t+\t.\tgene_id \"a=b\";\n"),
            Some(GxfType::Gff3)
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
            "/tmp/in/sample.prefixed.gxf"
        );
        assert_eq!(
            resolve_output_path("sample.gff3", ""),
            "./sample.prefixed.gxf"
        );
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", &directory),
            root.join("sample.prefixed.gxf").to_string_lossy()
        );
        assert_eq!(
            resolve_output_path("/tmp/in/sample.gff3", "/tmp/explicit.gxf"),
            "/tmp/explicit.gxf"
        );
        let _ = std::fs::remove_dir_all(root);
    }
}
