use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::expression_plot::read_matrix;
use super::heatmap::{LayoutStrip, render_layout_heatmap_png};

const PREFIX: &str = "[LayoutHeatMap]";

#[derive(Debug, Clone)]
pub(crate) struct LayoutHeatMapStats {
    pub out_path: String,
    pub genes: usize,
    pub samples: usize,
    pub strips: usize,
}

fn read_layout(path: &Path) -> Result<Vec<Vec<String>>, String> {
    if !path.is_file() {
        return Err(format!("Sample layout not found: {}", path.display()));
    }
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let raw = String::from_utf8_lossy(&bytes);
    let normalized = raw.replace("\r\n", "\n").replace('\r', "\n");
    let mut rows = Vec::new();
    for line in normalized.split('\n') {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        rows.push(
            line.split('\t')
                .map(|cell| cell.trim().to_string())
                .collect(),
        );
    }
    if rows.is_empty() {
        return Err("The sample layout is empty.".to_string());
    }
    Ok(rows)
}

fn read_renaming(path: Option<&Path>) -> Result<HashMap<String, String>, String> {
    let mut mapping = HashMap::new();
    let Some(path) = path else {
        return Ok(mapping);
    };
    if !path.is_file() {
        return Err(format!("Renaming map not found: {}", path.display()));
    }
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let raw = String::from_utf8_lossy(&bytes);
    let normalized = raw.replace("\r\n", "\n").replace('\r', "\n");
    for line in normalized.split('\n') {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() >= 2 {
            mapping.insert(columns[0].to_string(), columns[1].to_string());
        }
    }
    Ok(mapping)
}

pub(crate) fn layout_heatmap(
    matrix_path: &Path,
    layout_path: &Path,
    out_png: &Path,
    renaming_path: Option<&Path>,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<LayoutHeatMapStats, String> {
    if !matrix_path.is_file() {
        return Err(format!("Matrix not found: {}", matrix_path.display()));
    }
    let (columns, row_names, values) = read_matrix(matrix_path)?;
    let mut column_index = HashMap::new();
    for (index, name) in columns.iter().enumerate() {
        column_index.insert(name.as_str(), index);
    }
    let layout = read_layout(layout_path)?;
    let renaming = read_renaming(renaming_path)?;
    let mut strips = Vec::with_capacity(layout.len());
    let mut used = 0usize;
    for layout_row in layout {
        let mut indices = Vec::with_capacity(layout_row.len());
        let mut labels = Vec::with_capacity(layout_row.len());
        for name in layout_row {
            if name.is_empty() {
                indices.push(None);
                labels.push(String::new());
                continue;
            }
            if let Some(index) = column_index.get(name.as_str()) {
                indices.push(Some(*index));
                labels.push(renaming.get(&name).cloned().unwrap_or_else(|| name.clone()));
                used += 1;
            } else {
                log(&format!("{PREFIX} Sample not in matrix: {name}"));
                indices.push(None);
                labels.push(name);
            }
        }
        strips.push(LayoutStrip { indices, labels });
    }
    if used == 0 {
        return Err("None of the layout samples occur in the expression matrix.".to_string());
    }
    render_layout_heatmap_png(&row_names, &values, &strips, out_png, title)?;
    let stats = LayoutHeatMapStats {
        out_path: out_png.to_string_lossy().into_owned(),
        genes: row_names.len(),
        samples: used,
        strips: strips.len(),
    };
    log(&format!(
        "{PREFIX} {} sample(s), {} layout row(s)",
        stats.samples, stats.strips
    ));
    log(&format!("{PREFIX} Wrote {}", stats.out_path));
    Ok(stats)
}

fn resolve_output_path(matrix: &Path, output: &str) -> PathBuf {
    let output = output.trim();
    let mut path = if output.is_empty() || Path::new(output).is_dir() {
        let directory = if output.is_empty() {
            matrix
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .unwrap_or_else(|| Path::new("."))
        } else {
            Path::new(output)
        };
        directory.join("LayoutHeatMap.png")
    } else {
        PathBuf::from(output)
    };
    if !path
        .to_string_lossy()
        .to_ascii_lowercase()
        .ends_with(".png")
    {
        let mut value = path.into_os_string();
        value.push(".png");
        path = PathBuf::from(value);
    }
    path
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Layout Heatmap page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_button = widget::<gtk::Button>(builder, "input_btn")?;
    let layout_entry = widget::<gtk::Entry>(builder, "layout_entry")?;
    let layout_button = widget::<gtk::Button>(builder, "layout_btn")?;
    let renaming_entry = widget::<gtk::Entry>(builder, "renaming_entry")?;
    let renaming_button = widget::<gtk::Button>(builder, "renaming_btn")?;
    let title_entry = widget::<gtk::Entry>(builder, "title_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    bind_file_chooser(
        &input_button,
        &input_entry,
        window,
        false,
        "Select Expression Matrix",
    );
    bind_file_chooser(
        &layout_button,
        &layout_entry,
        window,
        false,
        "Select Sample Layout",
    );
    bind_file_chooser(
        &renaming_button,
        &renaming_entry,
        window,
        false,
        "Select Renaming Map",
    );
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        true,
        "Save Layout HeatMap PNG",
    );
    add_drop_target(&input_entry);
    add_drop_target(&layout_entry);
    add_drop_target(&renaming_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let matrix_text = input_entry.text().trim().to_string();
        if matrix_text.is_empty() || !Path::new(&matrix_text).is_file() {
            append_log(&log_view, &format!("{PREFIX} Error: select a matrix."));
            return;
        }
        let layout_text = layout_entry.text().trim().to_string();
        if layout_text.is_empty() || !Path::new(&layout_text).is_file() {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: select a sample layout file."),
            );
            return;
        }
        let renaming_text = renaming_entry.text().trim().to_string();
        let renaming_path = if renaming_text.is_empty() {
            None
        } else {
            if !Path::new(&renaming_text).is_file() {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Error: renaming map not found."),
                );
                return;
            }
            Some(PathBuf::from(&renaming_text))
        };
        let matrix_path = PathBuf::from(&matrix_text);
        let layout_path = PathBuf::from(&layout_text);
        let output_path = resolve_output_path(&matrix_path, &output_entry.text());
        let title = title_entry.text().trim().to_string();
        append_log(&log_view, &format!("{PREFIX} Drawing {matrix_text} ..."));

        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                layout_heatmap(
                    &matrix_path,
                    &layout_path,
                    &output_path,
                    renaming_path.as_deref(),
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_for_done,
                        &format!(
                            "# Layout HeatMap\nGenes: {}\nSamples: {}\nLayout rows: {}\nOutput: {}\n",
                            stats.genes, stats.samples, stats.strips, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# Layout HeatMap\n\nError:\n{error}\n"),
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
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-layout-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn png_dimensions(path: &Path) -> (u32, u32) {
        let bytes = fs::read(path).unwrap();
        assert!(bytes.starts_with(&[0x89, b'P', b'N', b'G', 0x0d, 0x0a, 0x1a, 0x0a]));
        (
            u32::from_be_bytes(bytes[16..20].try_into().unwrap()),
            u32::from_be_bytes(bytes[20..24].try_into().unwrap()),
        )
    }

    fn fixture(work: &Path) -> PathBuf {
        let path = work.join("matrix.tsv");
        fs::write(
            &path,
            "gene\tS1\tS2\tS3\tS4\nG1\t1\t2\t3\t4\nG2\t4\t3\t2\t1\nG3\t2\t2\t2\t2\nG4\t5\t1\t4\t2\nG5\t3\t5\t2\t4\n",
        )
        .unwrap();
        path
    }

    #[test]
    fn layout_and_renaming_files_match_python() {
        let work = temp_dir("parse");
        let layout = work.join("layout.txt");
        fs::write(&layout, "# comment\n\n S1 \t S2 \nS3\t\tS4\n#S5\tS6\n").unwrap();
        assert_eq!(
            read_layout(&layout).unwrap(),
            vec![
                vec!["S1".to_string(), "S2".to_string()],
                vec!["S3".to_string(), String::new(), "S4".to_string()],
            ]
        );
        fs::write(&layout, "# only a comment\n\n").unwrap();
        assert_eq!(
            read_layout(&layout).unwrap_err(),
            "The sample layout is empty."
        );
        let missing = work.join("missing.txt");
        assert!(
            read_layout(&missing)
                .unwrap_err()
                .starts_with("Sample layout not found: ")
        );

        let renaming = work.join("rename.txt");
        fs::write(
            &renaming,
            "# comment\n\nS1\tSample 1\textra\nS2\t Sample 2 \nmalformed\n S3 \tSample 3\n",
        )
        .unwrap();
        let mapping = read_renaming(Some(&renaming)).unwrap();
        assert_eq!(mapping.get("S1").map(String::as_str), Some("Sample 1"));
        assert_eq!(mapping.get("S2").map(String::as_str), Some(" Sample 2 "));
        assert_eq!(mapping.get(" S3 ").map(String::as_str), Some("Sample 3"));
        assert!(read_renaming(None).unwrap().is_empty());
        assert!(
            read_renaming(Some(&work.join("missing-rename.txt")))
                .unwrap_err()
                .starts_with("Renaming map not found: ")
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn validation_and_output_paths_match_python() {
        let work = temp_dir("validate");
        let matrix = fixture(&work);
        let layout = work.join("layout.txt");
        fs::write(&layout, "S1\tS2\n").unwrap();
        let output = work.join("out.png");
        assert!(
            layout_heatmap(
                &work.join("missing.tsv"),
                &layout,
                &output,
                None,
                "Layout HeatMap",
                &mut |_| {},
            )
            .unwrap_err()
            .starts_with("Matrix not found: ")
        );
        let missing_layout = work.join("missing-layout.txt");
        assert_eq!(
            layout_heatmap(
                &matrix,
                &missing_layout,
                &output,
                None,
                "Layout HeatMap",
                &mut |_| {},
            )
            .unwrap_err(),
            format!("Sample layout not found: {}", missing_layout.display())
        );
        let missing_renaming = work.join("missing-rename.txt");
        assert_eq!(
            layout_heatmap(
                &matrix,
                &layout,
                &output,
                Some(&missing_renaming),
                "Layout HeatMap",
                &mut |_| {},
            )
            .unwrap_err(),
            format!("Renaming map not found: {}", missing_renaming.display())
        );
        let no_samples = work.join("no-samples.txt");
        fs::write(&no_samples, "NOPE\n").unwrap();
        assert_eq!(
            layout_heatmap(
                &matrix,
                &no_samples,
                &output,
                None,
                "Layout HeatMap",
                &mut |_| {},
            )
            .unwrap_err(),
            "None of the layout samples occur in the expression matrix."
        );
        assert_eq!(
            resolve_output_path(&matrix, ""),
            work.join("LayoutHeatMap.png")
        );
        assert_eq!(
            resolve_output_path(&matrix, &work.to_string_lossy()),
            work.join("LayoutHeatMap.png")
        );
        assert_eq!(
            resolve_output_path(&matrix, &work.join("custom").to_string_lossy()),
            work.join("custom.png")
        );
        assert_eq!(
            resolve_output_path(&matrix, &work.join("custom.PNG").to_string_lossy()),
            work.join("custom.PNG")
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn layout_heatmap_logs_missing_names_and_writes_png() {
        let work = temp_dir("plot");
        let matrix = fixture(&work);
        let layout = work.join("layout.txt");
        fs::write(&layout, "S1\tS2\nS3\t\tS4\nS2\tNOPE\tS1\n").unwrap();
        let renaming = work.join("rename.txt");
        fs::write(&renaming, "S1\tLeaf\nS2\tStem\nS3\tRoot\nS4\tFlower\n").unwrap();
        let output = work.join("plot.png");
        let mut logs = Vec::new();
        let stats = layout_heatmap(
            &matrix,
            &layout,
            &output,
            Some(&renaming),
            "Layout Plot",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.genes, 5);
        assert_eq!(stats.samples, 6);
        assert_eq!(stats.strips, 3);
        assert_eq!(stats.out_path, output.to_string_lossy());
        assert_eq!(
            logs,
            vec![
                format!("{PREFIX} Sample not in matrix: NOPE"),
                format!("{PREFIX} 6 sample(s), 3 layout row(s)"),
                format!("{PREFIX} Wrote {}", output.display()),
            ]
        );
        assert_eq!(png_dimensions(&output), (576, 551));
        let _ = fs::remove_dir_all(work);
    }
}
