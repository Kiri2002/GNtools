use std::collections::HashSet;
use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::efp_common::{draw_text_centered_left, load_tga_rgb};
use super::python_stem::python_dirname;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[TGA]";

#[derive(Debug, Clone)]
pub(crate) struct TgaInfoStats {
    pub(crate) tab_path: String,
    pub(crate) png_path: String,
    pub(crate) colors: usize,
}

pub(crate) fn read_tga_colors(path: &Path) -> Result<Vec<[u8; 3]>, String> {
    let image = load_tga_rgb(path)?;
    let mut seen = HashSet::new();
    let mut colors = Vec::new();
    for x in 0..image.width {
        for y in 0..image.height {
            let pixel = image.pixel(x, y);
            if seen.insert(pixel) {
                colors.push(pixel);
            }
        }
    }
    Ok(colors)
}

pub(crate) fn write_color_table(colors: &[[u8; 3]], path: &Path) -> Result<(), String> {
    let mut text = String::from("#Sample\tColorCode\n");
    for [red, green, blue] in colors {
        text.push_str(&format!("\t{red},{green},{blue}\n"));
    }
    fs::write(path, text).map_err(|error| error.to_string())
}

pub(crate) fn render_color_preview(colors: &[[u8; 3]], path: &Path) -> Result<(), String> {
    let rows = colors.len().max(1);
    let figure_height = 1.5_f64.max(0.45 * rows as f64 + 1.0);
    let width = (4.0 * DPI).round() as i32;
    let height = (figure_height * DPI).round() as i32;
    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = gtk::cairo::Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let plot_left = 30.0;
    let plot_right = f64::from(width) - 30.0;
    let plot_top = 20.0;
    let plot_bottom = f64::from(height) - 20.0;
    let plot_width = plot_right - plot_left;
    let plot_height = plot_bottom - plot_top;
    let row_height = plot_height / rows as f64;
    let swatch_width = plot_width / 3.0;
    let label_x = plot_left + 1.15 * plot_width / 3.0;
    let label_size = 8.0 * PT_TO_PX;

    for (index, [red, green, blue]) in colors.iter().enumerate() {
        let top = plot_top + index as f64 * row_height + 0.1 * row_height;
        let rect_height = 0.9 * row_height;
        context.rectangle(plot_left, top, swatch_width, rect_height);
        context.set_source_rgb(
            f64::from(*red) / 255.0,
            f64::from(*green) / 255.0,
            f64::from(*blue) / 255.0,
        );
        let _ = context.fill_preserve();
        context.set_source_rgb(0.0, 0.0, 0.0);
        context.set_line_width(0.6 * PT_TO_PX);
        let _ = context.stroke();
        draw_text_centered_left(
            &context,
            &format!("{red},{green},{blue}"),
            label_x,
            top + rect_height / 2.0,
            label_size,
            (0.0, 0.0, 0.0),
        );
    }

    drop(context);
    surface.flush();
    let mut file = File::create(path).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())
}

pub(crate) fn resolve_output_path(input: &Path, value: &str, default_name: &str) -> PathBuf {
    let value = value.trim();
    if value.is_empty() || Path::new(value).is_dir() {
        let directory = if value.is_empty() {
            let directory = python_dirname(&input.to_string_lossy());
            if directory.is_empty() {
                ".".to_string()
            } else {
                directory
            }
        } else {
            value.to_string()
        };
        Path::new(&directory).join(default_name)
    } else {
        PathBuf::from(value)
    }
}

pub(crate) fn prepare_tga_info(
    tga_path: &Path,
    tab_path: &Path,
    png_path: Option<&Path>,
    log: &mut dyn FnMut(&str),
) -> Result<TgaInfoStats, String> {
    let colors = read_tga_colors(tga_path)?;
    write_color_table(&colors, tab_path)?;
    log(&format!("{PREFIX} {} unique colour(s)", colors.len()));
    log(&format!("{PREFIX} Wrote {}", tab_path.display()));
    if let Some(png_path) = png_path {
        render_color_preview(&colors, png_path)?;
        log(&format!("{PREFIX} Wrote {}", png_path.display()));
    }
    Ok(TgaInfoStats {
        tab_path: tab_path.to_string_lossy().into_owned(),
        png_path: png_path
            .map(|path| path.to_string_lossy().into_owned())
            .unwrap_or_default(),
        colors: colors.len(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Prepare TGA Info. Files page is missing widget #{name}"))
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

fn bind_drop_target(entry: &gtk::Entry) {
    let target_entry = entry.clone();
    crate::file_drop::attach_file_drop_target(entry, move |files| {
        let Some(path) = files.into_iter().next().and_then(|file| file.path()) else {
            return false;
        };
        target_entry.set_text(&path.to_string_lossy());
        true
    });
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_btn = widget::<gtk::Button>(builder, "input_btn")?;
    let tab_entry = widget::<gtk::Entry>(builder, "tab_entry")?;
    let tab_btn = widget::<gtk::Button>(builder, "tab_btn")?;
    let png_entry = widget::<gtk::Entry>(builder, "png_entry")?;
    let png_btn = widget::<gtk::Button>(builder, "png_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &input_btn,
        &input_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select TGA Image",
    );
    super::file_chooser::bind_entry_chooser(
        &tab_btn,
        &tab_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Colour Table",
    );
    super::file_chooser::bind_entry_chooser(
        &png_btn,
        &png_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Colour Preview",
    );
    for entry in [&input_entry, &tab_entry, &png_entry] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let tga = input_entry.text().trim().to_string();
        if tga.is_empty() || !Path::new(&tga).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the TGA image."),
            );
            return;
        }
        let tab_path = resolve_output_path(Path::new(&tga), &tab_entry.text(), "ColorCode.tab.xls");
        let png_path = resolve_output_path(Path::new(&tga), &png_entry.text(), "ColorCode.png");
        append_log(&log_textview, &format!("{PREFIX} Reading colours ..."));
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                prepare_tga_info(Path::new(&tga), &tab_path, Some(&png_path), &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Prepare TGA Info. Files\nColours: {}\nTable: {}\nPreview: {}\n",
                            stats.colors, stats.tab_path, stats.png_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Prepare TGA Info. Files\n\nError:\n{error}\n"),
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
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-tga-{}-{}-{}",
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

    #[test]
    fn reads_unique_colors_and_writes_table_and_preview() {
        let work = temp_dir("read");
        let tga = work.join("sample.tga");
        super::super::efp_common::write_test_tga(
            &tga,
            2,
            2,
            &[[255, 0, 0], [0, 255, 0], [0, 0, 255], [255, 0, 0]],
        );
        let tab = work.join("colors.tab");
        let png = work.join("colors.png");
        let mut logs = Vec::new();
        let stats = prepare_tga_info(&tga, &tab, Some(&png), &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.colors, 3);
        assert_eq!(stats.tab_path, tab.to_string_lossy());
        assert_eq!(stats.png_path, png.to_string_lossy());
        assert_eq!(
            fs::read_to_string(&tab).unwrap(),
            "#Sample\tColorCode\n\t255,0,0\n\t0,0,255\n\t0,255,0\n"
        );
        assert_eq!(
            logs,
            vec![
                "[TGA] 3 unique colour(s)".to_string(),
                format!("[TGA] Wrote {}", tab.display()),
                format!("[TGA] Wrote {}", png.display()),
            ]
        );
        assert_eq!(png_dimensions(&png), (600, 353));

        let error = read_tga_colors(&work.join("missing.tga")).unwrap_err();
        assert_eq!(
            error,
            format!(
                "TGA image not found: {}",
                work.join("missing.tga").display()
            )
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn output_paths_match_python_rules() {
        let work = temp_dir("output");
        let tga = work.join("sample.tga");
        assert_eq!(
            resolve_output_path(&tga, "", "ColorCode.tab.xls"),
            work.join("ColorCode.tab.xls")
        );
        assert_eq!(
            resolve_output_path(&tga, &work.to_string_lossy(), "ColorCode.png"),
            work.join("ColorCode.png")
        );
        assert_eq!(
            resolve_output_path(
                &tga,
                &work.join("custom.xls").to_string_lossy(),
                "ColorCode.tab.xls"
            ),
            work.join("custom.xls")
        );
        let _ = fs::remove_dir_all(work);
    }
}
