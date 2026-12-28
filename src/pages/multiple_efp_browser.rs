use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Extend, Format, ImageSurface, SurfacePattern};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::efp_common::{
    draw_text_baseline_centered, format_general, legend_gradient, legend_range, load_tga_rgb,
    paint_gene, parse_legend_bounds, parse_rgb, read_color_code, read_expression, write_rgb_png,
};
use super::python_stem::python_dirname;
use super::table_cast::py_splitlines;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[MultiEFP]";
const DEFAULT_LOW: &str = "#2c58af";
const DEFAULT_MID: &str = "#f0eaae";
const DEFAULT_HIGH: &str = "#d22f2a";

#[derive(Debug, Clone)]
pub(crate) struct MultiEfpStats {
    pub(crate) out_dir: String,
    pub(crate) summary: String,
    pub(crate) count: usize,
}

struct PaintedImage {
    gene: String,
    path: PathBuf,
    min: f64,
    max: f64,
}

pub(crate) fn read_gene_list(text: &str) -> Vec<String> {
    py_splitlines(text)
        .into_iter()
        .map(str::trim)
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .map(str::to_string)
        .collect()
}

pub(crate) fn resolve_output_dir(tga: &Path, output: &str) -> PathBuf {
    let output = output.trim();
    if output.is_empty() {
        let directory = python_dirname(&tga.to_string_lossy());
        let directory = if directory.is_empty() {
            ".".to_string()
        } else {
            directory
        };
        Path::new(&directory).join("eFP_Images")
    } else {
        PathBuf::from(output)
    }
}

fn render_summary(
    images: &[PaintedImage],
    out_dir: &Path,
    low: [u8; 3],
    middle: [u8; 3],
    high: [u8; 3],
) -> Result<PathBuf, String> {
    if images.is_empty() {
        return Err("No images to summarize.".to_string());
    }
    let columns = images.len().clamp(1, 3);
    let rows = (images.len() + columns - 1) / columns;
    let width = (4.0 * columns as f64 * DPI).round() as i32;
    let height = (3.2 * rows as f64 * DPI).round() as i32;
    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = gtk::cairo::Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let width_f = f64::from(width);
    let height_f = f64::from(height);
    let grid_left = 0.03 * width_f;
    let grid_right = 0.97 * width_f;
    let grid_top = 0.14 * height_f;
    let grid_bottom = 0.84 * height_f;
    let grid_width = grid_right - grid_left;
    let grid_height = grid_bottom - grid_top;
    let wspace = 0.08;
    let hspace = 0.12;
    let axes_width = grid_width / (columns as f64 + (columns as f64 - 1.0) * wspace);
    let axes_height = grid_height / (rows as f64 + (rows as f64 - 1.0) * hspace);
    let gap_x = wspace * axes_width;
    let gap_y = hspace * axes_height;

    for (index, record) in images.iter().enumerate() {
        let row = index / columns;
        let column = index % columns;
        let cell_x = grid_left + column as f64 * (axes_width + gap_x);
        let cell_y = grid_top + row as f64 * (axes_height + gap_y);
        let mut image_file = File::open(&record.path).map_err(|error| error.to_string())?;
        let image_surface =
            ImageSurface::create_from_png(&mut image_file).map_err(|error| error.to_string())?;
        let source_width = f64::from(image_surface.width());
        let source_height = f64::from(image_surface.height());
        let scale = (axes_width / source_width).min(axes_height / source_height);
        let draw_width = source_width * scale;
        let draw_height = source_height * scale;
        let draw_x = cell_x + (axes_width - draw_width) / 2.0;
        let draw_y = cell_y + (axes_height - draw_height) / 2.0;
        let _ = context.save();
        context.translate(draw_x, draw_y);
        context.scale(scale, scale);
        context.rectangle(0.0, 0.0, source_width, source_height);
        context.clip();
        let pattern = SurfacePattern::create(&image_surface);
        pattern.set_extend(Extend::Pad);
        let _ = context.set_source(&pattern);
        let _ = context.paint();
        let _ = context.restore();
        draw_text_baseline_centered(
            &context,
            &format!(
                "{} ({}-{})",
                record.gene,
                format_general(record.min),
                format_general(record.max)
            ),
            draw_x + draw_width / 2.0,
            draw_y - 6.0 * PT_TO_PX,
            8.0 * PT_TO_PX,
            (0.0, 0.0, 0.0),
        );
    }

    let global_min = images
        .iter()
        .map(|image| image.min)
        .fold(images[0].min, f64::min);
    let global_max = images
        .iter()
        .map(|image| image.max)
        .fold(images[0].max, f64::max);
    let legend_x = 0.15 * width_f;
    let legend_width = 0.70 * width_f;
    let legend_top = 0.90 * height_f;
    let legend_height = 0.03 * height_f;
    let gradient = legend_gradient(global_min, global_max, low, middle, high);
    for (index, [red, green, blue]) in gradient.iter().enumerate() {
        let x0 = legend_x + legend_width * index as f64 / 256.0;
        let x1 = legend_x + legend_width * (index + 1) as f64 / 256.0;
        context.rectangle(x0, legend_top, x1 - x0, legend_height);
        context.set_source_rgb(
            f64::from(*red) / 255.0,
            f64::from(*green) / 255.0,
            f64::from(*blue) / 255.0,
        );
        let _ = context.fill();
    }
    context.set_source_rgb(0.0, 0.0, 0.0);
    context.set_line_width(0.8 * PT_TO_PX);
    context.rectangle(legend_x, legend_top, legend_width, legend_height);
    let _ = context.stroke();
    draw_text_baseline_centered(
        &context,
        &format!(
            "Painted range {} - {}",
            format_general(global_min),
            format_general(global_max)
        ),
        legend_x + legend_width / 2.0,
        legend_top - 6.0 * PT_TO_PX,
        8.0 * PT_TO_PX,
        (0.0, 0.0, 0.0),
    );

    drop(context);
    surface.flush();
    let summary = out_dir.join("Multiple_eFP_summary.png");
    let mut file = File::create(&summary).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())?;
    Ok(summary)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn multiple_efp_browser(
    tga_path: &Path,
    color_path: &Path,
    expression_path: &Path,
    out_dir: &Path,
    gene_text: &str,
    low_color: &str,
    middle_color: &str,
    high_color: &str,
    legend_min: Option<f64>,
    legend_max: Option<f64>,
    log: &mut dyn FnMut(&str),
) -> Result<MultiEfpStats, String> {
    let color2sample = read_color_code(color_path, log)?;
    let (genes, _samples) = read_expression(expression_path, log)?;
    let requested = read_gene_list(gene_text);
    let selected = if requested.is_empty() {
        genes.keys().to_vec()
    } else {
        let missing: Vec<String> = requested
            .iter()
            .filter(|gene| !genes.contains_key(*gene))
            .cloned()
            .collect();
        if !missing.is_empty() {
            log(&format!(
                "{PREFIX} Skipped unknown gene(s): {}",
                missing.join(", ")
            ));
        }
        let selected: Vec<String> = requested
            .iter()
            .filter(|gene| genes.contains_key(*gene))
            .cloned()
            .collect();
        if selected.is_empty() {
            return Err("None of the listed genes is in the matrix.".to_string());
        }
        selected
    };
    if !out_dir.is_dir() {
        fs::create_dir_all(out_dir).map_err(|error| error.to_string())?;
    }
    if !tga_path.is_file() {
        return Err(format!("TGA image not found: {}", tga_path.display()));
    }
    let original = load_tga_rgb(tga_path)?;
    let low = parse_rgb(low_color)?;
    let middle = parse_rgb(middle_color)?;
    let high = parse_rgb(high_color)?;

    let mut painted_images = Vec::new();
    for gene in selected {
        let Some(values) = genes.get(&gene) else {
            continue;
        };
        let (current_min, current_max) =
            legend_range(values, &color2sample, legend_min, legend_max);
        let mut image = original.clone();
        let (painted, _missing) = paint_gene(
            &mut image,
            &color2sample,
            values,
            current_min,
            current_max,
            low,
            middle,
            high,
        );
        let path = out_dir.join(format!("{gene}_eFP.png"));
        write_rgb_png(&image, &path)?;
        log(&format!(
            "{PREFIX} {gene}: {painted} pixel(s) -> {}",
            path.display()
        ));
        painted_images.push(PaintedImage {
            gene,
            path,
            min: current_min,
            max: current_max,
        });
    }
    let summary = render_summary(&painted_images, out_dir, low, middle, high)?;
    log(&format!("{PREFIX} {} image(s)", painted_images.len()));
    log(&format!("{PREFIX} Wrote {}", summary.display()));
    Ok(MultiEfpStats {
        out_dir: out_dir.to_string_lossy().into_owned(),
        summary: summary.to_string_lossy().into_owned(),
        count: painted_images.len(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Multiple eFP Browser page is missing widget #{name}"))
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

fn entry_or_default(entry: &gtk::Entry, default: &str) -> String {
    let value = entry.text().trim().to_string();
    if value.is_empty() {
        default.to_string()
    } else {
        value
    }
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let tga_entry = widget::<gtk::Entry>(builder, "tga_entry")?;
    let tga_btn = widget::<gtk::Button>(builder, "tga_btn")?;
    let color_entry = widget::<gtk::Entry>(builder, "color_entry")?;
    let color_btn = widget::<gtk::Button>(builder, "color_btn")?;
    let expression_entry = widget::<gtk::Entry>(builder, "expression_entry")?;
    let expression_btn = widget::<gtk::Button>(builder, "expression_btn")?;
    let genes_entry = widget::<gtk::TextView>(builder, "genes_entry")?;
    let low_entry = widget::<gtk::Entry>(builder, "low_entry")?;
    let mid_entry = widget::<gtk::Entry>(builder, "mid_entry")?;
    let high_entry = widget::<gtk::Entry>(builder, "high_entry")?;
    let min_entry = widget::<gtk::Entry>(builder, "min_entry")?;
    let max_entry = widget::<gtk::Entry>(builder, "max_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &tga_btn,
        &tga_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select TGA Image",
    );
    super::file_chooser::bind_entry_chooser(
        &color_btn,
        &color_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Sample Colour Table",
    );
    super::file_chooser::bind_entry_chooser(
        &expression_btn,
        &expression_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Expression Matrix",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Folder,
        "Select Output Folder",
    );
    for entry in [&tga_entry, &color_entry, &expression_entry, &output_entry] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let tga = tga_entry.text().trim().to_string();
        let color = color_entry.text().trim().to_string();
        let expression = expression_entry.text().trim().to_string();
        for (label, path) in [
            ("TGA image", tga.as_str()),
            ("sample colour table", color.as_str()),
            ("expression matrix", expression.as_str()),
        ] {
            if path.is_empty() || !Path::new(path).is_file() {
                append_log(
                    &log_textview,
                    &format!("{PREFIX} Error: select the {label}."),
                );
                return;
            }
        }
        let buffer = genes_entry.buffer();
        let genes_text = buffer
            .text(&buffer.start_iter(), &buffer.end_iter(), true)
            .to_string();
        let output = resolve_output_dir(Path::new(&tga), &output_entry.text());
        let Some((legend_min, legend_max)) =
            parse_legend_bounds(&min_entry.text(), &max_entry.text())
        else {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: legend bounds must be numbers."),
            );
            return;
        };
        let low = entry_or_default(&low_entry, DEFAULT_LOW);
        let middle = entry_or_default(&mid_entry, DEFAULT_MID);
        let high = entry_or_default(&high_entry, DEFAULT_HIGH);
        append_log(&log_textview, &format!("{PREFIX} Painting genes ..."));
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                multiple_efp_browser(
                    Path::new(&tga),
                    Path::new(&color),
                    Path::new(&expression),
                    &output,
                    &genes_text,
                    &low,
                    &middle,
                    &high,
                    legend_min,
                    legend_max,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<MultiEfpStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Multiple eFP Browser\nImages: {}\nFolder: {}\nSummary: {}\n",
                            stats.count, stats.out_dir, stats.summary
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Multiple eFP Browser\n\nError:\n{error}\n"),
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

    use super::super::efp_common::{RgbImage, load_rgb_image, write_test_tga};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-multi-efp-{}-{}-{}",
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

    fn assert_pixel_near(image: &RgbImage, x: usize, y: usize, expected: [u8; 3], tolerance: u8) {
        let actual = image.pixel(x, y);
        assert!(
            actual
                .iter()
                .zip(expected.iter())
                .all(|(left, right)| left.abs_diff(*right) <= tolerance),
            "pixel ({x}, {y}) was {actual:?}, expected {expected:?}"
        );
    }

    fn sample_inputs(work: &Path) -> (PathBuf, PathBuf, PathBuf) {
        let tga = work.join("samples.tga");
        write_test_tga(
            &tga,
            2,
            2,
            &[[255, 0, 0], [0, 255, 0], [0, 0, 255], [255, 0, 0]],
        );
        let colors = work.join("colors.tsv");
        fs::write(&colors, "SampleA\t#ff0000\nSampleB\t0,255,0\n").unwrap();
        let expression = work.join("expression.tsv");
        fs::write(
            &expression,
            "gene\tSampleA\tSampleB\nG1\t0\t10\nG2\t10\t0\n",
        )
        .unwrap();
        (tga, colors, expression)
    }

    #[test]
    fn reads_gene_lists_and_resolves_output_folders() {
        assert_eq!(
            read_gene_list("\n G1 \n# comment\nG2\r\nG1\x0B#x\n"),
            vec!["G1", "G2", "G1"]
        );
        assert!(read_gene_list("").is_empty());
        let work = temp_dir("paths");
        let tga = work.join("samples.tga");
        assert_eq!(resolve_output_dir(&tga, ""), work.join("eFP_Images"));
        assert_eq!(
            resolve_output_dir(&tga, &work.join("custom").to_string_lossy()),
            work.join("custom")
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn paints_all_genes_and_selected_genes() {
        let work = temp_dir("paint");
        let (tga, colors, expression) = sample_inputs(&work);
        let out_dir = work.join("out");
        let mut logs = Vec::new();
        let stats = multiple_efp_browser(
            &tga,
            &colors,
            &expression,
            &out_dir,
            "",
            "#000000",
            "#ffffff",
            "#ff0000",
            None,
            None,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.count, 2);
        assert_eq!(stats.out_dir, out_dir.to_string_lossy());
        let summary = out_dir.join("Multiple_eFP_summary.png");
        assert_eq!(stats.summary, summary.to_string_lossy());
        let g1 = out_dir.join("G1_eFP.png");
        let g2 = out_dir.join("G2_eFP.png");
        assert!(g1.is_file());
        assert!(g2.is_file());
        assert!(summary.is_file());
        assert_eq!(png_dimensions(&summary), (1200, 480));
        let summary_image = load_rgb_image(&summary).unwrap();
        assert_pixel_near(&summary_image, 223, 151, [0, 0, 0], 4);
        assert_pixel_near(&summary_image, 391, 151, [255, 0, 0], 4);
        assert_pixel_near(&summary_image, 223, 319, [0, 0, 255], 4);
        assert_pixel_near(&summary_image, 391, 319, [0, 0, 0], 4);
        assert_pixel_near(&summary_image, 808, 151, [255, 0, 0], 4);
        assert_pixel_near(&summary_image, 976, 151, [0, 0, 0], 4);
        let image1 = load_rgb_image(&g1).unwrap();
        assert_eq!(image1.pixel(0, 0), [0, 0, 0]);
        assert_eq!(image1.pixel(1, 0), [255, 0, 0]);
        assert_eq!(image1.pixel(0, 1), [0, 0, 255]);
        assert_eq!(image1.pixel(1, 1), [0, 0, 0]);
        let image2 = load_rgb_image(&g2).unwrap();
        assert_eq!(image2.pixel(0, 0), [255, 0, 0]);
        assert_eq!(image2.pixel(1, 0), [0, 0, 0]);
        assert_eq!(image2.pixel(0, 1), [0, 0, 255]);
        assert_eq!(image2.pixel(1, 1), [255, 0, 0]);
        assert_eq!(
            logs,
            vec![
                "[eFP] 2 sample colour(s)".to_string(),
                "[eFP] 2 gene(s), 2 sample(s)".to_string(),
                format!("[MultiEFP] G1: 3 pixel(s) -> {}", g1.display()),
                format!("[MultiEFP] G2: 3 pixel(s) -> {}", g2.display()),
                "[MultiEFP] 2 image(s)".to_string(),
                format!("[MultiEFP] Wrote {}", summary.display()),
            ]
        );

        let selected_dir = work.join("selected");
        let mut selected_logs = Vec::new();
        let stats = multiple_efp_browser(
            &tga,
            &colors,
            &expression,
            &selected_dir,
            "# skip\nG2\nUnknown\n",
            "#000000",
            "#ffffff",
            "#ff0000",
            None,
            None,
            &mut |message| selected_logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.count, 1);
        assert!(!selected_dir.join("G1_eFP.png").exists());
        assert!(selected_dir.join("G2_eFP.png").is_file());
        assert_eq!(
            png_dimensions(&selected_dir.join("Multiple_eFP_summary.png")),
            (600, 480)
        );
        assert!(selected_logs.contains(&"[MultiEFP] Skipped unknown gene(s): Unknown".to_string()));

        let missing_dir = work.join("missing");
        let error = multiple_efp_browser(
            &tga,
            &colors,
            &expression,
            &missing_dir,
            "Unknown\n",
            "#000000",
            "#ffffff",
            "#ff0000",
            None,
            None,
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(error, "None of the listed genes is in the matrix.");
        assert!(!missing_dir.exists());

        let missing_tga_dir = work.join("missing-tga");
        let error = multiple_efp_browser(
            &work.join("missing.tga"),
            &colors,
            &expression,
            &missing_tga_dir,
            "",
            "#000000",
            "#ffffff",
            "#ff0000",
            None,
            None,
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(
            error,
            format!(
                "TGA image not found: {}",
                work.join("missing.tga").display()
            )
        );
        assert!(missing_tga_dir.is_dir());
        let _ = fs::remove_dir_all(work);
    }
}
