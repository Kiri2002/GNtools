use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::efp_common::{
    draw_text_baseline_centered, draw_text_top_centered, format_general, legend_gradient,
    legend_range, load_tga_rgb, paint_gene, parse_legend_bounds, parse_rgb, read_color_code,
    read_expression, write_rgb_png,
};
use super::python_stem::python_dirname;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[eFP]";
const DEFAULT_LOW: &str = "#2c58af";
const DEFAULT_MID: &str = "#f0eaae";
const DEFAULT_HIGH: &str = "#d22f2a";

#[derive(Debug, Clone)]
pub(crate) struct EfpStats {
    pub(crate) out_path: String,
    pub(crate) legend_path: String,
    pub(crate) painted: usize,
    pub(crate) min: f64,
    pub(crate) max: f64,
}

pub(crate) fn resolve_output_path(tga: &Path, output: &str, gene: &str) -> PathBuf {
    let output = output.trim();
    let mut path = if output.is_empty() || Path::new(output).is_dir() {
        let directory = if output.is_empty() {
            let directory = python_dirname(&tga.to_string_lossy());
            if directory.is_empty() {
                ".".to_string()
            } else {
                directory
            }
        } else {
            output.to_string()
        };
        Path::new(&directory).join(format!("{gene}_eFP.png"))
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

fn legend_path(out_png: &Path) -> PathBuf {
    let mut value = out_png.as_os_str().to_os_string();
    value.push(".legend.png");
    PathBuf::from(value)
}

fn render_legend(
    gene: &str,
    out_png: &Path,
    min: f64,
    max: f64,
    low: [u8; 3],
    middle: [u8; 3],
    high: [u8; 3],
) -> Result<PathBuf, String> {
    let path = legend_path(out_png);
    let width = (6.0 * DPI).round() as i32;
    let height = (2.0 * DPI).round() as i32;
    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = gtk::cairo::Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let plot_left = 30.0;
    let plot_right = f64::from(width) - 36.0;
    let plot_top = 54.0;
    let plot_bottom = f64::from(height) - 58.0;
    let plot_width = plot_right - plot_left;
    let plot_height = plot_bottom - plot_top;
    let map_x = |value: f64| plot_left + (value - min) / (max - min) * plot_width;
    let map_y = |value: f64| plot_bottom - (value + 0.35) / 1.35 * plot_height;

    let gradient = legend_gradient(min, max, low, middle, high);
    let bar_top = map_y(1.0);
    let bar_bottom = map_y(0.0);
    for (index, [red, green, blue]) in gradient.iter().enumerate() {
        let x0 = plot_left + plot_width * index as f64 / 256.0;
        let x1 = plot_left + plot_width * (index + 1) as f64 / 256.0;
        context.rectangle(x0, bar_top, x1 - x0, bar_bottom - bar_top);
        context.set_source_rgb(
            f64::from(*red) / 255.0,
            f64::from(*green) / 255.0,
            f64::from(*blue) / 255.0,
        );
        let _ = context.fill();
    }

    context.set_source_rgb(0.0, 0.0, 0.0);
    context.set_line_width(0.8 * PT_TO_PX);
    context.rectangle(
        plot_left,
        plot_top,
        plot_right - plot_left,
        plot_bottom - plot_top,
    );
    let _ = context.stroke();

    let middle_value = (min + max) / 2.0;
    for tick in [min, middle_value, max] {
        let x = map_x(tick);
        context.set_line_width(1.0 * PT_TO_PX);
        context.move_to(x, map_y(0.0));
        context.line_to(x, map_y(0.35));
        let _ = context.stroke();
        draw_text_top_centered(
            &context,
            &format_general(tick),
            x,
            map_y(-0.12),
            8.0 * PT_TO_PX,
            (0.0, 0.0, 0.0),
        );
    }
    draw_text_baseline_centered(
        &context,
        &format!("{gene} expression"),
        (plot_left + plot_right) / 2.0,
        plot_top - 12.0,
        12.0 * PT_TO_PX,
        (0.0, 0.0, 0.0),
    );

    drop(context);
    surface.flush();
    let mut file = File::create(&path).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())?;
    Ok(path)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn efp_browser(
    tga_path: &Path,
    color_path: &Path,
    expression_path: &Path,
    gene: &str,
    out_png: &Path,
    low_color: &str,
    middle_color: &str,
    high_color: &str,
    legend_min: Option<f64>,
    legend_max: Option<f64>,
    log: &mut dyn FnMut(&str),
) -> Result<EfpStats, String> {
    let color2sample = read_color_code(color_path, log)?;
    let (genes, _samples) = read_expression(expression_path, log)?;
    let gene_key = gene.to_string();
    let Some(values) = genes.get(&gene_key) else {
        return Err(format!("Gene '{gene}' is not in the expression matrix."));
    };
    let (min, max) = legend_range(values, &color2sample, legend_min, legend_max);
    if !tga_path.is_file() {
        return Err(format!("TGA image not found: {}", tga_path.display()));
    }
    let mut image = load_tga_rgb(tga_path)?;
    let low = parse_rgb(low_color)?;
    let middle = parse_rgb(middle_color)?;
    let high = parse_rgb(high_color)?;
    let (painted, missing) = paint_gene(
        &mut image,
        &color2sample,
        values,
        min,
        max,
        low,
        middle,
        high,
    );
    if missing > 0 {
        log(&format!(
            "{PREFIX} {missing} pixel(s) had no expression value"
        ));
    }
    log(&format!("{PREFIX} Recoloured {painted} pixel(s)"));
    write_rgb_png(&image, out_png)?;
    let legend_path = render_legend(gene, out_png, min, max, low, middle, high)?;
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    log(&format!("{PREFIX} Wrote {}", legend_path.display()));
    Ok(EfpStats {
        out_path: out_png.to_string_lossy().into_owned(),
        legend_path: legend_path.to_string_lossy().into_owned(),
        painted,
        min,
        max,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("eFP Browser page is missing widget #{name}"))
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
    let list_button = widget::<gtk::Button>(builder, "list_button")?;
    let gene_entry = widget::<gtk::Entry>(builder, "gene_entry")?;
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
        super::file_chooser::ChooserMode::Save,
        "Save eFP Image",
    );
    for entry in [&tga_entry, &color_entry, &expression_entry, &output_entry] {
        bind_drop_target(entry);
    }

    {
        let expression_entry = expression_entry.clone();
        let result_textview = result_textview.clone();
        let log_textview = log_textview.clone();
        list_button.connect_clicked(move |_| {
            let expression = expression_entry.text().trim().to_string();
            if expression.is_empty() || !Path::new(&expression).is_file() {
                append_log(
                    &log_textview,
                    &format!("{PREFIX} Error: select the expression matrix."),
                );
                return;
            }
            let log_view = log_textview.clone();
            let (genes, samples) = match read_expression(Path::new(&expression), &mut |message| {
                append_log(&log_view, &message)
            }) {
                Ok(result) => result,
                Err(error) => {
                    append_log(&log_textview, &format!("{PREFIX} Error: {error}"));
                    return;
                }
            };
            let preview: String = genes.keys().join("\n").chars().take(200_000).collect();
            set_result(
                &result_textview,
                &format!(
                    "# eFP Browser\nGenes: {}\nSamples: {}\n\n{}",
                    genes.len(),
                    samples.join(", "),
                    preview
                ),
            );
        });
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let tga = tga_entry.text().trim().to_string();
        let color = color_entry.text().trim().to_string();
        let expression = expression_entry.text().trim().to_string();
        let gene = gene_entry.text().trim().to_string();
        if tga.is_empty() || !Path::new(&tga).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the TGA image."),
            );
            return;
        }
        if color.is_empty() || !Path::new(&color).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the sample colour table."),
            );
            return;
        }
        if expression.is_empty() || !Path::new(&expression).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the expression matrix."),
            );
            return;
        }
        if gene.is_empty() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: enter a gene name."),
            );
            return;
        }
        let output = resolve_output_path(Path::new(&tga), &output_entry.text(), &gene);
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
        append_log(
            &log_textview,
            &format!("{PREFIX} Painting {gene} ..."),
        );
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        let gene_for_work = gene.clone();
        let gene_for_done = gene.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                efp_browser(
                    Path::new(&tga),
                    Path::new(&color),
                    Path::new(&expression),
                    &gene_for_work,
                    &output,
                    &low,
                    &middle,
                    &high,
                    legend_min,
                    legend_max,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<EfpStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# eFP Browser\nGene: {gene_for_done}\nRecoloured pixels: {}\nLegend range: {} - {}\nImage: {}\nLegend: {}\n",
                            stats.painted,
                            format_general(stats.min),
                            format_general(stats.max),
                            stats.out_path,
                            stats.legend_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# eFP Browser\n\nError:\n{error}\n"),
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
    use std::fs;
    use std::sync::atomic::{AtomicU64, Ordering};

    use super::super::efp_common::{load_rgb_image, write_test_tga};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-efp-{}-{}-{}",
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

    fn sample_inputs(work: &Path) -> (PathBuf, PathBuf, PathBuf) {
        let tga = work.join("samples.tga");
        write_test_tga(
            &tga,
            2,
            2,
            &[[255, 0, 0], [0, 255, 0], [0, 0, 255], [255, 255, 0]],
        );
        let colors = work.join("colors.tsv");
        fs::write(
            &colors,
            "SampleA\t#ff0000\nSampleB\t0,255,0\nSampleC\t255,255,0\n",
        )
        .unwrap();
        let expression = work.join("expression.tsv");
        fs::write(&expression, "gene\tSampleA\tSampleB\tSampleC\nG1\t0\t10\n").unwrap();
        (tga, colors, expression)
    }

    #[test]
    fn paints_image_and_writes_legend() {
        let work = temp_dir("paint");
        let (tga, colors, expression) = sample_inputs(&work);
        let output = work.join("G1_eFP.png");
        let mut logs = Vec::new();
        let stats = efp_browser(
            &tga,
            &colors,
            &expression,
            "G1",
            &output,
            "#000000",
            "#ffffff",
            "#ff0000",
            None,
            None,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.painted, 2);
        assert_eq!(stats.min, 0.0);
        assert_eq!(stats.max, 10.0);
        assert_eq!(stats.legend_path, legend_path(&output).to_string_lossy());
        assert!(output.is_file());
        assert!(legend_path(&output).is_file());
        assert_eq!(png_dimensions(&legend_path(&output)), (900, 300));
        let image = load_rgb_image(&output).unwrap();
        assert_eq!(image.pixel(0, 0), [0, 0, 0]);
        assert_eq!(image.pixel(1, 0), [255, 0, 0]);
        assert_eq!(image.pixel(0, 1), [0, 0, 255]);
        assert_eq!(image.pixel(1, 1), [255, 255, 0]);
        assert_eq!(
            logs,
            vec![
                "[eFP] 3 sample colour(s)".to_string(),
                "[eFP] 1 gene(s), 3 sample(s)".to_string(),
                "[eFP] 1 pixel(s) had no expression value".to_string(),
                "[eFP] Recoloured 2 pixel(s)".to_string(),
                format!("[eFP] Wrote {}", output.display()),
                format!("[eFP] Wrote {}", legend_path(&output).display()),
            ]
        );

        let error = efp_browser(
            &tga,
            &colors,
            &expression,
            "missing",
            &work.join("missing.png"),
            "#000000",
            "#ffffff",
            "#ff0000",
            None,
            None,
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(error, "Gene 'missing' is not in the expression matrix.");
        let error = efp_browser(
            &work.join("missing.tga"),
            &colors,
            &expression,
            "G1",
            &work.join("missing.png"),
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
        let error = efp_browser(
            &tga,
            &colors,
            &expression,
            "G1",
            &work.join("invalid.png"),
            "bad",
            "#ffffff",
            "#ff0000",
            None,
            None,
            &mut |_| {},
        )
        .unwrap_err();
        assert_eq!(error, "Invalid RGB value: bad");
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn output_paths_match_python_rules() {
        let work = temp_dir("output");
        let tga = work.join("samples.tga");
        assert_eq!(resolve_output_path(&tga, "", "G1"), work.join("G1_eFP.png"));
        assert_eq!(
            resolve_output_path(&tga, &work.to_string_lossy(), "G1"),
            work.join("G1_eFP.png")
        );
        assert_eq!(
            resolve_output_path(&tga, &work.join("custom").to_string_lossy(), "G1"),
            work.join("custom.png")
        );
        assert_eq!(
            resolve_output_path(&tga, &work.join("custom.PNG").to_string_lossy(), "G1"),
            work.join("custom.PNG")
        );
        let _ = fs::remove_dir_all(work);
    }
}
