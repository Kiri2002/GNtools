use std::collections::HashMap;
use std::path::Path;
use std::sync::mpsc;

use gtk::cairo::{Context, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::biosequence_common::{
    TextAlign, draw_text_baseline, draw_text_centered, resolve_png_output,
};
use super::chromosome_common::{
    TextVertical, draw_polygon, draw_text_rotated, parse_color, read_text, save_png,
};
use super::python_numeric::parse_python_float;
use super::synteny_common::{SimplifiedGff, csv_rgb, read_simplified_gff};
use super::table_cast::py_splitlines;

const PREFIX: &str = "[MicroSynteny]";
const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const DEFAULT_HIGHLIGHT: &str = "#c01c28";
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const TRACK_FILL: (f64, f64, f64) = (222.0 / 255.0, 221.0 / 255.0, 218.0 / 255.0);
const TRACK_EDGE: (f64, f64, f64) = (94.0 / 255.0, 92.0 / 255.0, 100.0 / 255.0);
const GENE_COLOR: (f64, f64, f64) = (53.0 / 255.0, 132.0 / 255.0, 228.0 / 255.0);
const GENE_EDGE: (f64, f64, f64) = (36.0 / 255.0, 31.0 / 255.0, 49.0 / 255.0);
const LINK_FILL: (f64, f64, f64) = (153.0 / 255.0, 193.0 / 255.0, 241.0 / 255.0);
const HIGHLIGHT_DEFAULT: (f64, f64, f64) = (192.0 / 255.0, 28.0 / 255.0, 40.0 / 255.0);

#[derive(Debug, Clone)]
pub(crate) struct MicroSyntenyStats {
    pub(crate) out_path: String,
    pub(crate) panels: usize,
}

#[derive(Debug, Clone)]
struct Region {
    chr_a: String,
    start_a: f64,
    end_a: f64,
    chr_b: String,
    start_b: f64,
    end_b: f64,
    extra: String,
}

fn read_regions(path: &Path) -> Result<Vec<Region>, String> {
    if !path.is_file() {
        return Err(format!("Linked region file not found: {}", path.display()));
    }
    let content = read_text(path)?;
    let mut regions = Vec::new();
    for line in py_splitlines(&content) {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        let columns = if columns.len() >= 6 {
            columns
        } else {
            line.split_whitespace().collect()
        };
        if columns.len() < 6 {
            continue;
        }
        let parsed = (
            parse_python_float(columns[1]),
            parse_python_float(columns[2]),
            parse_python_float(columns[4]),
            parse_python_float(columns[5]),
        );
        let (Some(start_a), Some(end_a), Some(start_b), Some(end_b)) = parsed else {
            continue;
        };
        let extra = columns
            .get(6)
            .map(|value| (*value).to_string())
            .unwrap_or_default();
        regions.push(Region {
            chr_a: columns[0].to_string(),
            start_a: start_a.min(end_a),
            end_a: start_a.max(end_a),
            chr_b: columns[3].to_string(),
            start_b: start_b.min(end_b),
            end_b: start_b.max(end_b),
            extra,
        });
    }
    if regions.is_empty() {
        return Err("The linked region file has no usable rows.".to_string());
    }
    Ok(regions)
}

fn parse_highlight_color(text: &str) -> (f64, f64, f64) {
    if text.matches(',').count() == 2 {
        if let Some(color) = csv_rgb(text) {
            return color;
        }
    }
    parse_color(text).unwrap_or(HIGHLIGHT_DEFAULT)
}

fn read_highlights(text: &str) -> HashMap<String, (f64, f64, f64)> {
    let mut highlights = HashMap::new();
    for line in py_splitlines(text) {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let (gene, color) = if let Some((gene, rest)) = line.split_once('\t') {
            (gene.trim(), rest.trim())
        } else if let Some((gene, rest)) = line.split_once(',') {
            (gene.trim(), rest.trim())
        } else {
            (line, DEFAULT_HIGHLIGHT)
        };
        let color = if color.is_empty() {
            DEFAULT_HIGHLIGHT
        } else {
            color
        };
        highlights.insert(gene.to_string(), parse_highlight_color(color));
    }
    highlights
}

fn overlapping<'a>(gff: &'a SimplifiedGff, chromosome: &str, start: f64, end: f64) -> Vec<&'a str> {
    let mut selected = Vec::new();
    if let Some(names) = gff.order.get(chromosome) {
        for name in names {
            if let Some(gene) = gff.genes.get(name) {
                if gene.end >= start && gene.start <= end {
                    selected.push(name.as_str());
                }
            }
        }
    }
    selected
}

fn draw_rect(
    context: &Context,
    x: f64,
    y: f64,
    width: f64,
    height: f64,
    fill: (f64, f64, f64),
    edge: (f64, f64, f64),
    line_width: f64,
) {
    context.rectangle(x, y, width, height);
    context.set_source_rgb(fill.0, fill.1, fill.2);
    let _ = context.fill_preserve();
    context.set_source_rgb(edge.0, edge.1, edge.2);
    context.set_line_width(line_width);
    let _ = context.stroke();
}

fn render_micro_synteny(
    gff: &SimplifiedGff,
    regions: &[Region],
    highlights: &HashMap<String, (f64, f64, f64)>,
    out_png: &Path,
) -> Result<usize, String> {
    let rows = regions.len();
    let width = (9.0 * DPI).round() as i32;
    let height = (2.6 * rows as f64 * DPI).round() as i32;
    let width_f = f64::from(width);
    let height_f = f64::from(height);
    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let left = 0.02 * width_f;
    let right = 0.98 * width_f;
    let top = 0.95 * height_f;
    let bottom = 0.02 * height_f;
    let hspace = 0.35;
    let axis_height = (top - bottom) / (rows as f64 + hspace * (rows.saturating_sub(1)) as f64);
    let step = axis_height * (1.0 + hspace);
    let axis_width = right - left;
    let x_min = -0.35;
    let x_max = 1.05;
    let y_min = -0.45;
    let y_max = 1.75;

    for (index, region) in regions.iter().enumerate() {
        let axis_top = top - index as f64 * step;
        let map_x = |x: f64| left + (x - x_min) / (x_max - x_min) * axis_width;
        let map_y = |y: f64| axis_top + (y_max - y) / (y_max - y_min) * axis_height;

        let link_points = [
            (map_x(0.0), map_y(0.22)),
            (map_x(1.0), map_y(0.22)),
            (map_x(1.0), map_y(1.4)),
            (map_x(0.0), map_y(1.4)),
        ];
        draw_polygon(&context, &link_points);
        context.set_source_rgba(LINK_FILL.0, LINK_FILL.1, LINK_FILL.2, 0.20);
        let _ = context.fill();

        let tracks = [
            (&region.chr_a, region.start_a, region.end_a, 0.0),
            (&region.chr_b, region.start_b, region.end_b, 1.4),
        ];
        for (chromosome, start, end, y) in tracks {
            let span = (end - start).max(1.0);
            let rect_top = map_y(y + 0.22);
            let rect_height = map_y(y) - rect_top;
            draw_rect(
                &context,
                map_x(0.0),
                rect_top,
                map_x(1.0) - map_x(0.0),
                rect_height,
                TRACK_FILL,
                TRACK_EDGE,
                0.5 * PT_TO_PX,
            );
            for name in overlapping(gff, chromosome, start, end) {
                let Some(gene) = gff.genes.get(name) else {
                    continue;
                };
                let relative_left = (gene.start - start) / span;
                let relative_right = (gene.end - start) / span;
                let left_edge = relative_left.max(0.0);
                let gene_width = (relative_right - relative_left).max(0.006);
                let fill = highlights.get(name).copied().unwrap_or(GENE_COLOR);
                draw_rect(
                    &context,
                    map_x(left_edge),
                    rect_top,
                    map_x(left_edge + gene_width) - map_x(left_edge),
                    rect_height,
                    fill,
                    GENE_EDGE,
                    0.3 * PT_TO_PX,
                );
                if let Some(color) = highlights.get(name) {
                    draw_text_rotated(
                        &context,
                        name,
                        map_x(left_edge),
                        map_y(y - 0.08),
                        5.0 * PT_TO_PX,
                        *color,
                        90.0,
                        TextAlign::Left,
                        TextVertical::Bottom,
                        false,
                    );
                }
            }
            draw_text_centered(
                &context,
                &format!("{}:{}-{}", chromosome, start as i64, end as i64),
                map_x(-0.01),
                map_y(y + 0.11),
                6.0 * PT_TO_PX,
                BLACK,
                TextAlign::Right,
            );
        }
        let title = if region.extra.is_empty() {
            format!("{} - {}", region.chr_a, region.chr_b)
        } else {
            region.extra.clone()
        };
        draw_text_baseline(
            &context,
            &title,
            (left + right) / 2.0,
            axis_top - 6.0 * PT_TO_PX,
            8.0 * PT_TO_PX,
            BLACK,
            TextAlign::Center,
        );
    }
    save_png(&surface, out_png)?;
    Ok(rows)
}

pub(crate) fn multiple_micro_synteny_view(
    gff_path: &Path,
    region_path: &Path,
    out_png: &Path,
    highlight_text: &str,
    max_panels: i64,
    log: &mut dyn FnMut(&str),
) -> Result<MicroSyntenyStats, String> {
    let gff = read_simplified_gff(gff_path)?;
    let regions = read_regions(region_path)?;
    let highlights = read_highlights(highlight_text);
    let limit = max_panels.max(1) as usize;
    let shown = &regions[..regions.len().min(limit)];
    let drawn = render_micro_synteny(&gff, shown, &highlights, out_png)?;
    log(&format!("{PREFIX} {drawn} linked region(s)"));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(MicroSyntenyStats {
        out_path: out_png.display().to_string(),
        panels: drawn,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Multiple Micro-synteny View page is missing widget #{name}"))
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

fn read_textview(view: &gtk::TextView) -> String {
    let buffer = view.buffer();
    buffer
        .text(&buffer.start_iter(), &buffer.end_iter(), true)
        .to_string()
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
    let gff_entry = widget::<gtk::Entry>(builder, "gff_entry")?;
    let gff_btn = widget::<gtk::Button>(builder, "gff_btn")?;
    let region_entry = widget::<gtk::Entry>(builder, "region_entry")?;
    let region_btn = widget::<gtk::Button>(builder, "region_btn")?;
    let highlight_textview = widget::<gtk::TextView>(builder, "highlight_textview")?;
    let max_spin = widget::<gtk::SpinButton>(builder, "max_spin")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &gff_btn,
        &gff_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Simplified GFF",
    );
    super::file_chooser::bind_entry_chooser(
        &region_btn,
        &region_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Linked Region Table",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Micro-synteny Figure",
    );
    for entry in [&gff_entry, &region_entry, &output_entry] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let gff = gff_entry.text().trim().to_string();
        if gff.is_empty() || !Path::new(&gff).is_file() {
            append_log(&log_textview, &format!("{PREFIX} Error: select the GFF."));
            return;
        }
        let region = region_entry.text().trim().to_string();
        if region.is_empty() || !Path::new(&region).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select the linked region table."),
            );
            return;
        }
        let output = resolve_png_output(
            Path::new(&gff),
            &output_entry.text(),
            "MicroSyntenyView.png",
        );
        let highlights = read_textview(&highlight_textview);
        let max_panels = max_spin.value() as i64;
        append_log(&log_textview, &format!("{PREFIX} Drawing ..."));
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                multiple_micro_synteny_view(
                    Path::new(&gff),
                    Path::new(&region),
                    &output,
                    &highlights,
                    max_panels,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<MicroSyntenyStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Multiple Micro-synteny View\nPanels: {}\nOutput: {}\n",
                            stats.panels, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Multiple Micro-synteny View\n\nError:\n{error}\n"),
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
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-micro-synteny-view-{}-{}-{}",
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
    fn parses_regions_and_highlights() {
        let work = temp_dir("parse");
        let regions = work.join("regions.tsv");
        fs::write(
            &regions,
            "# comment\nchr1\t10\t20\tchr2\t30\t40\tPair one\nchr1 5 15 chr2 25 35\nshort\n",
        )
        .unwrap();
        let parsed = read_regions(&regions).unwrap();
        assert_eq!(parsed.len(), 2);
        assert_eq!(parsed[0].chr_a, "chr1");
        assert_eq!(parsed[0].start_a, 10.0);
        assert_eq!(parsed[0].extra, "Pair one");
        assert_eq!(parsed[1].extra, "");
        assert_eq!(
            read_regions(&work.join("missing.tsv")).unwrap_err(),
            format!(
                "Linked region file not found: {}",
                work.join("missing.tsv").display()
            )
        );
        let empty = work.join("empty.tsv");
        fs::write(&empty, "# only a comment\n").unwrap();
        assert_eq!(
            read_regions(&empty).unwrap_err(),
            "The linked region file has no usable rows."
        );

        let highlights = read_highlights(
            "# c\nGeneA\t#ff0000\nGeneB,00ff00\nGeneC,255,0,0\nGeneD\nGeneE\t#zzzzzz\n",
        );
        assert_eq!(highlights["GeneA"], (1.0, 0.0, 0.0));
        assert_eq!(highlights["GeneB"], (0.0, 1.0, 0.0));
        assert_eq!(highlights["GeneC"], (1.0, 0.0, 0.0));
        assert_eq!(highlights["GeneD"], HIGHLIGHT_DEFAULT);
        assert_eq!(highlights["GeneE"], HIGHLIGHT_DEFAULT);
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn renders_panels_with_dimensions_and_logs() {
        let work = temp_dir("render");
        let gff = work.join("genes.gff");
        fs::write(
            &gff,
            "chr1\tGeneA\t100\t300\t+\nchr1\tGeneB\t500\t700\t-\nchr2\tGeneC\t50\t150\t+\n",
        )
        .unwrap();
        let regions = work.join("regions.tsv");
        fs::write(
            &regions,
            "chr1\t0\t1000\tchr2\t0\t1000\tPair one\nchr1\t0\t1000\tchr2\t0\t1000\n",
        )
        .unwrap();
        let output = work.join("out.png");
        let mut logs = Vec::new();
        let stats = multiple_micro_synteny_view(
            &gff,
            &regions,
            &output,
            "GeneA\t#ff0000\n",
            8,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.panels, 2);
        assert_eq!(png_dimensions(&output), (1350, 780));
        assert!(logs.contains(&"[MicroSynteny] 2 linked region(s)".to_string()));
        assert!(logs.contains(&format!("[MicroSynteny] Wrote {}", output.display())));

        let limited = work.join("limited.png");
        let stats =
            multiple_micro_synteny_view(&gff, &regions, &limited, "", 1, &mut |_| {}).unwrap();
        assert_eq!(stats.panels, 1);
        assert_eq!(png_dimensions(&limited), (1350, 390));
        assert_eq!(
            multiple_micro_synteny_view(
                &work.join("missing.gff"),
                &regions,
                &output,
                "",
                8,
                &mut |_| {}
            )
            .unwrap_err(),
            format!(
                "Simplified GFF not found: {}",
                work.join("missing.gff").display()
            )
        );
        let _ = fs::remove_dir_all(work);
    }
}
