use std::collections::{HashMap, HashSet, VecDeque};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Context, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::biosequence_common::{
    TextAlign, draw_text_baseline, draw_text_centered, draw_text_top_centered, measure_text,
    resolve_png_output,
};
use super::chromosome_common::{draw_polygon, read_text, save_png};
use super::python_numeric::parse_python_int_i64;
use super::synteny_common::{arc3_control, draw_arc3, draw_arrowhead};
use super::table_cast::py_splitlines;

const PREFIX: &str = "[GfaViz]";
const DPI: f64 = 150.0;
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const WHITE: (f64, f64, f64) = (1.0, 1.0, 1.0);
const SEGMENT_FILL: (f64, f64, f64) = (28.0 / 255.0, 113.0 / 255.0, 216.0 / 255.0);
const SEGMENT_EDGE: (f64, f64, f64) = (26.0 / 255.0, 95.0 / 255.0, 180.0 / 255.0);
const LENGTH_COLOR: (f64, f64, f64) = (94.0 / 255.0, 92.0 / 255.0, 100.0 / 255.0);
const LINK_SAME: (f64, f64, f64) = (38.0 / 255.0, 162.0 / 255.0, 105.0 / 255.0);
const LINK_DIFFERENT: (f64, f64, f64) = (192.0 / 255.0, 28.0 / 255.0, 40.0 / 255.0);
const LINK_RADIUS: f64 = 0.25;
const LINK_ALPHA: f64 = 0.85;
const ARROW_HEAD_LENGTH_PT: f64 = 3.2;

#[derive(Debug, Clone)]
pub(crate) struct GfaVizStats {
    pub(crate) out_path: String,
    pub(crate) segments: usize,
    pub(crate) links: usize,
    pub(crate) rows: usize,
}

#[derive(Debug, Clone)]
struct GfaLink {
    source: String,
    source_orientation: String,
    target: String,
    target_orientation: String,
}

struct GfaData {
    segments: Vec<String>,
    lengths: HashMap<String, i64>,
    links: Vec<GfaLink>,
}

fn read_gfa(path: &Path, log: &mut dyn FnMut(&str)) -> Result<GfaData, String> {
    let content = read_text(path)?;
    let mut segments = Vec::new();
    let mut lengths: HashMap<String, i64> = HashMap::new();
    let mut links = Vec::new();
    for line in py_splitlines(&content) {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields[0] == "S" && fields.len() >= 3 {
            let name = fields[1];
            let sequence = if fields[2] == "*" { "" } else { fields[2] };
            let mut length = None;
            for field in &fields[3..] {
                if let Some(value) = field.strip_prefix("LN:i:") {
                    length = parse_python_int_i64(value);
                }
            }
            let length = length.unwrap_or_else(|| sequence.chars().count() as i64);
            if !lengths.contains_key(name) {
                segments.push(name.to_string());
            }
            lengths.insert(name.to_string(), length);
        } else if fields[0] == "L" && fields.len() >= 5 {
            links.push(GfaLink {
                source: fields[1].to_string(),
                source_orientation: fields[2].to_string(),
                target: fields[3].to_string(),
                target_orientation: fields[4].to_string(),
            });
        }
    }
    if segments.is_empty() {
        return Err("No S (segment) lines were found in the GFA file.".to_string());
    }
    log(&format!(
        "{PREFIX} {} segment(s), {} link(s)",
        segments.len(),
        links.len()
    ));
    Ok(GfaData {
        segments,
        lengths,
        links,
    })
}

fn order_segments(segments: &[String], links: &[GfaLink]) -> Vec<String> {
    let mut adjacency: HashMap<&str, Vec<&str>> = segments
        .iter()
        .map(|name| (name.as_str(), Vec::new()))
        .collect();
    for link in links {
        if adjacency.contains_key(link.source.as_str())
            && adjacency.contains_key(link.target.as_str())
        {
            adjacency
                .get_mut(link.source.as_str())
                .expect("source segment exists")
                .push(link.target.as_str());
            adjacency
                .get_mut(link.target.as_str())
                .expect("target segment exists")
                .push(link.source.as_str());
        }
    }
    let mut seen: HashSet<&str> = HashSet::new();
    let mut order = Vec::new();
    let mut queue: VecDeque<&str> = VecDeque::new();
    for start in segments {
        let start = start.as_str();
        if seen.contains(start) {
            continue;
        }
        queue.push_back(start);
        while let Some(current) = queue.pop_front() {
            if !seen.insert(current) {
                continue;
            }
            order.push(current.to_string());
            if let Some(neighbours) = adjacency.get(current) {
                let mut sorted = neighbours.clone();
                sorted.sort_unstable();
                for neighbour in sorted {
                    if !seen.contains(neighbour) {
                        queue.push_back(neighbour);
                    }
                }
            }
        }
    }
    order
}

fn format_thousands(value: i64) -> String {
    let digits = value.unsigned_abs().to_string();
    let mut grouped = String::new();
    let length = digits.len();
    for (index, digit) in digits.chars().enumerate() {
        if index > 0 && (length - index) % 3 == 0 {
            grouped.push(',');
        }
        grouped.push(digit);
    }
    if value < 0 {
        format!("-{grouped}")
    } else {
        grouped
    }
}

fn resolve_output(input: &Path, value: &str) -> PathBuf {
    resolve_png_output(input, value, "GFAViz.png")
}

#[allow(clippy::too_many_arguments)]
fn render_gfa(
    lengths: &HashMap<String, i64>,
    links: &[GfaLink],
    order: &[String],
    out_png: &Path,
    segments_per_row: i64,
    title: &str,
    dpi: f64,
) -> Result<(usize, usize), String> {
    let per_row = segments_per_row.max(1) as usize;
    let rows = (order.len() + per_row - 1) / per_row;
    let width_inches = 6.0_f64.max(per_row as f64 * 1.1 + 2.0);
    let height_inches = rows as f64 * 1.1 + 1.5;
    let width = (width_inches * dpi).round() as i32;
    let height = (height_inches * dpi).round() as i32;
    if width <= 0 || height <= 0 {
        return Err("Figure dimensions must be positive.".to_string());
    }
    let width_f = f64::from(width);
    let height_f = f64::from(height);
    let points_to_pixels = dpi / 72.0;

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_size = 12.0 * points_to_pixels;
    let title_metrics = (!title.is_empty()).then(|| measure_text(&scratch, title, title_size));
    drop(scratch);
    drop(scratch_surface);

    let figure_pad = 0.15 * dpi;
    let title_pad = 6.0 * points_to_pixels;
    let top_margin = match &title_metrics {
        Some(metrics) => figure_pad + (-metrics.y_bearing) + title_pad,
        None => figure_pad,
    };
    let plot_left = figure_pad;
    let plot_right = width_f - figure_pad;
    let plot_top = top_margin;
    let plot_bottom = height_f - figure_pad;
    if plot_right <= plot_left || plot_bottom <= plot_top {
        return Err("Figure margins leave no room for the GFA plot.".to_string());
    }
    let plot_width = plot_right - plot_left;
    let plot_height = plot_bottom - plot_top;

    let x_min = -1.0_f64;
    let x_max = per_row as f64;
    let y_min = -(rows as f64) - 0.2;
    let y_max = 0.6_f64;
    let map_x = |value: f64| plot_left + (value - x_min) / (x_max - x_min) * plot_width;
    let map_y = |value: f64| plot_bottom - (value - y_min) / (y_max - y_min) * plot_height;

    let mut positions: HashMap<String, (f64, f64)> = HashMap::new();
    for (index, name) in order.iter().enumerate() {
        let row = index / per_row;
        let column = index % per_row;
        positions.insert(name.clone(), (column as f64, -(row as f64)));
    }

    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    for name in order {
        let (x, y) = positions[name];
        let polygon = [
            (x - 0.34, y - 0.18),
            (x + 0.28, y - 0.18),
            (x + 0.34, y),
            (x + 0.28, y + 0.18),
            (x - 0.34, y + 0.18),
        ];
        let pixels: Vec<(f64, f64)> = polygon
            .iter()
            .map(|(px, py)| (map_x(*px), map_y(*py)))
            .collect();
        draw_polygon(&context, &pixels);
        context.set_source_rgb(SEGMENT_FILL.0, SEGMENT_FILL.1, SEGMENT_FILL.2);
        let _ = context.fill_preserve();
        context.set_source_rgb(SEGMENT_EDGE.0, SEGMENT_EDGE.1, SEGMENT_EDGE.2);
        context.set_line_width(0.8 * points_to_pixels);
        let _ = context.stroke();

        draw_text_centered(
            &context,
            name,
            map_x(x),
            map_y(y),
            6.0 * points_to_pixels,
            WHITE,
            TextAlign::Center,
        );
        let length = lengths.get(name).copied().unwrap_or(0);
        draw_text_top_centered(
            &context,
            &format_thousands(length),
            map_x(x),
            map_y(y - 0.3),
            5.0 * points_to_pixels,
            LENGTH_COLOR,
        );
    }

    let mut drawn = 0usize;
    for link in links {
        let Some(&(x1, y1)) = positions.get(&link.source) else {
            continue;
        };
        let Some(&(x2, y2)) = positions.get(&link.target) else {
            continue;
        };
        let start = (map_x(x1 + 0.36), map_y(y1));
        let end = (map_x(x2 - 0.36), map_y(y2));
        let color = if link.source_orientation == link.target_orientation {
            LINK_SAME
        } else {
            LINK_DIFFERENT
        };
        let control = arc3_control(start, end, LINK_RADIUS);
        draw_arc3(
            &context,
            start,
            end,
            LINK_RADIUS,
            color,
            LINK_ALPHA,
            0.9 * points_to_pixels,
        );
        context.set_source_rgba(color.0, color.1, color.2, LINK_ALPHA);
        draw_arrowhead(
            &context,
            control,
            end,
            ARROW_HEAD_LENGTH_PT * points_to_pixels,
        );
        drawn += 1;
    }

    if let Some(_metrics) = &title_metrics {
        draw_text_baseline(
            &context,
            title,
            (plot_left + plot_right) / 2.0,
            plot_top - title_pad,
            title_size,
            BLACK,
            TextAlign::Center,
        );
    }

    drop(context);
    save_png(&surface, out_png)?;
    Ok((drawn, rows))
}

pub(crate) fn gfa_viz(
    gfa_path: &Path,
    out_png: &Path,
    segments_per_row: i64,
    title: &str,
    dpi: f64,
    log: &mut dyn FnMut(&str),
) -> Result<GfaVizStats, String> {
    if !gfa_path.is_file() {
        return Err(format!("GFA file not found: {}", gfa_path.display()));
    }
    let data = read_gfa(gfa_path, log)?;
    let order = order_segments(&data.segments, &data.links);
    let (drawn, rows) = render_gfa(
        &data.lengths,
        &data.links,
        &order,
        out_png,
        segments_per_row,
        title,
        dpi,
    )?;
    log(&format!("{PREFIX} {drawn} link(s) drawn"));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(GfaVizStats {
        out_path: out_png.display().to_string(),
        segments: data.segments.len(),
        links: data.links.len(),
        rows,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("GFA Viz page is missing widget #{name}"))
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
    let per_row_spin = widget::<gtk::SpinButton>(builder, "per_row_spin")?;
    let title_entry = widget::<gtk::Entry>(builder, "title_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_btn = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &input_btn,
        &input_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select GFA File",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save GFA Figure",
    );
    for entry in [&input_entry, &output_entry] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let input = input_entry.text().trim().to_string();
        if input.is_empty() || !Path::new(&input).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a GFA file."),
            );
            return;
        }
        let output = resolve_output(Path::new(&input), &output_entry.text());
        let segments_per_row = per_row_spin.value() as i64;
        let title = title_entry.text().trim().to_string();
        append_log(&log_textview, &format!("{PREFIX} Drawing {input} ..."));
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                gfa_viz(
                    Path::new(&input),
                    &output,
                    segments_per_row,
                    &title,
                    DPI,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<GfaVizStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# GFA Viz\nSegments: {}\nLinks: {}\nRows: {}\nOutput: {}\n",
                            stats.segments, stats.links, stats.rows, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(&result_view, &format!("# GFA Viz\n\nError:\n{error}\n"));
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
            "gntools-rs-gfa-viz-{}-{}-{}",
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

    fn link(
        source: &str,
        source_orientation: &str,
        target: &str,
        target_orientation: &str,
    ) -> GfaLink {
        GfaLink {
            source: source.to_string(),
            source_orientation: source_orientation.to_string(),
            target: target.to_string(),
            target_orientation: target_orientation.to_string(),
        }
    }

    #[test]
    fn reads_segments_links_and_orders_like_python() {
        let work = temp_dir("read");
        let gfa = work.join("graph.gfa");
        fs::write(
            &gfa,
            concat!(
                "H\tVN:Z:1.0\n",
                "S\tseg1\t*\tLN:i:120\n",
                "S\tseg2\tACGT\n",
                "S\tseg3\t*\tLN:i:bad\n",
                "S\tseg2\tACGTAC\tLN:i:6\n",
                "L\tseg1\t+\tseg2\t+\t0M\n",
                "L\tseg2\t-\tseg3\t+\t0M\n",
                "L\tseg1\t+\tmissing\t+\t0M\n",
                "# comment\n",
            ),
        )
        .unwrap();
        let mut logs = Vec::new();
        let data = read_gfa(&gfa, &mut |message| logs.push(message.to_string())).unwrap();
        assert_eq!(data.segments, vec!["seg1", "seg2", "seg3"]);
        assert_eq!(data.lengths["seg1"], 120);
        assert_eq!(data.lengths["seg2"], 6);
        assert_eq!(data.lengths["seg3"], 0);
        assert_eq!(data.links.len(), 3);
        assert_eq!(logs, vec!["[GfaViz] 3 segment(s), 3 link(s)"]);

        let segments: Vec<String> = ["seg1", "seg2", "seg3", "seg4"]
            .iter()
            .map(|name| (*name).to_string())
            .collect();
        let links = vec![
            link("seg1", "+", "seg2", "+"),
            link("seg2", "+", "seg3", "+"),
            link("seg3", "+", "seg1", "-"),
        ];
        assert_eq!(
            order_segments(&segments, &links),
            vec!["seg1", "seg2", "seg3", "seg4"]
        );
        assert_eq!(format_thousands(1234567), "1,234,567");
        assert_eq!(format_thousands(-1234), "-1,234");
        assert_eq!(format_thousands(0), "0");
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn renders_gfa_with_python_dimensions_and_colors() {
        let work = temp_dir("render");
        let gfa = work.join("graph.gfa");
        fs::write(
            &gfa,
            concat!(
                "S\tseg1\t*\tLN:i:120\n",
                "S\tseg2\t*\tLN:i:80\n",
                "S\tseg3\tACGT\n",
                "L\tseg1\t+\tseg2\t+\t0M\n",
                "L\tseg2\t-\tseg3\t+\t0M\n",
                "L\tseg1\t+\tmissing\t+\t0M\n",
                "L\tseg3\t+\tseg1\t-\t0M\n",
            ),
        )
        .unwrap();
        let output = work.join("graph.png");
        let mut logs = Vec::new();
        let stats = gfa_viz(&gfa, &output, 2, "GFA Viz", 150.0, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.segments, 3);
        assert_eq!(stats.links, 4);
        assert_eq!(stats.rows, 2);
        assert_eq!(stats.out_path, output.display().to_string());
        assert_eq!(png_dimensions(&output), (900, 555));
        assert_eq!(
            logs,
            vec![
                "[GfaViz] 3 segment(s), 4 link(s)".to_string(),
                "[GfaViz] 3 link(s) drawn".to_string(),
                format!("[GfaViz] Wrote {}", output.display()),
            ]
        );

        let wide = work.join("wide.png");
        let stats = gfa_viz(&gfa, &wide, 8, "GFA Viz", 150.0, &mut |_| {}).unwrap();
        assert_eq!(stats.rows, 1);
        assert_eq!(png_dimensions(&wide), (1620, 390));

        let zero = work.join("zero.png");
        let stats = gfa_viz(&gfa, &zero, 0, "", 150.0, &mut |_| {}).unwrap();
        assert_eq!(stats.rows, 3);
        assert_eq!(png_dimensions(&zero), (900, 720));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn reports_gfa_errors_and_resolves_default_output() {
        let work = temp_dir("errors");
        let missing = work.join("missing.gfa");
        let output = work.join("out.png");
        let error = gfa_viz(&missing, &output, 8, "GFA Viz", 150.0, &mut |_| {}).unwrap_err();
        assert_eq!(error, format!("GFA file not found: {}", missing.display()));

        let empty = work.join("empty.gfa");
        fs::write(&empty, "L\tseg1\t+\tseg2\t+\t0M\n").unwrap();
        let error = gfa_viz(&empty, &output, 8, "GFA Viz", 150.0, &mut |_| {}).unwrap_err();
        assert_eq!(error, "No S (segment) lines were found in the GFA file.");

        let input = Path::new("/data/assembly.gfa");
        assert_eq!(resolve_output(input, ""), PathBuf::from("/data/GFAViz.png"));
        assert_eq!(
            resolve_output(input, "/tmp/custom"),
            PathBuf::from("/tmp/custom.png")
        );
        assert_eq!(
            resolve_output(input, "/tmp/custom.PNG"),
            PathBuf::from("/tmp/custom.PNG")
        );
        let _ = fs::remove_dir_all(work);
    }
}
