use std::collections::BTreeMap;
use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};
use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::upset_plot::read_sets;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[Venn]";
const GRID: usize = 320;
const FOUR_C: f64 = 0.45;
const FOUR_A: f64 = 1.2;
const FOUR_B: f64 = 0.55;
const FOUR_SPAN: f64 = 2.0;
const PALETTE: [(f64, f64, f64); 5] = [
    (
        0x1c as f64 / 255.0,
        0x71 as f64 / 255.0,
        0xd8 as f64 / 255.0,
    ),
    (
        0xe0 as f64 / 255.0,
        0x1b as f64 / 255.0,
        0x24 as f64 / 255.0,
    ),
    (
        0x2e as f64 / 255.0,
        0xc2 as f64 / 255.0,
        0x7e as f64 / 255.0,
    ),
    (
        0xe5 as f64 / 255.0,
        0xa5 as f64 / 255.0,
        0x0a as f64 / 255.0,
    ),
    (
        0x91 as f64 / 255.0,
        0x41 as f64 / 255.0,
        0xac as f64 / 255.0,
    ),
];
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const WHITE: (f64, f64, f64) = (1.0, 1.0, 1.0);

#[derive(Debug, Clone)]
pub(crate) struct VennStats {
    pub out_path: String,
    pub sets: usize,
    pub ids: usize,
    pub regions: usize,
}

struct TextMetrics {
    width: f64,
    height: f64,
    y_bearing: f64,
}

struct VennLabel {
    x: f64,
    y: f64,
    text: String,
}

fn measure_text(context: &Context, value: &str, family: &str, size: f64) -> TextMetrics {
    let _ = context.save();
    context.select_font_face(family, FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    let metrics = context
        .text_extents(value)
        .map(|extents| TextMetrics {
            width: extents.x_advance(),
            height: extents.height(),
            y_bearing: extents.y_bearing(),
        })
        .unwrap_or(TextMetrics {
            width: 0.0,
            height: size,
            y_bearing: -size,
        });
    let _ = context.restore();
    metrics
}

fn draw_text(
    context: &Context,
    value: &str,
    x: f64,
    baseline: f64,
    size: f64,
    align_center: bool,
    color: (f64, f64, f64),
) {
    let _ = context.save();
    context.select_font_face("Sans", FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let advance = context
        .text_extents(value)
        .map(|value| value.x_advance())
        .unwrap_or(0.0);
    let start = if align_center { x - advance / 2.0 } else { x };
    context.move_to(start, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

fn draw_centered_text(
    context: &Context,
    value: &str,
    x: f64,
    center_y: f64,
    size: f64,
    color: (f64, f64, f64),
) {
    let metrics = measure_text(context, value, "Sans", size);
    let baseline = center_y - metrics.y_bearing - metrics.height / 2.0;
    draw_text(context, value, x, baseline, size, true, color);
}

fn draw_rounded_rectangle(
    context: &Context,
    x0: f64,
    y0: f64,
    x1: f64,
    y1: f64,
    radius: f64,
    color: (f64, f64, f64),
    alpha: f64,
) {
    let radius = radius
        .min((x1 - x0).abs() / 2.0)
        .min((y1 - y0).abs() / 2.0)
        .max(0.0);
    let right = x0.max(x1);
    let left = x0.min(x1);
    let top = y0.min(y1);
    let bottom = y0.max(y1);
    context.new_sub_path();
    context.arc(
        right - radius,
        top + radius,
        radius,
        -std::f64::consts::FRAC_PI_2,
        0.0,
    );
    context.arc(
        right - radius,
        bottom - radius,
        radius,
        0.0,
        std::f64::consts::FRAC_PI_2,
    );
    context.arc(
        left + radius,
        bottom - radius,
        radius,
        std::f64::consts::FRAC_PI_2,
        std::f64::consts::PI,
    );
    context.arc(
        left + radius,
        top + radius,
        radius,
        std::f64::consts::PI,
        1.5 * std::f64::consts::PI,
    );
    context.close_path();
    context.set_source_rgba(color.0, color.1, color.2, alpha);
    let _ = context.fill();
}

fn grid_values(start: f64, end: f64, count: usize) -> Vec<f64> {
    let divisor = count.saturating_sub(1).max(1) as f64;
    let step = (end - start) / divisor;
    let mut values: Vec<f64> = (0..count)
        .map(|index| start + index as f64 * step)
        .collect();
    if let Some(last) = values.last_mut() {
        *last = end;
    }
    values
}

fn three_circle_geometry(count: usize) -> Vec<(f64, f64, f64)> {
    if count == 2 {
        vec![(-0.45, 0.0, 0.75), (0.45, 0.0, 0.75)]
    } else {
        let radius = 0.52;
        let mut circles = Vec::new();
        for index in 0..3 {
            let angle =
                std::f64::consts::FRAC_PI_2 + 2.0 * std::f64::consts::PI * index as f64 / 3.0;
            circles.push((
                radius * angle.cos() * 1.15,
                radius * angle.sin() * 1.15,
                0.72,
            ));
        }
        circles
    }
}

fn four_ellipses() -> Vec<(f64, f64, f64)> {
    vec![
        (-FOUR_C, -FOUR_C, 45.0),
        (FOUR_C, -FOUR_C, -45.0),
        (-FOUR_C, FOUR_C, -45.0),
        (FOUR_C, FOUR_C, 45.0),
    ]
}

fn centroids_from_circles(circles: &[(f64, f64, f64)]) -> BTreeMap<u32, (f64, f64)> {
    let xs = grid_values(-2.0, 2.0, GRID);
    let ys = grid_values(-2.0, 2.0, GRID);
    let mut sums = vec![(0.0_f64, 0.0_f64, 0usize); 1 << circles.len()];
    for y in &ys {
        for x in &xs {
            let mut bits = 0usize;
            for (index, (cx, cy, radius)) in circles.iter().enumerate() {
                let dx = x - cx;
                let dy = y - cy;
                if dx * dx + dy * dy <= radius * radius {
                    bits |= 1 << index;
                }
            }
            if bits != 0 {
                let entry = &mut sums[bits];
                entry.0 += x;
                entry.1 += y;
                entry.2 += 1;
            }
        }
    }
    let mut centroids = BTreeMap::new();
    for mask in 1..(1 << circles.len()) {
        let (sum_x, sum_y, count) = sums[mask];
        if count > 0 {
            centroids.insert(mask as u32, (sum_x / count as f64, sum_y / count as f64));
        }
    }
    centroids
}

fn centroids_from_four_ellipses() -> BTreeMap<u32, (f64, f64)> {
    let xs = grid_values(-FOUR_SPAN, FOUR_SPAN, GRID);
    let ys = grid_values(-FOUR_SPAN, FOUR_SPAN, GRID);
    let ellipses = four_ellipses();
    let mut sums = vec![(0.0_f64, 0.0_f64, 0usize); 16];
    for y in &ys {
        for x in &xs {
            let mut bits = 0usize;
            for (index, (cx, cy, degrees)) in ellipses.iter().enumerate() {
                let theta = degrees.to_radians();
                let dx = x - cx;
                let dy = y - cy;
                let u = dx * theta.cos() + dy * theta.sin();
                let v = -dx * theta.sin() + dy * theta.cos();
                if (u / FOUR_A).powi(2) + (v / FOUR_B).powi(2) <= 1.0 {
                    bits |= 1 << index;
                }
            }
            if bits != 0 {
                let entry = &mut sums[bits];
                entry.0 += x;
                entry.1 += y;
                entry.2 += 1;
            }
        }
    }
    let mut centroids = BTreeMap::new();
    for mask in 1..16 {
        let (sum_x, sum_y, count) = sums[mask];
        if count > 0 {
            centroids.insert(mask as u32, (sum_x / count as f64, sum_y / count as f64));
        }
    }
    centroids
}

fn repulse_labels(labels: &mut [VennLabel]) {
    for _ in 0..80 {
        for first in 0..labels.len() {
            for second in (first + 1)..labels.len() {
                let mut dx = labels[second].x - labels[first].x;
                let mut dy = labels[second].y - labels[first].y;
                let mut distance = (dx * dx + dy * dy).sqrt();
                if distance >= 0.16 {
                    continue;
                }
                if distance < 1e-6 {
                    dx = 0.01;
                    dy = 0.01;
                    distance = 0.0141;
                }
                let push = (0.16 - distance) / 2.0;
                let ux = dx / distance;
                let uy = dy / distance;
                labels[first].x -= ux * push;
                labels[first].y -= uy * push;
                labels[second].x += ux * push;
                labels[second].y += uy * push;
            }
        }
    }
}

fn fill_ellipse_patch(
    context: &Context,
    cx: f64,
    cy: f64,
    a: f64,
    b: f64,
    degrees: f64,
    map_x: &impl Fn(f64) -> f64,
    map_y: &impl Fn(f64) -> f64,
    color: (f64, f64, f64),
    alpha: f64,
) {
    let theta = degrees.to_radians();
    let cos_theta = theta.cos();
    let sin_theta = theta.sin();
    const SEGMENTS: usize = 160;
    for index in 0..=SEGMENTS {
        let angle = 2.0 * std::f64::consts::PI * index as f64 / SEGMENTS as f64;
        let local_x = a * angle.cos();
        let local_y = b * angle.sin();
        let x = cx + local_x * cos_theta - local_y * sin_theta;
        let y = cy + local_x * sin_theta + local_y * cos_theta;
        let screen_x = map_x(x);
        let screen_y = map_y(y);
        if index == 0 {
            context.move_to(screen_x, screen_y);
        } else {
            context.line_to(screen_x, screen_y);
        }
    }
    context.close_path();
    context.set_source_rgba(color.0, color.1, color.2, alpha);
    let _ = context.fill_preserve();
    context.set_source_rgba(color.0, color.1, color.2, alpha);
    context.set_line_width(1.5 * PT_TO_PX);
    let _ = context.stroke();
}

fn render_venn_png(
    set_count: usize,
    region_counts: &BTreeMap<u32, usize>,
    title: &str,
    out_png: &Path,
) -> Result<(), String> {
    let width = (6.4 * DPI).round() as i32;
    let height = (6.0 * DPI).round() as i32;
    let title_size = 12.0 * PT_TO_PX;
    let label_size = 8.0 * PT_TO_PX;
    let title_pad = 6.0 * PT_TO_PX;
    let figure_pad = 0.15 * DPI;

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_metrics = if title.is_empty() {
        None
    } else {
        Some(measure_text(&scratch, title, "Sans", title_size))
    };
    drop(scratch);
    drop(scratch_surface);
    let title_area = title_metrics
        .as_ref()
        .map(|metrics| title_pad + (-metrics.y_bearing))
        .unwrap_or(0.0);
    let available_width = width as f64 - 2.0 * figure_pad;
    let height_available = height as f64 - 2.0 * figure_pad - title_area;
    let axes_side = available_width.min(height_available).max(1.0);
    let axes_left = (width as f64 - axes_side) / 2.0;
    let axes_top = figure_pad + title_area;
    let axes_bottom = axes_top + axes_side;
    let map_x = |value: f64| axes_left + (value + 2.0) / 4.0 * axes_side;
    let map_y = |value: f64| axes_bottom - (value + 2.0) / 4.0 * axes_side;

    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    if set_count <= 3 {
        let circles = three_circle_geometry(set_count);
        for (index, (cx, cy, radius)) in circles.iter().enumerate() {
            let color = PALETTE[index];
            let center_x = map_x(*cx);
            let center_y = map_y(*cy);
            let pixel_radius = radius / 4.0 * axes_side;
            let _ = context.save();
            context.arc(
                center_x,
                center_y,
                pixel_radius,
                0.0,
                2.0 * std::f64::consts::PI,
            );
            context.set_source_rgba(color.0, color.1, color.2, 0.28);
            let _ = context.fill_preserve();
            context.set_source_rgba(color.0, color.1, color.2, 0.28);
            context.set_line_width(1.5 * PT_TO_PX);
            let _ = context.stroke();
            let _ = context.restore();
        }
    } else {
        for (index, (cx, cy, degrees)) in four_ellipses().iter().enumerate() {
            fill_ellipse_patch(
                &context,
                *cx,
                *cy,
                FOUR_A,
                FOUR_B,
                *degrees,
                &map_x,
                &map_y,
                PALETTE[index],
                0.24,
            );
        }
    }

    let centroids = if set_count <= 3 {
        centroids_from_circles(&three_circle_geometry(set_count))
    } else {
        centroids_from_four_ellipses()
    };
    let mut labels: Vec<VennLabel> = Vec::new();
    for (mask, count) in region_counts {
        if *mask == 0 {
            continue;
        }
        if let Some(position) = centroids.get(mask) {
            labels.push(VennLabel {
                x: position.0,
                y: position.1,
                text: count.to_string(),
            });
        }
    }
    repulse_labels(&mut labels);
    let box_pad = 0.12 * label_size;
    for label in &labels {
        let x = map_x(label.x);
        let y = map_y(label.y);
        let metrics = measure_text(&context, &label.text, "Sans", label_size);
        let left = x - metrics.width / 2.0 - box_pad;
        let right = x + metrics.width / 2.0 + box_pad;
        let top = y - metrics.height / 2.0 - box_pad;
        let bottom = y + metrics.height / 2.0 + box_pad;
        draw_rounded_rectangle(&context, left, top, right, bottom, box_pad, WHITE, 0.9);
        draw_centered_text(&context, &label.text, x, y, label_size, BLACK);
    }

    if let Some(metrics) = title_metrics.as_ref() {
        let center_x = axes_left + axes_side / 2.0;
        let baseline = axes_top - title_pad;
        draw_text(&context, title, center_x, baseline, title_size, true, BLACK);
        let _ = metrics;
    }

    drop(context);
    surface.flush();
    let mut file = File::create(out_png).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())?;
    Ok(())
}

pub(crate) fn venn_diagram(
    input_path: &Path,
    out_png: &Path,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<VennStats, String> {
    if !input_path.is_file() {
        return Err(format!("Input file not found: {}", input_path.display()));
    }
    let named_sets = read_sets(input_path, log)?;
    let set_count = named_sets.len();
    if set_count < 2 {
        return Err("A Venn diagram needs at least two sets.".to_string());
    }
    if set_count > 4 {
        return Err(
            "Venn diagrams are drawn for two to four sets; for five or more sets use UpSet Plot (Up to Any Sets)."
                .to_string(),
        );
    }
    let mut membership: BTreeMap<String, u32> = BTreeMap::new();
    for (index, (_name, members)) in named_sets.iter().enumerate() {
        for identifier in members {
            *membership.entry(identifier.clone()).or_insert(0) |= 1u32 << index;
        }
    }
    let mut region_counts: BTreeMap<u32, usize> = BTreeMap::new();
    for mask in membership.values() {
        *region_counts.entry(*mask).or_insert(0) += 1;
    }
    render_venn_png(set_count, &region_counts, title, out_png)?;
    let stats = VennStats {
        out_path: out_png.to_string_lossy().into_owned(),
        sets: set_count,
        ids: membership.len(),
        regions: region_counts.len(),
    };
    log(&format!(
        "{PREFIX} {} sets, {} unique IDs, {} region(s)",
        stats.sets, stats.ids, stats.regions
    ));
    log(&format!("{PREFIX} Wrote {}", stats.out_path));
    Ok(stats)
}

fn resolve_output_path(input: &Path, output: &str) -> PathBuf {
    let output = output.trim();
    let mut path = if output.is_empty() || Path::new(output).is_dir() {
        let directory = if output.is_empty() {
            input
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .unwrap_or_else(|| Path::new("."))
        } else {
            Path::new(output)
        };
        directory.join("VennDiagram.png")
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
        .ok_or_else(|| format!("Venn Diagram page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_button = widget::<gtk::Button>(builder, "input_btn")?;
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
        "Select Set File",
    );
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        true,
        "Save Venn Diagram PNG",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let path_text = input_entry.text().trim().to_string();
        if path_text.is_empty() || !Path::new(&path_text).is_file() {
            append_log(&log_view, &format!("{PREFIX} Error: select a set file."));
            return;
        }
        let input_path = PathBuf::from(&path_text);
        let output_path = resolve_output_path(&input_path, &output_entry.text());
        let title = title_entry.text().trim().to_string();
        append_log(&log_view, &format!("{PREFIX} Drawing {path_text} ..."));

        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                venn_diagram(&input_path, &output_path, &title, &mut emit)
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_for_done,
                        &format!(
                            "# Venn Diagram\nSets: {}\nIDs: {}\nRegions: {}\nOutput: {}\n",
                            stats.sets, stats.ids, stats.regions, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# Venn Diagram\n\nError:\n{error}\n"),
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
    use std::fs;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-venn-{}-{}-{}",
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

    fn two_set_fixture(work: &Path) -> PathBuf {
        let path = work.join("sets.txt");
        fs::write(&path, "#A\na\nb\nc\n#B\nb\nc\nd\n").unwrap();
        path
    }

    fn four_set_fixture(work: &Path) -> PathBuf {
        let path = work.join("four.txt");
        let mut text = String::new();
        for index in 0..4 {
            text.push_str(&format!("#{}\n", ["A", "B", "C", "D"][index]));
            for mask in 1..16 {
                if mask & (1 << index) != 0 {
                    text.push_str(&format!("m{mask}\n"));
                }
            }
        }
        fs::write(&path, text).unwrap();
        path
    }

    #[test]
    fn geometries_and_centroids_match_python() {
        let two = three_circle_geometry(2);
        assert_eq!(two, vec![(-0.45, 0.0, 0.75), (0.45, 0.0, 0.75)]);
        let two_centroids = centroids_from_circles(&two);
        let mask_one = two_centroids.get(&1).unwrap();
        assert!((mask_one.0 - -0.629002).abs() < 1e-4);
        assert!(mask_one.1.abs() < 1e-4);
        assert!(two_centroids.get(&3).unwrap().0.abs() < 1e-4);

        let three = three_circle_geometry(3);
        assert_eq!(three.len(), 3);
        assert!((three[0].1 - 0.598).abs() < 1e-9);
        assert!(centroids_from_circles(&three).len() == 7);

        let four = centroids_from_four_ellipses();
        assert_eq!(four.len(), 15);
        let mask6 = four.get(&6).unwrap();
        assert!(mask6.0.abs() < 1e-4 && mask6.1.abs() < 1e-4);
        let mask7 = four.get(&7).unwrap();
        assert!((mask7.0 - -0.121308).abs() < 1e-4);
        assert!((mask7.1 - -0.121308).abs() < 1e-4);
    }

    #[test]
    fn validation_matches_python() {
        let work = temp_dir("validate");
        let two = two_set_fixture(&work);
        let output = work.join("out.png");
        assert!(
            venn_diagram(
                &work.join("missing.txt"),
                &output,
                "Venn Diagram",
                &mut |_| {},
            )
            .unwrap_err()
            .starts_with("Input file not found: ")
        );
        let one = work.join("one.txt");
        fs::write(&one, "#A\na\n").unwrap();
        assert_eq!(
            venn_diagram(&one, &output, "Venn Diagram", &mut |_| {}).unwrap_err(),
            "A Venn diagram needs at least two sets."
        );
        let five = work.join("five.txt");
        fs::write(&five, "#A\na\n#B\nb\n#C\nc\n#D\nd\n#E\ne\n").unwrap();
        assert_eq!(
            venn_diagram(&five, &output, "Venn Diagram", &mut |_| {}).unwrap_err(),
            "Venn diagrams are drawn for two to four sets; for five or more sets use UpSet Plot (Up to Any Sets)."
        );
        assert_eq!(resolve_output_path(&two, ""), work.join("VennDiagram.png"));
        assert_eq!(
            resolve_output_path(&two, &work.to_string_lossy()),
            work.join("VennDiagram.png")
        );
        assert_eq!(
            resolve_output_path(&two, &work.join("custom").to_string_lossy()),
            work.join("custom.png")
        );
        assert_eq!(
            resolve_output_path(&two, &work.join("custom.PNG").to_string_lossy()),
            work.join("custom.PNG")
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn two_three_and_four_sets_report_and_widen_the_figure() {
        let work = temp_dir("plot");
        let two = two_set_fixture(&work);
        let output = work.join("two.png");
        let mut logs = Vec::new();
        let stats = venn_diagram(&two, &output, "Venn Diagram", &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.sets, 2);
        assert_eq!(stats.ids, 4);
        assert_eq!(stats.regions, 3);
        assert_eq!(
            logs,
            vec![
                "[Venn] 2 sets, 4 unique IDs, 3 region(s)".to_string(),
                format!("[Venn] Wrote {}", output.display()),
            ]
        );
        assert_eq!(png_dimensions(&output), (960, 900));

        let three = work.join("three.txt");
        fs::write(&three, "#A\na\nd\ne\ng\n#B\nb\nd\nf\ng\n#C\nc\ne\nf\ng\n").unwrap();
        let three_output = work.join("three.png");
        let stats = venn_diagram(&three, &three_output, "Venn Diagram", &mut |_| {}).unwrap();
        assert_eq!(stats.sets, 3);
        assert_eq!(stats.ids, 7);
        assert_eq!(stats.regions, 7);
        assert_eq!(png_dimensions(&three_output), (960, 900));

        let four = four_set_fixture(&work);
        let four_output = work.join("four.png");
        let stats = venn_diagram(&four, &four_output, "Venn Diagram", &mut |_| {}).unwrap();
        assert_eq!(stats.sets, 4);
        assert_eq!(stats.ids, 15);
        assert_eq!(stats.regions, 15);
        assert_eq!(png_dimensions(&four_output), (960, 900));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn duplicate_set_names_use_the_upset_log_prefix() {
        let work = temp_dir("duplicate");
        let input = work.join("duplicate.txt");
        fs::write(&input, "#A\na\n#B\nb\n#A\nc\n").unwrap();
        let output = work.join("out.png");
        let mut logs = Vec::new();
        let stats = venn_diagram(&input, &output, "Venn Diagram", &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.sets, 2);
        assert_eq!(stats.ids, 3);
        assert_eq!(stats.regions, 2);
        assert_eq!(
            logs,
            vec![
                "[UpSet] Duplicate set name 'A' merged.".to_string(),
                "[Venn] 2 sets, 3 unique IDs, 2 region(s)".to_string(),
                format!("[Venn] Wrote {}", output.display()),
            ]
        );
        let _ = fs::remove_dir_all(work);
    }
}
