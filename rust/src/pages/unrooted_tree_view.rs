use std::f64::consts::PI;
use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};
use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;
use super::simple_tree_view::{Tree, ladderize, parse_newick};

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[UnrootedTree]";
const TREE_COLOR: (f64, f64, f64) = (0.2, 0.2, 0.2);
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);

#[derive(Clone, Debug)]
struct RadialNode {
    name: Option<String>,
    branch_length: Option<f64>,
    depth: f64,
    angle: f64,
    children: Vec<usize>,
    leaf_count: usize,
}

#[derive(Debug, Clone)]
pub(crate) struct UnrootedTreeStats {
    pub out_path: String,
    pub leaves: usize,
}

fn build_radial_nodes(tree: &Tree, nodes: &mut Vec<RadialNode>) -> usize {
    let index = nodes.len();
    nodes.push(RadialNode {
        name: tree.name.clone(),
        branch_length: tree.branch_length,
        depth: 0.0,
        angle: 0.0,
        children: Vec::new(),
        leaf_count: 0,
    });
    if tree.children.is_empty() {
        nodes[index].leaf_count = 1;
    } else {
        let children: Vec<usize> = tree
            .children
            .iter()
            .map(|child| build_radial_nodes(child, nodes))
            .collect();
        let leaf_count = children.iter().map(|child| nodes[*child].leaf_count).sum();
        nodes[index].children = children;
        nodes[index].leaf_count = leaf_count;
    }
    index
}

fn assign_depths(node: usize, nodes: &mut [RadialNode], use_units: bool) {
    let children = nodes[node].children.clone();
    let parent_depth = nodes[node].depth;
    for child in children {
        let increment = if use_units {
            1.0
        } else {
            nodes[child].branch_length.unwrap_or(0.0)
        };
        nodes[child].depth = parent_depth + increment;
        assign_depths(child, nodes, use_units);
    }
}

fn assign_angles(node: usize, nodes: &mut [RadialNode], start: f64, end: f64) {
    if nodes[node].children.is_empty() {
        nodes[node].angle = (start + end) / 2.0;
        return;
    }
    let children = nodes[node].children.clone();
    let total = nodes[node].leaf_count as f64;
    let mut cursor = start;
    for child in children.iter().copied() {
        let span = (end - start) * nodes[child].leaf_count as f64 / total;
        assign_angles(child, nodes, cursor, cursor + span);
        cursor += span;
    }
    let average = children
        .iter()
        .map(|child| nodes[*child].angle)
        .sum::<f64>()
        / children.len() as f64;
    nodes[node].angle = average;
}

fn line_extents(nodes: &[RadialNode]) -> Option<(f64, f64, f64, f64)> {
    let mut min_x = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    let mut has_edge = false;
    for node in nodes {
        for child_id in &node.children {
            let child = &nodes[*child_id];
            for (depth, angle) in [(node.depth, node.angle), (child.depth, child.angle)] {
                let x = depth * angle.cos();
                let y = depth * angle.sin();
                min_x = min_x.min(x);
                max_x = max_x.max(x);
                min_y = min_y.min(y);
                max_y = max_y.max(y);
            }
            has_edge = true;
        }
    }
    has_edge.then_some((min_x, max_x, min_y, max_y))
}

struct TextMetrics {
    width: f64,
    height: f64,
    y_bearing: f64,
}

enum TextAlign {
    Left,
    Center,
    Right,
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
    family: &str,
    size: f64,
    align: TextAlign,
    color: (f64, f64, f64),
) {
    let _ = context.save();
    context.select_font_face(family, FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let advance = context
        .text_extents(value)
        .map(|value| value.x_advance())
        .unwrap_or(0.0);
    let start = match align {
        TextAlign::Left => x,
        TextAlign::Center => x - advance / 2.0,
        TextAlign::Right => x - advance,
    };
    context.move_to(start, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

fn draw_leaf_text(
    context: &Context,
    value: &str,
    x: f64,
    center_y: f64,
    left_aligned: bool,
    color: (f64, f64, f64),
) {
    let metrics = measure_text(context, value, "Sans", 7.0 * PT_TO_PX);
    let baseline = center_y - metrics.y_bearing - metrics.height / 2.0;
    draw_text(
        context,
        value,
        x,
        baseline,
        "Sans",
        7.0 * PT_TO_PX,
        if left_aligned {
            TextAlign::Left
        } else {
            TextAlign::Right
        },
        color,
    );
}

fn render_unrooted_tree_png(
    tree: &Tree,
    out_png: &Path,
    use_branch_lengths: bool,
    show_labels: bool,
    title: &str,
) -> Result<usize, String> {
    let mut nodes = Vec::new();
    let root = build_radial_nodes(tree, &mut nodes);
    let root_depth = tree.branch_length.unwrap_or(0.0);
    nodes[root].depth = root_depth;
    if use_branch_lengths {
        assign_depths(root, &mut nodes, false);
        let max_depth = nodes
            .iter()
            .map(|node| node.depth)
            .fold(f64::NEG_INFINITY, f64::max);
        if max_depth == 0.0 {
            nodes[root].depth = root_depth;
            assign_depths(root, &mut nodes, true);
        }
    } else {
        assign_depths(root, &mut nodes, true);
    }
    assign_angles(root, &mut nodes, 0.0, 2.0 * PI);
    let leaves = nodes[root].leaf_count;

    let (xlim_min, xlim_max, ylim_min, ylim_max) = match line_extents(&nodes) {
        Some((min_x, max_x, min_y, max_y)) => {
            let span_x = max_x - min_x;
            let span_y = max_y - min_y;
            // Matplotlib's zero-span autoscaling collapses the axis; keep a
            // finite unit-width view for degenerate radial trees.
            let margin_x = if span_x == 0.0 { 0.5 } else { 0.05 * span_x };
            let margin_y = if span_y == 0.0 { 0.5 } else { 0.05 * span_y };
            (
                min_x - margin_x,
                max_x + margin_x,
                min_y - margin_y,
                max_y + margin_y,
            )
        }
        None => (0.0, 1.0, 0.0, 1.0),
    };
    let data_width = (xlim_max - xlim_min).max(1e-12);
    let data_height = (ylim_max - ylim_min).max(1e-12);

    let title_size = 12.0 * PT_TO_PX;
    let label_size = 7.0 * PT_TO_PX;
    let title_pad = 6.0 * PT_TO_PX;
    let tight_pad = 1.08 * 10.0 * PT_TO_PX;
    let save_pad = 0.1 * DPI;

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_metrics = if title.is_empty() {
        None
    } else {
        Some(measure_text(&scratch, title, "Sans", title_size))
    };
    let title_area = title_metrics
        .as_ref()
        .map(|metrics| title_pad + (-metrics.y_bearing))
        .unwrap_or(0.0);
    let figure_size = 8.0 * DPI;
    let available_width = figure_size - 2.0 * tight_pad;
    let available_height = (figure_size - 2.0 * tight_pad - title_area).max(1.0);
    let scale = (available_width / data_width)
        .min(available_height / data_height)
        .max(1e-9);
    let axes_width = data_width * scale;
    let axes_height = data_height * scale;
    let map_x = |value: f64| (value - xlim_min) / data_width * axes_width;
    let map_y = |value: f64| (ylim_max - value) / data_height * axes_height;

    let mut content_left = 0.0_f64;
    let mut content_right = axes_width;
    let mut content_top = 0.0_f64;
    let mut content_bottom = axes_height;
    if let Some(metrics) = title_metrics.as_ref() {
        let center = axes_width / 2.0;
        content_left = content_left.min(center - metrics.width / 2.0);
        content_right = content_right.max(center + metrics.width / 2.0);
        content_top = content_top.min(-title_pad + metrics.y_bearing);
    }
    if show_labels {
        for node in nodes.iter().filter(|node| node.children.is_empty()) {
            let Some(name) = node.name.as_ref() else {
                continue;
            };
            if name.is_empty() {
                continue;
            }
            let metrics = measure_text(&scratch, name, "Sans", label_size);
            let radius = node.depth * 1.04;
            let x = radius * node.angle.cos();
            let y = radius * node.angle.sin();
            let anchor_x = map_x(x);
            let center_y = map_y(y);
            if node.angle.cos() >= 0.0 {
                content_left = content_left.min(anchor_x);
                content_right = content_right.max(anchor_x + metrics.width);
            } else {
                content_left = content_left.min(anchor_x - metrics.width);
                content_right = content_right.max(anchor_x);
            }
            content_top = content_top.min(center_y - metrics.height / 2.0);
            content_bottom = content_bottom.max(center_y + metrics.height / 2.0);
        }
    }
    drop(scratch);
    drop(scratch_surface);

    let final_width = (content_right - content_left + 2.0 * save_pad)
        .round()
        .max(1.0) as i32;
    let final_height = (content_bottom - content_top + 2.0 * save_pad)
        .round()
        .max(1.0) as i32;
    let shift_x = -content_left + save_pad;
    let shift_y = -content_top + save_pad;

    let surface = ImageSurface::create(Format::ARgb32, final_width, final_height)
        .map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    context.set_source_rgb(TREE_COLOR.0, TREE_COLOR.1, TREE_COLOR.2);
    context.set_line_width(1.0 * PT_TO_PX);
    for node in &nodes {
        for child_id in &node.children {
            let child = &nodes[*child_id];
            let x1 = map_x(node.depth * node.angle.cos()) + shift_x;
            let y1 = map_y(node.depth * node.angle.sin()) + shift_y;
            let x2 = map_x(child.depth * child.angle.cos()) + shift_x;
            let y2 = map_y(child.depth * child.angle.sin()) + shift_y;
            context.move_to(x1, y1);
            context.line_to(x2, y2);
            let _ = context.stroke();
        }
    }

    if show_labels {
        for node in nodes.iter().filter(|node| node.children.is_empty()) {
            let Some(name) = node.name.as_ref() else {
                continue;
            };
            if name.is_empty() {
                continue;
            }
            let radius = node.depth * 1.04;
            let x = radius * node.angle.cos();
            let y = radius * node.angle.sin();
            draw_leaf_text(
                &context,
                name,
                map_x(x) + shift_x,
                map_y(y) + shift_y,
                node.angle.cos() >= 0.0,
                BLACK,
            );
        }
    }

    if let Some(metrics) = title_metrics.as_ref() {
        draw_text(
            &context,
            title,
            axes_width / 2.0 + shift_x,
            shift_y - title_pad,
            "Sans",
            title_size,
            TextAlign::Center,
            BLACK,
        );
        let _ = metrics;
    }

    drop(context);
    surface.flush();
    let mut file = File::create(out_png).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())?;
    Ok(leaves)
}

pub(crate) fn unrooted_tree_view(
    newick_path: &Path,
    out_png: &Path,
    use_branch_lengths: bool,
    ladderize_tree: bool,
    show_labels: bool,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<UnrootedTreeStats, String> {
    if !newick_path.is_file() {
        return Err(format!("Newick file not found: {}", newick_path.display()));
    }
    let bytes = fs::read(newick_path)
        .map_err(|error| format!("Could not parse the Newick tree: {error}"))?;
    let text = String::from_utf8_lossy(&bytes);
    let mut tree =
        parse_newick(&text).map_err(|error| format!("Could not parse the Newick tree: {error}"))?;
    if ladderize_tree {
        ladderize(&mut tree);
    }
    let leaves = render_unrooted_tree_png(&tree, out_png, use_branch_lengths, show_labels, title)?;
    let stats = UnrootedTreeStats {
        out_path: out_png.to_string_lossy().into_owned(),
        leaves,
    };
    log(&format!("{PREFIX} {leaves} leaf/leaves"));
    log(&format!("{PREFIX} Wrote {}", stats.out_path));
    Ok(stats)
}

fn resolve_output_path(newick: &Path, output: &str) -> PathBuf {
    let output = output.trim();
    let mut path = if output.is_empty() || Path::new(output).is_dir() {
        let directory = if output.is_empty() {
            newick
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .unwrap_or_else(|| Path::new("."))
        } else {
            Path::new(output)
        };
        directory.join("UnrootedTree.png")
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
        .ok_or_else(|| format!("Unrooted Tree Viz page is missing widget #{name}"))
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_button = widget::<gtk::Button>(builder, "input_btn")?;
    let branch_check = widget::<gtk::CheckButton>(builder, "branch_check")?;
    let ladderize_check = widget::<gtk::CheckButton>(builder, "ladderize_check")?;
    let labels_check = widget::<gtk::CheckButton>(builder, "labels_check")?;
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
        "Select Newick Tree",
    );
    bind_file_chooser(
        &output_button,
        &output_entry,
        window,
        true,
        "Save Unrooted Tree PNG",
    );
    add_drop_target(&input_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let path_text = input_entry.text().trim().to_string();
        if path_text.is_empty() || !Path::new(&path_text).is_file() {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: select a Newick tree file."),
            );
            return;
        }
        let newick_path = PathBuf::from(&path_text);
        let output_path = resolve_output_path(&newick_path, &output_entry.text());
        let title = title_entry.text().trim().to_string();
        let use_branch_lengths = branch_check.is_active();
        let ladderize_tree = ladderize_check.is_active();
        let show_labels = labels_check.is_active();
        append_log(&log_view, &format!("{PREFIX} Drawing {path_text} ..."));

        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                unrooted_tree_view(
                    &newick_path,
                    &output_path,
                    use_branch_lengths,
                    ladderize_tree,
                    show_labels,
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
                            "# Unrooted Tree Viz\nLeaves: {}\nOutput: {}\n",
                            stats.leaves, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# Unrooted Tree Viz\n\nError:\n{error}\n"),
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
            "gntools-rs-unrooted-{}-{}-{}",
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
        let path = work.join("tree.nwk");
        fs::write(&path, "((A:1,B:2):3,(C:2,D:1):1,E:4);").unwrap();
        path
    }

    fn close(left: f64, right: f64) -> bool {
        (left - right).abs() < 1e-9
    }

    #[test]
    fn radial_depths_and_angles_match_python() {
        let mut tree = parse_newick("((A:1,B:2):3,(C:2,D:1):1,E:4);").unwrap();
        ladderize(&mut tree);
        let mut nodes = Vec::new();
        let root = build_radial_nodes(&tree, &mut nodes);
        assert_eq!(root, 0);
        assert_eq!(nodes[root].leaf_count, 5);
        nodes[root].depth = 0.0;
        assign_depths(root, &mut nodes, false);
        assign_angles(root, &mut nodes, 0.0, 2.0 * PI);
        let leaf_angles: Vec<f64> = nodes
            .iter()
            .filter(|node| node.children.is_empty())
            .map(|node| node.angle)
            .collect();
        let expected = [PI / 5.0, 3.0 * PI / 5.0, PI, 7.0 * PI / 5.0, 9.0 * PI / 5.0];
        for (actual, expected) in leaf_angles.iter().zip(expected.iter()) {
            assert!(close(*actual, *expected));
        }
        assert!(close(nodes[root].angle, 13.0 * PI / 15.0));

        let mut unit_nodes = Vec::new();
        let unit_root = build_radial_nodes(&tree, &mut unit_nodes);
        unit_nodes[unit_root].depth = 0.0;
        assign_depths(unit_root, &mut unit_nodes, true);
        let leaf_depths: Vec<f64> = unit_nodes
            .iter()
            .filter(|node| node.children.is_empty())
            .map(|node| node.depth)
            .collect();
        assert_eq!(leaf_depths, vec![1.0, 2.0, 2.0, 2.0, 2.0]);
    }

    #[test]
    fn validation_and_output_paths_match_python() {
        let work = temp_dir("validate");
        let newick = fixture(&work);
        let output = work.join("out.png");
        assert!(
            unrooted_tree_view(
                &work.join("missing.nwk"),
                &output,
                true,
                true,
                true,
                "Unrooted Tree",
                &mut |_| {},
            )
            .unwrap_err()
            .starts_with("Newick file not found: ")
        );
        let invalid = work.join("invalid.nwk");
        fs::write(&invalid, "((A,B);").unwrap();
        assert_eq!(
            unrooted_tree_view(
                &invalid,
                &output,
                true,
                true,
                true,
                "Unrooted Tree",
                &mut |_| {},
            )
            .unwrap_err(),
            "Could not parse the Newick tree: Mismatch, 2 open vs 1 close parentheses."
        );
        assert_eq!(
            resolve_output_path(&newick, ""),
            work.join("UnrootedTree.png")
        );
        assert_eq!(
            resolve_output_path(&newick, &work.to_string_lossy()),
            work.join("UnrootedTree.png")
        );
        assert_eq!(
            resolve_output_path(&newick, &work.join("custom").to_string_lossy()),
            work.join("custom.png")
        );
        assert_eq!(
            resolve_output_path(&newick, &work.join("custom.PNG").to_string_lossy()),
            work.join("custom.PNG")
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn branch_and_cladogram_trees_report_and_write_png() {
        let work = temp_dir("plot");
        let newick = fixture(&work);
        let output = work.join("tree.png");
        let mut logs = Vec::new();
        let stats = unrooted_tree_view(
            &newick,
            &output,
            true,
            true,
            true,
            "Unrooted Tree",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.leaves, 5);
        assert_eq!(stats.out_path, output.to_string_lossy());
        assert_eq!(
            logs,
            vec![
                format!("{PREFIX} 5 leaf/leaves"),
                format!("{PREFIX} Wrote {}", output.display()),
            ]
        );
        assert_eq!(png_dimensions(&output), (1185, 994));

        let cladogram = work.join("clado.png");
        let stats = unrooted_tree_view(
            &newick,
            &cladogram,
            false,
            true,
            true,
            "Unrooted Tree",
            &mut |_| {},
        )
        .unwrap();
        assert_eq!(stats.leaves, 5);
        assert_eq!(png_dimensions(&cladogram), (1099, 1185));

        let branchless = work.join("branchless.nwk");
        fs::write(&branchless, "((A,B),(C,D),E);").unwrap();
        let fallback = work.join("fallback.png");
        let stats = unrooted_tree_view(
            &branchless,
            &fallback,
            true,
            false,
            false,
            "Unrooted Tree",
            &mut |_| {},
        )
        .unwrap();
        assert_eq!(stats.leaves, 5);
        assert!(fallback.is_file());
        let _ = fs::remove_dir_all(work);
    }
}
