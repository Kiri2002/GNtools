use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::file_chooser::{self, ChooserMode};
use super::simple_tree_view::{Tree, ladderize, parse_newick};

const PREFIX: &str = "[TreeAnnotation]";
const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const BASE_WIDTH_IN: f64 = 11.0;
const MAX_FIGURE_WIDTH: f64 = 6_000.0;
const MAX_FIGURE_HEIGHT: f64 = 12_000.0;
const LEFT_MARGIN: f64 = 40.0;
const RIGHT_MARGIN: f64 = 30.0;
const TREE_WIDTH: f64 = 800.0;
const LABEL_GAP: f64 = 12.0;
const TOP_MARGIN: f64 = 70.0;
const BOTTOM_MARGIN: f64 = 70.0;
const LEAF_ROW_HEIGHT: f64 = 32.0;
const LEAF_FONT: f64 = 8.0 * PT_TO_PX;
const NODE_FONT: f64 = 7.0 * PT_TO_PX;
const TITLE_FONT: f64 = 12.0 * PT_TO_PX;
const CHIP_SIZE: f64 = 9.0;
const TREE_COLOR: (f64, f64, f64) = (0.2, 0.2, 0.2);
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const NODE_LABEL_COLOR: (f64, f64, f64) = (0.35, 0.35, 0.35);

type Color = (u8, u8, u8);

const ANNOTATION_PALETTE: [Color; 16] = [
    (0x1c, 0x71, 0xd8),
    (0x26, 0xa2, 0x69),
    (0xe0, 0x1b, 0x24),
    (0x91, 0x41, 0xac),
    (0xe6, 0x61, 0x00),
    (0xa5, 0x1d, 0x2d),
    (0x2e, 0xc2, 0x7e),
    (0x61, 0x35, 0x83),
    (0xc6, 0x46, 0x00),
    (0x1a, 0x5f, 0xb4),
    (0x00, 0x82, 0x78),
    (0xc0, 0x61, 0xcb),
    (0x6d, 0x38, 0x02),
    (0x4a, 0x97, 0xd1),
    (0x8f, 0x36, 0xa3),
    (0x00, 0x92, 0x46),
];

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct AnnotationRow {
    pub(crate) label: String,
    pub(crate) annotation: String,
    pub(crate) color: Option<Color>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Annotation {
    pub(crate) text: String,
    pub(crate) color: Color,
}

#[derive(Debug, Clone)]
pub(crate) struct TreeAnnotationStats {
    pub(crate) out_path: String,
    pub(crate) leaves: usize,
    pub(crate) annotations: usize,
    pub(crate) unknown: usize,
}

#[derive(Default)]
struct AnnotationSet {
    leaves: HashMap<String, Annotation>,
    clades: HashMap<String, Annotation>,
    unknown: Vec<String>,
    applied: usize,
}

#[derive(Debug, Clone)]
struct LayoutNode {
    x: f64,
    y: f64,
    children: Vec<usize>,
    leaf_start: usize,
    leaf_end: usize,
    name: Option<String>,
    confidence: Option<f64>,
    annotation: Option<Annotation>,
}

#[derive(Clone, Copy)]
enum HAlign {
    Left,
    Center,
}

fn set_font(context: &Context, size: f64) {
    context.select_font_face("Sans", FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
}

fn text_advance(context: &Context, value: &str, size: f64) -> f64 {
    let _ = context.save();
    set_font(context, size);
    let advance = context
        .text_extents(value)
        .map(|extents| extents.x_advance())
        .unwrap_or(0.0);
    let _ = context.restore();
    advance
}

fn draw_label(
    context: &Context,
    value: &str,
    x: f64,
    y: f64,
    size: f64,
    color: (f64, f64, f64),
    align: HAlign,
    center_vertically: bool,
) {
    let _ = context.save();
    set_font(context, size);
    context.set_source_rgb(color.0, color.1, color.2);
    let extents = context.text_extents(value).ok();
    let advance = extents.map(|extents| extents.x_advance()).unwrap_or(0.0);
    let start = match align {
        HAlign::Left => x,
        HAlign::Center => x - advance / 2.0,
    };
    let baseline = if center_vertically {
        extents
            .map(|extents| y - extents.y_bearing() - extents.height() / 2.0)
            .unwrap_or(y)
    } else {
        y
    };
    context.move_to(start, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

fn color_to_f64(color: Color) -> (f64, f64, f64) {
    (
        color.0 as f64 / 255.0,
        color.1 as f64 / 255.0,
        color.2 as f64 / 255.0,
    )
}

fn named_color(name: &str) -> Option<Color> {
    Some(match name {
        "black" => (0, 0, 0),
        "white" => (255, 255, 255),
        "red" => (255, 0, 0),
        "green" => (0, 128, 0),
        "blue" => (0, 0, 255),
        "orange" => (255, 165, 0),
        "purple" => (128, 0, 128),
        "gray" | "grey" => (128, 128, 128),
        "magenta" => (255, 0, 255),
        "pink" => (255, 192, 203),
        "cyan" => (0, 255, 255),
        "brown" => (165, 42, 42),
        "olive" => (128, 128, 0),
        "teal" => (0, 128, 128),
        "navy" => (0, 0, 128),
        "maroon" => (128, 0, 0),
        "lime" => (0, 255, 0),
        "yellow" => (255, 255, 0),
        _ => return None,
    })
}

pub(crate) fn parse_color(value: &str) -> Result<Color, String> {
    let trimmed = value.trim();
    if trimmed.is_empty() {
        return Err("empty colour.".to_string());
    }
    if let Some(hex) = trimmed.strip_prefix('#') {
        if !hex.is_ascii() || !hex.chars().all(|ch| ch.is_ascii_hexdigit()) {
            return Err(format!("invalid colour '{trimmed}'."));
        }
        let expand = |text: &str| -> Result<Vec<u8>, String> {
            text.chars()
                .map(|ch| {
                    ch.to_digit(16)
                        .map(|digit| (digit * 17) as u8)
                        .ok_or_else(|| format!("invalid colour '{trimmed}'."))
                })
                .collect()
        };
        return match hex.len() {
            3 => {
                let values = expand(hex)?;
                Ok((values[0], values[1], values[2]))
            }
            6 => {
                let parse = |text: &str| {
                    u8::from_str_radix(text, 16).map_err(|_| format!("invalid colour '{trimmed}'."))
                };
                Ok((parse(&hex[0..2])?, parse(&hex[2..4])?, parse(&hex[4..6])?))
            }
            _ => Err(format!("invalid colour '{trimmed}'.")),
        };
    }
    named_color(&trimmed.to_ascii_lowercase()).ok_or_else(|| format!("invalid colour '{trimmed}'."))
}

fn split_fields(line: &str) -> Vec<&str> {
    if line.contains('\t') {
        line.split('\t').collect()
    } else if line.contains(',') {
        line.split(',').collect()
    } else {
        vec![line]
    }
}

fn is_header(fields: &[&str]) -> bool {
    let first = fields
        .first()
        .map(|value| value.trim().to_ascii_lowercase())
        .unwrap_or_default();
    let second = fields
        .get(1)
        .map(|value| value.trim().to_ascii_lowercase())
        .unwrap_or_default();
    matches!(first.as_str(), "label" | "name" | "leaf" | "clade" | "node")
        && matches!(
            second.as_str(),
            "annotation" | "annot" | "group" | "label" | "value" | "category" | "color" | "colour"
        )
}

pub(crate) fn parse_annotation_table(text: &str) -> Result<Vec<AnnotationRow>, String> {
    let mut rows = Vec::new();
    let mut seen_labels = HashSet::new();
    let mut explicit_colors = HashMap::<String, Color>::new();
    let mut first_content = true;
    for (line_index, raw) in text.lines().enumerate() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields = split_fields(line);
        if first_content {
            first_content = false;
            if is_header(&fields) {
                continue;
            }
        }
        if fields.len() < 2 || fields.len() > 3 {
            return Err(format!(
                "Annotation table line {} must have 2 or 3 columns (label, annotation, optional colour).",
                line_index + 1
            ));
        }
        let label = fields[0].trim();
        let annotation = fields[1].trim();
        if label.is_empty() {
            return Err(format!(
                "Annotation table line {} has an empty label.",
                line_index + 1
            ));
        }
        if annotation.is_empty() {
            return Err(format!(
                "Annotation table line {} has an empty annotation.",
                line_index + 1
            ));
        }
        let color =
            match fields
                .get(2)
                .map(|value| value.trim())
                .filter(|value| !value.is_empty())
            {
                Some(value) => Some(parse_color(value).map_err(|error| {
                    format!("Annotation table line {}: {error}", line_index + 1)
                })?),
                None => None,
            };
        if !seen_labels.insert(label.to_string()) {
            return Err(format!(
                "Annotation table has more than one row for label '{label}'."
            ));
        }
        if let Some(color) = color {
            if let Some(previous) = explicit_colors.get(annotation) {
                if *previous != color {
                    return Err(format!(
                        "Annotation '{annotation}' has conflicting explicit colours."
                    ));
                }
            } else {
                explicit_colors.insert(annotation.to_string(), color);
            }
        }
        rows.push(AnnotationRow {
            label: label.to_string(),
            annotation: annotation.to_string(),
            color,
        });
    }
    if rows.is_empty() {
        return Err("The annotation table contains no rows.".to_string());
    }
    Ok(rows)
}

fn annotation_colors(rows: &[AnnotationRow]) -> HashMap<String, Color> {
    let mut colors = HashMap::new();
    for row in rows {
        if let Some(color) = row.color {
            colors.entry(row.annotation.clone()).or_insert(color);
        }
    }
    let mut auto_index = 0usize;
    for row in rows {
        if !colors.contains_key(&row.annotation) {
            colors.insert(
                row.annotation.clone(),
                ANNOTATION_PALETTE[auto_index % ANNOTATION_PALETTE.len()],
            );
            auto_index += 1;
        }
    }
    colors
}

fn collect_labels(node: &Tree, leaves: &mut HashSet<String>, clades: &mut HashSet<String>) {
    if let Some(name) = &node.name {
        if !name.is_empty() {
            if node.children.is_empty() {
                leaves.insert(name.clone());
            } else {
                clades.insert(name.clone());
            }
        }
    }
    for child in &node.children {
        collect_labels(child, leaves, clades);
    }
}

fn annotate_tree(tree: &Tree, rows: &[AnnotationRow]) -> AnnotationSet {
    let colors = annotation_colors(rows);
    let mut leaf_labels = HashSet::new();
    let mut clade_labels = HashSet::new();
    collect_labels(tree, &mut leaf_labels, &mut clade_labels);
    let mut set = AnnotationSet::default();
    for row in rows {
        let color = *colors
            .get(&row.annotation)
            .expect("every annotation row has a colour");
        let annotation = Annotation {
            text: row.annotation.clone(),
            color,
        };
        let mut matched = false;
        if leaf_labels.contains(&row.label) {
            set.leaves.insert(row.label.clone(), annotation.clone());
            matched = true;
        }
        if clade_labels.contains(&row.label) {
            set.clades.insert(row.label.clone(), annotation);
            matched = true;
        }
        if matched {
            set.applied += 1;
        } else {
            set.unknown.push(row.label.clone());
        }
    }
    set
}

fn max_tree_depth(node: &Tree, use_units: bool, depth: f64) -> f64 {
    let mut maximum = depth;
    for child in &node.children {
        let next = depth
            + if use_units {
                1.0
            } else {
                child.branch_length.unwrap_or(0.0)
            };
        maximum = maximum.max(max_tree_depth(child, use_units, next));
    }
    maximum
}

fn build_layout(
    node: &Tree,
    x: f64,
    use_units: bool,
    next_leaf: &mut usize,
    nodes: &mut Vec<LayoutNode>,
    annotations: &AnnotationSet,
) -> usize {
    let index = nodes.len();
    let leaf_start = *next_leaf;
    let leaf_end = *next_leaf;
    nodes.push(LayoutNode {
        x,
        y: 0.0,
        children: Vec::new(),
        leaf_start,
        leaf_end,
        name: node.name.clone(),
        confidence: node.confidence,
        annotation: None,
    });
    if node.children.is_empty() {
        nodes[index].y = *next_leaf as f64;
        if let Some(name) = &node.name {
            nodes[index].annotation = annotations.leaves.get(name).cloned();
        }
        *next_leaf += 1;
        return index;
    }

    let mut children = Vec::with_capacity(node.children.len());
    for child in &node.children {
        let increment = if use_units {
            1.0
        } else {
            child.branch_length.unwrap_or(0.0)
        };
        children.push(build_layout(
            child,
            x + increment,
            use_units,
            next_leaf,
            nodes,
            annotations,
        ));
    }
    let sum = children.iter().map(|child| nodes[*child].y).sum::<f64>();
    nodes[index].y = sum / children.len() as f64;
    let first_leaf = nodes[children[0]].leaf_start;
    let last_leaf = nodes[*children.last().expect("internal nodes have children")].leaf_end;
    nodes[index].leaf_start = first_leaf;
    nodes[index].leaf_end = last_leaf;
    nodes[index].children = children;
    if let Some(name) = &node.name {
        nodes[index].annotation = annotations.clades.get(name).cloned();
    }
    index
}

fn nice_step(span: f64) -> f64 {
    if !span.is_finite() || span <= 0.0 {
        return 1.0;
    }
    let raw = span / 4.0;
    let power = 10f64.powf(raw.log10().floor());
    let fraction = raw / power;
    let nice = if fraction <= 1.0 {
        1.0
    } else if fraction <= 2.0 {
        2.0
    } else if fraction <= 5.0 {
        5.0
    } else {
        10.0
    };
    nice * power
}

fn format_number(value: f64) -> String {
    let text = format!("{value:.6}");
    text.trim_end_matches('0').trim_end_matches('.').to_string()
}

fn render_tree_png(
    tree: &Tree,
    annotations: &AnnotationSet,
    out_png: &Path,
    use_branch_lengths: bool,
    show_node_labels: bool,
    title: &str,
) -> Result<(), String> {
    let root_depth = tree.branch_length.unwrap_or(0.0);
    let (use_units, max_depth) = if use_branch_lengths {
        let branch_max = max_tree_depth(tree, false, root_depth);
        if branch_max - root_depth <= 1e-9 {
            (true, max_tree_depth(tree, true, root_depth))
        } else {
            (false, branch_max)
        }
    } else {
        (true, max_tree_depth(tree, true, root_depth))
    };
    let span = (max_depth - root_depth).max(1e-9);
    let mut nodes = Vec::new();
    let mut next_leaf = 0usize;
    build_layout(
        tree,
        root_depth,
        use_units,
        &mut next_leaf,
        &mut nodes,
        annotations,
    );
    let leaves = next_leaf.max(1);

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_width = if title.is_empty() {
        0.0
    } else {
        text_advance(&scratch, title, TITLE_FONT)
    };
    let leaf_extent = |node: &LayoutNode| -> f64 {
        let name = node.name.as_deref().unwrap_or("");
        let mut width = if name.is_empty() {
            0.0
        } else {
            text_advance(&scratch, name, LEAF_FONT)
        };
        if let Some(annotation) = &node.annotation {
            if !name.is_empty() {
                width += 8.0;
            }
            width += CHIP_SIZE + 4.0 + text_advance(&scratch, &annotation.text, LEAF_FONT);
        }
        width
    };
    let max_leaf_extent = nodes
        .iter()
        .filter(|node| node.children.is_empty())
        .map(leaf_extent)
        .fold(0.0_f64, f64::max);
    let max_clade_extent = nodes
        .iter()
        .filter(|node| !node.children.is_empty())
        .filter_map(|node| node.annotation.as_ref())
        .map(|annotation| text_advance(&scratch, &annotation.text, NODE_FONT))
        .fold(0.0_f64, f64::max);
    drop(scratch);
    drop(scratch_surface);

    let width = (BASE_WIDTH_IN * DPI)
        .max(LEFT_MARGIN + TREE_WIDTH + LABEL_GAP + max_leaf_extent + RIGHT_MARGIN + 10.0)
        .max(LEFT_MARGIN + TREE_WIDTH + max_clade_extent + RIGHT_MARGIN + 10.0)
        .max(title_width + 80.0)
        .min(MAX_FIGURE_WIDTH);
    let height = (TOP_MARGIN + BOTTOM_MARGIN + leaves as f64 * LEAF_ROW_HEIGHT)
        .max(360.0)
        .min(MAX_FIGURE_HEIGHT);
    let surface = ImageSurface::create(Format::ARgb32, width.round() as i32, height.round() as i32)
        .map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let axes_left = LEFT_MARGIN;
    let axes_right = axes_left + TREE_WIDTH;
    let axes_top = TOP_MARGIN;
    let axes_bottom = height - BOTTOM_MARGIN;
    let map_x = |value: f64| axes_left + (value - root_depth) / span * TREE_WIDTH;
    let y_rows = leaves as f64 + 1.0;
    let map_y = |value: f64| axes_top + (value + 1.0) / y_rows * (axes_bottom - axes_top);
    let spacing = (axes_bottom - axes_top) / y_rows;

    for node in &nodes {
        if node.children.is_empty() {
            continue;
        }
        if let Some(annotation) = &node.annotation {
            let (red, green, blue) = color_to_f64(annotation.color);
            let x_left = map_x(node.x) + 1.0;
            let x_right = (axes_right + 4.0).max(x_left + 1.0);
            let y_top = map_y(node.leaf_start as f64) - spacing * 0.35;
            let y_bottom = map_y(node.leaf_end as f64) + spacing * 0.35;
            context.set_source_rgba(red, green, blue, 0.14);
            context.rectangle(x_left, y_top, x_right - x_left, (y_bottom - y_top).max(1.0));
            let _ = context.fill();
        }
    }

    context.set_source_rgb(TREE_COLOR.0, TREE_COLOR.1, TREE_COLOR.2);
    context.set_line_width(1.0);
    for node in &nodes {
        if node.children.is_empty() {
            continue;
        }
        let node_x = map_x(node.x);
        for child_index in &node.children {
            let child = &nodes[*child_index];
            context.move_to(node_x, map_y(child.y));
            context.line_to(map_x(child.x), map_y(child.y));
        }
        if let (Some(first), Some(last)) = (node.children.first(), node.children.last()) {
            context.move_to(node_x, map_y(nodes[*first].y));
            context.line_to(node_x, map_y(nodes[*last].y));
        }
        let _ = context.stroke();
    }

    for node in &nodes {
        if node.children.is_empty() {
            continue;
        }
        if show_node_labels {
            let label = if let Some(name) = &node.name {
                Some(name.clone())
            } else {
                node.confidence.map(format_number)
            };
            if let Some(label) = label {
                draw_label(
                    &context,
                    &label,
                    map_x(node.x) + 3.0,
                    map_y(node.y) - 5.0,
                    NODE_FONT,
                    NODE_LABEL_COLOR,
                    HAlign::Left,
                    false,
                );
            }
        }
        if let Some(annotation) = &node.annotation {
            let (red, green, blue) = color_to_f64(annotation.color);
            draw_label(
                &context,
                &annotation.text,
                map_x(node.x) + 3.0,
                map_y(node.y) + 10.0,
                NODE_FONT,
                (red, green, blue),
                HAlign::Left,
                true,
            );
        }
    }

    let label_x = axes_right + LABEL_GAP;
    for node in &nodes {
        if !node.children.is_empty() {
            continue;
        }
        let y = map_y(node.y);
        let name = node.name.as_deref().unwrap_or("");
        let name_width = if name.is_empty() {
            0.0
        } else {
            draw_label(
                &context,
                name,
                label_x,
                y,
                LEAF_FONT,
                BLACK,
                HAlign::Left,
                true,
            );
            text_advance(&context, name, LEAF_FONT)
        };
        if let Some(annotation) = &node.annotation {
            let chip_x = if name.is_empty() {
                label_x
            } else {
                label_x + name_width + 8.0
            };
            let (red, green, blue) = color_to_f64(annotation.color);
            context.set_source_rgb(red, green, blue);
            context.rectangle(chip_x, y - CHIP_SIZE / 2.0, CHIP_SIZE, CHIP_SIZE);
            let _ = context.fill();
            draw_label(
                &context,
                &annotation.text,
                chip_x + CHIP_SIZE + 4.0,
                y,
                LEAF_FONT,
                (red, green, blue),
                HAlign::Left,
                true,
            );
        }
    }

    if !title.is_empty() {
        draw_label(
            &context,
            title,
            width / 2.0,
            28.0,
            TITLE_FONT,
            BLACK,
            HAlign::Center,
            true,
        );
    }

    let scale_y = height - 30.0;
    if !use_units {
        let step = nice_step(span);
        let bar_width = (step / span * TREE_WIDTH).clamp(1.0, TREE_WIDTH);
        context.set_source_rgb(0.2, 0.2, 0.2);
        context.set_line_width(1.2);
        context.move_to(axes_left, scale_y);
        context.line_to(axes_left + bar_width, scale_y);
        context.move_to(axes_left, scale_y - 4.0);
        context.line_to(axes_left, scale_y + 4.0);
        context.move_to(axes_left + bar_width, scale_y - 4.0);
        context.line_to(axes_left + bar_width, scale_y + 4.0);
        let _ = context.stroke();
        draw_label(
            &context,
            &format_number(step),
            axes_left + bar_width / 2.0,
            scale_y - 6.0,
            LEAF_FONT,
            (0.2, 0.2, 0.2),
            HAlign::Center,
            false,
        );
    } else {
        draw_label(
            &context,
            "Cladogram (unit branch lengths)",
            axes_left,
            scale_y,
            LEAF_FONT,
            (0.2, 0.2, 0.2),
            HAlign::Left,
            false,
        );
    }

    drop(context);
    surface.flush();
    let mut file = File::create(out_png).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())?;
    Ok(())
}

pub(crate) fn tree_annotation(
    newick_path: &Path,
    annotation_path: Option<&Path>,
    out_png: &Path,
    use_branch_lengths: bool,
    ladderize_tree: bool,
    show_node_labels: bool,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<TreeAnnotationStats, String> {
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
    let mut annotations = AnnotationSet::default();
    if let Some(path) = annotation_path {
        if !path.is_file() {
            return Err(format!("Annotation table not found: {}", path.display()));
        }
        let bytes = fs::read(path).map_err(|error| {
            format!(
                "Could not read the annotation table {}: {error}",
                path.display()
            )
        })?;
        let text = String::from_utf8_lossy(&bytes);
        let rows = parse_annotation_table(&text)?;
        annotations = annotate_tree(&tree, &rows);
        for label in &annotations.unknown {
            log(&format!(
                "{PREFIX} Warning: no leaf or node labelled '{label}'."
            ));
        }
    }
    let leaves = tree.leaf_count();
    render_tree_png(
        &tree,
        &annotations,
        out_png,
        use_branch_lengths,
        show_node_labels,
        title,
    )?;
    let stats = TreeAnnotationStats {
        out_path: out_png.to_string_lossy().into_owned(),
        leaves,
        annotations: annotations.applied,
        unknown: annotations.unknown.len(),
    };
    log(&format!("{PREFIX} {leaves} leaf/leaves"));
    if annotation_path.is_some() {
        log(&format!(
            "{PREFIX} {} annotation label(s) applied",
            stats.annotations
        ));
    }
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
        directory.join("TreeAnnotation.png")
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
        .ok_or_else(|| format!("Tree Annotation page is missing widget #{name}"))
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

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let input_entry = widget::<gtk::Entry>(builder, "input_entry")?;
    let input_button = widget::<gtk::Button>(builder, "input_btn")?;
    let annotation_entry = widget::<gtk::Entry>(builder, "annotation_entry")?;
    let annotation_button = widget::<gtk::Button>(builder, "annotation_btn")?;
    let branch_check = widget::<gtk::CheckButton>(builder, "branch_check")?;
    let ladderize_check = widget::<gtk::CheckButton>(builder, "ladderize_check")?;
    let node_labels_check = widget::<gtk::CheckButton>(builder, "node_labels_check")?;
    let title_entry = widget::<gtk::Entry>(builder, "title_entry")?;
    let output_entry = widget::<gtk::Entry>(builder, "output_entry")?;
    let output_button = widget::<gtk::Button>(builder, "output_btn")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    file_chooser::bind_entry_chooser(
        &input_button,
        &input_entry,
        window,
        ChooserMode::Open,
        "Select Newick Tree",
    );
    file_chooser::bind_entry_chooser(
        &annotation_button,
        &annotation_entry,
        window,
        ChooserMode::Open,
        "Select Annotation Table",
    );
    file_chooser::bind_entry_chooser(
        &output_button,
        &output_entry,
        window,
        ChooserMode::Save,
        "Save Annotated Tree PNG",
    );
    add_drop_target(&input_entry);
    add_drop_target(&annotation_entry);
    add_drop_target(&output_entry);

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let input_text = input_entry.text().trim().to_string();
        if input_text.is_empty() || !Path::new(&input_text).is_file() {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: select a Newick tree file."),
            );
            return;
        }
        let newick_path = PathBuf::from(&input_text);
        let annotation_text = annotation_entry.text().trim().to_string();
        let annotation_path = if annotation_text.is_empty() {
            None
        } else {
            let path = PathBuf::from(&annotation_text);
            if !path.is_file() {
                append_log(
                    &log_view,
                    &format!("{PREFIX} Error: annotation table not found: {annotation_text}"),
                );
                return;
            }
            Some(path)
        };
        let output_path = resolve_output_path(&newick_path, &output_entry.text());
        let title = title_entry.text().trim().to_string();
        let use_branch_lengths = branch_check.is_active();
        let ladderize_tree = ladderize_check.is_active();
        let show_node_labels = node_labels_check.is_active();
        append_log(&log_view, &format!("{PREFIX} Drawing {input_text} ..."));

        let log_for_update = log_view.clone();
        let log_for_done = log_view.clone();
        let result_for_done = result_view.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                tree_annotation(
                    &newick_path,
                    annotation_path.as_deref(),
                    &output_path,
                    use_branch_lengths,
                    ladderize_tree,
                    show_node_labels,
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
                            "# Tree Annotation\nLeaves: {}\nAnnotations: {}\nUnmatched labels: {}\nOutput: {}\n",
                            stats.leaves, stats.annotations, stats.unknown, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# Tree Annotation\n\nError:\n{error}\n"),
                    );
                }
            },
        );
    });

    Ok(())
}

#[cfg(test)]
mod tests {
    use std::fs;
    use std::sync::atomic::{AtomicU64, Ordering};

    use super::*;

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-tree-annotation-{}-{}-{}",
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
    fn parses_tsv_csv_headers_comments_and_colours() {
        let rows = parse_annotation_table(
            "# comment\nlabel\tannotation\tcolour\nA\tGroup A\t#26a269\nB\tGroup B\nC,Group C,red\n",
        )
        .unwrap();
        assert_eq!(
            rows,
            vec![
                AnnotationRow {
                    label: "A".to_string(),
                    annotation: "Group A".to_string(),
                    color: Some((0x26, 0xa2, 0x69)),
                },
                AnnotationRow {
                    label: "B".to_string(),
                    annotation: "Group B".to_string(),
                    color: None,
                },
                AnnotationRow {
                    label: "C".to_string(),
                    annotation: "Group C".to_string(),
                    color: Some((255, 0, 0)),
                },
            ]
        );
        assert_eq!(parse_color("#abc").unwrap(), (0xaa, 0xbb, 0xcc));
        assert_eq!(parse_color("#1C71D8").unwrap(), (0x1c, 0x71, 0xd8));
        assert!(parse_color("#12").unwrap_err().contains("invalid colour"));
    }

    #[test]
    fn rejects_bad_rows_duplicates_and_colour_conflicts() {
        assert!(
            parse_annotation_table("A\n")
                .unwrap_err()
                .contains("2 or 3 columns")
        );
        assert!(
            parse_annotation_table("A\tGroup\nA\tGroup\n")
                .unwrap_err()
                .contains("more than one row")
        );
        assert!(
            parse_annotation_table("A\tGroup\t#zzzzzz\n")
                .unwrap_err()
                .contains("invalid colour")
        );
        assert!(
            parse_annotation_table("A\tGroup\tred\nB\tGroup\tblue\n")
                .unwrap_err()
                .contains("conflicting explicit colours")
        );
        assert!(parse_annotation_table("").unwrap_err().contains("no rows"));
    }

    #[test]
    fn renders_leaf_and_clade_annotations() {
        let work = temp_dir("render");
        let newick = work.join("tree.nwk");
        let annotations = work.join("annotations.tsv");
        let output = work.join("tree.png");
        fs::write(&newick, "((A:1,B:2)AB:3,(C:2,D:1):1,E:4);").unwrap();
        fs::write(
            &annotations,
            "label\tannotation\tcolour\nA\tGroup A\t#26a269\nB\tGroup A\nC\tGroup B\nAB\tClade AB\t#1c71d8\nunknown\tIgnored\n",
        )
        .unwrap();
        let mut messages = Vec::new();
        let stats = tree_annotation(
            &newick,
            Some(&annotations),
            &output,
            true,
            true,
            true,
            "Test tree",
            &mut |message| messages.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.leaves, 5);
        assert_eq!(stats.annotations, 4);
        assert_eq!(stats.unknown, 1);
        assert!(output.is_file());
        let (width, height) = png_dimensions(&output);
        assert!(width > 1000);
        assert!(height >= 360);
        let joined = messages.join("\n");
        assert!(joined.contains("unknown"), "{joined}");
        assert!(joined.contains("4 annotation label(s) applied"), "{joined}");
        assert!(joined.contains("5 leaf/leaves"), "{joined}");
        let _ = fs::remove_dir_all(&work);
    }

    #[test]
    fn renders_without_annotations_and_rejects_missing_files() {
        let work = temp_dir("plain");
        let newick = work.join("tree.nwk");
        let output = work.join("plain.png");
        fs::write(&newick, "(A:1,B:2);").unwrap();
        let stats =
            tree_annotation(&newick, None, &output, true, false, false, "", &mut |_| {}).unwrap();
        assert_eq!(stats.leaves, 2);
        assert_eq!(stats.annotations, 0);
        assert!(output.is_file());
        assert!(
            tree_annotation(
                &work.join("missing.nwk"),
                None,
                &output,
                true,
                true,
                true,
                "",
                &mut |_| {}
            )
            .unwrap_err()
            .starts_with("Newick file not found: ")
        );
        assert!(
            tree_annotation(
                &newick,
                Some(&work.join("missing.tsv")),
                &output,
                true,
                true,
                true,
                "",
                &mut |_| {}
            )
            .unwrap_err()
            .starts_with("Annotation table not found: ")
        );
        let _ = fs::remove_dir_all(&work);
    }
}
