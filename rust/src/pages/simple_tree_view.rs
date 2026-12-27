use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};
use gtk::prelude::*;
use gtk::{gio, glib};

use super::RunState;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[SimpleTree]";
const TREE_COLOR: (f64, f64, f64) = (0.2, 0.2, 0.2);
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);

#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct Tree {
    pub(crate) name: Option<String>,
    pub(crate) confidence: Option<f64>,
    pub(crate) branch_length: Option<f64>,
    pub(crate) children: Vec<Tree>,
}

impl Tree {
    pub(crate) fn leaf_count(&self) -> usize {
        if self.children.is_empty() {
            1
        } else {
            self.children.iter().map(Tree::leaf_count).sum()
        }
    }
}

struct NewickParser {
    chars: Vec<char>,
    pos: usize,
}

impl NewickParser {
    fn new(input: &str) -> Self {
        Self {
            chars: input.chars().collect(),
            pos: 0,
        }
    }

    fn peek(&self) -> Option<char> {
        self.chars.get(self.pos).copied()
    }

    fn skip_ws_and_comments(&mut self) -> Result<(), String> {
        loop {
            while self.peek().is_some_and(char::is_whitespace) {
                self.pos += 1;
            }
            if self.peek() == Some('[') {
                self.skip_comment()?;
            } else {
                return Ok(());
            }
        }
    }

    fn skip_comment(&mut self) -> Result<(), String> {
        let mut depth = 0usize;
        loop {
            match self.peek() {
                Some('[') => {
                    depth += 1;
                    self.pos += 1;
                }
                Some(']') => {
                    self.pos += 1;
                    depth -= 1;
                    if depth == 0 {
                        return Ok(());
                    }
                }
                Some(_) => self.pos += 1,
                None => return Err("unterminated square-bracket comment".to_string()),
            }
        }
    }

    fn parse_label(&mut self) -> Result<Option<String>, String> {
        if self.peek() == Some('\'') {
            self.pos += 1;
            let mut label = String::new();
            loop {
                match self.peek() {
                    None => return Err("unterminated quoted label".to_string()),
                    Some('\'') => {
                        self.pos += 1;
                        if self.peek() == Some('\'') {
                            self.pos += 1;
                            label.push('\'');
                        } else {
                            return Ok(Some(label));
                        }
                    }
                    Some(ch) => {
                        self.pos += 1;
                        label.push(ch);
                    }
                }
            }
        }
        let start = self.pos;
        while let Some(ch) = self.peek() {
            if ch.is_whitespace() || matches!(ch, '(' | ')' | ',' | ':' | ';' | '[' | ']' | '\'') {
                break;
            }
            self.pos += 1;
        }
        if self.pos == start {
            Ok(None)
        } else {
            Ok(Some(self.chars[start..self.pos].iter().collect()))
        }
    }

    fn parse_branch_length(&mut self) -> Result<Option<f64>, String> {
        self.skip_ws_and_comments()?;
        if self.peek() != Some(':') {
            return Ok(None);
        }
        self.pos += 1;
        self.skip_ws_and_comments()?;
        let start = self.pos;
        while let Some(ch) = self.peek() {
            if ch.is_whitespace() || matches!(ch, '(' | ')' | ',' | ';' | '[' | ']' | '\'') {
                break;
            }
            self.pos += 1;
        }
        if start == self.pos {
            return Ok(None);
        }
        let text: String = self.chars[start..self.pos].iter().collect();
        text.parse::<f64>()
            .map(Some)
            .map_err(|_| format!("Could not convert '{text}' to a number"))
    }

    fn parse_subtree(&mut self) -> Result<Tree, String> {
        self.skip_ws_and_comments()?;
        if self.peek() == Some('(') {
            self.pos += 1;
            self.skip_ws_and_comments()?;
            let mut children = Vec::new();
            if self.peek() != Some(')') {
                children.push(self.parse_subtree()?);
                loop {
                    self.skip_ws_and_comments()?;
                    match self.peek() {
                        Some(',') => {
                            self.pos += 1;
                            children.push(self.parse_subtree()?);
                        }
                        Some(')') => {
                            self.pos += 1;
                            break;
                        }
                        Some(ch) => {
                            return Err(format!(
                                "unexpected character '{ch}' while reading child nodes"
                            ));
                        }
                        None => {
                            return Err("unexpected end of tree: unclosed '('".to_string());
                        }
                    }
                }
            } else {
                self.pos += 1;
            }
            let raw_name = self.parse_label()?;
            let branch_length = self.parse_branch_length()?;
            let (name, confidence) = match raw_name {
                Some(raw) => match raw.trim().parse::<f64>() {
                    Ok(value) => (None, Some(value)),
                    Err(_) => (Some(raw), None),
                },
                None => (None, None),
            };
            Ok(Tree {
                name,
                confidence,
                branch_length,
                children,
            })
        } else {
            let name = self.parse_label()?;
            let branch_length = self.parse_branch_length()?;
            Ok(Tree {
                name,
                confidence: None,
                branch_length,
                children: Vec::new(),
            })
        }
    }
}

fn check_parentheses(input: &str) -> Result<(), String> {
    let mut chars = input.chars().peekable();
    let mut open = 0usize;
    let mut close = 0usize;
    let mut comment_depth = 0usize;
    let mut quote = false;
    while let Some(ch) = chars.next() {
        if quote {
            if ch == '\'' {
                if chars.peek() == Some(&'\'') {
                    chars.next();
                } else {
                    quote = false;
                }
            }
            continue;
        }
        if comment_depth > 0 {
            match ch {
                '[' => comment_depth += 1,
                ']' => comment_depth -= 1,
                _ => {}
            }
            continue;
        }
        match ch {
            '[' => comment_depth = 1,
            '\'' => quote = true,
            '(' => open += 1,
            ')' => close += 1,
            _ => {}
        }
    }
    if open != close {
        return Err(format!(
            "Mismatch, {open} open vs {close} close parentheses."
        ));
    }
    Ok(())
}

pub(crate) fn parse_newick(input: &str) -> Result<Tree, String> {
    check_parentheses(input)?;
    let mut parser = NewickParser::new(input);
    parser.skip_ws_and_comments()?;
    if parser.pos >= parser.chars.len() {
        return Err("There are no trees in this file.".to_string());
    }
    let tree = parser.parse_subtree()?;
    parser.skip_ws_and_comments()?;
    if parser.peek() == Some(';') {
        parser.pos += 1;
        parser.skip_ws_and_comments()?;
        if parser.pos < parser.chars.len() {
            let rest: String = parser.chars[parser.pos..].iter().collect();
            return Err(format!(
                "Text after semicolon in Newick tree: {}",
                rest.trim()
            ));
        }
    } else if parser.pos < parser.chars.len() {
        let rest: String = parser.chars[parser.pos..].iter().take(30).collect();
        return Err(format!("unexpected trailing content '{rest}'"));
    }
    Ok(tree)
}

pub(crate) fn ladderize(tree: &mut Tree) {
    for child in &mut tree.children {
        ladderize(child);
    }
    tree.children.sort_by_key(Tree::leaf_count);
}

fn collect_depths(node: &Tree, use_units: bool, depth: f64, depth_values: &mut Vec<f64>) {
    depth_values.push(depth);
    for child in &node.children {
        let next = depth
            + if use_units {
                1.0
            } else {
                child.branch_length.unwrap_or(0.0)
            };
        collect_depths(child, use_units, next, depth_values);
    }
}

fn depth_values(tree: &Tree, use_branch_lengths: bool) -> (Vec<f64>, bool) {
    let root_depth = tree.branch_length.unwrap_or(0.0);
    let mut values = Vec::new();
    if use_branch_lengths {
        collect_depths(tree, false, root_depth, &mut values);
        let max_depth = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if max_depth == 0.0 {
            values.clear();
            collect_depths(tree, true, root_depth, &mut values);
            return (values, true);
        }
        (values, false)
    } else {
        collect_depths(tree, true, root_depth, &mut values);
        (values, true)
    }
}

struct PlotNode {
    x: f64,
    y: f64,
    children: Vec<usize>,
}

fn build_plot_nodes(
    node: &Tree,
    x: f64,
    use_units: bool,
    next_leaf: &mut usize,
    nodes: &mut Vec<PlotNode>,
) -> usize {
    let index = nodes.len();
    nodes.push(PlotNode {
        x,
        y: 0.0,
        children: Vec::new(),
    });
    if node.children.is_empty() {
        nodes[index].y = *next_leaf as f64;
        *next_leaf += 1;
    } else {
        let mut children = Vec::with_capacity(node.children.len());
        for child in &node.children {
            let increment = if use_units {
                1.0
            } else {
                child.branch_length.unwrap_or(0.0)
            };
            children.push(build_plot_nodes(
                child,
                x + increment,
                use_units,
                next_leaf,
                nodes,
            ));
        }
        let sum = children.iter().map(|child| nodes[*child].y).sum::<f64>();
        nodes[index].y = sum / children.len() as f64;
        nodes[index].children = children;
    }
    index
}

#[derive(Debug, Clone)]
pub(crate) struct SimpleTreeStats {
    pub out_path: String,
    pub leaves: usize,
}

struct TextMetrics {
    width: f64,
    height: f64,
    y_bearing: f64,
}

enum TextAlign {
    Left,
    Center,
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
    };
    context.move_to(start, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

fn draw_centered_text(
    context: &Context,
    value: &str,
    x: f64,
    center_y: f64,
    family: &str,
    size: f64,
    color: (f64, f64, f64),
) {
    let metrics = measure_text(context, value, family, size);
    let baseline = center_y - metrics.y_bearing - metrics.height / 2.0;
    draw_text(
        context,
        value,
        x,
        baseline,
        family,
        size,
        TextAlign::Left,
        color,
    );
}

fn nice_ticks(min: f64, max: f64, target: usize) -> (Vec<f64>, f64) {
    let span = (max - min).abs();
    if span == 0.0 || !span.is_finite() {
        return (vec![min], 1.0);
    }
    let raw = span / target.max(1) as f64;
    let magnitude = 10.0_f64.powf(raw.log10().floor());
    if magnitude == 0.0 || !magnitude.is_finite() {
        return (vec![min, max], span);
    }
    let normalized = raw / magnitude;
    let step = magnitude
        * if normalized <= 1.0 {
            1.0
        } else if normalized <= 2.0 {
            2.0
        } else if normalized <= 2.5 {
            2.5
        } else if normalized <= 5.0 {
            5.0
        } else {
            10.0
        };
    let start = (min / step).ceil() * step;
    let mut ticks = Vec::new();
    let mut value = start;
    while value <= max + step * 1e-9 && ticks.len() < 1000 {
        ticks.push(if value.abs() < step * 1e-9 {
            0.0
        } else {
            value
        });
        value += step;
    }
    if ticks.len() < 2 {
        ticks = vec![min, max];
    }
    (ticks, step)
}

fn tick_decimals(step: f64) -> usize {
    if !step.is_finite() || step <= 0.0 {
        return 0;
    }
    let mut scaled = step;
    let mut places = 0usize;
    while places < 8 && (scaled - scaled.round()).abs() > 1e-8 {
        scaled *= 10.0;
        places += 1;
    }
    if (scaled - scaled.round()).abs() <= 1e-8 {
        places
    } else {
        6
    }
}

fn format_tick(value: f64, step: f64) -> String {
    let value = if value == 0.0 { 0.0 } else { value };
    if !value.is_finite() {
        return value.to_string();
    }
    if value.abs() >= 100_000.0 || (value != 0.0 && value.abs() < 1e-4) {
        return format!("{value:.2e}");
    }
    let decimals = tick_decimals(step);
    format!("{value:.decimals$}")
}

fn render_tree_png(
    tree: &Tree,
    out_png: &Path,
    use_branch_lengths: bool,
    show_labels: bool,
    title: &str,
) -> Result<usize, String> {
    let (depths, use_units_for_plot) = depth_values(tree, use_branch_lengths);
    let max_depth = depths.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let max_x = if max_depth == 0.0 { 1.0 } else { max_depth };
    let leaves = tree.leaf_count();
    let mut next_leaf = 0usize;
    let mut nodes = Vec::new();
    let root_depth = tree.branch_length.unwrap_or(0.0);
    build_plot_nodes(
        &tree,
        root_depth,
        use_units_for_plot,
        &mut next_leaf,
        &mut nodes,
    );
    let has_edges = nodes.iter().any(|node| !node.children.is_empty());
    let (xmin, xmax) = if use_branch_lengths {
        (0.0, max_x * 1.15)
    } else if has_edges {
        let data_min = depths.iter().copied().fold(f64::INFINITY, f64::min);
        let data_max = depths.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let span = data_max - data_min;
        (data_min - 0.05 * span, data_max + 0.05 * span)
    } else {
        (0.0, 1.0)
    };
    let (x_ticks, x_step) = nice_ticks(xmin, xmax, 9);
    let x_labels: Vec<String> = x_ticks
        .iter()
        .map(|tick| format_tick(*tick, x_step))
        .collect();

    let title_size = 12.0 * PT_TO_PX;
    let tick_size = 10.0 * PT_TO_PX;
    let xlabel_size = 10.0 * PT_TO_PX;
    let leaf_size = 8.0 * PT_TO_PX;
    let tick_length = 3.5 * PT_TO_PX;
    let tick_pad = 3.5 * PT_TO_PX;
    let label_pad = 4.0 * PT_TO_PX;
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
    let xlabel_metrics = measure_text(
        &scratch,
        if use_branch_lengths {
            "Branch length"
        } else {
            "Cladogram"
        },
        "Sans",
        xlabel_size,
    );
    let tick_metrics: Vec<TextMetrics> = x_labels
        .iter()
        .map(|label| measure_text(&scratch, label, "Sans", tick_size))
        .collect();
    drop(scratch);
    drop(scratch_surface);

    let base_width = 9.0 * DPI;
    let height_in = 3.0_f64.max((leaves as f64 * 0.35 + 1.5).min(30.0));
    let base_height = height_in * DPI;
    let right_margin = tight_pad;
    let approximate_width = base_width - 2.0 * right_margin;
    let mut left_extra = 0.0_f64;
    for (metric, tick) in tick_metrics.iter().zip(x_ticks.iter()) {
        let offset = if xmax > xmin {
            (tick - xmin) / (xmax - xmin)
        } else {
            0.0
        };
        left_extra = left_extra.max(metric.width / 2.0 - offset * approximate_width);
    }
    let left_margin = tight_pad + left_extra.max(0.0);
    let tick_label_height = tick_metrics
        .iter()
        .map(|metrics| metrics.height)
        .fold(0.0_f64, f64::max);
    let bottom_margin =
        tight_pad + tick_length + tick_pad + tick_label_height + label_pad + xlabel_metrics.height;
    let top_margin = tight_pad
        + title_metrics
            .as_ref()
            .map(|metrics| title_pad + (-metrics.y_bearing))
            .unwrap_or(0.0);
    let axes_left = left_margin;
    let axes_right = base_width - right_margin;
    let axes_top = top_margin;
    let axes_bottom = (base_height - bottom_margin).max(axes_top + 1.0);
    let axes_width = (axes_right - axes_left).max(1.0);
    let axes_height = (axes_bottom - axes_top).max(1.0);

    let map_x = |value: f64| {
        if xmax > xmin {
            axes_left + (value - xmin) / (xmax - xmin) * axes_width
        } else {
            axes_left
        }
    };
    let map_y = |value: f64| {
        let ymin = -1.0;
        let ymax = leaves as f64;
        axes_top + (ymax - value) / (ymax - ymin) * axes_height
    };
    let tick_label_top = axes_bottom + tick_length + tick_pad;
    let xlabel_top = tick_label_top + tick_label_height + label_pad;

    let mut content_left = axes_left;
    let mut content_right = axes_right;
    let mut content_top = axes_top;
    let mut content_bottom = axes_bottom;
    if let Some(metrics) = title_metrics.as_ref() {
        let title_baseline = axes_top - title_pad;
        let center = (axes_left + axes_right) / 2.0;
        content_top = content_top.min(title_baseline + metrics.y_bearing);
        content_left = content_left.min(center - metrics.width / 2.0);
        content_right = content_right.max(center + metrics.width / 2.0);
    }
    for (index, metric) in tick_metrics.iter().enumerate() {
        let center = map_x(x_ticks[index]);
        content_left = content_left.min(center - metric.width / 2.0);
        content_right = content_right.max(center + metric.width / 2.0);
        content_bottom = content_bottom.max(tick_label_top + metric.height);
    }
    let xlabel_center = (axes_left + axes_right) / 2.0;
    content_left = content_left.min(xlabel_center - xlabel_metrics.width / 2.0);
    content_right = content_right.max(xlabel_center + xlabel_metrics.width / 2.0);
    content_bottom = content_bottom.max(xlabel_top + xlabel_metrics.height);

    // Resolve leaf label extents in the same depth-first terminal order.
    let mut leaf_texts = Vec::new();
    let mut terminal_index = 0usize;
    fn collect_terminal_labels(
        node: &Tree,
        show_labels: bool,
        values: &mut Vec<(String, f64)>,
        index: &mut usize,
    ) {
        if node.children.is_empty() {
            if show_labels {
                if let Some(name) = node.name.as_ref() {
                    if !name.is_empty() {
                        values.push((name.clone(), *index as f64));
                    }
                }
            }
            *index += 1;
        } else {
            for child in &node.children {
                collect_terminal_labels(child, show_labels, values, index);
            }
        }
    }
    collect_terminal_labels(&tree, show_labels, &mut leaf_texts, &mut terminal_index);
    let leaf_label_x = |y: f64| -> f64 {
        // Depth for each terminal is held in the pre-order depths vector; use
        // the terminal's depth from the layout nodes instead.
        let node = nodes
            .iter()
            .find(|node| (node.y - y).abs() < 1e-9 && node.children.is_empty())
            .map(|node| node.x)
            .unwrap_or(0.0);
        map_x(node + max_x * 0.01)
    };
    let measure_context_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let measure_context =
        Context::new(&measure_context_surface).map_err(|error| error.to_string())?;
    for (label, y) in leaf_texts.iter() {
        let metrics = measure_text(&measure_context, label, "Sans", leaf_size);
        let x = leaf_label_x(*y);
        content_left = content_left.min(x);
        content_right = content_right.max(x + metrics.width);
    }
    drop(measure_context);
    drop(measure_context_surface);

    let final_width = (content_right - content_left + 2.0 * save_pad)
        .round()
        .max(1.0) as i32;
    let final_height = (content_bottom - content_top + 2.0 * save_pad)
        .round()
        .max(1.0) as i32;
    let shift_x = -content_left + save_pad;
    let shift_y = -content_top + save_pad;
    let axes_left = axes_left + shift_x;
    let axes_right = axes_right + shift_x;
    let axes_top = axes_top + shift_y;
    let axes_bottom = axes_bottom + shift_y;

    let surface = ImageSurface::create(Format::ARgb32, final_width, final_height)
        .map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    context.set_source_rgb(TREE_COLOR.0, TREE_COLOR.1, TREE_COLOR.2);
    context.set_line_width(1.0 * PT_TO_PX);
    for node in &nodes {
        for child_index in &node.children {
            let child = &nodes[*child_index];
            let parent_x = map_x(node.x) + shift_x;
            let parent_y = map_y(node.y) + shift_y;
            let child_x = map_x(child.x) + shift_x;
            let child_y = map_y(child.y) + shift_y;
            context.move_to(parent_x, child_y);
            context.line_to(parent_x, parent_y);
            let _ = context.stroke();
            context.move_to(parent_x, child_y);
            context.line_to(child_x, child_y);
            let _ = context.stroke();
        }
    }

    context.set_source_rgb(BLACK.0, BLACK.1, BLACK.2);
    context.set_line_width(0.8 * PT_TO_PX);
    context.move_to(axes_left, axes_bottom);
    context.line_to(axes_right, axes_bottom);
    let _ = context.stroke();
    for (index, tick) in x_ticks.iter().enumerate() {
        let x = map_x(*tick) + shift_x;
        context.move_to(x, axes_bottom);
        context.line_to(x, axes_bottom + tick_length);
        let _ = context.stroke();
        let baseline = tick_label_top + shift_y - tick_metrics[index].y_bearing;
        draw_text(
            &context,
            &x_labels[index],
            x,
            baseline,
            "Sans",
            tick_size,
            TextAlign::Center,
            BLACK,
        );
    }
    let xlabel_baseline = xlabel_top + shift_y - xlabel_metrics.y_bearing;
    draw_text(
        &context,
        if use_branch_lengths {
            "Branch length"
        } else {
            "Cladogram"
        },
        (axes_left + axes_right) / 2.0,
        xlabel_baseline,
        "Sans",
        xlabel_size,
        TextAlign::Center,
        BLACK,
    );
    if let Some(metrics) = title_metrics.as_ref() {
        let baseline = axes_top - title_pad;
        draw_text(
            &context,
            title,
            (axes_left + axes_right) / 2.0,
            baseline,
            "Sans",
            title_size,
            TextAlign::Center,
            BLACK,
        );
        let _ = metrics;
    }

    for (label, y) in leaf_texts.iter() {
        let x = leaf_label_x(*y) + shift_x;
        let center_y = map_y(*y) + shift_y;
        draw_centered_text(&context, label, x, center_y, "Sans", leaf_size, BLACK);
    }

    drop(context);
    surface.flush();
    let mut file = File::create(out_png).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())?;
    Ok(leaves)
}

pub(crate) fn simple_tree_view(
    newick_path: &Path,
    out_png: &Path,
    use_branch_lengths: bool,
    ladderize_tree: bool,
    show_labels: bool,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<SimpleTreeStats, String> {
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
    let leaves = render_tree_png(&tree, out_png, use_branch_lengths, show_labels, title)?;
    let stats = SimpleTreeStats {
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
        directory.join("SimpleTree.png")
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
        .ok_or_else(|| format!("Simple Tree View page is missing widget #{name}"))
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
    bind_file_chooser(&output_button, &output_entry, window, true, "Save Tree PNG");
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
                simple_tree_view(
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
                            "# Simple Tree View\nLeaves: {}\nOutput: {}\n",
                            stats.leaves, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_for_done,
                        &format!("# Simple Tree View\n\nError:\n{error}\n"),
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
            "gntools-rs-simple-tree-{}-{}-{}",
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

    fn terminal_names(tree: &Tree) -> Vec<String> {
        if tree.children.is_empty() {
            vec![tree.name.clone().unwrap_or_default()]
        } else {
            tree.children.iter().flat_map(terminal_names).collect()
        }
    }

    #[test]
    fn parser_ladderize_and_depths_match_biopython() {
        let mut tree = parse_newick("((A:1,B:2):3,(C:2,D:1):1,E:4);").unwrap();
        assert_eq!(terminal_names(&tree), vec!["A", "B", "C", "D", "E"]);
        assert_eq!(tree.branch_length, None);
        assert_eq!(tree.children.len(), 3);
        ladderize(&mut tree);
        assert_eq!(terminal_names(&tree), vec!["E", "A", "B", "C", "D"]);

        let (depths, fallback) = depth_values(&tree, true);
        assert!(!fallback);
        assert_eq!(depths.len(), 8);
        assert_eq!(depths[0], 0.0);
        let mut next_leaf = 0;
        let mut nodes = Vec::new();
        build_plot_nodes(&tree, 0.0, false, &mut next_leaf, &mut nodes);
        assert_eq!(next_leaf, 5);
        let max_y = nodes
            .iter()
            .map(|node| node.y)
            .fold(f64::NEG_INFINITY, f64::max);
        assert_eq!(max_y, 4.0);

        let with_root = parse_newick("((A:1,B:2)R:3,C:4)ROOT:5;").unwrap();
        let (depths, _) = depth_values(&with_root, true);
        assert_eq!(depths, vec![5.0, 8.0, 9.0, 10.0, 9.0]);
        let (depths, _) = depth_values(&with_root, false);
        assert_eq!(depths, vec![5.0, 6.0, 7.0, 7.0, 6.0]);

        let no_lengths = parse_newick("((A,B),C);").unwrap();
        let (depths, fallback) = depth_values(&no_lengths, true);
        assert!(fallback);
        assert_eq!(depths, vec![0.0, 1.0, 2.0, 2.0, 1.0]);
    }

    #[test]
    fn parser_handles_quotes_comments_unnamed_leaves_and_errors() {
        let tree = parse_newick("[root]('A one':1, B:2)R;").unwrap();
        assert_eq!(tree.children[0].name.as_deref(), Some("A one"));
        assert_eq!(tree.children[0].branch_length, Some(1.0));
        assert_eq!(tree.children[1].branch_length, Some(2.0));

        let tree = parse_newick("(A,,B:);").unwrap();
        assert_eq!(terminal_names(&tree), vec!["A", "", "B"]);
        assert_eq!(tree.children[1].name, None);
        assert_eq!(tree.children[2].branch_length, None);

        assert_eq!(
            parse_newick("").unwrap_err(),
            "There are no trees in this file."
        );
        assert_eq!(
            parse_newick("((A,B);").unwrap_err(),
            "Mismatch, 2 open vs 1 close parentheses."
        );
        assert_eq!(
            parse_newick("(A,B); junk").unwrap_err(),
            "Text after semicolon in Newick tree: junk"
        );
    }

    #[test]
    fn validation_and_output_paths_match_python() {
        let work = temp_dir("validate");
        let newick = fixture(&work);
        let output = work.join("out.png");
        assert!(
            simple_tree_view(
                &work.join("missing.nwk"),
                &output,
                true,
                true,
                true,
                "Simple Tree View",
                &mut |_| {},
            )
            .unwrap_err()
            .starts_with("Newick file not found: ")
        );
        let invalid = work.join("invalid.nwk");
        fs::write(&invalid, "((A,B);").unwrap();
        assert_eq!(
            simple_tree_view(
                &invalid,
                &output,
                true,
                true,
                true,
                "Simple Tree View",
                &mut |_| {},
            )
            .unwrap_err(),
            "Could not parse the Newick tree: Mismatch, 2 open vs 1 close parentheses."
        );
        assert_eq!(
            resolve_output_path(&newick, ""),
            work.join("SimpleTree.png")
        );
        assert_eq!(
            resolve_output_path(&newick, &work.to_string_lossy()),
            work.join("SimpleTree.png")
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
    fn branch_tree_reports_and_writes_png() {
        let work = temp_dir("branch");
        let newick = fixture(&work);
        let output = work.join("tree.png");
        let mut logs = Vec::new();
        let stats = simple_tree_view(
            &newick,
            &output,
            true,
            true,
            true,
            "Simple Tree View",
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
        assert_eq!(png_dimensions(&output), (1335, 473));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn cladogram_and_branchless_fallback_render() {
        let work = temp_dir("clado");
        let newick = fixture(&work);
        let cladogram = work.join("clado.png");
        let stats = simple_tree_view(
            &newick,
            &cladogram,
            false,
            true,
            true,
            "Cladogram",
            &mut |_| {},
        )
        .unwrap();
        assert_eq!(stats.leaves, 5);
        assert!(cladogram.is_file());

        let branchless = work.join("branchless.nwk");
        fs::write(&branchless, "((A,B),(C,D),E);").unwrap();
        let output = work.join("fallback.png");
        let stats = simple_tree_view(
            &branchless,
            &output,
            true,
            false,
            true,
            "Fallback",
            &mut |_| {},
        )
        .unwrap();
        assert_eq!(stats.leaves, 5);
        assert!(output.is_file());
        assert_eq!(png_dimensions(&cladogram), (1335, 473));
        assert_eq!(png_dimensions(&output), (1335, 473));
        let _ = fs::remove_dir_all(work);
    }
}
