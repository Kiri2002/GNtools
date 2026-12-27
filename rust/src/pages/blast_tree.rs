#![allow(deprecated)]

use std::fs::{self, File};
use std::path::{Path, PathBuf};

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};

const DPI: f64 = 300.0;
const PT_TO_PX: f64 = DPI / 72.0;

const HIGH_COLOR: (f64, f64, f64) = (26.0 / 255.0, 152.0 / 255.0, 80.0 / 255.0);
const MED_COLOR: (f64, f64, f64) = (253.0 / 255.0, 174.0 / 255.0, 97.0 / 255.0);
const LOW_COLOR: (f64, f64, f64) = (215.0 / 255.0, 48.0 / 255.0, 39.0 / 255.0);

const TITLE: &str = "Maximum Likelihood Phylogenetic Tree (RAxML-NG)";
const LEGEND_TITLE: &str = "Bootstrap support (%)";

#[derive(Clone, Debug, Default, PartialEq)]
struct Tree {
    name: Option<String>,
    support: Option<f64>,
    branch_length: Option<f64>,
    children: Vec<Tree>,
}

impl Tree {
    fn leaf_count(&self) -> usize {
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
            return Err("missing branch length after ':'".to_string());
        }
        let text: String = self.chars[start..self.pos].iter().collect();
        text.parse::<f64>()
            .map(Some)
            .map_err(|_| format!("invalid branch length '{text}'"))
    }

    fn parse_subtree(&mut self) -> Result<Tree, String> {
        self.skip_ws_and_comments()?;
        if self.peek() == Some('(') {
            self.pos += 1;
            self.skip_ws_and_comments()?;
            let mut children = vec![self.parse_subtree()?];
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
            let raw_name = self.parse_label()?;
            let branch_length = self.parse_branch_length()?;
            let mut node = Tree {
                name: None,
                support: None,
                branch_length,
                children,
            };
            if let Some(raw_name) = raw_name {
                match raw_name.trim().parse::<f64>() {
                    Ok(value) => node.support = Some(value),
                    Err(_) => node.name = Some(raw_name),
                }
            }
            Ok(node)
        } else {
            let name = self
                .parse_label()?
                .ok_or_else(|| "expected a node label".to_string())?;
            let branch_length = self.parse_branch_length()?;
            Ok(Tree {
                name: Some(name),
                support: None,
                branch_length,
                children: Vec::new(),
            })
        }
    }
}

fn parse_newick(input: &str) -> Result<Tree, String> {
    let mut parser = NewickParser::new(input);
    parser.skip_ws_and_comments()?;
    if parser.pos >= parser.chars.len() {
        return Err("the Newick tree is empty".to_string());
    }
    let tree = parser.parse_subtree()?;
    parser.skip_ws_and_comments()?;
    if parser.peek() == Some(';') {
        parser.pos += 1;
        parser.skip_ws_and_comments()?;
    }
    if parser.pos < parser.chars.len() {
        let rest: String = parser.chars[parser.pos..].iter().take(30).collect();
        return Err(format!("unexpected trailing content '{rest}'"));
    }
    Ok(tree)
}

#[derive(Clone)]
struct GraphNode {
    name: Option<String>,
    support: Option<f64>,
    children: Vec<usize>,
    edge_len: f64,
}

fn flatten_graph(node: &Tree, edge_len: f64, nodes: &mut Vec<GraphNode>) -> usize {
    let id = nodes.len();
    nodes.push(GraphNode {
        name: node.name.clone(),
        support: node.support,
        children: Vec::new(),
        edge_len,
    });
    let child_ids: Vec<usize> = node
        .children
        .iter()
        .map(|child| flatten_graph(child, child.branch_length.unwrap_or(0.0), nodes))
        .collect();
    nodes[id].children = child_ids;
    id
}

fn distances_from(start: usize, adjacency: &[Vec<(usize, f64)>]) -> Vec<f64> {
    let mut distances = vec![f64::NAN; adjacency.len()];
    let mut stack = vec![(start, usize::MAX, 0.0)];
    while let Some((node, parent, distance)) = stack.pop() {
        distances[node] = distance;
        for &(next, weight) in &adjacency[node] {
            if next != parent {
                stack.push((next, node, distance + weight));
            }
        }
    }
    distances
}

fn farthest_leaf(start: usize, leaves: &[usize], adjacency: &[Vec<(usize, f64)>]) -> (usize, f64) {
    let distances = distances_from(start, adjacency);
    let mut best_leaf = start;
    let mut best_distance = f64::NEG_INFINITY;
    for &leaf in leaves {
        let distance = distances[leaf];
        if distance > best_distance {
            best_distance = distance;
            best_leaf = leaf;
        }
    }
    (best_leaf, best_distance)
}

fn path_between(start: usize, end: usize, adjacency: &[Vec<(usize, f64)>]) -> Vec<usize> {
    let mut parent = vec![usize::MAX; adjacency.len()];
    parent[start] = start;
    let mut stack = vec![start];
    while let Some(node) = stack.pop() {
        if node == end {
            break;
        }
        for &(next, _) in &adjacency[node] {
            if parent[next] == usize::MAX {
                parent[next] = node;
                stack.push(next);
            }
        }
    }
    if parent[end] == usize::MAX {
        return Vec::new();
    }
    let mut path = Vec::new();
    let mut current = end;
    loop {
        path.push(current);
        if current == start {
            break;
        }
        current = parent[current];
    }
    path.reverse();
    path
}

fn edge_weight(adjacency: &[Vec<(usize, f64)>], from: usize, to: usize) -> Option<f64> {
    adjacency[from]
        .iter()
        .find(|&&(node, _)| node == to)
        .map(|&(_, weight)| weight)
}

struct OrientedNode {
    name: Option<String>,
    support: Option<f64>,
    branch_length: f64,
    children: Vec<usize>,
}

fn orient_tree(
    id: usize,
    parent: usize,
    adjacency: &[Vec<(usize, f64)>],
    graph: &[GraphNode],
    branch_length: f64,
    oriented: &mut Vec<OrientedNode>,
) -> usize {
    let index = oriented.len();
    oriented.push(OrientedNode {
        name: graph[id].name.clone(),
        support: graph[id].support,
        branch_length,
        children: Vec::new(),
    });
    let mut child_ids = Vec::new();
    for &(next, weight) in &adjacency[id] {
        if next != parent {
            let child = orient_tree(next, id, adjacency, graph, weight, oriented);
            child_ids.push(child);
        }
    }
    oriented[index].children = child_ids;
    index
}

fn materialize_tree(index: usize, oriented: &[OrientedNode]) -> Tree {
    let children = oriented[index]
        .children
        .iter()
        .map(|&child| materialize_tree(child, oriented))
        .collect();
    Tree {
        name: oriented[index].name.clone(),
        support: oriented[index].support,
        branch_length: Some(oriented[index].branch_length),
        children,
    }
}

fn midpoint_root(tree: Tree) -> Tree {
    let mut graph = Vec::new();
    flatten_graph(&tree, 0.0, &mut graph);
    let leaves: Vec<usize> = graph
        .iter()
        .enumerate()
        .filter(|(_, node)| node.children.is_empty())
        .map(|(index, _)| index)
        .collect();
    if leaves.len() < 2 {
        return tree;
    }

    let mut adjacency: Vec<Vec<(usize, f64)>> = vec![Vec::new(); graph.len()];
    for (id, node) in graph.iter().enumerate() {
        for &child in &node.children {
            let weight = graph[child].edge_len;
            adjacency[id].push((child, weight));
            adjacency[child].push((id, weight));
        }
    }

    let (first, _) = farthest_leaf(leaves[0], &leaves, &adjacency);
    let (second, diameter) = farthest_leaf(first, &leaves, &adjacency);
    if diameter <= 0.0 {
        return tree;
    }

    let path = path_between(first, second, &adjacency);
    if path.len() < 2 {
        return tree;
    }
    let half = diameter / 2.0;
    let epsilon = 1e-12 * diameter.max(1.0);
    let mut remaining = half;
    let mut split_edge = None;
    for pair in path.windows(2) {
        let (from, to) = (pair[0], pair[1]);
        let weight = edge_weight(&adjacency, from, to).unwrap_or(0.0);
        if remaining < weight - epsilon {
            split_edge = Some((from, to, weight, remaining));
            break;
        }
        remaining -= weight;
        if remaining <= epsilon {
            // The midpoint is exactly on a node. Split the incoming edge at
            // its far end so the new root is still bifurcating, giving the
            // original node a zero-length branch and keeping its support.
            split_edge = Some((from, to, weight, weight));
            break;
        }
    }

    let Some((from, to, weight, from_distance)) = split_edge else {
        return tree;
    };
    let new_root = graph.len();
    graph.push(GraphNode {
        name: None,
        support: None,
        children: Vec::new(),
        edge_len: 0.0,
    });
    adjacency.push(Vec::new());
    adjacency[from].retain(|&(node, _)| node != to);
    adjacency[to].retain(|&(node, _)| node != from);
    let to_distance = weight - from_distance;
    adjacency[new_root].push((from, from_distance));
    adjacency[from].push((new_root, from_distance));
    adjacency[new_root].push((to, to_distance));
    adjacency[to].push((new_root, to_distance));

    let mut oriented = Vec::new();
    let oriented_root = orient_tree(new_root, usize::MAX, &adjacency, &graph, 0.0, &mut oriented);
    let mut rooted = materialize_tree(oriented_root, &oriented);
    rooted.branch_length = None;
    rooted
}

fn ladderize(tree: &mut Tree) {
    for child in &mut tree.children {
        ladderize(child);
    }
    tree.children.sort_by_key(Tree::leaf_count);
}

struct LayoutNode {
    name: Option<String>,
    support: Option<f64>,
    depth: f64,
    y: f64,
    parent: Option<usize>,
    children: Vec<usize>,
}

fn flatten_layout(
    tree: &Tree,
    depth: f64,
    parent: Option<usize>,
    nodes: &mut Vec<LayoutNode>,
) -> usize {
    let index = nodes.len();
    nodes.push(LayoutNode {
        name: tree.name.clone(),
        support: tree.support,
        depth,
        y: 0.0,
        parent,
        children: Vec::new(),
    });
    let child_ids: Vec<usize> = tree
        .children
        .iter()
        .map(|child| {
            flatten_layout(
                child,
                depth + child.branch_length.unwrap_or(0.0),
                Some(index),
                nodes,
            )
        })
        .collect();
    nodes[index].children = child_ids;
    index
}

fn apply_unit_depths(index: usize, depth: f64, nodes: &mut [LayoutNode]) {
    nodes[index].depth = depth;
    let children = nodes[index].children.clone();
    for child in children {
        apply_unit_depths(child, depth + 1.0, nodes);
    }
}

fn assign_layout_y(index: usize, nodes: &mut [LayoutNode], next_leaf: &mut usize) -> f64 {
    if nodes[index].children.is_empty() {
        let y = *next_leaf as f64;
        *next_leaf += 1;
        nodes[index].y = y;
        y
    } else {
        let children = nodes[index].children.clone();
        let mut sum = 0.0;
        for &child in &children {
            sum += assign_layout_y(child, nodes, next_leaf);
        }
        let y = sum / children.len() as f64;
        nodes[index].y = y;
        y
    }
}

#[derive(Clone, Copy)]
enum TextAlign {
    Left,
    Center,
    Right,
}

fn draw_text(
    context: &Context,
    value: &str,
    x: f64,
    y: f64,
    size: f64,
    align: TextAlign,
    color: (f64, f64, f64),
) {
    let _ = context.save();
    context.select_font_face("Sans", FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let advance = context
        .text_extents(value)
        .map(|extents| extents.x_advance())
        .unwrap_or(0.0);
    let start = match align {
        TextAlign::Left => x,
        TextAlign::Center => x - advance / 2.0,
        TextAlign::Right => x - advance,
    };
    context.move_to(start, y);
    let _ = context.show_text(value);
    let _ = context.restore();
}

fn text_width(context: &Context, value: &str, size: f64) -> f64 {
    let _ = context.save();
    context.select_font_face("Sans", FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    let width = context
        .text_extents(value)
        .map(|extents| extents.x_advance())
        .unwrap_or(0.0);
    let _ = context.restore();
    width
}

fn fill_circle(
    context: &Context,
    center_x: f64,
    center_y: f64,
    radius: f64,
    fill: (f64, f64, f64),
    stroke_width: f64,
) {
    context.new_path();
    context.arc(center_x, center_y, radius, 0.0, std::f64::consts::TAU);
    context.set_source_rgb(fill.0, fill.1, fill.2);
    let _ = context.fill_preserve();
    context.set_source_rgb(0.0, 0.0, 0.0);
    context.set_line_width(stroke_width);
    let _ = context.stroke();
}

fn format_general(value: f64) -> String {
    if value.fract() == 0.0 {
        format!("{value:.0}")
    } else {
        let mut text = format!("{value:.6}");
        while text.ends_with('0') {
            text.pop();
        }
        if text.ends_with('.') {
            text.pop();
        }
        text
    }
}

fn render_tree_png(tree: &Tree, output: &Path) -> Result<(), String> {
    let mut nodes = Vec::new();
    flatten_layout(tree, 0.0, None, &mut nodes);
    let mut max_depth = nodes.iter().map(|node| node.depth).fold(0.0_f64, f64::max);
    if max_depth == 0.0 {
        apply_unit_depths(0, 0.0, &mut nodes);
        max_depth = nodes.iter().map(|node| node.depth).fold(0.0_f64, f64::max);
    }
    let mut next_leaf = 0usize;
    assign_layout_y(0, &mut nodes, &mut next_leaf);
    let leaves = next_leaf;

    let width = 10.0 * DPI;
    let height = 6.0_f64.max(leaves as f64 * 0.4) * DPI;
    let surface = ImageSurface::create(Format::ARgb32, width.round() as i32, height.round() as i32)
        .map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;

    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let span_x = max_depth.max(1.0);
    let x_min = -0.02 * span_x;
    let x_max = 1.35 * span_x;
    let y_min = -2.5;
    let y_max = leaves as f64 + 1.0;
    let plot_left = 0.03 * width;
    let plot_right = 0.99 * width;
    let plot_top = 0.07 * height;
    let plot_bottom = 0.97 * height;
    let map_x = |value: f64| -> f64 {
        plot_left + (value - x_min) / (x_max - x_min) * (plot_right - plot_left)
    };
    let map_y = |value: f64| -> f64 {
        plot_bottom - (value - y_min) / (y_max - y_min) * (plot_bottom - plot_top)
    };

    let branch_width = 1.2 * PT_TO_PX;
    context.set_source_rgb(0.0, 0.0, 0.0);
    context.set_line_width(branch_width);
    for node in &nodes {
        if let Some(parent) = node.parent {
            let y = map_y(node.y);
            context.move_to(map_x(nodes[parent].depth), y);
            context.line_to(map_x(node.depth), y);
            let _ = context.stroke();
        }
    }
    for node in &nodes {
        if node.children.is_empty() {
            continue;
        }
        let mut low = f64::INFINITY;
        let mut high = f64::NEG_INFINITY;
        for &child in &node.children {
            low = low.min(nodes[child].y);
            high = high.max(nodes[child].y);
        }
        let x = map_x(node.depth);
        context.move_to(x, map_y(low));
        context.line_to(x, map_y(high));
        let _ = context.stroke();
    }

    let label_size = 10.0 * PT_TO_PX;
    for node in &nodes {
        if node.children.is_empty() {
            if let Some(name) = node.name.as_deref() {
                let x = map_x(node.depth + max_depth * 0.01);
                let y = map_y(node.y) + label_size * 0.35;
                draw_text(
                    &context,
                    name,
                    x,
                    y,
                    label_size,
                    TextAlign::Left,
                    (0.0, 0.0, 0.0),
                );
            }
        }
    }

    let mut max_support = f64::NEG_INFINITY;
    let mut has_support = false;
    for node in &nodes {
        if !node.children.is_empty() {
            if let Some(support) = node.support {
                has_support = true;
                max_support = max_support.max(support);
            }
        }
    }
    let scale100 = !has_support || max_support > 1.0;
    let (high_cutoff, medium_cutoff) = if scale100 { (90.0, 70.0) } else { (0.9, 0.7) };
    let support_radius = (50.0 / std::f64::consts::PI).sqrt() * PT_TO_PX;
    let support_text_size = 8.0 * PT_TO_PX;
    for node in &nodes {
        let Some(support) = node.support else {
            continue;
        };
        if node.parent.is_none() || node.children.is_empty() {
            continue;
        }
        let color = if support >= high_cutoff {
            HIGH_COLOR
        } else if support >= medium_cutoff {
            MED_COLOR
        } else {
            LOW_COLOR
        };
        fill_circle(
            &context,
            map_x(node.depth),
            map_y(node.y),
            support_radius,
            color,
            0.5 * PT_TO_PX,
        );
        let label = if scale100 {
            format!("{support:.0}")
        } else {
            format!("{support:.2}")
        };
        let x = map_x(node.depth - max_depth * 0.008);
        let y = map_y(node.y + 0.15) + support_text_size * 0.2;
        draw_text(
            &context,
            &label,
            x,
            y,
            support_text_size,
            TextAlign::Right,
            (0.2, 0.2, 0.2),
        );
    }

    let legend_title_size = 10.0 * PT_TO_PX;
    let legend_entry_size = 9.0 * PT_TO_PX;
    let legend_marker_radius = 4.0 * PT_TO_PX;
    let entries = [
        (
            format!("High (≥{})", format_general(high_cutoff)),
            HIGH_COLOR,
        ),
        (
            format!(
                "Medium ({}–{})",
                format_general(medium_cutoff),
                format_general(high_cutoff)
            ),
            MED_COLOR,
        ),
        (
            format!("Low (<{})", format_general(medium_cutoff)),
            LOW_COLOR,
        ),
    ];
    let padding = 4.0 * PT_TO_PX;
    let right = plot_right - padding;
    let max_label_width = entries
        .iter()
        .map(|(label, _)| text_width(&context, label, legend_entry_size))
        .fold(0.0_f64, f64::max);
    let entry_text_x = right - max_label_width;
    let marker_x = entry_text_x - legend_marker_radius - 3.0 * PT_TO_PX;
    let title_width = text_width(&context, LEGEND_TITLE, legend_title_size);
    let content_left = (right - title_width).min(marker_x - legend_marker_radius);
    let title_line_height = legend_title_size * 1.6;
    let entry_line_height = legend_entry_size * 1.6;
    let block_height = title_line_height + 3.0 * entry_line_height;
    let legend_top = (plot_bottom - padding - block_height).max(plot_top + padding);
    let legend_title_baseline = legend_top + title_line_height * 0.5 + legend_title_size * 0.35;
    draw_text(
        &context,
        LEGEND_TITLE,
        content_left,
        legend_title_baseline,
        legend_title_size,
        TextAlign::Left,
        (0.0, 0.0, 0.0),
    );
    for (index, (label, color)) in entries.iter().enumerate() {
        let row_top = legend_top + title_line_height + index as f64 * entry_line_height;
        let center_y = row_top + entry_line_height * 0.5;
        fill_circle(
            &context,
            marker_x,
            center_y,
            legend_marker_radius,
            *color,
            0.5 * PT_TO_PX,
        );
        let baseline = center_y + legend_entry_size * 0.35;
        draw_text(
            &context,
            label,
            entry_text_x,
            baseline,
            legend_entry_size,
            TextAlign::Left,
            (0.0, 0.0, 0.0),
        );
    }

    let title_size = 14.0 * PT_TO_PX;
    let title_baseline = plot_top - title_size * 0.65;
    draw_text(
        &context,
        TITLE,
        (plot_left + plot_right) / 2.0,
        title_baseline,
        title_size,
        TextAlign::Center,
        (0.0, 0.0, 0.0),
    );

    drop(context);
    surface.flush();
    let mut file = File::create(output).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())
}

fn load_tree(tree_file: &Path) -> Result<Tree, String> {
    if !tree_file.is_file() {
        return Err(format!(
            "Tree file not found: {}",
            tree_file.to_string_lossy()
        ));
    }
    let text = fs::read_to_string(tree_file).map_err(|error| {
        format!(
            "Failed to read tree file {}: {error}",
            tree_file.to_string_lossy()
        )
    })?;
    if text.trim().is_empty() {
        return Err(format!(
            "Tree file is empty: {}",
            tree_file.to_string_lossy()
        ));
    }
    parse_newick(&text).map_err(|error| format!("Invalid Newick tree: {error}"))
}

pub(crate) fn draw_blast_tree(
    tree_file: &Path,
    output_file: Option<&Path>,
) -> Result<PathBuf, String> {
    let mut tree = load_tree(tree_file)?;
    tree = midpoint_root(tree);
    ladderize(&mut tree);

    let output_path = match output_file {
        Some(path) => path.to_path_buf(),
        None => tree_file
            .parent()
            .map(|directory| directory.join("blast_tree_bootstrap.png"))
            .unwrap_or_else(|| PathBuf::from("blast_tree_bootstrap.png")),
    };
    render_tree_png(&tree, &output_path)?;
    Ok(output_path)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/blast_tree")
            .join(name)
    }

    fn leaf_names(tree: &Tree) -> Vec<String> {
        if tree.children.is_empty() {
            vec![tree.name.clone().unwrap_or_default()]
        } else {
            tree.children.iter().flat_map(leaf_names).collect()
        }
    }

    fn leaf_branch_length(tree: &Tree, target: &str) -> Option<f64> {
        if tree.children.is_empty() {
            if tree.name.as_deref() == Some(target) {
                return tree.branch_length;
            }
        } else {
            for child in &tree.children {
                if let Some(length) = leaf_branch_length(child, target) {
                    return Some(length);
                }
            }
        }
        None
    }

    fn leaf_distances(tree: &Tree) -> Vec<(String, f64)> {
        fn walk(tree: &Tree, distance: f64, out: &mut Vec<(String, f64)>) {
            if tree.children.is_empty() {
                out.push((tree.name.clone().unwrap_or_default(), distance));
            } else {
                for child in &tree.children {
                    walk(child, distance + child.branch_length.unwrap_or(0.0), out);
                }
            }
        }
        let mut out = Vec::new();
        walk(tree, 0.0, &mut out);
        out
    }

    #[test]
    fn parses_newick_leaf_count_and_branch_lengths() {
        let text = fs::read_to_string(fixture("small.nwk")).unwrap();
        let tree = parse_newick(&text).unwrap();
        assert_eq!(tree.leaf_count(), 5);
        assert_eq!(leaf_names(&tree), vec!["A", "B", "C", "D", "E"]);
        assert_eq!(leaf_branch_length(&tree, "A"), Some(1.0));
        assert_eq!(leaf_branch_length(&tree, "C"), Some(2.5));
        assert_eq!(leaf_branch_length(&tree, "E"), Some(0.5));
        assert_eq!(tree.children.len(), 2);
        assert_eq!(tree.children[0].support, Some(80.0));
        assert_eq!(tree.children[1].support, Some(60.0));
        assert_eq!(tree.children[0].children[0].support, Some(95.0));

        let quoted =
            parse_newick("(('Sample A'[note]:1.0,'It''s B':2.0)95:0.5,[ignored]C:1);").unwrap();
        assert_eq!(leaf_names(&quoted), vec!["Sample A", "It's B", "C"]);
        assert_eq!(leaf_branch_length(&quoted, "It's B"), Some(2.0));
    }

    #[test]
    fn missing_and_invalid_tree_files_are_errors() {
        let missing = std::env::temp_dir().join(format!(
            "gntools-rs-blast-tree-missing-{}.nwk",
            std::process::id()
        ));
        let _ = fs::remove_file(&missing);
        let error = draw_blast_tree(&missing, None).unwrap_err();
        assert!(error.contains("not found"), "unexpected error: {error}");

        let work = std::env::temp_dir().join(format!(
            "gntools-rs-blast-tree-invalid-{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&work);
        fs::create_dir_all(&work).unwrap();
        let empty = work.join("empty.nwk");
        fs::write(&empty, "   \n").unwrap();
        assert!(draw_blast_tree(&empty, None).is_err());
        let invalid = work.join("invalid.nwk");
        fs::write(&invalid, "(((A:1,B:2)").unwrap();
        assert!(draw_blast_tree(&invalid, None).is_err());
        let _ = fs::remove_dir_all(&work);
    }

    #[test]
    fn drawing_fixture_writes_png() {
        let work =
            std::env::temp_dir().join(format!("gntools-rs-blast-tree-draw-{}", std::process::id()));
        let _ = fs::remove_dir_all(&work);
        fs::create_dir_all(&work).unwrap();
        let input = work.join("small.nwk");
        fs::copy(fixture("small.nwk"), &input).unwrap();

        let explicit = work.join("tree.png");
        let returned = draw_blast_tree(&input, Some(&explicit)).unwrap();
        assert_eq!(returned, explicit);
        let bytes = fs::read(&returned).unwrap();
        assert!(bytes.starts_with(&[0x89, b'P', b'N', b'G', 0x0d, 0x0a, 0x1a, 0x0a]));
        assert!(bytes.len() > 10_000);

        let default_returned = draw_blast_tree(&input, None).unwrap();
        assert_eq!(default_returned, work.join("blast_tree_bootstrap.png"));
        assert!(default_returned.is_file());
        let default_bytes = fs::read(&default_returned).unwrap();
        assert!(default_bytes.starts_with(&[0x89, b'P', b'N', b'G']));
        let _ = fs::remove_dir_all(&work);
    }

    #[test]
    fn midpoint_rooting_and_ladderize_preserve_leaves() {
        let text = fs::read_to_string(fixture("asymmetric.nwk")).unwrap();
        let parsed = parse_newick(&text).unwrap();
        let mut rooted = midpoint_root(parsed);
        ladderize(&mut rooted);

        assert_eq!(rooted.leaf_count(), 3);
        assert_eq!(leaf_names(&rooted), vec!["C", "A", "B"]);
        let distances = leaf_distances(&rooted);
        let by_name = |name: &str| {
            distances
                .iter()
                .find(|(leaf, _)| leaf == name)
                .map(|(_, distance)| *distance)
                .unwrap()
        };
        assert!((by_name("B") - 4.0).abs() < 1e-9);
        assert!((by_name("C") - 4.0).abs() < 1e-9);
        assert!((by_name("A") - 3.0).abs() < 1e-9);

        fn assert_ladderized(tree: &Tree) {
            let counts: Vec<usize> = tree.children.iter().map(Tree::leaf_count).collect();
            for pair in counts.windows(2) {
                assert!(pair[0] <= pair[1], "children are not ladderized");
            }
            for child in &tree.children {
                assert_ladderized(child);
            }
        }
        assert_ladderized(&rooted);
    }
}
