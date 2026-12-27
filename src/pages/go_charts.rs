use std::fs::File;
use std::path::Path;

use gtk::cairo::{Context, FontSlant, FontWeight, Format, ImageSurface};

use super::go_common::{GoCompareRow, GoLevelRow};

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const X_LABEL_PAD: f64 = 8.0 * PT_TO_PX;
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const AXIS: (f64, f64, f64) = (0.0, 0.0, 0.0);
const CLASS_COLORS: [(&str, (f64, f64, f64)); 3] = [
    (
        "molecular_function",
        (
            0x1f as f64 / 255.0,
            0x77 as f64 / 255.0,
            0xb4 as f64 / 255.0,
        ),
    ),
    (
        "biological_process",
        (
            0x2c as f64 / 255.0,
            0xa0 as f64 / 255.0,
            0x2c as f64 / 255.0,
        ),
    ),
    (
        "cellular_component",
        (
            0xff as f64 / 255.0,
            0x7f as f64 / 255.0,
            0x0e as f64 / 255.0,
        ),
    ),
];
const DEFAULT_BAR_COLOR: (f64, f64, f64) = (
    0x7f as f64 / 255.0,
    0x7f as f64 / 255.0,
    0x7f as f64 / 255.0,
);
const CYCLE: [(&str, (f64, f64, f64)); 10] = [
    (
        "#1f77b4",
        (
            0x1f as f64 / 255.0,
            0x77 as f64 / 255.0,
            0xb4 as f64 / 255.0,
        ),
    ),
    (
        "#ff7f0e",
        (
            0xff as f64 / 255.0,
            0x7f as f64 / 255.0,
            0x0e as f64 / 255.0,
        ),
    ),
    (
        "#2ca02c",
        (
            0x2c as f64 / 255.0,
            0xa0 as f64 / 255.0,
            0x2c as f64 / 255.0,
        ),
    ),
    (
        "#d62728",
        (
            0xd6 as f64 / 255.0,
            0x27 as f64 / 255.0,
            0x28 as f64 / 255.0,
        ),
    ),
    (
        "#9467bd",
        (
            0x94 as f64 / 255.0,
            0x67 as f64 / 255.0,
            0xbd as f64 / 255.0,
        ),
    ),
    (
        "#8c564b",
        (
            0x8c as f64 / 255.0,
            0x56 as f64 / 255.0,
            0x4b as f64 / 255.0,
        ),
    ),
    (
        "#e377c2",
        (
            0xe3 as f64 / 255.0,
            0x77 as f64 / 255.0,
            0xc2 as f64 / 255.0,
        ),
    ),
    (
        "#7f7f7f",
        (
            0x7f as f64 / 255.0,
            0x7f as f64 / 255.0,
            0x7f as f64 / 255.0,
        ),
    ),
    (
        "#bcbd22",
        (
            0xbc as f64 / 255.0,
            0xbd as f64 / 255.0,
            0x22 as f64 / 255.0,
        ),
    ),
    (
        "#17becf",
        (
            0x17 as f64 / 255.0,
            0xbe as f64 / 255.0,
            0xcf as f64 / 255.0,
        ),
    ),
];

fn class_color(namespace: &str) -> (f64, f64, f64) {
    CLASS_COLORS
        .iter()
        .find(|(name, _)| *name == namespace)
        .map(|(_, color)| *color)
        .unwrap_or(DEFAULT_BAR_COLOR)
}

fn comparison_color(label: &str, index: usize) -> (f64, f64, f64) {
    CLASS_COLORS
        .iter()
        .find(|(name, _)| *name == label)
        .map(|(_, color)| *color)
        .unwrap_or_else(|| CYCLE[index % CYCLE.len()].1)
}

#[derive(Clone, Copy)]
enum TextAlign {
    Left,
    Center,
    Right,
}

fn text_metrics(context: &Context, value: &str, size: f64) -> (f64, f64, f64) {
    let _ = context.save();
    context.select_font_face("Sans", FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    let metrics = context
        .text_extents(value)
        .map(|extents| (extents.x_advance(), extents.height(), extents.y_bearing()))
        .unwrap_or((0.0, size, -size));
    let _ = context.restore();
    metrics
}

fn text_advance(context: &Context, value: &str, size: f64) -> f64 {
    text_metrics(context, value, size).0
}

fn draw_text(
    context: &Context,
    value: &str,
    x: f64,
    baseline: f64,
    size: f64,
    align: TextAlign,
    color: (f64, f64, f64),
) {
    let _ = context.save();
    context.select_font_face("Sans", FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let advance = text_advance(context, value, size);
    let start = match align {
        TextAlign::Left => x,
        TextAlign::Center => x - advance / 2.0,
        TextAlign::Right => x - advance,
    };
    context.move_to(start, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

fn fit_label(context: &Context, label: &str, max_width: f64, size: f64) -> String {
    if text_advance(context, label, size) <= max_width {
        return label.to_string();
    }
    let characters: Vec<char> = label.chars().collect();
    let suffix = "...";
    let mut low = 0usize;
    let mut high = characters.len();
    while low < high {
        let middle = (low + high + 1) / 2;
        let candidate: String = characters[..middle].iter().collect::<String>() + suffix;
        if text_advance(context, &candidate, size) <= max_width {
            low = middle;
        } else {
            high = middle - 1;
        }
    }
    characters[..low].iter().collect::<String>() + suffix
}

fn figure_size(width: u32, height: u32) -> (i32, i32) {
    (
        (width as f64).max(6.0 * DPI).round() as i32,
        (height as f64).max(2.5 * DPI).round() as i32,
    )
}

fn finish_png(surface: ImageSurface, out_path: &Path) -> Result<(), String> {
    surface.flush();
    let mut file = File::create(out_path).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())
}

fn draw_axes(context: &Context, plot_left: f64, plot_top: f64, plot_right: f64, plot_bottom: f64) {
    context.set_source_rgb(AXIS.0, AXIS.1, AXIS.2);
    context.set_line_width(0.8 * PT_TO_PX);
    context.move_to(plot_left, plot_top);
    context.line_to(plot_left, plot_bottom);
    context.line_to(plot_right, plot_bottom);
    let _ = context.stroke();
}

fn draw_y_tick(context: &Context, label: &str, y: f64, plot_left: f64, size: f64) {
    context.set_source_rgb(AXIS.0, AXIS.1, AXIS.2);
    context.set_line_width(0.8 * PT_TO_PX);
    context.move_to(plot_left - 3.5 * PT_TO_PX, y);
    context.line_to(plot_left, y);
    let _ = context.stroke();
    let baseline = y + size * 0.35;
    draw_text(
        context,
        label,
        plot_left - 7.0 * size / 20.0,
        baseline,
        size,
        TextAlign::Right,
        BLACK,
    );
}

fn draw_x_tick_and_label(context: &Context, x: f64, plot_bottom: f64, label: &str, size: f64) {
    context.set_source_rgb(AXIS.0, AXIS.1, AXIS.2);
    context.set_line_width(0.8 * PT_TO_PX);
    context.move_to(x, plot_bottom);
    context.line_to(x, plot_bottom + 3.5 * PT_TO_PX);
    let _ = context.stroke();
    let advance = text_advance(context, label, size);
    let baseline_y = plot_bottom + X_LABEL_PAD + advance;
    let _ = context.save();
    context.translate(x + size * 0.35, baseline_y);
    context.rotate(-std::f64::consts::FRAC_PI_2);
    context.select_font_face("Sans", FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(BLACK.0, BLACK.1, BLACK.2);
    context.move_to(0.0, 0.0);
    let _ = context.show_text(label);
    let _ = context.restore();
}

fn draw_y_axis_title(
    context: &Context,
    title: &str,
    x: f64,
    center_y: f64,
    size: f64,
    canvas_height: f64,
) {
    let available = (2.0 * center_y.min(canvas_height - center_y) - 4.0).max(20.0);
    let mut title_size = size;
    let mut advance = text_advance(context, title, title_size);
    if advance > available && advance > 0.0 {
        title_size = (title_size * available / advance).max(5.0 * PT_TO_PX);
        advance = text_advance(context, title, title_size);
    }
    let _ = context.save();
    context.translate(x, center_y);
    context.rotate(-std::f64::consts::FRAC_PI_2);
    context.select_font_face("Sans", FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(title_size);
    context.set_source_rgb(BLACK.0, BLACK.1, BLACK.2);
    context.move_to(-advance / 2.0, 0.0);
    let _ = context.show_text(title);
    let _ = context.restore();
}

fn layout_for_labels(
    context: &Context,
    labels: &[String],
    height: i32,
    label_size: f64,
    top: f64,
) -> (f64, Vec<String>) {
    let available = (height as f64 - top - 80.0).max(60.0);
    let max_advance = labels
        .iter()
        .map(|label| text_advance(context, label, label_size))
        .fold(0.0, f64::max);
    let bottom_margin = (max_advance + X_LABEL_PAD + 4.0).clamp(55.0, available);
    let fit_width = (bottom_margin - X_LABEL_PAD - 4.0).max(20.0);
    let fitted = labels
        .iter()
        .map(|label| fit_label(context, label, fit_width, label_size))
        .collect();
    (height as f64 - bottom_margin, fitted)
}

pub(crate) fn render_level_count_chart(
    rows: &[GoLevelRow],
    level: i64,
    out_path: &Path,
    width: u32,
    height: u32,
) -> Result<(), String> {
    let (width, height) = figure_size(width, height);
    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let title_size = 12.0 * PT_TO_PX;
    let axis_title_size = 10.0 * PT_TO_PX;
    let tick_size = 10.0 * PT_TO_PX;
    let label_size = 6.0 * PT_TO_PX;
    let top = 52.0;
    let plot_left = 80.0;
    let plot_right = width as f64 - 20.0;
    let (mut plot_bottom, labels) = layout_for_labels(
        &context,
        &rows.iter().map(|row| row.name.clone()).collect::<Vec<_>>(),
        height,
        label_size,
        top,
    );
    let plot_top = top;
    if plot_bottom <= plot_top + 20.0 {
        plot_bottom = (plot_top + 20.0).min(height as f64 - 20.0);
    }

    let max_count = rows.iter().map(|row| row.counts).max().unwrap_or(1).max(1);
    let min_count = rows.iter().map(|row| row.counts).min().unwrap_or(1).max(1);
    let min_exp = (min_count as f64).log10().floor().max(0.0);
    let max_exp = ((max_count as f64).log10().ceil()).max(min_exp + 1.0);
    let exponent_range = max_exp - min_exp;
    let map_y = |exponent: f64| {
        plot_bottom - (exponent - min_exp) / exponent_range * (plot_bottom - plot_top)
    };

    let band = if rows.is_empty() {
        0.0
    } else {
        (plot_right - plot_left) / rows.len() as f64
    };
    for (index, row) in rows.iter().enumerate() {
        let center = plot_left + band * (index as f64 + 0.5);
        let bar_width = band * 0.82;
        let exponent = (row.counts.max(1) as f64).log10();
        let top_y = map_y(exponent);
        let color = class_color(&row.namespace);
        context.set_source_rgb(color.0, color.1, color.2);
        context.rectangle(
            center - bar_width / 2.0,
            top_y,
            bar_width,
            (plot_bottom - top_y).max(0.0),
        );
        let _ = context.fill();
    }

    draw_axes(&context, plot_left, plot_top, plot_right, plot_bottom);

    let tick_step = ((exponent_range / 6.0).ceil()).max(1.0) as i64;
    let mut exponent = min_exp as i64;
    let max_exponent = max_exp as i64;
    while exponent <= max_exponent {
        let y = map_y(exponent as f64);
        draw_y_tick(&context, &format!("10^{exponent}"), y, plot_left, tick_size);
        exponent += tick_step;
    }
    if rows.is_empty() {
        draw_y_tick(&context, "10^0", map_y(0.0), plot_left, tick_size);
    }

    for (index, label) in labels.iter().enumerate() {
        let center = plot_left + band * (index as f64 + 0.5);
        draw_x_tick_and_label(&context, center, plot_bottom, label, label_size);
    }

    draw_text(
        &context,
        &format!("GO Classification At Level {level}"),
        width as f64 / 2.0,
        30.0,
        title_size,
        TextAlign::Center,
        BLACK,
    );
    draw_y_axis_title(
        &context,
        "Annotated genes (log10)",
        18.0,
        (plot_top + plot_bottom) / 2.0,
        axis_title_size,
        height as f64,
    );

    drop(context);
    finish_png(surface, out_path)
}

fn nice_step(range: f64, target: usize) -> f64 {
    let rough = range / target.max(1) as f64;
    if rough <= 0.0 {
        return 1.0;
    }
    let magnitude = 10f64.powf(rough.log10().floor());
    let normalized = rough / magnitude;
    let factor = if normalized <= 1.0 {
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
    factor * magnitude
}

fn format_tick(value: f64, step: f64) -> String {
    if step >= 1.0 {
        format!("{value:.0}")
    } else if step >= 0.1 {
        format!("{value:.1}")
    } else if step >= 0.01 {
        format!("{value:.2}")
    } else {
        format!("{value:.3}")
    }
}

fn unique_in_order<'a>(
    rows: &'a [GoCompareRow],
    pick: impl Fn(&'a GoCompareRow) -> &'a str,
) -> Vec<String> {
    let mut result: Vec<String> = Vec::new();
    for row in rows {
        let value = pick(row).to_string();
        if !result.contains(&value) {
            result.push(value);
        }
    }
    result
}

pub(crate) fn render_level_compare_chart(
    rows: &[GoCompareRow],
    level: i64,
    out_path: &Path,
    width: u32,
    height: u32,
) -> Result<(), String> {
    let (width, height) = figure_size(width, height);
    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let title_size = 12.0 * PT_TO_PX;
    let axis_title_size = 10.0 * PT_TO_PX;
    let tick_size = 10.0 * PT_TO_PX;
    let label_size = 6.0 * PT_TO_PX;
    let legend_size = 7.0 * PT_TO_PX;
    let top = 52.0;
    let plot_left = 80.0;
    let plot_right = width as f64 - 20.0;
    let descriptions = unique_in_order(rows, |row| &row.name);
    let species = unique_in_order(rows, |row| &row.label);
    let (plot_bottom, labels) = layout_for_labels(&context, &descriptions, height, label_size, top);
    let plot_top = top;

    let max_percent = rows.iter().map(|row| row.percent).fold(0.0f64, f64::max);
    let step = nice_step(if max_percent > 0.0 { max_percent } else { 1.0 }, 5);
    let y_max = if max_percent > 0.0 {
        ((max_percent / step).ceil()).max(1.0) * step
    } else {
        1.0
    };
    let map_y = |value: f64| plot_bottom - (value / y_max) * (plot_bottom - plot_top);

    let description_count = descriptions.len().max(1);
    let species_count = species.len().max(1);
    let band = (plot_right - plot_left) / description_count as f64;
    let bar_width = 0.8 / species_count as f64;
    for (position, description) in descriptions.iter().enumerate() {
        for (species_index, label) in species.iter().enumerate() {
            let percent = rows
                .iter()
                .find(|row| row.label == *label && row.name == *description)
                .map(|row| row.percent)
                .unwrap_or(0.0);
            let center = plot_left
                + band * (position as f64 + 0.5)
                + (species_index as f64 - (species.len() as f64 - 1.0) / 2.0) * bar_width * band;
            let width_px = bar_width * band * 0.92;
            let y = map_y(percent);
            let color = comparison_color(label, species_index);
            context.set_source_rgb(color.0, color.1, color.2);
            context.rectangle(
                center - width_px / 2.0,
                y,
                width_px,
                (plot_bottom - y).max(0.0),
            );
            let _ = context.fill();
        }
    }

    draw_axes(&context, plot_left, plot_top, plot_right, plot_bottom);

    let tick_count = (y_max / step).round().max(1.0) as usize;
    for index in 0..=tick_count {
        let value = index as f64 * step;
        if value > y_max + step * 0.25 {
            break;
        }
        draw_y_tick(
            &context,
            &format_tick(value, step),
            map_y(value),
            plot_left,
            tick_size,
        );
    }

    for (index, label) in labels.iter().enumerate() {
        let center = plot_left + band * (index as f64 + 0.5);
        draw_x_tick_and_label(&context, center, plot_bottom, label, label_size);
    }

    // Legend at the top right, matching the Python chart's title/labels.
    let legend_title = "Species";
    let max_label = species
        .iter()
        .map(|label| text_advance(&context, label, legend_size))
        .fold(text_advance(&context, legend_title, legend_size), f64::max);
    let legend_line = legend_size * 1.25;
    let legend_width = 22.0 + max_label;
    let legend_height = legend_line * (species.len() as f64 + 1.8);
    let legend_x = (plot_right - legend_width - 8.0).max(plot_left + 4.0);
    let legend_y = plot_top + 4.0;
    context.set_source_rgb(1.0, 1.0, 1.0);
    context.rectangle(legend_x, legend_y, legend_width, legend_height);
    let _ = context.fill_preserve();
    context.set_source_rgb(0.8, 0.8, 0.8);
    context.set_line_width(0.8 * PT_TO_PX);
    let _ = context.stroke();
    draw_text(
        &context,
        legend_title,
        legend_x + 8.0,
        legend_y + legend_line,
        legend_size,
        TextAlign::Left,
        BLACK,
    );
    for (index, label) in species.iter().enumerate() {
        let row_y = legend_y + legend_line * (index as f64 + 2.25);
        let color = comparison_color(label, index);
        context.set_source_rgb(color.0, color.1, color.2);
        context.rectangle(
            legend_x + 2.0,
            row_y - legend_size * 0.7,
            9.0,
            legend_size * 0.85,
        );
        let _ = context.fill();
        draw_text(
            &context,
            label,
            legend_x + 16.0,
            row_y,
            legend_size,
            TextAlign::Left,
            BLACK,
        );
    }

    draw_text(
        &context,
        &format!("GO Classification At Level {level}"),
        width as f64 / 2.0,
        30.0,
        title_size,
        TextAlign::Center,
        BLACK,
    );
    draw_y_axis_title(
        &context,
        "Percent of annotated genes",
        18.0,
        (plot_top + plot_bottom) / 2.0,
        axis_title_size,
        height as f64,
    );

    drop(context);
    finish_png(surface, out_path)
}
