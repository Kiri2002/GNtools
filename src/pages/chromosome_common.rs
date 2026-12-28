use std::collections::HashMap;
use std::fs::{self, File};
use std::path::Path;

use gtk::cairo::{Context, FontSlant, FontWeight};

use super::biosequence_common::TextAlign;
use super::python_numeric::parse_python_float;
use super::table_cast::py_splitlines;

const FONT_FAMILY: &str = "Sans";

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct GeneRecord {
    pub(crate) chromosome: String,
    pub(crate) start: i64,
    pub(crate) end: i64,
    pub(crate) id: String,
}

#[derive(Clone, Copy)]
pub(crate) enum TextVertical {
    Center,
    Bottom,
}

pub(crate) fn read_text(path: &Path) -> Result<String, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    Ok(String::from_utf8_lossy(&bytes)
        .replace("\r\n", "\n")
        .replace('\r', "\n"))
}

pub(crate) fn read_genes(
    path: &Path,
    has_header: bool,
    log: &mut dyn FnMut(&str),
) -> Result<Vec<GeneRecord>, String> {
    let content = read_text(path)?;
    let mut genes = Vec::new();
    let mut first = true;
    for (index, line) in py_splitlines(&content).iter().enumerate() {
        let line_number = index + 1;
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        if first {
            first = false;
            if has_header {
                continue;
            }
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 4 {
            log(&format!("[GeneLocation] Skip short line {line_number}"));
            continue;
        }
        let (Some(start_value), Some(end_value)) = (
            parse_python_float(columns[1]),
            parse_python_float(columns[2]),
        ) else {
            log(&format!(
                "[GeneLocation] Skip non-numeric line {line_number}"
            ));
            continue;
        };
        let mut start = start_value as i64;
        let mut end = end_value as i64;
        if end < start {
            std::mem::swap(&mut start, &mut end);
        }
        genes.push(GeneRecord {
            chromosome: columns[0].to_string(),
            start,
            end,
            id: columns[3].to_string(),
        });
    }
    if genes.is_empty() {
        return Err("No gene rows found (need chromosome, start, end and ID columns).".to_string());
    }
    Ok(genes)
}

pub(crate) fn chromosome_layout(genes: &[GeneRecord]) -> (Vec<String>, HashMap<String, i64>) {
    let mut order = Vec::new();
    let mut lengths = HashMap::new();
    for gene in genes {
        if !lengths.contains_key(&gene.chromosome) {
            order.push(gene.chromosome.clone());
            lengths.insert(gene.chromosome.clone(), 0);
        }
        if let Some(length) = lengths.get_mut(&gene.chromosome) {
            *length = (*length).max(gene.end);
        }
    }
    (order, lengths)
}

pub(crate) fn parse_color(text: &str) -> Option<(f64, f64, f64)> {
    let cleaned = text.trim().strip_prefix('#').unwrap_or(text.trim());
    let bytes = cleaned.as_bytes();
    let (red, green, blue) = if bytes.len() == 3 {
        let digit = |value: u8| char::from(value).to_digit(16);
        (
            digit(bytes[0])? * 17,
            digit(bytes[1])? * 17,
            digit(bytes[2])? * 17,
        )
    } else if bytes.len() == 6 {
        let pair = |high: u8, low: u8| -> Option<u32> {
            let high = char::from(high).to_digit(16)?;
            let low = char::from(low).to_digit(16)?;
            Some(high * 16 + low)
        };
        (
            pair(bytes[0], bytes[1])?,
            pair(bytes[2], bytes[3])?,
            pair(bytes[4], bytes[5])?,
        )
    } else {
        return None;
    };
    Some((
        f64::from(red) / 255.0,
        f64::from(green) / 255.0,
        f64::from(blue) / 255.0,
    ))
}

pub(crate) fn hex_rgb(value: u32) -> (f64, f64, f64) {
    (
        f64::from((value >> 16) & 0xff) / 255.0,
        f64::from((value >> 8) & 0xff) / 255.0,
        f64::from(value & 0xff) / 255.0,
    )
}

const YLORRD: [u32; 17] = [
    0xffffcc, 0xfff6b6, 0xffeda0, 0xfee38b, 0xfed976, 0xfec561, 0xfeb24c, 0xfd9f44, 0xfd8c3c,
    0xfc6c33, 0xfc4d2a, 0xef3323, 0xe2191c, 0xcf0c21, 0xbb0026, 0x9d0026, 0x800026,
];

pub(crate) fn ylorrd_color(value: f64) -> (f64, f64, f64) {
    let position = value.clamp(0.0, 1.0) * (YLORRD.len() - 1) as f64;
    let index = position.floor() as usize;
    if index >= YLORRD.len() - 1 {
        return hex_rgb(YLORRD[YLORRD.len() - 1]);
    }
    let low = hex_rgb(YLORRD[index]);
    let high = hex_rgb(YLORRD[index + 1]);
    let fraction = position - index as f64;
    (
        low.0 + (high.0 - low.0) * fraction,
        low.1 + (high.1 - low.1) * fraction,
        low.2 + (high.2 - low.2) * fraction,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn draw_text_rotated(
    context: &Context,
    value: &str,
    x: f64,
    y: f64,
    size: f64,
    color: (f64, f64, f64),
    angle_degrees: f64,
    align: TextAlign,
    vertical: TextVertical,
    bold: bool,
) {
    let _ = context.save();
    context.translate(x, y);
    context.rotate(-angle_degrees.to_radians());
    context.select_font_face(
        FONT_FAMILY,
        FontSlant::Normal,
        if bold {
            FontWeight::Bold
        } else {
            FontWeight::Normal
        },
    );
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let extents = context.text_extents(value).ok();
    let width = extents.map(|value| value.x_advance()).unwrap_or(0.0);
    let height = extents.map(|value| value.height()).unwrap_or(size);
    let y_bearing = extents.map(|value| value.y_bearing()).unwrap_or(-size);
    let start_x = match align {
        TextAlign::Left => 0.0,
        TextAlign::Center => -width / 2.0,
        TextAlign::Right => -width,
    };
    let baseline = match vertical {
        TextVertical::Center => -y_bearing - height / 2.0,
        TextVertical::Bottom => -y_bearing - height,
    };
    context.move_to(start_x, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

pub(crate) fn draw_polygon(context: &Context, points: &[(f64, f64)]) {
    let Some((first, rest)) = points.split_first() else {
        return;
    };
    context.move_to(first.0, first.1);
    for point in rest {
        context.line_to(point.0, point.1);
    }
    context.close_path();
}

pub(crate) fn draw_polyline(context: &Context, points: &[(f64, f64)]) {
    let Some((first, rest)) = points.split_first() else {
        return;
    };
    context.move_to(first.0, first.1);
    for point in rest {
        context.line_to(point.0, point.1);
    }
}

pub(crate) fn save_png(surface: &gtk::cairo::ImageSurface, out_png: &Path) -> Result<(), String> {
    surface.flush();
    let mut file = File::create(out_png).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_path(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-chromosome-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        std::env::temp_dir().join(unique)
    }

    #[test]
    fn reads_gene_rows_and_skips_bad_lines() {
        let work = temp_path("genes");
        fs::create_dir_all(&work).unwrap();
        let table = work.join("genes.tsv");
        fs::write(
            &table,
            concat!(
                "# comment\n",
                "chr\tstart\tend\tid\n",
                "chr2\t200\t100\tGeneB\n",
                "short\t1\t2\n",
                "chr1\tbad\t50\tGeneC\n",
                "chr1\t10.9\t20.2\tGeneD\n"
            ),
        )
        .unwrap();
        let mut logs = Vec::new();
        let genes =
            read_genes(&table, true, &mut |message| logs.push(message.to_string())).unwrap();
        assert_eq!(genes.len(), 2);
        assert_eq!(genes[0].id, "GeneB");
        assert_eq!(genes[0].start, 100);
        assert_eq!(genes[0].end, 200);
        assert_eq!(genes[1].id, "GeneD");
        assert_eq!(genes[1].start, 10);
        assert_eq!(genes[1].end, 20);
        assert_eq!(
            logs,
            vec![
                "[GeneLocation] Skip short line 4",
                "[GeneLocation] Skip non-numeric line 5"
            ]
        );
        let (order, lengths) = chromosome_layout(&genes);
        assert_eq!(order, vec!["chr2", "chr1"]);
        assert_eq!(lengths["chr2"], 200);
        assert_eq!(lengths["chr1"], 20);
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn parses_colors_and_ylorrd_stops() {
        assert_eq!(
            parse_color("#1c71d8"),
            Some((28.0 / 255.0, 113.0 / 255.0, 216.0 / 255.0))
        );
        assert_eq!(parse_color("f00"), Some((1.0, 0.0, 0.0)));
        assert_eq!(parse_color("not-a-color"), None);
        assert_eq!(ylorrd_color(0.0), hex_rgb(0xffffcc));
        assert_eq!(ylorrd_color(1.0), hex_rgb(0x800026));
        assert_eq!(ylorrd_color(0.5), ylorrd_color(0.5));
    }
}
