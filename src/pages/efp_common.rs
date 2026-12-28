use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::Path;

use gtk::cairo::{Context, FontSlant, FontWeight};
use gtk::gdk_pixbuf::{Colorspace, Pixbuf};

use super::go_common::OrderedMap;
use super::python_numeric::{parse_python_float, parse_python_int};

const FONT_FAMILY: &str = "Sans";

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct RgbImage {
    pub(crate) width: usize,
    pub(crate) height: usize,
    pub(crate) pixels: Vec<u8>,
}

impl RgbImage {
    pub(crate) fn pixel(&self, x: usize, y: usize) -> [u8; 3] {
        let offset = (y * self.width + x) * 3;
        [
            self.pixels[offset],
            self.pixels[offset + 1],
            self.pixels[offset + 2],
        ]
    }

    pub(crate) fn set_pixel(&mut self, x: usize, y: usize, value: [u8; 3]) {
        let offset = (y * self.width + x) * 3;
        self.pixels[offset] = value[0];
        self.pixels[offset + 1] = value[1];
        self.pixels[offset + 2] = value[2];
    }
}

pub(crate) fn load_rgb_image(path: &Path) -> Result<RgbImage, String> {
    let pixbuf = Pixbuf::from_file(path)
        .map_err(|error| format!("Could not read image {}: {error}", path.display()))?;
    if pixbuf.bits_per_sample() != 8 {
        return Err(format!(
            "Unsupported image bit depth: {}",
            pixbuf.bits_per_sample()
        ));
    }
    let width =
        usize::try_from(pixbuf.width()).map_err(|_| "Image width is out of range.".to_string())?;
    let height = usize::try_from(pixbuf.height())
        .map_err(|_| "Image height is out of range.".to_string())?;
    let channels = usize::try_from(pixbuf.n_channels())
        .map_err(|_| "Image channel count is out of range.".to_string())?;
    if width == 0 || height == 0 {
        return Err("Image has no pixels.".to_string());
    }
    let rowstride = usize::try_from(pixbuf.rowstride())
        .map_err(|_| "Image row stride is out of range.".to_string())?;
    let bytes = pixbuf.read_pixel_bytes();
    let data: &[u8] = &bytes;
    let mut pixels = Vec::with_capacity(width * height * 3);
    for y in 0..height {
        let row = y * rowstride;
        for x in 0..width {
            let offset = row + x * channels;
            let (red, green, blue) = match channels {
                1 | 2 => {
                    let gray = *data.get(offset).ok_or("Image pixel data is truncated.")?;
                    (gray, gray, gray)
                }
                3 | 4 => {
                    if offset + 2 >= data.len() {
                        return Err("Image pixel data is truncated.".to_string());
                    }
                    (data[offset], data[offset + 1], data[offset + 2])
                }
                _ => {
                    return Err(format!("Unsupported image channel count: {channels}"));
                }
            };
            pixels.extend_from_slice(&[red, green, blue]);
        }
    }
    Ok(RgbImage {
        width,
        height,
        pixels,
    })
}

pub(crate) fn load_tga_rgb(path: &Path) -> Result<RgbImage, String> {
    if !path.is_file() {
        return Err(format!("TGA image not found: {}", path.display()));
    }
    load_rgb_image(path)
}

pub(crate) fn write_rgb_png(image: &RgbImage, path: &Path) -> Result<(), String> {
    if image.width == 0 || image.height == 0 || image.pixels.len() != image.width * image.height * 3
    {
        return Err("Image has invalid dimensions.".to_string());
    }
    let width = i32::try_from(image.width).map_err(|_| "Image width is out of range.")?;
    let height = i32::try_from(image.height).map_err(|_| "Image height is out of range.")?;
    let rowstride =
        i32::try_from(image.width * 3).map_err(|_| "Image row stride is out of range.")?;
    let pixbuf = Pixbuf::from_mut_slice(
        image.pixels.clone(),
        Colorspace::Rgb,
        false,
        8,
        width,
        height,
        rowstride,
    );
    pixbuf
        .savev(path, "png", &[])
        .map_err(|error| error.to_string())
}

fn invalid_rgb(text: &str) -> String {
    format!("Invalid RGB value: {text}")
}

pub(crate) fn parse_rgb(text: &str) -> Result<[u8; 3], String> {
    let cleaned = text.trim().replace('#', "");
    let parts: Vec<&str> = cleaned.split(',').collect();
    if parts.len() == 1 && parts[0].chars().count() == 6 {
        let bytes = parts[0].as_bytes();
        if bytes.len() != 6 {
            return Err(invalid_rgb(text));
        }
        let pair = |high: u8, low: u8| -> Option<u8> {
            let high = char::from(high).to_digit(16)?;
            let low = char::from(low).to_digit(16)?;
            Some((high * 16 + low) as u8)
        };
        return Ok([
            pair(bytes[0], bytes[1]).ok_or_else(|| invalid_rgb(text))?,
            pair(bytes[2], bytes[3]).ok_or_else(|| invalid_rgb(text))?,
            pair(bytes[4], bytes[5]).ok_or_else(|| invalid_rgb(text))?,
        ]);
    }
    if parts.len() != 3 {
        return Err(invalid_rgb(text));
    }
    let mut channels = [0u8; 3];
    for (index, part) in parts.iter().enumerate() {
        let value = parse_python_int(part.trim()).ok_or_else(|| invalid_rgb(text))?;
        channels[index] = u8::try_from(value).map_err(|_| invalid_rgb(text))?;
    }
    Ok(channels)
}

fn python_round(value: f64) -> i64 {
    let floor = value.floor();
    let fraction = value - floor;
    if fraction < 0.5 {
        floor as i64
    } else if fraction > 0.5 {
        (floor + 1.0) as i64
    } else if (floor as i64) % 2 == 0 {
        floor as i64
    } else {
        (floor + 1.0) as i64
    }
}

fn blend(first: [u8; 3], second: [u8; 3], fraction: f64) -> [u8; 3] {
    let fraction = fraction.clamp(0.0, 1.0);
    let channel = |first: u8, second: u8| {
        let value = f64::from(first) + (f64::from(second) - f64::from(first)) * fraction;
        python_round(value).clamp(0, 255) as u8
    };
    [
        channel(first[0], second[0]),
        channel(first[1], second[1]),
        channel(first[2], second[2]),
    ]
}

pub(crate) fn map_value(
    value: f64,
    low: f64,
    middle: f64,
    high: f64,
    low_color: [u8; 3],
    middle_color: [u8; 3],
    high_color: [u8; 3],
) -> [u8; 3] {
    if value <= low {
        return low_color;
    }
    if value >= high {
        return high_color;
    }
    if value <= middle {
        let span = (middle - low).max(1e-12);
        return blend(low_color, middle_color, (value - low) / span);
    }
    let span = (high - middle).max(1e-12);
    blend(middle_color, high_color, (value - middle) / span)
}

pub(crate) fn legend_gradient(
    low: f64,
    high: f64,
    low_color: [u8; 3],
    middle_color: [u8; 3],
    high_color: [u8; 3],
) -> Vec<[u8; 3]> {
    let middle = (low + high) / 2.0;
    (0..256)
        .map(|index| {
            let value = low + (high - low) * index as f64 / 255.0;
            map_value(
                value,
                low,
                middle,
                high,
                low_color,
                middle_color,
                high_color,
            )
        })
        .collect()
}

fn read_universal_text(path: &Path) -> Result<String, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    Ok(String::from_utf8_lossy(&bytes)
        .replace("\r\n", "\n")
        .replace('\r', "\n"))
}

pub(crate) fn read_color_code(
    path: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<HashMap<[u8; 3], String>, String> {
    if !path.is_file() {
        return Err(format!("Sample colour file not found: {}", path.display()));
    }
    let text = read_universal_text(path)?;
    let mut color2sample = HashMap::new();
    for line in text.split('\n') {
        if line.trim().is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 2 {
            continue;
        }
        let sample = columns[0].trim();
        if sample.is_empty() || sample.starts_with('#') {
            continue;
        }
        let Ok(color) = parse_rgb(columns[1]) else {
            continue;
        };
        color2sample.insert(color, sample.to_string());
    }
    if color2sample.is_empty() {
        return Err("No sample-to-colour rows were found.".to_string());
    }
    log(&format!("[eFP] {} sample colour(s)", color2sample.len()));
    Ok(color2sample)
}

pub(crate) fn read_expression(
    path: &Path,
    log: &mut dyn FnMut(&str),
) -> Result<(OrderedMap<String, HashMap<String, f64>>, Vec<String>), String> {
    if !path.is_file() {
        return Err(format!("Expression matrix not found: {}", path.display()));
    }
    let text = read_universal_text(path)?;
    let mut lines = text.split('\n');
    let header = lines.next().unwrap_or("");
    let samples: Vec<String> = header
        .split('\t')
        .skip(1)
        .map(|sample| sample.trim().to_string())
        .collect();
    let mut genes: OrderedMap<String, HashMap<String, f64>> = OrderedMap::new();
    for line in lines {
        if line.trim().is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        let gene = columns.first().copied().unwrap_or("").trim();
        let mut values = HashMap::new();
        for (index, sample) in samples.iter().enumerate() {
            let column = index + 1;
            if column >= columns.len() {
                break;
            }
            let Some(value) = parse_python_float(columns[column]) else {
                continue;
            };
            values.insert(sample.clone(), value);
        }
        if !gene.is_empty() && !values.is_empty() {
            genes.insert(gene.to_string(), values);
        }
    }
    if genes.is_empty() {
        return Err("The expression matrix has no usable gene rows.".to_string());
    }
    log(&format!(
        "[eFP] {} gene(s), {} sample(s)",
        genes.len(),
        samples.len()
    ));
    Ok((genes, samples))
}

pub(crate) fn legend_range(
    values: &HashMap<String, f64>,
    color2sample: &HashMap<[u8; 3], String>,
    legend_min: Option<f64>,
    legend_max: Option<f64>,
) -> (f64, f64) {
    let sample_names: HashSet<&str> = color2sample.values().map(String::as_str).collect();
    let mapped: Vec<f64> = values
        .iter()
        .filter(|(sample, _value)| sample_names.contains(sample.as_str()))
        .map(|(_sample, value)| *value)
        .collect();
    let fallback: Vec<f64> = values.values().copied().collect();
    let pool = if mapped.is_empty() {
        &fallback
    } else {
        &mapped
    };
    let mut iterator = pool.iter().copied();
    let first = iterator.next().unwrap_or(0.0);
    let mut auto_min = first;
    let mut auto_max = first;
    for value in iterator {
        if value < auto_min {
            auto_min = value;
        }
        if value > auto_max {
            auto_max = value;
        }
    }
    let low = legend_min.unwrap_or(auto_min);
    let mut high = legend_max.unwrap_or(auto_max);
    if high <= low {
        high = low + 1.0;
    }
    (low, high)
}

pub(crate) fn parse_legend_bounds(
    min_text: &str,
    max_text: &str,
) -> Option<(Option<f64>, Option<f64>)> {
    let parse = |text: &str| {
        let text = text.trim();
        if text.is_empty() {
            Some(None)
        } else {
            parse_python_float(text).map(Some)
        }
    };
    Some((parse(min_text)?, parse(max_text)?))
}

pub(crate) fn paint_gene(
    image: &mut RgbImage,
    color2sample: &HashMap<[u8; 3], String>,
    values: &HashMap<String, f64>,
    legend_min: f64,
    legend_max: f64,
    low_color: [u8; 3],
    middle_color: [u8; 3],
    high_color: [u8; 3],
) -> (usize, usize) {
    let middle = (legend_min + legend_max) / 2.0;
    let mut painted = 0;
    let mut missing = 0;
    for y in 0..image.height {
        for x in 0..image.width {
            let pixel = image.pixel(x, y);
            let Some(sample) = color2sample.get(&pixel) else {
                continue;
            };
            let Some(value) = values.get(sample) else {
                missing += 1;
                continue;
            };
            image.set_pixel(
                x,
                y,
                map_value(
                    *value,
                    legend_min,
                    middle,
                    legend_max,
                    low_color,
                    middle_color,
                    high_color,
                ),
            );
            painted += 1;
        }
    }
    (painted, missing)
}

fn strip_trailing_zeros(text: &str) -> String {
    if !text.contains('.') {
        return text.to_string();
    }
    text.trim_end_matches('0').trim_end_matches('.').to_string()
}

pub(crate) fn format_general(value: f64) -> String {
    if value.is_nan() {
        return "nan".to_string();
    }
    if value.is_infinite() {
        return if value.is_sign_negative() {
            "-inf".to_string()
        } else {
            "inf".to_string()
        };
    }
    if value == 0.0 {
        return if value.is_sign_negative() {
            "-0".to_string()
        } else {
            "0".to_string()
        };
    }
    let negative = value.is_sign_negative();
    let magnitude = value.abs();
    let raw = format!("{magnitude:.5e}");
    let (mantissa, exponent_text) = raw.split_once('e').unwrap_or((raw.as_str(), "0"));
    let exponent = exponent_text.parse::<i32>().unwrap_or(0);
    let use_scientific = exponent < -4 || exponent >= 6;
    let body = if use_scientific {
        let mantissa = strip_trailing_zeros(mantissa);
        format!("{mantissa}e{exponent:+03}")
    } else {
        let fixed_precision = (6 - 1 - exponent).max(0) as usize;
        strip_trailing_zeros(&format!("{magnitude:.fixed_precision$}"))
    };
    if negative { format!("-{body}") } else { body }
}

pub(crate) fn draw_text_centered_left(
    context: &Context,
    value: &str,
    x: f64,
    center_y: f64,
    size: f64,
    color: (f64, f64, f64),
) {
    let _ = context.save();
    context.select_font_face(FONT_FAMILY, FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let baseline = context
        .text_extents(value)
        .map(|extents| center_y - extents.y_bearing() - extents.height() / 2.0)
        .unwrap_or(center_y);
    context.move_to(x, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

pub(crate) fn draw_text_top_centered(
    context: &Context,
    value: &str,
    center_x: f64,
    top: f64,
    size: f64,
    color: (f64, f64, f64),
) {
    let _ = context.save();
    context.select_font_face(FONT_FAMILY, FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let extents = context.text_extents(value).ok();
    let advance = extents.map(|extents| extents.x_advance()).unwrap_or(0.0);
    let baseline = extents
        .map(|extents| top - extents.y_bearing())
        .unwrap_or(top);
    context.move_to(center_x - advance / 2.0, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

pub(crate) fn draw_text_baseline_centered(
    context: &Context,
    value: &str,
    center_x: f64,
    baseline: f64,
    size: f64,
    color: (f64, f64, f64),
) {
    let _ = context.save();
    context.select_font_face(FONT_FAMILY, FontSlant::Normal, FontWeight::Normal);
    context.set_font_size(size);
    context.set_source_rgb(color.0, color.1, color.2);
    let advance = context
        .text_extents(value)
        .map(|extents| extents.x_advance())
        .unwrap_or(0.0);
    context.move_to(center_x - advance / 2.0, baseline);
    let _ = context.show_text(value);
    let _ = context.restore();
}

#[cfg(test)]
pub(crate) fn write_test_tga(path: &Path, width: usize, height: usize, pixels: &[[u8; 3]]) {
    assert_eq!(pixels.len(), width * height);
    let width = u16::try_from(width).expect("test TGA width fits u16");
    let height = u16::try_from(height).expect("test TGA height fits u16");
    let mut bytes = vec![0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0];
    bytes.extend_from_slice(&width.to_le_bytes());
    bytes.extend_from_slice(&height.to_le_bytes());
    bytes.push(24);
    bytes.push(0x20);
    for [red, green, blue] in pixels {
        bytes.extend_from_slice(&[*blue, *green, *red]);
    }
    fs::write(path, bytes).unwrap();
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-efp-common-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn loads_tga_pixels_in_visual_order() {
        let work = temp_dir("tga");
        let path = work.join("sample.tga");
        write_test_tga(
            &path,
            2,
            2,
            &[[255, 0, 0], [0, 255, 0], [0, 0, 255], [255, 255, 255]],
        );
        let image = load_tga_rgb(&path).unwrap();
        assert_eq!(image.width, 2);
        assert_eq!(image.height, 2);
        assert_eq!(image.pixel(0, 0), [255, 0, 0]);
        assert_eq!(image.pixel(1, 0), [0, 255, 0]);
        assert_eq!(image.pixel(0, 1), [0, 0, 255]);
        assert_eq!(image.pixel(1, 1), [255, 255, 255]);

        let error = load_tga_rgb(&work.join("missing.tga")).unwrap_err();
        assert_eq!(
            error,
            format!(
                "TGA image not found: {}",
                work.join("missing.tga").display()
            )
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn parses_rgb_and_maps_values_like_python() {
        assert_eq!(parse_rgb("#ff0000"), Ok([255, 0, 0]));
        assert_eq!(parse_rgb("1, 2, 3"), Ok([1, 2, 3]));
        assert_eq!(parse_rgb("##00ff7f"), Ok([0, 255, 127]));
        assert_eq!(parse_rgb("1,2").unwrap_err(), "Invalid RGB value: 1,2");
        assert_eq!(
            parse_rgb("300,0,0").unwrap_err(),
            "Invalid RGB value: 300,0,0"
        );

        let black = [0, 0, 0];
        let white = [255, 255, 255];
        let red = [255, 0, 0];
        assert_eq!(map_value(0.0, 0.0, 5.0, 10.0, black, white, red), black);
        assert_eq!(
            map_value(2.5, 0.0, 5.0, 10.0, black, white, red),
            [128, 128, 128]
        );
        assert_eq!(map_value(5.0, 0.0, 5.0, 10.0, black, white, red), white);
        assert_eq!(map_value(10.0, 0.0, 5.0, 10.0, black, white, red), red);
        assert_eq!(map_value(20.0, 0.0, 5.0, 10.0, black, white, red), red);

        assert_eq!(format_general(1.0), "1");
        assert_eq!(format_general(123456.7), "123457");
        assert_eq!(format_general(1e6), "1e+06");
        assert_eq!(format_general(1e-5), "1e-05");
        assert_eq!(format_general(-0.0), "-0");
        assert_eq!(format_general(f64::NAN), "nan");
    }

    #[test]
    fn reads_color_and_expression_tables_and_paints() {
        let work = temp_dir("tables");
        let color_path = work.join("colors.tsv");
        fs::write(
            &color_path,
            "SampleA\t#ff0000\n# header\t1,2,3\nSampleB\t0, 255, 0\nbad\tx\nSampleC\t1,2\n",
        )
        .unwrap();
        let mut logs = Vec::new();
        let map =
            read_color_code(&color_path, &mut |message| logs.push(message.to_string())).unwrap();
        assert_eq!(map.len(), 2);
        assert_eq!(map.get(&[255, 0, 0]).map(String::as_str), Some("SampleA"));
        assert_eq!(map.get(&[0, 255, 0]).map(String::as_str), Some("SampleB"));
        assert_eq!(logs, vec!["[eFP] 2 sample colour(s)"]);

        let expression_path = work.join("expression.tsv");
        fs::write(
            &expression_path,
            "gene\tA\tB\tC\nG1\t1\tbad\t3\nG2\t\t2\n\n#comment\nG1\t4\t5\t6\n",
        )
        .unwrap();
        logs.clear();
        let (genes, samples) = read_expression(&expression_path, &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(samples, vec!["A", "B", "C"]);
        assert_eq!(
            genes.keys().iter().map(String::as_str).collect::<Vec<_>>(),
            vec!["G1", "G2"]
        );
        let g1 = genes.get(&"G1".to_string()).unwrap();
        assert_eq!(g1.get("A"), Some(&4.0));
        assert_eq!(g1.get("B"), Some(&5.0));
        assert_eq!(g1.get("C"), Some(&6.0));
        let g2 = genes.get(&"G2".to_string()).unwrap();
        assert_eq!(g2.get("B"), Some(&2.0));
        assert_eq!(g2.get("A"), None);
        assert_eq!(logs, vec!["[eFP] 2 gene(s), 3 sample(s)"]);

        let values = HashMap::from([
            ("SampleA".to_string(), 0.0),
            ("SampleB".to_string(), 10.0),
            ("Other".to_string(), 100.0),
        ]);
        assert_eq!(legend_range(&values, &map, None, None), (0.0, 10.0));
        assert_eq!(legend_range(&values, &map, Some(5.0), None), (5.0, 10.0));
        assert_eq!(legend_range(&values, &map, Some(20.0), None), (20.0, 21.0));
        assert_eq!(legend_range(&values, &map, None, Some(-5.0)), (0.0, 1.0));

        let mut paint_map = map.clone();
        paint_map.insert([255, 255, 0], "SampleC".to_string());
        let mut image = RgbImage {
            width: 3,
            height: 1,
            pixels: vec![255, 0, 0, 0, 255, 0, 255, 255, 0],
        };
        let gene_values =
            HashMap::from([("SampleA".to_string(), 0.0), ("SampleB".to_string(), 10.0)]);
        let (painted, missing) = paint_gene(
            &mut image,
            &paint_map,
            &gene_values,
            0.0,
            10.0,
            [0, 0, 0],
            [255, 255, 255],
            [255, 0, 0],
        );
        assert_eq!((painted, missing), (2, 1));
        assert_eq!(image.pixel(0, 0), [0, 0, 0]);
        assert_eq!(image.pixel(1, 0), [255, 0, 0]);
        assert_eq!(image.pixel(2, 0), [255, 255, 0]);

        let png_path = work.join("painted.png");
        write_rgb_png(&image, &png_path).unwrap();
        assert_eq!(load_rgb_image(&png_path).unwrap(), image);

        let _ = fs::remove_dir_all(work);
    }
}
