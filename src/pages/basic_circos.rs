use std::collections::HashMap;
use std::path::Path;
use std::sync::mpsc;

use gtk::cairo::{Context, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::biosequence_common::{TextAlign, draw_text_baseline, measure_text, resolve_png_output};
use super::chromosome_common::{
    TextVertical, draw_polygon, draw_polyline, draw_text_rotated, hex_rgb, read_text, save_png,
};
use super::python_numeric::parse_python_float;
use super::table_cast::py_splitlines;

const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const PREFIX: &str = "[BasicCircos]";
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const BAR_FILL: (f64, f64, f64) = (222.0 / 255.0, 221.0 / 255.0, 218.0 / 255.0);
const BAR_EDGE: (f64, f64, f64) = (119.0 / 255.0, 118.0 / 255.0, 123.0 / 255.0);
const FEATURE_COLOR: (f64, f64, f64) = (28.0 / 255.0, 113.0 / 255.0, 216.0 / 255.0);
const LINK_COLORS: [u32; 6] = [0xe01b24, 0x1c71d8, 0x2ec27e, 0xe5a50a, 0x9141ac, 0x26a269];

#[derive(Debug, Clone)]
pub(crate) struct BasicCircosStats {
    pub(crate) out_path: String,
    pub(crate) chromosomes: usize,
    pub(crate) features: usize,
    pub(crate) links: usize,
}

#[derive(Debug, Clone)]
struct Chromosome {
    name: String,
    length: i64,
}

#[derive(Debug, Clone)]
struct Region {
    chromosome: String,
    start: i64,
    end: i64,
}

#[derive(Debug, Clone)]
struct CircosLink {
    chr1: String,
    start1: i64,
    end1: i64,
    chr2: String,
    start2: i64,
    end2: i64,
}

fn read_chromosomes(path: &Path) -> Result<Vec<Chromosome>, String> {
    let content = read_text(path)?;
    let mut chromosomes = Vec::new();
    for line in py_splitlines(&content) {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 2 {
            continue;
        }
        let length_text = if columns.len() >= 3 {
            columns[2]
        } else {
            columns[1]
        };
        let Some(length) = parse_python_float(length_text).map(|value| value as i64) else {
            continue;
        };
        if length <= 0 {
            continue;
        }
        chromosomes.push(Chromosome {
            name: columns[0].to_string(),
            length,
        });
    }
    if chromosomes.is_empty() {
        return Err("No chromosome lengths found (need chromosome<TAB>length).".to_string());
    }
    Ok(chromosomes)
}

fn truncate_chars(text: &str, count: usize) -> String {
    text.chars().take(count).collect()
}

fn read_regions(path: &str, log: &mut dyn FnMut(&str)) -> Result<Vec<Region>, String> {
    if path.is_empty() {
        return Ok(Vec::new());
    }
    let content = read_text(Path::new(path))?;
    let mut regions = Vec::new();
    for line in py_splitlines(&content) {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 3 {
            continue;
        }
        let (Some(start), Some(end)) = (
            parse_python_float(columns[1]),
            parse_python_float(columns[2]),
        ) else {
            log(&format!(
                "{PREFIX} Skip malformed feature line: {}",
                truncate_chars(&line, 50)
            ));
            continue;
        };
        regions.push(Region {
            chromosome: columns[0].to_string(),
            start: start as i64,
            end: end as i64,
        });
    }
    Ok(regions)
}

fn read_links(path: &str, log: &mut dyn FnMut(&str)) -> Result<Vec<CircosLink>, String> {
    if path.is_empty() {
        return Ok(Vec::new());
    }
    let content = read_text(Path::new(path))?;
    let mut links = Vec::new();
    for line in py_splitlines(&content) {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 6 {
            continue;
        }
        let parsed = (
            parse_python_float(columns[1]),
            parse_python_float(columns[2]),
            parse_python_float(columns[4]),
            parse_python_float(columns[5]),
        );
        let (Some(start1), Some(end1), Some(start2), Some(end2)) = parsed else {
            log(&format!(
                "{PREFIX} Skip malformed link line: {}",
                truncate_chars(&line, 50)
            ));
            continue;
        };
        links.push(CircosLink {
            chr1: columns[0].to_string(),
            start1: start1 as i64,
            end1: end1 as i64,
            chr2: columns[3].to_string(),
            start2: start2 as i64,
            end2: end2 as i64,
        });
    }
    Ok(links)
}

fn render_basic_circos(
    chromosomes: &[Chromosome],
    features: &[Region],
    links: &[CircosLink],
    out_png: &Path,
    gap_degrees: f64,
    title: &str,
) -> Result<(), String> {
    let lengths: HashMap<String, i64> = chromosomes
        .iter()
        .map(|chromosome| (chromosome.name.clone(), chromosome.length))
        .collect();
    let total: f64 = chromosomes
        .iter()
        .map(|chromosome| chromosome.length as f64)
        .sum();
    let count = chromosomes.len();
    let gap = gap_degrees.max(0.0).to_radians();
    let available = 2.0 * std::f64::consts::PI - gap * count as f64;
    if available <= 0.0 {
        return Err("The gap is too large for the number of chromosomes.".to_string());
    }
    let mut angles: HashMap<String, (f64, f64)> = HashMap::new();
    let mut cursor = std::f64::consts::FRAC_PI_2;
    for chromosome in chromosomes {
        let span = available * (chromosome.length as f64 / total);
        angles.insert(chromosome.name.clone(), (cursor, cursor + span));
        cursor += span + gap;
    }

    let width = (7.6 * DPI).round() as i32;
    let height = (7.6 * DPI).round() as i32;
    let width_f = f64::from(width);
    let height_f = f64::from(height);
    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_size = 12.0 * PT_TO_PX;
    let title_metrics = (!title.is_empty()).then(|| measure_text(&scratch, title, title_size));
    drop(scratch);
    drop(scratch_surface);

    let figure_pad = 0.15 * DPI;
    let title_pad = 12.0 * PT_TO_PX;
    let top_margin = match &title_metrics {
        Some(metrics) => figure_pad + (-metrics.y_bearing) + title_pad,
        None => figure_pad,
    };
    let available_width = width_f - 2.0 * figure_pad;
    let available_height = height_f - top_margin - figure_pad;
    let side = available_width.min(available_height);
    let center_x = width_f / 2.0;
    let center_y = top_margin + available_height / 2.0;
    let scale = side / (2.0 * 1.25);
    let map = |x: f64, y: f64| (center_x + x * scale, center_y - y * scale);
    let polar = |angle: f64, radius: f64| map(radius * angle.cos(), radius * angle.sin());

    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    for chromosome in chromosomes {
        let Some((start, end)) = angles.get(&chromosome.name).copied() else {
            continue;
        };
        let steps = (((end - start) / 0.02).ceil() as usize).max(8);
        let mut points = Vec::with_capacity((steps + 1) * 2);
        for index in 0..=steps {
            let angle = start + (end - start) * index as f64 / steps as f64;
            points.push(polar(angle, 1.0));
        }
        for index in (0..=steps).rev() {
            let angle = start + (end - start) * index as f64 / steps as f64;
            points.push(polar(angle, 0.93));
        }
        draw_polygon(&context, &points);
        context.set_source_rgb(BAR_FILL.0, BAR_FILL.1, BAR_FILL.2);
        let _ = context.fill_preserve();
        context.set_source_rgb(BAR_EDGE.0, BAR_EDGE.1, BAR_EDGE.2);
        context.set_line_width(0.8 * PT_TO_PX);
        let _ = context.stroke();
    }

    let position = |chromosome: &str, coordinate: i64| -> Option<f64> {
        let (start, end) = angles.get(chromosome).copied()?;
        let length = *lengths.get(chromosome)? as f64;
        let fraction = (coordinate as f64 / length).clamp(0.0, 1.0);
        Some(start + (end - start) * fraction)
    };

    for region in features {
        if !angles.contains_key(&region.chromosome) {
            continue;
        }
        for coordinate in [region.start, region.end] {
            let Some(angle) = position(&region.chromosome, coordinate) else {
                continue;
            };
            let inner = polar(angle, 0.93);
            let outer = polar(angle, 1.0);
            context.set_source_rgb(FEATURE_COLOR.0, FEATURE_COLOR.1, FEATURE_COLOR.2);
            context.set_line_width(1.0 * PT_TO_PX);
            context.move_to(inner.0, inner.1);
            context.line_to(outer.0, outer.1);
            let _ = context.stroke();
        }
    }

    for (index, link) in links.iter().enumerate() {
        if !angles.contains_key(&link.chr1) || !angles.contains_key(&link.chr2) {
            continue;
        }
        let a1 = position(&link.chr1, (link.start1 + link.end1) / 2);
        let a2 = position(&link.chr2, (link.start2 + link.end2) / 2);
        let (Some(a1), Some(a2)) = (a1, a2) else {
            continue;
        };
        let p1 = polar(a1, 0.94);
        let p2 = polar(a2, 0.94);
        let control = polar((a1 + a2) / 2.0, 0.08);
        let mut points = Vec::with_capacity(61);
        for step in 0..=60 {
            let t = step as f64 / 60.0;
            let x = (1.0 - t).powi(2) * p1.0 + 2.0 * (1.0 - t) * t * control.0 + t.powi(2) * p2.0;
            let y = (1.0 - t).powi(2) * p1.1 + 2.0 * (1.0 - t) * t * control.1 + t.powi(2) * p2.1;
            points.push((x, y));
        }
        let color = hex_rgb(LINK_COLORS[index % LINK_COLORS.len()]);
        context.set_source_rgba(color.0, color.1, color.2, 0.55);
        context.set_line_width(1.2 * PT_TO_PX);
        draw_polyline(&context, &points);
        let _ = context.stroke();
    }

    for chromosome in chromosomes {
        let Some((start, end)) = angles.get(&chromosome.name).copied() else {
            continue;
        };
        let middle = (start + end) / 2.0;
        let position = polar(middle, 1.08);
        draw_text_rotated(
            &context,
            &chromosome.name,
            position.0,
            position.1,
            8.0 * PT_TO_PX,
            BLACK,
            0.0,
            TextAlign::Center,
            TextVertical::Center,
            true,
        );
    }
    if let Some(metrics) = &title_metrics {
        draw_text_baseline(
            &context,
            title,
            center_x,
            top_margin - title_pad,
            title_size,
            BLACK,
            TextAlign::Center,
        );
        let _ = metrics;
    }
    save_png(&surface, out_png)
}

pub(crate) fn basic_circos(
    chromosome_path: &Path,
    out_png: &Path,
    feature_path: Option<&str>,
    link_path: Option<&str>,
    gap_degrees: f64,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<BasicCircosStats, String> {
    if !chromosome_path.is_file() {
        return Err(format!(
            "Chromosome file not found: {}",
            chromosome_path.display()
        ));
    }
    let chromosomes = read_chromosomes(chromosome_path)?;
    let features = read_regions(feature_path.unwrap_or(""), log)?;
    let links = read_links(link_path.unwrap_or(""), log)?;
    render_basic_circos(&chromosomes, &features, &links, out_png, gap_degrees, title)?;
    log(&format!(
        "{PREFIX} {} chromosome(s), {} feature(s), {} link(s)",
        chromosomes.len(),
        features.len(),
        links.len()
    ));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(BasicCircosStats {
        out_path: out_png.display().to_string(),
        chromosomes: chromosomes.len(),
        features: features.len(),
        links: links.len(),
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Basic Circos page is missing widget #{name}"))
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
    let feature_entry = widget::<gtk::Entry>(builder, "feature_entry")?;
    let feature_btn = widget::<gtk::Button>(builder, "feature_btn")?;
    let link_entry = widget::<gtk::Entry>(builder, "link_entry")?;
    let link_btn = widget::<gtk::Button>(builder, "link_btn")?;
    let gap_spin = widget::<gtk::SpinButton>(builder, "gap_spin")?;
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
        "Select Chromosome Length Table",
    );
    super::file_chooser::bind_entry_chooser(
        &feature_btn,
        &feature_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Feature Table",
    );
    super::file_chooser::bind_entry_chooser(
        &link_btn,
        &link_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select Link Table",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Circos Plot PNG",
    );
    for entry in [&input_entry, &feature_entry, &link_entry, &output_entry] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let chromosomes = input_entry.text().trim().to_string();
        if chromosomes.is_empty() || !Path::new(&chromosomes).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a chromosome length table."),
            );
            return;
        }
        let features = feature_entry.text().trim().to_string();
        let links = link_entry.text().trim().to_string();
        if !features.is_empty() && !Path::new(&features).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: feature table not found."),
            );
            return;
        }
        if !links.is_empty() && !Path::new(&links).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: link table not found."),
            );
            return;
        }
        let output = resolve_png_output(
            Path::new(&chromosomes),
            &output_entry.text(),
            "BasicCircos.png",
        );
        let gap_degrees = gap_spin.value();
        let title = title_entry.text().trim().to_string();
        append_log(
            &log_textview,
            &format!("{PREFIX} Drawing {chromosomes} ..."),
        );
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                basic_circos(
                    Path::new(&chromosomes),
                    &output,
                    (!features.is_empty()).then_some(features.as_str()),
                    (!links.is_empty()).then_some(links.as_str()),
                    gap_degrees,
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<BasicCircosStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Basic Circos\nChromosomes: {}\nFeatures: {}\nLinks: {}\nOutput: {}\n",
                            stats.chromosomes, stats.features, stats.links, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Basic Circos\n\nError:\n{error}\n"),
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
            "gntools-rs-basic-circos-{}-{}-{}",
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
    fn reads_and_renders_basic_circos() {
        let work = temp_dir("render");
        let chromosomes = work.join("chromosomes.tsv");
        fs::write(&chromosomes, "chr1\t5000\nchr2\t3000\nchr3\t1500\n").unwrap();
        let features = work.join("features.tsv");
        fs::write(&features, "chr1\t100\t500\nchr2\t1000\t1800\n").unwrap();
        let links = work.join("links.tsv");
        fs::write(&links, "chr1\t200\t400\tchr2\t800\t1200\n").unwrap();
        let output = work.join("out.png");
        let mut logs = Vec::new();
        let stats = basic_circos(
            &chromosomes,
            &output,
            Some(&features.to_string_lossy()),
            Some(&links.to_string_lossy()),
            2.0,
            "Basic Circos",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.chromosomes, 3);
        assert_eq!(stats.features, 2);
        assert_eq!(stats.links, 1);
        assert_eq!(png_dimensions(&output), (1140, 1140));
        assert!(
            logs.contains(&"[BasicCircos] 3 chromosome(s), 2 feature(s), 1 link(s)".to_string())
        );
        assert!(logs.contains(&format!("[BasicCircos] Wrote {}", output.display())));
        assert_eq!(
            basic_circos(
                &chromosomes,
                &output,
                None,
                None,
                150.0,
                "Basic Circos",
                &mut |_| {}
            )
            .unwrap_err(),
            "The gap is too large for the number of chromosomes."
        );
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn logs_malformed_feature_and_link_lines() {
        let work = temp_dir("malformed");
        let features = work.join("features.tsv");
        fs::write(&features, "chr1\tbad\t500\n").unwrap();
        let links = work.join("links.tsv");
        fs::write(&links, "chr1\t200\t400\tchr2\tbad\t1200\n").unwrap();
        let mut logs = Vec::new();
        assert!(
            read_regions(&features.to_string_lossy(), &mut |message| {
                logs.push(message.to_string())
            })
            .unwrap()
            .is_empty()
        );
        assert!(
            read_links(&links.to_string_lossy(), &mut |message| {
                logs.push(message.to_string())
            })
            .unwrap()
            .is_empty()
        );
        assert_eq!(logs.len(), 2);
        assert!(logs[0].contains("[BasicCircos] Skip malformed feature line: chr1\tbad\t500"));
        assert!(
            logs[1].contains("[BasicCircos] Skip malformed link line: chr1\t200\t400\tchr2\tbad")
        );
        let _ = fs::remove_dir_all(work);
    }
}
