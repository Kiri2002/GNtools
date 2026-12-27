use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

use gtk::cairo::{Context, ImageSurface};
use gtk::glib;
use gtk::prelude::*;
use regex::Regex;

use super::RunState;
use super::go_common::OrderedMap;
use super::table_cast::py_splitlines;

const PREFIX: &str = "[KEGGMap]";
const UP_COLOR: (i32, i32, i32) = (221, 79, 67);
const DOWN_COLOR: (i32, i32, i32) = (23, 161, 95);
const MIX_COLOR: (i32, i32, i32) = (255, 206, 67);
const SKIPPED_MAPS: [&str; 4] = ["01100", "01110", "01120", "01130"];

#[derive(Clone, Debug)]
pub(crate) struct KeggMapStats {
    pub(crate) out_dir: String,
    pub(crate) maps: usize,
    pub(crate) with_genes: usize,
    pub(crate) rgb_mode: bool,
}

#[derive(Clone, Debug)]
enum GeneValue {
    Number(f64),
    Rgb(i32, i32, i32),
}

#[derive(Clone, Debug)]
struct Area {
    shape: String,
    coords: String,
    href: String,
    kos: Vec<String>,
}

#[derive(Clone, Debug)]
struct Shape {
    area: Area,
    colors: Vec<(i32, i32, i32)>,
}

fn read_gene2ko(path: &Path) -> Result<OrderedMap<String, Vec<String>>, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let mut gene2ko: OrderedMap<String, Vec<String>> = OrderedMap::new();
    for line in py_splitlines(&text) {
        if line.is_empty() {
            continue;
        }
        let mut columns: Vec<String> = line.split('\t').map(str::to_string).collect();
        if columns.len() < 2 {
            columns = line.split_whitespace().map(str::to_string).collect();
            if columns.len() < 2 {
                continue;
            }
        }
        let gene = columns[0].clone();
        if !gene2ko.contains_key(&gene) {
            gene2ko.insert(gene.clone(), Vec::new());
        }
        let kos = gene2ko.get_mut(&gene).expect("inserted gene");
        for value in &columns[1..] {
            if value.starts_with('K') {
                for item in value.split(',') {
                    if !item.is_empty() && !kos.contains(&item.to_string()) {
                        kos.push(item.to_string());
                    }
                }
            } else {
                let number = format!("K{value:0>5}");
                if !kos.contains(&number) {
                    kos.push(number);
                }
            }
        }
    }
    Ok(gene2ko)
}

fn read_gene_values(path: &Path, rgb_mode: bool) -> Result<HashMap<String, GeneValue>, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    let mut values = HashMap::new();
    for line in py_splitlines(&text) {
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() < 2 || columns[0].is_empty() {
            continue;
        }
        if rgb_mode {
            let mut parts = Vec::new();
            let mut valid = true;
            for part in columns[1].split(',').take(3) {
                match part.parse::<i32>() {
                    Ok(value) => parts.push(value),
                    Err(_) => {
                        valid = false;
                        break;
                    }
                }
            }
            if !valid || parts.len() < 3 {
                continue;
            }
            values.insert(
                columns[0].to_string(),
                GeneValue::Rgb(parts[0], parts[1], parts[2]),
            );
        } else if let Ok(value) = columns[1].parse::<f64>() {
            values.insert(columns[0].to_string(), GeneValue::Number(value));
        }
    }
    Ok(values)
}

fn detect_rgb_mode(path: &Path) -> Result<bool, String> {
    let bytes = fs::read(path).map_err(|error| error.to_string())?;
    let text = String::from_utf8_lossy(&bytes);
    for line in py_splitlines(&text) {
        let columns: Vec<&str> = line.split('\t').collect();
        if columns.len() >= 2 {
            return Ok(columns[1].contains(','));
        }
    }
    Ok(false)
}

fn pathway_name(html_text: &str, fallback: &str) -> String {
    let pattern = Regex::new(r"(?s)KEGG PATHWAY:\s*(.*?)\s*-\s*Reference pathway").unwrap();
    pattern
        .captures(html_text)
        .and_then(|captures| captures.get(1))
        .map(|value| value.as_str().trim().to_string())
        .unwrap_or_else(|| fallback.to_string())
}

fn areas(html_text: &str) -> Vec<Area> {
    let pattern = Regex::new(
        r#"(?is)<area\b[^>]*?shape\s*=\s*["']?(\w+)["']?[^>]*?coords\s*=\s*["']([^"']+)["'][^>]*?href\s*=\s*["']([^"']+)["'][^>]*>"#,
    )
    .unwrap();
    let ko_pattern = Regex::new(r"^K\d{5}$").unwrap();
    let mut found = Vec::new();
    for captures in pattern.captures_iter(html_text) {
        let shape = captures.get(1).map(|value| value.as_str()).unwrap_or("");
        let coords = captures.get(2).map(|value| value.as_str()).unwrap_or("");
        let href = captures.get(3).map(|value| value.as_str()).unwrap_or("");
        let mut kos = Vec::new();
        if let Some((_, query)) = href.split_once('?') {
            for token in query.split('+') {
                if ko_pattern.is_match(token) {
                    kos.push(token.to_string());
                }
            }
        }
        found.push(Area {
            shape: shape.to_string(),
            coords: coords.to_string(),
            href: href.to_string(),
            kos,
        });
    }
    found
}

fn rect(coords: &str) -> Option<(f64, f64, f64, f64)> {
    let parts: Vec<f64> = coords
        .split(',')
        .map(|part| part.parse::<f64>())
        .collect::<Result<Vec<_>, _>>()
        .ok()?;
    if parts.len() < 4 {
        return None;
    }
    Some((parts[0], parts[1], parts[2], parts[3]))
}

fn html_escape(value: &str) -> String {
    value
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\'', "&#x27;")
}

fn value_color(value: &GeneValue, rgb_mode: bool) -> (i32, i32, i32) {
    if rgb_mode {
        if let GeneValue::Rgb(red, green, blue) = value {
            return (*red, *green, *blue);
        }
    }
    match value {
        GeneValue::Number(number) if *number > 0.0 => UP_COLOR,
        GeneValue::Number(number) if *number < 0.0 => DOWN_COLOR,
        _ => MIX_COLOR,
    }
}

fn paint_image(source: &Path, destination: &Path, shapes: &[Shape]) -> Result<(), String> {
    let mut file = File::open(source).map_err(|error| error.to_string())?;
    let surface = ImageSurface::create_from_png(&mut file)
        .map_err(|error| format!("could not read {}: {error}", source.display()))?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    for shape in shapes {
        if shape.area.shape != "rect" {
            continue;
        }
        let Some((x1, y1, x2, y2)) = rect(&shape.area.coords) else {
            continue;
        };
        if shape.colors.is_empty() {
            continue;
        }
        let step = (x2 - x1) / shape.colors.len() as f64;
        for (index, color) in shape.colors.iter().enumerate() {
            let red = color.0.clamp(0, 255) as f64 / 255.0;
            let green = color.1.clamp(0, 255) as f64 / 255.0;
            let blue = color.2.clamp(0, 255) as f64 / 255.0;
            context.set_source_rgba(red, green, blue, 153.0 / 255.0);
            context.rectangle(x1 + index as f64 * step, y1, step, y2 - y1);
            let _ = context.fill();
        }
    }
    drop(context);
    surface.flush();
    let mut output = File::create(destination).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut output)
        .map_err(|error| error.to_string())
}

#[allow(clippy::too_many_arguments)]
fn write_map_html(
    html_text: &str,
    map_id: &str,
    map_name: &str,
    out_dir: &Path,
    rgb_mode: bool,
    values: &HashMap<String, GeneValue>,
    ko2genes: &HashMap<String, Vec<String>>,
    shapes: &[Shape],
) -> Result<(), String> {
    let _ = html_text;
    let mut parts = vec![
        "<html>\n<head>\n<meta http-equiv=\"content-type\" content=\"text/html; charset=utf-8\">\n"
            .to_string(),
        format!("<title>map{}</title>\n", html_escape(map_name)),
        "<style type=\"text/css\">\narea {cursor: pointer;}\n</style>\n".to_string(),
        "</head>\n<body>\n".to_string(),
        format!("<map name=\"map{map_id}\">\n"),
    ];
    for shape in shapes {
        let area = &shape.area;
        if area.shape != "rect" || rect(&area.coords).is_none() {
            continue;
        }
        let mut info: Vec<String> = Vec::new();
        for ko in &area.kos {
            let Some(genes) = ko2genes.get(ko) else {
                continue;
            };
            let mut labels = Vec::new();
            for gene in genes {
                let Some(value) = values.get(gene) else {
                    continue;
                };
                match value {
                    GeneValue::Rgb(red, green, blue) if rgb_mode => {
                        labels.push(format!("{gene} ({red},{green},{blue})"));
                    }
                    GeneValue::Number(number) => {
                        labels.push(format!("{gene} ({number})"));
                    }
                    _ => {}
                }
            }
            if !labels.is_empty() {
                info.push(format!("{ko}: {}", labels.join(", ")));
            }
        }
        let hover = if info.is_empty() {
            String::new()
        } else {
            format!(
                " onmouseover='javascript: showInfo(\"<ul>{}</ul>\");'",
                html_escape(&format!("<li>{}</li>", info.join(" | ")))
            )
        };
        parts.push(format!(
            "<area shape='{}' coords='{}' href='{}'{hover} />\n",
            area.shape,
            area.coords,
            html_escape(&area.href)
        ));
    }
    parts.push("</map>\n".to_string());
    parts.push(format!(
        "<img src='./map{map_id}.png' usemap='#map{map_id}' />\n"
    ));
    parts.push(
        "<div id='result' style='position: absolute; width: 50%; border: 1px solid #000; background-color: #ffce41; opacity: 0.95; font-size: 12px; padding-right: 20px; display: none;'></div>\n</body>\n</html>\n".to_string(),
    );
    let mut writer = BufWriter::new(
        File::create(out_dir.join(format!("map{map_id}.html")))
            .map_err(|error| error.to_string())?,
    );
    for part in parts {
        writer
            .write_all(part.as_bytes())
            .map_err(|error| error.to_string())?;
    }
    writer.flush().map_err(|error| error.to_string())
}

fn write_summaries(
    out_dir: &Path,
    map_id2name: &OrderedMap<String, String>,
    map_id2ko2genes: &OrderedMap<String, OrderedMap<String, Vec<String>>>,
    gene2map: &OrderedMap<String, OrderedMap<String, HashSet<String>>>,
) -> Result<(), String> {
    let header = "<!DOCTYPE html>\n<html>\n<head>\n<meta charset=\"UTF-8\">\n<style type=\"text/css\">\ntable.gridtable {font-family: verdana,arial,sans-serif;font-size:11px;border-collapse: collapse;}\ntable.gridtable th, table.gridtable td {border: 1px solid #666666;padding: 8px;}\n</style>\n</head>\n<body>\n<table class=\"gridtable\">\n";
    let path2gene = out_dir.join("000.TBtools.Path2Gene.summary.html");
    let mut writer = BufWriter::new(File::create(&path2gene).map_err(|error| error.to_string())?);
    writer
        .write_all(header.as_bytes())
        .map_err(|error| error.to_string())?;
    writer
        .write_all(
            b"<tr><th>Pathway ID</th><th>Pathway Name</th><th>K num And Gene IDs</th></tr>\n",
        )
        .map_err(|error| error.to_string())?;
    for map_id in map_id2ko2genes.keys() {
        let Some(ko2genes) = map_id2ko2genes.get(map_id) else {
            continue;
        };
        let pieces: Vec<String> = ko2genes
            .keys()
            .iter()
            .map(|ko| {
                let genes = ko2genes.get(ko).cloned().unwrap_or_default();
                html_escape(&format!("{ko}:[{}]", genes.join(", ")))
            })
            .collect();
        let map_name = map_id2name
            .get(map_id)
            .cloned()
            .unwrap_or_else(|| map_id.clone());
        writeln!(
            writer,
            "<tr><td><a href=\"map{map_id}.html\">map{map_id}</a></td><td>{}</td><td>{}</td></tr>",
            html_escape(&map_name),
            pieces.join("<br />")
        )
        .map_err(|error| error.to_string())?;
    }
    writer
        .write_all(b"</table>\n</body>\n</html>\n")
        .map_err(|error| error.to_string())?;
    writer.flush().map_err(|error| error.to_string())?;

    let gene2path = out_dir.join("000.TBtools.Gene2Path.summary.html");
    let mut writer = BufWriter::new(File::create(&gene2path).map_err(|error| error.to_string())?);
    writer
        .write_all(header.as_bytes())
        .map_err(|error| error.to_string())?;
    writer
        .write_all(b"<tr><th>Gene ID</th><th>K num And Pathway Name</th></tr>\n")
        .map_err(|error| error.to_string())?;
    for gene in gene2map.keys() {
        let Some(ko2maps) = gene2map.get(gene) else {
            continue;
        };
        let pieces: Vec<String> = ko2maps
            .keys()
            .iter()
            .map(|ko| {
                let mut maps: Vec<String> = ko2maps
                    .get(ko)
                    .map(|maps| maps.iter().cloned().collect())
                    .unwrap_or_default();
                maps.sort();
                let names: Vec<String> = maps
                    .iter()
                    .map(|map_id| {
                        map_id2name
                            .get(map_id)
                            .cloned()
                            .unwrap_or_else(|| map_id.clone())
                    })
                    .collect();
                html_escape(&format!("{ko}: [{}]", names.join(", ")))
            })
            .collect();
        writeln!(
            writer,
            "<tr><td>{}</td><td>{}</td></tr>",
            html_escape(gene),
            pieces.join("<br />")
        )
        .map_err(|error| error.to_string())?;
    }
    writer
        .write_all(b"</table>\n</body>\n</html>\n")
        .map_err(|error| error.to_string())?;
    writer.flush().map_err(|error| error.to_string())
}

pub(crate) fn kegg_pathway_map(
    map_dir: &Path,
    gene2ko_path: &Path,
    value_path: &Path,
    out_dir: &Path,
    clean_empty: bool,
    log: &mut dyn FnMut(&str),
) -> Result<KeggMapStats, String> {
    if !map_dir.is_dir() {
        return Err(format!(
            "KEGG map directory not found: {}",
            map_dir.display()
        ));
    }
    if !gene2ko_path.is_file() {
        return Err(format!(
            "gene-to-KO table not found: {}",
            gene2ko_path.display()
        ));
    }
    if !value_path.is_file() {
        return Err(format!(
            "gene-to-value table not found: {}",
            value_path.display()
        ));
    }
    let gene2ko = read_gene2ko(gene2ko_path)?;
    let rgb_mode = detect_rgb_mode(value_path)?;
    let values = read_gene_values(value_path, rgb_mode)?;
    let mut ko2genes: HashMap<String, Vec<String>> = HashMap::new();
    for gene in gene2ko.keys() {
        if !values.contains_key(gene) {
            continue;
        }
        if let Some(kos) = gene2ko.get(gene) {
            for ko in kos {
                ko2genes.entry(ko.clone()).or_default().push(gene.clone());
            }
        }
    }
    fs::create_dir_all(out_dir).map_err(|error| error.to_string())?;

    let mut map_id2name: OrderedMap<String, String> = OrderedMap::new();
    let mut map_id2ko2genes: OrderedMap<String, OrderedMap<String, Vec<String>>> =
        OrderedMap::new();
    let mut gene2map: OrderedMap<String, OrderedMap<String, HashSet<String>>> = OrderedMap::new();
    let mut written = 0usize;
    let mut names: Vec<String> = fs::read_dir(map_dir)
        .map_err(|error| error.to_string())?
        .filter_map(Result::ok)
        .map(|entry| entry.file_name().to_string_lossy().into_owned())
        .filter(|name| name.to_ascii_lowercase().ends_with(".html"))
        .collect();
    names.sort();
    for name in names {
        let stem = name[..name.len() - 5].to_string();
        let map_id = stem.strip_prefix("map").unwrap_or(&stem).to_string();
        if SKIPPED_MAPS.contains(&map_id.as_str()) {
            continue;
        }
        let html_path = map_dir.join(&name);
        let png_path = if map_dir.join(format!("{stem}.png")).is_file() {
            map_dir.join(format!("{stem}.png"))
        } else {
            map_dir.join(format!("{map_id}.png"))
        };
        if !png_path.is_file() {
            log(&format!("{PREFIX} Skip {map_id}: no matching PNG."));
            continue;
        }
        let bytes = fs::read(&html_path).map_err(|error| error.to_string())?;
        let html_text = String::from_utf8_lossy(&bytes).into_owned();
        let map_name = pathway_name(&html_text, &map_id);
        map_id2name.insert(map_id.clone(), map_name.clone());
        let mut shapes: Vec<Shape> = Vec::new();
        let mut map_ko_genes: OrderedMap<String, Vec<String>> = OrderedMap::new();
        for area in areas(&html_text) {
            let mut area_colors: Vec<(i32, i32, i32)> = Vec::new();
            let mut area_ko_genes: OrderedMap<String, Vec<String>> = OrderedMap::new();
            for ko in &area.kos {
                let Some(genes) = ko2genes.get(ko) else {
                    continue;
                };
                for gene in genes {
                    let Some(value) = values.get(gene) else {
                        continue;
                    };
                    let color = value_color(value, rgb_mode);
                    if !area_colors.contains(&color) {
                        area_colors.push(color);
                    }
                    if !area_ko_genes.contains_key(ko) {
                        area_ko_genes.insert(ko.clone(), Vec::new());
                    }
                    area_ko_genes
                        .get_mut(ko)
                        .expect("inserted KO")
                        .push(gene.clone());
                    if !gene2map.contains_key(gene) {
                        gene2map.insert(gene.clone(), OrderedMap::new());
                    }
                    let nested = gene2map.get_mut(gene).expect("inserted gene");
                    if !nested.contains_key(ko) {
                        nested.insert(ko.clone(), HashSet::new());
                    }
                    nested
                        .get_mut(ko)
                        .expect("inserted KO")
                        .insert(map_id.clone());
                }
            }
            for ko in area_ko_genes.keys().to_vec() {
                let genes = area_ko_genes.get(&ko).cloned().unwrap_or_default();
                map_ko_genes.insert(ko, genes);
            }
            if !area_colors.is_empty() {
                shapes.push(Shape {
                    area,
                    colors: area_colors,
                });
            }
        }
        if !map_ko_genes.is_empty() {
            map_id2ko2genes.insert(map_id.clone(), map_ko_genes);
        }
        paint_image(
            &png_path,
            &out_dir.join(format!("map{map_id}.png")),
            &shapes,
        )?;
        write_map_html(
            &html_text, &map_id, &map_name, out_dir, rgb_mode, &values, &ko2genes, &shapes,
        )?;
        written += 1;
    }
    write_summaries(out_dir, &map_id2name, &map_id2ko2genes, &gene2map)?;
    if clean_empty {
        for entry in fs::read_dir(out_dir)
            .map_err(|error| error.to_string())?
            .filter_map(Result::ok)
        {
            let name = entry.file_name().to_string_lossy().into_owned();
            if !name.starts_with("map") {
                continue;
            }
            let rest = &name[3..];
            let map_id = rest
                .rsplit_once('.')
                .map(|(before, _)| before)
                .unwrap_or(rest);
            if !map_id2ko2genes.contains_key(&map_id.to_string()) {
                let _ = fs::remove_file(entry.path());
            }
        }
    }
    log(&format!(
        "{PREFIX} Painted {written} map(s); {} contain selected genes.",
        map_id2ko2genes.len()
    ));
    Ok(KeggMapStats {
        out_dir: out_dir.to_string_lossy().into_owned(),
        maps: written,
        with_genes: map_id2ko2genes.len(),
        rgb_mode,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("KEGG Pathway Map page is missing widget #{name}"))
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

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    let map_dir_entry = widget::<gtk::Entry>(builder, "map_dir_entry")?;
    let map_dir_btn = widget::<gtk::Button>(builder, "map_dir_btn")?;
    let gene2ko_entry = widget::<gtk::Entry>(builder, "gene2ko_entry")?;
    let gene2ko_btn = widget::<gtk::Button>(builder, "gene2ko_btn")?;
    let value_entry = widget::<gtk::Entry>(builder, "value_entry")?;
    let value_btn = widget::<gtk::Button>(builder, "value_btn")?;
    let output_dir_entry = widget::<gtk::Entry>(builder, "output_dir_entry")?;
    let output_dir_btn = widget::<gtk::Button>(builder, "output_dir_btn")?;
    let clean_check = widget::<gtk::CheckButton>(builder, "clean_check")?;
    let run_button = widget::<gtk::Button>(builder, "run_button")?;
    let progress_bar = widget::<gtk::ProgressBar>(builder, "progress_bar")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;

    super::file_chooser::bind_entry_chooser(
        &map_dir_btn,
        &map_dir_entry,
        window,
        super::file_chooser::ChooserMode::Folder,
        "Select KEGG Map Directory",
    );
    super::file_chooser::bind_entry_chooser(
        &gene2ko_btn,
        &gene2ko_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select gene-to-KO Table",
    );
    super::file_chooser::bind_entry_chooser(
        &value_btn,
        &value_entry,
        window,
        super::file_chooser::ChooserMode::Open,
        "Select gene-to-value Table",
    );
    super::file_chooser::bind_entry_chooser(
        &output_dir_btn,
        &output_dir_entry,
        window,
        super::file_chooser::ChooserMode::Folder,
        "Select Output Directory",
    );

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let map_dir = map_dir_entry.text().trim().to_string();
        let gene2ko = gene2ko_entry.text().trim().to_string();
        let value = value_entry.text().trim().to_string();
        if map_dir.is_empty() || !Path::new(&map_dir).is_dir() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: set a valid map directory."),
            );
            return;
        }
        if gene2ko.is_empty() || !Path::new(&gene2ko).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: set a valid gene-to-KO table."),
            );
            return;
        }
        if value.is_empty() || !Path::new(&value).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: set a valid value table."),
            );
            return;
        }
        let mut out_dir = output_dir_entry.text().trim().to_string();
        if out_dir.is_empty() {
            out_dir = Path::new(&map_dir)
                .join("KEGG_Map_Output")
                .to_string_lossy()
                .into_owned();
        }
        append_log(&log_textview, &format!("{PREFIX} Starting -> {out_dir}"));
        let clean_empty = clean_check.is_active();
        let map_for_worker = map_dir.clone();
        let gene_for_worker = gene2ko.clone();
        let value_for_worker = value.clone();
        let out_for_worker = PathBuf::from(&out_dir);
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                kegg_pathway_map(
                    Path::new(&map_for_worker),
                    Path::new(&gene_for_worker),
                    Path::new(&value_for_worker),
                    &out_for_worker,
                    clean_empty,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome| match outcome {
                Ok(stats) => {
                    append_log(
                        &log_for_done,
                        &format!(
                            "{PREFIX} Done: {} map(s) painted, {} with selected genes.",
                            stats.maps, stats.with_genes
                        ),
                    );
                    set_result(
                        &result_view,
                        &format!(
                            "# KEGG Pathway Map Illustrate\nMaps painted: {}\nMaps with genes: {}\nColour mode: {}\nOutput directory: {}\nSummaries: 000.TBtools.Path2Gene.summary.html, 000.TBtools.Gene2Path.summary.html\n",
                            stats.maps,
                            stats.with_genes,
                            if stats.rgb_mode {
                                "RGB values"
                            } else {
                                "log2 fold change"
                            },
                            stats.out_dir
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# KEGG Pathway Map Illustrate\n\nError:\n{error}\n"),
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
    use gtk::cairo::{Context, Format, ImageSurface};
    use std::sync::atomic::{AtomicU64, Ordering};

    static NEXT_ID: AtomicU64 = AtomicU64::new(0);

    fn temp_dir(name: &str) -> PathBuf {
        let unique = format!(
            "gntools-rs-kegg-map-{}-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed),
            name
        );
        let path = std::env::temp_dir().join(unique);
        fs::create_dir_all(&path).unwrap();
        path
    }

    fn write_white_png(path: &Path, width: i32, height: i32) {
        let surface = ImageSurface::create(Format::ARgb32, width, height).unwrap();
        let context = Context::new(&surface).unwrap();
        context.set_source_rgb(1.0, 1.0, 1.0);
        let _ = context.paint();
        drop(context);
        surface.flush();
        let mut file = File::create(path).unwrap();
        surface.write_to_png(&mut file).unwrap();
    }

    #[test]
    fn paints_a_synthetic_pathway_and_writes_summaries() {
        let work = temp_dir("run");
        let map_dir = work.join("maps");
        fs::create_dir_all(&map_dir).unwrap();
        fs::write(
            map_dir.join("map00010.html"),
            "<html><head><title>KEGG PATHWAY: Glycolysis - Reference pathway</title></head><body>\n\
             <area shape=\"rect\" coords=\"10,10,50,30\" href=\"https://www.kegg.jp/kegg-bin/show_pathway?map00010+K00001+K00002\">\n\
             <area shape=\"rect\" coords=\"60,10,100,30\" href=\"https://www.kegg.jp/kegg-bin/show_pathway?map00010+K00002\">\n\
             </body></html>\n",
        )
        .unwrap();
        write_white_png(&map_dir.join("map00010.png"), 120, 50);
        let gene2ko = work.join("gene2ko.tsv");
        fs::write(&gene2ko, "g1\tK00001\ng2\tK00002\ng3\t3\n").unwrap();
        let values = work.join("values.tsv");
        fs::write(&values, "g1\t2.5\ng2\t-1.5\ng3\t0\n").unwrap();
        assert!(!detect_rgb_mode(&values).unwrap());
        let gene_map = read_gene2ko(&gene2ko).unwrap();
        assert_eq!(
            gene_map.get(&"g3".to_string()).unwrap(),
            &vec!["K00003".to_string()]
        );
        let rgb = work.join("rgb.tsv");
        fs::write(&rgb, "g1\t1,2,3\n").unwrap();
        assert!(detect_rgb_mode(&rgb).unwrap());
        assert!(matches!(
            read_gene_values(&rgb, true).unwrap().get("g1"),
            Some(GeneValue::Rgb(1, 2, 3))
        ));

        let out_dir = work.join("out");
        let mut logs = Vec::new();
        let stats = kegg_pathway_map(
            &map_dir,
            &gene2ko,
            &values,
            &out_dir,
            false,
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.maps, 1);
        assert_eq!(stats.with_genes, 1);
        assert!(!stats.rgb_mode);
        assert!(out_dir.join("map00010.png").is_file());
        let html = fs::read_to_string(out_dir.join("map00010.html")).unwrap();
        assert!(html.contains("<area shape='rect' coords='10,10,50,30'"));
        assert!(html.contains("g1 (2.5)"));
        assert!(html.contains("g2 (-1.5)"));
        assert!(html.contains("<title>mapGlycolysis</title>"));
        let path_summary =
            fs::read_to_string(out_dir.join("000.TBtools.Path2Gene.summary.html")).unwrap();
        assert!(path_summary.contains("Glycolysis"));
        assert!(path_summary.contains("K00001:[g1]"));
        assert!(path_summary.contains("K00002:[g2]"));
        let gene_summary =
            fs::read_to_string(out_dir.join("000.TBtools.Gene2Path.summary.html")).unwrap();
        assert!(gene_summary.contains("K00001: [Glycolysis]"));
        assert!(
            logs.iter()
                .any(|line| line.contains("[KEGGMap] Painted 1 map(s); 1 contain selected genes."))
        );
        let _ = fs::remove_dir_all(work);
    }
}
