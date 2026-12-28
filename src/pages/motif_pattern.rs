use std::fs::File;
use std::path::Path;
use std::sync::mpsc;

use gtk::cairo::{Context, Format, ImageSurface};
use gtk::glib;
use gtk::prelude::*;

use super::RunState;
use super::biosequence_common::{
    TextAlign, draw_text_baseline, draw_text_centered, draw_text_top_centered, format_tick,
    measure_text, nice_ticks, resolve_png_output,
};
use super::mast_xml::{MotifSequence, parse_motif_hits};

const PREFIX: &str = "[MotifPattern]";
const DPI: f64 = 150.0;
const PT_TO_PX: f64 = DPI / 72.0;
const BLACK: (f64, f64, f64) = (0.0, 0.0, 0.0);
const LINE_COLOR: (f64, f64, f64) = (94.0 / 255.0, 92.0 / 255.0, 100.0 / 255.0);
const HIT_EDGE: (f64, f64, f64) = (36.0 / 255.0, 31.0 / 255.0, 49.0 / 255.0);
const PALETTE: [u32; 26] = [
    0x1c71d8, 0xe01b24, 0x2ec27e, 0xe5a50a, 0x9141ac, 0x26a269, 0xc061cb, 0xf6d32d, 0xff7800,
    0x62a0ea, 0xa51d2d, 0x57e389, 0xed333b, 0x5e5c64, 0x986a44, 0x3584e4, 0x813d9c, 0x33d17a,
    0xf66151, 0x99c1f1, 0xc64600, 0x8ff0a4, 0xcdab8f, 0xf9f06b, 0x3584e4, 0x1a5fb4,
];

#[derive(Debug, Clone)]
pub(crate) struct MotifStats {
    pub(crate) out_path: String,
    pub(crate) sequences: usize,
    pub(crate) hits: usize,
    pub(crate) motifs: i64,
}

struct HitLabel {
    text: String,
    x: f64,
    y: f64,
}

fn rgb(value: u32) -> (f64, f64, f64) {
    (
        f64::from((value >> 16) & 0xff) / 255.0,
        f64::from((value >> 8) & 0xff) / 255.0,
        f64::from(value & 0xff) / 255.0,
    )
}

fn effective_hit_length(sequence_length: f64, hit_length: i64) -> f64 {
    if hit_length <= 0 {
        (sequence_length * 0.02).max(1.0)
    } else {
        hit_length as f64
    }
}

#[allow(clippy::too_many_arguments)]
fn render_motif_pattern(
    sequences: &[MotifSequence],
    out_png: &Path,
    max_motif: i64,
    show_numbers: bool,
    show_labels: bool,
    title: &str,
) -> Result<usize, String> {
    if sequences.is_empty() {
        return Err("No sequences with motif hits were found.".to_string());
    }
    let count = sequences.len();
    let height_in = 2.4_f64.max((count as f64 * 0.5 + 1.6).min(30.0));
    let width = (11.0 * DPI).round() as i32;
    let height = (height_in * DPI).round() as i32;
    let width_f = f64::from(width);
    let height_f = f64::from(height);

    let mut x_data_max = 1.0_f64;
    for sequence in sequences {
        let sequence_length = sequence.length.max(1) as f64;
        x_data_max = x_data_max.max(sequence_length);
        for hit in &sequence.hits {
            if hit.index > max_motif {
                continue;
            }
            let hit_length = effective_hit_length(sequence_length, hit.length);
            x_data_max = x_data_max.max(hit.start as f64 + hit_length);
        }
    }
    let x_min = 0.0;
    let x_max = x_data_max * 1.05;
    let (x_ticks, x_step) = nice_ticks(x_min, x_max, 6);
    let y_min = -0.18;
    let y_max = (count as f64 - 1.0) + 0.18;
    let y_margin = (y_max - y_min) * 0.05;
    let y_min = y_min - y_margin;
    let y_max = y_max + y_margin;

    let scratch_surface =
        ImageSurface::create(Format::ARgb32, 1, 1).map_err(|error| error.to_string())?;
    let scratch = Context::new(&scratch_surface).map_err(|error| error.to_string())?;
    let title_size = 12.0 * PT_TO_PX;
    let axis_label_size = 10.0 * PT_TO_PX;
    let tick_label_size = 10.0 * PT_TO_PX;
    let y_label_size = 6.0 * PT_TO_PX;
    let hit_label_size = 6.0 * PT_TO_PX;
    let title_metrics = (!title.is_empty()).then(|| measure_text(&scratch, title, title_size));
    let x_label_metrics = measure_text(&scratch, "Position (bp)", axis_label_size);
    let max_tick_height = x_ticks
        .iter()
        .map(|value| measure_text(&scratch, &format_tick(*value, x_step), tick_label_size).height)
        .fold(0.0_f64, f64::max);
    let max_label_width = if show_labels {
        sequences
            .iter()
            .map(|sequence| measure_text(&scratch, &sequence.name, y_label_size).width)
            .fold(0.0_f64, f64::max)
    } else {
        0.0
    };
    drop(scratch);
    drop(scratch_surface);

    let figure_pad = 0.15 * DPI;
    let right_margin = 0.15 * DPI;
    let tick_length = 3.5 * PT_TO_PX;
    let tick_pad = 3.5 * PT_TO_PX;
    let label_pad = 4.0 * PT_TO_PX;
    let title_pad = 6.0 * PT_TO_PX;
    let top_margin = match &title_metrics {
        Some(metrics) => figure_pad + (-metrics.y_bearing) + title_pad,
        None => figure_pad,
    };
    let bottom_margin =
        figure_pad + x_label_metrics.height + label_pad + max_tick_height + tick_pad + tick_length;
    let left_margin = figure_pad
        + tick_length
        + if show_labels {
            tick_pad + max_label_width
        } else {
            0.0
        };
    let plot_left = left_margin;
    let plot_right = width_f - right_margin;
    let plot_top = top_margin;
    let plot_bottom = height_f - bottom_margin;
    if plot_right <= plot_left || plot_bottom <= plot_top {
        return Err("Figure margins leave no room for the motif plot.".to_string());
    }
    let plot_width = plot_right - plot_left;
    let plot_height = plot_bottom - plot_top;
    let map_x = |value: f64| plot_left + (value - x_min) / (x_max - x_min) * plot_width;
    let map_y = |value: f64| plot_bottom - (value - y_min) / (y_max - y_min) * plot_height;

    let surface =
        ImageSurface::create(Format::ARgb32, width, height).map_err(|error| error.to_string())?;
    let context = Context::new(&surface).map_err(|error| error.to_string())?;
    context.set_source_rgb(1.0, 1.0, 1.0);
    let _ = context.paint();

    let mut labels = Vec::new();
    let mut shown = 0usize;
    let _ = context.save();
    context.rectangle(plot_left, plot_top, plot_width, plot_height);
    context.clip();
    for (row, sequence) in sequences.iter().enumerate() {
        let y = count as f64 - row as f64 - 1.0;
        let sequence_length = sequence.length.max(1) as f64;
        context.set_source_rgb(LINE_COLOR.0, LINE_COLOR.1, LINE_COLOR.2);
        context.set_line_width(1.0 * PT_TO_PX);
        context.move_to(map_x(0.0), map_y(y));
        context.line_to(map_x(sequence_length), map_y(y));
        let _ = context.stroke();
        for hit in &sequence.hits {
            if hit.index > max_motif {
                continue;
            }
            let hit_length = effective_hit_length(sequence_length, hit.length);
            let left = map_x(hit.start as f64);
            let right = map_x(hit.start as f64 + hit_length);
            let top = map_y(y + 0.18);
            let bottom = map_y(y - 0.18);
            let color = rgb(PALETTE[hit.index.rem_euclid(PALETTE.len() as i64) as usize]);
            context.rectangle(
                left.min(right),
                top.min(bottom),
                (right - left).abs(),
                (bottom - top).abs(),
            );
            context.set_source_rgb(color.0, color.1, color.2);
            let _ = context.fill_preserve();
            context.set_source_rgb(HIT_EDGE.0, HIT_EDGE.1, HIT_EDGE.2);
            context.set_line_width(0.4 * PT_TO_PX);
            let _ = context.stroke();
            if show_numbers {
                labels.push(HitLabel {
                    text: hit.index.to_string(),
                    x: hit.start as f64 + hit_length / 2.0,
                    y: y + 0.24,
                });
            }
            shown += 1;
        }
    }
    let _ = context.restore();

    for row in 0..count {
        let y = map_y(count as f64 - row as f64 - 1.0);
        context.set_source_rgb(BLACK.0, BLACK.1, BLACK.2);
        context.set_line_width(0.8 * PT_TO_PX);
        context.move_to(plot_left - tick_length, y);
        context.line_to(plot_left, y);
        let _ = context.stroke();
        if show_labels {
            draw_text_centered(
                &context,
                &sequences[row].name,
                plot_left - tick_length - tick_pad,
                y,
                y_label_size,
                BLACK,
                TextAlign::Right,
            );
        }
    }

    context.set_source_rgb(BLACK.0, BLACK.1, BLACK.2);
    context.set_line_width(0.8 * PT_TO_PX);
    context.move_to(plot_left, plot_bottom);
    context.line_to(plot_right, plot_bottom);
    let _ = context.stroke();

    for value in &x_ticks {
        let x = map_x(*value);
        if x < plot_left - 0.5 || x > plot_right + 0.5 {
            continue;
        }
        context.set_line_width(0.8 * PT_TO_PX);
        context.move_to(x, plot_bottom);
        context.line_to(x, plot_bottom + tick_length);
        let _ = context.stroke();
        draw_text_top_centered(
            &context,
            &format_tick(*value, x_step),
            x,
            plot_bottom + tick_length + tick_pad,
            tick_label_size,
            BLACK,
        );
    }

    if let Some(metrics) = &title_metrics {
        draw_text_baseline(
            &context,
            title,
            (plot_left + plot_right) / 2.0,
            plot_top - title_pad,
            title_size,
            BLACK,
            TextAlign::Center,
        );
        let _ = metrics;
    }
    draw_text_top_centered(
        &context,
        "Position (bp)",
        (plot_left + plot_right) / 2.0,
        plot_bottom + tick_length + tick_pad + max_tick_height + label_pad,
        axis_label_size,
        BLACK,
    );

    for label in &labels {
        let metrics = measure_text(&context, &label.text, hit_label_size);
        let baseline = map_y(label.y) - metrics.y_bearing - metrics.height;
        draw_text_baseline(
            &context,
            &label.text,
            map_x(label.x),
            baseline,
            hit_label_size,
            BLACK,
            TextAlign::Center,
        );
    }

    drop(context);
    surface.flush();
    let mut file = File::create(out_png).map_err(|error| error.to_string())?;
    surface
        .write_to_png(&mut file)
        .map_err(|error| error.to_string())?;
    Ok(shown)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn motif_pattern(
    xml_path: &Path,
    out_png: &Path,
    max_motif: i64,
    show_numbers: bool,
    show_labels: bool,
    title: &str,
    log: &mut dyn FnMut(&str),
) -> Result<MotifStats, String> {
    if !xml_path.is_file() {
        return Err(format!("XML not found: {}", xml_path.display()));
    }
    let (sequences, found_motif) = parse_motif_hits(xml_path, log)?;
    let max_motif = if max_motif <= 0 {
        found_motif + 1
    } else {
        max_motif
    };
    let shown = render_motif_pattern(
        &sequences,
        out_png,
        max_motif,
        show_numbers,
        show_labels,
        title,
    )?;
    log(&format!("{PREFIX} {shown} motif hit(s) drawn"));
    log(&format!("{PREFIX} Wrote {}", out_png.display()));
    Ok(MotifStats {
        out_path: out_png.display().to_string(),
        sequences: sequences.len(),
        hits: shown,
        motifs: found_motif + 1,
    })
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Motif Pattern page is missing widget #{name}"))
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
    let max_spin = widget::<gtk::SpinButton>(builder, "max_spin")?;
    let numbers_check = widget::<gtk::CheckButton>(builder, "numbers_check")?;
    let labels_check = widget::<gtk::CheckButton>(builder, "labels_check")?;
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
        "Select MEME or MAST XML",
    );
    super::file_chooser::bind_entry_chooser(
        &output_btn,
        &output_entry,
        window,
        super::file_chooser::ChooserMode::Save,
        "Save Motif Pattern PNG",
    );
    for entry in [&input_entry, &output_entry] {
        bind_drop_target(entry);
    }

    let state = RunState::new(run_button.clone(), progress_bar);
    run_button.connect_clicked(move |_| {
        let input = input_entry.text().trim().to_string();
        if input.is_empty() || !Path::new(&input).is_file() {
            append_log(
                &log_textview,
                &format!("{PREFIX} Error: select a MEME or MAST XML file."),
            );
            return;
        }
        let output = resolve_png_output(Path::new(&input), &output_entry.text(), "MotifPattern.png");
        let max_motif = max_spin.value().max(0.0) as i64;
        let show_numbers = numbers_check.is_active();
        let show_labels = labels_check.is_active();
        let title = title_entry.text().trim().to_string();
        append_log(&log_textview, &format!("{PREFIX} Drawing {input} ..."));
        let log_for_update = log_textview.clone();
        let log_for_done = log_textview.clone();
        let result_view = result_textview.clone();
        state.run_with_logs(
            move |logs: mpsc::Sender<String>| {
                let mut emit = |message: &str| {
                    let _ = logs.send(message.to_string());
                };
                motif_pattern(
                    Path::new(&input),
                    &output,
                    max_motif,
                    show_numbers,
                    show_labels,
                    &title,
                    &mut emit,
                )
            },
            move |message| append_log(&log_for_update, &message),
            move |outcome: Result<MotifStats, String>| match outcome {
                Ok(stats) => {
                    append_log(&log_for_done, &format!("{PREFIX} Done."));
                    set_result(
                        &result_view,
                        &format!(
                            "# Visualize Motif Pattern\nSequences: {}\nMotif hits: {}\nMotifs: {}\nOutput: {}\n",
                            stats.sequences, stats.hits, stats.motifs, stats.out_path
                        ),
                    );
                }
                Err(error) => {
                    append_log(&log_for_done, &format!("{PREFIX} Error: {error}"));
                    set_result(
                        &result_view,
                        &format!("# Visualize Motif Pattern\n\nError:\n{error}\n"),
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
            "gntools-rs-motif-pattern-{}-{}-{}",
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

    fn mast_xml() -> &'static str {
        concat!(
            "<MAST version=\"5\"><sequences>",
            "<sequence name=\"SeqA\" length=\"100\"><seg>",
            "<hit pos=\"10\" idx=\"1\" match=\"ACGT\"/>",
            "<hit pos=\"30\" idx=\"2\" match=\"AC\"/>",
            "</seg></sequence>",
            "<sequence name=\"SeqB\" length=\"80\"><seg>",
            "<hit pos=\"5\" idx=\"0\" match=\"A\"/>",
            "</seg></sequence>",
            "</sequences></MAST>"
        )
    }

    fn meme_xml() -> &'static str {
        concat!(
            "<MEME version=\"5\"><training_set>",
            "<sequence id=\"1\" name=\"SeqA\" length=\"100\"/>",
            "<sequence id=\"2\" name=\"SeqB\" length=\"80\"/>",
            "</training_set><motifs>",
            "<motif id=\"MEME-1\" width=\"5\"/>",
            "<motif id=\"MEME-2\" width=\"8\"/>",
            "</motifs><scanned_sites_summary>",
            "<scanned_site_sequence sequence_id=\"1\">",
            "<scanned_site motif_id=\"MEME-1\" position=\"10\" pvalue=\"1e-7\"/>",
            "<scanned_site motif_id=\"MEME-2\" position=\"30\" pvalue=\"1e-4\"/>",
            "</scanned_site_sequence>",
            "<scanned_site_sequence sequence_id=\"2\">",
            "<scanned_site motif_id=\"MEME-1\" position=\"5\" pvalue=\"0\"/>",
            "</scanned_site_sequence>",
            "</scanned_sites_summary></MEME>"
        )
    }

    #[test]
    fn renders_mast_meme_hits_and_applies_filters() {
        let work = temp_dir("render");
        let mast = work.join("mast.xml");
        fs::write(&mast, mast_xml()).unwrap();
        let output = work.join("mast.png");
        let mut logs = Vec::new();
        let stats = motif_pattern(
            &mast,
            &output,
            0,
            true,
            true,
            "Motif Pattern",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.sequences, 2);
        assert_eq!(stats.hits, 3);
        assert_eq!(stats.motifs, 3);
        assert_eq!(stats.out_path, output.display().to_string());
        assert_eq!(png_dimensions(&output), (1650, 390));
        assert!(logs.contains(&"[MotifPattern] 2 sequence(s), 3 motif(s)".to_string()));
        assert!(logs.contains(&"[MotifPattern] 3 motif hit(s) drawn".to_string()));
        assert!(logs.contains(&format!("[MotifPattern] Wrote {}", output.display())));

        let filtered = work.join("filtered.png");
        logs.clear();
        let stats = motif_pattern(&mast, &filtered, 1, false, false, "", &mut |message| {
            logs.push(message.to_string())
        })
        .unwrap();
        assert_eq!(stats.sequences, 2);
        assert_eq!(stats.hits, 2);
        assert_eq!(stats.motifs, 3);
        assert_eq!(png_dimensions(&filtered), (1650, 390));
        assert!(logs.contains(&"[MotifPattern] 2 motif hit(s) drawn".to_string()));

        let meme = work.join("meme.xml");
        fs::write(&meme, meme_xml()).unwrap();
        let meme_output = work.join("meme.png");
        logs.clear();
        let stats = motif_pattern(
            &meme,
            &meme_output,
            0,
            true,
            true,
            "Motif Pattern",
            &mut |message| logs.push(message.to_string()),
        )
        .unwrap();
        assert_eq!(stats.sequences, 2);
        assert_eq!(stats.hits, 2);
        assert_eq!(stats.motifs, 1);
        assert_eq!(png_dimensions(&meme_output), (1650, 390));
        assert!(logs.contains(&"[MotifPattern] 2 sequence(s), 1 motif(s)".to_string()));
        assert!(logs.contains(&"[MotifPattern] 2 motif hit(s) drawn".to_string()));
        let _ = fs::remove_dir_all(work);
    }

    #[test]
    fn reports_motif_pattern_errors() {
        let work = temp_dir("errors");
        let missing = work.join("missing.xml");
        let output = work.join("out.png");
        let mut log = |_message: &str| {};
        assert_eq!(
            motif_pattern(&missing, &output, 26, true, true, "Motif Pattern", &mut log)
                .unwrap_err(),
            format!("XML not found: {}", missing.display())
        );
        let unsupported = work.join("other.xml");
        fs::write(&unsupported, "<OTHER></OTHER>").unwrap();
        assert_eq!(
            motif_pattern(
                &unsupported,
                &output,
                26,
                true,
                true,
                "Motif Pattern",
                &mut log
            )
            .unwrap_err(),
            "Unsupported root element <OTHER> (expected MAST or MEME)."
        );
        let no_summary = work.join("no-summary.xml");
        fs::write(&no_summary, "<MEME><training_set></training_set></MEME>").unwrap();
        assert_eq!(
            motif_pattern(
                &no_summary,
                &output,
                26,
                true,
                true,
                "Motif Pattern",
                &mut log
            )
            .unwrap_err(),
            "No <scanned_sites_summary> section in the MEME XML."
        );
        let _ = fs::remove_dir_all(work);
    }
}
