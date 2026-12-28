use gtk::gdk;
use gtk::glib;
use gtk::prelude::*;

const PREFIX: &str = "[ColorPicker]";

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

fn channel_byte(value: f32) -> u8 {
    python_round(value as f64 * 255.0).clamp(0, 255) as u8
}

pub(crate) fn rgba_to_hex(rgba: &gdk::RGBA) -> String {
    format!(
        "#{:02X}{:02X}{:02X}",
        channel_byte(rgba.red()),
        channel_byte(rgba.green()),
        channel_byte(rgba.blue())
    )
}

pub(crate) fn rgba_to_rgb(rgba: &gdk::RGBA) -> String {
    format!(
        "{},{},{}",
        channel_byte(rgba.red()),
        channel_byte(rgba.green()),
        channel_byte(rgba.blue())
    )
}

fn rgba_to_normalised(rgba: &gdk::RGBA) -> String {
    format!(
        "{:.4},{:.4},{:.4}",
        rgba.red() as f64,
        rgba.green() as f64,
        rgba.blue() as f64
    )
}

fn rgba_to_normalised_result(rgba: &gdk::RGBA) -> String {
    format!(
        "{:.4}, {:.4}, {:.4}",
        rgba.red() as f64,
        rgba.green() as f64,
        rgba.blue() as f64
    )
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("ColorPicker page is missing widget #{name}"))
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

fn update_color_fields(
    hex_entry: &gtk::Entry,
    rgb_entry: &gtk::Entry,
    normalised_entry: &gtk::Entry,
    result_view: &gtk::TextView,
    rgba: &gdk::RGBA,
) {
    let hex = rgba_to_hex(rgba);
    let rgb = rgba_to_rgb(rgba);
    let normalised = rgba_to_normalised(rgba);
    hex_entry.set_text(&hex);
    rgb_entry.set_text(&rgb);
    normalised_entry.set_text(&normalised);
    result_view.buffer().set_text(&format!(
        "# ColorPicker\n\nHEX: {hex}\nRGB (0-255): {rgb}\nRGB (0-1): {}\n",
        rgba_to_normalised_result(rgba)
    ));
}

pub fn setup(builder: &gtk::Builder, _window: &gtk::Window) -> Result<(), String> {
    let color_container = widget::<gtk::Box>(builder, "color_container")?;
    let hex_entry = widget::<gtk::Entry>(builder, "hex_entry")?;
    let rgb_entry = widget::<gtk::Entry>(builder, "rgb_entry")?;
    let normalised_entry = widget::<gtk::Entry>(builder, "normalised_entry")?;
    let copy_hex_btn = widget::<gtk::Button>(builder, "copy_hex_btn")?;
    let copy_rgb_btn = widget::<gtk::Button>(builder, "copy_rgb_btn")?;
    let result_textview = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_textview = widget::<gtk::TextView>(builder, "log_textview")?;

    let dialog = gtk::ColorDialog::new();
    dialog.set_title("Pick a Color");
    let color_button = gtk::ColorDialogButton::new(Some(dialog));
    color_button.set_rgba(&gdk::RGBA::new(0.0, 0.0, 0.0, 1.0));
    color_button.set_size_request(220, 64);
    color_container.append(&color_button);

    let hex_for_change = hex_entry.clone();
    let rgb_for_change = rgb_entry.clone();
    let normalised_for_change = normalised_entry.clone();
    let result_for_change = result_textview.clone();
    color_button.connect_rgba_notify(move |button| {
        update_color_fields(
            &hex_for_change,
            &rgb_for_change,
            &normalised_for_change,
            &result_for_change,
            &button.rgba(),
        );
    });
    update_color_fields(
        &hex_entry,
        &rgb_entry,
        &normalised_entry,
        &result_textview,
        &color_button.rgba(),
    );

    let entry_for_hex_copy = hex_entry.clone();
    let log_for_hex_copy = log_textview.clone();
    copy_hex_btn.connect_clicked(move |_| {
        let text = entry_for_hex_copy.text().to_string();
        entry_for_hex_copy.clipboard().set_text(&text);
        append_log(&log_for_hex_copy, &format!("{PREFIX} Copied {text}"));
    });
    let entry_for_rgb_copy = rgb_entry.clone();
    let log_for_rgb_copy = log_textview.clone();
    copy_rgb_btn.connect_clicked(move |_| {
        let text = entry_for_rgb_copy.text().to_string();
        entry_for_rgb_copy.clipboard().set_text(&text);
        append_log(&log_for_rgb_copy, &format!("{PREFIX} Copied {text}"));
    });

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formats_python_rounded_channels() {
        let rgba = gdk::RGBA::new(1.0, 0.5, 0.0, 1.0);
        assert_eq!(rgba_to_hex(&rgba), "#FF8000");
        assert_eq!(rgba_to_rgb(&rgba), "255,128,0");
        assert_eq!(rgba_to_normalised(&rgba), "1.0000,0.5000,0.0000");
        assert_eq!(rgba_to_normalised_result(&rgba), "1.0000, 0.5000, 0.0000");
    }

    #[test]
    fn rounds_halfway_values_like_python() {
        assert_eq!(python_round(0.5), 0);
        assert_eq!(python_round(1.5), 2);
        assert_eq!(python_round(2.5), 2);
        assert_eq!(python_round(76.5), 76);
        assert_eq!(python_round(127.5), 128);
    }
}
