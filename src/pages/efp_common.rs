use std::fs;
use std::path::Path;

use gtk::cairo::{Context, FontSlant, FontWeight};
use gtk::gdk_pixbuf::Pixbuf;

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
}
