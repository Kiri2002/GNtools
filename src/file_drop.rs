// File drag-and-drop helpers.
//
// Windows Explorer advertises dragged files with the OLE clipboard format
// `CF_HDROP`, which MSYS2's GTK does not map to `text/uri-list` (and therefore
// not to GdkFileList) for OLE drops. Registering a CF_HDROP deserializer makes
// the existing GdkFileList/GFile drop targets work without page-specific
// Windows code.

use std::path::PathBuf;

use gtk::prelude::*;
use gtk::{gdk, gio, glib};

const CF_HDROP_MIME: &str = "application/x.windows.CF_HDROP";

pub(crate) fn attach_file_drop_target<W, F>(widget: &W, on_files: F)
where
    W: IsA<gtk::Widget>,
    F: Fn(Vec<gio::File>) -> bool + 'static,
{
    let target = gtk::DropTarget::new(gdk::FileList::static_type(), gdk::DragAction::COPY);
    target.connect_drop(move |_target, value, _x, _y| {
        let Ok(file_list) = value.get::<gdk::FileList>() else {
            return false;
        };
        on_files(file_list.files())
    });
    widget.add_controller(target);
}

fn u32_at(bytes: &[u8], offset: usize) -> Option<u32> {
    let slice = bytes.get(offset..offset + 4)?;
    Some(u32::from_le_bytes([slice[0], slice[1], slice[2], slice[3]]))
}

/// Parse a Windows `CF_HDROP` / `DROPFILES` payload into a path list.
pub(crate) fn parse_cf_hdrop(bytes: &[u8]) -> Result<Vec<PathBuf>, String> {
    if bytes.len() < 20 {
        return Err("CF_HDROP payload is too short.".to_string());
    }
    let offset =
        u32_at(bytes, 0).ok_or_else(|| "CF_HDROP payload is truncated.".to_string())? as usize;
    if offset < 20 || offset > bytes.len() {
        return Err("CF_HDROP file-list offset is invalid.".to_string());
    }
    let wide = u32_at(bytes, 16).ok_or_else(|| "CF_HDROP payload is truncated.".to_string())? != 0;
    let data = &bytes[offset..];
    let mut paths = Vec::new();

    if wide {
        if data.len() % 2 != 0 {
            return Err("CF_HDROP wide path data has an odd length.".to_string());
        }
        let mut current: Vec<u16> = Vec::new();
        for chunk in data.chunks_exact(2) {
            let unit = u16::from_le_bytes([chunk[0], chunk[1]]);
            if unit == 0 {
                if current.is_empty() {
                    break;
                }
                paths.push(PathBuf::from(String::from_utf16_lossy(&current)));
                current.clear();
            } else {
                current.push(unit);
            }
        }
        if !current.is_empty() {
            paths.push(PathBuf::from(String::from_utf16_lossy(&current)));
        }
    } else {
        let mut current: Vec<u8> = Vec::new();
        for &byte in data {
            if byte == 0 {
                if current.is_empty() {
                    break;
                }
                paths.push(PathBuf::from(
                    String::from_utf8_lossy(&current).into_owned(),
                ));
                current.clear();
            } else {
                current.push(byte);
            }
        }
        if !current.is_empty() {
            paths.push(PathBuf::from(
                String::from_utf8_lossy(&current).into_owned(),
            ));
        }
    }

    if paths.is_empty() {
        Err("CF_HDROP payload contains no file paths.".to_string())
    } else {
        Ok(paths)
    }
}

fn deserialize_cf_hdrop(deserializer: &gdk::ContentDeserializer, _task_data: &mut Option<()>) {
    let input = deserializer.input_stream();
    let cancellable = deserializer.cancellable();
    let priority = deserializer.priority();
    let output = gio::MemoryOutputStream::new_resizable();
    let output_for_done = output.clone();
    let deserializer_for_done = deserializer.clone();

    output.splice_async(
        &input,
        gio::OutputStreamSpliceFlags::CLOSE_SOURCE | gio::OutputStreamSpliceFlags::CLOSE_TARGET,
        priority,
        cancellable.as_ref(),
        move |result| {
            if let Err(error) = result {
                deserializer_for_done.return_error(error);
                return;
            }
            let bytes = output_for_done.steal_as_bytes();
            let paths = match parse_cf_hdrop(&bytes) {
                Ok(paths) => paths,
                Err(message) => {
                    deserializer_for_done
                        .return_error(glib::Error::new(gio::IOErrorEnum::InvalidData, &message));
                    return;
                }
            };
            let value = if deserializer_for_done.type_() == gio::File::static_type() {
                match paths.first() {
                    Some(path) => gio::File::for_path(path).to_value(),
                    None => {
                        deserializer_for_done.return_error(glib::Error::new(
                            gio::IOErrorEnum::InvalidData,
                            "CF_HDROP payload contains no file paths.",
                        ));
                        return;
                    }
                }
            } else {
                let files: Vec<gio::File> = paths.iter().map(gio::File::for_path).collect();
                gdk::FileList::from_array(&files).to_value()
            };
            deserializer_for_done.set_value(value);
            deserializer_for_done.return_success();
        },
    );
}

pub(crate) fn install_cf_hdrop_deserializer() {
    if !cfg!(target_os = "windows") {
        return;
    }
    static ONCE: std::sync::Once = std::sync::Once::new();
    ONCE.call_once(|| {
        for type_ in [gdk::FileList::static_type(), gio::File::static_type()] {
            gdk::content_register_deserializer::<(), _>(CF_HDROP_MIME, type_, deserialize_cf_hdrop);
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    fn payload(paths: &[&str], wide: bool, offset: usize) -> Vec<u8> {
        let mut bytes = vec![0u8; offset];
        bytes[0..4].copy_from_slice(&(offset as u32).to_le_bytes());
        bytes[16..20].copy_from_slice(&(u32::from(wide)).to_le_bytes());
        if wide {
            for path in paths {
                for unit in path.encode_utf16() {
                    bytes.extend_from_slice(&unit.to_le_bytes());
                }
                bytes.extend_from_slice(&0u16.to_le_bytes());
            }
            bytes.extend_from_slice(&0u16.to_le_bytes());
        } else {
            for path in paths {
                bytes.extend_from_slice(path.as_bytes());
                bytes.push(0);
            }
            bytes.push(0);
        }
        bytes
    }

    #[test]
    fn parses_wide_and_ansi_hdrop_payloads() {
        let wide_paths = [r"C:\Users\Kiri\file.fa", r"C:\数据\sample.txt"];
        let parsed = parse_cf_hdrop(&payload(&wide_paths, true, 24)).unwrap();
        assert_eq!(
            parsed,
            wide_paths
                .map(PathBuf::from)
                .into_iter()
                .collect::<Vec<_>>()
        );
        let ansi_paths = [r"C:\temp\a.txt", r"C:\temp\b.txt"];
        let parsed = parse_cf_hdrop(&payload(&ansi_paths, false, 20)).unwrap();
        assert_eq!(
            parsed,
            ansi_paths
                .map(PathBuf::from)
                .into_iter()
                .collect::<Vec<_>>()
        );
    }

    #[test]
    fn rejects_invalid_hdrop_payloads() {
        assert!(parse_cf_hdrop(&[0u8; 10]).is_err());
        assert!(parse_cf_hdrop(&[0u8; 20]).is_err());
        let mut invalid = payload(&[], true, 20);
        invalid[0..4].copy_from_slice(&999u32.to_le_bytes());
        assert!(parse_cf_hdrop(&invalid).is_err());
    }
}
