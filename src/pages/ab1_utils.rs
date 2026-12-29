use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};

pub(crate) const CHANNEL_BASES: [char; 4] = ['A', 'C', 'G', 'T'];
const CHANNEL_TAGS: [&str; 4] = ["DATA9", "DATA10", "DATA11", "DATA12"];

#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Ab1Read {
    pub(crate) path: PathBuf,
    pub(crate) sample: String,
    pub(crate) bases: String,
    pub(crate) positions: Vec<i64>,
    pub(crate) channels: [Vec<f64>; 4],
    pub(crate) length: usize,
}

#[derive(Clone, Debug)]
struct Tag {
    code: u16,
    elem_size: u16,
    elem_num: u32,
    data: Vec<u8>,
}

fn read_u16(bytes: &[u8], offset: usize) -> Option<u16> {
    bytes
        .get(offset..offset.checked_add(2)?)
        .and_then(|slice| slice.try_into().ok())
        .map(u16::from_be_bytes)
}

fn read_u32(bytes: &[u8], offset: usize) -> Option<u32> {
    bytes
        .get(offset..offset.checked_add(4)?)
        .and_then(|slice| slice.try_into().ok())
        .map(u32::from_be_bytes)
}

fn numeric_values(tag: &Tag, label: &str) -> Result<Vec<f64>, String> {
    let elem_size = tag.elem_size as usize;
    let count = tag.elem_num as usize;
    if elem_size == 0 {
        return Err(format!("{label} has an invalid element size."));
    }
    let required = count
        .checked_mul(elem_size)
        .ok_or_else(|| format!("{label} is too large."))?;
    if required > tag.data.len() {
        return Err(format!("{label} is truncated."));
    }
    let data = &tag.data[..required];
    let mut values = Vec::with_capacity(count);
    match tag.code {
        1 => values.extend(data.iter().map(|value| *value as f64)),
        3 => {
            for chunk in data.chunks_exact(2) {
                values.push(u16::from_be_bytes([chunk[0], chunk[1]]) as f64);
            }
        }
        4 => {
            for chunk in data.chunks_exact(2) {
                values.push(i16::from_be_bytes([chunk[0], chunk[1]]) as f64);
            }
        }
        5 => {
            for chunk in data.chunks_exact(4) {
                values.push(i32::from_be_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]) as f64);
            }
        }
        _ => {
            return Err(format!(
                "{label} has unsupported numeric data type {}.",
                tag.code
            ));
        }
    }
    Ok(values)
}

fn string_value(tag: &Tag, label: &str) -> Result<String, String> {
    let bytes = match tag.code {
        2 => tag.data.clone(),
        18 => {
            if tag.data.is_empty() {
                Vec::new()
            } else {
                let length = tag.data[0] as usize;
                let end = 1usize.saturating_add(length).min(tag.data.len());
                tag.data[1..end].to_vec()
            }
        }
        19 => {
            let mut end = tag.data.len();
            while end > 0 && tag.data[end - 1] == 0 {
                end -= 1;
            }
            tag.data[..end].to_vec()
        }
        _ => {
            return Err(format!(
                "{label} has unsupported string data type {}.",
                tag.code
            ));
        }
    };
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

pub(crate) fn read_ab1(path: &Path) -> Result<Ab1Read, String> {
    if !path.is_file() {
        return Err(format!("AB1 file not found: {}", path.display()));
    }
    let filename = path
        .file_name()
        .and_then(|name| name.to_str())
        .unwrap_or("AB1 file")
        .to_string();
    let bytes = fs::read(path).map_err(|error| format!("Cannot read {filename}: {error}"))?;
    if bytes.len() < 34 || &bytes[..4] != b"ABIF" {
        return Err(format!("Cannot read {filename}: not an ABIF file."));
    }

    let directory_entry_size = read_u16(&bytes, 16)
        .ok_or_else(|| format!("Cannot read {filename}: invalid ABIF header."))?
        as usize;
    let directory_entries = read_u32(&bytes, 18)
        .ok_or_else(|| format!("Cannot read {filename}: invalid ABIF header."))?
        as usize;
    let directory_offset = read_u32(&bytes, 26)
        .ok_or_else(|| format!("Cannot read {filename}: invalid ABIF header."))?
        as usize;
    if directory_entry_size < 28 {
        return Err(format!(
            "Cannot read {filename}: invalid ABIF directory entry size."
        ));
    }
    let directory_size = directory_entries
        .checked_mul(directory_entry_size)
        .ok_or_else(|| format!("Cannot read {filename}: invalid ABIF directory."))?;
    let directory_end = directory_offset
        .checked_add(directory_size)
        .ok_or_else(|| format!("Cannot read {filename}: invalid ABIF directory."))?;
    if directory_end > bytes.len() {
        return Err(format!(
            "Cannot read {filename}: ABIF directory is truncated."
        ));
    }

    let mut tags = HashMap::<String, Tag>::new();
    for index in 0..directory_entries {
        let start = directory_offset + index * directory_entry_size;
        let tag_name = String::from_utf8_lossy(&bytes[start..start + 4])
            .trim_end_matches('\0')
            .to_string();
        let rank = read_u32(&bytes, start + 4).unwrap_or(0);
        let key = format!("{tag_name}{rank}");
        if !matches!(
            key.as_str(),
            "DATA9" | "DATA10" | "DATA11" | "DATA12" | "PLOC2" | "PBAS2" | "SMPL1"
        ) {
            continue;
        }
        let code = read_u16(&bytes, start + 8).unwrap_or(0);
        let elem_size = read_u16(&bytes, start + 10).unwrap_or(0);
        let elem_num = read_u32(&bytes, start + 12).unwrap_or(0);
        let data_size = read_u32(&bytes, start + 16).unwrap_or(0) as usize;
        let data_offset = if data_size <= 4 {
            start + 20
        } else {
            read_u32(&bytes, start + 20).unwrap_or(0) as usize
        };
        let data_end = data_offset
            .checked_add(data_size)
            .ok_or_else(|| format!("Cannot read {filename}: invalid ABIF tag offset."))?;
        if data_end > bytes.len() {
            return Err(format!(
                "Cannot read {filename}: ABIF tag {key} is truncated."
            ));
        }
        tags.insert(
            key,
            Tag {
                code,
                elem_size,
                elem_num,
                data: bytes[data_offset..data_end].to_vec(),
            },
        );
    }

    let mut channels: [Vec<f64>; 4] = std::array::from_fn(|_| Vec::new());
    for (index, key) in CHANNEL_TAGS.iter().enumerate() {
        let tag = tags
            .get(*key)
            .ok_or_else(|| format!("{filename} has no {key} trace channel."))?;
        channels[index] = numeric_values(tag, key)?;
    }
    let positions = match tags.get("PLOC2") {
        Some(tag) => numeric_values(tag, "PLOC2")?
            .into_iter()
            .map(|value| value as i64)
            .collect(),
        None => Vec::new(),
    };
    let bases = match tags.get("PBAS2") {
        Some(tag) => string_value(tag, "PBAS2")?,
        None => String::new(),
    };
    let sample = tags
        .get("SMPL1")
        .and_then(|tag| string_value(tag, "SMPL1").ok())
        .map(|value| value.trim().trim_end_matches('\0').to_string())
        .filter(|value| !value.is_empty() && value != "<unknown id>")
        .unwrap_or_else(|| {
            path.file_stem()
                .and_then(|stem| stem.to_str())
                .unwrap_or("")
                .to_string()
        });
    let length = channels.iter().map(Vec::len).max().unwrap_or(0);

    Ok(Ab1Read {
        path: path.to_path_buf(),
        sample,
        bases,
        positions,
        channels,
        length,
    })
}

pub(crate) fn read_paths(list_path: &str, text: &str) -> Result<Vec<PathBuf>, String> {
    let raw = if list_path.is_empty() {
        text.to_string()
    } else {
        let path = Path::new(list_path);
        if !path.is_file() {
            return Err(format!("File list not found: {list_path}"));
        }
        fs::read_to_string(path).map_err(|error| format!("Cannot read {list_path}: {error}"))?
    };
    Ok(raw
        .lines()
        .filter(|line| !line.trim().is_empty() && !line.starts_with('#'))
        .map(|line| PathBuf::from(line.trim()))
        .collect())
}

pub(crate) fn resolve_output_path(first_input: &Path, output: &str, default_name: &str) -> PathBuf {
    let output = output.trim();
    let mut path = if output.is_empty() || Path::new(output).is_dir() {
        let directory = if output.is_empty() {
            first_input
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .unwrap_or_else(|| Path::new("."))
        } else {
            Path::new(output)
        };
        directory.join(default_name)
    } else {
        PathBuf::from(output)
    };
    if !path
        .to_string_lossy()
        .to_ascii_lowercase()
        .ends_with(".png")
    {
        let mut value = path.into_os_string();
        value.push(".png");
        path = PathBuf::from(value);
    }
    path
}

pub(crate) fn base_color(base: char) -> (f64, f64, f64) {
    match base.to_ascii_uppercase() {
        'A' => (
            0x26 as f64 / 255.0,
            0xa2 as f64 / 255.0,
            0x69 as f64 / 255.0,
        ),
        'C' => (
            0x1c as f64 / 255.0,
            0x71 as f64 / 255.0,
            0xd8 as f64 / 255.0,
        ),
        'G' => (
            0x24 as f64 / 255.0,
            0x1f as f64 / 255.0,
            0x31 as f64 / 255.0,
        ),
        'T' => (
            0xe0 as f64 / 255.0,
            0x1b as f64 / 255.0,
            0x24 as f64 / 255.0,
        ),
        _ => (
            0x77 as f64 / 255.0,
            0x76 as f64 / 255.0,
            0x7b as f64 / 255.0,
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/ab1")
            .join(name)
    }

    #[test]
    fn reads_abif_channels_positions_bases_and_sample() {
        let read = read_ab1(&fixture("read1.ab1")).unwrap();
        assert_eq!(read.sample, "Read1");
        assert_eq!(read.bases, "ACGTACGTACGT");
        assert_eq!(
            read.positions,
            vec![12, 24, 36, 48, 60, 72, 84, 96, 108, 120, 132, 144]
        );
        assert_eq!(read.length, 160);
        assert!(read.channels.iter().all(|channel| channel.len() == 160));
        assert_eq!(read.channels[0][12], 300.0);
        assert_eq!(read.channels[1][24], 300.0);
        assert_eq!(read.channels[2][36], 300.0);
        assert_eq!(read.channels[3][48], 300.0);
    }

    #[test]
    fn rejects_missing_and_invalid_files() {
        let missing = read_ab1(Path::new("/definitely/not/an.ab1")).unwrap_err();
        assert!(missing.starts_with("AB1 file not found: "));

        let work = std::env::temp_dir().join(format!("gntools-ab1-bad-{}", std::process::id()));
        let _ = fs::create_dir_all(&work);
        let bad = work.join("bad.ab1");
        fs::write(&bad, b"not an ABIF file").unwrap();
        let error = read_ab1(&bad).unwrap_err();
        assert!(error.contains("not an ABIF file."), "{error}");
        let truncated = work.join("truncated.ab1");
        fs::write(&truncated, b"ABIF").unwrap();
        let error = read_ab1(&truncated).unwrap_err();
        assert!(error.contains("not an ABIF file."), "{error}");
        let _ = fs::remove_dir_all(&work);
    }

    #[test]
    fn parses_path_lists_and_comments() {
        let paths = read_paths("", " #not-a-comment\nalpha.ab1\n\n#comment\n beta.ab1 \n").unwrap();
        assert_eq!(
            paths,
            vec![
                PathBuf::from("#not-a-comment"),
                PathBuf::from("alpha.ab1"),
                PathBuf::from("beta.ab1")
            ]
        );
        assert_eq!(read_paths("", "").unwrap(), Vec::<PathBuf>::new());
        assert!(
            read_paths("/definitely/not/a/list.txt", "")
                .unwrap_err()
                .starts_with("File list not found: ")
        );
    }

    #[test]
    fn resolves_default_and_explicit_output_names() {
        let input = Path::new("/tmp/reads/sample.ab1");
        assert_eq!(
            resolve_output_path(input, "", "Ab1View.png"),
            PathBuf::from("/tmp/reads/Ab1View.png")
        );
        assert_eq!(
            resolve_output_path(input, "/tmp/figures/result", "Ab1View.png"),
            PathBuf::from("/tmp/figures/result.png")
        );
        let work = std::env::temp_dir().join(format!("gntools-ab1-out-{}", std::process::id()));
        let _ = fs::create_dir_all(&work);
        assert_eq!(
            resolve_output_path(input, &work.to_string_lossy(), "Ab1View.png"),
            work.join("Ab1View.png")
        );
        let _ = fs::remove_dir_all(&work);
    }
}
