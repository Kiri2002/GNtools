use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use flate2::read::GzDecoder;

const FASTA_LINE_WIDTH: usize = 60;
const FASTA_LINE_BYTES: usize = FASTA_LINE_WIDTH + 1;

#[derive(Debug, Clone)]
pub(crate) struct IndexedSequence {
    pub name: String,
    pub seq: String,
    pub length: usize,
}

pub(crate) fn append_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut value = path.as_os_str().to_os_string();
    value.push(suffix);
    PathBuf::from(value)
}

pub(crate) fn java_trim(text: &str) -> String {
    text.trim_matches(|character: char| character <= ' ')
        .to_string()
}

pub(crate) fn first_token(text: &str) -> String {
    if text.starts_with(|character: char| character.is_ascii_whitespace()) {
        return String::new();
    }
    text.split_ascii_whitespace()
        .next()
        .unwrap_or("")
        .to_string()
}

fn open_fastx_lines(path: &Path) -> Result<Box<dyn BufRead>, String> {
    let file = File::open(path).map_err(|error| error.to_string())?;
    if path.to_string_lossy().ends_with(".gz") {
        Ok(Box::new(BufReader::new(GzDecoder::new(file))))
    } else {
        Ok(Box::new(BufReader::new(file)))
    }
}

fn next_lossy_line(reader: &mut dyn BufRead) -> Result<Option<String>, String> {
    let mut buffer = Vec::new();
    let count = reader
        .read_until(b'\n', &mut buffer)
        .map_err(|error| error.to_string())?;
    if count == 0 {
        return Ok(None);
    }
    if buffer.last() == Some(&b'\n') {
        buffer.pop();
    }
    if buffer.last() == Some(&b'\r') {
        buffer.pop();
    }
    Ok(Some(String::from_utf8_lossy(&buffer).into_owned()))
}

fn write_indexed_record(
    writer: &mut dyn Write,
    header: &str,
    seq: &str,
    offset: &mut u64,
    index: &mut String,
) -> Result<(), String> {
    let header_text = format!(">{header}\n");
    writer
        .write_all(header_text.as_bytes())
        .map_err(|error| error.to_string())?;
    *offset += header_text.len() as u64;
    let length = seq.chars().count();
    index.push_str(&format!(
        "{header}\t{length}\t{}\t{FASTA_LINE_WIDTH}\t{FASTA_LINE_BYTES}\n",
        *offset
    ));
    let characters: Vec<char> = seq.chars().collect();
    for chunk in characters.chunks(FASTA_LINE_WIDTH) {
        let line: String = chunk.iter().collect();
        writer
            .write_all(line.as_bytes())
            .map_err(|error| error.to_string())?;
        writer.write_all(b"\n").map_err(|error| error.to_string())?;
        *offset += line.len() as u64 + 1;
    }
    Ok(())
}

fn format_big_fasta(input: &Path, formatted: &Path) -> Result<(), String> {
    let mut reader = open_fastx_lines(input)?;
    let file = File::create(formatted).map_err(|error| error.to_string())?;
    let mut writer = std::io::BufWriter::new(file);
    let mut index = String::new();
    let mut index_path = formatted.as_os_str().to_os_string();
    index_path.push(".fai");
    let mut offset = 0u64;
    let mut header: Option<String> = None;
    let mut sequence = String::new();

    while let Some(line) = next_lossy_line(reader.as_mut())? {
        if let Some(rest) = line.strip_prefix('>') {
            if let Some(previous) = header.take() {
                write_indexed_record(&mut writer, &previous, &sequence, &mut offset, &mut index)?;
            }
            header = Some(rest.to_string());
            sequence.clear();
        } else if header.is_some() {
            for character in line.chars() {
                if !matches!(character, ' ' | '\t' | '\r' | '\n') {
                    sequence.push(character);
                }
            }
        } else {
            header = Some(line);
            sequence.clear();
        }
    }
    if let Some(previous) = header {
        write_indexed_record(&mut writer, &previous, &sequence, &mut offset, &mut index)?;
    }
    writer.flush().map_err(|error| error.to_string())?;
    fs::write(PathBuf::from(index_path), index).map_err(|error| error.to_string())
}

fn load_index(
    formatted: &Path,
    index_path: &Path,
) -> Result<HashMap<String, IndexedSequence>, String> {
    let text = match fs::read(index_path) {
        Ok(bytes) => String::from_utf8_lossy(&bytes).into_owned(),
        Err(_) => return Ok(HashMap::new()),
    };
    let mut parsed = Vec::new();
    for line in text.lines() {
        if line.is_empty() {
            continue;
        }
        let info: Vec<&str> = line.split('\t').collect();
        if info.len() < 5 {
            continue;
        }
        let name = info[..info.len() - 4].join("\t");
        let length = info[info.len() - 4]
            .trim()
            .parse::<usize>()
            .map_err(|error| error.to_string())?;
        let offset = info[info.len() - 3]
            .trim()
            .parse::<u64>()
            .map_err(|error| error.to_string())?;
        let base_per_line = info[info.len() - 2]
            .trim()
            .parse::<usize>()
            .map_err(|error| error.to_string())?;
        let line_width = info[info.len() - 1]
            .trim()
            .parse::<usize>()
            .map_err(|error| error.to_string())?;
        let key = if info[0].is_empty() {
            String::new()
        } else {
            first_token(info[0])
        };
        parsed.push((key, name, length, offset, base_per_line, line_width));
    }

    let mut file = File::open(formatted).map_err(|error| error.to_string())?;
    let mut entries = HashMap::new();
    for (key, name, length, offset, base_per_line, line_width) in parsed {
        if base_per_line == 0 {
            return Err("invalid FASTA index: zero bases per line".to_string());
        }
        let byte_count = (length / base_per_line) * line_width + (length % base_per_line);
        file.seek(SeekFrom::Start(offset))
            .map_err(|error| error.to_string())?;
        let mut raw = vec![0u8; byte_count];
        let mut read_total = 0usize;
        while read_total < byte_count {
            let read = file
                .read(&mut raw[read_total..])
                .map_err(|error| error.to_string())?;
            if read == 0 {
                break;
            }
            read_total += read;
        }
        raw.truncate(read_total);
        let mut text = String::from_utf8_lossy(&raw).into_owned();
        if text.ends_with('\n') {
            text.pop();
        }
        let sequence: String = text
            .chars()
            .filter(|character| !matches!(character, ' ' | '\t' | '\r' | '\n'))
            .collect();
        entries.insert(
            key,
            IndexedSequence {
                name,
                seq: sequence,
                length,
            },
        );
    }
    Ok(entries)
}

pub(crate) fn prepare_fasta_index(
    path: &Path,
    require_formatted: bool,
) -> Result<HashMap<String, IndexedSequence>, String> {
    let absolute = std::path::absolute(path).map_err(|error| error.to_string())?;
    let formatted = append_suffix(&absolute, ".TBtools.fa");
    let index_path = append_suffix(&formatted, ".fai");
    if !index_path.is_file() || (require_formatted && !formatted.is_file()) {
        format_big_fasta(path, &formatted)?;
    }
    load_index(&formatted, &index_path)
}

pub(crate) fn read_fasta_records(path: &Path) -> Result<Vec<(String, String)>, String> {
    let mut reader = open_fastx_lines(path)?;
    let mut records = Vec::new();
    let mut header: Option<String> = None;
    let mut sequence = String::new();
    while let Some(line) = next_lossy_line(reader.as_mut())? {
        if let Some(rest) = line.strip_prefix('>') {
            if let Some(previous) = header.take() {
                records.push((previous, sequence));
            }
            header = Some(rest.to_string());
            sequence = String::new();
        } else if header.is_some() {
            for character in line.chars() {
                if !matches!(character, ' ' | '\t' | '\r' | '\n') {
                    sequence.push(character);
                }
            }
        } else {
            header = Some(line);
            sequence = String::new();
        }
    }
    if let Some(previous) = header {
        records.push((previous, sequence));
    }
    Ok(records)
}

pub(crate) fn common_nuc_format(sequence: &str) -> String {
    let cleaned: String = sequence
        .chars()
        .filter(|character| !matches!(character, ' ' | '\t' | '\r' | '\n'))
        .collect();
    if cleaned.is_empty() {
        return String::new();
    }
    let characters: Vec<char> = cleaned.chars().collect();
    characters
        .chunks(FASTA_LINE_WIDTH)
        .map(|chunk| chunk.iter().collect::<String>())
        .collect::<Vec<String>>()
        .join("\n")
}
