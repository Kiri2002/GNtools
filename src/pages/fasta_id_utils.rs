use std::path::Path;

use super::id_simplify::parse_fasta_headers;
use super::sequence_manipulate::{decode_utf8_ignore, split_universal_lines};
use super::table_cast::py_splitlines;

pub(crate) fn parse_fasta_text(text: &str) -> Vec<(String, String)> {
    parse_fasta_headers(py_splitlines(text))
}

pub(crate) fn read_fasta_file(path: &Path) -> Result<Vec<(String, String)>, String> {
    let bytes = std::fs::read(path).map_err(|error| error.to_string())?;
    let text = decode_utf8_ignore(&bytes);
    Ok(parse_fasta_headers(split_universal_lines(&text)))
}

pub(crate) fn split_header(header: &str) -> (String, String) {
    super::id_prefix::split_header(header)
}

pub(crate) fn format_fasta_record(header: &str, sequence: &str) -> String {
    super::fasta_subseq::format_fasta_record(header, sequence, 60)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_text_like_python_iter_fasta_headers() {
        assert_eq!(
            parse_fasta_text("AC GT\nTT\n"),
            vec![("Query".to_string(), "ACGTTT".to_string())]
        );
        assert_eq!(
            parse_fasta_text(">seq1 desc\nAC GT\n\n>seq2\nTT\n"),
            vec![
                ("seq1 desc".to_string(), "ACGT".to_string()),
                ("seq2".to_string(), "TT".to_string())
            ]
        );
        assert!(parse_fasta_text(" \n\t\n").is_empty());
    }

    #[test]
    fn splits_headers_and_formats_records() {
        assert_eq!(
            split_header("id description"),
            ("id".to_string(), " description".to_string())
        );
        assert_eq!(split_header("id"), ("id".to_string(), String::new()));
        assert_eq!(split_header(""), ("Unnamed".to_string(), String::new()));
        assert_eq!(
            format_fasta_record("id desc", &"A".repeat(61)),
            format!(">id desc\n{}\nA\n", "A".repeat(60))
        );
        assert_eq!(format_fasta_record("id", ""), ">id\n");
    }
}
