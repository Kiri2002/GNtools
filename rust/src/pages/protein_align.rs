use bio::alignment::AlignmentOperation::{Del, Ins, Match, Subst, Xclip, Yclip};
use bio::alignment::pairwise::Aligner;

use super::tau_calc::java_double_to_string;

const BLOSUM62_ALPHABET: &str = "ARNDCQEGHILKMFPSTWYVBZX*.";

const BLOSUM62: [[i32; 25]; 25] = [
    [
        4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0, -2, -1, 0, -4, -4,
    ],
    [
        -1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3, -1, 0, -1, -4, -4,
    ],
    [
        -2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3, 3, 0, -1, -4, -4,
    ],
    [
        -2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3, 4, 1, -1, -4, -4,
    ],
    [
        0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -3, -3, -2,
        -4, -4,
    ],
    [
        -1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2, 0, 3, -1, -4, -4,
    ],
    [
        -1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2, 1, 4, -1, -4, -4,
    ],
    [
        0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3, -1, -2, -1, -4,
        -4,
    ],
    [
        -2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3, 0, 0, -1, -4, -4,
    ],
    [
        -1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3, -3, -3, -1, -4,
        -4,
    ],
    [
        -1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1, -4, -3, -1, -4,
        -4,
    ],
    [
        -1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2, 0, 1, -1, -4, -4,
    ],
    [
        -1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1, -3, -1, -1, -4,
        -4,
    ],
    [
        -2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1, -3, -3, -1, -4,
        -4,
    ],
    [
        -1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2, -2, -1, -2,
        -4, -4,
    ],
    [
        1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2, 0, 0, 0, -4, -4,
    ],
    [
        0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0, -1, -1, 0, -4,
        -4,
    ],
    [
        -3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3, -4, -3, -2,
        -4, -4,
    ],
    [
        -2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1, -3, -2, -1, -4,
        -4,
    ],
    [
        0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4, -3, -2, -1, -4,
        -4,
    ],
    [
        -2, -1, 3, 4, -3, 0, 1, -1, 0, -3, -4, 0, -3, -3, -2, 0, -1, -4, -3, -3, 4, 1, -1, -4, -4,
    ],
    [
        -1, 0, 0, 1, -3, 3, 4, -2, 0, -3, -3, 1, -1, -3, -1, 0, -1, -3, -2, -2, 1, 4, -1, -4, -4,
    ],
    [
        0, -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2, 0, 0, -2, -1, -1, -1, -1, -1,
        -4, -4,
    ],
    [
        -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4,
        1, 1,
    ],
    [
        -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4,
        1, 1,
    ],
];

const GAP_OPEN: f32 = 10.0;
const GAP_EXTENSION: f32 = 0.5;
/// BLOSUM62 scores are integral; scale by two so the 0.5 gap extension stays exact.
const SCORE_SCALE: i32 = 2;

fn match_score(left: char, right: char) -> i32 {
    let left_index = BLOSUM62_ALPHABET
        .chars()
        .position(|character| character == left);
    let right_index = BLOSUM62_ALPHABET
        .chars()
        .position(|character| character == right);
    match (left_index, right_index) {
        (Some(row), Some(column)) => BLOSUM62[row][column],
        _ => 1,
    }
}

fn align_sequences(x_seq: &str, y_seq: &str) -> Result<f32, String> {
    if x_seq.is_empty() || y_seq.is_empty() {
        return Err("Cannot align an empty sequence".to_string());
    }
    let x_original: Vec<char> = x_seq.chars().collect();
    let y_original: Vec<char> = y_seq.chars().collect();
    let x_aligned: Vec<u8> = x_original
        .iter()
        .map(|character| {
            if character.is_ascii() {
                character.to_ascii_uppercase() as u8
            } else {
                b'X'
            }
        })
        .collect();
    let y_aligned: Vec<u8> = y_original
        .iter()
        .map(|character| {
            if character.is_ascii() {
                character.to_ascii_uppercase() as u8
            } else {
                b'X'
            }
        })
        .collect();

    // Standard global Needleman-Wunsch using bio's affine-gap engine.
    let mut aligner = Aligner::with_capacity(
        x_aligned.len(),
        y_aligned.len(),
        -((GAP_OPEN * SCORE_SCALE as f32) as i32),
        -((GAP_EXTENSION * SCORE_SCALE as f32) as i32),
        |left: u8, right: u8| SCORE_SCALE * match_score(left as char, right as char),
    );
    let alignment = aligner.global(&x_aligned, &y_aligned);

    let mut x_index = 0usize;
    let mut y_index = 0usize;
    let mut similarity_count = 0usize;
    let mut align_len = 0usize;
    for operation in alignment.operations {
        match operation {
            Match | Subst => {
                let x_char = x_original[x_index];
                let y_char = y_original[y_index];
                if x_char == y_char
                    || (x_char != '-' && y_char != '-' && match_score(x_char, y_char) > 0)
                {
                    similarity_count += 1;
                }
                align_len += 1;
                x_index += 1;
                y_index += 1;
            }
            Ins => {
                align_len += 1;
                x_index += 1;
            }
            Del => {
                align_len += 1;
                y_index += 1;
            }
            Xclip(length) => {
                align_len += length;
                x_index += length;
            }
            Yclip(length) => {
                align_len += length;
                y_index += length;
            }
        }
    }
    debug_assert_eq!((x_index, y_index), (x_original.len(), y_original.len()));
    Ok(similarity_count as f32 / align_len as f32)
}

pub(crate) fn similarity(x_seq: &str, y_seq: &str) -> Result<f32, String> {
    align_sequences(x_seq, y_seq)
}

fn expand_scientific(text: &str) -> String {
    let Some(index) = text.find(['E', 'e']) else {
        return text.to_string();
    };
    let mantissa = &text[..index];
    let exponent = text[index + 1..].parse::<i32>().unwrap_or(0);
    let negative = mantissa.starts_with('-');
    let mantissa = mantissa.trim_start_matches(['+', '-']);
    let mut digits = String::new();
    let mut decimal_position = None;
    for character in mantissa.chars() {
        if character == '.' {
            decimal_position = Some(digits.len() as i32);
        } else {
            digits.push(character);
        }
    }
    let decimal_position = decimal_position.unwrap_or(digits.len() as i32);
    let position = decimal_position + exponent;
    let mut output = String::new();
    if negative {
        output.push('-');
    }
    if position <= 0 {
        output.push_str("0.");
        for _ in 0..-position {
            output.push('0');
        }
        output.push_str(&digits);
    } else if position as usize >= digits.len() {
        output.push_str(&digits);
        for _ in 0..(position as usize - digits.len()) {
            output.push('0');
        }
    } else {
        let position = position as usize;
        output.push_str(&digits[..position]);
        output.push('.');
        output.push_str(&digits[position..]);
    }
    output
}

pub(crate) fn format_percent(value: f64) -> String {
    let text = java_double_to_string(value);
    if matches!(text.as_str(), "NaN" | "Infinity" | "-Infinity") {
        return text;
    }
    let expanded = expand_scientific(&text);
    let negative = expanded.starts_with('-');
    let unsigned = expanded.trim_start_matches(['+', '-']);
    let (integer_part, fraction_part) = match unsigned.find('.') {
        Some(index) => (&unsigned[..index], &unsigned[index + 1..]),
        None => (unsigned, ""),
    };
    let mut rounded_fraction: Vec<char> = fraction_part.chars().take(2).collect();
    while rounded_fraction.len() < 2 {
        rounded_fraction.push('0');
    }
    let round_up = fraction_part
        .chars()
        .nth(2)
        .is_some_and(|digit| digit >= '5');
    let mut combined: Vec<char> = integer_part.chars().collect();
    combined.extend(rounded_fraction);
    if round_up {
        let mut index = combined.len();
        let mut carry = true;
        while index > 0 && carry {
            index -= 1;
            if combined[index] == '9' {
                combined[index] = '0';
            } else if combined[index].is_ascii_digit() {
                combined[index] = ((combined[index] as u8) + 1) as char;
                carry = false;
            } else {
                carry = false;
            }
        }
        if carry {
            combined.insert(0, '1');
        }
    }
    while combined.len() > 2 && combined[0] == '0' {
        combined.remove(0);
    }
    let split = combined.len().saturating_sub(2);
    let integer: String = combined[..split].iter().collect();
    let fraction: String = combined[split..].iter().collect();
    let integer = if integer.is_empty() {
        "0".to_string()
    } else {
        integer
    };
    format!(
        "{}{}.{}",
        if negative { "-" } else { "" },
        integer,
        fraction
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn similarity_uses_standard_global_alignment() {
        let a = "MKTAYIAKQRQISFVKSHFSRQDILDLWIYHTQGYFP";
        let b = "MKTAYIAKQRQISFVKSHFSRQDILDLWIYHTQGYAA";
        let c = "MKTAYIAKQRQISFVKSHFSAQDILDLWIYHTQGYFP";
        for (left, right, expected) in [
            (a, a, 1.0f32),
            (a, b, 35.0f32 / 37.0f32),
            (a, c, 36.0f32 / 37.0f32),
            (b, c, 34.0f32 / 37.0f32),
        ] {
            let value = similarity(left, right).unwrap();
            assert_eq!(value.to_bits(), expected.to_bits());
        }
        assert_eq!(
            similarity("", "A").unwrap_err(),
            "Cannot align an empty sequence"
        );
        assert_eq!(similarity("JOU", "JOU").unwrap(), 1.0);
        assert_eq!(similarity("αβ", "αβ").unwrap(), 1.0);
        assert_eq!(
            similarity(a, b).unwrap().to_bits(),
            similarity(b, a).unwrap().to_bits()
        );
    }

    #[test]
    fn percent_formatting_matches_python() {
        for (value, expected) in [
            (0.0, "0.00"),
            (0.004, "0.00"),
            (0.005, "0.01"),
            (94.5945945945946, "94.59"),
            (97.29729729729729, "97.30"),
            (94.595, "94.60"),
            (99.995, "100.00"),
            (100.0, "100.00"),
            (-0.0, "-0.00"),
            (-94.595, "-94.60"),
        ] {
            assert_eq!(format_percent(value), expected, "value {value}");
        }
    }
}
