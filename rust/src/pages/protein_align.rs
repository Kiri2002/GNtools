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

fn score(left: char, right: char) -> f32 {
    match_score(left, right) as f32
}

fn align_sequences(x_seq: &str, y_seq: &str) -> Result<f32, String> {
    let x_original: Vec<char> = x_seq.chars().collect();
    let y_original: Vec<char> = y_seq.chars().collect();
    let x_aligned: Vec<char> = x_seq.chars().flat_map(char::to_uppercase).collect();
    let y_aligned: Vec<char> = y_seq.chars().flat_map(char::to_uppercase).collect();
    let x_len = x_aligned.len();
    let y_len = y_aligned.len();
    if x_len == 0 || y_len == 0 {
        return Err("Cannot align an empty sequence".to_string());
    }

    let mut match_run = vec![vec![0.0f32; y_len]; x_len];
    let mut y_gap_run = vec![vec![0.0f32; y_len]; x_len];
    let mut x_gap_run = vec![vec![0.0f32; y_len]; x_len];
    match_run[0][0] = score(x_aligned[0], y_aligned[0]);
    y_gap_run[0][0] = -GAP_OPEN;
    x_gap_run[0][0] = -GAP_OPEN;

    for x_pos in 1..x_len {
        match_run[x_pos][0] = score(x_aligned[x_pos], y_aligned[0]);
        let x_open_gap = match_run[x_pos - 1][0] - GAP_OPEN;
        let x_extend_gap = x_gap_run[x_pos - 1][0] - GAP_EXTENSION;
        x_gap_run[x_pos][0] = if x_open_gap > x_extend_gap {
            x_open_gap
        } else {
            x_extend_gap
        };
        y_gap_run[x_pos][0] = -GAP_OPEN;
    }
    y_gap_run[x_len - 1][0] = 0.0;

    for y_pos in 1..y_len {
        match_run[0][y_pos] = score(x_aligned[0], y_aligned[y_pos]);
        let y_open_gap = match_run[0][y_pos - 1] - GAP_OPEN;
        let y_extend_gap = y_gap_run[0][y_pos - 1] - GAP_EXTENSION;
        y_gap_run[0][y_pos] = if y_open_gap > y_extend_gap {
            y_open_gap
        } else {
            y_extend_gap
        };
        x_gap_run[0][y_pos] = -GAP_OPEN;
    }
    x_gap_run[0][y_len - 1] = 0.0;

    for y_pos in 1..y_len {
        for x_pos in 1..x_len {
            let cur_match_score = score(x_aligned[x_pos], y_aligned[y_pos]);
            let pre_match_score = match_run[x_pos - 1][y_pos - 1];
            let pre_x_gap_score = x_gap_run[x_pos - 1][y_pos - 1];
            let pre_y_gap_score = y_gap_run[x_pos - 1][y_pos - 1];
            if pre_match_score > pre_x_gap_score && pre_match_score > pre_y_gap_score {
                match_run[x_pos][y_pos] = cur_match_score + pre_match_score;
            } else if pre_x_gap_score > pre_y_gap_score {
                match_run[x_pos][y_pos] = cur_match_score + pre_x_gap_score;
            } else {
                match_run[x_pos][y_pos] = cur_match_score + pre_y_gap_score;
            }

            let (cur_y_open_gap, cur_y_extension_gap) = if y_pos == y_len - 1 {
                (
                    match_run[x_pos - 1][y_pos],
                    x_gap_run[x_pos - 1][y_pos] - GAP_EXTENSION,
                )
            } else {
                let mut open = match_run[x_pos - 1][y_pos];
                if match_run[x_pos - 1][y_pos] < y_gap_run[x_pos - 1][y_pos] {
                    open = y_gap_run[x_pos - 1][y_pos];
                }
                (open - GAP_OPEN, x_gap_run[x_pos - 1][y_pos] - GAP_EXTENSION)
            };
            x_gap_run[x_pos][y_pos] = if cur_y_open_gap > cur_y_extension_gap {
                cur_y_open_gap
            } else {
                cur_y_extension_gap
            };

            let (cur_x_open_gap, cur_x_extension_gap) = if x_pos == x_len - 1 {
                (
                    match_run[x_pos][y_pos - 1],
                    y_gap_run[x_pos][y_pos - 1] - GAP_EXTENSION,
                )
            } else {
                let open = if match_run[x_pos][y_pos - 1] > x_gap_run[x_pos][y_pos - 1] {
                    match_run[x_pos][y_pos - 1]
                } else {
                    x_gap_run[x_pos][y_pos - 1]
                };
                (open - GAP_OPEN, y_gap_run[x_pos][y_pos - 1] - GAP_EXTENSION)
            };
            y_gap_run[x_pos][y_pos] = if cur_x_open_gap > cur_x_extension_gap {
                cur_x_open_gap
            } else {
                cur_x_extension_gap
            };
        }
    }

    const UP: u8 = 1;
    const LEFT: u8 = 2;
    const LEFT_UP: u8 = 3;
    let mut direct = vec![vec![0u8; y_len]; x_len];
    let mut previous_direction = 0u8;
    let mut x_pos = x_len as isize - 1;
    let mut y_pos = y_len as isize - 1;
    while x_pos >= 0 && y_pos >= 0 {
        let x = x_pos as usize;
        let y = y_pos as usize;
        let cur_match_score = match_run[x][y];
        let cur_y_gap_score = y_gap_run[x][y];
        let cur_x_gap_score = x_gap_run[x][y];
        if previous_direction == UP
            && x_pos + 1 < x_len as isize
            && (if y_pos == 0 { 0.0 } else { GAP_EXTENSION })
                == x_gap_run[x][y] - x_gap_run[x + 1][y]
        {
            direct[x][y] = UP;
            previous_direction = UP;
            x_pos -= 1;
            continue;
        }
        if previous_direction == LEFT
            && y_pos + 1 < y_len as isize
            && (if x_pos == 0 { 0.0 } else { GAP_EXTENSION })
                == y_gap_run[x][y] - y_gap_run[x][y + 1]
        {
            direct[x][y] = LEFT;
            previous_direction = LEFT;
            y_pos -= 1;
            continue;
        }
        if cur_match_score >= cur_y_gap_score && cur_match_score >= cur_x_gap_score {
            direct[x][y] = LEFT_UP;
            previous_direction = LEFT_UP;
            x_pos -= 1;
            y_pos -= 1;
            continue;
        }
        if cur_y_gap_score > cur_x_gap_score {
            direct[x][y] = LEFT;
            previous_direction = LEFT;
            y_pos -= 1;
            continue;
        }
        direct[x][y] = UP;
        previous_direction = UP;
        x_pos -= 1;
    }
    while x_pos >= 0 {
        direct[x_pos as usize][0] = UP;
        x_pos -= 1;
    }
    while y_pos >= 0 {
        direct[0][y_pos as usize] = LEFT;
        y_pos -= 1;
    }

    let mut x_alignment = Vec::new();
    let mut y_alignment = Vec::new();
    let mut x_pos = x_len as isize - 1;
    let mut y_pos = y_len as isize - 1;
    while x_pos >= 0 && y_pos >= 0 {
        let direction = direct[x_pos as usize][y_pos as usize];
        if direction == LEFT_UP {
            x_alignment.push(x_original[x_pos as usize]);
            y_alignment.push(y_original[y_pos as usize]);
            x_pos -= 1;
            y_pos -= 1;
        } else if direction == UP {
            x_alignment.push(x_original[x_pos as usize]);
            y_alignment.push('-');
            x_pos -= 1;
        } else {
            x_alignment.push('-');
            y_alignment.push(y_original[y_pos as usize]);
            y_pos -= 1;
        }
    }
    while x_pos >= 0 {
        x_alignment.push(x_original[x_pos as usize]);
        y_alignment.push('-');
        x_pos -= 1;
    }
    while y_pos >= 0 {
        x_alignment.push('-');
        y_alignment.push(y_original[y_pos as usize]);
        y_pos -= 1;
    }
    x_alignment.reverse();
    y_alignment.reverse();

    let mut similarity_count = 0usize;
    for (x_char, y_char) in x_alignment.iter().zip(y_alignment.iter()) {
        if x_char == y_char
            || (*x_char != '-' && *y_char != '-' && match_score(*x_char, *y_char) > 0)
        {
            similarity_count += 1;
        }
    }
    let align_len = x_alignment.len();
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
    fn needleman_wunsch_similarity_matches_python() {
        let a = "MKTAYIAKQRQISFVKSHFSRQDILDLWIYHTQGYFP";
        let b = "MKTAYIAKQRQISFVKSHFSRQDILDLWIYHTQGYAA";
        let c = "MKTAYIAKQRQISFVKSHFSAQDILDLWIYHTQGYFP";
        for (left, right, expected) in [
            (a, a, 1.0f32),
            (a, b, 0.9459459185600281f32),
            (a, c, 0.9729729890823364f32),
            (b, c, 0.9189189076423645f32),
        ] {
            let value = similarity(left, right).unwrap();
            assert_eq!(value.to_bits(), expected.to_bits());
        }
        assert_eq!(
            similarity("", "A").unwrap_err(),
            "Cannot align an empty sequence"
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
