// Python-compatible decimal integer and float literal parsing for the port.
//
// CPython's int() and float() accept surrounding whitespace, optional signs,
// single underscores between decimal digits, and Unicode decimal digits.
// Rust's standard parsers accept only ASCII digits and reject underscores, so
// the port uses these helpers wherever input fields are validated with the
// Python literal syntax.

use num_bigint::{BigInt, Sign};

const DECIMAL_DIGIT_RANGES: &[(u32, u32)] = &[
    (0x30, 0x39),
    (0x660, 0x669),
    (0x6f0, 0x6f9),
    (0x7c0, 0x7c9),
    (0x966, 0x96f),
    (0x9e6, 0x9ef),
    (0xa66, 0xa6f),
    (0xae6, 0xaef),
    (0xb66, 0xb6f),
    (0xbe6, 0xbef),
    (0xc66, 0xc6f),
    (0xce6, 0xcef),
    (0xd66, 0xd6f),
    (0xde6, 0xdef),
    (0xe50, 0xe59),
    (0xed0, 0xed9),
    (0xf20, 0xf29),
    (0x1040, 0x1049),
    (0x1090, 0x1099),
    (0x17e0, 0x17e9),
    (0x1810, 0x1819),
    (0x1946, 0x194f),
    (0x19d0, 0x19d9),
    (0x1a80, 0x1a89),
    (0x1a90, 0x1a99),
    (0x1b50, 0x1b59),
    (0x1bb0, 0x1bb9),
    (0x1c40, 0x1c49),
    (0x1c50, 0x1c59),
    (0xa620, 0xa629),
    (0xa8d0, 0xa8d9),
    (0xa900, 0xa909),
    (0xa9d0, 0xa9d9),
    (0xa9f0, 0xa9f9),
    (0xaa50, 0xaa59),
    (0xabf0, 0xabf9),
    (0xff10, 0xff19),
    (0x104a0, 0x104a9),
    (0x10d30, 0x10d39),
    (0x10d40, 0x10d49),
    (0x11066, 0x1106f),
    (0x110f0, 0x110f9),
    (0x11136, 0x1113f),
    (0x111d0, 0x111d9),
    (0x112f0, 0x112f9),
    (0x11450, 0x11459),
    (0x114d0, 0x114d9),
    (0x11650, 0x11659),
    (0x116c0, 0x116c9),
    (0x116d0, 0x116d9),
    (0x116da, 0x116e3),
    (0x11730, 0x11739),
    (0x118e0, 0x118e9),
    (0x11950, 0x11959),
    (0x11bf0, 0x11bf9),
    (0x11c50, 0x11c59),
    (0x11d50, 0x11d59),
    (0x11da0, 0x11da9),
    (0x11f50, 0x11f59),
    (0x16130, 0x16139),
    (0x16a60, 0x16a69),
    (0x16ac0, 0x16ac9),
    (0x16b50, 0x16b59),
    (0x16d70, 0x16d79),
    (0x1ccf0, 0x1ccf9),
    (0x1d7ce, 0x1d7d7),
    (0x1d7d8, 0x1d7e1),
    (0x1d7e2, 0x1d7eb),
    (0x1d7ec, 0x1d7f5),
    (0x1d7f6, 0x1d7ff),
    (0x1e140, 0x1e149),
    (0x1e2f0, 0x1e2f9),
    (0x1e4f0, 0x1e4f9),
    (0x1e5f1, 0x1e5fa),
    (0x1e950, 0x1e959),
    (0x1fbf0, 0x1fbf9),
];

fn digit_value(character: char) -> Option<u8> {
    let code = character as u32;
    for &(start, end) in DECIMAL_DIGIT_RANGES {
        if (start..=end).contains(&code) {
            return Some((code - start) as u8);
        }
    }
    None
}

fn ascii_digits(text: &str) -> Option<String> {
    let mut normalized = String::with_capacity(text.len());
    for character in text.chars() {
        if let Some(value) = digit_value(character) {
            normalized.push(char::from(b'0' + value));
        } else {
            normalized.push(character);
        }
    }
    Some(normalized)
}

pub(crate) fn parse_python_int(text: &str) -> Option<i128> {
    let trimmed = text.trim();
    if trimmed.is_empty() {
        return None;
    }
    let mut characters = trimmed.chars().peekable();
    let negative = match characters.peek().copied() {
        Some('-') => {
            characters.next();
            true
        }
        Some('+') => {
            characters.next();
            false
        }
        _ => false,
    };
    let mut magnitude: u128 = 0;
    let mut overflowed = false;
    let mut saw_digit = false;
    let mut previous_was_digit = false;
    while let Some(character) = characters.next() {
        if let Some(value) = digit_value(character) {
            if !overflowed {
                match magnitude
                    .checked_mul(10)
                    .and_then(|next| next.checked_add(value as u128))
                {
                    Some(next) => magnitude = next,
                    None => overflowed = true,
                }
            }
            saw_digit = true;
            previous_was_digit = true;
        } else if character == '_' {
            if !previous_was_digit {
                return None;
            }
            let next = characters.peek().copied()?;
            if digit_value(next).is_none() {
                return None;
            }
            previous_was_digit = false;
        } else {
            return None;
        }
    }
    if !saw_digit || !previous_was_digit {
        return None;
    }
    if negative {
        if overflowed || magnitude > (i128::MAX as u128) {
            Some(i128::MIN)
        } else if magnitude == (i128::MAX as u128) + 1 {
            Some(i128::MIN)
        } else {
            Some(-(magnitude as i128))
        }
    } else {
        if overflowed || magnitude > i128::MAX as u128 {
            Some(i128::MAX)
        } else {
            Some(magnitude as i128)
        }
    }
}

pub(crate) fn parse_python_int_i64(text: &str) -> Option<i64> {
    let value = parse_python_int(text)?;
    Some(i64::try_from(value).unwrap_or(if value < 0 { i64::MIN } else { i64::MAX }))
}

fn parse_python_decimal_digits(text: &str) -> Option<(bool, String)> {
    let trimmed = text.trim();
    if trimmed.is_empty() {
        return None;
    }
    let mut characters = trimmed.chars().peekable();
    let negative = match characters.peek().copied() {
        Some('-') => {
            characters.next();
            true
        }
        Some('+') => {
            characters.next();
            false
        }
        _ => false,
    };
    let mut digits = String::new();
    let mut saw_digit = false;
    let mut previous_was_digit = false;
    while let Some(character) = characters.next() {
        if let Some(value) = digit_value(character) {
            digits.push(char::from(b'0' + value));
            saw_digit = true;
            previous_was_digit = true;
        } else if character == '_' {
            if !previous_was_digit {
                return None;
            }
            let next = characters.peek().copied()?;
            if digit_value(next).is_none() {
                return None;
            }
            previous_was_digit = false;
        } else {
            return None;
        }
    }
    if !saw_digit || !previous_was_digit {
        return None;
    }
    Some((negative, digits))
}

pub(crate) fn parse_python_bigint(text: &str) -> Option<BigInt> {
    let (negative, digits) = parse_python_decimal_digits(text)?;
    let value = BigInt::parse_bytes(digits.as_bytes(), 10)?;
    if negative && value.sign() != Sign::NoSign {
        Some(-value)
    } else {
        Some(value)
    }
}

pub(crate) fn bigint_is_positive(value: &BigInt) -> bool {
    value.sign() == Sign::Plus
}

pub(crate) fn bigint_is_negative(value: &BigInt) -> bool {
    value.sign() == Sign::Minus
}

pub(crate) fn bigint_is_zero(value: &BigInt) -> bool {
    value.sign() == Sign::NoSign
}

pub(crate) fn bigint_to_usize_saturating(value: &BigInt) -> usize {
    usize::try_from(value).unwrap_or(usize::MAX)
}

/// Parse a non-empty run of Python decimal digits (the `\d+`/`isdigit` case,
/// without signs or underscores).
pub(crate) fn parse_python_digits(text: &str) -> Option<i128> {
    if text.is_empty()
        || !text
            .chars()
            .all(|character| digit_value(character).is_some())
    {
        return None;
    }
    parse_python_int(text)
}

/// Validate a non-empty run of Unicode decimal digits and canonicalize it the
/// way `str(int(digits))` would, without limiting the number of digits.
pub(crate) fn normalize_python_digits(text: &str) -> Option<String> {
    if text.is_empty() {
        return None;
    }
    let mut normalized = String::with_capacity(text.len());
    for character in text.chars() {
        let value = digit_value(character)?;
        normalized.push(char::from(b'0' + value));
    }
    let trimmed = normalized.trim_start_matches('0');
    if trimmed.is_empty() {
        Some("0".to_string())
    } else {
        Some(trimmed.to_string())
    }
}

pub(crate) fn parse_python_float(text: &str) -> Option<f64> {
    let trimmed = text.trim();
    if trimmed.is_empty() {
        return None;
    }
    let characters: Vec<char> = trimmed.chars().collect();
    for (index, character) in characters.iter().enumerate() {
        if *character != '_' {
            continue;
        }
        let previous = index
            .checked_sub(1)
            .and_then(|position| characters.get(position))
            .copied();
        let next = characters.get(index + 1).copied();
        if previous.and_then(digit_value).is_none() || next.and_then(digit_value).is_none() {
            return None;
        }
    }
    let without_underscores: String = characters
        .into_iter()
        .filter(|character| *character != '_')
        .collect();
    let normalized = ascii_digits(&without_underscores)?;
    normalized.parse::<f64>().ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ints_match_python_underscore_and_unicode_rules() {
        assert_eq!(parse_python_int("10000"), Some(10000));
        assert_eq!(parse_python_int("1_000"), Some(1000));
        assert_eq!(parse_python_int("+5"), Some(5));
        assert_eq!(parse_python_int("-1"), Some(-1));
        assert_eq!(parse_python_int(" 12 "), Some(12));
        assert_eq!(parse_python_int("١٢"), Some(12));
        assert_eq!(parse_python_int("１２"), Some(12));
        assert_eq!(parse_python_int("1__0"), None);
        assert_eq!(parse_python_int("_10"), None);
        assert_eq!(parse_python_int("10_"), None);
        assert_eq!(parse_python_int("+_5"), None);
        assert_eq!(parse_python_int("x"), None);
        assert_eq!(parse_python_int(""), None);
        assert_eq!(
            parse_python_int("340282366920938463463374607431768211456"),
            Some(i128::MAX)
        );
        assert_eq!(
            parse_python_int("-340282366920938463463374607431768211456"),
            Some(i128::MIN)
        );
        assert_eq!(
            parse_python_int_i64("999999999999999999999999999999999999999999"),
            Some(i64::MAX)
        );
        assert_eq!(
            parse_python_int_i64("-999999999999999999999999999999999999999999"),
            Some(i64::MIN)
        );
        assert_eq!(
            parse_python_int("99999999999999999999999999999999999999999x"),
            None
        );
        assert_eq!(parse_python_digits("١٢"), Some(12));
        assert_eq!(parse_python_digits("+١٢"), None);
        assert_eq!(
            normalize_python_digits("000001234567890123456789012345678901234567890"),
            Some("1234567890123456789012345678901234567890".to_string())
        );
        assert_eq!(normalize_python_digits("١٢"), Some("12".to_string()));
        assert_eq!(normalize_python_digits("000"), Some("0".to_string()));
        assert_eq!(normalize_python_digits("+12"), None);
        assert_eq!(
            parse_python_bigint("1234567890123456789012345678901234567890")
                .unwrap()
                .to_string(),
            "1234567890123456789012345678901234567890"
        );
        assert_eq!(
            parse_python_bigint("-١٢_٣٤٥٦٧٨٩٠١٢٣٤٥٦٧٨٩٠١٢٣٤٥٦٧٨٩٠")
                .unwrap()
                .to_string(),
            "-123456789012345678901234567890"
        );
        assert_eq!(parse_python_bigint("1__2"), None);
        assert_eq!(parse_python_bigint("1_x"), None);
    }

    #[test]
    fn floats_match_python_underscore_and_unicode_rules() {
        assert_eq!(parse_python_float("1_000.5"), Some(1000.5));
        assert_eq!(parse_python_float("1_0.5e1_0"), Some(10.5e10));
        assert_eq!(parse_python_float("١٢.٥"), Some(12.5));
        assert_eq!(parse_python_float("1_.0"), None);
        assert_eq!(parse_python_float("1._0"), None);
        assert_eq!(parse_python_float("1__0.0"), None);
        assert_eq!(parse_python_float("_1.0"), None);
        assert_eq!(parse_python_float("1.0_"), None);
        assert_eq!(parse_python_float("1e_2"), None);
        assert_eq!(parse_python_float("x"), None);
    }
}
