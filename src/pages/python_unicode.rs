// Python-compatible Unicode character predicates and case mapping.
//
// Python's `str.isalpha`, `isalnum`, `isprintable` and `isspace` use different
// Unicode properties than Rust's convenient `char` helpers. These wrappers
// keep diagnostics, sequence-type detection and case conversion aligned with
// CPython.

use unicode_general_category::{GeneralCategory, get_general_category};

pub(crate) fn is_alpha(character: char) -> bool {
    matches!(
        get_general_category(character),
        GeneralCategory::UppercaseLetter
            | GeneralCategory::LowercaseLetter
            | GeneralCategory::TitlecaseLetter
            | GeneralCategory::ModifierLetter
            | GeneralCategory::OtherLetter
    )
}

pub(crate) fn is_alnum(character: char) -> bool {
    is_alpha(character)
        || matches!(
            get_general_category(character),
            GeneralCategory::DecimalNumber
                | GeneralCategory::LetterNumber
                | GeneralCategory::OtherNumber
        )
}

pub(crate) fn is_printable(character: char) -> bool {
    character == ' '
        || !matches!(
            get_general_category(character),
            GeneralCategory::Control
                | GeneralCategory::Format
                | GeneralCategory::Surrogate
                | GeneralCategory::PrivateUse
                | GeneralCategory::Unassigned
                | GeneralCategory::LineSeparator
                | GeneralCategory::ParagraphSeparator
                | GeneralCategory::SpaceSeparator
        )
}

fn is_cased(character: char) -> bool {
    character.is_lowercase()
        || character.is_uppercase()
        || get_general_category(character) == GeneralCategory::TitlecaseLetter
}

fn is_case_ignorable(character: char) -> bool {
    matches!(
        get_general_category(character),
        GeneralCategory::NonspacingMark
            | GeneralCategory::EnclosingMark
            | GeneralCategory::Format
            | GeneralCategory::ModifierLetter
            | GeneralCategory::ModifierSymbol
    ) || matches!(
        character,
        '\'' | '.'
            | ':'
            | '\u{b7}'
            | '\u{387}'
            | '\u{55f}'
            | '\u{5f4}'
            | '\u{2018}'
            | '\u{2019}'
            | '\u{2024}'
            | '\u{2027}'
            | '\u{fe13}'
            | '\u{fe52}'
            | '\u{fe55}'
            | '\u{ff07}'
            | '\u{ff0e}'
            | '\u{ff1a}'
    )
}

/// Implements Python's `str.lower()` for Greek final sigma.
pub(crate) fn python_lower(text: &str) -> String {
    let characters: Vec<char> = text.chars().collect();
    let mut lowered = String::with_capacity(text.len());
    for (index, character) in characters.iter().copied().enumerate() {
        if character == '\u{3a3}' {
            let cased_before = characters[..index]
                .iter()
                .rev()
                .copied()
                .find(|current| !is_case_ignorable(*current))
                .is_some_and(is_cased);
            let cased_after = characters[index + 1..]
                .iter()
                .copied()
                .find(|current| !is_case_ignorable(*current))
                .is_some_and(is_cased);
            if cased_before && !cased_after {
                lowered.push('\u{3c2}');
            } else {
                lowered.push('\u{3c3}');
            }
        } else {
            lowered.extend(character.to_lowercase());
        }
    }
    lowered
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn predicates_match_cpython_properties() {
        assert!(is_alpha('A'));
        assert!(is_alpha('α'));
        assert!(is_alpha('中'));
        assert!(!is_alpha('\u{216b}'));
        assert!(!is_alpha('\u{345}'));
        assert!(is_alnum('\u{216b}'));
        assert!(is_alnum('\u{b2}'));
        assert!(!is_alnum('\u{345}'));

        assert!(is_printable(' '));
        assert!(is_printable('é'));
        assert!(!is_printable('\u{a0}'));
        assert!(!is_printable('\u{200b}'));
        assert!(!is_printable('\u{2028}'));
        assert!(!is_printable('\u{7f}'));
        assert!(!is_printable('\u{378}'));
    }

    #[test]
    fn lowercase_handles_greek_final_sigma_like_python() {
        assert_eq!(python_lower("ΟΣ"), "ος");
        assert_eq!(python_lower("ΟΣΑ"), "οσα");
        assert_eq!(python_lower("Σ"), "σ");
        assert_eq!(python_lower("ΑΣ."), "ας.");
        assert_eq!(python_lower("ΑΣ'Α"), "ασ'α");
        assert_eq!(python_lower("ABC"), "abc");
    }
}
