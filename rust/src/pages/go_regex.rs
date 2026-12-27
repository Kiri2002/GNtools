// Translation of Go/RE2 regexp syntax used by seqkit to the Rust regex crate.
//
// The two engines agree on most syntax. The differences that matter for the
// Fasta Extract contain mode are Go's ASCII Perl character classes and its
// \Q...\E literal quoting.

pub(crate) fn translate(pattern: &str) -> String {
    let characters: Vec<char> = pattern.chars().collect();
    let mut output = String::with_capacity(pattern.len());
    let mut index = 0usize;
    let mut in_class = false;
    while index < characters.len() {
        let character = characters[index];
        if character == '\\' {
            let Some(&next) = characters.get(index + 1) else {
                output.push(character);
                break;
            };
            if next == 'Q' {
                let mut literal = String::new();
                let mut cursor = index + 2;
                let mut closed = false;
                while cursor < characters.len() {
                    if characters[cursor] == '\\' && characters.get(cursor + 1) == Some(&'E') {
                        cursor += 2;
                        closed = true;
                        break;
                    }
                    literal.push(characters[cursor]);
                    cursor += 1;
                }
                output.push_str(&regex::escape(&literal));
                index = if closed { cursor } else { characters.len() };
                continue;
            }
            let replacement = match next {
                'd' if in_class => Some("0-9"),
                'w' if in_class => Some("A-Za-z0-9_"),
                's' if in_class => Some("\\t\\n\\f\\r "),
                'd' => Some("[0-9]"),
                'D' => Some("[^0-9]"),
                'w' => Some("[A-Za-z0-9_]"),
                'W' => Some("[^A-Za-z0-9_]"),
                's' => Some("[\\t\\n\\f\\r ]"),
                'S' => Some("[^\\t\\n\\f\\r ]"),
                'b' if !in_class => Some("(?-u:\\b)"),
                'B' if !in_class => Some("(?-u:\\B)"),
                _ => None,
            };
            if let Some(replacement) = replacement {
                output.push_str(replacement);
            } else {
                output.push(character);
                output.push(next);
            }
            index += 2;
            continue;
        }
        if character == '[' {
            in_class = true;
        } else if character == ']' && in_class {
            in_class = false;
        }
        output.push(character);
        index += 1;
    }
    output
}

#[cfg(test)]
mod tests {
    use regex::Regex;

    use super::*;

    #[test]
    fn translates_ascii_perl_classes_and_quoted_literals() {
        let digit = Regex::new(&translate(r"\d+")).unwrap();
        assert!(digit.is_match("123"));
        assert!(!digit.is_match("١٢"));

        let literal = Regex::new(&translate(r"\QGene.1\E")).unwrap();
        assert!(literal.is_match("Gene.1"));
        assert!(!literal.is_match("GeneX1"));

        let weird = Regex::new(&translate(r"[\d\w]+")).unwrap();
        assert!(weird.is_match("abc123"));
        assert!(!weird.is_match("é"));
    }
}
