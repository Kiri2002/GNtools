// Python-compatible regular expressions for user-supplied patterns.
//
// The linear-time Rust regex crate is used whenever possible. Patterns that
// need Python-style look-around, backreferences or conditionals fall back to
// fancy-regex, which implements them on top of the same regex syntax. CPython's
// \Z end-of-string anchor is translated to the Rust/fancy \z spelling.

pub(crate) enum PythonRegex {
    Fast(regex::Regex),
    Fancy(fancy_regex::Regex),
}

pub(crate) struct PythonMatch<'t> {
    start: usize,
    end: usize,
    matched: &'t str,
}

impl<'t> PythonMatch<'t> {
    pub(crate) fn start(&self) -> usize {
        self.start
    }

    pub(crate) fn end(&self) -> usize {
        self.end
    }

    pub(crate) fn as_str(&self) -> &'t str {
        self.matched
    }
}

pub(crate) enum PythonCaptures<'t> {
    Fast(regex::Captures<'t>),
    Fancy(fancy_regex::Captures<'t, str>),
}

impl<'t> PythonCaptures<'t> {
    pub(crate) fn len(&self) -> usize {
        match self {
            Self::Fast(captures) => captures.len(),
            Self::Fancy(captures) => captures.len(),
        }
    }

    pub(crate) fn get(&self, index: usize) -> Option<PythonMatch<'t>> {
        match self {
            Self::Fast(captures) => captures.get(index).map(|found| PythonMatch {
                start: found.start(),
                end: found.end(),
                matched: found.as_str(),
            }),
            Self::Fancy(captures) => captures.get(index).map(|found| PythonMatch {
                start: found.start(),
                end: found.end(),
                matched: found.as_str(),
            }),
        }
    }
}

pub(crate) enum PythonCapturesIter<'r, 't> {
    Fast(regex::CaptureMatches<'r, 't>),
    Fancy(fancy_regex::CaptureMatches<'r, 't, str>),
}

impl<'r, 't> Iterator for PythonCapturesIter<'r, 't> {
    type Item = PythonCaptures<'t>;

    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::Fast(captures) => captures.next().map(PythonCaptures::Fast),
            Self::Fancy(captures) => captures.next()?.ok().map(PythonCaptures::Fancy),
        }
    }
}

fn translate_python_pattern(pattern: &str) -> String {
    let mut translated = String::with_capacity(pattern.len());
    let characters: Vec<char> = pattern.chars().collect();
    let mut index = 0usize;
    let mut in_class = false;
    while index < characters.len() {
        let character = characters[index];
        if character == '\\' {
            let Some(&next) = characters.get(index + 1) else {
                translated.push(character);
                break;
            };
            if next == 'Z' && !in_class {
                translated.push_str("\\z");
            } else {
                translated.push(character);
                translated.push(next);
            }
            index += 2;
            continue;
        }
        if character == '[' {
            in_class = true;
        } else if character == ']' && in_class {
            in_class = false;
        }
        translated.push(character);
        index += 1;
    }
    translated
}

impl PythonRegex {
    pub(crate) fn compile(pattern: &str, case_insensitive: bool) -> Result<Self, String> {
        let pattern = translate_python_pattern(pattern);
        let fast = regex::RegexBuilder::new(&pattern)
            .case_insensitive(case_insensitive)
            .build();
        match fast {
            Ok(regex) => Ok(Self::Fast(regex)),
            Err(fast_error) => {
                match fancy_regex::RegexBuilder::new(&pattern)
                    .case_insensitive(case_insensitive)
                    .build()
                {
                    Ok(regex) => Ok(Self::Fancy(regex)),
                    Err(_) => Err(fast_error.to_string()),
                }
            }
        }
    }

    pub(crate) fn is_match(&self, text: &str) -> bool {
        match self {
            Self::Fast(regex) => regex.is_match(text),
            Self::Fancy(regex) => regex.is_match(text).unwrap_or(false),
        }
    }

    pub(crate) fn find_at<'t>(&self, text: &'t str, start: usize) -> Option<PythonMatch<'t>> {
        let (start, end, matched) = match self {
            Self::Fast(regex) => {
                let found = regex.find_at(text, start)?;
                (found.start(), found.end(), found.as_str())
            }
            Self::Fancy(regex) => {
                let found = regex.find_from_pos(text, start).ok().flatten()?;
                (found.start(), found.end(), found.as_str())
            }
        };
        Some(PythonMatch {
            start,
            end,
            matched,
        })
    }

    pub(crate) fn find<'t>(&self, text: &'t str) -> Option<PythonMatch<'t>> {
        self.find_at(text, 0)
    }

    pub(crate) fn captures<'t>(&self, text: &'t str) -> Option<PythonCaptures<'t>> {
        match self {
            Self::Fast(regex) => regex.captures(text).map(PythonCaptures::Fast),
            Self::Fancy(regex) => regex
                .captures(text)
                .ok()
                .flatten()
                .map(PythonCaptures::Fancy),
        }
    }

    pub(crate) fn captures_iter<'r, 't>(&'r self, text: &'t str) -> PythonCapturesIter<'r, 't> {
        match self {
            Self::Fast(regex) => PythonCapturesIter::Fast(regex.captures_iter(text)),
            Self::Fancy(regex) => PythonCapturesIter::Fancy(regex.captures_iter(text)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn supports_python_lookaround_backreferences_and_end_anchor() {
        let lookbehind = PythonRegex::compile(r"(?<=foo)\d+", false).unwrap();
        assert!(lookbehind.captures("foo123").is_some());
        assert!(lookbehind.captures("bar123").is_none());

        let backreference = PythonRegex::compile(r"(\w+)-\1", false).unwrap();
        assert!(backreference.is_match("ab-ab"));
        assert!(!backreference.is_match("ab-cd"));

        let anchored = PythonRegex::compile(r"END\Z", false).unwrap();
        assert!(anchored.is_match("the END"));
        assert!(!anchored.is_match("the ENDx"));
    }

    #[test]
    fn captures_and_iterators_preserve_groups() {
        let regex = PythonRegex::compile(r"(\w+)=(\d+)", false).unwrap();
        let captures = regex.captures("key=42").unwrap();
        assert_eq!(captures.len(), 3);
        assert_eq!(captures.get(1).unwrap().as_str(), "key");
        assert_eq!(captures.get(2).unwrap().as_str(), "42");
        let pairs: Vec<(String, String)> = regex
            .captures_iter("a=1 b=2")
            .map(|captures| {
                (
                    captures.get(1).unwrap().as_str().to_string(),
                    captures.get(2).unwrap().as_str().to_string(),
                )
            })
            .collect();
        assert_eq!(
            pairs,
            vec![
                ("a".to_string(), "1".to_string()),
                ("b".to_string(), "2".to_string())
            ]
        );
    }

    #[test]
    fn invalid_patterns_return_an_error() {
        assert!(PythonRegex::compile("(", false).is_err());
    }
}
