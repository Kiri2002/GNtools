// Python-compatible filename stem helpers.
//
// The Python app derives default output names with
// `os.path.splitext(os.path.basename(path))[0]`. Rust's `Path::file_stem`
// differs for names that begin or end with dots (for example `..foo`, `...`
// and `foo.`), so the pages use this small helper to keep the generated names
// identical.

use std::path::Path;

fn last_separator(text: &str, windows: bool) -> Option<usize> {
    text.char_indices().rev().find_map(|(index, character)| {
        if character == '/' || (windows && character == '\\') {
            Some(index)
        } else {
            None
        }
    })
}

fn windows_drive_prefix_len(text: &str) -> usize {
    let bytes = text.as_bytes();
    if bytes.len() >= 2 && bytes[0].is_ascii_alphabetic() && bytes[1] == b':' {
        2
    } else {
        0
    }
}

pub(crate) fn python_basename_with(path: &str, windows: bool) -> &str {
    if let Some(index) = last_separator(path, windows) {
        return &path[index + 1..];
    }
    if windows {
        return &path[windows_drive_prefix_len(path)..];
    }
    path
}

pub(crate) fn python_basename(path: &str) -> &str {
    python_basename_with(path, cfg!(windows))
}

pub(crate) fn python_dirname_with(path: &str, windows: bool) -> String {
    if let Some(index) = last_separator(path, windows) {
        if index == 0 {
            return path[..1].to_string();
        }
        let directory = &path[..index];
        if windows
            && directory.len() == 2
            && directory.as_bytes()[0].is_ascii_alphabetic()
            && directory.as_bytes()[1] == b':'
        {
            return format!("{directory}{}", &path[index..index + 1]);
        }
        return directory.to_string();
    }
    if windows {
        let prefix = windows_drive_prefix_len(path);
        if prefix > 0 {
            return path[..prefix].to_string();
        }
    }
    String::new()
}

pub(crate) fn python_dirname(path: &str) -> String {
    python_dirname_with(path, cfg!(windows))
}

pub(crate) fn python_splitext_with(text: &str, windows: bool) -> (&str, &str) {
    let basename_start = last_separator(text, windows).map_or(0, |index| index + 1);
    let basename = &text[basename_start..];
    if let Some(dot) = basename.rfind('.') {
        let before_dot = &basename[..dot];
        // Python ignores leading dots when looking for the extension.
        if !before_dot.chars().all(|character| character == '.') {
            let split = basename_start + dot;
            return (&text[..split], &text[split..]);
        }
    }
    (text, "")
}

pub(crate) fn python_splitext(name: &str) -> (&str, &str) {
    python_splitext_with(name, cfg!(windows))
}

pub(crate) fn python_stem<P: AsRef<Path>>(path: P) -> String {
    let path = path.as_ref().to_string_lossy();
    python_splitext(python_basename(&path)).0.to_string()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stems_match_python_splitext_and_basename() {
        for (input, expected) in [
            ("..foo", "..foo"),
            ("...foo", "...foo"),
            (".foo", ".foo"),
            ("..", ".."),
            ("...", "..."),
            (".", "."),
            ("foo", "foo"),
            ("foo.", "foo"),
            ("foo..", "foo."),
            ("a.b", "a"),
            ("dir/..foo", "..foo"),
            ("dir/.hidden", ".hidden"),
            ("dir/foo.", "foo"),
            ("/tmp/dir/", ""),
            ("/", ""),
            ("", ""),
            ("a/b/c.tar.gz", "c.tar"),
        ] {
            assert_eq!(python_stem(input), expected, "input {input:?}");
        }
    }

    #[test]
    fn windows_paths_use_backslash_and_drive_prefix_rules() {
        assert_eq!(
            python_basename_with(r"C:\Users\Kiri\input.fa", true),
            "input.fa"
        );
        assert_eq!(
            python_basename_with("C:/Users/Kiri/input.fa", true),
            "input.fa"
        );
        assert_eq!(python_basename_with(r"C:input.fa", true), "input.fa");
        assert_eq!(python_basename_with(r"C:\Users\Kiri\\", true), "");
        assert_eq!(
            python_dirname_with(r"C:\Users\Kiri\input.fa", true),
            r"C:\Users\Kiri"
        );
        assert_eq!(python_dirname_with(r"C:\input.fa", true), r"C:\");
        assert_eq!(python_dirname_with("C:/input.fa", true), "C:/");
        assert_eq!(python_dirname_with(r"C:input.fa", true), "C:");
        assert_eq!(
            python_splitext_with(r"C:\Users\Kiri\input.fa", true),
            (r"C:\Users\Kiri\input", ".fa")
        );

        assert_eq!(
            python_basename_with(r"C:\Users\Kiri\input.fa", false),
            r"C:\Users\Kiri\input.fa"
        );
        assert_eq!(python_dirname_with(r"C:\Users\Kiri\input.fa", false), "");
    }
}
