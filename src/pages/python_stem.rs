// Python-compatible filename stem helpers.
//
// The Python app derives default output names with
// `os.path.splitext(os.path.basename(path))[0]`. Rust's `Path::file_stem`
// differs for names that begin or end with dots (for example `..foo`, `...`
// and `foo.`), so the pages use this small helper to keep the generated names
// identical.

use std::path::Path;

pub(crate) fn python_basename(path: &str) -> &str {
    match path.rfind('/') {
        Some(index) => &path[index + 1..],
        None => path,
    }
}

pub(crate) fn python_splitext(name: &str) -> (&str, &str) {
    if let Some(dot) = name.rfind('.') {
        let before_dot = &name[..dot];
        // Python ignores leading dots when looking for the extension.
        if !before_dot.chars().all(|character| character == '.') {
            return (&name[..dot], &name[dot..]);
        }
    }
    (name, "")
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
}
