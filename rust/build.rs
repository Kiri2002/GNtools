use std::env;
use std::fs::{self, File};
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

fn collect_ui_files(dir: &Path, out: &mut Vec<PathBuf>) -> io::Result<()> {
    let mut entries = fs::read_dir(dir)?.collect::<Result<Vec<_>, _>>()?;
    entries.sort_by_key(|entry| entry.path());
    for entry in entries {
        let path = entry.path();
        if path.is_dir() {
            collect_ui_files(&path, out)?;
        } else if path.extension().and_then(|ext| ext.to_str()) == Some("ui") {
            out.push(path);
        }
    }
    Ok(())
}

fn xml_escape(text: &str) -> String {
    text.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

fn main() {
    let manifest = PathBuf::from(env::var("CARGO_MANIFEST_DIR").unwrap());
    let source = manifest.join("..").join("src");
    let pages_dir = source.join("ui").join("pages");
    let out_dir = PathBuf::from(env::var("OUT_DIR").unwrap());
    let xml = out_dir.join("gntools.gresource.xml");
    let out = out_dir.join("gntools.gresource");

    let mut page_files = Vec::new();
    collect_ui_files(&pages_dir, &mut page_files)
        .expect("failed to scan src/ui/pages for .ui files");

    let mut spec = File::create(&xml).expect("failed to create generated gresource XML");
    writeln!(spec, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>").unwrap();
    writeln!(spec, "<gresources>").unwrap();
    writeln!(spec, "  <gresource prefix=\"/io/github/Kiri2002/GNtools\">").unwrap();
    for name in ["window.ui", "shortcuts-dialog.ui", "style.css"] {
        if name.ends_with(".css") {
            writeln!(spec, "    <file>{name}</file>").unwrap();
        } else {
            writeln!(
                spec,
                "    <file preprocess=\"xml-stripblanks\">{name}</file>"
            )
            .unwrap();
        }
    }
    for path in &page_files {
        let relative = path
            .strip_prefix(&pages_dir)
            .expect("page outside src/ui/pages")
            .to_string_lossy()
            .replace('\\', "/");
        let source_relative = path
            .strip_prefix(&source)
            .expect("page outside src")
            .to_string_lossy()
            .replace('\\', "/");
        writeln!(
            spec,
            "    <file alias=\"pages/{}\">{}</file>",
            xml_escape(&relative),
            xml_escape(&source_relative)
        )
        .unwrap();
    }
    writeln!(spec, "  </gresource>").unwrap();
    writeln!(spec, "</gresources>").unwrap();
    drop(spec);

    let status = Command::new("glib-compile-resources")
        .arg("--sourcedir")
        .arg(&source)
        .arg("--target")
        .arg(&out)
        .arg(&xml)
        .status()
        .expect("failed to run glib-compile-resources");
    assert!(status.success(), "glib-compile-resources failed");

    for name in ["window.ui", "shortcuts-dialog.ui", "style.css"] {
        println!("cargo:rerun-if-changed={}", source.join(name).display());
    }
    println!(
        "cargo:rerun-if-changed={}",
        source.join("ui").join("pages").display()
    );
    for path in page_files {
        println!("cargo:rerun-if-changed={}", path.display());
    }
}
