use std::env;
use std::path::PathBuf;
use std::process::Command;

fn main() {
    let manifest = PathBuf::from(env::var("CARGO_MANIFEST_DIR").unwrap());
    let source = manifest.join("..").join("src");
    let xml = source.join("gntools.gresource.xml");
    let out = PathBuf::from(env::var("OUT_DIR").unwrap()).join("gntools.gresource");

    let status = Command::new("glib-compile-resources")
        .arg("--sourcedir")
        .arg(&source)
        .arg("--target")
        .arg(&out)
        .arg(&xml)
        .status()
        .expect("failed to run glib-compile-resources");
    assert!(status.success(), "glib-compile-resources failed");

    println!("cargo:rerun-if-changed={}", xml.display());
    for name in ["window.ui", "shortcuts-dialog.ui", "style.css"] {
        println!("cargo:rerun-if-changed={}", source.join(name).display());
    }
}
