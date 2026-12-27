use std::env;
use std::path::PathBuf;
use std::process::Command;

fn main() {
    let manifest = PathBuf::from(env::var("CARGO_MANIFEST_DIR").unwrap());
    let source = manifest.join("src");
    let xml = source.join("gntools.gresource.xml");
    let out_dir = PathBuf::from(env::var("OUT_DIR").unwrap());
    let out = out_dir.join("gntools.gresource");

    // Meson passes the configured prefix; direct `cargo` builds fall back to the
    // conventional /usr/local install used by the README development commands.
    let pkgdatadir =
        env::var("GNTOOLS_PKGDATADIR").unwrap_or_else(|_| "/usr/local/share/gntools".to_string());
    println!("cargo:rustc-env=GNTOOLS_PKGDATADIR={pkgdatadir}");
    println!("cargo:rerun-if-env-changed=GNTOOLS_PKGDATADIR");

    let status = Command::new("glib-compile-resources")
        .arg("--sourcedir")
        .arg(&source)
        .arg("--target")
        .arg(&out)
        .arg(&xml)
        .status()
        .expect("failed to run glib-compile-resources");
    assert!(status.success(), "glib-compile-resources failed");

    for name in [
        "window.ui",
        "shortcuts-dialog.ui",
        "style.css",
        "gntools.gresource.xml",
    ] {
        println!("cargo:rerun-if-changed={}", source.join(name).display());
    }
    println!(
        "cargo:rerun-if-changed={}",
        source.join("ui").join("pages").display()
    );
}
