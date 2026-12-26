# GNtools Rust shell

This directory contains the in-progress Rust/GTK4 port of GNtools. The
existing Python app remains the reference implementation until the Rust app
reaches parity.

## Current state

- Reuses the GTK template `src/window.ui`, `src/shortcuts-dialog.ui` and
  `src/style.css` through a compiled GResource (`build.rs`).
- Builds the full sidebar tree from `src/menu.rs`, which is generated from
  `src/menu_structure.py`.
- Sidebar search and tool tabs work; every tool opens a placeholder until its
  page/controller is ported.
- App menu has Quit, Keyboard Shortcuts, Preferences (stdout stub) and About.
- The Python runtime is not used or required by the Rust binary.

## Build and run (Linux)

System packages: Rust 1.92+, GTK4 development files, libadwaita development
files and `glib-compile-resources` (GLib).

```bash
cargo run --manifest-path rust/Cargo.toml
```

The binary is `rust/target/debug/gntools-rs` (or `target/release/gntools-rs`
with `cargo build --release --manifest-path rust/Cargo.toml`).
