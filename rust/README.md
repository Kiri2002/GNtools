# GNtools Rust port

This directory contains the in-progress Rust/GTK4 port of GNtools. The
existing Python app remains the reference implementation until the Rust app
reaches parity.

## Current state

- Reuses the GTK template `src/window.ui`, `src/shortcuts-dialog.ui` and
  `src/style.css` through a compiled GResource (`build.rs`). The build script
  also embeds every `.ui` file below `src/ui/pages` under
  `/io/github/Kiri2002/GNtools/pages/`, so the binary does not need the page
  files at runtime.
- Builds the full sidebar tree from `src/menu.rs`, which is generated from
  `src/menu_structure.py`.
- Sidebar search and tool tabs work.
- `src/page_loader.rs` maps a menu path/title to the same snake_case `.ui`
  path as the Python loader, loads the real page from the embedded GResource,
  applies the page title/description, and makes labels and read-only text
  views selectable.
- **File Line Count** is ported end-to-end: plain and `.gz` files or pasted
  text, empty-line and annotation-prefix filters, optional output file,
  Result/Log tabs, drag-and-drop paths, file choosers, and the same background
  run/pulse behaviour as the Python page.
- **File MD5Sum** is ported end-to-end: multi-file addition/drop into the path
  list, live per-file/skip log messages from the background worker, the
  TBtools-compatible checksum that drops leading zero nibbles, and the
  Result/Log tabs. Other tools still open a placeholder until their controller
  is ported.
- **Invalid Char Clean** is ported end-to-end: non-tab/non-ASCII replacement
  with the UTF-16 non-BMP double-underscore quirk, ASCII blank-line skipping,
  optional output file, drag-and-drop/file choosers, live worker logs, and
  Result/Log tabs.
- **Table Cast** is ported end-to-end: three-column input from a file or pasted
  text, Python-compatible line splitting, trailing-empty tab-field trimming,
  first-seen row/column order, duplicate-cell `;` joins, configurable NA,
  optional output file, and Result/Log tabs.
- **Table Append** is ported end-to-end: two tab-separated tables, configurable
  key-column indices, duplicate-key `;` joins, the TBtools column-skip quirk,
  short-row/table warnings, optional output file, and Result/Log tabs.
- **Table Column Unique** is ported end-to-end: file/paste input, configurable
  regex separator, header/comment handling, stable frequency sorting, optional
  frequency counts, short-line logs, optional output file, and Result/Log tabs.
  Regex separators use the Rust `regex` crate; Python look-around and
  backreference patterns are not supported.
- **Table Collapse** is ported end-to-end: file input, regex separator,
  header/comment handling, duplicate-row merging with `;` joins, remove
  empty/duplicate and retain-first options, NA filling, short-line logs,
  optional output file, and Result/Log tabs.
- **Table Column(Simple) Manipulate** is ported end-to-end: header-name or
  `Column N` selection, Python-style negative indices, tab/comma/space
  separators, plain or `.gz` input, comment/blank skipping, unknown-column and
  malformed/short-line logs, optional output file, and Result/Log tabs.
- **Table Column(Batch) Manipulate** is ported end-to-end: regex pattern list
  with first-match ownership, Match/Contain modes, case sensitivity,
  pattern-order or input-order sorting, plain/gzip input, short-line
  logging/error parity, optional output file, and Result/Log tabs.
- **Table Row Manipulate** is ported end-to-end: header-name or `Column N`
  selection, Match/Contain/Equal/Bigger/Smaller conditions, case/regex pattern
  handling, Extract/Filter modes, ID-list sorting, plain/gzip input,
  short-line logs, optional output file, and Result/Log tabs.
- App menu has Quit, Keyboard Shortcuts, Preferences (stdout stub) and About.
- The Python runtime is not used or required by the Rust binary.

## Tests

```bash
cargo test --manifest-path rust/Cargo.toml
```

The suite covers the File Line Count counting/formatting/gzip behaviour, the
File MD5Sum checksum/path-list/skip behaviour, the Invalid Char Clean
replacement/blank-line/output behaviour, the Table Cast matrix/duplicate/skip
behaviour, the Table Append key-join/quirk/warning behaviour, and menu-path
behaviour, the Table Column Unique regex/header/frequency behaviour, and
the Table Collapse merge/cleanup/NA behaviour, and menu-path mapping. It also
loads all ten embedded pages, clicks Run, and checks Result/Log output; that
GTK test is skipped when no display is available. For a session bus, use:

```bash
dbus-run-session -- cargo test --manifest-path rust/Cargo.toml
```

## Build and run (Linux)

System packages: Rust 1.92+, GTK4 development files, libadwaita development
files and `glib-compile-resources` (GLib).

```bash
cargo run --manifest-path rust/Cargo.toml
```

The binary is `rust/target/debug/gntools-rs` (or `target/release/gntools-rs`
with `cargo build --release --manifest-path rust/Cargo.toml`).

Windows Rust/GTK4 compilation has not been verified yet.
