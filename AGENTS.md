# Agent guide — GNtools (GNOME Builder Rust/Meson project)

Working guide for AI agents in this repository. Read it before changing code and
keep the status sections current. GNtools is now a Rust/GTK4/libadwaita project
built with Meson in the standard GNOME Builder Rust layout. The former Python
implementation was moved to the ignored local directory `python/`, with a local
`python-archive.tar.gz`; it is not tracked or built.

## Collaboration workflow

The agent implements, verifies, explains, commits and pushes each completed
change. The human reviews and tests the pushed result.

1. **One feature per change.** Do not bundle unrelated features or refactors.
2. **State the commit plan before editing** (files + suggested commit message).
3. **Direct edits are allowed** in the workspace for the current request. If the
   user asks for a patch instead, output a diff and do not edit files.
4. **Commit and push after verification.** Once a change is complete and
   verified, stage only its files, commit with a concise message, and push to
   `main`. Do not stage unrelated working-tree changes.
5. **No waiting marker.** Do not end replies with
   `[WAITING FOR USER TO COMMIT AND TEST]`; report the commit and push.
6. **Offer next-step choices.** After reporting the commit and push, offer 2–4
   concrete next-step choices. Put the recommended option first and briefly say
   why it is recommended. Make that option the default when the interface
   supports a default.
7. **If something fails**, ask for the terminal output / Log-tab lines and fix
   it in a follow-up patch. Do not guess silently.
8. **Verify before committing.** See the verification checklist below.
9. **When moving/renaming files**, update every import and run static checks.
10. **Keep the user's data safe.** Never touch `~/.config/tbtools` or the real
    BLAST database directory in tests; use temporary directories.
11. **Update the layout/status notes here, in `README.md` and in
    `docs/rust-port.md`** when project state changes, before committing the
    feature.
12. **No unrelated changes** (menu names, global styles, neighbouring tools).

## Layout

- `Cargo.toml`, `Cargo.lock`, `build.rs` — the top-level Cargo crate, package
  name `gntools`, Rust 2024 / Rust 1.92+.
- `build-aux/cargo-build.py` — cross-platform Cargo build/copy helper invoked
  by Meson.
- `src/` — Rust sources (`main.rs`, `window.rs`, `menu.rs`, `page_loader.rs`,
  `pages/`), GTK templates (`window.ui`, `shortcuts-dialog.ui`, `style.css`), the
  page UI tree under `src/ui/pages/`, `gntools.gresource.xml`, and
  `src/meson.build`.
- `tests/fixtures/` — Rust test fixtures.
- `data/`, `po/` — GNOME desktop/metainfo/schema/service files and translations.
- `io.github.Kiri2002.GNtools.json` — Flatpak manifest for the root Meson build.
- `README.md` — user-facing overview, dependencies, build instructions,
  community links and credits.
- `docs/rust-port.md` — current Rust port state, per-tool notes, known
  differences from the archived Python app, tests and technical build notes.
- `python/`, `python-archive.tar.gz` — ignored local Python reference archive.
  Do not treat `python/` as active application source; changes belong in the
  Rust project unless the user explicitly asks to inspect the archive.
- `tb_tools/` — ignored local TBtools distribution used only for reference.

## Build and test commands

Meson is the canonical GNOME Builder build:

```bash
meson setup build --prefix=/usr/local
meson compile -C build
meson install -C build
meson test -C build
```

Meson compiles and installs the GResource from `src/gntools.gresource.xml` and
runs Cargo into `build/src/` with `CARGO_HOME=build/cargo-home`. At startup
GNtools tries `GNTOOLS_RESOURCE`, then a `gntools.gresource` beside the
executable, then `PKGDATADIR/gntools.gresource`, then the copy embedded by
`build.rs`. The Meson build tree places the bundle beside `build/src/gntools`,
so that binary can be launched without installing.

The Windows portable artifact uses the native Windows `curl.exe` and bundles
MCScanX-rs via `build-aux/fetch-windows-mcscanx-rs.sh` and kaks 0.1.1 via
`build-aux/fetch-windows-kaks.sh`; the built-in eggNOG engine and downloader
are part of the application, while the eggNOG database remains unbundled.

For fast development and tests:

```bash
cargo fmt --check
cargo test
dbus-run-session -- cargo test
```

- Run the new or changed module tests while developing.
- The GTK test needs a session bus (`dbus-run-session`) and loads every
  embedded page. It skips when no display is available.
- Batch the full `cargo test`, `cargo build` and launch smoke test after a
  group of changes, then fix failures.
- Remove temporary files and caches (`.cargo-home/`, test directories) before
  committing.
- `glib-compile-resources` (GLib development tools), GTK4 and libadwaita
  development packages are required.

## Architecture and conventions

- `src/main.rs` — `Adw.Application`, app actions (Quit, Preferences, Keyboard
  Shortcuts, About), CSS provider, and GResource loading.
- `src/window.rs` + `src/window.ui` — the main `AdwApplicationWindow` shell;
  `src/shortcuts-dialog.ui` holds the shortcuts dialog. The window caches and
  reuses tool tabs, remembers closed tabs and sidebar width, syncs the active
  sidebar item and Result/Log toggle, and installs the `Ctrl+W`/`Ctrl+Shift+T`/
  `Ctrl+B`/`Ctrl+J` shortcuts.
- `src/page_loader.rs` — maps sidebar menu paths/titles to snake_case page UI
  paths under `src/ui/pages/`, loads pages from the GResource prefix
  `/io/github/Kiri2002/GNtools/pages/`, sets titles/descriptions and makes
  labels/read-only text views selectable.
- `src/menu.rs` — sidebar tree based on the archived Python menu definition,
  with the About group intentionally omitted; keep it and the page UI tree
  consistent when adding or restoring tools.
- `src/pages/` — one controller module per ported tool, with shared helpers
  (for example `fasta_index.rs`, `protein_align.rs`, `python_numeric.rs`,
  `ab1_utils.rs`).
- The **Graphics** sidebar group is fully implemented and tested, including
  Random Item/Figure Select, Multi. Ab1 View, Multi. Ab1 Align and Tree
  Annotation.
- **Simple Ka/Ks Calculator** on the Others root wraps the external `kaks`
  0.1.1 release with AXT input, method and genetic-code selectors, optional
  MS/MA/ALL details output, preview, logs and tests; `GNTOOLS_KAKS` overrides
  the executable.
- `src/pages/eggnog_engine.rs`, `eggnog_download.rs` and
  `eggnog_taxonomy.tsv` — the built-in eggNOG annotation engine, database
  downloader and embedded taxonomy. They are derived from eggNOG-mapper
  v2.1.14 and retain the upstream terms described in
  `LICENSES/eggNOG-mapper-NOTICE.md`; GNtools itself remains
  GPL-3.0-or-later.
- `src/gntools.gresource.xml` — static manifest covering `window.ui`,
  `shortcuts-dialog.ui`, `style.css` and every `.ui` page. When adding a page,
  add its entry to this manifest. The resource prefix is
  `/io/github/Kiri2002/GNtools`.
- `data/` — desktop entry (`Exec=gntools`), AppStream metainfo, GSettings schema
  and D-Bus service. The installed binary is `gntools`.
- `po/POTFILES.in` lists the desktop/schema/metainfo files and the UI files;
  update it if files are added or removed.

## Rust port goal

The Rust port must be **functionally correct and usable**. Byte-for-byte parity
with the Python app or TBtools is not required. Prefer established Rust crates
and correct standard algorithms over reimplementing complex logic or preserving
Python quirk behavior. Document intentional behavioral differences in
`docs/rust-port.md` under "Known differences from the Python app" and test
correct behavior. The Rust port is the primary implementation; the archived
Python tree is reference material only.

## Verification checklist

Before committing a Rust change:

- `cargo fmt --check` passes.
- New/changed module tests pass; run the GTK test under `dbus-run-session`.
- At least one full `cargo test` and `cargo build` pass after a group of
  changes.
- For build/layout changes, configure and compile the Meson project and verify
  the installed binary/resource paths.
- Smoke-launch the app with temporary XDG directories and check for
  `[GNtools-rs] Window ready`.
- Remove temporary artifacts, `.cargo-home/` and generated caches.
- Confirm `python/` and `python-archive.tar.gz` remain ignored and untracked;
  never commit the Python archive.
