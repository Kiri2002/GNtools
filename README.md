<p align="center">
  <img src="data/icons/hicolor/scalable/apps/io.github.Kiri2002.GNtools.svg" alt="GNtools logo" width="300">
</p>

<h1 align="center">GNtools</h1>

GNtools is a GTK4 / libadwaita desktop toolkit for everyday bioinformatics:
FASTA and GFF/GTF manipulation, NCBI sequence and annotation handling, ORF and
CDS tools, BLAST wrappers and database management, phylogenetic tree
construction, GO/KEGG and expression analysis, and plotting helpers. It is a
Rust rewrite inspired by TBtools and keeps TBtools' file formats and
conventions wherever practical.

> **Status:** active development. Tool details, current porting status,
> intentional differences from the Python/TBtools behavior and test coverage are
> tracked in the [Rust port notes](docs/rust-port.md). Menu entries that have not
> been ported yet open placeholder pages.

## Dependencies

GNtools is a native Rust/GTK4 application; Python is not required.

### Runtime

- A Linux desktop with GTK 4.10+ and libadwaita 1.8+
- `curl` for NCBI downloads, Remote BLAST and other network lookups (Windows
  10/11 use the built-in `curl.exe`)
- Optional external programs, used only by the pages that call them:

| Program | Used by |
|---|---|
| `diamond` | GO Annotation, eggNOG-mapper (local), BLAST pages (optional DIAMOND searches) and Gene Family Gene Structure Error Detect (bundled in the Windows portable artifact) |
| `mcscanx-rs` | Quick Run MCScanX Wrapper and One Step MCScanX (bundled in the Windows portable artifact as `mcscanx-rs.exe`) |
| `kaks` | Simple Ka/Ks Calculator (bundled in the Windows portable artifact as `kaks.exe`) |
| `trimal`, `iqtree` | One Step Build a ML Tree (bundled in the Windows portable artifact as `trimal.exe` and `iqtree3.exe`) |
| `modeltest-ng`, `raxml-ng` | Blast Zone tree pipeline (bundled in the Windows portable artifact as `modeltest-ng.exe` and `raxml-ng.exe`) |
| `xdg-open` | Opening generated images on Linux |

BLAST searches, seqkit-style FASTA extraction, MAFFT alignment, MUSCLE
alignment and HMM searches are built into the application. You do not need to
install BLAST+, seqkit, MAFFT, MUSCLE or HMMER separately.

The external programs are looked up on `PATH`, except where the Windows
portable artifact supplies an adjacent `.exe`. Non-default locations can be
configured with environment variables, documented under
[external tool overrides](docs/rust-port.md#external-tool-overrides).
eggNOG annotation and database installation are implemented in Rust: the GO
Annotation and eggNOG-mapper (local) pages use the built-in eggNOG engine
(compatible with eggNOG-mapper v2.1.14) and its downloader, and need only
`diamond` from the table above. No Python eggNOG scripts are used. The eggNOG
5.0.2 database (about 45 GB) is not bundled; the pages check for it and can
download its core files into a folder you choose. KEGG enrichment and
pathway-map features use the KEGG REST service and downloaded map archives, so
they need network access.

### Build dependencies

- Rust 1.92+ and Cargo (use `rustup` if your distribution's Rust is older)
- Meson 1.0+, Ninja, `pkg-config` and a C compiler/linker
- GTK 4 and libadwaita development files
- GLib development tools, including `glib-compile-resources`
- `gettext`
- `desktop-file-utils` and `appstream` for the Meson validation tests

## Build from source

Clone the repository and install into a per-user prefix:

```bash
git clone https://github.com/Kiri2002/GNtools.git
cd GNtools
meson setup build --prefix="$HOME/.local"
meson compile -C build
meson install -C build
gntools
```

If `$HOME/.local/bin` is not on your `PATH`, run `$HOME/.local/bin/gntools`
instead. For a system-wide install, use `--prefix=/usr/local` and run
`meson install -C build` with `sudo`.

GNtools is a standard GNOME Builder / Meson project: you can also open the
project directory in GNOME Builder and press **Run**. For a quick uninstalled
development run, use `build/src/gntools` after `meson compile -C build`; it
prefers the `gntools.gresource` beside it. `cargo run` also works when no older
installed bundle shadows it; set
`GNTOOLS_RESOURCE="$PWD/build/src/gntools.gresource"` to select the build-tree
resource explicitly.

Example dependency installation on Ubuntu 26.04 (Ubuntu 24.04 ships
libadwaita 1.5, which is too old):

```bash
sudo apt install appstream desktop-file-utils gettext libadwaita-1-dev \
  libglib2.0-dev-bin libgtk-4-dev meson ninja-build pkg-config
```

Install Rust 1.92+ separately with `rustup` if needed. On other distributions,
install the equivalent development packages for GTK 4, libadwaita 1.8+ and
GLib, plus Meson, Ninja, gettext and a C toolchain.

For a local Windows x86_64 cross-build from Linux, see the
[Windows cross-build notes](docs/rust-port.md#local-windows-cross-build).

The optional validation checks can be run with:

```bash
meson test -C build
cargo test
```

## Using GNtools

- Find a tool through the sidebar tree or the search box; tools open in tabs.
- `Ctrl+W` closes a tab, `Ctrl+Shift+T` restores the last one, `Ctrl+B` toggles
  the sidebar and `Ctrl+J` toggles the Result/Log panel.
- Most pages take file inputs by browse button or drag and drop, have a **Run**
  button with a progress bar, and show **Result** and **Log** tabs.
- Output paths are usually optional: leave them empty to see the result in the
  Result tab. The Log prints the path of every file written.
- All pages in the **GO & KEGG** section are available: GO Term Parse, GO Level
  Count, GO Level Compare, GO Enrichment, GO Annotation, the BiNGO formatter,
  the eggNOG-mapper helper and local runner, Simple Enrich, Enrichment Bar Plot,
  KEGG Enrichment Analyse and KEGG Pathway Map Illustrate.
- All pages in the **Graphics** section are available, including Random
  Item/Figure Select, Multi. Ab1 View, Multi. Ab1 Align and Tree Annotation.
- **Simple Ka/Ks Calculator** (Others) wraps the Kiri2002/kaks 0.1.1 release
  for AXT-aligned coding-sequence pairs, with method, genetic-code, optional
  details and output controls. Install `kaks` on `PATH` or set
  `GNTOOLS_KAKS`.
- All pages in the **Table/Text File Manipulator** group are available,
  including split-volume archive packing and unpacking.
- The Windows GitHub Actions artifact (**gntools-windows-x86_64-portable**) is
  a portable folder with the GTK runtime bundled. Extract it and run
  `gntools.exe`; keep the DLL files and the `share/` and `etc/` folders next to
  the executable. It is a GUI executable, so no console window opens, and files
  can be dragged from Explorer onto file input boxes. The folder also includes
  `diamond.exe`, the Visual C++ runtime needed by Diamond, `trimal.exe` and
  `iqtree3.exe` for One Step Build a ML Tree, and `modeltest-ng.exe` and
  `raxml-ng.exe` for the Blast Zone tree pipeline, plus `mcscanx-rs.exe` for
  Quick Run MCScanX Wrapper and One Step MCScanX, and `kaks.exe` for Simple
  Ka/Ks Calculator. ModelTest-NG and RAxML-NG have no official Windows
  releases, so those two executables are built from pinned upstream sources by
  `build-aux/build-windows-tree-tools.sh`. Network downloads use Windows'
  native `curl.exe`. The built-in eggNOG engine and downloader are included;
  the eggNOG 5.0.2 database is not bundled. Derived output names follow
  Windows path rules.

## Configuration

Settings live in `~/.config/tbtools/` (the directory keeps the earlier TBtools
name for compatibility). `config.json` stores the BLAST database directory,
last-used directory, optional NCBI e-mail/API key and related options. A
missing or partial file is populated with defaults when settings are saved.

## Documentation

- [Rust port notes](docs/rust-port.md) — detailed porting status, per-tool
  behavior, known differences and tests.
- [AGENTS.md](AGENTS.md) — development layout, conventions and verification
  checklist.

## Community

- Telegram Group: https://t.me/+T3HqPdCd8ZE0MGY1
- QQ Group: 1127159834
- WeChat Group:

<img src="assets/wechat-group-qr.png" alt="WeChat group QR code" width="200">

## Credits and license

GNtools is developed by Kiri <kiri@vern.cc> and William Goodspeed
<goodspeed@posteo.net>. See [AUTHORS](AUTHORS).

It is licensed under GPL-3.0-or-later. See [COPYING](COPYING).

GNtools' built-in eggNOG engine, database downloader and embedded taxonomy
table are derived from [eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper)
v2.1.14. Upstream's license statements differ (its `LICENSE.txt` is AGPLv3,
`setup.cfg` declares GPLv3 and some source files say GPL v2); those components
retain the upstream terms. See
[LICENSES/eggNOG-mapper-NOTICE.md](LICENSES/eggNOG-mapper-NOTICE.md) and
[LICENSES/eggNOG-mapper-LICENSE.txt](LICENSES/eggNOG-mapper-LICENSE.txt).
GNtools itself remains GPL-3.0-or-later. The eggNOG database is not bundled.
Installed and portable builds place these notices under
`share/licenses/gntools` and `share/licenses/eggNOG-mapper`.

Simple Ka/Ks Calculator calls the [kaks](https://github.com/Kiri2002/kaks)
v0.1.1 release, a pure-Rust port of KaKs_Calculator 3.0 by Zhang Zhang and
colleagues, licensed GPL-3.0-or-later. On Windows its executable and license
text are bundled as `kaks.exe` and under `share/licenses/kaks`; on other
platforms install `kaks` or set `GNTOOLS_KAKS`.

GNtools is inspired by [TBtools](https://github.com/CJ-Chen/TBtools-II), the
bioinformatics toolkit developed by Chengjie Chen (CJ-Chen) and contributors.
GNtools is not affiliated with the TBtools project.
