<p align="center">
  <img src="data/icons/hicolor/scalable/apps/io.github.Kiri2002.GNtools.svg" alt="GNtools logo" width="300">
</p>

<h1 align="center">GNtools</h1>

GNtools is a GTK4 / libadwaita desktop toolkit for everyday bioinformatics:
FASTA and GFF/GTF manipulation, NCBI sequence fetching, ORF prediction, BLAST
wrappers and database management, phylogenetic tree building, GO and KEGG
analysis, and plotting helpers. It is a Python rewrite of the TBtools toolkit
and keeps TBtools' file formats and conventions wherever practical.

> **Status:** active development. The implemented tools are listed in the
> [user guide](docs/user/index.rst); remaining menu entries are placeholder
> pages.

## Documentation

The documentation is built with Sphinx and split into two guides:

| Guide | Sources | Build |
|---|---|---|
| **User guide** — install, interface, every tool, workflows, FAQ | `docs/user/` | `make -C docs user` |
| **Developer guide** — architecture, conventions, adding tools, API | `docs/developer/` | `make -C docs developer` |

Both are built into `docs/_build/` (`docs/_build/user/index.html` and
`docs/_build/developer/index.html`). See [docs/README.md](docs/README.md) for
details and theme options.

## Requirements

- A Linux desktop with GTK 4.10+ and libadwaita
- Python 3.10+ with PyGObject, `matplotlib` and `biopython`
- Optional command-line tools, only for the pages that use them: BLAST+
  (`makeblastdb`, `blastn`, `blastp`, `blastx`, `tblastn`), `diamond`,
  `seqkit`, `mafft`, `modeltest-ng` and `raxml-ng`

The complete list and distribution-specific install commands are in the
[installation guide](docs/user/installation.rst).

## Quick start

Open the project directory in GNOME Builder and press **Run**, or build and
install it with Meson:

```bash
meson setup build --prefix="$HOME/.local"
meson compile -C build
meson install -C build
gntools
```

For a system-wide install use `--prefix=/usr/local` and run the install step
with `sudo`.

## Using GNtools

- Find a tool through the sidebar tree or the search box; tools open in tabs.
- `Ctrl+W` closes a tab, `Ctrl+Shift+T` restores the last one, `Ctrl+B` toggles
  the sidebar and `Ctrl+J` toggles the Result/Log panel.
- Most pages take file inputs by browse button or drag & drop, have a **Run**
  button with a progress bar, and show a **Result** and a **Log** tab.
- Output paths are usually optional: leave them empty to see the result in the
  Result tab. The Log always prints the path of every file written.

See the [interface guide](docs/user/interface.rst) for details.

## Configuration

Settings live in `~/.config/tbtools/` (the directory keeps the earlier TBtools
name for compatibility). `config.json` stores the BLAST database directory,
last-used directory, optional NCBI e-mail/API key and related options. See the
[configuration guide](docs/user/configuration.rst).

## Contributing

The [developer guide](docs/developer/index.rst) covers the architecture, the
page/controller conventions, how to add a tool and how to verify output against
TBtools. `AGENTS.md` contains the short working checklist for automated agents.

## Community

- Telegram Group: https://t.me/+T3HqPdCd8ZE0MGY1
- QQ Group: 1127159834
- WeChat Group:

<img src="assets/wechat-group-qr.png" alt="WeChat group QR code" width="200">

## License and authors

GPL-3.0-or-later. See [COPYING](COPYING) and [AUTHORS](AUTHORS) — Kiri
<kiri@vern.cc> and William Goodspeed <goodspeed@posteo.net>.

GNtools is a Python / GTK4 rewrite inspired by
[TBtools](https://github.com/CJ-Chen/TBtools-II). Development started on
2026.12.14.
