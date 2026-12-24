# Packaging GNtools

Two kinds of builds are produced:

- **Fresh / source**: `dist/gntools-<version>-source.tar.gz` — the GNtools source
  tree, Meson files and documentation. The user installs Python/GTK and the
  optional command-line tools themselves.
- **Full / portable**: a relocatable conda environment containing GNtools,
  Python, GTK 4/libadwaita/PyGObject, Python libraries and external CLI tools.
  No dependency installation is needed on the target machine.

No BLAST databases or eggNOG databases are bundled; those are large and are
managed from the application pages.

## Full archives

The portable builds are:

| Platform | Archive | Launcher |
|---|---|---|
| Linux x86_64 | `gntools-<version>-linux-x86_64-full.tar.gz` | `bin/gntools` |
| Windows x86_64 | `gntools-<version>-windows-x86_64-full.zip` | `gntools.bat` |
| macOS arm64 (Apple Silicon) | temporarily disabled | `bin/gntools` |

Extract an archive to a writable folder and run the launcher. The first launch
runs `conda-unpack` automatically; this is why the archive should be extracted
before the first launch rather than run directly from the archive.

The Linux build includes the full external tool set used by GNtools: BLAST+,
DIAMOND, MMseqs2, SAMtools, seqKit, MAFFT, ModelTest-NG, RAxML-NG, MUSCLE,
trimAl, IQ-TREE, HMMER, Prodigal and eggNOG-mapper v3.0.1.

The macOS arm64 build is temporarily disabled in the workflow. Its environment
file is kept at `packaging/environments/macos.yml`; it contains BLAST+,
DIAMOND, MMseqs2, SAMtools, seqKit, MAFFT, RAxML-NG, MUSCLE, trimAl, IQ-TREE,
HMMER, Prodigal and eggNOG-mapper v3.0.1. `modeltest-ng` and
`adwaita-icon-theme` do not currently have osx-arm64 conda builds, so they are
not included.

Windows does not have conda-forge/bioconda builds for most of those
bioinformatics command-line tools, so the Windows archive includes GNtools and
its Python/GTK runtime, plus only external tools for which a win-64 package is
available. Install the remaining Windows tools and make sure they are on
`PATH` if you need those pages.

## Building locally

The helper scripts expect a conda/micromamba environment. For example, create a
Linux build environment:

```bash
export MAMBA_ROOT_PREFIX="$PWD/.pkg_tools/mamba"
micromamba create -y -p "$PWD/.pkg_tools/env-linux" \
  -f packaging/environments/linux.yml
.pkg_tools/env-linux/bin/pip install --no-cache-dir \
  "git+https://github.com/eggnogdb/eggnog-mapper.git@v3.0.1"
.pkg_tools/env-linux/bin/python packaging/build_portable.py \
  --prefix "$PWD/.pkg_tools/env-linux" --source "$PWD"
.pkg_tools/env-linux/bin/conda-pack \
  -p "$PWD/.pkg_tools/env-linux" \
  -o "dist/gntools-0.1.0-linux-x86_64-full.tar.gz" \
  --arcroot "gntools-0.1.0-linux-x86_64-full" --format tar.gz
```

For Windows use `packaging/environments/windows.yml`, the environment's
`Scripts/conda-pack.exe`, and `--format zip`.

The fresh source archive is built with:

```bash
python packaging/make_source_archive.py
```

The GitHub Actions workflow `.github/workflows/build-packaging.yml` runs the
same steps on Linux and Windows runners for now. It uploads the source archive
and both full archives to the GitHub Release for tag `v<version>` (the version
is read from `meson.build`).
