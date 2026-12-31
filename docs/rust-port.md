# GNtools Rust port notes

Detailed port status, per-tool behavior, intentional differences from the
Python app and test coverage. See the [README](../README.md) for the
user-facing overview, dependencies, build instructions and credits.

GNtools is a GTK4/libadwaita toolkit for biological data analysis. The Rust
application is the top-level project and is built with Meson using the standard
GNOME Builder Rust layout.

The former Python implementation is kept locally in the ignored `python/`
directory and as `python-archive.tar.gz`; it is no longer tracked, required, or
built. It remains available as a reference for tool intent and expected
behavior, but the Rust port's goal is **functional correctness**, not
byte-for-byte parity with Python or TBtools. Use established Rust crates and
standard algorithms when they are correct and maintainable; do not reimplement
complex algorithms or preserve Python quirks solely to mirror its implementation
details. Document intentional behavioral differences and cover correct behavior
with tests.

## External tool overrides

The optional external programs are looked up on `PATH` by default. These
environment variables point the relevant pages at non-default installations:

- `GNTOOLS_DIAMOND` — `diamond` executable for GO Annotation,
  eggNOG-mapper (local), the BLAST pages and Gene Family Gene Structure Error
  Detect. `GNTOOLS_GENE_FAMILY_DIAMOND` is still accepted as a fallback. The
  Windows portable artifact ships `diamond.exe` beside
  `gntools.exe`; the app checks that adjacent copy before falling back to
  `PATH`. External-tool lookup and Windows console suppression live in
  `src/pages/external_tools.rs`; Diamond invocation lives in
  `src/pages/diamond.rs`.
- `GNTOOLS_ML_TREE_TOOL_DIR` — directory containing `trimal` and either
  `iqtree` or `iqtree3`. The Windows portable artifact ships both tools beside
  `gntools.exe`.
- `GNTOOLS_ZONE_TREE_TOOL_DIR` — directory containing `modeltest-ng` and
  `raxml-ng`. The Windows portable artifact ships both tools beside
  `gntools.exe`, compiled from pinned upstream sources.
- `GNTOOLS_MCSCANX` — external MCScanX-compatible executable for Quick Run
  MCScanX Wrapper and One Step MCScanX. The Windows portable artifact ships
  MCScanX-rs 0.4.0 as `mcscanx-rs.exe` beside `gntools.exe`. Lookup checks
  the override, then an adjacent Windows `mcscanx-rs.exe` or `MCScanX.exe`,
  then `MCScanX` and `mcscanx-rs` on `PATH`.
- `GNTOOLS_KAKS` — `kaks` executable for Simple Ka/Ks Calculator. The Windows
  portable artifact ships kaks 0.1.1 as `kaks.exe` beside `gntools.exe`.
  Lookup checks the override, then the adjacent Windows copy, then `kaks` on
  `PATH`.
- `GNTOOLS_NCBI_CURL`, `GNTOOLS_REMOTE_BLAST_CURL`, `GNTOOLS_KEGG_CURL`,
  `GNTOOLS_EGGNOG_CURL` and `GNTOOLS_GO_CURL` — `curl` executable overrides
  for the corresponding download pages. On Windows, when no override is set,
  the app prefers the native `%SystemRoot%\System32\curl.exe` before falling
  back to `PATH`.
- `GNTOOLS_BLAST_DB_DIR` — BLAST database directory

## Current state

- Uses the GTK template `src/window.ui`, `src/shortcuts-dialog.ui` and
  `src/style.css`, plus every `.ui` file below `src/ui/pages` under
  `/io/github/Kiri2002/GNtools/pages/`, through a compiled GResource. Meson
  installs the bundle from `src/gntools.gresource.xml`; `build.rs` compiles the
  same manifest into the binary as a fallback for direct Cargo runs and tests.
- Builds the sidebar tree from `src/menu.rs`, based on the archived Python menu
  definition with the About group intentionally omitted.
- Sidebar search and tool tabs work.
- Restores the Python shell shortcuts (`Ctrl+W` close tab, `Ctrl+Shift+T`
  restore the last closed tab, `Ctrl+B` sidebar, `Ctrl+J` Result/Log panel,
  `Ctrl+Q` quit). Pages are cached and reused instead of opening duplicate
  tabs, the Result/Log toggle follows the active page, and sidebar search
  expands and focuses the matching tool.
- Pages with a Result/Log notebook place it below the input form in a
  draggable vertical split, so the panel can be enlarged with the mouse. The
  header toggle and `Ctrl+J` still show or hide it.
- `src/page_loader.rs` maps a menu path/title to the same snake_case `.ui`
  path as the Python loader, loads the real page from the GResource,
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
- **Table Merge** is ported end-to-end: multi-file key joins with first-seen
  key order, NA padding, merged-key and file-name rows, duplicate-file
  de-duplication, append-only filtering, optional key-column removal,
  auto-collapse of duplicate keys, tab/comma/space separators, default
  `MergedTable.tsv` output and directory fallback, and Result/Log tabs.
- **Zip Utils** is ported end-to-end: recursive directory packing with a
  default `<directory>.zip`, archive unpacking with the archive directory as
  the default destination, optional paths, path-traversal/absolute-member
  refusal, stored/deflate/bzip2/LZMA read support, and Result/Log tabs.
  Packing writes deflate entries. An archive written inside the source
  directory is excluded from its own contents (avoiding Python's
  self-inclusion quirk).
- **Zip Utils (split volumes)** is ported end-to-end: packing to a base name
  (`.zip` appended when missing) and fixed-size `.001`, `.002`, ... volumes,
  joining the numbered volumes and unpacking them, default base/destination
  paths, volume-size validation, numeric-suffix validation, parent-directory
  creation, and Result/Log tabs.
- **Sequence Manipulate (Rev&Comp)** is ported end-to-end: file or pasted
  FASTA input, first-token record IDs and raw-sequence `Query` fallback,
  reverse/complement/RNA/case transforms, Only IDs/Only Seqs, one-line or
  configurable wrapping, optional output file and directory-output
  derivation, 1,000,000-character Result preview truncation, exclusive-option
  and drop/file-chooser UI, and Result/Log tabs. Input is read before an
  output path is opened, so using the same path is safe (Python truncates the
  input first).
- **Fasta Stats** is ported end-to-end: file or pasted FASTA input, per-record
  length/GC/N/ATGC/lowercase counts, DNA/RNA/Protein/Unknown typing,
  min/max/mean/median lengths, N50, optional per-record output with
  keep-only-length mode, `<stem>.stat.tsv` and `pasted_sequences.stat.tsv`
  directory derivation, and Result/Log tabs. Input is read before the output
  is opened, so same-path output is safe.
- **Fasta Subseq (Basic)** is ported end-to-end: FASTA file input, tabbed or
  whitespace region tables with comments, 1-based inclusive forward and
  reverse-complement extraction, per-line region diagnostics, missing-scaffold
  warnings, 60-column FASTA output, 20,000-character result preview, required
  distinct output path, output-directory drop naming, and Result/Log tabs.
- **ID Simplify** is ported end-to-end: FASTA/table input format detection,
  full-header FASTA parsing, first-token IDs, `remove_from` cut/prefix rules,
  optional `.version` suffix stripping, duplicate and empty-ID warnings,
  malformed table-row diagnostics, 60-column FASTA output, 1,000,000-character
  preview truncation, optional output and directory derivation, and Result/Log
  tabs. Input is read before the output is opened, so same-path output is safe.
- **ID Prefix** is ported end-to-end: FASTA file input, required and
  whitespace-checked prefixes, full-header splitting that preserves
  descriptions, `Query`/`Unnamed` fallbacks, 60-column FASTA output, optional
  output and `_prefixed.fasta` directory derivation, 1,000,000-character
  preview truncation, and Result/Log tabs. Input is read before the output is
  opened, so same-path output is safe.
- **ID Rename** is ported end-to-end: rename-map text or loaded map files,
  tab/whitespace map parsing, last-key-wins duplicates, malformed-map
  diagnostics, mapped/unmapped/duplicate-output counts, unused-map warnings,
  header description preservation, 60-column FASTA output, optional output and
  `_renamed.fasta` directory derivation, 1,000,000-character preview
  truncation, map drag-and-drop, and Result/Log tabs. Input is read before the
  output is opened, so same-path output is safe.
- **Fasta to Table Convert** is ported end-to-end: FASTA→table and table→FASTA
  directions with automatic input-format checks, file or pasted input,
  malformed table-row diagnostics, 60-column FASTA output, optional output
  file and `<stem>_table.tsv`/`<stem>_from_table.fasta` directory derivation,
  1,000,000-character preview truncation, and Result/Log tabs. Input is read
  before the output is opened, so same-path output is safe.
- **Merge and Split** is ported end-to-end: multi-file FASTA merging with
  empty-file warnings and a 1,000,000-character preview, plus record-per-file,
  number-of-files and KB-per-file splitting with shared busy state, three
  split modes, directory-output naming, prefix normalization, and Result/Log
  tabs. Inputs are read before outputs are opened, so same-path output is
  safe.
- **Fasta Get Representative** is ported end-to-end: regex grouping with
  capture-group/whole-match fallback, first-seen group order, longest-sequence
  retention (first wins ties), unmatched and no-match warnings, output file
  and `<stem>_representative.fasta` directory derivation, 1,000,000-character
  preview truncation, and Result/Log tabs. Input is read before the output is
  opened, so same-path output is safe. Grouping regexes use the shared
  Python-compatible wrapper (Rust `regex` fast path with a `fancy-regex`
  fallback).
- **Sequence Pattern Locate** is ported end-to-end: regex sequence search with
  overlapping and case-insensitive options, character-based 1-based inclusive
  coordinates, zero-length-match skipping, max-pattern KB filtering, Unicode
  position mapping, TSV output with optional file and
  `<stem>_pattern_locate.tsv` directory derivation, 1,000,000-character
  preview truncation, and Result/Log tabs. Input is read before the output is
  opened, so same-path output is safe. Patterns use the shared
  Python-compatible wrapper (Rust `regex` fast path with a `fancy-regex`
  fallback for look-around, backreferences, conditionals and `\Z`).
- **SSRminer** is ported end-to-end: `unit-min_repeats` pattern parsing with
  `;`/`:` separators and malformed/duplicate/positive diagnostics, file or
  pasted FASTA input, smallest-period tandem-repeat detection with overlap
  filtering, max-SSR KB filtering, 1-based inclusive coordinates, TSV output
  with optional file and `<stem>_SSR.txt` directory derivation,
  1,000,000-character preview truncation, and Result/Log tabs. Input is read
  before the output is opened, so same-path output is safe. Python's
  backreference regex is reproduced with a manual tandem-repeat scanner.
- **Fasta Window Stat** is ported end-to-end: file or pasted FASTA input,
  incremental sliding-window A/C/G/T/N counts, GC ratio, GC skew and N ratio
  with Python-compatible four-decimal rounding, partial end windows,
  directory-derived `<stem>.Window.Stat` prefixes with `.GCratio`, `.GCskew`
  and `.Nratio` files, optional prefix/result-only operation,
  1,000,000-character preview truncation, and Result/Log tabs. Input is read
  before outputs are opened, so a matching output suffix is safe.
- **Fasta Extract (Recommended)** is ported end-to-end with in-process `mmft`
  extraction of plain, gzip, BGZF, zstd, bzip2 and xz inputs: ID-list
  sanitization (header prefixes, `sp|`/`tr|` accession
  extraction, comma/range pass-through), loaded ID files truncated at 10,000
  lines, Extract/Filter and Match/Contain options, case-insensitive support,
  same-path input/output refusal, seqkit-style FASTA output (spaces/tabs kept,
  empty records keep a blank sequence line, 60-column wrapping), FASTQ record
  normalization, blank pattern IDs ignored, success/error log output, and the
  optional 50,000-character result dialog. The Full Word Search checkbox is
  retained and enabled but intentionally not used, matching the Python
  controller; the Result tab remains unchanged for the same reason.
- **GXF ID Prefix** is ported end-to-end: GFF3/GTF detection, ordered
  attribute parsing/writing, chromosome and ID/Parent (GFF3) or
  gene_id/transcript_id (GTF) prefixing, start/end coordinate normalization,
  quoted GTF attribute output, default `<stem>.prefixed.gxf` and
  directory-derived outputs, Result/Log reporting, file choosers, drop
  targets, and Result/Log tabs. The shared `src/pages/gxf_io.rs` module
  mirrors the Python GXF parser/writer semantics for future GXF pages.
- **GXF Rename** is ported end-to-end: GFF3/GTF detection, an
  `OldName<TAB>NewName` map that may be pasted or loaded from a file with
  paste precedence, ordered rewriting of `ID`, `Parent`, `gene_id`,
  `transcript_id` and `name` values, per-occurrence rename counts, malformed
  map diagnostics, quoted GTF output, default `<stem>.renamed.gxf` and
  directory-derived outputs, Result/Log reporting, file choosers, drop targets
  and Result/Log tabs.
- **GXF Select** is ported end-to-end: GFF3/GTF detection, whole-line ID lists
  (whitespace preserved, blank lines ignored, paste precedence over file
  input), matching of `ID`/`Parent` or `transcript_id`/`gene_id`, GFF3 output
  with a `##gff-version 3` header, unquoted GTF output without a header,
  default `<stem>.selected.gxf` and directory-derived outputs, Result/Log
  reporting, file choosers, drop targets and Result/Log tabs. Repeated Run
  clicks while a job is running are ignored like Python's `_busy` guard.
- **GXF Region Overlap** is ported end-to-end: tab-separated region parsing
  with coordinate extension and optional strand ignoring, original-line output
  in TBtools hierarchy order, GTF grouping conversion, duplicate-ID suffixes,
  fake IDs for ID-less records, descendant inclusion and deduplication, `#`
  region markers, `chromosome`/`polypeptide` exclusion, default
  `<stem>.overlapping.gxf` and directory-derived outputs, Result/Log
  reporting, file choosers, drop targets and Result/Log tabs.
- **GXF Quick Diagnosis** is ported end-to-end: GFF3/GTF detection, GTF
  grouping conversion, CDS phase validation with forward/reverse coordinate
  ordering, CDS length and UTR-fraction checks with the 50% relaxation rule,
  short problem labels, stable issue ordering, a `#Found totally N ...`
  diagnosis table, default `<stem>.diagnosis.xls` and directory-derived
  outputs, Result/Log reporting, file choosers, drop targets and Result/Log
  tabs. The optional CPC2 coding-potential step remains unavailable, matching
  the Python page.
- **GXF mRNA Feature Re-calc** is ported end-to-end: GFF3/GTF detection, GTF
  grouping conversion, exon-like feature detection, synthesized `Recall` mRNA
  records spanning each group, copied/merged `gene_id`/`gene_name` attributes,
  self-parent `-mRNA` IDs, existing-ID collision filtering, skipped ID-less
  record warnings, normalized GFF3 output with a header, default
  `<stem>.recalled.gff3` and directory-derived outputs, Result/Log reporting,
  file choosers, drop targets and Result/Log tabs.
- **GXF Phase Check** is ported end-to-end: GFF3/GTF detection and grouping
  conversion, strand-aware CDS phase validation/correction, valid/corrected/
  invalid-length partitioning, corrected and problematic GFF3/GTF outputs,
  generated reports with summary statistics and details, problematic-ID
  summary files, output-directory selection/defaulting, Result/Log reporting,
  file choosers, drop targets and Result/Log tabs. It also reproduces the
  Python no-CDS `division by zero` behavior. The report timestamp is captured
  when the report is written, like Python.
- **GXF Fix** is ported end-to-end: the full staged TBtools GXF Fix pipeline
  (position sorting, circular/duplicate ID checks, repeated-prefix removal,
  gene-feature cleanup, mRNA recall, UTR/exon/gene completion, duplicate-ID
  suffixing, dangling-mRNA split files, CDS phase correction/problem files, and
  pretty sorting with Java HashSet bucket-order emulation). It writes
  `<stem>.fixed.gff3`, phase extra files, optional dangling output, live stage
  logs, Result/Log reporting, file choosers, drop targets and Result/Log tabs.
- **GXF Stat** is ported end-to-end: it runs the GXF Fix pipeline and writes
  the per-mRNA 14-column statistics table (gene/mRNA/exon/intron/CDS/UTR ranges
  and counts), chromosome/gene/mRNA summary counts, default and
  directory-derived output paths, live Fix stage logs, Result/Log reporting,
  file choosers, drop targets and Result/Log tabs. Per-gene mRNA rows use
  deterministic first-seen order because the Python `set` iteration order
  varies with the process hash seed.
- **GXF Cat** is ported end-to-end: it Fixes each input, suffixes duplicate
  IDs per file with `.dupflag.N`, merges non-conflicting records, detects
  cross-file overlapping regions on each chromosome, and writes each conflict
  region to `<prefix>.<chr>.<start>.<end>` with `DupSource` attributes. It
  supports default/directory output and conflict-prefix handling, add/drop
  input lists, Result/Log reporting and live stage logs.
- **GXF Split** is ported end-to-end: Fix the input, keep transcript/exon/CDS
  features, drop `TBtools`-sourced records, emit attributes in original input
  order, expand multi-`Parent` records, group overlapping regions, and roll
  groups into `<prefix>.split.N.gxf` files. It reproduces the Python
  original-order reader, the dropped final record, the empty trailing
  file/rollover behavior, GTF conversion, and the UI default `<stem>.split`
  prefix (so default files are `<stem>.split.split.N.gxf`), and normalizes
  coordinate integers with Python `int()` semantics.
- **GXF Patch** is ported end-to-end: Fix both inputs, merge their overlap
  groups, emit novel/delete/patch markers with local timestamps, write
  conflict-patch blocks with the TBtools glued-marker quirk, and run the
  duplicate-ID conflict pass with parent propagation. It produces the main
  headerless output plus `.region.deleted.gff3`,
  `.region.conflict.patch.gff3` and `.region.conflict.ID.gff3`, plus the
  dropped-final-record quirks, GTF support, default output paths, live logs,
  Result/Log tabs, choosers, and drop targets. Coordinates are normalized with
  Python `int()` semantics before output.
- **GXF Genome Match Test** is ported end-to-end: file/paste inputs for both
  GXF and genome FASTA, automatic field-order detection/swapping, exact match
  verdicts, normalized-ID examples, genome-only/GXF-only differences,
  coordinate overrun and malformed/invalid line diagnostics, duplicate genome
  IDs, and the exact Python report text. Unicode decimal digit IDs are
  normalized through their integer value.
- **GXF Gene Position & Info. Extract** is ported end-to-end: the
  `gxf_sequences_extract`-style local GFF3/GTF reader and GTF conversion,
  case-insensitive full-feature target matching, mRNA/transcript rows with
  `;;;` attribute joins and `<ID>-NA` fillers, target-parent fallback rows,
  chromosome maximum-endpoint tables, preview-buffer truncation behavior,
  optional output files, directory-derived names, overwrite/same-path
  validation, default target output, and warnings/notes. Target Feature uses
  the shared Python-compatible regex wrapper.
- **GXF Sequences Extract** is ported end-to-end: the native GFF3/GTF reader
  and feature/attribute discovery, the Initialize step with dynamic Feature
  Tag/Feature ID dropdowns and annotation-change invalidation, feature grouping
  by ID, max/min feature-count filters, upstream/downstream flanks with
  lowercase and N padding, reverse-strand ordering and reverse complementation,
  TBtools headers with interval/attribute/Location fields, optional output
  files, directory-derived names, overwrite protection, and the 1,000,000
  character Result-preview truncation warning. Invalid UTF-8 bytes in the
  genome FASTA are ignored like Python's `errors="ignore"`, and the save
  dialog title matches Python.
- **GXF Re-build from Sequences** is ported end-to-end: the TBtools
  `BatchGffReconstructor` chaining/extension algorithm over LOSAT's in-process
  `blastn` API and typed HSPs (no BLAST+ executables or `makeblastdb`),
  including first-hit strand voting, search-range grouping, internal-gap
  search, 5'/3' extension behavior and its quirks, TBtools-format exon records,
  no-good ID reporting, inline or file outputs, directory-derived names,
  validation and live worker logs. Startup log lines mirror Python's wording
  even though the search runs in-process.
- **GXF Representative mRNA ID Select** is ported end-to-end: GFF3/GTF
  detection and GTF-to-GFF attribute conversion, case-insensitive full-feature
  target patterns, per-gene summed target-length comparison with stable
  first-seen tie handling, `#TBtools#` ID stripping, parent-key fallback with
  first-warning reporting, no-valid-parent rows, default/directory/explicit
  output paths, and the exact result/log summaries. Target patterns use the
  shared Python-compatible regex wrapper.
- **Representative GXF Obtain** is ported end-to-end: it reuses the
  representative-ID selection, keeps original GFF3/GTF lines for representative
  mRNAs, target-feature records, attaching-feature records (disabled when the
  pattern is blank or equals the target pattern), and representative gene
  records, with default/directory/explicit output paths, exact result/log
  summaries, and target/attach pattern validation. Patterns use the shared
  Python-compatible regex wrapper.
- **Gene Density Profile** is ported end-to-end: representative-GXF selection
  followed by midpoint floor-binning of representative mRNAs, no-length-file
  first-seen unsorted bin output and chromosome span tracking, optional
  chromosome-length files with per-chromosome maximum lengths and ascending
  bins (including the extra end bin), zero-valued bins, Python float count
  formatting, default/directory/explicit outputs, and exact result/log
  summaries. CR-only and mixed line endings are accepted.
- **GXF Struct. Anno. Compare** is ported end-to-end: GFF3/gzip inputs,
  gene-scope and overlap-mode filtering, interval overlap metrics, gene
  pairing with bridge pruning and locus resolution, split/merge/complex/novel/
  deleted events, structural-change classification, change-log/summary/BED/
  curation CSV outputs, default/directory output paths, run-name inference,
  numeric validation and exact result/log summaries. Visualization figures
  are intentionally omitted. CR-only and mixed line endings are accepted.
- **BLAST Query vs Subject** is ported end-to-end through LOSAT's in-process
  database and search API (no BLAST+ command execution): FASTA/FastQ files or
  pasted sequences, record-wise type detection and `blastn`/`blastp`/`blastx`/
  `tblastn` selection, all-CPU threads capped at 16, shared 1e-5/500/250
  defaults, output base/suffix handling, XML-to-tabular and XML-to-JSON
  conversion, FASTA extraction, 500-line result previews and exact
  logging/error paths. LOSAT's XML carries its own version string and the
  Result text omits the BLAST+ command list. The Stop button remains disabled
  because the LOSAT search call cannot be cancelled mid-search.
- **BLASTXML to Table** is ported end-to-end: input file/drop handling,
  automatic `<input_stem>_blast.tsv` output next to the input, explicit and
  directory output fallbacks, the 14-column BLAST tabular conversion, exact
  log/result/preview text and worker error handling. The shared BLAST XML
  converter also implements the backend's TBtools self-defined (`tb`) and
  summary modes, including Java double formatting and Java HashMap word order.
- **Reciprocal BLAST** is ported end-to-end through LOSAT's in-process
  database/search API: forward and reverse searches with `-parse_seqids`
  database IDs, TBtools self-defined tables, reciprocal filtering by minimum
  identity, minimum weighted coverage and retained best hits, the five output
  files, default `.reciprocal` prefix, exact result/log summaries and the
  no-hit failure message. The Use DIAMOND checkbox runs external
  `diamond makedb`/`blastp` XML searches for protein inputs and uses Diamond
  hit IDs for reciprocal lookups; nucleotide inputs remain on BLAST. The Stop
  button remains disabled because LOSAT cannot cancel a running search.
- **The Best ID Converter** is ported end-to-end: the fixed reciprocal run
  with five retained hits, mapping-table quality classification
  (Excellent/Good/Average/Fair/Poor), header-ordered ID-converted output,
  default `.bestID` prefix and exact result/log text. It shares the Reciprocal
  BLAST backend, including its DIAMOND option; Stop remains disabled.
- **Regions Between Two Genomes** is ported end-to-end with LOSAT's in-process
  per-region searches: TBtools-compatible `.TBtools.fa`/`.fai` genome indexes,
  indexed 0-based end-exclusive extraction (reverse complements when start >
  end), `blastn`/`tblastx` selection, tab6 rows with region offsets added to
  columns 7-10, short-region warnings, default `<genome_a_stem>.regions.blast.txt`
  output, exact result/log text and the 500-line preview.
- **Quick Protein Anno** is ported end-to-end: it runs external Diamond
  `blastp` when a Diamond executable is available (the Windows portable
  artifact supplies the adjacent copy), and falls back to LOSAT's in-process
  `blastp` when none is found. The intermediate `<output>.xml` is retained,
  the summary table uses DIAMOND-compatible hit definitions (the record ID is
  removed from each definition), and the e-value 0.001, user hit limit,
  default `.proteinAnno.xls` output, result/log text and 500-line preview are
  preserved.
- **Quick Gene Family Identification** is ported end-to-end with LOSAT's
  in-process `blastp`: `<db>.s2s` self-BLAST cache and `.finished` marker,
  FASTA ID simplification, auto-fill membership expansion with standard global
  BLOSUM62 affine-gap alignment via `bio` 4.2.2 and rounded percentages,
  `<prefix>.q2s.tab.xls`/`.final.IDset.txt`/`.final.Seq.fasta` outputs,
  default `.geneFamily` prefix, result/log text and 500-line preview. The
  shared FASTA index helpers live in `src/pages/fasta_index.rs` and the
  protein-alignment helpers in `src/pages/protein_align.rs`. The Use DIAMOND
  checkbox switches both protein searches to external `diamond blastp`
  (tabular output); the default remains in-process BLASTP.
- **e-Genome Walking / e-RACE** is ported end-to-end with LOSAT's in-process
  `blastn` and `makeblastdb`: reads-database creation/reuse (`.nhr` detection),
  FASTA/FASTQ read handling and FASTQ conversion, deterministic longest-extension
  selection with the Python identity/coverage/mismatch filters, default
  `<reads_stem>.walkDB` directory and `extended_sequence.fa` output, exact
  result step list/final sequence/preview text and worker errors.
- **BLASTXML Visualization** (Alignment View, Dot-plot, Imitate NCBI-Web Plot
  and Pileup Graph) is ported end-to-end with Cairo rendering instead of
  matplotlib: PNG/SVG/PDF checkboxes, the split output base with live suffix
  validation and `<input>_alignment`/`<input>_plot` defaults, non-negative
  Hits-per-query/Max-HSPs validation, all four figures, separate files under
  `<base>_separated/` (per query, query-target pair or first-query hit),
  merged/separated output logs and result text, system-viewer opening and
  worker errors. The shared `alignment_view` text helper is also ported with
  Python's 60-column blocks. The UI pages have no Query/Hit filter entries, so
  the first query/hit is used exactly like the Python controller.
- **Remote BLAST (via Web)** is ported end-to-end: FASTA parsing and
  per-record sequence-type detection, automatic program/database fixing and
  mode locking (blastn/nt, blastp/nr, blastx/nr, tblastn/nt, tblastx/nt),
  NCBI URL API submit/poll/fetch with retries, HTML/JSON/XML error-page checks,
  per-record result concatenation plus `<output>.log`, unique default output
  names, a queued task list with live per-task logs, task result previews,
  duplicate-output refusal, queued/finished task removal and context-menu
  cancel/remove/show actions. HTTPS calls use the system `curl` executable;
  `GNTOOLS_REMOTE_BLAST_CURL` can point the app at an alternate curl binary
  (the headless test uses a stub script).
- **Blast Zone** is ported end-to-end: flat `db_groups.json` config and
  `config.json` `blast_db_dir` (default `~/.config/tbtools/blast_dbs`,
  `GNTOOLS_BLAST_DB_DIR` override), grouped database tree with checkbox
  selection, context menus and group drag-and-drop, FASTA/FastQ
  creation/rename/delete, auto BLAST mode detection, default
  output naming, suffix and per-database suffix previews, merged or
  per-database Tabular/XML/JSON/Fasta-extract outputs, a tree-pipeline Stop
  control for the external Modeltest-NG/RAxML-NG stages and live logs/results.
  Database creation and searches run in-process
  through LOSAT (`run_makeblastdb`/`run_collect`); the BLAST Stop button is
  disabled because that call cannot be cancelled. The tree pipeline uses the
  in-process `mmft` and `mafft-rs` crates for sequence extraction and
  alignment, then runs `modeltest-ng` and `raxml-ng`
  (`GNTOOLS_ZONE_TREE_TOOL_DIR` override), picks the best model,
  deduplicates/translate reference sequences, streams RAxML logs/bootstrap
  progress and unlocks visualization from the
  `.raxml.support` file. `blast_tree.rs` renders the Newick tree as a 300-dpi
  Cairo PNG with midpoint rooting, ladderize and bootstrap colours/legend.
  The Windows portable artifact also includes `modeltest-ng.exe` and
  `raxml-ng.exe`, compiled from pinned upstream sources; user-provided copies
  beside `gntools.exe` or selected with `GNTOOLS_ZONE_TREE_TOOL_DIR` still
  take precedence.
  An ignored live test
  (`pages::blast_zone::tests::live_tree_pipeline_uses_mmft_mafft_modeltest_raxml`,
  run with `--ignored`) exercises the full synthetic database/BLAST/tree
  pipeline with real Modeltest-NG and RAxML-NG when installed.
- **Simple MSA Viewer** is ported end-to-end: equal-length aligned FASTA
  parsing with Python's empty-header fallback and error messages, automatic
  DNA/protein detection, 150-dpi Cairo block rendering with colour/fill/ID and
  title controls, default `MSAView.png` behaviour (plus `.png` suffix
  completion), drag-and-drop file entries, background logs, and the same
  Result/Error text as Python.
- **Table Column Unique** is ported end-to-end: file/paste input, configurable
  regex separator, header/comment handling, stable frequency sorting, optional
  frequency counts, short-line logs, optional output file, and Result/Log tabs.
  Regex separators use the shared Python-compatible regex wrapper.
- **Table Collapse** is ported end-to-end: file input, regex separator,
  header/comment handling, duplicate-row merging with `;` joins, remove
  empty/duplicate and retain-first options, NA filling, short-line logs,
  optional output file, and Result/Log tabs.
- **Table Column Collapse** is ported end-to-end: sample-to-group maps,
  duplicate map lines, Mean/Sum/Max/Min/Var/Std aggregation with the Python
  NaN and variance quirks, Java HashSet sample order, JDK-style numeric output,
  optional output file, and Result/Log tabs.
- **Trans Value Sum** is ported end-to-end: transcript-to-gene maps, duplicate
  map lines, last-row-wins transcript values, extra-column ignoring, Java
  HashSet transcript order, missing-transcript warnings, JDK-style numeric
  output, optional output file, and Result/Log tabs.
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
- **Tissue Specificity Index (TAU) Calc** is ported end-to-end: expression
  matrix file input, per-row TAU, preferred-sample selection, invalid-value
  logs, JDK 17 `Double.toString` output, optional output file, and Result/Log
  tabs.
- **Genbank Info. Extract** is ported end-to-end: plain/gzip GenBank flat
  files, 18-column metadata rows, source/FEATURES qualifier extraction,
  TBtools-compatible multi-line and terminator quirks, optional output file,
  and Result/Log tabs. It uses a direct parser to preserve those quirks rather
  than Biopython-style record normalization.
- **Table Transposition** is ported end-to-end: comment/blank skipping,
  configurable regex input separator, configurable output separator, ragged
  rows, Java `String.split` trailing-empty semantics, the multi-character
  output-separator trim quirk, directory-output `<stem>.transposed.xls`
  fallback, optional output file, and Result/Log tabs.
- **Pretty Table** is ported end-to-end: file or pasted input, regex input
  separator, escaped `\t`/`\r`/`\n` output separators, optional column limit
  and from-last splitting, regex capture-group `null` cells, optional output
  file, and Result/Log tabs.
- **Batch String Replace** is ported end-to-end: ordered
  `pattern<TAB>replacement` rules, full-word wrapping, Java-style `$0`/`$n`
  backreferences and backslash escapes, skipped unusable map lines, plain text
  input, optional output file, and Result/Log tabs.
- **Text Block Extract** is ported end-to-end: block-flag regex splitting,
  header retention, case-sensitive/insensitive contain and match modes,
  extract/filter selection, optional output file, and Result/Log tabs.
  Case-sensitive contain/match compare literal IDs; case-insensitive modes
  compile IDs as regexes and skip invalid ones.
- **Expression Calculate (RPKM/FPKM/TPM)** is ported end-to-end: counts and
  gene-length tables, RPKM/FPKM and TPM normalisation, missing/zero-length
  skips, default `Expression_Normalized.tab` output, directory-output
  fallback, JDK double formatting, and Result/Log summaries.
- **Expression Correlation Calc** is ported end-to-end: Pearson correlation
  matrices of sample columns, Python-compatible NaN handling, Java/TBtools
  four-decimal formatting, default `CorrelationMatrix.tab` output and
  directory fallback, 100k-character result preview, and Result/Log tabs.
- **Expression Plot** is ported end-to-end: matrix header/row parsing with
  Python-compatible errors, optional gene-list matching with unknown-ID logs,
  max-gene truncation, tab20 multi-line Cairo PNG rendering with markers,
  rotated sample labels, an outside legend and title, default
  `ExpressionPlot.png` output with suffix completion, drag-and-drop entries,
  and the same Result/Log text as Python.
- **Volcano Plot** is ported end-to-end: tab-separated gene/fold-change/p-value
  parsing with Python-compatible column validation errors, optional log2 FC and
  -log10 p-value axes, cutoff classification, top-significance labels, alpha
  scatter groups with dashed cutoff lines, a collision-aware inside legend,
  150-dpi Cairo PNG rendering, default `VolcanoPlot.png` output, drag-and-drop
  entries, and the same Result/Log text as Python. The complete UI now lives at
  the active `graphics/omic_data_viz/volcano_plot.ui` page path.
- **DEGs Dist Plot** is ported end-to-end: comparison/up/down table parsing
  with physical-line short/non-numeric skip logs, Python `%`-format value
  labels with fallback on invalid formats, grouped red/blue bars, rotated
  comparison labels, Matplotlib-compatible sticky-zero y limits, variable
  figure sizing, a collision-aware legend, default `DEGsDistPlot.png` output,
  drag-and-drop entries, and the same Result/Log totals as Python.
- **ColorPicker** is ported end-to-end: a GTK colour dialog updates the HEX,
  0-255 RGB and 0-1 RGB fields and Result text live, and both Copy buttons
  write the value to the clipboard and log the copy; the initial colour is
  black.
- **Discrete Color Scheme Generator** is ported end-to-end: tab-delimited rows
  receive a golden-angle HSV palette colour per unique value in the selected
  column, with universal-newline handling, short-line skip logs, default
  `<input>_colored.tsv` output, a 100k-character result preview, drag-and-drop
  entries, and Result/Log tabs.
- **SeqLogo** is ported end-to-end: equal-length FASTA alignments are parsed
  with Python-compatible whitespace and newline handling, DNA is detected from
  the A/C/G/T/U/N/X alphabet, per-column information content stacks sorted
  letters with the DNA or protein palette, and a 150-dpi Cairo PNG uses the
  Matplotlib-compatible figure width, axes, title and Position/Bits labels.
  Default `SeqLogo.png` output, suffix completion, molecule selection, logs and
  Result/Log text match the Python page.
- **Browse Matrix (Design Matrix Explorer)** is ported end-to-end: plain or
  gzipped tables stream through Python universal-newline handling, the first
  non-skipped row is kept as a header, regex separators (default `\t`) split up
  to 40 columns, cells are code-point aligned with trailing whitespace trimmed,
  and Previous/Next re-read one page at a time with the same logs and result
  text.
- **Grouped Distribution Plot** is ported end-to-end: plain or gzipped
  two-column tables support headers, comments and input/alphabetical group
  ordering; Bar, Box, Violin and Swarm plots use Python-compatible means,
  sample SD, SEM, Tukey box statistics and Scott-rule KDEs, with Sem/Sd error
  bars, matplotlib-like 150-dpi figure sizing, default
  `GroupedDistribution.png` output, suffix completion and the same logs and
  result text as Python.
- **Prepare TGA Info. Files** is ported end-to-end: TGA images are decoded
  with GdkPixbuf, unique colours are collected in Python's column-then-row
  first-seen order, the `#Sample<TAB>ColorCode` table rows use the same
  empty-sample prefix, and a 150-dpi Cairo swatch preview lists each RGB
  value. Default `ColorCode.tab.xls` and `ColorCode.png` outputs, directory
  handling, drag-and-drop entries and Result/Log text match the Python page.
- **eFP Browser** is ported end-to-end: sample-colour and expression tables
  use Python-compatible row validation, gene listing, and automatic or
  explicit legend ranges; matched TGA pixels are recoloured through the
  low/mid/high gradient, non-matching pixels remain untouched, and the page
  writes both the recoloured PNG and a Cairo legend as
  `<output>.legend.png`, with the same Result/Log text as Python.
- **Multiple eFP Browser** is ported end-to-end: optional gene lists skip
  unknown names, each selected gene gets its own TGA recolouring and
  `<gene>_eFP.png` file, and a 150-dpi Cairo contact sheet places up to three
  images per row with per-gene ranges and a shared legend. Default
  `eFP_Images` output folders, recursive folder creation, logs and Result text follow
  the Python page.
- **Parse MAST XML File** is ported end-to-end: MAST XML sequence hits and
  motif records are read with `roxmltree`, the motif-region and sequence/motif
  tables use the same headers, column order and `Motif-<idx>` names as Python,
  and default `<stem>_MotifRegion.tab`/`<stem>_SequenceInfo.tab` outputs,
  directory handling, root-tag warnings and Result/Log text are preserved.
- **Simple PlantCARE Classify** is ported end-to-end: every input line keeps
  its original text and receives a category/sub-category from the bundled
  TBtools description map, with `NA/NA` for unknown or short rows. Default
  `PlantCARE_Classified.tab` outputs, universal-newline handling, row counts,
  logs and Result text follow the Python page.
- **Basic Biosequence View** is ported end-to-end: FASTA or length tables,
  domain lists, renaming maps and Newick ordering feed Cairo sequence tracks
  with rounded/rectangular domain boxes, optional gradient lines, labels and a
  legend. Default `BiosequenceView.png` output, suffix completion, truncation
  logs and Result text follow the Python page.
- **Visualize Domain Pattern (from NCBI Batch-CDD)** is ported end-to-end:
  protein FASTA lengths, Batch-CDD concise hit tables, optional short-name
  filtering and `Keep All Sequences` control the Cairo domain-track figure.
  Default `CDDDomainPattern.png` output, sequence/domain counts, logs and
  Result text match the Python page.
- **Visualize Pfam Result (from InterPro Web)** is ported end-to-end:
  InterProScan TSV rows use Python-compatible column/coordinate validation,
  description fallbacks and optional signature filtering, with the shared
  Cairo domain-track renderer and default `InterProPfamPattern.png` output.
- **Visualize Gene Structure (from GTF/GFF3 File)** is ported end-to-end:
  GFF3/GTF transcript models, exon records, strand arrows and transcript
  labels draw as Cairo transcript rows, with gene/transcript filtering,
  positive max-gene limits and default `GeneStructure.png` output.
- **Gene Structure View (Advanced)** is ported end-to-end: gene-grouped
  transcript models include exon numbers, minus-strand intron arrows,
  remapped protein-domain boxes/labels, renaming maps and Newick gene order.
  Default `GeneStructureAdvanced.png` output, truncation logs and Result text
  follow the Python page.
- **Visualize Motif Pattern (from meme.xml/mast.xml(MEME suite))** is ported
  end-to-end: MAST hit segments and MEME scanned-site summaries with p-value
  filtering are parsed from XML and drawn as motif boxes on sequence rows.
  Optional motif numbers/sequence names, title and max-motif filtering,
  default `MotifPattern.png` output, logs and Result text follow the Python
  page.
- **Gene Location Visualize (Basic)** is ported end-to-end: chromosome bars,
  gene ticks, rotated gene labels, optional header and labels, default
  `GeneLocation.png` output, logs and Result text follow the Python page.
- **Circle Gene View** draws chromosome wedges and gene ticks on a circular
  ideogram from the same gene table, with optional labels and title, default
  `CircleGeneView.png` output, and Python-compatible logs/Result text.
- **Gene Location Visualize from GTF/GFF** reads gene, mRNA or both feature
  levels from GFF3/GTF annotations, draws coloured feature intervals and
  labels, and keeps the `Gene` / `mRNA` / `Both` dropdown, default
  `GeneLocationGXF.png` output, logs and Result text.
- **Gene Location Visualize (Advanced)** draws chromosome bars with coloured
  triangular gene markers, optional chromosome lengths, gene colour maps,
  curved gene links and chromosome heat strips; it retains the optional-file
  validation, default `GeneLocationAdvanced.png` output, counts and logs.
- **Basic Circos** draws circular chromosomes, radial feature marks and
  optional curved links with adjustable chrome gap, default `BasicCircos.png`
  output and Python-compatible malformed-line logs/Result text.
- **Map Genes on Genome from Sequence Files** runs the project's in-process
  LOSAT `blastn` search, keeps the best hit per query, writes the optional
  TSV table, and draws the chromosome map with gene labels. Default
  `GenesOnGenome.png` output, the table preview and Result/Log text follow the
  Python page.
- **Advanced Circos** is a new page with no Python reference: chromosome
  lengths from a table, optional numeric tracks from a file or pasted TSV,
  feature intervals, interior links, adjustable gap, optional feature labels
  and title, and 150-dpi Cairo rendering with default `AdvancedCircos.png`
  output.
- **PPI Predict** transfers a protein interaction network through reciprocal
  BLAST, confidence tiers and prediction pairing. Default
  `out.PPI.prediction.tab` output, per-step logs and Result/Log text follow
  the Python page.
- **Genome Length Filter** reads FASTA from a file or pasted text, lists and
  logs sequence lengths, filters at the minimum length, and can write a
  filtered GXF beside the filtered FASTA. Default `LengthFiltered.fasta`
  output and Result/Log text follow the Python page.
- **Genome Analysis Init** standardises a genome FASTA and GFF3/GTF
  annotation into prefixed genome, CDS and protein FASTA files plus a
  representative GFF3, with optional ID prefixing and Python-compatible
  output naming and logs.
- **Quick Run MCScanX Wrapper** runs MCScanX on a merged BLAST table and
  merged simplified GFF and copies the generated `.collinearity` (and HTML)
  outputs to the chosen output directory. It uses `GNTOOLS_MCSCANX`, the
  bundled Windows MCScanX-rs copy, or `MCScanX`/`mcscanx-rs` on PATH.
- **One Step MCScanX** extracts prefixed genome, CDS, protein FASTA and
  simplified GFF files for two species, runs BLASTP, then invokes the external
  MCScanX engine (`GNTOOLS_MCSCANX`, the bundled Windows MCScanX-rs copy, or
  `MCScanX`/`mcscanx-rs` on PATH).
- **Dual Systemy Plot for MCscanX** draws two genome layouts with chromosome
  blocks and collinear arcs, optional gene labels and highlights, and default
  `DualSynteny.png` output.
- **Text Merge for MCScanX** merges plain-text and GXF-derived tables or
  filters collinear blocks by minimum block size, with default
  `MergedMCScanX.txt` output.
- **Multiple Synteny Plot** stacks genome layouts with chromosome blocks and
  arcs for syntenic gene pairs, supports optional layout and highlight files,
  and defaults to `MultipleSynteny.png`.
- **Text Transformat for Micro-Synteny View** converts gene-pair or BLAST
  tabular tables into the linked-region format consumed by the micro-synteny
  viewer, defaulting to `LinkedRegion.txt`.
- **Multiple Micro-synteny View** draws each linked region pair as two gene
  tracks joined by shaded synteny bands, with optional gene labels and
  default `MicroSyntenyView.png` output.
- **Unlimited Synteny Plot for MCScanX** renders selected gene micro-synteny
  panels with gene arrows per genome and links between collinear pairs,
  defaulting to `UnlimitedSynteny.png`.
- **Find Gene Block Evolutionary Path by Gene Pairs** walks collinear pairs
  from a query region through successive genomes and draws the blocks reached
  on each layer, with default `SyntenyPath.png` output.
- **Pseudo Synteny Gene Block** mines a homologous block around a query gene
  by running in-process LOSAT `blastn` against a temporary subject genome
  database, then draws query/subject gene boxes and links with default
  `PseudoSyntenyBlock.png` output.
- **Genome Gene Dotplot** plots gene pairs at gene-rank coordinates with
  configurable value/top thresholds, highlighting, deduplication and title,
  defaulting to `GenomeGeneDotplot.png`.
- **PAF Viz** draws a PAF dot-plot overview with cumulative query/target
  chromosome layout, minimum alignment filtering, strand colours, sorting,
  deterministic palettes and default `PAFViz.png` output.
- **PAF Ref. Cov Calc** computes per-reference base coverage from minimap2
  PAF CIGAR strings, merging intervals per reference, and defaults to
  `PafRefCoverage.tab`.
- **GFA Viz** draws GFA segments and directed links as labelled boxes with
  arrowed arcs, Python-compatible BFS ordering and wrapping, and default
  `GFAViz.png` output.
- **HeatMap** is ported end-to-end: the shared Python-compatible matrix reader,
  optional population-std per-row z-score scaling, Viridis/RdBu/Coolwarm/
  YlGnBu/Magma colormaps matching Matplotlib samples, nearest-neighbour Cairo
  cells with row/column labels, a colorbar with label/value-tick formatting,
  variable figure sizing, default `HeatMap.png` output with suffix completion,
  drag-and-drop entries, and the same Result/Log summaries as Python.
- **Basic PCA Analysis** is ported end-to-end: optional row/column-name modes,
  population-std scaling and feature centring, a Jacobi eigendecomposition of
  the sample Gram matrix, PC1/PC2 explained-variance percentages matching
  NumPy, white-edged scatter markers, sample labels, zero lines, 150-dpi Cairo
  rendering, default `PCAplot.png` output, drag-and-drop entries and the same
  Result/Log text. Component signs are canonicalised by making each
  component's largest-magnitude sample score positive, so a component may be
  mirrored compared with NumPy's LAPACK SVD.
- **Cubic HeatMap** is ported end-to-end: optional row/column arrangement files
  with Python's first-column/last-row duplicate rules, missing-arranged-name
  log messages, the shared Viridis nearest-neighbour heatmap renderer with a
  #333333/1.2 border and 26-inch height cap, default `CubicHeatMap.png` output
  with suffix completion, drag-and-drop entries, and the same Result/Log text
  as Python.
- **Layout Heatmap** is ported end-to-end: sample-grid layout rows become
  separate strips with gap cells, optional old→new renaming, missing-sample
  logs and one shared Viridis scale; the tight-cropped Cairo figure repeats
  gene labels, uses an optional title and a shared colorbar, defaults to
  `LayoutHeatMap.png`, and reports the same Result/Log summaries as Python.
- **Simple Tree View** is ported end-to-end: Newick parsing with comments,
  quoted labels and unnamed leaves; Biopython-compatible ladderization and
  branch/unit depths; rectangular phylograms and cladograms with leaf labels,
  an optional title, x-axis labels and 150-dpi Cairo rendering; default
  `SimpleTree.png` output, suffix completion, drag-and-drop entries and the
  same Result/Log text. The current Python source passes the obsolete
  singular `unit_branch_length` keyword to Biopython, so its cladogram and
  branchless fallback paths fail; the Rust port implements the intended
  unit-branch behavior for those modes.
- **Unrooted Tree Viz** is ported end-to-end: it reuses the shared Newick
  parser and ladderizer, assigns Biopython-compatible radial angular sectors
  from leaf counts, supports branch-length and unit-depth modes, draws leaf
  labels on the outward-facing side, fits an equal-aspect 8×8-inch figure and
  crops it, defaults to `UnrootedTree.png`, and reports the same Result/Log
  summaries. The Python source has the same obsolete `unit_branch_length`
  keyword, so its radial cladogram and branchless fallback fail; the Rust port
  renders them.
- **Newick SubTree** is ported end-to-end: the shared parser now retains
  numeric internal labels as confidence, matching Biopython; exact and
  substring taxon matching prune unmatched leaves, single-child nodes are
  collapsed with summed branch lengths and transferred names, and output uses
  Python `:g` formatting with root lengths omitted. It defaults to
  `SubTree.nwk`, preserves `.newick`/`.tree`/`.txt` suffixes, supports
  drag-and-drop inputs, and reproduces the Result/Log text including the
  emitted Newick.
- **UpSet Plot (Up to Any Sets)** is ported end-to-end: `#`/`>` set sections
  are parsed with duplicate-set merging and empty headings ignored without
  changing the current set; IDs are counted by exact membership, filtered by
  minimum set size, sorted by count then intersection key, and limited by the
  maximum-intersection setting. The Cairo renderer draws the bar chart, count
  labels, axes and dot matrix with the original colors in a full-size figure,
  defaults to `UpSetPlot.png`, supports drag-and-drop inputs, and reproduces
  Result/Log text. The shared UI was moved from the stale
  `graphics/upset_plot_up_to_any_sets.ui` path to the active
  `graphics/venn_and_upset_plot/upset_plot_up_to_any_sets.ui` path, replacing
  the stub so both apps can load the page.
- **UpSet Plot (Batch)** is ported end-to-end: paths are read from a list file
  or pasted text with blank/comment skipping, each file becomes a set named
  by its basename, duplicate names keep the last file, per-file ID counts and
  duplicate warnings are logged, and sorted IDs are written to a temporary
  `#Set` file that is cleaned up after the regular UpSet renderer runs. It
  defaults to `UpSetBatch.png`, supports drag-and-drop list/output entries,
  and reproduces the Result/Log text.
- **Venn (Up to Six Sets)** is ported end-to-end: shared `#`/`>` set parsing,
  circles for two and three sets, the tuned four-ellipse layout for four sets,
  320×320 raster region centroids, 80-pass label repulsion, matching palette
  fills/outlines, centered region counts on rounded white boxes, a centered
  title, default `VennDiagram.png` output, suffix completion, drag-and-drop
  entries and Result/Log text. Like the Python source, five or more sets are
  rejected with an error pointing to UpSet Plot despite the menu title.
- **Simple HMM Search** is ported end-to-end on the new Others-root page:
  protein FASTA, Pfam ID list, Pfam-A.hmm and output table inputs. HMMER3
  records are streamed and filtered by NAME/ACC/DESC before parsing, the
  selected models are searched in-process with `hmmer-pure-rs` 0.8.1 using
  HMMER 3.4 defaults, and the output is the crate's Pfam-style `--pfamtblout`
  table (verified line-for-line against HMMER 3.4 on the bundled fixtures). It
  defaults to `TBtools.SimpleHMM.Result.xls` next to the protein FASTA or in a
  selected directory, supports explicit output paths, drag-and-drop entries and
  Result/Log summaries.
- **Simple Ka/Ks Calculator** is a new Rust page on the Others root (the
  archived Python menu only had an empty placeholder) that wraps the released
  `kaks` 0.1.1 CLI. It accepts native AXT alignments, a method (default NG, with
  NONE, NG, LWL, LPB, MLWL, MLPB, GY, YN, MYN, MS, MA and ALL available), an
  NCBI genetic code (tables 1-6, 9-14, 16, 21-31 and 33), an optional details
  file for MS/MA/ALL, and an optional output table. Output defaults to
  `<input stem>.kaks`; a selected details directory resolves to
  `<input stem>.kaks.details`. The CLI banner, per-pair lines and failures
  stream into the Log, while the Result tab summarizes the written table with a
  preview limited to 500 lines and 100,000 characters. `GNTOOLS_KAKS` overrides
  the executable; the Windows artifact bundles `kaks.exe`. Tests use the
  `tests/fixtures/kaks` stub and AXT fixture, plus an ignored live test against
  the release binary.
- **One Step Build a ML Tree** is ported end-to-end against TBtools'
  MUSCLE → trimAL → IQ-TREE pipeline: input FASTA, output prefix resolution,
  Auto model → MFP with optional `+R` and `+ASC`, UltraFast/Standard bootstrap,
  AUTO or numeric threads, in-process `muscle` 5.3.0 crate alignment, trimAL
  `-automated1 -fasta -keepheader` and IQ-TREE with `-redo`. Tool output is
  streamed into the Log, the final Newick is shown in Result, and the default
  prefix is `<input_stem>.MLTree` next to the input. `GNTOOLS_ML_TREE_TOOL_DIR`
  overrides the trimAL/IQ-TREE executable directory for tests or non-standard
  installations, and both `iqtree` and `iqtree3` executable names are accepted.
  The Windows portable artifact includes `trimal.exe` and `iqtree3.exe`. The
  `muscle` 5.3.0 crates.io release is yanked, so it is pinned through the
  committed `Cargo.lock`. The unused Python `tree_builder.py`
  modeltest-ng/raxml-ng helper was not followed.
- **NCBI Sequence Download (Basic)** is ported end-to-end: ID lists from
  pasted text or loaded files, inline-comment and duplicate handling, a
  100-ID cap, Fasta/GenBank `nuccore` downloads through NCBI E-utilities,
  accession-version retries, GI and free-text queries, optional output file
  and output-directory fallback (`ncbi_basic.fasta`/`ncbi_basic.gb`),
  1,000,000-character Result preview with truncation warning, per-ID Log
  messages and Result/Log tabs. It uses runtime `curl`
  (`GNTOOLS_NCBI_CURL` overrides the executable); `ncbi_email`/
  `ncbi_api_key` are read from `~/.config/tbtools/config.json` or
  `GNTOOLS_NCBI_EMAIL`/`GNTOOLS_NCBI_API_KEY`. GenBank/GenPept record IDs
  follow Biopython's VERSION → ACCESSION → LOCUS precedence; the same helper
  is used by Bulk, Smart Mixed-ID and GenBank to Fasta.
- **Bulk NCBI Sequence Download (Advanced)** is ported end-to-end: no 100-ID
  cap, `nuccore`/`protein` sequence types, Fasta/GenBank output, greedy
  free-text retry, per-ID failure logs and the
  `ncbi_advanced.fasta`/`ncbi_advanced.gb` output-directory fallback.
- **NCBI Smart Mixed-ID Fetch (Detect+Convert)** is ported end-to-end:
  GeneID, GI, accession and free-text detection, ESearch/ELink resolution
  (gene and cross-database links), a sequence file plus
  `smart_fetch_report.tsv` and `smart_fetch_audit.txt`, and an Options dialog
  for NCBI email/API key and `smart_max_records` saved in
  `~/.config/tbtools/config.json`. `GNTOOLS_SMART_MAX_RECORDS` overrides the
  per-ID record limit. Audit timestamps use local time.
- **GenBank to Fasta** is ported end-to-end: file or pasted input,
  Biopython-compatible GenBank/GenPept parsing (record ID from
  VERSION/ACCESSION/LOCUS precedence, DEFINITION without the final period,
  upper-cased ORIGIN sequence), FASTA pass-through, and
  `<input_stem>_from_genbank.fasta`/`genbank.fasta` output fallbacks.
- **Primer Check (Simple e-PCR)** is ported end-to-end: two-line or FASTA
  primer pairs, Hamming-mismatch scanning, the TBtools `>>>>>>>`/`<<<<<<<`
  product rows, no-result handling and per-pair logs.
- **Gene Family Gene Structure Error Detect** is ported end-to-end:
  GFF3/GTF CDS extraction from the genome, translation, self-DIAMOND, the
  GSAQ scorer, the GSAQ table and four side reports. It requires a `diamond`
  executable on PATH, via `GNTOOLS_DIAMOND`/`GNTOOLS_GENE_FAMILY_DIAMOND`, or as
  the Windows portable artifact's copy beside `gntools.exe`.
- **Complete/Partial ORF Predict (Single Mode)** is ported end-to-end:
  six-frame ORF search with start/stop codon toggles, a positive minimum
  peptide length, 0-based end-exclusive coordinates, partial 5'/3' markers,
  wrapped `>nt`/`>aa` blocks, 1,000,000-character Result preview and the
  exact Result/Log text.
- **Complete ORF Predict (Batch Mode)** is ported end-to-end: complete ORFs
  of at least 33 aa, longest ORF per sequence, three output files
  (`<output>`, `.Pep.fa`, `.NoORF`), `.ORF.fa` directory fallback,
  input-overwrite protection, section previews and Result/Log text.
- **Batch Translate CDS to Protein** is ported end-to-end: frame-1
  translation of complete codons, `*` stops, header preservation, trailing
  partial-codon warnings, `<input_stem>_protein.fasta` directory fallback,
  overwrite protection and 1,000,000-character Result preview.
- **Six Frame Translate** is ported end-to-end: file or pasted input, six
  ordered frame translations, a longest stop-free ORF per sequence, the
  `.LongestORF` side file, `<input_stem>.six_frame.fa` directory fallback,
  overwrite protection and 1,000,000-character Result preview.
- **GO Term Parse** is ported end-to-end: shared OBO parsing (stopping at the
  first `[Typedef]`), query2GO tab/multi-column/separator parsing with
  invalid-entry logs, ancestor propagation through `is_a`, `part_of` and
  regulation relationships with namespace roots and alternate-ID resolution,
  Java HashMap/HashSet iteration order, and the
  `<query2GO>.Parsed.Gene2Go.xls`/`.Parsed.Go2Gene.xls` tables (including the
  gene-to-GO trailing tab). Table contents and row order match the archived
  Python output on the shared fixture.
- **GO Level Count** is ported end-to-end: GO `is_a` level computation, the
  `<query2GO>.Level<N>.count.xls` table sorted by namespace and name, optional
  150-dpi Cairo log-scale bar chart (`.png`), level validation, Result/Log
  text and previews. Level counts and table rows match the Python reference.
- **GO Level Compare** is ported end-to-end: multi-file query2GO paths and
  labels, per-file ancestor parsing and level counts, the sorted
  `GOcompare.at.Level.<N>.xls` combined table, grouped Cairo bar chart,
  file/label validation and Result/Log text. Table rows and sorting match the
  Python reference.
- **GO Enrichment** is ported end-to-end: `go-basic.obo` version/status
  checking and download, OBO and query2GO parsing, hypergeometric enrichment in
  the selected namespaces with Benjamini-Hochberg adjustment, per-namespace
  tables and the merged final table, selection-file input, clean-temporary
  behavior and the full Result/Log UI.
- **GO Annotation** is ported end-to-end: FASTA/annotation output naming,
  TSV/GFF/query2GO-background output selection, bundled-SQLite database
  inspection, a built-in cancellable downloader for the eggNOG 5.0.2 core
  files, and background annotation runs that report the selected outputs. The
  built-in Rust engine runs DIAMOND and implements the protein-input
  eggNOG-mapper pipeline: embedded taxonomy/auto-scope selection, co-ortholog
  aggregation, GO evidence filtering, Preferred_name/Pfam thresholds and the
  21-column `.emapper.annotations` format. The nucleotide/CDS translation
  preprocessing is retained. `go-basic.obo` is not an eggNOG database file and
  is no longer required here.
- **Prepare GO Annotation for BiNGO in Cytoscape** writes the TBtools-compatible
  `GOanotationForBinGO.txt` directly from `query2GO.tsv`.
- **eggNOG-mapper Helper** parses the 21-column emapper annotations table and
  writes the description, GO, EC, KEGG KO, KEGG pathway and Pfam helper tables.
- **eggNOG-mapper (local)** shares the built-in eggNOG engine and database
  controls, runs DIAMOND with configurable CPU count, E-value and output
  prefix, can convert annotations to the helper tables, and supports
  cancellation.
- **Simple Enrich** ports the count-table hypergeometric enrichment and
  Benjamini-Hochberg adjustment using the TBtools/Commons Math p-value path.
- **Enrichment Bar Plot** writes a 150-dpi Cairo horizontal `-log10(P)` bar
  chart with max-term limiting, value formatting and the Normal,
  TextOnLeft and BarOnLeft layouts.
- **KEGG Enrichment Analyse** fetches pathway links and names from the KEGG REST
  service, performs hypergeometric enrichment with Benjamini-Hochberg
  adjustment and writes the sorted enrichment table.
- **KEGG Pathway Map Illustrate** parses downloaded KEGG map HTML/PNG pairs,
  paints gene values or explicit RGB colours with Cairo, and writes the
  annotated map HTML, PNGs and the Path2Gene/Gene2Path summary pages.
- **Random Item/Figure Select** is ported end-to-end: trimmed non-empty item
  lines, an 18-step animated draw, optional removal of the selected text
  (matching Python's list comprehension, so duplicate lines with the same
  text are removed together), Result/Log updates, and the existing page UI.
- **Multi. Ab1 View** and **Multi. Ab1 Align** are ported end-to-end: a shared
  ABIF reader extracts DATA9-DATA12 traces, PLOC2 base positions, PBAS2 base
  calls and the SMPL1 sample name; the view stacks four-colour traces and
  called bases, while the aligner performs affine-gap global alignments with
  free 3' overhangs and draws coloured mismatch/insertion blocks. Both pages
  accept pasted path lists or list files, honour the read limit, write 150-dpi
  Cairo PNGs, and report the same Result/Log summaries.
- **Tree Annotation** (an empty placeholder in the Python menu) is implemented
  as a Newick annotator: an optional TSV/CSV table supplies leaf and named
  internal-node annotation text with optional colours; omitted colours get a
  deterministic palette, clades get translucent background bands, leaves get
  colour chips, and node names/support values can be shown. The page supports
  branch-length or cladogram layouts, ladderization, titles, default
  `TreeAnnotation.png` output and unknown-label warnings.
- Shared GO parsing, level computation, annotation propagation, Java hash
  ordering and namespace constants live in `src/pages/go_common.rs`; Cairo
  chart rendering lives in `src/pages/go_charts.rs`.
- Shared Python-compatible FASTA and ORF logic is in
  `src/pages/fasta_id_utils.rs` and `src/pages/orf_utils.rs`.
- Shared Python-compatible numeric literal parsing (underscores only between
  digits, Unicode decimal digits, and exact arbitrary-length `BigInt`
  literals) is in `src/pages/python_numeric.rs`; GXF coordinates/counts,
  GXF comparison metrics and user-facing window/limit fields (including ORF
  minimum peptide, merge/split counts and primer mismatch limits) use those
  exact integers end to end. The Python-compatible regex wrapper is in
  `python_regex.rs` (Go/seqkit regex
  translation in `go_regex.rs`), filename stems in `python_stem.rs`, Unicode
  predicates and case mapping in `python_unicode.rs`, and file dialogs with
  Python `last_dir` behaviour in `file_chooser.rs`. Biopython-compatible
  GenBank record-ID precedence is in `src/pages/genbank_utils.rs`.
- **Simple q-PCR Summary** is ported end-to-end: first-seen sample grouping
  from sample/control Ct/gene Ct rows, skip logs for unusable rows,
  2^-ddCt mean/Stdev per sample, JDK double formatting, default
  `qPCR_Summary.tab` output and directory fallback, 100k-character result
  preview, and Result/Log tabs.
- App menu has Quit, Keyboard Shortcuts, Preferences (stdout stub) and About.
- The Python runtime is not used or required by the Rust binary.
- The built-in eggNOG engine and database downloader do not use Python,
  `emapper.py`, `download_eggnog_data.py`, or a local `sqlite3` CLI.

## Known differences from the Python app

These are documented differences, not automatically regressions: the Rust port
prioritizes correct, usable behavior over exact Python/TBtools output. Byte-level
fixtures remain useful diagnostics where convenient, but they are not a hard
requirement for porting.

- The top-level About sidebar group from the Python menu is intentionally
  removed. The app-menu About GNtools dialog remains available.
- User regex fields use a shared Python-compatible wrapper: the Rust `regex`
  fast path covers common patterns and `fancy-regex` supplies look-around,
  backreferences, conditionals and CPython `\Z`; Fasta Extract translates
  Go/seqkit ASCII Perl classes and `\Q...\E`. Engine-specific corners (for
  example Python inline ASCII/locale flags or rare Unicode case-folding
  differences) may still differ.
- Most integer fields accept arbitrary-length Python literals. GXF
  coordinates/counts, GXF comparison metrics and user-facing window/limit
  fields (including ORF minimum peptide, merge/split counts and primer
  mismatch limits) retain exact `BigInt` values through parsing, validation,
  logs and user-visible output. Bounded `i64`/`usize` conversions remain only
  where a value must index in-memory data or drive loops: sequence
  window/chunk widths, table row/column indices, NCBI smart max-record
  selection, BLAST HSP coordinates and phase fields (`0`-`2`). Out-of-range
  values may saturate only at those practical boundaries and can affect
  those operations, far beyond real data.
- Protein similarity for Quick Gene Family uses `bio` 4.2.2's standard global
  BLOSUM62 affine-gap alignment rather than TBtools' custom free-end-gap
  implementation. Identical sequences always score 100%, and alignment
  tie-breaking or terminal-gap behavior may produce different similarity
  percentages from the Python/TBtools values.
- Pages that read their input before opening outputs (for example the ORF
  batch pages and several FASTA table pages) keep existing outputs when the
  input cannot be read, where Python truncates them first. Same-path
  input/output is safe on those pages.
- GO Level Count/Compare charts are drawn with Cairo instead of matplotlib, so
  plot styling, font metrics and spacing can differ. The OBO/annotation
  parsing, levels, table contents and row ordering match the Python reference.
- Enrichment and GO charts, KEGG pathway overlays and the BiNGO formatter use
  Cairo and the native Rust engines instead of matplotlib/Pillow; layout and
  font metrics can differ. KEGG map input accepts both `mapXXXXX` and numeric
  `XXXXX` stems while writing `mapXXXXX` output names.
- Grouped Distribution Plot uses Cairo and a deterministic LCG for Swarm
  jitter instead of NumPy's PCG64, so Swarm point x-offsets differ. The plot
  types, statistics, figure sizing, colours and logs follow the Python page.
- The Super HeatMap Browser pages draw colour previews, legends and contact
  sheets with Cairo instead of Matplotlib, so font metrics, spacing and
  default tick labels can differ. TGA images are decoded with GdkPixbuf, and
  the Prepare TGA preview is always written as a PNG regardless of the chosen
  file extension.
- BioSequence Structure Illustrator graphics are drawn with Cairo instead of
  Matplotlib, so font metrics, spacing and tick styling can differ. Parsed
  coordinates, domain colours, labels and default output names follow the
  Python pages; Newick ordering uses the project's existing tree parser.
- The Show Genes on Chromosome pages use Cairo instead of Matplotlib; the
  circular views use fixed square canvases instead of Matplotlib's tight
  bounding boxes, so dimensions and outer margins can differ. Map Genes uses
  LOSAT's in-process `blastn` engine rather than external NCBI BLAST+, so
  alignment bitscores/e-values can differ while the best-hit table schema and
  plotting behavior are preserved.
- The Multi. Ab1 pages read ABIF files directly and render with Cairo instead
  of Biopython/Matplotlib, so font metrics, spacing and figure dimensions can
  differ. Alignment uses a Rust affine-gap dynamic program with the same
  match/mismatch/gap scores and free 3' overhangs; equal-scoring ties can
  resolve differently. Extremely tall alignment figures are rejected with a
  message instead of attempting a huge allocation.
- The archived Python menu only had an empty Tree Annotation placeholder. The
  Rust page introduces a focused Newick + annotation-table workflow rather
  than TBtools' config-driven TreeTreeTree page; figure metrics and clade
  styling therefore follow the Rust Cairo renderer.
- Comparative Genomics and MCScanX plot pages use Cairo instead of Matplotlib.
  Parsed data, colours, default output names, validation messages and
  Result/Log text follow the Python pages, but font metrics and outer margins
  can differ; many PNG/figure dimensions are covered by tests. The Pseudo
  Synteny page uses the in-process LOSAT `blastn` engine rather than external
  NCBI BLAST+.
- The two MCScanX wrapper pages have no Python controller reference and use
  an external executable, which runs as `MCScanX <input-stem>` in a temporary
  directory; `GNTOOLS_MCSCANX` overrides the executable. On Windows the
  portable artifact supplies MCScanX-rs as `mcscanx-rs.exe`; otherwise
  `MCScanX` and then `mcscanx-rs` are resolved from PATH. One Step uses the
  in-process LOSAT BLASTP engine instead of external BLAST+, so hits and
  resulting blocks can differ from Python. The pure-Java MCScanX menu variants
  are intentionally not included.
- The TBtools reference page titled "Simple Ka/Ks Calculator (NG)" accepts a
  CDS FASTA, a gene-pair table and optional protein sequences, then aligns the
  proteins and builds codon alignments before estimating NG Ka/Ks. The Rust
  page instead deliberately exposes the released `kaks` CLI's native AXT
  interface with its full method and genetic-code set; it is not a
  CDS/gene-pair front end. Aligned Clustal, MSF, Nexus, Phylip or PIR inputs can
  be converted with the release's companion `axtconvertor` tool. No Python
  controller existed to port for this page.
- Advanced Circos is a new Rust page without a Python counterpart, so its
  input tables, layout and rendering are Rust-defined rather than a port.
- The eggNOG annotation runtime is built into GNtools as a focused Rust port of
  the protein-input DIAMOND → eggNOG annotation path from eggNOG-mapper
  v2.1.14. No Python, `emapper.py`, `download_eggnog_data.py` or local
  `sqlite3` CLI is required. It targets eggNOG DB 5.0.2 and the default `auto`
  tax scope with `inner_narrowest` selection. HMMER, MMseqs2,
  genome/metagenome gene prediction, Pfam realignment, GFF decoration,
  ortholog reports, cache/resume modes and the eggNOG-mapper 3/DB 7 feature set
  are intentionally not included. The downloader fetches only the three
  eggNOG 5.0.2 core archives (four extracted files); `go-basic.obo` is no
  longer treated as an eggNOG database requirement. The old
  `EGGNOG_MAPPER_BIN` and `EGGNOG_DOWNLOADER_BIN` overrides are no longer
  used. The eggNOG-derived engine, downloader and taxonomy data retain upstream
  license terms; see `LICENSES/eggNOG-mapper-NOTICE.md`. KEGG enrichment and map
  downloads use curl. Without network access or DIAMOND, the affected pages
  report an error in the Log panel.

## Tests

```bash
cargo test
```

The suite covers File Line Count, File MD5Sum, Invalid Char Clean, Table Cast,
Table Append, Table Merge, Zip Utils, Zip Utils (split volumes), Fasta Extract
(Recommended), GXF ID
Prefix, GXF Rename, GXF Select, GXF Region Overlap, GXF Quick Diagnosis, GXF
mRNA Feature Re-calc, GXF Phase Check, GXF Fix, GXF Stat, GXF Cat, GXF Split,
GXF Patch, GXF Genome Match Test, GXF Gene Position & Info. Extract, GXF
Sequences Extract, GXF Re-build from Sequences, GXF Representative mRNA ID
Select, Representative GXF Obtain, Gene Density Profile, GXF Struct. Anno.
Compare, BLAST Query vs Subject, BLASTXML to Table, Reciprocal BLAST, The Best
ID Converter, Regions Between Two Genomes, Quick Protein Anno, Quick Gene
Family Identification, e-Genome Walking / e-RACE, BLASTXML Visualization,
Remote BLAST (via Web), Blast Zone, Simple MSA Viewer, Sequence Manipulate (Rev&Comp), Sequence Pattern
Locate, SSRminer,
Fasta Get
Representative, Fasta Stats, Fasta
Subseq (Basic), Fasta to Table Convert, Fasta Window Stat, ID Simplify, ID
Prefix, ID Rename, Merge and Split, Table Column Unique, Table Column Collapse,
Table Collapse, Table Column selection, Table Row Manipulate, Table
Transposition, Trans Value Sum, Pretty Table,
Batch String Replace, Text Block Extract, Expression Plot, Volcano Plot, DEGs
Dist Plot, ColorPicker, Discrete Color Scheme Generator, SeqLogo, Browse Matrix,
Grouped Distribution Plot, HeatMap, Basic PCA Analysis, Cubic HeatMap, Layout
Heatmap, Prepare TGA Info. Files, eFP Browser, Multiple eFP Browser, Parse MAST
XML File, Simple PlantCARE Classify, Basic Biosequence View, Simple Tree View,
Gene Location Visualize (Advanced), Gene Location Visualize from GTF/GFF, Map
Genes on Genome from Sequence Files, Gene Location Visualize (Basic), Circle
Gene View, Basic Circos, Visualize Motif Pattern (from meme.xml/mast.xml(MEME
suite)), Visualize Domain Pattern (from NCBI Batch-CDD), Unrooted Tree Viz,
Newick SubTree, UpSet Plot (Up to Any Sets), UpSet Plot (Batch), Venn (Up to
Six Sets), Visualize Pfam Result (from InterPro Web), Visualize Gene Structure
(from GTF/GFF3 File), Gene Structure View (Advanced), Simple HMM Search,
Simple Ka/Ks Calculator, NCBI Sequence Download (Basic), Bulk NCBI Sequence
Download (Advanced), NCBI Smart
Mixed-ID
Fetch, GenBank to Fasta, Primer Check (Simple e-PCR), Complete/Partial ORF
Predict (Single Mode), Complete ORF Predict (Batch Mode), Batch Translate CDS
to Protein, Six Frame Translate, GO Term Parse, GO Level Count, GO Level
Compare, GO Enrichment, GO Annotation, the BiNGO formatter, the built-in
eggNOG engine, eggNOG-mapper Helper, eggNOG-mapper (local), Simple Enrich,
Enrichment Bar Plot, KEGG
Enrichment Analyse, KEGG Pathway Map Illustrate, Gene Family Gene Structure
Error Detect,
One Step Build a ML Tree, Expression Calculate (RPKM/FPKM/TPM), Expression
Correlation Calc,
Simple q-PCR Summary, TAU Calc and Genbank Info.
Extract behaviour, plus menu-path mapping. It also loads all embedded
pages, clicks Run, and checks Result/Log output; that GTK test is skipped when
no display is available. The Graphics closeout coverage adds Random
Item/Figure Select, Multi. Ab1 View, Multi. Ab1 Align and Tree Annotation. The
Advanced Circos and Comparative Genomics batch
adds Advanced Circos, PPI Predict, Genome Length Filter, Genome Analysis Init,
Quick Run MCScanX Wrapper, One Step MCScanX, Dual Systemy Plot for MCscanX,
Text Merge for MCScanX, Multiple Synteny Plot, Text Transformat for
Micro-Synteny View, Multiple Micro-synteny View, Unlimited Synteny Plot for
MCScanX, Find Gene Block Evolutionary Path by Gene Pairs, Pseudo Synteny Gene
Block, Genome Gene Dotplot, PAF Viz, PAF Ref. Cov Calc and GFA Viz. The Simple
Ka/Ks Calculator coverage adds the fake-tool AXT round trip and an ignored live
test that runs the released binary. For a session bus, use:

```bash
dbus-run-session -- cargo test
```

## Build and run (Linux)

System packages: Rust 1.92+, Cargo, Meson, Ninja, GTK4 development files,
libadwaita 1.8+ development files and `glib-compile-resources` (GLib).

The Meson build follows the GNOME Builder Rust project layout (Rust sources in
`src/`, cargo metadata at the root, and GNOME data/i18n subdirectories):

```bash
meson setup build --prefix=/usr/local
meson compile -C build
meson install -C build
```

Meson also installs the GResource generated from `src/gntools.gresource.xml`.
When adding a page, add its `.ui` file to that manifest.

For a quick uninstalled development run:

```bash
build/src/gntools
```

after `meson compile -C build`. At startup GNtools tries `GNTOOLS_RESOURCE`,
then a `gntools.gresource` beside the executable, then
`PKGDATADIR/gntools.gresource`, then the copy embedded at compile time. The
Meson build tree places its resource beside `build/src/gntools`, so that binary
uses the current project resource automatically. For Cargo runs shadowed by an
older installed bundle, use:

```bash
GNTOOLS_RESOURCE="$PWD/build/src/gntools.gresource" cargo run
```

The Meson build produces `build/src/gntools` (or `build/src/gntools.exe` on
Windows); Cargo produces `target/debug/gntools` (or
`target/release/gntools` with `cargo build --release`).

GitHub Actions (`.github/workflows/build.yml`) has separate jobs that check
formatting and Rust tests on Linux x86_64 and build release binaries with Meson
for Linux x86_64, Windows x86_64 (MSYS2 UCRT64) and macOS arm64 (Apple
Silicon). The Linux and macOS artifacts are raw build outputs and still require
their platform GTK4/libadwaita runtime.

The Windows artifact (`gntools-windows-x86_64-portable`) is self-contained.
`build-aux/package-windows.sh` copies `gntools.exe`, walks its MinGW DLL
dependency closure (including GTK, Cairo, gdk-pixbuf, GLib and libadwaita),
bundles the GTK schema/icon/MIME/fontconfig data, optional gdk-pixbuf loaders
plus a relative `loaders.cache`, and license notices into one folder. At
startup the Windows build points `GTK_DATA_PREFIX`, `XDG_DATA_DIRS`,
`GSETTINGS_SCHEMA_DIR`, `GDK_PIXBUF_MODULE_FILE` and `FONTCONFIG_FILE` at the
files shipped beside the executable when present.
The package also stores GNtools' `COPYING` and the eggNOG-mapper
attribution/license notice under `share/licenses/gntools` and
`share/licenses/eggNOG-mapper`.

Network downloads use the native `curl.exe` included with Windows 10 and
Windows 11; no curl executable is bundled.

`build-aux/fetch-windows-diamond.sh` downloads the current
`diamond-windows.zip` asset from the official Diamond releases, and the
packaging step adds `diamond.exe` plus the MSVC runtime DLLs it requires.

`build-aux/fetch-windows-external-tools.sh` downloads checksum-pinned IQ-TREE
3.1.4 and TrimAl 1.5.1 Windows archives. The packaging step adds
`iqtree3.exe`, its bundled `libiomp5md.dll`, and `trimal.exe`; TrimAl's MinGW
runtime DLLs are collected through the normal dependency walk.

ModelTest-NG 0.1.7 and RAxML-NG 2.0.4 have no official native Windows builds.
`build-aux/build-windows-tree-tools.sh` downloads their pinned source archives
(ModelTest-NG plus its pinned pll-modules and libpll revisions), applies the
Windows/MinGW fixes in `build-aux/patches/`, and builds `modeltest-ng.exe` and
`raxml-ng.exe` with the UCRT64 toolchain. The fixes cover MinGW TLS exports,
Windows memory/CPU APIs, `getopt`/`hsearch` fallbacks, parser prototypes, and
the 32-bit `RAND_MAX` shuffle bug that caused out-of-bounds writes on Windows.
The packaging step requires all bundled tool files.

`build-aux/fetch-windows-mcscanx-rs.sh` downloads the checksum-pinned
MCScanX-rs 0.4.0 Windows archive and extracts `mcscanx-rs.exe` plus its
BSD-2-Clause license notices. The packaging step adds the executable beside
`gntools.exe` and copies the notices to `share/licenses/MCScanX-rs`.
Only the main engine is bundled; the release's separate GFF3 converter is not
needed because the wrappers prepare simplified GFF tables themselves.

`build-aux/fetch-windows-kaks.sh` downloads the checksum-pinned kaks 0.1.1
Windows archive and extracts `kaks.exe` plus its GPL-3.0-or-later license.
The packaging step adds `kaks.exe` beside `gntools.exe` and copies the license
to `share/licenses/kaks`. Only the `kaks` engine is bundled; the companion
`axtconvertor`, `conpairs` and `knks` executables are not needed by this page.

The only eggNOG component still not supplied by the Windows artifact is the
eggNOG database; the annotation engine and downloader are built in.

The Windows binary uses the GUI subsystem, so it does not open a console
window. GTK's Win32 backend exposes Explorer file drags through the OLE
`application/x.windows.CF_HDROP` format instead of `text/uri-list`; the Windows
build registers a CF_HDROP deserializer that produces the same `GdkFileList`
and `GFile` values as the standard `text/uri-list` deserializer. Suggested
output paths use drive-aware basename/dirname/splitext rules, and `~` expands
from `USERPROFILE` (then `HOMEDRIVE`/`HOMEPATH`) when `HOME` is absent, as when
Explorer launches the executable.

### Local Windows cross-build

On Linux the Windows artifact can be built without a Windows VM by pairing
`mingw-w64-gcc` with the same MSYS2 UCRT64 packages that the workflow installs.
For example, an Arch Linux host can extract the
`mingw-w64-ucrt-x86_64-*` packages for GTK 4, libadwaita, icon themes,
librsvg, gsettings-desktop-schemas, shared-mime-info and binutils into an
ignored prefix under `build/windows-x64-cross/root/ucrt64`, and keep the x64
MSVC runtime DLLs from Microsoft's VC++ redistributable in
`build/windows-x64-cross/msvc-runtime`. A Rust toolchain with the
`x86_64-pc-windows-gnu` target can also live under that build directory.
Building the two source-only tree tools additionally needs `cmake`, `flex`,
`bison`, `patch`, `unzip` and Ninja on the build host.

Point pkg-config at that prefix with target-specific variables, then build and
package from the repository root:

```bash
root="$PWD/build/windows-x64-cross/root"
export PKG_CONFIG_SYSROOT_DIR_x86_64_pc_windows_gnu="$root"
export PKG_CONFIG_LIBDIR_x86_64_pc_windows_gnu="$root/ucrt64/lib/pkgconfig:$root/ucrt64/share/pkgconfig"
export CC_x86_64_pc_windows_gnu=x86_64-w64-mingw32-gcc
export CXX_x86_64_pc_windows_gnu=x86_64-w64-mingw32-g++
export AR_x86_64_pc_windows_gnu=x86_64-w64-mingw32-ar
export RANLIB_x86_64_pc_windows_gnu=x86_64-w64-mingw32-ranlib
export CARGO_TARGET_X86_64_PC_WINDOWS_GNU_LINKER=x86_64-w64-mingw32-gcc

cargo build --release --target x86_64-pc-windows-gnu
bash build-aux/fetch-windows-diamond.sh dist/diamond
bash build-aux/fetch-windows-external-tools.sh dist/windows-tools
bash build-aux/fetch-windows-mcscanx-rs.sh dist/windows-tools
bash build-aux/fetch-windows-kaks.sh dist/windows-tools
MINGW_PREFIX="$root/ucrt64" bash build-aux/build-windows-tree-tools.sh dist/windows-tools
MSVC_RUNTIME_DIR="$PWD/build/windows-x64-cross/msvc-runtime" \
  bash build-aux/package-windows.sh \
  build/windows-x64-cross/target/x86_64-pc-windows-gnu/release/gntools.exe \
  dist/gntools-windows-x86_64-portable "$root/ucrt64" \
  dist/diamond/diamond.exe dist/windows-tools
```

When rustup is installed locally, set `RUSTUP_HOME` and `CARGO_HOME` as well.
On Linux, `package-windows.sh` runs `objdump`, gdk-pixbuf's cache generator and
`glib-compile-schemas` through Wine, so Wine must be installed.
