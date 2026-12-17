# Agent guide — GNtools (GNOME Builder project)

This file is the working guide (agent "skill") for AI agents such as DeepSeek Harness working in this repository. DeepSeek Harness loads a root `AGENTS.md` automatically into session context; read it before making changes. Keep the status sections below updated as the project grows.

This is the GNOME Builder/Meson edition of GNtools. It uses application ID
`io.github.Kiri2002.GNtools`, installs the Python package from `src/` as
`gntools`, and keeps the Builder project's libadwaita window template,
GResource bundle, GSettings schema, D-Bus service, gettext scaffold and
Flatpak manifest.

## Collaboration workflow

The human user tests and commits every change. The agent implements, verifies, explains, and pauses.

1. **One feature per change.** Do not bundle unrelated features or refactors into one request/commit.
2. **State the commit plan before editing.** Explain which files will be changed and why, and suggest a commit message. (A short plan in the response is enough; do not edit silently.)
3. **Direct edits are allowed in the workspace.** The user authorizes patching the working tree directly for the current request. If the user explicitly asks for a patch instead, provide a diff and do not edit files.
4. **Never run `git commit` (or stage changes) unless the user asks.** Leave staging/committing to the human. After finishing, print the exact `git add …` and `git commit -m "…"` commands.
5. **Pause for testing.** End the response with the literal marker:

   `[WAITING FOR USER TO COMMIT AND TEST]`

   The user will test locally, commit, and report the result or paste a traceback.
6. **If something fails**, ask for the terminal output / Log-tab lines and fix it in a follow-up patch. Do not guess silently.
7. **Verify before handing off.** At minimum run `python3 -m py_compile` on changed files and exercise the page with a headless GTK harness (details below). Do not leave debug screenshots or temporary files in the repository.
8. **When moving/renaming files**, update every import that referenced the old location and run a static import check (AST scan or import test).
9. **Keep the user's real data safe.** Never modify `~/.config/tbtools` or the real BLAST database directory from tests; use temporary directories and point `gntools.config.config.blast_db_dir` at them in the test process.
10. **After a feature is tested and committed**, update the “What we have done so far” and “Known remaining work” sections of this file if they changed.
11. **No unrelated changes.** Do not rename menu entries, change global styles, or refactor neighboring tools unless the request calls for it.

## What we have done so far (after the GNOME Builder/Meson migration, 2026-12-14)

### Application shell

- GTK4/libadwaita main window built from `src/window.ui` as a `Gtk.Template`
  `AdwApplicationWindow` with an `AdwToolbarView`, sidebar tool tree, fuzzy
  search, and tabbed tool pages.
- `Ctrl+W` closes the current tab; `Ctrl+Shift+T` restores the last closed tab.
- The header bar has sidebar and Result/Log panel toggle buttons. `Ctrl+B` toggles the sidebar; `Ctrl+J` toggles the current page's Result/Log notebook. The hidden state is global across page switches; the output button is insensitive on pages without a Result/Log panel. Sidebar hide/show preserves the paned position.
- `PageLoader` wraps each loaded page root in a vertical `Gtk.ScrolledWindow`; the main window stays at its normal size and tall pages scroll. The old fixed `height-request` on Result/Log notebooks is cleared at load and the notebook is set to `vexpand`, so the output area flexes instead of forcing a window height.
- The project keeps the GNOME Builder structure: root `meson.build`, `data/`,
  `po/` and `src/`. `src/meson.build` installs the `gntools` launcher, the
  Python package modules and `tools/`, page UIs under `ui/`, and compiles the
  GResource bundle. Root `data/meson.build` handles the desktop entry,
  AppStream metadata, icons, GSettings schema and D-Bus service. Build with
  `meson setup build --prefix=/usr/local`, `meson compile -C build`,
  `meson install -C build`.
- Application metadata is centralized in `src/app_info.py`: app ID `io.github.Kiri2002.GNtools`, version `0.1.0`, development time `2026.12.14`, developer `Kiri <kiri@vern.cc>`, website `https://github.com/Kiri2002/GNtools`, license `GPL-3.0-or-later`.
- The app menu's **Keyboard Shortcuts** action opens the
  `Adw.ShortcutsDialog` resource `src/shortcuts-dialog.ui`, listing `Ctrl+W`,
  `Ctrl+Shift+T`, `Ctrl+B`, `Ctrl+J` and `Ctrl+Q`. **About GNtools** uses
  `Adw.AboutDialog` with the developer metadata, project website, GPLv3
  license and app icon.
- `GntoolsApplication` lives in `src/main.py`, subclasses `Adw.Application`,
  uses `Gio.ApplicationFlags.DEFAULT_FLAGS`, registers the target GResource,
  and supports D-Bus activation through the installed service file. On startup
  it prints `[GNtools] Window ready (pid …)`.
- Page loading prints `[PageLoader] Loading '<title>' <- <path>`; controller/UI errors print full tracebacks. Do not suppress these.
- `PageLoader` maps menu paths to `src/ui/pages/<snake_case path>/<snake_case title>.ui`; `page_title` and `page_description` labels in the UI are overwritten by the loader using the menu title and path.
- Controllers are wired in `src/page_loader.py` by exact menu title. Currently wired:
  - `Fasta Extract (Recommended)` → `src/tools/fasta_extract_recommended.py`
  - `Blast Zone` → `src/tools/blast_zone.py`
  - `Fasta Subseq (Basic)` → `src/tools/fasta_subseq.py`
  - `Fasta Stats` → `src/tools/fasta_stats.py`
  - `Sequence Manipulate (Rev&Comp)` → `src/tools/sequence_manipulate.py`
  - `ID Simplify` → `src/tools/id_simplify.py`
  - `ID Rename` → `src/tools/id_rename.py`
  - `ID Prefix` → `src/tools/id_prefix.py`
  - `Fasta to Table Convert` → `src/tools/fasta_to_table_convert.py`
  - `Merge and Split` → `src/tools/merge_and_split.py`
  - `Fasta Get Representative` → `src/tools/fasta_get_representative.py`
  - `Sequence Pattern Locate` → `src/tools/sequence_pattern_locate.py`
  - `SSRminer` → `src/tools/ssrminer.py`
  - `Fasta Window Stat` → `src/tools/fasta_window_stat.py`
  - `NCBI Sequence Download (Basic)` → `src/tools/ncbi_sequence_download_basic.py`
  - `Bulk NCBI Sequence Download (Advanced)` → `src/tools/bulk_ncbi_sequence_download_advanced.py`
  - `NCBI Smart Mixed-ID Fetch (Detect+Convert)` → `src/tools/ncbi_smart_mixed_id_fetch.py`
  - `GenBank to Fasta` → `src/tools/genbank_to_fasta.py`
  - `Complete/Partial ORF Predict (Single Mode)` → `src/tools/complete_partial_orf_predict_single_mode.py`
  - `Complete ORF Predict (Batch Mode)` → `src/tools/complete_orf_predict_batch_mode.py`
  - `Batch Translate CDS to Protein` → `src/tools/batch_translate_cds_to_protein.py`
  - `Six Frame Translate` → `src/tools/six_frame_translate.py`
  - `Primer Check (Simple e-PCR)` → `src/tools/primer_check.py`
  - `GXF Sequences Extract` → `src/tools/gxf_sequences_extract.py`
  - `GXF Genome Match Test` → `src/tools/gxf_genome_match_test.py`
  - `GXF Gene Position & Info. Extract` → `src/tools/gxf_gene_position_info_extract.py`
  - `GXF Re-build from Sequences` → `src/tools/gxf_re_build_from_sequences.py`
  - `GXF ID Prefix` → `src/tools/gxf_id_prefix.py`
  - `GXF Rename` → `src/tools/gxf_rename.py`
  - `GXF Select` → `src/tools/gxf_select.py`
  - `GXF mRNA Feature Re-calc` → `src/tools/gxf_mrna_feature_re_calc.py`
  - `GXF Region Overlap` → `src/tools/gxf_region_overlap.py`
  - `GXF Representative mRNA ID Select` → `src/tools/gxf_representative_id.py`
  - `Representative GXF Obtain` → `src/tools/gxf_representative_gxf.py`
  - `Gene Density Profile` → `src/tools/gxf_gene_density.py`
  - `GXF Quick Diagnosis` → `src/tools/gxf_quick_diagnosis.py`
  - `GXF Phase Check` → `src/tools/gxf_phase_check.py`
  - `GXF Fix` → `src/tools/gxf_fix.py`
  - `GXF Stat` → `src/tools/gxf_stat.py`
  - `GXF Cat` → `src/tools/gxf_cat.py`
  - `GXF Split` → `src/tools/gxf_split.py`
  - `GXF Patch` → `src/tools/gxf_patch.py`
  - `GXF Struct. Anno. Compare` → `src/tools/gxf_struct_compare.py`
  - `Gene Family Gene Structure Error Detect` → `src/tools/gene_family_structure.py`
  - `Two Sequence Files` → `src/tools/blast_wrappers.py`
  - `Several Sequences to a Big File [Commonly Used]` → `src/tools/blast_wrappers.py`
  - `Reciprocal BLAST` → `src/tools/blast_wrappers.py`
  - `Two Sequence Sets` → `src/tools/blast_wrappers.py`
  - `Several Sequences to FastQ` → `src/tools/blast_extra.py`
  - `Regions Between Two Genomes` → `src/tools/blast_extra.py`
  - `The Best ID Converter` → `src/tools/blast_wrappers.py`
  - `BLASTXML to Table` → `src/tools/blast_xml_tables.py`
  - `Imitate NCBI-Web Plot` → `src/tools/blast_xml_plots.py`
  - `Alignment View` → `src/tools/blast_xml_plots.py`
  - `Dot-plot` → `src/tools/blast_xml_plots.py`
  - `Pileup Graph` → `src/tools/blast_xml_plots.py`
  - `GO Annotation` → `src/tools/go_annotation.py`
  - `GO Enrichment` → `src/tools/go_enrichment.py`
  - `GO Term Parse` → `src/tools/go_term_parse.py`
  - `GO Level Count` → `src/tools/go_level_count.py`
  - `GO Level Compare` → `src/tools/go_level_compare.py`
  - `Prepare GO Annotation for BiNGO in Cytoscape` → `src/tools/go_bingo.py`
  - `Simple Enrich` → `src/tools/simple_enrich.py`
  - `Enrichment Bar Plot` → `src/tools/enrichment_bar_plot.py`
  - `eggNOG-mapper Helper` → `src/tools/eggnog_helper.py`
  - `KEGG Enrichment Analyse` → `src/tools/kegg_enrichment.py`
  - `KEGG Pathway Map Illustrate` → `src/tools/kegg_map.py`
  - `Remote BLAST (via Web)` → `src/tools/blast_remote.py`
  - `e-Genome Walking or e-Race` → `src/tools/genome_walking.py`
  - `Quick Protein Anno` → `src/tools/blast_anno.py`
  - `Quick Gene Family Identification` → `src/tools/blast_anno.py`

### Implemented tools

- **Blast Zone**
  - `Gtk.TreeStore(bool, str, str, str, str, str)` holds toggle, display name, type, real name, icon name and Pango markup; the name column renders `markup=5`. Group names are bold and database rows show colored `[Protein]`/`[DNA]` tags.
  - Context menus (action group `win`): blank area → **New Group** / **New Database**; group row → **Rename Group** / **Delete Group**; database row → **Rename Database** / **Delete Database**. Database rename/delete operate on all `<name>.*` files (including the `.fasta` backup) and update `db_groups.json`.
  - Bottom-left buttons: `+` (new database via `makeblastdb` from a FASTA), `-` (delete selected), **New Group**.
  - Drag & drop databases into and out of groups (`Gtk.DragSource` / `Gtk.DropTarget`); dropping on `Other Databases` or empty tree space removes the group mapping.
  - Multi-database BLAST loops through selected databases, chooses `blastn`/`blastp`/`blastx`/`tblastn` automatically, merges results and supports the Stop button.
  - Tree pipeline: `seqkit grep` → `mafft` → `modeltest-ng` → `raxml-ng`; picks the best model and writes output files under `<output_stem>_Tree_Workspace/`.
  - The **Visualize Tree** button is enabled only after `output_tree.raxml.support` exists; `_on_visualize_clicked` draws with `gntools.tools.tree_visualizer.draw_blast_tree` and opens the PNG in the system image viewer automatically (no confirmation dialog).
- **Fasta Extract (Recommended)** — extract/filter FASTA IDs with `seqkit grep`; options for extract/filter, match/contain, full-word and case-insensitive, default ID example text and an ID-list file loader.
- **Fasta Subseq (Basic)** — `GeneID<TAB>ScaffoldId<TAB>StartBp<TAB>EndBp` table input; 1-based inclusive coordinates; `start > end` returns the reverse complement; supports FASTA and pasted input, Result / Log, DnD file entries.
- **Fasta Stats** — per-sequence stats written as `SeqID  Length  GC_Content  N_Counts  Seq_Type`; “Keep Only Sequence Length” reduces the file to `SeqID  Length`; the Result tab shows totals, N count, lowercase count, GC %, min/max/mean/median, N50 and min/max IDs; File Input / Seq Input tabs.
- **Sequence Manipulate (Rev&Comp)** — Reverse, Complement, RNA (T→U), Only IDs / Only Seqs (mutually exclusive), UpperCase / LowerCase (mutually exclusive), Seq In One Line (default on) or wrap at “Bases per Line”; Clean clears output/log; Result / Log.
- **ID Simplify** — File Input (FASTA or table where the first column is ID and the last is sequence) or Seq Input; `remove from` cuts at the first match or removes a matching leading prefix; `Remove .version` strips trailing `.<number>`; duplicate simplified IDs and bad rows are reported.
- **ID Rename** — `OldName<TAB>NewName` map pasted into a text view, loaded through the `...` button, or dropped as a file; matched IDs are renamed, descriptions preserved, unmatched IDs unchanged; reports unused map entries and duplicate output IDs.
- **ID Prefix** — required prefix prepended to the sequence ID only, description preserved; validates non-empty / no whitespace.
- **Fasta to Table Convert** — File Input / Seq Input; Direction radio buttons Fasta to Table / Table to Fasta. FASTA → TSV lines `header<TAB>sequence` (no header row); table → FASTA using first column as header and last column as sequence. Output file optional, Result / Log.
- **Merge and Split** — two side-by-side panels. Merge: input list (one path per line, multi-file picker or drag & drop), optional output file, merges and reformats FASTA records. Split: input FASTA, output prefix (`.fasta`/`.fa` extensions stripped), mode dropdown `Record Per file` / `Number of File` / `Size(KB) per file`, files named `<prefix>_<N>.fasta`; shared Result tab shows created files and record counts.
- **Fasta Get Representative** — regex applied to the full FASTA header; capture group 1 (or the whole match when no capturing group) is the group key; longest sequence per group is written. Invalid regex is rejected; a valid regex that matches nothing writes an empty output with a warning.
- **Sequence Pattern Locate** — regex search per FASTA sequence (file input); options `Find Overlap Sequences` and `Ignore Case` default on, `Max Sequence Pattern(kb)` default 2; outputs `SeqID<TAB>Start<TAB>End<TAB>Match` (1-based inclusive); over-limit matches are skipped and counted in the Log; optional output file/Result tab.
- **SSRminer** — File Input / Paste Input; `SSR Pattern` parsed as `unit-min` pairs separated by `;` or `:` (default `1-10;2-6;3-5;4-5;5-5;6-5`), `Max SSR Length(kb)` default 2. Per unit length, regex `([ACGT]{k})\1{min-1,}` finds runs; overlapping hits from longer periods are dropped so each run is reported once with the smallest period; output `SeqID<TAB>Start<TAB>End<TAB>Motif<TAB>Unit_Length<TAB>Repeat_Count` (1-based inclusive); over-limit SSRs skipped.
- **Fasta Window Stat** — File Input / Paste Input; `Window Size` default 10000, `Window Overlap` default 1000, step = size - overlap; 0-based end-exclusive windows; GCratio = (G+C)/(A+T+G+C), GCskew = (G-C)/(G+C), Nratio = N/window length (undefined => 0.0). Output prefix (a directory becomes `<dir>/<input_stem>.Window.Stat`) produces `.GCratio`, `.GCskew`, `.Nratio` files with `SeqID<TAB>Start<TAB>End<TAB>Value`; the Result tab shows a combined `SeqID  Start  End  GCratio  GCskew  Nratio` table.
- **NCBI Sequence Download (Basic)** — large ID-list text view (paste, load via `...`, or drop a list file) with a 100-query limit; GI/accession search in `nuccore`; `SeqFormat` Fasta/GenBank; optional output file and a Result tab preview. Download format is fetched through NCBI E-utilities HTTP (`efetch`).
- **Bulk NCBI Sequence Download (Advanced)** — same ID-list area with no 100-query limit; `SeqType` nuccore/protein, `SeqFormat` Fasta/GenBank (protein GenBank uses `rettype=gp`), and `Greedy Mode` (retry raw free-text query when exact accession/GI search returns nothing).
- **NCBI Smart Mixed-ID Fetch (Detect+Convert)** — mixed list input (one per line, `#` comments skipped); detects nucleotide prefixes (NM_/NR_/NC_/NG_/NT_/NW_/NZ_/XM_/XR_/AC_), protein prefixes (NP_/XP_/WP_/YP_/AP_), generic accessions, `GeneID:<n>`, `gi:`/plain numeric GI and free text; resolves via ESearch/ELink to Target DB `protein` or `nuccore` (default protein); Format Fasta/GenBank. Output directory gets `smart_fetch.fa` (or `.gb`), `smart_fetch_report.tsv` (9 columns: Input_ID, Detected_Type, Source_DB, Target_DB, Target_UIDs, Fetched_IDs, Records, Status, Message) and `smart_fetch_audit.txt`. Options dialog stores optional `ncbi_email`, `ncbi_api_key` and `smart_max_records` (default 10) in config; max records bounds linked records fetched per ID.
- **GenBank to Fasta** — File Input / Paste Input; accepts GenBank/GenPept flat files (and FASTA as pass-through); output header is record ID + definition (or the FASTA header as-is); sequence wrapped at 60 characters; optional output file or the Result tab.
- **Complete/Partial ORF Predict (Single Mode)** — input text area (paste or drop a FASTA file); searches all six frames; `startCodon` and `stopCodon` default checked (unchecking allows 5′/3′-partial ORFs and non-ATG starts); `Min Pep Len` default 30. Results in the Result tab as blocks with `#ORF info`, `ORF{start=, end=, frame=, length=, info=, pep=}`, `>nt` and `>aa`; coordinates are 0-based end-exclusive and negative frames map back to original-sequence coordinates. Multiple FASTA records: first record only, warning logged.
- **Complete ORF Predict (Batch Mode)** — input nucleotide FASTA; complete ORFs only, standard genetic code, minimum 33 aa excluding terminal stop; searches all six frames and keeps the longest ORF per sequence. Output path is the CDS file; also writes `<output>.Pep.fa` and `<output>.NoORF` (IDs). A directory output path becomes `<dir>/<input_stem>.ORF.fa`. Headers are `<ID> predicted ORF` / `<ID> predicted ORF protein`; protein includes terminal `*`. Missing output shows combined CDS/protein/NoORF in the Result tab.
- **Batch Translate CDS to Protein** — input CDS FASTA; translation starts at frame 1, headers preserved, stops written as `*`, trailing incomplete codons ignored and counted in the Log; optional output file or the Result tab; directory output derives `<dir>/<input_stem>_protein.fasta`.
- **Six Frame Translate** — File Input / Paste Input; writes `<output>` with six translation records per sequence (`<ID> - frame 1/2/3/-1/-2/-3`, stops as `*`) and `<output>.LongestORF` with the longest stop-free peptide segment per sequence (frame in header). Optional output file; blank output shows both sections in the Result tab; directory output derives `<dir>/<input_stem>.six_frame.fa`.
- **Primer Check (Simple e-PCR)** — primer text area (two lines per pair: `primer_ID<TAB>sequence`, first forward then reverse; FASTA primer records also accepted), subject FASTA file, and `Max Mismatch in Each Primer` (default 0). Searches the subject's given orientation only: forward primer directly and reverse primer via reverse complement; mismatches are Hamming (substitutions, no indels). Reports all non-overlapping forward/reverse combinations with the forward site upstream, using TBtools-style rows with 0-based end-exclusive coordinates: `primer_F  subject  +  start--left_seq-->>>>>>>--interior-->>>>>>>--right_seq--end`, a reverse-template companion line with `<<<<<<<`, and an `=` separator. No output file; Result/Log; no hits gives `Sorry, no result found for all primers.`
- **GXF Sequences Extract** — GFF3/GTF annotation + genome FASTA. Initialize parses the annotation and populates feature tags and per-tag attribute names; Feature Tag selection updates Feature ID choices. Feature ID groups by the first attribute value, additionally separated by chromosome; records lacking the attribute are skipped. Features are sorted by start; minus-strand groups are reverse-complemented. Supports Max/Min Feature Count and Up/Down Stream Bases filters, lowercase flanks with uppercase N padding at chromosome ends, Retain Only UpStream/DownStream Bases, and Retain Attributes in Header. Output headers/sequence semantics were verified against TBtools (including the double-tab metadata header, `Feature_InteveralLen_Arr`, `Location`, lowercase flanks and N padding). Output path optional; a directory derives `<dir>/<input_stem>_<feature_tag>.fasta`. Run is disabled until Initialize. Implemented with a native GFF3/GTF parser rather than gffread because the page needs arbitrary feature tags/group IDs, group counts and flank/header options that gffread's `-w`/`-x` CLI cannot express.
- **GXF Genome Match Test** — GFF3/GTF + genome FASTA, each with File Input/Paste Input tabs; inputs are auto-detected so either field can hold either type (the TBtools fields are first GXF, second genome). Verdict exactly follows TBtools `biocjava.bioDoer.GXFUtils.GxfGenomeMatch`: all GXF sequence IDs (column 1) must be present in the genome IDs (FASTA first header token), and the intersection must be non-empty. Output uses TBtools' `Congratulation!`/`Sorry.` messages and prints `Intersection Size`, `Difference (GXF - Fasta) Size` and `Difference (Fasta - GXF) Size`. Informational-only diagnostics add chr-prefix/case/leading-zero-normalized matches and coordinate out-of-range details; they do not alter the TBtools verdict. No output file; Result/Log.
- **GXF Re-build from Sequences** — mRNA FASTA + genome DNA FASTA; runs `makeblastdb` and `blastn -ungapped -dust no` (`-evalue 10`, `-max_target_seqs` from Max Pre Hits) and reproduces TBtools' `BatchGffReconstructor`: only the first hit is used, HSP strands are voted on to pick the gene strand, hits farther than Search Range are dropped, records are sorted by query start and chained with TBtools' inclusion, overlap-by-e-value and gap-fill rules, and missing 5'/3' ends are extended by locating the flanking query sequence in the genome. Output is GFF3 `chr<TAB>TBtools<TAB>exon<TAB>start<TAB>end<TAB>.<TAB>strand<TAB>.<TAB>ID=exon<n>;Parent=<mRNA_ID>;Info=<qstart>,<qend>` plus a not-good ID file. Verified byte-for-byte against TBtools 2.570 (default and Search Range 500 / Max Pre Hits 5 runs, multi-exon plus/minus genes, single-exon genes, insertions, long introns and unmatched 3' tails). Search Range default 20000, Max Pre Hits default 500; output files are optional and a directory derives `<dir>/<mRNA_stem>.rebuilt.gff3` / `<dir>/<mRNA_stem>.noGoodIDs.txt`; blank outputs are shown in the Result tab. TBtools' quirk of always listing plus-strand genes with an extended 5' end as 'not good' is reproduced deliberately.
- **GXF ID Prefix** — prepends a prefix to `chrId` and to GFF3 `ID`/`Parent` (GTF: `gene_id`/`transcript_id`); output via `GXFWriter` (no GFF3 header). Byte-identical to TBtools `GxfIDAppender` for GFF3 and GTF.
- **GXF Rename** — `OldName<TAB>NewName` map from a file or pasted text; updates `ID`, `Parent`, `gene_id`, `transcript_id` and `name`, preserving order; output via `GXFWriter`. Byte-identical to TBtools `GXFRenamer` for GFF3 and GTF.
- **GXF Select** — keeps records whose `ID`/`Parent` (GFF3) or `transcript_id`/`gene_id` (GTF) is in the ID list (one ID per line, whole lines like TBtools `FileTools.fileToHashSet`); GFF3 output has the `##gff-version 3` header, GTF output is unquoted (`GtfWriter`). Byte-identical to TBtools `GXFfilter` for GFF3 and GTF.
- **GXF mRNA Feature Re-calc** — derives a missing `mRNA` feature per exon-like group (feature regex `exon|cds|utr|.*codon.*`) and appends it with source `Recall`; attributes come from the exon, `Parent` from `gene_id`/`gene_name`, ID from the group's Parent; output always GFF3. Byte-identical to TBtools `RecallmRNAFeature` for GFF3 and GTF.
- **GXF Region Overlap** — ports `GXFproto` + `GXFOverlaper`: builds the ID/Parent tree, roots are parents that never appear as children, DFS writes every ancestor whose `condition` matches plus all descendants (TBtools tree order, not file order), and each match is prefixed with `# <region line>`. Regions are `chr<TAB>strand<TAB>start<TAB>end`; Extend Length (default 2000) is applied with TBtools' raw start/end quirk; Ignore Strand disables the strand check; chromosome/polypeptide features never match. Byte-identical to TBtools for GFF3/GTF at Extend Length 0/1000 with and without strand checking.
- **GXF Representative mRNA ID Select** — gene = chromosome + first parent attribute (Parent/parent/gene_id/geneID/gene/Gene_id/Name/name); transcript length = summed `|end-start|+1` of records whose feature fully matches the target pattern (default `CDS`); longest transcript per gene written as `transcript<TAB>gene<TAB>length`; transcripts without a valid parent get `No Valid Parent.` as a fourth column. Byte-identical to TBtools `GXFToRepresentativeIDs` for GFF3/GTF.
- **Representative GXF Obtain** — uses the Representative mRNA ID rows (mRNA/gene sets) and keeps, in file order and original text: mRNA records whose ID is representative, records whose feature fully matches the target pattern and whose Parent is representative, attached records whose feature matches the attaching regex, and records whose ID is a representative gene ID. Attaching pattern equal to the target pattern is disabled. Byte-identical to TBtools `GXFToRepresentativeGXF` for GFF3/GTF.
- **Gene Density Profile** — representative filter (target feature default `CDS`, attach disabled), then mRNA midpoint binning (`mid=(start+end)//2`, `bin=mid//bin_size`, Sum) mirroring `BinningSlim`: without a chromosome length file only occupied bins are written in insertion order; with one, bins 0..max_end//bin_size are written per chromosome from the length file. Handles gene-free chromosomes without TBtools' null-pointer crash. Byte-identical to TBtools `GeneDensityProfiler` for both modes.
- **GXF Quick Diagnosis** — ports `GsaQuickDiagnosis`'s phase and length checks (not the optional CPC2 coding-potential step): `Gff3PhaseValidator` (CDS phase/expected-phase/total-length issues, sorted per transcript by strand) and `Gff3LengthAnomalyChecker` (CDS < 90 nt, > 10500 nt, 5'UTR > 15% and 3'UTR > 30% after `relax`, Check UTR filters UTR issues). Output is `#Found totally N ...` plus `transcript<TAB>LABEL;` rows with TBtools' label mapping. GTF is converted to GFF first for the checks. Byte-identical to TBtools for GFF3 with Check UTR on/off.
- **GXF Phase Check** — ports `GffCdsPhaseProcessor`/`PhaseValidator`/`PhaseReportWriter` (split-output constructor used by the TBtools panel): builds per-parent CDS models (phase `.`/invalid → missing), validates total length then expected phases (`0`, then `3 - cum%3`), corrects phases and rewrites CDS phase values, splits records into `<stem>_corrected.gff3` / `<stem>_problems.gff3` via `getAssociatedTranscript` (mRNA/transcript by ID; CDS/exon/UTR/codon by Parent), and writes `<stem>_report.txt` + `<stem>_problematic_summary.txt`. GTF input is converted for validation and written back as GTF. Corrected/problems and summary are byte-identical to TBtools; report sections match by content (TBtools order is HashMap-dependent). `widgets.bind_file_chooser` gained a `folder` mode (Gtk.FileDialog.select_folder) for the output directory.
- **GXF Fix** — complete port of `GXFFix.process()` + `GXFSort.sortByPretty`: sortGXF (comment stripping, start/end swap, stable position sort), circular/duplicated ID–Parent repair, repeated ID-prefix removal (threshold 0.85, six attr keys, toggleable), gene/mRNA usage check, RecallmRNAFeature, UTR/exon/gene completion, duplicated CDS/exon ID de-duplication, dangling-mRNA split (`<output>.dangling.gff3`), 5-arg `GffCdsPhaseProcessor` (main output plus always-created `_phase_corrected` / `_phase_problematic` extras), and pretty-sorted output, including Java `HashSet<String>` iteration order for root nodes. Input GTF becomes GFF3 after the first stage, like TBtools. Verified byte-for-byte against TBtools 2.570 across 23 runs/21 fixtures (mixed, nomrna, circular, prefix, GTF, minus-strand, multi-parent, large/biggene, FASTA stop, no-header, CRLF, leading-zero coords, invalid-length extras, dangling, alias cases). Only unsupported invalid inputs differ (clear `ValueError` instead of Java NPE). This is the foundation for GXF Cat/Stat/Split/Patch.
- **GXF Stat** — runs `fix_gxf` to a temp file, then collects gene/mRNA/feature ranges: gene records (`gene` find) register genes; mRNA-like records (`mRNA|lnc_RNA|transcript\b` find) register mRNA ranges (duplicate IDs raise); exon/CDS/UTR records append ranges by Parent. Output is `# Chr  Num`, `# Gene Num`, `# mRNA Num`, the 14-column header and one row per mRNA; introns are `(exon.end+1, next_exon.start-1)` in file order. Byte-identical to TBtools `GXFstat`.
- **GXF Cat** — fixes every input with `fix_gxf` (default repeated-prefix fix), applies cross-file duplicate ID/Parent renaming with `.dupflag.<n>` (per-file local-ID collection, seen set updated after each file), computes per-file chr spans and TBtools' conflict-range sweep/merge, then writes merged records (plus `##gff-version 3`) and per-conflict-region files `<prefix>.<chr>.<start>.<end>` containing the records with a `DupSource` attribute (source filename with `.GXFcat.*` stripped). Empty conflict files are still created, as in TBtools. Byte-identical merged/conflict output verified against `GXFcat`.
- **GXF Split** — runs `fix_gxf`, keeps features in the TBtools whitelist (mRNA/antisense lncRNA/antisense RNA/ncRNA/pseudogenic_transcript/transcript/lncRNA/miRNA/miRNA_primary_transcript/PHAS21/PHAS24, plus anything containing `cds`/`exon` case-insensitively), drops records whose source contains `TBtools`, de-collapses multi-Parent records (attributes emitted in the original input's attribute order), sorts by (chr, start, −end), builds per-chromosome overlap groups and writes `<prefix>.split.<N>.gxf` with `##gff-version 3`. Files roll over when the cumulative gene count exceeds `genes // numOfFile` (TBtools integer division). Two quirks are reproduced: group sorting uses (chr, start, −end, feature), and TBtools' reader never writes the final record of the de-collapsed file (its gathering loop checks `hasNext()` before using the record already returned by `getNext()`). Byte-identical to `GXFsplit`.
- **GXF Patch** — fixes both inputs, de-collapses them with a shared attribute order (ref then patch input order), merges and sorts records by (chr, start, −end), builds overlap groups and compares per-group record text: patch-only → `novel:<timestamp>`, ref-only → `<output>.region.deleted.gff3` with `delete:<timestamp>`, identical → passthrough, ref without `gsaman="patch:` → patched records with `patch:<timestamp>`, otherwise a conflict block in `<output>.region.conflict.patch.gff3` (marker line is glued to the first ref record, as TBtools writes it). A second pass moves success records whose ID appears twice, or whose Parent is such an ID, into `<output>.region.conflict.ID.gff3`. The last record of each de-collapsed file is dropped (same reader quirk). Outputs are byte-identical to `GXFPatch` after normalizing the `yyyyMMddHHmmss` timestamps.
- **GXF Struct. Anno. Compare** — ports the plot-free part of `StructAnnoCompareService.run()`: standalone GFF3 parsing with ID/Parent prefix normalization, gene/mRNA model building, missing UTR/exon derivation (both strands), gene-boundary recomputation, all interval/overlap metrics, candidate pairing for reciprocal/containment/hybrid modes with containment-bridge pruning, locus resolution (syntenic/split/merge/complex/novel/deleted/unresolved), representative-transcript selection, syntenic subtype classification, change-log rows, summary map, annotation-changes BED and the three curation CSVs. Java `Double.toString`/`String.format` parity is emulated. Outputs are byte-identical to TBtools with `generateVisualization=false` across 117 runs/702 files. The GTK page exposes before/after GFF3, output directory, run name, reciprocal overlap, boundary tolerance, CDS/UTR thresholds, gene scope and overlap mode. Figures (jigplot) are intentionally not generated.
- **Gene Family Gene Structure Error Detect** — ports `StructureAlnQualityUtils.process()` and the decompiled `com.example.cli` scoring stack: TBtools `GFFAttrParser`/`GTFAttrParser` semantics, CDS discovery (`GXFToRepresentativeGXF.predictIds`), per-transcript CDS extraction (stable start sort, minus-strand reverse complement with lowercase IUPAC→`n`, 60-col wrap, `>ID<TAB>strand<TAB>` headers), optional whole-line CDS-ID filter (exact TBtools error text), standard-code translation, self-DIAMOND (`makedb`+`blastp`, outfmt 6, `-e 0.001`, `--max-target-seqs 25`, same file as db/query, TemporaryDirectory), and the analyzer/scorer/reporters (identity ≥25 filtering, DTW/phase/edit-distance metrics, composite quality score, generated side reports). Java HashMap/HashSet iteration order is emulated so tied scores keep TBtools row order. Writes `<out>.txt` (GSAQ), `<out>_quality_distribution.tab`, `<out>_summary.txt`, `<out>_detailed_results.txt`, `<out>_high_quality_pairs.txt`. Verified byte-identical for GFF3/GTF, with/without CDS lists, and non-matching lists; the TBtools GTF quirk (empty GSAQ table because the scorer only recognises mRNA/ID/Parent) is reproduced. Requires `diamond` on PATH; the GTK page takes annotation, genome, optional CDS-ID list and output table.
- **Two Sequence Files / Several Sequences to a Big File** — shared port of `CompareTwoSeqSet.compare()`: content-based molecule guess, temporary `makeblastdb` DB from the subject (private temp dir, cleaned), blastn/blastp/blastx/tblastn/tblastx with TBtools' argv order, `-num_descriptions`/`-num_alignments` for outfmt ≤4 vs `-max_target_seqs` otherwise, extra option strings split with Java's quote/word regex, overwrite via temp output, statuses `SUCCESS`/`FAILED`/`NoMakeBlastDBInEnvironment`/`NoBlastProgInEnvironment`. The GTK pages expose query/subject, output (blank derives `<query_stem>.vs.<subject_stem>.blast.xml|txt`), program, threads, e-value, hit/alignment caps, output format and advanced options. Verified byte-identical to TBtools for DNA/protein, outfmt 5/6/7/0, explicit and auto program, non-default caps and redundant-option cases.
- **Reciprocal BLAST** — port of `ReciprocalBlast.conductBlast()`: forward/reverse BLAST with `-parse_seqids -max_target_seqs 500` or DIAMOND (`makedb`/`blastp`, 500 targets), XML→TBtools self-defined table (HSP overlap/coverage math, Java `Double.toString`), the hardcoded 1e-5 reader filter, `ref|acc.|` handling, best-hit retention, min identity/weighted-coverage filters, Java HashMap iteration order, and the five output files under the prefix. `clean_tmp` keeps the TBtools behaviour of removing `<db>.*` leftovers. Verified byte-identical (BLAST + DIAMOND, filters, retain 2, `*` prefix).
- **Two Sequence Sets** — pasted query/subject text sets; plain text (no leading `>`) gets a `>Query`/`>Subject` header, both are written to temporary FASTA files and run through the same `CompareTwoSeqSet` port. Blank output creates a temp result file like TBtools.
- **Several Sequences to FastQ** — ports `makeFqBlastDB` (CheckFxType FQ/FA/gz, fq2fa, copy, `makeblastdb -blastdb_version 4 -parse_seqids`, Success even on makeblastdb failure) and `conductFqBlast` (`.nhr` scanning with volume collapse, FASTA validation, short-mode word_size/gap/penalty/reward/evalue overrides, temp query/out in the DB dir, outfmt 5/0/7, `-max_target_seqs 1000000`, temp output copied even on blast failure). The GTK page builds the DB then runs the queries in one click, exposing subject FastQ/FASTA, DB directory, query text, output, short-mode checkbox, threads, e-value, outfmt and extra blast options.
- **Regions Between Two Genomes** — ports `regionBlast`: `FormatBigFastaFileAndMakeIndex` (60-col wrap + `.fai`, offset/lineWidth 61, reuse sidecars), `SeqExtracterAccordingFAindex` (0-based half-open, start > end → reverse complement, TBtools id ordering/Unknown→N), region table parsing (skip `#`/blank/<6 columns, tab split), per-region `CompareTwoSeqSet` with outfmt 6 and Java `Double.toString` evalues, and post-processing that adds region-A start to columns 7/8 and region-B start to 9/10 while copying the other 8 columns. The panel's OtherDbOpts/OtherBlastOpts are ignored because TBtools never forwards them. Verified byte-identical (blastn, tblastx, reused indexes).
- **The Best ID Converter** — reuses the reciprocal BLAST port with `retain_best_hit=5`, `min_identity=0`, then rebuilds TBtools' quality classification: iterate Excellent→Good→Average→Fair→Poor, derive the tier from mapping columns 5 (Hit), 1 and 3 (reciprocity flags), skip already-seen queries and write `Query_ID<TAB>Subject_ID<TAB>Quality`. The GTK page takes query/subject protein FASTA, output prefix, threads and Use DIAMOND. Byte-identical to TBtools including the reciprocal outputs.
- **BLASTXML to Table** — ports `BlastXmlToBlastFoolTable.xml2ShowerTable` (14 columns, `pident`, mismatch, `DecimalFormat` bit scores), `BlastXmlToSelfDefinedTable.xml2table` (22 columns, sorted HSP overlap sweep, cumulative coverage, identity fractions, per-hit skipping) and `BlastXMLSummaryTable.summary` (word frequency, `OS=`/bracket/`Full=` filtering, top definitions, `hit_num`, Java HashMap tie order). Parsing is a streaming expat port of `BlastXmlReaderBigFile` including the entity/`&` quirks and DIAMOND version detection. The GTK page exposes input XML, mode, summary hit limit and output table, previewing the first 200k characters. Verified 54/54 byte-identical converter runs and 36,590/36,590 numeric comparisons.
- **Quick Protein Anno** — DIAMOND `makedb`+`blastp` (XML, hit cap, threads) against a SwissProt-style FASTA, then the verified `xml_to_table(mode='summary')` converter; the GTK page exposes database, protein FASTA, output table, threads and hit count. Byte-identical to `QuickProteinAnno.process()` including the intermediate `<out>.xml`.
- **Quick Gene Family Identification** — ports `QuickGeneFamilyIdentification`: FastaIDSimplifier IDs, self-BLAST cache (`<db>.s2s` + `.finished`), query BLAST (DIAMOND or BLASTP), family-ID seeding with iterative auto-fill (`autoFillDbFamilyIterTime`, including the Java loop quirk), Needleman-Wunsch with BLOSUM62 and float32 similarity rounding, and the `.q2s.tab.xls`, `.final.IDset.txt`, `.final.Seq.fasta` outputs. Verified byte-identical across auto-fill 0/1/2/3, DIAMOND/BLASTP, threads 1/2/4, missing family IDs, no-hit queries, CRLF and cache-skip runs; `.sim` matrices match 5/5. The GTK page exposes query, reference, family ID list, output prefix, threads, auto-fill iterations and Use DIAMOND.
- **Remote BLAST (via Web)** — ports `ConductWebBlast` + the RemoteBlastGUIPanel loop: `parse_fasta_text`, `CMD=Put` requests with the exact TBtools parameter set (FILTER=L, HITLIST_SIZE/DESCRIPTIONS/ALIGNMENTS), RID extraction, `SearchInfo` polling until READY with 1 s sleeps, `FORMAT_OBJECT=Alignment` download in HTML/Text/XML/XML2/JSON2/Tabular, per-record retry on submit failures, concatenated output and `<output>.log`. The GTK page has a FASTA text area (load/drop), output file, program, database, e-value, hit/description/alignment caps, format, submit retries. Verified live against NCBI with a tabular blastn search.
- **e-Genome Walking or e-Race** — reimplements TBtools' e-RACE walker headlessly: reuses `blast_extra`'s FastQ/FASTA database builder, BLASTs the last `hook_len` bases each step (`blastn`, outfmt 6, 500 targets, configurable e-value/threads), filters HSPs (identity/coverage/mismatch/alignment-length/`max_query_start`), computes the read tail beyond each alignment (reverse-complement aware) and appends the best candidate (longest extension → bitscore → read ID) until none remains or `max_steps`. Writes a wrapped `>Extended_Sequence` FASTA and a step log; the GTK page exposes reads, DB directory, seed sequence, output, hook/min-extension/max-start/threads/e-value/identity/coverage. The interactive Swing table selection is intentionally replaced by the deterministic rule, so outputs are not byte-identical to TBtools. Verified on synthetic tiling reads (correct genome prefix, 29 steps, +2,875 bp).
- **KEGG Pathway Map Illustrate** — ports `MapGeneOnKeggMap`/`MapGeneOnKeggMapDefinedColor` on top of Pillow instead of Java2D: iterate `*.html` in the map folder (skipping 01100/01110/01120/01130), regex-parse `<area shape=... coords=... href=...>` and the `K\d{5}` ids in the href query, build KO→gene lists from the gene→KO table and gene→value table (RGB mode auto-detected when the second column contains a comma), then paint `rect` shapes with 60% alpha. Log2FC mode uses up (221,79,67) / down (23,161,95) / mixed (255,206,67); RGB mode splits each rectangle into equal colour segments in input order. Outputs `map<id>.png`, a rewritten `map<id>.html` with `showInfo` hover text, both TBtools summary HTML pages and an optional cleanup of maps without genes. Verified on a synthetic map fixture (log2FC and RGB pixel checks) and the headless page test.
- **KEGG Enrichment Analyse** — new REST-based implementation (TBtools downloads backend files from a third-party share): fetch `/link/pathway/<org>` and `/list/pathway/<org>`, build gene↔pathway maps, normalize selection/background IDs (adding `<org>:` when no colon is present), intersect with the annotated genes, and run `_hypergeom_pvalue` (the Commons Math-compatible port from Simple Enrich) per pathway with the background as population. Rows are sorted by p-value and get `GoEnrichment._padjust` BH correction; the table is `Pathway_ID, Pathway_Name, hits in selection, pathway size in background, selection size, background size, P_value, corrected p-value, genes`. The GTK page takes an organism code, a selection text view (organism prefix optional) and an optional background text view (blank = all annotated genes). Live-verified with `eco` (1,797 genes, 140 pathways, 42 rows; glycolysis p = 1.332956337640745E-6).
- **eggNOG-mapper Helper** — ports `eggnogMapperHelper`/`eggNogMapperResult`: skip blank and `#` lines, require 21 tab columns (short rows are skipped and logged instead of throwing like TBtools), then append per-record rows to six files named `<input>.description.txt`, `.GO.txt`, `.KEGG_EC.txt`, `.KEGG_Knum.txt` (leading `ko:` removed), `.KEGG_Pathway.txt` and `.pfam.domain.txt`. Description is `Description(Preferred_name)` when `Preferred_name != "-"`, otherwise the plain description; each other field contributes one row per comma-separated item and `-` fields contribute nothing. The GTK page takes the annotation file and an output directory. All six outputs verified byte-identical to TBtools on a two-record fixture.
- **Enrichment Bar Plot** — ports `Barplot`: reads a tab-separated table with a header, resolves `Term`/`Class`/`p-value` columns by name, parses numeric p-values (rows with non-numeric values skipped), sorts ascending and applies TBtools' max-term rule (cutoff = p of the Nth row, keep `p <= cutoff`, trim to N). Bars are `-log10(p)`, with p = 0 replaced by `-log10(min_positive / 10)` when a positive p exists; classes get tab10 colours and a legend. Output is a matplotlib PNG (TBtools shows an interactive jigplot window); the page exposes the input table, output PNG, column names, axis labels, max terms, value format and bar direction (Normal / Text on left / Bar on left). Verified with a five-row GO-style table (all and top-3) and the headless page test.
- **Simple Enrich** — ports `SimpleEnricher` + `Enricher` + `RowSortAccordingToCols`/`PadjustBhMethod`: optional header, 0-based count indexes, hypergeometric p-value, stable ascending p sort, first-occurrence-rank BH adjustment and the TBtools column order (`original columns`, `p_value`, `p_adjust(BH method)`). The p-value is a faithful port of Apache Commons Math's `HypergeometricDistribution` (`SaddlePointExpansion.logBinomialProbability` with `getStirlingError`/`getDeviancePart`, `probability` = exp(logBin(x)+logBin(k-x)-logBin(k)), CDF summed from the lower domain bound, then `1 - CDF` clamped), giving byte-identical tables including extreme tails where scipy's survival function would differ. The GTK page takes the input table, output file, header checkbox and four spin fields (defaults 1/2/3/4 like TBtools). Verified byte-identical to TBtools in header and headerless modes.
- **Prepare GO Annotation for BiNGO in Cytoscape** — ports `FormatGOannotation2BinGO`: writes the fixed species/curator header and one `gene = 0000001` line per annotation. Parsing mirrors TBtools exactly: skip lines with fewer than 2 columns or an empty second column; split genes on `,`; use extra tab columns as GO ids when present, otherwise split column 2 on `,`; strip everything except `GO:0-9` from each id; take the text after `:` when it starts with `GO:`, keep 7-digit ids, zero-pad shorter ones, and write an empty id for longer non-`GO:` values. The GTK page takes the query2GO file and output file (blank defaults to `GOanotationForBinGO.txt`). Byte-identical to TBtools on a fixture with comma genes, padded ids and an over-long id.
- **GO Level Compare** — ports `GoCompare`: for every query2GO file it runs the verified level-count engine, records `AnnotatedGeneCounts`, computes `Percent = Counts / AnnotatedGeneCounts * 100`, sorts rows by (Class, Counts, Species) and draws a dodged grouped bar chart (x = Description, y = Percent, colour/label = Species). Outputs `<out_dir>/GOcompare.at.Level.<N>.xls` (extra, for inspection) and `GOcompare.at.Level.<N>.png`; TBtools' jigplot TIFF is intentionally replaced by matplotlib PNG. The page takes go-basic.obo, a query2GO list (per-line, add file / load list, drop), matching labels, output directory and level spinner (default 2). Verified with a two-sample fixture (7 rows, chart rendered) and the headless page test.
- **GO Level Count** — ports `LevelCounter`: reuses the OBO/level/ancestor engine from `go_enrichment.py`, groups annotated terms by `GOLevelGetter.get_level` (root 0, namespace-root children level 2, matching TBtools), sorts by (namespace, name) and writes `<query2GO>.Level<N>.count.xls` with the TBtools header and `TotalGOid`/`TotalGeneAnnotated` columns. The optional chart is a matplotlib PNG (`<table>.png`, log10 y, class colours) instead of the jigplot SVG. The GTK page exposes obo, query2GO, output directory, level spinner (1-23, default 2) and a chart checkbox. Verified byte-identical to Java `LevelCounter` at level 2; level 1 (no terms) differs deliberately — TBtools throws an NPE, we write a header-only file.
- **GO Term Parse** — reuses `parse_obo`/`GoLevelGetter`/`GoEnrichment` from `go_enrichment.py`: reads the query2GO background, expands each gene to its ancestor closure, then writes `<query2GO>.Parsed.Gene2Go.xls` (header `GeneId	GoId	GoNameSpace	GoName`, rows end with a trailing tab as in TBtools) and `<query2GO>.Parsed.Go2Gene.xls` (header `GoId	GoNameSpace	GoName	GeneId`), iterating with the emulated Java HashMap/HashSet order. The GTK page takes go-basic.obo, query2GO and an output directory. Verified byte-identical to `GOtermParser` on a fixture covering multi-level is_a, alt_id, obsolete terms and a gene without annotations.
- **GO Enrichment** — ports `GOTermEnrichment`/`GObasicOboDatabase`/`GOLevelGetter`/`Enricher` and the `MathTools.Padjust`/`RowSortAccordingToCols` helpers: OBO parsing (`id`, `name`, `namespace`, `is_a`, `part_of`, `regulates`, `alt_id`, `is_obsolete`, `subset`), GO level computation (root 0, max is_a depth + 1, obsolete parents skipped), ancestor closure with the hard-coded namespace roots, background/selection split per namespace, hypergeometric enrichment (`scipy.stats.hypergeom.sf(X-1, M, n, N)`, `math.comb` fallback; score `X/sample/(successes/pop)`), stable p sort, first-occurrence-rank BH padjust, negative-value clamp and the merged final table (raw `P_value` ≤ 0.05 and `HitsGenesCountsInSelectedSet` ≥ 5). Emulates Java `Double.toString` and HashMap/HashSet iteration order, writes TBtools file names (`<sel>.<NS>_EnrichResult.xls`, `.sorted.padjust.xls`, `.GO.Enrichment.final.xls`, `<query2GO>_ParsedAllGO.xls`) and supports the GO slim subset filter. The GTK page exposes obo, query2GO, selection text view (paste/drop/load), output directory, slim combo and a clean-temporary-files check; stable selection name defaults to `selection.enrich.temp` (TBtools uses a random temp name). Verified against TBtools with three fixtures in default and slim modes: tables identical apart from p-value last digits (max 4.8e-16 abs / 1.5e-12 rel).
- **GO Annotation** — ports `GoAnnoPipe`, `XmlQuery2GiExtracter`, `idmappingFormat2Table`, `NcbiId2GoMapper` and `Query2NcbiIdReader`. BLAST XML input is first converted with the verified `xml_to_table(mode="tb")`, then hits are filtered by `Weight_cov >= min_qcov` and `Subject_Max_evalue <= max_evalue`; IDs are extracted from `Subject_id`/`Subject_def`/`Subject_accession` using TBtools' `gnl|BL_ORD_ID` and `\S+?\|\S+?\|` rules. Raw idmapping files (plain or `.gz`) are formatted on demand into `<file>.DB` (gzip text, `ids; id; id; embl` → `GO:...; ...`), and GO numbers are merged per query. Output rows are `query<TAB>GO:%07d,...` with GO IDs sorted numerically; query order follows the input. Verified against TBtools `GoAnnoPipe`/`Query2goFromNcbiId2Go` drivers for both XML and query-to-GI inputs (sorted-line equality, since Java's HashMap order is not stable here).
- **BLASTXML Visualization** — `blast_xml_plots.py` parses BLAST XML into iterations/hits/HSPs (query/hit length, coordinates, e-value, bit score, identity, alignment text) with optional query/hit ID substring selection. Four modes: `alignment_view` (wrapped Query/Match/Sbjct text blocks), `dot_plot` (query vs. subject coordinates for one hit), `ncbi_web_plot` (query-span axis with per-hit HSP rectangles, max 20 hits) and `pileup_plot` (hit-depth profile along the query, max 50 hits). Figures are matplotlib PNGs at 150 dpi; `MPLCONFIGDIR` defaults to a writable temp directory. The four GTK pages share the same layout (input XML, query/hit filters, output path) via `_BlastVizBase`. These are new figures, intentionally not byte-identical to TBtools' jigplot output. Verified on a two-query blastn XML (text view + three PNGs).
- **GXF Gene Position & Info. Extract** — GFF3/GTF input; target-feature regex default `cds` (case-insensitive full feature-name match); optional gene-position output and optional chr-length-info output. Output gene-position rows follow TBtools `GXFToGenePosFile`: one row per mRNA/transcript feature with `chr, ID, start, end, strand`, then attribute keys discovered across all mRNA/transcript records as `key, value` pairs; multi-values join with `;;;`; missing attributes become `<ID>-NA`. GTF `gene_id`/`transcript_id` undergo TBtools' `gtf2gff` conversion (Parent/ID) and preserve the resulting attribute order. The chromosome-length file lists `chr<TAB>max feature endpoint` across all annotation records (not genome FASTA lengths). Target-feature Parent groups not represented by an mRNA/transcript ID produce TBtools' fallback rows `chr<TAB>Parent<TAB>max end<TAB>min start` and the message `Fixed CDS to Parent Info. Automately.` Verified byte-for-byte against TBtools 2.570 for GFF3, GTF, and fallback-only fixtures. Output files are optional; the Result tab previews both tables; a directory derives `<dir>/<input_stem>.genePos.txt` and `<dir>/<input_stem>.chrLenInfo.txt`.

### Shared helpers and fixes

- `src/tools/widgets.py` — `bind_file_chooser(button, entry, window, mode, title)`; modes `open`, `save`, `folder` (directory picker).
- `src/tools/fasta_id_utils.py` — FASTA/table format detection, FASTA header streaming, header splitting, table parsing, ID simplification rules, rename-map parsing.
- `src/tools/ncbi_utils.py` — NCBI E-utilities HTTP client (`esearch`, `elink`, `efetch`), ID-list parsing, ID type detection, smart ID resolution, FASTA/GenBank record ID extraction. Uses the standard E-utilities REST API over HTTPS; no `edirect`/`datasets` CLI dependency (the development environment's EDirect was missing `xtract.Linux` and `datasets` was not installed). Biopython is used for GenBank parsing.
- `src/tools/orf_utils.py` — standard codon table, reverse complement, sequence normalization, frame translation, six-frame translations, longest stop-free peptide selection and six-frame ORF search (`find_orfs` returns 0-based end-exclusive original coordinates, frame, info, pep and nt).
- `src/tools/primer_check.py` — primer pair parsing (tab/whitespace line pairs or FASTA records), reverse/complement helpers, mismatch-aware site search (pigeonhole chunk filter + Hamming verification), amplicon search and TBtools-style formatting.
- `src/tools/gxf_sequences_extract.py` — GFF3/GTF attribute parsers (GFF3 comma lists and GTF quoted values), feature/attribute discovery, chromosome-aware grouping, feature-count filtering, flank/N-padding extraction, case-preserving reverse complement, TBtools-compatible headers and FASTA output.
- `src/tools/gxf_gene_position_info_extract.py` — two-pass TBtools-compatible gene-position/info extractor: GTF-to-GFF attribute conversion, mRNA/transcript attribute collection, chromosome feature-endpoint calculation, target-feature Parent aggregation/fallback, and preview-capped output handling. Reuses `detect_gxf_file_type`/`iter_gxf_records` from the GXF Sequences Extract module.
- `src/tools/gxf_page_base.py` — small shared GTK page base for the newer GXF tools: Result/Log accessors, Run busy state, progress pulse and `run_in_background()` worker helper.
- `src/tools/gxf_io.py` — TBtools-compatible GFF3/GTF I/O: format detection (`predictFileType`), ordered attribute parsing (`GFFAttrParser`/`GTFAttrParser`), `gtf2gff`/`gff2gtf` conversion, and `Gff3Writer`/`GtfWriter`/`GXFWriter` serialization (including the GTF quoted/unquoted difference and missing GFF3 header when using `GXFWriter`).
- `src/tools/gxf_io.py` consumers worth remembering: `gxf_mrna_feature_re_calc.py` (RecallmRNAFeature port), `gxf_region_overlap.py` (GXFproto/GXFOverlaper port with hierarchy DFS output) and `gxf_representative_id.py` (GXFToRepresentativeIDs port).
- `src/tools/gxf_re_build_from_sequences.py` — TBtools-compatible `BatchGffReconstructor` port: light FASTA index (1-based inclusive subsequences with reverse-complement fallback), `makeblastdb`/`blastn` execution and NCBI XML parsing, the hit-filter/chaining/extension algorithm, GFF3 writer and the GTK controller.
- `src/app_info.py` — shared application ID/name/version, development date, developer name/email, project URL and license ID used by About and packaging metadata.
- `src/config.py` — `ncbi_email`, `ncbi_api_key` and `smart_max_records` defaults; NCBI options are shared by all NCBI fetch pages.
- Shared FASTA reading also exists in `src/tools/fasta_subseq.py` and `src/tools/fasta_stats.py` (`iter_fasta_records`).
- Headless-verified fixes worth remembering:
  - `Gtk.TreeStore` columns must match appended row lengths; colored type tags required binding the text column to `markup`.
  - A `Gtk.PopoverMenu` must not be parented to an unrooted TreeView (CSS-node critical). It is parented on demand to the page root; do **not** unparent it in the `closed` signal — doing so detaches the action muxer and makes menu items silently do nothing.
  - `Gtk.PopoverMenu` context menus work through the window action group `win`; the popover stays parented to the page root after closing.
  - The visualize flow previously imported `gntools.tools.tree_visualizer`; the module moved to `gntools.tools.tree_visualizer.py` and all imports were corrected.
  - `open_file_with_default_app` uses non-blocking `subprocess.Popen(["xdg-open", …])`.
  - `Primer Check (Simple e-PCR)` is an empty-list leaf under `Sequence Toolkit` in `src/menu_structure.py` (rendered as a direct leaf, not a submenu). Its UI lives directly at `src/ui/pages/sequence_toolkit/primer_check_simple_e_pcr.ui` and must be loaded with menu path `("Sequence Toolkit",)`.

### Known remaining work / limitations

- Most other menu entries (GFF/GTF tools, GO/KEGG, Graphics, etc.) are placeholder `.ui` pages without controllers.
- The `Preferences` app-menu action is still a placeholder (prints to stdout); only About, Keyboard Shortcuts and the tool pages are implemented.
- `src/tools/tree_visualizer.py`: the scale bar and “Expected substitutions per site” text are currently commented out; the rest of the visualization (bootstrap color legend, title, layout) is implemented. The button is integrated and tested.
- The configuration directory is still `~/.config/tbtools`; `config.raxml_threads` exists in the config defaults but the tree pipeline currently uses fixed thread values.
- There is no application test suite; `meson test -C build` runs the Builder project's desktop-entry, AppStream and schema validation tests, while UI behavior is verified with temporary headless GTK harness scripts.

## Local TBtools reference (v2.570)

Use the local TBtools distribution kept in this checkout under `tb_tools/`
(gitignored) to inspect reference behavior when implementing GFF/GTF pages. It
is not part of this target project and must not be committed.

**Do not reverse-engineer TBtools again.** The human already produced readable
decompiled sources at `/home/kiri/Develop/TBtools-reverse/`:

- `decompiled/app/` — CFR Java sources, e.g.
  `biocjava/bioDoer/BLAST/GeneStructureReConstruct/BatchGffReconstructor.java`
  for GXF Re-build from Sequences and
  `biocjava/GUIexcutors/Gff3GUI/GffReconstructorGUIPanel.java` for its panel.
- `decompiled/resources/` — extracted `biocjava/i18n/*.properties` labels.
- `docs/` — reverse-engineering notes and tool catalog.

Read those sources directly instead of running `javap`/CFR on the jar.

- Full jar: `tb_tools/TBtools_win64_portable.2.570/TBtools_JRE1.6.jar`
- Version: **2.570** (the jar manifest main class is `biocjava.BioCJava`)
- Do not copy the reference distribution into this repository.
- The archive's bundled `jre/` and `win64/` are Windows files. On Arch Linux use system Java (tested with OpenJDK 17.0.21.1); the extracted `jre/legal` directories needed `chmod -R u+rwX` after extraction.

### Open the TBtools GUI

From a normal terminal:

```bash
cd tb_tools/TBtools_win64_portable.2.570
java -jar TBtools_JRE1.6.jar
```

Verified locally: the `TBtools-II (Toolbox for Biologists) v2.570` window appeared after about 3 seconds, with a separate `Notice` window. If another TBtools instance is open, close it first. TBtools reads `~/.TBtools/TBtools.config` and writes logs to `~/.tbtools/logs`; the launching process needs write access to those locations. Under the DSH sandbox, launch it with `danger-full-access`/approval, and wait a few seconds before checking the X11 window list with:

```bash
xprop -root _NET_CLIENT_LIST
```

Use the user's terminal if the GUI should remain open after the agent command finishes.

### Reference/CLI usage

For headless checks, invoke a TBtools class through the same jar:

```bash
cd tb_tools/TBtools_win64_portable.2.570
java -cp TBtools_JRE1.6.jar biocjava.bioDoer.GXFUtils.GxfGenomeMatch \
  --inGXF annotation.gff3 --inGenome genome.fa
```

This prints `Intersection Size`, `Difference (GXF - Fasta) Size`, `Difference (Fasta - GXF) Size`, and `Yes. The Input Files are matched.` / `No. The Input Files are NOT matched.`

To inspect an implementation, read the already-decompiled source under
`/home/kiri/Develop/TBtools-reverse/decompiled/app/` (the GXF match class is
`biocjava/bioDoer/GXFUtils/GxfGenomeMatch.java`; its GUI panel is
`biocjava/GUIexcutors/Gff3GUI/GxfGenomeMatchGUIPanel.java`). Absolute input
paths are required for worker classes because TBtools calls
`File.getParentFile()`.

To run a worker class headlessly against test inputs, compile a tiny Java
driver against the jar, for example for the reconstructor:

```java
BatchGffReconstructor b = new BatchGffReconstructor();
b.setInMRNA(new File(args[0]));
b.setInDNA(new File(args[1]));
b.setOutGff3(new File(args[2]));
b.setOutNoGoodIDFile(new File(args[3]));
b.process();
```

## UI conventions for new pages

Follow the existing pages (Fasta Subseq, Fasta Stats, Sequence Manipulate, ID tools) rather than the old Swing/TBtools look:

- Root: `GtkBox id="page_root"`, vertical, spacing 12, margins 16; header with `id="page_title"` (`title-2`) and `id="page_description"` (`dim-label`).
- Group inputs in `GtkFrame`s with inner margins 12 and spacing 8. Use horizontal entry + `...` browse button rows; entries `hexpand=true`.
- Use tabs in a `GtkNotebook` for alternative inputs (`File Input` / `Seq Input` or `File Input` / `Paste Input`).
- Execution row: `GtkButton id="run_button"` with `suggested-action` CSS + `GtkProgressBar id="progress_bar"` (`hexpand=true`, `show-text=false`). Label the button **Run** (not Start).
- Results: a bottom `GtkNotebook` with exactly two pages, **Result** first and **Log** second (no other result-tab labels such as `Text Output` / `Results` / `Output Stat Info`). Use non-editable, monospace text views with ids `result_textview` and `log_textview`; `PageLoader` finds the nearest `GtkNotebook` ancestor of `result_textview`, clears its fixed `height-request`, and makes it `vexpand`. Do not add a forced window height for page content.
- Optional output file: keep the entry optional; when blank, show the result in the Result tab. Support dropping a directory on an output entry and derive a filename such as `<input_stem>_<tool>.fasta`.
- File drag & drop: attach `Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)` to entries (and to a text view where a map file can be dropped). The drop callback receives a `Gdk.FileList`; use `value.get_files()[0].get_path()`.
- Controller constructor signature: `(self, builder, page_root, window=None)`; `self.window = window or page_root.get_root()`. Pass `self.app_window` from `PageLoader` when binding file dialogs.
- Threading: run blocking work in a daemon `threading.Thread`; return data and call `GLib.idle_add(on_task_done, …)`. Use `_start_pulse` / `_stop_pulse` with a `GLib.timeout_add` pulse timer for progress.
- Log messages use a `[ToolName]` prefix (e.g. `[Subseq]`, `[Stats]`, `[Manipulate]`, `[Simplify]`, `[Rename]`, `[Prefix]`, `[Convert]`, `[Merge]`, `[Split]`, `[Representative]`, `[PatternLocate]`, `[SSR]`, `[WindowStat]`, `[Basic]`, `[Advanced]`, `[SmartFetch]`, `[GenBankToFasta]`, `[ORFSingle]`, `[ORFBatch]`, `[TranslateCDS]`, `[SixFrame]`, `[PrimerCheck]`, `[GXFExtract]`, `[GXFMatch]`, `[GXFGenePos]`, `[GXFReBuild]`, `[GXFIDPrefix]`, `[GXFRename]`, `[GXFSelect]`, `[GXFRecall]`, `[GXFOverlap]`, `[GXFRepID]`). Validate input before disabling Run; log clear error messages.
- Text output cap: generated FASTA/text previews are capped at 1,000,000 characters with a note telling the user to set an output file; this avoids huge GtkTextViews.
- The keyboard shortcuts dialog is the `Adw.ShortcutsDialog` in
  `src/shortcuts-dialog.ui`, loaded from the GResource by `GntoolsApplication`.
  `Adw.ShortcutsItem` accelerators use the angle-bracket format
  (`<Control>w`, `<Control><Shift>t`). It lists only shortcuts; development
  time and developer are shown in About, sourced from `src/app_info.py`.
- Platform/compat: use `Gdk.Rectangle()` and set fields (constructor args emit a PyGObject deprecation warning); use `Gtk.FileDialog` (GTK 4.10+); `Gtk.WidgetPaintable` for screenshot verification.

## Headless verification recipe

The Builder project has Meson validation tests for the desktop entry, AppStream
metadata and GSettings schema. For UI behavior, use a temporary script (delete
it and any screenshots afterwards) that:

1. Registers the built GResource and imports the installed package, for example from a staged Meson install:
   add `<prefix>/share/gntools` to `sys.path`, call
   `Gio.Resource.load("<prefix>/share/gntools/gntools.gresource")._register()`,
   import `GntoolsApplication` from `gntools.main`, then create an app and
   give it a test application id (`app.set_application_id("io.github.Kiri2002.GNtools.<test>")`).
2. Points data at a temporary directory when relevant:
   `gntools.config.config.blast_db_dir = Path(tempfile.mkdtemp())` (and write fake `<db>.pin` / `<db>.nin` files as needed).
3. Loads pages directly:
   `page = app.page_loader.load(("Sequence Toolkit", "Fasta Tools"), "<Title>")`,
   then `app.page_loader.open_in_notebook(app.notebook, ("Sequence Toolkit", "Fasta Tools"), "<Title>")`.
   `PageLoader.load()` returns the page root and `_cache[...]` keeps `.controller`; the widget actually appended to the main notebook is a scroller wrapper (`page._page_scroller`), available via `notebook.get_nth_page(...)` with `_page_root`/`_result_notebook` attributes.
4. Simulates drag & drop with a tiny fake object exposing `get_files()` returning `[Gio.File.new_for_path(path)]`; calls the controller's `_on_entry_drop`.
5. Triggers `run_btn.emit("clicked")`, then waits with `GLib.timeout_add(...)`; verifies output files, log/result text and button sensitivity.
6. For layout checks, render the window with `Gtk.WidgetPaintable.new(window)` + `Gtk.Snapshot` + the native renderer, save a PNG inside the workspace (`.gitignore` ignores `*.png`), inspect it, then delete it.
7. Quits with `app.quit()` inside a timeout so the test cannot hang. Avoid rapid popup/popdown cycles in a single loop iteration; give GTK a short delay between them.

Do not run the real app for long or leave windows open on the user's desktop; the harness windows are short-lived. Do not modify real configuration or user database files.

## File map

```text
GNtools/
├── AUTHORS                      # Author
├── COPYING                      # GPL-3.0-or-later text
├── NEWS                         # Release notes
├── io.github.Kiri2002.GNtools.json  # Flatpak manifest
├── meson.build                  # GNOME Builder / Meson root build
├── README.md                    # Project README (user facing)
├── AGENTS.md                    # This agent guide
├── assets/                      # Community/README assets
├── data/
│   ├── io.github.Kiri2002.GNtools.desktop.in
│   ├── io.github.Kiri2002.GNtools.gschema.xml
│   ├── io.github.Kiri2002.GNtools.metainfo.xml.in
│   ├── io.github.Kiri2002.GNtools.service.in
│   ├── meson.build
│   └── icons/hicolor/
│       ├── scalable/apps/io.github.Kiri2002.GNtools.svg
│       └── symbolic/apps/io.github.Kiri2002.GNtools-symbolic.svg
├── po/
│   ├── LINGUAS
│   ├── POTFILES.in
│   └── meson.build
└── src/
    ├── __init__.py
    ├── main.py                  # Adw.Application, actions, shortcuts, sidebar/search, view toggles
    ├── window.py                # Gtk.Template AdwApplicationWindow
    ├── window.ui                # Main window template
    ├── shortcuts-dialog.ui      # Adw.ShortcutsDialog
    ├── gntools.in               # Installed launcher template
    ├── gntools.gresource.xml    # Window/shortcut/CSS resources
    ├── meson.build
    ├── app_info.py              # App ID/version/developer metadata
    ├── page_loader.py           # UI loading, scroller wrapper, controller dispatch, tabs
    ├── config.py                # Settings and paths
    ├── menu_structure.py        # Sidebar menu tree
    ├── style.css                # Adwaita overrides
    ├── ui/
    │   ├── pages/...            # One .ui per menu leaf (mirrors menu path)
    │   └── widgets/             # Shared widgets/templates
    └── tools/
        ├── __init__.py
        ├── widgets.py
        ├── blast_zone.py
        ├── blast_anno.py
        ├── blast_extra.py
        ├── blast_remote.py
        ├── blast_wrappers.py
        ├── blast_xml_plots.py
        ├── blast_xml_tables.py
        ├── tree_visualizer.py
        ├── tree_builder.py
        ├── fasta_extract.py
        ├── fasta_extract_recommended.py
        ├── fasta_subseq.py
        ├── fasta_stats.py
        ├── sequence_manipulate.py
        ├── fasta_id_utils.py
        ├── id_simplify.py
        ├── id_rename.py
        ├── id_prefix.py
        ├── fasta_to_table_convert.py
        ├── merge_and_split.py
        ├── fasta_get_representative.py
        ├── sequence_pattern_locate.py
        ├── ssrminer.py
        ├── fasta_window_stat.py
        ├── ncbi_utils.py
        ├── ncbi_sequence_download_basic.py
        ├── bulk_ncbi_sequence_download_advanced.py
        ├── ncbi_smart_mixed_id_fetch.py
        ├── genbank_to_fasta.py
        ├── gene_family_structure.py
        ├── genome_walking.py
        ├── go_annotation.py
        ├── go_enrichment.py
        ├── go_bingo.py
        ├── go_level_compare.py
        ├── go_level_count.py
        ├── eggnog_helper.py
        ├── enrichment_bar_plot.py
        ├── go_term_parse.py
        ├── kegg_enrichment.py
        ├── kegg_map.py
        ├── simple_enrich.py
        ├── orf_utils.py
        ├── complete_partial_orf_predict_single_mode.py
        ├── complete_orf_predict_batch_mode.py
        ├── batch_translate_cds_to_protein.py
        ├── six_frame_translate.py
        ├── primer_check.py
        ├── gxf_cat.py
        ├── gxf_fix.py
        ├── gxf_gene_density.py
        ├── gxf_gene_position_info_extract.py
        ├── gxf_genome_match_test.py
        ├── gxf_id_prefix.py
        ├── gxf_io.py
        ├── gxf_mrna_feature_re_calc.py
        ├── gxf_page_base.py
        ├── gxf_patch.py
        ├── gxf_phase_check.py
        ├── gxf_quick_diagnosis.py
        ├── gxf_re_build_from_sequences.py
        ├── gxf_region_overlap.py
        ├── gxf_rename.py
        ├── gxf_representative_gxf.py
        ├── gxf_representative_id.py
        ├── gxf_select.py
        ├── gxf_sequences_extract.py
        ├── gxf_split.py
        ├── gxf_stat.py
        └── gxf_struct_compare.py
```

## Immediate next step

There is no fixed pending feature. When the user requests the next tool/page:

1. Read the reference and locate its stub `.ui` + exact menu title in `src/menu_structure.py`.
2. Look at a neighboring controller for conventions (e.g. `sequence_manipulate.py`, `fasta_subseq.py`, `id_simplify.py`).
3. State the commit plan, implement the `.ui`, controller and `page_loader.py` branch.
4. Verify headlessly, update the status sections here if the project state changed, give the commit command, and pause with `[WAITING FOR USER TO COMMIT AND TEST]`.
