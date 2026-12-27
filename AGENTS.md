# Agent guide — GNtools (GNOME Builder project)

Working guide (agent "skill") for AI agents in this repository. Read it before
changing code; keep the status sections current as the project grows. This is
the GNOME Builder/Meson edition: app ID `io.github.Kiri2002.GNtools`, Python
package installed from `src/` as `gntools`, GTK4/libadwaita via PyGObject.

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
6. **Offer next-step choices.** After reporting the commit and push of a
   completed task, offer 2-4 concrete next-step choices so the user can pick
   what to continue with. Put the recommended option first and briefly say why
   it is recommended. Make the recommended option the default: preselect it
   when the interface supports a default, and if the user accepts, skips the
   choice, or simply replies "continue", proceed with the recommended option
   without asking again. Only start a different option when the user chooses
   it explicitly.
7. **If something fails**, ask for the terminal output / Log-tab lines and fix
   it in a follow-up patch. Do not guess silently.
8. **Verify before committing**: for Python changes, run `python3 -m py_compile`
   on changed files, a headless GTK harness for the page, and
   `meson test -C build` (must be 3/3); for Rust changes, run
   `cargo fmt --check` and only the new/changed module tests while developing
   (run the GTK test under `dbus-run-session`). Batch the full
   `cargo test`/`cargo build`/launch verification after five new tools, then
   fix any failures. Remove all temporary files, `__pycache__` and
   screenshots afterwards.
9. **When moving/renaming files**, update every import and run a static check.
10. **Keep the user's data safe.** Never touch `~/.config/tbtools` or the real
   BLAST database directory in tests; use temporary directories.
11. **Update the status sections here** when the project state changed, before
    committing the feature.
12. **No unrelated changes** (menu names, global styles, neighbouring tools).

## Application shell

- `src/main.py` — `GntoolsApplication` (`Adw.Application`, D-Bus activation);
  sidebar tool tree, fuzzy search, tabbed pages; Ctrl+W close, Ctrl+Shift+T
  restore, Ctrl+B sidebar, Ctrl+J Result/Log panel, Ctrl+Q quit.
- `src/window.py` + `src/window.ui` — `AdwApplicationWindow` with
  `AdwToolbarView`. App menu: About (`Adw.AboutDialog`), Keyboard Shortcuts
  (`Adw.ShortcutsDialog`, `src/shortcuts-dialog.ui`). Preferences is a stub.
- `src/page_loader.py` — maps menu paths to
  `src/ui/pages/<snake_case path>/<snake_case title>.ui`, wraps pages in a
  vertical `Gtk.ScrolledWindow`, clears fixed notebook heights, sets the
  Result/Log notebook to `vexpand`, prints `[PageLoader] Loading '<title>' <-
  <path>`, and dispatches controllers by exact menu title.
- `src/app_info.py` — app ID, version `0.1.0`, development date, developer,
  website `https://github.com/Kiri2002/GNtools`, license GPL-3.0-or-later.
- `src/config.py` — `ncbi_email`, `ncbi_api_key`, `smart_max_records`,
  `raxml_threads`, `eggnog_db_dir`; config dir `~/.config/tbtools`.
- Build: `meson setup build --prefix=/usr/local`, `meson compile -C build`,
  `meson install -C build`. `meson test -C build` validates desktop entry,
  AppStream and the GSettings schema only (there is no app test suite).
- Packaging: `packaging/environments/{linux,macos,windows}.yml` define the
  relocatable conda environments; `packaging/build_portable.py` installs GNtools
  files and launchers into a prefix; `packaging/launchers/` contains the Unix
  `gntools`, Windows `gntools.bat` and shared `gntools-launcher.py`;
  `packaging/make_source_archive.py` makes the fresh source tarball; and
  `.github/workflows/build-packaging.yml` builds portable Linux x86_64,
  Windows x86_64 and macOS arm64 archives through micromamba/conda-pack and
  publishes them, plus the source archive, as GitHub Release assets for tag
  `v<version>` via `softprops/action-gh-release`. Manual runs take a
  `target` choice (`all`/`linux`/`windows`/`macos`) that builds only the
  selected platform. The macOS arm64 environment
  lacks ModelTest-NG and adwaita-icon-theme (no osx-arm64 packages). Full
  builds include external CLI tools where packages exist (Windows currently
  mostly lacks them) and never include BLAST/eggNOG databases. Portable output
  is under `dist/`.
- Docs (Sphinx, two sites): `make -C docs user` -> `docs/_build/user`,
  `make -C docs developer` -> `docs/_build/developer`; regenerate the API index
  with `cd docs && python3 update_api_index.py`. Keep both builds warning-free
  and update `docs/user/tools/<group>.rst` plus `README.md` for new tools.
- `src/menu_structure.py` is a nested dict (`menu_structure`) mirroring the
  sidebar; most Graphics/Others leaves are placeholder `.ui` pages.

## Wired pages (title → module)

- Fasta Extract (Recommended) → `fasta_extract_recommended.py`
- Blast Zone → `blast_zone.py`
- Fasta Subseq (Basic) → `fasta_subseq.py`; Fasta Stats → `fasta_stats.py`
- Sequence Manipulate (Rev&Comp) → `sequence_manipulate.py`
- ID Simplify/Rename/Prefix → `id_simplify.py` / `id_rename.py` / `id_prefix.py`
- Fasta to Table Convert → `fasta_to_table_convert.py`; Merge and Split →
  `merge_and_split.py`; Fasta Get Representative →
  `fasta_get_representative.py`; Sequence Pattern Locate →
  `sequence_pattern_locate.py`; SSRminer → `ssrminer.py`; Fasta Window Stat →
  `fasta_window_stat.py`
- NCBI Sequence Download (Basic) → `ncbi_sequence_download_basic.py`; Bulk NCBI
  Sequence Download (Advanced) → `bulk_ncbi_sequence_download_advanced.py`;
  NCBI Smart Mixed-ID Fetch → `ncbi_smart_mixed_id_fetch.py`; GenBank to Fasta
  → `genbank_to_fasta.py`
- File Line Count → `file_line_count.py`; Big Text View / Big Text Preview /
  Big Table Preview → `big_file_preview.py`; File MD5Sum → `file_md5sum.py`;
  Table Transposition → `table_transposition.py`; Batch String Replace →
  `batch_string_replace.py`; Invalid Char Clean → `invalid_char_clean.py`;
  Table Column Unique → `table_column_unique.py`; Table Append →
  `table_append.py`; Pretty Table → `pretty_table.py`; Text Block Extract →
  `text_block_extract.py`; Table Cast → `table_cast.py`; Table Collapse →
  `table_collapse.py`
  Genbank Info. Extract → `genbank_info_extract.py`
  Tissue Specificity Index (TAU) Calc → `tau_calc.py`
  Expression Plot → `expression_plot.py`
  Expression Calculate (RPKM/FPKM/TPM) → `rpkm_tpm_calculate.py`
  Simple Tree View → `simple_tree_view.py`
  Newick SubTree → `newick_subtree.py`
  Simple q-PCR Summary → `qpcr_summary.py`
  Unrooted Tree Viz → `unrooted_tree_view.py`
  Expression Correlation Calc → `expression_correlation.py`
  Simple MSA Viewer → `msa_viewer.py`
  Protein Pairwise Similarity Matrix → `protein_similarity_matrix.py` (+ `blosum62_data.py`)
  Needleman Wunsch (Global Alignment) → `needleman_wunsch.py` (+ `dnafull_data.py`)
  Multiple Alignment Trimming → `msa_trim.py`
  Protein Parameter Calc → `protein_parameter_calc.py`
  Admixture Qmatrix Viz → `admixture_viz.py`
  SRA XML to Table → `sra_xml_to_table.py`
  SRA Run to Info. Tab → `sra_run_info.py`
  Differential Expression Analysis Prepare → `de_comparison_prepare.py`
  SRR Number to ENA Info. → `srr_to_ena_info.py`
  Fetch a TimeTree → `fetch_timetree.py`
  MUSCLE Wrapper / MUSCLE Wrapper Version.5 / trimAL Wrapper / IQ-Tree Wrapper → `phylo_wrappers.py`
  SAM/BAM/CRAM BIN Cov → `hts_bin_cov.py`; VCF BIN Cov → `hts_bin_cov.py`
  BAM SubSet → `bam_subset.py`
  BAM File View → `bam_view_wig.py`; BAM to Wlg → `bam_view_wig.py`
  BAM State Assessor → `bam_state_assessor.py`
  Merge BAM by Region Coverage → `merge_bam_region.py`
  Table Column Collapse → `table_column_collapse.py`
  Trans Value Sum → `trans_value_sum.py`
  Table Column(Simple) Manipulate → `table_column_select.py`
  Table Row Manipulate → `table_row_manipulate.py`
  Table Column(Batch) Manipulate → `table_column_batch_select.py`
  Table Merge → `table_merge.py`
  Zip Utils → `zip_utils.py`
  Zip Utils (split volumes) → `zip_utils.py`
  Basic PCA Analysis → `simple_pca.py`; Volcano Plot → `volcano_plot.py`
  DEGs Dist Plot → `degs_dist_plot.py`
  UpSet Plot (Up to Any Sets) → `upset_plot.py`
  Venn (Up to Six Sets) → `venn_diagram.py`
  HeatMap → `heatmap.py`
  Cubic HeatMap → `cubic_heatmap.py`
  Layout Heatmap → `layout_heatmap.py`
  Gene Location Visualize (Basic) → `gene_location_basic.py`
  Gene Location Visualize (Advanced) → `gene_location_advanced.py`
  Gene Location Visualize from GTF/GFF → `gene_location_from_gxf.py`
  Circle Gene View → `circle_gene_view.py`
  Basic Circos → `basic_circos.py`
  Grouped Distribution Plot → `grouped_distribution.py`
  SeqLogo → `seq_logo.py`
  Visualize Gene Structure (from GTF/GFF3 File) → `gene_structure_gxf.py`
  Parse MAST XML File → `mast_xml_parse.py`
  Visualize Motif Pattern (from meme.xml/mast.xml(MEME suite)) → `motif_pattern.py`
  Simple PlantCARE Classify → `plantcare_classify.py` (+ `plantcare_classes.py`)
  MEME/MAST Xml to Tab → `meme_mast_xml_to_tab.py`
  Generate Motif Matrix from Sequences → `motif_matrix_generate.py`
  Browse Matrix (Design Matrix Explorer) → `browse_matrix.py`
  ColorPicker → `color_picker.py`
  Discrete Color Scheme Generator → `discrete_color_scheme.py`
  Random Item/Figure Select → `random_item_select.py`
  PAF Viz → `paf_viz.py`
  Genome Length Filter → `genome_length_filter.py`
  Text Merge for MCScanX → `mcscanx_text_merge.py`
  Text Transformat for Micro-Synteny View → `micro_synteny_format.py`
  Multiple Synteny Plot → `multiple_synteny_plot.py`
  Dual Systemy Plot for MCscanX → `dual_synteny_plot.py`
  Prepare TGA Info. Files → `tga_color_code.py`
  eFP Browser → `efp_browser.py`
  Multiple eFP Browser → `efp_browser_multiple.py`
  UpSet Plot (Batch) → `upset_plot_batch.py`
  Genome Analysis Init → `genome_analysis_init.py`
  Genome Assembly Sequencing Data Size Recommend → `sequencing_data_recommend.py`
  e-GelImage → `egel_image.py`
  Unlimited Synteny Plot for MCScanX → `micro_synteny_plot.py`
  Multiple Micro-synteny View → `micro_synteny_view.py`
  Multi. Ab1 View → `ab1_view.py` (+ `ab1_utils.py`)
  Multi. Ab1 Align → `ab1_align.py`
  Map Genes on Genome from Sequence Files → `map_genes_on_genome.py`
  Find Gene Block Evolutionary Path by Gene Pairs → `synteny_path.py`
  Pseudo Synteny Gene Block → `pseudo_synteny_block.py`
  PPI Predict → `ppi_predict.py`
  PAF Ref. Cov Calc → `paf_ref_cov.py`
  GFA Viz → `gfa_viz.py`
  Genome Gene Dotplot → `gene_dotplot.py`
  Basic Biosequence View → `biosequence_view.py`
  Gene Structure View (Advanced) → `gene_structure_advanced.py`
  Visualize Domain Pattern (from NCBI Batch-CDD) → `cdd_domain_view.py`
  Visualize Pfam Result (from InterPro Web) → `interpro_pfam_view.py`
- Complete/Partial ORF Predict (Single Mode) →
  `complete_partial_orf_predict_single_mode.py`; Complete ORF Predict (Batch
  Mode) → `complete_orf_predict_batch_mode.py`; Batch Translate CDS to Protein
  → `batch_translate_cds_to_protein.py`; Six Frame Translate →
  `six_frame_translate.py`; Primer Check (Simple e-PCR) → `primer_check.py`
- GXF Sequences Extract → `gxf_sequences_extract.py`; GXF Genome Match Test →
  `gxf_genome_match_test.py`; GXF Gene Position & Info. Extract →
  `gxf_gene_position_info_extract.py`; GXF Re-build from Sequences →
  `gxf_re_build_from_sequences.py`; GXF mRNA Feature Re-calc →
  `gxf_mrna_feature_re_calc.py`; GXF ID Prefix → `gxf_id_prefix.py`; GXF Rename
  → `gxf_rename.py`; GXF Representative mRNA ID Select →
  `gxf_representative_id.py`; Representative GXF Obtain →
  `gxf_representative_gxf.py`; GXF Select → `gxf_select.py`; GXF Region
  Overlap → `gxf_region_overlap.py`; Gene Density Profile →
  `gxf_gene_density.py`; GXF Quick Diagnosis → `gxf_quick_diagnosis.py`; GXF
  Phase Check → `gxf_phase_check.py`; GXF Fix → `gxf_fix.py`; GXF Stat →
  `gxf_stat.py`; GXF Cat → `gxf_cat.py`; GXF Split → `gxf_split.py`; GXF Patch
  → `gxf_patch.py`; GXF Struct. Anno. Compare → `gxf_struct_compare.py`
- Gene Family Gene Structure Error Detect → `gene_family_structure.py`
- BLAST Query vs Subject / Reciprocal BLAST / The Best ID Converter →
  `blast_wrappers.py`; Regions Between Two Genomes → `blast_extra.py`;
  BLASTXML to Table → `blast_xml_tables.py`; Imitate NCBI-Web Plot / Alignment View / Dot-plot /
  Pileup Graph → `blast_xml_plots.py`; Remote BLAST (via Web) →
  `blast_remote.py`; e-Genome Walking or e-Race → `genome_walking.py`; Quick Protein Anno / Quick Gene
  Family Identification → `blast_anno.py`
- GO Annotation → `go_annotation.py`; GO Enrichment → `go_enrichment.py`; GO
  Term Parse → `go_term_parse.py`; GO Level Count → `go_level_count.py`; GO
  Level Compare → `go_level_compare.py`; Prepare GO Annotation for BiNGO in
  Cytoscape → `go_bingo.py`; Simple Enrich → `simple_enrich.py`; Enrichment Bar
  Plot → `enrichment_bar_plot.py`; eggNOG-mapper Helper → `eggnog_helper.py`;
  KEGG Enrichment Analyse → `kegg_enrichment.py`; KEGG Pathway Map Illustrate →
  `kegg_map.py`

## Implemented tools (one line each)

**FASTA / IDs**
- Extract: `seqkit grep` extract/filter by ID list; match/contain, full-word,
  case-insensitive.
- Subseq: `GeneID<TAB>ScaffoldId<TAB>Start<TAB>End`, 1-based inclusive,
  start>end → reverse complement; file/paste input.
- Stats: per-sequence length/GC/N/type + totals, N50, min/max/median; optional
  length-only output.
- Manipulate: reverse, complement, T→U, IDs/seqs only, case, one-line or wrap.
- ID Simplify (first token, cut pattern, `.version`), Rename (`old<TAB>new` map),
  Prefix (validated, header preserved).
- Convert FASTA↔table (first col ID, last col sequence); Merge/Split (records,
  file count, KB per file, `<prefix>_N.fasta`); Get Representative (regex group,
  longest per group); Pattern Locate (regex, overlap/case, 1-based inclusive);
  SSRminer (`unit-min;...`, smallest period per run, 1-based); Window Stat
  (size/overlap; GCratio, GCskew, Nratio; three files or combined table).

**NCBI / ORF / translation**
- NCBI Basic (≤100 IDs, nuccore, FASTA/GenBank), Advanced (no limit, protein
  GenBank `rettype=gp`, greedy retry), Smart Mixed-ID (prefix/GI/GeneID/free
  text → ESearch/ELink/EFetch, report TSV + audit), GenBank→FASTA (record ID +
  definition, 60-col wrap).
- ORF Single (six frames, start/stop codon toggles, min peptide, 0-based
  half-open coordinates), ORF Batch (complete ORFs, ≥33 aa, longest per
  sequence; `.Pep.fa` and `.NoORF` side files), Translate CDS (frame 1, `*`
  stops, trailing partial codon counted), Six Frame (six records + `.LongestORF`).
- Primer Check: two-line primer pairs or FASTA, Hamming mismatches, forward plus
  reverse-complement scan, TBtools-style `>>>>>>>` rows, 0-based end-exclusive.

**GXF (annotation) — most are byte-verified against TBtools 2.570**
- Sequences Extract: native GFF3/GTF parser, feature/attribute discovery,
  count/size filters, flanks with lowercase + N padding, TBtools headers.
- Genome Match: verdict exactly `GxfGenomeMatch` (all GXF seq IDs in genome,
  non-empty intersection); extra diagnostics only informational.
- Gene Position & Info.: mRNA rows + discovered attributes, `;;;` joins,
  `<ID>-NA`, GTF→GFF, fallback CDS→Parent rows.
- Re-build from Sequences: makeblastdb + `blastn -ungapped -dust no`, HSP
  strand vote, chaining/gap rules, 5'/3' extension; byte-identical (many runs).
- ID Prefix / Rename / Select: `GXFWriter` semantics, byte-identical GFF3/GTF.
- mRNA Re-calc: synthesise missing mRNA from exon-like group, source `Recall`.
- Region Overlap: `GXFproto`/`GXFOverlaper` DFS hierarchy, extend length quirk,
  optional strand ignore.
- Representative mRNA ID / Representative GXF: longest CDS per gene,
  representative records + attached features, byte-identical.
- Gene Density: midpoint binning, TBtools `BinningSlim` orders, chr-length file
  support, survives gene-free chromosomes.
- Quick Diagnosis: phase + length/UTR checks, TBtools label mapping.
- Phase Check: split corrected/problems/report/summary; `_phase_corrected` and
  `_phase_problematic` side files.
- Fix: full `GXFFix.process` + pretty sort (prefix repair, circular IDs, UTR/
  exon/gene completion, dangling split, phase processing); 23 runs verified.
- Stat: runs Fix, then per-mRNA 14-column table with introns.
- Cat: Fix each input, `.dupflag.N` renames, conflict-region files.
- Split: Fix + whitelist features, de-collapse, overlap groups, rollover rule,
  reproduces the dropped-last-record reader quirk.
- Patch: Fix both sides, compare overlap-group text, novel/deleted/patch/
  conflict files, ID-conflict second pass, timestamp normalisation.
- Struct. Anno. Compare: interval metrics, pairing modes, locus resolution,
  CSVs + BED; plots intentionally omitted; 117 runs/702 files verified.
- Gene Family Structure Error: GFF/GTF CDS extraction, self-DIAMOND, DTW/phase/
  edit-distance scorer, GSAQ + 4 side reports; Java HashMap order emulated
  (requires `diamond`).

**BLAST**
- BLAST Query vs Subject: unified replacement for Two Sequence Files, Two
  Sequence Sets, Several Sequences to a Big File and Several Sequences to
  FastQ. Accepts FASTA/FastQ files or pasted text, converts FastQ to FASTA,
  detects query/subject types, locks the compatible program (blastp/blastn/
  tblastn/blastx, no tblastx), and uses the shared 1e-5 / 500 / 250 defaults.
  Output options are checkboxes: Tabular and XML are selected by default, JSON
  and Fasta extract are optional. BLAST always runs to XML first and converts
  to Tabular/JSON locally; the optional FASTA output copies all subject
  sequences. Output defaults to `<Query>_blast_<Subject>` in the query
  directory, with `.tsv`/`.xml`/`.json`/FASTA suffixes (`.fasta` by default).
  Recognized suffixes typed in the output box are colour-coded and stripped;
  multiple selected formats produce one file per suffix. Uses max CPUs (up to
  16), a two-column layout, Stop button and 500-line Result preview.
  BLAST pages use `max_threads()` (all available CPUs, capped at 16) because
  BLAST+ scaling saturates; the Threads/CPUs controls were removed. Successful
  runs across all BLAST pages append the first 500 lines of their output file
  to the Result tab, with a truncation note when the file is longer. Local
  pages except Remote BLAST have a Stop button that kills the running process
  group.
- Reciprocal BLAST / Best ID Converter: forward+reverse BLAST or DIAMOND,
  XML→self-defined table, hardcoded 1e-5 reader filter, retention and quality
  tiers; byte-identical including side outputs.
- Several Sequences to FastQ backend helpers remain in `blast_extra.py`;
  the user-facing page is now BLAST Query vs Subject.
- Regions Between Two Genomes: FASTA index extraction, per-region BLAST,
  coordinate offsets, Java double formatting.
- BLASTXML to Table: the page always writes the 14-column Blast+ tabular
  (outfmt 6) table; the mode/summary parameters were removed from the UI.
  Selecting an XML file auto-fills `<input_stem>_blast.tsv` next to it and
  preserves a manually edited output path. Backend also retains the 22-col
  self-defined and summary writers; streaming expat parser; 54/54 converter
  runs byte-identical.
- Remote BLAST (via Web): NCBI URL API (`CMD=Put`, poll `SearchInfo`, fetch
  Alignment in Tabular/XML/JSON), retries, `<out>.log`; live
  verified. Submissions become queued task-list entries with per-task status,
  context menus (cancel queued/remove finished), bulk removal, unique output
  reservation and click-to-view result/log. Live sequence-type detection drives
  a Query|Mode|Database panel, auto-selects blastp/nr or blastn/nt and rejects
  incompatible combinations; HTML/server error responses count as failures
  instead of successes.
- e-Genome Walking / e-RACE: reads DB via `blast_extra`, hook BLAST each step,
  deterministic best-extension choice (TBtools is interactive), 3' extension,
  step log; synthetic reads verified.
- BLASTXML Visualization: XML→matplotlib figures (NCBI-style summary, dot-plot,
  pileup, and an alignment shower). All four pages have PNG/SVG/PDF checkboxes
  (PNG default), a base-name output box with live suffix preview/notice, and
  Separate files. Alignment View, Dot-plot and Pileup Graph have no Query/Hit
  ID filters. Alignment View has "Hits per query" and "Max HSPs per hit"
  limits (default 0 = unlimited), draws one query/subject panel per hit with
  HSP rectangles and links shaded by bit score plus a bit-score colorbar
  legend; the module retains the old `alignment_view` text helper. Dot-plot
  has "Hits per query" (default 0 = unlimited) and draws one panel per hit
  using a scatter point for every aligned non-gap midline position
  (query/subject coordinates, respecting strand frames). Pileup Graph also has
  "Hits per query" and draws the query as a distinct bar at the top, with the
  x-axis on top and one HSP bar row per target below (target 1 at the top).
  The NCBI-web plot uses the first query and first hit, puts the query x-axis
  on top, and reverses the y-axis. Alignment/Dot/Pileup/Imitate auto-fill
  `<input_stem>_alignment` or `<input_stem>_plot` as the base and preserve a
  manually edited name. With Separate files, merged files are still written
  and extra files go to `<base>_separated/`: per query for Imitate/Pileup, per
  query-target pair for Alignment, and per first-query hit subplot for
  Dot-plot. Only the merged figure is opened in the system viewer.
- Quick Protein Anno: DIAMOND `makedb`+`blastp` XML + summary converter;
  byte-identical. The page links to the UniProt reviewed Swiss-Prot FASTA
  download. Quick Gene Family Identification: cache (`<db>.s2s`), family
  seeding, auto-fill, Needleman-Wunsch BLOSUM62; byte-identical across many runs.

**GO & KEGG**
- GO Annotation: now uses a local eggNOG-mapper v3 (eggNOG 7) installation
  (looks for `~/Env/python/bio/bin/emapper.py` and `emapper.py` on PATH). The
  page validates/implements database status and installation
  (`download_eggnog_data.py -y --data_dir ...`, default
  `~/.local/share/gntools/eggnog-mapper`), reports local DB version vs mapper
  expected version and latest upstream (`version.py` on GitHub), and warns
  about the ~45 GB database and 16 GB RAM insufficiency. Input should be
  protein FASTA; DNA/CDS is translated in frame 1 with the standard genetic
  code table (trailing stops removed, internal stops replaced with X) and the
  translation warning is shown. Output is the eggNOG-mapper
  `.emapper.annotations` TSV by default, with optional `.emapper.gff` and a
  default-checked `.query2GO.tsv` gene→GO background table converted locally
  from that table (one mapper run for any combination). The GFF uses query CDS
  rows 1..protein length and `em_*` attributes; the background table is
  directly usable by GO Enrichment. `--selftest`
  of the installed v3 passes all four tiny-DB input types; the real integration
  was separately verified with the downloaded selftest database.
- eggNOG-mapper (local): standalone local eggNOG-mapper v3 runner with input
  FASTA, output directory/prefix, CPU threads, E-value, optional Helper-table
  auto-parse, and the shared database status/install controls.
- GO Enrichment: OBO parsing, GO levels, ancestor closure, MF/CC/BP split,
  hypergeometric + rank BH, merged final table; GO slim supported; p-values
  match TBtools except last digits (Commons Math `1-cdf` vs stable sf). The
  page checks local/upstream `go-basic.obo` versions, downloads the latest OBO
  atomically, and auto-fills the output directory from the query2GO file.
- GO Term Parse: gene↔GO tables with names/namespaces; byte-identical.
- GO Level Count / Compare: level tables and bar charts (matplotlib PNG);
  Level Count table byte-identical at level 2 (level 1 writes header instead of
  TBtools' NPE); Compare is a matplotlib chart plus an extra combined table.
- BiNGO formatter: `gene = 0000001` file incl. TBtools quirks; byte-identical.
- Simple Enrich: adds `p_value` + BH column to any count table; p-values use a
  bit-compatible Apache Commons Math hypergeometric port; byte-identical.
- Enrichment Bar Plot: `-log10(p)` horizontal bars, class colours, max-term
  filter, zero-p handling (matplotlib replacement for the jigplot window).
- eggNOG Helper: six tables from `*.emapper.annotations`; byte-identical.
  The local eggNOG-mapper run itself is covered by **GO Annotation** above.
- KEGG Enrichment: REST (`link/pathway`, `list/pathway`), hypergeometric + BH;
  new implementation (TBtools uses feijipan backend files), live-verified.
- KEGG Pathway Map: paints KEGG html/png maps with Pillow (log2FC or RGB mode),
  map html + summary htmls; synthetic fixture verified.

**Others** — File Line Count: count lines of a plain/`.gz` file or pasted
text, optional empty-line and annotation-prefix filters; output
`Number of Line:<n>` (byte-identical count to TBtools `FileLineCounts` on
plain/gz fixtures, 12/12 combinations).
- File MD5Sum: MD5 every file in a path list, `path<TAB>checksum` rows;
  checksums drop leading zero nibbles like `BigInteger(1, digest).toString(16)`,
  byte-identical to TBtools `FileMD5Sum` (including the 31-char quirk), missing
  files skipped and logged.
- Table Transposition: rotate a table, regex input separator (default `\t`),
  output separator with panel's `\t`→tab conversion, Java `String.split`
  trailing-empty semantics and the multi-character trailing-char trim quirk;
  byte-identical to TBtools `TableTransposer` on 5 separator/format cases.
- Batch String Replace: ordered regex replacements from a
  `pattern<TAB>replacement` map, optional `\b` full-word wrapping, Java `$1`
  replacement references (translated to Python callbacks); byte-identical to
  TBtools `BatchStringReplace` with full-word on/off. Malformed map lines are
  skipped instead of crashing.
- Invalid Char Clean: replace non-tab/non-ASCII with `_`, drop whitespace-only
  lines, non-BMP chars counted as two UTF-16 units (so `__`), first bad char
  per line logged; byte-identical to TBtools `FileCleaner.simplifyFile`.
- Table Column Unique: unique values of a 0-based column (regex separator),
  optional header row, stable frequency sort, optional `Count` column;
  byte-identical to TBtools `TableUniq` in all 5 mode combinations; short and
  blank lines are skipped with a log (TBtools throws AIOOBE on blank lines).
- Table Append: index table2 by key column, join its other columns with tabs,
  duplicate keys with `;`, append to each table1 row; reproduces TBtools' bug of
  skipping **table1's** key index in table2's value; byte-identical to
  `TableAppend` on 4 index combinations.
- Pretty Table: normalise separators with `\t`/`\n`/`\r` escape handling,
  optional Java-limit column split, Java split trailing-empty semantics;
  byte-identical to `TablePretty` on 5 non-from-last cases. The from-last branch
  is reimplemented sanely because TBtools always throws AIOOBE there (documented
  deviation).
- Text Block Extract: block-flag regex splitting with optional header, whole
  block text (trailing newline included) matched by contain/match and
  extract/filter, case-insensitive IDs as regexes; byte-identical to
  `TextBlockManipulator` on 6 mode combinations (including the practically
  broken TBtools match mode).
- Table Cast: long (row, column, value) table to a wide matrix, first-seen
  column/row order, `;` joins for duplicate cells, configurable NA; byte-identical
  to TBtools `TableCast`; short lines skipped instead of crashing.
- Table Collapse: group rows by key, `;`-join non-key columns, optional empty/
  duplicate removal (splitting each cell on `;` first), NA filling, header and
  comment handling; byte-identical to TBtools `TableCollasper` on 5 option
  combinations.
- Genbank Info. Extract: one row per GenBank record (18 columns), FEATURES/
  source qualifiers, missing fields empty, trailing tab per row; reproduces
  TBtools' `[line, line, ...]` multi-line quirk; byte-identical to
  `genbank2InfoTab` on a two-record fixture.
- Big File Previewer: text head view with character cap, paged text preview and
  paged aligned table preview (plain or `.gz`, header repeated per page, max 40
  columns); new GTK implementations replacing TBtools' Swing viewers.
- TAU Calc: `sum(1 - x/max)/(n-1)` per row, preferred sample = first maximum,
  Java `Double.toString` output; byte-identical to `TAUCalc` for normal and
  negative rows; invalid values write `NA` instead of crashing.
- Expression Plot: matrix + optional gene list to a multi-line expression
  figure (markers, legend, max-gene cap); matplotlib replacement for the
  interactive Expression Shower.
- Expression Calculate: counts + gene lengths to RPKM/FPKM or TPM tables;
  byte-identical to TBtools' `RPKMcalculator` and `TPMcalculator`.
- Simple Tree View: Newick to a rectangular phylogram/cladogram PNG via
  Biopython (branch-length and ladderize options, leaf labels).
- Newick SubTree: keeps listed taxa (exact or contain mode), prunes the rest,
  collapses single-child nodes with summed branch lengths, writes Newick.
- Simple q-PCR Summary: 2^-ddCt summary from sample/control Ct/gene Ct rows,
  grouping, reference group, mean/SD; byte-identical to `SimpleQPCRProcessser`.
- Unrooted Tree Viz: radial equal-angle Newick drawing with branch lengths,
  ladderize and horizontal tip labels.
- Expression Correlation Calc: Pearson correlation matrix of sample columns,
  TBtools `DecimalFormat(".####")` output; byte-identical to `ExpressionCorr`.
- Simple MSA Viewer: aligned FASTA to a block-wrapped coloured PNG with
  automatic DNA/protein palettes, block position labels and ID toggle.
- Protein Pairwise Similarity Matrix: port of TBtools' affine-gap
  Needleman-Wunsch (BLOSUM62, free end gaps) with percentage similarity matrix;
  byte-identical to `CalculateSimilarity`.
- Needleman Wunsch (Global Alignment): two sequences → EMBOSS or FASTA global
  alignment with BLOSUM62/DNAFULL and configurable gaps; byte-identical to
  `NeedleManWunschAlign`.
- Multiple Alignment Trimming: drops columns below a non-gap fraction,
  renames duplicate IDs and wraps at 60 columns; byte-identical to `trimMSA`.
- Protein Parameter Calc: length, MW, pI, instability index, aliphatic index,
  GRAVY and aromaticity per protein via Biopython ProtParam.
- Admixture Qmatrix Viz: stacked `.Q` ancestry bars with sample IDs, group
  brackets and Qratio/lexical/none sorting.
- SRA XML to Table: SRA ExperimentPackage XML to a 20-column run table plus a
  study summary; byte-identical to `ParseSRAXml2Table`, multi-root supported.
- SRA Run to Info. Tab: batches of SRA accessions via NCBI `efetch(db=sra)`
  merged into one run table; live-verified byte-identical to `SRANum2Info`.
- Differential Expression Analysis Prepare: GTK sample grouping and
  comparison builder writing `sample.info` and `comp.info` for DE analysis.
- SRR Number to ENA Info.: ENA read_run filereport metadata per accession;
  live-verified byte-identical to `GetENALinksOfSRR`.
- Fetch a TimeTree: timetree.org prune-tree upload/download over HTTPS,
  Newick validation, optional tree PNG; live-verified with three species.
- MUSCLE Wrapper / Version.5, trimAL Wrapper, IQ-Tree Wrapper: external
  executables with TBtools-compatible argument construction and missing-binary
  errors; verified with stub executables.
- SAM/BAM/CRAM BIN Cov: samtools view based per-bin alignment counts with
  Overlap/StartPos/EndPos modes and natural chromosome order.
- VCF BIN Cov: per-bin variant counts from POS/INFO END/REF length with the
  same three modes and ordering.
- BAM SubSet: samtools view -L from a BED file, sort and index; temporary
  unsorted BAM removed.
- BAM File View: samtools view header + capped records shown as text (TBtools
  leaf was only a launcher stub).
- BAM to Wlg: samtools depth -a per-base coverage written as a fixed-step WIG.
- BAM State Assessor: samtools depth genome coverage/mean depth plus
  per-gene breadth/depth expression calls, TBtools report wording.
- Merge BAM by Region Coverage: GFF-derived gene/non-gene regions, per-region
  read/covered-base selection (BY_READS/PARETO/MERGE_TWO), merged sorted BAM,
  region tables.
- Table Column Collapse: group columns via a sample map and aggregate with
  Mean/Sum/Max/Min/Var/Std; sample order uses the new `java_collections.py`
  `JavaHashSet` emulator (verified against Java on 5 orders), so results are
  byte-identical to TBtools `TableColCollaspe` for all six aggregation types.
- Trans Value Sum: sum transcript values per gene from a map, HashSet-ordered
  transcript iteration for bit-identical floats, missing transcripts add zero
  and only the first is warned about; byte-identical to TBtools `TransValueSum`.
- Table Column(Simple) Manipulate: keep listed columns by header name (or
  `Column N` without header), Tab/Comma/Space separators, gzip input; 5/5
  byte-identical to TBtools `TableColManipulator`; missing names error instead
  of NPE.
- Table Row Manipulate: extract/filter rows by match/contain/equal/bigger/
  smaller, case and regex options, sort by value list; reproduces TBtools'
  first-value-only numeric comparison; 8/8 byte-identical to
  `TableRowManipulator`.
- Table Column(Batch) Manipulate: regex column selection with first-match
  ownership and pattern-order sorting; 5/5 byte-identical to `TableColSelector`;
  empty matches error instead of crashing.
- Table Merge: multi-file key join with NA padding, merged-key column, file-name
  row, append-only filter and auto-collapse of duplicate keys; duplicated file
  entries collapse like Java's `LinkedHashMap<File, …>`; 5/5 byte-identical to
  TBtools `TableMerger`.
- Zip Utils: pack a directory recursively (entries relative to its parent) and
  unpack archives with path-traversal protection; new Python `zipfile`
  implementation replacing TBtools' `ZipUtils`.
- Zip Utils (split volumes): pack into fixed-size `.001/.002/...` volumes and
  join consecutive volumes before unpacking; own naming scheme (documented,
  not zip4j-compatible).

**Graphics** (new matplotlib implementations, PNG output)
- Basic PCA Analysis: samples × features matrix, optional per-feature z-score
  scaling, SVD PCA, PC1/PC2 scatter with explained variance and labels.
- Volcano Plot: gene/FC/p-value columns, optional log2 FC and -log10 p,
  p/FC cut-offs, up/down/not-significant colours and top-N gene labels.
- DEGs Dist Plot: comparison/up/down table, grouped red/blue bars with
  printf-style value labels and rotated comparison names.
- UpSet Plot (Up to Any Sets): `#SetName` sections, membership bitmasks,
  min-set filter, top intersections as bars over a connected dot matrix.
- Venn (Up to Six Sets): `#SetName` sections; circles for 2-3 sets and the
  classic four-ellipse layout for 4 sets, counts at raster region centroids
  with label repulsion; 5+ sets error and point to UpSet (documented
  deviation from the menu title).
- HeatMap: matrix heat map (header row/row names) with optional per-row
  z-score scaling, five colormaps, labels and colour bar; no clustering.
- Cubic HeatMap: heat map with optional row/column arrangement files; arranged
  names first in that order, leftovers appended, unknown arranged names logged.
- Layout Heatmap: sample-grid layout file (rows of samples, empty cells as
  gaps), optional old→new renaming map, one shared colour scale; strips drawn
  as separate axes.
- Gene Location Visualize (Basic): chr/start/end/ID table, chromosome bars
  with midpoint gene marks and optional labels; matplotlib PNG.
- Gene Location Visualize (Advanced): chromosome bars with colour-mapped gene
  markers, optional heat strips and gene-to-gene link arcs.
- Gene Location Visualize from GTF/GFF: GFF3/GTF via `iter_gxf`, gene/mRNA/both
  features drawn as blocks on chromosome bars with optional labels.
- Circle Gene View: circular chromosome ideogram from the basic gene table,
  arcs proportional to chromosome length, radial gene ticks and labels.
- Basic Circos: chromosome-length arcs with adjustable gaps, optional feature
  ticks and quadratic link curves; matplotlib PNG.
- Grouped Distribution Plot: long-format group/value table (header optional,
  gzip), input/alphabetical order, Bar (mean ± SEM/SD with points), Box,
  Violin and Swarm plots via matplotlib; no significance letters.
- SeqLogo: equal-length aligned FASTA, DNA/protein detection, per-column
  information content (bits) with frequency-scaled coloured letters; gaps
  ignored, N/X counted; matplotlib PNG.
- Visualize Gene Structure (from GTF/GFF3 File): gene models from GFF3/GTF
  (mRNA/transcript + exon features), intron lines, exon boxes, strand chevrons
  and optional gene/transcript filtering.
- Parse MAST XML File: MAST XML `<sequences>`/`<hit>` parsing into a motif
  region table and a SeqID/SeqLength/MotifId/Start/Length table; both
  byte-identical to TBtools' MastParser outputs.
- Visualize Motif Pattern (from meme.xml/mast.xml): static motif-hit figure
  for MEME and MAST XML, sequence lines, coloured motif blocks, motif numbers,
  max-motif filter.
- Simple PlantCARE Classify: appends TBtools' category/sub-category to each
  PlantCARE row from the bundled 98-entry table; short rows get NA instead of
  crashing.
- MEME/MAST Xml to Tab: MEME or MAST XML to SeqID/SeqLength/MotifId/Start/
  Length TSV, byte-identical to `MEMESuiteXMLtoTab` for both formats.
- Generate Motif Matrix from Sequences: equal-length sequences to a MEME
  letter-probability matrix for DNA/RNA/Protein; byte-identical to
  `GenerateMotifFromSequences`, unequal lengths rejected with a clear error.
- Browse Matrix: paged aligned viewer for large numeric/design tables,
  configurable separator/comment prefix/rows per page, header repeated, max 40
  columns, gzip; reuses `big_file_preview.table_page`.
- ColorPicker: `GtkColorDialogButton` colour chooser reporting HEX, 0-255 RGB
  and 0-1 RGB, with clipboard copy buttons; replaces Swing `ColorSelector`.
- Discrete Color Scheme Generator: append `r,g,b` per unique value of a chosen
  column, golden-angle HSV colours, keeps repeated values consistent.
- Random Item/Figure Select: animated random draw from a pasted list, optional
  removal of the winner; GTK-only, no files.
- PAF Viz: PAF alignments as a dot-plot style PNG with cumulative query/target
  chromosomes, colour modes, strand colouring, min-length filter and natural
  name/length sorting.
- Genome Length Filter: length listing plus min-length FASTA/GXF filtering;
  filtered FASTA and GXF lines match TBtools' `ExtractFasta` behaviour.
- Text Merge for MCScanX: plain/GXF/collinear merges; plain and GXF byte-identical
  to `PrepareFileFromMCScanXtoTBtools`, collinear pair-set verified.
- Text Transformat for Micro-Synteny View: gene-pair or BLAST tabular to linked
  region table; byte-identical to `FormatTranformerForMultipleGffViewer`.
- Multiple Synteny Plot: stacked genome tracks from a layout + simplified GFF
  with gene-pair arcs and highlighted genes.
- Dual Systemy Plot for MCscanX: two-genome chromosome tracks from CTL + GFF
  with colour-coded collinear blocks, block-size filter and gene labels.
- Prepare TGA Info. Files: unique TGA colours to a colour-code table plus a
  swatch preview; table byte-identical to TBtools `parseColorCode`.
- eFP Browser: recolours TGA sample regions by one gene's expression with a
  low/mid/high scale and writes a separate legend PNG.
- Multiple eFP Browser: same painting for any number of genes, one PNG per
  gene plus a shared-legend contact sheet.
- UpSet Plot (Batch): one ID list per file becomes a set; reuses the UpSet
  drawing with min-overlap and max-intersection filters.
- Genome Analysis Init: genome/CDS/PEP FASTA + representative GFF3 with optional
  ID prefix; all four outputs byte-identical to `GenomeAnalysisInit`.
- Sequencing Data Size Recommend: HiFi/HiC/UltraLong depth and data-size report
  from genome size, ploidy, heterozygosity and assembly objective; report text
  byte-identical to `AssemblyGenomeDataSizeRecommand` (96/96 combos).
- e-GelImage: simulated agarose gel from per-lane fragment sizes using TBtools'
  log-size placement, optional labels and size annotations.
- Unlimited Synteny Plot for MCScanX: per-gene micro-synteny panels across any
  number of genomes with gene arrows and collinear links.
- Multiple Micro-synteny View: linked-region pairs as paired gene tracks with a
  shaded band, highlighted genes and per-panel titles.
- Multi. Ab1 View: stacked Sanger chromatograms from ABIF trace channels with
  base calls, using the shared `ab1_utils.read_ab1` reader.
- Multi. Ab1 Align: global alignment of all reads to the first read as a
  coloured base grid with substitution/insertion highlighting and block
  splitting.
- Map Genes on Genome from Sequence Files: BLAST-based new implementation (no
  TBtools 2.570 reference); best hit per gene plus chromosome map and TSV.
- Find Gene Block Evolutionary Path by Gene Pairs: layered gene-block path
  across ordered genomes with rank grouping, minimum block size and links.
- Pseudo Synteny Gene Block: BLAST flanking query genes against a subject
  genome, assign best hits to subject genes and draw the mined block.
- PPI Predict: transfer a subject interaction network to a query proteome via
  reciprocal BLAST, confidence tiers, score filtering and cartesian products.
- PAF Ref. Cov Calc: reference base coverage from `cg:Z:` CIGAR tags with
  interval merging; byte-identical to `PafRefBaseCoverCalc`.
- GFA Viz: GFA segments (LN tag or sequence length) and links as a BFS-ordered
  box grid with orientation-coloured directed arrows.
- Genome Gene Dotplot: gene-rank dot plot between two genomes from a gene
  table, pair file and optional chromosome layout, with confidence colours,
  highlights and mirror mode.
- Basic Biosequence View: FASTA/length-table sequence tracks with coloured
  domain blocks, renaming map, Newick ordering, line styles and shapes.
- Gene Structure View (Advanced): GFF3/GTF gene models with exon numbers,
  strand arrows and optional protein-domain rows mapped through exons, plus
  renaming and Newick ordering.
- Visualize Domain Pattern (from NCBI Batch-CDD): protein tracks with CDD
  concise-table domain blocks, optional short-name filter and keep-all mode.
- Visualize Pfam Result (from InterPro Web): InterProScan TSV hits as protein
  tracks with signature-coloured domain blocks and optional filtering.

**Blast Zone** — local BLAST DB manager (`Gtk.TreeStore`, context menus, DnD
groups, create/rename/delete, multi-DB BLAST, Stop) plus seqkit/mafft/
modeltest-ng/raxml-ng tree pipeline and PNG tree viewer. Database creation
accepts FASTA or FastQ; FastQ is converted to the `.fasta` backup first.
Output formats are checkboxes (Tabular/XML/JSON/Fasta extract; Tabular and XML
default) and the BLAST program is a read-only `Auto`/detected-mode label. BLAST
runs to XML first and converts locally. Fasta extract writes all subject
sequences from the selected database(s), preserving a typed FASTA suffix.
**Merge** (default on) writes one file per format for all databases; when off,
files use `<base>_<database>.<ext>`. The output box shows suffix and compact
database-suffix previews on a separate line (full names in the tooltip) and
defaults to `<Query>_blast`. Long database-list names are shortened while the
type tag stays visible. The tree pipeline reads subject IDs from the XML result (not tabular),
extracts their sequences from `<database>.fasta`, and de-duplicates duplicate
sequence IDs across selected databases before alignment. If DNA and protein
databases are mixed, DNA subject sequences are translated to protein
(six-frame, longest ORF) for the tree while Fasta extract stays raw; a tooltip
on the tree button appears only in that mixed case.

## Rust port (in progress)

**Port goal:** deliver functional, correct, usable tools rather than
byte-for-byte parity with the Python or TBtools implementations. The Python app
is a reference for intended behavior and feature scope; the Rust port may use
existing crates or a different implementation when the function is correct. Do
not reimplement complex algorithms or preserve Python bugs solely to match its
code. Keep tests focused on correct behavior and document intentional
differences.

- `rust/` is a separate Cargo crate (`gntools-rs`), not part of the Meson
  build. It currently implements the GTK4/libadwaita app shell: the existing
  `window.ui`, `shortcuts-dialog.ui`, `style.css` and every
  `src/ui/pages/**/*.ui` page are compiled into the binary by `build.rs`
  (pages use the `/io/github/Kiri2002/GNtools/pages/` resource prefix);
  `rust/src/menu.rs` is generated from `src/menu_structure.py` (its two items
  are marked `#[rustfmt::skip]` to keep generated formatting stable); sidebar
  search and tool tabs work. `rust/src/page_loader.rs` mirrors the Python
  snake_case page mapping, loads the real page, sets the title/description and
  makes labels/read-only text views selectable. File Line Count is ported
  end-to-end (plain/gzip files or pasted text, empty/annotation filters,
  optional output file, Result/Log, file choosers, path drop targets and the
  background pulse runner) in `rust/src/pages/file_line_count.rs`. File MD5Sum
  is ported end-to-end (multi-file add/drop, TBtools-compatible MD5 without
  leading zero nibbles, missing-file skips, live worker log lines and
  Result/Log tabs) in `rust/src/pages/file_md5sum.rs`. Invalid Char Clean is
  ported end-to-end (ASCII blank-line skip, non-tab/non-ASCII replacement with
  UTF-16 non-BMP `__`, optional output file, file choosers/drop targets and
  live worker logs) in `rust/src/pages/invalid_char_clean.rs`. Table Cast is
  ported end-to-end (file/paste input, Python-compatible splitlines, tab-field
  trailing-empty trimming, first-seen row/column order, duplicate `;` joins,
  configurable NA, optional output file) in `rust/src/pages/table_cast.rs`.
  Table Append is ported end-to-end (two-file key-column join, duplicate-key
  `;` joins, TBtools column-skip quirk, short-row warnings, optional output
  file) in `rust/src/pages/table_append.rs`. Table Column Unique is ported
  end-to-end (file/paste input, regex separator, header/comment handling,
  stable frequency sort, optional counts, short-line logs, optional output
  file) in `rust/src/pages/table_column_unique.rs`. Table Collapse is ported
  end-to-end (regex separator, header/comment handling, duplicate-row merging,
  remove empty/duplicate and retain-first flags, NA filling, short-line logs,
  optional output file) in `rust/src/pages/table_collapse.rs`. Table
  Column(Simple) Manipulate is ported end-to-end (header-name or `Column N`
  selection, negative indices, tab/comma/space separators, plain/gzip input,
  comment/blank skipping, unknown-column and malformed/short-line logs,
  optional output file) in `rust/src/pages/table_column_select.rs`. Table
  Column(Batch) Manipulate is ported end-to-end (regex pattern list with
  first-match ownership, Match/Contain modes, case sensitivity, pattern/input
  sorting, gzip input, short-line parity, optional output file) in
  `rust/src/pages/table_column_batch_select.rs`. Table Row Manipulate is ported
  end-to-end (header/`Column N` selection, Match/Contain/Equal/Bigger/Smaller
  conditions, case/regex pattern handling, Extract/Filter modes, ID-list
  sorting, gzip input, short-line logs, optional output file) in
  `rust/src/pages/table_row_manipulate.rs`. TAU Calc is ported end-to-end
  (expression matrix file input, per-row TAU, preferred sample, invalid-value
  logs, JDK 17 `Double.toString` output, optional output file) in
  `rust/src/pages/tau_calc.rs`. Genbank Info. Extract is ported end-to-end
  (plain/gzip GenBank files, 18-column metadata rows, source/FEATURES
  qualifiers, TBtools multi-line/terminator quirks, optional output file) in
  `rust/src/pages/genbank_info_extract.rs`. Table Transposition is ported
  end-to-end (comment/blank skipping, regex input/output separators, ragged
  rows, Java split semantics, multi-character separator trim quirk,
  directory-output `.transposed.xls` fallback, optional output file) in
  `rust/src/pages/table_transposition.rs`. Pretty Table is ported end-to-end
  (file/paste input, regex input separator, escaped output separators,
  optional column limit and from-last splitting, capture-group `null` cells,
  optional output file) in `rust/src/pages/pretty_table.rs`. Batch String
  Replace is ported end-to-end (ordered `pattern<TAB>replacement` rules,
  full-word wrapping, Java `$0`/`$n` backreferences, backslash escapes,
  skipped unusable map lines, optional output file) in
  `rust/src/pages/batch_string_replace.rs`. Text Block Extract is ported
  end-to-end (block-flag regex splitting, header retention, contain/match and
  extract/filter modes, case-sensitive literal vs case-insensitive regex IDs,
  optional output file) in `rust/src/pages/text_block_extract.rs`. Expression
  Calculate (RPKM/FPKM/TPM) is ported end-to-end (counts + gene lengths,
  RPKM/FPKM/TPM normalisation, missing/zero-length skips, default
  `Expression_Normalized.tab` output, JDK double formatting) in
  `rust/src/pages/expression_calculate.rs`. Expression Correlation Calc is
  ported end-to-end (Pearson sample-column matrix, Python-compatible NaN
  handling, Java/TBtools four-decimal formatting, default
  `CorrelationMatrix.tab` output, 100k-character result preview) in
  `rust/src/pages/expression_correlation.rs`. Expression Plot is ported
  end-to-end (matrix header/row parsing with Python errors, optional gene-list
  matching and unknown-ID logs, max-gene truncation, tab20 multi-line Cairo
  PNG with markers/rotated sample labels/outside legend/title, default
  `ExpressionPlot.png` output and suffix completion, Result/Log text) in
  `rust/src/pages/expression_plot.rs`. Volcano Plot is ported end-to-end
  (tab-separated gene/fold-change/p-value columns with Python parsing and
  validation errors, optional log2 fold-change and -log10 p-value axes,
  strict cutoff classification, top-significance labels, tab20-independent
  alpha scatter groups with dashed cutoffs, 150-dpi Cairo PNG, default
  `VolcanoPlot.png` output, and Result/Log text) in
  `rust/src/pages/volcano_plot.rs`. Its full UI was moved from the obsolete
  `graphics/volcano_plot.ui` path to the active
  `graphics/omic_data_viz/volcano_plot.ui` path so both apps can load it.
  DEGs Dist Plot is ported end-to-end (comparison/up/down table with
  physical-line skip logs, Python `%`-format value labels with fallback,
  grouped red/blue bars, 45-degree comparison labels, Matplotlib-compatible
  sticky-zero limits, variable figure sizing, collision-aware legend, default
  `DEGsDistPlot.png` output, Result/Log totals) in
  `rust/src/pages/degs_dist_plot.rs`. HeatMap is ported end-to-end (shared
  Python-compatible matrix reader, population-std row z-scores, Viridis/RdBu/
  Coolwarm/YlGnBu/Magma colormaps, clipped Cairo cells with nearest-neighbour
  edges, row/column labels, colorbar with Matplotlib-style expansion and
  labels, variable figure sizing, default `HeatMap.png` output, Result/Log
  summaries) in `rust/src/pages/heatmap.rs`. Basic PCA Analysis is ported
  end-to-end (row/column-name options, population-std scaling, shared row
  scaling, centered sample Gram matrix + Jacobi eigendecomposition, PC1/PC2
  scores and explained-variance percentages matching NumPy, 150-dpi Cairo
  scatter with labels/zero lines, default `PCAplot.png` output, Result/Log
  text) in `rust/src/pages/simple_pca.rs`. PCA component signs are arbitrary;
  the Rust port deterministically makes each component's largest-magnitude
  sample score positive, so a component may be mirrored relative to NumPy's
  LAPACK SVD. Cubic HeatMap is ported end-to-end (row/column arrangement
  files with Python duplicate/order semantics, missing-name logs, the shared
  Viridis heatmap renderer with a #333333/1.2 border and 26-inch height cap,
  default `CubicHeatMap.png` output, Result/Log text) in
  `rust/src/pages/cubic_heatmap.rs`. Layout Heatmap is ported end-to-end
  (sample-grid layout with per-row strips and gaps, optional renaming map,
  missing-sample logs, one shared Viridis scale, repeated gene labels,
  tight-cropped multi-strip Cairo rendering with a shared colorbar and default
  `LayoutHeatMap.png` output, Result/Log text) in
  `rust/src/pages/layout_heatmap.rs`, with the multi-strip renderer in
  `rust/src/pages/heatmap.rs`. Simple Tree View is ported end-to-end (Newick
  parsing with comments, quoted labels and unnamed leaves; Biopython-compatible
  ladderization and branch/unit depths; rectangular phylogram/cladogram with
  repeated leaf labels, optional title and 150-dpi Cairo axes; default
  `SimpleTree.png` output; Result/Log text) in
  `rust/src/pages/simple_tree_view.rs`. The Python source passes the obsolete
  Biopython singular `unit_branch_length` keyword for cladograms and the
  branchless fallback; the Rust port uses the intended unit-branch behavior,
  so both modes render instead of raising a TypeError. Unrooted Tree Viz is
  ported end-to-end (reuses the shared Newick parser and ladderizer,
  Biopython-compatible branch/unit depths and leaf-count angular sectors,
  radial equal-angle layout, horizontal left/right leaf labels, optional
  title, 8x8-inch fit followed by tight cropping, default `UnrootedTree.png`
  output and Result/Log text) in `rust/src/pages/unrooted_tree_view.rs`. The
  Python source has the same obsolete unit-branch keyword, so its radial
  cladogram and branchless fallback fail; the Rust port renders them. Newick
  SubTree is ported end-to-end (shared parser now retaining numeric internal
  confidence labels; exact/contain taxon matching; pruning, unary-node
  collapse with branch-length summing and name/confidence transfer; Python
  `:g` branch-length formatting with root lengths omitted; default
  `SubTree.nwk` output and suffix rules; Result/Log text including the emitted
  Newick) in `rust/src/pages/newick_subtree.rs`. UpSet Plot (Up to Any Sets)
  is ported end-to-end (`#`/`>` section parsing with duplicate-set merging,
  empty section headings ignored without changing the current set, exact
  membership and intersection counting, minimum-set filtering, count/key
  sorting, maximum-intersection limiting, full-figure Cairo bar chart and dot
  matrix with title/axis labels/count labels and the original colors, default
  `UpSetPlot.png` output, Result/Log text) in `rust/src/pages/upset_plot.rs`; the
  complete shared UI was moved from the stale
  `graphics/upset_plot_up_to_any_sets.ui` path to the active
  `graphics/venn_and_upset_plot/upset_plot_up_to_any_sets.ui` path, replacing
  the stub so both apps can load it. UpSet Plot (Batch) is ported end-to-end
  (file-list or pasted path input with blank/comment skipping, one set per
  file named by basename, duplicate-name last-file-wins logs, per-file ID
  counts, sorted IDs written to a temporary `#Set` file and cleaned up after
  rendering, reuse of the regular UpSet renderer, default `UpSetBatch.png`
  output and Result/Log text) in `rust/src/pages/upset_plot_batch.rs`. Venn
  (Up to Six Sets) is ported end-to-end (shared `#`/`>` set parser, circle
  geometry for two/three sets and the tuned four-ellipse layout, 320×320
  raster region centroids, 80-pass label repulsion, palette colours with
  matching alpha fills and outlines, centered title, default
  `VennDiagram.png` output, suffix completion and Result/Log text) in
  `rust/src/pages/venn_diagram.rs`. Like Python, five or more sets produce an
  error that points to UpSet, despite the menu title; the Rust port matches
  that behavior. Simple HMM Search is ported end-to-end (new Others-root page
  with protein FASTA, Pfam ID list, Pfam-A.hmm and output-table inputs;
  streaming NAME/ACC/DESC HMM-record filtering before parsing; in-process
  `hmmer-pure-rs` 0.8.1 sequential search with HMMER 3.4 defaults; PFAM table
  output matching hmmsearch 3.4, default `TBtools.SimpleHMM.Result.xls` next to
  the protein FASTA or in a chosen output directory, and Result/Log summaries)
  in `rust/src/pages/simple_hmm_search.rs`. HMM fixtures under
  `rust/tests/fixtures/simple_hmm_search/` come from `hmmer-pure-rs` test data.
  One Step Build a ML Tree is ported end-to-end against TBtools' MUSCLE ->
  trimAL -> IQ-TREE pipeline (FASTA input; output prefix resolution; Auto
  model -> MFP plus +R/+ASC; UltraFast/Standard bootstrap; AUTO or numeric
  threads; in-process `muscle` 5.3.0 crate alignment; trimAL `-automated1
  -fasta -keepheader`; IQ-TREE `-redo`; streaming tool logs; final Newick
  preview; default `<input_stem>.MLTree` prefix; Result/Log text) in
  `rust/src/pages/one_step_ml_tree.rs`. The unused Python
  `tree_builder.py` modeltest-ng/raxml-ng helper was not followed.
  NCBI Sequence Download (Basic) is ported end-to-end (ID parsing with
  inline comments and duplicate reporting; at most 100 IDs; Fasta/GenBank
  `nuccore` fetches through NCBI E-utilities; accession-version retries, GI
  and free-text queries; optional output file and `ncbi_basic.fasta`/
  `ncbi_basic.gb` output-directory fallback; 1,000,000-character Result
  preview with truncation warning; per-ID failure logs and Result/Log text)
  in `rust/src/pages/ncbi_sequence_download_basic.rs`, with the reusable NCBI
  client in `rust/src/pages/ncbi_utils.rs` and a small JSON reader in
  `rust/src/pages/json.rs`. `ncbi_email`/`ncbi_api_key` come from
  `~/.config/tbtools/config.json` or `GNTOOLS_NCBI_EMAIL`/
  `GNTOOLS_NCBI_API_KEY`; `GNTOOLS_NCBI_CURL` overrides the runtime curl
  executable for tests.
  The remaining Sequence Toolkit pages are ported end-to-end. Bulk NCBI
  Sequence Download (Advanced) lifts the 100-ID cap, supports `nuccore` and
  `protein` queries with Fasta/GenBank output (`rettype=gp` for protein
  GenBank), greedy free-text retry and the `ncbi_advanced.fasta`/`.gb`
  output-directory fallback. NCBI Smart Mixed-ID Fetch detects GeneID, GI,
  accession and free-text inputs, resolves them through ESearch and ELink
  (including gene and cross-database links), and writes a sequence file,
  `smart_fetch_report.tsv` and `smart_fetch_audit.txt`; its Options dialog
  saves the NCBI email/API key and `smart_max_records` to
  `~/.config/tbtools/config.json` while preserving other keys
  (`GNTOOLS_SMART_MAX_RECORDS` overrides the per-ID limit); audit timestamps
  use local time. GenBank to Fasta supports file and pasted input, a
  Biopython-compatible GenBank/GenPept parser (record ID from
  VERSION/ACCESSION/LOCUS precedence, DEFINITION with its final period
  removed, and upper-cased ORIGIN sequence), FASTA pass-through, and
  `<input_stem>_from_genbank.fasta`/`genbank.fasta` fallbacks. Primer Check
  (Simple e-PCR) parses two-line or FASTA primer pairs, scans with Hamming
  mismatches, and writes TBtools-style `>>>>>>>`/`<<<<<<<` product rows. Gene
  Family Gene Structure Error Detect extracts CDS from GFF3/GTF plus genome,
  translates, runs self-DIAMOND, computes the GSAQ scorer and writes the GSAQ
  table and four side reports; it requires a `diamond` executable on PATH or
  via `GNTOOLS_GENE_FAMILY_DIAMOND`. The shared NCBI layer in
  `rust/src/pages/ncbi_utils.rs` now also provides ELink, the smart mixed-ID
  resolver and config read/write. The pages live in
  `bulk_ncbi_sequence_download_advanced.rs`, `ncbi_smart_mixed_id_fetch.rs`,
  `genbank_to_fasta.rs`, `primer_check.rs` and
  `gene_family_structure.rs`.
  The four Sequence Toolkit ORF Prediction pages are ported end-to-end.
  Complete/Partial ORF Predict (Single Mode) performs six-frame ORF searches
  with start/stop toggles, a positive minimum peptide length, 0-based
  end-exclusive coordinates and partial-end markers, formatting wrapped
  `>nt`/`>aa` blocks with the 1,000,000-character Result preview. Complete
  ORF Predict (Batch Mode) requires complete ≥33 aa ORFs, picks the longest
  per sequence, writes CDS/`.Pep.fa`/`.NoORF` files, protects the input from
  overwrite and previews all three sections. Batch Translate CDS to Protein
  translates complete frame-1 codons, preserves headers, warns about trailing
  partial codons and uses `<input_stem>_protein.fasta`. Six Frame Translate
  supports file/paste input, writes the six ordered frame records plus a
  longest stop-free ORF per sequence, and uses
  `<input_stem>.six_frame.fa`/`.LongestORF`. Shared Python-compatible FASTA
  and ORF logic is in `rust/src/pages/fasta_id_utils.rs` and
  `rust/src/pages/orf_utils.rs`; the pages are
  `complete_partial_orf_predict_single_mode.rs`,
  `complete_orf_predict_batch_mode.rs`, `batch_translate_cds_to_protein.rs`
  and `six_frame_translate.rs`.
  Simple
  q-PCR Summary
  is ported
  end-to-end (first-seen sample grouping, skip logs, 2^-ddCt mean/Stdev, JDK
  double formatting, default `qPCR_Summary.tab` output, 100k-character result
  preview) in `rust/src/pages/qpcr_summary.rs`. Table Merge is ported
  end-to-end (multi-file key joins, NA padding, merged-key/file-name rows,
  duplicate-file de-duplication, append-only filtering, optional key-column
  removal, duplicate-key auto-collapse, tab/comma/space separators, default
  `MergedTable.tsv` output) in `rust/src/pages/table_merge.rs`. Zip Utils is
  ported end-to-end (recursive directory packing, default `<directory>.zip`,
  archive unpacking with the archive directory default, path-traversal and
  absolute-member refusal, stored/deflate/bzip2/LZMA reading) in
  `rust/src/pages/zip_utils.rs`. Sequence Manipulate (Rev&Comp) is ported
  end-to-end (file/paste FASTA, first-token IDs and Query fallback,
  reverse/complement/RNA/case transforms, Only IDs/Only Seqs, wrapping,
  optional output and directory derivation, 1M-character preview) in
  `rust/src/pages/sequence_manipulate.rs`. Fasta Stats is ported end-to-end
  (file/paste FASTA, per-record GC/N/lowercase counts, sequence typing,
  min/max/mean/median, N50, per-record and keep-only-length output, directory
  derivation) in `rust/src/pages/fasta_stats.rs`. Fasta Subseq (Basic) is
  ported end-to-end (FASTA input, tab/whitespace region tables, 1-based
  forward/reverse-complement extraction, region diagnostics, missing-scaffold
  warnings, 60-column output, 20k preview) in
  `rust/src/pages/fasta_subseq.rs`. ID Simplify is ported end-to-end
  (FASTA/table format detection, full-header parsing, first-token IDs,
  remove-from/version simplification, duplicate/table diagnostics, 1M preview)
  in `rust/src/pages/id_simplify.rs`. ID Prefix is ported end-to-end (FASTA
  input, required/whitespace-checked prefix, full-header splitting with
  descriptions, Query/Unnamed fallbacks, 60-column output, 1M preview) in
  `rust/src/pages/id_prefix.rs`. ID Rename is ported end-to-end (map text or
  loaded map files, tab/whitespace map parsing, last-key-wins, malformed-map
  diagnostics, renamed/unchanged/duplicate/unused summary, header description
  preservation, 60-column output, 1M preview) in `rust/src/pages/id_rename.rs`;
  Fasta to Table Convert is ported end-to-end (FASTA/table directions with
  format checks, file/paste input, malformed-row diagnostics, 60-column FASTA
  output, directory derivation, 1M preview) in
  `rust/src/pages/fasta_to_table.rs`. Merge and Split is ported end-to-end
  (multi-file FASTA merge with empty-file warnings, record/file-count/KB split
  modes, shared busy state, directory naming, prefix normalization, 1M
  preview) in `rust/src/pages/merge_and_split.rs`. Fasta Get Representative is
  ported end-to-end (regex grouping with capture/whole-match fallback,
  first-seen order, longest sequence per group, unmatched/no-match warnings,
  1M preview) in `rust/src/pages/fasta_get_representative.rs`. Sequence
  Pattern Locate is ported end-to-end (overlap/case options, character-based
  1-based inclusive coordinates, zero-length skipping, max-pattern filtering,
  Unicode mapping, TSV output, 1M preview) in
  `rust/src/pages/sequence_pattern_locate.rs`. SSRminer is ported end-to-end
  (unit-min pattern parsing, manual tandem-repeat scanner with overlap
  filtering, max-length skipping, 1M preview) in
  `rust/src/pages/ssrminer.rs`. Fasta Window Stat is ported end-to-end
  (incremental sliding windows, GC/GC-skew/N ratios, prefix directory output
  with three files, 1M preview) in `rust/src/pages/fasta_window_stat.rs`.
  Fasta Extract (Recommended) is ported end-to-end (in-process mmft
  extraction with exact/regex matching, ID sanitization, 10k-line ID-file
  truncation, filter/contain/case flags, seqkit-style FASTA output with
  spaces/tabs and empty records preserved, FASTQ normalization, blank pattern
  IDs ignored, same-path protection, optional 50k result dialog; the Full
  Word checkbox is intentionally unused like Python) in
  `rust/src/pages/fasta_extract_recommended.rs`. GXF ID Prefix is ported
  end-to-end (GFF3/GTF detection, shared ordered parser/writer, chromosome and
  ID/Parent or gene_id/transcript_id prefixing, coordinate normalization,
  quoted GTF output, default and directory output paths) in
  `rust/src/pages/gxf_id_prefix.rs`, with the shared parser/writer in
  `rust/src/pages/gxf_io.rs`. GXF Rename is ported end-to-end (pasted or
  file-based rename maps with paste precedence, ordered rewriting of ID/Parent/
  gene_id/transcript_id/name values, per-occurrence rename counts, malformed
  map diagnostics, default and directory output paths) in
  `rust/src/pages/gxf_rename.rs`. GXF Select is ported end-to-end (whole-line
  ID lists with paste precedence, ID/Parent or transcript_id/gene_id matching,
  GFF3 header/GTF unquoted output, default and directory output paths) in
  `rust/src/pages/gxf_select.rs`. GXF Region Overlap is ported end-to-end
  (region parsing with extend/strand handling, hierarchy-ordered original-line
  output, GTF grouping conversion, duplicate/fake IDs, descendant inclusion,
  region markers) in `rust/src/pages/gxf_region_overlap.rs`; the shared
  `rust/src/pages/gxf_io.rs` now preserves original lines and provides
  `gtf_to_gff` grouping conversion. GXF Quick Diagnosis is ported end-to-end
  (CDS phase validation with strand-aware ordering, CDS length/UTR checks,
  short problem labels, stable issue ordering, diagnosis table output) in
  `rust/src/pages/gxf_quick_diagnosis.rs`; the optional CPC2 step remains
  unavailable. GXF mRNA Feature Re-calc is ported end-to-end (exon-like group
  detection, synthesized Recall mRNA records, attribute merge/copy, self-parent
  IDs, existing-ID filtering, normalized GFF3 output, skipped-record warnings)
  in `rust/src/pages/gxf_mrna_feature_re_calc.rs`. GXF Phase Check is ported
  end-to-end (strand-aware CDS phase validation/correction, corrected and
  problematic outputs, report and problematic-summary writers, output-directory
  handling, and the no-CDS division-by-zero quirk) in
  `rust/src/pages/gxf_phase_check.rs`. GXF Fix is ported end-to-end (full
  TBtools pipeline: position sorting, circular/duplicate checks, repeated
  prefix removal, gene cleanup, mRNA recall, UTR/exon/gene completion,
  duplicate-ID suffixing, dangling split, phase processing, pretty sorting with
  Java HashSet order emulation, and live stage logs) in
  `rust/src/pages/gxf_fix.rs`, with parity fixtures under
  `rust/tests/fixtures/gxf_fix/`. GXF Stat is ported end-to-end (runs the GXF
  Fix pipeline, then writes per-mRNA gene/exon/intron/CDS/UTR statistics,
  deterministic first-seen mRNA order, default/directory output paths and live
  Fix stage logs) in `rust/src/pages/gxf_stat.rs`. GXF Cat is ported end-to-end
  (Fix each input, `.dupflag.N` ID/Parent suffixing, cross-file overlap
  regions, conflict files with `DupSource`, merge output and live logs) in
  `rust/src/pages/gxf_cat.rs`. GXF Split is ported end-to-end (Fix, keep
  transcript/exon/CDS features, original-order attribute emission,
  multi-`Parent` expansion, overlap groups, rollover split files, GTF
  conversion, dropped-final-record and empty-trailing-file quirks) in
  `rust/src/pages/gxf_split.rs`. GXF Patch is ported end-to-end (Fix both
  inputs, merged region comparison, novel/delete/patch timestamps, glued
  conflict markers, two-pass duplicate-ID splitting, headerless outputs and
  GTF support) in `rust/src/pages/gxf_patch.rs`. GXF Genome Match Test is
  ported end-to-end (file/paste inputs, auto field-order detection/swapping,
  exact-verdict matching, normalized-ID/coordinate diagnostics, duplicate
  genome IDs and exact reports) in `rust/src/pages/gxf_genome_match.rs`. GXF
  Gene Position & Info. Extract is ported end-to-end (local reader and GTF
  conversion, target feature matching, mRNA attribute joins/fallback rows,
  chromosome lengths, preview truncation, output-path protections and
  warnings) in `rust/src/pages/gxf_gene_pos.rs`. GXF Sequences Extract is
  ported end-to-end (feature/attribute discovery with an Initialize step,
  feature grouping and count filters, flank extraction with lowercase/N
  padding and reverse-strand handling, TBtools headers, optional output files,
  overwrite checks and Result truncation warnings) in
  `rust/src/pages/gxf_sequences_extract.rs`. GXF Re-build from Sequences is
  ported end-to-end using LOSAT's in-process `blastn` library and typed HSPs
  (no BLAST+ executables or `makeblastdb`): first-hit strand voting,
  search-range grouping, internal-gap search, 5'/3' extension quirks, TBtools
  exon records, no-good IDs, inline/file outputs and directory-derived output
  names in `rust/src/pages/gxf_rebuild.rs`. GXF Representative mRNA ID Select
  is ported end-to-end (GFF3/GTF conversion, full-feature target patterns,
  per-gene longest-transcript selection with stable ties, `#TBtools#` ID
  stripping, parent fallback/warnings, no-parent rows and default/directory/
  explicit outputs) in `rust/src/pages/gxf_representative_id.rs`. Representative
  GXF Obtain is ported end-to-end (in-process representative-ID selection,
  original-line filtering for representative mRNAs, target/attaching features
  and gene records, attach-pattern disabling, GFF3/GTF support and
  default/directory/explicit outputs) in
  `rust/src/pages/gxf_representative_gxf.rs`. Gene Density Profile is ported
  end-to-end (representative-GXF selection, midpoint binning, first-seen
  no-length-file bins, optional chromosome-length files with max lengths and
  ascending extra-end bins, float count formatting and output/log summaries)
  in `rust/src/pages/gxf_gene_density.rs`. GXF Struct. Anno. Compare is ported
  end-to-end (GFF3/gzip inputs, gene scopes, overlap modes, interval metrics,
  bridge pruning, locus resolution, change-log/summary/BED/curation CSV
  outputs, run-name inference and validation) in
  `rust/src/pages/gxf_struct_compare.rs`. BLAST Query vs Subject is ported
  end-to-end with LOSAT's in-process `run_makeblastdb`/`run_collect` API
  (FASTA/FastQ files or paste, type detection and program selection, shared
  defaults, output suffix handling, XML/TSV/JSON conversion and FastA
  extraction) in `rust/src/pages/blast_query_vs_subject.rs`, with shared
  helpers in `rust/src/pages/blast_defaults.rs` and the BLAST XML converter in
  `rust/src/pages/blast_xml.rs`; the Stop button stays disabled because the
  LOSAT search call is not cancellable. BLASTXML to Table is ported
  end-to-end (input/output choosers and drops, automatic
  `<input_stem>_blast.tsv` naming, directory fallback, exact 14-column table
  and result text, worker errors) in `rust/src/pages/blast_xml_to_table.rs`;
  the shared converter also implements the backend TBtools `tb` and summary
  modes with Java double and HashMap-order parity. Reciprocal BLAST and The
  Best ID Converter are ported end-to-end (LOSAT in-process forward/reverse
  searches with parsed database IDs, self-defined tables, reciprocal
  filtering, mapping and quality-tier outputs, default prefixes and exact
  result/log text) in `rust/src/pages/blast_reciprocal.rs` and
  `rust/src/pages/best_id_converter.rs`; their Stop buttons and DIAMOND
  checkboxes are disabled. The current Python `best_id_converter` helper is
  missing from `blast_wrappers.py`; the Rust page follows the last working
  implementation. Regions Between Two Genomes is ported end-to-end with
  LOSAT's in-process per-region searches, TBtools-compatible `.TBtools.fa`/
  `.fai` genome indexes, indexed region extraction, blastn/tblastx tab6
  output with offset adjustment, default output naming and exact result/log
  text in `rust/src/pages/regions_between_two_genomes.rs`. Quick Protein Anno
  is ported end-to-end with LOSAT in-process blastp, retained intermediate
  XML, DIAMOND-compatible summary definitions and the e-value 0.001 hit-limited
  summary table in `rust/src/pages/quick_protein_anno.rs`. Quick Gene Family
  Identification is ported end-to-end with LOSAT's in-process BLASTP:
  `<db>.s2s` self-BLAST cache,
  FASTA ID simplification, auto-fill with standard global BLOSUM62
  affine-gap alignment via `bio` 4.2.2, ID-set/FASTA/q2s outputs, default
  prefix and exact result/log text in `rust/src/pages/quick_gene_family.rs`; its DIAMOND
  checkbox is disabled. Shared FASTA index helpers are in
  `rust/src/pages/fasta_index.rs` and the protein-alignment helpers in
  `rust/src/pages/protein_align.rs`. e-Genome Walking / e-RACE is ported
  end-to-end with LOSAT's in-process `blastn`/`makeblastdb`, reads-database
  creation/reuse (`.nhr` detection), FASTA/FASTQ reads and FASTQ conversion,
  deterministic extension selection, default `extended_sequence.fa` output and
  exact step/result/log text in `rust/src/pages/e_genome_walking.rs`.
  BLASTXML Visualization (Alignment View, Dot-plot, Imitate NCBI-Web Plot and
  Pileup Graph) is ported end-to-end with Cairo PNG/SVG/PDF rendering, default
  output base and suffix preview, limit validation, separate query/pair/subplot
  files, merged/separated result text and viewer opening in
  `rust/src/pages/blast_xml_plots.rs`; its retained `alignment_view` text helper
  matches Python. The pages have no Query/Hit filter entries, so the first
  query/hit is used like Python. BLAST plots use Cairo through the direct
  `cairo-rs` 0.22 dependency with `png`, `pdf` and `svg` features.
  Remote BLAST (via Web) is ported end-to-end with FASTA parsing and type
  detection, mode auto-fix/locking, the NCBI URL API submit/poll/fetch loop
  through the system `curl` executable (override with
  `GNTOOLS_REMOTE_BLAST_CURL`), retries, result/log files, unique default
  outputs and a queued task list with live logs, result previews, duplicate
  output refusal, queued/finished removal and context-menu actions in
  `rust/src/pages/remote_blast.rs`. The headless test uses a stub curl script,
  so the actual NCBI service is not contacted by tests.
  Blast Zone is ported end-to-end in `rust/src/pages/blast_zone.rs` with the
  flat `db_groups.json` config and helper backend in
  `rust/src/pages/blast_zone_core.rs`: the `~/.config/tbtools/config.json`
  `blast_db_dir` (default `~/.config/tbtools/blast_dbs`, override
  `GNTOOLS_BLAST_DB_DIR`), grouped database tree with checkbox selection,
  context menus, group drag-and-drop, FASTA/FastQ database creation/rename/
  delete, auto mode detection, default output naming,
  suffix/database-suffix previews, merged or per-database Tabular/XML/JSON/
  Fasta-extract outputs, a Stop control for the external Modeltest-NG/
  RAxML-NG stages, and live logs/results.
  Database creation and searches use LOSAT's in-process
  `run_makeblastdb`/`run_collect` API (the same approach as the other Rust
  BLAST pages), not BLAST+ executables; the BLAST Stop button is disabled
  because the LOSAT search call cannot be cancelled.
  The tree pipeline extracts unique subject IDs from XML with the in-process
  `mmft` crate, gathers/deduplicates reference FASTAs, translates mixed
  DNA/protein references with the shared six-frame longest-ORF helper,
  aligns with the in-process `mafft-rs` crate, then runs `modeltest-ng` and
  `raxml-ng` (`GNTOOLS_ZONE_TREE_TOOL_DIR` override), streams RAxML
  logs/bootstrap progress, and unlocks visualization from the
  `.raxml.support` file. The mmft/MAFFT stages cannot be interrupted by the
  tree Stop button; it can stop the external Modeltest-NG/RAxML-NG stages.
  `rust/src/pages/blast_tree.rs` renders the Newick
  tree as a 300-dpi Cairo PNG with midpoint rooting, ladderize, support
  colours/legend and a title. The headless page test uses a temporary
  database/group config and runs an in-process LOSAT search. The ignored
  `pages::blast_zone::tests::live_tree_pipeline_uses_mmft_mafft_modeltest_raxml`
  test (run with `--ignored`) builds synthetic sequences through the full
  database → BLAST XML → mmft → mafft-rs → Modeltest-NG → RAxML-NG pipeline
  when those external tools are available.
  Simple MSA Viewer is ported end-to-end in `rust/src/pages/msa_viewer.rs`:
  equal-length aligned FASTA parsing with Python's name fallback and error
  messages, DNA/protein palette detection, 150-dpi Cairo block rendering with
  fill/colour/ID/title options, default `MSAView.png` output selection,
  drag-and-drop input/output entries, background logs and result/error text.
  Its backend tests cover parsing, output paths and PNG figure sizing.
  Pages not listed above still open a placeholder.
  `rust/src/pages/mod.rs` provides the page dispatch and the shared `RunState`
  background runner (including main-thread delivery of worker log messages).
  The Python app remains the canonical implementation.
  A Sequence Toolkit parity audit covered all 42 menu titles. Fixes from that
  audit include Biopython VERSION/ACCESSION/LOCUS GenBank IDs shared by the
  NCBI and GenBank pages, seqkit-style Fasta Extract FASTA formatting
  (spaces/tabs and empty records preserved, blank pattern IDs ignored), shared
  Python-compatible integer/float literal parsing (underscores between digits
  and Unicode decimal digits), GXF Re-build startup logs, genome invalid-UTF-8
  ignoring, Unicode-digit ID normalization, coordinate normalization in
  Split/Patch, CR-only line-ending handling, GXF Select early busy guard, and
  Phase Check report-time timestamps plus local Smart Mixed-ID timestamps.
  Shared literal parsing is in `rust/src/pages/python_numeric.rs` and shared
  GenBank ID precedence in `rust/src/pages/genbank_utils.rs`.
  A follow-up parity close-out added shared file choosers with Python
  `last_dir` persistence, a `fancy-regex` fallback for Python regex
  constructs plus Go/seqkit regex translation, bzip2/xz/zstd Fasta Extract
  inputs, `os.path.splitext`-compatible filename stems, CPython
  repr/Unicode predicates and final-sigma lowercasing, arbitrary-length
  integer parsing with exact `BigInt` GXF/window/limit handling, and NCBI HTTP
  response-body/`JSONDecodeError` error text. Shared helpers are in
  `file_chooser.rs`, `python_regex.rs`, `go_regex.rs`, `python_stem.rs`,
  `python_unicode.rs` and `python_numeric.rs`. Remaining known differences are
  listed in `rust/README.md`.
- Dependencies: Rust 1.92+, GTK4/libadwaita development files,
  `glib-compile-resources`, crates `gtk4` 0.11, `libadwaita` 0.9, `flate2` 1,
  `hmmer-pure-rs` 0.8.1 (in-process HMMER 3.4 port), `cairo-rs` 0.22 (png, pdf
  and svg), `losat` 0.2 (in-process BLAST+ reimplementation), `mafft-rs` 0.3
  (in-process MAFFT alignment), `mmft` 0.9 with default features disabled and
  the zstd feature enabled (in-process FASTA/FASTQ reading/writing), `md-5`
  0.10, `muscle` 5.3.0
  (in-process MUSCLE 5.3; crates.io release yanked and pinned in `Cargo.lock`),
  `regex` 1, `fancy-regex` 0.22, `bzip2` 0.6, `lzma-rust2` 0.26,
  `unicode-general-category` 1, `zstd` 0.13 (mmft feature and tests),
  `num-bigint` 0.4, `num-traits` 0.2, `bio` 4.2.2 and `zip` 9 (deflate,
  bzip2 and lzma features).
  Runtime `curl` is required for Remote BLAST's NCBI HTTPS requests and the
  NCBI E-utilities client (`GNTOOLS_REMOTE_BLAST_CURL` and
  `GNTOOLS_NCBI_CURL` override their executable paths).
  Blast Zone uses LOSAT in-process for database creation/search and
  `mmft`/`mafft-rs` in-process for tree sequence extraction/alignment; its
  remaining external tree tools are `modeltest-ng` and `raxml-ng`, and
  `GNTOOLS_ZONE_TREE_TOOL_DIR` selects their executable directory for testing
  or non-standard installations.
  One Step Build a ML Tree aligns in-process with the `muscle` 5.3.0 crate and
  runs external `trimal` and `iqtree` from PATH; `GNTOOLS_ML_TREE_TOOL_DIR`
  selects their executable directory for testing or non-standard
  installations.
  For HMMER-based workflows, use the `hmmer-pure-rs` crate in-process instead of
  invoking external `hmmer` executables.
  Build with `cargo run --manifest-path rust/Cargo.toml` (see
  `rust/README.md`). Tests: `cargo test --manifest-path rust/Cargo.toml`
  (GTK page test runs under `dbus-run-session` and skips if no display).
  The Rust binary does not use Python at runtime. Windows Rust/GTK4
  compilation has not been verified yet.

## Shared helpers

- `widgets.py` — `bind_file_chooser(button, entry, window, mode, title)`, modes
  `open`/`save`/`folder`.
- `blast_defaults.py` — shared BLAST defaults (`DEFAULT_EVALUE = 1e-5`,
  `DEFAULT_MAX_TARGET_SEQS = 500`, `DEFAULT_MAX_ALIGNMENTS = 250`), output
  formats (`Tabular`/`XML`/`JSON` → outfmt 6/5/15, default Tabular),
  `max_threads()` (available CPUs capped at 16), `head_lines()` for the
  500-line Result preview, `run_process`/`run_cancellable` (Stop button and
  process-group termination), FASTA/FastQ detection and conversion helpers,
  the scientific/plain e-value entry
  behaviour (`apply_blast_defaults`, `attach_evalue_entry`, `evalue_text`),
  record-wise FASTA type detection (wrapped protein lines are not mistaken for
  DNA) and the query/subject → BLAST program matrix.
- `fasta_id_utils.py` — FASTA/table detection, header/table parsing, ID
  simplification, rename maps.
- `ncbi_utils.py` — E-utilities client, ID detection/resolution, record IDs
  (Biopython for GenBank).
- `orf_utils.py` — codon table, reverse complement, frames, six-frame ORFs.
- `primer_check.py` — primer parsing, mismatch-aware amplicon search/format.
- `gxf_io.py` — GFF3/GTF detection, ordered attrs, `gtf2gff`/`gff2gtf`,
  `Gff3Writer`/`GtfWriter`/`GXFWriter` (header/quote differences).
- `gxf_page_base.py` — `GxfPageController`: Result/Log accessors, busy state,
  pulse progress, `run_in_background(worker, done)`.
- `gxf_sequences_extract.py` / `gxf_gene_position_info_extract.py` — GXF parsers
  reused by other GXF tools.
- `gxf_re_build_from_sequences.py` — FASTA index, BLAST runner, XML parser and
  the reconstructor algorithm.
- `blast_xml_tables.py` — streaming BLAST XML reader + Java double formatting
  (`_java_double_to_string`) reused by GO/KEGG/simple enrichment.
- `go_enrichment.py` — OBO/level/ancestor engine and `GoEnrichment._padjust`
  reused by GO Term Parse, Level tools and KEGG enrichment.
- `simple_enrich.py` — `_hypergeom_pvalue`, the Commons Math-compatible test.
- Float parity: Python 3.12 `sum()` uses compensated summation, which differs
  from Java's sequential `+=`; use explicit loops when a float result must be
  byte-identical to TBtools (see `qpcr_summary._mean`).
- `tree_visualizer.py` / `tree_builder.py` — tree PNG drawing and pipeline.

## Known limitations / remaining work

- Placeholder pages: Graphics has 41 implemented leaves and 4 placeholders
  (the four MCScanX wrappers); Others has 57 implemented leaves
  and 16 placeholders, all documented as deliberate skips in
  `docs/user/tools/graphics.rst` / `docs/user/tools/others.rst`:
  Phylogenetics pipelines that still need bundled APG data or an internal
  Gblocks port, RNAfold (ViennaRNA), MEME Suite wrappers, DESeq2 and TBtools'
  plugin marketplace/AI services.
- `Preferences` action prints to stdout.
- `tree_visualizer.py`: scale bar and "Expected substitutions per site" text are
  commented out.
- Config dir still `~/.config/tbtools`; tree pipeline uses fixed thread counts.
- No app test suite; `meson test` only validates packaging metadata.
- Deliberate deviations: e-Genome Walking uses a deterministic selection;
  BLASTXML Visualization / GO Level Count/Compare / Enrichment Bar Plot use
  matplotlib PNGs instead of jigplot SVG/TIFF; GO Enrichment p-values differ in
  the last digits; KEGG Enrichment is REST-based; KEGG maps are new drawings;
  eggNOG-mapper is an external v3 dependency (eggNOG 7 database managed by GO Annotation); a few TBtools crashers (e.g. GO Level Count level 1, short emapper rows) now produce
  empty tables or log-and-skip.
- Rust port parity notes: user regex fields use the shared `regex`/
  `fancy-regex` wrapper for Python look-around, backreferences, conditionals
  and `\Z`, and Fasta Extract translates Go/seqkit ASCII Perl classes and
  `\Q...\E`; a few engine-specific regex corners remain. GXF
  coordinates/counts, GXF comparison metrics and user-facing window/limit
  fields (including ORF minimum peptide, merge/split counts and primer
  mismatch limits) use exact arbitrary-precision `BigInt` values through
  parsing, validation, logs and user-visible outputs; remaining bounded
  `i64`/`usize` conversions are for values that index in-memory data or
  drive loops (sequence widths, table row/column indices, NCBI smart
  max-record selection, BLAST HSP coordinates and phase fields).
  Read-first pages keep existing outputs where Python
  truncates them. See the "Known differences from the Python app" section in
  `rust/README.md`.

## Local TBtools reference (v2.570)

Use the local distribution in `tb_tools/` (gitignored; never commit it). **Do
not reverse-engineer TBtools again**: readable decompiled sources live at
`/home/kiri/Develop/TBtools-reverse/decompiled/app/` (Java) and
`decompiled/resources/` (i18n); notes are under `docs/`.

- Jar: `tb_tools/TBtools_win64_portable.2.570/TBtools_JRE1.6.jar`
  (manifest main `biocjava.BioCJava`). Archive contains Windows `jre/`/`win64/`;
  use system Java (OpenJDK 17 tested).
- Launch: `cd tb_tools/TBtools_win64_portable.2.570 && java -jar TBtools_JRE1.6.jar`
  (needs write access to `~/.TBtools` and `~/.tbtools/logs`; use the user's
  terminal and `danger-full-access` under the sandbox).
- Worker CLI example:
  `java -cp TBtools_JRE1.6.jar biocjava.bioDoer.GXFUtils.GxfGenomeMatch --inGXF a.gff3 --inGenome g.fa`
  (absolute input paths required).
- Java driver pattern for verification:

  ```java
  BatchGffReconstructor b = new BatchGffReconstructor();
  b.setInMRNA(new File(args[0]));
  b.setInDNA(new File(args[1]));
  b.setOutGff3(new File(args[2]));
  b.setOutNoGoodIDFile(new File(args[3]));
  b.process();
  ```

  Compile against the jar with `javac -cp <jar>` and run with
  `java -cp <jar>:.`; fixtures in temporary directories.

## UI conventions

- Root: `GtkBox id="page_root"`, vertical, spacing 12, margins 16; header
  `page_title` (`title-2`) and `page_description` (`dim-label`, wrap).
- Group inputs in `GtkFrame`s (inner margins 12, spacing 8); entries plus
  **icon-only** browse buttons (`document-open-symbolic`,
  `document-save-symbolic`, or `folder-open-symbolic` for directories) with
  a `tooltip-text`; never use a literal `...` label, entries `hexpand`.
- Execution row: `GtkButton id="run_button"` (`suggested-action`) +
  `GtkProgressBar id="progress_bar"` (`hexpand`, `show-text=false`,
  **`valign=center`** so it aligns with the button).
- Bottom `GtkNotebook`: exactly **Result** then **Log**, non-editable monospace
  `result_textview`/`log_textview`; no forced `height-request`.
- Optional output path: blank → Result tab or derived name; support directory
  drops and deriving `<input_stem>_<tool>.<ext>`.
- Drag & drop: `Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)` on
  entries/text views; `value.get_files()[0].get_path()`.
- Controller: `(self, builder, page_root, window=None)`; `self.window = window
  or page_root.get_root()`; PageLoader passes `self.app_window`.
- Threading: `run_in_background`/daemon thread + `GLib.idle_add`; pulse
  progress. Log prefixes like `[Subseq]`, `[GOEnrich]`, `[KEGGMap]`, etc.
- Preview caps: 100k–1,000,000 chars with a note to use an output file.
- Shortcuts dialog: `Adw.ShortcutsDialog` in `src/shortcuts-dialog.ui`;
  accelerators use `<Control>w` style.
- Use `Gtk.FileDialog` (GTK 4.10+), `Gdk.Rectangle()` fields (not constructor
  args), and `Gtk.WidgetPaintable` for screenshots.
- **Escape `<`/`>` in `.ui` text** (`&lt;query_stem&gt;`, `&lt;TAB&gt;`) and
  `&` as `&amp;`; invalid XML silently breaks page loading.
- Keep `.ui` files loadable with `xml.etree.ElementTree` and validate every
  edited page with a `Gtk.Builder` load.

## Headless verification recipe

Use a temporary script (delete it and any screenshots afterwards):

1. Stage the package: `mkdir .tmp_pkgroot && ln -s ../src .tmp_pkgroot/gntools`,
   then `sys.path.insert(0, ...)` and import `gntools.*`.
2. For PageLoader checks, `PageLoader(Path("src/ui/pages"), None).load(path,
   title)`; controller is stored on `page.controller`.
3. Build pages directly with `Gtk.Builder.add_from_file(<ui>)`; instantiate the
   controller with `(builder, page_root, window)`; set entries/views; emit
   `run_button.clicked`; poll with `GLib.timeout_add`; assert output files,
   Result/Log tabs and log text.
4. Compare against TBtools by compiling a small Java driver against the jar and
   diffing outputs (byte-for-byte where documented; tolerance or sorted
   comparison for HashMap order/float tails).
5. Render layout with `Gtk.WidgetPaintable` + `Gtk.Snapshot` + native renderer,
   save PNG in the workspace, inspect, delete.
6. Quit via `GLib.timeout_add(...)` so tests cannot hang; keep windows
   short-lived; never modify real config or DB directories.

## File map

```text
GNtools/
├── meson.build, README.md, AGENTS.md, COPYING, NEWS, AUTHORS
├── io.github.Kiri2002.GNtools.json      # Flatpak manifest
├── .github/workflows/build-packaging.yml # portable/source release builds
├── packaging/                           # conda envs, launchers, source packer
├── rust/                                # in-progress Rust/GTK4 port
├── docs/                                # Sphinx user + developer guides
├── assets/                              # README assets
├── data/                                # desktop, metainfo, schema, service, icons
├── po/                                  # gettext scaffold
└── src/
    ├── main.py, window.py, window.ui, shortcuts-dialog.ui
    ├── page_loader.py, menu_structure.py, config.py, app_info.py
    ├── style.css, gntools.in, gntools.gresource.xml, meson.build
    ├── ui/pages/…                       # one .ui per menu leaf
    ├── ui/widgets/                      # shared widgets
    └── tools/
        ├── widgets.py, gxf_page_base.py, fasta_id_utils.py, ncbi_utils.py
        ├── orf_utils.py, primer_check.py, gxf_io.py, tree_visualizer.py
        ├── blast_zone.py, blast_wrappers.py, blast_extra.py, blast_anno.py
        ├── blast_xml_tables.py, blast_xml_plots.py, blast_remote.py
        ├── genome_walking.py, gene_family_structure.py
        ├── go_annotation.py, go_enrichment.py, go_term_parse.py
        ├── go_level_count.py, go_level_compare.py, go_bingo.py
        ├── simple_enrich.py, enrichment_bar_plot.py, eggnog_helper.py
        ├── kegg_enrichment.py, kegg_map.py
        ├── fasta_*.py, id_*.py, sequence_*.py, ssrminer.py, merge_and_split.py
        ├── ncbi_*.py, bulk_ncbi_*.py, genbank_to_fasta.py
        ├── complete_*.py, batch_translate_cds_to_protein.py, six_frame_translate.py
        └── gxf_*.py
```

## Immediate next step

No fixed pending feature. When asked for the next tool:

1. Find its exact menu title in `src/menu_structure.py` and its `.ui`.
2. Read the decompiled source under `/home/kiri/Develop/TBtools-reverse/`.
3. Follow the neighbouring controller conventions, implement the `.ui`,
   controller and `page_loader.py` branch.
4. Verify headlessly, update this guide, `docs/user/tools/<group>.rst`
   and the API index, then commit and push the completed change.
