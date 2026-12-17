<p align="center">
  <img src="data/icons/hicolor/scalable/apps/io.github.Kiri2002.GNtools.svg" alt="GNtools logo" width="300">
</p>

<h1 align="center">GNtools</h1>

GNtools implements a modern Python / GTK4 / libadwaita rewrite of the TBtools bioinformatics desktop toolkit. It provides a GNOME Adwaita interface with a searchable tool sidebar, tabbed tool pages, multi-database BLAST, phylogenetic tree building and a growing set of FASTA utilities.
> **Status:** active development. The tools listed under [Implemented tools](#implemented-tools) are wired to controllers and working; the remaining menu entries are placeholder pages.

## Requirements

- Linux desktop with GTK 4.10 or newer and libadwaita (Wayland or X11)
- Python 3.10 or newer
- Python packages: PyGObject (`gi` with GTK 4, Adw, Gdk, GLib, Gio), `matplotlib`, `biopython`
- External command-line tools, only needed by the tools that call them:
  - BLAST+: `makeblastdb`, `blastn`, `blastp`, `blastx`, `tblastn`
  - Phylogenetic tree pipeline: `seqkit`, `mafft`, `modeltest-ng`, `raxml-ng`
  - `xdg-open` (Linux) or `open` (macOS) to open the visualized tree image

The NCBI fetch pages talk to the NCBI E-utilities REST API over HTTPS; no
`edirect` or `ncbi-datasets-cli` installation is required.

Install example (Debian / Ubuntu):

```bash
sudo apt install python3 python3-gi gir1.2-gtk-4.0 gir1.2-adw-1
python3 -m pip install matplotlib biopython

# Install BLAST+, seqkit, MAFFT, modeltest-ng and RAxML-NG with your package
# manager or conda, and make sure they are available on PATH.
```

## Quick start

Open this directory in GNOME Builder and press **Run**, or build/install it with Meson:

```bash
meson setup build --prefix="$HOME/.local"
meson compile -C build
meson install -C build
gntools
```

The application is a single-instance GTK application with D-Bus activation support through the installed service file. It prints `[GNtools] Window ready (pid …)`, page-loading messages and full tracebacks for controller errors.

## GNOME Builder / Meson

The repository is a GNOME Builder Meson project with application ID `io.github.Kiri2002.GNtools`. Open the project directory in GNOME Builder, or build/install manually:

```bash
meson setup build --prefix=/usr/local
meson compile -C build
meson install -C build
```

The install contains the `gntools` launcher, Python package and UI under `<prefix>/share/gntools/gntools`, a GResource bundle, a desktop entry, AppStream metadata, scalable and symbolic application icons, a D-Bus service file, a GSettings schema, a translation scaffold and documentation.

The repository also carries the Builder-generated Flatpak manifest (`io.github.Kiri2002.GNtools.json`) and the D-Bus service template used for session activation.

## Using the app

- Use the sidebar tree or the search box to find a tool; clicking a tool opens it in a tab.
- `Ctrl+W` closes the current tab and `Ctrl+Shift+T` restores the last closed tab.
- **Main Menu → Keyboard Shortcuts** opens the shortcut reference window, listing the active shortcuts.
- The header bar has buttons to show/hide the sidebar and the current page's **Result / Log** panel. Keyboard shortcuts: `Ctrl+B` toggles the sidebar and `Ctrl+J` toggles the Result/Log panel. The hidden state is remembered when switching between pages.
- Pages are wrapped in a vertical scroller. Tool pages can be taller than the window; the main window keeps its normal size and the page content scrolls.
- Tool pages generally provide drag & drop or a `...` browse button for file inputs, a **Run** button with a progress bar, and **Log** / output tabs.
- Some file outputs are optional: when no output file is set, the result is shown in the text output tab.
- Text outputs are capped at 1,000,000 characters; set an output file to save a large result in full.

## Implemented tools

| Menu path | Tool | What it does |
|---|---|---|
| BLAST → BLAST GUI Wrapper → Blast Zone | Blast Zone | Manages local BLAST databases (groups, drag & drop, create, rename, delete), runs multi-database BLAST, then builds a phylogenetic tree with seqkit, MAFFT, modeltest-ng and RAxML-NG and opens the tree image in the system viewer. |
| Sequence Toolkit → Fasta Tools → Fasta Extract (Recommended) | Fasta Extract (Recommended) | Extracts or filters FASTA sequences by ID list / ID ranges using `seqkit grep`, with extract/filter, match/contain, full-word and case-insensitive options. |
| Sequence Toolkit → Fasta Tools → Fasta Subseq (Basic) | Fasta Subseq (Basic) | Extracts subsequences from a FASTA using a `GeneID<TAB>ScaffoldId<TAB>StartBp<TAB>EndBp` table. Coordinates are 1-based inclusive; `StartBp > EndBp` returns the reverse complement. |
| Sequence Toolkit → Fasta Tools → Fasta Stats | Fasta Stats | Computes per-sequence and overall statistics (length, GC content, N count, sequence type, totals, min/max/mean/median length, N50). “Keep Only Sequence Length” writes a two-column ID/length table. |
| Sequence Toolkit → Fasta Tools → Sequence Manipulate (Rev&Comp) | Sequence Manipulate (Rev&Comp) | Reverse, complement, RNA conversion (T→U), upper/lowercase, IDs only, sequences only, and one-line or fixed-width sequence formatting. |
| Sequence Toolkit → Fasta Tools → ID Simplify | ID Simplify | Simplifies FASTA or table IDs: keeps the first token by default, optionally cuts at a “remove from” pattern, and optionally strips trailing `.digit` version suffixes. |
| Sequence Toolkit → Fasta Tools → ID Rename | ID Rename | Renames sequence IDs from an `OldName<TAB>NewName` map (paste, load a file, or drop a file); unmatched IDs are kept unchanged and descriptions are preserved. |
| Sequence Toolkit → Fasta Tools → ID Prefix | ID Prefix | Prepends a required prefix to every sequence ID; sequence descriptions are preserved. |
| Sequence Toolkit → Fasta Tools → Fasta to Table Convert | Fasta to Table Convert | Converts FASTA to a two-column ID/sequence TSV table, or a table (first column ID, last column sequence) back to FASTA. |
| Sequence Toolkit → Fasta Tools → Merge and Split | Merge and Split | Merges multiple FASTA files into one, or splits one FASTA into multiple files by records per file, number of files, or KB per file (files named `<prefix>_N.fasta`). |
| Sequence Toolkit → Fasta Tools → Fasta Get Representative | Fasta Get Representative | Groups sequences by a regular expression on the FASTA header (capture group 1 or the whole match) and keeps the longest sequence in each group. |
| Sequence Toolkit → Fasta Tools → Sequence Pattern Locate | Sequence Pattern Locate | Finds regular-expression matches in FASTA sequences (overlapping or non-overlapping, optional case-insensitive) and writes SeqID / start / end / matched sequence; matches longer than the Max Sequence Pattern limit are skipped. |
| Sequence Toolkit → Fasta Tools → SSRminer | SSRminer | Mines simple sequence repeats (SSRs) with a pattern of `unit_length-min_repeats` pairs (default `1-10;2-6;3-5;4-5;5-5;6-5`) and writes SeqID / start / end / motif / unit length / repeat count. |
| Sequence Toolkit → Fasta Tools → Fasta Window Stat | Fasta Window Stat | Sliding-window statistics for every sequence: GC ratio, GC skew and N ratio. Outputs `<prefix>.GCratio`, `<prefix>.GCskew` and `<prefix>.Nratio` (4 columns: SeqID, Start, End, Value) or a combined table in the Result tab. |
| Sequence Toolkit → NCBI Sequence Fetch → NCBI Sequence Download (Basic) | NCBI Sequence Download (Basic) | Downloads up to 100 nucleotide sequences by GI or accession from NCBI as FASTA or GenBank. |
| Sequence Toolkit → NCBI Sequence Fetch → Bulk NCBI Sequence Download (Advanced) | Bulk NCBI Sequence Download (Advanced) | Downloads any number of sequences from `nuccore` or `protein` as FASTA or GenBank, with an optional Greedy Mode fallback. |
| Sequence Toolkit → NCBI Sequence Fetch → NCBI Smart Mixed-ID Fetch (Detect+Convert) | NCBI Smart Mixed-ID Fetch (Detect+Convert) | Detects mixed NCBI ID types (nucleotide/protein accessions, `GeneID:`, GI, free text), converts them to a target database and writes fetched sequences plus report and audit files. |
| Sequence Toolkit → NCBI Sequence Fetch → GenBank to Fasta | GenBank to Fasta | Converts local GenBank/GenPept records to FASTA (FASTA input is accepted as a pass-through); sequences are wrapped at 60 bp with record ID and definition preserved. |
| Sequence Toolkit → ORF Prediction → Complete/Partial ORF Predict (Single Mode) | Complete/Partial ORF Predict (Single Mode) | Finds all complete or partial ORFs in six reading frames of one nucleotide sequence, with startCodon/stopCodon requirements and a minimum peptide length; shows coordinates and CDS/protein sequences in the Result tab. |
| Sequence Toolkit → ORF Prediction → Complete ORF Predict (Batch Mode) | Complete ORF Predict (Batch Mode) | Predicts the longest complete ORF (minimum 33 aa) for every input sequence and writes CDS, protein and NoORF ID files. |
| Sequence Toolkit → ORF Prediction → Batch Translate CDS to Protein | Batch Translate CDS to Protein | Translates CDS FASTA records in frame 1 using the standard codon table; stop codons are written as `*`. |
| Sequence Toolkit → ORF Prediction → Six Frame Translate | Six Frame Translate | Translates each input sequence in all six reading frames and writes the six-frame proteins plus the longest stop-free peptide per sequence. |
| Sequence Toolkit → Primer Check (Simple e-PCR) | Primer Check (Simple e-PCR) | Searches a subject FASTA with forward/reverse primer pairs, allowing a configurable number of mismatches per primer, and reports predicted PCR products in a TBtools-style text layout. |
| Sequence Toolkit → GFF3/GTF Manipulate → GXF Sequences Extract | GXF Sequences Extract | Extracts feature sequences from a genome using GFF3/GTF records, grouped by a selected feature ID, with optional feature-count filters, upstream/downstream flanks, attribute-rich headers and TBtools-compatible output. |
| Sequence Toolkit → GFF3/GTF Manipulate → GXF Genome Match Test | GXF Genome Match Test | Checks whether GFF3/GTF sequence IDs are present in a genome FASTA, using TBtools' ID-set match rule and showing intersection/difference counts. |
| Sequence Toolkit → GFF3/GTF Manipulate → GXF Gene Position & Info. Extract | GXF Gene Position & Info. Extract | Writes per-mRNA/transcript positions and attributes plus chromosome maximum feature endpoints, matching TBtools' gene-position/info extraction format. |
| Sequence Toolkit → GFF3/GTF Manipulate → GXF Re-build from Sequences | GXF Re-build from Sequences | BLASTs mRNA sequences against a genome FASTA and reconstructs rough exon models as TBtools-compatible GFF3, plus a not-good ID list. |
| Sequence Toolkit → GFF3/GTF Manipulate → GXF Stat | GXF Stat | Runs GXF Fix, then reports per-gene/mRNA structure statistics (ranges, exon/intron/CDS/UTR counts) with global totals. |
| Sequence Toolkit → GFF3/GTF Manipulate → GXF Cat | GXF Cat | Merges several GXF files after GXF Fix, renames duplicated IDs across files, and writes conflicting regions to separate files with a `DupSource` attribute. |
| Sequence Toolkit → GFF3/GTF Manipulate → GXF Split | GXF Split | Runs GXF Fix, keeps transcript/exon/CDS records, de-collapses multi-Parent records and splits the annotation into N files by overlapping region groups. |
| Sequence Toolkit → GFF3/GTF Manipulate → GXF Patch | GXF Patch | Patches a reference annotation with a second annotation: novel/patch/delete records, conflict-region and duplicated-ID reports. |
| Sequence Toolkit → GFF3/GTF Manipulate → GXF Struct. Anno. Compare | GXF Struct. Anno. Compare | Compares two annotations and writes change summary, change log, BED track and curation tables (no figures). |
| Sequence Toolkit → GFF3/GTF Manipulate → Gene Family Gene Structure Error Detect | Gene Family Gene Structure Error Detect | Extracts CDS, self-aligns the proteins with DIAMOND and scores gene-structure consistency (GSAQ table) to flag likely annotation errors. |
| Sequence Toolkit → GFF3/GTF Manipulate → GXF Fix | GXF Fix | Sorts and standardizes a GFF3/GTF annotation: ID/Parent repair, missing mRNA/UTR/exon/gene features, de-duplicated feature IDs, CDS phase correction and pretty-sorted GFF3 output. |
| Sequence Toolkit → GFF3/GTF Manipulate → GXF Phase Check | GXF Phase Check | Validates/corrects CDS phases per transcript, splits corrected and problematic records, and writes a detailed report plus problematic-ID summary. |
| Sequence Toolkit → GFF3/GTF Manipulate → GXF Quick Diagnosis | GXF Quick Diagnosis | Reports transcripts with CDS phase errors, unusual CDS lengths (< 90 nt or > 10500 nt) and optionally excessive 5′/3′ UTR fractions. |
| Sequence Toolkit → GFF3/GTF Manipulate → Representative GXF Obtain | Representative GXF Obtain | Keeps the longest transcript per gene plus its gene records, target features (default CDS) and attached features (default exons/UTRs), preserving the input format and order. |
| BLAST → BLAST GUI Wrapper → Two Sequence Files | Two Sequence Files | Local BLAST between two FASTA files (subject DB built on the fly); XML/tabular output. |
| BLAST → BLAST GUI Wrapper → Several Sequences to a Big File [Commonly Used] | Several Sequences to a Big File | Local BLAST of query sequences against one big subject FASTA; XML/tabular output. |
| BLAST → BLAST GUI Wrapper → Reciprocal BLAST | Reciprocal BLAST | Forward and reverse BLAST/DIAMOND, reciprocal best hits, filtered ortholog tables. |
| BLAST → BLAST GUI Wrapper → Remote BLAST (via Web) | Remote BLAST (via Web) | Submits FASTA records to the NCBI BLAST web API, waits for each search and writes the concatenated results. |
| BLAST → BLAST GUI Wrapper → e-Genome Walking or e-Race | e-Genome Walking or e-Race | Extends a seed sequence from its 3' end with iterative BLAST-based hook walking against a reads database. |
| BLAST → BLAST GUI Wrapper → The Best ID Converter | The Best ID Converter | Reciprocal BLAST/DIAMOND plus an Excellent→Poor Query_ID/Subject_ID quality table. |
| BLAST → BLAST GUI Wrapper → Quick Protein Anno | Quick Protein Anno | DIAMOND vs SwissProt database plus summary annotation table. |
| BLAST → BLAST GUI Wrapper → Quick Gene Family Identification | Quick Gene Family Identification | Finds family members with DIAMOND/BLASTP, family-ID seeding and iterative auto-fill. |
| BLAST → BLASTXML to Table | BLASTXML to Table | Converts BLAST XML to a Blast+ table, a TBtools self-defined table or a summary table. |
| BLAST → BLASTXML Visualization → Imitate NCBI-Web Plot | Imitate NCBI-Web Plot | Matplotlib alignment summary with query bar and hit HSP bars. |
| BLAST → BLASTXML Visualization → Alignment View | Alignment View | Text HSP alignment view (query / match / subject) from BLAST XML. |
| BLAST → BLASTXML Visualization → Dot-plot | Dot-plot | Matplotlib query-vs-subject dot-plot for the HSPs of a hit. |
| BLAST → BLASTXML Visualization → Pileup Graph | Pileup Graph | Matplotlib hit-depth pileup along the query. |
| GO & KEGG → Gene Ontology → GO Annotation | GO Annotation | Maps BLAST XML hits (or a query-to-GI table) to GO terms through a PIR idmapping database, with coverage/E-value filters and automatic DB formatting. |
| GO & KEGG → Gene Ontology → GO Enrichment | GO Enrichment | Hypergeometric GO enrichment for a selected gene set against a query2GO background, split into MF/CC/BP, with rank-based BH correction and the TBtools merged final table. |
| GO & KEGG → Gene Ontology → GO Term Parse | GO Term Parse | Expands query-to-GO annotations with GO namespaces, names and ancestors; writes gene-to-GO and GO-to-gene tables. |
| GO & KEGG → Gene Ontology → GO Level Count | GO Level Count | Counts annotated genes per GO term at a chosen GO level, writing a level table and an optional bar chart. |
| GO & KEGG → Gene Ontology → GO Level Compare | GO Level Compare | Compares GO level counts between several query2GO files and draws a grouped percentage bar chart. |
| GO & KEGG → Gene Ontology → Prepare GO Annotation for BiNGO in Cytoscape | Prepare GO Annotation for BiNGO in Cytoscape | Converts a query2GO table into BiNGO's `gene = 0000001` annotation format for Cytoscape. |
| GO & KEGG → Common Tools → Simple Enrich | Simple Enrich | Adds a hypergeometric p-value and BH-adjusted p-value to any tab-separated count table with user-chosen count columns. |
| GO & KEGG → Common Tools → Enrichment Bar Plot | Enrichment Bar Plot | Draws horizontal -log10(p-value) bars for an enrichment table, coloured by class, with column names, labels and a max-term filter. |
| GO & KEGG → Common Tools → eggNOG-mapper Helper | eggNOG-mapper Helper | Splits an `*.emapper.annotations` file into description, GO, KEGG EC / Knum / pathway and Pfam tables. |
| GO & KEGG → KEGG → KEGG Enrichment Analyse | KEGG Enrichment Analyse | Fetches organism gene–pathway links from the KEGG REST API and runs hypergeometric enrichment with BH correction. |
| GO & KEGG → KEGG → KEGG Pathway Map Illustrate | KEGG Pathway Map Illustrate | Paints log2 fold changes or RGB colours onto downloaded KEGG pathway maps and writes a browsable map set. |
| BLAST → BLAST GUI Wrapper → Two Sequence Sets | Two Sequence Sets | Pasted query/subject sets; local BLAST with an on-the-fly subject database. |
| BLAST → BLAST GUI Wrapper → Several Sequences to FastQ | Several Sequences to FastQ | Builds a BLAST database from a FastQ/FASTA read set and BLASTs query sequences against it. |
| BLAST → BLAST GUI Wrapper → Regions Between Two Genomes | Regions Between Two Genomes | Blasts region pairs from two genomes and writes an adjusted tab6 table. |
| Sequence Toolkit → GFF3/GTF Manipulate → Gene Density Profile | Gene Density Profile | Counts representative genes in fixed-size bins per chromosome (`chr<TAB>start<TAB>end<TAB>count`), optionally over full chromosome lengths from a length file. |
| Sequence Toolkit → GFF3/GTF Manipulate → GXF mRNA Feature Re-calc | GXF mRNA Feature Re-calc | Adds an mRNA feature (source `Recall`) for every exon/CDS/UTR/codon group that lacks one, deriving coordinates and attributes from its features; output is GFF3. |
| Sequence Toolkit → GFF3/GTF Manipulate → GXF Region Overlap | GXF Region Overlap | Keeps records overlapping `chr<TAB>strand<TAB>start<TAB>end` regions (optionally extended and strand-ignored) plus all descendants, with TBtools hierarchy ordering and `# region line` markers. |
| Sequence Toolkit → GFF3/GTF Manipulate → GXF Representative mRNA ID Select | GXF Representative mRNA ID Select | Picks the longest transcript per gene by total CDS length (configurable feature) and writes `transcript<TAB>gene<TAB>length` rows, flagging transcripts without a valid parent. |
| Sequence Toolkit → GFF3/GTF Manipulate → GXF ID Prefix | GXF ID Prefix | Prepends a prefix to chromosome IDs and to GFF3 ID/Parent (or GTF gene_id/transcript_id) values, matching TBtools GXF ID Prefix. |
| Sequence Toolkit → GFF3/GTF Manipulate → GXF Rename | GXF Rename | Renames GFF3/GTF IDs from an `OldName<TAB>NewName` map, updating ID, Parent, gene_id, transcript_id and name while preserving format and attribute order. |
| Sequence Toolkit → GFF3/GTF Manipulate → GXF Select | GXF Select | Keeps only the GFF3/GTF records whose ID/Parent (or `transcript_id`/`gene_id` for GTF) appears in an ID list, matching TBtools GXF Select. |

Details:

- **Blast Zone** reads databases from the BLAST database directory. Databases are created from a FASTA with the `+` button, and a copy of the FASTA is kept as `<database_name>.fasta`. Tree building uses the reference FASTA files found in that directory.
- **Fasta Subseq (Basic)** accepts both tab-separated and whitespace-separated rows, ignores `#` comments, and reports malformed rows, missing scaffolds and out-of-range coordinates in the Log while continuing.
- **Fasta Stats** reports GC content as a percentage; sequence type is auto-detected as DNA, RNA or Protein.
- **ID Simplify** input can be FASTA or a table whose first column is the ID and whose last column is the sequence. Lines starting with `#` are ignored.
- **ID Rename** map files use `OldName<TAB>NewName`; blank lines and lines starting with `#` are ignored.
- **Fasta to Table Convert** accepts FASTA or table text/file input. FASTA output tables have two columns (header, sequence); table input uses the first column as the header and the last column as the sequence.
- **Merge and Split** accepts one input file path per line for merging (selected/dropped files are added to the list). For splitting, the three modes are `Record Per file`, `Number of File`, and `Size(KB) per file`; output files are named `<prefix>_1.fasta`, `<prefix>_2.fasta`, ... and a `.fasta`/`.fa` extension on the prefix is stripped.
- **Fasta Get Representative** applies the regex to each full FASTA header. If the regex has a capturing group, group 1 is the grouping key; otherwise the whole match is used. If nothing matches, an empty output file is written with a warning.
- **Sequence Pattern Locate** writes tab-separated `SeqID  Start  End  Match` rows using 1-based inclusive coordinates. `Find Overlap Sequences` allows overlapping matches; `Ignore Case` compiles the regex with case-insensitive matching; matches longer than `Max Sequence Pattern(kb)` are skipped.
- **SSRminer** parses `SSR Pattern` as `unit_length-min_repeats` pairs separated by `;` or `:`. It reports each tandem repeat once using the smallest period, as 6 tab-separated columns `SeqID  Start  End  Motif  Unit_Length  Repeat_Count` (1-based inclusive); SSRs longer than `Max SSR Length(kb)` are skipped.
- **Fasta Window Stat** uses 0-based, end-exclusive window coordinates with step `Window Size - Window Overlap`. GCratio = (G+C)/(A+T+G+C), GCskew = (G-C)/(G+C), Nratio = N/window length; undefined ratios are written as 0.0. A directory output path gives the prefix `<dir>/<input_stem>.Window.Stat`.
- **NCBI Sequence Download (Basic)** accepts GI numbers and nucleotide accessions (one per line, `#` comments skipped), with a limit of 100 queries. Choose `Fasta` or `GenBank`; output is optional and the downloaded sequences are shown in the Result tab when no file is set.
- **Bulk NCBI Sequence Download (Advanced)** has no query-count limit and adds `SeqType` (`nuccore` or `protein`). For protein GenBank output, GenPept (`gp`) records are fetched. `Greedy Mode` retries an ID as a free-text search when the exact accession/GI query finds nothing.
- **NCBI Smart Mixed-ID Fetch** detects RefSeq nucleotide/protein prefixes, generic accessions, `GeneID:`/`gi:` prefixes, plain GI numbers and free text. It resolves IDs to the chosen Target DB (`protein` or `nuccore`) through NCBI ELink, bounds linked records per ID (Options, default 10), and writes `smart_fetch.fa` (or `.gb`), `smart_fetch_report.tsv` and `smart_fetch_audit.txt` in the output directory. The Options dialog also stores optional NCBI email and API key in the local settings file; they are used by all NCBI pages.
- **GenBank to Fasta** reads GenBank/GenPept flat files (or pasted text). FASTA files are accepted and copied through; the output header uses the record ID plus definition, with the sequence wrapped at 60 characters.
- **Complete/Partial ORF Predict (Single Mode)** scans all six reading frames. `startCodon` requires an ATG start and `stopCodon` requires a stop codon; unchecking either allows 5′/3′-incomplete ORFs (and non-ATG starts). Min Pep Len is compared against the peptide length without a terminal stop. Coordinates are 0-based and end-exclusive. ORF information uses the format `ORF{start=, end=, frame=, length=, info=, pep=}` followed by `>nt` and `>aa` sections. A result with more than one FASTA record uses only the first record.
- **Complete ORF Predict (Batch Mode)** uses complete ORFs only (ATG start, TAA/TAG/TGA stop), searches all six frames for the longest valid ORF per sequence, and requires at least 33 aa (excluding the terminal stop). The chosen output path is the CDS file; `<output>.Pep.fa` holds proteins and `<output>.NoORF` lists IDs with no valid ORF. A directory output path derives `<dir>/<input_stem>.ORF.fa`. Headers are `<ID> predicted ORF` and `<ID> predicted ORF protein`.
- **Batch Translate CDS to Protein** translates each sequence from frame 1, preserves the FASTA header, writes stop codons as `*`, and ignores extra bases after the last complete codon (reported in the Log).
- **Six Frame Translate** writes `<output>` with headers `<ID> - frame 1/2/3/-1/-2/-3` and `<output>.LongestORF` containing the longest stop-free peptide segment per sequence (with the frame in the header). Stop codons are included in the full six-frame translations and excluded from the longest peptide.
- **Primer Check (Simple e-PCR)** accepts primer info as two lines per pair (`primer_ID<TAB>sequence`, first forward, second reverse; FASTA primer records are also accepted). Subject sequences are searched in their given orientation: the forward primer is matched directly and the reverse primer through its reverse complement. `Max Mismatch in Each Primer` is a substitution-only (Hamming) limit. Products are reported with 0-based, end-exclusive coordinates and the TBtools-style `start--left sequence-->>>>>>>--interior-->>>>>>>--right sequence--end` layout; the forward/reverse primer output lines show the two template strands. Overlapping binding sites are included, and all non-overlapping forward/reverse combinations in the correct order are reported. With no products, the output is `Sorry, no result found for all primers.` There is no output file field.
- **GXF Sequences Extract** handles GFF3 and GTF files. After Initialize, Feature Tag and Feature ID lists are populated from the annotation; the Feature ID uses the first value of the selected attribute, and features are grouped by chromosome plus that ID. Feature segments are sorted by start and concatenated; minus-strand groups are reverse-complemented. `Max Feature Counts`/`Min Feature Counts` filter groups by segment count (blank means no limit; 0 for Max means no group passes). `Up Stream Bases`/`Down Stream Bases` add lowercase 5′/3′ flanks; missing bases at chromosome ends are padded with uppercase `N`. `Retain Only UpStream or DownStream Bases` drops the feature segments and keeps the flanks. `Retain Attributes in Header` adds TBtools-style `Len`, `Feature_Counts`, `Feature_InteveralLen_Arr`, merged attributes and `Location` metadata. The FASTA header always contains the group ID and strand, e.g. `>ID<TAB>strand<TAB>`. A directory output derives `<dir>/<input_stem>_<feature_tag>.fasta`; blank output shows the FASTA in the Result tab. This page follows TBtools' per-feature/group/flank semantics directly; `gffread`'s standard `-w`/`-x` outputs cannot express those options.
- **GXF Genome Match Test** accepts a GFF3/GTF annotation and a genome FASTA, each through File Input or Paste Input. The two inputs are auto-detected, so either field can contain either type. The verdict follows TBtools' `GxfGenomeMatch`: every GXF sequence ID (column 1) must be present in the genome FASTA (first header token), and the intersection must be non-empty. Output reports `Congratulation!`/`Sorry.` like TBtools and prints `Intersection Size`, `Difference (GXF - Fasta) Size` and `Difference (Fasta - GXF) Size`. Extra informational diagnostics show IDs that match only after normalizing `chr` prefixes/case/leading zeros and features whose coordinates exceed sequence lengths; these do not change the TBtools verdict. No output file.
- **GXF ID Prefix** prepends a prefix to every chromosome ID and, for GFF3, to every `ID`/`Parent` value (for GTF, to `gene_id`/`transcript_id`). Output keeps the input format and attribute order, and — like TBtools' `GxfIDAppender` — GFF3 output has no `##gff-version 3` header. Verified byte-for-byte against TBtools for GFF3 and GTF inputs.
- **GXF Rename** applies an `OldName<TAB>NewName` map (load a file or paste it) to the `ID`, `Parent`, `gene_id`, `transcript_id` and `name` attributes, leaving unmatched IDs unchanged. Verified byte-for-byte against TBtools' `GXFRenamer` for GFF3 and GTF inputs.
- **GXF Select** keeps GFF3/GTF records whose `ID`/`Parent` (or `transcript_id`/`gene_id` for GTF) is in the supplied ID list; the list is one ID per line and pasted text wins over the selected file when present. GFF3 output includes the `##gff-version 3` header and GTF output is unquoted, exactly like TBtools' `GXFfilter`. Verified byte-for-byte against TBtools for GFF3 and GTF inputs.
- **GXF mRNA Feature Re-calc** adds a missing `mRNA` feature for every exon/CDS/UTR/codon group and appends the derived mRNA records (source `Recall`, coordinates spanning the group's features, ID taken from `Parent`, `Parent` from `gene_id`/`gene_name`). Output is always GFF3; existing mRNA features are kept. Verified byte-for-byte against TBtools `RecallmRNAFeature` for GFF3 and GTF inputs.
- **GXF Region Overlap** keeps annotation records that overlap the given regions, plus all descendants reached through `ID`/`Parent` (`Derives_from`), reproducing TBtools `GXFproto`'s hierarchy-ordered output and its `# <region line>` comment before each selected record. Regions are `chr<TAB>strand<TAB>start<TAB>end`, extended by Extend Length (default 2000); Ignore Strand disables the strand check. Verified byte-for-byte against TBtools `GXFOverlaper` for GFF3 and GTF inputs with Extend Length 0 and 1000, strand-checked and ignored.
- **GXF Representative mRNA ID Select** groups transcripts by gene (chromosome-aware) and writes the longest transcript per gene measured by summed target-feature length (default pattern `CDS`), as `transcript<TAB>gene<TAB>length`; transcripts with a target feature but no valid parent get a fourth `No Valid Parent.` column. Verified byte-for-byte against TBtools `GXFToRepresentativeIDs` for GFF3 and GTF inputs.
- **Representative GXF Obtain** reuses the Representative mRNA ID selection and keeps the whole annotation slice for the chosen transcripts: mRNA/transcript records, records whose feature fully matches the target pattern (default `CDS`), attached records matching the attaching regex (default `(.*exon.*)|(.*UTR.*)`), and gene records whose `ID` belongs to a representative gene. Output keeps the input format and record order. Verified byte-for-byte against TBtools `GXFToRepresentativeGXF` for GFF3 and GTF.
- **Gene Density Profile** picks one representative transcript per gene (target feature default `CDS`) and sums the representative mRNA midpoints into `Bin Size` windows, writing `chr<TAB>start<TAB>end<TAB>count`. Without a chromosome length file only occupied bins are written; with one, every bin from 0 to the chromosome length is written (TBtools' `BinningSlim.binning` behaviour). Chromosomes without genes are emitted as zero bins instead of crashing. Verified byte-for-byte against TBtools `GeneDensityProfiler` with and without a chromosome length file.
- **GXF Quick Diagnosis** reports transcripts with annotation problems as a two-column `transcript<TAB>issue-types;` table: CDS phase validation (invalid/missing phase, per-CDS expected phase, total CDS length not a multiple of 3), length anomalies (CDS < 90 nt or > 10500 nt) and — when Check UTR is on — 5′UTR/3′UTR fractions above TBtools' relaxed thresholds (15%/30% with a 50% relaxation). Issue labels follow TBtools (`NO PHASE`, `INVALID PHASE`, `CDS`, `5'UTR`, `3'UTR`). GTF input is converted first, so it gets the same checks instead of TBtools' missing-Parent noise. The optional CPC2 coding-potential step is not included. Phase/length output verified against TBtools `GsaQuickDiagnosis` for GFF3 with and without Check UTR.
- **GXF Phase Check** validates the CDS phase of every transcript: total CDS length must be divisible by 3, otherwise the transcript is problematic; otherwise each CDS is checked against the expected phase (`0` for the first, `3 - cumulative % 3` afterwards, in transcript order). Wrong or missing phases are corrected and written to `<stem>_corrected.gff3`, transcripts with invalid length go to `<stem>_problems.gff3`, and `<stem>_report.txt` / `<stem>_problematic_summary.txt` describe the run. A GTF input is converted to GFF for validation and written back in GTF. Corrected/problematic GFF3 output and the summary are byte-identical to TBtools `GffCdsPhaseProcessor`; the report body matches except for its hash-based transcript ordering.
- **GXF Fix** is a full port of TBtools' `GXFFix`/`GXFSort` pipeline: stable position sort, circular/duplicated ID–Parent repair, repeated ID-prefix removal (toggleable), gene→mRNA checks, mRNA recall, UTR/exon/gene completion, duplicated CDS/exon ID de-duplication, dangling-mRNA separation into `<output>.dangling.gff3`, CDS phase correction with `<output>_phase_corrected.gff3` / `_phase_problematic.gff3` extras, and TBtools' tree-based pretty sort. Input GTF is converted to GFF3, matching TBtools. Verified byte-for-byte against TBtools 2.570 on an extensive fixture set (unsorted, duplicated IDs, missing features, phase errors, dangling mRNAs, GTF, prefix cases, multi-parent, CRLF, >1 Mb features). Now the shared foundation for the remaining GXF tools.
- **GXF Stat** runs GXF Fix on the input, then writes `# Chr  Num`, `# Gene Num`, `# mRNA Num` plus a per-mRNA table with GeneID, chromosome, gene range, mRNA count/ID/range, exon/intron/CDS/UTR counts and ranges. Introns are gaps between consecutive exons in file order. Verified byte-for-byte against TBtools `GXFstat`.
- **GXF Cat** runs GXF Fix on each input file, renames IDs/Parents that repeat across files with `.dupflag.<n>` suffixes, computes overlapping region conflicts per chromosome, and writes non-conflicting records to the merged file while conflict records go to `<prefix>.<chr>.<start>.<end>` files with a `DupSource` attribute naming the source file. Verified byte-for-byte against TBtools `GXFcat` (merged output and conflict files).
- **GXF Split** runs GXF Fix, keeps transcript/exon/CDS records, drops fix-added `TBtools`-source records, de-collapses multi-`Parent` records and writes `<prefix>.split.<N>.gxf` files, each holding about `genes / N` genes of overlapping region groups. TBtools' reader quirk that drops the final record of the de-collapsed file is reproduced deliberately. Verified byte-for-byte against `GXFsplit`.
- **GXF Patch** fixes and de-collapses both inputs, merges and groups them by overlapping regions, then writes novel/patch/delete records with `gsaman="..."` timestamp tags; unresolved groups go to `<output>.region.conflict.patch.gff3`, deleted records to `<output>.region.deleted.gff3`, and cross-group duplicated IDs to `<output>.region.conflict.ID.gff3`. Timestamp values differ per run by nature; all other content is byte-identical to `GXFPatch` (including the conflict marker glued to the first record).
- **GXF Struct. Anno. Compare** ports the table half of TBtools' `StructAnnoCompare`: both GFF3 files are parsed into gene/mRNA models (missing UTRs/exons are derived), genes are paired with reciprocal/containment/hybrid overlap rules, and each locus is classified (exact, boundary changed, UTR/exon/CDS refined, isoform change, split, merge, complex, novel, deleted). It writes `<run>_change_summary.csv`, `<run>_change_log.csv`, `tracks/<run>_annotation_changes.bed`, `curation_summary_table.csv`, `curation_summary_table_columns.csv` and `curation_core_metrics.csv`. Gene scope (`mrna`/`coding`/`all`), overlap mode (`hybrid`/`reciprocal`/`containment`) and the overlap/boundary/CDS/UTR thresholds match TBtools. Figures (jigplot PNG/PDF/SVG) are not generated. Verified byte-for-byte against `StructAnnoCompareService` with visualization off across 117 runs/702 files.
- **Two Sequence Sets** takes pasted query and subject sequence sets (plain text is wrapped as `>Query` / `>Subject`), writes them to temporary FASTA files and runs the same verified `CompareTwoSeqSet` core, deriving a temporary output path when none is given.
- **Several Sequences to FastQ** ports `makeFqBlastDB` + `conductFqBlast`: FastQ/FASTA (including `.gz`) is converted to FASTA, `makeblastdb -parse_seqids` builds the database, and query sequences are BLASTed with TBtools' short-BLAST override, `-max_target_seqs 1000000`, outfmt 5/7/0 and the panel's thread/e-value/extra-option handling.
- **Quick Protein Anno** runs DIAMOND (makedb + blastp, XML) against a SwissProt-style database and converts the XML to a summary table with the chosen hit count. Verified byte-identical, including the intermediate XML.
- **Quick Gene Family Identification** ports the full `QuickGeneFamilyIdentification` workflow: simplified-ID BLAST/DIAMOND caching (`<db>.s2s`), family-ID seeding, iterative auto-fill, Needleman-Wunsch/BLOSUM62 similarity filtering, and `<prefix>.q2s.tab.xls` / `.final.IDset.txt` / `.final.Seq.fasta` outputs. Verified byte-identical across auto-fill 0–3, DIAMOND and BLASTP, thread counts, missing IDs, empty hits and CRLF inputs.
- **The Best ID Converter** runs the verified Reciprocal BLAST core with 5 retained hits and min identity 0, then writes `<prefix>.IDconverted.Result.xls` classifying each first-seen query as Excellent/Good/Average/Fair/Poor from the mapping table (same tier order and duplicate handling as TBtools). Verified byte-identical, including the reciprocal side files.
- **BLASTXML to Table** ports `BlastXmlToBlastFoolTable`, `BlastXmlToSelfDefinedTable` and `BlastXMLSummaryTable`: streaming expat parsing, 14-column outfmt6-style output, the 22-column TBtools table (with full HSP overlap/coverage math) and the summary table with hit-limit and word-frequency rules. Java `Double.toString`/`DecimalFormat` parity is emulated. Verified byte-identical on 54 converter runs across blastn/blastp/DIAMOND/extreme fixtures.
- **Regions Between Two Genomes** ports `regionBlast`: builds `.TBtools.fa` + `.fai` sidecars for both genomes, extracts each region pair (0-based half-open, reverse complement when start > end), runs per-region BLAST, and writes the tab6-style table with region-A/B offsets applied to the start/end columns exactly as TBtools does.
- **e-Genome Walking or e-Race** extends a seed sequence from its 3' end: the reads are built into a BLAST database, the last *hook length* bases are BLASTed each step, and the best-supported read tail is appended until no valid extension remains. It writes the extended FASTA and reports every step in the Result tab. TBtools' per-step interactive read-selection table cannot run headless, so this port replaces it with a deterministic rule (longest valid extension, then highest bitscore, then read ID); it is a behaviour-compatible reimplementation, not a byte-identical port. Verified on synthetic tiling reads: the walk reconstructs the genome from the seed as a correct prefix (2,875 bp added over 29 steps).
- **Prepare GO Annotation for BiNGO in Cytoscape** ports `FormatGOannotation2BinGO`: writes the TBtools species/curator header, splits multi-gene rows on commas and multi-GO cells on commas or extra tab columns, normalizes GO ids to 7 digits (padding short numeric ids, taking the number after `GO:`) and emits `gene = 0000001` lines in input order — including TBtools' quirks (empty ids for over-long numeric values, unsplit leading spaces). Byte-identical to TBtools on a fixture covering comma-separated genes, 7-digit ids, padded ids and an over-long id. The page takes the query2GO file and output file (blank derives `GOanotationForBinGO.txt` next to the input, TBtools' spelling).
- **GO Level Compare** ports `GoCompare`: computes level counts for each input query2GO file, annotates them with a user label and the file's annotated-gene count, sorts by (class, count, label) and writes `<out_dir>/GOcompare.at.Level.<N>.xls` plus a grouped bar chart `GOcompare.at.Level.<N>.png` (x = GO description, y = percentage of annotated genes, colour = label). TBtools writes a TIFF through jigplot; this port intentionally uses matplotlib PNG and additionally keeps the combined table. A headless run on two sample sets produced 7 rows and the chart; level counts reuse the engine already byte-verified against TBtools `LevelCounter`.
- **GO Level Count** ports `LevelCounter`: parses the OBO and query2GO background, expands annotations to ancestors, and writes `<query2GO>.Level<N>.count.xls` (`GOid, Description, Class, Counts, TotalGOid, TotalGeneAnnotated`), sorting terms by namespace then name. An optional matplotlib bar chart (`<table>.png`, log10 y-axis, class-coloured) replaces TBtools' jigplot SVG. Level semantics match TBtools (namespace-root children are level 2); unlike TBtools, an empty level writes a header-only table instead of crashing. Table verified byte-identical to TBtools 2.570 at level 2.
- **GO Term Parse** ports `GOtermParser`: parses `go-basic.obo`, reads the query2GO background, propagates annotations to ancestors (same `GOLevelGetter`/`GoEnrichment` code as GO Enrichment) and writes `<query2GO>.Parsed.Gene2Go.xls` (`GeneId, GoId, GoNameSpace, GoName`) and `<query2GO>.Parsed.Go2Gene.xls` (`GoId, GoNameSpace, GoName, GeneId`). Output order emulates Java HashMap/HashSet iteration; both files are byte-identical to TBtools 2.570 on a fixture with multi-level `is_a` chains, an `alt_id`, an obsolete term and an unannotated gene.
- **GO Enrichment** ports `GOTermEnrichment` (plus `GObasicOboDatabase`/`GOLevelGetter`/`Enricher`/`PadjustBhMethod`): parses `go-basic.obo` (id, name, namespace, `is_a`/`part_of`/`regulates*`, `alt_id`, `is_obsolete`, `subset` slim tags), computes GO levels as max `is_a` depth + 1 with the namespace roots, propagates each gene's annotations to its ancestor closure, splits background/selection into MF/CC/BP, and runs the hypergeometric test (`scipy.stats.hypergeom.sf`) with TBtools' enrichment-score formula, stable p-value sort, first-occurrence rank BH adjustment, negative-value clamp and merged filter (raw P_value column ≤ 0.05, hits ≥ 5). Outputs `<selection>.MF|CC|BP_EnrichResult.xls`, `<selection>.<NS>_EnrichResult.xls.sorted.padjust.xls`, `<selection>.GO.Enrichment.final.xls` and `<query2GO>_ParsedAllGO.xls`, emulating Java `Double.toString` and HashMap/HashSet order; GO slim mode (`goslim_*` subsets) is supported. Verified against TBtools 2.570 on three fixtures (default and slim): counts/gene lists/rows identical, p-values within 5e-16 absolute / 1.5e-12 relative (Commons Math `1-cdf` vs the stable survival function).
- **GO Annotation** ports `GoAnnoPipe` and its helper classes: converts the BLAST XML through the verified self-defined table converter, filters hits by weighted coverage (`>= min qcov`) and maximum subject E-value, extracts GI/accession IDs from hit IDs and definitions (including `gnl|BL_ORD_ID` and `|`-delimited NCBI IDs), formats a raw PIR `idmapping.tb(.gz)` into the compressed `<file>.DB` map (`gi; uniprot; refSeq; emblProteinId` → GO list), and writes `query<TAB>GO:0000001,GO:...` rows. Both BLAST XML and query-to-GI table inputs are supported; the output matches TBtools (sorted comparison — Java depends on HashMap ordering) for both modes.
- **BLASTXML Visualization** (Imitate NCBI-Web Plot, Alignment View, Dot-plot, Pileup Graph) parses BLAST XML into query/hit/HSP models and produces either a text alignment view or matplotlib PNG figures. Query and hit can be selected by ID substring; defaults use the first query/hit. The figures are new matplotlib renderings (not byte-identical jigplot output): an NCBI-style alignment summary, a query-vs-subject dot-plot and a hit-depth pileup. Verified on a two-query blastn XML: text alignment correct, all three PNGs render at 150 dpi.
- **KEGG Pathway Map Illustrate** ports `MapGeneOnKeggMap`/`MapGeneOnKeggMapDefinedColor`: reads a folder of downloaded KEGG pathway `html`+`png` files, parses the `<area>` shape rectangles and their `K` numbers, matches them to a gene→KO table and a gene→value table, and paints each rectangle with Pillow (TBtools uses Java2D). Two colour modes are auto-detected from the value file: `log2FC` (up = red, down = green, both = yellow) or explicit `r,g,b` values (the rectangle is split into equal colour segments). It writes `map<id>.png` plus a rewritten `map<id>.html` with hover information and the two TBtools summary pages (`000.TBtools.Path2Gene.summary.html`, `000.TBtools.Gene2Path.summary.html`), optionally deleting maps without selected genes. Verified on a synthetic KEGG-style map: painted pixels match the expected up/down/RGB colours in both modes.
- **KEGG Enrichment Analyse** fetches gene→pathway links and pathway names from the KEGG REST API (`/link/pathway/<org>`, `/list/pathway/<org>`) for one organism, normalizes selected/background IDs (organism prefix optional), intersects them with the annotated universe and runs the Commons-Math-compatible hypergeometric test plus the rank-based BH adjustment. Output rows are `Pathway_ID, Pathway_Name, hits in selection, pathway size in background, selection size, background size, P_value, corrected p-value, genes`, sorted by p-value. TBtools' backend-file/feijipan workflow is intentionally replaced by KEGG REST; the maths matches the same hypergeometric/BH definitions. Verified live with `eco` (1,797 genes / 140 pathways, 42 enriched rows; glycolysis p ≈ 1.33e-6, matching scipy to 1e-10).
- **eggNOG-mapper Helper** ports `eggnogMapperHelper` + `eggNogMapperResult`: reads an emapper annotations file (skipping `#`/blank lines), parses the 21 expected columns and writes six tables next to the output directory — `*.description.txt` (`Description(Preferred_name)` unless the preferred name is `-`), `*.GO.txt`, `*.KEGG_EC.txt`, `*.KEGG_Knum.txt` (`ko:` prefix stripped), `*.KEGG_Pathway.txt` and `*.pfam.domain.txt`, one item per row. Rows with fewer than 21 columns are skipped with a log line (TBtools crashes). All six files verified byte-identical to TBtools on a two-record fixture.
- **Enrichment Bar Plot** ports `Barplot` (from the JIGplot toolkit): reads a tab-separated enrichment table, resolves the term/class/p-value columns by header name, sorts rows by p-value, applies the max-term cutoff (p at the Nth row, then trim) and draws horizontal `-log10(p)` bars coloured by class, with TBtools' zero-p-value substitution (`-log10(min_positive/10)`). TBtools opens an interactive jigplot window; this port writes a matplotlib PNG (Normal / Text-on-left / Bar-on-left orientations). Verified on a five-row GO table: all terms and top-3 filtering, class colours and a rendered 750×450 PNG.
- **Simple Enrich** ports `SimpleEnricher`: reads a tab-separated count table (optional header, 0-based column indexes for selected hits/annotations and total hits/annotations), computes the hypergeometric p-value, sorts rows ascending by it, applies the rank-based BH adjustment, and writes the original columns followed by `p_value` and `p_adjust(BH method)`. The p-value uses a bit-compatible port of Apache Commons Math's `HypergeometricDistribution` (SaddlePointExpansion log-binomial probabilities + the same CDF summation), so results — including far-tail cancellation — are **byte-identical** to TBtools in both header and headerless modes.
- **Remote BLAST (via Web)** ports `ConductWebBlast`/`RemoteBlastGUIPanel`: uploads each FASTA record to the NCBI BLAST URL API (`CMD=Put`, program/database/e-value/hit/description/alignment parameters), polls `SearchInfo` until `READY`, downloads the alignment in HTML/Text/XML/XML2/JSON2/Tabular form, and concatenates results with a `<output>.log` for failures. Verified live against NCBI (one-record tabular search).
- **Two Sequence Files** and **Several Sequences to a Big File** share a port of TBtools `CompareTwoSeqSet`: a temporary `makeblastdb` database is built from the subject, BLAST runs with the same argument order and hit/alignment caps, and XML (outfmt 5), tabular (6/7) or pairwise (0) output is written. Extra makeblastdb/blast options are passed through. Verified byte-for-byte against TBtools for blastn/blastp/blastx/tblastn/tblastx across output formats, evalues and caps.
- **Reciprocal BLAST** ports `ReciprocalBlast`: forward and reverse searches (BLAST or DIAMOND), `-parse_seqids` and 500 max targets, TBtools' HSP overlap/coverage table, identity and weighted-coverage filters, best-hit retention and the five TBtools output files (`*_vs_*.xml`, `*_vs_*.TBtools.table.xls`, `*_and_*.ID.Mapping.Result.xls`). Verified byte-for-byte in BLAST and DIAMOND modes and with non-default filters.
- **Gene Family Gene Structure Error Detect** ports TBtools' `StructureAlnQualityUtils` + `com.example.cli` scorer: per-transcript CDS extraction from genome+GFF3/GTF (minus-strand aware), optional CDS-ID list filtering, standard-code translation, self-DIAMOND `blastp` (evalue 0.001, 25 hits), and the full DTW/phase/edit-distance scoring stack. It writes the GSAQ table plus `_quality_distribution.tab`, `_summary.txt`, `_detailed_results.txt` and `_high_quality_pairs.txt`, and shows the comprehensive summary in the Result tab. Requires `diamond` on PATH. Verified byte-for-byte against the TBtools driver for GFF3 and GTF (including the TBtools quirk that GTF input yields an empty GSAQ table) and for CDS-list subsets.
- **GXF Re-build from Sequences** takes an mRNA FASTA and a genome DNA FASTA, runs `blastn -ungapped -dust no` (via `makeblastdb`) and reconstructs rough gene structures with the same chaining/extension rules as TBtools' `BatchGffReconstructor`. It writes a GFF3 of `exon` records (`chr<TAB>TBtools<TAB>exon<TAB>start<TAB>end<TAB>.<TAB>strand<TAB>.<TAB>ID=exon<n>;Parent=<mRNA_ID>;Info=<query start>,<query end>`) and a not-good ID file for queries that could not be placed. `Search Range` (default 20000) bounds how far hits are joined/extended and `Max Pre Hits` (default 500) is the BLAST `-max_target_seqs` value. Output files are optional: a directory becomes `<dir>/<mRNA_stem>.rebuilt.gff3` and `<dir>/<mRNA_stem>.noGoodIDs.txt`, and when an output is blank the content is shown in the Result tab. The GFF3 and not-good outputs were verified byte-for-byte against TBtools 2.570, including its rule of listing plus-strand genes whose 5' end was extended in the not-good file.
- **GXF Gene Position & Info. Extract** takes a GFF3/GTF input, an optional gene-position output file, an optional chromosome-length-info output file and a `Target Feature` regex (default `cds`, case-insensitive, matched against the whole feature name). It writes one row per mRNA/transcript feature: `chr<TAB>ID<TAB>start<TAB>end<TAB>strand`, followed by every attribute key discovered across mRNA/transcript records as `key<TAB>value`; multiple values are joined with `;;;`, and missing attributes use `<ID>-NA`. GTF `gene_id`/`transcript_id` are converted to GFF-style `Parent`/`ID` in the same order TBtools uses. The second file contains `chr<TAB>max feature endpoint` for every chromosome. Target-feature Parent intervals not represented by an mRNA/transcript ID produce the TBtools fallback rows `chr<TAB>Parent<TAB>max end<TAB>min start`, with the TBtools warning `Fixed CDS to Parent Info. Automately.` Both output files are optional; the Result tab previews both tables. Directory output paths derive `<dir>/<input_stem>.genePos.txt` and `<dir>/<input_stem>.chrLenInfo.txt`.

The remaining menu entries (for example most GFF/GTF, GO/KEGG and Graphics tools) currently open placeholder pages without controllers.

## Configuration and data

Application data is stored under `~/.config/tbtools/` (the directory keeps the earlier `tbtools` name for compatibility):

- `config.json` stores settings such as `blast_db_dir`, `last_dir`, and the optional NCBI `ncbi_email`, `ncbi_api_key` and `smart_max_records` values.
- The default BLAST database directory is `~/.config/tbtools/blast_dbs`.
- Database groups are stored in `<blast_db_dir>/db_groups.json`.

## Project layout

```text
GNtools/
├── AUTHORS                      # Project author
├── COPYING                      # GNU GPL v3 license text
├── NEWS                         # Release notes
├── io.github.Kiri2002.GNtools.json  # Flatpak manifest
├── meson.build                  # GNOME Builder / Meson build
├── README.md                    # Project documentation
├── AGENTS.md                    # Working guide for AI agents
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
├── po/                          # gettext translation scaffold
│   ├── LINGUAS
│   ├── POTFILES.in
│   └── meson.build
└── src/
    ├── __init__.py
    ├── main.py                  # Adw.Application and application shell
    ├── window.py                # Gtk.Template main window
    ├── window.ui                # Main window template
    ├── shortcuts-dialog.ui      # Adw.ShortcutsDialog
    ├── gntools.in               # Installed launcher template
    ├── gntools.gresource.xml    # Compiled window/shortcut/CSS resources
    ├── meson.build
    ├── app_info.py              # Application ID, version and developer metadata
    ├── page_loader.py           # Loads page .ui files and binds tool controllers
    ├── config.py                # Paths and persistent settings
    ├── menu_structure.py        # Sidebar menu tree
    ├── style.css                # Global Adwaita overrides
    ├── ui/
    │   ├── pages/               # One .ui per menu leaf; paths mirror menu paths
    │   └── widgets/             # Shared page widgets/templates
    └── tools/
        ├── __init__.py
        ├── widgets.py
        ├── blast_zone.py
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
        ├── orf_utils.py
        ├── complete_partial_orf_predict_single_mode.py
        ├── complete_orf_predict_batch_mode.py
        ├── batch_translate_cds_to_protein.py
        ├── six_frame_translate.py
        ├── primer_check.py
        ├── gxf_sequences_extract.py
        ├── gxf_genome_match_test.py
        └── gxf_gene_position_info_extract.py
```

`PageLoader` maps a menu path to `src/ui/pages/<snake_case path>/<snake_case title>.ui` and dispatches controllers by page title in `src/page_loader.py` (installed as the `gntools.page_loader` module).

## Development

- The Meson project retains its desktop-entry, AppStream and GSettings-schema validation tests (`meson test -C build`). There is no application test suite yet; changes are checked by compiling the changed modules (`python3 -m py_compile …`) and exercising pages with temporary data using a headless GTK harness.
- Tool pages follow the existing Adwaita layout conventions and reusable patterns (`bind_file_chooser`, `GLib.idle_add` for thread results, `Gtk.FileList` drop targets for drag & drop).
- AI coding agents working in this repository should read [AGENTS.md](AGENTS.md) first. It records the collaboration workflow, UI conventions, GTK pitfalls and the feature status log.

## Credits

GNtools is developed by **Kiri** ([kiri@vern.cc](mailto:kiri@vern.cc)).

Development time: **2026.12.14**

GNtools is a Python / GTK4 rewrite inspired by [TBtools](https://github.com/CJ-Chen/TBtools-II).

## License

GNtools is licensed under the **GNU General Public License version 3 or later** (`GPL-3.0-or-later`). See [COPYING](COPYING) for the full license text.

## Community

- Telegram Group: https://t.me/+T3HqPdCd8ZE0MGY1
- QQ Group: 1127159834
- WeChat Group:

<img src="assets/wechat-group-qr.png" alt="WeChat group QR code" width="200">
