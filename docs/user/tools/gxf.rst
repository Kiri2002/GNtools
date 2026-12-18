GFF3/GTF annotation tools
=========================

**Sequence Toolkit → GFF3/GTF Manipulate** works on GFF3 and GTF files. Most
tools also take a genome FASTA, and output either GFF3/GTF or tab-separated
tables. The file formats follow TBtools conventions, so files can be moved
between GNtools and TBtools without conversion.

Fixing and checking
-------------------

.. list-table::
   :header-rows: 1
   :widths: 26 26 48

   * - Tool
     - Inputs
     - What it does
   * - **GXF Fix**
     - GFF3/GTF, output
     - Sorts and repairs an annotation: ID/Parent repair, missing mRNA, exon,
       UTR and gene features, duplicated feature IDs, CDS phase correction and
       a pretty-sorted GFF3 output. Creates side files for dangling mRNAs and
       the phase pass.
   * - **GXF Phase Check**
     - GFF3/GTF, output stem
     - Validates and corrects CDS phases per transcript, writing corrected and
       problematic records plus a report and a problematic-ID summary.
   * - **GXF Quick Diagnosis**
     - GFF3/GTF
     - Lists transcripts with CDS phase errors, unusual CDS lengths
       (< 90 nt or > 10500 nt) and — optionally — excessive 5′/3′ UTR
       fractions.
   * - **GXF Stat**
     - GFF3/GTF
     - Runs GXF Fix and reports per-gene/mRNA structure statistics (ranges,
       exon/intron/CDS/UTR counts) with global totals.

Selecting, renaming and merging
-------------------------------

.. list-table::
   :header-rows: 1
   :widths: 26 26 48

   * - Tool
     - Inputs
     - What it does
   * - **GXF Select**
     - GFF3/GTF, ID list
     - Keeps records whose ID/Parent (``transcript_id``/``gene_id`` for GTF) is
       in the list.
   * - **GXF Rename**
     - GFF3/GTF, ``OldName<TAB>NewName`` map
     - Renames ID, Parent, ``gene_id``, ``transcript_id`` and ``name`` values,
       preserving format and attribute order.
   * - **GXF ID Prefix**
     - GFF3/GTF, prefix
     - Prepends a prefix to chromosome IDs and to GFF3 ID/Parent (GTF
       ``gene_id``/``transcript_id``).
   * - **GXF Cat**
     - Several GFF3/GTF files, output prefix
     - Fixes each input, renames IDs that repeat across files, merges the
       annotation and writes conflicting regions to separate files.
   * - **GXF Split**
     - GFF3/GTF, output prefix, number of files
     - Fixes the input, de-collapses multi-Parent records and splits the
       annotation into N files by overlapping region groups.
   * - **GXF Patch**
     - Reference and patch GFF3/GTF
     - Merges a patch annotation into a reference: novel and patched records,
       deleted records and conflict reports.
   * - **GXF Struct. Anno. Compare**
     - Two GFF3 files, output directory
     - Compares genes and transcripts and writes summary/log CSVs, a BED track
       and curation tables. Figures are not produced.

Working with genes and features
-------------------------------

.. list-table::
   :header-rows: 1
   :widths: 26 26 48

   * - Tool
     - Inputs
     - What it does
   * - **GXF Sequences Extract**
     - GFF3/GTF, genome FASTA
     - Extracts feature sequences grouped by a feature ID, with optional
       feature-count filters, upstream/downstream flanks and attribute-rich
       headers. *Initialize* must be pressed first.
   * - **GXF Genome Match Test**
     - GFF3/GTF, genome FASTA
     - Checks that the annotation's sequence IDs exist in the genome and reports
       intersection/difference counts.
   * - **GXF Gene Position & Info. Extract**
     - GFF3/GTF
     - Writes per-mRNA positions and attributes plus chromosome maximum feature
       endpoints.
   * - **GXF Re-build from Sequences**
     - mRNA FASTA, genome FASTA
     - BLASTs the mRNAs against the genome and reconstructs rough exon models
       as GFF3, with a not-good ID list.
   * - **GXF mRNA Feature Re-calc**
     - GFF3/GTF
     - Adds a missing mRNA feature (source ``Recall``) for every
       exon/CDS/UTR/codon group.
   * - **GXF Region Overlap**
     - GFF3/GTF, region table
     - Keeps records overlapping ``chr<TAB>strand<TAB>start<TAB>end`` regions,
       plus all descendants, with optional extend length and strand ignoring.
   * - **GXF Representative mRNA ID Select**
     - GFF3/GTF
     - Picks the longest transcript per gene by total target-feature length and
       writes ``transcript<TAB>gene<TAB>length``.
   * - **Representative GXF Obtain**
     - GFF3/GTF
     - Keeps the full annotation slice for the representative transcripts and
       genes.
   * - **Gene Density Profile**
     - GFF3/GTF, optional chromosome lengths
     - Counts representative genes in fixed-size bins per chromosome and writes
       ``chr<TAB>start<TAB>end<TAB>count``.
   * - **Gene Family Gene Structure Error Detect**
     - GFF3/GTF, genome FASTA, optional CDS ID list
     - Extracts CDS, self-aligns proteins with DIAMOND and scores gene-structure
       consistency to flag likely annotation errors. Requires ``diamond``.

Suggested workflow
------------------

A robust way to clean an annotation:

1. **GXF Genome Match Test** — confirm the annotation and genome belong
   together.
2. **GXF Fix** — repair IDs, missing features and phases; use its output as the
   input of everything else.
3. **GXF Quick Diagnosis** or **GXF Phase Check** — inspect what is still
   suspicious.
4. **GXF Stat** — record the annotation statistics before and after.
5. Continue with **Select / Rename / Cat / Split / Patch** as needed.

TBtools compatibility
---------------------

Most of these tools are byte-for-byte compatible with TBtools 2.570 for GFF3
and GTF input: GXF ID Prefix, Rename, Select, mRNA Feature Re-calc, Region
Overlap, Representative mRNA ID Select, Representative GXF Obtain, Gene Density
Profile, Phase Check, Fix, Stat, Cat, Split, Patch and Struct. Anno. Compare.
GNtools sometimes handles malformed input more gracefully (for example
duplicate IDs or records without a valid parent), where TBtools would crash.
