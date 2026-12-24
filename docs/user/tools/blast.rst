BLAST tools
===========

Local and remote BLAST, database management and the downstream wrappers live
under **BLAST**. All local tools need BLAST+ on ``PATH``; the DIAMOND-based
tools need ``diamond``.

BLAST databases — Blast Zone
----------------------------

**BLAST → BLAST GUI Wrapper → Blast Zone** is the database manager.

* Databases are read from the BLAST database directory
  (``~/.config/tbtools/blast_dbs`` by default). Groups can be created and
  databases moved between groups by drag & drop. Long database names are
  shortened in the list so the coloured ``[DNA]``/``[Protein]`` type tag stays
  visible; the full name is shown in the tooltip.
* **+** creates a database with ``makeblastdb`` from a FASTA or FastQ file;
  FastQ input is converted to FASTA and stored as the ``.fasta`` backup before
  the database is built. **−** deletes the selected database; the context menu
  renames or deletes groups and databases.
* A copy of the source FASTA is kept as ``<database_name>.fasta`` next to the
  database, and the tree pipeline uses it.
* Select one or more databases (use the checkboxes), paste a query and press
  **Run**: the correct BLAST program is chosen automatically for each database
  combination. The **BLAST mode** field is read-only: it shows **Auto** until
  both a query and at least one database are selected, then the program(s) that
  will be used (for example ``blastp``).
* Mixing DNA and protein databases is allowed. Raw outputs stay mixed, and
  Fasta extract writes the original database sequences. When building a tree
  from a mixed selection, DNA subject sequences are translated to protein
  (six-frame translation, longest ORF) while protein subjects are kept. A
  tooltip on **Build a PhyloTree** appears only in this mixed-DB case and
  recommends using same-type databases for reliable trees.
* Output formats are checkboxes for **Tabular**, **XML**, **JSON** and
  **Fasta extract**; **Tabular and XML are checked by default**. BLAST runs to
  XML for each database first and converts the selected formats locally.
  Fasta extract writes all subject sequences from the selected database(s);
  a typed FASTA suffix such as ``.fa`` is preserved, otherwise ``.fasta`` is
  used. **Merge** is checked by default: one file per selected format contains
  all databases. When it is unchecked, each database gets its own files named
  ``<base>_<database>.<ext>``; the database suffix is shown on a separate
  orange line below the output name, in compact form, with the full list in
  its tooltip.
* The output box takes a base name without extension, defaults to
  ``<Query>_blast`` in the query directory, and shows the selected suffixes
  live. The same suffix notice as BLAST Query vs Subject applies.

Tree building
~~~~~~~~~~~~~

After a BLAST run the **Visualize Tree** button becomes available once a tree
exists. Subject IDs are read from the BLAST **XML** result (not from the
tabular table), then the pipeline runs ``seqkit grep`` → ``mafft`` →
``modeltest-ng`` → ``raxml-ng``, picks the best model, writes the tree under
``<output_stem>_Tree_Workspace/`` and opens the rendered PNG in your image
viewer. If XML output was unchecked, an internal XML copy is retained for the
tree pipeline. Sequence IDs duplicated across selected databases are
de-duplicated before alignment, so shared subject IDs do not cause duplicate
taxa errors.

BLAST defaults and e-values
----------------------------

* Local BLAST pages (all except Remote BLAST, which runs at NCBI) have a
  **Stop** button next to **Run**. It terminates the running
  ``makeblastdb``/BLAST/DIAMOND process group and returns the page to idle with
  ``Stopped by user.`` in the Result tab. Blast Zone has its own Stop control.
* After a successful BLAST run the **Result** tab shows the first **500 lines**
  of the result file (like ``head -n 500``), followed by a note when the file is
  longer. The full file stays at the path shown above the preview.
* BLAST pages choose their thread count automatically; there is no threads/CPU
  field to configure. They use all CPUs available to the process, capped at
  **16**, because BLAST+ scaling saturates around 8–16 threads and extra
  threads mostly add I/O and memory pressure. The value comes from
  ``gntools/tools/blast_defaults.py:max_threads()`` (CPU affinity when
  available, otherwise the CPU count).
* All BLAST pages start with an E-value of **1 × 10⁻⁵**, **500** maximum
  target sequences and **250** maximum alignments per target (fields that a
  page does not offer are simply absent). These values live in one place,
  ``gntools/tools/blast_defaults.py``, so the tools stay consistent.
* Most BLAST pages offer an output format selector with **Tabular**, **XML**
  and **JSON**; **Tabular** is the default. Labels are plain names (no
  ``(outfmt 6)``-style suffixes). **BLAST Query vs Subject** instead uses
  checkboxes for Tabular, XML and JSON, with **Tabular and XML checked by
  default**, plus an optional **Fasta extract** checkbox for writing all
  subject sequences.
* E-value fields display scientific notation such as ``1 × 10⁻⁵``. Clicking
  into the field switches it to a plain decimal (``0.00001``) with the text
  selected; after leaving the field the value is parsed and shown in
  scientific notation again. ``1e-5``, ``0.00001`` and ``1 × 10⁻⁵`` are all
  accepted.
* **BLAST Query vs Subject** detects the sequence types of both inputs
  (first ~200 kb sampled) and chooses the program automatically:

  ========  =========  ========  ==========================================
  Query     Subject    Program   Meaning
  ========  =========  ========  ==========================================
  Protein   Protein    blastp    Direct protein–protein comparison
  DNA/RNA   DNA/RNA    blastn    Direct nucleotide–nucleotide comparison
  Protein   DNA/RNA    tblastn   Protein query vs translated DNA database
  DNA/RNA   Protein    blastx    Translated DNA query vs protein database
  ========  =========  ========  ==========================================

  ``tblastx`` is not offered. The BLAST program is a read-only value that
  starts as **Auto** and becomes e.g. **Auto (tblastn)** after both inputs are
  selected; it cannot be chosen incorrectly. Mixed or undetectable input shows
  a red warning and disables **Run**. The page shows the detected type (and
  FastQ status) under each input.
* Both inputs accept a **FASTA or FastQ file** or **pasted text** (File/Paste
  tabs); FastQ is converted to FASTA internally before the temporary BLAST
  database is built, and quality scores are discarded. The page uses one
  two-column layout (inputs left, parameters right) and replaces the old
  *Two Sequence Files*, *Two Sequence Sets*, *Several Sequences to a Big File*
  and *Several Sequences to FastQ* pages.
* **BLAST Query vs Subject** always runs BLAST to XML first, then converts
  that XML to Tabular and/or JSON when those checkboxes are selected. Output
  names default to ``<Query>_blast_<Subject>.<ext>`` next to the query file;
  the supported suffixes are ``.tsv``, ``.xml``, ``.json`` and FASTA variants
  (``.fasta``, ``.fa``, ``.faa``, ``.fna``, ``.ffn``, ``.frn``). A recognized
  suffix typed in the output box is colour-coded and stripped before the
  selected suffixes are appended; multiple selected formats produce one file
  per suffix. If no FASTA suffix is supplied, ``.fasta`` is used.

**Quick Protein Anno** links directly to UniProt for the reviewed Swiss-Prot
FASTA:
`UniProt downloads page <https://www.uniprot.org/help/downloads>`_.
The same link is shown under the database field on the page.

BLAST wrappers
--------------

.. list-table::
   :header-rows: 1
   :widths: 27 24 49

   * - Tool
     - Inputs
     - What it does
   * - **BLAST Query vs Subject**
     - Query/subject FASTA or FastQ files, or pasted sequences
     - Unified replacement for Two Sequence Files, Two Sequence Sets, Several
       Sequences to a Big File and Several Sequences to FastQ. Auto-detects
       types/program, converts FastQ to FASTA, builds a temporary subject
       database, runs XML first, and writes the selected Tabular/XML/JSON
       outputs plus an optional subject FASTA.
   * - **Reciprocal BLAST**
     - Query and subject FASTA, output prefix
     - Forward and reverse BLAST or DIAMOND; writes the reciprocal mapping,
       best hits and the five TBtools-format output files.
   * - **The Best ID Converter**
     - Query and subject FASTA, output prefix
     - Reciprocal BLAST plus an Excellent/Good/Average/Fair/Poor ID conversion
       table.
   * - **Regions Between Two Genomes**
     - Two genomes, region table
     - Extracts region pairs, BLASTs them and writes a tab6 table with region
       offsets applied.
   * - **Remote BLAST (via Web)**
     - FASTA records, nt/nr database, NCBI parameters
     - Submits each record to the NCBI BLAST URL API, waits for the result and
       concatenates it in Tabular, XML or JSON form. The database dropdown
       offers **nt** and **nr**, and the default output format is **Tabular**.
   * - **e-Genome Walking or e-Race**
     - Reads/DB, seed sequence, hook length
     - Extends a seed from its 3′ end with iterative BLAST-based walking.
   * - **Quick Protein Anno**
     - Protein FASTA, SwissProt-style database
     - DIAMOND search plus summary annotation table.
   * - **Quick Gene Family Identification**
     - Query/reference protein FASTA, family ID list
     - Finds family members with DIAMOND/BLASTP, family seeding and iterative
       auto-fill.
   * - **BLASTXML to Table**
     - BLAST XML
     - Converts XML to the 14-column Blast+ tabular (outfmt 6) table. The
       output format is fixed; no mode or hit-limit parameters are shown.
       Selecting an XML file auto-fills the output as
       ``<input_stem>_blast.tsv`` next to the XML; a manually edited output
       path is preserved.

Notes
-----

* Blank output paths usually derive a name from the input, e.g.
  ``<query_stem>_blast_<subject_stem>.<ext>`` for BLAST Query vs Subject.
* The wrappers accept extra ``makeblastdb``/``blast`` options as a free-text
  field; use the same syntax as on the command line.
* **e-Genome Walking** chooses the best extension deterministically (longest
  valid extension, then best bitscore, then read ID). TBtools asks you to pick
  interactively; the automatic choice is what makes the page usable headless.
* **Remote BLAST** logs every submitted RID followed by a status link such as
  ``https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&RID=JC9HY5B9014``, so a
  running search can be checked in a browser while the tool waits.
  **Run** adds the current form as a task in the **Tasks** panel instead of
  blocking the page: one task runs at a time and the remaining tasks queue.
  Each row shows a status icon and label (Queued, Running, Finished, Failed);
  right-click offers Cancel queued task, Remove task, Show log and Show result,
  and the buttons below the list remove all finished or all queued tasks.
  Clicking a finished task shows its output ``file://`` URL and a preview;
  clicking a queued/running task shows its live log.
* Remote BLAST refuses an output path already reserved by another task, touches
  accepted output files so the name is registered, and generates a unique
  timestamped name when the output field is left blank.
* Pasting sequences runs live type detection (**Protein**, **DNA**, **RNA**,
  **Nucleic** or **Mixed**). The **Task mode** panel under the parameters shows
  ``Query | Mode | Database`` (for example ``Protein | blastp | Protein (nr)``),
  automatically switches to the compatible preset, and blocks incompatible
  program/database combinations (such as protein with ``blastn``/``nr``) with
  an inline warning and a disabled Run button.
* HTML error pages and NCBI server errors (for example an invalid query) are
  treated as failed records rather than successful results, so they are never
  written to the output file; the failure reason appears in the task log and
  Result tab.
