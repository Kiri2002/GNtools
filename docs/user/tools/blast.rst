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
  databases moved between groups by drag & drop.
* **+** creates a database from a FASTA with ``makeblastdb``; **−** deletes the
  selected database; the context menu renames or deletes groups and databases.
* A copy of the source FASTA is kept as ``<database_name>.fasta`` next to the
  database, and the tree pipeline uses it.
* Select one or more databases (use the checkboxes), paste a query and press
  **Run**: the correct BLAST program is chosen automatically for each database
  combination and the results are merged.

Tree building
~~~~~~~~~~~~~

After a BLAST run the **Visualize Tree** button becomes available once a tree
exists. The pipeline runs ``seqkit grep`` → ``mafft`` → ``modeltest-ng`` →
``raxml-ng``, picks the best model, writes the tree under
``<output_stem>_Tree_Workspace/`` and opens the rendered PNG in your image
viewer.

BLAST wrappers
--------------

.. list-table::
   :header-rows: 1
   :widths: 27 24 49

   * - Tool
     - Inputs
     - What it does
   * - **Two Sequence Files**
     - Query and subject FASTA
     - Builds a temporary subject database, runs BLAST and writes XML, tabular
       or pairwise output.
   * - **Several Sequences to a Big File [Commonly Used]**
     - Query set, big subject FASTA
     - Same, but the subject is treated as one large reference file.
   * - **Two Sequence Sets**
     - Pasted query/subject sets
     - Plain text is wrapped as ``>Query`` / ``>Subject`` and searched.
   * - **Reciprocal BLAST**
     - Query and subject FASTA, output prefix
     - Forward and reverse BLAST or DIAMOND; writes the reciprocal mapping,
       best hits and the five TBtools-format output files.
   * - **The Best ID Converter**
     - Query and subject FASTA, output prefix
     - Reciprocal BLAST plus an Excellent/Good/Average/Fair/Poor ID conversion
       table.
   * - **Several Sequences to FastQ**
     - Read set (FastQ/FASTA), query sequences, DB directory
     - Builds a BLAST database from the reads and BLASTs the queries against
       it.
   * - **Regions Between Two Genomes**
     - Two genomes, region table
     - Extracts region pairs, BLASTs them and writes a tab6 table with region
       offsets applied.
   * - **Remote BLAST (via Web)**
     - FASTA records, NCBI parameters
     - Submits each record to the NCBI BLAST URL API, waits for the result and
       concatenates it in HTML/Text/XML/XML2/JSON2/Tabular form.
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
     - Converts XML to a Blast+ table, the TBtools self-defined table or a
       summary table.

BLASTall (Remote Version)
~~~~~~~~~~~~~~~~~~~~~~~~~~

**BLAST → BLAST GUI Wrapper → BLASTall (Remote Version)** is the GTK client for
XiaLab's remote BLAST service (the ``com.xialab.blastclient`` panel that
TBtools launches for this leaf).

* Configure **API Base URL** and an optional **API Key** (empty uses the
  TBtools default). **Fetch Species** lists the species/database names offered
  by the server; choose a database type, BLAST type, E-value and max targets.
* The sequence is cleaned (FASTA header and whitespace removed, 5–100,000
  characters), submitted to ``/blast/submit``, polled via ``/blast/status/…``
  and downloaded from ``/blast/results/…`` in tabular or XML form. The optional
  output path saves the result.
* The default endpoint currently answers **HTTP 502** (its upstream is down), so
  the page reports that error instead of hanging; it was verified end to end
  against a local stub implementing the documented API. Point the Base URL at a
  working mirror or future revival of the service. TLS verification is off by
  default because the service uses a self-signed certificate (matching
  TBtools); enable **Verify TLS** for a proper certificate.

Notes
-----

* Blank output paths usually derive a name from the input, e.g.
  ``<query_stem>.vs.<subject_stem>.blast.xml``.
* The wrappers accept extra ``makeblastdb``/``blast`` options as a free-text
  field; use the same syntax as on the command line.
* **e-Genome Walking** chooses the best extension deterministically (longest
  valid extension, then best bitscore, then read ID). TBtools asks you to pick
  interactively; the automatic choice is what makes the page usable headless.
