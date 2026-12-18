BLAST XML visualisation
=======================

**BLAST → BLASTXML Visualization** turns a BLAST XML file into either text or
figures. Every page takes the XML file, an optional query ID filter, an
optional hit ID filter and an output path. With no filters the first query and
its first hit are used.

.. list-table::
   :header-rows: 1
   :widths: 26 74

   * - Page
     - Result
   * - **Imitate NCBI-Web Plot**
     - Summary figure: the query is drawn as a bar and each hit alignment as a
       coloured HSP bar along it (up to 20 hits).
   * - **Alignment View**
     - Text alignment blocks (Query / Match / Sbjct) for one hit.
   * - **Dot-plot**
     - Query-coordinate versus subject-coordinate dot-plot for the HSPs of one
       hit.
   * - **Pileup Graph**
     - Hit-depth profile along the query (up to 50 hits).

The figures are written as PNG at 150 dpi. They are new matplotlib renderings,
not the jigplot figures TBtools draws, so they are not pixel-identical, but they
show the same information.

A quick use case: run **BLAST → BLASTXML to Table** first to confirm the XML is
readable, then visualise the same file to inspect a hit.
