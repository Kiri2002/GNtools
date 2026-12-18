Shared helpers
==============

New tools should reuse these modules instead of re-implementing parsers. The
generated :doc:`api/index` contains the full reference for every public class
and function mentioned here.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Module
     - Responsibility
   * - ``gntools.tools.widgets``
     - File-chooser binding, dialog helpers, opening files with the system
       default application.
   * - ``gntools.tools.gxf_page_base``
     - ``GxfPageController`` base class (see :doc:`controllers`).
   * - ``gntools.tools.fasta_id_utils``
     - FASTA/table format detection, header streaming, ID simplification and
       rename-map parsing.
   * - ``gntools.tools.ncbi_utils``
     - NCBI E-utilities client (``esearch``, ``elink``, ``efetch``), ID-type
       detection and resolution, FASTA/GenBank record IDs.
   * - ``gntools.tools.orf_utils``
     - Codon table, reverse complement, frame translation, six-frame ORF
       search.
   * - ``gntools.tools.primer_check``
     - Primer parsing and mismatch-aware amplicon search/formatting.
   * - ``gntools.tools.gxf_io``
     - TBtools-compatible GFF3/GTF parsing and writers
       (``GFFAttrParser``/``GTFAttrParser``, ``gtf2gff``/``gff2gtf``,
       ``Gff3Writer``/``GtfWriter``/``GXFWriter``).
   * - ``gntools.tools.gxf_sequences_extract``
     - GFF3/GTF record iteration and the feature/attribute discovery used by
       several GXF tools.
   * - ``gntools.tools.blast_xml_tables``
     - Streaming BLAST XML reader (expat), table converters and Java
       ``Double.toString`` formatting.
   * - ``gntools.tools.blast_xml_plots``
     - BLAST XML model loader for the four visualisation pages.
   * - ``gntools.tools.go_enrichment``
     - OBO parser, GO level/ancestor engine, enricher and the BH adjustment
       (``GoEnrichment._padjust``) reused by the level tools and KEGG
       enrichment.
   * - ``gntools.tools.simple_enrich``
     - ``_hypergeom_pvalue``: the Apache-Commons-Math-compatible
       hypergeometric test.
   * - ``gntools.tools.tree_visualizer``
     - Tree PNG rendering for Blast Zone.

Importability
-------------

Tool modules import GTK at module level (after ``gi.require_version``), and
importing them does not require a running application or a display. Keep
expensive work inside functions, not at import time, so the API documentation
and headless checks stay fast.

Where to put a new helper
-------------------------

* Reusable parsing/formatting: a new module under ``src/tools/`` with plain
  functions.
* GTK-only glue (dialogs, drag & drop): ``widgets.py``.
* GFF3/GTF serialization rules: ``gxf_io.py``, so every GXF tool stays
  consistent.
* A helper used by only one tool can stay in that tool's module until a second
  user appears.
