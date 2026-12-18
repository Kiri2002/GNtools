GO and KEGG analysis
====================

Gene Ontology
-------------

All GO tools need a ``go-basic.obo`` file and a *query2GO* annotation table
(``gene<TAB>GO:…``).

.. list-table::
   :header-rows: 1
   :widths: 27 27 46

   * - Tool
     - Inputs
     - What it does
   * - **GO Annotation**
     - BLAST XML (or query→GI table), idmapping file
     - Filters hits by coverage and E-value, maps IDs to GO terms through a PIR
       idmapping database and writes ``query<TAB>GO:…`` rows.
   * - **GO Enrichment**
     - OBO, query2GO background, selection genes, output directory
     - Hypergeometric enrichment split into MF/CC/BP with rank-based BH
       correction and a merged final table. Supports GO slim subsets.
   * - **GO Term Parse**
     - OBO, query2GO
     - Expands annotations with names and ancestors and writes Gene→GO and
       GO→Gene tables.
   * - **GO Level Count**
     - OBO, query2GO, level
     - Counts annotated genes per GO term at one level and optionally draws a
       bar chart.
   * - **GO Level Compare**
     - OBO, several query2GO files, level
     - Compares level counts between samples and draws a grouped percentage bar
       chart.
   * - **Prepare GO Annotation for BiNGO in Cytoscape**
     - query2GO
     - Writes BiNGO's ``gene = 0000001`` annotation format.
   * - **Simple Enrich**
     - Any count table
     - Adds a hypergeometric p-value and BH-adjusted p-value to a tab-separated
       table with chosen count columns.
   * - **Enrichment Bar Plot**
     - Enrichment table
     - Draws horizontal ``−log10(p)`` bars coloured by class, with a max-term
       filter.
   * - **eggNOG-mapper Helper**
     - ``*.emapper.annotations``
     - Splits an eggNOG annotation into description, GO, KEGG EC/Knum/pathway
       and Pfam tables.

.. note::

   The local eggNOG-mapper pipeline is not included in GNtools; it needs the
   eggNOG database. Use the online eggNOG-mapper and feed its annotations to
   **eggNOG-mapper Helper**.

KEGG
----

.. list-table::
   :header-rows: 1
   :widths: 27 27 46

   * - Tool
     - Inputs
     - What it does
   * - **KEGG Enrichment Analyse**
     - Organism code, selection genes, optional background genes
     - Downloads gene→pathway links from the KEGG REST API and runs
       hypergeometric enrichment with BH correction.
   * - **KEGG Pathway Map Illustrate**
     - Folder of KEGG map HTML+PNG, gene→KO table, gene→value table
     - Paints log2 fold changes (up/down colours) or explicit RGB colours onto
       the maps and writes a browsable map set with summary pages.

KEGG Enrichment tips
~~~~~~~~~~~~~~~~~~~~

* The organism code is the KEGG three- or four-letter code, e.g. ``ath``
  (Arabidopsis), ``hsa`` (human) or ``eco`` (E. coli K-12).
* Gene IDs may be written with or without the organism prefix; ``b0114`` and
  ``eco:b0114`` are equivalent.
* Leave the background empty to use every annotated gene of the organism, or
  paste a custom background list.

KEGG Pathway Map tips
~~~~~~~~~~~~~~~~~~~~~

Download the map pages from KEGG (the HTML and PNG of a pathway) into one
folder, then provide:

* the **gene→KO table**, e.g. ``gene<TAB>K00001,K00002``;
* the **gene→value table**: either ``gene<TAB>log2FC`` or
  ``gene<TAB>r,g,b`` (the comma selects RGB mode).

The output directory receives ``map<id>.png``, a rewritten ``map<id>.html``
with hover information and two summary pages. *Remove maps without selected
genes* deletes the maps that ended up without any hit.
