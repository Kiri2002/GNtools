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
     - Protein FASTA (DNA/CDS is translated automatically), local
       eggNOG-mapper v3 and the eggNOG 7 database
     - Runs eggNOG-mapper v3 and writes the standard
       ``.emapper.annotations`` table; optionally converts that table to
       ``.emapper.gff`` locally; also writes a gene→GO background table
       (``.query2GO.tsv``, selected by default) for GO Enrichment. A database
       manager shows local/expected/latest versions and can install the
       ~45 GB core database.
   * - **eggNOG-mapper (local)**
     - Protein FASTA, local eggNOG-mapper v3 and the eggNOG 7 database
     - Runs the local mapper directly with an output directory/prefix, CPU
       threads and E-value. Optionally auto-parses the annotations into the six
       Helper tables. Shares the database status/install controls with GO
       Annotation.
   * - **GO Enrichment**
     - OBO, query2GO background, selection genes, output directory
     - Hypergeometric enrichment split into MF/CC/BP with rank-based BH
       correction and a merged final table. Supports GO slim subsets. The page
       checks whether ``go-basic.obo`` is downloaded and whether a newer
       upstream version is available, and can download the latest file
       (default ``~/.local/share/gntools/go-basic.obo``). Choosing the query2GO
       file automatically fills the output directory with its folder.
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

   **GO Annotation** now uses a local eggNOG-mapper v3 installation
   (eggNOG 7). The page looks for ``emapper.py`` in
   ``~/Env/python/bio/bin`` and on ``PATH``. The database folder defaults to
   ``~/.local/share/gntools/eggnog-mapper`` and can be changed on the page.

   Use protein FASTA as input. If DNA/CDS is detected, the page translates it
   with the standard genetic code table and warns that the translation may be
   wrong; protein input is strongly preferred.

   The eggNOG 7 core database is about **45 GB** (~22 GB annotation database,
   ~23 GB DIAMOND search database, and <0.4 GB taxonomy/GO OBO/cache). RAM is
   the real constraint: ``--dbmem`` loads the ~22 GB ``eggnog.db`` into memory
   and needs 44–48 GB RAM. Even without ``--dbmem``, the annotation phase is
   memory-heavy; real tests with 5,000 proteins, 8 cores and 32 GB RAM still
   ran out of memory. A 16 GB system is not sufficient for that workload. If
   the machine does not have enough disk space and RAM, do not use this tool.

   The output box takes a base file name. **TSV** (``.emapper.annotations``) is
   selected by default; **GFF** (``.emapper.gff``) can also be selected. When
   both are selected, eggNOG-mapper runs once and the GFF is converted from the
   generated annotations table. The GFF represents each query as a protein
   ``CDS`` feature from 1 to its length, with the eggNOG annotations in
   ``em_*`` attributes. Versions are checked automatically once the page is
   opened; **Check Status** re-checks local compatibility and the latest
   upstream release.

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
