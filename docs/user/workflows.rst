Common workflows
================

These walkthroughs connect several tools into a complete analysis. The menu
paths are the ones shown in the sidebar.

From genes to a phylogenetic tree
---------------------------------

1. **BLAST → Blast Zone** — press **+** and create a database from your
   reference FASTA. Wait for ``makeblastdb`` to finish; the database appears in
   the tree.
2. Paste your query sequences into the query area and tick the databases to
   search. Press **Run**. GNtools picks ``blastn``/``blastp``/… automatically
   and merges the hits.
3. When the run finishes, press **Visualize Tree**. The pipeline runs seqkit,
   MAFFT, modeltest-ng and RAxML-NG and opens the resulting tree image.
4. The workspace folder ``<output_stem>_Tree_Workspace/`` keeps the alignment,
   the model choice and the tree files for publication.

Cleaning an annotation
----------------------

1. **Sequence Toolkit → GFF3/GTF Manipulate → GXF Genome Match Test** — make
   sure the GFF3/GTF and the genome FASTA belong together.
2. **GXF Fix** — repair IDs, missing features and phases. Keep the fixed file
   as the new reference.
3. **GXF Quick Diagnosis** — read the issue table to see what is left.
4. **GXF Phase Check** if you want a corrected/problematic split and a report
   instead of the combined Fix output.
5. **GXF Stat** — store the statistics for the “before” and “after” states.
6. **GXF Select**, **GXF Stat**, **Gene Density Profile** or **Representative
   GXF Obtain** for downstream analyses.

GO annotation and enrichment
----------------------------

1. Run a BLAST search of your proteins against a reference (for example
   **BLAST → BLAST GUI Wrapper → Quick Protein Anno**) and keep the XML output.
2. Download a PIR ``idmapping`` file for the reference proteome.
3. **GO & KEGG → Gene Ontology → GO Annotation** — input the BLAST XML, the
   idmapping file and the coverage/E-value thresholds. The result is a
   query2GO table.
4. **GO Enrichment** — use the query2GO table as background, paste the genes of
   your selected set and choose an output directory. The final table is
   ``<selection>.GO.Enrichment.final.xls``.
5. **Enrichment Bar Plot** — visualise the ``P_value`` column of the final
   table. Select the term/class/p-value columns by name and the maximum number
   of terms.

Comparing GO levels between samples
-----------------------------------

1. Prepare one query2GO file per sample (for example by splitting the GO
   Annotation output).
2. **GO & KEGG → Gene Ontology → GO Level Count** once per sample to check the
   term counts at the level you care about.
3. **GO Level Compare** — add all query2GO files, give each a label, choose the
   level and an output directory. It writes a combined table and a grouped bar
   chart of percentages of annotated genes.

KEGG enrichment and pathway maps
--------------------------------

1. **GO & KEGG → KEGG → KEGG Enrichment Analyse** — enter the KEGG organism
   code (e.g. ``eco``), paste your gene IDs and run. The table lists pathways
   sorted by p-value with the genes that contributed.
2. Download the KEGG pathway HTML+PNG pages you want to show.
3. Use **eggNOG-mapper Helper** or your annotation to build a gene→KO table,
   and a second table with ``gene<TAB>log2FC`` (or RGB values).
4. **KEGG Pathway Map Illustrate** — select the map folder, both tables and an
   output directory. Open ``map<id>.html`` in a browser to see the painted map
   with hover information.

Downloading a large sequence set
--------------------------------

1. Put the accessions or IDs in a text file, one per line.
2. **Sequence Toolkit → NCBI Sequence Fetch → Bulk NCBI Sequence Download
   (Advanced)** — choose ``nuccore`` or ``protein``, FASTA or GenBank, enable
   *Greedy Mode* if some IDs are free text.
3. If the list mixes ID types, use **NCBI Smart Mixed-ID Fetch** instead: it
   detects each type, converts to the chosen database and writes a report of
   what was fetched.

Predicting ORFs in a genome
---------------------------

1. **Sequence Toolkit → ORF Prediction → Complete ORF Predict (Batch Mode)** —
   input the genome FASTA and an output path. You get CDS, protein and NoORF
   files.
2. **Batch Translate CDS to Protein** if you only need proteins from existing
   CDS records.
3. **Six Frame Translate** for a quick look at all reading frames of a small
   sequence.
