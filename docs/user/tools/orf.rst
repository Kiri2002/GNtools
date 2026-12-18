ORF prediction and translation
==============================

.. list-table::
   :header-rows: 1
   :widths: 26 30 44

   * - Tool
     - Inputs
     - What it does
   * - **Complete/Partial ORF Predict (Single Mode)**
     - Nucleotide FASTA (pasted or file), minimum peptide length
     - Searches all six frames and lists every ORF with coordinates, frame,
       nucleotide and peptide sequence in the Result tab.
   * - **Complete ORF Predict (Batch Mode)**
     - Nucleotide FASTA, output path
     - Keeps the longest complete ORF per sequence (start and stop codon
       required, at least 33 aa excluding the terminal stop).
   * - **Batch Translate CDS to Protein**
     - CDS FASTA, output path
     - Translates every record in frame 1 with the standard code; stops become
       ``*``.
   * - **Six Frame Translate**
     - Nucleotide FASTA, output path
     - Writes six translation records per sequence plus the longest stop-free
       peptide for each.

Conventions
-----------

* **Single mode** coordinates are 0-based and end-exclusive. The *startCodon*
  and *stopCodon* switches require an ATG start and a stop codon; unchecking
  them allows 5′/3′-incomplete ORFs and non-ATG starts. Only the first FASTA
  record is used when the input contains several; a warning is logged.
* **Batch mode** uses complete ORFs only. The chosen output is the CDS file;
  GNtools also writes ``<output>.Pep.fa`` (proteins) and ``<output>.NoORF``
  (IDs without a valid ORF). Headers are ``<ID> predicted ORF`` and
  ``<ID> predicted ORF protein``. If the output is a directory, the CDS file
  becomes ``<dir>/<input_stem>.ORF.fa``.
* **Translate CDS** ignores incomplete codons at the end and reports how many
  bases were skipped in the Log.
* **Six Frame Translate** headers are ``<ID> - frame 1`` … ``- frame -3``; the
  longest-peptide file is ``<output>.LongestORF``.
