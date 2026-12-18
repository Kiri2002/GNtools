Primer Check (Simple e-PCR)
===========================

The primer check searches a subject FASTA for primer pairs and reports
predicted PCR products.

Input
-----

* **Primers** — two lines per pair:
  ``primer_ID<TAB>sequence`` (first the forward, then the reverse primer).
  FASTA primer records are accepted as well.
* **Subject** — the template FASTA.
* **Max Mismatch in Each Primer** — default 0. Mismatches are substitutions
  only (Hamming distance, no indels).

Rules
-----

* The subject is searched in its given orientation: the forward primer is
  matched directly and the reverse primer through its reverse complement.
* All non-overlapping forward/reverse combinations in the correct order are
  reported.
* Products use 0-based, end-exclusive coordinates and the TBtools-style layout
  ``start--left sequence-->>>>>>>--interior-->>>>>>>--right sequence--end``.
  Two output lines per product show the forward and reverse template strands,
  separated by ``=``.
* With no products the Result tab shows
  ``Sorry, no result found for all primers.``
* This page has no output-file field; results are always shown in the Result
  tab.
