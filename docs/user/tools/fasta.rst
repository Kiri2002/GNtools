FASTA and ID tools
==================

All tools in **Sequence Toolkit → Fasta Tools** accept FASTA files (and often
pasted sequence text) and write plain text or FASTA output. Coordinates are
1-based and inclusive unless a page says otherwise.

.. list-table::
   :header-rows: 1
   :widths: 24 28 48

   * - Tool
     - Inputs
     - What it does
   * - **Fasta Extract (Recommended)**
     - FASTA file, ID list
     - Extracts or filters sequences with ``seqkit grep``. Options: extract
       vs. filter, match vs. contain, full word and case-insensitive.
   * - **Fasta Subseq (Basic)**
     - FASTA or pasted sequence, table
     - Extracts subsequences from a ``GeneID<TAB>ScaffoldId<TAB>Start<TAB>End``
       table. A start greater than the end returns the reverse complement.
   * - **Fasta Stats**
     - FASTA or pasted sequence
     - Per-sequence length, GC %, N count and sequence type, plus overall
       totals, N50 and length distribution. *Keep Only Sequence Length* writes
       an ID / length table.
   * - **Sequence Manipulate (Rev&Comp)**
     - FASTA or pasted sequence
     - Reverse, complement, DNA→RNA (T→U), IDs only, sequences only, upper or
       lower case, and one-line or wrapped formatting.
   * - **ID Simplify**
     - FASTA or ID/sequence table
     - Keeps the first token of each ID, optionally cuts at a *remove from*
       pattern and optionally strips a trailing ``.<number>`` version.
   * - **ID Rename**
     - FASTA, ``OldName<TAB>NewName`` map
     - Renames IDs from a map (paste, load or drop a file); descriptions are
       kept and unmatched IDs are unchanged.
   * - **ID Prefix**
     - FASTA
     - Prepends a required prefix to every sequence ID.
   * - **Fasta to Table Convert**
     - FASTA or table
     - Converts FASTA to ``header<TAB>sequence`` rows, or a table back to
       FASTA (first column header, last column sequence).
   * - **Merge and Split**
     - FASTA files
     - Merges several files, or splits one file by *records per file*,
       *number of files* or *KB per file*. Split files are named
       ``<prefix>_1.fasta``, ``<prefix>_2.fasta``, …
   * - **Fasta Get Representative**
     - FASTA, regular expression
     - Groups sequences by a regex on the full header and keeps the longest
       sequence per group.
   * - **Sequence Pattern Locate**
     - FASTA, regular expression
     - Finds regex matches with optional overlap and case insensitivity and
       writes ``SeqID  Start  End  Match``.
   * - **SSRminer**
     - FASTA
     - Mines simple sequence repeats using ``unit-min`` pairs such as
       ``1-10;2-6;3-5`` and writes motif, unit length and repeat count.
   * - **Fasta Window Stat**
     - FASTA
     - Sliding-window GC ratio, GC skew and N ratio. Writes
       ``<prefix>.GCratio``, ``.GCskew`` and ``.Nratio`` files with
       ``SeqID  Start  End  Value``.

Notes
-----

* **Fasta Subseq (Basic)** ignores ``#`` comments, reports malformed rows,
  missing scaffolds and out-of-range coordinates in the Log, and continues
  with the remaining rows.
* **Sequence Pattern Locate** reports 1-based inclusive coordinates and skips
  matches longer than *Max Sequence Pattern(kb)*.
* **SSRminer** reports each tandem repeat once, using the smallest period; the
  six output columns are ``SeqID  Start  End  Motif  Unit_Length
  Repeat_Count``.
* **Fasta Window Stat** uses 0-based, end-exclusive windows with step
  ``Window Size − Window Overlap``. GC ratio is ``(G+C)/(A+T+G+C)``, GC skew is
  ``(G−C)/(G+C)`` and N ratio is ``N / window length``; undefined ratios are
  written as ``0.0``. When the output is a directory, the prefix becomes
  ``<dir>/<input_stem>.Window.Stat``.
* **Merge and Split** treats a ``.fasta``/``.fa`` suffix on the split prefix as
  an extension and strips it.
