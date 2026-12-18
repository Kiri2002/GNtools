Others
======

Tools that do not fit the sequence, annotation or BLAST groups live under
**Others**. This section currently contains:

.. list-table::
   :header-rows: 1
   :widths: 28 30 42

   * - Tool
     - Inputs
     - What it does
   * - **File Line Count**
     - Text file (plain or ``.gz``) or pasted text
     - Counts lines, optionally skipping empty lines and lines that start with
       an annotation flag (for example ``#``).
   * - **File MD5Sum**
     - List of file paths
     - Computes the MD5 checksum of every existing file and writes
       ``path<TAB>checksum`` rows.
   * - **Table Transposition**
     - Table file, input/output separators
     - Rotates a table so columns become rows. Blank lines and ``#`` comment
       lines are skipped; rows may have different lengths.
   * - **Batch String Replace**
     - Text file, ``pattern<TAB>replacement`` map
     - Applies ordered regular-expression replacements to every line, with an
       optional full-word match.

File Line Count
---------------

**Others → Table/Text File Manipulator → File Line Count**

* **File Input** takes a plain text file or a gzip-compressed file (``.gz``).
  **Paste Input** counts the lines of the text area instead.
* **Remove Empty Lines** skips blank lines and lines that contain only
  whitespace.
* **Anno Flag** skips every line that starts with the given text; leave it
  empty to keep all lines.
* The output file receives exactly ``Number of Line:<n>``. Leave the output
  empty to see the same line in the Result tab.

File MD5Sum
-----------

**Others → Table/Text File Manipulator → File MD5Sum**

* Add files with the ``...`` button (multi-select) or drop files onto the text
  area; each path goes on its own line. Plain paths can be pasted as well.
* The result is one ``path<TAB>checksum`` row per existing regular file.
  Missing paths and directories are skipped and listed in the Log.
* The checksum is the lowercase hex MD5 **without leading zero nibbles**, which
  is exactly what TBtools writes. ``md5sum`` pads to 32 characters, so a
  checksum starting with zero (for example ``862dda…`` for ``x3``) looks one
  character shorter here; this is intentional.

Table Transposition
--------------------

**Others → Table/Text File Manipulator → Table Transposition**

* **Input Separator** is a regular expression; the default ``\t`` matches a
  tab, and ``,`` works for CSV files.
* **Output Separator** uses the same convention: ``\t`` writes a real tab, and
  any other text is written literally.
* Blank lines and lines starting with ``#`` are dropped. Rows with fewer
  columns than the longest row are padded by omission, exactly like TBtools:
  the output row only contains the values that exist.
* Point the output at a directory to get
  ``<input_stem>.transposed.xls``; leave it empty to see the table in the
  Result tab.
* TBtools trims the last character of each output row after appending the
  separator. With a single-character separator that simply removes the
  separator, but a multi-character separator loses its final character — this
  quirk is reproduced for byte compatibility.

Batch String Replace
--------------------

**Others → Table/Text File Manipulator → Batch String Replace**

* The **replacement map** is a text file with one
  ``pattern<TAB>replacement`` pair per line. Patterns are **regular
  expressions** (TBtools does not escape them); blank lines are ignored.
* **Full Word Match** (default on) wraps every pattern in ``\b`` … ``\b`` so it
  only matches whole words. Turn it off to replace substrings.
* Rules are applied in file order to every line, each rule seeing the output of
  the previous one. Java-style group references such as ``$1`` work in the
  replacement.
* The output is every input line with a trailing newline. Point the output at a
  file to save it, or leave it empty to see the text in the Result tab.
* Map lines without a tab-separated replacement and invalid regular
  expressions are skipped with a Log message (TBtools would stop with an
  error).

.. note::

   The remaining entries under **Others** (Gene Expression, HTS Data, MEME
   Suite Wrapper, Phylogenetics, Pipeline, Plugin, Web-Lab, Workflow Editor and
   the other table/text tools) are still placeholder pages. They will be
   documented here as they are implemented.
