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

.. note::

   The remaining entries under **Others** (Gene Expression, HTS Data, MEME
   Suite Wrapper, Phylogenetics, Pipeline, Plugin, Web-Lab, Workflow Editor and
   the other table/text tools) are still placeholder pages. They will be
   documented here as they are implemented.
