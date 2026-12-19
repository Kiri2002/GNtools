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
   * - **Invalid Char Clean**
     - Text file
     - Replaces every character that is not a tab or printable ASCII with an
       underscore and drops blank lines.
   * - **Table Column Unique**
     - Table file or pasted text
     - Counts the unique values of one column, optionally with a header row,
       frequency sorting and a Frequency column.
   * - **Table Append**
     - Two table files, one key column each
     - Appends the matching rows of the second table to every row of the first
       table; duplicate keys are joined with ``;``.
   * - **Pretty Table**
     - Table file or pasted text
     - Rewrites a table with a fixed output separator, an optional column-count
       limit and a *separate from last* mode.
   * - **Text Block Extract**
     - Text file, block-flag regex, condition IDs
     - Splits a file into blocks at lines matching the block flag and keeps or
       drops blocks by their text.
   * - **Table Cast**
     - Three-column table (row, column, value)
     - Casts the long table into a wide matrix, filling missing cells with a
       configurable value (default ``NA``).
   * - **Table Collapse**
     - Table file, key column
     - Collapses rows sharing a key into one row, joining each column's values
       with ``;`` and optionally removing empty or duplicate values.
   * - **Big Text View**
     - Text file (plain or ``.gz``)
     - Shows the start of a large text file with a character cap.
   * - **Big Text Preview**
     - Text file (plain or ``.gz``)
     - Pages through a large text file with adjustable rows and characters per
       page.
   * - **Big Table Preview**
     - Table file (plain or ``.gz``)
     - Pages through a large table with aligned columns.
   * - **Genbank Info. Extract**
     - GenBank flat file (plain or ``.gz``)
     - Writes one row per record with locus, definition, accession, version,
       source and FEATURES/source metadata.
   * - **Tissue Specificity Index (TAU) Calc**
     - Expression matrix
     - Computes the TAU index per row and names the sample with the highest
       expression.
   * - **Expression Plot**
     - Expression matrix, optional gene list
     - Line plot with one line per gene across the samples.
   * - **Expression Calculate (RPKM/FPKM/TPM)**
     - Counts table, gene length table, mode
     - Normalises counts to RPKM/FPKM or TPM.
   * - **Simple Tree View**
     - Newick tree file
     - Rectangular cladogram or phylogram with leaf names.
   * - **Newick SubTree**
     - Newick tree, taxon list
     - Prunes a tree down to the listed taxa and collapses single-child nodes.
   * - **Simple q-PCR Summary**
     - q-PCR table (sample, control Ct, gene Ct)
     - 2^-ddCt mean and standard deviation per sample.
   * - **Unrooted Tree Viz**
     - Newick tree file
     - Radial equal-angle tree drawing with rotated leaf names.
   * - **Expression Correlation Calc**
     - Expression matrix
     - Pearson correlation matrix of the sample columns.
   * - **Simple MSA Viewer**
     - Aligned FASTA file
     - Coloured, block-wrapped alignment figure.
   * - **Protein Pairwise Similarity Matrix**
     - Protein FASTA file
     - Global alignment of every pair, similarity percentages matrix.
   * - **Needleman Wunsch (Global Alignment)**
     - Two sequences (files or pasted), gap settings
     - EMBOSS-style or FASTA global alignment.
   * - **Multiple Alignment Trimming**
     - Aligned FASTA file, minimum non-gap fraction
     - Trimmed alignment with low-coverage columns removed.
   * - **Protein Parameter Calc**
     - Protein FASTA or pasted sequences
     - Length, MW, pI, instability, aliphatic index, GRAVY, aromaticity table.
   * - **Admixture Qmatrix Viz**
     - ADMIXTURE .Q matrix, optional IDs and groups
     - Stacked ancestry bar chart.
   * - **SRA XML to Table**
     - NCBI SRA ExperimentPackage XML
     - Run-level table with download links plus a study summary.
   * - **SRA Run to Info. Tab**
     - List of SRA accessions
     - Combined run table fetched from NCBI E-utilities.
   * - **Differential Expression Analysis Prepare**
     - Expression matrix with sample header
     - sample.info / comp.info metadata files for DE analysis.
   * - **SRR Number to ENA Info.**
     - List of SRA accessions
     - ENA read_run metadata table.
   * - **Table Column Collapse**
     - Value matrix, sample-to-group map
     - Aggregates the columns of each group with Mean, Sum, Max, Min, Var or
       Std.
   * - **Trans Value Sum**
     - Transcript matrix, transcript-to-gene map
     - Sums transcript values into gene-level values.
   * - **Table Column(Simple) Manipulate**
     - Table file, column names
     - Keeps only the listed columns, in the order given.
   * - **Table Row Manipulate**
     - Table file, value list, column name
     - Extracts or filters rows by whole value, substring, regex or numeric
       comparison, optionally sorted by the value list.
   * - **Table Column(Batch) Manipulate**
     - Table file, pattern list
     - Selects many columns at once by regular expressions on the header row.
   * - **Table Merge**
     - Two or more tables with a shared key column
     - Joins the tables on the key, filling missing files with NA and
       optionally collapsing duplicate keys first.
   * - **Zip Utils**
     - Directory to pack or zip archive to unpack
     - Packs a directory into a zip archive, or unpacks an archive into a
       directory.
   * - **Zip Utils (split volumes)**
     - Directory or first volume (``.001``)
     - Packs a directory into fixed-size split zip volumes, or joins and unpacks
       them.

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

Invalid Char Clean
------------------

**Others → Table/Text File Manipulator → Invalid Char Clean**

* Allowed characters are the tab (``\t``) and printable ASCII
  (``0x20``–``0x7E``). Every other character — control characters, accented
  letters, CJK text, emoji — is replaced by ``_``. Non-BMP characters count as
  two UTF-16 code units in TBtools and therefore become ``__``, which is
  reproduced here.
* Lines that are empty or contain only whitespace are removed entirely.
* The Log reports the first invalid character of each affected line and echoes
  the line, mirroring TBtools' console output.
* CRLF and lone-CR line endings are normalised to ``\n``; the output file uses
  ``\n``.

Table Column Unique
-------------------

**Others → Table/Text File Manipulator → Table Column Unique**

* **Column Index** is 0-based. **Separator** is a regular expression (default
  ``\t``); **Comment Flag** (default ``#``) marks header/annotation lines.
* **Contain Header** treats the first non-comment, non-blank line as a header:
  its selected column becomes the first output row, followed by ``Count`` when
  *Show Frequency* is on. That header line is not counted.
* **Sort by Frequency** sorts values by descending count; ties keep the order in
  which the values first appeared. With sorting off, values keep first-seen
  order.
* **Show Frequency** appends ``<TAB>count`` to every row.
* TBtools counts comment lines after the header and crashes on blank lines
  (empty split → index out of range). GNtools skips lines that are too short
  with a Log message, so blank lines and ragged tables are safe.

Table Append
------------

**Others → Table/Text File Manipulator → Table Append**

* Both tables are tab-separated. **KeyCol Index** is 0-based for each table.
* The second table is indexed by its key column; its value is all remaining
  columns joined by tabs. When a key occurs several times, the values are
  joined with ``;`` in input order.
* Every row of the first table gets ``<TAB><value>`` appended; rows whose key is
  absent get a trailing tab and an empty value.
* Short rows are reported as warnings and skipped when the key column is
  missing; rows with a valid key but fewer other columns are kept.
* TBtools removes the **first table's** key index from the second table's value
  (a bug — it should use the second table's index). This quirk is reproduced so
  output stays byte-identical; when both indexes are equal it has no effect.

Pretty Table
------------

**Others → Table/Text File Manipulator → Pretty Table**

* **Input Sep** is a regular expression used to split each line; the default
  ``\s+`` collapses arbitrary whitespace, and ``\t`` splits on tabs.
* **Output Sep** understands the escapes ``\t``, ``\n`` and ``\r``; the
  default writes tabs.
* **Limit Split Column Num** (0 = no limit) caps the number of output columns.
  With a limit and *Seperate from Last* off, the last column absorbs the rest of
  the line (Java's `split(sep, limit)` semantics).
* *Seperate from Last* merges the leading cells (without a separator, as
  TBtools does) into the first column and keeps the final cells separate.
  TBtools itself throws an `ArrayIndexOutOfBoundsException` for every row that
  has at least ``limit`` columns, so GNtools implements the intended behaviour
  instead.
* Short rows keep their available columns; with a limit, missing columns are
  written as empty fields.

Text Block Extract
------------------

**Others → Table/Text File Manipulator → Text Block Extract**

* **Block Flag** is a regular expression: a line matching it starts a new block
  (for FASTA, ``>``). **Keep Header** writes the lines before the first block
  flag unchanged.
* **Condition IDs** are matched against the **whole block text**, which always
  ends with a newline. With *Contain*, a block is kept when any ID is a
  substring; with *Match*, the whole block must equal an ID — TBtools' match
  mode can practically never succeed because of the trailing newline, and that
  behaviour is reproduced.
* *Case Sensitive* (default) compares literally; turning it off compiles each ID
  as a case-insensitive regular expression.
* **Extract** keeps matching blocks, **Filter** keeps the others.
* A block includes its flag line and all following lines up to the next flag.

Table Cast
----------

**Others → Table/Text File Manipulator → Table Cast**

* Input rows are ``row<TAB>column<TAB>value``; the header of the output matrix
  starts with an empty cell and then lists columns in first-seen order.
* Rows keep first-seen order; a repeated row/column pair joins its values with
  ``;`` in input order.
* Missing cells use the **Missing Value** (default ``NA``).
* Lines with fewer than three columns are skipped with a Log message (TBtools
  stops with an exception).

Table Collapse
--------------

**Others → Table/Text File Manipulator → Table Collapse**

* Rows are split on **Separator** (a regular expression, default ``\t``) and
  grouped by **Key Column Index** (0-based).
* For each duplicate key, every non-key column gets the new value appended
  after a ``;``; missing columns use **Missing Value** (default ``NA``).
* **Remove Empty** drops empty values before joining; **Remove Duplicate**
  drops repeated values (case-sensitive, first occurrence kept in order).
* **Only Retain First** keeps the first row of each key and ignores the rest.
* **Contain Header** writes the first non-comment line unchanged and treats it
  as the header; lines starting with **Comment Flag** are skipped in the header
  search but *are* collapsed as data afterwards (TBtools behaves the same way).
* Each cell is split on ``;`` before de-duplication, so values that themselves
  contain ``;`` are treated as lists — a TBtools quirk that is reproduced.

Big File Previewer
------------------

**Others → Big File Previewer** provides three read-only viewers for large
files. All of them accept plain text or gzip-compressed files and show the
content in the Result tab.

* **Big Text View** — shows the first *Max Characters* of a file (default
  2,000,000) and notes when the preview was truncated.
* **Big Text Preview** — pages through the file with *Rows per Page* and
  *Max Chars per Page*; **Previous** and **Next** move between pages, and the
  Log reports whether more content follows.
* **Big Table Preview** — pages through a table using *Column Separator*
  (default tab), *Skip Lines Start With* (default ``#``) and *Rows per Page*;
  columns are padded so the table stays readable. The header row is repeated on
  every page, and at most 40 columns are shown.

Genbank Info. Extract
----------------------

**Others → Table/Text File Manipulator → Genbank Info. Extract**

* Reads a GenBank/GenPept flat file (plain or ``.gz``) and writes one row per
  record with the 18 columns listed in the tool table: locus, definition,
  accession, version, keyword, source, source organism and the FEATURES/source
  qualifiers (organism, mol_type, strain, isolate, isolation_source, db_xref,
  lab_host, country, collection_date, collected_by, identified_by).
* Missing values are empty fields, and every data row ends with a tab (as in
  TBtools).
* The tool reproduces TBtools' multi-line handling, including its quirk of
  embedding the raw ``[line, line, …]`` list text for multi-line
  DEFINITION/ACCESSION/VERSION/KEYWORDS values. This keeps output
  byte-identical; it is not a general-purpose GenBank parser.

Tissue Specificity Index (TAU) Calc
-----------------------------------

**Others → Gene Expression → Tissue Specificity Index (TAU) Calc**

* Input is a tab-separated expression matrix: first row is the header
  (first column is the ID column name) and the first column of each data row is
  the gene/feature ID.
* For every row the tool computes
  ``TAU = sum(1 - x_i / max(x)) / (n - 1)`` over the sample columns, where
  ``n`` is the number of samples. All-zero rows get ``0.0``.
* The output keeps the input row and prepends two columns:
  ``Preferred Sample`` (the first sample holding the maximum value) and
  ``TAU Index`` (Java ``Double.toString`` formatting).
* Non-numeric values produce an ``NA  NA`` prefix instead of the
  ``ArrayIndexOutOfBoundsException`` TBtools throws; negative values keep
  TBtools' behaviour (the TAU index is ``NaN``).

Expression Plot
---------------

**Others → Gene Expression → Expression Plot**

* Reads the usual expression matrix (header row of sample names, gene names in
  the first column) and draws one line per gene across the samples, with
  markers, rotated sample names and a legend.
* **Gene IDs** (one per line) restricts the plot; names missing from the matrix
  are reported in the Log. **Max Genes** caps the number of lines (0 shows every
  selected gene). Default output is ``ExpressionPlot.png`` next to the matrix.
* The matplotlib PNG replaces TBtools' interactive per-gene Expression Shower
  windows, which opened one window per gene (documented deviation).

Simple Tree View
----------------

**Others → Phylogenetics → Simple Tree View**

* Reads a Newick file (Biopython's parser) and draws a rectangular tree with
  black branches and leaf names on the right.
* **Use Branch Lengths** draws a phylogram from the branch lengths (falling back
  to a cladogram when the tree has none); unchecking it forces equal-length
  branches. **Ladderize** orders clades by size, and **Show Leaf Names** can be
  turned off for unlabelled figures.
* The tree is saved as a PNG (``SimpleTree.png`` by default) with a branch
  length axis; this replaces TBtools' interactive Simple Tree View window with a
  static figure.

Unrooted Tree Viz
-----------------

**Others → Phylogenetics → Unrooted Tree Viz**

* Reads a Newick file and draws it radially: leaves are spread evenly around
  the circle, internal nodes take the mean angle of their children, and branch
  lengths (or equal unit branches, when **Use Branch Lengths** is off) set the
  radius.
* **Ladderize** orders clades by size; **Show Leaf Names** can be disabled.
  Labels sit just outside the tips, left-aligned on the right half and
  right-aligned on the left half.
* The figure is saved as a PNG (``UnrootedTree.png`` by default) with an equal
  aspect ratio and no axes.

Simple MSA Viewer
-----------------

**Others → Phylogenetics → Simple MSA Viewer**

* Reads an aligned FASTA (all sequences must have the same length) and renders
  the alignment as text blocks wrapped every **Chars per Line** characters.
* Nucleotide vs protein input is detected automatically. Nucleotides use
  TBtools' palette (A green, C blue, G orange, T/U red); proteins use the
  repeating four-colour palette from TBtools. **Colour Letters** and
  **Fill Blocks** control letter colour and background boxes, and
  **Show Seq. Names** toggles the left-hand sequence IDs.
* Each block starts with its 1-based alignment position, so long alignments
  remain readable. The result is a PNG (``MSAView.png`` by default); TBtools'
  version is an interactive JIGplot window.

Protein Pairwise Similarity Matrix
----------------------------------

**Others → Phylogenetics → Protein Pairwise Similarity Matrix**

* Reads a protein FASTA and globally aligns every ordered pair with the
  BLOSUM62 matrix bundled with TBtools, gap open 10, gap extension 0.5 and free
  end gaps (TBtools' default settings).
* Similarity counts identical residues plus substitutions whose BLOSUM62 score
  is positive, divided by the alignment length and written as a percentage with
  two decimals; the matrix has sequence IDs as both header and row names.
* This is a direct port of TBtools' ``NeedleManWunschAlign`` /
  ``CalculateSimilarity``; the matrix (including its asymmetric values for
  swapped pairs) is byte-identical to TBtools.

Needleman Wunsch (Global Alignment)
-----------------------------------

**Others → Phylogenetics → Needleman Wunsch (Global Alignment)**

* Aligns two sequences globally with the same affine-gap engine as TBtools:
  BLOSUM62 for **Protein** and DNAFULL for **DNA**, with configurable **Gap
  Open**, **Gap Extend**, **End Gap Open** and **End Gap Extend**. As in
  TBtools, end-gap values are only applied when **Weight End Gaps** is checked.
* Each sequence can come from a file or be pasted directly; headers provide the
  IDs (otherwise the file stem is used).
* **Output** selects EMBOSS-style blocks (score, align length, identity,
  similarity and gap statistics followed by 50-column blocks with positions) or
  plain FASTA. Both formats, including the position and percentage formatting,
  are byte-identical to TBtools' ``NeedleManWunschAlign``.

SRR Number to ENA Info.
-----------------------

**Others → HTS Data → SRR Number to ENA Info.**

* For each SRA accession, queries the ENA ``read_run`` filereport API with the
  study/sample/experiment/taxonomy/instrument/library and fastq/submitted/sra
  FTP/Aspera fields, and writes the first returned data row.
* Output starts with TBtools' header, including its literal double spaces
  before ``sra_aspera``/``fastq_aspera``, followed by one row per accession
  (empty on failed lookups). A configurable delay between requests defaults to
  0.3 s. The file matches TBtools' ``GetENALinksOfSRR`` output; default name
  ``EnaInfo.tab``.

Differential Expression Analysis Prepare
----------------------------------------

**Others → HTS Data → Differential Expression Analysis Prepare**

* Load the sample names from the header of an expression matrix (the first
  column holds row names; tab or comma separated). Select samples with
  Ctrl+click, type a group name and press **Add**; repeat for each group.
* Select exactly two groups and press **Compare Selected Groups** to record a
  comparison (the first selected group comes first). **Remove** deletes
  selected comparisons. **Export Files** writes ``sample.info``
  (``sample<TAB>flag<TAB>group``) and ``comp.info`` (``first<TAB>second``) into
  the chosen directory, creating it when needed. The Result tab previews both
  files.

SRA Run to Info. Tab
--------------------

**Others → HTS Data → SRA Run to Info. Tab**

* Accepts a list of SRA accessions (one per line, or comma/space separated,
  from a file or pasted) and fetches them in batches of 10 through NCBI
  ``efetch(db=sra)``. Each batch is expanded with the SRA XML parser and the
  rows are merged under a single header.
* A configurable **Delay Between Batches** keeps requests polite (default 1 s;
  TBtools waits 3 s). Failed batches are reported in the log instead of
  aborting the run. Output defaults to ``SraRunInfo.tab`` with the same
  columns as the SRA XML table, and matches TBtools' ``SRANum2Info`` output.

SRA XML to Table
----------------

**Others → HTS Data → SRA XML to Table**

* Parses an NCBI SRA ``ExperimentPackage`` XML and writes one row per
  experiment with 20 columns: run numbers (comma joined), experiment and
  sample identifiers, title, study, publication date, library metadata,
  platform, scientific name, NCBI/DDBJ FTP links, the HTTPS URL, Aspera link
  and sample attributes (``[tag]:value``, values truncated at 100 characters).
* A side file ``<output>.StudyInfo.tab.xls`` lists each study once with its ID,
  title and abstract. Fields match TBtools' ``ParseSRAXml2Table`` byte for
  byte (including the literal ``null`` for a missing sample alias and the
  missing trailing attribute column when a sample has no attributes);
  concatenated multi-root files are handled correctly (TBtools fails on those
  when XML declarations separate the documents).

Admixture Qmatrix Viz
---------------------

**Others → HTS Data → Admixture Qmatrix Viz**

* Reads an ADMIXTURE ``.Q`` matrix (rows are samples, columns are K ancestry
  components) and draws one stacked bar per sample with a colour legend.
* Optional **Sample IDs** name the rows in matrix order, and an optional
  **Groups** map (``sample<TAB>group``) groups the bars with brackets and group
  names above the chart. **Sort** offers ``Qratio`` (dominant-component
  clusters, then descending component value), ``Lexical`` (sample name) and
  ``None``. PNG output defaults to ``AdmixtureQmatrix.png``.

Protein Parameter Calc
----------------------

**Others → Phylogenetics → Protein Parameter Calc**

* Analyses each protein FASTA record and writes one tab-separated row with
  **Protein**, **Length**, **MolecularWeight**, **TheoreticalPI**,
  **InstabilityIndex**, **AliphaticIndex**, **GRAVY** and **Aromaticity**.
  Sequences can come from a file or the paste area; non-letter characters are
  ignored before analysis.
* Values come from Biopython's ``ProteinAnalysis`` (molecular weight, pI,
  instability index, GRAVY, aromaticity) plus the standard aliphatic index
  formula ``A% + 2.9·V% + 3.9·(I% + L%)``. Output defaults to
  ``ProteinParameters.tab``.

Multiple Alignment Trimming
---------------------------

**Others → Phylogenetics → Multiple Alignment Trimming**

* Removes alignment columns whose fraction of non-gap residues (anything except
  ``-``) is below **Minimum Non-Gap Fraction** (default 0.95). All records must
  share the same aligned length; the error reports the distinct lengths.
* Duplicate FASTA IDs are renamed with a trailing counter, and trimmed
  sequences are written with 60-column wrapping. The result is byte-identical
  to TBtools' ``trimMSA`` (including its float comparison), with default output
  ``<input>_trimmed.fasta``.

Expression Correlation Calc
---------------------------

**Others → HTS Data → Expression Correlation Calc**

* Reads an expression matrix (header row of sample names, row names in the
  first column) and correlates every pair of sample columns. Pearson's
  coefficient uses the sample covariance and sample standard deviation
  (``n−1``), matching TBtools' ``DistanceAdvanced`` helpers.
* The output is a square matrix with samples as both the header and the row
  names. Values use TBtools' ``DecimalFormat(".####")`` style: four decimals,
  no leading zero (``.9192``, ``-.6257``) and a trailing ``.0`` when the value
  is an integer (``1.0``).
* Default output is ``CorrelationMatrix.tab`` next to the matrix; results are
  byte-identical to TBtools' ``ExpressionCorr``.

Simple q-PCR Summary
--------------------

**Others → Web-Lab → Simple q-PCR Summary**

* Input rows are ``sample<TAB>control Ct<TAB>gene Ct``; rows are grouped by the
  first column and rows whose Ct columns are not numeric (or that are too
  short) are skipped and logged.
* For each group the mean control Ct is subtracted from every gene Ct to give
  the delta Ct. The first group is the reference: delta-delta Ct = group delta
  Ct - reference delta Ct, and every replicate's ``2^-ddCt`` is computed.
* The output has the header ``Sample Mean Stdev`` and one row per sample
  (first-seen order), with sample standard deviation. Summation follows Java's
  left-to-right order and ``Math.pow``, so results are byte-identical to
  TBtools' ``SimpleQPCRProcessser``.

Newick SubTree
--------------

**Others → Phylogenetics → Newick SubTree**

* Reads a Newick tree and a taxon list (one name per line). In exact mode a
  leaf is kept only when its name equals a listed name; with **Taxon Contain
  Mode** a leaf is kept when its name contains any listed name.
* Unmatched leaves are removed, empty internal branches are dropped, and
  single-child nodes are collapsed with their branch lengths summed (so the
  sub-tree keeps the original root-to-tip distances).
* The result is written as standard Newick (``SubTree.nwk`` by default) and
  shown in the Result tab; an empty taxon list or a list that matches nothing
  produces a clear error.

Expression Calculate (RPKM/FPKM/TPM)
------------------------------------

**Others → Gene Expression → Expression Calculate (RPKM/FPKM/TPM)**

* **Counts table**: header row with sample names, one row per gene
  (``GeneID<TAB>count1<TAB>count2...``). **Gene length table**:
  ``GeneID<TAB>length`` (a header row is skipped because its second column is
  not numeric).
* **RPKM / FPKM** divides each count by the sample's library size in millions
  and by the gene length in kb. **TPM** first divides counts by length, then by
  the per-sample sum of those length-normalised values times one million.
* Rows whose gene is missing from the length table are logged and skipped.
  Output keeps the input header and uses Java ``Double.toString`` formatting, so
  results are byte-identical to TBtools' ``RPKMcalculator`` and
  ``TPMcalculator``.

Table Column Collapse
---------------------

**Others → Table/Text File Manipulator → Table Column Collapse**

* Input is a value matrix with a header row and row names in the first column.
* The **sample-to-group map** contains ``sample<TAB>group`` lines; groups keep
  first-seen order.
* **Collapse Type** offers Mean, Sum, Max, Min, Var and Std. Variance is the
  sample variance (``n−1``), and Std is its square root; NaN values are skipped
  where TBtools skips them.
* Sample order inside a group follows ``java.util.HashSet`` iteration order
  (emulated in ``java_collections.py``), so floating-point sums and the
  formatting of every value match TBtools exactly.
* The output header is ``<TAB>group1<TAB>group2…`` and each data row keeps the
  row name in the first column.

Trans Value Sum
---------------

**Others → Table/Text File Manipulator → Trans Value Sum**

* Input is a transcript-level expression matrix (first row header, first column
  transcript ID) and a `transcript<TAB>gene` map.
* Every gene row lists the sum of its transcripts' values for each sample;
  transcript iteration follows ``java.util.HashSet`` order (emulated), so the
  floating-point sums and ``Double.toString`` output match TBtools exactly.
* Transcripts present in the map but missing from the matrix contribute zero;
  the first such transcript is reported in the Log (TBtools' warning quirk).
* Rows with fewer columns than the header raise a clear error instead of an
  ``ArrayIndexOutOfBoundsException``.

Table Column(Simple) Manipulate
-------------------------------

**Others → Table/Text File Manipulator → Table Column(Simple) Manipulate**

* **Column Separator** can be Tab, Comma or Space (whitespace runs).
* With **Contain Header** on (default), the listed names are matched against the
  header row; with it off, use ``Column 1``, ``Column 2``, … (0-based indexes).
* The output contains exactly the listed columns in the listed order, with tab
  separators. Blank lines and comment lines are skipped; gzip input is
  supported.
* Missing header names raise a clear error (TBtools throws a
  NullPointerException); short data rows are skipped with a Log message.

Table Row Manipulate
---------------------

**Others → Table/Text File Manipulator → Table Row Manipulate**

* **Selected Column** is a header name (or ``Column N`` when **Contain Header**
  is off) and **Column Separator** is Tab, Comma or Space.
* **Condition** is Match (whole value), Contain (substring), Equal, Bigger or
  Smaller. Match and Contain work with **Case Sensitive** and **Regex**;
  numeric conditions compare only the first list value, reproducing TBtools.
* **Mode** is Extract (keep hits) or Filter (keep non-hits). Extract with
  **Sort by ID List** writes rows grouped and ordered by the list; without it
  rows keep their original order.
* The header row is copied to the output; blank and comment lines are skipped,
  and short lines are skipped with a Log message instead of aborting.

Table Column(Batch) Manipulate
------------------------------

**Others → Table/Text File Manipulator → Table Column(Batch) Manipulate**

* Lists one regular expression per line; each column is owned by the first
  pattern that matches its header name (Match = whole header, Contain =
  substring).
* **Sort by Input List** emits the columns grouped by pattern order; with it
  off, columns keep their header order.
* Case sensitivity and Tab/Comma/Space separators are configurable. A pattern
  list that matches nothing raises a clear error (TBtools crashes).

Table Merge
-----------

**Others → Table/Text File Manipulator → Table Merge**

* Add two or more tables with the **Add Files** button (or drop files on the
  list). All tables share the **Key Column** (0-based), **Separator** and
  **Files Have Header** setting, which is a simplified version of TBtools'
  per-file settings.
* Rows are joined on the key value in first-seen order. A file that lacks a key
  contributes NA cells, and **Append Only** keeps only keys present in the
  first table.
* **Remove Key Columns** drops each file's key column from the output and
  **Append Merged Key** prepends a ``MergedKey`` column. **Add File Name Row**
  writes a first row naming each source's value columns
  (``<file>.V0``, ``<file>.V1``, …).
* **Auto-Collapse Duplicate Keys** runs the Table Collapse logic on files with
  repeated keys before merging (``;``-joined values). With it off, such files
  raise a clear error.
* The implementation reproduces TBtools' padding and NA quirks; verified
  byte-identical on 5 merge scenarios.

Zip Utils
---------

**Others → Table/Text File Manipulator → Zip Utils**

* **Pack** compresses a directory recursively. The archive path defaults to
  ``<directory>.zip`` and entries are stored relative to the directory's parent,
  so unpacking recreates the directory itself.
* **Unpack** extracts an archive into a directory (default: the archive's
  parent). The tool refuses archive members whose paths would escape the
  destination.
* Both actions run in the background and report the number of files handled in
  the Log and Result tabs.

Zip Utils (split volumes)
-------------------------

**Others → Table/Text File Manipulator → Zip Utils (split volumes)**

* **Pack and split** compresses a directory and writes the archive as volumes
  ``<base>.zip.001``, ``<base>.zip.002``, … of the chosen size in MB (minimum
  1 MB). The base name defaults to ``<directory>.zip``.
* **Join and unpack** starts from the first volume (``.001``), collects the
  consecutive numbered volumes, concatenates them in memory and extracts the
  zip with the same path-traversal protection as **Zip Utils**.
* The volume naming is this implementation's own (TBtools uses zip4j volume
  names); volumes produced here can be restored by this tool, and the split
  parts are ordinary byte chunks of a standard zip archive.

Genome Assembly Sequencing Data Size Recommend
----------------------------------------------

**Others → HTS Data → Genome Assembly Sequencing Data Size Recommend**

* Enter the 1n genome size (Gb), whether the genome is polyploid, the
  heterozygosity rate and the assembly objective (Mininum, Draft,
  Haplotyped_Resolved, Haplotyped_T2T). The tool prints the recommended HiFi
  and HiC depth ranges and the corresponding data sizes; T2T also adds an
  UltraLong depth and data-size recommendation.
* Polyploidy doubles the HiFi depth for the Minimum and Draft objectives, as
  in TBtools. The report text and all numbers are **byte-identical** to
  TBtools' ``AssemblyGenomeDataSizeRecommand`` (96/96 parameter combinations
  verified, including Java ``Double.toString`` formatting).

e-GelImage
----------

**Others → Web-Lab → e-GelImage**

* Enter one lane per line as comma-separated fragment sizes (bp), with an
  optional list of lane labels (defaults to ``Lane_1``, ``Lane_2``, …). **Size
  Limit** accepts ``Auto`` (the smallest fragment) or an explicit value that
  controls the lower end of the gel.
* Bands are placed with TBtools' ``-450*log10(size)+1900`` mapping, clamped at
  the gel bottom, and drawn as bright ellipses on a dark gel with a small
  size-dependent brightness variation. **Show Fragment Sizes** adds labels,
  spread vertically when bands are close. Output defaults to
  ``eGelImage.png``.

Fetch a TimeTree
----------------

**Others → Phylogenetics → Fetch a TimeTree**

* Enter one scientific name per line (``Genus species`` or
  ``Genus x species``) or load a list file; duplicates are removed. Names are
  submitted to timetree.org's prune-tree service over HTTPS and the resulting
  tree is downloaded as Newick.
* The Result tab shows the Newick text and any unresolved/substituted-name
  warnings; the optional output field saves a ``.nwk`` file and the optional
  image field draws a branch-length preview. Requires an internet connection.
  TimeTree may return subspecies-level taxa for a species query, as on the
  website itself.

SAM/BAM/CRAM BIN Cov
--------------------

**Others → HTS Data → SAM/BAM/CRAM BIN Cov**

* Reads alignments through ``samtools view`` (SAM, BAM or CRAM), skips unmapped
  records and computes each alignment end from the CIGAR (``M/D/N/=/X``).
* **BIN Size** defaults to 100000. **Overlap** increments every bin the
  alignment touches, **StartPos** only the first-base bin and **EndPos** only
  the last-base bin. Output columns are chromosome, 0-based bin start, bin end
  and count, with chromosomes sorted naturally (chr1, chr2, chr10) like
  TBtools' ``SamBamBINCov``.

VCF BIN Cov
-----------

**Others → HTS Data → VCF BIN Cov**

* Counts variants per bin from a plain or gzipped VCF. The variant start is
  ``POS`` and the end comes from ``INFO/END`` when present, otherwise from the
  ``REF`` length. **Overlap**, **StartPos** and **EndPos** behave as in the
  mapping-file tool; output columns and natural chromosome sorting match
  TBtools' ``VCFBINCount``.

BAM SubSet
----------

**Others → HTS Data → BAM SubSet**

* Give a BAM file and a BED file (chromosome, 0-based start, end). Reads
  overlapping any interval are extracted with ``samtools view -L``, sorted with
  ``samtools sort`` and indexed with ``samtools index``; the temporary unsorted
  BAM is removed. Output defaults to ``<input>.subset.bam`` plus ``.bai``.
  This is a samtools-based replacement for TBtools' htsjdk ``BAMSubSet``.

BAM File View
-------------

**Others → HTS Data → BAM File View**

* Shows the SAM header and the first **Max Records** alignments of a BAM file
  through ``samtools view`` in the Result tab (200k-character preview cap).
  TBtools' menu leaf only opened a separate viewer program; this is a new GTK
  text view built on samtools.

BAM to Wlg
----------

**Others → HTS Data → BAM to Wlg**

* Computes per-base coverage with ``samtools depth -a`` and writes a fixed-step
  WIG track (one ``fixedStep`` block per chromosome, start 1, step 1), including
  zero-coverage positions. Output defaults to ``<input>.wig``. Needs an indexed
  BAM for the depth scan.

MUSCLE Wrapper / MUSCLE Wrapper Version.5
-----------------------------------------

**Others → Phylogenetics → MUSCLE Wrapper** and **MUSCLE Wrapper Version.5**

* **MUSCLE Wrapper** runs MUSCLE v3 as
  ``muscle -in INPUT -out OUTPUT -maxiters N [-maxhours H] [format]`` with
  Fasta/CLW/CLWStrict/Html output, reproducing TBtools' ``QuickRunMUSCLE``.
* **MUSCLE Wrapper Version.5** runs the v5 binary as
  ``muscle5 -align|-super5 INPUT -output OUTPUT -consiters N -refineiters N
  [-threads N]``. TBtools expects the binary to be named ``muscle5``; enter
  ``muscle`` in the Executable field if your installation uses that name.
* Both accept a command name or full executable path; the tool reports a
  missing executable instead of silently doing nothing.

trimAL Wrapper
--------------

**Others → Phylogenetics → trimAL Wrapper**

* Runs ``trimal -in INPUT -out OUTPUT <format> <mode> [-keepheader]`` with the
  TBtools format/mode sets (FASTA/CLUSTAL/NBRF/NEXUS/MEGA/PHYLIP3_2/PHYLIP
  and ML_AUTOMATED1/GAPPYOUT/STRICT/NJ_STRICTPLUS). Input must already be
  aligned FASTA; TBtools' conversion from other formats is not part of this
  wrapper. Requires the external ``trimal`` executable.

IQ-Tree Wrapper
----------------

**Others → Phylogenetics → IQ-Tree Wrapper**

* Runs ``iqtree -s INPUT -pre PREFIX [-bb N -bnni | -b N] -m MODEL [-redo]
  -nt THREADS|AUTO``, with Auto mapped to MFP, optional ``+R`` and ``+ASC``
  suffixes and a prefix output field. The resulting ``PREFIX.treefile`` is
  reported. Requires the external ``iqtree`` executable.

BAM State Assessor
-------------------

**Others → HTS Data → BAM State Assessor**

* Give a GFF/GTF with ``gene`` features and one BAM or a folder of ``*.bam``.
  Genome coverage and mean depth come from ``samtools depth -a``; a gene is
  **expressed** when its mean depth reaches **Depth threshold** and its breadth
  reaches **Coverage threshold (%)**.
* The report contains the three TBtools-style lines per BAM (coverage ratio,
  depth, total/expressed gene counts) and the Result tab shows them. Java-style
  double formatting is reused for the numbers.

Merge BAM by Region Coverage
----------------------------

**Others → HTS Data → Merge BAM by Region Coverage**

* Builds regions from gene/mRNA/transcript features (overlaps merged, gaps and
  chromosome tails chunked by **Interval**) and counts, per region and BAM, the
  overlapping reads and covered bases. **BY_READS** keeps the BAM with the most
  reads, **PARETO_SELECT_ONE** the best non-dominated (covered bases, reads)
  BAM, and **MERGE_TWO_PER_CRITERION** can keep a reads-best and a
  coverage-best BAM together.
* Adjacent regions with the same chosen BAM set are merged. Reads are
  deduplicated by name/chromosome/position, records with an ``N`` intron above
  **Max Intron** are skipped, and the result is written as ``region.txt``,
  ``merged_region.txt``, ``merged.bam`` and sorted/indexed
  ``merged_sorted.bam``. BAMs must be coordinate-sorted/indexed; samtools is
  required. This is a samtools-based port of TBtools'
  ``BAMMergeByRegionCoverage`` (threads option accepted but work is
  sequential).

Remaining placeholder pages
---------------------------

The following remaining **Others** leaves are intentionally placeholders. They
depend on external binaries that are not bundled with GNtools, on TBtools' own
plugin/AI services, or on large bundled data that could not be verified in this
port:

* **Phylogenetics** — **One Step Build a ML Tree**, **J-Gblocks** and
  **One Step GBK to Tree for Organelle Genome** still need dedicated pipelines
  or an internal Gblocks port. The **Blast Zone** tree pipeline already drives
  seqkit → MAFFT → ModelTest-NG → RAxML-NG, and the MUSCLE/trimAL/IQ-TREE
  wrappers cover the individual steps. **Quick Find Best Homology** wraps
  ReciprocalBlast plus tree construction and an interactive dialog; its BLAST
  half is covered by **Reciprocal BLAST** and **The Best ID Converter**.
  **Plant PhyloTree Re-build from Dual Names** depends on TBtools' bundled
  genus→family/APG IV data tables.
* **Web-Lab** — **RNAfold Wrapper** requires the ViennaRNA ``RNAfold``
  executable.
* **MEME Suite Wrapper** — **Simple MEME Wrapper** and **Simple MAST Wrapper**
  require the MEME Suite binaries and motif databases. The file-format and
  visualisation tools (**MEME/MAST Xml to Tab**, **Parse MAST XML File**,
  **Visualize Motif Pattern**) are implemented and can consume output from a
  MEME Suite installation.
* **HTS Data** — **IGV Mate** talks to a running IGV through socket
  ``127.0.0.1:60151``. **SAM/BAM/CRAM BIN Cov**, **BAM SubSet**,
  **Merge BAM by Region Coverage**, **BAM State Assessor**, **BAM File View**,
  **BAM to Wlg** and **VCF BIN Cov** all require samtools/bcftools/htslib.
  **DESeq2 (Java Impl.)** is a large Java statistics backend. None of these can
  be exercised here without those tools and reference data.
* **Plugin** — **Install Plugin**, **Plugin Store Internal**,
  **Plugin Store 3rd-Party**, **Plugin Store Plus Mode**, **AI Dev** and
  **Manage Plugins** are specific to TBtools' plugin marketplace and AI
  services; GNtools does not ship that ecosystem.
