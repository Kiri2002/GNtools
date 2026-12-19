Graphics
========

Plotting and visualization tools. The tools below render PNG figures with
matplotlib and write them to a path you choose; the Result tab reports the
figure path and a short summary.

.. list-table::
   :header-rows: 1
   :widths: 28 30 42

   * - Tool
     - Inputs
     - What it does
   * - **Basic PCA Analysis**
     - Numeric matrix (samples in columns, features in rows)
     - Principal component analysis with optional scaling, drawn as a PC1/PC2
       scatter with sample labels.
   * - **Volcano Plot**
     - Table with gene, fold-change and p-value columns
     - Volcano plot with significance cut-offs, up/down/non-significant
       colours and optional labels for the most significant genes.
   * - **DEGs Dist Plot**
     - Table with comparison, up and down counts
     - Grouped bar chart of up/down DEG counts per comparison.
   * - **UpSet Plot (Up to Any Sets)**
     - Set file with ``#SetName`` sections
     - Intersection sizes of any number of ID sets, as bars over a dot matrix.
   * - **Venn (Up to Six Sets)**
     - Set file with ``#SetName`` sections
     - Venn diagram with region counts for two to four sets (five or more use
       the UpSet plot).
   * - **HeatMap**
     - Numeric matrix (header row, row names)
     - Heat map with optional per-row z-score scaling, colour bar and labels.
   * - **Cubic HeatMap**
     - Numeric matrix, optional row/column arrangement files
     - Heat map whose rows and columns follow the supplied arrangements.
   * - **Layout Heatmap**
     - Matrix, sample layout, optional renaming map
     - Heat map drawn as strips on a sample grid, with gaps between blocks.
   * - **Gene Location Visualize (Basic)**
     - Table (chromosome, start, end, ID)
     - Chromosome bars with gene positions and optional gene labels.
   * - **Gene Location Visualize from GTF/GFF**
     - GFF3 or GTF annotation
     - Chromosome bars with gene/mRNA features and optional labels.
   * - **Circle Gene View**
     - Table (chromosome, start, end, ID)
     - Circular chromosome ideogram with gene ticks around the circle.
   * - **Basic Circos**
     - Chromosome lengths, optional feature and link tables
     - Circular ideogram with feature ticks and linking curves.
   * - **Grouped Distribution Plot**
     - Two-column table (group, value)
     - Bar, box, violin or swarm plot of grouped replicate values.
   * - **SeqLogo**
     - Aligned FASTA file
     - Information-content sequence logo of equal-length sequences.
   * - **Visualize Gene Structure (from GTF/GFF3 File)**
     - GFF3/GTF annotation, optional gene/transcript list
     - Gene models with intron lines, exon boxes and strand arrows.
   * - **Parse MAST XML File**
     - MAST XML result from the MEME suite
     - Motif region table plus a derived sequence/motif table.
   * - **Visualize Motif Pattern (from meme.xml/mast.xml)**
     - MEME or MAST XML result
     - Motif hits drawn as coloured blocks along sequence lines.
   * - **Simple PlantCARE Classify**
     - PlantCARE result table
     - Appends category and sub-category columns to each row.
   * - **MEME/MAST Xml to Tab**
     - MEME or MAST XML result
     - Tab table of SeqID, SeqLength, MotifId, Start and Length.
   * - **Generate Motif Matrix from Sequences**
     - Equal-length sequences (one per line), molecule type
     - MEME-style letter-probability matrix.
   * - **Browse Matrix (Design Matrix Explorer)**
     - Large table file
     - Paged, aligned view of a numeric or design matrix.
   * - **ColorPicker**
     - None
     - Pick a colour and copy its HEX, 0-255 RGB or 0-1 RGB values.
   * - **Discrete Color Scheme Generator**
     - Tab-delimited table, colour column index
     - Appends a distinct ``r,g,b`` colour per unique value to every line.
   * - **Random Item/Figure Select**
     - List of items
     - Animated random draw of one item.
   * - **PAF Viz**
     - PAF alignment file
     - Dot-plot overview of alignments between query and target chromosomes.
   * - **PAF Ref. Cov Calc**
     - PAF file with CIGAR tags
     - Reference base coverage table per target sequence.
   * - **GFA Viz**
     - GFA assembly graph
     - Segment boxes with directed link arrows.
   * - **Genome Gene Dotplot**
     - Gene table, gene pairs, optional layout
     - Gene-rank dot plot of pairs between two genomes.
   * - **Basic Biosequence View**
     - Sequences and optional domains
     - Sequence tracks with coloured domain blocks.
   * - **Gene Structure View (Advanced)**
     - GFF3/GTF, optional domains, renaming, Newick
     - Gene models with exon numbers, strand arrows and domain rows.
   * - **Visualize Domain Pattern (from NCBI Batch-CDD)**
     - Protein FASTA plus CDD concise hit table
     - Domain blocks per protein track, filtered by short name.
   * - **Visualize Pfam Result (from InterPro Web)**
     - InterProScan TSV result
     - Pfam/InterPro domain blocks per protein track.
   * - **Gene Location Visualize (Advanced)**
     - Gene table plus optional lengths, colours, links, heat data
     - Chromosome bars with colour-coded genes, heat strips and link arcs.
   * - **Genome Length Filter**
     - Genome FASTA and minimum length
     - Filtered FASTA plus optional filtered GXF.
   * - **Text Merge for MCScanX**
     - List of text/GXF/collinear files
     - Concatenated text, merged GXF position tables, or filtered collinear pairs.
   * - **Text Transformat for Micro-Synteny View**
     - Gene pair or BLAST tabular file, optional simplified GFF
     - Linked-region table for the multiple GFF synteny viewer.
   * - **Multiple Synteny Plot**
     - Chromosome layout, simplified GFF, gene pairs
     - Stacked genome tracks with syntenic link arcs.
   * - **Dual Systemy Plot for MCscanX**
     - CTL, simplified GFF, collinearity file
     - Two-genome synteny figure with block arcs.
   * - **Prepare TGA Info. Files**
     - A TGA image
     - Colour-code table plus a swatch preview PNG.
   * - **eFP Browser**
     - TGA pictograph, sample colours, expression matrix
     - Recoloured pictograph PNG plus a colour legend.
   * - **Multiple eFP Browser**
     - Same inputs plus an optional gene list
     - One image per gene and a combined contact sheet.
   * - **UpSet Plot (Batch)**
     - One ID list per file
     - Intersection bar chart over a dot matrix, one set per file.
   * - **Genome Analysis Init**
     - Genome FASTA, GFF3/GTF, optional ID prefix
     - Genome/CDS/PEP FASTA and representative GFF3.

PCA Analysis
------------

**Graphics → Basic PCA Analysis**

* The matrix is tab-separated: the first row holds the sample names (the first
  cell is ignored when **Contain Row Names** is on) and each following row is a
  feature with its values.
* **Contain Column Names** and **Contain Row Names** describe the table
  layout; without row names, rows are numbered.
* With **Scale Data** (default) every feature is z-scored before the
  decomposition; without it the features keep their original scale.
* PCA uses an SVD of the centred, transposed matrix (samples × features), so
  points are samples. The PNG shows PC1 against PC2 with the explained
  variance in the axis labels, and **Show Labels** toggles the sample names.
* Default output is ``PCAplot.png`` next to the input matrix.

Volcano Plot
------------

**Graphics → Volcano Plot**

* The input is a tab-separated table with a header row. **Gene Name Column**,
  **Fold Change Column** and **P-value Column** are 0-based indexes.
* **log2 Fold Change** applies log2 to the fold-change values (non-positive
  values become 0), and **-log10 P-value** plots the transformed p-value on the
  y axis (default on).
* Points are significant when ``p < P Cutoff`` and ``|fold change| > FC
  Cutoff`` (the fold-change cut-off is log2-transformed when that option is
  on); up-points are red, down-points blue and the rest grey, with dashed
  cut-off lines.
* **Top Labels** annotates that many most-significant points with their gene
  names.
* Default output is ``VolcanoPlot.png`` next to the input table.

UpSet Plot (Up to Any Sets)
---------------------------

**Graphics → UpSet Plot (Up to Any Sets)**

* The input file contains one or more sets. A line starting with ``#`` (or
  ``>``) names a set and every following non-empty line is one of its IDs:

  .. code-block:: text

     #SetA
     gene1
     gene2
     #SetB
     gene2
     gene3

* **Min Overlap Set Size** drops intersections that involve fewer sets;
  **Max Intersections** limits how many bars are drawn (largest first).
* The figure has one bar per observed combination and a dot matrix below it:
  filled dots mark the sets in the intersection, connected by a line, and the
  row labels carry each set's total size.
* Default output is ``UpSetPlot.png`` next to the input file.

Grouped Distribution Plot
-------------------------

**Graphics → Grouped Distribution Plot**

* Input is a tab-separated table with ``group<TAB>value`` rows (optionally with
  a header row); each group needs at least two replicate values. Blank lines and
  ``#`` comments are skipped, and gzip input is supported.
* **Group Order** keeps the first-seen order or sorts the group names
  alphabetically.
* **Plot Type** draws:
  * **Bar** — group means with error bars and the individual points,
  * **Box** — box-and-whisker plots including outliers,
  * **Violin** — kernel density shapes with means and extrema,
  * **Swarm** — jittered points per group.
* **Error Bar** selects SEM or standard deviation for bar plots, and **Title**
  sets the figure title.
* Default output is ``GroupedDistribution.png`` next to the input. Significance
  letters from TBtools are not drawn.

SeqLogo
-------

**Graphics → SeqLogo**

* Input is a FASTA file whose sequences all have the same length (an
  alignment). Gaps (``-`` and ``.``) are ignored when computing each column's
  composition.
* **Molecule** is Auto (DNA when only A/C/G/T/U/N/X occur), DNA or Protein; the
  maximum information is 2 bits for DNA and log2(20) ≈ 4.32 bits for protein.
* Each column stacks its letters in proportion to frequency × information
  content, coloured A green, C blue, G orange, T/U red (protein blue).
* **Title** sets the figure title; the default output is ``SeqLogo.png`` next
  to the input.

Browse Matrix (Design Matrix Explorer)
--------------------------------------

**Graphics → Browse Matrix (Design Matrix Explorer)**

* A read-only, paged viewer for large numeric or design tables; nothing is
  modified. **Column Separator** is a regular expression (default ``\t``),
  **Skip Lines Start With** drops comment or annotation rows, and **Rows per
  Page** controls the page size.
* The header row is repeated on each page, columns are padded so the matrix
  stays readable, at most 40 columns are shown, and **Previous**/**Next** move
  between pages while the Log reports whether more rows follow.
* Gzip-compressed files are supported.

ColorPicker
-----------

**Graphics → Color Palette → ColorPicker**

* Click the large colour button to open the GTK colour dialog; the page
  immediately shows the current colour as ``#RRGGBB``, as 0-255 RGB and as
  0-1 RGB.
* **Copy** buttons place the HEX or RGB value on the clipboard, for use in
  TBtools colour-scheme files (which expect ``r,g,b``).

Discrete Color Scheme Generator
-------------------------------

**Graphics → Color Palette → Discrete Color Scheme Generator**

* Reads a tab-delimited table and appends a colour to each line as
  ``r,g,b`` (0-255), ready for TBtools style files.
* **Color Column Index** (0-based) selects the value used for grouping: every
  distinct value gets one colour, and repeated values reuse it.
* Colours are generated with a golden-angle HSV walk, so successive values are
  well separated. Empty lines are kept, and short lines are left untouched
  with a Log message.
* The output defaults to ``<input>_colored.tsv`` and is shown in the Result
  tab (first 100,000 characters).

Venn (Up to Six Sets)
---------------------

**Graphics → Venn and Upset Plot → Venn (Up to Six Sets)**

* The same ``#SetName`` section format as the UpSet plot is used.
* Two and three sets are drawn as overlapping circles; four sets use the
  classic four-ellipse construction (all 15 regions are non-empty). Region
  counts are placed at the centroid of each region, with light repulsion so
  crowded central labels stay readable.
* Sets are coloured blue, red, green, orange and purple; the title is
  configurable and the default output is ``VennDiagram.png`` next to the input.
* **Deviation:** the menu entry says "Up to Six Sets", but only two to four
  sets are drawn; five or more raise a clear message pointing to **UpSet Plot
  (Up to Any Sets)**, which handles any number of sets exactly. Reliable
  five/six-set ellipse layouts would need a dedicated geometry engine.

HeatMap
-------

**Graphics → HeatMap Illustrator → HeatMap**

* Input is a tab-separated matrix: the first row holds the column names and the
  first column of each data row is the row name. Blank lines and ``#`` comment
  lines are skipped.
* **Scale Rows (z-score)** standardises each row before colouring, which is
  useful when rows have different magnitudes; the colour bar then shows the
  scaled value.
* **Colormap** offers Viridis, RdBu, Coolwarm, YlGnBu and Magma; **Title** sets
  the figure title.
* Rows and columns are labelled along the axes (rotated column labels) and the
  figure grows with the matrix size. Clustering/dendrograms from TBtools are
  not included.
* Default output is ``HeatMap.png`` next to the input matrix.

Gene Location Visualize (Basic)
-------------------------------

**Graphics → Show Genes on Chromosome → Gene Location Visualize (Basic)**

* Input is a tab-separated table with chromosome, start, end and gene ID in the
  first four columns; an optional header row is skipped with **Contain Header**
  on. Blank lines and ``#`` comments are ignored, and start/end may be swapped.
* Chromosomes are stacked vertically; each chromosome is drawn from 0 to its
  largest gene end, with a vertical mark at every gene midpoint and the gene ID
  written above it when **Show Gene Labels** is on.
* **Title** sets the figure title; the default output is ``GeneLocation.png``
  next to the input table.
* This basic view does not draw chromosome-length ticks or feature shapes from
  GFF/GTF; use the Advanced/GTF variants for that.

Gene Location Visualize from GTF/GFF
------------------------------------

**Graphics → Show Genes on Chromosome → Gene Location Visualize from GTF/GFF**

* Reads a GFF3 or GTF annotation with the shared GXF parser; the format is
  detected automatically and comments/blank lines are ignored.
* **Feature** selects ``gene`` features, ``mRNA`` features or both. Feature
  widths (start..end) are drawn as filled blocks on each chromosome bar, genes
  in blue and mRNAs in red.
* Feature labels come from ``ID``, then ``Name``/``gene_id``/``transcript_id``/
  ``Parent``, falling back to ``chr:start-end``; **Show Labels** toggles them.
* Chromosomes are stacked vertically and scaled to their largest feature end;
  the default output is ``GeneLocationGXF.png`` next to the annotation.

Cubic HeatMap
-------------

**Graphics → HeatMap Illustrator → Cubic HeatMap**

* Draws a matrix like **HeatMap**, but reorders rows and columns according to
  optional arrangement files (one name per line): the row file lists gene/row
  names and the column file lists sample names.
* Arranged names come first in the given order; names missing from the
  arrangement follow in their original order, and arranged names that are not
  in the matrix are reported in the Log.
* The colour bar is labelled ``Value`` and the plot border can be coloured;
  default output is ``CubicHeatMap.png`` next to the input.

Layout Heatmap
--------------

**Graphics → HeatMap Illustrator → Layout Heatmap**

* The matrix is the usual expression table (header row, row names in the first
  column). The **sample layout** file defines the figure: every non-empty row is
  one horizontal strip, cells are tab-separated sample names, and an empty cell
  leaves a gap between blocks.
* **Renaming map** is optional (`OldName<TAB>NewName`); mapped names are used for
  the tick labels while the matrix continues to use the original names.
* Layout samples missing from the matrix are logged and left blank, and a
  layout with no usable samples is rejected.
* All strips share one value range and colour bar; strips are stacked with
  vertical spacing and gene names are shown on each strip. Default output is
  ``LayoutHeatMap.png`` next to the matrix.

Circle Gene View
----------------

**Graphics → Show Genes on Chromosome → Circle Gene View**

* Uses the same table as **Gene Location Visualize (Basic)**
  (``chromosome<TAB>start<TAB>end<TAB>gene ID``, optional header).
* Chromosomes are drawn as concentric angular sectors of a circle, their arc
  lengths proportional to the largest gene end on each chromosome, separated by
  two-degree gaps. Gene positions appear as radial ticks at the outer edge and
  chromosome names sit outside the circle.
* **Show Gene Labels** adds the gene IDs, rotated to follow the circle; the
  figure is saved with a tight bounding box so labels are not clipped. Default
  output is ``CircleGeneView.png``.

Basic Circos
------------

**Graphics → Show Genes on Chromosome → Basic Circos**

* The **chromosome lengths** table uses ``chromosome<TAB>length`` (a third
  column, if present, is used as the length). Chromosome arcs are proportional
  to those lengths and separated by **Gap (degrees)**.
* The optional **feature table** is ``chromosome<TAB>start<TAB>end``; each
  feature adds ticks at both ends between the inner and outer ring.
* The optional **link table** has six tab-separated columns — chromosome 1,
  start 1, end 1, chromosome 2, start 2, end 2 — and each link is drawn as a
  quadratic curve between the midpoints of the two regions, coloured by link
  order.
* Chromosome names are written outside the ring. Default output is
  ``BasicCircos.png`` next to the chromosome table.

DEGs Dist Plot
--------------

**Graphics → Omic Data Viz → DEGs Dist Plot**

* Input is a tab-separated table with ``comparison<TAB>up<TAB>down`` rows;
  lines starting with ``#`` (including commented headers) and blank lines are
  skipped.
* Every comparison gets two adjacent bars (up in red, down in blue) with the
  value written above each bar using the **Number Format** string (a
  printf-style format such as ``%.0f`` or ``%.1f``).
* Comparison names are rotated under the bars; the y axis is
  "Number of DEGs" and the title is configurable. Default output is
  ``DEGsDistPlot.png`` next to the input.

Visualize Gene Structure (from GTF/GFF3 File)
---------------------------------------------

**Graphics → BioSequence Structure Illustrator → Visualize Gene Structure (from GTF/GFF3 File)**

* Reads GFF3 or GTF with the shared GXF parser. Transcript rows come from
  ``mRNA``/``transcript`` features (or are inferred from exon/CDS
  ``Parent``/``transcript_id`` attributes), with genes taken from
  ``Parent``/``gene_id``.
* Each transcript is one row: a grey intron line spanning the transcript, blue
  boxes for its exons, and a strand chevron at the 5′ end (right for ``+``,
  left for ``-``). Transcript IDs are written above each row and rows are
  labelled ``gene / transcript``.
* **Gene or transcript IDs** (one per line) restrict the drawing; with an empty
  list the first genes in the file are used, up to **Max Genes**.
* Default output is ``GeneStructure.png`` next to the annotation.

Parse MAST XML File
-------------------

**Graphics → BioSequence Structure Illustrator → Parse MAST XML File**

* Reads the ``MAST`` XML written by the MEME suite (``<sequences>`` with
  ``<sequence>``/``<seg>``/``<hit>`` nodes, plus ``<motifs>``).
* **Motif region table** rows are ``SeqID<TAB>Start<TAB>End<TAB>Motif-ID``
  (1-based, end inclusive), one row per hit; this reproduces TBtools'
  ``parseMastXmlMotif2MotifRegion`` output.
* **Sequence/motif table** has the header
  ``SeqID SeqLength MotifId Start Length`` and one row per hit, matching
  TBtools' ``parseMastXmlMotif2Tablle`` / ``MEMESuiteXMLtoTab`` output.
* Leave a path empty to derive ``<input>_MotifRegion.tab`` and
  ``<input>_SequenceInfo.tab`` next to the XML.

Visualize Motif Pattern (from meme.xml/mast.xml)
------------------------------------------------

**Graphics → BioSequence Structure Illustrator → Visualize Motif Pattern (from meme.xml/mast.xml(MEME suite))**

* Accepts both MEME (``meme.xml``) and MAST (``mast.xml``) results; the root
  element decides the parser.
* MAST: every ``<hit>`` becomes a block whose width is the reported match
  length, with the ``idx`` number shown. MEME: scanned sites with
  p-value ≤ 1e-5 are kept, the block width is the motif width, and the motif
  number is the numeric part of ``motif_<n>`` minus one (TBtools convention).
* Each sequence is a horizontal line scaled to its length, with sequence names
  on the left, motif numbers above the blocks and a palette colour per motif
  number. **Max Motif Number** drops hits above the limit.
* Default output is ``MotifPattern.png`` next to the XML. This replaces
  TBtools' interactive JIGplot window with a static PNG.

Simple PlantCARE Classify
-------------------------

**Graphics → BioSequence Structure Illustrator → Simple PlantCARE Classify**

* Reads a PlantCARE result table and appends two tab-separated columns to every
  line: the element **category** and its **sub-category**. The description used
  for the lookup is column 8 (index 7), exactly as in TBtools.
* The 98-entry classification table bundled with TBtools 2.570 is embedded in
  ``plantcare_classes.py``; descriptions not found in it (and rows with fewer
  than eight columns) receive ``NA`` and ``NA``.
* Output defaults to ``PlantCARE_Classified.tab`` next to the input; valid rows
  are byte-identical to TBtools' ``PlantCAREResultClassify``. Short rows are
  written with ``NA`` instead of raising ``ArrayIndexOutOfBoundsException``
  (documented deviation).

MEME/MAST Xml to Tab
--------------------

**Graphics → MEME Suite Wrapper → MEME/MAST Xml to Tab**

* Accepts a MEME or MAST XML result and writes the TSV with the header
  ``SeqID, SeqLength, MotifId, Start, Length`` — one row per motif hit.
* MAST rows keep the XML ``idx`` as MotifId and the match length as Length.
  MEME rows keep scanned sites with p-value ≤ 1e-5, use the motif width as
  Length and ``motif_<n>`` minus one as MotifId, and look up sequence names and
  lengths from the ``training_set``.
* Output is **byte-identical** to TBtools' ``MEMESuiteXMLtoTab`` for both
  formats; default file name is ``MemeMastXml.tab`` next to the XML.

Generate Motif Matrix from Sequences
------------------------------------

**Graphics → MEME Suite Wrapper → Generate Motif Matrix from Sequences**

* Paste equal-length sequences (one per line); blank lines and lines starting
  with ``#`` are ignored, and a text file can be dropped onto the editor.
* **Molecule Type** selects the alphabet: DNA ``ACGT``, RNA ``ACGU`` or
  Protein ``ACDEFGHIKLMNPQRSTVWY``.
* The output is a MEME-style motif file (``MEME version 4``, ``ALPHABET=``,
  ``MOTIF TBtools``, ``letter-probability matrix:``) with one tab-separated row
  per position. Frequencies are counts divided by the number of sequences; the
  last alphabet letter absorbs the remainder so each row sums to 1.0.
* Sequences of unequal length are rejected with a clear error (TBtools raises
  ``StringIndexOutOfBoundsException``). Output is byte-identical to TBtools'
  ``GenerateMotifFromSequences`` for valid DNA/RNA/Protein input.

Random Item/Figure Select
-------------------------

**Graphics → Random Item/Figure Select**

* Enter one item per line (figure names, sample names, group labels) and press
  **Select Randomly**. The large label cycles quickly through the list for about
  a second and then settles on the winner, which is also written to the Log and
  the Result tab.
* **Remove Selected Item** removes the winner from the list after the draw, so
  repeated clicks produce a random ordering without repeats; **Clear** empties
  the list and the result. The draw uses Python's `random` module, so it is not
  reproducible between runs.

PAF Viz
-------

**Graphics → Comparative Genomics → PAF Viz**

* Parses a PAF file (minimap2 and friends) and draws each alignment as a line
  between the query and target positions. Query chromosomes are laid out along
  the x axis and target chromosomes along the y axis, both in cumulative
  length order with a one-unit gap.
* **Min Alignment** drops short hits. **Colour Mode** colours the hits by
  target chromosome, by query chromosome, or uniformly; **Colour Seed** makes
  the random colours reproducible (``-1`` uses a golden-angle palette).
  **Switch Query / Target** swaps the axes, and **Reverse Strand Colour** draws
  ``-`` hits in red.
* **Sort** orders chromosomes by their natural name (with numeric suffixes) or
  by total length. The figure is saved as a square PNG (``PAFViz.png`` by
  default); this replaces TBtools' interactive PAF Viz window.

PAF Ref. Cov Calc
-----------------

**Graphics → Comparative Genomics → PAF Ref. Cov Calc**

* Requires a PAF produced by minimap2 with ``-c``/``--cs`` so that each record
  carries a ``cg:Z:`` CIGAR tag. M operations cover the reference, D operations
  skip ahead, and other operations are ignored, exactly as in TBtools.
* Covered intervals are merged per target sequence per round of overlap, then
  summed; the output rows are ``reference<TAB>covered bases<TAB>reference
  length<TAB>coverage %`` (Java ``Double.toString`` formatting).
* Results are byte-identical to TBtools' ``PafRefBaseCoverCalc``; default file
  name is ``PafRefCoverage.tab`` next to the PAF.

GFA Viz
-------

**Graphics → Comparative Genomics → GFA Viz**

* Reads the ``S`` (segment) and ``L`` (link) records of a GFA assembly graph.
  Segment lengths come from an ``LN:i:`` tag when present, otherwise from the
  sequence length; ``*`` sequences are allowed.
* Segments are ordered by a breadth-first walk over the links starting from the
  first segment in the file, then wrapped into rows of **Segments per Row**.
  Each box shows the segment name with its length below.
* Links are drawn as curved arrows between boxes: green when both ends share the
  same orientation, red when the orientations differ. The figure is a static PNG
  (``GFAViz.png`` by default) replacing TBtools' interactive layout window.

Genome Gene Dotplot
-------------------

**Graphics → Comparative Genomics → Genome Gene Dotplot**

* The **Gene table** has ``chromosome<TAB>gene<TAB>start<TAB>end`` rows for both
  genomes. The optional **Chromosome layout** uses ``genome: chr1 chr2 ...``
  lines: the first genome becomes the y axis and the second the x axis (one
  genome or no layout plots both axes from the same table).
* Genes are ranked within each chromosome in start order, and chromosomes are
  concatenated in layout order, so dots compare gene order rather than base
  pairs. The **Gene pairs** file supplies ``geneA<TAB>geneB`` rows; unordered
  duplicates are dropped and the value from **Value Column** colours the dot
  (high/mid/low colours by the two thresholds, grey when absent).
* **Highlight genes** may be listed one per line, optionally with a
  ``#rrggbb`` colour, to draw guide lines and labels. **Mirror Plot** also plots
  the transposed dot. PNG output defaults to ``GenomeGeneDotplot.png``.

Basic Biosequence View
----------------------

**Graphics → BioSequence Structure Illustrator → Basic Biosequence View**

* Reads sequences from a FASTA file or an ``id<TAB>length`` table. Each
  sequence becomes a horizontal track; optional domains are drawn as coloured
  blocks on the track.
* Domain rows are whitespace-separated ``id start end [label]`` lines, taken
  from the file entry or pasted into the text area (the id may start with
  ``>``). Positions are 1-based and drawn directly along the sequence length;
  blocks with the same label share a colour and a legend is added.
* A **renaming map** (``old<TAB>new``) changes the displayed track names and a
  **Newick tree** orders the tracks by its leaf order, with the remaining
  sequences following in input order. **Line Style**, **Shape** and
  **Gradient** adjust the track drawing, and **Max Sequences** caps the figure.
  PNG output defaults to ``BiosequenceView.png``.

Gene Structure View (Advanced)
------------------------------

**Graphics → BioSequence Structure Illustrator → Gene Structure View (Advanced)**

* Builds gene models from a GFF3/GTF file: exons as thick boxes, introns as
  connecting lines, optional exon numbers and strand arrows for reverse genes.
  Multi-transcript genes are drawn as stacked exon rows.
* Optional protein **domains** (``transcript start end [label]`` rows, from a
  file or pasted) are drawn below the model and mapped through the exon blocks
  as amino-acid coordinates, so they stay aligned with the coding sequence.
* A **renaming map** (``gene<TAB>new name``) relabels genes and a **Newick
  tree** orders them by leaf order before the remaining genes. **Max Genes**
  caps the figure and the domain labels can be hidden. PNG output defaults to
  ``GeneStructureAdvanced.png``.

Visualize Domain Pattern (from NCBI Batch-CDD)
----------------------------------------------

**Graphics → BioSequence Structure Illustrator → Visualize Domain Pattern (from NCBI Batch-CDD)**

* Takes the protein FASTA used for the search and the NCBI Batch CDD concise
  hit table (``hitdata.txt``). Query titles are trimmed of their ``Q#n - >``
  prefix, domains come from the start/end columns (4 and 5) with the short name
  from column 9, and each protein becomes a track with coloured domain blocks.
* **Only these domains** filters by short name (comma or space separated);
  **Keep All Sequences** keeps proteins without hits, and **Max Sequences**,
  **Shape** and the title control the figure. PNG output defaults to
  ``CDDDomainPattern.png``.

Visualize Pfam Result (from InterPro Web)
-----------------------------------------

**Graphics → BioSequence Structure Illustrator → Visualize Pfam Result (from InterPro Web)**

* Reads an InterProScan TSV result (the web ``iprscan5`` "tsv" output) and
  draws one track per protein, sized by the sequence length in column 3, with
  domain blocks from the signature description (column 6) and start/end
  (columns 7 and 8).
* Hits sharing a signature description use one colour with a legend entry.
  **Only these signatures** filters by exact description text;
  **Keep All Sequences** keeps proteins without hits, and **Max Sequences**,
  **Shape** and the title control the figure. PNG output defaults to
  ``InterProPfamPattern.png``. No network access is used; download the TSV from
  InterPro first.

Gene Location Visualize (Advanced)
----------------------------------

**Graphics → Show Genes on Chromosome → Gene Location Visualize (Advanced)**

* Draws one horizontal bar per chromosome from a ``chr<TAB>start<TAB>end<TAB>gene``
  table (optional header). A chromosome length file may be a two-column table
  or a GFF3/GTF file (the maximum feature end per sequence is used).
* Optional **Gene colours** (``gene<TAB>#rrggbb``) control the marker colour;
  **Gene links** (``geneA<TAB>geneB``) draw red arcs between genes present in
  the table; **Heat strips** (``chr<TAB>start<TAB>end<TAB>value``) paint a
  yellow-to-red band under each chromosome using a global value range.
  **Show Gene Labels** rotates gene IDs above their markers. PNG output
  defaults to ``GeneLocationAdvanced.png``.

Genome Length Filter
--------------------

**Graphics → Comparative Genomics → Genome Length Filter**

* **Calculate Lengths** reports every sequence as ``ID<TAB>length`` sorted from
  longest to shortest. **Filter** keeps sequences whose length is at least the
  **Minimum Length** and writes them with the ID-only header at 60-column
  wrapping (byte-identical to TBtools' ``ExtractFasta`` extraction).
* An optional **GXF** supplies annotation lines for the retained chromosomes:
  lines whose first column is a kept sequence ID are written to
  ``<output>.gxf`` (headers and other comment lines are dropped, as in
  TBtools). Input can be a FASTA file or pasted sequence text.

Text Merge for MCScanX
----------------------

**Graphics → Comparative Genomics → Text Merge for MCScanX**

* Merges a list of files (from a list file or pasted paths) in one of three TBtools modes:
  **PlainText** concatenates the inputs, skipping blank lines and lines starting
  with the literal ``^#`` (ordinary ``#`` comments are kept, as in TBtools);
  **GtfGff2SimGxf** converts each GFF3/GTF to a gene position table first;
  **Collinear** keeps pairs from blocks whose first-column count prefix reaches
  **Minimum Block Size**.
* Plain-text and GXF merges are byte-identical to TBtools'
  ``mergedSimpleTextFile``/``mergedGXf2SimGff``; collinear output matches the
  same pair set and block ordering for small integer block IDs. Default output
  name ``MergedMCScanX.txt``.

Text Transformat for Micro-Synteny View
---------------------------------------

**Graphics → Comparative Genomics → Text Transformat for Micro-Synteny View**

* **GenePair** mode reads ``geneA<TAB>geneB`` pairs plus a simplified GFF
  (``chr<TAB>gene<TAB>start<TAB>end``) and writes ``chrA, startA, endA, chrB,
  startB, endB`` with the optional third input column appended. Pairs with an
  unknown gene are skipped and counted.
* **BlastTab6** mode reorders BLAST tabular columns into query, query start/end,
  subject, subject start/end, bit score and E-value. Output defaults to
  ``LinkedRegion.txt`` and is byte-identical to TBtools'
  ``FormatTranformerForMultipleGffViewer``.

Multiple Synteny Plot
---------------------

**Graphics → Comparative Genomics → Multiple Synteny Plot**

* The **layout** file lists one genome per line as ``name: chr1 chr2 ...``
  (optionally ``name: R,G,B chr1 ...`` for a track colour, and a leading ``-``
  on a chromosome to reverse it). Chromosome lengths come from the maximum gene
  end in the **simplified GFF** (``chr<TAB>gene<TAB>start<TAB>end`` with
  optional display columns).
* Genomes are stacked as horizontal tracks of concatenated chromosomes; **gene
  pairs** draw arcs between genomes and **highlight** genes (``gene<TAB>R,G,B``
  or ``gene<TAB>#rrggbb``) are marked with coloured ticks and optional labels.
  PNG output defaults to ``MultipleSynteny.png``; this is a static matplotlib
  replacement for TBtools' interactive Multiple Synteny viewer.

Dual Systemy Plot for MCscanX
-----------------------------

**Graphics → Comparative Genomics → Dual Systemy Plot for MCscanX**

* The **CTL** file follows TBtools' four-line layout: image width, image height,
  a comma-separated upper chromosome list and a comma-separated lower chromosome
  list (a two-line genome-list file is also accepted). Chromosome lengths come
  from the **simplified GFF** gene extents.
* The **collinearity** file supplies MCScanX blocks; blocks with fewer than
  **Minimum Genes in a Block** pairs are dropped, each block is drawn as a
  colour-coded bundle of arcs between the upper and lower genome, and optional
  **gene labels** mark selected genes. Same-genome pair filters and a title are
  available. PNG output defaults to ``DualSynteny.png``; this is a static
  matplotlib replacement for TBtools' interactive dual synteny window.

Prepare TGA Info. Files
-----------------------

**Graphics → HeatMap Illustrator → Super HeatMap Browser → Prepare TGA Info. Files**

* Reads a TGA image (via Pillow) and collects every unique RGB colour in
  first-seen order scanning columns then rows, matching TBtools'
  ``parseColorCode``.
* Writes a ``#Sample<TAB>ColorCode`` table with one tab-prefixed
  ``R,G,B`` row per colour (byte-identical to TBtools on the test palette) and
  an optional swatch preview PNG. Default names are ``ColorCode.tab.xls`` and
  ``ColorCode.png``.

eFP Browser
-----------

**Graphics → HeatMap Illustrator → Super HeatMap Browser → eFP Browser**

* Provide the pictograph **TGA** image, a **sample colour** table
  (``sample<TAB>R,G,B``) and a **gene expression** matrix whose first row lists
  sample names. The chosen gene's values recolour every pixel whose colour
  appears in the sample table, using a low → mid → high colour scale (editable
  hex colours) with an optional fixed legend range.
* The recoloured image is saved as PNG (default ``<gene>_eFP.png``) with a
  ``<output>.legend.png`` gradient legend. "List Genes" previews the matrix
  contents. Colours not present in the pictograph are simply unused.

Multiple eFP Browser
--------------------

**Graphics → HeatMap Illustrator → Super HeatMap Browser → Multiple eFP Browser**

* Uses the same TGA pictograph, sample colour table and expression matrix as
  eFP Browser. Paste an optional gene list (blank = every gene in the matrix).
* Each gene is painted on its own copy of the pictograph and saved as
  ``<gene>_eFP.png`` in the chosen output folder (default ``eFP_Images`` beside
  the TGA). A ``Multiple_eFP_summary.png`` contact sheet combines every image
  with per-gene range labels and one shared gradient legend.

UpSet Plot (Batch)
------------------

**Graphics → Venn and Upset Plot → UpSet Plot (Batch)**

* Supply a list of ID list files (via a list file or pasted paths). Each file
  becomes one set named after its base name, blank lines are skipped and IDs
  trimmed; a duplicated file name keeps the last file, matching TBtools'
  batch panel. This is the natural way to plot intersections of DEG lists.
* **Minimum Overlap Set Size** drops intersections involving fewer sets and
  **Max Intersections** caps the displayed bars. Intersections are sorted by
  decreasing size, drawn as a bar chart over a connected dot matrix; PNG
  output defaults to ``UpSetBatch.png``. A custom multi-key ranking is not
  exposed (documented deviation).

Genome Analysis Init
--------------------

**Graphics → Comparative Genomics → Genome Analysis Init**

* Standardises a genome and its annotation: writes ``<genome>.genome.fa``,
  ``<genome>.cds``, ``<genome>.pep`` and
  ``<annotation>.representative.gff3`` into the chosen folder.
* Representative transcripts come from the existing representative-CDS
  selection; CDS segments are joined per transcript (reverse-complemented on
  the minus strand) and translated in frame with stop codons kept as ``*``.
  FASTA headers keep only the first ID token, with the optional **ID Prefix**
  prepended; GFF attribute IDs are prefixed too. All four outputs are
  **byte-identical** to TBtools' `GenomeAnalysisInit` on the test fixture, with
  and without a prefix (including the quirk that a plain ``.fa`` suffix is not
  stripped from the output stem).

Unlimited Synteny Plot for MCScanX
----------------------------------

**Graphics → Comparative Genomics → Unlimited Synteny Plot for MCScanX**

* Provide a list of simplified GFFs (one per genome; the file name names the
  genome), a list of MCScanX collinearity files and the genes to inspect. Each
  selected gene becomes a panel: every genome that shares a collinear block
  with it is drawn as a row of gene arrows for the surrounding chromosome
  segment, expanded by **Flanking Genes**.
* Arrows follow the GFF strand, the anchor gene is highlighted red, and curves
  connect collinear pairs; **Max Panels** limits how many selected genes are
  drawn. Output defaults to ``UnlimitedSynteny.png``. This is a static
  matplotlib micro-synteny view inspired by TBtools' interactive unlimited
  synteny plot.

Multiple Micro-synteny View
---------------------------

**Graphics → Comparative Genomics → Multiple Micro-synteny View**

* Reads a simplified GFF and the linked-region table produced by **Text
  Transformat for Micro-Synteny View** (``chrA, startA, endA, chrB, startB,
  endB [, title]``). Each region pair becomes a panel: genes overlapping the
  first region are drawn in genomic order on a shared scale, the second region
  is drawn as a second track, and a translucent band joins the regions.
* Genes are blue boxes by default; paste highlighted genes (``gene`` or
  ``gene<TAB>R,G,B``/``#rrggbb``) to mark them red (or the given colour) with a
  vertical label. **Max Panels** limits the number of linked regions drawn.
  Output defaults to ``MicroSyntenyView.png``.

Multi. Ab1 View
---------------

**Graphics → Multi. Ab1 Viz → Multi. Ab1 View**

* Stacks any number of Sanger ``.ab1`` files (from a list file or pasted
  paths); **Max Reads** limits how many are drawn. Each panel shows the A
  (green), C (blue), G (black) and T (red) traces from the ABIF ``DATA9``–``DATA12``
  channels, with called bases placed at their ``PLOC2`` scan positions.
* The sample name comes from the ABIF ``SMPL`` tag, falling back to the file
  name. **Show Called Bases** toggles the base letters; output defaults to
  ``Ab1View.png``.

Multi. Ab1 Align
----------------

**Graphics → Multi. Ab1 Viz → Multi. Ab1 Align**

* Aligns every read globally to the **first** file's read (match 1, mismatch
  -1, gap open -2, gap extend -1) with free 3' overhangs and penalised 5'
  gaps, so the reference starts at column 1. Each row is drawn as coloured
  bases: matches keep their base colour, substitutions are red, insertions
  relative to the reference are blue, and gaps are grey dashes.
* **Columns per Block** splits long alignments into readable blocks; **Max
  Reads** limits the number of reads. Output defaults to ``Ab1Align.png``.
  This is a static matplotlib replacement for TBtools' interactive
  ``SangerPeakVisualizerTBtoolsPanel``.

Map Genes on Genome from Sequence Files
---------------------------------------

**Graphics → Show Genes on Chromosome → Map Genes on Genome from Sequence Files**

* Takes a gene-sequence FASTA and a genome FASTA, builds a temporary BLAST
  database and keeps the highest-bitscore hit per gene (identity breaks ties)
  under the chosen maximum E-value. This leaf has no TBtools 2.570 reference
  implementation; it is a new BLAST-based tool.
* Chromosome lengths come from the genome FASTA; hits are drawn as red marks
  at their midpoint with optional gene labels. The Result tab shows gene,
  chromosome, 1-based start/end, strand, identity, E-value and bitscore, and
  the optional table path writes the same rows as TSV. PNG output defaults to
  ``GenesOnGenome.png``. Requires NCBI BLAST+ (``makeblastdb``, ``blastn``).

Find Gene Block Evolutionary Path by Gene Pairs
-----------------------------------------------

**Graphics → Comparative Genomics → Find Gene Block Evolutionary Path by Gene Pairs**

* Give an ordered list of simplified GFFs (the first is the query genome), a
  two-column gene pair table and a **Query Region** (``chr#start#end``,
  ``geneA#geneB`` on one chromosome, or a single gene using ±5 flanking genes).
* For each successive genome the genes paired with the current layer's genes
  are grouped by chromosome while rank gaps stay within **Max Rank Distance**;
  groups below **Min Block Genes** are dropped. The figure stacks one row per
  genome layer with the reached block genes and curves for every pair between
  adjacent layers. This is a simplified static port of TBtools'
  BoomSynteny ``FindPathBySynteny`` (no interactive Bloom graph).

Pseudo Synteny Gene Block
-------------------------

**Graphics → Comparative Genomics → Pseudo Synteny Gene Block**

* Pick a query genome + simplified GFF, a subject genome + simplified GFF and
  an anchor **Query Gene**. The anchor's ±**Flanking Genes** window is extracted
  strand-aware from the query genome and BLASTed against the subject genome;
  each gene keeps its best hit, assigned to the subject gene with the largest
  overlap. The subject window is the mapped genes plus the flanking count.
* The figure shows the query block (anchor in red) above the subject block,
  with a curve per mined link; the Result tab lists query/subject gene,
  identity, E-value and bitscore, and the optional table path writes the same
  TSV. PNG output defaults to ``PseudoSyntenyBlock.png``. Requires NCBI BLAST+.
  This is a simplified static re-implementation of TBtools' pseudo synteny
  mining panel.

.. note::

   Both new matplotlib renderings of the TBtools "Simple PCA
   Analysis" and "Fancy Volcano Plot" tools. They produce the same kind of
   figure, not byte-identical images of the original Java drawings.

PPI Predict
-----------

**Graphics → Comparative Genomics → PPI Predict**

* Takes a query-species protein FASTA, a subject-species protein FASTA and a
  subject interaction table (whitespace separated, score in the last column).
  Rows below **Min Score** or with IDs missing from the subject FASTA are
  dropped; the survivors are written as ``<subject>.filteredDb``.
* Reciprocal BLAST (or DIAMOND) runs with five retained hits, E-value 1e-5,
  min identity 0 and 0.33 weighted coverage. Each query protein is ranked once
  as Excellent/Good/Average/Fair/Poor from the forward/reverse hit flags, then
  every subject interaction is transferred as the cartesian product of the
  mapped query proteins. Outputs in the working directory:
  ``<query>.vs.<subject>.mapping.confidence`` (query, subject hit, quality) and
  ``<query>.vs.<subject>.PPI.prediction.tab`` (``query:quality`` pairs with the
  remaining relationship columns). This is a static port of TBtools'
  ``PPIpredict``.

Remaining placeholder pages
---------------------------Remaining placeholder pages
---------------------------

Four Graphics leaves are intentionally left as placeholders because they need
components that cannot be shipped or verified in this Python/GTK port:

* **Quick Run MCScanX Wrapper**, **Quick MCScanX (Pure Java)**,
  **One Step MCScanX** and **OneStep MCScanX (Pure Java)** (Comparative
  Genomics) require an external MCScanX installation or TBtools' large bundled
  Java pipeline. The table-formatting and visualisation stages are covered by
  **Text Merge for MCScanX**, **Text Transformat for Micro-Synteny View**,
  **Dual Systemy Plot for MCscanX**, **Multiple Synteny Plot**,
  **Unlimited Synteny Plot for MCScanX** and **Multiple Micro-synteny View**,
  so MCScanX output from another installation can still be used here.
