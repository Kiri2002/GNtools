BLAST XML visualisation
=======================

**BLAST → BLASTXML Visualization** turns a BLAST XML file into figures. Every
page takes the XML file and an output path. Imitate NCBI-Web Plot uses the
first query and first hit. Alignment View, Dot-plot and Pileup Graph have no
query/hit ID filters; Alignment View offers **Hits per query** and **Max HSPs
per hit** limits, while Dot-plot and Pileup Graph offer a **Hits per query**
limit. All these limits use 0 = unlimited.

.. list-table::
   :header-rows: 1
   :widths: 26 74

   * - Page
     - Result
   * - **Imitate NCBI-Web Plot**
     - Summary figure: the query is drawn as a bar and each hit alignment as a
       coloured HSP bar along it (up to 20 hits).
   * - **Alignment View**
     - Alignment figure: the query and each subject are drawn as bars, with
       HSP rectangles and connecting trapezoids shaded by bit score, with a
       bit-score colorbar legend. One panel is drawn per hit.
   * - **Dot-plot**
     - One panel per selected hit, with one point per aligned non-gap position
       on query versus subject coordinates.
   * - **Pileup Graph**
     - The query is drawn as a coloured bar at the top (x-axis on top), followed
       by one row of HSP bars per target. Targets are numbered from the top
       (target 1 is at the top). **Hits per query** limits the number of target
       rows (0 = unlimited).

Every page has **PNG**, **SVG** and **PDF** output checkboxes (PNG is selected
by default), and an output box that takes the base file name without an
extension. The selected suffixes are shown beside the box and added
automatically; a recognized typed suffix is stripped. The output base
auto-fills from the selected XML file (`<xml_stem>_alignment` for Alignment
View, `<xml_stem>_plot` for the other pages) while a manually edited name is
preserved.

Checking **Separate files** also writes individual figures into a
``<base>_separated/`` folder:

* **Imitate NCBI-Web Plot** — one file per query.
* **Alignment View** — one file per query-target pair.
* **Dot-plot** — one file per hit subplot of the first query.
* **Pileup Graph** — one file per query.

The merged figures are still saved for every selected format. Only the merged
figure is opened in the system viewer.

The figures are new matplotlib renderings, not the jigplot figures TBtools
draws, so they are not pixel-identical, but they show the same information.
PNG is written at 150 dpi; SVG and PDF are vector outputs. Alignment View
retains the old text renderer as an internal helper, but the page produces a
figure.

A quick use case: run **BLAST → BLASTXML to Table** first to confirm the XML is
readable, then visualise the same file to inspect a hit.
