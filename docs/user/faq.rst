Frequently asked questions
==========================

Where did my output go?
    Read the last line of the **Log** tab; every file written is printed with
    its full path. If you left the output empty, the result is either in the
    **Result** tab or in a default file named in the Log.

The Run button does nothing.
    Check the Log. Most validation errors (empty input, missing file, bad
    regular expression, unknown organism code) disable the run and write a
    message there. If the button stays insensitive, the required input is still
    missing.

“makeblastdb not found” / “diamond not found”.
    The tool needs an external program on ``PATH``. Install BLAST+ or DIAMOND
    and start GNtools from a session where the program is available.

Can I use GNtools offline?
    Everything except the NCBI fetch tools, Remote BLAST, KEGG Enrichment and
    KEGG Pathway Map runs locally.

Where are the settings stored?
    ``~/.config/tbtools/config.json``; BLAST databases live in
    ``~/.config/tbtools/blast_dbs`` by default. See :doc:`configuration`.

Why are my GO p-values slightly different from TBtools?
    GNtools uses stable statistical implementations (or a bit-compatible port
    where it matters). In GO Enrichment, last-digit differences can appear
    because TBtools computes ``1 − CDF`` while GNtools uses a stable survival
    function. Counts, gene lists and row order are identical.

Why are the figures PNG instead of TIFF/SVG?
    TBtools draws jigplot figures in an interactive Swing window. GNtools
    writes matplotlib PNGs so results can be produced headlessly and embedded
    in reports. The information shown is the same.

Does GNtools read TBtools file formats?
    Yes. GFF3/GTF handling, BLAST tables, GO tables, KEGG map folders and the
    eggNOG annotation format follow TBtools conventions; most GXF tools are
    byte-for-byte compatible with TBtools 2.570 output.

Can I open several tools at once?
    Yes, each tool opens in its own tab. ``Ctrl+W`` closes a tab and
    ``Ctrl+Shift+T`` restores the last closed one. Long-running jobs keep
    running while you switch tabs.

Something crashed / a page shows an error.
    Copy the traceback from the terminal or the Log tab and open an issue at
    https://github.com/Kiri2002/GNtools/issues.
