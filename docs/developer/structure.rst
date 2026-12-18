Project structure
=================

.. code-block:: text

   GNtools/
   ├── meson.build                  # root Meson project
   ├── README.md, AGENTS.md         # overview and agent guide
   ├── AUTHORS, COPYING, NEWS
   ├── io.github.Kiri2002.GNtools.json   # Flatpak manifest
   ├── assets/                      # README assets
   ├── data/
   │   ├── *.desktop.in, *.metainfo.xml.in, *.gschema.xml, *.service.in
   │   ├── meson.build
   │   └── icons/
   ├── po/                          # gettext scaffold
   ├── docs/
   │   ├── user/                    # this repository's user guide sources
   │   ├── developer/               # developer guide sources
   │   └── Makefile
   └── src/
       ├── main.py                  # Adw.Application, actions, sidebar, tabs
       ├── window.py, window.ui     # main window
       ├── page_loader.py           # menu path -> .ui + controller
       ├── menu_structure.py        # sidebar tree definition
       ├── app_info.py, config.py   # metadata and settings
       ├── shortcuts-dialog.ui, style.css
       ├── gntools.gresource.xml, gntools.in, meson.build
       ├── ui/
       │   ├── pages/…              # one .ui per menu leaf
       │   └── widgets/             # reusable widget templates
       └── tools/
           ├── widgets.py           # file chooser / dialog helpers
           ├── gxf_page_base.py     # GxfPageController base class
           ├── fasta_*.py, id_*.py, sequence_*.py, ssrminer.py,
           │   merge_and_split.py, fasta_window_stat.py
           ├── ncbi_*.py, bulk_ncbi_*.py, genbank_to_fasta.py
           ├── orf_utils.py, complete_*.py, six_frame_translate.py,
           │   batch_translate_cds_to_protein.py
           ├── primer_check.py
           ├── gxf_*.py, gene_family_structure.py
           ├── blast_zone.py, blast_wrappers.py, blast_extra.py,
           │   blast_anno.py, blast_xml_tables.py, blast_xml_plots.py,
           │   blast_remote.py, genome_walking.py
           ├── go_*.py, simple_enrich.py, enrichment_bar_plot.py,
           │   eggnog_helper.py, kegg_enrichment.py, kegg_map.py
           └── tree_visualizer.py, tree_builder.py

Module groups
-------------

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Prefix / group
     - Responsibility
   * - ``main``, ``window``, ``page_loader``, ``menu_structure``
     - Application shell, navigation and page loading.
   * - ``app_info``, ``config``
     - Shared metadata and persisted settings.
   * - ``fasta_*``, ``id_*``, ``sequence_*``
     - FASTA reading, ID manipulation, formatting and statistics.
   * - ``ncbi_*``, ``bulk_ncbi_*``, ``genbank_to_fasta``
     - Sequence retrieval through NCBI E-utilities.
   * - ``orf_utils``, ``complete_*``, ``six_frame_translate``,
       ``batch_translate_cds_to_protein``
     - ORF prediction and translation.
   * - ``gxf_*``
     - GFF3/GTF parsing, repair, comparison and extraction.
   * - ``blast_*``, ``genome_walking``, ``gene_family_structure``
     - BLAST wrappers, XML conversion/visualisation, walking and family
       analysis.
   * - ``go_*``, ``simple_enrich``, ``enrichment_bar_plot``
     - GO parsing, enrichment, level analysis and table plotting.
   * - ``eggnog_helper``, ``kegg_enrichment``, ``kegg_map``
     - eggNOG and KEGG helpers.
   * - ``widgets``, ``gxf_page_base``, ``gxf_io``, ``tree_*``
     - Shared infrastructure.

Naming conventions
------------------

* Tool modules are named after the tool in ``snake_case``; related tools share
  a module (``blast_wrappers.py``, ``blast_xml_plots.py``,
  ``blast_anno.py``).
* UI files mirror the menu path under ``src/ui/pages/`` and are named after the
  menu title in ``snake_case``.
* Controller classes end in ``Controller`` and are referenced by exact menu
  title in ``page_loader.py``.
* Log prefixes are short tag-like strings in square brackets, e.g.
  ``[GXFReBuild]`` or ``[GOEnrich]``.
