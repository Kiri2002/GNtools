Configuration and data
======================

Configuration directory
-----------------------

GNtools stores its settings in ``~/.config/tbtools/`` (the directory keeps the
earlier TBtools name for compatibility):

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Path
     - Content
   * - ``config.json``
     - Settings: ``blast_db_dir``, ``last_dir``, ``ncbi_email``,
       ``ncbi_api_key``, ``smart_max_records`` and ``raxml_threads``.
   * - ``blast_dbs/``
     - Default BLAST database directory.
   * - ``blast_dbs/db_groups.json``
     - Groups shown in Blast Zone.

Optional NCBI settings
----------------------

The NCBI fetch pages have an **Options** button. Setting an e-mail address is
polite for large jobs; an API key raises the NCBI request limit. Both values
are shared by all NCBI pages:

* ``ncbi_email`` — contact address sent with E-utilities requests.
* ``ncbi_api_key`` — NCBI API key.
* ``smart_max_records`` — how many linked records Smart Mixed-ID Fetch may
  download per input ID (default 10).

Output path rules
-----------------

* Leave an output entry **empty** to show the result in the **Result** tab.
* Point an output entry at a **directory** to get a derived name such as
  ``<dir>/<input_stem>.rebuilt.gff3``.
* Some tools use a fixed default name when nothing is given (for example
  ``GOanotationForBinGO.txt`` or ``KEGG.<organism>.enrichment.xls`` in your
  home directory). The Log always prints the path that was written.

Network access
--------------

Only the network-dependent tools contact the internet:

* NCBI fetch tools use the E-utilities REST API over HTTPS;
* Remote BLAST uses the NCBI BLAST URL API;
* KEGG Enrichment and KEGG Pathway Map download from the KEGG REST API.

Everything else runs locally. If a request fails, the error is shown in the Log
and the page remains usable.

Text preview limit
------------------

Text results larger than the preview limit (up to 1,000,000 characters) are
truncated in the Result tab with a note. Set an output file to keep the full
result.

Data safety
-----------

GNtools never modifies your input files. Outputs are written to the paths you
choose; Blast Zone adds database files next to its own database directory.
