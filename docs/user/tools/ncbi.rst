NCBI sequence fetching
======================

These tools download sequences through the NCBI E-utilities REST API over
HTTPS. No ``edirect`` or ``ncbi-datasets-cli`` installation is required, and
all tools share the optional e-mail / API-key settings described in
:doc:`../configuration`.

.. list-table::
   :header-rows: 1
   :widths: 26 30 44

   * - Tool
     - Inputs
     - What it does
   * - **NCBI Sequence Download (Basic)**
     - ID list (max 100), format
     - Downloads GI numbers or nucleotide accessions from ``nuccore`` as FASTA
       or GenBank.
   * - **Bulk NCBI Sequence Download (Advanced)**
     - ID list, sequence type, format
     - Same, without the query limit; supports ``nuccore`` and ``protein``
       (protein GenBank uses GenPept records) and a *Greedy Mode* that retries
       the ID as a free-text search.
   * - **NCBI Smart Mixed-ID Fetch (Detect+Convert)**
     - Mixed ID list, target DB, format
     - Detects the ID type, resolves it to the target database and writes the
       sequences plus a report and audit file.
   * - **GenBank to Fasta**
     - GenBank/GenPept file or pasted text
     - Converts flat files to FASTA with record ID + definition headers and
       sequences wrapped at 60 characters. FASTA input passes through.

Smart mixed-ID fetch
--------------------

The detector recognises:

* RefSeq nucleotide accessions (``NM_``, ``NR_``, ``NC_``, ``NG_``, ``NT_``,
  ``NW_``, ``NZ_``, ``XM_``, ``XR_``, ``AC_``);
* RefSeq protein accessions (``NP_``, ``XP_``, ``WP_``, ``YP_``, ``AP_``);
* generic accessions, ``GeneID:<n>``, ``gi:<n>`` and plain numeric GI values;
* free text (used as a query).

IDs are resolved with ESearch/ELink to the chosen *Target DB* (``protein`` by
default, or ``nuccore``). The page writes three files to the output directory:

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - File
     - Content
   * - ``smart_fetch.fa`` (or ``.gb``)
     - Fetched sequences in the chosen format.
   * - ``smart_fetch_report.tsv``
     - Nine columns per input ID: input ID, detected type, source DB, target
       DB, target UIDs, fetched IDs, record count, status and message.
   * - ``smart_fetch_audit.txt``
     - Human-readable log of how each ID was resolved.

The number of linked records fetched per ID is bounded by
``smart_max_records`` (default 10), configured in the Options dialog.
