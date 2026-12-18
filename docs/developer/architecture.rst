Architecture
============

GNtools is a Python package (installed as ``gntools``) on top of GTK 4 and
libadwaita, built with Meson and shipped with a GResource bundle for the UI
files. The code is organised in four layers.

1. Application shell
--------------------

``src/main.py`` defines ``GntoolsApplication`` (an ``Adw.Application``) with the
window, sidebar model, search, tabs and application actions. ``src/window.py``
and ``src/window.ui`` define the main window as an ``AdwApplicationWindow`` with
an ``AdwToolbarView``; the sidebar is generated from the nested dict in
``src/menu_structure.py``.

The shell owns only cross-cutting concerns: tab management, keyboard
shortcuts, the sidebar/panel toggles, and the About/Shortcuts dialogs.

2. Page loading
---------------

``src/page_loader.py`` maps a menu path to a ``.ui`` file, loads it with
``Gtk.Builder``, wraps it in a scroller, and instantiates the matching
controller. It is the only place that knows which module implements which menu
entry. See :doc:`page-loader`.

3. Controllers
--------------

Every tool has a controller class that binds widgets, validates input, runs the
work and writes results. Most recent controllers subclass
``gntools.tools.gxf_page_base.GxfPageController``, which provides the
Result/Log text views, the Run button state, a progress pulse and a
``run_in_background(worker, done)`` helper. Controllers import GTK at module
level (after ``gi.require_version``), so pure logic must live in separate
functions or module-level helpers that can be imported without a running app.

4. Tool logic and shared helpers
--------------------------------

The heavy lifting is plain Python: parsers, formatters and algorithms live in
module-level functions and small classes under ``src/tools/``. This is what the
API reference documents and what tests exercise. Shared helpers (FASTA parsing,
GFF3/GTF I/O, BLAST XML parsing, OBO handling, file choosers) are described in
:doc:`helpers`.

Threading model
---------------

* Blocking work (BLAST, DIAMOND, HTTP, large file processing) runs in a
  background thread started by the controller.
* Results are handed back to the GTK main loop with ``GLib.idle_add``.
* The progress bar is pulsed with a ``GLib.timeout_add`` timer and the Run
  button is disabled while a job is active.
* Widgets must only be touched from the main thread.

Application metadata and resources
----------------------------------

* ``src/app_info.py`` is the single source of truth for the application ID,
  name, version, authors, website and license.
* UI files are compiled into ``gntools.gresource``; the application registers
  it on startup. ``PageLoader`` reads pages from the resource bundle by
  default.
* Desktop entry, AppStream metadata, GSettings schema and the D-Bus service
  file are generated from ``data/`` templates by Meson.

External dependencies
---------------------

External programs (BLAST+, DIAMOND, seqkit, MAFFT, modeltest-ng, RAxML-NG) are
invoked with ``subprocess`` and reported as missing through clear log messages.
HTTP access is limited to NCBI E-utilities, the NCBI BLAST URL API and the KEGG
REST API, all through ``urllib``.
