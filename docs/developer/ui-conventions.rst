UI conventions
==============

Every tool page follows the same layout so the application feels consistent and
``PageLoader`` can process it automatically.

Required widgets
----------------

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Widget id
     - Purpose
   * - ``page_root``
     - Root ``GtkBox`` (vertical, spacing 12, margins 16).
   * - ``page_title``
     - Header label, ``title-2`` style; the loader overwrites its text.
   * - ``page_description``
     - ``dim-label`` label; the loader overwrites its text with the menu path.
   * - ``run_button``
     - **Run** button with ``suggested-action``.
   * - ``progress_bar``
     - ``hexpand``, ``show-text=false`` and **``valign=center``**.
   * - ``result_textview`` / ``log_textview``
     - Non-editable monospace text views in a two-page notebook.

Styling rules
-------------

* Group inputs in ``GtkFrame`` elements with inner margins 12 and spacing 8.
* Row layout: label or entry, then a ``...`` browse button; entries are
  ``hexpand``.
* Use tabs (``GtkNotebook``) when a page supports alternative input modes
  (*File Input* / *Paste Input*).
* The result notebook has exactly two pages, **Result** then **Log**; no other
  tab labels, and no fixed ``height-request``.
* Keep the page scrollable; do not force a window height.

XML escaping
------------

GtkBuilder files are XML. Escape text content:

* ``<query_stem>`` must be written as ``&lt;query_stem&gt;``
* ``a & b`` must be written as ``a &amp; b``
* tabs in placeholder text are often shown as ``&lt;TAB&gt;``

An invalid character makes the whole page fail to load, so validate the file
with ``xml.etree.ElementTree`` (or by loading it with ``Gtk.Builder``). The
XML comment ``<!--`` is not allowed inside attributes either.

Inputs and drag & drop
----------------------

* Bind browse buttons with
  ``gntools.tools.widgets.bind_file_chooser(button, entry, window, mode,
  title)``; ``mode`` is ``"open"``, ``"save"`` or ``"folder"``.
* Attach drag & drop with
  ``Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)`` and read
  ``value.get_files()[0].get_path()`` in the callback.
* Accept a directory on output entries and derive
  ``<input_stem>_<tool>.<ext>`` from it.

Outputs
-------

* Keep output paths optional. Blank means “show in the Result tab” or a
  documented default name.
* Never truncate silently: if a preview is capped, add a note telling the user
  to set an output file.
* Write with UTF-8 and ``\n`` newlines.

Text and messages
-----------------

* Log lines are prefixed with a short tool tag, e.g. ``[GXFReBuild]``,
  ``[GOEnrich]`` or ``[KEGGMap]``.
* Validate input before starting and log a clear, actionable error.
* Use the **Log** for progress and warnings; use **Result** for the final
  output or a summary.

Threading
---------

* ``GxfPageController.run_in_background(work, done)`` runs ``work`` in a daemon
  thread and calls ``done(result, error)`` on the GTK main loop.
* Do not touch widgets from the worker thread.
* Guard against double clicks: the base class disables the Run button while
  busy.

Keyboard shortcuts
------------------

The shortcuts dialog is ``src/shortcuts-dialog.ui`` (an
``Adw.ShortcutsDialog``). Accelerators use the angle-bracket form,
e.g. ``<Control>w``. Keep the dialog and the real accelerators in
``src/main.py`` in sync.
