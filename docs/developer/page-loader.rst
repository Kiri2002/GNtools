Page loading
============

``src/page_loader.py`` is the bridge between the menu and the code. It is the
single place where a menu title is associated with a UI file and a controller.

How a page is resolved
----------------------

For a menu path, e.g. ``("Sequence Toolkit", "GXF3/GTF Manipulate")`` and the
title ``"GXF Fix"``, the loader builds the UI path

.. code-block:: text

   src/ui/pages/sequence_toolkit/gxf3_gtf_manipulate/gxf_fix.ui

Rules:

* every path segment and the title become ``snake_case``;
* the file name is the title in ``snake_case``;
* pages are normally read from the registered GResource bundle, with a
  filesystem fallback during development.

After ``Gtk.Builder`` loads the file, the loader:

1. takes ``#page_root``; a missing root is a hard error;
2. overwrites ``#page_title`` with the menu title and ``#page_description``
   with the joined menu path;
3. makes all labels and text views selectable;
4. wraps the root in a vertical ``Gtk.ScrolledWindow`` and finds the Result/Log
   notebook (the nearest ``Gtk.Notebook`` ancestor of ``#result_textview``);
5. clears any fixed ``height-request`` on that notebook and makes it
   ``vexpand``;
6. instantiates the controller selected by the exact menu title and stores it
   as ``page.controller``;
7. caches the loaded page under its menu key.

The object returned by ``PageLoader.load()`` is the page root inside the
scroller; the widget appended to the main notebook is the scroller wrapper,
exposed as ``page._page_scroller`` (with ``_page_root`` and
``_result_notebook`` attributes). ``PageLoader.open_in_notebook()`` uses that
wrapper.

Controller dispatch
-------------------

Controllers are selected by an ``if``/``elif`` chain on the exact title:

.. code-block:: python

   elif title == "GXF Fix":
       from gntools.tools.gxf_fix import GxfFixController

       page.controller = GxfFixController(builder, page, self.app_window)

Add a branch when you implement a new page; keep the imports inside the branch
so pages load lazily. Controllers receive ``(builder, page_root, window)``,
where ``window`` is the main ``AdwApplicationWindow`` used for file dialogs.

Error handling
--------------

* A missing UI file falls back to an inline error page and prints the path.
* A UI parse error prints a traceback and shows the parse error in the page.
* A controller exception while loading is printed with
  ``[PageLoader Error] ...`` and the raw traceback; do not suppress these
  messages, they are the first debugging aid for users.

Result/Log notebook
-------------------

Pages must contain a ``GtkNotebook`` with ``#result_textview`` in its first
page and ``#log_textview`` in its second page. The loader detects the notebook
through ``result_textview``; a page without it loads but the header panel
toggle is disabled for that page.
