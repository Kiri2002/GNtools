The GNtools window
==================

Layout
------

The main window has a header bar, a tool sidebar on the left and a tabbed work
area on the right. Each tool you open becomes a tab; tabs can be closed and
restored.

* Use the sidebar tree to browse the menu, or type into the search box in the
  header to filter tools by name and path.
* Click a tool in the sidebar to open it in a new tab (or switch to its tab if
  it is already open).
* The sidebar can be hidden and shown; the hidden state is remembered while
  you switch pages.

Keyboard shortcuts
------------------

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Shortcut
     - Action
   * - ``Ctrl+W``
     - Close the current tab
   * - ``Ctrl+Shift+T``
     - Restore the last closed tab
   * - ``Ctrl+B``
     - Show or hide the sidebar
   * - ``Ctrl+J``
     - Show or hide the Result / Log panel of the current page
   * - ``Ctrl+Q``
     - Quit GNtools

**Main Menu → Keyboard Shortcuts** opens the same reference inside the
application. **Main Menu → About GNtools** shows the version, authors,
license and project website.

Anatomy of a tool page
----------------------

Tool pages share the same layout:

* one or more input groups (files, text areas, option fields);
* a **Run** button and a progress bar;
* a **Result** tab and a **Log** tab at the bottom.

Behaviour common to all pages:

* **File inputs** have a ``...`` browse button and most accept drag & drop.
  You can also drop a file directly on an entry.
* **Output paths are usually optional.** When an output file is left blank the
  result is shown in the **Result** tab instead. Output entries also accept a
  directory, in which case a file name is derived from the input name.
* **The Run button is disabled while a job is running** and re-enabled when it
  finishes; the progress bar pulses for the duration.
* **The Log tab records every step**, including skipped records and warnings.
  When something goes wrong, read the Log first — the error is printed there
  and the page keeps working.
* **Large text previews are capped** (at most 1,000,000 characters, often
  less). Set an output file to save a large result in full.
* Long pages scroll; the window itself keeps its normal size.

Result file locations
---------------------

If you leave an output empty, GNtools either shows the result in the Result tab
or writes a default file next to the input or in your home directory. The Log
always prints the full path of every file written, so check the last Log line.

Options and settings
--------------------

Some pages provide an **Options** button (for example the NCBI fetch tools) for
shared settings such as an NCBI e-mail address or API key. Values are stored in
``~/.config/tbtools/config.json``; see :doc:`configuration`.
