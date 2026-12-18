Adding a new tool
=================

This chapter walks through a new tool from menu entry to verified page.

1. Menu entry
-------------

Add the tool to ``src/menu_structure.py`` under the right submenu. The tree is
a dict of ``name -> children``; leaves are ``None`` (or a title string,
depending on the branch you are editing — follow the surrounding entries).

The exact title you write there is used for the page file name, the window
title and the controller dispatch, so keep it stable.

2. UI page
----------

Create ``src/ui/pages/<menu path>/<snake_case title>.ui``. The minimal skeleton:

.. code-block:: xml

   <?xml version="1.0" encoding="UTF-8"?>
   <interface>
     <requires lib="gtk" version="4.10"/>
     <object class="GtkBox" id="page_root">
       <property name="orientation">vertical</property>
       <property name="spacing">12</property>
       <property name="margin-top">16</property>
       <child>
         <object class="GtkLabel" id="page_title">
           <property name="label">My Tool</property>
           <property name="xalign">0</property>
         </object>
       </child>
       <child>
         <object class="GtkLabel" id="page_description">
           <property name="label">What the tool does.</property>
           <property name="xalign">0</property>
           <property name="wrap">true</property>
         </object>
       </child>
       <!-- input frames here -->
       <child>
         <object class="GtkBox">
           <property name="orientation">horizontal</property>
           <property name="spacing">8</property>
           <child>
             <object class="GtkButton" id="run_button">
               <property name="label">Run</property>
               <style><class name="suggested-action"/></style>
             </object>
           </child>
           <child>
             <object class="GtkProgressBar" id="progress_bar">
               <property name="valign">center</property>
               <property name="hexpand">true</property>
               <property name="show-text">false</property>
             </object>
           </child>
         </object>
       </child>
       <!-- Result/Log notebook here -->
     </object>
   </interface>

Escape ``<``, ``>`` and ``&`` inside text properties; XML errors break page
loading. Validate the file:

.. code-block:: bash

   python3 -c "import xml.etree.ElementTree as ET; ET.parse('page.ui')"

3. Tool logic
-------------

Put the algorithm in plain functions in ``src/tools/<name>.py`` at module
level. Keep GUI code at the bottom of the file, after the logic:

.. code-block:: python

   def my_tool(input_path, output_path, option=1, log=None):
       """Do the work; return a result dict."""
       if log is None:
           log = lambda message: None
       ...

   # ==================== GTK page controller ====================

   import gi
   gi.require_version("Gtk", "4.0")
   from gi.repository import Gtk

   from gntools.tools.gxf_page_base import GxfPageController
   from gntools.tools.widgets import bind_file_chooser

   class MyToolController(GxfPageController):
       def setup(self):
           self.input_entry = self.builder.get_object("input_entry")
           self.input_btn = self.builder.get_object("input_btn")
           bind_file_chooser(self.input_btn, self.input_entry, self.window,
                             mode="open", title="Select Input")
           self.run_btn.connect("clicked", self._on_run_clicked)

       def _on_run_clicked(self, _button):
           path = self.input_entry.get_text().strip()
           if not path:
               self._append_log("[MyTool] Error: select an input file.")
               return

           def done(result, error):
               if error is not None:
                   self._append_log(f"[MyTool] Error: {error}")
                   return
               self._set_result(str(result))

           self.run_in_background(
               lambda: my_tool(path, None, log=self._append_log), done
           )

4. Controller dispatch
----------------------

Add the branch to ``src/page_loader.py`` and import the controller lazily:

.. code-block:: python

   elif title == "My Tool":
       from gntools.tools.my_tool import MyToolController

       page.controller = MyToolController(builder, page, self.app_window)

5. Conventions checklist
------------------------

* Root vbox ``page_root``; ``page_title`` and ``page_description`` labels.
* Inputs in ``GtkFrame`` groups; ``...`` browse buttons bound with
  ``bind_file_chooser``; entries ``hexpand``.
* Run button labelled **Run** with ``suggested-action``; progress bar
  ``valign=center``.
* Bottom notebook: **Result** first, **Log** second, with
  ``result_textview`` / ``log_textview``.
* File drag & drop on entries where it makes sense.
* Output paths optional; derive a name or show the result in the tab.
* Log every step with a ``[ToolName]`` prefix; validate before running.
* Never block the GTK main thread.

6. Documentation
----------------

Add the tool to ``README.md`` (one-line summary), to the user guide page for
its group (``docs/user/tools/``), and to ``AGENTS.md`` in the implemented-tool
list. If the module is new, regenerate the API index:

.. code-block:: bash

   cd docs && python3 update_api_index.py

7. Verification
---------------

Follow :doc:`verification`: compile the file, load the page headlessly, drive
the Run button with a fixture and compare the output with the reference
implementation when there is one.
