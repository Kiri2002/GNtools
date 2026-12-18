Controllers
===========

Most tool pages share ``GxfPageController``. It is small on purpose: it binds
the standard widgets, manages the Run-button state and the progress pulse, and
runs the worker in a thread. Everything else belongs to the subclass.

.. autoclass:: gntools.tools.gxf_page_base.GxfPageController
   :members:
   :no-index:

Minimal controller
------------------

.. code-block:: python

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
               self._append_log("[MyTool] Error: no input file.")
               return

           def done(result, error):
               if error is not None:
                   self._append_log(f"[MyTool] Error: {error}")
                   self._set_result(f"# My Tool\n\nError:\n{error}\n")
                   return
               self._set_result(str(result))

           self.run_in_background(lambda: my_tool(path), done)

File chooser helper
-------------------

.. autofunction:: gntools.tools.widgets.bind_file_chooser
   :no-index:

Older pages
-----------

Some older controllers predate ``GxfPageController`` and manage the progress
pulse and threads themselves. New code should use the base class; do not
refactor old pages unless the task requires it.
