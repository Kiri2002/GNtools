Verification and testing
========================

There is no automated application test suite. ``meson test`` validates the
packaging metadata (desktop entry, AppStream, GSettings schema); UI and tool
behaviour are verified manually with headless GTK harnesses and, for ports,
against TBtools.

Packaging tests
---------------

.. code-block:: bash

   meson test -C build        # must report 3/3

Static checks
-------------

.. code-block:: bash

   python3 -m py_compile src/tools/my_tool.py src/page_loader.py

If the project has ``ruff`` or ``flake8`` available, run it on the touched
files. Imports must stay sorted in the project style (standard library, blank,
third-party, blank, ``gntools``).

Headless page test
------------------

A typical harness (run from the repository root, deleted afterwards):

.. code-block:: python

   import os, sys
   sys.path.insert(0, os.path.abspath(".tmp_pkgroot"))
   import gi
   gi.require_version("Gtk", "4.0")
   gi.require_version("Adw", "1")
   from gi.repository import Gtk, Adw, GLib
   Gtk.init()
   Adw.init()

   from gntools.tools.my_tool import MyToolController

   builder = Gtk.Builder()
   builder.add_from_file("src/ui/pages/.../my_tool.ui")
   root = builder.get_object("page_root")
   window = Gtk.Window()
   window.set_child(root)
   controller = MyToolController(builder, root, window)

   loop = GLib.MainLoop()

   def start():
       builder.get_object("input_entry").set_text("fixture.fa")
       builder.get_object("run_button").emit("clicked")
       GLib.timeout_add(30000, finish)
       return False

   def finish():
       # inspect output files and the Result/Log text views
       loop.quit()
       return False

   GLib.timeout_add(200, start)
   loop.run()

Stage the package first:

.. code-block:: bash

   mkdir .tmp_pkgroot && ln -s ../src .tmp_pkgroot/gntools

Also load the page through the real loader to catch dispatch mistakes:

.. code-block:: python

   from pathlib import Path
   from gntools.page_loader import PageLoader
   loader = PageLoader(Path("src/ui/pages"), None)
   page = loader.load(("Sequence Toolkit", "Fasta Tools"), "Fasta Stats")
   print(type(page.controller).__name__)

Visual checks of the layout use ``Gtk.WidgetPaintable`` and ``Gtk.Snapshot``;
save the PNG inside the workspace, inspect it, and delete it afterwards.

Parity checks against TBtools
-----------------------------

These checks remain useful diagnostics, especially for the Python app. For the
Rust port, functional correctness is the requirement and byte-for-byte parity
with Python/TBtools is not required; see ``rust/README.md``. Where parity is
useful, the workflow for the ported tools is:

1. Write a small fixture (and, where useful, a second one with edge cases).
2. Run the decompiled TBtools class through a tiny Java driver compiled against
   the local jar:

   .. code-block:: java

      BatchGffReconstructor b = new BatchGffReconstructor();
      b.setInMRNA(new File(args[0]));
      b.setInDNA(new File(args[1]));
      b.setOutGff3(new File(args[2]));
      b.setOutNoGoodIDFile(new File(args[3]));
      b.process();

   .. code-block:: bash

      javac -cp tb_tools/TBtools_win64_portable.2.570/TBtools_JRE1.6.jar:. Driver.java
      java -cp tb_tools/TBtools_win64_portable.2.570/TBtools_JRE1.6.jar:. Driver in1 in2 out1 out2

3. Run the GNtools function on the same fixture.
4. Diff the outputs byte for byte. Normalise only what is inherently variable
   (timestamps, random temp names, HashMap iteration order) and document the
   tolerance in the tool description.
5. Keep the fixture small; put temporary directories under the workspace and
   delete them before handing off.

Reference sources live in `/home/kiri/Develop/TBtools-reverse/decompiled/`.
Do not unpack or decompile the jar again.

Documentation build
-------------------

.. code-block:: bash

   cd docs
   make html          # user/ and developer/ into docs/_build/
   make update-api    # refresh the generated API index

Fix every warning in the build log; broken references and malformed tables are
reported there.

Clean-up checklist
------------------

Before handing a change off:

* remove ``.tmp_*`` directories, symlinks, screenshots and test fixtures;
* remove ``__pycache__`` folders created by the harness;
* run ``git status`` and confirm only intended files changed;
* for a new tool, update ``README.md``, the user guide, ``AGENTS.md`` and the
  API index.
