Installation
============

Requirements
------------

* A Linux desktop with GTK 4.10 or newer and libadwaita
  (Wayland or X11; XWayland works as well).
* Python 3.10 or newer with PyGObject (``gi``), GTK 4, Adwaita, Gdk, GLib and
  Gio bindings.
* Python packages: ``matplotlib`` (figures) and ``biopython`` (GenBank
  parsing).
* Optional external command-line programs. They are only needed by the tools
  that call them:

  .. list-table::
     :header-rows: 1
     :widths: 30 70

     * - Program
       - Used by
     * - ``makeblastdb``, ``blastn``, ``blastp``, ``blastx``, ``tblastn``
       - Blast Zone, all BLAST wrappers, GO Annotation, GXF Re-build from
         Sequences, Regions Between Two Genomes, BLAST Query vs Subject
     * - ``diamond``
       - Quick Protein Anno, Quick Gene Family Identification, Reciprocal
         BLAST (optional), Gene Family Gene Structure Error Detect
     * - ``seqkit``, ``mafft``, ``modeltest-ng``, ``raxml-ng``
       - The phylogenetic tree pipeline in Blast Zone
     * - ``blat``
       - BLAT Sequence Alignment
     * - ``xdg-open``
       - Opening the rendered tree image from Blast Zone

Distribution packages
---------------------

Debian / Ubuntu:

.. code-block:: bash

   sudo apt install python3 python3-gi gir1.2-gtk-4.0 gir1.2-adw-1
   python3 -m pip install matplotlib biopython

Arch Linux:

.. code-block:: bash

   sudo pacman -S python-gobject gtk4 libadwaita python-matplotlib python-biopython

Install the external programs with your package manager, conda or bioconda and
make sure they are on ``PATH``.

Build from source
-----------------

GNtools is a GNOME Builder / Meson project with application ID
``io.github.Kiri2002.GNtools``. Open the project directory in GNOME Builder and
press **Run**, or build and install it manually:

.. code-block:: bash

   git clone https://github.com/Kiri2002/GNtools.git
   cd GNtools
   meson setup build --prefix=/usr/local
   meson compile -C build
   sudo meson install -C build
   gntools

For a per-user installation use ``--prefix="$HOME/.local"`` and omit ``sudo``.

The repository also contains the Builder-generated Flatpak manifest
(``io.github.Kiri2002.GNtools.json``) if you prefer a Flatpak build.

Running GNtools
---------------

Start the application from your desktop's application grid or run ``gntools``
in a terminal. GNtools is a single-instance GTK application; starting it again
raises the existing window through D-Bus activation.

The terminal prints ``[GNtools] Window ready (pid …)`` on startup and
``[PageLoader] Loading '<title>' <- <path>`` whenever a tool page is opened.
Controller errors are printed as full tracebacks and are useful when reporting
a bug.
