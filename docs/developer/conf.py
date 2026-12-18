"""Sphinx configuration for the GNtools developer guide."""

import os
import sys
import types
from pathlib import Path

HERE = Path(__file__).resolve().parent
DOCS = HERE.parent
SRC = DOCS.parent / "src"

sys.path.insert(0, str(DOCS))
sys.path.insert(0, str(SRC))

# SRChas the package layout of the installed ``gntools`` package, but its
# directory is called ``src``. Register an alias so autodoc can import
# ``gntools.tools.<module>`` straight from the source tree.
if "gntools" not in sys.modules:
    package = types.ModuleType("gntools")
    package.__path__ = [str(SRC)]
    sys.modules["gntools"] = package

# matplotlib writes its cache to the first writable location it finds.
os.environ.setdefault("MPLCONFIGDIR", "/tmp/gntools-sphinx-mpl")

from _shared.conf_base import apply_common  # noqa: E402

project = "GNtools Developer Guide"
apply_common(globals())
extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
]
autosummary_generate = True
autodoc_member_order = "bysource"
autodoc_default_options = {
    "members": True,
    "undoc-members": False,
    "show-inheritance": True,
}
napoleon_google_docstring = True
napoleon_numpy_docstring = False
html_title = "GNtools Developer Guide"
html_short_title = "Developer Guide"
html_sidebars = {
    "**": ["about.html", "navigation.html", "relations.html", "searchbox.html"]
}
