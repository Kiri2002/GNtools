"""Sphinx configuration for the GNtools user guide."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from _shared.conf_base import apply_common  # noqa: E402

project = "GNtools User Guide"
apply_common(globals())
html_title = "GNtools User Guide"
html_short_title = "User Guide"
html_sidebars = {
    "**": ["about.html", "navigation.html", "relations.html", "searchbox.html"]
}
