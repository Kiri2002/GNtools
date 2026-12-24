#!/usr/bin/env python3
"""Relocatable launcher for the portable GNtools builds."""

import signal
import sys
from pathlib import Path


def main():
    root = Path(__file__).resolve().parents[1]
    pkgdata = root / "share" / "gntools"
    sys.path.insert(1, str(pkgdata))
    version_file = pkgdata / "VERSION"
    try:
        version = version_file.read_text(encoding="utf-8").strip()
    except OSError:
        version = "0.1.0"
    try:
        signal.signal(signal.SIGINT, signal.SIG_DFL)
    except (AttributeError, ValueError):
        pass
    import gi
    gi.require_version("Gtk", "4.0")
    gi.require_version("Adw", "1")
    from gi.repository import Gio
    resource = Gio.Resource.load(str(pkgdata / "gntools.gresource"))
    resource._register()
    from gntools import main as app_main
    return app_main.main(version)


if __name__ == "__main__":
    sys.exit(main())
