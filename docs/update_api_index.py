#!/usr/bin/env python3
"""Regenerate docs/developer/api/index.rst from the modules in src/."""

from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SRC = ROOT / "src"
OUT = HERE / "developer" / "api" / "index.rst"

CORE = ["app_info.py", "config.py", "page_loader.py", "menu_structure.py"]


def tools_modules():
    tools_dir = SRC / "tools"
    return sorted(
        "gntools.tools." + path.stem
        for path in tools_dir.glob("*.py")
        if not path.name.startswith("_")
    )


def main():
    modules = [f"gntools.{Path(name).stem}" for name in CORE]
    tools = tools_modules()
    entries = "\n".join(f"   {module}" for module in modules)
    tool_entries = "\n".join(f"   {module}" for module in tools)
    text = f"""API reference
=============

Generated module reference. Every module listed here is imported from the
source tree by Sphinx; see :doc:`../architecture` and :doc:`../helpers` for the
prose overview.

Regenerate this index with ``python3 update_api_index.py`` (run from ``docs/``)
after adding or renaming a module.

Application modules
-------------------

.. autosummary::
   :toctree: generated
   :nosignatures:

{entries}

Tool modules
------------

.. autosummary::
   :toctree: generated
   :nosignatures:

{tool_entries}
"""
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(text, encoding="utf-8")
    print(f"Wrote {OUT.relative_to(ROOT)} ({len(modules) + len(tools)} modules)")


if __name__ == "__main__":
    main()
