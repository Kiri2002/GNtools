# GNtools documentation

Two Sphinx sites are built from this directory:

| Site | Sources | Output |
|---|---|---|
| User guide | `user/` | `_build/user/index.html` |
| Developer guide | `developer/` | `_build/developer/index.html` |

Build both with:

```bash
cd docs
make html
```

Sphinx 7 or newer is required (`python-sphinx` on Arch, `python3-sphinx` on
Debian). No extra theme package is needed; the built-in *alabaster* theme is
used. Install `python-furo` and set `html_theme = "furo"` in both `conf.py`
files if you prefer a modern theme.

The API index (`developer/api/index.rst`) is generated from the modules in
`src/tools/`; regenerate it after adding or renaming a tool module:

```bash
cd docs && python3 update_api_index.py
```
