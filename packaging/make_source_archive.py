#!/usr/bin/env python3
"""Create the fresh/source tarball from the current worktree."""

import argparse
import re
import subprocess
import sys
import tarfile
from pathlib import Path

EXCLUDED_PREFIXES = (
    ".git/", ".pkg_tools/", ".build-tools/", ".build-env/", ".smoke/",
    "build/", "dist/", "tb_tools/", "docs/_build/",
)
EXCLUDED_SUFFIXES = (".pyc", ".pyo", ".tmp", "~")


def read_version(root):
    match = re.search(
        r"version:\s*'([^']+)'", (root / "meson.build").read_text(
            encoding="utf-8"
        )
    )
    if not match:
        raise SystemExit("Could not find the project version in meson.build")
    return match.group(1)


def source_files(root):
    output = subprocess.check_output(
        ["git", "ls-files", "-co", "--exclude-standard"],
        cwd=root, text=True,
    )
    for line in output.splitlines():
        rel = line.strip()
        if not rel or rel.startswith(EXCLUDED_PREFIXES):
            continue
        if rel.endswith(EXCLUDED_SUFFIXES) or "__pycache__" in rel:
            continue
        path = root / rel
        if path.is_file() and not path.is_symlink():
            yield rel, path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", default=".")
    parser.add_argument("--output-dir", default="dist")
    args = parser.parse_args()
    root = Path(args.source).resolve()
    version = read_version(root)
    out_dir = (root / args.output_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"gntools-{version}-source.tar.gz"
    top = f"gntools-{version}"
    count = 0
    with tarfile.open(out_path, "w:gz", compresslevel=6) as archive:
        for rel, path in source_files(root):
            archive.add(path, arcname=f"{top}/{rel}", recursive=False)
            count += 1
    print(f"Wrote {out_path} ({count} files)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
