#!/usr/bin/env python3
"""Install GNtools application files into a relocatable conda environment."""

import argparse
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

IGNORE = shutil.ignore_patterns(
    "__pycache__", "*.pyc", "*.pyo", "meson.build",
    "gntools.in", "gntools.gresource", "gntools.gresource.xml",
)


def read_version(source):
    match = re.search(
        r"version:\s*'([^']+)'", (source / "meson.build").read_text(
            encoding="utf-8"
        )
    )
    if not match:
        raise SystemExit("Could not find the project version in meson.build")
    return match.group(1)


def find_compiler(prefix):
    candidates = [
        prefix / "bin" / "glib-compile-resources",
        prefix / "Library" / "bin" / "glib-compile-resources.exe",
        prefix / "Library" / "bin" / "glib-compile-resources",
        shutil.which("glib-compile-resources"),
    ]
    for candidate in candidates:
        if candidate and Path(candidate).is_file():
            return str(candidate)
    return None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--prefix", required=True, help="Conda environment prefix")
    parser.add_argument("--source", default=".", help="GNtools source checkout")
    parser.add_argument("--version", default="")
    args = parser.parse_args()

    source = Path(args.source).resolve()
    prefix = Path(args.prefix).resolve()
    version = args.version or read_version(source)
    platform_windows = os.name == "nt"
    share = prefix / "share"
    pkgdata = share / "gntools"
    package_dir = pkgdata / "gntools"

    if package_dir.exists():
        shutil.rmtree(package_dir)
    shutil.copytree(source / "src", package_dir, ignore=IGNORE)

    compiler = find_compiler(prefix)
    gresource_target = pkgdata / "gntools.gresource"
    if compiler:
        subprocess.run(
            [
                compiler,
                "--sourcedir", str(source / "src"),
                "--target", str(gresource_target),
                str(source / "src" / "gntools.gresource.xml"),
            ],
            check=True,
        )
        print(f"Compiled gresource with {compiler}")
    else:
        fallback = source / "src" / "gntools.gresource"
        if not fallback.is_file():
            raise SystemExit(
                "glib-compile-resources was not found and no precompiled "
                "src/gntools.gresource exists."
            )
        shutil.copy2(fallback, gresource_target)
        print("Warning: glib-compile-resources missing; used precompiled resource")

    (pkgdata / "VERSION").write_text(version + "\n", encoding="utf-8")

    # Icons and license.
    icon_root = source / "data" / "icons"
    if icon_root.is_dir():
        shutil.copytree(
            icon_root, share / "icons",
            dirs_exist_ok=True,
            ignore=shutil.ignore_patterns("meson.build"),
        )
    license_file = source / "COPYING"
    if license_file.is_file():
        shutil.copy2(license_file, pkgdata / "COPYING")
    readme_file = source / "README.md"
    if readme_file.is_file():
        shutil.copy2(readme_file, pkgdata / "README.md")

    launchers = source / "packaging" / "launchers"
    if platform_windows:
        (prefix / "Scripts").mkdir(parents=True, exist_ok=True)
        shutil.copy2(launchers / "gntools.bat", prefix / "gntools.bat")
        shutil.copy2(
            launchers / "gntools-launcher.py",
            prefix / "Scripts" / "gntools-launcher.py",
        )
        print(f"Windows launcher: {prefix / 'gntools.bat'}")
    else:
        (prefix / "bin").mkdir(parents=True, exist_ok=True)
        target = prefix / "bin" / "gntools"
        shutil.copy2(launchers / "gntools", target)
        target.chmod(0o755)
        py_target = prefix / "bin" / "gntools-launcher.py"
        shutil.copy2(launchers / "gntools-launcher.py", py_target)
        py_target.chmod(0o755)
        print(f"Unix launcher: {target}")

    print(f"Installed GNtools {version} into {prefix}")


if __name__ == "__main__":
    main()
