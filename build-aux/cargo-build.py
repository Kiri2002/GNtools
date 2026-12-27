#!/usr/bin/env python3
"""Build the Cargo crate for Meson without relying on shell syntax."""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cargo", required=True)
    parser.add_argument("--manifest-path", required=True)
    parser.add_argument("--target-dir", required=True)
    parser.add_argument("--target", required=True)
    parser.add_argument("--profile", choices=["debug", "release"], required=True)
    parser.add_argument("--cargo-home", required=True)
    parser.add_argument("--pkgdatadir", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    command = [
        args.cargo,
        "build",
        "--manifest-path",
        args.manifest_path,
        "--target-dir",
        args.target_dir,
    ]
    if args.profile == "release":
        command.append("--release")

    environment = os.environ.copy()
    environment["CARGO_HOME"] = args.cargo_home
    environment["GNTOOLS_PKGDATADIR"] = args.pkgdatadir
    subprocess.run(command, env=environment, check=True)

    source = Path(args.target_dir) / args.profile / args.target
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, output)
    return 0


if __name__ == "__main__":
    sys.exit(main())
