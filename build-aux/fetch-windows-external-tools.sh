#!/usr/bin/env bash
# Fetch the native Windows IQ-TREE 3 and TrimAl executables.
#
# Usage: fetch-windows-external-tools.sh [output-directory]
#
# Writes iqtree3.exe, libiomp5md.dll and trimal.exe. The archive versions are
# pinned and checksum-verified; override the URLs and SHA-256 values to update.
# ModelTest-NG and RAxML-NG are intentionally absent because neither project
# publishes an official native Windows build.

set -euo pipefail

out_dir="${1:-dist/windows-tools}"
iqtree_url="${IQTREE_WINDOWS_URL:-https://github.com/iqtree/iqtree3/releases/download/v3.1.4/iqtree-3.1.4-Windows.zip}"
iqtree_sha256="${IQTREE_WINDOWS_SHA256:-bbb59db7157ddb1c0c52af8eef111af2b0396d4bed0268a1735fabfbf902e722}"
trimal_url="${TRIMAL_WINDOWS_URL:-https://github.com/inab/trimal/releases/download/v1.5.1/trimAl_Windows_x86-64.zip}"
trimal_sha256="${TRIMAL_WINDOWS_SHA256:-ee202e46687eb8e58556daa33edce28acb9131550e902a398a04edf1e672a3be}"

mkdir -p -- "$out_dir"
work_dir="$(mktemp -d)"
trap 'rm -rf -- "$work_dir"' EXIT

curl -fsSL --retry 3 --retry-all-errors --retry-delay 2 -o "$work_dir/iqtree.zip" "$iqtree_url"
curl -fsSL --retry 3 --retry-all-errors --retry-delay 2 -o "$work_dir/trimal.zip" "$trimal_url"

python3 - "$work_dir/iqtree.zip" "$out_dir" "$iqtree_sha256" "iqtree3.exe" "libiomp5md.dll" <<'PY'
import hashlib
import sys
import zipfile
from pathlib import Path

archive = Path(sys.argv[1])
out_dir = Path(sys.argv[2])
expected = sys.argv[3].lower()
names = sys.argv[4:]
actual = hashlib.sha256(archive.read_bytes()).hexdigest()
if actual != expected:
    raise SystemExit(
        f"error: checksum mismatch for {archive.name}: expected {expected}, got {actual}"
    )
with zipfile.ZipFile(archive) as bundle:
    entries = bundle.namelist()
    for name in names:
        matches = [
            entry
            for entry in entries
            if entry.rsplit("/", 1)[-1].casefold() == name.casefold()
        ]
        if len(matches) != 1:
            raise SystemExit(
                f"error: expected exactly one {name} in {archive.name}, found {len(matches)}"
            )
        contents = bundle.read(matches[0])
        if not contents.startswith(b"MZ"):
            raise SystemExit(f"error: {matches[0]} is not a Windows executable/DLL")
        (out_dir / name).write_bytes(contents)
        print(f"Extracted {matches[0]} -> {out_dir / name}")
PY

python3 - "$work_dir/trimal.zip" "$out_dir" "$trimal_sha256" "trimal.exe" <<'PY'
import hashlib
import sys
import zipfile
from pathlib import Path

archive = Path(sys.argv[1])
out_dir = Path(sys.argv[2])
expected = sys.argv[3].lower()
names = sys.argv[4:]
actual = hashlib.sha256(archive.read_bytes()).hexdigest()
if actual != expected:
    raise SystemExit(
        f"error: checksum mismatch for {archive.name}: expected {expected}, got {actual}"
    )
with zipfile.ZipFile(archive) as bundle:
    entries = bundle.namelist()
    for name in names:
        matches = [
            entry
            for entry in entries
            if entry.rsplit("/", 1)[-1].casefold() == name.casefold()
        ]
        if len(matches) != 1:
            raise SystemExit(
                f"error: expected exactly one {name} in {archive.name}, found {len(matches)}"
            )
        contents = bundle.read(matches[0])
        if not contents.startswith(b"MZ"):
            raise SystemExit(f"error: {matches[0]} is not a Windows executable/DLL")
        (out_dir / name).write_bytes(contents)
        print(f"Extracted {matches[0]} -> {out_dir / name}")
PY

for file in iqtree3.exe libiomp5md.dll trimal.exe; do
    if [[ ! -s "$out_dir/$file" ]]; then
        echo "error: external tool extraction did not produce $file" >&2
        exit 1
    fi
done
echo "Fetched IQ-TREE 3.1.4 and TrimAl 1.5.1 Windows binaries into $out_dir"
