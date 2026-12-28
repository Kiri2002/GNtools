#!/usr/bin/env bash
# Fetch the official Windows Diamond executable from the latest release.
#
# Usage: fetch-windows-diamond.sh [output-directory]
#
# Writes <output-directory>/diamond.exe. The release URL can be overridden
# with DIAMOND_WINDOWS_URL (for example to pin a specific version).

set -euo pipefail

out_dir="${1:-dist/diamond}"
url="${DIAMOND_WINDOWS_URL:-https://github.com/bbuchfink/diamond/releases/latest/download/diamond-windows.zip}"

mkdir -p -- "$out_dir"
work_dir="$(mktemp -d)"
trap 'rm -rf -- "$work_dir"' EXIT
archive="$work_dir/diamond-windows.zip"

curl -fsSL --retry 3 --retry-delay 2 -o "$archive" "$url"
python3 - "$archive" "$out_dir" <<'PY'
import sys
import zipfile
from pathlib import Path

archive = Path(sys.argv[1])
out_dir = Path(sys.argv[2])
with zipfile.ZipFile(archive) as bundle:
    matches = [
        name
        for name in bundle.namelist()
        if name.rsplit("/", 1)[-1].casefold() == "diamond.exe"
    ]
    if len(matches) != 1:
        raise SystemExit(
            f"error: expected exactly one diamond.exe in {archive}, found {matches}"
        )
    data = bundle.read(matches[0])
if not data.startswith(b"MZ"):
    raise SystemExit("error: downloaded diamond.exe is not a Windows executable")
destination = out_dir / "diamond.exe"
destination.write_bytes(data)
print(f"Extracted {matches[0]} to {destination}")
PY

if [[ ! -s "$out_dir/diamond.exe" ]]; then
    echo "error: Diamond download did not produce diamond.exe" >&2
    exit 1
fi
echo "Fetched Diamond for Windows from $url"
