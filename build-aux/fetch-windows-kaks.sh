#!/usr/bin/env bash
# Fetch the Kiri2002/kaks Windows release used by Simple Ka/Ks Calculator.
#
# Usage: fetch-windows-kaks.sh [output-directory]
#
# Writes kaks.exe and kaks-licenses/LICENSE. The release URL and SHA-256 are
# pinned; override both together with KAKS_WINDOWS_URL and
# KAKS_WINDOWS_SHA256.

set -euo pipefail

out_dir="${1:-dist/windows-tools}"
url="${KAKS_WINDOWS_URL:-https://github.com/Kiri2002/kaks/releases/download/v0.1.1/kaks-0.1.1-windows-x86_64.zip}"
expected_sha256="${KAKS_WINDOWS_SHA256:-1640b1d93a6094570876052873bb9176da524075948cadcae88ad30b408c44ef}"

for tool in curl unzip sha256sum; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "error: required tool not found: $tool" >&2
        exit 1
    fi
done

work_dir="$(mktemp -d)"
trap 'rm -rf -- "$work_dir"' EXIT

archive="$work_dir/kaks.zip"
echo "Downloading kaks for Windows..."
curl -fsSL --retry 3 --retry-all-errors --retry-delay 2 -o "$archive" "$url"
if ! printf '%s  %s\n' "$expected_sha256" "$archive" | sha256sum -c -; then
    echo "error: checksum mismatch for $archive" >&2
    exit 1
fi

unzip -q "$archive" -d "$work_dir/unpacked"
if [[ ! -s "$work_dir/unpacked/kaks.exe" ]]; then
    echo "error: archive does not contain kaks.exe" >&2
    exit 1
fi
if [[ "$(head -c 2 "$work_dir/unpacked/kaks.exe")" != "MZ" ]]; then
    echo "error: kaks.exe is not a Windows executable" >&2
    exit 1
fi
if [[ ! -s "$work_dir/unpacked/LICENSE" ]]; then
    echo "error: archive does not contain LICENSE" >&2
    exit 1
fi

mkdir -p -- "$out_dir/kaks-licenses"
cp -- "$work_dir/unpacked/kaks.exe" "$out_dir/kaks.exe"
cp -- "$work_dir/unpacked/LICENSE" "$out_dir/kaks-licenses/LICENSE"
echo "Fetched kaks 0.1.1 for Windows into $out_dir"
