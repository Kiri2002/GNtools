#!/usr/bin/env bash
# Fetch the MCScanX-rs Windows release used as GNtools' external MCScanX engine.
#
# Usage: fetch-windows-mcscanx-rs.sh [output-directory]
#
# Writes mcscanx-rs.exe and mcscanx-rs-licenses/ (the project and upstream
# MCScanX notices). The release URL and SHA-256 are pinned; override both
# together with MCSCANX_RS_WINDOWS_URL and MCSCANX_RS_WINDOWS_SHA256.

set -euo pipefail

out_dir="${1:-dist/windows-tools}"
url="${MCSCANX_RS_WINDOWS_URL:-https://github.com/EdeZi/MCScanX-rs/releases/download/v0.4.0/MCScanX-rs-0.4.0-windows-x86_64.zip}"
expected_sha256="${MCSCANX_RS_WINDOWS_SHA256:-6a1437f21aade4dc4ef4ab039ba4a5d9334a4a0084982ca105135310e29372df}"

for tool in curl unzip sha256sum; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "error: required tool not found: $tool" >&2
        exit 1
    fi
done

work_dir="$(mktemp -d)"
trap 'rm -rf -- "$work_dir"' EXIT

archive="$work_dir/mcscanx-rs.zip"
echo "Downloading MCScanX-rs for Windows..."
curl -fsSL --retry 3 --retry-all-errors --retry-delay 2 -o "$archive" "$url"
if ! printf '%s  %s\n' "$expected_sha256" "$archive" | sha256sum -c -; then
    echo "error: checksum mismatch for $archive" >&2
    exit 1
fi

unzip -q "$archive" -d "$work_dir/unpacked"
release_root="$(find "$work_dir/unpacked" -mindepth 1 -maxdepth 1 -type d -print -quit)"
if [[ -z "$release_root" || ! -s "$release_root/bin/mcscanx-rs.exe" ]]; then
    echo "error: archive does not contain bin/mcscanx-rs.exe" >&2
    exit 1
fi
if [[ "$(head -c 2 "$release_root/bin/mcscanx-rs.exe")" != "MZ" ]]; then
    echo "error: mcscanx-rs.exe is not a Windows executable" >&2
    exit 1
fi

mkdir -p -- "$out_dir/mcscanx-rs-licenses"
cp -- "$release_root/bin/mcscanx-rs.exe" "$out_dir/mcscanx-rs.exe"
cp -- "$release_root/LICENSE" "$out_dir/mcscanx-rs-licenses/LICENSE"
cp -- "$release_root/LICENSES/MCScanX.txt" \
    "$out_dir/mcscanx-rs-licenses/LICENSE-MCScanX-upstream.txt"
echo "Fetched MCScanX-rs 0.4.0 for Windows into $out_dir"
