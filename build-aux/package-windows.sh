#!/usr/bin/env bash
# Build a self-contained MSYS2 UCRT64 runtime folder for gntools.exe.
#
# Usage: package-windows.sh <gntools.exe> <staging-directory> [mingw-prefix] [diamond.exe] [external-tools-directory]
#
# The staging directory receives the executable, its complete MinGW DLL
# dependency closure, gdk-pixbuf loaders plus a relocatable loader cache, and
# the GTK/GLib/fontconfig data files needed by the portable build. The optional
# external-tools directory is copied into the staged root; its executables and
# DLLs participate in dependency collection.
#
# When run on Linux against an extracted MSYS2 UCRT64 prefix, the packaging
# tools are executed through Wine. Set MSVC_RUNTIME_DIR to a directory holding
# the Microsoft VC++ runtime DLLs needed by Diamond.

set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd -- "$script_dir/.." && pwd)"

if [[ $# -lt 2 || $# -gt 5 ]]; then
    echo "usage: $0 <gntools.exe> <staging-directory> [mingw-prefix] [diamond.exe] [external-tools-directory]" >&2
    exit 2
fi

exe="$1"
stage="$2"
prefix="${3:-${MINGW_PREFIX:-/ucrt64}}"
prefix="${prefix%/}"
diamond_exe="${4:-}"
external_tools_dir="${5:-}"

if [[ ! -f "$exe" ]]; then
    echo "error: executable not found: $exe" >&2
    exit 1
fi
if [[ ! -d "$prefix" ]]; then
    echo "error: MSYS2 prefix not found: $prefix" >&2
    exit 1
fi
if [[ -z "$stage" || "$stage" == "/" ]]; then
    echo "error: refusing to use an unsafe staging directory: $stage" >&2
    exit 1
fi
if [[ -n "$diamond_exe" && ! -f "$diamond_exe" ]]; then
    echo "error: Diamond executable not found: $diamond_exe" >&2
    exit 1
fi
if [[ -n "$external_tools_dir" && ! -d "$external_tools_dir" ]]; then
    echo "error: external tools directory not found: $external_tools_dir" >&2
    exit 1
fi

host_os="$(uname -s 2>/dev/null || true)"
wine_command="${WINE:-wine}"
run_target_tool() {
    if [[ "$host_os" == "Linux" ]]; then
        if ! command -v "$wine_command" >/dev/null 2>&1; then
            echo "error: Wine is required to run Windows tools on Linux" >&2
            exit 1
        fi
        WINEDEBUG="${WINEDEBUG:--all}" "$wine_command" "$@"
    else
        "$@"
    fi
}

target_objdump() {
    if [[ "$host_os" == "Linux" ]] && command -v x86_64-w64-mingw32-objdump >/dev/null 2>&1; then
        x86_64-w64-mingw32-objdump "$@"
    else
        run_target_tool "$prefix/bin/objdump.exe" "$@"
    fi
}

rm -rf -- "$stage"
mkdir -p -- "$stage"
cp -- "$exe" "$stage/$(basename "$exe")"

copy_runtime_tree() {
    local relative="$1"
    if [[ -d "$prefix/$relative" ]]; then
        mkdir -p -- "$stage/$(dirname "$relative")"
        cp -R -- "$prefix/$relative" "$stage/$relative"
    fi
}

# Icons, MIME data, GTK emoji/settings, themes, fontconfig and license notices.
copy_runtime_tree "share/icons"
copy_runtime_tree "share/mime"
copy_runtime_tree "share/gtk-4.0"
copy_runtime_tree "share/themes"
copy_runtime_tree "share/fonts"
copy_runtime_tree "share/licenses"
copy_runtime_tree "share/glib-2.0/schemas"
copy_runtime_tree "etc/fonts"
copy_runtime_tree "etc/gtk-4.0"

declare -a scan_queue=("$exe")
declare -a copied_modules=()

if [[ -n "$diamond_exe" ]]; then
    cp -- "$diamond_exe" "$stage/diamond.exe"
    scan_queue+=("$diamond_exe")
fi

if [[ -n "$external_tools_dir" ]]; then
    shopt -s nullglob
    for tool_file in "$external_tools_dir"/*; do
        [[ -f "$tool_file" ]] || continue
        cp -- "$tool_file" "$stage/$(basename -- "$tool_file")"
        case "${tool_file,,}" in
            *.exe|*.dll) scan_queue+=("$tool_file") ;;
        esac
    done
    shopt -u nullglob
    for required_tool in \
        trimal.exe iqtree3.exe libiomp5md.dll modeltest-ng.exe raxml-ng.exe mcscanx-rs.exe kaks.exe; do
        if [[ ! -f "$stage/$required_tool" ]]; then
            echo "error: external tool was not found: $required_tool" >&2
            exit 1
        fi
    done
    if [[ -d "$external_tools_dir/mcscanx-rs-licenses" ]]; then
        mkdir -p -- "$stage/share/licenses/MCScanX-rs"
        cp -R -- "$external_tools_dir/mcscanx-rs-licenses/." \
            "$stage/share/licenses/MCScanX-rs/"
    fi
    if [[ -d "$external_tools_dir/kaks-licenses" ]]; then
        mkdir -p -- "$stage/share/licenses/kaks"
        cp -R -- "$external_tools_dir/kaks-licenses/." \
            "$stage/share/licenses/kaks/"
    fi
fi

copy_module_directory() {
    local relative="$1"
    local source_dir="$prefix/$relative"
    [[ -d "$source_dir" ]] || return 0
    mkdir -p -- "$stage/$relative"
    local module
    shopt -s nullglob
    for module in "$source_dir"/*.dll; do
        cp -- "$module" "$stage/$relative/"
        copied_modules+=("$module")
        scan_queue+=("$module")
    done
    shopt -u nullglob
}

# GIO modules are optional, but include them when present so TLS/proxy support
# keeps working in the portable tree.
copy_module_directory "lib/gio/modules"

# gdk-pixbuf is built relocatable on MSYS2. Include optional loaders (SVG for
# symbolic icons, for example) and generate a cache using relative paths.
gdk_pixbuf_loaders=""
for loader_dir in "$prefix"/lib/gdk-pixbuf-2.0/*/loaders; do
    [[ -d "$loader_dir" ]] || continue
    relative="${loader_dir#"$prefix"/}"
    copy_module_directory "$relative"
    if [[ -z "$gdk_pixbuf_loaders" ]]; then
        gdk_pixbuf_loaders="$relative"
    fi
done

# Walk imports recursively and copy every MinGW runtime DLL. DLLs that are not
# found under the MSYS2 prefix are Windows system components and are not copied.
declare -A seen_dlls=()
copied_dll_count=0
while ((${#scan_queue[@]} > 0)); do
    current="${scan_queue[0]}"
    scan_queue=("${scan_queue[@]:1}")
    mapfile -t imports < <(
        target_objdump -p "$current" |
            awk '/^[[:space:]]*DLL Name:/ {print $3}'
    )
    for dll in "${imports[@]}"; do
        [[ -n "$dll" ]] || continue
        key="${dll,,}"
        [[ -n "${seen_dlls[$key]:-}" ]] && continue
        seen_dlls["$key"]=1
        source_dll=""
        for candidate in "$prefix/bin/$dll" "$prefix/lib/$dll"; do
            if [[ -f "$candidate" ]]; then
                source_dll="$candidate"
                break
            fi
        done
        if [[ -n "$source_dll" ]]; then
            cp -- "$source_dll" "$stage/$dll"
            scan_queue+=("$source_dll")
            copied_dll_count=$((copied_dll_count + 1))
        fi
    done
done

if [[ -n "$diamond_exe" || -f "$stage/mcscanx-rs.exe" ]]; then
    # Diamond and MCScanX-rs are linked against the MSVC runtime. Include the
    # redistributable runtime DLLs so they also run on a clean Windows install.
    # The GitHub Windows runner has them in System32.
    system32="/c/Windows/System32"
    if [[ -n "${SYSTEMROOT:-}" ]] && command -v cygpath >/dev/null 2>&1; then
        system32="$(cygpath -u "$SYSTEMROOT")/System32"
    fi
    for runtime in MSVCP140.dll MSVCP140_1.dll VCRUNTIME140.dll VCRUNTIME140_1.dll; do
        [[ -f "$stage/$runtime" ]] && continue
        source_runtime=""
        for candidate in \
            "$prefix/bin/$runtime" \
            "${MSVC_RUNTIME_DIR:+$MSVC_RUNTIME_DIR/$runtime}" \
            "$system32/$runtime"; do
            [[ -n "$candidate" ]] || continue
            if [[ -f "$candidate" ]]; then
                source_runtime="$candidate"
                break
            fi
        done
        if [[ -z "$source_runtime" ]]; then
            echo "error: Visual C++ runtime not found: $runtime" >&2
            exit 1
        fi
        cp -- "$source_runtime" "$stage/$runtime"
    done
fi

required_dlls=(
    libadwaita-1-0.dll
    libcairo-2.dll
    libcairo-gobject-2.dll
    libgdk_pixbuf-2.0-0.dll
    libglib-2.0-0.dll
    libgobject-2.0-0.dll
    libgtk-4-1.dll
)
if [[ -n "$external_tools_dir" ]]; then
    required_dlls+=(
        libgcc_s_seh-1.dll
        libstdc++-6.dll
        libwinpthread-1.dll
    )
fi
for dll in "${required_dlls[@]}"; do
    if [[ ! -f "$stage/$dll" ]]; then
        echo "error: required runtime DLL was not found: $dll" >&2
        exit 1
    fi
done

if [[ -n "$gdk_pixbuf_loaders" ]]; then
    cache_relative="$(dirname "$gdk_pixbuf_loaders")/loaders.cache"
    mkdir -p -- "$stage/$(dirname "$cache_relative")"
    (
        cd -- "$stage"
        GDK_PIXBUF_MODULE_FILE="$cache_relative" \
        GDK_PIXBUF_MODULEDIR="$gdk_pixbuf_loaders" \
            run_target_tool "$prefix/bin/gdk-pixbuf-query-loaders.exe" --update-cache
    )
    if [[ ! -s "$stage/$cache_relative" ]]; then
        echo "error: gdk-pixbuf loader cache was not generated" >&2
        exit 1
    fi
fi

if [[ -d "$stage/share/glib-2.0/schemas" ]]; then
    (
        cd -- "$stage"
        run_target_tool "$prefix/bin/glib-compile-schemas.exe" "share/glib-2.0/schemas"
    )
fi

for license_file in \
    "COPYING" \
    "LICENSES/eggNOG-mapper-NOTICE.md" \
    "LICENSES/eggNOG-mapper-LICENSE.txt"; do
    if [[ ! -f "$repo_root/$license_file" ]]; then
        echo "error: required license file not found: $repo_root/$license_file" >&2
        exit 1
    fi
done
mkdir -p -- "$stage/share/licenses/gntools" "$stage/share/licenses/eggNOG-mapper"
cp -- "$repo_root/COPYING" "$stage/share/licenses/gntools/COPYING"
cp -- "$repo_root/LICENSES/eggNOG-mapper-NOTICE.md" \
    "$stage/share/licenses/eggNOG-mapper/NOTICE.md"
cp -- "$repo_root/LICENSES/eggNOG-mapper-LICENSE.txt" \
    "$stage/share/licenses/eggNOG-mapper/eggNOG-mapper-LICENSE.txt"

cat > "$stage/README-Windows.txt" <<'EOF'
GNtools for Windows (x86_64, MSYS2 UCRT64)

Run gntools.exe. Keep gntools.exe together with the DLL files and the
share/ and etc/ folders in this directory.

Network downloads use the curl.exe included with Windows 10 and Windows 11.

The bundled GTK, GLib, Cairo, fontconfig, gdk-pixbuf and libadwaita
components come from MSYS2 UCRT64. Their license notices are stored under
share/licenses.

diamond.exe is the official Windows build from the Diamond project
(https://github.com/bbuchfink/diamond, GPL-3.0) used by GO Annotation,
eggNOG-mapper (local) and Gene Family Gene Structure Error Detect.

GNtools itself is licensed under GPL-3.0-or-later; its license text is stored
under share/licenses/gntools. The built-in eggNOG annotation engine, database
downloader and embedded taxonomy data are derived from eggNOG-mapper v2.1.14.
Their upstream license statements differ and are recorded under
share/licenses/eggNOG-mapper. The eggNOG database is not bundled.
EOF

if [[ -n "$external_tools_dir" ]]; then
    cat >> "$stage/README-Windows.txt" <<'EOF'

trimal.exe is TrimAl 1.5.1 (https://github.com/inab/trimal, GPL-3.0), used by
the One Step Build a ML Tree page.

iqtree3.exe is IQ-TREE 3.1.4 (https://github.com/iqtree/iqtree3, GPL-2.0),
also used by One Step Build a ML Tree. libiomp5md.dll is the Intel OpenMP
runtime distributed with the IQ-TREE archive.

modeltest-ng.exe is ModelTest-NG 0.1.7
(https://github.com/ddarriba/modeltest, GPL-3.0), used by the Blast Zone tree
pipeline. It was compiled from the pinned upstream source and its included
pll-modules and libpll revisions.

raxml-ng.exe is RAxML-NG 2.0.4 (https://github.com/amkozlov/raxml-ng,
AGPL-3.0), also used by the Blast Zone tree pipeline. It was compiled from the
pinned upstream source.

mcscanx-rs.exe is MCScanX-rs 0.4.0
(https://github.com/EdeZi/MCScanX-rs, BSD-2-Clause), used by Quick Run
MCScanX Wrapper and One Step MCScanX. Its license notices are in
share/licenses/MCScanX-rs.

kaks.exe is the kaks 0.1.1 Windows release
(https://github.com/Kiri2002/kaks, GPL-3.0-or-later), used by Simple Ka/Ks
Calculator. Its license text is in share/licenses/kaks.
EOF
fi

echo "Packaged $exe into $stage"
echo "Copied $copied_dll_count runtime DLL(s); optional modules: ${#copied_modules[@]}"
