#!/usr/bin/env bash
# Build native Windows ModelTest-NG and RAxML-NG executables from pinned
# sources. Neither upstream project publishes an official Windows build.
#
# Usage: build-windows-tree-tools.sh [output-directory]
#
# The output directory receives raxml-ng.exe and modeltest-ng.exe. On Linux,
# set GNTOOLS_WINDOWS_TOOLCHAIN to a CMake toolchain file, or set MINGW_PREFIX
# to an extracted MSYS2 UCRT64 prefix so a toolchain file can be generated.
# On Windows/MSYS2 the native compiler is used.

set -euo pipefail

repo_root="$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
out_dir="${1:-$repo_root/dist/windows-tools}"
build_root="${GNTOOLS_TREE_TOOLS_BUILD_DIR:-$repo_root/build/win-tree-tools}"
jobs="${GNTOOLS_WINDOWS_BUILD_JOBS:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 2)}"
patch_dir="$repo_root/build-aux/patches"

raxml_url="https://github.com/amkozlov/raxml-ng/releases/download/2.0.4/raxml-ng_v2.0.4_source.zip"
raxml_sha256="2f44ce9eb8ad236f65b8191520c2622cb78cb293df9b779eecb07f929f1aea78"
modeltest_url="https://github.com/ddarriba/modeltest/archive/refs/tags/v0.1.7.zip"
modeltest_sha256="36db7667adce8640c743349db96376cc069ecc13ceeccefbf814a94b8379b447"
pll_modules_url="https://github.com/ddarriba/pll-modules/archive/82959854129c05a18741ecb93a6ba5c00b9eb667.tar.gz"
pll_modules_sha256="91f37c3a05f37018b9d2c1ba8aa0433e5c829b6c8dc3c08beba239d94c2680a5"
libpll_url="https://github.com/xflouris/libpll-2/archive/c5f63744743e4070a68da763899889bdb3ef4216.tar.gz"
libpll_sha256="99f67ed619ab79123fb312e5b13772291d4db8a3512c4519a052341c33650259"

for directory in "$out_dir" "$build_root"; do
    if [[ -z "$directory" || "$directory" == "/" ]]; then
        echo "error: refusing to use an unsafe directory: $directory" >&2
        exit 1
    fi
done
for tool in cmake flex bison tar unzip patch curl sha256sum; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "error: required build tool not found: $tool" >&2
        exit 1
    fi
done

download() {
    local url="$1"
    local destination="$2"
    local expected="$3"
    if [[ -f "$destination" ]] && printf '%s  %s\n' "$expected" "$destination" | sha256sum -c - >/dev/null 2>&1; then
        return
    fi
    echo "Downloading $(basename -- "$destination")..."
    curl -fsSL --retry 3 --retry-all-errors --retry-delay 2 -o "$destination" "$url"
    if ! printf '%s  %s\n' "$expected" "$destination" | sha256sum -c -; then
        echo "error: checksum mismatch for $destination" >&2
        exit 1
    fi
}

apply_patch() {
    local source_dir="$1"
    local patch_file="$2"
    patch --batch --forward -p1 -d "$source_dir" < "$patch_file"
}

cmake_generator=()
if command -v ninja >/dev/null 2>&1; then
    cmake_generator=(-G Ninja)
fi

case "$(uname -s)" in
    MINGW* | MSYS* | CYGWIN*)
        toolchain_args=()
        ;;
    *)
        if [[ -n "${GNTOOLS_WINDOWS_TOOLCHAIN:-}" ]]; then
            toolchain_args=(-DCMAKE_TOOLCHAIN_FILE="$GNTOOLS_WINDOWS_TOOLCHAIN")
        elif [[ -n "${MINGW_PREFIX:-}" ]]; then
            toolchain_args=(-DCMAKE_TOOLCHAIN_FILE="$build_root/ucrt-x86_64-toolchain.cmake")
        else
            echo "error: on Windows/MSYS2 use the native compiler; on other hosts set GNTOOLS_WINDOWS_TOOLCHAIN or MINGW_PREFIX" >&2
            exit 1
        fi
        ;;
esac

mkdir -p -- "$out_dir" "$build_root/downloads"
download_root="$build_root/downloads"
work_root="$build_root/work"
build_dir="$build_root/build"
rm -rf -- "$work_root" "$build_dir"
mkdir -p -- "$work_root" "$build_dir"

raxml_archive="$download_root/raxml-ng_v2.0.4_source.zip"
modeltest_archive="$download_root/modeltest-v0.1.7.zip"
pll_modules_archive="$download_root/pll-modules-8295985.tar.gz"
libpll_archive="$download_root/libpll-2-c5f6374.tar.gz"

download "$raxml_url" "$raxml_archive" "$raxml_sha256"
download "$modeltest_url" "$modeltest_archive" "$modeltest_sha256"
download "$pll_modules_url" "$pll_modules_archive" "$pll_modules_sha256"
download "$libpll_url" "$libpll_archive" "$libpll_sha256"

raxml_src="$work_root/raxml-ng"
modeltest_raw="$work_root/modeltest-raw"
modeltest_src="$modeltest_raw/modeltest-0.1.7"
mkdir -p -- "$raxml_src" "$modeltest_raw"
unzip -q "$raxml_archive" -d "$raxml_src"
unzip -q "$modeltest_archive" -d "$modeltest_raw"
mkdir -p -- "$modeltest_src/libs/pll-modules"
tar -xzf "$pll_modules_archive" -C "$modeltest_src/libs/pll-modules" --strip-components=1
mkdir -p -- "$modeltest_src/libs/pll-modules/libs/libpll"
tar -xzf "$libpll_archive" -C "$modeltest_src/libs/pll-modules/libs/libpll" --strip-components=1

apply_patch "$raxml_src" "$patch_dir/raxml-ng-2.0.4-windows.patch"
apply_patch "$modeltest_src" "$patch_dir/modeltest-ng-0.1.7-windows.patch"

if [[ "${#toolchain_args[@]}" -eq 0 && "${MINGW_PREFIX:-}" ]]; then
    # Native Windows/MSYS2: CMake finds the compiler in the MSYS2 environment.
    :
elif [[ "${#toolchain_args[@]}" -gt 0 && -z "${GNTOOLS_WINDOWS_TOOLCHAIN:-}" ]]; then
    cat > "$build_root/ucrt-x86_64-toolchain.cmake" <<EOF
set(CMAKE_SYSTEM_NAME Windows)
set(CMAKE_SYSTEM_PROCESSOR x86_64)
set(CMAKE_C_COMPILER x86_64-w64-mingw32-gcc)
set(CMAKE_CXX_COMPILER x86_64-w64-mingw32-g++)
set(CMAKE_RC_COMPILER x86_64-w64-mingw32-windres)
set(CMAKE_AR x86_64-w64-mingw32-ar)
set(CMAKE_RANLIB x86_64-w64-mingw32-ranlib)
set(CMAKE_FIND_ROOT_PATH "$MINGW_PREFIX")
set(CMAKE_FIND_ROOT_PATH_MODE_PROGRAM NEVER)
set(CMAKE_FIND_ROOT_PATH_MODE_LIBRARY ONLY)
set(CMAKE_FIND_ROOT_PATH_MODE_INCLUDE ONLY)
set(CMAKE_FIND_ROOT_PATH_MODE_PACKAGE ONLY)
EOF
fi

echo "Building RAxML-NG 2.0.4 for Windows..."
cmake -S "$raxml_src" -B "$build_dir/raxml-ng" "${cmake_generator[@]}" "${toolchain_args[@]}" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_CXX_FLAGS=-D_GNU_SOURCE \
    -DPORTABLE_BUILD=ON \
    -DCORAX_BUILD_PORTABLE_ARCH=x86-64 \
    -DUSE_PTHREADS=ON \
    -DUSE_MPI=OFF \
    -DUSE_VCF=OFF \
    -DUSE_TERRAPHAST=OFF \
    -DUSE_GMP=OFF \
    -DUSE_EBG=ON \
    -DUSE_JSON=ON \
    -DBUILD_TESTS=OFF \
    -DSTATIC_BUILD=OFF
cmake --build "$build_dir/raxml-ng" --parallel "$jobs"

echo "Building ModelTest-NG 0.1.7 for Windows..."
cmake -S "$modeltest_src" -B "$build_dir/modeltest-ng" "${cmake_generator[@]}" "${toolchain_args[@]}" \
    -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
    -DCMAKE_BUILD_TYPE=Release \
    -DENABLE_MODELTEST_SIMD=ON \
    -DENABLE_PLLMOD_SIMD=ON \
    -DUSE_PTHREADS=ON \
    -DUSE_MPI=OFF \
    -DUSE_GUI=OFF \
    -DUSE_LIBPLL_CMAKE=ON \
    -DSTATIC_BUILD=OFF
cmake --build "$build_dir/modeltest-ng" --parallel "$jobs"

cp -- "$build_dir/raxml-ng/bin/raxml-ng.exe" "$out_dir/raxml-ng.exe"
cp -- "$build_dir/modeltest-ng/bin/modeltest-ng.exe" "$out_dir/modeltest-ng.exe"
echo "Built $out_dir/raxml-ng.exe and $out_dir/modeltest-ng.exe"
