#!/usr/bin/env bash
# Rebuild the prebuilt wasm static libraries in this directory (draco,
# manifold, gltfsdk; single-thread and _MT) from the pinned external/
# submodules, and repack dependencies.zip.
#
# Usage, from the conway-geom root with emsdk activated (source emsdk_env.sh):
#   dependencies/wasm/build-dependencies.sh [build dir]
#
# Exception handling MUST match the genie.lua wasm targets that link these
# archives. They are compiled with native wasm exceptions (-fwasm-exceptions,
# legacy encoding) since bldrs-ai/conway#804; an archive built with
# Emscripten's JS-emulated EH (-fexceptions) imports invoke_* trampolines and
# cannot be linked into, or unwound through by, a -fwasm-exceptions module.
# Change the EH flags here and in genie.lua together.
#
# Optimisation is plain -O3 (CMake Release), no LTO: the archives hold wasm
# objects, not bitcode, as they always have.

set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
OUT="$ROOT/dependencies/wasm"
BUILD="${1:-$ROOT/build-wasm-dependencies}"
JOBS="${JOBS:-$(nproc 2>/dev/null || echo 4)}"

EH_FLAGS="-fwasm-exceptions -sWASM_LEGACY_EXCEPTIONS=1"

command -v emcmake >/dev/null || { echo "emsdk is not activated (emcmake not on PATH)" >&2; exit 1; }

# draco's CMake refuses to configure without it (as scripts/build-codex.sh in
# conway also sets it).
export EMSCRIPTEN="${EMSCRIPTEN:-$(dirname "$(command -v emcc)")}"

for submodule in draco manifold gltf-sdk; do
  [ -f "$ROOT/external/$submodule/CMakeLists.txt" ] || {
    echo "external/$submodule is not checked out (git submodule update --init --recursive)" >&2; exit 1; }
done

build() {
  local name="$1" variant="$2" source="$3" target="$4" archive="$5" extra="$6"; shift 6
  local flags="-O3 -DNDEBUG $EH_FLAGS $extra"
  local suffix=""

  if [ "$variant" = "MT" ]; then
    flags="$flags -pthread"
    suffix="_MT"
  fi

  local dir="$BUILD/$name$suffix"

  if [ "$name" = "gltfsdk" ]; then
    # GLTFSDK regenerates SchemaJson.h with a PowerShell script at build time.
    # The fork already carries that header (GLTFSDK/Inc/SchemaJson.h), so seed
    # the generated copy from it and point the generator at a no-op instead of
    # requiring pwsh.
    mkdir -p "$dir/GeneratedFiles"
    cp "$source/GLTFSDK/Inc/SchemaJson.h" "$dir/GeneratedFiles/SchemaJson.h"
    touch "$dir/GeneratedFiles/SchemaJson.h"
    set -- "$@" -DPOWERSHELL_PATH="$(type -P true)"
  fi

  echo "=== $name$suffix"
  emcmake cmake -S "$source" -B "$dir" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_C_FLAGS_RELEASE="$flags" \
    -DCMAKE_CXX_FLAGS_RELEASE="$flags" \
    "$@" > "$dir.configure.log" 2>&1 || { cat "$dir.configure.log"; exit 1; }

  cmake --build "$dir" --target "$target" -j "$JOBS" > "$dir.build.log" 2>&1 || { tail -50 "$dir.build.log"; exit 1; }

  local built
  built="$(find "$dir" -name "$archive" -print -quit)"
  [ -n "$built" ] || { echo "no $archive under $dir" >&2; exit 1; }
  cp "$built" "$OUT/lib$name$suffix.a"
}

for variant in ST MT; do
  # draco compiles against the checked-in external/draco/src/draco/
  # draco_features.h (the source tree precedes the build tree on its include
  # path), so the library sees the same feature set, and so the same
  # PointCloud vtable, as conway-geom -- not the one CMake generates for
  # Emscripten, which would leave attribute deduplication out.
  build draco "$variant" "$ROOT/external/draco" draco_static libdraco.a "" \
    -DDRACO_JS_GLUE=OFF -DDRACO_TESTS=OFF -DDRACO_TRANSCODER_SUPPORTED=OFF

  # The pinned manifold predates the emsdk this builds with: it compiles with
  # -Werror and graphlite trips a warning newer clang added
  # (-Wmissing-template-arg-list-after-template-kw), and its bundled thrust
  # names libc++'s _VSTD, an alias libc++ has since removed (it was std).
  build manifold "$variant" "$ROOT/external/manifold" manifold libmanifold.a \
    "-Wno-missing-template-arg-list-after-template-kw -D_VSTD=std" \
    -DMANIFOLD_PAR=NONE -DMANIFOLD_PYBIND=OFF -DMANIFOLD_CBIND=OFF \
    -DMANIFOLD_USE_CUDA=OFF -DMANIFOLD_EXPORT=OFF -DBUILD_TESTING=OFF

  build gltfsdk "$variant" "$ROOT/external/gltf-sdk" GLTFSDK libGLTFSDK.a "" \
    -DENABLE_UNIT_TESTS=OFF -DENABLE_SAMPLES=OFF
done

cd "$OUT"
rm -f dependencies.zip
zip -X -q dependencies.zip libdraco.a libdraco_MT.a libmanifold.a libmanifold_MT.a libgltfsdk.a libgltfsdk_MT.a
echo "wrote $OUT/dependencies.zip"
