#!/usr/bin/env bash
#
# Build and run the header-only native tests.
#
# Deliberately NOT the `conway_geom_native_tests` GENie target: that target does
# not currently build (its include paths are missing utility/), and repairing it
# is not in the scope of the change these tests came with. The tests here are
# self-contained translation units that include the header under test and link
# nothing, so a plain compiler and the repo's own include tree is all they need.
#
# Usage: test/run_native_tests.sh [compiler]

set -euo pipefail

cd "$( dirname "$0" )/.."

COMPILER="${1:-${CXX:-g++}}"
OUT="$( mktemp -d )"
trap 'rm -rf "${OUT}"' EXIT

# The same include tree the wasm build uses, minus the parts only the
# emscripten targets need.
INCLUDES=(
  -I. -Iinclude -Iutility -Iconway_geometry -Ilogging
  -Iexternal/tinynurbs/include
  -Iexternal/manifold/src
  -Iexternal/manifold/src/utilities/include
  -Iexternal/glm
  -Iexternal/earcut.hpp/include
  -Iexternal/manifold/src/collider/include
  -Iexternal/manifold/src/third_party/thrust
  -Iexternal/manifold/src/manifold/include
  -Iexternal/manifold/src/polygon/include
  -Iexternal/manifold/src/sdf/include
  -Iexternal/manifold/src/third_party/graphlite/include
  -Iexternal/manifold/src/third_party/glm
  -Iexternal/CDT/CDT/include
  -Iexternal/fast_float/include
)

STATUS=0

for source in test/*_test.cpp; do

  # Only the self-contained ones; the GENie-target tests need linking.
  case "${source}" in
    test/nurbs_seam_test.cpp | test/ribbon_loft_test.cpp | \
    test/spherical_trim_test.cpp | test/inverse_wrong_sheet_test.cpp | \
    test/corner_normals_test.cpp | test/gltf_stream_test.cpp | \
    test/normalize_test.cpp | test/outer_bound_order_test.cpp | \
    test/periodic_u_chart_test.cpp | test/refinement_progress_test.cpp | \
    test/certificate_test.cpp | test/certificate_fuzz_test.cpp | \
    test/vertex_welder_test.cpp | test/reify_capacity_test.cpp | \
    test/release_topology_test.cpp | test/mesh_closure_test.cpp | \
    test/prism_openings_test.cpp | test/evaluator_fast_path_test.cpp | \
    test/inverse_jacobian_test.cpp | test/cutter_batching_test.cpp | \
    test/toroidal_strip_test.cpp | test/cylinder_crescent_test.cpp | \
    test/bspline_closed_v_test.cpp | test/circle_sampling_test.cpp | \
    test/cone_apex_test.cpp | test/bspline_fin_flip_test.cpp ) ;;
    * ) continue ;;
  esac

  name="$( basename "${source}" .cpp )"

  echo "=== ${name} ==="

  "${COMPILER}" -std=c++20 -O1 -DREAL_T_IS_DOUBLE "${INCLUDES[@]}" \
    "${source}" -o "${OUT}/${name}"

  if ! "${OUT}/${name}"; then
    STATUS=1
  fi
done

# The periodic-path switch is the one test that has to be built TWICE. A flag
# is only proven to gate something if the two builds DISAGREE about the
# periodic chord, and the file asserts the opposite outcome under each value;
# it also asserts a non-periodic chord is certified either way, so a change
# that disabled the certificate outright fails rather than passes. Compiling
# it once would assert whichever half the default happens to give.
for value in 0 1; do

  echo "=== certificate_flag_test ( CERTIFICATE_CERTIFIES_PERIODIC_CHARTS=${value} ) ==="

  "${COMPILER}" -std=c++20 -O1 -DREAL_T_IS_DOUBLE \
    -DCERTIFICATE_CERTIFIES_PERIODIC_CHARTS="${value}" "${INCLUDES[@]}" \
    test/certificate_flag_test.cpp -o "${OUT}/certificate_flag_test_${value}"

  if ! "${OUT}/certificate_flag_test_${value}"; then
    STATUS=1
  fi
done

# The allocation instrument is the one test here that cannot be a
# link-nothing translation unit: it is the --wrap hooks that are under test, so
# it needs alloc_telemetry.cpp compiled alongside it, the compile gate defined,
# and the same four --wrap flags genie.lua adds for the opt-in wasm build.
# GNU ld honours --wrap identically to wasm-ld, so this runs natively.
#
# TABLE_BITS=8 shrinks the per-thread ownership table from 2^18 slots to 2^8,
# which is what puts its overflow behaviour inside reach of a unit test instead
# of only a 200 MB model. The test restates that number and the 7/8 load limit
# to assert an exact owned/unowned split, so the two must be changed together.
echo "=== alloc_telemetry_test ==="

"${COMPILER}" -std=c++20 -O1 -DREAL_T_IS_DOUBLE \
  -DCONWAY_ALLOC_TELEMETRY -DCONWAY_ALLOC_TELEMETRY_TABLE_BITS=8 \
  "${INCLUDES[@]}" \
  test/alloc_telemetry_test.cpp \
  conway_geometry/structures/alloc_telemetry.cpp \
  -o "${OUT}/alloc_telemetry_test" \
  -Wl,--wrap=malloc -Wl,--wrap=calloc -Wl,--wrap=realloc -Wl,--wrap=free

if ! "${OUT}/alloc_telemetry_test"; then
  STATUS=1
fi

# Second build of the same source, with the ownership table's own allocation
# forced to fail. That is a state the wasm build can reach for real (its table
# comes from __real_malloc under -s ABORTING_MALLOC=0) and one no native
# harness can provoke without imposing an address-space limit, so the define
# stubs the allocation and everything downstream of it -- attribution,
# counters, identities, report -- runs the production path. It has to be its
# own binary because with no table there is no ownership for the other tests
# to assert.
echo "=== alloc_telemetry_test (ownership table unavailable) ==="

"${COMPILER}" -std=c++20 -O1 -DREAL_T_IS_DOUBLE \
  -DCONWAY_ALLOC_TELEMETRY -DCONWAY_ALLOC_TELEMETRY_TABLE_BITS=8 \
  -DCONWAY_ALLOC_TELEMETRY_TABLE_ALLOC_ALWAYS_FAILS \
  "${INCLUDES[@]}" \
  test/alloc_telemetry_test.cpp \
  conway_geometry/structures/alloc_telemetry.cpp \
  -o "${OUT}/alloc_telemetry_no_table_test" \
  -Wl,--wrap=malloc -Wl,--wrap=calloc -Wl,--wrap=realloc -Wl,--wrap=free

if ! "${OUT}/alloc_telemetry_no_table_test"; then
  STATUS=1
fi

# The GLB assembly test compares AssembleGlb against the glTF SDK's own
# GLBResourceWriter::Flush, so it builds the three SDK sources that writer
# needs alongside it (bldrs-ai/conway#807). They pull in nothing else.
echo "=== glb_buffer_test ==="

GLTFSDK=external/gltf-sdk/GLTFSDK

"${COMPILER}" -std=c++20 -O1 -DREAL_T_IS_DOUBLE \
  "${INCLUDES[@]}" -I"${GLTFSDK}/Inc" \
  test/glb_buffer_test.cpp \
  "${GLTFSDK}/Source/ResourceWriter.cpp" \
  "${GLTFSDK}/Source/GLTFResourceWriter.cpp" \
  "${GLTFSDK}/Source/GLBResourceWriter.cpp" \
  -o "${OUT}/glb_buffer_test"

if ! "${OUT}/glb_buffer_test"; then
  STATUS=1
fi

exit "${STATUS}"
