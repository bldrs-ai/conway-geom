/*
 * Known-answer tests for openings cut through a prism host in 2D
 * (conway_geometry/operations/prism_openings.h).
 *
 * A 10 x 10 x 1 slab along Z, as a box of per-face vertices the way
 * extraction emits it. Each case checks which openings qualify and, for the
 * result, that it is closed (mesh_closure.h) and has the slab's volume less
 * exactly the openings' sections times its thickness.
 *
 * Standalone: built by test/run_native_tests.sh, no emscripten.
 */
#include "conway_geometry/operations/prism_openings.h"

#include <cstdio>

using conway::geometry::Triangle;
using conway::geometry::measureMeshClosure;
using conway::geometry::prism_openings::Mesh;
using conway::geometry::prism_openings::cutThroughOpenings;

namespace {

  int failures = 0;

  void check( const char* name, bool ok ) {

    std::printf( "%s %s\n", ok ? "ok  " : "FAIL", name );

    if ( !ok ) {
      ++failures;
    }
  }

  /** An axis-aligned box, outward-facing, with per-face vertices. */
  Mesh box( glm::dvec3 low, glm::dvec3 high ) {

    Mesh mesh;

    auto quad = [&]( glm::dvec3 a, glm::dvec3 b, glm::dvec3 c, glm::dvec3 d ) {

      const uint32_t base = static_cast< uint32_t >( mesh.vertices.size() );

      mesh.vertices.insert( mesh.vertices.end(), { a, b, c, d } );
      mesh.triangles.emplace_back( base, base + 1, base + 2 );
      mesh.triangles.emplace_back( base, base + 2, base + 3 );
    };

    const double x0 = low.x, y0 = low.y, z0 = low.z;
    const double x1 = high.x, y1 = high.y, z1 = high.z;

    quad( { x0, y0, z1 }, { x1, y0, z1 }, { x1, y1, z1 }, { x0, y1, z1 } ); // +Z
    quad( { x0, y0, z0 }, { x0, y1, z0 }, { x1, y1, z0 }, { x1, y0, z0 } ); // -Z
    quad( { x0, y0, z0 }, { x1, y0, z0 }, { x1, y0, z1 }, { x0, y0, z1 } ); // -Y
    quad( { x0, y1, z0 }, { x0, y1, z1 }, { x1, y1, z1 }, { x1, y1, z0 } ); // +Y
    quad( { x0, y0, z0 }, { x0, y0, z1 }, { x0, y1, z1 }, { x0, y1, z0 } ); // -X
    quad( { x1, y0, z0 }, { x1, y1, z0 }, { x1, y1, z1 }, { x1, y0, z1 } ); // +X

    return mesh;
  }

  double volume( const Mesh& mesh, glm::dvec3 origin = { 0, 0, 0 } ) {

    double result = 0;

    for ( const glm::uvec3& t : mesh.triangles ) {
      const glm::dvec3 a = mesh.vertices[ t.x ] - origin;
      const glm::dvec3 b = mesh.vertices[ t.y ] - origin;
      const glm::dvec3 c = mesh.vertices[ t.z ] - origin;
      result += glm::dot( a, glm::cross( b, c ) ) / 6.0;
    }

    return result;
  }

  bool closed( const Mesh& mesh ) {

    std::vector< Triangle > triangles;

    for ( const glm::uvec3& t : mesh.triangles ) {

      Triangle triangle;
      triangle.vertices[ 0 ] = t.x;
      triangle.vertices[ 1 ] = t.y;
      triangle.vertices[ 2 ] = t.z;
      triangles.push_back( triangle );
    }

    return measureMeshClosure( mesh.vertices, triangles ).closed();
  }
}

int main() {

  const Mesh slab = box( { 0, 0, 0 }, { 10, 10, 1 } );

  {
    // Two clean shafts, one touching the slab's edge, one stopping short,
    // one overlapping the first: only the first two qualify.
    const std::vector< Mesh > openings = {
      box( { 1, 1, -1 }, { 3, 2, 2 } ),
      box( { 5, 5, 0 }, { 6, 7, 1 } ),      // flush with both caps
      box( { 8, 8, -1 }, { 10, 9, 2 } ),    // touches x = 10
      box( { 1, 5, 0.5 }, { 2, 6, 2 } ),    // stops inside the slab
      box( { 2, 1.5, -1 }, { 4, 3, 2 } ),   // overlaps the first
    };

    Mesh result;
    std::vector< bool > taken;

    check( "applies", cutThroughOpenings( slab, openings, result, taken ) );
    check( "takes the clean shafts",
      taken == std::vector< bool >( { true, true, false, false, false } ) );
    check( "result is closed", closed( result ) );
    check( "volume is the slab less both sections",
      std::abs( volume( result ) - ( 100.0 - 2.0 - 2.0 ) ) < 1e-9 );

    // All or none (conway#800): the same set, three of which do not
    // qualify, cuts nothing and takes nothing.
    Mesh untouched;

    check( "requireAll refuses a partial set",
      !cutThroughOpenings( slab, openings, untouched, taken, true ) );
    check( "requireAll takes nothing from a partial set",
      taken == std::vector< bool >( 5, false ) );

    // And the two that qualify, alone, are cut as before.
    const std::vector< Mesh > clean = { openings[ 0 ], openings[ 1 ] };

    check( "requireAll cuts a set that all qualifies",
      cutThroughOpenings( slab, clean, untouched, taken, true ) &&
      taken == std::vector< bool >( { true, true } ) );
    check( "requireAll result's volume",
      std::abs( volume( untouched ) - ( 100.0 - 2.0 - 2.0 ) ) < 1e-9 );
  }

  {
    // A cutter along another axis than the slab's thickness still makes the
    // slab a prism along X; this one runs through along X and qualifies.
    const std::vector< Mesh > openings = { box( { -1, 4, 0.25 }, { 11, 6, 0.75 } ) };

    Mesh result;
    std::vector< bool > taken;

    check( "a through cutter along X applies",
      cutThroughOpenings( slab, openings, result, taken ) && taken[ 0 ] );
    check( "it is closed", closed( result ) );
    check( "its volume", std::abs( volume( result ) - ( 100.0 - 10.0 ) ) < 1e-9 );
  }

  {
    // A tilted cutter is no prism along any of the slab's axes.
    Mesh tilted = box( { 4, 4, -1 }, { 5, 5, 2 } );

    for ( glm::dvec3& p : tilted.vertices ) {
      p.x += 0.1 * p.z;
    }

    Mesh result;
    std::vector< bool > taken;

    check( "a tilted cutter does not apply",
      !cutThroughOpenings( slab, { tilted }, result, taken ) );
  }

  {
    // A cutter around a hole the host already has, touching nothing: its
    // vertices are all in material, but it would leave the hole's walls
    // standing inside the new opening (Codex on #232). Refused, so the
    // kernel cuts it.
    Mesh holed;
    std::vector< bool > taken;

    check( "a host with a hole is cut first",
      cutThroughOpenings( slab, { box( { 4, 4, -1 }, { 6, 6, 2 } ) }, holed, taken ) );

    Mesh result;

    check( "a cutter enclosing the host's hole does not apply",
      !cutThroughOpenings( holed, { box( { 3, 3, -1 }, { 7, 7, 2 } ) }, result, taken ) );
  }

  {
    // Far from the origin, as a georeferenced wall is. A loop's area taken
    // in absolute coordinates cancels to nothing out here, which flipped
    // the 1 x 1 shaft's winding and refused it (Codex on #232).
    const glm::dvec3 far( 1e8, 1e8, 0 );
    const Mesh farSlab = box( far, far + glm::dvec3( 10, 10, 1 ) );
    const Mesh shaft = box( far + glm::dvec3( 4, 4, -1 ), far + glm::dvec3( 5, 5, 2 ) );

    Mesh result;
    std::vector< bool > taken;

    check( "far from the origin, a shaft still applies",
      cutThroughOpenings( farSlab, { shaft }, result, taken ) && taken[ 0 ] );
    check( "it is closed", closed( result ) );
    check( "its volume", std::abs( volume( result, far ) - 99.0 ) < 1e-6 );
  }

  return failures == 0 ? 0 : 1;
}
