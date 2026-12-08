/*
 * Known-answer tests for the closed-mesh measurement that boolean
 * diagnostics rest on (conway_geometry/operations/mesh_closure.h).
 *
 * Each mesh has one arithmetically correct pair of counts, asserted exactly.
 * The cases are the ones the header's design comment commits to: a welded
 * solid, the same solid with per-face vertices (must still read closed), a
 * solid with one triangle removed (three open edges), a -0/+0 seam, a
 * degenerate triangle, and three triangles on one edge.
 *
 * Standalone: built by test/run_native_tests.sh, no emscripten.
 */
#include "conway_geometry/operations/mesh_closure.h"

#include <cstdio>

using conway::geometry::BooleanDiagnostics;
using conway::geometry::MeshClosure;
using conway::geometry::Triangle;
using conway::geometry::measureMeshClosure;

namespace {

  int failures = 0;

  void expect( const char* name, const MeshClosure& got, uint32_t open, uint32_t nonManifold ) {

    if ( got.openEdges != open || got.nonManifoldEdges != nonManifold ) {

      std::printf(
        "FAIL %s: open %u (want %u), non-manifold %u (want %u)\n",
        name, got.openEdges, open, got.nonManifoldEdges, nonManifold );

      ++failures;
    }
    else {

      std::printf( "ok   %s\n", name );
    }
  }

  void expectEqual( const char* name, uint32_t got, uint32_t want ) {

    if ( got != want ) {

      std::printf( "FAIL %s: %u (want %u)\n", name, got, want );
      ++failures;
    }
    else {

      std::printf( "ok   %s\n", name );
    }
  }

  Triangle tri( uint32_t a, uint32_t b, uint32_t c ) {

    Triangle result;

    result.vertices[ 0 ] = a;
    result.vertices[ 1 ] = b;
    result.vertices[ 2 ] = c;

    return result;
  }

  const std::vector< glm::dvec3 > tetraVertices = {
    { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };

  const std::vector< Triangle > tetraTriangles = {
    tri( 0, 2, 1 ), tri( 0, 1, 3 ), tri( 1, 2, 3 ), tri( 2, 0, 3 ) };

  // The same surface with every triangle owning its three vertices, which is
  // how most extraction paths hand an operand to BoolSubtract.
  void unweld(
      const std::vector< glm::dvec3 >& vertices,
      const std::vector< Triangle >& triangles,
      std::vector< glm::dvec3 >& outVertices,
      std::vector< Triangle >& outTriangles ) {

    for ( const Triangle& triangle : triangles ) {

      uint32_t base = static_cast< uint32_t >( outVertices.size() );

      for ( uint32_t index : triangle.vertices ) {

        outVertices.push_back( vertices[ index ] );
      }

      outTriangles.push_back( tri( base, base + 1, base + 2 ) );
    }
  }
}

int main() {

  expect( "empty mesh is closed", measureMeshClosure( {}, {} ), 0, 0 );

  expect( "welded tetrahedron", measureMeshClosure( tetraVertices, tetraTriangles ), 0, 0 );

  {
    std::vector< glm::dvec3 > vertices;
    std::vector< Triangle >   triangles;

    unweld( tetraVertices, tetraTriangles, vertices, triangles );

    // An index-only count would report 12 open edges here.
    expect( "per-face-vertex tetrahedron", measureMeshClosure( vertices, triangles ), 0, 0 );
  }

  {
    std::vector< Triangle > triangles( tetraTriangles.begin(), tetraTriangles.end() - 1 );

    expect( "tetrahedron missing a face", measureMeshClosure( tetraVertices, triangles ), 3, 0 );
  }

  {
    std::vector< glm::dvec3 > vertices;
    std::vector< Triangle >   triangles;

    unweld( tetraVertices, tetraTriangles, vertices, triangles );

    // Flip the sign of every zero in the first triangle only: equal as
    // doubles, different bit patterns.
    for ( int where = 0; where < 3; ++where ) {

      for ( int axis = 0; axis < 3; ++axis ) {

        if ( vertices[ where ][ axis ] == 0.0 ) {

          vertices[ where ][ axis ] = -0.0;
        }
      }
    }

    expect( "-0 and +0 weld together", measureMeshClosure( vertices, triangles ), 0, 0 );
  }

  {
    std::vector< glm::dvec3 > vertices = tetraVertices;
    std::vector< Triangle >   triangles = tetraTriangles;

    // A duplicate of vertex 0 and a zero-area triangle through both copies.
    vertices.push_back( tetraVertices[ 0 ] );
    triangles.push_back( tri( 0, 4, 1 ) );

    expect( "zero-area triangle is ignored", measureMeshClosure( vertices, triangles ), 0, 0 );
  }

  {
    std::vector< glm::dvec3 > vertices = tetraVertices;
    std::vector< Triangle >   triangles = tetraTriangles;

    // A fin on edge 0-1: that edge now has three triangles, and the fin's
    // other two edges have one each.
    vertices.push_back( { 0.5, -1, -1 } );
    triangles.push_back( tri( 0, 1, 4 ) );

    expect( "fin on an edge", measureMeshClosure( vertices, triangles ), 2, 1 );
  }

  {
    std::vector< glm::dvec3 > vertices = tetraVertices;
    std::vector< Triangle >   triangles = tetraTriangles;

    // An epsilon weld would close this; the exact weld must not.
    vertices.push_back( { 1e-12, 0, 0 } );
    triangles[ 0 ] = tri( 4, 2, 1 );

    MeshClosure sliver = measureMeshClosure( vertices, triangles );

    expectEqual( "sub-epsilon gap reads open", sliver.closed() ? 1 : 0, 0 );
  }

  // Counters: what the totals mean when operands are and are not closed.
  {
    using namespace conway::geometry;

    resetBooleanDiagnostics();

    MeshClosure closed;
    MeshClosure open;

    open.openEdges        = 3;
    open.nonManifoldEdges = 1;

    recordBooleanComposition( true, closed );
    recordBooleanComposition( true, open );
    recordBooleanComposition( false, open );
    recordBooleanComposition( false, closed );

    BooleanDiagnostics totals = getBooleanDiagnostics();

    expectEqual( "compositions", totals.compositions, 4 );
    expectEqual( "openOperandCompositions", totals.openOperandCompositions, 2 );
    expectEqual( "openResults", totals.openResults, 2 );
    expectEqual( "openResultsFromClosedOperands", totals.openResultsFromClosedOperands, 1 );
    expectEqual( "resultOpenEdges", totals.resultOpenEdges, 6 );
    expectEqual( "resultNonManifoldEdges", totals.resultNonManifoldEdges, 2 );

    resetBooleanDiagnostics();

    expectEqual( "reset clears", getBooleanDiagnostics().compositions, 0 );
    expectEqual( "off by default", booleanDiagnosticsEnabled() ? 1 : 0, 0 );
  }

  return failures == 0 ? 0 : 1;
}
