/*
 * Pinning test for the capacity Geometry::Reify() releases
 * (bldrs-ai/conway#679).
 *
 * A reified geometry is what a load retains, so any capacity its vectors keep
 * past their size is resident for the rest of the load, and on the grow-only
 * wasm heap it raises the high-water mark too. Two sources of slack were
 * measured on PSB900, which together held ~620 MB of its 1,283 MB wasm heap:
 *
 *   - `vertices` kept its PRE-weld capacity, because VertexWelder::weld
 *     resize()s the array down to the unique set and resize() never releases;
 *   - the float stream is reserved at 3 floats per triangle but receives 6 per
 *     output vertex, so push_back grows past the reservation geometrically.
 *
 * The fixture is a tetrahedron given as triangle soup: 12 vertices, 4
 * triangles, no shared vertices. The weld collapses it to 4 vertices, and its
 * corners are too sharp to smooth, so reification emits 12 output vertices
 * (72 floats) against a 12-float reservation. Without the fix that leaves
 * `vertices` at capacity 12 for size 4 and the stream at 96 for 72 (geometric
 * growth 12 -> 24 -> 48 -> 96), so the vertex and stream capacity checks below
 * go red with the shrink_to_fit calls removed (verified, under g++). The
 * triangle check passes either way on this fixture; it guards the third call. The content checks hold either
 * way: they are there to show the shrink moves nothing it should not.
 *
 * Standalone by design, matching normalize_test.cpp: includes Geometry.cpp
 * directly and stubs the two AABBTree symbols it references, neither of which
 * reification reaches.
 */
#include "conway_geometry/representation/Geometry.cpp"

#include <cstdio>
#include <string>
#include <vector>

namespace conway::geometry {

void AABBTree::applyRescale( const glm::dvec3&, const glm::dvec3& ) {}

AABBTree::AABBTree( const Geometry&, double ) {}

}  // namespace conway::geometry

namespace {

int failures = 0;

void check( bool condition, const std::string& what ) {

  if ( condition ) {
    printf( "  ok    %s\n", what.c_str() );
    return;
  }

  printf( "  FAIL  %s\n", what.c_str() );
  ++failures;
}

using conway::geometry::Geometry;

/** Floats per output vertex in the reified stream: position then normal. */
constexpr size_t STRIDE = 6;

/**
 * A tetrahedron as triangle soup: every triangle gets its own three vertices,
 * the shape a tessellator hands over before the weld.
 *
 * @return The unwelded geometry.
 */
Geometry makeSoupTetrahedron() {

  const glm::dvec3 corners[ 4 ] = {
    glm::dvec3( 0, 0, 0 ),
    glm::dvec3( 1, 0, 0 ),
    glm::dvec3( 0, 1, 0 ),
    glm::dvec3( 0, 0, 1 ),
  };

  // Outward winding for each face.
  const uint32_t faces[ 4 ][ 3 ] = {
    { 0, 2, 1 },
    { 0, 1, 3 },
    { 0, 3, 2 },
    { 1, 2, 3 },
  };

  Geometry geometry;

  for ( const uint32_t( &face )[ 3 ] : faces ) {

    uint32_t a = geometry.MakeVertex( corners[ face[ 0 ] ] );
    uint32_t b = geometry.MakeVertex( corners[ face[ 1 ] ] );
    uint32_t c = geometry.MakeVertex( corners[ face[ 2 ] ] );

    geometry.MakeTriangle( a, b, c );
  }

  return geometry;
}

void reifyReleasesWeldAndStreamSlack() {

  printf( "reify releases the weld's and the stream's spare capacity\n" );

  Geometry geometry = makeSoupTetrahedron();

  check( geometry.vertices.size() == 12, "the fixture starts as 12 soup vertices" );

  const std::vector< float >& stream = geometry.GetVertexStream();

  check( geometry.vertices.size() == 4, "the weld collapses them to 4" );
  check( geometry.triangles.size() == 4, "and keeps all 4 triangles" );
  check( stream.size() == 12 * STRIDE, "reification emits 12 output vertices" );

  check(
    geometry.vertices.capacity() == geometry.vertices.size(),
    "vertices keep no pre-weld capacity" );
  check(
    geometry.triangles.capacity() == geometry.triangles.size(),
    "triangles keep no spare capacity" );
  check(
    stream.capacity() == stream.size(),
    "the float stream keeps no growth slack" );

  // Content survives the shrink: every corner of the unit tetrahedron is
  // present among the output positions.
  int cornersFound = 0;

  for ( const glm::dvec3& corner : {
          glm::dvec3( 0, 0, 0 ), glm::dvec3( 1, 0, 0 ),
          glm::dvec3( 0, 1, 0 ), glm::dvec3( 0, 0, 1 ) } ) {

    for ( size_t where = 0; where + STRIDE <= stream.size(); where += STRIDE ) {

      if ( stream[ where ] == static_cast< float >( corner.x ) &&
           stream[ where + 1 ] == static_cast< float >( corner.y ) &&
           stream[ where + 2 ] == static_cast< float >( corner.z ) ) {

        ++cornersFound;
        break;
      }
    }
  }

  check( cornersFound == 4, "every corner is still in the stream" );
}

void reReificationIsANoOpOnCapacity() {

  printf( "a second reification at a new offset stays exact\n" );

  Geometry geometry = makeSoupTetrahedron();

  geometry.Reify();
  geometry.Reify( glm::dvec3( 0.5, 0.0, 0.0 ) );

  const std::vector< float >& stream = geometry.GetVertexStream();

  check(
    geometry.vertices.capacity() == geometry.vertices.size(),
    "vertices stay exact across a re-reification" );
  check(
    stream.capacity() == stream.size(),
    "the stream stays exact across a re-reification" );
}

}  // namespace

int main() {

  reifyReleasesWeldAndStreamSlack();
  reReificationIsANoOpOnCapacity();

  if ( failures > 0 ) {

    printf( "\n%d check(s) failed\n", failures );
    return 1;
  }

  printf( "\nall checks passed\n" );
  return 0;
}
