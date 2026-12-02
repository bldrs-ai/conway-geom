/*
 * Pinning test for Geometry::ReleaseTopology() (bldrs-ai/conway#818).
 *
 * A retained geometry holds two copies of itself: the canonical form
 * (`vertices`, `triangles`, connectivity, corner normals, BVH) and the reified
 * float stream a consumer reads. ReleaseTopology() frees the first once the
 * caller knows nothing will need it. Three things have to hold for that to be
 * safe, and each has checks below:
 *
 *   1. The stream a consumer reads afterwards is byte-for-byte the stream it
 *      would have read without the release (and GeometryToObj, which the
 *      regression digest hashes, is the same string).
 *   2. The bytes actually go: the canonical vectors are empty with no capacity
 *      left. GetAllocationSize() deliberately does NOT drop: GLB export
 *      chunks on it, so it keeps reporting the pre-release footprint.
 *   3. Nothing reads a released geometry as if it were empty. Every entry point
 *      that needs the canonical form throws instead — the alternative is a
 *      boolean with an "empty" operand, which the CSG kernel reports only as a
 *      warning and a missing result. Each refusal is also counted, because the
 *      throw's message never reaches JS and a consumer needs a signal it can
 *      fail on. The counts survive the release, so a caller asking "is there
 *      anything here" (the GLB writer) still gets yes.
 *
 * Standalone by design, matching reify_capacity_test.cpp: includes
 * Geometry.cpp directly and stubs the two AABBTree symbols it references; the
 * BVH check builds a tree only through MakeBVH(), which the stub satisfies.
 */
#include "conway_geometry/representation/Geometry.cpp"

#include <cstdio>
#include <functional>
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

/**
 * Check that `action` throws std::logic_error, and that the message names the
 * issue, so the failure a consumer sees says where to look.
 */
void checkThrows( const std::function< void() >& action, const std::string& what ) {

  try {

    action();

  } catch ( const std::logic_error& error ) {

    check(
      std::string( error.what() ).find( "conway#818" ) != std::string::npos,
      what + " throws, naming the issue" );
    return;
  }

  check( false, what + " throws" );
}

using conway::geometry::Geometry;

/**
 * A tetrahedron as triangle soup, as reify_capacity_test.cpp builds it: the
 * weld collapses 12 vertices to 4 and reification emits 12 output vertices.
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

void streamIsUnchanged() {

  printf( "the stream a consumer reads is the one it would have read\n" );

  Geometry reference = makeSoupTetrahedron();
  Geometry released  = makeSoupTetrahedron();

  const std::vector< float >    referenceVertices = reference.GetVertexStream();
  const std::vector< uint32_t > referenceIndices  = reference.GetIndexStream();
  const std::string             referenceObj      = reference.GeometryToObj( "# t\n" );

  // Released WITHOUT reading the stream first: the release has to build it.
  released.ReleaseTopology();

  check( released.IsTopologyReleased(), "the geometry reports itself released" );
  check( released.GetVertexStream() == referenceVertices, "vertex stream is identical" );
  check( released.GetIndexStream() == referenceIndices, "index stream is identical" );
  check( released.GeometryToObj( "# t\n" ) == referenceObj, "GeometryToObj is identical" );
  check(
    released.GetVertexDataSize() == reference.GetVertexDataSize() &&
    released.GetIndexDataSize() == reference.GetIndexDataSize(),
    "the embind size accessors agree" );
}

void bytesAreFreed() {

  printf( "the canonical bytes are freed\n" );

  Geometry geometry = makeSoupTetrahedron();

  geometry.EnableConnectivity();
  geometry.SetCornerNormals( 0,
    glm::vec3( 0, 0, -1 ), glm::vec3( 0, 0, -1 ), glm::vec3( 0, 0, -1 ) );
  geometry.MakeBVH();
  geometry.Reify();

  uint32_t before = geometry.GetAllocationSize();
  size_t   stream = geometry.GetVertexStream().size() * sizeof( float );

  geometry.ReleaseTopology();

  check( geometry.vertices.capacity() == 0, "vertices hold no capacity" );
  check( geometry.triangles.capacity() == 0, "triangles hold no capacity" );
  check( geometry.corner_normals.capacity() == 0, "corner normals hold no capacity" );
  check(
    geometry.edges.capacity() == 0 && geometry.triangle_edges.capacity() == 0 &&
    geometry.edge_map.empty() && !geometry.HasConnectivity(),
    "connectivity holds nothing" );
  check( !geometry.bvh.has_value(), "the BVH is gone" );
  // Unchanged across the release, by design: GLB export chunks on it, and
  // a released geometry must land in the same chunk it would have.
  check(
    geometry.GetAllocationSize() == before && before > stream,
    "GetAllocationSize keeps the pre-release footprint" );
}

void allocationIdentityIsPostReify() {

  printf( "GetAllocationSize is kept as it was after reification, not before\n" );

  // Unreified soup: the release's own Reify() welds 12 vertices to 4, so the
  // figure a pre-reify reader saw is larger than what the release keeps.
  Geometry unreified = makeSoupTetrahedron();

  uint32_t beforeReify = unreified.GetAllocationSize();

  unreified.ReleaseTopology();

  // The same geometry reified first, as conway's add() does.
  Geometry reified = makeSoupTetrahedron();

  reified.Reify();

  uint32_t afterReify = reified.GetAllocationSize();

  reified.ReleaseTopology();

  check(
    reified.GetAllocationSize() == afterReify,
    "reified before the release: the figure is unchanged" );
  check(
    unreified.GetAllocationSize() == afterReify &&
    unreified.GetAllocationSize() != beforeReify,
    "not reified before: it lands on the post-reify figure, not the one first read" );
}

void countsSurvive() {

  printf( "a released geometry is not read as empty\n" );

  Geometry geometry = makeSoupTetrahedron();

  geometry.Reify();

  uint32_t vertexCount   = geometry.GetVertexCount();
  uint32_t triangleCount = geometry.GetTriangleCount();

  geometry.ReleaseTopology();

  check( geometry.GetVertexCount() == vertexCount, "vertex count survives (the welded 4)" );
  check( geometry.GetTriangleCount() == triangleCount, "triangle count survives" );
  check(
    geometry.GetTriangleCount() * 3 == geometry.GetIndexStream().size(),
    "triangle count matches the index stream" );
  check( !geometry.IsEmpty(), "IsEmpty is false" );

  Geometry clone = geometry.Clone();

  check(
    clone.IsTopologyReleased() && clone.GetVertexStream() == geometry.GetVertexStream(),
    "a clone is released too, with the same stream" );

  // Idempotent: a second release changes nothing.
  geometry.ReleaseTopology();

  check( geometry.GetTriangleCount() == triangleCount, "a second release is a no-op" );

  // Clear() returns it to an ordinary empty geometry.
  geometry.Clear();

  check(
    !geometry.IsTopologyReleased() && geometry.IsEmpty() &&
    geometry.GetVertexStream().empty() && geometry.GetAllocationSize() == 0,
    "Clear() leaves an ordinary empty geometry, recorded bytes included" );
}

void canonicalReadersThrow() {

  printf( "everything that needs the canonical form throws\n" );

  Geometry source = makeSoupTetrahedron();

  Geometry geometry = makeSoupTetrahedron();

  geometry.ReleaseTopology();

  glm::dmat4 shift( 1.0 );

  shift[ 3 ] = glm::dvec4( 1, 0, 0, 1 );

  Geometry::ResetReleasedTopologyViolations();

  checkThrows( [&]() { geometry.Reify( glm::dvec3( 0.5, 0, 0 ) ); }, "Reify at a new offset" );
  checkThrows( [&]() { geometry.ClearReification(); }, "ClearReification" );
  checkThrows( [&]() { geometry.Normalize(); }, "Normalize" );
  checkThrows( [&]() { geometry.GetPoint( 0 ); }, "GetPoint" );
  checkThrows( [&]() { geometry.GetAABB(); }, "GetAABB" );
  checkThrows( [&]() { geometry.ApplyTransform( shift ); }, "ApplyTransform" );
  checkThrows( [&]() { geometry.ApplyRescale( glm::dvec3( 2 ) ); }, "ApplyRescale" );
  checkThrows( [&]() { geometry.AppendGeometry( source ); }, "AppendGeometry into it" );
  checkThrows( [&]() { source.AppendGeometry( geometry ); }, "AppendGeometry from it" );
  checkThrows( [&]() { source.AppendWithTransform( geometry, shift ); }, "AppendWithTransform from it" );
  checkThrows(
    [&]() { source.AppendWithScalingTransform( geometry, shift, 2, 2, 2 ); },
    "AppendWithScalingTransform from it" );
  checkThrows( [&]() { geometry.Cleanup(); }, "Cleanup (the CSG operand gate)" );
  checkThrows( [&]() { geometry.EnableConnectivity(); }, "EnableConnectivity" );
  checkThrows( [&]() { geometry.ReverseFaces(); }, "ReverseFaces" );
  checkThrows( [&]() { geometry.MakeBVH(); }, "MakeBVH" );

  check(
    Geometry::GetReleasedTopologyViolations() == 15,
    "each of the 15 refusals was counted" );

  // The guards refused before mutating: the stream is still served.
  check( !geometry.GetVertexStream().empty(), "the stream survives the refusals" );

  // A normalized geometry keeps answering Normalize() with its centre: that
  // path reads only the recorded centre, not the vertices.
  Geometry normalized = makeSoupTetrahedron();

  glm::dvec3 centre = normalized.Normalize();

  normalized.ReleaseTopology();

  check( normalized.Normalize() == centre, "Normalize after normalizing still returns the centre" );

  // Reads that are allowed are not counted, and the reset zeroes it.
  uint32_t before = Geometry::GetReleasedTopologyViolations();

  normalized.GetVertexStream();
  normalized.GetVertexCount();
  normalized.GeometryToObj( "" );

  check( Geometry::GetReleasedTopologyViolations() == before, "allowed reads are not counted" );

  Geometry::ResetReleasedTopologyViolations();

  check( Geometry::GetReleasedTopologyViolations() == 0, "the reset zeroes the counter" );
}

}  // namespace

int main() {

  streamIsUnchanged();
  bytesAreFreed();
  allocationIdentityIsPostReify();
  countsSurvive();
  canonicalReadersThrow();

  if ( failures > 0 ) {

    printf( "\n%d check(s) failed\n", failures );
    return 1;
  }

  printf( "\nall checks passed\n" );
  return 0;
}
