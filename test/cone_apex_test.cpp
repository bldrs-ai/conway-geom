/*
 * Cone faces that reach their apex (bldrs-ai/conway#898).
 *
 * A cone face with a boundary point on its axis cannot take the (theta, t)
 * unwrap - theta is undefined at the apex - so TriangulateConicalSurface
 * meshes it in an axial projection, (dx, dy) / maxR, with the apex at the
 * centre. Its refinement used to lift each split point from the 3D chord
 * midpoint, keeping that midpoint's height and only pushing it out to the
 * cone's radius there. Earcut joins rim points across the projected disk, and
 * a chord between two rim points never leaves the rim's plane that way: its
 * midpoints slide onto the rim, and the face keeps a fan of flat slivers in
 * the base plane. nist_ctc_02_asme1_rc face #10354 - half a cone from its
 * apex, the shape below - came out 55.92 mm2 with 182 degenerate triangles
 * against OCCT's 46.73; nist_ctc_04 #1381, a whole cone bounded by its rim
 * and a one-point apex loop, 138.71 against 134.15.
 *
 * Split points are now lifted from their parameter: on one nappe the
 * projected radius fixes the height, and the boundary says which way the
 * cone opens. Pinned, for the half cone and the whole one, each opening along
 * +z and narrowing along it (negative SemiAngle, where a taper taken from
 * |SemiAngle| alone reflects every split point across the placement plane):
 *
 *   - the area lies between the pyramid inscribed in the sampled rim (what
 *     the boundary allows) and the exact cone;
 *   - every vertex is on the cone;
 *   - no triangle lies flat in the rim's plane, and none is degenerate.
 *
 * Standalone, like the other mesh_utils tests.
 */
#include "conway_geometry/operations/mesh_utils.h"

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

void Logger::logError( const char*, ... ) {}
void Logger::logWarning( const char*, ... ) {}

namespace {

using conway::geometry::Geometry;
using conway::geometry::IfcBound3D;
using conway::geometry::IfcBoundType;
using conway::geometry::IfcSurface;

int failures = 0;

void check( bool condition, const std::string& what ) {

  printf( "  %s  %s\n", condition ? "ok  " : "FAIL", what.c_str() );

  if ( !condition ) {
    ++failures;
  }
}

constexpr double PI = 3.141592653589793;

/** ctc_02_rc #10354's cone: radius at the placement, half-angle. */
constexpr double RADIUS     = 3.138262877374;
constexpr double HALF_ANGLE = 59.0 * PI / 180.0;

/** The rim the face is cut off at, and the samples along it. */
constexpr double RIM_RADIUS  = 5.05;
constexpr int    RIM_SEGMENTS = 24;

const double TAPER = std::tan( HALF_ANGLE );

/**
 * +1 for a cone that opens along +z (positive SemiAngle, the STEP
 * convention), -1 for one that narrows along it (negative SemiAngle, apex on
 * the +z side), which some exporters write.
 */
double opening = 1.0;

/** Radius = RADIUS + opening * TAPER * z. */
double apexZ() { return -RADIUS / ( opening * TAPER ); }
double rimZ()  { return ( RIM_RADIUS - RADIUS ) / ( opening * TAPER ); }

glm::dvec3 rimPoint( double angle ) {
  return { RIM_RADIUS * std::cos( angle ), RIM_RADIUS * std::sin( angle ), rimZ() };
}

IfcSurface cone() {

  IfcSurface surface;

  surface.transformation = glm::dmat4( 1.0 );
  surface.sameSense      = true;
  surface.sameSenseKnown = true;

  surface.ConicalSurface.Active    = true;
  surface.ConicalSurface.Radius    = RADIUS;
  surface.ConicalSurface.SemiAngle = opening * HALF_ANGLE;

  return surface;
}

/**
 * Mesh `bounds` on the cone and check it against a rim of `sweep` radians
 * sampled with RIM_SEGMENTS chords.
 */
void run( const char* name, const std::vector< IfcBound3D >& bounds, double sweep ) {

  printf( "=== %s ===\n", name );

  IfcSurface surface = cone();
  Geometry   geometry;

  conway::geometry::TriangulateConicalSurface(
    geometry, bounds, surface, 2.0 * RIM_RADIUS );

  const glm::dvec3 apex( 0.0, 0.0, apexZ() );
  const double RIM_Z = rimZ();

  double area      = 0.0;
  size_t flatInRim = 0;
  size_t degenerate = 0;

  for ( const auto& triangle : geometry.triangles ) {

    const glm::dvec3 a = geometry.vertices[ triangle.vertices[ 0 ] ];
    const glm::dvec3 b = geometry.vertices[ triangle.vertices[ 1 ] ];
    const glm::dvec3 c = geometry.vertices[ triangle.vertices[ 2 ] ];

    const double triangleArea = 0.5 * glm::length( glm::cross( b - a, c - a ) );

    area += triangleArea;

    // A triangle with two corners at one point is the loop's closing
    // duplicate (the apex is listed at both ends), which the weld removes;
    // a sliver with three distinct corners is what the old lift made.
    const auto same = []( const glm::dvec3& p, const glm::dvec3& q ) {
      return glm::length( p - q ) < 1e-12;
    };
    const bool sharesCorner = same( a, b ) || same( b, c ) || same( c, a );

    if ( triangleArea < 1e-9 && !sharesCorner ) {
      ++degenerate;
    }

    const double rimTolerance = 1e-9;

    if ( std::abs( a.z - RIM_Z ) < rimTolerance &&
         std::abs( b.z - RIM_Z ) < rimTolerance &&
         std::abs( c.z - RIM_Z ) < rimTolerance ) {
      ++flatInRim;
    }
  }

  double worstOffSurface = 0.0;

  for ( const glm::dvec3& vertex : geometry.vertices ) {

    const double expectedRadius = RADIUS + opening * vertex.z * TAPER;

    worstOffSurface = std::max(
      worstOffSurface,
      std::abs( std::hypot( vertex.x, vertex.y ) - expectedRadius ) );
  }

  // Inscribed pyramid over the sampled rim, and the exact cone.
  const double chordAngle = sweep / RIM_SEGMENTS;
  double pyramid = 0.0;

  for ( int at = 0; at < RIM_SEGMENTS; ++at ) {

    const glm::dvec3 p = rimPoint( chordAngle * at );
    const glm::dvec3 q = rimPoint( chordAngle * ( at + 1 ) );

    pyramid += 0.5 * glm::length( glm::cross( p - apex, q - apex ) );
  }

  const double slant = RIM_RADIUS / std::sin( HALF_ANGLE );
  const double exact = 0.5 * sweep * RIM_RADIUS * slant;

  char line[ 256 ];

  snprintf( line, sizeof( line ),
    "area %.3f: within 0.1%% of the inscribed pyramid %.3f, at most the cone %.3f",
    area, pyramid, exact );
  check( geometry.triangles.size() > 0 &&
           area >= pyramid * ( 1.0 - 1e-3 ) && area <= exact * ( 1.0 + 1e-9 ),
         line );

  snprintf( line, sizeof( line ),
    "every vertex on the cone: worst %.2e", worstOffSurface );
  check( worstOffSurface < 1e-9, line );

  snprintf( line, sizeof( line ),
    "%zu of %zu triangles flat in the rim's plane", flatInRim,
    geometry.triangles.size() );
  check( flatInRim == 0, line );

  snprintf( line, sizeof( line ),
    "%zu of %zu triangles degenerate slivers", degenerate, geometry.triangles.size() );
  check( degenerate == 0, line );
}

}  // namespace

int main() {

  for ( double sense : { 1.0, -1.0 } ) {

  opening = sense;

  const glm::dvec3 apex( 0.0, 0.0, apexZ() );
  const std::string which =
    sense > 0.0 ? " (opening along +z)" : " (narrowing along +z, negative SemiAngle)";

  // Half a cone, as ctc_02_rc #10354: apex, out along a generator to the
  // rim, round half the rim, back down the opposite generator. Closed by
  // repeating its head, as the extractor hands it over.
  {
    IfcBound3D bound;

    bound.type        = IfcBoundType::OUTERBOUND;
    bound.orientation = true;

    bound.curve.points.push_back( apex );

    for ( int at = 0; at <= RIM_SEGMENTS; ++at ) {
      bound.curve.points.push_back( rimPoint( PI - PI * at / RIM_SEGMENTS ) );
    }

    bound.curve.points.push_back( apex );

    run( ( "half cone from its apex" + which ).c_str(), { bound }, PI );
  }

  // A whole cone, as ctc_04 #1381: the rim, and the apex as a one-point loop.
  {
    IfcBound3D rim;

    rim.type        = IfcBoundType::OUTERBOUND;
    rim.orientation = true;

    for ( int at = 0; at < RIM_SEGMENTS; ++at ) {
      rim.curve.points.push_back( rimPoint( 2.0 * PI * at / RIM_SEGMENTS ) );
    }

    IfcBound3D apexLoop;

    apexLoop.type        = IfcBoundType::BOUND;
    apexLoop.orientation = true;
    apexLoop.curve.points.push_back( apex );

    run( ( "whole cone, rim and apex loop" + which ).c_str(), { rim, apexLoop }, 2.0 * PI );
  }

  }

  if ( failures != 0 ) {
    printf( "%d check(s) failed\n", failures );
    return 1;
  }

  printf( "all checks passed\n" );

  return 0;
}
