/*
 * A thin crescent on a cylinder, and on a cone (bldrs-ai/conway#736).
 *
 * nist_ctc_02_asme1_rc's cylinder faces #13422, #16144, #13073, #15204,
 * #16466 and #16538 are crescents: a 300 degree arc of a radius 30 circle
 * along the top, and a B-spline that dips at most 4.96 mm below it and comes
 * back. About 157 mm round, at most 5 mm tall. OCCT measures 443.82 mm2 each;
 * conway emitted 6,998.86 for every one.
 *
 * triangulateUnwrappedLoops laid the crescent out with theta and the axial
 * coordinate each normalised to [0, 1] - a layout stretched about 32:1.
 * Delaunay in that layout joined points 190 degrees apart, those chords pass
 * through the cylinder, and the radial refinement projected their midpoints
 * onto the 60 degrees of cylinder the face does not cover. The layout now
 * never stretches the axial coordinate past its true length, when the caller
 * passes the surface's lengths, which the cylinder and cone paths do.
 *
 * Pinned here, for both surfaces: the crescent's area against its closed form,
 * and that no emitted vertex lies in the angular gap the face does not cover.
 *
 * And the other side of that rule: a long quarter-round fillet strip, which
 * the layout must still compress along the axis. Laid out aspect-true it
 * pleats like a Schwarz lantern and comes out LARGER than the surface it is
 * inscribed in - nist_ctc_05_rd's fillet #4741 read 894.14 mm2 that way
 * against OCCT's 889.56. Pinned: the strip's area lies between its inscribed
 * prism and the exact surface.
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

constexpr double RADIUS = 30.0;

/** The crescent's angular extent, and where it starts. */
constexpr double SWEEP = 300.0 * PI / 180.0;
constexpr double START = 30.0 * PI / 180.0;

/** The lower edge's deepest dip below the arc, at mid-sweep. */
constexpr double DEPTH = 4.96;

/** Samples along each of the crescent's two edges, as ctc_02_rc has. */
constexpr int EDGE_SAMPLES = 45;

/** Half-angle of the cone, for the second case. */
constexpr double CONE_HALF_ANGLE = 3.0 * PI / 180.0;

/** Radius of the surface at axial `z` - constant on the cylinder. */
double radiusAt( bool cone, double z ) {
  return cone ? RADIUS + z * std::tan( CONE_HALF_ANGLE ) : RADIUS;
}

glm::dvec3 onSurface( bool cone, double angle, double z ) {

  const double radius = radiusAt( cone, z );

  return { radius * std::cos( angle ), radius * std::sin( angle ), z };
}

/**
 * The crescent: along the top at z = 0 the long way round, then back along a
 * lower edge at z = -DEPTH sin(pi s). Closed by repeating its head.
 */
IfcBound3D crescent( bool cone ) {

  IfcBound3D bound;

  bound.type        = IfcBoundType::OUTERBOUND;
  bound.orientation = true;

  for ( int at = 0; at < EDGE_SAMPLES; ++at ) {
    const double s = static_cast< double >( at ) / EDGE_SAMPLES;
    bound.curve.points.push_back( onSurface( cone, START + SWEEP * s, 0.0 ) );
  }

  for ( int at = EDGE_SAMPLES; at > 0; --at ) {
    const double s = static_cast< double >( at ) / EDGE_SAMPLES;
    bound.curve.points.push_back(
      onSurface( cone, START + SWEEP * s, -DEPTH * std::sin( PI * s ) ) );
  }

  bound.curve.points.push_back( bound.curve.points.front() );

  return bound;
}

IfcSurface surfaceFor( bool cone ) {

  IfcSurface surface;

  surface.transformation = glm::dmat4( 1.0 );
  surface.sameSense      = true;
  surface.sameSenseKnown = true;

  if ( cone ) {
    surface.ConicalSurface.Active    = true;
    surface.ConicalSurface.Radius    = RADIUS;
    surface.ConicalSurface.SemiAngle = CONE_HALF_ANGLE;  // radians, as the triangulator reads it
  } else {
    surface.CylinderSurface.Active = true;
    surface.CylinderSurface.Radius = RADIUS;
  }

  return surface;
}

void run( bool cone ) {

  printf( "=== crescent on a %s ===\n", cone ? "cone" : "cylinder" );

  IfcSurface surface = surfaceFor( cone );

  std::vector< IfcBound3D > bounds = { crescent( cone ) };

  Geometry geometry;

  if ( cone ) {
    conway::geometry::TriangulateConicalSurface( geometry, bounds, surface, 2.0 * RADIUS );
  } else {
    conway::geometry::TriangulateCylindricalSurface( geometry, bounds, surface, 2.0 * RADIUS );
  }

  double area = 0.0;

  for ( const auto& triangle : geometry.triangles ) {

    const glm::dvec3 a = geometry.vertices[ triangle.vertices[ 0 ] ];
    const glm::dvec3 b = geometry.vertices[ triangle.vertices[ 1 ] ];
    const glm::dvec3 c = geometry.vertices[ triangle.vertices[ 2 ] ];

    area += 0.5 * glm::length( glm::cross( b - a, c - a ) );
  }

  // Vertices in the 60 degree gap the crescent leaves, with a degree of slack
  // for the corners themselves.
  size_t inGap = 0;

  for ( const glm::dvec3& vertex : geometry.vertices ) {

    double angle = std::atan2( vertex.y, vertex.x ) - START;

    while ( angle < 0.0 ) {
      angle += 2.0 * PI;
    }

    if ( angle > SWEEP + PI / 180.0 && angle < 2.0 * PI - PI / 180.0 ) {
      ++inGap;
    }
  }

  // Closed form, to first order in the cone's half-angle: the depth profile
  // DEPTH sin(pi s) over an arc of RADIUS * SWEEP, scaled by the slant on a
  // cone. The dip moves the cone's radius by under 0.3 mm of 30, so the
  // first-order term is well inside the tolerance.
  const double slant    = cone ? 1.0 / std::cos( CONE_HALF_ANGLE ) : 1.0;
  const double expected = RADIUS * SWEEP * DEPTH * ( 2.0 / PI ) * slant;

  char line[ 256 ];

  snprintf( line, sizeof( line ),
    "area %.2f vs closed form %.2f (within 1.5%%)", area, expected );
  check( geometry.triangles.size() > 0 &&
           std::abs( area - expected ) < expected * 0.015, line );

  snprintf( line, sizeof( line ),
    "%zu of %zu vertices in the 60 degree gap the face does not cover",
    inGap, geometry.vertices.size() );
  check( inGap == 0, line );
}

/** The fillet strip: a quarter round of radius FILLET_RADIUS, FILLET_LENGTH long. */
constexpr double FILLET_RADIUS  = 6.35;
constexpr double FILLET_LENGTH  = 89.0;
constexpr int    FILLET_SAMPLES = 16;  // segments per end arc, as ctc_05_rd has

/**
 * Both ends are cut on a slant, as ctc_05_rd's are where the fillet meets a
 * chamfer: an end moves this many radii along the axis as it goes round. The
 * same slant at both ends leaves every generator FILLET_LENGTH long, so the
 * closed forms below hold. Square ends would not show the fault - their
 * aspect-true CDT happens to be a ladder too.
 */
constexpr double FILLET_SLANT = 0.6;

void runFillet() {

  printf( "=== quarter-round fillet strip on a cylinder ===\n" );

  IfcSurface surface;

  surface.transformation         = glm::dmat4( 1.0 );
  surface.sameSense              = true;
  surface.sameSenseKnown         = true;
  surface.CylinderSurface.Active = true;
  surface.CylinderSurface.Radius = FILLET_RADIUS;

  IfcBound3D bound;

  bound.type        = IfcBoundType::OUTERBOUND;
  bound.orientation = true;

  auto arcPoint = [&]( int at, double z ) {
    const double angle = 0.5 * PI * at / FILLET_SAMPLES;
    return glm::dvec3(
      FILLET_RADIUS * std::cos( angle ),
      FILLET_RADIUS * std::sin( angle ),
      z + FILLET_SLANT * FILLET_RADIUS * std::sin( angle ) );
  };

  for ( int at = 0; at <= FILLET_SAMPLES; ++at ) {
    bound.curve.points.push_back( arcPoint( at, 0.0 ) );
  }

  for ( int at = FILLET_SAMPLES; at >= 0; --at ) {
    bound.curve.points.push_back( arcPoint( at, FILLET_LENGTH ) );
  }

  bound.curve.points.push_back( bound.curve.points.front() );

  std::vector< IfcBound3D > bounds = { bound };

  Geometry geometry;

  conway::geometry::TriangulateCylindricalSurface(
    geometry, bounds, surface, FILLET_LENGTH );

  printf( "  %zu vertices, %zu triangles\n",
    geometry.vertices.size(), geometry.triangles.size() );

  double area = 0.0;

  for ( const auto& triangle : geometry.triangles ) {

    const glm::dvec3 a = geometry.vertices[ triangle.vertices[ 0 ] ];
    const glm::dvec3 b = geometry.vertices[ triangle.vertices[ 1 ] ];
    const glm::dvec3 c = geometry.vertices[ triangle.vertices[ 2 ] ];

    area += 0.5 * glm::length( glm::cross( b - a, c - a ) );
  }

  const double exact = 0.5 * PI * FILLET_RADIUS * FILLET_LENGTH;
  const double prism =
    FILLET_SAMPLES * 2.0 * FILLET_RADIUS *
    std::sin( 0.25 * PI / FILLET_SAMPLES ) * FILLET_LENGTH;

  char line[ 256 ];

  snprintf( line, sizeof( line ),
    "area %.3f between the inscribed prism %.3f and the surface %.3f",
    area, prism, exact );
  check( geometry.triangles.size() > 0 &&
           area > prism * ( 1.0 - 1e-6 ) && area < exact, line );
}

}  // namespace

int main() {

  run( false );
  run( true );
  runFillet();

  if ( failures != 0 ) {
    printf( "%d check(s) failed\n", failures );
    return 1;
  }

  printf( "all checks passed\n" );

  return 0;
}
