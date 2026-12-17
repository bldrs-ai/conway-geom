/*
 * A long thin strip on a torus: TriangulateToroidalSurface's rectangle layout
 * (bldrs-ai/conway#736).
 *
 * The face is supercap.step #451's shape: a band of a thin torus (R 8.7,
 * r 0.3) that runs 315 degrees round the ring and 43 degrees round the tube,
 * from the outer equator down. In world terms it is about 48 mm long and
 * 0.23 mm wide.
 *
 * The rectangle layout used to normalize theta and phi to [0, 1] each, which
 * stretched this face about 200:1 before the CDT saw it. Delaunay in that
 * metric joined boundary points 40 degrees apart round the ring; their chords
 * pass inside the ring, deeper than the tube is thick, and the closest-point
 * refinement then pulled their midpoints onto the far side of the tube.
 * Measured on the unfixed engine: 2,596.72 mm2 against about 11, 351
 * spurious edges in face_health.
 *
 * Two assertions, because either alone is passable:
 *
 *   1. Area against the closed form, r * dTheta * ( R * dPhi + r * dSinPhi ).
 *   2. Every triangle's centroid sits in the strip's own phi range: a fold
 *      puts triangles on the inner side of the tube, which no area tolerance
 *      on its own pins down.
 *
 * Standalone by design, like spherical_trim_test.cpp: includes mesh_utils.h
 * directly and links nothing but the Logger stubs below.
 */
#include "conway_geometry/operations/mesh_utils.h"

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

void Logger::logError( const char*, ... ) {}
void Logger::logWarning( const char*, ... ) {}

namespace {

int failures = 0;

void check( bool condition, const std::string& what ) {

  printf( "  %s  %s\n", condition ? "ok  " : "FAIL", what.c_str() );

  if ( !condition ) {
    ++failures;
  }
}

constexpr double PI = 3.14159265358979323846;

using conway::geometry::Geometry;
using conway::geometry::IfcBound3D;
using conway::geometry::IfcBoundType;
using conway::geometry::IfcSurface;
using conway::geometry::TriangulateToroidalSurface;

struct Strip {
  double major;
  double minor;
  double thetaFrom;
  double thetaTo;
  double phiLow;
  double phiHigh;
  int    rail;
  int    arc;
  bool   sameSense;
};

struct Result {
  double area      = 0.0;
  double expected  = 0.0;
  size_t triangles = 0;
  size_t offStrip  = 0;
};

/**
 * Triangulate an iso-rectangle of a torus - two rails at constant phi, two
 * tube arcs at constant theta - and measure it against its closed form,
 * r * dTheta * ( R * dPhi + r * dSinPhi ).
 */
Result triangulateStrip( const Strip& strip ) {

  auto torusPoint = [&]( double theta, double phi ) {

    double planar = strip.major + strip.minor * std::cos( phi );

    return glm::dvec3(
      planar * std::cos( theta ), planar * std::sin( theta ), strip.minor * std::sin( phi ) );
  };

  std::vector< glm::dvec3 > loop;

  const double t0 = strip.thetaFrom;
  const double t1 = strip.thetaTo;
  const double p0 = strip.phiLow;
  const double p1 = strip.phiHigh;

  for ( int step = 0; step < strip.rail; ++step ) {
    loop.push_back( torusPoint( t0 + ( t1 - t0 ) * step / strip.rail, p1 ) );
  }
  for ( int step = 0; step < strip.arc; ++step ) {
    loop.push_back( torusPoint( t1, p1 + ( p0 - p1 ) * step / strip.arc ) );
  }
  for ( int step = 0; step < strip.rail; ++step ) {
    loop.push_back( torusPoint( t1 - ( t1 - t0 ) * step / strip.rail, p0 ) );
  }
  for ( int step = 0; step < strip.arc; ++step ) {
    loop.push_back( torusPoint( t0, p0 + ( p1 - p0 ) * step / strip.arc ) );
  }

  IfcSurface surface;

  surface.transformation              = glm::dmat4( 1.0 );
  surface.ToroidalSurface.Active      = true;
  surface.ToroidalSurface.MajorRadius = strip.major;
  surface.ToroidalSurface.MinorRadius = strip.minor;
  surface.sameSense                   = strip.sameSense;
  surface.sameSenseKnown              = true;

  IfcBound3D bound;

  bound.type         = IfcBoundType::OUTERBOUND;
  bound.orientation  = true;
  bound.curve.points = loop;

  std::vector< IfcBound3D > bounds = { bound };

  Geometry geometry;

  TriangulateToroidalSurface( geometry, bounds, surface, 0.0 );

  Result result;

  result.expected =
    strip.minor * ( t1 - t0 ) *
    ( strip.major * ( p1 - p0 ) + strip.minor * ( std::sin( p1 ) - std::sin( p0 ) ) );
  result.triangles = geometry.triangles.size();

  // Half a degree of slack on phi: a flat facet's centroid sits a hair off
  // the surface, and the rails themselves are at the range's ends.
  const double slack = 0.5 * PI / 180.0;

  for ( const auto& triangle : geometry.triangles ) {

    const glm::dvec3 a = geometry.vertices[ triangle.vertices[ 0 ] ];
    const glm::dvec3 b = geometry.vertices[ triangle.vertices[ 1 ] ];
    const glm::dvec3 c = geometry.vertices[ triangle.vertices[ 2 ] ];

    result.area += 0.5 * glm::length( glm::cross( b - a, c - a ) );

    const glm::dvec3 centroid = ( a + b + c ) / 3.0;
    const double     planar   = std::sqrt( centroid.x * centroid.x + centroid.y * centroid.y );

    // Measured from the low rail so a range that runs past +-pi still reads
    // as one interval.
    double phi = std::atan2( centroid.z, planar - strip.major ) - p0;

    phi = std::fmod( phi + 4.0 * PI, 2.0 * PI );

    if ( phi > ( p1 - p0 ) + slack && phi < 2.0 * PI - slack ) {
      ++result.offStrip;
    }
  }

  return result;
}

void report( const char* name, const Result& result, double tolerance ) {

  char what[ 200 ];

  snprintf( what, sizeof( what ), "%s: area %.4f vs closed form %.4f",
            name, result.area, result.expected );
  check( std::abs( result.area - result.expected ) < tolerance * result.expected, what );

  snprintf( what, sizeof( what ), "%s: %zu of %zu triangles off the strip's side of the tube",
            name, result.offStrip, result.triangles );
  check( result.triangles > 0 && result.offStrip == 0, what );
}

/**
 * supercap.step #451: 315 degrees round a thin ring (R 8.7, r 0.3), 43 round
 * the tube from the outer equator down. The unfixed layout stretched it about
 * 200:1 and the refinement folded it onto the far side of the tube: 1,168.77
 * here (2,596.72 on the model's own boundary) against 11.11.
 */
void testLongThinStripStaysOnItsSide() {

  printf( "long thin strip on a torus (#736, supercap #451)\n" );

  report( "supercap #451", triangulateStrip( {
      8.7, 0.3,
      22.5 * PI / 180.0, ( 360.0 - 22.5 ) * PI / 180.0,
      -43.0 * PI / 180.0, 0.0,
      64, 20, true } ),
    0.01 );
}

/**
 * nist_ctc_05_asme1_ap203 #584: a quarter of the tube (phi 90 to 180, the
 * inner top) over 123 degrees of a fatter ring (R 6.25, r 0.25), inward
 * facing. About 33:1, so it is the moderate case beside supercap's 200:1: the
 * one a layout fix for the thin strip must not make worse.
 *
 * Sampled at 96 points a rail, not the model's 23. At 23 the rail on top of
 * the tube (phi 90) chords inward across it and the polyline itself encloses
 * 1.1% less than the surface - a sampling fact no layout can recover, which
 * would hide what this test is for.
 */
void testQuarterTubeBandKeepsItsArea() {

  printf( "quarter-tube band on a torus (#736, ctc_05 #584)\n" );

  report( "ctc_05 #584", triangulateStrip( {
      6.25, 0.25,
      -151.3146 * PI / 180.0, -28.6854 * PI / 180.0,
      90.0 * PI / 180.0, 180.0 * PI / 180.0,
      96, 24, false } ),
    0.003 );
}

}  // namespace

int main() {

  testLongThinStripStaysOnItsSide();
  testQuarterTubeBandKeepsItsArea();

  if ( failures > 0 ) {
    printf( "\n%d check(s) failed\n", failures );
    return 1;
  }

  printf( "\nall checks passed\n" );

  return 0;
}
