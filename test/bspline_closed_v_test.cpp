/*
 * TriangulateBspline on a surface closed in V only (bldrs-ai/conway#736).
 *
 * nist_ctc_02_asme1_ap203's ADVANCED_FACE #1167 and #1169 are bands round a
 * B_SPLINE_SURFACE_WITH_KNOTS declared (u_closed .F., v_closed .T.): linear in
 * u, cubic round v, each face bounded by two loops that each go once round
 * the v closure. Every path in TriangulateBspline that understands a closed
 * parameter reads it as u, so the face went to earcut, which filled the
 * (u, v) chart with chords across the tube: 42,045 and 136,202 mm2 for two
 * faces OCCT measures at 7,980.
 *
 * The fix hands such a face on with u and v swapped. This pins:
 *
 *   - the band's area against its closed form, for both face senses;
 *   - that every triangle is wound as the closed-in-u path winds the same
 *     face, relative to each surface's own normal S_u x S_v. The swap
 *     mirrors the chart, and the UV append orients by the chart's winding,
 *     so a missing parity flip turns every triangle inside out.
 *
 *     The reference is the closed-in-u path, not a reading of same_sense
 *     written here: that path is what every b-spline tube in the corpus
 *     already takes, and on it a .T. face comes out wound against S_u x S_v.
 *     The swapped path is checked against the same thing on a real model:
 *     nist_ctc_02_ap203 with the fix measures a signed volume of
 *     47,104,629 mm3 against OCCT's 47,102,145, where either band wound
 *     inside out would move it by about 640,000;
 *   - that the closed-in-v surface and the same surface written closed in u
 *     (the path that already worked) mesh to the same area.
 *
 * The surface is an exact rational tube: the standard 9-point NURBS circle
 * round v, degree 1 along u. Standalone, like the other mesh_utils tests: it
 * includes the header and stubs the Logger.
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

constexpr double PI     = 3.141592653589793;
constexpr double TWO_PI = 2.0 * PI;
constexpr double RADIUS = 120.0;
constexpr double LENGTH = 36.0;

/** The band runs from this fraction of the tube's length to its end. */
constexpr double BAND_START = 0.25;

/** Samples round each bound, as a STEP circle edge would arrive. */
constexpr int RING_SAMPLES = 64;

/** One control "column" of the exact NURBS circle in the plane x = `x`. */
void circleColumn(
    double x, std::vector< glm::dvec3 >& points, std::vector< double >& weights ) {

  const double corner = std::sqrt( 0.5 );
  const double ys[ 9 ] = { 1, 1, 0, -1, -1, -1, 0, 1, 1 };
  const double zs[ 9 ] = { 0, 1, 1, 1, 0, -1, -1, -1, 0 };

  for ( int at = 0; at < 9; ++at ) {
    points.push_back( { x, RADIUS * ys[ at ], RADIUS * zs[ at ] } );
    weights.push_back( ( at % 2 ) == 1 ? corner : 1.0 );
  }
}

/**
 * The tube as the extractor hands it over. `closedInV` writes the circle in v
 * (two rows of nine), as ctc_02 does; otherwise in u (nine rows of two).
 */
IfcSurface makeTube( bool closedInV, bool sameSense ) {

  IfcSurface surface;

  surface.transformation        = glm::dmat4( 1.0 );
  surface.sameSense             = sameSense;
  surface.sameSenseKnown        = true;
  surface.BSplineSurface.Active = true;

  std::vector< glm::dvec3 > start, end;
  std::vector< double >     startWeights, endWeights;

  circleColumn( 0.0, start, startWeights );
  circleColumn( LENGTH, end, endWeights );

  const std::vector< glm::f64 > circleKnots   = { 0.0, 0.25, 0.5, 0.75, 1.0 };
  const std::vector< glm::f64 > circleMults   = { 3, 2, 2, 2, 3 };
  const std::vector< glm::f64 > straightKnots = { 0.0, 1.0 };
  const std::vector< glm::f64 > straightMults = { 2, 2 };

  if ( closedInV ) {

    surface.BSplineSurface.UDegree = 1;
    surface.BSplineSurface.VDegree = 2;
    surface.BSplineSurface.ControlPoints = { start, end };
    surface.BSplineSurface.WeightPoints  = { startWeights, endWeights };
    surface.BSplineSurface.UKnots        = straightKnots;
    surface.BSplineSurface.UMultiplicity = straightMults;
    surface.BSplineSurface.VKnots        = circleKnots;
    surface.BSplineSurface.VMultiplicity = circleMults;
    surface.BSplineSurface.ClosedU       = false;
    surface.BSplineSurface.ClosedV       = true;

  } else {

    surface.BSplineSurface.UDegree = 2;
    surface.BSplineSurface.VDegree = 1;

    for ( int at = 0; at < 9; ++at ) {
      surface.BSplineSurface.ControlPoints.push_back( { start[ at ], end[ at ] } );
      surface.BSplineSurface.WeightPoints.push_back(
        { startWeights[ at ], endWeights[ at ] } );
    }

    surface.BSplineSurface.UKnots        = circleKnots;
    surface.BSplineSurface.UMultiplicity = circleMults;
    surface.BSplineSurface.VKnots        = straightKnots;
    surface.BSplineSurface.VMultiplicity = straightMults;
    surface.BSplineSurface.ClosedU       = true;
    surface.BSplineSurface.ClosedV       = false;
  }

  return surface;
}

/** A ring round the tube at `x`, closed by repeating its head. */
IfcBound3D ring( double x, bool forward, IfcBoundType type ) {

  IfcBound3D bound;

  bound.type        = type;
  bound.orientation = true;

  for ( int at = 0; at <= RING_SAMPLES; ++at ) {

    const double angle =
      TWO_PI * static_cast< double >( forward ? at : RING_SAMPLES - at ) / RING_SAMPLES;

    bound.curve.points.push_back(
      { x, RADIUS * std::cos( angle ), RADIUS * std::sin( angle ) } );
  }

  return bound;
}

struct Result {
  double area           = 0.0;
  size_t triangles      = 0;
  size_t againstOutward = 0;
};

/**
 * Mesh the band and measure it. `againstOutward` counts triangles wound
 * against the radial direction from the tube axis.
 */
Result meshBand( bool closedInV, bool sameSense ) {

  IfcSurface surface = makeTube( closedInV, sameSense );

  std::vector< IfcBound3D > bounds = {
    ring( BAND_START * LENGTH, true, IfcBoundType::OUTERBOUND ),
    ring( LENGTH, false, IfcBoundType::BOUND ),
  };

  Geometry geometry;

  conway::geometry::TriangulateBspline( geometry, bounds, surface, 1.0, 2.0 * RADIUS );

  Result result;

  for ( const auto& triangle : geometry.triangles ) {

    const glm::dvec3 a = geometry.vertices[ triangle.vertices[ 0 ] ];
    const glm::dvec3 b = geometry.vertices[ triangle.vertices[ 1 ] ];
    const glm::dvec3 c = geometry.vertices[ triangle.vertices[ 2 ] ];

    const glm::dvec3 winding  = glm::cross( b - a, c - a );
    const glm::dvec3 centroid = ( a + b + c ) / 3.0;
    const glm::dvec3 radial( 0.0, centroid.y, centroid.z );

    result.area += 0.5 * glm::length( winding );

    if ( glm::dot( winding, radial ) < 0.0 ) {
      ++result.againstOutward;
    }

    ++result.triangles;
  }

  return result;
}

/**
 * Which way this surface's own normal S_u x S_v points: +1 outward, -1 in.
 * Asked of the surface rather than assumed, so the sense expectation below
 * follows the parameterisation the test built.
 */
double surfaceNormalSign( bool closedInV ) {

  IfcSurface surface = makeTube( closedInV, true );

  tinynurbs::RationalSurface3d nurbs;

  nurbs.degree_u = surface.BSplineSurface.UDegree;
  nurbs.degree_v = surface.BSplineSurface.VDegree;

  const size_t rows    = surface.BSplineSurface.ControlPoints.size();
  const size_t columns = surface.BSplineSurface.ControlPoints[ 0 ].size();

  std::vector< glm::dvec3 > points;
  std::vector< double >     weights;

  for ( size_t row = 0; row < rows; ++row ) {
    for ( size_t column = 0; column < columns; ++column ) {
      points.push_back( surface.BSplineSurface.ControlPoints[ row ][ column ] );
      weights.push_back( surface.BSplineSurface.WeightPoints[ row ][ column ] );
    }
  }

  nurbs.control_points = tinynurbs::array2( rows, columns, points );
  nurbs.weights        = tinynurbs::array2( rows, columns, weights );

  auto expand = []( const std::vector< glm::f64 >& values,
                    const std::vector< glm::f64 >& multiplicities ) {
    std::vector< double > flat;
    for ( size_t at = 0; at < values.size(); ++at ) {
      for ( int repeat = 0; repeat < static_cast< int >( multiplicities[ at ] ); ++repeat ) {
        flat.push_back( values[ at ] );
      }
    }
    return flat;
  };

  nurbs.knots_u = expand( surface.BSplineSurface.UKnots, surface.BSplineSurface.UMultiplicity );
  nurbs.knots_v = expand( surface.BSplineSurface.VKnots, surface.BSplineSurface.VMultiplicity );

  const glm::dvec3 point  = tinynurbs::surfacePoint( nurbs, 0.3, 0.1 );
  const glm::dvec3 normal = tinynurbs::surfaceNormal( nurbs, 0.3, 0.1 );

  return glm::dot( normal, glm::dvec3( 0.0, point.y, point.z ) ) > 0.0 ? 1.0 : -1.0;
}

}  // namespace

int main() {

  // The polyline-bounded band: the rings are RING_SAMPLES-gons, so the band
  // is a prism side, not a cylinder side.
  const double perimeter = 2.0 * RING_SAMPLES * RADIUS * std::sin( PI / RING_SAMPLES );
  const double expected  = perimeter * ( 1.0 - BAND_START ) * LENGTH;

  printf( "=== band on a tube closed in v only ===\n" );

  for ( bool sameSense : { true, false } ) {

    const Result inV = meshBand( true, sameSense );
    const Result inU = meshBand( false, sameSense );

    const std::string sense = sameSense ? ".T." : ".F.";

    char line[ 256 ];

    snprintf( line, sizeof( line ),
      "%s: area %.2f vs closed form %.2f (within 1%%)",
      sense.c_str(), inV.area, expected );
    check( std::abs( inV.area - expected ) < expected * 0.01, line );

    snprintf( line, sizeof( line ),
      "%s: closed in v %.2f vs closed in u %.2f (within 0.5%%)",
      sense.c_str(), inV.area, inU.area );
    check( std::abs( inV.area - inU.area ) < inU.area * 0.005, line );

    // Triangles wound ALONG each surface's own normal. The two surfaces'
    // normals are opposite, so the same count against each says the two
    // paths treat the face sense the same way.
    const size_t alongV =
      surfaceNormalSign( true ) > 0.0 ?
        inV.triangles - inV.againstOutward : inV.againstOutward;
    const size_t alongU =
      surfaceNormalSign( false ) > 0.0 ?
        inU.triangles - inU.againstOutward : inU.againstOutward;

    snprintf( line, sizeof( line ),
      "%s: wound along S_u x S_v: %zu of %zu closed in v, %zu of %zu closed in u",
      sense.c_str(), alongV, inV.triangles, alongU, inU.triangles );
    check(
      inV.triangles > 0 && inU.triangles > 0 &&
        ( alongV == 0 ) == ( alongU == 0 ) &&
        ( alongV == 0 || alongV == inV.triangles ) &&
        ( alongU == 0 || alongU == inU.triangles ),
      line );
  }

  if ( failures != 0 ) {
    printf( "%d check(s) failed\n", failures );
    return 1;
  }

  printf( "all checks passed\n" );

  return 0;
}
