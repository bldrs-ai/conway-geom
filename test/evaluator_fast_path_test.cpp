/*
 * Bitwise-equality tests for RationalSurfaceEvaluator's shared-basis paths
 * (conway_geometry/operations/nurbs_utils.h), added for bldrs-ai/conway#866.
 *
 * Four functions there replace slower ones and claim to return EXACTLY what
 * the slower one did, bit for bit, because the inverse solve and the shading
 * normals feed the regression digest and the GLB:
 *
 *   - normal( u, v ) on the fast path, against tinynurbs::surfaceNormal on the
 *     same clamped parameters (what normal() returned before it had a fast
 *     path, including the non-finite -> zero mapping);
 *   - pointKeepingBasis( u, v ), against point( u, v );
 *   - tangentFromBasis( basis kept at u, v ), against tangent( u, v );
 *   - partialsFromBasis( basis kept at u, v ), against partials( u, v ) -
 *     and partials() against tinynurbs::surfaceDerivatives, to rounding.
 *
 * Equality is tested on the bit patterns (memcmp), not with a tolerance: a
 * tolerance would pass a change that moves a digest row. The surfaces are
 * random - rational and polynomial, degrees 1..6 in each direction, clamped
 * knot vectors with repeated interior knots (including full-multiplicity
 * ones, where the two sides of a knot are different polynomials) - and the
 * parameters include every knot, both domain ends, points a few ulps either
 * side of a knot, and uniform random ones.
 *
 * RED-PROOF (each run, then reverted): swapping the cross product to
 * `glm::cross( du3, dv3 )` in normal() fails 2,444,816 of 9,798,608 checks;
 * dividing S_u by w instead of multiplying by its reciprocal in
 * firstDerivatives() fails 696,034; ending pointKeepingBasis with
 * `* ( 1.0 / pointw.w )` instead of point()'s division fails 869,567.
 *
 * Standalone by design: includes the header directly and links nothing,
 * matching the other tests in run_native_tests.sh.
 */
#include "conway_geometry/operations/nurbs_utils.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>
#include <vector>

namespace {

using conway::geometry::RationalSurfaceEvaluator;

int      failures = 0;
uint64_t compared = 0;

bool sameBits( const glm::dvec3& a, const glm::dvec3& b ) {
  return std::memcmp( &a, &b, sizeof( glm::dvec3 ) ) == 0;
}

void check( bool condition, const std::string& what ) {

  ++compared;

  if ( !condition ) {

    if ( failures < 20 ) {
      std::printf( "FAIL: %s\n", what.c_str() );
    }

    ++failures;
  }
}

/** Clamped knot vector with `spans` spans and some repeated interior knots. */
std::vector< double > makeKnots(
    std::mt19937_64& random, uint32_t degree, uint32_t spans, double scale ) {

  std::uniform_real_distribution< double > unit( 0.0, 1.0 );

  std::vector< double > interior;

  for ( uint32_t i = 1; i < spans; ++i ) {
    interior.push_back( unit( random ) );
  }

  std::sort( interior.begin(), interior.end() );

  std::vector< double > knots( degree + 1, 0.0 );

  for ( size_t i = 0; i < interior.size(); ++i ) {

    const double knot = interior[ i ] * scale;

    // Sometimes repeat a knot: once, or to full multiplicity `degree`.
    const uint32_t roll = static_cast< uint32_t >( unit( random ) * 10.0 );
    const uint32_t multiplicity =
      roll == 0 ? degree : ( roll == 1 ? std::min( 2u, degree ) : 1u );

    for ( uint32_t m = 0; m < multiplicity; ++m ) {
      knots.push_back( knot );
    }
  }

  for ( uint32_t i = 0; i <= degree; ++i ) {
    knots.push_back( scale );
  }

  return knots;
}

std::vector< double > parametersFor(
    std::mt19937_64& random, const std::vector< double >& knots ) {

  std::uniform_real_distribution< double > unit( 0.0, 1.0 );

  const double low  = knots.front();
  const double high = knots.back();

  std::vector< double > parameters;

  for ( double knot : knots ) {

    parameters.push_back( knot );

    double below = knot;
    double above = knot;

    for ( int step = 0; step < 3; ++step ) {
      below = std::nextafter( below, -INFINITY );
      above = std::nextafter( above, INFINITY );

      if ( below >= low ) {
        parameters.push_back( below );
      }

      if ( above <= high ) {
        parameters.push_back( above );
      }
    }
  }

  for ( int i = 0; i < 24; ++i ) {
    parameters.push_back( low + ( high - low ) * unit( random ) );
  }

  return parameters;
}

void randomSurfaces() {

  std::mt19937_64 random( 866 );

  std::uniform_real_distribution< double > unit( 0.0, 1.0 );
  std::uniform_real_distribution< double > coordinate( -50.0, 50.0 );

  for ( int trial = 0; trial < 400; ++trial ) {

    tinynurbs::RationalSurface3d surface;

    surface.degree_u = 1 + static_cast< uint32_t >( unit( random ) * 6.0 );
    surface.degree_v = 1 + static_cast< uint32_t >( unit( random ) * 6.0 );

    const uint32_t spansU = 1 + static_cast< uint32_t >( unit( random ) * 5.0 );
    const uint32_t spansV = 1 + static_cast< uint32_t >( unit( random ) * 5.0 );

    // Parameter ranges both like [0, 1] and like a real length, which is
    // where an absolute epsilon and an ulp stop being the same thing.
    const double scaleU = ( trial % 3 == 0 ) ? 200.0 : 1.0;
    const double scaleV = ( trial % 5 == 0 ) ? 37.5 : 1.0;

    surface.knots_u = makeKnots( random, surface.degree_u, spansU, scaleU );
    surface.knots_v = makeKnots( random, surface.degree_v, spansV, scaleV );

    const size_t rows = surface.knots_u.size() - surface.degree_u - 1;
    const size_t cols = surface.knots_v.size() - surface.degree_v - 1;

    surface.control_points.resize( rows, cols );
    surface.weights.resize( rows, cols );

    const bool rational = ( trial % 2 ) == 0;

    for ( size_t i = 0; i < rows; ++i ) {
      for ( size_t j = 0; j < cols; ++j ) {

        surface.control_points( i, j ) =
          glm::dvec3( coordinate( random ), coordinate( random ), coordinate( random ) );

        surface.weights( i, j ) = rational ? 0.25 + 2.0 * unit( random ) : 1.0;
      }
    }

    // A collapsed row - a pole - every few surfaces, so the zero-normal
    // and non-finite paths are exercised and must agree too.
    if ( trial % 7 == 0 ) {
      for ( size_t j = 0; j < cols; ++j ) {
        surface.control_points( 0, j ) = surface.control_points( 0, 0 );
      }
    }

    RationalSurfaceEvaluator evaluator( surface );

    check( evaluator.supportsFastPath(), "fast path available" );

    const std::vector< double > us = parametersFor( random, surface.knots_u );
    const std::vector< double > vs = parametersFor( random, surface.knots_v );

    for ( double u : us ) {
      for ( double v : vs ) {

        const std::string where =
          "trial " + std::to_string( trial ) + " u " + std::to_string( u ) +
          " v " + std::to_string( v );

        // normal(): against what it returned before it had a fast path.
        glm::dvec3 expectedNormal = tinynurbs::surfaceNormal(
          surface,
          RationalSurfaceEvaluator::clampBelowLastKnot(
            surface.degree_u, surface.knots_u, u ),
          RationalSurfaceEvaluator::clampBelowLastKnot(
            surface.degree_v, surface.knots_v, v ) );

        if ( !std::isfinite( expectedNormal.x ) ||
             !std::isfinite( expectedNormal.y ) ||
             !std::isfinite( expectedNormal.z ) ) {
          expectedNormal = glm::dvec3( 0.0 );
        }

        check( sameBits( evaluator.normal( u, v ), expectedNormal ),
               "normal " + where );

        // pointKeepingBasis() and tangentFromBasis() against point() and
        // tangent() at the same parameters.
        RationalSurfaceEvaluator::BasisAt basis;
        glm::dvec3 point;

        const bool kept = evaluator.pointKeepingBasis( u, v, point, basis );

        check( kept, "basis kept " + where );
        check( sameBits( point, evaluator.point( u, v ) ), "point " + where );

        const auto [ expectedU, expectedV ] = evaluator.tangent( u, v );
        const auto [ keptU, keptV ]         = evaluator.tangentFromBasis( basis );

        check( sameBits( keptU, expectedU ) && sameBits( keptV, expectedV ),
               "tangent " + where );

        // partialsFromBasis() against partials(), bit for bit, and partials()
        // against tinynurbs' own first derivatives to rounding: the inverse
        // solve's Jacobian (bldrs-ai/conway#866) must be dS/du and dS/dv, not
        // the unit tangents above, and its scale is the whole point.
        const auto [ partialU, partialV ]   = evaluator.partials( u, v );
        const auto [ keptPU, keptPV ]       = evaluator.partialsFromBasis( basis );

        check( sameBits( keptPU, partialU ) && sameBits( keptPV, partialV ),
               "partials " + where );

        const auto ders = tinynurbs::surfaceDerivatives(
          surface, 1,
          RationalSurfaceEvaluator::clampBelowLastKnot(
            surface.degree_u, surface.knots_u, u ),
          RationalSurfaceEvaluator::clampBelowLastKnot(
            surface.degree_v, surface.knots_v, v ) );

        const auto near = []( const glm::dvec3& a, const glm::dvec3& b ) {
          const double scale = std::max( { 1.0, glm::length( a ), glm::length( b ) } );
          return glm::length( a - b ) <= 1e-9 * scale;
        };

        check( near( partialU, glm::dvec3( ders( 1, 0 ) ) ) &&
                 near( partialV, glm::dvec3( ders( 0, 1 ) ) ),
               "partials match tinynurbs " + where );
      }
    }
  }
}

}  // namespace

int main() {

  randomSurfaces();

  std::printf( "evaluator_fast_path_test: %llu comparisons, %d failures\n",
               static_cast< unsigned long long >( compared ), failures );

  return failures == 0 ? 0 : 1;
}
