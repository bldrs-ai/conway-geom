/*
 * sagCappedCirclePoints (bldrs-ai/conway#736, operations/circle_sampling.h).
 *
 * getAP214Circle caps an edge circle at 24 samples whatever its size, and on
 * nist_ftc_11's 28.5 mm circles that sags about 0.25 mm, wider than the 0.124 mm
 * fillet the circle bounds. STEP edges now pass a cap on chord sag and the
 * arc is densified to meet it. This pins the contract the IFC path and the
 * watertightness of STEP meshes lean on:
 *
 *   - no cap (0, negative, NaN, infinite) is exactly the legacy count, so a
 *     caller that never sets maxSag - every IFC caller - is unchanged;
 *   - a cap only ever ADDS samples, over a sweep of legacy counts, radii,
 *     sweeps and caps;
 *   - when the result is not clamped, the chords it makes sag at most the
 *     cap, and one sample fewer would not have met it (no over-sampling);
 *   - the 1024-point ceiling holds for a cap far below the radius, and a cap
 *     at or above the radius leaves the legacy count;
 *   - the ftc_11 circle itself: 24 points before, enough after to sag under
 *     the 3e-4 x extent cap the STEP front end passes.
 *
 * Header-only, like the other self-contained tests.
 */
#include "conway_geometry/operations/circle_sampling.h"

#include <cmath>
#include <cstdio>
#include <limits>
#include <string>

using conway::geometry::MAX_SAG_CAPPED_CIRCLE_POINTS;
using conway::geometry::sagCappedCirclePoints;

namespace {

int failures = 0;

void check( bool condition, const std::string& what ) {

  printf( "  %s  %s\n", condition ? "ok  " : "FAIL", what.c_str() );

  if ( !condition ) {
    ++failures;
  }
}

constexpr double PI = 3.14159265358979323846;

/** Chord sag of `points` samples evenly spanning `sweep` on `radius`. */
double sagOf( int points, double radius, double sweep ) {
  const double chordAngle = sweep / ( points - 1 );
  return radius * ( 1.0 - std::cos( chordAngle / 2.0 ) );
}

}  // namespace

int main() {

  char line[ 256 ];

  // No cap: the legacy count, untouched.
  {
    const double noCaps[] = {
      0.0, -0.1, -0.0,
      std::numeric_limits< double >::quiet_NaN(),
      std::numeric_limits< double >::infinity(),
      -std::numeric_limits< double >::infinity() };

    bool allLegacy = true;

    for ( double cap : noCaps ) {
      for ( int legacy : { 2, 5, 12, 24 } ) {
        if ( sagCappedCirclePoints( legacy, 28.5, 2.0 * PI, cap ) != legacy ) {
          allLegacy = false;
        }
      }
    }

    check( allLegacy, "zero, negative and non-finite caps keep the legacy count" );
  }

  // A cap at or above the radius, a zero sweep, or a non-finite radius:
  // nothing to densify.
  check( sagCappedCirclePoints( 24, 1.0, 2.0 * PI, 1.0 ) == 24 &&
           sagCappedCirclePoints( 24, 1.0, 2.0 * PI, 5.0 ) == 24,
         "a cap at or above the radius keeps the legacy count" );
  check( sagCappedCirclePoints( 7, 10.0, 0.0, 0.001 ) == 7,
         "a zero sweep keeps the legacy count" );
  check( sagCappedCirclePoints(
           9, std::numeric_limits< double >::quiet_NaN(), PI, 0.001 ) == 9,
         "a NaN radius keeps the legacy count" );

  // Only ever adds; meets the cap; does not over-sample.
  {
    int checked       = 0;
    int fewer         = 0;
    int overSag       = 0;
    int overSampled   = 0;

    const double radii[]  = { 0.05, 0.5, 3.138, 28.5, 400.0, 12000.0 };
    const double sweeps[] = { 0.01, 0.3, PI / 2.0, PI, 1.9 * PI, 2.0 * PI,
                              -PI / 3.0 };
    const double caps[]   = { 1e-6, 1e-4, 0.01, 0.0855, 0.4, 3.0 };
    const int legacies[]  = { 2, 3, 8, 12, 24 };

    for ( double radius : radii ) {
      for ( double sweep : sweeps ) {
        for ( double cap : caps ) {
          for ( int legacy : legacies ) {

            const int points =
              sagCappedCirclePoints( legacy, radius, sweep, cap );
            const double absSweep = std::abs( sweep );

            ++checked;

            if ( points < legacy ) {
              ++fewer;
            }

            if ( cap >= radius || points == MAX_SAG_CAPPED_CIRCLE_POINTS ) {
              continue;
            }

            // Within a hair of the cap: the count comes from acos, the
            // sag here from cos.
            if ( sagOf( points, radius, absSweep ) > cap * ( 1.0 + 1e-9 ) ) {
              ++overSag;
            }

            // Above the legacy count, one fewer must have missed the cap.
            if ( points > legacy && points > 2 &&
                 sagOf( points - 1, radius, absSweep ) <= cap ) {
              ++overSampled;
            }
          }
        }
      }
    }

    snprintf( line, sizeof( line ),
      "never fewer than legacy: %d of %d cases fewer", fewer, checked );
    check( fewer == 0, line );

    snprintf( line, sizeof( line ),
      "unclamped results sag within the cap: %d over", overSag );
    check( overSag == 0, line );

    snprintf( line, sizeof( line ),
      "densified results are the fewest that meet the cap: %d over-sampled",
      overSampled );
    check( overSampled == 0, line );
  }

  // The ceiling.
  {
    const int points = sagCappedCirclePoints( 24, 1000.0, 2.0 * PI, 1e-9 );

    snprintf( line, sizeof( line ),
      "a cap far below the radius is clamped: %d points", points );
    check( points == MAX_SAG_CAPPED_CIRCLE_POINTS, line );

    check( sagCappedCirclePoints(
             MAX_SAG_CAPPED_CIRCLE_POINTS + 10, 1000.0, 2.0 * PI, 1e-9 ) ==
             MAX_SAG_CAPPED_CIRCLE_POINTS + 10,
           "the ceiling never lowers a legacy count above it" );
  }

  // A cap below half machine epsilon of the radius (Codex, conway-geom#239):
  // 1 - cap / radius rounds to 1, and the acos form of the chord angle gave
  // 0 and fell back to the legacy count. It must hit the ceiling.
  {
    const int points = sagCappedCirclePoints( 24, 1.0, 2.0 * PI, 1e-17 );

    snprintf( line, sizeof( line ),
      "a cap below machine epsilon of the radius is clamped: %d points",
      points );
    check( points == MAX_SAG_CAPPED_CIRCLE_POINTS, line );

    check( sagCappedCirclePoints( 24, 1.0, 2.0 * PI, 1e-320 ) ==
             MAX_SAG_CAPPED_CIRCLE_POINTS,
           "a denormal cap is clamped, not dropped" );
  }

  // Monotone: a tighter cap never gives fewer points, all the way down to
  // the ceiling and through the range where 1 - cap / radius rounds to 1.
  {
    int inversions = 0;
    int checked    = 0;

    for ( double radius : { 1e-3, 1.0, 28.5, 1e4 } ) {
      for ( double sweep : { 0.2, PI, 2.0 * PI } ) {

        int previous = 0;

        for ( double cap = radius * 0.99; cap > 1e-300; cap *= 0.5 ) {

          const int points = sagCappedCirclePoints( 2, radius, sweep, cap );

          ++checked;

          if ( points < previous ) {
            ++inversions;
          }

          previous = points;
        }
      }
    }

    snprintf( line, sizeof( line ),
      "tighter caps never give fewer points: %d inversions in %d steps",
      inversions, checked );
    check( inversions == 0, line );
  }

  // nist_ftc_11-like: a 28.5 mm full circle in a representation 285 mm
  // across. The STEP front end caps sag at 3e-4 x extent = 0.0855 mm.
  {
    const double radius = 28.5;
    const double cap    = 3e-4 * 285.0;

    const double legacySag = sagOf( 24, radius, 2.0 * PI );
    const int points       = sagCappedCirclePoints( 24, radius, 2.0 * PI, cap );
    const double cappedSag = sagOf( points, radius, 2.0 * PI );

    snprintf( line, sizeof( line ),
      "ftc_11 circle: legacy 24 points sag %.3f mm; capped %d points sag "
      "%.4f mm <= %.4f", legacySag, points, cappedSag, cap );
    check( legacySag > 0.124 && points > 24 && cappedSag <= cap, line );
  }

  if ( failures != 0 ) {
    printf( "%d check(s) failed\n", failures );
    return 1;
  }

  printf( "all checks passed\n" );

  return 0;
}
