/*
 * The inverse solve's Jacobian is dS/d(u,v), not unit tangents
 * (bldrs-ai/conway#866).
 *
 * RationalNurbsInverseMethod::solveFromSeed takes Gauss-Newton steps in
 * parameter space. Built from unit tangents, each step comes out in units of
 * LENGTH and is applied as a change of PARAMETER, so it is wrong by
 * |dS/du| along u and |dS/dv| along v. Where those are far from one the
 * descent crawls: on Arty_Z7.stp 489k of 600k solves ran out MAX_ITERATION
 * that way, which was most of the STEP geometry time.
 *
 * The fixture makes the scale explicit: a flat patch whose parameter domain
 * is a thousand times longer than the patch in u (|dS/du| = 1e-3) and a
 * thousandth of it in v (|dS/dv| = 1e3). Points ON the patch must come back
 * to within the solve's own convergence target. They are taken away from the
 * 8x8 grid's samples, so the grid seed alone cannot answer them.
 *
 * RED-PROOF: built against the headers before this change (unit-tangent
 * Jacobian), all 121 probes fail, with residuals from 3.8e-3 to 6.8e-2
 * against a target of 1.4e-6.
 *
 * Standalone by design: includes the header directly and links nothing,
 * matching the other tests in run_native_tests.sh.
 */

#include "conway_geometry/operations/mesh_utils.h"

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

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

/** Bilinear patch over [0, 1] x [0, 1] in space, [0, 1000] x [0, 1e-3] in uv. */
tinynurbs::RationalSurface3d stretchedPatch() {

  tinynurbs::RationalSurface3d surface;

  surface.degree_u = 1;
  surface.degree_v = 1;
  surface.knots_u  = { 0.0, 0.0, 1000.0, 1000.0 };
  surface.knots_v  = { 0.0, 0.0, 1e-3, 1e-3 };

  const std::vector< glm::dvec3 > controlPoints = {
    glm::dvec3( 0.0, 0.0, 0.0 ), glm::dvec3( 0.0, 1.0, 0.0 ),
    glm::dvec3( 1.0, 0.0, 0.2 ), glm::dvec3( 1.0, 1.0, 0.2 ) };

  surface.control_points = tinynurbs::array2( 2, 2, controlPoints );
  surface.weights        =
    tinynurbs::array2( 2, 2, std::vector< double >{ 1.0, 1.0, 1.0, 1.0 } );

  return surface;
}

void testStretchedDomainConverges() {

  printf( "\n== a stretched parameter domain still converges ==\n" );

  const tinynurbs::RationalSurface3d surface = stretchedPatch();

  conway::geometry::RationalNurbsInverseMethod solve( surface );

  // Trim extent ~ the patch's diagonal, as TriangulateBspline would set it.
  solve.boundConvergenceToTrim( std::sqrt( 2.04 ) );

  const double target = solve.convergence_error;

  int converged = 0;
  int probes    = 0;

  for ( int i = 1; i < 12; ++i ) {
    for ( int j = 1; j < 12; ++j ) {

      // Off the grid: 8x8 samples sit at multiples of 1/7, these at 1/12ths
      // nudged by an irrational step.
      const double s = ( double( i ) + 0.31 ) / 12.5;
      const double t = ( double( j ) + 0.57 ) / 12.5;

      const glm::dvec3 point = solve.evaluator.point( 1000.0 * s, 1e-3 * t );

      solve.resetContinuity();

      const glm::dvec2 uv       = solve( point );
      const double     residual =
        glm::distance( solve.evaluator.point( uv.x, uv.y ), point );

      ++probes;

      if ( residual <= target ) {
        ++converged;
      } else {
        printf( "  probe s %.3f t %.3f residual %.3e target %.3e\n",
                s, t, residual, target );
      }
    }
  }

  check( converged == probes,
         "every on-surface probe returns within the convergence target (" +
           std::to_string( converged ) + " of " + std::to_string( probes ) + ")" );
}

}  // namespace

int main() {

  testStretchedDomainConverges();

  if ( failures != 0 ) {
    printf( "\n%d check(s) failed\n", failures );
    return 1;
  }

  printf( "\nall checks passed\n" );
  return 0;
}
