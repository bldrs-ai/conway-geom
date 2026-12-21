/*
 * Tests for the B-spline edge flips in `tesselate` (tesselation_utils.h) and
 * the tilt criterion that drives them (BsplineTiltLegalizer, mesh_utils.h);
 * bldrs-ai/conway#899 and #900.
 *
 * Bisection never changes the shape of a triangle it inherits, so a seed fin
 * - a sliver spanning a curved patch on a long diagonal - is carried through
 * refinement as a fan of slivers, each tilted off the surface, and a tilted
 * triangle has more area than the patch it covers. The flips are how the mesh
 * gets out of that. What is pinned here:
 *
 *   1. `finSeedIsRepaired()` - a seed of slivers across a quarter
 *      cylinder, the shape of `Right_Hand.step`'s #18856 seed in the small.
 *      Refined without flips its area comes out ABOVE what a well-shaped
 *      mesh on the same border reaches, though every chord sags inside the
 *      surface; refined with them it matches that reference on fewer
 *      triangles, and no triangle leans off the surface. Fails if the flips
 *      are taken out of `tesselate` (the flipped run then IS the bisected
 *      one).
 *
 *   2. `stripsAlongTheRulingAreKept()` - the control. A seed of strips along
 *      the cylinder's straight direction is what a fillet SHOULD look like,
 *      and the criterion must leave it exactly as bisection does. The corpus
 *      case behind it is `box_r4_g1_var.step` ADVANCED_FACE #468, whose
 *      strips the first criterion tried (Delaunay in the first fundamental
 *      form) tore into fans onto the corners, taking it from -0.05mm2
 *      against OpenCascade to -9.07; this file does not reproduce that
 *      criterion, it pins that this one keeps strips.
 *
 *   3. `collinearChainIsNotFlipped()` - canFlip's area floor. Points a split
 *      chain leaves along one seed edge are collinear to rounding; a bare
 *      sign test across them accepts a flip that leaves a triangle with no
 *      uv area. Fails if the floor is removed (checked: RELATIVE_AREA_FLOOR
 *      = 0 reddens it).
 *
 * Standalone by design: includes mesh_utils.h directly and links nothing,
 * matching ribbon_loft_test.cpp.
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

using conway::geometry::BsplineTiltLegalizer;
using conway::geometry::InteriorQuad;
using conway::geometry::NoDeflectionCertificate;
using conway::geometry::NoEdgeLegalizer;
using conway::geometry::ParameterVertex;
using conway::geometry::RationalSurfaceEvaluator;
using conway::geometry::WingedEdgeMesh;

constexpr double RADIUS = 10.0;
constexpr double LENGTH = 40.0;

// A quarter of a cylinder's side, exactly: (pi / 2) R L.
const double EXACT_AREA = 0.5 * M_PI * RADIUS * LENGTH;

/**
 * A quarter cylinder of radius RADIUS and length LENGTH as an exact rational
 * B-spline: the standard quadratic quarter circle in u (middle weight
 * 1 / sqrt( 2 )), linear in v. u, v in [ 0, 1 ].
 */
tinynurbs::RationalSurface3d quarterCylinder() {

  tinynurbs::RationalSurface3d surface;

  surface.degree_u = 2;
  surface.degree_v = 1;
  surface.knots_u  = { 0.0, 0.0, 0.0, 1.0, 1.0, 1.0 };
  surface.knots_v  = { 0.0, 0.0, 1.0, 1.0 };

  const glm::dvec2 arc[ 3 ]       = { { RADIUS, 0.0 }, { RADIUS, RADIUS }, { 0.0, RADIUS } };
  const double     arcWeight[ 3 ] = { 1.0, 1.0 / std::sqrt( 2.0 ), 1.0 };

  std::vector< glm::dvec3 > points;
  std::vector< double >     weights;

  for ( uint32_t i = 0; i < 3; ++i ) {

    for ( uint32_t j = 0; j < 2; ++j ) {

      points.push_back( glm::dvec3( arc[ i ].x, arc[ i ].y, j * LENGTH ) );
      weights.push_back( arcWeight[ i ] );
    }
  }

  surface.control_points = tinynurbs::array2( 3, 2, points );
  surface.weights        = tinynurbs::array2( 3, 2, weights );

  return surface;
}

struct Refined {

  size_t triangles   = 0;
  double area        = 0.0;
  // 1 - cos of the worst angle between a triangle and the cylinder's own
  // normal at its centroid's projection - computed geometrically, not with
  // the legalizer's machinery, so the check is independent of it.
  double worstTilt   = 0.0;
};

Refined measure( const WingedEdgeMesh< ParameterVertex >& mesh ) {

  Refined result;

  for ( const auto& triangle : mesh.triangles ) {

    const glm::dvec3& a = mesh.vertices[ triangle.vertices[ 0 ] ].point;
    const glm::dvec3& b = mesh.vertices[ triangle.vertices[ 1 ] ].point;
    const glm::dvec3& c = mesh.vertices[ triangle.vertices[ 2 ] ].point;

    const glm::dvec3 cross = glm::cross( b - a, c - a );
    const double     twice = glm::length( cross );

    ++result.triangles;
    result.area += 0.5 * twice;

    if ( !( twice > 0.0 ) ) {
      result.worstTilt = 2.0;
      continue;
    }

    const glm::dvec3 centroid = ( a + b + c ) / 3.0;
    const glm::dvec3 radial   =
      glm::normalize( glm::dvec3( centroid.x, centroid.y, 0.0 ) );

    result.worstTilt =
      std::max( result.worstTilt,
                1.0 - std::abs( glm::dot( cross / twice, radial ) ) );
  }

  return result;
}

template< typename EdgeLegalizer >
Refined refine(
  WingedEdgeMesh< ParameterVertex >  mesh,
  const RationalSurfaceEvaluator&    evaluator,
  const EdgeLegalizer&               legalizer ) {

  // The production target: 1e-3 of the representation's extent, squared
  // (relativeDeflectionSquared).
  const double extent     = glm::length( glm::dvec3( RADIUS, RADIUS, LENGTH ) );
  const double deflection = 1e-3 * extent;

  const int32_t budget =
    static_cast< int32_t >( mesh.triangles.size() * conway::geometry::MAX_TRIANGLE_AMPLIFACTION );

  conway::geometry::tesselate(
    mesh,
    [ &evaluator ]( const glm::dvec3&, const glm::dvec2& uv ) {
      return evaluator.point( uv.x, uv.y );
    },
    budget,
    deflection * deflection,
    NoDeflectionCertificate(),
    legalizer );

  return measure( mesh );
}

uint32_t vertexAt(
  WingedEdgeMesh< ParameterVertex >& mesh,
  const RationalSurfaceEvaluator&    evaluator,
  double                             u,
  double                             v ) {

  return mesh.makeVertex(
    ParameterVertex { evaluator.point( u, v ), glm::dvec2( u, v ) } );
}

/**
 * Boundary points every 1 / COLUMNS along u at v = 0 and v = 1, cut by the
 * diagonal from ( 0, 0 ) to ( 1, 1 ) and each half fanned from the diagonal's
 * far end: the bottom row onto ( 1, 1 ), the top row onto ( 0, 0 ). Nearly
 * every triangle is a sliver from one row to the opposite corner, across the
 * whole curved span - the fins an ear-clipped seed leaves.
 */
constexpr uint32_t COLUMNS = 8;

WingedEdgeMesh< ParameterVertex > finSeed( const RationalSurfaceEvaluator& evaluator ) {

  WingedEdgeMesh< ParameterVertex > mesh;

  std::vector< uint32_t > bottom;
  std::vector< uint32_t > top;

  for ( uint32_t i = 0; i <= COLUMNS; ++i ) {

    bottom.push_back( vertexAt( mesh, evaluator, double( i ) / COLUMNS, 0.0 ) );
    top.push_back( vertexAt( mesh, evaluator, double( i ) / COLUMNS, 1.0 ) );
  }

  for ( uint32_t i = 0; i < COLUMNS; ++i ) {

    mesh.makeTriangle( bottom[ i ], bottom[ i + 1 ], top[ COLUMNS ] );
    mesh.makeTriangle( top[ i + 1 ], top[ i ], bottom[ 0 ] );
  }

  return mesh;
}

/** Quads between neighbouring rulings ( u = const ), each cut by a diagonal. */
WingedEdgeMesh< ParameterVertex > stripSeed( const RationalSurfaceEvaluator& evaluator ) {

  WingedEdgeMesh< ParameterVertex > mesh;

  std::vector< uint32_t > bottom;
  std::vector< uint32_t > top;

  for ( uint32_t i = 0; i <= COLUMNS; ++i ) {

    bottom.push_back( vertexAt( mesh, evaluator, double( i ) / COLUMNS, 0.0 ) );
    top.push_back( vertexAt( mesh, evaluator, double( i ) / COLUMNS, 1.0 ) );
  }

  for ( uint32_t i = 0; i < COLUMNS; ++i ) {

    mesh.makeTriangle( bottom[ i ], bottom[ i + 1 ], top[ i + 1 ] );
    mesh.makeTriangle( bottom[ i ], top[ i + 1 ], top[ i ] );
  }

  return mesh;
}

void finSeedIsRepaired() {

  printf( "finSeedIsRepaired\n" );

  // The evaluator keeps a reference to the surface, so it must outlive it.
  const tinynurbs::RationalSurface3d surface = quarterCylinder();
  const RationalSurfaceEvaluator     evaluator( surface );

  const Refined bisected = refine( finSeed( evaluator ), evaluator, NoEdgeLegalizer() );
  const Refined flipped  =
    refine( finSeed( evaluator ), evaluator, BsplineTiltLegalizer { &evaluator } );

  // The border is never split, so neither run can reach the exact area; the
  // reference is what a well-shaped mesh on the SAME border reaches - the
  // strip seed, refined.
  const Refined reference = refine( stripSeed( evaluator ), evaluator, NoEdgeLegalizer() );

  printf( "    exact %.4f, strip reference %.4f\n", EXACT_AREA, reference.area );
  printf( "    bisection only: %zu triangles, area %.4f, worst tilt %.3g\n",
          bisected.triangles, bisected.area, bisected.worstTilt );
  printf( "    with flips:     %zu triangles, area %.4f, worst tilt %.3g\n",
          flipped.triangles, flipped.area, flipped.worstTilt );

  // The defect, so that the repair below is shown against it: on the same
  // border, the extra area is the slivers' tilt.
  check( bisected.area > reference.area + 0.1,
         "bisection alone carries the fins: area over the reference" );

  check( std::abs( flipped.area - reference.area ) < 1e-6 * reference.area,
         "with flips the area matches the reference" );

  check( flipped.triangles < bisected.triangles,
         "with flips on fewer triangles" );

  // 1 - cos: 1e-3 is about 2.6 degrees. Bisection's slivers lean ~18.
  check( bisected.worstTilt > 1e-2 && flipped.worstTilt < 1e-3,
         "with flips no triangle leans off the surface" );
}

void stripsAlongTheRulingAreKept() {

  printf( "stripsAlongTheRulingAreKept\n" );

  // The evaluator keeps a reference to the surface, so it must outlive it.
  const tinynurbs::RationalSurface3d surface = quarterCylinder();
  const RationalSurfaceEvaluator     evaluator( surface );

  const Refined bisected = refine( stripSeed( evaluator ), evaluator, NoEdgeLegalizer() );
  const Refined flipped  =
    refine( stripSeed( evaluator ), evaluator, BsplineTiltLegalizer { &evaluator } );

  printf( "    bisection only: %zu triangles, area %.6f\n", bisected.triangles, bisected.area );
  printf( "    with flips:     %zu triangles, area %.6f\n", flipped.triangles, flipped.area );

  check( flipped.triangles == bisected.triangles && flipped.area == bisected.area,
         "a strip seed refines exactly as it does without flips" );
}

void collinearChainIsNotFlipped() {

  printf( "collinearChainIsNotFlipped\n" );

  // The new diagonal a - b passes 1e-13 from p: the quad a, p, b, q is
  // convex by sign, so the bare tests pass, but the flip would leave a
  // triangle a, b, p with no uv area. That is the configuration a split
  // chain leaves - p one of the points strung along an earlier edge a - b.
  WingedEdgeMesh< ParameterVertex > mesh;

  const auto at = [ & ]( double u, double v ) {
    return mesh.makeVertex(
      ParameterVertex { glm::dvec3( u, v, 0.0 ), glm::dvec2( u, v ) } );
  };

  const uint32_t p = at( 0.0, -1e-13 );
  const uint32_t q = at( 0.0, 1.0 );
  const uint32_t a = at( -1.0, 0.0 );
  const uint32_t b = at( 1.0, 0.0 );

  mesh.makeTriangle( p, q, a );
  mesh.makeTriangle( q, p, b );

  const auto quad = conway::geometry::interiorQuad( mesh, p, q );

  check( quad.has_value(), "p - q is an interior edge" );

  if ( !quad ) {
    return;
  }

  // Swap so that `left` is a, whichever slot it came out of.
  InteriorQuad oriented = *quad;

  if ( oriented.right == a ) {
    std::swap( oriented.left, oriented.right );
    std::swap( oriented.leftTriangle, oriented.rightTriangle );
  }

  check( oriented.left == a && oriented.right == b, "apexes read off the triangles" );

  check( !conway::geometry::canFlip( mesh, oriented ),
         "a flip across a collinear chain is refused" );

  // And the control: the same quad with a clearly off the line flips.
  mesh.vertices[ p ].uv    = glm::dvec2( 0.0, -0.5 );
  mesh.vertices[ p ].point = glm::dvec3( 0.0, -0.5, 0.0 );

  check( conway::geometry::canFlip( mesh, oriented ),
         "the same quad with p clear of the diagonal can flip" );
}

}  // namespace

int main() {

  finSeedIsRepaired();
  stripsAlongTheRulingAreKept();
  collinearChainIsNotFlipped();

  if ( failures > 0 ) {
    printf( "%d FAILED\n", failures );
    return 1;
  }

  printf( "all passed\n" );
  return 0;
}
