/*
 * Pinning tests for VertexWelder's vertex partition (bldrs-ai/conway#804).
 *
 * #804 replaced the welder's node-based std::unordered_multimap /
 * std::unordered_map with flat open-addressing tables that keep their
 * capacity across welds. The claim that change rests on is that weld output
 * is unchanged: the partition is "every pair of vertices within tolerance is
 * in one set" whatever order the lookups visit candidates in, and the set's
 * representative is always its minimum index. These tests check exactly that
 * against a brute-force O( n^2 ) partition, on the inputs that exercise each
 * part of the new tables:
 *
 *   - bitwise duplicates (the exact-duplicate fast path, and its table),
 *   - -0.0 next to 0.0 (equal under operator==, different bits; the exact
 *     table hashes them as one key, though the spatial probe would also weld
 *     them, so this pins the output rather than which path took them),
 *   - near-duplicates within tolerance, in the same and in adjacent cells
 *     (the spatial table and its per-cell chains),
 *   - one welder reused over welds that shrink and grow, which is where stale
 *     slots from a previous, larger weld would surface as false merges.
 *
 * Geometry is welded with no triangles: the triangle rebuild after the
 * partition is untouched by #804 and covered by the regression digests.
 *
 * Verified against both sides of #804: the pre-#804 welder passes every
 * check, and with weld()'s per-weld reset cut down to initialising only newly
 * grown slots, the fresh-welder cases still pass while the reused-welder cases
 * never complete (slots left over from the previous weld fill the table, so a
 * probe never reaches an empty one).
 *
 * Standalone by design, like corner_normals_test.cpp: includes Geometry.cpp
 * directly and stubs the one symbol that would pull in the BVH unit.
 */
#include "conway_geometry/representation/Geometry.cpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>
#include <vector>

namespace conway::geometry {

void AABBTree::applyRescale( const glm::dvec3&, const glm::dvec3& ) {}

}  // namespace conway::geometry

namespace {

int failures = 0;
int checks   = 0;

void check( bool condition, const std::string& what ) {

  ++checks;

  if ( condition ) {
    return;
  }

  printf( "  FAIL  %s\n", what.c_str() );
  ++failures;
}

using conway::geometry::Geometry;
using conway::geometry::VertexWelder;

/** The welded vertices weld() must produce, by brute force. */
std::vector< glm::dvec3 > expectedWeld(
  const std::vector< glm::dvec3 >& input, double tolerance ) {

  const size_t count = input.size();

  std::vector< uint32_t > parent( count );

  for ( size_t where = 0; where < count; ++where ) {
    parent[ where ] = static_cast< uint32_t >( where );
  }

  auto find = [&]( uint32_t item ) {
    while ( parent[ item ] != item ) {
      item = parent[ item ];
    }
    return item;
  };

  for ( size_t a = 0; a < count; ++a ) {
    for ( size_t b = a + 1; b < count; ++b ) {

      if ( !conway::same_point( input[ a ], input[ b ], tolerance ) ) {
        continue;
      }

      uint32_t rootA = find( static_cast< uint32_t >( a ) );
      uint32_t rootB = find( static_cast< uint32_t >( b ) );

      // Minimum index is the representative, as UnionFind::merge() keeps it.
      if ( rootA < rootB ) {
        parent[ rootB ] = rootA;
      } else if ( rootB < rootA ) {
        parent[ rootA ] = rootB;
      }
    }
  }

  // Representatives in index order, snapped the way weld() snaps them.
  std::vector< glm::dvec3 > result;

  for ( size_t where = 0; where < count; ++where ) {

    if ( find( static_cast< uint32_t >( where ) ) != where ) {
      continue;
    }

    glm::dvec3 vertex = input[ where ];

    vertex /= 0.5 * tolerance;
    vertex = glm::round( vertex );
    vertex *= 0.5 * tolerance;

    result.push_back( vertex );
  }

  return result;
}

bool bitwiseEqual( const std::vector< glm::dvec3 >& a, const std::vector< glm::dvec3 >& b ) {

  return a.size() == b.size() &&
    ( a.empty() || std::memcmp( a.data(), b.data(), a.size() * sizeof( glm::dvec3 ) ) == 0 );
}

/**
 * A cloud mixing every kind of vertex the tables have to classify: fresh
 * random points, bitwise duplicates of earlier ones, near-duplicates offset
 * by up to the tolerance, and sign-flipped zeros.
 */
std::vector< glm::dvec3 > makeCloud( std::mt19937_64& random, size_t count, double extent, double tolerance ) {

  std::uniform_real_distribution< double > coordinate( -extent, extent );
  std::uniform_real_distribution< double > jitter( -tolerance, tolerance );
  std::uniform_int_distribution< int >     kind( 0, 9 );

  std::vector< glm::dvec3 > cloud;

  cloud.reserve( count );

  for ( size_t where = 0; where < count; ++where ) {

    int which = cloud.empty() ? 0 : kind( random );

    std::uniform_int_distribution< size_t > earlier( 0, cloud.empty() ? 0 : cloud.size() - 1 );

    if ( which <= 3 ) {

      glm::dvec3 vertex( coordinate( random ), coordinate( random ), coordinate( random ) );

      // Some points on the coordinate planes, so zeros (and below, negative
      // zeros) are common rather than vanishingly rare.
      if ( which == 3 ) {
        vertex.y = 0.0;
      }

      cloud.push_back( vertex );

    } else if ( which <= 6 ) {

      cloud.push_back( cloud[ earlier( random ) ] );

    } else if ( which <= 8 ) {

      glm::dvec3 vertex = cloud[ earlier( random ) ];

      vertex += glm::dvec3( jitter( random ), jitter( random ), jitter( random ) );

      cloud.push_back( vertex );

    } else {

      glm::dvec3 vertex = cloud[ earlier( random ) ];

      vertex.x = vertex.x == 0.0 ? -vertex.x : vertex.x;
      vertex.y = vertex.y == 0.0 ? -vertex.y : vertex.y;
      vertex.z = vertex.z == 0.0 ? -vertex.z : vertex.z;

      cloud.push_back( vertex );
    }
  }

  return cloud;
}

void weldAndCompare(
  VertexWelder& welder,
  const std::vector< glm::dvec3 >& cloud,
  double tolerance,
  const std::string& label ) {

  Geometry geometry;

  geometry.vertices = cloud;

  welder.weld( geometry, tolerance );

  check( bitwiseEqual( geometry.vertices, expectedWeld( cloud, tolerance ) ), label );
}

void testNegativeZeroIsOneKey() {

  printf( "\n=== -0.0 and 0.0 weld as one vertex ===\n" );

  VertexWelder welder;

  for ( double tolerance : { DBL_EPSILON, exp2( -23 ) } ) {

    std::vector< glm::dvec3 > cloud = {
      glm::dvec3( 0.0, 1.0, 2.0 ),
      glm::dvec3( -0.0, 1.0, 2.0 ),
      glm::dvec3( 5.0, -0.0, 0.0 ),
      glm::dvec3( 5.0, 0.0, -0.0 ),
    };

    Geometry geometry;

    geometry.vertices = cloud;
    welder.weld( geometry, tolerance );

    check( geometry.vertices.size() == 2, "two vertices survive" );
    check( bitwiseEqual( geometry.vertices, expectedWeld( cloud, tolerance ) ),
      "and they are the first occurrences, snapped" );
  }
}

void testRandomClouds() {

  printf( "\n=== random clouds against a brute-force partition ===\n" );

  std::mt19937_64 random( 804 );

  for ( double tolerance : { DBL_EPSILON, exp2( -23 ) } ) {
    for ( double extent : { 1e-3, 1.0, 1e3 } ) {

      // A fresh welder per cloud: the tables start empty.
      for ( size_t count : { 1, 2, 7, 64, 500, 1500 } ) {

        VertexWelder welder;

        weldAndCompare( welder, makeCloud( random, count, extent, tolerance ), tolerance,
          "fresh welder, " + std::to_string( count ) + " vertices, extent " +
            std::to_string( extent ) + ", tolerance " + std::to_string( tolerance ) );
      }
    }
  }
}

void testReusedWelder() {

  printf( "\n=== one welder reused across welds that shrink and grow ===\n" );

  std::mt19937_64 random( 4804 );

  // The production welder is a single global reused for every weld, so the
  // tables carry capacity (and, unless reset, contents) from one weld into
  // the next. Shrinking after a large weld is the case that would read stale
  // slots; growing again checks the tables resize cleanly.
  VertexWelder welder;

  const size_t sizes[] = { 1500, 3, 900, 1, 40, 1500, 17, 600, 2, 1200 };

  for ( double tolerance : { DBL_EPSILON, exp2( -23 ) } ) {
    for ( size_t count : sizes ) {

      weldAndCompare( welder, makeCloud( random, count, 1.0, tolerance ), tolerance,
        "reused welder, " + std::to_string( count ) + " vertices, tolerance " +
          std::to_string( tolerance ) );
    }
  }
}

}  // namespace

int main() {

  testNegativeZeroIsOneKey();
  testRandomClouds();
  testReusedWelder();

  printf( "\n%d check(s), %d failure(s)\n", checks, failures );

  return failures == 0 ? 0 : 1;
}
