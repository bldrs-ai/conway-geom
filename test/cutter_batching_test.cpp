/*
 * Known-answer tests for grouping a difference's cutters into batches of
 * mutually disjoint ones (conway_geometry/operations/cutter_batching.h).
 *
 * The property every batch must keep: no two members' padded boxes overlap,
 * so concatenating them is their union. The rest pins the greedy order, so
 * a change to it shows up here rather than as a digest shift.
 *
 * Standalone: built by test/run_native_tests.sh, no emscripten.
 */
#include "conway_geometry/operations/cutter_batching.h"

#include <cstdio>

using conway::geometry::box3;
using conway::geometry::overlaps;
using conway::geometry::cutter_batching::group;
using conway::geometry::cutter_batching::padded;
using conway::geometry::cutter_batching::PAD_ABSOLUTE;
using conway::geometry::cutter_batching::RETRY_GROWTH;

namespace {

  int failures = 0;

  void check( const char* name, bool ok ) {

    std::printf( "%s %s\n", ok ? "ok  " : "FAIL", name );

    if ( !ok ) {
      ++failures;
    }
  }

  box3 box( glm::dvec3 low, glm::dvec3 high ) {

    box3 result;

    result.min = low;
    result.max = high;

    return result;
  }

  /** Unit cube with its low corner at x along the X axis. */
  box3 cubeAt( double x ) {

    return box( glm::dvec3( x, 0, 0 ), glm::dvec3( x + 1, 1, 1 ) );
  }

  bool everyIndexOnce(
    const std::vector< std::vector< size_t > >& batches, size_t count ) {

    std::vector< int > seen( count, 0 );

    for ( const auto& batch : batches ) {
      for ( size_t index : batch ) {
        if ( index >= count ) {
          return false;
        }
        ++seen[ index ];
      }
    }

    for ( int times : seen ) {
      if ( times != 1 ) {
        return false;
      }
    }

    return true;
  }

  bool membersDisjoint(
    const std::vector< std::vector< size_t > >& batches,
    const std::vector< box3 >& boxes ) {

    for ( const auto& batch : batches ) {
      for ( size_t i = 0; i < batch.size(); ++i ) {
        for ( size_t j = i + 1; j < batch.size(); ++j ) {
          if ( overlaps( padded( boxes[ batch[ i ] ] ), padded( boxes[ batch[ j ] ] ) ) ) {
            return false;
          }
        }
      }
    }

    return true;
  }
}

int main() {

  // A row of separated cubes: one batch, in input order.
  {
    std::vector< box3 > boxes;

    for ( int i = 0; i < 712; ++i ) {
      boxes.push_back( cubeAt( i * 2.0 ) );
    }

    const auto batches = group( boxes );

    check( "separated cutters share one batch", batches.size() == 1 );
    check( "separated cutters keep their order",
      batches.size() == 1 && batches[ 0 ].front() == 0 && batches[ 0 ].back() == 711 );
  }

  // Touching cubes (shared face) must not share a batch: their concatenation
  // would be two shells meeting on a face, not their union.
  {
    std::vector< box3 > boxes = { cubeAt( 0 ), cubeAt( 1 ) };
    const auto batches = group( boxes );

    check( "touching cutters go in separate batches", batches.size() == 2 );
  }

  // A gap below the pad counts as touching; one well above it does not.
  {
    std::vector< box3 > near = { cubeAt( 0 ), cubeAt( 1 + PAD_ABSOLUTE ) };
    std::vector< box3 > far = { cubeAt( 0 ), cubeAt( 1 + 4 * PAD_ABSOLUTE ) };

    check( "a gap inside the pad separates batches", group( near ).size() == 2 );
    check( "a gap past both pads shares a batch", group( far ).size() == 1 );
  }

  // Overlapping chain: 0-1 overlap, 1-2 overlap, 0-2 disjoint. First fit
  // puts 0 and 2 together, 1 alone.
  {
    std::vector< box3 > boxes = { cubeAt( 0 ), cubeAt( 0.5 ), cubeAt( 1.2 ) };
    const auto batches = group( boxes );

    check( "first fit: overlapping chain gives two batches", batches.size() == 2 );
    check( "first fit: first batch holds 0 and 2",
      batches.size() == 2 && batches[ 0 ] == std::vector< size_t >{ 0, 2 } );
    check( "first fit: second batch holds 1",
      batches.size() == 2 && batches[ 1 ] == std::vector< size_t >{ 1 } );
  }

  // Every cutter overlaps every other (all on one spot): one pass each.
  {
    std::vector< box3 > boxes( 5, cubeAt( 0 ) );
    const auto batches = group( boxes );

    check( "mutually overlapping cutters take a batch each", batches.size() == 5 );
  }

  // A mixed field: a grid of notches with every second row shifted onto its
  // neighbours. Whatever the grouping, it must be a partition with disjoint
  // members.
  {
    std::vector< box3 > boxes;

    for ( int row = 0; row < 20; ++row ) {
      for ( int column = 0; column < 30; ++column ) {
        const double shift = ( row % 2 ) * 0.75;
        boxes.push_back( box(
          glm::dvec3( column * 1.5 + shift, row * 0.6, 0 ),
          glm::dvec3( column * 1.5 + shift + 1, row * 0.6 + 1, 1 ) ) );
      }
    }

    const auto batches = group( boxes );

    check( "grid: a partition", everyIndexOnce( batches, boxes.size() ) );
    check( "grid: members disjoint", membersDisjoint( batches, boxes ) );
    check( "grid: fewer batches than cutters", batches.size() < boxes.size() / 10 );
  }

  // Far from the origin the relative pad takes over from the absolute one.
  {
    const double offset = 1e6;
    box3 a = box( glm::dvec3( offset, 0, 0 ), glm::dvec3( offset + 1000, 1, 1 ) );
    box3 b = box( glm::dvec3( offset + 1000 + 2e-5, 0, 0 ), glm::dvec3( offset + 2000, 1, 1 ) );

    check( "relative pad separates large cutters near each other",
      group( { a, b } ).size() == 2 );
  }

  // Two cutters a batch shares must stay apart when runCsg's retry grows
  // each about its own centre (each side by RETRY_GROWTH / 2 of its
  // extent). 100-unit cutters 30 microns apart overlap once grown, so they
  // must not share a batch; 300 microns apart they stay clear and may.
  {
    const auto grown = []( const box3& source ) {
      const glm::dvec3 half = source.interval() * ( RETRY_GROWTH / 2 );
      return box( source.min - half, source.max + half );
    };

    box3 a = box( glm::dvec3( 0, 0, 0 ), glm::dvec3( 100, 100, 100 ) );
    box3 near = box( glm::dvec3( 100 + 3e-5, 0, 0 ), glm::dvec3( 200 + 3e-5, 100, 100 ) );
    box3 far = box( glm::dvec3( 100 + 3e-4, 0, 0 ), glm::dvec3( 200 + 3e-4, 100, 100 ) );

    check( "retry: the near pair would overlap once grown",
      overlaps( grown( a ), grown( near ) ) );
    check( "retry: cutters that would meet once grown go apart",
      group( { a, near } ).size() == 2 );
    check( "retry: the far pair stays clear once grown",
      !overlaps( grown( a ), grown( far ) ) && group( { a, far } ).size() == 1 );
  }

  check( "empty input gives no batches", group( {} ).empty() );

  if ( failures != 0 ) {
    std::printf( "%d failure(s)\n", failures );
    return 1;
  }

  std::printf( "all cutter batching tests passed\n" );
  return 0;
}
