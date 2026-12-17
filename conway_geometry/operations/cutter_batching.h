#pragma once

/*
 * Batching the solid cutters of one subtraction.
 *
 * Why this exists
 * ---------------
 * A subtraction with many cutters, A - B1 - B2 - ... - Bn, used to be n
 * kernel passes, and each pass re-indexes the whole accumulated result, so
 * the cost grew roughly as n^2. Conway flattens long IFC boolean chains into
 * exactly this shape (conway#800: one wall layer carries a 712-link chain of
 * notch cuts), and a host with hundreds of openings has it already.
 *
 * A - B - C is A - ( B u C ), and when B and C neither overlap nor touch,
 * B u C is just the two meshes side by side: separate closed shells in one
 * mesh. So cutters whose bounding boxes are mutually disjoint go to the
 * kernel together, as one mesh and one pass. The 712-cut chain is six
 * passes.
 *
 * What "disjoint" means
 * ---------------------
 * Each box is padded before the test, on every side, by PAD_RELATIVE of its
 * extent plus PAD_ABSOLUTE, so two cutters that touch, or nearly touch,
 * never share a batch. The pad has to cover everything that can move a
 * piece's surface after grouping:
 *
 * - runCsg's open-result retry grows each piece about its own centre by
 *   RETRY_GROWTH of its extent, so each side moves out by half that.
 *   PAD_RELATIVE is twice that, so a grown piece stays inside its padded
 *   box and grown pieces of one batch still cannot meet.
 * - Cleanup's weld tolerance (2^-23) and subtract outset (2 x 2^-23) are
 *   absolute, and PAD_ABSOLUTE is far above both, so welding a batch merges
 *   no vertex of one shell into another, and the outset cannot make two
 *   shells meet.
 *
 * Overlapping or touching cutters still go in different batches, and so
 * still take passes of their own.
 *
 * Only closed cutters are batched (the caller's job): an open shell's
 * winding number reaches outside its bounds, so disjoint bounds do not make
 * two open shells' mesh their union.
 *
 * The grouping is greedy, first fit, in the cutters' own order, so the same
 * input always gives the same batches.
 *
 * Header-only and free of Geometry.h, so test/cutter_batching_test.cpp can
 * build it natively (test/run_native_tests.sh).
 */

#include <algorithm>
#include <atomic>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

#include <glm/glm.hpp>

#include "../structures/box.h"

namespace conway::geometry::cutter_batching {

  // How much runCsg's open-result retry grows a cutter (each batch piece on
  // its own) about its bounds' centre, as a fraction of its extent. Large
  // enough to clear the noise exporters leave between an opening and a hole
  // its host already has (web-ifc's wall-openings fixtures: ~1e-8 of the
  // opening's size), small enough to be invisible (half a micron each side
  // on a metre-wide opening).
  constexpr double RETRY_GROWTH = 1e-6;

  // Pad as a fraction of the box's extent, per side. It must be at least the
  // retry's per-side growth, RETRY_GROWTH / 2, so a grown piece stays within
  // its padded box; twice that leaves room for rounding.
  constexpr double PAD_RELATIVE = RETRY_GROWTH;

  static_assert( PAD_RELATIVE >= RETRY_GROWTH / 2 );

  // Pad in model units (metres for most IFC), 10 microns: well above the
  // 2^-22 (~2.4e-7) subtract outset, well below any gap an exporter means.
  constexpr double PAD_ABSOLUTE = 1e-5;

  // How much a batched pass may grow the solid it cuts, as a fraction of
  // its volume, before the pass is taken for a kernel failure (see
  // acceptPass). Well above the float noise of a signed-volume sum, well
  // below the growth seen when a pass fails (3% on the case that found it).
  constexpr double GROWTH_TOLERANCE = 1e-6;

  namespace detail {

    inline std::atomic< bool > enabled { true };

    // Subtractions that were batched, the cutters that went into them, the
    // kernel passes those cutters took, and the batched passes redone one
    // cutter at a time (acceptPass), since the last read.
    inline std::atomic< uint32_t > subtractions { 0 };
    inline std::atomic< uint32_t > cutters { 0 };
    inline std::atomic< uint32_t > passes { 0 };
    inline std::atomic< uint32_t > fallbacks { 0 };
  }

  /**
   * Kill switch (on by default): with it off, every cutter takes a kernel
   * pass of its own, as before. Bound to JS as setCutterBatching.
   */
  inline void setEnabled( bool value ) {

    detail::enabled.store( value, std::memory_order_relaxed );
  }

  inline bool enabled() {

    return detail::enabled.load( std::memory_order_relaxed );
  }

  /** Count one batched subtraction of `cutterCount` cutters in `passCount` passes. */
  inline void record( uint32_t cutterCount, uint32_t passCount ) {

    detail::subtractions.fetch_add( 1, std::memory_order_relaxed );
    detail::cutters.fetch_add( cutterCount, std::memory_order_relaxed );
    detail::passes.fetch_add( passCount, std::memory_order_relaxed );
  }

  /** Count one batched pass redone one cutter at a time. */
  inline void recordFallback() {

    detail::fallbacks.fetch_add( 1, std::memory_order_relaxed );
  }

  /** [subtractions, cutters, passes, fallbacks] since the last call, then reset. */
  inline std::vector< uint32_t > takeCounts() {

    return {
      detail::subtractions.exchange( 0, std::memory_order_relaxed ),
      detail::cutters.exchange( 0, std::memory_order_relaxed ),
      detail::passes.exchange( 0, std::memory_order_relaxed ),
      detail::fallbacks.exchange( 0, std::memory_order_relaxed ) };
  }

  /**
   * Is a batched pass's result believable?
   *
   * A difference never adds material, so a pass whose result has more
   * volume than the solid it cut has failed. The kernel can fail that way on
   * a batch where it does not on the same cutters one at a time: on one
   * private model, a wall layer already split along hundreds of cutters that
   * only touch it came back 3% larger from a batch of the next 244. The
   * caller then redoes the batch one cutter at a time, which is what the
   * batching replaced, so a refused pass costs time, never correctness
   * against the unbatched path.
   *
   * Only growth is caught. A pass that removes too much is not detectable
   * from volumes alone, because the cutters' overlap with the solid is not
   * known here.
   *
   * @param before The signed volume of the solid the pass cut.
   * @param after The signed volume of the pass's result.
   * @return True to keep the result.
   */
  inline bool acceptPass( double before, double after ) {

    return after <= before + ( GROWTH_TOLERANCE * std::abs( before ) );
  }

  /**
   * Pad a cutter's bounding box for the disjointness test.
   *
   * @param box The cutter's bounding box.
   * @return The box grown on every side by the pad.
   */
  inline box3 padded( const box3& box ) {

    const glm::dvec3 pad =
      ( box.interval() * PAD_RELATIVE ) + glm::dvec3( PAD_ABSOLUTE );

    box3 result = box;

    result.min -= pad;
    result.max += pad;

    return result;
  }

  /**
   * Group cutters into batches whose padded boxes are mutually disjoint.
   *
   * First fit: each cutter joins the first batch none of whose members its
   * padded box overlaps, or starts a new one. Worst case (every cutter
   * overlapping every other) this is quadratic in the cutter count, the
   * same shape as the passes it replaces but over boxes, not meshes.
   *
   * @param boxes The cutters' (unpadded) bounding boxes, in order.
   * @return The batches, each a list of indices into `boxes` in input order;
   * every index appears in exactly one batch.
   */
  inline std::vector< std::vector< size_t > > group( const std::vector< box3 >& boxes ) {

    std::vector< std::vector< size_t > > batches;
    std::vector< std::vector< box3 > > batchBoxes;

    for ( size_t index = 0; index < boxes.size(); ++index ) {

      const box3 box = padded( boxes[ index ] );

      size_t target = batches.size();

      for ( size_t batch = 0; batch < batches.size(); ++batch ) {

        const std::vector< box3 >& members = batchBoxes[ batch ];

        const bool clash = std::any_of(
          members.begin(),
          members.end(),
          [ &box ]( const box3& other ) { return overlaps( other, box ); } );

        if ( !clash ) {

          target = batch;
          break;
        }
      }

      if ( target == batches.size() ) {

        batches.emplace_back();
        batchBoxes.emplace_back();
      }

      batches[ target ].push_back( index );
      batchBoxes[ target ].push_back( box );
    }

    return batches;
  }
}
