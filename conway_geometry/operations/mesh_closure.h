#pragma once

/*
 * Whether a triangle mesh is closed, and counters for how often boolean
 * composition returns one that is not.
 *
 * Why this exists
 * ---------------
 * Nothing in the engine checked a boolean's result. csg.run() can return a
 * mesh with boundary edges (a face dropped at a near-coplanar crossing, a
 * retry that gave up) and the caller appends it to the scene as if it were a
 * solid; the first sign is a hole someone sees in a viewer. web-ifc measures
 * exactly this on its corpus ("open chains") and uses the number to decide
 * when to hand a chain to a reserve kernel. This is the same measurement for
 * Conway, so a kernel change can be judged by a count and not by eye.
 *
 * It is a DIAGNOSTIC, off by default. Boolean composition is the hottest
 * path on opening-heavy IFC models and the check welds and hashes every
 * operand and result, so it costs about as much as the operand Cleanup() it
 * sits beside. With the flag off the cost is one relaxed atomic load per
 * composition. The CLI and regression runs turn it on
 * (setBooleanDiagnostics in conway-api.cpp); nothing in a viewer should.
 *
 * What "closed" means here
 * ------------------------
 * Vertices are welded by EXACT position (bit pattern, with -0 folded onto
 * +0), then every undirected edge is counted. An edge used by one triangle
 * is open; by more than two, non-manifold. Exact welding is deliberate: an
 * epsilon weld would hide the sliver gaps this is meant to find, and an
 * index-only count would call an unwelded but watertight operand (most
 * extraction paths emit per-face vertices) open. Zero-area triangles that
 * repeat a welded vertex are skipped, since they contribute no surface.
 *
 * Orientation is NOT checked: two triangles that share an edge in the same
 * direction still count as closed. That is a different defect (flipped
 * faces) with a different fix, and folding it in would make the open count
 * unusable as a kernel comparison.
 *
 * Header-only and free of Geometry.h so test/mesh_closure_test.cpp can build
 * it natively (test/run_native_tests.sh) without the emscripten toolchain.
 */

#include <atomic>
#include <cstdint>
#include <cstring>
#include <unordered_map>
#include <vector>

#include <glm/glm.hpp>

#include "representation/Topology.h"

namespace conway::geometry {

  struct MeshClosure {

    /** Edges used by exactly one triangle. */
    uint32_t openEdges = 0;

    /** Edges used by more than two triangles. */
    uint32_t nonManifoldEdges = 0;

    bool closed() const { return openEdges == 0 && nonManifoldEdges == 0; }
  };

  namespace mesh_closure_detail {

    struct PositionKey {

      uint64_t bits[ 3 ];

      bool operator==( const PositionKey& other ) const {

        return bits[ 0 ] == other.bits[ 0 ] &&
               bits[ 1 ] == other.bits[ 1 ] &&
               bits[ 2 ] == other.bits[ 2 ];
      }
    };

    struct PositionKeyHash {

      size_t operator()( const PositionKey& key ) const {

        // splitmix-style mix; the three coordinates of mesh vertices share
        // most of their high bits, so a plain xor collides heavily.
        uint64_t hash = 0x9E3779B97F4A7C15ull;

        for ( uint64_t value : key.bits ) {

          hash ^= value + 0x9E3779B97F4A7C15ull + ( hash << 6 ) + ( hash >> 2 );
          hash *= 0xBF58476D1CE4E5B9ull;
          hash ^= hash >> 31;
        }

        return static_cast< size_t >( hash );
      }
    };

    inline PositionKey positionKey( const glm::dvec3& position ) {

      PositionKey key;

      for ( int axis = 0; axis < 3; ++axis ) {

        // Adding +0.0 folds -0.0 onto +0.0, which compare equal as doubles
        // but differ in bit pattern.
        double value = position[ axis ] + 0.0;

        std::memcpy( &key.bits[ axis ], &value, sizeof( value ) );
      }

      return key;
    }
  }

  /**
   * Count the open and non-manifold edges of an indexed triangle mesh.
   *
   * @param vertices The mesh's positions; need not be welded.
   * @param triangles Indices into `vertices`.
   * @return The edge counts; `closed()` is true for an empty mesh.
   */
  inline MeshClosure measureMeshClosure(
      const std::vector< glm::dvec3 >& vertices,
      const std::vector< Triangle >& triangles ) {

    using namespace mesh_closure_detail;

    std::unordered_map< PositionKey, uint32_t, PositionKeyHash > welded;
    std::vector< uint32_t > weldedIndex( vertices.size() );

    welded.reserve( vertices.size() );

    for ( size_t where = 0; where < vertices.size(); ++where ) {

      auto [ found, inserted ] = welded.try_emplace(
        positionKey( vertices[ where ] ),
        static_cast< uint32_t >( welded.size() ) );

      weldedIndex[ where ] = found->second;
    }

    std::unordered_map< uint64_t, uint32_t > edgeUses;

    edgeUses.reserve( triangles.size() * 2 );

    for ( const Triangle& triangle : triangles ) {

      uint32_t corners[ 3 ];
      bool     valid = true;

      for ( int corner = 0; corner < 3; ++corner ) {

        uint32_t index = triangle.vertices[ corner ];

        if ( index >= weldedIndex.size() ) {

          valid = false;
          break;
        }

        corners[ corner ] = weldedIndex[ index ];
      }

      if ( !valid ||
           corners[ 0 ] == corners[ 1 ] ||
           corners[ 1 ] == corners[ 2 ] ||
           corners[ 2 ] == corners[ 0 ] ) {

        continue;
      }

      for ( int corner = 0; corner < 3; ++corner ) {

        uint32_t from = corners[ corner ];
        uint32_t to   = corners[ ( corner + 1 ) % 3 ];

        if ( from > to ) {

          std::swap( from, to );
        }

        ++edgeUses[ ( static_cast< uint64_t >( from ) << 32 ) | to ];
      }
    }

    MeshClosure result;

    for ( const auto& [ edge, uses ] : edgeUses ) {

      if ( uses == 1 ) {

        ++result.openEdges;
      }
      else if ( uses > 2 ) {

        ++result.nonManifoldEdges;
      }
    }

    return result;
  }

  /**
   * Totals over every boolean composition since the last reset, as read out
   * to JS. Plain values so embind can bind it as a value_object.
   */
  struct BooleanDiagnostics {

    /** Compositions measured (BoolSubtract calls while enabled). */
    uint32_t compositions = 0;

    /**
     * Compositions where an operand was already open or non-manifold.
     * Half-space operands are open by construction and are not counted.
     */
    uint32_t openOperandCompositions = 0;

    /** Compositions whose result was open or non-manifold. */
    uint32_t openResults = 0;

    /**
     * The subset of openResults whose operands were all closed: the kernel
     * was given solids and did not return one. This is the number to compare
     * kernels by; the rest is input quality.
     */
    uint32_t openResultsFromClosedOperands = 0;

    /** Open edges summed over all results. */
    uint32_t resultOpenEdges = 0;

    /** Non-manifold edges summed over all results. */
    uint32_t resultNonManifoldEdges = 0;
  };

  namespace boolean_diagnostics_detail {

    // Atomics because staged extraction may compose from more than one
    // thread in the MT build; relaxed ordering is enough for counters that
    // are only read between loads.
    inline std::atomic< bool >     enabled { false };
    inline std::atomic< uint32_t > compositions { 0 };
    inline std::atomic< uint32_t > openOperandCompositions { 0 };
    inline std::atomic< uint32_t > openResults { 0 };
    inline std::atomic< uint32_t > openResultsFromClosedOperands { 0 };
    inline std::atomic< uint32_t > resultOpenEdges { 0 };
    inline std::atomic< uint32_t > resultNonManifoldEdges { 0 };
  }

  inline void setBooleanDiagnosticsEnabled( bool enabled ) {

    boolean_diagnostics_detail::enabled.store( enabled, std::memory_order_relaxed );
  }

  inline bool booleanDiagnosticsEnabled() {

    return boolean_diagnostics_detail::enabled.load( std::memory_order_relaxed );
  }

  inline void resetBooleanDiagnostics() {

    using namespace boolean_diagnostics_detail;

    compositions.store( 0, std::memory_order_relaxed );
    openOperandCompositions.store( 0, std::memory_order_relaxed );
    openResults.store( 0, std::memory_order_relaxed );
    openResultsFromClosedOperands.store( 0, std::memory_order_relaxed );
    resultOpenEdges.store( 0, std::memory_order_relaxed );
    resultNonManifoldEdges.store( 0, std::memory_order_relaxed );
  }

  inline BooleanDiagnostics getBooleanDiagnostics() {

    using namespace boolean_diagnostics_detail;

    BooleanDiagnostics result;

    result.compositions                  = compositions.load( std::memory_order_relaxed );
    result.openOperandCompositions       = openOperandCompositions.load( std::memory_order_relaxed );
    result.openResults                   = openResults.load( std::memory_order_relaxed );
    result.openResultsFromClosedOperands = openResultsFromClosedOperands.load( std::memory_order_relaxed );
    result.resultOpenEdges               = resultOpenEdges.load( std::memory_order_relaxed );
    result.resultNonManifoldEdges        = resultNonManifoldEdges.load( std::memory_order_relaxed );

    return result;
  }

  /**
   * Record one composition.
   *
   * @param operandsClosed Whether every non-half-space operand was closed.
   * @param result The closure of the composition's result.
   */
  inline void recordBooleanComposition( bool operandsClosed, const MeshClosure& result ) {

    using namespace boolean_diagnostics_detail;

    compositions.fetch_add( 1, std::memory_order_relaxed );

    if ( !operandsClosed ) {

      openOperandCompositions.fetch_add( 1, std::memory_order_relaxed );
    }

    if ( !result.closed() ) {

      openResults.fetch_add( 1, std::memory_order_relaxed );

      if ( operandsClosed ) {

        openResultsFromClosedOperands.fetch_add( 1, std::memory_order_relaxed );
      }

      resultOpenEdges.fetch_add( result.openEdges, std::memory_order_relaxed );
      resultNonManifoldEdges.fetch_add( result.nonManifoldEdges, std::memory_order_relaxed );
    }
  }
}
