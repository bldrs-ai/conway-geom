#pragma once

/*
 * Manifold as an experimental boolean kernel, behind a flag that is off by
 * default.
 *
 * Why this exists
 * ---------------
 * libmanifold has been linked into every wasm target for years without a
 * caller (roadmap ifc-t101: "Manifold is linked but never called"). It is
 * the reserve kernel the roadmap names for chains the conway kernel leaves
 * open. This wires it in so that it can be measured against the conway
 * kernel on real models (ifc_regression_main --manifold-booleans, with
 * --boolean-diagnostics), before anyone decides to use it.
 *
 * What it does, and what it gives up
 * ----------------------------------
 * Both operands are welded by exact position and handed to Manifold. If
 * Manifold refuses either one (not a closed 2-manifold, a non-finite
 * vertex), the caller falls back to the conway kernel, so with the flag on a
 * model never loses a cut it had. A half-space operand always goes to the
 * conway kernel.
 *
 * This Manifold is the vendored 2023 one, whose Mesh holds float positions.
 * Operands are re-centred on their shared bounds before narrowing, which
 * keeps about seven significant digits relative to the pair's extent: a
 * tenth of a millimetre on a 100 m pair in millimetres, but enough to move
 * digests and to weld near-coincident vertices together. That is one of the
 * things the experiment is meant to show, not a defect to hide.
 */

#include <atomic>
#include <limits>
#include <optional>
#include <unordered_map>
#include <vector>

#include <glm/glm.hpp>

#include "manifold.h"

#include "mesh_closure.h"
#include "representation/Geometry.h"

namespace conway::geometry::manifold_boolean {

  namespace detail {

    inline std::atomic< bool > enabled { false };

    // Calls answered by Manifold, and calls handed back to the conway
    // kernel because Manifold refused an operand. Read by the CLI.
    inline std::atomic< uint32_t > used { 0 };
    inline std::atomic< uint32_t > refused { 0 };

    inline manifold::Mesh toMesh( const Geometry& geometry, const glm::dvec3& centre ) {

      using namespace mesh_closure_detail;

      manifold::Mesh mesh;
      std::unordered_map< PositionKey, int, PositionKeyHash > ids;
      std::vector< int > remap( geometry.vertices.size() );

      for ( size_t i = 0; i < geometry.vertices.size(); ++i ) {

        auto [ where, inserted ] = ids.try_emplace(
          positionKey( geometry.vertices[ i ] ),
          static_cast< int >( mesh.vertPos.size() ) );

        if ( inserted ) {
          mesh.vertPos.push_back( glm::vec3( geometry.vertices[ i ] - centre ) );
        }

        remap[ i ] = where->second;
      }

      for ( const Triangle& triangle : geometry.triangles ) {

        const int a = remap[ triangle.vertices[ 0 ] ];
        const int b = remap[ triangle.vertices[ 1 ] ];
        const int c = remap[ triangle.vertices[ 2 ] ];

        // A triangle that welds onto itself has no surface; Manifold would
        // read it as a defect.
        if ( a != b && b != c && c != a ) {
          mesh.triVerts.emplace_back( a, b, c );
        }
      }

      return mesh;
    }
  }

  inline void setEnabled( bool value ) {

    detail::enabled.store( value, std::memory_order_relaxed );
  }

  inline bool enabled() {

    return detail::enabled.load( std::memory_order_relaxed );
  }

  inline uint32_t usedCount() {

    return detail::used.load( std::memory_order_relaxed );
  }

  inline uint32_t refusedCount() {

    return detail::refused.load( std::memory_order_relaxed );
  }

  inline void resetCounts() {

    detail::used.store( 0, std::memory_order_relaxed );
    detail::refused.store( 0, std::memory_order_relaxed );
  }

  /**
   * Run a boolean through Manifold.
   *
   * @return The result, or nullopt when Manifold refused an operand (the
   * caller then runs the conway kernel).
   */
  inline std::optional< Geometry > run(
      manifold::Manifold::OpType operation,
      const Geometry& first,
      const Geometry& second ) {

    glm::dvec3 low( std::numeric_limits< double >::max() );
    glm::dvec3 high( -std::numeric_limits< double >::max() );

    for ( const Geometry* operand : { &first, &second } ) {

      for ( const glm::dvec3& vertex : operand->vertices ) {
        low = glm::min( low, vertex );
        high = glm::max( high, vertex );
      }
    }

    if ( !( low.x <= high.x ) ) {
      return std::nullopt;
    }

    const glm::dvec3 centre = ( low + high ) * 0.5;

    try {

      const manifold::Manifold a( detail::toMesh( first, centre ) );
      const manifold::Manifold b( detail::toMesh( second, centre ) );

      if ( a.Status() != manifold::Manifold::Error::NO_ERROR ||
           b.Status() != manifold::Manifold::Error::NO_ERROR ) {

        detail::refused.fetch_add( 1, std::memory_order_relaxed );
        return std::nullopt;
      }

      const manifold::Mesh mesh = a.Boolean( b, operation ).GetMesh();

      Geometry result;

      for ( const glm::vec3& vertex : mesh.vertPos ) {
        result.MakeVertex( glm::dvec3( vertex ) + centre );
      }

      for ( const glm::ivec3& triangle : mesh.triVerts ) {
        result.MakeTriangle(
          static_cast< uint32_t >( triangle.x ),
          static_cast< uint32_t >( triangle.y ),
          static_cast< uint32_t >( triangle.z ) );
      }

      detail::used.fetch_add( 1, std::memory_order_relaxed );

      return result;

    } catch ( ... ) {

      // This Manifold reports some failures (topology checks in its
      // constructor) by throwing.
      detail::refused.fetch_add( 1, std::memory_order_relaxed );
      return std::nullopt;
    }
  }
}
