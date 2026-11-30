#pragma once

#include "hash_functions.h"
#include "representation/Geometry.h"
#include "csg/csg_utils.h"
#include "structures/box.h"
#include "operations/morton_code_utils.h"
#include <bit>
#include <algorithm>
#include <utility>
#include <vector>

namespace conway::geometry {

  struct VertexWelder {

    // The two lookups below were std::unordered_multimap / unordered_map until
    // bldrs-ai/conway#804. Both are node-based, so every insert was a malloc
    // and every clear() a free per node -- on PSB900 the weld was ~30% of
    // geometry time, most of it allocator (and, on the MT build, allocator
    // mutex) traffic. They are now flat open-addressing tables over vectors
    // that keep their capacity across welds, so after the largest weld seen
    // so far the hot loop allocates nothing. Capacity is grown inside the
    // caller's AllocTagScope( AllocSite::VertexWeld ) like every other
    // container here, so alloc_telemetry still books it as the welder's
    // persistent scratch.
    //
    // Weld output does not depend on lookup or iteration order: every
    // candidate pair within tolerance is merged regardless of the order the
    // candidates are visited in, and UnionFind::merge() always keeps the
    // minimum index as the root, so the partition, its roots and therefore
    // unique_mapping / remap / the welded vertices are the same as before.

    static constexpr uint32_t EMPTY_SLOT = UINT32_MAX;

    /** One spatial cell: its Morton code and the most recently inserted
     *  vertex in it; earlier ones chain through cell_next. */
    struct CellSlot {
      uint32_t code;
      uint32_t head;
    };

    UnionFind< uint32_t >                         unified;
    // Open-addressing table of vertex indices keyed by the vertex's exact
    // coordinates (operator==, as std::unordered_map compared them).
    std::vector< uint32_t >                       exact_slots;
    // Open-addressing table of occupied spatial cells keyed by Morton code.
    std::vector< CellSlot >                       cell_slots;
    // Per-vertex link to the previous vertex inserted into the same cell.
    std::vector< uint32_t >                       cell_next;
    uint32_t                                      table_mask = 0;
    std::vector< uint32_t >                       remap;
    std::vector< Triangle >                       old_triangles;
    std::vector< glm::vec3 >                      old_corner_normals;
    std::vector< glm::vec3 >                      rebuilt_corner_normals;
    std::vector< glm::dvec3 >                     converged;
    std::vector< uint32_t >                       unique_mapping;
    std::vector< glm::dvec3 >                     area_weighted_normals;

    /** Power-of-two slot count keeping both tables at most half full. */
    static uint32_t table_capacity( uint32_t count ) {

      uint64_t capacity = 16;

      while ( capacity < uint64_t( count ) * 2 ) {

        capacity <<= 1;
      }

      return static_cast< uint32_t >( capacity );
    }

    static uint64_t mix64( uint64_t value ) {

      // MurmurHash3's fmix64 finaliser: linear probing needs well-spread low
      // bits, which neither raw coordinate bits nor Morton codes give.
      value ^= value >> 33;
      value *= 0xff51afd7ed558ccdULL;
      value ^= value >> 33;
      value *= 0xc4ceb9fe1a85ec53ULL;
      value ^= value >> 33;

      return value;
    }

    static uint64_t coordinate_bits( double value ) {

      // Equal under operator== must hash equal, and -0.0 == 0.0. NaN never
      // compares equal, so its hash cannot matter.
      if ( value == 0.0 ) {

        value = 0.0;
      }

      return std::bit_cast< uint64_t >( value );
    }

    static uint32_t exact_hash( const glm::dvec3& vertex ) {

      uint64_t hashValue =
        mix64( coordinate_bits( vertex.x ) ^
          mix64( coordinate_bits( vertex.y ) ^
            mix64( coordinate_bits( vertex.z ) ) ) );

      return static_cast< uint32_t >( hashValue );
    }

    static uint32_t cell_hash( uint32_t code ) {

      return static_cast< uint32_t >( mix64( code ) );
    }

    /** Find the vertex bitwise-equal (operator==) to vertices[ where ] that
     *  was inserted first, or insert where and return it. */
    uint32_t exact_find_or_insert(
      const std::vector< glm::dvec3 >& vertices,
      uint32_t where ) {

      const glm::dvec3& vertex = vertices[ where ];
      uint32_t*         slots  = exact_slots.data();

      for ( uint32_t slot = exact_hash( vertex ) & table_mask;;
        slot = ( slot + 1 ) & table_mask ) {

        uint32_t occupant = slots[ slot ];

        if ( occupant == EMPTY_SLOT ) {

          slots[ slot ] = where;

          return where;
        }

        if ( vertices[ occupant ] == vertex ) {

          return occupant;
        }
      }
    }

    /** Head of the vertex chain for a cell, or EMPTY_SLOT if unoccupied. */
    uint32_t cell_head( uint32_t code ) const {

      const CellSlot* slots = cell_slots.data();

      for ( uint32_t slot = cell_hash( code ) & table_mask;;
        slot = ( slot + 1 ) & table_mask ) {

        const CellSlot& occupant = slots[ slot ];

        if ( occupant.head == EMPTY_SLOT || occupant.code == code ) {

          return occupant.head;
        }
      }
    }

    void cell_insert( uint32_t code, uint32_t where ) {

      CellSlot* slots = cell_slots.data();

      for ( uint32_t slot = cell_hash( code ) & table_mask;;
        slot = ( slot + 1 ) & table_mask ) {

        CellSlot& occupant = slots[ slot ];

        if ( occupant.head == EMPTY_SLOT ) {

          occupant.code = code;
          cell_next[ where ] = EMPTY_SLOT;
          occupant.head = where;

          return;
        }

        if ( occupant.code == code ) {

          cell_next[ where ] = occupant.head;
          occupant.head = where;

          return;
        }
      }
    }

    void weld( Geometry& toWeld, double tolerance, bool outset = false ) {

      std::vector< glm::dvec3 >& vertices = toWeld.vertices;

      unified.reset();
      remap.resize( toWeld.vertices.size() );
      old_triangles.clear();
      old_corner_normals.clear();
      converged.clear();
      unique_mapping.clear();

      box3 boundingBox;

      for ( glm::dvec3 vertex : vertices ) {

        boundingBox.merge( vertex );
      }

      glm::dvec3 interval = boundingBox.interval();

      uint32_t largestComponent = largest_component( interval );

      if ( interval[ largestComponent ] == 0 ) {

        interval += DBL_EPSILON;
      }

      double inverseStep = 1.0 / std::max( interval[ largestComponent ] / double( MAX_MORTON_COMPONENT ), tolerance );

      uint32_t verticesSize = static_cast< uint32_t >( vertices.size() );

      unified.allocate( verticesSize );
      converged.reserve( verticesSize );

      // Sized per weld rather than to the high-water mark so the reset below
      // costs O( this weld ), not O( the largest weld so far ); resize() within
      // existing capacity does not allocate. Every slot is rewritten here, so
      // nothing from the previous weld survives.
      uint32_t tableSize = table_capacity( verticesSize );

      table_mask = tableSize - 1;
      exact_slots.resize( tableSize );
      cell_slots.resize( tableSize );
      cell_next.resize( verticesSize );

      std::fill( exact_slots.begin(), exact_slots.end(), EMPTY_SLOT );
      std::fill( cell_slots.begin(), cell_slots.end(), CellSlot{ 0, EMPTY_SLOT } );

      for (
        uint32_t where = 0;
        where < verticesSize;
        ++where) {

        glm::dvec3& vertex = vertices[ where ];

        converged.push_back( vertex );

        // Bit-exact duplicate fast path. At the weld tolerance ( DBL_EPSILON )
        // same_point() is satisfied only by bitwise-identical coordinates for
        // any vertex of magnitude above ~1 ( one ULP there already exceeds the
        // tolerance ), so degenerate geometry that collapses many faces onto a
        // single point yields many bitwise-identical vertices in one Morton
        // cell. The spatial probe below then costs O( cluster^2 ) same_point()
        // calls — 215 s on Jetenginestep's shaft. A bitwise-identical vertex is
        // interchangeable under same_point(), so it can merge straight into the
        // first occurrence's set and skip both the spatial probe and the hash
        // insert: any later vertex within tolerance still matches the retained
        // representative, so the union-find partition is unchanged. Roots are
        // order-independent ( merge() unions by minimum index ), so the
        // byte-for-byte weld output is identical.
        uint32_t exactRep = exact_find_or_insert( vertices, where );

        if ( exactRep != where ) {

          uint32_t foundRep  = unified.find( exactRep );
          uint32_t foundThis = unified.find( where );

          if ( foundRep != foundThis ) {

            uint32_t mergeIndex = unified.merge( foundRep, foundThis );

            converged[ mergeIndex ] = vertices[ mergeIndex ];
          }

          continue;
        }

        glm::uvec3 coord = unpacked_coord3( vertex, boundingBox.min, inverseStep );

        for ( int32_t z = -1; z <= 1; ++z ) {

          int32_t probeZ = static_cast< int32_t >( coord.z ) + z;

          if ( probeZ < 0 || probeZ > static_cast< int32_t >( MAX_MORTON_COMPONENT ) ) {
         
            continue;
          }

          for ( int32_t y = -1; y <= 1; ++y ) {

            int32_t probeY = static_cast<int32_t>( coord.y ) + y;

            if ( probeY < 0 || probeY > static_cast<int32_t>( MAX_MORTON_COMPONENT ) ) {

              continue;
            }

            for ( int32_t x = -1; x <= 1; ++x ) {

              int32_t probeX = static_cast<int32_t>( coord.x ) + x;

              if ( probeX < 0 || probeX > static_cast<int32_t>( MAX_MORTON_COMPONENT ) ) {

                continue;
              }

              glm::uvec3 probeCoord =
                glm::uvec3( 
                  static_cast< uint32_t >( probeX ),
                  static_cast< uint32_t >( probeY ), 
                  static_cast< uint32_t >( probeZ ) );

              // Using morton makes up for "dumb" integer hash code implementations.
              uint32_t mortonProbeCoord = pack( probeCoord );

              for ( uint32_t candidate = cell_head( mortonProbeCoord );
                candidate != EMPTY_SLOT;
                candidate = cell_next[ candidate ] ) {

                const glm::dvec3& candidateCoord = vertices[ candidate ];

                if ( same_point( candidateCoord, vertex, tolerance ) ) {

                  uint32_t foundCandidate = unified.find( candidate );
                  uint32_t foundThis      = unified.find( where );

                  if ( foundCandidate != foundThis ) {

                    uint32_t mergeIndex = unified.merge( foundCandidate, foundThis );

                    converged[ mergeIndex ] = vertices[ mergeIndex ];
                  }
                }
              }
            }
          }
        }

        cell_insert( pack( coord ), where );
      }

      unique_mapping.reserve( unified.sets() );

      unified.optimize( unique_mapping );
      remap.resize( vertices.size() );

      vertices.resize( unique_mapping.size() );

      uint32_t vertexIndex = 0;

      for ( uint32_t uniqueItem : unique_mapping ) {

        remap[ uniqueItem ]       = vertexIndex;
        vertices[ vertexIndex++ ] = converged[ uniqueItem ];
      }

      std::swap( old_triangles, toWeld.triangles );

      // The rebuild below drops degenerate triangles, so triangle indices shift
      // and the analytic corner normals cannot simply be left in place. Swap
      // them out alongside the triangles and re-push only the survivors, in the
      // same corner order — i0/i1/i2 are corners 0/1/2 of the source triangle,
      // so the correspondence is positional (bldrs-ai/conway#667).
      std::swap( old_corner_normals, toWeld.corner_normals );

      bool hasCornerNormals = !old_corner_normals.empty();

      // Rebuilt separately rather than pushed straight into the geometry:
      // MakeTriangle maintains the 3-per-triangle invariant itself by appending
      // zeros whenever the array is non-empty, so writing into it inside the
      // loop as well would append six entries per triangle from the second one
      // on. Assigned back once the rebuild is done.
      rebuilt_corner_normals.clear();

      if ( hasCornerNormals ) {

        rebuilt_corner_normals.reserve( old_corner_normals.size() );
      }

      toWeld.triangle_edges.clear();
      toWeld.edges.clear();
      toWeld.edge_map.clear();

      for ( size_t sourceTriangle = 0, sourceEnd = old_triangles.size();
        sourceTriangle < sourceEnd;
        ++sourceTriangle ) {

        const Triangle& triangle = old_triangles[ sourceTriangle ];

        uint32_t i0 = remap[ unified.find( triangle.vertices[ 0 ] ) ];
        uint32_t i1 = remap[ unified.find( triangle.vertices[ 1 ] ) ];
        uint32_t i2 = remap[ unified.find( triangle.vertices[ 2 ] ) ];

        if ( i0 == i1 || i1 == i2 || i2 == i0 ) {

          continue;
        }

        if ( is_zero_area_triangle(
          vertices[ i0 ],
          vertices[ i1 ],
          vertices[ i2 ] ) ) {

          continue;
        }

        toWeld.MakeTriangle( i0, i1, i2 );

        if ( hasCornerNormals ) {

          size_t base = sourceTriangle * 3;

          rebuilt_corner_normals.push_back( old_corner_normals[ base ] );
          rebuilt_corner_normals.push_back( old_corner_normals[ base + 1 ] );
          rebuilt_corner_normals.push_back( old_corner_normals[ base + 2 ] );
        }
      }

      if ( hasCornerNormals ) {

        toWeld.corner_normals = rebuilt_corner_normals;
      }

      if ( outset ) {

        area_weighted_normals.clear();
        area_weighted_normals.resize( vertices.size() );

        for ( const Triangle& triangle : toWeld.triangles ) {
              
          uint32_t i0 = triangle.vertices[ 0 ];
          uint32_t i1 = triangle.vertices[ 1 ];
          uint32_t i2 = triangle.vertices[ 2 ];

          const glm::dvec3& v0 = vertices[ i0 ];
          const glm::dvec3& v1 = vertices[ i1 ];
          const glm::dvec3& v2 = vertices[ i2 ];

          glm::dvec3 normal = glm::cross( v1 - v0, v2 - v0 );

          area_weighted_normals[ i0 ] += normal;
          area_weighted_normals[ i1 ] += normal;
          area_weighted_normals[ i2 ] += normal;
        }

        for ( uint32_t vertexIndex = 0, end = vertices.size(); vertexIndex < end; ++vertexIndex ) {

          glm::dvec3 vertexOffset = glm::sign( area_weighted_normals[ vertexIndex ] );

          //printf( "%f %f %f\n", vertexOffset.x, vertexOffset.y, vertexOffset.z );

          glm::dvec3& vertex = vertices[ vertexIndex ];

          vertex += 2.0 * ( tolerance  ) * vertexOffset;

          vertex /= 0.5 * tolerance;
          vertex = glm::round( vertex );
          vertex *= 0.5 * tolerance;

        }

      } else {

        for ( uint32_t vertexIndex = 0, end = vertices.size(); vertexIndex < end; ++vertexIndex ) {

          glm::dvec3& vertex = vertices[ vertexIndex ];

          vertex /= 0.5 * tolerance;
          vertex = glm::round( vertex );
          vertex *= 0.5 * tolerance;
        }
      }
        
      size_t triangleIndex = 0;

      while ( triangleIndex < toWeld.triangles.size() ) {
              
        const Triangle& triangle = toWeld.triangles[ triangleIndex ];

        uint32_t i0 = triangle.vertices[ 0 ];
        uint32_t i1 = triangle.vertices[ 1 ];
        uint32_t i2 = triangle.vertices[ 2 ];

        if( i0 == i1 || i0 == i2 || i1 == i2 ) {

          toWeld.DeleteTriangle( static_cast< uint32_t >( triangleIndex ) );
          continue;
        }

        const glm::dvec3& v0 = vertices[ i0 ];
        const glm::dvec3& v1 = vertices[ i1 ];
        const glm::dvec3& v2 = vertices[ i2 ];

        if ( is_zero_area_triangle(
          v0,
          v1,
          v2 ) ) {

          toWeld.DeleteTriangle( static_cast< uint32_t >( triangleIndex ) );
          continue;
        }

        ++triangleIndex;
      }
    }
  };
}