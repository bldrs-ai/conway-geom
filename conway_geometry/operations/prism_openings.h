#pragma once

/*
 * Openings cut through a prism host in 2D.
 *
 * Why this exists
 * ---------------
 * Most voided IFC elements are an extruded host (a slab, a wall drawn from
 * its elevation) with openings extruded through it along the same axis. The
 * mesh kernel subtracts those one cutter at a time: each pass re-indexes the
 * growing host, a host with hundreds of penetrations runs into the chain
 * depth budget (conway#800), and every pass is a chance for the
 * near-coplanar failures the closure check counts. In this shape the answer
 * is planar: the host's cross-section minus the openings' sections, extruded
 * between the host's two caps. That is what this computes, in one pass for
 * any number of openings.
 *
 * What qualifies
 * --------------
 * The host must be a right prism along some axis d: every triangle faces
 * either along d (a cap, at one of exactly two offsets) or across it (a
 * side). An opening qualifies when it is a right prism along the same d
 * with a single section loop, spans at least the host's two caps, lies
 * strictly inside the host's section (clear of its boundary and of its own
 * holes by a tolerance), and is clear of every opening already taken. Any
 * opening that does not is left to the mesh kernel, which then runs on this
 * result. Exact-position welding finds the cap loops, so an unwelded or
 * T-junctioned host simply does not qualify; nothing here repairs input.
 *
 * Header-only and free of Geometry.h, so test/prism_openings_test.cpp can
 * build it natively (test/run_native_tests.sh).
 */

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <unordered_map>
#include <utility>
#include <vector>

#include <glm/glm.hpp>
#include <mapbox/earcut.hpp>

#include "mesh_closure.h"

namespace conway::geometry::prism_openings {

  namespace detail {

    inline std::atomic< bool > enabled { true };

    // Hosts cut here and openings cut through them, since the last read.
    inline std::atomic< uint32_t > hostsCut { 0 };
    inline std::atomic< uint32_t > openingsCut { 0 };
  }

  /** [hosts cut, openings cut] since the last call, then reset. */
  inline std::pair< uint32_t, uint32_t > takeCounts() {

    return {
      detail::hostsCut.exchange( 0, std::memory_order_relaxed ),
      detail::openingsCut.exchange( 0, std::memory_order_relaxed ) };
  }

  /**
   * Kill switch for the fast path (on by default): with it off, every
   * opening goes to the mesh kernel as before. Bound to JS as
   * setPrismOpeningFastPath.
   */
  inline void setEnabled( bool value ) {

    detail::enabled.store( value, std::memory_order_relaxed );
  }

  inline bool enabled() {

    return detail::enabled.load( std::memory_order_relaxed );
  }

  struct Mesh {

    std::vector< glm::dvec3 > vertices;
    std::vector< glm::uvec3 > triangles;
  };

  namespace detail {

    // A face this close to parallel or perpendicular to the axis counts as
    // exactly so. Exporters that write noise above this (web-ifc's
    // wall-openings fixtures) are left to the kernel.
    constexpr double ANGLE_TOLERANCE = 1e-9;

    // Planar tolerance as a fraction of the host's extent.
    constexpr double RELATIVE_TOLERANCE = 1e-7;

    // Candidate axes tried per host: a box offers three, an L-shaped prism
    // a handful; more than this is not a prism worth testing.
    constexpr size_t MAX_AXES = 8;

    struct Loop {

      std::vector< uint32_t >   ids;     // welded vertex ids, CCW about d
      std::vector< glm::dvec2 > points;  // the same, in the section plane
      double                    area = 0; // signed: outer > 0, hole < 0
    };

    struct Prism {

      double             lo = 0;
      double             hi = 0;
      std::vector< Loop > top;
      std::vector< Loop > bottom;
      std::vector< uint32_t > sides;  // triangle indices
    };

    struct Welded {

      std::vector< glm::dvec3 > positions;
      std::vector< glm::uvec3 > triangles;
    };

    inline Welded weld( const Mesh& mesh ) {

      using namespace mesh_closure_detail;

      Welded result;
      std::unordered_map< PositionKey, uint32_t, PositionKeyHash > ids;
      std::vector< uint32_t > remap( mesh.vertices.size() );

      for ( size_t i = 0; i < mesh.vertices.size(); ++i ) {

        auto [ where, inserted ] = ids.try_emplace(
          positionKey( mesh.vertices[ i ] ),
          static_cast< uint32_t >( result.positions.size() ) );

        if ( inserted ) {
          result.positions.push_back( mesh.vertices[ i ] );
        }

        remap[ i ] = where->second;
      }

      for ( const glm::uvec3& triangle : mesh.triangles ) {

        result.triangles.emplace_back(
          remap[ triangle.x ], remap[ triangle.y ], remap[ triangle.z ] );
      }

      return result;
    }

    inline double signedArea( const std::vector< glm::dvec2 >& points ) {

      double area = 0;

      if ( points.empty() ) {
        return 0;
      }

      // Relative to a point on the loop, so a host far from the origin
      // keeps its area (and its winding) instead of losing it to
      // cancellation.
      const glm::dvec2 anchor = points[ 0 ];

      for ( size_t i = 0, j = points.size() - 1; i < points.size(); j = i++ ) {
        const glm::dvec2 a = points[ j ] - anchor;
        const glm::dvec2 b = points[ i ] - anchor;
        area += a.x * b.y - b.x * a.y;
      }

      return area * 0.5;
    }

    /**
     * Boundary loops of a set of cap triangles, by directed edges without a
     * twin. Fails (nullopt) where a vertex has two boundary edges leaving
     * it, or a chain does not close.
     */
    inline std::optional< std::vector< Loop > > capLoops(
        const Welded& mesh,
        const std::vector< uint32_t >& caps,
        const glm::dvec3& u,
        const glm::dvec3& v,
        bool reverse ) {

      std::map< std::pair< uint32_t, uint32_t >, int > directed;

      for ( uint32_t index : caps ) {

        const glm::uvec3& t = mesh.triangles[ index ];
        const uint32_t corners[ 3 ] = { t.x, t.y, t.z };

        for ( int e = 0; e < 3; ++e ) {
          ++directed[ { corners[ e ], corners[ ( e + 1 ) % 3 ] } ];
        }
      }

      std::unordered_map< uint32_t, uint32_t > next;

      for ( const auto& [ edge, count ] : directed ) {

        if ( edge.first == edge.second ) {
          continue;
        }

        const auto twin = directed.find( { edge.second, edge.first } );
        const int twins = twin == directed.end() ? 0 : twin->second;

        if ( count - twins == 1 ) {

          if ( !next.emplace( edge.first, edge.second ).second ) {
            return std::nullopt;
          }
        } else if ( count != twins ) {

          return std::nullopt;
        }
      }

      std::vector< Loop > loops;

      while ( !next.empty() ) {

        Loop loop;
        const uint32_t start = next.begin()->first;
        uint32_t at = start;

        do {

          const auto step = next.find( at );

          if ( step == next.end() ) {
            return std::nullopt;
          }

          loop.ids.push_back( at );
          at = step->second;
          next.erase( step );

        } while ( at != start );

        if ( loop.ids.size() < 3 ) {
          return std::nullopt;
        }

        if ( reverse ) {
          std::reverse( loop.ids.begin(), loop.ids.end() );
        }

        for ( uint32_t id : loop.ids ) {

          const glm::dvec3& p = mesh.positions[ id ];
          loop.points.emplace_back( glm::dot( p, u ), glm::dot( p, v ) );
        }

        loop.area = signedArea( loop.points );
        loops.push_back( std::move( loop ) );
      }

      return loops;
    }

    inline std::optional< Prism > analyse(
        const Welded& mesh,
        const glm::dvec3& d,
        const glm::dvec3& u,
        const glm::dvec3& v,
        double tolerance ) {

      Prism prism;
      std::vector< uint32_t > tops;
      std::vector< uint32_t > bottoms;

      double topLow = std::numeric_limits< double >::max();
      double topHigh = -topLow;
      double bottomLow = topLow;
      double bottomHigh = -topLow;

      for ( uint32_t index = 0; index < mesh.triangles.size(); ++index ) {

        const glm::uvec3& t = mesh.triangles[ index ];
        const glm::dvec3& a = mesh.positions[ t.x ];
        const glm::dvec3& b = mesh.positions[ t.y ];
        const glm::dvec3& c = mesh.positions[ t.z ];

        const glm::dvec3 normal = glm::cross( b - a, c - a );
        const double length = glm::length( normal );

        if ( !( length > 0 ) ) {
          continue;
        }

        const double alignment = glm::dot( normal, d ) / length;

        if ( std::abs( alignment ) < ANGLE_TOLERANCE ) {

          prism.sides.push_back( index );
          continue;
        }

        if ( std::abs( alignment ) < 1.0 - ANGLE_TOLERANCE ) {
          return std::nullopt;
        }

        double& low = alignment > 0 ? topLow : bottomLow;
        double& high = alignment > 0 ? topHigh : bottomHigh;

        for ( const glm::dvec3* p : { &a, &b, &c } ) {

          const double offset = glm::dot( *p, d );
          low = std::min( low, offset );
          high = std::max( high, offset );
        }

        ( alignment > 0 ? tops : bottoms ).push_back( index );
      }

      if ( tops.empty() || bottoms.empty() ||
           topHigh - topLow > tolerance || bottomHigh - bottomLow > tolerance ) {
        return std::nullopt;
      }

      prism.lo = ( bottomLow + bottomHigh ) * 0.5;
      prism.hi = ( topLow + topHigh ) * 0.5;

      // An inside-out mesh puts its "top" faces below its bottom ones.
      if ( !( prism.hi - prism.lo > tolerance ) ) {
        return std::nullopt;
      }

      for ( uint32_t index : prism.sides ) {

        const glm::uvec3& t = mesh.triangles[ index ];

        for ( uint32_t id : { t.x, t.y, t.z } ) {

          const double offset = glm::dot( mesh.positions[ id ], d );

          if ( offset < prism.lo - tolerance || offset > prism.hi + tolerance ) {
            return std::nullopt;
          }
        }
      }

      auto top = capLoops( mesh, tops, u, v, false );
      auto bottom = capLoops( mesh, bottoms, u, v, true );

      if ( !top || !bottom ) {
        return std::nullopt;
      }

      prism.top = std::move( *top );
      prism.bottom = std::move( *bottom );

      return prism;
    }

    /** Winding number of `point` about a loop. */
    inline int winding( const glm::dvec2& point, const std::vector< glm::dvec2 >& loop ) {

      int result = 0;

      for ( size_t i = 0, j = loop.size() - 1; i < loop.size(); j = i++ ) {

        const glm::dvec2& a = loop[ j ];
        const glm::dvec2& b = loop[ i ];
        const double side =
          ( b.x - a.x ) * ( point.y - a.y ) - ( point.x - a.x ) * ( b.y - a.y );

        if ( a.y <= point.y ) {
          if ( b.y > point.y && side > 0 ) {
            ++result;
          }
        } else if ( b.y <= point.y && side < 0 ) {
          --result;
        }
      }

      return result;
    }

    inline double pointSegmentDistance(
        const glm::dvec2& p, const glm::dvec2& a, const glm::dvec2& b ) {

      const glm::dvec2 ab = b - a;
      const double lengthSquared = glm::dot( ab, ab );
      const double t = lengthSquared > 0 ?
        std::clamp( glm::dot( p - a, ab ) / lengthSquared, 0.0, 1.0 ) : 0.0;

      return glm::length( p - ( a + ab * t ) );
    }

    inline bool segmentsCross(
        const glm::dvec2& a, const glm::dvec2& b,
        const glm::dvec2& c, const glm::dvec2& d ) {

      auto orient = []( const glm::dvec2& p, const glm::dvec2& q, const glm::dvec2& r ) {
        return ( q.x - p.x ) * ( r.y - p.y ) - ( q.y - p.y ) * ( r.x - p.x );
      };

      const double o1 = orient( a, b, c );
      const double o2 = orient( a, b, d );
      const double o3 = orient( c, d, a );
      const double o4 = orient( c, d, b );

      return ( ( o1 > 0 ) != ( o2 > 0 ) ) && ( ( o3 > 0 ) != ( o4 > 0 ) );
    }

    /** Whether two loops' boundaries come within `tolerance` of each other. */
    inline bool boundariesNear(
        const std::vector< glm::dvec2 >& first,
        const std::vector< glm::dvec2 >& second,
        double tolerance ) {

      for ( size_t i = 0, j = first.size() - 1; i < first.size(); j = i++ ) {

        for ( size_t k = 0, l = second.size() - 1; k < second.size(); l = k++ ) {

          if ( segmentsCross( first[ j ], first[ i ], second[ l ], second[ k ] ) ||
               pointSegmentDistance( first[ i ], second[ l ], second[ k ] ) <= tolerance ||
               pointSegmentDistance( second[ k ], first[ j ], first[ i ] ) <= tolerance ) {
            return true;
          }
        }
      }

      return false;
    }

    /** Index of the smallest outer loop containing `point`, or -1. */
    inline int containingOuter( const std::vector< Loop >& loops, const glm::dvec2& point ) {

      int best = -1;

      for ( size_t i = 0; i < loops.size(); ++i ) {

        if ( loops[ i ].area > 0 && winding( point, loops[ i ].points ) != 0 &&
             ( best < 0 || loops[ i ].area < loops[ best ].area ) ) {
          best = static_cast< int >( i );
        }
      }

      return best;
    }
  }

  /**
   * Cut the openings that qualify (see the header comment) through `host`.
   *
   * @param host The host mesh; need not be welded.
   * @param openings The cutters.
   * @param result Set to the host with the qualifying openings cut, when any
   * qualify.
   * @param taken Set to one flag per opening: true if it was cut here.
   * @param requireAll Cut nothing unless every opening qualifies. The mesh
   * kernel is fragile on this function's output (its caps are fans of long
   * earcut triangles): on one private model, kernel passes over a host cut
   * here missed or invented percent-level volume that the same cutters
   * through the uncut host did not (conway#800). A caller that would send
   * the leftover openings to the kernel asks for all or none.
   * @return Whether any opening was cut.
   */
  inline bool cutThroughOpenings(
      const Mesh& host,
      const std::vector< Mesh >& openings,
      Mesh& result,
      std::vector< bool >& taken,
      bool requireAll = false ) {

    using namespace detail;

    taken.assign( openings.size(), false );

    const Welded welded = weld( host );

    if ( welded.triangles.empty() || openings.empty() ) {
      return false;
    }

    glm::dvec3 low( std::numeric_limits< double >::max() );
    glm::dvec3 high( -std::numeric_limits< double >::max() );

    for ( const glm::dvec3& p : welded.positions ) {
      low = glm::min( low, p );
      high = glm::max( high, p );
    }

    const double tolerance = glm::length( high - low ) * RELATIVE_TOLERANCE;

    // Candidate axes: the host's distinct face normals, largest area first.
    std::vector< std::pair< double, glm::dvec3 > > axes;

    for ( const glm::uvec3& t : welded.triangles ) {

      const glm::dvec3 normal = glm::cross(
        welded.positions[ t.y ] - welded.positions[ t.x ],
        welded.positions[ t.z ] - welded.positions[ t.x ] );
      const double length = glm::length( normal );

      if ( !( length > 0 ) ) {
        continue;
      }

      glm::dvec3 axis = normal / length;
      bool found = false;

      for ( auto& [ area, existing ] : axes ) {

        if ( std::abs( glm::dot( existing, axis ) ) > 1.0 - ANGLE_TOLERANCE ) {
          area += length;
          found = true;
          break;
        }
      }

      if ( !found ) {

        if ( axes.size() >= 64 ) {
          return false;
        }

        // One sign per axis, so a prism's two caps land on the same entry.
        const double largest =
          std::abs( axis.x ) >= std::abs( axis.y ) && std::abs( axis.x ) >= std::abs( axis.z ) ?
            axis.x : ( std::abs( axis.y ) >= std::abs( axis.z ) ? axis.y : axis.z );

        axes.emplace_back( length, largest < 0 ? -axis : axis );
      }
    }

    std::sort( axes.begin(), axes.end(),
      []( const auto& a, const auto& b ) { return a.first > b.first; } );

    if ( axes.size() > MAX_AXES ) {
      axes.resize( MAX_AXES );
    }

    struct Choice {

      glm::dvec3 d, u, v;
      Prism host;
      std::vector< size_t > openings;
      std::vector< std::vector< glm::dvec2 > > sections;
    };

    std::optional< Choice > best;

    for ( const auto& [ area, d ] : axes ) {

      const glm::dvec3 seed =
        std::abs( d.z ) < 0.9 ? glm::dvec3( 0, 0, 1 ) : glm::dvec3( 1, 0, 0 );
      const glm::dvec3 u = glm::normalize( glm::cross( seed, d ) );
      const glm::dvec3 v = glm::cross( d, u );

      std::optional< Prism > prism = analyse( welded, d, u, v, tolerance );

      if ( !prism ) {
        continue;
      }

      Choice choice { d, u, v, std::move( *prism ), {}, {} };

      for ( size_t index = 0; index < openings.size(); ++index ) {

        const Welded opening = weld( openings[ index ] );
        std::optional< Prism > cutter = analyse( opening, d, u, v, tolerance );

        if ( !cutter || cutter->top.size() != 1 || !( cutter->top[ 0 ].area > 0 ) ||
             cutter->lo > choice.host.lo + tolerance ||
             cutter->hi < choice.host.hi - tolerance ) {
          continue;
        }

        const std::vector< glm::dvec2 >& section = cutter->top[ 0 ].points;
        bool clear = true;

        // Strictly inside the host's section at both caps: every vertex in
        // its material (winding 1), and no boundary near the host's.
        for ( const std::vector< Loop >* caps : { &choice.host.top, &choice.host.bottom } ) {

          for ( const glm::dvec2& point : section ) {

            int total = 0;

            for ( const Loop& loop : *caps ) {
              total += winding( point, loop.points );
            }

            if ( total != 1 ) {
              clear = false;
              break;
            }
          }

          for ( size_t i = 0; clear && i < caps->size(); ++i ) {

            if ( boundariesNear( section, ( *caps )[ i ].points, tolerance ) ) {
              clear = false;
            }
          }

          // Nor around one of the host's own loops: a cutter that encloses
          // an existing hole (or an island inside one) without touching it
          // has every vertex in material, but the cut would leave the old
          // hole's walls standing inside the new one and hand earcut nested
          // holes. The kernel merges those; this path doesn't.
          for ( size_t i = 0; clear && i < caps->size(); ++i ) {

            if ( winding( ( *caps )[ i ].points[ 0 ], section ) != 0 ) {
              clear = false;
            }
          }

          if ( !clear ) {
            break;
          }
        }

        // Clear of the openings already taken: no boundary contact, and
        // neither inside the other.
        for ( size_t i = 0; clear && i < choice.sections.size(); ++i ) {

          const std::vector< glm::dvec2 >& other = choice.sections[ i ];

          if ( boundariesNear( section, other, tolerance ) ||
               winding( section[ 0 ], other ) != 0 ||
               winding( other[ 0 ], section ) != 0 ) {
            clear = false;
          }
        }

        if ( clear ) {
          choice.openings.push_back( index );
          choice.sections.push_back( section );
        }
      }

      if ( !choice.openings.empty() &&
           ( !best || choice.openings.size() > best->openings.size() ) ) {
        best = std::move( choice );
      }
    }

    if ( !best ) {
      return false;
    }

    const Choice& choice = *best;

    if ( requireAll && choice.openings.size() != openings.size() ) {
      return false;
    }

    result.vertices = welded.positions;
    result.triangles.clear();

    for ( uint32_t index : choice.host.sides ) {
      result.triangles.push_back( welded.triangles[ index ] );
    }

    // Each section's corners at the two cap planes, made once so the caps
    // and the walls share them exactly.
    std::vector< std::vector< uint32_t > > topIds( choice.sections.size() );
    std::vector< std::vector< uint32_t > > bottomIds( choice.sections.size() );

    for ( size_t s = 0; s < choice.sections.size(); ++s ) {

      for ( const glm::dvec2& point : choice.sections[ s ] ) {

        const glm::dvec3 planar = choice.u * point.x + choice.v * point.y;

        topIds[ s ].push_back( static_cast< uint32_t >( result.vertices.size() ) );
        result.vertices.push_back( planar + choice.d * choice.host.hi );
        bottomIds[ s ].push_back( static_cast< uint32_t >( result.vertices.size() ) );
        result.vertices.push_back( planar + choice.d * choice.host.lo );
      }
    }

    using Point = std::array< double, 2 >;

    auto cap = [&]( const std::vector< Loop >& loops,
                    const std::vector< std::vector< uint32_t > >& sectionIds,
                    bool facingUp ) {

      for ( size_t outer = 0; outer < loops.size(); ++outer ) {

        if ( !( loops[ outer ].area > 0 ) ) {
          continue;
        }

        std::vector< std::vector< Point > > polygon;
        std::vector< uint32_t > ids;

        auto addRing = [&]( const std::vector< glm::dvec2 >& points,
                            const std::vector< uint32_t >& ringIds ) {

          std::vector< Point > ring;

          for ( size_t i = 0; i < points.size(); ++i ) {
            ring.push_back( { points[ i ].x, points[ i ].y } );
            ids.push_back( ringIds[ i ] );
          }

          polygon.push_back( std::move( ring ) );
        };

        addRing( loops[ outer ].points, loops[ outer ].ids );

        for ( size_t hole = 0; hole < loops.size(); ++hole ) {

          if ( loops[ hole ].area < 0 &&
               containingOuter( loops, loops[ hole ].points[ 0 ] ) ==
                 static_cast< int >( outer ) ) {
            addRing( loops[ hole ].points, loops[ hole ].ids );
          }
        }

        for ( size_t s = 0; s < choice.sections.size(); ++s ) {

          if ( containingOuter( loops, choice.sections[ s ][ 0 ] ) ==
                 static_cast< int >( outer ) ) {
            addRing( choice.sections[ s ], sectionIds[ s ] );
          }
        }

        const std::vector< uint32_t > triangles = mapbox::earcut< uint32_t >( polygon );

        for ( size_t t = 0; t + 2 < triangles.size(); t += 3 ) {

          uint32_t a = ids[ triangles[ t ] ];
          uint32_t b = ids[ triangles[ t + 1 ] ];
          uint32_t c = ids[ triangles[ t + 2 ] ];

          const glm::dvec3 normal = glm::cross(
            result.vertices[ b ] - result.vertices[ a ],
            result.vertices[ c ] - result.vertices[ a ] );

          if ( ( glm::dot( normal, choice.d ) > 0 ) != facingUp ) {
            std::swap( b, c );
          }

          result.triangles.emplace_back( a, b, c );
        }
      }
    };

    cap( choice.host.top, topIds, true );
    cap( choice.host.bottom, bottomIds, false );

    // Walls face into the opening: d x (b - a) for a section wound CCW.
    for ( size_t s = 0; s < choice.sections.size(); ++s ) {

      const size_t count = choice.sections[ s ].size();

      for ( size_t i = 0; i < count; ++i ) {

        const size_t j = ( i + 1 ) % count;

        result.triangles.emplace_back( bottomIds[ s ][ i ], topIds[ s ][ i ], topIds[ s ][ j ] );
        result.triangles.emplace_back( bottomIds[ s ][ i ], topIds[ s ][ j ], bottomIds[ s ][ j ] );
      }
    }

    for ( size_t index : choice.openings ) {
      taken[ index ] = true;
    }

    detail::hostsCut.fetch_add( 1, std::memory_order_relaxed );
    detail::openingsCut.fetch_add(
      static_cast< uint32_t >( choice.openings.size() ), std::memory_order_relaxed );

    return true;
  }
}
