#pragma once

#include <cmath>
#include <limits>
#include <glm/glm.hpp>

#include "structures/winged_edge.h"
#include "structures/scratch_arena.h"
#include "structures/alloc_telemetry.h"
#include <memory_resource>
#include <queue>
#include "representation/Geometry.h"
#include "representation/IfcGeometryReps.h"
#include "operations/math_utils.h"
#include "operations/deflection_certificate.h"

#if defined (_MSC_VER)

#pragma warning( push )
#pragma warning( disable : 26812 )

#endif

#include "CDT.h"


#if defined (_MSC_VER)

#pragma warning( pop )

#endif

namespace conway::geometry {

  /**
   * A UV parameterized vertex on 2 parameter surface.
   */
  struct ParameterVertex {

    glm::dvec3 point;
    glm::dvec2 uv;

  };

  /** Position accessors so bound computations span both mesh vertex types. */
  inline const glm::dvec3& refinementPoint( const glm::dvec3& vertex ) {
    return vertex;
  }

  /** Position of a UV parameterized vertex. */
  inline const glm::dvec3& refinementPoint( const ParameterVertex& vertex ) {
    return vertex.point;
  }

  /**
   * How fine a deflection target the enclosing OBJECT's extent permits, as a
   * fraction of it. Read it as a display bound: at a camera that frames the
   * object on a ~1000px viewport, one pixel is 1e-3 of it, so 1e-5 of it is
   * a hundredth of a pixel — a hundred-fold zoom of headroom past the point
   * where refinement can still be seen.
   *
   * It exists because the per-face convention below, right for a part, is
   * wrong for a mosaic. `Arty_Z7.stp`'s silkscreen is 1,189 extruded-glyph
   * solids whose stroke sidewalls are 10,224 b-spline faces with a MEDIAN
   * DIAGONAL OF 0.126mm; 0.1% of such a face is a target of 0.126um, roughly
   * a thousandth of a pixel at any zoom a user reaches, and chasing it costs
   * 96% of that model's geometry payload and 89% of its geometry time
   * (bldrs-ai/conway#564). The ten thousand tiles are one visual object —
   * the printed legend — and the object, not the tile, is what sets how
   * finely it is worth resolving. That object is the defining
   * representation: `Arty_Z7_Top_Silk` is one shape representation holding
   * all 654 glyph solids, 139.03mm across against a 1.20mm median glyph.
   *
   * The floor bites only a face smaller than
   * OBJECT_DEFLECTION_FLOOR_FACTOR / RELATIVE_DEFLECTION_FACTOR = 1% of its
   * representation, and it coarsens such a face by exactly the ratio by
   * which it falls short of that 1%. Every face at or above it — which is
   * every face a mechanical part is mostly made of — keeps the target it has
   * today. That containment is the whole point: a globally coarser
   * RELATIVE_DEFLECTION_FACTOR buys the same time on Arty_Z7 but facets
   * `create-a-tube` across 29.8% of its pixels, which is precisely what
   * the 0.1% factor exists to prevent.
   */
  constexpr double OBJECT_DEFLECTION_FLOOR_FACTOR = 1e-5;

  /**
   * Squared deflection threshold for `tesselate`, relative to the seed
   * mesh's own extent — 0.1% of its bounding-box diagonal, squared to match
   * the squared-deflection comparison in the refinement loop — floored at
   * OBJECT_DEFLECTION_FLOOR_FACTOR of the extent of the object the face
   * belongs to.
   *
   * Unit-independence is the point. The shared absolute MAX_DEFLECTION
   * (1e-6, i.e. 1mm linear deflection) silently assumed millimetre-ish
   * numeric scale: in metre-unit STEP files (Onshape AP242 exports) every
   * curved face smaller than a metre bottomed out on the absolute constant
   * and stopped refining at ~1mm true deflection — visibly faceted
   * fingertip-sized B-spline/cylinder faces on the AmazingHand model —
   * while in millimetre-unit files the same constant was so fine it read
   * as "refine until the triangle budget runs out" (see the extrusion
   * unwrap's jet-compressor note). The relative criterion follows the
   * 0.1%-of-extent convention the revolution/extrusion/cylinder unwraps
   * already used; the tiny floor (the 2^-24 loop-point quantisation grid
   * of IfcCurve::Add3d, below which a deflection target is meaningless)
   * only guards degenerate zero-extent seeds against refine-to-zero churn.
   *
   * @param mesh The seed mesh about to be refined.
   * @param representationExtent The diagonal of the extent of the
   *                    REPRESENTATION that defines this face, in the same
   *                    units as the mesh's vertices, pinned once per
   *                    representation by the extractor that owns the parsed
   *                    file. Scoping it to the definition rather than to the
   *                    model is what makes it well defined at all — see
   *                    ParamsAddFaceToGeometry::representationExtent. Zero
   *                    means "not known" and leaves the per-face target
   *                    unfloored, which is the pre-#564 behaviour; the IFC
   *                    front end passes zero.
   * @return The squared deflection threshold to pass to `tesselate`.
   */
  template< typename VertexType >
  inline double relativeDeflectionSquared(
      const WingedEdgeMesh< VertexType >& mesh,
      double representationExtent ) {

    glm::dvec3 boxMin( std::numeric_limits< double >::max() );
    glm::dvec3 boxMax( std::numeric_limits< double >::lowest() );

    for ( const VertexType& vertex : mesh.vertices ) {

      const glm::dvec3& point = refinementPoint( vertex );

      boxMin = glm::min( boxMin, point );
      boxMax = glm::max( boxMax, point );
    }

    constexpr double RELATIVE_DEFLECTION_FACTOR = 1e-3;
    constexpr double MIN_DEFLECTION             = 0x1p-24;

    double deflection =
      mesh.vertices.empty() ?
        0.0 :
        glm::distance( boxMin, boxMax ) * RELATIVE_DEFLECTION_FACTOR;

    // A non-finite or negative extent is treated as "not known" rather than
    // propagated: std::max would carry a NaN straight into the refinement
    // comparison, where every `>` is false and the loop stops on the first
    // edge, silently under-tessellating the whole model.
    if ( std::isfinite( representationExtent ) && representationExtent > 0.0 ) {

      deflection =
        std::max(
          deflection, representationExtent * OBJECT_DEFLECTION_FLOOR_FACTOR );
    }

    return std::max( MIN_DEFLECTION * MIN_DEFLECTION, deflection * deflection );
  }

  /**
   * Compute the normal of a parameter vertex.
   * 
   * Note we normalize the edge vectors for stability.
   */
  glm::dvec3 computeNormal(
    const ParameterVertex& v0,
    const ParameterVertex& v1,
    const ParameterVertex& v2
  ) {

    glm::dvec3 v01(v1.point - v0.point);
    glm::dvec3 v02(v2.point - v0.point);

    glm::dvec3 norm = 
      glm::cross( glm::normalize( v01 ), glm::normalize( v02 ) );

    return glm::normalize( norm );
  }

  /**
   * Calulate the area of the triangle
   */
  double computeArea(
    const ParameterVertex& v0,
    const ParameterVertex& v1,
    const ParameterVertex& v2
  ) {
    glm::dvec3 v01(v1.point - v0.point);
    glm::dvec3 v02(v2.point - v0.point);

    glm::dvec3 norm = glm::cross(v01, v02);

    double result = glm::length( norm );

    if ( std::isnan( result ) ) {
      result = 0.001;
    }

    return result;
  }

  /**
   * Is a triangle wound counterclockwise in UV space.
   */
  bool isCCW(
    const ParameterVertex& v0,
    const ParameterVertex& v1,
    const ParameterVertex& v2
  ) {
    double a = v1.uv.x * v0.uv.y + v2.uv.x * v1.uv.y + v0.uv.x * v2.uv.y;
    double b = v0.uv.x * v1.uv.y + v1.uv.x * v2.uv.y + v2.uv.x * v0.uv.y;

    return a < b;
  }

  /**
   * A candidate edge for splitting with the parameter vertex.
   */
  template< typename VertexType > 
  struct CandidateEdge {

    double   deflection;
    uint32_t edge;

    VertexType vertex;
  };

  /**
   * Sorting operator for candidate edge priority.
   */
  template < typename VertexType >
  inline bool operator<( const CandidateEdge< VertexType >& left, const CandidateEdge< VertexType >& right ) {

    return ( left.deflection < right.deflection ) ||
      ( left.deflection == right.deflection && left.edge < right.edge );
  }

  /**
   * Decide, once for a whole face, whether the analytic surface normal points
   * along the face's triangle winding or against it.
   *
   * Derived from the mesh rather than from `same_sense` because the two append
   * overloads reach their final winding by different routes — one negates the
   * surface normal and flips to agree, the other flips on a CCW test in the
   * parameter domain — so a shared convention read off the flag would be wrong
   * for one of them. The winding of the emitted triangles is the authoritative
   * outward direction by the time this runs, so ask it directly.
   *
   * The vote is area-weighted (the cross product is left unnormalized) and
   * taken over the whole face, which is what makes it robust: a face is one
   * surface with one orientation, and the sliver triangles along a trimmed
   * boundary — whose individual winding normals are the unreliable ones this
   * whole change exists to stop trusting — carry almost no weight.
   *
   * @param mesh The tesselated mesh, with final winding.
   * @param positionOf Maps a mesh vertex to its position.
   * @param vertexNormals Per-mesh-vertex surface normals, from
   *   evaluateVertexNormals().
   * @return +1.0 when the surface normal agrees with the winding, else -1.0.
   */
  template< typename VertexType, typename PositionFunction >
  inline double analyticNormalSign(
    const WingedEdgeMesh< VertexType >& mesh,
    PositionFunction&& positionOf,
    const std::vector< glm::dvec3 >& vertexNormals ) {

    double agreement = 0.0;

    for ( const ConnectedTriangle& triangle : mesh.triangles ) {

      uint32_t i0 = triangle.vertices[ 0 ];
      uint32_t i1 = triangle.vertices[ 1 ];
      uint32_t i2 = triangle.vertices[ 2 ];

      const glm::dvec3& p0 = positionOf( mesh.vertices[ i0 ] );
      const glm::dvec3& p1 = positionOf( mesh.vertices[ i1 ] );
      const glm::dvec3& p2 = positionOf( mesh.vertices[ i2 ] );

      glm::dvec3 winding = glm::cross( p1 - p0, p2 - p0 );

      // Summed at the corners rather than evaluated once at the centroid: a
      // centroid can fall on the axis of a cylinder or cone, where the normal
      // is undefined, even when all three corners are well away from it.
      glm::dvec3 outward =
        vertexNormals[ i0 ] + vertexNormals[ i1 ] + vertexNormals[ i2 ];

      double contribution = glm::dot( winding, outward );

      if ( std::isfinite( contribution ) ) {

        agreement += contribution;
      }
    }

    return agreement < 0.0 ? -1.0 : 1.0;
  }

  /**
   * Evaluate the analytic surface normal once per MESH VERTEX.
   *
   * Corners that share a mesh vertex share its position and parameters, so they
   * share its surface normal exactly — this is a cache, not an approximation.
   * Evaluating per corner instead costs about six times as much (the average
   * vertex valence), which on B-spline faces was the difference between a cheap
   * change and a 3.4x geometry-time regression while the B-spline normal went
   * through tinynurbs::surfaceNormal, which rebuilds the whole homogeneous
   * control grid on the heap per call. RationalSurfaceEvaluator::normal() now
   * computes the same bits from its cached grid (bldrs-ai/conway#866), so
   * the per-corner cost is smaller than it was - the cache still saves the
   * valence factor of it.
   *
   * @param mesh The tesselated mesh.
   * @param normalOf Maps a mesh vertex to its outward surface normal.
   * @return One normal per mesh vertex, zero where undefined.
   */
  template< typename VertexType, typename NormalFunction >
  inline std::vector< glm::dvec3 > evaluateVertexNormals(
    const WingedEdgeMesh< VertexType >& mesh,
    NormalFunction&& normalOf ) {

    std::vector< glm::dvec3 > normals;

    normals.reserve( mesh.vertices.size() );

    for ( const VertexType& vertex : mesh.vertices ) {

      glm::dvec3 normal = normalOf( vertex );

      double length = glm::length( normal );

      // A pole, an apex, or a collapsed B-spline row: no usable normal. Stored
      // as zero so both consumers below read it as "fall back".
      normals.push_back(
        ( !std::isfinite( length ) || length < DBL_EPSILON ) ?
          glm::dvec3( 0.0 ) : normal / length );
    }

    return normals;
  }

  /**
   * Evaluate and store the analytic surface normal at each corner of one
   * triangle, oriented to match the face's sense.
   *
   * A point where the normal is undefined — a cone apex, a sphere pole, the
   * axis of a surface of revolution — yields a zero or non-finite vector.
   * Those corners are left at zero, which Reify() reads as "fall back to the
   * face normal", rather than being normalized into a NaN that would poison the
   * whole smoothing group.
   *
   * @param geometry Destination geometry.
   * @param triangleIndex Triangle whose corners are being recorded.
   * @param vertexNormals Per-mesh-vertex normals from evaluateVertexNormals().
   * @param i0 Mesh vertex index at corner 0.
   * @param i1 Mesh vertex index at corner 1.
   * @param i2 Mesh vertex index at corner 2.
   * @param sign +1 or -1, from analyticNormalSign() for the whole face.
   */
  inline void recordCornerNormals(
    Geometry& geometry,
    uint32_t  triangleIndex,
    const std::vector< glm::dvec3 >& vertexNormals,
    uint32_t i0,
    uint32_t i1,
    uint32_t i2,
    double sign ) {

    geometry.SetCornerNormals(
      triangleIndex,
      glm::vec3( vertexNormals[ i0 ] * sign ),
      glm::vec3( vertexNormals[ i1 ] * sign ),
      glm::vec3( vertexNormals[ i2 ] * sign ) );
  }

  /**
   * Append a winged edge mesh
   */
  inline void appendMeshToGeometry( WingedEdgeMesh< ParameterVertex >& mesh, Geometry& geometry, bool sameSense ) {

    uint32_t baseVertex = geometry.vertices.size();

    for ( ConnectedTriangle& triangle : mesh.triangles ) {

      uint32_t v0 = triangle.vertices[ 0 ];
      uint32_t v1 = triangle.vertices[ 1 ];
      uint32_t v2 = triangle.vertices[ 2 ];

      if ( ( !isCCW(  
        mesh.vertices[ v0 ],
        mesh.vertices[ v1 ],
        mesh.vertices[ v2 ] ) ) != sameSense ) {

        std::swap( triangle.vertices[ 0 ], triangle.vertices[ 2 ] );
        std::swap( triangle.edges[ 0 ], triangle.edges[ 2 ] );
      }

    }

    for ( size_t vertexIndex = 0, end = mesh.vertices.size(); vertexIndex < end; ++vertexIndex ) {

      // Note, we have to have local versions of vertex and normal
      // cos addpoint isn't const correct.
      geometry.MakeVertex( mesh.vertices[ vertexIndex ].point );
    }

    for ( const ConnectedTriangle& triangle : mesh.triangles ) {

      geometry.MakeTriangle(
        baseVertex + triangle.vertices[ 0 ],
        baseVertex + triangle.vertices[ 1 ],
        baseVertex + triangle.vertices[ 2 ] );
    }
  }

  /**
   * UV-parameterized append that also records the analytic normal per corner.
   *
   * Same body as the three-argument overload above — the winding decision is
   * unchanged — with the shading normals captured in the second pass, after the
   * corner order is final. Split as an overload rather than a default argument
   * so the callers that have no surface normal to give keep byte-identical
   * output (bldrs-ai/conway#667).
   *
   * Takes the normal per VERTEX rather than per point, because a B-spline's
   * normal is a function of (u, v) and only the vertex carries that; the
   * quadric surfaces just read `.point` and ignore the parameters.
   *
   * @param mesh The tesselated mesh.
   * @param geometry Destination geometry.
   * @param sameSense The face's same_sense flag.
   * @param normalOf Maps a ParameterVertex to its outward surface normal.
   */
  template< typename NormalFunction >
  inline void appendMeshToGeometry(
    WingedEdgeMesh< ParameterVertex >& mesh,
    Geometry& geometry,
    bool sameSense,
    NormalFunction&& normalOf ) {

    uint32_t baseVertex = geometry.vertices.size();

    for ( ConnectedTriangle& triangle : mesh.triangles ) {

      uint32_t v0 = triangle.vertices[ 0 ];
      uint32_t v1 = triangle.vertices[ 1 ];
      uint32_t v2 = triangle.vertices[ 2 ];

      if ( ( !isCCW(
        mesh.vertices[ v0 ],
        mesh.vertices[ v1 ],
        mesh.vertices[ v2 ] ) ) != sameSense ) {

        std::swap( triangle.vertices[ 0 ], triangle.vertices[ 2 ] );
        std::swap( triangle.edges[ 0 ], triangle.edges[ 2 ] );
      }
    }

    for ( size_t vertexIndex = 0, end = mesh.vertices.size(); vertexIndex < end; ++vertexIndex ) {

      geometry.MakeVertex( mesh.vertices[ vertexIndex ].point );
    }

    auto positionOf = []( const ParameterVertex& vertex ) -> const glm::dvec3& {

      return vertex.point;
    };

    std::vector< glm::dvec3 > vertexNormals =
      evaluateVertexNormals( mesh, normalOf );

    double sign = analyticNormalSign( mesh, positionOf, vertexNormals );

    for ( const ConnectedTriangle& triangle : mesh.triangles ) {

      uint32_t triangleIndex = geometry.MakeTriangle(
        baseVertex + triangle.vertices[ 0 ],
        baseVertex + triangle.vertices[ 1 ],
        baseVertex + triangle.vertices[ 2 ] );

      recordCornerNormals(
        geometry,
        triangleIndex,
        vertexNormals,
        triangle.vertices[ 0 ],
        triangle.vertices[ 1 ],
        triangle.vertices[ 2 ],
        sign );
    }
  }

  /**
   * Append a winged edge mesh 
   */
  inline void appendMeshToGeometry( WingedEdgeMesh< glm::dvec3 >& mesh, Geometry& geometry ) {

    uint32_t baseVertex = geometry.vertices.size();

    geometry.vertices.reserve( geometry.vertices.size() + mesh.vertices.size() );
    geometry.vertices.insert(
      geometry.vertices.end(),
      mesh.vertices.begin(),
      mesh.vertices.end() );

    for ( const ConnectedTriangle& triangle : mesh.triangles ) {   

      uint32_t v0 = triangle.vertices[ 0 ];
      uint32_t v1 = triangle.vertices[ 1 ];
      uint32_t v2 = triangle.vertices[ 2 ];

      if ( conway::orient2D(  
        mesh.vertices[ v0 ],
        mesh.vertices[ v1 ],
        mesh.vertices[ v2 ]) < 0 ) {

        std::swap( v0, v2 );
      }

      geometry.MakeTriangle(
        baseVertex + v0,
        baseVertex + v1,
        baseVertex + v2 );
    }
  }

  /**
   * Append a winged edge mesh, orienting every triangle against the
   * analytic normal of the surface it lies on.
   *
   * The two-argument overload above cannot do this. It calls orient2D,
   * which projects each triangle onto ITS OWN best axis pair and forces a
   * positive sign there. On a planar face every triangle shares a plane,
   * one projection is chosen for all of them, and the result is
   * consistent. On a curved face the dominant axis changes as the surface
   * turns, so triangles end up oriented toward a fixed half-space instead
   * of consistently outward — roughly a 180 degree arc of every cylinder
   * came back wound inward, while planar faces were always correct
   * (https://github.com/bldrs-ai/conway/issues/459).
   *
   * Taking the normal from the surface removes the guess: `normalAt`
   * returns the surface's own outward normal at a point (it need not be
   * unit length, only correctly directed), and `sameSense` applies the
   * STEP advanced_face flag that says whether the face agrees with it —
   * so a boss and the bore it sits in get opposite windings from the same
   * cylinder, which is what the flag is for. The unwrap paths previously
   * computed `sameSense` and then discarded it here.
   *
   * @param mesh The tesselated mesh, in world space.
   * @param geometry Destination geometry.
   * @param sameSense The face's same_sense flag.
   * @param normalAt Outward surface normal at a point.
   */
  template< typename NormalFunction >
  inline void appendMeshToGeometry(
    WingedEdgeMesh< glm::dvec3 >& mesh,
    Geometry& geometry,
    bool sameSense,
    NormalFunction&& normalAt ) {

    uint32_t baseVertex = geometry.vertices.size();

    geometry.vertices.reserve( geometry.vertices.size() + mesh.vertices.size() );
    geometry.vertices.insert(
      geometry.vertices.end(),
      mesh.vertices.begin(),
      mesh.vertices.end() );

    // Vertices here ARE positions, so the winding function applies unchanged.
    // Evaluated once per vertex, not once per corner — see
    // evaluateVertexNormals for why that matters.
    std::vector< glm::dvec3 > vertexNormals =
      evaluateVertexNormals( mesh, normalAt );

    for ( const ConnectedTriangle& triangle : mesh.triangles ) {

      uint32_t v0 = triangle.vertices[ 0 ];
      uint32_t v1 = triangle.vertices[ 1 ];
      uint32_t v2 = triangle.vertices[ 2 ];

      const glm::dvec3& p0 = mesh.vertices[ v0 ];
      const glm::dvec3& p1 = mesh.vertices[ v1 ];
      const glm::dvec3& p2 = mesh.vertices[ v2 ];

      glm::dvec3 winding = glm::cross( p1 - p0, p2 - p0 );
      glm::dvec3 outward = normalAt( ( p0 + p1 + p2 ) / 3.0 );

      if ( !sameSense ) {

        outward = -outward;
      }

      double agreement = glm::dot( winding, outward );

      // A zero dot means a degenerate triangle or a point where the
      // normal is undefined (on the axis). Neither has an orientation
      // worth flipping for, so it is left as the triangulator produced
      // it rather than swapped on the sign of noise.
      if ( agreement < 0.0 ) {

        std::swap( v0, v2 );
      }

      uint32_t triangleIndex = geometry.MakeTriangle(
        baseVertex + v0,
        baseVertex + v1,
        baseVertex + v2 );

      // Record the analytic normal per corner. `outward` above is only the
      // direction at the centroid, used to pick a winding; shading wants the
      // normal AT each corner. No analyticNormalSign() vote is needed here,
      // unlike the UV overload: this loop has just forced every triangle's
      // winding to agree with `sameSense`-negated `normalAt`, so that same
      // negation is the shading sign by construction (bldrs-ai/conway#667).
      recordCornerNormals(
        geometry,
        triangleIndex,
        vertexNormals,
        v0,
        v1,
        v2,
        sameSense ? 1.0 : -1.0 );
    }
  }

  /**
   * How far an off-diagonal has to have turned away from the edge whose
   * subdivision created it before the two stop being comparable, as the sine
   * of the angle between them in uv - see the OFF-DIAGONAL note in `tesselate`
   * below, which is where this is used and why it has to exist at all.
   *
   * 0.999 is 87.4 degrees: the ceiling is lifted only where the two edges are
   * very nearly ORTHOGONAL, which is where the parent's key is not a weak
   * proxy for the off-diagonal's but no information about it whatsoever.
   *
   * THE PRINCIPLE SAYS WHAT MAY NOT BE BOUNDED; THIS NUMBER SAYS HOW MUCH OF
   * THAT THE CORPUS WILL CURRENTLY BEAR, AND THE TWO ARE NOT THE SAME THING.
   * It is set as high - the relaxation as narrow - as it is because every
   * wider setting was measured against `Right_Hand.step` and every wider
   * setting costs something:
   *
   *   0.999  the four gated solids ( #19701, #19702, #19715, #19720 ) keep
   *          their signed volumes, their degenerate-triangle counts and their
   *          triangle counts, and `ADVANCED_FACE`s #18856, #18790 and #19333
   *          every column. One face in the corpus moves: #18961, 1.41mm2,
   *          gains 2 triangles of which one welds degenerate and is dropped,
   *          taking its spurious open edges from 0 to 3.
   *   0.99   adds #19333's normal-deviation p90 at 2.66 degrees rather than
   *          2.62, and +174 triangles on #19702.
   *   0.95   and 0.9 move the volumes themselves: #19702 to 26,439.9mm3 and
   *          #19720 to 3,476.5mm3 (from 26,443.3 and 3,476.8, against
   *          OpenCascade's 26,732.7 and 3,478.5), and #19333's peak vertex
   *          valence from 842 to 932.
   *   0.1    which is what the "only where the edges are nearly PARALLEL"
   *          reading of the rule would actually ask for, is far worse again:
   *          the budget goes into subdividing slivers into slivers, #19702
   *          carries 18,531 degenerate triangles instead of 3,546, and the
   *          control face #18790 stops matching itself.
   *
   * So this closes the hole conservatively rather than completely. The loop
   * still under-refines an anisotropic face somewhat - on the seed in
   * `codexAnisotropicCase` it settles at 0.0216 where the unbounded loop
   * reaches 0.0149 - and getting the rest needs the budget spent better, not
   * a smaller number here.
   */
  constexpr double OFF_DIAGONAL_COMPARABLE_SINE = 0.999;

  /**
   * The default for `tesselate`'s edge legalizer: never flip, so refinement
   * is pure bisection, as it is for every surface but a B-spline.
   */
  struct NoEdgeLegalizer {

    static constexpr bool ENABLED = false;

    bool operator()(
      const WingedEdgeMesh< ParameterVertex >&,
      uint32_t, uint32_t, uint32_t, uint32_t ) const {

      return false;
    }
  };

  /**
   * An interior edge p - q with the apexes of its two triangles. Which apex
   * is `left` carries no orientation: refinement does not keep the mesh's
   * winding consistent (appendMeshToGeometry re-winds every triangle from
   * its uv orientation at emit), so nothing here may depend on it.
   */
  struct InteriorQuad {

    uint32_t p;
    uint32_t q;
    uint32_t left;
    uint32_t right;
    uint32_t leftTriangle;
    uint32_t rightTriangle;
  };

  inline std::optional< InteriorQuad > interiorQuad(
    const WingedEdgeMesh< ParameterVertex >& mesh,
    uint32_t p,
    uint32_t q ) {

    const std::optional< uint32_t > found = mesh.getEdge( p, q );

    if ( !found ) {
      return std::nullopt;
    }

    const Edge& edge = mesh.edges[ *found ];

    if ( edge.border() ) {
      return std::nullopt;
    }

    const uint32_t left  = mesh.triangles[ edge.triangles[ 0 ] ].otherVertex( edge );
    const uint32_t right = mesh.triangles[ edge.triangles[ 1 ] ].otherVertex( edge );

    if ( left == right ) {
      return std::nullopt;
    }

    return InteriorQuad { p, q, left, right, edge.triangles[ 0 ], edge.triangles[ 1 ] };
  }

  /**
   * Whether `quad` can trade its diagonal p - q for left - right and leave
   * two triangles that are valid in uv and an edge that is not already in
   * the mesh.
   *
   * Valid means the quad is strictly convex AND neither new triangle is a
   * sliver in uv. The sliver test is not optional. Two cases measured with
   * a bare sign test in its place:
   *
   *   - The vertices a split chain leaves along one seed edge are collinear
   *     to rounding, and the sign test across them reads noise:
   *     `Jetenginestep.stp`'s B-spline faces folded in uv - a triangle wound
   *     against its neighbours, three spurious open edges each, 74 in all.
   *   - Trim vertices sit within ~1e-8 of a uv border line, so a flip can
   *     lay a diagonal along the border past one of them: the triangle onto
   *     it has a sine of ~1e-7, and splitting that diagonal puts a vertex on
   *     top of the trim vertex in 3D. `nist_ctc_02_asme1_ap242-e2.stp`
   *     ADVANCED_FACEs #2996, #3021 and #3047 came out with 2-4 zero-area
   *     triangles each, from none, with an area floor relative to the
   *     quad's longest side (1e-9) - it is not scale-free per triangle, and
   *     these passed it.
   */
  inline bool canFlip(
    const WingedEdgeMesh< ParameterVertex >& mesh,
    const InteriorQuad& quad ) {

    if ( const std::optional< uint32_t > existing =
           mesh.getEdge( quad.left, quad.right ) ) {

      const Edge& edge = mesh.edges[ *existing ];

      // A dead record (both slots empty) is reused by makeEdge; a live one
      // would make the new edge non-manifold.
      if ( edge.triangles[ 0 ] != EMPTY_INDEX ||
           edge.triangles[ 1 ] != EMPTY_INDEX ) {
        return false;
      }
    }

    const glm::dvec2& p = mesh.vertices[ quad.p ].uv;
    const glm::dvec2& q = mesh.vertices[ quad.q ].uv;
    const glm::dvec2& a = mesh.vertices[ quad.left ].uv;
    const glm::dvec2& b = mesh.vertices[ quad.right ].uv;

    const auto orient = [](
      const glm::dvec2& x, const glm::dvec2& y, const glm::dvec2& z ) {

      return ( ( y.x - x.x ) * ( z.y - x.y ) ) - ( ( y.y - x.y ) * ( z.x - x.x ) );
    };

    // Twice the area over the longest side squared - of the order of the
    // sine of the triangle's smallest angle - so it reads the same at any
    // chart scale. Charts can be very thin (a strip 2e-4 wide by 0.4 long
    // on `Jetenginestep.stp`), and the floor sits well under what such a
    // chart's own triangles read.
    constexpr double MINIMUM_SINE = 1e-6;

    const auto clearsFloor = [ & ]( const glm::dvec2& x, const glm::dvec2& y, const glm::dvec2& z ) {

      const double longest =
        std::max( { glm::dot( y - x, y - x ), glm::dot( z - y, z - y ), glm::dot( x - z, x - z ) } );

      return std::abs( orient( x, y, z ) ) > MINIMUM_SINE * longest;
    };

    return orient( p, q, a ) * orient( p, q, b ) < 0.0 &&
           orient( a, b, p ) * orient( a, b, q ) < 0.0 &&
           clearsFloor( a, b, p ) &&
           clearsFloor( a, b, q );
  }

  /**
   * Replace `quad`'s diagonal p - q with left - right.
   */
  inline void flip( WingedEdgeMesh< ParameterVertex >& mesh, const InteriorQuad& quad ) {

    uint32_t higher = quad.leftTriangle;
    uint32_t lower  = quad.rightTriangle;

    // deleteTriangle moves the last triangle into the freed slot, so the
    // higher index goes first or the lower one could be the one moved.
    if ( higher < lower ) {
      std::swap( higher, lower );
    }

    mesh.deleteTriangle( higher );
    mesh.deleteTriangle( lower );

    mesh.makeTriangle( quad.left, quad.p, quad.right );
    mesh.makeTriangle( quad.left, quad.right, quad.q );
  }

  /**
   * Given a parameterized surface (UV)->(XYZ),
   * this will take a starting mesh with parameterized vertices and tesselate the internal triangles
   */
  template<
    typename SurfacePointFunction,
    typename DeflectionCertificate = NoDeflectionCertificate,
    typename EdgeLegalizer = NoEdgeLegalizer >
  inline void tesselate(
    WingedEdgeMesh< ParameterVertex >& mesh,
    SurfacePointFunction surface,
    int32_t maximumTriangles,
    double minimumDeflection,
    const DeflectionCertificate& certificate = DeflectionCertificate(),
    const EdgeLegalizer& legalizer = EdgeLegalizer() ) {

    // AFTP: back the subdivision candidate heap with the thread scratch arena
    // too (this runs inside the per-face ScratchArenaScope of the ParameterVertex
    // tessellators). Byte-identical: heap order is set by the comparator, not the
    // allocator. Explicit std::less matches the default priority_queue ordering.
    std::priority_queue<
      CandidateEdge< ParameterVertex >,
      std::pmr::vector< CandidateEdge< ParameterVertex > >,
      std::less< CandidateEdge< ParameterVertex > > >
      candidates{
        std::less< CandidateEdge< ParameterVertex > >(),
        std::pmr::vector< CandidateEdge< ParameterVertex > >(
          conway::ThreadScratchResource() ) };

    // SURFACE POSITION OF EVERY VERTEX, INDEXED LIKE `mesh.vertices`.
    //
    // A seed vertex's `point` is where the TRIM said the boundary is; its
    // `uv` is what the inverse solve returned for that point, and the two
    // disagree by the solve's residual. `surfaceAt` is the second of those
    // two readings, and the deflection test below is written against it -
    // see THE DEFLECTION IS MEASURED AGAINST THE SURFACE'S OWN CHORD there.
    //
    // A vertex made by a split needs no evaluation: its `point` was STORED
    // from `surface( ... )` in addCandidate, so it is its own surface
    // position bitwise, and the push_back beside `makeVertex` below keeps
    // this vector index-aligned with `mesh.vertices` for free.
    std::pmr::vector< glm::dvec3 > surfaceAt(
      conway::ThreadScratchResource() );

    surfaceAt.reserve( mesh.vertices.size() );

    {
      conway::AllocTagScope surfaceTag( conway::AllocSite::SurfaceEval );

      for ( const ParameterVertex& vertex : mesh.vertices ) {
        surfaceAt.push_back( surface( vertex.point, vertex.uv ) );
      }
    }

    /**
     * Queue `edgeIndex` for subdivision, unless its priority key is at or
     * above `keyCeiling`.
     *
     * The ceiling is how the caller says "this edge is a product of a split,
     * ALONG the edge that was split, so it has to be finer than what was
     * split" - see the OFF-DIAGONAL note at the two calls that pass one,
     * which is also where the reason an edge that turns AWAY may not be
     * bounded this way is written out. Left at infinity, which is what the
     * seeding sweep, the two true halves of a split and an off-diagonal that
     * turns away all want, nothing is refused that was not refused before.
     */
    auto addCandidate = [&](
      uint32_t edgeIndex,
      double   keyCeiling = std::numeric_limits< double >::infinity() ) {

      if ( edgeIndex == EMPTY_INDEX  ) {
        return;
      }

      const Edge& edge = mesh.edges[ edgeIndex ];

      if ( edge.border() ) {
        return;
      }

      const ParameterVertex& v0   = mesh.vertices[ edge.vertices[ 0 ] ];
      const ParameterVertex& v1   = mesh.vertices[ edge.vertices[ 1 ] ];

      const glm::dvec3& surface0 = surfaceAt[ edge.vertices[ 0 ] ];
      const glm::dvec3& surface1 = surfaceAt[ edge.vertices[ 1 ] ];

      glm::dvec3 averagePoint = ( v0.point + v1.point ) * 0.5;
      glm::dvec2 newUV        = ( v0.uv + v1.uv ) * 0.5;
      conway::AllocTagScope surfaceTag( conway::AllocSite::SurfaceEval );
      glm::dvec3 newPoint     = surface( averagePoint, newUV );

      // THE DEFLECTION IS MEASURED AGAINST THE SURFACE'S OWN CHORD, NOT THE
      // MESH'S.
      //
      // `newPoint - averagePoint` - what this read before - is the sum of two
      // unlike things: how far the surface bows away from the chord, which
      // subdividing removes, and the seed vertices' own uv-versus-position
      // residual, which it CANNOT. Halving an edge that ends on a seed vertex
      // carrying residual `e` leaves the new half reading `e / 2` however
      // short it gets, so once `e` is over the target the edge is re-queued
      // for ever and the face spends its whole budget converging onto a
      // point. Measured on `Right_Hand.step`: 4,652 subdivisions accepted at a
      // chord of 1-10um still reading 3.3um of "deflection" against a 1.58um
      // target, and 1,903 of solid #19702's triangles coming out with all
      // three corners in one 1um bucket.
      //
      // Subtracting the chord BETWEEN THE SURFACE POINTS instead leaves only
      // the bow: it is zero at both ends by construction and falls as the
      // square of the span, so the test converges and the loop terminates on
      // its own. The residual is not lost, it is declined - no subdivision
      // can reduce it, and the place to fix it is the inverse solve.
      const glm::dvec3 midDeviation = newPoint - ( ( surface0 + surface1 ) * 0.5 );

      // One sample cannot see a chord that spans an inflection: the surface
      // crosses it at the midpoint and bows to either side, so the midpoint
      // reads zero however far off the chord is. Sample the quarter points
      // too and keep the worst.
      const auto deviationAt = [ & ]( double at ) {

        const double from = 1.0 - at;

        return surface( ( v0.point * from ) + ( v1.point * at ),
                        ( v0.uv * from ) + ( v1.uv * at ) ) -
               ( ( surface0 * from ) + ( surface1 * at ) );
      };

      const glm::dvec3 firstQuarter  = deviationAt( 0.25 );
      const glm::dvec3 thirdQuarter  = deviationAt( 0.75 );

      // A LOWER bound on the deviation over the edge, and that is the whole
      // reason it is read first. Three samples cannot show that a chord is
      // WITHIN tolerance - see the WHY A BOUND AND NOT SAMPLES note in
      // deflection_certificate.h - but any one of them being OVER tolerance
      // proves the chord is out of tolerance somewhere, which is all the
      // decision to subdivide needs. So this stands as its own proof on the
      // refine side, and the certificate below is consulted only on the
      // accept side, where sampling has nothing to say.
      //
      // That ordering is also what makes the certificate affordable: the
      // expensive answer is only computed for the edges a cheap one cannot
      // settle. Measured per-path counts are in the cost probe.
      double deflection =
        std::max(
          glm::dot( midDeviation, midDeviation ),
          std::max( glm::dot( firstQuarter, firstQuarter ),
                    glm::dot( thirdQuarter, thirdQuarter ) ) );

      if ( minimumDeflection > deflection ) {

        if constexpr ( DeflectionCertificate::CERTIFIES ) {

          double certified = 0.0;

          switch ( certificate.bound(
                     v0.uv, v1.uv, surface0, surface1, certified ) ) {

            case CertificateOutcome::Certified: {

              const double certifiedSquared = certified * certified;

              if ( minimumDeflection > certifiedSquared ) {
                return;
              }

              // Over tolerance somewhere between the samples. Refine, keyed
              // on what the bound says rather than on what the samples
              // missed, so the heap orders these against each other by the
              // size of the miss.
              deflection = certifiedSquared;
              break;
            }

            case CertificateOutcome::Inconclusive:

              // NOT "small" - UNKNOWN. Subdivide, which is what makes the
              // unknown cases shrink: a chord that wrapped the chart or
              // crossed too many knot spans stops doing either once it is
              // short enough, so this terminates rather than looping.
              //
              // Keyed at the tolerance itself, the lowest key that gets
              // past the test above: an edge nobody can bound has no
              // measured size to order by, and it must not outrank an edge
              // whose miss IS measured.
              deflection = minimumDeflection;
              break;

            case CertificateOutcome::Unsupported:

              // No certificate exists for this surface at all. The sampled
              // reading is the whole test, exactly as before, and this edge
              // is outside the guarantee - see WHAT IS NOT COVERED.
              return;
          }

        } else {
          return;
        }
      }

      double key = deflection * glm::distance( v0.point, v1.point );

      if ( key >= keyCeiling ) {
        return;
      }

      candidates.push( CandidateEdge< ParameterVertex > { 
        key,
        edgeIndex,
        ParameterVertex { newPoint, newUV } 
        } );
    };

    // EDGE FLIPS, AND WHY BISECTION NEEDS THEM (conway#899, conway#900).
    //
    // Bisection never changes the shape of a triangle it inherits: halving an
    // edge splits its two triangles into four that keep the same angles at
    // the old corners. So a seed sliver - a fin of the seed triangulation
    // spanning a curved patch on a long thin diagonal - survives refinement
    // as a fan of slivers along the same diagonal, each tilted off the
    // surface the way the fin was, and a tilted triangle has MORE area than
    // the patch it stands in for. On `Right_Hand.step` that is conway#900:
    // ADVANCED_FACE #18856 came out at 12,605.9mm2 against OpenCascade's
    // 12,515.2 with 8,059 triangles, and most of the tilt sat in triangles
    // with no boundary vertex at all - the fins had been carried into the
    // interior. conway#899's two faces on
    // `TestSetup_UltrasoundTransducerScattering.step` are the same thing,
    // one from the earcut seed (ADVANCED_FACE #750) and one from the ribbon
    // loft (#751).
    //
    // So where the caller supplies a legalizer, the mesh is allowed to trade
    // a diagonal for the quad's other one: once over every seed edge before
    // refinement starts, and around each new vertex after each split (a
    // Lawson pass, as in a Delaunay insertion). The CRITERION is the
    // legalizer's - see BsplineTiltLegalizer in mesh_utils.h for why it is
    // the triangles' tilt off the surface and not the Delaunay circle - and
    // whether a flip is POSSIBLE is decided here, by canFlip, in uv.
    //
    // The pass runs before the seeding sweep below so that the flipped
    // diagonals are the ones queued.
    //
    // Measured on the 109-model kernel comparison against OpenCascade
    // (T0-T2), with the tilt legalizer: triangles 7,643,948 -> 5,989,945
    // (-21.6%), geometry time 27.8s -> 25.0s (medians of three interleaved
    // runs), mean |1 - area ratio| 0.00060 -> 0.00043. Without this seed
    // pass - flips after splits only - `Jetenginestep.stp` keeps 134
    // zero-area triangles that it removes.
    if constexpr ( EdgeLegalizer::ENABLED ) {

      std::vector< std::pair< uint32_t, uint32_t > > pending;

      pending.reserve( mesh.edges.size() );

      for ( const Edge& edge : mesh.edges ) {

        if ( !edge.border() ) {
          pending.emplace_back( edge.vertices[ 0 ], edge.vertices[ 1 ] );
        }
      }

      // Every accepted flip lowers the pair's worst tilt by the legalizer's
      // margin, so this terminates on its own; the cap is a backstop
      // against a legalizer that does not guarantee that.
      size_t flipsLeft = 8 * mesh.edges.size() + 16;

      while ( !pending.empty() && flipsLeft > 0 ) {

        const auto [ p, q ] = pending.back();

        pending.pop_back();

        const std::optional< InteriorQuad > quad = interiorQuad( mesh, p, q );

        if ( !quad ||
             !canFlip( mesh, *quad ) ||
             !legalizer( mesh, quad->p, quad->q, quad->left, quad->right ) ) {
          continue;
        }

        flip( mesh, *quad );
        --flipsLeft;

        pending.emplace_back( quad->p, quad->left );
        pending.emplace_back( quad->left, quad->q );
        pending.emplace_back( quad->p, quad->right );
        pending.emplace_back( quad->right, quad->q );
      }
    }

    // Vertices below this index are the seed's: the trim loop and whatever
    // the seed triangulation added. See the spoke ceiling after the split.
    const size_t seedVertexCount = mesh.vertices.size();

    for (
      uint32_t edgeIndex = 0, end = static_cast< uint32_t >( mesh.edges.size() );
      edgeIndex < end;
      ++edgeIndex ) {

      addCandidate( edgeIndex );
    }

    maximumTriangles -= mesh.triangles.size();

    while ( !candidates.empty() && maximumTriangles > 0 ) {

      const CandidateEdge< ParameterVertex >& candidate = candidates.top();

      // copy edge because it mutates later
      // as may the references as the vector re-allocates.
      Edge                     edge         = mesh.edges[ candidate.edge ];

      // A queued candidate can go stale. addCandidate() rejects border edges
      // at queue time, but every subdivision below deletes two triangles and
      // deleteTriangle() clears both slots of each of their edges, so an edge
      // that was interior when queued can be a border - or, as here, fully
      // detached with EMPTY_INDEX in both slots - by the time it is popped.
      // Without this the next two lines index triangles[ 0xFFFFFFFF ] and the
      // wasm heap traps: "memory access out of bounds" on eight spherical
      // faces of Orbiter_v1.1_Gear_7.5.step, deterministically
      // (conway-geom#172). Skipping is not a loss of refinement - a border
      // edge is never subdividable in this scheme, and the triangles that
      // replaced this one were re-queued by the addCandidate() calls at the
      // end of the loop.
      if ( edge.border() ) {

        candidates.pop();
        continue;
      }

      const ConnectedTriangle& t0           = mesh.triangles[ edge.triangles[ 0 ] ];
      const ConnectedTriangle& t1           = mesh.triangles[ edge.triangles[ 1 ] ];
      uint32_t                 otherVertex0 = t0.otherVertex( edge );
      uint32_t                 otherVertex1 = t1.otherVertex( edge );
      // Read before the pop below invalidates `candidate`; the field is the
      // heap key (deflection * chord), not the deflection alone.
      const double             parentKey    = candidate.deflection;
      uint32_t                 newVertex    = mesh.makeVertex( candidate.vertex );

      // Index-aligned with `mesh.vertices`, and exact: `candidate.vertex.point`
      // is the value `surface()` returned for this uv in addCandidate.
      surfaceAt.push_back( candidate.vertex.point );

      candidates.pop();

      auto [ t0Index, t1Index ] = edge.triangles;

      if ( t0Index > t1Index ) {
        std::swap( t0Index, t1Index );
      }

      mesh.deleteTriangle( t1Index );
      mesh.deleteTriangle( t0Index );

      mesh.makeTriangle( otherVertex0, edge.vertices[ 0 ], newVertex );
      mesh.makeTriangle( newVertex, edge.vertices[ 1 ], otherVertex0 );
      mesh.makeTriangle( newVertex, edge.vertices[ 0 ], otherVertex1 );
      mesh.makeTriangle( otherVertex1, edge.vertices[ 1 ], newVertex );

      // Lawson pass around the new vertex: each edge opposite it may be
      // traded for a spoke from it.
      std::vector< uint32_t > spokesTo;

      if constexpr ( EdgeLegalizer::ENABLED ) {

        std::vector< std::pair< uint32_t, uint32_t > > pending = {
          { otherVertex0, edge.vertices[ 0 ] },
          { edge.vertices[ 1 ], otherVertex0 },
          { edge.vertices[ 0 ], otherVertex1 },
          { otherVertex1, edge.vertices[ 1 ] } };

        constexpr int MAXIMUM_FLIPS_PER_SPLIT = 256;

        int flipsLeft = MAXIMUM_FLIPS_PER_SPLIT;

        while ( !pending.empty() && flipsLeft > 0 ) {

          const auto [ p, q ] = pending.back();

          pending.pop_back();

          std::optional< InteriorQuad > quad = interiorQuad( mesh, p, q );

          if ( quad && quad->right == newVertex ) {
            std::swap( quad->left, quad->right );
            std::swap( quad->leftTriangle, quad->rightTriangle );
          }

          // Only an edge OPPOSITE newVertex: the pass is local to the split.
          if ( !quad ||
               quad->left != newVertex ||
               !canFlip( mesh, *quad ) ||
               !legalizer( mesh, quad->p, quad->q, quad->left, quad->right ) ) {
            continue;
          }

          flip( mesh, *quad );
          --flipsLeft;

          spokesTo.push_back( quad->right );

          pending.emplace_back( quad->p, quad->right );
          pending.emplace_back( quad->right, quad->q );
        }
      }

      // THE TWO OFF-DIAGONALS ARE NEW EDGES, NOT HALVES OF THE ONE JUST SPLIT,
      // SO NOTHING MAKES THEM FINER - AND WHERE THEY RUN ALONG IT THEY CYCLE.
      //
      // ( edge.vertices[ 0 ], newVertex ) and ( edge.vertices[ 1 ], newVertex )
      // below are the bisection's own halves: their uv span is half their
      // parent's, so repeated subdivision drives their deflection to zero and
      // the loop's termination argument covers them. These two are not. They
      // span the quad from an apex to the new point, they did not exist before
      // this split, and on an obtuse quad they come out as long as the edge
      // that was split and reading the same deflection. Refining one then
      // re-creates an off-diagonal congruent to the original, and the face
      // subdivides for ever at a constant priority key.
      //
      // Measured on `Right_Hand.step` at 928f562, with the mesh dumped between
      // `tesselate` and `appendMeshToGeometry`:
      //
      //   ADVANCED_FACE #18856 - 302 seed triangles against a 9,664 budget;
      //     `tesselate` returns 9,664 triangles - the budget EXHAUSTED, with
      //     9,598 candidates still queued - of which 9,017 are EXACTLY
      //     zero-area, and its 4,984 vertices carry only 474 distinct
      //     positions. From subdivision 170 on it is a period-2 orbit: the
      //     alternating bisection between trim vertices 67 and 175 is the
      //     contraction x -> x / 4 + ( uv67 / 2 + uv175 / 4 ), so it converges
      //     onto that uv segment's two trisection points and then reproduces
      //     them bit-for-bit, and each of the remaining 4,510 subdivisions
      //     re-inserts one of exactly two points. The 637 triangles that
      //     survive `Geometry::Reify` are the seed, which is why the face
      //     shipped as a fan of 25-82mm chords across a 103mm part
      //     (bldrs-ai/conway-geom#210).
      //   ADVANCED_FACE #19333 - the same with a period-3 orbit anchored on
      //     trim vertices 310 and 53: 12,096 triangles (again the whole
      //     budget) of which 3,526 are exactly zero-area, 6,239 vertices over
      //     948 distinct positions, 5,290 of them inside a coincident cluster.
      //     One of those two vertices carried 3,563 triangles
      //     (bldrs-ai/conway-geom#208).
      //
      // Both issues read the runaway as the `deflection` term conflating the
      // chord's own error with a trim vertex's uv-versus-position residual.
      // It does not: #18856's residuals are at most 1.6e-5 against a 1.55e-4
      // target, a tenth of it, and the deflections the loop refuses to let go
      // of are real - the orbit's two edges genuinely sag 4.5mm over 67mm.
      // What is wrong is that subdividing them buys nothing.
      //
      // THE BOUND IS THE PARENT'S OWN KEY, AND IT IS ONLY APPLIED WHERE THAT
      // COMPARISON MEANS SOMETHING.
      //
      // A chain of off-diagonals bounded this way is strictly decreasing and
      // cannot close, which is what kills the orbits above. But the key is
      // deflection times chord, and deflection is a DIRECTIONAL property of
      // the surface, so two edges' keys are only comparable when the edges
      // run the same way. Where the off-diagonal turns away from the edge
      // that made it, it is measuring a curvature the parent never saw, and
      // the parent's key is not a bound on it but an unrelated number:
      // on `z = 0.1u^2 + v^2`, two triangles sharing ( -1, 0 ) - ( 1, 0 ) with
      // apices ( 0, +-1 ) split their shared edge at key 0.02, and each
      // apex-to-midpoint off-diagonal - a genuine halving of the quad, across
      // the direction curved ten times harder - reads key 0.088. Bounded by
      // the parent, both are discarded and never reconsidered, and since the
      // two true halves are already under target the queue empties four
      // triangles in, with interior edges TWELVE TIMES over the tolerance on
      // a surface that is regular everywhere. That is the review finding on
      // bldrs-ai/conway-geom#211, kept as `codexAnisotropicCase` in
      // test/refinement_progress_test.cpp.
      //
      // So the ceiling is NOT passed for an off-diagonal that has turned
      // `OFF_DIAGONAL_COMPARABLE_SINE` away from the edge that was split,
      // measured in uv; that one is queued at whatever key it reads, like the
      // seeding sweep's edges and like both halves below. Everything else
      // keeps the bound, and the runaway is inside "everything else" by
      // construction: an orbit re-creates a CONGRUENT edge, and congruent
      // means parallel, so the chain it needs is still strictly decreasing
      // and still cannot close. How far "turned away" reaches is a separate
      // question from what the rule is, and is answered where the constant is
      // defined, with the measurements that answered it.
      const glm::dvec2 splitSpan =
        mesh.vertices[ edge.vertices[ 1 ] ].uv -
        mesh.vertices[ edge.vertices[ 0 ] ].uv;

      const double splitSpanLength = glm::length( splitSpan );

      // A zero-length reading - an apex sitting exactly on the new point, as
      // the collinear spine's does - satisfies this and lifts the ceiling,
      // which costs nothing: that off-diagonal has zero deflection, so
      // addCandidate drops it against `minimumDeflection` before the ceiling
      // is ever consulted.
      const auto ceilingFor = [ & ]( uint32_t apex ) {

        const glm::dvec2 alongOffDiagonal =
          mesh.vertices[ apex ].uv - mesh.vertices[ newVertex ].uv;

        const double sine =
          std::abs( ( splitSpan.x * alongOffDiagonal.y ) -
                    ( splitSpan.y * alongOffDiagonal.x ) );

        return sine >= ( OFF_DIAGONAL_COMPARABLE_SINE * splitSpanLength *
                         glm::length( alongOffDiagonal ) )
                 ? std::numeric_limits< double >::infinity()
                 : parentKey;
      };

      addCandidate(
        mesh.getEdge( otherVertex0, newVertex ).value_or( EMPTY_INDEX ),
        ceilingFor( otherVertex0 ) );
      addCandidate(
        mesh.getEdge( otherVertex1, newVertex ).value_or( EMPTY_INDEX ),
        ceilingFor( otherVertex1 ) );
      addCandidate( mesh.getEdge( edge.vertices[ 0 ], newVertex ).value_or( EMPTY_INDEX ) );
      addCandidate( mesh.getEdge( edge.vertices[ 1 ], newVertex ).value_or( EMPTY_INDEX ) );

      // A spoke the Lawson pass made is a new edge like the off-diagonals
      // above, and a spoke INTO A SEED VERTEX can orbit the same way they
      // do: splitting it adds a vertex whose own Lawson pass makes another
      // spoke into the same seed vertex, and so on, converging on the trim
      // instead of covering the face. Measured on `Jetenginestep.stp` with
      // the spokes queued unbounded: 1,006 zero-area triangles and 70
      // spurious open edges, 52 faces worse on one or the other than without
      // flips at all, and 49 faces further from OpenCascade by 2,381mm2 in
      // all. Bounded by the parent's key, exactly as ceilingFor bounds an
      // off-diagonal, all of that is gone. A spoke into a vertex refinement
      // made is queued unbounded - those cannot pile up against a border,
      // and bounding them too stops the ultrasound face #750 with edges still
      // over tolerance: 2,187.6mm2 on 1,938 triangles, against 2,189.8 here
      // and OpenCascade's 2,191.7.
      for ( uint32_t spokeTo : spokesTo ) {

        addCandidate(
          mesh.getEdge( spokeTo, newVertex ).value_or( EMPTY_INDEX ),
          spokeTo < seedVertexCount
            ? ceilingFor( spokeTo )
            : std::numeric_limits< double >::infinity() );
      }

      maximumTriangles -= 2;
    }
  }

  /**
   * THE BORDER EDGES `tesselate` ABOVE CANNOT TOUCH, REFINED IN PAIRS.
   *
   * `addCandidate` skips every `edge.border()`, and it has to: a border edge
   * carries one triangle, so the four-triangle replacement above has nothing
   * to build from, and a trim boundary is SHARED with the face on the other
   * side of it, which this face may not move without opening a crack.
   *
   * A periodic chart's seam is neither of those things.
   * `triangulatePeriodicUChart` cuts the chart open AFTER triangulating it,
   * by duplicating the vertices two triangles disagree about, so one interior
   * edge of the chart becomes two mesh edges with one triangle each: border
   * by the winged-edge reading, interior by the face's own geometry, and
   * shared with nobody. Left to itself it keeps the triangulation's
   * coarseness while everything beside it refines, and the single triangle on
   * each side is subdivided away from it until what is left of it is a sliver
   * lying on it - measured on `ADVANCED_FACE #19218` of Right_Hand.step as
   * 6760 of that face's 8320 triangles coming out degenerate, against 4 of
   * 1848 once the cut is refined first.
   *
   * So the two sides are split in LOCKSTEP: the same parameter on both, and
   * two new vertices carrying a BITWISE-identical position, which is what
   * keeps `Geometry::Reify`'s weld closing the seam by identity exactly as it
   * closes the duplicated corners the chart handed over. Splitting one side
   * alone would leave a T-junction against the other, which is the failure
   * this is here to avoid rather than to cause.
   *
   * THE SPLIT POINT IS EVALUATED ON THE SURFACE, unlike the layout split in
   * `triangulatePeriodicUChart`, which is placed on the segment it splits
   * because that segment is a shared trim boundary. The seam is interior:
   * there is no neighbour holding the other half of it, so there is nothing
   * to crack against, and following the surface is the whole point of
   * refining.
   *
   * Runs BEFORE `tesselate`, so the interior refinement afterwards sees the
   * seam at its final density and refines against it; both are handed the
   * same deflection target, or the seam would be refined to a different
   * fineness than its own neighbourhood.
   *
   * @param seams             Periodic copies of one chart edge, as
   *                          { a, b, a', b' } with a' the copy of a. Anything
   *                          that is no longer a pair of distinct
   *                          single-triangle border edges is skipped, so a
   *                          stale entry costs nothing.
   * @param maximumTriangles  The same budget `tesselate` takes, counted the
   *                          same way: the mesh's current size is subtracted
   *                          and each split spends two.
   */
  template< typename SurfacePointFunction >
  inline void refineSeamPairs(
    WingedEdgeMesh< ParameterVertex >& mesh,
    SurfacePointFunction surface,
    const std::vector< std::array< uint32_t, 4 > >& seams,
    int32_t maximumTriangles,
    double minimumDeflection ) {

    if ( seams.empty() ) {
      return;
    }

    maximumTriangles -= static_cast< int32_t >( mesh.triangles.size() );

    // The corners of `triangle` rotated so that ( result[ 0 ], result[ 1 ] )
    // is the edge ( a, b ) IN THE TRIANGLE'S OWN ORDER, which is what lets
    // the two halves below be emitted with the winding they replace.
    const auto orientedCorners =
      [ & ]( uint32_t triangle, uint32_t a, uint32_t b ) {

        const ConnectedTriangle& face = mesh.triangles[ triangle ];

        for ( uint32_t at = 0; at < 3; ++at ) {

          const uint32_t first  = face.vertices[ at ];
          const uint32_t second = face.vertices[ ( at + 1 ) % 3 ];

          if ( ( first == a && second == b ) ||
               ( first == b && second == a ) ) {

            return std::array< uint32_t, 3 >{
              first, second, face.vertices[ ( at + 2 ) % 3 ] };
          }
        }

        return std::array< uint32_t, 3 >{
          EMPTY_INDEX, EMPTY_INDEX, EMPTY_INDEX };
      };

    // Breadth-first bisection rather than `tesselate`'s deflection-ordered
    // heap: the seam is a path, every edge of it is measured against the same
    // floor, and there is no competition for the budget to arbitrate.
    std::vector< std::array< uint32_t, 4 > > pending( seams );

    for ( size_t head = 0;
          head < pending.size() && maximumTriangles > 0;
          ++head ) {

      const std::array< uint32_t, 4 > seam = pending[ head ];

      const std::optional< uint32_t > edge0 = mesh.getEdge( seam[ 0 ], seam[ 1 ] );
      const std::optional< uint32_t > edge1 = mesh.getEdge( seam[ 2 ], seam[ 3 ] );

      if ( !edge0.has_value() || !edge1.has_value() ||
           edge0.value() == edge1.value() ) {
        continue;
      }

      const uint32_t triangle0 = mesh.edges[ edge0.value() ].triangles[ 0 ];
      const uint32_t triangle1 = mesh.edges[ edge1.value() ].triangles[ 0 ];

      // A side that is not a live single-triangle border is not a side this
      // can split: deleteTriangle() leaves fully detached edges behind
      // (EMPTY_INDEX in both slots), and makeEdge() lets a non-manifold edge
      // carry two triangles.
      if ( !mesh.edges[ edge0.value() ].border() ||
           !mesh.edges[ edge1.value() ].border() ||
           triangle0 == EMPTY_INDEX || triangle1 == EMPTY_INDEX ||
           triangle0 == triangle1 ) {
        continue;
      }

      const ParameterVertex& from = mesh.vertices[ seam[ 0 ] ];
      const ParameterVertex& to   = mesh.vertices[ seam[ 1 ] ];

      const glm::dvec3 averagePoint = ( from.point + to.point ) * 0.5;
      const glm::dvec2 newUV        = ( from.uv + to.uv ) * 0.5;

      glm::dvec3 newPoint;

      {
        conway::AllocTagScope surfaceTag( conway::AllocSite::SurfaceEval );

        newPoint = surface( averagePoint, newUV );
      }

      const glm::dvec3 deltaNewPoint = newPoint - averagePoint;

      const double deflection = glm::dot( deltaNewPoint, deltaNewPoint );

      // The same reading, against the same floor, as addCandidate above.
      if ( minimumDeflection > deflection ) {
        continue;
      }

      // THERE WAS A NON-CONVERGENCE BOUND HERE, AND ITS CAUSE IS GONE.
      // Bisection drives the deflection to zero only when both ends lie on the
      // surface the callback describes; when one does not, the reading bottoms
      // out at that disagreement and every further split halves an edge
      // without ever satisfying the floor above. The end that did not was
      // `triangulatePeriodicUChart`'s own layout split point, which sat on the
      // shared trim segment rather than on the surface - and one cut of the
      // six-sample band in test/periodic_u_chart_test.cpp spent all 434 of its
      // splits and left 678 zero-length edges piled on one point.
      //
      // Layout split points no longer reach the mesh at all, so a cut's two
      // ends are boundary samples or their bitwise seam duplicates, and those
      // are on the surface to the inverse solve's own convergence target -
      // orders below the deflection floor this loop already stops at. Measured
      // after that change: the bound fires ZERO times across this file's
      // cases, and removing it leaves all 88 of its assertions passing with
      // the same cut refining and stopping. A guard whose cause has been
      // removed is a guard nothing can read, so it is gone rather than kept as
      // a second opinion on a condition that cannot arise.

      // The other side's own midpoint in uv - the same point on the surface,
      // a whole number of periods away, which is the disagreement the cut
      // exists to carry.
      const glm::dvec2 partnerUV =
        ( mesh.vertices[ seam[ 2 ] ].uv + mesh.vertices[ seam[ 3 ] ].uv ) * 0.5;

      const std::array< uint32_t, 3 > corners0 =
        orientedCorners( triangle0, seam[ 0 ], seam[ 1 ] );
      const std::array< uint32_t, 3 > corners1 =
        orientedCorners( triangle1, seam[ 2 ], seam[ 3 ] );

      if ( corners0[ 0 ] == EMPTY_INDEX || corners1[ 0 ] == EMPTY_INDEX ) {
        continue;
      }

      // Read both triangles' corners above, before either is deleted:
      // deleteTriangle() moves the back triangle into the freed slot, so the
      // second index and every reference into `triangles` goes stale the
      // moment the first one goes. Deleting the HIGHER index first is what
      // keeps the lower one addressable, exactly as tesselate() does it.
      mesh.deleteTriangle( std::max( triangle0, triangle1 ) );
      mesh.deleteTriangle( std::min( triangle0, triangle1 ) );

      const uint32_t split0 = mesh.makeVertex( { newPoint, newUV } );

      // BITWISE the same position at the other sheet's uv - the identity weld
      // the chart's own duplicates rely on, carried to the points this adds.
      const uint32_t split1 = mesh.makeVertex( { newPoint, partnerUV } );

      mesh.makeTriangle( corners0[ 0 ], split0, corners0[ 2 ] );
      mesh.makeTriangle( split0, corners0[ 1 ], corners0[ 2 ] );
      mesh.makeTriangle( corners1[ 0 ], split1, corners1[ 2 ] );
      mesh.makeTriangle( split1, corners1[ 1 ], corners1[ 2 ] );

      // Both halves, still paired: seam[ 2 ] is the copy of seam[ 0 ] and
      // split1 of split0, so the correspondence carries down the recursion.
      pending.push_back( { seam[ 0 ], split0, seam[ 2 ], split1 } );
      pending.push_back( { split0, seam[ 1 ], split1, seam[ 3 ] } );

      maximumTriangles -= 2;
    }
  }

  /**
   * Given a surface where a mid-point can be re-computed as point on the surface,
   * this will take a starting mesh with parameterized vertices and tesselate the internal triangles
   */
  template< typename SurfacePointFunction >
  inline void tesselate(
    WingedEdgeMesh< glm::dvec3 >& mesh,
    SurfacePointFunction surface,
    int32_t maximumTriangles,
    double minimumDeflection ) {

    std::priority_queue< CandidateEdge< glm::dvec3 > > candidates;

    auto addCandidate = [&]( uint32_t edgeIndex ) {

      if ( edgeIndex == EMPTY_INDEX  ) {
        return;
      }

      const Edge& edge = mesh.edges[ edgeIndex ];

      if ( edge.border() ) {
        return;
      }

      const glm::dvec3& v0   = mesh.vertices[ edge.vertices[ 0 ] ];
      const glm::dvec3& v1   = mesh.vertices[ edge.vertices[ 1 ] ];

      glm::dvec3 averagePoint = ( v0 + v1 ) * 0.5;
      glm::dvec3 newPoint     = surface( averagePoint );

      glm::dvec3 deltaNewPoint = newPoint - averagePoint;

      double deflection = glm::dot( deltaNewPoint, deltaNewPoint );

      if ( minimumDeflection > deflection ) {
        return;
      }

      candidates.push( ( CandidateEdge< glm::dvec3 > { 
        deflection * glm::distance( v0, v1 ),
        edgeIndex,
        newPoint 
      } ) );      
    };

    for (
      uint32_t edgeIndex = 0, end = static_cast< uint32_t >( mesh.edges.size() );
      edgeIndex < end;
      ++edgeIndex ) {

      addCandidate( edgeIndex );
    }

    maximumTriangles -= mesh.triangles.size();

    while ( !candidates.empty() && maximumTriangles > 0 ) {

      const CandidateEdge< glm::dvec3 >&    candidate = candidates.top();
      // copy edge because it mutates later
      // as may the references as the vector re-allocates.
      Edge                     edge         = mesh.edges[ candidate.edge ];

      // A queued candidate can go stale. addCandidate() rejects border edges
      // at queue time, but every subdivision below deletes two triangles and
      // deleteTriangle() clears both slots of each of their edges, so an edge
      // that was interior when queued can be a border - or, as here, fully
      // detached with EMPTY_INDEX in both slots - by the time it is popped.
      // Without this the next two lines index triangles[ 0xFFFFFFFF ] and the
      // wasm heap traps: "memory access out of bounds" on eight spherical
      // faces of Orbiter_v1.1_Gear_7.5.step, deterministically
      // (conway-geom#172). Skipping is not a loss of refinement - a border
      // edge is never subdividable in this scheme, and the triangles that
      // replaced this one were re-queued by the addCandidate() calls at the
      // end of the loop.
      if ( edge.border() ) {

        candidates.pop();
        continue;
      }

      const ConnectedTriangle& t0           = mesh.triangles[ edge.triangles[ 0 ] ];
      const ConnectedTriangle& t1           = mesh.triangles[ edge.triangles[ 1 ] ];
      uint32_t                 otherVertex0 = t0.otherVertex( edge );
      uint32_t                 otherVertex1 = t1.otherVertex( edge );
      uint32_t                 newVertex    = mesh.makeVertex( candidate.vertex );

      candidates.pop();

      auto [ t0Index, t1Index ] = edge.triangles;

      if ( t0Index > t1Index ) {
        std::swap( t0Index, t1Index );
      }

      mesh.deleteTriangle( t1Index );
      mesh.deleteTriangle( t0Index );

      mesh.makeTriangle( otherVertex0, edge.vertices[ 0 ], newVertex );
      mesh.makeTriangle( newVertex, edge.vertices[ 1 ], otherVertex0 );
      mesh.makeTriangle( newVertex, edge.vertices[ 0 ], otherVertex1 );
      mesh.makeTriangle( otherVertex1, edge.vertices[ 1 ], newVertex );

      addCandidate( mesh.getEdge( otherVertex0, newVertex ).value_or( EMPTY_INDEX ) );
      addCandidate( mesh.getEdge( otherVertex1, newVertex ).value_or( EMPTY_INDEX ) );
      addCandidate( mesh.getEdge( edge.vertices[ 0 ], newVertex ).value_or( EMPTY_INDEX ) );
      addCandidate( mesh.getEdge( edge.vertices[ 1 ], newVertex ).value_or( EMPTY_INDEX ) );

      maximumTriangles -= 2;
    }
  }
}
