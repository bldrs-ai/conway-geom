/*
 * Decoupling:
 * https://github.com/nickcastel50/conway-geom/blob/59e9d56f6a19b5953186b78362de649437b46281/Decoupling.md
 * Ref:
 * https://github.com/IFCjs/web-ifc/blob/28681f5c4840b7ecf301e7888f98202f00adf306/src/wasm/geometry/representation/IfcGeometry.h
 * */

// Represents a single piece of IFC Geometry

#pragma once

#include <glm/glm.hpp>
#include <atomic>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>
#include <unordered_map>

#include "structures/aabb_tree.h"
#include "material.h"
#include "Topology.h"

namespace conway {

  class ParseBuffer;
}

namespace conway::geometry {

template <typename T>
constexpr size_t byteSize(const std::vector<T> &data) {
  return data.size() * sizeof(T);
}

/**
 * Does baking `transform` into a triangle's positions reverse its winding?
 *
 * THE MIRRORING INVARIANT, stated once because two places have to agree and a
 * sign error in either is invisible until something renders inside-out:
 *
 *   For a transform M, the winding normal of the transformed triangle is
 *   det(M) * M^-T n, while a surface normal carried alongside transforms by the
 *   normal matrix M^-T alone. When det(M) < 0 the two therefore end up
 *   OPPOSED. The fix is to reverse the winding — swap two corners — which flips
 *   the winding normal back into agreement. The normals themselves are NOT
 *   negated: they are still the outward direction of the same surface, and
 *   negating them as well would put the geometry inside-out instead.
 *
 * Both sites that bake a transform into positions follow that rule:
 * Geometry::ApplyTransform (swapping corners 0 and 2 of every triangle, and
 * reordering the corner normals to match) and the GLB writer's per-component
 * append (emitting each index triple reversed). This is deliberately NOT the
 * same operation as Geometry::ReverseFace, which exists to invert a face's
 * outward direction and therefore DOES negate — see ReverseCornerNormals.
 *
 * @param transform The transform being baked into positions.
 * @return true when the transform reverses winding.
 */
inline bool TransformMirrors( const glm::dmat4& transform ) {

  return glm::determinant( glm::dmat3( transform ) ) < 0.0;
}


struct Geometry {

  std::vector< glm::dvec3 >                vertices;
  std::vector< Triangle >                  triangles;
  std::vector< TriangleEdges >             triangle_edges;
  std::vector< Edge >                      edges;
  std::unordered_map< uint64_t, uint32_t > edge_map;

  /**
   * Per-triangle-corner analytic surface normals, three per triangle in the
   * corner order of `triangles`, in this geometry's own space.
   *
   * INVARIANT: either empty, or exactly `3 * triangles.size()` long. Every
   * mutator that changes the triangle list either maintains that (MakeTriangle
   * appends zeros, DeleteTriangle mirrors the swap-and-pop, ReverseFace mirrors
   * the corner swap) or clears the whole array to fall back — see the
   * per-function notes. A ZERO vector at a corner means "no analytic normal
   * here"; Reify() falls back to the triangle's face normal for that corner, so
   * a partially-populated geometry is legal and degrades locally.
   *
   * Why corners rather than vertices: the weld merges the coincident vertices
   * of two faces that meet at an edge, so a per-vertex array could only hold
   * one of the two faces' normals. Corners survive the weld with their face
   * identity intact, which is what makes the crease split fall out for free
   * (bldrs-ai/conway#667).
   */
  std::vector< glm::vec3 >                 corner_normals;

  std::optional< AABBTree > bvh;
  //new additions 0.0.44
  bool halfSpace = false;

  glm::dvec3 halfSpaceX      = glm::dvec3(1, 0, 0);
  glm::dvec3 halfSpaceY      = glm::dvec3(0, 1, 0);
  glm::dvec3 halfSpaceZ      = glm::dvec3(0, 0, 1);
  glm::dvec3 halfSpaceOrigin = glm::dvec3(0, 0, 0);
  //end new additions 0.0.44

  //std::vector<Geometry> getParts();
 // fuzzybools::AABB getAABB() const;
 // glm::dvec3 GetAABBCenter() const;
  //bool normalized = false;

  uint32_t GetAllocationSize() const;

  bool IsEmpty() const {

    if ( topologyReleased_ ) {

      return releasedTriangleCount_ == 0 || releasedVertexCount_ == 0;
    }

    return triangles.empty() || vertices.empty();
  }

  Geometry() {}

  Geometry( Geometry&& ) = default;
  Geometry( const Geometry& ) = default;

  Geometry& operator=( const Geometry& ) = default;
  Geometry& operator=( Geometry&& ) = default;

  box3 GetAABB() const;

  const glm::dvec3& GetPoint( uint32_t index ) const {

    RequireTopology( "GetPoint" );

    return vertices[ index ];
  }

  void ReverseFace( uint32_t index );
  void ReverseFaces();
  uint32_t GetVertexData();

  void AppendGeometry( const Geometry &geom );
 
  void AppendWithScalingTransform(
    const Geometry& geom,
    const glm::dmat4& trans = glm::dmat4(1),
    double scx = 1,
    double scy = 1,
    double scz = 1,
    const glm::dvec3& origin = glm::dvec3(0, 0, 0) );

  void AppendWithTransform( const Geometry &geom, const glm::dmat4x4& transform );
  uint32_t GetVertexDataSize();
  uint32_t GetIndexData();
  uint32_t GetIndexDataSize();

  /**
   * Shift the vertices so they are centred on their own AABB centre, and
   * return the centre that was subtracted — the term a caller has to put back
   * into the placement (`placement * translate( centre )`) to keep the world
   * position it had.
   *
   * Idempotent: the shift happens once, and every later call returns the same
   * centre the first one subtracted (see the note in the definition for why
   * that, and not the shifted geometry's current centre, is the contract).
   * Zero for an empty geometry.
   *
   * The point of the shift is precision, not placement: on a georeferenced
   * model whose national-grid coordinates are baked into the geometry rather
   * than the placements, the vertices reach ~2.6e6 m, where a float32 ULP is
   * ~0.25 m — visible jitter once the reified f32 buffer is on the GPU. So the
   * shift is only worth anything if the DERIVED state goes with it; the
   * definition lists what is dropped and what survives (bldrs-ai/conway#680).
   *
   * @return The subtracted centre.
   */
  glm::dvec3 Normalize();
  /**
   * The canonical vertex and triangle counts. Still the canonical counts after
   * ReleaseTopology(): they are recorded at the release, so a caller that only
   * asks "is there anything here" (the GLB writer, the compat layer's empty
   * checks) keeps its answer instead of reading a released geometry as empty.
   */
  uint32_t GetVertexCount() const {

    return topologyReleased_ ?
      releasedVertexCount_ : static_cast< uint32_t >( vertices.size() );
  }

  uint32_t GetTriangleCount() const {

    return topologyReleased_ ?
      releasedTriangleCount_ : static_cast< uint32_t >( triangles.size() );
  }

  /**
   * Free the canonical form — `vertices`, `triangles`, the connectivity, the
   * analytic corner normals and the BVH — and keep only the reified stream,
   * reifying first if that has not happened yet (bldrs-ai/conway#818).
   *
   * A retained geometry is otherwise stored twice: once canonical (`dvec3`
   * vertices plus `Triangle`s, ~273 MB on PSB900) and once as the float stream
   * a consumer reads (~333 MB). Once the caller knows nothing will need the
   * canonical form again, this drops the first copy. The caller has to know:
   * the canonical form is what CSG, re-reification at a new offset,
   * `Normalize()`, transforms and appends read, and none of them can be
   * answered from the stream without changing output.
   *
   * So a released geometry is not silently empty. Everything that would read
   * the canonical form counts the refusal and throws `std::logic_error`
   * instead (see RequireTopology): Reify() when it would have to rebuild, ClearReification
   * (which would destroy the only copy left), Normalize() on a geometry not
   * yet normalized, GetPoint(), GetAABB(), the transforms and appends (as
   * source or target), Cleanup() — the gate every CSG operand passes before
   * the kernel — the rest of the mutators reachable from embind, and in
   * ConwayGeometryProcessor the face appends (AddFaceToGeometry*,
   * StageFaceToGeometry*, on a released target) and the module-level
   * GeometryToObj, which reads the canonical arrays. What keeps working: the
   * stream and its accessors, this class's GeometryToObj (built from the
   * stream), the vertex/triangle counts (recorded here), IsEmpty, Clone (the
   * copy is released too), and GetAllocationSize, which keeps reporting the
   * footprint the geometry had before the release (see releasedTopologyBytes_
   * for why).
   *
   * Idempotent. Irreversible: the only way back is to rebuild the geometry.
   */
  void ReleaseTopology();

  /** @return Whether ReleaseTopology() has run on this geometry. */
  bool IsTopologyReleased() const { return topologyReleased_; }

  /**
   * Refusals RequireTopology() has made since the last reset, process-wide.
   *
   * The throw is how a guarded entry point stops, but it is not how anyone
   * finds out: JS receives a native wasm exception whose message it cannot
   * read (EXPORT_EXCEPTION_HANDLING_HELPERS is off), and conway's item-level
   * catches log it as a generic extraction error, so a wrong release would
   * show only as a digest change. The counter survives every catch, so a
   * consumer that opted into releases can check it after its walk and fail
   * outright (bldrs-ai/conway#818). Atomic because tessellation runs on pool
   * threads in the MT build, though no guarded entry point is reached there
   * today.
   */
  static inline std::atomic< uint32_t > releasedTopologyViolations{ 0 };

  /** @return How many times a released geometry's topology was asked for. */
  static uint32_t GetReleasedTopologyViolations() {

    return releasedTopologyViolations.load();
  }

  /** Zero the counter, at the start of a walk that will check it. */
  static void ResetReleasedTopologyViolations() {

    releasedTopologyViolations.store( 0 );
  }

  /**
   * Throw if the canonical form has been released, counting the refusal
   * first. The one place the diagnostic is worded, so every guarded entry
   * point names itself and the issue the same way.
   *
   * @param caller The entry point asking, for the message.
   */
  void RequireTopology( const char* caller ) const {

    if ( topologyReleased_ ) {

      releasedTopologyViolations.fetch_add( 1 );

      throw std::logic_error(
        std::string( "Geometry::" ) + caller +
        ": the canonical topology was released (ReleaseTopology, "
        "bldrs-ai/conway#818); only the reified stream remains" );
    }
  }
  void ApplyTransform( const glm::dmat4x4& transform );

  void ApplyRescale( const glm::dvec3& scale, const glm::dvec3& origin = glm::dvec3( 0 ) );

  void ExtractVertices( const ParseBuffer& buffer );

  void ExtractTriangles( const ParseBuffer& buffer );

  void ExtractVerticesAndTriangles( const ParseBuffer& verticesBuffer, const ParseBuffer& triangleBuffer );

  Geometry Clone();

  std::string GeometryToObj( const std::string& preamble = "" );

  bool HasConnectivity() const {

    return hasConnectivity_;
  }

  void ClearConnectivity( bool releaseMemory = false ) {

    if ( hasConnectivity_ ) {

      edge_map.clear();
      edges.clear();
      triangle_edges.clear();

      hasConnectivity_ = false;
      cleanedUp_       = false;
    }

    if ( releaseMemory ) {

      if ( edge_map.bucket_count() > 0 ) {

        std::unordered_map< uint64_t, uint32_t > empty;

        std::swap( edge_map, empty );
      }

      edges.shrink_to_fit();
      triangle_edges.shrink_to_fit();
    }
  }

  void EnableConnectivity();

  void MakeTriangle( uint32_t a, uint32_t b, uint32_t c, uint32_t index );

  /** Cleanup this mesh for CSG */
  void Cleanup( bool forSubtract = false );

  void MarkedCleanedup() { cleanedUp_ = true; }

  void Clear();

  /** Construct a BVH for this. */
  AABBTree& MakeBVH() {

    RequireTopology( "MakeBVH" );

    if ( !bvh.has_value() ) {
      bvh.emplace( *this );
    }

    return *bvh;
  }

  std::optional< uint32_t > GetEdge( uint32_t v0, uint32_t v1 ) const;

  void DeleteTriangle( uint32_t index );

  uint32_t MakeVertex( const glm::dvec3& value ) ;

  uint32_t MakeVertex( double x, double y, double z );

  uint32_t MakeTriangle( uint32_t a, uint32_t b, uint32_t c );

  /**
   * Record the analytic surface normals of one triangle's three corners,
   * activating `corner_normals` on first use (every other corner in the
   * geometry then reads as zero, i.e. "fall back to the face normal").
   *
   * Normals need not be unit length, only correctly directed and non-zero;
   * Reify() normalizes. Passing a zero vector for a corner leaves that corner
   * on the face-normal fallback.
   *
   * @param triangleIndex Index into `triangles`, as returned by MakeTriangle.
   * @param n0 Analytic normal at corner 0.
   * @param n1 Analytic normal at corner 1.
   * @param n2 Analytic normal at corner 2.
   */
  void SetCornerNormals(
    uint32_t triangleIndex,
    const glm::vec3& n0,
    const glm::vec3& n1,
    const glm::vec3& n2 ) {

    if ( corner_normals.empty() ) {

      // First use: size to the whole triangle list so MakeTriangle's cheap
      // append keeps the invariant from here on. O(n) once, not per call.
      corner_normals.resize( triangles.size() * 3, glm::vec3( 0.0f ) );
    }

    uint32_t base = triangleIndex * 3;

    corner_normals[ base     ] = n0;
    corner_normals[ base + 1 ] = n1;
    corner_normals[ base + 2 ] = n2;
  }

  /**
   * Drop the analytic normals, returning this geometry to Reify()'s
   * dihedral-guessing fallback. Called by every operation that invalidates
   * them — CSG, non-uniform rescale, scaling appends.
   */
  void ClearCornerNormals() {

    corner_normals.clear();
    corner_normals.shrink_to_fit();
  }

  /**
   * Mirror a triangle-list swap-and-pop in `corner_normals`. No-op when the
   * analytic normals are not in use.
   *
   * @param from Triangle index being moved (the back of the list).
   * @param to Triangle index being overwritten.
   */
  /**
   * Rotate the corner normals of triangles in `[fromTriangle, toTriangle)` by a
   * transform's normal matrix (inverse transpose of the upper-left 3x3), so a
   * baked placement leaves them pointing outward.
   *
   * A singular linear part has no normal matrix; the range is zeroed rather
   * than filled with NaN, which puts those corners back on the face-normal
   * fallback.
   *
   * @param transform The transform applied to the positions.
   * @param fromTriangle First triangle in the range.
   * @param toTriangle One past the last triangle in the range.
   */
  void TransformCornerNormalRange(
    const glm::dmat4& transform,
    size_t fromTriangle,
    size_t toTriangle ) {

    if ( corner_normals.empty() || fromTriangle >= toTriangle ) {

      return;
    }

    glm::dmat3 linear( transform );

    bool singular = std::abs( glm::determinant( linear ) ) < DBL_EPSILON;

    glm::dmat3 normalMatrix =
      singular ? glm::dmat3( 1.0 ) : glm::transpose( glm::inverse( linear ) );

    for ( size_t corner = fromTriangle * 3, end = toTriangle * 3; corner < end; ++corner ) {

      if ( singular ) {

        corner_normals[ corner ] = glm::vec3( 0.0f );
        continue;
      }

      glm::dvec3 rotated = normalMatrix * glm::dvec3( corner_normals[ corner ] );

      corner_normals[ corner ] = glm::vec3( rotated );
    }
  }

  /**
   * Mirror a winding reversal of one triangle in `corner_normals`: corners 0
   * and 2 swap, and every corner's normal is negated.
   *
   * Both halves are needed and they are independent. The swap keeps a normal
   * with the corner it belongs to; the negation is what makes the face's
   * shading follow its new outward direction. Reify() prefers the analytic
   * vector over the face normal, so a reversal that flipped only the winding
   * would shade the face inside-out (bldrs-ai/conway#667).
   *
   * NOT to be used for a mirroring transform: there the normal matrix
   * (inverse transpose) has already flipped the normals relative to the
   * winding, so ApplyTransform's corner swap alone is the whole correction —
   * negating as well would undo it.
   *
   * @param index Triangle whose winding was reversed.
   */
  void ReverseCornerNormals( uint32_t index ) {

    if ( corner_normals.empty() ) {

      return;
    }

    uint32_t base = index * 3;

    std::swap( corner_normals[ base ], corner_normals[ base + 2 ] );

    corner_normals[ base     ] = -corner_normals[ base     ];
    corner_normals[ base + 1 ] = -corner_normals[ base + 1 ];
    corner_normals[ base + 2 ] = -corner_normals[ base + 2 ];
  }

  /**
   * Drop every triangle from `triangleCount` on, keeping `corner_normals` in
   * step. A no-op when the list is already that short or shorter.
   *
   * This is the all-or-nothing rollback a face triangulator that throws needs
   * (ConwayGeometryProcessor's rollbackFace). It exists as a method rather
   * than a bare `triangles.resize()` at the call site precisely because the
   * bare resize is what left the corner normals long: the stale tail slots are
   * then reused by the NEXT face's triangles, so a fallback-only face inherits
   * the failed face's analytic normals (bldrs-ai/conway#667).
   *
   * @param triangleCount Number of triangles to keep.
   */
  void TruncateTriangles( size_t triangleCount ) {

    if ( triangles.size() <= triangleCount ) {

      return;
    }

    triangles.resize( triangleCount );

    SyncCornerNormalsToTriangles();
  }

  /**
   * Restore the 3-per-triangle invariant after the triangle list has been
   * truncated by something other than DeleteTriangle — today, the per-face
   * rollback in ConwayGeometryProcessor.
   *
   * Truncation only; a caller that GREW the triangle list without going
   * through MakeTriangle would leave the tail zeroed here, which reads as
   * "fall back", not as a wrong normal.
   */
  void SyncCornerNormalsToTriangles() {

    if ( corner_normals.empty() ) {

      return;
    }

    corner_normals.resize( triangles.size() * 3, glm::vec3( 0.0f ) );
  }

  void MoveCornerNormals( uint32_t from, uint32_t to ) {

    if ( corner_normals.empty() ) {

      return;
    }

    for ( uint32_t corner = 0; corner < 3; ++corner ) {

      corner_normals[ ( to * 3 ) + corner ] = corner_normals[ ( from * 3 ) + corner ];
    }
  }

  uint32_t MakeEdge( uint32_t v1, uint32_t v2, uint32_t triangleIndex );

  void Reify( const glm::dvec3& offset = glm::dvec3( 0 ) );

  /**
   * The reified vertex stream, interleaved [px, py, pz, nx, ny, nz] per
   * emitted vertex, reifying first if needed.
   *
   * THIS, not GetVertexData(), is what internal C++ must use. GetVertexData()
   * returns the buffer's address narrowed to `uint32_t` because it is an embind
   * entry point and wasm pointers are 32 bits; on a 64-bit native build that
   * value cannot be widened back into the pointer it came from, so a native
   * caller dereferences a truncated address. Every use inside the library goes
   * through the typed accessors instead (bldrs-ai/conway#667).
   *
   * @return The interleaved stream.
   */
  const std::vector< float >& GetVertexStream() {

    Reify( previousReificationOffset_ );

    return floatVertexData_;
  }

  /**
   * The reified index stream, three corners per triangle, indexing the vertex
   * stream above. Same rule as GetVertexStream: internal code uses this rather
   * than GetIndexData().
   *
   * @return The index stream.
   */
  const std::vector< uint32_t >& GetIndexStream() {

    Reify( previousReificationOffset_ );

    return indexData_;
  }

  void ClearReification() {

    // The stream is the only copy a released geometry has left, and nothing
    // could rebuild it (bldrs-ai/conway#818).
    RequireTopology( "ClearReification" );

    floatVertexData_.clear();
    floatVertexData_.shrink_to_fit();
    indexData_.clear();
    indexData_.shrink_to_fit();

    isReified_ = false;
  }

  bool isScaled = false;

 private:

  bool hasConnectivity_ = false;
  bool isReified_       = false;
  bool cleanedUp_       = false;
  bool normalized_      = false;

  /**
   * Set by ReleaseTopology(), cleared only by Clear(). While set, `vertices`,
   * `triangles`, the connectivity, `corner_normals` and `bvh` are empty and
   * the reified stream is the geometry's only content; the two counts are
   * what the canonical form held at the release (bldrs-ai/conway#818).
   */
  bool     topologyReleased_      = false;
  uint32_t releasedVertexCount_   = 0;
  uint32_t releasedTriangleCount_ = 0;

  /**
   * What `vertices`, `triangles`, `edges` and `triangle_edges` contributed to
   * GetAllocationSize() at the release, so it keeps reporting the
   * pre-release footprint (bldrs-ai/conway#818).
   *
   * GetAllocationSize() is what GLB export chunks on: GeometryCollection's
   * currentSize here, and conway's GeometryAggregator against `--maxchunk`.
   * When it shrank on release, D3D224 (past 1 GiB of allocation) went from
   * two chunks to one ~1.34 GB GLB, whose buffer copy then failed in the
   * wasm heap. Chunk boundaries must not depend on whether anything was
   * released.
   *
   * The identity is with the size AFTER reification: ReleaseTopology()
   * reifies first, and Reify() welds and drops degenerate triangles, which
   * shrinks `vertices` and `triangles`. So it equals what a reader saw before
   * the release only if that reader also saw a reified geometry. conway's
   * IfcModelGeometry.add() reifies on add, so every size it reads is
   * post-weld; a consumer that read sizes before reifying (a future STEP
   * opt-in, say) would see the figure fall at the release by the weld's
   * share. Pinned by release_topology_test.
   *
   * It also means GetAllocationSize() deliberately OVERSTATES a released
   * geometry's resident bytes by this much. That is why the release must not
   * be combined with a residency budget (conway never does): the budget
   * would keep charging bytes that are gone.
   */
  uint32_t releasedTopologyBytes_ = 0;

  /**
   * The centre Normalize() subtracted from the vertices, meaningful only while
   * `normalized_` is set — it is what every later Normalize() call reports, so
   * repeated calls place the geometry consistently.
   *
   * Replaces a public `center` member that nothing ever wrote and that
   * `Normalize()` returned by name collision with its own local `centre`,
   * handing every caller (0,0,0) (bldrs-ai/conway#680). Private and purposeful
   * so that particular silence cannot come back.
   */
  glm::dvec3 normalizedCentre_ = glm::dvec3( 0 );

  glm::dvec3 previousReificationOffset_ = glm::dvec3( 0 );

  std::vector< float >    floatVertexData_;
  std::vector< uint32_t > indexData_;
};


inline void Geometry::MakeTriangle( uint32_t a, uint32_t b, uint32_t c, uint32_t index ) {

  Triangle& triangle = triangles[ index ];
  
  assert( a < vertices.size() );
  assert( b < vertices.size() );
  assert( c < vertices.size() );

  triangle.vertices[ 0 ] = a;
  triangle.vertices[ 1 ] = b;
  triangle.vertices[ 2 ] = c;

  if ( hasConnectivity_ ) {

    TriangleEdges& triangleEdges = triangle_edges[ index ];

    triangleEdges.edges[ 0 ] = MakeEdge( a, b, index );
    triangleEdges.edges[ 1 ] = MakeEdge( b, c, index );
    triangleEdges.edges[ 2 ] = MakeEdge( c, a, index );
  }
}

inline void Geometry::Clear() {

  // Clear() empties both forms, so a released geometry becomes an ordinary
  // empty one; reset first, or the ClearReification() below would refuse.
  topologyReleased_      = false;
  releasedVertexCount_   = 0;
  releasedTriangleCount_ = 0;
  releasedTopologyBytes_ = 0;

  bvh.reset();

  ClearConnectivity();

  vertices.clear();
  triangles.clear();

  ClearCornerNormals();

  // The vertices this reification and this centre describe are gone, and both
  // are read back without a caller seeing the clear: GetVertexData() serves
  // floatVertexData_ whenever isReified_ is set, and Normalize() short-circuits
  // on normalized_. Same failure this file's #680 fix removed from Normalize(),
  // one function over.
  ClearReification();

  normalized_       = false;
  normalizedCentre_ = glm::dvec3( 0 );

  halfSpace       = false;
  halfSpaceX      = glm::dvec3( 1, 0, 0 );
  halfSpaceY      = glm::dvec3( 0, 1, 0 );
  halfSpaceZ      = glm::dvec3( 0, 0, 1 );
  halfSpaceOrigin = glm::dvec3( 0, 0, 0 );
}

inline std::optional< uint32_t > Geometry::GetEdge( uint32_t v0, uint32_t v1 ) const {

  auto mapIterator =
    edge_map.find( edgeCompoundID( v0, v1 ) );

  if ( mapIterator == edge_map.end() ) {
    return std::nullopt;
  }

  return std::optional< uint32_t >( mapIterator->second );
}

inline void Geometry::DeleteTriangle( uint32_t index ) {

  if ( hasConnectivity_ ) {

    const TriangleEdges& toDeleteEdges = triangle_edges[ index ];

    for ( uint32_t localEdge = 0; localEdge < 3; ++localEdge ) {

      Edge& edge = edges[ toDeleteEdges.edges[ localEdge ] ];

      if ( edge.triangles[ 0 ] == index ) {

        edge.triangles[ 0 ] = edge.triangles[ 1 ];

      }

      edge.triangles[ 1 ] = EMPTY_INDEX;
    }

    uint32_t backIndex = static_cast< uint32_t >( triangles.size() - 1 );

    if ( index != backIndex ) {

      const TriangleEdges& back = triangle_edges.back();

      for ( uint32_t localEdge = 0; localEdge < 3; ++localEdge ) {

        Edge& edge = edges[ back.edges[ localEdge ] ];

        for ( uint32_t onEdge = 0; onEdge < 2; ++onEdge ) {

          if ( edge.triangles[ onEdge ] == backIndex ) {
            edge.triangles[ onEdge ] = index;
            break;
          }
        }
      }

      triangles[ index ]      = triangles.back();
      triangle_edges[ index ] = triangle_edges.back();

      MoveCornerNormals( backIndex, index );
    }

    triangle_edges.pop_back();

  } else if (
    uint32_t backIndex = static_cast< uint32_t >( triangles.size() - 1 );
    index != backIndex ) {

    triangles[ index ] = triangles.back();

    MoveCornerNormals( backIndex, index );
  }

  triangles.pop_back();

  SyncCornerNormalsToTriangles();

  if ( bvh.has_value() ) {

    bvh.reset();
  }
}

inline uint32_t Geometry::MakeVertex( const glm::dvec3& value ) {

  uint32_t index = static_cast<uint32_t>( vertices.size() );

  vertices.push_back( value );

  return index;
}

inline uint32_t Geometry::MakeVertex( double x, double y, double z ) {

  uint32_t index = static_cast<uint32_t>( vertices.size() );

  vertices.emplace_back( x, y, z );

  return index;
}

inline uint32_t Geometry::MakeTriangle( uint32_t a, uint32_t b, uint32_t c ) {

  assert( a < vertices.size() );
  assert( b < vertices.size() );
  assert( c < vertices.size() );

  uint32_t index = static_cast< uint32_t >( triangles.size() );

  Triangle& triangle = triangles.emplace_back();

  triangle.vertices[ 0 ] = a;
  triangle.vertices[ 1 ] = b;
  triangle.vertices[ 2 ] = c;

  // Keep the corner_normals invariant (3 per triangle) without requiring every
  // caller to know about it: a triangle appended with no analytic normal gets
  // three zeros, which Reify() reads as "use the face normal here".
  if ( !corner_normals.empty() ) {

    corner_normals.insert( corner_normals.end(), 3, glm::vec3( 0.0f ) );
  }

  if ( hasConnectivity_ ) {

    TriangleEdges& triangleEdges = triangle_edges.emplace_back();

    triangleEdges.edges[ 0 ] = MakeEdge( a, b, index );
    triangleEdges.edges[ 1 ] = MakeEdge( b, c, index );
    triangleEdges.edges[ 2 ] = MakeEdge( c, a, index );
  }

  return index;
}

inline uint32_t Geometry::MakeEdge( uint32_t v1, uint32_t v2, uint32_t triangleIndex ) {

  uint64_t edgeIdentifier = edgeCompoundID( v1, v2 );

  while ( true ) {

    auto [ mapIterator, emplaced ] = edge_map.try_emplace( edgeIdentifier, static_cast<uint32_t>( edges.size() ) );

    if ( emplaced ) {
      
      edges.push_back( Edge{ { triangleIndex, EMPTY_INDEX }, { v1, v2 } });

    }
    else {

      Edge& currentEdge = edges[ mapIterator->second ];

      // Note, this allows non manifold edges to exist,
      // but edges will not point back to triangles
      if ( currentEdge.triangles[ 0 ] == EMPTY_INDEX || currentEdge.triangles[ 1 ] == EMPTY_INDEX ) {

        currentEdge.triangles[ currentEdge.triangles[ 0 ] == EMPTY_INDEX ? 0 : 1 ] = triangleIndex;
      }
      else {

        currentEdge.non_manifold_linked_edge = static_cast< uint32_t >( edges.size() );

        // This is a work around for non-manifold cases.
        edge_map.erase( mapIterator );
        continue;

      }
    }

    return mapIterator->second;
  }
}


struct GeometryCollection {
  std::vector<Geometry *> components;
  std::vector<glm::dmat4x4> transforms;

  uint32_t materialIndex = 0;
  bool hasDefaultMaterial = true;

  void AddComponentWithTransform(Geometry *geom,
                                 const glm::dmat4x4 &transform) {
    if (geom != nullptr) {
      components.push_back(geom);
      transforms.push_back(transform);

      currentSize += geom->GetAllocationSize();
    }
  }

  size_t currentSize = 0;
};

}  // namespace conway::geometry
