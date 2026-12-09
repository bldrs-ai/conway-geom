import { CurveObject } from "../curve_object"
import { ProfileObject } from "../profile_object"
import { Vector3 } from "../vector3"

/**
 * Parameter set for an area swept along a directrix with a reference
 * direction (IfcFixedReferenceSweptAreaSolid, IfcSurfaceCurveSweptAreaSolid).
 * See SweepWithReference in conway_geometry/operations/geometry_utils.h.
 */
export interface ParamsGetSweptAreaWithReference {
  profile: ProfileObject
  directrix: CurveObject
  /** The fixed reference, or the reference surface's extrusion direction. */
  reference: Vector3
  /** The profile's X axis is reference x tangent, not reference projected. */
  crossWithTangent: boolean
}
