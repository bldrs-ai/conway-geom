/**
 * Totals from the closed-mesh check on boolean results, as conway-geom's
 * `getBooleanDiagnostics` returns them (operations/mesh_closure.h holds the
 * definitions and the reasons; this mirrors its struct field for field).
 */
export interface BooleanDiagnostics {
  /** Compositions measured while the check was enabled. */
  compositions: number
  /** Compositions with an operand (half-spaces excluded) already open. */
  openOperandCompositions: number
  /** Compositions whose result was open or non-manifold. */
  openResults: number
  /** The open results whose operands were all closed: the kernel's share. */
  openResultsFromClosedOperands: number
  /** Open edges summed over all results. */
  resultOpenEdges: number
  /** Non-manifold edges summed over all results. */
  resultNonManifoldEdges: number
}
