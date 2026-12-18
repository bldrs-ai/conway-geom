
import { BooleanDiagnostics } from './boolean_diagnostics'
import { Bound3DObject } from './bound_3D_object'
import { CurveObject } from './curve_object'
import { GeometryCollection } from './geometry_collection'
import { GeometryObject } from './geometry_object'
import { MaterialObject } from './material_object'
import { ParamsGetLoop } from './parameters/params_get_loop'
import { StdVector } from './std_vector'
import { ParamsAddFaceToGeometry } from './parameters/params_add_face_to_geometry'
import { ParamsAddFaceToGeometrySimple } from './parameters/params_add_face_to_geometry_simple'
import {
  ParamsCartesianTransformationOperator3D,
} from './parameters/params_cartesian_transform_operator_3D'
import { ProfileObject } from './profile_object'
import { ParamsTransformProfile } from './parameters/params_transform_profile'
import { ParamsGetPolyCurve } from './parameters/params_get_poly_curve'
import { ParamsPolygonalFaceSet } from './parameters/params_polygonal_face_set'
import {
  ParamsGetTriangulatedFaceSetGeometry,
} from './parameters/params_get_triangulated_face_set_geometry'
import { ParamsGetCShapeCurve } from './parameters/params_get_c_shape_curve'
import { ParamsGetIShapeCurve } from './parameters/params_get_i_shape_curve'
import { ParamsGetLShapeCurve } from './parameters/params_get_l_shape_curve'
import { ParamsGetTShapeCurve } from './parameters/params_get_t_shape_curve'
import { ParamsGetUShapeCurve } from './parameters/params_get_u_shape_curve'
import { ParamsGetZShapeCurve } from './parameters/params_get_z_shape_curve'
import { ParamsGetIfcCircle } from './parameters/params_get_ifc_circle'
import { ParamsGetIfcLine } from './parameters/params_get_ifc_line'
import { ParamsGetBSplineCurve } from './parameters/params_get_bspline_curve'
import { ParamsGetIfcIndexedPolyCurve, ParamsGetIfcIndexedPolyCurve3D } from './parameters/params_get_ifc_indexed_poly_curve'
import { ParamsGetCircleCurve } from './parameters/params_get_circle_curve'
import { ParamsGetEllipseCurve } from './parameters/params_get_ellipse_curve'
import { ParamsCreateNativeIfcProfile } from './parameters/params_create_native_ifc_profile'
import { ParamsCreateBound3D } from './parameters/params_create_bound_3D'
import { ParamsGetHalfspaceSolid } from './parameters/params_get_half_space_solid'
import { ParamsGetRectangleProfileCurve } from './parameters/params_get_rectangle_profile_curve'
import {
  ParamsGetPolygonalBoundedHalfspace,
} from './parameters/params_get_polygonal_bounded_halfspace'
import { ParamsGetExtrudedAreaSolid } from './parameters/params_get_extruded_area_solid'
import { ParamsGetRevolvedAreaSolid } from './parameters/params_get_revolved_area_solid'
import { ParamsGetBooleanResult } from './parameters/params_get_boolean_result'
import { ParamsRelVoidSubtract } from './parameters/params_rel_void_subtract'
import { NativeTransform3x3, NativeTransform4x4 } from './native_transform'
import { GltfOutput, ResultsGltf } from './results_gltf'
import { ParamsAxis1Placement3D } from './parameters/params_axis_1_placement_3D'
import { ParamsGetAxis2Placement2D } from './parameters/params_get_axis_2_placement_2D'
import { ParamsAxis2Placement3D } from './parameters/params_axis_2_placement_3D'
import { ParamsLocalPlacement } from './parameters/params_local_placement'
import { ParamsGetSweptDiskSolid } from './parameters/params_get_swept_disk_solid'
import { ParamsGetSweptAreaWithReference } from './parameters/params_get_swept_area_with_reference'
import { ParseBuffer } from './parse_buffer'
import { ParamsGetBlock } from './parameters/params_get_block'

/**
 * Check if pthreads are allowed in this runtime environment.
 *
 * Exported so conway can pin the platform decision in its tests
 * (bldrs-ai/conway#540); it is not part of the engine's public API.
 *
 * @return {boolean} - true if pthreads are allowed
 */
export function pThreadsAllowed(): boolean {

  if ( typeof process !== 'undefined' && process?.env?.FORCE_SINGLE_THREAD === 'true') {
    return false
  }

  // Pthreads (WASM threads) require SharedArrayBuffer
  if (typeof SharedArrayBuffer === 'undefined') {
    return false
  }

  // If we’re in a browser, check if the context is cross-origin isolated.
  // (SharedArrayBuffer may exist but will only work with threads if
  // crossOriginIsolated is true.)
  //
  // Read it off `globalThis`, not `window`: a Web Worker has no `window`, so
  // in an isolated worker (where SharedArrayBuffer exists) `window` threw a
  // ReferenceError here (bldrs-ai/conway#540). `crossOriginIsolated` lives on
  // WindowOrWorkerGlobalScope, so the global answers in both.
  if ( isWebPlatform() ) {
    if (isIosBrowser()) {
      return false
    }

    return ( globalThis as { crossOriginIsolated?: boolean } ).crossOriginIsolated === true
  }

  return true
}

function isIosBrowser(): boolean {
  if (typeof navigator === 'undefined') {
    return false
  }

  const ua = navigator.userAgent || navigator.vendor || ''
  if (/\b(iPad|iPhone|iPod)\b/i.test(ua)) {
    return true
  }

  return navigator.platform === 'MacIntel' &&
    typeof navigator.maxTouchPoints === 'number' &&
    navigator.maxTouchPoints > 1
}

export let wasmType:string = ""
let ConwayGeomWasm: any

let modulePrefix = '../Dist/'

/**
 * Sets a non default prefix for the wasm module.
 *
 * @param to The new prefix.
 */
export function setModulePrefix( to: string ) {

  modulePrefix = to
}

/**
 * Is this web platform?
 *
 * @return {boolean} - true if the platform is web
 */
export function isWebPlatform(): boolean {

  return isWorkerGlobalScope() ||
    ( typeof process !== 'undefined' &&
    process.env !== void 0 &&
    process.env.PLATFORM !== void 0 &&
    process.env.PLATFORM === 'web' ) ||
    ( typeof window !== 'undefined' && typeof window?.document !== 'undefined' )
}

/**
 * Whether this code runs in a Web Worker (dedicated, shared or service).
 *
 * A worker has neither `window` nor `process`, so without this both arms of
 * isWebPlatform were false, conway picked the Node build, and `initialize()`
 * died on `Dynamic require of "../Dist/ConwayGeomWasmNode.js"`
 * (bldrs-ai/conway#540). A bundler `define` of `process.env.PLATFORM` cannot
 * fix that, because the first arm is guarded by `typeof process`, which no
 * define supplies.
 *
 * `WorkerGlobalScope` covers module and classic workers alike;
 * `typeof importScripts` would miss module workers. Node has no
 * `WorkerGlobalScope` (its worker_threads are not web workers), so the Node
 * path is untouched.
 *
 * @return {boolean} - true inside a WorkerGlobalScope
 */
function isWorkerGlobalScope(): boolean {
  const scope = ( globalThis as { WorkerGlobalScope?: unknown } ).WorkerGlobalScope
  return typeof scope === 'function' && globalThis instanceof ( scope as new () => unknown )
}

const dynamicImport = new Function( 'module', 'return import(module)' )

/**
 * Load the WebAssembly module based on the environment
 */
async function loadWasmModule() {

  if ( isWebPlatform() ) {

    if ( modulePrefix === '../Dist/' ) {
      // Load browser-specific WebAssembly module
      if (pThreadsAllowed()) {
        const module = await import( '../Dist/ConwayGeomWasmWebMT.js')
  //     const module = await dynamicImport(`${modulePrefix}ConwayGeomWasmWebMT.js`)
        ConwayGeomWasm = module.default
        wasmType = "WebMT"
      } else {
        const module = await import( '../Dist/ConwayGeomWasmWeb.js')
        //    const module = await dynamicImport(`${modulePrefix}ConwayGeomWasmWeb.js`)
        ConwayGeomWasm = module.default
        wasmType = "Web"
      }
    } else {

      // Actually dynamic case required for different loading routes, such as the
      // conway viewer demo.
      if (pThreadsAllowed()) {
       const module = await dynamicImport(`${modulePrefix}ConwayGeomWasmWebMT.js`)
        ConwayGeomWasm = module.default
        wasmType = "WebMT"
      } else {
        const module = await dynamicImport(`${modulePrefix}ConwayGeomWasmWeb.js`)
        ConwayGeomWasm = module.default
        wasmType = "Web"
      }
    }
  } else if (pThreadsAllowed()) { // Load Node.js-specific WebAssembly module

    const module = await import(`${modulePrefix}ConwayGeomWasmNodeMT.js`)
    ConwayGeomWasm = module.default
    wasmType = "NodeMT"
  } else {

    const module = await import(`${modulePrefix}ConwayGeomWasmNode.js`)
    ConwayGeomWasm = module.default
    wasmType = "Node"
  }
}

export default ConwayGeomWasm


export type ConwayGeometryWasm = typeof ConwayGeomWasm

export type FileHandlerFunction = (path: string, prefix: string) => string

/**
 * Internal interface for wasm module, geometry processing
 * OBJ + GLTF + GLB (Draco) Conversions
 */
export class ConwayGeometry {
  public wasmModule?: ConwayGeometryWasm
  initialized = false

  private parseBuffers_: ParseBuffer[] = []

  /**
   *
   * @param wasmModule_ - Pass loaded wasm module to this function if it's already loaded
   */
  constructor(wasmModule_?: ConwayGeometryWasm) {
    if (wasmModule_ !== void 0) {
      this.wasmModule = wasmModule_
    }
  }

  /**
   *
   * @param initialSize number - initial size of the vector (optional)
   * @return {StdVector< GeometryObject >} - a native std::vector<GeometryObject> from the
   * wasm module
   */
  nativeVectorGeometry(initialSize?: number): StdVector< GeometryObject > {
    const nativeVectorGeometry_ =
      // eslint-disable-next-line new-cap
      (new (this.wasmModule.geometryArray)()) as StdVector< GeometryObject >

    if (initialSize) {
      const defaultGeometry = (new (this.wasmModule.IfcGeometry)) as GeometryObject
      // resize has a required second parameter to set default values
      nativeVectorGeometry_.resize(initialSize, defaultGeometry)
    }

    return nativeVectorGeometry_
  }

  /**
   *
   * @return {GeometryObject} - an empty native geometry object
   */
  nativeGeometry(initialSize?: number): GeometryObject {

    const nativeGeometry = (new (this.wasmModule.IfcGeometry)) as GeometryObject

    return nativeGeometry
  }

  /**
   *
   *
   * @return {ParseBuffer} - a parse buffer
   */
  nativeParseBuffer(): ParseBuffer {

    if ( this.parseBuffers_.length > 0 ) {

      return this.parseBuffers_.pop()!
    }

    const nativeParseBuffer =
      // eslint-disable-next-line new-cap
      (new (this.wasmModule.ParseBuffer)()) as ParseBuffer

    return nativeParseBuffer
  }

  /**
   * Get a slice of 32bit float elements from the wasm heap 
   *
   * @param pointer The pointer (in bytes, 4 byte aligned)
   * @param size The number of elements (in floats)
   * @return {Float32Array} A view of the wasm heap representing the slice.
   */
  floatHeapSlice( pointer: number, size: number ): Float32Array {

    // eslint-disable-next-line no-magic-numbers
    const alignedAddress = pointer >>> 2
    const alignedEnd     = alignedAddress + size

    return (this.wasmModule!.HEAPF32 as Float32Array).subarray( alignedAddress, alignedEnd )
  }

  /**
   * Get a slice of 32bit unsigned int elements from the wasm heap
   *
   * @param pointer The pointer (in bytes, 4 byte aligned)
   * @param size The number of elements (in floats)
   * @return {Uint32Array} A view of the wasm heap representing the slice.
   */
  uint32HeapSlice( pointer: number, size: number ): Uint32Array {

    // eslint-disable-next-line no-magic-numbers
    const alignedAddress = pointer >>> 2
    const alignedEnd     = alignedAddress + size

    return (this.wasmModule!.HEAPU32 as Uint32Array).subarray( alignedAddress, alignedEnd )
  }

  /**
   *
   *
   * @param buffer The parse buffer to free
   */
  freeParseBuffer( buffer: ParseBuffer ): void {

    this.parseBuffers_.push( buffer )
  }

  /**
   * Allocate a native vector of vectors of doubles.
   *
   * @return {StdVector< GeometryObject >} - a native std::vector<GeometryObject> from the
   * wasm module
   */
  nativeVectorVectorDouble(): StdVector<StdVector<number>> {
    const nativeVectorVectorDouble_ =
      // eslint-disable-next-line new-cap
      (new (this.wasmModule.vectorVectorDouble)()) as StdVector<StdVector<number>>

    return nativeVectorVectorDouble_
  }

  /**
   * Allocate a native vector of doubles.
   *
   * @param initialSize number - initial size of the vector (optional)
   * @return {StdVector< GeometryObject >} - a native std::vector<GeometryObject> from the
   * wasm module
   */
  nativeVectorDouble(initialSize?: number): StdVector<number> {
    const nativeVectorDouble_ =
      // eslint-disable-next-line new-cap
      (new (this.wasmModule.vectorDouble)()) as StdVector<number>

    if (initialSize !== void 0) {
      // resize has a required second parameter to set default values
      nativeVectorDouble_.resize(initialSize, 0)
    }

    return nativeVectorDouble_
  }

  /**
   * Create a native geometry collection.
   *
   * @return {GeometryCollection}
   */
  nativeGeometryCollection(): GeometryCollection {
    const nativeGeometryCollection =
      (new (this.wasmModule.IfcGeometryCollection)()) as GeometryCollection

    return nativeGeometryCollection
  }

  /**
   *
   * @return {StdVector< GeometryObject >} - a native std::vector<GeometryObject> from the
   * wasm module
   */
  nativeVectorGeometryCollection(): StdVector< GeometryCollection > {
    const nativeVectorGeometryCollection_ =
      // eslint-disable-next-line new-cap
      (new (this.wasmModule.geometryCollectionArray)()) as StdVector< GeometryCollection >

    return nativeVectorGeometryCollection_
  }

  /**
   *
   * @param initialSize number - initial size of the vector (optional)
   * @return {StdVector< MaterialObject >} - a native std::vector<MaterialObject> from the
   * wasm module
   */
  nativeVectorMaterial(initialSize?: number): StdVector< MaterialObject > {
    const nativeVectorMaterial_ =
      // eslint-disable-next-line new-cap
      (new (this.wasmModule.materialArray)()) as StdVector< MaterialObject >

    if (initialSize) {
      // resize has a required second parameter to set default values
      nativeVectorMaterial_.resize(initialSize)
    }

    return nativeVectorMaterial_
  }

  /**
   * Initialize the conway geometry wasm submodule.
   *
   * @param fileHandler - File handler function (optional),
   * used to load the wasm module in non-web environments
   * that need custom loading.
   *
   * @return {Promise<boolean>} - initialization status
   */
  async initialize(fileHandler?: FileHandlerFunction): Promise<boolean> {
    // Wait for the WebAssembly module to load if it's not already set
    if (ConwayGeomWasm === void 0 ) {
      await loadWasmModule()
    }

    if (this.wasmModule === void 0) {
      // eslint-disable-next-line new-cap
      if ( isWebPlatform() ) {
        
        const config: any = {
          noInitialRun: true,
          locateFile: (filename: string, prefix: string) => {
            if (filename.endsWith('.wasm')) {
              return (pThreadsAllowed())
                ? '/static/js/ConwayGeomWasmWebMT.wasm'
                : '/static/js/ConwayGeomWasmWeb.wasm'
            } else if (filename.endsWith('ConwayGeomWasmWebMT.js')) {
              return '/static/js/ConwayGeomWasmWebMT.js'
            }
            // fallback
            return prefix + filename
          }
        };
        
        // Only set mainScriptUrlOrBlob if pThreadsAllowed() returns true
        if (pThreadsAllowed()) {
          config.mainScriptUrlOrBlob = '/static/js/ConwayGeomWasmWebMT.js';
        }
        
        // Now pass the config to your WASM factory
        this.wasmModule = await ConwayGeomWasm(config);
      } else {
        this.wasmModule = await ConwayGeomWasm({ noInitialRun: true, locateFile: fileHandler })
      }
    }

    this.initialized = false
    this.initialized = this.wasmModule.initializeGeometryProcessor()

    return this.initialized
  }

  /**
   *
   * @param parameters ParamsGetLoop parsed from data model
   * @return {CurveObject}
   */
  getLoop(parameters: ParamsGetLoop): CurveObject {
    const result = this.wasmModule.getLoop(parameters)
    return result
  }

  /**
   *
   * @param parameters ParamsAddFaceToGeometry parsed from data model
   */
  addFaceToGeometry(parameters: ParamsAddFaceToGeometry, geometry: GeometryObject): void {
    this.wasmModule.addFaceToGeometry(parameters, geometry)
  }

  /**
   *
   * @param parameters ParamsAddFaceToGeometrySimple parsed from data model
   */
  addFaceToGeometrySimple(parameters: ParamsAddFaceToGeometrySimple, geometry: GeometryObject): void {
    this.wasmModule.addFaceToGeometrySimple(parameters, geometry)
  }

  /**
   * Whether this wasm module supports deferred (parallel) face tessellation.
   *
   * @return {boolean} true when the staged face API is available.
   */
  supportsStagedFaces(): boolean {
    return typeof this.wasmModule.stageFaceToGeometry === 'function'
  }

  /**
   * Whether this wasm module was linked with an allocator that scales
   * across threads (see conway-api HasScalableAllocator). With the default
   * dlmalloc, allocation-heavy parallel tessellation can be slower than
   * serial, so callers should prefer the immediate path when this is false.
   *
   * @return {boolean} true when built with a thread-scalable allocator.
   */
  hasScalableAllocator(): boolean {
    return typeof this.wasmModule.hasScalableAllocator === 'function' &&
      this.wasmModule.hasScalableAllocator()
  }

  /**
   * Print the AFTP per-face allocation telemetry summary to stderr, then
   * reset the counters. No-op unless the module was built with
   * CONWAY_ALLOC_TELEMETRY (see conway-geom structures/alloc_telemetry.h).
   *
   * @param label Tag included in the dump output, typically the model name.
   */
  dumpAllocTelemetry(label: string): void {
    if (typeof this.wasmModule.dumpAllocTelemetry === 'function') {
      this.wasmModule.dumpAllocTelemetry(label)
      this.wasmModule.resetAllocTelemetry()
    }
  }

  /**
   * Turn the closed-mesh check on boolean results on or off (conway-geom
   * operations/mesh_closure.h). Off by default: it welds and hashes every
   * operand and result, so only diagnostic runs (CLI, regression) enable it.
   * No-op on a wasm built before the check existed.
   *
   * @param enabled Whether boolean compositions are measured from now on.
   */
  setBooleanDiagnostics(enabled: boolean): void {
    if (typeof this.wasmModule.setBooleanDiagnostics === 'function') {
      this.wasmModule.setBooleanDiagnostics(enabled)
    }
  }

  /**
   * Turn the 2D path for openings through prism hosts on or off (conway-geom
   * operations/prism_openings.h). On by default; off sends every opening to
   * the mesh kernel, as before the path existed. No-op on an older wasm.
   *
   * @param enabled Whether qualifying openings are cut in 2D.
   */
  setPrismOpeningFastPath(enabled: boolean): void {
    if (typeof this.wasmModule.setPrismOpeningFastPath === 'function') {
      this.wasmModule.setPrismOpeningFastPath(enabled)
    }
  }

  /**
   * How many hosts the prism-openings path cut, and how many openings
   * through them, since the last call, then reset.
   *
   * @return {{hosts: number, openings: number} | undefined} The counts, or
   * undefined on an older wasm.
   */
  takePrismOpeningCounts(): { hosts: number, openings: number } | undefined {
    if (typeof this.wasmModule.takePrismOpeningCounts !== 'function') {
      return undefined
    }

    const counts = this.wasmModule.takePrismOpeningCounts()
    const result = { hosts: counts.get(0) as number, openings: counts.get(1) as number }

    counts.delete()

    return result
  }

  /**
   * Turn batching of disjoint cutters on or off (conway-geom
   * operations/cutter_batching.h). On by default: a difference with several
   * cutters groups those whose padded bounds are mutually disjoint into one
   * mesh and one kernel pass. Off gives every cutter its own pass, as before.
   * No-op on an older wasm.
   *
   * @param enabled Whether disjoint cutters are batched.
   */
  setCutterBatching(enabled: boolean): void {
    if (typeof this.wasmModule.setCutterBatching === 'function') {
      this.wasmModule.setCutterBatching(enabled)
    }
  }

  /**
   * How many differences were batched, how many cutters went into them, how
   * many kernel passes those cutters took, and how many batched passes were
   * refused and redone one cutter at a time, since the last call, then reset.
   *
   * @return {{subtractions: number, cutters: number, passes: number, fallbacks: number} | undefined}
   * The counts, or undefined on an older wasm.
   */
  takeCutterBatchingCounts():
    { subtractions: number, cutters: number, passes: number, fallbacks: number } | undefined {
    if (typeof this.wasmModule.takeCutterBatchingCounts !== 'function') {
      return undefined
    }

    const counts = this.wasmModule.takeCutterBatchingCounts()
    const result = {
      subtractions: counts.get(0) as number,
      cutters: counts.get(1) as number,
      passes: counts.get(2) as number,
      // Absent from a wasm built before the fallback was counted.
      fallbacks: counts.size() > 3 ? counts.get(3) as number : 0,
    }

    counts.delete()

    return result
  }

  /**
   * Is this geometry's canonical mesh closed (every edge shared by exactly
   * two triangles, conway-geom operations/mesh_closure.h)? Throws for a
   * geometry whose topology was released.
   *
   * @param geometry The geometry to measure.
   * @return {boolean | undefined} Whether it is closed, or undefined on an
   * older wasm.
   */
  isClosedMesh(geometry: GeometryObject): boolean | undefined {
    if (typeof this.wasmModule.isClosedMesh !== 'function') {
      return undefined
    }

    return this.wasmModule.isClosedMesh(geometry) as boolean
  }

  /**
   * Turn the Manifold boolean experiment on or off (conway-geom
   * operations/manifold_boolean.h). Off by default. When on, a boolean
   * whose operands Manifold accepts is computed by Manifold; the rest still
   * go to the conway kernel. No-op on an older wasm.
   *
   * @param enabled Whether Manifold is tried first.
   */
  setManifoldBooleans(enabled: boolean): void {
    if (typeof this.wasmModule.setManifoldBooleans === 'function') {
      this.wasmModule.setManifoldBooleans(enabled)
    }
  }

  /**
   * How many booleans Manifold answered and refused since the last call,
   * then reset.
   *
   * @return {{used: number, refused: number} | undefined} The counts, or
   * undefined on an older wasm.
   */
  takeManifoldBooleanCounts(): { used: number, refused: number } | undefined {
    if (typeof this.wasmModule.takeManifoldBooleanCounts !== 'function') {
      return undefined
    }

    const counts = this.wasmModule.takeManifoldBooleanCounts()
    const result = { used: counts.get(0) as number, refused: counts.get(1) as number }

    counts.delete()

    return result
  }

  /**
   * Read the boolean closed-mesh totals accumulated since the last call,
   * then reset them, so one call per model gives per-model numbers.
   *
   * @return {BooleanDiagnostics | undefined} The totals, or undefined on a
   * wasm built before the check existed.
   */
  takeBooleanDiagnostics(): BooleanDiagnostics | undefined {
    if (typeof this.wasmModule.getBooleanDiagnostics !== 'function') {
      return undefined
    }

    const totals = this.wasmModule.getBooleanDiagnostics() as BooleanDiagnostics

    this.wasmModule.resetBooleanDiagnostics()

    return totals
  }

  /**
   * Deferred variant of addFaceToGeometry: stages the face so a later
   * finalizeStagedFaces call can tessellate faces in parallel. Results are
   * appended to each face's target geometry in staging order, making the
   * output identical to the immediate call. Callers MUST call
   * finalizeStagedFaces() before reading triangles from (or deleting) any
   * target geometry.
   *
   * @param parameters ParamsAddFaceToGeometry parsed from data model
   * @param geometry The target geometry the face will be appended to.
   */
  stageFaceToGeometry(parameters: ParamsAddFaceToGeometry, geometry: GeometryObject): void {
    this.wasmModule.stageFaceToGeometry(parameters, geometry)
  }

  /**
   * Deferred variant of addFaceToGeometrySimple, see stageFaceToGeometry.
   *
   * @param parameters ParamsAddFaceToGeometrySimple parsed from data model
   * @param geometry The target geometry the face will be appended to.
   */
  stageFaceToGeometrySimple(
      parameters: ParamsAddFaceToGeometrySimple,
      geometry: GeometryObject): void {
    this.wasmModule.stageFaceToGeometrySimple(parameters, geometry)
  }

  /**
   * Tessellate all staged faces (in parallel where threads are available)
   * and append the results to their target geometries in staging order.
   *
   * A no-op on wasm modules that predate the staged face API, so callers
   * can invoke it defensively without checking supportsStagedFaces().
   */
  finalizeStagedFaces(): void {
    if ( this.supportsStagedFaces() ) {
      this.wasmModule.finalizeStagedFaces()
    }
  }

  /**
   *
   * @param parameters - ParamsCartesianTransformationOperator3D parsed from data model
   * @return {GeometryObject} - Native geometry object
   */
  getCartesianTransformationOperator3D(parameters: ParamsCartesianTransformationOperator3D): any {
    const result = this.wasmModule.getCartesianTransformationOperator3D(parameters)
    return result
  }

  /**
   *
   * @param parameters - ParamsTransformProfile parsed from data model
   * @return {ProfileObject} - Native Profile object
   */
  transformProfile(parameters: ParamsTransformProfile): ProfileObject {
    const result = this.wasmModule.transformProfile(parameters)
    return result
  }

  /**
   *
   * @param parameters - ParamsGetPolyCurve parsed from data model
   * @return {CurveObject} - Native Curve object
   */
  getPolyCurve(parameters: ParamsGetPolyCurve):CurveObject {
    const result = this.wasmModule.getPolyCurve(parameters)
    return result
  }

  /**
   *
   * @param parameters - ParamsPolygonalFaceSet parsed from data model
   * @return {GeometryObject} - Native geometry object
   */
  getPolygonalFaceSetGeometry(parameters: ParamsPolygonalFaceSet): GeometryObject {
    const result = this.wasmModule.getPolygonalFaceSetGeometry(parameters)
    return result
  }

  /**
   * Triangulate a faceset from the packed index sinks, skipping the
   * per-face C++ vector unpack.
   *
   * @param points Native point vector.
   * @param indicesPtr Packed face indices.
   * @param faceOffsetsPtr Per-face offsets into indices (N+1).
   * @param faceOffsetsLength Offset array length (N+1). Face count is
   *   derived inside C++ as length - 1, same as
   *   buildIndexedPolygonalFaceVector.
   * @param startIndicesPtr Packed ring-start indices.
   * @param startOffsetsPtr Per-face offsets into start indices (N+1).
   * @return {GeometryObject} Native geometry.
   */
  getPolygonalFaceSetGeometryPacked(
      points: StdVector< { x: number, y: number, z: number } >,
      indicesPtr: number,
      faceOffsetsPtr: number,
      faceOffsetsLength: number,
      startIndicesPtr: number,
      startOffsetsPtr: number ): GeometryObject {
    return this.wasmModule.getPolygonalFaceSetGeometryPacked(
        points,
        indicesPtr,
        faceOffsetsPtr,
        faceOffsetsLength,
        startIndicesPtr,
        startOffsetsPtr )
  }

  /**
   *
   * @param parameters ParamsGetPolygonalFaceSetGeometry parsed from data model
   * @return {GeometryObject} - Native Geometry Object
   */
  getTriangulatedFaceSetGeometry(parameters:ParamsGetTriangulatedFaceSetGeometry):GeometryObject {
    const result = this.wasmModule.getTriangulatedFaceSetGeometry(parameters)
    return result
  }

  /**
   *
   * @param parameters ParamsGetCShapeCurve parsed from data model
   * @return {CurveObject}
   */
  getCShapeCurve(parameters: ParamsGetCShapeCurve): CurveObject {
    const result = this.wasmModule.getCShapeCurve(parameters)
    return result
  }

  /**
   *
   * @param parameters ParamsGetIShapeCurve parsed from data model
   * @return {CurveObject}
   */
  getIShapeCurve(parameters: ParamsGetIShapeCurve): CurveObject {
    const result = this.wasmModule.getIShapeCurve(parameters)
    return result
  }

  /**
   *
   * @param parameters ParamsGetLShapeCurve parsed from data model
   * @return {CurveObject}
   */
  getLShapeCurve(parameters: ParamsGetLShapeCurve): CurveObject {
    const result = this.wasmModule.getLShapeCurve(parameters)
    return result
  }

  /**
   *
   * @param parameters ParamsGetTShapeCurve parsed from data model
   * @return {CurveObject}
   */
  getTShapeCurve(parameters: ParamsGetTShapeCurve): CurveObject {
    const result = this.wasmModule.getTShapeCurve(parameters)
    return result
  }

  /**
   *
   * @param parameters ParamsGetUShapeCurve parsed from data model
   * @return {CurveObject}
   */
  getUShapeCurve(parameters: ParamsGetUShapeCurve): CurveObject {
    const result = this.wasmModule.getUShapeCurve(parameters)
    return result
  }

  /**
   *
   * @param parameters ParamsGetZShapeCurve parsed from data model
   * @return {CurveObject}
   */
  getZShapeCurve(parameters: ParamsGetZShapeCurve): CurveObject {
    const result = this.wasmModule.getZShapeCurve(parameters)
    return result
  }


  /**
   *
   * @param parameters
   * @return {CurveObject} - Native Curve Object
   */
  getIfcCircle(parameters: ParamsGetIfcCircle): CurveObject {
    // embind's value_object reads every field, and an absent maxSag would
    // either be refused or reach native as NaN. 0 is the documented "no cap"
    // (legacy sampling), so callers that predate the field - every IFC
    // caller - need not know about it.
    const result = this.wasmModule.getIfcCircle(
        { ...parameters, maxSag: parameters.maxSag ?? 0 })
    return result
  }

  /**
   *
   * @param parameters
   * @return {CurveObject} - Native Curve Object
   */
  getAP214Circle(parameters: ParamsGetIfcCircle): CurveObject {
    // embind's value_object reads every field, and an absent maxSag would
    // either be refused or reach native as NaN. 0 is the documented "no cap"
    // (legacy sampling), so callers that predate the field - every IFC
    // caller - need not know about it.
    const result = this.wasmModule.getAP214Circle(
        { ...parameters, maxSag: parameters.maxSag ?? 0 })
    return result
  }

  /**
   *
   * @param parameters
   * @return {CurveObject} - Native Curve Object
   */
  getIfcLine(parameters: ParamsGetIfcLine): CurveObject {
    const result = this.wasmModule.getIfcLine(parameters)
    return result
  }

  /**
   * Get a B-Spline Curve
   *
   * @param parameters
   * @return {CurveObject} - The native curve object.
   */
  getBSplineCurve(parameters: ParamsGetBSplineCurve): CurveObject {
    const result = this.wasmModule.getBSplineCurve(parameters)
    return result
  }

  /**
   *
   * @param parameters - ParamsGetIfcIndexedPolyCurve parsed from data model
   * @return {CurveObject}
   */
  getIndexedPolyCurve(parameters: ParamsGetIfcIndexedPolyCurve): CurveObject {
    const result = this.wasmModule.getIndexedPolyCurve(parameters)
    return result
  }

  /**
   *
   * @param parameters - ParamsGetIfcIndexedPolyCurve parsed from data model
   * @return {CurveObject}
   */
    getIndexedPolyCurve3D(parameters: ParamsGetIfcIndexedPolyCurve3D): CurveObject {
      const result = this.wasmModule.getIndexedPolyCurve3D(parameters)
      return result
    }

  /**
   *
   * @param parameters ParamsGetCircleCurve parsed from data model
   * @return {CurveObject}
   */
  getCircleCurve(parameters: ParamsGetCircleCurve): CurveObject {
    const result = this.wasmModule.getCircleCurve(parameters)
    return result
  }

  /**
   *
   * @param parameters ParamsGetCirlceCurve parsed from data model
   * @return {CurveObject}
   */
  getCircleHoleCurve(parameters: ParamsGetCircleCurve): CurveObject {
    const result = this.wasmModule.getCircleHoleCurve(parameters)
    return result
  }

  /**
   *
   * @param parameters ParamsGetEllipseCurve parsed from data model
   * @return {CurveObject}
   */
  getEllipseCurve(parameters: ParamsGetEllipseCurve): CurveObject {
    const result = this.wasmModule.getEllipseCurve(parameters)
    return result
  }

  /**
   *
   * @param parameters ParamsCreateNativeIfcProfile parsed from data model
   * @return {ProfileObject}
   */
  createNativeIfcProfile(parameters: ParamsCreateNativeIfcProfile): ProfileObject {
    const result: ProfileObject = this.wasmModule.createNativeIfcProfile(parameters)
    return result
  }

  /**
   *
   * @param parameters ParamsCreateBound3D parsed from data model
   * @return {Bound3DObject}
   */
  createBound3D(parameters: ParamsCreateBound3D): Bound3DObject {
    const result = this.wasmModule.createBound3D(parameters)
    return result
  }

  /**
   * The optimised raw-array bound path, for point-list loops.
   *
   * This wrapper exists to make `closedByConstruction` a REQUIRED argument,
   * because nothing else in the stack will catch a caller that omits it:
   * embind does no arity check on a non-overloaded binding,
   * `_embind_register_bool` converts a missing argument to `false` silently,
   * and ConwayGeomWasm.d.ts types the module as `any`. A four-argument call
   * against the five-argument native function therefore builds clean, runs
   * clean, and silently drops closure - restoring the cold-start seam error
   * this parameter was added to fix, with no diagnostic anywhere.
   *
   * So callers must route through here rather than reaching for
   * `wasmModule.createSimpleBound3D` directly. See bldrs-ai/conway-geom#195.
   *
   * @param verticesArray pointer to the packed vertex array in wasm memory
   * @param length number of vertices in that array
   * @param orientation bound orientation; false reverses the point order
   * @param type 0 for an outer bound, 1 for an inner bound
   * @param closedByConstruction whether the entity this loop came from is
   *   topologically closed. This is a fact the CALLER holds and the native
   *   side cannot recover from a bare vertex array - a poly loop is closed and
   *   does not repeat its head. Passing `false` means "not stated", which
   *   leaves the bound on its cold start; it does not mean "measured open".
   * @return {Bound3DObject}
   */
  createSimpleBound3D(
      verticesArray: number,
      length: number,
      orientation: boolean,
      type: number,
      closedByConstruction: boolean): Bound3DObject {
    const result = this.wasmModule.createSimpleBound3D(
        verticesArray, length, orientation, type, closedByConstruction)
    return result
  }

  /**
   *
   * @param parameters ParamsGetHalfspaceSolid parsed from data model
   * @return {GeometryObject}
   */
  getHalfSpaceSolid(parameters: ParamsGetHalfspaceSolid): GeometryObject {
    const result = this.wasmModule.getHalfSpaceSolid(parameters)
    return result
  }

  /**
   * 
   * @param parameters 
   * @returns {GeometryObject}
   */
  getSweptDiskSolid(parameters: ParamsGetSweptDiskSolid): GeometryObject {
    const result = this.wasmModule.getSweptDiskSolid(parameters);
    return result;
  }
  /**
   * @param parameters The profile, directrix and reference direction.
   * @return {GeometryObject} The swept solid, in the directrix's frame.
   */
  getSweptAreaWithReference(parameters: ParamsGetSweptAreaWithReference): GeometryObject {
    const result = this.wasmModule.getSweptAreaWithReference(parameters);
    return result;
  }

  /**
   *
   * @param parameters ParamsGetRectangleProfileCurve parsed from data model
   * @return {CurveObject}
   */
  getRectangleProfileCurve(parameters: ParamsGetRectangleProfileCurve): CurveObject {
    const result = this.wasmModule.getRectangleProfileCurve(parameters)
    return result
  }

  /**
   *
   * @param parameters ParamsGetRectangleProfileCurve parsed from data model
   * @return {CurveObject}
   */
  getRectangleHollowProfileHole(parameters: ParamsGetRectangleProfileCurve): CurveObject {
    const result = this.wasmModule.getRectangleHollowProfileHole(parameters)
    return result
  }

  /**
   *
   * @param parameters
   * @return {GeometryObject}
   */
  getPolygonalBoundedHalfspace(parameters:ParamsGetPolygonalBoundedHalfspace):GeometryObject {
    const result = this.wasmModule.getPolygonalBoundedHalfspace(parameters)
    return result
  }

  /**
   *
   * @param parameters ParamsGetExtrudedAreaSolid parsed from data model
   * @return {GeometryObject}
   */
  getExtrudedAreaSolid(parameters: ParamsGetExtrudedAreaSolid): GeometryObject {
    const result = this.wasmModule.getExtrudedAreaSolid(parameters)
    return result
  }

    /**
   *
   * @param parameters ParamsGetRevolvedAreaSolid parsed from data model
   * @return {GeometryObject}
   */
  getRevolvedAreaSolid(parameters: ParamsGetRevolvedAreaSolid): GeometryObject {
    const result = this.wasmModule.getRevolvedAreaSolid(parameters)
    return result
  }

  /**
   * 
   * @param parameters ParamsGetBlock parsed from data model
   * @return {GeometryObject} - Native Geometry Object
   */
  getBlock(parameters:ParamsGetBlock):GeometryObject {
    const result = this.wasmModule.getBlock(parameters)
    return result
  }

  /**
   *
   * @param parameters
   * @return {GeometryObject}
   */
  getBooleanResult(parameters: ParamsGetBooleanResult): GeometryObject {
    const result = this.wasmModule.getBooleanResult(parameters)
    return result
  }

  /**
   *
   * @param parameters
   * @return {GeometryObject}
   */
  relVoidSubtract(parameters: ParamsRelVoidSubtract): GeometryObject {
    const result = this.wasmModule.relVoidSubtract(parameters)
    return result
  }

  /**
   * Convert geometry to gltf.
   *
   * @param mat1
   * @param mat2
   * @return {any} matrix result of the multiplication
   */
  multiplyNativeMatrices(mat1: NativeTransform4x4, mat2: NativeTransform4x4): NativeTransform4x4 {
    const result = this.wasmModule.multiplyNativeMatrices(mat1, mat2)
    return result
  }

  /**
   *
   * @param geometry Vector of native geometry collection objects
   * @param materials Vector of native materials indexed by geometry
   * @param isGlb  boolean if the output should be a single GLB file
   * @param outputDraco boolean should the output use Draco compression
   * @param fileUri string of base name for output files
   * @param geometryOffset The offset into the geometry vector to use to start
   * @return {ResultsGltf} boolean success + buffers + file uris
   */
  toGltf(
      geometry: StdVector<GeometryCollection>,
      materials: StdVector<MaterialObject>,
      isGlb: boolean,
      outputDraco: boolean,
      fileUri: string,
      geometryOffset: number = 0,
      geometryCount: number = geometry.size()):
    ResultsGltf {
    return this.wasmModule.geometryToGltf(
        geometry,
        materials,
        isGlb,
        outputDraco,
        fileUri,
        geometryOffset,
        geometryCount)
  }

  /**
   * Like toGltf, but the result stays native and its buffers are read through
   * zero-copy views (conway#833). The caller must `delete()` the result.
   *
   * @param geometry Vector of native geometry collection objects
   * @param materials Vector of native materials indexed by geometry
   * @param isGlb  boolean if the output should be a single GLB file
   * @param outputDraco boolean should the output use Draco compression
   * @param fileUri string of base name for output files
   * @param geometryOffset The offset into the geometry vector to use to start
   * @param geometryCount The number of geometry collections to write
   * @return {GltfOutput} the owned native result
   */
  toGltfOutput(
      geometry: StdVector<GeometryCollection>,
      materials: StdVector<MaterialObject>,
      isGlb: boolean,
      outputDraco: boolean,
      fileUri: string,
      geometryOffset: number = 0,
      geometryCount: number = geometry.size()):
    GltfOutput {
    return this.wasmModule.geometryToGltfOutput(
        geometry,
        materials,
        isGlb,
        outputDraco,
        fileUri,
        geometryOffset,
        geometryCount)
  }

  /**
   *
   * @param parameters - ParamsGetAxis2Placement2D structure
   * @return {any} - native Axis2Placement2D structure
   */
  getAxis1Placement3D(parameters: ParamsAxis1Placement3D): NativeTransform4x4 {
    return this.wasmModule.getAxis1Placement(parameters)
  }

  /**
   *
   * @param parameters - ParamsGetAxis2Placement2D structure
   * @return {any} - native Axis2Placement2D structure
   */
  getAxis2Placement2D(parameters: ParamsGetAxis2Placement2D): NativeTransform3x3 {
    return this.wasmModule.getAxis2Placement2D(parameters)
  }

  /**
   *
   * @param parameters - ParamsAxis2Placement3D structure
   * @return {any} - native Axis2Placement3D structure
   */
  getAxis2Placement3D(parameters: ParamsAxis2Placement3D): NativeTransform4x4 {
    return this.wasmModule.getAxis2Placement3D(parameters)
  }

  /**
   *
   * @param parameters - ParamsLocalPlacement structure
   * @return {any} = native LocalPlacement structure
   */
  getLocalPlacement(parameters: ParamsLocalPlacement): NativeTransform4x4 {
    return this.wasmModule.getLocalPlacement(parameters)
  }

  /**
   *
   * @return {any} identity matrix
   */
  getIdentityTransform(): NativeTransform4x4 {
    return this.wasmModule.getIdentityTransform()
  }

  /**
   *
   * @param geometry - Native Geometry Object
   * @return {string} - containing OBJ file contents
   */
  toObj(geometry: GeometryObject): string {
    return this.wasmModule.geometryToObj(geometry, 0)
  }

  /**
   * How many times a geometry whose canonical topology was released
   * (`releaseTopology`) was asked for it since the last reset, process-wide
   * (bldrs-ai/conway#818). Every such request also throws, but the throw
   * reaches JS as a native wasm exception whose message is unreadable and
   * that conway's item catches log generically; this count is what a
   * consumer that opted into releases checks after its walk.
   *
   * @return {number} The count, or 0 on an engine without the counter.
   */
  releasedTopologyViolations(): number {
    return this.wasmModule?.getReleasedTopologyViolations?.() ?? 0
  }

  /**
   * Zero {@link releasedTopologyViolations}, at the start of a walk.
   */
  resetReleasedTopologyViolations(): void {
    this.wasmModule?.resetReleasedTopologyViolations?.()
  }

  /**
   * Frees the geometry processor
   */
  destroy() {
    this.wasmModule.freeGeometryProcessor()
    this.initialized = false
  }
}
