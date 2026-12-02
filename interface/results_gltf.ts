import { Deletable } from './deletable'
import { StdVector } from './std_vector'


/** Results from gltf  */
export interface ResultsGltfBase {
  success: boolean
  bufferUris?: StdVector< string >
  buffers?: StdVector< StdVector< number > >
}

export interface ResultsGltfSuccess extends ResultsGltfBase {
  success: true
  bufferUris: StdVector< string >
  buffers: StdVector< StdVector< number > >
}

export interface ResultsGltfFailure extends ResultsGltfBase {
  success: false
  bufferUris: undefined
  buffers: undefined
}

export type ResultsGltf = ResultsGltfSuccess | ResultsGltfFailure


/**
 * A glTF / GLB export held natively, read through zero-copy views
 * (bldrs-ai/conway#833). Unlike `ResultsGltf`, reading a buffer does not copy
 * it: `ResultsGltf.buffers` is a value_object field, copied on read, and its
 * `get` copies the buffer again.
 *
 * `bytes(i)` views wasm memory directly. It is valid until `delete()`, and
 * until wasm memory next grows, which detaches the view's ArrayBuffer — so
 * use it before calling back into wasm.
 */
export interface GltfOutput extends Deletable {
  success(): boolean
  /** Number of buffers, which equals the number of uris. */
  size(): number
  uri(index: number): string
  byteLength(index: number): number
  bytes(index: number): Uint8Array
}
