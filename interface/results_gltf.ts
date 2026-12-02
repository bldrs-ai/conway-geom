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
 * `get` copies the buffer twice more.
 *
 * `bytes(i)` views wasm memory directly, and misuse fails silently:
 * - Single-threaded build: wasm memory growth detaches the view (byteLength
 *   0), and `fs.writeFileSync` writes an empty file without throwing.
 *   `uri(i)` can grow memory; `bytes`, `byteLength`, `size` and `success`
 *   cannot. Read `byteLength(i)` and `uri(i)` first, then `bytes(i)`, check
 *   the view's length, and write it before calling back into wasm.
 * - pthread build: the view survives growth, but after `delete()` it points
 *   at freed memory that may be reused.
 *
 * An index outside [0, size()) throws a RangeError.
 */
export interface GltfOutput extends Deletable {
  success(): boolean
  /** Number of buffers; equals the number of uris only when `success()`. */
  size(): number
  uri(index: number): string
  byteLength(index: number): number
  bytes(index: number): Uint8Array
}
