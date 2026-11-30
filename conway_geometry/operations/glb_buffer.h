#pragma once

/*
 * Block-backed output streams and the GLB container assembly for
 * ConwayGeometryProcessor::GeometryToGltf (bldrs-ai/conway#807).
 *
 * Why this exists: the writer used to hold a large model's uncompressed glTF
 * binary in up to seven copies at once on a 4 GB wasm heap, and a big enough
 * chunk (D3D224's, conway#807; and #792's model) died in `std::bad_alloc`
 * while its Draco twin, roughly a tenth the size, fit:
 *
 *   1. the BIN chunk in GLBResourceWriter's temp `std::stringstream`, whose
 *      doubling growth briefly holds the old and the new capacity together;
 *   2. GLBResourceWriter::Flush copying header + JSON + BIN into a second
 *      `std::ostringstream` (the StreamWriter's), doubling again;
 *   3. `ostringstream::str()` copying that out to a `std::string`;
 *   4. the `std::string` copied into a `std::vector<uint8_t>`;
 *   5. that vector copied again by `results.buffers.push_back`;
 *
 * all live together, plus (6) embind copying `results.buffers` once more on
 * the way to JS, which conway-api.cpp's `buffers` getter now moves instead.
 *
 * Here the binary goes into a list of blocks that grow geometrically up to a
 * cap, so there is never a doubling reallocation of the whole thing, and the
 * output vector is assembled by copying the blocks in and freeing each one as
 * it is consumed. The peak for one GLB is its own size plus one block,
 * instead of several times its size.
 *
 * The layout written by AssembleGlb is byte-for-byte the one
 * Microsoft::glTF::GLBResourceWriter::Flush writes (glTF 2.0 §4.4 "Binary glTF
 * Layout"): the 12-byte header, the JSON chunk padded with spaces to 4 bytes,
 * then the BIN chunk header and contents padded with zeros. Flush writes the
 * BIN chunk header even when the chunk is empty, and so does this. That
 * equivalence is what keeps every exported GLB identical, so it is pinned by
 * test/glb_buffer_test.cpp.
 *
 * Header-only and free of glTF SDK types so that test can build it with a
 * plain compiler and no linking.
 */

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <istream>
#include <memory>
#include <streambuf>
#include <string>
#include <vector>

namespace conway::geometry {

/**
 * An append-only streambuf over a list of heap blocks.
 *
 * Blocks start small, so a small model's export doesn't allocate a large
 * block, and double up to MAX_BLOCK_SIZE, so the slack at the tail of a large
 * one is bounded by a single block rather than by the whole buffer.
 *
 * Only output is supported. The glTF SDK's resource writers only ever append
 * to a buffer stream (ResourceWriter::WriteImpl tracks offsets itself and pads
 * forward by writing zeros, it never seeks), and GLBResourceWriter::Flush, the
 * one place the SDK reads its temp stream back, is not called on a stream of
 * this type: GeometryToGltf assembles the container with AssembleGlb instead.
 */
class BlockStreambuf : public std::streambuf {
 public:

  static constexpr size_t MIN_BLOCK_SIZE = size_t( 64 ) << 10;
  static constexpr size_t MAX_BLOCK_SIZE = size_t( 16 ) << 20;

  BlockStreambuf() = default;

  BlockStreambuf( const BlockStreambuf& ) = delete;
  BlockStreambuf& operator=( const BlockStreambuf& ) = delete;

  /** Total bytes written so far. */
  size_t size() const {

    // No put area before the first byte, and none again after drainInto():
    // both pointers are null then. Their difference would be 0 in C++, but
    // say so rather than lean on that ([expr.add]).
    if ( pbase() == nullptr ) {
      return completedBytes_;
    }

    return completedBytes_ + static_cast< size_t >( pptr() - pbase() );
  }

  /**
   * Append every byte written so far to `destination`, freeing each block
   * as soon as it has been copied, and leave this buffer empty.
   *
   * The caller should reserve `destination` first: then the peak is the
   * destination plus one block, which is the whole point of the class.
   */
  void drainInto( std::vector< uint8_t >& destination ) {

    sealCurrentBlock();

    for ( Block& block : blocks_ ) {

      const uint8_t* bytes = reinterpret_cast< const uint8_t* >( block.data.get() );

      destination.insert( destination.end(), bytes, bytes + block.used );
      block.data.reset();
    }

    blocks_.clear();
    completedBytes_ = 0;
    setp( nullptr, nullptr );
  }

 protected:

  int_type overflow( int_type character ) override {

    if ( traits_type::eq_int_type( character, traits_type::eof() ) ) {
      return traits_type::not_eof( character );
    }

    sealCurrentBlock();
    openBlock();

    *pptr() = traits_type::to_char_type( character );
    pbump( 1 );

    return character;
  }

  std::streamsize xsputn( const char* source, std::streamsize count ) override {

    std::streamsize written = 0;

    while ( written < count ) {

      if ( pptr() == epptr() ) {

        sealCurrentBlock();
        openBlock();
      }

      const std::streamsize room =
          static_cast< std::streamsize >( epptr() - pptr() );
      const std::streamsize take = std::min( room, count - written );

      std::memcpy( pptr(), source + written, static_cast< size_t >( take ) );

      // pbump takes an int; `take` is at most one block, well inside it.
      pbump( static_cast< int >( take ) );
      written += take;
    }

    return written;
  }

 private:

  struct Block {
    std::unique_ptr< char[] > data;
    size_t used = 0;
  };

  /** Record how much of the open block was written. */
  void sealCurrentBlock() {

    if ( !blocks_.empty() && pbase() != nullptr ) {

      Block& current = blocks_.back();

      const size_t used = static_cast< size_t >( pptr() - pbase() );

      completedBytes_ += used - current.used;
      current.used     = used;
    }
  }

  void openBlock() {

    const size_t blockSize =
        blocks_.empty() ? MIN_BLOCK_SIZE : std::min( nextBlockSize_, MAX_BLOCK_SIZE );

    nextBlockSize_ = std::min( blockSize * 2, MAX_BLOCK_SIZE );

    blocks_.push_back( Block{ std::make_unique< char[] >( blockSize ), 0 } );

    char* begin = blocks_.back().data.get();

    setp( begin, begin + blockSize );
  }

  std::vector< Block > blocks_;
  size_t completedBytes_ = 0;
  size_t nextBlockSize_  = MIN_BLOCK_SIZE;
};

/**
 * A std::iostream over a BlockStreambuf.
 *
 * An iostream rather than an ostream only because GLBResourceWriter's
 * constructor takes its temp buffer as `std::unique_ptr<std::iostream>`;
 * reading it back is not supported (see BlockStreambuf).
 */
class BlockStream : public std::iostream {
 public:

  BlockStream() : std::iostream( nullptr ) {

    rdbuf( &buffer_ );
  }

  BlockStreambuf& buffer() { return buffer_; }

 private:

  BlockStreambuf buffer_;
};

namespace glb_detail {

constexpr uint32_t CHUNK_ALIGNMENT = 4;

inline uint32_t padding( size_t byteLength ) {

  const size_t remainder = byteLength % CHUNK_ALIGNMENT;

  return remainder ? static_cast< uint32_t >( CHUNK_ALIGNMENT - remainder ) : 0U;
}

inline void appendUint32( std::vector< uint8_t >& destination, uint32_t value ) {

  // GLB is little-endian, and so is wasm (and every host the native tests
  // run on), so this is the byte order StreamUtils::WriteBinary produces.
  const uint8_t* bytes = reinterpret_cast< const uint8_t* >( &value );

  destination.insert( destination.end(), bytes, bytes + sizeof( value ) );
}

inline void appendBytes( std::vector< uint8_t >& destination, const char* bytes, size_t count ) {

  const uint8_t* begin = reinterpret_cast< const uint8_t* >( bytes );

  destination.insert( destination.end(), begin, begin + count );
}

}  // namespace glb_detail

/**
 * The complete GLB for `manifest` with `binary` as its BIN chunk, in exactly
 * the layout GLBResourceWriter::Flush writes. `binary` is drained (left empty)
 * block by block as it is copied, and the result is allocated once at its
 * final size.
 */
inline std::vector< uint8_t > AssembleGlb(
    const std::string& manifest,
    BlockStreambuf& binary ) {

  using namespace glb_detail;

  // GLB 2.0 header and chunk constants, the same values as the glTF SDK's
  // GLB_HEADER_MAGIC_STRING, GLB_HEADER_VERSION_2 and GLB_CHUNK_TYPE_*.
  static constexpr char     MAGIC[ 4 ]      = { 'g', 'l', 'T', 'F' };
  static constexpr uint32_t VERSION         = 2;
  static constexpr char     JSON_TYPE[ 4 ]  = { 'J', 'S', 'O', 'N' };
  static constexpr char     BIN_TYPE[ 4 ]   = { 'B', 'I', 'N', '\0' };
  static constexpr uint32_t HEADER_BYTES    = 12;
  static constexpr uint32_t CHUNK_HEADER    = 8;

  const uint32_t jsonPadding = padding( manifest.size() );
  const uint32_t jsonLength  = static_cast< uint32_t >( manifest.size() ) + jsonPadding;

  const size_t   binarySize    = binary.size();
  const uint32_t binaryPadding = padding( binarySize );
  const uint32_t binaryLength  = static_cast< uint32_t >( binarySize ) + binaryPadding;

  const uint32_t totalLength =
      HEADER_BYTES + CHUNK_HEADER + jsonLength + CHUNK_HEADER + binaryLength;

  std::vector< uint8_t > glb;

  glb.reserve( totalLength );

  appendBytes( glb, MAGIC, sizeof( MAGIC ) );
  appendUint32( glb, VERSION );
  appendUint32( glb, totalLength );

  appendUint32( glb, jsonLength );
  appendBytes( glb, JSON_TYPE, sizeof( JSON_TYPE ) );
  appendBytes( glb, manifest.data(), manifest.size() );
  glb.insert( glb.end(), jsonPadding, static_cast< uint8_t >( ' ' ) );

  appendUint32( glb, binaryLength );
  appendBytes( glb, BIN_TYPE, sizeof( BIN_TYPE ) );
  binary.drainInto( glb );
  glb.insert( glb.end(), binaryPadding, static_cast< uint8_t >( 0 ) );

  return glb;
}

/** `buffer`'s bytes as one vector, draining it block by block. */
inline std::vector< uint8_t > DrainToVector( BlockStreambuf& buffer ) {

  std::vector< uint8_t > result;

  result.reserve( buffer.size() );
  buffer.drainInto( result );

  return result;
}

}  // namespace conway::geometry
