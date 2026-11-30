/*
 * Pinning tests for operations/glb_buffer.h — the block-backed buffer and GLB
 * assembly that replaced GLBResourceWriter::Flush in
 * ConwayGeometryProcessor::GeometryToGltf (bldrs-ai/conway#807).
 *
 * The claim the change rests on is that every exported GLB is byte-identical
 * to the one Flush produced, so the central test drives the REAL glTF SDK
 * writer twice over the same writes: once the old way (a std::stringstream
 * temp buffer, then Flush into an ostringstream) and once the new way (a
 * BlockStream temp buffer, then AssembleGlb), and compares the bytes. It does
 * that for payloads that end on and off the 4-byte boundary, for an empty BIN
 * chunk, for a manifest that needs padding, and for a BIN spread over several
 * blocks — the case the bad_alloc was about.
 *
 * Built by test/run_native_tests.sh together with the three glTF SDK sources
 * the writer needs (ResourceWriter, GLTFResourceWriter, GLBResourceWriter);
 * nothing else is linked.
 */
#include "conway_geometry/operations/glb_buffer.h"

#include <GLTFSDK/Constants.h>
#include <GLTFSDK/GLBResourceWriter.h>
#include <GLTFSDK/IStreamWriter.h>

#include <cstdio>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

int failures = 0;

void check( bool condition, const std::string& what ) {

  if ( condition ) {
    printf( "  ok    %s\n", what.c_str() );
    return;
  }

  printf( "  FAIL  %s\n", what.c_str() );
  ++failures;
}

using conway::geometry::AssembleGlb;
using conway::geometry::BlockStream;
using conway::geometry::BlockStreambuf;
using conway::geometry::DrainToVector;

/** Hands out one ostringstream per uri, like the old StreamWriter did. */
class StringStreamWriter : public Microsoft::glTF::IStreamWriter {
 public:

  std::shared_ptr< std::ostream > GetOutputStream( const std::string& ) const override {

    return std::make_shared< std::ostringstream >();
  }
};

/** Deterministic, non-repeating-ish bytes so a misplaced block shows. */
std::vector< uint8_t > pattern( size_t count, uint32_t seed ) {

  std::vector< uint8_t > bytes( count );

  uint32_t state = seed * 2654435761u + 1u;

  for ( uint8_t& byte : bytes ) {

    state = state * 1664525u + 1013904223u;
    byte  = static_cast< uint8_t >( state >> 24 );
  }

  return bytes;
}

/**
 * Write `views` through a GLBResourceWriter whose temp buffer is `temp`, the
 * way BufferBuilder does: consecutive buffer views, each at the next offset
 * rounded up to `alignment`, so the writer pads forward itself between them.
 */
void writeViews(
    Microsoft::glTF::GLBResourceWriter& writer,
    const std::vector< std::vector< uint8_t > >& views,
    size_t alignment ) {

  size_t offset = 0;

  for ( const std::vector< uint8_t >& view : views ) {

    offset = ( offset + alignment - 1 ) / alignment * alignment;

    Microsoft::glTF::BufferView bufferView;

    bufferView.bufferId   = Microsoft::glTF::GLB_BUFFER_ID;
    bufferView.byteOffset = offset;
    bufferView.byteLength = view.size();

    writer.Write( bufferView, view.data() );

    offset += view.size();
  }
}

/** The GLB as the writer used to produce it: stringstream + Flush. */
std::vector< uint8_t > viaFlush(
    const std::string& manifest,
    const std::vector< std::vector< uint8_t > >& views,
    size_t alignment ) {

  auto streamWriter = std::make_shared< StringStreamWriter >();

  Microsoft::glTF::GLBResourceWriter writer(
      streamWriter, std::make_unique< std::stringstream >() );

  writeViews( writer, views, alignment );

  const std::string uri = "out.glb";

  writer.Flush( manifest, uri );

  std::shared_ptr< std::ostream > out = writer.GetOutputBuffer( uri );
  const std::string bytes = static_cast< std::ostringstream* >( out.get() )->str();

  return std::vector< uint8_t >( bytes.begin(), bytes.end() );
}

/** The GLB as the writer produces it now: BlockStream + AssembleGlb. */
std::vector< uint8_t > viaAssemble(
    const std::string& manifest,
    const std::vector< std::vector< uint8_t > >& views,
    size_t alignment,
    size_t* binarySizeBeforeDrain = nullptr,
    size_t* binarySizeAfterDrain = nullptr ) {

  auto streamWriter = std::make_shared< StringStreamWriter >();
  auto binary       = std::make_unique< BlockStream >();

  BlockStream* binaryStream = binary.get();

  Microsoft::glTF::GLBResourceWriter writer( streamWriter, std::move( binary ) );

  writeViews( writer, views, alignment );

  if ( binarySizeBeforeDrain != nullptr ) {
    *binarySizeBeforeDrain = binaryStream->buffer().size();
  }

  std::vector< uint8_t > glb = AssembleGlb( manifest, binaryStream->buffer() );

  if ( binarySizeAfterDrain != nullptr ) {
    *binarySizeAfterDrain = binaryStream->buffer().size();
  }

  return glb;
}

void testMatchesFlush(
    const std::string& name,
    const std::string& manifest,
    const std::vector< std::vector< uint8_t > >& views,
    size_t alignment ) {

  const std::vector< uint8_t > expected = viaFlush( manifest, views, alignment );
  const std::vector< uint8_t > actual   = viaAssemble( manifest, views, alignment );

  check( expected.size() == actual.size(),
         name + ": same length as Flush (" + std::to_string( expected.size() ) +
         " vs " + std::to_string( actual.size() ) + ")" );
  check( expected == actual, name + ": byte-identical to Flush" );
  check( actual.size() % 4 == 0, name + ": total length is 4-byte aligned" );
}

void testFlushEquivalence() {

  printf( "AssembleGlb is byte-identical to GLBResourceWriter::Flush\n" );

  const std::string alignedManifest   = "{\"asset\":{\"version\":\"2.0\"}} ";
  const std::string unalignedManifest = "{\"asset\":{\"version\":\"2.0\"}}";

  check( alignedManifest.size() % 4 == 0 && unalignedManifest.size() % 4 != 0,
         "fixture: one manifest needs JSON padding and one does not" );

  testMatchesFlush( "empty BIN", unalignedManifest, {}, 4 );
  testMatchesFlush( "aligned BIN, aligned JSON", alignedManifest, { pattern( 96, 1 ) }, 4 );
  testMatchesFlush( "unaligned BIN tail", unalignedManifest,
                    { pattern( 6, 2 ), pattern( 7, 3 ) }, 4 );
  testMatchesFlush( "views padded forward between them", unalignedManifest,
                    { pattern( 2, 4 ), pattern( 12, 5 ), pattern( 3, 6 ) }, 4 );

  // Large enough to span several blocks — the case conway#807 was about —
  // with view sizes that straddle block boundaries rather than land on them.
  std::vector< std::vector< uint8_t > > large;
  size_t total = 0;

  for ( uint32_t seed = 10; total < 3 * BlockStreambuf::MAX_BLOCK_SIZE; ++seed ) {

    large.push_back( pattern( 1000003 + seed * 7, seed ) );
    total += large.back().size();
  }

  testMatchesFlush( "multi-block BIN (" + std::to_string( total >> 20 ) + " MB)",
                    unalignedManifest, large, 4 );
}

void testDrainFreesAndEmpties() {

  printf( "draining leaves the buffer empty and reusable\n" );

  const std::vector< std::vector< uint8_t > > views = {
      pattern( BlockStreambuf::MIN_BLOCK_SIZE * 3 + 5, 20 ) };

  size_t before = 0;
  size_t after  = 1;

  viaAssemble( "{}", views, 4, &before, &after );

  check( before == views[ 0 ].size(), "size() counts every byte written across blocks" );
  check( after == 0, "AssembleGlb drains the BIN buffer" );

  BlockStream stream;

  check( stream.buffer().size() == 0, "a fresh buffer (no put area yet) has size 0" );
  check( DrainToVector( stream.buffer() ).empty(), "and drains to nothing" );
  check( stream.buffer().size() == 0, "and still has size 0 after that drain" );

  const std::vector< uint8_t > first = pattern( 100, 21 );

  stream.write( reinterpret_cast< const char* >( first.data() ),
                static_cast< std::streamsize >( first.size() ) );

  check( DrainToVector( stream.buffer() ) == first, "DrainToVector returns the bytes" );
  check( stream.buffer().size() == 0, "and leaves the buffer empty" );

  const std::vector< uint8_t > second = pattern( BlockStreambuf::MIN_BLOCK_SIZE + 1, 22 );

  stream.write( reinterpret_cast< const char* >( second.data() ),
                static_cast< std::streamsize >( second.size() ) );

  check( DrainToVector( stream.buffer() ) == second,
         "a drained buffer accepts new writes from empty" );
}

void testSingleCharacterWrites() {

  printf( "put() through overflow matches write() through xsputn\n" );

  const std::vector< uint8_t > bytes = pattern( BlockStreambuf::MIN_BLOCK_SIZE * 2 + 17, 30 );

  BlockStream byCharacter;

  for ( uint8_t byte : bytes ) {
    byCharacter.put( static_cast< char >( byte ) );
  }

  check( byCharacter.good(), "stream stays good across block boundaries" );
  check( byCharacter.buffer().size() == bytes.size(), "size() after per-character writes" );
  check( DrainToVector( byCharacter.buffer() ) == bytes, "per-character bytes round-trip" );
}

}  // namespace

int main() {

  testFlushEquivalence();
  testDrainFreesAndEmpties();
  testSingleCharacterWrites();

  if ( failures > 0 ) {
    printf( "%d failure(s)\n", failures );
    return 1;
  }

  printf( "all passed\n" );
  return 0;
}
