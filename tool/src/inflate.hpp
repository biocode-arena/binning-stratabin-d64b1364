#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace stratabin {

// Inflate a single raw RFC 1951 DEFLATE stream (no zlib/gzip header or trailer).
// Appends decompressed bytes to `out` (caller may reserve expected size).
// Returns true on success; returns false on malformed or truncated input or if
// output would exceed `max_out`.
bool inflate_deflate(const uint8_t* src, size_t src_len,
                     std::vector<uint8_t>& out, size_t max_out = (1u << 24));

// Read next raw BGZF block from FILE*.
// Returns:
//   1 = block read into `cdata` (compressed payload), `expected_isize` set
//   0 = clean EOF
//  -1 = not BGZF or read/format error
struct BgzfBlock {
    std::vector<uint8_t> cdata;
    uint32_t expected_isize = 0;
    uint32_t expected_crc = 0;
    bool has_bsize = false;
};

int read_bgzf_block(void* fp_void, BgzfBlock& blk);

// Decompress a BgzfBlock into `out` (clears `out` first).
bool decompress_bgzf_block(const BgzfBlock& blk, std::vector<uint8_t>& out);

} // namespace stratabin
