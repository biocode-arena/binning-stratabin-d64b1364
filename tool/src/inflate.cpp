#include "inflate.hpp"

#include <algorithm>
#include <cstdio>
#include <cstring>

namespace stratabin {

namespace {

struct BitReader {
    const uint8_t* data;
    size_t size;
    size_t pos = 0;
    uint64_t buf = 0;
    int cnt = 0;

    BitReader(const uint8_t* d, size_t s) : data(d), size(s) {}

    inline void refill() {
        while (cnt <= 56 && pos < size) {
            buf |= static_cast<uint64_t>(data[pos++]) << cnt;
            cnt += 8;
        }
    }

    inline bool need(int n) {
        if (cnt < n) refill();
        return cnt >= n;
    }

    inline uint32_t peek(int n) {
        if (cnt < n) refill();
        return static_cast<uint32_t>(buf & ((1ULL << n) - 1ULL));
    }

    inline void drop(int n) {
        buf >>= n;
        cnt -= n;
    }

    inline bool read_bits(int n, uint32_t& out) {
        if (n == 0) { out = 0; return true; }
        if (!need(n)) return false;
        out = static_cast<uint32_t>(buf & ((1ULL << n) - 1ULL));
        buf >>= n;
        cnt -= n;
        return true;
    }

    inline void align_byte() {
        int rem = cnt & 7;
        if (rem) drop(rem);
    }

    inline bool read_bytes(uint8_t* dst, size_t n) {
        align_byte();
        size_t i = 0;
        while (i < n && cnt >= 8) {
            dst[i++] = static_cast<uint8_t>(buf & 0xffu);
            buf >>= 8;
            cnt -= 8;
        }
        size_t left = n - i;
        if (pos + left > size) return false;
        if (left > 0) {
            std::memcpy(dst + i, data + pos, left);
            pos += left;
        }
        return true;
    }
};

constexpr int FAST_BITS = 9;
constexpr int FAST_SIZE = 1 << FAST_BITS;
constexpr int MAX_BITS = 15;

struct HuffTable {
    // Fast lookup: low 16 bits = symbol, upper 16 bits = bit length (0 = invalid / overflow)
    uint32_t fast[FAST_SIZE]{};
    // Canonical slow decoding
    int count[MAX_BITS + 1]{};
    int offset[MAX_BITS + 1]{};
    int symbols[320]{};
    int n_syms = 0;
    int max_len = 0;

    bool build(const uint8_t* lengths, int num) {
        std::memset(count, 0, sizeof(count));
        std::memset(fast, 0, sizeof(fast));
        n_syms = num;
        max_len = 0;

        for (int i = 0; i < num; ++i) {
            if (lengths[i] > MAX_BITS) return false;
            ++count[lengths[i]];
            if (lengths[i] > max_len) max_len = lengths[i];
        }
        if (max_len == 0) return true; // all zero (permitted for unused dist table)

        // Check oversubscribed tree
        int left = 1;
        for (int len = 1; len <= MAX_BITS; ++len) {
            left <<= 1;
            left -= count[len];
            if (left < 0) return false;
        }

        // Compute canonical offsets
        offset[1] = 0;
        for (int len = 1; len < MAX_BITS; ++len) {
            offset[len + 1] = offset[len] + count[len];
        }

        // Assign canonical MSB-first codes and fill bit-reversed fast table
        int next_code[MAX_BITS + 1];
        int code = 0;
        for (int len = 1; len <= MAX_BITS; ++len) {
            code = (code + count[len - 1]) << 1;
            next_code[len] = code;
        }
        // Fix offset copy for filling symbols
        int fill_off[MAX_BITS + 1];
        std::memcpy(fill_off, offset, sizeof(fill_off));

        auto bit_reverse = [](uint32_t x, int bits) {
            uint32_t r = 0;
            for (int i = 0; i < bits; ++i) {
                r = (r << 1) | (x & 1u);
                x >>= 1;
            }
            return r;
        };

        for (int sym = 0; sym < num; ++sym) {
            int len = lengths[sym];
            if (len == 0) continue;
            symbols[fill_off[len]++] = sym;
            uint32_t c = static_cast<uint32_t>(next_code[len]++);
            if (len <= FAST_BITS) {
                uint32_t rev = bit_reverse(c, len);
                uint32_t step = 1u << len;
                uint32_t entry = (static_cast<uint32_t>(len) << 16) | static_cast<uint32_t>(sym);
                for (uint32_t idx = rev; idx < FAST_SIZE; idx += step) {
                    fast[idx] = entry;
                }
            }
        }
        return true;
    }

    inline bool decode(BitReader& br, int& sym_out) const {
        if (max_len == 0) return false;
        br.refill();
        if (br.cnt <= 0) return false;
        uint32_t entry = fast[br.buf & (FAST_SIZE - 1)];
        if (entry != 0) {
            int len = static_cast<int>(entry >> 16);
            if (br.cnt < len) return false;
            br.drop(len);
            sym_out = static_cast<int>(entry & 0xffffu);
            return true;
        }
        // Slow canonical MSB-first path for lengths > FAST_BITS
        int code = 0;
        int first = 0;
        int index = 0;
        for (int len = 1; len <= max_len; ++len) {
            uint32_t bit = 0;
            if (!br.read_bits(1, bit)) return false;
            code |= static_cast<int>(bit);
            int c = count[len];
            if (code - c < first) {
                sym_out = symbols[index + (code - first)];
                return true;
            }
            index += c;
            first = (first + c) << 1;
            code <<= 1;
        }
        return false;
    }
};

static inline void build_fixed_tables(HuffTable& ll, HuffTable& dt) {
    uint8_t ll_len[288];
    for (int i = 0; i <= 143; ++i) ll_len[i] = 8;
    for (int i = 144; i <= 255; ++i) ll_len[i] = 9;
    for (int i = 256; i <= 279; ++i) ll_len[i] = 7;
    for (int i = 280; i <= 287; ++i) ll_len[i] = 8;
    uint8_t dt_len[32];
    for (int i = 0; i < 32; ++i) dt_len[i] = 5;
    ll.build(ll_len, 288);
    dt.build(dt_len, 32);
}

static const uint16_t kLenBase[29] = {
    3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31,
    35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258
};
static const uint8_t kLenExtra[29] = {
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2,
    3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0
};
static const uint16_t kDistBase[30] = {
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193,
    257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577
};
static const uint8_t kDistExtra[30] = {
    0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6,
    7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13
};
static const uint8_t kClOrder[19] = {
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15
};

static inline uint32_t read_u16_le(const uint8_t* p) {
    return static_cast<uint32_t>(p[0]) | (static_cast<uint32_t>(p[1]) << 8);
}

static inline uint32_t read_u32_le(const uint8_t* p) {
    return static_cast<uint32_t>(p[0]) |
           (static_cast<uint32_t>(p[1]) << 8) |
           (static_cast<uint32_t>(p[2]) << 16) |
           (static_cast<uint32_t>(p[3]) << 24);
}

} // namespace

bool inflate_deflate(const uint8_t* src, size_t src_len,
                     std::vector<uint8_t>& out, size_t max_out) {
    BitReader br(src, src_len);
    static HuffTable fixed_ll, fixed_dt;
    static const bool fixed_init = [&]() {
        build_fixed_tables(fixed_ll, fixed_dt);
        return true;
    }();
    (void)fixed_init;

    HuffTable dyn_ll, dyn_dt, cl_tbl;
    uint32_t bfinal = 0;
    do {
        uint32_t btype = 0;
        if (!br.read_bits(1, bfinal) || !br.read_bits(2, btype)) return false;

        if (btype == 0) {
            uint8_t hdr[4];
            if (!br.read_bytes(hdr, 4)) return false;
            uint32_t len = read_u16_le(hdr);
            uint32_t nlen = read_u16_le(hdr + 2);
            if ((len ^ nlen) != 0xffffu) return false;
            if (out.size() + len > max_out) return false;
            size_t old_sz = out.size();
            out.resize(old_sz + len);
            if (!br.read_bytes(out.data() + old_sz, len)) return false;
        } else if (btype == 1 || btype == 2) {
            const HuffTable* ll = &fixed_ll;
            const HuffTable* dt = &fixed_dt;
            if (btype == 2) {
                uint32_t hlit_r = 0, hdist_r = 0, hclen_r = 0;
                if (!br.read_bits(5, hlit_r) || !br.read_bits(5, hdist_r) || !br.read_bits(4, hclen_r)) {
                    return false;
                }
                int hlit = static_cast<int>(hlit_r) + 257;
                int hdist = static_cast<int>(hdist_r) + 1;
                int hclen = static_cast<int>(hclen_r) + 4;
                if (hlit > 286 || hdist > 30) return false;

                uint8_t cl_len[19]{};
                for (int i = 0; i < hclen; ++i) {
                    uint32_t v = 0;
                    if (!br.read_bits(3, v)) return false;
                    cl_len[kClOrder[i]] = static_cast<uint8_t>(v);
                }
                if (!cl_tbl.build(cl_len, 19)) return false;

                int total = hlit + hdist;
                uint8_t all_len[320]{};
                int idx = 0;
                while (idx < total) {
                    int sym = 0;
                    if (!cl_tbl.decode(br, sym)) return false;
                    if (sym < 16) {
                        all_len[idx++] = static_cast<uint8_t>(sym);
                    } else if (sym == 16) {
                        if (idx == 0) return false;
                        uint32_t rep = 0;
                        if (!br.read_bits(2, rep)) return false;
                        int cnt = 3 + static_cast<int>(rep);
                        if (idx + cnt > total) return false;
                        uint8_t prev = all_len[idx - 1];
                        for (int k = 0; k < cnt; ++k) all_len[idx++] = prev;
                    } else if (sym == 17) {
                        uint32_t rep = 0;
                        if (!br.read_bits(3, rep)) return false;
                        int cnt = 3 + static_cast<int>(rep);
                        if (idx + cnt > total) return false;
                        for (int k = 0; k < cnt; ++k) all_len[idx++] = 0;
                    } else if (sym == 18) {
                        uint32_t rep = 0;
                        if (!br.read_bits(7, rep)) return false;
                        int cnt = 11 + static_cast<int>(rep);
                        if (idx + cnt > total) return false;
                        for (int k = 0; k < cnt; ++k) all_len[idx++] = 0;
                    } else {
                        return false;
                    }
                }
                if (all_len[256] == 0) return false;
                if (!dyn_ll.build(all_len, hlit)) return false;
                if (!dyn_dt.build(all_len + hlit, hdist)) return false;
                ll = &dyn_ll;
                dt = &dyn_dt;
            }

            // Decode symbols until end-of-block (256)
            for (;;) {
                int sym = 0;
                if (!ll->decode(br, sym)) return false;
                if (sym < 256) {
                    if (out.size() >= max_out) return false;
                    out.push_back(static_cast<uint8_t>(sym));
                } else if (sym == 256) {
                    break;
                } else {
                    int li = sym - 257;
                    if (li < 0 || li >= 29) return false;
                    uint32_t extra = 0;
                    if (!br.read_bits(kLenExtra[li], extra)) return false;
                    size_t match_len = kLenBase[li] + extra;

                    int dsym = 0;
                    if (!dt->decode(br, dsym)) return false;
                    if (dsym < 0 || dsym >= 30) return false;
                    uint32_t dextra = 0;
                    if (!br.read_bits(kDistExtra[dsym], dextra)) return false;
                    size_t dist = kDistBase[dsym] + dextra;

                    if (dist == 0 || dist > out.size()) return false;
                    if (out.size() + match_len > max_out) return false;

                    size_t old_sz = out.size();
                    out.resize(old_sz + match_len);
                    uint8_t* dst = out.data() + old_sz;
                    const uint8_t* src_m = dst - dist;
                    if (dist >= match_len) {
                        std::memcpy(dst, src_m, match_len);
                    } else {
                        for (size_t k = 0; k < match_len; ++k) dst[k] = src_m[k];
                    }
                }
            }
        } else {
            return false;
        }
    } while (!bfinal);

    return true;
}

int read_bgzf_block(void* fp_void, BgzfBlock& blk) {
    FILE* fp = static_cast<FILE*>(fp_void);
    uint8_t hdr[12];
    size_t n = std::fread(hdr, 1, 12, fp);
    if (n == 0) return 0;
    if (n != 12) return -1;
    if (hdr[0] != 31 || hdr[1] != 139 || hdr[2] != 8) return -1;
    uint8_t flg = hdr[3];
    if ((flg & 0x04u) == 0) return -1; // BGZF requires FEXTRA
    uint32_t xlen = read_u16_le(hdr + 10);
    if (xlen < 6) return -1;

    uint8_t extra_stack[256];
    std::vector<uint8_t> extra_vec;
    uint8_t* extra = extra_stack;
    if (xlen > sizeof(extra_stack)) {
        extra_vec.resize(xlen);
        extra = extra_vec.data();
    }
    if (std::fread(extra, 1, xlen, fp) != xlen) return -1;

    uint32_t bsize = 0;
    bool found = false;
    uint32_t i = 0;
    while (i + 4 <= xlen) {
        uint8_t si1 = extra[i];
        uint8_t si2 = extra[i + 1];
        uint32_t slen = read_u16_le(extra + i + 2);
        if (i + 4 + slen > xlen) return -1;
        if (si1 == 66 && si2 == 67 && slen == 2) {
            bsize = read_u16_le(extra + i + 4) + 1;
            found = true;
            break;
        }
        i += 4 + slen;
    }
    if (!found) return -1;
    if (bsize < 12 + xlen + 8) return -1;
    size_t cdata_len = bsize - 12 - xlen - 8;
    blk.cdata.resize(cdata_len);
    if (cdata_len > 0 && std::fread(blk.cdata.data(), 1, cdata_len, fp) != cdata_len) return -1;
    uint8_t trailer[8];
    if (std::fread(trailer, 1, 8, fp) != 8) return -1;
    blk.expected_crc = read_u32_le(trailer);
    blk.expected_isize = read_u32_le(trailer + 4);
    blk.has_bsize = true;
    return 1;
}

bool decompress_bgzf_block(const BgzfBlock& blk, std::vector<uint8_t>& out) {
    out.clear();
    if (blk.expected_isize > 0) out.reserve(blk.expected_isize);
    if (blk.cdata.empty()) {
        return blk.expected_isize == 0;
    }
    if (!inflate_deflate(blk.cdata.data(), blk.cdata.size(), out, 131072)) {
        return false;
    }
    if (blk.expected_isize != static_cast<uint32_t>(out.size())) {
        return false;
    }
    return true;
}

} // namespace stratabin
