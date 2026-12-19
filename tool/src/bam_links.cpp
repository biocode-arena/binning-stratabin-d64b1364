#include "bam_links.hpp"
#include "inflate.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <thread>
#include <unordered_map>

namespace stratabin {

namespace {

inline uint16_t u16_le(const uint8_t* p) {
    return static_cast<uint16_t>(p[0]) | (static_cast<uint16_t>(p[1]) << 8);
}

inline uint32_t u32_le(const uint8_t* p) {
    return static_cast<uint32_t>(p[0]) |
           (static_cast<uint32_t>(p[1]) << 8) |
           (static_cast<uint32_t>(p[2]) << 16) |
           (static_cast<uint32_t>(p[3]) << 24);
}

inline int32_t i32_le(const uint8_t* p) {
    return static_cast<int32_t>(u32_le(p));
}

// Return byte length of a single BAM auxiliary tag value, or -1 on error.
inline int aux_val_size(char type, const uint8_t* p, size_t avail) {
    switch (type) {
        case 'A': case 'c': case 'C': return avail >= 1 ? 1 : -1;
        case 's': case 'S': return avail >= 2 ? 2 : -1;
        case 'i': case 'I': case 'f': return avail >= 4 ? 4 : -1;
        case 'Z': case 'H': {
            const void* z = std::memchr(p, '\0', avail);
            if (!z) return -1;
            return static_cast<int>(static_cast<const uint8_t*>(z) - p) + 1;
        }
        case 'B': {
            if (avail < 5) return -1;
            char sub = static_cast<char>(p[0]);
            uint32_t cnt = u32_le(p + 1);
            size_t esz = 0;
            if (sub == 'c' || sub == 'C') esz = 1;
            else if (sub == 's' || sub == 'S') esz = 2;
            else if (sub == 'i' || sub == 'I' || sub == 'f') esz = 4;
            else return -1;
            size_t tot = 5 + static_cast<size_t>(cnt) * esz;
            return tot <= avail ? static_cast<int>(tot) : -1;
        }
        default: return -1;
    }
}

struct DirKey {
    int u;
    int v;
    bool operator<(const DirKey& o) const {
        if (u != o.u) return u < o.u;
        return v < o.v;
    }
};

struct RawLinkEvent {
    int u;          // global contig index (source read)
    int v;          // global contig index (mate or SA target)
    uint8_t kind;   // 0 = PE outward, 1 = PE all, 2 = SA split
    uint8_t ends;   // bit0 = u_right, bit1 = v_right (for PE outward)
};

// Stream decompressed BAM bytes in batches by parallelizing BGZF block inflation.
struct BamReaderState {
    std::vector<int> ref_to_contig;
    std::vector<uint32_t> ref_len;
    std::vector<uint64_t> mapq_tot;
    std::vector<uint64_t> mapq_low;
    // Half-contig primary read counts for empirical coverage variance estimation
    std::vector<uint64_t> half0;
    std::vector<uint64_t> half1;

    std::vector<RawLinkEvent> events;
    std::vector<uint32_t> read_lens;
    std::vector<uint32_t> insert_lens;
    uint64_t n_reads = 0;
    uint64_t n_paired = 0;
    uint64_t n_proper = 0;
    uint64_t n_pe_cross = 0;
    uint64_t n_sa_cross = 0;
    bool saw_header = false;
    bool is_paired_detected = false;
    bool est_done = false;
    double est_read_len = 150.0;
    double est_max_end = 1500.0;
    uint32_t header_state = 0; // 0=magic+l_text, 1=skip text, 2=n_ref, 3=refs, 4=records
    uint32_t pending_bytes = 0;
    int32_t n_ref = 0;
    int32_t cur_ref = 0;
    std::vector<uint8_t> carry;
};

static bool parse_bam_buffer(BamReaderState& st, const uint8_t* data, size_t len,
                             const std::unordered_map<std::string, int>& id_to_idx,
                             size_t n_contigs) {
    // Stitch carry bytes from previous batch
    const uint8_t* ptr = nullptr;
    size_t avail = 0;
    std::vector<uint8_t> stitched;
    if (!st.carry.empty()) {
        stitched.reserve(st.carry.size() + len);
        stitched.insert(stitched.end(), st.carry.begin(), st.carry.end());
        stitched.insert(stitched.end(), data, data + len);
        st.carry.clear();
        ptr = stitched.data();
        avail = stitched.size();
    } else {
        ptr = data;
        avail = len;
    }

    size_t off = 0;
    // Parse header state machine
    while (st.header_state < 4) {
        if (st.header_state == 0) {
            if (avail - off < 8) break;
            if (std::memcmp(ptr + off, "BAM\1", 4) != 0) return false;
            st.pending_bytes = u32_le(ptr + off + 4);
            off += 8;
            st.header_state = 1;
        } else if (st.header_state == 1) {
            size_t take = std::min<size_t>(st.pending_bytes, avail - off);
            off += take;
            st.pending_bytes -= static_cast<uint32_t>(take);
            if (st.pending_bytes == 0) st.header_state = 2;
            else break;
        } else if (st.header_state == 2) {
            if (avail - off < 4) break;
            st.n_ref = i32_le(ptr + off);
            if (st.n_ref < 0 || st.n_ref > 50000000) return false;
            off += 4;
            st.ref_to_contig.assign(st.n_ref, -1);
            st.ref_len.assign(st.n_ref, 0);
            st.cur_ref = 0;
            st.header_state = (st.n_ref == 0) ? 4 : 3;
        } else if (st.header_state == 3) {
            if (avail - off < 4) break;
            uint32_t l_name = u32_le(ptr + off);
            if (l_name == 0 || l_name > 100000) return false;
            if (avail - off < 4 + l_name + 4) break;
            std::string name(reinterpret_cast<const char*>(ptr + off + 4), l_name - 1);
            uint32_t lr = u32_le(ptr + off + 4 + l_name);
            auto it = id_to_idx.find(name);
            if (it != id_to_idx.end()) st.ref_to_contig[st.cur_ref] = it->second;
            st.ref_len[st.cur_ref] = lr;
            off += 4 + l_name + 4;
            ++st.cur_ref;
            if (st.cur_ref >= st.n_ref) {
                st.header_state = 4;
                st.saw_header = true;
                st.mapq_tot.assign(n_contigs, 0);
                st.mapq_low.assign(n_contigs, 0);
                st.half0.assign(n_contigs, 0);
                st.half1.assign(n_contigs, 0);
            }
        }
    }

    if (st.header_state == 4) {
        // Parse alignment records
        while (avail - off >= 4) {
            uint32_t bsz = u32_le(ptr + off);
            if (avail - off < 4 + static_cast<size_t>(bsz)) break;
            if (bsz < 32) return false;
            const uint8_t* rec = ptr + off + 4;
            off += 4 + static_cast<size_t>(bsz);

            int32_t ref_id = i32_le(rec);
            int32_t pos = i32_le(rec + 4);
            uint8_t l_rn = rec[8];
            uint8_t mapq = rec[9];
            uint16_t n_cig = u16_le(rec + 12);
            uint16_t flag = u16_le(rec + 14);
            uint32_t l_seq = u32_le(rec + 16);
            int32_t nref_id = i32_le(rec + 20);
            int32_t npos = i32_le(rec + 24);
            int32_t tlen = i32_le(rec + 28);

            // Skip unmapped, secondary, QC-fail, optical/PCR duplicate
            if (flag & 0x0704u) continue;
            if (ref_id < 0 || ref_id >= st.n_ref) continue;
            int gu = st.ref_to_contig[ref_id];
            if (gu < 0) continue;

            bool is_supp = (flag & 0x0800u) != 0;
            bool is_paired = (flag & 0x0001u) != 0;

            if (!is_supp) {
                ++st.n_reads;
                if (is_paired) ++st.n_paired;
                if (flag & 0x0002u) ++st.n_proper;

                st.mapq_tot[gu] += 1;
                if (mapq < 10) st.mapq_low[gu] += 1;

                uint32_t rl = st.ref_len[ref_id];
                if (rl >= 20000 && pos >= 0 && static_cast<uint32_t>(pos) < rl && mapq >= 10) {
                    if (static_cast<uint32_t>(pos) < rl / 2) st.half0[gu] += 1;
                    else st.half1[gu] += 1;
                }

                // Sample deterministic read lengths & insert sizes from the first reads
                if (st.read_lens.size() < 4096 && l_seq > 0) {
                    st.read_lens.push_back(l_seq);
                }
                if (is_paired && (flag & 0x0002u) && st.insert_lens.size() < 4096) {
                    int32_t at = tlen < 0 ? -tlen : tlen;
                    if (at > 0 && at < 5000) st.insert_lens.push_back(static_cast<uint32_t>(at));
                }
                if (!st.est_done && st.read_lens.size() >= 1024) {
                    std::vector<double> rtmp(st.read_lens.begin(), st.read_lens.end());
                    st.est_read_len = median_inplace(rtmp);
                    if (st.insert_lens.size() >= 256) {
                        std::vector<double> itmp(st.insert_lens.begin(), st.insert_lens.end());
                        double p99 = quantile_inplace(itmp, 0.99);
                        st.est_max_end = std::max(1000.0, 2.0 * p99);
                    } else {
                        st.est_max_end = std::max(1500.0, 2.0 * st.est_read_len);
                    }
                    st.est_done = true;
                }

                // Cross-contig paired-end link extraction
                if (is_paired && !(flag & 0x0008u) && nref_id >= 0 && nref_id < st.n_ref &&
                    nref_id != ref_id && mapq >= 20) {
                    int gv = st.ref_to_contig[nref_id];
                    if (gv >= 0 && gv != gu) {
                        uint32_t lu = st.ref_len[ref_id];
                        uint32_t lv = st.ref_len[nref_id];
                        int64_t me = static_cast<int64_t>(st.est_max_end);
                        bool u_rev = (flag & 0x0010u) != 0;
                        bool v_rev = (flag & 0x0020u) != 0;
                        bool out_u = u_rev ? (pos <= me) : (static_cast<int64_t>(lu) - pos <= me);
                        bool out_v = v_rev ? (npos <= me) : (static_cast<int64_t>(lv) - npos <= me);
                        uint8_t ends = static_cast<uint8_t>((u_rev ? 0 : 1) | (v_rev ? 0 : 2));
                        if (out_u && out_v) {
                            st.events.push_back({gu, gv, 0, ends});
                            ++st.n_pe_cross;
                        } else {
                            st.events.push_back({gu, gv, 1, ends});
                        }
                    }
                }
            } else if (mapq >= 20) {
                // Supplementary alignment: properly parse aux tags looking for SA:Z
                size_t aux_off = 32 + static_cast<size_t>(l_rn) +
                                 4 * static_cast<size_t>(n_cig) +
                                 ((static_cast<size_t>(l_seq) + 1) / 2) +
                                 static_cast<size_t>(l_seq);
                while (aux_off + 3 <= bsz) {
                    char t0 = static_cast<char>(rec[aux_off]);
                    char t1 = static_cast<char>(rec[aux_off + 1]);
                    char tp = static_cast<char>(rec[aux_off + 2]);
                    aux_off += 3;
                    int vsz = aux_val_size(tp, rec + aux_off, bsz - aux_off);
                    if (vsz < 0) break;
                    if (t0 == 'S' && t1 == 'A' && tp == 'Z' && vsz > 1) {
                        const char* sa = reinterpret_cast<const char*>(rec + aux_off);
                        const char* sa_end = sa + vsz - 1;
                        const char* p = sa;
                        while (p < sa_end) {
                            const char* semi = static_cast<const char*>(std::memchr(p, ';', sa_end - p));
                            const char* entry_end = semi ? semi : sa_end;
                            // Format: rname,pos,strand,CIGAR,mapQ,NM
                            const char* c1 = static_cast<const char*>(std::memchr(p, ',', entry_end - p));
                            if (c1) {
                                std::string rname(p, c1 - p);
                                auto it = id_to_idx.find(rname);
                                if (it != id_to_idx.end() && it->second != gu) {
                                    // Find 4th comma to read mapQ
                                    const char* cur = c1 + 1;
                                    int commas = 1;
                                    while (cur < entry_end && commas < 4) {
                                        if (*cur == ',') ++commas;
                                        ++cur;
                                    }
                                    if (commas == 4 && cur < entry_end) {
                                        int sa_mq = std::atoi(cur);
                                        if (sa_mq >= 20) {
                                            st.events.push_back({gu, it->second, 2, 0});
                                            ++st.n_sa_cross;
                                        }
                                    }
                                }
                            }
                            if (!semi) break;
                            p = semi + 1;
                        }
                        break;
                    }
                    aux_off += static_cast<size_t>(vsz);
                }
            }
        }
    }

    if (off < avail) {
        st.carry.assign(ptr + off, ptr + avail);
    }
    return true;
}

static void estimate_emp_coverage_params(const BamReaderState& st,
                                         const std::vector<Contig>& contigs,
                                         int sample_idx,
                                         BamSampleStats& bs) {
    // Compare half0 vs half1 counts on long contigs (L >= 20000) with enough reads
    std::vector<double> e_short, e_long, x_short, x_long;
    for (size_t i = 0; i < contigs.size(); ++i) {
        if (contigs[i].length < 20000) continue;
        uint64_t h0 = st.half0[i];
        uint64_t h1 = st.half1[i];
        if (h0 + h1 < 40) continue;
        double d = std::log(static_cast<double>(h0) + 1.0) - std::log(static_cast<double>(h1) + 1.0);
        // Variance of (log h0 - log h1) = 2 * phi + 2 * (R_eff / (0.5 * L * m))
        // Note h0 ~= (0.5 * L * m) / R_eff, so 1/(h0+1) + 1/(h1+1) ~= 2 * R_eff / (0.5 * L * m)
        double m = (sample_idx < static_cast<int>(contigs[i].depth_mean.size()))
                       ? static_cast<double>(contigs[i].depth_mean[sample_idx])
                       : 0.0;
        if (m < 5.0) continue;
        double inv_h = 1.0 / (static_cast<double>(h0) + 1.0) + 1.0 / (static_cast<double>(h1) + 1.0);
        double e2 = 0.5 * d * d; // E[e2] ~= phi + 0.5 * inv_h * (R_eff/read_len)
        double v_med_term = (static_cast<double>(contigs[i].length) < 60000.0) ? 1.0 : 0.0;
        if (v_med_term > 0.5) {
            e_short.push_back(std::abs(d));
            x_short.push_back(inv_h);
        } else {
            e_long.push_back(std::abs(d));
            x_long.push_back(inv_h);
        }
        (void)e2;
    }

    // Robust median-based sigma estimate: Var(d) = (1.4826 * med(|d|))^2
    // Wait: for zero-mean normal, med(|Z|) = 0.67449, so sigma = med(|d|) / 0.67449 = 1.4826 * med(|d|)
    auto est_var = [](std::vector<double>& ad) -> double {
        if (ad.size() < 8) return -1.0;
        double s = 1.482602218505602 * median_inplace(ad);
        return s * s;
    };

    double v_long = est_var(e_long);
    double v_short = est_var(e_short);
    if (v_long > 0.0) {
        // Subtract Poisson baseline (from x_long median) to get pure biological variance phi
        double p_long = 0.5 * median_inplace(x_long);
        bs.emp_phi = clampd(0.5 * v_long - p_long, 0.004, 0.25);
    } else if (v_short > 0.0) {
        double p_short = 0.5 * median_inplace(x_short);
        bs.emp_phi = clampd(0.5 * v_short - p_short, 0.004, 0.25);
    }
    if (v_long > 0.0 && v_short > 0.0 && e_long.size() >= 30 && e_short.size() >= 30) {
        double x_l = median_inplace(x_long);
        double x_s = median_inplace(x_short);
        if (x_s > 1.5 * x_l && v_short > v_long) {
            // Ratio of extra variance to expected Poisson delta gives autocorrelation multiplier
            double ratio = (v_short - v_long) / (x_s - x_l);
            if (ratio > 1.3 && std::isfinite(ratio)) {
                bs.emp_read_eff = bs.read_len_med * std::min(3.0, ratio);
            }
        }
    }
}

static bool process_single_bam(const std::string& path,
                               std::vector<Contig>& contigs,
                               const std::unordered_map<std::string, int>& id_to_idx,
                               int sample_idx,
                               int threads,
                               BamSampleStats& bs,
                               std::vector<RawLinkEvent>& out_events,
                               std::vector<uint64_t>& tot_mq,
                               std::vector<uint64_t>& low_mq) {
    FILE* fp = std::fopen(path.c_str(), "rb");
    if (!fp) {
        std::cerr << "[bam] Warning: cannot open " << path << "\n";
        return false;
    }

    BamReaderState st;
    constexpr size_t BATCH_BLOCKS = 128; // ~8 MiB decompressed per batch
    std::vector<BgzfBlock> blocks(BATCH_BLOCKS);
    std::vector<std::vector<uint8_t>> decomp(BATCH_BLOCKS);
    std::vector<uint8_t> ok_flags(BATCH_BLOCKS);

    bool eof = false;
    bool err = false;

    while (!eof && !err) {
        size_t n_blk = 0;
        while (n_blk < BATCH_BLOCKS) {
            int r = read_bgzf_block(fp, blocks[n_blk]);
            if (r == 0) { eof = true; break; }
            if (r < 0) { err = true; break; }
            ++n_blk;
        }
        if (err) {
            std::cerr << "[bam] Warning: non-BGZF or corrupted block in " << path << "\n";
            break;
        }
        if (n_blk == 0) break;

        // Parallel BGZF block decompression across worker threads
        int nw = std::min(std::max(1, threads), static_cast<int>(n_blk));
        if (nw <= 1) {
            for (size_t i = 0; i < n_blk; ++i) {
                ok_flags[i] = decompress_bgzf_block(blocks[i], decomp[i]) ? 1 : 0;
            }
        } else {
            std::atomic<size_t> next_idx{0};
            std::vector<std::thread> pool;
            pool.reserve(nw);
            for (int t = 0; t < nw; ++t) {
                pool.emplace_back([&]() {
                    for (;;) {
                        size_t i = next_idx.fetch_add(1, std::memory_order_relaxed);
                        if (i >= n_blk) break;
                        ok_flags[i] = decompress_bgzf_block(blocks[i], decomp[i]) ? 1 : 0;
                    }
                });
            }
            for (auto& th : pool) th.join();
        }

        // Parse records sequentially in exact block order (100% deterministic!)
        for (size_t i = 0; i < n_blk; ++i) {
            if (!ok_flags[i]) {
                std::cerr << "[bam] Warning: DEFLATE inflate failed in " << path << "\n";
                err = true;
                break;
            }
            if (decomp[i].empty()) continue;
            if (!parse_bam_buffer(st, decomp[i].data(), decomp[i].size(), id_to_idx, contigs.size())) {
                std::cerr << "[bam] Warning: malformed BAM record in " << path << "\n";
                err = true;
                break;
            }
        }
    }
    std::fclose(fp);

    if (err || !st.saw_header) return false;

    bs.valid = true;
    bs.n_reads = st.n_reads;
    bs.is_paired = (st.n_reads > 0) && (static_cast<double>(st.n_paired) / st.n_reads > 0.5);
    if (!st.read_lens.empty()) {
        std::vector<double> rtmp(st.read_lens.begin(), st.read_lens.end());
        bs.read_len_med = median_inplace(rtmp);
    }
    if (!st.insert_lens.empty()) {
        std::vector<double> itmp(st.insert_lens.begin(), st.insert_lens.end());
        bs.insert_p99 = quantile_inplace(itmp, 0.99);
    }
    bs.n_pe_cross = st.n_pe_cross;
    bs.n_sa_cross = st.n_sa_cross;

    estimate_emp_coverage_params(st, contigs, sample_idx, bs);

    for (size_t i = 0; i < contigs.size(); ++i) {
        tot_mq[i] += st.mapq_tot[i];
        low_mq[i] += st.mapq_low[i];
    }
    out_events.insert(out_events.end(), st.events.begin(), st.events.end());
    return true;
}

} // namespace

void load_bam_links(const std::vector<std::string>& bam_paths,
                    std::vector<Contig>& contigs,
                    const std::unordered_map<std::string, int>& id_to_idx,
                    int n_samples,
                    int threads,
                    BamData& bam) {
    bam = BamData{};
    if (bam_paths.empty()) return;

    bam.sample_stats.resize(std::max(n_samples, static_cast<int>(bam_paths.size())));
    std::vector<RawLinkEvent> all_events;
    std::vector<uint64_t> tot_mq(contigs.size(), 0);
    std::vector<uint64_t> low_mq(contigs.size(), 0);

    int ok_count = 0;
    for (size_t s = 0; s < bam_paths.size(); ++s) {
        BamSampleStats bs;
        if (process_single_bam(bam_paths[s], contigs, id_to_idx, static_cast<int>(s),
                               threads, bs, all_events, tot_mq, low_mq)) {
            if (s < bam.sample_stats.size()) bam.sample_stats[s] = bs;
            ++ok_count;
            std::cerr << "[bam] sample[" << s << "] reads=" << bs.n_reads
                      << " paired=" << bs.is_paired
                      << " read_len=" << bs.read_len_med
                      << " ins_p99=" << bs.insert_p99
                      << " emp_phi=" << bs.emp_phi
                      << " pe_out=" << bs.n_pe_cross
                      << " sa=" << bs.n_sa_cross << "\n";
        }
    }

    if (ok_count == 0) return;
    bam.used = true;

    for (size_t i = 0; i < contigs.size(); ++i) {
        contigs[i].mapq_total = tot_mq[i];
        contigs[i].low_mapq_frac = tot_mq[i] > 0
                                       ? static_cast<float>(static_cast<double>(low_mq[i]) / tot_mq[i])
                                       : 0.0f;
    }

    // Aggregate raw events deterministically into sorted undirected LinkEdge list
    std::unordered_map<uint64_t, LinkEdge> emap;
    emap.reserve(all_events.size() / 4 + 16);
    for (const auto& ev : all_events) {
        int u = ev.u, v = ev.v;
        bool flipped = false;
        uint8_t ends = ev.ends;
        if (u > v) {
            std::swap(u, v);
            flipped = true;
            // swap bit0 and bit1
            ends = static_cast<uint8_t>(((ev.ends & 1) << 1) | ((ev.ends >> 1) & 1));
        }
        uint64_t key = (static_cast<uint64_t>(u) << 32) | static_cast<uint64_t>(v);
        auto& e = emap[key];
        e.u = u;
        e.v = v;
        if (ev.kind == 0) {
            if (!flipped) ++e.pe_uv; else ++e.pe_vu;
            ++e.end_counts[ends & 3];
        } else if (ev.kind == 1) {
            if (!flipped) ++e.pe_all_uv; else ++e.pe_all_vu;
        } else if (ev.kind == 2) {
            if (!flipped) ++e.sa_uv; else ++e.sa_vu;
        }
    }

    bam.edges.reserve(emap.size());
    for (auto& kv : emap) {
        bam.edges.push_back(kv.second);
    }
    std::sort(bam.edges.begin(), bam.edges.end(), [](const LinkEdge& a, const LinkEdge& b) {
        if (a.u != b.u) return a.u < b.u;
        return a.v < b.v;
    });

    bam.adj.assign(contigs.size(), {});
    for (size_t i = 0; i < bam.edges.size(); ++i) {
        const auto& e = bam.edges[i];
        bam.adj[e.u].push_back({e.v, static_cast<int>(i)});
        bam.adj[e.v].push_back({e.u, static_cast<int>(i)});
    }
    std::cerr << "[bam] unique_edges=" << bam.edges.size() << "\n";
}

} // namespace stratabin
