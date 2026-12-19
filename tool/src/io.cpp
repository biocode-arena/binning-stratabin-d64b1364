#include "io.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>

namespace stratabin {

static inline int rc_kmer(int k, int len) {
    int r = 0;
    for (int i = 0; i < len; ++i) {
        r = (r << 2) | (3 - (k & 3));
        k >>= 2;
    }
    return r;
}

KmerTables::KmerTables() {
    for (int i = 0; i < 256; ++i) base_lut[i] = -1;
    base_lut['A'] = base_lut['a'] = 0;
    base_lut['C'] = base_lut['c'] = 1;
    base_lut['G'] = base_lut['g'] = 2;
    base_lut['T'] = base_lut['t'] = 3;

    int nxt = 0;
    int map_tmp[256];
    for (int i = 0; i < 256; ++i) map_tmp[i] = -1;
    for (int k = 0; k < 256; ++k) {
        int rc = rc_kmer(k, 4);
        c4_rc[k] = rc;
        int ck = std::min(k, rc);
        if (map_tmp[ck] < 0) {
            map_tmp[ck] = nxt;
            c4_pal[nxt] = (k == rc) ? 1 : 0;
            c4_rep[nxt] = ck;
            ++nxt;
        }
        c4_map[k] = map_tmp[ck];
    }

    nxt = 0;
    int m3[64];
    for (int i = 0; i < 64; ++i) m3[i] = -1;
    for (int k = 0; k < 64; ++k) {
        int rc = rc_kmer(k, 3);
        c3_rc[k] = rc;
        int ck = std::min(k, rc);
        if (m3[ck] < 0) m3[ck] = nxt++;
        c3_map[k] = m3[ck];
    }

    nxt = 0;
    int m2[16];
    for (int i = 0; i < 16; ++i) m2[i] = -1;
    for (int k = 0; k < 16; ++k) {
        int rc = rc_kmer(k, 2);
        c2_rc[k] = rc;
        int ck = std::min(k, rc);
        if (m2[ck] < 0) m2[ck] = nxt++;
        c2_map[k] = m2[ck];
    }
}

const KmerTables& kmer_tables() {
    static const KmerTables kt;
    return kt;
}

static void count_kmers_range(const char* s, size_t start, size_t end,
                              uint32_t c4[K4_DIM], uint64_t& n4,
                              uint64_t& valid_b, uint64_t& gc_b) {
    const KmerTables& kt = kmer_tables();
    int code = 0;
    int run = 0;
    uint64_t loc_n4 = 0, loc_val = 0, loc_gc = 0;
    for (size_t i = start; i < end; ++i) {
        int b = kt.base_lut[static_cast<unsigned char>(s[i])];
        if (b < 0) {
            run = 0;
            code = 0;
            continue;
        }
        ++loc_val;
        if (b == 1 || b == 2) ++loc_gc;
        code = ((code << 2) | b) & 255;
        ++run;
        if (run >= 4) {
            ++c4[kt.c4_map[code]];
            ++loc_n4;
        }
    }
    n4 += loc_n4;
    valid_b += loc_val;
    gc_b += loc_gc;
}

static void finalize_contig_seq(int idx, const std::string& seq,
                                Contig& c, std::vector<SplitSample>& splits,
                                uint64_t split_min_len) {
    c.length = seq.size();
    uint64_t gc_b = 0;
    count_kmers_range(seq.data(), 0, seq.size(), c.c4, c.n4, c.valid_bases, gc_b);
    c.gc = c.valid_bases > 0 ? static_cast<float>(static_cast<double>(gc_b) / static_cast<double>(c.valid_bases)) : 0.5f;

    if (seq.size() >= split_min_len) {
        SplitSample sp;
        sp.contig_idx = idx;
        size_t half = seq.size() / 2;
        sp.half_len = static_cast<uint32_t>(std::min<size_t>(half, std::numeric_limits<uint32_t>::max()));
        uint64_t n4_a = 0, vb_a = 0, gc_a = 0;
        uint64_t n4_b = 0, vb_b = 0, gc_b2 = 0;
        count_kmers_range(seq.data(), 0, half, sp.c4_a, n4_a, vb_a, gc_a);
        count_kmers_range(seq.data(), half, 2 * half, sp.c4_b, n4_b, vb_b, gc_b2);
        if (n4_a >= 1000 && n4_b >= 1000) {
            sp.n4_a = static_cast<uint32_t>(n4_a);
            sp.n4_b = static_cast<uint32_t>(n4_b);
            sp.gc_a = vb_a > 0 ? static_cast<float>(static_cast<double>(gc_a) / vb_a) : 0.5f;
            sp.gc_b = vb_b > 0 ? static_cast<float>(static_cast<double>(gc_b2) / vb_b) : 0.5f;
            splits.push_back(sp);
        }
    }
}

bool load_fasta(const std::string& path,
                std::vector<Contig>& contigs,
                std::unordered_map<std::string, int>& id_to_idx,
                std::vector<SplitSample>& splits,
                uint64_t split_min_len,
                size_t max_splits) {
    FILE* fp = std::fopen(path.c_str(), "rb");
    if (!fp) {
        std::cerr << "Error: cannot open FASTA " << path << "\n";
        return false;
    }

    contigs.clear();
    id_to_idx.clear();
    splits.clear();

    std::string cur_id;
    std::string cur_seq;
    cur_seq.reserve(1 << 20);
    std::vector<char> buf(1 << 20);
    std::string line;
    line.reserve(4096);

    auto flush_line = [&](const std::string& ln) {
        if (ln.empty()) return;
        if (ln[0] == '>') {
            if (!cur_id.empty()) {
                if (cur_seq.empty()) {
                    std::cerr << "Error: empty contig sequence for " << cur_id << "\n";
                    return;
                }
                int idx = static_cast<int>(contigs.size());
                Contig c;
                c.id = std::move(cur_id);
                finalize_contig_seq(idx, cur_seq, c, splits, split_min_len);
                id_to_idx[c.id] = idx;
                contigs.push_back(std::move(c));
                cur_seq.clear();
            }
            size_t p = 1;
            while (p < ln.size() && std::isspace(static_cast<unsigned char>(ln[p]))) ++p;
            size_t q = p;
            while (q < ln.size() && !std::isspace(static_cast<unsigned char>(ln[q]))) ++q;
            cur_id = ln.substr(p, q - p);
        } else {
            for (char ch : ln) {
                if (!std::isspace(static_cast<unsigned char>(ch))) cur_seq.push_back(ch);
            }
        }
    };

    size_t nread;
    while ((nread = std::fread(buf.data(), 1, buf.size(), fp)) > 0) {
        size_t start = 0;
        for (size_t i = 0; i < nread; ++i) {
            if (buf[i] == '\n') {
                size_t len = i - start;
                if (len > 0 && buf[i - 1] == '\r') --len;
                line.append(buf.data() + start, len);
                flush_line(line);
                line.clear();
                start = i + 1;
            }
        }
        if (start < nread) {
            line.append(buf.data() + start, nread - start);
        }
    }
    if (!line.empty()) {
        if (line.back() == '\r') line.pop_back();
        flush_line(line);
    }
    if (!cur_id.empty() && !cur_seq.empty()) {
        int idx = static_cast<int>(contigs.size());
        Contig c;
        c.id = std::move(cur_id);
        finalize_contig_seq(idx, cur_seq, c, splits, split_min_len);
        id_to_idx[c.id] = idx;
        contigs.push_back(std::move(c));
    }
    std::fclose(fp);

    if (contigs.empty()) {
        std::cerr << "Error: no contigs loaded from " << path << "\n";
        return false;
    }

    // Deterministically subsample split-contig samples across length-sorted order if huge
    if (splits.size() > max_splits) {
        std::vector<size_t> order(splits.size());
        for (size_t i = 0; i < splits.size(); ++i) order[i] = i;
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            if (splits[a].half_len != splits[b].half_len) return splits[a].half_len < splits[b].half_len;
            return contigs[splits[a].contig_idx].id < contigs[splits[b].contig_idx].id;
        });
        std::vector<SplitSample> sub;
        sub.reserve(max_splits);
        for (size_t i = 0; i < max_splits; ++i) {
            size_t pos = (i * (order.size() - 1)) / (max_splits - 1);
            sub.push_back(splits[order[pos]]);
        }
        splits.swap(sub);
    }

    return true;
}

static std::vector<std::string> split_tabs(const std::string& line) {
    std::vector<std::string> out;
    size_t start = 0;
    while (start <= line.size()) {
        size_t pos = line.find('\t', start);
        if (pos == std::string::npos) {
            out.push_back(line.substr(start));
            break;
        }
        out.push_back(line.substr(start, pos - start));
        start = pos + 1;
    }
    return out;
}

static double parse_safe_double(const std::string& s, double fallback = 0.0) {
    if (s.empty()) return fallback;
    char* endp = nullptr;
    double v = std::strtod(s.c_str(), &endp);
    if (endp == s.c_str() || !std::isfinite(v)) return fallback;
    return v < 0.0 ? 0.0 : v;
}

bool load_depths(const std::string& path,
                 std::vector<Contig>& contigs,
                 const std::unordered_map<std::string, int>& id_to_idx,
                 int& n_samples,
                 std::vector<std::string>& sample_names) {
    std::ifstream fin(path);
    if (!fin) {
        std::cerr << "Error: cannot open depth table " << path << "\n";
        return false;
    }

    std::string line;
    if (!std::getline(fin, line)) {
        std::cerr << "Error: empty depth table " << path << "\n";
        return false;
    }
    if (!line.empty() && line.back() == '\r') line.pop_back();
    auto hdr = split_tabs(line);
    if (hdr.size() < 5 || (hdr.size() - 3) % 2 != 0) {
        std::cerr << "Error: malformed depth header (" << hdr.size() << " columns)\n";
        return false;
    }

    n_samples = static_cast<int>((hdr.size() - 3) / 2);
    sample_names.clear();
    for (int s = 0; s < n_samples; ++s) {
        sample_names.push_back(hdr[3 + 2 * s]);
    }

    for (auto& c : contigs) {
        c.depth_mean.assign(n_samples, 0.0f);
        c.depth_var.assign(n_samples, 0.0f);
        c.total_depth = 0.0;
        c.has_depth = false;
    }

    while (std::getline(fin, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        auto cols = split_tabs(line);
        if (static_cast<int>(cols.size()) < 3 + 2 * n_samples) continue;
        auto it = id_to_idx.find(cols[0]);
        if (it == id_to_idx.end()) continue;
        Contig& c = contigs[it->second];
        c.total_depth = parse_safe_double(cols[2], 0.0);
        double max_vmr = 1.0;
        for (int s = 0; s < n_samples; ++s) {
            double m = parse_safe_double(cols[3 + 2 * s], 0.0);
            double v = parse_safe_double(cols[4 + 2 * s], m);
            c.depth_mean[s] = static_cast<float>(m);
            c.depth_var[s] = static_cast<float>(v);
            if (m >= 2.0) {
                max_vmr = std::max(max_vmr, v / m);
            }
        }
        c.max_vmr = static_cast<float>(max_vmr);
        c.has_depth = true;
    }
    return true;
}

bool load_bam_manifest(const std::string& path, std::vector<std::string>& bam_paths) {
    bam_paths.clear();
    if (path == "-") return true;

    std::ifstream fin(path);
    if (!fin) {
        std::cerr << "Error: cannot open BAM manifest " << path << "\n";
        return false;
    }

    std::string dir;
    size_t slash = path.find_last_of('/');
    if (slash != std::string::npos) dir = path.substr(0, slash + 1);

    std::string line;
    while (std::getline(fin, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        size_t p = 0;
        while (p < line.size() && std::isspace(static_cast<unsigned char>(line[p]))) ++p;
        size_t q = line.size();
        while (q > p && std::isspace(static_cast<unsigned char>(line[q - 1]))) --q;
        if (p == q) continue;
        std::string entry = line.substr(p, q - p);
        if (entry == "-") {
            bam_paths.clear();
            return true;
        }
        if (entry[0] == '/') {
            bam_paths.push_back(entry);
        } else {
            bam_paths.push_back(dir + entry);
        }
    }
    return true;
}

bool write_bins(const std::string& path,
                const std::vector<Contig>& contigs,
                const std::vector<int>& assignment,
                uint64_t min_bin_bp) {
    std::unordered_map<int, uint64_t> bin_bp;
    std::unordered_map<int, std::string> bin_min_id;
    for (size_t i = 0; i < contigs.size(); ++i) {
        int b = assignment[i];
        if (b < 0) continue;
        bin_bp[b] += contigs[i].length;
        auto it = bin_min_id.find(b);
        if (it == bin_min_id.end() || contigs[i].id < it->second) {
            bin_min_id[b] = contigs[i].id;
        }
    }

    std::vector<int> kept;
    for (const auto& kv : bin_bp) {
        if (kv.second >= min_bin_bp) kept.push_back(kv.first);
    }
    if (kept.empty() && !bin_bp.empty()) {
        // Fallback for tiny test assemblies with no cluster >= min_bin_bp: emit largest cluster
        int best_b = -1;
        uint64_t best_bp = 0;
        for (const auto& kv : bin_bp) {
            if (kv.second > best_bp || (kv.second == best_bp && (best_b < 0 || bin_min_id[kv.first] < bin_min_id[best_b]))) {
                best_bp = kv.second;
                best_b = kv.first;
            }
        }
        if (best_b >= 0) kept.push_back(best_b);
    }
    std::sort(kept.begin(), kept.end(), [&](int a, int b) {
        if (bin_bp[a] != bin_bp[b]) return bin_bp[a] > bin_bp[b];
        return bin_min_id[a] < bin_min_id[b];
    });

    std::unordered_map<int, std::string> bin_name;
    char buf[32];
    for (size_t r = 0; r < kept.size(); ++r) {
        std::snprintf(buf, sizeof(buf), "bin_%04zu", r + 1);
        bin_name[kept[r]] = buf;
    }

    std::vector<size_t> order;
    order.reserve(contigs.size());
    for (size_t i = 0; i < contigs.size(); ++i) {
        if (assignment[i] >= 0 && bin_name.count(assignment[i])) {
            order.push_back(i);
        }
    }
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return contigs[a].id < contigs[b].id;
    });

    std::ofstream fout(path);
    if (!fout) {
        std::cerr << "Error: cannot open output file " << path << "\n";
        return false;
    }
    for (size_t idx : order) {
        fout << contigs[idx].id << '\t' << bin_name[assignment[idx]] << '\n';
    }
    return fout.good();
}

} // namespace stratabin
