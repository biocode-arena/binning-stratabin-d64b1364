#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace stratabin {

constexpr int K4_DIM = 136;
constexpr int K3_DIM = 32;
constexpr int K2_DIM = 10;

struct SplitSample {
    int contig_idx = -1;
    uint32_t half_len = 0;
    uint32_t c4_a[K4_DIM]{};
    uint32_t c4_b[K4_DIM]{};
    uint32_t n4_a = 0;
    uint32_t n4_b = 0;
    float gc_a = 0.0f;
    float gc_b = 0.0f;
};

struct Contig {
    std::string id;
    uint64_t length = 0;
    uint64_t valid_bases = 0;
    uint64_t n4 = 0;
    float gc = 0.5f;
    uint32_t c4[K4_DIM]{};

    // Depth features from depth.tsv
    double total_depth = 0.0;
    std::vector<float> depth_mean;
    std::vector<float> depth_var;

    // Optional BAM-derived diagnostics
    float low_mapq_frac = 0.0f;
    uint64_t mapq_total = 0;
    bool has_depth = false;

    // Computed composition embeddings
    float tnf_clr[K4_DIM]{};
    float tnf_mkv[K4_DIM]{};
    bool has_tnf = false;

    // High-noise / repeat flag (for cautious seed selection)
    float max_vmr = 1.0f;
};

struct LinkEdge {
    int u = 0;
    int v = 0;
    uint32_t pe_uv = 0;      // directed outward mapq>=20 u->v
    uint32_t pe_vu = 0;      // directed outward mapq>=20 v->u
    uint32_t pe_all_uv = 0;  // all cross-contig mapq>=20 u->v
    uint32_t pe_all_vu = 0;  // all cross-contig mapq>=20 v->u
    uint32_t sa_uv = 0;      // split-read SA links u->v
    uint32_t sa_vu = 0;      // split-read SA links v->u
    // End counts for orientation tracking: bit0 = u_right, bit1 = v_right
    uint32_t end_counts[4]{};

    uint32_t pe_bi() const { return std::min(pe_uv, pe_vu); }
    uint32_t pe_all_bi() const { return std::min(pe_all_uv, pe_all_vu); }
    uint32_t sa_tot() const { return sa_uv + sa_vu; }
};

struct BamSampleStats {
    bool valid = false;
    bool is_paired = false;
    double read_len_med = 150.0;
    double insert_p99 = 500.0;
    double emp_phi = -1.0;        // empirically estimated within-contig log-depth variance
    double emp_read_eff = -1.0;   // effective autocorrelation length
    uint64_t n_reads = 0;
    uint64_t n_pe_cross = 0;
    uint64_t n_sa_cross = 0;
};

struct BamData {
    bool used = false;
    std::vector<BamSampleStats> sample_stats;
    std::vector<LinkEdge> edges; // sorted by (u, v), u < v
    // Adjacency list into edges: (neighbor, edge_idx)
    std::vector<std::vector<std::pair<int, int>>> adj;
};

struct CalibParams {
    int n_samples = 0;
    // Hellinger 4-mer log-log power-law distance model (scaled by 1000 in d^2)
    double clr_alpha = 5000.0;
    double clr_beta = 0.85;
    double clr_floor = 1.5;          // single-contig / contig-to-cluster biological heterogeneity floor
    double clr_cluster_floor = 0.45; // aggregated multi-contig cluster-to-cluster floor
    double clr_log_sigma = 0.52;
    double clr_inter_mu = 4.0;
    double clr_inter_sigma = 0.75;
    double clr_pair_mult = 1.0;      // updated empirically from pure clusters in Stage 3.5
    double clr_dim_weight[K4_DIM]{};

    // Freeman-Tukey Markov-2 residual log-log power-law distance model (scaled by 1000 in d^2)
    double mkv_alpha = 2000.0;
    double mkv_beta = 0.85;
    double mkv_floor = 0.60;
    double mkv_cluster_floor = 0.18;
    double mkv_log_sigma = 0.52;
    double mkv_inter_mu = 2.5;
    double mkv_inter_sigma = 0.70;
    double mkv_pair_mult = 1.0;

    // GC model
    double gc_bio_var = 0.0009;
    double gc_inter_var = 0.01;

    // Coverage model per sample
    std::vector<double> cov_phi;       // biological variance in log(depth + c0)
    std::vector<double> cov_read_eff;  // effective read length for Poisson mean variance
    std::vector<double> cov_inter_var; // between-genome variance in log(depth + c0)
    std::vector<bool> cov_active;      // whether sample carries usable variance
    double cov_c0 = 0.5;
    double cov_df = 8.0;               // Student-t df for coverage LLR

    // Global TNF priors (used for Markov shrinkage / pseudocounts)
    double global_clr_mean[K4_DIM]{};
    double global_p4[K4_DIM]{};
    double global_p3[K3_DIM]{};
    double global_p2[K2_DIM]{};
    double global_gc = 0.5;
};

struct Config {
    uint64_t core_min_len = 2500;
    uint64_t min_assign_len = 500;
    uint64_t min_bin_bp = 100000;
    int knn_k = 60;
    double leiden_gamma = 0.50;
    double edge_llr_shift = 0.0;
    double merge_llr_thresh = 1.5;
    double recruit_prob_thresh = 0.85;
    double recruit_bg_llr = 0.0;
    double w_tnf_clr = 0.55;
    double w_tnf_mkv = 0.45;
    double w_cov = 1.0;
    double w_link = 1.0;
    bool use_bams = true;
    int threads = 1;
    uint64_t seed = 20261219ULL;
};

// Deterministic 64-bit PRNG (SplitMix64)
struct SplitMix64 {
    uint64_t state;
    explicit SplitMix64(uint64_t s) : state(s) {}
    uint64_t next() {
        uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    double uniform01() {
        return (next() >> 11) * (1.0 / 9007199254740992.0);
    }
};

inline double median_inplace(std::vector<double>& v) {
    if (v.empty()) return 0.0;
    size_t n = v.size();
    size_t mid = n / 2;
    std::nth_element(v.begin(), v.begin() + mid, v.end());
    double hi = v[mid];
    if (n % 2 == 1) return hi;
    double lo = *std::max_element(v.begin(), v.begin() + mid);
    return 0.5 * (lo + hi);
}

inline double quantile_inplace(std::vector<double>& v, double q) {
    if (v.empty()) return 0.0;
    if (q <= 0.0) return *std::min_element(v.begin(), v.end());
    if (q >= 1.0) return *std::max_element(v.begin(), v.end());
    double idx = q * static_cast<double>(v.size() - 1);
    size_t lo = static_cast<size_t>(std::floor(idx));
    size_t hi = std::min(lo + 1, v.size() - 1);
    std::nth_element(v.begin(), v.begin() + lo, v.end());
    double v_lo = v[lo];
    if (hi == lo) return v_lo;
    double v_hi = *std::min_element(v.begin() + lo + 1, v.end());
    return v_lo + (v_hi - v_lo) * (idx - static_cast<double>(lo));
}

inline double mad_sigma(std::vector<double> v, double med) {
    if (v.empty()) return 0.0;
    for (double& x : v) x = std::abs(x - med);
    return 1.482602218505602 * median_inplace(v);
}

inline double clampd(double x, double lo, double hi) {
    return x < lo ? lo : (x > hi ? hi : x);
}

inline double sigmoid(double x) {
    if (x >= 0.0) {
        double e = std::exp(-x);
        return 1.0 / (1.0 + e);
    }
    double e = std::exp(x);
    return e / (1.0 + e);
}

} // namespace stratabin
