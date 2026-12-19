#include "features.hpp"
#include "io.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>

namespace stratabin {

void embed_tnf_from_counts(const uint32_t c4[K4_DIM], uint64_t n4,
                           float out_clr[K4_DIM], float out_mkv[K4_DIM]) {
    const KmerTables& kt = kmer_tables();
    constexpr double kScale = 31.622776601683793; // sqrt(1000.0) so d^2 is scaled by 1000

    // 1) Hellinger canonical 4-mer embedding: exact multinomial variance stabilization
    //    (GC-invariant variance ~= 1/(4*N) across all 136 canonical dims, palindromes included).
    double denom = static_cast<double>(n4) + 64.0;
    for (int k = 0; k < K4_DIM; ++k) {
        double w = kt.c4_pal[k] ? 1.0 : 2.0;
        double p = (static_cast<double>(c4[k]) + 0.25 * w) / denom;
        out_clr[k] = static_cast<float>(std::sqrt(p) * kScale);
    }

    // 2) Normalized Freeman-Tukey 2nd-order Markov residual (GC-invariant variance across all 136 dims).
    double r4[256]{};
    double r3_pre[64]{};
    double r3_suf[64]{};
    double r2_mid[16]{};
    for (int k = 0; k < K4_DIM; ++k) {
        int rep = kt.c4_rep[k];
        int rc = kt.c4_rc[rep];
        double val = static_cast<double>(c4[k]);
        if (rep == rc) {
            r4[rep] += 2.0 * val;
        } else {
            r4[rep] += val;
            r4[rc] += val;
        }
    }
    for (int x = 0; x < 256; ++x) {
        double v = r4[x];
        r3_pre[x >> 2] += v;
        r3_suf[x & 63] += v;
        r2_mid[(x >> 2) & 15] += v;
    }

    double inv_norm = kScale / std::sqrt(2.0 * std::max(1.0, static_cast<double>(n4)));
    for (int k = 0; k < K4_DIM; ++k) {
        int rep = kt.c4_rep[k];
        int rc = kt.c4_rc[rep];
        double e_rep = (r3_pre[rep >> 2] * r3_suf[rep & 63]) / std::max(1.0, r2_mid[(rep >> 2) & 15]);
        double o_k, e_k;
        if (rep == rc) {
            o_k = r4[rep];
            e_k = e_rep;
        } else {
            double e_rc = (r3_pre[rc >> 2] * r3_suf[rc & 63]) / std::max(1.0, r2_mid[(rc >> 2) & 15]);
            o_k = r4[rep] + r4[rc];
            e_k = e_rep + e_rc;
        }
        out_mkv[k] = static_cast<float>((std::sqrt(o_k + 0.5) - std::sqrt(e_k + 0.5)) * inv_norm);
    }
}

double dist2_clr(const float a[K4_DIM], const float b[K4_DIM], const CalibParams& calib) {
    double s = 0.0;
    for (int k = 0; k < K4_DIM; ++k) {
        double d = static_cast<double>(a[k]) - static_cast<double>(b[k]);
        s += calib.clr_dim_weight[k] * d * d;
    }
    return s;
}

double dist2_mkv(const float a[K4_DIM], const float b[K4_DIM]) {
    double s = 0.0;
    for (int k = 0; k < K4_DIM; ++k) {
        double d = static_cast<double>(a[k]) - static_cast<double>(b[k]);
        s += d * d;
    }
    return s;
}

static double gaussian_d2_llr(double d2, double pred_intra, double log_sigma,
                              double inter_mu, double inter_sigma) {
    double d2_safe = std::max(d2, 1e-6);
    double log_d2 = std::log(d2_safe);
    double pred_safe = std::max(pred_intra, 1e-6);
    double log_r = log_d2 - std::log(pred_safe);

    // One-sided heavy-tailed Student-t intra-genome penalty (df=8):
    // tolerates occasional operon/island shifts while strongly rejecting 5-8 sigma species gaps.
    double z0 = log_r > 0.0 ? log_r / log_sigma : 0.0;
    constexpr double t_df = 8.0;
    double ll0 = -0.5 * (t_df + 1.0) * std::log(1.0 + (z0 * z0) / t_df) - std::log(log_sigma);

    // One-sided inter-genome penalty, bounded so wide metagenome GC spread
    // cannot grant an unbounded bonus to moderately discordant low/mid-GC pairs.
    double z1 = log_d2 < inter_mu ? (log_d2 - inter_mu) / inter_sigma : 0.0;
    z1 = std::max(z1, -2.5);
    double ll1 = -0.5 * z1 * z1 - std::log(inter_sigma);

    return clampd(ll0 - ll1, -30.0, 12.0);
}

static inline double predict_tnf_d2(double alpha, double beta, double floor_val, double inv_len_sum) {
    double il = std::max(inv_len_sum, 1e-7);
    return std::max(floor_val, alpha * std::pow(il, beta));
}

static double tnf_llr_from_d2(double d2_c, double d2_m, double inv_len_sum,
                              const CalibParams& calib, const Config& cfg,
                              bool is_cluster_pair) {
    double fc = is_cluster_pair ? calib.clr_cluster_floor : calib.clr_floor;
    double fm = is_cluster_pair ? calib.mkv_cluster_floor : calib.mkv_floor;
    double mult_c = is_cluster_pair ? 1.4 : calib.clr_pair_mult;
    double mult_m = is_cluster_pair ? 1.4 : calib.mkv_pair_mult;
    double pred_c = mult_c * predict_tnf_d2(calib.clr_alpha, calib.clr_beta, fc, inv_len_sum);
    double pred_m = mult_m * predict_tnf_d2(calib.mkv_alpha, calib.mkv_beta, fm, inv_len_sum);
    double l_c = gaussian_d2_llr(d2_c, pred_c, calib.clr_log_sigma,
                                 calib.clr_inter_mu, calib.clr_inter_sigma);
    double l_m = gaussian_d2_llr(d2_m, pred_m, calib.mkv_log_sigma,
                                 calib.mkv_inter_mu, calib.mkv_inter_sigma);
    // Prevent a small Markov-2 residual from rescuing a strongly discordant CLR/GC match (and vice versa)
    if (l_c < -2.5 && l_m > 0.0) l_m = 0.0;
    if (l_m < -3.5 && l_c > 0.0) l_c = 0.0;
    return cfg.w_tnf_clr * l_c + cfg.w_tnf_mkv * l_m;
}

double llr_tnf_pair(const Contig& a, const Contig& b, const CalibParams& calib, const Config& cfg) {
    if (!a.has_tnf || !b.has_tnf) return 0.0;
    double d2_c = dist2_clr(a.tnf_clr, b.tnf_clr, calib);
    double d2_m = dist2_mkv(a.tnf_mkv, b.tnf_mkv);
    double la = std::max(100.0, static_cast<double>(a.n4));
    double lb = std::max(100.0, static_cast<double>(b.n4));
    return tnf_llr_from_d2(d2_c, d2_m, (1.0 / la) + (1.0 / lb), calib, cfg, false);
}

double llr_tnf_to_center(const Contig& c,
                         const float center_clr[K4_DIM],
                         const float center_mkv[K4_DIM],
                         double center_eff_len,
                         const CalibParams& calib,
                         const Config& cfg) {
    if (!c.has_tnf) return 0.0;
    double d2_c = dist2_clr(c.tnf_clr, center_clr, calib);
    double d2_m = dist2_mkv(c.tnf_mkv, center_mkv);
    double lc = std::max(100.0, static_cast<double>(c.n4));
    double lb = std::max(100.0, center_eff_len);
    return tnf_llr_from_d2(d2_c, d2_m, (1.0 / lc) + (1.0 / lb), calib, cfg, false);
}

double llr_tnf_clusters(const float a_clr[K4_DIM], const float a_mkv[K4_DIM], double a_eff_len,
                        const float b_clr[K4_DIM], const float b_mkv[K4_DIM], double b_eff_len,
                        const CalibParams& calib, const Config& cfg) {
    double d2_c = dist2_clr(a_clr, b_clr, calib);
    double d2_m = dist2_mkv(a_mkv, b_mkv);
    double la = std::max(100.0, a_eff_len);
    double lb = std::max(100.0, b_eff_len);
    return tnf_llr_from_d2(d2_c, d2_m, (1.0 / la) + (1.0 / lb), calib, cfg, true);
}

static inline double contig_log_depth_var(const Contig& c, int s, const CalibParams& calib) {
    double m = static_cast<double>(c.depth_mean[s]);
    double v = std::max(static_cast<double>(c.depth_var[s]), m);
    double L = std::max(100.0, static_cast<double>(c.length));
    double r_eff = std::min(L, calib.cov_read_eff[s]);
    double mc = m + calib.cov_c0;
    double v_pois = (r_eff * v) / (L * mc * mc);
    return calib.cov_phi[s] + v_pois;
}

static inline double student_t_llr_1d(double diff2, double var_intra, double var_inter, double df) {
    double chi2 = diff2 / std::max(var_intra, 1e-6);
    // Log Student-t density (up to shared constant)
    double ll0 = -0.5 * (df + 1.0) * std::log(1.0 + chi2 / df) - 0.5 * std::log(std::max(var_intra, 1e-6));
    // Inter-genome Gaussian log-density
    double z1 = diff2 / std::max(var_inter, 0.25);
    double ll1 = -0.5 * std::min(z1, 9.0) - 0.5 * std::log(std::max(var_inter, 0.25));
    return clampd(ll0 - ll1, -25.0, 6.0);
}

double llr_cov_pair(const Contig& a, const Contig& b, const CalibParams& calib) {
    if (!a.has_depth || !b.has_depth) return 0.0;
    double tot = 0.0;
    double c0 = calib.cov_c0;
    for (int s = 0; s < calib.n_samples; ++s) {
        if (!calib.cov_active[s]) continue;
        double za = std::log(static_cast<double>(a.depth_mean[s]) + c0);
        double zb = std::log(static_cast<double>(b.depth_mean[s]) + c0);
        double va = contig_log_depth_var(a, s, calib);
        double vb = contig_log_depth_var(b, s, calib);
        double d = za - zb;
        tot += student_t_llr_1d(d * d, va + vb, calib.cov_inter_var[s], calib.cov_df);
    }
    return tot;
}

double llr_cov_to_center(const Contig& c,
                         const std::vector<double>& center_z,
                         const std::vector<double>& center_var,
                         const CalibParams& calib,
                         double* out_chi2_max) {
    if (!c.has_depth) {
        if (out_chi2_max) *out_chi2_max = 0.0;
        return 0.0;
    }
    double tot = 0.0;
    double cmax = 0.0;
    double c0 = calib.cov_c0;
    for (int s = 0; s < calib.n_samples; ++s) {
        if (!calib.cov_active[s]) continue;
        double zc = std::log(static_cast<double>(c.depth_mean[s]) + c0);
        double vc = contig_log_depth_var(c, s, calib);
        double v_tot = vc + center_var[s];
        double d = zc - center_z[s];
        double chi2 = (d * d) / std::max(v_tot, 1e-6);
        if (chi2 > cmax) cmax = chi2;
        tot += student_t_llr_1d(d * d, v_tot, calib.cov_inter_var[s], calib.cov_df);
    }
    if (out_chi2_max) *out_chi2_max = cmax;
    return tot;
}

double llr_cov_ratio_to_center(const Contig& c,
                               const std::vector<double>& center_z,
                               const std::vector<double>& center_var,
                               const CalibParams& calib,
                               double* out_shift) {
    if (!c.has_depth || calib.n_samples < 2) {
        if (out_shift) *out_shift = 0.0;
        return 0.0;
    }
    double c0 = calib.cov_c0;
    double wsum = 0.0, dsum = 0.0;
    int active = 0;
    for (int s = 0; s < calib.n_samples; ++s) {
        if (!calib.cov_active[s]) continue;
        double zc = std::log(static_cast<double>(c.depth_mean[s]) + c0);
        double vc = contig_log_depth_var(c, s, calib) + center_var[s];
        double w = 1.0 / std::max(vc, 1e-6);
        dsum += w * (zc - center_z[s]);
        wsum += w;
        ++active;
    }
    if (active < 2 || wsum <= 0.0) {
        if (out_shift) *out_shift = 0.0;
        return 0.0;
    }
    double shift = dsum / wsum;
    if (out_shift) *out_shift = shift;
    double tot = 0.0;
    for (int s = 0; s < calib.n_samples; ++s) {
        if (!calib.cov_active[s]) continue;
        double zc = std::log(static_cast<double>(c.depth_mean[s]) + c0);
        double vc = contig_log_depth_var(c, s, calib) + center_var[s];
        double d = (zc - center_z[s]) - shift;
        tot += student_t_llr_1d(d * d, vc, calib.cov_inter_var[s], calib.cov_df);
    }
    return tot;
}

double link_boost_pair(int u, int v,
                       const std::vector<Contig>& contigs,
                       const BamData& bam,
                       const CalibParams& calib) {
    if (!bam.used || u < 0 || v < 0 || u >= static_cast<int>(bam.adj.size())) return 0.0;
    if (u == v) return 0.0;
    const auto& nbrs = bam.adj[u];
    for (const auto& pr : nbrs) {
        if (pr.first == v) {
            const LinkEdge& e = bam.edges[pr.second];
            uint32_t bi = e.pe_bi();
            uint32_t sa = e.sa_tot();
            if (bi == 0 && sa == 0) return 0.0;
            // Downweight ambiguous multi-mapping endpoints
            double rep_pen = 1.0;
            if (contigs[u].low_mapq_frac > 0.5f || contigs[v].low_mapq_frac > 0.5f) {
                rep_pen = 0.35;
            }
            // Depth-normalized expectation: high-coverage genomes produce more accidental links
            double d_u = std::max(1.0, contigs[u].total_depth);
            double d_v = std::max(1.0, contigs[v].total_depth);
            double d_bar = 0.5 * (d_u + d_v);
            double scale = std::max(1.0, d_bar / (20.0 * std::max(1, calib.n_samples)));
            double boost = 0.0;
            if (bi >= 2) {
                boost += 3.0 * std::log1p(static_cast<double>(bi) / scale);
            } else if (bi == 1 && d_bar <= 30.0) {
                boost += 1.0;
            }
            if (sa >= 2) {
                boost += 3.5 * std::log1p(static_cast<double>(sa) / scale);
            } else if (sa == 1 && d_bar <= 15.0) {
                boost += 0.6;
            }
            return std::min(12.0, boost * rep_pen);
        }
    }
    return 0.0;
}

static void fit_power_law_noise(const std::vector<double>& inv_l,
                                const std::vector<double>& d2,
                                double default_alpha, double default_beta, double floor_val,
                                double& out_alpha, double& out_beta, double& out_log_sigma) {
    if (d2.size() < 20) {
        out_alpha = default_alpha;
        out_beta = default_beta;
        out_log_sigma = 0.45;
        return;
    }

    std::vector<size_t> ord(d2.size());
    std::iota(ord.begin(), ord.end(), 0);
    std::sort(ord.begin(), ord.end(), [&](size_t a, size_t b) { return inv_l[a] < inv_l[b]; });

    size_t n_bins = std::min<size_t>(8, std::max<size_t>(2, d2.size() / 20));
    std::vector<double> bx, by;
    for (size_t b = 0; b < n_bins; ++b) {
        size_t lo = (b * ord.size()) / n_bins;
        size_t hi = ((b + 1) * ord.size()) / n_bins;
        if (hi <= lo) continue;
        std::vector<double> xv, yv;
        xv.reserve(hi - lo);
        yv.reserve(hi - lo);
        for (size_t i = lo; i < hi; ++i) {
            xv.push_back(std::log(std::max(inv_l[ord[i]], 1e-7)));
            yv.push_back(std::log(std::max(d2[ord[i]], 1e-6)));
        }
        bx.push_back(median_inplace(xv));
        by.push_back(median_inplace(yv));
    }

    double x_min = *std::min_element(bx.begin(), bx.end());
    double x_max = *std::max_element(bx.begin(), bx.end());
    double beta = default_beta;
    double log_alpha = std::log(default_alpha);
    if (bx.size() >= 2 && (x_max - x_min) > 0.35) {
        double mx = 0.0, my = 0.0;
        for (size_t i = 0; i < bx.size(); ++i) { mx += bx[i]; my += by[i]; }
        mx /= bx.size();
        my /= bx.size();
        double num = 0.0, den = 0.0;
        for (size_t i = 0; i < bx.size(); ++i) {
            double dx = bx[i] - mx;
            num += dx * (by[i] - my);
            den += dx * dx;
        }
        beta = den > 1e-12 ? num / den : default_beta;
        beta = clampd(beta, 0.55, 1.0);
        log_alpha = my - beta * mx;
    } else {
        double mx = 0.0, my = 0.0;
        for (size_t i = 0; i < bx.size(); ++i) { mx += bx[i]; my += by[i]; }
        mx /= bx.size();
        my /= bx.size();
        beta = default_beta;
        log_alpha = my - beta * mx;
    }
    out_alpha = std::exp(clampd(log_alpha, -5.0, 18.0));
    out_beta = beta;

    // Re-center multiplicatively so median(d2 / pred) == 1.0
    std::vector<double> log_r;
    log_r.reserve(d2.size());
    for (size_t i = 0; i < d2.size(); ++i) {
        double p = predict_tnf_d2(out_alpha, out_beta, floor_val, inv_l[i]);
        log_r.push_back(std::log(std::max(d2[i], 1e-6) / std::max(p, 1e-6)));
    }
    double lmed = median_inplace(log_r);
    if (std::isfinite(lmed)) {
        out_alpha *= std::exp(lmed);
        for (double& r : log_r) r -= lmed;
    }
    // Fit right-tail sigma specifically (intra-genome log(d2) is right-skewed from operons/islands!)
    double sig_mad = mad_sigma(log_r, 0.0);
    double q90 = quantile_inplace(log_r, 0.90);
    double sig_right = q90 / 1.28155;
    out_log_sigma = clampd(std::max(sig_mad, sig_right), 0.52, 1.05);
}

void compute_features_and_calibrate(std::vector<Contig>& contigs,
                                    const std::vector<SplitSample>& splits,
                                    const BamData& bam,
                                    int n_samples,
                                    CalibParams& calib,
                                    const Config& cfg) {
    calib = CalibParams{};
    calib.n_samples = n_samples;
    for (int k = 0; k < K4_DIM; ++k) {
        calib.clr_dim_weight[k] = 1.0; // uniform variance across all 136 dims in Hellinger space
    }

    // 1) Compute TNF embeddings for every contig
    for (auto& c : contigs) {
        if (c.n4 >= 100) {
            embed_tnf_from_counts(c.c4, c.n4, c.tnf_clr, c.tnf_mkv);
            c.has_tnf = true;
        } else {
            c.has_tnf = false;
        }
    }

    // 2) Self-supervised split-contig TNF variance calibration
    std::vector<double> inv_l, d2c_vec, d2m_vec;
    inv_l.reserve(splits.size());
    d2c_vec.reserve(splits.size());
    d2m_vec.reserve(splits.size());

    // Also measure per-dimension within-genome variance for gentle shrinkage weighting
    double dim_var[K4_DIM]{};
    size_t n_sp = 0;

    for (const auto& sp : splits) {
        float ca[K4_DIM], ma[K4_DIM], cb[K4_DIM], mb[K4_DIM];
        embed_tnf_from_counts(sp.c4_a, sp.n4_a, ca, ma);
        embed_tnf_from_counts(sp.c4_b, sp.n4_b, cb, mb);
        double il = (1.0 / std::max(500.0, static_cast<double>(sp.n4_a))) +
                    (1.0 / std::max(500.0, static_cast<double>(sp.n4_b)));
        double dc = 0.0, dm = 0.0;
        for (int k = 0; k < K4_DIM; ++k) {
            double diff_c = static_cast<double>(ca[k]) - static_cast<double>(cb[k]);
            double diff_m = static_cast<double>(ma[k]) - static_cast<double>(mb[k]);
            dc += diff_c * diff_c;
            dm += diff_m * diff_m;
            dim_var[k] += diff_c * diff_c;
        }
        inv_l.push_back(il);
        d2c_vec.push_back(dc);
        d2m_vec.push_back(dm);
        ++n_sp;
    }

    // Apply conservative shrinkage variance weighting only when many split contigs exist
    if (n_sp >= 500) {
        double mean_v = 0.0;
        for (int k = 0; k < K4_DIM; ++k) {
            dim_var[k] /= static_cast<double>(n_sp);
            mean_v += dim_var[k];
        }
        mean_v /= K4_DIM;
        double shrink = 0.50; // 50% shrinkage toward uniform prevents overfitting
        for (int k = 0; k < K4_DIM; ++k) {
            double v_shr = (1.0 - shrink) * dim_var[k] + shrink * mean_v;
            double ratio = mean_v / std::max(v_shr, 1e-6);
            calib.clr_dim_weight[k] = clampd(ratio, 0.5, 2.0);
        }
        // Recompute d2c_vec with weighted metric
        d2c_vec.clear();
        for (const auto& sp : splits) {
            float ca[K4_DIM], ma[K4_DIM], cb[K4_DIM], mb[K4_DIM];
            embed_tnf_from_counts(sp.c4_a, sp.n4_a, ca, ma);
            embed_tnf_from_counts(sp.c4_b, sp.n4_b, cb, mb);
            d2c_vec.push_back(dist2_clr(ca, cb, calib));
        }
    }

    calib.clr_floor = 1.5;
    calib.clr_cluster_floor = 0.45;
    calib.mkv_floor = 0.60;
    calib.mkv_cluster_floor = 0.18;
    fit_power_law_noise(inv_l, d2c_vec, 12000.0, 0.85, calib.clr_cluster_floor,
                        calib.clr_alpha, calib.clr_beta, calib.clr_log_sigma);
    fit_power_law_noise(inv_l, d2m_vec, 5000.0, 0.85, calib.mkv_cluster_floor,
                        calib.mkv_alpha, calib.mkv_beta, calib.mkv_log_sigma);

    // 3) Between-genome TNF distance distribution from deterministic pairs of long contigs
    std::vector<int> long_idx;
    for (size_t i = 0; i < contigs.size(); ++i) {
        if (contigs[i].has_tnf && contigs[i].length >= 8000) long_idx.push_back(static_cast<int>(i));
    }
    if (long_idx.size() < 20) {
        long_idx.clear();
        for (size_t i = 0; i < contigs.size(); ++i) {
            if (contigs[i].has_tnf && contigs[i].length >= 3000) long_idx.push_back(static_cast<int>(i));
        }
    }
    if (long_idx.size() < 10) {
        long_idx.clear();
        for (size_t i = 0; i < contigs.size(); ++i) {
            if (contigs[i].has_tnf) long_idx.push_back(static_cast<int>(i));
        }
    }
    // Sort deterministically by contig ID so sampling is input-order independent
    std::sort(long_idx.begin(), long_idx.end(), [&](int a, int b) {
        return contigs[a].id < contigs[b].id;
    });

    std::vector<double> rand_lc, rand_lm;
    size_t nl = long_idx.size();
    if (nl >= 2) {
        size_t max_pairs = 12000;
        if (nl * (nl - 1) / 2 <= max_pairs) {
            for (size_t i = 0; i < nl; ++i) {
                for (size_t j = i + 1; j < nl; ++j) {
                    const Contig& a = contigs[long_idx[i]];
                    const Contig& b = contigs[long_idx[j]];
                    rand_lc.push_back(std::log(std::max(1e-6, dist2_clr(a.tnf_clr, b.tnf_clr, calib))));
                    rand_lm.push_back(std::log(std::max(1e-6, dist2_mkv(a.tnf_mkv, b.tnf_mkv))));
                }
            }
        } else {
            SplitMix64 rng(cfg.seed ^ 0x123456789abcdefULL);
            rand_lc.reserve(max_pairs);
            rand_lm.reserve(max_pairs);
            for (size_t t = 0; t < max_pairs; ++t) {
                size_t i = rng.next() % nl;
                size_t j = rng.next() % (nl - 1);
                if (j >= i) ++j;
                const Contig& a = contigs[long_idx[i]];
                const Contig& b = contigs[long_idx[j]];
                rand_lc.push_back(std::log(std::max(1e-6, dist2_clr(a.tnf_clr, b.tnf_clr, calib))));
                rand_lm.push_back(std::log(std::max(1e-6, dist2_mkv(a.tnf_mkv, b.tnf_mkv))));
            }
        }
    }

    if (!rand_lc.empty()) {
        // Use median (conservative against GC-spread distortion)
        double qc = quantile_inplace(rand_lc, 0.50);
        double qm = quantile_inplace(rand_lm, 0.50);
        calib.clr_inter_mu = std::max(qc, std::log(std::max(calib.clr_floor * 4.0, 1e-4)));
        calib.mkv_inter_mu = std::max(qm, std::log(std::max(calib.mkv_floor * 4.0, 1e-4)));
        double sc = quantile_inplace(rand_lc, 0.85) - quantile_inplace(rand_lc, 0.50);
        double sm = quantile_inplace(rand_lm, 0.85) - quantile_inplace(rand_lm, 0.50);
        calib.clr_inter_sigma = clampd(sc / 1.0364, 0.45, 1.60);
        calib.mkv_inter_sigma = clampd(sm / 1.0364, 0.45, 1.60);
    }

    // Estimate overall dispersion v/m from depth table for smart default phi when BAMs are absent
    std::vector<double> vmrs;
    for (int idx : long_idx) {
        if (!contigs[idx].has_depth) continue;
        for (int s = 0; s < n_samples; ++s) {
            if (contigs[idx].depth_mean[s] >= 5.0f) {
                vmrs.push_back(static_cast<double>(contigs[idx].depth_var[s]) /
                               static_cast<double>(contigs[idx].depth_mean[s]));
            }
        }
    }
    double med_vmr = vmrs.empty() ? 1.2 : median_inplace(vmrs);
    double default_phi = (med_vmr >= 1.8) ? 0.010 : 0.005;

    // Self-supervised effective read-length autocorrelation estimator when BAMs are absent:
    // uses nearest-TNF-neighbor mid-length contigs [6 kb, 40 kb] to distinguish short-read (~150 bp)
    // from long-read HiFi-like (~5-15 kb) coverage autocorrelation noise.
    double inferred_r_eff = 200.0;
    {
        bool any_bam_valid = false;
        if (bam.used) {
            for (int s = 0; s < n_samples && s < static_cast<int>(bam.sample_stats.size()); ++s) {
                if (bam.sample_stats[s].valid) any_bam_valid = true;
            }
        }
        if (!any_bam_valid && n_samples > 0) {
            std::vector<int> mid_idx;
            for (size_t i = 0; i < contigs.size(); ++i) {
                const auto& c = contigs[i];
                if (c.has_tnf && c.has_depth && c.length >= 6000 && c.length <= 40000) {
                    double mx = 0.0;
                    for (int s = 0; s < n_samples; ++s) mx = std::max(mx, static_cast<double>(c.depth_mean[s]));
                    if (mx >= 4.0) mid_idx.push_back(static_cast<int>(i));
                }
            }
            std::sort(mid_idx.begin(), mid_idx.end(), [&](int a, int b) {
                return contigs[a].id < contigs[b].id;
            });
            if (mid_idx.size() > 400) {
                std::vector<int> sub;
                sub.reserve(400);
                for (size_t i = 0; i < 400; ++i) {
                    sub.push_back(mid_idx[(i * (mid_idx.size() - 1)) / 399]);
                }
                mid_idx.swap(sub);
            }
            if (mid_idx.size() >= 15) {
                std::vector<double> ratios;
                ratios.reserve(mid_idx.size() * n_samples);
                for (size_t i = 0; i < mid_idx.size(); ++i) {
                    int ui = mid_idx[i];
                    int best_j = -1;
                    double best_d2 = 1e18;
                    for (size_t j = 0; j < mid_idx.size(); ++j) {
                        if (i == j) continue;
                        double d2 = dist2_clr(contigs[ui].tnf_clr, contigs[mid_idx[j]].tnf_clr, calib);
                        if (d2 < best_d2) { best_d2 = d2; best_j = mid_idx[j]; }
                    }
                    if (best_j < 0) continue;
                    const Contig& a = contigs[ui];
                    const Contig& b = contigs[best_j];
                    // Require nearest TNF neighbor to actually look plausibly same-genome
                    double il_ab = (1.0 / std::max(100.0, static_cast<double>(a.n4))) +
                                   (1.0 / std::max(100.0, static_cast<double>(b.n4)));
                    double pred_ab = predict_tnf_d2(calib.clr_alpha, calib.clr_beta, calib.clr_floor, il_ab);
                    if (best_d2 > 2.8 * pred_ab) continue;

                    // On multi-sample datasets, ensure other samples also agree roughly so different genomes
                    // sharing similar GC/TNF cannot inflate inferred read length.
                    if (n_samples >= 2) {
                        int n_bad_other = 0;
                        for (int s = 0; s < n_samples; ++s) {
                            double ma = static_cast<double>(a.depth_mean[s]);
                            double mb = static_cast<double>(b.depth_mean[s]);
                            if (ma < 2.0 && mb < 2.0) continue;
                            if (std::abs(std::log((ma + 0.5) / (mb + 0.5))) > 0.70) ++n_bad_other;
                        }
                        if (n_bad_other > 0) continue;
                    }

                    for (int s = 0; s < n_samples; ++s) {
                        double ma = static_cast<double>(a.depth_mean[s]);
                        double mb = static_cast<double>(b.depth_mean[s]);
                        if (ma < 4.0 || mb < 4.0) continue;
                        double d = std::log((ma + 0.5) / (mb + 0.5));
                        if (std::abs(d) > 0.65) continue;
                        double va = std::max(static_cast<double>(a.depth_var[s]), ma);
                        double vb = std::max(static_cast<double>(b.depth_var[s]), mb);
                        double v_base = va / (static_cast<double>(a.length) * (ma + 0.5) * (ma + 0.5)) +
                                        vb / (static_cast<double>(b.length) * (mb + 0.5) * (mb + 0.5));
                        if (v_base > 0.0) {
                            ratios.push_back(std::max(0.0, d * d - 2.0 * 0.0025) / v_base);
                        }
                    }
                }
                if (ratios.size() >= 25) {
                    double p25 = quantile_inplace(ratios, 0.25);
                    double med_r = median_inplace(ratios);
                    // median(Z^2) ~= 0.4549 * E[Z^2] => scale factor 2.198
                    if (p25 > 100.0 && med_r > 800.0) {
                        inferred_r_eff = clampd(med_r * 2.198, 200.0, 15000.0);
                    }
                }
            }
        }
    }

    // 4) Coverage calibration per sample
    calib.cov_phi.assign(n_samples, default_phi);
    calib.cov_read_eff.assign(n_samples, inferred_r_eff);
    calib.cov_inter_var.assign(n_samples, 1.0);
    calib.cov_active.assign(n_samples, false);

    for (int s = 0; s < n_samples; ++s) {
        double r_eff = inferred_r_eff;
        double phi = default_phi;
        if (bam.used && s < static_cast<int>(bam.sample_stats.size()) && bam.sample_stats[s].valid) {
            const auto& bs = bam.sample_stats[s];
            r_eff = std::max(100.0, bs.read_len_med);
            if (bs.emp_read_eff > r_eff) r_eff = bs.emp_read_eff;
            if (bs.emp_phi >= 0.0) {
                phi = clampd(bs.emp_phi, 0.004, 0.25);
            }
        }
        calib.cov_read_eff[s] = r_eff;
        calib.cov_phi[s] = phi;

        // Check sample informativeness (variance across long contigs)
        std::vector<double> zs;
        zs.reserve(long_idx.size());
        int n_nonzero = 0;
        for (int idx : long_idx) {
            if (!contigs[idx].has_depth) continue;
            double m = static_cast<double>(contigs[idx].depth_mean[s]);
            if (m >= 0.5) ++n_nonzero;
            zs.push_back(std::log(m + calib.cov_c0));
        }
        if (zs.size() >= 2 && n_nonzero >= 1) {
            double med = median_inplace(zs);
            double mad = mad_sigma(zs, med);
            double mean = 0.0;
            for (double z : zs) mean += z;
            mean /= zs.size();
            double var = 0.0;
            for (double z : zs) var += (z - mean) * (z - mean);
            var /= zs.size();
            double v_est = std::max(var, mad * mad);
            calib.cov_inter_var[s] = clampd(v_est, 0.09, 16.0);
            // Active even in 1-sample mode if there's any coverage spread
            calib.cov_active[s] = (v_est > 0.0025);
        }
    }
    // Guarantee at least one active sample if depths exist
    bool any_active = false;
    for (bool b : calib.cov_active) any_active = any_active || b;
    if (!any_active && n_samples > 0) {
        for (int s = 0; s < n_samples; ++s) calib.cov_active[s] = true;
    }

    std::cerr << "[calib] splits=" << splits.size()
              << " clr_a=" << calib.clr_alpha << " clr_b=" << calib.clr_beta
              << " clr_lsig=" << calib.clr_log_sigma << " clr_inter=" << calib.clr_inter_mu
              << " mkv_a=" << calib.mkv_alpha << " mkv_b=" << calib.mkv_beta
              << " mkv_inter=" << calib.mkv_inter_mu << " med_vmr=" << med_vmr << "\n";
    for (int s = 0; s < n_samples; ++s) {
        std::cerr << "[calib] sample[" << s << "] active=" << calib.cov_active[s]
                  << " phi=" << calib.cov_phi[s] << " r_eff=" << calib.cov_read_eff[s]
                  << " inter_var=" << calib.cov_inter_var[s] << "\n";
    }
}

} // namespace stratabin
