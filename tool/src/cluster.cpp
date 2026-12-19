#include "cluster.hpp"
#include "features.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <thread>
#include <unordered_map>
#include <unordered_set>

namespace stratabin {

namespace {

struct SparseGraph {
    int n = 0;
    std::vector<std::vector<std::pair<int, double>>> adj;
    std::vector<double> node_w; // CPM node weight (1.0 per node)
};

// Deterministic Leiden algorithm with CPM objective (Traag et al., 2019).
static std::vector<int> leiden_cpm(const SparseGraph& g, double gamma, int max_passes = 10) {
    int n = g.n;
    std::vector<int> comm(n);
    std::iota(comm.begin(), comm.end(), 0);
    if (n == 0) return comm;

    // Recursive aggregation helper
    std::vector<int> cur_n_comm(n);
    std::vector<double> comm_w = g.node_w;

    auto move_nodes = [&](const SparseGraph& gr, std::vector<int>& c, std::vector<double>& cw) {
        bool moved_any = false;
        std::vector<double> nbr_w(gr.n, 0.0);
        std::vector<int> touched;
        touched.reserve(64);
        std::vector<int> mark(gr.n, 0);
        int stamp = 1;

        for (int iter = 0; iter < 15; ++iter) {
            bool moved_iter = false;
            for (int u = 0; u < gr.n; ++u) {
                int cu = c[u];
                double wu = gr.node_w[u];
                ++stamp;
                touched.clear();
                for (const auto& pr : gr.adj[u]) {
                    int cv = c[pr.first];
                    if (mark[cv] != stamp) {
                        mark[cv] = stamp;
                        nbr_w[cv] = 0.0;
                        touched.push_back(cv);
                    }
                    nbr_w[cv] += pr.second;
                }
                double w_to_cu = (mark[cu] == stamp) ? nbr_w[cu] : 0.0;
                double cu_w_without = cw[cu] - wu;
                double best_gain = 0.0;
                int best_c = cu;

                // Deterministic tie-breaking by smaller community index
                std::sort(touched.begin(), touched.end());
                for (int cv : touched) {
                    if (cv == cu) continue;
                    double gain = (nbr_w[cv] - w_to_cu) - gamma * wu * (cw[cv] - cu_w_without);
                    if (gain > best_gain + 1e-12) {
                        best_gain = gain;
                        best_c = cv;
                    }
                }
                if (best_c != cu) {
                    cw[cu] -= wu;
                    cw[best_c] += wu;
                    c[u] = best_c;
                    moved_iter = true;
                    moved_any = true;
                }
            }
            if (!moved_iter) break;
        }
        return moved_any;
    };

    // Refine each community into guaranteed well-connected sub-communities
    auto refine_partition = [&](const SparseGraph& gr, const std::vector<int>& outer_c) {
        std::vector<int> ref_c(gr.n);
        std::iota(ref_c.begin(), ref_c.end(), 0);
        std::vector<double> rw = gr.node_w;

        // Track members per outer community
        std::vector<std::vector<int>> members(gr.n);
        for (int u = 0; u < gr.n; ++u) members[outer_c[u]].push_back(u);

        // Degree within outer community
        std::vector<double> deg_outer(gr.n, 0.0);
        for (int u = 0; u < gr.n; ++u) {
            int cu = outer_c[u];
            double s = 0.0;
            for (const auto& pr : gr.adj[u]) {
                if (outer_c[pr.first] == cu) s += pr.second;
            }
            deg_outer[u] = s;
        }

        std::vector<double> outer_vol(gr.n, 0.0);
        for (int u = 0; u < gr.n; ++u) outer_vol[outer_c[u]] += gr.node_w[u];

        std::vector<double> nbr_w(gr.n, 0.0);
        std::vector<int> mark(gr.n, 0);
        std::vector<int> touched;
        int stamp = 1;

        for (int oc = 0; oc < gr.n; ++oc) {
            const auto& mem = members[oc];
            if (mem.size() <= 1) continue;
            // Track internal cut weight of each refined community to rest of outer community
            std::unordered_map<int, double> sub_ext;
            for (int u : mem) sub_ext[u] = deg_outer[u];

            for (int u : mem) {
                if (ref_c[u] != u || std::abs(rw[u] - gr.node_w[u]) > 1e-12) continue;
                // Only consider merging singleton well-connected nodes
                if (deg_outer[u] < gamma * gr.node_w[u] * (outer_vol[oc] - gr.node_w[u]) - 1e-12) {
                    continue;
                }
                ++stamp;
                touched.clear();
                for (const auto& pr : gr.adj[u]) {
                    int v = pr.first;
                    if (outer_c[v] != oc) continue;
                    int rv = ref_c[v];
                    if (rv == u) continue;
                    if (mark[rv] != stamp) {
                        mark[rv] = stamp;
                        nbr_w[rv] = 0.0;
                        touched.push_back(rv);
                    }
                    nbr_w[rv] += pr.second;
                }
                std::sort(touched.begin(), touched.end());
                int best_r = -1;
                double best_gain = 0.0;
                for (int rv : touched) {
                    // Well-connectedness condition from Leiden
                    double vol_r = rw[rv];
                    if (sub_ext[rv] < gamma * vol_r * (outer_vol[oc] - vol_r) - 1e-12) continue;
                    double gain = nbr_w[rv] - gamma * gr.node_w[u] * vol_r;
                    if (gain > best_gain + 1e-12) {
                        best_gain = gain;
                        best_r = rv;
                    }
                }
                if (best_r >= 0) {
                    double w_to_best = nbr_w[best_r];
                    sub_ext[best_r] = sub_ext[best_r] + deg_outer[u] - 2.0 * w_to_best;
                    rw[best_r] += gr.node_w[u];
                    rw[u] = 0.0;
                    ref_c[u] = best_r;
                }
            }
        }
        return ref_c;
    };

    // Compact IDs helper
    auto compact_ids = [](const std::vector<int>& v, std::vector<int>& out, int& n_out) {
        std::unordered_map<int, int> mp;
        out.resize(v.size());
        n_out = 0;
        for (size_t i = 0; i < v.size(); ++i) {
            auto it = mp.find(v[i]);
            if (it == mp.end()) {
                int id = n_out++;
                mp[v[i]] = id;
                out[i] = id;
            } else {
                out[i] = it->second;
            }
        }
    };

    // Iterative coarsening levels
    SparseGraph cur_g = g;
    std::vector<int> orig_to_cur(n);
    std::iota(orig_to_cur.begin(), orig_to_cur.end(), 0);

    for (int pass = 0; pass < max_passes; ++pass) {
        std::vector<int> outer(cur_g.n);
        std::iota(outer.begin(), outer.end(), 0);
        std::vector<double> ow = cur_g.node_w;
        bool moved = move_nodes(cur_g, outer, ow);
        if (!moved) break;

        std::vector<int> outer_comp;
        int n_outer = 0;
        compact_ids(outer, outer_comp, n_outer);
        if (n_outer == cur_g.n) break;

        std::vector<int> ref = refine_partition(cur_g, outer_comp);
        std::vector<int> ref_comp;
        int n_ref = 0;
        compact_ids(ref, ref_comp, n_ref);

        // Update mapping from original nodes to refined nodes
        for (int i = 0; i < n; ++i) {
            orig_to_cur[i] = ref_comp[orig_to_cur[i]];
        }

        if (n_ref == cur_g.n || n_ref <= 1) break;

        // Aggregate graph by ref_comp
        SparseGraph next_g;
        next_g.n = n_ref;
        next_g.node_w.assign(n_ref, 0.0);
        next_g.adj.resize(n_ref);
        for (int u = 0; u < cur_g.n; ++u) {
            next_g.node_w[ref_comp[u]] += cur_g.node_w[u];
        }
        std::vector<std::unordered_map<int, double>> edge_acc(n_ref);
        for (int u = 0; u < cur_g.n; ++u) {
            int ru = ref_comp[u];
            for (const auto& pr : cur_g.adj[u]) {
                int rv = ref_comp[pr.first];
                if (ru == rv) continue;
                edge_acc[ru][rv] += pr.second;
            }
        }
        for (int u = 0; u < n_ref; ++u) {
            next_g.adj[u].reserve(edge_acc[u].size());
            for (const auto& kv : edge_acc[u]) {
                next_g.adj[u].push_back({kv.first, kv.second});
            }
            std::sort(next_g.adj[u].begin(), next_g.adj[u].end());
        }
        cur_g = std::move(next_g);
    }

    int n_final = 0;
    std::vector<int> final_comm;
    compact_ids(orig_to_cur, final_comm, n_final);
    return final_comm;
}

struct ClusterStats {
    int id = -1;
    bool alive = false;
    std::vector<int> members;
    uint64_t total_bp = 0;
    uint64_t total_n4 = 0;
    uint32_t sum_c4[K4_DIM]{};
    float center_clr[K4_DIM]{};
    float center_mkv[K4_DIM]{};
    double center_gc = 0.5;
    std::vector<double> center_z;
    std::vector<double> center_var;
    bool has_tnf = false;
    bool has_depth = false;
};

static ClusterStats build_cluster_stats(int cid,
                                        const std::vector<int>& members,
                                        const std::vector<Contig>& contigs,
                                        const CalibParams& calib) {
    ClusterStats st;
    st.id = cid;
    st.alive = !members.empty();
    st.members = members;
    if (members.empty()) return st;

    uint64_t acc_c4[K4_DIM]{};
    double gc_num = 0.0, gc_den = 0.0;
    for (int idx : members) {
        const Contig& c = contigs[idx];
        st.total_bp += c.length;
        st.total_n4 += c.n4;
        for (int k = 0; k < K4_DIM; ++k) acc_c4[k] += c.c4[k];
        gc_num += static_cast<double>(c.valid_bases) * c.gc;
        gc_den += static_cast<double>(c.valid_bases);
    }
    if (st.total_n4 >= 100) {
        // Clamp counts safely to uint32_t proportionally if a huge cluster exceeds 4e9 4-mers
        double scale = 1.0;
        if (st.total_n4 > 2000000000ULL) {
            scale = 2000000000.0 / static_cast<double>(st.total_n4);
        }
        uint64_t sn = 0;
        for (int k = 0; k < K4_DIM; ++k) {
            st.sum_c4[k] = static_cast<uint32_t>(std::llround(acc_c4[k] * scale));
            sn += st.sum_c4[k];
        }
        embed_tnf_from_counts(st.sum_c4, std::max<uint64_t>(1, sn), st.center_clr, st.center_mkv);
        st.has_tnf = true;
    }
    st.center_gc = gc_den > 0.0 ? gc_num / gc_den : 0.5;

    int S = calib.n_samples;
    st.center_z.assign(S, 0.0);
    st.center_var.assign(S, 0.01);
    double c0 = calib.cov_c0;
    bool any_d = false;
    for (int s = 0; s < S; ++s) {
        double wsum = 0.0, zw = 0.0;
        std::vector<std::pair<double, double>> vals; // (z, weight)
        vals.reserve(members.size());
        for (int idx : members) {
            const Contig& c = contigs[idx];
            if (!c.has_depth) continue;
            any_d = true;
            double m = static_cast<double>(c.depth_mean[s]);
            double v = std::max(static_cast<double>(c.depth_var[s]), m);
            double L = std::max(100.0, static_cast<double>(c.length));
            double r_eff = std::min(L, calib.cov_read_eff[s]);
            double mc = m + c0;
            double vc = calib.cov_phi[s] + (r_eff * v) / (L * mc * mc);
            double w = 1.0 / std::max(vc, 1e-6);
            double z = std::log(mc);
            vals.push_back({z, w});
            wsum += w;
            zw += w * z;
        }
        if (wsum > 0.0) {
            // Length/precision-weighted median resists rare 2x repeat contigs inside a cluster
            std::sort(vals.begin(), vals.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            double half = 0.5 * wsum;
            double cum = 0.0;
            double med = zw / wsum;
            for (const auto& pr : vals) {
                cum += pr.second;
                if (cum >= half) { med = pr.first; break; }
            }
            // Refine with Huber/inlier weighted mean around weighted median
            double iwsum = 0.0, izw = 0.0;
            for (const auto& pr : vals) {
                if (std::abs(pr.first - med) <= 0.65) {
                    iwsum += pr.second;
                    izw += pr.second * pr.first;
                }
            }
            st.center_z[s] = iwsum > 0.0 ? izw / iwsum : med;
            // Cluster mean retains a conservative fraction of biological variance
            double samp_v = iwsum > 0.0 ? 1.0 / iwsum : calib.cov_phi[s];
            st.center_var[s] = std::min(calib.cov_phi[s], 0.15 * calib.cov_phi[s] + samp_v);
        } else {
            st.center_z[s] = std::log(c0);
            st.center_var[s] = calib.cov_phi[s];
        }
    }
    st.has_depth = any_d;
    return st;
}

static double pair_core_llr(int u, int v,
                            const std::vector<Contig>& contigs,
                            const BamData& bam,
                            const CalibParams& calib,
                            const Config& cfg,
                            bool* hard_reject = nullptr) {
    const Contig& a = contigs[u];
    const Contig& b = contigs[v];

    // Fast depth incompatibility pre-filter before expensive 272-dim TNF scoring
    if (hard_reject) {
        *hard_reject = false;
        if (a.has_depth && b.has_depth) {
            double c0 = calib.cov_c0;
            for (int s = 0; s < calib.n_samples; ++s) {
                if (!calib.cov_active[s]) continue;
                double ma = static_cast<double>(a.depth_mean[s]);
                double mb = static_cast<double>(b.depth_mean[s]);
                double va = std::max(static_cast<double>(a.depth_var[s]), ma);
                double vb = std::max(static_cast<double>(b.depth_var[s]), mb);
                double La = std::max(100.0, static_cast<double>(a.length));
                double Lb = std::max(100.0, static_cast<double>(b.length));
                double ra = std::min(La, calib.cov_read_eff[s]);
                double rb = std::min(Lb, calib.cov_read_eff[s]);
                double mca = ma + c0, mcb = mb + c0;
                double vt = 2.0 * calib.cov_phi[s] + (ra * va) / (La * mca * mca) + (rb * vb) / (Lb * mcb * mcb);
                double d = std::log(mca) - std::log(mcb);
                if ((d * d) / std::max(vt, 1e-6) > 16.0) {
                    *hard_reject = true;
                    return -100.0;
                }
            }
        }
    }

    double l_tnf = llr_tnf_pair(a, b, calib, cfg);
    if (hard_reject && l_tnf < -6.0) {
        *hard_reject = true;
        return l_tnf;
    }
    double l_cov = llr_cov_pair(a, b, calib);
    double l_lnk = cfg.w_link * link_boost_pair(u, v, contigs, bam, calib);
    return l_tnf + cfg.w_cov * l_cov + l_lnk;
}

static void generate_candidates(const std::vector<int>& core_idx,
                                const std::vector<Contig>& contigs,
                                const BamData& bam,
                                const CalibParams& calib,
                                const Config& cfg,
                                std::vector<std::vector<int>>& cand) {
    int nc = static_cast<int>(core_idx.size());
    cand.assign(nc, {});

    // Map global contig idx -> core local idx
    std::vector<int> g2l(contigs.size(), -1);
    for (int i = 0; i < nc; ++i) g2l[core_idx[i]] = i;

    if (nc <= 4000) {
        // Exact all-pairs for small/medium assemblies
        for (int i = 0; i < nc; ++i) {
            cand[i].reserve(nc - 1);
            for (int j = 0; j < nc; ++j) {
                if (i != j) cand[i].push_back(j);
            }
        }
        return;
    }

    // Multi-axis sorted-window candidate generation + BAM neighbors for large assemblies
    std::vector<std::vector<int>> tmp(nc);
    auto add_axis = [&](const std::vector<double>& keys, int half_win) {
        std::vector<int> ord(nc);
        std::iota(ord.begin(), ord.end(), 0);
        std::sort(ord.begin(), ord.end(), [&](int a, int b) {
            if (keys[a] != keys[b]) return keys[a] < keys[b];
            return a < b;
        });
        for (int pos = 0; pos < nc; ++pos) {
            int u = ord[pos];
            int lo = std::max(0, pos - half_win);
            int hi = std::min(nc - 1, pos + half_win);
            for (int q = lo; q <= hi; ++q) {
                if (q != pos) tmp[u].push_back(ord[q]);
            }
        }
    };

    std::vector<double> keys(nc, 0.0);
    // Axis 0: total log depth
    for (int i = 0; i < nc; ++i) keys[i] = std::log(contigs[core_idx[i]].total_depth + calib.cov_c0);
    add_axis(keys, 80);

    // Axis 1: GC
    for (int i = 0; i < nc; ++i) keys[i] = contigs[core_idx[i]].gc;
    add_axis(keys, 60);

    // Per-sample axes (up to 4 active samples)
    int added_s = 0;
    for (int s = 0; s < calib.n_samples && added_s < 4; ++s) {
        if (!calib.cov_active[s]) continue;
        for (int i = 0; i < nc; ++i) {
            const Contig& c = contigs[core_idx[i]];
            keys[i] = c.has_depth ? std::log(static_cast<double>(c.depth_mean[s]) + calib.cov_c0) : 0.0;
        }
        add_axis(keys, 60);
        ++added_s;
    }

    // 6 deterministic random projections on (active log depths + TNF CLR)
    SplitMix64 rng(cfg.seed ^ 0x51a7ab17ULL);
    int n_proj = 6;
    for (int p = 0; p < n_proj; ++p) {
        double w_tnf[K4_DIM];
        std::vector<double> w_cov(calib.n_samples, 0.0);
        for (int k = 0; k < K4_DIM; ++k) w_tnf[k] = rng.uniform01() * 2.0 - 1.0;
        for (int s = 0; s < calib.n_samples; ++s) {
            if (calib.cov_active[s]) w_cov[s] = (rng.uniform01() * 2.0 - 1.0) * 1.5;
        }
        for (int i = 0; i < nc; ++i) {
            const Contig& c = contigs[core_idx[i]];
            double val = 0.0;
            if (c.has_tnf) {
                for (int k = 0; k < K4_DIM; ++k) val += w_tnf[k] * c.tnf_clr[k];
            }
            if (c.has_depth) {
                for (int s = 0; s < calib.n_samples; ++s) {
                    if (calib.cov_active[s]) {
                        val += w_cov[s] * std::log(static_cast<double>(c.depth_mean[s]) + calib.cov_c0);
                    }
                }
            }
            keys[i] = val;
        }
        add_axis(keys, 50);
    }

    // Always add BAM-linked neighbors
    if (bam.used) {
        for (int i = 0; i < nc; ++i) {
            int gu = core_idx[i];
            for (const auto& pr : bam.adj[gu]) {
                int lv = g2l[pr.first];
                if (lv >= 0 && lv != i) tmp[i].push_back(lv);
            }
        }
    }

    // Deduplicate deterministically
    for (int i = 0; i < nc; ++i) {
        auto& v = tmp[i];
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
        cand[i] = std::move(v);
    }
}

// Compute inter-cluster link evidence (pe_bi sum, sa sum, unique strong pairs)
struct ClusterLinkInfo {
    uint64_t pe_bi = 0;
    uint64_t sa_tot = 0;
    int n_pairs = 0;
    double depth_bar = 1.0;
};

static double cluster_link_boost(const ClusterLinkInfo& info, const CalibParams& calib) {
    if (info.pe_bi == 0 && info.sa_tot == 0) return 0.0;
    double scale = std::max(1.0, info.depth_bar / (20.0 * std::max(1, calib.n_samples)));
    double boost = 0.0;
    if (info.pe_bi >= 2) {
        boost += 3.0 * std::log1p(static_cast<double>(info.pe_bi) / scale);
    } else if (info.pe_bi == 1 && info.depth_bar <= 30.0) {
        boost += 0.8;
    }
    if (info.sa_tot >= 2) {
        boost += 3.5 * std::log1p(static_cast<double>(info.sa_tot) / scale);
    }
    return std::min(14.0, boost);
}

static double cluster_merge_llr(const ClusterStats& a, const ClusterStats& b,
                                const ClusterLinkInfo* link_info,
                                const std::vector<Contig>& contigs,
                                const CalibParams& calib, const Config& cfg,
                                bool& hard_reject,
                                double* out_max_chi2 = nullptr) {
    hard_reject = false;
    double l_tnf = 0.0;
    if (a.has_tnf && b.has_tnf) {
        l_tnf = llr_tnf_clusters(a.center_clr, a.center_mkv, static_cast<double>(a.total_n4),
                                 b.center_clr, b.center_mkv, static_cast<double>(b.total_n4),
                                 calib, cfg);
    }

    double l_cov = 0.0;
    double max_chi2 = 0.0;
    if (a.has_depth && b.has_depth) {
        for (int s = 0; s < calib.n_samples; ++s) {
            if (!calib.cov_active[s]) continue;
            double v_tot = a.center_var[s] + b.center_var[s] + 0.10 * calib.cov_phi[s];
            double d = a.center_z[s] - b.center_z[s];
            double chi2 = (d * d) / std::max(v_tot, 1e-6);
            if (chi2 > max_chi2) max_chi2 = chi2;
            double ll0 = -0.5 * (calib.cov_df + 1.0) * std::log(1.0 + chi2 / calib.cov_df) -
                         0.5 * std::log(std::max(v_tot, 1e-6));
            double z1 = (d * d) / std::max(calib.cov_inter_var[s], 0.25);
            double ll1 = -0.5 * std::min(z1, 9.0) - 0.5 * std::log(std::max(calib.cov_inter_var[s], 0.25));
            l_cov += clampd(ll0 - ll1, -25.0, 6.0);
        }
    }
    if (out_max_chi2) *out_max_chi2 = max_chi2;

    double l_lnk = 0.0;
    if (link_info) {
        l_lnk = cfg.w_link * cluster_link_boost(*link_info, calib);
    }

    // Truncation-overlap rescue for noisy single-contig depth splits (e.g. HiFi 10-30 kb contigs):
    // when two clusters have near-identical TNF (l_tnf >= 1.5), verify whether they look like two
    // halves of ONE unimodal depth distribution split near its median rather than two distinct genomes.
    bool unimodal_rescue = false;
    if (max_chi2 > 12.0 && l_tnf >= 1.5 && a.has_depth && b.has_depth &&
        a.members.size() >= 3 && b.members.size() >= 3) {
        bool all_ok = true;
        double c0 = calib.cov_c0;
        for (int s = 0; s < calib.n_samples; ++s) {
            if (!calib.cov_active[s]) continue;
            // Compute typical per-contig variance and combined empirical variance + range gap
            std::vector<double> za, zb, vs;
            za.reserve(a.members.size());
            zb.reserve(b.members.size());
            vs.reserve(a.members.size() + b.members.size());
            auto collect = [&](const std::vector<int>& mem, std::vector<double>& zdst) {
                for (int idx : mem) {
                    const Contig& c = contigs[idx];
                    if (!c.has_depth) continue;
                    double m = static_cast<double>(c.depth_mean[s]);
                    double v = std::max(static_cast<double>(c.depth_var[s]), m);
                    double L = std::max(100.0, static_cast<double>(c.length));
                    double r_eff = std::min(L, calib.cov_read_eff[s]);
                    double mc = m + c0;
                    zdst.push_back(std::log(mc));
                    vs.push_back(calib.cov_phi[s] + (r_eff * v) / (L * mc * mc));
                }
            };
            collect(a.members, za);
            collect(b.members, zb);
            if (za.size() < 2 || zb.size() < 2) { all_ok = false; break; }
            double v_single = median_inplace(vs);
            double sd_single = std::sqrt(std::max(v_single, 1e-6));
            double d = std::abs(a.center_z[s] - b.center_z[s]);
            if (d > 1.85 * sd_single) { all_ok = false; break; }
            // Check ranges touch/overlap (no bimodal gap between clusters)
            double a_lo = *std::min_element(za.begin(), za.end());
            double a_hi = *std::max_element(za.begin(), za.end());
            double b_lo = *std::min_element(zb.begin(), zb.end());
            double b_hi = *std::max_element(zb.begin(), zb.end());
            double gap = std::max(b_lo - a_hi, a_lo - b_hi);
            if (gap > 0.35 * sd_single) { all_ok = false; break; }
            // Combined variance must not blow up beyond unimodal expectation
            double sum_z = 0.0, sum_z2 = 0.0;
            size_t tot_n = za.size() + zb.size();
            for (double z : za) { sum_z += z; sum_z2 += z * z; }
            for (double z : zb) { sum_z += z; sum_z2 += z * z; }
            double mu = sum_z / tot_n;
            double v_comb = std::max(0.0, sum_z2 / tot_n - mu * mu);
            if (v_comb > 2.0 * v_single) { all_ok = false; break; }
        }
        if (all_ok) {
            unimodal_rescue = true;
        }
    }

    // Hard safety guardrails against catastrophic GradeBins over-merging
    bool has_strong_link = link_info && (link_info->pe_bi >= 4 || link_info->sa_tot >= 3);
    if (!unimodal_rescue && max_chi2 > (has_strong_link ? 18.0 : 12.0)) hard_reject = true;
    if (l_tnf < (has_strong_link ? -5.0 : -2.5)) hard_reject = true;

    if (unimodal_rescue) return std::max(cfg.merge_llr_thresh + 0.5, l_tnf + l_lnk);
    return l_tnf + cfg.w_cov * l_cov + l_lnk;
}

// Deterministic bimodal purity split check for one cluster
static bool try_split_cluster(const ClusterStats& st,
                              const std::vector<Contig>& contigs,
                              const CalibParams& calib,
                              const Config& cfg,
                              std::vector<int>& part_a,
                              std::vector<int>& part_b) {
    int m = static_cast<int>(st.members.size());
    if (m < 4) return false;

    // Build standardized feature vectors: active log-depths (weight 1.5) + TNF CLR scaled
    int S = calib.n_samples;
    std::vector<int> act_s;
    for (int s = 0; s < S; ++s) {
        if (calib.cov_active[s]) act_s.push_back(s);
    }
    int d_cov = static_cast<int>(act_s.size());
    int dim = d_cov + 16; // top-variance 16 CLR dims + active depths

    // Choose 16 CLR dimensions with highest within-cluster variance
    std::vector<std::pair<double, int>> dvar(K4_DIM);
    for (int k = 0; k < K4_DIM; ++k) {
        double mean = 0.0;
        for (int idx : st.members) mean += contigs[idx].tnf_clr[k];
        mean /= m;
        double v = 0.0;
        for (int idx : st.members) {
            double d = contigs[idx].tnf_clr[k] - mean;
            v += d * d;
        }
        dvar[k] = {v / m, k};
    }
    std::sort(dvar.begin(), dvar.end(), [](const auto& a, const auto& b) {
        if (a.first != b.first) return a.first > b.first;
        return a.second < b.second;
    });

    // Helper: run deterministic 2-means split with configurable depth vs TNF weight
    auto run_2means_split = [&](double w_dep, double w_tnf,
                                std::vector<int>& out_a, std::vector<int>& out_b) -> bool {
        std::vector<double> X(m * dim, 0.0);
        for (int i = 0; i < m; ++i) {
            const Contig& c = contigs[st.members[i]];
            for (int j = 0; j < d_cov; ++j) {
                int s = act_s[j];
                double z = std::log(static_cast<double>(c.depth_mean[s]) + calib.cov_c0);
                X[i * dim + j] = w_dep * (z - st.center_z[s]) / std::sqrt(std::max(calib.cov_phi[s], 0.01));
            }
            double t_scale = w_tnf / std::sqrt(std::max(calib.clr_floor / 16.0, 0.05));
            for (int j = 0; j < 16; ++j) {
                int k = dvar[j].second;
                X[i * dim + d_cov + j] = (c.tnf_clr[k] - st.center_clr[k]) * t_scale;
            }
        }

        auto sqdist = [&](int i, int j) {
            double s = 0.0;
            for (int d = 0; d < dim; ++d) {
                double diff = X[i * dim + d] - X[j * dim + d];
                s += diff * diff;
            }
            return s;
        };

        int seed_a = 0, seed_b = 1;
        double best_d = -1.0;
        for (int i = 0; i < m; ++i) {
            double d = sqdist(0, i);
            if (d > best_d) { best_d = d; seed_a = i; }
        }
        best_d = -1.0;
        for (int i = 0; i < m; ++i) {
            double d = sqdist(seed_a, i);
            if (d > best_d) { best_d = d; seed_b = i; }
        }

        std::vector<double> ca(dim), cb(dim);
        for (int d = 0; d < dim; ++d) {
            ca[d] = X[seed_a * dim + d];
            cb[d] = X[seed_b * dim + d];
        }

        std::vector<int> lbl(m, 0);
        for (int it = 0; it < 12; ++it) {
            bool chg = false;
            int na = 0, nb = 0;
            for (int i = 0; i < m; ++i) {
                double da = 0.0, db = 0.0;
                for (int d = 0; d < dim; ++d) {
                    double xa = X[i * dim + d] - ca[d];
                    double xb = X[i * dim + d] - cb[d];
                    da += xa * xa;
                    db += xb * xb;
                }
                int nl = (db < da) ? 1 : 0;
                if (nl != lbl[i]) { lbl[i] = nl; chg = true; }
                if (nl == 0) ++na; else ++nb;
            }
            if (na == 0 || nb == 0) return false;
            std::fill(ca.begin(), ca.end(), 0.0);
            std::fill(cb.begin(), cb.end(), 0.0);
            for (int i = 0; i < m; ++i) {
                auto& dst = (lbl[i] == 0) ? ca : cb;
                for (int d = 0; d < dim; ++d) dst[d] += X[i * dim + d];
            }
            for (int d = 0; d < dim; ++d) { ca[d] /= na; cb[d] /= nb; }
            if (!chg) break;
        }

        out_a.clear();
        out_b.clear();
        uint64_t bp_a = 0, bp_b = 0;
        for (int i = 0; i < m; ++i) {
            if (lbl[i] == 0) { out_a.push_back(st.members[i]); bp_a += contigs[st.members[i]].length; }
            else { out_b.push_back(st.members[i]); bp_b += contigs[st.members[i]].length; }
        }
        bool size_ok = (out_a.size() >= 2 && out_b.size() >= 2) ||
                       (bp_a >= 150000 && bp_b >= 150000);
        if (!size_ok) return false;

        ClusterStats sa = build_cluster_stats(-1, out_a, contigs, calib);
        ClusterStats sb = build_cluster_stats(-2, out_b, contigs, calib);
        bool rej = false;
        double max_chi2 = 0.0;
        double m_llr = cluster_merge_llr(sa, sb, nullptr, contigs, calib, cfg, rej, &max_chi2);
        if (rej && max_chi2 > 14.0 && bp_a >= 100000 && bp_b >= 100000) return true;
        if (rej || m_llr < -2.0) {
            double gain = 0.0;
            for (int idx : out_a) {
                double l1 = llr_tnf_to_center(contigs[idx], st.center_clr, st.center_mkv, st.total_n4, calib, cfg) +
                            cfg.w_cov * llr_cov_to_center(contigs[idx], st.center_z, st.center_var, calib);
                double l2 = llr_tnf_to_center(contigs[idx], sa.center_clr, sa.center_mkv, sa.total_n4, calib, cfg) +
                            cfg.w_cov * llr_cov_to_center(contigs[idx], sa.center_z, sa.center_var, calib);
                gain += (l2 - l1);
            }
            for (int idx : out_b) {
                double l1 = llr_tnf_to_center(contigs[idx], st.center_clr, st.center_mkv, st.total_n4, calib, cfg) +
                            cfg.w_cov * llr_cov_to_center(contigs[idx], st.center_z, st.center_var, calib);
                double l2 = llr_tnf_to_center(contigs[idx], sb.center_clr, sb.center_mkv, sb.total_n4, calib, cfg) +
                            cfg.w_cov * llr_cov_to_center(contigs[idx], sb.center_z, sb.center_var, calib);
                gain += (l2 - l1);
            }
            if (gain / m > 2.2) return true;
        }
        return false;
    };

    // Try depth-weighted split first (catches strains), then TNF-only split (catches identical-depth species)
    if (run_2means_split(1.0, 0.35, part_a, part_b)) return true;
    return run_2means_split(0.1, 1.0, part_a, part_b);
}

} // namespace

std::vector<int> run_clustering(const std::vector<Contig>& contigs,
                                const BamData& bam,
                                const CalibParams& calib,
                                const Config& cfg) {
    int n = static_cast<int>(contigs.size());
    std::vector<int> assign(n, -1);
    if (n == 0) return assign;

    // Select core contigs deterministically (sorted by contig ID)
    uint64_t core_min = cfg.core_min_len;
    int count_core = 0;
    for (int i = 0; i < n; ++i) {
        if (contigs[i].length >= core_min && contigs[i].has_tnf) ++count_core;
    }
    if (count_core < 60) {
        core_min = 1500;
        int c15 = 0;
        for (int i = 0; i < n; ++i) {
            if (contigs[i].length >= core_min && contigs[i].has_tnf) ++c15;
        }
        if (c15 == 0) core_min = 500;
    }

    std::vector<int> core_idx;
    core_idx.reserve(n);
    for (int i = 0; i < n; ++i) {
        if (contigs[i].length >= core_min && contigs[i].has_tnf && contigs[i].low_mapq_frac <= 0.75f) {
            core_idx.push_back(i);
        }
    }
    std::sort(core_idx.begin(), core_idx.end(), [&](int a, int b) {
        return contigs[a].id < contigs[b].id;
    });
    int nc = static_cast<int>(core_idx.size());
    if (nc == 0) return assign;

    std::cerr << "[cluster] total_contigs=" << n << " core_contigs=" << nc
              << " core_min_len=" << core_min << "\n";

    // Stage 1: Candidate retrieval & sparse core graph
    auto t_s1 = std::chrono::steady_clock::now();
    auto sec = [](std::chrono::steady_clock::time_point t0) {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    };
    std::vector<std::vector<int>> cand;
    generate_candidates(core_idx, contigs, bam, calib, cfg, cand);
    double t_cand = sec(t_s1);
    t_s1 = std::chrono::steady_clock::now();

    // Symmetrize candidate lists so parallel row scoring is lock-free and deterministic
    std::vector<std::vector<int>> sym_cand(nc);
    for (int i = 0; i < nc; ++i) sym_cand[i].reserve(cand[i].size());
    for (int i = 0; i < nc; ++i) {
        for (int j : cand[i]) {
            if (j <= i) continue;
            sym_cand[i].push_back(j);
            sym_cand[j].push_back(i);
        }
    }
    for (int i = 0; i < nc; ++i) {
        auto& v = sym_cand[i];
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
    }

    std::vector<std::vector<std::pair<int, double>>> raw_pos(nc);
    int nw = std::min(std::max(1, cfg.threads), std::max(1, nc));
    auto score_row = [&](int i) {
        int gu = core_idx[i];
        auto& dst = raw_pos[i];
        for (int j : sym_cand[i]) {
            int gv = core_idx[j];
            bool rej = false;
            double llr = pair_core_llr(gu, gv, contigs, bam, calib, cfg, &rej);
            if (!rej && llr > cfg.edge_llr_shift) {
                double aff = sigmoid((llr - cfg.edge_llr_shift) * 0.7);
                if (aff > 0.5) dst.push_back({j, aff});
            }
        }
    };
    if (nw <= 1 || nc < 256) {
        for (int i = 0; i < nc; ++i) score_row(i);
    } else {
        std::atomic<int> next_i{0};
        std::vector<std::thread> pool;
        pool.reserve(nw);
        for (int t = 0; t < nw; ++t) {
            pool.emplace_back([&]() {
                for (;;) {
                    int i = next_i.fetch_add(1, std::memory_order_relaxed);
                    if (i >= nc) break;
                    score_row(i);
                }
            });
        }
        for (auto& th : pool) th.join();
    }

    // Keep top knn_k neighbors per node and symmetrize cleanly
    SparseGraph g;
    g.n = nc;
    g.node_w.assign(nc, 1.0);
    g.adj.resize(nc);
    std::vector<std::unordered_map<int, double>> sym(nc);
    for (int i = 0; i < nc; ++i) {
        auto& lst = raw_pos[i];
        std::sort(lst.begin(), lst.end(), [](const auto& a, const auto& b) {
            if (a.second != b.second) return a.second > b.second;
            return a.first < b.first;
        });
        int lim = std::min(static_cast<int>(lst.size()), cfg.knn_k);
        for (int t = 0; t < lim; ++t) {
            int j = lst[t].first;
            double w = lst[t].second;
            sym[i][j] = std::max(sym[i][j], w);
            sym[j][i] = std::max(sym[j][i], w);
        }
    }
    for (int i = 0; i < nc; ++i) {
        g.adj[i].reserve(sym[i].size());
        for (const auto& kv : sym[i]) g.adj[i].push_back({kv.first, kv.second});
        std::sort(g.adj[i].begin(), g.adj[i].end());
    }

    double t_edge = sec(t_s1);
    t_s1 = std::chrono::steady_clock::now();
    std::vector<int> core_comm = leiden_cpm(g, cfg.leiden_gamma);
    double t_leid = sec(t_s1);
    std::unordered_map<int, std::vector<int>> groups_map;
    for (int i = 0; i < nc; ++i) groups_map[core_comm[i]].push_back(core_idx[i]);

    std::vector<ClusterStats> clusters;
    // Sort groups deterministically by minimum contig ID
    std::vector<std::vector<int>> group_lists;
    for (auto& kv : groups_map) {
        std::sort(kv.second.begin(), kv.second.end(), [&](int a, int b) {
            return contigs[a].id < contigs[b].id;
        });
        group_lists.push_back(std::move(kv.second));
    }
    std::sort(group_lists.begin(), group_lists.end(), [&](const auto& a, const auto& b) {
        return contigs[a[0]].id < contigs[b[0]].id;
    });
    for (size_t i = 0; i < group_lists.size(); ++i) {
        clusters.push_back(build_cluster_stats(static_cast<int>(i), group_lists[i], contigs, calib));
    }
    std::cerr << "[cluster] after_leiden=" << clusters.size()
              << " (t_cand=" << t_cand << "s t_edge=" << t_edge << "s t_leid=" << t_leid << "s)\n";
    t_s1 = std::chrono::steady_clock::now();

    // Stage 2: Check for bimodal impure clusters and split
    for (size_t i = 0; i < clusters.size(); ++i) {
        if (!clusters[i].alive) continue;
        std::vector<int> pa, pb;
        if (try_split_cluster(clusters[i], contigs, calib, cfg, pa, pb)) {
            int new_id = static_cast<int>(clusters.size());
            clusters[i] = build_cluster_stats(static_cast<int>(i), pa, contigs, calib);
            clusters.push_back(build_cluster_stats(new_id, pb, contigs, calib));
        }
    }
    std::cerr << "[cluster] after_split=" << clusters.size() << "\n";

    // Map each contig to its current cluster ID
    std::vector<int> c_of(n, -1);
    for (const auto& cl : clusters) {
        if (!cl.alive) continue;
        for (int idx : cl.members) c_of[idx] = cl.id;
    }

    // Helper: compute inter-cluster BAM links
    auto build_cluster_links = [&]() {
        std::unordered_map<uint64_t, ClusterLinkInfo> mp;
        if (!bam.used) return mp;
        for (const auto& e : bam.edges) {
            int ca = c_of[e.u];
            int cb = c_of[e.v];
            if (ca < 0 || cb < 0 || ca == cb) continue;
            if (ca > cb) std::swap(ca, cb);
            uint64_t key = (static_cast<uint64_t>(ca) << 32) | static_cast<uint64_t>(cb);
            auto& info = mp[key];
            info.pe_bi += e.pe_bi();
            info.sa_tot += e.sa_tot();
            info.n_pairs += 1;
            double d = 0.5 * (std::max(1.0, contigs[e.u].total_depth) + std::max(1.0, contigs[e.v].total_depth));
            info.depth_bar = std::max(info.depth_bar, d);
        }
        return mp;
    };

    // Stage 3: Fast deterministic lazy-heap conservative cluster merging
    {
        auto clinks = build_cluster_links();
        auto make_key = [](int a, int b) -> uint64_t {
            if (a > b) std::swap(a, b);
            return (static_cast<uint64_t>(a) << 32) | static_cast<uint64_t>(b);
        };

        std::vector<int> alive_ids;
        for (const auto& cl : clusters) {
            if (cl.alive) alive_ids.push_back(cl.id);
        }
        std::vector<int> ver(clusters.size(), 0);
        std::vector<std::unordered_set<int>> nbrs(clusters.size());
        std::vector<std::unordered_map<int, ClusterLinkInfo>> link_adj(clusters.size());
        for (const auto& kv : clinks) {
            int ca = static_cast<int>(kv.first >> 32);
            int cb = static_cast<int>(kv.first & 0xffffffffULL);
            link_adj[ca][cb] = kv.second;
            link_adj[cb][ca] = kv.second;
        }

        auto add_pair_nbr = [&](int ca, int cb) {
            if (ca == cb) return;
            nbrs[ca].insert(cb);
            nbrs[cb].insert(ca);
        };

        if (alive_ids.size() <= 600) {
            for (size_t ia = 0; ia < alive_ids.size(); ++ia) {
                for (size_t ib = ia + 1; ib < alive_ids.size(); ++ib) {
                    add_pair_nbr(alive_ids[ia], alive_ids[ib]);
                }
            }
        } else {
            for (const auto& kv : clinks) {
                add_pair_nbr(static_cast<int>(kv.first >> 32),
                             static_cast<int>(kv.first & 0xffffffffULL));
            }
            auto add_c_axis = [&](const std::vector<double>& keys, int hw) {
                std::vector<int> ord(alive_ids.size());
                std::iota(ord.begin(), ord.end(), 0);
                std::sort(ord.begin(), ord.end(), [&](int x, int y) {
                    if (keys[x] != keys[y]) return keys[x] < keys[y];
                    return alive_ids[x] < alive_ids[y];
                });
                for (size_t p = 0; p < ord.size(); ++p) {
                    int ca = alive_ids[ord[p]];
                    size_t hi = std::min(ord.size(), p + static_cast<size_t>(hw) + 1);
                    for (size_t q = p + 1; q < hi; ++q) {
                        add_pair_nbr(ca, alive_ids[ord[q]]);
                    }
                }
            };
            std::vector<double> k_gc(alive_ids.size()), k_d(alive_ids.size());
            for (size_t i = 0; i < alive_ids.size(); ++i) {
                const auto& cl = clusters[alive_ids[i]];
                k_gc[i] = cl.center_gc;
                double sd = 0.0;
                for (int s = 0; s < calib.n_samples; ++s) sd += cl.center_z[s];
                k_d[i] = sd;
            }
            add_c_axis(k_gc, 40);
            add_c_axis(k_d, 40);
            // Also sort by each active sample depth individually (up to 4)
            int added_s = 0;
            for (int s = 0; s < calib.n_samples && added_s < 4; ++s) {
                if (!calib.cov_active[s]) continue;
                for (size_t i = 0; i < alive_ids.size(); ++i) k_d[i] = clusters[alive_ids[i]].center_z[s];
                add_c_axis(k_d, 30);
                ++added_s;
            }
        }

        struct MergeCand {
            double score;
            int a;
            int b;
            int va;
            int vb;
            bool operator<(const MergeCand& o) const {
                if (std::abs(score - o.score) > 1e-12) return score < o.score;
                if (a != o.a) return a > o.a;
                return b > o.b;
            }
        };
        std::priority_queue<MergeCand> pq;

        auto push_pair = [&](int ca, int cb) {
            if (ca > cb) std::swap(ca, cb);
            if (!clusters[ca].alive || !clusters[cb].alive || ca == cb) return;
            auto it = link_adj[ca].find(cb);
            const ClusterLinkInfo* li = (it != link_adj[ca].end()) ? &it->second : nullptr;
            bool rej = false;
            double sc = cluster_merge_llr(clusters[ca], clusters[cb], li, contigs, calib, cfg, rej);
            if (!rej && sc > cfg.merge_llr_thresh + 1e-12) {
                pq.push({sc, ca, cb, ver[ca], ver[cb]});
            }
        };

        for (int ca : alive_ids) {
            for (int cb : nbrs[ca]) {
                if (ca < cb) push_pair(ca, cb);
            }
        }

        (void)make_key;
        while (!pq.empty()) {
            MergeCand top = pq.top();
            pq.pop();
            int a = top.a, b = top.b;
            if (!clusters[a].alive || !clusters[b].alive) continue;
            if (ver[a] != top.va || ver[b] != top.vb) continue;

            // Merge b into a
            std::vector<int> merged = clusters[a].members;
            merged.insert(merged.end(), clusters[b].members.begin(), clusters[b].members.end());
            std::sort(merged.begin(), merged.end(), [&](int x, int y) {
                return contigs[x].id < contigs[y].id;
            });
            clusters[a] = build_cluster_stats(a, merged, contigs, calib);
            clusters[b].alive = false;
            clusters[b].members.clear();
            for (int idx : merged) c_of[idx] = a;
            ++ver[a];

            // Redirect b's link edges into a
            for (const auto& kv : link_adj[b]) {
                int x = kv.first;
                if (x == a || !clusters[x].alive) continue;
                auto& dst = link_adj[a][x];
                dst.pe_bi += kv.second.pe_bi;
                dst.sa_tot += kv.second.sa_tot;
                dst.n_pairs += kv.second.n_pairs;
                dst.depth_bar = std::max(dst.depth_bar, kv.second.depth_bar);
                link_adj[x][a] = dst;
                link_adj[x].erase(b);
                nbrs[a].insert(x);
                nbrs[x].insert(a);
            }
            link_adj[b].clear();
            link_adj[a].erase(b);

            // Redirect b's candidate neighbors into a and re-score incident pairs
            nbrs[a].erase(b);
            for (int x : nbrs[b]) {
                if (x == a || !clusters[x].alive) continue;
                nbrs[x].erase(b);
                nbrs[x].insert(a);
                nbrs[a].insert(x);
            }
            nbrs[b].clear();

            for (int x : nbrs[a]) {
                if (clusters[x].alive) push_pair(a, x);
            }
        }
    }

    int n_alive = 0;
    for (const auto& cl : clusters) if (cl.alive) ++n_alive;
    std::cerr << "[cluster] after_merge=" << n_alive << " (t_split_merge=" << sec(t_s1) << "s)\n";

    // Stage 3.5: Self-supervised recalibration of between-contig vs split-contig TNF scale
    // using pure multi-contig clusters (captures chromosomal drift / islands automatically).
    CalibParams calib_rec = calib;
    {
        std::vector<double> r_clr, r_mkv;
        for (const auto& cl : clusters) {
            if (!cl.alive || cl.members.size() < 4 || !cl.has_tnf) continue;
            for (int u : cl.members) {
                const Contig& c = contigs[u];
                if (!c.has_tnf || c.length < 2500) continue;
                double lc = std::max(100.0, static_cast<double>(c.n4));
                double lb = std::max(100.0, static_cast<double>(cl.total_n4));
                double inv_l = (1.0 / lc) + (1.0 / lb);
                double pc = std::max(calib.clr_floor, calib.clr_alpha * std::pow(std::max(inv_l, 1e-7), calib.clr_beta));
                double pm = std::max(calib.mkv_floor, calib.mkv_alpha * std::pow(std::max(inv_l, 1e-7), calib.mkv_beta));
                r_clr.push_back(dist2_clr(c.tnf_clr, cl.center_clr, calib) / pc);
                r_mkv.push_back(dist2_mkv(c.tnf_mkv, cl.center_mkv) / pm);
            }
        }
        if (r_clr.size() >= 30) {
            double mc = median_inplace(r_clr);
            double mm = median_inplace(r_mkv);
            calib_rec.clr_pair_mult = clampd(mc, 1.0, 4.0);
            calib_rec.mkv_pair_mult = clampd(mm, 1.0, 4.0);
            std::cerr << "[calib_rec] n=" << r_clr.size()
                      << " clr_pair_mult=" << calib_rec.clr_pair_mult
                      << " mkv_pair_mult=" << calib_rec.mkv_pair_mult << "\n";
        }
    }

    // Helper: compute contig's BAM links aggregated per cluster
    auto contig_cluster_links = [&](int u, double& total_bi, double& total_sa) {
        std::unordered_map<int, std::pair<uint32_t, uint32_t>> mp; // cid -> (pe_bi, sa_tot)
        total_bi = 0.0;
        total_sa = 0.0;
        if (!bam.used) return mp;
        for (const auto& pr : bam.adj[u]) {
            int v = pr.first;
            int cv = c_of[v];
            if (cv < 0) continue;
            const LinkEdge& e = bam.edges[pr.second];
            uint32_t bi = e.pe_bi();
            uint32_t sa = e.sa_tot();
            if (bi == 0 && sa == 0) continue;
            mp[cv].first += bi;
            mp[cv].second += sa;
            total_bi += bi;
            total_sa += sa;
        }
        return mp;
    };

    // Helper: list active clusters meeting size threshold
    auto get_active_clusters = [&](uint64_t min_bp) {
        std::vector<int> ids;
        for (const auto& cl : clusters) {
            if (cl.alive && cl.total_bp >= min_bp) ids.push_back(cl.id);
        }
        return ids;
    };

    // Stage 4: Deterministic parallel MAP reassignment of core contigs
    t_s1 = std::chrono::steady_clock::now();
    for (int iter = 0; iter < 4; ++iter) {
        auto act = get_active_clusters(1);
        if (act.empty()) break;
        std::vector<int> new_c = c_of;
        std::vector<uint8_t> chg_flags(core_idx.size(), 0);

        auto eval_core = [&](size_t idx) {
            int u = core_idx[idx];
            const Contig& c = contigs[u];
            double tot_bi = 0.0, tot_sa = 0.0;
            auto clink = contig_cluster_links(u, tot_bi, tot_sa);

            int cur_cid = c_of[u];
            int best_cid = -1;
            double best_s = -1e18;
            double cur_s = -1e18;
            std::vector<double> scores;

            std::vector<int> check_ids;
            if (act.size() <= 400) {
                check_ids = act;
            } else {
                std::vector<std::pair<double, int>> ds;
                ds.reserve(act.size());
                for (int cid : act) {
                    const auto& cl = clusters[cid];
                    double d = std::abs(c.gc - cl.center_gc) * 10.0;
                    for (int s = 0; s < calib.n_samples; ++s) {
                        if (!calib.cov_active[s]) continue;
                        d += std::abs(std::log(static_cast<double>(c.depth_mean[s]) + calib.cov_c0) - cl.center_z[s]);
                    }
                    if (clink.count(cid)) d -= 100.0;
                    if (cid == cur_cid) d -= 100.0;
                    ds.push_back({d, cid});
                }
                size_t keep = std::min<size_t>(48, ds.size());
                std::nth_element(ds.begin(), ds.begin() + keep, ds.end());
                for (size_t t = 0; t < keep; ++t) check_ids.push_back(ds[t].second);
            }
            scores.reserve(check_ids.size());

            for (int cid : check_ids) {
                const auto& cl = clusters[cid];
                double lt = llr_tnf_to_center(c, cl.center_clr, cl.center_mkv, cl.total_n4, calib_rec, cfg);
                double chi2_max = 0.0;
                double lc = cfg.w_cov * llr_cov_to_center(c, cl.center_z, cl.center_var, calib, &chi2_max);
                double ll = 0.0;
                auto it = clink.find(cid);
                if (it != clink.end()) {
                    double frac = (it->second.first + it->second.second) / std::max(1.0, tot_bi + tot_sa);
                    ClusterLinkInfo li;
                    li.pe_bi = it->second.first;
                    li.sa_tot = it->second.second;
                    li.depth_bar = std::max(1.0, c.total_depth);
                    ll = cfg.w_link * cluster_link_boost(li, calib) * frac;
                }
                double s_tot = lt + lc + ll;
                scores.push_back(s_tot);
                if (cid == cur_cid) cur_s = s_tot;
                if (s_tot > best_s + 1e-12 || (std::abs(s_tot - best_s) <= 1e-12 && cid < best_cid)) {
                    best_s = s_tot;
                    best_cid = cid;
                }
            }

            double m = std::max(best_s, cfg.recruit_bg_llr);
            double zsum = std::exp(cfg.recruit_bg_llr - m);
            for (double sc : scores) zsum += std::exp(sc - m);
            double p_best = best_cid >= 0 ? std::exp(best_s - m) / zsum : 0.0;

            if (best_cid != cur_cid && best_cid >= 0 && best_s > cur_s + 0.5 && p_best >= 0.72) {
                new_c[u] = best_cid;
                chg_flags[idx] = 1;
            } else if (cur_cid >= 0 && sigmoid(best_s - cfg.recruit_bg_llr) < 0.55) {
                // Eject only if even the best cluster fails against the background null hypothesis
                // (never eject a valid contig merely because its genome is split into two equal clusters).
                new_c[u] = -1;
                chg_flags[idx] = 1;
            }
        };

        int nw4 = std::min(std::max(1, cfg.threads), std::max(1, static_cast<int>(core_idx.size())));
        if (nw4 <= 1 || core_idx.size() < 256) {
            for (size_t idx = 0; idx < core_idx.size(); ++idx) eval_core(idx);
        } else {
            std::atomic<size_t> next_idx{0};
            std::vector<std::thread> pool;
            pool.reserve(nw4);
            for (int t = 0; t < nw4; ++t) {
                pool.emplace_back([&]() {
                    for (;;) {
                        size_t idx = next_idx.fetch_add(1, std::memory_order_relaxed);
                        if (idx >= core_idx.size()) break;
                        eval_core(idx);
                    }
                });
            }
            for (auto& th : pool) th.join();
        }

        bool changed = false;
        for (uint8_t f : chg_flags) if (f) { changed = true; break; }
        if (!changed) break;
        c_of.swap(new_c);
        // Rebuild cluster summaries
        std::unordered_map<int, std::vector<int>> rebuilt;
        for (int u : core_idx) {
            if (c_of[u] >= 0) rebuilt[c_of[u]].push_back(u);
        }
        for (auto& cl : clusters) {
            auto it = rebuilt.find(cl.id);
            if (it == rebuilt.end()) {
                cl.alive = false;
                cl.members.clear();
            } else {
                std::sort(it->second.begin(), it->second.end(), [&](int x, int y) {
                    return contigs[x].id < contigs[y].id;
                });
                cl = build_cluster_stats(cl.id, it->second, contigs, calib);
            }
        }
    }
    double t_reassign = sec(t_s1);
    t_s1 = std::chrono::steady_clock::now();

    // Stage 5: Two-pass deterministic parallel Bayes-optimal recruitment
    std::vector<int> rem_idx;
    for (int i = 0; i < n; ++i) {
        if (c_of[i] < 0 && contigs[i].length >= cfg.min_assign_len) rem_idx.push_back(i);
    }
    std::sort(rem_idx.begin(), rem_idx.end(), [&](int a, int b) {
        if (contigs[a].length != contigs[b].length) return contigs[a].length > contigs[b].length;
        return contigs[a].id < contigs[b].id;
    });

    auto act_bins = get_active_clusters(25000);
    if (act_bins.empty()) act_bins = get_active_clusters(1);

    // Keep frozen cluster TNF/depth summaries so repeats/islands never pollute cluster centers!
    for (int pass = 0; pass < 2; ++pass) {
        std::vector<int> target(rem_idx.size(), -1);
        auto eval_rem = [&](size_t idx) {
            int u = rem_idx[idx];
            if (c_of[u] >= 0) return;
            const Contig& c = contigs[u];
            double tot_bi = 0.0, tot_sa = 0.0;
            auto clink = contig_cluster_links(u, tot_bi, tot_sa);

            std::vector<int> check_ids;
            if (act_bins.size() <= 400) {
                check_ids = act_bins;
            } else {
                std::vector<std::pair<double, int>> ds;
                ds.reserve(act_bins.size());
                for (int cid : act_bins) {
                    const auto& cl = clusters[cid];
                    double d = std::abs(c.gc - cl.center_gc) * 8.0;
                    for (int s = 0; s < calib.n_samples; ++s) {
                        if (!calib.cov_active[s]) continue;
                        d += std::abs(std::log(static_cast<double>(c.depth_mean[s]) + calib.cov_c0) - cl.center_z[s]);
                    }
                    if (clink.count(cid)) d -= 100.0;
                    ds.push_back({d, cid});
                }
                size_t keep = std::min<size_t>(48, ds.size());
                std::nth_element(ds.begin(), ds.begin() + keep, ds.end());
                for (size_t t = 0; t < keep; ++t) check_ids.push_back(ds[t].second);
            }

            int best_cid = -1;
            double best_s = -1e18;
            bool best_via_link_rescue = false;
            std::vector<double> scores;
            scores.reserve(check_ids.size());

            for (int cid : check_ids) {
                const auto& cl = clusters[cid];
                double lt = c.has_tnf ? llr_tnf_to_center(c, cl.center_clr, cl.center_mkv, cl.total_n4, calib_rec, cfg) : 0.0;
                double chi2_max = 0.0;
                double lc = cfg.w_cov * llr_cov_to_center(c, cl.center_z, cl.center_var, calib, &chi2_max);
                double ll = 0.0;
                bool via_rescue = false;

                auto it = clink.find(cid);
                if (it != clink.end()) {
                    double cnt = static_cast<double>(it->second.first + it->second.second);
                    double frac = cnt / std::max(1.0, tot_bi + tot_sa);
                    ClusterLinkInfo li;
                    li.pe_bi = it->second.first;
                    li.sa_tot = it->second.second;
                    li.depth_bar = std::max(1.0, c.total_depth);
                    ll = cfg.w_link * cluster_link_boost(li, calib) * frac;

                    // Exclusive bidirectional link rescue for genomic islands & multi-copy repeats
                    bool excl = (frac >= 0.90) && ((it->second.first >= 3) || (it->second.second >= 2));
                    if (excl) {
                        double shift = 0.0;
                        double l_rat = (calib.n_samples >= 2)
                                           ? llr_cov_ratio_to_center(c, cl.center_z, cl.center_var, calib, &shift)
                                           : 0.0;
                        bool ratio_ok = (calib.n_samples >= 2)
                                            ? (shift >= -0.35 && shift <= 2.5 && l_rat > -3.0)
                                            : (chi2_max <= 9.0);
                        if (ratio_ok && (lc + lt < 0.0)) {
                            // Anchor using exclusive links + relative coverage ratio (never overriding a bad ratio)
                            double s_rescue = 0.5 * std::max(lt, -3.0) + cfg.w_cov * l_rat + ll * 1.4;
                            if (s_rescue > lt + lc + ll) {
                                via_rescue = true;
                                lt = 0.5 * std::max(lt, -3.0);
                                lc = cfg.w_cov * l_rat;
                                ll = ll * 1.4;
                            }
                        }
                    }
                }

                double s_tot = lt + lc + ll;
                scores.push_back(s_tot);
                if (s_tot > best_s + 1e-12 || (std::abs(s_tot - best_s) <= 1e-12 && cid < best_cid)) {
                    best_s = s_tot;
                    best_cid = cid;
                    best_via_link_rescue = via_rescue;
                }
            }

            if (best_cid < 0) return;
            double m = std::max(best_s, cfg.recruit_bg_llr);
            double zsum = std::exp(cfg.recruit_bg_llr - m);
            for (double sc : scores) zsum += std::exp(sc - m);
            double p_best = std::exp(best_s - m) / zsum;

            double req = best_via_link_rescue ? std::min(cfg.recruit_prob_thresh, 0.80) : cfg.recruit_prob_thresh;
            if (p_best >= req) {
                target[idx] = best_cid;
            }
        };

        int nw5 = std::min(std::max(1, cfg.threads), std::max(1, static_cast<int>(rem_idx.size())));
        if (nw5 <= 1 || rem_idx.size() < 256) {
            for (size_t idx = 0; idx < rem_idx.size(); ++idx) eval_rem(idx);
        } else {
            std::atomic<size_t> next_idx{0};
            std::vector<std::thread> pool;
            pool.reserve(nw5);
            for (int t = 0; t < nw5; ++t) {
                pool.emplace_back([&]() {
                    for (;;) {
                        size_t idx = next_idx.fetch_add(1, std::memory_order_relaxed);
                        if (idx >= rem_idx.size()) break;
                        eval_rem(idx);
                    }
                });
            }
            for (auto& th : pool) th.join();
        }

        int n_new = 0;
        for (size_t idx = 0; idx < rem_idx.size(); ++idx) {
            if (target[idx] >= 0) {
                c_of[rem_idx[idx]] = target[idx];
                ++n_new;
            }
        }
        if (n_new == 0) break;
    }

    int assigned_cnt = 0;
    for (int x : c_of) if (x >= 0) ++assigned_cnt;
    std::cerr << "[cluster] final_assigned=" << assigned_cnt << "/" << n
              << " (t_reassign=" << t_reassign << "s t_recruit=" << sec(t_s1) << "s)\n";
    return c_of;
}

} // namespace stratabin
