#pragma once

#include "types.hpp"

#include <vector>

namespace stratabin {

// Compute CLR and 2nd-order Markov log-odds canonical 4-mer vectors for all contigs
// and calibrate length-aware TNF and coverage likelihood parameters.
void compute_features_and_calibrate(std::vector<Contig>& contigs,
                                    const std::vector<SplitSample>& splits,
                                    const BamData& bam,
                                    int n_samples,
                                    CalibParams& calib,
                                    const Config& cfg);

// Pairwise TNF squared distances (weighted by palindrome multiplicity).
double dist2_clr(const float a[K4_DIM], const float b[K4_DIM], const CalibParams& calib);
double dist2_mkv(const float a[K4_DIM], const float b[K4_DIM]);

// Calibrated pairwise log-likelihood ratios.
double llr_tnf_pair(const Contig& a, const Contig& b, const CalibParams& calib, const Config& cfg);
double llr_tnf_to_center(const Contig& c,
                         const float center_clr[K4_DIM],
                         const float center_mkv[K4_DIM],
                         double center_eff_len,
                         const CalibParams& calib,
                         const Config& cfg);
double llr_tnf_clusters(const float a_clr[K4_DIM], const float a_mkv[K4_DIM], double a_eff_len,
                        const float b_clr[K4_DIM], const float b_mkv[K4_DIM], double b_eff_len,
                        const CalibParams& calib, const Config& cfg);

// Coverage log-likelihood ratio (same abundance vs different genome).
double llr_cov_pair(const Contig& a, const Contig& b, const CalibParams& calib);
double llr_cov_to_center(const Contig& c,
                         const std::vector<double>& center_z,
                         const std::vector<double>& center_var,
                         const CalibParams& calib,
                         double* out_chi2_max = nullptr);

// Copy-number-invariant coverage profile LLR (ratio across samples, for BAM-anchored repeat rescue).
double llr_cov_ratio_to_center(const Contig& c,
                               const std::vector<double>& center_z,
                               const std::vector<double>& center_var,
                               const CalibParams& calib,
                               double* out_shift = nullptr);

// Total pairwise BAM link boost between contigs u and v.
double link_boost_pair(int u, int v,
                       const std::vector<Contig>& contigs,
                       const BamData& bam,
                       const CalibParams& calib);

// Helper: compute CLR and Markov-2 embeddings from raw canonical 4-mer counts.
void embed_tnf_from_counts(const uint32_t c4[K4_DIM], uint64_t n4,
                           float out_clr[K4_DIM], float out_mkv[K4_DIM]);

} // namespace stratabin
