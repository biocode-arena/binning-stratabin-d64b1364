#pragma once

#include "types.hpp"

#include <vector>

namespace stratabin {

// Run the full deterministic StrataBin clustering pipeline.
// Returns assignment[i] = cluster_id (>= 0) or -1 if unassigned.
std::vector<int> run_clustering(const std::vector<Contig>& contigs,
                                const BamData& bam,
                                const CalibParams& calib,
                                const Config& cfg);

} // namespace stratabin
