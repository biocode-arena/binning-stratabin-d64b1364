#pragma once

#include "types.hpp"

#include <string>
#include <unordered_map>
#include <vector>

namespace stratabin {

// Read all BAMs in bam_paths using pure-C++ BGZF/DEFLATE decompression across `threads`.
// Populates BamData deterministically (output independent of thread count and finish order)
// and updates contig low_mapq_frac / mapq_total.
// Gracefully skips unreadable or non-BGZF BAMs with a warning to stderr.
void load_bam_links(const std::vector<std::string>& bam_paths,
                    std::vector<Contig>& contigs,
                    const std::unordered_map<std::string, int>& id_to_idx,
                    int n_samples,
                    int threads,
                    BamData& bam);

} // namespace stratabin
