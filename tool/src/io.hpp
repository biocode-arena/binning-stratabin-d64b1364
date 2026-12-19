#pragma once

#include "types.hpp"

#include <string>
#include <unordered_map>
#include <vector>

namespace stratabin {

struct KmerTables {
    int c4_map[256];
    int c4_rc[256];
    int c4_pal[K4_DIM];     // 1 if palindrome, 0 otherwise
    int c4_rep[K4_DIM];     // representative 0..255 k-mer for each canonical index
    int c3_map[64];
    int c2_map[16];
    int c3_rc[64];
    int c2_rc[16];
    int base_lut[256];      // A->0, C->1, G->2, T->3, else -1
    int c4_prefix3[K4_DIM]; // unused helper; raw 4-mer indexed directly

    KmerTables();
};

const KmerTables& kmer_tables();

// Load FASTA, compute canonical 4-mer counts, GC, length, and deterministic split-contig samples.
// Does not keep full DNA sequences in memory.
bool load_fasta(const std::string& path,
                std::vector<Contig>& contigs,
                std::unordered_map<std::string, int>& id_to_idx,
                std::vector<SplitSample>& splits,
                uint64_t split_min_len = 4000,
                size_t max_splits = 6000);

// Load depth.tsv (contigName, contigLen, totalAvgDepth, S1, S1-var, ...).
bool load_depths(const std::string& path,
                 std::vector<Contig>& contigs,
                 const std::unordered_map<std::string, int>& id_to_idx,
                 int& n_samples,
                 std::vector<std::string>& sample_names);

// Parse BAM manifest file. Returns empty vector if manifest is "-" or contains only "-".
bool load_bam_manifest(const std::string& path, std::vector<std::string>& bam_paths);

// Write final contig -> bin TSV deterministically.
bool write_bins(const std::string& path,
                const std::vector<Contig>& contigs,
                const std::vector<int>& assignment,
                uint64_t min_bin_bp);

} // namespace stratabin
