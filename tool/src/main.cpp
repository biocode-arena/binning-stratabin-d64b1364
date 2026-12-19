#include "bam_links.hpp"
#include "cluster.hpp"
#include "features.hpp"
#include "io.hpp"
#include "types.hpp"

#include <chrono>
#include <cstdlib>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

using namespace stratabin;

static double elapsed_s(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

int main(int argc, char** argv) {
    if (argc != 6) {
        std::cerr << "usage: stratabin <contigs.fna> <depth.tsv> <bams_manifest> <out.tsv> <threads>\n";
        return 2;
    }

    std::string fasta_path = argv[1];
    std::string depth_path = argv[2];
    std::string manifest_path = argv[3];
    std::string out_path = argv[4];
    int threads = std::max(1, std::atoi(argv[5]));

    Config cfg;
    cfg.threads = threads;

    auto t_all = std::chrono::steady_clock::now();

    std::vector<Contig> contigs;
    std::unordered_map<std::string, int> id_to_idx;
    std::vector<SplitSample> splits;
    auto t0 = std::chrono::steady_clock::now();
    if (!load_fasta(fasta_path, contigs, id_to_idx, splits)) return 1;
    std::cerr << "[time] load_fasta=" << elapsed_s(t0) << "s contigs=" << contigs.size() << "\n";

    int n_samples = 0;
    std::vector<std::string> sample_names;
    t0 = std::chrono::steady_clock::now();
    if (!load_depths(depth_path, contigs, id_to_idx, n_samples, sample_names)) return 1;
    std::cerr << "[time] load_depths=" << elapsed_s(t0) << "s samples=" << n_samples << "\n";

    std::vector<std::string> bam_paths;
    if (!load_bam_manifest(manifest_path, bam_paths)) return 1;
    BamData bam;
    if (!bam_paths.empty() && cfg.use_bams) {
        t0 = std::chrono::steady_clock::now();
        load_bam_links(bam_paths, contigs, id_to_idx, n_samples, threads, bam);
        std::cerr << "[time] load_bams=" << elapsed_s(t0) << "s\n";
    }

    CalibParams calib;
    t0 = std::chrono::steady_clock::now();
    compute_features_and_calibrate(contigs, splits, bam, n_samples, calib, cfg);
    std::cerr << "[time] features_calib=" << elapsed_s(t0) << "s\n";

    t0 = std::chrono::steady_clock::now();
    std::vector<int> assignment = run_clustering(contigs, bam, calib, cfg);
    std::cerr << "[time] clustering=" << elapsed_s(t0) << "s\n";

    t0 = std::chrono::steady_clock::now();
    if (!write_bins(out_path, contigs, assignment, cfg.min_bin_bp)) return 1;
    std::cerr << "[time] write_bins=" << elapsed_s(t0) << "s total=" << elapsed_s(t_all) << "s\n";
    return 0;
}
