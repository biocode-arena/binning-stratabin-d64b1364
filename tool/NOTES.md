# StrataBin

`StrataBin` (v0.1.0) is an original, deterministic, pure-C++17 metagenomic contig binner with zero external library dependencies, no pretrained weights, and no externally fitted model arrays.

## Algorithm

### Variance-stabilized sequence composition
For each contig, StrataBin streams the FASTA record once (without storing the full assembly in memory), counts canonical 4-mers (136 dimensions, collapsing reverse complements while tracking palindromes and skipping non-ACGT windows), and computes GC content. From the 136 canonical 4-mer counts, it computes two variance-stabilized composition vectors scaled by `sqrt(1000)` (so squared Euclidean distances lie on a numerically well-conditioned scale):

1. **Hellinger canonical 4-mer vector**: `sqrt((c_k + 0.25 * w_k) / (N_4 + 64))`, where `w_k = 1` for palindromes and `2` otherwise. This stabilizes multinomial variance across all 136 dimensions and across extreme GC contents (e.g., 31% vs 70% GC), avoiding the variance inflation seen with centered log-ratio (CLR) on rare AT/GC-rich 4-mers.
2. **Normalized Freeman-Tukey 2nd-order Markov residual**: reconstructs strand-symmetrized 3-mer prefix/suffix and central 2-mer expectations `E_k` from the 4-mer counts and computes `(sqrt(O_k + 0.5) - sqrt(E_k + 0.5)) / sqrt(2 * N_4)`, removing GC/di-/trinucleotide drift to capture species-specific tetranucleotide signatures.

### Self-supervised length-aware calibration
During FASTA loading, up to 6,000 contigs of length >= 4,000 bp (subsampled deterministically across length order) are split into two non-overlapping halves. From these split-contig pairs, StrataBin fits a log-log power-law model `E[d^2] = max(floor, alpha * (1/L_a + 1/L_b)^beta)` (with `beta` clamped to `[0.55, 1.0]`) for both Hellinger and Markov-2 distances, using right-tail-aware dispersion (`max(MAD, q90 / 1.28155)`, clamped to `[0.52, 1.05]`). When >= 500 split pairs are available, mild 50%-shrunk inverse-variance diagonal weights are applied to the Hellinger dimensions. Between-genome reference distances are estimated from up to 12,000 deterministically sampled pairs of long contigs (median reference, with bounded negative-side z-score clamping so wide metagenomic GC spread cannot inflate same-genome bonuses). Composition log-likelihood ratios (LLRs) use a one-sided heavy-tailed Student-t penalty (df = 8) for intra-genome distance inflation, and a discordant Hellinger/GC match prevents a small Markov-2 residual from granting positive score (and vice versa).

### Variance-aware single- and multi-sample coverage model
Given sample means `m_{i,s}` and per-base variances `v_{i,s}` from `<depth.tsv>`, StrataBin models `z_{i,s} = log(m_{i,s} + 0.5)` with variance `phi_s + min(L_i, r_eff_s) * max(v_{i,s}, m_{i,s}) / (L_i * (m_{i,s} + 0.5)^2)`. When BAMs are supplied, `r_eff_s` is measured from median read length (optionally adjusted for spatial autocorrelation when >= 30 short and >= 30 long contigs are available), and `phi_s` is estimated empirically from half-contig primary read counts on contigs >= 20 kb (clamped to `[0.004, 0.25]`). When BAMs are absent (`-`), `phi_s` defaults to `0.005` (or `0.010` if median `v/m >= 1.8`), and an unsupervised nearest-TNF-neighbor depth-variance estimator on mid-length contigs (6–40 kb) distinguishes short-read (~200 bp) from long-read HiFi-like autocorrelation lengths (clamped to `[200, 15000]`). Pairwise and contig-to-cluster coverage LLRs use a Student-t likelihood (df = 8) summed over active samples (naturally supporting 1, 4, or arbitrary sample counts without mode switching).

### Pure-C++ BGZF/BAM linkage extraction
When `<bams_manifest>` lists BAM files, StrataBin decompresses BGZF blocks in parallel across `<threads>` using an original pure-C++17 RFC 1951 DEFLATE inflater (`inflate.cpp`) with no `zlib` or `htslib` dependency. Alignment records are parsed sequentially in exact block order for determinism. It extracts:

- Bidirectional, outward-end-proximity cross-contig paired-end links (`mapq >= 20`, outward window `max(1000, 2 * insert_p99)`), downweighting endpoints with high `mapq < 10` fractions to avoid shared-repeat bridges.
- Split-read supplementary alignment links (`SA:Z:` tags with both primary/supplementary `mapq >= 20`) to support long-read HiFi connectivity.
- Per-contig low-MAPQ fractions so multi-mapping repeat contigs are excluded from core seeding.

Link boosts are depth-normalized so high-coverage genomes do not accumulate false boosts from rare chimeric reads.

### Multi-stage deterministic clustering and GradeBins-aligned recruitment
1. **Sparse candidate graph**: On core contigs (`L >= 2500` bp, adaptively lowered to `1500` if < 60 qualify or `500` if 0 qualify at 1500, and `low_mapq_frac <= 0.75`, sorted by contig ID), StrataBin uses exact all-pairs scoring when `N_core <= 4000` and deterministic multi-axis sorted windows (total depth, GC, per-sample depths, 6 random projections, plus BAM neighbors) otherwise. A fast depth-incompatibility pre-filter skips TNF evaluation on strongly discordant pairs. Edge scoring is parallelized lock-free across `<threads>` with identical results for any thread count.
2. **Core community detection**: Symmetrized top-`k` (`k = 60`) positive-LLR affinity edges (`sigmoid(LLR * 0.7) > 0.5`) are partitioned by a deterministic Leiden algorithm using the Constant Potts Model objective (`gamma = 0.50`).
3. **Bimodal purity splitting**: Each core cluster with >= 4 contigs is tested with two deterministic farthest-seed 2-means bipartitions (depth-weighted to catch co-clustered strains, and TNF-weighted to catch identical-depth species differing in composition); splits are accepted only when validated by cluster-level incompatibility or likelihood gain.
4. **Lazy-heap conservative cluster merging**: Cluster centers aggregate raw canonical 4-mer counts (re-embedding exact genome-level Hellinger and Markov-2 vectors) and precision-weighted Huber-trimmed log-depths. Merges are executed greedily via a deterministic versioned max-heap with strict coverage and TNF hard-reject guardrails. For near-identical TNF pairs (`l_tnf >= 1.5`) split solely by noisy single-contig depth variance (e.g., short HiFi contigs), a unimodal truncation-overlap test permits merging only when cluster means lie within `1.85 * sd_single`, ranges have no bimodal gap, and combined variance remains consistent with a single distribution.
5. **Between-contig TNF recalibration**: Pure multi-contig clusters (`>= 4` members) recalibrate single-contig-to-center distance multipliers (`[1.0, 4.0]`) to capture real chromosomal compositional drift relative to split-contig halves.
6. **Deterministic core reassignment**: Up to 4 parallel lock-free MAP passes move core contigs that fit another cluster better and eject only contigs whose best cluster fails against the background null hypothesis (preventing spurious ejection when a genome remains split into two pure clusters).
7. **Two-pass Bayes-optimal recruitment**: Remaining contigs (`L >= 500` bp) are scored against frozen cluster centers plus a background null hypothesis. Recruitment requires posterior probability >= `0.85` (aligned with GradeBins' `5/6 = 0.833` break-even threshold under the `5K` contamination penalty). Contigs with strong exclusive bidirectional BAM links (`>= 90%` of links to one cluster, `pe_bi >= 3` or `sa_tot >= 2`) and compatible multi-sample relative abundance ratios (`shift in [-0.35, 2.5]`) can be rescued as genomic islands or multi-copy intra-genome repeats at posterior threshold `0.80`.
8. **Deterministic emission**: Bins with total length >= `100,000` bp are kept (falling back to the single largest non-empty cluster only if no cluster reaches 100 kb on tiny fixtures), named `bin_0001`, `bin_0002`, ... in descending size order (tie-broken by minimum contig ID), and emitted tab-separated sorted by contig ID.

## Workflow

- **Inputs**: `<contigs.fna> <depth.tsv> <bams_manifest> <out.tsv> <threads>`.
- **Build entrypoint**: `build.sh` compiles all `src/*.cpp` files with C++17 (`-O3 -std=c++17 -pthread -Wall -Wextra`), adding `-Wl,-rpath,<prefix>/lib` when compiling with a prefix `g++` (e.g., `/opt/nbb-agent-env/bin/g++`) so the resulting `stratabin` binary runs even without `LD_LIBRARY_PATH` set.
- **Runtime entrypoint**: `run.sh` verifies arguments and invokes `stratabin`.
- **Source files**:
  - `src/types.hpp`: shared structs (`Contig`, `SplitSample`, `LinkEdge`, `BamData`, `CalibParams`, `Config`), `SplitMix64` PRNG, and deterministic math/quantile helpers.
  - `src/io.hpp`, `src/io.cpp`: streaming FASTA parser with single-pass canonical 4-mer counting and split-contig sampling; `depth.tsv` parser; BAM manifest parser (supporting `-`, blank lines, CRLF, and relative paths); deterministic TSV writer.
  - `src/inflate.hpp`, `src/inflate.cpp`: pure-C++17 RFC 1951 DEFLATE decompressor and BGZF block reader (zero external libraries).
  - `src/bam_links.hpp`, `src/bam_links.cpp`: parallel BGZF decompression and deterministic sequential BAM record parsing for paired-end outward links, `SA:Z:` split-read links, read length/insert estimation, half-contig empirical variance estimation, and per-contig low-MAPQ tracking.
  - `src/features.hpp`, `src/features.cpp`: Hellinger 4-mer and Freeman-Tukey Markov-2 embeddings, split-contig power-law variance calibration, unsupervised no-BAM read-length estimation, and calibrated TNF/coverage/ratio/link LLR functions.
  - `src/cluster.hpp`, `src/cluster.cpp`: candidate generation, parallel edge scoring, CPM Leiden clustering, bimodal splitting, lazy-heap cluster merging with unimodal truncation-overlap handling, between-contig TNF recalibration, parallel MAP reassignment, and two-pass Bayes-optimal recruitment.
  - `src/main.cpp`: CLI orchestration and per-stage stderr timing diagnostics.
  - `tool.json`: tool name (`StrataBin`), version (`0.1.0`), and execution profile (`device: cpu`, `sequence_type: dna`).
- **Output**: tab-separated `<contig_id>\t<bin_id>` file at `<out.tsv>` with no header, one row per assigned contig.

## References

- Kang DD, Li F, Kirton E, Thomas A, Egan R, An H, Wang Z. MetaBAT 2: an adaptive binning algorithm for robust and efficient genome reconstruction from metagenome assemblies. *PeerJ*. 2019;7:e7359.
- Teeling H, Meyerdierks A, Bauer M, Amann R, Glöckner FO. Application of tetranucleotide frequencies for the assignment of genomic fragments. *Environmental Microbiology*. 2004;6(9):938-947.
- Nissen JN, Johansen J, Allesøe RL, Sønderby CK, Armenteros JJA, Grønbech CH, et al. Improved metagenome binning and assembly using deep variational autoencoders. *Nature Biotechnology*. 2021;39(5):555-560.
- Pan S, Zhao XM, Coelho LP. SemiBin2: self-supervised contrastive learning leads to better MAGs for short- and long-read sequencing. *Bioinformatics*. 2023;39(Suppl 1):i21-i29.
- Wang Z, You R, Han H, Liu W, Sun F, Zhu S. Effective binning of metagenomic contigs using contrastive multi-view representation learning (COMEBin). *Nature Communications*. 2024;15:585.
- Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports*. 2019;9:5233.
- Deutsch P. DEFLATE Compressed Data Format Specification version 1.3. IETF RFC 1951. 1996.

## Development results

All development builds and tests were run on a clean copy of `binner/` outside the submitted directory. The supplied development dataset is `../dev/mini/` (187 contigs, 9.7 Mb, 6 genomes including two *Prochlorococcus marinus* strains, 4 paired-end Illumina-like BAMs totaling 120 MiB compressed). Scoring used `../score.py` via a minimal local shim providing `nbb.contiguity` constants/N50 (outside `binner/`).

### Supplied development dataset (`../dev/mini/`)

Build and inference commands (run from `work/`, with `$SCRATCH` holding the copied build dir and outputs):

```bash
cp -r binner "$SCRATCH/build_v09"
"$SCRATCH/build_v09/build.sh"
"$SCRATCH/build_v09/run.sh" ../dev/mini/contigs.fna ../dev/mini/depth.tsv ../dev/mini/bams "$SCRATCH/eval_out/mini_4lib_bam.tsv" 8
/opt/nbb-agent-env/bin/python "$SCRATCH/run_score.py" ../dev/mini "$SCRATCH/eval_out/mini_4lib_bam.tsv" ../dev/mini
```

Measured results on `../dev/mini/` (final version, plus derived single-sample and no-BAM ablations of `../dev/mini/`):

| Variant | Score (pts) | Missing loss | Split loss | Contam. loss | ARI (bp) | HQ / Clean HQ | Bins | Seq rec. (%) | Foreign (%) | Wall (s) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `4lib` + BAM (`t=8`) | 99.5448 | 0.4552 | 0.0000 | 0.0000 | 1.000000 | 6 / 6 (6 UHQ) | 6/6 | 99.7593 | 0.0000 | 0.852 |
| `4lib` no-BAM (`-`, `t=8`) | 98.9852 | 1.0148 | 0.0000 | 0.0000 | 1.000000 | 6 / 6 (5 UHQ) | 6/6 | 99.5179 | 0.0000 | 0.085 |
| `S1` + BAM (derived 1-lib) | 98.189 | 1.48 | 0.00 | 0.34 | 0.9991 | 6 / 5 | 6/6 | 99.26 | 0.04 | 0.28 |
| `S1` no-BAM (derived 1-lib) | 96.937 | 2.73 | 0.00 | 0.34 | 0.9991 | 6 / 5 | 6/6 | 98.76 | 0.04 | 0.09 |
| `S2` + BAM (derived 1-lib) | 98.537 | 1.46 | 0.00 | 0.00 | 1.0000 | 6 / 6 | 6/6 | 99.25 | 0.00 | 0.27 |
| `S2` no-BAM (derived 1-lib) | 97.021 | 2.98 | 0.00 | 0.00 | 1.0000 | 6 / 6 | 6/6 | 98.67 | 0.00 | 0.08 |
| `S3` + BAM (derived 1-lib) | 98.259 | 1.74 | 0.00 | 0.00 | 1.0000 | 6 / 6 | 6/6 | 99.14 | 0.00 | 0.26 |
| `S3` no-BAM (derived 1-lib) | 97.047 | 2.95 | 0.00 | 0.00 | 1.0000 | 6 / 6 | 6/6 | 98.69 | 0.00 | 0.09 |
| `S4` + BAM (derived 1-lib) | 98.368 | 1.63 | 0.00 | 0.00 | 1.0000 | 6 / 6 | 6/6 | 99.12 | 0.00 | 0.27 |
| `S4` no-BAM (derived 1-lib) | 97.361 | 2.64 | 0.00 | 0.00 | 1.0000 | 6 / 6 | 6/6 | 98.78 | 0.00 | 0.08 |

Resource and determinism measurements on `../dev/mini/` (final version, via `os.wait4`):
- `4lib` + BAM, `threads=8`: 0.852 s wall, 23.9 MiB peak RSS (`user=4.991 s`, `sys=0.122 s`).
- `4lib` + BAM, `threads=4`: 1.216 s wall, 19.3 MiB peak RSS (`user=4.123 s`, `sys=0.080 s`).
- `4lib` + BAM, `threads=1`: 1.674 s wall, 17.7 MiB peak RSS (`user=1.623 s`, `sys=0.040 s`).
- `4lib` no-BAM, `threads=8`: 0.085 s wall, 12.8 MiB peak RSS.
- Determinism: outputs for `threads=1`, `threads=4`, and `threads=8` are byte-identical (`diff` empty), and shuffling both FASTA records and `depth.tsv` rows yields byte-identical output.
- Clean environment check: `env -i PATH=/usr/bin:/bin "$SCRATCH/build_v09/run.sh" ...` succeeded with exit code 0 after adding `-Wl,-rpath` in `build.sh`.
- Early baseline comparison on `../dev/mini/` (`4lib` + BAM): v0.1 (no BAM reader) scored 98.9105 (6/6 HQ, 5/6 clean, 0.084 s); v0.2 (with BAM reader, linear TNF fit) scored 99.5448 on `4lib` but over-merged single-sample ablations (e.g., 65.1048 on `S1` no-BAM, 65.3916 on `S2` + BAM). Replacing linear TNF fit with power-law Hellinger + Freeman-Tukey Markov-2, bounded inter-genome reference, right-tail sigma, tightened cluster-merge coverage variance, and unimodal truncation-overlap handling raised the 10-variant `../dev/mini/` mean from 96.4597 (v0.3) to 98.0250 (v0.9) while eliminating all single-sample over-merges.

### Synthetic stress tests (local validation, not supplied benchmark data)

Run via `eval_suite.py`, `test_strain_madness.py`, `test_edge_cases.py`, and `scale_50k` (all generated in `$SCRATCH`):

- **Synthetic Illumina & HiFi suite (8 datasets, 40–50 genomes with strain pairs, identical-depth pairs, 2x pairs, repeats, islands, noise, and synthetic BGZF BAMs)**: mean 97.4016 (range 93.417–99.180; `s_illu_4lib` 99.071, `s_illu_1lib` 99.180, `s_hifi_4lib` 93.747, `s_hifi_4lib_nobam` 93.417, `s_hifi_1lib` 99.058, `s_hifi_1lib_nobam` 96.888).
- **Hard synthetic & chopped-`mini` suite (9 datasets)**: mean 89.0061 (`h_real_chop_4lib` 92.500, `h_real_chop_1lib` 69.364, `h_real_chop_hifi_1lib` 57.248, `h_hard_illu_4lib` 99.254, `h_hard_illu_1lib` 96.879, `h_hard_hifi_4lib` 97.916, `h_hard_hifi_4lib_nobam` 88.534, `h_hard_hifi_1lib` 99.360, `h_hard_hifi_1lib_nobam` 100.000). Chopping real `../dev/mini/` genomes into 2–14 kb single-sample fragments with no BAMs revealed residual splitting of GC-shifted chromosomal domains (`h_real_chop_1lib`: 12 pure 0%-contamination bins) and noisy HiFi fragments (`h_real_chop_hifi_1lib`: 57.248).
- **100-genome strain-madness synthetic test (4-lib Illumina, no BAM, 15 close strain triplets, 10 identical-depth GC±0.055 pairs, 30% unlabelled noise)**: 99.9800 pts (`100/100` UHQ, `99/100` clean, 0.0000% foreign, 0.99 s).
- **Scale test (`scale_50k`: 50,289 contigs, 200 synthetic genomes, 4-lib, no BAM, under `ulimit -v 16777216`)**: 99.0509 pts, ARI 0.999753, `200/200` bins, `197/200` HQ, 0.0000 split loss, 0.0140% foreign, 11.409 s wall, 788.4 MiB peak RSS.
- **DEFLATE & edge-case tests**: 250/250 randomized `zlib` compatibility fuzz cases (levels 0–9, fixed/dynamic/stored/Huffman-only, overlapping matches, skewed trees) passed; uniform-depth composition-only (10 genomes, all 20x) scored 100.0000; extreme library imbalance (1x/100x/2x/500x) with 50% unlabelled noise scored 100.0000; single-contig circular genomes, opaque contig IDs with `|:/`, missing/NaN/Inf depths, empty/missing BAM fallbacks, and CRLF relative manifests all passed.

### Unmeasured quantities

- Performance on the hidden evaluation panel (real or external Illumina and HiFi-like datasets with 1 or 4 libraries) was not measured because evaluation datasets are withheld.
- Real PacBio HiFi metagenomic assemblies and real HiFi BAMs (including real `SA:Z` error profiles, true HiFi read-length distributions, and real GC/homopolymer bias) were not measured because no HiFi data were supplied in `../dev/mini/`.
- Multi-gigabyte BAM streaming throughput/memory and assemblies exceeding 50,289 contigs (e.g., 200k–1M contigs) were not measured because only the 120 MiB `../dev/mini/` BAMs and local synthetic inputs up to 50,289 contigs were tested.
- Runtime and accuracy against reference tools (e.g., MetaBAT2, VAMB, SemiBin2, COMEBin) were not measured; the harness performs comparative evaluation.
- Standalone build with non-prefix system `g++` (outside `/opt/nbb-agent-env/bin`) was not measured because this session used `/opt/nbb-agent-env/bin/g++`.

## Limits

- CPU-only implementation (`device: cpu`, `sequence_type: dna`); no GPU acceleration.
- Cannot separate strains or species with identical composition, identical coverage across all supplied samples, and no linking reads.
- On heavily fragmented single-sample assemblies without BAMs (especially real chopped DNA or high-noise HiFi fragments with 10–30 kb contigs), GC-shifted chromosomal domains or wide per-contig depth variance can remain split into multiple pure sub-bins (as observed on synthetic `h_real_chop_1lib` and `h_real_chop_hifi_1lib`), trading recall/split-loss to protect against catastrophic `5K` over-merging.
- Without BAMs, the unsupervised read-length autocorrelation estimator falls back to `r_eff = 200` bp if too few mid-length (6–40 kb) tight TNF neighbor pairs exist or if multi-sample depth filtering rejects pairs.
- Non-BGZF compressed BAMs (plain single-member gzip without BGZF `BC` extra field) are skipped with a warning rather than parsed, falling back gracefully to depth + composition binning.
- The pure-C++ DEFLATE reader verifies block `ISIZE` and bounds, but does not verify CRC-32 checksums on compressed blocks.
- Shared cross-genome repeats with low mapping quality (`mapq < 10`) are excluded from core seeding and downweighted in linking, so some true repeats and short (< 1 kb) plasmids/islands without exclusive links remain unassigned.
- Minimum emitted bin size is 100,000 bp (with a largest-cluster fallback only if zero bins reach 100,000 bp), so genuine small genomes or viral/plasmid bins below 100 kb are filtered out when larger bins exist.
- Because the core sparse candidate graph uses sorted projections on large assemblies (`N_core > 4000`), rare outlier contigs in very large high-complexity communities could miss candidate neighbors; BAM links are always added when present.
- `build.sh` embeds `-Wl,-rpath,<prefix>/lib` for prefix `g++` builds, so relocating the compiled binary to a machine where that prefix `lib/` path no longer exists would break dynamic loading of `libstdc++.so.6` (fresh harness builds run inside the same prefix environment).
