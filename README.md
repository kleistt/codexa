# CODEXA

**Comparative Discovery of Exons & Dual-Alphabet Phylogenetic Alignment (`v0.3.1`)**

CODEXA is a self-contained, pure-Rust (zero C dependencies), multi-threaded research tool and library that integrates **de novo comparative protein-coding gene discovery** (mixed-strand orientation, U2 & minor-spliceosome U12 split-codon splicing, UTR trimming, partial contigs, and non-fabricating 4-class frameshift rescue) with **Empirical-Bayes codon-CTMC, Plan-7 Felsenstein profile, and sparse consistency multiple sequence alignment**—guaranteeing **100% reading-frame preservation**, **zero fabricated nucleotides** (including under `--include-terminal-stop`), **thread-count bit-determinism**, and **input-order permutation invariance** by construction.

---

## Highlights (61-Family 5-Tier & 8-Family Held-Out Benchmarks — `codexa score` v2.1)

Evaluated with the tamper-proof, unmasked Rust `codexa score` v2.1 verifier (`codexa-score-v2.1`, excluding degenerate `0/0` metrics for `N = 1` pairwise SP and intron-free `Splice-F1`) across **61 protein-coding gene families** (**51 independent orthogroups** under strict worst-status deduplication; **50 pairwise-scored**) plus **8 never-seen-during-design held-out adversarial genomic families** (seed `20261231`, degenerate U2/U12/ciliate splice motifs and weak/variable bacterial RBS, evaluated strictly zero-tuning) against frozen **CODEXA v0.2.0**, frozen **CODEXA v0.1.0**, strand-adjusted **MAFFT v7.505** (`--adjustdirection`), **MUSCLE v5.2** (raw DNA, no built-in strand adjustment), **FSA v1.15.9** (`--nucprot` on Table-1 clean CDSs, DNA mode elsewhere), **PRANK v.170427** (`-codon`, 4× CPU-time parity on clean CDSs), and **RBH ortholog-selected** **Prodigal v2.6.3** and **EMBOSS `getorf`** pipelines (MMseqs2 RBH for `2 <= N <= 60` and `<= 1500` ORFs; 4-mer AA Jaccard RBH at `N = 100, 200`):

| Benchmark Slice | Metric | **CODEXA v0.3.1** | CODEXA v0.2.0 | CODEXA v0.1.0 | Prodigal+RBH+M | getorf+RBH+M | MAFFT L-INS-i (`--adjustdirection`) | MUSCLE v5 | FSA |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Deduplicated Independent (`n = 51`, strict worst-status)** | Hom-F1 / TC-ge2-F1 / ok | **0.8700 / 0.7219 (51/51)** | 0.8075 / 0.6593 (51/51) | 0.8178 / 0.6677 *(1 TO)* | 0.7345 / 0.4136 *(36/36, 0 err)* | 0.6470 / 0.4504 (51/51) | 0.4550 / 0.3291 *(7 TO)* | 0.3439 / 0.1136 *(13 TO, 1 err)* | 0.3745 / 0.1287 *(13 TO)* |
| **Original Tiers 1–4 (`n = 47`)** | Hom-F1 / TC-ge2-F1 / RSS | **0.8723 / 0.7241 (59.6 MB)** | 0.8625 / 0.7155 (82.9 MB) | 0.8568 / 0.7086 (225.0 MB) | 0.7130 / 0.4158 (864 MB) | 0.6755 / 0.4814 (864 MB) | 0.4971 / 0.3720 (1469 MB) | 0.4302 / 0.1965 (7594 MB) | 0.4372 / 0.1966 (2407 MB) |
| **Full 61-Family (`n = 61`, `60` pairwise)** | Hom-F1 / Splice-F1 (19) | **0.8882 / 0.7645 (61/61)** | 0.8372 / 0.6177 (61/61) | 0.8432 / 0.6271 *(1 TO)* | 0.7345 / — *(36/36)* | 0.6668 / 0.0000 (61/61) | 0.4941 / 0.0000 *(7 TO)* | 0.3826 / 0.0000 *(14 TO, 1 err)* | 0.3875 / 0.0000 *(13 TO)* |
| **Tier 1: Eukaryotic Spliced (`n = 10`)** | Hom-F1 / Splice-F1 / Exon | **0.9551 / 0.8820 / 0.8945** | 0.9554 / 0.8379 / 0.8658 | 0.9070 / 0.8133 / 0.7783 | *skipped* | 0.3493 / 0.0000 / 0.0000 | 0.1379 / 0.0000 *(5 TO)* | 0.0418 / 0.0000 *(7 TO)* | 0.0354 / 0.0000 *(6 TO)* |
| **Tier 2: Bacterial + UTR mRNA (`n = 11`)** | Hom-F1 / Disc-F1 / FP-FS | **0.9857 / 0.9996 / 0** | 0.9773 / 0.9876 / 5 | 0.9880 / 0.9988 / 0 | 0.9750 / 0.9990 *(5/5 bact)* | 0.9507 / 0.9747 / 0 | 0.4153 / 0.4546 / 0 | 0.2337 / 0.4149 *(1 TO)* | 0.1728 / 0.3939 / 0 |
| **Tier 3: Frameshift / Partial (`n = 10`, intron-free)** | Hom-F1 / FS-F1(d2) / FP-Intr | **0.7586 / 0.7264 / 9** | 0.7185 / 0.5947 / 13 | 0.7155 / 0.3167 / 40 | 0.5097 / 0.0000 / 0 | 0.5714 / 0.0000 / 0 | 0.4821 / 0.0000 / 0 | 0.3014 / 0.0000 / 0 | 0.2813 / 0.0000 / 0 |
| **Tier 4: Clean CDS (`n = 16`)** | Hom-F1 / NT-F1 / TC-ge2-F1 | **0.8135 / 0.8254 / 0.5028** *(Prec: 0.8199 / 0.8281)* | 0.8156 / 0.8259 / 0.5007 | 0.8236 / 0.8310 / 0.5007 | 0.7582 / 0.7763 / 0.4413 | 0.7551 / 0.7692 / 0.4565 | 0.6750 / 0.6940 / 0.4402 | 0.7065 / 0.7207 / 0.4451 | 0.8168 / 0.8152 / 0.4778 |
| **Tier 5: Stress & Scaling (`n = 14`, `13` pairwise)** | Hom-F1 / Splice-F1 (9) / ok | **0.9460 / 0.6339 (14/14)** | 0.7455 / 0.3730 (14/14) | 0.7897 / 0.4202 *(1 TO)* | 0.8676 / — *(5/5)* | 0.6353 / 0.0000 (14/14) | 0.4828 / 0.0000 *(2 TO)* | 0.0727 / 0.0000 *(6 TO, 1 err)* | 0.0482 / 0.0000 *(7 TO)* |
| **Held-Out Stress (`n = 8`, degenerate motifs, zero-tuning)** | Hom-F1 / Splice-F1 (3–4) / ok | **0.7306 / 0.6571 *(7/8, 1 TO)*** | 0.6349 / 0.6599 (8/8) | 0.7813 / 0.4325 (8/8) | 0.5836 / — *(4/4)* | 0.6012 / 0.0000 (8/8) | 0.3973 / 0.0000 *(1 TO)* | 0.1265 / 0.0000 *(2 TO, 1 err)* | 0.0801 / 0.0000 *(2 TO)* |

- **Main 5-Tier Results & Honest Distributional Decomposition**:
  - **Deduplicated Independent Orthogroups (`n = 51`, `50` pairwise-scored)**: **`0.8700`** `e2e-Hom-F1` (`+0.0626` mean vs `v0.2.0` `0.8075`, raw two-sided Wilcoxon `p = 0.0528`, `p_Holm (joint) = 0.2764`, `p_Holm (imp) = 0.2113`; `+0.0497` joint / `+0.0522` mean vs `v0.1.0` `0.8178`, raw `p = 0.0461`, `p_Holm (joint) = 0.2764`, `p_Holm (imp) = 0.1436`). Overall cross-tier gains over `v0.2.0`/`v0.1.0` are **not Holm-significant** and are concentrated in extreme stress recoveries: median paired deltas are `+0.0004` vs `v0.2.0` (`w/l/t = 26/18/6`) and `+0.0050` vs `v0.1.0` (`30/17/3`), with the 5 targeted Tier 5 recoveries accounting for **`84.8%`** of net `v0.3.1 − v0.2.0` delta (`76.8%` of gross positive delta; Tiers 1–4 deduplicated `n = 37` mean `+0.0141`, median `0.0000`). Secondary structural metrics advance cleanly across versions: spliced-only `Splice-F1` **`0.7645`** (`19` spliced orthogroups, vs `0.6177` v0.2 / `0.6271` v0.1), `Exon-Tol-F1` **`0.7949`** (vs `0.6323` / `0.7050`), `FS-F1(d2)` **`0.7513`** (vs `0.6315` / `0.3485`), and total false-positive frameshifts cut **86%** (`42` v0.2 / `34` v0.1 → **`6`**).
  - **Tier 5 Adversarial Stress Recovery (`+0.2004` over v0.2.0; `+0.1522` joint over v0.1.0, `p_Holm (imp) = 0.0312`)**: Resolves every major `v0.2.0` Tier 5 failure — `stress_50kb_microexon` (`0.5792 → 0.9870`), `stress_u12_atac` (`0.7358 → 0.9928`, `100%` exact U12 + U2 splices), `stress_extreme_gc3` (`0.0000 → 0.7300`), `stress_bacterial_operon` (`0.9717 → 1.0000`), `stress_tandem_paralog` (`0.7358 → 1.0000`, `100%` splices), and `stress_viral_positive_sel` (`0.0000` in both v0.1 and v0.2 → **`0.9933`**, `0` FP-FS).
  - **Fresh Held-Out Adversarial Genomic Benchmark (`n = 8`, Seed `20261231`, Zero Tuning)**: Evaluated once on 8 brand-new degenerate-motif families without any post-hoc tuning. `v0.3.1` completes `7/8` (`0.7306` mean Hom-F1 on completed loci, `+0.1311` joint vs `v0.2.0`, `-0.0226` joint vs `v0.1.0`; `Splice-F1 = 0.6571` vs `0.4325` v0.1; `FS-F1(d2) = 0.4000` vs `0.2000` v0.1; `0` intron-free FP introns vs `5` in v0.1; `1` FP-FS vs `4` v0.2 / `9` v0.1), delivering decisive out-of-sample wins on `ho_viral_pos_sel_220` (`1.0000` vs `0.0000`/`0.0000`), `ho_ciliate_degenerate_t6` (`0.8986`, `Splice-F1 = 0.9714`, `0` FP introns vs `0.8389`/`0.8511`), `ho_u12_degenerate` (`100%` exact degenerate U12/U2 `Splice-F1 = 1.0000`, `0.8009` Hom-F1), and `ho_multi_fs_div_utr` (`0.8033`, `FS-F1 = 0.8000`, `0` FP-FS), while candidly exposing three v0.4 frontiers (`ho_bact_operon_weak_sd_fs` `0.0000` where a 100%-identical flanking gene outranked the 69%-ID target gene as Cluster 0; `ho_gc3_high_spliced` `0.6177` Exon-2 skip under position-homogeneous `f_obs`; `ho_long_intron_35kb` `TIMEOUT` at `40s`).
  - **Tier 1–3 Discovery & Frameshift Accuracy**: Beats `v0.1.0` on **`10/10` Tier 1 RefSeq loci** (`+0.0480` Hom-F1, `p_Holm = 0.0254`), eliminates all Tier 1 & Tier 2 false frameshifts (`0` FP-FS), fixes `INS` (`0.8521`, `Splice-F1 = 0.0000 → 0.9153`, `Disc-F1 = 1.0000`, `Splice-F1 = 1.0000`) and `bact_atpD` (`0.8619 → 0.9813`, `Exon-Tol-F1 = 1.0000`), proves Pass-2 significance across **all 10/10 Tier 1 loci** (`+0.1102` Hom-F1 vs `A7_pass1_only`, `p_Holm = 0.0137`), and lifts Tier 3 `e2e-Hom-F1` to **`0.7586`** (`+0.0401` vs v0.2) and `FS-F1(d2)` to **`0.7264`**.
  - **Sub-Quadratic Large-$N$ Scaling**: `scale_n100_cds` (`N = 100`) completes in **`7.30s` / `42.8 MB` RSS** (`0.9959` Hom-F1) and `scale_n200_cds` (`N = 200`) in **`15.61s` / `46.8 MB` RSS** (`0.9955` Hom-F1; `2.4×` faster and `4.1×` lower RSS than oracle `aa_muscle5`, while `v0.1.0`, `muscle5_raw`, `fsa`, and `prank_codon` time out).
- **Exact Deduplicated Significance vs. Community Baselines (`n = 51`, strict worst-status)**: Two-sided exact integer-DP Wilcoxon signed-rank tests with Holm–Bonferroni correction confirm `codexa_v0_3_0` (`v0.3.1`) beats every fair non-oracle baseline on **both** `p_Holm (joint)` and `p_Holm (imp)`: `prodigal_rbh_mafft` (`p_Holm = 1.10e-05`), `getorf_rbh_mafft` (`<1e-6`), `mafft_linsi_adj` (`<1e-6`), `mafft_auto_adj` (`<1e-6`), `fsa` (`p_Holm (joint) = 1.00e-05`, `p_Holm (imp) < 1e-6`), and `muscle5_raw` (`<1e-6`).
- **Tier 4 Clean CDS Peers & Operating-Point Frontier (`n = 16`)**:
  - Default `--objective balanced` (`tau = 0.18`) significantly beats `aa_mafft_linsi` (`0.7723`, `p_Holm (joint) = 0.0088`), `aa_muscle5` (`0.7787`, `p_Holm (joint) = 0.0085`), `prodigal_rbh_mafft` (`0.7582`, `p_Holm (joint) = 0.0078`), `getorf_rbh_mafft` (`0.7551`, `p_Holm (joint) = 0.0049`), and all raw DNA aligners (`p_Holm = 3.97e-04`), and ties `fsa --nucprot` (`0.8168`, `p_Holm = 1.0000`) while leading `fsa` on `e2e-NT-F1` (`0.8254` vs `0.8152`) and `e2e-TC-ge2-F1` (`0.5028` vs `0.4778`). `prank_codon` timed out on `11/16` divergent families at the 80s 1T cap and tied `codexa_v0_3_0` (`Δ = +0.0001`, `p_Holm (joint) = 1.0000`, `p_Holm (imp) = 0.0049`) on the `5` completed families (`4/5` of which have PRANK-derived references).
  - Both shipped `--objective recall` (`tau = 0.06`) and `--objective balanced` (`tau = 0.18`) presets simultaneously exceed `aa_mafft_linsi` and `aa_muscle5` in Recall and Precision on both held-out `dev_cal` (`n = 6`) and Tier 4 (`n = 16`); on the diagnostic `--mea-tau` sweep, `tau = 0.75` (a diagnostic frontier point, not a CLI preset) simultaneously exceeds `fsa --nucprot` across Recall, Precision, NT-F1, Hom-F1, `TC-ge2-F1`, `TC-Full-F1`, and `TC-Full`.
- **Transparent Limitations**: `HBB` regressed vs v0.2 (`0.9395 → 0.8358`, `Splice-F1 = 0.3333`, though `0` vs `6` FP-FS and still above v0.1 `0.8221`); `stress_ciliate_table6` improved `Splice-F1` (`0.0000 → 0.2051`) and cut `FP-FS` (`7 → 1`) while trading `e2e-Hom-F1` (`0.8877 → 0.8094`); `stress_50kb_microexon` skips the 6-bp micro-exon (`Splice-F1 = 0.4000`, `Disc-R = 0.991`) and peaks at `148.9 MB` / `34.5s` (all other `60/61` main families stay `<= 59.6 MB`; held-out `ho_long_intron_35kb` timed out at `40s`); high-GC3 spliced loci still lose an exon (`stress_extreme_gc3` `0.7300`, `ho_gc3_high_spliced` `0.6177`); Tier 3 still has `9` FP introns across `4/10` intron-free loci; and small families (`N <= 10`, `n = 59`) have a **`4.05×`** median wall-time ratio vs `v0.1.0` (`1.49×–24.94×`; `1.10×` vs `v0.2.0`). Full per-family tables, held-out results, ablations, `dev_cal` calibration, and verified GFF3 diagnostics are in [`benchmarks/results/BENCHMARK_REPORT.md`](benchmarks/results/BENCHMARK_REPORT.md) and [`benchmarks/results/benchmark_v3_summary.json`](benchmarks/results/benchmark_v3_summary.json).

---

## Architecture & Mathematical Formulation (`v0.3.1`)

CODEXA executes a deterministic, canonical-order two-stage pipeline (`discovery` → `align`) backed by pure-Rust reversible CTMC mathematics (`models`):

### 1. Non-Fabricating Data Contracts & Evolutionary Models (`src/genetic_code.rs`, `src/io.rs`, `src/models/`)
- **Non-Fabricating Codon Representation & Strict Input Validation (`CodonSpan`, `CodonObs`, `io.rs`)**: Every codon tracks exact source coordinates `[Option<usize>; 3]` (never fabricating synthetic bases for `-1`/`-2` deletion frameshifts or `--include-terminal-stop`, which reads exact terminal stop bases verbatim from the original input via `align_discovered_genes_v2_with_raw`). FASTA input validation rejects empty files, stray non-empty sequence data before the first `>` header, empty/duplicate sequence IDs, and non-IUPAC nucleotide bytes.
- **Relative-Tolerance Threshold Cyclic Jacobi & Reversible CTMC (`linalg.rs`, `vtml_lg.rs`)**: Exact real-symmetric eigendecomposition (relative tolerance `1e-13 * frob`) supporting stiff mitochondrial rates ($\kappa \approx 15$) across all 8 NCBI genetic codes (`1, 2, 4, 5, 6, 9, 11, 12`) in strict canonical `ARNDCQEGHILKMFPSTWYV` amino-acid order.
- **Stage 3.0 Empirical-Bayes Family CTMC (`eb_estimator.rs`, `codon_ctmc.rs`, `compositional.rs`)**: Fits per-family CF3×4 stationary codon frequencies via exact IPFP and deterministic per-MST-branch grouped composite MAP $(\hat\kappa, \hat\omega)$ (`fit_family_grouped`), builds an `LG-MG-Flux` codon CTMC with $\kappa$-normalized multi-nucleotide rates, exact Karlin–Altschul `c_cod` calibration across exact, IUPAC, and partial-deletion observations for arbitrary `--beta`, 48-point transition caching, analytical Newton–Raphson pairwise distances with Fisher guard, exact m-geodesic synonymous saturation decay, and Schur–Newton Sinkhorn compositional adjustment (`S(NNN, v) < 1e-13`).
- **Opt-In Standardized Structural Gap Prior (`structure.rs`)**: Rose burial + PDB/DSSP coil scales standardized under `LG_PI` with Gaussian ($\sigma = 2.5$) boundary gap-open modulation (`--struct-gamma`, default **`0.0`** calibrated on `benchmarks/dev_cal/`; e.g. `--struct-gamma 0.45` enables).
- **Splice & Translation Signals (`signals.rs`)**: Canonical U2 (`GT`/`GC`–`AG`), minor-spliceosome **U12 (`AT-AC` & `U12 GT-AG`)** donor/branch-point/acceptor scorers, Table-6 AT-rich ciliate acceptor & steep intron-length models (`15 bp` minimum intron), Table-11 **16-nt upstream (`[-20, -4]`) Shine-Dalgarno RBS** scanner (7 substrings of `AGGAGG` + 5/6 near-exact match) + `ATG/GTG/TTG` start scoring, and `N = 1` 1-step EM intrinsic dicodon calibration.

### 2. Two-Pass Comparative Gene Discovery (`src/discovery/`)
- **Canonical Ordering & 3-Tier Repeat-Safe Seeding (`sketch.rs`, `mod.rs`)**: Canonical sequence-ID sorting guarantees strict permutation invariance, and `all_clean_forward_orfs` guards against stop-free reverse-complement mixed-strand cohorts before skipping strand sync. 3-tier translated seeds (**`S1`** exact **4-AA**, **`S2A`** Murphy-10 spaced `110111` [span 6, weight 5], **`S2B`** `1011011` [span 7, weight 5], **`S3`** **3-AA** BLOSUM62 neighborhood fallback on loci `<= 20 kb`; deduplicated multi-tier two-hit filtering across `S1+S2A+S2B` on `> 10 kb` loci and ORF-filtered seeding on `> 8 kb` loci), soft TF-IDF × SEG weighting, exact Fenwick-tree $O(B \log B)$ collinear chaining, cohort stop-avoidance asymmetry + per-sequence ORF-collapse single-exon rescue (handling $\omega > 1$ positive selection and extreme `GC3`), and Stage 2.0 RBH + synteny orthologous locus partitioning (`partition_orthologous_loci` with exact aligned coding block overlap and `60 kb` bridging, supporting consistent `--multi-gene` sibling cluster outputs in both `align` and `discover`).
- **Non-Circular 2-Component Coding Contrast (`coding_contrast.rs`)**: Compares evolutionary coding likelihood against rate-matched non-coding UTR/intron background ($t_{\text{utr}} = \mathrm{clamp}(0.34\,t, 0.008, 1.40)$) across aligned seed blocks.
- **Pass 1 — 48-State U2 + U12 Split-Codon & 4-Class Frameshift Viterbi (`spliced_viterbi.rs`)**: Models exact phase-0/1/2 split-codon U2 and U12 introns with `don_start` ring-buffer enforcement, 4-class non-fabricating frameshifts (`+1, +2, -1, -2`, gated on comparative homology unless `--force-frameshifts`), hardened 60-bp Table-11 anti-operon guard, and downstream-homology-gated exon-continuation / `StopCons` barriers.
- **Pass 2 — Corridor-Banded Cohort-Profile Refinement (`profile_refine.rs`)**: Leave-one-out LG profile-to-genome corridor DP (`--corridor-width 32`) with cohort-wide scale-homogeneous `consistent_seed_quality` seed selection, Pass-1 exon corridor superset preservation, 5′/3′/internal boundary extensions, 9-phase micro-exon scanner, and parsimony-gated monotonic acceptance (`--discovery-pass1-only` respected across primary and secondary `--multi-gene` clusters).

### 3. Three-Tier Scalable Phylogenetic Alignment (`src/align/`)
- **Exact Symmetric Pair-HMM & Compact CSR (`lut.rs`, `pair_hmm.rs`)**: 2048-entry **degree-4 (quartic)** midpoint Taylor `log_add` LUT (`< 1e-13` error), repeat-safe anchor-banded 5-state double-affine Pair-HMM, exact classic Gerstein–Sonnhammer–Chothia (1994) clade weights (zero leaf initialization), and `u16` SoA CSR posterior storage (`6 B/entry`).
- **Adaptive 3-Tier Scaling (`scaling.rs`, `kmer_mst.rs`, `consistency.rs`, `tree.rs`)**:
  - **Tier A (`N <= 16`)**: Exact all-pairs Pair-HMM + 2-round `PC-DW-PCT` consistency (`tier_a_exact`).
  - **Tier B (`16 < N <= 80`)**: Stratified phylogenetic $K$-neighbor graph (`--phylo-k 20`) + sparse consistency (`tier_b_phylo_k{k}`).
  - **Tier C (`N > 80`)**: Medoid backbone (`--max-backbone 64`) exact alignment + top-3 closest clade-profile banded 5-state Forward–Backward placement ($O(N \cdot L \cdot W_{\text{prof}})$, `tier_c_backbone_m{m}_k{k}`, with center-star insertion sub-alignment up to `64` runs / `128` codons).
- **Plan-7 Felsenstein Profile-Profile HMM & Deterministic Refinement (`felsenstein_profile.rs`, `mea_profile.rs`, `refine.rs`)**: Re-rooted Family-LG Felsenstein phylogenetic column scoring (monotone `build_widened_dec_band` preserving both lower and upper autowidened CSR bounds + zero-emission baseline calibration) combined with Balanced-MEA (`--objective balanced|recall|precision` or `--mea-tau`), followed by deterministic high-water-mark + monotonic tree-edge polish sweeps (zero RNG, bit-identical across `-j 1/2/4/8`).

---

## Build & Test

Requires a standard Rust toolchain (`edition = "2021"`). All runtime dependencies (`clap`, `rayon`, `serde`, `serde_json`) and property-test dev dependencies (`proptest`) are pure Rust with zero C/system library dependencies.

```bash
# Build release binary (target/release/codexa)
cargo build --release

# Run full release QA test suite (39/39 tests: 5 metrics unit tests + 6 integration tests + 28 v0.2/v0.3 QA & proptest suites)
cargo test --release
```

---

## CLI Reference (`v0.3.1`)

### `codexa align`
Discovers protein-coding regions in raw genomic loci, spliced genes, UTR-flanked transcripts, frameshifted contigs, or clean CDSs, and emits frame-exact codon/AA alignments, GFF3 annotations, and JSON diagnostics.

```bash
./target/release/codexa align \
  -i input.fasta \
  --out-codon aligned_codons.fasta \
  --out-aa aligned_proteins.fasta \
  --out-gff annotations.gff3 \
  --out-report diagnostics.json \
  --mode auto \
  --objective balanced \
  -t 1
```

Key flags:
- `--mode <auto|genomic|transcript|clean-cds>` (default `auto`)
- `-t, --table <ID>` NCBI genetic code table (`1, 2, 4, 5, 6, 9, 11, 12`; default `1`)
- `--objective <balanced|recall|precision>` Precision–Recall–TC Pareto preset (default `balanced`, `tau = 0.18, w_prof = 0.18`; `recall`, **`tau = 0.06`**, `w_prof = 0.18`; `precision`, `tau = 0.34, w_prof = 0.15`)
- `--mea-tau <FLOAT>`, `--profile-weight <FLOAT>` explicit overrides for MEA threshold and Plan-7 Felsenstein profile weight
- `--fs-char <N|!>` frameshift pad character (`N` IUPAC default, or `!` MACSE-compatible; never fabricated)
- `--syn-mode <auto|off|full>` synonymous codon-ancestry mode (default `auto` m-geodesic)
- `--ctmc-params <eb|prior|fixed>` Stage 3.0 CTMC fitting mode (default `eb`)
- `--struct-gamma <FLOAT>` Rose/DSSP boundary gap-open amplitude (default **`0.0`** calibrated on `dev_cal`; e.g. `0.45` enables)
- `--consistency-rounds <N>` (`2`), `--path-alpha <FLOAT>` (`0.90`), `--max-refine-sweeps <N>` (`3`), `--beta <FLOAT>` (`1.0`)
- `--phylo-k <N>` (`20`), `--max-backbone <N>` (`64`) Tier B / Tier C scaling controls
- `--min-intron <BP>`, `--no-splicing`, `--no-u12`, `--no-frameshifts`, `--force-frameshifts`, `--no-revcomp`, `--corridor-width <N>` (`32`), `--discovery-pass1-only`, `--include-terminal-stop`
- `--multi-gene` emits cluster 0 in the primary `--out-*` files and aligned sibling files `<stem>.cluster_<k>.<ext>` (`k >= 1`) for every secondary orthologous cluster so MSA, GFF3, and JSON report remain 1-to-1 consistent
- `--format <fasta|clustal|phylip|stockholm>` output MSA format (`stockholm` includes `#=GC PP_cons`)
- `-j, --threads <N>` worker threads (`0` = all available; bit-identical across thread counts), `-q, --quiet`

### `codexa discover`
Runs comparative gene discovery and emits GFF3 annotations (and optional AA/CDS FASTA, plus consistent `<stem>.cluster_<k>.<ext>` sibling files for secondary clusters `k >= 1` under `--multi-gene`, with plain `seq_id` headers matching each cluster's GFF3) without running MSA; supports the same discovery controls (`--mode`, `--table`, `--min-intron`, `--no-splicing`, `--no-u12`, `--no-frameshifts`, `--force-frameshifts`, `--no-revcomp`, `--corridor-width`, `--discovery-pass1-only`, `--multi-gene`, `-j`):

```bash
./target/release/codexa discover -i locus.fasta --out-gff locus.gff3 --out-aa proteins.faa --out-cds cds.fna -t 1
```

### `codexa score`
Runs tamper-proof unmasked `codexa score` v2.1 evaluation (`codexa-score-v2.1`, exits with code `2` on sequence/coordinate tampering) or legacy 2-file scoring:

```bash
# Unmasked tamper-proof v2.1 evaluation
./target/release/codexa score \
  --raw-input input.fasta \
  --ref-msa truth_codon_msa.fasta \
  --ref-gff truth.gff3 \
  --pred-msa predicted_codons.fasta \
  --pred-gff predicted.gff3 \
  --stop-policy reconcile

# Legacy 2-file evaluation
./target/release/codexa score --reference truth.fasta --pred predicted.fasta [--nucleotide]
```

---

## Output Schemas

### GFF3 (`--out-gff`)
Emits `##gff-version 3` with exact 1-based inclusive coordinates mapped back onto the **original input sequence and strand** (`+` or `-`):
- `gene`: `ID`, `Name`, `partial_5p`, `partial_3p`, `pass` (`0` = clean fast-path, `1` = Pass 1, `2` = Pass 2 refined)
- `mRNA`: `ID`, `Parent`, `codons`, `exons`, `introns`, `frameshifts`, `stop_codon_included`, `alt_start` (when non-`ATG` start)
- `exon` / `CDS`: emitted in 5′→3′ transcription order with exact GFF3 `phase` (`0`, `1`, `2`)
- `intron`: `phase`, `donor`, `acceptor`, `splice_class` (`U2GtAg`, `U2GcAg`, `U12AtAc`, `U12GtAg`)
- `frameshift`: exact 4-class (`+1`, `+2`, `-1`, `-2`) span with `shift`, `codon_index`, `real_nt`, `missing_nt`, `pad_mask`, and `ambiguous_slot` attributes

### JSON Diagnostic Report (`--out-report`)
Contains `num_sequences`, `mode_detected`, `scaling_tier` (`tier_a_exact`, `tier_b_phylo_k{k}`, `tier_c_backbone_m{m}_k{k}`), `n_pairs_computed`, `kappa`, `omega`, `f_ns`, `n_clusters`, `aligned_codons`, `aligned_nucleotides`, `mean_column_confidence`, `column_confidence`, `runtime_ms`, `discovery_ms`, `alignment_ms`, `global_expected_accuracy`, and per-gene `genes[]` summaries.

---

## Reproducing Benchmarks

`run_benchmarks_v2.py` supports configurable comparison binaries via `--v03-bin`, `--v02-bin`, and `--v01-bin` (or `CODEXA_V02_BIN`/`CODEXA_V01_BIN`), and applies a `4×` single-threaded CPU-parity cap (`min(4 * timeout, 720s)`) unless `--strict-wall-timeout` is passed (so `--timeout 20` yields an `80s` 1T cap and `--timeout 40` yields a `160s` 1T cap):

```bash
# 1. Build frozen release binary & generate Tier 5 + Held-Out adversarial stress suites
cargo build --release
python3 benchmarks/build_tier5_stress.py
python3 benchmarks/build_heldout_stress.py

# 2. Pre-benchmark out-of-sample dev_cal calibration (--struct-gamma & tau sweep)
python3 benchmarks/run_benchmarks_v2.py --cal-struct-gamma --threads 4 --timeout 30
python3 benchmarks/run_benchmarks_v2.py --dev-cal --tau-sweep --tools aa_mafft_linsi aa_muscle5 fsa --threads 4 --timeout 20

# 3. Run unmasked v2.1 test tiers & fresh held-out stress suite (zero post-hoc tuning)
python3 benchmarks/run_benchmarks_v2.py --tiers 1 --threads 4 --timeout 25
python3 benchmarks/run_benchmarks_v2.py --tiers 2 3 4 --threads 4 --timeout 20
python3 benchmarks/run_benchmarks_v2.py --tiers 5 --threads 4 --timeout 50
python3 benchmarks/run_benchmarks_v2.py --heldout --threads 4 --timeout 40

# 4. Run complete Tier 1 (all 10 loci) & Tier 4 (all 16 families) ablations + Tier 4 tau-Pareto frontier
python3 benchmarks/run_benchmarks_v2.py --tiers 1 --ablations --threads 4 --timeout 25
python3 benchmarks/run_benchmarks_v2.py --tiers 4 --ablations --threads 4 --timeout 20
python3 benchmarks/run_benchmarks_v2.py --tiers 4 --tau-sweep --tools aa_mafft_linsi aa_muscle5 fsa --threads 4 --timeout 20
```
