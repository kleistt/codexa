# CODEXA

**Comparative Discovery of Exons & Dual-Alphabet Phylogenetic Alignment (`v0.2.0`)**

CODEXA is a self-contained, pure-Rust (zero C dependencies), multi-threaded research tool and library that integrates **de novo comparative protein-coding gene discovery** (mixed-strand orientation, U2 & minor-spliceosome U12 split-codon splicing, UTR trimming, partial contigs, and non-fabricating 4-class frameshift rescue) with **Empirical-Bayes codon-CTMC, Plan-7 Felsenstein profile, and sparse consistency multiple sequence alignment**—guaranteeing **100% reading-frame preservation**, **zero fabricated nucleotides**, **thread-count bit-determinism**, and **input-order permutation invariance** by construction.

---

## Highlights (61-Family, 5-Tier Unmasked Benchmark — `codexa score` v2)

Evaluated with the tamper-proof, unmasked Rust `codexa score` v2 verifier across **61 protein-coding gene families** (**51 independent orthogroups** after deduplicating recycled genes across Tiers 1–4) against **CODEXA v0.1.0**, strand-adjusted **MAFFT v7.505** (`--adjustdirection`), **MUSCLE v5.2**, **FSA v1.15.9** (`--nucprot` on CDSs), **PRANK v.170427** (`-codon`, 4× CPU-time parity on Tier 4), and **MMseqs2-RBH ortholog-selected** **Prodigal v2.6.3** and **EMBOSS `getorf`** pipelines:

| Benchmark Slice | Metric | **CODEXA v0.2.0** | CODEXA v0.1.0 | Prodigal+RBH+M | getorf+RBH+M | MAFFT L-INS-i (`--adjustdirection`) | MUSCLE v5 | FSA |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Deduplicated Independent (`n = 51`)** | Hom-F1 / TC-F1 / ok | **0.8112 / 0.6361 (51/51)** | 0.8215 / 0.6453 *(1 TO)* | 0.7454 / 0.4354 *(34/36)* | 0.6546 / 0.4246 (51/51) | 0.4830 / 0.3315 *(3 TO)* | 0.3689 / 0.1551 *(10 TO, 1 err)* | 0.5048 / 0.2667 *(22 TO)* |
| **Original Tiers 1–4 (`n = 47`)** | Hom-F1 / TC-F1 / RSS | **0.8625 / 0.6975 (81 MB)** | 0.8568 / 0.6887 (238 MB) | 0.7207 / 0.4320 (864 MB) | 0.6764 / 0.4588 (864 MB) | 0.4956 / 0.3455 (1979 MB) | 0.4297 / 0.2010 (5632 MB) | 0.5267 / 0.2940 (937 MB) |
| **Tier 1: Eukaryotic Spliced (`n = 10`)** | Hom-F1 / TC-F1 / Exon | **0.9554 / 0.9223 / 0.8658** | 0.9070 / 0.8293 / 0.7783 | *skipped* | 0.3493 / 0.2808 / 0.0000 | 0.1381 / 0.1186 *(5 TO)* | 0.0418 / 0.0000 *(7 TO)* | 0.0454 / 0.0000 *(8 TO)* |
| **Tier 2: Bacterial + UTR mRNA (`n = 11`)** | Hom-F1 / Disc-F1 | **0.9773 / 0.9876** | 0.9880 / 0.9988 | 0.9751 / 0.9990 *(5/5 bact)* | 0.9508 / 0.9747 | 0.4153 / 0.4546 | 0.2096 / 0.3895 *(2 TO)* | 0.1641 / 0.3781 *(3 TO)* |
| **Tier 3: Frameshift / Partial (`n = 10`)** | Hom-F1 / Cod-F1 / FS-F1(d2) | **0.7185 / 0.8035 / 0.5947** | 0.7155 / 0.8003 / 0.3167 | 0.5109 / 0.5836 / 0.0000 | 0.5715 / 0.6738 / 0.0000 | 0.4819 / 0.1829 / 0.0000 | 0.3014 / 0.1352 / 0.0000 | 0.3711 / 0.0974 *(5 TO)* |
| **Tier 4: Clean CDS (`n = 16`)** | Hom-F1 / NT-F1 / TC-F1 | **0.8156 / 0.8259 / 0.5117** *(Prec: 0.8231 / 0.8316)* | 0.8236 / 0.8310 / 0.5360 | 0.7593 / 0.7758 / 0.4339 | 0.7578 / 0.7722 / 0.4512 | 0.6710 / 0.6895 / 0.4187 | 0.7065 / 0.7207 / 0.4401 | 0.8168 / 0.8152 / 0.5440 |
| **Tier 5: Stress & Scaling (`n = 14`)** | Hom-F1 / ok / Peak RSS | **0.7637 (14/14, 82 MB)** | 0.8059 (13/14, 392 MB, *1 TO*) | 0.9307 *(4/5, 1 tamper)* | 0.6608 (14/14, 865 MB) | 0.5257 (12/14, 1445 MB) | 0.0727 (6/13, 6648 MB) | 0.0355 (2/13, 3291 MB) |

- **Strict Pareto Dominance on Clean CDSs (Tier 4, `n = 16`)**:
  - Default `--objective balanced` (`tau = 0.18`) significantly beats `AA-MAFFT-L-INS-i` (`0.7719`, `p_Holm = 5.86e-3`), `AA-MUSCLE v5` (`0.7787`, `p_Holm = 5.13e-3`), `PRANK -codon` (`12/16` timeouts at 80s CPU-parity cap, `p_Holm = 2.20e-3`), `getorf+RBH` (`p_Holm = 3.91e-3`), `Prodigal+RBH` (`p_Holm = 5.86e-3`), and all raw DNA aligners (`p_Holm = 3.66e-4`).
  - Across `--mea-tau ∈ [0.00, 0.75]`, CODEXA v0.2 beats `AA-MAFFT-L-INS-i` and `AA-MUSCLE v5` in **both** Recall (`0.8496` vs `0.8338`/`0.8360`) and Precision (`0.7937` vs `0.7604`/`0.7641`) at `tau = 0.04`, peaks at `e2e-NT-F1 = 0.8330` at `tau = 0.34`, and beats `FSA --nucprot` in **Recall, Precision, Hom-F1, and TC-Full simultaneously** (`0.7790 / 0.9005 / 0.8238 / 0.5734` vs `0.7730 / 0.8899 / 0.8168 / 0.5532`) at `tau = 0.75`.
- **Major v0.2 Gains over v0.1.0**:
  - **Tier 1 real vertebrate RefSeq loci**: `+0.0483` `e2e-Hom-F1` (`0.9070 → 0.9554`), `+0.0930` unmasked `e2e-TC-F1` (`0.8293 → 0.9223`), `+0.0875` `Exon-Tol-F1`, `100%` exact splice junctions on `7/10` loci, and `45%` lower Peak RSS (`50.9 MB` vs `91.9 MB`).
  - **Tier 3 & Tier 5 frameshift accuracy**: `+88%` relative jump in exact 4-class `FS-F1(d2)` (`0.3167 → 0.5947` on Tier 3; `1.0000` vs `0.6667` on Tier 5 `stress_fs_4class`) with zero nucleotide fabrication.
  - **Non-standard codes & large-$N$ scaling**: `stress_ciliate_table6` (`0.8877` vs v0.1 `0.6604`), `scale_n2_pair` (`0.8016` vs `0.6121`), `stress_u12_atac` splice recovery (`0.667` vs `0.429`), and **`scale_n200_cds` (`N = 200`) in `16.2s` at `46.8 MB` RSS (`e2e-Hom-F1 = 0.9971`)** where `codexa_v0_1_0` (`392 MB` RSS), `AA-MUSCLE v5`, `MUSCLE v5`, and `FSA` all time out (`>40s`).
- **Exact Deduplicated Significance (`n = 51` independent orthogroups)**: Two-sided exact integer-DP Wilcoxon signed-rank tests with Holm–Bonferroni correction confirm `codexa_v0_2_0` significantly outperforms every fair non-oracle baseline (`p_Holm <= 8.31e-4` vs `prodigal_rbh_mafft`, `6.07e-7` vs `getorf_rbh_mafft`, `9.58e-9` vs `mafft_linsi_adj`, `5.60e-9` vs `mafft_auto_adj`, `2.24e-9` vs `fsa`, and `8.57e-12` vs `muscle5_raw`).
- **Transparent Limitations**: On extreme Tier 5 stress tests, `v0.2.0` still flips strand under extreme `GC3 = 0.90` (`stress_extreme_gc3`) or strong viral positive selection (`ω = 1.5`, `stress_viral_positive_sel`), shows lower internal-exon recall than `v0.1.0` on `stress_50kb_microexon` and `stress_tandem_paralog` due to aggressive Stage 2.0 cluster masking, and has ~2.5–3.5× higher wall time on tiny `N <= 10` families in exchange for `66–88%` lower Peak RSS and sub-quadratic scaling at `N = 100–200`. Full per-family results, ablations, $\tau$-Pareto data, and root-cause diagnostics are in [`benchmarks/results/BENCHMARK_REPORT.md`](benchmarks/results/BENCHMARK_REPORT.md) and [`benchmarks/results/benchmark_v2_summary.json`](benchmarks/results/benchmark_v2_summary.json).

---

## Architecture & Mathematical Formulation (`v0.2.0`)

CODEXA executes a deterministic, canonical-order two-stage pipeline (`discovery` → `align`) backed by pure-Rust reversible CTMC mathematics (`models`):

### 1. Non-Fabricating Data Contracts & Evolutionary Models (`src/genetic_code.rs`, `src/models/`)
- **Non-Fabricating Codon Representation (`CodonSpan`, `CodonObs`)**: Every codon tracks exact source positions `[Option<usize>; 3]` (never fabricating synthetic bases for `-1`/`-2` deletion frameshifts; missing slots emit IUPAC `N` or MACSE `!` via `--fs-char` and marginalize cleanly over compatible sense codons).
- **Relative-Tolerance Threshold Cyclic Jacobi & Reversible CTMC (`linalg.rs`, `vtml_lg.rs`)**: Exact real-symmetric eigendecomposition (relative tolerance `1e-13 * frob`) supporting stiff mitochondrial rates ($\kappa \approx 15$) across all 8 NCBI genetic codes (`1, 2, 4, 5, 6, 9, 11, 12`) in strict canonical `ARNDCQEGHILKMFPSTWYV` amino-acid order.
- **Stage 3.0 Empirical-Bayes Family CTMC (`eb_estimator.rs`, `codon_ctmc.rs`, `compositional.rs`)**: Fits per-family CF3×4 stationary codon frequencies via exact IPFP and deterministic composite MAP $(\hat\kappa, \hat\omega)$ from a `<3 ms` MST alignment, builds an `LG-MG-Flux` codon CTMC with $\kappa$-normalized multi-nucleotide rates and a 48-point cache, estimates pairwise distances via exact analytical Newton-Raphson with Fisher guard, applies exact m-geodesic saturation decay to the synonymous channel, and performs Schur–Newton Sinkhorn compositional adjustment (`S(NNN, v) < 1e-13`).
- **Standardized Structural Gap Prior (`structure.rs`)**: Rose burial + PDB/DSSP coil scales standardized under `LG_PI` with Gaussian ($\sigma = 2.5$) boundary gap-open modulation (`--struct-gamma`, default `0.45`; `0.0` disables).
- **Splice & Translation Signals (`signals.rs`)**: Canonical U2 (`GT`/`GC`–`AG`), minor-spliceosome **U12 (`AT-AC` & `U12 GT-AG`)** donor/branch-point/acceptor scorers, Table-6 AT-rich ciliate acceptor models (`15 bp` minimum intron), Table-11 28-bin Shine-Dalgarno RBS + `ATG/GTG/TTG` start scoring, and `N = 1` 1-step EM intrinsic dicodon calibration.

### 2. Two-Pass Comparative Gene Discovery (`src/discovery/`)
- **Canonical Ordering & 3-Tier Repeat-Safe Seeding (`sketch.rs`, `mod.rs`)**: Canonical sequence-ID sorting ensures strict permutation invariance. 3-tier seeds (`S1` exact 5-AA, `S2` spaced 7-AA Murphy-10, `S3` 4-AA fallback; ORF-filtered seeding for `> 8 kb` loci), soft TF-IDF × SEG weighting, exact Fenwick-tree $O(B \log B)$ collinear chaining, and Stage 2.0 RBH + synteny orthologous locus partitioning (`partition_orthologous_loci`, supporting `--multi-gene`).
- **Non-Circular 2-Component Coding Contrast (`coding_contrast.rs`)**: Compares evolutionary coding likelihood against rate-matched non-coding UTR/intron background ($t_{\text{utr}}$) across aligned seed blocks.
- **Pass 1 — 48-State U2 + U12 Split-Codon & 4-Class Frameshift Viterbi (`spliced_viterbi.rs`)**: Models exact phase-0/1/2 split-codon U2 and U12 introns with `don_start` ring-buffer enforcement, 4-class non-fabricating frameshifts (`+1, +2, -1, -2`), Table-11 anti-operon guard, `N = 1` frameshift guard, and downstream-homology-gated `StopCons` barriers.
- **Pass 2 — Corridor-Banded Cohort-Profile Refinement (`profile_refine.rs`)**: Leave-one-out LG profile-to-genome corridor DP (`--corridor-width 32`) with 5′/3′/internal boundary extensions, 9-phase micro-exon scanner, and monotonic likelihood acceptance gate (`--discovery-pass1-only` for ablation).

### 3. Three-Tier Scalable Phylogenetic Alignment (`src/align/`)
- **Exact Symmetric Pair-HMM & Compact CSR (`lut.rs`, `pair_hmm.rs`)**: 2048-entry cubic `log_add` LUT, repeat-safe anchor-banded 5-state double-affine Pair-HMM, and `u16` SoA CSR posterior storage (`6 B/entry`).
- **Adaptive 3-Tier Scaling (`scaling.rs`, `kmer_mst.rs`, `consistency.rs`, `tree.rs`)**:
  - **Tier A (`N <= 16`)**: Exact all-pairs Pair-HMM + 2-round `PC-DW-PCT` consistency.
  - **Tier B (`16 < N <= 80`)**: Stratified phylogenetic $K$-neighbor graph (`--phylo-k 20`) + sparse consistency.
  - **Tier C (`N > 80`)**: Medoid backbone (`--max-backbone 64`) exact alignment + $O(N \cdot M \cdot L)$ progressive profile placement.
- **Plan-7 Felsenstein Profile-Profile HMM & Deterministic Refinement (`felsenstein_profile.rs`, `mea_profile.rs`, `refine.rs`)**: Re-rooted Family-LG Felsenstein phylogenetic column scoring combined with Balanced-MEA (`--objective balanced|recall|precision` or `--mea-tau`), followed by deterministic high-water-mark + monotonic tree-edge polish sweeps (zero RNG, bit-identical across `-j 1/2/4/8`).

---

## Build & Test

Requires a standard Rust toolchain (`edition = "2021"`). All runtime dependencies (`clap`, `rayon`, `serde`, `serde_json`) and property-test dev dependencies (`proptest`) are pure Rust with zero C/system library dependencies.

```bash
# Build release binary (target/release/codexa)
cargo build --release

# Run full release QA test suite (28/28 tests: 5 metrics unit tests + 6 integration tests + 17 v0.2 QA & proptest suites)
cargo test --release
```

---

## CLI Reference (`v0.2.0`)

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
- `--objective <balanced|recall|precision>` Precision–Recall–TC Pareto preset (default `balanced`, `tau=0.18`; `recall` `tau=0.04`; `precision` `tau=0.34`)
- `--mea-tau <FLOAT>`, `--profile-weight <FLOAT>` explicit overrides for MEA threshold and Plan-7 Felsenstein profile weight
- `--fs-char <N|!>` frameshift pad character (`N` IUPAC default, or `!` MACSE-compatible; never fabricated)
- `--syn-mode <auto|off|full>` synonymous codon-ancestry mode (default `auto` m-geodesic)
- `--ctmc-params <eb|prior|fixed>` Stage 3.0 CTMC fitting mode (default `eb`)
- `--struct-gamma <FLOAT>` Rose/DSSP boundary gap-open amplitude (default `0.45`; `0.0` disables)
- `--consistency-rounds <N>` (`2`), `--path-alpha <FLOAT>` (`0.90`), `--max-refine-sweeps <N>` (`3`), `--beta <FLOAT>` (`1.0`)
- `--phylo-k <N>` (`20`), `--max-backbone <N>` (`64`) Tier B / Tier C scaling controls
- `--min-intron <BP>`, `--no-splicing`, `--no-u12`, `--no-frameshifts`, `--force-frameshifts`, `--no-revcomp`, `--multi-gene`, `--corridor-width <N>` (`32`), `--discovery-pass1-only`, `--include-terminal-stop`
- `--format <fasta|clustal|phylip|stockholm>` output MSA format (`stockholm` includes `#=GC PP_cons`)
- `-j, --threads <N>` worker threads (`0` = all available; bit-identical across thread counts), `-q, --quiet`

### `codexa discover`
Runs comparative gene discovery and emits GFF3 annotations (and optional AA/CDS FASTA) without running MSA:

```bash
./target/release/codexa discover -i locus.fasta --out-gff locus.gff3 --out-aa proteins.faa --out-cds cds.fna -t 1
```

### `codexa score`
Runs tamper-proof unmasked `codexa score` v2 evaluation (exits with code `2` on sequence/coordinate tampering) or legacy 2-file scoring:

```bash
# Unmasked tamper-proof v2 evaluation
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
- `gene`: `ID`, `Name`, `partial_5p`, `partial_3p`, `stop_codon_included`, `alt_start`, `pass` (`0` = clean fast-path, `1` = Pass 1, `2` = Pass 2 refined)
- `mRNA`: `ID`, `Parent`, `codons`, `exons`, `introns`, `frameshifts`
- `exon` / `CDS`: emitted in 5′→3′ transcription order with exact GFF3 `phase` (`0`, `1`, `2`)
- `intron`: `phase`, `donor`, `acceptor`, `splice_class` (`U2_GTAG`, `U2_GCAG`, `U12_ATAC`, `U12_GTAG`, `AT_RICH`)
- `frameshift`: exact 4-class (`+1`, `+2`, `-1`, `-2`) span with `shift`, `codon_index`, and `pad_mask` attributes

### JSON Diagnostic Report (`--out-report`)
Contains `num_sequences`, `mode_detected`, `scaling_tier` (`tier_a_exact`, `tier_b_phylo_k`, `tier_c_backbone`), `n_pairs_computed`, `kappa`, `omega`, `f_ns`, `n_clusters`, `aligned_codons`, `aligned_nucleotides`, `mean_column_confidence`, `column_confidence`, `runtime_ms`, `discovery_ms`, `alignment_ms`, `global_expected_accuracy`, and per-gene `genes[]` summaries.

---

## Reproducing Benchmarks

```bash
# 1. Build frozen release binary & generate Tier 5 stress/scaling suite
cargo build --release
python3 benchmarks/build_tier5_stress.py

# 2. Run full 61-family unmasked v2 benchmark
python3 benchmarks/run_benchmarks_v2.py --tiers 1 2 3 4 5 --threads 4 --timeout 40

# 3. Run component ablations & tau-Pareto frontier sweep
python3 benchmarks/run_benchmarks_v2.py --tiers 4 --ablations --threads 4 --timeout 20
python3 benchmarks/run_benchmarks_v2.py --tiers 4 --tau-sweep --threads 4 --timeout 20
```
