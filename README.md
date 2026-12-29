# CODEXA

**Comparative Discovery of Exons & Dual-Alphabet Structural Consistency Alignment**

CODEXA (`v0.1.0`) is a self-contained, multi-threaded Rust research tool and library that integrates **de novo comparative protein-coding gene discovery** (including mixed-strand orientation, multi-exon split-codon splicing, UTR trimming, partial contigs, and frameshift rescue) with **encoded-amino-acid and codon-ancestry multiple sequence alignment**—guaranteeing **100% reading-frame preservation** (`gap_len % 3 == 0`) by construction.

---

## Highlights (47-Family, 4-Tier Benchmark)

Across **47 protein-coding gene families** spanning real eukaryotic multi-exon genomic loci, real bacterial genomic windows, UTR-flanked vertebrate mRNAs, frameshifted/partial/mixed-strand loci, and pure clean trimmed CDSs (including twilight-zone `22–28%` AA identity):

| Benchmark Tier | Metric | **CODEXA** | MAFFT `--auto` | MAFFT L-INS-i | MUSCLE v5 | MUSCLE v3 |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **Overall (n = 47)** | SP-F1 / TC / Fr | **0.8975 / 0.7120 / 1.000** | 0.6326 / 0.2418 / 0.471 *(3 TO)* | 0.6322 / 0.2591 / 0.490 *(6 TO)* | 0.6324 / 0.2558 / 0.366 *(7 TO)* | 0.6113 / 0.2549 / 0.439 *(7 TO)* |
| **Tier 1: Eukaryotic Spliced (n = 10)** | SP-F1 / TC / DiscF1 | **0.9866 / 0.9546 / 0.9511** | 0.6857 / 0.2577 / 0.2895 *(3 TO)* | 0.7367 / 0.4462 / 0.3572 *(6 TO)* | 0.7736 / 0.5253 / 0.3390 *(7 TO)* | 0.7752 / 0.5253 / 0.3390 *(7 TO)* |
| **Tier 2: Bacterial + UTR mRNA (n = 11)** | SP-F1 / TC / DiscF1 | **0.9941 / 0.9833 / 0.9988** | 0.5943 / 0.0868 / 0.6612 | 0.5885 / 0.0869 / 0.6612 | 0.5937 / 0.0880 / 0.6612 | 0.5915 / 0.0879 / 0.6612 |
| **Tier 3: Frameshift / Partial (n = 10)** | SP-F1 / TC / Fr | **0.8085 / 0.4957 / 1.000** | 0.4972 / 0.0713 / 0.441 | 0.4972 / 0.0713 / 0.441 | 0.4913 / 0.0585 / 0.320 | 0.4910 / 0.0691 / 0.396 |
| **Tier 4: Clean CDS (n = 16)** | SP-F1 / TC | **0.8310 / 0.5091** | 0.7204 / 0.4480 | 0.7204 / 0.4480 | 0.7207 / 0.4440 | 0.6695 / 0.4351 |

- **Strongest head-to-head baselines**:
  - On **Tier 4 clean trimmed CDSs** (vs. AA-translated aligners back-translated to codons): **CODEXA `0.8310 / 0.5091`** beats `AA-MAFFT-L-INS-i` (`0.7979 / 0.5063`, Wilcoxon SP-F1 `p = 8.48e-4`) and `AA-MUSCLE v5` (`0.7975 / 0.4866`, Wilcoxon SP-F1 `p = 1.05e-3`, TC `p = 8.73e-3`).
  - On **Tier 2 bacterial genomic windows** (`n = 5`, Table 11): **CODEXA `0.9874 / 0.9658`** (`DiscF1 = 0.9975`) outperforms `Prodigal + MAFFT-L-INS-i` (`0.7829 / 0.7619`, `DiscF1 = 0.8450`) and `Prodigal + MUSCLE v5` (`0.7824 / 0.7582`) on **5/5** loci on SP-F1.
  - **Overall paired one-sided Wilcoxon signed-rank significance** (all jointly completed families): `p_F1 <= 1.54e-7` and `p_TC <= 2.52e-7` against all four raw aligners.
  - Full methodology, timeout accounting, and 47-family tables are in [`benchmarks/results/BENCHMARK_REPORT.md`](benchmarks/results/BENCHMARK_REPORT.md) and [`benchmarks/results/benchmark_summary.json`](benchmarks/results/benchmark_summary.json).

---

## Architecture & Mathematical Formulation

CODEXA executes a unified two-stage Rust pipeline (`discovery` → `align`) backed by pure-Rust reversible continuous-time Markov chains (`models`):

### 1. Evolutionary, Structural & Signal Models (`src/models/`)
- **Reversible CTMC Eigensolver (`linalg.rs`)**: Pure-Rust Cyclic Jacobi real symmetric eigendecomposition computing exact transition probabilities
  $$P_{ij}(t) = \pi_i^{-1/2}\pi_j^{1/2}\sum_k U_{ik} U_{jk} \exp(t\lambda_k)$$
  and log-odds substitution matrices across arbitrary evolutionary distances.
- **Dual-Alphabet Evolutionary Model (`vtml_lg.rs`, `codon_ctmc.rs`)**: Combines the exact Le & Gascuel (2008) 20×20 LG amino-acid matrix with an empirical-mechanistic 61×61 (or `n_sense × n_sense`) codon CTMC ($\kappa = 2.2$, $\omega = 0.18$, multi-nucleotide rates $\epsilon_2 = 0.035$, $\epsilon_3 = 0.004$). Precomputes a 36-point log-spaced cache ($t \in [0.02, 5.0]$) of AA log-odds and a bounded orthogonal conditional synonymous-ancestry delta:
  $$\Delta S_{\text{syn}}(u, v \mid t) = \operatorname{clip}\!\left(\ln\frac{P_{\text{codon}}(v \mid u, t) / \pi_v}{P_{\text{AA,ind}}(b \mid a, t) / \pi_b},\; -2.0,\; 2.0\right)$$
  attenuated smoothly for GC3 divergence bias ($\exp(-4\,\Delta\text{GC3}^2)$) and saturation ($\exp(-0.38\max(0, t - 0.9))$). Pairwise distances $(\hat\tau_{\text{AA}}, \hat t_{\text{codon}})$ are estimated via 1D golden-section ML search.
- **4-Channel Structural Context (`structure.rs`)**: Triangular-smoothed Chou-Fasman/Pace-Scholtz helix, sheet, and coil/turn propensities, normalized Kyte-Doolittle burial hydropathy, and loop flexibility yield structural similarity $S_{\text{struct}}(i,j)$ and per-boundary gap-open permissiveness $\phi[b] \in [0.60, 1.55]$ (suppressing indels inside buried helices/strands).
- **Gene-Structure Signals (`signals.rs`)**: Self-calibrating 4,096-entry in-frame dicodon `CodingPotential` (Dirichlet-smoothed blend of universal RNY prior and cohort homologous vs. background counts), 5′ donor (`GT`/`GC`) and 3′ acceptor (`AG` + polypyrimidine tract) PWMs, Kozak initiation PWM, and prokaryotic Shine-Dalgarno RBS scoring.

### 2. Two-Pass Comparative Gene Discovery (`src/discovery/`)
- **Strand Synchronization & Homology Potential Field (`sketch.rs`)**: Exact 5-AA and Murphy-10 spaced 7-AA repeat-filtered seeds (intra-genome count $\le 2$; 4-AA fallback for `< 1,200 bp`) feed signed max-cut strand synchronization (protected by a clean-ORF cohort guard and intrinsic ORF strand-bias check). Trimmed X-drop HSPs (`x_drop = 8.0`, `min_seg_len = 6`, `raw_sum >= 13.5`) apply composition-neutral identical-codon scoring (`2.00`) and block-level `dS/dN` wobble contrast before $O(B^2)$ collinear chaining. Sibling contributions use continuous phylogenetic-informativeness weighting `pair_w = clamp(0.20 + 6.0 * nt_diff_rate, 0.20, 1.50)` and concave cohort-consensus normalization (`mean_hit * cov^0.75`).
- **Pass 1 — Split-Codon & Frameshift Semi-Markov Viterbi (`spliced_viterbi.rs`)**: Clean-CDS cohorts fast-path directly (with a disguised internal intron guard); NCBI Table 11 disables splicing automatically. Linear-time Viterbi models 21 exact split-codon intron carry states (1 phase-0 + 4 phase-1 + 16 phase-2) with split-stop-codon prohibition, strict `min_intron_len` circular delay ring buffer, motif floors (`GT >= -1.2`, `GC >= 2.5`, `AG >= 0.5`), contig-edge-only partial 5′/3′ exits, and two-sided frameshift rescue (`+1`, `+2`, `-1`) gated on upstream in-frame homology, 2-codon target-frame homology, and prohibition of stop-to-start operon fusion. Comparative global sense vs. flipped-antisense Viterbi likelihood selects cohort orientation.
- **Pass 2 — Leave-One-Out Cohort-Profile-to-Genome Refinement (`profile_refine.rs`)**: Builds a Dirichlet-smoothed LG leave-one-out `CohortProfile` from Pass-1 genes and runs collinear spliced profile-to-genome Viterbi DP (with matching 21-state split-codon carry tracks, motif floors, two-sided frameshift gates, and parsimony guards) to snap exact exon boundaries, starts/stops, and recover missed exons.

### 3. Dual-Alphabet Structural Consistency Alignment (`src/align/`)
- **5-State Double-Affine Pair-HMM (`pair_hmm.rs`)**: Exact `f64` log-space Forward-Backward (`M, Ix_s, Iy_s, Ix_l, Iy_l`) with structure-modulated gap-open probabilities, explicit unaligned residue marginals $U_{XY}(i)$, and exact partition symmetry (`|Z_F - Z_B| < 1e-6`).
- **Guide Tree & Clade Weighting (`tree.rs`)**: BIONJ variance-weighted neighbor joining on `0.75 * d_aa + 0.25 * d_codon`, paired with Gerstein-Sonnhammer-Chothia (GSC) clade-balanced weights.
- **2-Round DW-PCT Sparse Consistency (`consistency.rs`)**: Clade- and evolutionary-path-reliability-weighted probabilistic consistency:
  $$P'(X_i \sim Y_j) = \frac{w_{\text{self}} P(X_i \sim Y_j) + \sum_{Z} c(X,Z,Y) \sum_k P(X_i \sim Z_k) P(Z_k \sim Y_j)}{w_{\text{self}} + \sum_Z c(X,Z,Y)}, \quad c(X,Z,Y) = w_Z e^{-\alpha \max(0, d_{XZ}+d_{ZY}-d_{XY})}$$
- **Over-Alignment-Resistant Balanced-MEA (`mea_profile.rs`)**: Progressive profile-profile DP maximizing $2P_{\text{cons}}(i_X \sim j_Y) - \tau \cdot \frac{1}{2}(U_{XY}(i_X)+U_{YX}(j_Y))$ with structure-modulated gap smoothness.
- **Iterative Refinement & Exact Codon Projection (`refine.rs`, `mod.rs`)**: Up to 64 rounds of guide-tree edge and randomized bipartition realignment maximizing global expected accuracy, followed by exact `CodonSpan` projection into synchronized protein AA and guaranteed-in-frame codon MSAs.

### 4. Supported Genetic Codes (`src/genetic_code.rs`)
Supports full IUPAC degenerate codon translation across NCBI Tables `1` (Standard), `2` (Vertebrate Mitochondrial), `4` (Mold/Protozoan Mitochondrial), `5` (Invertebrate Mitochondrial), `6` (Ciliate/Dasycladacean), `9` (Echinoderm/Flatworm Mitochondrial), `11` (Bacterial/Archaeal/Plant Plastid), and `12` (Alternative Yeast).

---

## Build & Test

Requires a standard Rust toolchain (`edition = "2021"`). Dependencies (`clap`, `rayon`, `serde`, `serde_json`) are pure Rust with zero C/system library dependencies.

```bash
# Build release binary (target/release/codexa)
cargo build --release

# Run release integration test suite (6/6 tests)
cargo test --release
```

---

## CLI Reference

### `codexa align`
Discovers protein-coding regions in raw genomic sequences, spliced loci, UTR-flanked transcripts, frameshifted contigs, or clean CDSs, and emits frame-exact codon/AA alignments plus GFF3 annotations and JSON diagnostics.

```bash
./target/release/codexa align \
  -i input.fasta \
  --out-codon aligned_codons.fasta \
  --out-aa aligned_proteins.fasta \
  --out-gff annotations.gff3 \
  --out-report diagnostics.json \
  --mode auto \
  -t 1
```

Key flags:
- `--mode <auto|genomic|transcript|clean-cds>` (default `auto`)
- `-t, --table <ID>` NCBI genetic code table (default `1`; Table `11` disables splicing automatically)
- `--format <fasta|clustal|phylip|stockholm>` output MSA format (`stockholm` includes `#=GC PP_cons` posterior confidence track)
- `--min-intron <BP>` minimum intron length (default `30`)
- `--no-splicing`, `--no-frameshifts`, `--no-revcomp` disable specific discovery transitions
- `-j, --threads <N>` worker threads (`0` = all available)
- Alignment hyperparameters: `--beta` (`0.92`), `--delta-short` (`0.022`), `--eps-short` (`0.56`), `--delta-long` (`0.0045`), `--eps-long` (`0.89`), `--codon-weight` (`0.34`), `--struct-weight` (`0.42`), `--mea-tau` (`0.24`), `--consistency-rounds` (`2`), `--path-alpha` (`0.90`), `--max-refine` (`64`)
- `-q, --quiet` suppress stderr progress line

### `codexa discover`
Runs gene discovery and emits GFF3 annotations (and optional extracted AA/CDS FASTA) without running MSA:

```bash
./target/release/codexa discover -i locus.fasta --out-gff locus.gff3 --out-aa proteins.faa --out-cds cds.fna -t 1
```

### `codexa score`
Evaluates any predicted alignment against a reference MSA (SP-F1, TC, frame preservation) in JSON:

```bash
./target/release/codexa score --reference truth.fasta --pred predicted.fasta [--nucleotide]
```

---

## Output Schemas

### GFF3 (`--out-gff`)
Emits `##gff-version 3` with exact 1-based inclusive coordinates mapped back onto the **original input sequence and strand** (`+` or `-`):
- `gene`: `ID`, `Name`, `partial_5p`, `partial_3p`, `pass` (`0`=clean fast-path, `1`=Pass 1, `2`=Pass 2 refined)
- `mRNA`: `ID`, `Parent`, `codons`, `exons`, `introns`, `frameshifts`
- `exon` / `CDS`: emitted in 5′→3′ transcription order with exact GFF3 `phase` (`0`, `1`, `2`)
- `intron`: `phase`, `donor` (`GT`/`GC`), `acceptor` (`AG`)
- `frameshift`: exact skipped span width (`1` or `2` bp for positive shifts; `1` bp anchor for `-1` deletion) with `shift` and `codon_index` attributes

### JSON Diagnostic Report (`--out-report`)
Contains `num_sequences`, `mode_detected`, `aligned_codons`, `aligned_nucleotides`, `mean_column_confidence`, `column_confidence` (per-column `[0, 1]`), `runtime_ms`, `discovery_ms`, `alignment_ms`, `global_expected_accuracy`, and per-gene `genes[]` summaries (`seq_id`, `strand`, `orig_len`, `codons`, `coding_nt`, `exons`, `introns`, `frameshifts`, `partial_5p`, `partial_3p`, `pass_used`, `gc3`).

---

## Reproducing Benchmarks

```bash
# Run full 47-family 4-tier benchmark (resumable via benchmarks/results/family_cache.json)
python3 -u benchmarks/run_benchmarks.py

# Force a clean rerun without cached families
python3 -u benchmarks/run_benchmarks.py --fresh
```
