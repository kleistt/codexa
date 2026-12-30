# CODEXA v0.3.1 Unmasked 5-Tier & Held-Out Benchmark Report (`codexa score` v2.1)

Comprehensive, tamper-proof, unmasked end-to-end evaluation of **CODEXA v0.3.1** (frozen release binary, `DEFAULT_GAMMA_STRUCT = 0.0` calibrated strictly on `benchmarks/dev_cal/`, zero test-set or held-out tuning) against frozen **CODEXA v0.2.0** (commit `52f287c`), frozen **CODEXA v0.1.0** (Session 1 baseline), and properly parameterized community baselines across **61 protein-coding gene families** (**51 independent orthogroups** under strict worst-status deduplication; **50 pairwise-scored** after excluding degenerate `N = 1` pairwise metrics) spanning 5 tiers, **a fresh never-seen-during-design held-out adversarial genomic benchmark (`n = 8`, seed `20261231`, biologically degenerate splice/RBS motifs, evaluated strictly zero-tuning)**, **out-of-sample `dev_cal` calibration**, **full 8-arm component ablations on ALL 10 Tier 1 loci and ALL 16 Tier 4 families**, and a **Precision–Recall–TC $\tau$-Pareto diagnostic sweep**. Note: the tool key `codexa_v0_3_0` in `benchmark_v3_summary.json` records the frozen `v0.3.1` release binary (`codexa_version: "0.3.1"`).

## Executive Summary

1. **Main 5-Tier Deduplicated Independent Orthogroups (`51/51 ok`, `50` Pairwise-Scored, Strict Worst-Status)**:
   - `codexa_v0_3_0` (`v0.3.1`) reaches **`0.8700` `e2e-Hom-F1`** (`51/51 ok`, `0` timeouts, `0` errors, `0` tamper errors) — advancing **`+0.0626`** mean over `codexa_v0_2_0` (`0.8075`, 95% BCa CI `[+0.024, +0.137]`, raw two-sided Wilcoxon `p = 0.0528`, `p_Holm (joint) = 0.2764`, `p_Holm (imp) = 0.2113`) and **`+0.0497`** joint (`+0.0522` mean) over `codexa_v0_1_0` (`0.8178`, `1` timeout, 95% BCa CI `[+0.021, +0.123]`, raw `p = 0.0461`, `p_Holm (joint) = 0.2764`, `p_Holm (imp) = 0.1436`).
   - **Honest distributional decomposition**: Neither overall cross-tier delta vs `v0.2.0`/`v0.1.0` reaches Holm–Bonferroni significance across all 50 pairwise-scored orthogroups; median paired deltas are modest (`+0.0004` vs `v0.2.0`, `w/l/t = 26/18/6`; `+0.0050` vs `v0.1.0`), with the 5 targeted Tier 5 stress recoveries (`stress_50kb_microexon`, `stress_u12_atac`, `stress_extreme_gc3`, `stress_tandem_paralog`, `stress_viral_positive_sel`) accounting for **`84.7%`** of the net `v0.3.1 − v0.2.0` sum (`76.8%` of gross positive delta; Tiers 1–4 deduplicated `n = 37` mean `+0.0141`, median `0.0000`).
   - Every secondary accuracy axis advances simultaneously over both prior versions: `e2e-NT-F1` (`0.8956` vs `0.8354` v0.2 / `0.8538` v0.1), `e2e-Cod-F1` (`0.8949` vs `0.8324` / `0.8520`), non-singleton `e2e-TC-ge2-F1` (`0.7219` vs `0.6593` / `0.6677`), `e2e-TC-Full-F1` (`0.7045` vs `0.6391` / `0.6488`), `Disc-F1` (`0.9559` vs `0.8978` / `0.9186`), `Exon-Tol-F1` (`0.7949` vs `0.6323` / `0.7050`), spliced-only **`Splice-F1` (`0.7645` across `19` spliced orthogroups vs `0.6177` v0.2 / `0.6271` v0.1)**, exact 4-class **`FS-F1(d2)` (`0.7513` vs `0.6315` v0.2 / `0.3485` v0.1)**, and total false-positive frameshifts slashed by **86%** (`42` in v0.2 / `34` in v0.1 → **`6`** in v0.3.1).
   - `codexa_v0_3_0` outperforms every fair non-oracle community baseline on **both** `p_Holm (joint)` and `p_Holm (imp)`: `prodigal_rbh_mafft` (`36/36 ok`, `0` tamper errors; `+0.1089`, `p_Holm = 1.10e-05`), `getorf_rbh_mafft` (`+0.2231`, `p_Holm < 1e-6`), `mafft_linsi_adj` (`+0.3969`, `p_Holm < 1e-6`), `mafft_auto_adj` (`+0.4046`, `p_Holm < 1e-6`), `fsa` (`+0.4610`, `p_Holm (joint) = 1.00e-05`, `p_Holm (imp) < 1e-6`), and `muscle5_raw` (`+0.4877`, `p_Holm < 1e-6`).
   - Across all **61 families**, `codexa_v0_3_0` achieves **`0.8882` `e2e-Hom-F1`** (`0.8900` with `--objective precision`) vs `0.8372` (`v0.2.0`) and `0.8432` (`v0.1.0`, `1 TO`), and on **Original Tiers 1–4 (`n = 47`)** achieves **`0.8723`** (`59.6 MB` Peak RSS) vs `0.8625` (`v0.2.0`, `82.9 MB`) and `0.8568` (`v0.1.0`, `225.0 MB`), edging past oracle-CDS `aa_mafft_linsi` (`+0.0069` joint) and `aa_muscle5` (`+0.0049` joint) over the 37 shared loci due to Tier 4 alignment gains.
2. **Fresh Never-Seen-During-Design Held-Out Adversarial Genomic Benchmark (`n = 8`, Zero Tuning)**:
   - Evaluated on 8 brand-new adversarial genomic families with **biologically degenerate U2/U12/ciliate splice motifs and weak/variable Shine-Dalgarno RBS** (independent seed `20261231`, frozen `v0.3.1` binary, zero post-hoc tuning): `codexa_v0_3_0` completes **`7/8`** (`1 TO` on `ho_long_intron_35kb` at `40s`) with **`0.7306`** mean `e2e-Hom-F1` on the 7 completed loci (`+0.1311` joint vs `v0.2.0` `0.6349`, `-0.0226` joint vs `v0.1.0` `0.7813`, `+0.1157` vs `prodigal_rbh_mafft`, `+0.1095` vs `getorf_rbh_mafft`, `+0.3333` vs `mafft_linsi_adj`, `+0.6127` vs `muscle5_raw`, `+0.6388` vs `fsa`), **`0.6571`** spliced-only `Splice-F1` (vs `0.4325` in `v0.1.0` and `0.0000` for all non-CODEXA tools), **`0.4000`** `FS-F1(d2)` (double `v0.1.0`'s `0.2000`), **`0` intron-free FP introns (`0/4`)** (vs `5` in `v0.1.0`), and **`1` FP-FS** (vs `4` in `v0.2.0`, `9` in `v0.1.0`).
   - **Genuine held-out wins & candid v0.4 frontiers**: `v0.3.1` achieves `1.0000` on unseen `ho_viral_pos_sel_220` ($\omega=1.6$, vs `0.0000` in both v0.2 and v0.1), `0.8986` (`Splice-F1 = 0.9714`, `0` FP introns, `0` FP-FS) on `ho_ciliate_degenerate_t6` (beating both `v0.2.0` `0.8389` and `v0.1.0` `0.8511`), `1.0000` exact `Splice-F1` (`0` FP introns) on `ho_u12_degenerate` (despite degenerate U12 donors/variable BPS, though internal-ATG Exon-1 truncation gives `0.8009` Hom-F1), and `0.8033` (`FS-F1 = 0.8000`, `0` FP-FS) on `ho_multi_fs_div_utr`. At the same time, the held-out suite candidly exposes three v0.4 targets where `v0.1.0` outscored `v0.3.1`: `ho_bact_operon_weak_sd_fs` (`0.0000`, where 100%-identical flanking genes outranked the 69%-ID target gene as Cluster 0), `ho_gc3_high_spliced` (`0.6177`, Exon-2 skip under position-homogeneous `f_obs`), and `ho_long_intron_35kb` (`TIMEOUT` at `40s`).
3. **Tier 5 Adversarial Stress Recovery (`+0.2004` over v0.2.0; `+0.1522` joint over v0.1.0)**:
   - Tier 5 mean `e2e-Hom-F1` (`n = 13` pairwise-scored) jumps from `0.7455` (`v0.2.0`) and `0.7897` (`v0.1.0`, `1 TO`) to **`0.9460`** (`p_Holm (imp) = 0.0312` vs v0.1.0), with spliced-only `Splice-F1` rising from `0.3730` (`v0.2.0`) / `0.4202` (`v0.1.0`) to **`0.6339`** (`9` spliced loci) and **`0` intron-free FP introns (`0/5`)**.
   - Every catastrophic `v0.2.0` Tier 5 failure is resolved: `stress_50kb_microexon` (`0.5792` → **`0.9870`**, `34.5s` / `148.9 MB`, beating `v0.1.0` `0.9643`), `stress_u12_atac` (`0.7358` → **`0.9928`**, **`100%` exact U12 + U2 splice junctions**, tying oracle `aa_mafft_linsi`), `stress_extreme_gc3` (`0.0000` → **`0.7300`**, beating `v0.1.0` `0.4157`), `stress_bacterial_operon` (`0.9717` → **`1.0000`**), `stress_tandem_paralog` (`0.7358` → **`1.0000`**, **`100%` exact splices**), and `stress_viral_positive_sel` (`0.0000` in both v0.1 and v0.2 → **`0.9933`**, tying oracle `aa_mafft_linsi` and beating `prodigal`/`getorf` `0.9057`).
   - Large-$N$ scaling remains sub-quadratic and lean: `scale_n100_cds` finishes in **`7.30s` / `42.8 MB` RSS** (`0.9959` Hom-F1, **1.8× faster than `v0.2.0`'s `12.8s`**) and `scale_n200_cds` finishes in **`15.61s` / `46.8 MB` RSS** (`0.9955` Hom-F1, **2.4× faster and 4.1× lower RSS than oracle `aa_muscle5`'s `36.9s` / `190.0 MB`**, while `codexa_v0_1_0`, `muscle5_raw`, `fsa`, and `prank_codon` all time out).
4. **Tier 1–3 Discovery & Frameshift Advances (with Complete 10/10 Tier 1 Pass-2 Ablation)**:
   - **Tier 1 (`n = 10` real RefSeq spliced loci)**: `codexa_v0_3_0` holds `0.9551` `e2e-Hom-F1` (**`10/10` wins over `v0.1.0` `0.9070`, `+0.0480`, `p_Holm = 0.0254`**), raises exact `Splice-F1` from `0.8379` (`v0.2.0`) → **`0.8820`** (`+0.0441`), raises `Exon-Tol-F1` from `0.8658` → **`0.8945`** (`+0.0287`), eliminates all false frameshifts (`9` in v0.2 / `10` in v0.1 → **`0`**), and fixes `INS` completely (`0.8521`, `Splice-F1 = 0.0000` → **`0.9153`, `Disc-F1 = 1.0000`, `Splice-F1 = 1.0000`**). On the complete **all-10 Tier 1 ablation**, Pass-2 (`A0_full`) beats `A7_pass1_only` on **`10/10` loci** (`0.9551` vs `0.8449`, **`+0.1102` Hom-F1**, 95% BCa CI `[+0.076, +0.143]`, `p_Holm = 0.0137`, `Splice-F1` `+0.3103`, `fpFS` `36 → 0`).
   - **Tier 2 (`n = 11`)**: Recovers `bact_atpD` (`0.8619`, `5` FP-FS → **`0.9813`, `Disc-F1 = 1.0000`, `Exon-Tol-F1 = 1.0000`, `0` FP-FS**), lifting Tier 2a bacterial `Exon-Tol-F1` from `0.4500` → **`0.7700`** and Tier 2 `e2e-Hom-F1` to **`0.9857`** (`Disc-F1 = 0.9996`, `0` FP-FS).
   - **Tier 3 (`n = 10` frameshift/partial/viral loci)**: `e2e-Hom-F1` jumps **`+0.0401`** over v0.2 (`0.7185` → **`0.7586`**) and **`+0.0432`** over v0.1 (`0.7155`), exact 4-class `FS-F1(d2)` rises to **`0.7264`** (`+0.1317` over v0.2 `0.5947`; `+129%` relative over v0.1 `0.3167`), FP frameshifts drop `17 → 4`, and intron-free FP introns drop from `40` (`6/10` loci in v0.1) → `13` (`4/10` in v0.2) → **`9` (`4/10` in v0.3.1)** (reported explicitly as `IntronFree FP`, never as `Splice-F1`).
5. **Out-of-Sample Calibration & Small-N Runtime Trade-off**:
   - Pre-benchmark calibration on `benchmarks/dev_cal/` (`n = 6`) selected `DEFAULT_GAMMA_STRUCT = 0.0` (`0.7853` vs `0.7810` for `gamma = 0.45`), which generalized positively to both Tier 4 (`A3_with_struct_gap` `-0.0014` Hom-F1 / `-0.0034` NT-F1) and Tier 1 (`-0.0015` Hom-F1).
   - On small families (`N <= 10`, `n = 59`), `v0.3.1` has a **`4.05×`** median wall-time ratio vs `v0.1.0` (range `1.49×` on `twilight_4` to `24.94×` on `stress_50kb_microexon`; median `1.10×` vs `v0.2.0`).

## Methodology, Scoring Protocol (`codexa score` v2.1) & Statistical Rigor

This v0.3.1 evaluation resolves every scoring, harness, and reporting defect identified in the v0.2 and v0.3.0 independent adversarial audits:
- **Unmasked, Tamper-Proof Scoring (`codexa score` v2.1, schema `codexa-score-v2.1`)**: Every prediction is verified character-for-character against the raw unaligned FASTA and GFF3 coordinates (`Exit code 2` on mismatch) by the compiled Rust verifier (`codexa_score_v2_1_rust`). All predicted bases (including UTR/intron over-extensions) enter the precision denominator; frameshift pad symbols (`N`/`!`) map to `∅` and are never scored as matched bases.
- **Zero `0/0 → 1.0` Inflation (`Option<...>` Schema)**:
  - When `n_seqs < 2` (`scale_n1_single`), pairwise homology/NT/codon SP metrics and MSA column metrics return `None` (`—`) and are cleanly excluded from pairwise means and Wilcoxon tests (`n_primary_scored = 50` in `n = 51` dedup; `60` in `n = 61`; `13` in `n = 14` Tier 5), while `Disc-F1` (`0.4882`) remains fully scored.
  - When `ref_intron_count == 0` (Tiers 2, 3, 4, 5 intron-free Tier 5 loci, and 4 intron-free held-out loci), `splice_junction` returns `None` (`—`) so non-splicing tools never receive artificial `1.0000` splice credit. False-positive introns on intron-free loci are instead reported explicitly in the **`IntronFree FP`** column (`total_fp_introns (fp_loci/total_intron_free_loci)`).
  - When `ref_fs_count == 0`, `fs_pos_f1_d2` returns `None` (`—`), and false-positive frameshifts are tracked explicitly in **`FP-FS`** (`total_fp_fs`).
- **Consistent Total-Column Metrics**: Both **`e2e-TC-ge2-F1`** (non-singleton columns with `k >= 2` aligned residues, preventing singleton insertions from inflating TC) and **`e2e-TC-Full-F1`** (harmonic mean of full-column recall and precision across all non-empty columns) are reported consistently across all main, held-out, ablation, and $\tau$-sweep tables (the $\tau$-sweep additionally prints raw `e2e-TC-Full (rec)` recall in a separate column).
- **Exact 4-Class Frameshift Matching**: `FS-F1(d2)` uses **unweighted Kuhn DFS maximum-cardinality bipartite matching** requiring exact 4-class (`+1`, `+2`, `-1`, `-2`) agreement within `±2` codons.
- **Strict Worst-Status Independent-Family Deduplication (`n = 51`)**: Recycled orthogroups appearing across Tiers 1, 2, and 4 (`CYCS`, `HBA1`, `HBB`, `LYZ`, `MB`, `SOD1` — 16 rows collapsed into 6 orthogroup means) are merged under **strict worst-status propagation** (`tamper_error > error > timeout > ok`): if a tool times out or errors on *any* non-skipped member of an orthogroup cluster, the entire cluster inherits that failure status rather than silently dropping timeouts.
- **Transparent Dual Wilcoxon Reporting (`p_Holm (joint)` and `p_Holm (imp)`)**: Every table reports exact integer-DP two-sided Wilcoxon signed-rank tests with Holm–Bonferroni correction BOTH on jointly completed families (**`p_Holm (joint)`**, sample size `n_j`) AND with rank-imputed failures (`+2.0` sentinel for timeouts/errors, **`p_Holm (imp)`**, sample size `n_i`), alongside deterministic 95% BCa bootstrap CIs on the paired joint deltas (`Δ = ref − competitor`).
- **Fair Community Baselines & Harness Transparency**:
  - `codexa_v0_3_0` (frozen `v0.3.1` `--objective balanced`, `tau = 0.18`, `--struct-gamma 0.0`), `codexa_v0_3_recall` (`tau = 0.06`), `codexa_v0_3_precision` (`tau = 0.34`), `codexa_v0_2_0` (frozen commit `52f287c`), and `codexa_v0_1_0` (Session 1 binary; paths configurable via `--v01-bin`/`--v02-bin`/`--v03-bin`).
  - `prodigal_rbh_mafft` & `getorf_rbh_mafft`: Prodigal v2.6.3 / EMBOSS `getorf` v6.6.0 paired with **MMseqs2 v15-6f452 RBH ortholog selection** for `2 <= N <= 60` (`<= 1500` ORFs), falling back to deterministic 4-mer AA Jaccard RBH at `N = 100, 200` (`scale_n100_cds`, `scale_n200_cds`), followed by AA-back-translated MAFFT L-INS-i. `prodigal_rbh_mafft` handles GFF3 `phase`/mod-3 trimming and masks internal stops (`* → X`) prior to AA alignment, achieving **0 tamper errors across all 36 main + 4 held-out attempted loci**. `prodigal_rbh_mafft` is skipped (`skipped_mode`) on spliced eukaryotic loci and UTR-flanked eukaryotic mRNAs.
  - `mafft_auto_adj` & `mafft_linsi_adj`: MAFFT v7.505 (`--adjustdirection --thread 4`); `muscle5_raw`: MUSCLE v5.2 (`-threads 4`, note: MUSCLE v5 has no built-in strand-adjustment flag); `fsa`: FSA v1.15.9 (`--nucprot` only on `clean_cds && table == 1`, raw DNA mode elsewhere); `prank_codon`: PRANK v.170427 (`-codon` on `clean_cds` Tier 4 & scaling CDSs with 4× CPU-time parity); `aa_mafft_linsi` & `aa_muscle5`: **oracle** baselines given ground-truth CDSs on Tiers 1, 2, 5 and held-out (non-oracle peers on clean-CDS Tier 4). Note: `aa_mafft_linsi` with `--thread 4` exhibits minor standard multi-thread non-determinism between independent runs (`0.7723` main Tier 4 vs `0.7752` Tier 4 $\tau$-sweep).
  - **Harness & Realism Caveats**: Tier 5 synthetic loci (`benchmarks/build_tier5_stress.py`) use idealized textbook consensus motifs for U12 (`ATATCCTT` + `TTCCTTRAY@-14`), Ciliate (`GTAAG`–`TAG`), U2 PPTs, and bacterial Shine-Dalgarno (`AGGAGG@-8`); to test generalization beyond those idealized motifs, `benchmarks/build_heldout_stress.py` (`seed = 20261231`) introduces biologically degenerate U2/U12/ciliate splice motifs and weak/variable bacterial Shine-Dalgarno RBS. On Tier 3 legacy datasets, `infer_single_indel` assumes at most one indel per sequence when reconstructing frameshift truth coordinates, and the 4 real Tier 4 families (`real_HBB`, `real_SOD1`, `real_CYCS`, `real_LYZ`) use PRANK-derived reference MSAs (circular-truth advantage for `prank_codon`).
- **Hardware & Exact Per-Batch Timeout Protocol**: 4-vCPU Linux VM (`--threads 4`), executed strictly sequentially with process-group `SIGKILL` cleanup and `/usr/bin/time -v` RSS/CPU accounting. Exact caps used (with `[1T]` 4× CPU-parity cap):
  - Tier 1 (`HBB, HBA1, MB, CYCS, INS`): `15s [4T] / 60s [1T]`; (`SOD1, LYZ, TPI1`): `20s [4T] / 80s [1T]`; (`LDHA, ACTB`): `25s [4T] / 100s [1T]`.
  - Tiers 2, 3, 4 (all 37 families): `20s [4T] / 80s [1T]`.
  - Tier 5 `stress_50kb_microexon`: `50s [4T] / 200s [1T]`; other 11 Tier 5 stress/`N = 1, 2` families: `25s [4T] / 100s [1T]`; `scale_n100_cds`, `scale_n200_cds`: `40s [4T] / 160s [1T]`.
  - Held-Out Stress (`n = 8`): 7 standard loci `25s [4T] / 100s [1T]`; `ho_long_intron_35kb`: `40s [4T] / 160s [1T]`.

## Pre-Benchmark Out-of-Sample Calibration (`benchmarks/dev_cal/`, `n = 6`)

Before freezing `v0.3.1` or running any test tier (Tiers 1–5 or Held-Out), `--struct-gamma` (`0.0` vs `0.45`) and the `--mea-tau` grid were evaluated strictly on `benchmarks/dev_cal/` (`6` held-out clean-CDS families).

### `--struct-gamma` Calibration on `dev_cal` (`n = 6`)

| Tool | Status (ok/att/TO/err/skip) | e2e-Hom-F1 | e2e-NT-F1 | e2e-Cod-F1 | e2e-TC-ge2-F1 | e2e-TC-Full-F1 | Disc-F1 | Exon-Tol-F1 | Splice-F1 (spliced) | IntronFree FP | FS-F1(d2) | FP-FS | KM Med (ms) | Peak RSS (MB) | Δ vs gamma_0.00_bal [95% BCa CI] (n_j/n_i) | p_Holm (joint) | p_Holm (imp) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`gamma_0.00_bal`** | 6/6/0/0/0 | 0.7853 | 0.8088 | 0.8088 | 0.4817 | 0.4649 | 1.0000 | 1.0000 | — | 0 (0/6) | — | 0 | 1782 | 23.4 | *ref* | — | — |
| `gamma_0.00_prec` | 6/6/0/0/0 | 0.7945 | 0.8140 | 0.8140 | 0.4849 | 0.4743 | 1.0000 | 1.0000 | — | 0 (0/6) | — | 0 | 1831 | 25.7 | -0.0092 [-0.022,-0.002] (6/6) | `0.3125` | `0.3125` |
| `gamma_0.00_rec` | 6/6/0/0/0 | 0.7608 | 0.7951 | 0.7951 | 0.4809 | 0.4592 | 1.0000 | 1.0000 | — | 0 (0/6) | — | 0 | 1854 | 22.4 | +0.0245 [+0.004,+0.070] (6/6) | `0.1562` | `0.1562` |
| `gamma_0.45_bal` | 6/6/0/0/0 | 0.7810 | 0.8050 | 0.8050 | 0.4832 | 0.4640 | 1.0000 | 1.0000 | — | 0 (0/6) | — | 0 | 1848 | 23.1 | +0.0043 [-0.000,+0.016] (6/6) | `0.3125` | `0.3125` |
| `gamma_0.45_prec` | 6/6/0/0/0 | 0.7966 | 0.8155 | 0.8155 | 0.4833 | 0.4706 | 1.0000 | 1.0000 | — | 0 (0/6) | — | 0 | 1939 | 25.2 | -0.0113 [-0.028,-0.004] (6/6) | `0.1875` | `0.1875` |
| `gamma_0.45_rec` | 6/6/0/0/0 | 0.7627 | 0.7935 | 0.7935 | 0.4788 | 0.4594 | 1.0000 | 1.0000 | — | 0 (0/6) | — | 0 | 1812 | 23.6 | +0.0226 [+0.004,+0.072] (6/6) | `0.1562` | `0.1562` |

> **Calibration decision**: `--struct-gamma 0.0` outperformed `0.45` under the default balanced preset (`0.7853` vs `0.7810` `e2e-Hom-F1`, `0.8088` vs `0.8050` `e2e-NT-F1`, winning `4/6` families including `+0.0231` on `dev_twilight_a`). `DEFAULT_GAMMA_STRUCT = 0.0` was therefore frozen prior to all test-tier runs (`--struct-gamma 0.45` remains available opt-in).

### Out-of-Sample $\tau$ Sweep on `dev_cal` (`n = 6`)

| Config | Role | n_ok | e2e-NT-Recall | e2e-NT-Prec | e2e-NT-F1 | e2e-Hom-F1 | e2e-TC-ge2-F1 | e2e-TC-Full-F1 | e2e-TC-Full (rec) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `codexa_tau_0.00` | Diagnostic `--mea-tau` sweep point | 6/6 | 0.8312 | 0.7548 | 0.7906 | 0.7516 | 0.4804 | 0.4566 | 0.4087 |
| `codexa_tau_0.04` | Diagnostic `--mea-tau` sweep point | 6/6 | 0.8323 | 0.7626 | 0.7956 | 0.7622 | 0.4772 | 0.4583 | 0.4112 |
| **`codexa_tau_0.06`** | CLI `--objective recall` (τ=0.06) | 6/6 | 0.8300 | 0.7636 | 0.7951 | 0.7608 | 0.4809 | 0.4592 | 0.4126 |
| `codexa_tau_0.08` | Diagnostic `--mea-tau` sweep point | 6/6 | 0.8291 | 0.7643 | 0.7951 | 0.7644 | 0.4804 | 0.4618 | 0.4149 |
| `codexa_tau_0.12` | Diagnostic `--mea-tau` sweep point | 6/6 | 0.8317 | 0.7742 | 0.8017 | 0.7738 | 0.4802 | 0.4599 | 0.4156 |
| **`codexa_tau_0.18`** | CLI `--objective balanced` (default, τ=0.18) | 6/6 | 0.8315 | 0.7884 | 0.8088 | 0.7853 | 0.4817 | 0.4649 | 0.4216 |
| `codexa_tau_0.24` | Diagnostic `--mea-tau` sweep point | 6/6 | 0.8271 | 0.7968 | 0.8108 | 0.7896 | 0.4812 | 0.4651 | 0.4248 |
| **`codexa_tau_0.34`** | CLI `--objective precision` (τ=0.34, w_prof=0.18 here) | 6/6 | 0.8188 | 0.8120 | 0.8134 | 0.7935 | 0.4841 | 0.4735 | 0.4372 |
| `codexa_tau_0.50` | Diagnostic `--mea-tau` sweep point | 6/6 | 0.8134 | 0.8355 | 0.8202 | 0.8054 | 0.4894 | 0.4830 | 0.4530 |
| `codexa_tau_0.75` | Diagnostic `--mea-tau` sweep point | 6/6 | 0.7951 | 0.8586 | 0.8180 | 0.8086 | 0.4843 | 0.4932 | 0.4772 |
| `aa_mafft_linsi` | Community baseline | 6/6 | 0.8101 | 0.7259 | 0.7648 | 0.7267 | 0.4651 | 0.4272 | 0.3812 |
| `aa_muscle5` | Community baseline | 6/6 | 0.8186 | 0.7322 | 0.7722 | 0.7218 | 0.4453 | 0.4234 | 0.3781 |
| `fsa` | Community baseline | 6/6 | 0.7958 | 0.8687 | 0.8221 | 0.8093 | 0.4718 | 0.4932 | 0.4830 |

> On `dev_cal`, all three CLI presets (`recall = 0.06`, `balanced = 0.18`, `precision = 0.34`) strictly beat both `aa_mafft_linsi` (`0.7267` Hom-F1) and `aa_muscle5` (`0.7218` Hom-F1) in both Recall and Precision, while `tau = 0.50–0.75` tracks `fsa --nucprot` (`0.8093` Hom-F1, beating `fsa` on `e2e-TC-ge2-F1` `0.4894/0.4843` vs `0.4718`).

## Overall Aggregates

### Deduplicated Independent-Family Aggregate (`n = 51` unique orthogroups from 61 rows; `n = 50` pairwise-scored; strict worst-status)

> Primary cross-tier statistical benchmark: collapses the 6 orthogroups recycled across Tiers 1, 2, and 4 (`CYCS`, `HBA1`, `HBB`, `LYZ`, `MB`, `SOD1`) under **strict worst-status propagation** (`tamper_error > error > timeout > ok`), and excludes degenerate `N = 1` (`scale_n1_single`) from pairwise SP averages and Wilcoxon tests.

| Tool | Status (ok/att/TO/err/skip) | e2e-Hom-F1 | e2e-NT-F1 | e2e-Cod-F1 | e2e-TC-ge2-F1 | e2e-TC-Full-F1 | Disc-F1 | Exon-Tol-F1 | Splice-F1 (spliced) | IntronFree FP | FS-F1(d2) | FP-FS | KM Med (ms) | Peak RSS (MB) | Δ vs codexa_v0_3_0 [95% BCa CI] (n_j/n_i) | p_Holm (joint) | p_Holm (imp) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `codexa_v0_3_precision` | 51/51/0/0/0 | 0.8721 | 0.8966 | 0.8959 | 0.7194 | 0.7068 | 0.9559 | 0.7949 | 0.7645 (19) | 9 (4/32) | 0.7513 | 6 | 3061 | 153.0 | -0.0021 [-0.005,+0.000] (50/50) | `0.3625` | `0.3625` |
| **`codexa_v0_3_0`** | 51/51/0/0/0 | 0.8700 | 0.8956 | 0.8949 | 0.7219 | 0.7045 | 0.9559 | 0.7949 | 0.7645 (19) | 9 (4/32) | 0.7513 | 6 | 2984 | 148.9 | *ref* | — | — |
| `codexa_v0_3_recall` | 51/51/0/0/0 | 0.8656 | 0.8918 | 0.8911 | 0.7239 | 0.7031 | 0.9559 | 0.7949 | 0.7645 (19) | 9 (4/32) | 0.7513 | 6 | 3008 | 154.3 | +0.0044 [+0.002,+0.010] (50/50) | `0.0328` | `0.0281` |
| `codexa_v0_2_0` | 51/51/0/0/0 | 0.8075 | 0.8354 | 0.8324 | 0.6593 | 0.6391 | 0.8978 | 0.6323 | 0.6177 (19) | 15 (5/32) | 0.6315 | 42 | 2786 | 84.6 | +0.0626 [+0.024,+0.137] (50/50) | `0.2764` | `0.2113` |
| `codexa_v0_1_0` | 50/51/1/0/0 | 0.8178 | 0.8538 | 0.8520 | 0.6677 | 0.6488 | 0.9186 | 0.7050 | 0.6271 (19) | 43 (7/31) | 0.3485 | 34 | 885 | 391.5 | +0.0497 [+0.021,+0.123] (49/50) | `0.2764` | `0.1436` |
| `prodigal_rbh_mafft` | 36/36/0/0/15 | 0.7345 | 0.7707 | 0.7705 | 0.4136 | 0.4130 | 0.9401 | 0.7334 | — | 0 (0/36) | 0.0000 | 0 | 2605 | 864.0 | +0.1089 [+0.069,+0.169] (36/36) | `1.10e-05` | `1.10e-05` |
| `getorf_rbh_mafft` | 51/51/0/0/0 | 0.6470 | 0.7032 | 0.7010 | 0.4504 | 0.4233 | 0.8059 | 0.4176 | 0.0000 (19) | 0 (0/32) | 0.0000 | 0 | 2478 | 864.3 | +0.2231 [+0.169,+0.292] (50/50) | `<1e-6` | `<1e-6` |
| `mafft_linsi_adj` | 44/51/7/0/0 | 0.4550 | 0.5002 | 0.2359 | 0.3291 | 0.3075 | 0.5806 | 0.3241 | 0.0000 (12) | 0 (0/32) | 0.0000 | 0 | 1717 | 1468.5 | +0.3969 [+0.299,+0.499] (43/50) | `<1e-6` | `<1e-6` |
| `mafft_auto_adj` | 45/51/5/1/0 | 0.4532 | 0.5027 | 0.2436 | 0.3337 | 0.3099 | 0.5830 | 0.3317 | 0.0000 (13) | 0 (0/32) | 0.0000 | 0 | 1848 | 796.7 | +0.4046 [+0.308,+0.507] (45/50) | `<1e-6` | `<1e-6` |
| `muscle5_raw` | 36/50/13/1/1 | 0.3439 | 0.3659 | 0.1399 | 0.1136 | 0.1139 | 0.5953 | 0.3877 | 0.0000 (6) | 0 (0/30) | 0.0000 | 0 | 4364 | 8722.6 | +0.4877 [+0.376,+0.595] (36/50) | `<1e-6` | `<1e-6` |
| `fsa` | 37/50/13/0/1 | 0.3745 | 0.4689 | 0.3159 | 0.1287 | 0.1622 | 0.5923 | 0.3863 | 0.0000 (7) | 0 (0/30) | 0.0000 | 0 | 18002 | 4072.6 | +0.4610 [+0.340,+0.581] (37/50) | `1.00e-05` | `<1e-6` |
| `prank_codon` | 5/18/13/0/33 | 0.9729 | 0.9818 | 0.9818 | 0.9241 | 0.9202 | 1.0000 | 1.0000 | — | 0 (0/5) | — | 0 | >TO | 47.2 | -0.0169 [-0.031,-0.006] (5/18) | `0.2764` | `0.0052` |
| `aa_mafft_linsi` *(oracle)* | 39/39/0/0/12 | 0.8992 | 0.9099 | 0.9099 | 0.7805 | 0.7689 | 1.0000 | 1.0000 | 1.0000 (17) | 0 (0/22) | — | 0 | 355 | 47.2 | -0.0039 [-0.030,+0.014] (39/39) | `1.0000` | `1.0000` |
| `aa_muscle5` *(oracle)* | 39/39/0/0/12 | 0.9017 | 0.9121 | 0.9121 | 0.7706 | 0.7659 | 1.0000 | 1.0000 | 1.0000 (17) | 0 (0/22) | — | 0 | 124 | 190.0 | -0.0064 [-0.032,+0.011] (39/39) | `1.0000` | `1.0000` |

### Original 47-Family Benchmark Aggregate (Tiers 1–4, Head-to-Head vs Session 1 Scope)

| Tool | Status (ok/att/TO/err/skip) | e2e-Hom-F1 | e2e-NT-F1 | e2e-Cod-F1 | e2e-TC-ge2-F1 | e2e-TC-Full-F1 | Disc-F1 | Exon-Tol-F1 | Splice-F1 (spliced) | IntronFree FP | FS-F1(d2) | FP-FS | KM Med (ms) | Peak RSS (MB) | Δ vs codexa_v0_3_0 [95% BCa CI] (n_j/n_i) | p_Holm (joint) | p_Holm (imp) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `codexa_v0_3_precision` | 47/47/0/0/0 | 0.8745 | 0.9006 | 0.9001 | 0.7214 | 0.7084 | 0.9713 | 0.8228 | 0.8820 (10) | 9 (4/37) | 0.7264 | 4 | 2601 | 69.8 | -0.0023 [-0.005,+0.000] (47/47) | `0.4427` | `0.3689` |
| **`codexa_v0_3_0`** | 47/47/0/0/0 | 0.8723 | 0.8996 | 0.8991 | 0.7241 | 0.7058 | 0.9713 | 0.8228 | 0.8820 (10) | 9 (4/37) | 0.7264 | 4 | 2567 | 59.6 | *ref* | — | — |
| `codexa_v0_3_recall` | 47/47/0/0/0 | 0.8675 | 0.8955 | 0.8950 | 0.7263 | 0.7044 | 0.9713 | 0.8228 | 0.8820 (10) | 9 (4/37) | 0.7264 | 4 | 2764 | 56.3 | +0.0047 [+0.002,+0.010] (47/47) | `0.0265` | `0.0227` |
| `codexa_v0_2_0` | 47/47/0/0/0 | 0.8625 | 0.8903 | 0.8897 | 0.7155 | 0.6975 | 0.9615 | 0.7432 | 0.8379 (10) | 13 (4/37) | 0.5947 | 31 | 2243 | 82.9 | +0.0097 [-0.002,+0.028] (47/47) | `1.0000` | `1.0000` |
| `codexa_v0_1_0` | 47/47/0/0/0 | 0.8568 | 0.8912 | 0.8905 | 0.7086 | 0.6887 | 0.9589 | 0.7808 | 0.8133 (10) | 40 (6/37) | 0.3167 | 24 | 672 | 225.0 | +0.0154 [+0.001,+0.037] (47/47) | `1.0000` | `1.0000` |
| `prodigal_rbh_mafft` | 31/31/0/0/16 | 0.7130 | 0.7475 | 0.7473 | 0.4158 | 0.4199 | 0.9398 | 0.7470 | — | 0 (0/31) | 0.0000 | 0 | 2650 | 864.0 | +0.1085 [+0.066,+0.175] (31/31) | `1.30e-05` | `1.30e-05` |
| `getorf_rbh_mafft` | 47/47/0/0/0 | 0.6755 | 0.7306 | 0.7298 | 0.4814 | 0.4570 | 0.8389 | 0.5170 | 0.0000 (10) | 0 (0/37) | 0.0000 | 0 | 2426 | 864.1 | +0.1968 [+0.133,+0.275] (47/47) | `<1e-6` | `<1e-6` |
| `mafft_linsi_adj` | 42/47/5/0/0 | 0.4971 | 0.5428 | 0.2963 | 0.3720 | 0.3468 | 0.6332 | 0.3792 | 0.0000 (5) | 0 (0/37) | 0.0000 | 0 | 1225 | 1468.5 | +0.3642 [+0.263,+0.474] (42/47) | `<1e-6` | `<1e-6` |
| `mafft_auto_adj` | 44/47/3/0/0 | 0.4752 | 0.5206 | 0.2614 | 0.3549 | 0.3297 | 0.6068 | 0.3619 | 0.0000 (7) | 0 (0/37) | 0.0000 | 0 | 1386 | 476.8 | +0.3903 [+0.290,+0.504] (44/47) | `<1e-6` | `<1e-6` |
| `muscle5_raw` | 39/47/8/0/0 | 0.4302 | 0.4551 | 0.2243 | 0.1965 | 0.1965 | 0.6631 | 0.4519 | 0.0000 (3) | 0 (0/36) | 0.0000 | 0 | 2613 | 7594.2 | +0.4209 [+0.319,+0.523] (39/47) | `<1e-6` | `<1e-6` |
| `fsa` | 41/47/6/0/0 | 0.4372 | 0.5388 | 0.3684 | 0.1966 | 0.2266 | 0.6378 | 0.4299 | 0.0000 (4) | 0 (0/37) | 0.0000 | 0 | 11220 | 2407.1 | +0.4192 [+0.302,+0.536] (41/47) | `1.20e-05` | `<1e-6` |
| `prank_codon` | 5/16/11/0/31 | 0.9729 | 0.9818 | 0.9818 | 0.9241 | 0.9202 | 1.0000 | 1.0000 | — | 0 (0/5) | — | 0 | >TO | 24.1 | +0.0001 [-0.007,+0.010] (5/16) | `1.0000` | `0.0043` |
| `aa_mafft_linsi` *(oracle)* | 37/37/0/0/10 | 0.8961 | 0.9071 | 0.9071 | 0.7736 | 0.7623 | 1.0000 | 1.0000 | 1.0000 (10) | 0 (0/27) | — | 0 | 355 | 38.9 | +0.0069 [-0.011,+0.023] (37/37) | `1.0000` | `1.0000` |
| `aa_muscle5` *(oracle)* | 37/37/0/0/10 | 0.8980 | 0.9086 | 0.9086 | 0.7652 | 0.7614 | 1.0000 | 1.0000 | 1.0000 (10) | 0 (0/27) | — | 0 | 112 | 92.7 | +0.0049 [-0.012,+0.019] (37/37) | `1.0000` | `1.0000` |

### Full 61-Family Aggregate (All Tiers 1–5; `n = 60` pairwise-scored)

| Tool | Status (ok/att/TO/err/skip) | e2e-Hom-F1 | e2e-NT-F1 | e2e-Cod-F1 | e2e-TC-ge2-F1 | e2e-TC-Full-F1 | Disc-F1 | Exon-Tol-F1 | Splice-F1 (spliced) | IntronFree FP | FS-F1(d2) | FP-FS | KM Med (ms) | Peak RSS (MB) | Δ vs codexa_v0_3_0 [95% BCa CI] (n_j/n_i) | p_Holm (joint) | p_Holm (imp) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `codexa_v0_3_precision` | 61/61/0/0/0 | 0.8900 | 0.9119 | 0.9112 | 0.7628 | 0.7498 | 0.9611 | 0.8187 | 0.7645 (19) | 9 (4/42) | 0.7513 | 6 | 2896 | 153.0 | -0.0018 [-0.004,+0.000] (60/60) | `0.4044` | `0.3033` |
| **`codexa_v0_3_0`** | 61/61/0/0/0 | 0.8882 | 0.9111 | 0.9104 | 0.7648 | 0.7479 | 0.9611 | 0.8187 | 0.7645 (19) | 9 (4/42) | 0.7513 | 6 | 2702 | 148.9 | *ref* | — | — |
| `codexa_v0_3_recall` | 61/61/0/0/0 | 0.8845 | 0.9079 | 0.9072 | 0.7666 | 0.7468 | 0.9611 | 0.8187 | 0.7645 (19) | 9 (4/42) | 0.7513 | 6 | 2866 | 154.3 | +0.0037 [+0.002,+0.008] (60/60) | `0.0328` | `0.0281` |
| `codexa_v0_2_0` | 61/61/0/0/0 | 0.8372 | 0.8618 | 0.8593 | 0.7140 | 0.6946 | 0.9133 | 0.6853 | 0.6177 (19) | 15 (5/42) | 0.6315 | 42 | 2446 | 84.6 | +0.0511 [+0.019,+0.117] (60/60) | `0.3473` | `0.2779` |
| `codexa_v0_1_0` | 60/61/1/0/0 | 0.8432 | 0.8759 | 0.8742 | 0.7186 | 0.6995 | 0.9286 | 0.7363 | 0.6271 (19) | 43 (7/41) | 0.3485 | 34 | 746 | 391.5 | +0.0432 [+0.018,+0.102] (59/60) | `0.2285` | `0.1194` |
| `prodigal_rbh_mafft` | 36/36/0/0/25 | 0.7345 | 0.7707 | 0.7705 | 0.4136 | 0.4130 | 0.9401 | 0.7334 | — | 0 (0/36) | 0.0000 | 0 | 2605 | 864.0 | +0.1113 [+0.074,+0.170] (36/36) | `1.00e-06` | `1.00e-06` |
| `getorf_rbh_mafft` | 61/61/0/0/0 | 0.6668 | 0.7204 | 0.7183 | 0.5029 | 0.4753 | 0.8058 | 0.4530 | 0.0000 (19) | 0 (0/42) | 0.0000 | 0 | 2455 | 864.3 | +0.2215 [+0.163,+0.290] (60/60) | `<1e-6` | `<1e-6` |
| `mafft_linsi_adj` | 54/61/7/0/0 | 0.4941 | 0.5454 | 0.2858 | 0.3907 | 0.3669 | 0.6028 | 0.3319 | 0.0000 (12) | 0 (0/42) | 0.0000 | 0 | 1589 | 1468.5 | +0.3830 [+0.298,+0.475] (53/60) | `<1e-6` | `<1e-6` |
| `mafft_auto_adj` | 55/61/5/1/0 | 0.4761 | 0.5288 | 0.2751 | 0.3766 | 0.3517 | 0.5888 | 0.3259 | 0.0000 (13) | 0 (0/42) | 0.0000 | 0 | 1619 | 796.7 | +0.4038 [+0.314,+0.496] (55/60) | `<1e-6` | `<1e-6` |
| `muscle5_raw` | 45/60/14/1/1 | 0.3826 | 0.4073 | 0.1973 | 0.1703 | 0.1703 | 0.6054 | 0.3917 | 0.0000 (6) | 0 (0/39) | 0.0000 | 0 | 3344 | 8722.6 | +0.4795 [+0.375,+0.576] (45/60) | `<1e-6` | `<1e-6` |
| `fsa` | 47/60/13/0/1 | 0.3875 | 0.4957 | 0.3281 | 0.1715 | 0.1978 | 0.5858 | 0.3750 | 0.0000 (7) | 0 (0/40) | 0.0000 | 0 | 16826 | 4072.6 | +0.4787 [+0.364,+0.586] (47/60) | `<1e-6` | `<1e-6` |
| `prank_codon` | 5/18/13/0/43 | 0.9729 | 0.9818 | 0.9818 | 0.9241 | 0.9202 | 1.0000 | 1.0000 | — | 0 (0/5) | — | 0 | >TO | 47.2 | +0.0001 [-0.007,+0.010] (5/18) | `1.0000` | `0.0011` |
| `aa_mafft_linsi` *(oracle)* | 49/49/0/0/12 | 0.9190 | 0.9279 | 0.9279 | 0.8235 | 0.8141 | 1.0000 | 1.0000 | 1.0000 (17) | 0 (0/32) | — | 0 | 342 | 47.2 | -0.0066 [-0.030,+0.009] (49/49) | `1.0000` | `1.0000` |
| `aa_muscle5` *(oracle)* | 49/49/0/0/12 | 0.9209 | 0.9296 | 0.9296 | 0.8153 | 0.8115 | 1.0000 | 1.0000 | 1.0000 (17) | 0 (0/32) | — | 0 | 98 | 190.0 | -0.0085 [-0.032,+0.006] (49/49) | `1.0000` | `1.0000` |

## Fresh Held-Out Adversarial Genomic Benchmark (`n = 8`, Seed `20261231`, Zero Tuning)

To guard against overfitting to Tier 5's idealized textbook motifs, `benchmarks/build_heldout_stress.py` generated **8 never-seen-during-design genomic families** (all self-verified `1.0000` under `codexa score` v2.1) with **biologically degenerate U2 PPTs (~75% pyrimidine), degenerate U12 AT-AC donors (`ATATCCTC/A/G`) & variable branchpoint distances (`-11..-15`), degenerate 19–29 bp Table-6 ciliate splice sites, and weak/variable Shine-Dalgarno RBS**. The frozen `v0.3.1` binary was evaluated once with **zero code or parameter modifications** afterward.

### Held-Out Aggregate (`n = 8`)

| Tool | Status (ok/att/TO/err/skip) | e2e-Hom-F1 | e2e-NT-F1 | e2e-Cod-F1 | e2e-TC-ge2-F1 | e2e-TC-Full-F1 | Disc-F1 | Exon-Tol-F1 | Splice-F1 (spliced) | IntronFree FP | FS-F1(d2) | FP-FS | KM Med (ms) | Peak RSS (MB) | Δ vs codexa_v0_3_0 [95% BCa CI] (n_j/n_i) | p_Holm (joint) | p_Holm (imp) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `codexa_v0_3_precision` | 7/8/1/0/0 | 0.7306 | 0.7559 | 0.7550 | 0.7252 | 0.6819 | 0.7704 | 0.5160 | 0.6571 (3) | 0 (0/4) | 0.4000 | 1 | 3168 | 157.3 | -0.0000 [-0.000,+0.000] (7/7) | `1.0000` | `1.0000` |
| **`codexa_v0_3_0`** | 7/8/1/0/0 | 0.7306 | 0.7555 | 0.7546 | 0.7252 | 0.6819 | 0.7704 | 0.5160 | 0.6571 (3) | 0 (0/4) | 0.4000 | 1 | 3079 | 146.8 | *ref* | — | — |
| `codexa_v0_3_recall` | 7/8/1/0/0 | 0.7306 | 0.7555 | 0.7546 | 0.7252 | 0.6819 | 0.7704 | 0.5160 | 0.6571 (3) | 0 (0/4) | 0.4000 | 1 | 2932 | 155.0 | +0.0000 [+0.000,+0.000] (7/7) | `1.0000` | `1.0000` |
| `codexa_v0_2_0` | 8/8/0/0/0 | 0.6349 | 0.6632 | 0.6618 | 0.5772 | 0.5485 | 0.6953 | 0.4075 | 0.6599 (4) | 0 (0/4) | 0.4000 | 4 | 2312 | 162.4 | +0.1311 [-0.027,+0.577] (7/8) | `1.0000` | `1.0000` |
| `codexa_v0_1_0` | 8/8/0/0/0 | 0.7813 | 0.8173 | 0.8146 | 0.7103 | 0.6864 | 0.8396 | 0.5276 | 0.4325 (4) | 5 (2/4) | 0.2000 | 9 | 560 | 47.7 | -0.0226 [-0.435,+0.406] (7/8) | `1.0000` | `1.0000` |
| `prodigal_rbh_mafft` | 4/4/0/0/4 | 0.5836 | 0.6564 | 0.6560 | 0.4817 | 0.4536 | 0.7734 | 0.2917 | — | 0 (0/4) | 0.0000 | 0 | 2489 | 863.9 | +0.1157 [-0.564,+0.597] (4/4) | `1.0000` | `1.0000` |
| `getorf_rbh_mafft` | 8/8/0/0/0 | 0.6012 | 0.6590 | 0.6550 | 0.5348 | 0.5072 | 0.7293 | 0.2292 | 0.0000 (4) | 0 (0/4) | 0.0000 | 0 | 2427 | 864.3 | +0.1095 [-0.296,+0.371] (7/8) | `1.0000` | `1.0000` |
| `mafft_linsi_adj` | 7/8/1/0/0 | 0.3973 | 0.4398 | 0.3534 | 0.3281 | 0.3207 | 0.4668 | 0.1429 | 0.0000 (3) | 0 (0/4) | 0.0000 | 0 | 1261 | 1008.7 | +0.3333 [-0.104,+0.564] (7/7) | `1.0000` | `1.0000` |
| `mafft_auto_adj` | 7/8/1/0/0 | 0.3956 | 0.4432 | 0.2657 | 0.3266 | 0.3161 | 0.4668 | 0.1429 | 0.0000 (3) | 0 (0/4) | 0.0000 | 0 | 1709 | 196.6 | +0.3350 [-0.102,+0.566] (7/7) | `1.0000` | `1.0000` |
| `muscle5_raw` | 5/8/2/1/0 | 0.1265 | 0.1484 | 0.0434 | 0.0000 | 0.0006 | 0.3419 | 0.1000 | 0.0000 (1) | 0 (0/4) | 0.0000 | 0 | 4608 | 2645.7 | +0.6127 [+0.078,+0.810] (5/7) | `1.0000` | `0.4062` |
| `fsa` | 6/8/2/0/0 | 0.0801 | 0.2351 | 0.0383 | 0.0000 | 0.0003 | 0.3115 | 0.0833 | 0.0000 (2) | 0 (0/4) | 0.0000 | 0 | 23804 | 3050.0 | +0.6388 [+0.211,+0.816] (6/7) | `0.8125` | `0.4062` |
| `prank_codon` | 0/0/0/0/8 | — | — | — | — | — | — | — | — | — | — | 0 | >TO | — | — (0/0) | `1.0000` | `1.0000` |
| `aa_mafft_linsi` *(oracle)* | 6/6/0/0/2 | 0.9985 | 0.9991 | 0.9991 | 0.9962 | 0.9954 | 1.0000 | 1.0000 | 1.0000 (4) | 0 (0/2) | — | 0 | 350 | 20.0 | -0.1360 [-0.309,-0.040] (5/6) | `1.0000` | `1.0000` |
| `aa_muscle5` *(oracle)* | 6/6/0/0/2 | 0.9983 | 0.9989 | 0.9989 | 0.9969 | 0.9969 | 1.0000 | 1.0000 | 1.0000 (4) | 0 (0/2) | — | 0 | 94 | 20.0 | -0.1358 [-0.289,-0.038] (5/6) | `1.0000` | `1.0000` |

### Held-Out Per-Family Breakdown (`n = 8`)

| Family | N | T | **v0.3.1 HomF1** | v0.3.1 DiscF1 | v0.3.1 SpliceF1 | v0.3.1 FS-F1 | v0.3.1 FP-FS | v0.3.1 ms | v0.2 | v0.1 | Prodigal+M | getorf+M | MAFFT-L | MUSCLE5 | FSA | aa-MAFFT *(oracle)* |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `ho_viral_pos_sel_220` | 6 | 1 | **1.0000** | 1.0000 | — | — | 0 | 877 | 0.0000 | 0.0000 | 0.9690 | 0.9867 | 0.2521 | 0.1262 | 0.0698 | 1.0000 |
| `ho_mixed_strand_5050_t11` | 6 | 11 | **0.9940** | 1.0000 | — | — | 0 | 654 | 0.9940 | 0.9940 | 0.0666 | 0.9940 | 0.9947 | 0.1909 | 0.1569 | 0.9940 |
| `ho_u12_degenerate` | 6 | 1 | **0.8009** | 0.8733 | 1.0000 | — | 0 | 8428 | 0.8009 | 0.8993 | *skip* | 0.4314 | 0.2482 | **TO** | **TO** | 1.0000 |
| `ho_ciliate_degenerate_t6` | 6 | 6 | **0.8986** | 0.9369 | 0.9714 | — | 0 | 3297 | 0.8389 | 0.8511 | *skip* | 0.1392 | 0.5619 | 0.1104 | 0.0787 | 0.9971 |
| `ho_bact_operon_weak_sd_fs` | 6 | 11 | **0.0000** | 0.0000 | — | 0.0000 | 1 | 1782 | 0.0722 | 0.9979 | 0.7624 | 0.8007 | 0.5064 | 0.0991 | 0.0699 | *skip* |
| `ho_gc3_high_spliced` | 6 | 1 | **0.6177** | 0.6840 | 0.0000 | — | 0 | 3215 | 0.6774 | 0.7651 | *skip* | 0.4478 | 0.0000 | **TO** | 0.0283 | 1.0000 |
| `ho_multi_fs_div_utr` | 6 | 1 | **0.8033** | 0.8989 | — | 0.8000 | 0 | 3079 | 0.8133 | 0.7653 | 0.5363 | 0.5479 | 0.2177 | 0.1060 | 0.0770 | *skip* |
| `ho_long_intron_35kb` | 6 | 1 | ****TO**** | — | — | — | — | — | 0.8823 | 0.9778 | *skip* | 0.4618 | **TO** | **ERROR** | **TO** | 1.0000 |

**Candid Held-Out Takeaways (Verified via Live GFF3 Inspection)**:
- **What generalized cleanly**: (1) `ho_viral_pos_sel_220` ($\omega=1.6$, 220 codons, `31.8%` AA ID, mixed strands): **`1.0000`** Hom-F1 / `1.0000` Disc-F1 (`0` FP introns, `0` FP-FS) vs **`0.0000`** in both `v0.2.0` and `v0.1.0`, confirming the `v0.3.1` cohort-asymmetry ORF-rescue fix (`N1`). (2) `ho_ciliate_degenerate_t6` (degenerate 19–29 bp Table-6 ciliate introns): **`0.8986`** Hom-F1 and **`0.9714` `Splice-F1`** (`0` FP introns, `0` FP-FS), decisively beating both `v0.2.0` (`0.8389`, `Splice-F1 = 0.8571`, `2` FP introns) and `v0.1.0` (`0.8511`, `Splice-F1 = 0.0000`, `12` FP introns, `4` FP-FS). (3) `ho_u12_degenerate`: recovers **`100%` (`Splice-F1 = 1.0000`, `0` FP introns)** of degenerate U12 AT-AC and U2 GT-AG introns across all 6 sequences (vs `v0.1.0` `0.4800`, `7` FP introns), though 5/6 sequences (`t1–t4, t6`) select an internal downstream `ATG` inside Exon 1 (`Hom-F1 = 0.8009`, `Disc-F1 = 0.8733`). (4) `ho_multi_fs_div_utr` (divergent ~40% AA ID, all 4 frameshift classes): **`0.8033`** Hom-F1, **`0.8000` `FS-F1(d2)`**, `0` FP introns, `0` FP-FS (vs `v0.1.0` `0.7653`, `FS-F1 = 0.4000`, `2` FP introns, `2` FP-FS; `prodigal`/`getorf` `0.5363`/`0.5479`, `FS-F1 = 0.0000`). (5) `ho_mixed_strand_5050_t11`: **`0.9940`** Hom-F1 (tying oracle `aa_mafft_linsi`, vs `prodigal` `0.0666`, `muscle5` `0.1909`, `fsa` `0.1569`).
- **What exposed real v0.4 frontiers (zero post-hoc tuning)**: (1) `ho_bact_operon_weak_sd_fs` (`0.0000` in `v0.3.1`, `0.0722` in `v0.2.0` vs `0.9979` in `v0.1.0`): the synthetic 3-gene operon placed 100%-identical 110-codon flanking genes (`up_root`/`dn_root`) next to the evolved 210-codon target gene (`69.3%` AA ID); `partition_orthologous_loci` ranked the 100%-conserved downstream gene as Cluster 0 (emitted in single-gene default mode, while `--multi-gene` emits the other operon genes in `.cluster_1..3.gff`). (2) `ho_gc3_high_spliced` (`GC3 = 0.85`: `0.6177` vs `0.6774` v0.2 / `0.7651` v0.1): all `6/6` strands are exact (`0` FP-FS), but Pass 2 skips internal Exon 2 across all 6 sequences (`Splice-F1 = 0.0000`, `6` merged FP introns), confirming that position-specific `f_obs[0..3]` in `coding_contrast.rs` remains a priority for v0.4. (3) `ho_long_intron_35kb` (`TIMEOUT` at `40s` / `146.8 MB` RSS vs `v0.2.0` `0.8823` in `32.3s` and `v0.1.0` `0.9778` in `0.96s`; `mafft_linsi_adj`, `muscle5_raw`, and `fsa` also timed out or errored): extending two-hit `S2A+S2B` seeding across `> 10 kb` loci traded extra seeding latency on 35 kb loci for `stress_50kb_microexon` accuracy (`0.5792 → 0.9870`).

## Per-Tier Results (Main 61-Family Suite)

### Tier 1 — Real Eukaryotic Multi-Exon RefSeq Genomic Loci (`n = 10`)

| Tool | Status (ok/att/TO/err/skip) | e2e-Hom-F1 | e2e-NT-F1 | e2e-Cod-F1 | e2e-TC-ge2-F1 | e2e-TC-Full-F1 | Disc-F1 | Exon-Tol-F1 | Splice-F1 (spliced) | IntronFree FP | FS-F1(d2) | FP-FS | KM Med (ms) | Peak RSS (MB) | Δ vs codexa_v0_3_0 [95% BCa CI] (n_j/n_i) | p_Holm (joint) | p_Holm (imp) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `codexa_v0_3_precision` | 10/10/0/0/0 | 0.9553 | 0.9769 | 0.9762 | 0.9564 | 0.9208 | 0.9767 | 0.8945 | 0.8820 (10) | — | — | 0 | 5380 | 50.5 | -0.0002 [-0.001,+0.000] (10/10) | `1.0000` | `1.0000` |
| **`codexa_v0_3_0`** | 10/10/0/0/0 | 0.9551 | 0.9768 | 0.9761 | 0.9564 | 0.9208 | 0.9767 | 0.8945 | 0.8820 (10) | — | — | 0 | 5597 | 51.2 | *ref* | — | — |
| `codexa_v0_3_recall` | 10/10/0/0/0 | 0.9558 | 0.9775 | 0.9767 | 0.9573 | 0.9219 | 0.9767 | 0.8945 | 0.8820 (10) | — | — | 0 | 5370 | 51.6 | -0.0007 [-0.003,-0.000] (10/10) | `1.0000` | `1.0000` |
| `codexa_v0_2_0` | 10/10/0/0/0 | 0.9554 | 0.9772 | 0.9763 | 0.9595 | 0.9223 | 0.9733 | 0.8658 | 0.8379 (10) | — | — | 9 | 5311 | 49.8 | -0.0003 [-0.036,+0.017] (10/10) | `1.0000` | `1.0000` |
| `codexa_v0_1_0` | 10/10/0/0/0 | 0.9070 | 0.9629 | 0.9618 | 0.9135 | 0.8293 | 0.9510 | 0.7783 | 0.8133 (10) | — | — | 10 | 1272 | 92.5 | +0.0480 [+0.025,+0.083] (10/10) | `0.0254` | `0.0254` |
| `prodigal_rbh_mafft` | 0/0/0/0/10 | — | — | — | — | — | — | — | — | — | — | 0 | >TO | — | — (0/0) | `1.0000` | `1.0000` |
| `getorf_rbh_mafft` | 10/10/0/0/0 | 0.3493 | 0.4497 | 0.4466 | 0.3526 | 0.2808 | 0.4304 | 0.0000 | 0.0000 (10) | — | — | 0 | 2522 | 864.1 | +0.6058 [+0.530,+0.699] (10/10) | `0.0254` | `0.0254` |
| `mafft_linsi_adj` | 5/10/5/0/0 | 0.1379 | 0.1669 | 0.0330 | 0.1338 | 0.1187 | 0.1547 | 0.0000 | 0.0000 (5) | — | — | 0 | 7184 | 1266.7 | +0.8081 [+0.657,+0.917] (5/10) | `0.5000` | `0.0254` |
| `mafft_auto_adj` | 7/10/3/0/0 | 0.1082 | 0.1379 | 0.0572 | 0.1007 | 0.0873 | 0.1255 | 0.0000 | 0.0000 (7) | — | — | 0 | 4608 | 417.6 | +0.8400 [+0.711,+0.929] (7/10) | `0.1719` | `0.0254` |
| `muscle5_raw` | 3/10/7/0/0 | 0.0418 | 0.0499 | 0.0156 | 0.0000 | 0.0000 | 0.0910 | 0.0000 | 0.0000 (3) | — | — | 0 | >TO | 7594.2 | +0.8752 [+0.836,+0.902] (3/10) | `1.0000` | `0.0254` |
| `fsa` | 4/10/6/0/0 | 0.0354 | 0.1133 | 0.0059 | 0.0002 | 0.0001 | 0.0945 | 0.0000 | 0.0000 (4) | — | — | 0 | >TO | 2407.1 | +0.8817 [+0.844,+0.911] (4/10) | `0.8750` | `0.0254` |
| `prank_codon` | 0/0/0/0/10 | — | — | — | — | — | — | — | — | — | — | 0 | >TO | — | — (0/0) | `1.0000` | `1.0000` |
| `aa_mafft_linsi` *(oracle)* | 10/10/0/0/0 | 0.9931 | 0.9964 | 0.9964 | 0.9788 | 0.9768 | 1.0000 | 1.0000 | 1.0000 (10) | — | — | 0 | 331 | 20.0 | -0.0380 [-0.085,-0.014] (10/10) | `0.3906` | `0.2734` |
| `aa_muscle5` *(oracle)* | 10/10/0/0/0 | 0.9919 | 0.9960 | 0.9960 | 0.9758 | 0.9739 | 1.0000 | 1.0000 | 1.0000 (10) | — | — | 0 | 43 | 26.2 | -0.0368 [-0.085,-0.013] (10/10) | `0.3906` | `0.2734` |

> **Tier 1 summary**: `codexa_v0_3_0` beats `codexa_v0_1_0` on **`10/10` loci** (`0.9551` vs `0.9070`, **`+0.0480` Hom-F1**, 95% BCa CI `[+0.025, +0.083]`, **`p_Holm = 0.0254`** — statistically significant after Holm–Bonferroni), improves exact `Splice-F1` over `v0.2.0` (`0.8379` → **`0.8820`**) and `Exon-Tol-F1` (`0.8658` → **`0.8945`**), eliminates all false frameshifts (`9 → 0`), and recovers **100% exact splice junctions on 6/10 loci** (`HBA1`, `MB`, `INS`, `SOD1`, `TPI1`, `ACTB`, plus `96.8%` on `LYZ` and `94.7%` on `LDHA`). `INS` jumps from `0.8521` (`Splice-F1 = 0.0000`) to **`0.9153` (`Disc-F1 = 1.0000`, `Splice-F1 = 1.0000`)**, offsetting a localized regression on `HBB` (`0.9395` → `0.8358`, analyzed below).

### Tier 2 — Real Bacterial Genomic Windows & UTR-Flanked Vertebrate mRNAs (`n = 11`)

| Tool | Status (ok/att/TO/err/skip) | e2e-Hom-F1 | e2e-NT-F1 | e2e-Cod-F1 | e2e-TC-ge2-F1 | e2e-TC-Full-F1 | Disc-F1 | Exon-Tol-F1 | Splice-F1 (spliced) | IntronFree FP | FS-F1(d2) | FP-FS | KM Med (ms) | Peak RSS (MB) | Δ vs codexa_v0_3_0 [95% BCa CI] (n_j/n_i) | p_Holm (joint) | p_Holm (imp) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `codexa_v0_3_precision` | 11/11/0/0/0 | 0.9858 | 0.9916 | 0.9916 | 0.9757 | 0.9730 | 0.9996 | 0.8955 | — | 0 (0/11) | — | 0 | 1561 | 56.6 | -0.0000 [-0.000,+0.000] (11/11) | `1.0000` | `1.0000` |
| **`codexa_v0_3_0`** | 11/11/0/0/0 | 0.9857 | 0.9915 | 0.9915 | 0.9755 | 0.9728 | 0.9996 | 0.8955 | — | 0 (0/11) | — | 0 | 1546 | 59.6 | *ref* | — | — |
| `codexa_v0_3_recall` | 11/11/0/0/0 | 0.9870 | 0.9922 | 0.9922 | 0.9782 | 0.9756 | 0.9996 | 0.8955 | — | 0 (0/11) | — | 0 | 1651 | 56.3 | -0.0012 [-0.007,+0.000] (11/11) | `1.0000` | `1.0000` |
| `codexa_v0_2_0` | 11/11/0/0/0 | 0.9773 | 0.9823 | 0.9823 | 0.9707 | 0.9676 | 0.9876 | 0.7500 | — | 0 (0/11) | — | 5 | 1460 | 82.9 | +0.0085 [-0.005,+0.046] (11/11) | `1.0000` | `1.0000` |
| `codexa_v0_1_0` | 11/11/0/0/0 | 0.9880 | 0.9940 | 0.9940 | 0.9830 | 0.9765 | 0.9988 | 0.9364 | — | 0 (0/11) | — | 0 | 368 | 225.0 | -0.0023 [-0.008,+0.005] (11/11) | `1.0000` | `1.0000` |
| `prodigal_rbh_mafft` | 5/5/0/0/6 | 0.9750 | 0.9829 | 0.9829 | 0.9623 | 0.9543 | 0.9990 | 0.9600 | — | 0 (0/5) | — | 0 | 2366 | 863.9 | -0.0021 [-0.007,+0.003] (5/5) | `1.0000` | `1.0000` |
| `getorf_rbh_mafft` | 11/11/0/0/0 | 0.9507 | 0.9801 | 0.9801 | 0.9562 | 0.9288 | 0.9747 | 0.6636 | — | 0 (0/11) | — | 0 | 2311 | 864.1 | +0.0351 [+0.003,+0.155] (11/11) | `1.0000` | `1.0000` |
| `mafft_linsi_adj` | 11/11/0/0/0 | 0.4153 | 0.4979 | 0.2325 | 0.4125 | 0.3780 | 0.4546 | 0.0000 | — | 0 (0/11) | — | 0 | 1056 | 1468.5 | +0.5705 [+0.387,+0.750] (11/11) | `0.0127` | `0.0127` |
| `mafft_auto_adj` | 11/11/0/0/0 | 0.4154 | 0.4996 | 0.1630 | 0.4127 | 0.3768 | 0.4546 | 0.0000 | — | 0 (0/11) | — | 0 | 1035 | 476.8 | +0.5704 [+0.386,+0.750] (11/11) | `0.0127` | `0.0127` |
| `muscle5_raw` | 10/11/1/0/0 | 0.2337 | 0.2796 | 0.0410 | 0.0004 | 0.0027 | 0.4149 | 0.0000 | — | 0 (0/10) | — | 0 | 3211 | 1480.3 | +0.7507 [+0.657,+0.845] (10/11) | `0.0195` | `0.0127` |
| `fsa` | 11/11/0/0/0 | 0.1728 | 0.3962 | 0.0781 | 0.0031 | 0.0042 | 0.3939 | 0.0000 | — | 0 (0/11) | — | 0 | 11439 | 936.9 | +0.8130 [+0.740,+0.881] (11/11) | `0.0127` | `0.0127` |
| `prank_codon` | 0/0/0/0/11 | — | — | — | — | — | — | — | — | — | — | 0 | >TO | — | — (0/0) | `1.0000` | `1.0000` |
| `aa_mafft_linsi` *(oracle)* | 11/11/0/0/0 | 0.9880 | 0.9915 | 0.9915 | 0.9808 | 0.9785 | 1.0000 | 1.0000 | — | 0 (0/11) | — | 0 | 316 | 38.9 | -0.0023 [-0.007,+0.001] (11/11) | `1.0000` | `1.0000` |
| `aa_muscle5` *(oracle)* | 11/11/0/0/0 | 0.9863 | 0.9908 | 0.9908 | 0.9776 | 0.9753 | 1.0000 | 1.0000 | — | 0 (0/11) | — | 0 | 51 | 92.7 | -0.0005 [-0.004,+0.004] (11/11) | `1.0000` | `1.0000` |

#### Tier 2a — Bacterial Genomic Windows (`n = 5`, NCBI Table 11)

| Tool | Status (ok/att/TO/err/skip) | e2e-Hom-F1 | e2e-NT-F1 | e2e-Cod-F1 | e2e-TC-ge2-F1 | e2e-TC-Full-F1 | Disc-F1 | Exon-Tol-F1 | Splice-F1 (spliced) | IntronFree FP | FS-F1(d2) | FP-FS | KM Med (ms) | Peak RSS (MB) | Δ vs codexa_v0_3_0 [95% BCa CI] (n_j/n_i) | p_Holm (joint) | p_Holm (imp) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `codexa_v0_3_precision` | 5/5/0/0/0 | 0.9730 | 0.9837 | 0.9837 | 0.9545 | 0.9496 | 0.9991 | 0.7700 | — | 0 (0/5) | — | 0 | 6310 | 56.6 | -0.0001 [-0.000,+0.000] (5/5) | `1.0000` | `1.0000` |
| **`codexa_v0_3_0`** | 5/5/0/0/0 | 0.9729 | 0.9836 | 0.9836 | 0.9540 | 0.9493 | 0.9991 | 0.7700 | — | 0 (0/5) | — | 0 | 5291 | 59.6 | *ref* | — | — |
| `codexa_v0_3_recall` | 5/5/0/0/0 | 0.9757 | 0.9851 | 0.9851 | 0.9599 | 0.9555 | 0.9991 | 0.7700 | — | 0 (0/5) | — | 0 | 5195 | 56.3 | -0.0027 [-0.014,+0.000] (5/5) | `1.0000` | `1.0000` |
| `codexa_v0_2_0` | 5/5/0/0/0 | 0.9514 | 0.9618 | 0.9618 | 0.9381 | 0.9314 | 0.9727 | 0.4500 | — | 0 (0/5) | — | 5 | 5154 | 82.9 | +0.0215 [-0.011,+0.078] (5/5) | `1.0000` | `1.0000` |
| `codexa_v0_1_0` | 5/5/0/0/0 | 0.9745 | 0.9872 | 0.9872 | 0.9653 | 0.9508 | 0.9974 | 0.8600 | — | 0 (0/5) | — | 0 | 672 | 225.0 | -0.0016 [-0.014,+0.013] (5/5) | `1.0000` | `1.0000` |
| `prodigal_rbh_mafft` | 5/5/0/0/0 | 0.9750 | 0.9829 | 0.9829 | 0.9623 | 0.9543 | 0.9990 | 0.9600 | — | 0 (0/5) | — | 0 | 2366 | 863.9 | -0.0021 [-0.007,+0.003] (5/5) | `1.0000` | `1.0000` |
| `getorf_rbh_mafft` | 5/5/0/0/0 | 0.8949 | 0.9579 | 0.9579 | 0.9088 | 0.8492 | 0.9444 | 0.2600 | — | 0 (0/5) | — | 0 | 2403 | 864.1 | +0.0781 [+0.009,+0.262] (5/5) | `1.0000` | `1.0000` |
| `mafft_linsi_adj` | 5/5/0/0/0 | 0.2091 | 0.2417 | 0.2329 | 0.2065 | 0.1926 | 0.2329 | 0.0000 | — | 0 (0/5) | — | 0 | 1199 | 569.9 | +0.7639 [+0.384,+0.919] (5/5) | `0.8125` | `0.8125` |
| `mafft_auto_adj` | 5/5/0/0/0 | 0.2093 | 0.2452 | 0.0800 | 0.2067 | 0.1902 | 0.2329 | 0.0000 | — | 0 (0/5) | — | 0 | 1179 | 256.4 | +0.7636 [+0.383,+0.919] (5/5) | `0.8125` | `0.8125` |
| `muscle5_raw` | 5/5/0/0/0 | 0.1667 | 0.1921 | 0.0300 | 0.0008 | 0.0054 | 0.3184 | 0.0000 | — | 0 (0/5) | — | 0 | 5533 | 1480.3 | +0.8062 [+0.601,+0.929] (5/5) | `0.8125` | `0.8125` |
| `fsa` | 5/5/0/0/0 | 0.1219 | 0.2692 | 0.0521 | 0.0068 | 0.0092 | 0.3184 | 0.0000 | — | 0 (0/5) | — | 0 | 18002 | 936.9 | +0.8511 [+0.698,+0.947] (5/5) | `0.8125` | `0.8125` |
| `prank_codon` | 0/0/0/0/5 | — | — | — | — | — | — | — | — | — | — | 0 | >TO | — | — (0/0) | `1.0000` | `1.0000` |
| `aa_mafft_linsi` *(oracle)* | 5/5/0/0/0 | 0.9770 | 0.9832 | 0.9832 | 0.9630 | 0.9585 | 1.0000 | 1.0000 | — | 0 (0/5) | — | 0 | 355 | 38.9 | -0.0040 [-0.013,+0.003] (5/5) | `1.0000` | `1.0000` |
| `aa_muscle5` *(oracle)* | 5/5/0/0/0 | 0.9727 | 0.9814 | 0.9814 | 0.9558 | 0.9513 | 1.0000 | 1.0000 | — | 0 (0/5) | — | 0 | 157 | 92.7 | +0.0003 [-0.009,+0.009] (5/5) | `1.0000` | `1.0000` |

#### Tier 2b — UTR-Flanked Vertebrate mRNAs (`n = 6`)

| Tool | Status (ok/att/TO/err/skip) | e2e-Hom-F1 | e2e-NT-F1 | e2e-Cod-F1 | e2e-TC-ge2-F1 | e2e-TC-Full-F1 | Disc-F1 | Exon-Tol-F1 | Splice-F1 (spliced) | IntronFree FP | FS-F1(d2) | FP-FS | KM Med (ms) | Peak RSS (MB) | Δ vs codexa_v0_3_0 [95% BCa CI] (n_j/n_i) | p_Holm (joint) | p_Holm (imp) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `codexa_v0_3_precision` | 6/6/0/0/0 | 0.9964 | 0.9981 | 0.9981 | 0.9934 | 0.9924 | 1.0000 | 1.0000 | — | 0 (0/6) | — | 0 | 1370 | 20.0 | +0.0000 [+0.000,+0.000] (6/6) | `1.0000` | `1.0000` |
| **`codexa_v0_3_0`** | 6/6/0/0/0 | 0.9964 | 0.9981 | 0.9981 | 0.9934 | 0.9924 | 1.0000 | 1.0000 | — | 0 (0/6) | — | 0 | 1218 | 20.0 | *ref* | — | — |
| `codexa_v0_3_recall` | 6/6/0/0/0 | 0.9964 | 0.9981 | 0.9981 | 0.9934 | 0.9924 | 1.0000 | 1.0000 | — | 0 (0/6) | — | 0 | 1235 | 20.0 | +0.0000 [+0.000,+0.000] (6/6) | `1.0000` | `1.0000` |
| `codexa_v0_2_0` | 6/6/0/0/0 | 0.9989 | 0.9994 | 0.9994 | 0.9978 | 0.9979 | 1.0000 | 1.0000 | — | 0 (0/6) | — | 0 | 1121 | 19.8 | -0.0024 [-0.008,-0.001] (6/6) | `1.0000` | `1.0000` |
| `codexa_v0_1_0` | 6/6/0/0/0 | 0.9993 | 0.9996 | 0.9996 | 0.9978 | 0.9979 | 1.0000 | 1.0000 | — | 0 (0/6) | — | 0 | 283 | 19.8 | -0.0029 [-0.010,-0.001] (6/6) | `1.0000` | `1.0000` |
| `prodigal_rbh_mafft` | 0/0/0/0/6 | — | — | — | — | — | — | — | — | — | — | 0 | >TO | — | — (0/0) | `1.0000` | `1.0000` |
| `getorf_rbh_mafft` | 6/6/0/0/0 | 0.9972 | 0.9985 | 0.9985 | 0.9957 | 0.9952 | 1.0000 | 1.0000 | — | 0 (0/6) | — | 0 | 2294 | 864.0 | -0.0008 [-0.004,-0.000] (6/6) | `1.0000` | `1.0000` |
| `mafft_linsi_adj` | 6/6/0/0/0 | 0.5871 | 0.7115 | 0.2322 | 0.5842 | 0.5325 | 0.6394 | 0.0000 | — | 0 (0/6) | — | 0 | 551 | 1468.5 | +0.4093 [+0.255,+0.625] (6/6) | `0.4062` | `0.4062` |
| `mafft_auto_adj` | 6/6/0/0/0 | 0.5871 | 0.7117 | 0.2322 | 0.5844 | 0.5324 | 0.6394 | 0.0000 | — | 0 (0/6) | — | 0 | 575 | 476.8 | +0.4093 [+0.255,+0.625] (6/6) | `0.4062` | `0.4062` |
| `muscle5_raw` | 5/6/1/0/0 | 0.3006 | 0.3670 | 0.0520 | 0.0000 | 0.0000 | 0.5114 | 0.0000 | — | 0 (0/5) | — | 0 | 960 | 885.4 | +0.6951 [+0.618,+0.773] (5/6) | `0.6250` | `0.4062` |
| `fsa` | 6/6/0/0/0 | 0.2152 | 0.5020 | 0.0998 | 0.0000 | 0.0001 | 0.4569 | 0.0000 | — | 0 (0/6) | — | 0 | 5436 | 898.0 | +0.7812 [+0.707,+0.860] (6/6) | `0.4062` | `0.4062` |
| `prank_codon` | 0/0/0/0/6 | — | — | — | — | — | — | — | — | — | — | 0 | >TO | — | — (0/0) | `1.0000` | `1.0000` |
| `aa_mafft_linsi` *(oracle)* | 6/6/0/0/0 | 0.9972 | 0.9985 | 0.9985 | 0.9957 | 0.9952 | 1.0000 | 1.0000 | — | 0 (0/6) | — | 0 | 300 | 19.8 | -0.0008 [-0.004,-0.000] (6/6) | `1.0000` | `1.0000` |
| `aa_muscle5` *(oracle)* | 6/6/0/0/0 | 0.9976 | 0.9987 | 0.9987 | 0.9957 | 0.9952 | 1.0000 | 1.0000 | — | 0 (0/6) | — | 0 | 30 | 19.8 | -0.0011 [-0.003,-0.000] (6/6) | `1.0000` | `1.0000` |

> **Tier 2 summary**: `codexa_v0_3_0` reaches **`0.9857` Hom-F1 / `0.9996` Disc-F1 / `0` FP-FS / `0` FP introns** (`59.6 MB` Peak RSS vs `225.0 MB` v0.1 and `864 MB` Prodigal/getorf+RBH). On bacterial windows (`n = 5`), resolving the `bact_atpD` operon-fusion frameshift regression (`0.8619` → **`0.9813`, `Exon-Tol-F1 = 1.0000`, `0` FP-FS**) lifts Tier 2a `Exon-Tol-F1` from `0.4500` → **`0.7700`** and `Disc-F1` to **`0.9991`**, matching `prodigal_rbh_mafft` (`0.9750` Hom-F1, `0.9990` Disc-F1) and oracle `aa_muscle5` (`0.9727`). On UTR-flanked mRNAs (`n = 6`), `codexa_v0_3_0` achieves `1.0000` `Disc-F1` and `Exon-Tol-F1` on all 6 loci (`0.9964` Hom-F1; minor alignment deltas vs v0.2 on `mrna_SOD1` `0.9828` vs `0.9931` and `mrna_LYZ` `0.9957` vs `1.0000`).

### Tier 3 — Frameshift, Partial-Contig, Viral & Mixed-Strand Loci (`n = 10`, All Intron-Free)

| Tool | Status (ok/att/TO/err/skip) | e2e-Hom-F1 | e2e-NT-F1 | e2e-Cod-F1 | e2e-TC-ge2-F1 | e2e-TC-Full-F1 | Disc-F1 | Exon-Tol-F1 | Splice-F1 (spliced) | IntronFree FP | FS-F1(d2) | FP-FS | KM Med (ms) | Peak RSS (MB) | Δ vs codexa_v0_3_0 [95% BCa CI] (n_j/n_i) | p_Holm (joint) | p_Holm (imp) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `codexa_v0_3_precision` | 10/10/0/0/0 | 0.7588 | 0.8402 | 0.8386 | 0.5681 | 0.5052 | 0.8888 | 0.3879 | — | 9 (4/10) | 0.7264 | 4 | 2663 | 21.8 | -0.0001 [-0.003,+0.001] (10/10) | `1.0000` | `1.0000` |
| **`codexa_v0_3_0`** | 10/10/0/0/0 | 0.7586 | 0.8399 | 0.8383 | 0.5693 | 0.5054 | 0.8888 | 0.3879 | — | 9 (4/10) | 0.7264 | 4 | 2516 | 22.0 | *ref* | — | — |
| `codexa_v0_3_recall` | 10/10/0/0/0 | 0.7582 | 0.8398 | 0.8382 | 0.5692 | 0.5064 | 0.8888 | 0.3879 | — | 9 (4/10) | 0.7264 | 4 | 2813 | 22.3 | +0.0004 [-0.001,+0.002] (10/10) | `1.0000` | `1.0000` |
| `codexa_v0_2_0` | 10/10/0/0/0 | 0.7185 | 0.8052 | 0.8035 | 0.5346 | 0.4728 | 0.8594 | 0.2021 | — | 13 (4/10) | 0.5947 | 17 | 2171 | 20.6 | +0.0401 [-0.004,+0.103] (10/10) | `1.0000` | `1.0000` |
| `codexa_v0_1_0` | 10/10/0/0/0 | 0.7155 | 0.8025 | 0.8003 | 0.5345 | 0.4760 | 0.8569 | 0.2615 | — | 40 (6/10) | 0.3167 | 14 | 471 | 27.9 | +0.0432 [-0.009,+0.118] (10/10) | `1.0000` | `1.0000` |
| `prodigal_rbh_mafft` | 10/10/0/0/0 | 0.5097 | 0.5837 | 0.5831 | 0.1017 | 0.1295 | 0.8242 | 0.2608 | — | 0 (0/10) | 0.0000 | 0 | 2490 | 863.9 | +0.2490 [+0.150,+0.372] (10/10) | `0.0254` | `0.0254` |
| `getorf_rbh_mafft` | 10/10/0/0/0 | 0.5714 | 0.6753 | 0.6746 | 0.1279 | 0.1315 | 0.8591 | 0.2475 | — | 0 (0/10) | 0.0000 | 0 | 2371 | 863.9 | +0.1872 [+0.098,+0.274] (10/10) | `0.0586` | `0.0586` |
| `mafft_linsi_adj` | 10/10/0/0/0 | 0.4821 | 0.5381 | 0.1553 | 0.3374 | 0.3054 | 0.5929 | 0.1000 | — | 0 (0/10) | 0.0000 | 0 | 1149 | 126.2 | +0.2765 [+0.072,+0.536] (10/10) | `0.3340` | `0.3340` |
| `mafft_auto_adj` | 10/10/0/0/0 | 0.4805 | 0.5357 | 0.1676 | 0.3367 | 0.3032 | 0.5929 | 0.1000 | — | 0 (0/10) | 0.0000 | 0 | 1096 | 122.8 | +0.2782 [+0.071,+0.537] (10/10) | `0.3340` | `0.3340` |
| `muscle5_raw` | 10/10/0/0/0 | 0.3014 | 0.3273 | 0.1352 | 0.0538 | 0.0594 | 0.5476 | 0.1625 | — | 0 (0/10) | 0.0000 | 0 | 2095 | 218.4 | +0.4572 [+0.204,+0.579] (10/10) | `0.0469` | `0.0469` |
| `fsa` | 10/10/0/0/0 | 0.2813 | 0.4236 | 0.1178 | 0.0379 | 0.0542 | 0.5476 | 0.1625 | — | 0 (0/10) | 0.0000 | 0 | 17235 | 131.3 | +0.4773 [+0.245,+0.587] (10/10) | `0.0469` | `0.0469` |
| `prank_codon` | 0/0/0/0/10 | — | — | — | — | — | — | — | — | — | — | 0 | >TO | — | — (0/0) | `1.0000` | `1.0000` |
| `aa_mafft_linsi` *(oracle)* | 0/0/0/0/10 | — | — | — | — | — | — | — | — | — | — | 0 | >TO | — | — (0/0) | `1.0000` | `1.0000` |
| `aa_muscle5` *(oracle)* | 0/0/0/0/10 | — | — | — | — | — | — | — | — | — | — | 0 | >TO | — | — (0/0) | `1.0000` | `1.0000` |

> **Tier 3 summary**: `codexa_v0_3_0` achieves **`0.7586` `e2e-Hom-F1`** (`+0.0401` over `v0.2.0` `0.7185`; `+0.0432` over `v0.1.0` `0.7155`), **`0.8399` `e2e-NT-F1`**, **`0.8383` `e2e-Cod-F1`**, and **`0.7264` exact 4-class `FS-F1(d2)`** (`+0.1317` over v0.2 `0.5947`, **`+129%` relative** over v0.1 `0.3167`), while cutting FP frameshifts from `17 → 4` and intron-free FP introns from `40` (`6/10` in v0.1) → `13` (`4/10` in v0.2) → **`9` (`4/10` in v0.3.1)** (`fs_div_3`: 1, `fs_div_4`: 2, `viral_fs_8`: 2, `contig_frag_10`: 4). Notice `Splice-F1` is properly `—` (not `1.0` or `0.6`) because all 10 Tier 3 loci are intron-free. After fixing the harness stop-masking bug, `prodigal_rbh_mafft` completes `10/10` with zero tamper errors (`0.5097`), and `codexa_v0_3_0` beats it `10/10` (`+0.2490`, `p_Holm = 0.0254`).

### Tier 4 — Clean Trimmed CDSs Including Twilight-Zone (`22–28%` AA ID, `n = 16`)

| Tool | Status (ok/att/TO/err/skip) | e2e-Hom-F1 | e2e-NT-F1 | e2e-Cod-F1 | e2e-TC-ge2-F1 | e2e-TC-Full-F1 | Disc-F1 | Exon-Tol-F1 | Splice-F1 (spliced) | IntronFree FP | FS-F1(d2) | FP-FS | KM Med (ms) | Peak RSS (MB) | Δ vs codexa_v0_3_0 [95% BCa CI] (n_j/n_i) | p_Holm (joint) | p_Holm (imp) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `codexa_v0_3_precision` | 16/16/0/0/0 | 0.8199 | 0.8281 | 0.8281 | 0.4955 | 0.5207 | 1.0000 | 1.0000 | — | 0 (0/16) | — | 0 | 2583 | 69.8 | -0.0065 [-0.014,+0.001] (16/16) | `0.3857` | `0.3086` |
| **`codexa_v0_3_0`** | 16/16/0/0/0 | 0.8135 | 0.8254 | 0.8254 | 0.5028 | 0.5132 | 1.0000 | 1.0000 | — | 0 (0/16) | — | 0 | 2567 | 53.7 | *ref* | — | — |
| `codexa_v0_3_recall` | 16/16/0/0/0 | 0.7986 | 0.8127 | 0.8127 | 0.5069 | 0.5057 | 1.0000 | 1.0000 | — | 0 (0/16) | — | 0 | 2668 | 47.5 | +0.0149 [+0.008,+0.027] (16/16) | `0.0049` | `0.0049` |
| `codexa_v0_2_0` | 16/16/0/0/0 | 0.8156 | 0.8259 | 0.8259 | 0.5007 | 0.5117 | 1.0000 | 1.0000 | — | 0 (0/16) | — | 0 | 2373 | 54.4 | -0.0021 [-0.006,+0.001] (16/16) | `1.0000` | `0.6787` |
| `codexa_v0_1_0` | 16/16/0/0/0 | 0.8236 | 0.8310 | 0.8310 | 0.5007 | 0.5360 | 1.0000 | 1.0000 | — | 0 (0/16) | — | 0 | 944 | 74.5 | -0.0101 [-0.023,+0.005] (16/16) | `0.5410` | `0.4058` |
| `prodigal_rbh_mafft` | 16/16/0/0/0 | 0.7582 | 0.7763 | 0.7763 | 0.4413 | 0.4343 | 0.9936 | 0.9844 | — | 0 (0/16) | — | 0 | 3127 | 864.0 | +0.0553 [+0.030,+0.089] (16/16) | `0.0078` | `0.0068` |
| `getorf_rbh_mafft` | 16/16/0/0/0 | 0.7551 | 0.7692 | 0.7692 | 0.4565 | 0.4462 | 0.9883 | 0.9078 | — | 0 (0/16) | — | 0 | 2582 | 863.9 | +0.0584 [+0.032,+0.098] (16/16) | `0.0049` | `0.0049` |
| `mafft_linsi_adj` | 16/16/0/0/0 | 0.6750 | 0.6940 | 0.5105 | 0.4402 | 0.4225 | 0.9307 | 0.9328 | — | 0 (0/16) | — | 0 | 1018 | 194.7 | +0.1385 [+0.080,+0.258] (16/16) | `3.97e-04` | `3.97e-04` |
| `mafft_auto_adj` | 16/16/0/0/0 | 0.6737 | 0.6931 | 0.4771 | 0.4377 | 0.4198 | 0.9307 | 0.9328 | — | 0 (0/16) | — | 0 | 1307 | 193.6 | +0.1397 [+0.081,+0.260] (16/16) | `3.97e-04` | `3.97e-04` |
| `muscle5_raw` | 16/16/0/0/0 | 0.7065 | 0.7207 | 0.4337 | 0.4451 | 0.4401 | 0.9976 | 1.0000 | — | 0 (0/16) | — | 0 | 1758 | 267.9 | +0.1070 [+0.064,+0.161] (16/16) | `3.97e-04` | `3.97e-04` |
| `fsa` | 16/16/0/0/0 | 0.8168 | 0.8152 | 0.8152 | 0.4778 | 0.5440 | 0.9976 | 1.0000 | — | 0 (0/16) | — | 0 | 4446 | 26.2 | -0.0034 [-0.018,+0.013] (16/16) | `1.0000` | `0.9399` |
| `prank_codon` | 5/16/11/0/0 | 0.9729 | 0.9818 | 0.9818 | 0.9241 | 0.9202 | 1.0000 | 1.0000 | — | 0 (0/5) | — | 0 | >TO | 24.1 | +0.0001 [-0.007,+0.010] (5/16) | `1.0000` | `0.0049` |
| `aa_mafft_linsi` | 16/16/0/0/0 | 0.7723 | 0.7932 | 0.7932 | 0.5030 | 0.4795 | 1.0000 | 1.0000 | — | 0 (0/16) | — | 0 | 389 | 35.7 | +0.0412 [+0.022,+0.069] (16/16) | `0.0088` | `0.0073` |
| `aa_muscle5` | 16/16/0/0/0 | 0.7787 | 0.7975 | 0.7975 | 0.4876 | 0.4815 | 1.0000 | 1.0000 | — | 0 (0/16) | — | 0 | 231 | 32.1 | +0.0347 [+0.019,+0.059] (16/16) | `0.0085` | `0.0073` |

> **Tier 4 summary**: On clean CDSs (where `aa_mafft_linsi`, `aa_muscle5`, `fsa --nucprot`, and `prank_codon` are non-oracle peers), default `codexa_v0_3_0` (`tau = 0.18`, `0.8135` Hom-F1, `0.8254` NT-F1, `0.5028` `TC-ge2-F1`) significantly beats `aa_mafft_linsi` (`+0.0412`, `p_Holm (joint) = 0.0088`), `aa_muscle5` (`+0.0347`, `p_Holm (joint) = 0.0085`), `prodigal_rbh_mafft` (`+0.0553`, `p_Holm (joint) = 0.0078`), `getorf_rbh_mafft` (`+0.0584`, `p_Holm (joint) = 0.0049`), and all raw DNA aligners (`p_Holm = 3.97e-04`), and ties `fsa --nucprot` in Hom-F1 (`0.8135` vs `0.8168`, `p_Holm (joint) = 1.0000`) while leading `fsa` in `e2e-NT-F1` (`0.8254` vs `0.8152`) and `e2e-TC-ge2-F1` (`0.5028` vs `0.4778`). `--objective precision` (`tau = 0.34`) reaches `0.8199` Hom-F1 / `0.8281` NT-F1. **PRANK caveat**: `prank_codon` timed out on **`11/16`** divergent families at the 80s 1T cap, completing only `repeat_oa_3` (`0.8922` vs v0.3 `0.8795`) plus the 4 real vertebrate CDSs whose reference MSAs were generated with PRANK (`real_HBB`, `real_SOD1`, `real_CYCS`, `real_LYZ`); on those `5/16` jointly completed families, `codexa_v0_3_0` and `prank_codon` tie (`Δ = +0.0001`, `p_Holm (joint) = 1.0000`, `p_Holm (imp) = 0.0049`).

### Tier 5 — Adversarial Biological Stress & Large-N Scaling Suite (`n = 14`; `n = 13` Pairwise-Scored)

| Tool | Status (ok/att/TO/err/skip) | e2e-Hom-F1 | e2e-NT-F1 | e2e-Cod-F1 | e2e-TC-ge2-F1 | e2e-TC-Full-F1 | Disc-F1 | Exon-Tol-F1 | Splice-F1 (spliced) | IntronFree FP | FS-F1(d2) | FP-FS | KM Med (ms) | Peak RSS (MB) | Δ vs codexa_v0_3_0 [95% BCa CI] (n_j/n_i) | p_Holm (joint) | p_Holm (imp) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `codexa_v0_3_precision` | 14/14/0/0/0 | 0.9459 | 0.9527 | 0.9515 | 0.9124 | 0.8998 | 0.9268 | 0.8048 | 0.6339 (9) | 0 (0/5) | 1.0000 | 2 | 3731 | 153.0 | +0.0001 [+0.000,+0.000] (13/13) | `1.0000` | `1.0000` |
| **`codexa_v0_3_0`** | 14/14/0/0/0 | 0.9460 | 0.9527 | 0.9515 | 0.9123 | 0.9000 | 0.9268 | 0.8048 | 0.6339 (9) | 0 (0/5) | 1.0000 | 2 | 3872 | 148.9 | *ref* | — | — |
| `codexa_v0_3_recall` | 14/14/0/0/0 | 0.9460 | 0.9526 | 0.9514 | 0.9123 | 0.9001 | 0.9268 | 0.8048 | 0.6339 (9) | 0 (0/5) | 1.0000 | 2 | 3960 | 154.3 | -0.0000 [-0.000,+0.000] (13/13) | `1.0000` | `1.0000` |
| `codexa_v0_2_0` | 14/14/0/0/0 | 0.7455 | 0.7589 | 0.7492 | 0.7085 | 0.6841 | 0.7515 | 0.4909 | 0.3730 (9) | 2 (1/5) | 1.0000 | 11 | 2904 | 84.6 | +0.2004 [+0.068,+0.430] (13/13) | `0.2812` | `0.2188` |
| `codexa_v0_1_0` | 13/14/1/0/0 | 0.7897 | 0.8160 | 0.8107 | 0.7577 | 0.7419 | 0.8194 | 0.5753 | 0.4202 (9) | 3 (1/4) | 0.6667 | 10 | 1030 | 391.5 | +0.1522 [+0.055,+0.416] (12/13) | `0.0781` | `0.0312` |
| `prodigal_rbh_mafft` | 5/5/0/0/9 | 0.8676 | 0.9143 | 0.9143 | 0.3998 | 0.3707 | 0.9416 | 0.6487 | — | 0 (0/5) | — | 0 | 2556 | 863.9 | +0.1286 [+0.049,+0.270] (5/5) | `0.3125` | `0.3125` |
| `getorf_rbh_mafft` | 14/14/0/0/0 | 0.6353 | 0.6836 | 0.6766 | 0.5803 | 0.5413 | 0.6946 | 0.2381 | 0.0000 (9) | 0 (0/5) | 0.0000 | 0 | 2455 | 864.3 | +0.3107 [+0.176,+0.435] (13/13) | `0.0134` | `0.0110` |
| `mafft_linsi_adj` | 12/14/2/0/0 | 0.4828 | 0.5553 | 0.2457 | 0.4623 | 0.4435 | 0.4965 | 0.1667 | 0.0000 (7) | 0 (0/5) | 0.0000 | 0 | 3833 | 1441.2 | +0.4545 [+0.283,+0.573] (11/13) | `0.0127` | `0.0032` |
| `mafft_auto_adj` | 11/14/2/1/0 | 0.4795 | 0.5615 | 0.3297 | 0.4635 | 0.4396 | 0.5170 | 0.1818 | 0.0000 (6) | 0 (0/5) | 0.0000 | 0 | 3484 | 796.7 | +0.4578 [+0.285,+0.578] (11/13) | `0.0127` | `0.0032` |
| `muscle5_raw` | 6/13/6/1/1 | 0.0727 | 0.0966 | 0.0220 | 0.0000 | 0.0004 | 0.2305 | 0.0000 | 0.0000 (3) | 0 (0/3) | 0.0000 | 0 | 15480 | 8722.6 | +0.8603 [+0.779,+0.911] (6/13) | `0.2812` | `0.0032` |
| `fsa` | 6/13/7/0/1 | 0.0482 | 0.2008 | 0.0523 | 0.0000 | 0.0003 | 0.2305 | 0.0000 | 0.0000 (3) | 0 (0/3) | 0.0000 | 0 | >TO | 4072.6 | +0.8849 [+0.806,+0.942] (6/13) | `0.2812` | `0.0032` |
| `prank_codon` | 0/2/2/0/12 | — | — | — | — | — | — | — | — | — | — | 0 | >TO | 47.2 | — (0/2) | `1.0000` | `1.0000` |
| `aa_mafft_linsi` *(oracle)* | 12/12/0/0/2 | 0.9897 | 0.9921 | 0.9921 | 0.9771 | 0.9741 | 1.0000 | 1.0000 | 1.0000 (7) | 0 (0/5) | — | 0 | 327 | 47.2 | -0.0481 [-0.120,-0.010] (12/12) | `0.2812` | `0.2188` |
| `aa_muscle5` *(oracle)* | 12/12/0/0/2 | 0.9914 | 0.9943 | 0.9943 | 0.9700 | 0.9659 | 1.0000 | 1.0000 | 1.0000 (7) | 0 (0/5) | — | 0 | 96 | 190.0 | -0.0498 [-0.122,-0.012] (12/12) | `1.0000` | `1.0000` |

> **Tier 5 summary**: `codexa_v0_3_0` lifts Tier 5 mean `e2e-Hom-F1` (`n = 13` pairwise-scored, excluding degenerate `scale_n1_single`) by **`+0.2004`** over `v0.2.0` (`0.7455` → **`0.9460`**) and **`+0.1522`** joint over `v0.1.0` (`0.7897`, `1 TO`, `p_Holm (imp) = 0.0312`), while lifting spliced-only `Splice-F1` (`9` spliced loci) from `0.3730` (`v0.2.0`) / `0.4202` (`v0.1.0`) to **`0.6339`**, cutting `FP-FS` from `11 → 2`, and maintaining **`0` intron-free FP introns (`0/5`)**. `stress_u12_atac` (`0.9928`, `100%` U12+U2 splices), `stress_tandem_paralog` (`1.0000`, `100%` splices), `stress_bacterial_operon` (`1.0000`), and `stress_viral_positive_sel` (`0.9933`, `0` FP-FS) all tie oracle-CDS `aa_mafft_linsi`! `prodigal_rbh_mafft` completes `5/5` bacterial/mtDNA/scaling loci with `0` tamper errors (`0.8676` vs v0.3 `0.9962` on the same 5 loci, `+0.1286`, `5/5` wins).

## Component Ablation Studies

### Tier 1 Complete All-10 Real Eukaryotic Spliced Loci Ablation (`n = 10`, vs `A0_full`)

Unlike the v0.2 report's `n = 5` subset, all **8 ablation arms** were executed across **all 10 Tier 1 RefSeq loci** (including `INS`, `CYCS`, `SOD1`, `LYZ`, and `LDHA`).

| Tool | Status (ok/att/TO/err/skip) | e2e-Hom-F1 | e2e-NT-F1 | e2e-Cod-F1 | e2e-TC-ge2-F1 | e2e-TC-Full-F1 | Disc-F1 | Exon-Tol-F1 | Splice-F1 (spliced) | IntronFree FP | FS-F1(d2) | FP-FS | KM Med (ms) | Peak RSS (MB) | Δ vs A0_full [95% BCa CI] (n_j/n_i) | p_Holm (joint) | p_Holm (imp) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`A0_full`** | 10/10/0/0/0 | 0.9551 | 0.9768 | 0.9761 | 0.9564 | 0.9208 | 0.9767 | 0.8945 | 0.8820 (10) | — | — | 0 | 5552 | 52.2 | *ref* | — | — |
| `A1_no_syn` | 10/10/0/0/0 | 0.9559 | 0.9774 | 0.9767 | 0.9564 | 0.9199 | 0.9767 | 0.8945 | 0.8820 (10) | — | — | 0 | 5839 | 50.7 | -0.0008 [-0.003,-0.000] (10/10) | `1.0000` | `1.0000` |
| `A2_fixed_ctmc` | 10/10/0/0/0 | 0.9547 | 0.9765 | 0.9757 | 0.9554 | 0.9199 | 0.9767 | 0.8945 | 0.8820 (10) | — | — | 0 | 5608 | 51.4 | +0.0004 [+0.000,+0.001] (10/10) | `1.0000` | `1.0000` |
| `A3_with_struct_gap` | 10/10/0/0/0 | 0.9536 | 0.9757 | 0.9749 | 0.9522 | 0.9166 | 0.9767 | 0.8945 | 0.8820 (10) | — | — | 0 | 5704 | 53.3 | +0.0015 [-0.000,+0.005] (10/10) | `1.0000` | `1.0000` |
| `A4_no_cons` | 10/10/0/0/0 | 0.9561 | 0.9775 | 0.9768 | 0.9564 | 0.9208 | 0.9767 | 0.8945 | 0.8820 (10) | — | — | 0 | 5597 | 53.4 | -0.0011 [-0.005,-0.000] (10/10) | `1.0000` | `1.0000` |
| `A5_no_felsenstein` | 10/10/0/0/0 | 0.9557 | 0.9775 | 0.9767 | 0.9573 | 0.9217 | 0.9767 | 0.8945 | 0.8820 (10) | — | — | 0 | 5486 | 50.4 | -0.0006 [-0.003,+0.000] (10/10) | `1.0000` | `1.0000` |
| `A6_no_refine` | 10/10/0/0/0 | 0.9551 | 0.9767 | 0.9760 | 0.9547 | 0.9185 | 0.9767 | 0.8945 | 0.8820 (10) | — | — | 0 | 5428 | 49.9 | +0.0000 [-0.004,+0.006] (10/10) | `1.0000` | `1.0000` |
| `A7_pass1_only` | 10/10/0/0/0 | 0.8449 | 0.9591 | 0.9559 | 0.8436 | 0.6864 | 0.9233 | 0.6232 | 0.5717 (10) | — | — | 36 | 739 | 56.6 | +0.1102 [+0.076,+0.143] (10/10) | `0.0137` | `0.0137` |

#### Per-Locus Pass-2 Impact Across All 10 Tier 1 Loci (`A0_full` vs `A7_pass1_only`)

| Locus | A0 Hom-F1 | A7 Hom-F1 | Δ Hom-F1 | A0 Splice-F1 | A7 Splice-F1 | A0 Exon-Tol | A7 Exon-Tol | A0 FP-FS | A7 FP-FS |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `HBB` | 0.8358 | 0.7605 | **+0.0753** | 0.3333 | 0.4167 | 0.3889 | 0.5556 | 0 | 5 |
| `HBA1` | 1.0000 | 0.9699 | **+0.0301** | 1.0000 | 0.8571 | 1.0000 | 0.8387 | 0 | 0 |
| `MB` | 0.9805 | 0.8352 | **+0.1453** | 1.0000 | 0.4000 | 1.0000 | 0.4762 | 0 | 1 |
| `CYCS` | 0.9896 | 0.8441 | **+0.1455** | 0.5714 | 0.1333 | 0.7857 | 0.4138 | 0 | 1 |
| `INS` | 0.9153 | 0.8736 | **+0.0417** | 1.0000 | 0.6000 | 1.0000 | 0.8000 | 0 | 1 |
| `SOD1` | 0.9956 | 0.8135 | **+0.1821** | 1.0000 | 0.6000 | 1.0000 | 0.6744 | 0 | 7 |
| `LYZ` | 0.9173 | 0.8519 | **+0.0654** | 0.9677 | 0.5882 | 0.9268 | 0.6364 | 0 | 0 |
| `TPI1` | 0.9792 | 0.8090 | **+0.1703** | 1.0000 | 0.7160 | 0.9796 | 0.5895 | 0 | 8 |
| `LDHA` | 0.9375 | 0.8538 | **+0.0837** | 0.9474 | 0.7586 | 0.8636 | 0.6869 | 0 | 3 |
| `ACTB` | 1.0000 | 0.8370 | **+0.1630** | 1.0000 | 0.6471 | 1.0000 | 0.5610 | 0 | 10 |

### Tier 4 Clean CDS Alignment Component Ablations (`n = 16`, vs `A0_full`)

| Tool | Status (ok/att/TO/err/skip) | e2e-Hom-F1 | e2e-NT-F1 | e2e-Cod-F1 | e2e-TC-ge2-F1 | e2e-TC-Full-F1 | Disc-F1 | Exon-Tol-F1 | Splice-F1 (spliced) | IntronFree FP | FS-F1(d2) | FP-FS | KM Med (ms) | Peak RSS (MB) | Δ vs A0_full [95% BCa CI] (n_j/n_i) | p_Holm (joint) | p_Holm (imp) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`A0_full`** | 16/16/0/0/0 | 0.8135 | 0.8254 | 0.8254 | 0.5028 | 0.5132 | 1.0000 | 1.0000 | — | 0 (0/16) | — | 0 | 2486 | 59.5 | *ref* | — | — |
| `A1_no_syn` | 16/16/0/0/0 | 0.8130 | 0.8255 | 0.8255 | 0.5039 | 0.5137 | 1.0000 | 1.0000 | — | 0 (0/16) | — | 0 | 2511 | 53.3 | +0.0005 [-0.001,+0.002] (16/16) | `1.0000` | `1.0000` |
| `A2_fixed_ctmc` | 16/16/0/0/0 | 0.8116 | 0.8250 | 0.8250 | 0.5056 | 0.5123 | 1.0000 | 1.0000 | — | 0 (0/16) | — | 0 | 2328 | 48.2 | +0.0018 [-0.015,+0.016] (16/16) | `1.0000` | `1.0000` |
| `A3_with_struct_gap` | 16/16/0/0/0 | 0.8121 | 0.8220 | 0.8220 | 0.5005 | 0.5134 | 1.0000 | 1.0000 | — | 0 (0/16) | — | 0 | 2533 | 52.5 | +0.0014 [-0.001,+0.007] (16/16) | `1.0000` | `1.0000` |
| `A4_no_cons` | 16/16/0/0/0 | 0.7917 | 0.8075 | 0.8075 | 0.4958 | 0.4901 | 1.0000 | 1.0000 | — | 0 (0/16) | — | 0 | 2358 | 49.3 | +0.0218 [+0.012,+0.035] (16/16) | `0.0034` | `0.0034` |
| `A5_no_felsenstein` | 16/16/0/0/0 | 0.8098 | 0.8199 | 0.8199 | 0.5017 | 0.5105 | 1.0000 | 1.0000 | — | 0 (0/16) | — | 0 | 1127 | 50.6 | +0.0037 [-0.001,+0.013] (16/16) | `1.0000` | `1.0000` |
| `A6_no_refine` | 16/16/0/0/0 | 0.8017 | 0.8028 | 0.8028 | 0.4927 | 0.5100 | 1.0000 | 1.0000 | — | 0 (0/16) | — | 0 | 801 | 43.3 | +0.0118 [+0.001,+0.031] (16/16) | `1.0000` | `1.0000` |
| `A7_pass1_only` | 16/16/0/0/0 | 0.8135 | 0.8254 | 0.8254 | 0.5028 | 0.5132 | 1.0000 | 1.0000 | — | 0 (0/16) | — | 0 | 2498 | 59.3 | +0.0000 [+0.000,+0.000] (16/16) | `1.0000` | `1.0000` |

**Honest Ablation Takeaways**:
- **Pass-2 Corridor Profile Refinement (`A7_pass1_only` on Tier 1, `n = 10`)**: Overwhelming, Holm-significant gain across **all `10/10` real RefSeq spliced loci** (**`+0.1102` `e2e-Hom-F1`**, 95% BCa CI `[+0.076, +0.143]`, **`p_Holm = 0.0137`**, `Splice-F1` `+0.3103`, `Exon-Tol-F1` `+0.2713`, `FP-FS` `36 → 0`), including `INS` (`+0.0417` Hom-F1, `Splice-F1` `0.6000 → 1.0000`). On clean-CDS Tier 4 (`mode=clean_cds`), `A7_pass1_only` is an intentional no-op (`0/0/16` ties).
- **PC-DW-PCT Consistency (`A4_no_cons` on Tier 4, `n = 16`)**: The sole alignment-stage component achieving Holm–Bonferroni significance on Tier 4 (**`+0.0218` `e2e-Hom-F1`**, `12/12` non-tie wins, 95% BCa CI `[+0.012, +0.035]`, **`p_Holm = 0.0034`**).
- **Iterative Refinement (`A6_no_refine`), Plan-7 Felsenstein (`A5_no_felsenstein`), EB-MAP CTMC (`A2_fixed_ctmc`), and Synonymous Channel (`A1_no_syn`)**: All four have positive mean point estimates on Tier 4 (`+0.0118`, `+0.0037`, `+0.0018`, `+0.0005` Hom-F1 respectively; `A6` 95% BCa CI `[+0.001, +0.031]`), but **do not individually reach Holm significance** at `n = 16` (`p_Holm = 1.00`, with per-family variance e.g. `A2` `+0.0777` on `twilight_4` vs `-0.0872` on `twilight_3`). On conserved Tier 1 loci (`>90%` AA ID), alignment-stage ablations differ by `< 0.0015`.
- **Opt-In Structural Gap Prior (`A3_with_struct_gap`, `--struct-gamma 0.45`)**: Enabling `gamma = 0.45` reduces mean `e2e-Hom-F1` on both Tier 4 (`-0.0014` Hom-F1, `-0.0034` NT-F1) and Tier 1 (`-0.0015` Hom-F1, `-0.0042` TC-ge2-F1), validating our out-of-sample `dev_cal` decision to ship `DEFAULT_GAMMA_STRUCT = 0.0`.

## Operating-Point ($\tau$) Precision–Recall–TC Diagnostic Frontier (Tier 4, `n = 16`)

> **Preset vs. Sweep Distinction**: CODEXA v0.3.1 ships three CLI presets (`--objective recall`: `tau = 0.06`, `w_prof = 0.18`; `--objective balanced`: `tau = 0.18`, `w_prof = 0.18`; `--objective precision`: `tau = 0.34`, `w_prof = 0.15`). Other `--mea-tau` points (`0.00, 0.04, 0.08, 0.12, 0.24, 0.50, 0.75`) are **diagnostic frontier points** showing the continuous precision–recall trade-off (`w_prof = 0.18`), not pre-selected CLI presets.

| Config | Role | n_ok | e2e-NT-Recall | e2e-NT-Prec | e2e-NT-F1 | e2e-Hom-F1 | e2e-TC-ge2-F1 | e2e-TC-Full-F1 | e2e-TC-Full (rec) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `codexa_tau_0.00` | Diagnostic `--mea-tau` sweep point | 16/16 | 0.8408 | 0.7817 | 0.8094 | 0.7924 | 0.5051 | 0.5032 | 0.4685 |
| `codexa_tau_0.04` | Diagnostic `--mea-tau` sweep point | 16/16 | 0.8455 | 0.7898 | 0.8161 | 0.8005 | 0.5110 | 0.5066 | 0.4726 |
| **`codexa_tau_0.06`** | CLI `--objective recall` (τ=0.06) | 16/16 | 0.8389 | 0.7895 | 0.8127 | 0.7986 | 0.5069 | 0.5057 | 0.4723 |
| `codexa_tau_0.08` | Diagnostic `--mea-tau` sweep point | 16/16 | 0.8373 | 0.7934 | 0.8140 | 0.8005 | 0.5039 | 0.5059 | 0.4732 |
| `codexa_tau_0.12` | Diagnostic `--mea-tau` sweep point | 16/16 | 0.8363 | 0.8020 | 0.8179 | 0.8069 | 0.5035 | 0.5128 | 0.4816 |
| **`codexa_tau_0.18`** | CLI `--objective balanced` (default, τ=0.18) | 16/16 | 0.8362 | 0.8176 | 0.8254 | 0.8135 | 0.5028 | 0.5132 | 0.4846 |
| `codexa_tau_0.24` | Diagnostic `--mea-tau` sweep point | 16/16 | 0.8317 | 0.8303 | 0.8289 | 0.8181 | 0.5017 | 0.5146 | 0.4895 |
| **`codexa_tau_0.34`** | CLI `--objective precision` (τ=0.34, w_prof=0.18 here) | 16/16 | 0.8177 | 0.8441 | 0.8273 | 0.8197 | 0.4951 | 0.5184 | 0.4999 |
| `codexa_tau_0.50` | Diagnostic `--mea-tau` sweep point | 16/16 | 0.8016 | 0.8703 | 0.8280 | 0.8234 | 0.4916 | 0.5335 | 0.5276 |
| `codexa_tau_0.75` | Diagnostic `--mea-tau` sweep point | 16/16 | 0.7793 | 0.8993 | 0.8230 | 0.8238 | 0.4939 | 0.5568 | 0.5716 |
| `aa_mafft_linsi` | Community baseline | 16/16 | 0.8354 | 0.7632 | 0.7966 | 0.7752 | 0.5027 | 0.4783 | 0.4412 |
| `aa_muscle5` | Community baseline | 16/16 | 0.8360 | 0.7641 | 0.7975 | 0.7787 | 0.4876 | 0.4815 | 0.4452 |
| `fsa` | Community baseline | 16/16 | 0.7730 | 0.8899 | 0.8152 | 0.8168 | 0.4778 | 0.5440 | 0.5532 |
| `prank_codon` | Baseline (11/16 TO at 80s 1T; 4/5 ok on PRANK-derived refs) | 5/16 | 0.9835 | 0.9802 | 0.9818 | 0.9729 | 0.9241 | 0.9202 | 0.9135 |

> **Frontier summary**: At the shipped `--objective recall` (`tau = 0.06`) and `--objective balanced` (`tau = 0.18`) presets, `codexa_v0_3_0` beats both `aa_mafft_linsi` (`0.8354 / 0.7632`) and `aa_muscle5` (`0.8360 / 0.7641`) in **both** Recall (`0.8389 / 0.8362`) and Precision (`0.7895 / 0.8176`), with `e2e-NT-F1` peaking at `0.8289` (`tau = 0.24`) and `e2e-Hom-F1` peaking at `0.8238` (`tau = 0.75`, where CODEXA simultaneously exceeds `fsa --nucprot` in Recall, Precision, NT-F1, Hom-F1, `TC-ge2-F1`, `TC-Full-F1`, and `TC-Full`).

## Honest Failure Analysis, Regressions & Known Limitations (Verified via Live GFF3 Inspection)

Every remaining weakness in frozen `v0.3.1` is documented transparently from live GFF3 and `score_v2.1` outputs:
1. **Tier 1 `HBB` Regression (`v0.3.1 0.8358` vs `v0.2 0.9395`; still > `v0.1 0.8221`)**: While v0.3 eliminated all `6` false frameshifts on `HBB` (`fpFS: 6 → 0`), lifted `Start` (`0.000 → 0.333`), and lifted `Disc-P` (`0.892 → 0.923`), live Pass-2 GFF3 inspection shows three distinct splice errors lowering `Splice-F1` (`1.0000 → 0.3333`) and `Disc-R` (`1.000 → 0.804`): (a) `Bos_taurus` (`gene 534–2235(-)`) inserts a spurious 14-bp internal exon (`1074–1087`) flanked by a spurious `U12AtAc` intron (`667–1073`); (b) `Sus_scrofa` (`gene 445–1647(-)`, `partial_5p=false`) fragments into 5 exons with tiny 3-bp (`1645–1647`), 23-bp (`1513–1535`), and 11-bp (`827–837`) exons; and (c) `Equus_caballus`, `Macaca_mulatta`, and `Pan_troglodytes` emit 2-exon `alt_start=TTG` genes that skip Intron 1 (retaining only Intron 2).
2. **Tier 5 `stress_ciliate_table6` Accuracy vs. Splicing Trade-off (`v0.3.1 0.8094` vs `v0.2 0.8877`, > `v0.1 0.6604`)**: In `v0.2.0`, CODEXA scored `Splice-F1 = 0.0000 (0/24)` and emitted `7` false frameshifts by reading straight through 18–22 bp introns as coding sequence. In `v0.3.1`, the steep Table-6 intron prior + `-6.80` U2 open cost cut `FP-FS` from `7 → 1`, raised `Disc-P` (`0.906 → 0.943`), `Exon-Tol-F1` (`0.286 → 0.353`), and `Splice-F1` (`0.0000 → 0.2051`, recovering exact 18-bp introns such as `ciliate_t1:822–839`), while over-splitting short AT-rich segments (`11` FP introns, lowering `Disc-R` `0.893 → 0.801`). Notably, on the unseen `ho_ciliate_degenerate_t6` held-out locus (19–29 bp degenerate introns), `v0.3.1` reached `0.8986` Hom-F1 / `0.9714` `Splice-F1` with `0` FP introns.
3. **Tier 5 `stress_50kb_microexon` 6-bp Micro-Exon & Long-Locus Memory/Time Cost (`0.9870` Hom-F1, `148.9 MB`, `34.5s`)**: Note that `S3` seeding remains hard-disabled above `20 kb` (`src/discovery/sketch.rs`); recovery from `0.5792` → **`0.9870`** (`Disc-P = 0.995`, `Disc-R = 0.991`, `Exon-Tol-F1 = 0.810`, `0` FP-FS) came from lifting the `25 kb → 60 kb` cluster-bridging cap, exact `aligned_block_overlap_o`, and extending the deduplicated multi-tier two-hit filter across `S1+S2A+S2B`. However, Pass-2's micro-exon scanner still skips the planted 6-bp Phase-1 micro-exon (`18187–18192`), merging Intron 1 + micro-exon + Intron 2 into a single intron (`6/18` exact introns, `6` merged FP introns, `Splice-F1 = 0.4000`), and scanning >30 kb loci increases runtime (`34.5s` on 50 kb; `TIMEOUT` at `40s` on held-out `ho_long_intron_35kb`) and Peak RSS (`148.9 MB` on 50 kb; all other **60/61** main families stay `<= 59.6 MB`).
4. **High-GC3 Spliced Exon Recall (`stress_extreme_gc3` `0.7300`; held-out `ho_gc3_high_spliced` `0.6177`)**: `v0.3.1` completely fixes global 180° strand flips on both loci (`Strand = 1.000`, `0` strand errors), recovering Exons 1–2 on `stress_extreme_gc3` (`Disc-P = 0.958`, `Splice-F1 = 0.6000`) and Exons 1 & 3 on `ho_gc3_high_spliced`, but misses Exon 3 on `stress_extreme_gc3` (`Disc-R = 0.677`) and Exon 2 on `ho_gc3_high_spliced` (`Splice-F1 = 0.0000`, `6` merged FP introns) because `coding_contrast.rs` evaluates nucleotide background with a position-homogeneous `f_obs = [pi_nt_locus; 3]` approximation under extreme GC3 bias.
5. **Tier 3 Residual Intron-Free FP Introns (`9` across `4/10` loci) & `partial_div_7` (`0.5822`)**: Intron-free FP introns dropped from `40` (`v0.1`) → `13` (`v0.2`) → **`9`** (`v0.3.1`: `fs_div_3`: 1, `fs_div_4`: 2, `viral_fs_8`: 2, `contig_frag_10`: 4), and `viral_div_9` dipped slightly (`0.6941` → `0.6165`) while `fs_mod_1` (`+0.0966`), `fs_div_3` (`+0.2090`), and `viral_fs_8` (`+0.1602`) surged.
6. **Single-Sequence (`N = 1`) Over-Extension (`scale_n1_single`, `Disc-F1 = 0.4882`)**: Without homologs (`N = 1`), intrinsic dicodon-only discovery achieves `Disc-R = 0.961` but `Disc-P = 0.327` (`15` FP introns). CODEXA is designed for comparative cohorts (`N >= 2`).
7. **Multi-Gene Operon Cluster Ranking (`ho_bact_operon_weak_sd_fs`, `0.0000`)**: When a genomic window contains multiple orthologous genes and a shorter flanking gene is 100%-identical across all taxa while the longer target gene is diverged (`69%` AA ID), `partition_orthologous_loci` ranks the higher-scoring conserved flanking gene as primary Cluster 0 (`--multi-gene` recovers all clusters into `<stem>.cluster_<k>.<ext>`).
8. **Small-Family Wall-Clock Overhead (`N <= 10`)**: Across the `59` main families with `N <= 10`, `codexa_v0_3_0` (`v0.3.1`) has a **`4.05×`** median wall-time ratio vs `codexa_v0_1_0` (min `1.49×` on `twilight_4`, max `24.94×` on `stress_50kb_microexon`; median `1.10×` vs `v0.2.0`), trading ~2–4s runtime on small families for multi-exon/stress accuracy, `59.6 MB` Peak RSS on Tiers 1–4 (`3.8×` lower than `v0.1.0`), and `15.6s / 46.8 MB` scaling at `N = 200`.

## Complete Per-Family Results (All 61 Main Families)

### Tier 1 — Real Eukaryotic Multi-Exon RefSeq Loci (`n = 10`)

| Family | N | **v0.3.1 HomF1** | v0.3.1 DiscF1 | v0.3.1 SpliceF1 | v0.3.1 ms | v0.3.1 RSS (MB) | v0.2 | v0.1 | getorf+M | MAFFT-L | FSA | aa-MAFFT *(oracle)* |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `HBB` | 6 | **0.8358** | 0.8593 | 0.3333 | 2180 | 19.6 | 0.9395 | 0.8221 | 0.3776 | 0.0000 | 0.0000 | 1.0000 |
| `HBA1` | 5 | **1.0000** | 1.0000 | 1.0000 | 2024 | 19.5 | 1.0000 | 0.9575 | 0.3637 | 0.4203 | 0.0907 | 1.0000 |
| `MB` | 6 | **0.9805** | 1.0000 | 1.0000 | 7320 | 38.3 | 0.9762 | 0.8503 | 0.3648 | **TO** | **TO** | 0.9697 |
| `CYCS` | 7 | **0.9896** | 0.9959 | 0.5714 | 1848 | 19.5 | 0.9883 | 0.9883 | 0.5169 | **TO** | **TO** | 1.0000 |
| `INS` | 5 | **0.9153** | 1.0000 | 1.0000 | 1979 | 19.5 | 0.8521 | 0.8550 | 0.4058 | 0.0000 | 0.0000 | 0.9872 |
| `SOD1` | 8 | **0.9956** | 1.0000 | 1.0000 | 7470 | 31.3 | 0.9975 | 0.9605 | 0.1520 | **TO** | **TO** | 0.9975 |
| `LYZ` | 5 | **0.9173** | 0.9568 | 0.9677 | 6772 | 34.1 | 0.8998 | 0.9051 | 0.4227 | **TO** | 0.0508 | 1.0000 |
| `TPI1` | 7 | **0.9792** | 0.9895 | 1.0000 | 5597 | 26.9 | 0.9792 | 0.9727 | 0.1874 | 0.2695 | **TO** | 1.0000 |
| `LDHA` | 6 | **0.9375** | 0.9651 | 0.9474 | 14512 | 51.2 | 0.9214 | 0.8051 | 0.1824 | **TO** | **TO** | 0.9765 |
| `ACTB` | 7 | **1.0000** | 1.0000 | 1.0000 | 8553 | 41.7 | 1.0000 | 0.9538 | 0.5196 | 0.0000 | **TO** | 1.0000 |

### Tier 2 — Bacterial Genomic Windows & UTR-Flanked mRNAs (`n = 11`)

| Family | N | **v0.3.1 HomF1** | v0.3.1 DiscF1 | v0.3.1 ms | v0.3.1 RSS (MB) | v0.2 | v0.1 | Prodigal+M | getorf+M | MAFFT-L | aa-MAFFT *(oracle)* |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `bact_recA` | 4 | **0.9720** | 0.9982 | 3219 | 34.9 | 0.9564 | 0.9585 | 0.9654 | 0.9317 | 0.0000 | 0.9654 |
| `bact_dnaK` | 5 | **0.9557** | 1.0000 | 6467 | 33.7 | 0.9815 | 0.9668 | 0.9540 | 0.9499 | 0.7146 | 0.9540 |
| `bact_atpD` | 4 | **0.9813** | 1.0000 | 5291 | 54.6 | 0.8619 | 0.9939 | 0.9914 | 0.9619 | 0.0000 | 0.9914 |
| `bact_gyrB` | 5 | **0.9558** | 0.9972 | 18262 | 59.6 | 0.9574 | 0.9736 | 0.9644 | 0.9591 | 0.0000 | 0.9742 |
| `bact_trxA` | 4 | **1.0000** | 1.0000 | 920 | 20.0 | 1.0000 | 0.9797 | 1.0000 | 0.6719 | 0.3309 | 1.0000 |
| `mrna_HBB` | 4 | **1.0000** | 1.0000 | 1074 | 20.0 | 1.0000 | 1.0000 | *skip* | 1.0000 | 0.8184 | 1.0000 |
| `mrna_HBA1` | 4 | **1.0000** | 1.0000 | 657 | 20.0 | 1.0000 | 1.0000 | *skip* | 1.0000 | 0.8509 | 1.0000 |
| `mrna_SOD1` | 6 | **0.9828** | 1.0000 | 1546 | 20.0 | 0.9931 | 0.9957 | *skip* | 0.9832 | 0.6629 | 0.9832 |
| `mrna_CYCS` | 7 | **1.0000** | 1.0000 | 1667 | 20.0 | 1.0000 | 1.0000 | *skip* | 1.0000 | 0.1881 | 1.0000 |
| `mrna_LYZ` | 6 | **0.9957** | 1.0000 | 1377 | 20.0 | 1.0000 | 1.0000 | *skip* | 1.0000 | 0.4445 | 1.0000 |
| `mrna_MB` | 7 | **1.0000** | 1.0000 | 1218 | 20.0 | 1.0000 | 1.0000 | *skip* | 1.0000 | 0.5578 | 1.0000 |

### Tier 3 — Frameshift, Partial-Contig, Viral & Mixed-Strand Loci (`n = 10`, Intron-Free)

| Family | N | **v0.3.1 HomF1** | v0.3.1 DiscF1 | v0.3.1 FS-F1(d2) | v0.3.1 FP-Intr | v0.3.1 ms | v0.2 | v0.1 | Prodigal+M | getorf+M | MAFFT-L | FSA |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `fs_mod_1` | 8 | **0.8408** | 0.9999 | 0.8333 | 0 | 2516 | 0.7442 | 0.8517 | 0.3097 | 0.5410 | 0.6022 | 0.1949 |
| `fs_mod_2` | 8 | **0.8733** | 0.9761 | 1.0000 | 0 | 3968 | 0.8533 | 0.8596 | 0.3515 | 0.4374 | 0.0000 | 0.0820 |
| `fs_div_3` | 8 | **0.8118** | 0.9915 | 0.6667 | 1 | 2702 | 0.6028 | 0.5633 | 0.3987 | 0.4966 | 0.6506 | 0.3963 |
| `fs_div_4` | 10 | **0.6662** | 0.8397 | 0.5000 | 2 | 3651 | 0.7043 | 0.5367 | 0.4942 | 0.5845 | 0.6582 | 0.3479 |
| `partial_fs_5` | 8 | **0.9186** | 1.0000 | 1.0000 | 0 | 1994 | 0.9078 | 0.9164 | 0.8702 | 0.7130 | 0.0000 | 0.3071 |
| `partial_fs_6` | 8 | **0.7242** | 0.8084 | 1.0000 | 0 | 2465 | 0.7242 | 0.8059 | 0.5891 | 0.6329 | 0.6961 | 0.1806 |
| `partial_div_7` | 10 | **0.5822** | 0.6670 | 0.0000 | 0 | 1185 | 0.5817 | 0.5821 | 0.4135 | 0.6348 | 0.8800 | 0.7503 |
| `viral_fs_8` | 8 | **0.8680** | 0.9826 | 0.7143 | 2 | 2889 | 0.7078 | 0.6886 | 0.5180 | 0.5867 | 0.7152 | 0.2070 |
| `viral_div_9` | 8 | **0.6165** | 0.7870 | 0.8000 | 0 | 1919 | 0.6941 | 0.6620 | 0.5823 | 0.5803 | 0.0000 | 0.1220 |
| `contig_frag_10` | 10 | **0.6846** | 0.8356 | 0.7500 | 4 | 3169 | 0.6651 | 0.6884 | 0.5694 | 0.5073 | 0.6185 | 0.2252 |

### Tier 4 — Clean Trimmed CDSs (`n = 16`)

| Family | N | **v0.3.1 HomF1** | v0.3.1 DiscF1 | v0.3.1 ms | v0.3.1 RSS (MB) | v0.3.1-Prec | v0.2 | v0.1 | FSA | PRANK | aa-MAFFT | aa-MUSCLE5 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `twilight_1` | 10 | **0.7580** | 1.0000 | 3434 | 30.1 | 0.7804 | 0.7656 | 0.7939 | 0.7774 | **TO** | 0.6975 | 0.7013 |
| `twilight_2` | 8 | **0.6763** | 1.0000 | 2984 | 31.8 | 0.6696 | 0.6694 | 0.6661 | 0.6859 | **TO** | 0.5950 | 0.6558 |
| `twilight_3` | 10 | **0.6072** | 1.0000 | 2149 | 22.7 | 0.6167 | 0.6075 | 0.6761 | 0.5634 | **TO** | 0.6217 | 0.6207 |
| `twilight_4` | 8 | **0.7100** | 1.0000 | 3231 | 30.0 | 0.6804 | 0.7204 | 0.6454 | 0.6394 | **TO** | 0.5964 | 0.5777 |
| `twilight_5` | 10 | **0.6763** | 1.0000 | 5811 | 53.7 | 0.7138 | 0.6980 | 0.7174 | 0.7079 | **TO** | 0.5182 | 0.5681 |
| `moderate_1` | 8 | **0.8633** | 1.0000 | 1991 | 23.8 | 0.8608 | 0.8671 | 0.8488 | 0.8601 | **TO** | 0.8276 | 0.8334 |
| `moderate_2` | 10 | **0.7913** | 1.0000 | 2905 | 24.2 | 0.8115 | 0.7960 | 0.8225 | 0.8464 | **TO** | 0.7764 | 0.7805 |
| `moderate_3` | 8 | **0.7620** | 1.0000 | 1720 | 20.5 | 0.7652 | 0.7489 | 0.7875 | 0.7980 | **TO** | 0.6984 | 0.7206 |
| `moderate_4` | 10 | **0.6950** | 1.0000 | 3304 | 26.0 | 0.7052 | 0.6888 | 0.7157 | 0.6867 | **TO** | 0.6358 | 0.6424 |
| `repeat_oa_1` | 8 | **0.8290** | 1.0000 | 2567 | 27.5 | 0.8565 | 0.8338 | 0.8525 | 0.8883 | **TO** | 0.7869 | 0.7921 |
| `repeat_oa_2` | 8 | **0.7824** | 1.0000 | 2596 | 26.4 | 0.7863 | 0.7820 | 0.7844 | 0.7706 | **TO** | 0.7742 | 0.7478 |
| `repeat_oa_3` | 10 | **0.8795** | 1.0000 | 2947 | 23.6 | 0.8869 | 0.8858 | 0.8831 | 0.8691 | 0.8922 | 0.8427 | 0.8407 |
| `real_HBB` | 4 | **1.0000** | 1.0000 | 378 | 20.5 | 1.0000 | 1.0000 | 0.9932 | 0.9966 | 0.9831 | 1.0000 | 0.9932 |
| `real_SOD1` | 6 | **0.9856** | 1.0000 | 594 | 20.5 | 0.9856 | 0.9856 | 0.9912 | 0.9875 | 0.9894 | 0.9856 | 0.9856 |
| `real_CYCS` | 4 | **1.0000** | 1.0000 | 366 | 20.6 | 1.0000 | 1.0000 | 1.0000 | 0.9953 | 1.0000 | 1.0000 | 1.0000 |
| `real_LYZ` | 5 | **1.0000** | 1.0000 | 453 | 20.6 | 1.0000 | 1.0000 | 1.0000 | 0.9966 | 1.0000 | 1.0000 | 1.0000 |

### Tier 5 — Adversarial Biological Stress & Large-N Scaling (`n = 14`)

| Family | N | **v0.3.1 HomF1** | v0.3.1 DiscF1 | v0.3.1 SpliceF1 | v0.3.1 ms | v0.3.1 RSS (MB) | v0.2 | v0.1 | Prodigal+M | getorf+M | MAFFT-L | aa-MAFFT *(oracle)* |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `stress_50kb_microexon` | 6 | **0.9870** | 0.9929 | 0.4000 | 34519 | 148.9 | 0.5792 | 0.9643 | *skip* | 0.4423 | **TO** | 0.9969 |
| `stress_u12_atac` | 6 | **0.9928** | 1.0000 | 1.0000 | 6364 | 32.2 | 0.7358 | 0.8442 | *skip* | 0.4402 | 0.2026 | 0.9928 |
| `stress_ciliate_table6` | 6 | **0.8094** | 0.8665 | 0.2051 | 2541 | 20.7 | 0.8877 | 0.6604 | *skip* | 0.2054 | 0.5070 | 0.9969 |
| `stress_mtdna_table2` | 6 | **0.9962** | 1.0000 | — | 3096 | 26.1 | 0.9924 | 0.9962 | 0.6149 | 0.9711 | 0.5297 | 0.9962 |
| `stress_extreme_gc3` | 6 | **0.7300** | 0.7935 | 0.6000 | 3872 | 22.3 | 0.0000 | 0.4157 | *skip* | 0.4191 | 0.2624 | 1.0000 |
| `stress_znf_repeats` | 6 | **0.9982** | 1.0000 | 1.0000 | 9369 | 41.2 | 0.9982 | 0.9982 | *skip* | 0.6552 | 0.3436 | 0.9982 |
| `stress_bacterial_operon` | 6 | **1.0000** | 1.0000 | — | 2322 | 20.5 | 0.9717 | 1.0000 | 0.9918 | 0.9570 | 0.3506 | 1.0000 |
| `stress_tandem_paralog` | 6 | **1.0000** | 1.0000 | 1.0000 | 6430 | 29.0 | 0.7358 | 0.9949 | *skip* | 0.4410 | **TO** | 1.0000 |
| `stress_viral_positive_sel` | 6 | **0.9933** | 1.0000 | — | 1052 | 23.1 | 0.0000 | 0.0000 | 0.9057 | 0.9057 | 0.4904 | 0.9933 |
| `stress_fs_4class` | 6 | **0.9979** | 0.9998 | 1.0000 | 4536 | 24.1 | 0.9952 | 0.9929 | *skip* | 0.3904 | 0.3849 | *skip* |
| `scale_n1_single` | 1 | **N/A (Disc 0.4882)** | 0.4882 | 0.0000 | 104 | 20.5 | N/A (Disc 0.4882) | N/A (Disc 0.4756) | *skip* | N/A (Disc 0.4082) | N/A (Disc 0.2707) | *skip* |
| `scale_n2_pair` | 2 | **0.8016** | 0.8345 | 0.5000 | 2215 | 20.5 | 0.8016 | 0.6121 | *skip* | 0.4360 | 0.2647 | 0.9068 |
| `scale_n100_cds` | 100 | **0.9959** | 1.0000 | — | 7301 | 42.8 | 0.9974 | 0.9974 | 0.9333 | 0.9974 | 0.9861 | 0.9974 |
| `scale_n200_cds` | 200 | **0.9955** | 1.0000 | — | 15609 | 46.8 | 0.9971 | **TO** | 0.8922 | 0.9981 | 0.9892 | 0.9981 |

