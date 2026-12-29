# CODEXA 4-Tier Benchmark Report

Comprehensive head-to-head evaluation of **CODEXA v0.1.0** against **MAFFT v7.505** (`--auto` and `L-INS-i`), **MUSCLE v5.2**, **MUSCLE v3.8.1551**, **Prodigal V2.6.3** pipelines (on bacterial genomic windows), and **AA-translated back-translation** baselines (on clean trimmed CDSs) across **47 protein-coding gene families** in 4 tiers.

## Methodology & Environment

- **Tools & exact versions**:
  - `CODEXA 0.1.0` (multi-threaded Rust release build, `--mode auto`, default parameters)
  - `MAFFT v7.505 (2022/Apr/10)` (`--auto` and `--localpair --maxiterate 1000` / L-INS-i)
  - `MUSCLE 5.2.linux64` (`muscle -align`)
  - `MUSCLE v3.8.1551` (`muscle3 -in ... -out ...`)
  - `Prodigal V2.6.3: February, 2016` (used for `prodigal+mafft_linsi` and `prodigal+muscle5` on Tier 2 bacterial genomic loci; `-p meta` for windows `< 20 kb`, `-p single` otherwise, selecting longest predicted ORF)
  - `PRANK v.170427` (`-protein`, neutral independent reference aligner for real RefSeq loci lacking simulation ground truth)
- **Hardware & timeout policy**: 4-vCPU Linux VM. Single-threaded raw baselines (`mafft_auto`, `mafft_linsi`, `muscle3`) ran in a 3-worker pool on 4 cores (zero core contention), while multi-threaded `CODEXA` and `muscle5` ran solo on all 4 cores. Per-competitor timeout was `30s` with process-group `SIGKILL` cleanup (`CODEXA` timeout `120s`, never triggered). Timed-out runs are excluded from tool mean accuracy/runtime averages and reported explicitly alongside completion counts (`n/N`). Paired one-sided Wilcoxon signed-rank tests (`H1: CODEXA > competitor`, tie-corrected normal approximation) operate strictly on jointly completed family pairs.
- **Calibration hygiene**: CODEXA parameters were verified on a disjoint 6-family `benchmarks/dev_cal/` set (default flags, no `--no-revcomp`: CODEXA `SP-F1=0.8162 / TC=0.4818` vs `aa_mafft_linsi` `0.7668 / 0.4650` and `aa_muscle5` `0.7722 / 0.4395`, winning `6/6` families). None of the 47 evaluation families were used for parameter fitting.
- **Metrics**:
  - **SP-F1**: Sum-of-Pairs harmonic mean of residue/nucleotide-pair sensitivity and precision.
  - **TC**: Total Column score (fraction of reference multi-sequence columns recovered identically).
  - **Frame Preservation (`Fr`)**: Fraction of gap runs with `gap_len % 3 == 0` (and length mod 3 check).
  - **Coding Discovery F1 (`DiscF1`)**: Nucleotide-level F1 against true annotated/simulated CDS intervals (1-based original strand coordinates). Raw aligners keep the full input sequence (`+` strand).
  - **Exon F1 (`ExF1`)**: Exact exon boundary F1 (allowing 3-bp terminal stop codon convention difference at outer gene end).

## Overall Summary (All 47 Families)

| Tool | Completed | Timeouts | Mean SP-F1 | Mean TC | Frame Pres. | Mean ms | Wilcoxon p (SP-F1) | Wilcoxon p (TC) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **CODEXA** | 47/47 | 0 | 0.8975 | 0.7120 | 1.000 | 1005 | — | — |
| **mafft_auto** | 44/47 | 3 | 0.6326 | 0.2418 | 0.471 | 3352 | `3.85e-08` | `5.34e-08` |
| **mafft_linsi** | 41/47 | 6 | 0.6322 | 0.2591 | 0.490 | 3261 | `1.54e-07` | `1.77e-07` |
| **muscle5** | 40/47 | 7 | 0.6324 | 0.2558 | 0.366 | 3846 | `1.47e-07` | `1.64e-07` |
| **muscle3** | 40/47 | 7 | 0.6113 | 0.2549 | 0.439 | 2473 | `1.36e-07` | `2.52e-07` |

## Tier 1 — Real Eukaryotic Multi-Exon Genomic Loci (n = 10)

| Tool | Completed | TO | SP-F1 | TC | Fr | DiscF1 | ExF1 | Strand | Mean ms | p (SP-F1) | p (TC) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **CODEXA** | 10/10 | 0 | 0.9866 | 0.9546 | 1.000 | 0.9511 | 0.7833 | 1.000 | 1627 | — | — |
| **mafft_auto** | 7/10 | 3 | 0.6857 | 0.2577 | 0.251 | 0.2895 | 0.0000 | 0.404 | 8135 | `2.60e-02` | `2.92e-02` |
| **mafft_linsi** | 4/10 | 6 | 0.7367 | 0.4462 | 0.264 | 0.3572 | 0.0000 | 0.257 | 7923 | `1.00e+00` | `1.00e+00` |
| **muscle5** | 3/10 | 7 | 0.7736 | 0.5253 | 0.197 | 0.3390 | 0.0000 | 0.200 | 7701 | `1.00e+00` | `1.00e+00` |
| **muscle3** | 3/10 | 7 | 0.7752 | 0.5253 | 0.234 | 0.3390 | 0.0000 | 0.200 | 3794 | `1.00e+00` | `1.00e+00` |

> Note: On Tier 1, single-pass `Wilcoxon p` values for `mafft_linsi` (`n=4`), `muscle3` (`n=3`), and `muscle5` (`n=3`) return `1.00e+00` purely because the normal-approximation test requires `n >= 5` jointly completed families — those competitors timed out (>30s) on `6/10` to `7/10` real multi-kb eukaryotic loci where CODEXA succeeded in a mean of `1.63s`.

## Tier 2 — Real Bacterial Genomic Windows & UTR-Flanked Vertebrate mRNAs (n = 11)

| Tool | Completed | TO | SP-F1 | TC | Fr | DiscF1 | ExF1 | Strand | Mean ms | p (SP-F1) | p (TC) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **CODEXA** | 11/11 | 0 | 0.9941 | 0.9833 | 1.000 | 0.9988 | 0.9364 | 1.000 | 789 | — | — |
| **prodigal+mafft_linsi** | 5/5 | 0 | 0.7829 | 0.7619 | 1.000 | 0.8450 | 0.8100 | 0.900 | 634 | `2.95e-02` | `5.28e-02` |
| **prodigal+muscle5** | 5/5 | 0 | 0.7824 | 0.7582 | 1.000 | 0.8450 | 0.8100 | 0.900 | 572 | `2.95e-02` | `2.95e-02` |
| **mafft_auto** | 11/11 | 0 | 0.5943 | 0.0868 | 0.387 | 0.6612 | 0.0000 | 0.606 | 2582 | `1.93e-03` | `1.84e-03` |
| **mafft_linsi** | 11/11 | 0 | 0.5885 | 0.0869 | 0.392 | 0.6612 | 0.0000 | 0.606 | 3663 | `1.93e-03` | `1.84e-03` |
| **muscle5** | 11/11 | 0 | 0.5937 | 0.0880 | 0.232 | 0.6612 | 0.0000 | 0.606 | 6497 | `1.93e-03` | `2.44e-03` |
| **muscle3** | 11/11 | 0 | 0.5915 | 0.0879 | 0.327 | 0.6612 | 0.0000 | 0.606 | 4159 | `1.93e-03` | `1.89e-03` |

### Bacterial Tier 2 Subset (n = 5, NCBI Table 11)

| Family | CODEXA F1/TC (DiscF1) | Prodigal+MAFFT-L F1/TC (DiscF1) | Prodigal+MUSCLE5 F1/TC | MAFFT-L F1/TC | MUSCLE5 F1/TC |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `bact_recA` | 0.9761/0.9377 (0.9982) | 0.9742/0.9405 (1.0000) | 0.9716/0.9320 | 0.9559/0.9112 | 0.9693/0.9396 |
| `bact_dnaK` | 0.9805/0.9442 (1.0000) | 0.9644/0.9302 (1.0000) | 0.9691/0.9380 | 0.4143/0.0031 | 0.4115/0.0021 |
| `bact_atpD` | 0.9971/0.9913 (1.0000) | 0.9935/0.9870 (1.0000) | 0.9909/0.9826 | 0.5410/0.0000 | 0.5293/0.0000 |
| `bact_gyrB` | 0.9833/0.9556 (0.9993) | 0.9825/0.9519 (0.9948) | 0.9806/0.9383 | 0.5268/0.0000 | 0.5727/0.0025 |
| `bact_trxA` | 1.0000/1.0000 (0.9897) | 0.0000/0.0000 (0.2302) | 0.0000/0.0000 | 0.5397/0.0398 | 0.5388/0.0214 |

> CODEXA outperforms `prodigal+mafft_linsi` and `prodigal+muscle5` on **all 5/5** bacterial loci on SP-F1 (on `bact_trxA`, single-genome Prodigal selected a longer neighboring ORF, scoring `0.0000`, whereas CODEXA's comparative homology selected `trxA` at `1.0000/1.0000`).

## Tier 3 — Frameshift, Partial-Contig, Flanked & Mixed-Strand Loci (n = 10)

| Tool | Completed | TO | SP-F1 | TC | Fr | DiscF1 | ExF1 | Strand | Mean ms | p (SP-F1) | p (TC) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **CODEXA** | 10/10 | 0 | 0.8085 | 0.4957 | 1.000 | 0.8572 | 0.2615 | 1.000 | 622 | — | — |
| **mafft_auto** | 10/10 | 0 | 0.4972 | 0.0713 | 0.441 | 0.8551 | 0.2000 | 0.640 | 2490 | `9.53e-03` | `5.41e-03` |
| **mafft_linsi** | 10/10 | 0 | 0.4972 | 0.0713 | 0.441 | 0.8551 | 0.2000 | 0.640 | 2481 | `9.53e-03` | `5.41e-03` |
| **muscle5** | 10/10 | 0 | 0.4913 | 0.0585 | 0.320 | 0.8551 | 0.2000 | 0.640 | 2612 | `9.53e-03` | `4.02e-03` |
| **muscle3** | 10/10 | 0 | 0.4910 | 0.0691 | 0.396 | 0.8551 | 0.2000 | 0.640 | 1853 | `9.53e-03` | `5.41e-03` |

## Tier 4 — Pure Clean Trimmed CDSs (incl. AA-Translated Baselines, n = 16)

| Tool | Completed | TO | SP-F1 | TC | Fr | Mean ms | p (SP-F1) | p (TC) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **CODEXA** | 16/16 | 0 | 0.8310 | 0.5091 | 1.000 | 1004 | — | — |
| **aa_mafft_linsi** | 16/16 | 0 | 0.7979 | 0.5063 | 1.000 | 528 | `8.48e-04` | `3.77e-01` |
| **aa_muscle5** | 16/16 | 0 | 0.7975 | 0.4866 | 1.000 | 256 | `1.05e-03` | `8.73e-03` |
| **mafft_auto** | 16/16 | 0 | 0.7204 | 0.4480 | 0.645 | 2328 | `2.41e-04` | `5.49e-04` |
| **mafft_linsi** | 16/16 | 0 | 0.7204 | 0.4480 | 0.645 | 2307 | `2.41e-04` | `5.49e-04` |
| **muscle5** | 16/16 | 0 | 0.7207 | 0.4440 | 0.518 | 2071 | `2.41e-04` | `3.63e-04` |
| **muscle3** | 16/16 | 0 | 0.6695 | 0.4351 | 0.580 | 1453 | `2.41e-04` | `5.49e-04` |

## Per-Family Results (All 47 Families)

### Tier 1 Breakdown

| Family | n | CODEXA F1 | CODEXA TC | DiscF1 | ExF1 | Fr | ms | MAFFT-auto | MAFFT-L | MUSCLE5 | MUSCLE3 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `HBB` | 6 | 1.0000 | 1.0000 | 0.847 | 0.579 | 1.00 | 824 | 0.997 | 0.997 | 0.997 | 0.997 |
| `HBA1` | 5 | 1.0000 | 1.0000 | 0.973 | 0.750 | 1.00 | 318 | 0.444 | 0.444 | 0.426 | 0.437 |
| `MB` | 6 | 0.9883 | 0.9502 | 0.928 | 0.750 | 1.00 | 2229 | TO | TO | TO | TO |
| `CYCS` | 7 | 0.9982 | 0.9937 | 0.995 | 0.714 | 1.00 | 925 | 0.598 | TO | TO | TO |
| `INS` | 5 | 0.9135 | 0.7727 | 0.989 | 0.900 | 1.00 | 417 | 0.926 | 0.930 | 0.898 | 0.892 |
| `SOD1` | 8 | 0.9856 | 0.9394 | 0.983 | 0.875 | 1.00 | 2331 | TO | TO | TO | TO |
| `LYZ` | 5 | 0.9936 | 0.9707 | 0.931 | 0.636 | 1.00 | 1430 | 0.749 | TO | TO | TO |
| `TPI1` | 7 | 1.0000 | 1.0000 | 0.986 | 0.959 | 1.00 | 1978 | 0.559 | TO | TO | TO |
| `LDHA` | 6 | 0.9873 | 0.9224 | 0.903 | 0.752 | 1.00 | 2128 | TO | TO | TO | TO |
| `ACTB` | 7 | 0.9996 | 0.9973 | 0.977 | 0.917 | 1.00 | 3691 | 0.527 | 0.576 | TO | TO |

### Tier 2 Breakdown

| Family | n | CODEXA F1 | CODEXA TC | DiscF1 | ExF1 | Fr | ms | MAFFT-auto | MAFFT-L | MUSCLE5 | MUSCLE3 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `bact_recA` | 4 | 0.9761 | 0.9377 | 0.998 | 0.750 | 1.00 | 416 | 0.956 | 0.956 | 0.969 | 0.963 |
| `bact_dnaK` | 5 | 0.9805 | 0.9442 | 1.000 | 1.000 | 1.00 | 1626 | 0.427 | 0.414 | 0.411 | 0.422 |
| `bact_atpD` | 4 | 0.9971 | 0.9913 | 1.000 | 1.000 | 1.00 | 670 | 0.541 | 0.541 | 0.529 | 0.505 |
| `bact_gyrB` | 5 | 0.9833 | 0.9556 | 0.999 | 0.800 | 1.00 | 3950 | 0.578 | 0.527 | 0.573 | 0.550 |
| `bact_trxA` | 4 | 1.0000 | 1.0000 | 0.990 | 0.750 | 1.00 | 115 | 0.540 | 0.540 | 0.539 | 0.537 |
| `mrna_HBB` | 4 | 1.0000 | 1.0000 | 1.000 | 1.000 | 1.00 | 167 | 0.524 | 0.524 | 0.529 | 0.530 |
| `mrna_HBA1` | 4 | 1.0000 | 1.0000 | 1.000 | 1.000 | 1.00 | 166 | 0.515 | 0.515 | 0.526 | 0.544 |
| `mrna_SOD1` | 6 | 0.9978 | 0.9870 | 1.000 | 1.000 | 1.00 | 316 | 0.491 | 0.491 | 0.479 | 0.510 |
| `mrna_CYCS` | 7 | 1.0000 | 1.0000 | 1.000 | 1.000 | 1.00 | 469 | 0.685 | 0.685 | 0.685 | 0.685 |
| `mrna_LYZ` | 6 | 1.0000 | 1.0000 | 1.000 | 1.000 | 1.00 | 366 | 0.636 | 0.636 | 0.635 | 0.635 |
| `mrna_MB` | 7 | 1.0000 | 1.0000 | 1.000 | 1.000 | 1.00 | 420 | 0.645 | 0.645 | 0.656 | 0.626 |

### Tier 3 Breakdown

| Family | n | AA ID | CODEXA F1 | CODEXA TC | DiscF1 | Fr | ms | MAFFT-auto (Fr) | MAFFT-L (Fr) | MUSCLE5 (Fr) | MUSCLE3 (Fr) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `fs_mod_1` | 8 | 50% | 0.9046 | 0.6733 | 0.997 | 1.00 | 574 | 0.397 (0.42) | 0.397 (0.42) | 0.382 (0.29) | 0.374 (0.35) |
| `fs_mod_2` | 8 | 48% | 0.9091 | 0.7106 | 0.971 | 1.00 | 771 | 0.431 (0.32) | 0.431 (0.32) | 0.444 (0.33) | 0.434 (0.33) |
| `fs_div_3` | 8 | 35% | 0.6325 | 0.2227 | 0.757 | 1.00 | 369 | 0.672 (0.44) | 0.672 (0.44) | 0.683 (0.15) | 0.683 (0.28) |
| `fs_div_4` | 10 | 38% | 0.6519 | 0.3065 | 0.716 | 1.00 | 571 | 0.597 (0.39) | 0.597 (0.39) | 0.567 (0.24) | 0.574 (0.36) |
| `partial_fs_5` | 8 | 48% | 0.9382 | 0.8108 | 1.000 | 1.00 | 725 | 0.405 (0.58) | 0.405 (0.58) | 0.405 (0.46) | 0.407 (0.38) |
| `partial_fs_6` | 8 | 42% | 0.9082 | 0.5685 | 0.964 | 1.00 | 1073 | 0.359 (0.38) | 0.359 (0.38) | 0.356 (0.28) | 0.324 (0.31) |
| `partial_div_7` | 10 | 39% | 0.6771 | 0.3684 | 0.668 | 1.00 | 270 | 0.917 (0.81) | 0.917 (0.81) | 0.867 (0.57) | 0.916 (0.87) |
| `viral_fs_8` | 8 | 52% | 0.7848 | 0.4871 | 0.783 | 1.00 | 422 | 0.449 (0.39) | 0.449 (0.39) | 0.412 (0.31) | 0.443 (0.35) |
| `viral_div_9` | 8 | 41% | 0.8421 | 0.4149 | 0.852 | 1.00 | 521 | 0.344 (0.34) | 0.344 (0.34) | 0.389 (0.22) | 0.357 (0.39) |
| `contig_frag_10` | 10 | 45% | 0.8363 | 0.3946 | 0.864 | 1.00 | 928 | 0.402 (0.35) | 0.402 (0.35) | 0.408 (0.36) | 0.397 (0.34) |

### Tier 4 Breakdown

| Family | n | AA ID | CODEXA F1/TC | AA-MAFFT-L F1/TC | AA-MUSCLE5 F1/TC | NT-MAFFT-auto | NT-MAFFT-L | NT-MUSCLE5 | NT-MUSCLE3 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `twilight_1` | 10 | 28% | 0.7752/0.2225 | 0.7057/0.2450 | 0.7033/0.2050 | 0.6072 | 0.6072 | 0.5452 | 0.4356 |
| `twilight_2` | 8 | 27% | 0.6109/0.1393 | 0.5589/0.1421 | 0.6121/0.1858 | 0.3760 | 0.3760 | 0.3598 | 0.1833 |
| `twilight_3` | 10 | 22% | 0.6784/0.1794 | 0.6306/0.1756 | 0.5948/0.0763 | 0.2971 | 0.2971 | 0.3442 | 0.2357 |
| `twilight_4` | 8 | 23% | 0.6345/0.2022 | 0.5982/0.1966 | 0.5703/0.1798 | 0.4523 | 0.4523 | 0.3924 | 0.2096 |
| `twilight_5` | 10 | 23% | 0.6244/0.1416 | 0.4992/0.1150 | 0.5306/0.1292 | 0.4171 | 0.4171 | 0.4088 | 0.3488 |
| `moderate_1` | 8 | 39% | 0.8851/0.5428 | 0.8688/0.5592 | 0.8734/0.5493 | 0.7720 | 0.7720 | 0.7962 | 0.8136 |
| `moderate_2` | 10 | 32% | 0.8715/0.3839 | 0.8457/0.3869 | 0.8455/0.3601 | 0.8250 | 0.8250 | 0.8254 | 0.8136 |
| `moderate_3` | 8 | 35% | 0.8424/0.5119 | 0.7990/0.4643 | 0.7875/0.4325 | 0.7294 | 0.7294 | 0.7626 | 0.7201 |
| `moderate_4` | 10 | 26% | 0.7320/0.2500 | 0.7017/0.2725 | 0.7043/0.2275 | 0.6571 | 0.6571 | 0.6572 | 0.5257 |
| `repeat_oa_1` | 8 | 51% | 0.8952/0.5333 | 0.8567/0.5362 | 0.8584/0.5304 | 0.8575 | 0.8575 | 0.8502 | 0.8455 |
| `repeat_oa_2` | 8 | 43% | 0.8363/0.4725 | 0.8209/0.4753 | 0.8016/0.4093 | 0.7247 | 0.7247 | 0.7710 | 0.7713 |
| `repeat_oa_3` | 10 | 53% | 0.9178/0.5857 | 0.8883/0.5576 | 0.8883/0.5327 | 0.8880 | 0.8880 | 0.8789 | 0.8895 |
| `real_HBB` | 4 | real | 0.9966/0.9932 | 1.0000/1.0000 | 0.9966/0.9932 | 0.9511 | 0.9511 | 0.9590 | 0.9488 |
| `real_SOD1` | 6 | real | 0.9958/0.9870 | 0.9932/0.9740 | 0.9932/0.9740 | 0.9799 | 0.9799 | 0.9893 | 0.9792 |
| `real_CYCS` | 4 | real | 1.0000/1.0000 | 1.0000/1.0000 | 1.0000/1.0000 | 0.9953 | 0.9953 | 0.9953 | 0.9953 |
| `real_LYZ` | 5 | real | 1.0000/1.0000 | 1.0000/1.0000 | 1.0000/1.0000 | 0.9966 | 0.9966 | 0.9957 | 0.9966 |

