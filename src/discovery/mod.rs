pub mod coding_contrast;
pub mod profile_refine;
pub mod sketch;
pub mod spliced_viterbi;

use rayon::prelude::*;

use crate::discovery::coding_contrast::CodingContrastEngine;
use crate::discovery::profile_refine::{refine_genes_pass2_v2, Pass2Config};
use crate::discovery::sketch::{
    build_homology_field_v2, canonical_order, synchronize_strands, HomologyField, OrientedSeq,
    OrthologCluster,
};
use crate::discovery::spliced_viterbi::{
    check_clean_cds_cohort, decode_gene_pass1_v2, extract_clean_cds, Pass1Params,
};
use crate::genetic_code::{reverse_complement, DiscoveredGene, GeneticCode, Strand};
use crate::io::FastaRecord;
use crate::models::codon_ctmc::DualEvolutionModel;
use crate::models::signals::{CodingPotential, SpliceSignals};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DiscoveryMode {
    Auto,
    Genomic,
    Transcript,
    CleanCds,
}

/// Legacy v0.1 discovery configuration preserved for API compatibility.
#[derive(Clone, Debug)]
pub struct DiscoveryConfig {
    pub mode: DiscoveryMode,
    pub allow_frameshifts: bool,
    pub allow_splicing: bool,
    pub min_intron_len: usize,
    pub force_plus_strand: bool,
}

impl Default for DiscoveryConfig {
    fn default() -> Self {
        Self {
            mode: DiscoveryMode::Auto,
            allow_frameshifts: true,
            allow_splicing: true,
            min_intron_len: 30,
            force_plus_strand: false,
        }
    }
}

/// Canonical CODEXA v0.3 comparative gene discovery configuration.
#[derive(Clone, Debug)]
pub struct DiscoveryConfigV2 {
    pub mode: DiscoveryMode,
    pub allow_frameshifts: bool,
    /// When true (`--force-frameshifts`), allows frameshifts even for `N == 1` single sequences.
    pub force_frameshifts: bool,
    pub allow_splicing: bool,
    pub allow_u12: bool,
    /// Optional explicit minimum intron length override (`None` = table-adaptive default).
    pub min_intron_len: Option<usize>,
    pub force_plus_strand: bool,
    /// Emit all orthologous gene clusters when genomic contigs contain multiple genes.
    pub multi_gene: bool,
    /// Pass-2 corridor half-width in profile columns (default 32).
    pub corridor_width: usize,
    /// Maximum candidate genes tracked per sequence during Stage 2.0 locus partitioning.
    pub max_genes_per_seq: usize,
    /// Ablation toggle: skip Pass-2 corridor profile refinement (`--discovery-pass1-only`).
    pub pass1_only: bool,
}

impl Default for DiscoveryConfigV2 {
    fn default() -> Self {
        Self {
            mode: DiscoveryMode::Auto,
            allow_frameshifts: true,
            force_frameshifts: false,
            allow_splicing: true,
            allow_u12: true,
            min_intron_len: None,
            force_plus_strand: false,
            multi_gene: false,
            corridor_width: 32,
            max_genes_per_seq: 4,
            pass1_only: false,
        }
    }
}

impl DiscoveryConfigV2 {
    pub fn from_v1(cfg: &DiscoveryConfig, gcode: &GeneticCode) -> Self {
        let min_intron_len = if cfg.min_intron_len == 0
            || (cfg.min_intron_len == 30 && gcode.default_min_intron() != 30)
        {
            None
        } else {
            Some(cfg.min_intron_len)
        };
        Self {
            mode: cfg.mode,
            allow_frameshifts: cfg.allow_frameshifts,
            force_frameshifts: false,
            allow_splicing: cfg.allow_splicing,
            allow_u12: true,
            min_intron_len,
            force_plus_strand: cfg.force_plus_strand,
            multi_gene: false,
            corridor_width: 32,
            max_genes_per_seq: 4,
            pass1_only: false,
        }
    }
}

pub struct DiscoveryOutput {
    pub genes: Vec<DiscoveredGene>,
    pub oriented_seqs: Vec<OrientedSeq>,
    pub mode_detected: String,
}

pub struct DiscoveryOutputV2 {
    pub genes: Vec<DiscoveredGene>,
    /// Additional orthologous clusters discovered when `multi_gene` is enabled (each entry is a cohort).
    pub extra_gene_clusters: Vec<Vec<DiscoveredGene>>,
    pub oriented_seqs: Vec<OrientedSeq>,
    pub mode_detected: String,
    pub n_clusters: usize,
}

/// Backward-compatible v0.1 entry point delegating directly to the CODEXA v0.2 discovery engine.
pub fn discover_genes(
    records: &[FastaRecord],
    gcode: &GeneticCode,
    _model: &DualEvolutionModel,
    cfg: &DiscoveryConfig,
) -> DiscoveryOutput {
    let cfg_v2 = DiscoveryConfigV2::from_v1(cfg, gcode);
    let out = discover_genes_v2(records, gcode, &cfg_v2);
    DiscoveryOutput {
        genes: out.genes,
        oriented_seqs: out.oriented_seqs,
        mode_detected: out.mode_detected,
    }
}

/// Executes CODEXA v0.2 non-circular, permutation-invariant comparative gene discovery:
///  0. Canonical sequence ordering `(seq_id, min(seq, revcomp(seq)))` (Patch U4)
///  1. 3-tier divergent seeding & deterministic strand synchronization
///  2. Clean-CDS fast-path guard (with disguised-intron homology check)
///  3. Stage 2.0–2.3 RBH/synteny locus partitioning + 2-component Coding-vs-UTR Contrast (Patch U3)
///  4. Self-calibrated dicodon coding potential (or 1-step intrinsic EM for N=1)
///  5. Pass-1 48-state U2+U12 Split-Codon & 4-event non-fabricating Frameshift Viterbi
///  6. Pass-2 Occupancy-Weighted Semi-Local Corridor-Banded Profile-to-Genome DP + 9-phase micro-exon rescue
///  7. Exact unpermutation back to original input FASTA order
pub fn discover_genes_v2(
    records: &[FastaRecord],
    gcode: &GeneticCode,
    cfg: &DiscoveryConfigV2,
) -> DiscoveryOutputV2 {
    let n = records.len();
    if n == 0 {
        return DiscoveryOutputV2 {
            genes: Vec::new(),
            extra_gene_clusters: Vec::new(),
            oriented_seqs: Vec::new(),
            mode_detected: "empty".to_string(),
            n_clusters: 0,
        };
    }

    // 0. Canonical internal ordering for 100% input-permutation invariance (Patch U4).
    let order = canonical_order(records);
    let mut inv_order = vec![0usize; n];
    for (canon_idx, &orig_idx) in order.iter().enumerate() {
        inv_order[orig_idx] = canon_idx;
    }
    let canon_records: Vec<FastaRecord> = order.iter().map(|&i| records[i].clone()).collect();

    let signals = SpliceSignals::new();
    let effective_splicing = cfg.allow_splicing
        && cfg.mode != DiscoveryMode::Transcript
        && (cfg.mode == DiscoveryMode::Genomic || gcode.default_splicing_enabled());
    let effective_u12 = effective_splicing && cfg.allow_u12;
    let min_intron = cfg
        .min_intron_len
        .unwrap_or_else(|| gcode.default_min_intron());

    // 1. Strand synchronization on canonical-ordered records.
    let oriented_init: Vec<OrientedSeq> = if cfg.force_plus_strand {
        canon_records
            .iter()
            .map(|r| OrientedSeq {
                id: r.id.clone(),
                seq: r.seq.clone(),
                strand: Strand::Plus,
                orig_len: r.seq.len(),
            })
            .collect()
    } else {
        synchronize_strands(&canon_records, gcode)
    };

    // Build non-circular table-aware Coding-vs-UTR Contrast Engine once from raw input loci.
    let raw_slices: Vec<&[u8]> = canon_records.iter().map(|r| r.seq.as_slice()).collect();
    let contrast = CodingContrastEngine::new(gcode, &raw_slices);
    let universal_cpot = CodingPotential::universal_prior(gcode);

    // 2. Clean-CDS fast-path guard.
    let is_clean_cohort = match cfg.mode {
        DiscoveryMode::CleanCds => true,
        DiscoveryMode::Genomic | DiscoveryMode::Transcript => false,
        DiscoveryMode::Auto => check_clean_cds_cohort(&oriented_init, gcode, None, &signals),
    };

    if is_clean_cohort && cfg.mode != DiscoveryMode::Genomic {
        let has_disguised_intron = if cfg.mode == DiscoveryMode::Auto && n >= 2 {
            let s2 = build_homology_field_v2(
                &oriented_init,
                gcode,
                &contrast,
                &universal_cpot,
                effective_splicing,
                min_intron,
                cfg.max_genes_per_seq,
            );
            !check_clean_cds_cohort(&oriented_init, gcode, Some(&s2.fields), &signals)
        } else {
            false
        };

        if !has_disguised_intron {
            let canon_genes: Vec<DiscoveredGene> = oriented_init
                .iter()
                .map(|os| extract_clean_cds(os, gcode))
                .collect();
            let genes = unpermute_vec(&canon_genes, &inv_order);
            let oriented_seqs = unpermute_vec(&oriented_init, &inv_order);
            return DiscoveryOutputV2 {
                genes,
                extra_gene_clusters: Vec::new(),
                oriented_seqs,
                mode_detected: "clean_cds".to_string(),
                n_clusters: 1,
            };
        }
    }

    let mode_label = match cfg.mode {
        DiscoveryMode::Transcript => "transcript_utr",
        DiscoveryMode::Genomic => "genomic_spliced",
        DiscoveryMode::Auto => {
            if effective_splicing {
                "auto_genomic_or_utr"
            } else {
                "auto_transcript"
            }
        }
        DiscoveryMode::CleanCds => "clean_cds",
    };

    let build_fields_for_orientation = |oriented: &[OrientedSeq]| -> (
        Vec<HomologyField>,
        Vec<HomologyField>,
        Vec<OrthologCluster>,
        CodingPotential,
        bool,
    ) {
        let (fields_raw, clusters) = if oriented.len() >= 2 {
            let s2 = build_homology_field_v2(
                oriented,
                gcode,
                &contrast,
                &universal_cpot,
                effective_splicing,
                min_intron,
                cfg.max_genes_per_seq,
            );
            (s2.fields, s2.clusters)
        } else {
            (vec![HomologyField::empty(oriented[0].seq.len())], Vec::new())
        };

        // Apply Stage 2.0 RBH+synteny primary orthologous locus mask whenever >= 2 distinct
        // genes/paralogs are partitioned in the locus (prevents bacterial operon fusion & tandem paralog mixing).
        let fields: Vec<HomologyField> = if clusters.len() >= 2 {
            let primary = &clusters[0];
            fields_raw
                .iter()
                .enumerate()
                .map(|(m, hf)| match primary.locus_windows.get(m).copied().flatten() {
                    Some((lo, hi)) if hi > lo + 12 => hf.masked_to_locus(lo, hi),
                    _ => hf.clone(),
                })
                .collect()
        } else {
            fields_raw.clone()
        };

        let any_hom = oriented.len() >= 2
            && fields
                .iter()
                .any(|hf| (0..3).any(|r| hf.score[r].iter().any(|&v| v > 0.5)));

        let mut cpot = CodingPotential::universal_prior(gcode);
        if oriented.len() == 1 {
            cpot.adapt_intrinsic_em(&oriented[0].seq, gcode);
        } else {
            let mut anchor_coding_slices: Vec<&[u8]> = Vec::new();
            let mut anchor_bg_slices: Vec<&[u8]> = Vec::new();
            for (m, os) in oriented.iter().enumerate() {
                let hf = &fields[m];
                for r in 0..3 {
                    let n_cod = os.seq.len().saturating_sub(r) / 3;
                    let mut run_start: Option<usize> = None;
                    let mut bg_start: Option<usize> = None;
                    for c in 0..n_cod {
                        let h = hf.score[r][c];
                        let p = r + c * 3;
                        if h >= 1.2 {
                            if let Some(bs) = bg_start.take() {
                                if p - bs >= 24 {
                                    anchor_bg_slices.push(&os.seq[bs..p]);
                                }
                            }
                            if run_start.is_none() {
                                run_start = Some(p);
                            }
                        } else {
                            if let Some(rs) = run_start.take() {
                                if p - rs >= 24 {
                                    anchor_coding_slices.push(&os.seq[rs..p]);
                                }
                            }
                            if h <= 0.05 && bg_start.is_none() {
                                bg_start = Some(p);
                            }
                        }
                    }
                    if let Some(rs) = run_start {
                        let end = r + n_cod * 3;
                        if end - rs >= 24 {
                            anchor_coding_slices.push(&os.seq[rs..end]);
                        }
                    }
                }
            }
            cpot.adapt_from_sequences(&anchor_coding_slices, &anchor_bg_slices);
        }

        (fields, fields_raw, clusters, cpot, any_hom)
    };

    let decode_orientation = |oriented: &[OrientedSeq],
                              fields: &[HomologyField],
                              cpot: &CodingPotential,
                              cohort_has_hom: Option<bool>,
                              splicing_override: Option<bool>|
     -> Vec<DiscoveredGene> {
        let spl = splicing_override.unwrap_or(effective_splicing);
        let p1_params = Pass1Params {
            allow_splicing: spl,
            allow_u12: spl && effective_u12,
            allow_frameshifts: cfg.allow_frameshifts,
            force_frameshifts: cfg.force_frameshifts,
            min_intron_override: cfg.min_intron_len,
            is_single_seq: n == 1,
            cohort_has_hom_override: cohort_has_hom,
        };
        oriented
            .par_iter()
            .enumerate()
            .map(|(m, os)| {
                decode_gene_pass1_v2(os, &fields[m], gcode, cpot, &signals, &p1_params)
            })
            .collect()
    };

    // Evaluate primary and flipped global orientations under an IDENTICAL base_exon_codon scale
    // so a zero-homology antisense strand never receives a +1.55/codon fallback bonus over a
    // homologous sense strand (`H1` fix).
    let (
        hom_fields,
        hom_fields_raw,
        clusters,
        coding_pot,
        genes_p1,
        oriented_canon,
        single_exon_orf_rescued,
    ) = if !cfg.force_plus_strand {
        let (fields_p, raw_p, clust_p, cpot_p, any_hom_p) =
            build_fields_for_orientation(&oriented_init);

        let flipped_seqs: Vec<OrientedSeq> = oriented_init
            .iter()
            .map(|os| OrientedSeq {
                id: os.id.clone(),
                seq: reverse_complement(&os.seq),
                strand: os.strand.flipped(),
                orig_len: os.orig_len,
            })
            .collect();
        let (fields_m, raw_m, clust_m, cpot_m, any_hom_m) =
            build_fields_for_orientation(&flipped_seqs);

        let shared_hom = if n >= 2 {
            Some(any_hom_p || any_hom_m)
        } else {
            None
        };
        let mut genes_p = decode_orientation(&oriented_init, &fields_p, &cpot_p, shared_hom, None);
        let mut genes_m = decode_orientation(&flipped_seqs, &fields_m, &cpot_m, shared_hom, None);

        // Symmetric stop-avoidance orientation & collapse guard for positively-selected (omega > 1)
        // single-exon genes: under omega > 1, reverse-complement swaps pos1<->pos3 so the antisense
        // strand can artificially mimic purifying wobble with short spliced/frameshifted hits while
        // being riddled with internal stops, whereas the true sense strand preserves a long stop-free
        // ORF across the cohort (`H1` / `N1`).
        let longest_orfs = |seqs: &[OrientedSeq]| -> Vec<usize> {
            seqs.iter()
                .map(|os| {
                    let s = &os.seq;
                    let mut best = 0usize;
                    for r in 0..3 {
                        let mut run = 0usize;
                        let mut p = r;
                        while p + 3 <= s.len() {
                            if gcode.is_stop_bases(s[p], s[p + 1], s[p + 2]) {
                                best = best.max(run);
                                run = 0;
                            } else {
                                run += 1;
                            }
                            p += 3;
                        }
                        best = best.max(run);
                    }
                    best
                })
                .collect()
        };
        let median_of = |vals: &[usize]| -> usize {
            let mut s = vals.to_vec();
            s.sort_unstable();
            s[s.len() / 2]
        };

        let sum_plus_raw: f64 = genes_p.iter().map(|g| g.total_score as f64).sum();
        let sum_minus_raw: f64 = genes_m.iter().map(|g| g.total_score as f64).sum();

        let mut force_orient: Option<bool> = None; // Some(false)=plus, Some(true)=minus
        let mut orf_rescued = false;
        if n >= 2 {
            let orfs_p = longest_orfs(&oriented_init);
            let orfs_m = longest_orfs(&flipped_seqs);
            let med_orf_p = median_of(&orfs_p);
            let med_orf_m = median_of(&orfs_m);
            let mean_cod_p = genes_p.iter().map(|g| g.codons.len()).sum::<usize>() / n;
            let mean_cod_m = genes_m.iter().map(|g| g.codons.len()).sum::<usize>() / n;
            let collapsed_p = (0..n)
                .filter(|&i| {
                    orfs_p[i] >= 100
                        && genes_p[i].codons.len() * 2 < orfs_p[i]
                        && genes_p[i].frameshifts.is_empty()
                })
                .count();
            let collapsed_m = (0..n)
                .filter(|&i| {
                    orfs_m[i] >= 100
                        && genes_m[i].codons.len() * 2 < orfs_m[i]
                        && genes_m[i].frameshifts.is_empty()
                })
                .count();
            let n_spliced_p = genes_p.iter().filter(|g| !g.introns.is_empty()).count();
            let n_spliced_m = genes_m.iter().filter(|g| !g.introns.is_empty()).count();
            let no_fs_p = genes_p.iter().all(|g| g.frameshifts.is_empty());
            let no_fs_m = genes_m.iter().all(|g| g.frameshifts.is_empty());

            if med_orf_p >= 120 && med_orf_p * 10 >= med_orf_m * 16 {
                let opp_fragmented = mean_cod_m * 10 < med_orf_p * 7;
                let partial_collapse = collapsed_p * 4 >= n
                    && no_fs_p
                    && n_spliced_p * 2 <= n
                    && (sum_minus_raw > sum_plus_raw || collapsed_p * 3 >= n);
                if mean_cod_p * 2 < med_orf_p || partial_collapse {
                    genes_p = decode_orientation(
                        &oriented_init,
                        &fields_p,
                        &cpot_p,
                        Some(false),
                        Some(false),
                    );
                    force_orient = Some(false);
                    orf_rescued = true;
                } else if sum_minus_raw > sum_plus_raw && opp_fragmented {
                    force_orient = Some(false);
                }
            } else if med_orf_m >= 120 && med_orf_m * 10 >= med_orf_p * 16 {
                let opp_fragmented = mean_cod_p * 10 < med_orf_m * 7;
                let partial_collapse = collapsed_m * 4 >= n
                    && no_fs_m
                    && n_spliced_m * 2 <= n
                    && (sum_plus_raw > sum_minus_raw || collapsed_m * 3 >= n);
                if mean_cod_m * 2 < med_orf_m || partial_collapse {
                    genes_m = decode_orientation(
                        &flipped_seqs,
                        &fields_m,
                        &cpot_m,
                        Some(false),
                        Some(false),
                    );
                    force_orient = Some(true);
                    orf_rescued = true;
                } else if sum_plus_raw > sum_minus_raw && opp_fragmented {
                    force_orient = Some(true);
                }
            }
        }

        let sum_plus: f64 = genes_p.iter().map(|g| g.total_score as f64).sum();
        let sum_minus: f64 = genes_m.iter().map(|g| g.total_score as f64).sum();

        // If exactly one orientation has comparative homology support and the opposite has
        // none, prefer the homologous orientation directly (prevents extreme GC3 / omega>1 flip).
        let pick_minus = if let Some(fm) = force_orient {
            fm
        } else if n >= 2 && any_hom_p != any_hom_m {
            any_hom_m
        } else {
            sum_minus > sum_plus + 1e-6
        };

        if pick_minus {
            (
                fields_m,
                raw_m,
                clust_m,
                cpot_m,
                genes_m,
                flipped_seqs,
                orf_rescued,
            )
        } else {
            (
                fields_p,
                raw_p,
                clust_p,
                cpot_p,
                genes_p,
                oriented_init,
                orf_rescued,
            )
        }
    } else {
        let (fields_p, raw_p, clust_p, cpot_p, _) =
            build_fields_for_orientation(&oriented_init);
        let genes_p = decode_orientation(&oriented_init, &fields_p, &cpot_p, None, None);
        (
            fields_p,
            raw_p,
            clust_p,
            cpot_p,
            genes_p,
            oriented_init,
            false,
        )
    };

    // 6. Pass 2: Occupancy-Weighted Semi-Local Corridor-Banded Profile-to-Genome DP
    //    with 9-phase micro-exon rescue and exact `score_p1_under_p2` acceptance gate.
    let p2_cfg = Pass2Config {
        allow_splicing: effective_splicing && !single_exon_orf_rescued,
        allow_u12: effective_u12 && !single_exon_orf_rescued,
        allow_frameshifts: if single_exon_orf_rescued {
            cfg.force_frameshifts
        } else {
            cfg.allow_frameshifts
        },
        min_intron_override: cfg.min_intron_len,
        corridor_half_width: cfg.corridor_width.max(12),
        exon_pad_bp: 300,
        max_iters: 2,
    };

    let genes_p2_canon = if n >= 2 && !cfg.pass1_only {
        refine_genes_pass2_v2(
            &oriented_canon,
            &genes_p1,
            &hom_fields,
            gcode,
            &contrast.prior_model,
            &contrast.seed_matrix,
            &coding_pot,
            &signals,
            &p2_cfg,
        )
    } else {
        genes_p1
    };

    // Optional multi-gene extraction for secondary orthologous clusters (`--multi-gene`).
    let mut extra_gene_clusters: Vec<Vec<DiscoveredGene>> = Vec::new();
    if cfg.multi_gene && clusters.len() > 1 && n >= 2 {
        let sub_p2_cfg = Pass2Config {
            allow_splicing: effective_splicing,
            allow_u12: effective_u12,
            allow_frameshifts: cfg.allow_frameshifts,
            min_intron_override: cfg.min_intron_len,
            corridor_half_width: cfg.corridor_width.max(12),
            exon_pad_bp: 300,
            max_iters: 2,
        };
        for cl in clusters.iter().skip(1).take(cfg.max_genes_per_seq.saturating_sub(1)) {
            let mut sub_indices: Vec<usize> = Vec::new();
            let mut sub_seqs: Vec<OrientedSeq> = Vec::new();
            let mut sub_fields: Vec<HomologyField> = Vec::new();
            for m in 0..n {
                if let Some((lo, hi)) = cl.locus_windows.get(m).copied().flatten() {
                    if hi > lo + 12 {
                        sub_indices.push(m);
                        sub_seqs.push(oriented_canon[m].clone());
                        sub_fields.push(hom_fields_raw[m].masked_to_locus(lo, hi));
                    }
                }
            }
            if sub_seqs.len() >= 2 {
                let sub_p1_params = Pass1Params {
                    allow_splicing: effective_splicing,
                    allow_u12: effective_u12,
                    allow_frameshifts: cfg.allow_frameshifts,
                    force_frameshifts: cfg.force_frameshifts,
                    min_intron_override: cfg.min_intron_len,
                    is_single_seq: false,
                    cohort_has_hom_override: None,
                };
                let sub_p1: Vec<DiscoveredGene> = sub_seqs
                    .par_iter()
                    .enumerate()
                    .map(|(k, os)| {
                        decode_gene_pass1_v2(
                            os,
                            &sub_fields[k],
                            gcode,
                            &coding_pot,
                            &signals,
                            &sub_p1_params,
                        )
                    })
                    .collect();
                let sub_p2 = if !cfg.pass1_only {
                    refine_genes_pass2_v2(
                        &sub_seqs,
                        &sub_p1,
                        &sub_fields,
                        gcode,
                        &contrast.prior_model,
                        &contrast.seed_matrix,
                        &coding_pot,
                        &signals,
                        &sub_p2_cfg,
                    )
                } else {
                    sub_p1
                };
                // Reorder cluster members back into original FASTA order.
                let mut paired: Vec<(usize, DiscoveredGene)> = sub_indices
                    .into_iter()
                    .map(|canon_idx| order[canon_idx])
                    .zip(sub_p2.into_iter())
                    .collect();
                paired.sort_by_key(|(orig_i, _)| *orig_i);
                extra_gene_clusters.push(paired.into_iter().map(|(_, g)| g).collect());
            }
        }
    }

    let any_introns = genes_p2_canon.iter().any(|g| !g.introns.is_empty());
    let any_fs = genes_p2_canon.iter().any(|g| !g.frameshifts.is_empty());
    let final_mode = if any_introns && any_fs {
        "genomic_spliced_frameshift"
    } else if any_introns {
        "genomic_spliced"
    } else if any_fs {
        "genomic_frameshift"
    } else {
        mode_label
    };

    // 7. Unpermute outputs back to exact original input FASTA order.
    let genes = unpermute_vec(&genes_p2_canon, &inv_order);
    let oriented_seqs = unpermute_vec(&oriented_canon, &inv_order);
    let n_clusters = clusters.len().max(1);

    DiscoveryOutputV2 {
        genes,
        extra_gene_clusters,
        oriented_seqs,
        mode_detected: final_mode.to_string(),
        n_clusters,
    }
}

fn unpermute_vec<T: Clone>(canon_items: &[T], inv_order: &[usize]) -> Vec<T> {
    inv_order.iter().map(|&c| canon_items[c].clone()).collect()
}
