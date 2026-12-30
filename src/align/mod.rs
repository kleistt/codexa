//! CODEXA v0.2 Alignment & Scaling Subsystem (`src/align/`).
//!
//! Public entry points:
//! - [`align_discovered_genes_v2`]: Canonical CODEXA v0.2 pipeline featuring:
//!   - Canonical input ordering for 100% `-j 1/2/4/8` bit-determinism & input permutation invariance (`Patch U4`)
//!   - Stage 3.0 universal `< 3 ms` MST Empirical Bayes `FamilyCodonModel` fitting (`kmer_mst.rs`, `Patch U3`)
//!   - Symmetric repeat-safe anchor-banded 5-state double-affine Pair-HMM + 2048-entry polynomial `log_add` LUT
//!     + compact `u16` SoA CSR (`pair_hmm.rs`, `lut.rs`)
//!   - 2-round Presence-Conditioned Phylogenetic Consistency (`PC-DW-PCT`, `consistency.rs`, `Patch U2`)
//!   - BIONJ strictly in `tau_AA` units + GSC clade weights (`tree.rs`, `RT-06`)
//!   - Hybrid Balanced-MEA + Plan-7 Re-Rooted Family-LG Felsenstein Profile-Profile HMM refinement
//!     with bounded High-Water-Mark safety floor & strict monotonic final polish (`felsenstein_profile.rs`,
//!     `mea_profile.rs`, `refine.rs`, `RT-08`, `RT-11`, `RT-20`)
//!   - 3-Tier Scaling Engine: Tier A Exact (`N <= 16`), Tier B Phylo-`K_20` (`16 < N <= 80`),
//!     and Tier C Medoid Backbone (`M = 64`) + Clade Profile-HMM placement (`N > 80`) (`scaling.rs`)
//!   - Exact non-fabricating `CodonSpan` projection (`project_msa_to_strings_v2`, `Patch U1`).
//! - [`align_discovered_genes`]: Backward-compatible v0.1 entry point preserved for Wave B tests.

pub mod consistency;
pub mod felsenstein_profile;
pub mod kmer_mst;
pub mod lut;
pub mod mea_profile;
pub mod pair_hmm;
pub mod refine;
pub mod scaling;
pub mod tree;

use crate::genetic_code::{
    aa_to_char, reverse_complement, CodonObs, DiscoveredGene, FsChar, GeneticCode, NUM_AA,
};
use crate::models::codon_ctmc::{CtmcParams, DualEvolutionModel, FamilyCodonModel, SynMode};
use crate::models::eb_estimator::compute_empirical_pi_codon;
use crate::models::structure::{StructuralProfile, DEFAULT_GAMMA_STRUCT};
use crate::models::vtml_lg::build_lg_ctmc;
use consistency::run_consistency_transform;
use kmer_mst::fit_family_model_stage3;
pub use mea_profile::{
    progressive_align, project_msa_to_strings_v2, project_msa_to_strings_v2_with_raw, Msa,
};
use pair_hmm::{compute_all_pair_posteriors, PairHmmParams, PairHmmV2Config};
use rayon::prelude::*;
use refine::{compute_column_confidence, iterative_refinement};
pub use scaling::ScalingTier;
use scaling::{run_scaling_alignment, ScalingRunParams};
use serde::{Deserialize, Serialize};
pub use tree::{build_bionj_tree, gsc_weights, GuideTree};

// ============================================================================
// Canonical CODEXA v0.2 Alignment API
// ============================================================================

/// User-selectable decoding objective preset on the Precision–Recall–TC Pareto frontier
/// (`spec_02` §3.4, `spec_05` Patch U5).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum ObjectivePreset {
    /// Default: balanced Pareto-dominant decoding (`mea_tau = 0.18, profile_weight = 0.18`).
    Balanced,
    /// Phylogeny & `dN/dS` pipelines maximizing homologous recall (`mea_tau = 0.06, profile_weight = 0.18`).
    Recall,
    /// Tandem repeats / disordered linkers maximizing precision (`mea_tau = 0.34, profile_weight = 0.15`).
    Precision,
}

impl Default for ObjectivePreset {
    fn default() -> Self {
        ObjectivePreset::Balanced
    }
}

impl ObjectivePreset {
    #[inline]
    pub fn default_mea_tau(self) -> f32 {
        match self {
            ObjectivePreset::Balanced => 0.18,
            ObjectivePreset::Recall => 0.06,
            ObjectivePreset::Precision => 0.34,
        }
    }

    #[inline]
    pub fn default_profile_weight(self) -> f32 {
        match self {
            ObjectivePreset::Balanced => 0.18,
            ObjectivePreset::Recall => 0.18,
            ObjectivePreset::Precision => 0.15,
        }
    }
}

/// Strategy for parameterizing `FamilyCodonModel` in Stage 3.0 (`--ctmc-params eb|prior|fixed`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum CtmcFitMode {
    /// Per-family Empirical Bayes MAP + CF3x4 IPFP from Stage 3.0 MST (default).
    EmpiricalBayes,
    /// Empirical CF3x4 stationary frequencies with genetic-code table hyperprior `(kappa0, omega0)`.
    TablePrior,
    /// Fixed `(kappa, omega, eps2, eps3)` parameters (defaults to `(2.2, 0.18, 0.025, 0.0025)`
    /// unless `fixed_ctmc_params` is provided).
    Fixed,
}

impl Default for CtmcFitMode {
    fn default() -> Self {
        CtmcFitMode::EmpiricalBayes
    }
}

/// Complete configuration for CODEXA v0.2 alignment & 3-tier scaling.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct AlignConfigV2 {
    pub objective: ObjectivePreset,
    /// Explicit override for Balanced-MEA threshold `tau` (overrides `objective`).
    pub mea_tau: Option<f32>,
    /// Explicit override for Plan-7 Felsenstein fusion weight `lambda_prof` (overrides `objective`).
    pub profile_weight: Option<f32>,
    /// Mild gap-placement smoothness regularizer in profile-profile MEA DP (default `0.012`).
    pub gap_smooth: f32,
    /// Synonymous codon-ancestry gating mode (`Unified`, `AaOnly`, `Fixed`).
    pub syn_mode: SynMode,
    /// Stage 3.0 CTMC parameter estimation mode (`EmpiricalBayes`, `TablePrior`, `Fixed`).
    pub ctmc_fit_mode: CtmcFitMode,
    /// Explicit `(kappa, omega, eps2, eps3)` override (takes precedence whenever `Some`).
    pub fixed_ctmc_params: Option<(f64, f64, f64, f64)>,
    /// Pair-HMM emission inverse temperature (default `1.0`, exact Karlin-Altschul null calibration).
    pub beta: f64,
    /// Structural boundary gap-open prior amplitude `gamma_struct` (default `0.45`; `0.0` disables).
    pub struct_gamma: f32,
    /// Optional ablation-only structural emission weight (default `0.0`, disabled).
    pub w_struct_emit: f32,
    /// Number of PC-DW-PCT consistency rounds (default `2`; `0` disables).
    pub consistency_rounds: usize,
    /// Path-intermediacy attenuation `alpha` in PC-DW-PCT (default `0.90`).
    pub path_alpha: f64,
    /// Maximum deterministic hybrid tree-edge refinement sweeps (default `3`; `0` disables).
    pub max_refine_sweeps: usize,
    /// Tier B stratified Phylo-`K` neighbor degree (default `20`).
    pub phylo_k: usize,
    /// Tier C maximum medoid backbone size (default `64`).
    pub max_backbone: usize,
    /// Minimum posterior probability retained in compact `u16` CSR (default `0.005`).
    pub min_posterior: f64,
    /// Maximum retained posterior entries per row in compact `u16` CSR (default `16`).
    pub max_row_entries: usize,
    /// Maximum `lx * ly` cell count using exact full grid before anchor banding (default `360_000`).
    pub full_grid_max_cells: usize,
    /// Boundary leakage tolerance triggering automatic band widening (default `0.02`).
    pub band_leak_tol: f64,
    /// Maximum automatic band widening retries (default `2`).
    pub max_band_widen_steps: usize,
    /// Frameshift missing-slot pad character (`IupacN` `'N'` default, or `MacseBang` `'!'`).
    pub fs_char: FsChar,
    /// Whether to append a trailing terminal stop column (`*` / stop triplet; default `false`).
    pub include_terminal_stop: bool,
}

impl Default for AlignConfigV2 {
    fn default() -> Self {
        Self {
            objective: ObjectivePreset::Balanced,
            mea_tau: None,
            profile_weight: None,
            gap_smooth: 0.012,
            syn_mode: SynMode::Unified,
            ctmc_fit_mode: CtmcFitMode::EmpiricalBayes,
            fixed_ctmc_params: None,
            beta: 1.0,
            struct_gamma: DEFAULT_GAMMA_STRUCT,
            w_struct_emit: 0.0,
            consistency_rounds: 2,
            path_alpha: 0.90,
            max_refine_sweeps: 3,
            phylo_k: 20,
            max_backbone: 64,
            min_posterior: 0.005,
            max_row_entries: 16,
            full_grid_max_cells: 360_000,
            band_leak_tol: 0.02,
            max_band_widen_steps: 2,
            fs_char: FsChar::IupacN,
            include_terminal_stop: false,
        }
    }
}

impl AlignConfigV2 {
    pub fn from_preset(objective: ObjectivePreset) -> Self {
        Self {
            objective,
            ..Self::default()
        }
    }

    #[inline]
    pub fn effective_mea_tau(&self) -> f32 {
        self.mea_tau
            .unwrap_or_else(|| self.objective.default_mea_tau())
    }

    #[inline]
    pub fn effective_profile_weight(&self) -> f32 {
        self.profile_weight
            .unwrap_or_else(|| self.objective.default_profile_weight())
    }
}

/// Complete output of CODEXA v0.2 alignment (`align_discovered_genes_v2`).
#[derive(Clone, Debug)]
pub struct AlignmentResultV2 {
    pub msa: Msa,
    pub aa_entries: Vec<(String, String)>,
    pub codon_entries: Vec<(String, String)>,
    pub column_confidence: Vec<f32>,
    pub mean_column_confidence: f32,
    pub global_expected_accuracy: f64,
    pub guide_tree: GuideTree,
    pub seq_weights: Vec<f64>,
    pub mean_aa_dist: f64,
    pub ctmc_params: CtmcParams,
    pub scaling_tier: String,
    pub n_pairs_computed: usize,
}

/// Computes canonical internal sort permutations `(orig_of_canon, canon_of_orig)` keyed by
/// `(seq_id, min(cds_bytes, revcomp(cds_bytes)))` for 100% input-permutation invariance (`Patch U4`).
fn canonical_gene_order(genes: &[DiscoveredGene]) -> (Vec<usize>, Vec<usize>) {
    let n = genes.len();
    let mut keys: Vec<(String, Vec<u8>, usize)> = Vec::with_capacity(n);
    for (orig_idx, g) in genes.iter().enumerate() {
        let cds = g.cds_string().into_bytes();
        let rc = reverse_complement(&cds);
        let canon_seq = if cds <= rc { cds } else { rc };
        keys.push((g.seq_id.clone(), canon_seq, orig_idx));
    }
    keys.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| a.2.cmp(&b.2))
    });

    let mut orig_of_canon = Vec::with_capacity(n);
    let mut canon_of_orig = vec![0usize; n];
    for (canon_idx, (_, _, orig_idx)) in keys.into_iter().enumerate() {
        orig_of_canon.push(orig_idx);
        canon_of_orig[orig_idx] = canon_idx;
    }
    (orig_of_canon, canon_of_orig)
}

/// Executes the unified CODEXA v0.2 alignment & 3-tier scaling pipeline.
///
/// Guarantees:
/// - 100% bit-for-bit determinism across thread counts (`-j 1/2/4/8`).
/// - 100% input-FASTA permutation invariance (`Patch U4`).
/// - Clean `N = 1` short-circuit (`RT-21`).
/// - Non-fabricating `CodonSpan` projection preserving reading frame (`Patch U1`).
pub fn align_discovered_genes_v2(
    genes: &[DiscoveredGene],
    gcode: &GeneticCode,
    cfg: &AlignConfigV2,
) -> AlignmentResultV2 {
    align_discovered_genes_v2_with_raw(genes, gcode, cfg, None)
}

/// Variant of `align_discovered_genes_v2` accepting raw input sequences so
/// `--include-terminal-stop` always emits verbatim genomic stop triplets without fabrication.
pub fn align_discovered_genes_v2_with_raw(
    genes: &[DiscoveredGene],
    gcode: &GeneticCode,
    cfg: &AlignConfigV2,
    raw_seqs: Option<&[&[u8]]>,
) -> AlignmentResultV2 {
    let n = genes.len();
    if n == 0 {
        let prior_model = FamilyCodonModel::from_table_prior(gcode, None);
        return AlignmentResultV2 {
            msa: Msa { rows: Vec::new() },
            aa_entries: Vec::new(),
            codon_entries: Vec::new(),
            column_confidence: Vec::new(),
            mean_column_confidence: 1.0,
            global_expected_accuracy: 0.0,
            guide_tree: GuideTree::singleton(0),
            seq_weights: Vec::new(),
            mean_aa_dist: 0.0,
            ctmc_params: prior_model.params,
            scaling_tier: "empty".to_string(),
            n_pairs_computed: 0,
        };
    }

    // Explicit N == 1 short-circuit (RT-21)
    if n == 1 {
        let len = genes[0].codons.len();
        let msa = Msa {
            rows: vec![(0..len as u32).map(Some).collect()],
        };
        let (aa_entries, codon_entries) = project_msa_to_strings_v2_with_raw(
            genes,
            &msa,
            gcode,
            cfg.fs_char,
            cfg.include_terminal_stop,
            raw_seqs,
        );
        let prior_model = FamilyCodonModel::from_table_prior(gcode, None);
        return AlignmentResultV2 {
            msa,
            aa_entries,
            codon_entries,
            column_confidence: vec![1.0; len],
            mean_column_confidence: 1.0,
            global_expected_accuracy: len as f64,
            guide_tree: GuideTree::singleton(0),
            seq_weights: vec![1.0],
            mean_aa_dist: 0.0,
            ctmc_params: prior_model.params,
            scaling_tier: "singleton".to_string(),
            n_pairs_computed: 0,
        };
    }

    // 1. Canonical internal sequence ordering (Patch U4 / RT-09)
    let (orig_of_canon, canon_of_orig) = canonical_gene_order(genes);
    let canon_genes: Vec<DiscoveredGene> = orig_of_canon
        .iter()
        .map(|&orig_i| genes[orig_i].clone())
        .collect();

    // 2. Stage 3.0 Universal MST Empirical Bayes FamilyCodonModel fit (Patch U3 / RT-10)
    let fixed_override = match cfg.fixed_ctmc_params {
        Some(p) => Some(p),
        None if cfg.ctmc_fit_mode == CtmcFitMode::Fixed => Some((2.2, 0.18, 0.025, 0.0025)),
        None => None,
    };
    let use_table_prior_only = cfg.ctmc_fit_mode == CtmcFitMode::TablePrior;
    let (family_model, kmer_dists) = fit_family_model_stage3(
        &canon_genes,
        gcode,
        cfg.syn_mode,
        use_table_prior_only,
        fixed_override,
    );
    let aa_ctmc = family_model.family_aa_ctmc();

    // Shared 20x20 LG(t=0.80) matrix for fast initial Viterbi distance pairs & Tier C slots
    let lg_base = build_lg_ctmc();
    let lg_lo_vec = lg_base.log_odds_matrix(0.80);
    let mut lg_lo = [0.0f32; NUM_AA * NUM_AA];
    lg_lo.copy_from_slice(&lg_lo_vec);

    // 3. Per-sequence CodonObs, Dirichlet-shrunk empirical pi_seq (pseudo_n=40), and v0.2
    //    mean-1 Rose/PDB structural boundary priors in parallel (deterministic .collect())
    let obs_seqs: Vec<Vec<CodonObs>> = canon_genes
        .par_iter()
        .map(|g| g.codons.iter().map(|c| c.to_codon_obs(gcode)).collect())
        .collect();
    let pi_seqs: Vec<Vec<f64>> = canon_genes
        .par_iter()
        .map(|g| compute_empirical_pi_codon(gcode, &g.codons, &family_model.ctmc.pi, 40.0).0)
        .collect();
    let structs: Vec<StructuralProfile> = canon_genes
        .par_iter()
        .map(|g| StructuralProfile::from_codons_v2(&g.codons, cfg.struct_gamma))
        .collect();

    // 4. Execute 3-Tier Scaling Alignment Engine in canonical order
    let run_params = ScalingRunParams {
        hmm_cfg: PairHmmV2Config {
            beta: cfg.beta,
            w_struct_emit: cfg.w_struct_emit,
            min_posterior: cfg.min_posterior,
            max_row_entries: cfg.max_row_entries,
            full_grid_max_cells: cfg.full_grid_max_cells,
            band_leak_tol: cfg.band_leak_tol,
            max_band_widen_steps: cfg.max_band_widen_steps,
        },
        mea_tau: cfg.effective_mea_tau(),
        gap_smooth: cfg.gap_smooth,
        profile_weight: cfg.effective_profile_weight(),
        consistency_rounds: cfg.consistency_rounds,
        path_alpha: cfg.path_alpha,
        max_refine_sweeps: cfg.max_refine_sweeps,
        phylo_k: cfg.phylo_k,
        max_backbone: cfg.max_backbone,
    };

    let canon_out = run_scaling_alignment(
        &canon_genes,
        &obs_seqs,
        &pi_seqs,
        &structs,
        &kmer_dists,
        &family_model,
        &aa_ctmc,
        gcode,
        &lg_lo,
        &run_params,
    );

    // 5. Remap MSA, sequence weights, and guide tree back to original input FASTA order
    let orig_msa = canon_out.msa.remap_to_original_order(&canon_of_orig);
    let orig_weights: Vec<f64> = canon_of_orig
        .iter()
        .map(|&c_idx| canon_out.seq_weights[c_idx])
        .collect();
    let orig_tree = canon_out.guide_tree.remap_leaves(&orig_of_canon);

    let mean_column_confidence = if canon_out.column_confidence.is_empty() {
        1.0
    } else {
        canon_out.column_confidence.iter().sum::<f32>()
            / (canon_out.column_confidence.len() as f32)
    };

    // 6. Non-fabricating CodonSpan projection (Patch U1 + verbatim terminal stops)
    let (aa_entries, codon_entries) = project_msa_to_strings_v2_with_raw(
        genes,
        &orig_msa,
        gcode,
        cfg.fs_char,
        cfg.include_terminal_stop,
        raw_seqs,
    );

    AlignmentResultV2 {
        msa: orig_msa,
        aa_entries,
        codon_entries,
        column_confidence: canon_out.column_confidence,
        mean_column_confidence,
        global_expected_accuracy: canon_out.global_expected_accuracy,
        guide_tree: orig_tree,
        seq_weights: orig_weights,
        mean_aa_dist: canon_out.mean_aa_dist,
        ctmc_params: family_model.params,
        scaling_tier: canon_out.scaling_tier.label(),
        n_pairs_computed: canon_out.n_pairs_computed,
    }
}

// ============================================================================
// Wave B Backward-Compatible v0.1 Alignment API (preserved cleanly)
// ============================================================================

#[derive(Clone, Debug)]
pub struct AlignConfig {
    pub pair_hmm: PairHmmParams,
    pub consistency_rounds: usize,
    pub path_alpha: f64,
    pub mea_tau: f32,
    pub gap_smooth: f32,
    pub max_refine_iters: usize,
    pub seed: u64,
}

impl Default for AlignConfig {
    fn default() -> Self {
        Self {
            pair_hmm: PairHmmParams::default(),
            consistency_rounds: 2,
            path_alpha: 0.90,
            mea_tau: 0.24,
            gap_smooth: 0.018,
            max_refine_iters: 64,
            seed: 42,
        }
    }
}

pub struct AlignmentResult {
    pub msa: Msa,
    pub aa_entries: Vec<(String, String)>,
    pub codon_entries: Vec<(String, String)>,
    pub column_confidence: Vec<f32>,
    pub mean_column_confidence: f32,
    pub global_expected_accuracy: f64,
    pub guide_tree: GuideTree,
    pub seq_weights: Vec<f64>,
    pub mean_aa_dist: f64,
}

/// Legacy v0.1 alignment entry point (preserved for Wave B compilation & existing tests).
pub fn align_discovered_genes(
    genes: &[DiscoveredGene],
    model: &DualEvolutionModel,
    cfg: &AlignConfig,
) -> AlignmentResult {
    let n = genes.len();
    assert!(n >= 1, "Need at least 1 gene to align");

    if n == 1 {
        let len = genes[0].codons.len();
        let cols: Vec<Vec<Option<u32>>> = vec![(0..len as u32).map(Some).collect()];
        let msa = Msa { rows: cols };
        let (aa_entries, codon_entries) = project_msa_to_strings(genes, &msa);
        return AlignmentResult {
            msa,
            aa_entries,
            codon_entries,
            column_confidence: vec![1.0; len],
            mean_column_confidence: 1.0,
            global_expected_accuracy: len as f64,
            guide_tree: GuideTree::singleton(0),
            seq_weights: vec![1.0],
            mean_aa_dist: 0.0,
        };
    }

    let aa_seqs: Vec<Vec<u8>> = genes.iter().map(|g| g.aa_sequence()).collect();
    let structs: Vec<StructuralProfile> = aa_seqs
        .par_iter()
        .map(|s| StructuralProfile::from_aa_seq(s))
        .collect();

    let pair_data = compute_all_pair_posteriors(genes, &aa_seqs, &structs, model, &cfg.pair_hmm);

    let mut dist_sum = 0.0f64;
    let mut dist_cnt = 0usize;
    for i in 0..n {
        for j in (i + 1)..n {
            dist_sum += pair_data.aa_dists[i * n + j];
            dist_cnt += 1;
        }
    }
    let mean_aa_dist = if dist_cnt > 0 {
        dist_sum / dist_cnt as f64
    } else {
        0.0
    };

    let mut guide_dists = vec![0.0f64; n * n];
    for i in 0..n {
        for j in 0..n {
            guide_dists[i * n + j] =
                0.75 * pair_data.aa_dists[i * n + j] + 0.25 * pair_data.codon_dists[i * n + j];
        }
    }
    let guide_tree = build_bionj_tree(&guide_dists, n);
    let seq_weights = gsc_weights(&guide_tree, n);

    let cons_mats = if n >= 3 && cfg.consistency_rounds > 0 {
        run_consistency_transform(
            &pair_data.posteriors,
            &guide_dists,
            &seq_weights,
            n,
            cfg.consistency_rounds,
            cfg.path_alpha,
        )
    } else {
        pair_data.posteriors.clone()
    };

    let init_msa = progressive_align(
        &guide_tree,
        &cons_mats,
        &pair_data.unaligned,
        &structs,
        &seq_weights,
        &aa_seqs,
        cfg.mea_tau,
        cfg.gap_smooth,
    );

    let (final_msa, global_ea) = if n >= 3 && cfg.max_refine_iters > 0 {
        iterative_refinement(
            init_msa,
            &guide_tree,
            &cons_mats,
            &pair_data.unaligned,
            &structs,
            &seq_weights,
            cfg.mea_tau,
            cfg.gap_smooth,
            cfg.max_refine_iters,
            cfg.seed,
        )
    } else {
        let sc = refine::compute_global_ea(
            &init_msa,
            &cons_mats,
            &pair_data.unaligned,
            &seq_weights,
            cfg.mea_tau,
        );
        (init_msa, sc)
    };

    let column_confidence = compute_column_confidence(&final_msa, &cons_mats, &seq_weights);
    let mean_column_confidence = if column_confidence.is_empty() {
        1.0
    } else {
        column_confidence.iter().sum::<f32>() / column_confidence.len() as f32
    };
    let (aa_entries, codon_entries) = project_msa_to_strings(genes, &final_msa);

    AlignmentResult {
        msa: final_msa,
        aa_entries,
        codon_entries,
        column_confidence,
        mean_column_confidence,
        global_expected_accuracy: global_ea,
        guide_tree,
        seq_weights,
        mean_aa_dist,
    }
}

/// Legacy v0.1 projection (renders missing partial codon slots safely with `'N'` via `render_codon`).
pub fn project_msa_to_strings(
    genes: &[DiscoveredGene],
    msa: &Msa,
) -> (Vec<(String, String)>, Vec<(String, String)>) {
    let mut aa_entries = Vec::with_capacity(genes.len());
    let mut codon_entries = Vec::with_capacity(genes.len());
    for (s_idx, gene) in genes.iter().enumerate() {
        let row = &msa.rows[s_idx];
        let mut aa_s = String::with_capacity(row.len());
        let mut cod_s = String::with_capacity(row.len() * 3);
        for &cell in row {
            match cell {
                Some(k) => {
                    let c = &gene.codons[k as usize];
                    if c.is_start_codon && !c.is_partial() {
                        aa_s.push('M');
                    } else {
                        aa_s.push(aa_to_char(c.aa) as char);
                    }
                    let bases = c.render_codon(FsChar::IupacN);
                    cod_s.push(bases[0] as char);
                    cod_s.push(bases[1] as char);
                    cod_s.push(bases[2] as char);
                }
                None => {
                    aa_s.push('-');
                    cod_s.push_str("---");
                }
            }
        }
        aa_entries.push((gene.seq_id.clone(), aa_s));
        codon_entries.push((gene.seq_id.clone(), cod_s));
    }
    (aa_entries, codon_entries)
}
