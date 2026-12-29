pub mod consistency;
pub mod mea_profile;
pub mod pair_hmm;
pub mod refine;
pub mod tree;

use crate::genetic_code::{aa_to_char, DiscoveredGene};
use crate::models::codon_ctmc::DualEvolutionModel;
use crate::models::structure::StructuralProfile;
use consistency::run_consistency_transform;
use mea_profile::{progressive_align, Msa};
use pair_hmm::{compute_all_pair_posteriors, PairHmmParams};
use rayon::prelude::*;
use refine::{compute_column_confidence, iterative_refinement};
use tree::{build_bionj_tree, gsc_weights, GuideTree};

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

/// Executes CODEXA's full dual-alphabet structural alignment pipeline:
///  1. 4-channel structural context & indel-permissiveness profiling
///  2. Multi-threaded 5-state double-affine Pair-HMM Forward-Backward + ML distances
///  3. BIONJ variance-weighted guide tree & Gerstein-Sonnhammer-Chothia clade weights
///  4. 2-round Clade-Balanced & Path-Reliability-Weighted Sparse Consistency (DW-PCT)
///  5. Over-Alignment-Resistant Balanced-MEA Progressive DP
///  6. Iterative Tree-Edge & Randomized Bipartition Refinement
///  7. Exact CodonSpan projection back to guaranteed-in-frame codon nucleotide MSA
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

    // 1. Structural context profiling in parallel
    let aa_seqs: Vec<Vec<u8>> = genes.iter().map(|g| g.aa_sequence()).collect();
    let structs: Vec<StructuralProfile> = aa_seqs
        .par_iter()
        .map(|s| StructuralProfile::from_aa_seq(s))
        .collect();

    // 2. Pair-HMM Forward-Backward posteriors + ML pairwise distances
    let pair_data = compute_all_pair_posteriors(genes, &aa_seqs, &structs, model, &cfg.pair_hmm);

    // Distance summary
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

    // 3. BIONJ guide tree + GSC clade weights
    let mut guide_dists = vec![0.0f64; n * n];
    for i in 0..n {
        for j in 0..n {
            guide_dists[i * n + j] =
                0.75 * pair_data.aa_dists[i * n + j] + 0.25 * pair_data.codon_dists[i * n + j];
        }
    }
    let guide_tree = build_bionj_tree(&guide_dists, n);
    let seq_weights = gsc_weights(&guide_tree, n);

    // 4. 2-round Clade- & Path-Weighted Sparse Probabilistic Consistency Transformation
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

    // 5. Progressive Balanced-MEA alignment along BIONJ guide tree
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

    // 6. Iterative tree-edge + randomized bipartition refinement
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

    // 7. Column confidence & exact CodonSpan projection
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

/// Projects aligned codon-index rows through exact CodonSpan records to produce
/// synchronized Encoded Protein AA MSA and guaranteed-in-frame Codon Nucleotide MSA.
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
                    aa_s.push(aa_to_char(c.aa) as char);
                    cod_s.push(c.bases[0] as char);
                    cod_s.push(c.bases[1] as char);
                    cod_s.push(c.bases[2] as char);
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
