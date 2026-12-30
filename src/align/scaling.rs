//! 3-Tier Scalable Alignment Engine (`spec_02` §5.2, `master_architecture.md` §6.2,
//! `Patch U2`, `Patch U4`):
//! - **Tier A (`N <= 16`)**: Exact complete `K_N` all-pairs Pair-HMM + 2-round `PC-DW-PCT`
//!   + Hybrid Plan-7 Felsenstein Progressive & Bounded HWM Refinement.
//! - **Tier B (`16 < N <= 80`)**: Stratified Phylo-`K` (`K = 20`, diameter `<= 2`) sparse
//!   homology graph + triangle `PC-DW-PCT` + degree-balanced `W_AB` Hybrid Refinement.
//! - **Tier C (`N > 80`, up to `500+`)**: Deterministic `M = 64` undamaged medoid backbone
//!   (Tier B) + hierarchical clade Plan-7 Felsenstein Profile-HMM query placement
//!   (`O(N * L * W_prof)`) + deterministic inter-backbone insertion reconciliation.

use crate::align::consistency::{run_pc_dw_pct, SparsePostGraph};
use crate::align::felsenstein_profile::{place_query_on_clade_profile, CladeProfile};
use crate::align::mea_profile::{progressive_align_v2, Msa};
use crate::align::pair_hmm::{pair_hmm_v2_symmetric, PairHmmV2Config, SparsePostCsr};
use crate::align::refine::{compute_column_confidence_v2, iterative_refinement_v2};
use crate::align::tree::{
    build_bionj_tree, gsc_weights, impute_sparse_distances, GuideNode, GuideTree,
};
use crate::genetic_code::{CodonObs, DiscoveredGene, GeneticCode, NUM_AA};
use crate::models::codon_ctmc::FamilyCodonModel;
use crate::models::linalg::ReversibleCtmc;
use crate::models::structure::StructuralProfile;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

/// Active 3-tier scaling regime selected by cohort size `N`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum ScalingTier {
    /// `N <= 16`: exact complete `K_N` graph.
    TierAExact,
    /// `16 < N <= 80`: stratified Phylo-`K` sparse homology graph (`diameter <= 2`).
    TierBSparseGraph { k_neighbors: usize },
    /// `N > 80`: `M`-medoid backbone (Tier B) + hierarchical clade Plan-7 Profile-HMM placement.
    TierCBackbone {
        backbone_size: usize,
        k_neighbors: usize,
    },
}

impl ScalingTier {
    pub fn select(n: usize, phylo_k: usize, max_backbone: usize) -> Self {
        if n <= 16 {
            ScalingTier::TierAExact
        } else if n <= 80 {
            ScalingTier::TierBSparseGraph {
                k_neighbors: phylo_k.max(4),
            }
        } else {
            ScalingTier::TierCBackbone {
                backbone_size: max_backbone.max(8).min(n),
                k_neighbors: phylo_k.max(4),
            }
        }
    }

    pub fn label(self) -> String {
        match self {
            ScalingTier::TierAExact => "tier_a_exact".to_string(),
            ScalingTier::TierBSparseGraph { k_neighbors } => {
                format!("tier_b_phylo_k{}", k_neighbors)
            }
            ScalingTier::TierCBackbone {
                backbone_size,
                k_neighbors,
            } => format!("tier_c_backbone_m{}_k{}", backbone_size, k_neighbors),
        }
    }
}

/// Output produced by the 3-tier scaling engine (in canonical internal sequence order).
#[derive(Clone, Debug)]
pub struct ScalingAlignOutput {
    pub msa: Msa,
    pub column_confidence: Vec<f32>,
    pub global_expected_accuracy: f64,
    pub guide_tree: GuideTree,
    pub seq_weights: Vec<f64>,
    pub mean_aa_dist: f64,
    pub scaling_tier: ScalingTier,
    pub n_pairs_computed: usize,
    pub tau_aa_dists: Vec<f64>,
}

/// Parameters forwarded from `AlignConfigV2` into the 3-tier scaling dispatcher.
#[derive(Clone, Debug)]
pub struct ScalingRunParams {
    pub hmm_cfg: PairHmmV2Config,
    pub mea_tau: f32,
    pub gap_smooth: f32,
    pub profile_weight: f32,
    pub consistency_rounds: usize,
    pub path_alpha: f64,
    pub max_refine_sweeps: usize,
    pub phylo_k: usize,
    pub max_backbone: usize,
}

/// Builds a deterministic stratified Phylo-`K` sparse homology graph (`diameter <= 2`):
/// connects every sequence `x` to:
/// 1. `K_loc = max(2, K/2)` nearest patristic neighbors on preliminary guide tree `T_0`;
/// 2. All `<= 8` balanced clade medoids (guaranteeing `diameter <= 2` and dense cross-clade triangles);
/// 3. `K_div >= 2` farthest/diverse bridge representatives.
///
/// Symmetrized and sorted canonically via `BTreeSet` (ZERO `HashSet`).
pub fn build_phylo_k_edges(tree0: &GuideTree, n: usize, k_neighbors: usize) -> Vec<(usize, usize)> {
    if n <= 1 {
        return Vec::new();
    }
    if n <= k_neighbors + 1 {
        let mut all = Vec::with_capacity(n * (n - 1) / 2);
        for i in 0..n {
            for j in (i + 1)..n {
                all.push((i, j));
            }
        }
        return all;
    }

    let pat = tree0.patristic_distances(n);

    // Partition T_0 into up to 8 balanced clades via recursive splitting of largest clade
    let target_clades = 8usize.min(n);
    let mut clade_nodes: Vec<&GuideNode> = vec![&tree0.root];
    while clade_nodes.len() < target_clades {
        let mut best_pos = None;
        let mut best_key = (0usize, usize::MAX);
        for (pos, nd) in clade_nodes.iter().enumerate() {
            if let GuideNode::Internal { leaves, .. } = nd {
                let key = (leaves.len(), nd.min_leaf());
                if best_pos.is_none()
                    || key.0 > best_key.0
                    || (key.0 == best_key.0 && key.1 < best_key.1)
                {
                    best_key = key;
                    best_pos = Some(pos);
                }
            }
        }
        let Some(pos) = best_pos else {
            break;
        };
        let split_nd = clade_nodes.remove(pos);
        if let GuideNode::Internal { left, right, .. } = split_nd {
            clade_nodes.push(left.as_ref());
            clade_nodes.push(right.as_ref());
        }
    }

    // Pick deterministic medoid per clade (minimizing sum of patristic distances within clade)
    let mut medoids: Vec<usize> = Vec::with_capacity(clade_nodes.len());
    for nd in &clade_nodes {
        match nd {
            GuideNode::Leaf(id) => medoids.push(*id),
            GuideNode::Internal { leaves, .. } => {
                let mut best_leaf = leaves[0];
                let mut best_sum = f64::INFINITY;
                for &u in leaves {
                    let s: f64 = leaves.iter().map(|&v| pat[u * n + v]).sum();
                    if s < best_sum - 1e-12 || ((s - best_sum).abs() <= 1e-12 && u < best_leaf) {
                        best_sum = s;
                        best_leaf = u;
                    }
                }
                medoids.push(best_leaf);
            }
        }
    }
    medoids.sort_unstable();
    medoids.dedup();

    let k_loc = (k_neighbors / 2).max(2);
    let k_div = k_neighbors
        .saturating_sub(k_loc + medoids.len())
        .max(2);

    let mut edge_set: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut nbrs: Vec<(f64, usize)> = Vec::with_capacity(n - 1);

    for x in 0..n {
        nbrs.clear();
        for y in 0..n {
            if y != x {
                nbrs.push((pat[x * n + y], y));
            }
        }
        nbrs.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));

        // 1. K_loc nearest patristic neighbors
        for &(_, y) in nbrs.iter().take(k_loc) {
            let e = if x < y { (x, y) } else { (y, x) };
            edge_set.insert(e);
        }

        // 2. All clade medoids (guarantees diameter <= 2)
        for &m in &medoids {
            if m != x {
                let e = if x < m { (x, m) } else { (m, x) };
                edge_set.insert(e);
            }
        }

        // 3. K_div farthest/diverse bridge anchors
        let mut added_div = 0usize;
        for &(_, y) in nbrs.iter().rev() {
            if added_div >= k_div {
                break;
            }
            let e = if x < y { (x, y) } else { (y, x) };
            if edge_set.insert(e) {
                added_div += 1;
            }
        }
    }

    edge_set.into_iter().collect()
}

/// Shared execution core for Tier A (complete `K_N`) and Tier B (sparse Phylo-`K`).
#[allow(clippy::too_many_arguments)]
fn run_graph_alignment_tier(
    genes: &[DiscoveredGene],
    obs_seqs: &[Vec<CodonObs>],
    pi_seqs: &[Vec<f64>],
    structs: &[StructuralProfile],
    kmer_dists: &[f64],
    edges: Vec<(usize, usize)>,
    is_complete: bool,
    tier: ScalingTier,
    model: &FamilyCodonModel,
    aa_ctmc: &ReversibleCtmc,
    gcode: &GeneticCode,
    lg_lo: &[f32; NUM_AA * NUM_AA],
    params: &ScalingRunParams,
) -> ScalingAlignOutput {
    let n = genes.len();
    let seq_lens: Vec<usize> = genes.iter().map(|g| g.codons.len()).collect();
    let n_pairs_computed = edges.len();

    // 1. Parallel canonical symmetric Pair-HMMs across active edges
    let pair_outs: Vec<(usize, usize, SparsePostCsr, SparsePostCsr, f64)> = edges
        .par_iter()
        .map(|&(u, v)| {
            let out = pair_hmm_v2_symmetric(
                u,
                &genes[u],
                &obs_seqs[u],
                &structs[u],
                &pi_seqs[u],
                v,
                &genes[v],
                &obs_seqs[v],
                &structs[v],
                &pi_seqs[v],
                model,
                gcode,
                lg_lo,
                kmer_dists[u * n + v],
                &params.hmm_cfg,
            );
            (u, v, out.csr_ab, out.csr_ba, out.dist.tau_aa)
        })
        .collect();

    // 2. Deterministic sequential collection of CSR graph and exact tau_AA distances
    let mut edge_data = Vec::with_capacity(n_pairs_computed);
    let mut known_tau_edges = Vec::with_capacity(n_pairs_computed);
    let mut dist_sum = 0.0f64;

    for (u, v, csr_uv, csr_vu, tau_aa) in pair_outs {
        let clean_tau = if tau_aa.is_finite() {
            tau_aa.clamp(0.005, 8.0)
        } else {
            1.0
        };
        dist_sum += clean_tau;
        known_tau_edges.push((u, v, clean_tau));
        edge_data.push((u, v, csr_uv, csr_vu));
    }

    let mean_aa_dist = if n_pairs_computed > 0 {
        dist_sum / (n_pairs_computed as f64)
    } else {
        0.0
    };

    let raw_graph = SparsePostGraph::from_edges(n, seq_lens.clone(), edge_data);

    // 3. Complete tau_AA distance matrix (exact for Tier A, shortest-path imputed for Tier B)
    let tau_aa_dists = if is_complete {
        let mut d = vec![0.0f64; n * n];
        for &(u, v, t) in &known_tau_edges {
            d[u * n + v] = t;
            d[v * n + u] = t;
        }
        d
    } else {
        impute_sparse_distances(n, &known_tau_edges, kmer_dists)
    };

    // 4. BIONJ guide tree strictly in tau_AA units (RT-06) + GSC clade weights
    let guide_tree = build_bionj_tree(&tau_aa_dists, n);
    let seq_weights = gsc_weights(&guide_tree, n);

    // 5. 2-round Presence-Conditioned Phylogenetic Consistency (PC-DW-PCT)
    let cons_graph = if n >= 3 && params.consistency_rounds > 0 {
        run_pc_dw_pct(
            &raw_graph,
            &tau_aa_dists,
            &seq_weights,
            params.consistency_rounds,
            params.path_alpha,
            params.hmm_cfg.min_posterior,
            params.hmm_cfg.max_row_entries,
        )
    } else {
        raw_graph.clone()
    };
    drop(raw_graph); // Free raw CSRs before profile assembly & refinement

    // 6. Progressive Balanced-MEA alignment along BIONJ tree
    let init_msa = progressive_align_v2(
        &guide_tree,
        &cons_graph,
        structs,
        &seq_weights,
        &seq_lens,
        params.mea_tau,
        params.gap_smooth,
    );

    // 7. Deterministic Tree-Edge Hybrid Plan-7 Felsenstein + HWM + Strict Polish Refinement
    let (final_msa, global_expected_accuracy) = if n >= 3 && params.max_refine_sweeps > 0 {
        iterative_refinement_v2(
            init_msa,
            &guide_tree,
            &cons_graph,
            genes,
            obs_seqs,
            pi_seqs,
            structs,
            gcode,
            aa_ctmc,
            &model.params.pi_aa,
            &seq_weights,
            params.mea_tau,
            params.gap_smooth,
            params.profile_weight,
            params.max_refine_sweeps,
        )
    } else {
        let ea = crate::align::refine::compute_global_ea_v2(
            &init_msa,
            &cons_graph,
            &seq_weights,
            params.mea_tau,
        );
        (init_msa, ea)
    };

    let column_confidence =
        compute_column_confidence_v2(&final_msa, &cons_graph, &seq_weights);

    ScalingAlignOutput {
        msa: final_msa,
        column_confidence,
        global_expected_accuracy,
        guide_tree,
        seq_weights,
        mean_aa_dist,
        scaling_tier: tier,
        n_pairs_computed,
        tau_aa_dists,
    }
}

/// Deterministically selects `M` diverse, preferably full-length & undamaged medoid
/// backbone sequences via greedy farthest-first + 1-step k-medoids refinement (`spec_02` §5.2).
pub fn select_backbone_medoids(
    genes: &[DiscoveredGene],
    kmer_dists: &[f64],
    target_m: usize,
) -> Vec<usize> {
    let n = genes.len();
    let m = target_m.min(n).max(2.min(n));
    if m >= n {
        return (0..n).collect();
    }

    let mut lens: Vec<usize> = genes.iter().map(|g| g.codons.len()).collect();
    lens.sort_unstable();
    let med_len = (lens[lens.len() / 2].max(1)) as f64;

    let is_clean: Vec<bool> = genes
        .iter()
        .map(|g| {
            let l = g.codons.len() as f64;
            g.frameshifts.is_empty()
                && !g.partial_5p
                && !g.partial_3p
                && l >= 0.75 * med_len
                && l <= 1.25 * med_len
                && !g.codons.is_empty()
        })
        .collect();

    // Seed 0: overall medoid preferring clean sequences
    let mut seed0 = 0usize;
    let mut best_clean_flag = false;
    let mut best_sum = f64::INFINITY;
    for i in 0..n {
        let s: f64 = (0..n).map(|j| kmer_dists[i * n + j]).sum();
        let cl = is_clean[i];
        let better = if cl != best_clean_flag {
            cl
        } else if (s - best_sum).abs() <= 1e-12 {
            i < seed0
        } else {
            s < best_sum
        };
        if i == 0 || better {
            best_clean_flag = cl;
            best_sum = s;
            seed0 = i;
        }
    }

    let mut centers = Vec::with_capacity(m);
    let mut chosen = vec![false; n];
    centers.push(seed0);
    chosen[seed0] = true;

    let mut min_dist = vec![f64::INFINITY; n];
    for i in 0..n {
        min_dist[i] = kmer_dists[i * n + seed0];
    }

    while centers.len() < m {
        let mut best_i = usize::MAX;
        let mut best_is_clean = false;
        let mut best_d = -1.0f64;

        for i in 0..n {
            if chosen[i] {
                continue;
            }
            let cl = is_clean[i];
            let d = min_dist[i];
            let better = if best_i == usize::MAX {
                true
            } else if cl != best_is_clean {
                cl
            } else if (d - best_d).abs() <= 1e-12 {
                i < best_i
            } else {
                d > best_d
            };
            if better {
                best_i = i;
                best_is_clean = cl;
                best_d = d;
            }
        }
        if best_i == usize::MAX {
            break;
        }
        centers.push(best_i);
        chosen[best_i] = true;
        for i in 0..n {
            let d = kmer_dists[i * n + best_i];
            if d < min_dist[i] {
                min_dist[i] = d;
            }
        }
    }

    // 1-step k-medoids refinement: snap each cluster center to its cleanest internal medoid
    let k = centers.len();
    let mut clusters: Vec<Vec<usize>> = vec![Vec::new(); k];
    for i in 0..n {
        let mut best_c = 0usize;
        let mut best_d = f64::INFINITY;
        for (ci, &ctr) in centers.iter().enumerate() {
            let d = kmer_dists[i * n + ctr];
            if d < best_d - 1e-12 || ((d - best_d).abs() <= 1e-12 && ctr < centers[best_c]) {
                best_d = d;
                best_c = ci;
            }
        }
        clusters[best_c].push(i);
    }

    let mut medoids: Vec<usize> = Vec::with_capacity(k);
    let mut used = vec![false; n];
    for (ci, members) in clusters.iter().enumerate() {
        if members.is_empty() {
            let c = centers[ci];
            if !used[c] {
                used[c] = true;
                medoids.push(c);
            }
            continue;
        }
        let mut best_u = usize::MAX;
        let mut best_cl = false;
        let mut best_s = f64::INFINITY;
        for &u in members {
            if used[u] {
                continue;
            }
            let cl = is_clean[u];
            let s: f64 = members.iter().map(|&v| kmer_dists[u * n + v]).sum();
            let better = if best_u == usize::MAX {
                true
            } else if cl != best_cl {
                cl
            } else if (s - best_s).abs() <= 1e-12 {
                u < best_u
            } else {
                s < best_s
            };
            if better {
                best_u = u;
                best_cl = cl;
                best_s = s;
            }
        }
        if best_u != usize::MAX {
            used[best_u] = true;
            medoids.push(best_u);
        }
    }

    medoids.sort_unstable();
    medoids.dedup();
    medoids
}

/// Fast deterministic pairwise LG Needleman-Wunsch for short inter-backbone insertion runs
/// (reconciles co-located query insertions in Tier C slots).
fn align_short_run_to_center(
    center_aas: &[u8],
    run_aas: &[u8],
    lg_lo: &[f32; NUM_AA * NUM_AA],
) -> Vec<Option<usize>> {
    let lc = center_aas.len();
    let lr = run_aas.len();
    if lc == 0 || lr == 0 {
        return vec![None; lr];
    }

    let w = lr + 1;
    let gap_o = -2.2f32;
    let gap_e = -0.35f32;
    let neg = -1e12f32;

    let mut dm = vec![neg; (lc + 1) * w];
    let mut dx = vec![neg; (lc + 1) * w];
    let mut dy = vec![neg; (lc + 1) * w];
    let mut tb_m = vec![0u8; (lc + 1) * w];
    let mut tb_x = vec![0u8; (lc + 1) * w];
    let mut tb_y = vec![0u8; (lc + 1) * w];

    dm[0] = 0.0;
    for i in 1..=lc {
        dx[i * w] = gap_o * 0.5 + ((i - 1) as f32) * gap_e;
        tb_x[i * w] = if i == 1 { 0 } else { 1 };
    }
    for j in 1..=lr {
        dy[j] = gap_o * 0.5 + ((j - 1) as f32) * gap_e;
        tb_y[j] = if j == 1 { 0 } else { 2 };
    }

    for i in 1..=lc {
        let ac = center_aas[i - 1];
        let row = i * w;
        let prow = (i - 1) * w;
        for j in 1..=lr {
            let ar = run_aas[j - 1];
            let idx = row + j;
            let pm = dm[prow + j - 1];
            let px = dx[prow + j - 1];
            let py = dy[prow + j - 1];
            let (bp, dp) = if pm >= px && pm >= py {
                (pm, 0u8)
            } else if px >= py {
                (px, 1u8)
            } else {
                (py, 2u8)
            };
            let sc = if ac < 20 && ar < 20 {
                lg_lo[(ac as usize) * NUM_AA + (ar as usize)]
            } else {
                0.0
            };
            dm[idx] = bp + sc;
            tb_m[idx] = dp;

            let xm = dm[prow + j] + gap_o;
            let xx = dx[prow + j] + gap_e;
            if xx >= xm {
                dx[idx] = xx;
                tb_x[idx] = 1;
            } else {
                dx[idx] = xm;
                tb_x[idx] = 0;
            }

            let ym = dm[row + j - 1] + gap_o;
            let yy = dy[row + j - 1] + gap_e;
            if yy >= ym {
                dy[idx] = yy;
                tb_y[idx] = 2;
            } else {
                dy[idx] = ym;
                tb_y[idx] = 0;
            }
        }
    }

    let end = lc * w + lr;
    let mut st = if dm[end] >= dx[end] && dm[end] >= dy[end] {
        0u8
    } else if dx[end] >= dy[end] {
        1u8
    } else {
        2u8
    };

    let mut map_run_to_center = vec![None; lr];
    let mut i = lc;
    let mut j = lr;
    while i > 0 || j > 0 {
        if i == 0 {
            j -= 1;
            continue;
        }
        if j == 0 {
            i -= 1;
            continue;
        }
        let idx = i * w + j;
        match st {
            0 => {
                map_run_to_center[j - 1] = Some(i - 1);
                st = tb_m[idx];
                i -= 1;
                j -= 1;
            }
            1 => {
                st = tb_x[idx];
                i -= 1;
            }
            _ => {
                st = tb_y[idx];
                j -= 1;
            }
        }
    }
    map_run_to_center
}

/// Reconciles co-located query insertion runs inside a single inter-backbone slot.
/// Returns `(slot_width, Vec<(query_id, Vec<Option<u32>>)>)` with guaranteed exact residue
/// preservation for every participating query.
fn reconcile_insertion_slot(
    runs: &[(usize, Vec<u32>)],
    genes: &[DiscoveredGene],
    lg_lo: &[f32; NUM_AA * NUM_AA],
) -> (usize, Vec<(usize, Vec<Option<u32>>)>) {
    if runs.is_empty() {
        return (0, Vec::new());
    }
    if runs.len() == 1 {
        let (q, ref pos_list) = runs[0];
        let row: Vec<Option<u32>> = pos_list.iter().map(|&p| Some(p)).collect();
        return (pos_list.len(), vec![(q, row)]);
    }

    let max_len = runs.iter().map(|(_, r)| r.len()).max().unwrap_or(0);
    if max_len <= 1 || runs.len() > 64 || max_len > 128 {
        // Fast O(sum_len) left-aligned stacking for single-codon or very large/long slots
        let mut out = Vec::with_capacity(runs.len());
        for (q, pos_list) in runs {
            let mut row = vec![None; max_len];
            for (k, &p) in pos_list.iter().enumerate() {
                row[k] = Some(p);
            }
            out.push((*q, row));
        }
        return (max_len, out);
    }

    // Center-star deterministic LG sub-alignment against longest run (tie-break smallest q)
    let mut center_idx = 0usize;
    for (idx, (q, r)) in runs.iter().enumerate() {
        if r.len() > runs[center_idx].1.len()
            || (r.len() == runs[center_idx].1.len() && *q < runs[center_idx].0)
        {
            center_idx = idx;
        }
    }
    let (center_q, ref center_pos) = runs[center_idx];
    let lc = center_pos.len();
    let center_aas: Vec<u8> = center_pos
        .iter()
        .map(|&p| genes[center_q].codons[p as usize].aa)
        .collect();

    // Align each non-center run to the center run
    let mut per_run_aligned: Vec<Vec<Option<u32>>> = vec![vec![None; lc]; runs.len()];
    let mut per_run_subgaps: Vec<Vec<Vec<u32>>> = vec![vec![Vec::new(); lc + 1]; runs.len()];

    for k in 0..lc {
        per_run_aligned[center_idx][k] = Some(center_pos[k]);
    }

    for (ri, &(q, ref r_pos)) in runs.iter().enumerate() {
        if ri == center_idx {
            continue;
        }
        let r_aas: Vec<u8> = r_pos
            .iter()
            .map(|&p| genes[q].codons[p as usize].aa)
            .collect();
        let mapping = align_short_run_to_center(&center_aas, &r_aas, lg_lo);
        let mut cur_subgap = 0usize;
        for (j, &pos) in r_pos.iter().enumerate() {
            if let Some(c_pos) = mapping[j] {
                per_run_aligned[ri][c_pos] = Some(pos);
                cur_subgap = c_pos + 1;
            } else {
                per_run_subgaps[ri][cur_subgap].push(pos);
            }
        }
    }

    let mut subgap_widths = vec![0usize; lc + 1];
    for g in 0..=lc {
        let mut w = 0usize;
        for ri in 0..runs.len() {
            w = w.max(per_run_subgaps[ri][g].len());
        }
        subgap_widths[g] = w;
    }

    let total_w: usize = lc + subgap_widths.iter().sum::<usize>();
    let mut out = Vec::with_capacity(runs.len());
    for (ri, &(q, _)) in runs.iter().enumerate() {
        let mut row = Vec::with_capacity(total_w);
        for g in 0..=lc {
            let sw = subgap_widths[g];
            let ins = &per_run_subgaps[ri][g];
            for k in 0..sw {
                row.push(ins.get(k).copied());
            }
            if g < lc {
                row.push(per_run_aligned[ri][g]);
            }
        }
        out.push((q, row));
    }

    (total_w, out)
}

/// Tier C (`N > 80`): Medoid Backbone (`M = cfg.max_backbone`) + Hierarchical Clade Plan-7
/// Profile-HMM Query Placement (`O(N * L * W_prof)` time & `O(N * L)` query memory).
#[allow(clippy::too_many_arguments)]
fn run_tier_c_backbone(
    genes: &[DiscoveredGene],
    obs_seqs: &[Vec<CodonObs>],
    pi_seqs: &[Vec<f64>],
    structs: &[StructuralProfile],
    kmer_dists: &[f64],
    backbone_size: usize,
    k_neighbors: usize,
    model: &FamilyCodonModel,
    aa_ctmc: &ReversibleCtmc,
    gcode: &GeneticCode,
    lg_lo: &[f32; NUM_AA * NUM_AA],
    params: &ScalingRunParams,
) -> ScalingAlignOutput {
    let n = genes.len();
    let backbone_ids = select_backbone_medoids(genes, kmer_dists, backbone_size);
    let m = backbone_ids.len();

    let mut is_backbone = vec![false; n];
    for &bid in &backbone_ids {
        is_backbone[bid] = true;
    }
    let query_ids: Vec<usize> = (0..n).filter(|&i| !is_backbone[i]).collect();

    // Extract backbone subsets in deterministic canonical order
    let back_genes: Vec<DiscoveredGene> = backbone_ids.iter().map(|&i| genes[i].clone()).collect();
    let back_obs: Vec<Vec<CodonObs>> = backbone_ids.iter().map(|&i| obs_seqs[i].clone()).collect();
    let back_pi: Vec<Vec<f64>> = backbone_ids.iter().map(|&i| pi_seqs[i].clone()).collect();
    let back_structs: Vec<StructuralProfile> =
        backbone_ids.iter().map(|&i| structs[i].clone()).collect();

    let mut back_kmer = vec![0.0f64; m * m];
    for bi in 0..m {
        for bj in 0..m {
            back_kmer[bi * m + bj] = kmer_dists[backbone_ids[bi] * n + backbone_ids[bj]];
        }
    }

    // Align M-sequence backbone using Tier A (if M <= 16) or Tier B (Phylo-K)
    let (back_edges, back_complete) = if m <= 16 {
        let mut all = Vec::with_capacity(m * (m - 1) / 2);
        for i in 0..m {
            for j in (i + 1)..m {
                all.push((i, j));
            }
        }
        (all, true)
    } else {
        let t0_back = build_bionj_tree(&back_kmer, m);
        (build_phylo_k_edges(&t0_back, m, k_neighbors), false)
    };

    let back_out = run_graph_alignment_tier(
        &back_genes,
        &back_obs,
        &back_pi,
        &back_structs,
        &back_kmer,
        back_edges,
        back_complete,
        ScalingTier::TierBSparseGraph { k_neighbors },
        model,
        aa_ctmc,
        gcode,
        lg_lo,
        params,
    );
    let m_back = back_out.msa.num_cols();

    // Build hierarchical clade Plan-7 Felsenstein Profile-HMM ensemble (up to 25 nested clades)
    let clade_leaf_sets = back_out.guide_tree.extract_hierarchical_clades(25, 4);
    let back_gene_refs: Vec<&DiscoveredGene> = back_genes.iter().collect();
    let back_struct_refs: Vec<&StructuralProfile> = back_structs.iter().collect();

    let clades: Vec<CladeProfile> = clade_leaf_sets
        .par_iter()
        .enumerate()
        .map(|(cid, local_leaves)| {
            CladeProfile::build(
                cid,
                local_leaves,
                &backbone_ids,
                &back_out.msa.rows,
                &back_out.guide_tree.root,
                &back_gene_refs,
                &back_obs,
                &back_pi,
                &back_struct_refs,
                &back_out.seq_weights,
                &back_out.tau_aa_dists,
                aa_ctmc,
                &model.params.pi_aa,
                gcode,
            )
        })
        .collect();

    // Parallel query placement against top-3 closest clade Plan-7 Profile-HMMs
    let placements: Vec<(usize, crate::align::felsenstein_profile::QueryPlacement)> = query_ids
        .par_iter()
        .map(|&q| {
            let mut ranked: Vec<(f64, usize)> = clades
                .iter()
                .map(|cl| (kmer_dists[q * n + cl.medoid_global_idx], cl.clade_id))
                .collect();
            ranked.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
            let top_k = ranked.len().min(3);

            let mut best_pl: Option<crate::align::felsenstein_profile::QueryPlacement> = None;
            let mut best_cid = usize::MAX;
            for &(d_est, cid) in &ranked[..top_k] {
                let pl = place_query_on_clade_profile(
                    &obs_seqs[q],
                    &pi_seqs[q],
                    &structs[q],
                    &clades[cid],
                    d_est,
                    aa_ctmc,
                    &model.params.pi_aa,
                    gcode,
                    params.mea_tau,
                );
                let better = match &best_pl {
                    None => true,
                    Some(prev) => {
                        pl.log_lik > prev.log_lik + 1e-12
                            || ((pl.log_lik - prev.log_lik).abs() <= 1e-12 && cid < best_cid)
                    }
                };
                if better {
                    best_pl = Some(pl);
                    best_cid = cid;
                }
            }
            let final_pl = best_pl.unwrap_or_else(|| {
                crate::align::felsenstein_profile::QueryPlacement {
                    log_lik: 0.0,
                    col_of_query: vec![None; genes[q].codons.len()],
                    pos_conf: vec![0.5; genes[q].codons.len()],
                }
            });
            (q, final_pl)
        })
        .collect();

    // Partition query matches onto backbone columns and query insertions into m_back + 1 slots
    let mut query_back_cells: Vec<Vec<(usize, u32, f32)>> = vec![Vec::new(); m_back];
    let mut slot_runs: Vec<Vec<(usize, Vec<u32>)>> = vec![Vec::new(); m_back + 1];
    let mut query_match_ea = 0.0f64;

    for (q, pl) in &placements {
        let mut cur_slot = 0usize;
        let mut cur_ins: Vec<u32> = Vec::new();
        for (i, &col_opt) in pl.col_of_query.iter().enumerate() {
            match col_opt {
                Some(c) => {
                    if !cur_ins.is_empty() {
                        slot_runs[cur_slot].push((*q, std::mem::take(&mut cur_ins)));
                    }
                    let conf = pl.pos_conf[i];
                    query_back_cells[c].push((*q, i as u32, conf));
                    query_match_ea += conf as f64;
                    cur_slot = c + 1;
                }
                None => {
                    cur_ins.push(i as u32);
                }
            }
        }
        if !cur_ins.is_empty() {
            slot_runs[cur_slot].push((*q, cur_ins));
        }
    }

    // Reconcile inter-backbone insertion slots deterministically in parallel
    let reconciled_slots: Vec<(usize, Vec<(usize, Vec<Option<u32>>)>)> = slot_runs
        .par_iter()
        .map(|runs| reconcile_insertion_slot(runs, genes, lg_lo))
        .collect();

    let total_cols: usize = m_back + reconciled_slots.iter().map(|(w, _)| *w).sum::<usize>();
    let mut unified_rows: Vec<Vec<Option<u32>>> = vec![vec![None; total_cols]; n];
    let mut column_confidence = Vec::with_capacity(total_cols);

    let mut out_col = 0usize;
    for slot_idx in 0..=m_back {
        let (sw, ref slot_entries) = reconciled_slots[slot_idx];
        if sw > 0 {
            for (q, sub_row) in slot_entries {
                for k in 0..sw {
                    unified_rows[*q][out_col + k] = sub_row[k];
                }
            }
            for _ in 0..sw {
                column_confidence.push(0.5f32);
            }
            out_col += sw;
        }
        if slot_idx < m_back {
            // Copy backbone column
            for (bi, &bid) in backbone_ids.iter().enumerate() {
                unified_rows[bid][out_col] = back_out.msa.rows[bi][slot_idx];
            }
            // Copy placed query residues
            let mut q_conf_sum = 0.0f64;
            let q_entries = &query_back_cells[slot_idx];
            for &(q, pos, conf) in q_entries {
                unified_rows[q][out_col] = Some(pos);
                q_conf_sum += conf as f64;
            }
            let back_c = back_out.column_confidence[slot_idx] as f64;
            let col_c = if q_entries.is_empty() {
                back_c
            } else {
                let q_mean = q_conf_sum / (q_entries.len() as f64);
                (m as f64 * back_c + q_entries.len() as f64 * q_mean)
                    / ((m + q_entries.len()) as f64)
            };
            column_confidence.push(col_c.clamp(0.0, 1.0) as f32);
            out_col += 1;
        }
    }

    // Build full N-leaf distance matrix (using exact backbone tau_aa where computed) & guide tree
    let mut full_dists = kmer_dists.to_vec();
    for bi in 0..m {
        for bj in 0..m {
            full_dists[backbone_ids[bi] * n + backbone_ids[bj]] = back_out.tau_aa_dists[bi * m + bj];
        }
    }
    let full_tree = build_bionj_tree(&full_dists, n);
    let full_weights = gsc_weights(&full_tree, n);

    ScalingAlignOutput {
        msa: Msa { rows: unified_rows },
        column_confidence,
        global_expected_accuracy: back_out.global_expected_accuracy
            + query_match_ea / (n.max(1) as f64),
        guide_tree: full_tree,
        seq_weights: full_weights,
        mean_aa_dist: back_out.mean_aa_dist,
        scaling_tier: ScalingTier::TierCBackbone {
            backbone_size: m,
            k_neighbors,
        },
        n_pairs_computed: back_out.n_pairs_computed,
        tau_aa_dists: full_dists,
    }
}

/// Top-level 3-tier scaling dispatcher operating strictly on canonical-ordered inputs (`N >= 2`).
#[allow(clippy::too_many_arguments)]
pub fn run_scaling_alignment(
    genes: &[DiscoveredGene],
    obs_seqs: &[Vec<CodonObs>],
    pi_seqs: &[Vec<f64>],
    structs: &[StructuralProfile],
    kmer_dists: &[f64],
    model: &FamilyCodonModel,
    aa_ctmc: &ReversibleCtmc,
    gcode: &GeneticCode,
    lg_lo: &[f32; NUM_AA * NUM_AA],
    params: &ScalingRunParams,
) -> ScalingAlignOutput {
    let n = genes.len();
    let tier = ScalingTier::select(n, params.phylo_k, params.max_backbone);

    match tier {
        ScalingTier::TierAExact => {
            let mut edges = Vec::with_capacity(n * (n - 1) / 2);
            for i in 0..n {
                for j in (i + 1)..n {
                    edges.push((i, j));
                }
            }
            run_graph_alignment_tier(
                genes,
                obs_seqs,
                pi_seqs,
                structs,
                kmer_dists,
                edges,
                true,
                tier,
                model,
                aa_ctmc,
                gcode,
                lg_lo,
                params,
            )
        }
        ScalingTier::TierBSparseGraph { k_neighbors } => {
            let tree0 = build_bionj_tree(kmer_dists, n);
            let edges = build_phylo_k_edges(&tree0, n, k_neighbors);
            run_graph_alignment_tier(
                genes,
                obs_seqs,
                pi_seqs,
                structs,
                kmer_dists,
                edges,
                false,
                tier,
                model,
                aa_ctmc,
                gcode,
                lg_lo,
                params,
            )
        }
        ScalingTier::TierCBackbone {
            backbone_size,
            k_neighbors,
        } => run_tier_c_backbone(
            genes,
            obs_seqs,
            pi_seqs,
            structs,
            kmer_dists,
            backbone_size,
            k_neighbors,
            model,
            aa_ctmc,
            gcode,
            lg_lo,
            params,
        ),
    }
}
