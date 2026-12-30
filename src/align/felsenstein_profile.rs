//! Plan-7 Consensus-Column Re-Rooted Family-LG Felsenstein Profile-Profile HMM (`RT-06`,
//! `RT-07`, `RT-09`, `RT-11`, `RT-20`, Patch U2) + Standalone Clade Profile-HMMs for
//! Tier C query placement (`scaling.rs`).
//!
//! Key mathematical properties:
//! 1. Parameterized strictly with `FamilyCodonModel`'s own family-equilibrium generator
//!    `Q^{LG(pi_aa)}` and `pi_aa` (`RT-06`), guaranteeing exact Bayes null calibration
//!    `E_{H0}[exp(S_Fels)] == 1.000000`.
//! 2. Re-roots subtrees directly at attachment nodes `u` and `v` of any cut edge
//!    `e = (u, v)` of the unrooted `2N - 3` guide tree (zero non-monophyletic distortion).
//! 3. Extracts Plan-7 ancestral consensus columns (`occ >= 0.50`) so derived insertions /
//!    spacers never distort profile gap-open boundaries.
//! 4. Evaluates exact 20-state AA likelihoods via `aa_obs_likelihood` for intact, IUPAC,
//!    `-1`/`-2` damaged frameshift codons, and `Unknown`/premature stops (zero OOB panics).
//! 5. Combines PSGC with structural & column-entropy gap priors via `combine_profile_gap_perm`
//!    renormalized strictly to mean `1.0` (`RT-11`).
//! 6. Provides degree-balanced Tier B cross-edge weights `W_AB(x, y) = w_x w_y / sqrt(deg_B(x) deg_A(y))`
//!    (`RT-20`).

use crate::align::consistency::SparsePostGraph;
use crate::align::mea_profile::SubProfile;
use crate::align::pair_hmm::{
    banded_pair_hmm_with_autowiden, BandCorridor, SparsePostCsr, TkfHmmParams,
};
use crate::align::tree::{GuideNode, UnrootedTree};
use crate::genetic_code::{CodonObs, DiscoveredGene, GeneticCode, NUM_AA};
use crate::models::codon_ctmc::aa_obs_likelihood;
use crate::models::linalg::ReversibleCtmc;
use crate::models::structure::{combine_profile_gap_perm, StructuralProfile};

/// Output of Plan-7 Consensus-Column Re-Rooted Felsenstein Profile-Profile Forward-Backward.
#[derive(Clone, Debug)]
pub struct ProfilePosteriorResult {
    /// Match posteriors `P_prof(c_A ~ c_B)` indexed in full sub-MSA coordinates `(0..ma, 0..mb)`.
    pub p_prof: SparsePostCsr,
    /// Unaligned marginals `U_prof_A[c_A]` (1.0 for derived non-consensus columns).
    pub u_prof_a: Vec<f64>,
    /// Unaligned marginals `U_prof_B[c_B]` (1.0 for derived non-consensus columns).
    pub u_prof_b: Vec<f64>,
    /// Completeness-weighted clade occupancies `o_A[c_A]` in `[0, 1]`.
    pub occ_a: Vec<f64>,
    /// Completeness-weighted clade occupancies `o_B[c_B]` in `[0, 1]`.
    pub occ_b: Vec<f64>,
    /// Mask indicating Plan-7 ancestral consensus columns in sub-MSA A.
    pub is_cons_a: Vec<bool>,
    /// Mask indicating Plan-7 ancestral consensus columns in sub-MSA B.
    pub is_cons_b: Vec<bool>,
}

/// Degree-balanced cross-edge entry connecting `left.seq_ids[li]` and `right.seq_ids[rj]`.
#[derive(Clone, Copy, Debug)]
pub struct BalancedCrossEdge {
    pub li: usize,
    pub rj: usize,
    pub edge_id: usize,
    /// True iff `left.seq_ids[li] < right.seq_ids[rj]` (so `fwd[edge_id]` is `left -> right`).
    pub left_lt_right: bool,
    /// Normalized degree-balanced weight summing strictly to `1.0` over all active cross-edges.
    pub weight: f64,
}

/// Computes degree-balanced cross-edge weights `W_AB(x, y) ∝ w_x * w_y / sqrt(deg_B(x) * deg_A(y))`
/// across all active edges `(x, y) in (A x B) ∩ E` (`RT-20` / Patch U2).
///
/// Identically reduces to standard `w_x * w_y / (sum w_x * sum w_y)` on complete Tier A graphs
/// while eliminating 4x–8x clade-medoid over-weighting on sparse Tier B graphs.
pub fn compute_degree_balanced_cross_edges(
    ids_a: &[usize],
    ids_b: &[usize],
    graph: &SparsePostGraph,
    seq_weights: &[f64],
) -> Vec<BalancedCrossEdge> {
    let nl = ids_a.len();
    let nr = ids_b.len();
    if nl == 0 || nr == 0 {
        return Vec::new();
    }

    let mut raw: Vec<(usize, usize, usize, bool)> = Vec::new();
    let mut deg_b = vec![0usize; nl];
    let mut deg_a = vec![0usize; nr];

    for (li, &x) in ids_a.iter().enumerate() {
        for (rj, &y) in ids_b.iter().enumerate() {
            if let Some((eid, x_lt_y)) = graph.find_edge(x, y) {
                raw.push((li, rj, eid, x_lt_y));
                deg_b[li] += 1;
                deg_a[rj] += 1;
            }
        }
    }

    if raw.is_empty() {
        return Vec::new();
    }

    let mut total_w = 0.0f64;
    let mut out = Vec::with_capacity(raw.len());
    for (li, rj, eid, x_lt_y) in raw {
        let wx = seq_weights[ids_a[li]].max(1e-12);
        let wy = seq_weights[ids_b[rj]].max(1e-12);
        let denom = ((deg_b[li] * deg_a[rj]) as f64).sqrt().max(1.0);
        let wt = (wx * wy) / denom;
        total_w += wt;
        out.push(BalancedCrossEdge {
            li,
            rj,
            edge_id: eid,
            left_lt_right: x_lt_y,
            weight: wt,
        });
    }

    let inv_tot = 1.0 / total_w.max(1e-300);
    for e in &mut out {
        e.weight *= inv_tot;
    }
    out
}

/// Computes exact Felsenstein ancestral root posteriors, completeness-weighted occupancies,
/// and normalized column Shannon entropies for sub-MSA `sub` rooted directly at `root_u`
/// with edge `(root_u, blocked_v)` cut.
#[allow(clippy::too_many_arguments)]
fn felsenstein_rerooted_columns(
    genes: &[DiscoveredGene],
    obs_seqs: &[Vec<CodonObs>],
    pi_seqs: &[Vec<f64>],
    gcode: &GeneticCode,
    aa_ctmc: &ReversibleCtmc,
    pi_aa: &[f64; NUM_AA],
    unrooted: &UnrootedTree,
    root_u: usize,
    blocked_v: usize,
    sub: &SubProfile,
    seq_weights: &[f64],
) -> (Vec<[f64; NUM_AA]>, Vec<f64>, Vec<f32>) {
    let m = sub.len;
    if m == 0 {
        return (Vec::new(), Vec::new(), Vec::new());
    }

    let (post_order, children) = unrooted.subtree_postorder(root_u, blocked_v);

    // Precompute 20x20 transition probability matrices P_edge[child_node] once per subtree edge
    let mut p_edge: Vec<Option<[f64; NUM_AA * NUM_AA]>> = vec![None; unrooted.n_nodes];
    for &u in &post_order {
        for &(w, bl) in &children[u] {
            let b_eff = bl.clamp(0.02, 3.5);
            let pv = aa_ctmc.transition_probs(b_eff);
            let mut arr = [0.0f64; NUM_AA * NUM_AA];
            arr.copy_from_slice(&pv);
            p_edge[w] = Some(arr);
        }
    }

    let mut leaf_to_row = vec![usize::MAX; unrooted.n_leaves];
    let mut tot_w = 0.0f64;
    for (li, &sid) in sub.seq_ids.iter().enumerate() {
        if sid < unrooted.n_leaves {
            leaf_to_row[sid] = li;
            tot_w += seq_weights[sid];
        }
    }
    let inv_tot_w = 1.0 / tot_w.max(1e-12);
    let inv_ln20 = 1.0 / (NUM_AA as f64).ln();

    let mut p_roots = Vec::with_capacity(m);
    let mut occ = Vec::with_capacity(m);
    let mut ent = Vec::with_capacity(m);
    let mut l_node: Vec<Option<[f64; NUM_AA]>> = vec![None; unrooted.n_nodes];

    for c in 0..m {
        // Completeness-weighted clade occupancy (intact = 1.0, Del1 = 2/3, Del2 = 1/3)
        let mut w_occ = 0.0f64;
        for (li, &sid) in sub.seq_ids.iter().enumerate() {
            if let Some(pos) = sub.cols[li][c] {
                let comp =
                    ((genes[sid].codons[pos as usize].real_mask & 0b111).count_ones() as f64) / 3.0;
                w_occ += seq_weights[sid] * comp.max(1.0 / 3.0);
            }
        }
        occ.push((w_occ * inv_tot_w).clamp(0.0, 1.0));

        // Post-order Felsenstein pruning
        for &u in &post_order {
            let ch = &children[u];
            if ch.is_empty() {
                if u < unrooted.n_leaves {
                    let li = leaf_to_row[u];
                    if li != usize::MAX {
                        if let Some(pos) = sub.cols[li][c] {
                            let lv = aa_obs_likelihood(
                                obs_seqs[u][pos as usize],
                                &pi_seqs[u],
                                pi_aa,
                                gcode,
                            );
                            l_node[u] = Some(lv);
                            continue;
                        }
                    }
                }
                l_node[u] = None;
            } else {
                let mut acc: Option<[f64; NUM_AA]> = None;
                for &(w, _) in ch {
                    let Some(lw) = l_node[w] else {
                        continue;
                    };
                    let pw = p_edge[w].as_ref().unwrap();
                    let cur = acc.get_or_insert([1.0f64; NUM_AA]);
                    for r in 0..NUM_AA {
                        let row = &pw[r * NUM_AA..(r + 1) * NUM_AA];
                        let mut s = 0.0f64;
                        for a in 0..NUM_AA {
                            let lwa = lw[a];
                            if lwa != 0.0 {
                                s += row[a] * lwa;
                            }
                        }
                        cur[r] *= s;
                    }
                }
                if let Some(ref mut v) = acc {
                    let mx = v.iter().copied().fold(0.0f64, f64::max);
                    if mx > 0.0 {
                        let inv_mx = 1.0 / mx;
                        for x in v.iter_mut() {
                            *x *= inv_mx;
                        }
                    } else {
                        *v = [1.0f64; NUM_AA];
                    }
                }
                l_node[u] = acc;
            }
        }

        let p_root = match l_node[root_u] {
            Some(lr) => {
                let mut pr = [0.0f64; NUM_AA];
                let mut sp = 0.0f64;
                for r in 0..NUM_AA {
                    let v = pi_aa[r] * lr[r];
                    pr[r] = v;
                    sp += v;
                }
                if sp > 0.0 {
                    let inv_sp = 1.0 / sp;
                    for r in 0..NUM_AA {
                        pr[r] *= inv_sp;
                    }
                    pr
                } else {
                    *pi_aa
                }
            }
            None => *pi_aa,
        };

        let mut h = 0.0f64;
        for &p in &p_root {
            if p > 1e-15 {
                h -= p * p.ln();
            }
        }
        ent.push(((h * inv_ln20).clamp(0.0, 1.0)) as f32);
        p_roots.push(p_root);
    }

    (p_roots, occ, ent)
}

/// Extracts Plan-7 consensus columns (`occ >= 0.50`, fallback `0.25`) and builds unified
/// exact mean-1 profile boundary gap-open permissiveness (`RT-11` / Patch U2).
fn extract_consensus_and_phi(
    sub: &SubProfile,
    occ: &[f64],
    ent: &[f32],
    structs: &[StructuralProfile],
    seq_weights: &[f64],
) -> (Vec<usize>, Vec<f32>) {
    let m = sub.len;
    let mut cons: Vec<usize> = (0..m).filter(|&c| occ[c] >= 0.50 - 1e-9).collect();
    if cons.len() < 5 {
        cons = (0..m).filter(|&c| occ[c] >= 0.25 - 1e-9).collect();
    }
    if cons.is_empty() && m > 0 {
        cons = (0..m).collect();
    }
    let k = cons.len();
    if k == 0 {
        return (cons, vec![1.0f32]);
    }

    // 1. PSGC boundary permissiveness between consecutive consensus columns
    let mut psgc = vec![1.0f32; k + 1];
    for ic in 1..k {
        let skipped = (cons[ic] - cons[ic - 1] - 1).min(2) as f32;
        let min_occ = occ[cons[ic]].min(occ[cons[ic - 1]]) as f32;
        psgc[ic] = (0.85 + 0.35 * skipped + 0.40 * (1.0 - min_occ)).min(1.65);
    }

    // 2. Clade-weighted structural boundary permissiveness mapped to consensus boundaries
    let mut struct_perm = vec![1.0f32; k + 1];
    for ic in 0..=k {
        let mut s_sum = 0.0f64;
        let mut w_sum = 0.0f64;
        for (li, &sid) in sub.seq_ids.iter().enumerate() {
            let st = &structs[sid];
            if st.gap_perm.is_empty() {
                continue;
            }
            let b_opt = if ic < k {
                sub.cols[li][cons[ic]].map(|p| p as usize)
            } else {
                sub.cols[li][cons[k - 1]].map(|p| p as usize + 1)
            };
            if let Some(pos) = b_opt {
                let p = st.gap_perm[pos.min(st.gap_perm.len() - 1)] as f64;
                let w = seq_weights[sid];
                s_sum += w * p;
                w_sum += w;
            }
        }
        if w_sum > 0.0 {
            struct_perm[ic] = (s_sum / w_sum) as f32;
        }
    }

    // 3. Consensus column entropies
    let cons_ent: Vec<f32> = cons.iter().map(|&c| ent[c]).collect();

    // 4. Unified non-double-counting combination normalized strictly to mean 1.0 (RT-11)
    let phi_prof = combine_profile_gap_perm(&psgc, &struct_perm, &cons_ent);
    (cons, phi_prof)
}

/// Runs Plan-7 Consensus-Column Re-Rooted Family-LG Felsenstein Profile-Profile
/// 5-State Double-Affine Forward-Backward across unrooted edge `(u, v, branch_len)`.
#[allow(clippy::too_many_arguments)]
pub fn profile_profile_fb_rerooted(
    genes: &[DiscoveredGene],
    obs_seqs: &[Vec<CodonObs>],
    pi_seqs: &[Vec<f64>],
    structs: &[StructuralProfile],
    gcode: &GeneticCode,
    aa_ctmc: &ReversibleCtmc,
    pi_aa: &[f64; NUM_AA],
    unrooted: &UnrootedTree,
    u: usize,
    v: usize,
    branch_len: f64,
    sub_a: &SubProfile,
    sub_b: &SubProfile,
    seq_weights: &[f64],
) -> ProfilePosteriorResult {
    let ma = sub_a.len;
    let mb = sub_b.len;
    if ma == 0 || mb == 0 {
        return ProfilePosteriorResult {
            p_prof: SparsePostCsr::empty(ma, mb),
            u_prof_a: vec![1.0; ma],
            u_prof_b: vec![1.0; mb],
            occ_a: vec![0.0; ma],
            occ_b: vec![0.0; mb],
            is_cons_a: vec![false; ma],
            is_cons_b: vec![false; mb],
        };
    }

    let (pa_all, occ_a, ent_a) = felsenstein_rerooted_columns(
        genes, obs_seqs, pi_seqs, gcode, aa_ctmc, pi_aa, unrooted, u, v, sub_a, seq_weights,
    );
    let (pb_all, occ_b, ent_b) = felsenstein_rerooted_columns(
        genes, obs_seqs, pi_seqs, gcode, aa_ctmc, pi_aa, unrooted, v, u, sub_b, seq_weights,
    );

    let (cons_a, phi_a) = extract_consensus_and_phi(sub_a, &occ_a, &ent_a, structs, seq_weights);
    let (cons_b, phi_b) = extract_consensus_and_phi(sub_b, &occ_b, &ent_b, structs, seq_weights);

    let ka = cons_a.len();
    let kb = cons_b.len();
    if ka == 0 || kb == 0 {
        return ProfilePosteriorResult {
            p_prof: SparsePostCsr::empty(ma, mb),
            u_prof_a: vec![1.0; ma],
            u_prof_b: vec![1.0; mb],
            occ_a,
            occ_b,
            is_cons_a: vec![false; ma],
            is_cons_b: vec![false; mb],
        };
    }

    let b_e = branch_len.clamp(0.03, 3.5);
    let p_ab = aa_ctmc.transition_probs(b_e);
    let mut r_mat = [0.0f64; NUM_AA * NUM_AA];
    for r in 0..NUM_AA {
        for s in 0..NUM_AA {
            r_mat[r * NUM_AA + s] = p_ab[r * NUM_AA + s] / pi_aa[s].max(1e-12);
        }
    }

    // Precompute Ma_R[ia][s] = sum_r p_u(r | cons_a[ia]) * R[r, s]
    let mut ma_r: Vec<[f64; NUM_AA]> = Vec::with_capacity(ka);
    for &ca in &cons_a {
        let pa = &pa_all[ca];
        let mut row = [0.0f64; NUM_AA];
        for r in 0..NUM_AA {
            let par = pa[r];
            if par > 0.0 {
                let r_row = &r_mat[r * NUM_AA..(r + 1) * NUM_AA];
                for s in 0..NUM_AA {
                    row[s] += par * r_row[s];
                }
            }
        }
        ma_r.push(row);
    }

    let pb_cons: Vec<[f64; NUM_AA]> = cons_b.iter().map(|&cb| pb_all[cb]).collect();

    let band = if ka.saturating_mul(kb) <= 160_000 {
        BandCorridor::full(ka, kb)
    } else {
        BandCorridor::diagonal(ka, kb, ka.abs_diff(kb) + 128)
    };
    let tkf = TkfHmmParams::from_tau_aa(b_e);

    let res = banded_pair_hmm_with_autowiden(
        ka,
        kb,
        band,
        &phi_a,
        &phi_b,
        tkf,
        0.005,
        16,
        0.02,
        2,
        |ia, ib| {
            let mr = &ma_r[ia];
            let pb = &pb_cons[ib];
            let mut lr = 0.0f64;
            for s in 0..NUM_AA {
                lr += mr[s] * pb[s];
            }
            lr.max(1e-12).ln()
        },
    );

    // Map consensus-coordinate posteriors back into full sub-MSA coordinates (0..ma, 0..mb)
    let mut is_cons_a = vec![false; ma];
    let mut is_cons_b = vec![false; mb];
    let mut u_prof_a = vec![1.0f64; ma];
    let mut u_prof_b = vec![1.0f64; mb];

    let mut row_ptr = vec![0u32; ma + 1];
    let mut col_idx = Vec::with_capacity(res.csr_xy.nnz());
    let mut prob_q16 = Vec::with_capacity(res.csr_xy.nnz());

    // Map consensus index per full row of A
    let mut cons_idx_a = vec![usize::MAX; ma];
    for (ia, &ca) in cons_a.iter().enumerate() {
        is_cons_a[ca] = true;
        cons_idx_a[ca] = ia;
        u_prof_a[ca] = res.unaligned_x[ia];
    }
    for (ib, &cb) in cons_b.iter().enumerate() {
        is_cons_b[cb] = true;
        u_prof_b[cb] = res.unaligned_y[ib];
    }

    for ca in 0..ma {
        let ia = cons_idx_a[ca];
        if ia != usize::MAX {
            let (cols, probs) = res.csr_xy.row_entries(ia);
            for (&ib_u32, &q) in cols.iter().zip(probs.iter()) {
                col_idx.push(cons_b[ib_u32 as usize] as u32);
                prob_q16.push(q);
            }
        }
        row_ptr[ca + 1] = col_idx.len() as u32;
    }

    let unaligned_q16: Vec<u16> = u_prof_a
        .iter()
        .map(|&u| (u.clamp(0.0, 1.0) * 65535.0).round().clamp(0.0, 65535.0) as u16)
        .collect();

    ProfilePosteriorResult {
        p_prof: SparsePostCsr {
            lx: ma,
            ly: mb,
            row_ptr,
            col_idx,
            prob_q16,
            unaligned_q16,
        },
        u_prof_a,
        u_prof_b,
        occ_a,
        occ_b,
        is_cons_a,
        is_cons_b,
    }
}

/// Computes exact Bayes-calibrated Felsenstein marginal log-likelihood ratio `S_Fels`
/// between two root AA posterior distributions `p_u` and `p_v` across branch length `b_e`.
pub fn felsenstein_column_llr(
    p_u: &[f64; NUM_AA],
    p_v: &[f64; NUM_AA],
    aa_ctmc: &ReversibleCtmc,
    pi_aa: &[f64; NUM_AA],
    b_e: f64,
) -> f64 {
    let p_ab = aa_ctmc.transition_probs(b_e.clamp(0.02, 5.0));
    let mut lr = 0.0f64;
    for r in 0..NUM_AA {
        let pr = p_u[r];
        if pr == 0.0 {
            continue;
        }
        let row = &p_ab[r * NUM_AA..(r + 1) * NUM_AA];
        let mut inner = 0.0f64;
        for s in 0..NUM_AA {
            inner += p_v[s] * (row[s] / pi_aa[s].max(1e-12));
        }
        lr += pr * inner;
    }
    lr.max(1e-12).ln()
}

// ============================================================================
// Standalone Plan-7 Clade Profile-HMM for Tier C Query Placement (`scaling.rs`)
// ============================================================================

/// Precomputed Plan-7 Felsenstein clade profile indexed directly in backbone MSA coordinates
/// (`0..m_back`), enabling `O(L * W_prof)` query placement in Tier C (`N > 80`).
#[derive(Clone, Debug)]
pub struct CladeProfile {
    pub clade_id: usize,
    pub medoid_global_idx: usize,
    pub m_back: usize,
    /// Backbone column indices (`0..m_back`) retained in this clade's consensus backbone.
    pub cons_cols: Vec<usize>,
    /// Ancestral AA root posterior `p_anc[ic]` for each consensus column `cons_cols[ic]`.
    pub p_anc: Vec<[f64; NUM_AA]>,
    /// Unified mean-1 gap-open permissiveness `phi_prof[0..=cons_cols.len()]`.
    pub phi_prof: Vec<f32>,
    /// Mean root-to-tip branch length of this clade (used to calibrate query branch length).
    pub mean_branch: f64,
}

/// Finds the exact `GuideNode` matching a sorted leaf subset inside a rooted `GuideTree`.
fn find_clade_node<'a>(node: &'a GuideNode, target_leaves: &[usize]) -> Option<&'a GuideNode> {
    match node {
        GuideNode::Leaf(id) => {
            if target_leaves.len() == 1 && target_leaves[0] == *id {
                Some(node)
            } else {
                None
            }
        }
        GuideNode::Internal {
            left,
            right,
            leaves,
            ..
        } => {
            if leaves.len() == target_leaves.len() && leaves.as_slice() == target_leaves {
                return Some(node);
            }
            if leaves.len() > target_leaves.len() {
                if let Some(found) = find_clade_node(left, target_leaves) {
                    return Some(found);
                }
                if let Some(found) = find_clade_node(right, target_leaves) {
                    return Some(found);
                }
            }
            None
        }
    }
}

/// Flattened post-order subtree cache with precomputed 20x20 transition matrices per edge
/// so building a `CladeProfile` over `L = 3000` columns calls `transition_probs` only `O(|clade|)` times.
struct CladeTreeCache {
    /// Post-order list of nodes; leaf nodes have `leaf_id = Some(local_id)`.
    nodes: Vec<CladeTreeNode>,
}

struct CladeTreeNode {
    leaf_id: Option<usize>,
    left: usize,
    right: usize,
    p_left: Option<[f64; NUM_AA * NUM_AA]>,
    p_right: Option<[f64; NUM_AA * NUM_AA]>,
}

impl CladeTreeCache {
    fn from_guide_node(root: &GuideNode, aa_ctmc: &ReversibleCtmc) -> Self {
        let mut nodes = Vec::new();
        fn build_rec(
            node: &GuideNode,
            aa_ctmc: &ReversibleCtmc,
            out: &mut Vec<CladeTreeNode>,
        ) -> usize {
            match node {
                GuideNode::Leaf(local_id) => {
                    let idx = out.len();
                    out.push(CladeTreeNode {
                        leaf_id: Some(*local_id),
                        left: 0,
                        right: 0,
                        p_left: None,
                        p_right: None,
                    });
                    idx
                }
                GuideNode::Internal {
                    left,
                    right,
                    left_len,
                    right_len,
                    ..
                } => {
                    let li = build_rec(left, aa_ctmc, out);
                    let ri = build_rec(right, aa_ctmc, out);
                    let pl_v = aa_ctmc.transition_probs(left_len.clamp(0.02, 3.5));
                    let pr_v = aa_ctmc.transition_probs(right_len.clamp(0.02, 3.5));
                    let mut pl = [0.0f64; NUM_AA * NUM_AA];
                    let mut pr = [0.0f64; NUM_AA * NUM_AA];
                    pl.copy_from_slice(&pl_v);
                    pr.copy_from_slice(&pr_v);
                    let idx = out.len();
                    out.push(CladeTreeNode {
                        leaf_id: None,
                        left: li,
                        right: ri,
                        p_left: Some(pl),
                        p_right: Some(pr),
                    });
                    idx
                }
            }
        }
        build_rec(root, aa_ctmc, &mut nodes);
        Self { nodes }
    }

    fn eval_column(
        &self,
        col: usize,
        backbone_rows: &[Vec<Option<u32>>],
        obs_back: &[Vec<CodonObs>],
        pi_back: &[Vec<f64>],
        pi_aa: &[f64; NUM_AA],
        gcode: &GeneticCode,
        buf: &mut Vec<Option<[f64; NUM_AA]>>,
    ) -> Option<[f64; NUM_AA]> {
        buf.clear();
        buf.resize(self.nodes.len(), None);
        for (idx, nd) in self.nodes.iter().enumerate() {
            if let Some(local_id) = nd.leaf_id {
                if let Some(pos) = backbone_rows[local_id][col] {
                    buf[idx] = Some(aa_obs_likelihood(
                        obs_back[local_id][pos as usize],
                        &pi_back[local_id],
                        pi_aa,
                        gcode,
                    ));
                }
            } else {
                let ll = buf[nd.left];
                let lr = buf[nd.right];
                let res = match (ll, lr) {
                    (None, None) => None,
                    (Some(vl), None) => {
                        let pl = nd.p_left.as_ref().unwrap();
                        let mut out = [0.0f64; NUM_AA];
                        for r in 0..NUM_AA {
                            let row = &pl[r * NUM_AA..(r + 1) * NUM_AA];
                            let mut s = 0.0f64;
                            for a in 0..NUM_AA {
                                if vl[a] != 0.0 {
                                    s += row[a] * vl[a];
                                }
                            }
                            out[r] = s;
                        }
                        let mx = out.iter().copied().fold(0.0f64, f64::max);
                        if mx > 0.0 {
                            let inv = 1.0 / mx;
                            for x in &mut out {
                                *x *= inv;
                            }
                        }
                        Some(out)
                    }
                    (None, Some(vr)) => {
                        let pr = nd.p_right.as_ref().unwrap();
                        let mut out = [0.0f64; NUM_AA];
                        for r in 0..NUM_AA {
                            let row = &pr[r * NUM_AA..(r + 1) * NUM_AA];
                            let mut s = 0.0f64;
                            for a in 0..NUM_AA {
                                if vr[a] != 0.0 {
                                    s += row[a] * vr[a];
                                }
                            }
                            out[r] = s;
                        }
                        let mx = out.iter().copied().fold(0.0f64, f64::max);
                        if mx > 0.0 {
                            let inv = 1.0 / mx;
                            for x in &mut out {
                                *x *= inv;
                            }
                        }
                        Some(out)
                    }
                    (Some(vl), Some(vr)) => {
                        let pl = nd.p_left.as_ref().unwrap();
                        let pr = nd.p_right.as_ref().unwrap();
                        let mut out = [0.0f64; NUM_AA];
                        for r in 0..NUM_AA {
                            let rl = &pl[r * NUM_AA..(r + 1) * NUM_AA];
                            let rr = &pr[r * NUM_AA..(r + 1) * NUM_AA];
                            let mut sl = 0.0f64;
                            let mut sr = 0.0f64;
                            for a in 0..NUM_AA {
                                if vl[a] != 0.0 {
                                    sl += rl[a] * vl[a];
                                }
                                if vr[a] != 0.0 {
                                    sr += rr[a] * vr[a];
                                }
                            }
                            out[r] = sl * sr;
                        }
                        let mx = out.iter().copied().fold(0.0f64, f64::max);
                        if mx > 0.0 {
                            let inv = 1.0 / mx;
                            for x in &mut out {
                                *x *= inv;
                            }
                        }
                        Some(out)
                    }
                };
                buf[idx] = res;
            }
        }
        buf.last().copied().flatten()
    }
}

impl CladeProfile {
    /// Precomputes a Plan-7 Felsenstein clade profile for `local_clade_leaves` inside the
    /// aligned backbone (`0..m_back`).
    #[allow(clippy::too_many_arguments)]
    pub fn build(
        clade_id: usize,
        local_clade_leaves: &[usize],
        backbone_global_ids: &[usize],
        backbone_rows: &[Vec<Option<u32>>],
        backbone_tree_root: &GuideNode,
        genes_back: &[&DiscoveredGene],
        obs_back: &[Vec<CodonObs>],
        pi_back: &[Vec<f64>],
        structs_back: &[&StructuralProfile],
        weights_back: &[f64],
        back_dists: &[f64],
        aa_ctmc: &ReversibleCtmc,
        pi_aa: &[f64; NUM_AA],
        gcode: &GeneticCode,
    ) -> Self {
        let m_back = backbone_rows.first().map(|r| r.len()).unwrap_or(0);
        let n_back = backbone_rows.len();

        // Pick clade medoid (minimizing sum of backbone distances inside clade; canonical tie-break)
        let mut best_local = local_clade_leaves[0];
        let mut best_sum = f64::INFINITY;
        for &u in local_clade_leaves {
            let s: f64 = local_clade_leaves
                .iter()
                .map(|&v| back_dists[u * n_back + v])
                .sum();
            if s < best_sum - 1e-12 || ((s - best_sum).abs() <= 1e-12 && u < best_local) {
                best_sum = s;
                best_local = u;
            }
        }
        let medoid_global_idx = backbone_global_ids[best_local];
        let mean_branch = if local_clade_leaves.len() > 1 {
            (best_sum / ((local_clade_leaves.len() - 1) as f64) * 0.5).clamp(0.05, 1.5)
        } else {
            0.25
        };

        let clade_node =
            find_clade_node(backbone_tree_root, local_clade_leaves).unwrap_or(backbone_tree_root);
        let tree_cache = CladeTreeCache::from_guide_node(clade_node, aa_ctmc);

        let tot_w: f64 = local_clade_leaves.iter().map(|&s| weights_back[s]).sum();
        let inv_tot_w = 1.0 / tot_w.max(1e-12);
        let mut occ = vec![0.0f64; m_back];
        for c in 0..m_back {
            let mut wo = 0.0f64;
            for &s in local_clade_leaves {
                if let Some(pos) = backbone_rows[s][c] {
                    let comp = ((genes_back[s].codons[pos as usize].real_mask & 0b111).count_ones()
                        as f64)
                        / 3.0;
                    wo += weights_back[s] * comp.max(1.0 / 3.0);
                }
            }
            occ[c] = (wo * inv_tot_w).clamp(0.0, 1.0);
        }

        let mut cons_cols: Vec<usize> = (0..m_back).filter(|&c| occ[c] >= 0.50 - 1e-9).collect();
        if cons_cols.len() < 5 {
            cons_cols = (0..m_back).filter(|&c| occ[c] >= 0.25 - 1e-9).collect();
        }
        if cons_cols.is_empty() && m_back > 0 {
            cons_cols = (0..m_back).collect();
        }

        let k = cons_cols.len();
        let inv_ln20 = 1.0 / (NUM_AA as f64).ln();
        let mut p_anc = Vec::with_capacity(k);
        let mut cons_ent = Vec::with_capacity(k);
        let mut eval_buf: Vec<Option<[f64; NUM_AA]>> = Vec::with_capacity(tree_cache.nodes.len());

        for &c in &cons_cols {
            let l_opt = tree_cache.eval_column(
                c,
                backbone_rows,
                obs_back,
                pi_back,
                pi_aa,
                gcode,
                &mut eval_buf,
            );
            let pr = match l_opt {
                Some(lr) => {
                    let mut p = [0.0f64; NUM_AA];
                    let mut sp = 0.0f64;
                    for r in 0..NUM_AA {
                        p[r] = pi_aa[r] * lr[r];
                        sp += p[r];
                    }
                    if sp > 0.0 {
                        for r in 0..NUM_AA {
                            p[r] /= sp;
                        }
                        p
                    } else {
                        *pi_aa
                    }
                }
                None => *pi_aa,
            };
            let mut h = 0.0f64;
            for &pv in &pr {
                if pv > 1e-15 {
                    h -= pv * pv.ln();
                }
            }
            cons_ent.push(((h * inv_ln20).clamp(0.0, 1.0)) as f32);
            p_anc.push(pr);
        }

        // Combined PSGC + structural + entropy mean-1 gap permissiveness
        let mut psgc = vec![1.0f32; k + 1];
        for ic in 1..k {
            let skipped = (cons_cols[ic] - cons_cols[ic - 1] - 1).min(2) as f32;
            let min_occ = occ[cons_cols[ic]].min(occ[cons_cols[ic - 1]]) as f32;
            psgc[ic] = (0.85 + 0.35 * skipped + 0.40 * (1.0 - min_occ)).min(1.65);
        }
        let mut struct_perm = vec![1.0f32; k + 1];
        for ic in 0..=k {
            let mut s_sum = 0.0f64;
            let mut w_sum = 0.0f64;
            for &s in local_clade_leaves {
                let st = structs_back[s];
                if st.gap_perm.is_empty() {
                    continue;
                }
                let b_opt = if ic < k {
                    backbone_rows[s][cons_cols[ic]].map(|p| p as usize)
                } else if k > 0 {
                    backbone_rows[s][cons_cols[k - 1]].map(|p| p as usize + 1)
                } else {
                    None
                };
                if let Some(pos) = b_opt {
                    s_sum += weights_back[s] * (st.gap_perm[pos.min(st.gap_perm.len() - 1)] as f64);
                    w_sum += weights_back[s];
                }
            }
            if w_sum > 0.0 {
                struct_perm[ic] = (s_sum / w_sum) as f32;
            }
        }
        let phi_prof = combine_profile_gap_perm(&psgc, &struct_perm, &cons_ent);

        Self {
            clade_id,
            medoid_global_idx,
            m_back,
            cons_cols,
            p_anc,
            phi_prof,
            mean_branch,
        }
    }
}

/// Decoded placement of a Tier C query sequence onto the aligned backbone coordinate frame.
#[derive(Clone, Debug)]
pub struct QueryPlacement {
    pub log_lik: f64,
    /// `col_of_query[i] = Some(backbone_col)` if residue `i` aligns to a backbone column,
    /// or `None` if residue `i` is a query insertion.
    pub col_of_query: Vec<Option<usize>>,
    /// Per-query-residue match posterior confidence in `[0.0, 1.0]`.
    pub pos_conf: Vec<f32>,
}

/// Places a single Tier C query sequence onto a precomputed Plan-7 `CladeProfile` via
/// banded 5-state double-affine Sequence-to-Profile Forward-Backward + MEA decoding.
#[allow(clippy::too_many_arguments)]
pub fn place_query_on_clade_profile(
    obs_q: &[CodonObs],
    pi_q: &[f64],
    st_q: &StructuralProfile,
    clade: &CladeProfile,
    est_tau_aa: f64,
    aa_ctmc: &ReversibleCtmc,
    pi_aa: &[f64; NUM_AA],
    gcode: &GeneticCode,
    mea_tau: f32,
) -> QueryPlacement {
    let lq = obs_q.len();
    let kc = clade.cons_cols.len();
    if lq == 0 || kc == 0 {
        return QueryPlacement {
            log_lik: 0.0,
            col_of_query: vec![None; lq],
            pos_conf: vec![0.5; lq],
        };
    }

    let b_q = est_tau_aa.max(clade.mean_branch).clamp(0.05, 3.0);
    let p_q = aa_ctmc.transition_probs(b_q);

    // Precompute exact Bayes-calibrated query likelihood vectors:
    //   S(q_i, c_k) = ln( [sum_r p_anc[k][r] * sum_a L_i(a) P(a | r, b_q)] / [sum_b pi_aa[b] L_i(b)] )
    // Exact neutrality S(NNN, c_k) == 0.000000!
    let mut lq_proj: Vec<[f64; NUM_AA]> = Vec::with_capacity(lq);
    for &obs in obs_q {
        let lv = aa_obs_likelihood(obs, pi_q, pi_aa, gcode);
        let mut denom = 0.0f64;
        for b in 0..NUM_AA {
            denom += pi_aa[b] * lv[b];
        }
        let inv_denom = 1.0 / denom.max(1e-300);
        let mut proj = [0.0f64; NUM_AA];
        for r in 0..NUM_AA {
            let row = &p_q[r * NUM_AA..(r + 1) * NUM_AA];
            let mut s = 0.0f64;
            for a in 0..NUM_AA {
                let la = lv[a];
                if la != 0.0 {
                    s += la * row[a];
                }
            }
            proj[r] = s * inv_denom;
        }
        lq_proj.push(proj);
    }

    let band = if lq.saturating_mul(kc) <= 160_000 {
        BandCorridor::full(lq, kc)
    } else {
        BandCorridor::diagonal(lq, kc, lq.abs_diff(kc) + 128)
    };
    let tkf = TkfHmmParams::from_tau_aa(b_q);

    let res = banded_pair_hmm_with_autowiden(
        lq,
        kc,
        band,
        &st_q.gap_perm,
        &clade.phi_prof,
        tkf,
        0.005,
        16,
        0.02,
        2,
        |i, ic| {
            let pr = &clade.p_anc[ic];
            let qp = &lq_proj[i];
            let mut lr = 0.0f64;
            for r in 0..NUM_AA {
                lr += pr[r] * qp[r];
            }
            lr.max(1e-12).ln()
        },
    );

    // Banded MEA decoding mapping each query codon i -> Option<backbone_col>.
    // Derive dec_band directly from the autowidened forward-backward posterior support so
    // widened corridors are never clipped during traceback.
    let dec_band = build_widened_dec_band(lq, kc, &res.csr_xy);

    let mut row_off = vec![0usize; lq + 2];
    for i in 0..=lq {
        row_off[i + 1] = row_off[i] + (dec_band.hi[i] - dec_band.lo[i] + 1);
    }
    let n_cells = row_off[lq + 1];
    let neg = -1e18f32;
    let gap_open = -0.012f32;
    let half_tau = 0.5 * mea_tau as f64;

    let mut dm = vec![neg; n_cells];
    let mut dx = vec![neg; n_cells];
    let mut dy = vec![neg; n_cells];
    let mut tb_m = vec![0u8; n_cells];
    let mut tb_x = vec![0u8; n_cells];
    let mut tb_y = vec![0u8; n_cells];

    dm[0] = 0.0;
    for i in 1..=lq {
        if dec_band.lo[i] == 0 {
            let idx = row_off[i];
            dx[idx] = gap_open;
            tb_x[idx] = if i == 1 { 0 } else { 1 };
        }
    }
    for j in 1..=dec_band.hi[0] {
        dy[j] = gap_open;
        tb_y[j] = if j == 1 { 0 } else { 2 };
    }

    for i in 1..=lq {
        let li = dec_band.lo[i];
        let ri = dec_band.hi[i];
        let off_i = row_off[i];
        let l_up = dec_band.lo[i - 1];
        let r_up = dec_band.hi[i - 1];
        let off_up = row_off[i - 1];
        let uq = res.unaligned_x[i - 1];

        for j in li..=ri {
            if j == 0 {
                continue;
            }
            let idx = off_i + (j - li);

            if j - 1 >= l_up && j - 1 <= r_up {
                let pidx = off_up + (j - 1 - l_up);
                let pm = dm[pidx];
                let px = dx[pidx];
                let py = dy[pidx];
                let (bp, dir) = if pm >= px && pm >= py {
                    (pm, 0u8)
                } else if px >= py {
                    (px, 1u8)
                } else {
                    (py, 2u8)
                };
                let prob = res.csr_xy.get_prob(i - 1, (j - 1) as u32);
                let uc = res.unaligned_y[j - 1];
                let gain = (2.0 * prob - half_tau * (uq + uc)) as f32;
                dm[idx] = bp + gain;
                tb_m[idx] = dir;
            }
            if j >= l_up && j <= r_up {
                let pidx = off_up + (j - l_up);
                let fm = dm[pidx] + gap_open;
                let fx = dx[pidx];
                let fy = dy[pidx] + 0.5 * gap_open;
                if fx >= fm && fx >= fy {
                    dx[idx] = fx;
                    tb_x[idx] = 1;
                } else if fm >= fy {
                    dx[idx] = fm;
                    tb_x[idx] = 0;
                } else {
                    dx[idx] = fy;
                    tb_x[idx] = 2;
                }
            }
            if j > li {
                let pidx = idx - 1;
                let fm = dm[pidx] + gap_open;
                let fy = dy[pidx];
                let fx = dx[pidx] + 0.5 * gap_open;
                if fy >= fm && fy >= fx {
                    dy[idx] = fy;
                    tb_y[idx] = 2;
                } else if fm >= fx {
                    dy[idx] = fm;
                    tb_y[idx] = 0;
                } else {
                    dy[idx] = fx;
                    tb_y[idx] = 1;
                }
            }
        }
    }

    let end_idx = row_off[lq] + (kc - dec_band.lo[lq]);
    let mut st = if dm[end_idx] >= dx[end_idx] && dm[end_idx] >= dy[end_idx] {
        0u8
    } else if dx[end_idx] >= dy[end_idx] {
        1u8
    } else {
        2u8
    };

    let mut col_of_query = vec![None; lq];
    let mut pos_conf = vec![0.5f32; lq];
    let mut i = lq;
    let mut j = kc;
    while i > 0 || j > 0 {
        if i == 0 {
            j -= 1;
            continue;
        }
        if j == 0 {
            pos_conf[i - 1] = res.unaligned_x[i - 1] as f32;
            i -= 1;
            continue;
        }
        let idx = row_off[i] + (j - dec_band.lo[i]);
        match st {
            0 => {
                let prob = res.csr_xy.get_prob(i - 1, (j - 1) as u32);
                col_of_query[i - 1] = Some(clade.cons_cols[j - 1]);
                pos_conf[i - 1] = prob.clamp(0.0, 1.0) as f32;
                st = tb_m[idx];
                i -= 1;
                j -= 1;
            }
            1 => {
                pos_conf[i - 1] = res.unaligned_x[i - 1] as f32;
                st = tb_x[idx];
                i -= 1;
            }
            _ => {
                st = tb_y[idx];
                j -= 1;
            }
        }
    }

    // Subtract neutral zero-emission HMM path baseline so clades with different consensus
    // profile lengths `kc` and branch distances `b_q` are fairly comparable by emission gain.
    let p_mm = (1.0 - 2.0 * (tkf.delta_s + tkf.delta_l)).clamp(0.40, 0.9999);
    let len_min = lq.min(kc) as f64;
    let len_diff = lq.abs_diff(kc) as f64;
    let neutral_base = len_min * p_mm.ln() + len_diff * tkf.eps_l.max(1e-6).ln();

    QueryPlacement {
        log_lik: res.z_fwd - neutral_base,
        col_of_query,
        pos_conf,
    }
}

/// Constructs a monotonic non-decreasing decode corridor `[lo[i], hi[i]]` enclosing both
/// the diagonal baseline and every autowidened forward-backward CSR entry without clipping.
///
/// Sweep invariant:
/// - `lo` is propagated with a **backward minimum** sweep (`lo[i] <= lo[i+1]` and `lo_new[i] <= lo_orig[i]`),
/// - `hi` is propagated with a **forward maximum** sweep (`hi[i] >= hi[i-1]` and `hi_new[i] >= hi_orig[i]`),
/// preserving every widened lower and upper bound verbatim while guaranteeing `lo[i] <= hi[i]`.
pub fn build_widened_dec_band(lq: usize, kc: usize, csr: &SparsePostCsr) -> BandCorridor {
    if lq.saturating_mul(kc) <= 360_000 {
        return BandCorridor::full(lq, kc);
    }
    let base_diag = BandCorridor::diagonal(lq, kc, lq.abs_diff(kc) + 160);
    let mut lo = base_diag.lo;
    let mut hi = base_diag.hi;
    for i in 0..lq {
        let (cols, _probs) = csr.row_entries(i);
        if let (Some(&c_min), Some(&c_max)) = (cols.first(), cols.last()) {
            let c_lo = (c_min as usize + 1).saturating_sub(8);
            let c_hi = ((c_max as usize + 1) + 8).min(kc);
            lo[i + 1] = lo[i + 1].min(c_lo);
            hi[i + 1] = hi[i + 1].max(c_hi);
        }
    }
    lo[0] = 0;
    hi[lq] = kc;
    for i in (0..lq).rev() {
        if lo[i] > lo[i + 1] {
            lo[i] = lo[i + 1];
        }
    }
    for i in 1..=lq {
        if hi[i] < hi[i - 1] {
            hi[i] = hi[i - 1];
        }
    }
    BandCorridor {
        lo,
        hi,
        is_full: false,
    }
}

