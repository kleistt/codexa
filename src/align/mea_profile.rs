//! Hybrid Balanced-MEA + Plan-7 Felsenstein Profile-Profile Progressive Alignment
//! and Non-Fabricating `CodonSpan` Projection (`Patch U1`, `Patch U2`, `Patch U4`, `RT-20`).
//!
//! Preserves legacy v0.1 `Msa`, `SubProfile`, `align_profiles_mea`, and `progressive_align`
//! for Wave B backward compatibility while adding the full v0.2 degree-balanced sparse-graph
//! hybrid aligner (`align_profiles_hybrid_v2`, `progressive_align_v2`) and non-fabricating
//! projection (`project_msa_to_strings_v2`).

use crate::align::consistency::SparsePostGraph;
use crate::align::felsenstein_profile::{
    compute_degree_balanced_cross_edges, ProfilePosteriorResult,
};
use crate::align::pair_hmm::{BandCorridor, SparsePosterior};
use crate::align::tree::{GuideNode, GuideTree};
use crate::genetic_code::{
    codon64_bases, reverse_complement, DiscoveredGene, FsChar, GeneticCode, Strand,
};
use crate::models::structure::StructuralProfile;

const INV_Q16: f64 = 1.0 / 65535.0;

/// Multiple Sequence Alignment represented as residue (codon) indices per sequence row.
/// `rows[s][col] = Some(k)` means sequence `s` has its `k`-th codon at column `col`.
#[derive(Clone, Debug)]
pub struct Msa {
    pub rows: Vec<Vec<Option<u32>>>,
}

impl Msa {
    pub fn num_cols(&self) -> usize {
        self.rows.first().map(|r| r.len()).unwrap_or(0)
    }

    pub fn num_seqs(&self) -> usize {
        self.rows.len()
    }

    /// Reorders rows from canonical order back to original input FASTA order using
    /// `canon_of_orig[orig_idx] -> canon_idx`.
    pub fn remap_to_original_order(&self, canon_of_orig: &[usize]) -> Msa {
        let mut rows = Vec::with_capacity(canon_of_orig.len());
        for &c_idx in canon_of_orig {
            rows.push(self.rows[c_idx].clone());
        }
        Msa { rows }
    }
}

/// Sub-profile referencing a subset of sequences from the global cohort.
#[derive(Clone, Debug)]
pub struct SubProfile {
    pub seq_ids: Vec<usize>,
    /// `cols[local_s][col] = Option<codon_idx>`
    pub cols: Vec<Vec<Option<u32>>>,
    pub len: usize,
}

impl SubProfile {
    pub fn singleton(seq_id: usize, seq_len: usize) -> Self {
        let row: Vec<Option<u32>> = (0..seq_len as u32).map(Some).collect();
        Self {
            seq_ids: vec![seq_id],
            cols: vec![row],
            len: seq_len,
        }
    }

    /// Extracts a subset of sequences from a full MSA, removing all-gap columns.
    pub fn extract_from_msa(msa: &Msa, subset: &[usize]) -> Self {
        let n_cols = msa.num_cols();
        let k = subset.len();
        let mut keep_cols = Vec::with_capacity(n_cols);
        for c in 0..n_cols {
            if subset.iter().any(|&s| msa.rows[s][c].is_some()) {
                keep_cols.push(c);
            }
        }
        let mut cols = vec![Vec::with_capacity(keep_cols.len()); k];
        for (li, &s) in subset.iter().enumerate() {
            for &c in &keep_cols {
                cols[li].push(msa.rows[s][c]);
            }
        }
        Self {
            seq_ids: subset.to_vec(),
            len: keep_cols.len(),
            cols,
        }
    }

    /// Extracts complementary bipartition `(sub_a, sub_b)` along with the exact alignment path
    /// `existing_path` encoding how `msa` currently aligns `sub_a` and `sub_b`.
    pub fn extract_bipartition_with_path(
        msa: &Msa,
        group_a: &[usize],
        group_b: &[usize],
    ) -> (SubProfile, SubProfile, Vec<(Option<usize>, Option<usize>)>) {
        let n_cols = msa.num_cols();
        let na = group_a.len();
        let nb = group_b.len();
        let mut cols_a = vec![Vec::new(); na];
        let mut cols_b = vec![Vec::new(); nb];
        let mut path = Vec::with_capacity(n_cols);

        let mut ca = 0usize;
        let mut cb = 0usize;
        for c in 0..n_cols {
            let occ_a = group_a.iter().any(|&s| msa.rows[s][c].is_some());
            let occ_b = group_b.iter().any(|&s| msa.rows[s][c].is_some());
            if !occ_a && !occ_b {
                continue;
            }
            let opt_a = if occ_a {
                for (li, &s) in group_a.iter().enumerate() {
                    cols_a[li].push(msa.rows[s][c]);
                }
                let cur = ca;
                ca += 1;
                Some(cur)
            } else {
                None
            };
            let opt_b = if occ_b {
                for (rj, &s) in group_b.iter().enumerate() {
                    cols_b[rj].push(msa.rows[s][c]);
                }
                let cur = cb;
                cb += 1;
                Some(cur)
            } else {
                None
            };
            path.push((opt_a, opt_b));
        }

        (
            SubProfile {
                seq_ids: group_a.to_vec(),
                cols: cols_a,
                len: ca,
            },
            SubProfile {
                seq_ids: group_b.to_vec(),
                cols: cols_b,
                len: cb,
            },
            path,
        )
    }

    /// Assembles a full `Msa` indexed `0..n_total` from this sub-profile.
    pub fn into_msa(self, n_total: usize) -> Msa {
        let mut rows = vec![Vec::new(); n_total];
        for (li, &sid) in self.seq_ids.iter().enumerate() {
            if sid < n_total {
                rows[sid] = self.cols[li].clone();
            }
        }
        Msa { rows }
    }
}

// ============================================================================
// CODEXA v0.2 Hybrid Degree-Balanced MEA + Plan-7 Felsenstein Aligner
// ============================================================================

/// Result of aligning two sub-profiles under the v0.2 hybrid MEA + Plan-7 Felsenstein objective.
#[derive(Clone, Debug)]
pub struct HybridAlignOutput {
    pub merged: SubProfile,
    /// Exact hybrid DP score of the newly decoded alignment.
    pub best_hybrid_score: f64,
    /// Exact hybrid DP score of the optional `existing_path` under the identical objective.
    pub existing_hybrid_score: Option<f64>,
}

/// Builds a monotone connected DP corridor for long profile-profile MEA (`ll * lr > 360_000`)
/// guided by consistency posterior column centroids.
fn build_profile_mea_band(
    left: &SubProfile,
    right: &SubProfile,
    cross_edges: &[crate::align::felsenstein_profile::BalancedCrossEdge],
    graph: &SparsePostGraph,
    right_pos_to_col: &[Vec<u32>],
) -> BandCorridor {
    let ll = left.len;
    let lr = right.len;
    if ll.saturating_mul(lr) <= 360_000 {
        return BandCorridor::full(ll, lr);
    }

    // Compute per-row consistency-weighted centroid in right profile coordinates
    let mut cb_sum = vec![0.0f64; ll];
    let mut w_sum = vec![0.0f64; ll];
    for ce in cross_edges {
        let pmat = if ce.left_lt_right {
            &graph.fwd[ce.edge_id]
        } else {
            &graph.rev[ce.edge_id]
        };
        let rmap = &right_pos_to_col[ce.rj];
        for ca in 0..ll {
            if let Some(ix) = left.cols[ce.li][ca] {
                let (cols, probs) = pmat.row_entries(ix as usize);
                for (&jy, &q) in cols.iter().zip(probs.iter()) {
                    let ju = jy as usize;
                    if ju < rmap.len() {
                        let cb = rmap[ju];
                        if cb != u32::MAX {
                            let w = ce.weight * ((q as f64) * INV_Q16);
                            cb_sum[ca] += w * (cb as f64);
                            w_sum[ca] += w;
                        }
                    }
                }
            }
        }
    }

    let mut anchors: Vec<(usize, usize)> = Vec::new();
    anchors.push((0, 0));
    let mut last_cb = 0usize;
    for ca in 0..ll {
        if w_sum[ca] >= 0.08 {
            let c = (cb_sum[ca] / w_sum[ca]).round() as usize;
            if c >= last_cb && c <= lr {
                anchors.push((ca + 1, c + 1));
                last_cb = c;
            }
        }
    }
    anchors.push((ll, lr));

    let half_w = (ll.abs_diff(lr) + 192).min(ll.max(lr));
    let mut lo = vec![lr; ll + 1];
    let mut hi = vec![0usize; ll + 1];
    for seg in anchors.windows(2) {
        let (x0, y0) = seg[0];
        let (x1, y1) = seg[1];
        let dx = x1.saturating_sub(x0);
        let dy = y1.saturating_sub(y0);
        let gap_diff = dx.abs_diff(dy);
        let loc_h = if gap_diff > half_w / 2 {
            half_w + gap_diff / 2 + 16
        } else {
            half_w
        };
        let denom = dx.max(1) as f64;
        for i in x0..=x1 {
            let frac = ((i - x0) as f64) / denom;
            let c = y0 + (((dy as f64) * frac).round() as usize);
            lo[i] = lo[i].min(c.saturating_sub(loc_h));
            hi[i] = hi[i].max((c + loc_h).min(lr));
        }
    }

    let mut band = BandCorridor {
        lo,
        hi,
        is_full: false,
    };
    band.project_monotone_connected(lr);
    if band.num_cells() * 100 >= (ll + 1).saturating_mul(lr + 1).saturating_mul(65) {
        BandCorridor::full(ll, lr)
    } else {
        band
    }
}

/// Aligns two sub-profiles maximizing the CODEXA v0.2 Hybrid Degree-Balanced MEA +
/// Plan-7 Felsenstein objective (`spec_02` §3.4, `Patch U2`, `RT-20`):
///
/// - Uses exact degree-balanced cross-edge weights `W_AB(x, y) ∝ w_x w_y / sqrt(deg_B(x) deg_A(y))`
///   across active edges `(x, y) in (A x B) ∩ E` (eliminating Tier B medoid bias).
/// - Uses exact separable `O((|A| + |B|) * cells)` unaligned penalty evaluation.
/// - Fuses `PC-DW-PCT` consistency with Plan-7 consensus-column Felsenstein posteriors at
///   `lambda_prof` (scaled by `0.60` when `min(|A|, |B|) == 1`, gently upweighted in deep
///   twilight, and strictly `0.0` on derived non-consensus insertion columns).
/// - Deterministic canonical DP tie-breaking (`M > Ix > Iy`).
#[allow(clippy::too_many_arguments)]
pub fn align_profiles_hybrid_v2(
    left: &SubProfile,
    right: &SubProfile,
    graph: &SparsePostGraph,
    structs: &[StructuralProfile],
    seq_weights: &[f64],
    tau_match: f32,
    gap_smooth: f32,
    prof_post: Option<&ProfilePosteriorResult>,
    lambda_prof: f32,
    existing_path: Option<&[(Option<usize>, Option<usize>)]>,
) -> HybridAlignOutput {
    let ll = left.len;
    let lr = right.len;
    let nl = left.seq_ids.len();
    let nr = right.seq_ids.len();

    if ll == 0 {
        let mut cols = vec![vec![None; lr]; nl];
        cols.extend(right.cols.iter().cloned());
        let mut seq_ids = left.seq_ids.clone();
        seq_ids.extend_from_slice(&right.seq_ids);
        return HybridAlignOutput {
            merged: SubProfile {
                seq_ids,
                cols,
                len: lr,
            },
            best_hybrid_score: 0.0,
            existing_hybrid_score: existing_path.map(|_| 0.0),
        };
    }
    if lr == 0 {
        let mut cols = left.cols.clone();
        cols.extend(vec![vec![None; ll]; nr]);
        let mut seq_ids = left.seq_ids.clone();
        seq_ids.extend_from_slice(&right.seq_ids);
        return HybridAlignOutput {
            merged: SubProfile {
                seq_ids,
                cols,
                len: ll,
            },
            best_hybrid_score: 0.0,
            existing_hybrid_score: existing_path.map(|_| 0.0),
        };
    }

    // Map each residue index of each sequence in `right` to its column index in `right`
    let mut right_pos_to_col: Vec<Vec<u32>> = Vec::with_capacity(nr);
    for rj in 0..nr {
        let mut max_r = 0usize;
        for &cell in &right.cols[rj] {
            if let Some(k) = cell {
                max_r = max_r.max(k as usize + 1);
            }
        }
        let mut map = vec![u32::MAX; max_r];
        for (c, &cell) in right.cols[rj].iter().enumerate() {
            if let Some(k) = cell {
                map[k as usize] = c as u32;
            }
        }
        right_pos_to_col.push(map);
    }

    // Degree-balanced active cross-edges (RT-20 / Patch U2)
    let cross_edges =
        compute_degree_balanced_cross_edges(&left.seq_ids, &right.seq_ids, graph, seq_weights);

    // Choose exact full grid (<= 360k cells) or centroid-guided monotone band
    let mut band = build_profile_mea_band(left, right, &cross_edges, graph, &right_pos_to_col);
    // If an existing path is supplied (during refinement), ensure every step of existing_path
    // lies inside the corridor so candidate DP is guaranteed >= existing!
    if let Some(ep) = existing_path {
        if !band.is_full {
            let mut ai = 0usize;
            let mut bi = 0usize;
            for &(oa, ob) in ep {
                if oa.is_some() {
                    ai += 1;
                }
                if ob.is_some() {
                    bi += 1;
                }
                band.lo[ai] = band.lo[ai].min(bi);
                band.hi[ai] = band.hi[ai].max(bi);
            }
            band.project_monotone_connected(lr);
        }
    }

    let mut row_off = vec![0usize; ll + 2];
    for i in 0..=ll {
        row_off[i + 1] = row_off[i] + (band.hi[i] - band.lo[i] + 1);
    }
    let n_cells = row_off[ll + 1];

    // 1. Accumulate degree-balanced consistency match probability inside band
    let mut p_cons_band = vec![0.0f64; n_cells];
    for ce in &cross_edges {
        let pmat = if ce.left_lt_right {
            &graph.fwd[ce.edge_id]
        } else {
            &graph.rev[ce.edge_id]
        };
        let rmap = &right_pos_to_col[ce.rj];
        for ca in 0..ll {
            if let Some(ix) = left.cols[ce.li][ca] {
                let i = ca + 1;
                let li_b = band.lo[i];
                let ri_b = band.hi[i];
                let off_i = row_off[i];
                let (cols, probs) = pmat.row_entries(ix as usize);
                for (&jy, &q) in cols.iter().zip(probs.iter()) {
                    let ju = jy as usize;
                    if ju < rmap.len() {
                        let cb = rmap[ju];
                        if cb != u32::MAX {
                            let j = cb as usize + 1;
                            if j >= li_b && j <= ri_b {
                                p_cons_band[off_i + (j - li_b)] +=
                                    ce.weight * ((q as f64) * INV_Q16);
                            }
                        }
                    }
                }
            }
        }
    }

    // 2. Exact separable O((|A| + |B|) * cells) unaligned marginal tables
    let mut ux_for_y = vec![0.0f64; nr * ll];
    let mut uy_for_x = vec![0.0f64; nl * lr];
    if tau_match > 0.0 && !cross_edges.is_empty() {
        for ce in &cross_edges {
            let (p_xy, p_yx) = if ce.left_lt_right {
                (&graph.fwd[ce.edge_id], &graph.rev[ce.edge_id])
            } else {
                (&graph.rev[ce.edge_id], &graph.fwd[ce.edge_id])
            };
            let w = ce.weight;
            let y_base = ce.rj * ll;
            for ca in 0..ll {
                if let Some(ix) = left.cols[ce.li][ca] {
                    ux_for_y[y_base + ca] += w * p_xy.unaligned_f64(ix as usize);
                }
            }
            let x_base = ce.li * lr;
            for cb in 0..lr {
                if let Some(jy) = right.cols[ce.rj][cb] {
                    uy_for_x[x_base + cb] += w * p_yx.unaligned_f64(jy as usize);
                }
            }
        }
    }

    let mut occ_a_seqs: Vec<Vec<usize>> = Vec::with_capacity(ll);
    for ca in 0..ll {
        let mut v = Vec::new();
        for li in 0..nl {
            if left.cols[li][ca].is_some() {
                v.push(li);
            }
        }
        occ_a_seqs.push(v);
    }
    let mut occ_b_seqs: Vec<Vec<usize>> = Vec::with_capacity(lr);
    for cb in 0..lr {
        let mut v = Vec::new();
        for rj in 0..nr {
            if right.cols[rj][cb].is_some() {
                v.push(rj);
            }
        }
        occ_b_seqs.push(v);
    }

    // 3. Fuse PC-DW-PCT with Plan-7 Re-rooted Felsenstein profile posterior on consensus pairs
    let tau_f64 = tau_match as f64;
    let use_prof = prof_post.is_some() && (lambda_prof > 0.0 || cross_edges.is_empty());
    let lam_base = if cross_edges.is_empty() && prof_post.is_some() {
        1.0f64
    } else {
        (lambda_prof as f64) * if nl.min(nr) == 1 { 0.60 } else { 1.0 }
    };

    let mut gain_band = vec![0.0f64; n_cells];
    for i in 1..=ll {
        let ca = i - 1;
        let li_b = band.lo[i];
        let ri_b = band.hi[i];
        let off_i = row_off[i];
        let j_start = li_b.max(1);
        let oa_list = &occ_a_seqs[ca];

        for j in j_start..=ri_b {
            let cb = j - 1;
            let idx = off_i + (j - li_b);
            let p_cons = p_cons_band[idx];

            let u_cons = if tau_f64 > 0.0 && !cross_edges.is_empty() {
                let mut u_sum = 0.0f64;
                for &rj in &occ_b_seqs[cb] {
                    u_sum += ux_for_y[rj * ll + ca];
                }
                for &li in oa_list {
                    u_sum += uy_for_x[li * lr + cb];
                }
                0.5 * u_sum
            } else {
                0.0
            };

            let w_mea = if use_prof {
                let pp = prof_post.unwrap();
                if pp.is_cons_a[ca] && pp.is_cons_b[cb] {
                    let occ_pair = pp.occ_a[ca] * pp.occ_b[cb];
                    let p_p = pp.p_prof.get_prob(ca, cb as u32) * occ_pair;
                    let u_p = 0.5 * (pp.u_prof_a[ca] + pp.u_prof_b[cb]) * occ_pair;
                    // Gently boost profile guidance in extreme twilight when consistency drops
                    let lam_eff = if cross_edges.is_empty() {
                        1.0
                    } else if p_cons < 0.04 * occ_pair && p_p > 0.10 * occ_pair {
                        (lam_base + 0.06).min(0.28)
                    } else {
                        lam_base
                    };
                    let p_hyb = (1.0 - lam_eff) * p_cons + lam_eff * p_p;
                    let u_hyb = (1.0 - lam_eff) * u_cons + lam_eff * u_p;
                    2.0 * p_hyb - tau_f64 * u_hyb
                } else {
                    // Derived insertion columns strictly governed by calibrated PC-DW-PCT
                    2.0 * p_cons - tau_f64 * u_cons
                }
            } else {
                2.0 * p_cons - tau_f64 * u_cons
            };
            gain_band[idx] = w_mea;
        }
    }

    // 4. Mild structure-modulated gap-placement smoothness regularizer
    let mut g_open_l = vec![gap_smooth as f64; ll + 1];
    let mut g_open_r = vec![gap_smooth as f64; lr + 1];
    if gap_smooth > 0.0 {
        for a in 0..=ll {
            let mut sum_p = 0.0f64;
            let mut sum_w = 0.0f64;
            for (li, &xl) in left.seq_ids.iter().enumerate() {
                let st = &structs[xl];
                if st.gap_perm.is_empty() {
                    continue;
                }
                let b_idx = if a < ll {
                    left.cols[li][a].map(|k| k as usize)
                } else {
                    left.cols[li]
                        .iter()
                        .rev()
                        .find_map(|&c| c.map(|k| k as usize + 1))
                };
                if let Some(pos) = b_idx {
                    let p = st.gap_perm[pos.min(st.gap_perm.len() - 1)] as f64;
                    let w = seq_weights[xl];
                    sum_p += w * p;
                    sum_w += w;
                }
            }
            let mean_phi = if sum_w > 0.0 { sum_p / sum_w } else { 1.0 };
            g_open_l[a] = (gap_smooth as f64) / mean_phi.clamp(0.65, 1.55);
        }
        for b in 0..=lr {
            let mut sum_p = 0.0f64;
            let mut sum_w = 0.0f64;
            for (rj, &yr) in right.seq_ids.iter().enumerate() {
                let st = &structs[yr];
                if st.gap_perm.is_empty() {
                    continue;
                }
                let b_idx = if b < lr {
                    right.cols[rj][b].map(|k| k as usize)
                } else {
                    right.cols[rj]
                        .iter()
                        .rev()
                        .find_map(|&c| c.map(|k| k as usize + 1))
                };
                if let Some(pos) = b_idx {
                    let p = st.gap_perm[pos.min(st.gap_perm.len() - 1)] as f64;
                    let w = seq_weights[yr];
                    sum_p += w * p;
                    sum_w += w;
                }
            }
            let mean_phi = if sum_w > 0.0 { sum_p / sum_w } else { 1.0 };
            g_open_r[b] = (gap_smooth as f64) / mean_phi.clamp(0.65, 1.55);
        }
    }

    // Evaluate existing path under the EXACT same objective if provided
    let existing_hybrid_score = existing_path.map(|ep| {
        let mut sc = 0.0f64;
        let mut prev_st = 0u8; // 0 = M, 1 = X (left only), 2 = Y (right only)
        let mut i_cur = 0usize;
        let mut j_cur = 0usize;
        for &(oa, ob) in ep {
            match (oa, ob) {
                (Some(_), Some(_)) => {
                    i_cur += 1;
                    j_cur += 1;
                    let idx = row_off[i_cur] + (j_cur - band.lo[i_cur]);
                    sc += gain_band[idx];
                    prev_st = 0;
                }
                (Some(_), None) => {
                    i_cur += 1;
                    let pen = g_open_r[j_cur];
                    if prev_st == 0 {
                        sc -= if j_cur == 0 { 0.5 * pen } else { pen };
                    } else if prev_st == 2 {
                        sc -= 0.5 * pen;
                    }
                    prev_st = 1;
                }
                (None, Some(_)) => {
                    j_cur += 1;
                    let pen = g_open_l[i_cur];
                    if prev_st == 0 {
                        sc -= if i_cur == 0 { 0.5 * pen } else { pen };
                    } else if prev_st == 1 {
                        sc -= 0.5 * pen;
                    }
                    prev_st = 2;
                }
                (None, None) => {}
            }
        }
        sc
    });

    // 5. Banded 3-state affine MEA DP (deterministic tie-breaking: M > Ix > Iy)
    let neg = -1e18f64;
    let mut dm = vec![neg; n_cells];
    let mut dx = vec![neg; n_cells];
    let mut dy = vec![neg; n_cells];
    let mut tb_m = vec![0u8; n_cells];
    let mut tb_x = vec![0u8; n_cells];
    let mut tb_y = vec![0u8; n_cells];

    dm[0] = 0.0;
    for i in 1..=ll {
        if band.lo[i] == 0 {
            let idx = row_off[i];
            dx[idx] = -0.5 * g_open_r[0];
            tb_x[idx] = if i == 1 { 0 } else { 1 };
        }
    }
    for j in 1..=band.hi[0] {
        dy[j] = -0.5 * g_open_l[0];
        tb_y[j] = if j == 1 { 0 } else { 2 };
    }

    for i in 1..=ll {
        let li_b = band.lo[i];
        let ri_b = band.hi[i];
        let off_i = row_off[i];
        let l_up = band.lo[i - 1];
        let r_up = band.hi[i - 1];
        let off_up = row_off[i - 1];

        for j in li_b..=ri_b {
            if j == 0 {
                continue;
            }
            let idx = off_i + (j - li_b);

            // Match (i-1, j-1)
            if j - 1 >= l_up && j - 1 <= r_up {
                let pidx = off_up + (j - 1 - l_up);
                let pm = dm[pidx];
                let px = dx[pidx];
                let py = dy[pidx];
                let (best_p, dir_p) = if pm >= px && pm >= py {
                    (pm, 0u8)
                } else if px >= py {
                    (px, 1u8)
                } else {
                    (py, 2u8)
                };
                dm[idx] = best_p + gain_band[idx];
                tb_m[idx] = dir_p;
            }

            // Gap in right (consume left col i-1)
            if j >= l_up && j <= r_up {
                let pidx = off_up + (j - l_up);
                let pen_x = g_open_r[j];
                let xm = dm[pidx] - pen_x;
                let xx = dx[pidx];
                let xy = dy[pidx] - 0.5 * pen_x;
                if xx >= xm && xx >= xy {
                    dx[idx] = xx;
                    tb_x[idx] = 1;
                } else if xm >= xy {
                    dx[idx] = xm;
                    tb_x[idx] = 0;
                } else {
                    dx[idx] = xy;
                    tb_x[idx] = 2;
                }
            }

            // Gap in left (consume right col j-1)
            if j > li_b {
                let pidx = idx - 1;
                let pen_y = g_open_l[i];
                let ym = dm[pidx] - pen_y;
                let yy = dy[pidx];
                let yx = dx[pidx] - 0.5 * pen_y;
                if yy >= ym && yy >= yx {
                    dy[idx] = yy;
                    tb_y[idx] = 2;
                } else if ym >= yx {
                    dy[idx] = ym;
                    tb_y[idx] = 0;
                } else {
                    dy[idx] = yx;
                    tb_y[idx] = 1;
                }
            }
        }
    }

    let end_idx = row_off[ll] + (lr - band.lo[ll]);
    let (best_hybrid_score, mut st) = if dm[end_idx] >= dx[end_idx] && dm[end_idx] >= dy[end_idx] {
        (dm[end_idx], 0u8)
    } else if dx[end_idx] >= dy[end_idx] {
        (dx[end_idx], 1u8)
    } else {
        (dy[end_idx], 2u8)
    };

    let mut path: Vec<(Option<usize>, Option<usize>)> = Vec::with_capacity(ll + lr);
    let mut a = ll;
    let mut b = lr;
    while a > 0 || b > 0 {
        if a == 0 {
            path.push((None, Some(b - 1)));
            b -= 1;
            continue;
        }
        if b == 0 {
            path.push((Some(a - 1), None));
            a -= 1;
            continue;
        }
        let idx = row_off[a] + (b - band.lo[a]);
        match st {
            0 => {
                path.push((Some(a - 1), Some(b - 1)));
                st = tb_m[idx];
                a -= 1;
                b -= 1;
            }
            1 => {
                path.push((Some(a - 1), None));
                st = tb_x[idx];
                a -= 1;
            }
            _ => {
                path.push((None, Some(b - 1)));
                st = tb_y[idx];
                b -= 1;
            }
        }
    }
    path.reverse();

    let new_len = path.len();
    let mut seq_ids = Vec::with_capacity(nl + nr);
    seq_ids.extend_from_slice(&left.seq_ids);
    seq_ids.extend_from_slice(&right.seq_ids);

    let mut cols = vec![Vec::with_capacity(new_len); nl + nr];
    for &(la, rb) in &path {
        for li in 0..nl {
            cols[li].push(la.and_then(|c| left.cols[li][c]));
        }
        for rj in 0..nr {
            cols[nl + rj].push(rb.and_then(|c| right.cols[rj][c]));
        }
    }

    HybridAlignOutput {
        merged: SubProfile {
            seq_ids,
            cols,
            len: new_len,
        },
        best_hybrid_score,
        existing_hybrid_score,
    }
}

/// Progressive v0.2 Balanced-MEA alignment traversing the BIONJ `tau_AA` guide tree bottom-up
/// over `SparsePostGraph` (supports both Tier A complete and Tier B sparse graphs).
pub fn progressive_align_v2(
    tree: &GuideTree,
    graph: &SparsePostGraph,
    structs: &[StructuralProfile],
    seq_weights: &[f64],
    seq_lens: &[usize],
    tau_match: f32,
    gap_smooth: f32,
) -> Msa {
    let n = seq_lens.len();
    if n == 0 {
        return Msa { rows: Vec::new() };
    }
    fn recurse(
        node: &GuideNode,
        graph: &SparsePostGraph,
        structs: &[StructuralProfile],
        seq_weights: &[f64],
        seq_lens: &[usize],
        tau_match: f32,
        gap_smooth: f32,
    ) -> SubProfile {
        match node {
            GuideNode::Leaf(id) => SubProfile::singleton(*id, seq_lens[*id]),
            GuideNode::Internal { left, right, .. } => {
                let pl = recurse(
                    left,
                    graph,
                    structs,
                    seq_weights,
                    seq_lens,
                    tau_match,
                    gap_smooth,
                );
                let pr = recurse(
                    right,
                    graph,
                    structs,
                    seq_weights,
                    seq_lens,
                    tau_match,
                    gap_smooth,
                );
                align_profiles_hybrid_v2(
                    &pl,
                    &pr,
                    graph,
                    structs,
                    seq_weights,
                    tau_match,
                    gap_smooth,
                    None,
                    0.0,
                    None,
                )
                .merged
            }
        }
    }

    let final_prof = recurse(
        &tree.root,
        graph,
        structs,
        seq_weights,
        seq_lens,
        tau_match,
        gap_smooth,
    );
    final_prof.into_msa(n)
}

// ============================================================================
// Non-Fabricating CodonSpan Projection v0.2 (`Patch U1`)
// ============================================================================

/// Returns the canonical stop triplet for `gcode` (used only if `include_terminal_stop == true`
/// without raw sequences).
fn canonical_stop_triplet(gcode: &GeneticCode) -> [u8; 3] {
    // Prefer TAA when it is a stop (Tables 1, 2, 4, 5, 9, 11, 12), else TGA (Table 6), etc.
    if gcode.is_stop_bases(b'T', b'A', b'A') {
        *b"TAA"
    } else if gcode.is_stop_bases(b'T', b'G', b'A') {
        *b"TGA"
    } else if gcode.is_stop_bases(b'T', b'A', b'G') {
        *b"TAG"
    } else {
        for c64 in 0..64u8 {
            if gcode.is_stop_64(c64) {
                return codon64_bases(c64);
            }
        }
        *b"NNN"
    }
}

/// Projects aligned codon-index rows through exact non-fabricating `CodonSpan` records
/// (`Patch U1`):
/// - Renders codons via `CodonSpan::render_codon(fs_char)` (`N` or `!` for missing `-1`/`-2`
///   slots; ZERO A/C/G/T base fabrication).
/// - Renders AA via `CodonSpan::render_aa_char(gcode, fs_char)` (honors Table-11 `GTG`/`TTG`
///   start codon -> `'M'`, `'!'` under `MacseBang`, resolved AA or `'X'` under `IupacN`).
/// - Appends a trailing terminal stop column (`*` / stop triplet) ONLY when
///   `include_terminal_stop == true` (default `false` for IQ-TREE / PAML / HyPhy compatibility).
pub fn project_msa_to_strings_v2(
    genes: &[DiscoveredGene],
    msa: &Msa,
    gcode: &GeneticCode,
    fs_char: FsChar,
    include_terminal_stop: bool,
) -> (Vec<(String, String)>, Vec<(String, String)>) {
    project_msa_to_strings_v2_with_raw(genes, msa, gcode, fs_char, include_terminal_stop, None)
}

/// Variant of `project_msa_to_strings_v2` accepting optional raw input nucleotide slices so
/// `include_terminal_stop == true` extracts the exact verbatim genomic stop triplet without
/// guessing between `TAA`/`TAG`/`TGA`.
pub fn project_msa_to_strings_v2_with_raw(
    genes: &[DiscoveredGene],
    msa: &Msa,
    gcode: &GeneticCode,
    fs_char: FsChar,
    include_terminal_stop: bool,
    raw_seqs: Option<&[&[u8]]>,
) -> (Vec<(String, String)>, Vec<(String, String)>) {
    let append_stop = include_terminal_stop && genes.iter().any(|g| g.terminal_stop.is_some());
    let fallback_stop = canonical_stop_triplet(gcode);

    let mut aa_entries = Vec::with_capacity(genes.len());
    let mut codon_entries = Vec::with_capacity(genes.len());

    for (s_idx, gene) in genes.iter().enumerate() {
        let row = &msa.rows[s_idx];
        let extra = if append_stop { 1 } else { 0 };
        let mut aa_s = String::with_capacity(row.len() + extra);
        let mut cod_s = String::with_capacity((row.len() + extra) * 3);

        for &cell in row {
            match cell {
                Some(k) => {
                    let c = &gene.codons[k as usize];
                    aa_s.push(c.render_aa_char(gcode, fs_char));
                    let bases = c.render_codon(fs_char);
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

        if append_stop {
            if let Some((st, en)) = gene.terminal_stop {
                aa_s.push('*');
                let mut stop_bases = fallback_stop;
                if let Some(raws) = raw_seqs {
                    if s_idx < raws.len() && en <= gene.orig_len && en.saturating_sub(st) == 3 {
                        let raw = raws[s_idx];
                        if raw.len() == gene.orig_len {
                            let oriented = match gene.strand {
                                Strand::Plus => raw[st..en].to_vec(),
                                Strand::Minus => {
                                    let rc = reverse_complement(raw);
                                    rc[st..en].to_vec()
                                }
                            };
                            if oriented.len() == 3 {
                                stop_bases = [
                                    oriented[0].to_ascii_uppercase(),
                                    oriented[1].to_ascii_uppercase(),
                                    oriented[2].to_ascii_uppercase(),
                                ];
                            }
                        }
                    }
                }
                cod_s.push(stop_bases[0] as char);
                cod_s.push(stop_bases[1] as char);
                cod_s.push(stop_bases[2] as char);
            } else {
                aa_s.push('-');
                cod_s.push_str("---");
            }
        }

        aa_entries.push((gene.seq_id.clone(), aa_s));
        codon_entries.push((gene.seq_id.clone(), cod_s));
    }

    (aa_entries, codon_entries)
}

// ============================================================================
// Wave B Backward-Compatible v0.1 Profile-Profile MEA API (preserved verbatim)
// ============================================================================

/// Legacy v0.1 Balanced-MEA profile-profile alignment (preserved for Wave B compatibility).
#[allow(clippy::too_many_arguments)]
pub fn align_profiles_mea(
    left: &SubProfile,
    right: &SubProfile,
    cons: &[SparsePosterior],
    unaligned: &[Vec<f32>],
    structs: &[StructuralProfile],
    seq_weights: &[f64],
    n_total: usize,
    tau_match: f32,
    gap_smooth: f32,
) -> SubProfile {
    let ll = left.len;
    let lr = right.len;
    let nl = left.seq_ids.len();
    let nr = right.seq_ids.len();

    if ll == 0 {
        let mut cols = vec![vec![None; lr]; nl];
        cols.extend(right.cols.iter().cloned());
        let mut seq_ids = left.seq_ids.clone();
        seq_ids.extend_from_slice(&right.seq_ids);
        return SubProfile {
            seq_ids,
            cols,
            len: lr,
        };
    }
    if lr == 0 {
        let mut cols = left.cols.clone();
        cols.extend(vec![vec![None; ll]; nr]);
        let mut seq_ids = left.seq_ids.clone();
        seq_ids.extend_from_slice(&right.seq_ids);
        return SubProfile {
            seq_ids,
            cols,
            len: ll,
        };
    }

    let mut right_pos_to_col: Vec<Vec<u32>> = Vec::with_capacity(nr);
    for (rj, &_s_r) in right.seq_ids.iter().enumerate() {
        let mut max_r = 0usize;
        for &cell in &right.cols[rj] {
            if let Some(k) = cell {
                max_r = max_r.max(k as usize + 1);
            }
        }
        let mut map = vec![u32::MAX; max_r];
        for (c, &cell) in right.cols[rj].iter().enumerate() {
            if let Some(k) = cell {
                map[k as usize] = c as u32;
            }
        }
        right_pos_to_col.push(map);
    }

    let sum_wl: f64 = left.seq_ids.iter().map(|&s| seq_weights[s]).sum();
    let sum_wr: f64 = right.seq_ids.iter().map(|&s| seq_weights[s]).sum();
    let inv_norm = if sum_wl * sum_wr > 0.0 {
        1.0 / (sum_wl * sum_wr)
    } else {
        1.0 / (nl * nr) as f64
    };

    let mut gain = vec![0.0f32; ll * lr];

    for (li, &xl) in left.seq_ids.iter().enumerate() {
        let wl = seq_weights[xl];
        for (rj, &yr) in right.seq_ids.iter().enumerate() {
            let wr = seq_weights[yr];
            let w_xy = (wl * wr * inv_norm) as f32;
            let pmat = &cons[xl * n_total + yr];
            let rmap = &right_pos_to_col[rj];
            for (a, &cell_l) in left.cols[li].iter().enumerate() {
                if let Some(ix) = cell_l {
                    let row_off = a * lr;
                    for &(jy, p) in &pmat.rows[ix as usize] {
                        let ju = jy as usize;
                        if ju < rmap.len() {
                            let b = rmap[ju];
                            if b != u32::MAX {
                                gain[row_off + b as usize] += 2.0 * w_xy * p;
                            }
                        }
                    }
                }
            }
        }
    }

    if tau_match > 0.0 {
        let half_tau = 0.5 * tau_match;
        let mut u_left_term = vec![0.0f32; ll * lr];
        for (li, &xl) in left.seq_ids.iter().enumerate() {
            let wl = seq_weights[xl];
            for (rj, &yr) in right.seq_ids.iter().enumerate() {
                let wr = seq_weights[yr];
                let w_xy = (wl * wr * inv_norm) as f32 * half_tau;
                let u_xy = &unaligned[xl * n_total + yr];
                let u_yx = &unaligned[yr * n_total + xl];
                for a in 0..ll {
                    if let Some(ix) = left.cols[li][a] {
                        let ux_val = u_xy[ix as usize];
                        let row_off = a * lr;
                        for b in 0..lr {
                            if let Some(jy) = right.cols[rj][b] {
                                u_left_term[row_off + b] += w_xy * (ux_val + u_yx[jy as usize]);
                            }
                        }
                    }
                }
            }
        }
        for k in 0..(ll * lr) {
            gain[k] -= u_left_term[k];
        }
    }

    let mut g_open_l = vec![gap_smooth; ll + 1];
    let mut g_open_r = vec![gap_smooth; lr + 1];
    if gap_smooth > 0.0 {
        for a in 0..=ll {
            let mut sum_p = 0.0f32;
            let mut sum_w = 0.0f32;
            for (li, &xl) in left.seq_ids.iter().enumerate() {
                let b_idx = if a < ll {
                    left.cols[li][a].map(|k| k as usize)
                } else {
                    left.cols[li]
                        .iter()
                        .rev()
                        .find_map(|&c| c.map(|k| k as usize + 1))
                };
                if let Some(pos) = b_idx {
                    let st = &structs[xl];
                    let p = st.gap_perm[pos.min(st.gap_perm.len() - 1)];
                    let w = seq_weights[xl] as f32;
                    sum_p += w * p;
                    sum_w += w;
                }
            }
            let mean_phi = if sum_w > 0.0 { sum_p / sum_w } else { 1.0 };
            g_open_l[a] = gap_smooth / mean_phi.clamp(0.65, 1.45);
        }
        for b in 0..=lr {
            let mut sum_p = 0.0f32;
            let mut sum_w = 0.0f32;
            for (rj, &yr) in right.seq_ids.iter().enumerate() {
                let b_idx = if b < lr {
                    right.cols[rj][b].map(|k| k as usize)
                } else {
                    right.cols[rj]
                        .iter()
                        .rev()
                        .find_map(|&c| c.map(|k| k as usize + 1))
                };
                if let Some(pos) = b_idx {
                    let st = &structs[yr];
                    let p = st.gap_perm[pos.min(st.gap_perm.len() - 1)];
                    let w = seq_weights[yr] as f32;
                    sum_p += w * p;
                    sum_w += w;
                }
            }
            let mean_phi = if sum_w > 0.0 { sum_p / sum_w } else { 1.0 };
            g_open_r[b] = gap_smooth / mean_phi.clamp(0.65, 1.45);
        }
    }

    let w = lr + 1;
    let n_cells = (ll + 1) * w;
    let neg = -1e9f32;
    let mut dm = vec![neg; n_cells];
    let mut dx = vec![neg; n_cells];
    let mut dy = vec![neg; n_cells];
    let mut tb_m = vec![0u8; n_cells];
    let mut tb_x = vec![0u8; n_cells];
    let mut tb_y = vec![0u8; n_cells];

    dm[0] = 0.0;
    for a in 1..=ll {
        let open = if a == 1 { -0.5 * g_open_r[0] } else { 0.0 };
        dx[a * w] = open;
        tb_x[a * w] = 1;
    }
    for b in 1..=lr {
        let open = if b == 1 { -0.5 * g_open_l[0] } else { 0.0 };
        dy[b] = open;
        tb_y[b] = 1;
    }

    for a in 1..=ll {
        let row = a * w;
        let prow = (a - 1) * w;
        let grow = (a - 1) * lr;
        for b in 1..=lr {
            let idx = row + b;
            let pm = dm[prow + b - 1];
            let px = dx[prow + b - 1];
            let py = dy[prow + b - 1];
            let (best_p, dir_p) = if pm >= px && pm >= py {
                (pm, 0u8)
            } else if px >= py {
                (px, 1u8)
            } else {
                (py, 2u8)
            };
            dm[idx] = best_p + gain[grow + b - 1];
            tb_m[idx] = dir_p;

            let pen_x = g_open_r[b];
            let xo = dm[prow + b] - pen_x;
            let xe = dx[prow + b];
            if xo >= xe {
                dx[idx] = xo;
                tb_x[idx] = 0;
            } else {
                dx[idx] = xe;
                tb_x[idx] = 1;
            }

            let pen_y = g_open_l[a];
            let yo = dm[row + b - 1] - pen_y;
            let ye = dy[row + b - 1];
            if yo >= ye {
                dy[idx] = yo;
                tb_y[idx] = 0;
            } else {
                dy[idx] = ye;
                tb_y[idx] = 2;
            }
        }
    }

    let end = ll * w + lr;
    let mut st = if dm[end] >= dx[end] && dm[end] >= dy[end] {
        0u8
    } else if dx[end] >= dy[end] {
        1u8
    } else {
        2u8
    };

    let mut path: Vec<(Option<usize>, Option<usize>)> = Vec::with_capacity(ll + lr);
    let mut a = ll;
    let mut b = lr;
    while a > 0 || b > 0 {
        if a == 0 {
            path.push((None, Some(b - 1)));
            b -= 1;
            continue;
        }
        if b == 0 {
            path.push((Some(a - 1), None));
            a -= 1;
            continue;
        }
        let idx = a * w + b;
        match st {
            0 => {
                path.push((Some(a - 1), Some(b - 1)));
                st = tb_m[idx];
                a -= 1;
                b -= 1;
            }
            1 => {
                path.push((Some(a - 1), None));
                st = tb_x[idx];
                a -= 1;
            }
            _ => {
                path.push((None, Some(b - 1)));
                st = tb_y[idx];
                b -= 1;
            }
        }
    }
    path.reverse();

    let new_len = path.len();
    let mut seq_ids = Vec::with_capacity(nl + nr);
    seq_ids.extend_from_slice(&left.seq_ids);
    seq_ids.extend_from_slice(&right.seq_ids);

    let mut cols = vec![Vec::with_capacity(new_len); nl + nr];
    for &(la, rb) in &path {
        for li in 0..nl {
            cols[li].push(la.and_then(|c| left.cols[li][c]));
        }
        for rj in 0..nr {
            cols[nl + rj].push(rb.and_then(|c| right.cols[rj][c]));
        }
    }

    SubProfile {
        seq_ids,
        cols,
        len: new_len,
    }
}

/// Legacy v0.1 progressive Balanced-MEA alignment (preserved for Wave B compatibility).
#[allow(clippy::too_many_arguments)]
pub fn progressive_align(
    tree: &GuideTree,
    cons: &[SparsePosterior],
    unaligned: &[Vec<f32>],
    structs: &[StructuralProfile],
    seq_weights: &[f64],
    aa_seqs: &[Vec<u8>],
    tau_match: f32,
    gap_smooth: f32,
) -> Msa {
    let n = aa_seqs.len();
    fn recurse(
        node: &GuideNode,
        cons: &[SparsePosterior],
        unaligned: &[Vec<f32>],
        structs: &[StructuralProfile],
        seq_weights: &[f64],
        aa_seqs: &[Vec<u8>],
        n_total: usize,
        tau_match: f32,
        gap_smooth: f32,
    ) -> SubProfile {
        match node {
            GuideNode::Leaf(id) => SubProfile::singleton(*id, aa_seqs[*id].len()),
            GuideNode::Internal { left, right, .. } => {
                let pl = recurse(
                    left,
                    cons,
                    unaligned,
                    structs,
                    seq_weights,
                    aa_seqs,
                    n_total,
                    tau_match,
                    gap_smooth,
                );
                let pr = recurse(
                    right,
                    cons,
                    unaligned,
                    structs,
                    seq_weights,
                    aa_seqs,
                    n_total,
                    tau_match,
                    gap_smooth,
                );
                align_profiles_mea(
                    &pl,
                    &pr,
                    cons,
                    unaligned,
                    structs,
                    seq_weights,
                    n_total,
                    tau_match,
                    gap_smooth,
                )
            }
        }
    }

    let final_prof = recurse(
        &tree.root,
        cons,
        unaligned,
        structs,
        seq_weights,
        aa_seqs,
        n,
        tau_match,
        gap_smooth,
    );

    let mut rows = vec![Vec::new(); n];
    for (li, &seq_id) in final_prof.seq_ids.iter().enumerate() {
        rows[seq_id] = final_prof.cols[li].clone();
    }
    Msa { rows }
}
