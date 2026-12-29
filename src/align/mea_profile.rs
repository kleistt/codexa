use crate::align::pair_hmm::SparsePosterior;
use crate::align::tree::{GuideNode, GuideTree};
use crate::models::structure::StructuralProfile;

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
}

/// Aligns two sub-profiles maximizing Over-Alignment-Resistant Balanced Expected Accuracy:
///   G(a, b) = sum_{X in L, Y in R} w_X * w_Y * [ 2 * P_cons(i_X ~ j_Y) - tau * 0.5 * (U_XY(i_X) + U_YX(j_Y)) ]
///             / (sum_{X in L} w_X * sum_{Y in R} w_Y)
/// with a tiny structure-modulated gap-placement smoothness regularizer to keep loops clean.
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

    // Map each residue index of each sequence in `right` to its column index in `right`
    let mut right_pos_to_col: Vec<Vec<u32>> = Vec::with_capacity(nr);
    for (rj, &s_r) in right.seq_ids.iter().enumerate() {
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
        let _ = s_r;
        right_pos_to_col.push(map);
    }

    // Normalize cross-group pair weights so w_X * w_Y sums to 1.0
    let sum_wl: f64 = left.seq_ids.iter().map(|&s| seq_weights[s]).sum();
    let sum_wr: f64 = right.seq_ids.iter().map(|&s| seq_weights[s]).sum();
    let inv_norm = if sum_wl * sum_wr > 0.0 {
        1.0 / (sum_wl * sum_wr)
    } else {
        1.0 / (nl * nr) as f64
    };

    // Match gain matrix G[a * lr + b]
    let mut gain = vec![0.0f32; ll * lr];

    // 1. Accumulate positive consistency expected-accuracy term: 2 * P_cons(i_X ~ j_Y)
    //    AND subtract exact unaligned penalty for every occupied pair (X at a, Y at b)
    //    Fast separable unaligned computation:
    //    For each pair (X, Y), sum_{a, b: occ} w_xy * (-tau/2) * (U_XY[i_X] + U_YX[j_Y])
    //    Let u_l_tot[a] = sum_{X occ at a} w_X * (sum_{Y} w_Y * U_XY[i_X])?
    //    Wait: only Y occupied at b! So precompute per-sequence occupied weights across cols.
    let mut r_occ_w = vec![0.0f32; lr];
    for b in 0..lr {
        let mut s = 0.0f64;
        for (rj, &yr) in right.seq_ids.iter().enumerate() {
            if right.cols[rj][b].is_some() {
                s += seq_weights[yr];
            }
        }
        r_occ_w[b] = s as f32;
    }

    // Exact cross-pair gain accumulation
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

    // Subtract Balanced-MEA unaligned penalty when tau_match > 0
    if tau_match > 0.0 {
        let half_tau = 0.5 * tau_match;
        // Precompute exact per-col weighted unaligned contribution from Left -> Right and Right -> Left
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

    // Precompute tiny structure-modulated boundary gap-placement smoothness regularizer
    // (keeps ties and zero-posterior insertions cleanly grouped inside flexible coils/loops!).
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

    // Standard affine MEA DP maximizing total Balanced Expected Accuracy
    let w = lr + 1;
    let n_cells = (ll + 1) * w;
    let neg = -1e9f32;
    let mut dm = vec![neg; n_cells];
    let mut dx = vec![neg; n_cells]; // left col consumed (gap in right)
    let mut dy = vec![neg; n_cells]; // right col consumed (gap in left)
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
            // Match (a-1, b-1)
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

            // Gap in right (advance left col a-1)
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

            // Gap in left (advance right col b-1)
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

/// Progressive Balanced-MEA alignment traversing the BIONJ guide tree bottom-up.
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
