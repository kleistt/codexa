use crate::align::mea_profile::{align_profiles_mea, Msa, SubProfile};
use crate::align::pair_hmm::SparsePosterior;
use crate::align::tree::GuideTree;
use crate::models::structure::StructuralProfile;

/// Computes global weighted Balanced Expected Accuracy objective J(M) for an MSA.
pub fn compute_global_ea(
    msa: &Msa,
    cons: &[SparsePosterior],
    unaligned: &[Vec<f32>],
    seq_weights: &[f64],
    tau_match: f32,
) -> f64 {
    let n = msa.num_seqs();
    let n_cols = msa.num_cols();
    if n < 2 || n_cols == 0 {
        return 0.0;
    }

    let mut total = 0.0f64;
    let half_tau = 0.5 * tau_match as f64;

    for x in 0..n {
        let wx = seq_weights[x];
        let row_x = &msa.rows[x];
        for y in (x + 1)..n {
            let wxy = wx * seq_weights[y];
            let pmat = &cons[x * n + y];
            let uxy = &unaligned[x * n + y];
            let uyx = &unaligned[y * n + x];
            let row_y = &msa.rows[y];

            let mut pair_sc = 0.0f64;
            for c in 0..n_cols {
                if let (Some(ix), Some(jy)) = (row_x[c], row_y[c]) {
                    let row = &pmat.rows[ix as usize];
                    let p_match = match row.binary_search_by_key(&jy, |&(col, _)| col) {
                        Ok(idx) => row[idx].1 as f64,
                        Err(_) => 0.0,
                    };
                    let u_pen = if half_tau > 0.0 {
                        half_tau * (uxy[ix as usize] as f64 + uyx[jy as usize] as f64)
                    } else {
                        0.0
                    };
                    pair_sc += 2.0 * p_match - u_pen;
                }
            }
            total += wxy * pair_sc;
        }
    }
    total
}

/// Computes per-column posterior reliability confidence C(col) in [0.0, 1.0].
pub fn compute_column_confidence(
    msa: &Msa,
    cons: &[SparsePosterior],
    seq_weights: &[f64],
) -> Vec<f32> {
    let n = msa.num_seqs();
    let n_cols = msa.num_cols();
    let mut conf = vec![1.0f32; n_cols];
    if n < 2 {
        return conf;
    }

    for c in 0..n_cols {
        let mut p_sum = 0.0f64;
        let mut w_sum = 0.0f64;
        for x in 0..n {
            if let Some(ix) = msa.rows[x][c] {
                for y in (x + 1)..n {
                    if let Some(jy) = msa.rows[y][c] {
                        let wxy = seq_weights[x] * seq_weights[y];
                        let row = &cons[x * n + y].rows[ix as usize];
                        let p = match row.binary_search_by_key(&jy, |&(col, _)| col) {
                            Ok(idx) => row[idx].1 as f64,
                            Err(_) => 0.0,
                        };
                        p_sum += wxy * p;
                        w_sum += wxy;
                    }
                }
            }
        }
        conf[c] = if w_sum > 0.0 {
            (p_sum / w_sum).clamp(0.0, 1.0) as f32
        } else {
            0.5
        };
    }
    conf
}

struct XorShift64(u64);
impl XorShift64 {
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
}

/// Iterative tree-edge and randomized bipartition refinement strictly maximizing
/// the global Consistency Balanced-MEA objective J(M).
#[allow(clippy::too_many_arguments)]
pub fn iterative_refinement(
    mut current: Msa,
    tree: &GuideTree,
    cons: &[SparsePosterior],
    unaligned: &[Vec<f32>],
    structs: &[StructuralProfile],
    seq_weights: &[f64],
    tau_match: f32,
    gap_smooth: f32,
    max_iters: usize,
    seed: u64,
) -> (Msa, f64) {
    let n = current.num_seqs();
    let mut best_score = compute_global_ea(&current, cons, unaligned, seq_weights, tau_match);
    let tree_splits = tree.bipartitions(n);
    let mut rng = XorShift64(seed.max(1) ^ 0x9e37_79b9_7f4a_7c15);

    let try_split = |cur_msa: &Msa, group_a: &[usize]| -> Option<(Msa, f64)> {
        if group_a.is_empty() || group_a.len() >= n {
            return None;
        }
        let mut in_a = vec![false; n];
        for &s in group_a {
            in_a[s] = true;
        }
        let group_b: Vec<usize> = (0..n).filter(|&s| !in_a[s]).collect();
        let pa = SubProfile::extract_from_msa(cur_msa, group_a);
        let pb = SubProfile::extract_from_msa(cur_msa, &group_b);
        let merged = align_profiles_mea(
            &pa,
            &pb,
            cons,
            unaligned,
            structs,
            seq_weights,
            n,
            tau_match,
            gap_smooth,
        );
        let mut rows = vec![Vec::new(); n];
        for (li, &sid) in merged.seq_ids.iter().enumerate() {
            rows[sid] = merged.cols[li].clone();
        }
        let cand = Msa { rows };
        let sc = compute_global_ea(&cand, cons, unaligned, seq_weights, tau_match);
        Some((cand, sc))
    };

    // Phase 1: Leave-one-out single-sequence re-alignment sweeps + guide tree bipartitions
    let mut no_improve = 0usize;
    let mut iter = 0usize;

    // First sweep tree bipartitions
    for sp in &tree_splits {
        if iter >= max_iters {
            break;
        }
        iter += 1;
        if let Some((cand, sc)) = try_split(&current, sp) {
            if sc > best_score + 1e-6 {
                current = cand;
                best_score = sc;
                no_improve = 0;
            } else {
                no_improve += 1;
            }
        }
    }

    // Alternating single-sequence leave-one-out sweeps & random balanced bipartitions
    while iter < max_iters && no_improve < 10 {
        let split: Vec<usize> = if iter % 3 == 0 {
            let s = (rng.next_u64() as usize) % n;
            vec![s]
        } else {
            let mut g = Vec::new();
            for s in 0..n {
                if (rng.next_u64() & 1) == 0 {
                    g.push(s);
                }
            }
            if g.is_empty() {
                g.push(0);
            } else if g.len() == n {
                g.pop();
            }
            g
        };

        iter += 1;
        if let Some((cand, sc)) = try_split(&current, &split) {
            if sc > best_score + 1e-6 {
                current = cand;
                best_score = sc;
                no_improve = 0;
            } else {
                no_improve += 1;
            }
        } else {
            no_improve += 1;
        }
    }

    (current, best_score)
}
