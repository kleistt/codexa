use crate::align::pair_hmm::SparsePosterior;
use rayon::prelude::*;

/// Runs `rounds` iterations of Clade-Balanced & Evolutionary-Path-Reliability-Weighted
/// Sparse Probabilistic Consistency Transformation (DW-PCT):
///
///   P'(X_i ~ Y_j) = [ w_self * P(X_i ~ Y_j) + sum_Z coeff(X,Z,Y) * sum_k P(X_i ~ Z_k) P(Z_k ~ Y_j) ]
///                   / [ w_self + sum_Z coeff(X,Z,Y) ]
///
/// where coeff(X,Z,Y) = w_Z * exp( -alpha * max(0, d_XZ + d_ZY - d_XY) ).
pub fn run_consistency_transform(
    initial: &[SparsePosterior],
    dists: &[f64],
    seq_weights: &[f64],
    n: usize,
    rounds: usize,
    alpha: f64,
) -> Vec<SparsePosterior> {
    let mut current = initial.to_vec();
    let min_keep = 0.002f32;

    let mut upper_pairs = Vec::with_capacity(n * (n - 1) / 2);
    for x in 0..n {
        for y in (x + 1)..n {
            upper_pairs.push((x, y));
        }
    }

    for _round in 0..rounds {
        let updated_upper: Vec<(usize, usize, SparsePosterior)> = upper_pairs
            .par_iter()
            .map(|&(x, y)| {
                let pxy = &current[x * n + y];
                let lx = pxy.lx;
                let ly = pxy.ly;
                let dxy = dists[x * n + y];

                // Precompute intermediate weights coeff_Z = w_Z * exp(-alpha * excess)
                let mut z_list: Vec<(usize, f32)> = Vec::with_capacity(n - 2);
                let mut coeff_sum = 0.0f32;
                for z in 0..n {
                    if z == x || z == y {
                        continue;
                    }
                    let excess = (dists[x * n + z] + dists[z * n + y] - dxy).max(0.0);
                    let path_r = (-alpha * excess).exp();
                    let c = (seq_weights[z] * path_r) as f32;
                    if c > 1e-6 {
                        z_list.push((z, c));
                        coeff_sum += c;
                    }
                }

                // Balanced self-weight (~2 average intermediates, ProbCons/MSAProbs optimal)
                let self_w = if !z_list.is_empty() {
                    2.0 * coeff_sum / z_list.len() as f32
                } else {
                    1.0
                };
                let denom = (self_w + coeff_sum).max(1e-9);
                let inv_denom = 1.0 / denom;

                let mut new_rows = vec![Vec::new(); lx];
                let mut acc = vec![0.0f32; ly];
                let mut touched: Vec<u32> = Vec::with_capacity(64);

                for i in 0..lx {
                    // Self contribution
                    for &(j, p) in &pxy.rows[i] {
                        let ju = j as usize;
                        if acc[ju] == 0.0 {
                            touched.push(j);
                        }
                        acc[ju] += self_w * p;
                    }

                    // Weighted transitive contributions via intermediate Z
                    for &(z, cz) in &z_list {
                        let pxz_row = &current[x * n + z].rows[i];
                        if pxz_row.is_empty() {
                            continue;
                        }
                        let pzy = &current[z * n + y];
                        for &(k, p_ik) in pxz_row {
                            let wp = cz * p_ik;
                            if wp < 1e-5 {
                                continue;
                            }
                            let pzy_row = &pzy.rows[k as usize];
                            for &(j, p_kj) in pzy_row {
                                let add = wp * p_kj;
                                if add < 1e-6 {
                                    continue;
                                }
                                let ju = j as usize;
                                if acc[ju] == 0.0 {
                                    touched.push(j);
                                }
                                acc[ju] += add;
                            }
                        }
                    }

                    if !touched.is_empty() {
                        touched.sort_unstable();
                        let out = &mut new_rows[i];
                        out.reserve(touched.len());
                        for &j in &touched {
                            let ju = j as usize;
                            let val = (acc[ju] * inv_denom).min(1.0);
                            acc[ju] = 0.0;
                            if val >= min_keep {
                                out.push((j, val));
                            }
                        }
                        touched.clear();
                    }
                }

                (x, y, SparsePosterior { lx, ly, rows: new_rows })
            })
            .collect();

        let mut next = vec![SparsePosterior::empty(0, 0); n * n];
        for (x, y, post) in updated_upper {
            let post_t = post.transpose();
            next[x * n + y] = post;
            next[y * n + x] = post_t;
        }
        current = next;
    }

    current
}
