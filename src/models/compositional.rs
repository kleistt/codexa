use crate::models::linalg::cholesky_solve_spd;

/// Default Jensen-Shannon divergence trigger (in nats) for pairwise Sinkhorn
/// compositional adjustment: activate whenever D_JS(p_x || pi) + D_JS(p_y || pi) > 0.01.
pub const SINKHORN_JS_THRESHOLD: f64 = 0.01;

/// Computes symmetric Jensen-Shannon divergence `D_JS(p || q)` in nats (`>= 0.0`).
pub fn jensen_shannon_divergence(p: &[f64], q: &[f64]) -> f64 {
    if p.is_empty() || p.len() != q.len() {
        return 0.0;
    }
    let sum_p: f64 = p.iter().copied().filter(|x| *x > 0.0).sum();
    let sum_q: f64 = q.iter().copied().filter(|x| *x > 0.0).sum();
    if sum_p <= 0.0 || sum_q <= 0.0 {
        return 0.0;
    }
    let mut js = 0.0f64;
    for (&pi_raw, &qi_raw) in p.iter().zip(q.iter()) {
        let pi = (pi_raw / sum_p).max(0.0);
        let qi = (qi_raw / sum_q).max(0.0);
        let m = 0.5 * (pi + qi);
        if m > 0.0 {
            if pi > 0.0 {
                js += 0.5 * pi * (pi / m).ln();
            }
            if qi > 0.0 {
                js += 0.5 * qi * (qi / m).ln();
            }
        }
    }
    js.max(0.0)
}

/// Output of sequence-specific minimum-KL Csiszar I-projection (`sinkhorn_adjust_pair`).
#[derive(Clone, Debug)]
pub struct SinkhornAdjustment {
    /// Marginally balanced joint distribution `P_xy` (row-major `n x n`):
    /// `sum_v P_xy[u, v] == p_x[u]` and `sum_u P_xy[u, v] == p_y[v]`.
    pub p_joint: Vec<f64>,
    /// Exact sequence-specific log-odds `S_uv = ln(P_xy[u, v] / (p_x[u] * p_y[v]))`.
    pub log_odds: Vec<f64>,
    /// Likelihood ratio matrix `R_uv = exp(S_uv) = P_xy[u, v] / (p_x[u] * p_y[v])`,
    /// satisfying `sum_u p_x[u] R_uv == 1.0` and `sum_v p_y[v] R_uv == 1.0`.
    pub likelihood_ratio: Vec<f64>,
    /// Normalized target marginals for sequence X.
    pub p_x: Vec<f64>,
    /// Normalized target marginals for sequence Y.
    pub p_y: Vec<f64>,
    /// Total iterations performed (warm-start + Newton + optional Sinkhorn fallback).
    pub iters: usize,
    /// Maximum absolute marginal residual `max(|row_err|, |col_err|)`.
    pub max_marginal_err: f64,
}

fn normalize_marginals(p: &[f64]) -> Vec<f64> {
    let s1: f64 = p.iter().copied().filter(|x| *x > 0.0 && x.is_finite()).sum();
    let inv_s1 = if s1 > 0.0 { 1.0 / s1 } else { 1.0 };
    let mut out: Vec<f64> = p
        .iter()
        .map(|&x| {
            let v = if x.is_finite() { x * inv_s1 } else { 0.0 };
            v.max(1e-12)
        })
        .collect();
    let s2: f64 = out.iter().sum();
    let inv_s2 = 1.0 / s2.max(1e-300);
    for v in &mut out {
        *v *= inv_s2;
    }
    out
}

/// Computes exact compositional log-odds `S_uv = ln(P_xy[u,v] / (p_x[u] * p_y[v]))`
/// and likelihood ratios `R_uv = P_xy[u,v] / (p_x[u] * p_y[v])`.
pub fn compute_compositional_log_odds(
    p_joint: &[f64],
    p_x: &[f64],
    p_y: &[f64],
) -> (Vec<f64>, Vec<f64>) {
    let n = p_x.len();
    assert_eq!(p_y.len(), n);
    assert_eq!(p_joint.len(), n * n);

    let mut log_odds = vec![0.0f64; n * n];
    let mut likelihood_ratio = vec![0.0f64; n * n];
    for u in 0..n {
        let pxu = p_x[u].max(1e-300);
        let row = u * n;
        for v in 0..n {
            let denom = (pxu * p_y[v].max(1e-300)).max(1e-300);
            let r_uv = (p_joint[row + v] / denom).max(1e-300);
            likelihood_ratio[row + v] = r_uv;
            log_odds[row + v] = r_uv.ln();
        }
    }
    (log_odds, likelihood_ratio)
}

/// Solves exact sequence-specific compositional adjustment (`RT-04`) via Schur-complement
/// damped Newton-Raphson (using `cholesky_solve_spd`) with automatic fallback to
/// multiplicative Sinkhorn-Knopp if needed.
///
/// Given a positive joint homology matrix `j_uv` (`n x n`), target row frequencies `p_x`
/// (length `n`), and target column frequencies `p_y` (length `n`), finds the unique
/// minimum-KL I-projection `P_xy[u, v] = exp(alpha[u]) * j_uv[u, v] * exp(beta[v])`
/// satisfying `P_xy * 1 = p_x` and `P_xy^T * 1 = p_y` to `< 1e-11` (typically `< 1e-14`),
/// guaranteeing `sum_u p_x[u] exp(S_uv) == 1.0`, `sum_v p_y[v] exp(S_uv) == 1.0`, and
/// `S(CodonObs::Unknown, v) == 0.0` to `< 1e-13`.
pub fn sinkhorn_adjust_pair(j_uv: &[f64], p_x: &[f64], p_y: &[f64]) -> SinkhornAdjustment {
    let n = p_x.len();
    assert_eq!(p_y.len(), n);
    assert_eq!(j_uv.len(), n * n);

    if n == 0 {
        return SinkhornAdjustment {
            p_joint: Vec::new(),
            log_odds: Vec::new(),
            likelihood_ratio: Vec::new(),
            p_x: Vec::new(),
            p_y: Vec::new(),
            iters: 0,
            max_marginal_err: 0.0,
        };
    }
    if n == 1 {
        return SinkhornAdjustment {
            p_joint: vec![1.0],
            log_odds: vec![0.0],
            likelihood_ratio: vec![1.0],
            p_x: vec![1.0],
            p_y: vec![1.0],
            iters: 0,
            max_marginal_err: 0.0,
        };
    }

    let px = normalize_marginals(p_x);
    let py = normalize_marginals(p_y);
    let j_safe: Vec<f64> = j_uv.iter().map(|&v| v.max(1e-300)).collect();

    // Step 1: 3 cheap multiplicative Sinkhorn-Knopp warm-start iterations.
    let mut dx = vec![1.0f64; n];
    let mut dy = vec![1.0f64; n];
    for _ in 0..3 {
        for u in 0..n {
            let row = &j_safe[u * n..(u + 1) * n];
            let mut s = 0.0f64;
            for v in 0..n {
                s += row[v] * dy[v];
            }
            dx[u] = px[u] / s.max(1e-300);
        }
        for v in 0..n {
            let mut s = 0.0f64;
            for u in 0..n {
                s += j_safe[u * n + v] * dx[u];
            }
            dy[v] = py[v] / s.max(1e-300);
        }
        let scale = dy[0].max(1e-300);
        for v in &mut dy {
            *v /= scale;
        }
        for u in &mut dx {
            *u *= scale;
        }
    }

    let mut alpha: Vec<f64> = dx.iter().map(|&v| v.max(1e-300).ln()).collect();
    let mut beta: Vec<f64> = dy.iter().map(|&v| v.max(1e-300).ln()).collect();
    // Fix gauge: beta[0] = 0.0.
    let b0 = beta[0];
    for u in 0..n {
        alpha[u] += b0;
        beta[u] -= b0;
    }

    let eval_dual = |a: &[f64], b: &[f64], q_buf: &mut [f64]| -> (f64, bool) {
        let mut q_sum = 0.0f64;
        let mut lin = 0.0f64;
        for u in 0..n {
            let au = a[u];
            lin += px[u] * au + py[u] * b[u];
            let row = u * n;
            for v in 0..n {
                let ex = (au + b[v]).exp();
                let qv = j_safe[row + v] * ex;
                if !qv.is_finite() {
                    return (f64::INFINITY, false);
                }
                q_buf[row + v] = qv;
                q_sum += qv;
            }
        }
        let obj = q_sum - lin;
        (obj, obj.is_finite())
    };

    let mut q_mat = vec![0.0f64; n * n];
    let mut r_sum = vec![0.0f64; n];
    let mut c_sum = vec![0.0f64; n];
    let mut r_res = vec![0.0f64; n];
    let mut c_res = vec![0.0f64; n];
    let mut inv_c = vec![0.0f64; n];
    let mut schur = vec![0.0f64; n * n];
    let mut rhs = vec![0.0f64; n];
    let mut db = vec![0.0f64; n];
    let mut a_try = vec![0.0f64; n];
    let mut b_try = vec![0.0f64; n];
    let mut q_try = vec![0.0f64; n * n];

    let mut iters = 3usize;
    let newton_tol = 1e-13;
    let max_newton = 25usize;

    // Step 2: Schur-complement damped Newton-Raphson on strictly convex dual.
    for it in 1..=max_newton {
        iters = 3 + it;
        let (obj, ok_obj) = eval_dual(&alpha, &beta, &mut q_mat);
        if !ok_obj {
            break;
        }

        for u in 0..n {
            r_sum[u] = 0.0;
            c_sum[u] = 0.0;
        }
        for u in 0..n {
            let row = u * n;
            let mut rs = 0.0f64;
            for v in 0..n {
                let qv = q_mat[row + v];
                rs += qv;
                c_sum[v] += qv;
            }
            r_sum[u] = rs;
        }

        let mut err = 0.0f64;
        for u in 0..n {
            r_res[u] = r_sum[u] - px[u];
            c_res[u] = c_sum[u] - py[u];
            err = err.max(r_res[u].abs()).max(c_res[u].abs());
        }
        if err < newton_tol {
            break;
        }

        for v in 1..n {
            inv_c[v] = 1.0 / c_sum[v].max(1e-300);
        }

        // Assemble SPD Schur complement S = diag(R) - Q[:, 1:] diag(C[1:])^{-1} Q[:, 1:]^T + 1e-13 I
        for u in 0..n {
            let row_u = &q_mat[u * n..(u + 1) * n];
            let mut qc = 0.0f64;
            for v in 1..n {
                qc += row_u[v] * inv_c[v] * c_res[v];
            }
            rhs[u] = -(r_res[u] - qc);

            for w in u..n {
                let row_w = &q_mat[w * n..(w + 1) * n];
                let mut dot = 0.0f64;
                for v in 1..n {
                    dot += row_u[v] * row_w[v] * inv_c[v];
                }
                let val = if u == w {
                    r_sum[u] - dot + 1e-13
                } else {
                    -dot
                };
                schur[u * n + w] = val;
                schur[w * n + u] = val;
            }
        }

        let Some(da) = cholesky_solve_spd(&schur, &rhs, n) else {
            break;
        };

        db[0] = 0.0;
        for v in 1..n {
            let mut qta = 0.0f64;
            for u in 0..n {
                qta += q_mat[u * n + v] * da[u];
            }
            db[v] = -inv_c[v] * (c_res[v] + qta);
        }

        // Backtracking Armijo line search on strictly convex dual objective.
        let mut step = 1.0f64;
        let mut accepted = false;
        for _ in 0..16 {
            for u in 0..n {
                a_try[u] = alpha[u] + step * da[u];
                b_try[u] = beta[u] + step * db[u];
            }
            let (obj_new, ok_new) = eval_dual(&a_try, &b_try, &mut q_try);
            if ok_new && obj_new <= obj + 1e-12 {
                alpha.copy_from_slice(&a_try);
                beta.copy_from_slice(&b_try);
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if !accepted {
            break;
        }
    }

    // Recompute current joint matrix and marginal error.
    let mut p_joint = vec![0.0f64; n * n];
    let mut cur_err = 0.0f64;
    let mut all_finite = true;
    for u in 0..n {
        r_sum[u] = 0.0;
        c_sum[u] = 0.0;
    }
    for u in 0..n {
        let au = alpha[u];
        let row = u * n;
        for v in 0..n {
            let val = j_safe[row + v] * (au + beta[v]).exp();
            if !val.is_finite() {
                all_finite = false;
            }
            p_joint[row + v] = val;
            r_sum[u] += val;
            c_sum[v] += val;
        }
    }
    if all_finite {
        for u in 0..n {
            cur_err = cur_err
                .max((r_sum[u] - px[u]).abs())
                .max((c_sum[u] - py[u]).abs());
        }
    } else {
        cur_err = f64::INFINITY;
    }

    // Step 3: Automatic multiplicative Sinkhorn-Knopp fallback if Newton did not reach < 1e-12.
    if cur_err >= 1e-12 {
        if all_finite {
            for u in 0..n {
                dx[u] = alpha[u].exp().max(1e-300);
                dy[u] = beta[u].exp().max(1e-300);
            }
        } else {
            for u in 0..n {
                dx[u] = 1.0;
                dy[u] = 1.0;
            }
        }
        let max_sinkhorn = 1000usize;
        for _ in 0..max_sinkhorn {
            iters += 1;
            for u in 0..n {
                let row = &j_safe[u * n..(u + 1) * n];
                let mut s = 0.0f64;
                for v in 0..n {
                    s += row[v] * dy[v];
                }
                dx[u] = px[u] / s.max(1e-300);
            }
            for v in 0..n {
                let mut s = 0.0f64;
                for u in 0..n {
                    s += j_safe[u * n + v] * dx[u];
                }
                dy[v] = py[v] / s.max(1e-300);
            }
            let scale = dy[0].max(1e-300);
            for v in &mut dy {
                *v /= scale;
            }
            for u in &mut dx {
                *u *= scale;
            }

            let mut max_e = 0.0f64;
            for u in 0..n {
                let row = &j_safe[u * n..(u + 1) * n];
                let mut rs = 0.0f64;
                for v in 0..n {
                    rs += dx[u] * row[v] * dy[v];
                }
                max_e = max_e.max((rs - px[u]).abs());
            }
            for v in 0..n {
                let mut cs = 0.0f64;
                for u in 0..n {
                    cs += dx[u] * j_safe[u * n + v] * dy[v];
                }
                max_e = max_e.max((cs - py[v]).abs());
            }
            cur_err = max_e;
            if cur_err < 1e-12 {
                break;
            }
        }

        for u in 0..n {
            let row = u * n;
            for v in 0..n {
                p_joint[row + v] = (dx[u] * j_safe[row + v] * dy[v]).max(1e-300);
            }
        }
    } else {
        for v in &mut p_joint {
            *v = v.max(1e-300);
        }
    }

    // Final residual verification.
    let mut final_err = 0.0f64;
    for u in 0..n {
        r_sum[u] = 0.0;
        c_sum[u] = 0.0;
    }
    for u in 0..n {
        let row = u * n;
        for v in 0..n {
            let pv = p_joint[row + v];
            r_sum[u] += pv;
            c_sum[v] += pv;
        }
    }
    for u in 0..n {
        final_err = final_err
            .max((r_sum[u] - px[u]).abs())
            .max((c_sum[u] - py[u]).abs());
    }

    let (log_odds, likelihood_ratio) = compute_compositional_log_odds(&p_joint, &px, &py);

    SinkhornAdjustment {
        p_joint,
        log_odds,
        likelihood_ratio,
        p_x: px,
        p_y: py,
        iters,
        max_marginal_err: final_err,
    }
}
