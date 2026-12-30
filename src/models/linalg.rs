/// Pure-Rust Threshold Cyclic Jacobi eigensolver, Cholesky SPD linear solver,
/// and continuous-time reversible Markov chain (CTMC) diagonalizer.
#[derive(Clone, Debug)]
pub struct EigenResult {
    /// Eigenvalues sorted in descending order with deterministic index tie-breaking.
    pub values: Vec<f64>,
    /// Row-major matrix U of size n x n where column k is eigenvector k (U[i * n + k]).
    pub vectors: Vec<f64>,
    pub n: usize,
}

/// Computes all eigenvalues and eigenvectors of a real symmetric n x n matrix
/// using Threshold Cyclic Jacobi with relative Frobenius-norm stopping tolerance (RT-14).
pub fn jacobi_eigen(matrix: &[f64], n: usize) -> EigenResult {
    assert_eq!(matrix.len(), n * n);
    if n == 0 {
        return EigenResult {
            values: Vec::new(),
            vectors: Vec::new(),
            n: 0,
        };
    }

    let mut a = matrix.to_vec();
    let mut v = vec![0.0f64; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }

    // Symmetrize input defensively against tiny rounding asymmetry.
    for i in 0..n {
        for j in (i + 1)..n {
            let avg = 0.5 * (a[i * n + j] + a[j * n + i]);
            a[i * n + j] = avg;
            a[j * n + i] = avg;
        }
    }

    let mut frob_sq = 0.0f64;
    for &x in &a {
        frob_sq += x * x;
    }
    let frob = frob_sq.sqrt();
    let tol = 1e-13 * frob.max(1.0);
    let max_sweeps = 50usize;
    let n2 = (n * n) as f64;

    for sweep in 0..max_sweeps {
        let mut off_sq = 0.0f64;
        for p in 0..n {
            let row_p = p * n;
            for q in (p + 1)..n {
                let apq = a[row_p + q];
                off_sq += apq * apq;
            }
        }
        let off_norm = (2.0 * off_sq).sqrt();
        if off_norm <= tol {
            break;
        }

        // Dynamic threshold pass on initial sweeps, zero threshold thereafter.
        let thresh = if sweep < 3 {
            0.2 * off_norm / n2
        } else {
            0.0
        };

        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                let abs_apq = apq.abs();
                if abs_apq <= thresh {
                    continue;
                }
                let app = a[p * n + p];
                let aqq = a[q * n + q];
                if abs_apq <= 1e-15 * (app.abs() + aqq.abs()) {
                    continue;
                }
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                a[p * n + p] = app - t * apq;
                a[q * n + q] = aqq + t * apq;
                a[p * n + q] = 0.0;
                a[q * n + p] = 0.0;

                for r in 0..n {
                    if r == p || r == q {
                        continue;
                    }
                    let arp = a[r * n + p];
                    let arq = a[r * n + q];
                    let nrp = c * arp - s * arq;
                    let nrq = s * arp + c * arq;
                    a[r * n + p] = nrp;
                    a[p * n + r] = nrp;
                    a[r * n + q] = nrq;
                    a[q * n + r] = nrq;
                }

                for r in 0..n {
                    let vrp = v[r * n + p];
                    let vrq = v[r * n + q];
                    v[r * n + p] = c * vrp - s * vrq;
                    v[r * n + q] = s * vrp + c * vrq;
                }
            }
        }
    }

    // Deterministic descending eigenvalue sort with stable index tie-breaking.
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| {
        a[j * n + j]
            .total_cmp(&a[i * n + i])
            .then_with(|| i.cmp(&j))
    });

    let mut values = Vec::with_capacity(n);
    let mut vectors = vec![0.0f64; n * n];
    for (new_k, &old_k) in order.iter().enumerate() {
        values.push(a[old_k * n + old_k]);
        for i in 0..n {
            vectors[i * n + new_k] = v[i * n + old_k];
        }
    }

    EigenResult { values, vectors, n }
}

/// Solves a symmetric positive-definite linear system `A x = b` via Cholesky (`L L^T`)
/// factorization with progressive tiny diagonal ridge fallback for numerical robustness.
/// Returns `None` if dimensions are inconsistent or factorization fails even with ridge.
pub fn cholesky_solve_spd(a: &[f64], b: &[f64], n: usize) -> Option<Vec<f64>> {
    if a.len() != n * n || b.len() != n {
        return None;
    }
    if n == 0 {
        return Some(Vec::new());
    }

    const RIDGES: [f64; 5] = [0.0, 1e-13, 1e-11, 1e-9, 1e-7];
    let mut l = vec![0.0f64; n * n];
    let mut y = vec![0.0f64; n];
    let mut x = vec![0.0f64; n];

    for &ridge in &RIDGES {
        let mut ok = true;
        for i in 0..n {
            let row_i = i * n;
            for j in 0..=i {
                let row_j = j * n;
                let mut sum = 0.5 * (a[row_i + j] + a[row_j + i]);
                if i == j {
                    sum += ridge;
                }
                for k in 0..j {
                    sum -= l[row_i + k] * l[row_j + k];
                }
                if i == j {
                    if sum <= 1e-18 || !sum.is_finite() {
                        ok = false;
                        break;
                    }
                    l[row_i + j] = sum.sqrt();
                } else {
                    l[row_i + j] = sum / l[row_j + j];
                }
            }
            if !ok {
                break;
            }
        }
        if !ok {
            continue;
        }

        // Forward substitution: L y = b
        for i in 0..n {
            let row_i = i * n;
            let mut sum = b[i];
            for k in 0..i {
                sum -= l[row_i + k] * y[k];
            }
            y[i] = sum / l[row_i + i];
        }

        // Backward substitution: L^T x = y
        for i in (0..n).rev() {
            let mut sum = y[i];
            for k in (i + 1)..n {
                sum -= l[k * n + i] * x[k];
            }
            x[i] = sum / l[i * n + i];
        }

        if x.iter().all(|v| v.is_finite()) {
            return Some(x);
        }
    }

    None
}

/// Diagonalized reversible continuous-time Markov chain:
///   Q_ij = R_ij * pi_j   (i != j),  Q_ii = -sum_{j != i} Q_ij
/// normalized so -sum_i pi_i Q_ii = 1.0 expected substitution per unit time.
#[derive(Clone, Debug)]
pub struct ReversibleCtmc {
    pub n: usize,
    pub pi: Vec<f64>,
    pub sqrt_pi: Vec<f64>,
    pub inv_sqrt_pi: Vec<f64>,
    pub eigvals: Vec<f64>,
    pub eigvecs: Vec<f64>,
    /// Normalization factor applied to the raw generator so expected rate equals 1.0.
    pub q_rate_norm: f64,
}

impl ReversibleCtmc {
    /// Builds a normalized reversible CTMC from symmetric exchangeabilities R (n x n)
    /// and equilibrium distribution pi (length n).
    pub fn from_exchangeability(exchangeability: &[f64], pi_in: &[f64], n: usize) -> Self {
        assert_eq!(exchangeability.len(), n * n);
        assert_eq!(pi_in.len(), n);

        let pi_sum: f64 = pi_in.iter().sum();
        let pi: Vec<f64> = pi_in.iter().map(|&x| (x / pi_sum).max(1e-12)).collect();
        let pi_sum2: f64 = pi.iter().sum();
        let pi: Vec<f64> = pi.iter().map(|&x| x / pi_sum2).collect();

        let sqrt_pi: Vec<f64> = pi.iter().map(|&x| x.sqrt()).collect();
        let inv_sqrt_pi: Vec<f64> = sqrt_pi.iter().map(|&x| 1.0 / x).collect();

        let mut q = vec![0.0f64; n * n];
        let mut expected_rate = 0.0f64;
        for i in 0..n {
            let mut row_sum = 0.0f64;
            for j in 0..n {
                if i == j {
                    continue;
                }
                let r = 0.5 * (exchangeability[i * n + j] + exchangeability[j * n + i]).max(0.0);
                let qij = r * pi[j];
                q[i * n + j] = qij;
                row_sum += qij;
            }
            q[i * n + i] = -row_sum;
            expected_rate += pi[i] * row_sum;
        }

        let norm = if expected_rate > 0.0 {
            1.0 / expected_rate
        } else {
            1.0
        };
        for x in &mut q {
            *x *= norm;
        }

        let mut sym_a = vec![0.0f64; n * n];
        for i in 0..n {
            for j in 0..n {
                sym_a[i * n + j] = sqrt_pi[i] * q[i * n + j] * inv_sqrt_pi[j];
            }
        }

        let eig = jacobi_eigen(&sym_a, n);
        let mut eigvals = eig.values;
        for ev in &mut eigvals {
            if *ev > 0.0 {
                *ev = 0.0;
            }
        }

        Self {
            n,
            pi,
            sqrt_pi,
            inv_sqrt_pi,
            eigvals,
            eigvecs: eig.vectors,
            q_rate_norm: norm,
        }
    }

    /// Builds a normalized reversible CTMC directly from a symmetric off-diagonal flux
    /// matrix `F_ij = pi_i Q_ij = F_ji` (n x n) and equilibrium distribution `pi_in`,
    /// preserving machine-precision detailed balance `B_ij = F_ij / sqrt(pi_i pi_j)`.
    pub fn from_symmetric_flux(flux: &[f64], pi_in: &[f64], n: usize) -> Self {
        assert_eq!(flux.len(), n * n);
        assert_eq!(pi_in.len(), n);

        let pi_sum: f64 = pi_in.iter().sum();
        let pi: Vec<f64> = pi_in.iter().map(|&x| (x / pi_sum).max(1e-12)).collect();
        let pi_sum2: f64 = pi.iter().sum();
        let pi: Vec<f64> = pi.iter().map(|&x| x / pi_sum2).collect();

        let sqrt_pi: Vec<f64> = pi.iter().map(|&x| x.sqrt()).collect();
        let inv_sqrt_pi: Vec<f64> = sqrt_pi.iter().map(|&x| 1.0 / x).collect();

        let mut sym_f = vec![0.0f64; n * n];
        let mut total_flux = 0.0f64;
        for i in 0..n {
            for j in (i + 1)..n {
                let fij = (0.5 * (flux[i * n + j] + flux[j * n + i])).max(0.0);
                sym_f[i * n + j] = fij;
                sym_f[j * n + i] = fij;
                total_flux += 2.0 * fij;
            }
        }

        let norm = if total_flux > 0.0 {
            1.0 / total_flux
        } else {
            1.0
        };

        let mut sym_a = vec![0.0f64; n * n];
        for i in 0..n {
            let mut row_flux = 0.0f64;
            for j in 0..n {
                if i == j {
                    continue;
                }
                let fij = sym_f[i * n + j] * norm;
                row_flux += fij;
                sym_a[i * n + j] = fij * inv_sqrt_pi[i] * inv_sqrt_pi[j];
            }
            sym_a[i * n + i] = -row_flux / pi[i];
        }

        let eig = jacobi_eigen(&sym_a, n);
        let mut eigvals = eig.values;
        for ev in &mut eigvals {
            if *ev > 0.0 {
                *ev = 0.0;
            }
        }

        Self {
            n,
            pi,
            sqrt_pi,
            inv_sqrt_pi,
            eigvals,
            eigvecs: eig.vectors,
            q_rate_norm: norm,
        }
    }

    /// Reconstructs the normalized instantaneous rate matrix `Q` (row-major n x n)
    /// from the spectral decomposition, enforcing non-negative off-diagonals and zero row sums.
    pub fn rate_matrix(&self) -> Vec<f64> {
        let n = self.n;
        let mut q = vec![0.0f64; n * n];
        for i in 0..n {
            let ispi = self.inv_sqrt_pi[i];
            let row_i = &self.eigvecs[i * n..(i + 1) * n];
            let mut row_sum = 0.0f64;
            for j in 0..n {
                if i == j {
                    continue;
                }
                let row_j = &self.eigvecs[j * n..(j + 1) * n];
                let mut s = 0.0f64;
                for k in 0..n {
                    s += row_i[k] * row_j[k] * self.eigvals[k];
                }
                let qij = (ispi * self.sqrt_pi[j] * s).max(0.0);
                q[i * n + j] = qij;
                row_sum += qij;
            }
            q[i * n + i] = -row_sum;
        }
        q
    }

    /// Computes exact transition probability matrix `P_ij(t) = exp(t Q)_ij` (row-major n x n).
    pub fn transition_probs(&self, t: f64) -> Vec<f64> {
        let n = self.n;
        let t = t.max(0.0);
        let mut exp_lam = vec![0.0f64; n];
        for k in 0..n {
            exp_lam[k] = (t * self.eigvals[k]).exp();
        }
        let mut p = vec![0.0f64; n * n];
        for i in 0..n {
            let ispi = self.inv_sqrt_pi[i];
            let row_i = &self.eigvecs[i * n..(i + 1) * n];
            for j in i..n {
                let row_j = &self.eigvecs[j * n..(j + 1) * n];
                let mut s = 0.0f64;
                for k in 0..n {
                    s += row_i[k] * row_j[k] * exp_lam[k];
                }
                let s = s.max(1e-300);
                let pij = (ispi * self.sqrt_pi[j] * s).max(1e-300);
                p[i * n + j] = pij;
                if i != j {
                    let pji = (self.inv_sqrt_pi[j] * self.sqrt_pi[i] * s).max(1e-300);
                    p[j * n + i] = pji;
                }
            }
        }
        p
    }

    /// Computes exact transition probabilities and exact analytical first and second
    /// time derivatives `(P(t), P'(t), P''(t))` (each row-major n x n).
    pub fn transition_probs_and_derivs(&self, t: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let n = self.n;
        let t = t.max(0.0);
        let mut exp_lam = vec![0.0f64; n];
        let mut lam_exp = vec![0.0f64; n];
        let mut lam2_exp = vec![0.0f64; n];
        for k in 0..n {
            let lam = self.eigvals[k];
            let e = (t * lam).exp();
            exp_lam[k] = e;
            lam_exp[k] = lam * e;
            lam2_exp[k] = lam * lam * e;
        }

        let mut p = vec![0.0f64; n * n];
        let mut dp = vec![0.0f64; n * n];
        let mut d2p = vec![0.0f64; n * n];

        for i in 0..n {
            let ispi = self.inv_sqrt_pi[i];
            let spi = self.sqrt_pi[i];
            let row_i = &self.eigvecs[i * n..(i + 1) * n];
            for j in i..n {
                let row_j = &self.eigvecs[j * n..(j + 1) * n];
                let mut s0 = 0.0f64;
                let mut s1 = 0.0f64;
                let mut s2 = 0.0f64;
                for k in 0..n {
                    let uv = row_i[k] * row_j[k];
                    s0 += uv * exp_lam[k];
                    s1 += uv * lam_exp[k];
                    s2 += uv * lam2_exp[k];
                }
                let scale_ij = ispi * self.sqrt_pi[j];
                p[i * n + j] = (scale_ij * s0.max(1e-300)).max(1e-300);
                dp[i * n + j] = scale_ij * s1;
                d2p[i * n + j] = scale_ij * s2;
                if i != j {
                    let scale_ji = self.inv_sqrt_pi[j] * spi;
                    p[j * n + i] = (scale_ji * s0.max(1e-300)).max(1e-300);
                    dp[j * n + i] = scale_ji * s1;
                    d2p[j * n + i] = scale_ji * s2;
                }
            }
        }
        (p, dp, d2p)
    }

    /// Computes exact symmetric `f64` natural-log odds matrix `S_ij(t) = ln(P_ij(t) / pi_j)`.
    pub fn log_odds_at_f64(&self, t: f64) -> Vec<f64> {
        let n = self.n;
        let t = t.max(1e-6);
        let mut exp_lam = vec![0.0f64; n];
        for k in 0..n {
            exp_lam[k] = (t * self.eigvals[k]).exp();
        }
        let mut s_mat = vec![0.0f64; n * n];
        for i in 0..n {
            let ispi = self.inv_sqrt_pi[i];
            let row_i = &self.eigvecs[i * n..(i + 1) * n];
            for j in i..n {
                let row_j = &self.eigvecs[j * n..(j + 1) * n];
                let mut sum = 0.0f64;
                for k in 0..n {
                    sum += row_i[k] * row_j[k] * exp_lam[k];
                }
                let ratio = (ispi * self.inv_sqrt_pi[j] * sum).max(1e-300);
                let val = ratio.ln();
                s_mat[i * n + j] = val;
                s_mat[j * n + i] = val;
            }
        }
        s_mat
    }

    /// Computes symmetric natural-log odds matrix `S_ij(t) = ln(P_ij(t) / pi_j)` as `f32`.
    pub fn log_odds_matrix(&self, t: f64) -> Vec<f32> {
        let n = self.n;
        let t = t.max(1e-4);
        let mut exp_lam = vec![0.0f64; n];
        for k in 0..n {
            exp_lam[k] = (t * self.eigvals[k]).exp();
        }
        let mut s_mat = vec![0.0f32; n * n];
        for i in 0..n {
            let ispi = self.inv_sqrt_pi[i];
            let row_i = &self.eigvecs[i * n..(i + 1) * n];
            for j in i..n {
                let row_j = &self.eigvecs[j * n..(j + 1) * n];
                let mut sum = 0.0f64;
                for k in 0..n {
                    sum += row_i[k] * row_j[k] * exp_lam[k];
                }
                let ratio = (ispi * self.inv_sqrt_pi[j] * sum).max(1e-18);
                let val = ratio.ln() as f32;
                s_mat[i * n + j] = val;
                s_mat[j * n + i] = val;
            }
        }
        s_mat
    }
}
