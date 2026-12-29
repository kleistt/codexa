/// Pure-Rust Cyclic Jacobi eigensolver for real symmetric matrices and
/// continuous-time reversible Markov chain (CTMC) diagonalizer.
#[derive(Clone, Debug)]
pub struct EigenResult {
    /// Eigenvalues sorted in descending order.
    pub values: Vec<f64>,
    /// Row-major matrix U of size n x n where column k is eigenvector k (U[i * n + k]).
    pub vectors: Vec<f64>,
    pub n: usize,
}

/// Computes all eigenvalues and eigenvectors of a real symmetric n x n matrix
/// using the cyclic Jacobi algorithm.
pub fn jacobi_eigen(matrix: &[f64], n: usize) -> EigenResult {
    assert_eq!(matrix.len(), n * n);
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

    let max_sweeps = 80;
    for _sweep in 0..max_sweeps {
        let mut off_norm = 0.0f64;
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                off_norm += apq * apq;
            }
        }
        if off_norm.sqrt() < 1e-13 {
            break;
        }

        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq.abs() < 1e-15 {
                    continue;
                }
                let app = a[p * n + p];
                let aqq = a[q * n + q];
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

    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| {
        a[j * n + j]
            .partial_cmp(&a[i * n + i])
            .unwrap_or(std::cmp::Ordering::Equal)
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
    /// Precomputed symmetric rate matrix A = Pi^{1/2} Q Pi^{-1/2}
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
        // Clamp tiny positive numerical noise on the stationary eigenvalue to 0.0.
        let mut eigvals = eig.values;
        for ev in &mut eigvals {
            if *ev > 0.0 && *ev < 1e-10 {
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

    /// Computes exact transition probability matrix P_ij(t) = exp(t Q)_ij (row-major n x n).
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
            for j in i..n {
                let mut s = 0.0f64;
                let row_i = &self.eigvecs[i * n..(i + 1) * n];
                let row_j = &self.eigvecs[j * n..(j + 1) * n];
                for k in 0..n {
                    s += row_i[k] * row_j[k] * exp_lam[k];
                }
                let s = s.max(1e-30);
                let pij = (ispi * self.sqrt_pi[j] * s).max(1e-30);
                p[i * n + j] = pij;
                if i != j {
                    let pji = (self.inv_sqrt_pi[j] * self.sqrt_pi[i] * s).max(1e-30);
                    p[j * n + i] = pji;
                }
            }
        }
        p
    }

    /// Computes symmetric natural-log odds matrix S_ij(t) = ln(P_ij(t) / pi_j).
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
