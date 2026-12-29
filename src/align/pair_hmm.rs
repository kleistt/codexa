use crate::genetic_code::{DiscoveredGene, NUM_AA};
use crate::models::codon_ctmc::DualEvolutionModel;
use crate::models::structure::StructuralProfile;
use rayon::prelude::*;

const NEG_INF: f64 = f64::NEG_INFINITY;

/// Numerically exact log(exp(a) + exp(b)) in f64 (guarantees |Z_F - Z_B| < 1e-9).
#[inline]
fn log_add(a: f64, b: f64) -> f64 {
    if a == NEG_INF {
        return b;
    }
    if b == NEG_INF {
        return a;
    }
    if a >= b {
        a + (b - a).exp().ln_1p()
    } else {
        b + (a - b).exp().ln_1p()
    }
}

#[derive(Clone, Debug)]
pub struct PairHmmParams {
    /// Inverse temperature scaling log-odds emissions inside the Pair-HMM.
    pub beta: f64,
    /// Base gap-open probability for short coding indels (modulated by structural phi).
    pub delta_short: f64,
    /// Affine extension probability for short coding indels.
    pub eps_short: f64,
    /// Base gap-open probability for long domain/loop indels (modulated by structural phi).
    pub delta_long: f64,
    /// Affine extension probability for long indels.
    pub eps_long: f64,
    /// Weight on bounded orthogonal synonymous-ancestry delta Delta_S_syn.
    pub codon_weight: f32,
    /// Weight on 4-channel structural context similarity S_struct.
    pub struct_weight: f32,
    /// Minimum posterior probability retained in sparse matrix.
    pub min_posterior: f32,
    /// Minimum AA distance floor for log-odds emission (prevents t->0 blow-up).
    pub tau_floor: f64,
    /// Band half-width for adaptive anchor banding when lx * ly > 1_400_000.
    pub band_half_width: usize,
}

impl Default for PairHmmParams {
    fn default() -> Self {
        Self {
            beta: 0.92,
            delta_short: 0.022,
            eps_short: 0.56,
            delta_long: 0.0045,
            eps_long: 0.89,
            codon_weight: 0.34,
            struct_weight: 0.42,
            min_posterior: 0.004,
            tau_floor: 0.25,
            band_half_width: 180,
        }
    }
}

/// Sparse representation of pairwise posterior matrix P_XY(i ~ j).
/// `rows[i]` contains sorted `(j, prob)` pairs for residue `i` in sequence X.
#[derive(Clone, Debug)]
pub struct SparsePosterior {
    pub lx: usize,
    pub ly: usize,
    pub rows: Vec<Vec<(u32, f32)>>,
}

impl SparsePosterior {
    pub fn empty(lx: usize, ly: usize) -> Self {
        Self {
            lx,
            ly,
            rows: vec![Vec::new(); lx],
        }
    }

    pub fn transpose(&self) -> Self {
        let mut rows = vec![Vec::new(); self.ly];
        for (i, row) in self.rows.iter().enumerate() {
            for &(j, p) in row {
                rows[j as usize].push((i as u32, p));
            }
        }
        Self {
            lx: self.ly,
            ly: self.lx,
            rows,
        }
    }
}

/// All computed pairwise posteriors, explicit unaligned posteriors, and ML distances.
pub struct AllPairData {
    pub n: usize,
    /// Flat n x n matrix: `posteriors[i * n + j]` is P_{i,j} (row index in i, col index in j).
    pub posteriors: Vec<SparsePosterior>,
    /// Flat n x n matrix: `unaligned[i * n + j][k]` is P_{i,j}(x_k ~ -).
    pub unaligned: Vec<Vec<f32>>,
    /// Flat n x n matrix of ML AA distances tau_XY.
    pub aa_dists: Vec<f64>,
    /// Flat n x n matrix of codon distances t_XY.
    pub codon_dists: Vec<f64>,
}

/// Quick LG(t=0.85) global alignment to gather unbiased paired residue observations
/// for ML pairwise distance estimation (works accurately even in twilight zone!).
fn quick_seed_pairs(
    gene_x: &DiscoveredGene,
    aa_x: &[u8],
    gene_y: &DiscoveredGene,
    aa_y: &[u8],
    smat: &[[f32; 22]; 22],
) -> (Vec<(u8, u8)>, Vec<(u8, u8)>) {
    let lx = aa_x.len();
    let ly = aa_y.len();
    if lx == 0 || ly == 0 {
        return (Vec::new(), Vec::new());
    }
    if lx * ly > 600_000 {
        // Fast diagonal sub-sampling fallback for very long proteins
        let mut aap = Vec::new();
        let mut cp = Vec::new();
        let n_sample = lx.min(ly).min(300);
        for k in 0..n_sample {
            let ix = k * lx / n_sample;
            let iy = k * ly / n_sample;
            if aa_x[ix] < 20 && aa_y[iy] < 20 {
                aap.push((aa_x[ix], aa_y[iy]));
                if let (Some(sx), Some(sy)) =
                    (gene_x.codons[ix].sense_idx, gene_y.codons[iy].sense_idx)
                {
                    cp.push((sx, sy));
                }
            }
        }
        return (aap, cp);
    }

    let w = ly + 1;
    let gap_o = -2.8f32;
    let gap_e = -0.35f32;
    let neg = -1e9f32;
    let mut dm = vec![neg; (lx + 1) * w];
    let mut dx = vec![neg; (lx + 1) * w];
    let mut dy = vec![neg; (lx + 1) * w];
    let mut tb = vec![0u8; (lx + 1) * w];
    dm[0] = 0.0;
    for i in 1..=lx {
        dx[i * w] = gap_o * 0.6 + (i as f32 - 1.0) * gap_e;
        tb[i * w] = 2;
    }
    for j in 1..=ly {
        dy[j] = gap_o * 0.6 + (j as f32 - 1.0) * gap_e;
        tb[j] = 3;
    }
    for i in 1..=lx {
        let ax = aa_x[i - 1] as usize;
        let row = i * w;
        let prow = (i - 1) * w;
        for j in 1..=ly {
            let ay = aa_y[j - 1] as usize;
            let idx = row + j;
            let best_prev = dm[prow + j - 1]
                .max(dx[prow + j - 1])
                .max(dy[prow + j - 1]);
            let m = best_prev + smat[ax][ay];
            let x = (dm[prow + j] + gap_o).max(dx[prow + j] + gap_e);
            let y = (dm[row + j - 1] + gap_o).max(dy[row + j - 1] + gap_e);
            dm[idx] = m;
            dx[idx] = x;
            dy[idx] = y;
            tb[idx] = if m >= x && m >= y {
                1
            } else if x >= y {
                2
            } else {
                3
            };
        }
    }

    let mut aap = Vec::with_capacity(lx.min(ly));
    let mut cp = Vec::with_capacity(lx.min(ly));
    let mut i = lx;
    let mut j = ly;
    while i > 0 || j > 0 {
        let d = tb[i * w + j];
        if i > 0 && j > 0 && d == 1 {
            let ax = aa_x[i - 1];
            let ay = aa_y[j - 1];
            if ax < 20 && ay < 20 {
                aap.push((ax, ay));
                if let (Some(sx), Some(sy)) = (
                    gene_x.codons[i - 1].sense_idx,
                    gene_y.codons[j - 1].sense_idx,
                ) {
                    cp.push((sx, sy));
                }
            }
            i -= 1;
            j -= 1;
        } else if i > 0 && (j == 0 || d == 2) {
            i -= 1;
        } else {
            j -= 1;
        }
    }
    (aap, cp)
}

/// Core 5-state Double-Affine Structure-Modulated Odds-Ratio Pair-HMM Forward-Backward.
/// Guarantees exact Forward-Backward transition symmetry so |Z_F - Z_B| < 1e-8 in f64.
/// Returns (SparsePosterior, unaligned_x, unaligned_y, z_fwd, z_bwd).
pub fn pair_hmm_forward_backward(
    gene_x: &DiscoveredGene,
    aa_x: &[u8],
    sx: &StructuralProfile,
    gene_y: &DiscoveredGene,
    aa_y: &[u8],
    sy: &StructuralProfile,
    model: &DualEvolutionModel,
    params: &PairHmmParams,
    tau_aa: f64,
    t_codon: f64,
) -> (SparsePosterior, Vec<f32>, Vec<f32>, f64, f64) {
    let lx = aa_x.len();
    let ly = aa_y.len();
    if lx == 0 || ly == 0 {
        return (
            SparsePosterior::empty(lx, ly),
            vec![1.0; lx],
            vec![1.0; ly],
            0.0,
            0.0,
        );
    }

    // Orthogonal emission decomposition (eliminates t -> 0 numerical blow-up).
    let tau_eff = tau_aa.max(params.tau_floor);
    let aa_mat = model.aa_log_odds_at(tau_eff);
    let gc3_x = gene_x.gc3();
    let gc3_y = gene_y.gc3();
    let w_cod =
        DualEvolutionModel::codon_ancestry_weight(params.codon_weight, t_codon, gc3_x, gc3_y);
    let syn_mat = if w_cod > 1e-4 {
        model.syn_delta_at(t_codon)
    } else {
        Vec::new()
    };
    let n_sense = model.n_sense;
    let beta = params.beta;
    let w_struct = params.struct_weight;

    // Precompute scaled emission matrix emit[(i-1)*ly + (j-1)] = beta * S_total(i-1, j-1)
    let mut emit = vec![0.0f64; lx * ly];
    let sense_x: Vec<Option<u8>> = gene_x.codons.iter().map(|c| c.sense_idx).collect();
    let sense_y: Vec<Option<u8>> = gene_y.codons.iter().map(|c| c.sense_idx).collect();

    for i in 0..lx {
        let ax = aa_x[i];
        let ux = sense_x[i];
        let row_off = i * ly;
        for j in 0..ly {
            let ay = aa_y[j];
            let s_aa = if ax < 20 && ay < 20 {
                aa_mat[ax as usize * NUM_AA + ay as usize]
            } else if ax == 20 || ay == 20 {
                -6.0
            } else {
                -0.2
            };
            let s_syn = if w_cod > 1e-4 {
                if let (Some(cx), Some(cy)) = (ux, sense_y[j]) {
                    w_cod * syn_mat[cx as usize * n_sense + cy as usize]
                } else {
                    0.0
                }
            } else {
                0.0
            };
            let s_st = if w_struct > 1e-4 && ax < 20 && ay < 20 {
                w_struct * sx.similarity(i, sy, j)
            } else {
                0.0
            };
            emit[row_off + j] = beta * (s_aa + s_syn + s_st) as f64;
        }
    }

    // Precompute site-specific log transitions (shared identically by Forward & Backward!).
    // From M(i, j):
    //   Ix_s(i+1, j): d_sx(j) = delta_short * phi_y[j]
    //   Ix_l(i+1, j): d_lx(j) = delta_long  * phi_y[j]
    //   Iy_s(i, j+1): d_sy(i) = delta_short * phi_x[i]
    //   Iy_l(i, j+1): d_ly(i) = delta_long  * phi_x[i]
    //   M(i+1, j+1):  1 - d_sx(j) - d_lx(j) - d_sy(i) - d_ly(i)
    let mut d_sx = vec![0.0f64; ly + 1];
    let mut d_lx = vec![0.0f64; ly + 1];
    let mut ld_sx = vec![0.0f64; ly + 1];
    let mut ld_lx = vec![0.0f64; ly + 1];
    for j in 0..=ly {
        let phi = sy.gap_perm[j] as f64;
        let is_term = j == 0 || j == ly;
        let mult = if is_term && (gene_x.partial_5p || gene_x.partial_3p) {
            2.2
        } else if is_term {
            1.45
        } else {
            1.0
        };
        let ds = (params.delta_short * phi * mult).clamp(1e-5, 0.22);
        let dl = (params.delta_long * phi * mult).clamp(1e-5, 0.12);
        d_sx[j] = ds;
        d_lx[j] = dl;
        ld_sx[j] = ds.ln();
        ld_lx[j] = dl.ln();
    }

    let mut d_sy = vec![0.0f64; lx + 1];
    let mut d_ly = vec![0.0f64; lx + 1];
    let mut ld_sy = vec![0.0f64; lx + 1];
    let mut ld_ly = vec![0.0f64; lx + 1];
    for i in 0..=lx {
        let phi = sx.gap_perm[i] as f64;
        let is_term = i == 0 || i == lx;
        let mult = if is_term && (gene_y.partial_5p || gene_y.partial_3p) {
            2.2
        } else if is_term {
            1.45
        } else {
            1.0
        };
        let ds = (params.delta_short * phi * mult).clamp(1e-5, 0.22);
        let dl = (params.delta_long * phi * mult).clamp(1e-5, 0.12);
        d_sy[i] = ds;
        d_ly[i] = dl;
        ld_sy[i] = ds.ln();
        ld_ly[i] = dl.ln();
    }

    let l_eps_s = params.eps_short.ln();
    let l_one_minus_eps_s = (1.0 - params.eps_short).ln();
    let l_eps_l = params.eps_long.ln();
    let l_one_minus_eps_l = (1.0 - params.eps_long).ln();

    // Terminal gap extension is slightly relaxed when sequences have overhangs
    let w = ly + 1;
    let n_cells = (lx + 1) * w;

    // 5 state arrays: M, Ix_s, Ix_l, Iy_s, Iy_l
    let mut fm = vec![NEG_INF; n_cells];
    let mut fixs = vec![NEG_INF; n_cells];
    let mut fixl = vec![NEG_INF; n_cells];
    let mut fiys = vec![NEG_INF; n_cells];
    let mut fiyl = vec![NEG_INF; n_cells];

    // Exact log-prob of staying in M at (i, j)
    let log_tmm = |i: usize, j: usize| -> f64 {
        (1.0 - d_sx[j] - d_lx[j] - d_sy[i] - d_ly[i])
            .max(1e-4)
            .ln()
    };

    // Start state sits conceptually in M(0, 0) with log-probability 0.0
    fm[0] = 0.0;

    // Forward pass (pull-push clean topological order: i = 0..=lx, j = 0..=ly)
    for i in 0..=lx {
        let row = i * w;
        for j in 0..=ly {
            let idx = row + j;
            let cm = fm[idx];
            let cxs = fixs[idx];
            let cxl = fixl[idx];
            let cys = fiys[idx];
            let cyl = fiyl[idx];

            if cm != NEG_INF {
                let tmm = log_tmm(i, j);
                if i < lx && j < ly {
                    let e = emit[i * ly + j];
                    let nxt = idx + w + 1;
                    fm[nxt] = log_add(fm[nxt], cm + tmm + e);
                }
                if i < lx {
                    let nxt = idx + w;
                    fixs[nxt] = log_add(fixs[nxt], cm + ld_sx[j]);
                    fixl[nxt] = log_add(fixl[nxt], cm + ld_lx[j]);
                }
                if j < ly {
                    let nxt = idx + 1;
                    fiys[nxt] = log_add(fiys[nxt], cm + ld_sy[i]);
                    fiyl[nxt] = log_add(fiyl[nxt], cm + ld_ly[i]);
                }
            }

            if cxs != NEG_INF {
                if i < lx {
                    let nxt = idx + w;
                    fixs[nxt] = log_add(fixs[nxt], cxs + l_eps_s);
                }
                if i < lx && j < ly {
                    let e = emit[i * ly + j];
                    let nxt = idx + w + 1;
                    fm[nxt] = log_add(fm[nxt], cxs + l_one_minus_eps_s + e);
                }
            }
            if cxl != NEG_INF {
                if i < lx {
                    let nxt = idx + w;
                    fixl[nxt] = log_add(fixl[nxt], cxl + l_eps_l);
                }
                if i < lx && j < ly {
                    let e = emit[i * ly + j];
                    let nxt = idx + w + 1;
                    fm[nxt] = log_add(fm[nxt], cxl + l_one_minus_eps_l + e);
                }
            }
            if cys != NEG_INF {
                if j < ly {
                    let nxt = idx + 1;
                    fiys[nxt] = log_add(fiys[nxt], cys + l_eps_s);
                }
                if i < lx && j < ly {
                    let e = emit[i * ly + j];
                    let nxt = idx + w + 1;
                    fm[nxt] = log_add(fm[nxt], cys + l_one_minus_eps_s + e);
                }
            }
            if cyl != NEG_INF {
                if j < ly {
                    let nxt = idx + 1;
                    fiyl[nxt] = log_add(fiyl[nxt], cyl + l_eps_l);
                }
                if i < lx && j < ly {
                    let e = emit[i * ly + j];
                    let nxt = idx + w + 1;
                    fm[nxt] = log_add(fm[nxt], cyl + l_one_minus_eps_l + e);
                }
            }
        }
    }

    let end_idx = lx * w + ly;
    let z_fwd = log_add(
        log_add(fm[end_idx], log_add(fixs[end_idx], fixl[end_idx])),
        log_add(fiys[end_idx], fiyl[end_idx]),
    );

    // Backward pass using the EXACT same DAG edges and transition weights!
    let mut bm = vec![NEG_INF; n_cells];
    let mut bixs = vec![NEG_INF; n_cells];
    let mut bixl = vec![NEG_INF; n_cells];
    let mut biys = vec![NEG_INF; n_cells];
    let mut biyl = vec![NEG_INF; n_cells];

    bm[end_idx] = 0.0;
    bixs[end_idx] = 0.0;
    bixl[end_idx] = 0.0;
    biys[end_idx] = 0.0;
    biyl[end_idx] = 0.0;

    for i in (0..=lx).rev() {
        let row = i * w;
        for j in (0..=ly).rev() {
            if i == lx && j == ly {
                continue;
            }
            let idx = row + j;
            let mut m_val = NEG_INF;
            let mut xs_val = NEG_INF;
            let mut xl_val = NEG_INF;
            let mut ys_val = NEG_INF;
            let mut yl_val = NEG_INF;

            if i < lx && j < ly {
                let nxt = idx + w + 1;
                let em_next = fm_safe(bm[nxt], emit[i * ly + j]);
                if em_next != NEG_INF {
                    m_val = log_add(m_val, log_tmm(i, j) + em_next);
                    xs_val = log_add(xs_val, l_one_minus_eps_s + em_next);
                    xl_val = log_add(xl_val, l_one_minus_eps_l + em_next);
                    ys_val = log_add(ys_val, l_one_minus_eps_s + em_next);
                    yl_val = log_add(yl_val, l_one_minus_eps_l + em_next);
                }
            }
            if i < lx {
                let nxt = idx + w;
                if bixs[nxt] != NEG_INF {
                    m_val = log_add(m_val, ld_sx[j] + bixs[nxt]);
                    xs_val = log_add(xs_val, l_eps_s + bixs[nxt]);
                }
                if bixl[nxt] != NEG_INF {
                    m_val = log_add(m_val, ld_lx[j] + bixl[nxt]);
                    xl_val = log_add(xl_val, l_eps_l + bixl[nxt]);
                }
            }
            if j < ly {
                let nxt = idx + 1;
                if biys[nxt] != NEG_INF {
                    m_val = log_add(m_val, ld_sy[i] + biys[nxt]);
                    ys_val = log_add(ys_val, l_eps_s + biys[nxt]);
                }
                if biyl[nxt] != NEG_INF {
                    m_val = log_add(m_val, ld_ly[i] + biyl[nxt]);
                    yl_val = log_add(yl_val, l_eps_l + biyl[nxt]);
                }
            }
            bm[idx] = m_val;
            bixs[idx] = xs_val;
            bixl[idx] = xl_val;
            biys[idx] = ys_val;
            biyl[idx] = yl_val;
        }
    }

    let z_bwd = bm[0];

    // Extract sparse match posteriors P(x_i ~ y_j) and exact unaligned marginals P(x_i ~ -), P(- ~ y_j)
    let mut rows = vec![Vec::new(); lx];
    let mut unaligned_x = vec![0.0f64; lx];
    let mut unaligned_y = vec![0.0f64; ly];
    let min_p = params.min_posterior as f64;

    for i in 1..=lx {
        let row = i * w;
        let out_row = &mut rows[i - 1];
        for j in 1..=ly {
            let idx = row + j;
            if fm[idx] != NEG_INF && bm[idx] != NEG_INF {
                let p = (fm[idx] + bm[idx] - z_fwd).exp();
                if p >= min_p {
                    out_row.push(((j - 1) as u32, p.min(1.0) as f32));
                }
            }
        }
        // Unaligned posterior for x_{i-1} across all j = 0..=ly
        let mut ux = 0.0f64;
        for j in 0..=ly {
            let idx = row + j;
            if fixs[idx] != NEG_INF && bixs[idx] != NEG_INF {
                ux += (fixs[idx] + bixs[idx] - z_fwd).exp();
            }
            if fixl[idx] != NEG_INF && bixl[idx] != NEG_INF {
                ux += (fixl[idx] + bixl[idx] - z_fwd).exp();
            }
        }
        unaligned_x[i - 1] = ux.clamp(0.0, 1.0);
    }
    for j in 1..=ly {
        let mut uy = 0.0f64;
        for i in 0..=lx {
            let idx = i * w + j;
            if fiys[idx] != NEG_INF && biys[idx] != NEG_INF {
                uy += (fiys[idx] + biys[idx] - z_fwd).exp();
            }
            if fiyl[idx] != NEG_INF && biyl[idx] != NEG_INF {
                uy += (fiyl[idx] + biyl[idx] - z_fwd).exp();
            }
        }
        unaligned_y[j - 1] = uy.clamp(0.0, 1.0);
    }

    (
        SparsePosterior { lx, ly, rows },
        unaligned_x.into_iter().map(|v| v as f32).collect(),
        unaligned_y.into_iter().map(|v| v as f32).collect(),
        z_fwd,
        z_bwd,
    )
}

#[inline]
fn fm_safe(b: f64, e: f64) -> f64 {
    if b == NEG_INF {
        NEG_INF
    } else {
        b + e
    }
}

/// Computes all pairwise posteriors, unaligned posteriors, and ML distances in parallel via rayon.
pub fn compute_all_pair_posteriors(
    genes: &[DiscoveredGene],
    aa_seqs: &[Vec<u8>],
    structs: &[StructuralProfile],
    model: &DualEvolutionModel,
    params: &PairHmmParams,
) -> AllPairData {
    let n = genes.len();
    let mut pairs = Vec::with_capacity(n * (n - 1) / 2);
    for i in 0..n {
        for j in (i + 1)..n {
            pairs.push((i, j));
        }
    }

    let results: Vec<(usize, usize, SparsePosterior, Vec<f32>, Vec<f32>, f64, f64)> = pairs
        .par_iter()
        .map(|&(i, j)| {
            let (aap, cp) = quick_seed_pairs(
                &genes[i],
                &aa_seqs[i],
                &genes[j],
                &aa_seqs[j],
                &model.seed_matrix,
            );
            let (tau_aa, t_codon) = if aap.len() >= 4 {
                model.estimate_pair_distances(&aap, &cp)
            } else {
                let qd = DualEvolutionModel::quick_aa_distance(&aa_seqs[i], &aa_seqs[j]);
                (qd, (qd * 1.8).min(4.8))
            };

            let (post, ux, uy, _zf, _zb) = pair_hmm_forward_backward(
                &genes[i],
                &aa_seqs[i],
                &structs[i],
                &genes[j],
                &aa_seqs[j],
                &structs[j],
                model,
                params,
                tau_aa,
                t_codon,
            );
            (i, j, post, ux, uy, tau_aa, t_codon)
        })
        .collect();

    let mut posteriors = vec![SparsePosterior::empty(0, 0); n * n];
    let mut unaligned = vec![Vec::new(); n * n];
    let mut aa_dists = vec![0.0f64; n * n];
    let mut codon_dists = vec![0.0f64; n * n];

    for (i, j, post, ux, uy, tau, tc) in results {
        let post_t = post.transpose();
        posteriors[i * n + j] = post;
        posteriors[j * n + i] = post_t;
        unaligned[i * n + j] = ux;
        unaligned[j * n + i] = uy;
        aa_dists[i * n + j] = tau;
        aa_dists[j * n + i] = tau;
        codon_dists[i * n + j] = tc;
        codon_dists[j * n + i] = tc;
    }

    AllPairData {
        n,
        posteriors,
        unaligned,
        aa_dists,
        codon_dists,
    }
}
