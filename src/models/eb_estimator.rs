use serde::{Deserialize, Serialize};

use crate::genetic_code::{CodonSpan, GeneticCode, NUM_AA};
use crate::models::linalg::jacobi_eigen;
use crate::models::vtml_lg::{lg_exchangeability, LG_PI};

/// Genetic-code-specific weakly informative log-normal hyperprior for `(kappa, omega)`
/// and empirical multi-nucleotide mutation rates `(eps2, eps3)`.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct TableHyperprior {
    pub table_id: u32,
    pub kappa0: f64,
    pub sigma_log_kappa: f64,
    pub omega0: f64,
    pub sigma_log_omega: f64,
    pub eps2: f64,
    pub eps3: f64,
}

/// Returns the biologically calibrated Empirical-Bayes hyperprior for all 8 supported
/// NCBI genetic codes (`1, 2, 4, 5, 6, 9, 11, 12`).
pub fn table_hyperprior(table_id: u32) -> TableHyperprior {
    match table_id {
        1 => TableHyperprior {
            table_id: 1,
            kappa0: 2.5,
            sigma_log_kappa: 0.75,
            omega0: 0.20,
            sigma_log_omega: 1.10,
            eps2: 0.025,
            eps3: 0.0025,
        },
        2 => TableHyperprior {
            table_id: 2,
            kappa0: 12.0,
            sigma_log_kappa: 0.75,
            omega0: 0.10,
            sigma_log_omega: 0.90,
            eps2: 0.015,
            eps3: 0.0015,
        },
        4 => TableHyperprior {
            table_id: 4,
            kappa0: 4.0,
            sigma_log_kappa: 0.85,
            omega0: 0.15,
            sigma_log_omega: 1.00,
            eps2: 0.020,
            eps3: 0.0020,
        },
        5 => TableHyperprior {
            table_id: 5,
            kappa0: 6.0,
            sigma_log_kappa: 0.85,
            omega0: 0.12,
            sigma_log_omega: 1.00,
            eps2: 0.020,
            eps3: 0.0020,
        },
        6 => TableHyperprior {
            table_id: 6,
            kappa0: 2.5,
            sigma_log_kappa: 0.75,
            omega0: 0.20,
            sigma_log_omega: 1.10,
            eps2: 0.025,
            eps3: 0.0025,
        },
        9 => TableHyperprior {
            table_id: 9,
            kappa0: 6.0,
            sigma_log_kappa: 0.85,
            omega0: 0.12,
            sigma_log_omega: 1.00,
            eps2: 0.020,
            eps3: 0.0020,
        },
        11 => TableHyperprior {
            table_id: 11,
            kappa0: 2.8,
            sigma_log_kappa: 0.75,
            omega0: 0.15,
            sigma_log_omega: 1.10,
            eps2: 0.025,
            eps3: 0.0025,
        },
        12 => TableHyperprior {
            table_id: 12,
            kappa0: 2.5,
            sigma_log_kappa: 0.75,
            omega0: 0.20,
            sigma_log_omega: 1.10,
            eps2: 0.025,
            eps3: 0.0025,
        },
        other => TableHyperprior {
            table_id: other,
            kappa0: 2.5,
            sigma_log_kappa: 0.75,
            omega0: 0.20,
            sigma_log_omega: 1.10,
            eps2: 0.025,
            eps3: 0.0025,
        },
    }
}

#[inline]
fn normalized_lg_pi() -> [f64; NUM_AA] {
    let s: f64 = LG_PI.iter().sum();
    let mut out = [0.0f64; NUM_AA];
    for a in 0..NUM_AA {
        out[a] = LG_PI[a] / s;
    }
    out
}

#[inline]
fn sanitize_pos_freqs(pi_pos: &[[f64; 4]; 3]) -> [[f64; 4]; 3] {
    let mut target = [[0.25f64; 4]; 3];
    for p in 0..3 {
        let mut s = 0.0f64;
        for b in 0..4 {
            let v = if pi_pos[p][b].is_finite() {
                pi_pos[p][b].max(1e-4)
            } else {
                0.25
            };
            target[p][b] = v;
            s += v;
        }
        let inv_s = 1.0 / s.max(1e-300);
        for b in 0..4 {
            target[p][b] *= inv_s;
        }
    }
    target
}

/// Exact Gauss-Seidel iterative proportional fitting (CF3x4) returning both the latent
/// mutational base frequencies `g[3][4]` and the stop-truncated sense-codon equilibrium
/// `pi_cf[0..n_sense]` whose exact positional nucleotide marginals equal `pi_pos`.
pub fn solve_cf3x4_with_latent(
    pi_pos: &[[f64; 4]; 3],
    gcode: &GeneticCode,
) -> ([[f64; 4]; 3], Vec<f64>) {
    let n_s = gcode.n_sense;
    let target = sanitize_pos_freqs(pi_pos);
    let mut g = target;

    let mut bases = Vec::with_capacity(n_s);
    for &c64 in &gcode.sense_to_codon64 {
        bases.push([
            ((c64 >> 4) & 3) as usize,
            ((c64 >> 2) & 3) as usize,
            (c64 & 3) as usize,
        ]);
    }

    let mut pi_cf = vec![0.0f64; n_s];
    const MAX_ITER: usize = 60;
    const TOL: f64 = 1e-14;

    for _ in 0..MAX_ITER {
        let mut max_err = 0.0f64;
        for p in 0..3 {
            let mut z = 0.0f64;
            for u in 0..n_s {
                let b = bases[u];
                let val = g[0][b[0]] * g[1][b[1]] * g[2][b[2]];
                pi_cf[u] = val;
                z += val;
            }
            let inv_z = 1.0 / z.max(1e-300);
            let mut marg = [0.0f64; 4];
            for u in 0..n_s {
                let v = pi_cf[u] * inv_z;
                pi_cf[u] = v;
                marg[bases[u][p]] += v;
            }
            for b in 0..4 {
                let err = (marg[b] - target[p][b]).abs();
                if err > max_err {
                    max_err = err;
                }
                if marg[b] > 1e-15 {
                    g[p][b] *= target[p][b] / marg[b];
                }
            }
            let gs: f64 = g[p].iter().sum();
            let inv_gs = 1.0 / gs.max(1e-300);
            for b in 0..4 {
                g[p][b] *= inv_gs;
            }
        }
        if max_err < TOL {
            break;
        }
    }

    let mut z = 0.0f64;
    for u in 0..n_s {
        let b = bases[u];
        let val = g[0][b[0]] * g[1][b[1]] * g[2][b[2]];
        pi_cf[u] = val;
        z += val;
    }
    let inv_z = 1.0 / z.max(1e-300);
    for v in &mut pi_cf {
        *v *= inv_z;
    }

    (g, pi_cf)
}

/// Exact CF3x4 iterative proportional fitting returning stop-truncated sense-codon
/// frequencies whose positional nucleotide marginals match `pi_pos` to `< 1e-13`.
pub fn solve_cf3x4(pi_pos: &[[f64; 4]; 3], gcode: &GeneticCode) -> Vec<f64> {
    solve_cf3x4_with_latent(pi_pos, gcode).1
}

/// Combines target amino-acid equilibrium `aa_pi` with CF3x4 within-box conditional
/// codon frequencies `phi(u | aa(u)) = pi_cf[u] / sum_{w in C(aa(u))} pi_cf[w]` to produce
/// `(pi_codon, phi)` with exact AA marginals `sum_{u in C(a)} pi_codon[u] == aa_pi[a]`.
pub fn factorize_codon_pi(
    aa_pi: &[f64; NUM_AA],
    pi_cf: &[f64],
    gcode: &GeneticCode,
) -> (Vec<f64>, Vec<f64>) {
    let n_s = gcode.n_sense;
    let mut aa_norm = [0.0f64; NUM_AA];
    let aa_sum: f64 = aa_pi.iter().map(|&x| x.max(1e-12)).sum();
    for a in 0..NUM_AA {
        aa_norm[a] = aa_pi[a].max(1e-12) / aa_sum;
    }

    let mut pi_codon = vec![0.0f64; n_s];
    let mut phi = vec![0.0f64; n_s];
    for a in 0..NUM_AA {
        let senses = &gcode.aa_to_senses[a];
        let box_sum: f64 = senses.iter().map(|&u| pi_cf[u as usize].max(1e-300)).sum();
        let inv_box = 1.0 / box_sum.max(1e-300);
        for &u in senses {
            let ui = u as usize;
            let p_u_given_a = pi_cf[ui].max(1e-300) * inv_box;
            phi[ui] = p_u_given_a;
            pi_codon[ui] = aa_norm[a] * p_u_given_a;
        }
    }
    let tot: f64 = pi_codon.iter().sum();
    let inv_tot = 1.0 / tot.max(1e-300);
    for v in &mut pi_codon {
        *v *= inv_tot;
    }
    (pi_codon, phi)
}

/// Extracts exact amino-acid marginals and positional nucleotide marginals from a
/// sense-codon frequency vector `pi_codon`.
pub fn codon_pi_marginals(
    pi_codon: &[f64],
    gcode: &GeneticCode,
) -> ([f64; NUM_AA], [[f64; 4]; 3]) {
    let n_s = gcode.n_sense;
    let mut aa_pi = [0.0f64; NUM_AA];
    let mut nt_pos = [[0.0f64; 4]; 3];
    let tot: f64 = pi_codon.iter().take(n_s).map(|&x| x.max(0.0)).sum();
    if tot <= 0.0 {
        return (normalized_lg_pi(), [[0.25; 4]; 3]);
    }
    let inv_tot = 1.0 / tot;
    for u in 0..n_s {
        let p = pi_codon[u].max(0.0) * inv_tot;
        let aa = gcode.sense_to_aa[u] as usize;
        if aa < NUM_AA {
            aa_pi[aa] += p;
        }
        let c64 = gcode.sense_to_codon64[u];
        nt_pos[0][((c64 >> 4) & 3) as usize] += p;
        nt_pos[1][((c64 >> 2) & 3) as usize] += p;
        nt_pos[2][(c64 & 3) as usize] += p;
    }
    let aa_s: f64 = aa_pi.iter().map(|&x| x.max(1e-12)).sum();
    for a in 0..NUM_AA {
        aa_pi[a] = aa_pi[a].max(1e-12) / aa_s;
    }
    let nt_pos = sanitize_pos_freqs(&nt_pos);
    (aa_pi, nt_pos)
}

/// Computes Dirichlet-shrunk empirical codon, amino-acid, and positional nucleotide
/// frequencies `(pi_codon, pi_aa, pi_nt_pos)` for a single sequence or pooled codon list.
///
/// - When `prior_pi` has length `gcode.n_sense`, shrinks positional nucleotide counts and
///   amino-acid counts toward `prior_pi`'s marginals with concentration `pseudo_n` (e.g.,
///   `pseudo_n = 40.0` for per-sequence Sinkhorn marginals `pi^(X)`). If `codons` has zero
///   unambiguous sense codons, returns the normalized `prior_pi` directly.
/// - When `prior_pi` is empty, shrinks positional nucleotides toward uniform `[0.25; 4]`
///   and amino acids toward `LG_PI`, using `pseudo_n` (defaulting to `20.0`/`100.0` if `<= 0.0`).
pub fn compute_empirical_pi_codon(
    gcode: &GeneticCode,
    codons: &[CodonSpan],
    prior_pi: &[f64],
    pseudo_n: f64,
) -> (Vec<f64>, [f64; NUM_AA], [[f64; 4]; 3]) {
    let n_s = gcode.n_sense;
    let has_prior = prior_pi.len() == n_s && prior_pi.iter().copied().sum::<f64>() > 0.0;

    let (prior_norm, prior_aa, prior_nt) = if has_prior {
        let s: f64 = prior_pi.iter().map(|&x| x.max(1e-12)).sum();
        let norm: Vec<f64> = prior_pi.iter().map(|&x| x.max(1e-12) / s).collect();
        let (aa, nt) = codon_pi_marginals(&norm, gcode);
        (norm, aa, nt)
    } else {
        let lg_pi = normalized_lg_pi();
        let unif = [[0.25f64; 4]; 3];
        let pi_cf = solve_cf3x4(&unif, gcode);
        let (norm, _) = factorize_codon_pi(&lg_pi, &pi_cf, gcode);
        (norm, lg_pi, unif)
    };

    let mut nt_cnt = [[0.0f64; 4]; 3];
    let mut aa_cnt = [0.0f64; NUM_AA];
    let mut c_tot = 0.0f64;

    for c in codons {
        if c.is_partial() {
            continue;
        }
        if let Some(s) = c.sense_idx {
            let si = s as usize;
            if si < n_s {
                let aa = gcode.sense_to_aa[si] as usize;
                let c64 = gcode.sense_to_codon64[si];
                aa_cnt[aa] += 1.0;
                nt_cnt[0][((c64 >> 4) & 3) as usize] += 1.0;
                nt_cnt[1][((c64 >> 2) & 3) as usize] += 1.0;
                nt_cnt[2][(c64 & 3) as usize] += 1.0;
                c_tot += 1.0;
            }
        }
    }

    if c_tot == 0.0 {
        return (prior_norm, prior_aa, prior_nt);
    }

    let alpha_nt = if pseudo_n > 0.0 {
        pseudo_n
    } else {
        20.0
    };
    let alpha_aa = if has_prior {
        pseudo_n.max(1e-6)
    } else if pseudo_n > 0.0 {
        pseudo_n
    } else {
        100.0
    };

    let mut pi_nt_pos = [[0.25f64; 4]; 3];
    for p in 0..3 {
        let mut s = 0.0f64;
        for b in 0..4 {
            let v = ((nt_cnt[p][b] + alpha_nt * prior_nt[p][b]) / (c_tot + alpha_nt)).max(1e-3);
            pi_nt_pos[p][b] = v;
            s += v;
        }
        let inv_s = 1.0 / s.max(1e-300);
        for b in 0..4 {
            pi_nt_pos[p][b] *= inv_s;
        }
    }

    let mut pi_aa = [0.0f64; NUM_AA];
    let mut aa_sum = 0.0f64;
    for a in 0..NUM_AA {
        let v = ((aa_cnt[a] + alpha_aa * prior_aa[a]) / (c_tot + alpha_aa)).max(1e-6);
        pi_aa[a] = v;
        aa_sum += v;
    }
    let inv_aa = 1.0 / aa_sum.max(1e-300);
    for a in 0..NUM_AA {
        pi_aa[a] *= inv_aa;
    }

    let pi_cf = solve_cf3x4(&pi_nt_pos, gcode);
    let (pi_codon, _) = factorize_codon_pi(&pi_aa, &pi_cf, gcode);
    (pi_codon, pi_aa, pi_nt_pos)
}

/// Computes the exact family-level `spec_01` §1.1 stationary factorization across all
/// family sequences (`alpha_nt = 20.0` toward uniform `0.25`, `alpha_aa = 100.0` toward
/// `LG_PI`, exact CF3x4 latent `g` and `pi_cf`).
pub fn compute_family_stationary(
    gcode: &GeneticCode,
    codon_seqs: &[&[CodonSpan]],
) -> (Vec<f64>, [f64; NUM_AA], [[f64; 4]; 3], [[f64; 4]; 3], Vec<f64>) {
    let n_s = gcode.n_sense;
    let lg_pi = normalized_lg_pi();
    let mut nt_cnt = [[0.0f64; 4]; 3];
    let mut aa_cnt = [0.0f64; NUM_AA];
    let mut c_tot = 0.0f64;

    for seq in codon_seqs {
        for c in *seq {
            if c.is_partial() {
                continue;
            }
            if let Some(s) = c.sense_idx {
                let si = s as usize;
                if si < n_s {
                    let aa = gcode.sense_to_aa[si] as usize;
                    let c64 = gcode.sense_to_codon64[si];
                    aa_cnt[aa] += 1.0;
                    nt_cnt[0][((c64 >> 4) & 3) as usize] += 1.0;
                    nt_cnt[1][((c64 >> 2) & 3) as usize] += 1.0;
                    nt_cnt[2][(c64 & 3) as usize] += 1.0;
                    c_tot += 1.0;
                }
            }
        }
    }

    let mut f_obs = [[0.25f64; 4]; 3];
    for p in 0..3 {
        let mut s = 0.0f64;
        for b in 0..4 {
            let v = ((nt_cnt[p][b] + 5.0) / (c_tot + 20.0)).max(1e-3);
            f_obs[p][b] = v;
            s += v;
        }
        let inv_s = 1.0 / s.max(1e-300);
        for b in 0..4 {
            f_obs[p][b] *= inv_s;
        }
    }

    let mut pi_aa = [0.0f64; NUM_AA];
    let mut aa_sum = 0.0f64;
    for a in 0..NUM_AA {
        let v = ((aa_cnt[a] + 100.0 * lg_pi[a]) / (c_tot + 100.0)).max(1e-6);
        pi_aa[a] = v;
        aa_sum += v;
    }
    let inv_aa = 1.0 / aa_sum.max(1e-300);
    for a in 0..NUM_AA {
        pi_aa[a] *= inv_aa;
    }

    let (g_cf3x4, pi_cf) = solve_cf3x4_with_latent(&f_obs, gcode);
    let (pi_codon, _) = factorize_codon_pi(&pi_aa, &pi_cf, gcode);
    (pi_codon, pi_aa, f_obs, g_cf3x4, pi_cf)
}

#[inline]
fn is_transition_idx(b1: usize, b2: usize) -> bool {
    (b1 ^ b2) == 2
}

/// Closed-form HKY85 4-fold + AA Poisson moment initializer for `(kappa, omega)`.
fn moment_init_kappa_omega(
    gcode: &GeneticCode,
    branch_counts: &[Vec<(u8, u8, u32)>],
    f_obs: &[[f64; 4]; 3],
    prior: &TableHyperprior,
) -> (f64, f64) {
    // Identify 4-fold degenerate 2-base prefixes (i0 * 4 + i1).
    let mut is_4f = [false; 16];
    for i0 in 0..4u8 {
        for i1 in 0..4u8 {
            let first = gcode.codon64_to_aa[((i0 << 4) | (i1 << 2)) as usize];
            if first < 20 {
                let mut all_same = true;
                for i2 in 1..4u8 {
                    if gcode.codon64_to_aa[((i0 << 4) | (i1 << 2) | i2) as usize] != first {
                        all_same = false;
                        break;
                    }
                }
                is_4f[(i0 as usize) * 4 + (i1 as usize)] = all_same;
            }
        }
    }

    let pi3 = f_obs[2];
    let (pi_a, pi_c, pi_g, pi_t) = (pi3[0], pi3[1], pi3[2], pi3[3]);
    let pi_r = pi_a + pi_g;
    let pi_y = pi_c + pi_t;

    let mut k_num = 0.0f64;
    let mut k_den = 0.0f64;
    let mut w_num = 0.0f64;
    let mut w_den = 0.0f64;

    for counts in branch_counts {
        let mut n_tot = 0.0f64;
        let mut n_aa_diff = 0.0f64;
        let mut n_4f = 0.0f64;
        let mut n_ti_r = 0.0f64;
        let mut n_ti_y = 0.0f64;
        let mut n_tv = 0.0f64;

        for &(u, v, cnt_u32) in counts {
            let cnt = cnt_u32 as f64;
            let ui = u as usize;
            let vi = v as usize;
            n_tot += cnt;
            if gcode.sense_to_aa[ui] != gcode.sense_to_aa[vi] {
                n_aa_diff += cnt;
            }
            let c64_u = gcode.sense_to_codon64[ui];
            let c64_v = gcode.sense_to_codon64[vi];
            let pref_u = (c64_u >> 2) as usize;
            let pref_v = (c64_v >> 2) as usize;
            if pref_u == pref_v && is_4f[pref_u] {
                n_4f += cnt;
                let b_u = (c64_u & 3) as usize;
                let b_v = (c64_v & 3) as usize;
                if b_u != b_v {
                    if is_transition_idx(b_u, b_v) {
                        if b_u == 0 || b_u == 2 {
                            n_ti_r += cnt;
                        } else {
                            n_ti_y += cnt;
                        }
                    } else {
                        n_tv += cnt;
                    }
                }
            }
        }

        if n_4f >= 15.0 && n_tot >= 30.0 {
            let p_tv = n_tv / n_4f;
            let p_ti_r = n_ti_r / n_4f;
            let p_ti_y = n_ti_y / n_4f;
            let denom_tv = (2.0 * pi_r * pi_y).max(1e-6);
            let x_tv = 1.0 - p_tv / denom_tv;
            if x_tv > 0.15 && p_tv > 0.0 {
                let bt = -x_tv.ln();
                let mut k_sum = 0.0f64;
                let mut k_cnt = 0usize;
                if pi_a * pi_g > 1e-4 {
                    let y_r = pi_r * (1.0 - p_ti_r / (2.0 * pi_a * pi_g)) + pi_y * x_tv;
                    if y_r > 0.05 {
                        let k_r = (-y_r.ln() / bt - pi_y) / pi_r.max(1e-6);
                        if k_r > 0.2 && k_r < 50.0 {
                            k_sum += k_r;
                            k_cnt += 1;
                        }
                    }
                }
                if pi_c * pi_t > 1e-4 {
                    let y_y = pi_y * (1.0 - p_ti_y / (2.0 * pi_c * pi_t)) + pi_r * x_tv;
                    if y_y > 0.05 {
                        let k_y = (-y_y.ln() / bt - pi_r) / pi_y.max(1e-6);
                        if k_y > 0.2 && k_y < 50.0 {
                            k_sum += k_y;
                            k_cnt += 1;
                        }
                    }
                }
                if k_cnt > 0 {
                    let k_pair = k_sum / k_cnt as f64;
                    k_num += n_4f * k_pair.ln();
                    k_den += n_4f;
                    let ds = (2.0 * (pi_a * pi_g + pi_c * pi_t) * k_pair + 2.0 * pi_r * pi_y) * bt;
                    let p_aa = (n_aa_diff / n_tot).min(0.80);
                    let dn_approx = -(1.0 - p_aa / 0.85).max(0.05).ln();
                    if ds > 0.02 {
                        let w_pair = ((dn_approx / 2.6) / ds).clamp(0.02, 4.0);
                        w_num += n_4f * w_pair.ln();
                        w_den += n_4f;
                    }
                }
            }
        }
    }

    let k_init = ((k_num + 40.0 * prior.kappa0.ln()) / (k_den + 40.0))
        .exp()
        .clamp(0.5, 45.0);
    let w_init = ((w_num + 40.0 * prior.omega0.ln()) / (w_den + 40.0))
        .exp()
        .clamp(0.005, 5.0);
    (k_init, w_init)
}

/// Deterministic composite Empirical-Bayes MAP optimizer for `(kappa, omega)` from
/// flat MST sense-codon pairs `(u, v)`.
///
/// Respects the genetic-code hyperprior (`prior`) and bounds `kappa in [0.5, 45.0]`,
/// `omega in [0.005, 5.0]` with zero RNG and zero `HashMap` iteration leaks.
pub fn estimate_family_kappa_omega(
    gcode: &GeneticCode,
    mst_codon_pairs: &[(u8, u8)],
    pi_codon: &[f64],
    prior: &TableHyperprior,
) -> (f64, f64) {
    let n_s = gcode.n_sense;
    if mst_codon_pairs.len() < 10 || pi_codon.len() != n_s {
        return (
            prior.kappa0.clamp(0.5, 45.0),
            prior.omega0.clamp(0.005, 5.0),
        );
    }

    // Deterministically fold pairs into symmetric sparse count table (u <= v).
    let mut dense = vec![0u32; n_s * n_s];
    let mut valid = 0usize;
    for &(u_raw, v_raw) in mst_codon_pairs {
        let u = u_raw as usize;
        let v = v_raw as usize;
        if u < n_s && v < n_s {
            let (a, b) = if u <= v { (u, v) } else { (v, u) };
            dense[a * n_s + b] = dense[a * n_s + b].saturating_add(1);
            valid += 1;
        }
    }
    if valid < 10 {
        return (
            prior.kappa0.clamp(0.5, 45.0),
            prior.omega0.clamp(0.005, 5.0),
        );
    }

    let mut counts = Vec::new();
    for u in 0..n_s {
        for v in u..n_s {
            let c = dense[u * n_s + v];
            if c > 0 {
                counts.push((u as u8, v as u8, c));
            }
        }
    }

    let (aa_pi, f_obs) = codon_pi_marginals(pi_codon, gcode);
    let (g_cf3x4, pi_cf) = solve_cf3x4_with_latent(&f_obs, gcode);
    estimate_family_kappa_omega_grouped(
        gcode,
        &[counts],
        &f_obs,
        &g_cf3x4,
        &pi_cf,
        pi_codon,
        &aa_pi,
        prior,
    )
}

/// Deterministic composite Empirical-Bayes MAP optimizer accepting per-MST-branch
/// sparse codon-pair count tables and precomputed CF3x4 stationary parameters.
#[allow(clippy::too_many_arguments)]
pub fn estimate_family_kappa_omega_grouped(
    gcode: &GeneticCode,
    branch_counts: &[Vec<(u8, u8, u32)>],
    f_obs: &[[f64; 4]; 3],
    g_cf3x4: &[[f64; 4]; 3],
    pi_cf: &[f64],
    pi_codon: &[f64],
    aa_pi: &[f64; NUM_AA],
    prior: &TableHyperprior,
) -> (f64, f64) {
    let n_s = gcode.n_sense;
    let total_pairs: usize = branch_counts
        .iter()
        .map(|b| b.iter().map(|&(_, _, c)| c as usize).sum::<usize>())
        .sum();
    if total_pairs < 10 {
        return (
            prior.kappa0.clamp(0.5, 45.0),
            prior.omega0.clamp(0.005, 5.0),
        );
    }

    let (k_init, w_init) = moment_init_kappa_omega(gcode, branch_counts, f_obs, prior);

    // Normalize pi_codon and aa_pi defensively.
    let pi_sum: f64 = pi_codon.iter().map(|&x| x.max(1e-12)).sum();
    let pi: Vec<f64> = pi_codon.iter().map(|&x| x.max(1e-12) / pi_sum).collect();
    let sqrt_pi: Vec<f64> = pi.iter().map(|&x| x.sqrt()).collect();
    let inv_sqrt_pi: Vec<f64> = sqrt_pi.iter().map(|&x| 1.0 / x).collect();

    let aa_sum: f64 = aa_pi.iter().map(|&x| x.max(1e-12)).sum();
    let mut aa_norm = [0.0f64; NUM_AA];
    for a in 0..NUM_AA {
        aa_norm[a] = aa_pi[a].max(1e-12) / aa_sum;
    }

    // Hoist genetic-code topology and LG flux matrix ONCE outside the optimization loop.
    let mut c_bases = Vec::with_capacity(n_s);
    for &c64 in &gcode.sense_to_codon64 {
        c_bases.push([
            ((c64 >> 4) & 3) as usize,
            ((c64 >> 2) & 3) as usize,
            (c64 & 3) as usize,
        ]);
    }

    let eps_arr = [0.0f64, 1.0, prior.eps2, prior.eps3];
    let mut nti_mat = vec![0u8; n_s * n_s];
    let mut ntv_mat = vec![0u8; n_s * n_s];
    let mut eps_mat = vec![0.0f64; n_s * n_s];
    let mut g_prod_v = vec![1.0f64; n_s * n_s];

    for u in 0..n_s {
        let bu = c_bases[u];
        for v in 0..n_s {
            if u == v {
                continue;
            }
            let bv = c_bases[v];
            let mut dh = 0usize;
            let mut nti = 0u8;
            let mut gp = 1.0f64;
            for p in 0..3 {
                if bu[p] != bv[p] {
                    dh += 1;
                    if is_transition_idx(bu[p], bv[p]) {
                        nti += 1;
                    }
                    gp *= g_cf3x4[p][bv[p]];
                }
            }
            let idx = u * n_s + v;
            nti_mat[idx] = nti;
            ntv_mat[idx] = (dh as u8) - nti;
            eps_mat[idx] = eps_arr[dh];
            g_prod_v[idx] = gp;
        }
    }

    let lg_r = lg_exchangeability();
    let mut f_lg_aa = [0.0f64; NUM_AA * NUM_AA];
    let mut r_lg_tot = 0.0f64;
    for a in 0..NUM_AA {
        for b in 0..NUM_AA {
            if a != b {
                let val = aa_norm[a] * lg_r[a * NUM_AA + b] * aa_norm[b];
                f_lg_aa[a * NUM_AA + b] = val;
                r_lg_tot += val;
            }
        }
    }
    let inv_r_lg_tot = 1.0 / r_lg_tot.max(1e-300);

    let lk_min = 0.5_f64.ln();
    let lk_max = 45.0_f64.ln();
    let lw_min = 0.005_f64.ln();
    let lw_max = 5.0_f64.ln();
    let mu_k = prior.kappa0.ln();
    let mu_w = prior.omega0.ln();
    let inv_sig_k2 = 1.0 / (prior.sigma_log_kappa * prior.sigma_log_kappa);
    let inv_sig_w2 = 1.0 / (prior.sigma_log_omega * prior.sigma_log_omega);

    // Pre-allocate scratch buffers for fast evaluation inside Nelder-Mead.
    let mut q_mut = vec![0.0f64; n_s * n_s];
    let mut f_mut = vec![0.0f64; n_s * n_s];
    let mut f_mat = vec![0.0f64; n_s * n_s];
    let mut b_mat = vec![0.0f64; n_s * n_s];

    let mut eval_neg_log_post = |lk: f64, lw: f64| -> f64 {
        if lk < lk_min || lk > lk_max || lw < lw_min || lw > lw_max || !lk.is_finite() || !lw.is_finite() {
            return 1e12;
        }
        let kappa = lk.exp();
        let omega = lw.exp();

        let mu_ti = 3.0 * kappa / (kappa + 2.0);
        let mu_tv = 3.0 / (kappa + 2.0);
        let pow_ti = [1.0, mu_ti, mu_ti * mu_ti, mu_ti * mu_ti * mu_ti];
        let pow_tv = [1.0, mu_tv, mu_tv * mu_tv, mu_tv * mu_tv * mu_tv];

        for u in 0..n_s {
            for v in 0..n_s {
                if u == v {
                    q_mut[u * n_s + v] = 0.0;
                    continue;
                }
                let idx = u * n_s + v;
                let m_uv = eps_mat[idx]
                    * pow_ti[nti_mat[idx] as usize]
                    * pow_tv[ntv_mat[idx] as usize];
                q_mut[idx] = m_uv * g_prod_v[idx];
            }
        }

        let mut j_mut = [0.0f64; NUM_AA * NUM_AA];
        let mut r_mut_ns = 0.0f64;
        for u in 0..n_s {
            let a = gcode.sense_to_aa[u] as usize;
            for v in (u + 1)..n_s {
                let b = gcode.sense_to_aa[v] as usize;
                let flux = 0.5 * (pi_cf[u] * q_mut[u * n_s + v] + pi_cf[v] * q_mut[v * n_s + u]);
                f_mut[u * n_s + v] = flux;
                f_mut[v * n_s + u] = flux;
                if a != b {
                    j_mut[a * NUM_AA + b] += flux;
                    j_mut[b * NUM_AA + a] += flux;
                    r_mut_ns += 2.0 * flux;
                }
            }
        }

        let ns_scale = omega * r_mut_ns * inv_r_lg_tot;
        let mut r_s_raw = 0.0f64;
        let mut r_ns_raw = 0.0f64;
        for u in 0..n_s {
            f_mat[u * n_s + u] = 0.0;
            let a = gcode.sense_to_aa[u] as usize;
            for v in (u + 1)..n_s {
                let b = gcode.sense_to_aa[v] as usize;
                let flux = if a == b {
                    let s = 0.5 * (pi[u] * q_mut[u * n_s + v] + pi[v] * q_mut[v * n_s + u]);
                    r_s_raw += 2.0 * s;
                    s
                } else {
                    let jab = j_mut[a * NUM_AA + b].max(1e-300);
                    let w_path = f_mut[u * n_s + v] / jab;
                    let ns = ns_scale * f_lg_aa[a * NUM_AA + b] * w_path;
                    r_ns_raw += 2.0 * ns;
                    ns
                };
                f_mat[u * n_s + v] = flux;
                f_mat[v * n_s + u] = flux;
            }
        }

        let total_rate = (r_s_raw + r_ns_raw).max(1e-300);
        let c_norm = 1.0 / total_rate;
        let f_ns = r_ns_raw / total_rate;

        for u in 0..n_s {
            let mut row_flux = 0.0f64;
            for v in 0..n_s {
                if u == v {
                    continue;
                }
                let fij = f_mat[u * n_s + v] * c_norm;
                row_flux += fij;
                b_mat[u * n_s + v] = fij * inv_sqrt_pi[u] * inv_sqrt_pi[v];
            }
            b_mat[u * n_s + u] = -row_flux / pi[u];
        }

        let eig = jacobi_eigen(&b_mat, n_s);
        let mut evals = eig.values;
        for ev in &mut evals {
            if *ev > 0.0 {
                *ev = 0.0;
            }
        }
        let u_vecs = &eig.vectors;

        let t_max = (5.0 / f_ns.max(0.05)).min(40.0);
        let n_grid = 14usize;
        let lt_lo = 0.01_f64.ln();
        let lt_hi = t_max.ln();
        let mut t_grid = [0.0f64; 14];
        let mut exp_grid = vec![0.0f64; n_grid * n_s];
        for g in 0..n_grid {
            let frac = g as f64 / (n_grid - 1) as f64;
            let tg = (lt_lo + frac * (lt_hi - lt_lo)).exp();
            t_grid[g] = tg;
            for k in 0..n_s {
                exp_grid[g * n_s + k] = (tg * evals[k]).exp();
            }
        }

        let mut total_ll = 0.0f64;
        let mut e_lam = vec![0.0f64; n_s];
        let mut lam_e = vec![0.0f64; n_s];
        let mut lam2_e = vec![0.0f64; n_s];

        for cnts in branch_counts {
            if cnts.is_empty() {
                continue;
            }
            let m = cnts.len();
            // Precompute W[m, k] = U[u_m, k] * U[v_m, k] * sqrt(pi[u_m] * pi[v_m])
            let mut w_mat = vec![0.0f64; m * n_s];
            for (mi, &(u, v, _)) in cnts.iter().enumerate() {
                let ui = u as usize;
                let vi = v as usize;
                let sp_uv = sqrt_pi[ui] * sqrt_pi[vi];
                let row_u = &u_vecs[ui * n_s..(ui + 1) * n_s];
                let row_v = &u_vecs[vi * n_s..(vi + 1) * n_s];
                let w_row = &mut w_mat[mi * n_s..(mi + 1) * n_s];
                for k in 0..n_s {
                    w_row[k] = row_u[k] * row_v[k] * sp_uv;
                }
            }

            // Coarse 14-point grid bracket
            let mut best_g = 0usize;
            let mut best_ll = f64::NEG_INFINITY;
            for g in 0..n_grid {
                let eg = &exp_grid[g * n_s..(g + 1) * n_s];
                let mut ll = 0.0f64;
                for (mi, &(_, _, c)) in cnts.iter().enumerate() {
                    let w_row = &w_mat[mi * n_s..(mi + 1) * n_s];
                    let mut p = 0.0f64;
                    for k in 0..n_s {
                        p += w_row[k] * eg[k];
                    }
                    ll += (c as f64) * p.max(1e-300).ln();
                }
                if ll > best_ll {
                    best_ll = ll;
                    best_g = g;
                }
            }

            let mut t_cur = t_grid[best_g];
            let mut lo = if best_g > 0 { t_grid[best_g - 1] } else { 0.002 };
            let mut hi = if best_g + 1 < n_grid {
                t_grid[best_g + 1]
            } else {
                t_max
            };

            // 6 safeguarded analytical Newton-Raphson iterations
            for _ in 0..6 {
                for k in 0..n_s {
                    let lam = evals[k];
                    let e = (t_cur * lam).exp();
                    e_lam[k] = e;
                    lam_e[k] = lam * e;
                    lam2_e[k] = lam * lam * e;
                }
                let mut g1 = 0.0f64;
                let mut g2 = 0.0f64;
                for (mi, &(_, _, c)) in cnts.iter().enumerate() {
                    let w_row = &w_mat[mi * n_s..(mi + 1) * n_s];
                    let mut p = 0.0f64;
                    let mut dp = 0.0f64;
                    let mut d2p = 0.0f64;
                    for k in 0..n_s {
                        let wk = w_row[k];
                        p += wk * e_lam[k];
                        dp += wk * lam_e[k];
                        d2p += wk * lam2_e[k];
                    }
                    let p_safe = p.max(1e-300);
                    let ratio = dp / p_safe;
                    let cf = c as f64;
                    g1 += cf * ratio;
                    g2 += cf * (d2p / p_safe - ratio * ratio);
                }

                let t_new = if g2 < -1e-9 {
                    let cand = t_cur - g1 / g2;
                    if cand > lo && cand < hi {
                        cand
                    } else {
                        0.5 * (t_cur + if g1 > 0.0 { hi } else { lo })
                    }
                } else {
                    0.5 * (t_cur + if g1 > 0.0 { hi } else { lo })
                };

                if g1 > 0.0 {
                    lo = lo.max(t_cur);
                } else {
                    hi = hi.min(t_cur);
                }
                if (t_new - t_cur).abs() < 1e-4 * t_cur.max(1.0) {
                    t_cur = t_new;
                    break;
                }
                t_cur = t_new;
            }

            // Final branch log-likelihood at t_cur
            for k in 0..n_s {
                e_lam[k] = (t_cur * evals[k]).exp();
            }
            for (mi, &(_, _, c)) in cnts.iter().enumerate() {
                let w_row = &w_mat[mi * n_s..(mi + 1) * n_s];
                let mut p = 0.0f64;
                for k in 0..n_s {
                    p += w_row[k] * e_lam[k];
                }
                total_ll += (c as f64) * p.max(1e-300).ln();
            }
        }

        let prior_ll = -0.5 * (lk - mu_k) * (lk - mu_k) * inv_sig_k2
            - 0.5 * (lw - mu_w) * (lw - mu_w) * inv_sig_w2;
        -(total_ll + prior_ll)
    };

    // Start deterministic 2D Nelder-Mead from the better of moment init vs table prior.
    let lk_m = k_init.ln().clamp(lk_min, lk_max);
    let lw_m = w_init.ln().clamp(lw_min, lw_max);
    let f_m = eval_neg_log_post(lk_m, lw_m);

    let lk_p = prior.kappa0.ln().clamp(lk_min, lk_max);
    let lw_p = prior.omega0.ln().clamp(lw_min, lw_max);
    let f_p = eval_neg_log_post(lk_p, lw_p);

    let (lk0, lw0, f0) = if f_m <= f_p {
        (lk_m, lw_m, f_m)
    } else {
        (lk_p, lw_p, f_p)
    };

    let dk = if lk0 + 0.35 <= lk_max { 0.35 } else { -0.35 };
    let dw = if lw0 + 0.35 <= lw_max { 0.35 } else { -0.35 };

    let mut simplex: [([f64; 2], f64); 3] = [
        ([lk0, lw0], f0),
        ([lk0 + dk, lw0], eval_neg_log_post(lk0 + dk, lw0)),
        ([lk0, lw0 + dw], eval_neg_log_post(lk0, lw0 + dw)),
    ];

    let sort_simplex = |s: &mut [([f64; 2], f64); 3]| {
        // Explicit deterministic 3-element sorting network (stable on ties).
        if s[0].1 > s[1].1 {
            s.swap(0, 1);
        }
        if s[1].1 > s[2].1 {
            s.swap(1, 2);
        }
        if s[0].1 > s[1].1 {
            s.swap(0, 1);
        }
    };

    const XATOL: f64 = 0.04;
    const FATOL: f64 = 0.05;
    const MAX_ITER: usize = 35;

    for _ in 0..MAX_ITER {
        sort_simplex(&mut simplex);
        let best = simplex[0];
        let mid = simplex[1];
        let worst = simplex[2];

        let max_dx = (mid.0[0] - best.0[0])
            .abs()
            .max((mid.0[1] - best.0[1]).abs())
            .max((worst.0[0] - best.0[0]).abs())
            .max((worst.0[1] - best.0[1]).abs());
        let max_df = (worst.1 - best.1).abs();
        if max_dx <= XATOL && max_df <= FATOL {
            break;
        }

        let cen = [
            0.5 * (best.0[0] + mid.0[0]),
            0.5 * (best.0[1] + mid.0[1]),
        ];

        // Reflection
        let xr = [2.0 * cen[0] - worst.0[0], 2.0 * cen[1] - worst.0[1]];
        let fr = eval_neg_log_post(xr[0], xr[1]);

        if fr < best.1 {
            // Expansion
            let xe = [cen[0] + 2.0 * (xr[0] - cen[0]), cen[1] + 2.0 * (xr[1] - cen[1])];
            let fe = eval_neg_log_post(xe[0], xe[1]);
            if fe < fr {
                simplex[2] = (xe, fe);
            } else {
                simplex[2] = (xr, fr);
            }
        } else if fr < mid.1 {
            simplex[2] = (xr, fr);
        } else {
            // Contraction (outside or inside)
            let xc = if fr < worst.1 {
                [cen[0] + 0.5 * (xr[0] - cen[0]), cen[1] + 0.5 * (xr[1] - cen[1])]
            } else {
                [
                    cen[0] + 0.5 * (worst.0[0] - cen[0]),
                    cen[1] + 0.5 * (worst.0[1] - cen[1]),
                ]
            };
            let fc = eval_neg_log_post(xc[0], xc[1]);
            if fc < fr.min(worst.1) {
                simplex[2] = (xc, fc);
            } else {
                // Shrink toward best
                let x1 = [
                    best.0[0] + 0.5 * (mid.0[0] - best.0[0]),
                    best.0[1] + 0.5 * (mid.0[1] - best.0[1]),
                ];
                let x2 = [
                    best.0[0] + 0.5 * (worst.0[0] - best.0[0]),
                    best.0[1] + 0.5 * (worst.0[1] - best.0[1]),
                ];
                simplex[1] = (x1, eval_neg_log_post(x1[0], x1[1]));
                simplex[2] = (x2, eval_neg_log_post(x2[0], x2[1]));
            }
        }
    }

    sort_simplex(&mut simplex);
    let kappa_hat = simplex[0].0[0].exp().clamp(0.5, 45.0);
    let omega_hat = simplex[0].0[1].exp().clamp(0.005, 5.0);
    (kappa_hat, omega_hat)
}
