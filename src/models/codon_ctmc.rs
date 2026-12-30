use serde::{Deserialize, Serialize};

use crate::genetic_code::{codon64_bases, iupac_mask, CodonObs, CodonSpan, GeneticCode, NUM_AA};
use crate::models::compositional::{
    jensen_shannon_divergence, sinkhorn_adjust_pair, SINKHORN_JS_THRESHOLD,
};
use crate::models::eb_estimator::{
    codon_pi_marginals, compute_family_stationary, estimate_family_kappa_omega_grouped,
    factorize_codon_pi, solve_cf3x4_with_latent, table_hyperprior,
};
use crate::models::linalg::ReversibleCtmc;
use crate::models::vtml_lg::{
    build_lg_ctmc, build_lg_ctmc_with_pi, build_lg_seed_matrix, lg_exchangeability, LG_PI,
};

// ============================================================================
// Wave A Backward-Compatible v0.1 DualEvolutionModel (preserved verbatim)
// ============================================================================

pub const GRID_POINTS: usize = 36;
pub const T_MIN: f64 = 0.02;
pub const T_MAX: f64 = 5.0;

#[inline]
fn is_transition(b1: u8, b2: u8) -> bool {
    matches!(
        (b1, b2),
        (b'A', b'G') | (b'G', b'A') | (b'C', b'T') | (b'T', b'C')
    )
}

#[inline]
fn is_transition_idx(b1: usize, b2: usize) -> bool {
    (b1 ^ b2) == 2
}

/// Complete Dual-Alphabet Evolutionary Model (v0.1 compatibility layer).
#[derive(Clone)]
pub struct DualEvolutionModel {
    pub aa_ctmc: ReversibleCtmc,
    pub codon_ctmc: ReversibleCtmc,
    pub n_sense: usize,
    pub sense_to_aa: Vec<u8>,
    pub seed_matrix: [[f32; 22]; 22],
    pub grid_t: Vec<f64>,
    pub grid_log_t: Vec<f64>,
    /// Precomputed 20x20 AA natural-log-odds matrices at each grid point.
    pub aa_log_odds: Vec<[f32; NUM_AA * NUM_AA]>,
    /// Precomputed n_sense x n_sense bounded conditional codon-ancestry log-odds deltas.
    pub syn_delta: Vec<Vec<f32>>,
    /// Precomputed AA transition probability matrices (for fast ML distance estimation).
    aa_p_grid: Vec<[f64; NUM_AA * NUM_AA]>,
    /// Precomputed AA equilibrium pi for fallback/neutral.
    pub aa_pi: [f64; NUM_AA],
}

impl DualEvolutionModel {
    pub fn new(gcode: &GeneticCode) -> Self {
        Self::with_params(gcode, 2.2, 0.18, 0.035, 0.004)
    }

    pub fn with_params(
        gcode: &GeneticCode,
        kappa: f64,
        omega: f64,
        eps2: f64,
        eps3: f64,
    ) -> Self {
        let aa_ctmc = build_lg_ctmc();
        let seed_matrix = build_lg_seed_matrix(&aa_ctmc, 0.80);

        let n_sense = gcode.n_sense;
        let lg_r = lg_exchangeability();
        let mut lg_mean = 0.0f64;
        let mut lg_cnt = 0.0f64;
        for i in 0..NUM_AA {
            for j in (i + 1)..NUM_AA {
                lg_mean += lg_r[i * NUM_AA + j];
                lg_cnt += 1.0;
            }
        }
        lg_mean /= lg_cnt.max(1.0);

        let mut codon_pi = vec![0.0f64; n_sense];
        for u in 0..n_sense {
            let aa = gcode.sense_to_aa[u] as usize;
            let n_syn = gcode.aa_to_senses[aa].len().max(1) as f64;
            codon_pi[u] = LG_PI[aa] / n_syn;
        }

        let mut codon_r = vec![0.0f64; n_sense * n_sense];
        for u in 0..n_sense {
            let bu = codon64_bases(gcode.sense_to_codon64[u]);
            let aa_u = gcode.sense_to_aa[u] as usize;
            for v in (u + 1)..n_sense {
                let bv = codon64_bases(gcode.sense_to_codon64[v]);
                let aa_v = gcode.sense_to_aa[v] as usize;

                let mut ndiff = 0usize;
                let mut ts_mult = 1.0f64;
                for pos in 0..3 {
                    if bu[pos] != bv[pos] {
                        ndiff += 1;
                        if is_transition(bu[pos], bv[pos]) {
                            ts_mult *= kappa;
                        }
                    }
                }

                let mnm_mult = match ndiff {
                    1 => 1.0,
                    2 => eps2,
                    _ => eps3,
                };

                let rate = if aa_u == aa_v {
                    mnm_mult * ts_mult
                } else {
                    let r_lg_norm = (lg_r[aa_u * NUM_AA + aa_v] / lg_mean).max(0.04);
                    omega * r_lg_norm * mnm_mult * ts_mult
                };

                codon_r[u * n_sense + v] = rate;
                codon_r[v * n_sense + u] = rate;
            }
        }

        let codon_ctmc = ReversibleCtmc::from_exchangeability(&codon_r, &codon_pi, n_sense);

        let log_min = T_MIN.ln();
        let log_max = T_MAX.ln();
        let mut grid_t = Vec::with_capacity(GRID_POINTS);
        let mut grid_log_t = Vec::with_capacity(GRID_POINTS);
        let mut aa_log_odds = Vec::with_capacity(GRID_POINTS);
        let mut aa_p_grid = Vec::with_capacity(GRID_POINTS);
        let mut syn_delta = Vec::with_capacity(GRID_POINTS);

        for g in 0..GRID_POINTS {
            let frac = g as f64 / (GRID_POINTS - 1) as f64;
            let lt = log_min + frac * (log_max - log_min);
            let t = lt.exp();
            grid_t.push(t);
            grid_log_t.push(lt);

            let aa_lo_vec = aa_ctmc.log_odds_matrix(t);
            let mut aa_lo_arr = [0.0f32; NUM_AA * NUM_AA];
            aa_lo_arr.copy_from_slice(&aa_lo_vec);
            aa_log_odds.push(aa_lo_arr);

            let aa_p_vec = aa_ctmc.transition_probs(t);
            let mut aa_p_arr = [0.0f64; NUM_AA * NUM_AA];
            aa_p_arr.copy_from_slice(&aa_p_vec);
            aa_p_grid.push(aa_p_arr);

            let t_syn = t.max(0.16);
            let p_cod = codon_ctmc.transition_probs(t_syn);

            let mut p_aa_ind = [0.0f64; NUM_AA * NUM_AA];
            for u in 0..n_sense {
                let a = gcode.sense_to_aa[u] as usize;
                let w_u = codon_ctmc.pi[u] / LG_PI[a];
                for v in 0..n_sense {
                    let b = gcode.sense_to_aa[v] as usize;
                    p_aa_ind[a * NUM_AA + b] += w_u * p_cod[u * n_sense + v];
                }
            }

            let mut d_mat = vec![0.0f32; n_sense * n_sense];
            for u in 0..n_sense {
                let a = gcode.sense_to_aa[u] as usize;
                for v in 0..n_sense {
                    let b = gcode.sense_to_aa[v] as usize;
                    let num = p_cod[u * n_sense + v] / codon_ctmc.pi[v].max(1e-12);
                    let den = (p_aa_ind[a * NUM_AA + b] / LG_PI[b].max(1e-12)).max(1e-12);
                    let val = (num / den).max(1e-6).ln().clamp(-2.0, 2.0) as f32;
                    d_mat[u * n_sense + v] = val;
                }
            }
            syn_delta.push(d_mat);
        }

        Self {
            aa_ctmc,
            codon_ctmc,
            n_sense,
            sense_to_aa: gcode.sense_to_aa.clone(),
            seed_matrix,
            grid_t,
            grid_log_t,
            aa_log_odds,
            syn_delta,
            aa_p_grid,
            aa_pi: LG_PI,
        }
    }

    #[inline]
    fn bracket(&self, t: f64) -> (usize, usize, f32) {
        let lt = t.clamp(T_MIN, T_MAX).ln();
        let pos = (lt - self.grid_log_t[0])
            / (self.grid_log_t[GRID_POINTS - 1] - self.grid_log_t[0])
            * (GRID_POINTS - 1) as f64;
        let i0 = (pos.floor() as usize).min(GRID_POINTS - 1);
        let i1 = (i0 + 1).min(GRID_POINTS - 1);
        let alpha = (pos - i0 as f64).clamp(0.0, 1.0) as f32;
        (i0, i1, alpha)
    }

    /// Interpolated 20x20 AA natural-log-odds matrix at evolutionary distance tau.
    pub fn aa_log_odds_at(&self, tau: f64) -> [f32; NUM_AA * NUM_AA] {
        let (i0, i1, a) = self.bracket(tau);
        let b = 1.0 - a;
        let mut out = [0.0f32; NUM_AA * NUM_AA];
        let m0 = &self.aa_log_odds[i0];
        let m1 = &self.aa_log_odds[i1];
        for k in 0..(NUM_AA * NUM_AA) {
            out[k] = b * m0[k] + a * m1[k];
        }
        out
    }

    /// Interpolated bounded synonymous-ancestry delta matrix at codon distance t.
    pub fn syn_delta_at(&self, t: f64) -> Vec<f32> {
        let (i0, i1, a) = self.bracket(t);
        let b = 1.0 - a;
        let m0 = &self.syn_delta[i0];
        let m1 = &self.syn_delta[i1];
        let mut out = Vec::with_capacity(m0.len());
        for k in 0..m0.len() {
            out.push(b * m0[k] + a * m1[k]);
        }
        out
    }

    /// Computes codon-ancestry weight attenuated by divergence saturation and GC3 bias.
    #[inline]
    pub fn codon_ancestry_weight(base_weight: f32, t_codon: f64, gc3_x: f64, gc3_y: f64) -> f32 {
        let d_gc3 = gc3_x - gc3_y;
        let gc_att = (-4.0 * d_gc3 * d_gc3).exp() as f32;
        let div_att = (-0.38 * (t_codon - 0.9).max(0.0)).exp() as f32;
        base_weight * gc_att * div_att
    }

    /// Estimates pairwise ML evolutionary distances (tau_aa, t_codon) via 1D golden-section
    /// search on paired amino-acid and codon observations from anchors.
    pub fn estimate_pair_distances(
        &self,
        aa_pairs: &[(u8, u8)],
        codon_pairs: &[(u8, u8)],
    ) -> (f64, f64) {
        if aa_pairs.len() < 4 {
            return (1.0, 1.5);
        }

        let mut diff = 0usize;
        for &(x, y) in aa_pairs {
            if x != y {
                diff += 1;
            }
        }
        let p_diff = diff as f64 / aa_pairs.len() as f64;
        if p_diff < 0.005 {
            let c_diff = if codon_pairs.is_empty() {
                0.0
            } else {
                codon_pairs.iter().filter(|&&(u, v)| u != v).count() as f64
                    / codon_pairs.len() as f64
            };
            let tau = (p_diff * 1.1).max(0.03);
            let tc = (c_diff * 1.2).max(0.04);
            return (tau, tc);
        }

        let mut aa_counts = [0.0f64; NUM_AA * NUM_AA];
        for &(x, y) in aa_pairs {
            if x < 20 && y < 20 {
                aa_counts[x as usize * NUM_AA + y as usize] += 1.0;
            }
        }
        let nz_aa: Vec<(usize, f64)> = aa_counts
            .iter()
            .enumerate()
            .filter_map(|(k, &c)| if c > 0.0 { Some((k, c)) } else { None })
            .collect();

        let mut best_g = 0usize;
        let mut best_ll = f64::NEG_INFINITY;
        for g in 0..GRID_POINTS {
            let pmat = &self.aa_p_grid[g];
            let mut ll = 0.0f64;
            for &(k, c) in &nz_aa {
                ll += c * pmat[k].max(1e-20).ln();
            }
            if ll > best_ll {
                best_ll = ll;
                best_g = g;
            }
        }
        let lo_t = if best_g > 0 {
            self.grid_t[best_g - 1]
        } else {
            T_MIN
        };
        let hi_t = if best_g + 1 < GRID_POINTS {
            self.grid_t[best_g + 1]
        } else {
            T_MAX
        };
        let tau_aa = golden_max(lo_t, hi_t, 12, |t| {
            let pmat = self.aa_ctmc.transition_probs(t);
            let mut ll = 0.0f64;
            for &(k, c) in &nz_aa {
                ll += c * pmat[k].max(1e-20).ln();
            }
            ll
        });

        let t_codon = if codon_pairs.len() < 4 {
            (tau_aa * 1.8).clamp(T_MIN, T_MAX)
        } else {
            let mut c_diff_n = 0usize;
            for &(u, v) in codon_pairs {
                if u != v {
                    c_diff_n += 1;
                }
            }
            let cp = (c_diff_n as f64 / codon_pairs.len() as f64).min(0.95);
            let approx = (-(1.0 - cp * 1.03).max(0.03).ln()).clamp(0.04, 4.8);
            (0.65 * approx + 0.35 * (tau_aa * 1.9)).clamp(T_MIN, T_MAX)
        };

        (tau_aa, t_codon)
    }

    /// Computes a quick pairwise evolutionary distance using k-mer / identity heuristic.
    pub fn quick_aa_distance(seq_a: &[u8], seq_b: &[u8]) -> f64 {
        if seq_a.is_empty() || seq_b.is_empty() {
            return 3.0;
        }
        let k = if seq_a.len().min(seq_b.len()) >= 30 {
            3
        } else {
            2
        };
        let mut set_a = std::collections::BTreeSet::new();
        for w in seq_a.windows(k) {
            if w.iter().all(|&x| x < 20) {
                let mut code = 0u32;
                for &x in w {
                    code = code * 20 + x as u32;
                }
                set_a.insert(code);
            }
        }
        if set_a.is_empty() {
            return 2.5;
        }
        let mut hits = 0usize;
        let mut tot_b = 0usize;
        for w in seq_b.windows(k) {
            if w.iter().all(|&x| x < 20) {
                let mut code = 0u32;
                for &x in w {
                    code = code * 20 + x as u32;
                }
                tot_b += 1;
                if set_a.contains(&code) {
                    hits += 1;
                }
            }
        }
        let denom = set_a.len().min(tot_b).max(1) as f64;
        let frac = (hits as f64 / denom).clamp(0.01, 1.0);
        let pid = frac.powf(1.0 / k as f64).clamp(0.08, 0.995);
        (-((pid - 0.05) / 0.95).max(0.03).ln() * 1.15).clamp(0.03, 4.0)
    }
}

fn golden_max<F: Fn(f64) -> f64>(mut a: f64, mut b: f64, iters: usize, f: F) -> f64 {
    let phi = 0.6180339887498949;
    let mut c = b - phi * (b - a);
    let mut d = a + phi * (b - a);
    let mut fc = f(c);
    let mut fd = f(d);
    for _ in 0..iters {
        if fc < fd {
            a = c;
            c = d;
            fc = fd;
            d = a + phi * (b - a);
            fd = f(d);
        } else {
            b = d;
            d = c;
            fd = fc;
            c = b - phi * (b - a);
            fc = f(c);
        }
    }
    0.5 * (a + b)
}

// ============================================================================
// CODEXA v0.2 Unified Reversible LG-MG-Flux Codon CTMC & Exact m-Geodesic API
// ============================================================================

/// Number of log-spaced time slices in the dynamic v0.2 CTMC cache.
pub const CACHE_POINTS: usize = 48;
/// Lower bound of dynamic codon-time cache (covers close primate orthologs).
pub const CACHE_T_MIN: f64 = 0.005;

/// Synonymous-contrast gating mode for `FamilyCodonModel`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum SynMode {
    /// Automatic parameter-free m-geodesic saturation gating `w_syn(t) = rho_syn(t) / (1 + sigma_ln_t^2)`.
    Unified,
    /// Pure induced amino-acid log-odds (`w_syn = 0.0`, disables synonymous contrast).
    AaOnly,
    /// Full ungated codon log-odds (`w_syn = 1.0`, or fixed-parameter override).
    Fixed,
}

impl Default for SynMode {
    fn default() -> Self {
        SynMode::Unified
    }
}

/// Fitted evolutionary parameters for a family-specific `LG-MG-Flux` codon CTMC.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CtmcParams {
    pub table_id: u32,
    pub kappa: f64,
    pub omega: f64,
    pub eps2: f64,
    pub eps3: f64,
    /// Exact ratio `tau_AA / t_codon` (fraction of instantaneous codon substitutions that are non-synonymous).
    pub f_ns: f64,
    pub pi_codon: Vec<f64>,
    pub pi_aa: [f64; NUM_AA],
    pub pi_nt_pos: [[f64; 4]; 3],
}

/// Result of exact analytical Newton-Raphson pairwise evolutionary distance estimation.
#[derive(Clone, Copy, Debug, Serialize, Deserialize)]
pub struct PairDistanceEstimate {
    /// Codon substitution time MLE `t_hat`.
    pub t_hat: f64,
    /// Exact AA substitution time `tau_aa = f_ns * t_hat` (used by BIONJ & Felsenstein, RT-06).
    pub tau_aa: f64,
    /// Observed (or lower-boundary expected) Fisher information `I(t_hat) >= 0.0`.
    pub fisher_info: f64,
    /// Pairwise marginal log-likelihood at `t_hat`.
    pub log_lik: f64,
    /// Number of informative codon pairs used.
    pub n_pairs: usize,
}

impl PairDistanceEstimate {
    /// Posterior variance of `ln(t_hat)`, safely guarded (`RT-10`/`RT-15`):
    /// if `fisher_info <= 1e-9`, returns `1e6` so `w_sat -> 0.0`.
    #[inline]
    pub fn sigma_log_t_sq(&self) -> f64 {
        if !self.fisher_info.is_finite() || self.fisher_info <= 1e-9 || self.t_hat <= 1e-9 {
            1e6
        } else {
            let denom = self.t_hat * self.t_hat * self.fisher_info;
            if denom <= 1e-9 {
                1e6
            } else {
                (1.0 / denom).min(1e6)
            }
        }
    }
}

/// Precomputed exact time slice inside `FamilyCodonModel`'s 48-point log-spaced cache.
#[derive(Clone, Debug)]
pub struct CachedTimeSlice {
    pub t: f64,
    pub tau_aa: f64,
    pub rho_syn: f64,
    pub i_aa: f64,
    pub i_syn: f64,
    pub s_aa: [f64; NUM_AA * NUM_AA],
    pub s_codon_raw: Vec<f64>,
    pub delta_s_syn: Vec<f64>,
    pub s_codon_gated: Vec<f64>,
}

/// Computes the generative codon likelihood vector `L_x[0..n_sense]` for `CodonObs`.
/// Returns `true` if at least one sense codon has positive likelihood, `false` if `Unknown`/all-stop.
pub fn obs_likelihood_vec(obs: CodonObs, gcode: &GeneticCode, out_l: &mut [f64; 64]) -> bool {
    let n_s = gcode.n_sense;
    for v in out_l.iter_mut().take(n_s) {
        *v = 0.0;
    }

    match obs {
        CodonObs::Unknown => false,
        CodonObs::Exact(u) => {
            let ui = u as usize;
            if ui < n_s {
                out_l[ui] = 1.0;
                true
            } else {
                false
            }
        }
        CodonObs::Iupac([b0, b1, b2]) => {
            let m0 = iupac_mask(b0);
            let m1 = iupac_mask(b1);
            let m2 = iupac_mask(b2);
            let mut any = false;
            for u in 0..n_s {
                let c64 = gcode.sense_to_codon64[u];
                let i0 = (c64 >> 4) & 3;
                let i1 = (c64 >> 2) & 3;
                let i2 = c64 & 3;
                if (m0 & (1 << i0)) != 0 && (m1 & (1 << i1)) != 0 && (m2 & (1 << i2)) != 0 {
                    out_l[u] = 1.0;
                    any = true;
                }
            }
            any
        }
        CodonObs::PartialDel1 {
            bases: [o0, o1],
            missing_slot,
        } => {
            let m0 = iupac_mask(o0);
            let m1 = iupac_mask(o1);
            let mut any = false;
            for u in 0..n_s {
                let c64 = gcode.sense_to_codon64[u];
                let i0 = (c64 >> 4) & 3;
                let i1 = (c64 >> 2) & 3;
                let i2 = c64 & 3;
                let lik = match missing_slot {
                    Some(0) => {
                        if (m0 & (1 << i1)) != 0 && (m1 & (1 << i2)) != 0 {
                            1.0
                        } else {
                            0.0
                        }
                    }
                    Some(1) => {
                        if (m0 & (1 << i0)) != 0 && (m1 & (1 << i2)) != 0 {
                            1.0
                        } else {
                            0.0
                        }
                    }
                    Some(_) => {
                        if (m0 & (1 << i0)) != 0 && (m1 & (1 << i1)) != 0 {
                            1.0
                        } else {
                            0.0
                        }
                    }
                    None => {
                        // Uniform 1/3 marginalization over deleted slot 0, 1, or 2.
                        let mut cnt = 0u8;
                        if (m0 & (1 << i1)) != 0 && (m1 & (1 << i2)) != 0 {
                            cnt += 1;
                        }
                        if (m0 & (1 << i0)) != 0 && (m1 & (1 << i2)) != 0 {
                            cnt += 1;
                        }
                        if (m0 & (1 << i0)) != 0 && (m1 & (1 << i1)) != 0 {
                            cnt += 1;
                        }
                        (cnt as f64) / 3.0
                    }
                };
                if lik > 0.0 {
                    out_l[u] = lik;
                    any = true;
                }
            }
            any
        }
        CodonObs::PartialDel2 {
            base: o0,
            surviving_slot,
        } => {
            let m0 = iupac_mask(o0);
            let mut any = false;
            for u in 0..n_s {
                let c64 = gcode.sense_to_codon64[u];
                let i0 = (c64 >> 4) & 3;
                let i1 = (c64 >> 2) & 3;
                let i2 = c64 & 3;
                let lik = match surviving_slot {
                    Some(0) => {
                        if (m0 & (1 << i0)) != 0 {
                            1.0
                        } else {
                            0.0
                        }
                    }
                    Some(1) => {
                        if (m0 & (1 << i1)) != 0 {
                            1.0
                        } else {
                            0.0
                        }
                    }
                    Some(_) => {
                        if (m0 & (1 << i2)) != 0 {
                            1.0
                        } else {
                            0.0
                        }
                    }
                    None => {
                        // Uniform 1/3 marginalization over surviving slot 0, 1, or 2.
                        let mut cnt = 0u8;
                        if (m0 & (1 << i0)) != 0 {
                            cnt += 1;
                        }
                        if (m0 & (1 << i1)) != 0 {
                            cnt += 1;
                        }
                        if (m0 & (1 << i2)) != 0 {
                            cnt += 1;
                        }
                        (cnt as f64) / 3.0
                    }
                };
                if lik > 0.0 {
                    out_l[u] = lik;
                    any = true;
                }
            }
            any
        }
    }
}

/// Computes the exact 20-state AA leaf likelihood vector `L_x^{AA}(a)` for Felsenstein
/// profile scoring (Patch U2 item 3), normalized to max `1.0` (`[1.0; 20]` for `Unknown`).
pub fn aa_obs_likelihood(
    obs: CodonObs,
    pi_seq: &[f64],
    pi_aa: &[f64; NUM_AA],
    gcode: &GeneticCode,
) -> [f64; NUM_AA] {
    let n_s = gcode.n_sense;
    if let CodonObs::Exact(u) = obs {
        let ui = u as usize;
        if ui < n_s {
            let aa = gcode.sense_to_aa[ui] as usize;
            if aa < NUM_AA {
                let mut out = [0.0f64; NUM_AA];
                out[aa] = 1.0;
                return out;
            }
        }
        return [1.0; NUM_AA];
    }

    let mut l_cod = [0.0f64; 64];
    if !obs_likelihood_vec(obs, gcode, &mut l_cod) {
        return [1.0; NUM_AA];
    }

    let mut q_sum = 0.0f64;
    let mut aa_mass = [0.0f64; NUM_AA];
    for u in 0..n_s {
        if l_cod[u] > 0.0 {
            let w = pi_seq[u].max(1e-12) * l_cod[u];
            q_sum += w;
            let aa = gcode.sense_to_aa[u] as usize;
            if aa < NUM_AA {
                aa_mass[aa] += w;
            }
        }
    }
    if q_sum <= 0.0 {
        return [1.0; NUM_AA];
    }

    let mut out = [0.0f64; NUM_AA];
    let mut max_v = 0.0f64;
    for a in 0..NUM_AA {
        let v = (aa_mass[a] / q_sum) / pi_aa[a].max(1e-12);
        out[a] = v;
        if v > max_v {
            max_v = v;
        }
    }
    if max_v <= 0.0 {
        return [1.0; NUM_AA];
    }
    for a in 0..NUM_AA {
        out[a] /= max_v;
    }
    out
}

/// Stack-allocated sparse posterior over sense codons weighted by sequence background `pi_seq`.
#[inline]
fn sparse_obs_posterior(
    obs: CodonObs,
    pi_seq: &[f64],
    gcode: &GeneticCode,
    out_entries: &mut [(u8, f64); 64],
) -> usize {
    let n_s = gcode.n_sense;
    if let CodonObs::Exact(u) = obs {
        if (u as usize) < n_s {
            out_entries[0] = (u, 1.0);
            return 1;
        }
        return 0;
    }
    let mut l_cod = [0.0f64; 64];
    if !obs_likelihood_vec(obs, gcode, &mut l_cod) {
        return 0;
    }
    let mut count = 0usize;
    let mut sum = 0.0f64;
    for u in 0..n_s {
        if l_cod[u] > 0.0 {
            let w = pi_seq[u] * l_cod[u];
            if w > 0.0 {
                out_entries[count] = (u as u8, w);
                count += 1;
                sum += w;
            }
        }
    }
    if count == 0 || sum <= 0.0 {
        return 0;
    }
    let inv_sum = 1.0 / sum;
    for k in 0..count {
        out_entries[k].1 *= inv_sum;
    }
    count
}

/// Exact pairwise calibrated codon & observation scoring matrix produced by
/// `FamilyCodonModel::pair_score_matrix`.
#[derive(Clone, Debug)]
pub struct PairScoreMatrix {
    pub n_sense: usize,
    pub t_hat: f64,
    pub tau_aa: f64,
    pub fisher_info: f64,
    pub w_sat: f64,
    pub beta: f64,
    /// Full-codon Karlin-Altschul calibration offset `c_cod = ln(E_{H0}[exp(beta * S)])`
    /// (exact 0.0 when `beta == 1.0`), applied uniformly across exact, IUPAC, and partial codons.
    pub c_cod: f64,
    /// Effective sequence-X codon stationary background matching `r_exact` row marginals.
    pub pi_x: Vec<f64>,
    /// Effective sequence-Y codon stationary background matching `r_exact` column marginals.
    pub pi_y: Vec<f64>,
    /// Dense `n_sense x n_sense` calibrated log-odds lookup table for `Exact(u), Exact(v)`.
    pub s_exact: Vec<f32>,
    /// Induced 20x20 AA log-odds fallback table (row-major).
    pub s_aa_fallback: [f32; 400],
    /// Exact unscaled likelihood ratio matrix `R_uv = P_xy[u,v] / (pi_x[u] * pi_y[v])`
    /// satisfying `sum_u pi_x[u] R_uv == 1.0` and `sum_v pi_y[v] R_uv == 1.0`.
    pub r_exact: Vec<f64>,
    /// True if sequence-specific Schur-Newton Sinkhorn adjustment was applied.
    pub sinkhorn_applied: bool,
}

impl PairScoreMatrix {
    /// Scores any pair of `CodonObs` observations under exact calibrated Bayes factor:
    /// - `(Exact(u), Exact(v))` -> O(1) lookup `self.s_exact[u * n + v]`
    /// - `Unknown` on either side -> exact `0.0`
    /// - `Iupac`, `PartialDel1`, `PartialDel2` -> exact marginal Bayes factor weighted by
    ///   sequence-specific `self.pi_x` / `self.pi_y` (uniform 1/3 over slot if `None`),
    ///   scaled by `self.beta` with Karlin-Altschul offset `self.c_cod`, guaranteeing
    ///   `score_obs(Iupac(*b"NNN"), v) == 0.0` at `beta == 1.0` to `< 1e-13`.
    #[inline]
    pub fn score_obs(&self, obs_x: CodonObs, obs_y: CodonObs, gcode: &GeneticCode) -> f32 {
        let n = self.n_sense;
        match (obs_x, obs_y) {
            (CodonObs::Exact(u), CodonObs::Exact(v)) => {
                let ui = u as usize;
                let vi = v as usize;
                if ui < n && vi < n {
                    self.s_exact[ui * n + vi]
                } else {
                    0.0
                }
            }
            (CodonObs::Unknown, _) | (_, CodonObs::Unknown) => 0.0,
            _ => {
                let mut qx = [(0u8, 0.0f64); 64];
                let mut qy = [(0u8, 0.0f64); 64];
                let nx = sparse_obs_posterior(obs_x, &self.pi_x, gcode, &mut qx);
                if nx == 0 {
                    return 0.0;
                }
                let ny = sparse_obs_posterior(obs_y, &self.pi_y, gcode, &mut qy);
                if ny == 0 {
                    return 0.0;
                }
                let mut bf = 0.0f64;
                for ix in 0..nx {
                    let (u, wx) = qx[ix];
                    let row = (u as usize) * n;
                    let mut inner = 0.0f64;
                    for iy in 0..ny {
                        let (v, wy) = qy[iy];
                        inner += wy * self.r_exact[row + (v as usize)];
                    }
                    bf += wx * inner;
                }
                // Preserve exact NNN/full-wildcard neutrality (`bf == 1.0` -> `0.0`), while
                // subtracting `c_cod` for informative IUPAC/partial codons when `beta != 1.0`.
                let is_full_wildcard = nx == n || ny == n;
                let offset = if is_full_wildcard { 0.0 } else { self.c_cod };
                (self.beta * bf.max(1e-300).ln() - offset) as f32
            }
        }
    }
}

#[inline]
fn log_mix_syn(w: f64, delta_s: f64) -> f64 {
    if w <= 0.0 {
        0.0
    } else if w >= 1.0 {
        delta_s
    } else {
        let a = (1.0 - w).ln();
        let b = w.ln() + delta_s;
        let m = a.max(b);
        m + ((a - m).exp() + (b - m).exp()).ln()
    }
}

struct DecomposedSlice {
    s_aa: [f64; NUM_AA * NUM_AA],
    s_codon: Vec<f64>,
    delta_s_syn: Vec<f64>,
    i_aa: f64,
    i_syn: f64,
    rho_syn: f64,
}

fn decompose_joint(
    p_cond: &[f64],
    pi: &[f64],
    aa_pi: &[f64; NUM_AA],
    sense_to_aa: &[u8],
    h_u_given_a: f64,
) -> DecomposedSlice {
    let n_s = pi.len();
    let mut p_joint = vec![0.0f64; n_s * n_s];
    for u in 0..n_s {
        for v in u..n_s {
            let pj = 0.5 * (pi[u] * p_cond[u * n_s + v] + pi[v] * p_cond[v * n_s + u]);
            let pj = pj.max(1e-300);
            p_joint[u * n_s + v] = pj;
            p_joint[v * n_s + u] = pj;
        }
    }

    let mut p_aa_joint = [0.0f64; NUM_AA * NUM_AA];
    for u in 0..n_s {
        let a = sense_to_aa[u] as usize;
        let row = u * n_s;
        for v in 0..n_s {
            let b = sense_to_aa[v] as usize;
            p_aa_joint[a * NUM_AA + b] += p_joint[row + v];
        }
    }

    let mut s_aa = [0.0f64; NUM_AA * NUM_AA];
    let mut i_aa = 0.0f64;
    for a in 0..NUM_AA {
        for b in 0..NUM_AA {
            let pab = p_aa_joint[a * NUM_AA + b].max(1e-300);
            let denom = (aa_pi[a] * aa_pi[b]).max(1e-300);
            let sab = (pab / denom).max(1e-300).ln();
            s_aa[a * NUM_AA + b] = sab;
            i_aa += pab * sab;
        }
    }

    let mut s_codon = vec![0.0f64; n_s * n_s];
    let mut delta_s_syn = vec![0.0f64; n_s * n_s];
    let mut i_syn = 0.0f64;
    for u in 0..n_s {
        let a = sense_to_aa[u] as usize;
        let row = u * n_s;
        for v in 0..n_s {
            let b = sense_to_aa[v] as usize;
            let puv = p_joint[row + v];
            let denom = (pi[u] * pi[v]).max(1e-300);
            let suv = (puv / denom).max(1e-300).ln();
            let ds = suv - s_aa[a * NUM_AA + b];
            s_codon[row + v] = suv;
            delta_s_syn[row + v] = ds;
            i_syn += puv * ds;
        }
    }

    let i_syn = i_syn.max(0.0);
    let rho_syn = if h_u_given_a > 1e-12 {
        (i_syn / h_u_given_a).clamp(0.0, 1.0)
    } else {
        0.0
    };

    DecomposedSlice {
        s_aa,
        s_codon,
        delta_s_syn,
        i_aa: i_aa.max(0.0),
        i_syn,
        rho_syn,
    }
}

/// Unified CODEXA v0.2 per-family reversible `LG-MG-Flux` codon evolutionary model.
#[derive(Clone, Debug)]
pub struct FamilyCodonModel {
    pub params: CtmcParams,
    pub syn_mode: SynMode,
    pub n_sense: usize,
    pub sense_to_aa: Vec<u8>,
    pub ctmc: ReversibleCtmc,
    pub g_cf3x4: [[f64; 4]; 3],
    pub pi_cf: Vec<f64>,
    pub phi: Vec<f64>,
    pub h_u_given_a: f64,
    pub t_min: f64,
    pub t_max: f64,
    pub log_t_min: f64,
    pub log_t_max: f64,
    pub cache: Vec<CachedTimeSlice>,
}

impl FamilyCodonModel {
    /// Builds the exact reversible `LG-MG-Flux` codon CTMC with kappa-normalized MNM kernel
    /// (`mu_ti = 3*kappa/(kappa+2)`, `mu_tv = 3/(kappa+2)`), returning `(ctmc, f_ns)` where
    /// `f_ns = tau_AA / t_codon` is the exact linear AA-time conversion factor.
    pub fn build_lg_mg_flux_ctmc(
        gcode: &GeneticCode,
        kappa: f64,
        omega: f64,
        eps2: f64,
        eps3: f64,
        pi_codon: &[f64],
    ) -> (ReversibleCtmc, f64) {
        let (aa_pi, f_obs) = codon_pi_marginals(pi_codon, gcode);
        let (g_cf3x4, pi_cf) = solve_cf3x4_with_latent(&f_obs, gcode);
        Self::build_lg_mg_flux_ctmc_from_parts(
            gcode, kappa, omega, eps2, eps3, &g_cf3x4, &pi_cf, pi_codon, &aa_pi,
        )
    }

    /// Builds the exact reversible `LG-MG-Flux` codon CTMC from precomputed CF3x4 latent
    /// mutational parameters `g_cf3x4`, `pi_cf`, stationary codon distribution `pi_codon`,
    /// and amino-acid equilibrium `aa_pi`.
    #[allow(clippy::too_many_arguments)]
    pub fn build_lg_mg_flux_ctmc_from_parts(
        gcode: &GeneticCode,
        kappa: f64,
        omega: f64,
        eps2: f64,
        eps3: f64,
        g_cf3x4: &[[f64; 4]; 3],
        pi_cf: &[f64],
        pi_codon: &[f64],
        aa_pi: &[f64; NUM_AA],
    ) -> (ReversibleCtmc, f64) {
        let n_s = gcode.n_sense;
        assert_eq!(pi_codon.len(), n_s);
        assert_eq!(pi_cf.len(), n_s);

        let pi_sum: f64 = pi_codon.iter().map(|&x| x.max(1e-12)).sum();
        let pi: Vec<f64> = pi_codon.iter().map(|&x| x.max(1e-12) / pi_sum).collect();

        let aa_sum: f64 = aa_pi.iter().map(|&x| x.max(1e-12)).sum();
        let mut aa_norm = [0.0f64; NUM_AA];
        for a in 0..NUM_AA {
            aa_norm[a] = aa_pi[a].max(1e-12) / aa_sum;
        }

        let kappa = kappa.max(1e-3);
        let omega = omega.max(1e-4);
        let eps2 = eps2.max(1e-8);
        let eps3 = eps3.max(1e-9);

        let mu_ti = 3.0 * kappa / (kappa + 2.0);
        let mu_tv = 3.0 / (kappa + 2.0);
        let eps_arr = [0.0f64, 1.0, eps2, eps3];

        let mut c_bases = Vec::with_capacity(n_s);
        for &c64 in &gcode.sense_to_codon64 {
            c_bases.push([
                ((c64 >> 4) & 3) as usize,
                ((c64 >> 2) & 3) as usize,
                (c64 & 3) as usize,
            ]);
        }

        // Step 1: Neutral MG94+MNM mutational rate Q_mut and symmetric flux F_mut.
        let mut q_mut = vec![0.0f64; n_s * n_s];
        let mut f_mut = vec![0.0f64; n_s * n_s];
        let mut j_mut = [0.0f64; NUM_AA * NUM_AA];
        let mut r_mut_ns = 0.0f64;

        for u in 0..n_s {
            let bu = c_bases[u];
            let a = gcode.sense_to_aa[u] as usize;
            for v in (u + 1)..n_s {
                let bv = c_bases[v];
                let b = gcode.sense_to_aa[v] as usize;
                let mut dh = 0usize;
                let mut m_factor = 1.0f64;
                let mut f_v_prod = 1.0f64;
                let mut f_u_prod = 1.0f64;
                for p in 0..3 {
                    if bu[p] != bv[p] {
                        dh += 1;
                        m_factor *= if is_transition_idx(bu[p], bv[p]) {
                            mu_ti
                        } else {
                            mu_tv
                        };
                        f_v_prod *= g_cf3x4[p][bv[p]];
                        f_u_prod *= g_cf3x4[p][bu[p]];
                    }
                }
                let m_uv = eps_arr[dh] * m_factor;
                let quv = m_uv * f_v_prod;
                let qvu = m_uv * f_u_prod;
                q_mut[u * n_s + v] = quv;
                q_mut[v * n_s + u] = qvu;

                let flux = 0.5 * (pi_cf[u] * quv + pi_cf[v] * qvu);
                f_mut[u * n_s + v] = flux;
                f_mut[v * n_s + u] = flux;
                if a != b {
                    j_mut[a * NUM_AA + b] += flux;
                    j_mut[b * NUM_AA + a] += flux;
                    r_mut_ns += 2.0 * flux;
                }
            }
        }

        // Step 2: Target LG amino-acid flux F_LG_aa[a, b] = aa_norm[a] * R_LG[a, b] * aa_norm[b].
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
        let ns_scale = omega * (r_mut_ns / r_lg_tot.max(1e-300));

        // Step 3: Exact symmetric codon flux matrix F_raw[u, v] = pi_u Q_uv = F_raw[v, u].
        let mut f_raw = vec![0.0f64; n_s * n_s];
        let mut r_s_raw = 0.0f64;
        let mut r_ns_raw = 0.0f64;
        for u in 0..n_s {
            let a = gcode.sense_to_aa[u] as usize;
            for v in (u + 1)..n_s {
                let b = gcode.sense_to_aa[v] as usize;
                let flux = if a == b {
                    let s = 0.5 * (pi[u] * q_mut[u * n_s + v] + pi[v] * q_mut[v * n_s + u]);
                    r_s_raw += 2.0 * s;
                    s
                } else {
                    let w_path = f_mut[u * n_s + v] / j_mut[a * NUM_AA + b].max(1e-300);
                    let ns = ns_scale * f_lg_aa[a * NUM_AA + b] * w_path;
                    r_ns_raw += 2.0 * ns;
                    ns
                };
                f_raw[u * n_s + v] = flux;
                f_raw[v * n_s + u] = flux;
            }
        }

        let total_rate = (r_s_raw + r_ns_raw).max(1e-300);
        let f_ns = r_ns_raw / total_rate;
        let ctmc = ReversibleCtmc::from_symmetric_flux(&f_raw, &pi, n_s);
        (ctmc, f_ns)
    }

    /// Internal shared constructor building the exact CTMC and dynamic 48-point cache.
    #[allow(clippy::too_many_arguments)]
    fn from_parts(
        gcode: &GeneticCode,
        kappa: f64,
        omega: f64,
        eps2: f64,
        eps3: f64,
        pi_nt_pos: [[f64; 4]; 3],
        g_cf3x4: [[f64; 4]; 3],
        pi_cf: Vec<f64>,
        pi_codon: Vec<f64>,
        phi: Vec<f64>,
        pi_aa: [f64; NUM_AA],
        syn_mode: SynMode,
    ) -> Self {
        let n_s = gcode.n_sense;
        let (ctmc, f_ns) = Self::build_lg_mg_flux_ctmc_from_parts(
            gcode, kappa, omega, eps2, eps3, &g_cf3x4, &pi_cf, &pi_codon, &pi_aa,
        );

        // Exact within-box conditional entropy H(U | A) = -sum_u pi_u ln(phi_u).
        let mut h_u_given_a = 0.0f64;
        for u in 0..n_s {
            h_u_given_a -= ctmc.pi[u] * phi[u].max(1e-300).ln();
        }
        let h_u_given_a = h_u_given_a.max(0.0);

        let t_min = CACHE_T_MIN;
        let t_max = (5.0 / f_ns.max(0.05)).min(40.0);
        let log_t_min = t_min.ln();
        let log_t_max = t_max.ln();

        // Build dynamic 48-point log-spaced cache over [t_min, t_max].
        let mut cache = Vec::with_capacity(CACHE_POINTS);
        for k in 0..CACHE_POINTS {
            let frac = k as f64 / (CACHE_POINTS - 1) as f64;
            let t = (log_t_min + frac * (log_t_max - log_t_min)).exp();
            let p_cond = ctmc.transition_probs(t);
            let dec = decompose_joint(&p_cond, &ctmc.pi, &pi_aa, &gcode.sense_to_aa, h_u_given_a);

            let w_slice = match syn_mode {
                SynMode::Unified => dec.rho_syn,
                SynMode::AaOnly => 0.0,
                SynMode::Fixed => 1.0,
            };
            let mut s_codon_gated = vec![0.0f64; n_s * n_s];
            for u in 0..n_s {
                let a = gcode.sense_to_aa[u] as usize;
                let row = u * n_s;
                for v in 0..n_s {
                    let b = gcode.sense_to_aa[v] as usize;
                    let ds_w = log_mix_syn(w_slice, dec.delta_s_syn[row + v]);
                    s_codon_gated[row + v] = dec.s_aa[a * NUM_AA + b] + ds_w;
                }
            }

            cache.push(CachedTimeSlice {
                t,
                tau_aa: t * f_ns,
                rho_syn: dec.rho_syn,
                i_aa: dec.i_aa,
                i_syn: dec.i_syn,
                s_aa: dec.s_aa,
                s_codon_raw: dec.s_codon,
                delta_s_syn: dec.delta_s_syn,
                s_codon_gated,
            });
        }

        let params = CtmcParams {
            table_id: gcode.id,
            kappa,
            omega,
            eps2,
            eps3,
            f_ns,
            pi_codon: ctmc.pi.clone(),
            pi_aa,
            pi_nt_pos,
        };

        Self {
            params,
            syn_mode,
            n_sense: n_s,
            sense_to_aa: gcode.sense_to_aa.clone(),
            ctmc,
            g_cf3x4,
            pi_cf,
            phi,
            h_u_given_a,
            t_min,
            t_max,
            log_t_min,
            log_t_max,
            cache,
        }
    }

    /// Fast non-circular constructor for Stage 2 Discovery (`coding_contrast.rs`, Patch U3).
    /// Parameterizes the model using the table hyperprior `(kappa0, omega0, eps2, eps3)`,
    /// optional empirical locus nucleotide composition `pi_nt_locus`, and `LG_PI`.
    pub fn from_table_prior(gcode: &GeneticCode, pi_nt_locus: Option<[f64; 4]>) -> Self {
        let hp = table_hyperprior(gcode.id);
        Self::from_table_prior_with_omega(gcode, pi_nt_locus, hp.omega0)
    }

    /// Variant of `from_table_prior` allowing an explicit `omega` (e.g., `omega = 1.0` for
    /// the second component of the Stage-2.3 coding-vs-UTR mixture, RT-05/Patch U3).
    pub fn from_table_prior_with_omega(
        gcode: &GeneticCode,
        pi_nt_locus: Option<[f64; 4]>,
        omega: f64,
    ) -> Self {
        let hp = table_hyperprior(gcode.id);
        let base_nt = match pi_nt_locus {
            Some(p) => {
                let mut out = [0.25f64; 4];
                let mut s = 0.0f64;
                for b in 0..4 {
                    let v = if p[b].is_finite() { p[b].max(1e-3) } else { 0.25 };
                    out[b] = v;
                    s += v;
                }
                for b in 0..4 {
                    out[b] /= s.max(1e-300);
                }
                out
            }
            None => [0.25f64; 4],
        };
        let f_obs = [base_nt; 3];
        let lg_sum: f64 = LG_PI.iter().sum();
        let mut pi_aa = [0.0f64; NUM_AA];
        for a in 0..NUM_AA {
            pi_aa[a] = LG_PI[a] / lg_sum;
        }
        let (g_cf3x4, pi_cf) = solve_cf3x4_with_latent(&f_obs, gcode);
        let (pi_codon, phi) = factorize_codon_pi(&pi_aa, &pi_cf, gcode);

        Self::from_parts(
            gcode,
            hp.kappa0,
            omega.clamp(0.005, 5.0),
            hp.eps2,
            hp.eps3,
            f_obs,
            g_cf3x4,
            pi_cf,
            pi_codon,
            phi,
            pi_aa,
            SynMode::Unified,
        )
    }

    /// Stage 3.0 universal family fit: estimates empirical CF3x4 stationary frequencies
    /// from `codon_seqs`, fits `(kappa, omega)` via Empirical Bayes MAP from `mst_pairs`
    /// (unless `fixed_override` is supplied or `mst_pairs` is small), builds the exact
    /// `LG-MG-Flux` CTMC, and populates the 48-point log-spaced cache.
    pub fn fit_family(
        gcode: &GeneticCode,
        codon_seqs: &[&[CodonSpan]],
        mst_pairs: &[(u8, u8)],
        syn_mode: SynMode,
        fixed_override: Option<(f64, f64, f64, f64)>,
    ) -> Self {
        let grouped = if mst_pairs.is_empty() {
            Vec::new()
        } else {
            vec![mst_pairs.to_vec()]
        };
        Self::fit_family_grouped(gcode, codon_seqs, &grouped, syn_mode, fixed_override)
    }

    /// Stage 3.0 per-MST-branch family fit preserving branch-length heterogeneity across
    /// distinct MST edges in `estimate_family_kappa_omega_grouped`.
    pub fn fit_family_grouped(
        gcode: &GeneticCode,
        codon_seqs: &[&[CodonSpan]],
        mst_branch_pairs: &[Vec<(u8, u8)>],
        syn_mode: SynMode,
        fixed_override: Option<(f64, f64, f64, f64)>,
    ) -> Self {
        let hp = table_hyperprior(gcode.id);
        let (pi_codon, pi_aa, f_obs, g_cf3x4, pi_cf) = compute_family_stationary(gcode, codon_seqs);
        let (_, phi) = factorize_codon_pi(&pi_aa, &pi_cf, gcode);

        let (kappa, omega, eps2, eps3) = if let Some((k, w, e2, e3)) = fixed_override {
            (
                k.clamp(0.5, 45.0),
                w.clamp(0.005, 5.0),
                e2.clamp(1e-6, 0.5),
                e3.clamp(1e-7, 0.2),
            )
        } else {
            let n_s = gcode.n_sense;
            let mut branch_counts: Vec<Vec<(u8, u8, u32)>> = Vec::with_capacity(mst_branch_pairs.len());
            let mut total_valid = 0usize;
            for edge_pairs in mst_branch_pairs {
                if edge_pairs.is_empty() {
                    continue;
                }
                let mut dense = vec![0u32; n_s * n_s];
                let mut edge_valid = 0usize;
                for &(u_raw, v_raw) in edge_pairs {
                    let u = u_raw as usize;
                    let v = v_raw as usize;
                    if u < n_s && v < n_s {
                        let (a, b) = if u <= v { (u, v) } else { (v, u) };
                        dense[a * n_s + b] = dense[a * n_s + b].saturating_add(1);
                        edge_valid += 1;
                    }
                }
                if edge_valid >= 6 {
                    let mut counts = Vec::new();
                    for u in 0..n_s {
                        for v in u..n_s {
                            let c = dense[u * n_s + v];
                            if c > 0 {
                                counts.push((u as u8, v as u8, c));
                            }
                        }
                    }
                    total_valid += edge_valid;
                    branch_counts.push(counts);
                }
            }
            if total_valid < 10 || branch_counts.is_empty() {
                (hp.kappa0, hp.omega0, hp.eps2, hp.eps3)
            } else {
                let (k_hat, w_hat) = estimate_family_kappa_omega_grouped(
                    gcode,
                    &branch_counts,
                    &f_obs,
                    &g_cf3x4,
                    &pi_cf,
                    &pi_codon,
                    &pi_aa,
                    &hp,
                );
                (k_hat, w_hat, hp.eps2, hp.eps3)
            }
        };

        Self::from_parts(
            gcode, kappa, omega, eps2, eps3, f_obs, g_cf3x4, pi_cf, pi_codon, phi, pi_aa, syn_mode,
        )
    }

    /// Returns the family-equilibrium 20x20 LG CTMC (`Q^{LG(pi_aa)}`) matching this codon
    /// model's instantaneous AA generator (`Theorem 1.2`, `RT-06`/`RT-07`).
    pub fn family_aa_ctmc(&self) -> ReversibleCtmc {
        build_lg_ctmc_with_pi(&self.params.pi_aa)
    }

    #[inline]
    fn cache_bracket(&self, t: f64) -> (usize, usize, f64) {
        let lt = t.clamp(self.t_min, self.t_max).ln();
        let span = (self.log_t_max - self.log_t_min).max(1e-12);
        let pos = ((lt - self.log_t_min) / span) * (CACHE_POINTS - 1) as f64;
        let i0 = (pos.floor() as usize).min(CACHE_POINTS - 1);
        let i1 = (i0 + 1).min(CACHE_POINTS - 1);
        let alpha = (pos - i0 as f64).clamp(0.0, 1.0);
        (i0, i1, alpha)
    }

    /// Interpolated normalized synonymous predictability `rho_syn(t) = I(U;V|A,B,t)/H(U|A)`.
    pub fn rho_syn_at(&self, t: f64) -> f64 {
        let (i0, i1, a) = self.cache_bracket(t);
        (1.0 - a) * self.cache[i0].rho_syn + a * self.cache[i1].rho_syn
    }

    /// Interpolated induced 20x20 AA natural-log-odds matrix at codon time `t`.
    pub fn s_aa_at(&self, t: f64) -> [f32; NUM_AA * NUM_AA] {
        let (i0, i1, a) = self.cache_bracket(t);
        let b = 1.0 - a;
        let m0 = &self.cache[i0].s_aa;
        let m1 = &self.cache[i1].s_aa;
        let mut out = [0.0f32; NUM_AA * NUM_AA];
        for k in 0..(NUM_AA * NUM_AA) {
            out[k] = (b * m0[k] + a * m1[k]) as f32;
        }
        out
    }

    /// Exact pairwise codon-time MLE `t_hat` and observed Fisher information via coarse
    /// 14-point grid bracketing + safeguarded analytical Newton-Raphson using exact
    /// `(P(t), P'(t), P''(t))` spectral derivatives (guarded against flat/zero Fisher info, RT-15).
    pub fn estimate_pair_distance(
        &self,
        obs_pairs: &[(CodonObs, CodonObs)],
        gcode: &GeneticCode,
    ) -> PairDistanceEstimate {
        let n_s = self.n_sense;
        let mut dense_exact = vec![0u32; n_s * n_s];
        let mut ambig_weights: Vec<(Vec<f64>, f64)> = Vec::new();
        let mut n_pairs = 0usize;

        let sp = &self.ctmc.sqrt_pi;
        let u_vecs = &self.ctmc.eigvecs;
        let evals = &self.ctmc.eigvals;

        for &(ox, oy) in obs_pairs {
            match (ox, oy) {
                (CodonObs::Unknown, _) | (_, CodonObs::Unknown) => continue,
                (CodonObs::Exact(u), CodonObs::Exact(v)) => {
                    let ui = u as usize;
                    let vi = v as usize;
                    if ui < n_s && vi < n_s {
                        let (a, b) = if ui <= vi { (ui, vi) } else { (vi, ui) };
                        dense_exact[a * n_s + b] = dense_exact[a * n_s + b].saturating_add(1);
                        n_pairs += 1;
                    }
                }
                _ => {
                    let mut lx = [0.0f64; 64];
                    let mut ly = [0.0f64; 64];
                    if !obs_likelihood_vec(ox, gcode, &mut lx)
                        || !obs_likelihood_vec(oy, gcode, &mut ly)
                    {
                        continue;
                    }
                    // Exact factored spectral weights:
                    // P(obs_x, obs_y | t) = sum_k alpha_x[k] * alpha_y[k] * exp(t * lam_k)
                    let mut ax = vec![0.0f64; n_s];
                    let mut ay = vec![0.0f64; n_s];
                    for u in 0..n_s {
                        if lx[u] > 0.0 {
                            let w = lx[u] * sp[u];
                            let row = &u_vecs[u * n_s..(u + 1) * n_s];
                            for k in 0..n_s {
                                ax[k] += w * row[k];
                            }
                        }
                        if ly[u] > 0.0 {
                            let w = ly[u] * sp[u];
                            let row = &u_vecs[u * n_s..(u + 1) * n_s];
                            for k in 0..n_s {
                                ay[k] += w * row[k];
                            }
                        }
                    }
                    let mut wk = vec![0.0f64; n_s];
                    for k in 0..n_s {
                        wk[k] = ax[k] * ay[k];
                    }
                    ambig_weights.push((wk, 1.0));
                    n_pairs += 1;
                }
            }
        }

        if n_pairs == 0 {
            let t_fb = (1.0 / self.params.f_ns.max(0.1)).clamp(self.t_min, self.t_max);
            return PairDistanceEstimate {
                t_hat: t_fb,
                tau_aa: t_fb * self.params.f_ns,
                fisher_info: 0.0,
                log_lik: 0.0,
                n_pairs: 0,
            };
        }

        // Assemble unified spectral weight rows (W_m[0..n_s], count_m).
        let mut exact_entries: Vec<(usize, usize, f64)> = Vec::new();
        for u in 0..n_s {
            for v in u..n_s {
                let c = dense_exact[u * n_s + v];
                if c > 0 {
                    exact_entries.push((u, v, c as f64));
                }
            }
        }
        let m_tot = exact_entries.len() + ambig_weights.len();
        let mut w_mat = vec![0.0f64; m_tot * n_s];
        let mut c_vec = Vec::with_capacity(m_tot);

        for (mi, &(u, v, c)) in exact_entries.iter().enumerate() {
            let sp_uv = sp[u] * sp[v];
            let row_u = &u_vecs[u * n_s..(u + 1) * n_s];
            let row_v = &u_vecs[v * n_s..(v + 1) * n_s];
            let w_row = &mut w_mat[mi * n_s..(mi + 1) * n_s];
            for k in 0..n_s {
                w_row[k] = row_u[k] * row_v[k] * sp_uv;
            }
            c_vec.push(c);
        }
        let base_idx = exact_entries.len();
        for (ai, (wk, c)) in ambig_weights.iter().enumerate() {
            w_mat[(base_idx + ai) * n_s..(base_idx + ai + 1) * n_s].copy_from_slice(wk);
            c_vec.push(*c);
        }

        // Coarse 14-point log-spaced bracket on [t_min, t_max].
        const N_GRID: usize = 14;
        let mut t_grid = [0.0f64; N_GRID];
        let mut best_g = 0usize;
        let mut best_ll = f64::NEG_INFINITY;
        let mut e_lam = vec![0.0f64; n_s];

        for g in 0..N_GRID {
            let frac = g as f64 / (N_GRID - 1) as f64;
            let tg = (self.log_t_min + frac * (self.log_t_max - self.log_t_min)).exp();
            t_grid[g] = tg;
            for k in 0..n_s {
                e_lam[k] = (tg * evals[k]).exp();
            }
            let mut ll = 0.0f64;
            for mi in 0..m_tot {
                let w_row = &w_mat[mi * n_s..(mi + 1) * n_s];
                let mut p = 0.0f64;
                for k in 0..n_s {
                    p += w_row[k] * e_lam[k];
                }
                ll += c_vec[mi] * p.max(1e-300).ln();
            }
            if ll > best_ll {
                best_ll = ll;
                best_g = g;
            }
        }

        let mut t_cur = t_grid[best_g];
        let mut lo = if best_g > 0 {
            t_grid[best_g - 1]
        } else {
            self.t_min
        };
        let mut hi = if best_g + 1 < N_GRID {
            t_grid[best_g + 1]
        } else {
            self.t_max
        };

        let mut lam_e = vec![0.0f64; n_s];
        let mut lam2_e = vec![0.0f64; n_s];

        // Safeguarded analytical Newton-Raphson (up to 10 iterations).
        for _ in 0..10 {
            for k in 0..n_s {
                let lam = evals[k];
                let e = (t_cur * lam).exp();
                e_lam[k] = e;
                lam_e[k] = lam * e;
                lam2_e[k] = lam * lam * e;
            }
            let mut g1 = 0.0f64;
            let mut g2 = 0.0f64;
            for mi in 0..m_tot {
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
                g1 += c_vec[mi] * ratio;
                g2 += c_vec[mi] * (d2p / p_safe - ratio * ratio);
            }

            if g1.abs() < 1e-9 {
                break;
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
            let step = (t_new - t_cur).abs();
            t_cur = t_new.clamp(self.t_min, self.t_max);
            if step < 1e-6 * t_cur.max(1.0) {
                break;
            }
        }

        // Final exact log-likelihood and analytical 1st/2nd derivatives at t_cur.
        for k in 0..n_s {
            let lam = evals[k];
            let e = (t_cur * lam).exp();
            e_lam[k] = e;
            lam_e[k] = lam * e;
            lam2_e[k] = lam * lam * e;
        }
        let mut final_ll = 0.0f64;
        let mut final_g1 = 0.0f64;
        let mut final_g2 = 0.0f64;
        for mi in 0..m_tot {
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
            final_ll += c_vec[mi] * p_safe.ln();
            final_g1 += c_vec[mi] * ratio;
            final_g2 += c_vec[mi] * (d2p / p_safe - ratio * ratio);
        }

        // Observed Fisher information with lower-boundary identical-sequence fallback
        // and RT-15 flat/zero Fisher guard.
        let mut fisher_info = -final_g2;
        if (!fisher_info.is_finite() || fisher_info <= 1e-9)
            && t_cur <= self.t_min * 1.05
            && final_g1 < -1e-6
        {
            // Near-identical sequences hit lower boundary t_min where observed -ell'' is negative
            // because the unconstrained MLE lies at t -> 0; compute exact expected Fisher info at t_cur.
            let (p_mat, dp_mat, _) = self.ctmc.transition_probs_and_derivs(t_cur);
            let mut i_exp_per_site = 0.0f64;
            for u in 0..n_s {
                let piu = self.ctmc.pi[u];
                let row = u * n_s;
                for v in 0..n_s {
                    let puv = p_mat[row + v].max(1e-300);
                    let dpuv = dp_mat[row + v];
                    i_exp_per_site += piu * (dpuv * dpuv) / puv;
                }
            }
            fisher_info = (n_pairs as f64) * i_exp_per_site;
        }
        if !fisher_info.is_finite() || fisher_info <= 1e-9 {
            fisher_info = 0.0;
        }

        PairDistanceEstimate {
            t_hat: t_cur,
            tau_aa: t_cur * self.params.f_ns,
            fisher_info,
            log_lik: final_ll,
            n_pairs,
        }
    }

    /// Builds the exact calibrated pairwise scoring matrix at `dist`, applying:
    /// 1. Exact closed-form m-geodesic synonymous-saturation mixture (`w_sat`);
    /// 2. Sequence-specific Schur-Newton Sinkhorn compositional adjustment (`RT-04`)
    ///    whenever `D_JS(pi_x || pi) + D_JS(pi_y || pi) > 0.01`;
    /// 3. Exact null calibration at `beta = 1.0` (and full-codon Karlin-Altschul offset
    ///    `c_cod` if `beta != 1.0`, Patch U2).
    pub fn pair_score_matrix(
        &self,
        pi_x: &[f64],
        pi_y: &[f64],
        dist: &PairDistanceEstimate,
        beta: f64,
    ) -> PairScoreMatrix {
        let n_s = self.n_sense;
        let t_hat = dist.t_hat.clamp(self.t_min, self.t_max);
        let p_cond = self.ctmc.transition_probs(t_hat);
        let dec = decompose_joint(
            &p_cond,
            &self.ctmc.pi,
            &self.params.pi_aa,
            &self.sense_to_aa,
            self.h_u_given_a,
        );

        let w_sat = match self.syn_mode {
            SynMode::Unified => {
                let sigma2 = dist.sigma_log_t_sq();
                (dec.rho_syn / (1.0 + sigma2)).clamp(0.0, 1.0)
            }
            SynMode::AaOnly => 0.0,
            SynMode::Fixed => 1.0,
        };

        // Closed-form m-geodesic mixture preserving exact AA and single-codon marginals.
        let mut s_mix = vec![0.0f64; n_s * n_s];
        let mut r_mix = vec![0.0f64; n_s * n_s];
        let mut p_mix = vec![0.0f64; n_s * n_s];
        for u in 0..n_s {
            let a = self.sense_to_aa[u] as usize;
            let piu = self.ctmc.pi[u];
            let row = u * n_s;
            for v in 0..n_s {
                let b = self.sense_to_aa[v] as usize;
                let ds_w = log_mix_syn(w_sat, dec.delta_s_syn[row + v]);
                let suv = dec.s_aa[a * NUM_AA + b] + ds_w;
                let ruv = suv.exp();
                s_mix[row + v] = suv;
                r_mix[row + v] = ruv;
                p_mix[row + v] = (piu * self.ctmc.pi[v] * ruv).max(1e-300);
            }
        }

        let valid_x = pi_x.len() == n_s && pi_x.iter().copied().sum::<f64>() > 0.0;
        let valid_y = pi_y.len() == n_s && pi_y.iter().copied().sum::<f64>() > 0.0;

        let js_sum = if valid_x && valid_y {
            jensen_shannon_divergence(pi_x, &self.ctmc.pi)
                + jensen_shannon_divergence(pi_y, &self.ctmc.pi)
        } else {
            0.0
        };

        let (eff_px, eff_py, p_xy, s_xy, r_xy, sinkhorn_applied) =
            if valid_x && valid_y && js_sum > SINKHORN_JS_THRESHOLD {
                let adj = sinkhorn_adjust_pair(&p_mix, pi_x, pi_y);
                (
                    adj.p_x,
                    adj.p_y,
                    adj.p_joint,
                    adj.log_odds,
                    adj.likelihood_ratio,
                    true,
                )
            } else {
                // Keep exact family marginals matching r_mix so sum_u eff_px[u] r_xy[u,v] == 1.0 identically.
                (
                    self.ctmc.pi.clone(),
                    self.ctmc.pi.clone(),
                    p_mix,
                    s_mix,
                    r_mix,
                    false,
                )
            };

        let beta_eff = if beta.is_finite() && beta > 0.0 {
            beta
        } else {
            1.0
        };

        // Full-codon Karlin-Altschul offset only when beta != 1.0 (zero at default beta == 1.0).
        let c_cod = if (beta_eff - 1.0).abs() > 1e-12 {
            let mut z_sum = 0.0f64;
            for u in 0..n_s {
                let pxu = eff_px[u];
                let row = u * n_s;
                for v in 0..n_s {
                    z_sum += pxu * eff_py[v] * (beta_eff * s_xy[row + v]).exp();
                }
            }
            z_sum.max(1e-300).ln()
        } else {
            0.0
        };

        let mut s_exact = vec![0.0f32; n_s * n_s];
        for k in 0..(n_s * n_s) {
            s_exact[k] = (beta_eff * s_xy[k] - c_cod) as f32;
        }

        // Compute induced 20x20 AA fallback log-odds consistent with (p_xy, eff_px, eff_py).
        let mut p_aa_xy = [0.0f64; NUM_AA * NUM_AA];
        let mut pi_x_aa = [0.0f64; NUM_AA];
        let mut pi_y_aa = [0.0f64; NUM_AA];
        for u in 0..n_s {
            let a = self.sense_to_aa[u] as usize;
            pi_x_aa[a] += eff_px[u];
            pi_y_aa[a] += eff_py[u];
            let row = u * n_s;
            for v in 0..n_s {
                let b = self.sense_to_aa[v] as usize;
                p_aa_xy[a * NUM_AA + b] += p_xy[row + v];
            }
        }
        let mut s_aa_f64 = [0.0f64; NUM_AA * NUM_AA];
        for a in 0..NUM_AA {
            for b in 0..NUM_AA {
                let denom = (pi_x_aa[a] * pi_y_aa[b]).max(1e-300);
                s_aa_f64[a * NUM_AA + b] = (p_aa_xy[a * NUM_AA + b].max(1e-300) / denom).ln();
            }
        }
        let c_aa = if (beta_eff - 1.0).abs() > 1e-12 {
            let mut z_sum = 0.0f64;
            for a in 0..NUM_AA {
                for b in 0..NUM_AA {
                    z_sum += pi_x_aa[a] * pi_y_aa[b] * (beta_eff * s_aa_f64[a * NUM_AA + b]).exp();
                }
            }
            z_sum.max(1e-300).ln()
        } else {
            0.0
        };
        let mut s_aa_fallback = [0.0f32; 400];
        for k in 0..400 {
            s_aa_fallback[k] = (beta_eff * s_aa_f64[k] - c_aa) as f32;
        }

        PairScoreMatrix {
            n_sense: n_s,
            t_hat,
            tau_aa: t_hat * self.params.f_ns,
            fisher_info: dist.fisher_info,
            w_sat,
            beta: beta_eff,
            c_cod,
            pi_x: eff_px,
            pi_y: eff_py,
            s_exact,
            s_aa_fallback,
            r_exact: r_xy,
            sinkhorn_applied,
        }
    }
}
