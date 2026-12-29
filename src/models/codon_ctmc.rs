use crate::genetic_code::{codon64_bases, GeneticCode, NUM_AA};
use crate::models::linalg::ReversibleCtmc;
use crate::models::vtml_lg::{build_lg_ctmc, build_lg_seed_matrix, lg_exchangeability, LG_PI};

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

/// Complete Dual-Alphabet Evolutionary Model combining:
///  1. Exact 20x20 LG continuous-time reversible AA Markov model
///  2. Exact empirical-mechanistic 61x61 (or n_sense x n_sense) codon Markov model
///     incorporating LG exchangeabilities, ts/tv kappa=2.2, multi-nucleotide rates
///     eps2=0.035, eps3=0.004, and purifying selection omega=0.18
///  3. Precomputed 36-point log-spaced cache of AA log-odds and bounded orthogonal
///     conditional synonymous-ancestry delta scores Delta_S_syn(u, v | t)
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

        // Equilibrium codon frequencies: distribute each AA's LG equilibrium evenly
        // across its synonymous codons so sum_{u:aa(u)=a} pi_u == LG_PI[a] exactly.
        let mut codon_pi = vec![0.0f64; n_sense];
        for u in 0..n_sense {
            let aa = gcode.sense_to_aa[u] as usize;
            let n_syn = gcode.aa_to_senses[aa].len().max(1) as f64;
            codon_pi[u] = LG_PI[aa] / n_syn;
        }

        // Construct symmetric codon exchangeabilities R_uv.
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

        // Precompute logarithmic distance grid.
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

            // AA log-odds at distance t
            let aa_lo_vec = aa_ctmc.log_odds_matrix(t);
            let mut aa_lo_arr = [0.0f32; NUM_AA * NUM_AA];
            aa_lo_arr.copy_from_slice(&aa_lo_vec);
            aa_log_odds.push(aa_lo_arr);

            let aa_p_vec = aa_ctmc.transition_probs(t);
            let mut aa_p_arr = [0.0f64; NUM_AA * NUM_AA];
            aa_p_arr.copy_from_slice(&aa_p_vec);
            aa_p_grid.push(aa_p_arr);

            // Orthogonal conditional synonymous-ancestry delta at t_eff >= 0.16
            // Delta_S_syn(u, v | t) = ln [ (P_codon(v|u,t)/pi_v) / (P_aa_induced(b|a,t)/pi_b) ]
            let t_syn = t.max(0.16);
            let p_cod = codon_ctmc.transition_probs(t_syn);

            // Induced AA transition matrix from the codon model guarantees exact centering.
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
        // Strongest when codon ancestry is informative; fades smoothly past saturation.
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

        // Quick initial bracket from AA percent difference.
        let mut diff = 0usize;
        for &(x, y) in aa_pairs {
            if x != y {
                diff += 1;
            }
        }
        let p_diff = diff as f64 / aa_pairs.len() as f64;
        if p_diff < 0.005 {
            // Very closely related pair; check codon differences too.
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

        // Evaluate AA log-likelihood on compressed count table (max 400 bins -> instant!).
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

        // Coarse grid scan in log-space for AA distance.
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

        // Estimate codon distance using empirical codon difference + 1D ML refinement.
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
            // Empirical codon-distance approximation (fast, monotonic, avoids 61x61 eigensum per pair)
            let approx = (-(1.0 - cp * 1.03).max(0.03).ln()).clamp(0.04, 4.8);
            // Blend with AA-expected codon rate so saturated pairs stay well behaved.
            (0.65 * approx + 0.35 * (tau_aa * 1.9)).clamp(T_MIN, T_MAX)
        };

        (tau_aa, t_codon)
    }

    /// Computes a quick pairwise evolutionary distance using k-mer / identity heuristic when
    /// exact alignment pairs are not yet available.
    pub fn quick_aa_distance(seq_a: &[u8], seq_b: &[u8]) -> f64 {
        if seq_a.is_empty() || seq_b.is_empty() {
            return 3.0;
        }
        let k = if seq_a.len().min(seq_b.len()) >= 30 {
            3
        } else {
            2
        };
        let mut set_a = std::collections::HashSet::with_capacity(seq_a.len());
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
        // k-mer sharing ~ p^k => p_id ~ frac^(1/k)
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
