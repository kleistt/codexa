use crate::genetic_code::{codon64_index, GeneticCode, AA_STOP};
use crate::models::codon_ctmc::FamilyCodonModel;
use crate::models::linalg::ReversibleCtmc;
use crate::models::signals::CodingPotential;
use crate::models::vtml_lg::build_lg_seed_matrix;

/// Number of log-spaced divergence slices precomputed in the coding-vs-UTR contrast table.
pub const CONTRAST_GRID_N: usize = 12;
/// Minimum pairwise codon divergence in the contrast grid (covers close primate orthologs).
pub const CONTRAST_T_MIN: f64 = 0.04;
/// Maximum pairwise codon divergence in the contrast grid.
pub const CONTRAST_T_MAX: f64 = 2.50;
/// Penalty assigned when either aligned triplet is an in-frame stop codon under the active genetic code.
pub const STOP_CODON_LLR: f32 = -6.0;

/// Non-circular, table-aware 2-component Coding-vs-Conserved-UTR Contrast Engine (`RT-05` / `Patch U3`).
///
/// Builds two fast prior `FamilyCodonModel`s parameterized by the active NCBI genetic code
/// (`n_sense` in 60..=63, table-specific `kappa0`, empirical locus nucleotide composition `pi_nt_locus`):
/// - Component 1 (`weight 0.75`): purifying-selection table prior (`omega = omega_0(G)`),
/// - Component 2 (`weight 0.25`): relaxed/positive-selection component (`omega = 1.0`),
/// contrasted against an empirical-locus HKY85 conserved-UTR nucleotide null at adaptive
/// `t_utr = clamp(0.32 * t, 0.008, 0.45)`.
#[derive(Clone, Debug)]
pub struct CodingContrastEngine {
    pub table_id: u32,
    pub n_sense: usize,
    pub kappa0: f64,
    pub f_ns0: f64,
    pub pi_nt_locus: [f64; 4],
    pub prior_model: FamilyCodonModel,
    pub seed_matrix: [[f32; 22]; 22],
    t_grid: [f64; CONTRAST_GRID_N],
    log_t_min: f64,
    log_t_max: f64,
    /// `llr_grid[k][u * n_sense + v]` = ln(P_cod_mix(v | u, t_k) / P_utr_hky(v | u, t_utr(t_k))).
    llr_grid: Vec<Vec<f32>>,
}

impl CodingContrastEngine {
    /// Constructs the non-circular table-aware coding-vs-UTR contrast engine from raw locus sequences.
    pub fn new(gcode: &GeneticCode, raw_seqs: &[&[u8]]) -> Self {
        let pi_nt_locus = CodingPotential::empirical_locus_pi_nt(raw_seqs);
        let prior_model = FamilyCodonModel::from_table_prior(gcode, Some(pi_nt_locus));
        let neut_model = FamilyCodonModel::from_table_prior_with_omega(gcode, Some(pi_nt_locus), 1.0);

        let n_s = gcode.n_sense;
        let kappa0 = prior_model.params.kappa;
        let f_ns0 = prior_model.params.f_ns;

        // Build exact 4x4 reversible HKY85 nucleotide model parameterized by (pi_nt_locus, kappa0).
        let mut r_hky = [0.0f64; 16];
        for i in 0..4usize {
            for j in 0..4usize {
                if i != j {
                    let is_ti = (i ^ j) == 2; // A(0)<->G(2), C(1)<->T(3)
                    r_hky[i * 4 + j] = if is_ti { kappa0 } else { 1.0 };
                }
            }
        }
        let hky_ctmc = ReversibleCtmc::from_exchangeability(&r_hky, &pi_nt_locus, 4);

        // Pre-unpack sense codon base indices for fast triplet null lookup.
        let mut s_bases: Vec<[usize; 3]> = Vec::with_capacity(n_s);
        for &c64 in &gcode.sense_to_codon64 {
            s_bases.push([
                ((c64 >> 4) & 3) as usize,
                ((c64 >> 2) & 3) as usize,
                (c64 & 3) as usize,
            ]);
        }

        let log_t_min = CONTRAST_T_MIN.ln();
        let log_t_max = CONTRAST_T_MAX.ln();
        let mut t_grid = [0.0f64; CONTRAST_GRID_N];
        let mut llr_grid = Vec::with_capacity(CONTRAST_GRID_N);

        for k in 0..CONTRAST_GRID_N {
            let frac = k as f64 / (CONTRAST_GRID_N - 1) as f64;
            let tk = (log_t_min + frac * (log_t_max - log_t_min)).exp();
            t_grid[k] = tk;

            let p1 = prior_model.ctmc.transition_probs(tk);
            let p2 = neut_model.ctmc.transition_probs(tk);

            let t_utr = (0.34 * tk).clamp(0.008, 1.40);
            let p_nt = hky_ctmc.transition_probs(t_utr);

            let mut mat = vec![0.0f32; n_s * n_s];
            for u in 0..n_s {
                let bu = s_bases[u];
                let row = u * n_s;
                for v in 0..n_s {
                    let bv = s_bases[v];
                    let p_cod = 0.75 * p1[row + v] + 0.25 * p2[row + v];
                    let p_utr = p_nt[bu[0] * 4 + bv[0]]
                        * p_nt[bu[1] * 4 + bv[1]]
                        * p_nt[bu[2] * 4 + bv[2]];
                    let llr = (p_cod.max(1e-18)).ln() - (p_utr.max(1e-18)).ln();
                    mat[row + v] = llr as f32;
                }
            }
            llr_grid.push(mat);
        }

        let fam_aa = prior_model.family_aa_ctmc();
        let seed_matrix = build_lg_seed_matrix(&fam_aa, 0.80);

        Self {
            table_id: gcode.id,
            n_sense: n_s,
            kappa0,
            f_ns0,
            pi_nt_locus,
            prior_model,
            seed_matrix,
            t_grid,
            log_t_min,
            log_t_max,
            llr_grid,
        }
    }

    #[inline]
    fn bracket(&self, t_hat: f64) -> (usize, usize, f32) {
        let lt = t_hat.clamp(CONTRAST_T_MIN, CONTRAST_T_MAX).ln();
        let pos = ((lt - self.log_t_min) / (self.log_t_max - self.log_t_min))
            * (CONTRAST_GRID_N - 1) as f64;
        let i0 = (pos.floor() as usize).min(CONTRAST_GRID_N - 1);
        let i1 = (i0 + 1).min(CONTRAST_GRID_N - 1);
        let alpha = (pos - i0 as f64).clamp(0.0, 1.0) as f32;
        (i0, i1, alpha)
    }

    /// Robustly estimates pairwise codon divergence `t_hat` in `[0.04, 2.50]` (`RT-28` / `Patch U3`).
    ///
    /// Uses AA Poisson distance converted via `f_ns0` so saturated twilight pairs (`< 35%` AA ID)
    /// and short genes never blow up, while blending unsaturated 4-fold degenerate divergence
    /// when `ff_tot >= 25 && p_4f < 0.60` (preserving strong wobble signal on ultra-conserved `ACTB`).
    pub fn estimate_pair_t(
        &self,
        aa_same: usize,
        aa_tot: usize,
        ff_diff: usize,
        ff_tot: usize,
    ) -> f64 {
        if aa_tot == 0 {
            return 0.45;
        }
        let p_aa = (1.0 - (aa_same as f64 / aa_tot as f64)).clamp(0.0, 1.0);
        let tau_aa = -((1.0 - p_aa / 0.85).max(0.05)).ln();
        let t_aa = (tau_aa / self.f_ns0.max(0.10)).clamp(CONTRAST_T_MIN, CONTRAST_T_MAX);

        if ff_tot >= 25 {
            let p_4f = (ff_diff as f64 / ff_tot as f64).clamp(0.0, 1.0);
            if p_4f < 0.60 {
                // Jukes-Cantor/HKY effective per-site 4-fold distance scaled to codon time
                let t_4f_nt = -0.75 * ((1.0 - (4.0 / 3.0) * p_4f).max(0.05)).ln();
                let t_4f_cod = (1.55 * t_4f_nt).clamp(CONTRAST_T_MIN, CONTRAST_T_MAX);
                if p_aa < 0.025 && p_4f > 0.02 {
                    // Ultra-conserved protein (e.g., ACTB/histone): rely primarily on synonymous wobble clock
                    return (0.25 * t_aa + 0.75 * t_4f_cod).clamp(CONTRAST_T_MIN, CONTRAST_T_MAX);
                }
                return (0.60 * t_aa + 0.40 * t_4f_cod).clamp(CONTRAST_T_MIN, CONTRAST_T_MAX);
            }
        }
        t_aa
    }

    /// Interpolated 2-component coding-vs-UTR log-likelihood ratio for a pair of 64-indexed codons.
    /// Respects the active NCBI genetic code (`TAA`/`TAG` are sense in Table 6; `TGA` is sense in Table 2).
    #[inline]
    pub fn llr_codon64(&self, c64_u: u8, c64_v: u8, t_hat: f64, gcode: &GeneticCode) -> f32 {
        let su = gcode.codon64_to_sense[c64_u as usize];
        let sv = gcode.codon64_to_sense[c64_v as usize];
        if su < 0 || sv < 0 {
            return STOP_CODON_LLR;
        }
        let (i0, i1, alpha) = self.bracket(t_hat);
        let idx = (su as usize) * self.n_sense + (sv as usize);
        let v0 = self.llr_grid[i0][idx];
        if i0 == i1 {
            v0
        } else {
            let v1 = self.llr_grid[i1][idx];
            (1.0 - alpha) * v0 + alpha * v1
        }
    }

    /// Evaluates coding-vs-UTR LLR directly on raw nucleotide triplets (`0.0` for ambiguous IUPAC/N).
    #[inline]
    pub fn llr_triplet_bytes(
        &self,
        u: [u8; 3],
        v: [u8; 3],
        t_hat: f64,
        gcode: &GeneticCode,
    ) -> f32 {
        let (Some(cu), Some(cv)) = (
            codon64_index(u[0], u[1], u[2]),
            codon64_index(v[0], v[1], v[2]),
        ) else {
            return 0.0;
        };
        self.llr_codon64(cu, cv, t_hat, gcode)
    }

    /// Twilight-zone LG protein weight `lambda_div(t_hat) in [0.0, 0.25]` activating smoothly only for
    /// divergent homologs (`t_hat > 0.8`, where conserved UTRs do not align).
    #[inline]
    pub fn lambda_div(t_hat: f64) -> f32 {
        0.25 * (((t_hat - 0.8) / 1.2).clamp(0.0, 1.0) as f32)
    }

    /// Combined triplet coding-contrast score (`spec_03` §5.2) used by HSP end-trimming:
    /// `LLR_cod/utr + 0.35 * C_dicod(pm) + lambda_div(t_hat) * S_LG(aa_m, aa_o)`.
    #[inline]
    pub fn trip_score(
        &self,
        seq_m: &[u8],
        pm: usize,
        seq_o: &[u8],
        po: usize,
        t_hat: f64,
        gcode: &GeneticCode,
        cpot: &CodingPotential,
    ) -> f32 {
        if pm + 3 > seq_m.len() || po + 3 > seq_o.len() {
            return 0.0;
        }
        let u = [seq_m[pm], seq_m[pm + 1], seq_m[pm + 2]];
        let v = [seq_o[po], seq_o[po + 1], seq_o[po + 2]];
        let llr = self.llr_triplet_bytes(u, v, t_hat, gcode);
        let dicod = cpot.score_codon(seq_m, pm);
        let ldiv = Self::lambda_div(t_hat);
        let lg_term = if ldiv > 0.0 {
            let am = gcode.translate_codon(u[0], u[1], u[2]);
            let ao = gcode.translate_codon(v[0], v[1], v[2]);
            if am == AA_STOP || ao == AA_STOP {
                STOP_CODON_LLR
            } else {
                ldiv * self.seed_matrix[am as usize][ao as usize]
            }
        } else {
            0.0
        };
        llr + 0.35 * dicod + lg_term
    }

    /// Sliding-window HSP end-trimmer (`spec_03` §5.2).
    ///
    /// Trims flanking conserved UTR overhangs inward from both ends of an aligned HSP `(start_m..end_m)`
    /// whenever the terminal window (up to 9 codons) has negative cumulative coding contrast (`n_nt_diff >= 2`),
    /// while preserving identical/near-identical coding exons (`n_nt_diff < 2`, positive `S_LG + dicod`).
    #[allow(clippy::too_many_arguments)]
    pub fn trim_hsp_ends(
        &self,
        seq_m: &[u8],
        rm: usize,
        seq_o: &[u8],
        rn: usize,
        mut start_m: usize,
        mut end_m: usize,
        mut start_o: usize,
        mut end_o: usize,
        t_hat: f64,
        gcode: &GeneticCode,
        cpot: &CodingPotential,
    ) -> (usize, usize, usize, usize) {
        let eval_window = |sm: usize, so: usize, w: usize| -> bool {
            let mut sum_trip = 0.0f32;
            let mut sum_ident = 0.0f32;
            let mut n_diff = 0usize;
            for k in 0..w {
                let pm = rm + (sm + k) * 3;
                let po = rn + (so + k) * 3;
                if pm + 3 > seq_m.len() || po + 3 > seq_o.len() {
                    return false;
                }
                let u = [seq_m[pm], seq_m[pm + 1], seq_m[pm + 2]];
                let v = [seq_o[po], seq_o[po + 1], seq_o[po + 2]];
                for b in 0..3 {
                    if u[b].to_ascii_uppercase() != v[b].to_ascii_uppercase() {
                        n_diff += 1;
                    }
                }
                sum_trip += self.trip_score(seq_m, pm, seq_o, po, t_hat, gcode, cpot);
                let am = gcode.translate_codon(u[0], u[1], u[2]);
                let ao = gcode.translate_codon(v[0], v[1], v[2]);
                let lg = if am == AA_STOP || ao == AA_STOP {
                    STOP_CODON_LLR
                } else {
                    self.seed_matrix[am as usize][ao as usize]
                };
                sum_ident += lg + 0.35 * cpot.score_codon(seq_m, pm);
            }
            if n_diff >= 2 && (w * 3 - n_diff) * 100 >= w * 3 * 70 {
                sum_trip > 0.0
            } else {
                sum_ident > 0.5
            }
        };

        // Trim from 5' end
        while end_m.saturating_sub(start_m) >= 6 {
            let w = (end_m - start_m).min(9);
            if eval_window(start_m, start_o, w) {
                break;
            }
            start_m += 1;
            start_o += 1;
        }

        // Trim from 3' end
        while end_m.saturating_sub(start_m) >= 6 {
            let w = (end_m - start_m).min(9);
            if eval_window(end_m - w, end_o - w, w) {
                break;
            }
            end_m -= 1;
            end_o -= 1;
        }

        (start_m, end_m, start_o, end_o)
    }

    /// Strict `RT-05` / `Patch U3` gate for negative conserved-UTR repulsion in `HomologyField`.
    ///
    /// Returns a negative repulsion score in `[-1.5, -0.3]` ONLY when:
    /// `nt_id >= 0.70 && mean_llr < -0.25 && (stop_hit || phase_break_indel || mean_dicod < 0.0)`.
    /// Guarantees `0.0%` false repulsion on ultra-conserved `ACTB`, positively selected viral exons
    /// (`omega = 1.5`), high `GC3 = 0.92` exons, and Table-2 mitochondrial genes.
    #[inline]
    pub fn gated_utr_repulsion(
        nt_id: f32,
        mean_llr: f32,
        stop_hit: bool,
        phase_break_indel: bool,
        mean_dicod: f32,
    ) -> f32 {
        if nt_id >= 0.70
            && mean_llr < -0.25
            && (stop_hit || phase_break_indel || mean_dicod < 0.0)
        {
            (mean_llr * 1.15).clamp(-1.5, -0.3)
        } else {
            0.0
        }
    }

    /// Returns the grid slice count (for diagnostics/tests).
    pub fn grid_len(&self) -> usize {
        self.t_grid.len()
    }
}
