//! 5-State Double-Affine Structure-Modulated Pair-HMM Forward-Backward Engine.
//!
//! Includes:
//! - CODEXA v0.2 compact `u16`-quantized SoA CSR posteriors (`SparsePostCsr`, 6 B/entry)
//! - Canonical `(len, canon_id)` pair orientation + exact CSR transpose (`RT-09`, `RT-11`, Patch U4)
//! - Repeat-safe soft-capped (`count <= 24`) anchor chaining & monotone connected corridor with
//!   terminal overhang bulges (`RT-15`, Patch U4)
//! - TKF distance-calibrated double-affine transitions with symmetric long-gap switch `gamma_l = delta_l`,
//!   safe 2-sequence clamps (`0.22 / 0.08`, `P(M->M) >= 0.40`, `RT-11`, Patch U2), and 2048-entry
//!   polynomial `log_add` LUT (`|Z_F - Z_B| < 1e-11`)
//! - Exact rolling 2-row Backward pass with automatic boundary-leakage widening (`L_edge > 0.02`)
//! - Backward-compatible v0.1 `PairHmmParams`, `SparsePosterior`, `pair_hmm_forward_backward`,
//!   and `compute_all_pair_posteriors` for Wave B compatibility.

use crate::align::kmer_mst::banded_lg_viterbi_align_obs;
use crate::align::lut::{log_add5_f64, log_add_exact_f64, log_add_f64};
use crate::genetic_code::{murphy10, CodonObs, DiscoveredGene, GeneticCode, NUM_AA};
use crate::models::codon_ctmc::{DualEvolutionModel, FamilyCodonModel, PairDistanceEstimate};
use crate::models::structure::StructuralProfile;
use rayon::prelude::*;

const NEG_INF: f64 = f64::NEG_INFINITY;
const Q16_SCALE: f64 = 65535.0;
const INV_Q16: f64 = 1.0 / 65535.0;

// ============================================================================
// CODEXA v0.2 Compact u16 SoA CSR Posterior Matrix (6 bytes / entry)
// ============================================================================

/// Compact Structure-of-Arrays `u16`-quantized CSR posterior matrix for directed edge `X -> Y`.
///
/// Each nonzero match posterior occupies 6 bytes (`col_idx: u32` + `prob_q16: u16`), with
/// quantization resolution `1 / 65535 ≈ 1.526e-5`. `unaligned_q16[i]` stores the exact
/// per-residue unaligned marginal `U_XY(i) = 1 - sum_j P(X_i ~ Y_j)` in `[0, 1]`.
#[derive(Clone, Debug)]
pub struct SparsePostCsr {
    pub lx: usize,
    pub ly: usize,
    pub row_ptr: Vec<u32>,
    pub col_idx: Vec<u32>,
    pub prob_q16: Vec<u16>,
    pub unaligned_q16: Vec<u16>,
}

impl SparsePostCsr {
    /// Constructs an all-zero CSR matrix (all residues unaligned: `unaligned = 1.0`).
    pub fn empty(lx: usize, ly: usize) -> Self {
        Self {
            lx,
            ly,
            row_ptr: vec![0u32; lx + 1],
            col_idx: Vec::new(),
            prob_q16: Vec::new(),
            unaligned_q16: vec![65535u16; lx],
        }
    }

    #[inline]
    pub fn nnz(&self) -> usize {
        self.col_idx.len()
    }

    /// Returns `(cols, probs_q16)` slices for row `i`, sorted strictly ascending by column index.
    #[inline]
    pub fn row_entries(&self, i: usize) -> (&[u32], &[u16]) {
        let s = self.row_ptr[i] as usize;
        let e = self.row_ptr[i + 1] as usize;
        (&self.col_idx[s..e], &self.prob_q16[s..e])
    }

    /// Looks up `P(X_i ~ Y_j)` via binary search in `O(log k)`.
    #[inline]
    pub fn get_prob(&self, i: usize, j: u32) -> f64 {
        let (cols, probs) = self.row_entries(i);
        match cols.binary_search(&j) {
            Ok(idx) => (probs[idx] as f64) * INV_Q16,
            Err(_) => 0.0,
        }
    }

    /// Exact unaligned marginal `U_XY(i)` decoded to `f64` in `[0.0, 1.0]`.
    #[inline]
    pub fn unaligned_f64(&self, i: usize) -> f64 {
        (self.unaligned_q16[i] as f64) * INV_Q16
    }

    /// Sum of stored match posteriors in row `i`, clamped to `[0.0, 1.0]`.
    #[inline]
    pub fn aligned_mass_row(&self, i: usize) -> f64 {
        let (_, probs) = self.row_entries(i);
        let sum_q: u32 = probs.iter().map(|&q| q as u32).sum();
        ((sum_q as f64) * INV_Q16).min(1.0)
    }

    /// Computes aligned row marginals `A_XY[i] = sum_j P(X_i ~ Y_j)` for all `i in 0..lx`.
    pub fn aligned_marginals(&self) -> Vec<f64> {
        let mut out = Vec::with_capacity(self.lx);
        for i in 0..self.lx {
            out.push(self.aligned_mass_row(i));
        }
        out
    }

    /// Builds a compact CSR from per-row `(col, prob)` lists, filtering `p >= min_prob`,
    /// capping to top `max_k` entries per row (deterministic tie-break), re-sorting columns
    /// ascending, and enforcing exact `u16` row sub-stochasticity (`sum_q <= 65535`).
    pub fn from_rows(
        lx: usize,
        ly: usize,
        rows: &[Vec<(u32, f64)>],
        unaligned_x: &[f64],
        min_prob: f64,
        max_k: usize,
    ) -> Self {
        let mut row_ptr = Vec::with_capacity(lx + 1);
        let mut col_idx = Vec::with_capacity(lx * 8);
        let mut prob_q16 = Vec::with_capacity(lx * 8);
        let mut unaligned_q16 = Vec::with_capacity(lx);
        row_ptr.push(0u32);

        let mut tmp: Vec<(u32, f64)> = Vec::with_capacity(64);
        let mut qbuf: Vec<(u32, u16)> = Vec::with_capacity(max_k.max(16));

        for i in 0..lx {
            tmp.clear();
            if i < rows.len() {
                for &(j, p) in &rows[i] {
                    if p >= min_prob && (j as usize) < ly {
                        tmp.push((j, p.clamp(0.0, 1.0)));
                    }
                }
            }
            if max_k > 0 && tmp.len() > max_k {
                tmp.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
                tmp.truncate(max_k);
            }
            tmp.sort_unstable_by_key(|&(j, _)| j);

            qbuf.clear();
            let mut sum_q: u32 = 0;
            for &(j, p) in &tmp {
                let q = ((p * Q16_SCALE).round() as u32).clamp(1, 65535) as u16;
                sum_q += q as u32;
                qbuf.push((j, q));
            }
            // Enforce strict sub-stochasticity even after u16 quantization rounding.
            if sum_q > 65535 && !qbuf.is_empty() {
                let mut excess = sum_q - 65535;
                let mut order: Vec<usize> = (0..qbuf.len()).collect();
                order.sort_by(|&a, &b| qbuf[b].1.cmp(&qbuf[a].1).then_with(|| a.cmp(&b)));
                let mut idx_pos = 0usize;
                while excess > 0 {
                    let k = order[idx_pos % order.len()];
                    if qbuf[k].1 > 1 {
                        qbuf[k].1 -= 1;
                        excess -= 1;
                    }
                    idx_pos += 1;
                    if idx_pos > order.len() * 4 {
                        break;
                    }
                }
            }

            for &(j, q) in &qbuf {
                col_idx.push(j);
                prob_q16.push(q);
            }
            row_ptr.push(col_idx.len() as u32);

            let ux = if i < unaligned_x.len() {
                unaligned_x[i].clamp(0.0, 1.0)
            } else {
                let s_q: u32 = qbuf.iter().map(|&(_, q)| q as u32).sum();
                (1.0 - (s_q as f64) * INV_Q16).clamp(0.0, 1.0)
            };
            unaligned_q16.push((ux * Q16_SCALE).round().clamp(0.0, 65535.0) as u16);
        }

        Self {
            lx,
            ly,
            row_ptr,
            col_idx,
            prob_q16,
            unaligned_q16,
        }
    }

    /// Exact `O(lx + n_cols + nnz)` CSR transpose returning `P(Y -> X)`, automatically
    /// preserving sorted ascending column indices and computing exact post-transpose
    /// unaligned marginals `U_YX(j) = 1 - sum_i P(X_i ~ Y_j)`.
    pub fn transpose(&self, n_cols: usize) -> SparsePostCsr {
        let mut counts = vec![0u32; n_cols];
        let mut col_sum_q = vec![0u32; n_cols];
        for (&j, &q) in self.col_idx.iter().zip(self.prob_q16.iter()) {
            let ju = j as usize;
            if ju < n_cols {
                counts[ju] += 1;
                col_sum_q[ju] += q as u32;
            }
        }
        let mut row_ptr = Vec::with_capacity(n_cols + 1);
        let mut total = 0u32;
        row_ptr.push(0);
        for &c in &counts {
            total += c;
            row_ptr.push(total);
        }
        let nnz = total as usize;
        let mut col_idx = vec![0u32; nnz];
        let mut prob_q16 = vec![0u16; nnz];
        let mut cursor = row_ptr[..n_cols].to_vec();

        // Iterating `i` ascending guarantees every transposed row's `col_idx` is strictly ascending.
        for i in 0..self.lx {
            let (cols, probs) = self.row_entries(i);
            for (&j, &q) in cols.iter().zip(probs.iter()) {
                let ju = j as usize;
                if ju < n_cols {
                    let pos = cursor[ju] as usize;
                    col_idx[pos] = i as u32;
                    prob_q16[pos] = q;
                    cursor[ju] += 1;
                }
            }
        }

        let unaligned_q16: Vec<u16> = col_sum_q
            .into_iter()
            .map(|sq| 65535u16.saturating_sub(sq.min(65535) as u16))
            .collect();

        SparsePostCsr {
            lx: n_cols,
            ly: self.lx,
            row_ptr,
            col_idx,
            prob_q16,
            unaligned_q16,
        }
    }

    /// Exact CSR transpose attaching precomputed exact unaligned marginals `unaligned_y`.
    pub fn transpose_with_unaligned(&self, n_cols: usize, unaligned_y: &[f64]) -> SparsePostCsr {
        let mut t = self.transpose(n_cols);
        for j in 0..n_cols.min(unaligned_y.len()) {
            t.unaligned_q16[j] =
                (unaligned_y[j].clamp(0.0, 1.0) * Q16_SCALE).round().clamp(0.0, 65535.0) as u16;
        }
        t
    }

    /// Converts this compact CSR back to legacy `SparsePosterior` format.
    pub fn to_sparse_posterior(&self) -> SparsePosterior {
        let mut rows = Vec::with_capacity(self.lx);
        for i in 0..self.lx {
            let (cols, probs) = self.row_entries(i);
            let mut r = Vec::with_capacity(cols.len());
            for (&j, &q) in cols.iter().zip(probs.iter()) {
                r.push((j, (q as f64 * INV_Q16) as f32));
            }
            rows.push(r);
        }
        SparsePosterior {
            lx: self.lx,
            ly: self.ly,
            rows,
        }
    }
}

// ============================================================================
// CODEXA v0.2 TKF-Calibrated 5-State Double-Affine Banded Pair-HMM
// ============================================================================

/// Configuration for the CODEXA v0.2 banded 5-state double-affine Pair-HMM.
#[derive(Clone, Debug)]
pub struct PairHmmV2Config {
    /// Emission inverse temperature (default `1.0`, exact null calibration).
    pub beta: f64,
    /// Optional structural context emission weight (default `0.0`, ablation-only).
    pub w_struct_emit: f32,
    /// Minimum posterior probability retained in CSR (default `0.005`).
    pub min_posterior: f64,
    /// Maximum entries retained per row in CSR (default `16`).
    pub max_row_entries: usize,
    /// Maximum `lx * ly` product using the exact full grid (default `360_000`).
    pub full_grid_max_cells: usize,
    /// Boundary leakage tolerance triggering automatic band widening (default `0.02`).
    pub band_leak_tol: f64,
    /// Maximum automatic band widening retries (default `2`).
    pub max_band_widen_steps: usize,
}

impl Default for PairHmmV2Config {
    fn default() -> Self {
        Self {
            beta: 1.0,
            w_struct_emit: 0.0,
            min_posterior: 0.005,
            max_row_entries: 16,
            full_grid_max_cells: 360_000,
            band_leak_tol: 0.02,
            max_band_widen_steps: 2,
        }
    }
}

/// TKF evolutionary-distance-calibrated double-affine Pair-HMM transition rates.
#[derive(Clone, Copy, Debug)]
pub struct TkfHmmParams {
    pub delta_s: f64,
    pub eps_s: f64,
    pub delta_l: f64,
    pub eps_l: f64,
    /// Symmetric long-gap switch `P(Ix_l -> Iy_l) = P(Iy_l -> Ix_l) = gamma_l = delta_l`.
    pub gamma_l: f64,
}

impl TkfHmmParams {
    /// Computes exact TKF-scaled transition probabilities from AA substitution time `tau_aa`
    /// (`spec_02` §3.1, Patch U2).
    pub fn from_tau_aa(tau_aa: f64) -> Self {
        let t = if tau_aa.is_finite() {
            tau_aa.clamp(0.02, 5.0)
        } else {
            1.0
        };
        let delta_s = (0.036 * (1.0 - (-1.18 * t).exp())).clamp(0.004, 0.034);
        let delta_l = (0.0075 * (1.0 - (-1.15 * t).exp())).clamp(0.0010, 0.0072);
        Self {
            delta_s,
            eps_s: 0.56,
            delta_l,
            eps_l: 0.89,
            gamma_l: delta_l,
        }
    }
}

/// Monotone, strictly connected DP band corridor `[lo[i], hi[i]]` for `i in 0..=lx`.
#[derive(Clone, Debug)]
pub struct BandCorridor {
    pub lo: Vec<usize>,
    pub hi: Vec<usize>,
    pub is_full: bool,
}

impl BandCorridor {
    /// Exact full rectangular grid `[0, lx] x [0, ly]`.
    pub fn full(lx: usize, ly: usize) -> Self {
        Self {
            lo: vec![0; lx + 1],
            hi: vec![ly; lx + 1],
            is_full: true,
        }
    }

    /// Monotone connected diagonal band with fixed half-width `half_w`.
    pub fn diagonal(lx: usize, ly: usize, half_w: usize) -> Self {
        if half_w >= lx.max(ly) {
            return Self::full(lx, ly);
        }
        let mut lo = vec![0usize; lx + 1];
        let mut hi = vec![ly; lx + 1];
        let ratio = (ly as f64) / (lx.max(1) as f64);
        for i in 0..=lx {
            let c = ((i as f64) * ratio).round() as usize;
            lo[i] = c.saturating_sub(half_w);
            hi[i] = (c + half_w).min(ly);
        }
        let mut b = Self {
            lo,
            hi,
            is_full: false,
        };
        b.project_monotone_connected(ly);
        b
    }

    /// Total active DP cells inside this corridor.
    pub fn num_cells(&self) -> usize {
        self.lo
            .iter()
            .zip(self.hi.iter())
            .map(|(&l, &r)| r - l + 1)
            .sum()
    }

    /// Non-shrinking monotonicity and strict connectedness projection (`spec_02` §5.1).
    pub fn project_monotone_connected(&mut self, ly: usize) {
        let lx = self.lo.len().saturating_sub(1);
        if lx == 0 {
            self.lo[0] = 0;
            self.hi[0] = ly;
            self.is_full = true;
            return;
        }
        self.lo[0] = 0;
        self.hi[lx] = ly;
        for i in (0..lx).rev() {
            if self.lo[i] > self.lo[i + 1] {
                self.lo[i] = self.lo[i + 1];
            }
        }
        for i in 1..=lx {
            if self.hi[i] < self.hi[i - 1] {
                self.hi[i] = self.hi[i - 1];
            }
            if self.lo[i] > self.hi[i - 1] {
                self.lo[i] = self.hi[i - 1];
            }
            if self.lo[i] > self.hi[i] {
                self.hi[i] = self.lo[i];
            }
        }
        self.is_full = self.lo.iter().all(|&l| l == 0) && self.hi.iter().all(|&r| r == ly);
    }

    /// Builds a repeat-safe (`count <= 24`, soft-weighted `1/sqrt(cx*cy)`) anchor-chained
    /// corridor with terminal overhang bulges (`RT-15` / Patch U4).
    pub fn from_anchors(
        lx: usize,
        ly: usize,
        aa_x: &[u8],
        aa_y: &[u8],
        tau_aa: f64,
        full_grid_max_cells: usize,
    ) -> Self {
        if lx == 0 || ly == 0 || lx.saturating_mul(ly) <= full_grid_max_cells {
            return Self::full(lx, ly);
        }

        let anchors = chain_repeat_safe_anchors(aa_x, aa_y);

        // Build full polyline waypoints including both termini (0,0) and (lx, ly)
        let mut pts: Vec<(usize, usize)> = Vec::with_capacity(anchors.len() + 2);
        pts.push((0, 0));
        for &(ax, ay) in &anchors {
            let last = *pts.last().unwrap();
            if ax > last.0 && ay > last.1 && ax < lx && ay < ly {
                pts.push((ax, ay));
            }
        }
        pts.push((lx, ly));

        let max_len = lx.max(ly);
        let len_diff = lx.abs_diff(ly);
        let base_frac = (((max_len as f64) * 0.08).ceil() as usize).clamp(48, 160);
        let div_scale = (1.0 + 0.35 * tau_aa.clamp(0.0, 3.0)).min(1.8);
        let h_base = ((base_frac as f64) * div_scale).ceil() as usize;
        // RT-15 / Patch U4: enforce generous minimum half-width >= |lx - ly| + 64
        let h0 = h_base.max(len_diff + 64);

        let mut lo = vec![ly; lx + 1];
        let mut hi = vec![0usize; lx + 1];

        for seg in pts.windows(2) {
            let (x0, y0) = seg[0];
            let (x1, y1) = seg[1];
            let dx = x1.saturating_sub(x0);
            let dy = y1.saturating_sub(y0);
            let gap_diff = dx.abs_diff(dy);
            // Apply bulge expansion uniformly to internal AND terminal gaps (5' & 3' overhangs!)
            let local_h = if gap_diff > h0 / 2 {
                h0 + gap_diff / 2 + 16
            } else {
                h0
            };
            let denom = dx.max(1) as f64;
            for i in x0..=x1 {
                let frac = ((i - x0) as f64) / denom;
                let c = y0 + (((dy as f64) * frac).round() as usize);
                let l = c.saturating_sub(local_h);
                let r = (c + local_h).min(ly);
                lo[i] = lo[i].min(l);
                hi[i] = hi[i].max(r);
            }
        }

        let mut band = Self {
            lo,
            hi,
            is_full: false,
        };
        band.project_monotone_connected(ly);
        if band.num_cells() * 100 >= (lx + 1).saturating_mul(ly + 1).saturating_mul(65) {
            return Self::full(lx, ly);
        }
        band
    }

    /// Widens `±16`-row windows around leaking boundary rows by `delta_w` (`spec_02` §5.1).
    /// `side` bitmask: `1` = left wall leaked, `2` = right wall leaked, `3` = both.
    pub fn widen_on_leakage(
        &self,
        leaking_rows: &[(usize, u8)],
        ly: usize,
        delta_w: usize,
    ) -> Self {
        let lx = self.lo.len().saturating_sub(1);
        let mut lo = self.lo.clone();
        let mut hi = self.hi.clone();
        for &(i, side) in leaking_rows {
            let r_lo = i.saturating_sub(16);
            let r_hi = (i + 16).min(lx);
            for r in r_lo..=r_hi {
                if (side & 1) != 0 {
                    lo[r] = lo[r].saturating_sub(delta_w);
                }
                if (side & 2) != 0 {
                    hi[r] = (hi[r] + delta_w).min(ly);
                }
            }
        }
        let mut out = Self {
            lo,
            hi,
            is_full: false,
        };
        out.project_monotone_connected(ly);
        if out.num_cells() * 100 >= (lx + 1).saturating_mul(ly + 1).saturating_mul(65) {
            return Self::full(lx, ly);
        }
        out
    }
}

/// Extracts repeat-safe (`count <= 24`, soft weight `1 / sqrt(cx * cy)`) exact 4-AA and
/// Murphy-10 5-mer seeds and chains them into a collinear anchor backbone via `O(m log m)`
/// deterministic Fenwick tree DP (ZERO `HashMap`, Patch U4 / RT-15).
fn chain_repeat_safe_anchors(aa_x: &[u8], aa_y: &[u8]) -> Vec<(usize, usize)> {
    const MAX_FREQ: usize = 24;
    const MAX_HITS: usize = 4096;

    let lx = aa_x.len();
    let ly = aa_y.len();
    if lx < 5 || ly < 5 {
        return Vec::new();
    }

    // Collect sorted (code, pos) pairs for exact 4-AA and Murphy-10 5-mers
    let collect_hits =
        |seeds_x: &mut Vec<(u32, u32)>, seeds_y: &mut Vec<(u32, u32)>, base_w: f64, out: &mut Vec<(u32, u32, f64)>| {
            seeds_x.sort_unstable();
            seeds_y.sort_unstable();
            let mut ix = 0usize;
            let mut iy = 0usize;
            while ix < seeds_x.len() && iy < seeds_y.len() {
                let kx = seeds_x[ix].0;
                let ky = seeds_y[iy].0;
                if kx < ky {
                    ix += 1;
                } else if ky < kx {
                    iy += 1;
                } else {
                    let mut ex = ix + 1;
                    while ex < seeds_x.len() && seeds_x[ex].0 == kx {
                        ex += 1;
                    }
                    let mut ey = iy + 1;
                    while ey < seeds_y.len() && seeds_y[ey].0 == ky {
                        ey += 1;
                    }
                    let cx = ex - ix;
                    let cy = ey - iy;
                    // Soft-cap at MAX_FREQ = 24 (preserves C2H2 ZNF repeats while rejecting poly-X satellites)
                    if cx <= MAX_FREQ && cy <= MAX_FREQ {
                        let w = base_w / ((cx * cy) as f64).sqrt();
                        for a in ix..ex {
                            for b in iy..ey {
                                out.push((seeds_x[a].1, seeds_y[b].1, w));
                            }
                        }
                    }
                    ix = ex;
                    iy = ey;
                }
            }
        };

    let mut sx4: Vec<(u32, u32)> = Vec::with_capacity(lx);
    let mut sy4: Vec<(u32, u32)> = Vec::with_capacity(ly);
    for (i, w) in aa_x.windows(4).enumerate() {
        if w[0] < 20 && w[1] < 20 && w[2] < 20 && w[3] < 20 {
            let code = (w[0] as u32) * 8000
                + (w[1] as u32) * 400
                + (w[2] as u32) * 20
                + (w[3] as u32);
            sx4.push((code, (i + 2) as u32));
        }
    }
    for (j, w) in aa_y.windows(4).enumerate() {
        if w[0] < 20 && w[1] < 20 && w[2] < 20 && w[3] < 20 {
            let code = (w[0] as u32) * 8000
                + (w[1] as u32) * 400
                + (w[2] as u32) * 20
                + (w[3] as u32);
            sy4.push((code, (j + 2) as u32));
        }
    }

    let mut hits: Vec<(u32, u32, f64)> = Vec::new();
    collect_hits(&mut sx4, &mut sy4, 4.0, &mut hits);

    let mut sx5: Vec<(u32, u32)> = Vec::with_capacity(lx);
    let mut sy5: Vec<(u32, u32)> = Vec::with_capacity(ly);
    for (i, w) in aa_x.windows(5).enumerate() {
        if w[0] < 20 && w[1] < 20 && w[2] < 20 && w[3] < 20 && w[4] < 20 {
            let code = (murphy10(w[0]) as u32) * 10000
                + (murphy10(w[1]) as u32) * 1000
                + (murphy10(w[2]) as u32) * 100
                + (murphy10(w[3]) as u32) * 10
                + (murphy10(w[4]) as u32);
            sx5.push((code, (i + 2) as u32));
        }
    }
    for (j, w) in aa_y.windows(5).enumerate() {
        if w[0] < 20 && w[1] < 20 && w[2] < 20 && w[3] < 20 && w[4] < 20 {
            let code = (murphy10(w[0]) as u32) * 10000
                + (murphy10(w[1]) as u32) * 1000
                + (murphy10(w[2]) as u32) * 100
                + (murphy10(w[3]) as u32) * 10
                + (murphy10(w[4]) as u32);
            sy5.push((code, (j + 2) as u32));
        }
    }
    collect_hits(&mut sx5, &mut sy5, 2.5, &mut hits);

    if hits.is_empty() {
        return Vec::new();
    }

    // Merge identical (x, y) coordinates deterministically by summing weights
    hits.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    let mut merged: Vec<(u32, u32, f64)> = Vec::with_capacity(hits.len());
    for (x, y, w) in hits {
        if let Some(last) = merged.last_mut() {
            if last.0 == x && last.1 == y {
                last.2 += w;
                continue;
            }
        }
        merged.push((x, y, w));
    }

    // Cap total hits deterministically by keeping highest-weight seeds if huge
    if merged.len() > MAX_HITS {
        merged.sort_by(|a, b| {
            b.2.total_cmp(&a.2)
                .then_with(|| a.0.cmp(&b.0))
                .then_with(|| a.1.cmp(&b.1))
        });
        merged.truncate(MAX_HITS);
        merged.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    }

    // Deterministic O(m log m) strictly-collinear chaining via Fenwick tree on y
    let m = merged.len();
    let mut ys: Vec<u32> = merged.iter().map(|h| h.1).collect();
    ys.sort_unstable();
    ys.dedup();
    let ny = ys.len();

    // Fenwick tree storing (best_score, best_hit_idx) over 1..=ny
    let mut bit: Vec<(f64, usize)> = vec![(0.0, usize::MAX); ny + 1];
    let mut dp = vec![0.0f64; m];
    let mut prev = vec![usize::MAX; m];

    // Process hits grouped by equal x so strictly x_prev < x_curr is enforced!
    let mut idx = 0usize;
    while idx < m {
        let cur_x = merged[idx].0;
        let mut end = idx + 1;
        while end < m && merged[end].0 == cur_x {
            end += 1;
        }

        // Query strictly smaller y (y_rank - 1) before inserting this x-group
        for k in idx..end {
            let y_rank = ys.binary_search(&merged[k].1).unwrap();
            let mut best_sc = 0.0f64;
            let mut best_p = usize::MAX;
            let mut pos = y_rank; // 1-based prefix up to y_rank (strictly < y_rank + 1)
            while pos > 0 {
                let (sc, p_idx) = bit[pos];
                if p_idx != usize::MAX
                    && (sc > best_sc + 1e-12
                        || ((sc - best_sc).abs() <= 1e-12 && p_idx < best_p))
                {
                    best_sc = sc;
                    best_p = p_idx;
                }
                pos &= pos - 1;
            }
            dp[k] = best_sc + merged[k].2;
            prev[k] = best_p;
        }

        // Update Fenwick tree with this x-group
        for k in idx..end {
            let y_rank = ys.binary_search(&merged[k].1).unwrap() + 1;
            let mut pos = y_rank;
            while pos <= ny {
                let (cur_sc, cur_p) = bit[pos];
                if cur_p == usize::MAX
                    || dp[k] > cur_sc + 1e-12
                    || ((dp[k] - cur_sc).abs() <= 1e-12 && k < cur_p)
                {
                    bit[pos] = (dp[k], k);
                }
                pos += pos & pos.wrapping_neg();
            }
        }
        idx = end;
    }

    let mut best_k = usize::MAX;
    let mut best_sc = 0.0f64;
    for k in 0..m {
        if dp[k] > best_sc + 1e-12 || (best_k == usize::MAX && dp[k] > 0.0) {
            best_sc = dp[k];
            best_k = k;
        }
    }

    let mut chain = Vec::new();
    let mut cur = best_k;
    while cur != usize::MAX {
        chain.push((merged[cur].0 as usize, merged[cur].1 as usize));
        cur = prev[cur];
    }
    chain.reverse();
    chain
}

/// Output of the banded 5-state double-affine Forward-Backward core.
#[derive(Clone, Debug)]
pub struct BandedHmmResult {
    pub csr_xy: SparsePostCsr,
    pub unaligned_x: Vec<f64>,
    pub unaligned_y: Vec<f64>,
    pub z_fwd: f64,
    pub z_bwd: f64,
    pub max_edge_leak: f64,
    pub leaking_rows: Vec<(usize, u8)>,
    pub n_cells: usize,
}

/// Core exact sub-lattice banded 5-state double-affine Pair-HMM Forward-Backward pass
/// using the 2048-entry polynomial `log_add` LUT and a rolling 2-row Backward sweep.
///
/// Guarantees exact sub-lattice partition symmetry `|Z_F(B) - Z_B(B)| < 1e-11` and exact
/// marginal conservation `sum_j P(i~j) + U_X(i) == 1.0`. Shared across pairwise codon-CTMC
/// alignment, Plan-7 Felsenstein Profile-Profile HMMs, and Tier C query placement.
#[allow(clippy::too_many_arguments)]
pub fn banded_pair_hmm_fb_core<F>(
    lx: usize,
    ly: usize,
    band: &BandCorridor,
    phi_x: &[f32],
    phi_y: &[f32],
    tkf: TkfHmmParams,
    min_prob: f64,
    max_k: usize,
    emit_fn: F,
) -> BandedHmmResult
where
    F: Fn(usize, usize) -> f64,
{
    if lx == 0 || ly == 0 {
        return BandedHmmResult {
            csr_xy: SparsePostCsr::empty(lx, ly),
            unaligned_x: vec![1.0; lx],
            unaligned_y: vec![1.0; ly],
            z_fwd: 0.0,
            z_bwd: 0.0,
            max_edge_leak: 0.0,
            leaking_rows: Vec::new(),
            n_cells: 0,
        };
    }

    // Position-dependent symmetric boundary gap-open probabilities with safe Patch U2 clamps
    // (0.22 short, 0.08 long => P(M -> M) >= 0.40 strictly).
    let mut dxs = vec![0.0f64; ly + 1];
    let mut dxl = vec![0.0f64; ly + 1];
    let mut ldxs = vec![0.0f64; ly + 1];
    let mut ldxl = vec![0.0f64; ly + 1];
    for j in 0..=ly {
        let py = if j < phi_y.len() && phi_y[j].is_finite() {
            phi_y[j] as f64
        } else {
            1.0
        };
        let ds = (tkf.delta_s * py).clamp(1e-4, 0.22);
        let dl = (tkf.delta_l * py).clamp(1e-4, 0.08);
        dxs[j] = ds;
        dxl[j] = dl;
        ldxs[j] = ds.ln();
        ldxl[j] = dl.ln();
    }

    let mut dys = vec![0.0f64; lx + 1];
    let mut dyl = vec![0.0f64; lx + 1];
    let mut ldys = vec![0.0f64; lx + 1];
    let mut ldyl = vec![0.0f64; lx + 1];
    for i in 0..=lx {
        let px = if i < phi_x.len() && phi_x[i].is_finite() {
            phi_x[i] as f64
        } else {
            1.0
        };
        let ds = (tkf.delta_s * px).clamp(1e-4, 0.22);
        let dl = (tkf.delta_l * px).clamp(1e-4, 0.08);
        dys[i] = ds;
        dyl[i] = dl;
        ldys[i] = ds.ln();
        ldyl[i] = dl.ln();
    }

    let les = tkf.eps_s.clamp(1e-4, 0.999).ln();
    let lms = (1.0 - tkf.eps_s.clamp(1e-4, 0.999)).ln();
    let lel = tkf.eps_l.clamp(1e-4, 0.999).ln();
    let has_gl = tkf.gamma_l > 0.0;
    let lgl = if has_gl {
        tkf.gamma_l.clamp(1e-6, 0.08).ln()
    } else {
        NEG_INF
    };
    let lml = (1.0 - tkf.eps_l - if has_gl { tkf.gamma_l } else { 0.0 })
        .max(1e-6)
        .ln();

    // Symmetric initial transition probabilities out of Start(0, 0) (mildly relaxed end-gap prior)
    let init_s = tkf.delta_s.clamp(1e-4, 0.22);
    let init_l = (2.0 * tkf.delta_l).clamp(1e-4, 0.08);
    let init_m = (1.0 - 2.0 * init_s - 2.0 * init_l).max(0.40);
    let l_init = [
        init_m.ln(),
        init_s.ln(),
        init_s.ln(),
        init_l.ln(),
        init_l.ln(),
    ];

    // Flat band cell indexing
    let mut row_off = vec![0usize; lx + 2];
    for i in 0..=lx {
        row_off[i + 1] = row_off[i] + (band.hi[i] - band.lo[i] + 1);
    }
    let n_cells = row_off[lx + 1];

    // Precompute emissions once per band cell (shared verbatim by Forward and Backward)
    let mut emit_band = vec![0.0f64; n_cells];
    for i in 1..=lx {
        let li = band.lo[i];
        let ri = band.hi[i];
        let off_i = row_off[i];
        let j_start = li.max(1);
        for j in j_start..=ri {
            emit_band[off_i + (j - li)] = emit_fn(i - 1, j - 1);
        }
    }

    let mut f0 = vec![NEG_INF; n_cells]; // M
    let mut f1 = vec![NEG_INF; n_cells]; // Ix_s
    let mut f2 = vec![NEG_INF; n_cells]; // Iy_s
    let mut f3 = vec![NEG_INF; n_cells]; // Ix_l
    let mut f4 = vec![NEG_INF; n_cells]; // Iy_l
    f0[0] = 0.0;

    #[inline(always)]
    fn trans_from_m(
        i_prev: usize,
        j_prev: usize,
        to_state: usize,
        l_init: &[f64; 5],
        dxs: &[f64],
        dys: &[f64],
        dxl: &[f64],
        dyl: &[f64],
        ldxs: &[f64],
        ldys: &[f64],
        ldxl: &[f64],
        ldyl: &[f64],
    ) -> f64 {
        if i_prev == 0 && j_prev == 0 {
            return l_init[to_state];
        }
        match to_state {
            0 => (1.0 - dxs[j_prev] - dys[i_prev] - dxl[j_prev] - dyl[i_prev]).ln(),
            1 => ldxs[j_prev],
            2 => ldys[i_prev],
            3 => ldxl[j_prev],
            _ => ldyl[i_prev],
        }
    }

    // ---- FORWARD PASS ----
    for i in 0..=lx {
        let li = band.lo[i];
        let ri = band.hi[i];
        let off_i = row_off[i];
        let (l_up, r_up, off_up) = if i > 0 {
            (band.lo[i - 1], band.hi[i - 1], row_off[i - 1])
        } else {
            (0, 0, 0)
        };

        for j in li..=ri {
            if i == 0 && j == 0 {
                continue;
            }
            let idx = off_i + (j - li);

            // 0: M from (i-1, j-1)
            if i > 0 && j > 0 && j - 1 >= l_up && j - 1 <= r_up {
                let pidx = off_up + (j - 1 - l_up);
                let mut acc = NEG_INF;
                if f0[pidx] != NEG_INF {
                    acc = log_add_f64(
                        acc,
                        f0[pidx]
                            + trans_from_m(
                                i - 1,
                                j - 1,
                                0,
                                &l_init,
                                &dxs,
                                &dys,
                                &dxl,
                                &dyl,
                                &ldxs,
                                &ldys,
                                &ldxl,
                                &ldyl,
                            ),
                    );
                }
                if f1[pidx] != NEG_INF {
                    acc = log_add_f64(acc, f1[pidx] + lms);
                }
                if f2[pidx] != NEG_INF {
                    acc = log_add_f64(acc, f2[pidx] + lms);
                }
                if f3[pidx] != NEG_INF {
                    acc = log_add_f64(acc, f3[pidx] + lml);
                }
                if f4[pidx] != NEG_INF {
                    acc = log_add_f64(acc, f4[pidx] + lml);
                }
                if acc != NEG_INF {
                    f0[idx] = acc + emit_band[idx];
                }
            }

            // 1: Ix_s and 3: Ix_l from (i-1, j)
            if i > 0 && j >= l_up && j <= r_up {
                let pidx = off_up + (j - l_up);
                let mut acc_s = NEG_INF;
                if f0[pidx] != NEG_INF {
                    acc_s = log_add_f64(
                        acc_s,
                        f0[pidx]
                            + trans_from_m(
                                i - 1,
                                j,
                                1,
                                &l_init,
                                &dxs,
                                &dys,
                                &dxl,
                                &dyl,
                                &ldxs,
                                &ldys,
                                &ldxl,
                                &ldyl,
                            ),
                    );
                }
                if f1[pidx] != NEG_INF {
                    acc_s = log_add_f64(acc_s, f1[pidx] + les);
                }
                f1[idx] = acc_s;

                let mut acc_l = NEG_INF;
                if f0[pidx] != NEG_INF {
                    acc_l = log_add_f64(
                        acc_l,
                        f0[pidx]
                            + trans_from_m(
                                i - 1,
                                j,
                                3,
                                &l_init,
                                &dxs,
                                &dys,
                                &dxl,
                                &dyl,
                                &ldxs,
                                &ldys,
                                &ldxl,
                                &ldyl,
                            ),
                    );
                }
                if f3[pidx] != NEG_INF {
                    acc_l = log_add_f64(acc_l, f3[pidx] + lel);
                }
                if has_gl && f4[pidx] != NEG_INF {
                    acc_l = log_add_f64(acc_l, f4[pidx] + lgl);
                }
                f3[idx] = acc_l;
            }

            // 2: Iy_s and 4: Iy_l from (i, j-1)
            if j > 0 && j - 1 >= li {
                let pidx = idx - 1;
                let mut acc_s = NEG_INF;
                if f0[pidx] != NEG_INF {
                    acc_s = log_add_f64(
                        acc_s,
                        f0[pidx]
                            + trans_from_m(
                                i,
                                j - 1,
                                2,
                                &l_init,
                                &dxs,
                                &dys,
                                &dxl,
                                &dyl,
                                &ldxs,
                                &ldys,
                                &ldxl,
                                &ldyl,
                            ),
                    );
                }
                if f2[pidx] != NEG_INF {
                    acc_s = log_add_f64(acc_s, f2[pidx] + les);
                }
                f2[idx] = acc_s;

                let mut acc_l = NEG_INF;
                if f0[pidx] != NEG_INF {
                    acc_l = log_add_f64(
                        acc_l,
                        f0[pidx]
                            + trans_from_m(
                                i,
                                j - 1,
                                4,
                                &l_init,
                                &dxs,
                                &dys,
                                &dxl,
                                &dyl,
                                &ldxs,
                                &ldys,
                                &ldxl,
                                &ldyl,
                            ),
                    );
                }
                if f4[pidx] != NEG_INF {
                    acc_l = log_add_f64(acc_l, f4[pidx] + lel);
                }
                if has_gl && f3[pidx] != NEG_INF {
                    acc_l = log_add_f64(acc_l, f3[pidx] + lgl);
                }
                f4[idx] = acc_l;
            }
        }
    }

    let end_idx = row_off[lx] + (ly - band.lo[lx]);
    let z_fwd = log_add5_f64(
        f0[end_idx],
        f1[end_idx],
        f2[end_idx],
        f3[end_idx],
        f4[end_idx],
    );

    // ---- ROLLING 2-ROW BACKWARD PASS (L1-resident) ----
    let max_width = band
        .lo
        .iter()
        .zip(band.hi.iter())
        .map(|(&l, &r)| r - l + 1)
        .max()
        .unwrap_or(1);
    let mut b_curr: [Vec<f64>; 5] = std::array::from_fn(|_| Vec::with_capacity(max_width));
    let mut b_next: [Vec<f64>; 5] = std::array::from_fn(|_| Vec::with_capacity(max_width));

    let mut post_rows: Vec<Vec<(u32, f64)>> = vec![Vec::new(); lx];
    let mut align_x = vec![0.0f64; lx];
    let mut align_y = vec![0.0f64; ly];
    let mut max_edge_leak = 0.0f64;
    let mut leaking_rows: Vec<(usize, u8)> = Vec::new();
    let mut z_bwd = NEG_INF;

    for i in (0..=lx).rev() {
        let li = band.lo[i];
        let ri = band.hi[i];
        let width_i = ri - li + 1;
        let off_i = row_off[i];
        for s in 0..5 {
            b_curr[s].clear();
            b_curr[s].resize(width_i, NEG_INF);
        }
        let (l_dn, r_dn, off_dn) = if i < lx {
            (band.lo[i + 1], band.hi[i + 1], row_off[i + 1])
        } else {
            (0, 0, 0)
        };

        for j in (li..=ri).rev() {
            let loc = j - li;
            if i == lx && j == ly {
                for s in 0..5 {
                    b_curr[s][loc] = 0.0;
                }
            } else {
                let mut b0 = NEG_INF;
                let mut b1 = NEG_INF;
                let mut b2 = NEG_INF;
                let mut b3 = NEG_INF;
                let mut b4 = NEG_INF;

                // Outgoing diagonal -> (i+1, j+1) [state 0 = M]
                if i < lx && j < ly && j + 1 >= l_dn && j + 1 <= r_dn {
                    let nloc = j + 1 - l_dn;
                    let bm_next = b_next[0][nloc];
                    if bm_next != NEG_INF {
                        let val = emit_band[off_dn + nloc] + bm_next;
                        b0 = log_add_f64(
                            b0,
                            trans_from_m(
                                i,
                                j,
                                0,
                                &l_init,
                                &dxs,
                                &dys,
                                &dxl,
                                &dyl,
                                &ldxs,
                                &ldys,
                                &ldxl,
                                &ldyl,
                            ) + val,
                        );
                        b1 = log_add_f64(b1, lms + val);
                        b2 = log_add_f64(b2, lms + val);
                        b3 = log_add_f64(b3, lml + val);
                        b4 = log_add_f64(b4, lml + val);
                    }
                }

                // Outgoing vertical -> (i+1, j) [states 1 = Ix_s, 3 = Ix_l]
                if i < lx && j >= l_dn && j <= r_dn {
                    let nloc = j - l_dn;
                    let nb1 = b_next[1][nloc];
                    let nb3 = b_next[3][nloc];
                    if nb1 != NEG_INF {
                        b0 = log_add_f64(
                            b0,
                            trans_from_m(
                                i,
                                j,
                                1,
                                &l_init,
                                &dxs,
                                &dys,
                                &dxl,
                                &dyl,
                                &ldxs,
                                &ldys,
                                &ldxl,
                                &ldyl,
                            ) + nb1,
                        );
                        b1 = log_add_f64(b1, les + nb1);
                    }
                    if nb3 != NEG_INF {
                        b0 = log_add_f64(
                            b0,
                            trans_from_m(
                                i,
                                j,
                                3,
                                &l_init,
                                &dxs,
                                &dys,
                                &dxl,
                                &dyl,
                                &ldxs,
                                &ldys,
                                &ldxl,
                                &ldyl,
                            ) + nb3,
                        );
                        b3 = log_add_f64(b3, lel + nb3);
                        if has_gl {
                            b4 = log_add_f64(b4, lgl + nb3);
                        }
                    }
                }

                // Outgoing horizontal -> (i, j+1) [states 2 = Iy_s, 4 = Iy_l]
                if j < ly && j + 1 <= ri {
                    let nloc = loc + 1;
                    let nb2 = b_curr[2][nloc];
                    let nb4 = b_curr[4][nloc];
                    if nb2 != NEG_INF {
                        b0 = log_add_f64(
                            b0,
                            trans_from_m(
                                i,
                                j,
                                2,
                                &l_init,
                                &dxs,
                                &dys,
                                &dxl,
                                &dyl,
                                &ldxs,
                                &ldys,
                                &ldxl,
                                &ldyl,
                            ) + nb2,
                        );
                        b2 = log_add_f64(b2, les + nb2);
                    }
                    if nb4 != NEG_INF {
                        b0 = log_add_f64(
                            b0,
                            trans_from_m(
                                i,
                                j,
                                4,
                                &l_init,
                                &dxs,
                                &dys,
                                &dxl,
                                &dyl,
                                &ldxs,
                                &ldys,
                                &ldxl,
                                &ldyl,
                            ) + nb4,
                        );
                        b4 = log_add_f64(b4, lel + nb4);
                        if has_gl {
                            b3 = log_add_f64(b3, lgl + nb4);
                        }
                    }
                }

                b_curr[0][loc] = b0;
                b_curr[1][loc] = b1;
                b_curr[2][loc] = b2;
                b_curr[3][loc] = b3;
                b_curr[4][loc] = b4;
            }

            let idx = off_i + loc;
            if i > 0 && j > 0 && z_fwd.is_finite() {
                let fm = f0[idx];
                let bm = b_curr[0][loc];
                if fm != NEG_INF && bm != NEG_INF {
                    let p = (fm + bm - z_fwd).exp();
                    if p > 1e-12 {
                        align_x[i - 1] += p;
                        align_y[j - 1] += p;
                        if p >= min_prob {
                            post_rows[i - 1].push(((j - 1) as u32, p.min(1.0)));
                        }
                    }
                }
            }

            // Boundary leakage check on non-trivial walls
            if !band.is_full && i > 0 && i < lx && z_fwd.is_finite() {
                let at_left = j == li && li > 0;
                let at_right = j == ri && ri < ly;
                if at_left || at_right {
                    let mut p_any = 0.0f64;
                    let f_vals = [f0[idx], f1[idx], f2[idx], f3[idx], f4[idx]];
                    for s in 0..5 {
                        if f_vals[s] != NEG_INF && b_curr[s][loc] != NEG_INF {
                            p_any += (f_vals[s] + b_curr[s][loc] - z_fwd).exp();
                        }
                    }
                    if p_any > max_edge_leak {
                        max_edge_leak = p_any;
                    }
                    if p_any > 0.01 {
                        let side = (if at_left { 1u8 } else { 0u8 })
                            | (if at_right { 2u8 } else { 0u8 });
                        leaking_rows.push((i, side));
                    }
                }
            }
        }

        if i > 0 {
            post_rows[i - 1].reverse();
        } else {
            z_bwd = b_curr[0][0];
        }
        std::mem::swap(&mut b_curr, &mut b_next);
    }

    let unaligned_x: Vec<f64> = align_x
        .iter()
        .map(|&a| (1.0 - a).clamp(0.0, 1.0))
        .collect();
    let unaligned_y: Vec<f64> = align_y
        .iter()
        .map(|&a| (1.0 - a).clamp(0.0, 1.0))
        .collect();
    let csr_xy = SparsePostCsr::from_rows(lx, ly, &post_rows, &unaligned_x, min_prob, max_k);

    BandedHmmResult {
        csr_xy,
        unaligned_x,
        unaligned_y,
        z_fwd,
        z_bwd,
        max_edge_leak,
        leaking_rows,
        n_cells,
    }
}

/// Runs `banded_pair_hmm_fb_core` with automatic boundary-leakage widening when
/// `L_edge > band_leak_tol` (up to `max_widen_steps`, promoting to full grid if wide).
#[allow(clippy::too_many_arguments)]
pub fn banded_pair_hmm_with_autowiden<F>(
    lx: usize,
    ly: usize,
    initial_band: BandCorridor,
    phi_x: &[f32],
    phi_y: &[f32],
    tkf: TkfHmmParams,
    min_prob: f64,
    max_k: usize,
    band_leak_tol: f64,
    max_widen_steps: usize,
    emit_fn: F,
) -> BandedHmmResult
where
    F: Fn(usize, usize) -> f64,
{
    let mut band = initial_band;
    let mut res = banded_pair_hmm_fb_core(
        lx, ly, &band, phi_x, phi_y, tkf, min_prob, max_k, &emit_fn,
    );
    let mut step = 0usize;
    while !band.is_full && res.max_edge_leak > band_leak_tol && step < max_widen_steps {
        step += 1;
        let delta_w = 64 * step;
        band = band.widen_on_leakage(&res.leaking_rows, ly, delta_w);
        res = banded_pair_hmm_fb_core(
            lx, ly, &band, phi_x, phi_y, tkf, min_prob, max_k, &emit_fn,
        );
    }
    res
}

/// Output of canonical symmetric v0.2 pairwise Pair-HMM computation on pair `(idx_a, idx_b)`.
#[derive(Clone, Debug)]
pub struct PairHmmV2Output {
    pub csr_ab: SparsePostCsr,
    pub csr_ba: SparsePostCsr,
    pub dist: PairDistanceEstimate,
    pub z_fwd: f64,
    pub z_bwd: f64,
    pub max_edge_leak: f64,
}

/// Runs canonical symmetric v0.2 Pair-HMM on pair `(idx_a, idx_b)`:
/// 1. Orients `(X, Y)` strictly by `min_by_key((len, canon_id))` so `P(A, B) == P(B, A)^T`
///    bit-for-bit even when anchor-banded (`RT-09`, `RT-11`, Patch U4).
/// 2. Estimates exact pairwise codon time `t_hat`, `tau_aa = f_ns * t_hat`, and Fisher info
///    via `FamilyCodonModel::estimate_pair_distance`.
/// 3. Builds calibrated `PairScoreMatrix` (exact m-geodesic `w_sat`, Schur-Newton Sinkhorn when
///    `D_JS > 0.01`, exact `score_obs` for IUPAC & `-1`/`-2` damaged codons, default `beta = 1.0`).
/// 4. Runs repeat-safe anchor-banded 5-state double-affine Pair-HMM with rolling 2-row Backward
///    and automatic boundary-leakage widening.
#[allow(clippy::too_many_arguments)]
pub fn pair_hmm_v2_symmetric(
    idx_a: usize,
    gene_a: &DiscoveredGene,
    obs_a: &[CodonObs],
    st_a: &StructuralProfile,
    pi_a: &[f64],
    idx_b: usize,
    gene_b: &DiscoveredGene,
    obs_b: &[CodonObs],
    st_b: &StructuralProfile,
    pi_b: &[f64],
    model: &FamilyCodonModel,
    gcode: &GeneticCode,
    lg_lo: &[f32; NUM_AA * NUM_AA],
    kmer_dist_ab: f64,
    cfg: &PairHmmV2Config,
) -> PairHmmV2Output {
    let swap = (gene_b.codons.len(), idx_b) < (gene_a.codons.len(), idx_a);
    let (gx, ox, stx, pix, gy, oy, sty, piy) = if !swap {
        (gene_a, obs_a, st_a, pi_a, gene_b, obs_b, st_b, pi_b)
    } else {
        (gene_b, obs_b, st_b, pi_b, gene_a, obs_a, st_a, pi_a)
    };

    let lx = gx.codons.len();
    let ly = gy.codons.len();
    if lx == 0 || ly == 0 {
        let t_fb = (kmer_dist_ab.clamp(0.05, 4.0) / model.params.f_ns.max(0.1))
            .clamp(model.t_min, model.t_max);
        let dist = PairDistanceEstimate {
            t_hat: t_fb,
            tau_aa: t_fb * model.params.f_ns,
            fisher_info: 0.0,
            log_lik: 0.0,
            n_pairs: 0,
        };
        let csr_ab = SparsePostCsr::empty(gene_a.codons.len(), gene_b.codons.len());
        let csr_ba = SparsePostCsr::empty(gene_b.codons.len(), gene_a.codons.len());
        return PairHmmV2Output {
            csr_ab,
            csr_ba,
            dist,
            z_fwd: 0.0,
            z_bwd: 0.0,
            max_edge_leak: 0.0,
        };
    }

    // 1. Gather paired CodonObs via fast banded 20x20 LG Viterbi & estimate exact CTMC distance
    let obs_pairs = banded_lg_viterbi_align_obs(gx, gy, gcode, lg_lo);
    let dist = if obs_pairs.len() >= 4 {
        model.estimate_pair_distance(&obs_pairs, gcode)
    } else {
        let t_fb = (kmer_dist_ab.clamp(0.05, 4.0) / model.params.f_ns.max(0.1))
            .clamp(model.t_min, model.t_max);
        PairDistanceEstimate {
            t_hat: t_fb,
            tau_aa: t_fb * model.params.f_ns,
            fisher_info: 0.0,
            log_lik: 0.0,
            n_pairs: obs_pairs.len(),
        }
    };

    // 2. Exact calibrated PairScoreMatrix (m-geodesic + Sinkhorn + exact IUPAC/partial Bayes factor)
    let psm = model.pair_score_matrix(pix, piy, &dist, cfg.beta);

    // Optional ablation-only structural emission null-offset (zero cost at default w_struct_emit == 0.0)
    let use_struct_emit = cfg.w_struct_emit > 1e-6;
    let w_st_f64 = cfg.beta * (cfg.w_struct_emit as f64);
    let c_struct = if use_struct_emit {
        let step_x = (lx / 16).max(1);
        let step_y = (ly / 16).max(1);
        let mut sum_exp = 0.0f64;
        let mut cnt = 0usize;
        let mut i = 0usize;
        while i < lx && cnt < 256 {
            let mut j = 0usize;
            while j < ly && cnt < 256 {
                let s = stx.similarity(i, sty, j) as f64;
                sum_exp += (w_st_f64 * s).exp();
                cnt += 1;
                j += step_y;
            }
            i += step_x;
        }
        if cnt > 0 {
            (sum_exp / cnt as f64).max(1e-300).ln()
        } else {
            0.0
        }
    } else {
        0.0
    };

    // 3. Repeat-safe monotone anchor corridor + TKF transitions
    let aa_x: Vec<u8> = gx.codons.iter().map(|c| c.aa).collect();
    let aa_y: Vec<u8> = gy.codons.iter().map(|c| c.aa).collect();
    let band = BandCorridor::from_anchors(
        lx,
        ly,
        &aa_x,
        &aa_y,
        dist.tau_aa,
        cfg.full_grid_max_cells,
    );
    let tkf = TkfHmmParams::from_tau_aa(dist.tau_aa);

    // 4. Banded 5-state double-affine Forward-Backward with automatic leakage widening
    let res = banded_pair_hmm_with_autowiden(
        lx,
        ly,
        band,
        &stx.gap_perm,
        &sty.gap_perm,
        tkf,
        cfg.min_posterior,
        cfg.max_row_entries,
        cfg.band_leak_tol,
        cfg.max_band_widen_steps,
        |i, j| {
            let base = psm.score_obs(ox[i], oy[j], gcode) as f64;
            if use_struct_emit {
                base + w_st_f64 * (stx.similarity(i, sty, j) as f64) - c_struct
            } else {
                base
            }
        },
    );

    let csr_xy = res.csr_xy;
    let csr_yx = csr_xy.transpose_with_unaligned(ly, &res.unaligned_y);
    let (csr_ab, csr_ba) = if !swap {
        (csr_xy, csr_yx)
    } else {
        (csr_yx, csr_xy)
    };

    PairHmmV2Output {
        csr_ab,
        csr_ba,
        dist,
        z_fwd: res.z_fwd,
        z_bwd: res.z_bwd,
        max_edge_leak: res.max_edge_leak,
    }
}

// ============================================================================
// Wave B Backward-Compatible v0.1 Pair-HMM API (preserved verbatim)
// ============================================================================

#[inline]
fn log_add(a: f64, b: f64) -> f64 {
    log_add_exact_f64(a, b)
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

/// Sparse representation of pairwise posterior matrix `P_XY(i ~ j)` (legacy v0.1 format).
/// `rows[i]` contains sorted `(j, prob)` pairs for residue `i` in sequence X.
#[derive(Clone, Debug)]
pub struct SparsePosterior {
    pub lx: usize,
    pub ly: usize,
    pub rows: Vec<Vec<(u32, f32)>>,
}

/// Compatibility alias for `SparsePosterior`.
pub type SparsePostMatrix = SparsePosterior;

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

/// All computed pairwise posteriors, explicit unaligned posteriors, and ML distances (v0.1).
pub struct AllPairData {
    pub n: usize,
    pub posteriors: Vec<SparsePosterior>,
    pub unaligned: Vec<Vec<f32>>,
    pub aa_dists: Vec<f64>,
    pub codon_dists: Vec<f64>,
}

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
        let ax = (aa_x[i - 1] as usize).min(21);
        let row = i * w;
        let prow = (i - 1) * w;
        for j in 1..=ly {
            let ay = (aa_y[j - 1] as usize).min(21);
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

#[inline]
fn fm_safe(b: f64, e: f64) -> f64 {
    if b == NEG_INF {
        NEG_INF
    } else {
        b + e
    }
}

/// Legacy v0.1 5-state double-affine Pair-HMM Forward-Backward (preserved for Wave B tests).
#[allow(clippy::too_many_arguments)]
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
        let dl = (params.delta_long * phi * mult).clamp(1e-5, 0.08);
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
        let dl = (params.delta_long * phi * mult).clamp(1e-5, 0.08);
        d_sy[i] = ds;
        d_ly[i] = dl;
        ld_sy[i] = ds.ln();
        ld_ly[i] = dl.ln();
    }

    let l_eps_s = params.eps_short.ln();
    let l_one_minus_eps_s = (1.0 - params.eps_short).ln();
    let l_eps_l = params.eps_long.ln();
    let l_one_minus_eps_l = (1.0 - params.eps_long).ln();

    let w = ly + 1;
    let n_cells = (lx + 1) * w;

    let mut fm = vec![NEG_INF; n_cells];
    let mut fixs = vec![NEG_INF; n_cells];
    let mut fixl = vec![NEG_INF; n_cells];
    let mut fiys = vec![NEG_INF; n_cells];
    let mut fiyl = vec![NEG_INF; n_cells];

    let log_tmm = |i: usize, j: usize| -> f64 {
        (1.0 - d_sx[j] - d_lx[j] - d_sy[i] - d_ly[i])
            .max(1e-4)
            .ln()
    };

    fm[0] = 0.0;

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

/// Computes all pairwise posteriors, unaligned posteriors, and ML distances in parallel (v0.1).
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
