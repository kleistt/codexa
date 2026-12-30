use std::collections::BTreeMap;

use rayon::prelude::*;

use crate::discovery::sketch::{chain_fenwick_exact, translate_3frames, HomologyField, OrientedSeq};
use crate::discovery::spliced_viterbi::{IntronLengthPrior, N_INTRON_PH};
use crate::genetic_code::{
    base_to_idx, codon64_index, idx_to_base, BoundaryKind, CodonSpan, DiscoveredGene, ExonInterval,
    FrameshiftEvent, FrameshiftKind, GeneticCode, IntronSpan, SpliceClass, AA_STOP, NUM_AA,
};
use crate::models::codon_ctmc::{DualEvolutionModel, FamilyCodonModel};
use crate::models::signals::{CodingPotential, SpliceSignals};
use crate::models::vtml_lg::LG_PI;

const SC_U2_GTAG: u8 = 0;
const SC_U2_GCAG: u8 = 1;
const SC_U12_ATAC: u8 = 2;
const SC_U12_GTAG: u8 = 3;

#[inline]
fn splice_class_from_id(id: u8) -> SpliceClass {
    match id & 3 {
        SC_U2_GCAG => SpliceClass::U2GcAg,
        SC_U12_ATAC => SpliceClass::U12AtAc,
        SC_U12_GTAG => SpliceClass::U12GtAg,
        _ => SpliceClass::U2GtAg,
    }
}

/// Configuration for v0.2 Stage 2.6–2.7 Corridor-Banded Semi-Local Pass-2 Profile Refinement.
#[derive(Clone, Copy, Debug)]
pub struct Pass2Config {
    pub allow_splicing: bool,
    pub allow_u12: bool,
    pub allow_frameshifts: bool,
    pub min_intron_override: Option<usize>,
    pub corridor_half_width: usize,
    pub exon_pad_bp: usize,
    pub max_iters: usize,
}

impl Default for Pass2Config {
    fn default() -> Self {
        Self {
            allow_splicing: true,
            allow_u12: true,
            allow_frameshifts: true,
            min_intron_override: None,
            corridor_half_width: 32,
            exon_pad_bp: 300,
            max_iters: 2,
        }
    }
}

/// Occupancy-weighted, clade-balanced Leave-One-Out Cohort Amino-Acid Profile (`spec_03` §8.1, `RT-19`).
struct CohortProfile {
    /// `col_scores[q][aa]` = occupancy-weighted log-odds `w_col[q] * S_lg_dirichlet(aa, q)`.
    col_scores: Vec<[f32; 22]>,
    /// Unweighted LG Dirichlet log-odds (used for seed scoring).
    col_raw: Vec<[f32; 20]>,
    /// Clade-weighted occupancy `rho[q] in (0, 1]`.
    #[allow(dead_code)]
    col_occ: Vec<f32>,
    /// Core confidence weight `w_col[q] = clip((rho[q] - 0.15)/0.45, 0, 1)`.
    w_col: Vec<f32>,
    /// Clade weight of non-partial siblings whose CDS starts at column `q`.
    sigma_start: Vec<f32>,
    /// Clade weight of non-partial siblings whose CDS ends at column `q`.
    sigma_stop: Vec<f32>,
    /// Cumulative occupancy-weighted 5' skip penalty `skip_5p[q] = sum_{k<q} 1.2 * w_col[k]`.
    skip_5p: Vec<f32>,
    /// Cumulative occupancy-weighted 3' skip penalty `skip_3p[q] = sum_{k>=q} 1.2 * w_col[k]`.
    skip_3p: Vec<f32>,
    /// True if all siblings covering column 0 are `ContigEdge`-truncated at 5' (`RT-19` N=2 fix).
    all_sibs_partial_5p: bool,
    /// True if all siblings covering the last column are `ContigEdge`-truncated at 3' (`RT-19` N=2 fix).
    all_sibs_partial_3p: bool,
}

fn consistent_seed_quality(
    gene: &DiscoveredGene,
    os: &OrientedSeq,
    hom: &HomologyField,
    coding_pot: &CodingPotential,
    gcode: &GeneticCode,
    cohort_has_hom: bool,
) -> f32 {
    let seq = &os.seq;
    let l = seq.len();
    let base_c = if cohort_has_hom { -1.20f32 } else { 0.35f32 };
    let mut sum = 0.0f32;
    for tok in &gene.codons {
        if tok.real_mask == 0b111 {
            let p0 = tok.oriented_positions[0];
            if p0 + 3 <= l
                && tok.oriented_positions[1] == p0 + 1
                && tok.oriented_positions[2] == p0 + 2
            {
                let r = p0 % 3;
                let c = p0 / 3;
                let h = if cohort_has_hom && c < hom.score[r].len() {
                    1.05 * hom.score[r][c] + 1.15 * hom.wobble[r][c]
                } else {
                    0.0
                };
                let dc = if cohort_has_hom { 0.48 } else { 1.20 } * coding_pot.score_codon(seq, p0);
                sum += h + dc + base_c;
            }
        }
    }
    let intr_pen = if gcode.id == 6 { 1.0f32 } else { 3.5f32 };
    let part_pen = 20.0 * (usize::from(gene.partial_5p) + usize::from(gene.partial_3p)) as f32;
    sum -= 50.0 * (gene.frameshifts.len() as f32);
    sum -= intr_pen * (gene.introns.len() as f32);
    sum -= part_pen;
    sum / (gene.codons.len() as f32 + 15.0)
}

impl CohortProfile {
    fn build_leave_one_out(
        genes: &[DiscoveredGene],
        seed_quality: &[f32],
        exclude_idx: usize,
        aa_lo_fn: &dyn Fn(f64) -> [f32; NUM_AA * NUM_AA],
        aa_pi: &[f64; NUM_AA],
        seed_mat: &[[f32; 22]; 22],
        pair_t_hint: f64,
        prefer_zero_fs: bool,
    ) -> Option<Self> {
        let sibs: Vec<usize> = (0..genes.len())
            .filter(|&i| i != exclude_idx && genes[i].codons.len() >= 6)
            .collect();
        if sibs.is_empty() {
            return None;
        }

        // Select up to 16 diverse siblings deterministically if cohort is large
        let selected_sibs: Vec<usize> = if sibs.len() <= 16 {
            sibs
        } else {
            let mut out = Vec::with_capacity(16);
            let step = sibs.len() as f64 / 16.0;
            for k in 0..16 {
                let idx = ((k as f64 * step) as usize).min(sibs.len() - 1);
                out.push(sibs[idx]);
            }
            out
        };

        let ns = selected_sibs.len();
        let sib_aas: Vec<Vec<u8>> = selected_sibs
            .iter()
            .map(|&i| genes[i].aa_sequence())
            .collect();

        // Pick core reference seed sibling near median length using the scale-consistent
        // homology+dicodon quality score (never mixes Pass-1 and Pass-2 total_score scales, M6).
        let mut lens: Vec<usize> = selected_sibs
            .iter()
            .map(|&i| genes[i].codons.len())
            .collect();
        lens.sort_unstable();
        let med_len = lens[lens.len() / 2];
        let min_l = ((med_len as f32) * 0.60) as usize;
        let max_l = (((med_len as f32) * 1.50) as usize).max(med_len + 10);

        let mut cand_pos: Vec<usize> = (0..ns)
            .filter(|&k| {
                let cl = genes[selected_sibs[k]].codons.len();
                cl >= min_l && cl <= max_l
            })
            .collect();
        if cand_pos.is_empty() {
            cand_pos = (0..ns).collect();
        }
        cand_pos.sort_by(|&pa, &pb| {
            let ia = selected_sibs[pa];
            let ib = selected_sibs[pb];
            let fs_ord = if prefer_zero_fs {
                genes[ia].frameshifts.len().cmp(&genes[ib].frameshifts.len())
            } else {
                std::cmp::Ordering::Equal
            };
            fs_ord
                .then_with(|| seed_quality[ib].total_cmp(&seed_quality[ia]))
                .then_with(|| ia.cmp(&ib))
        });
        let seed_idx = selected_sibs[cand_pos[0]];
        let seed_aa = &sib_aas[cand_pos[0]];
        let m_len = seed_aa.len();
        if m_len < 6 {
            return None;
        }

        // Compute deterministic clade weights (distance-based so duplicates don't dominate)
        let mut clade_w = vec![1.0f32 / ns as f32; ns];
        if ns >= 3 {
            let mut raw_w = vec![0.0f64; ns];
            for a in 0..ns {
                let mut d_sum = 0.0f64;
                for b in 0..ns {
                    if a != b {
                        d_sum += quick_kmer_dist(&sib_aas[a], &sib_aas[b]);
                    }
                }
                raw_w[a] = (d_sum / (ns - 1) as f64).max(0.05);
            }
            let tot: f64 = raw_w.iter().sum();
            for a in 0..ns {
                clade_w[a] = (raw_w[a] / tot.max(1e-12)) as f32;
            }
        }

        let mut counts = vec![[0.0f32; NUM_AA]; m_len];
        let mut occ = vec![0.0f32; m_len];
        let mut sigma_start = vec![0.0f32; m_len];
        let mut sigma_stop = vec![0.0f32; m_len];
        let mut total_w = 0.0f32;
        let mut any_complete_5p = false;
        let mut any_complete_3p = false;
        let mut any_edge_5p = false;
        let mut any_edge_3p = false;

        for (si_pos, &si) in selected_sibs.iter().enumerate() {
            let w_s = clade_w[si_pos];
            let g = &genes[si];
            let qa = &sib_aas[si_pos];
            if si == seed_idx {
                for (pos, &aa) in seed_aa.iter().enumerate() {
                    if aa < 20 {
                        counts[pos][aa as usize] += w_s;
                    }
                    occ[pos] += w_s;
                }
                if !g.partial_5p {
                    sigma_start[0] += w_s;
                    any_complete_5p = true;
                } else if g.boundary_5p == BoundaryKind::ContigEdge {
                    any_edge_5p = true;
                }
                if !g.partial_3p {
                    sigma_stop[m_len - 1] += w_s;
                    any_complete_3p = true;
                } else if g.boundary_3p == BoundaryKind::ContigEdge {
                    any_edge_3p = true;
                }
                total_w += w_s;
                continue;
            }

            if qa.len() < 6 {
                continue;
            }
            let mapping = banded_global_map(&seed_aa, qa, seed_mat);
            let mut matched = 0usize;
            let mut first_col: Option<usize> = None;
            let mut last_col: Option<usize> = None;
            for (sc_pos, q_opt) in mapping.into_iter().enumerate() {
                if let Some(qp) = q_opt {
                    let aa = qa[qp];
                    if aa < 20 {
                        counts[sc_pos][aa as usize] += w_s;
                    }
                    occ[sc_pos] += w_s;
                    matched += 1;
                    if first_col.is_none() {
                        first_col = Some(sc_pos);
                    }
                    last_col = Some(sc_pos);
                }
            }
            if matched >= 6 {
                total_w += w_s;
                if let Some(fc) = first_col {
                    if !g.partial_5p {
                        sigma_start[fc] += w_s;
                        if fc <= 2 {
                            any_complete_5p = true;
                        }
                    } else if g.boundary_5p == BoundaryKind::ContigEdge && fc <= 2 {
                        any_edge_5p = true;
                    }
                }
                if let Some(lc) = last_col {
                    if !g.partial_3p {
                        sigma_stop[lc] += w_s;
                        if lc + 3 >= m_len {
                            any_complete_3p = true;
                        }
                    } else if g.boundary_3p == BoundaryKind::ContigEdge && lc + 3 >= m_len {
                        any_edge_3p = true;
                    }
                }
            }
        }

        if total_w <= 0.0 {
            return None;
        }

        // For N == 2 (1 sibling), use evolutionary-distance-conditioned LG matrix (`spec_03` §7.5)
        let t_prof = if ns == 1 {
            pair_t_hint.clamp(0.15, 2.20)
        } else {
            0.85
        };
        let lo_bg = aa_lo_fn(t_prof);

        let mut col_scores = Vec::with_capacity(m_len);
        let mut col_raw = Vec::with_capacity(m_len);
        let mut col_occ = Vec::with_capacity(m_len);
        let mut w_col = Vec::with_capacity(m_len);
        let mut norm_s_start = Vec::with_capacity(m_len);
        let mut norm_s_stop = Vec::with_capacity(m_len);

        // Effective sample size for Dirichlet smoothing (gentle pseudocount so conserved sites shine)
        let eff_n_scale = (ns as f64).min(8.0);
        let prior_w = if ns == 1 { 0.35f64 } else { 0.90f64 };

        for q in 0..m_len {
            let rho = (occ[q] / total_w).clamp(0.0, 1.0);
            let wc = if ns == 1 {
                1.0f32
            } else {
                ((rho - 0.15) / 0.45).clamp(0.0, 1.0)
            };

            let c_tot: f32 = counts[q].iter().sum();
            let mut raw = [0.0f32; NUM_AA];
            let mut sc = [0.0f32; 22];
            if c_tot > 0.0 {
                let eff_n = (c_tot as f64 / total_w as f64) * eff_n_scale;
                for a in 0..NUM_AA {
                    let mut p_exp = 0.0f64;
                    for b in 0..NUM_AA {
                        if counts[q][b] > 0.0 {
                            let lr = lo_bg[a * NUM_AA + b] as f64;
                            p_exp +=
                                (counts[q][b] as f64 / c_tot as f64) * (aa_pi[a] * lr.exp());
                        }
                    }
                    let p_hat = (eff_n * p_exp + prior_w * aa_pi[a]) / (eff_n + prior_w);
                    let val = (p_hat / aa_pi[a].max(1e-12))
                        .max(1e-5)
                        .ln()
                        .clamp(-4.5, 4.2) as f32;
                    raw[a] = val;
                    sc[a] = wc * val;
                }
            }
            sc[20] = -14.0; // stop
            sc[21] = -0.25 * wc; // unknown

            col_scores.push(sc);
            col_raw.push(raw);
            col_occ.push(rho);
            w_col.push(wc);
            norm_s_start.push((sigma_start[q] / total_w).clamp(0.0, 1.0));
            norm_s_stop.push((sigma_stop[q] / total_w).clamp(0.0, 1.0));
        }

        let mut skip_5p = vec![0.0f32; m_len + 1];
        for q in 0..m_len {
            skip_5p[q + 1] = skip_5p[q] + 1.2 * w_col[q];
        }
        let mut skip_3p = vec![0.0f32; m_len + 1];
        for q in (0..m_len).rev() {
            skip_3p[q] = skip_3p[q + 1] + 1.2 * w_col[q];
        }

        Some(Self {
            col_scores,
            col_raw,
            col_occ,
            w_col,
            sigma_start: norm_s_start,
            sigma_stop: norm_s_stop,
            skip_5p,
            skip_3p,
            all_sibs_partial_5p: !any_complete_5p && any_edge_5p,
            all_sibs_partial_3p: !any_complete_3p && any_edge_3p,
        })
    }

    #[inline]
    fn len(&self) -> usize {
        self.col_scores.len()
    }

    /// Exact marginalized emission score for `-1` deletion partial codon (`spec_03` §7.2):
    /// evaluates missing slots `s in {0, 1, 2}` over all 4 ACGT completions excluding stops,
    /// returning `(best_score, best_missing_slot)` without fabricating any base.
    #[inline]
    fn score_del1(&self, b0: u8, b1: u8, col: usize, gcode: &GeneticCode) -> (f32, u8) {
        let cs = &self.col_scores[col];
        let mut best_sc = f32::NEG_INFINITY;
        let mut best_slot = 2u8;
        for slot in 0..3u8 {
            let mut sum_exp = 0.0f64;
            let mut n_valid = 0usize;
            for x in 0..4u8 {
                let bx = idx_to_base(x);
                let (c0, c1, c2) = match slot {
                    0 => (bx, b0, b1),
                    1 => (b0, bx, b1),
                    _ => (b0, b1, bx),
                };
                let aa = gcode.translate_codon(c0, c1, c2);
                if aa < 20 {
                    sum_exp += (cs[aa as usize] as f64).exp();
                    n_valid += 1;
                }
            }
            let sc = if n_valid > 0 {
                (sum_exp / n_valid as f64).max(1e-12).ln() as f32
            } else {
                -3.0
            };
            if sc > best_sc {
                best_sc = sc;
                best_slot = slot;
            }
        }
        (best_sc, best_slot)
    }

    /// Exact marginalized emission score for `-2` deletion partial codon (`spec_03` §7.2):
    /// evaluates surviving slots `s in {0, 1, 2}` over all 16 ACGT pairs excluding stops,
    /// returning `(best_score, best_surviving_slot)` without fabricating any base.
    #[inline]
    fn score_del2(&self, b0: u8, col: usize, gcode: &GeneticCode) -> (f32, u8) {
        let cs = &self.col_scores[col];
        let mut best_sc = f32::NEG_INFINITY;
        let mut best_slot = 0u8;
        for slot in 0..3u8 {
            let mut sum_exp = 0.0f64;
            let mut n_valid = 0usize;
            for x in 0..4u8 {
                let bx = idx_to_base(x);
                for y in 0..4u8 {
                    let by = idx_to_base(y);
                    let (c0, c1, c2) = match slot {
                        0 => (b0, bx, by),
                        1 => (bx, b0, by),
                        _ => (bx, by, b0),
                    };
                    let aa = gcode.translate_codon(c0, c1, c2);
                    if aa < 20 {
                        sum_exp += (cs[aa as usize] as f64).exp();
                        n_valid += 1;
                    }
                }
            }
            let sc = if n_valid > 0 {
                (sum_exp / n_valid as f64).max(1e-12).ln() as f32
            } else {
                -3.0
            };
            if sc > best_sc {
                best_sc = sc;
                best_slot = slot;
            }
        }
        (best_sc, best_slot)
    }
}

/// Fast deterministic 3-mer AA distance for GSC sibling clade weighting.
fn quick_kmer_dist(a: &[u8], b: &[u8]) -> f64 {
    if a.len() < 3 || b.len() < 3 {
        return 1.0;
    }
    let encode = |s: &[u8]| -> Vec<u16> {
        let mut v = Vec::with_capacity(s.len().saturating_sub(2));
        for w in s.windows(3) {
            if w[0] < 20 && w[1] < 20 && w[2] < 20 {
                v.push((w[0] as u16) * 400 + (w[1] as u16) * 20 + (w[2] as u16));
            }
        }
        v.sort_unstable();
        v.dedup();
        v
    };
    let va = encode(a);
    let vb = encode(b);
    if va.is_empty() || vb.is_empty() {
        return 1.0;
    }
    let mut i = 0usize;
    let mut j = 0usize;
    let mut inter = 0usize;
    while i < va.len() && j < vb.len() {
        if va[i] == vb[j] {
            inter += 1;
            i += 1;
            j += 1;
        } else if va[i] < vb[j] {
            i += 1;
        } else {
            j += 1;
        }
    }
    let denom = va.len().min(vb.len()).max(1) as f64;
    let frac = (inter as f64 / denom).clamp(0.01, 1.0);
    (-frac.powf(1.0 / 3.0).ln()).clamp(0.02, 3.0)
}

/// Banded affine-gap Needleman-Wunsch protein mapping (`O(M * band)` so `L = 3,000` runs in `< 2 ms`).
fn banded_global_map(a: &[u8], b: &[u8], smat: &[[f32; 22]; 22]) -> Vec<Option<usize>> {
    let m = a.len();
    let n = b.len();
    if m == 0 || n == 0 {
        return vec![None; m];
    }
    let diff = m.abs_diff(n);
    let half_band = if m * n <= 250_000 {
        m.max(n) + 1
    } else {
        (diff + 96).min(m.max(n) + 1)
    };
    let bw = (2 * half_band + 1).min(n + 1);
    let gap_o = -2.8f32;
    let gap_e = -0.35f32;
    let neg = -1e9f32;

    let band_bounds = |i: usize| -> (usize, usize) {
        let center = (i * n) / m.max(1);
        let lo = center.saturating_sub(half_band);
        let hi = (center + half_band).min(n);
        (lo, hi)
    };

    let mut dm_prev = vec![neg; bw];
    let mut dx_prev = vec![neg; bw];
    let mut dy_prev = vec![neg; bw];
    let mut dm_cur = vec![neg; bw];
    let mut dx_cur = vec![neg; bw];
    let mut dy_cur = vec![neg; bw];

    let mut tb = vec![0u8; (m + 1) * bw];
    let mut row_lo = vec![0usize; m + 1];
    let mut row_hi = vec![0usize; m + 1];

    let (lo0, hi0) = band_bounds(0);
    row_lo[0] = lo0;
    row_hi[0] = hi0;
    if lo0 == 0 {
        dm_prev[0] = 0.0;
    }
    for j in lo0.max(1)..=hi0 {
        dy_prev[j - lo0] = gap_o + (j as f32 - 1.0) * gap_e;
        tb[j - lo0] = 3;
    }

    for i in 1..=m {
        let (lo, hi) = band_bounds(i);
        row_lo[i] = lo;
        row_hi[i] = hi;
        let (plo, phi) = (row_lo[i - 1], row_hi[i - 1]);
        let aa = a[i - 1] as usize;

        for x in &mut dm_cur[..=(hi - lo)] {
            *x = neg;
        }
        for x in &mut dx_cur[..=(hi - lo)] {
            *x = neg;
        }
        for x in &mut dy_cur[..=(hi - lo)] {
            *x = neg;
        }

        for j in lo..=hi {
            let k = j - lo;
            if j == 0 {
                dx_cur[k] = gap_o + (i as f32 - 1.0) * gap_e;
                tb[i * bw + k] = 2;
                continue;
            }
            let ab = b[j - 1] as usize;
            let mut m_val = neg;
            if j - 1 >= plo && j - 1 <= phi {
                let pk = (j - 1) - plo;
                let diag = dm_prev[pk].max(dx_prev[pk]).max(dy_prev[pk]);
                if diag > neg * 0.5 {
                    m_val = diag + smat[aa][ab];
                }
            }
            let mut x_val = neg;
            if j >= plo && j <= phi {
                let pk = j - plo;
                x_val = (dm_prev[pk] + gap_o).max(dx_prev[pk] + gap_e);
            }
            let mut y_val = neg;
            if j > lo {
                y_val = (dm_cur[k - 1] + gap_o).max(dy_cur[k - 1] + gap_e);
            }
            dm_cur[k] = m_val;
            dx_cur[k] = x_val;
            dy_cur[k] = y_val;

            tb[i * bw + k] = if m_val >= x_val && m_val >= y_val {
                1
            } else if x_val >= y_val {
                2
            } else {
                3
            };
        }

        std::mem::swap(&mut dm_prev, &mut dm_cur);
        std::mem::swap(&mut dx_prev, &mut dx_cur);
        std::mem::swap(&mut dy_prev, &mut dy_cur);
    }

    let mut map = vec![None; m];
    let mut i = m;
    let mut j = n;
    while i > 0 || j > 0 {
        let lo = row_lo[i];
        let hi = row_hi[i];
        if j < lo || j > hi {
            if i > 0 {
                i -= 1;
            } else {
                j -= 1;
            }
            continue;
        }
        let dir = tb[i * bw + (j - lo)];
        if i > 0 && j > 0 && dir == 1 {
            map[i - 1] = Some(j - 1);
            i -= 1;
            j -= 1;
        } else if i > 0 && (j == 0 || dir == 2) {
            i -= 1;
        } else if j > 0 {
            j -= 1;
        } else {
            break;
        }
    }
    map
}

/// Banded protein-to-profile alignment returning for each Pass-1 codon index `j` its aligned
/// 0-based profile column `Option<usize>`.
fn align_p1_to_profile(aas: &[u8], prof: &CohortProfile) -> Vec<Option<usize>> {
    let q_len = prof.len();
    let n = aas.len();
    if q_len == 0 || n == 0 {
        return vec![None; n];
    }
    let half_band = if q_len * n <= 300_000 {
        q_len.max(n) + 1
    } else {
        (q_len.abs_diff(n) + 96).min(q_len.max(n) + 1)
    };
    let bw = (2 * half_band + 1).min(n + 1);
    let gap_o = -3.2f32;
    let gap_e = -0.35f32;
    let neg = -1e9f32;

    let band_bounds = |q: usize| -> (usize, usize) {
        let center = (q * n) / q_len.max(1);
        let lo = center.saturating_sub(half_band);
        let hi = (center + half_band).min(n);
        (lo, hi)
    };

    let mut dm_prev = vec![neg; bw];
    let mut dx_prev = vec![neg; bw];
    let mut dy_prev = vec![neg; bw];
    let mut dm_cur = vec![neg; bw];
    let mut dx_cur = vec![neg; bw];
    let mut dy_cur = vec![neg; bw];

    let mut tb = vec![0u8; (q_len + 1) * bw];
    let mut row_lo = vec![0usize; q_len + 1];
    let mut row_hi = vec![0usize; q_len + 1];

    let (lo0, hi0) = band_bounds(0);
    row_lo[0] = lo0;
    row_hi[0] = hi0;
    if lo0 == 0 {
        dm_prev[0] = 0.0;
    }
    for j in lo0.max(1)..=hi0 {
        dy_prev[j - lo0] = -0.25 * (j as f32); // gentle semi-local 5' extension
        tb[j - lo0] = 3;
    }

    for q in 1..=q_len {
        let (lo, hi) = band_bounds(q);
        row_lo[q] = lo;
        row_hi[q] = hi;
        let (plo, phi) = (row_lo[q - 1], row_hi[q - 1]);
        let cs = &prof.col_scores[q - 1];
        let wc = prof.w_col[q - 1].max(0.15);

        for x in &mut dm_cur[..=(hi - lo)] {
            *x = neg;
        }
        for x in &mut dx_cur[..=(hi - lo)] {
            *x = neg;
        }
        for x in &mut dy_cur[..=(hi - lo)] {
            *x = neg;
        }

        for j in lo..=hi {
            let k = j - lo;
            if j == 0 {
                dx_cur[k] = -prof.skip_5p[q];
                tb[q * bw + k] = 2;
                continue;
            }
            let aa = aas[j - 1] as usize;
            let mut m_val = neg;
            if j - 1 >= plo && j - 1 <= phi {
                let pk = (j - 1) - plo;
                let diag = dm_prev[pk].max(dx_prev[pk]).max(dy_prev[pk]);
                if diag > neg * 0.5 {
                    m_val = diag + cs[aa.min(21)];
                }
            }
            let mut x_val = neg;
            if j >= plo && j <= phi {
                let pk = j - plo;
                x_val = (dm_prev[pk] + gap_o * wc).max(dx_prev[pk] + gap_e * wc);
            }
            let mut y_val = neg;
            if j > lo {
                y_val = (dm_cur[k - 1] + gap_o).max(dy_cur[k - 1] + gap_e);
            }
            dm_cur[k] = m_val;
            dx_cur[k] = x_val;
            dy_cur[k] = y_val;
            tb[q * bw + k] = if m_val >= x_val && m_val >= y_val {
                1
            } else if x_val >= y_val {
                2
            } else {
                3
            };
        }
        std::mem::swap(&mut dm_prev, &mut dm_cur);
        std::mem::swap(&mut dx_prev, &mut dx_cur);
        std::mem::swap(&mut dy_prev, &mut dy_cur);
    }

    let mut cod_to_col = vec![None; n];
    let mut q = q_len;
    let mut j = n;
    while q > 0 || j > 0 {
        let lo = row_lo[q];
        let hi = row_hi[q];
        if j < lo || j > hi {
            if q > 0 {
                q -= 1;
            } else {
                j -= 1;
            }
            continue;
        }
        let dir = tb[q * bw + (j - lo)];
        if q > 0 && j > 0 && dir == 1 {
            cod_to_col[j - 1] = Some(q - 1);
            q -= 1;
            j -= 1;
        } else if q > 0 && (j == 0 || dir == 2) {
            q -= 1;
        } else if j > 0 {
            j -= 1;
        } else {
            break;
        }
    }
    cod_to_col
}

// ============================================================================
// Corridor Blocks, Profile-PSSM Seeding & 9-Phase Micro-Exon Scanner (`RT-16`)
// ============================================================================

#[derive(Clone, Debug)]
struct CorridorBlock {
    g_start: usize,
    g_end: usize, // inclusive
    l_min: Vec<usize>, // 1..=q_len
    l_max: Vec<usize>, // 1..=q_len
    row_offset: Vec<usize>,
    total_cells: usize,
}

#[derive(Clone, Copy)]
struct IslandSpan {
    g_s: usize,
    g_e: usize,
    l_s: usize, // 0-based inclusive
    l_e: usize, // 0-based inclusive
}

/// Builds active corridor blocks covering Pass-1 anchors, profile-PSSM seed hits, and
/// exhaustive 9-phase intron-gap micro-exon islands (`spec_03` §8.2, `RT-16`).
#[allow(clippy::too_many_arguments)]
fn build_corridor_blocks(
    seq: &[u8],
    gene_p1: &DiscoveredGene,
    prof: &CohortProfile,
    gcode: &GeneticCode,
    signals: &SpliceSignals,
    len_prior: &IntronLengthPrior,
    cfg: &Pass2Config,
    win_lo: usize,
    win_hi: usize,
    u2_donor_sc: &[f32],
    u2_acc_sc: &[f32],
    u12_don_sc: &[f32],
    u12_acc_atac: &[f32],
    u12_acc_gtag: &[f32],
) -> Vec<CorridorBlock> {
    let l = seq.len();
    let q_len = prof.len();
    let win_span = win_hi.saturating_sub(win_lo);

    // Auto-full mode only on compact loci (<= 180k cells); larger loci use O(G_corr * W) corridor banding!
    if win_span.saturating_mul(q_len) <= 180_000 {
        let len_g = win_hi - win_lo + 1;
        let mut row_offset = Vec::with_capacity(len_g);
        for i in 0..len_g {
            row_offset.push(i * q_len);
        }
        return vec![CorridorBlock {
            g_start: win_lo,
            g_end: win_hi,
            l_min: vec![1; len_g],
            l_max: vec![q_len; len_g],
            row_offset,
            total_cells: len_g * q_len,
        }];
    }

    // Phase 1: Project Pass-1 codons onto profile columns to extract exon anchors
    let p1_aas = gene_p1.aa_sequence();
    let cod_to_col = align_p1_to_profile(&p1_aas, prof);
    let aligned_p1_cols = cod_to_col.iter().filter(|x| x.is_some()).count();

    let mut anchors: Vec<(usize, usize, usize, usize, f64)> = Vec::new();
    let mut run_gs = 0usize;
    let mut run_ge = 0usize;
    let mut run_ls = 0usize;
    let mut run_le = 0usize;
    let mut run_w = 0.0f64;
    let mut in_run = false;

    for (ci, col_opt) in cod_to_col.iter().enumerate() {
        let Some(col) = *col_opt else {
            if in_run && run_ge > run_gs {
                anchors.push((run_gs, run_ge, run_ls, run_le, run_w.max(6.0)));
                in_run = false;
            }
            continue;
        };
        let tok = &gene_p1.codons[ci];
        let g_pos = tok.oriented_positions[0];
        let g_end = tok.oriented_positions[2].max(g_pos) + 1;
        if g_pos < win_lo || g_end > win_hi {
            continue;
        }
        if in_run && g_pos <= run_ge + 12 && col >= run_le && col <= run_le + 4 {
            run_ge = g_end;
            run_le = col;
            run_w += 2.5;
        } else {
            if in_run && run_ge > run_gs {
                anchors.push((run_gs, run_ge, run_ls, run_le, run_w.max(6.0)));
            }
            run_gs = g_pos;
            run_ge = g_end;
            run_ls = col;
            run_le = col;
            run_w = 4.0;
            in_run = true;
        }
    }
    if in_run && run_ge > run_gs {
        anchors.push((run_gs, run_ge, run_ls, run_le, run_w.max(6.0)));
    }

    // Profile-PSSM 3-mer seeding across genome (expanded S3 fallback if Pass-1 coverage < 50%, RT-16!)
    let low_cov = aligned_p1_cols * 2 < q_len;
    if q_len >= 3 {
        let top_k_per_col = if low_cov { 3usize } else { 2usize };
        let mut prof_3mer: Vec<Vec<u16>> = vec![Vec::new(); 8000];
        for q in 0..=(q_len - 3) {
            if prof.w_col[q] + prof.w_col[q + 1] + prof.w_col[q + 2] < 1.2 {
                continue;
            }
            let top_aas = |col: usize| -> Vec<(u8, f32)> {
                let mut v: Vec<(u8, f32)> = (0..NUM_AA as u8)
                    .map(|a| (a, prof.col_raw[col][a as usize]))
                    .collect();
                v.sort_by(|x, y| y.1.total_cmp(&x.1).then_with(|| x.0.cmp(&y.0)));
                v.truncate(top_k_per_col);
                v
            };
            let t0 = top_aas(q);
            let t1 = top_aas(q + 1);
            let t2 = top_aas(q + 2);
            let min_sc = if low_cov { 4.2f32 } else { 5.4f32 };
            for &(a0, s0) in &t0 {
                for &(a1, s1) in &t1 {
                    for &(a2, s2) in &t2 {
                        if s0 + s1 + s2 >= min_sc {
                            let k = (a0 as usize) * 400 + (a1 as usize) * 20 + (a2 as usize);
                            if prof_3mer[k].len() < 16 {
                                prof_3mer[k].push(q as u16);
                            }
                        }
                    }
                }
            }
        }

        let frames = translate_3frames(&seq[win_lo..win_hi], gcode);
        for r in 0..3usize {
            let f = &frames[r];
            if f.len() < 3 {
                continue;
            }
            let mut last_end = 0usize;
            for c in 0..=(f.len() - 3) {
                let (a0, a1, a2) = (f[c], f[c + 1], f[c + 2]);
                if a0 >= 20 || a1 >= 20 || a2 >= 20 {
                    continue;
                }
                let key = (a0 as usize) * 400 + (a1 as usize) * 20 + (a2 as usize);
                if prof_3mer[key].is_empty() {
                    continue;
                }
                for &q0_u16 in &prof_3mer[key] {
                    let q0 = q0_u16 as usize;
                    if c < last_end {
                        continue;
                    }
                    // Ungapped X-drop extension against profile
                    let mut cur = 0.0f32;
                    let mut best_r = 0.0f32;
                    let mut br_len = 0usize;
                    let max_r = (f.len() - c).min(q_len - q0);
                    for d in 0..max_r {
                        let aa = f[c + d];
                        if aa == AA_STOP {
                            break;
                        }
                        cur += prof.col_scores[q0 + d][aa as usize];
                        if cur > best_r {
                            best_r = cur;
                            br_len = d + 1;
                        } else if best_r - cur > 7.5 {
                            break;
                        }
                    }
                    cur = 0.0;
                    let mut best_l = 0.0f32;
                    let mut bl_len = 0usize;
                    let max_l = c.min(q0);
                    for d in 1..=max_l {
                        let aa = f[c - d];
                        if aa == AA_STOP {
                            break;
                        }
                        cur += prof.col_scores[q0 - d][aa as usize];
                        if cur > best_l {
                            best_l = cur;
                            bl_len = d;
                        } else if best_l - cur > 7.5 {
                            break;
                        }
                    }
                    let tot_sc = best_l + best_r;
                    let seg = bl_len + br_len;
                    if seg >= 5 && tot_sc >= 9.0 {
                        let gs = win_lo + r + (c - bl_len) * 3;
                        let ge = win_lo + r + (c + br_len) * 3;
                        let ls = q0 - bl_len;
                        let le = q0 + br_len - 1;
                        anchors.push((gs, ge, ls, le, tot_sc as f64));
                        last_end = c + br_len;
                    }
                }
            }
        }
    }

    // Chain anchors into a collinear skeleton via exact O(A log A) Fenwick chaining
    let (_, skel_idxs) = chain_fenwick_exact(&anchors, 4.0, 1.0e-4);
    let mut skel: Vec<IslandSpan> = skel_idxs
        .into_iter()
        .map(|i| {
            let (gs, ge, ls, le, _) = anchors[i];
            IslandSpan {
                g_s: gs,
                g_e: ge,
                l_s: ls,
                l_e: le,
            }
        })
        .collect();

    // Fallback if skeleton empty: span Pass-1 gene coordinates
    if skel.is_empty() {
        let g0 = gene_p1.exons.first().map(|e| e.start).unwrap_or(win_lo);
        let g1 = gene_p1.exons.last().map(|e| e.end).unwrap_or(win_hi);
        skel.push(IslandSpan {
            g_s: g0.max(win_lo),
            g_e: g1.min(win_hi),
            l_s: 0,
            l_e: q_len.saturating_sub(1),
        });
    }

    let mut islands: Vec<IslandSpan> = Vec::new();
    for (idx, sp) in skel.iter().enumerate() {
        let pad = if idx == 0 || idx + 1 == skel.len() {
            cfg.exon_pad_bp * 2
        } else {
            cfg.exon_pad_bp
        };
        islands.push(IslandSpan {
            g_s: sp.g_s.saturating_sub(pad).max(win_lo),
            g_e: (sp.g_e + pad).min(win_hi),
            l_s: sp.l_s.saturating_sub(cfg.corridor_half_width),
            l_e: (sp.l_e + cfg.corridor_half_width).min(q_len.saturating_sub(1)),
        });
    }

    // Guarantee Pass-2's search corridor is always a strict superset of Pass-1's discovered exons
    // (prevents competing tandem-paralog PSSM anchors from masking out a valid Pass-1 exon).
    let p1_anchor_count = anchors
        .iter()
        .take_while(|&&(gs, ge, _, _, _)| {
            gene_p1
                .exons
                .iter()
                .any(|ex| gs >= ex.start.saturating_sub(6) && ge <= ex.end + 6)
        })
        .count();
    for &(gs, ge, ls, le, _) in anchors.iter().take(p1_anchor_count) {
        islands.push(IslandSpan {
            g_s: gs.saturating_sub(cfg.exon_pad_bp).max(win_lo),
            g_e: (ge + cfg.exon_pad_bp).min(win_hi),
            l_s: ls.saturating_sub(cfg.corridor_half_width),
            l_e: (le + cfg.corridor_half_width).min(q_len.saturating_sub(1)),
        });
    }
    for (ei, ex) in gene_p1.exons.iter().enumerate() {
        if ex.end <= win_lo || ex.start >= win_hi {
            continue;
        }
        let ex_gs = ex.start.max(win_lo);
        let ex_ge = ex.end.min(win_hi);
        let pad = if ei == 0 || ei + 1 == gene_p1.exons.len() {
            cfg.exon_pad_bp * 2
        } else {
            cfg.exon_pad_bp
        };
        // Find corresponding profile column range from cod_to_col if available, else full range.
        let mut ex_ls = usize::MAX;
        let mut ex_le = 0usize;
        for (ci, col_opt) in cod_to_col.iter().enumerate() {
            if let Some(col) = *col_opt {
                let p0 = gene_p1.codons[ci].oriented_positions[0];
                if p0 >= ex.start && p0 < ex.end {
                    ex_ls = ex_ls.min(col);
                    ex_le = ex_le.max(col);
                }
            }
        }
        let (ls_f, le_f) = if ex_ls <= ex_le {
            (
                ex_ls.saturating_sub(cfg.corridor_half_width),
                (ex_le + cfg.corridor_half_width).min(q_len.saturating_sub(1)),
            )
        } else {
            (0, q_len.saturating_sub(1))
        };
        islands.push(IslandSpan {
            g_s: ex_gs.saturating_sub(pad).max(win_lo),
            g_e: (ex_ge + pad).min(win_hi),
            l_s: ls_f,
            l_e: le_f,
        });
    }

    // Phase 2: Exhaustive 9-Phase Intron-Gap Micro-Exon Scanner (`RT-16` / `Patch U3`)
    if cfg.allow_splicing && skel.len() >= 2 {
        let d_min = len_prior.d_min;
        for w in skel.windows(2) {
            let left = w[0];
            let right = w[1];
            let delta_l = right.l_s.saturating_sub(left.l_e + 1);
            let g_gap = right.g_s.saturating_sub(left.g_e);
            if delta_l == 0 || g_gap <= 2 * d_min + 6 {
                continue;
            }
            let scan_lo = (left.g_e + d_min).min(win_hi);
            let scan_hi = right.g_s.saturating_sub(d_min).max(scan_lo);
            if scan_hi <= scan_lo + 3 {
                continue;
            }

            if delta_l <= 25 {
                let mut accs: Vec<(usize, f32)> = Vec::new();
                let mut dons: Vec<(usize, f32)> = Vec::new();
                for p in scan_lo..=scan_hi {
                    let mut best_a = u2_acc_sc[p];
                    if cfg.allow_u12 {
                        best_a = best_a.max(u12_acc_atac[p]).max(u12_acc_gtag[p]);
                    }
                    if best_a.is_finite() {
                        accs.push((p, best_a));
                    }
                    let mut best_d = u2_donor_sc[p];
                    if cfg.allow_u12 && u12_don_sc[p].is_finite() {
                        best_d = best_d.max(u12_don_sc[p]);
                    }
                    if best_d.is_finite() {
                        dons.push((p, best_d));
                    }
                }

                let max_mex = 3 * delta_l + 18;
                let col_lo = left.l_e + 1;
                let col_hi = right.l_s; // exclusive
                let mut cands: Vec<(f32, usize, usize)> = Vec::new();
                let mut d_start_idx = 0usize;

                for &(a, asc) in &accs {
                    while d_start_idx < dons.len() && dons[d_start_idx].0 < a + 3 {
                        d_start_idx += 1;
                    }
                    let mut di = d_start_idx;
                    while di < dons.len() && dons[di].0 <= a + max_mex {
                        let (d, dsc) = dons[di];
                        let ex_len = d - a;
                        let mut best_ph_sc = f32::NEG_INFINITY;

                        // Test ALL 9 (up_phase, dn_phase) split-codon combinations (`RT-16`!)
                        for up_ph in 0..3usize {
                            let lead = (3 - up_ph) % 3;
                            for dn_ph in 0..3usize {
                                let trail = dn_ph;
                                if ex_len < lead + trail || (ex_len - lead - trail) % 3 != 0 {
                                    continue;
                                }
                                let n_int = (ex_len - lead - trail) / 3;
                                let span_cols =
                                    n_int + usize::from(up_ph > 0) + usize::from(dn_ph > 0);
                                if span_cols == 0 || span_cols > delta_l + 4 {
                                    continue;
                                }
                                // Check stop-free interior codons & score best contiguous placement in [col_lo..col_hi)
                                let mut stop_free = true;
                                let mut int_aas = [0u8; 32];
                                let n_check = n_int.min(32);
                                for k in 0..n_check {
                                    let cp = a + lead + k * 3;
                                    let aa = gcode.translate_codon(seq[cp], seq[cp + 1], seq[cp + 2]);
                                    if aa == AA_STOP {
                                        stop_free = false;
                                        break;
                                    }
                                    int_aas[k] = aa;
                                }
                                if !stop_free {
                                    continue;
                                }

                                let mut prof_sc = 0.0f32;
                                if n_check > 0 && col_hi > col_lo {
                                    let avail = col_hi - col_lo;
                                    let mut best_off = f32::NEG_INFINITY;
                                    let max_off = avail.saturating_sub(n_check);
                                    for off in 0..=max_off {
                                        let mut s = 0.0f32;
                                        for k in 0..n_check.min(avail) {
                                            s += prof.col_scores[col_lo + off + k]
                                                [int_aas[k] as usize];
                                        }
                                        if s > best_off {
                                            best_off = s;
                                        }
                                    }
                                    if best_off.is_finite() {
                                        prof_sc = best_off;
                                    }
                                } else if n_check == 0 && col_lo < q_len {
                                    // Pure split-codon asymmetric micro-exon (3/4/5 bp): score partial bases!
                                    if lead == 2 && a + 2 <= l {
                                        let (s_d1, _) =
                                            prof.score_del1(seq[a], seq[a + 1], col_lo, gcode);
                                        prof_sc += 0.6 * s_d1;
                                    } else if trail == 2 && d >= 2 {
                                        let (s_d1, _) =
                                            prof.score_del1(seq[d - 2], seq[d - 1], col_lo, gcode);
                                        prof_sc += 0.6 * s_d1;
                                    }
                                }

                                let tot = prof_sc + 0.55 * (asc + dsc);
                                if tot > best_ph_sc {
                                    best_ph_sc = tot;
                                }
                            }
                        }

                        if best_ph_sc.is_finite() {
                            cands.push((best_ph_sc, a, d));
                        }
                        di += 1;
                    }
                }

                cands.sort_by(|x, y| {
                    y.0.total_cmp(&x.0)
                        .then_with(|| x.1.cmp(&y.1))
                        .then_with(|| x.2.cmp(&y.2))
                });
                let k_micro = (g_gap / 4000).clamp(16, 32);
                for &(_, a, d) in cands.iter().take(k_micro) {
                    islands.push(IslandSpan {
                        g_s: a.saturating_sub(24).max(win_lo),
                        g_e: (d + 24).min(win_hi),
                        l_s: left.l_e.saturating_sub(4),
                        l_e: (right.l_s + 4).min(q_len.saturating_sub(1)),
                    });
                }
            } else if g_gap <= 4000 {
                islands.push(IslandSpan {
                    g_s: scan_lo,
                    g_e: scan_hi,
                    l_s: left.l_e.saturating_sub(4),
                    l_e: (right.l_s + 4).min(q_len.saturating_sub(1)),
                });
            }
        }
    }

    // Merge overlapping or closely spaced islands (`gap <= d_opt + 10`) into disjoint CorridorBlocks
    islands.sort_by_key(|x| (x.g_s, x.g_e, x.l_s, x.l_e));
    let merge_gap = len_prior.d_opt + 10;
    let mut groups: Vec<(usize, usize, Vec<IslandSpan>)> = Vec::new();
    for isl in islands {
        if let Some(last) = groups.last_mut() {
            if isl.g_s <= last.1 + merge_gap {
                last.1 = last.1.max(isl.g_e);
                last.2.push(isl);
                continue;
            }
        }
        groups.push((isl.g_s, isl.g_e, vec![isl]));
    }

    // Ensure 5' and 3' contig edges are included if close to first/last block
    let _ = signals;
    let mut blocks: Vec<CorridorBlock> = Vec::with_capacity(groups.len());
    for (gs, ge, grp) in groups {
        let len_g = ge - gs + 1;
        let mut l_min = vec![q_len; len_g];
        let mut l_max = vec![1usize; len_g];

        for isl in &grp {
            let i0 = isl.g_s.saturating_sub(gs);
            let i1 = isl.g_e.saturating_sub(gs).min(len_g - 1);
            let lo_1b = (isl.l_s + 1).clamp(1, q_len);
            let hi_1b = (isl.l_e + 1).clamp(lo_1b, q_len);
            for idx in i0..=i1 {
                l_min[idx] = l_min[idx].min(lo_1b);
                l_max[idx] = l_max[idx].max(hi_1b);
            }
        }

        // Fill any small merge-bridge gaps inside the block smoothly
        let mut prev_lo = 1usize;
        let mut prev_hi = q_len.min(cfg.corridor_half_width * 2);
        for idx in 0..len_g {
            if l_min[idx] > l_max[idx] {
                l_min[idx] = prev_lo;
                l_max[idx] = prev_hi;
            } else {
                prev_lo = l_min[idx];
                prev_hi = l_max[idx];
            }
        }

        let mut row_offset = Vec::with_capacity(len_g);
        let mut total = 0usize;
        for idx in 0..len_g {
            row_offset.push(total);
            total += l_max[idx] - l_min[idx] + 1;
        }

        blocks.push(CorridorBlock {
            g_start: gs,
            g_end: ge,
            l_min,
            l_max,
            row_offset,
            total_cells: total,
        });
    }

    blocks
}

// ============================================================================
// Zero-Cell IntronFrontier & Pull-Style Corridor-Banded Semi-Local Pass-2 DP
// ============================================================================

#[derive(Clone, Copy)]
struct FrontierCell {
    eff: f64,
    donor_g: u32,
    splice_id: u8,
}

impl Default for FrontierCell {
    fn default() -> Self {
        Self {
            eff: f64::NEG_INFINITY,
            donor_g: u32::MAX,
            splice_id: SC_U2_GTAG,
        }
    }
}

#[derive(Clone, Copy)]
struct U12FrontierPair {
    short: FrontierCell,
    long: FrontierCell,
}

impl Default for U12FrontierPair {
    fn default() -> Self {
        Self {
            short: FrontierCell::default(),
            long: FrontierCell::default(),
        }
    }
}

#[derive(Clone, Copy)]
struct IntronBackref {
    donor_g: u32,
    phase: u8,
    splice_id: u8,
}

#[inline]
fn aa_comp_bonus(aa: u8) -> f32 {
    if aa < 20 {
        0.15
    } else if aa == AA_STOP {
        -12.0
    } else {
        -0.15
    }
}

/// Evaluates ANY `DiscoveredGene` (Pass-1 or Pass-2) under the EXACT SAME Pass-2 semi-local
/// profile + splice + boundary + frameshift objective (`RT-19` / `Patch U3`), eliminating
/// apples-vs-oranges Pass-1 vs Pass-2 score comparisons!
#[allow(clippy::too_many_arguments)]
fn score_gene_under_pass2_objective(
    gene: &DiscoveredGene,
    os: &OrientedSeq,
    prof: &CohortProfile,
    hom: &HomologyField,
    gcode: &GeneticCode,
    coding_pot: &CodingPotential,
    signals: &SpliceSignals,
    cfg: &Pass2Config,
    len_prior: &IntronLengthPrior,
) -> f32 {
    let n = gene.codons.len();
    let q_len = prof.len();
    if n == 0 || q_len == 0 {
        return f32::NEG_INFINITY;
    }

    let seq = &os.seq;
    let l = seq.len();
    let w_hex = 0.22f32;
    let w_splice = 0.56f32;
    let w_init = 0.78f32;
    let stop_bonus = 3.20f32;

    let ext_hurdle_5p = if prof.all_sibs_partial_5p { 0.0f32 } else { 0.25f32 };
    let ext_hurdle_3p = if prof.all_sibs_partial_3p { 0.0f32 } else { 0.25f32 };
    let pi_ext5_open = if prof.all_sibs_partial_5p { 0.5f32 } else { 2.5f32 };
    let pi_ext3_open = if prof.all_sibs_partial_3p { 0.5f32 } else { 2.5f32 };

    // Precompute per-codon dicodon & extension scores
    let mut cod_dicod = vec![0.0f32; n];
    let mut cod_ext5 = vec![0.0f32; n];
    let mut cod_ext3 = vec![0.0f32; n];
    for (j, tok) in gene.codons.iter().enumerate() {
        let p0 = tok.oriented_positions[0];
        let hx = if !tok.is_partial() && !tok.split_by_intron && p0 + 3 <= l {
            coding_pot.score_codon(seq, p0)
        } else if !tok.is_partial() {
            match codon64_index(tok.bases[0], tok.bases[1], tok.bases[2]) {
                Some(c64) => coding_pot.codon_llr[c64 as usize],
                None => 0.0,
            }
        } else {
            0.0
        };
        cod_dicod[j] = hx;
        let h_neg = hom.score[p0 % 3]
            .get(p0 / 3)
            .copied()
            .unwrap_or(0.0)
            .min(0.0);
        let base_ext = hx + 0.35 * aa_comp_bonus(tok.aa) + h_neg;
        cod_ext5[j] = base_ext - ext_hurdle_5p;
        cod_ext3[j] = base_ext - ext_hurdle_3p;
    }

    let mut ext5_pref = vec![0.0f32; n + 1];
    for j in 0..n {
        ext5_pref[j + 1] = ext5_pref[j] + cod_ext5[j];
    }
    let mut ext3_suff = vec![0.0f32; n + 1];
    for j in (0..n).rev() {
        ext3_suff[j] = ext3_suff[j + 1] + cod_ext3[j];
    }

    // Semi-local double-affine profile alignment matching Pass-2 DP transitions identically
    let half_band = if q_len * n <= 350_000 {
        q_len.max(n) + 1
    } else {
        (q_len.abs_diff(n) + 96).min(q_len.max(n) + 1)
    };
    let bw = (2 * half_band + 1).min(n + 1);
    let neg = -1e9f32;

    let gap_o_del = -3.8f32;
    let gap_e_del = -0.45f32;
    let ins_s_open = -5.5f32;
    let ins_s_ext = -0.85f32;
    let ins_l_open = -10.5f32;
    let ins_l_ext = -0.08f32;

    let is_edge_5p = gene.boundary_5p == BoundaryKind::ContigEdge;
    let is_edge_3p = gene.boundary_3p == BoundaryKind::ContigEdge;

    let start_base_sc = if !gene.partial_5p {
        if let Some(ex0) = gene.exons.first() {
            let st_v2 = signals.start_codon_score_v2(seq, ex0.start, gcode);
            let is_atg = ex0.start + 3 <= l
                && GeneticCode::is_canonical_atg(
                    seq[ex0.start],
                    seq[ex0.start + 1],
                    seq[ex0.start + 2],
                );
            let alt_pen = if matches!(gcode.id, 1 | 6 | 12) && !is_atg {
                -2.0
            } else {
                0.0
            };
            if st_v2.is_finite() {
                w_init * st_v2 + alt_pen
            } else {
                -4.0
            }
        } else {
            -4.0
        }
    } else {
        match gene.boundary_5p {
            BoundaryKind::ContigEdge => -2.0,
            BoundaryKind::InternalHardBrk => -3.5,
            _ => -7.5,
        }
    };

    let band_bounds = |q: usize| -> (usize, usize) {
        let center = (q * n) / q_len.max(1);
        let lo = center.saturating_sub(half_band);
        let hi = (center + half_band).min(n);
        (lo, hi)
    };

    let mut dm_prev = vec![neg; bw];
    let mut dd_prev = vec![neg; bw];
    let mut dis_prev = vec![neg; bw];
    let mut dil_prev = vec![neg; bw];
    let mut dm_cur = vec![neg; bw];
    let mut dd_cur = vec![neg; bw];
    let mut dis_cur = vec![neg; bw];
    let mut dil_cur = vec![neg; bw];

    let (mut plo, mut phi) = band_bounds(0);
    let mut best_aln = neg;

    let end_base_sc = if let Some((st_p, _)) = gene.terminal_stop {
        let b_sc = 6.0 * ((hom.stop_cons[st_p] - 0.15) / 0.65).clamp(0.0, 1.0);
        stop_bonus + b_sc
    } else {
        match gene.boundary_3p {
            BoundaryKind::ContigEdge => -2.0,
            BoundaryKind::InternalHardBrk => -3.5,
            _ => -7.5,
        }
    };

    for q in 1..=q_len {
        let (lo, hi) = band_bounds(q);
        let wc = prof.w_col[q - 1];
        let wc_gap = wc.max(0.15);
        let cs = &prof.col_scores[q - 1];

        for k in 0..=(hi - lo) {
            dm_cur[k] = neg;
            dd_cur[k] = neg;
            dis_cur[k] = neg;
            dil_cur[k] = neg;
        }

        for j in lo..=hi {
            let k = j - lo;

            // Match codon j-1 to profile column q-1
            if j >= 1 {
                let tok = &gene.codons[j - 1];
                let emit_core = if tok.is_partial() {
                    let n_real = (tok.real_mask & 0b111).count_ones();
                    if n_real == 2 {
                        let mut rb = [b'N'; 2];
                        let mut ri = 0usize;
                        for s in 0..3u8 {
                            if (tok.real_mask & (1 << s)) != 0 {
                                rb[ri] = tok.bases[s as usize];
                                ri += 1;
                            }
                        }
                        prof.score_del1(rb[0], rb[1], q - 1, gcode).0
                    } else if n_real == 1 {
                        let mut rb = b'N';
                        for s in 0..3u8 {
                            if (tok.real_mask & (1 << s)) != 0 {
                                rb = tok.bases[s as usize];
                                break;
                            }
                        }
                        prof.score_del2(rb, q - 1, gcode).0
                    } else {
                        cs[21]
                    }
                } else {
                    cs[(tok.aa as usize).min(21)]
                };
                let emit = emit_core + (w_hex + (1.0 - wc) * 0.25) * cod_dicod[j - 1];

                // Entry at column q-1 from start (j == 1) OR via Ext5p (j > 1)
                let skip5 = if is_edge_5p { 0.0 } else { prof.skip_5p[q - 1] };
                let mut m_val = if j == 1 {
                    let anchor5 = if !gene.partial_5p {
                        3.5 * prof.sigma_start[q - 1]
                    } else {
                        0.0
                    };
                    start_base_sc + anchor5 - skip5 + emit
                } else if !gene.partial_5p {
                    start_base_sc - pi_ext5_open + ext5_pref[j - 1] - skip5 + emit
                } else {
                    neg
                };

                // Normal continuation from q-1, j-1
                if q >= 2 && j - 1 >= plo && j - 1 <= phi {
                    let pk = (j - 1) - plo;
                    let prev_best = dm_prev[pk]
                        .max(dd_prev[pk])
                        .max(dis_prev[pk])
                        .max(dil_prev[pk]);
                    if prev_best > neg * 0.5 {
                        m_val = m_val.max(prev_best + emit);
                    }
                }
                dm_cur[k] = m_val;
            }

            // Deletion D(q, j)
            if q >= 2 && j >= plo && j <= phi {
                let pk = j - plo;
                let od = dm_prev[pk] + gap_o_del * wc_gap;
                let ed = dd_prev[pk] + gap_e_del * wc_gap;
                dd_cur[k] = od.max(ed);
            }

            // Double-affine insertions I_s(q, j), I_l(q, j)
            if j > lo {
                let dic = cod_dicod[j - 1];
                let ois = dm_cur[k - 1] + ins_s_open + 0.25 * dic;
                let eis = dis_cur[k - 1] + ins_s_ext + 0.25 * dic;
                dis_cur[k] = ois.max(eis);

                let oil = dm_cur[k - 1] + ins_l_open + 0.35 * dic;
                let eil = dil_cur[k - 1] + ins_l_ext + 0.35 * dic;
                dil_cur[k] = oil.max(eil);
            }

            // Evaluate direct termination at j == n OR via Ext3p for j < n
            let m_here = dm_cur[k];
            if m_here > neg * 0.5 {
                let skip3 = if is_edge_3p { 0.0 } else { prof.skip_3p[q] };
                if j == n {
                    let anchor3 = if gene.terminal_stop.is_some() {
                        3.5 * prof.sigma_stop[q - 1]
                    } else {
                        0.0
                    };
                    best_aln = best_aln.max(m_here + end_base_sc + anchor3 - skip3);
                } else if q == q_len || prof.skip_3p[q] <= 4.0 {
                    best_aln = best_aln
                        .max(m_here - skip3 - pi_ext3_open + ext3_suff[j] + end_base_sc);
                }
            }
            if j == n && q == q_len && dd_cur[k] > neg * 0.5 {
                let anchor3 = if gene.terminal_stop.is_some() {
                    3.5 * prof.sigma_stop[q - 1]
                } else {
                    0.0
                };
                best_aln = best_aln.max(dd_cur[k] + end_base_sc + anchor3);
            }
        }

        std::mem::swap(&mut dm_prev, &mut dm_cur);
        std::mem::swap(&mut dd_prev, &mut dd_cur);
        std::mem::swap(&mut dis_prev, &mut dis_cur);
        std::mem::swap(&mut dil_prev, &mut dil_cur);
        plo = lo;
        phi = hi;
    }

    let mut score = best_aln;

    // Add exact U2/U12 intron splice + concave length scores
    let is_ciliate = gcode.id == 6;
    if cfg.allow_splicing {
        for intr in &gene.introns {
            let ilen = intr.end.saturating_sub(intr.start);
            let is_u12 = matches!(intr.splice_class, SpliceClass::U12AtAc | SpliceClass::U12GtAg);
            let l_sc = len_prior.score_len(ilen, is_u12);
            if !l_sc.is_finite() {
                return f32::NEG_INFINITY;
            }
            let (open, ds, asc) = match intr.splice_class {
                SpliceClass::U2GtAg => {
                    let raw_d = signals.score_donor(seq, intr.start);
                    let raw_a = signals.score_acceptor(seq, intr.end);
                    let d_sc = if is_ciliate && raw_d.is_finite() {
                        raw_d.max(0.0) + 1.0
                    } else {
                        raw_d
                    };
                    let a_sc = if is_ciliate && raw_a.is_finite() {
                        raw_a.max(-1.0) + 2.8
                    } else {
                        raw_a
                    };
                    (if is_ciliate { -6.80f32 } else { -9.60f32 }, d_sc, a_sc)
                }
                SpliceClass::U2GcAg => (
                    -10.20f32,
                    signals.score_donor(seq, intr.start),
                    signals.score_acceptor(seq, intr.end),
                ),
                SpliceClass::U12AtAc => (
                    -11.50f32,
                    signals.u12_donor_score(seq, intr.start).0,
                    signals.u12_acceptor_score_bounded(seq, intr.start, intr.end, SpliceClass::U12AtAc),
                ),
                SpliceClass::U12GtAg => (
                    -10.80f32,
                    signals.u12_donor_score(seq, intr.start).0,
                    signals.u12_acceptor_score_bounded(seq, intr.start, intr.end, SpliceClass::U12GtAg),
                ),
            };
            if ds.is_finite() && asc.is_finite() {
                score += open + l_sc + w_splice * (ds + asc);
            } else {
                score -= 25.0;
            }
        }
    }

    // Add exact Pass-2 4-event frameshift priors (strictly steeper than canonical intron opening)
    for fs in &gene.frameshifts {
        score += match fs.kind {
            FrameshiftKind::Ins1 | FrameshiftKind::Del1 => -12.5,
            FrameshiftKind::Ins2 | FrameshiftKind::Del2 => -14.0,
        };
    }

    score
}

/// Pull-style Corridor-Banded Semi-Local Spliced Profile-to-Genome Viterbi DP (`spec_03` §8.1–8.2).
///
/// Scales linearly `O(G_corr * W)` to 200–300 kb loci via disjoint active corridor blocks,
/// zero-cell U2/U12 `IntronFrontier` teleportation (`BTreeMap` for U12), semi-local
/// `Ext5p`/`Ext3p`/`ExtInt` lineage extension states, and 4-event non-fabricating frameshifts.
#[allow(clippy::too_many_arguments)]
fn corridor_spliced_profile_dp(
    os: &OrientedSeq,
    gene_p1: &DiscoveredGene,
    prof: &CohortProfile,
    hom: &HomologyField,
    gcode: &GeneticCode,
    coding_pot: &CodingPotential,
    signals: &SpliceSignals,
    cfg: &Pass2Config,
    len_prior: &IntronLengthPrior,
) -> Option<DiscoveredGene> {
    let seq = &os.seq;
    let l = seq.len();
    let q_len = prof.len();
    if l < 18 || q_len < 6 {
        return None;
    }

    let (win_lo, win_hi) = hom.active_locus.unwrap_or((0, l));
    let allow_splicing = cfg.allow_splicing;
    let allow_u12 = allow_splicing && cfg.allow_u12;
    let allow_frameshifts = cfg.allow_frameshifts;

    let d_min = len_prior.d_min;
    let d_opt = len_prior.d_opt;
    let d_min_u12 = len_prior.d_min_u12;
    let d_u12_mat = d_opt.max(46);
    let g1 = len_prior.gamma1 as f64;
    let g2 = len_prior.gamma2 as f64;

    // Precompute splice sites & conserved-stop bypass penalties over active locus window
    let neg = f32::NEG_INFINITY;
    let mut u2_donor_sc = vec![neg; l + 1];
    let mut u2_donor_gc = vec![false; l + 1];
    let mut u2_acc_sc = vec![neg; l + 1];
    let mut u12_don_sc = vec![neg; l + 1];
    let mut u12_don_cls = vec![0u8; l + 1];
    let mut u12_acc_atac = vec![neg; l + 1];
    let mut u12_acc_gtag = vec![neg; l + 1];
    let mut stop_bypass_pen = vec![0.0f32; l + 1];

    let mut max_hom_after = vec![0.0f32; l + 2];
    {
        let mut cur = 0.0f32;
        for p in (0..l).rev() {
            let h = hom.score[p % 3].get(p / 3).copied().unwrap_or(0.0);
            if h > cur {
                cur = h;
            }
            max_hom_after[p] = cur;
        }
    }

    let is_ciliate = gcode.id == 6;
    if allow_splicing {
        for p in win_lo..win_hi {
            let has_dn_exon = p + 36 < l && max_hom_after[p + 36] >= 1.25;
            if !has_dn_exon
                && hom.stop_cons[p] >= 0.40
                && p + 3 <= l
                && gcode.is_stop_bases(seq[p], seq[p + 1], seq[p + 2])
            {
                let lo = p.saturating_sub(9);
                for d in lo..=p {
                    if hom.intron_donor_cons[d] < 0.50 {
                        stop_bypass_pen[d] = 5.50;
                    }
                }
            }
            if SpliceSignals::is_valid_donor(seq, p) {
                let sc = signals.score_donor(seq, p);
                let is_gc = seq.get(p + 1).map(|b| b.to_ascii_uppercase()) == Some(b'C');
                if (!is_gc && (sc >= -1.2 || (is_ciliate && sc >= -3.0)))
                    || (is_gc && sc >= 2.2)
                {
                    u2_donor_sc[p] = if is_ciliate && !is_gc {
                        sc.max(0.0) + 1.0
                    } else {
                        sc
                    };
                    u2_donor_gc[p] = is_gc;
                }
            }
            if p >= 2 && SpliceSignals::is_valid_acceptor(seq, p) {
                let sc = signals.score_acceptor(seq, p);
                if is_ciliate {
                    if sc >= -5.5 {
                        u2_acc_sc[p] = sc.max(-1.0) + 2.8;
                    }
                } else if sc >= 0.5 {
                    u2_acc_sc[p] = sc;
                }
            }
            if allow_u12 {
                let (dsc, cls_opt) = signals.u12_donor_score(seq, p);
                if let Some(cls) = cls_opt {
                    if dsc >= 5.5 {
                        u12_don_sc[p] = dsc;
                        u12_don_cls[p] = match cls {
                            SpliceClass::U12AtAc => SC_U12_ATAC,
                            _ => SC_U12_GTAG,
                        };
                    }
                }
                if p >= d_min_u12 {
                    let a_ac = signals.u12_acceptor_score(seq, p, SpliceClass::U12AtAc);
                    if a_ac >= 6.5 {
                        u12_acc_atac[p] = a_ac;
                    }
                    let a_ag = signals.u12_acceptor_score(seq, p, SpliceClass::U12GtAg);
                    if a_ag >= 6.5 {
                        u12_acc_gtag[p] = a_ag;
                    }
                }
            }
        }
    }

    // Build active corridor blocks (auto-full if window * L <= 2.5e6, else anchored + 9-phase micro-exons!)
    let blocks = build_corridor_blocks(
        seq,
        gene_p1,
        prof,
        gcode,
        signals,
        len_prior,
        cfg,
        win_lo,
        win_hi,
        &u2_donor_sc,
        &u2_acc_sc,
        &u12_don_sc,
        &u12_acc_atac,
        &u12_acc_gtag,
    );
    if blocks.is_empty() {
        return None;
    }

    let mut block_base_offset = Vec::with_capacity(blocks.len());
    let mut total_slab = 0usize;
    for b in &blocks {
        block_base_offset.push(total_slab);
        total_slab += b.total_cells;
    }

    // Compact 4-byte/cell backpointer slab over active corridor cells ONLY!
    let mut tb_m = vec![0u8; total_slab];
    let mut tb_d = vec![0u8; total_slab];
    let mut tb_is = vec![0u8; total_slab];
    let mut tb_il = vec![0u8; total_slab];
    let mut intron_backrefs: Vec<(usize, IntronBackref)> = Vec::new();

    // Rolling 6-row DP score window (max local genomic step is Ins2 = 5 bp!)
    let mut dm_roll = vec![vec![neg; q_len + 1]; 6];
    let mut dd_roll = vec![vec![neg; q_len + 1]; 6];
    let mut dis_roll = vec![vec![neg; q_len + 1]; 6];
    let mut dil_roll = vec![vec![neg; q_len + 1]; 6];
    let mut row_g = [usize::MAX; 6];

    // 1D lineage-specific terminal extension states `Ext5p` & `Ext3p`
    let mut ext5p_dp = vec![neg; l + 1];
    let mut ext5p_tb = vec![0u8; l + 1]; // 1 = start at g-3, 2 = +3 from g-3, 3 = U2 intron
    let mut ext5p_introns: BTreeMap<usize, IntronBackref> = BTreeMap::new();
    let mut ext5p_u2_ring: Vec<[Option<(f32, u32, u8)>; N_INTRON_PH]> =
        vec![[None; N_INTRON_PH]; d_opt + 8];
    let mut ext5p_u2_short = [FrontierCell::default(); N_INTRON_PH];
    let mut ext5p_u2_long = [FrontierCell::default(); N_INTRON_PH];

    let mut ext3p_dp = vec![neg; l + 1];
    let mut ext3p_tb = vec![0u8; l + 1]; // 1 = enter from M(g, l_best), 2 = +3 from g-3
    let mut ext3p_entry_l = vec![0u32; l + 1];

    // Zero-Cell U2 & BTreeMap U12 IntronFrontier (`Patch U4`: zero HashMap!)
    let stride_q = q_len + 1;
    let mut u2_front_short = if allow_splicing {
        vec![FrontierCell::default(); N_INTRON_PH * stride_q]
    } else {
        Vec::new()
    };
    let mut u2_front_long = if allow_splicing {
        vec![FrontierCell::default(); N_INTRON_PH * stride_q]
    } else {
        Vec::new()
    };
    let ring_len = d_opt + 8;
    let mut u2_ring: Vec<Vec<(u8, u16, f32, u8)>> = if allow_splicing {
        vec![Vec::new(); ring_len]
    } else {
        Vec::new()
    };
    let mut u2_ring_ds = vec![usize::MAX; ring_len];

    let mut u12_front: BTreeMap<(u8, u16), U12FrontierPair> = BTreeMap::new();
    let mut u12_pending: Vec<(usize, u8, u16, f32, u8)> = Vec::new();

    // Scoring constants synchronized identically with `score_gene_under_pass2_objective`!
    let gap_o_del = -3.8f32;
    let gap_e_del = -0.45f32;
    let ins_s_open = -5.5f32;
    let ins_s_ext = -0.85f32;
    let ins_l_open = -10.5f32;
    let ins_l_ext = -0.08f32;
    let fs_p2_1 = -12.5f32;
    let fs_p2_2 = -14.0f32;
    let u2_gtag_open = if is_ciliate { -6.80f32 } else { -9.60f32 };
    let u2_gcag_open = -10.20f32;
    let u12_atac_open = -11.50f32;
    let u12_gtag_open = -10.80f32;
    let w_splice = 0.56f32;
    let w_init = 0.78f32;
    let w_hex = 0.22f32;
    let stop_bonus = 3.20f32;
    let edge_partial_pen = -2.0f32;
    let hard_brk_pen = -3.5f32;
    let soft_int_pen = -7.5f32;

    let ext_hurdle_5p = if prof.all_sibs_partial_5p { 0.0f32 } else { 0.25f32 };
    let ext_hurdle_3p = if prof.all_sibs_partial_3p { 0.0f32 } else { 0.25f32 };
    let pi_ext5_open = if prof.all_sibs_partial_5p { 0.5f32 } else { 2.5f32 };
    let pi_ext3_open = if prof.all_sibs_partial_3p { 0.5f32 } else { 2.5f32 };

    let b_stop_cons = |p: usize| -> f32 {
        6.0 * ((hom.stop_cons[p] - 0.15) / 0.65).clamp(0.0, 1.0)
    };

    let mut best_end_score = neg;
    let mut best_end_g = 0usize;
    let mut best_end_l = 0usize;
    let mut best_end_state = 0u8; // 0=M, 1=D, 2=Ext3p
    let mut best_end_b3 = BoundaryKind::Complete;

    // Helper: promote a single U2 ring slot `(ds)` into `u2_front_short` & `u2_front_long`
    let promote_u2_slot = |slot: usize,
                           u2_ring: &mut [Vec<(u8, u16, f32, u8)>],
                           u2_ring_ds: &mut [usize],
                           front_s: &mut [FrontierCell],
                           front_l: &mut [FrontierCell]| {
        let ds = u2_ring_ds[slot];
        if ds == usize::MAX {
            return;
        }
        let d_at = (ds + d_opt) as f64;
        for &(ph, col, sc, sid) in &u2_ring[slot] {
            let fidx = (ph as usize) * stride_q + (col as usize);
            let eff_s = sc as f64 + g1 * d_at;
            if eff_s > front_s[fidx].eff {
                front_s[fidx] = FrontierCell {
                    eff: eff_s,
                    donor_g: ds as u32,
                    splice_id: sid,
                };
            }
            let eff_l = (sc - len_prior.pi_long) as f64 + g2 * d_at;
            if eff_l > front_l[fidx].eff {
                front_l[fidx] = FrontierCell {
                    eff: eff_l,
                    donor_g: ds as u32,
                    splice_id: sid,
                };
            }
        }
        u2_ring[slot].clear();
        u2_ring_ds[slot] = usize::MAX;
    };

    // Main outer loop over disjoint active corridor blocks (`O(G_corr * W)`!)
    for (bi, blk) in blocks.iter().enumerate() {
        let base_off = block_base_offset[bi];

        // Between blocks: ALL pending donors from the previous block have strictly matured
        // (since adjacent blocks within `d_opt + 10` were merged!) -> zero-cell teleportation!
        if bi > 0 && allow_splicing {
            // Drain all U2 pending slots deterministically in ascending `don_start` order
            let mut active_slots: Vec<(usize, usize)> = Vec::new();
            for s in 0..ring_len {
                if u2_ring_ds[s] != usize::MAX {
                    active_slots.push((u2_ring_ds[s], s));
                }
            }
            active_slots.sort_unstable();
            for (_, s) in active_slots {
                promote_u2_slot(
                    s,
                    &mut u2_ring,
                    &mut u2_ring_ds,
                    &mut u2_front_short,
                    &mut u2_front_long,
                );
            }
            // Drain Ext5p pending ring
            let mut e5_slots: Vec<(usize, usize)> = Vec::new();
            for s in 0..ring_len {
                for ph in 0..N_INTRON_PH {
                    if let Some((_, dg, _)) = ext5p_u2_ring[s][ph] {
                        e5_slots.push((dg as usize, s));
                        break;
                    }
                }
            }
            e5_slots.sort_unstable();
            for (_, s) in e5_slots {
                for ph in 0..N_INTRON_PH {
                    if let Some((sc, dg, sid)) = ext5p_u2_ring[s][ph].take() {
                        let d_at = (dg as usize + d_opt) as f64;
                        let es = sc as f64 + g1 * d_at;
                        if es > ext5p_u2_short[ph].eff {
                            ext5p_u2_short[ph] = FrontierCell {
                                eff: es,
                                donor_g: dg,
                                splice_id: sid,
                            };
                        }
                        let el = (sc - len_prior.pi_long) as f64 + g2 * d_at;
                        if el > ext5p_u2_long[ph].eff {
                            ext5p_u2_long[ph] = FrontierCell {
                                eff: el,
                                donor_g: dg,
                                splice_id: sid,
                            };
                        }
                    }
                }
            }
            // Drain matured U12 pending entries
            if allow_u12 && !u12_pending.is_empty() {
                let mut keep = 0usize;
                for idx in 0..u12_pending.len() {
                    let item = u12_pending[idx];
                    let (ds, ph, col, sc, sid) = item;
                    if ds + d_u12_mat + 3 <= blk.g_start {
                        let sub = u8::from(sid == SC_U12_GTAG);
                        let fkey = (sub * (N_INTRON_PH as u8) + ph, col);
                        let entry = u12_front.entry(fkey).or_default();
                        let d_at = (ds + d_opt) as f64;
                        let es = sc as f64 + g1 * d_at;
                        if es > entry.short.eff {
                            entry.short = FrontierCell {
                                eff: es,
                                donor_g: ds as u32,
                                splice_id: sid,
                            };
                        }
                        let el = (sc - len_prior.pi_long) as f64 + g2 * d_at;
                        if el > entry.long.eff {
                            entry.long = FrontierCell {
                                eff: el,
                                donor_g: ds as u32,
                                splice_id: sid,
                            };
                        }
                    } else {
                        u12_pending[keep] = item;
                        keep += 1;
                    }
                }
                u12_pending.truncate(keep);
            }
        }

        // Sweep `g` across active corridor block `[g_start ..= g_end]`
        for g in blk.g_start..=blk.g_end {
            let local_g = g - blk.g_start;
            let l_lo = blk.l_min[local_g];
            let l_hi = blk.l_max[local_g];
            let row_slab = base_off + blk.row_offset[local_g];

            // Mature ring-buffer donors at `ds_mat = g - d_opt - 3` (guarantees `a - ds >= d_opt`
            // for all 3 phases `a = g - 3, g - 2, g - 1`!)
            if allow_splicing && g >= d_opt + 3 {
                let ds_mat = g - d_opt - 3;
                let slot = ds_mat % ring_len;
                if u2_ring_ds[slot] == ds_mat {
                    promote_u2_slot(
                        slot,
                        &mut u2_ring,
                        &mut u2_ring_ds,
                        &mut u2_front_short,
                        &mut u2_front_long,
                    );
                }
                for ph in 0..N_INTRON_PH {
                    if let Some((sc, dg, sid)) = ext5p_u2_ring[slot][ph] {
                        if dg as usize == ds_mat {
                            let d_at = (ds_mat + d_opt) as f64;
                            let es = sc as f64 + g1 * d_at;
                            if es > ext5p_u2_short[ph].eff {
                                ext5p_u2_short[ph] = FrontierCell {
                                    eff: es,
                                    donor_g: dg,
                                    splice_id: sid,
                                };
                            }
                            let el = (sc - len_prior.pi_long) as f64 + g2 * d_at;
                            if el > ext5p_u2_long[ph].eff {
                                ext5p_u2_long[ph] = FrontierCell {
                                    eff: el,
                                    donor_g: dg,
                                    splice_id: sid,
                                };
                            }
                            ext5p_u2_ring[slot][ph] = None;
                        }
                    }
                }
            }
            if allow_u12 && g >= d_u12_mat + 3 && !u12_pending.is_empty() {
                let thresh = g - d_u12_mat - 3;
                let mut keep = 0usize;
                for idx in 0..u12_pending.len() {
                    let item = u12_pending[idx];
                    let (ds, ph, col, sc, sid) = item;
                    if ds <= thresh {
                        let sub = u8::from(sid == SC_U12_GTAG);
                        let fkey = (sub * (N_INTRON_PH as u8) + ph, col);
                        let entry = u12_front.entry(fkey).or_default();
                        let d_at = (ds + d_opt) as f64;
                        let es = sc as f64 + g1 * d_at;
                        if es > entry.short.eff {
                            entry.short = FrontierCell {
                                eff: es,
                                donor_g: ds as u32,
                                splice_id: sid,
                            };
                        }
                        let el = (sc - len_prior.pi_long) as f64 + g2 * d_at;
                        if el > entry.long.eff {
                            entry.long = FrontierCell {
                                eff: el,
                                donor_g: ds as u32,
                                splice_id: sid,
                            };
                        }
                    } else {
                        u12_pending[keep] = item;
                        keep += 1;
                    }
                }
                u12_pending.truncate(keep);
            }

            // Prepare rolling row slot `g % 6`
            let cur_s = g % 6;
            dm_roll[cur_s].fill(neg);
            dd_roll[cur_s].fill(neg);
            dis_roll[cur_s].fill(neg);
            dil_roll[cur_s].fill(neg);
            row_g[cur_s] = g;

            // Precompute codon properties for `p = g - 3` (if `g >= 3`)
            let has_cod3 = g >= 3 && g <= l;
            let (aa3, stop3, dic3, st_v2_3, is_atg3) = if has_cod3 {
                let p = g - 3;
                let aa = gcode.translate_codon(seq[p], seq[p + 1], seq[p + 2]);
                let st_v2 = signals.start_codon_score_v2(seq, p, gcode);
                let atg = GeneticCode::is_canonical_atg(seq[p], seq[p + 1], seq[p + 2]);
                (aa, aa == AA_STOP, coding_pot.score_codon(seq, p), st_v2, atg)
            } else {
                (21u8, true, 0.0f32, neg, false)
            };

            // 1D Update: `Ext5p[g]` (lineage-specific 5' extension + optional U2 5' exon splicing)
            if has_cod3 && !stop3 && g - 3 >= win_lo {
                let p = g - 3;
                let h_neg = hom.score[p % 3].get(p / 3).copied().unwrap_or(0.0).min(0.0);
                let s_ext5 = dic3 + 0.35 * aa_comp_bonus(aa3) + h_neg - ext_hurdle_5p;

                // Open Ext5p at valid start codon `p = g - 3`
                if st_v2_3.is_finite() {
                    let alt_pen = if matches!(gcode.id, 1 | 6 | 12) && !is_atg3 {
                        -2.0
                    } else {
                        0.0
                    };
                    let cand = w_init * st_v2_3 + alt_pen - pi_ext5_open + s_ext5;
                    if cand > ext5p_dp[g] {
                        ext5p_dp[g] = cand;
                        ext5p_tb[g] = 1;
                    }
                }
                // Extend Ext5p by +3 bp
                if ext5p_dp[p].is_finite() {
                    let cand = ext5p_dp[p] + s_ext5;
                    if cand > ext5p_dp[g] {
                        ext5p_dp[g] = cand;
                        ext5p_tb[g] = 2;
                    }
                }
            }
            // Optional U2 splicing inside Ext5p (preserves lineage-specific 5' spliced exons!)
            if allow_splicing && g >= d_min + 3 {
                // Phase 0 at acceptor `a = g - 3`
                if has_cod3 && !stop3 && u2_acc_sc[g - 3].is_finite() {
                    let a = g - 3;
                    let asc = w_splice * u2_acc_sc[a];
                    let h_neg = hom.score[a % 3].get(a / 3).copied().unwrap_or(0.0).min(0.0);
                    let s_ext5 = dic3 + 0.35 * aa_comp_bonus(aa3) + h_neg - ext_hurdle_5p;
                    let mut best_t = neg;
                    let mut best_dg = u32::MAX;
                    let mut best_sid = SC_U2_GTAG;
                    if ext5p_u2_short[0].eff.is_finite() {
                        let sc = (ext5p_u2_short[0].eff - g1 * a as f64) as f32;
                        if sc > best_t {
                            best_t = sc;
                            best_dg = ext5p_u2_short[0].donor_g;
                            best_sid = ext5p_u2_short[0].splice_id;
                        }
                    }
                    if ext5p_u2_long[0].eff.is_finite() {
                        let sc = (ext5p_u2_long[0].eff - g2 * a as f64) as f32;
                        if sc > best_t {
                            best_t = sc;
                            best_dg = ext5p_u2_long[0].donor_g;
                            best_sid = ext5p_u2_long[0].splice_id;
                        }
                    }
                    if best_t.is_finite() {
                        let cand = best_t + asc + s_ext5;
                        if cand > ext5p_dp[g] {
                            ext5p_dp[g] = cand;
                            ext5p_tb[g] = 3;
                            ext5p_introns.insert(
                                g,
                                IntronBackref {
                                    donor_g: best_dg,
                                    phase: 0,
                                    splice_id: best_sid,
                                },
                            );
                        }
                    }
                }
            }

            // Pre-check rolling row availability for local pull steps
            let prev1_ok = g >= 1 && row_g[(g - 1) % 6] == g - 1;
            let prev2_ok = g >= 2 && row_g[(g - 2) % 6] == g - 2;
            let prev3_ok = g >= 3 && row_g[(g - 3) % 6] == g - 3;
            let prev4_ok = g >= 4 && row_g[(g - 4) % 6] == g - 4;
            let prev5_ok = g >= 5 && row_g[(g - 5) % 6] == g - 5;
            let s1 = if prev1_ok { (g - 1) % 6 } else { 0 };
            let s2 = if prev2_ok { (g - 2) % 6 } else { 0 };
            let s3 = if prev3_ok { (g - 3) % 6 } else { 0 };
            let s4 = if prev4_ok { (g - 4) % 6 } else { 0 };
            let s5 = if prev5_ok { (g - 5) % 6 } else { 0 };

            // Pre-check U2/U12 acceptors for Phase-0 (a=g-3), Phase-1 (a=g-2), Phase-2 (a=g-1)
            let p0_acc_u2 = allow_splicing && g >= d_min + 3 && !stop3 && u2_acc_sc[g - 3].is_finite();
            let p1_acc_u2 = allow_splicing && g >= d_min + 2 && g <= l && u2_acc_sc[g - 2].is_finite();
            let p2_acc_u2 = allow_splicing && g >= d_min + 1 && g <= l && u2_acc_sc[g - 1].is_finite();

            let p0_acc_u12_ac =
                allow_u12 && g >= d_min_u12 + 3 && !stop3 && u12_acc_atac[g - 3].is_finite();
            let p0_acc_u12_ag =
                allow_u12 && g >= d_min_u12 + 3 && !stop3 && u12_acc_gtag[g - 3].is_finite();
            let p1_acc_u12_ac =
                allow_u12 && g >= d_min_u12 + 2 && g <= l && u12_acc_atac[g - 2].is_finite();
            let p1_acc_u12_ag =
                allow_u12 && g >= d_min_u12 + 2 && g <= l && u12_acc_gtag[g - 2].is_finite();
            let p2_acc_u12_ac =
                allow_u12 && g >= d_min_u12 + 1 && g <= l && u12_acc_atac[g - 1].is_finite();
            let p2_acc_u12_ag =
                allow_u12 && g >= d_min_u12 + 1 && g <= l && u12_acc_gtag[g - 1].is_finite();

            // Pre-extract short-ramp pending U2 donors for [g - d_opt - 2 ..= a - d_min] ONLY if an acceptor fires!
            let any_u2_acc = p0_acc_u2 || p1_acc_u2 || p2_acc_u2;
            let short_scan_lo = g.saturating_sub(d_opt + 2);

            // Inner loop over banded profile columns `col_1b in l_lo..=l_hi`
            for col_1b in l_lo..=l_hi {
                let col = col_1b - 1;
                let cell_idx = row_slab + (col_1b - l_lo);
                let cs = &prof.col_scores[col];
                let wc = prof.w_col[col];
                let wc_gap = wc.max(0.15);

                let mut best_m = neg;
                let mut best_m_tb = 0u8;
                let mut best_intr: Option<IntronBackref> = None;

                // ---- A. Match codon seq[g-3..g] aligned to profile col `col` ----
                if has_cod3 && !stop3 && g - 3 >= win_lo {
                    let p = g - 3;
                    let emit = cs[(aa3 as usize).min(21)] + (w_hex + (1.0 - wc) * 0.25) * dic3;

                    // A1. Entry from start codon / ContigEdge / InternalPartial / Ext5p
                    if st_v2_3.is_finite() {
                        let alt_pen = if matches!(gcode.id, 1 | 6 | 12) && !is_atg3 {
                            -2.0
                        } else {
                            0.0
                        };
                        let cand = w_init * st_v2_3
                            + alt_pen
                            + 3.5 * prof.sigma_start[col]
                            - prof.skip_5p[col]
                            + emit;
                        if cand > best_m {
                            best_m = cand;
                            best_m_tb = 0; // Complete
                        }
                    } else if p <= 2 {
                        // Tier-2 Contig-Edge 5' partial: ZERO skip_5p penalty (`spec_03` §7.4)!
                        let cand = edge_partial_pen + emit;
                        if cand > best_m {
                            best_m = cand;
                            best_m_tb = 1; // ContigEdge
                        }
                    } else if p + 12 <= win_hi {
                        // Tier-3 Internal partial 5' entry (HardBrk after NNN or evidence-gated Soft)
                        let nnn_brk = p >= 3
                            && seq[p.saturating_sub(12)..p]
                                .windows(3)
                                .any(|w| w.iter().all(|&b| b.to_ascii_uppercase() == b'N'));
                        if nnn_brk && emit > 0.2 {
                            let cand = hard_brk_pen - 0.25 * prof.skip_5p[col] + emit;
                            if cand > best_m {
                                best_m = cand;
                                best_m_tb = 2; // InternalHardBrk
                            }
                        } else if emit > 1.2 && hom.score[p % 3].get(p / 3).copied().unwrap_or(0.0) > 1.0 {
                            let cand = soft_int_pen - 0.25 * prof.skip_5p[col] + emit;
                            if cand > best_m {
                                best_m = cand;
                                best_m_tb = 3; // InternalSoft
                            }
                        }
                    }

                    // A2. Join from lineage-specific 5' extension `Ext5p[g - 3]` (ZERO gap-open penalty!)
                    if ext5p_dp[p].is_finite() {
                        let cand = ext5p_dp[p] - prof.skip_5p[col] + emit;
                        if cand > best_m {
                            best_m = cand;
                            best_m_tb = 4; // Ext5p join
                        }
                    }

                    // A3. Normal continuation from (g - 3, col_1b - 1)
                    if col_1b >= 2 && prev3_ok {
                        let pm = dm_roll[s3][col_1b - 1];
                        if pm.is_finite() {
                            let cand = pm + emit;
                            if cand > best_m {
                                best_m = cand;
                                best_m_tb = 5;
                            }
                        }
                        let pd = dd_roll[s3][col_1b - 1];
                        if pd.is_finite() {
                            let cand = pd + emit;
                            if cand > best_m {
                                best_m = cand;
                                best_m_tb = 6;
                            }
                        }
                        let pis = dis_roll[s3][col_1b - 1];
                        if pis.is_finite() {
                            let cand = pis + emit;
                            if cand > best_m {
                                best_m = cand;
                                best_m_tb = 7;
                            }
                        }
                        let pil = dil_roll[s3][col_1b - 1];
                        if pil.is_finite() {
                            let cand = pil + emit;
                            if cand > best_m {
                                best_m = cand;
                                best_m_tb = 8;
                            }
                        }
                    }

                    // A4. Frameshift Ins1 (+1) and Ins2 (+2) from M(g-4, col-1) / M(g-5, col-1)
                    // (NO binary H-gate in Pass 2! Only anti-operon-fusion guard!)
                    if allow_frameshifts && col_1b >= 2 {
                        let anti_op = |g_prev: usize| -> bool {
                            g_prev + 3 <= l
                                && gcode.is_stop_bases(seq[g_prev], seq[g_prev + 1], seq[g_prev + 2])
                                && (hom.stop_cons[g_prev] >= 0.35 || gcode.id == 11)
                                && st_v2_3 >= 1.5
                        };
                        if prev4_ok && !anti_op(g - 4) {
                            let pm4 = dm_roll[s4][col_1b - 1];
                            if pm4.is_finite() {
                                let cand = pm4 + fs_p2_1 + emit;
                                if cand > best_m {
                                    best_m = cand;
                                    best_m_tb = 9;
                                }
                            }
                        }
                        if prev5_ok && !anti_op(g - 5) {
                            let pm5 = dm_roll[s5][col_1b - 1];
                            if pm5.is_finite() {
                                let cand = pm5 + fs_p2_2 + emit;
                                if cand > best_m {
                                    best_m = cand;
                                    best_m_tb = 10;
                                }
                            }
                        }
                    }
                }

                // ---- B. Non-fabricating Deletion Frameshifts Del1 (-1) & Del2 (-2) ----
                if allow_frameshifts && col_1b >= 2 && g <= win_hi {
                    if prev2_ok && g >= 2 {
                        let pm2 = dm_roll[s2][col_1b - 1];
                        if pm2.is_finite() {
                            let (s_d1, slot) = prof.score_del1(seq[g - 2], seq[g - 1], col, gcode);
                            let cand = pm2 + fs_p2_1 + s_d1;
                            if cand > best_m {
                                best_m = cand;
                                best_m_tb = 20 + slot;
                            }
                        }
                    }
                    if prev1_ok && g >= 1 {
                        let pm1 = dm_roll[s1][col_1b - 1];
                        if pm1.is_finite() {
                            let (s_d2, slot) = prof.score_del2(seq[g - 1], col, gcode);
                            let cand = pm1 + fs_p2_2 + s_d2;
                            if cand > best_m {
                                best_m = cand;
                                best_m_tb = 23 + slot;
                            }
                        }
                    }
                }

                // ---- C. U2 & U12 Intron Closures into M(g, col_1b) from column `prev_q = col_1b - 1` ----
                if allow_splicing && col_1b >= 2 {
                    let prev_q = col_1b - 1;

                    // Helper querying U2 frontier + short-ramp ring for `(ph, prev_q)` at acceptor `a`
                    let query_u2 = |ph: usize, a: usize| -> (f32, u32, u8) {
                        let mut b_sc = neg;
                        let mut b_dg = u32::MAX;
                        let mut b_sid = SC_U2_GTAG;
                        let fidx = ph * stride_q + prev_q;
                        let fs = u2_front_short[fidx];
                        if fs.eff.is_finite() {
                            let sc = (fs.eff - g1 * a as f64) as f32;
                            if sc > b_sc {
                                b_sc = sc;
                                b_dg = fs.donor_g;
                                b_sid = fs.splice_id;
                            }
                        }
                        let fl = u2_front_long[fidx];
                        if fl.eff.is_finite() {
                            let sc = (fl.eff - g2 * a as f64) as f32;
                            if sc > b_sc {
                                b_sc = sc;
                                b_dg = fl.donor_g;
                                b_sid = fl.splice_id;
                            }
                        }
                        if any_u2_acc && a >= d_min {
                            let ds_hi = a - d_min;
                            if ds_hi >= short_scan_lo {
                                for ds in short_scan_lo..=ds_hi {
                                    let sl = ds % ring_len;
                                    if u2_ring_ds[sl] != ds {
                                        continue;
                                    }
                                    let l_sc = len_prior.score_len(a - ds, false);
                                    if !l_sc.is_finite() {
                                        continue;
                                    }
                                    for &(r_ph, r_col, r_sc, r_sid) in &u2_ring[sl] {
                                        if r_ph as usize == ph && r_col as usize == prev_q {
                                            let sc = r_sc + l_sc;
                                            if sc > b_sc {
                                                b_sc = sc;
                                                b_dg = ds as u32;
                                                b_sid = r_sid;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        (b_sc, b_dg, b_sid)
                    };

                    // Helper querying U12 BTreeMap frontier + bounded pending for `(sub_cls, ph, prev_q)`
                    let query_u12 = |sub_cls: SpliceClass,
                                     sid: u8,
                                     full_acc: f32,
                                     ph: usize,
                                     a: usize|
                     -> (f32, u32) {
                        let mut b_sc = neg;
                        let mut b_dg = u32::MAX;
                        let sub = u8::from(sid == SC_U12_GTAG);
                        let fkey = (sub * (N_INTRON_PH as u8) + ph as u8, prev_q as u16);
                        if let Some(fp) = u12_front.get(&fkey) {
                            if fp.short.eff.is_finite() {
                                let sc = (fp.short.eff - g1 * a as f64) as f32 + w_splice * full_acc;
                                if sc > b_sc {
                                    b_sc = sc;
                                    b_dg = fp.short.donor_g;
                                }
                            }
                            if fp.long.eff.is_finite() {
                                let sc = (fp.long.eff - g2 * a as f64) as f32 + w_splice * full_acc;
                                if sc > b_sc {
                                    b_sc = sc;
                                    b_dg = fp.long.donor_g;
                                }
                            }
                        }
                        for &(ds, r_ph, r_col, r_sc, r_sid) in &u12_pending {
                            if r_sid == sid
                                && r_ph as usize == ph
                                && r_col as usize == prev_q
                                && a >= ds + d_min_u12
                            {
                                let b_acc = signals.u12_acceptor_score_bounded(seq, ds, a, sub_cls);
                                if b_acc >= 6.5 {
                                    let l_sc = len_prior.score_len(a - ds, true);
                                    let sc = r_sc + l_sc + w_splice * b_acc;
                                    if sc > b_sc {
                                        b_sc = sc;
                                        b_dg = ds as u32;
                                    }
                                }
                            }
                        }
                        (b_sc, b_dg)
                    };

                    // Phase 0: acceptor at a = g - 3, codon seq[a..g]
                    if p0_acc_u2 || p0_acc_u12_ac || p0_acc_u12_ag {
                        let a = g - 3;
                        let emit = cs[(aa3 as usize).min(21)] + (w_hex + (1.0 - wc) * 0.25) * dic3;
                        if p0_acc_u2 {
                            let (tsc, dg, sid) = query_u2(0, a);
                            if tsc.is_finite() {
                                let cand = tsc + w_splice * u2_acc_sc[a] + emit;
                                if cand > best_m {
                                    best_m = cand;
                                    best_m_tb = 11;
                                    best_intr = Some(IntronBackref {
                                        donor_g: dg,
                                        phase: 0,
                                        splice_id: sid,
                                    });
                                }
                            }
                        }
                        if p0_acc_u12_ac {
                            let (tsc, dg) = query_u12(
                                SpliceClass::U12AtAc,
                                SC_U12_ATAC,
                                u12_acc_atac[a],
                                0,
                                a,
                            );
                            if tsc.is_finite() {
                                let cand = tsc + emit;
                                if cand > best_m {
                                    best_m = cand;
                                    best_m_tb = 11;
                                    best_intr = Some(IntronBackref {
                                        donor_g: dg,
                                        phase: 0,
                                        splice_id: SC_U12_ATAC,
                                    });
                                }
                            }
                        }
                        if p0_acc_u12_ag {
                            let (tsc, dg) = query_u12(
                                SpliceClass::U12GtAg,
                                SC_U12_GTAG,
                                u12_acc_gtag[a],
                                0,
                                a,
                            );
                            if tsc.is_finite() {
                                let cand = tsc + emit;
                                if cand > best_m {
                                    best_m = cand;
                                    best_m_tb = 11;
                                    best_intr = Some(IntronBackref {
                                        donor_g: dg,
                                        phase: 0,
                                        splice_id: SC_U12_GTAG,
                                    });
                                }
                            }
                        }
                    }

                    // Phase 1: acceptor at a = g - 2, split codon [b0, seq[a], seq[a+1]]
                    if p1_acc_u2 || p1_acc_u12_ac || p1_acc_u12_ag {
                        let a = g - 2;
                        let (b1, b2) = (seq[a], seq[a + 1]);
                        for i0 in 0..4u8 {
                            let b0 = idx_to_base(i0);
                            if gcode.is_stop_bases(b0, b1, b2) {
                                continue;
                            }
                            let aa = gcode.translate_codon(b0, b1, b2);
                            let hx = match codon64_index(b0, b1, b2) {
                                Some(c64) => coding_pot.codon_llr[c64 as usize],
                                None => 0.0,
                            };
                            let emit =
                                cs[(aa as usize).min(21)] + (w_hex + (1.0 - wc) * 0.25) * hx;
                            let ph = 1 + i0 as usize;
                            if p1_acc_u2 {
                                let (tsc, dg, sid) = query_u2(ph, a);
                                if tsc.is_finite() {
                                    let cand = tsc + w_splice * u2_acc_sc[a] + emit;
                                    if cand > best_m {
                                        best_m = cand;
                                        best_m_tb = 11;
                                        best_intr = Some(IntronBackref {
                                            donor_g: dg,
                                            phase: 1,
                                            splice_id: sid,
                                        });
                                    }
                                }
                            }
                            if p1_acc_u12_ac {
                                let (tsc, dg) = query_u12(
                                    SpliceClass::U12AtAc,
                                    SC_U12_ATAC,
                                    u12_acc_atac[a],
                                    ph,
                                    a,
                                );
                                if tsc.is_finite() {
                                    let cand = tsc + emit;
                                    if cand > best_m {
                                        best_m = cand;
                                        best_m_tb = 11;
                                        best_intr = Some(IntronBackref {
                                            donor_g: dg,
                                            phase: 1,
                                            splice_id: SC_U12_ATAC,
                                        });
                                    }
                                }
                            }
                            if p1_acc_u12_ag {
                                let (tsc, dg) = query_u12(
                                    SpliceClass::U12GtAg,
                                    SC_U12_GTAG,
                                    u12_acc_gtag[a],
                                    ph,
                                    a,
                                );
                                if tsc.is_finite() {
                                    let cand = tsc + emit;
                                    if cand > best_m {
                                        best_m = cand;
                                        best_m_tb = 11;
                                        best_intr = Some(IntronBackref {
                                            donor_g: dg,
                                            phase: 1,
                                            splice_id: SC_U12_GTAG,
                                        });
                                    }
                                }
                            }
                        }
                    }

                    // Phase 2: acceptor at a = g - 1, split codon [b0, b1, seq[a]]
                    if p2_acc_u2 || p2_acc_u12_ac || p2_acc_u12_ag {
                        let a = g - 1;
                        let b2 = seq[a];
                        for i01 in 0..16u8 {
                            let b0 = idx_to_base(i01 >> 2);
                            let b1 = idx_to_base(i01 & 3);
                            if gcode.is_stop_bases(b0, b1, b2) {
                                continue;
                            }
                            let aa = gcode.translate_codon(b0, b1, b2);
                            let hx = match codon64_index(b0, b1, b2) {
                                Some(c64) => coding_pot.codon_llr[c64 as usize],
                                None => 0.0,
                            };
                            let emit =
                                cs[(aa as usize).min(21)] + (w_hex + (1.0 - wc) * 0.25) * hx;
                            let ph = 5 + i01 as usize;
                            if p2_acc_u2 {
                                let (tsc, dg, sid) = query_u2(ph, a);
                                if tsc.is_finite() {
                                    let cand = tsc + w_splice * u2_acc_sc[a] + emit;
                                    if cand > best_m {
                                        best_m = cand;
                                        best_m_tb = 11;
                                        best_intr = Some(IntronBackref {
                                            donor_g: dg,
                                            phase: 2,
                                            splice_id: sid,
                                        });
                                    }
                                }
                            }
                            if p2_acc_u12_ac {
                                let (tsc, dg) = query_u12(
                                    SpliceClass::U12AtAc,
                                    SC_U12_ATAC,
                                    u12_acc_atac[a],
                                    ph,
                                    a,
                                );
                                if tsc.is_finite() {
                                    let cand = tsc + emit;
                                    if cand > best_m {
                                        best_m = cand;
                                        best_m_tb = 11;
                                        best_intr = Some(IntronBackref {
                                            donor_g: dg,
                                            phase: 2,
                                            splice_id: SC_U12_ATAC,
                                        });
                                    }
                                }
                            }
                            if p2_acc_u12_ag {
                                let (tsc, dg) = query_u12(
                                    SpliceClass::U12GtAg,
                                    SC_U12_GTAG,
                                    u12_acc_gtag[a],
                                    ph,
                                    a,
                                );
                                if tsc.is_finite() {
                                    let cand = tsc + emit;
                                    if cand > best_m {
                                        best_m = cand;
                                        best_m_tb = 11;
                                        best_intr = Some(IntronBackref {
                                            donor_g: dg,
                                            phase: 2,
                                            splice_id: SC_U12_GTAG,
                                        });
                                    }
                                }
                            }
                        }
                    }
                }

                // Store final M(g, col_1b) & backref
                dm_roll[cur_s][col_1b] = best_m;
                tb_m[cell_idx] = best_m_tb;
                if best_m_tb == 11 {
                    if let Some(ib) = best_intr {
                        intron_backrefs.push((cell_idx, ib));
                    }
                }

                // ---- D. Deletion D(g, col_1b) from (g, col_1b - 1) ----
                if col_1b >= 2 {
                    let od = dm_roll[cur_s][col_1b - 1] + gap_o_del * wc_gap;
                    let ed = dd_roll[cur_s][col_1b - 1] + gap_e_del * wc_gap;
                    if od >= ed && od.is_finite() {
                        dd_roll[cur_s][col_1b] = od;
                        tb_d[cell_idx] = 0;
                    } else if ed.is_finite() {
                        dd_roll[cur_s][col_1b] = ed;
                        tb_d[cell_idx] = 1;
                    }
                }

                // ---- E. Double-Affine Insertions I_s & I_l (`ExtInt`) from (g - 3, col_1b) ----
                if has_cod3 && !stop3 && prev3_ok {
                    let ois = dm_roll[s3][col_1b] + ins_s_open + 0.25 * dic3;
                    let eis = dis_roll[s3][col_1b] + ins_s_ext + 0.25 * dic3;
                    if ois >= eis && ois.is_finite() {
                        dis_roll[cur_s][col_1b] = ois;
                        tb_is[cell_idx] = 0;
                    } else if eis.is_finite() {
                        dis_roll[cur_s][col_1b] = eis;
                        tb_is[cell_idx] = 1;
                    }

                    let oil = dm_roll[s3][col_1b] + ins_l_open + 0.35 * dic3;
                    let eil = dil_roll[s3][col_1b] + ins_l_ext + 0.35 * dic3;
                    if oil >= eil && oil.is_finite() {
                        dil_roll[cur_s][col_1b] = oil;
                        tb_il[cell_idx] = 0;
                    } else if eil.is_finite() {
                        dil_roll[cur_s][col_1b] = eil;
                        tb_il[cell_idx] = 1;
                    }
                }

                // ---- F. Open New U2 & U12 Introns from M(g, col_1b) (keyed by don_start = g + phase) ----
                if allow_splicing && best_m.is_finite() && col_1b < q_len {
                    let mut open_from_m = |don_start: usize, ph: u8| {
                        if don_start >= win_hi {
                            return;
                        }
                        let bp_pen = stop_bypass_pen[don_start];
                        if u2_donor_sc[don_start].is_finite() {
                            let is_gc = u2_donor_gc[don_start];
                            let open = if is_gc { u2_gcag_open } else { u2_gtag_open };
                            let sid = if is_gc { SC_U2_GCAG } else { SC_U2_GTAG };
                            let sc = best_m + open + w_splice * u2_donor_sc[don_start] - bp_pen;
                            let slot = don_start % ring_len;
                            if u2_ring_ds[slot] != don_start {
                                if u2_ring_ds[slot] != usize::MAX {
                                    promote_u2_slot(
                                        slot,
                                        &mut u2_ring,
                                        &mut u2_ring_ds,
                                        &mut u2_front_short,
                                        &mut u2_front_long,
                                    );
                                }
                                u2_ring_ds[slot] = don_start;
                            }
                            u2_ring[slot].push((ph, col_1b as u16, sc, sid));
                        }
                        if allow_u12 && u12_don_sc[don_start].is_finite() {
                            let sid = u12_don_cls[don_start];
                            let open = if sid == SC_U12_ATAC {
                                u12_atac_open
                            } else {
                                u12_gtag_open
                            };
                            let sc = best_m + open + w_splice * u12_don_sc[don_start] - bp_pen;
                            u12_pending.push((don_start, ph, col_1b as u16, sc, sid));
                        }
                    };

                    // Phase 0: don_start = g
                    open_from_m(g, 0);
                    // Phase 1: carry seq[g], don_start = g + 1
                    if g + 1 < l {
                        if let Some(i0) = base_to_idx(seq[g]) {
                            open_from_m(g + 1, 1 + i0);
                        }
                    }
                    // Phase 2: carry (seq[g], seq[g + 1]), don_start = g + 2
                    if g + 2 < l {
                        if let (Some(i0), Some(i1)) = (base_to_idx(seq[g]), base_to_idx(seq[g + 1])) {
                            open_from_m(g + 2, 5 + i0 * 4 + i1);
                        }
                    }
                }

                // ---- G. Termination & Ext3p Entry from M(g, col_1b) / D(g, col_1b) ----
                if best_m.is_finite() {
                    // Complete stop codon at `g`
                    if g + 3 <= win_hi && gcode.is_stop_bases(seq[g], seq[g + 1], seq[g + 2]) {
                        let cand = best_m
                            + stop_bonus
                            + b_stop_cons(g)
                            + 3.5 * prof.sigma_stop[col]
                            - prof.skip_3p[col_1b];
                        if cand > best_end_score {
                            best_end_score = cand;
                            best_end_g = g;
                            best_end_l = col_1b;
                            best_end_state = 0;
                            best_end_b3 = BoundaryKind::Complete;
                        }
                    } else if g + 3 > l || g + 3 > win_hi {
                        // Tier-2 Contig-Edge 3' partial: ZERO skip_3p penalty (`spec_03` §7.4)!
                        let cand = best_m + edge_partial_pen;
                        if cand > best_end_score {
                            best_end_score = cand;
                            best_end_g = g;
                            best_end_l = col_1b;
                            best_end_state = 0;
                            best_end_b3 = BoundaryKind::ContigEdge;
                        }
                    } else {
                        // Tier-3 Internal 3' partial (HardBrk before NNN or Soft near end of profile)
                        let nnn_after = seq[g..(g + 12).min(l)]
                            .windows(3)
                            .any(|w| w.iter().all(|&b| b.to_ascii_uppercase() == b'N'));
                        if nnn_after {
                            let cand = best_m + hard_brk_pen - 0.25 * prof.skip_3p[col_1b];
                            if cand > best_end_score {
                                best_end_score = cand;
                                best_end_g = g;
                                best_end_l = col_1b;
                                best_end_state = 0;
                                best_end_b3 = BoundaryKind::InternalHardBrk;
                            }
                        } else if prof.skip_3p[col_1b] <= 6.0 {
                            let cand = best_m + soft_int_pen - prof.skip_3p[col_1b];
                            if cand > best_end_score {
                                best_end_score = cand;
                                best_end_g = g;
                                best_end_l = col_1b;
                                best_end_state = 0;
                                best_end_b3 = BoundaryKind::InternalSoft;
                            }
                        }
                    }

                    // Enter 1D lineage-specific `Ext3p[g]` when near profile 3' end
                    if col_1b == q_len || prof.skip_3p[col_1b] <= 4.0 {
                        let cand = best_m - prof.skip_3p[col_1b] - pi_ext3_open;
                        if cand > ext3p_dp[g] {
                            ext3p_dp[g] = cand;
                            ext3p_tb[g] = 1;
                            ext3p_entry_l[g] = col_1b as u32;
                        }
                    }
                }

                let d_sc = dd_roll[cur_s][col_1b];
                if d_sc.is_finite()
                    && col_1b == q_len
                    && g + 3 <= win_hi
                    && gcode.is_stop_bases(seq[g], seq[g + 1], seq[g + 2])
                {
                    let cand = d_sc + stop_bonus + b_stop_cons(g) + 3.5 * prof.sigma_stop[col];
                    if cand > best_end_score {
                        best_end_score = cand;
                        best_end_g = g;
                        best_end_l = col_1b;
                        best_end_state = 1;
                        best_end_b3 = BoundaryKind::Complete;
                    }
                }
            }

            // Open U2 Phase-0 donor from `Ext5p[g]`
            if allow_splicing && ext5p_dp[g].is_finite() && g < win_hi && u2_donor_sc[g].is_finite() {
                let is_gc = u2_donor_gc[g];
                let open = if is_gc { u2_gcag_open } else { u2_gtag_open };
                let sid = if is_gc { SC_U2_GCAG } else { SC_U2_GTAG };
                let sc = ext5p_dp[g] + open + w_splice * u2_donor_sc[g] - stop_bypass_pen[g];
                let slot = g % ring_len;
                let replace = ext5p_u2_ring[slot][0]
                    .map(|(old_sc, old_dg, _)| old_dg as usize != g || sc > old_sc)
                    .unwrap_or(true);
                if replace {
                    ext5p_u2_ring[slot][0] = Some((sc, g as u32, sid));
                }
            }

            // 1D Update & Termination for `Ext3p[g]`
            if has_cod3 && !stop3 && g - 3 >= win_lo && ext3p_dp[g - 3].is_finite() {
                let p = g - 3;
                let h_neg = hom.score[p % 3].get(p / 3).copied().unwrap_or(0.0).min(0.0);
                let s_ext3 = dic3 + 0.35 * aa_comp_bonus(aa3) + h_neg - ext_hurdle_3p;
                let cand = ext3p_dp[p] + s_ext3;
                if cand > ext3p_dp[g] {
                    ext3p_dp[g] = cand;
                    ext3p_tb[g] = 2;
                }
            }
            if ext3p_dp[g].is_finite() && ext3p_tb[g] == 2 {
                if g + 3 <= win_hi && gcode.is_stop_bases(seq[g], seq[g + 1], seq[g + 2]) {
                    let cand = ext3p_dp[g] + stop_bonus + b_stop_cons(g);
                    if cand > best_end_score {
                        best_end_score = cand;
                        best_end_g = g;
                        best_end_l = q_len;
                        best_end_state = 2;
                        best_end_b3 = BoundaryKind::Complete;
                    }
                } else if g + 3 > l || g + 3 > win_hi {
                    let cand = ext3p_dp[g] + edge_partial_pen;
                    if cand > best_end_score {
                        best_end_score = cand;
                        best_end_g = g;
                        best_end_l = q_len;
                        best_end_state = 2;
                        best_end_b3 = BoundaryKind::ContigEdge;
                    }
                }
            }
        }
    }

    if !best_end_score.is_finite() || best_end_l < 4 {
        return None;
    }

    // Helper: O(log R) lookup of active corridor slab index for `(g, col_1b)`
    let lookup_cell = |g: usize, col_1b: usize| -> Option<usize> {
        let b_idx = blocks
            .binary_search_by(|b| {
                if g < b.g_start {
                    std::cmp::Ordering::Greater
                } else if g > b.g_end {
                    std::cmp::Ordering::Less
                } else {
                    std::cmp::Ordering::Equal
                }
            })
            .ok()?;
        let blk = &blocks[b_idx];
        let lg = g - blk.g_start;
        let lo = blk.l_min[lg];
        let hi = blk.l_max[lg];
        if col_1b < lo || col_1b > hi {
            return None;
        }
        Some(block_base_offset[b_idx] + blk.row_offset[lg] + (col_1b - lo))
    };

    // Traceback into ordered genomic events
    enum Ev {
        Codon { pos: usize, fs_shift: i8, fs_pos: usize },
        Del1 { pos: usize, missing_slot: u8 },
        Del2 { pos: usize, surviving_slot: u8 },
        Intron {
            donor: usize,
            acceptor: usize,
            phase: u8,
            splice_class: SpliceClass,
            split_positions: Option<[usize; 3]>,
        },
    }

    let mut events: Vec<Ev> = Vec::new();
    let mut boundary_5p = BoundaryKind::Complete;
    let mut g = best_end_g;
    let mut col_1b = best_end_l;
    let mut st = best_end_state; // 0=M, 1=D, 2=Ext3p, 3=I_s, 4=I_l
    let mut guard = 0usize;
    let max_steps = q_len + l + 64;

    // First unwind Ext3p if we ended in state 2
    if st == 2 {
        while g > 0 && guard < max_steps {
            guard += 1;
            match ext3p_tb[g] {
                2 => {
                    if g < 3 {
                        break;
                    }
                    events.push(Ev::Codon {
                        pos: g - 3,
                        fs_shift: 0,
                        fs_pos: 0,
                    });
                    g -= 3;
                }
                1 => {
                    col_1b = ext3p_entry_l[g] as usize;
                    st = 0;
                    break;
                }
                _ => return None,
            }
        }
    }

    while col_1b > 0 && guard < max_steps {
        guard += 1;
        let Some(cidx) = lookup_cell(g, col_1b) else {
            return None;
        };
        match st {
            0 => {
                let t = tb_m[cidx];
                match t {
                    0 | 1 | 2 | 3 => {
                        if g < 3 {
                            return None;
                        }
                        boundary_5p = match t {
                            0 => BoundaryKind::Complete,
                            1 => BoundaryKind::ContigEdge,
                            2 => BoundaryKind::InternalHardBrk,
                            _ => BoundaryKind::InternalSoft,
                        };
                        events.push(Ev::Codon {
                            pos: g - 3,
                            fs_shift: 0,
                            fs_pos: 0,
                        });
                        break;
                    }
                    4 => {
                        // Joined from Ext5p[g - 3]
                        if g < 3 {
                            return None;
                        }
                        events.push(Ev::Codon {
                            pos: g - 3,
                            fs_shift: 0,
                            fs_pos: 0,
                        });
                        let mut eg = g - 3;
                        while eg >= 3 && guard < max_steps {
                            guard += 1;
                            match ext5p_tb[eg] {
                                1 => {
                                    boundary_5p = BoundaryKind::Complete;
                                    events.push(Ev::Codon {
                                        pos: eg - 3,
                                        fs_shift: 0,
                                        fs_pos: 0,
                                    });
                                    break;
                                }
                                2 => {
                                    events.push(Ev::Codon {
                                        pos: eg - 3,
                                        fs_shift: 0,
                                        fs_pos: 0,
                                    });
                                    eg -= 3;
                                }
                                3 => {
                                    let Some(ib) = ext5p_introns.get(&eg) else {
                                        break;
                                    };
                                    let a = eg - 3;
                                    let d = ib.donor_g as usize;
                                    events.push(Ev::Codon {
                                        pos: a,
                                        fs_shift: 0,
                                        fs_pos: 0,
                                    });
                                    events.push(Ev::Intron {
                                        donor: d,
                                        acceptor: a,
                                        phase: 0,
                                        splice_class: splice_class_from_id(ib.splice_id),
                                        split_positions: None,
                                    });
                                    eg = d;
                                }
                                _ => break,
                            }
                        }
                        break;
                    }
                    5 | 6 | 7 | 8 => {
                        if g < 3 {
                            return None;
                        }
                        events.push(Ev::Codon {
                            pos: g - 3,
                            fs_shift: 0,
                            fs_pos: 0,
                        });
                        g -= 3;
                        col_1b -= 1;
                        st = match t {
                            5 => 0,
                            6 => 1,
                            7 => 3,
                            _ => 4,
                        };
                    }
                    9 => {
                        if g < 4 {
                            return None;
                        }
                        events.push(Ev::Codon {
                            pos: g - 3,
                            fs_shift: 1,
                            fs_pos: g - 4,
                        });
                        g -= 4;
                        col_1b -= 1;
                        st = 0;
                    }
                    10 => {
                        if g < 5 {
                            return None;
                        }
                        events.push(Ev::Codon {
                            pos: g - 3,
                            fs_shift: 2,
                            fs_pos: g - 5,
                        });
                        g -= 5;
                        col_1b -= 1;
                        st = 0;
                    }
                    20..=22 => {
                        if g < 2 {
                            return None;
                        }
                        events.push(Ev::Del1 {
                            pos: g - 2,
                            missing_slot: t - 20,
                        });
                        g -= 2;
                        col_1b -= 1;
                        st = 0;
                    }
                    23..=25 => {
                        if g < 1 {
                            return None;
                        }
                        events.push(Ev::Del2 {
                            pos: g - 1,
                            surviving_slot: t - 23,
                        });
                        g -= 1;
                        col_1b -= 1;
                        st = 0;
                    }
                    11 => {
                        let Ok(pos_ref) =
                            intron_backrefs.binary_search_by_key(&cidx, |&(k, _)| k)
                        else {
                            return None;
                        };
                        let ib = intron_backrefs[pos_ref].1;
                        let d = ib.donor_g as usize;
                        let sclass = splice_class_from_id(ib.splice_id);
                        match ib.phase {
                            0 => {
                                if g < 3 {
                                    return None;
                                }
                                let a = g - 3;
                                events.push(Ev::Codon {
                                    pos: a,
                                    fs_shift: 0,
                                    fs_pos: 0,
                                });
                                events.push(Ev::Intron {
                                    donor: d,
                                    acceptor: a,
                                    phase: 0,
                                    splice_class: sclass,
                                    split_positions: None,
                                });
                                g = d;
                            }
                            1 => {
                                if g < 2 || d < 1 {
                                    return None;
                                }
                                let a = g - 2;
                                events.push(Ev::Intron {
                                    donor: d,
                                    acceptor: a,
                                    phase: 1,
                                    splice_class: sclass,
                                    split_positions: Some([d - 1, a, a + 1]),
                                });
                                g = d - 1;
                            }
                            _ => {
                                if g < 1 || d < 2 {
                                    return None;
                                }
                                let a = g - 1;
                                events.push(Ev::Intron {
                                    donor: d,
                                    acceptor: a,
                                    phase: 2,
                                    splice_class: sclass,
                                    split_positions: Some([d - 2, d - 1, a]),
                                });
                                g = d - 2;
                            }
                        }
                        col_1b -= 1;
                        st = 0;
                    }
                    _ => return None,
                }
            }
            1 => {
                let t = tb_d[cidx];
                col_1b -= 1;
                st = if t == 0 { 0 } else { 1 };
            }
            3 => {
                let t = tb_is[cidx];
                if g < 3 {
                    return None;
                }
                events.push(Ev::Codon {
                    pos: g - 3,
                    fs_shift: 0,
                    fs_pos: 0,
                });
                g -= 3;
                st = if t == 0 { 0 } else { 3 };
            }
            4 => {
                let t = tb_il[cidx];
                if g < 3 {
                    return None;
                }
                events.push(Ev::Codon {
                    pos: g - 3,
                    fs_shift: 0,
                    fs_pos: 0,
                });
                g -= 3;
                st = if t == 0 { 0 } else { 4 };
            }
            _ => return None,
        }
    }
    events.reverse();

    // Assemble non-fabricating DiscoveredGene
    let mut codons: Vec<CodonSpan> = Vec::new();
    let mut exons: Vec<ExonInterval> = Vec::new();
    let mut introns: Vec<IntronSpan> = Vec::new();
    let mut frameshifts: Vec<FrameshiftEvent> = Vec::new();
    let mut cur_exon_start: Option<usize> = None;
    let mut cur_exon_phase: u8 = 0;

    let score_intr = |d: usize, a: usize, sclass: SpliceClass| -> f32 {
        match sclass {
            SpliceClass::U2GtAg | SpliceClass::U2GcAg => {
                let ds = if u2_donor_sc[d].is_finite() { u2_donor_sc[d] } else { 0.0 };
                let asc = if u2_acc_sc[a].is_finite() { u2_acc_sc[a] } else { 0.0 };
                ds + asc
            }
            SpliceClass::U12AtAc | SpliceClass::U12GtAg => {
                let ds = if u12_don_sc[d].is_finite() { u12_don_sc[d] } else { 0.0 };
                let asc = signals.u12_acceptor_score_bounded(seq, d, a, sclass);
                ds + if asc.is_finite() { asc } else { 0.0 }
            }
        }
    };

    for ev in events {
        match ev {
            Ev::Codon {
                pos,
                fs_shift,
                fs_pos,
            } => {
                if cur_exon_start.is_none() {
                    cur_exon_start = Some(pos);
                }
                if fs_shift != 0 {
                    frameshifts.push(FrameshiftEvent::insertion(fs_pos, fs_shift, codons.len()));
                }
                let (b0, b1, b2) = (seq[pos], seq[pos + 1], seq[pos + 2]);
                let is_start = codons.is_empty()
                    && boundary_5p == BoundaryKind::Complete
                    && gcode.is_start_bases(b0, b1, b2);
                codons.push(CodonSpan::complete(
                    [b0, b1, b2],
                    [pos, pos + 1, pos + 2],
                    gcode,
                    exons.len() as u16,
                    false,
                    fs_shift,
                    is_start,
                ));
            }
            Ev::Del1 { pos, missing_slot } => {
                if cur_exon_start.is_none() {
                    cur_exon_start = Some(pos);
                }
                let tok = CodonSpan::partial_del1(
                    [seq[pos], seq[pos + 1]],
                    [pos, pos + 1],
                    Some(missing_slot),
                    gcode,
                    exons.len() as u16,
                );
                frameshifts.push(FrameshiftEvent::deletion(
                    pos,
                    FrameshiftKind::Del1,
                    codons.len(),
                    tok.pad_mask(),
                    tok.ambiguous_slot,
                ));
                codons.push(tok);
            }
            Ev::Del2 {
                pos,
                surviving_slot,
            } => {
                if cur_exon_start.is_none() {
                    cur_exon_start = Some(pos);
                }
                let tok = CodonSpan::partial_del2(
                    seq[pos],
                    pos,
                    Some(surviving_slot),
                    exons.len() as u16,
                );
                frameshifts.push(FrameshiftEvent::deletion(
                    pos,
                    FrameshiftKind::Del2,
                    codons.len(),
                    tok.pad_mask(),
                    tok.ambiguous_slot,
                ));
                codons.push(tok);
            }
            Ev::Intron {
                donor,
                acceptor,
                phase,
                splice_class,
                split_positions,
            } => {
                if let Some(es) = cur_exon_start.take() {
                    if donor > es {
                        exons.push(ExonInterval {
                            start: es,
                            end: donor,
                            phase: cur_exon_phase,
                            mean_homology: 1.0,
                        });
                    }
                }
                let don = String::from_utf8_lossy(&seq[donor..(donor + 2).min(l)]).to_string();
                let acc =
                    String::from_utf8_lossy(&seq[acceptor.saturating_sub(2)..acceptor]).to_string();
                introns.push(IntronSpan {
                    start: donor,
                    end: acceptor,
                    phase,
                    splice_class,
                    donor: don,
                    acceptor: acc,
                    score: score_intr(donor, acceptor, splice_class),
                });
                if let Some([p0, p1, p2]) = split_positions {
                    let (b0, b1, b2) = (seq[p0], seq[p1], seq[p2]);
                    codons.push(CodonSpan::complete(
                        [b0, b1, b2],
                        [p0, p1, p2],
                        gcode,
                        exons.len() as u16,
                        true,
                        0,
                        false,
                    ));
                }
                cur_exon_start = Some(acceptor);
                cur_exon_phase = match phase {
                    0 => 0,
                    1 => 2,
                    _ => 1,
                };
            }
        }
    }

    if let Some(es) = cur_exon_start.take() {
        if best_end_g > es {
            exons.push(ExonInterval {
                start: es,
                end: best_end_g,
                phase: cur_exon_phase,
                mean_homology: 1.0,
            });
        }
    }
    if codons.len() < 4 || exons.is_empty() {
        return None;
    }

    // Sanity verify strict coordinate monotonicity of emitted codons
    let mut prev_max_pos: Option<usize> = None;
    for tok in &codons {
        let mut first_p = usize::MAX;
        let mut last_p = 0usize;
        for s in 0..3u8 {
            if (tok.real_mask & (1 << s)) != 0 {
                let p = tok.oriented_positions[s as usize];
                first_p = first_p.min(p);
                last_p = last_p.max(p);
            }
        }
        if let Some(pm) = prev_max_pos {
            if first_p <= pm {
                return None;
            }
        }
        prev_max_pos = Some(last_p);
    }

    let partial_5p = boundary_5p != BoundaryKind::Complete;
    let partial_3p = best_end_b3 != BoundaryKind::Complete;
    let terminal_stop = if best_end_b3 == BoundaryKind::Complete && best_end_g + 3 <= l {
        Some((best_end_g, best_end_g + 3))
    } else {
        None
    };

    Some(DiscoveredGene {
        seq_id: os.id.clone(),
        orig_len: os.orig_len,
        strand: os.strand,
        oriented_seq_len: l,
        codons,
        exons,
        introns,
        frameshifts,
        terminal_stop,
        terminal_stop_bases: crate::genetic_code::extract_stop_bases(seq, terminal_stop),
        partial_5p,
        partial_3p,
        boundary_5p,
        boundary_3p: best_end_b3,
        total_score: best_end_score,
        pass_used: 2,
    })
}

/// Full v0.3 Stage 2.6–2.7 Occupancy-Weighted Corridor-Banded Semi-Local Pass-2 Refinement
/// with exact `score_p1_under_p2` acceptance gating (`RT-19`) and optional Pass-2b convergence.
#[allow(clippy::too_many_arguments)]
pub fn refine_genes_pass2_v2(
    seqs: &[OrientedSeq],
    genes_p1: &[DiscoveredGene],
    hom_fields: &[HomologyField],
    gcode: &GeneticCode,
    fam_model: &FamilyCodonModel,
    seed_matrix: &[[f32; 22]; 22],
    coding_pot: &CodingPotential,
    signals: &SpliceSignals,
    cfg: &Pass2Config,
) -> Vec<DiscoveredGene> {
    let n = seqs.len();
    if n < 2 {
        return genes_p1.to_vec();
    }

    let len_prior = IntronLengthPrior::for_table(gcode, cfg.min_intron_override);
    let aa_lo_fn = |t: f64| -> [f32; NUM_AA * NUM_AA] { fam_model.s_aa_at(t) };
    let aa_pi = &fam_model.params.pi_aa;

    let mut cur_genes = genes_p1.to_vec();
    let max_iters = cfg.max_iters.clamp(1, 2);

    let cohort_has_hom = hom_fields
        .iter()
        .any(|h| (0..3).any(|r| h.score[r].iter().any(|&v| v > 0.5)));

    for _iter in 0..max_iters {
        let prev_snapshot = cur_genes.clone();
        let seed_quality: Vec<f32> = (0..n)
            .map(|i| {
                consistent_seed_quality(
                    &prev_snapshot[i],
                    &seqs[i],
                    &hom_fields[i],
                    coding_pot,
                    gcode,
                    cohort_has_hom,
                )
            })
            .collect();

        // Parallel per-sequence Pass-2 refinement (`par_iter().map().collect()`, 100% deterministic!)
        let iter_results: Vec<(DiscoveredGene, bool, bool)> = (0..n)
            .into_par_iter()
            .map(|m| {
                let os = &seqs[m];
                let baseline = &prev_snapshot[m];
                let Some(prof) = CohortProfile::build_leave_one_out(
                    &prev_snapshot,
                    &seed_quality,
                    m,
                    &aa_lo_fn,
                    aa_pi,
                    seed_matrix,
                    hom_fields[m].mean_pair_t,
                    gcode.id == 11,
                ) else {
                    return (baseline.clone(), false, false);
                };
                let q_len = prof.len();

                let Some(refined) = corridor_spliced_profile_dp(
                    os,
                    baseline,
                    &prof,
                    &hom_fields[m],
                    gcode,
                    coding_pot,
                    signals,
                    cfg,
                    &len_prior,
                ) else {
                    return (baseline.clone(), false, false);
                };

                // Exact `score_p1_under_p2` acceptance gate (`RT-19` / `Patch U3`)
                let sc_base = score_gene_under_pass2_objective(
                    baseline,
                    os,
                    &prof,
                    &hom_fields[m],
                    gcode,
                    coding_pot,
                    signals,
                    cfg,
                    &len_prior,
                );
                let sc_ref = score_gene_under_pass2_objective(
                    &refined,
                    os,
                    &prof,
                    &hom_fields[m],
                    gcode,
                    coding_pot,
                    signals,
                    cfg,
                    &len_prior,
                );

                let rec_cod = refined.codons.len().saturating_sub(baseline.codons.len());
                let max_fs = (baseline.frameshifts.len() + 2).max(rec_cod / 15 + 2);
                let max_intr = baseline.introns.len() + (rec_cod / 30).max(4);
                let fs_ok = refined.frameshifts.len() <= max_fs;
                let intr_ok = refined.introns.len() <= max_intr;
                let len_ok = refined.codons.len() >= (q_len / 5).max(6);

                let added_fs = refined.frameshifts.len().saturating_sub(baseline.frameshifts.len());
                let added_intr = refined.introns.len().saturating_sub(baseline.introns.len());
                let parsimony_margin = 0.5f32
                    + 6.0 * (added_fs as f32)
                    + if gcode.id != 6 && rec_cod < 10 {
                        4.5 * (added_intr as f32)
                    } else {
                        0.0
                    };

                if fs_ok && intr_ok && len_ok && sc_ref > sc_base + parsimony_margin {
                    let len_diff = refined.codons.len().abs_diff(baseline.codons.len());
                    let big_gain = len_diff * 10 > baseline.codons.len().max(1)
                        || refined.frameshifts.len() > baseline.frameshifts.len()
                        || refined.exons.len() > baseline.exons.len();
                    (refined, true, big_gain)
                } else {
                    (baseline.clone(), false, false)
                }
            })
            .collect();

        let mut changed_n = 0usize;
        let mut any_big = false;
        for (m, (gene, chg, big)) in iter_results.into_iter().enumerate() {
            cur_genes[m] = gene;
            if chg {
                changed_n += 1;
            }
            if big {
                any_big = true;
            }
        }

        // Trigger Pass-2b only if >= 15% of sequences changed or any sequence made a major gain
        if !(changed_n * 100 >= n * 15 || any_big) {
            break;
        }
    }

    cur_genes
}

/// Backward-compatible v0.1 entry point delegating directly to the v0.2 corridor-banded engine.
#[allow(clippy::too_many_arguments)]
pub fn refine_genes_pass2(
    seqs: &[OrientedSeq],
    genes_p1: &[DiscoveredGene],
    hom_fields: &[HomologyField],
    gcode: &GeneticCode,
    model: &DualEvolutionModel,
    coding_pot: &CodingPotential,
    signals: &SpliceSignals,
    allow_splicing: bool,
    allow_frameshifts: bool,
    min_intron_len: usize,
) -> Vec<DiscoveredGene> {
    let raw_slices: Vec<&[u8]> = seqs.iter().map(|s| s.seq.as_slice()).collect();
    let pi_nt = CodingPotential::empirical_locus_pi_nt(&raw_slices);
    let fam_model = FamilyCodonModel::from_table_prior(gcode, Some(pi_nt));
    let min_override = if min_intron_len == 30 && gcode.default_min_intron() != 30 {
        None
    } else {
        Some(min_intron_len)
    };
    let cfg = Pass2Config {
        allow_splicing,
        allow_u12: allow_splicing,
        allow_frameshifts,
        min_intron_override: min_override,
        corridor_half_width: 32,
        exon_pad_bp: 300,
        max_iters: 2,
    };
    let _ = LG_PI;
    refine_genes_pass2_v2(
        seqs,
        genes_p1,
        hom_fields,
        gcode,
        &fam_model,
        &model.seed_matrix,
        coding_pot,
        signals,
        &cfg,
    )
}
