use crate::genetic_code::{CodonSpan, NUM_AA};
use crate::models::vtml_lg::LG_PI;

/// Default structural gap-open prior amplitude `gamma_struct` (v0.3: 0.0 calibrated on `benchmarks/dev_cal/`,
/// with opt-in `--struct-gamma 0.45` preserved for structural-prior ablations).
pub const DEFAULT_GAMMA_STRUCT: f32 = 0.0;

// ============================================================================
// CODEXA v0.2 Physical Scales in Canonical BLOSUM/LG Order:
//   A=0, R=1, N=2, D=3, C=4, Q=5, E=6, G=7, H=8, I=9,
//   L=10, K=11, M=12, F=13, P=14, S=15, T=16, W=17, Y=18, V=19
// ============================================================================

/// Rose et al. (1985, Science 229:834) mean fractional side-chain area buried
/// (0 = fully exposed, 1 = fully buried), mapped to canonical `ARNDCQEGHILKMFPSTWYV` order.
pub const ROSE_BURIAL: [f64; NUM_AA] = [
    0.74, // A
    0.64, // R
    0.63, // N
    0.62, // D
    0.91, // C
    0.62, // Q
    0.62, // E
    0.72, // G
    0.78, // H
    0.88, // I
    0.85, // L
    0.52, // K
    0.85, // M
    0.88, // F
    0.64, // P
    0.66, // S
    0.70, // T
    0.85, // W
    0.76, // Y
    0.86, // V
];

/// Empirical PDB/DSSP coil/loop vs regular secondary structure (helix + strand) log-odds
/// `ln[P(a | Coil) / P(a | H U E)]`, mapped to canonical `ARNDCQEGHILKMFPSTWYV` order.
pub const PDB_COIL_LOGODDS: [f64; NUM_AA] = [
    -0.25, // A
    -0.08, // R
    0.45,  // N
    0.42,  // D
    -0.05, // C
    -0.10, // Q
    -0.22, // E
    0.68,  // G
    0.08,  // H
    -0.52, // I
    -0.40, // L
    -0.05, // K
    -0.32, // M
    -0.35, // F
    0.78,  // P
    0.34,  // S
    0.06,  // T
    -0.28, // W
    -0.22, // Y
    -0.48, // V
];

/// Standardizes a 20-element amino-acid scale against normalized `LG_PI` so that
/// `sum_a pi_LG[a] * z[a] == 0.0` and `sum_a pi_LG[a] * z[a]^2 == 1.0`.
pub fn standardize_under_lg_pi(raw: &[f64; NUM_AA]) -> [f64; NUM_AA] {
    let pi_sum: f64 = LG_PI.iter().sum();
    let mut mu = 0.0f64;
    for a in 0..NUM_AA {
        mu += (LG_PI[a] / pi_sum) * raw[a];
    }
    let mut var = 0.0f64;
    for a in 0..NUM_AA {
        let d = raw[a] - mu;
        var += (LG_PI[a] / pi_sum) * d * d;
    }
    let sd = var.sqrt().max(1e-12);
    let mut z = [0.0f64; NUM_AA];
    for a in 0..NUM_AA {
        z[a] = (raw[a] - mu) / sd;
    }
    z
}

/// Returns Rose et al. (1985) burial scale standardized to zero mean and unit variance
/// under `LG_PI` in canonical `ARNDCQEGHILKMFPSTWYV` order.
pub fn rose_burial_z() -> [f64; NUM_AA] {
    standardize_under_lg_pi(&ROSE_BURIAL)
}

/// Returns PDB/DSSP coil/loop log-odds standardized to zero mean and unit variance
/// under `LG_PI` in canonical `ARNDCQEGHILKMFPSTWYV` order.
pub fn pdb_coil_z() -> [f64; NUM_AA] {
    standardize_under_lg_pi(&PDB_COIL_LOGODDS)
}

// ============================================================================
// Wave A Backward-Compatible v0.1 4-Channel Scales (preserved verbatim)
// ============================================================================

// Canonical AA order: A, R, N, D, C, Q, E, G, H, I, L, K, M, F, P, S, T, W, Y, V
const HELIX_PROP: [f32; 20] = [
    1.42, // A
    0.98, // R
    0.67, // N
    1.01, // D
    0.70, // C
    1.11, // Q
    1.51, // E
    0.57, // G
    1.00, // H
    1.08, // I
    1.21, // L
    1.16, // K
    1.45, // M
    1.13, // F
    0.57, // P
    0.77, // S
    0.83, // T
    1.08, // W
    0.69, // Y
    1.06, // V
];

const SHEET_PROP: [f32; 20] = [
    0.83, // A
    0.93, // R
    0.89, // N
    0.54, // D
    1.19, // C
    1.10, // Q
    0.37, // E
    0.75, // G
    0.87, // H
    1.60, // I
    1.30, // L
    0.74, // K
    1.05, // M
    1.38, // F
    0.55, // P
    0.75, // S
    1.19, // T
    1.37, // W
    1.47, // Y
    1.70, // V
];

const COIL_TURN_PROP: [f32; 20] = [
    0.66, // A
    0.95, // R
    1.56, // N
    1.46, // D
    1.19, // C
    0.98, // Q
    0.74, // E
    1.56, // G
    0.95, // H
    0.47, // I
    0.59, // L
    1.01, // K
    0.60, // M
    0.60, // F
    1.52, // P
    1.43, // S
    0.96, // T
    0.96, // W
    1.14, // Y
    0.50, // V
];

const HYDROPATHY: [f32; 20] = [
    0.40,  // A (+1.8)
    -1.00, // R (-4.5)
    -0.78, // N (-3.5)
    -0.78, // D (-3.5)
    0.56,  // C (+2.5)
    -0.78, // Q (-3.5)
    -0.78, // E (-3.5)
    -0.09, // G (-0.4)
    -0.71, // H (-3.2)
    1.00,  // I (+4.5)
    0.84,  // L (+3.8)
    -0.87, // K (-3.9)
    0.42,  // M (+1.9)
    0.62,  // F (+2.8)
    -0.36, // P (-1.6)
    -0.18, // S (-0.8)
    -0.16, // T (-0.7)
    -0.20, // W (-0.9)
    -0.29, // Y (-1.3)
    0.93,  // V (+4.2)
];

const LOOP_FLEX: [f32; 20] = [
    0.40, // A
    0.45, // R
    0.78, // N
    0.82, // D
    0.20, // C
    0.60, // Q
    0.65, // E
    0.92, // G
    0.35, // H
    0.05, // I
    0.10, // L
    0.68, // K
    0.15, // M
    0.08, // F
    0.96, // P
    0.84, // S
    0.55, // T
    0.05, // W
    0.18, // Y
    0.08, // V
];

#[derive(Clone, Copy, Debug)]
pub struct StructResidue {
    /// Probability distribution [helix, sheet, coil] summing to 1.0
    pub hsc: [f32; 3],
    /// Local smoothed burial/hydropathy in [-1.0, +1.0]
    pub burial: f32,
    /// Residue-level amphipathic hydrophobic moment indicator
    pub h_moment: f32,
}

#[derive(Clone, Debug)]
pub struct StructuralProfile {
    pub residues: Vec<StructResidue>,
    /// Per-boundary indel permissiveness phi[b] for b in 0..=len (gap between b-1 and b).
    pub gap_perm: Vec<f32>,
    /// Per-boundary log multiplier ln(phi[b]) ready for direct addition in log-space Pair-HMM.
    pub log_gap_perm: Vec<f32>,
}

fn compute_v1_residues(aas: &[u8]) -> (Vec<StructResidue>, Vec<f32>) {
    let len = aas.len();
    let mut residues = Vec::with_capacity(len);
    let mut raw_flex = vec![0.45f32; len];

    let k_ss = [0.20f32, 0.40, 0.68, 0.90, 1.0, 0.90, 0.68, 0.40, 0.20];
    let k_bur = [0.25f32, 0.55, 0.85, 1.0, 0.85, 0.55, 0.25];

    for i in 0..len {
        let mut sh = 0.0f32;
        let mut ss = 0.0f32;
        let mut sc = 0.0f32;
        let mut wsum = 0.0f32;

        for (offset_idx, &w) in k_ss.iter().enumerate() {
            let off = offset_idx as isize - 4;
            let j = i as isize + off;
            if j >= 0 && (j as usize) < len {
                let aa = aas[j as usize];
                if aa < 20 {
                    let u = aa as usize;
                    sh += w * HELIX_PROP[u];
                    ss += w * SHEET_PROP[u];
                    sc += w * COIL_TURN_PROP[u];
                    wsum += w;
                }
            }
        }

        let (ph, ps, pc) = if wsum > 0.0 {
            let eh = (2.1 * (sh / wsum - 1.0)).exp();
            let es = (2.1 * (ss / wsum - 1.0)).exp();
            let ec = (2.1 * (sc / wsum - 1.0)).exp();
            let z = eh + es + ec;
            (eh / z, es / z, ec / z)
        } else {
            (0.34, 0.28, 0.38)
        };

        let mut sb = 0.0f32;
        let mut bsum = 0.0f32;
        let mut sf = 0.0f32;
        for (offset_idx, &w) in k_bur.iter().enumerate() {
            let off = offset_idx as isize - 3;
            let j = i as isize + off;
            if j >= 0 && (j as usize) < len {
                let aa = aas[j as usize];
                if aa < 20 {
                    let u = aa as usize;
                    sb += w * HYDROPATHY[u];
                    sf += w * LOOP_FLEX[u];
                    bsum += w;
                }
            }
        }
        let burial = if bsum > 0.0 {
            (sb / bsum).clamp(-1.0, 1.0)
        } else {
            0.0
        };
        let flex = if bsum > 0.0 { sf / bsum } else { 0.45 };
        raw_flex[i] = flex;

        let mut cos_s = 0.0f32;
        let mut sin_s = 0.0f32;
        let mut h_cnt = 0.0f32;
        for off in -4isize..=4 {
            let j = i as isize + off;
            if j >= 0 && (j as usize) < len {
                let aa = aas[j as usize];
                if aa < 20 {
                    let h = HYDROPATHY[aa as usize];
                    let ang = (off as f32) * 1.7453293;
                    cos_s += h * ang.cos();
                    sin_s += h * ang.sin();
                    h_cnt += 1.0;
                }
            }
        }
        let h_moment = if h_cnt > 0.0 {
            ((cos_s * cos_s + sin_s * sin_s).sqrt() / h_cnt).clamp(0.0, 1.0)
        } else {
            0.0
        };

        residues.push(StructResidue {
            hsc: [ph, ps, pc],
            burial,
            h_moment,
        });
    }

    (residues, raw_flex)
}

/// Scales `raw` so its mean equals `1.0` while enforcing every element lies in `[lo, hi]`.
fn normalize_clamped_mean_one(raw: &[f64], lo: f64, hi: f64) -> Vec<f64> {
    let n = raw.len();
    if n == 0 {
        return Vec::new();
    }
    let mean_raw = raw.iter().sum::<f64>() / n as f64;
    if mean_raw <= 0.0 {
        return vec![1.0; n];
    }
    let simple: Vec<f64> = raw.iter().map(|&v| v / mean_raw).collect();
    if simple.iter().all(|&v| v >= lo && v <= hi) {
        return simple;
    }

    // Bisection for unique positive multiplier c such that mean(clamp(c * raw[i], lo, hi)) == 1.0.
    let mut c_lo = 1e-4f64;
    let mut c_hi = 1e4f64;
    for _ in 0..64 {
        let c_mid = 0.5 * (c_lo + c_hi);
        let m = raw
            .iter()
            .map(|&v| (c_mid * v).clamp(lo, hi))
            .sum::<f64>()
            / n as f64;
        if m < 1.0 {
            c_lo = c_mid;
        } else {
            c_hi = c_mid;
        }
    }
    let c = 0.5 * (c_lo + c_hi);
    raw.iter().map(|&v| (c * v).clamp(lo, hi)).collect()
}

impl StructuralProfile {
    /// v0.1 compatibility constructor from amino-acid indices.
    pub fn from_aa_seq(aas: &[u8]) -> Self {
        let len = aas.len();
        let (residues, raw_flex) = compute_v1_residues(aas);

        let mut gap_perm = Vec::with_capacity(len + 1);
        let mut log_gap_perm = Vec::with_capacity(len + 1);
        for b in 0..=len {
            let val = if len == 0 {
                1.0
            } else if b == 0 {
                let r = &residues[0];
                (0.95 + 0.35 * r.hsc[2] + 0.15 * raw_flex[0]).clamp(0.65, 1.50)
            } else if b == len {
                let r = &residues[len - 1];
                (0.95 + 0.35 * r.hsc[2] + 0.15 * raw_flex[len - 1]).clamp(0.65, 1.50)
            } else {
                let rl = &residues[b - 1];
                let rr = &residues[b];
                let p_coil = 0.5 * (rl.hsc[2] + rr.hsc[2]);
                let p_ord = 0.5 * (rl.hsc[0] + rl.hsc[1] + rr.hsc[0] + rr.hsc[1]);
                let bur = 0.5 * (rl.burial + rr.burial).max(-0.5);
                let flex = 0.5 * (raw_flex[b - 1] + raw_flex[b]);
                let perm = 0.88 + 0.65 * (p_coil - 0.33) + 0.42 * (flex - 0.42)
                    - 0.30 * bur.max(0.0)
                    - 0.18 * (p_ord - 0.66).max(0.0);
                perm.clamp(0.60, 1.55)
            };
            gap_perm.push(val);
            log_gap_perm.push(val.ln());
        }

        Self {
            residues,
            gap_perm,
            log_gap_perm,
        }
    }

    /// CODEXA v0.2 calibration-preserving structural gap-open prior (`spec_01` §4.2, Patch U2).
    ///
    /// Uses `LG_PI`-standardized Rose et al. (1985) fractional burial and PDB/DSSP coil/loop
    /// log-odds smoothed with a Gaussian kernel (`sigma = 2.5` over `[-6..=6]`).
    /// Produces exact sequence mean-1 boundary gap permissiveness `phi_struct[0..=len]` clamped
    /// to `[0.55, 1.80]`, boosting damaged/partial codon boundaries to a pre-normalization
    /// floor of `1.15` before normalizing so `mean(gap_perm) == 1.0`.
    pub fn from_codons_v2(codons: &[CodonSpan], gamma_struct: f32) -> Self {
        let len = codons.len();
        let aas: Vec<u8> = codons.iter().map(|c| c.aa).collect();
        let (residues, _) = compute_v1_residues(&aas);

        if len == 0 {
            return Self {
                residues,
                gap_perm: vec![1.0],
                log_gap_perm: vec![0.0],
            };
        }

        if !gamma_struct.is_finite() || gamma_struct <= 1e-9 {
            return Self {
                residues,
                gap_perm: vec![1.0f32; len + 1],
                log_gap_perm: vec![0.0f32; len + 1],
            };
        }

        let z_b = rose_burial_z();
        let z_c = pdb_coil_z();

        // Gaussian smoothing kernel with sigma = 2.5 over [-6..=6].
        const HALF_W: isize = 6;
        const SIGMA: f64 = 2.5;
        let mut kernel = [0.0f64; 13];
        for idx in 0..13usize {
            let d = (idx as isize - HALF_W) as f64;
            kernel[idx] = (-0.5 * (d / SIGMA) * (d / SIGMA)).exp();
        }

        let mut sm_b = vec![0.0f64; len];
        let mut sm_c = vec![0.0f64; len];
        for i in 0..len {
            let mut sb = 0.0f64;
            let mut sc = 0.0f64;
            let mut ws = 0.0f64;
            for idx in 0..13usize {
                let j = i as isize + (idx as isize - HALF_W);
                if j >= 0 && (j as usize) < len {
                    let aa = codons[j as usize].aa;
                    if aa < 20 {
                        let w = kernel[idx];
                        sb += w * z_b[aa as usize];
                        sc += w * z_c[aa as usize];
                        ws += w;
                    }
                }
            }
            if ws > 0.0 {
                sm_b[i] = sb / ws;
                sm_c[i] = sc / ws;
            }
        }

        // Per-boundary indel score u[0..=len].
        let n_bounds = len + 1;
        let mut u = vec![0.0f64; n_bounds];
        u[0] = sm_c[0] - sm_b[0];
        for b in 1..len {
            u[b] = 0.5 * ((sm_c[b - 1] - sm_b[b - 1]) + (sm_c[b] - sm_b[b]));
        }
        u[len] = sm_c[len - 1] - sm_b[len - 1];

        let mean_u = u.iter().sum::<f64>() / n_bounds as f64;
        let var_u = u
            .iter()
            .map(|&x| {
                let d = x - mean_u;
                d * d
            })
            .sum::<f64>()
            / n_bounds as f64;
        let sd_u = var_u.sqrt();

        let gamma = gamma_struct as f64;
        let mut raw_phi = vec![1.0f64; n_bounds];
        for b in 0..n_bounds {
            let z_ind = (u[b] - mean_u) / (sd_u + 1e-6);
            let mut phi = (gamma * (0.5 * z_ind).tanh()).exp().clamp(0.55, 1.80);
            let adj_damaged = (b > 0 && codons[b - 1].is_partial())
                || (b < len && (codons[b].is_partial() || codons[b].frameshift_before != 0));
            if adj_damaged {
                phi = phi.max(1.15);
            }
            raw_phi[b] = phi;
        }

        let norm_phi = normalize_clamped_mean_one(&raw_phi, 0.55, 1.80);
        let gap_perm: Vec<f32> = norm_phi.iter().map(|&v| v as f32).collect();
        let log_gap_perm: Vec<f32> = gap_perm.iter().map(|&v| v.ln()).collect();

        Self {
            residues,
            gap_perm,
            log_gap_perm,
        }
    }

    /// Bounded structural context similarity `S_struct(i, j)` in `[-0.35, +0.45]`
    /// (retained for v0.1 compatibility and S3 emission ablation).
    #[inline]
    pub fn similarity(&self, i: usize, other: &StructuralProfile, j: usize) -> f32 {
        let a = &self.residues[i];
        let b = &other.residues[j];
        let dot_hsc = (a.hsc[0] - 0.34) * (b.hsc[0] - 0.34)
            + (a.hsc[1] - 0.28) * (b.hsc[1] - 0.28)
            + (a.hsc[2] - 0.38) * (b.hsc[2] - 0.38);
        let bur_diff = (a.burial - b.burial).abs();
        let bur_sim = 0.40 - 0.70 * bur_diff;
        let mom_sim = 0.15 - 0.45 * (a.h_moment - b.h_moment).abs();
        (1.65 * dot_hsc + 0.55 * bur_sim + 0.30 * mom_sim).clamp(-0.35, 0.45)
    }

    /// Alias for [`StructuralProfile::similarity`].
    #[inline]
    pub fn structural_similarity(&self, i: usize, other: &StructuralProfile, j: usize) -> f32 {
        self.similarity(i, other, j)
    }
}

/// Combines Plan-7 position-specific gap conservation (`psgc_perm`), structural boundary
/// permissiveness (`struct_perm`), and column Shannon entropy (`col_entropy`, normalized
/// in `[0, 1]` or raw nats in `[0, ln(20)]`) without double-counting (Patch U2 / RT-11):
///
/// `phi_prof[b] ∝ psgc_perm[b] * (struct_perm[b] * (0.7 + 0.6 * H_norm[b]))^0.5`
///
/// normalized strictly so `mean(phi_prof) == 1.0`.
pub fn combine_profile_gap_perm(
    psgc_perm: &[f32],
    struct_perm: &[f32],
    col_entropy: &[f32],
) -> Vec<f32> {
    let n = psgc_perm.len();
    if n == 0 {
        return Vec::new();
    }

    let max_h = col_entropy
        .iter()
        .copied()
        .filter(|x| x.is_finite())
        .fold(0.0f32, f32::max);
    let scale_by_ln20 = max_h > 1.001;
    let inv_ln20 = 1.0 / (20.0f64).ln();

    let mut raw = Vec::with_capacity(n);
    let mut sum = 0.0f64;
    for b in 0..n {
        let p_psgc = if psgc_perm[b].is_finite() {
            (psgc_perm[b] as f64).max(0.05)
        } else {
            1.0
        };
        let p_struct = if b < struct_perm.len() && struct_perm[b].is_finite() {
            (struct_perm[b] as f64).max(0.05)
        } else {
            1.0
        };
        let h_raw = if col_entropy.is_empty() {
            0.5
        } else if col_entropy.len() == n {
            col_entropy[b] as f64
        } else if col_entropy.len() + 1 == n {
            if b == 0 {
                col_entropy[0] as f64
            } else if b == n - 1 {
                col_entropy[col_entropy.len() - 1] as f64
            } else {
                0.5 * (col_entropy[b - 1] as f64 + col_entropy[b] as f64)
            }
        } else {
            col_entropy[b.min(col_entropy.len() - 1)] as f64
        };
        let h_norm = if h_raw.is_finite() {
            (if scale_by_ln20 { h_raw * inv_ln20 } else { h_raw }).clamp(0.0, 1.0)
        } else {
            0.5
        };
        let v = p_psgc * (p_struct * (0.7 + 0.6 * h_norm)).sqrt();
        raw.push(v);
        sum += v;
    }

    let mean = (sum / n as f64).max(1e-12);
    raw.into_iter().map(|v| (v / mean) as f32).collect()
}
