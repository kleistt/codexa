/// 4-Channel Sequence-Derived Structural Context Predictor
/// (Alpha-helix, Beta-sheet, Coil/Turn propensities + Hydropathy Burial & Loop Flexibility)
/// used both for:
///  - Structural emission similarity S_struct(i, j) in the Pair-HMM (boosting twilight-zone accuracy)
///  - Site-specific gap-open permissiveness phi(i) in [0.60, 1.55] (suppressing indels in cores/helices)

// Canonical AA order: A, R, N, D, C, Q, E, G, H, I, L, K, M, F, P, S, T, W, Y, V
// Chou-Fasman / Pace-Scholtz derived propensity weights (scaled log-propensity centered ~0)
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

// Normalized Kyte-Doolittle hydropathy in [-1.0, +1.0] (positive = hydrophobic/buried)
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

// Loop flexibility index enriched in disordered/linker/surface-loop residues (P, G, S, D, N, K, E, Q)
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
    /// Clamped in [0.60, 1.55]: low inside buried helices/strands, high in hydrophilic coils.
    pub gap_perm: Vec<f32>,
    /// Per-boundary log multiplier ln(phi[b]) ready for direct addition in log-space Pair-HMM.
    pub log_gap_perm: Vec<f32>,
}

impl StructuralProfile {
    pub fn from_aa_seq(aas: &[u8]) -> Self {
        let len = aas.len();
        let mut residues = Vec::with_capacity(len);
        let mut raw_flex = vec![0.45f32; len];

        // Triangular smoothing kernels (GOR-inspired local context)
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
                        // Weight center more heavily for coil/turn breaking (Pro/Gly)
                        sh += w * HELIX_PROP[u];
                        ss += w * SHEET_PROP[u];
                        sc += w * COIL_TURN_PROP[u];
                        wsum += w;
                    }
                }
            }

            let (ph, ps, pc) = if wsum > 0.0 {
                // Softmax sharpening to give crisp class separation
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

            // Simple 3.6-residue periodicity hydrophobic moment over [-4..+4]
            let mut cos_s = 0.0f32;
            let mut sin_s = 0.0f32;
            let mut h_cnt = 0.0f32;
            for off in -4isize..=4 {
                let j = i as isize + off;
                if j >= 0 && (j as usize) < len {
                    let aa = aas[j as usize];
                    if aa < 20 {
                        let h = HYDROPATHY[aa as usize];
                        let ang = (off as f32) * 1.7453293; // 100 deg in radians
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

        // Compute per-boundary indel permissiveness phi[0..=len]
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
                // Penalize breaking inside buried helices/sheets; relax in exposed coil loops.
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

    /// Bounded structural context similarity S_struct(i, j) in [-0.35, +0.45].
    #[inline]
    pub fn similarity(&self, i: usize, other: &StructuralProfile, j: usize) -> f32 {
        let a = &self.residues[i];
        let b = &other.residues[j];
        // Centered secondary-structure class similarity
        let dot_hsc = (a.hsc[0] - 0.34) * (b.hsc[0] - 0.34)
            + (a.hsc[1] - 0.28) * (b.hsc[1] - 0.28)
            + (a.hsc[2] - 0.38) * (b.hsc[2] - 0.38);
        // Hydropathy burial similarity (strong signal in twilight zone)
        let bur_diff = (a.burial - b.burial).abs();
        let bur_sim = 0.40 - 0.70 * bur_diff;
        // Amphipathic moment agreement
        let mom_sim = 0.15 - 0.45 * (a.h_moment - b.h_moment).abs();
        (1.65 * dot_hsc + 0.55 * bur_sim + 0.30 * mom_sim).clamp(-0.35, 0.45)
    }
}
