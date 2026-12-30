use crate::genetic_code::{
    base_to_idx, codon64_index, reverse_complement, GeneticCode, SpliceClass,
};

/// In-frame hexamer (dicodon) coding-potential model initialized from a universal
/// biological prior and self-calibrated via Dirichlet-smoothed anchor counts or
/// 1-step intrinsic EM (for N = 1 single-sequence discovery).
#[derive(Clone, Debug)]
pub struct CodingPotential {
    /// Natural-log-odds score per hexamer (c0 * 64 + c1) in coding vs non-coding frame.
    pub hex_llr: Vec<f32>,
    /// Per-single-codon fallback log-odds (64 entries).
    pub codon_llr: [f32; 64],
}

impl CodingPotential {
    pub fn universal_prior(gcode: &GeneticCode) -> Self {
        let mut codon_llr = [0.0f32; 64];
        for c in 0..64u8 {
            if gcode.is_stop_64(c) {
                codon_llr[c as usize] = -6.0;
                continue;
            }
            let b0 = (c >> 4) & 3; // A=0,C=1,G=2,T=3
            let b1 = (c >> 2) & 3;
            let b2 = c & 3;
            let mut s = 0.0f32;
            // Universal RNY / codon-position purine-at-1st-base bias (Shepherd 1981)
            if b0 == 0 || b0 == 2 {
                s += 0.22; // purine at pos 1
            } else if b0 == 3 {
                s -= 0.14;
            }
            // Mild pyrimidine/purine preference at pos 2 (avoid excessive stop-neighbor ATA/TTA)
            if b1 == 0 || b1 == 1 {
                s += 0.05;
            }
            // Slight CpG suppression in vertebrate-like coding contexts at pos 2-3
            if b1 == 1 && b2 == 2 {
                s -= 0.12;
            }
            // Mild G/C preference at wobble (pos 3) often correlates with exons vs AT-rich introns
            if b2 == 1 || b2 == 2 {
                s += 0.08;
            }
            codon_llr[c as usize] = s.clamp(-0.6, 0.6);
        }

        let mut hex_llr = vec![0.0f32; 4096];
        for c0 in 0..64usize {
            for c1 in 0..64usize {
                hex_llr[c0 * 64 + c1] = 0.5 * (codon_llr[c0] + codon_llr[c1]);
            }
        }
        Self { hex_llr, codon_llr }
    }

    /// Computes Dirichlet-smoothed empirical locus nucleotide frequencies `[A, C, G, T]`
    /// across a set of raw sequences (strictly deterministic, strictly positive, sum == 1.0).
    pub fn empirical_locus_pi_nt(seqs: &[&[u8]]) -> [f64; 4] {
        let mut cnt = [5.0f64; 4]; // Dirichlet alpha = 20 (5.0 per base)
        for seq in seqs {
            for &b in *seq {
                if let Some(idx) = base_to_idx(b) {
                    cnt[idx as usize] += 1.0;
                }
            }
        }
        let tot: f64 = cnt.iter().sum();
        let mut pi = [0.25f64; 4];
        let mut s2 = 0.0f64;
        for b in 0..4 {
            let v = (cnt[b] / tot.max(1e-12)).max(1e-3);
            pi[b] = v;
            s2 += v;
        }
        for b in 0..4 {
            pi[b] /= s2;
        }
        pi
    }

    /// Blends self-supervised dicodon counts extracted from high-confidence homologous
    /// regions against background out-of-frame/flanking counts.
    pub fn adapt_from_sequences(&mut self, coding_seqs: &[&[u8]], bg_seqs: &[&[u8]]) {
        let mut cod_cnt = vec![0.0f64; 4096];
        let mut cod_tot = 0.0f64;
        for seq in coding_seqs {
            if seq.len() < 6 {
                continue;
            }
            let mut i = 0usize;
            while i + 6 <= seq.len() {
                if let (Some(c0), Some(c1)) = (
                    codon64_index(seq[i], seq[i + 1], seq[i + 2]),
                    codon64_index(seq[i + 3], seq[i + 4], seq[i + 5]),
                ) {
                    cod_cnt[c0 as usize * 64 + c1 as usize] += 1.0;
                    cod_tot += 1.0;
                }
                i += 3;
            }
        }
        if cod_tot < 80.0 {
            return;
        }

        let mut bg_cnt = vec![0.0f64; 4096];
        let mut bg_tot = 0.0f64;
        for seq in bg_seqs {
            if seq.len() < 6 {
                continue;
            }
            for i in 0..=(seq.len() - 6) {
                if let (Some(c0), Some(c1)) = (
                    codon64_index(seq[i], seq[i + 1], seq[i + 2]),
                    codon64_index(seq[i + 3], seq[i + 4], seq[i + 5]),
                ) {
                    bg_cnt[c0 as usize * 64 + c1 as usize] += 1.0;
                    bg_tot += 1.0;
                }
            }
        }
        if bg_tot < 120.0 {
            return;
        }

        let alpha_cod = 2.0f64;
        let alpha_bg = 2.0f64;
        let weight_emp = (cod_tot / (cod_tot + 300.0)).min(0.65) as f32;
        for idx in 0..4096 {
            let p_c = (cod_cnt[idx] + alpha_cod) / (cod_tot + alpha_cod * 4096.0);
            let p_b = (bg_cnt[idx] + alpha_bg) / (bg_tot + alpha_bg * 4096.0);
            let emp = (p_c / p_b).ln().clamp(-1.8, 1.8) as f32;
            self.hex_llr[idx] = (1.0 - weight_emp) * self.hex_llr[idx] + weight_emp * emp;
        }
    }

    /// Single-sequence (`N = 1`) 1-step intrinsic EM self-calibration: separates the
    /// longest high-prior stop-free ORF frames from reverse/non-coding background and
    /// updates both hexamer and single-codon log-odds deterministically.
    pub fn adapt_intrinsic_em(&mut self, seq: &[u8], gcode: &GeneticCode) {
        if seq.len() < 60 {
            return;
        }

        // E-step: extract maximal stop-free ORFs across all 3 forward reading frames.
        // Record (start, end, mean_prior_score, composite_rank).
        let mut orfs: Vec<(usize, usize, f32, f32)> = Vec::new();
        for frame in 0..3usize {
            let mut seg_start = frame;
            let mut pos = frame;
            while pos + 3 <= seq.len() {
                let is_stop = gcode.is_stop_bases(seq[pos], seq[pos + 1], seq[pos + 2]);
                if is_stop {
                    let bp_len = pos.saturating_sub(seg_start);
                    if bp_len >= 60 {
                        let (mean_sc, rank) = self.score_orf_span(seq, seg_start, pos);
                        orfs.push((seg_start, pos, mean_sc, rank));
                    }
                    seg_start = pos + 3;
                }
                pos += 3;
            }
            let bp_len = pos.saturating_sub(seg_start);
            if bp_len >= 60 {
                let (mean_sc, rank) = self.score_orf_span(seq, seg_start, pos);
                orfs.push((seg_start, pos, mean_sc, rank));
            }
        }

        if orfs.is_empty() {
            return;
        }

        // Deterministic sort by descending rank, tie-breaking by length then coordinate.
        orfs.sort_by(|a, b| {
            b.3.total_cmp(&a.3)
                .then_with(|| (b.1 - b.0).cmp(&(a.1 - a.0)))
                .then_with(|| a.0.cmp(&b.0))
        });

        let mut selected: Vec<(usize, usize)> = Vec::new();
        for &(s, e, mean_sc, _) in &orfs {
            if (e - s) >= 150 && mean_sc >= -0.05 {
                selected.push((s, e));
            }
        }
        if selected.is_empty() {
            // Fallback: retain the highest-ranked ORF if it is long enough or positive-scoring.
            let best = orfs[0];
            if (best.1 - best.0) >= 150 || best.2 > 0.0 {
                selected.push((best.0, best.1));
            } else {
                return;
            }
        }

        let coding_slices: Vec<&[u8]> = selected.iter().map(|&(s, e)| &seq[s..e]).collect();

        // Build non-coding background from reverse complement + uncovered forward spans.
        let rc = reverse_complement(seq);
        let mut covered = vec![false; seq.len()];
        for &(s, e) in &selected {
            for flag in &mut covered[s..e] {
                *flag = true;
            }
        }
        let mut bg_spans: Vec<(usize, usize)> = Vec::new();
        let mut idx = 0usize;
        while idx < seq.len() {
            if !covered[idx] {
                let start = idx;
                while idx < seq.len() && !covered[idx] {
                    idx += 1;
                }
                if idx - start >= 18 {
                    bg_spans.push((start, idx));
                }
            } else {
                idx += 1;
            }
        }

        let mut bg_slices: Vec<&[u8]> = Vec::with_capacity(bg_spans.len() + 1);
        bg_slices.push(rc.as_slice());
        for &(s, e) in &bg_spans {
            bg_slices.push(&seq[s..e]);
        }

        // M-step 1: update 4096-entry hexamer log-odds via Dirichlet-smoothed EM counts.
        self.adapt_from_sequences(&coding_slices, &bg_slices);

        // M-step 2: gently update 64-entry single-codon fallback while preserving stops at -6.0.
        let mut cod_cnt = [0.0f64; 64];
        let mut cod_tot = 0.0f64;
        for slice in &coding_slices {
            let mut i = 0usize;
            while i + 3 <= slice.len() {
                if let Some(c) = codon64_index(slice[i], slice[i + 1], slice[i + 2]) {
                    if !gcode.is_stop_64(c) {
                        cod_cnt[c as usize] += 1.0;
                        cod_tot += 1.0;
                    }
                }
                i += 3;
            }
        }
        let mut bg_cnt = [0.0f64; 64];
        let mut bg_tot = 0.0f64;
        for slice in &bg_slices {
            if slice.len() < 3 {
                continue;
            }
            for i in 0..=(slice.len() - 3) {
                if let Some(c) = codon64_index(slice[i], slice[i + 1], slice[i + 2]) {
                    bg_cnt[c as usize] += 1.0;
                    bg_tot += 1.0;
                }
            }
        }
        if cod_tot >= 40.0 && bg_tot >= 80.0 {
            let alpha = 2.0f64;
            let w_emp = (cod_tot / (cod_tot + 120.0)).min(0.55) as f32;
            for c in 0..64u8 {
                if gcode.is_stop_64(c) {
                    self.codon_llr[c as usize] = -6.0;
                    continue;
                }
                let pc = (cod_cnt[c as usize] + alpha) / (cod_tot + alpha * 64.0);
                let pb = (bg_cnt[c as usize] + alpha) / (bg_tot + alpha * 64.0);
                let emp = (pc / pb).ln().clamp(-1.2, 1.2) as f32;
                self.codon_llr[c as usize] =
                    (1.0 - w_emp) * self.codon_llr[c as usize] + w_emp * emp;
            }
        }
    }

    fn score_orf_span(&self, seq: &[u8], start: usize, end: usize) -> (f32, f32) {
        let mut sum = 0.0f32;
        let mut n = 0usize;
        let mut pos = start;
        while pos + 3 <= end {
            sum += self.score_codon(seq, pos);
            n += 1;
            pos += 3;
        }
        let mean = if n > 0 { sum / n as f32 } else { -1.0 };
        let len_bonus = 0.004 * (n.min(250) as f32);
        (mean, mean + len_bonus)
    }

    #[inline]
    pub fn score_codon(&self, seq: &[u8], pos: usize) -> f32 {
        if pos + 3 > seq.len() {
            return 0.0;
        }
        match codon64_index(seq[pos], seq[pos + 1], seq[pos + 2]) {
            Some(c1) => {
                if pos >= 3 {
                    if let Some(c0) = codon64_index(seq[pos - 3], seq[pos - 2], seq[pos - 1]) {
                        return self.hex_llr[c0 as usize * 64 + c1 as usize];
                    }
                }
                self.codon_llr[c1 as usize]
            }
            None => 0.0,
        }
    }
}

/// U12 5' donor PWM for positions +3..+8 (`ATCCTT`, indexed A=0, C=1, G=2, T=3),
/// derived from U12DB log-odds vs uniform 0.25 (`spec_03` §6.1).
const U12_DONOR_PWM: [[f32; 4]; 6] = [
    [1.30, -1.50, -1.00, -1.50], // +3 A
    [-1.50, -1.00, -1.50, 1.30], // +4 T
    [-1.50, 1.30, -1.50, -0.80], // +5 C
    [-1.20, 1.25, -1.50, -0.50], // +6 C
    [-0.80, -0.20, -1.20, 1.15], // +7 T
    [-0.80, 0.10, -1.00, 1.05],  // +8 T
];

/// U12 branchpoint 9-mer PWM (`TTCCTTRAY`, indexed A=0, C=1, G=2, T=3),
/// derived from U12DB log-odds vs uniform 0.25 (`spec_03` §6.1).
const U12_BPS_PWM: [[f32; 4]; 9] = [
    [-0.80, 0.30, -1.20, 0.95],  // T
    [-1.20, 0.10, -1.20, 1.15],  // T
    [-1.50, 1.30, -1.50, -0.80], // C
    [-1.50, 1.25, -1.50, -0.50], // C
    [-1.50, -0.80, -1.50, 1.30], // T
    [-1.50, -0.80, -1.50, 1.30], // T
    [0.70, -1.20, 0.55, -1.20],  // R (A/G)
    [1.35, -2.00, -2.00, -2.00], // A (branchpoint adenosine)
    [-1.00, 0.70, -1.00, 0.60],  // Y (C/T)
];

/// Eukaryotic splice junction PWMs (U2 5' donor `MAG|GTRAGT`, U2 3' acceptor `PPT+NYAG|G`,
/// U12 minor spliceosome `ATATCCTT`/`GTATCCTT` + `TTCCTTRAY` + `YAC`/`YAG`),
/// Kozak translation initiation PWM, and prokaryotic Table-11 Shine-Dalgarno RBS scanner.
#[derive(Clone, Debug)]
pub struct SpliceSignals {
    /// 9-position 5' donor PWM: offsets [-3, -2, -1, 0, +1, +2, +3, +4, +5] relative to intron start.
    /// Bases indexed A=0, C=1, G=2, T=3. Values in nats.
    donor_pwm: [[f32; 4]; 9],
    /// 23-position 3' acceptor PWM: offsets [-20..+3] relative to intron end (first base of next exon).
    acceptor_pwm: [[f32; 4]; 23],
    /// 10-position Kozak PWM: offsets [-6..+4] relative to ATG 'A' (indices 6,7,8 are ATG).
    kozak_pwm: [[f32; 4]; 10],
}

impl Default for SpliceSignals {
    fn default() -> Self {
        Self::new()
    }
}

impl SpliceSignals {
    pub fn new() -> Self {
        // Empirical vertebrate / eukaryotic canonical donor frequencies -> log-odds vs 0.25 uniform
        let donor_probs: [[f32; 4]; 9] = [
            [0.34, 0.36, 0.18, 0.12],         // -3 (M: C/A)
            [0.60, 0.12, 0.13, 0.15],         // -2 (A)
            [0.10, 0.04, 0.78, 0.08],         // -1 (G)
            [0.0005, 0.0005, 0.9985, 0.0005], // 0 (G)
            [0.0005, 0.012, 0.0005, 0.987],   // +1 (T; rare GC donor at -4.4 nats relative to GT)
            [0.60, 0.04, 0.32, 0.04],         // +2 (R: A/G)
            [0.70, 0.08, 0.12, 0.10],         // +3 (A)
            [0.08, 0.05, 0.80, 0.07],         // +4 (G)
            [0.17, 0.15, 0.19, 0.49],         // +5 (T)
        ];
        let mut donor_pwm = [[0.0f32; 4]; 9];
        for p in 0..9 {
            for b in 0..4 {
                donor_pwm[p][b] = (donor_probs[p][b] / 0.25).ln();
            }
        }

        // Empirical 3' acceptor: polypyrimidine tract [-20..-5], N [-4], Y [-3], A [-2], G [-1], G [+0], N [+1], N [+2]
        let mut acceptor_probs = [[0.25f32; 4]; 23];
        for p in 0..16 {
            let strength = if (8..=15).contains(&p) { 0.38 } else { 0.33 };
            let pur = 0.5 - strength;
            acceptor_probs[p] = [pur * 0.8, strength * 0.92, pur * 1.2, strength * 1.08];
        }
        acceptor_probs[16] = [0.25, 0.24, 0.26, 0.25]; // -4 (N)
        acceptor_probs[17] = [0.05, 0.68, 0.02, 0.25]; // -3 (Y: C > T)
        acceptor_probs[18] = [0.9985, 0.0005, 0.0005, 0.0005]; // -2 (A)
        acceptor_probs[19] = [0.0005, 0.0005, 0.9985, 0.0005]; // -1 (G)
        acceptor_probs[20] = [0.23, 0.13, 0.51, 0.13]; // +0 (G)
        acceptor_probs[21] = [0.25, 0.22, 0.23, 0.30]; // +1
        acceptor_probs[22] = [0.25, 0.25, 0.25, 0.25]; // +2

        let mut acceptor_pwm = [[0.0f32; 4]; 23];
        for p in 0..23 {
            let s: f32 = acceptor_probs[p].iter().sum();
            for b in 0..4 {
                acceptor_pwm[p][b] = ((acceptor_probs[p][b] / s) / 0.25).ln();
            }
        }

        // Kozak consensus: gcc Rcc ATG G (offsets -6..+3; index 6=A, 7=T, 8=G, 9=+4)
        let kozak_probs: [[f32; 4]; 10] = [
            [0.22, 0.25, 0.32, 0.21], // -6
            [0.22, 0.34, 0.24, 0.20], // -5
            [0.20, 0.38, 0.22, 0.20], // -4
            [0.44, 0.10, 0.38, 0.08], // -3 (strong R = A/G)
            [0.26, 0.37, 0.21, 0.16], // -2
            [0.22, 0.44, 0.20, 0.14], // -1
            [1.00, 0.00, 0.00, 0.00], // 0 (A) - handled separately
            [0.00, 0.00, 0.00, 1.00], // +1 (T)
            [0.00, 0.00, 1.00, 0.00], // +2 (G)
            [0.22, 0.15, 0.48, 0.15], // +3 (+4 pos: strong G)
        ];
        let mut kozak_pwm = [[0.0f32; 4]; 10];
        for p in 0..10 {
            if (6..=8).contains(&p) {
                continue;
            }
            for b in 0..4 {
                kozak_pwm[p][b] = (kozak_probs[p][b] / 0.25).ln();
            }
        }

        Self {
            donor_pwm,
            acceptor_pwm,
            kozak_pwm,
        }
    }

    /// True if `seq[pos..pos+2]` is a canonical GT or non-canonical GC 5' donor dinucleotide.
    #[inline]
    pub fn is_valid_donor(seq: &[u8], pos: usize) -> bool {
        if pos + 2 > seq.len() {
            return false;
        }
        let b0 = seq[pos].to_ascii_uppercase();
        let b1 = seq[pos + 1].to_ascii_uppercase();
        b0 == b'G' && (b1 == b'T' || b1 == b'C')
    }

    /// True if `seq[pos-2..pos]` is a canonical AG 3' acceptor dinucleotide.
    #[inline]
    pub fn is_valid_acceptor(seq: &[u8], pos: usize) -> bool {
        if pos < 2 || pos > seq.len() {
            return false;
        }
        seq[pos - 2].to_ascii_uppercase() == b'A' && seq[pos - 1].to_ascii_uppercase() == b'G'
    }

    /// Scores U2 5' splice donor site starting at intron position `pos` (in nats).
    /// Returns `NEG_INFINITY` if not GT or GC.
    #[inline]
    pub fn score_donor(&self, seq: &[u8], pos: usize) -> f32 {
        if !Self::is_valid_donor(seq, pos) {
            return f32::NEG_INFINITY;
        }
        let mut score = 0.0f32;
        for i in 0..9 {
            let p = pos as isize + (i as isize - 3);
            if p >= 0 && (p as usize) < seq.len() {
                if let Some(b) = base_to_idx(seq[p as usize]) {
                    score += self.donor_pwm[i][b as usize];
                }
            }
        }
        score
    }

    /// Scores U2 3' splice acceptor site where next exon starts at `pos` (intron ends at `pos`,
    /// AG at `pos-2..pos`). Returns `NEG_INFINITY` if not AG.
    #[inline]
    pub fn score_acceptor(&self, seq: &[u8], pos: usize) -> f32 {
        if !Self::is_valid_acceptor(seq, pos) {
            return f32::NEG_INFINITY;
        }
        let mut score = 0.0f32;
        for i in 0..23 {
            let p = pos as isize + (i as isize - 20);
            if p >= 0 && (p as usize) < seq.len() {
                if let Some(b) = base_to_idx(seq[p as usize]) {
                    score += self.acceptor_pwm[i][b as usize];
                }
            }
        }
        score
    }

    /// Scores a U12 minor-spliceosome 5' donor starting at intron position `d`
    /// (`ATATCCTT` -> `U12AtAc`, `GTATCCTT` -> `U12GtAg`).
    /// Returns `(NEG_INFINITY, None)` if `seq[d..d+8]` is out of bounds or not `AT`/`GT`.
    #[inline]
    pub fn u12_donor_score(&self, seq: &[u8], d: usize) -> (f32, Option<SpliceClass>) {
        if d + 8 > seq.len() {
            return (f32::NEG_INFINITY, None);
        }
        let b0 = seq[d].to_ascii_uppercase();
        let b1 = seq[d + 1].to_ascii_uppercase();
        let class = match (b0, b1) {
            (b'A', b'T') => SpliceClass::U12AtAc,
            (b'G', b'T') => SpliceClass::U12GtAg,
            _ => return (f32::NEG_INFINITY, None),
        };
        let mut sc = 1.50f32;
        for k in 0..6usize {
            sc += match base_to_idx(seq[d + 2 + k]) {
                Some(idx) => U12_DONOR_PWM[k][idx as usize],
                None => -1.50,
            };
        }
        (sc, Some(class))
    }

    /// Scores the 9-nt U12 branchpoint consensus `TTCCTTRAY` starting at `pos`.
    #[inline]
    pub fn u12_bps_score(&self, seq: &[u8], pos: usize) -> f32 {
        if pos + 9 > seq.len() {
            return f32::NEG_INFINITY;
        }
        let mut sc = 0.0f32;
        for k in 0..9usize {
            sc += match base_to_idx(seq[pos + k]) {
                Some(idx) => U12_BPS_PWM[k][idx as usize],
                None => -1.50,
            };
        }
        sc
    }

    /// Finds the highest-scoring U12 branchpoint 9-mer (`TTCCTTRAY`) located strictly inside
    /// `[don_start + 8, acc_pos.saturating_sub(10)]` (and within the biological `<= 35 bp`
    /// upstream acceptor window), preventing upstream-exon bleed on short introns (Patch U3 / RT-17).
    #[inline]
    pub fn u12_bps_best(&self, seq: &[u8], don_start: usize, acc_pos: usize) -> f32 {
        let win_end = acc_pos.saturating_sub(10).min(seq.len());
        if win_end < 9 {
            return f32::NEG_INFINITY;
        }
        let min_p = don_start.saturating_add(8).max(acc_pos.saturating_sub(38));
        let max_p = win_end - 9;
        if min_p > max_p {
            return f32::NEG_INFINITY;
        }
        let mut best = f32::NEG_INFINITY;
        for p in min_p..=max_p {
            let sc = self.u12_bps_score(seq, p);
            if sc > best {
                best = sc;
            }
        }
        best
    }

    /// Scores a U12 3' acceptor site where the next exon begins at `a` (`YAC` for `U12AtAc`,
    /// `YAG` for `U12GtAg`) combining the `-3` pyrimidine bonus with the upstream branchpoint PWM.
    #[inline]
    pub fn u12_acceptor_score(&self, seq: &[u8], a: usize, class: SpliceClass) -> f32 {
        self.u12_acceptor_score_bounded(seq, 0, a, class)
    }

    /// Same as [`SpliceSignals::u12_acceptor_score`], clamping the branchpoint scan strictly
    /// inside `[don_start + 8, a.saturating_sub(10)]` for exact short-intron separation.
    #[inline]
    pub fn u12_acceptor_score_bounded(
        &self,
        seq: &[u8],
        don_start: usize,
        a: usize,
        class: SpliceClass,
    ) -> f32 {
        if a < 3 || a > seq.len() {
            return f32::NEG_INFINITY;
        }
        let b_m2 = seq[a - 2].to_ascii_uppercase();
        let b_m1 = seq[a - 1].to_ascii_uppercase();
        let valid_dinuc = match class {
            SpliceClass::U12AtAc => b_m2 == b'A' && b_m1 == b'C',
            SpliceClass::U12GtAg => b_m2 == b'A' && b_m1 == b'G',
            SpliceClass::U2GtAg | SpliceClass::U2GcAg => false,
        };
        if !valid_dinuc {
            return f32::NEG_INFINITY;
        }
        let bps = self.u12_bps_best(seq, don_start, a);
        if !bps.is_finite() {
            return f32::NEG_INFINITY;
        }
        let b_m3 = seq[a - 3].to_ascii_uppercase();
        let y_bonus = if b_m3 == b'C' || b_m3 == b'T' {
            1.50
        } else {
            0.0
        };
        bps + y_bonus
    }

    /// Prokaryotic Table-11 Shine-Dalgarno RBS start bonus (`spec_03` §7.4).
    /// Scans upstream window `[-20..-4]` relative to `start_pos` across sub-motifs of
    /// `AGGAGG` with optimal spacer distance `5..=9 bp` and smooth spacer decay (`>= 0.0`,
    /// never penalizing leaderless prokaryotic genes).
    #[inline]
    pub fn rbs_start_bonus(seq: &[u8], start_pos: usize) -> f32 {
        const SD: [u8; 6] = *b"AGGAGG";
        if start_pos < 7 || start_pos > seq.len() {
            return 0.0;
        }
        let win_start = start_pos.saturating_sub(20);
        let win_end = start_pos.saturating_sub(4);
        let mut best = 0.0f32;

        // Evaluate 6-mer, 5-mer, 4-mer, and 3-mer substrings of AGGAGG across the 16-nt upstream window [-20, -4].
        let motifs: [(&[u8], f32); 7] = [
            (&SD[0..6], 3.20), // AGGAGG
            (&SD[0..5], 2.40), // AGGAG
            (&SD[1..6], 2.40), // GGAGG
            (&SD[0..4], 1.50), // AGGA
            (&SD[1..5], 1.50), // GGAG
            (&SD[2..6], 1.50), // GAGG
            (&SD[0..3], 0.40), // AGG
        ];

        for &(motif, base_score) in &motifs {
            let mlen = motif.len();
            if win_end < win_start + mlen {
                continue;
            }
            let last_p = (win_end - mlen).min(seq.len().saturating_sub(mlen));
            for p in win_start..=last_p {
                let mut exact = true;
                for k in 0..mlen {
                    if seq[p + k].to_ascii_uppercase() != motif[k] {
                        exact = false;
                        break;
                    }
                }
                if exact {
                    let spacer = start_pos.saturating_sub(p + mlen);
                    let spacer_mult = match spacer {
                        5..=9 => 1.00,
                        4 | 10 | 11 => 0.75,
                        12..=14 => 0.50,
                        _ => 0.25,
                    };
                    let sc = base_score * spacer_mult;
                    if sc > best {
                        best = sc;
                    }
                }
            }
        }

        // Also award 5/6 near-exact match to full AGGAGG (equivalent to strong 4-mer).
        if win_end >= win_start + 6 {
            let last_p = (win_end - 6).min(seq.len().saturating_sub(6));
            for p in win_start..=last_p {
                let mut matches = 0usize;
                for k in 0..6 {
                    if seq[p + k].to_ascii_uppercase() == SD[k] {
                        matches += 1;
                    }
                }
                if matches == 5 {
                    let spacer = start_pos.saturating_sub(p + 6);
                    let spacer_mult = match spacer {
                        5..=9 => 1.00,
                        4 | 10 | 11 => 0.75,
                        12..=14 => 0.50,
                        _ => 0.25,
                    };
                    let sc = 1.65 * spacer_mult;
                    if sc > best {
                        best = sc;
                    }
                }
            }
        }

        best
    }

    /// Genetic-code-aware v0.2 start codon scorer:
    /// - Nuclear tables (`1, 6, 12`): canonical `ATG` + Kozak PWM;
    /// - Prokaryotic Table `11`: `ATG`/`GTG`/`TTG` start prior + Shine-Dalgarno RBS bonus;
    /// - Mitochondrial tables (`2, 4, 5, 9`): clean organelle start-codon prior without nuclear Kozak/RBS bias.
    /// Returns `NEG_INFINITY` if `seq[pos..pos+3]` is not a valid start codon under `gcode`.
    #[inline]
    pub fn start_codon_score_v2(&self, seq: &[u8], pos: usize, gcode: &GeneticCode) -> f32 {
        if pos + 3 > seq.len() {
            return f32::NEG_INFINITY;
        }
        let b0 = seq[pos].to_ascii_uppercase();
        let b1 = seq[pos + 1].to_ascii_uppercase();
        let b2 = seq[pos + 2].to_ascii_uppercase();
        if !gcode.is_start_bases(b0, b1, b2) {
            return f32::NEG_INFINITY;
        }

        match gcode.id {
            11 => {
                let prior = match (b0, b1, b2) {
                    (b'A', b'T', b'G') => 0.0f32,
                    (b'G', b'T', b'G') => -0.85,
                    (b'T', b'T', b'G') => -1.20,
                    _ => -2.20,
                };
                prior + Self::rbs_start_bonus(seq, pos)
            }
            2 | 4 | 5 | 9 => match (b0, b1, b2) {
                (b'A', b'T', b'G') => 1.00,
                (b'A', b'T', b'A') => 0.40,
                (b'A', b'T', b'T') | (b'A', b'T', b'C') => 0.20,
                (b'G', b'T', b'G') | (b'T', b'T', b'G') | (b'C', b'T', b'G') => -0.50,
                _ => -0.80,
            },
            _ => {
                // Nuclear eukaryotic tables (1, 6, 12, etc.): Kozak PWM.
                let is_atg = b0 == b'A' && b1 == b'T' && b2 == b'G';
                let mut kozak = if is_atg { 1.40f32 } else { -1.50f32 };
                for i in 0..10 {
                    if (6..=8).contains(&i) {
                        continue;
                    }
                    let p = pos as isize + (i as isize - 6);
                    if p >= 0 && (p as usize) < seq.len() {
                        if let Some(b) = base_to_idx(seq[p as usize]) {
                            kozak += self.kozak_pwm[i][b as usize];
                        }
                    }
                }
                kozak
            }
        }
    }

    /// Scores translation initiation combining eukaryotic Kozak consensus and prokaryotic
    /// Shine-Dalgarno RBS motif (v0.1 compatibility method).
    #[inline]
    pub fn score_initiation(&self, seq: &[u8], atg_pos: usize, is_canonical_atg: bool) -> f32 {
        let mut kozak = if is_canonical_atg { 1.4f32 } else { -0.8f32 };
        for i in 0..10 {
            if (6..=8).contains(&i) {
                continue;
            }
            let p = atg_pos as isize + (i as isize - 6);
            if p >= 0 && (p as usize) < seq.len() {
                if let Some(b) = base_to_idx(seq[p as usize]) {
                    kozak += self.kozak_pwm[i][b as usize];
                }
            }
        }
        let sd = self.score_shine_dalgarno(seq, atg_pos);
        kozak.max(if is_canonical_atg { sd + 1.0 } else { sd - 0.3 })
    }

    /// Scans [-18..-4] upstream of `start_pos` for bacterial Shine-Dalgarno motif (`AGGAGG`)
    /// (v0.1 compatibility method).
    #[inline]
    pub fn score_shine_dalgarno(&self, seq: &[u8], start_pos: usize) -> f32 {
        const SD: [u8; 6] = *b"AGGAGG";
        let mut best = -0.3f32;
        if start_pos < 6 {
            return best;
        }
        let win_start = start_pos.saturating_sub(18);
        let win_end = start_pos.saturating_sub(4);
        for p in win_start..=win_end.min(seq.len().saturating_sub(4)) {
            for motif_off in 0..=2usize {
                let mut matches = 0usize;
                let max_l = (SD.len() - motif_off).min(seq.len() - p);
                for k in 0..max_l {
                    if seq[p + k].to_ascii_uppercase() == SD[motif_off + k] {
                        matches += 1;
                    }
                }
                if matches >= 4 {
                    let spacer = start_pos.saturating_sub(p + max_l);
                    let spacer_bonus = if (4..=10).contains(&spacer) {
                        0.45
                    } else {
                        0.0
                    };
                    let sc = (matches as f32 - 3.0) * 0.9 + spacer_bonus;
                    if sc > best {
                        best = sc;
                    }
                }
            }
        }
        best
    }
}
