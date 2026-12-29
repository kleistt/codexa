use crate::genetic_code::{base_to_idx, codon64_index, GeneticCode};

/// In-frame hexamer (dicodon) coding-potential model initialized from a universal
/// biological prior and self-calibrated via Dirichlet-smoothed anchor counts.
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

        // Dirichlet-smoothed log-odds blended with universal prior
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

/// Eukaryotic splice junction PWMs (5' donor MAG|GTRAGT, 3' acceptor PPT+NYAG|G),
/// Kozak translation initiation PWM, and prokaryotic Shine-Dalgarno RBS scanner.
#[derive(Clone, Debug)]
pub struct SpliceSignals {
    /// 9-position 5' donor PWM: offsets [-3, -2, -1, 0, +1, +2, +3, +4, +5] relative to intron start.
    /// Bases indexed A=0, C=1, G=2, T=3. Values in nats (log2 scaled ~0.693 per bit).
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
        // Positions: [-3: C/A, -2: A, -1: G, 0: G, +1: T(C), +2: A/G, +3: A, +4: G, +5: T]
        let donor_probs: [[f32; 4]; 9] = [
            [0.34, 0.36, 0.18, 0.12], // -3 (M: C/A)
            [0.60, 0.12, 0.13, 0.15], // -2 (A)
            [0.10, 0.04, 0.78, 0.08], // -1 (G)
            [0.0005, 0.0005, 0.9985, 0.0005], // 0 (G)
            [0.0005, 0.012, 0.0005, 0.987], // +1 (T; allow rare GC donor at -4.4 nats relative to GT)
            [0.60, 0.04, 0.32, 0.04], // +2 (R: A/G)
            [0.70, 0.08, 0.12, 0.10], // +3 (A)
            [0.08, 0.05, 0.80, 0.07], // +4 (G)
            [0.17, 0.15, 0.19, 0.49], // +5 (T)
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
            // Polypyrimidine tract: enriched in C/T, peaking near -6..-11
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

    /// Scores 5' splice donor site starting at intron position `pos` (in nats).
    /// Returns NEG_INFINITY if not GT or GC.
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
        // Normalize down slightly since GT itself contributes ~2.77 nats; keep rich contrast.
        score
    }

    /// Scores 3' splice acceptor site where next exon starts at `pos` (intron ends at `pos`, AG at `pos-2..pos`).
    /// Returns NEG_INFINITY if not AG.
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

    /// Scores translation initiation combining eukaryotic Kozak consensus and prokaryotic
    /// Shine-Dalgarno RBS motif (returning max of both signals calibrated in nats).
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

    /// Scans [-18..-4] upstream of `start_pos` for bacterial Shine-Dalgarno motif (`AGGAGG`).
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
