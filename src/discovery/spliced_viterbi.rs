use crate::discovery::sketch::{HomologyField, OrientedSeq};
use crate::genetic_code::{
    base_to_idx, codon64_index, idx_to_base, BoundaryKind, CodonSpan, DiscoveredGene, ExonInterval,
    FrameshiftEvent, FrameshiftKind, GeneticCode, IntronSpan, SpliceClass, AA_STOP,
};
use crate::models::signals::{CodingPotential, SpliceSignals};

// Primary states inside the linear-time Semi-Markov Viterbi decoder
const ST_FLANK5: usize = 0;
const ST_FLANK3: usize = 1;
const ST_EXON: usize = 2;
const N_STATES: usize = 3;

// 21 split-codon intron carry states (shared bijection for U2 and U12):
//  0        => Phase 0 (intron falls cleanly between codons)
//  1..5     => Phase 1 (1 base carried from exon before intron: idx = 1 + b0)
//  5..21    => Phase 2 (2 bases carried from exon before intron: idx = 5 + b0*4 + b1)
pub const N_INTRON_PH: usize = 21;

// Splice class compact 2-bit IDs for BackPtr::aux encoding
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

/// Genetic-code-adaptive piecewise-concave intron length prior (`spec_03` §6.2, `RT-07`, `RT-17`).
///
/// Exact log-concave penalty:
/// - `d < d_min` (or `d < d_min_u12` for U12): `-inf`
/// - `d_min <= d < d_opt`: `-c_short * (d_opt - d)`
/// - `d >= d_opt`: `max(-gamma1 * (d - d_opt), -pi_long - gamma2 * (d - d_opt))`
#[derive(Clone, Copy, Debug)]
pub struct IntronLengthPrior {
    pub d_min: usize,
    pub d_opt: usize,
    pub d_min_u12: usize,
    pub c_short: f32,
    pub gamma1: f32,
    pub gamma2: f32,
    pub pi_long: f32,
}

impl IntronLengthPrior {
    pub fn for_table(gcode: &GeneticCode, min_intron_override: Option<usize>) -> Self {
        let (mut d_min, mut d_opt, c_short, gamma1, d1, gamma2) = match gcode.id {
            6 => (15usize, 22usize, 0.20f32, 5.5e-2f32, 80usize, 1.0e-3f32),
            12 => (30usize, 65usize, 0.08f32, 1.2e-3f32, 1500usize, 5.0e-5f32),
            4 => (100usize, 250usize, 0.02f32, 4.0e-4f32, 5000usize, 1.5e-5f32),
            _ => (30usize, 65usize, 0.08f32, 5.0e-4f32, 4000usize, 1.5e-5f32),
        };
        if let Some(m) = min_intron_override {
            d_min = m.max(10);
            d_opt = d_opt.max(d_min);
        }
        let d_min_u12 = d_min.max(40);
        let pi_long = (gamma1 - gamma2) * (d1 as f32);
        Self {
            d_min,
            d_opt,
            d_min_u12,
            c_short,
            gamma1,
            gamma2,
            pi_long,
        }
    }

    #[inline]
    pub fn score_len(&self, d: usize, is_u12: bool) -> f32 {
        let dm = if is_u12 { self.d_min_u12 } else { self.d_min };
        if d < dm {
            return f32::NEG_INFINITY;
        }
        if d < self.d_opt {
            -self.c_short * (self.d_opt - d) as f32
        } else {
            let ex = (d - self.d_opt) as f32;
            (-self.gamma1 * ex).max(-self.pi_long - self.gamma2 * ex)
        }
    }
}

/// Configuration parameters for v0.3 Pass-1 48-state U2+U12 Semi-Markov Viterbi decoding.
#[derive(Clone, Copy, Debug)]
pub struct Pass1Params {
    pub allow_splicing: bool,
    pub allow_u12: bool,
    pub allow_frameshifts: bool,
    pub force_frameshifts: bool,
    pub min_intron_override: Option<usize>,
    pub is_single_seq: bool,
    pub cohort_has_hom_override: Option<bool>,
}

#[derive(Clone, Copy)]
struct BackPtr {
    prev_pos: u32,
    kind: u8,
    // kind encoding:
    //  0: Flank5 self (p-1)
    //  1: Flank3 self (p-1)
    //  2: Flank5 -> Exon (start codon / partial start; aux: 0=Complete, 1=ContigEdge, 2=HardBrk, 3=Soft)
    //  3: Exon -> Exon normal codon (p-3)
    //  4: Exon -> Flank3 complete terminal stop (p-3..p)
    //  5: Exon -> Flank3 partial 3' end (aux: 1=ContigEdge, 2=HardBrk, 3=Soft)
    //  6: Exon -> Exon FS_INS1 (+1 skipped at p-4, codon p-3..p)
    //  7: Exon -> Exon FS_INS2 (+2 skipped at p-5..p-3, codon p-3..p)
    //  8: Exon -> Exon FS_DEL1 (-1 partial codon seq[p-2..p], non-fabricating)
    //  9: Intron P0 close -> Exon[p] (aux = splice_class_id)
    // 10: Intron P1 close -> Exon[p] (acceptor a = p-2, aux = (splice_class_id << 2) | i0)
    // 11: Intron P2 close -> Exon[p] (acceptor a = p-1, aux = (splice_class_id << 4) | i01)
    // 12: Exon -> Exon FS_DEL2 (-2 partial codon seq[p-1], non-fabricating)
    aux: u8,
}

#[derive(Clone, Copy)]
struct RingTrack {
    score: f32,
    donor_pos: u32,
    splice_id: u8,
}

impl Default for RingTrack {
    fn default() -> Self {
        Self {
            score: f32::NEG_INFINITY,
            donor_pos: u32::MAX,
            splice_id: SC_U2_GTAG,
        }
    }
}

#[derive(Clone, Copy)]
struct ActiveTrack {
    /// Effective frontier key `score_at_don + gamma * (don_start + d_opt)` (in f64 for 100% precision on 300 kb loci).
    eff: f64,
    donor_pos: u32,
    splice_id: u8,
}

impl Default for ActiveTrack {
    fn default() -> Self {
        Self {
            eff: f64::NEG_INFINITY,
            donor_pos: u32::MAX,
            splice_id: SC_U2_GTAG,
        }
    }
}

/// Checks whether the input cohort consists of clean, full-span single-ORF coding sequences
/// (allowing optional trailing stop codons). When `hom` is provided, guards against disguised
/// internal introns (both U2 and U12) and conserved internal stops or UTR flanks.
pub fn check_clean_cds_cohort(
    seqs: &[OrientedSeq],
    gcode: &GeneticCode,
    hom: Option<&[HomologyField]>,
    signals: &SpliceSignals,
) -> bool {
    if seqs.is_empty() {
        return false;
    }
    let mut start_ok = 0usize;
    let mut internal_stop_cons_hits = 0usize;

    for (idx, os) in seqs.iter().enumerate() {
        let len = os.seq.len();
        if len < 30 || len % 3 != 0 {
            return false;
        }
        let acgt_cnt = os
            .seq
            .iter()
            .filter(|&&b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
            .count();
        if acgt_cnt * 4 < len * 3 {
            return false;
        }
        let n_cod = len / 3;
        let last_is_stop = gcode.is_stop_bases(os.seq[len - 3], os.seq[len - 2], os.seq[len - 1]);
        let check_cods = if last_is_stop { n_cod - 1 } else { n_cod };
        for c in 0..check_cods {
            let p = c * 3;
            if gcode.is_stop_bases(os.seq[p], os.seq[p + 1], os.seq[p + 2]) {
                return false;
            }
        }
        if gcode.is_start_bases(os.seq[0], os.seq[1], os.seq[2]) {
            start_ok += 1;
        }

        // Guard against disguised in-frame intron or conserved UTR flank inside multiple-of-3 genomic fragment.
        if let Some(fields) = hom {
            let hf = &fields[idx];
            // Check for strongly negative UTR repulsion in frame 0
            let neg_utr_codons = hf.score[0].iter().filter(|&&v| v < -0.25).count();
            if neg_utr_codons >= 8 {
                return false;
            }
            if hf.stop_cons[..len.saturating_sub(6)]
                .iter()
                .any(|&v| v >= 0.50)
            {
                internal_stop_cons_hits += 1;
            }

            let mut run_start: Option<usize> = None;
            for c in 0..check_cods {
                if hf.score[0][c] < 0.15 {
                    if run_start.is_none() {
                        run_start = Some(c);
                    }
                } else if let Some(rs) = run_start.take() {
                    if (c - rs) * 3 > 60 && rs >= 3 && c + 3 <= check_cods {
                        let d_pos = rs * 3;
                        let a_pos = c * 3;
                        let mut strong_d = false;
                        for dd in d_pos.saturating_sub(6)..=(d_pos + 6).min(len.saturating_sub(2)) {
                            if signals.score_donor(&os.seq, dd) > 5.5
                                || signals.u12_donor_score(&os.seq, dd).0 >= 5.5
                            {
                                strong_d = true;
                                break;
                            }
                        }
                        let mut strong_a = false;
                        for aa in a_pos.saturating_sub(6)..=(a_pos + 6).min(len) {
                            if signals.score_acceptor(&os.seq, aa) > 5.5
                                || signals.u12_acceptor_score(&os.seq, aa, SpliceClass::U12AtAc)
                                    >= 6.5
                                || signals.u12_acceptor_score(&os.seq, aa, SpliceClass::U12GtAg)
                                    >= 6.5
                            {
                                strong_a = true;
                                break;
                            }
                        }
                        if strong_d && strong_a {
                            return false;
                        }
                    }
                }
            }
        }
    }

    if internal_stop_cons_hits * 2 >= seqs.len().max(1) {
        return false;
    }
    start_ok * 2 >= seqs.len() || seqs.iter().all(|s| s.seq.len() % 3 == 0)
}

/// Fast-path extractor for validated clean full-length CDS sequences (strips optional trailing stop).
pub fn extract_clean_cds(os: &OrientedSeq, gcode: &GeneticCode) -> DiscoveredGene {
    let seq = &os.seq;
    let len = seq.len();
    let n_cod = len / 3;
    let has_term_stop = len >= 3 && gcode.is_stop_bases(seq[len - 3], seq[len - 2], seq[len - 1]);
    let coding_cods = if has_term_stop {
        n_cod.saturating_sub(1)
    } else {
        n_cod
    };
    let coding_end = coding_cods * 3;

    let mut codons = Vec::with_capacity(coding_cods);
    for c in 0..coding_cods {
        let p = c * 3;
        let b0 = seq[p];
        let b1 = seq[p + 1];
        let b2 = seq[p + 2];
        let is_start = c == 0 && gcode.is_start_bases(b0, b1, b2);
        codons.push(CodonSpan::complete(
            [b0, b1, b2],
            [p, p + 1, p + 2],
            gcode,
            0,
            false,
            0,
            is_start,
        ));
    }

    let partial_5p = len >= 3 && !gcode.is_start_bases(seq[0], seq[1], seq[2]);
    let partial_3p = !has_term_stop;
    let terminal_stop = if has_term_stop {
        Some((coding_end, len))
    } else {
        None
    };

    DiscoveredGene {
        seq_id: os.id.clone(),
        orig_len: os.orig_len,
        strand: os.strand,
        oriented_seq_len: len,
        codons,
        exons: vec![ExonInterval {
            start: 0,
            end: coding_end,
            phase: 0,
            mean_homology: 1.0,
        }],
        introns: Vec::new(),
        frameshifts: Vec::new(),
        terminal_stop,
        terminal_stop_bases: crate::genetic_code::extract_stop_bases(seq, terminal_stop),
        partial_5p,
        partial_3p,
        boundary_5p: if partial_5p {
            BoundaryKind::ContigEdge
        } else {
            BoundaryKind::Complete
        },
        boundary_3p: if partial_3p {
            BoundaryKind::ContigEdge
        } else {
            BoundaryKind::Complete
        },
        total_score: coding_cods as f32 * 2.0,
        pass_used: 0,
    }
}

/// Backward-compatible v0.1 entry point delegating directly to the v0.3 48-state U2+U12 Viterbi engine.
#[allow(clippy::too_many_arguments)]
pub fn decode_gene_pass1(
    os: &OrientedSeq,
    hom: &HomologyField,
    gcode: &GeneticCode,
    coding_pot: &CodingPotential,
    signals: &SpliceSignals,
    allow_splicing: bool,
    allow_frameshifts: bool,
    min_intron_len: usize,
) -> DiscoveredGene {
    let min_override = if min_intron_len == 30 && gcode.default_min_intron() != 30 {
        None
    } else {
        Some(min_intron_len)
    };
    let params = Pass1Params {
        allow_splicing,
        allow_u12: allow_splicing,
        allow_frameshifts,
        force_frameshifts: false,
        min_intron_override: min_override,
        is_single_seq: false,
        cohort_has_hom_override: None,
    };
    decode_gene_pass1_v2(os, hom, gcode, coding_pot, signals, &params)
}

#[inline]
fn has_nnn_run_before(seq: &[u8], pos: usize) -> bool {
    let lo = pos.saturating_sub(12);
    let mut run = 0usize;
    for &b in &seq[lo..pos] {
        if b.to_ascii_uppercase() == b'N' {
            run += 1;
            if run >= 3 {
                return true;
            }
        } else {
            run = 0;
        }
    }
    false
}

#[inline]
fn has_nnn_run_after(seq: &[u8], pos: usize) -> bool {
    let hi = (pos + 12).min(seq.len());
    let mut run = 0usize;
    for &b in &seq[pos..hi] {
        if b.to_ascii_uppercase() == b'N' {
            run += 1;
            if run >= 3 {
                return true;
            }
        } else {
            run = 0;
        }
    }
    false
}

/// Linear-time 48-state U2+U12 Semi-Markov Coding-Splicing & Non-Fabricating 4-Event Frameshift
/// Viterbi decoder (`spec_03` §6–§7, `Patch U1`, `Patch U3`, `RT-07`, `RT-17`).
pub fn decode_gene_pass1_v2(
    os: &OrientedSeq,
    hom: &HomologyField,
    gcode: &GeneticCode,
    coding_pot: &CodingPotential,
    signals: &SpliceSignals,
    params: &Pass1Params,
) -> DiscoveredGene {
    let seq = &os.seq;
    let l = seq.len();
    if l < 12 {
        return extract_clean_cds(os, gcode);
    }

    let (win_lo, win_hi) = hom.active_locus.unwrap_or((0, l));
    let allow_splicing = params.allow_splicing;
    let allow_u12 = allow_splicing && params.allow_u12;
    let has_any_hom = !params.is_single_seq
        && (0..3).any(|r| hom.score[r].iter().any(|&v| v > 0.5));
    let eff_has_hom = params.cohort_has_hom_override.unwrap_or(has_any_hom);
    let allow_frameshifts =
        params.force_frameshifts || (params.allow_frameshifts && !params.is_single_seq && eff_has_hom);
    let len_prior = IntronLengthPrior::for_table(gcode, params.min_intron_override);
    let d_min = len_prior.d_min;
    let d_opt = len_prior.d_opt;
    let d_min_u12 = len_prior.d_min_u12;
    let d_u12_mat = d_opt.max(46);

    // Calibrated natural-log scoring weights
    let w_hom = if params.is_single_seq { 0.0f32 } else { 1.05f32 };
    let w_wobble = if params.is_single_seq { 0.0f32 } else { 1.15f32 };
    let w_hex = if params.is_single_seq { 1.60f32 } else { 0.48f32 };
    let base_exon_codon = if eff_has_hom {
        -1.20f32
    } else if params.is_single_seq {
        0.28f32
    } else {
        0.35f32
    };
    let w_splice = if params.is_single_seq { 0.72f32 } else { 0.58f32 };
    let w_init = if params.is_single_seq { 1.00f32 } else { 0.78f32 };
    let init_bias = if gcode.id == 11 { -0.40f32 } else { -1.10f32 };
    let stop_bonus = 3.20f32;

    // 3-tier boundary penalties (`spec_03` §7.4)
    let edge_partial_pen = -2.0f32;
    let hard_brk_pen = -3.5f32;
    let soft_int_pen = -7.5f32;

    // Spliceosome opening priors calibrated against `signals.rs` U2 & U12 log-odds PWMs
    let u2_gtag_open = if gcode.id == 6 { -6.80f32 } else { -9.60f32 };
    let u2_gcag_open = -10.20f32;
    let u12_atac_open = -11.50f32;
    let u12_gtag_open = -10.80f32;

    // Precompute O(L) prefix sums of homology, dicodon coding potential, and next in-frame stop
    // so Soft Additive Frameshift Gating & Tier-C internal partial checks run in O(1)!
    let mut hom_pref: [Vec<f32>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut cpot_pref: [Vec<f32>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut next_stop: [Vec<u32>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    for r in 0..3usize {
        let nc = hom.score[r].len();
        let mut hp = vec![0.0f32; nc + 1];
        let mut cp = vec![0.0f32; nc + 1];
        let mut ns = vec![u32::MAX; nc + 1];
        for c in 0..nc {
            hp[c + 1] = hp[c] + hom.score[r][c];
            let p = r + c * 3;
            cp[c + 1] = cp[c] + coding_pot.score_codon(seq, p);
        }
        let mut dist = 10_000u32;
        for c in (0..nc).rev() {
            let p = r + c * 3;
            if p + 3 <= l && gcode.is_stop_bases(seq[p], seq[p + 1], seq[p + 2]) {
                dist = 0;
            } else {
                dist = dist.saturating_add(1);
            }
            ns[c] = dist;
        }
        hom_pref[r] = hp;
        cpot_pref[r] = cp;
        next_stop[r] = ns;
    }

    let mean_hom_dn = |pos: usize, w: usize| -> f32 {
        let r = pos % 3;
        let c0 = pos / 3;
        let nc = hom.score[r].len();
        let c1 = (c0 + w).min(nc);
        if c1 <= c0 {
            return 0.0;
        }
        (hom_pref[r][c1] - hom_pref[r][c0]) / (c1 - c0) as f32
    };
    let mean_hom_up = |pos: usize, w: usize| -> f32 {
        let r = pos % 3;
        let c1 = (pos / 3).min(hom.score[r].len());
        let c0 = c1.saturating_sub(w);
        if c1 <= c0 {
            return 0.0;
        }
        (hom_pref[r][c1] - hom_pref[r][c0]) / (c1 - c0) as f32
    };
    let mean_cpot_dn = |pos: usize, w: usize| -> f32 {
        let r = pos % 3;
        let c0 = pos / 3;
        let nc = hom.score[r].len();
        let c1 = (c0 + w).min(nc);
        if c1 <= c0 {
            return 0.0;
        }
        (cpot_pref[r][c1] - cpot_pref[r][c0]) / (c1 - c0) as f32
    };
    let mean_cpot_up = |pos: usize, w: usize| -> f32 {
        let r = pos % 3;
        let c1 = (pos / 3).min(hom.score[r].len());
        let c0 = c1.saturating_sub(w);
        if c1 <= c0 {
            return 0.0;
        }
        (cpot_pref[r][c1] - cpot_pref[r][c0]) / (c1 - c0) as f32
    };
    let dist_to_stop = |pos: usize| -> u32 {
        let r = pos % 3;
        let c = pos / 3;
        next_stop[r].get(c).copied().unwrap_or(10_000)
    };

    // Precompute U2 & U12 donor/acceptor scores + Conserved-Stop bypass penalties (`spec_03` §5.3 & §6.1)
    let mut u2_donor_sc = vec![f32::NEG_INFINITY; l + 1];
    let mut u2_donor_gc = vec![false; l + 1];
    let mut u2_acc_sc = vec![f32::NEG_INFINITY; l + 1];
    let mut u12_don_sc = vec![f32::NEG_INFINITY; l + 1];
    let mut u12_don_cls = vec![0u8; l + 1]; // SC_U12_ATAC or SC_U12_GTAG
    let mut u12_acc_atac_pre = vec![false; l + 1];
    let mut u12_acc_gtag_pre = vec![false; l + 1];
    let mut stop_bypass_pen = vec![0.0f32; l + 1];

    // Suffix max coding homology so conserved-stop barriers only fire at true 3' termini
    // and never penalize Phase-2 `GTGAGT` donor `TGA` stops that have downstream coding exons!
    let mut max_hom_after = vec![0.0f32; l + 2];
    if has_any_hom {
        let mut cur = 0.0f32;
        for p in (0..l).rev() {
            let h = hom.score[p % 3].get(p / 3).copied().unwrap_or(0.0);
            if h > cur {
                cur = h;
            }
            max_hom_after[p] = cur;
        }
    }

    if allow_splicing {
        let is_ciliate = gcode.id == 6;
        for p in 0..l {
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
                    u2_donor_sc[p] = if is_ciliate && !is_gc { sc.max(0.0) + 1.0 } else { sc };
                    u2_donor_gc[p] = is_gc;
                }
            }
            if p >= 2 && SpliceSignals::is_valid_acceptor(seq, p) {
                let sc = signals.score_acceptor(seq, p);
                if is_ciliate {
                    // Ciliate tiny 15-25 bp introns are AT-rich and lack a vertebrate polypyrimidine tract.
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
                    if signals.u12_acceptor_score(seq, p, SpliceClass::U12AtAc) >= 6.5 {
                        u12_acc_atac_pre[p] = true;
                    }
                    if signals.u12_acceptor_score(seq, p, SpliceClass::U12GtAg) >= 6.5 {
                        u12_acc_gtag_pre[p] = true;
                    }
                }
            }
        }
    }

    let mut dp = vec![[f32::NEG_INFINITY; N_STATES]; l + 1];
    let mut bp = vec![
        [BackPtr {
            prev_pos: 0,
            kind: 0,
            aux: 0,
        }; N_STATES];
        l + 1
    ];
    dp[0][ST_FLANK5] = 0.0;

    // Exact Keyed Ring Buffer (`RT-07` / `Patch U3`): indexed strictly by `don_start = g + phase`!
    let ring_len = d_opt + 4;
    let mut u2_ring = vec![[RingTrack::default(); N_INTRON_PH]; ring_len];
    let mut u2_active = [[ActiveTrack::default(); N_INTRON_PH]; 2]; // [ShortRegime, LongRegime]

    // Dedicated U12 21-carry tracks separated by subtype (AT-AC vs GT-AG, zero cross-pairing!)
    let mut u12_atac_active = [[ActiveTrack::default(); N_INTRON_PH]; 2];
    let mut u12_gtag_active = [[ActiveTrack::default(); N_INTRON_PH]; 2];
    let mut u12_atac_pending: [Vec<RingTrack>; N_INTRON_PH] = std::array::from_fn(|_| Vec::new());
    let mut u12_gtag_pending: [Vec<RingTrack>; N_INTRON_PH] = std::array::from_fn(|_| Vec::new());

    // Helper: codon emission score at genomic position p (seq[p..p+3]).
    let codon_score = |p: usize| -> f32 {
        let r = p % 3;
        let c = p / 3;
        let h = hom.score[r].get(c).copied().unwrap_or(0.0);
        let w = hom.wobble[r].get(c).copied().unwrap_or(0.0);
        let hx = coding_pot.score_codon(seq, p);
        base_exon_codon + w_hom * h + w_wobble * w + w_hex * hx
    };

    let b_stop_cons = |p: usize| -> f32 {
        if p + 36 < l && max_hom_after[p + 36] >= 1.25 {
            0.0
        } else {
            6.0 * ((hom.stop_cons[p] - 0.15) / 0.65).clamp(0.0, 1.0)
        }
    };

    // Soft Additive Frameshift Penalty (`spec_03` §7.3, continuous, zero binary H-hole blindness!)
    let soft_fs_penalty = |p: usize, delta_g: usize, pi_base: f32| -> f32 {
        let q = p + delta_g;
        let h_up = mean_hom_up(p, 2).max(mean_hom_up(p, 6));
        let h_dn_new = mean_hom_dn(q, 2).max(mean_hom_dn(q, 6));
        let h_dn_old = mean_hom_dn(p, 4);
        let e_h = h_up + h_dn_new - 1.25 * h_dn_old;

        let c_dn_new = mean_cpot_dn(q, 6);
        let c_dn_old = mean_cpot_dn(p, 6);
        let old_stop_soon = dist_to_stop(p) <= 12;
        let new_long_orf = dist_to_stop(q) >= 12;
        let e_c = (c_dn_new - c_dn_old).max(0.0)
            + if old_stop_soon && new_long_orf {
                1.2
            } else {
                0.0
            };

        let sw = (0.95 * e_h + 0.6 * e_c).clamp(-2.0, 6.5);
        let (eff_base, floor) = if gcode.id == 11 {
            (pi_base + 2.0, 6.8f32)
        } else {
            (pi_base, 3.6f32)
        };
        -(eff_base - 1.05 * sw).max(floor)
    };

    let g1 = len_prior.gamma1 as f64;
    let g2 = len_prior.gamma2 as f64;

    for p in 0..=l {
        // 1. Mature donors whose `don_start == p - d_opt` into the 2 scalar concave tracks (`RT-07`).
        if allow_splicing && p >= d_opt {
            let ds = p - d_opt;
            let slot = ds % ring_len;
            for ph in 0..N_INTRON_PH {
                let tr = u2_ring[slot][ph];
                if tr.score.is_finite() && tr.donor_pos as usize == ds {
                    let eff0 = tr.score as f64 + g1 * (p as f64);
                    if eff0 > u2_active[0][ph].eff {
                        u2_active[0][ph] = ActiveTrack {
                            eff: eff0,
                            donor_pos: tr.donor_pos,
                            splice_id: tr.splice_id,
                        };
                    }
                    let eff1 = (tr.score - len_prior.pi_long) as f64 + g2 * (p as f64);
                    if eff1 > u2_active[1][ph].eff {
                        u2_active[1][ph] = ActiveTrack {
                            eff: eff1,
                            donor_pos: tr.donor_pos,
                            splice_id: tr.splice_id,
                        };
                    }
                    u2_ring[slot][ph] = RingTrack::default();
                }
            }
        }

        // Mature U12 pending donors reaching `p - d_u12_mat` (where BPS window no longer clips at donor!)
        if allow_u12 && p >= d_u12_mat {
            let thresh_ds = p - d_u12_mat;
            for ph in 0..N_INTRON_PH {
                if !u12_atac_pending[ph].is_empty() {
                    let mut keep = 0usize;
                    for i in 0..u12_atac_pending[ph].len() {
                        let tr = u12_atac_pending[ph][i];
                        let ds = tr.donor_pos as usize;
                        if ds <= thresh_ds {
                            let d_at = ds + d_opt;
                            let eff0 = tr.score as f64 + g1 * (d_at as f64);
                            if eff0 > u12_atac_active[0][ph].eff {
                                u12_atac_active[0][ph] = ActiveTrack {
                                    eff: eff0,
                                    donor_pos: tr.donor_pos,
                                    splice_id: SC_U12_ATAC,
                                };
                            }
                            let eff1 = (tr.score - len_prior.pi_long) as f64 + g2 * (d_at as f64);
                            if eff1 > u12_atac_active[1][ph].eff {
                                u12_atac_active[1][ph] = ActiveTrack {
                                    eff: eff1,
                                    donor_pos: tr.donor_pos,
                                    splice_id: SC_U12_ATAC,
                                };
                            }
                        } else {
                            u12_atac_pending[ph][keep] = tr;
                            keep += 1;
                        }
                    }
                    u12_atac_pending[ph].truncate(keep);
                }
                if !u12_gtag_pending[ph].is_empty() {
                    let mut keep = 0usize;
                    for i in 0..u12_gtag_pending[ph].len() {
                        let tr = u12_gtag_pending[ph][i];
                        let ds = tr.donor_pos as usize;
                        if ds <= thresh_ds {
                            let d_at = ds + d_opt;
                            let eff0 = tr.score as f64 + g1 * (d_at as f64);
                            if eff0 > u12_gtag_active[0][ph].eff {
                                u12_gtag_active[0][ph] = ActiveTrack {
                                    eff: eff0,
                                    donor_pos: tr.donor_pos,
                                    splice_id: SC_U12_GTAG,
                                };
                            }
                            let eff1 = (tr.score - len_prior.pi_long) as f64 + g2 * (d_at as f64);
                            if eff1 > u12_gtag_active[1][ph].eff {
                                u12_gtag_active[1][ph] = ActiveTrack {
                                    eff: eff1,
                                    donor_pos: tr.donor_pos,
                                    splice_id: SC_U12_GTAG,
                                };
                            }
                        } else {
                            u12_gtag_pending[ph][keep] = tr;
                            keep += 1;
                        }
                    }
                    u12_gtag_pending[ph].truncate(keep);
                }
            }
        }

        // 2. FLANK_5 & FLANK_3 self transitions
        if p > 0 && dp[p - 1][ST_FLANK5] > dp[p][ST_FLANK5] {
            dp[p][ST_FLANK5] = dp[p - 1][ST_FLANK5];
            bp[p][ST_FLANK5] = BackPtr {
                prev_pos: (p - 1) as u32,
                kind: 0,
                aux: 0,
            };
        }
        if p > 0 && dp[p - 1][ST_FLANK3] > dp[p][ST_FLANK3] {
            dp[p][ST_FLANK3] = dp[p - 1][ST_FLANK3];
            bp[p][ST_FLANK3] = BackPtr {
                prev_pos: (p - 1) as u32,
                kind: 1,
                aux: 0,
            };
        }

        // 3. Close U2 & U12 introns at valid 3' acceptors `a = p` (strictly inside active locus window)
        let in_win = p >= win_lo && p <= win_hi;
        if allow_splicing && in_win && p >= d_min {
            // Helper closure querying best U2 track for carry state `ph` at acceptor `p`
            let best_u2_at = |ph: usize| -> (f32, u32, u8) {
                let mut best_sc = f32::NEG_INFINITY;
                let mut best_don = u32::MAX;
                let mut best_sid = SC_U2_GTAG;

                // Matured d >= d_opt (2 concave channels)
                let a0 = u2_active[0][ph];
                if a0.eff.is_finite() {
                    let sc = (a0.eff - g1 * (p as f64)) as f32;
                    if sc > best_sc {
                        best_sc = sc;
                        best_don = a0.donor_pos;
                        best_sid = a0.splice_id;
                    }
                }
                let a1 = u2_active[1][ph];
                if a1.eff.is_finite() {
                    let sc = (a1.eff - g2 * (p as f64)) as f32;
                    if sc > best_sc {
                        best_sc = sc;
                        best_don = a1.donor_pos;
                        best_sid = a1.splice_id;
                    }
                }
                // Short-ramp d in [d_min, d_opt) (exact ring slice scan, amortized < 2 ops/bp!)
                if d_min < d_opt && p >= d_min {
                    let hi_len = d_opt.min(p + 1);
                    for d_len in d_min..hi_len {
                        let ds = p - d_len;
                        let tr = u2_ring[ds % ring_len][ph];
                        if tr.score.is_finite() && tr.donor_pos as usize == ds {
                            let sc = tr.score - len_prior.c_short * (d_opt - d_len) as f32;
                            if sc > best_sc {
                                best_sc = sc;
                                best_don = tr.donor_pos;
                                best_sid = tr.splice_id;
                            }
                        }
                    }
                }
                (best_sc, best_don, best_sid)
            };

            // U2 Acceptor Closures
            if u2_acc_sc[p].is_finite() {
                let asc = w_splice * u2_acc_sc[p];

                // Phase 0 -> EXON[p]
                let p0_h = hom.score[p % 3].get(p / 3).copied().unwrap_or(0.0);
                if !has_any_hom || p0_h >= 0.40 || mean_hom_dn(p, 4) >= 0.65 {
                    let (tr_sc, don_p, sid) = best_u2_at(0);
                    if tr_sc.is_finite() {
                        let cand = tr_sc + asc;
                        if cand > dp[p][ST_EXON] {
                            dp[p][ST_EXON] = cand;
                            bp[p][ST_EXON] = BackPtr {
                                prev_pos: don_p,
                                kind: 9,
                                aux: sid,
                            };
                        }
                    }
                }

                // Phase 1 -> EXON[p+2]
                if p + 2 <= l {
                    let h_adj = hom.score[(p + 2) % 3].get((p + 2) / 3).copied().unwrap_or(0.0);
                    if !has_any_hom || h_adj >= 0.40 || mean_hom_dn(p + 2, 4) >= 0.65 {
                        let b1 = seq[p];
                        let b2 = seq[p + 1];
                        for i0 in 0..4u8 {
                            let (tr_sc, don_p, sid) = best_u2_at(1 + i0 as usize);
                            if !tr_sc.is_finite() {
                                continue;
                            }
                            let b0 = idx_to_base(i0);
                            if gcode.is_stop_bases(b0, b1, b2) {
                                continue;
                            }
                            let split_bonus = match codon64_index(b0, b1, b2) {
                                Some(c64) => w_hex * coding_pot.codon_llr[c64 as usize],
                                None => 0.0,
                            };
                            let cand = tr_sc
                                + asc
                                + base_exon_codon
                                + split_bonus
                                + 0.55 * w_hom * h_adj.max(0.0);
                            if cand > dp[p + 2][ST_EXON] {
                                dp[p + 2][ST_EXON] = cand;
                                bp[p + 2][ST_EXON] = BackPtr {
                                    prev_pos: don_p,
                                    kind: 10,
                                    aux: (sid << 2) | i0,
                                };
                            }
                        }
                    }
                }

                // Phase 2 -> EXON[p+1]
                if p + 1 <= l {
                    let h_adj = hom.score[(p + 1) % 3].get((p + 1) / 3).copied().unwrap_or(0.0);
                    if !has_any_hom || h_adj >= 0.40 || mean_hom_dn(p + 1, 4) >= 0.65 {
                        let b2 = seq[p];
                        for i01 in 0..16u8 {
                            let (tr_sc, don_p, sid) = best_u2_at(5 + i01 as usize);
                            if !tr_sc.is_finite() {
                                continue;
                            }
                            let b0 = idx_to_base(i01 >> 2);
                            let b1 = idx_to_base(i01 & 3);
                            if gcode.is_stop_bases(b0, b1, b2) {
                                continue;
                            }
                            let split_bonus = match codon64_index(b0, b1, b2) {
                                Some(c64) => w_hex * coding_pot.codon_llr[c64 as usize],
                                None => 0.0,
                            };
                            let cand = tr_sc
                                + asc
                                + base_exon_codon
                                + split_bonus
                                + 0.55 * w_hom * h_adj.max(0.0);
                            if cand > dp[p + 1][ST_EXON] {
                                dp[p + 1][ST_EXON] = cand;
                                bp[p + 1][ST_EXON] = BackPtr {
                                    prev_pos: don_p,
                                    kind: 11,
                                    aux: (sid << 4) | i01,
                                };
                            }
                        }
                    }
                }
            }

            // U12 Acceptor Closures (`AT-AC` and `U12 GT-AG`, strictly bounded BPS per RT-17!)
            if allow_u12 && p >= d_min_u12 {
                let mut try_u12_subtype = |sub_cls: SpliceClass,
                                           sid: u8,
                                           act: &[[ActiveTrack; N_INTRON_PH]; 2],
                                           pend: &[Vec<RingTrack>; N_INTRON_PH]| {
                    let full_acc = signals.u12_acceptor_score(seq, p, sub_cls);
                    if full_acc < 6.5 {
                        return;
                    }
                    let best_u12_at = |ph: usize| -> (f32, u32) {
                        let mut best_sc = f32::NEG_INFINITY;
                        let mut best_don = u32::MAX;
                        let a0 = act[0][ph];
                        if a0.eff.is_finite() {
                            let sc = (a0.eff - g1 * (p as f64)) as f32 + w_splice * full_acc;
                            if sc > best_sc {
                                best_sc = sc;
                                best_don = a0.donor_pos;
                            }
                        }
                        let a1 = act[1][ph];
                        if a1.eff.is_finite() {
                            let sc = (a1.eff - g2 * (p as f64)) as f32 + w_splice * full_acc;
                            if sc > best_sc {
                                best_sc = sc;
                                best_don = a1.donor_pos;
                            }
                        }
                        for tr in &pend[ph] {
                            let ds = tr.donor_pos as usize;
                            if p >= ds + d_min_u12 {
                                let b_acc = signals.u12_acceptor_score_bounded(seq, ds, p, sub_cls);
                                if b_acc >= 6.5 {
                                    let l_sc = len_prior.score_len(p - ds, true);
                                    let sc = tr.score + l_sc + w_splice * b_acc;
                                    if sc > best_sc {
                                        best_sc = sc;
                                        best_don = tr.donor_pos;
                                    }
                                }
                            }
                        }
                        (best_sc, best_don)
                    };

                    // Phase 0
                    let (sc0, don0) = best_u12_at(0);
                    if sc0 > dp[p][ST_EXON] {
                        dp[p][ST_EXON] = sc0;
                        bp[p][ST_EXON] = BackPtr {
                            prev_pos: don0,
                            kind: 9,
                            aux: sid,
                        };
                    }
                    // Phase 1
                    if p + 2 <= l {
                        let h_adj = hom.score[(p + 2) % 3].get((p + 2) / 3).copied().unwrap_or(0.0);
                        let (b1, b2) = (seq[p], seq[p + 1]);
                        for i0 in 0..4u8 {
                            let (sc1, don1) = best_u12_at(1 + i0 as usize);
                            if !sc1.is_finite() {
                                continue;
                            }
                            let b0 = idx_to_base(i0);
                            if gcode.is_stop_bases(b0, b1, b2) {
                                continue;
                            }
                            let split_bonus = match codon64_index(b0, b1, b2) {
                                Some(c64) => w_hex * coding_pot.codon_llr[c64 as usize],
                                None => 0.0,
                            };
                            let cand = sc1 + base_exon_codon + split_bonus + 0.55 * w_hom * h_adj.max(0.0);
                            if cand > dp[p + 2][ST_EXON] {
                                dp[p + 2][ST_EXON] = cand;
                                bp[p + 2][ST_EXON] = BackPtr {
                                    prev_pos: don1,
                                    kind: 10,
                                    aux: (sid << 2) | i0,
                                };
                            }
                        }
                    }
                    // Phase 2
                    if p + 1 <= l {
                        let h_adj = hom.score[(p + 1) % 3].get((p + 1) / 3).copied().unwrap_or(0.0);
                        let b2 = seq[p];
                        for i01 in 0..16u8 {
                            let (sc2, don2) = best_u12_at(5 + i01 as usize);
                            if !sc2.is_finite() {
                                continue;
                            }
                            let b0 = idx_to_base(i01 >> 2);
                            let b1 = idx_to_base(i01 & 3);
                            if gcode.is_stop_bases(b0, b1, b2) {
                                continue;
                            }
                            let split_bonus = match codon64_index(b0, b1, b2) {
                                Some(c64) => w_hex * coding_pot.codon_llr[c64 as usize],
                                None => 0.0,
                            };
                            let cand = sc2 + base_exon_codon + split_bonus + 0.55 * w_hom * h_adj.max(0.0);
                            if cand > dp[p + 1][ST_EXON] {
                                dp[p + 1][ST_EXON] = cand;
                                bp[p + 1][ST_EXON] = BackPtr {
                                    prev_pos: don2,
                                    kind: 11,
                                    aux: (sid << 4) | i01,
                                };
                            }
                        }
                    }
                };

                if u12_acc_atac_pre[p] {
                    try_u12_subtype(
                        SpliceClass::U12AtAc,
                        SC_U12_ATAC,
                        &u12_atac_active,
                        &u12_atac_pending,
                    );
                }
                if u12_acc_gtag_pre[p] {
                    try_u12_subtype(
                        SpliceClass::U12GtAg,
                        SC_U12_GTAG,
                        &u12_gtag_active,
                        &u12_gtag_pending,
                    );
                }
            }
        }

        // 4. Outgoing transitions from FLANK_5[p] -> EXON[p+3] (3-Tier 5' Boundaries, `spec_03` §7.4)
        let f5 = dp[p][ST_FLANK5];
        if f5.is_finite() && p >= win_lo && p + 3 <= win_hi {
            let b0 = seq[p];
            let b1 = seq[p + 1];
            let b2 = seq[p + 2];
            if !gcode.is_stop_bases(b0, b1, b2) {
                let h = hom.score[p % 3].get(p / 3).copied().unwrap_or(0.0);
                let cod_em = codon_score(p);

                // Tier 1: Complete valid start codon (table-aware Kozak / Table-11 ATG/GTG/TTG + RBS)
                let st_v2 = signals.start_codon_score_v2(seq, p, gcode);
                if st_v2.is_finite() {
                    let is_atg = GeneticCode::is_canonical_atg(b0, b1, b2);
                    let nuclear_alt_pen =
                        if matches!(gcode.id, 1 | 6 | 12) && !is_atg { -2.0f32 } else { 0.0 };
                    let c_step = (mean_cpot_dn(p, 5) - mean_cpot_up(p, 5)).clamp(-1.0, 2.0);
                    let start_anchor = 3.0 * hom.start_cons[p];
                    let init_sc = init_bias
                        + w_init * st_v2
                        + nuclear_alt_pen
                        + 0.45 * c_step
                        + start_anchor
                        + 0.35 * h.max(0.0);
                    let cand = f5 + init_sc + cod_em;
                    if cand > dp[p + 3][ST_EXON] {
                        dp[p + 3][ST_EXON] = cand;
                        bp[p + 3][ST_EXON] = BackPtr {
                            prev_pos: p as u32,
                            kind: 2,
                            aux: 0, // Complete
                        };
                    }
                } else if p <= 2 {
                    // Tier 2: Contig-edge 5' partial (modest -2.0 penalty; gated on coding/hom evidence)
                    let edge_ok = params.is_single_seq
                        || !has_any_hom
                        || mean_hom_dn(p, 4) > 0.25
                        || mean_cpot_dn(p, 5) > 0.05;
                    if edge_ok {
                        let cand = f5 + edge_partial_pen + cod_em;
                        if cand > dp[p + 3][ST_EXON] {
                            dp[p + 3][ST_EXON] = cand;
                            bp[p + 3][ST_EXON] = BackPtr {
                                prev_pos: p as u32,
                                kind: 2,
                                aux: 1, // ContigEdge
                            };
                        }
                    }
                } else if has_any_hom && p + 12 <= win_hi {
                    // Tier 3: Evidence-gated internal partial 5' entry (HardBrk after NNN or SoftDrop)
                    let h_dn4 = mean_hom_dn(p, 4);
                    if h_dn4 > 1.0 {
                        let nnn_brk = has_nnn_run_before(seq, p);
                        let near_start = {
                            let up_hit = (p.saturating_sub(6)..=(p + 6).min(l - 3))
                                .step_by(3)
                                .any(|sp| {
                                    sp % 3 == p % 3
                                        && gcode.is_start_bases(seq[sp], seq[sp + 1], seq[sp + 2])
                                });
                            let dn_hit = (p..=(p + 36).min(l.saturating_sub(3)))
                                .step_by(3)
                                .any(|sp| {
                                    gcode.is_start_bases(seq[sp], seq[sp + 1], seq[sp + 2])
                                        && signals.start_codon_score_v2(seq, sp, gcode)
                                            >= if gcode.id == 11 { 0.3 } else { 0.8 }
                                });
                            up_hit || dn_hit
                        };
                        if nnn_brk {
                            let cand = f5 + hard_brk_pen + cod_em;
                            if cand > dp[p + 3][ST_EXON] {
                                dp[p + 3][ST_EXON] = cand;
                                bp[p + 3][ST_EXON] = BackPtr {
                                    prev_pos: p as u32,
                                    kind: 2,
                                    aux: 2, // InternalHardBrk
                                };
                            }
                        } else if !near_start {
                            let h_up4 = mean_hom_up(p, 4);
                            let stop_before = (1..=4usize).any(|k| {
                                p >= 3 * k
                                    && gcode.is_stop_bases(
                                        seq[p - 3 * k],
                                        seq[p - 3 * k + 1],
                                        seq[p - 3 * k + 2],
                                    )
                            });
                            if h_up4 <= 0.05 || stop_before {
                                let cand = f5 + soft_int_pen + cod_em;
                                if cand > dp[p + 3][ST_EXON] {
                                    dp[p + 3][ST_EXON] = cand;
                                    bp[p + 3][ST_EXON] = BackPtr {
                                        prev_pos: p as u32,
                                        kind: 2,
                                        aux: 3, // InternalSoft
                                    };
                                }
                            }
                        }
                    }
                }
            }
        }

        // 5. Outgoing transitions from EXON[p]
        let ex = dp[p][ST_EXON];
        if ex.is_finite() && p <= win_hi {
            // 5a. Normal codon or complete terminal stop (p -> p+3)
            if p + 3 <= win_hi {
                let b0 = seq[p];
                let b1 = seq[p + 1];
                let b2 = seq[p + 2];
                if gcode.is_stop_bases(b0, b1, b2) {
                    let cand = ex + stop_bonus + b_stop_cons(p);
                    if cand > dp[p + 3][ST_FLANK3] {
                        dp[p + 3][ST_FLANK3] = cand;
                        bp[p + 3][ST_FLANK3] = BackPtr {
                            prev_pos: p as u32,
                            kind: 4,
                            aux: 0,
                        };
                    }
                } else {
                    let cand = ex + codon_score(p);
                    if cand > dp[p + 3][ST_EXON] {
                        dp[p + 3][ST_EXON] = cand;
                        bp[p + 3][ST_EXON] = BackPtr {
                            prev_pos: p as u32,
                            kind: 3,
                            aux: 0,
                        };
                    }
                }
            }

            // 5b. 3-Tier Partial 3' exits (ContigEdge / InternalHardBrk / InternalSoft)
            if p + 3 > l {
                let cand = ex + edge_partial_pen;
                if cand > dp[p][ST_FLANK3] {
                    dp[p][ST_FLANK3] = cand;
                    bp[p][ST_FLANK3] = BackPtr {
                        prev_pos: p as u32,
                        kind: 5,
                        aux: 1, // ContigEdge
                    };
                }
            } else if p + 3 > win_hi {
                let cand = ex + edge_partial_pen;
                if cand > dp[p][ST_FLANK3] {
                    dp[p][ST_FLANK3] = cand;
                    bp[p][ST_FLANK3] = BackPtr {
                        prev_pos: p as u32,
                        kind: 5,
                        aux: 1,
                    };
                }
            } else if has_any_hom && p >= win_lo + 12 {
                let h_up4 = mean_hom_up(p, 4);
                if h_up4 > 1.0 {
                    if has_nnn_run_after(seq, p) {
                        let cand = ex + hard_brk_pen;
                        if cand > dp[p][ST_FLANK3] {
                            dp[p][ST_FLANK3] = cand;
                            bp[p][ST_FLANK3] = BackPtr {
                                prev_pos: p as u32,
                                kind: 5,
                                aux: 2, // InternalHardBrk
                            };
                        }
                    } else if mean_hom_dn(p, 4) <= 0.05 {
                        let near_stop = (p.saturating_sub(6)..=(p + 6).min(l - 3))
                            .step_by(3)
                            .any(|sp| {
                                sp % 3 == p % 3 && gcode.is_stop_bases(seq[sp], seq[sp + 1], seq[sp + 2])
                            });
                        if !near_stop {
                            let cand = ex + soft_int_pen;
                            if cand > dp[p][ST_FLANK3] {
                                dp[p][ST_FLANK3] = cand;
                                bp[p][ST_FLANK3] = BackPtr {
                                    prev_pos: p as u32,
                                    kind: 5,
                                    aux: 3, // InternalSoft
                                };
                            }
                        }
                    }
                }
            }

            // 5c. Complete 4-Event Non-Fabricating Frameshift Algebra (+1, +2, -1, -2)
            // with Soft Additive Gate & Anti-Operon-Fusion Guard (`spec_03` §7.2-7.3, `Patch U1`).
            // Strictly emitted from ST_EXON only (NEVER inside split-codon carry states!).
            let prev_kind_here = bp[p][ST_EXON].kind;
            let not_just_fs = !matches!(prev_kind_here, 6 | 7 | 8 | 12);
            if allow_frameshifts && not_just_fs && p >= win_lo + 3 {
                let is_stop_near = dist_to_stop(p) <= if gcode.id == 11 { 6 } else { 4 };
                let anti_operon = |q: usize| -> bool {
                    if !(is_stop_near && (hom.stop_cons[p] >= 0.35 || gcode.id == 11)) {
                        return false;
                    }
                    if gcode.id == 11 {
                        let max_sp = (q + 60).min(l.saturating_sub(3));
                        for sp in q..=max_sp {
                            if signals.start_codon_score_v2(seq, sp, gcode) >= 0.6 {
                                return true;
                            }
                        }
                        false
                    } else {
                        for off in [0usize, 3, 6, 9, 12, 15] {
                            let sp = q + off;
                            if sp + 3 <= l && signals.start_codon_score_v2(seq, sp, gcode) >= 0.8 {
                                return true;
                            }
                        }
                        false
                    }
                };

                // Ensure we are inside or adjacent to coding/homology evidence (not random UTR flanks)
                let ctx_ok = !has_any_hom
                    || mean_hom_up(p, 6) > 0.15
                    || mean_cpot_up(p, 6) > 0.0;

                if ctx_ok {
                    // Ins1 (+1 nt skipped at p -> next codon q = p + 1, lands in EXON[p + 4])
                    let q1 = p + 1;
                    if q1 + 3 <= win_hi
                        && !gcode.is_stop_bases(seq[q1], seq[q1 + 1], seq[q1 + 2])
                        && !anti_operon(q1)
                    {
                        let pen = soft_fs_penalty(p, 1, 10.5);
                        let cand = ex + pen + codon_score(q1);
                        if cand > dp[p + 4][ST_EXON] {
                            dp[p + 4][ST_EXON] = cand;
                            bp[p + 4][ST_EXON] = BackPtr {
                                prev_pos: p as u32,
                                kind: 6,
                                aux: 1,
                            };
                        }
                    }

                    // Ins2 (+2 nt skipped at p..p+2 -> next codon q = p + 2, lands in EXON[p + 5])
                    let q2 = p + 2;
                    if q2 + 3 <= win_hi
                        && !gcode.is_stop_bases(seq[q2], seq[q2 + 1], seq[q2 + 2])
                        && !anti_operon(q2)
                    {
                        let pen = soft_fs_penalty(p, 2, 12.0);
                        let cand = ex + pen + codon_score(q2);
                        if cand > dp[p + 5][ST_EXON] {
                            dp[p + 5][ST_EXON] = cand;
                            bp[p + 5][ST_EXON] = BackPtr {
                                prev_pos: p as u32,
                                kind: 7,
                                aux: 2,
                            };
                        }
                    }

                    // Del1 (-1 nt deleted -> non-fabricating PartialDel1 seq[p..p+2], lands in EXON[p + 2])
                    if q2 + 3 <= win_hi
                        && !gcode.is_stop_bases(seq[q2], seq[q2 + 1], seq[q2 + 2])
                        && !anti_operon(q2)
                    {
                        let pen = soft_fs_penalty(p, 2, 10.5);
                        let cand = ex + pen + base_exon_codon * 0.5;
                        if cand > dp[p + 2][ST_EXON] {
                            dp[p + 2][ST_EXON] = cand;
                            bp[p + 2][ST_EXON] = BackPtr {
                                prev_pos: p as u32,
                                kind: 8,
                                aux: 0,
                            };
                        }
                    }

                    // Del2 (-2 nt deleted -> non-fabricating PartialDel2 seq[p], lands in EXON[p + 1])
                    if q1 + 3 <= win_hi
                        && !gcode.is_stop_bases(seq[q1], seq[q1 + 1], seq[q1 + 2])
                        && !anti_operon(q1)
                    {
                        let pen = soft_fs_penalty(p, 1, 12.0);
                        let cand = ex + pen + base_exon_codon * 0.5;
                        if cand > dp[p + 1][ST_EXON] {
                            dp[p + 1][ST_EXON] = cand;
                            bp[p + 1][ST_EXON] = BackPtr {
                                prev_pos: p as u32,
                                kind: 12,
                                aux: 0,
                            };
                        }
                    }
                }
            }

            // 5d. Open U2 & U12 introns keyed STRICTLY by `don_start = p + phase` (`RT-07`),
            // enforcing >= 3 bp minimum exon length between consecutive introns.
            if allow_splicing && p >= win_lo {
                let exon_cont_pen = if has_any_hom && gcode.id != 6 && dist_to_stop(p) >= 9 {
                    let mut pos_cnt = 0usize;
                    let mut h_sum = 0.0f32;
                    for step in 1..9usize {
                        let q = p + step * 3;
                        if q + 3 > l {
                            break;
                        }
                        let hv = hom.score[q % 3][q / 3];
                        if hv > 0.5 {
                            pos_cnt += 1;
                        }
                        h_sum += hv;
                    }
                    if pos_cnt >= 5 && h_sum >= 9.0 {
                        4.5f32
                    } else {
                        0.0f32
                    }
                } else {
                    0.0f32
                };
                let mut push_donor = |don_start: usize, carry_ph: usize| {
                    if don_start >= win_hi {
                        return;
                    }
                    let bp_pen = stop_bypass_pen[don_start]
                        + if hom.intron_donor_cons[don_start] < 0.45 {
                            exon_cont_pen
                        } else {
                            0.0
                        };
                    if u2_donor_sc[don_start].is_finite() {
                        let is_gc = u2_donor_gc[don_start];
                        let open = if is_gc { u2_gcag_open } else { u2_gtag_open };
                        let sid = if is_gc { SC_U2_GCAG } else { SC_U2_GTAG };
                        let sc = ex + open + w_splice * u2_donor_sc[don_start] - bp_pen;
                        let slot = don_start % ring_len;
                        let cur = u2_ring[slot][carry_ph];
                        if cur.donor_pos as usize != don_start || sc > cur.score {
                            u2_ring[slot][carry_ph] = RingTrack {
                                score: sc,
                                donor_pos: don_start as u32,
                                splice_id: sid,
                            };
                        }
                    }
                    if allow_u12 && u12_don_sc[don_start].is_finite() {
                        let sid = u12_don_cls[don_start];
                        let open = if sid == SC_U12_ATAC {
                            u12_atac_open
                        } else {
                            u12_gtag_open
                        };
                        let sc = ex + open + w_splice * u12_don_sc[don_start] - bp_pen;
                        let target = if sid == SC_U12_ATAC {
                            &mut u12_atac_pending[carry_ph]
                        } else {
                            &mut u12_gtag_pending[carry_ph]
                        };
                        if let Some(last) = target.last_mut() {
                            if last.donor_pos as usize == don_start {
                                if sc > last.score {
                                    last.score = sc;
                                }
                                return;
                            }
                        }
                        target.push(RingTrack {
                            score: sc,
                            donor_pos: don_start as u32,
                            splice_id: sid,
                        });
                    }
                };

                // Phase 0: don_start = p (requires >= 3 bp already emitted in current exon)
                if !matches!(prev_kind_here, 9 | 10 | 11) {
                    push_donor(p, 0);
                }
                // Phase 1: carry seq[p], don_start = p + 1 (valid after Phase-1 split [2+1=3 bp] or full codon)
                if p + 1 < l && !matches!(prev_kind_here, 9 | 11) {
                    if let Some(i0) = base_to_idx(seq[p]) {
                        push_donor(p + 1, 1 + i0 as usize);
                    }
                }
                // Phase 2: carry (seq[p], seq[p + 1]), don_start = p + 2 (valid after Phase-1/2 split [>=3 bp] or full codon)
                if p + 2 < l && prev_kind_here != 9 {
                    if let (Some(i0), Some(i1)) = (base_to_idx(seq[p]), base_to_idx(seq[p + 1])) {
                        push_donor(p + 2, 5 + (i0 * 4 + i1) as usize);
                    }
                }
            }
        }
    }

    // Choose best final state at p = l
    let mut best_score = dp[l][ST_FLANK3];
    let mut cur_state = ST_FLANK3;
    let mut cur_pos = l;
    let mut extra_partial_3p = false;
    if dp[l][ST_EXON] + edge_partial_pen > best_score {
        best_score = dp[l][ST_EXON] + edge_partial_pen;
        cur_state = ST_EXON;
        extra_partial_3p = true;
    }

    if !best_score.is_finite() || best_score < -1e6 {
        return longest_orf_fallback(os, gcode);
    }

    // Traceback
    struct TraceItem {
        kind: u8,
        prev_pos: usize,
        cur_pos: usize,
        aux: u8,
    }
    let mut trace = Vec::new();
    while cur_pos > 0 || cur_state != ST_FLANK5 {
        let ptr = bp[cur_pos][cur_state];
        let prev = ptr.prev_pos as usize;
        match ptr.kind {
            0 => {
                cur_pos = prev;
                cur_state = ST_FLANK5;
            }
            1 => {
                cur_pos = prev;
                cur_state = ST_FLANK3;
            }
            2 => {
                trace.push(TraceItem {
                    kind: 2,
                    prev_pos: prev,
                    cur_pos,
                    aux: ptr.aux,
                });
                cur_pos = prev;
                cur_state = ST_FLANK5;
            }
            4 | 5 => {
                trace.push(TraceItem {
                    kind: ptr.kind,
                    prev_pos: prev,
                    cur_pos,
                    aux: ptr.aux,
                });
                cur_pos = prev;
                cur_state = ST_EXON;
            }
            3 | 6 | 7 | 8 | 12 => {
                trace.push(TraceItem {
                    kind: ptr.kind,
                    prev_pos: prev,
                    cur_pos,
                    aux: ptr.aux,
                });
                cur_pos = prev;
                cur_state = ST_EXON;
            }
            9 => {
                trace.push(TraceItem {
                    kind: 9,
                    prev_pos: prev,
                    cur_pos,
                    aux: ptr.aux,
                });
                cur_pos = prev;
                cur_state = ST_EXON;
            }
            10 => {
                trace.push(TraceItem {
                    kind: 10,
                    prev_pos: prev,
                    cur_pos,
                    aux: ptr.aux,
                });
                cur_pos = prev - 1;
                cur_state = ST_EXON;
            }
            11 => {
                trace.push(TraceItem {
                    kind: 11,
                    prev_pos: prev,
                    cur_pos,
                    aux: ptr.aux,
                });
                cur_pos = prev - 2;
                cur_state = ST_EXON;
            }
            _ => break,
        }
        if trace.len() > l + 16 {
            break;
        }
    }
    trace.reverse();

    // Assemble non-fabricating CodonSpans, Exons, Introns, Frameshifts, and 3-tier Boundaries
    let mut codons: Vec<CodonSpan> = Vec::new();
    let mut exons: Vec<ExonInterval> = Vec::new();
    let mut introns: Vec<IntronSpan> = Vec::new();
    let mut frameshifts: Vec<FrameshiftEvent> = Vec::new();
    let mut terminal_stop: Option<(usize, usize)> = None;
    let mut boundary_5p = BoundaryKind::Complete;
    let mut boundary_3p = if extra_partial_3p {
        BoundaryKind::ContigEdge
    } else {
        BoundaryKind::Complete
    };

    let mut cur_exon_start: Option<usize> = None;
    let mut cur_exon_phase: u8 = 0;
    let mut cur_exon_hsum = 0.0f32;
    let mut cur_exon_hcnt = 0u32;

    let push_exon = |exons: &mut Vec<ExonInterval>,
                     start: usize,
                     end: usize,
                     phase: u8,
                     hsum: f32,
                     hcnt: u32| {
        if end > start {
            exons.push(ExonInterval {
                start,
                end,
                phase,
                mean_homology: if hcnt > 0 { hsum / hcnt as f32 } else { 0.0 },
            });
        }
    };

    let score_intron_pair = |d: usize, a: usize, sclass: SpliceClass| -> f32 {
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

    for item in trace {
        match item.kind {
            2 => {
                boundary_5p = match item.aux {
                    0 => BoundaryKind::Complete,
                    1 => BoundaryKind::ContigEdge,
                    2 => BoundaryKind::InternalHardBrk,
                    _ => BoundaryKind::InternalSoft,
                };
                let p = item.prev_pos;
                cur_exon_start = Some(p);
                cur_exon_phase = 0;
                cur_exon_hsum = 0.0;
                cur_exon_hcnt = 0;
                let (b0, b1, b2) = (seq[p], seq[p + 1], seq[p + 2]);
                let h = hom.score[p % 3].get(p / 3).copied().unwrap_or(0.0);
                cur_exon_hsum += h;
                cur_exon_hcnt += 1;
                codons.push(CodonSpan::complete(
                    [b0, b1, b2],
                    [p, p + 1, p + 2],
                    gcode,
                    exons.len() as u16,
                    false,
                    0,
                    item.aux == 0,
                ));
            }
            3 => {
                let p = item.prev_pos;
                let (b0, b1, b2) = (seq[p], seq[p + 1], seq[p + 2]);
                let h = hom.score[p % 3].get(p / 3).copied().unwrap_or(0.0);
                cur_exon_hsum += h;
                cur_exon_hcnt += 1;
                codons.push(CodonSpan::complete(
                    [b0, b1, b2],
                    [p, p + 1, p + 2],
                    gcode,
                    exons.len() as u16,
                    false,
                    0,
                    false,
                ));
            }
            6 => {
                // FS_INS1: +1 extra base skipped at prev_pos; codon starts at prev_pos + 1
                let fs_pos = item.prev_pos;
                frameshifts.push(FrameshiftEvent::insertion(fs_pos, 1, codons.len()));
                let p = fs_pos + 1;
                let (b0, b1, b2) = (seq[p], seq[p + 1], seq[p + 2]);
                codons.push(CodonSpan::complete(
                    [b0, b1, b2],
                    [p, p + 1, p + 2],
                    gcode,
                    exons.len() as u16,
                    false,
                    1,
                    false,
                ));
            }
            7 => {
                // FS_INS2: +2 extra bases skipped at prev_pos..prev_pos+2
                let fs_pos = item.prev_pos;
                frameshifts.push(FrameshiftEvent::insertion(fs_pos, 2, codons.len()));
                let p = fs_pos + 2;
                let (b0, b1, b2) = (seq[p], seq[p + 1], seq[p + 2]);
                codons.push(CodonSpan::complete(
                    [b0, b1, b2],
                    [p, p + 1, p + 2],
                    gcode,
                    exons.len() as u16,
                    false,
                    2,
                    false,
                ));
            }
            8 => {
                // FS_DEL1: 2 real contiguous bases seq[p..p+2] + 1 explicit missing slot (non-fabricating)
                let p = item.prev_pos;
                let span = CodonSpan::partial_del1(
                    [seq[p], seq[p + 1]],
                    [p, p + 1],
                    None,
                    gcode,
                    exons.len() as u16,
                );
                frameshifts.push(FrameshiftEvent::deletion(
                    p,
                    FrameshiftKind::Del1,
                    codons.len(),
                    span.pad_mask(),
                    span.ambiguous_slot,
                ));
                codons.push(span);
            }
            12 => {
                // FS_DEL2: 1 real base seq[p] + 2 explicit missing slots (non-fabricating)
                let p = item.prev_pos;
                let span = CodonSpan::partial_del2(seq[p], p, None, exons.len() as u16);
                frameshifts.push(FrameshiftEvent::deletion(
                    p,
                    FrameshiftKind::Del2,
                    codons.len(),
                    span.pad_mask(),
                    span.ambiguous_slot,
                ));
                codons.push(span);
            }
            9 => {
                // Phase-0 intron: donor = prev_pos, acceptor = cur_pos
                let d = item.prev_pos;
                let a = item.cur_pos;
                let sclass = splice_class_from_id(item.aux);
                if let Some(es) = cur_exon_start {
                    push_exon(&mut exons, es, d, cur_exon_phase, cur_exon_hsum, cur_exon_hcnt);
                }
                let don = String::from_utf8_lossy(&seq[d..(d + 2).min(l)]).to_string();
                let acc = String::from_utf8_lossy(&seq[a.saturating_sub(2)..a]).to_string();
                introns.push(IntronSpan {
                    start: d,
                    end: a,
                    phase: 0,
                    splice_class: sclass,
                    donor: don,
                    acceptor: acc,
                    score: score_intron_pair(d, a, sclass),
                });
                cur_exon_start = Some(a);
                cur_exon_phase = 0;
                cur_exon_hsum = 0.0;
                cur_exon_hcnt = 0;
            }
            10 => {
                // Phase-1 intron: donor = prev_pos (b0 at prev_pos-1), acceptor = cur_pos-2
                let d = item.prev_pos;
                let a = item.cur_pos - 2;
                let sclass = splice_class_from_id(item.aux >> 2);
                if let Some(es) = cur_exon_start {
                    push_exon(&mut exons, es, d, cur_exon_phase, cur_exon_hsum, cur_exon_hcnt);
                }
                let don = String::from_utf8_lossy(&seq[d..(d + 2).min(l)]).to_string();
                let acc = String::from_utf8_lossy(&seq[a.saturating_sub(2)..a]).to_string();
                introns.push(IntronSpan {
                    start: d,
                    end: a,
                    phase: 1,
                    splice_class: sclass,
                    donor: don,
                    acceptor: acc,
                    score: score_intron_pair(d, a, sclass),
                });
                let (b0, b1, b2) = (seq[d - 1], seq[a], seq[a + 1]);
                codons.push(CodonSpan::complete(
                    [b0, b1, b2],
                    [d - 1, a, a + 1],
                    gcode,
                    exons.len() as u16,
                    true,
                    0,
                    false,
                ));
                cur_exon_start = Some(a);
                cur_exon_phase = 2; // GFF3 phase = (3 - 1) % 3 = 2
                cur_exon_hsum = 0.0;
                cur_exon_hcnt = 0;
            }
            11 => {
                // Phase-2 intron: donor = prev_pos (b0,b1 at prev_pos-2..prev_pos), acceptor = cur_pos-1
                let d = item.prev_pos;
                let a = item.cur_pos - 1;
                let sclass = splice_class_from_id(item.aux >> 4);
                if let Some(es) = cur_exon_start {
                    push_exon(&mut exons, es, d, cur_exon_phase, cur_exon_hsum, cur_exon_hcnt);
                }
                let don = String::from_utf8_lossy(&seq[d..(d + 2).min(l)]).to_string();
                let acc = String::from_utf8_lossy(&seq[a.saturating_sub(2)..a]).to_string();
                introns.push(IntronSpan {
                    start: d,
                    end: a,
                    phase: 2,
                    splice_class: sclass,
                    donor: don,
                    acceptor: acc,
                    score: score_intron_pair(d, a, sclass),
                });
                let (b0, b1, b2) = (seq[d - 2], seq[d - 1], seq[a]);
                codons.push(CodonSpan::complete(
                    [b0, b1, b2],
                    [d - 2, d - 1, a],
                    gcode,
                    exons.len() as u16,
                    true,
                    0,
                    false,
                ));
                cur_exon_start = Some(a);
                cur_exon_phase = 1; // GFF3 phase = (3 - 2) % 3 = 1
                cur_exon_hsum = 0.0;
                cur_exon_hcnt = 0;
            }
            4 => {
                boundary_3p = BoundaryKind::Complete;
                if let Some(es) = cur_exon_start.take() {
                    push_exon(
                        &mut exons,
                        es,
                        item.prev_pos,
                        cur_exon_phase,
                        cur_exon_hsum,
                        cur_exon_hcnt,
                    );
                }
                terminal_stop = Some((item.prev_pos, item.cur_pos));
            }
            5 => {
                boundary_3p = match item.aux {
                    2 => BoundaryKind::InternalHardBrk,
                    3 => BoundaryKind::InternalSoft,
                    _ => BoundaryKind::ContigEdge,
                };
                if let Some(es) = cur_exon_start.take() {
                    push_exon(
                        &mut exons,
                        es,
                        item.prev_pos,
                        cur_exon_phase,
                        cur_exon_hsum,
                        cur_exon_hcnt,
                    );
                }
            }
            _ => {}
        }
    }

    if let Some(es) = cur_exon_start.take() {
        let end_p = codons
            .last()
            .map(|c| {
                // Find highest real oriented position + 1 (exact even if last codon is PartialDel1/Del2!)
                let mut mx = 0usize;
                for s in 0..3u8 {
                    if (c.real_mask & (1 << s)) != 0 {
                        mx = mx.max(c.oriented_positions[s as usize] + 1);
                    }
                }
                mx
            })
            .unwrap_or(l);
        push_exon(&mut exons, es, end_p, cur_exon_phase, cur_exon_hsum, cur_exon_hcnt);
    }

    if codons.len() < 4 {
        return longest_orf_fallback(os, gcode);
    }

    let partial_5p = boundary_5p != BoundaryKind::Complete;
    let partial_3p = boundary_3p != BoundaryKind::Complete;

    DiscoveredGene {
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
        boundary_3p,
        total_score: best_score,
        pass_used: 1,
    }
}

pub fn longest_orf_fallback(os: &OrientedSeq, gcode: &GeneticCode) -> DiscoveredGene {
    let seq = &os.seq;
    let l = seq.len();
    let mut best_start = 0usize;
    let mut best_end = 0usize;
    let mut best_has_stop = false;

    for r in 0..3 {
        let mut cur_start: Option<usize> = None;
        let mut p = r;
        while p + 3 <= l {
            let is_stop = gcode.is_stop_bases(seq[p], seq[p + 1], seq[p + 2]);
            let is_start = gcode.is_start_bases(seq[p], seq[p + 1], seq[p + 2]);
            if cur_start.is_none() && is_start {
                cur_start = Some(p);
            } else if is_stop {
                if let Some(s) = cur_start.take() {
                    if p - s > best_end - best_start {
                        best_start = s;
                        best_end = p;
                        best_has_stop = true;
                    }
                }
            }
            p += 3;
        }
        if let Some(s) = cur_start {
            if p - s > best_end - best_start {
                best_start = s;
                best_end = p;
                best_has_stop = false;
            }
        }
    }

    if best_end <= best_start {
        best_start = 0;
        best_end = (l / 3) * 3;
        best_has_stop = false;
    }

    let n_cod = (best_end - best_start) / 3;
    let mut codons = Vec::with_capacity(n_cod);
    for c in 0..n_cod {
        let p = best_start + c * 3;
        let (b0, b1, b2) = (seq[p], seq[p + 1], seq[p + 2]);
        let aa = gcode.translate_codon(b0, b1, b2);
        if aa == AA_STOP {
            break;
        }
        let is_start = c == 0 && gcode.is_start_bases(b0, b1, b2);
        codons.push(CodonSpan::complete(
            [b0, b1, b2],
            [p, p + 1, p + 2],
            gcode,
            0,
            false,
            0,
            is_start,
        ));
    }
    let coding_end = best_start + codons.len() * 3;
    let has_start = codons.first().map(|c| c.is_start_codon).unwrap_or(false);
    let terminal_stop = if best_has_stop && coding_end + 3 <= l {
        Some((coding_end, coding_end + 3))
    } else {
        None
    };
    DiscoveredGene {
        seq_id: os.id.clone(),
        orig_len: os.orig_len,
        strand: os.strand,
        oriented_seq_len: l,
        codons,
        exons: vec![ExonInterval {
            start: best_start,
            end: coding_end,
            phase: 0,
            mean_homology: 0.0,
        }],
        introns: Vec::new(),
        frameshifts: Vec::new(),
        terminal_stop,
        terminal_stop_bases: crate::genetic_code::extract_stop_bases(seq, terminal_stop),
        partial_5p: !has_start,
        partial_3p: !best_has_stop,
        boundary_5p: if has_start {
            BoundaryKind::Complete
        } else {
            BoundaryKind::ContigEdge
        },
        boundary_3p: if best_has_stop {
            BoundaryKind::Complete
        } else {
            BoundaryKind::ContigEdge
        },
        total_score: 0.0,
        pass_used: 1,
    }
}
