use crate::discovery::sketch::{HomologyField, OrientedSeq};
use crate::genetic_code::{
    base_to_idx, codon64_index, idx_to_base, CodonSpan, DiscoveredGene, ExonInterval,
    FrameshiftEvent, GeneticCode, IntronSpan, AA_STOP,
};
use crate::models::signals::{CodingPotential, SpliceSignals};

// State constants inside the linear-time Semi-Markov Viterbi decoder
const ST_FLANK5: usize = 0;
const ST_FLANK3: usize = 1;
const ST_EXON: usize = 2; // Complete codon boundary in exon (0 bases consumed of next codon)
const N_STATES: usize = 3;

// 21 split-codon intron states:
//  0        => Phase 0 (intron falls cleanly between codons)
//  1..5     => Phase 1 (1 base carried from exon before intron: idx = 1 + b0)
//  5..21    => Phase 2 (2 bases carried from exon before intron: idx = 5 + b0*4 + b1)
const N_INTRON_PH: usize = 21;
const N_CHANNELS: usize = 2; // 0 = short intron, 1 = long intron

#[derive(Clone, Copy)]
struct BackPtr {
    prev_pos: u32,
    kind: u8,
    // kind encoding:
    //  0: Flank5 self (p-1)
    //  1: Flank3 self (p-1)
    //  2: Flank5 -> Exon (start codon / partial start)
    //  3: Exon -> Exon normal codon (p-3)
    //  4: Exon -> Flank3 (stop codon at p-3..p)
    //  5: Exon -> Flank3 (partial 3' end)
    //  6: Exon -> Exon FS_INS1 (skip 1 extra base at p-4, codon p-3..p)
    //  7: Exon -> Exon FS_INS2 (skip 2 extra bases at p-5, codon p-3..p)
    //  8: Exon -> Exon FS_DEL1 (2-base codon seq[p-2..p] padded with N, shift = -1)
    //  9: Intron P0 close -> Exon (from donor d to acceptor p, then codon p..p+3 emitted via next? No, lands directly at EXON[p]!)
    // 10: Intron P1 close -> Exon (acceptor at p-2, consumes seq[p-2..p], assembled codon [b0, seq[p-2], seq[p-1]])
    // 11: Intron P2 close -> Exon (acceptor at p-1, consumes seq[p-1], assembled codon [b0, b1, seq[p-1]])
    aux: u8, // carry index or channel
}

#[derive(Clone, Copy)]
struct IntronTrack {
    score: f32,
    donor_pos: u32,
    donor_score: f32,
}

impl Default for IntronTrack {
    fn default() -> Self {
        Self {
            score: f32::NEG_INFINITY,
            donor_pos: 0,
            donor_score: 0.0,
        }
    }
}

/// Checks whether the input cohort consists of clean, full-span single-ORF coding sequences
/// (allowing optional trailing stop codons). When `hom` is provided, also guards against a
/// disguised internal intron (>60 bp non-homologous block flanked by strong canonical splice sites).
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
    for (idx, os) in seqs.iter().enumerate() {
        let len = os.seq.len();
        if len < 30 || len % 3 != 0 {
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

        // Guard against disguised in-frame intron inside a multiple-of-3 genomic fragment.
        if let Some(fields) = hom {
            let hf = &fields[idx];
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
                        // Scan small window around boundaries for strong canonical donor/acceptor (> +5.5 nats ~ 8 bits)
                        let mut strong_d = false;
                        for dd in d_pos.saturating_sub(6)..=(d_pos + 6).min(len.saturating_sub(2)) {
                            if signals.score_donor(&os.seq, dd) > 5.5 {
                                strong_d = true;
                                break;
                            }
                        }
                        let mut strong_a = false;
                        for aa in a_pos.saturating_sub(6)..=(a_pos + 6).min(len) {
                            if signals.score_acceptor(&os.seq, aa) > 5.5 {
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
    // If all sequences are stop-free single-frame ORFs and at least 50% start with a valid start codon
    // (or all are stop-free trimmed CDS fragments), treat as clean CDS cohort.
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
        codons.push(CodonSpan {
            bases: [b0, b1, b2],
            aa: gcode.translate_codon(b0, b1, b2),
            sense_idx: gcode.translate_sense_idx(b0, b1, b2),
            oriented_positions: [p, p + 1, p + 2],
            exon_index: 0,
            split_by_intron: false,
            frameshift_before: 0,
        });
    }

    let partial_5p = len >= 3 && !gcode.is_start_bases(seq[0], seq[1], seq[2]);
    let partial_3p = !has_term_stop;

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
        terminal_stop: if has_term_stop {
            Some((coding_end, len))
        } else {
            None
        },
        partial_5p,
        partial_3p,
        total_score: coding_cods as f32 * 2.0,
        pass_used: 0,
    }
}

/// Linear-time Generalized Semi-Markov Coding-Splicing & Frameshift Viterbi decoder
/// with 21 exact split-codon intron carry states (1 phase-0 + 4 phase-1 + 16 phase-2),
/// split-stop-codon prohibition, Kozak/Shine-Dalgarno initiation, and frameshift rescue.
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
    let seq = &os.seq;
    let l = seq.len();
    if l < 12 {
        return extract_clean_cds(os, gcode);
    }

    let has_any_hom = (0..3).any(|r| hom.score[r].iter().any(|&v| v > 0.5));
    let min_intron = min_intron_len.max(20);

    // Scoring parameters (calibrated in natural-log units)
    let w_hom = 1.05f32;
    let w_wobble = 1.15f32;
    let w_hex = 0.45f32;
    // Strict negative baseline when homology exists prevents upstream decoy ATGs in UTRs
    // or spurious frame shifts into non-homologous flanks from beating FLANK_5/FLANK_3.
    let base_exon_codon = if has_any_hom { -1.20f32 } else { 0.35f32 };
    let w_splice = 0.62f32;
    let w_init = 0.72f32;
    let init_bias = -1.2f32;
    let stop_bonus = 3.2f32;
    let partial_5p_pen = -7.5f32;
    let partial_3p_pen = -5.0f32;

    let fs_open_ins1 = -16.0f32;
    let fs_open_ins2 = -16.8f32;
    let fs_open_del1 = -16.4f32;

    let intron_open = [-9.5f32, -12.2f32]; // short, long
    let intron_ext = [-0.0085f32, -0.00035f32]; // per bp

    let mut dp = vec![[f32::NEG_INFINITY; N_STATES]; l + 1];
    let mut bp = vec![
        [BackPtr {
            prev_pos: 0,
            kind: 0,
            aux: 0
        }; N_STATES];
        l + 1
    ];
    dp[0][ST_FLANK5] = 0.0;

    // Intron active tracks + pending circular delay buffer to enforce exact min_intron_len.
    let buf_len = min_intron + 4;
    let mut active = [[IntronTrack::default(); N_INTRON_PH]; N_CHANNELS];
    let mut pending = vec![[[IntronTrack::default(); N_INTRON_PH]; N_CHANNELS]; buf_len];

    // Precompute donor & acceptor scores with strict biological motif floors.
    let mut donor_sc = vec![f32::NEG_INFINITY; l + 1];
    let mut acceptor_sc = vec![f32::NEG_INFINITY; l + 1];
    if allow_splicing {
        for p in 0..l {
            if SpliceSignals::is_valid_donor(seq, p) {
                let sc = signals.score_donor(seq, p);
                let is_gc = seq.get(p + 1).map(|b| b.to_ascii_uppercase()) == Some(b'C');
                if (!is_gc && sc >= -1.2) || (is_gc && sc >= 2.5) {
                    donor_sc[p] = sc;
                }
            }
            if p >= 2 && SpliceSignals::is_valid_acceptor(seq, p) {
                let sc = signals.score_acceptor(seq, p);
                if sc >= 0.5 {
                    acceptor_sc[p] = sc;
                }
            }
        }
    }

    // Helper: codon emission at position p (complete codon seq[p..p+3]).
    let codon_score = |p: usize| -> f32 {
        let r = p % 3;
        let c = p / 3;
        let h = hom.score[r].get(c).copied().unwrap_or(0.0);
        let w = hom.wobble[r].get(c).copied().unwrap_or(0.0);
        let hx = coding_pot.score_codon(seq, p);
        base_exon_codon + w_hom * h + w_wobble * w + w_hex * hx
    };

    for p in 0..=l {
        // 1. Advance active intron extensions by 1 bp and promote delayed donors opened at p - min_intron.
        if allow_splicing && p > 0 {
            let slot = p % buf_len;
            for ch in 0..N_CHANNELS {
                let ext = intron_ext[ch];
                for ph in 0..N_INTRON_PH {
                    if active[ch][ph].score.is_finite() {
                        active[ch][ph].score += ext;
                    }
                    let pend = pending[slot][ch][ph];
                    if pend.score.is_finite() && (pend.donor_pos as usize) + min_intron <= p {
                        let d_len = p - pend.donor_pos as usize;
                        let promoted = pend.score + ext * (d_len as f32);
                        if promoted > active[ch][ph].score {
                            active[ch][ph] = IntronTrack {
                                score: promoted,
                                donor_pos: pend.donor_pos,
                                donor_score: pend.donor_score,
                            };
                        }
                        pending[slot][ch][ph] = IntronTrack::default();
                    }
                }
            }
        }

        // 2. FLANK_5 self transition
        if p > 0 && dp[p - 1][ST_FLANK5] > dp[p][ST_FLANK5] {
            dp[p][ST_FLANK5] = dp[p - 1][ST_FLANK5];
            bp[p][ST_FLANK5] = BackPtr {
                prev_pos: (p - 1) as u32,
                kind: 0,
                aux: 0,
            };
        }

        // 3. FLANK_3 self transition
        if p > 0 && dp[p - 1][ST_FLANK3] > dp[p][ST_FLANK3] {
            dp[p][ST_FLANK3] = dp[p - 1][ST_FLANK3];
            bp[p][ST_FLANK3] = BackPtr {
                prev_pos: (p - 1) as u32,
                kind: 1,
                aux: 0,
            };
        }

        // 4. Close active introns at valid 3' acceptor AG sites landing into EXON[p] (or p+1, p+2).
        if allow_splicing && p >= 2 && acceptor_sc[p].is_finite() {
            let asc = w_splice * acceptor_sc[p];

            // Phase 0: intron closes at p -> lands in EXON[p]
            let p0_h = hom.score[p % 3].get(p / 3).copied().unwrap_or(0.0);
            if !has_any_hom || p0_h >= 1.0 {
                for ch in 0..N_CHANNELS {
                    let tr = active[ch][0];
                    if tr.score.is_finite() {
                        let cand = tr.score + asc;
                        if cand > dp[p][ST_EXON] {
                            dp[p][ST_EXON] = cand;
                            bp[p][ST_EXON] = BackPtr {
                                prev_pos: tr.donor_pos,
                                kind: 9,
                                aux: 0,
                            };
                        }
                    }
                }
            }

            // Phase 1: b0 carried, consumes seq[p] and seq[p+1] -> lands in EXON[p+2]
            if p + 2 <= l {
                let r_next = (p + 2) % 3;
                let c_next = (p + 2) / 3;
                let h_adj = hom.score[r_next].get(c_next).copied().unwrap_or(0.0);
                if !has_any_hom || h_adj >= 1.0 {
                    let b1 = seq[p];
                    let b2 = seq[p + 1];
                    for ch in 0..N_CHANNELS {
                        for i0 in 0..4u8 {
                            let ph = 1 + i0 as usize;
                            let tr = active[ch][ph];
                            if !tr.score.is_finite() {
                                continue;
                            }
                            let b0 = idx_to_base(i0);
                            // Split-stop-codon prohibition!
                            if gcode.is_stop_bases(b0, b1, b2) {
                                continue;
                            }
                            let split_bonus = match codon64_index(b0, b1, b2) {
                                Some(c64) => w_hex * coding_pot.codon_llr[c64 as usize],
                                None => 0.0,
                            };
                            let cand =
                                tr.score + asc + base_exon_codon + split_bonus + 0.55 * w_hom * h_adj;
                            if cand > dp[p + 2][ST_EXON] {
                                dp[p + 2][ST_EXON] = cand;
                                bp[p + 2][ST_EXON] = BackPtr {
                                    prev_pos: tr.donor_pos,
                                    kind: 10,
                                    aux: i0,
                                };
                            }
                        }
                    }
                }
            }

            // Phase 2: (b0, b1) carried, consumes seq[p] -> lands in EXON[p+1]
            if p + 1 <= l {
                let r_next = (p + 1) % 3;
                let c_next = (p + 1) / 3;
                let h_adj = hom.score[r_next].get(c_next).copied().unwrap_or(0.0);
                if !has_any_hom || h_adj >= 1.0 {
                    let b2 = seq[p];
                    for ch in 0..N_CHANNELS {
                        for i01 in 0..16u8 {
                            let ph = 5 + i01 as usize;
                            let tr = active[ch][ph];
                            if !tr.score.is_finite() {
                                continue;
                            }
                            let b0 = idx_to_base(i01 >> 2);
                            let b1 = idx_to_base(i01 & 3);
                            // Split-stop-codon prohibition!
                            if gcode.is_stop_bases(b0, b1, b2) {
                                continue;
                            }
                            let split_bonus = match codon64_index(b0, b1, b2) {
                                Some(c64) => w_hex * coding_pot.codon_llr[c64 as usize],
                                None => 0.0,
                            };
                            let cand =
                                tr.score + asc + base_exon_codon + split_bonus + 0.55 * w_hom * h_adj;
                            if cand > dp[p + 1][ST_EXON] {
                                dp[p + 1][ST_EXON] = cand;
                                bp[p + 1][ST_EXON] = BackPtr {
                                    prev_pos: tr.donor_pos,
                                    kind: 11,
                                    aux: i01,
                                };
                            }
                        }
                    }
                }
            }
        }

        // 5. Outgoing transitions from FLANK_5[p] -> EXON[p+3] (start codon or partial 5' start)
        let f5 = dp[p][ST_FLANK5];
        if f5.is_finite() && p + 3 <= l {
            let b0 = seq[p];
            let b1 = seq[p + 1];
            let b2 = seq[p + 2];
            if !gcode.is_stop_bases(b0, b1, b2) {
                let is_start = gcode.is_start_bases(b0, b1, b2);
                let is_atg = GeneticCode::is_canonical_atg(b0, b1, b2);
                let r = p % 3;
                let c = p / 3;
                let h = hom.score[r].get(c).copied().unwrap_or(0.0);
                if is_start {
                    let init_sc = init_bias + w_init * signals.score_initiation(seq, p, is_atg);
                    // Small preference for initiating near strong homology support
                    let hom_bonus = 0.35 * h;
                    let cand = f5 + init_sc + hom_bonus + codon_score(p);
                    if cand > dp[p + 3][ST_EXON] {
                        dp[p + 3][ST_EXON] = cand;
                        bp[p + 3][ST_EXON] = BackPtr {
                            prev_pos: p as u32,
                            kind: 2,
                            aux: 0,
                        };
                    }
                } else if p <= 2 {
                    // Partial-5' contig start (allows truncated sequences lacking ATG at 5' edge)
                    let cand = f5 + partial_5p_pen + codon_score(p);
                    if cand > dp[p + 3][ST_EXON] {
                        dp[p + 3][ST_EXON] = cand;
                        bp[p + 3][ST_EXON] = BackPtr {
                            prev_pos: p as u32,
                            kind: 2,
                            aux: 1, // partial 5'
                        };
                    }
                }
            }
        }

        // 6. Outgoing transitions from EXON[p]
        let ex = dp[p][ST_EXON];
        if ex.is_finite() {
            // 6a. Normal codon or terminal stop (p -> p+3)
            if p + 3 <= l {
                let b0 = seq[p];
                let b1 = seq[p + 1];
                let b2 = seq[p + 2];
                if gcode.is_stop_bases(b0, b1, b2) {
                    let cand = ex + stop_bonus;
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

            // 6b. Partial 3' exit strictly at contig 3' edge
            if p + 3 > l {
                let cand = ex + partial_3p_pen;
                if cand > dp[p][ST_FLANK3] {
                    dp[p][ST_FLANK3] = cand;
                    bp[p][ST_FLANK3] = BackPtr {
                        prev_pos: p as u32,
                        kind: 5,
                        aux: 1,
                    };
                }
            }

            // 6c. Frameshift rescue transitions (gated on upstream in-frame homology,
            // immediate 2-codon target-frame homology, and no stop-to-start operon fusion)
            if allow_frameshifts && has_any_hom && p >= 6 {
                let is_stop_here = p + 3 <= l && gcode.is_stop_bases(seq[p], seq[p + 1], seq[p + 2]);
                let min_h = if is_stop_here { 1.4f32 } else { 1.2f32 };
                let hp1 = hom.score[(p - 3) % 3].get((p - 3) / 3).copied().unwrap_or(0.0);
                let hp2 = hom.score[(p - 6) % 3].get((p - 6) / 3).copied().unwrap_or(0.0);
                let upstream_ok = hp1.max(hp2) >= min_h;
                if upstream_ok {
                    // +1 nt extra base skipped at p -> next codon q = p + 1
                    let q1 = p + 1;
                    if q1 + 6 <= l
                        && !gcode.is_stop_bases(seq[q1], seq[q1 + 1], seq[q1 + 2])
                        && !gcode.is_stop_bases(seq[q1 + 3], seq[q1 + 4], seq[q1 + 5])
                        && !(is_stop_here && gcode.is_start_bases(seq[q1], seq[q1 + 1], seq[q1 + 2]))
                    {
                        let h0 = hom.score[q1 % 3].get(q1 / 3).copied().unwrap_or(0.0);
                        let h1 = hom.score[(q1 + 3) % 3]
                            .get((q1 + 3) / 3)
                            .copied()
                            .unwrap_or(0.0);
                        if h0 >= min_h && h1 >= min_h {
                            let cand = ex + fs_open_ins1 + codon_score(q1);
                            if cand > dp[p + 4][ST_EXON] {
                                dp[p + 4][ST_EXON] = cand;
                                bp[p + 4][ST_EXON] = BackPtr {
                                    prev_pos: p as u32,
                                    kind: 6,
                                    aux: 1,
                                };
                            }
                        }
                    }
                    // +2 nt extra bases skipped at p..p+2 -> next codon q = p + 2
                    let q2 = p + 2;
                    if q2 + 6 <= l
                        && !gcode.is_stop_bases(seq[q2], seq[q2 + 1], seq[q2 + 2])
                        && !gcode.is_stop_bases(seq[q2 + 3], seq[q2 + 4], seq[q2 + 5])
                        && !(is_stop_here && gcode.is_start_bases(seq[q2], seq[q2 + 1], seq[q2 + 2]))
                    {
                        let h0 = hom.score[q2 % 3].get(q2 / 3).copied().unwrap_or(0.0);
                        let h1 = hom.score[(q2 + 3) % 3]
                            .get((q2 + 3) / 3)
                            .copied()
                            .unwrap_or(0.0);
                        if h0 >= min_h && h1 >= min_h {
                            let cand = ex + fs_open_ins2 + codon_score(q2);
                            if cand > dp[p + 5][ST_EXON] {
                                dp[p + 5][ST_EXON] = cand;
                                bp[p + 5][ST_EXON] = BackPtr {
                                    prev_pos: p as u32,
                                    kind: 7,
                                    aux: 2,
                                };
                            }
                        }
                    }
                    // -1 nt deletion compensated by emitting 2-base codon seq[p..p+2] + 'N' -> next codon q = p + 2
                    if q2 + 6 <= l
                        && !gcode.is_stop_bases(seq[q2], seq[q2 + 1], seq[q2 + 2])
                        && !gcode.is_stop_bases(seq[q2 + 3], seq[q2 + 4], seq[q2 + 5])
                        && !(is_stop_here && gcode.is_start_bases(seq[q2], seq[q2 + 1], seq[q2 + 2]))
                    {
                        let h0 = hom.score[q2 % 3].get(q2 / 3).copied().unwrap_or(0.0);
                        let h1 = hom.score[(q2 + 3) % 3]
                            .get((q2 + 3) / 3)
                            .copied()
                            .unwrap_or(0.0);
                        if h0 >= min_h && h1 >= min_h {
                            let cand = ex + fs_open_del1 + base_exon_codon;
                            if cand > dp[p + 2][ST_EXON] {
                                dp[p + 2][ST_EXON] = cand;
                                bp[p + 2][ST_EXON] = BackPtr {
                                    prev_pos: p as u32,
                                    kind: 8,
                                    aux: 0,
                                };
                            }
                        }
                    }
                }
            }

            // 6d. Open introns (Phase 0 at p, Phase 1 at p+1, Phase 2 at p+2) into delayed buffer
            if allow_splicing {
                // Phase 0
                if donor_sc[p].is_finite() {
                    let slot = (p + min_intron) % buf_len;
                    for ch in 0..N_CHANNELS {
                        let sc = ex + intron_open[ch] + w_splice * donor_sc[p];
                        if sc > pending[slot][ch][0].score {
                            pending[slot][ch][0] = IntronTrack {
                                score: sc,
                                donor_pos: p as u32,
                                donor_score: donor_sc[p],
                            };
                        }
                    }
                }
                // Phase 1: carry seq[p]
                if p + 1 < l && donor_sc[p + 1].is_finite() {
                    if let Some(i0) = base_to_idx(seq[p]) {
                        let ph = 1 + i0 as usize;
                        let slot = (p + 1 + min_intron) % buf_len;
                        for ch in 0..N_CHANNELS {
                            let sc = ex + intron_open[ch] + w_splice * donor_sc[p + 1];
                            if sc > pending[slot][ch][ph].score {
                                pending[slot][ch][ph] = IntronTrack {
                                    score: sc,
                                    donor_pos: (p + 1) as u32,
                                    donor_score: donor_sc[p + 1],
                                };
                            }
                        }
                    }
                }
                // Phase 2: carry (seq[p], seq[p+1])
                if p + 2 < l && donor_sc[p + 2].is_finite() {
                    if let (Some(i0), Some(i1)) = (base_to_idx(seq[p]), base_to_idx(seq[p + 1])) {
                        let ph = 5 + (i0 * 4 + i1) as usize;
                        let slot = (p + 2 + min_intron) % buf_len;
                        for ch in 0..N_CHANNELS {
                            let sc = ex + intron_open[ch] + w_splice * donor_sc[p + 2];
                            if sc > pending[slot][ch][ph].score {
                                pending[slot][ch][ph] = IntronTrack {
                                    score: sc,
                                    donor_pos: (p + 2) as u32,
                                    donor_score: donor_sc[p + 2],
                                };
                            }
                        }
                    }
                }
            }
        }
    }

    // Choose best final state at p = l (prefer FLANK_3; allow EXON fallback with partial 3' penalty)
    let mut best_score = dp[l][ST_FLANK3];
    let mut cur_state = ST_FLANK3;
    let mut cur_pos = l;
    let mut extra_partial_3p = false;
    if dp[l][ST_EXON] + partial_3p_pen > best_score {
        best_score = dp[l][ST_EXON] + partial_3p_pen;
        cur_state = ST_EXON;
        extra_partial_3p = true;
    }

    // If Viterbi found nothing viable (e.g., ultra-short or zero-homology fragment), fall back to longest ORF.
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
            4 => {
                trace.push(TraceItem {
                    kind: 4,
                    prev_pos: prev,
                    cur_pos,
                    aux: ptr.aux,
                });
                cur_pos = prev;
                cur_state = ST_EXON;
            }
            5 => {
                trace.push(TraceItem {
                    kind: 5,
                    prev_pos: prev,
                    cur_pos,
                    aux: ptr.aux,
                });
                cur_pos = prev;
                cur_state = ST_EXON;
            }
            3 | 6 | 7 | 8 => {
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
                // Phase-0 intron: donor_pos = prev, acceptor = cur_pos
                trace.push(TraceItem {
                    kind: 9,
                    prev_pos: prev,
                    cur_pos,
                    aux: 0,
                });
                cur_pos = prev;
                cur_state = ST_EXON;
            }
            10 => {
                // Phase-1 intron: donor_pos = prev (so prev_exon ended at prev, carried b0 at prev-1), acceptor = cur_pos-2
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
                // Phase-2 intron: donor_pos = prev (carried b0,b1 at prev-2,prev-1), acceptor = cur_pos-1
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

    // Assemble CodonSpans, Exons, Introns, Frameshifts
    let mut codons: Vec<CodonSpan> = Vec::new();
    let mut exons: Vec<ExonInterval> = Vec::new();
    let mut introns: Vec<IntronSpan> = Vec::new();
    let mut frameshifts: Vec<FrameshiftEvent> = Vec::new();
    let mut terminal_stop: Option<(usize, usize)> = None;
    let mut partial_5p = false;
    let mut partial_3p = extra_partial_3p;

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

    for item in trace {
        match item.kind {
            2 => {
                if item.aux == 1 {
                    partial_5p = true;
                }
                let p = item.prev_pos;
                cur_exon_start = Some(p);
                cur_exon_phase = 0;
                cur_exon_hsum = 0.0;
                cur_exon_hcnt = 0;
                let (b0, b1, b2) = (seq[p], seq[p + 1], seq[p + 2]);
                let h = hom.score[p % 3].get(p / 3).copied().unwrap_or(0.0);
                cur_exon_hsum += h;
                cur_exon_hcnt += 1;
                codons.push(CodonSpan {
                    bases: [b0, b1, b2],
                    aa: gcode.translate_codon(b0, b1, b2),
                    sense_idx: gcode.translate_sense_idx(b0, b1, b2),
                    oriented_positions: [p, p + 1, p + 2],
                    exon_index: exons.len() as u16,
                    split_by_intron: false,
                    frameshift_before: 0,
                });
            }
            3 => {
                let p = item.prev_pos;
                let (b0, b1, b2) = (seq[p], seq[p + 1], seq[p + 2]);
                let h = hom.score[p % 3].get(p / 3).copied().unwrap_or(0.0);
                cur_exon_hsum += h;
                cur_exon_hcnt += 1;
                codons.push(CodonSpan {
                    bases: [b0, b1, b2],
                    aa: gcode.translate_codon(b0, b1, b2),
                    sense_idx: gcode.translate_sense_idx(b0, b1, b2),
                    oriented_positions: [p, p + 1, p + 2],
                    exon_index: exons.len() as u16,
                    split_by_intron: false,
                    frameshift_before: 0,
                });
            }
            6 => {
                // FS_INS1: extra base at prev_pos skipped; codon starts at prev_pos + 1
                let fs_pos = item.prev_pos;
                frameshifts.push(FrameshiftEvent {
                    position: fs_pos,
                    shift: 1,
                    codon_index: codons.len(),
                });
                let p = fs_pos + 1;
                let (b0, b1, b2) = (seq[p], seq[p + 1], seq[p + 2]);
                codons.push(CodonSpan {
                    bases: [b0, b1, b2],
                    aa: gcode.translate_codon(b0, b1, b2),
                    sense_idx: gcode.translate_sense_idx(b0, b1, b2),
                    oriented_positions: [p, p + 1, p + 2],
                    exon_index: exons.len() as u16,
                    split_by_intron: false,
                    frameshift_before: 1,
                });
            }
            7 => {
                // FS_INS2: 2 extra bases skipped at prev_pos..prev_pos+2
                let fs_pos = item.prev_pos;
                frameshifts.push(FrameshiftEvent {
                    position: fs_pos,
                    shift: 2,
                    codon_index: codons.len(),
                });
                let p = fs_pos + 2;
                let (b0, b1, b2) = (seq[p], seq[p + 1], seq[p + 2]);
                codons.push(CodonSpan {
                    bases: [b0, b1, b2],
                    aa: gcode.translate_codon(b0, b1, b2),
                    sense_idx: gcode.translate_sense_idx(b0, b1, b2),
                    oriented_positions: [p, p + 1, p + 2],
                    exon_index: exons.len() as u16,
                    split_by_intron: false,
                    frameshift_before: 2,
                });
            }
            8 => {
                // FS_DEL1: 2 bases seq[p..p+2] padded with 'N'
                let p = item.prev_pos;
                frameshifts.push(FrameshiftEvent {
                    position: p + 2,
                    shift: -1,
                    codon_index: codons.len(),
                });
                let (b0, b1, b2) = (seq[p], seq[p + 1], b'N');
                codons.push(CodonSpan {
                    bases: [b0, b1, b2],
                    aa: gcode.translate_codon(b0, b1, b2),
                    sense_idx: None,
                    oriented_positions: [p, p + 1, (p + 1).min(l - 1)],
                    exon_index: exons.len() as u16,
                    split_by_intron: false,
                    frameshift_before: -1,
                });
            }
            9 => {
                // Phase-0 intron: donor = prev_pos, acceptor = cur_pos
                let d = item.prev_pos;
                let a = item.cur_pos;
                if let Some(es) = cur_exon_start {
                    push_exon(&mut exons, es, d, cur_exon_phase, cur_exon_hsum, cur_exon_hcnt);
                }
                let don = String::from_utf8_lossy(&seq[d..(d + 2).min(l)]).to_string();
                let acc = String::from_utf8_lossy(&seq[a.saturating_sub(2)..a]).to_string();
                introns.push(IntronSpan {
                    start: d,
                    end: a,
                    phase: 0,
                    donor: don,
                    acceptor: acc,
                    score: donor_sc[d] + acceptor_sc[a],
                });
                cur_exon_start = Some(a);
                cur_exon_phase = 0;
                cur_exon_hsum = 0.0;
                cur_exon_hcnt = 0;
            }
            10 => {
                // Phase-1 intron: donor = prev_pos, b0 at prev_pos - 1, acceptor = cur_pos - 2
                let d = item.prev_pos;
                let a = item.cur_pos - 2;
                if let Some(es) = cur_exon_start {
                    push_exon(&mut exons, es, d, cur_exon_phase, cur_exon_hsum, cur_exon_hcnt);
                }
                let don = String::from_utf8_lossy(&seq[d..(d + 2).min(l)]).to_string();
                let acc = String::from_utf8_lossy(&seq[a.saturating_sub(2)..a]).to_string();
                introns.push(IntronSpan {
                    start: d,
                    end: a,
                    phase: 1,
                    donor: don,
                    acceptor: acc,
                    score: donor_sc[d] + acceptor_sc[a],
                });
                let (b0, b1, b2) = (seq[d - 1], seq[a], seq[a + 1]);
                codons.push(CodonSpan {
                    bases: [b0, b1, b2],
                    aa: gcode.translate_codon(b0, b1, b2),
                    sense_idx: gcode.translate_sense_idx(b0, b1, b2),
                    oriented_positions: [d - 1, a, a + 1],
                    exon_index: exons.len() as u16,
                    split_by_intron: true,
                    frameshift_before: 0,
                });
                cur_exon_start = Some(a);
                // Next exon begins with 2 bases remaining to complete the split codon -> GFF3 phase = 2!
                cur_exon_phase = 2;
                cur_exon_hsum = 0.0;
                cur_exon_hcnt = 0;
            }
            11 => {
                // Phase-2 intron: donor = prev_pos, (b0,b1) at prev_pos-2..prev_pos, acceptor = cur_pos - 1
                let d = item.prev_pos;
                let a = item.cur_pos - 1;
                if let Some(es) = cur_exon_start {
                    push_exon(&mut exons, es, d, cur_exon_phase, cur_exon_hsum, cur_exon_hcnt);
                }
                let don = String::from_utf8_lossy(&seq[d..(d + 2).min(l)]).to_string();
                let acc = String::from_utf8_lossy(&seq[a.saturating_sub(2)..a]).to_string();
                introns.push(IntronSpan {
                    start: d,
                    end: a,
                    phase: 2,
                    donor: don,
                    acceptor: acc,
                    score: donor_sc[d] + acceptor_sc[a],
                });
                let (b0, b1, b2) = (seq[d - 2], seq[d - 1], seq[a]);
                codons.push(CodonSpan {
                    bases: [b0, b1, b2],
                    aa: gcode.translate_codon(b0, b1, b2),
                    sense_idx: gcode.translate_sense_idx(b0, b1, b2),
                    oriented_positions: [d - 2, d - 1, a],
                    exon_index: exons.len() as u16,
                    split_by_intron: true,
                    frameshift_before: 0,
                });
                cur_exon_start = Some(a);
                // Next exon begins with 1 base remaining to complete the split codon -> GFF3 phase = 1!
                cur_exon_phase = 1;
                cur_exon_hsum = 0.0;
                cur_exon_hcnt = 0;
            }
            4 => {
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
                partial_3p = true;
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
            .map(|c| c.oriented_positions[2] + 1)
            .unwrap_or(l);
        push_exon(&mut exons, es, end_p, cur_exon_phase, cur_exon_hsum, cur_exon_hcnt);
    }

    if codons.len() < 4 {
        return longest_orf_fallback(os, gcode);
    }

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
        partial_5p,
        partial_3p,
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
        codons.push(CodonSpan {
            bases: [b0, b1, b2],
            aa,
            sense_idx: gcode.translate_sense_idx(b0, b1, b2),
            oriented_positions: [p, p + 1, p + 2],
            exon_index: 0,
            split_by_intron: false,
            frameshift_before: 0,
        });
    }
    let coding_end = best_start + codons.len() * 3;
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
        terminal_stop: if best_has_stop && coding_end + 3 <= l {
            Some((coding_end, coding_end + 3))
        } else {
            None
        },
        partial_5p: false,
        partial_3p: !best_has_stop,
        total_score: 0.0,
        pass_used: 1,
    }
}
