use crate::discovery::sketch::{HomologyField, OrientedSeq};
use crate::genetic_code::{
    base_to_idx, codon64_index, idx_to_base, CodonSpan, DiscoveredGene, ExonInterval,
    FrameshiftEvent, GeneticCode, IntronSpan, NUM_AA,
};
use crate::models::codon_ctmc::DualEvolutionModel;
use crate::models::signals::{CodingPotential, SpliceSignals};
use crate::models::vtml_lg::LG_PI;

const N_INTRON_PH: usize = 21;
const N_CHANNELS: usize = 2;

/// Quick leave-one-out cohort amino acid profile built via star/progressive alignment
/// of Pass-1 discovered proteins, used to snap exon boundaries, start/stop codons,
/// and recover missed micro-exons via Spliced Profile-to-Genome Viterbi DP (Pass 2).
struct CohortProfile {
    /// col_scores[q][aa] = log-odds emission score of amino acid `aa` at profile column `q`.
    col_scores: Vec<[f32; 22]>,
    /// col_occ[q] = fraction of leave-one-out sequences occupying column `q`.
    col_occ: Vec<f32>,
}

impl CohortProfile {
    fn build_leave_one_out(
        genes: &[DiscoveredGene],
        exclude_idx: usize,
        model: &DualEvolutionModel,
    ) -> Option<Self> {
        let sibs: Vec<usize> = (0..genes.len())
            .filter(|&i| i != exclude_idx && genes[i].codons.len() >= 8)
            .collect();
        if sibs.is_empty() {
            return None;
        }
        // Pick highest score-density sequence within [0.6 * median_len, 1.5 * median_len]
        let mut lens: Vec<usize> = sibs.iter().map(|&i| genes[i].codons.len()).collect();
        lens.sort_unstable();
        let med_len = lens[lens.len() / 2];
        let min_l = ((med_len as f32) * 0.6) as usize;
        let max_l = (((med_len as f32) * 1.5) as usize).max(med_len + 10);
        let mut candidates: Vec<usize> = sibs
            .iter()
            .copied()
            .filter(|&i| {
                let cl = genes[i].codons.len();
                cl >= min_l && cl <= max_l
            })
            .collect();
        if candidates.is_empty() {
            candidates = sibs.clone();
        }
        candidates.sort_by(|&a, &b| {
            let da = genes[a].total_score / (genes[a].codons.len() as f32 + 15.0);
            let db = genes[b].total_score / (genes[b].codons.len() as f32 + 15.0);
            db.partial_cmp(&da).unwrap_or(std::cmp::Ordering::Equal)
        });
        let seed_idx = candidates[0];
        let seed_aa = genes[seed_idx].aa_sequence();
        let m_len = seed_aa.len();
        if m_len < 8 {
            return None;
        }

        // Accumulate pairwise Needleman-Wunsch aligned counts onto seed columns
        let mut counts = vec![[0.0f32; NUM_AA]; m_len];
        let mut occ = vec![0.0f32; m_len];
        for (pos, &aa) in seed_aa.iter().enumerate() {
            if aa < 20 {
                counts[pos][aa as usize] += 1.0;
            }
            occ[pos] += 1.0;
        }

        let smat = &model.seed_matrix;
        let mut total_seqs = 1.0f32;
        for &si in sibs.iter().skip(1).take(12) {
            let qa = genes[si].aa_sequence();
            if qa.len() < 8 || qa.len() * m_len > 2_000_000 {
                continue;
            }
            let mapping = quick_global_map(&seed_aa, &qa, smat);
            let mut matched_any = 0usize;
            for (sc_pos, q_opt) in mapping.into_iter().enumerate() {
                if let Some(qp) = q_opt {
                    let aa = qa[qp];
                    if aa < 20 {
                        counts[sc_pos][aa as usize] += 1.0;
                    }
                    occ[sc_pos] += 1.0;
                    matched_any += 1;
                }
            }
            if matched_any >= 6 {
                total_seqs += 1.0;
            }
        }

        // Build Dirichlet-smoothed LG profile column log-odds scores
        let lo_bg = model.aa_log_odds_at(0.95);
        let mut col_scores = Vec::with_capacity(m_len);
        let mut col_occ = Vec::with_capacity(m_len);

        for q in 0..m_len {
            let c_tot: f32 = counts[q].iter().sum();
            let occ_frac = (occ[q] / total_seqs).clamp(0.0, 1.0);
            if occ_frac < 0.25 && total_seqs >= 3.0 {
                // Skip rare outlier column that only appeared in 1 noisy sequence
                continue;
            }
            let mut sc = [0.0f32; 22];
            if c_tot > 0.0 {
                let eff_n = c_tot;
                let prior_w = 1.2f32;
                for a in 0..NUM_AA {
                    let mut p_exp = 0.0f64;
                    for b in 0..NUM_AA {
                        if counts[q][b] > 0.0 {
                            let lr = lo_bg[a * NUM_AA + b] as f64;
                            p_exp += (counts[q][b] as f64 / c_tot as f64) * (LG_PI[a] * lr.exp());
                        }
                    }
                    let p_hat = ((eff_n as f64) * p_exp + prior_w as f64 * LG_PI[a])
                        / (eff_n as f64 + prior_w as f64);
                    sc[a] = (p_hat / LG_PI[a]).max(1e-5).ln().clamp(-4.5, 4.2) as f32;
                }
            }
            sc[20] = -12.0; // stop
            sc[21] = -0.35; // unknown
            col_scores.push(sc);
            col_occ.push(occ_frac);
        }

        if col_scores.len() < 8 {
            return None;
        }
        Some(Self {
            col_scores,
            col_occ,
        })
    }
}

fn quick_global_map(a: &[u8], b: &[u8], smat: &[[f32; 22]; 22]) -> Vec<Option<usize>> {
    let m = a.len();
    let n = b.len();
    let w = n + 1;
    let gap_o = -2.8f32;
    let gap_e = -0.35f32;
    let neg = -1e9f32;

    let mut dm = vec![neg; (m + 1) * w];
    let mut dx = vec![neg; (m + 1) * w];
    let mut dy = vec![neg; (m + 1) * w];
    let mut tb = vec![0u8; (m + 1) * w]; // 1:M, 2:X(del b), 3:Y(ins b)

    dm[0] = 0.0;
    for i in 1..=m {
        dx[i * w] = gap_o + (i as f32 - 1.0) * gap_e;
        tb[i * w] = 2;
    }
    for j in 1..=n {
        dy[j] = gap_o + (j as f32 - 1.0) * gap_e;
        tb[j] = 3;
    }

    for i in 1..=m {
        let aa = a[i - 1] as usize;
        for j in 1..=n {
            let ab = b[j - 1] as usize;
            let idx = i * w + j;
            let diag = dm[(i - 1) * w + (j - 1)]
                .max(dx[(i - 1) * w + (j - 1)])
                .max(dy[(i - 1) * w + (j - 1)]);
            dm[idx] = diag + smat[aa][ab];

            let xo = dm[(i - 1) * w + j] + gap_o;
            let xe = dx[(i - 1) * w + j] + gap_e;
            dx[idx] = xo.max(xe);

            let yo = dm[i * w + (j - 1)] + gap_o;
            let ye = dy[i * w + (j - 1)] + gap_e;
            dy[idx] = yo.max(ye);

            if dm[idx] >= dx[idx] && dm[idx] >= dy[idx] {
                tb[idx] = 1;
            } else if dx[idx] >= dy[idx] {
                tb[idx] = 2;
            } else {
                tb[idx] = 3;
            }
        }
    }

    let mut map = vec![None; m];
    let mut i = m;
    let mut j = n;
    while i > 0 || j > 0 {
        let dir = tb[i * w + j];
        if i > 0 && j > 0 && dir == 1 {
            map[i - 1] = Some(j - 1);
            i -= 1;
            j -= 1;
        } else if i > 0 && (j == 0 || dir == 2) {
            i -= 1;
        } else {
            j -= 1;
        }
    }
    map
}

#[derive(Clone, Copy)]
struct IntronNode {
    score: f32,
    donor_pos: u32,
    donor_score: f32,
}

impl Default for IntronNode {
    fn default() -> Self {
        Self {
            score: f32::NEG_INFINITY,
            donor_pos: 0,
            donor_score: 0.0,
        }
    }
}

/// Pass-2 closed-loop refinement: aligns the leave-one-out cohort AA profile directly back
/// against each raw genome with exact phase-0/1/2 split-codon intron transitions and frameshift rescue.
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
    let mut out = genes_p1.to_vec();
    for m in 0..seqs.len() {
        let os = &seqs[m];
        // Bound exact full-matrix cost so huge genomic contigs run quickly without blow-up.
        let Some(prof) = CohortProfile::build_leave_one_out(genes_p1, m, model) else {
            continue;
        };
        let q_len = prof.col_scores.len();
        let l = os.seq.len();
        if q_len * l > 4_000_000 || l < 18 {
            continue;
        }

        if let Some(refined) = spliced_profile_to_genome_dp(
            os,
            &prof,
            &hom_fields[m],
            gcode,
            coding_pot,
            signals,
            allow_splicing,
            allow_frameshifts,
            min_intron_len,
        ) {
            // Evaluate both Pass-1 and Pass-2 directly against the leave-one-out profile
            // to accept strictly better (or micro-exon recovering) models!
            let sc_p1 = score_gene_vs_profile(&genes_p1[m], &prof, signals, os, allow_splicing);
            let sc_p2 = score_gene_vs_profile(&refined, &prof, signals, os, allow_splicing);
            let cov_p1 = genes_p1[m].codons.len();
            let cov_p2 = refined.codons.len();
            let fs_ok = refined.frameshifts.len() <= genes_p1[m].frameshifts.len() + 1;
            let intr_ok = refined.introns.len() <= genes_p1[m].introns.len() + 4;
            let accept = fs_ok
                && intr_ok
                && (sc_p2 > sc_p1 + 0.5
                    || (sc_p2 >= sc_p1 - 1.5
                        && cov_p2 > cov_p1
                        && cov_p2 <= q_len + 15
                        && refined.introns.len() <= 30));
            if accept && refined.codons.len() >= (q_len / 4).max(6) {
                out[m] = refined;
            }
        }
    }
    out
}

fn score_gene_vs_profile(
    gene: &DiscoveredGene,
    prof: &CohortProfile,
    signals: &SpliceSignals,
    os: &OrientedSeq,
    allow_splicing: bool,
) -> f32 {
    if gene.codons.is_empty() {
        return f32::NEG_INFINITY;
    }
    let aas = gene.aa_sequence();
    let q_len = prof.col_scores.len();
    let n = aas.len();
    let w = n + 1;
    let gap_o = -3.2f32;
    let gap_e = -0.35f32;
    let neg = -1e9f32;

    let mut dm = vec![neg; (q_len + 1) * w];
    let mut dx = vec![neg; (q_len + 1) * w];
    let mut dy = vec![neg; (q_len + 1) * w];
    dm[0] = 0.0;
    for q in 1..=q_len {
        dx[q * w] = gap_o * 0.5 + (q as f32 - 1.0) * gap_e;
    }
    for j in 1..=n {
        dy[j] = gap_o + (j as f32 - 1.0) * gap_e;
    }
    for q in 1..=q_len {
        let cs = &prof.col_scores[q - 1];
        for j in 1..=n {
            let idx = q * w + j;
            let diag = dm[(q - 1) * w + (j - 1)]
                .max(dx[(q - 1) * w + (j - 1)])
                .max(dy[(q - 1) * w + (j - 1)]);
            dm[idx] = diag + cs[aas[j - 1] as usize];
            dx[idx] = (dm[(q - 1) * w + j] + gap_o * prof.col_occ[q - 1].max(0.4))
                .max(dx[(q - 1) * w + j] + gap_e);
            dy[idx] = (dm[q * w + (j - 1)] + gap_o).max(dy[q * w + (j - 1)] + gap_e);
        }
    }
    let mut score = dm[q_len * w + n].max(dx[q_len * w + n]).max(dy[q_len * w + n]);

    // Include initiation, termination, and splice motif fidelity bonuses/penalties
    if !gene.partial_5p {
        let s0 = gene.exons[0].start;
        if s0 + 3 <= os.seq.len() {
            let is_atg = GeneticCode::is_canonical_atg(os.seq[s0], os.seq[s0 + 1], os.seq[s0 + 2]);
            score += 0.65 * signals.score_initiation(&os.seq, s0, is_atg);
        }
    } else {
        score -= 2.5;
    }
    if gene.terminal_stop.is_some() {
        score += 2.0;
    } else if gene.partial_3p {
        score -= 2.0;
    }
    if allow_splicing {
        for intr in &gene.introns {
            let ds = signals.score_donor(&os.seq, intr.start);
            let asc = signals.score_acceptor(&os.seq, intr.end);
            if ds.is_finite() && asc.is_finite() {
                score += -4.5 + 0.35 * (ds + asc);
            } else {
                score -= 20.0;
            }
        }
    }
    for _fs in &gene.frameshifts {
        score -= 8.5;
    }
    score
}

/// Collinear Spliced Profile-to-Genome Viterbi DP (miniprot-style feedback)
/// States:
///  - M(q, p): codon emitted aligned to profile col q-1
///  - D(q, p): profile col q-1 deleted in genome
///  - I(q, p): extra codon inserted in genome
///  - Plus 21 split-codon intron carry states per profile column `q` (delayed min_intron_len)!
#[allow(clippy::too_many_arguments)]
fn spliced_profile_to_genome_dp(
    os: &OrientedSeq,
    prof: &CohortProfile,
    _hom: &HomologyField,
    gcode: &GeneticCode,
    coding_pot: &CodingPotential,
    signals: &SpliceSignals,
    allow_splicing: bool,
    allow_frameshifts: bool,
    min_intron_len: usize,
) -> Option<DiscoveredGene> {
    let seq = &os.seq;
    let l = seq.len();
    let q_len = prof.col_scores.len();
    let min_intron = min_intron_len.max(20);

    let stride = l + 1;
    let n_cells = (q_len + 1) * stride;
    let neg = f32::NEG_INFINITY;

    let mut dm = vec![neg; n_cells];
    let mut dd = vec![neg; n_cells];
    let mut di = vec![neg; n_cells];
    // Traceback: 0=start, 1=M->M, 2=D->M, 3=I->M, 4=FS_INS1, 5=FS_INS2, 6=FS_DEL1,
    //            7=M->D, 8=D->D, 9=M->I, 10=I->I, 11=INTRON_P0, 12=INTRON_P1, 13=INTRON_P2
    let mut tb_m = vec![0u8; n_cells];
    let mut tb_d = vec![0u8; n_cells];
    let mut tb_i = vec![0u8; n_cells];
    // For intron closures landing in M(q, p): store donor_pos and split carry aux
    let mut intr_donor_pos = vec![0u32; n_cells];
    let mut intr_aux = vec![0u8; n_cells];

    // Precompute donor/acceptor scores with strict biological motif floors
    let mut donor_sc = vec![neg; l + 1];
    let mut acceptor_sc = vec![neg; l + 1];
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

    let gap_o_del = -3.8f32;
    let gap_e_del = -0.45f32;
    let gap_o_ins = -4.2f32;
    let gap_e_ins = -0.65f32;
    let fs_ins1_pen = -16.5f32;
    let fs_ins2_pen = -17.0f32;
    let fs_del1_pen = -16.5f32;
    let intron_open = [-9.5f32, -12.2f32];
    let intron_ext = [-0.008f32, -0.0003f32];
    let w_splice = 0.56f32;
    let w_init = 0.72f32;
    let w_hex = 0.22f32;
    let stop_bonus = 3.0f32;
    let partial_5p_pen = -7.5f32;
    let partial_3p_pen = -5.0f32;

    // Precompute codon AAs and hexamer bonuses at every genomic position
    let mut cod_aa = vec![21u8; l + 1];
    let mut cod_is_stop = vec![false; l + 1];
    let mut cod_hex = vec![0.0f32; l + 1];
    for p in 0..=l.saturating_sub(3) {
        let aa = gcode.translate_codon(seq[p], seq[p + 1], seq[p + 2]);
        cod_aa[p] = aa;
        cod_is_stop[p] = aa == 20;
        cod_hex[p] = w_hex * coding_pot.score_codon(seq, p);
    }

    // Track best global end state across all p (and terminal stop / partial 3')
    let mut best_end_score = neg;
    let mut best_end_q = 0usize;
    let mut best_end_p = 0usize;
    let mut best_end_has_stop = false;
    let mut best_end_state = 0u8; // 0=M, 1=D

    // Maintain intron tracks row-by-row (since introns stay at the same q while advancing p!).
    // Wait: phase-0 intron stays at q; phase-1/2 intron consumes a split codon matching col q-1,
    // so it transitions from row (q - 1) -> row q! Therefore we store `prev_row_active[p]` ONLY at
    // acceptor sites OR sweep row-by-row maintaining active/pending arrays of size (q_len+1) only?
    // Even cleaner: keep `intron_open_from_m[q]` computed inside the outer q loop!
    // Wait: for phase 1 and 2, the intron opens from M(q-1, d_start) and closes into M(q, a_end)
    // consuming the split codon! So inside row q, we can scan `p` using `dm[(q-1)*stride + ..]`!
    // That requires ZERO extra O(Q*L*21) memory — only O(L) temporary buffer per row q!
    let buf_len = min_intron + 4;
    let mut active = [[IntronNode::default(); N_INTRON_PH]; N_CHANNELS];
    let mut pending = vec![[[IntronNode::default(); N_INTRON_PH]; N_CHANNELS]; buf_len];

    // Initialization for q = 0 (no columns consumed yet; can enter M(1, p+3) from any start)
    for q in 1..=q_len {
        let cs = &prof.col_scores[q - 1];
        let row_off = q * stride;
        let prev_row = (q - 1) * stride;

        // Reset row intron trackers
        if allow_splicing {
            for ch in 0..N_CHANNELS {
                for ph in 0..N_INTRON_PH {
                    active[ch][ph] = IntronNode::default();
                }
            }
            for slot in &mut pending {
                for ch in 0..N_CHANNELS {
                    for ph in 0..N_INTRON_PH {
                        slot[ch][ph] = IntronNode::default();
                    }
                }
            }
        }

        // Deletion at p=0
        if q == 1 {
            dd[row_off] = -1.8; // gentle skip of 1st col if N-term truncated
            tb_d[row_off] = 8;
        } else if dd[prev_row].is_finite() {
            dd[row_off] = dd[prev_row] + gap_e_del;
            tb_d[row_off] = 8;
        }

        for p in 0..=l {
            let idx = row_off + p;

            // Advance active intron tracks from row q-1 (so phase-0 lands at (q, p),
            // and phase-1/2 consume the split codon for col q-1 landing at (q, p+2) / (q, p+1)!)
            if allow_splicing && q >= 2 {
                if p > 0 {
                    let slot = p % buf_len;
                    for ch in 0..N_CHANNELS {
                        let ext = intron_ext[ch];
                        for ph in 0..N_INTRON_PH {
                            if active[ch][ph].score.is_finite() {
                                active[ch][ph].score += ext;
                            }
                            let pend = pending[slot][ch][ph];
                            if pend.score.is_finite() && (pend.donor_pos as usize) + min_intron <= p
                            {
                                let d_len = p - pend.donor_pos as usize;
                                let promoted = pend.score + ext * (d_len as f32);
                                if promoted > active[ch][ph].score {
                                    active[ch][ph] = IntronNode {
                                        score: promoted,
                                        donor_pos: pend.donor_pos,
                                        donor_score: pend.donor_score,
                                    };
                                }
                                pending[slot][ch][ph] = IntronNode::default();
                            }
                        }
                    }
                }

                // Close active introns at valid 3' acceptor AG
                if p >= 2 && acceptor_sc[p].is_finite() {
                    let asc = w_splice * acceptor_sc[p];

                    // Phase 0: stays at q-1 -> lands into M(q, p+3) after emitting codon seq[p..p+3]
                    // Wait: simpler & exact! Phase-0 closes into `D_ph0` conceptually, or directly into M(q, p+3)!
                    if p + 3 <= l && !cod_is_stop[p] {
                        let emit = cs[cod_aa[p] as usize] + cod_hex[p];
                        for ch in 0..N_CHANNELS {
                            let tr = active[ch][0];
                            if tr.score.is_finite() {
                                let cand = tr.score + asc + emit;
                                let dst = row_off + p + 3;
                                if cand > dm[dst] {
                                    dm[dst] = cand;
                                    tb_m[dst] = 11;
                                    intr_donor_pos[dst] = tr.donor_pos;
                                    intr_aux[dst] = 0;
                                }
                            }
                        }
                    }

                    // Phase 1: b0 carried before intron, b1=seq[p], b2=seq[p+1] -> lands in M(q, p+2)!
                    if p + 2 <= l {
                        let b1 = seq[p];
                        let b2 = seq[p + 1];
                        for ch in 0..N_CHANNELS {
                            for i0 in 0..4u8 {
                                let tr = active[ch][1 + i0 as usize];
                                if !tr.score.is_finite() {
                                    continue;
                                }
                                let b0 = idx_to_base(i0);
                                if gcode.is_stop_bases(b0, b1, b2) {
                                    continue;
                                }
                                let aa = gcode.translate_codon(b0, b1, b2);
                                let emit = cs[aa as usize]
                                    + match codon64_index(b0, b1, b2) {
                                        Some(c64) => w_hex * coding_pot.codon_llr[c64 as usize],
                                        None => 0.0,
                                    };
                                let cand = tr.score + asc + emit;
                                let dst = row_off + p + 2;
                                if cand > dm[dst] {
                                    dm[dst] = cand;
                                    tb_m[dst] = 12;
                                    intr_donor_pos[dst] = tr.donor_pos;
                                    intr_aux[dst] = i0;
                                }
                            }
                        }
                    }

                    // Phase 2: (b0, b1) carried before intron, b2=seq[p] -> lands in M(q, p+1)!
                    if p + 1 <= l {
                        let b2 = seq[p];
                        for ch in 0..N_CHANNELS {
                            for i01 in 0..16u8 {
                                let tr = active[ch][5 + i01 as usize];
                                if !tr.score.is_finite() {
                                    continue;
                                }
                                let b0 = idx_to_base(i01 >> 2);
                                let b1 = idx_to_base(i01 & 3);
                                if gcode.is_stop_bases(b0, b1, b2) {
                                    continue;
                                }
                                let aa = gcode.translate_codon(b0, b1, b2);
                                let emit = cs[aa as usize]
                                    + match codon64_index(b0, b1, b2) {
                                        Some(c64) => w_hex * coding_pot.codon_llr[c64 as usize],
                                        None => 0.0,
                                    };
                                let cand = tr.score + asc + emit;
                                let dst = row_off + p + 1;
                                if cand > dm[dst] {
                                    dm[dst] = cand;
                                    tb_m[dst] = 13;
                                    intr_donor_pos[dst] = tr.donor_pos;
                                    intr_aux[dst] = i01;
                                }
                            }
                        }
                    }
                }

                // Open new introns from M(q-1, p) (or D/I? opening from M ensures clean exon anchor!)
                let prev_m = dm[prev_row + p];
                if prev_m.is_finite() {
                    if donor_sc[p].is_finite() {
                        let slot = (p + min_intron) % buf_len;
                        for ch in 0..N_CHANNELS {
                            let sc = prev_m + intron_open[ch] + w_splice * donor_sc[p];
                            if sc > pending[slot][ch][0].score {
                                pending[slot][ch][0] = IntronNode {
                                    score: sc,
                                    donor_pos: p as u32,
                                    donor_score: donor_sc[p],
                                };
                            }
                        }
                    }
                    if p + 1 < l && donor_sc[p + 1].is_finite() {
                        if let Some(i0) = base_to_idx(seq[p]) {
                            let slot = (p + 1 + min_intron) % buf_len;
                            let ph = 1 + i0 as usize;
                            for ch in 0..N_CHANNELS {
                                let sc = prev_m + intron_open[ch] + w_splice * donor_sc[p + 1];
                                if sc > pending[slot][ch][ph].score {
                                    pending[slot][ch][ph] = IntronNode {
                                        score: sc,
                                        donor_pos: (p + 1) as u32,
                                        donor_score: donor_sc[p + 1],
                                    };
                                }
                            }
                        }
                    }
                    if p + 2 < l && donor_sc[p + 2].is_finite() {
                        if let (Some(i0), Some(i1)) = (base_to_idx(seq[p]), base_to_idx(seq[p + 1]))
                        {
                            let slot = (p + 2 + min_intron) % buf_len;
                            let ph = 5 + (i0 * 4 + i1) as usize;
                            for ch in 0..N_CHANNELS {
                                let sc = prev_m + intron_open[ch] + w_splice * donor_sc[p + 2];
                                if sc > pending[slot][ch][ph].score {
                                    pending[slot][ch][ph] = IntronNode {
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

            // Free initiation into M(q, p+3) for q == 1 (or gentle partial-5' entry for q <= 3)
            if p + 3 <= l && !cod_is_stop[p] && q <= 3 {
                let is_start = gcode.is_start_bases(seq[p], seq[p + 1], seq[p + 2]);
                let is_atg = GeneticCode::is_canonical_atg(seq[p], seq[p + 1], seq[p + 2]);
                if is_start || p <= 2 {
                    let emit = cs[cod_aa[p] as usize] + cod_hex[p];
                    let init = if is_start {
                        w_init * signals.score_initiation(seq, p, is_atg)
                            - (q as f32 - 1.0) * 1.4
                    } else {
                        partial_5p_pen - (q as f32 - 1.0) * 1.2
                    };
                    let cand = init + emit;
                    let dst = row_off + p + 3;
                    if cand > dm[dst] {
                        dm[dst] = cand;
                        tb_m[dst] = 0; // start
                    }
                }
            }

            // Normal Match M(q, p+3) from M/D/I(q-1, p)
            if q >= 2 && p + 3 <= l && !cod_is_stop[p] {
                let emit = cs[cod_aa[p] as usize] + cod_hex[p];
                let pm = dm[prev_row + p];
                let pd = dd[prev_row + p];
                let pi = di[prev_row + p];
                let (best_prev, kind) = if pm >= pd && pm >= pi {
                    (pm, 1u8)
                } else if pd >= pi {
                    (pd, 2u8)
                } else {
                    (pi, 3u8)
                };
                if best_prev.is_finite() {
                    let cand = best_prev + emit;
                    let dst = row_off + p + 3;
                    if cand > dm[dst] {
                        dm[dst] = cand;
                        tb_m[dst] = kind;
                    }
                }
            }

            // Frameshift transitions from M(q-1, p) gated on upstream profile match,
            // two-codon downstream profile agreement, and no stop-to-start operon fusion
            if allow_frameshifts && q >= 3 && q < q_len && p >= 6 {
                let pm = dm[prev_row + p];
                if pm.is_finite() && prof.col_scores[q - 2][cod_aa[p - 3] as usize] >= 0.6 {
                    let stop_here = p + 3 <= l && cod_is_stop[p];
                    let q1 = p + 1;
                    if q1 + 6 <= l
                        && !cod_is_stop[q1]
                        && !cod_is_stop[q1 + 3]
                        && !(stop_here && gcode.is_start_bases(seq[q1], seq[q1 + 1], seq[q1 + 2]))
                    {
                        let em0 = cs[cod_aa[q1] as usize];
                        let em1 = prof.col_scores[q][cod_aa[q1 + 3] as usize];
                        if em0 >= 0.8 && em1 >= 0.8 {
                            let cand = pm + fs_ins1_pen + em0;
                            let dst = row_off + p + 4;
                            if cand > dm[dst] {
                                dm[dst] = cand;
                                tb_m[dst] = 4;
                            }
                        }
                    }
                    let q2 = p + 2;
                    if q2 + 6 <= l
                        && !cod_is_stop[q2]
                        && !cod_is_stop[q2 + 3]
                        && !(stop_here && gcode.is_start_bases(seq[q2], seq[q2 + 1], seq[q2 + 2]))
                    {
                        let em0 = cs[cod_aa[q2] as usize];
                        let em1 = prof.col_scores[q][cod_aa[q2 + 3] as usize];
                        if em0 >= 0.8 && em1 >= 0.8 {
                            let cand = pm + fs_ins2_pen + em0;
                            let dst = row_off + p + 5;
                            if cand > dm[dst] {
                                dm[dst] = cand;
                                tb_m[dst] = 5;
                            }
                        }
                        if em1 >= 0.8 {
                            let cand = pm + fs_del1_pen - 0.35;
                            let dst = row_off + p + 2;
                            if cand > dm[dst] {
                                dm[dst] = cand;
                                tb_m[dst] = 6;
                            }
                        }
                    }
                }
            }

            // Deletion D(q, p): profile col q-1 skipped
            if q >= 2 {
                let open_d = dm[prev_row + p] + gap_o_del * prof.col_occ[q - 1].max(0.45);
                let ext_d = dd[prev_row + p] + gap_e_del;
                if open_d >= ext_d && open_d.is_finite() {
                    dd[idx] = open_d;
                    tb_d[idx] = 7;
                } else if ext_d.is_finite() {
                    dd[idx] = ext_d;
                    tb_d[idx] = 8;
                }
            }

            // Insertion I(q, p+3): extra codon inserted in genome
            if p + 3 <= l && !cod_is_stop[p] {
                let open_i = dm[idx] + gap_o_ins + cod_hex[p];
                let ext_i = di[idx] + gap_e_ins + cod_hex[p];
                let dst = row_off + p + 3;
                if open_i >= ext_i && open_i > di[dst] {
                    di[dst] = open_i;
                    tb_i[dst] = 9;
                } else if ext_i > di[dst] {
                    di[dst] = ext_i;
                    tb_i[dst] = 10;
                }
            }

            // Check termination when near end of profile (q >= q_len - 2)
            if q + 2 >= q_len {
                let end_pen = (q_len - q) as f32 * -1.4;
                let m_sc = dm[idx];
                if m_sc.is_finite() {
                    if p + 3 <= l && cod_is_stop[p] {
                        let cand = m_sc + stop_bonus + end_pen;
                        if cand > best_end_score {
                            best_end_score = cand;
                            best_end_q = q;
                            best_end_p = p;
                            best_end_has_stop = true;
                            best_end_state = 0;
                        }
                    } else if p + 2 >= l {
                        let cand = m_sc + partial_3p_pen + end_pen;
                        if cand > best_end_score {
                            best_end_score = cand;
                            best_end_q = q;
                            best_end_p = p;
                            best_end_has_stop = false;
                            best_end_state = 0;
                        }
                    }
                }
                let d_sc = dd[idx];
                if d_sc.is_finite() && q == q_len && p + 3 <= l && cod_is_stop[p] {
                    let cand = d_sc + stop_bonus;
                    if cand > best_end_score {
                        best_end_score = cand;
                        best_end_q = q;
                        best_end_p = p;
                        best_end_has_stop = true;
                        best_end_state = 1;
                    }
                }
            }
        }
    }

    if !best_end_score.is_finite() || best_end_q < 4 {
        return None;
    }

    // Traceback from (best_end_q, best_end_p, best_end_state)
    enum Ev {
        Codon { pos: usize, fs_shift: i8, fs_pos: usize },
        Del1Codon { pos: usize },
        Intron { donor: usize, acceptor: usize, phase: u8, split_positions: Option<[usize; 3]> },
    }
    let mut events = Vec::new();
    let mut q = best_end_q;
    let mut p = best_end_p;
    let mut st = best_end_state; // 0=M, 1=D, 2=I
    let mut guard = 0usize;

    while q > 0 && guard < q_len + l + 32 {
        guard += 1;
        let idx = q * stride + p;
        match st {
            0 => {
                let t = tb_m[idx];
                match t {
                    0 => {
                        if p >= 3 {
                            events.push(Ev::Codon {
                                pos: p - 3,
                                fs_shift: 0,
                                fs_pos: 0,
                            });
                        }
                        break;
                    }
                    1 | 2 | 3 => {
                        if p < 3 {
                            break;
                        }
                        events.push(Ev::Codon {
                            pos: p - 3,
                            fs_shift: 0,
                            fs_pos: 0,
                        });
                        p -= 3;
                        q -= 1;
                        st = t - 1;
                    }
                    4 => {
                        if p < 4 {
                            break;
                        }
                        events.push(Ev::Codon {
                            pos: p - 3,
                            fs_shift: 1,
                            fs_pos: p - 4,
                        });
                        p -= 4;
                        q -= 1;
                        st = 0;
                    }
                    5 => {
                        if p < 5 {
                            break;
                        }
                        events.push(Ev::Codon {
                            pos: p - 3,
                            fs_shift: 2,
                            fs_pos: p - 5,
                        });
                        p -= 5;
                        q -= 1;
                        st = 0;
                    }
                    6 => {
                        if p < 2 {
                            break;
                        }
                        events.push(Ev::Del1Codon { pos: p - 2 });
                        p -= 2;
                        q -= 1;
                        st = 0;
                    }
                    11 => {
                        // Phase-0 intron: donor = intr_donor_pos[idx], acceptor = p - 3, codon at p - 3..p
                        let d = intr_donor_pos[idx] as usize;
                        if p < 3 {
                            break;
                        }
                        let a = p - 3;
                        events.push(Ev::Codon {
                            pos: a,
                            fs_shift: 0,
                            fs_pos: 0,
                        });
                        events.push(Ev::Intron {
                            donor: d,
                            acceptor: a,
                            phase: 0,
                            split_positions: None,
                        });
                        p = d;
                        q -= 1;
                        st = 0;
                    }
                    12 => {
                        // Phase-1 intron: donor = d (b0 at d-1), acceptor = p - 2, split codon [d-1, a, a+1]
                        let d = intr_donor_pos[idx] as usize;
                        if p < 2 || d < 1 {
                            break;
                        }
                        let a = p - 2;
                        events.push(Ev::Intron {
                            donor: d,
                            acceptor: a,
                            phase: 1,
                            split_positions: Some([d - 1, a, a + 1]),
                        });
                        p = d - 1;
                        q -= 1;
                        st = 0;
                    }
                    13 => {
                        // Phase-2 intron: donor = d (b0,b1 at d-2,d-1), acceptor = p - 1, split codon [d-2, d-1, a]
                        let d = intr_donor_pos[idx] as usize;
                        if p < 1 || d < 2 {
                            break;
                        }
                        let a = p - 1;
                        events.push(Ev::Intron {
                            donor: d,
                            acceptor: a,
                            phase: 2,
                            split_positions: Some([d - 2, d - 1, a]),
                        });
                        p = d - 2;
                        q -= 1;
                        st = 0;
                    }
                    _ => break,
                }
            }
            1 => {
                let t = tb_d[idx];
                q -= 1;
                st = if t == 7 { 0 } else { 1 };
            }
            2 => {
                let t = tb_i[idx];
                if p < 3 {
                    break;
                }
                events.push(Ev::Codon {
                    pos: p - 3,
                    fs_shift: 0,
                    fs_pos: 0,
                });
                p -= 3;
                st = if t == 9 { 0 } else { 2 };
            }
            _ => break,
        }
    }
    events.reverse();

    let mut codons: Vec<CodonSpan> = Vec::new();
    let mut exons: Vec<ExonInterval> = Vec::new();
    let mut introns: Vec<IntronSpan> = Vec::new();
    let mut frameshifts: Vec<FrameshiftEvent> = Vec::new();
    let mut cur_exon_start: Option<usize> = None;
    let mut cur_exon_phase: u8 = 0;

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
                    frameshifts.push(FrameshiftEvent {
                        position: fs_pos,
                        shift: fs_shift,
                        codon_index: codons.len(),
                    });
                }
                let (b0, b1, b2) = (seq[pos], seq[pos + 1], seq[pos + 2]);
                codons.push(CodonSpan {
                    bases: [b0, b1, b2],
                    aa: gcode.translate_codon(b0, b1, b2),
                    sense_idx: gcode.translate_sense_idx(b0, b1, b2),
                    oriented_positions: [pos, pos + 1, pos + 2],
                    exon_index: exons.len() as u16,
                    split_by_intron: false,
                    frameshift_before: fs_shift,
                });
            }
            Ev::Del1Codon { pos } => {
                if cur_exon_start.is_none() {
                    cur_exon_start = Some(pos);
                }
                frameshifts.push(FrameshiftEvent {
                    position: pos + 2,
                    shift: -1,
                    codon_index: codons.len(),
                });
                let (b0, b1, b2) = (seq[pos], seq[pos + 1], b'N');
                codons.push(CodonSpan {
                    bases: [b0, b1, b2],
                    aa: gcode.translate_codon(b0, b1, b2),
                    sense_idx: None,
                    oriented_positions: [pos, pos + 1, (pos + 1).min(l - 1)],
                    exon_index: exons.len() as u16,
                    split_by_intron: false,
                    frameshift_before: -1,
                });
            }
            Ev::Intron {
                donor,
                acceptor,
                phase,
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
                    donor: don,
                    acceptor: acc,
                    score: donor_sc[donor] + acceptor_sc[acceptor],
                });
                if let Some([p0, p1, p2]) = split_positions {
                    let (b0, b1, b2) = (seq[p0], seq[p1], seq[p2]);
                    codons.push(CodonSpan {
                        bases: [b0, b1, b2],
                        aa: gcode.translate_codon(b0, b1, b2),
                        sense_idx: gcode.translate_sense_idx(b0, b1, b2),
                        oriented_positions: [p0, p1, p2],
                        exon_index: exons.len() as u16,
                        split_by_intron: true,
                        frameshift_before: 0,
                    });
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
        if best_end_p > es {
            exons.push(ExonInterval {
                start: es,
                end: best_end_p,
                phase: cur_exon_phase,
                mean_homology: 1.0,
            });
        }
    }
    if codons.is_empty() || exons.is_empty() {
        return None;
    }
    let s0 = exons[0].start;
    let partial_5p = s0 + 3 > l || !gcode.is_start_bases(seq[s0], seq[s0 + 1], seq[s0 + 2]);
    let terminal_stop = if best_end_has_stop && best_end_p + 3 <= l {
        Some((best_end_p, best_end_p + 3))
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
        partial_5p,
        partial_3p: !best_end_has_stop,
        total_score: best_end_score,
        pass_used: 2,
    })
}
