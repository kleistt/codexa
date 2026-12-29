use crate::genetic_code::{murphy10, reverse_complement, GeneticCode, Strand, AA_STOP, AA_UNKNOWN};
use crate::io::FastaRecord;
use crate::models::codon_ctmc::DualEvolutionModel;
use std::collections::{HashMap, HashSet};

#[derive(Clone, Debug)]
pub struct OrientedSeq {
    pub id: String,
    pub seq: Vec<u8>,
    pub strand: Strand,
    pub orig_len: usize,
}

/// Per-frame cross-species homology potential and 3rd-position wobble conservation contrast.
#[derive(Clone, Debug)]
pub struct HomologyField {
    /// score[frame][codon_idx] = accumulated cross-species AA homology potential in nats.
    pub score: [Vec<f32>; 3],
    /// wobble[frame][codon_idx] = synonymous/wobble conservation bonus distinguishing CDS from CNE.
    pub wobble: [Vec<f32>; 3],
    /// max_pair_score[frame][codon_idx] = best single-species LG score at this codon.
    pub max_pair: [Vec<f32>; 3],
    /// support[frame][codon_idx] = number of distinct sibling species supporting this codon.
    pub support: [Vec<u16>; 3],
}

impl HomologyField {
    pub fn empty(seq_len: usize) -> Self {
        let l0 = seq_len / 3;
        let l1 = seq_len.saturating_sub(1) / 3;
        let l2 = seq_len.saturating_sub(2) / 3;
        Self {
            score: [vec![0.0; l0], vec![0.0; l1], vec![0.0; l2]],
            wobble: [vec![0.0; l0], vec![0.0; l1], vec![0.0; l2]],
            max_pair: [vec![0.0; l0], vec![0.0; l1], vec![0.0; l2]],
            support: [vec![0; l0], vec![0; l1], vec![0; l2]],
        }
    }
}

#[derive(Clone)]
struct Translated6Frame {
    frames: [Vec<u8>; 3],
    rev_frames: [Vec<u8>; 3],
}

fn translate_3frames(seq: &[u8], gcode: &GeneticCode) -> [Vec<u8>; 3] {
    [
        gcode.translate_seq(seq),
        if seq.len() > 1 {
            gcode.translate_seq(&seq[1..])
        } else {
            Vec::new()
        },
        if seq.len() > 2 {
            gcode.translate_seq(&seq[2..])
        } else {
            Vec::new()
        },
    ]
}

fn encode_exact_kmer(aas: &[u8], k: usize) -> Option<u32> {
    let mut code = 0u32;
    let mut seen_mask = 0u32;
    for &a in &aas[..k] {
        if a >= 20 {
            return None;
        }
        code = code * 20 + a as u32;
        seen_mask |= 1u32 << a;
    }
    let min_distinct = if k >= 5 { 3 } else { 2 };
    if seen_mask.count_ones() < min_distinct {
        return None;
    }
    Some(code)
}

/// Spaced Murphy-10 seed covering offsets [0, 1, 2, 4, 5, 7, 8] (span 9, 7 informative positions).
/// High specificity eliminates random intronic transposon hits in 10 kb genomic loci.
fn encode_murphy_spaced7(aas: &[u8]) -> Option<u32> {
    const OFF: [usize; 7] = [0, 1, 2, 4, 5, 7, 8];
    let mut code = 0u32;
    let mut seen = 0u16;
    for &o in &OFF {
        let a = aas[o];
        if a >= 20 {
            return None;
        }
        let m = murphy10(a);
        code = code * 10 + m as u32;
        seen |= 1u16 << m;
    }
    if seen.count_ones() < 4 {
        return None;
    }
    Some(code)
}

fn orf_integrity_score(frames: &[Vec<u8>; 3], seq: &[u8]) -> f64 {
    let mut best_run = 0usize;
    let mut best_bonus = 0.0f64;
    for r in 0..3 {
        let f = &frames[r];
        let mut run = 0usize;
        for (i, &aa) in f.iter().enumerate() {
            if aa == AA_STOP {
                if run > best_run {
                    best_run = run;
                }
                run = 0;
            } else {
                if run == 0 {
                    let p = r + i * 3;
                    if p + 3 <= seq.len()
                        && GeneticCode::is_canonical_atg(seq[p], seq[p + 1], seq[p + 2])
                    {
                        best_bonus += 2.0;
                    }
                }
                run += 1;
            }
        }
        if run > best_run {
            best_run = run;
        }
    }
    let full_orf_bonus = if seq.len() % 3 == 0 && frames[0].len() >= 10 {
        let internal_stops = frames[0][..frames[0].len() - 1]
            .iter()
            .filter(|&&a| a == AA_STOP)
            .count();
        if internal_stops == 0 {
            let has_start = GeneticCode::is_canonical_atg(seq[0], seq[1], seq[2]);
            let has_stop = *frames[0].last().unwrap_or(&AA_UNKNOWN) == AA_STOP;
            if has_start && has_stop {
                400.0
            } else if has_start || has_stop {
                200.0
            } else {
                80.0
            }
        } else {
            0.0
        }
    } else {
        0.0
    };
    best_run as f64 + full_orf_bonus + best_bonus.min(10.0)
}

/// Checks if all sequences are clean full-span frame-0 ORFs (zero internal stops,
/// optional trailing terminal stop codon, length multiple of 3).
fn all_clean_forward_orfs(records: &[FastaRecord], gcode: &GeneticCode) -> bool {
    if records.is_empty() {
        return false;
    }
    for r in records {
        let len = r.seq.len();
        if len < 30 || len % 3 != 0 {
            return false;
        }
        let n_cod = len / 3;
        let last_stop = gcode.is_stop_bases(r.seq[len - 3], r.seq[len - 2], r.seq[len - 1]);
        let check = if last_stop { n_cod - 1 } else { n_cod };
        for c in 0..check {
            let p = c * 3;
            if gcode.is_stop_bases(r.seq[p], r.seq[p + 1], r.seq[p + 2]) {
                return false;
            }
        }
    }
    true
}

/// Synchronizes input sequences to a common sense strand using exact 5-AA and
/// Murphy-10 spaced 7-AA seeds with max-cut signed graph consensus, protected by
/// a clean-ORF cohort guard and intrinsic ORF strand bias check.
pub fn synchronize_strands(records: &[FastaRecord], gcode: &GeneticCode) -> Vec<OrientedSeq> {
    let n = records.len();
    if n == 0 {
        return Vec::new();
    }

    // Clean-Cohort Strand Guard: never let noisy twilight-zone k-mer hits flip a clean
    // sense-strand CDS cohort to the reverse strand!
    if all_clean_forward_orfs(records, gcode) {
        return records
            .iter()
            .map(|r| OrientedSeq {
                id: r.id.clone(),
                seq: r.seq.clone(),
                strand: Strand::Plus,
                orig_len: r.seq.len(),
            })
            .collect();
    }

    let rev_seqs: Vec<Vec<u8>> = records.iter().map(|r| reverse_complement(&r.seq)).collect();
    let trans: Vec<Translated6Frame> = records
        .iter()
        .enumerate()
        .map(|(i, r)| Translated6Frame {
            frames: translate_3frames(&r.seq, gcode),
            rev_frames: translate_3frames(&rev_seqs[i], gcode),
        })
        .collect();

    let orf_plus: Vec<f64> = (0..n)
        .map(|i| orf_integrity_score(&trans[i].frames, &records[i].seq))
        .collect();
    let orf_minus: Vec<f64> = (0..n)
        .map(|i| orf_integrity_score(&trans[i].rev_frames, &rev_seqs[i]))
        .collect();

    if n == 1 {
        return if orf_minus[0] > orf_plus[0] + 5.0 {
            vec![OrientedSeq {
                id: records[0].id.clone(),
                seq: rev_seqs[0].clone(),
                strand: Strand::Minus,
                orig_len: records[0].seq.len(),
            }]
        } else {
            vec![OrientedSeq {
                id: records[0].id.clone(),
                seq: records[0].seq.clone(),
                strand: Strand::Plus,
                orig_len: records[0].seq.len(),
            }]
        };
    }

    // Index high-specificity forward seeds (exact 5-AA + Murphy-10 spaced 7-AA),
    // dropping intra-sequence repetitive k-mers (count > 2 within a single sequence).
    let mut fwd_k5: HashMap<u32, Vec<u16>> = HashMap::new();
    let mut fwd_m7: HashMap<u32, Vec<u16>> = HashMap::new();
    let mut fwd_k4: HashMap<u32, Vec<u16>> = HashMap::new();
    let use_k4 = records.iter().map(|r| r.seq.len()).max().unwrap_or(0) < 1200;

    for (i, t) in trans.iter().enumerate() {
        let mut cnt5: HashMap<u32, u8> = HashMap::new();
        let mut cntm: HashMap<u32, u8> = HashMap::new();
        let mut cnt4: HashMap<u32, u8> = HashMap::new();
        for f in &t.frames {
            if f.len() >= 5 {
                for w in f.windows(5) {
                    if let Some(c) = encode_exact_kmer(w, 5) {
                        *cnt5.entry(c).or_insert(0) += 1;
                    }
                }
            }
            if f.len() >= 9 {
                for w in f.windows(9) {
                    if let Some(c) = encode_murphy_spaced7(w) {
                        *cntm.entry(c).or_insert(0) += 1;
                    }
                }
            }
            if use_k4 && f.len() >= 4 {
                for w in f.windows(4) {
                    if let Some(c) = encode_exact_kmer(w, 4) {
                        *cnt4.entry(c).or_insert(0) += 1;
                    }
                }
            }
        }
        for (c, cnt) in cnt5 {
            if cnt <= 2 {
                let e = fwd_k5.entry(c).or_default();
                if e.len() < 40 {
                    e.push(i as u16);
                }
            }
        }
        for (c, cnt) in cntm {
            if cnt <= 2 {
                let e = fwd_m7.entry(c).or_default();
                if e.len() < 40 {
                    e.push(i as u16);
                }
            }
        }
        if use_k4 {
            for (c, cnt) in cnt4 {
                if cnt <= 2 {
                    let e = fwd_k4.entry(c).or_default();
                    if e.len() < 40 {
                        e.push(i as u16);
                    }
                }
            }
        }
    }

    let score_frames = |frames: &[Vec<u8>; 3], out: &mut [f64]| {
        let mut seen5 = HashSet::new();
        let mut seenm = HashSet::new();
        let mut seen4 = HashSet::new();
        for f in frames {
            if f.len() >= 5 {
                for w in f.windows(5) {
                    if let Some(c) = encode_exact_kmer(w, 5) {
                        if seen5.insert(c) {
                            if let Some(list) = fwd_k5.get(&c) {
                                for &j in list {
                                    out[j as usize] += 4.0;
                                }
                            }
                        }
                    }
                }
            }
            if f.len() >= 9 {
                for w in f.windows(9) {
                    if let Some(c) = encode_murphy_spaced7(w) {
                        if seenm.insert(c) {
                            if let Some(list) = fwd_m7.get(&c) {
                                for &j in list {
                                    out[j as usize] += 2.6;
                                }
                            }
                        }
                    }
                }
            }
            if use_k4 && f.len() >= 4 {
                for w in f.windows(4) {
                    if let Some(c) = encode_exact_kmer(w, 4) {
                        if seen4.insert(c) {
                            if let Some(list) = fwd_k4.get(&c) {
                                for &j in list {
                                    out[j as usize] += 1.4;
                                }
                            }
                        }
                    }
                }
            }
        }
    };

    // Signed weight matrix W[i][j] = (same-strand hits) - (opposite-strand hits)
    let mut w_mat = vec![0.0f64; n * n];
    for (i, t) in trans.iter().enumerate() {
        let mut same = vec![0.0f64; n];
        let mut opp = vec![0.0f64; n];
        score_frames(&t.frames, &mut same);
        score_frames(&t.rev_frames, &mut opp);
        for j in 0..n {
            if i == j {
                continue;
            }
            let diff = same[j] - opp[j];
            w_mat[i * n + j] += 0.5 * diff;
            w_mat[j * n + i] += 0.5 * diff;
        }
    }

    // Greedy max-cut sign initialization starting from highest-degree node
    let mut strength = vec![0.0f64; n];
    for i in 0..n {
        for j in 0..n {
            if i != j {
                strength[i] += w_mat[i * n + j].abs();
            }
        }
    }
    let anchor = (0..n)
        .max_by(|&a, &b| strength[a].partial_cmp(&strength[b]).unwrap())
        .unwrap_or(0);

    let mut sign = vec![0i8; n];
    sign[anchor] = 1;
    for _step in 1..n {
        let mut best_u = None;
        let mut best_abs = -1.0f64;
        let mut best_sum = 0.0f64;
        for u in 0..n {
            if sign[u] != 0 {
                continue;
            }
            let mut s = 0.0f64;
            for v in 0..n {
                if sign[v] != 0 {
                    s += sign[v] as f64 * w_mat[u * n + v];
                }
            }
            if s.abs() > best_abs {
                best_abs = s.abs();
                best_u = Some(u);
                best_sum = s;
            }
        }
        if let Some(u) = best_u {
            sign[u] = if best_sum >= 0.0 { 1 } else { -1 };
        }
    }

    // Local refinement rounds maximizing sum_{i<j} s_i s_j W_ij
    for _iter in 0..12 {
        let mut flipped = false;
        for u in 0..n {
            let mut s = 0.0f64;
            for v in 0..n {
                if u != v {
                    s += sign[v] as f64 * w_mat[u * n + v];
                }
            }
            if (sign[u] as f64) * s < -1e-6 {
                sign[u] = -sign[u];
                flipped = true;
            }
        }
        if !flipped {
            break;
        }
    }

    // Global orientation resolution: pick sense (+1 vs flip-all -1) with stronger ORF integrity
    let mut sum_plus = 0.0f64;
    let mut sum_minus = 0.0f64;
    for i in 0..n {
        if sign[i] >= 0 {
            sum_plus += orf_plus[i];
            sum_minus += orf_minus[i];
        } else {
            sum_plus += orf_minus[i];
            sum_minus += orf_plus[i];
        }
    }
    if sum_minus > sum_plus + 12.0 {
        for s in &mut sign {
            *s = -*s;
        }
    }

    // Final per-sequence intrinsic ORF strand-bias guard:
    // if + strand has vastly superior ORF integrity, only flip to '-' if cross-sequence
    // signed support strongly favors '-' (< -12.0).
    (0..n)
        .map(|i| {
            let mut support_signed = 0.0f64;
            for j in 0..n {
                if i != j {
                    support_signed += sign[j] as f64 * w_mat[i * n + j];
                }
            }
            let is_minus = if strength[i] < 1.0 {
                orf_minus[i] > orf_plus[i] + 5.0
            } else if orf_plus[i] > orf_minus[i] + 40.0 && sign[i] < 0 {
                // Only flip despite strong '+' ORF if opposite-strand support is decisive (> 12.0)
                support_signed < -12.0
            } else {
                sign[i] < 0
            };
            if is_minus {
                OrientedSeq {
                    id: records[i].id.clone(),
                    seq: rev_seqs[i].clone(),
                    strand: Strand::Minus,
                    orig_len: records[i].seq.len(),
                }
            } else {
                OrientedSeq {
                    id: records[i].id.clone(),
                    seq: records[i].seq.clone(),
                    strand: Strand::Plus,
                    orig_len: records[i].seq.len(),
                }
            }
        })
        .collect()
}

#[derive(Clone, Copy)]
struct HspBlock {
    rm: u8,
    rn: u8,
    start_m: usize,
    end_m: usize,
    start_o: usize,
    end_o: usize,
    total_score: f32,
    coding_mult: f32,
}

impl HspBlock {
    #[inline]
    fn start_bp_m(&self) -> usize {
        self.rm as usize + 3 * self.start_m
    }
    #[inline]
    fn end_bp_m(&self) -> usize {
        self.rm as usize + 3 * self.end_m
    }
    #[inline]
    fn start_bp_o(&self) -> usize {
        self.rn as usize + 3 * self.start_o
    }
    #[inline]
    fn end_bp_o(&self) -> usize {
        self.rn as usize + 3 * self.end_o
    }
}

/// Runs O(B^2) collinear chaining DP on candidate HSP blocks between genome m and sibling o,
/// returning indices of blocks belonging to the single highest-scoring collinear chain.
fn chain_collinear_hsps(blocks: &mut [HspBlock]) -> Vec<usize> {
    if blocks.is_empty() {
        return Vec::new();
    }
    blocks.sort_unstable_by_key(|b| (b.start_bp_m(), b.start_bp_o()));
    let nb = blocks.len();
    let mut dp = vec![0.0f32; nb];
    let mut prev = vec![usize::MAX; nb];
    let mut best_idx = 0usize;
    let mut best_sc = f32::NEG_INFINITY;

    for b in 0..nb {
        let mut sc = blocks[b].total_score;
        let mut bp = usize::MAX;
        let s_bm = blocks[b].start_bp_m();
        let s_bo = blocks[b].start_bp_o();
        for a in 0..b {
            if blocks[a].end_bp_m() <= s_bm + 9 && blocks[a].end_bp_o() <= s_bo + 9 {
                let cand = dp[a] + blocks[b].total_score - 3.0;
                if cand > sc {
                    sc = cand;
                    bp = a;
                }
            }
        }
        dp[b] = sc;
        prev[b] = bp;
        if sc > best_sc {
            best_sc = sc;
            best_idx = b;
        }
    }

    let mut chain = Vec::new();
    let mut cur = best_idx;
    while cur != usize::MAX {
        chain.push(cur);
        cur = prev[cur];
    }
    chain.reverse();
    chain
}

/// Builds per-sequence, per-frame Homology Potential Fields H_m(p, r) and 3rd-position
/// wobble conservation contrast using high-specificity repeat-filtered seeds, trimmed
/// X-drop HSPs, collinear chaining, identical-DNA Cys/Trp de-biasing, and 3-frame competition.
pub fn build_homology_field(
    seqs: &[OrientedSeq],
    gcode: &GeneticCode,
    model: &DualEvolutionModel,
) -> Vec<HomologyField> {
    let n = seqs.len();
    let trans: Vec<[Vec<u8>; 3]> = seqs
        .iter()
        .map(|s| translate_3frames(&s.seq, gcode))
        .collect();

    let use_k4 = seqs.iter().map(|s| s.seq.len()).max().unwrap_or(0) < 1200;

    // Index exact 5-AA, Murphy-10 spaced 7-AA, (and 4-AA for short loci < 1200 bp),
    // filtering out any k-mer occurring > 2 times within the same sequence (repeats/SINEs).
    let mut idx_k5: HashMap<u32, Vec<(u16, u8, u32)>> = HashMap::new();
    let mut idx_m7: HashMap<u32, Vec<(u16, u8, u32)>> = HashMap::new();
    let mut idx_k4: HashMap<u32, Vec<(u16, u8, u32)>> = HashMap::new();

    for (m, frames) in trans.iter().enumerate() {
        let mut loc5: HashMap<u32, Vec<(u8, u32)>> = HashMap::new();
        let mut locm: HashMap<u32, Vec<(u8, u32)>> = HashMap::new();
        let mut loc4: HashMap<u32, Vec<(u8, u32)>> = HashMap::new();
        for r in 0..3u8 {
            let f = &frames[r as usize];
            if f.len() >= 5 {
                for (c, w) in f.windows(5).enumerate() {
                    if let Some(code) = encode_exact_kmer(w, 5) {
                        loc5.entry(code).or_default().push((r, c as u32));
                    }
                }
            }
            if f.len() >= 9 {
                for (c, w) in f.windows(9).enumerate() {
                    if let Some(code) = encode_murphy_spaced7(w) {
                        locm.entry(code).or_default().push((r, c as u32));
                    }
                }
            }
            if use_k4 && f.len() >= 4 {
                for (c, w) in f.windows(4).enumerate() {
                    if let Some(code) = encode_exact_kmer(w, 4) {
                        loc4.entry(code).or_default().push((r, c as u32));
                    }
                }
            }
        }
        for (code, occ) in loc5 {
            if occ.len() <= 2 {
                let e = idx_k5.entry(code).or_default();
                if e.len() < 80 {
                    for (r, c) in occ {
                        e.push((m as u16, r, c));
                    }
                }
            }
        }
        for (code, occ) in locm {
            if occ.len() <= 2 {
                let e = idx_m7.entry(code).or_default();
                if e.len() < 80 {
                    for (r, c) in occ {
                        e.push((m as u16, r, c));
                    }
                }
            }
        }
        if use_k4 {
            for (code, occ) in loc4 {
                if occ.len() <= 2 {
                    let e = idx_k4.entry(code).or_default();
                    if e.len() < 80 {
                        for (r, c) in occ {
                            e.push((m as u16, r, c));
                        }
                    }
                }
            }
        }
    }

    let mut pair_hits: Vec<Vec<(u16, u8, u32, u8, u32)>> = vec![Vec::new(); n];
    for list in idx_k5.values().chain(idx_m7.values()).chain(idx_k4.values()) {
        if list.len() < 2 || list.len() > 64 {
            continue;
        }
        for i in 0..list.len() {
            let (m, rm, cm) = list[i];
            for j in (i + 1)..list.len() {
                let (o, ro, co) = list[j];
                if m == o {
                    continue;
                }
                pair_hits[m as usize].push((o, rm, cm, ro, co));
                pair_hits[o as usize].push((m, ro, co, rm, cm));
            }
        }
    }

    let smat = &model.seed_matrix;
    let x_drop = 8.0f32;
    let min_seg_len = 6usize;

    let mut fields: Vec<HomologyField> = seqs
        .iter()
        .map(|s| HomologyField::empty(s.seq.len()))
        .collect();

    for m in 0..n {
        let hits = &mut pair_hits[m];
        if hits.is_empty() {
            continue;
        }
        hits.sort_unstable_by_key(|&(o, rm, cm, rn, cn)| {
            let diag = cn as i64 - cm as i64;
            (o, rm, rn, diag, cm)
        });

        let seq_m = &seqs[m].seq;
        let len0 = fields[m].score[0].len();
        let len1 = fields[m].score[1].len();
        let len2 = fields[m].score[2].len();
        let mut best_for_sib: [Vec<f32>; 3] = [
            vec![0.0f32; len0],
            vec![0.0f32; len1],
            vec![0.0f32; len2],
        ];
        let mut wob_for_sib: [Vec<f32>; 3] = [
            vec![0.0f32; len0],
            vec![0.0f32; len1],
            vec![0.0f32; len2],
        ];
        let mut touched: [Vec<usize>; 3] = [Vec::new(), Vec::new(), Vec::new()];

        let mut w_score: [Vec<f32>; 3] = [
            vec![0.0f32; len0],
            vec![0.0f32; len1],
            vec![0.0f32; len2],
        ];
        let mut w_wobble: [Vec<f32>; 3] = [
            vec![0.0f32; len0],
            vec![0.0f32; len1],
            vec![0.0f32; len2],
        ];
        let mut w_sup: [Vec<f32>; 3] = [
            vec![0.0f32; len0],
            vec![0.0f32; len1],
            vec![0.0f32; len2],
        ];
        let mut total_cohort_w = 0.0f32;

        let deposit_chain = |sib_o: usize,
                             blocks: &mut Vec<HspBlock>,
                             fields_m: &mut HomologyField,
                             best_s: &mut [Vec<f32>; 3],
                             wob_s: &mut [Vec<f32>; 3],
                             touched_s: &mut [Vec<usize>; 3],
                             w_sc_acc: &mut [Vec<f32>; 3],
                             w_wb_acc: &mut [Vec<f32>; 3],
                             w_sp_acc: &mut [Vec<f32>; 3],
                             cohort_w_acc: &mut f32| {
            if blocks.is_empty() {
                return;
            }
            let chain_idxs = chain_collinear_hsps(blocks);
            let seq_o = &seqs[sib_o].seq;

            let mut pair_nt_tot = 0usize;
            let mut pair_nt_diff = 0usize;
            let mut block_stats: Vec<(usize, f32)> = Vec::with_capacity(chain_idxs.len());

            for &bi in &chain_idxs {
                let blk = blocks[bi];
                let rm_u = blk.rm as usize;
                let rn_u = blk.rn as usize;
                let seg_len = blk.end_m - blk.start_m;

                for d in 0..seg_len {
                    let p_cm = blk.start_m + d;
                    let p_cn = blk.start_o + d;
                    let pm = rm_u + p_cm * 3;
                    let po = rn_u + p_cn * 3;
                    if pm + 3 <= seq_m.len() && po + 3 <= seq_o.len() {
                        pair_nt_tot += 3;
                        if seq_m[pm] != seq_o[po] {
                            pair_nt_diff += 1;
                        }
                        if seq_m[pm + 1] != seq_o[po + 1] {
                            pair_nt_diff += 1;
                        }
                        if seq_m[pm + 2] != seq_o[po + 2] {
                            pair_nt_diff += 1;
                        }
                    }
                }
                block_stats.push((bi, blk.coding_mult));
            }

            let nt_diff_rate = if pair_nt_tot > 0 {
                pair_nt_diff as f32 / pair_nt_tot as f32
            } else {
                0.0
            };
            let pair_w = (0.20 + 6.0 * nt_diff_rate).clamp(0.20, 1.50);
            *cohort_w_acc += pair_w;

            for (bi, coding_mult) in block_stats {
                let blk = blocks[bi];
                let rm_u = blk.rm as usize;
                let rn_u = blk.rn as usize;
                let fm = &trans[m][rm_u];
                let fo = &trans[sib_o][rn_u];
                let diag_bonus = (blk.total_score * 0.04).clamp(0.20, 1.8);
                let seg_len = blk.end_m - blk.start_m;

                for d in 0..seg_len {
                    let p_cm = blk.start_m + d;
                    let p_cn = blk.start_o + d;
                    let am = fm[p_cm];
                    let ao = fo[p_cn];
                    let pm = rm_u + p_cm * 3;
                    let po = rn_u + p_cn * 3;

                    let identical_codon = pm + 3 <= seq_m.len()
                        && po + 3 <= seq_o.len()
                        && seq_m[pm] == seq_o[po]
                        && seq_m[pm + 1] == seq_o[po + 1]
                        && seq_m[pm + 2] == seq_o[po + 2];

                    let (raw_pos_sc, wob) = if identical_codon && am < 20 {
                        // Composition-neutral identical-codon score (neither penalizes H/C nor inflates W/C)
                        (2.00 + diag_bonus, 0.20f32)
                    } else {
                        let raw = smat[am as usize][ao as usize].min(2.6);
                        let sc = if raw >= 0.0 {
                            raw + diag_bonus
                        } else {
                            (raw + 0.25 * diag_bonus).max(0.0)
                        };
                        let w = if am < 20 && am == ao { 0.75f32 } else { 0.0f32 };
                        (sc, w)
                    };
                    let pos_sc = raw_pos_sc * coding_mult;

                    if best_s[rm_u][p_cm] == 0.0 && pos_sc > 0.0 {
                        touched_s[rm_u].push(p_cm);
                    }
                    if pos_sc > best_s[rm_u][p_cm] {
                        best_s[rm_u][p_cm] = pos_sc;
                    }
                    if wob > wob_s[rm_u][p_cm] {
                        wob_s[rm_u][p_cm] = wob;
                    }
                }
            }
            blocks.clear();

            for r in 0..3 {
                for &c in &touched_s[r] {
                    let v = best_s[r][c];
                    let w = wob_s[r][c];
                    if v > 0.0 {
                        w_sc_acc[r][c] += v * pair_w;
                        w_wb_acc[r][c] += w * pair_w;
                        w_sp_acc[r][c] += pair_w;
                        if v > fields_m.max_pair[r][c] {
                            fields_m.max_pair[r][c] = v;
                        }
                        fields_m.support[r][c] += 1;
                    }
                    best_s[r][c] = 0.0;
                    wob_s[r][c] = 0.0;
                }
                touched_s[r].clear();
            }
        };

        let mut prev_other = u16::MAX;
        let mut last_rm = u8::MAX;
        let mut last_rn = u8::MAX;
        let mut last_diag = i64::MIN;
        let mut last_end_cm = 0usize;
        let mut sib_blocks: Vec<HspBlock> = Vec::new();

        for &(o, rm, cm, rn, cn) in hits.iter() {
            if o != prev_other {
                if prev_other != u16::MAX {
                    deposit_chain(
                        prev_other as usize,
                        &mut sib_blocks,
                        &mut fields[m],
                        &mut best_for_sib,
                        &mut wob_for_sib,
                        &mut touched,
                        &mut w_score,
                        &mut w_wobble,
                        &mut w_sup,
                        &mut total_cohort_w,
                    );
                }
                prev_other = o;
                last_rm = u8::MAX;
                last_rn = u8::MAX;
                last_diag = i64::MIN;
                last_end_cm = 0;
            }
            let diag = cn as i64 - cm as i64;
            if rm == last_rm && rn == last_rn && diag == last_diag && (cm as usize) < last_end_cm {
                continue;
            }

            let fm = &trans[m][rm as usize];
            let fo = &trans[o as usize][rn as usize];
            let cm_u = cm as usize;
            let cn_u = cn as usize;
            if cm_u >= fm.len() || cn_u >= fo.len() {
                continue;
            }

            // Extend right with X-drop
            let mut cur = 0.0f32;
            let mut best_r = 0.0f32;
            let mut best_r_len = 0usize;
            let max_r = (fm.len() - cm_u).min(fo.len() - cn_u);
            for d in 0..max_r {
                let am = fm[cm_u + d];
                let ao = fo[cn_u + d];
                if am == AA_STOP || ao == AA_STOP {
                    break;
                }
                cur += smat[am as usize][ao as usize];
                if cur > best_r {
                    best_r = cur;
                    best_r_len = d + 1;
                } else if best_r - cur > x_drop {
                    break;
                }
            }

            // Extend left with X-drop
            cur = 0.0f32;
            let mut best_l = 0.0f32;
            let mut best_l_len = 0usize;
            let max_l = cm_u.min(cn_u);
            for d in 1..=max_l {
                let am = fm[cm_u - d];
                let ao = fo[cn_u - d];
                if am == AA_STOP || ao == AA_STOP {
                    break;
                }
                cur += smat[am as usize][ao as usize];
                if cur > best_l {
                    best_l = cur;
                    best_l_len = d;
                } else if best_l - cur > x_drop {
                    break;
                }
            }

            let mut start_m = cm_u - best_l_len;
            let mut end_m = cm_u + best_r_len;
            let mut start_o = cn_u - best_l_len;
            let mut end_o = cn_u + best_r_len;

            // Trim left/right ends until terminal 3 codons have positive sum (> 0.5 nats)
            while end_m - start_m >= 6 {
                let s3: f32 = (0..3)
                    .map(|k| smat[fm[start_m + k] as usize][fo[start_o + k] as usize])
                    .sum();
                if s3 > 0.5 {
                    break;
                }
                start_m += 1;
                start_o += 1;
            }
            while end_m - start_m >= 6 {
                let s3: f32 = (1..=3)
                    .map(|k| smat[fm[end_m - k] as usize][fo[end_o - k] as usize])
                    .sum();
                if s3 > 0.5 {
                    break;
                }
                end_m -= 1;
                end_o -= 1;
            }

            let seg_len = end_m - start_m;
            let seq_o = &seqs[o as usize].seq;
            let rm_u = rm as usize;
            let rn_u = rn as usize;

            let mut raw_sum = 0.0f32;
            let mut d1 = 0usize;
            let mut d2 = 0usize;
            let mut d3 = 0usize;
            let mut aa_same = 0usize;
            for k in 0..seg_len {
                let p_cm = start_m + k;
                let p_cn = start_o + k;
                let am = fm[p_cm];
                let ao = fo[p_cn];
                if am < 20 && am == ao {
                    aa_same += 1;
                }
                let pm = rm_u + p_cm * 3;
                let po = rn_u + p_cn * 3;
                let identical_codon = pm + 3 <= seq_m.len()
                    && po + 3 <= seq_o.len()
                    && seq_m[pm] == seq_o[po]
                    && seq_m[pm + 1] == seq_o[po + 1]
                    && seq_m[pm + 2] == seq_o[po + 2];
                if identical_codon && am < 20 {
                    raw_sum += 2.00;
                } else {
                    raw_sum += smat[am as usize][ao as usize].min(2.6);
                }
                if pm + 3 <= seq_m.len() && po + 3 <= seq_o.len() {
                    if seq_m[pm] != seq_o[po] {
                        d1 += 1;
                    }
                    if seq_m[pm + 1] != seq_o[po + 1] {
                        d2 += 1;
                    }
                    if seq_m[pm + 2] != seq_o[po + 2] {
                        d3 += 1;
                    }
                }
            }
            let d_tot = d1 + d2 + d3;
            let coding_mult = if d_tot >= 10 {
                let f3 = d3 as f32 / d_tot as f32;
                let aa_id = aa_same as f32 / seg_len.max(1) as f32;
                if f3 >= 0.45 {
                    1.30
                } else if f3 < 0.25 && aa_id > 0.50 {
                    0.25
                } else if f3 < 0.33 && aa_id > 0.68 {
                    0.48
                } else {
                    1.0
                }
            } else {
                1.0
            };
            let block_score = raw_sum * coding_mult;

            last_rm = rm;
            last_rn = rn;
            last_diag = diag;
            last_end_cm = end_m;

            if raw_sum < 13.5 || seg_len < min_seg_len {
                continue;
            }

            sib_blocks.push(HspBlock {
                rm,
                rn,
                start_m,
                end_m,
                start_o,
                end_o,
                total_score: block_score,
                coding_mult,
            });
        }
        if prev_other != u16::MAX {
            deposit_chain(
                prev_other as usize,
                &mut sib_blocks,
                &mut fields[m],
                &mut best_for_sib,
                &mut wob_for_sib,
                &mut touched,
                &mut w_score,
                &mut w_wobble,
                &mut w_sup,
                &mut total_cohort_w,
            );
        }

        // Concave Cohort-Consensus Normalization:
        // a block conserved in only 1 close pair (e.g. Cow vs Pig intronic CNE) gets sharply
        // downweighted by cov^0.75, while universal exons conserved across all species stay strong!
        let cohort_denom = if total_cohort_w > 0.0 {
            total_cohort_w
        } else {
            (n.saturating_sub(1)).max(1) as f32
        };
        for r in 0..3 {
            for c in 0..fields[m].score[r].len() {
                let ws = w_sup[r][c];
                if ws > 0.0 {
                    let mean_hit = w_score[r][c] / ws;
                    let cov = (ws / cohort_denom).clamp(0.0, 1.0);
                    fields[m].score[r][c] = (mean_hit * cov.powf(0.75)).clamp(0.0, 9.0);
                    fields[m].wobble[r][c] = (w_wobble[r][c] / ws).clamp(0.0, 0.85);
                }
            }
        }
    }

    fields
}
