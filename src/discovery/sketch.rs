use std::collections::{BTreeMap, BTreeSet};

use rayon::prelude::*;

use crate::discovery::coding_contrast::CodingContrastEngine;
use crate::genetic_code::{
    murphy10, reverse_complement, GeneticCode, Strand, AA_STOP, AA_UNKNOWN, NUM_AA,
};
use crate::io::FastaRecord;
use crate::models::codon_ctmc::DualEvolutionModel;
use crate::models::signals::CodingPotential;

/// Standard BLOSUM62 integer substitution matrix in canonical `ARNDCQEGHILKMFPSTWYV` order
/// (used for Tier-S3 3-mer high-scoring neighborhood seed construction).
const BLOSUM62: [[i8; NUM_AA]; NUM_AA] = [
    [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0],   // A
    [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3],  // R
    [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3],      // N
    [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3], // D
    [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1], // C
    [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2],     // Q
    [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2],    // E
    [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3], // G
    [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3],  // H
    [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3], // I
    [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1], // L
    [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2],  // K
    [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1],  // M
    [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1],  // F
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2], // P
    [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2],     // S
    [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0], // T
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3], // W
    [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1], // Y
    [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4],  // V
];

#[derive(Clone, Debug)]
pub struct OrientedSeq {
    pub id: String,
    pub seq: Vec<u8>,
    pub strand: Strand,
    pub orig_len: usize,
}

/// Per-frame dual-signed cross-species coding-homology potential, wobble contrast,
/// conserved stop/start/intron anchors, and optional Stage-2.0 orthology locus window.
#[derive(Clone, Debug)]
pub struct HomologyField {
    /// score[frame][codon_idx] = accumulated cross-species coding contrast potential in nats
    /// (positive for coding exons, negative in [-1.5, -0.3] for gated conserved UTRs).
    pub score: [Vec<f32>; 3],
    /// wobble[frame][codon_idx] = synonymous/wobble conservation bonus distinguishing CDS from CNE.
    pub wobble: [Vec<f32>; 3],
    /// max_pair[frame][codon_idx] = best single-species score at this codon.
    pub max_pair: [Vec<f32>; 3],
    /// support[frame][codon_idx] = number of distinct sibling species supporting this codon.
    pub support: [Vec<u16>; 3],
    /// stop_cons[g] = clade-weighted fraction of siblings with a conserved aligned in-frame stop at `g`.
    pub stop_cons: Vec<f32>,
    /// start_cons[g] = clade-weighted fraction of siblings with a conserved aligned start codon at `g`.
    pub start_cons: Vec<f32>,
    /// intron_donor_cons[g] = fraction of siblings sharing a homologous intron donor near `g`.
    pub intron_donor_cons: Vec<f32>,
    /// Optional half-open `[start, end)` orthologous locus mask from Stage 2.0 RBH/synteny partitioning.
    pub active_locus: Option<(usize, usize)>,
    /// Median estimated pairwise codon divergence `t_hat` for this sequence against its cohort partners.
    pub mean_pair_t: f64,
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
            stop_cons: vec![0.0; seq_len + 1],
            start_cons: vec![0.0; seq_len + 1],
            intron_donor_cons: vec![0.0; seq_len + 1],
            active_locus: None,
            mean_pair_t: 0.45,
        }
    }

    /// Returns a copy of this homology field masked strictly to `[start, end)` (used for
    /// single-gene paralog/operon isolation and `--multi-gene` cluster extraction).
    pub fn masked_to_locus(&self, start: usize, end: usize) -> Self {
        let mut out = self.clone();
        let seq_len = self.stop_cons.len().saturating_sub(1);
        let s = start.min(seq_len);
        let e = end.min(seq_len).max(s);
        for r in 0..3 {
            let n_cod = out.score[r].len();
            for c in 0..n_cod {
                let p = r + c * 3;
                if p < s || p + 3 > e {
                    out.score[r][c] = 0.0;
                    out.wobble[r][c] = 0.0;
                    out.max_pair[r][c] = 0.0;
                    out.support[r][c] = 0;
                }
            }
        }
        for p in 0..out.stop_cons.len() {
            if p < s || p > e {
                out.stop_cons[p] = 0.0;
                out.start_cons[p] = 0.0;
                out.intron_donor_cons[p] = 0.0;
            }
        }
        out.active_locus = Some((s, e));
        out
    }
}

/// Candidate coding island identified by Stage 2.0 chaining on a single genome.
#[derive(Clone, Debug)]
pub struct CandidateLocus {
    pub seq_idx: usize,
    pub locus_id: usize,
    pub start: usize,
    pub end: usize,
    /// Optional dominant reading frame in non-splicing modes (preserves overlapping ATGA/viral frames).
    pub frame_cluster: Option<u8>,
    pub total_weight: f64,
}

/// An N-partite orthologous gene cluster selected by Stage 2.0 RBH + synteny assignment.
#[derive(Clone, Debug)]
pub struct OrthologCluster {
    /// Per-sequence half-open padded locus window `Option<(start, end)>` in canonical sequence order.
    pub locus_windows: Vec<Option<(usize, usize)>>,
    pub coverage: usize,
    pub mean_score: f64,
}

/// Output of Stage 2.0–2.3 comparative seeding, chaining, locus partitioning, and contrast scoring.
#[derive(Clone, Debug)]
pub struct Stage2FieldResult {
    pub fields: Vec<HomologyField>,
    pub clusters: Vec<OrthologCluster>,
}

/// Computes the deterministic canonical sequence permutation (`Patch U4`):
/// sorts indices by `(seq_id, min(seq_bytes, revcomp(seq_bytes)), original_index)`.
pub fn canonical_order(records: &[FastaRecord]) -> Vec<usize> {
    let keys: Vec<(&str, Vec<u8>)> = records
        .iter()
        .map(|r| {
            let rc = reverse_complement(&r.seq);
            let min_s = if r.seq <= rc { r.seq.clone() } else { rc };
            (r.id.as_str(), min_s)
        })
        .collect();
    let mut order: Vec<usize> = (0..records.len()).collect();
    order.sort_by(|&a, &b| {
        keys[a]
            .0
            .cmp(keys[b].0)
            .then_with(|| keys[a].1.cmp(&keys[b].1))
            .then_with(|| a.cmp(&b))
    });
    order
}

/// SEG-style normalized Shannon entropy weight in `[0.05, 1.0]` over an amino-acid window
/// (`spec_03` §3.2): suppresses homopolymers/low-complexity tracts while preserving high-entropy
/// tandem domains such as C2H2 zinc fingers.
#[inline]
pub fn seg_entropy_weight(window: &[u8]) -> f32 {
    let mut counts = [0u16; NUM_AA];
    let mut valid = 0usize;
    for &a in window {
        if (a as usize) < NUM_AA {
            counts[a as usize] += 1;
            valid += 1;
        }
    }
    if valid <= 1 {
        return 0.05;
    }
    let vf = valid as f32;
    let mut h = 0.0f32;
    for &c in &counts {
        if c > 0 {
            let p = c as f32 / vf;
            h -= p * p.ln();
        }
    }
    let norm_h = h / vf.ln().max(1e-6);
    if norm_h <= 0.35 {
        0.05
    } else if norm_h >= 0.70 {
        1.0
    } else {
        0.05 + 0.95 * (norm_h - 0.35) / 0.35
    }
}

/// Soft intra-sequence repeat weight `1 / sqrt(1 + 0.5 * max(0, count - 1))` (`spec_03` §3.2).
/// Retains 12-copy C2H2 zinc fingers (`~0.392`) while downweighting tandem/satellite noise.
#[inline]
pub fn soft_repeat_weight(count_in_seq: usize) -> f32 {
    let excess = count_in_seq.saturating_sub(1) as f32;
    1.0 / (1.0 + 0.5 * excess).sqrt()
}

/// Safety cap for per-sequence seed posting count (`[16, 64]`, protecting runtime on megabase satellites).
#[inline]
fn posting_cap(seq_len: usize) -> usize {
    (seq_len / 500).clamp(16, 64)
}

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e3779b97f4a7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

/// Deterministic bottom-k MinHash sketch (`k = 64`) over Murphy-10 5-mers across all 3 frames.
fn compute_minhash_sketch(frames: &[Vec<u8>; 3], k_bottom: usize) -> Vec<u64> {
    let mut hashes: Vec<u64> = Vec::new();
    for f in frames {
        if f.len() < 5 {
            continue;
        }
        for w in f.windows(5) {
            let mut code = 0u64;
            let mut ok = true;
            let mut mask = 0u16;
            for &a in w {
                if a >= 20 {
                    ok = false;
                    break;
                }
                let m = murphy10(a);
                code = code * 10 + m as u64;
                mask |= 1u16 << m;
            }
            if ok && mask.count_ones() >= 3 {
                hashes.push(splitmix64(code ^ 0x517cc1b727220a95));
            }
        }
    }
    hashes.sort_unstable();
    hashes.dedup();
    hashes.truncate(k_bottom);
    hashes
}

fn minhash_jaccard(a: &[u64], b: &[u64], k_bottom: usize) -> f64 {
    if a.is_empty() || b.is_empty() {
        return 0.0;
    }
    let mut i = 0usize;
    let mut j = 0usize;
    let mut inter = 0usize;
    let mut uni = 0usize;
    while uni < k_bottom && (i < a.len() || j < b.len()) {
        if i < a.len() && (j >= b.len() || a[i] < b[j]) {
            i += 1;
            uni += 1;
        } else if j < b.len() && (i >= a.len() || b[j] < a[i]) {
            j += 1;
            uni += 1;
        } else {
            inter += 1;
            uni += 1;
            i += 1;
            j += 1;
        }
    }
    if uni == 0 {
        0.0
    } else {
        inter as f64 / uni as f64
    }
}

/// Selects deterministic undirected partner pairs for seeding & homology contrast:
/// - `N <= 20`: complete graph `N*(N-1)/2` pairs.
/// - `N > 20`: deterministic bottom-64 Murphy-10 MinHash stratified partner selection
///   (up to `K_disc = 12` diverse neighbors per sequence: 6 nearest + 6 intermediate-divergence).
pub fn select_partner_pairs(trans: &[[Vec<u8>; 3]]) -> Vec<(usize, usize)> {
    let n = trans.len();
    if n < 2 {
        return Vec::new();
    }
    if n <= 20 {
        let mut pairs = Vec::with_capacity(n * (n - 1) / 2);
        for i in 0..n {
            for j in (i + 1)..n {
                pairs.push((i, j));
            }
        }
        return pairs;
    }

    const K_BOTTOM: usize = 64;
    const K_NEAR: usize = 6;
    const K_MID: usize = 6;
    let sketches: Vec<Vec<u64>> = trans
        .par_iter()
        .map(|f| compute_minhash_sketch(f, K_BOTTOM))
        .collect();

    let per_seq_edges: Vec<Vec<(usize, usize)>> = (0..n)
        .into_par_iter()
        .map(|i| {
            let mut sims: Vec<(f64, usize)> = Vec::with_capacity(n - 1);
            for j in 0..n {
                if i != j {
                    let jac = minhash_jaccard(&sketches[i], &sketches[j], K_BOTTOM);
                    sims.push((jac, j));
                }
            }
            sims.sort_by(|a, b| b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1)));

            let mut chosen: Vec<usize> = Vec::with_capacity(K_NEAR + K_MID);
            for &(_, j) in sims.iter().take(K_NEAR) {
                chosen.push(j);
            }
            let rem = &sims[K_NEAR.min(sims.len())..];
            let mid_cands: Vec<usize> = rem
                .iter()
                .filter(|&&(jac, _)| (0.06..=0.48).contains(&jac))
                .map(|&(_, j)| j)
                .collect();
            if mid_cands.len() >= K_MID {
                let step = mid_cands.len() as f64 / K_MID as f64;
                for m in 0..K_MID {
                    let idx = ((m as f64 * step) as usize).min(mid_cands.len() - 1);
                    chosen.push(mid_cands[idx]);
                }
            } else {
                for &j in &mid_cands {
                    chosen.push(j);
                }
                let need = K_MID.saturating_sub(mid_cands.len());
                if need > 0 && !rem.is_empty() {
                    let step = (rem.len() as f64 / need as f64).max(1.0);
                    for m in 0..need {
                        let idx = ((m as f64 * step) as usize).min(rem.len() - 1);
                        let j = rem[idx].1;
                        if !chosen.contains(&j) {
                            chosen.push(j);
                        }
                    }
                }
            }
            chosen
                .into_iter()
                .map(|j| if i < j { (i, j) } else { (j, i) })
                .collect()
        })
        .collect();

    let mut set: BTreeSet<(usize, usize)> = BTreeSet::new();
    for edges in per_seq_edges {
        for e in edges {
            set.insert(e);
        }
    }
    set.into_iter().collect()
}

// ============================================================================
// Exact O(B log B) Fenwick-Tree 2D Orthogonal Prefix-Max Chaining
// ============================================================================

struct FenwickMax {
    n: usize,
    tree: Vec<(f64, usize)>,
}

impl FenwickMax {
    fn new(n: usize) -> Self {
        Self {
            n,
            tree: vec![(f64::NEG_INFINITY, usize::MAX); n + 1],
        }
    }

    #[inline]
    fn update(&mut self, mut idx_1based: usize, val: f64, anchor_id: usize) {
        while idx_1based <= self.n {
            let cur = self.tree[idx_1based];
            if val > cur.0 || (val == cur.0 && anchor_id < cur.1) {
                self.tree[idx_1based] = (val, anchor_id);
            }
            idx_1based += idx_1based & idx_1based.wrapping_neg();
        }
    }

    #[inline]
    fn query(&self, mut idx_1based: usize) -> (f64, usize) {
        let mut best = (f64::NEG_INFINITY, usize::MAX);
        while idx_1based > 0 {
            let cur = self.tree[idx_1based];
            if cur.0 > best.0 || (cur.0 == best.0 && cur.1 < best.1) {
                best = cur;
            }
            idx_1based -= idx_1based & idx_1based.wrapping_neg();
        }
        best
    }
}

/// Exact `O(B log B)` sweep-line + Fenwick-Tree global collinear chaining matching brute-force
/// `O(B^2)` Bellman optimality to `< 1e-12` (`spec_03` §4.1).
///
/// Each tuple is `(q_start, q_end, t_start, t_end, weight)` with strict predecessor constraint
/// `q_end_i < q_start_j && t_end_i < t_start_j` and transition cost
/// `-c_intron - eps_g * ((q_start_j - q_end_i) + (t_start_j - t_end_i))`.
pub fn chain_fenwick_exact(
    anchors: &[(usize, usize, usize, usize, f64)],
    c_intron: f64,
    eps_g: f64,
) -> (f64, Vec<usize>) {
    let b = anchors.len();
    if b == 0 {
        return (0.0, Vec::new());
    }

    let mut t_vals: Vec<usize> = Vec::with_capacity(2 * b);
    for &(_, _, ts, te, _) in anchors {
        t_vals.push(ts);
        t_vals.push(te);
    }
    t_vals.sort_unstable();
    t_vals.dedup();

    let t_rank = |v: usize| -> usize { t_vals.binary_search(&v).unwrap() + 1 };

    // Events: (q_coord, etype [0=QUERY_START, 1=INSERT_END], anchor_idx)
    // Processing QUERY (0) before INSERT (1) at equal q guarantees strict q_e < q_s.
    let mut events: Vec<(usize, u8, usize)> = Vec::with_capacity(2 * b);
    for (i, &(qs, qe, _, _, _)) in anchors.iter().enumerate() {
        events.push((qs, 0, i));
        events.push((qe, 1, i));
    }
    events.sort_unstable();

    let mut bit = FenwickMax::new(t_vals.len());
    let mut dp = vec![f64::NEG_INFINITY; b];
    let mut parent = vec![usize::MAX; b];

    for &(_, etype, idx) in &events {
        let (qs, qe, ts, te, w) = anchors[idx];
        if etype == 0 {
            let r_ts = t_rank(ts);
            let (best_prev, prev_id) = if r_ts > 1 {
                bit.query(r_ts - 1)
            } else {
                (f64::NEG_INFINITY, usize::MAX)
            };
            let cand = best_prev + w - c_intron - eps_g * ((qs + ts) as f64);
            if cand > w {
                dp[idx] = cand;
                parent[idx] = prev_id;
            } else {
                dp[idx] = w;
                parent[idx] = usize::MAX;
            }
        } else {
            let val = dp[idx] + eps_g * ((qe + te) as f64);
            bit.update(t_rank(te), val, idx);
        }
    }

    let mut best_end = 0usize;
    let mut best_val = dp[0];
    for i in 1..b {
        if dp[i] > best_val {
            best_val = dp[i];
            best_end = i;
        }
    }

    let mut chain = Vec::new();
    let mut cur = best_end;
    while cur != usize::MAX {
        chain.push(cur);
        cur = parent[cur];
    }
    chain.reverse();
    (best_val, chain)
}

/// Computes per-frame maximal stop-free ORF IDs for every codon index in a sequence (`O(L)`).
/// Two codons in the same reading frame have NO in-frame stop codon between them iff they share
/// the exact same ORF ID.
fn compute_orf_ids(frames: &[Vec<u8>; 3]) -> [Vec<u32>; 3] {
    let mut out = [Vec::new(), Vec::new(), Vec::new()];
    let mut next_id = 1u32;
    for r in 0..3 {
        let f = &frames[r];
        let mut ids = vec![0u32; f.len()];
        let mut cur_id = next_id;
        next_id += 1;
        for (c, &aa) in f.iter().enumerate() {
            if aa == AA_STOP {
                ids[c] = 0;
                cur_id = next_id;
                next_id += 1;
            } else {
                ids[c] = cur_id;
            }
        }
        out[r] = ids;
    }
    out
}

#[derive(Clone, Debug)]
struct HspBlock {
    rm: u8,
    rn: u8,
    start_m: usize,
    end_m: usize,
    start_o: usize,
    end_o: usize,
    orf_m: u32,
    orf_o: u32,
    raw_score: f32,
    weight: f32,
    coding_mult: f32,
    mean_llr: f32,
    mean_dicod: f32,
    nt_id: f32,
    nt_diff: usize,
    stop_hit: bool,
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

/// Exact `O(B log B)` two-regime Fenwick chainer over HSP blocks:
/// - **Splicing mode (`allow_splicing = true`)**:
///   - Regime 1 (global/intron jump): Fenwick tree over all strict predecessors `(qe < qs, te < ts)`
///     with flat intron-open `c_intron = 4.0` + sub-linear gentle decay `eps_g = 1e-4 / bp`.
///   - Regime 2 (same-exon diagonal continuation): bounded ring of last `W_loc = 16` active
///     predecessors within `60 bp` (zero intron open, `0.15 * |dq - dt|` diagonal penalty).
/// - **Non-splicing mode (`allow_splicing = false`, `Patch U3` / `RT-18`)**:
///   - Regime 1 chains strictly within matching stop-free `(orf_m, orf_o)` buckets (breaks ONLY
///     at in-frame stop codons, never splitting divergent genes on variable loops!).
///   - Regime 2 allows local `<= 60 bp` continuation (including cross-frame frameshift steps!)
///     without jumping across in-frame stop boundaries.
fn chain_two_regime_hsps(
    blocks: &[HspBlock],
    active_mask: &[bool],
    allow_splicing: bool,
) -> (f64, Vec<usize>) {
    let idxs: Vec<usize> = (0..blocks.len()).filter(|&i| active_mask[i]).collect();
    let b = idxs.len();
    if b == 0 {
        return (0.0, Vec::new());
    }

    let c_intron = if allow_splicing { 4.0f64 } else { 1.5f64 };
    let eps_g = if allow_splicing { 1.0e-4f64 } else { 5.0e-4f64 };
    const W_LOC: usize = 16;

    // Coordinate compress target bp endpoints across active blocks
    let mut t_vals: Vec<usize> = Vec::with_capacity(2 * b);
    for &orig_i in &idxs {
        t_vals.push(blocks[orig_i].start_bp_o());
        t_vals.push(blocks[orig_i].end_bp_o());
    }
    t_vals.sort_unstable();
    t_vals.dedup();
    let t_rank = |v: usize| -> usize { t_vals.binary_search(&v).unwrap() + 1 };

    // Events: (q_coord, etype [0=START, 1=END], local_idx)
    let mut events: Vec<(usize, u8, usize)> = Vec::with_capacity(2 * b);
    for (li, &orig_i) in idxs.iter().enumerate() {
        let qs = blocks[orig_i].start_bp_m();
        let qe = blocks[orig_i].end_bp_m();
        events.push((qs, 0, li));
        events.push((qe, 1, li));
    }
    events.sort_unstable();

    let mut global_bit = if allow_splicing {
        Some(FenwickMax::new(t_vals.len()))
    } else {
        None
    };

    // For non-splicing mode, maintain deterministic per-(orf_m, orf_o) Fenwick trees
    // indexed lazily over the compact t ranks appearing in each ORF pair!
    let mut orf_bits: BTreeMap<(u32, u32), (Vec<usize>, FenwickMax)> = BTreeMap::new();
    if !allow_splicing {
        let mut bucket_t: BTreeMap<(u32, u32), Vec<usize>> = BTreeMap::new();
        for &orig_i in &idxs {
            let blk = &blocks[orig_i];
            if blk.orf_m > 0 && blk.orf_o > 0 {
                let entry = bucket_t.entry((blk.orf_m, blk.orf_o)).or_default();
                entry.push(blk.start_bp_o());
                entry.push(blk.end_bp_o());
            }
        }
        for (key, mut tv) in bucket_t {
            tv.sort_unstable();
            tv.dedup();
            let sz = tv.len();
            orf_bits.insert(key, (tv, FenwickMax::new(sz)));
        }
    }

    let mut dp = vec![f64::NEG_INFINITY; b];
    let mut parent = vec![usize::MAX; b];
    let mut recent_ended: Vec<usize> = Vec::with_capacity(W_LOC + 2);

    for &(_, etype, li) in &events {
        let blk = &blocks[idxs[li]];
        let qs = blk.start_bp_m();
        let qe = blk.end_bp_m();
        let ts = blk.start_bp_o();
        let te = blk.end_bp_o();
        let w = (blk.raw_score * blk.weight * blk.coding_mult) as f64;

        if etype == 0 {
            let mut best = w;
            let mut best_p = usize::MAX;

            // Regime 1: Fenwick O(log B) global / stop-free-ORF chaining
            if let Some(ref bit) = global_bit {
                let r_ts = t_rank(ts);
                if r_ts > 1 {
                    let (bp_val, bp_id) = bit.query(r_ts - 1);
                    if bp_id != usize::MAX {
                        let cand = bp_val + w - c_intron - eps_g * ((qs + ts) as f64);
                        if cand > best {
                            best = cand;
                            best_p = bp_id;
                        }
                    }
                }
            } else if blk.orf_m > 0 && blk.orf_o > 0 {
                if let Some((tv, bit)) = orf_bits.get(&(blk.orf_m, blk.orf_o)) {
                    let r_ts = tv.binary_search(&ts).unwrap() + 1;
                    if r_ts > 1 {
                        let (bp_val, bp_id) = bit.query(r_ts - 1);
                        if bp_id != usize::MAX {
                            let cand = bp_val + w - c_intron - eps_g * ((qs + ts) as f64);
                            if cand > best {
                                best = cand;
                                best_p = bp_id;
                            }
                        }
                    }
                }
            }

            // Regime 2: Local same-exon / frameshift continuation over bounded recent ring (W_loc = 16)
            for &prev_li in recent_ended.iter().rev() {
                let pblk = &blocks[idxs[prev_li]];
                let pqe = pblk.end_bp_m();
                let pte = pblk.end_bp_o();
                // Allow small overlap up to 9 bp (3 codons) or gap up to 60 bp (or 180 bp across frameshift
                // when sibling `o` remains inside the exact same unbroken ORF!)
                let same_sib_orf = pblk.rn == blk.rn && pblk.orf_o > 0 && pblk.orf_o == blk.orf_o;
                let max_gap = if !allow_splicing && same_sib_orf { 180 } else { 60 };
                if pqe <= qs + 9 && pte <= ts + 9 {
                    let dq = qs as i64 - pqe as i64;
                    let dt = ts as i64 - pte as i64;
                    if dq <= max_gap && dt <= max_gap && dq >= -9 && dt >= -9 {
                        let same_frame = pblk.rm == blk.rm && pblk.rn == blk.rn;
                        // In non-splicing mode, do not bridge across different stop-separated same-frame ORFs
                        // unless the sibling itself has an unbroken single ORF (internal premature stop / FS!).
                        if !allow_splicing
                            && same_frame
                            && (pblk.orf_m != blk.orf_m || pblk.orf_o != blk.orf_o)
                            && !same_sib_orf
                        {
                            continue;
                        }
                        let diag_diff = (dq - dt).unsigned_abs() as f64;
                        let fs_pen = if same_frame { 0.0 } else { 4.2 };
                        let cand = dp[prev_li] + w - fs_pen - 0.15 * diag_diff;
                        if cand > best {
                            best = cand;
                            best_p = prev_li;
                        }
                    }
                }
            }

            dp[li] = best;
            parent[li] = best_p;
        } else {
            let val = dp[li] + eps_g * ((qe + te) as f64);
            if let Some(ref mut bit) = global_bit {
                bit.update(t_rank(te), val, li);
            } else if blk.orf_m > 0 && blk.orf_o > 0 {
                if let Some((tv, bit)) = orf_bits.get_mut(&(blk.orf_m, blk.orf_o)) {
                    let r_te = tv.binary_search(&te).unwrap() + 1;
                    bit.update(r_te, val, li);
                }
            }
            recent_ended.push(li);
            if recent_ended.len() > W_LOC {
                recent_ended.remove(0);
            }
        }
    }

    let mut best_end = 0usize;
    let mut best_val = dp[0];
    for li in 1..b {
        if dp[li] > best_val {
            best_val = dp[li];
            best_end = li;
        }
    }

    let mut chain = Vec::new();
    let mut cur = best_end;
    while cur != usize::MAX {
        chain.push(idxs[cur]);
        cur = parent[cur];
    }
    chain.reverse();
    (best_val, chain)
}

// ============================================================================
// 6-Frame Translation & 3-Tier Seed Encoders (S1, S2, S3)
// ============================================================================

#[derive(Clone)]
struct Translated6Frame {
    frames: [Vec<u8>; 3],
    rev_frames: [Vec<u8>; 3],
}

pub(crate) fn translate_3frames(seq: &[u8], gcode: &GeneticCode) -> [Vec<u8>; 3] {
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

/// Tier S1: exact 4-AA seed key in `0..160_000`.
#[inline]
fn encode_s1_4aa(aas: &[u8]) -> Option<u32> {
    let mut code = 0u32;
    for &a in &aas[..4] {
        if a >= 20 {
            return None;
        }
        code = code * 20 + a as u32;
    }
    Some(code)
}

/// Tier S2A: Murphy-10 spaced weight-5 seed `110111` (offsets [0,1,3,4,5], span 6, `0..100_000`).
#[inline]
fn encode_s2a_110111(aas: &[u8]) -> Option<u32> {
    const OFF: [usize; 5] = [0, 1, 3, 4, 5];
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
    if seen.count_ones() < 3 {
        return None;
    }
    Some(code)
}

/// Tier S2B: Murphy-10 spaced weight-5 seed `1011011` (offsets [0,2,3,5,6], span 7, `0..100_000`).
#[inline]
fn encode_s2b_1011011(aas: &[u8]) -> Option<u32> {
    const OFF: [usize; 5] = [0, 2, 3, 5, 6];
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
    if seen.count_ones() < 3 {
        return None;
    }
    Some(code)
}

/// Tier S3: exact 3-AA key in `0..8_000`.
#[inline]
fn encode_s3_3aa(aas: &[u8]) -> Option<u16> {
    let a0 = aas[0];
    let a1 = aas[1];
    let a2 = aas[2];
    if a0 >= 20 || a1 >= 20 || a2 >= 20 {
        return None;
    }
    Some((a0 as u16) * 400 + (a1 as u16) * 20 + (a2 as u16))
}

/// Precomputes the deterministic 8,000-entry BLOSUM62 3-mer neighborhood table (`score >= threshold`).
fn build_s3_neighborhood_table(threshold: i8) -> Vec<Vec<u16>> {
    let mut max_row = [0i8; NUM_AA];
    for a in 0..NUM_AA {
        max_row[a] = *BLOSUM62[a].iter().max().unwrap_or(&0);
    }
    let mut table = vec![Vec::new(); 8000];
    for a0 in 0..NUM_AA {
        for a1 in 0..NUM_AA {
            for a2 in 0..NUM_AA {
                let key = a0 * 400 + a1 * 20 + a2;
                let mut nb = Vec::new();
                let r0 = &BLOSUM62[a0];
                let r1 = &BLOSUM62[a1];
                let r2 = &BLOSUM62[a2];
                let m1 = max_row[a1] as i16;
                let m2 = max_row[a2] as i16;
                let th = threshold as i16;
                for b0 in 0..NUM_AA {
                    let s0 = r0[b0] as i16;
                    if s0 + m1 + m2 < th {
                        continue;
                    }
                    for b1 in 0..NUM_AA {
                        let s01 = s0 + r1[b1] as i16;
                        if s01 + m2 < th {
                            continue;
                        }
                        for b2 in 0..NUM_AA {
                            if s01 + r2[b2] as i16 >= th {
                                nb.push((b0 * 400 + b1 * 20 + b2) as u16);
                            }
                        }
                    }
                }
                table[key] = nb;
            }
        }
    }
    table
}

#[inline]
fn seg_window_weight(frame: &[u8], pos: usize, span: usize) -> f32 {
    let center = pos + span / 2;
    let lo = center.saturating_sub(6);
    let hi = (lo + 12).min(frame.len());
    seg_entropy_weight(&frame[lo..hi])
}

/// Compact deterministic seed occurrence entry (sorted by `(key, seq_idx, frame, pos)`).
#[derive(Clone, Copy)]
struct SeedOcc {
    key: u32,
    #[allow(dead_code)]
    seq_idx: u16,
    frame: u8,
    pos: u32,
    weight: f32,
}

fn collect_seq_seeds(
    frames: &[Vec<u8>; 3],
    seq_idx: u16,
    seq_len: usize,
    tier: u8,
) -> Vec<SeedOcc> {
    let mut raw: Vec<(u32, u8, u32, f32)> = Vec::new();
    for r in 0..3u8 {
        let f = &frames[r as usize];
        match tier {
            0 => {
                // Tier S1: exact 4-AA
                if f.len() >= 4 {
                    for c in 0..=(f.len() - 4) {
                        if let Some(code) = encode_s1_4aa(&f[c..c + 4]) {
                            let lc = seg_window_weight(f, c, 4);
                            raw.push((code, r, c as u32, lc));
                        }
                    }
                }
            }
            1 => {
                // Tier S2A: Murphy-10 110111
                if f.len() >= 6 {
                    for c in 0..=(f.len() - 6) {
                        if let Some(code) = encode_s2a_110111(&f[c..c + 6]) {
                            let lc = seg_window_weight(f, c, 6);
                            raw.push((code, r, c as u32, lc));
                        }
                    }
                }
            }
            _ => {
                // Tier S2B: Murphy-10 1011011
                if f.len() >= 7 {
                    for c in 0..=(f.len() - 7) {
                        if let Some(code) = encode_s2b_1011011(&f[c..c + 7]) {
                            let lc = seg_window_weight(f, c, 7);
                            raw.push((code, r, c as u32, lc));
                        }
                    }
                }
            }
        }
    }

    raw.sort_unstable_by_key(|&(k, r, c, _)| (k, r, c));
    let cap = posting_cap(seq_len);
    let mut out: Vec<SeedOcc> = Vec::with_capacity(raw.len());
    let mut i = 0usize;
    while i < raw.len() {
        let k = raw[i].0;
        let mut j = i + 1;
        while j < raw.len() && raw[j].0 == k {
            j += 1;
        }
        let cnt = j - i;
        if cnt <= cap {
            let w_rep = soft_repeat_weight(cnt);
            for &(key, frame, pos, lc) in &raw[i..j] {
                let w = lc * w_rep;
                if w >= 0.025 {
                    out.push(SeedOcc {
                        key,
                        seq_idx,
                        frame,
                        pos,
                        weight: w,
                    });
                }
            }
        }
        i = j;
    }
    out
}

fn longest_orf_codons(frames: &[Vec<u8>; 3]) -> usize {
    let mut best = 0usize;
    for f in frames {
        let mut run = 0usize;
        for &aa in f {
            if aa == AA_STOP {
                if run > best {
                    best = run;
                }
                run = 0;
            } else {
                run += 1;
            }
        }
        if run > best {
            best = run;
        }
    }
    best
}

fn orf_integrity_score(frames: &[Vec<u8>; 3], seq: &[u8], gcode: &GeneticCode) -> f64 {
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
                    if p + 3 <= seq.len() && gcode.is_start_bases(seq[p], seq[p + 1], seq[p + 2]) {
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
            let has_start = gcode.is_start_bases(seq[0], seq[1], seq[2]);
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

/// Checks if all sequences are unambiguous clean full-span frame-0 forward ORFs:
/// zero internal stops (optional trailing stop), length multiple of 3 (>= 30 bp), >= 75% ACGT,
/// >= 50% starting with a canonical start codon, AND no sequence has a stop-free frame-0
/// reverse complement that is plausible as a reverse-oriented coding ORF (preventing 50/50
/// mixed-strand cohorts on any genetic code from bypassing `synchronize_strands`).
fn all_clean_forward_orfs(records: &[FastaRecord], gcode: &GeneticCode) -> bool {
    if records.is_empty() {
        return false;
    }
    let is_clean_frame0 = |seq: &[u8]| -> (bool, bool, bool) {
        let len = seq.len();
        let n_cod = len / 3;
        let has_start = gcode.is_start_bases(seq[0], seq[1], seq[2]);
        let has_stop = gcode.is_stop_bases(seq[len - 3], seq[len - 2], seq[len - 1]);
        let check = if has_stop { n_cod - 1 } else { n_cod };
        for c in 0..check {
            let p = c * 3;
            if gcode.is_stop_bases(seq[p], seq[p + 1], seq[p + 2]) {
                return (false, has_start, has_stop);
            }
        }
        (true, has_start, has_stop)
    };
    let mut start_ok = 0usize;
    for r in records {
        let len = r.seq.len();
        if len < 30 || len % 3 != 0 {
            return false;
        }
        let acgt = r
            .seq
            .iter()
            .filter(|&&b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
            .count();
        if acgt * 4 < len * 3 {
            return false;
        }
        let (fwd_clean, fwd_start, fwd_stop) = is_clean_frame0(&r.seq);
        if !fwd_clean {
            return false;
        }
        if fwd_start {
            start_ok += 1;
        }
        let rc = reverse_complement(&r.seq);
        let (rc_clean, rc_start, rc_stop) = is_clean_frame0(&rc);
        if rc_clean && (!fwd_start || rc_start || (!fwd_stop && rc_stop)) {
            return false;
        }
    }
    start_ok * 2 >= records.len()
}

/// Synchronizes input sequences to a common sense strand using canonical ordering (`Patch U4`),
/// 3-tier soft-repeat-weighted seeds (S1 4-AA + S2 Murphy-10 `110111 ∪ 1011011`), deterministic
/// greedy Max-Cut with canonical tie-breaking, and clean-ORF / intrinsic strand guards.
pub fn synchronize_strands(records: &[FastaRecord], gcode: &GeneticCode) -> Vec<OrientedSeq> {
    let n = records.len();
    if n == 0 {
        return Vec::new();
    }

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

    // Operate in canonical sorted order for 100% permutation invariance (`Patch U4`).
    let perm = canonical_order(records);
    let canon_recs: Vec<&FastaRecord> = perm.iter().map(|&i| &records[i]).collect();

    let rev_seqs: Vec<Vec<u8>> = canon_recs
        .par_iter()
        .map(|r| reverse_complement(&r.seq))
        .collect();
    let trans: Vec<Translated6Frame> = (0..n)
        .into_par_iter()
        .map(|i| Translated6Frame {
            frames: translate_3frames(&canon_recs[i].seq, gcode),
            rev_frames: translate_3frames(&rev_seqs[i], gcode),
        })
        .collect();

    let orf_plus: Vec<f64> = (0..n)
        .map(|i| orf_integrity_score(&trans[i].frames, &canon_recs[i].seq, gcode))
        .collect();
    let orf_minus: Vec<f64> = (0..n)
        .map(|i| orf_integrity_score(&trans[i].rev_frames, &rev_seqs[i], gcode))
        .collect();

    if n == 1 {
        let is_minus = orf_minus[0] > orf_plus[0] + 5.0;
        return vec![OrientedSeq {
            id: canon_recs[0].id.clone(),
            seq: if is_minus {
                rev_seqs[0].clone()
            } else {
                canon_recs[0].seq.clone()
            },
            strand: if is_minus { Strand::Minus } else { Strand::Plus },
            orig_len: canon_recs[0].seq.len(),
        }];
    }

    // Collect deterministic per-sequence unique-key weights on forward & reverse strands.
    // On long genomic loci (> 8 kb), Murphy-10 5-mers (10^5 keyspace) saturate >50% of keys
    // with random intron noise; switch to ORF>=15-filtered exact 4-AA & 5-AA seeds (3.2e6 space)!
    let max_sl = canon_recs.iter().map(|r| r.seq.len()).max().unwrap_or(0);
    let long_genomic = max_sl > 8_000;

    let extract_long_orf_seeds = |frames: &[Vec<u8>; 3]| -> [Vec<(u32, f32)>; 3] {
        let mut s4: Vec<(u32, f32)> = Vec::new();
        let mut s5: Vec<(u32, f32)> = Vec::new();
        for f in frames {
            let mut run_start = 0usize;
            for i in 0..=f.len() {
                let is_brk = i == f.len() || f[i] >= 20;
                if is_brk {
                    let run_len = i - run_start;
                    if run_len >= 15 {
                        for p in run_start..=(i - 4) {
                            let k4 = ((f[p] as u32) * 8000)
                                + ((f[p + 1] as u32) * 400)
                                + ((f[p + 2] as u32) * 20)
                                + (f[p + 3] as u32);
                            s4.push((k4, 1.0));
                            if p + 5 <= i {
                                let k5 = k4 * 20 + (f[p + 4] as u32);
                                s5.push((k5, 1.0));
                            }
                        }
                    }
                    run_start = i + 1;
                }
            }
        }
        s4.sort_unstable_by_key(|&(k, _)| k);
        s4.dedup_by_key(|x| x.0);
        s5.sort_unstable_by_key(|&(k, _)| k);
        s5.dedup_by_key(|x| x.0);
        [s4, s5, Vec::new()]
    };

    let extract_unique_weights = |frames: &[Vec<u8>; 3], seq_len: usize, tier: u8| -> Vec<(u32, f32)> {
        let occs = collect_seq_seeds(frames, 0, seq_len, tier);
        let mut out: Vec<(u32, f32)> = Vec::new();
        for oc in occs {
            if let Some(last) = out.last_mut() {
                if last.0 == oc.key {
                    if oc.weight > last.1 {
                        last.1 = oc.weight;
                    }
                    continue;
                }
            }
            out.push((oc.key, oc.weight));
        }
        out
    };

    let fwd_seeds: Vec<[Vec<(u32, f32)>; 3]> = (0..n)
        .into_par_iter()
        .map(|i| {
            if long_genomic {
                extract_long_orf_seeds(&trans[i].frames)
            } else {
                let sl = canon_recs[i].seq.len();
                [
                    extract_unique_weights(&trans[i].frames, sl, 0),
                    extract_unique_weights(&trans[i].frames, sl, 1),
                    extract_unique_weights(&trans[i].frames, sl, 2),
                ]
            }
        })
        .collect();

    let rev_seeds: Vec<[Vec<(u32, f32)>; 3]> = (0..n)
        .into_par_iter()
        .map(|i| {
            if long_genomic {
                extract_long_orf_seeds(&trans[i].rev_frames)
            } else {
                let sl = rev_seqs[i].len();
                [
                    extract_unique_weights(&trans[i].rev_frames, sl, 0),
                    extract_unique_weights(&trans[i].rev_frames, sl, 1),
                    extract_unique_weights(&trans[i].rev_frames, sl, 2),
                ]
            }
        })
        .collect();

    // Pairwise overlap score using sorted two-pointer merge (O(K), zero HashMap!).
    let overlap_score = |a: &[Vec<(u32, f32)>; 3], b: &[Vec<(u32, f32)>; 3]| -> f64 {
        let tier_w: [f64; 3] = if long_genomic {
            [1.0, 8.0, 0.0]
        } else {
            [3.2, 2.2, 2.2]
        };
        let mut sum = 0.0f64;
        for t in 0..3 {
            if tier_w[t] == 0.0 {
                continue;
            }
            let va = &a[t];
            let vb = &b[t];
            let mut ia = 0usize;
            let mut ib = 0usize;
            while ia < va.len() && ib < vb.len() {
                if va[ia].0 == vb[ib].0 {
                    sum += tier_w[t] * (va[ia].1.min(vb[ib].1) as f64);
                    ia += 1;
                    ib += 1;
                } else if va[ia].0 < vb[ib].0 {
                    ia += 1;
                } else {
                    ib += 1;
                }
            }
        }
        sum
    };

    // For large N > 20, compute signed edges over both fwd/rev MinHash neighbors; for N <= 20 all pairs.
    let pairs: Vec<(usize, usize)> = if n <= 24 {
        let mut p = Vec::with_capacity(n * (n - 1) / 2);
        for i in 0..n {
            for j in (i + 1)..n {
                p.push((i, j));
            }
        }
        p
    } else {
        // Combine forward + reverse 3-frame sketches so reverse-complemented sequences still find neighbors!
        let combined_frames: Vec<[Vec<u8>; 3]> = (0..n)
            .map(|i| {
                let mut f0 = trans[i].frames[0].clone();
                f0.extend_from_slice(&trans[i].rev_frames[0]);
                let mut f1 = trans[i].frames[1].clone();
                f1.extend_from_slice(&trans[i].rev_frames[1]);
                let mut f2 = trans[i].frames[2].clone();
                f2.extend_from_slice(&trans[i].rev_frames[2]);
                [f0, f1, f2]
            })
            .collect();
        select_partner_pairs(&combined_frames)
    };

    let pair_diffs: Vec<(usize, usize, f64)> = pairs
        .par_iter()
        .map(|&(i, j)| {
            let same = 0.5
                * (overlap_score(&fwd_seeds[i], &fwd_seeds[j])
                    + overlap_score(&rev_seeds[i], &rev_seeds[j]));
            let opp = 0.5
                * (overlap_score(&fwd_seeds[i], &rev_seeds[j])
                    + overlap_score(&rev_seeds[i], &fwd_seeds[j]));
            (i, j, same - opp)
        })
        .collect();

    let mut w_mat = vec![0.0f64; n * n];
    for &(i, j, diff) in &pair_diffs {
        w_mat[i * n + j] = diff;
        w_mat[j * n + i] = diff;
    }

    // Deterministic greedy Max-Cut with canonical tie-breaking
    let mut strength = vec![0.0f64; n];
    for i in 0..n {
        for j in 0..n {
            if i != j {
                strength[i] += w_mat[i * n + j].abs();
            }
        }
    }
    let mut anchor = 0usize;
    for i in 1..n {
        if strength[i] > strength[anchor] {
            anchor = i;
        }
    }

    let mut sign = vec![0i8; n];
    sign[anchor] = 1;
    for _step in 1..n {
        let mut best_u: Option<usize> = None;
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

    // Deterministic local refinement maximizing sum_{i<j} s_i s_j W_ij
    for _iter in 0..16 {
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

    // Canonical global strand tie-break via ORF integrity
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

    let mut canon_out: Vec<OrientedSeq> = (0..n)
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
                support_signed < -12.0
            } else {
                sign[i] < 0
            };
            if is_minus {
                OrientedSeq {
                    id: canon_recs[i].id.clone(),
                    seq: rev_seqs[i].clone(),
                    strand: Strand::Minus,
                    orig_len: canon_recs[i].seq.len(),
                }
            } else {
                OrientedSeq {
                    id: canon_recs[i].id.clone(),
                    seq: canon_recs[i].seq.clone(),
                    strand: Strand::Plus,
                    orig_len: canon_recs[i].seq.len(),
                }
            }
        })
        .collect();

    // Map back to original input record order
    let mut result: Vec<Option<OrientedSeq>> = vec![None; n];
    for (ci, os) in canon_out.drain(..).enumerate() {
        result[perm[ci]] = Some(os);
    }
    result.into_iter().map(|o| o.unwrap()).collect()
}

// ============================================================================
// Pairwise Seed Extension, Trimming, Multi-Chain Peeling & Stage 2.0 Partitioning
// ============================================================================

#[derive(Clone)]
struct PeeledChain {
    m: usize,
    o: usize,
    span_m: (usize, usize),
    span_o: (usize, usize),
    dom_frame_m: u8,
    score: f64,
    t_hat: f64,
    pair_w: f32,
    blocks: Vec<HspBlock>,
}

/// Extends seed hits for a single ordered pair `(m, o)` into trimmed HSP blocks,
/// runs adaptive Tier-S3 3-mer rescue when S1+S2 coverage is low, and peels up to `max_chains`
/// disjoint collinear chains via `O(B log B)` Fenwick chaining.
#[allow(clippy::too_many_arguments)]
fn extract_pair_chains(
    m: usize,
    o: usize,
    seq_m: &[u8],
    seq_o: &[u8],
    fm_all: &[Vec<u8>; 3],
    fo_all: &[Vec<u8>; 3],
    orf_m_all: &[Vec<u32>; 3],
    orf_o_all: &[Vec<u32>; 3],
    raw_hits: &[(u8, u32, u8, u32, f32)],
    s3_table: Option<&[Vec<u16>]>,
    gcode: &GeneticCode,
    contrast: &CodingContrastEngine,
    cpot: &CodingPotential,
    allow_splicing: bool,
    max_chains: usize,
) -> Vec<PeeledChain> {
    let smat = &contrast.seed_matrix;
    let x_drop = 8.5f32;
    let min_seg_len = 5usize;

    let extend_hits = |hits_in: &[(u8, u32, u8, u32, f32)]| -> Vec<HspBlock> {
        let mut hits = hits_in.to_vec();
        hits.sort_unstable_by(|a, b| {
            let da = a.3 as i64 - a.1 as i64;
            let db = b.3 as i64 - b.1 as i64;
            (a.0, a.2, da, a.1).cmp(&(b.0, b.2, db, b.1))
        });

        let mut last_rm = u8::MAX;
        let mut last_rn = u8::MAX;
        let mut last_diag = i64::MIN;
        let mut last_end_cm = 0usize;
        let mut blocks: Vec<HspBlock> = Vec::new();

        for &(rm, cm, rn, cn, w_seed) in &hits {
            let diag = cn as i64 - cm as i64;
            if rm == last_rm && rn == last_rn && diag == last_diag && (cm as usize) < last_end_cm {
                continue;
            }
            let rm_u = rm as usize;
            let rn_u = rn as usize;
            let fm = &fm_all[rm_u];
            let fo = &fo_all[rn_u];
            let cm_u = cm as usize;
            let cn_u = cn as usize;
            if cm_u >= fm.len() || cn_u >= fo.len() {
                continue;
            }

            // Ungapped right X-drop extension
            let mut cur = 0.0f32;
            let mut best_r = 0.0f32;
            let mut best_r_len = 0usize;
            let max_r = (fm.len() - cm_u).min(fo.len() - cn_u);
            let mut hit_stop_r = false;
            for d in 0..max_r {
                let am = fm[cm_u + d];
                let ao = fo[cn_u + d];
                if am == AA_STOP || ao == AA_STOP {
                    hit_stop_r = true;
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

            // Ungapped left X-drop extension
            cur = 0.0f32;
            let mut best_l = 0.0f32;
            let mut best_l_len = 0usize;
            let max_l = cm_u.min(cn_u);
            let mut hit_stop_l = false;
            for d in 1..=max_l {
                let am = fm[cm_u - d];
                let ao = fo[cn_u - d];
                if am == AA_STOP || ao == AA_STOP {
                    hit_stop_l = true;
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

            let start_m = cm_u - best_l_len;
            let end_m = cm_u + best_r_len;
            let start_o = cn_u - best_l_len;
            let end_o = cn_u + best_r_len;

            last_rm = rm;
            last_rn = rn;
            last_diag = diag;
            last_end_cm = end_m;

            let seg_len = end_m.saturating_sub(start_m);
            if seg_len < min_seg_len {
                continue;
            }

            let mut raw_sum = 0.0f32;
            for k in 0..seg_len {
                let am = fm[start_m + k];
                let ao = fo[start_o + k];
                raw_sum += smat[am as usize][ao as usize].min(2.8);
            }
            if raw_sum < 10.5 {
                continue;
            }

            let mid_m = start_m + seg_len / 2;
            let mid_o = start_o + seg_len / 2;
            blocks.push(HspBlock {
                rm,
                rn,
                start_m,
                end_m,
                start_o,
                end_o,
                orf_m: orf_m_all[rm_u].get(mid_m).copied().unwrap_or(0),
                orf_o: orf_o_all[rn_u].get(mid_o).copied().unwrap_or(0),
                raw_score: raw_sum,
                weight: w_seed.clamp(0.15, 1.0),
                coding_mult: 1.0,
                mean_llr: 0.0,
                mean_dicod: 0.0,
                nt_id: 0.0,
                nt_diff: 0,
                stop_hit: hit_stop_l || hit_stop_r,
            });
        }
        blocks
    };

    let mut blocks = extend_hits(raw_hits);

    // Adaptive Tier-S3 3-mer BLOSUM62 neighborhood rescue when strong S1+S2 coverage is low
    // (count only substantial blocks >= 12 codons so random 5-codon background hits never starve S3!).
    let strong_cov_codons: usize = blocks
        .iter()
        .filter(|b| (b.end_m - b.start_m) >= 12 && b.raw_score >= 16.0)
        .map(|b| b.end_m - b.start_m)
        .sum();
    let min_orf = longest_orf_codons(fm_all)
        .min(longest_orf_codons(fo_all))
        .max(15);
    let need_s3 = (strong_cov_codons * 100 < min_orf * 45 || blocks.is_empty())
        && seq_m.len().max(seq_o.len()) <= 20_000;

    if need_s3 {
        if let Some(table) = s3_table {
            // Index target `o`'s 3-mers deterministically in a flat 8000-bucket table
            let mut o_idx: Vec<Vec<(u8, u32)>> = vec![Vec::new(); 8000];
            for rn in 0..3u8 {
                let fo = &fo_all[rn as usize];
                if fo.len() >= 3 {
                    for c in 0..=(fo.len() - 3) {
                        if let Some(k) = encode_s3_3aa(&fo[c..c + 3]) {
                            let bkt = &mut o_idx[k as usize];
                            if bkt.len() < 24 {
                                bkt.push((rn, c as u32));
                            }
                        }
                    }
                }
            }
            let mut s3_hits: Vec<(u8, u32, u8, u32, f32)> = Vec::new();
            for rm in 0..3u8 {
                let fm = &fm_all[rm as usize];
                if fm.len() < 3 {
                    continue;
                }
                for cm in 0..=(fm.len() - 3) {
                    let Some(k) = encode_s3_3aa(&fm[cm..cm + 3]) else {
                        continue;
                    };
                    let lc = seg_window_weight(fm, cm, 3);
                    if lc < 0.25 {
                        continue;
                    }
                    for &nb in &table[k as usize] {
                        let list = &o_idx[nb as usize];
                        if list.is_empty() || list.len() > 20 {
                            continue;
                        }
                        let w = lc * soft_repeat_weight(list.len());
                        for &(rn, cn) in list {
                            s3_hits.push((rm, cm as u32, rn, cn, w));
                        }
                    }
                }
            }
            if !s3_hits.is_empty() {
                let extra = extend_hits(&s3_hits);
                blocks.extend(extra);
            }
        }
    }

    if blocks.is_empty() {
        return Vec::new();
    }

    // Step 1: Estimate robust pairwise evolutionary divergence t_hat (`RT-28`) from top core HSP blocks
    // (avoids polluting t_hat with random 5-codon noise hits on 50-200 kb genomic loci).
    let mut core_idxs: Vec<usize> = (0..blocks.len()).collect();
    if core_idxs.len() > 24 {
        core_idxs.sort_by(|&a, &b| {
            blocks[b]
                .raw_score
                .total_cmp(&blocks[a].raw_score)
                .then_with(|| a.cmp(&b))
        });
        let top_thresh = (blocks[core_idxs[0]].raw_score * 0.30).max(16.0);
        let mut keep = 0usize;
        for &bi in &core_idxs {
            if blocks[bi].raw_score >= top_thresh || keep < 8 {
                keep += 1;
                if keep >= 32 {
                    break;
                }
            } else {
                break;
            }
        }
        core_idxs.truncate(keep.max(1));
    }

    let mut aa_same = 0usize;
    let mut aa_tot = 0usize;
    let mut ff_diff = 0usize;
    let mut ff_tot = 0usize;
    for &bi in &core_idxs {
        let blk = &blocks[bi];
        let rm_u = blk.rm as usize;
        let rn_u = blk.rn as usize;
        let fm = &fm_all[rm_u];
        let fo = &fo_all[rn_u];
        let seg = blk.end_m - blk.start_m;
        for k in 0..seg {
            let am = fm[blk.start_m + k];
            let ao = fo[blk.start_o + k];
            if am < 20 && ao < 20 {
                aa_tot += 1;
                if am == ao {
                    aa_same += 1;
                }
                let pm = rm_u + (blk.start_m + k) * 3;
                let po = rn_u + (blk.start_o + k) * 3;
                if pm + 3 <= seq_m.len()
                    && po + 3 <= seq_o.len()
                    && seq_m[pm] == seq_o[po]
                    && seq_m[pm + 1] == seq_o[po + 1]
                    && gcode.is_fourfold_degenerate(seq_m[pm], seq_m[pm + 1])
                {
                    ff_tot += 1;
                    if seq_m[pm + 2] != seq_o[po + 2] {
                        ff_diff += 1;
                    }
                }
            }
        }
    }
    let t_hat = contrast.estimate_pair_t(aa_same, aa_tot, ff_diff, ff_tot);

    // Step 2: Trim conserved UTR overhangs off HSP ends using 2-component coding contrast (`spec_03` §5.2)
    // and evaluate block-level coding confidence & UTR statistics.
    let mut trimmed_blocks: Vec<HspBlock> = Vec::with_capacity(blocks.len());
    for mut blk in blocks {
        let rm_u = blk.rm as usize;
        let rn_u = blk.rn as usize;
        let (sm, em, so, eo) = contrast.trim_hsp_ends(
            seq_m,
            rm_u,
            seq_o,
            rn_u,
            blk.start_m,
            blk.end_m,
            blk.start_o,
            blk.end_o,
            t_hat,
            gcode,
            cpot,
        );
        let seg = em.saturating_sub(sm);
        if seg < min_seg_len {
            continue;
        }
        blk.start_m = sm;
        blk.end_m = em;
        blk.start_o = so;
        blk.end_o = eo;

        let mut llr_sum = 0.0f32;
        let mut dicod_sum = 0.0f32;
        let mut nt_diff = 0usize;
        let mut nt_tot = 0usize;
        let mut lg_sum = 0.0f32;
        let fm = &fm_all[rm_u];
        let fo = &fo_all[rn_u];

        for k in 0..seg {
            let pm = rm_u + (sm + k) * 3;
            let po = rn_u + (so + k) * 3;
            if pm + 3 <= seq_m.len() && po + 3 <= seq_o.len() {
                let u = [seq_m[pm], seq_m[pm + 1], seq_m[pm + 2]];
                let v = [seq_o[po], seq_o[po + 1], seq_o[po + 2]];
                for b in 0..3 {
                    nt_tot += 1;
                    if u[b].to_ascii_uppercase() != v[b].to_ascii_uppercase() {
                        nt_diff += 1;
                    }
                }
                llr_sum += contrast.llr_triplet_bytes(u, v, t_hat, gcode);
                dicod_sum += cpot.score_codon(seq_m, pm);
            }
            let am = fm[sm + k];
            let ao = fo[so + k];
            lg_sum += smat[am as usize][ao as usize].min(2.8);
        }

        let mean_llr = llr_sum / seg as f32;
        let mean_dicod = dicod_sum / seg as f32;
        let mean_lg = lg_sum / seg as f32;
        let nt_id = if nt_tot > 0 {
            1.0 - (nt_diff as f32 / nt_tot as f32)
        } else {
            0.0
        };

        let mid_m = sm + seg / 2;
        let mid_o = so + seg / 2;
        let orf_m_cur = orf_m_all[rm_u].get(mid_m).copied().unwrap_or(0);
        let orf_o_cur = orf_o_all[rn_u].get(mid_o).copied().unwrap_or(0);

        // Block-level coding confidence multiplier (`RT-05` calibrated):
        //  - Conserved-UTR suppression applies in the high-nt-identity UTR regime (`nt_id >= 0.72`)
        //    unless the block sits inside an internally stop-free ORF (`>= 35` codons on both
        //    taxa, `seg >= 25`, `nt_id < 0.78`) with strong protein LG + dicodon support, which
        //    preserves U12, extreme-GC3, and 50kb exons while still suppressing conserved 5' promoters.
        let strong_orf_exon = nt_id < 0.78
            && seg >= 25
            && orf_m_cur >= 35
            && orf_o_cur >= 35
            && mean_lg >= 0.55
            && mean_dicod >= 0.05
            && mean_llr >= -0.45;
        let coding_mult = if nt_diff >= 4 {
            if mean_llr >= 0.08 {
                1.0 + (mean_llr * 0.60).min(0.35)
            } else if nt_id < 0.72 && mean_lg >= 0.15 {
                (0.85 + (mean_llr.max(-0.20) * 0.50)).clamp(0.75, 1.15)
            } else if mean_llr >= -0.04 {
                ((mean_llr + 0.04) / 0.12).clamp(0.25, 1.0)
            } else if strong_orf_exon {
                (0.85 + 0.35 * mean_dicod.clamp(0.0, 0.5)).clamp(0.80, 1.05)
            } else {
                0.0
            }
        } else if mean_dicod < -0.35 && seg >= 12 {
            0.35
        } else {
            1.0
        };

        blk.orf_m = orf_m_cur;
        blk.orf_o = orf_o_cur;
        blk.raw_score = lg_sum.max(0.0);
        blk.coding_mult = coding_mult;
        blk.mean_llr = mean_llr;
        blk.mean_dicod = mean_dicod;
        blk.nt_id = nt_id;
        blk.nt_diff = nt_diff;

        // Retain coding blocks AND strong conserved-UTR blocks (for gated negative UTR repulsion!)
        if blk.coding_mult > 0.0 || (nt_id >= 0.70 && mean_llr < -0.25) {
            trimmed_blocks.push(blk);
        }
    }

    if trimmed_blocks.is_empty() {
        return Vec::new();
    }

    // Deduplicate near-identical overlapping blocks on the same diagonal (keeps chaining ultra-fast)
    trimmed_blocks.sort_by(|a, b| {
        (a.rm, a.rn, a.start_m, a.start_o)
            .cmp(&(b.rm, b.rn, b.start_m, b.start_o))
            .then_with(|| b.raw_score.total_cmp(&a.raw_score))
    });
    let mut dedup_blocks: Vec<HspBlock> = Vec::with_capacity(trimmed_blocks.len());
    for blk in trimmed_blocks {
        if let Some(prev) = dedup_blocks.last() {
            if prev.rm == blk.rm
                && prev.rn == blk.rn
                && (prev.start_o as i64 - prev.start_m as i64)
                    == (blk.start_o as i64 - blk.start_m as i64)
                && blk.start_m <= prev.end_m
                && blk.end_m <= prev.end_m + 2
            {
                continue;
            }
        }
        dedup_blocks.push(blk);
    }

    // Step 3: Iteratively peel up to `max_chains` disjoint collinear coding chains (`spec_03` §4.3)
    let mut active = vec![false; dedup_blocks.len()];
    let mut utr_repul_blocks: Vec<HspBlock> = Vec::new();
    for (i, blk) in dedup_blocks.iter().enumerate() {
        if blk.coding_mult > 0.0 {
            active[i] = true;
        } else {
            utr_repul_blocks.push(blk.clone());
        }
    }

    let mut peeled: Vec<PeeledChain> = Vec::new();
    for _round in 0..max_chains {
        let (chain_sc, chain_idxs) = chain_two_regime_hsps(&dedup_blocks, &active, allow_splicing);
        if chain_idxs.is_empty() || chain_sc < 14.0 {
            break;
        }

        let mut c_blocks: Vec<HspBlock> = Vec::with_capacity(chain_idxs.len());
        let mut min_m = usize::MAX;
        let mut max_m = 0usize;
        let mut min_o = usize::MAX;
        let mut max_o = 0usize;
        let mut frame_votes = [0usize; 3];
        let mut pair_nt_tot = 0usize;
        let mut pair_nt_diff = 0usize;

        for &bi in &chain_idxs {
            active[bi] = false;
            let blk = &dedup_blocks[bi];
            min_m = min_m.min(blk.start_bp_m());
            max_m = max_m.max(blk.end_bp_m());
            min_o = min_o.min(blk.start_bp_o());
            max_o = max_o.max(blk.end_bp_o());
            frame_votes[blk.rm as usize] += blk.end_m - blk.start_m;
            pair_nt_tot += (blk.end_m - blk.start_m) * 3;
            pair_nt_diff += blk.nt_diff;
            c_blocks.push(blk.clone());
        }

        // Mask any remaining blocks overlapping >= 50% with this peeled chain's genome-m span
        // (and same frame in non-splicing mode) so iterative peeling extracts genuinely distinct loci!
        for (i, blk) in dedup_blocks.iter().enumerate() {
            if !active[i] {
                continue;
            }
            let bs = blk.start_bp_m();
            let be = blk.end_bp_m();
            let ov = be.min(max_m).saturating_sub(bs.max(min_m));
            let blen = be.saturating_sub(bs).max(1);
            let same_f = allow_splicing || frame_votes[blk.rm as usize] > 0;
            if same_f && ov * 2 >= blen {
                active[i] = false;
            }
        }

        let dom_frame_m = (0..3u8)
            .max_by_key(|&f| frame_votes[f as usize])
            .unwrap_or(0);
        let d_rate = if pair_nt_tot > 0 {
            pair_nt_diff as f32 / pair_nt_tot as f32
        } else {
            0.0
        };
        let pair_w = (0.25 + 5.0 * d_rate).clamp(0.25, 1.50);

        // Attach any gated conserved-UTR repulsion blocks adjacent to the first/dominant chain
        if peeled.is_empty() && !utr_repul_blocks.is_empty() {
            for ub in &utr_repul_blocks {
                c_blocks.push(ub.clone());
            }
        }

        peeled.push(PeeledChain {
            m,
            o,
            span_m: (min_m, max_m),
            span_o: (min_o, max_o),
            dom_frame_m,
            score: chain_sc,
            t_hat,
            pair_w,
            blocks: c_blocks,
        });
    }

    peeled
}

/// Stage 2.0 Frame-Aware RBH + Synteny N-Partite Ortholog Locus Partitioning (`spec_03` §4.3, `RT-18`).
///
/// Separates tandem paralogs (`HBD` vs `HBB`) and multi-gene bacterial operons (including
/// cross-frame overlapping `ATGA` and viral genes) while keeping all exons of a single spliced
/// multi-exon gene intact.
fn partition_orthologous_loci(
    n: usize,
    seq_lens: &[usize],
    all_chains: &[PeeledChain],
    allow_splicing: bool,
    max_genes: usize,
) -> Vec<OrthologCluster> {
    if n < 2 || all_chains.is_empty() {
        return Vec::new();
    }

    // 1. Detect per-sequence candidate loci from peeled chains.
    //    Two chains on genome `i` stay SEPARATE candidate loci if:
    //    - In splicing mode: they do NOT overlap on `i` AND some sibling `o` aligns to BOTH
    //      via overlapping aligned coding blocks (`>= 30%` of shorter aligned coding bp, with
    //      `>= 90` aligned bp in each chain => genuine tandem paralog!), OR their gap exceeds
    //      `60_000 bp` without any bridging chain.
    //    - In non-splicing mode (`RT-18`): they are separated by an in-frame stop (already broken
    //      into separate peeled chains!) OR lie in different reading frames with `< 40%` same-frame overlap.
    let mut per_seq_chains: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (ci, ch) in all_chains.iter().enumerate() {
        if ch.score >= 16.0 {
            per_seq_chains[ch.m].push(ci);
        }
    }

    let aligned_block_overlap_o = |ca: &PeeledChain, cb: &PeeledChain| -> (usize, usize) {
        let mut iv_a: Vec<(usize, usize)> = ca
            .blocks
            .iter()
            .filter(|b| b.coding_mult > 0.0)
            .map(|b| (b.start_bp_o(), b.end_bp_o()))
            .collect();
        let mut iv_b: Vec<(usize, usize)> = cb
            .blocks
            .iter()
            .filter(|b| b.coding_mult > 0.0)
            .map(|b| (b.start_bp_o(), b.end_bp_o()))
            .collect();
        let merge_iv = |ivs: &mut Vec<(usize, usize)>| -> usize {
            if ivs.is_empty() {
                return 0;
            }
            ivs.sort_unstable();
            let mut merged: Vec<(usize, usize)> = Vec::with_capacity(ivs.len());
            for (s, e) in ivs.drain(..) {
                if let Some(last) = merged.last_mut() {
                    if s <= last.1 {
                        last.1 = last.1.max(e);
                        continue;
                    }
                }
                merged.push((s, e));
            }
            let tot: usize = merged.iter().map(|&(s, e)| e.saturating_sub(s)).sum();
            *ivs = merged;
            tot
        };
        let len_a = merge_iv(&mut iv_a);
        let len_b = merge_iv(&mut iv_b);
        let min_len = len_a.min(len_b);
        let mut ov = 0usize;
        let (mut ia, mut ib) = (0usize, 0usize);
        while ia < iv_a.len() && ib < iv_b.len() {
            let s = iv_a[ia].0.max(iv_b[ib].0);
            let e = iv_a[ia].1.min(iv_b[ib].1);
            if e > s {
                ov += e - s;
            }
            if iv_a[ia].1 < iv_b[ib].1 {
                ia += 1;
            } else {
                ib += 1;
            }
        }
        (ov, min_len)
    };

    let mut loci: Vec<Vec<CandidateLocus>> = vec![Vec::new(); n];
    let mut chain_to_locus: Vec<usize> = vec![usize::MAX; all_chains.len()];

    for i in 0..n {
        let mut cis = per_seq_chains[i].clone();
        if cis.is_empty() {
            continue;
        }
        cis.sort_by_key(|&ci| (all_chains[ci].span_m.0, all_chains[ci].span_m.1, ci));

        // Identify pairs of non-overlapping intervals on `i`:
        // - In splicing mode: paralogs whose actual aligned coding blocks on sibling `o`
        //   overlap by >= 30% (and >= 45 bp each) — never triggered by intron bounding boxes!
        // - In non-splicing mode: frameshift-split halves that hit DISJOINT parts of the SAME unbroken
        //   sibling ORF (`orf_o` identical on sibling `o`), so frameshifted genes are never split!
        let mut paralog_sep_spans: Vec<((usize, usize), (usize, usize))> = Vec::new();
        let mut fs_linked_spans: Vec<((usize, usize), (usize, usize))> = Vec::new();
        {
            let mut by_sib: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
            for &ci in &cis {
                by_sib.entry(all_chains[ci].o).or_default().push(ci);
            }
            for (_o, list) in by_sib {
                if list.len() < 2 {
                    continue;
                }
                for a in 0..list.len() {
                    for b in (a + 1)..list.len() {
                        let ca = &all_chains[list[a]];
                        let cb = &all_chains[list[b]];
                        let ov_m = ca
                            .span_m
                            .1
                            .min(cb.span_m.1)
                            .saturating_sub(ca.span_m.0.max(cb.span_m.0));
                        let ov_o = ca
                            .span_o
                            .1
                            .min(cb.span_o.1)
                            .saturating_sub(ca.span_o.0.max(cb.span_o.0));
                        if allow_splicing {
                            if ov_m == 0 {
                                let (blk_ov_o, min_blk_o) = aligned_block_overlap_o(ca, cb);
                                if min_blk_o >= 45 && blk_ov_o * 10 >= min_blk_o * 3 {
                                    paralog_sep_spans.push((ca.span_m, cb.span_m));
                                }
                            }
                        } else if ov_m == 0 && ov_o == 0 {
                            let orf_oa = ca
                                .blocks
                                .iter()
                                .find(|x| x.coding_mult > 0.0 && x.orf_o > 0)
                                .map(|x| x.orf_o);
                            let orf_ob = cb
                                .blocks
                                .iter()
                                .find(|x| x.coding_mult > 0.0 && x.orf_o > 0)
                                .map(|x| x.orf_o);
                            if orf_oa.is_some() && orf_oa == orf_ob {
                                fs_linked_spans.push((ca.span_m, cb.span_m));
                            }
                        }
                    }
                }
            }
        }

        let is_paralog_separated = |a: (usize, usize), b: (usize, usize)| -> bool {
            for &(p1, p2) in &paralog_sep_spans {
                let a_in_1 = a.1.min(p1.1) > a.0.max(p1.0);
                let b_in_2 = b.1.min(p2.1) > b.0.max(p2.0);
                let a_in_2 = a.1.min(p2.1) > a.0.max(p2.0);
                let b_in_1 = b.1.min(p1.1) > b.0.max(p1.0);
                if (a_in_1 && b_in_2) || (a_in_2 && b_in_1) {
                    return true;
                }
            }
            false
        };

        let is_fs_linked = |a: (usize, usize), b: (usize, usize)| -> bool {
            for &(p1, p2) in &fs_linked_spans {
                let a_in_1 = a.1.min(p1.1) > a.0.max(p1.0);
                let b_in_2 = b.1.min(p2.1) > b.0.max(p2.0);
                let a_in_2 = a.1.min(p2.1) > a.0.max(p2.0);
                let b_in_1 = b.1.min(p1.1) > b.0.max(p1.0);
                if (a_in_1 && b_in_2) || (a_in_2 && b_in_1) {
                    return true;
                }
            }
            false
        };

        let mut seq_loci: Vec<CandidateLocus> = Vec::new();
        for &ci in &cis {
            let ch = &all_chains[ci];
            let (s, e) = ch.span_m;
            let f_opt = if allow_splicing {
                None
            } else {
                Some(ch.dom_frame_m)
            };

            let mut merged_into: Option<usize> = None;
            for (li, loc) in seq_loci.iter_mut().enumerate() {
                let ov = e.min(loc.end).saturating_sub(s.max(loc.start));
                let min_len = (e - s).min(loc.end - loc.start).max(1);
                if allow_splicing {
                    let gap = if s > loc.end {
                        s - loc.end
                    } else if loc.start > e {
                        loc.start - e
                    } else {
                        0
                    };
                    if (ov > 0 || gap <= 60_000) && !is_paralog_separated((loc.start, loc.end), (s, e))
                    {
                        loc.start = loc.start.min(s);
                        loc.end = loc.end.max(e);
                        loc.total_weight += ch.score;
                        merged_into = Some(li);
                        break;
                    }
                } else {
                    // Non-splicing (`RT-18`): merge if substantial same-frame overlap (> 40%)
                    // OR frameshift-linked across an unbroken sibling ORF (never splits fs_div genes!).
                    let same_frame = loc.frame_cluster == f_opt;
                    if (same_frame && ov * 10 >= min_len * 4)
                        || is_fs_linked((loc.start, loc.end), (s, e))
                    {
                        loc.start = loc.start.min(s);
                        loc.end = loc.end.max(e);
                        loc.total_weight += ch.score;
                        merged_into = Some(li);
                        break;
                    }
                }
            }

            let assigned = if let Some(li) = merged_into {
                li
            } else {
                let li = seq_loci.len();
                seq_loci.push(CandidateLocus {
                    seq_idx: i,
                    locus_id: li,
                    start: s,
                    end: e,
                    frame_cluster: f_opt,
                    total_weight: ch.score,
                });
                li
            };
            chain_to_locus[ci] = assigned;
        }

        // Keep top 8 loci per sequence by weight, then re-sort by genomic start coordinate
        if seq_loci.len() > 8 {
            let mut keep: Vec<usize> = (0..seq_loci.len()).collect();
            keep.sort_by(|&a, &b| {
                seq_loci[b]
                    .total_weight
                    .total_cmp(&seq_loci[a].total_weight)
                    .then_with(|| seq_loci[a].start.cmp(&seq_loci[b].start))
            });
            keep.truncate(8);
            keep.sort_unstable();
            let mut remap = vec![usize::MAX; seq_loci.len()];
            let mut new_loci = Vec::with_capacity(keep.len());
            for (new_id, &old_id) in keep.iter().enumerate() {
                remap[old_id] = new_id;
                let mut loc = seq_loci[old_id].clone();
                loc.locus_id = new_id;
                new_loci.push(loc);
            }
            for &ci in &cis {
                let old = chain_to_locus[ci];
                chain_to_locus[ci] = if old < remap.len() {
                    remap[old]
                } else {
                    usize::MAX
                };
            }
            seq_loci = new_loci;
        }

        loci[i] = seq_loci;
    }

    // Fast exit: if every sequence has <= 1 candidate locus, no multi-locus partitioning needed!
    if loci.iter().all(|v| v.len() <= 1) {
        return Vec::new();
    }

    // 2. Build pairwise locus-to-locus similarity graph W((i, a), (j, b)) with RBH + synteny bonuses
    let mut raw_edge: BTreeMap<(usize, usize, usize, usize), f64> = BTreeMap::new();
    for (ci, ch) in all_chains.iter().enumerate() {
        let la = chain_to_locus[ci];
        if la == usize::MAX {
            continue;
        }
        // Find matching locus `lb` on sequence `ch.o` overlapping `ch.span_o` best
        let mut best_lb = usize::MAX;
        let mut best_ov = 0usize;
        for (lb, loc_o) in loci[ch.o].iter().enumerate() {
            let ov = ch
                .span_o
                .1
                .min(loc_o.end)
                .saturating_sub(ch.span_o.0.max(loc_o.start));
            if ov > best_ov {
                best_ov = ov;
                best_lb = lb;
            }
        }
        if best_lb == usize::MAX {
            continue;
        }
        let key = if ch.m < ch.o {
            (ch.m, la, ch.o, best_lb)
        } else {
            (ch.o, best_lb, ch.m, la)
        };
        let entry = raw_edge.entry(key).or_insert(0.0);
        if ch.score > *entry {
            *entry = ch.score;
        }
    }

    // Identify Reciprocal Best Hits (RBH) per sequence pair
    let mut best_hit: BTreeMap<(usize, usize, usize), (usize, f64)> = BTreeMap::new();
    for (&(i, la, j, lb), &sc) in &raw_edge {
        let e1 = best_hit.entry((i, la, j)).or_insert((usize::MAX, -1.0));
        if sc > e1.1 || (sc == e1.1 && lb < e1.0) {
            *e1 = (lb, sc);
        }
        let e2 = best_hit.entry((j, lb, i)).or_insert((usize::MAX, -1.0));
        if sc > e2.1 || (sc == e2.1 && la < e2.0) {
            *e2 = (la, sc);
        }
    }

    let mut weighted_edge: BTreeMap<(usize, usize, usize, usize), f64> = BTreeMap::new();
    for (&(i, la, j, lb), &sc) in &raw_edge {
        let rbh = best_hit.get(&(i, la, j)).map(|x| x.0) == Some(lb)
            && best_hit.get(&(j, lb, i)).map(|x| x.0) == Some(la);
        // Synteny consistency: relative ordinal rank match along the locus
        let ni = loci[i].len().max(1);
        let nj = loci[j].len().max(1);
        let frac_i = (la as f64 + 0.5) / ni as f64;
        let frac_j = (lb as f64 + 0.5) / nj as f64;
        let synteny = (frac_i - frac_j).abs() <= 0.35;
        let w = sc * (if rbh { 1.35 } else { 1.0 }) * (if synteny { 1.15 } else { 1.0 });
        weighted_edge.insert((i, la, j, lb), w);
    }

    let get_w = |i: usize, la: usize, j: usize, lb: usize| -> f64 {
        let key = if i < j {
            (i, la, j, lb)
        } else {
            (j, lb, i, la)
        };
        weighted_edge.get(&key).copied().unwrap_or(0.0)
    };

    // 3. Iteratively peel maximum-weight N-partite clusters via medoid-seeded greedy + 2-opt swap
    let mut used_locus: Vec<Vec<bool>> = loci.iter().map(|v| vec![false; v.len()]).collect();
    let mut clusters: Vec<OrthologCluster> = Vec::new();
    let min_cov = (n + 1) / 2;

    for _cluster_iter in 0..max_genes.max(1) {
        // Choose highest-weight available seed (i, la)
        let mut best_seed: Option<(usize, usize, f64)> = None;
        for i in 0..n {
            for la in 0..loci[i].len() {
                if used_locus[i][la] {
                    continue;
                }
                let mut deg_w = 0.0f64;
                for j in 0..n {
                    if i == j {
                        continue;
                    }
                    let mut best_j = 0.0f64;
                    for lb in 0..loci[j].len() {
                        if !used_locus[j][lb] {
                            let w = get_w(i, la, j, lb);
                            if w > best_j {
                                best_j = w;
                            }
                        }
                    }
                    deg_w += best_j;
                }
                if deg_w > 0.0
                    && best_seed.map(|(_, _, bw)| deg_w > bw).unwrap_or(true)
                {
                    best_seed = Some((i, la, deg_w));
                }
            }
        }
        let Some((seed_i, seed_la, _)) = best_seed else {
            break;
        };

        let mut assign: Vec<Option<usize>> = vec![None; n];
        assign[seed_i] = Some(seed_la);
        for j in 0..n {
            if j == seed_i {
                continue;
            }
            let mut best_lb = None;
            let mut best_w = 0.0f64;
            for lb in 0..loci[j].len() {
                if used_locus[j][lb] {
                    continue;
                }
                let w = get_w(seed_i, seed_la, j, lb);
                if w > best_w {
                    best_w = w;
                    best_lb = Some(lb);
                }
            }
            assign[j] = best_lb;
        }

        // Deterministic 2-opt single-sequence coordinate ascent until convergence
        for _swap_round in 0..8 {
            let mut changed = false;
            for i in 0..n {
                let mut best_la = None;
                let mut best_sum = 0.0f64;
                for la in 0..loci[i].len() {
                    if used_locus[i][la] {
                        continue;
                    }
                    let mut s = 0.0f64;
                    for j in 0..n {
                        if i != j {
                            if let Some(lb) = assign[j] {
                                s += get_w(i, la, j, lb);
                            }
                        }
                    }
                    if s > best_sum + 1e-6 {
                        best_sum = s;
                        best_la = Some(la);
                    }
                }
                if best_la != assign[i] {
                    assign[i] = best_la;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }

        let cov = assign.iter().filter(|x| x.is_some()).count();
        if cov < min_cov.max(2) && !clusters.is_empty() {
            break;
        }
        if cov < 2 {
            break;
        }

        let mut total_pair_w = 0.0f64;
        let mut n_edges = 0usize;
        for i in 0..n {
            if let Some(la) = assign[i] {
                for j in (i + 1)..n {
                    if let Some(lb) = assign[j] {
                        let w = get_w(i, la, j, lb);
                        if w > 0.0 {
                            total_pair_w += w;
                            n_edges += 1;
                        }
                    }
                }
            }
        }
        let mean_score = if n_edges > 0 {
            total_pair_w / n_edges as f64
        } else {
            0.0
        };
        if !clusters.is_empty() && mean_score < 22.0 {
            break;
        }

        // Convert assigned loci into padded non-leaking genomic windows
        let pad = if allow_splicing { 2000usize } else { 600usize };
        let mut windows: Vec<Option<(usize, usize)>> = vec![None; n];
        for i in 0..n {
            if let Some(la) = assign[i] {
                used_locus[i][la] = true;
                let loc = &loci[i][la];
                let mut ws = loc.start.saturating_sub(pad);
                let mut we = (loc.end + pad).min(seq_lens[i]);
                // Clip strictly at midpoint to any rival locus on sequence `i`
                for (other_id, other) in loci[i].iter().enumerate() {
                    if other_id == la {
                        continue;
                    }
                    // For non-splicing cross-frame overlaps (ATGA), only clip against non-overlapping rivals
                    if other.end <= loc.start {
                        let mid = (other.end + loc.start) / 2;
                        ws = ws.max(mid);
                    } else if other.start >= loc.end {
                        let mid = (loc.end + other.start) / 2;
                        we = we.min(mid);
                    }
                }
                if we > ws {
                    windows[i] = Some((ws, we));
                }
            }
        }

        clusters.push(OrthologCluster {
            locus_windows: windows,
            coverage: cov,
            mean_score,
        });
    }

    clusters
}

/// Full v0.2 Stage 2.0–2.3 comparative homology field & locus partitioning engine.
///
/// Implements:
/// - 3-tier divergent seeding (`S1` 4-AA with adaptive 2-hit on `> 10 kb`, `S2` Murphy-10 `110111 ∪ 1011011`,
///   adaptive `S3` 3-mer BLOSUM62 neighborhood rescue),
/// - Soft TF-IDF × SEG entropy repeat weighting (preserving tandem C2H2 ZNF domains),
/// - Deterministic large-`N` (`N > 20`) MinHash partner selection,
/// - Exact `O(B log B)` two-regime Fenwick chaining (stop-bounded in non-splicing mode),
/// - Non-circular table-aware 2-component coding-vs-UTR contrast + gated negative UTR repulsion,
/// - Conserved stop/start/donor anchors (`StopCons`, `StartCons`, `intron_donor_cons`),
/// - Stage 2.0 Frame-Aware RBH + Synteny ortholog locus partitioning.
#[allow(clippy::too_many_arguments)]
pub fn build_homology_field_v2(
    seqs: &[OrientedSeq],
    gcode: &GeneticCode,
    contrast: &CodingContrastEngine,
    cpot: &CodingPotential,
    allow_splicing: bool,
    min_intron_len: usize,
    max_genes_per_seq: usize,
) -> Stage2FieldResult {
    let n = seqs.len();
    if n == 0 {
        return Stage2FieldResult {
            fields: Vec::new(),
            clusters: Vec::new(),
        };
    }
    if n == 1 {
        return Stage2FieldResult {
            fields: vec![HomologyField::empty(seqs[0].seq.len())],
            clusters: Vec::new(),
        };
    }

    let trans: Vec<[Vec<u8>; 3]> = seqs
        .par_iter()
        .map(|s| translate_3frames(&s.seq, gcode))
        .collect();
    let orf_ids: Vec<[Vec<u32>; 3]> = trans.par_iter().map(|t| compute_orf_ids(t)).collect();
    let partner_pairs = select_partner_pairs(&trans);

    let max_seq_len = seqs.iter().map(|s| s.seq.len()).max().unwrap_or(0);
    let use_two_hit_s1 = max_seq_len > 10_000;

    // Collect per-sequence sorted seeds in parallel for S1, S2A, S2B (zero HashMap!)
    let seq_seeds: Vec<[Vec<SeedOcc>; 3]> = (0..n)
        .into_par_iter()
        .map(|i| {
            let sl = seqs[i].seq.len();
            [
                collect_seq_seeds(&trans[i], i as u16, sl, 0),
                collect_seq_seeds(&trans[i], i as u16, sl, 1),
                collect_seq_seeds(&trans[i], i as u16, sl, 2),
            ]
        })
        .collect();

    // Precompute Tier-S3 BLOSUM62 3-mer neighborhood table once (< 0.3 ms) when max_seq_len <= 20 kb
    let s3_table = if max_seq_len <= 20_000 {
        Some(build_s3_neighborhood_table(13))
    } else {
        None
    };

    // Match partner pairs in parallel (`par_iter().map().collect()`, 100% deterministic!)
    let pair_chains_nested: Vec<Vec<PeeledChain>> = partner_pairs
        .par_iter()
        .map(|&(i, j)| {
            let mut hits_ij: Vec<(u8, u32, u8, u32, f32)> = Vec::new();
            let mut hits_ji: Vec<(u8, u32, u8, u32, f32)> = Vec::new();

            let mut s12_tmp_ij: Vec<(u8, u32, u8, u32, f32)> = Vec::new();
            let mut s12_tmp_ji: Vec<(u8, u32, u8, u32, f32)> = Vec::new();

            for tier in 0..3usize {
                let sa = &seq_seeds[i][tier];
                let sb = &seq_seeds[j][tier];
                let mut ia = 0usize;
                let mut ib = 0usize;

                while ia < sa.len() && ib < sb.len() {
                    let ka = sa[ia].key;
                    let kb = sb[ib].key;
                    if ka < kb {
                        ia += 1;
                    } else if kb < ka {
                        ib += 1;
                    } else {
                        let mut ja = ia + 1;
                        while ja < sa.len() && sa[ja].key == ka {
                            ja += 1;
                        }
                        let mut jb = ib + 1;
                        while jb < sb.len() && sb[jb].key == kb {
                            jb += 1;
                        }
                        if (ja - ia) * (jb - ib) <= 256 {
                            for oa in &sa[ia..ja] {
                                for ob in &sb[ib..jb] {
                                    let w = oa.weight.min(ob.weight);
                                    if use_two_hit_s1 {
                                        s12_tmp_ij.push((oa.frame, oa.pos, ob.frame, ob.pos, w));
                                        s12_tmp_ji.push((ob.frame, ob.pos, oa.frame, oa.pos, w));
                                    } else {
                                        hits_ij.push((oa.frame, oa.pos, ob.frame, ob.pos, w));
                                        hits_ji.push((ob.frame, ob.pos, oa.frame, oa.pos, w));
                                    }
                                }
                            }
                        }
                        ia = ja;
                        ib = jb;
                    }
                }
            }

            // Adaptive BLAST two-hit filter across S1+S2A+S2B on long genomic loci (> 10 kb)
            // eliminates birthday-paradox S2 intron collisions while keeping every real exon >= 8 codons!
            if use_two_hit_s1 && !s12_tmp_ij.is_empty() {
                let filter_two_hit = |v: &mut Vec<(u8, u32, u8, u32, f32)>,
                                      dst: &mut Vec<(u8, u32, u8, u32, f32)>| {
                    v.sort_unstable_by_key(|&(rm, cm, rn, cn, _)| {
                        (rm, rn, cn as i64 - cm as i64, cm)
                    });
                    // Deduplicate co-located S1/S2A/S2B hits at identical (rm, cm, rn, cn),
                    // summing multi-tier support (matching <=10kb additive tier weighting) while
                    // guaranteeing strictly distinct `cm` positions on every diagonal for the two-hit check.
                    let mut write = 0usize;
                    for read in 0..v.len() {
                        let cur = v[read];
                        if write > 0
                            && v[write - 1].0 == cur.0
                            && v[write - 1].1 == cur.1
                            && v[write - 1].2 == cur.2
                            && v[write - 1].3 == cur.3
                        {
                            v[write - 1].4 += cur.4;
                        } else {
                            v[write] = cur;
                            write += 1;
                        }
                    }
                    v.truncate(write);
                    for idx in 0..v.len() {
                        let (rm, cm, rn, cn, _) = v[idx];
                        let d = cn as i64 - cm as i64;
                        let prev_ok = idx > 0
                            && v[idx - 1].0 == rm
                            && v[idx - 1].2 == rn
                            && (v[idx - 1].3 as i64 - v[idx - 1].1 as i64) == d
                            && cm > v[idx - 1].1
                            && cm - v[idx - 1].1 <= 40;
                        let next_ok = idx + 1 < v.len()
                            && v[idx + 1].0 == rm
                            && v[idx + 1].2 == rn
                            && (v[idx + 1].3 as i64 - v[idx + 1].1 as i64) == d
                            && v[idx + 1].1 > cm
                            && v[idx + 1].1 - cm <= 40;
                        if prev_ok || next_ok {
                            dst.push(v[idx]);
                        }
                    }
                };
                filter_two_hit(&mut s12_tmp_ij, &mut hits_ij);
                filter_two_hit(&mut s12_tmp_ji, &mut hits_ji);
            }

            let mut out = extract_pair_chains(
                i,
                j,
                &seqs[i].seq,
                &seqs[j].seq,
                &trans[i],
                &trans[j],
                &orf_ids[i],
                &orf_ids[j],
                &hits_ij,
                s3_table.as_deref(),
                gcode,
                contrast,
                cpot,
                allow_splicing,
                6,
            );
            let rev = extract_pair_chains(
                j,
                i,
                &seqs[j].seq,
                &seqs[i].seq,
                &trans[j],
                &trans[i],
                &orf_ids[j],
                &orf_ids[i],
                &hits_ji,
                s3_table.as_deref(),
                gcode,
                contrast,
                cpot,
                allow_splicing,
                6,
            );
            out.extend(rev);
            out
        })
        .collect();

    // Flatten deterministically in partner_pairs order
    let mut all_chains: Vec<PeeledChain> = Vec::new();
    for v in pair_chains_nested {
        all_chains.extend(v);
    }

    // Stage 2.0 RBH + Synteny Ortholog Locus Partitioning
    let seq_lens: Vec<usize> = seqs.iter().map(|s| s.seq.len()).collect();
    let clusters = partition_orthologous_loci(
        n,
        &seq_lens,
        &all_chains,
        allow_splicing,
        max_genes_per_seq,
    );

    // Group chains per sequence `m` deterministically by `(o, chain_rank)`
    let mut chains_by_seq: Vec<Vec<&PeeledChain>> = vec![Vec::new(); n];
    for ch in &all_chains {
        chains_by_seq[ch.m].push(ch);
    }

    // Deposit dual-signed coding homology fields + StopCons/StartCons/IntronDonorCons deterministically
    let fields: Vec<HomologyField> = (0..n)
        .into_par_iter()
        .map(|m| {
            let seq_m = &seqs[m].seq;
            let l = seq_m.len();
            let mut field = HomologyField::empty(l);
            let len0 = field.score[0].len();
            let len1 = field.score[1].len();
            let len2 = field.score[2].len();

            let mut w_score = [vec![0.0f32; len0], vec![0.0f32; len1], vec![0.0f32; len2]];
            let mut w_wobble = [vec![0.0f32; len0], vec![0.0f32; len1], vec![0.0f32; len2]];
            let mut w_sup = [vec![0.0f32; len0], vec![0.0f32; len1], vec![0.0f32; len2]];
            let mut neg_repul = [vec![0.0f32; len0], vec![0.0f32; len1], vec![0.0f32; len2]];
            let mut stop_acc = vec![0.0f32; l + 1];
            let mut start_acc = vec![0.0f32; l + 1];
            let mut don_acc = vec![0.0f32; l + 1];

            let mut best_s = [vec![0.0f32; len0], vec![0.0f32; len1], vec![0.0f32; len2]];
            let mut wob_s = [vec![0.0f32; len0], vec![0.0f32; len1], vec![0.0f32; len2]];
            let mut neg_s = [vec![0.0f32; len0], vec![0.0f32; len1], vec![0.0f32; len2]];
            let mut touched: [Vec<usize>; 3] = [Vec::new(), Vec::new(), Vec::new()];
            let mut touched_neg: [Vec<usize>; 3] = [Vec::new(), Vec::new(), Vec::new()];

            // Group chains for `m` by sibling `o` (deterministic BTreeMap!)
            let mut by_sib: BTreeMap<usize, Vec<&PeeledChain>> = BTreeMap::new();
            for &ch in &chains_by_seq[m] {
                by_sib.entry(ch.o).or_default().push(ch);
            }

            let mut total_cohort_w = 0.0f32;
            let mut pair_ts: Vec<f64> = Vec::new();
            let smat = &contrast.seed_matrix;

            for (sib_o, sib_chains) in by_sib {
                let seq_o = &seqs[sib_o].seq;
                let primary = sib_chains[0];
                let pair_w = primary.pair_w;
                total_cohort_w += pair_w;
                pair_ts.push(primary.t_hat);

                // Track stop/start/donor anchors once per sibling to avoid double-counting
                let mut sib_stops: BTreeSet<usize> = BTreeSet::new();
                let mut sib_starts: BTreeSet<usize> = BTreeSet::new();
                let mut sib_dons: BTreeSet<usize> = BTreeSet::new();

                for ch in &sib_chains {
                    let coding_blocks: Vec<&HspBlock> =
                        ch.blocks.iter().filter(|b| b.coding_mult > 0.0).collect();

                    // Deposit positive coding blocks
                    for blk in &coding_blocks {
                        let rm_u = blk.rm as usize;
                        let rn_u = blk.rn as usize;
                        let fm = &trans[m][rm_u];
                        let fo = &trans[sib_o][rn_u];
                        let diag_bonus = (blk.raw_score * 0.035).clamp(0.15, 1.50);
                        let seg = blk.end_m - blk.start_m;

                        for d in 0..seg {
                            let cm = blk.start_m + d;
                            let co = blk.start_o + d;
                            let am = fm[cm];
                            let ao = fo[co];
                            let pm = rm_u + cm * 3;
                            let po = rn_u + co * 3;

                            let (identical_codon, llr_c) =
                                if pm + 3 <= seq_m.len() && po + 3 <= seq_o.len() {
                                    let u = [seq_m[pm], seq_m[pm + 1], seq_m[pm + 2]];
                                    let v = [seq_o[po], seq_o[po + 1], seq_o[po + 2]];
                                    let eq = u[0].eq_ignore_ascii_case(&v[0])
                                        && u[1].eq_ignore_ascii_case(&v[1])
                                        && u[2].eq_ignore_ascii_case(&v[2]);
                                    (eq, contrast.llr_triplet_bytes(u, v, ch.t_hat, gcode))
                                } else {
                                    (false, 0.0)
                                };

                            let (base_sc, wob) = if identical_codon && am < 20 {
                                (1.90 + diag_bonus, 0.15f32)
                            } else {
                                let raw = smat[am as usize][ao as usize].min(2.6);
                                let sc = if raw >= 0.0 {
                                    raw + diag_bonus
                                } else {
                                    (raw + 0.25 * diag_bonus).max(0.0)
                                };
                                let w = if am < 20 && am == ao { 0.75f32 } else { 0.0 };
                                (sc, w)
                            };

                            let pos_sc = ((base_sc + 0.65 * llr_c.clamp(-0.8, 1.5))
                                * blk.coding_mult
                                * blk.weight.sqrt())
                            .max(0.0);

                            if pos_sc > 0.0 {
                                if best_s[rm_u][cm] == 0.0 {
                                    touched[rm_u].push(cm);
                                }
                                if pos_sc > best_s[rm_u][cm] {
                                    best_s[rm_u][cm] = pos_sc;
                                }
                                if wob > wob_s[rm_u][cm] {
                                    wob_s[rm_u][cm] = wob;
                                }
                            }
                        }
                    }

                    // Deposit gated negative conserved-UTR repulsion (`RT-05` / `Patch U3`)
                    for blk in ch.blocks.iter().filter(|b| b.coding_mult == 0.0) {
                        let phase_break = coding_blocks.iter().any(|cb| {
                            cb.rm != blk.rm
                                && blk.start_bp_m().abs_diff(cb.end_bp_m()) <= 30
                        });
                        let rep = CodingContrastEngine::gated_utr_repulsion(
                            blk.nt_id,
                            blk.mean_llr,
                            blk.stop_hit,
                            phase_break,
                            blk.mean_dicod,
                        );
                        if rep < 0.0 {
                            let rm_u = blk.rm as usize;
                            for cm in blk.start_m..blk.end_m {
                                if cm < neg_s[rm_u].len() {
                                    if neg_s[rm_u][cm] == 0.0 {
                                        touched_neg[rm_u].push(cm);
                                    }
                                    if rep < neg_s[rm_u][cm] {
                                        neg_s[rm_u][cm] = rep;
                                    }
                                }
                            }
                        }
                    }

                    // Conserved Stop-Codon Anchor (`StopCons`) & Start-Codon Anchor (`StartCons`)
                    if let Some(last_blk) = coding_blocks.last() {
                        let end_m = last_blk.end_bp_m();
                        let end_o = last_blk.end_bp_o();
                        for delta in -1isize..=2isize {
                            let pm = end_m as isize + delta * 3;
                            let po = end_o as isize + delta * 3;
                            if pm >= 0
                                && po >= 0
                                && (pm as usize) + 3 <= seq_m.len()
                                && (po as usize) + 3 <= seq_o.len()
                            {
                                let pmu = pm as usize;
                                let pou = po as usize;
                                if gcode.is_stop_bases(seq_m[pmu], seq_m[pmu + 1], seq_m[pmu + 2])
                                    && gcode.is_stop_bases(
                                        seq_o[pou],
                                        seq_o[pou + 1],
                                        seq_o[pou + 2],
                                    )
                                {
                                    sib_stops.insert(pmu);
                                }
                            }
                        }
                    }

                    if let Some(first_blk) = coding_blocks.first() {
                        let sm = first_blk.start_bp_m();
                        let so = first_blk.start_bp_o();
                        for delta in -4isize..=2isize {
                            let pm = sm as isize + delta * 3;
                            let po = so as isize + delta * 3;
                            if pm >= 0
                                && po >= 0
                                && (pm as usize) + 3 <= seq_m.len()
                                && (po as usize) + 3 <= seq_o.len()
                            {
                                let pmu = pm as usize;
                                let pou = po as usize;
                                if gcode.is_start_bases(seq_m[pmu], seq_m[pmu + 1], seq_m[pmu + 2])
                                    && gcode.is_start_bases(
                                        seq_o[pou],
                                        seq_o[pou + 1],
                                        seq_o[pou + 2],
                                    )
                                {
                                    sib_starts.insert(pmu);
                                }
                            }
                        }
                    }

                    // Homologous intron donor conservation (waives stop-bypass barrier when conserved)
                    if allow_splicing && coding_blocks.len() >= 2 {
                        for pair_b in coding_blocks.windows(2) {
                            let gm = pair_b[1]
                                .start_bp_m()
                                .saturating_sub(pair_b[0].end_bp_m());
                            let go = pair_b[1]
                                .start_bp_o()
                                .saturating_sub(pair_b[0].end_bp_o());
                            if gm >= min_intron_len && go >= min_intron_len {
                                let d0 = pair_b[0].end_bp_m();
                                for dp in d0.saturating_sub(6)..=(d0 + 6).min(l) {
                                    sib_dons.insert(dp);
                                }
                            }
                        }
                    }
                }

                for p in sib_stops {
                    stop_acc[p] += pair_w;
                }
                for p in sib_starts {
                    start_acc[p] += pair_w;
                }
                for p in sib_dons {
                    don_acc[p] += pair_w;
                }

                for r in 0..3 {
                    for &c in &touched[r] {
                        let v = best_s[r][c];
                        let w = wob_s[r][c];
                        if v > 0.0 {
                            w_score[r][c] += v * pair_w;
                            w_wobble[r][c] += w * pair_w;
                            w_sup[r][c] += pair_w;
                            if v > field.max_pair[r][c] {
                                field.max_pair[r][c] = v;
                            }
                            field.support[r][c] = field.support[r][c].saturating_add(1);
                        }
                        best_s[r][c] = 0.0;
                        wob_s[r][c] = 0.0;
                    }
                    touched[r].clear();

                    for &c in &touched_neg[r] {
                        let nv = neg_s[r][c];
                        if nv < 0.0 {
                            neg_repul[r][c] += nv * pair_w;
                        }
                        neg_s[r][c] = 0.0;
                    }
                    touched_neg[r].clear();
                }
            }

            let cohort_denom = if total_cohort_w > 0.0 {
                total_cohort_w
            } else {
                (n.saturating_sub(1)).max(1) as f32
            };

            // Concave cohort-consensus normalization (no coverage shrinkage for N == 2!)
            let cov_exp = if n <= 2 { 0.0f32 } else { 0.72f32 };
            for r in 0..3 {
                for c in 0..field.score[r].len() {
                    let ws = w_sup[r][c];
                    if ws > 0.0 {
                        let mean_hit = w_score[r][c] / ws;
                        let cov = (ws / cohort_denom).clamp(0.0, 1.0);
                        let factor = if cov_exp == 0.0 { 1.0 } else { cov.powf(cov_exp) };
                        field.score[r][c] = (mean_hit * factor).clamp(0.0, 9.0);
                        field.wobble[r][c] = (w_wobble[r][c] / ws).clamp(0.0, 0.85);
                    } else if neg_repul[r][c] < 0.0 {
                        field.score[r][c] = (neg_repul[r][c] / cohort_denom).clamp(-2.5, 0.0);
                    }
                }
            }

            for p in 0..=l {
                field.stop_cons[p] = (stop_acc[p] / cohort_denom).clamp(0.0, 1.0);
                field.start_cons[p] = (start_acc[p] / cohort_denom).clamp(0.0, 1.0);
                field.intron_donor_cons[p] = (don_acc[p] / cohort_denom).clamp(0.0, 1.0);
            }

            if !pair_ts.is_empty() {
                pair_ts.sort_by(|a, b| a.total_cmp(b));
                field.mean_pair_t = pair_ts[pair_ts.len() / 2];
            }

            field
        })
        .collect();

    Stage2FieldResult { fields, clusters }
}

/// Backward-compatible v0.1 entry point delegating directly to the v0.2 coding-contrast engine.
pub fn build_homology_field(
    seqs: &[OrientedSeq],
    gcode: &GeneticCode,
    _model: &DualEvolutionModel,
) -> Vec<HomologyField> {
    let raw_slices: Vec<&[u8]> = seqs.iter().map(|s| s.seq.as_slice()).collect();
    let contrast = CodingContrastEngine::new(gcode, &raw_slices);
    let cpot = CodingPotential::universal_prior(gcode);
    let res = build_homology_field_v2(
        seqs,
        gcode,
        &contrast,
        &cpot,
        gcode.default_splicing_enabled(),
        gcode.default_min_intron(),
        1,
    );
    res.fields
}
