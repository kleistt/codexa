use crate::genetic_code::{complement_base, reverse_complement, Strand};
use crate::io::{ParsedGffFrameshift, ParsedGffGene};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fmt;

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct AlignmentMetrics {
    pub sp_sensitivity: f64,
    pub modeler_precision: f64,
    pub sp_f1: f64,
    pub tc_score: f64,
    pub frame_preservation: f64,
    pub ref_pairs: usize,
    pub pred_pairs: usize,
    pub correct_pairs: usize,
    pub ref_cols: usize,
    pub correct_cols: usize,
}

fn extract_residue_pairs_and_cols(
    aln: &[(String, Vec<u8>)],
) -> (HashSet<(usize, usize, u32, u32)>, HashSet<Vec<(usize, u32)>>, usize) {
    let mut id_map: HashMap<&str, usize> = HashMap::new();
    let mut sorted_ids: Vec<&str> = aln.iter().map(|(id, _)| id.as_str()).collect();
    sorted_ids.sort_unstable();
    for (i, id) in sorted_ids.iter().enumerate() {
        id_map.insert(*id, i);
    }

    let n_seq = aln.len();
    let n_cols = aln[0].1.len();
    let mut counters = vec![0u32; n_seq];
    let mut pairs = HashSet::new();
    let mut cols = HashSet::new();

    for c in 0..n_cols {
        let mut col_vec: Vec<(usize, u32)> = Vec::new();
        for (row_i, (id, seq)) in aln.iter().enumerate() {
            let ch = seq[c];
            if ch != b'-' && ch != b'.' {
                let sid = id_map[id.as_str()];
                let pos = counters[row_i];
                counters[row_i] += 1;
                col_vec.push((sid, pos));
            }
        }
        if col_vec.len() >= 2 {
            col_vec.sort_unstable();
            for a in 0..col_vec.len() {
                for b in (a + 1)..col_vec.len() {
                    let (sa, pa) = col_vec[a];
                    let (sb, pb) = col_vec[b];
                    pairs.insert((sa, sb, pa, pb));
                }
            }
            cols.insert(col_vec);
        }
    }

    (pairs, cols, n_cols)
}

/// Checks fraction of internal gap runs whose length is a multiple of 3 (frame preservation).
pub fn compute_frame_preservation(aln: &[(String, Vec<u8>)]) -> f64 {
    let mut total_runs = 0usize;
    let mut mod3_runs = 0usize;
    let mut any_len_bad = false;
    for (_, seq) in aln {
        if seq.len() % 3 != 0 {
            any_len_bad = true;
        }
        let mut run = 0usize;
        for &b in seq {
            if b == b'-' {
                run += 1;
            } else if run > 0 {
                total_runs += 1;
                if run % 3 == 0 {
                    mod3_runs += 1;
                }
                run = 0;
            }
        }
        if run > 0 {
            total_runs += 1;
            if run % 3 == 0 {
                mod3_runs += 1;
            }
        }
    }
    if total_runs == 0 {
        if any_len_bad {
            0.0
        } else {
            1.0
        }
    } else {
        mod3_runs as f64 / total_runs as f64
    }
}

/// Computes exact Sum-of-Pairs Sensitivity, Modeler Precision, SP-F1, Total Column Score (TC),
/// and Frame Preservation comparing `pred` against `reference` aligned FASTAs sharing sequence IDs.
pub fn score_alignment(
    reference: &[(String, Vec<u8>)],
    pred: &[(String, Vec<u8>)],
    is_nucleotide: bool,
) -> Result<AlignmentMetrics, String> {
    let ref_ids: HashSet<&str> = reference.iter().map(|(i, _)| i.as_str()).collect();
    let pred_ids: HashSet<&str> = pred.iter().map(|(i, _)| i.as_str()).collect();
    if ref_ids != pred_ids {
        return Err("Reference and predicted alignments must share identical sequence IDs".into());
    }

    let (ref_pairs, ref_cols, _) = extract_residue_pairs_and_cols(reference);
    let (pred_pairs, pred_cols, _) = extract_residue_pairs_and_cols(pred);

    let correct_pairs = ref_pairs.intersection(&pred_pairs).count();
    let correct_cols = ref_cols.intersection(&pred_cols).count();

    let sp_sens = if ref_pairs.is_empty() {
        1.0
    } else {
        correct_pairs as f64 / ref_pairs.len() as f64
    };
    let mod_prec = if pred_pairs.is_empty() {
        0.0
    } else {
        correct_pairs as f64 / pred_pairs.len() as f64
    };
    let sp_f1 = if sp_sens + mod_prec > 0.0 {
        2.0 * sp_sens * mod_prec / (sp_sens + mod_prec)
    } else {
        0.0
    };
    let tc_score = if ref_cols.is_empty() {
        1.0
    } else {
        correct_cols as f64 / ref_cols.len() as f64
    };
    let frame_preservation = if is_nucleotide {
        compute_frame_preservation(pred)
    } else {
        1.0
    };

    Ok(AlignmentMetrics {
        sp_sensitivity: sp_sens,
        modeler_precision: mod_prec,
        sp_f1,
        tc_score,
        frame_preservation,
        ref_pairs: ref_pairs.len(),
        pred_pairs: pred_pairs.len(),
        correct_pairs,
        ref_cols: ref_cols.len(),
        correct_cols,
    })
}

// =============================================================================
// CODEXA Score v2: Tamper-Proof, Unmasked, Strand-Strict End-to-End Evaluation
// =============================================================================

/// Policy for reconciling 3-bp terminal stop codons between GFF3 CDS spans (which
/// standardly include the stop codon) and codon MSAs (which exclude terminal stops by default).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum StopPolicy {
    /// Reconciles exact 3-bp terminal stop offsets between GFF3 CDS and codon MSA (default).
    Reconcile,
    /// Requires exact length and boundary equality without 3-bp terminal stop reconciliation.
    Strict,
    /// Strips trailing 3-bp terminal stops when projecting GFF3 CDS spans onto codon MSAs.
    Exclude,
}

impl Default for StopPolicy {
    fn default() -> Self {
        StopPolicy::Reconcile
    }
}

/// Configuration for `score_v2`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ScoreV2Config {
    pub stop_policy: StopPolicy,
    pub fs_tol_codons: usize,
    pub allow_unoriented: bool,
    pub is_codon_msa: bool,
}

impl Default for ScoreV2Config {
    fn default() -> Self {
        Self {
            stop_policy: StopPolicy::Reconcile,
            fs_tol_codons: 2,
            allow_unoriented: false,
            is_codon_msa: true,
        }
    }
}

/// Precision / Recall / F1 summary with exact integer counts.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct MetricF1 {
    pub precision: f64,
    pub recall: f64,
    pub f1: f64,
    pub tp: usize,
    pub pred_total: usize,
    pub ref_total: usize,
}

impl MetricF1 {
    pub fn from_counts(tp: usize, pred_total: usize, ref_total: usize) -> Self {
        let recall = if ref_total == 0 {
            1.0
        } else {
            tp as f64 / ref_total as f64
        };
        let precision = if pred_total == 0 {
            if ref_total == 0 {
                1.0
            } else {
                0.0
            }
        } else {
            tp as f64 / pred_total as f64
        };
        let f1 = if precision + recall > 0.0 {
            2.0 * precision * recall / (precision + recall)
        } else {
            0.0
        };
        Self {
            precision,
            recall,
            f1,
            tp,
            pred_total,
            ref_total,
        }
    }
}

/// Integrity and format sanity metadata emitted alongside every `ScoreV2Report`.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct SanityChecks {
    pub tamper_passed: bool,
    pub format_frame_invariant: bool,
    pub stop_codon_reconciled: bool,
    pub pad_slots_excluded: usize,
    pub unoriented_flipped_seqs: usize,
    pub notes: Vec<String>,
}

/// Complete CODEXA Score v2.1 evaluation report (100% deterministic, zero reference masking
/// on primary `e2e_*` metrics, `None`/`null` for undefined `0/0` regimes such as `N=1` pairwise
/// SP or intron-free `splice_junction`).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ScoreV2Report {
    pub schema_version: String,
    pub n_seqs: usize,
    // Primary End-to-End (UNMASKED) metrics (`None` when `n_seqs < 2`)
    pub e2e_nt_sp: Option<MetricF1>,
    pub e2e_hom_sp: Option<MetricF1>,
    pub e2e_codon_sp: Option<MetricF1>,
    pub e2e_tc_full: Option<f64>,
    pub e2e_tc_full_f1: Option<f64>,
    pub e2e_tc_ge2: Option<f64>,
    pub e2e_tc_ge2_f1: Option<f64>,
    pub e2e_frame_pres: f64,
    // Diagnostic Conditional metrics (explicitly prefixed `cond_true_cds_*`; `None` when `n_seqs < 2`)
    pub cond_true_cds_nt_sp: Option<MetricF1>,
    pub cond_true_cds_codon_sp: Option<MetricF1>,
    // Gene Discovery metrics
    pub disc_nt: MetricF1,
    pub exon_strict: MetricF1,
    pub exon_stop_tol: MetricF1,
    /// Splice-junction precision/recall/F1 (`None` when `ref_intron_count == 0` to prevent `0/0 -> 1.0` inflation).
    pub splice_junction: Option<MetricF1>,
    pub ref_intron_count: usize,
    pub pred_intron_count: usize,
    pub fp_intron_count: usize,
    pub start_exact_acc: f64,
    pub stop_exact_acc: f64,
    pub strand_acc: f64,
    pub gene_exact_acc: f64,
    pub in_frame_codon: MetricF1,
    // Frameshift metrics (`None` when `ref_fs_count == 0` to prevent `0/0 -> 1.0` inflation)
    pub fs_pos_f1_d0: Option<MetricF1>,
    pub fs_pos_f1_d2: Option<MetricF1>,
    pub fs_class_acc: Option<f64>,
    pub ref_fs_count: usize,
    pub pred_fs_count: usize,
    pub fp_fs_count: usize,
    pub sanity_checks: SanityChecks,
}

/// Error returned by `score_v2`. `Tamper` maps to CLI exit code 2.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ScoreV2Error {
    Tamper(String),
    InvalidInput(String),
}

impl ScoreV2Error {
    pub fn exit_code(&self) -> i32 {
        match self {
            ScoreV2Error::Tamper(_) => 2,
            ScoreV2Error::InvalidInput(_) => 1,
        }
    }
}

impl fmt::Display for ScoreV2Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ScoreV2Error::Tamper(msg) => write!(f, "TAMPER: {}", msg),
            ScoreV2Error::InvalidInput(msg) => write!(f, "INVALID_INPUT: {}", msg),
        }
    }
}

impl std::error::Error for ScoreV2Error {}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum BaseProvenance {
    /// Alignment gap ('-' or '.').
    Gap,
    /// Verified frameshift pad slot ('N' or '!') mapped to ∅ in nucleotide metrics and `None` in codons.
    Pad,
    /// Verified real genomic base: signed 1-based coordinate (`+pos` for '+' strand, `-pos` for '-' strand).
    Real(i64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ExpectedSlot {
    Real(i64, u8),
    Pad,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum CodonCellKey {
    /// Valid 3-slot codon token (`Complete`, `PartialDel1`, or `PartialDel2`), using `None` for pad slots.
    Token([Option<i64>; 3]),
    /// Frame-broken nucleotide triplet containing both real base(s) and MSA gap(s).
    /// Cannot match a valid `Token`, yet contributes honestly to `pred_total`.
    FrameBroken([Option<i64>; 3], u8),
}

#[derive(Clone, Debug)]
struct ProjectedSeq {
    cols: Vec<BaseProvenance>,
    strand: Option<Strand>,
    exons_1b: Vec<(usize, usize)>,
    introns_1b: Vec<(usize, usize)>,
    frameshifts: Vec<ParsedGffFrameshift>,
    last_real_coord: Option<i64>,
}

#[inline]
fn norm_nt(b: u8) -> u8 {
    let u = b.to_ascii_uppercase();
    if u == b'U' {
        b'T'
    } else {
        u
    }
}

#[inline]
fn is_gap_byte(b: u8) -> bool {
    b == b'-' || b == b'.'
}

/// Union of stop codons across all 8 supported NCBI genetic codes (1, 2, 4, 5, 6, 9, 11, 12).
#[inline]
fn is_known_stop_triplet(b0: u8, b1: u8, b2: u8) -> bool {
    matches!(
        (norm_nt(b0), norm_nt(b1), norm_nt(b2)),
        (b'T', b'A', b'A')
            | (b'T', b'A', b'G')
            | (b'T', b'G', b'A')
            | (b'A', b'G', b'A')
            | (b'A', b'G', b'G')
    )
}

#[inline]
fn strand_key(s: Strand) -> u8 {
    match s {
        Strand::Plus => 0,
        Strand::Minus => 1,
    }
}

fn find_subslice(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    if needle.is_empty() {
        return Some(0);
    }
    if needle.len() > haystack.len() {
        return None;
    }
    if &haystack[..needle.len()] == needle {
        return Some(0);
    }
    haystack.windows(needle.len()).position(|w| w == needle)
}

fn normalize_seq_id(id: &str, raw_map: &BTreeMap<String, Vec<u8>>) -> (String, bool) {
    if raw_map.contains_key(id) {
        return (id.to_string(), false);
    }
    if let Some(stripped) = id.strip_prefix("_R_") {
        if raw_map.contains_key(stripped) {
            return (stripped.to_string(), true);
        }
    }
    (id.to_string(), false)
}

fn infer_introns_1b(exons_sorted: &[(usize, usize)], explicit: &[(usize, usize)]) -> Vec<(usize, usize)> {
    if !explicit.is_empty() {
        let mut v = explicit.to_vec();
        v.sort_unstable();
        v.dedup();
        return v;
    }
    let mut out = Vec::new();
    for w in exons_sorted.windows(2) {
        if w[1].0 > w[0].1 + 1 {
            out.push((w[0].1 + 1, w[1].0 - 1));
        }
    }
    out
}

fn project_with_gff(
    sid: &str,
    label: &str,
    raw_seq: &[u8],
    msa_row: &[u8],
    gff: &ParsedGffGene,
    cfg: &ScoreV2Config,
    stop_reconciled: &mut bool,
    pad_slots_counted: &mut usize,
    count_pads: bool,
) -> Result<ProjectedSeq, ScoreV2Error> {
    let raw_len = raw_seq.len();
    let mut exons = gff.cds_exons_1b.clone();
    exons.sort_unstable();

    for &(s1, e1) in &exons {
        if s1 == 0 || s1 > e1 || e1 > raw_len {
            return Err(ScoreV2Error::Tamper(format!(
                "{} GFF3 CDS exon ({}..={}) out of bounds for '{}' (len {})",
                label, s1, e1, sid, raw_len
            )));
        }
    }
    for w in exons.windows(2) {
        if w[0].1 >= w[1].0 {
            return Err(ScoreV2Error::Tamper(format!(
                "{} GFF3 has overlapping or duplicate CDS exons ({}..={} and {}..={}) for '{}'",
                label, w[0].0, w[0].1, w[1].0, w[1].1, sid
            )));
        }
    }

    let mut skipped_1b: BTreeSet<usize> = BTreeSet::new();
    let mut del_fs: Vec<&ParsedGffFrameshift> = Vec::new();
    for fs in &gff.frameshifts {
        if fs.start_1b == 0 || fs.start_1b > fs.end_1b || fs.end_1b > raw_len {
            return Err(ScoreV2Error::Tamper(format!(
                "{} GFF3 frameshift ({}..={}) out of bounds for '{}' (len {})",
                label, fs.start_1b, fs.end_1b, sid, raw_len
            )));
        }
        if fs.shift > 0 {
            for p in fs.start_1b..=fs.end_1b {
                skipped_1b.insert(p);
            }
        } else if fs.shift < 0 {
            del_fs.push(fs);
        }
    }

    // Build real genomic base stream in transcription order (strictly monotonic & unique).
    let mut real_stream: Vec<(i64, u8)> = Vec::new();
    match gff.strand {
        Strand::Plus => {
            for &(s1, e1) in &exons {
                for p in s1..=e1 {
                    if !skipped_1b.contains(&p) {
                        real_stream.push((p as i64, raw_seq[p - 1]));
                    }
                }
            }
        }
        Strand::Minus => {
            for &(s1, e1) in exons.iter().rev() {
                for p in (s1..=e1).rev() {
                    if !skipped_1b.contains(&p) {
                        real_stream.push((-(p as i64), norm_nt(complement_base(raw_seq[p - 1]))));
                    }
                }
            }
        }
    }

    // Map deletion frameshifts (-1 / -2) to codon slots via codon_index (with genomic-range fallback).
    let mut del_by_codon: BTreeMap<usize, u8> = BTreeMap::new();
    let mut del_by_range: Vec<(usize, usize, u8, bool)> = Vec::new();
    for fs in &del_fs {
        let expected_pads = (-fs.shift) as u32;
        if expected_pads != 1 && expected_pads != 2 {
            return Err(ScoreV2Error::Tamper(format!(
                "{} GFF3 unsupported deletion frameshift shift={} for '{}'",
                label, fs.shift, sid
            )));
        }
        let pm = fs.pad_mask & 0b111;
        if pm.count_ones() != expected_pads {
            return Err(ScoreV2Error::Tamper(format!(
                "{} GFF3 frameshift pad_mask {:03b} does not match shift {} for '{}'",
                label, pm, fs.shift, sid
            )));
        }
        let start_in_first_codon = real_stream
            .iter()
            .take(3)
            .any(|&(c, _)| {
                let p = c.unsigned_abs() as usize;
                p >= fs.start_1b && p <= fs.end_1b
            });
        if fs.codon_index > 0 || start_in_first_codon {
            if del_by_codon.insert(fs.codon_index, pm).is_some() {
                return Err(ScoreV2Error::Tamper(format!(
                    "{} GFF3 has duplicate deletion frameshift at codon_index {} for '{}'",
                    label, fs.codon_index, sid
                )));
            }
        } else {
            del_by_range.push((fs.start_1b, fs.end_1b, pm, false));
        }
    }

    let mut expected: Vec<ExpectedSlot> = Vec::with_capacity(real_stream.len() + del_fs.len() * 2);
    let mut real_idx = 0usize;
    let mut codon_idx = 0usize;
    let mut used_codons: BTreeSet<usize> = BTreeSet::new();
    while real_idx < real_stream.len() {
        let mut pm_opt = del_by_codon.get(&codon_idx).copied();
        if pm_opt.is_some() {
            used_codons.insert(codon_idx);
        } else if !del_by_range.is_empty() {
            let cur_p = real_stream[real_idx].0.unsigned_abs() as usize;
            for entry in &mut del_by_range {
                if !entry.3 && cur_p >= entry.0 && cur_p <= entry.1 {
                    entry.3 = true;
                    pm_opt = Some(entry.2);
                    break;
                }
            }
        }

        if let Some(pm) = pm_opt {
            for slot in 0..3u8 {
                if (pm & (1 << slot)) != 0 {
                    expected.push(ExpectedSlot::Pad);
                } else if real_idx < real_stream.len() {
                    let (coord, base) = real_stream[real_idx];
                    real_idx += 1;
                    expected.push(ExpectedSlot::Real(coord, base));
                } else {
                    return Err(ScoreV2Error::Tamper(format!(
                        "{} GFF3 frameshift pad_mask at codon {} overruns CDS bases for '{}'",
                        label, codon_idx, sid
                    )));
                }
            }
        } else {
            for _ in 0..3 {
                if real_idx < real_stream.len() {
                    let (coord, base) = real_stream[real_idx];
                    real_idx += 1;
                    expected.push(ExpectedSlot::Real(coord, base));
                }
            }
        }
        codon_idx += 1;
    }

    if used_codons.len() != del_by_codon.len() || del_by_range.iter().any(|e| !e.3) {
        return Err(ScoreV2Error::Tamper(format!(
            "{} GFF3 contains deletion frameshift record beyond CDS extent for '{}'",
            label, sid
        )));
    }

    let ungapped: Vec<u8> = msa_row
        .iter()
        .copied()
        .filter(|&b| !is_gap_byte(b))
        .map(norm_nt)
        .collect();

    // Terminal-stop reconciliation between GFF3 CDS and codon MSA.
    match cfg.stop_policy {
        StopPolicy::Strict => {}
        StopPolicy::Exclude => {
            if expected.len() == ungapped.len() + 3 && expected.len() >= 3 {
                let n = expected.len();
                if let (
                    ExpectedSlot::Real(_, b0),
                    ExpectedSlot::Real(_, b1),
                    ExpectedSlot::Real(_, b2),
                ) = (expected[n - 3], expected[n - 2], expected[n - 1])
                {
                    if gff.stop_codon_included == Some(true) || is_known_stop_triplet(b0, b1, b2) {
                        expected.truncate(n - 3);
                        *stop_reconciled = true;
                    }
                }
            }
        }
        StopPolicy::Reconcile => {
            if expected.len() == ungapped.len() + 3 && expected.len() >= 3 {
                let n = expected.len();
                if let (
                    ExpectedSlot::Real(_, b0),
                    ExpectedSlot::Real(_, b1),
                    ExpectedSlot::Real(_, b2),
                ) = (expected[n - 3], expected[n - 2], expected[n - 1])
                {
                    if gff.stop_codon_included == Some(true)
                        || (gff.stop_codon_included.is_none() && is_known_stop_triplet(b0, b1, b2))
                    {
                        expected.truncate(n - 3);
                        *stop_reconciled = true;
                    }
                }
            } else if expected.len() + 3 == ungapped.len() && !exons.is_empty() {
                // GFF omitted terminal stop while MSA included it: verify immediate 3' downstream stop.
                let tail3: Option<[(i64, u8); 3]> = match gff.strand {
                    Strand::Plus => {
                        let e = exons.last().unwrap().1;
                        if e + 3 <= raw_len {
                            Some([
                                ((e + 1) as i64, raw_seq[e]),
                                ((e + 2) as i64, raw_seq[e + 1]),
                                ((e + 3) as i64, raw_seq[e + 2]),
                            ])
                        } else {
                            None
                        }
                    }
                    Strand::Minus => {
                        let s = exons.first().unwrap().0;
                        if s >= 4 {
                            Some([
                                (-((s - 1) as i64), norm_nt(complement_base(raw_seq[s - 2]))),
                                (-((s - 2) as i64), norm_nt(complement_base(raw_seq[s - 3]))),
                                (-((s - 3) as i64), norm_nt(complement_base(raw_seq[s - 4]))),
                            ])
                        } else {
                            None
                        }
                    }
                };
                if let Some(t3) = tail3 {
                    let un = ungapped.len();
                    if is_known_stop_triplet(t3[0].1, t3[1].1, t3[2].1)
                        && ungapped[un - 3] == t3[0].1
                        && ungapped[un - 2] == t3[1].1
                        && ungapped[un - 1] == t3[2].1
                    {
                        for (c, b) in t3 {
                            expected.push(ExpectedSlot::Real(c, b));
                        }
                        *stop_reconciled = true;
                    }
                }
            }
        }
    }

    if expected.len() != ungapped.len() {
        return Err(ScoreV2Error::Tamper(format!(
            "{} MSA ungapped length ({}) does not match GFF3 CDS length ({}) for '{}'",
            label,
            ungapped.len(),
            expected.len(),
            sid
        )));
    }

    let mut cols = Vec::with_capacity(msa_row.len());
    let mut u_idx = 0usize;
    let mut last_real_coord: Option<i64> = None;
    for &raw_b in msa_row {
        if is_gap_byte(raw_b) {
            cols.push(BaseProvenance::Gap);
            continue;
        }
        let ch = norm_nt(raw_b);
        match expected[u_idx] {
            ExpectedSlot::Pad => {
                if ch != b'N' && ch != b'!' {
                    return Err(ScoreV2Error::Tamper(format!(
                        "{} MSA fabricated non-pad base '{}' at frameshift pad slot {} for '{}'",
                        label, ch as char, u_idx, sid
                    )));
                }
                if count_pads {
                    *pad_slots_counted += 1;
                }
                cols.push(BaseProvenance::Pad);
            }
            ExpectedSlot::Real(coord, exp_base) => {
                if ch != exp_base {
                    return Err(ScoreV2Error::Tamper(format!(
                        "{} MSA mutated base for '{}' at genomic pos {}: MSA has '{}', raw input has '{}'",
                        label,
                        sid,
                        coord.abs(),
                        ch as char,
                        exp_base as char
                    )));
                }
                last_real_coord = Some(coord);
                cols.push(BaseProvenance::Real(coord));
            }
        }
        u_idx += 1;
    }

    let introns_1b = infer_introns_1b(&exons, &gff.introns_1b);
    let strand = if exons.is_empty() {
        None
    } else {
        Some(gff.strand)
    };
    Ok(ProjectedSeq {
        cols,
        strand,
        exons_1b: exons,
        introns_1b,
        frameshifts: gff.frameshifts.clone(),
        last_real_coord,
    })
}

fn project_without_gff(
    sid: &str,
    label: &str,
    raw_seq: &[u8],
    msa_row: &[u8],
    mafft_rc_hint: bool,
    cfg: &ScoreV2Config,
    stop_reconciled: &mut bool,
    pad_slots_counted: &mut usize,
    unoriented_flipped: &mut usize,
    is_pred: bool,
) -> Result<ProjectedSeq, ScoreV2Error> {
    let raw_len = raw_seq.len();
    let ungapped: Vec<u8> = msa_row
        .iter()
        .copied()
        .filter(|&b| !is_gap_byte(b))
        .map(norm_nt)
        .collect();

    if ungapped.is_empty() {
        return Ok(ProjectedSeq {
            cols: vec![BaseProvenance::Gap; msa_row.len()],
            strand: None,
            exons_1b: Vec::new(),
            introns_1b: Vec::new(),
            frameshifts: Vec::new(),
            last_real_coord: None,
        });
    }

    // Separate explicit '!' frameshift pads (e.g. MACSE) from real nucleotide characters.
    let real_ungapped: Vec<u8> = ungapped.iter().copied().filter(|&b| b != b'!').collect();
    if real_ungapped.is_empty() {
        return Err(ScoreV2Error::Tamper(format!(
            "{} MSA contains only pad symbols without genomic bases for '{}'",
            label, sid
        )));
    }

    let raw_rc = reverse_complement(raw_seq);
    let (strand, offset) = if mafft_rc_hint {
        match find_subslice(&raw_rc, &real_ungapped) {
            Some(off) => (Strand::Minus, off),
            None => {
                return Err(ScoreV2Error::Tamper(format!(
                    "{} MSA sequence '_R_{}' does not match reverse-complement of raw input",
                    label, sid
                )));
            }
        }
    } else if let Some(off) = find_subslice(raw_seq, &real_ungapped) {
        (Strand::Plus, off)
    } else if cfg.allow_unoriented {
        match find_subslice(&raw_rc, &real_ungapped) {
            Some(off) => {
                if is_pred {
                    *unoriented_flipped += 1;
                }
                (Strand::Minus, off)
            }
            None => {
                return Err(ScoreV2Error::Tamper(format!(
                    "{} MSA sequence '{}' does not match raw input on either strand (mutated or fabricated bases)",
                    label, sid
                )));
            }
        }
    } else {
        return Err(ScoreV2Error::Tamper(format!(
            "{} MSA sequence '{}' does not match raw input on '+' strand (mutated bases or unannotated reverse-complement)",
            label, sid
        )));
    };

    if offset == 0 && real_ungapped.len() + 3 == raw_len {
        let target = if strand == Strand::Plus {
            raw_seq
        } else {
            &raw_rc
        };
        if is_known_stop_triplet(target[raw_len - 3], target[raw_len - 2], target[raw_len - 1]) {
            *stop_reconciled = true;
        }
    }

    let mut cols = Vec::with_capacity(msa_row.len());
    let mut k = 0usize;
    let mut last_real_coord: Option<i64> = None;
    for &raw_b in msa_row {
        if is_gap_byte(raw_b) {
            cols.push(BaseProvenance::Gap);
            continue;
        }
        let ch = norm_nt(raw_b);
        if ch == b'!' {
            if is_pred {
                *pad_slots_counted += 1;
            }
            cols.push(BaseProvenance::Pad);
            continue;
        }
        let coord = match strand {
            Strand::Plus => (offset + k + 1) as i64,
            Strand::Minus => -((raw_len - (offset + k)) as i64),
        };
        last_real_coord = Some(coord);
        cols.push(BaseProvenance::Real(coord));
        k += 1;
    }

    let (ex_s, ex_e) = match strand {
        Strand::Plus => (offset + 1, offset + real_ungapped.len()),
        Strand::Minus => (raw_len - (offset + real_ungapped.len()) + 1, raw_len - offset),
    };

    Ok(ProjectedSeq {
        cols,
        strand: Some(strand),
        exons_1b: vec![(ex_s, ex_e)],
        introns_1b: Vec::new(),
        frameshifts: Vec::new(),
        last_real_coord,
    })
}

fn codon_cell_at(row: &[BaseProvenance], col_start: usize, n_cols: usize) -> Option<CodonCellKey> {
    let mut coords = [None; 3];
    let mut any_real = false;
    let mut gap_mask = 0u8;
    for s in 0..3 {
        let prov = if col_start + s < n_cols {
            row[col_start + s]
        } else {
            BaseProvenance::Gap
        };
        match prov {
            BaseProvenance::Real(c) => {
                coords[s] = Some(c);
                any_real = true;
            }
            BaseProvenance::Pad => {
                coords[s] = None;
            }
            BaseProvenance::Gap => {
                coords[s] = None;
                gap_mask |= 1 << s;
            }
        }
    }
    if !any_real {
        return None;
    }
    if gap_mask == 0 {
        Some(CodonCellKey::Token(coords))
    } else {
        Some(CodonCellKey::FrameBroken(coords, gap_mask))
    }
}

fn max_bipartite_matching(n_left: usize, n_right: usize, adj: &[Vec<usize>]) -> usize {
    fn dfs(u: usize, adj: &[Vec<usize>], match_r: &mut [Option<usize>], vis: &mut [bool]) -> bool {
        for &v in &adj[u] {
            if vis[v] {
                continue;
            }
            vis[v] = true;
            if match_r[v].is_none() || dfs(match_r[v].unwrap(), adj, match_r, vis) {
                match_r[v] = Some(u);
                return true;
            }
        }
        false
    }

    let mut match_r = vec![None; n_right];
    let mut matched = 0usize;
    for u in 0..n_left {
        let mut vis = vec![false; n_right];
        if dfs(u, adj, &mut match_r, &mut vis) {
            matched += 1;
        }
    }
    matched
}

/// Evaluates a predicted coding/genomic MSA (and optional GFF3) against raw input sequences and
/// ground-truth reference MSA/GFF3 with tamper-proof genomic provenance verification and zero
/// reference-CDS masking on primary `e2e_*` metrics.
pub fn score_v2(
    raw_input: &[(String, Vec<u8>)],
    ref_msa: &[(String, Vec<u8>)],
    ref_gff: Option<&[ParsedGffGene]>,
    pred_msa: &[(String, Vec<u8>)],
    pred_gff: Option<&[ParsedGffGene]>,
    cfg: &ScoreV2Config,
) -> Result<ScoreV2Report, ScoreV2Error> {
    if raw_input.is_empty() {
        return Err(ScoreV2Error::InvalidInput("raw_input is empty".into()));
    }
    if ref_msa.is_empty() {
        return Err(ScoreV2Error::InvalidInput("ref_msa is empty".into()));
    }
    if pred_msa.is_empty() {
        return Err(ScoreV2Error::InvalidInput("pred_msa is empty".into()));
    }

    // 1. Validate raw_input uniqueness and normalize bases.
    let mut raw_map: BTreeMap<String, Vec<u8>> = BTreeMap::new();
    for (id, seq) in raw_input {
        if raw_map.contains_key(id) {
            return Err(ScoreV2Error::InvalidInput(format!(
                "Duplicate sequence ID '{}' in raw_input",
                id
            )));
        }
        let norm: Vec<u8> = seq.iter().copied().map(norm_nt).collect();
        raw_map.insert(id.clone(), norm);
    }

    // 2. Validate ref_msa rectangularity, uniqueness, and membership in raw_input.
    let ref_ncols = ref_msa[0].1.len();
    if ref_ncols == 0 {
        return Err(ScoreV2Error::InvalidInput("ref_msa has 0 columns".into()));
    }
    let mut ref_rows: BTreeMap<String, &[u8]> = BTreeMap::new();
    for (id, seq) in ref_msa {
        if seq.len() != ref_ncols {
            return Err(ScoreV2Error::InvalidInput(format!(
                "ref_msa row '{}' length {} != {}",
                id,
                seq.len(),
                ref_ncols
            )));
        }
        if !raw_map.contains_key(id) {
            return Err(ScoreV2Error::Tamper(format!(
                "ref_msa contains unknown sequence ID '{}' not in raw_input",
                id
            )));
        }
        if ref_rows.insert(id.clone(), seq.as_slice()).is_some() {
            return Err(ScoreV2Error::InvalidInput(format!(
                "Duplicate sequence ID '{}' in ref_msa",
                id
            )));
        }
    }

    // 3. Validate pred_msa rectangularity, strip MAFFT '_R_' prefix when matching raw_input,
    //    and enforce uniqueness + membership in raw_input.
    let pred_ncols = pred_msa[0].1.len();
    if pred_ncols == 0 {
        return Err(ScoreV2Error::InvalidInput("pred_msa has 0 columns".into()));
    }
    let mut pred_rows: BTreeMap<String, (&[u8], bool)> = BTreeMap::new();
    for (id, seq) in pred_msa {
        if seq.len() != pred_ncols {
            return Err(ScoreV2Error::InvalidInput(format!(
                "pred_msa row '{}' length {} != {}",
                id,
                seq.len(),
                pred_ncols
            )));
        }
        let (norm_id, mafft_rc) = normalize_seq_id(id, &raw_map);
        if !raw_map.contains_key(&norm_id) {
            return Err(ScoreV2Error::Tamper(format!(
                "pred_msa contains unknown sequence ID '{}' not in raw_input",
                id
            )));
        }
        if pred_rows.insert(norm_id.clone(), (seq.as_slice(), mafft_rc)).is_some() {
            return Err(ScoreV2Error::Tamper(format!(
                "Duplicate sequence ID '{}' in pred_msa",
                norm_id
            )));
        }
    }

    // Build deterministic GFF lookup maps.
    let mut ref_gff_map: BTreeMap<String, &ParsedGffGene> = BTreeMap::new();
    if let Some(genes) = ref_gff {
        for g in genes {
            if !raw_map.contains_key(&g.seq_id) {
                return Err(ScoreV2Error::Tamper(format!(
                    "ref_gff contains unknown sequence ID '{}' not in raw_input",
                    g.seq_id
                )));
            }
            if ref_gff_map.insert(g.seq_id.clone(), g).is_some() {
                return Err(ScoreV2Error::InvalidInput(format!(
                    "Duplicate sequence ID '{}' in ref_gff",
                    g.seq_id
                )));
            }
        }
    }

    let mut pred_gff_map: BTreeMap<String, &ParsedGffGene> = BTreeMap::new();
    if let Some(genes) = pred_gff {
        for g in genes {
            let (norm_id, _) = normalize_seq_id(&g.seq_id, &raw_map);
            if !raw_map.contains_key(&norm_id) {
                return Err(ScoreV2Error::Tamper(format!(
                    "pred_gff contains unknown sequence ID '{}' not in raw_input",
                    g.seq_id
                )));
            }
            if pred_gff_map.insert(norm_id.clone(), g).is_some() {
                return Err(ScoreV2Error::Tamper(format!(
                    "Duplicate sequence ID '{}' in pred_gff",
                    norm_id
                )));
            }
        }
    }

    // Canonical sorted sequence order over all raw_input sequences (exhaustive coverage!).
    let cohort_ids: Vec<String> = raw_map.keys().cloned().collect();
    let n_seqs = cohort_ids.len();

    let mut sanity = SanityChecks {
        tamper_passed: true,
        format_frame_invariant: false,
        stop_codon_reconciled: false,
        pad_slots_excluded: 0,
        unoriented_flipped_seqs: 0,
        notes: Vec::new(),
    };

    // 4. Project every sequence in ref_msa and pred_msa to verified signed genomic coordinates.
    let mut ref_proj: Vec<ProjectedSeq> = Vec::with_capacity(n_seqs);
    let mut pred_proj: Vec<ProjectedSeq> = Vec::with_capacity(n_seqs);
    let mut missing_pred_seqs = 0usize;

    for sid in &cohort_ids {
        let raw_seq = &raw_map[sid];

        let r_proj = match ref_rows.get(sid) {
            Some(&row) => {
                if let Some(&rg) = ref_gff_map.get(sid) {
                    project_with_gff(
                        sid,
                        "Reference",
                        raw_seq,
                        row,
                        rg,
                        cfg,
                        &mut sanity.stop_codon_reconciled,
                        &mut sanity.pad_slots_excluded,
                        false,
                    )?
                } else {
                    project_without_gff(
                        sid,
                        "Reference",
                        raw_seq,
                        row,
                        false,
                        cfg,
                        &mut sanity.stop_codon_reconciled,
                        &mut sanity.pad_slots_excluded,
                        &mut sanity.unoriented_flipped_seqs,
                        false,
                    )?
                }
            }
            None => ProjectedSeq {
                cols: vec![BaseProvenance::Gap; ref_ncols],
                strand: None,
                exons_1b: Vec::new(),
                introns_1b: Vec::new(),
                frameshifts: Vec::new(),
                last_real_coord: None,
            },
        };
        ref_proj.push(r_proj);

        let p_proj = match pred_rows.get(sid) {
            Some(&(row, mafft_rc)) => {
                if let Some(&pg) = pred_gff_map.get(sid) {
                    project_with_gff(
                        sid,
                        "Predicted",
                        raw_seq,
                        row,
                        pg,
                        cfg,
                        &mut sanity.stop_codon_reconciled,
                        &mut sanity.pad_slots_excluded,
                        true,
                    )?
                } else {
                    project_without_gff(
                        sid,
                        "Predicted",
                        raw_seq,
                        row,
                        mafft_rc,
                        cfg,
                        &mut sanity.stop_codon_reconciled,
                        &mut sanity.pad_slots_excluded,
                        &mut sanity.unoriented_flipped_seqs,
                        true,
                    )?
                }
            }
            None => {
                missing_pred_seqs += 1;
                ProjectedSeq {
                    cols: vec![BaseProvenance::Gap; pred_ncols],
                    strand: None,
                    exons_1b: Vec::new(),
                    introns_1b: Vec::new(),
                    frameshifts: Vec::new(),
                    last_real_coord: None,
                }
            }
        };
        pred_proj.push(p_proj);
    }

    if missing_pred_seqs > 0 {
        sanity.notes.push(format!(
            "{} sequence(s) from raw_input missing from pred_msa (scored as empty)",
            missing_pred_seqs
        ));
    }

    // 5. Nucleotide SP, Gap-Aware Homology SP, TC-Full, TC(>=2), Conditional NT SP,
    //    Discovery NT F1, and In-Frame Codon Accuracy in O(N * C) time & O(sum L_s) memory.
    let n_words = (n_seqs + 63) / 64;
    let mut ref_coord_to_col: Vec<BTreeMap<i64, u32>> = vec![BTreeMap::new(); n_seqs];
    let mut ref_frame_map: Vec<BTreeMap<i64, u8>> = vec![BTreeMap::new(); n_seqs];
    let mut ref_occ: Vec<Vec<u64>> = vec![vec![0u64; n_words]; ref_ncols];
    let mut ref_cols_full: BTreeSet<Vec<(u32, i64)>> = BTreeSet::new();
    let mut ref_cols_ge2: BTreeSet<Vec<(u32, i64)>> = BTreeSet::new();

    let mut ref_nt_pairs = 0usize;
    let mut ref_hom_total = 0usize;
    let mut ref_real_nt_total = 0usize;

    for rc in 0..ref_ncols {
        let mut col_vec: Vec<(u32, i64)> = Vec::new();
        for sidx in 0..n_seqs {
            if let BaseProvenance::Real(coord) = ref_proj[sidx].cols[rc] {
                if ref_coord_to_col[sidx].insert(coord, rc as u32).is_some() {
                    return Err(ScoreV2Error::Tamper(format!(
                        "Duplicate genomic coordinate {} in reference MSA for '{}'",
                        coord.abs(),
                        cohort_ids[sidx]
                    )));
                }
                ref_frame_map[sidx].insert(coord, (rc % 3) as u8);
                ref_occ[rc][sidx / 64] |= 1u64 << (sidx % 64);
                col_vec.push((sidx as u32, coord));
                ref_real_nt_total += 1;
            }
        }
        let k = col_vec.len();
        if k > 0 {
            let pairs_c = k * (k - 1) / 2;
            ref_nt_pairs += pairs_c;
            ref_hom_total += pairs_c + k * (n_seqs - k);
            if k >= 2 {
                ref_cols_ge2.insert(col_vec.clone());
            }
            ref_cols_full.insert(col_vec);
        }
    }

    let mut pred_seen_coords: Vec<BTreeSet<i64>> = vec![BTreeSet::new(); n_seqs];
    let mut pred_cols_full: BTreeSet<Vec<(u32, i64)>> = BTreeSet::new();
    let mut pred_cols_ge2: BTreeSet<Vec<(u32, i64)>> = BTreeSet::new();

    let mut pred_nt_pairs = 0usize;
    let mut pred_nt_pairs_cond = 0usize;
    let mut tp_nt_pairs = 0usize;
    let mut pred_hom_total = 0usize;
    let mut tp_hom_gaps = 0usize;
    let mut pred_real_nt_total = 0usize;
    let mut tp_disc_nt = 0usize;
    let mut tp_in_frame_nt = 0usize;

    let mut pred_occ_pc = vec![0u64; n_words];
    for pc in 0..pred_ncols {
        for w in &mut pred_occ_pc {
            *w = 0;
        }
        let mut col_vec: Vec<(u32, i64)> = Vec::new();
        let mut rc_counts: BTreeMap<u32, usize> = BTreeMap::new();
        let mut k_cond = 0usize;
        let pred_frame = (pc % 3) as u8;

        for sidx in 0..n_seqs {
            if let BaseProvenance::Real(coord) = pred_proj[sidx].cols[pc] {
                if !pred_seen_coords[sidx].insert(coord) {
                    return Err(ScoreV2Error::Tamper(format!(
                        "Duplicate genomic coordinate {} in predicted MSA for '{}'",
                        coord.abs(),
                        cohort_ids[sidx]
                    )));
                }
                pred_occ_pc[sidx / 64] |= 1u64 << (sidx % 64);
                col_vec.push((sidx as u32, coord));
                pred_real_nt_total += 1;

                if let Some(&rc) = ref_coord_to_col[sidx].get(&coord) {
                    tp_disc_nt += 1;
                    k_cond += 1;
                    *rc_counts.entry(rc).or_insert(0) += 1;
                    if let Some(&rf) = ref_frame_map[sidx].get(&coord) {
                        if rf == pred_frame {
                            tp_in_frame_nt += 1;
                        }
                    }
                }
            }
        }

        let k = col_vec.len();
        if k > 0 {
            let pairs_c = k * (k - 1) / 2;
            pred_nt_pairs += pairs_c;
            pred_hom_total += pairs_c + k * (n_seqs - k);
            if k_cond >= 2 {
                pred_nt_pairs_cond += k_cond * (k_cond - 1) / 2;
            }
            for (rc, m) in rc_counts {
                if m >= 2 {
                    tp_nt_pairs += m * (m - 1) / 2;
                }
                let mut union_pop = 0usize;
                let r_bits = &ref_occ[rc as usize];
                for w in 0..n_words {
                    union_pop += (r_bits[w] | pred_occ_pc[w]).count_ones() as usize;
                }
                tp_hom_gaps += m * (n_seqs - union_pop);
            }
            if k >= 2 {
                pred_cols_ge2.insert(col_vec.clone());
            }
            pred_cols_full.insert(col_vec);
        }
    }

    let disc_nt = MetricF1::from_counts(tp_disc_nt, pred_real_nt_total, ref_real_nt_total);
    let in_frame_codon = MetricF1::from_counts(tp_in_frame_nt, pred_real_nt_total, ref_real_nt_total);

    let (
        e2e_nt_sp,
        e2e_hom_sp,
        cond_true_cds_nt_sp,
        e2e_tc_full,
        e2e_tc_full_f1,
        e2e_tc_ge2,
        e2e_tc_ge2_f1,
    ) = if n_seqs >= 2 {
        let nt_sp = MetricF1::from_counts(tp_nt_pairs, pred_nt_pairs, ref_nt_pairs);
        let hom_sp = MetricF1::from_counts(tp_nt_pairs + tp_hom_gaps, pred_hom_total, ref_hom_total);
        let cond_nt = MetricF1::from_counts(tp_nt_pairs, pred_nt_pairs_cond, ref_nt_pairs);

        let tp_tc_full = ref_cols_full.intersection(&pred_cols_full).count();
        let tc_full_m = MetricF1::from_counts(tp_tc_full, pred_cols_full.len(), ref_cols_full.len());
        let tc_full = if ref_cols_full.is_empty() {
            if pred_cols_full.is_empty() {
                1.0
            } else {
                0.0
            }
        } else {
            tc_full_m.recall
        };

        let tp_tc_ge2 = ref_cols_ge2.intersection(&pred_cols_ge2).count();
        let tc_ge2_m = MetricF1::from_counts(tp_tc_ge2, pred_cols_ge2.len(), ref_cols_ge2.len());
        let tc_ge2 = if ref_cols_ge2.is_empty() {
            if pred_cols_ge2.is_empty() {
                1.0
            } else {
                0.0
            }
        } else {
            tc_ge2_m.recall
        };

        (
            Some(nt_sp),
            Some(hom_sp),
            Some(cond_nt),
            Some(tc_full),
            Some(tc_full_m.f1),
            Some(tc_ge2),
            Some(tc_ge2_m.f1),
        )
    } else {
        (None, None, None, None, None, None, None)
    };

    // 6. Codon-level Pairwise SP (`e2e_codon_sp` and `cond_true_cds_codon_sp`) using
    //    `[Option<i64>; 3]` signed coordinates per codon token (non-fabricating pad handling).
    let (e2e_codon_sp, cond_true_cds_codon_sp) = if n_seqs >= 2 {
        let ref_codon_cols = (ref_ncols + 2) / 3;
        let pred_codon_cols = (pred_ncols + 2) / 3;

        let mut ref_codon_to_col: Vec<BTreeMap<CodonCellKey, u32>> = vec![BTreeMap::new(); n_seqs];
        let mut ref_codon_pairs = 0usize;
        for rck in 0..ref_codon_cols {
            let mut k = 0usize;
            for sidx in 0..n_seqs {
                if let Some(cell) = codon_cell_at(&ref_proj[sidx].cols, rck * 3, ref_ncols) {
                    ref_codon_to_col[sidx].insert(cell, rck as u32);
                    k += 1;
                }
            }
            if k >= 2 {
                ref_codon_pairs += k * (k - 1) / 2;
            }
        }

        let mut pred_codon_pairs = 0usize;
        let mut pred_codon_pairs_cond = 0usize;
        let mut tp_codon_pairs = 0usize;
        for pck in 0..pred_codon_cols {
            let mut k = 0usize;
            let mut k_cond = 0usize;
            let mut rck_counts: BTreeMap<u32, usize> = BTreeMap::new();
            for sidx in 0..n_seqs {
                if let Some(cell) = codon_cell_at(&pred_proj[sidx].cols, pck * 3, pred_ncols) {
                    k += 1;
                    if let Some(&rck) = ref_codon_to_col[sidx].get(&cell) {
                        k_cond += 1;
                        *rck_counts.entry(rck).or_insert(0) += 1;
                    }
                }
            }
            if k >= 2 {
                pred_codon_pairs += k * (k - 1) / 2;
            }
            if k_cond >= 2 {
                pred_codon_pairs_cond += k_cond * (k_cond - 1) / 2;
            }
            for (_, m) in rck_counts {
                if m >= 2 {
                    tp_codon_pairs += m * (m - 1) / 2;
                }
            }
        }

        (
            Some(MetricF1::from_counts(
                tp_codon_pairs,
                pred_codon_pairs,
                ref_codon_pairs,
            )),
            Some(MetricF1::from_counts(
                tp_codon_pairs,
                pred_codon_pairs_cond,
                ref_codon_pairs,
            )),
        )
    } else {
        (None, None)
    };

    // 7. Gene Discovery Metrics (Exon strict & stop-tolerant, Splice Junction, Start, Stop, Strand, Gene Exact).
    let mut ref_exons_total = 0usize;
    let mut pred_exons_total = 0usize;
    let mut tp_exon_strict = 0usize;
    let mut tp_exon_stop_tol = 0usize;

    let mut ref_introns_set: BTreeSet<(usize, u8, usize, usize)> = BTreeSet::new();
    let mut pred_introns_set: BTreeSet<(usize, u8, usize, usize)> = BTreeSet::new();

    let mut n_ref_genes = 0usize;
    let mut strand_ok = 0usize;
    let mut start_ok = 0usize;
    let mut stop_ok = 0usize;
    let mut gene_exact_ok = 0usize;

    for sidx in 0..n_seqs {
        let rp = &ref_proj[sidx];
        let pp = &pred_proj[sidx];

        ref_exons_total += rp.exons_1b.len();
        pred_exons_total += pp.exons_1b.len();

        if let Some(rst) = rp.strand {
            let rk = strand_key(rst);
            for &(is, ie) in &rp.introns_1b {
                ref_introns_set.insert((sidx, rk, is, ie));
            }
        }
        if let Some(pst) = pp.strand {
            let pk = strand_key(pst);
            for &(is, ie) in &pp.introns_1b {
                pred_introns_set.insert((sidx, pk, is, ie));
            }
        }

        if rp.exons_1b.is_empty() {
            continue;
        }
        let rst = match rp.strand {
            Some(s) => s,
            None => continue,
        };
        n_ref_genes += 1;

        if pp.exons_1b.is_empty() {
            continue;
        }
        let pst = match pp.strand {
            Some(s) => s,
            None => continue,
        };
        if rst != pst {
            continue;
        }
        strand_ok += 1;

        // 5' start coordinate exactness
        let ref_5p = match rst {
            Strand::Plus => rp.exons_1b.first().unwrap().0,
            Strand::Minus => rp.exons_1b.last().unwrap().1,
        };
        let pred_5p = match pst {
            Strand::Plus => pp.exons_1b.first().unwrap().0,
            Strand::Minus => pp.exons_1b.last().unwrap().1,
        };
        if ref_5p == pred_5p {
            start_ok += 1;
        }

        // 3' stop coordinate exactness
        let stop_matched = match cfg.stop_policy {
            StopPolicy::Strict => {
                let ref_3p = match rst {
                    Strand::Plus => rp.exons_1b.last().unwrap().1,
                    Strand::Minus => rp.exons_1b.first().unwrap().0,
                };
                let pred_3p = match pst {
                    Strand::Plus => pp.exons_1b.last().unwrap().1,
                    Strand::Minus => pp.exons_1b.first().unwrap().0,
                };
                ref_3p == pred_3p
            }
            StopPolicy::Reconcile | StopPolicy::Exclude => {
                rp.last_real_coord.is_some() && rp.last_real_coord == pp.last_real_coord
            }
        };
        if stop_matched {
            stop_ok += 1;
        }

        // Exon matching: strict vs 3-bp terminal stop reconciliation
        let r_set: BTreeSet<(usize, usize)> = rp.exons_1b.iter().copied().collect();
        let p_set: BTreeSet<(usize, usize)> = pp.exons_1b.iter().copied().collect();
        let strict_hits = r_set.intersection(&p_set).count();
        tp_exon_strict += strict_hits;

        let ref_term_idx = match rst {
            Strand::Plus => rp.exons_1b.len() - 1,
            Strand::Minus => 0,
        };
        let pred_term_idx = match pst {
            Strand::Plus => pp.exons_1b.len() - 1,
            Strand::Minus => 0,
        };
        let mut pred_used = vec![false; pp.exons_1b.len()];
        let mut tol_hits = 0usize;
        // Exact matches first so they never get stolen by a tolerant match.
        for &(rs, re) in &rp.exons_1b {
            for (pi, &(ps, pe)) in pp.exons_1b.iter().enumerate() {
                if !pred_used[pi] && rs == ps && re == pe {
                    pred_used[pi] = true;
                    tol_hits += 1;
                    break;
                }
            }
        }
        // Check 3' terminal exon 3-bp stop reconciliation if not already exact-matched.
        if !pred_used[pred_term_idx] {
            let (rs, re) = rp.exons_1b[ref_term_idx];
            let ref_already_exact = p_set.contains(&(rs, re));
            if !ref_already_exact {
                let (ps, pe) = pp.exons_1b[pred_term_idx];
                let stop_tol_ok = match rst {
                    Strand::Plus => rs == ps && (re as isize - pe as isize).abs() == 3,
                    Strand::Minus => re == pe && (rs as isize - ps as isize).abs() == 3,
                };
                if stop_tol_ok {
                    pred_used[pred_term_idx] = true;
                    tol_hits += 1;
                }
            }
        }
        tp_exon_stop_tol += tol_hits;

        let all_exons_ok = match cfg.stop_policy {
            StopPolicy::Strict => {
                rp.exons_1b.len() == pp.exons_1b.len() && strict_hits == rp.exons_1b.len()
            }
            StopPolicy::Reconcile | StopPolicy::Exclude => {
                rp.exons_1b.len() == pp.exons_1b.len() && tol_hits == rp.exons_1b.len()
            }
        };
        if all_exons_ok {
            gene_exact_ok += 1;
        }
    }

    let exon_strict = MetricF1::from_counts(tp_exon_strict, pred_exons_total, ref_exons_total);
    let exon_stop_tol = MetricF1::from_counts(tp_exon_stop_tol, pred_exons_total, ref_exons_total);
    let tp_introns = ref_introns_set.intersection(&pred_introns_set).count();
    let ref_intron_count = ref_introns_set.len();
    let pred_intron_count = pred_introns_set.len();
    let fp_intron_count = pred_intron_count.saturating_sub(tp_introns);
    let splice_junction = if ref_intron_count > 0 {
        Some(MetricF1::from_counts(
            tp_introns,
            pred_intron_count,
            ref_intron_count,
        ))
    } else {
        None
    };

    let denom_genes = n_ref_genes.max(1) as f64;
    let strand_acc = if n_ref_genes == 0 {
        1.0
    } else {
        strand_ok as f64 / denom_genes
    };
    let start_exact_acc = if n_ref_genes == 0 {
        1.0
    } else {
        start_ok as f64 / denom_genes
    };
    let stop_exact_acc = if n_ref_genes == 0 {
        1.0
    } else {
        stop_ok as f64 / denom_genes
    };
    let gene_exact_acc = if n_ref_genes == 0 {
        1.0
    } else {
        gene_exact_ok as f64 / denom_genes
    };

    // 8. Frameshift Localization & 4-Class {+1, +2, -1, -2} Maximum-Cardinality Bipartite Matching.
    let mut ref_fs_count = 0usize;
    let mut pred_fs_count = 0usize;
    let mut tp_fs_d0 = 0usize;
    let mut tp_fs_d2 = 0usize;
    let mut pos_matched_d2 = 0usize;
    let tol_bp = (cfg.fs_tol_codons * 3) as isize;

    for sidx in 0..n_seqs {
        let rfs = &ref_proj[sidx].frameshifts;
        let pfs = &pred_proj[sidx].frameshifts;
        ref_fs_count += rfs.len();
        pred_fs_count += pfs.len();
        if rfs.is_empty() || pfs.is_empty() {
            continue;
        }
        if ref_proj[sidx].strand != pred_proj[sidx].strand {
            continue;
        }

        let mut adj_d0 = vec![Vec::new(); rfs.len()];
        let mut adj_d2 = vec![Vec::new(); rfs.len()];
        let mut adj_pos = vec![Vec::new(); rfs.len()];

        for (u, r) in rfs.iter().enumerate() {
            for (v, p) in pfs.iter().enumerate() {
                let dist_bp = (r.start_1b as isize - p.start_1b as isize).abs();
                if dist_bp <= tol_bp {
                    adj_pos[u].push(v);
                    if r.shift == p.shift {
                        adj_d2[u].push(v);
                        if dist_bp == 0 {
                            adj_d0[u].push(v);
                        }
                    }
                }
            }
        }

        tp_fs_d0 += max_bipartite_matching(rfs.len(), pfs.len(), &adj_d0);
        tp_fs_d2 += max_bipartite_matching(rfs.len(), pfs.len(), &adj_d2);
        pos_matched_d2 += max_bipartite_matching(rfs.len(), pfs.len(), &adj_pos);
    }

    let fp_fs_count = pred_fs_count.saturating_sub(tp_fs_d2);
    let fs_pos_f1_d0 = if ref_fs_count > 0 {
        Some(MetricF1::from_counts(tp_fs_d0, pred_fs_count, ref_fs_count))
    } else {
        None
    };
    let fs_pos_f1_d2 = if ref_fs_count > 0 {
        Some(MetricF1::from_counts(tp_fs_d2, pred_fs_count, ref_fs_count))
    } else {
        None
    };
    let fs_class_acc = if ref_fs_count == 0 {
        None
    } else if pos_matched_d2 > 0 {
        Some((tp_fs_d2 as f64 / pos_matched_d2 as f64).min(1.0))
    } else {
        Some(0.0)
    };

    // 9. Format sanity check (`gap_len % 3 == 0` demoted from headline to sanity_checks).
    let e2e_frame_pres = if cfg.is_codon_msa {
        compute_frame_preservation(pred_msa)
    } else {
        1.0
    };
    sanity.format_frame_invariant = (e2e_frame_pres - 1.0).abs() < 1e-12;
    if !sanity.format_frame_invariant {
        sanity.notes.push(format!(
            "format_frame_invariant violated (gap_mod3_ratio={:.4})",
            e2e_frame_pres
        ));
    }

    Ok(ScoreV2Report {
        schema_version: "codexa-score-v2.1".to_string(),
        n_seqs,
        e2e_nt_sp,
        e2e_hom_sp,
        e2e_codon_sp,
        e2e_tc_full,
        e2e_tc_full_f1,
        e2e_tc_ge2,
        e2e_tc_ge2_f1,
        e2e_frame_pres,
        cond_true_cds_nt_sp,
        cond_true_cds_codon_sp,
        disc_nt,
        exon_strict,
        exon_stop_tol,
        splice_junction,
        ref_intron_count,
        pred_intron_count,
        fp_intron_count,
        start_exact_acc,
        stop_exact_acc,
        strand_acc,
        gene_exact_acc,
        in_frame_codon,
        fs_pos_f1_d0,
        fs_pos_f1_d2,
        fs_class_acc,
        ref_fs_count,
        pred_fs_count,
        fp_fs_count,
        sanity_checks: sanity,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mk_gene(
        seq_id: &str,
        strand: Strand,
        exons: Vec<(usize, usize)>,
        fs: Vec<ParsedGffFrameshift>,
        stop_incl: Option<bool>,
    ) -> ParsedGffGene {
        let mut introns = Vec::new();
        for w in exons.windows(2) {
            if w[1].0 > w[0].1 + 1 {
                introns.push((w[0].1 + 1, w[1].0 - 1));
            }
        }
        ParsedGffGene {
            seq_id: seq_id.to_string(),
            strand,
            cds_exons_1b: exons,
            introns_1b: introns,
            frameshifts: fs,
            stop_codon_included: stop_incl,
        }
    }

    #[test]
    fn test_score_v2_identity_and_stop_reconcile() {
        let s1 = b"CCCATGAAAGGGTTTTAAAGT".to_vec(); // CDS 4..=18 (15 bp incl TAA), sense 4..=15 (12 bp)
        let s2 = reverse_complement(&s1);
        let raw = vec![("s1".to_string(), s1.clone()), ("s2".to_string(), s2)];
        let msa = vec![
            ("s1".to_string(), b"ATGAAAGGGTTT".to_vec()),
            ("s2".to_string(), b"ATGAAAGGGTTT".to_vec()),
        ];
        let l = s1.len();
        let ref_gff = vec![
            mk_gene("s1", Strand::Plus, vec![(4, 18)], vec![], Some(true)),
            mk_gene(
                "s2",
                Strand::Minus,
                vec![(l - 18 + 1, l - 4 + 1)],
                vec![],
                Some(true),
            ),
        ];
        let cfg = ScoreV2Config::default();
        let rep = score_v2(&raw, &msa, Some(&ref_gff), &msa, Some(&ref_gff), &cfg).unwrap();
        assert!(rep.sanity_checks.tamper_passed);
        assert!(rep.sanity_checks.stop_codon_reconciled);
        assert!((rep.e2e_nt_sp.unwrap().f1 - 1.0).abs() < 1e-12);
        assert!((rep.e2e_hom_sp.unwrap().f1 - 1.0).abs() < 1e-12);
        assert!((rep.e2e_codon_sp.unwrap().f1 - 1.0).abs() < 1e-12);
        assert!((rep.e2e_tc_full.unwrap() - 1.0).abs() < 1e-12);
        assert!((rep.e2e_tc_ge2_f1.unwrap() - 1.0).abs() < 1e-12);
        assert!((rep.disc_nt.f1 - 1.0).abs() < 1e-12);
        assert!((rep.gene_exact_acc - 1.0).abs() < 1e-12);
        assert!((rep.in_frame_codon.f1 - 1.0).abs() < 1e-12);
        // Intron-free & FS-free cohorts must report None (never 0/0 -> 1.0 inflation!)
        assert!(rep.splice_junction.is_none());
        assert_eq!(rep.ref_intron_count, 0);
        assert_eq!(rep.pred_intron_count, 0);
        assert_eq!(rep.fp_intron_count, 0);
        assert!(rep.fs_pos_f1_d2.is_none());
        assert!(rep.fs_class_acc.is_none());
        assert_eq!(rep.fp_fs_count, 0);

        // Strict stop policy rejects 3-bp length discrepancy as Tamper.
        let strict_cfg = ScoreV2Config {
            stop_policy: StopPolicy::Strict,
            ..ScoreV2Config::default()
        };
        let err = score_v2(&raw, &msa, Some(&ref_gff), &msa, Some(&ref_gff), &strict_cfg)
            .unwrap_err();
        assert_eq!(err.exit_code(), 2);
    }

    #[test]
    fn test_score_v2_tamper_rejected() {
        let s1 = b"ATGAAAGGGTTTTAA".to_vec();
        let raw = vec![("s1".to_string(), s1)];
        let ref_msa = vec![("s1".to_string(), b"ATGAAAGGGTTT".to_vec())];
        let bad_msa = vec![("s1".to_string(), b"ATGCAAGGGTTT".to_vec())];
        let ref_gff = vec![mk_gene("s1", Strand::Plus, vec![(1, 15)], vec![], Some(true))];
        let err = score_v2(
            &raw,
            &ref_msa,
            Some(&ref_gff),
            &bad_msa,
            Some(&ref_gff),
            &ScoreV2Config::default(),
        )
        .unwrap_err();
        assert_eq!(err.exit_code(), 2);
    }

    #[test]
    fn test_score_v2_unmasked_fp_and_singleton_penalties() {
        let s1 = b"ATGAAAGGGTTTTAA".to_vec();
        let s2 = b"CCCAAAGGGTTTTAA".to_vec();
        let raw = vec![("s1".to_string(), s1), ("s2".to_string(), s2)];
        let ref_msa = vec![
            ("s1".to_string(), b"ATGAAAGGGTTT".to_vec()),
            ("s2".to_string(), b"---AAAGGGTTT".to_vec()),
        ];
        let ref_gff = vec![
            mk_gene("s1", Strand::Plus, vec![(1, 15)], vec![], Some(true)),
            mk_gene("s2", Strand::Plus, vec![(4, 15)], vec![], Some(true)),
        ];
        let pred_msa = vec![
            ("s1".to_string(), b"---AAAGGGTTT".to_vec()),
            ("s2".to_string(), b"CCCAAAGGGTTT".to_vec()),
        ];
        let pred_gff = vec![
            mk_gene("s1", Strand::Plus, vec![(4, 15)], vec![], Some(true)),
            mk_gene("s2", Strand::Plus, vec![(1, 15)], vec![], Some(true)),
        ];
        let rep = score_v2(
            &raw,
            &ref_msa,
            Some(&ref_gff),
            &pred_msa,
            Some(&pred_gff),
            &ScoreV2Config::default(),
        )
        .unwrap();
        assert!((rep.e2e_nt_sp.unwrap().f1 - 1.0).abs() < 1e-12);
        assert!(rep.e2e_hom_sp.unwrap().recall < 0.85);
        assert!(rep.e2e_hom_sp.unwrap().precision < 0.85);
        assert!(rep.e2e_tc_full.unwrap() < 0.80);
        assert!((rep.start_exact_acc - 0.0).abs() < 1e-12);
    }

    #[test]
    fn test_score_v2_frameshift_4class_and_pad_mask() {
        // s1: -1 deletion at codon 1 (pad_mask 0b100 -> slot 2 is 'N')
        // s2: +1 insertion skipped at pos 4
        // s3: -2 deletion at codon 1 (pad_mask 0b110 -> slots 1,2 are 'N')
        // s4: +2 insertion skipped at pos 4..=5
        let raw = vec![
            ("s1".to_string(), b"ATGAAAGGTTTTAA".to_vec()),
            ("s2".to_string(), b"ATGCAAAGGGTTTTAA".to_vec()),
            ("s3".to_string(), b"ATGAGGGTTTTAA".to_vec()),
            ("s4".to_string(), b"ATGCCAAAGGGTTTTAA".to_vec()),
        ];
        let msa = vec![
            ("s1".to_string(), b"ATGAANAGGTTT".to_vec()),
            ("s2".to_string(), b"ATGAAAGGGTTT".to_vec()),
            ("s3".to_string(), b"ATGANNGGGTTT".to_vec()),
            ("s4".to_string(), b"ATGAAAGGGTTT".to_vec()),
        ];
        let fs1 = ParsedGffFrameshift {
            start_1b: 4,
            end_1b: 5,
            shift: -1,
            codon_index: 1,
            real_nt: 2,
            missing_nt: 1,
            pad_mask: 0b100,
            ambiguous_slot: false,
        };
        let fs2 = ParsedGffFrameshift {
            start_1b: 4,
            end_1b: 4,
            shift: 1,
            codon_index: 1,
            real_nt: 0,
            missing_nt: 0,
            pad_mask: 0,
            ambiguous_slot: false,
        };
        let fs3 = ParsedGffFrameshift {
            start_1b: 4,
            end_1b: 4,
            shift: -2,
            codon_index: 1,
            real_nt: 1,
            missing_nt: 2,
            pad_mask: 0b110,
            ambiguous_slot: false,
        };
        let fs4 = ParsedGffFrameshift {
            start_1b: 4,
            end_1b: 5,
            shift: 2,
            codon_index: 1,
            real_nt: 0,
            missing_nt: 0,
            pad_mask: 0,
            ambiguous_slot: false,
        };
        let gff = vec![
            mk_gene("s1", Strand::Plus, vec![(1, 14)], vec![fs1], Some(true)),
            mk_gene("s2", Strand::Plus, vec![(1, 16)], vec![fs2], Some(true)),
            mk_gene("s3", Strand::Plus, vec![(1, 13)], vec![fs3], Some(true)),
            mk_gene("s4", Strand::Plus, vec![(1, 17)], vec![fs4], Some(true)),
        ];
        let rep = score_v2(
            &raw,
            &msa,
            Some(&gff),
            &msa,
            Some(&gff),
            &ScoreV2Config::default(),
        )
        .unwrap();
        assert!(rep.sanity_checks.tamper_passed);
        assert_eq!(rep.sanity_checks.pad_slots_excluded, 3);
        assert!((rep.e2e_codon_sp.unwrap().f1 - 1.0).abs() < 1e-12);
        assert!((rep.fs_pos_f1_d0.unwrap().f1 - 1.0).abs() < 1e-12);
        assert!((rep.fs_pos_f1_d2.unwrap().f1 - 1.0).abs() < 1e-12);
        assert!((rep.fs_class_acc.unwrap() - 1.0).abs() < 1e-12);
        assert_eq!(rep.ref_fs_count, 4);
        assert_eq!(rep.pred_fs_count, 4);
        assert_eq!(rep.fp_fs_count, 0);
    }

    #[test]
    fn test_score_v2_mafft_rc_prefix_and_n1_single() {
        let s1 = b"CCCATGAAAGGGTTTTAAAGT".to_vec();
        let s2 = reverse_complement(&s1);
        let raw = vec![("s1".to_string(), s1.clone()), ("s2".to_string(), s2.clone())];
        let ref_msa = vec![
            ("s1".to_string(), b"ATGAAAGGGTTT".to_vec()),
            ("s2".to_string(), b"ATGAAAGGGTTT".to_vec()),
        ];
        let l = s1.len();
        let ref_gff = vec![
            mk_gene("s1", Strand::Plus, vec![(4, 18)], vec![], Some(true)),
            mk_gene(
                "s2",
                Strand::Minus,
                vec![(l - 18 + 1, l - 4 + 1)],
                vec![],
                Some(true),
            ),
        ];
        // MAFFT --adjustdirection outputs `_R_s2` on minus strand without GFF3
        let mafft_msa = vec![
            ("s1".to_string(), s1.clone()),
            ("_R_s2".to_string(), s1.clone()),
        ];
        let rep = score_v2(
            &raw,
            &ref_msa,
            Some(&ref_gff),
            &mafft_msa,
            None,
            &ScoreV2Config::default(),
        )
        .unwrap();
        assert!(rep.sanity_checks.tamper_passed);
        assert!((rep.strand_acc - 1.0).abs() < 1e-12);
        assert!((rep.disc_nt.recall - 1.0).abs() < 1e-12);
        assert!(rep.disc_nt.precision < 0.70);
        assert!(rep.e2e_nt_sp.unwrap().precision < 0.70);

        // N = 1 single-sequence evaluation: pairwise/column metrics MUST be None (C2 fix),
        // while single-sequence discovery metrics remain exact.
        let raw_n1 = vec![("s1".to_string(), s1)];
        let msa_n1 = vec![("s1".to_string(), b"ATGAAAGGGTTT".to_vec())];
        let gff_n1 = vec![mk_gene("s1", Strand::Plus, vec![(4, 18)], vec![], Some(true))];
        let rep_n1 = score_v2(
            &raw_n1,
            &msa_n1,
            Some(&gff_n1),
            &msa_n1,
            Some(&gff_n1),
            &ScoreV2Config::default(),
        )
        .unwrap();
        assert_eq!(rep_n1.n_seqs, 1);
        assert!(rep_n1.e2e_nt_sp.is_none());
        assert!(rep_n1.e2e_hom_sp.is_none());
        assert!(rep_n1.e2e_codon_sp.is_none());
        assert!(rep_n1.e2e_tc_full.is_none());
        assert!(rep_n1.e2e_tc_ge2_f1.is_none());
        assert!(rep_n1.splice_junction.is_none());
        assert!((rep_n1.disc_nt.f1 - 1.0).abs() < 1e-12);
    }
}
