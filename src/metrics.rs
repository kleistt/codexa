use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};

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
