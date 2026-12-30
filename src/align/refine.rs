//! Deterministic Tree-Edge Hybrid Refinement with Bounded High-Water-Mark (HWM) Floor
//! & Final Strictly-Monotonic Pure-Consistency Polish Sweep (`RT-08`, `Patch U2`, `Patch U4`).
//!
//! ZERO RNG anywhere in this module (legacy `XorShift64` completely eliminated).
//! Preserves backward-compatible v0.1 `compute_global_ea`, `compute_column_confidence`,
//! and `iterative_refinement` signatures for Wave B compilation.

use crate::align::consistency::SparsePostGraph;
use crate::align::felsenstein_profile::profile_profile_fb_rerooted;
use crate::align::mea_profile::{
    align_profiles_hybrid_v2, align_profiles_mea, Msa, SubProfile,
};
use crate::align::pair_hmm::SparsePosterior;
use crate::align::tree::GuideTree;
use crate::genetic_code::{CodonObs, DiscoveredGene, GeneticCode, NUM_AA};
use crate::models::linalg::ReversibleCtmc;
use crate::models::structure::StructuralProfile;

/// Computes exact global clade-weighted Balanced Expected Accuracy objective `J_cons(M)`
/// across all active edges of `SparsePostGraph` in deterministic canonical edge order.
pub fn compute_global_ea_v2(
    msa: &Msa,
    graph: &SparsePostGraph,
    seq_weights: &[f64],
    tau_match: f32,
) -> f64 {
    let n = msa.num_seqs();
    let n_cols = msa.num_cols();
    if n < 2 || n_cols == 0 || graph.edges.is_empty() {
        return 0.0;
    }

    let half_tau = 0.5 * (tau_match as f64);
    let mut total = 0.0f64;

    for (eid, &(x, y)) in graph.edges.iter().enumerate() {
        let wxy = seq_weights[x] * seq_weights[y];
        let p_xy = &graph.fwd[eid];
        let p_yx = &graph.rev[eid];
        let row_x = &msa.rows[x];
        let row_y = &msa.rows[y];

        let mut pair_sc = 0.0f64;
        for c in 0..n_cols {
            if let (Some(ix), Some(jy)) = (row_x[c], row_y[c]) {
                let p_match = p_xy.get_prob(ix as usize, jy);
                let u_pen = if half_tau > 0.0 {
                    half_tau * (p_xy.unaligned_f64(ix as usize) + p_yx.unaligned_f64(jy as usize))
                } else {
                    0.0
                };
                pair_sc += 2.0 * p_match - u_pen;
            }
        }
        total += wxy * pair_sc;
    }
    total
}

/// Computes per-column posterior reliability confidence `C(col) in [0.0, 1.0]` across all
/// active edges of `SparsePostGraph` in deterministic canonical edge order.
pub fn compute_column_confidence_v2(
    msa: &Msa,
    graph: &SparsePostGraph,
    seq_weights: &[f64],
) -> Vec<f32> {
    let n = msa.num_seqs();
    let n_cols = msa.num_cols();
    let mut conf = vec![1.0f32; n_cols];
    if n < 2 || n_cols == 0 {
        return conf;
    }

    let mut p_sums = vec![0.0f64; n_cols];
    let mut w_sums = vec![0.0f64; n_cols];

    for (eid, &(x, y)) in graph.edges.iter().enumerate() {
        let wxy = seq_weights[x] * seq_weights[y];
        let p_xy = &graph.fwd[eid];
        let row_x = &msa.rows[x];
        let row_y = &msa.rows[y];
        for c in 0..n_cols {
            if let (Some(ix), Some(jy)) = (row_x[c], row_y[c]) {
                p_sums[c] += wxy * p_xy.get_prob(ix as usize, jy);
                w_sums[c] += wxy;
            }
        }
    }

    for c in 0..n_cols {
        conf[c] = if w_sums[c] > 0.0 {
            (p_sums[c] / w_sums[c]).clamp(0.0, 1.0) as f32
        } else {
            0.5
        };
    }
    conf
}

/// Diagnostic trace of `iterative_refinement_v2` exposing HWM tracking and strict
/// final-sweep monotonicity for automated verification (`RT-08`).
#[derive(Clone, Debug)]
pub struct RefinementTraceV2 {
    pub initial_cons_ea: f64,
    pub high_water_mark_ea: f64,
    pub hybrid_step_cons_ea: Vec<f64>,
    pub polish_step_cons_ea: Vec<f64>,
    pub final_cons_ea: f64,
    pub hybrid_moves_accepted: usize,
    pub polish_moves_accepted: usize,
}

/// Deterministic Tree-Edge Hybrid Refinement with Bounded High-Water-Mark (HWM) Floor
/// and Final Strictly-Monotonic Pure-Consistency Polish Sweep (`RT-08`, `Patch U2`, `Patch U4`):
///
/// 1. Extracts exact `2N - 3` unrooted edges from `tree`, sorted deterministically by
///    `(quantize_1e9(branch_len) desc, min_clade_size desc, leaves_u[0] asc, leaves_v[0] asc)`.
/// 2. Phase 1 (Hybrid sweeps, up to `max_refine_sweeps` when `lambda_prof > 0.0`):
///    Re-roots Plan-7 Family-LG Felsenstein profiles across each edge and re-aligns `(A, B)`.
///    Accepts candidate iff hybrid DP improves AND `J_cons(cand) >= J_best - 0.03 * |J_best|`
///    (eliminating unbounded cumulative drift!).
/// 3. Phase 2 (Final strictly-monotonic pure-consistency polish sweep):
///    Re-aligns edges under pure `J_cons` (`lambda_prof = 0.0`), accepting ONLY strict
///    improvements `J_cons(cand) > J_cons(cur) + 1e-9`.
#[allow(clippy::too_many_arguments)]
pub fn iterative_refinement_v2_with_trace(
    init_msa: Msa,
    tree: &GuideTree,
    graph: &SparsePostGraph,
    genes: &[DiscoveredGene],
    obs_seqs: &[Vec<CodonObs>],
    pi_seqs: &[Vec<f64>],
    structs: &[StructuralProfile],
    gcode: &GeneticCode,
    aa_ctmc: &ReversibleCtmc,
    pi_aa: &[f64; NUM_AA],
    seq_weights: &[f64],
    tau_match: f32,
    gap_smooth: f32,
    lambda_prof: f32,
    max_refine_sweeps: usize,
) -> (Msa, f64, RefinementTraceV2) {
    let n = init_msa.num_seqs();
    let initial_cons_ea = compute_global_ea_v2(&init_msa, graph, seq_weights, tau_match);

    if n < 3 || max_refine_sweeps == 0 || init_msa.num_cols() == 0 {
        let trace = RefinementTraceV2 {
            initial_cons_ea,
            high_water_mark_ea: initial_cons_ea,
            hybrid_step_cons_ea: Vec::new(),
            polish_step_cons_ea: vec![initial_cons_ea],
            final_cons_ea: initial_cons_ea,
            hybrid_moves_accepted: 0,
            polish_moves_accepted: 0,
        };
        return (init_msa, initial_cons_ea, trace);
    }

    let unrooted = tree.to_unrooted(n);
    if unrooted.edges.is_empty() {
        let trace = RefinementTraceV2 {
            initial_cons_ea,
            high_water_mark_ea: initial_cons_ea,
            hybrid_step_cons_ea: Vec::new(),
            polish_step_cons_ea: vec![initial_cons_ea],
            final_cons_ea: initial_cons_ea,
            hybrid_moves_accepted: 0,
            polish_moves_accepted: 0,
        };
        return (init_msa, initial_cons_ea, trace);
    }

    // Canonical edge order: longest/deepest splits first with strict deterministic tie-breaking.
    let mut edge_order: Vec<usize> = (0..unrooted.edges.len()).collect();
    edge_order.sort_by(|&ia, &ib| {
        let a = &unrooted.edges[ia];
        let b = &unrooted.edges[ib];
        let qa = (a.branch_len * 1e9).round() as i64;
        let qb = (b.branch_len * 1e9).round() as i64;
        qb.cmp(&qa)
            .then_with(|| {
                let sa = a.leaves_u.len().min(a.leaves_v.len());
                let sb = b.leaves_u.len().min(b.leaves_v.len());
                sb.cmp(&sa)
            })
            .then_with(|| a.leaves_u[0].cmp(&b.leaves_u[0]))
            .then_with(|| a.leaves_v[0].cmp(&b.leaves_v[0]))
    });

    let mut current = init_msa;
    let mut cur_cons_ea = initial_cons_ea;
    let mut best_cons_ea = initial_cons_ea;
    let mut hybrid_step_cons_ea = Vec::new();
    let mut polish_step_cons_ea = Vec::new();
    let mut hybrid_moves_accepted = 0usize;
    let mut polish_moves_accepted = 0usize;

    // Phase 1: Bounded Hybrid Plan-7 Felsenstein + PC-DW-PCT tree-edge sweeps
    if lambda_prof > 1e-6 {
        for _sweep in 0..max_refine_sweeps {
            let mut accepted_in_sweep = false;
            for &e_idx in &edge_order {
                let e = &unrooted.edges[e_idx];
                let (sub_a, sub_b, existing_path) =
                    SubProfile::extract_bipartition_with_path(&current, &e.leaves_u, &e.leaves_v);
                if sub_a.len == 0 || sub_b.len == 0 {
                    continue;
                }

                let prof_post = profile_profile_fb_rerooted(
                    genes,
                    obs_seqs,
                    pi_seqs,
                    structs,
                    gcode,
                    aa_ctmc,
                    pi_aa,
                    &unrooted,
                    e.u,
                    e.v,
                    e.branch_len,
                    &sub_a,
                    &sub_b,
                    seq_weights,
                );

                let out = align_profiles_hybrid_v2(
                    &sub_a,
                    &sub_b,
                    graph,
                    structs,
                    seq_weights,
                    tau_match,
                    gap_smooth,
                    Some(&prof_post),
                    lambda_prof,
                    Some(&existing_path),
                );
                let cur_hyb = out.existing_hybrid_score.unwrap_or(f64::NEG_INFINITY);
                if out.best_hybrid_score <= cur_hyb + 1e-6 {
                    continue;
                }

                let cand = out.merged.into_msa(n);
                if cand.rows == current.rows {
                    continue;
                }
                let cand_cons_ea = compute_global_ea_v2(&cand, graph, seq_weights, tau_match);

                // RT-08 High-Water-Mark safety floor: never drop > 3% below all-time best J_cons!
                let hwm_floor = best_cons_ea - 0.03 * best_cons_ea.abs() - 1e-9;
                if cand_cons_ea >= hwm_floor {
                    current = cand;
                    cur_cons_ea = cand_cons_ea;
                    if cur_cons_ea > best_cons_ea {
                        best_cons_ea = cur_cons_ea;
                    }
                    hybrid_step_cons_ea.push(cur_cons_ea);
                    hybrid_moves_accepted += 1;
                    accepted_in_sweep = true;
                }
            }
            if !accepted_in_sweep {
                break;
            }
        }
    }

    // Phase 2: Final strictly-monotonic pure-consistency polish sweep (RT-08)
    polish_step_cons_ea.push(cur_cons_ea);
    let polish_sweeps = if lambda_prof > 1e-6 {
        1
    } else {
        max_refine_sweeps
    };
    for _sweep in 0..polish_sweeps {
        let mut improved_in_sweep = false;
        for &e_idx in &edge_order {
            let e = &unrooted.edges[e_idx];
            let (sub_a, sub_b, existing_path) =
                SubProfile::extract_bipartition_with_path(&current, &e.leaves_u, &e.leaves_v);
            if sub_a.len == 0 || sub_b.len == 0 {
                continue;
            }

            let out = align_profiles_hybrid_v2(
                &sub_a,
                &sub_b,
                graph,
                structs,
                seq_weights,
                tau_match,
                gap_smooth,
                None,
                0.0,
                Some(&existing_path),
            );
            let cand = out.merged.into_msa(n);
            if cand.rows == current.rows {
                continue;
            }
            let cand_cons_ea = compute_global_ea_v2(&cand, graph, seq_weights, tau_match);
            if cand_cons_ea > cur_cons_ea + 1e-9 {
                current = cand;
                cur_cons_ea = cand_cons_ea;
                if cur_cons_ea > best_cons_ea {
                    best_cons_ea = cur_cons_ea;
                }
                polish_step_cons_ea.push(cur_cons_ea);
                polish_moves_accepted += 1;
                improved_in_sweep = true;
            }
        }
        if !improved_in_sweep {
            break;
        }
    }

    let trace = RefinementTraceV2 {
        initial_cons_ea,
        high_water_mark_ea: best_cons_ea,
        hybrid_step_cons_ea,
        polish_step_cons_ea,
        final_cons_ea: cur_cons_ea,
        hybrid_moves_accepted,
        polish_moves_accepted,
    };
    (current, cur_cons_ea, trace)
}

/// Convenience wrapper for `iterative_refinement_v2_with_trace` returning `(Msa, final_ea)`.
#[allow(clippy::too_many_arguments)]
pub fn iterative_refinement_v2(
    init_msa: Msa,
    tree: &GuideTree,
    graph: &SparsePostGraph,
    genes: &[DiscoveredGene],
    obs_seqs: &[Vec<CodonObs>],
    pi_seqs: &[Vec<f64>],
    structs: &[StructuralProfile],
    gcode: &GeneticCode,
    aa_ctmc: &ReversibleCtmc,
    pi_aa: &[f64; NUM_AA],
    seq_weights: &[f64],
    tau_match: f32,
    gap_smooth: f32,
    lambda_prof: f32,
    max_refine_sweeps: usize,
) -> (Msa, f64) {
    let (msa, ea, _) = iterative_refinement_v2_with_trace(
        init_msa,
        tree,
        graph,
        genes,
        obs_seqs,
        pi_seqs,
        structs,
        gcode,
        aa_ctmc,
        pi_aa,
        seq_weights,
        tau_match,
        gap_smooth,
        lambda_prof,
        max_refine_sweeps,
    );
    (msa, ea)
}

// ============================================================================
// Wave B Backward-Compatible v0.1 Refinement API (deterministic, zero RNG)
// ============================================================================

/// Computes global weighted Balanced Expected Accuracy objective `J(M)` for an MSA (v0.1).
pub fn compute_global_ea(
    msa: &Msa,
    cons: &[SparsePosterior],
    unaligned: &[Vec<f32>],
    seq_weights: &[f64],
    tau_match: f32,
) -> f64 {
    let n = msa.num_seqs();
    let n_cols = msa.num_cols();
    if n < 2 || n_cols == 0 {
        return 0.0;
    }

    let mut total = 0.0f64;
    let half_tau = 0.5 * tau_match as f64;

    for x in 0..n {
        let wx = seq_weights[x];
        let row_x = &msa.rows[x];
        for y in (x + 1)..n {
            let wxy = wx * seq_weights[y];
            let pmat = &cons[x * n + y];
            let uxy = &unaligned[x * n + y];
            let uyx = &unaligned[y * n + x];
            let row_y = &msa.rows[y];

            let mut pair_sc = 0.0f64;
            for c in 0..n_cols {
                if let (Some(ix), Some(jy)) = (row_x[c], row_y[c]) {
                    let row = &pmat.rows[ix as usize];
                    let p_match = match row.binary_search_by_key(&jy, |&(col, _)| col) {
                        Ok(idx) => row[idx].1 as f64,
                        Err(_) => 0.0,
                    };
                    let u_pen = if half_tau > 0.0 {
                        half_tau * (uxy[ix as usize] as f64 + uyx[jy as usize] as f64)
                    } else {
                        0.0
                    };
                    pair_sc += 2.0 * p_match - u_pen;
                }
            }
            total += wxy * pair_sc;
        }
    }
    total
}

/// Computes per-column posterior reliability confidence `C(col)` in `[0.0, 1.0]` (v0.1).
pub fn compute_column_confidence(
    msa: &Msa,
    cons: &[SparsePosterior],
    seq_weights: &[f64],
) -> Vec<f32> {
    let n = msa.num_seqs();
    let n_cols = msa.num_cols();
    let mut conf = vec![1.0f32; n_cols];
    if n < 2 {
        return conf;
    }

    for c in 0..n_cols {
        let mut p_sum = 0.0f64;
        let mut w_sum = 0.0f64;
        for x in 0..n {
            if let Some(ix) = msa.rows[x][c] {
                for y in (x + 1)..n {
                    if let Some(jy) = msa.rows[y][c] {
                        let wxy = seq_weights[x] * seq_weights[y];
                        let row = &cons[x * n + y].rows[ix as usize];
                        let p = match row.binary_search_by_key(&jy, |&(col, _)| col) {
                            Ok(idx) => row[idx].1 as f64,
                            Err(_) => 0.0,
                        };
                        p_sum += wxy * p;
                        w_sum += wxy;
                    }
                }
            }
        }
        conf[c] = if w_sum > 0.0 {
            (p_sum / w_sum).clamp(0.0, 1.0) as f32
        } else {
            0.5
        };
    }
    conf
}

/// Deterministic legacy v0.1 iterative bipartition refinement strictly maximizing `J(M)`.
#[allow(clippy::too_many_arguments)]
pub fn iterative_refinement(
    mut current: Msa,
    tree: &GuideTree,
    cons: &[SparsePosterior],
    unaligned: &[Vec<f32>],
    structs: &[StructuralProfile],
    seq_weights: &[f64],
    tau_match: f32,
    gap_smooth: f32,
    max_iters: usize,
    _seed: u64,
) -> (Msa, f64) {
    let n = current.num_seqs();
    let mut best_score = compute_global_ea(&current, cons, unaligned, seq_weights, tau_match);
    let tree_splits = tree.bipartitions(n);

    let try_split = |cur_msa: &Msa, group_a: &[usize]| -> Option<(Msa, f64)> {
        if group_a.is_empty() || group_a.len() >= n {
            return None;
        }
        let mut in_a = vec![false; n];
        for &s in group_a {
            in_a[s] = true;
        }
        let group_b: Vec<usize> = (0..n).filter(|&s| !in_a[s]).collect();
        let pa = SubProfile::extract_from_msa(cur_msa, group_a);
        let pb = SubProfile::extract_from_msa(cur_msa, &group_b);
        let merged = align_profiles_mea(
            &pa,
            &pb,
            cons,
            unaligned,
            structs,
            seq_weights,
            n,
            tau_match,
            gap_smooth,
        );
        let cand = merged.into_msa(n);
        let sc = compute_global_ea(&cand, cons, unaligned, seq_weights, tau_match);
        Some((cand, sc))
    };

    // Deterministic schedule: tree bipartitions + leave-one-out sweeps (zero RNG)
    let mut splits: Vec<Vec<usize>> = Vec::with_capacity(tree_splits.len() + n);
    splits.extend(tree_splits);
    for s in 0..n {
        splits.push(vec![s]);
    }

    let mut iter = 0usize;
    let mut improved = true;
    while improved && iter < max_iters {
        improved = false;
        for sp in &splits {
            if iter >= max_iters {
                break;
            }
            iter += 1;
            if let Some((cand, sc)) = try_split(&current, sp) {
                if sc > best_score + 1e-6 {
                    current = cand;
                    best_score = sc;
                    improved = true;
                }
            }
        }
    }

    (current, best_score)
}
