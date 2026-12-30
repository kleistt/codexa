//! Presence-Conditioned Distance-Weighted Probabilistic Consistency Transform (`PC-DW-PCT`)
//! operating over compact `u16` SoA CSR posterior graphs (`SparsePostGraph`), plus
//! backward-compatible v0.1 `run_consistency_transform`.
//!
//! Theorem 1 (`spec_02` §3.2, Patch U2):
//!   P'(X_i ~ Y_j) = [ w_self * P(X_i ~ Y_j) + sum_Z c(X,Z,Y) * sum_k P(X_i ~ Z_k) P(Z_k ~ Y_j) ]
//!                   / [ w_self + sum_Z c(X,Z,Y) * max(A_XZ(i), A_YZ(j)) ]
//! Guarantees exact row & column sub-stochasticity (<= 1.0), eliminates v0.1's (1-U)^4 twilight
//! posterior collapse, provides 100% immunity to partial-contig truncations, and preserves full
//! lineage-specific insertion FP suppression—supporting both Tier A (complete K_N) and Tier B/C
//! (sparse Phylo-K triangle intersection N(X) ∩ N(Y)) with 100% deterministic ordering.

use crate::align::pair_hmm::{SparsePostCsr, SparsePosterior};
use rayon::prelude::*;

const INV_Q16: f64 = 1.0 / 65535.0;

/// Edge-indexed undirected sparse posterior graph supporting both complete (Tier A) and
/// sparse Phylo-K (Tier B/C) homology graphs with `O(|E|)` memory and deterministic ordering.
#[derive(Clone, Debug)]
pub struct SparsePostGraph {
    pub n: usize,
    pub seq_lens: Vec<usize>,
    /// Sorted adjacency lists: `adj[u]` stores `(neighbor_v, edge_id)` sorted ascending by `v`.
    pub adj: Vec<Vec<(usize, usize)>>,
    /// Canonical undirected edges `(u, v)` with `u < v`, sorted lexicographically.
    pub edges: Vec<(usize, usize)>,
    /// Forward CSR `P(u -> v)` for `edges[eid] = (u, v)`.
    pub fwd: Vec<SparsePostCsr>,
    /// Reverse CSR `P(v -> u)` for `edges[eid] = (u, v)`.
    pub rev: Vec<SparsePostCsr>,
}

impl SparsePostGraph {
    /// Builds a canonically sorted `SparsePostGraph` from undirected edge posteriors.
    /// Each tuple is `(u, v, csr_uv, csr_vu)` with `u != v`.
    pub fn from_edges(
        n: usize,
        seq_lens: Vec<usize>,
        mut edge_data: Vec<(usize, usize, SparsePostCsr, SparsePostCsr)>,
    ) -> Self {
        for item in &mut edge_data {
            if item.0 > item.1 {
                std::mem::swap(&mut item.0, &mut item.1);
                std::mem::swap(&mut item.2, &mut item.3);
            }
        }
        edge_data.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));

        let m = edge_data.len();
        let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
        let mut edges = Vec::with_capacity(m);
        let mut fwd = Vec::with_capacity(m);
        let mut rev = Vec::with_capacity(m);

        for (eid, (u, v, c_uv, c_vu)) in edge_data.into_iter().enumerate() {
            edges.push((u, v));
            fwd.push(c_uv);
            rev.push(c_vu);
            adj[u].push((v, eid));
            adj[v].push((u, eid));
        }

        for nbrs in &mut adj {
            nbrs.sort_unstable_by_key(|&(v, _)| v);
        }

        Self {
            n,
            seq_lens,
            adj,
            edges,
            fwd,
            rev,
        }
    }

    /// Looks up the directed posterior CSR `P(x -> y)` in `O(log deg(x))`.
    #[inline]
    pub fn get_directed(&self, x: usize, y: usize) -> Option<&SparsePostCsr> {
        if x == y || x >= self.n || y >= self.n {
            return None;
        }
        let nbrs = &self.adj[x];
        match nbrs.binary_search_by_key(&y, |&(v, _)| v) {
            Ok(pos) => {
                let eid = nbrs[pos].1;
                if x < y {
                    Some(&self.fwd[eid])
                } else {
                    Some(&self.rev[eid])
                }
            }
            Err(_) => None,
        }
    }

    /// Returns `(edge_id, x_lt_y)` for undirected edge `{x, y}` if present.
    #[inline]
    pub fn find_edge(&self, x: usize, y: usize) -> Option<(usize, bool)> {
        if x == y || x >= self.n || y >= self.n {
            return None;
        }
        let nbrs = &self.adj[x];
        match nbrs.binary_search_by_key(&y, |&(v, _)| v) {
            Ok(pos) => Some((nbrs[pos].1, x < y)),
            Err(_) => None,
        }
    }

    /// Deterministically enumerates all common neighbors `z in N(x) ∩ N(y)` in strictly
    /// ascending `z` order, returning `(z, eid_xz, eid_yz)`.
    pub fn common_neighbors(&self, x: usize, y: usize) -> Vec<(usize, usize, usize)> {
        let ax = &self.adj[x];
        let ay = &self.adj[y];
        let mut out = Vec::with_capacity(ax.len().min(ay.len()));
        let mut ix = 0usize;
        let mut iy = 0usize;
        while ix < ax.len() && iy < ay.len() {
            let (zx, exz) = ax[ix];
            let (zy, eyz) = ay[iy];
            if zx == zy {
                if zx != x && zx != y {
                    out.push((zx, exz, eyz));
                }
                ix += 1;
                iy += 1;
            } else if zx < zy {
                ix += 1;
            } else {
                iy += 1;
            }
        }
        out
    }
}

/// Runs `rounds` iterations of Presence-Conditioned Distance-Weighted Probabilistic
/// Consistency Transformation (`PC-DW-PCT`) over `SparsePostGraph`.
///
/// 100% deterministic across thread counts (`par_iter().map().collect()` with canonical
/// edge and ascending-`z` triplet ordering; ZERO `HashMap`/`HashSet`).
pub fn run_pc_dw_pct(
    initial: &SparsePostGraph,
    dists: &[f64],
    seq_weights: &[f64],
    rounds: usize,
    alpha: f64,
    min_keep: f64,
    max_k: usize,
) -> SparsePostGraph {
    let n = initial.n;
    if rounds == 0 || n < 3 || initial.edges.is_empty() {
        return initial.clone();
    }

    let mut cur = initial.clone();

    for _round in 0..rounds {
        let n_edges = cur.edges.len();

        // Precompute exact aligned row marginals A_XZ(i) = sum_k P(X_i ~ Z_k) in parallel.
        let a_fwd: Vec<Vec<f64>> = cur
            .fwd
            .par_iter()
            .map(|c| c.aligned_marginals())
            .collect();
        let a_rev: Vec<Vec<f64>> = cur
            .rev
            .par_iter()
            .map(|c| c.aligned_marginals())
            .collect();

        // Update every undirected edge (x, y) deterministically in parallel.
        let updated: Vec<(SparsePostCsr, SparsePostCsr)> = (0..n_edges)
            .into_par_iter()
            .map(|eid| {
                let (x, y) = cur.edges[eid];
                let pxy = &cur.fwd[eid];
                let lx = pxy.lx;
                let ly = pxy.ly;
                if lx == 0 || ly == 0 {
                    return (SparsePostCsr::empty(lx, ly), SparsePostCsr::empty(ly, lx));
                }

                let dxy = dists[x * n + y];
                let common = cur.common_neighbors(x, y);

                // (z, c_z, eid_xz, x_lt_z, eid_yz, z_lt_y)
                let mut z_list: Vec<(usize, f64, usize, bool, usize, bool)> =
                    Vec::with_capacity(common.len());
                let mut coeff_sum = 0.0f64;
                for (z, eid_xz, eid_yz) in common {
                    let excess = (dists[x * n + z] + dists[z * n + y] - dxy).max(0.0);
                    let cz = seq_weights[z] * (-alpha * excess).exp();
                    if cz > 1e-6 {
                        z_list.push((z, cz, eid_xz, x < z, eid_yz, z < y));
                        coeff_sum += cz;
                    }
                }

                if z_list.is_empty() {
                    return (cur.fwd[eid].clone(), cur.rev[eid].clone());
                }

                let mean_c = coeff_sum / (z_list.len() as f64);
                let w_self = (seq_weights[x] + seq_weights[y])
                    .max(2.0 * mean_c)
                    .max(1e-6);

                let mut new_rows: Vec<Vec<(u32, f64)>> = vec![Vec::new(); lx];
                let mut acc = vec![0.0f64; ly];
                let mut touched: Vec<u32> = Vec::with_capacity(64);

                for i in 0..lx {
                    // Self contribution
                    let (cols_xy, probs_xy) = pxy.row_entries(i);
                    for (&j, &q) in cols_xy.iter().zip(probs_xy.iter()) {
                        let ju = j as usize;
                        if acc[ju] == 0.0 {
                            touched.push(j);
                        }
                        acc[ju] += w_self * ((q as f64) * INV_Q16);
                    }

                    // Transitive triplet contributions in strictly ascending z order
                    for &(_, cz, eid_xz, x_lt_z, eid_yz, z_lt_y) in &z_list {
                        let pxz = if x_lt_z {
                            &cur.fwd[eid_xz]
                        } else {
                            &cur.rev[eid_xz]
                        };
                        let (cols_xz, probs_xz) = pxz.row_entries(i);
                        if cols_xz.is_empty() {
                            continue;
                        }
                        let pzy = if z_lt_y {
                            &cur.fwd[eid_yz]
                        } else {
                            &cur.rev[eid_yz]
                        };
                        for (&k, &q_ik) in cols_xz.iter().zip(probs_xz.iter()) {
                            let w_ik = cz * ((q_ik as f64) * INV_Q16);
                            if w_ik < 1e-7 {
                                continue;
                            }
                            let (cols_zy, probs_zy) = pzy.row_entries(k as usize);
                            for (&j, &q_kj) in cols_zy.iter().zip(probs_zy.iter()) {
                                let add = w_ik * ((q_kj as f64) * INV_Q16);
                                if add < 1e-8 {
                                    continue;
                                }
                                let ju = j as usize;
                                if acc[ju] == 0.0 {
                                    touched.push(j);
                                }
                                acc[ju] += add;
                            }
                        }
                    }

                    if !touched.is_empty() {
                        touched.sort_unstable();
                        let out = &mut new_rows[i];
                        out.reserve(touched.len());
                        for &j in &touched {
                            let ju = j as usize;
                            let num = acc[ju];
                            acc[ju] = 0.0;
                            if num <= 0.0 {
                                continue;
                            }
                            // Exact presence-conditioned denominator:
                            //   w_self + sum_Z c(X,Z,Y) * max(A_XZ(i), A_YZ(j))
                            let mut denom = w_self;
                            for &(_, cz, eid_xz, x_lt_z, eid_yz, z_lt_y) in &z_list {
                                let a_xz_i = if x_lt_z {
                                    a_fwd[eid_xz][i]
                                } else {
                                    a_rev[eid_xz][i]
                                };
                                let a_yz_j = if !z_lt_y {
                                    a_fwd[eid_yz][ju]
                                } else {
                                    a_rev[eid_yz][ju]
                                };
                                denom += cz * a_xz_i.max(a_yz_j);
                            }
                            let p_new = (num / denom.max(1e-12)).clamp(0.0, 1.0);
                            if p_new >= min_keep {
                                out.push((j, p_new));
                            }
                        }
                        touched.clear();
                    }
                }

                // Compute exact post-consistency CSR & symmetric transpose with exact U_cons
                let new_fwd = SparsePostCsr::from_rows(lx, ly, &new_rows, &[], min_keep, max_k);
                let new_rev = new_fwd.transpose(ly);
                (new_fwd, new_rev)
            })
            .collect();

        let mut next_fwd = Vec::with_capacity(n_edges);
        let mut next_rev = Vec::with_capacity(n_edges);
        for (f, r) in updated {
            next_fwd.push(f);
            next_rev.push(r);
        }
        cur.fwd = next_fwd;
        cur.rev = next_rev;
    }

    cur
}

// ============================================================================
// Wave B Backward-Compatible v0.1 Consistency API (preserved verbatim)
// ============================================================================

/// Legacy v0.1 DW-PCT consistency transformation (preserved for Wave B compatibility).
pub fn run_consistency_transform(
    initial: &[SparsePosterior],
    dists: &[f64],
    seq_weights: &[f64],
    n: usize,
    rounds: usize,
    alpha: f64,
) -> Vec<SparsePosterior> {
    let mut current = initial.to_vec();
    let min_keep = 0.002f32;

    let mut upper_pairs = Vec::with_capacity(n * (n - 1) / 2);
    for x in 0..n {
        for y in (x + 1)..n {
            upper_pairs.push((x, y));
        }
    }

    for _round in 0..rounds {
        let updated_upper: Vec<(usize, usize, SparsePosterior)> = upper_pairs
            .par_iter()
            .map(|&(x, y)| {
                let pxy = &current[x * n + y];
                let lx = pxy.lx;
                let ly = pxy.ly;
                let dxy = dists[x * n + y];

                let mut z_list: Vec<(usize, f32)> = Vec::with_capacity(n - 2);
                let mut coeff_sum = 0.0f32;
                for z in 0..n {
                    if z == x || z == y {
                        continue;
                    }
                    let excess = (dists[x * n + z] + dists[z * n + y] - dxy).max(0.0);
                    let path_r = (-alpha * excess).exp();
                    let c = (seq_weights[z] * path_r) as f32;
                    if c > 1e-6 {
                        z_list.push((z, c));
                        coeff_sum += c;
                    }
                }

                let self_w = if !z_list.is_empty() {
                    2.0 * coeff_sum / z_list.len() as f32
                } else {
                    1.0
                };
                let denom = (self_w + coeff_sum).max(1e-9);
                let inv_denom = 1.0 / denom;

                let mut new_rows = vec![Vec::new(); lx];
                let mut acc = vec![0.0f32; ly];
                let mut touched: Vec<u32> = Vec::with_capacity(64);

                for i in 0..lx {
                    for &(j, p) in &pxy.rows[i] {
                        let ju = j as usize;
                        if acc[ju] == 0.0 {
                            touched.push(j);
                        }
                        acc[ju] += self_w * p;
                    }

                    for &(z, cz) in &z_list {
                        let pxz_row = &current[x * n + z].rows[i];
                        if pxz_row.is_empty() {
                            continue;
                        }
                        let pzy = &current[z * n + y];
                        for &(k, p_ik) in pxz_row {
                            let wp = cz * p_ik;
                            if wp < 1e-5 {
                                continue;
                            }
                            let pzy_row = &pzy.rows[k as usize];
                            for &(j, p_kj) in pzy_row {
                                let add = wp * p_kj;
                                if add < 1e-6 {
                                    continue;
                                }
                                let ju = j as usize;
                                if acc[ju] == 0.0 {
                                    touched.push(j);
                                }
                                acc[ju] += add;
                            }
                        }
                    }

                    if !touched.is_empty() {
                        touched.sort_unstable();
                        let out = &mut new_rows[i];
                        out.reserve(touched.len());
                        for &j in &touched {
                            let ju = j as usize;
                            let val = (acc[ju] * inv_denom).min(1.0);
                            acc[ju] = 0.0;
                            if val >= min_keep {
                                out.push((j, val));
                            }
                        }
                        touched.clear();
                    }
                }

                (
                    x,
                    y,
                    SparsePosterior {
                        lx,
                        ly,
                        rows: new_rows,
                    },
                )
            })
            .collect();

        let mut next = vec![SparsePosterior::empty(0, 0); n * n];
        for (x, y, post) in updated_upper {
            let post_t = post.transpose();
            next[x * n + y] = post;
            next[y * n + x] = post_t;
        }
        current = next;
    }

    current
}
