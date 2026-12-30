//! Stage 3.0 Universal `< 3 ms` K-mer Sketch, Deterministic Prim MST & Empirical Bayes
//! `FamilyCodonModel` Fitter (Patch U3 / RT-10).
//!
//! Operates identically on both `genomic`/`transcript` and `clean-cds` cohorts with zero
//! circular dependency on `src/discovery/`:
//!   1. Extracts compact deterministic bottom-256 MinHash AA 3-mer + Murphy-10 4-mer sketches
//!      in `O(N * L)` time (supporting partial contigs via exact containment).
//!   2. Computes a symmetric `N x N` evolutionary sketch distance matrix.
//!   3. Builds a canonical deterministic Prim MST (`O(N^2)`).
//!   4. Selects `R <= 8` branches spanning median divergence, aligns them via fast banded
//!      20x20 LG Viterbi (`< 3 ms`), extracts unambiguous sense-codon pairs, and invokes
//!      `FamilyCodonModel::fit_family`.

use crate::genetic_code::{
    murphy10, CodonObs, CodonSpan, DiscoveredGene, GeneticCode, NUM_AA,
};
use crate::models::codon_ctmc::{FamilyCodonModel, SynMode};
use crate::models::vtml_lg::build_lg_ctmc;
use rayon::prelude::*;

const MAX_SKETCH_K: usize = 256;

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// Deterministic bottom-K MinHash sketch of exact 3-AA and Murphy-10 4-mer sequences,
/// plus 1-AA composition fallback for very short sequences.
#[derive(Clone, Debug)]
pub struct KmerSketch {
    pub aa3_hashes: Vec<u64>,
    pub aa3_cutoff: u64,
    pub m10_4_hashes: Vec<u64>,
    pub m10_4_cutoff: u64,
    pub aa_freq: [f64; NUM_AA],
    pub len: usize,
}

impl KmerSketch {
    /// Extracts a compact deterministic k-mer sketch from a discovered gene.
    pub fn from_gene(gene: &DiscoveredGene) -> Self {
        let len = gene.codons.len();
        let mut aas = Vec::with_capacity(len);
        let mut aa_freq = [0.0f64; NUM_AA];
        let mut valid_aa = 0usize;
        for c in &gene.codons {
            aas.push(c.aa);
            if (c.aa as usize) < NUM_AA {
                aa_freq[c.aa as usize] += 1.0;
                valid_aa += 1;
            }
        }
        if valid_aa > 0 {
            let inv = 1.0 / (valid_aa as f64);
            for v in &mut aa_freq {
                *v *= inv;
            }
        }

        // Exact 3-AA hashes (space 20^3 = 8,000)
        let mut aa3_hashes = Vec::with_capacity(len.saturating_sub(2));
        if len >= 3 {
            for w in aas.windows(3) {
                if w[0] < 20 && w[1] < 20 && w[2] < 20 {
                    let code = (w[0] as u64) * 400 + (w[1] as u64) * 20 + (w[2] as u64);
                    aa3_hashes.push(splitmix64(code ^ 0x1111_2222_3333_4444));
                }
            }
        }
        aa3_hashes.sort_unstable();
        aa3_hashes.dedup();
        let aa3_cutoff = if aa3_hashes.len() > MAX_SKETCH_K {
            aa3_hashes.truncate(MAX_SKETCH_K);
            *aa3_hashes.last().unwrap()
        } else {
            u64::MAX
        };

        // Murphy-10 4-mer hashes (space 10^4 = 10,000)
        let mut m10_4_hashes = Vec::with_capacity(len.saturating_sub(3));
        if len >= 4 {
            for w in aas.windows(4) {
                if w[0] < 20 && w[1] < 20 && w[2] < 20 && w[3] < 20 {
                    let code = (murphy10(w[0]) as u64) * 1000
                        + (murphy10(w[1]) as u64) * 100
                        + (murphy10(w[2]) as u64) * 10
                        + (murphy10(w[3]) as u64);
                    m10_4_hashes.push(splitmix64(code ^ 0x5555_6666_7777_8888));
                }
            }
        }
        m10_4_hashes.sort_unstable();
        m10_4_hashes.dedup();
        let m10_4_cutoff = if m10_4_hashes.len() > MAX_SKETCH_K {
            m10_4_hashes.truncate(MAX_SKETCH_K);
            *m10_4_hashes.last().unwrap()
        } else {
            u64::MAX
        };

        Self {
            aa3_hashes,
            aa3_cutoff,
            m10_4_hashes,
            m10_4_cutoff,
            aa_freq,
            len,
        }
    }

    /// Unbiased bottom-K containment similarity `|A ∩ B| / min(|A|, |B|)` restricted to
    /// the shared hash prefix `<= min(cutoff_a, cutoff_b)`.
    fn containment(ha: &[u64], cut_a: u64, hb: &[u64], cut_b: u64) -> Option<f64> {
        if ha.is_empty() || hb.is_empty() {
            return None;
        }
        let lim = cut_a.min(cut_b);
        let mut ia = 0usize;
        let mut ib = 0usize;
        let mut na = 0usize;
        let mut nb = 0usize;
        let mut inter = 0usize;

        while ia < ha.len() && ha[ia] <= lim && ib < hb.len() && hb[ib] <= lim {
            let va = ha[ia];
            let vb = hb[ib];
            if va == vb {
                inter += 1;
                na += 1;
                nb += 1;
                ia += 1;
                ib += 1;
            } else if va < vb {
                na += 1;
                ia += 1;
            } else {
                nb += 1;
                ib += 1;
            }
        }
        while ia < ha.len() && ha[ia] <= lim {
            na += 1;
            ia += 1;
        }
        while ib < hb.len() && hb[ib] <= lim {
            nb += 1;
            ib += 1;
        }
        let denom = na.min(nb);
        if denom == 0 {
            None
        } else {
            Some(inter as f64 / denom as f64)
        }
    }

    /// Kimura-like approximate AA evolutionary distance in `[0.02, 4.0]`.
    pub fn distance_to(&self, other: &KmerSketch) -> f64 {
        if self.len == 0 || other.len == 0 {
            return 3.5;
        }
        let s3 = Self::containment(
            &self.aa3_hashes,
            self.aa3_cutoff,
            &other.aa3_hashes,
            other.aa3_cutoff,
        );
        let s4 = Self::containment(
            &self.m10_4_hashes,
            self.m10_4_cutoff,
            &other.m10_4_hashes,
            other.m10_4_cutoff,
        );

        let sim = match (s3, s4) {
            (Some(a), Some(b)) => 0.65 * a + 0.35 * b,
            (Some(a), None) => a,
            (None, Some(b)) => b,
            (None, None) => {
                // Tiny sequence fallback: cosine similarity on 1-AA frequencies
                let mut dot = 0.0f64;
                let mut na = 0.0f64;
                let mut nb = 0.0f64;
                for k in 0..NUM_AA {
                    dot += self.aa_freq[k] * other.aa_freq[k];
                    na += self.aa_freq[k] * self.aa_freq[k];
                    nb += other.aa_freq[k] * other.aa_freq[k];
                }
                if na > 0.0 && nb > 0.0 {
                    (dot / (na * nb).sqrt()).clamp(0.0, 1.0)
                } else {
                    0.05
                }
            }
        };

        if sim >= 0.9999 {
            return 0.02;
        }
        let frac = sim.clamp(0.005, 1.0);
        let pid = frac.powf(1.0 / 3.2).clamp(0.06, 0.995);
        (-((pid - 0.05) / 0.95).max(0.02).ln() * 1.15).clamp(0.02, 4.0)
    }
}

/// Computes a deterministic symmetric `N x N` k-mer evolutionary distance matrix in parallel.
pub fn compute_kmer_distance_matrix(genes: &[DiscoveredGene]) -> Vec<f64> {
    let n = genes.len();
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return vec![0.0];
    }

    let sketches: Vec<KmerSketch> = genes.par_iter().map(KmerSketch::from_gene).collect();

    // Compute per-row upper triangle in parallel, then assemble sequentially.
    let upper_rows: Vec<Vec<f64>> = (0..n)
        .into_par_iter()
        .map(|i| {
            let si = &sketches[i];
            let mut row = Vec::with_capacity(n - 1 - i);
            for j in (i + 1)..n {
                row.push(si.distance_to(&sketches[j]));
            }
            row
        })
        .collect();

    let mut dists = vec![0.0f64; n * n];
    for i in 0..n {
        for (off, &d) in upper_rows[i].iter().enumerate() {
            let j = i + 1 + off;
            dists[i * n + j] = d;
            dists[j * n + i] = d;
        }
    }
    dists
}

/// Builds a canonical deterministic Minimum Spanning Tree via Prim's algorithm,
/// breaking ties strictly by `(key, parent, vertex)` in canonical index order.
/// Returns `N - 1` undirected edges `(u, v, dist)` with `u < v`.
pub fn prim_mst(dists: &[f64], n: usize) -> Vec<(usize, usize, f64)> {
    if n <= 1 {
        return Vec::new();
    }
    let mut in_tree = vec![false; n];
    let mut key = vec![f64::INFINITY; n];
    let mut parent = vec![usize::MAX; n];
    key[0] = 0.0;

    let mut edges = Vec::with_capacity(n - 1);
    for _ in 0..n {
        let mut best_v = usize::MAX;
        let mut best_k = f64::INFINITY;
        let mut best_p = usize::MAX;
        for v in 0..n {
            if in_tree[v] {
                continue;
            }
            let kv = key[v];
            let pv = parent[v];
            let better = if best_v == usize::MAX {
                true
            } else if (kv - best_k).abs() <= 1e-12 {
                (pv, v) < (best_p, best_v)
            } else {
                kv < best_k
            };
            if better {
                best_v = v;
                best_k = kv;
                best_p = pv;
            }
        }
        if best_v == usize::MAX {
            break;
        }
        in_tree[best_v] = true;
        if best_p != usize::MAX {
            let (u, v) = if best_p < best_v {
                (best_p, best_v)
            } else {
                (best_v, best_p)
            };
            edges.push((u, v, best_k));
        }
        for w in 0..n {
            if in_tree[w] {
                continue;
            }
            let d = dists[best_v * n + w];
            let d_clean = if d.is_finite() { d } else { 4.0 };
            let better = if (d_clean - key[w]).abs() <= 1e-12 {
                best_v < parent[w]
            } else {
                d_clean < key[w]
            };
            if better {
                key[w] = d_clean;
                parent[w] = best_v;
            }
        }
    }

    edges.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    edges
}

/// Fast banded 3-state affine 20x20 LG Viterbi alignment returning aligned `CodonObs`
/// pairs `(obs_x, obs_y)` in 5'->3' order.
///
/// Uses an exact full grid when `lx * ly <= 160_000` and a monotone connected diagonal
/// band of half-width `|lx - ly| + 96` for longer sequences. Safe for arbitrary IUPAC,
/// partial frameshift codons, and internal premature stops (`aa >= 20 -> 0.0`).
pub fn banded_lg_viterbi_align_obs(
    gene_x: &DiscoveredGene,
    gene_y: &DiscoveredGene,
    gcode: &GeneticCode,
    lg_lo: &[f32; NUM_AA * NUM_AA],
) -> Vec<(CodonObs, CodonObs)> {
    let lx = gene_x.codons.len();
    let ly = gene_y.codons.len();
    if lx == 0 || ly == 0 {
        return Vec::new();
    }

    let full = lx.saturating_mul(ly) <= 160_000;
    let half_w = if full {
        ly.max(lx)
    } else {
        (lx.abs_diff(ly) + 96).min(ly.max(lx))
    };

    let mut lo = vec![0usize; lx + 1];
    let mut hi = vec![ly; lx + 1];
    if !full {
        let ratio = (ly as f64) / (lx as f64);
        for i in 0..=lx {
            let c = ((i as f64) * ratio).round() as usize;
            lo[i] = c.saturating_sub(half_w);
            hi[i] = (c + half_w).min(ly);
        }
        lo[0] = 0;
        hi[lx] = ly;
        for i in (0..lx).rev() {
            if lo[i] > lo[i + 1] {
                lo[i] = lo[i + 1];
            }
        }
        for i in 1..=lx {
            if hi[i] < hi[i - 1] {
                hi[i] = hi[i - 1];
            }
            if lo[i] > hi[i - 1] {
                lo[i] = hi[i - 1];
            }
        }
    }

    let mut row_off = vec![0usize; lx + 2];
    for i in 0..=lx {
        row_off[i + 1] = row_off[i] + (hi[i] - lo[i] + 1);
    }
    let n_cells = row_off[lx + 1];

    let neg = -1e18f32;
    let gap_open = -2.8f32;
    let gap_open_term = -1.6f32;
    let gap_ext = -0.35f32;

    let mut dm = vec![neg; n_cells];
    let mut dx = vec![neg; n_cells];
    let mut dy = vec![neg; n_cells];
    let mut tb_m = vec![0u8; n_cells];
    let mut tb_x = vec![0u8; n_cells];
    let mut tb_y = vec![0u8; n_cells];

    dm[0] = 0.0;
    for i in 1..=lx {
        if lo[i] == 0 {
            let idx = row_off[i];
            dx[idx] = gap_open_term + ((i - 1) as f32) * gap_ext;
            tb_x[idx] = if i == 1 { 0 } else { 1 };
        }
    }
    for j in 1..=hi[0] {
        dy[j] = gap_open_term + ((j - 1) as f32) * gap_ext;
        tb_y[j] = if j == 1 { 0 } else { 2 };
    }

    let aa_x: Vec<u8> = gene_x.codons.iter().map(|c| c.aa).collect();
    let aa_y: Vec<u8> = gene_y.codons.iter().map(|c| c.aa).collect();

    for i in 1..=lx {
        let li = lo[i];
        let ri = hi[i];
        let off_i = row_off[i];
        let l_up = lo[i - 1];
        let r_up = hi[i - 1];
        let off_up = row_off[i - 1];
        let ax = aa_x[i - 1];

        for j in li..=ri {
            if j == 0 {
                continue;
            }
            let idx = off_i + (j - li);
            let ay = aa_y[j - 1];

            // Match from (i-1, j-1)
            if j - 1 >= l_up && j - 1 <= r_up {
                let pidx = off_up + (j - 1 - l_up);
                let pm = dm[pidx];
                let px = dx[pidx];
                let py = dy[pidx];
                let (best_p, dir_p) = if pm >= px && pm >= py {
                    (pm, 0u8)
                } else if px >= py {
                    (px, 1u8)
                } else {
                    (py, 2u8)
                };
                let sc = if ax < 20 && ay < 20 {
                    lg_lo[(ax as usize) * NUM_AA + (ay as usize)]
                } else {
                    0.0
                };
                dm[idx] = best_p + sc;
                tb_m[idx] = dir_p;
            }

            // Ix from (i-1, j)
            if j >= l_up && j <= r_up {
                let pidx = off_up + (j - l_up);
                let fm = dm[pidx] + gap_open;
                let fx = dx[pidx] + gap_ext;
                let fy = dy[pidx] + gap_open;
                if fm >= fx && fm >= fy {
                    dx[idx] = fm;
                    tb_x[idx] = 0;
                } else if fx >= fy {
                    dx[idx] = fx;
                    tb_x[idx] = 1;
                } else {
                    dx[idx] = fy;
                    tb_x[idx] = 2;
                }
            }

            // Iy from (i, j-1)
            if j > li {
                let pidx = idx - 1;
                let fm = dm[pidx] + gap_open;
                let fx = dx[pidx] + gap_open;
                let fy = dy[pidx] + gap_ext;
                if fm >= fx && fm >= fy {
                    dy[idx] = fm;
                    tb_y[idx] = 0;
                } else if fx >= fy {
                    dy[idx] = fx;
                    tb_y[idx] = 1;
                } else {
                    dy[idx] = fy;
                    tb_y[idx] = 2;
                }
            }
        }
    }

    let end_idx = row_off[lx] + (ly - lo[lx]);
    let mut st = if dm[end_idx] >= dx[end_idx] && dm[end_idx] >= dy[end_idx] {
        0u8
    } else if dx[end_idx] >= dy[end_idx] {
        1u8
    } else {
        2u8
    };

    let mut pairs = Vec::with_capacity(lx.min(ly));
    let mut i = lx;
    let mut j = ly;
    while i > 0 || j > 0 {
        if i == 0 {
            j -= 1;
            continue;
        }
        if j == 0 {
            i -= 1;
            continue;
        }
        let idx = row_off[i] + (j - lo[i]);
        match st {
            0 => {
                let ox = gene_x.codons[i - 1].to_codon_obs(gcode);
                let oy = gene_y.codons[j - 1].to_codon_obs(gcode);
                pairs.push((ox, oy));
                st = tb_m[idx];
                i -= 1;
                j -= 1;
            }
            1 => {
                st = tb_x[idx];
                i -= 1;
            }
            _ => {
                st = tb_y[idx];
                j -= 1;
            }
        }
    }
    pairs.reverse();
    pairs
}

/// Selects up to `R <= 8` informative MST branches spanning median divergence, aligns them
/// with fast banded 20x20 LG Viterbi (`< 3 ms`), and returns per-branch exact unambiguous
/// sense-codon pair tables `(u_sense, v_sense)` in deterministic canonical order.
pub fn extract_mst_codon_pairs_grouped(
    genes: &[DiscoveredGene],
    gcode: &GeneticCode,
    kmer_dists: &[f64],
) -> Vec<Vec<(u8, u8)>> {
    let n = genes.len();
    if n < 2 {
        return Vec::new();
    }

    let mst_edges = prim_mst(kmer_dists, n);
    if mst_edges.is_empty() {
        return Vec::new();
    }

    // Prefer MST edges in informative divergence window [0.04, 1.80] (p_AA in ~[0.02, 0.70])
    let mut in_window: Vec<(usize, usize, f64)> = mst_edges
        .iter()
        .copied()
        .filter(|&(_, _, d)| d >= 0.04 && d <= 1.80)
        .collect();

    let selected: Vec<(usize, usize, f64)> = if in_window.is_empty() {
        let mut all = mst_edges;
        all.sort_by(|a, b| {
            a.2.total_cmp(&b.2)
                .then_with(|| a.0.cmp(&b.0))
                .then_with(|| a.1.cmp(&b.1))
        });
        all.truncate(4.min(all.len()));
        all
    } else if in_window.len() <= 8 {
        in_window
    } else {
        // Deterministically pick 8 evenly spaced quantiles covering median divergence
        in_window.sort_by(|a, b| {
            a.2.total_cmp(&b.2)
                .then_with(|| a.0.cmp(&b.0))
                .then_with(|| a.1.cmp(&b.1))
        });
        let m = in_window.len();
        let mut chosen = Vec::with_capacity(8);
        for k in 0..8usize {
            let idx = (k * (m - 1)) / 7;
            chosen.push(in_window[idx]);
        }
        chosen
    };

    let lg = build_lg_ctmc();
    let lo_vec = lg.log_odds_matrix(0.80);
    let mut lg_lo = [0.0f32; NUM_AA * NUM_AA];
    lg_lo.copy_from_slice(&lo_vec);

    let per_edge_pairs: Vec<Vec<(u8, u8)>> = selected
        .par_iter()
        .map(|&(u, v, _)| {
            let obs_pairs = banded_lg_viterbi_align_obs(&genes[u], &genes[v], gcode, &lg_lo);
            let mut sense_pairs = Vec::with_capacity(obs_pairs.len());
            for (ox, oy) in obs_pairs {
                if let (CodonObs::Exact(su), CodonObs::Exact(sv)) = (ox, oy) {
                    sense_pairs.push((su, sv));
                }
            }
            sense_pairs
        })
        .collect();

    per_edge_pairs
}

/// Flattened compatibility wrapper returning pooled MST codon pairs.
pub fn extract_mst_codon_pairs(
    genes: &[DiscoveredGene],
    gcode: &GeneticCode,
    kmer_dists: &[f64],
) -> Vec<(u8, u8)> {
    let grouped = extract_mst_codon_pairs_grouped(genes, gcode, kmer_dists);
    let total: usize = grouped.iter().map(|v| v.len()).sum();
    let mut out = Vec::with_capacity(total);
    for v in grouped {
        out.extend_from_slice(&v);
    }
    out
}

/// Stage 3.0 universal family evolutionary model fitter returning `(FamilyCodonModel, kmer_dists)`.
/// Preserves per-MST-branch codon count tables for composite MAP `(kappa, omega)` estimation.
/// Short-circuits cleanly for `N <= 1`.
pub fn fit_family_model_stage3(
    genes: &[DiscoveredGene],
    gcode: &GeneticCode,
    syn_mode: SynMode,
    use_table_prior_only: bool,
    fixed_ctmc_params: Option<(f64, f64, f64, f64)>,
) -> (FamilyCodonModel, Vec<f64>) {
    let n = genes.len();
    if n <= 1 {
        let model = FamilyCodonModel::from_table_prior(gcode, None);
        return (model, vec![0.0; n * n]);
    }

    let kmer_dists = compute_kmer_distance_matrix(genes);
    let codon_slices: Vec<&[CodonSpan]> = genes.iter().map(|g| g.codons.as_slice()).collect();

    let mst_branch_pairs = if use_table_prior_only || fixed_ctmc_params.is_some() {
        Vec::new()
    } else {
        extract_mst_codon_pairs_grouped(genes, gcode, &kmer_dists)
    };

    let model = FamilyCodonModel::fit_family_grouped(
        gcode,
        &codon_slices,
        &mst_branch_pairs,
        syn_mode,
        fixed_ctmc_params,
    );
    (model, kmer_dists)
}
