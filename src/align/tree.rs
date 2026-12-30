//! BIONJ (Gascuel 1997) variance-weighted neighbor-joining guide tree builder strictly
//! in amino-acid substitution time (`tau_AA`), with canonical deterministic tie-breaking,
//! unrooted `(2N - 3)` edge decomposition for Plan-7 re-rooted Felsenstein profiling,
//! patristic/sparse distance utilities, and Gerstein-Sonnhammer-Chothia (GSC) weights.

use std::cmp::Ordering;
use std::collections::BinaryHeap;

#[derive(Clone, Debug)]
pub enum GuideNode {
    Leaf(usize),
    Internal {
        left: Box<GuideNode>,
        right: Box<GuideNode>,
        left_len: f64,
        right_len: f64,
        leaves: Vec<usize>,
    },
}

impl GuideNode {
    /// Minimum canonical leaf index under this subtree (used for canonical tie-breaking).
    pub fn min_leaf(&self) -> usize {
        match self {
            GuideNode::Leaf(id) => *id,
            GuideNode::Internal { leaves, .. } => leaves.iter().copied().min().unwrap_or(0),
        }
    }

    /// Number of leaves under this subtree.
    pub fn num_leaves(&self) -> usize {
        match self {
            GuideNode::Leaf(_) => 1,
            GuideNode::Internal { leaves, .. } => leaves.len(),
        }
    }

    /// Remaps leaf indices using `orig_of_canon[canon_idx] -> orig_idx`.
    pub fn remap_leaves(&self, orig_of_canon: &[usize]) -> GuideNode {
        match self {
            GuideNode::Leaf(id) => GuideNode::Leaf(orig_of_canon[*id]),
            GuideNode::Internal {
                left,
                right,
                left_len,
                right_len,
                leaves,
            } => {
                let mut new_leaves: Vec<usize> =
                    leaves.iter().map(|&id| orig_of_canon[id]).collect();
                new_leaves.sort_unstable();
                GuideNode::Internal {
                    left: Box::new(left.remap_leaves(orig_of_canon)),
                    right: Box::new(right.remap_leaves(orig_of_canon)),
                    left_len: *left_len,
                    right_len: *right_len,
                    leaves: new_leaves,
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct GuideTree {
    pub root: GuideNode,
}

/// One unrooted edge `(u, v)` with exact branch length `branch_len` (in `tau_AA` units)
/// and exact complementary leaf bipartitions `leaves_u ⊔ leaves_v = {0..N}`.
/// Canonically oriented so `leaves_u[0] < leaves_v[0]`.
#[derive(Clone, Debug)]
pub struct UnrootedEdge {
    pub u: usize,
    pub v: usize,
    pub branch_len: f64,
    pub leaves_u: Vec<usize>,
    pub leaves_v: Vec<usize>,
}

/// Unrooted binary tree representation with exact `2N - 3` edges (for `N >= 3`),
/// enabling exact re-rooting directly at either attachment endpoint of any cut edge.
#[derive(Clone, Debug)]
pub struct UnrootedTree {
    pub n_leaves: usize,
    pub n_nodes: usize,
    /// Sorted undirected adjacency lists: `adj[u]` contains `(neighbor, branch_len)`.
    pub adj: Vec<Vec<(usize, f64)>>,
    /// Exact unrooted edges sorted deterministically.
    pub edges: Vec<UnrootedEdge>,
}

impl UnrootedTree {
    /// Collects sorted leaf IDs (`node < n_leaves`) in the component reachable from `start`
    /// without traversing into `blocked`.
    pub fn subtree_leaves(&self, start: usize, blocked: usize) -> Vec<usize> {
        let mut leaves = Vec::new();
        let mut stack = vec![(start, blocked)];
        while let Some((u, par)) = stack.pop() {
            if u < self.n_leaves {
                leaves.push(u);
            }
            for &(w, _) in &self.adj[u] {
                if w != par {
                    stack.push((w, u));
                }
            }
        }
        leaves.sort_unstable();
        leaves
    }

    /// Computes a deterministic post-order node traversal and directed children lists
    /// for the subtree rooted directly at `root_u` with edge `(root_u, blocked_v)` cut.
    pub fn subtree_postorder(
        &self,
        root_u: usize,
        blocked_v: usize,
    ) -> (Vec<usize>, Vec<Vec<(usize, f64)>>) {
        let mut children: Vec<Vec<(usize, f64)>> = vec![Vec::new(); self.n_nodes];
        let mut order = Vec::new();
        let mut stack = vec![(root_u, blocked_v)];
        while let Some((u, par)) = stack.pop() {
            order.push(u);
            for &(w, bl) in &self.adj[u] {
                if w != par {
                    children[u].push((w, bl));
                    stack.push((w, u));
                }
            }
        }
        order.reverse();
        (order, children)
    }
}

impl GuideTree {
    pub fn singleton(idx: usize) -> Self {
        Self {
            root: GuideNode::Leaf(idx),
        }
    }

    /// Remaps all leaf IDs via `orig_of_canon` (used to restore input FASTA order).
    pub fn remap_leaves(&self, orig_of_canon: &[usize]) -> GuideTree {
        GuideTree {
            root: self.root.remap_leaves(orig_of_canon),
        }
    }

    /// Returns all non-trivial bipartitions induced by edges of the guide tree.
    pub fn bipartitions(&self, n: usize) -> Vec<Vec<usize>> {
        let mut splits = Vec::new();
        fn collect(node: &GuideNode, n: usize, out: &mut Vec<Vec<usize>>) {
            if let GuideNode::Internal { left, right, .. } = node {
                for child in [left.as_ref(), right.as_ref()] {
                    if let GuideNode::Internal { leaves, .. } = child {
                        if !leaves.is_empty() && leaves.len() < n {
                            out.push(leaves.clone());
                        }
                    }
                    collect(child, n, out);
                }
            }
        }
        collect(&self.root, n, &mut splits);
        splits
    }

    /// Converts this rooted binary guide tree into an exact unrooted tree with the
    /// degree-2 root suppressed (`2N - 3` edges for `N >= 3`; `1` edge for `N == 2`).
    pub fn to_unrooted(&self, n: usize) -> UnrootedTree {
        if n <= 1 {
            return UnrootedTree {
                n_leaves: n,
                n_nodes: n,
                adj: vec![Vec::new(); n],
                edges: Vec::new(),
            };
        }

        // Assign internal node IDs deterministically starting at `n` in pre-order.
        let max_nodes = 2 * n;
        let mut adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); max_nodes];
        let mut next_internal = n;

        fn assign_dfs(
            node: &GuideNode,
            adj: &mut [Vec<(usize, f64)>],
            next_internal: &mut usize,
        ) -> usize {
            match node {
                GuideNode::Leaf(id) => *id,
                GuideNode::Internal {
                    left,
                    right,
                    left_len,
                    right_len,
                    ..
                } => {
                    let my_id = *next_internal;
                    *next_internal += 1;
                    let lid = assign_dfs(left, adj, next_internal);
                    let rid = assign_dfs(right, adj, next_internal);
                    let bl_l = left_len.clamp(0.005, 5.0);
                    let bl_r = right_len.clamp(0.005, 5.0);
                    adj[my_id].push((lid, bl_l));
                    adj[lid].push((my_id, bl_l));
                    adj[my_id].push((rid, bl_r));
                    adj[rid].push((my_id, bl_r));
                    my_id
                }
            }
        }

        let root_id = assign_dfs(&self.root, &mut adj, &mut next_internal);
        adj.truncate(next_internal);

        // Suppress degree-2 root so the unrooted tree has exact (2N - 3) edges.
        if adj[root_id].len() == 2 {
            let (u, bu) = adj[root_id][0];
            let (v, bv) = adj[root_id][1];
            let combined = (bu + bv).clamp(0.005, 5.0);
            adj[u].retain(|&(w, _)| w != root_id);
            adj[v].retain(|&(w, _)| w != root_id);
            adj[u].push((v, combined));
            adj[v].push((u, combined));
            adj[root_id].clear();
        }

        for nbrs in &mut adj {
            nbrs.sort_unstable_by_key(|&(w, _)| w);
        }

        let mut tree = UnrootedTree {
            n_leaves: n,
            n_nodes: next_internal,
            adj,
            edges: Vec::new(),
        };

        let mut raw_edges: Vec<(usize, usize, f64)> = Vec::new();
        for u in 0..tree.n_nodes {
            for &(v, bl) in &tree.adj[u] {
                if u < v {
                    raw_edges.push((u, v, bl));
                }
            }
        }

        let mut edges = Vec::with_capacity(raw_edges.len());
        for (u, v, bl) in raw_edges {
            let lu = tree.subtree_leaves(u, v);
            let lv = tree.subtree_leaves(v, u);
            if lu.is_empty() || lv.is_empty() {
                continue;
            }
            if lu[0] <= lv[0] {
                edges.push(UnrootedEdge {
                    u,
                    v,
                    branch_len: bl,
                    leaves_u: lu,
                    leaves_v: lv,
                });
            } else {
                edges.push(UnrootedEdge {
                    u: v,
                    v: u,
                    branch_len: bl,
                    leaves_u: lv,
                    leaves_v: lu,
                });
            }
        }

        // Canonical edge ordering
        edges.sort_by(|a, b| {
            a.leaves_u[0]
                .cmp(&b.leaves_u[0])
                .then_with(|| a.leaves_v[0].cmp(&b.leaves_v[0]))
                .then_with(|| a.leaves_u.len().cmp(&b.leaves_u.len()))
        });

        tree.edges = edges;
        tree
    }

    /// Computes exact all-pairs `n x n` patristic (tree-path) distances between leaves.
    pub fn patristic_distances(&self, n: usize) -> Vec<f64> {
        let mut pat = vec![0.0f64; n * n];
        if n <= 1 {
            return pat;
        }
        let unrooted = self.to_unrooted(n);
        let mut stack: Vec<(usize, usize, f64)> = Vec::with_capacity(unrooted.n_nodes);
        for src in 0..n {
            stack.clear();
            stack.push((src, usize::MAX, 0.0));
            while let Some((u, par, dist)) = stack.pop() {
                if u < n {
                    pat[src * n + u] = dist;
                }
                for &(w, bl) in &unrooted.adj[u] {
                    if w != par {
                        stack.push((w, u, dist + bl));
                    }
                }
            }
        }
        // Enforce exact symmetry
        for i in 0..n {
            for j in (i + 1)..n {
                let d = 0.5 * (pat[i * n + j] + pat[j * n + i]);
                pat[i * n + j] = d;
                pat[j * n + i] = d;
            }
        }
        pat
    }

    /// Extracts up to `max_clades` nested clades of size `>= min_clade_size` from the
    /// rooted guide tree (always including the full root clade), sorted deterministically
    /// by `(clade_size desc, min_leaf asc)`. Used by Tier C hierarchical clade Profile-HMMs.
    pub fn extract_hierarchical_clades(
        &self,
        max_clades: usize,
        min_clade_size: usize,
    ) -> Vec<Vec<usize>> {
        let mut clades: Vec<Vec<usize>> = Vec::new();
        fn dfs(node: &GuideNode, min_sz: usize, out: &mut Vec<Vec<usize>>) {
            if let GuideNode::Internal {
                left,
                right,
                leaves,
                ..
            } = node
            {
                if leaves.len() >= min_sz {
                    let mut sorted = leaves.clone();
                    sorted.sort_unstable();
                    out.push(sorted);
                    dfs(left, min_sz, out);
                    dfs(right, min_sz, out);
                }
            }
        }
        dfs(&self.root, min_clade_size.max(2), &mut clades);
        if clades.is_empty() {
            match &self.root {
                GuideNode::Leaf(id) => clades.push(vec![*id]),
                GuideNode::Internal { leaves, .. } => {
                    let mut s = leaves.clone();
                    s.sort_unstable();
                    clades.push(s);
                }
            }
        }
        clades.sort_by(|a, b| {
            b.len()
                .cmp(&a.len())
                .then_with(|| a.first().cmp(&b.first()))
                .then_with(|| a.cmp(b))
        });
        clades.dedup();
        if clades.len() > max_clades.max(1) {
            clades.truncate(max_clades.max(1));
        }
        clades
    }
}

/// Builds a canonically rooted BIONJ guide tree from an `n x n` symmetric evolutionary
/// distance matrix (strictly in `tau_AA` units for v0.2, Patch U2 / RT-06).
///
/// Guarantees 100% deterministic tie-breaking by canonical `(min_leaf_lo, min_leaf_hi)`
/// indices (Patch U4 / RT-09).
pub fn build_bionj_tree(dists: &[f64], n: usize) -> GuideTree {
    assert_eq!(dists.len(), n * n);
    if n == 0 {
        return GuideTree::singleton(0);
    }
    if n == 1 {
        return GuideTree::singleton(0);
    }
    if n == 2 {
        let raw = dists[1];
        let d = if raw.is_finite() {
            raw.clamp(0.01, 10.0) * 0.5
        } else {
            0.5
        };
        return GuideTree {
            root: GuideNode::Internal {
                left: Box::new(GuideNode::Leaf(0)),
                right: Box::new(GuideNode::Leaf(1)),
                left_len: d,
                right_len: d,
                leaves: vec![0, 1],
            },
        };
    }

    let stride = 2 * n;
    let mut dm = vec![0.0f64; stride * stride];
    let mut vm = vec![0.0f64; stride * stride];
    for i in 0..n {
        for j in 0..n {
            if i == j {
                continue;
            }
            let dij = 0.5 * (dists[i * n + j] + dists[j * n + i]);
            let clean = if dij.is_finite() {
                dij.clamp(0.0, 20.0)
            } else {
                3.0
            };
            dm[i * stride + j] = clean;
            vm[i * stride + j] = clean;
        }
    }

    let mut active: Vec<usize> = (0..n).collect();
    let mut nodes: Vec<Option<GuideNode>> = (0..n).map(|i| Some(GuideNode::Leaf(i))).collect();
    let mut min_leaf: Vec<usize> = (0..n).collect();
    let mut cap = n;

    while active.len() > 2 {
        let r = active.len();
        let mut row_sums = vec![0.0f64; r];
        for (ai, &i) in active.iter().enumerate() {
            let mut s = 0.0f64;
            for &j in &active {
                if i != j {
                    s += dm[i * stride + j];
                }
            }
            row_sums[ai] = s;
        }

        // Select pair minimizing NJ Q-criterion with strict canonical tie-breaking
        let mut best_a = 0usize;
        let mut best_b = 1usize;
        let mut best_q = f64::INFINITY;
        let mut best_tie = (usize::MAX, usize::MAX);

        for ai in 0..r {
            let i = active[ai];
            let mli = min_leaf[i];
            for bi in (ai + 1)..r {
                let j = active[bi];
                let mlj = min_leaf[j];
                let q = (r as f64 - 2.0) * dm[i * stride + j] - row_sums[ai] - row_sums[bi];
                let tie = if mli <= mlj { (mli, mlj) } else { (mlj, mli) };
                let better = if (q - best_q).abs() <= 1e-12 {
                    tie < best_tie
                } else {
                    q < best_q
                };
                if better {
                    best_q = q;
                    best_tie = tie;
                    best_a = ai;
                    best_b = bi;
                }
            }
        }

        let ia = active[best_a];
        let ib = active[best_b];
        let dab = dm[ia * stride + ib].max(1e-6);
        let vab = vm[ia * stride + ib].max(1e-6);

        let mut la = 0.5 * dab + (row_sums[best_a] - row_sums[best_b]) / (2.0 * (r as f64 - 2.0));
        let mut lb = dab - la;
        if !la.is_finite() || la < 0.005 {
            la = 0.005;
        }
        if !lb.is_finite() || lb < 0.005 {
            lb = 0.005;
        }
        la = la.min(5.0);
        lb = lb.min(5.0);

        // BIONJ variance-weighting parameter lambda
        let mut sum_vdiff = 0.0f64;
        for &k in &active {
            if k != ia && k != ib {
                sum_vdiff += vm[ib * stride + k] - vm[ia * stride + k];
            }
        }
        let lambda = (0.5 + sum_vdiff / (2.0 * (r as f64 - 2.0) * vab)).clamp(0.0, 1.0);

        let new_id = cap;
        cap += 1;
        for &k in &active {
            if k == ia || k == ib {
                continue;
            }
            let d_new =
                (lambda * (dm[ia * stride + k] - la) + (1.0 - lambda) * (dm[ib * stride + k] - lb))
                    .max(0.0);
            let v_new = (lambda * vm[ia * stride + k]
                + (1.0 - lambda) * vm[ib * stride + k]
                - lambda * (1.0 - lambda) * vab)
                .max(0.0);
            dm[new_id * stride + k] = d_new;
            dm[k * stride + new_id] = d_new;
            vm[new_id * stride + k] = v_new;
            vm[k * stride + new_id] = v_new;
        }

        let na = nodes[ia].take().unwrap();
        let nb = nodes[ib].take().unwrap();
        let (left_node, right_node, left_len, right_len) = if na.min_leaf() <= nb.min_leaf() {
            (na, nb, la, lb)
        } else {
            (nb, na, lb, la)
        };
        let mut leaves = match &left_node {
            GuideNode::Leaf(x) => vec![*x],
            GuideNode::Internal { leaves, .. } => leaves.clone(),
        };
        match &right_node {
            GuideNode::Leaf(x) => leaves.push(*x),
            GuideNode::Internal { leaves: l2, .. } => leaves.extend_from_slice(l2),
        }
        leaves.sort_unstable();
        let new_ml = leaves[0];
        min_leaf.push(new_ml);

        nodes.push(Some(GuideNode::Internal {
            left: Box::new(left_node),
            right: Box::new(right_node),
            left_len,
            right_len,
            leaves,
        }));

        // Remove larger index first
        active.remove(best_b);
        active.remove(best_a);
        active.push(new_id);
    }

    let ia = active[0];
    let ib = active[1];
    let dab = dm[ia * stride + ib].clamp(0.01, 10.0);
    let na = nodes[ia].take().unwrap();
    let nb = nodes[ib].take().unwrap();
    let (left_node, right_node) = if na.min_leaf() <= nb.min_leaf() {
        (na, nb)
    } else {
        (nb, na)
    };
    let mut leaves = match &left_node {
        GuideNode::Leaf(x) => vec![*x],
        GuideNode::Internal { leaves, .. } => leaves.clone(),
    };
    match &right_node {
        GuideNode::Leaf(x) => leaves.push(*x),
        GuideNode::Internal { leaves: l2, .. } => leaves.extend_from_slice(l2),
    }
    leaves.sort_unstable();

    GuideTree {
        root: GuideNode::Internal {
            left: Box::new(left_node),
            right: Box::new(right_node),
            left_len: 0.5 * dab,
            right_len: 0.5 * dab,
            leaves,
        },
    }
}

/// Computes normalized Gerstein-Sonnhammer-Chothia (1994) clade-balanced sequence weights.
/// Downweights densely sampled redundant clades while preserving divergent homologs.
pub fn gsc_weights(tree: &GuideTree, n: usize) -> Vec<f64> {
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return vec![1.0];
    }

    fn recurse(node: &GuideNode, w: &mut [f64]) {
        match node {
            GuideNode::Leaf(i) => {
                w[*i] = 0.0;
            }
            GuideNode::Internal {
                left,
                right,
                left_len,
                right_len,
                ..
            } => {
                recurse(left, w);
                recurse(right, w);

                let add_branch = |sub: &GuideNode, branch_len: f64, w: &mut [f64]| {
                    let bl = branch_len.max(0.005);
                    match sub {
                        GuideNode::Leaf(i) => {
                            w[*i] += bl;
                        }
                        GuideNode::Internal { leaves, .. } => {
                            let sum_sub: f64 = leaves.iter().map(|&i| w[i]).sum();
                            if sum_sub > 0.0 {
                                for &i in leaves {
                                    w[i] += bl * (w[i] / sum_sub);
                                }
                            } else {
                                let each = bl / leaves.len().max(1) as f64;
                                for &i in leaves {
                                    w[i] += each;
                                }
                            }
                        }
                    }
                };
                add_branch(left, *left_len, w);
                add_branch(right, *right_len, w);
            }
        }
    }

    let mut w = vec![0.0f64; n];
    recurse(&tree.root, &mut w);
    let s: f64 = w.iter().sum();
    if s > 0.0 && s.is_finite() {
        for x in &mut w {
            *x /= s;
        }
    } else {
        let eq = 1.0 / (n as f64);
        w.fill(eq);
    }
    w
}

#[derive(Clone, Copy)]
struct HeapState {
    dist: f64,
    node: usize,
}

impl PartialEq for HeapState {
    fn eq(&self, other: &Self) -> bool {
        self.node == other.node && self.dist.to_bits() == other.dist.to_bits()
    }
}

impl Eq for HeapState {}

impl Ord for HeapState {
    fn cmp(&self, other: &Self) -> Ordering {
        // Min-heap by (dist asc, node asc)
        other
            .dist
            .total_cmp(&self.dist)
            .then_with(|| other.node.cmp(&self.node))
    }
}

impl PartialOrd for HeapState {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Imputes a complete symmetric `n x n` evolutionary distance matrix from a sparse
/// set of observed Pair-HMM edges `(u, v, tau_aa)` using exact deterministic Dijkstra
/// shortest-path additive projection, falling back to `fallback_dists` if disconnected.
pub fn impute_sparse_distances(
    n: usize,
    known_edges: &[(usize, usize, f64)],
    fallback_dists: &[f64],
) -> Vec<f64> {
    let mut out = vec![0.0f64; n * n];
    if n <= 1 {
        return out;
    }

    let mut adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    let mut known = vec![false; n * n];
    for &(u, v, d_raw) in known_edges {
        if u < n && v < n && u != v {
            let d = if d_raw.is_finite() {
                d_raw.clamp(0.005, 8.0)
            } else {
                1.5
            };
            adj[u].push((v, d));
            adj[v].push((u, d));
            out[u * n + v] = d;
            out[v * n + u] = d;
            known[u * n + v] = true;
            known[v * n + u] = true;
        }
    }
    for nbrs in &mut adj {
        nbrs.sort_unstable_by_key(|&(v, _)| v);
    }

    let mut dist = vec![f64::INFINITY; n];
    let mut heap = BinaryHeap::new();
    for src in 0..n {
        dist.fill(f64::INFINITY);
        dist[src] = 0.0;
        heap.clear();
        heap.push(HeapState {
            dist: 0.0,
            node: src,
        });
        while let Some(HeapState { dist: d_u, node: u }) = heap.pop() {
            if d_u > dist[u] + 1e-12 {
                continue;
            }
            for &(v, w) in &adj[u] {
                let nd = d_u + w;
                if nd < dist[v] {
                    dist[v] = nd;
                    heap.push(HeapState { dist: nd, node: v });
                }
            }
        }
        for dst in 0..n {
            if src == dst || known[src * n + dst] {
                continue;
            }
            let imputed = if dist[dst].is_finite() {
                dist[dst].clamp(0.005, 8.0)
            } else if fallback_dists.len() == n * n {
                fallback_dists[src * n + dst].clamp(0.02, 8.0)
            } else {
                2.5
            };
            out[src * n + dst] = imputed;
        }
    }

    // Symmetrize strictly
    for i in 0..n {
        out[i * n + i] = 0.0;
        for j in (i + 1)..n {
            let d = 0.5 * (out[i * n + j] + out[j * n + i]);
            out[i * n + j] = d;
            out[j * n + i] = d;
        }
    }
    out
}
