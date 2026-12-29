/// BIONJ (Gascuel 1997) variance-weighted neighbor-joining guide tree builder
/// with Gerstein-Sonnhammer-Chothia (GSC) clade-balanced sequence weights.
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

#[derive(Clone, Debug)]
pub struct GuideTree {
    pub root: GuideNode,
}

impl GuideTree {
    pub fn singleton(idx: usize) -> Self {
        Self {
            root: GuideNode::Leaf(idx),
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
}

/// Builds a rooted BIONJ guide tree from an n x n symmetric evolutionary distance matrix.
pub fn build_bionj_tree(dists: &[f64], n: usize) -> GuideTree {
    assert_eq!(dists.len(), n * n);
    if n == 1 {
        return GuideTree::singleton(0);
    }
    if n == 2 {
        let d = (dists[1].max(0.01)) * 0.5;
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

    let mut d = dists.to_vec();
    let mut v = dists.to_vec(); // BIONJ variance matrix initialized equal to D
    let mut active: Vec<usize> = (0..n).collect();
    let mut nodes: Vec<Option<GuideNode>> = (0..n).map(|i| Some(GuideNode::Leaf(i))).collect();
    let mut cap = n;

    // Helper matrix indexing inside dynamic cap
    let mut dm = vec![0.0f64; (2 * n) * (2 * n)];
    let mut vm = vec![0.0f64; (2 * n) * (2 * n)];
    let stride = 2 * n;
    for i in 0..n {
        for j in 0..n {
            dm[i * stride + j] = d[i * n + j].max(0.0);
            vm[i * stride + j] = v[i * n + j].max(0.0);
        }
    }
    let _ = (&mut d, &mut v);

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

        // Select pair minimizing NJ Q-criterion
        let mut best_a = 0usize;
        let mut best_b = 1usize;
        let mut best_q = f64::INFINITY;
        for ai in 0..r {
            let i = active[ai];
            for bi in (ai + 1)..r {
                let j = active[bi];
                let q = (r as f64 - 2.0) * dm[i * stride + j] - row_sums[ai] - row_sums[bi];
                if q < best_q {
                    best_q = q;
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
        if la < 0.005 {
            la = 0.005;
        }
        if lb < 0.005 {
            lb = 0.005;
        }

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
            let d_new = lambda * (dm[ia * stride + k] - la)
                + (1.0 - lambda) * (dm[ib * stride + k] - lb);
            let d_new = d_new.max(0.0);
            let v_new = lambda * vm[ia * stride + k]
                + (1.0 - lambda) * vm[ib * stride + k]
                - lambda * (1.0 - lambda) * vab;
            let v_new = v_new.max(0.0);
            dm[new_id * stride + k] = d_new;
            dm[k * stride + new_id] = d_new;
            vm[new_id * stride + k] = v_new;
            vm[k * stride + new_id] = v_new;
        }

        let na = nodes[ia].take().unwrap();
        let nb = nodes[ib].take().unwrap();
        let mut leaves = match &na {
            GuideNode::Leaf(x) => vec![*x],
            GuideNode::Internal { leaves, .. } => leaves.clone(),
        };
        match &nb {
            GuideNode::Leaf(x) => leaves.push(*x),
            GuideNode::Internal { leaves: l2, .. } => leaves.extend_from_slice(l2),
        }
        nodes.push(Some(GuideNode::Internal {
            left: Box::new(na),
            right: Box::new(nb),
            left_len: la,
            right_len: lb,
            leaves,
        }));

        // Remove best_b first (larger index), then best_a
        active.remove(best_b);
        active.remove(best_a);
        active.push(new_id);
    }

    let ia = active[0];
    let ib = active[1];
    let dab = dm[ia * stride + ib].max(0.01);
    let na = nodes[ia].take().unwrap();
    let nb = nodes[ib].take().unwrap();
    let mut leaves = match &na {
        GuideNode::Leaf(x) => vec![*x],
        GuideNode::Internal { leaves, .. } => leaves.clone(),
    };
    match &nb {
        GuideNode::Leaf(x) => leaves.push(*x),
        GuideNode::Internal { leaves: l2, .. } => leaves.extend_from_slice(l2),
    }

    GuideTree {
        root: GuideNode::Internal {
            left: Box::new(na),
            right: Box::new(nb),
            left_len: 0.5 * dab,
            right_len: 0.5 * dab,
            leaves,
        },
    }
}

/// Computes normalized Gerstein-Sonnhammer-Chothia (1994) clade-balanced sequence weights.
/// Downweights densely sampled redundant clades while preserving divergent homologs.
pub fn gsc_weights(tree: &GuideTree, n: usize) -> Vec<f64> {
    fn recurse(node: &GuideNode, w: &mut [f64]) {
        match node {
            GuideNode::Leaf(i) => {
                w[*i] = 1.0;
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
    if s > 0.0 {
        for x in &mut w {
            *x /= s;
        }
    } else {
        let eq = 1.0 / n.max(1) as f64;
        w.fill(eq);
    }
    w
}
