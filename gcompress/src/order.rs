//! Genome ordering within species from MinHash sketches.
//!
//! Each genome is sketched as the bottom-`s` hashes of its canonical k-mers. Inside a species,
//! genomes are ordered by the leaf order of an average-linkage (UPGMA) tree; species larger than
//! `leaf_max` are first split by recursive bisection around two distant pivots. Consecutive
//! genomes are then close relatives, which helps the pack's reference matcher, and when the
//! planner cuts a big species into packs it cuts along clusters.

use anyhow::{bail, Result};
use rayon::prelude::*;
use std::collections::{BinaryHeap, HashSet};

#[derive(Clone, Debug)]
pub struct OrderParams {
    /// k-mer length (<= 31).
    pub k: u32,
    /// Sketch size (bottom-s hashes).
    pub sketch: usize,
    /// Clusters up to this size get an exact UPGMA tree; larger ones are bisected first.
    pub leaf_max: usize,
}

impl OrderParams {
    /// Check the parameters: k from 1 to 31, a sketch of at least one hash, and clusters of at
    /// least one genome before bisection.
    pub fn check(&self) -> Result<()> {
        if !(1..=31).contains(&self.k) {
            bail!("k-mer length {} is not from 1 to 31", self.k);
        }
        if self.sketch == 0 {
            bail!("the sketch size must be at least 1");
        }
        if self.leaf_max == 0 {
            bail!("leaf_max must be at least 1");
        }
        Ok(())
    }
}

impl Default for OrderParams {
    fn default() -> Self {
        OrderParams { k: 21, sketch: 1000, leaf_max: 1500 }
    }
}

#[inline]
fn mix64(mut x: u64) -> u64 {
    x ^= x >> 33;
    x = x.wrapping_mul(0xff51_afd7_ed55_8ccd);
    x ^= x >> 33;
    x = x.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    x ^ (x >> 33)
}

const CODE: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b'a' as usize] = 0;
    t[b'c' as usize] = 1;
    t[b'g' as usize] = 2;
    t[b't' as usize] = 3;
    t
};

/// Bottom-`s` MinHash sketch (sorted ascending) of the canonical k-mers of a FASTA file's
/// sequences. Header lines are skipped; k-mers do not span records or non-ACGT bases. Fails if
/// the parameters do not pass [`OrderParams::check`].
pub fn sketch_fasta(fasta: &[u8], p: &OrderParams) -> Result<Vec<u64>> {
    p.check()?;
    Ok(sketch(fasta, p))
}

fn sketch(fasta: &[u8], p: &OrderParams) -> Vec<u64> {
    let k = p.k as usize;
    let mask = (1u64 << (2 * k)) - 1;
    let shift = 2 * (k as u32 - 1);
    let mut heap: BinaryHeap<u64> = BinaryHeap::with_capacity(p.sketch + 1);
    let mut members: HashSet<u64> = HashSet::with_capacity(p.sketch * 2);
    let (mut fwd, mut rev, mut len) = (0u64, 0u64, 0usize);
    let mut in_header = false;
    let mut at_line_start = true;
    for &b in fasta {
        if at_line_start && b == b'>' {
            in_header = true;
            len = 0;
        }
        at_line_start = b == b'\n';
        if in_header {
            if b == b'\n' {
                in_header = false;
            }
            continue;
        }
        if b == b'\n' || b == b'\r' {
            continue;
        }
        let c = CODE[b as usize];
        if c > 3 {
            len = 0;
            continue;
        }
        fwd = ((fwd << 2) | c as u64) & mask;
        rev = (rev >> 2) | ((3 - c as u64) << shift);
        len += 1;
        if len >= k {
            let h = mix64(fwd.min(rev));
            if heap.len() < p.sketch {
                if members.insert(h) {
                    heap.push(h);
                }
            } else if h < *heap.peek().unwrap() && !members.contains(&h) {
                let old = heap.pop().unwrap();
                members.remove(&old);
                members.insert(h);
                heap.push(h);
            }
        }
    }
    let mut v = heap.into_vec();
    v.sort_unstable();
    v
}

/// Mash-style Jaccard distance (1 - J) between two sorted bottom sketches.
pub fn distance(a: &[u64], b: &[u64], s: usize) -> f32 {
    if a.is_empty() || b.is_empty() {
        return 1.0;
    }
    let (mut i, mut j, mut n, mut shared) = (0usize, 0usize, 0usize, 0usize);
    while n < s && i < a.len() && j < b.len() {
        if a[i] == b[j] {
            shared += 1;
            i += 1;
            j += 1;
        } else if a[i] < b[j] {
            i += 1;
        } else {
            j += 1;
        }
        n += 1;
    }
    while n < s && (i < a.len() || j < b.len()) {
        if i < a.len() {
            i += 1;
        } else {
            j += 1;
        }
        n += 1;
    }
    1.0 - shared as f32 / n.max(1) as f32
}

/// Leaf order of an average-linkage tree over `ids` (indices into `sk`), via the
/// nearest-neighbour-chain algorithm on a full distance matrix.
fn upgma_order(ids: &[usize], sk: &[Vec<u64>], s: usize) -> Vec<usize> {
    let n = ids.len();
    if n <= 2 {
        return ids.to_vec();
    }
    let mut d = vec![0f32; n * n];
    for i in 0..n {
        for j in i + 1..n {
            let x = distance(&sk[ids[i]], &sk[ids[j]], s);
            d[i * n + j] = x;
            d[j * n + i] = x;
        }
    }
    let d0 = d.clone(); // leaf-to-leaf distances (d is overwritten by the linkage updates)
    // tree nodes: 0..n leaves, n.. internal: (left, right, flip left, flip right)
    let mut children: Vec<(usize, usize, bool, bool)> = Vec::with_capacity(n - 1);
    // first and last leaf of each node's (oriented) leaf sequence
    let mut ends: Vec<(usize, usize)> = (0..n).map(|i| (i, i)).collect();
    let mut node_of: Vec<usize> = (0..n).collect();
    let mut size = vec![1f32; n];
    let mut active = vec![true; n];
    let mut n_active = n;
    let mut chain: Vec<usize> = Vec::new();
    while n_active > 1 {
        if chain.is_empty() {
            chain.push(active.iter().position(|&x| x).unwrap());
        }
        let a = *chain.last().unwrap();
        let prev = if chain.len() >= 2 { Some(chain[chain.len() - 2]) } else { None };
        let mut best = usize::MAX;
        let mut bd = f32::INFINITY;
        for j in 0..n {
            if j != a && active[j] {
                let x = d[a * n + j];
                if x < bd || (x == bd && Some(j) == prev) {
                    bd = x;
                    best = j;
                }
            }
        }
        if Some(best) == prev {
            chain.pop();
            chain.pop();
            let b = best;
            let (sa, sb) = (size[a], size[b]);
            for j in 0..n {
                if active[j] && j != a && j != b {
                    let x = (sa * d[a * n + j] + sb * d[b * n + j]) / (sa + sb);
                    d[a * n + j] = x;
                    d[j * n + a] = x;
                }
            }
            active[b] = false;
            n_active -= 1;
            size[a] = sa + sb;
            // orient the two subtrees so that the leaves meeting at the junction are closest
            let (na, nb) = (node_of[a], node_of[b]);
            let ((fa, la), (fb, lb)) = (ends[na], ends[nb]);
            let opts = [(false, false, la, fb), (true, false, fa, fb), (false, true, la, lb), (true, true, fa, lb)];
            let &(ra, rb, _, _) = opts.iter().min_by(|x, y| d0[x.2 * n + x.3].total_cmp(&d0[y.2 * n + y.3])).unwrap();
            let first = if ra { la } else { fa };
            let last = if rb { fb } else { lb };
            children.push((na, nb, ra, rb));
            ends.push((first, last));
            node_of[a] = n + children.len() - 1;
        } else {
            chain.push(best);
        }
    }
    // iterative DFS from the root
    let root = n + children.len() - 1;
    let mut out = Vec::with_capacity(n);
    let mut stack = vec![(root, false)];
    while let Some((x, rv)) = stack.pop() {
        if x < n {
            out.push(ids[x]);
        } else {
            let (l, r, ra, rb) = children[x - n];
            if !rv {
                stack.push((r, rb));
                stack.push((l, ra));
            } else {
                stack.push((l, !ra));
                stack.push((r, !rb));
            }
        }
    }
    out
}

/// Order `ids` (indices into `sk`) so that close relatives are adjacent. Fails if an id is not
/// one of `sk`, or the parameters do not pass [`OrderParams::check`].
pub fn order_cluster(ids: &[usize], sk: &[Vec<u64>], p: &OrderParams) -> Result<Vec<usize>> {
    p.check()?;
    if let Some(&i) = ids.iter().find(|&&i| i >= sk.len()) {
        bail!("genome {i} has no sketch ({} sketches)", sk.len());
    }
    Ok(cluster(ids, sk, p))
}

/// How often one call may set a small group aside before it splits in the middle.
const MAX_PEELS: usize = 32;

fn cluster(ids: &[usize], sk: &[Vec<u64>], p: &OrderParams) -> Vec<usize> {
    let s = p.sketch;
    // Groups set aside on either side of `rest`, outermost first. Genomes far from all others
    // split off a few at a time: a call each would make the recursion as deep as the species is
    // large, so they are peeled in this loop, and after MAX_PEELS of them the rest is halved.
    let (mut front, mut back): (Vec<Vec<usize>>, Vec<Vec<usize>>) = (Vec::new(), Vec::new());
    let mut rest = ids.to_vec();
    let middle = loop {
        if rest.len() <= p.leaf_max.max(1) {
            break upgma_order(&rest, sk, s);
        }
        // bisection around two distant pivots
        let from = |g: usize| -> Vec<f32> { rest.par_iter().with_min_len(256).map(|&x| distance(&sk[g], &sk[x], s)).collect() };
        let far = |d: &[f32]| -> usize { rest[(0..d.len()).max_by(|&x, &y| d[x].total_cmp(&d[y])).unwrap()] };
        let b = far(&from(rest[0]));
        let db = from(b);
        let c = far(&db);
        let dc = from(c);
        let (mut left, mut right): (Vec<usize>, Vec<usize>) = (Vec::new(), Vec::new());
        for (i, &x) in rest.iter().enumerate() {
            if db[i] <= dc[i] {
                left.push(x);
            } else {
                right.push(x);
            }
        }
        let small = left.len().min(right.len());
        if small == 0 || (front.len() + back.len() >= MAX_PEELS && small * 16 < rest.len()) {
            // all equidistant (e.g. identical sketches), or outliers without end: split in half
            let mut at: Vec<usize> = (0..rest.len()).collect();
            at.sort_by(|&x, &y| (db[x] - dc[x]).total_cmp(&(db[y] - dc[y])));
            let all: Vec<usize> = at.into_iter().map(|i| rest[i]).collect();
            (left, right) = (all[..all.len() / 2].to_vec(), all[all.len() / 2..].to_vec());
        } else if small * 16 < rest.len() {
            if left.len() < right.len() {
                front.push(cluster(&left, sk, p));
                rest = right;
            } else {
                back.push(cluster(&right, sk, p));
                rest = left;
            }
            continue;
        }
        let (mut l, r) = rayon::join(|| cluster(&left, sk, p), || cluster(&right, sk, p));
        l.extend(r);
        break l;
    };
    let mut out: Vec<usize> = front.into_iter().flatten().collect();
    out.extend(middle);
    out.extend(back.into_iter().rev().flatten());
    out
}

/// A leaf's label as an accession: without GTDB's `RS_` or `GB_` prefix.
fn leaf_name(label: &[u8]) -> String {
    let lab = String::from_utf8_lossy(label);
    let lab = lab.trim();
    lab.strip_prefix("RS_").or_else(|| lab.strip_prefix("GB_")).unwrap_or(lab).to_string()
}

/// Leaf labels of a Newick tree in left-to-right order, with GTDB's `RS_`/`GB_` prefixes removed.
pub fn newick_leaves(nwk: &[u8]) -> Vec<String> {
    let mut out = Vec::new();
    let mut i = 0;
    let mut prev = b'(';
    while i < nwk.len() {
        let c = nwk[i];
        if c == b'\'' {
            // a quoted label, in which '' is a quote: a leaf's, or an internal node's
            let mut lab = Vec::new();
            i += 1;
            while i < nwk.len() {
                if nwk[i] == b'\'' {
                    if nwk.get(i + 1) != Some(&b'\'') {
                        break;
                    }
                    i += 1;
                }
                lab.push(nwk[i]);
                i += 1;
            }
            i += 1;
            if prev == b'(' || prev == b',' {
                out.push(leaf_name(&lab));
            }
            prev = b'x';
            continue;
        }
        if c == b'(' || c == b',' || c == b')' || c == b':' || c == b';' || c.is_ascii_whitespace() {
            if c == b':' {
                // skip branch length
                i += 1;
                while i < nwk.len() && !matches!(nwk[i], b',' | b')' | b';') {
                    i += 1;
                }
                prev = b'x';
                continue;
            }
            if !c.is_ascii_whitespace() {
                prev = c;
            }
            i += 1;
            continue;
        }
        let st = i;
        while i < nwk.len() && !matches!(nwk[i], b'(' | b',' | b')' | b':' | b';') {
            i += 1;
        }
        if prev == b'(' || prev == b',' {
            out.push(leaf_name(&nwk[st..i]));
        }
        prev = b'x';
    }
    out
}

/// Order the genomes of each group (e.g. species). `groups` lists indices into `sk`; returns
/// the ordered indices of each group.
pub fn order_groups(groups: &[Vec<usize>], sk: &[Vec<u64>], p: &OrderParams) -> Result<Vec<Vec<usize>>> {
    groups.par_iter().map(|g| if g.len() < 3 { Ok(g.clone()) } else { order_cluster(g, sk, p) }).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rng(seed: &mut u64) -> u64 {
        *seed ^= *seed << 13;
        *seed ^= *seed >> 7;
        *seed ^= *seed << 17;
        *seed
    }

    fn fasta_of(seq: &[u8]) -> Vec<u8> {
        let mut v = b">x\n".to_vec();
        for c in seq.chunks(80) {
            v.extend_from_slice(c);
            v.push(b'\n');
        }
        v
    }

    /// Third review, B64: genomes with nothing in common split off one at a time, which must
    /// neither recurse as deep as there are genomes nor take quadratic time.
    #[test]
    fn unrelated_genomes_do_not_recurse_deeply() {
        let mut seed = 11u64;
        let sk: Vec<Vec<u64>> = (0..20_000)
            .map(|_| {
                let mut s: Vec<u64> = (0..5).map(|_| rng(&mut seed)).collect();
                s.sort_unstable();
                s
            })
            .collect();
        let ids: Vec<usize> = (0..sk.len()).collect();
        let mut order = order_cluster(&ids, &sk, &OrderParams { k: 21, sketch: 5, leaf_max: 2 }).unwrap();
        order.sort_unstable();
        assert!(order == ids);
    }

    #[test]
    fn sketch_and_distance() {
        let mut seed = 3u64;
        let p = OrderParams { k: 21, sketch: 500, leaf_max: 4 };
        let a: Vec<u8> = (0..200_000).map(|_| b"ACGT"[(rng(&mut seed) % 4) as usize]).collect();
        let mut b = a.clone();
        for _ in 0..2000 {
            let i = (rng(&mut seed) % b.len() as u64) as usize;
            b[i] = b"ACGT"[(rng(&mut seed) % 4) as usize];
        }
        let rc: Vec<u8> = a.iter().rev().map(|&x| match x { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }).collect();
        let c: Vec<u8> = (0..200_000).map(|_| b"ACGT"[(rng(&mut seed) % 4) as usize]).collect();
        let (sa, sb, src, sc) = (sketch(&fasta_of(&a), &p), sketch(&fasta_of(&b), &p), sketch(&fasta_of(&rc), &p), sketch(&fasta_of(&c), &p));
        assert_eq!(sa.len(), 500);
        assert_eq!(distance(&sa, &src, 500), 0.0, "canonical k-mers: reverse complement is identical");
        let dab = distance(&sa, &sb, 500);
        assert!(dab > 0.05 && dab < 0.4, "{dab}");
        assert!(distance(&sa, &sc, 500) > 0.99);
    }

    #[test]
    fn newick() {
        let t = b"((GB_GCA_1.1:0.4,(RS_GCF_2.1:0.3,GB_GCA_3.1:0.2)100.0:0.1)'100.0:g__X; s__Y':0.2,GCA_4.1)root;";
        assert_eq!(newick_leaves(t), vec!["GCA_1.1", "GCF_2.1", "GCA_3.1", "GCA_4.1"]);
        // quoted leaves, with a quote, a bracket and a comma in the label
        let t = b"(('GB_GCA_1.1':0.4,( 'RS_GCF_2.1':0.3,GB_GCA_3.1)'100.0:g__X''s':0.1)'x':0.2,\n'a ''(b),':1)'root';";
        assert_eq!(newick_leaves(t), vec!["GCA_1.1", "GCF_2.1", "GCA_3.1", "a '(b),"]);
        assert_eq!(newick_leaves(b"('open"), vec!["open"]);
    }

    #[test]
    fn ordering_groups_relatives() {
        // two clades of 6 genomes each, interleaved in input order
        let mut seed = 11u64;
        let p = OrderParams { k: 21, sketch: 400, leaf_max: 5 };
        let roots: Vec<Vec<u8>> = (0..2).map(|_| (0..100_000).map(|_| b"ACGT"[(rng(&mut seed) % 4) as usize]).collect()).collect();
        let mut sk = Vec::new();
        for i in 0..12 {
            let mut g = roots[i % 2].clone();
            for _ in 0..500 {
                let j = (rng(&mut seed) % g.len() as u64) as usize;
                g[j] = b"ACGT"[(rng(&mut seed) % 4) as usize];
            }
            sk.push(sketch_fasta(&fasta_of(&g), &p).unwrap());
        }
        let ids: Vec<usize> = (0..12).collect();
        for leaf_max in [5, 100] {
            let o = order_cluster(&ids, &sk, &OrderParams { leaf_max, ..p.clone() }).unwrap();
            let mut sorted = o.clone();
            sorted.sort();
            assert_eq!(sorted, ids);
            let switches = o.windows(2).filter(|w| w[0] % 2 != w[1] % 2).count();
            assert_eq!(switches, 1, "clades must be contiguous: {o:?}");
        }
    }
}
