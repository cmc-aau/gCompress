//! Genome ordering within species from FracMinHash sketches.
//!
//! Each genome is sketched as the hashes of its canonical k-mers under a cutoff that all genomes
//! of its species share. Inside a species, genomes are ordered by the leaf order of an
//! average-linkage (UPGMA) tree; species larger than `leaf_max` are first split by recursive
//! bisection around two distant pivots. Consecutive genomes are then close relatives, which helps
//! the pack's reference matcher, and when the planner cuts a big species into packs it cuts along
//! clusters.

use anyhow::{bail, Result};
use rayon::prelude::*;

#[derive(Clone, Debug)]
pub struct OrderParams {
    /// k-mer length (<= 31).
    pub k: u32,
    /// One in this many different k-mers is kept in a sketch (FracMinHash's scaled factor). A
    /// genome too small to keep about [`MIN_HASHES`] that way keeps a larger share.
    pub scaled: u64,
    /// Clusters up to this size get an exact UPGMA tree; larger ones are bisected first.
    pub leaf_max: usize,
}

impl OrderParams {
    /// Check the parameters: k from 1 to 31, a scaled factor of at least one, and clusters of at
    /// least one genome before bisection.
    pub fn check(&self) -> Result<()> {
        if !(1..=31).contains(&self.k) {
            bail!("k-mer length {} is not from 1 to 31", self.k);
        }
        if self.scaled == 0 {
            bail!("the scaled factor must be at least 1");
        }
        if self.leaf_max == 0 {
            bail!("leaf_max must be at least 1");
        }
        Ok(())
    }
}

impl Default for OrderParams {
    fn default() -> Self {
        OrderParams { k: 21, scaled: 1000, leaf_max: 1500 }
    }
}

/// About how many hashes a genome keeps at least, if it has that many k-mers: with fewer, close
/// relatives cannot be told apart.
pub const MIN_HASHES: u64 = 1000;

/// A FracMinHash sketch: every hash of a genome's k-mers up to a cutoff that depends on nothing
/// but `scaled`. Two sketches are compared under the lower of their cutoffs.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Sketch {
    /// The hashes, ascending and different.
    hashes: Vec<u64>,
    scaled: u64,
}

fn cutoff(scaled: u64) -> u64 {
    u64::MAX / scaled
}

impl Sketch {
    /// The hashes, ascending.
    pub fn hashes(&self) -> &[u64] {
        &self.hashes
    }

    /// One in this many different k-mers is kept.
    pub fn scaled(&self) -> u64 {
        self.scaled
    }

    /// The hashes this genome keeps with a larger scaled factor: exactly those a sketch made with
    /// it has.
    fn at(&self, scaled: u64) -> &[u64] {
        &self.hashes[..self.hashes.partition_point(|&h| h <= cutoff(scaled))]
    }
}

#[inline(always)]
fn mix64(mut x: u64) -> u64 {
    x ^= x >> 33;
    x = x.wrapping_mul(MIX.0);
    x ^= x >> 33;
    x = x.wrapping_mul(MIX.1);
    x ^ (x >> 33)
}

const MIX: (u64, u64) = (0xff51_afd7_ed55_8ccd, 0xc4ce_b9fe_1a85_ec53);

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

/// FracMinHash sketch of the canonical k-mers of a FASTA file's sequences. Header lines are
/// skipped; k-mers do not span records or non-ACGT bases. Fails if the parameters do not pass
/// [`OrderParams::check`].
pub fn sketch_fasta(fasta: &[u8], p: &OrderParams) -> Result<Sketch> {
    p.check()?;
    let (seq, ends) = codes(fasta);
    let scaled = p.scaled.min(seq.len() as u64 / MIN_HASHES).max(1);
    let mut hashes = Vec::with_capacity(seq.len() / scaled as usize * 5 / 4 + 64);
    let mut from = 0;
    for end in ends {
        scan(&seq[from..end], p.k as usize, cutoff(scaled), &mut hashes);
        from = end;
    }
    hashes.sort_unstable();
    hashes.dedup();
    hashes.shrink_to_fit();
    Ok(Sketch { hashes, scaled })
}

/// The sequences of a FASTA file as base codes (0-3; 4 for anything else) without line breaks, one
/// after the other, and where each ends.
fn codes(fasta: &[u8]) -> (Vec<u8>, Vec<usize>) {
    let mut seq = Vec::with_capacity(fasta.len());
    let mut ends = Vec::new();
    let mut at = 0;
    while at < fasta.len() {
        let eol = memchr::memchr(b'\n', &fasta[at..]).map_or(fasta.len(), |x| at + x);
        let line = &fasta[at..eol];
        if line.first() == Some(&b'>') {
            ends.push(seq.len());
        } else {
            seq.extend(line.strip_suffix(b"\r").unwrap_or(line).iter().map(|&b| CODE[b as usize]));
        }
        at = eol + 1;
    }
    ends.push(seq.len());
    (seq, ends)
}

/// Add to `out` the hash of every canonical k-mer of `seq` that is at most `cut`.
fn scan(seq: &[u8], k: usize, cut: u64, out: &mut Vec<u64>) {
    #[cfg(target_arch = "x86_64")]
    if seq.len() >= avx2::MIN_LEN && is_x86_feature_detected!("avx2") {
        // Rust requires `unsafe` to call code compiled for a CPU feature that the build does not
        // assume, as in `crate::md5mb`.
        #[allow(unsafe_code)]
        // SAFETY: AVX2 was just detected. Everything in `avx2` is safe code.
        return unsafe { avx2::scan(seq, k, cut, out) };
    }
    scan_plain(seq, k, cut, out);
}

fn scan_plain(seq: &[u8], k: usize, cut: u64, out: &mut Vec<u64>) {
    let mask = (1u64 << (2 * k)) - 1;
    let shift = 2 * (k as u32 - 1);
    let (mut fwd, mut rev, mut len) = (0u64, 0u64, 0usize);
    for &c in seq {
        len = if c > 3 { 0 } else { len + 1 };
        let c = (c & 3) as u64;
        fwd = ((fwd << 2) | c) & mask;
        rev = (rev >> 2) | ((3 - c) << shift);
        let h = mix64(fwd.min(rev));
        if h <= cut && len >= k {
            out.push(h);
        }
    }
}

/// Eight parts of a sequence hashed side by side on one core. skani does this with four.
#[cfg(target_arch = "x86_64")]
mod avx2 {
    use super::{scan_plain, MIX};
    use std::arch::x86_64::*;

    /// Shorter sequences are not worth dividing.
    pub const MIN_LEN: usize = 400;

    #[target_feature(enable = "avx2")]
    fn mul(a: __m256i, b: u64) -> __m256i {
        let (lo, hi) = (_mm256_set1_epi64x((b & 0xffff_ffff) as i64), _mm256_set1_epi64x((b >> 32) as i64));
        let cross = _mm256_add_epi64(_mm256_mul_epu32(_mm256_srli_epi64(a, 32), lo), _mm256_mul_epu32(a, hi));
        _mm256_add_epi64(_mm256_mul_epu32(a, lo), _mm256_slli_epi64(cross, 32))
    }

    /// `mix64` of four values
    #[target_feature(enable = "avx2")]
    fn mix(mut x: __m256i) -> __m256i {
        x = _mm256_xor_si256(x, _mm256_srli_epi64(x, 33));
        x = mul(x, MIX.0);
        x = _mm256_xor_si256(x, _mm256_srli_epi64(x, 33));
        x = mul(x, MIX.1);
        _mm256_xor_si256(x, _mm256_srli_epi64(x, 33))
    }

    /// The eight codes from `at`, the first in the lowest byte; 4 past the end
    #[inline(always)]
    fn eight(seq: &[u8], at: usize) -> i64 {
        match seq.get(at..at + 8) {
            Some(b) => i64::from_le_bytes(b.try_into().unwrap()),
            None => {
                let mut b = [4u8; 8];
                let rest = &seq[at.min(seq.len())..];
                b[..rest.len()].copy_from_slice(rest);
                i64::from_le_bytes(b)
            }
        }
    }

    /// Does what `scan_plain` does, in another order.
    #[target_feature(enable = "avx2")]
    pub fn scan(seq: &[u8], k: usize, cut: u64, out: &mut Vec<u64>) {
        // k-mers of each part; a part reaches k - 1 bases into the next
        let part = (seq.len() + 1).saturating_sub(k) / 8;
        let sign = _mm256_set1_epi64x(i64::MIN); // turns the signed comparison into an unsigned one
        let cut4 = _mm256_xor_si256(_mm256_set1_epi64x(cut as i64), sign);
        let mask = _mm256_set1_epi64x(((1u64 << (2 * k)) - 1) as i64);
        let (one, three, byte) = (_mm256_set1_epi64x(1), _mm256_set1_epi64x(3), _mm256_set1_epi64x(255));
        let shift = _mm_cvtsi32_si128(2 * (k as i32 - 1));
        let short = _mm256_set1_epi64x(k as i64 - 1);
        // for parts 0-3 and 4-7: the k-mer, its reverse complement, and the bases since the last
        // that is not A, C, G or T
        let mut state = [[_mm256_setzero_si256(); 3]; 2];
        let steps = if part == 0 { 0 } else { part + k - 1 };
        for at in (0..steps).step_by(8) {
            let next = |l: usize| eight(seq, l * part + at);
            let mut bases = [
                _mm256_set_epi64x(next(3), next(2), next(1), next(0)),
                _mm256_set_epi64x(next(7), next(6), next(5), next(4)),
            ];
            for _ in 0..(steps - at).min(8) {
                for (b, s) in bases.iter_mut().zip(&mut state) {
                    let code = _mm256_and_si256(*b, byte);
                    *b = _mm256_srli_epi64(*b, 8);
                    let c = _mm256_and_si256(code, three);
                    let [fwd, rev, len] = *s;
                    let fwd = _mm256_and_si256(_mm256_or_si256(_mm256_slli_epi64(fwd, 2), c), mask);
                    let rev = _mm256_or_si256(_mm256_srli_epi64(rev, 2), _mm256_sll_epi64(_mm256_xor_si256(c, three), shift));
                    let len = _mm256_andnot_si256(_mm256_cmpgt_epi64(code, three), _mm256_add_epi64(len, one));
                    *s = [fwd, rev, len];
                    let h = mix(_mm256_blendv_epi8(fwd, rev, _mm256_cmpgt_epi64(fwd, rev)));
                    let above = _mm256_cmpgt_epi64(_mm256_xor_si256(h, sign), cut4);
                    let keep = _mm256_andnot_si256(above, _mm256_cmpgt_epi64(len, short));
                    let mut keep = _mm256_movemask_pd(_mm256_castsi256_pd(keep));
                    if keep != 0 {
                        let a = [
                            _mm256_extract_epi64::<0>(h),
                            _mm256_extract_epi64::<1>(h),
                            _mm256_extract_epi64::<2>(h),
                            _mm256_extract_epi64::<3>(h),
                        ];
                        while keep != 0 {
                            out.push(a[keep.trailing_zeros() as usize] as u64);
                            keep &= keep - 1;
                        }
                    }
                }
            }
        }
        // the k-mers that eight equal parts leave over
        scan_plain(&seq[8 * part..], k, cut, out);
    }
}

/// Jaccard distance (1 - J) of two genomes by the hashes they share, of so many each.
fn jaccard(shared: usize, a: usize, b: usize) -> f32 {
    if a == 0 || b == 0 {
        return 1.0;
    }
    1.0 - shared as f32 / (a + b - shared) as f32
}

/// Jaccard distance (1 - J) between two genomes by their sketches.
pub fn distance(a: &Sketch, b: &Sketch) -> f32 {
    let scaled = a.scaled.max(b.scaled);
    let (a, b) = (a.at(scaled), b.at(scaled));
    let (mut i, mut j, mut shared) = (0, 0, 0);
    while i < a.len() && j < b.len() {
        shared += (a[i] == b[j]) as usize;
        let (x, y) = (a[i] <= b[j], b[j] <= a[i]);
        i += x as usize;
        j += y as usize;
    }
    jaccard(shared, a.len(), b.len())
}

/// Genomes that together hold the most sequence that others have too, of about `size` bases: indices
/// into `sketches`, of genomes of `bases` each. The first `n_first` are taken before any other.
///
/// Greedy: every k-mer hash is worth the number of other genomes that have it, and the genome whose
/// hashes are worth the most is taken, after which these are worth nothing. Ends early when nothing
/// is worth anything any more.
pub fn covering(sketches: &[Sketch], bases: &[u64], n_first: usize, size: u64) -> Vec<usize> {
    let scaled = sketches.iter().map(|s| s.scaled).max().unwrap_or(1);
    let mut all: Vec<(u64, u32)> = sketches.iter().enumerate().flat_map(|(i, s)| s.at(scaled).iter().map(move |&h| (h, i as u32))).collect();
    all.par_sort_unstable();
    let mut worth: Vec<u64> = Vec::new();
    let mut hashes_of: Vec<Vec<u32>> = vec![Vec::new(); sketches.len()];
    for x in all.chunk_by(|x, y| x.0 == y.0).filter(|x| x.len() > 1) {
        for &(_, i) in x {
            hashes_of[i as usize].push(worth.len() as u32);
        }
        worth.push(x.len() as u64 - 1);
    }
    drop(all);
    let mut taken = Vec::new();
    let mut left = size;
    for from in [0..n_first, n_first..sketches.len()] {
        let gain = |worth: &[u64], i: usize| hashes_of[i].iter().map(|&h| worth[h as usize]).sum::<u64>();
        // a genome is never worth more than when it was last looked at, so only the first of the
        // heap needs another look; ties go to the earlier genome
        let mut heap: std::collections::BinaryHeap<(u64, std::cmp::Reverse<usize>)> = from.map(|i| (gain(&worth, i), std::cmp::Reverse(i))).collect();
        while let Some((_, std::cmp::Reverse(i))) = heap.pop() {
            let now = (gain(&worth, i), std::cmp::Reverse(i));
            if heap.peek().is_some_and(|next| *next > now) {
                heap.push(now);
                continue;
            }
            // to the nearest genome
            if (now.0 == 0 && taken.len() >= n_first) || left < bases[i].div_ceil(2) {
                break;
            }
            left = left.saturating_sub(bases[i]);
            hashes_of[i].iter().for_each(|&h| worth[h as usize] = 0);
            taken.push(i);
        }
    }
    taken
}

/// Number of ones in both of two bit sets.
fn common_ones(a: &[u64], b: &[u64]) -> usize {
    a.iter().zip(b).map(|(x, y)| (x & y).count_ones() as usize).sum()
}

/// All distances between the genomes `ids`, as a square matrix. The result is that of
/// [`distance`] for each pair, but for the cutoff, which is the lowest of the whole group.
fn distances(ids: &[usize], sk: &[Sketch]) -> Vec<f32> {
    let n = ids.len();
    let scaled = ids.iter().map(|&i| sk[i].scaled).max().unwrap_or(1);
    let of: Vec<&[u64]> = ids.iter().map(|&i| sk[i].at(scaled)).collect();
    // the genomes that have each hash; a hash of one genome alone is shared by no pair
    let mut all: Vec<(u64, u32)> = of.iter().enumerate().flat_map(|(i, s)| s.iter().map(move |&h| (h, i as u32))).collect();
    all.par_sort_unstable();
    let mut lists: Vec<(usize, usize)> = Vec::new();
    let mut from = 0;
    for x in all.chunk_by(|x, y| x.0 == y.0) {
        if x.len() > 1 {
            lists.push((from, from + x.len()));
        }
        from += x.len();
    }
    let mut d = vec![0f32; n * n];
    // Two ways to count what the pairs share. Close relatives have most hashes in common, so there
    // are few different ones, and each genome is a small set of bits over them. Among distant
    // genomes there are many hashes, each in few genomes: going through the genomes that have
    // each of a genome's hashes, as skani does, then touches little.
    let words = lists.len().div_ceil(64);
    let touched: u64 = lists.iter().map(|l| ((l.1 - l.0) as u64).pow(2)).sum();
    if words as u64 * (n as u64).pow(2) <= touched {
        let mut bits = vec![0u64; words * n];
        for (h, l) in lists.iter().enumerate() {
            for x in &all[l.0..l.1] {
                bits[x.1 as usize * words + h / 64] |= 1 << (h % 64);
            }
        }
        drop(all);
        let of_bits = |i: usize| &bits[i * words..(i + 1) * words];
        d.par_chunks_mut(n).enumerate().for_each(|(i, row)| {
            for j in i + 1..n {
                row[j] = jaccard(common_ones(of_bits(i), of_bits(j)), of[i].len(), of[j].len());
            }
        });
    } else {
        let mut lists_of: Vec<Vec<u32>> = vec![Vec::new(); n];
        for (h, l) in lists.iter().enumerate() {
            for x in &all[l.0..l.1] {
                lists_of[x.1 as usize].push(h as u32);
            }
        }
        d.par_chunks_mut(n).enumerate().for_each_init(
            || vec![0u32; n],
            |shared, (i, row)| {
                shared.fill(0);
                for &h in &lists_of[i] {
                    let l = lists[h as usize];
                    for x in &all[l.0..l.1] {
                        shared[x.1 as usize] += 1;
                    }
                }
                for j in i + 1..n {
                    row[j] = jaccard(shared[j] as usize, of[i].len(), of[j].len());
                }
            },
        );
    }
    for i in 0..n {
        for j in i + 1..n {
            d[j * n + i] = d[i * n + j];
        }
    }
    d
}

/// Leaf order of an average-linkage tree over `ids` (indices into `sk`), via the
/// nearest-neighbour-chain algorithm on a full distance matrix.
fn upgma_order(ids: &[usize], sk: &[Sketch]) -> Vec<usize> {
    let n = ids.len();
    if n <= 2 {
        return ids.to_vec();
    }
    let mut d = distances(ids, sk);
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
pub fn order_cluster(ids: &[usize], sk: &[Sketch], p: &OrderParams) -> Result<Vec<usize>> {
    p.check()?;
    if let Some(&i) = ids.iter().find(|&&i| i >= sk.len()) {
        bail!("genome {i} has no sketch ({} sketches)", sk.len());
    }
    Ok(cluster(ids, sk, p))
}

/// How often one call may set a small group aside before it splits in the middle.
const MAX_PEELS: usize = 32;

fn cluster(ids: &[usize], sk: &[Sketch], p: &OrderParams) -> Vec<usize> {
    // Groups set aside on either side of `rest`, outermost first. Genomes far from all others
    // split off a few at a time: a call each would make the recursion as deep as the species is
    // large, so they are peeled in this loop, and after MAX_PEELS of them the rest is halved.
    let (mut front, mut back): (Vec<Vec<usize>>, Vec<Vec<usize>>) = (Vec::new(), Vec::new());
    let mut rest = ids.to_vec();
    let middle = loop {
        if rest.len() <= p.leaf_max.max(1) {
            break upgma_order(&rest, sk);
        }
        // bisection around two distant pivots
        let from = |g: usize| -> Vec<f32> { rest.par_iter().with_min_len(256).map(|&x| distance(&sk[g], &sk[x])).collect() };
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

/// A leaf's label as an accession: as it is, without spaces around it.
fn leaf_name(label: &[u8]) -> String {
    String::from_utf8_lossy(label).trim().to_string()
}

/// Leaf labels of a Newick tree in left-to-right order.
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
pub fn order_groups(groups: &[Vec<usize>], sk: &[Sketch], p: &OrderParams) -> Result<Vec<Vec<usize>>> {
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
        let sk: Vec<Sketch> = (0..20_000)
            .map(|_| {
                let mut s: Vec<u64> = (0..5).map(|_| rng(&mut seed)).collect();
                s.sort_unstable();
                Sketch { hashes: s, scaled: 1 }
            })
            .collect();
        let ids: Vec<usize> = (0..sk.len()).collect();
        let mut order = order_cluster(&ids, &sk, &OrderParams { leaf_max: 2, ..Default::default() }).unwrap();
        order.sort_unstable();
        assert!(order == ids);
    }

    #[test]
    fn sketch_and_distance() {
        let mut seed = 3u64;
        let p = OrderParams { k: 21, scaled: 200, leaf_max: 4 };
        let a: Vec<u8> = (0..200_000).map(|_| b"ACGT"[(rng(&mut seed) % 4) as usize]).collect();
        let mut b = a.clone();
        for _ in 0..2000 {
            let i = (rng(&mut seed) % b.len() as u64) as usize;
            b[i] = b"ACGT"[(rng(&mut seed) % 4) as usize];
        }
        let rc: Vec<u8> = a.iter().rev().map(|&x| match x { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }).collect();
        let c: Vec<u8> = (0..200_000).map(|_| b"ACGT"[(rng(&mut seed) % 4) as usize]).collect();
        let sk = |x: &[u8]| sketch_fasta(&fasta_of(x), &p).unwrap();
        let (sa, sb, src, sc) = (sk(&a), sk(&b), sk(&rc), sk(&c));
        assert!((800..1200).contains(&sa.hashes().len()), "about one in 200 of 200,000 k-mers: {}", sa.hashes().len());
        assert_eq!(distance(&sa, &src), 0.0, "canonical k-mers: reverse complement is identical");
        let dab = distance(&sa, &sb);
        assert!(dab > 0.05 && dab < 0.4, "{dab}");
        assert!(distance(&sa, &sc) > 0.99);
    }

    /// The hashes of a FASTA by the definition: each k-mer of each record, read from both strands.
    fn by_definition(records: &[&[u8]], k: usize, scaled: u64) -> Vec<u64> {
        let mut v = std::collections::BTreeSet::new();
        for w in records.iter().flat_map(|r| r.windows(k)) {
            let code = |b: u8| b"ACGT".iter().position(|&x| x == b.to_ascii_uppercase()).map(|x| x as u64);
            let Some(c) = w.iter().map(|&b| code(b)).collect::<Option<Vec<u64>>>() else { continue };
            let fwd = c.iter().fold(0, |x, &b| x << 2 | b);
            let rev = c.iter().rev().fold(0, |x, &b| x << 2 | (3 - b));
            let h = mix64(fwd.min(rev));
            if h <= u64::MAX / scaled {
                v.insert(h);
            }
        }
        v.into_iter().collect()
    }

    /// Hashing eight parts side by side, or not, finds what the definition says, whatever the
    /// lengths, with lowercase, other letters and Windows line ends.
    #[test]
    fn sketches_follow_the_definition() {
        let mut seed = 17u64;
        for k in [1usize, 2, 11, 21, 31] {
            for len in [0usize, 1, 20, 31, 399, 400, 401, 415, 463, 464, 465, 1000, 5003] {
                let mut seq: Vec<u8> = (0..len).map(|_| b"ACGTacgt"[(rng(&mut seed) % 8) as usize]).collect();
                for _ in 0..len / 150 {
                    let i = (rng(&mut seed) % len as u64) as usize;
                    seq[i] = b"NnRY-"[(rng(&mut seed) % 5) as usize];
                }
                let (first, second) = seq.split_at(len / 5);
                let mut fasta = Vec::new();
                for (r, eol) in [(first, &b"\r\n"[..]), (second, b"\n")] {
                    fasta.extend_from_slice(b">contig ACGTACGTACGTACGTACGTACGTACGTACGTACGT");
                    fasta.extend_from_slice(eol);
                    for l in r.chunks(70) {
                        fasta.extend_from_slice(l);
                        fasta.extend_from_slice(eol);
                    }
                }
                // scaled is 1 for so small a genome, or what its length allows
                let s = sketch_fasta(&fasta, &OrderParams { k: k as u32, ..Default::default() }).unwrap();
                assert_eq!(s.scaled(), (len as u64 / MIN_HASHES).max(1));
                assert_eq!(s.hashes(), by_definition(&[first, second], k, s.scaled()), "k={k} len={len}");
                // the two ways of hashing, at other cutoffs
                let code: Vec<u8> = seq.iter().map(|&b| CODE[b as usize]).collect();
                for scaled in [1, 3, 50] {
                    let (mut a, mut b) = (Vec::new(), Vec::new());
                    scan(&code, k, cutoff(scaled), &mut a);
                    scan_plain(&code, k, cutoff(scaled), &mut b);
                    a.sort_unstable();
                    b.sort_unstable();
                    assert_eq!(a, b, "k={k} len={len} scaled={scaled}");
                }
            }
        }
    }

    /// A small genome keeps a larger share of its k-mers, and is compared with a large one under
    /// the cutoff of the large one.
    #[test]
    fn small_genomes_have_finer_sketches() {
        let mut seed = 5u64;
        let big: Vec<u8> = (0..1_200_000).map(|_| b"ACGT"[(rng(&mut seed) % 4) as usize]).collect();
        let p = OrderParams::default();
        let (all, part) = (sketch_fasta(&fasta_of(&big), &p).unwrap(), sketch_fasta(&fasta_of(&big[..50_000]), &p).unwrap());
        assert_eq!((all.scaled(), part.scaled()), (1000, 50));
        assert!((800..1200).contains(&part.hashes().len()), "{}", part.hashes().len());
        // what is left of the finer sketch is the coarser one
        let coarse = Sketch { hashes: by_definition(&[&big[..50_000]], 21, 1000), scaled: 1000 };
        assert_eq!(part.at(1000), coarse.hashes());
        assert_eq!(distance(&all, &part), distance(&all, &coarse));
        let d = distances(&[0, 1], &[all.clone(), part.clone()]);
        assert_eq!(d, [0.0, distance(&all, &part), distance(&all, &part), 0.0]);
        // nothing to compare
        let none = sketch_fasta(b">x\nNNNN\n", &p).unwrap();
        assert_eq!((distance(&all, &none), distance(&none, &none)), (1.0, 1.0));
    }

    /// Both ways of counting shared hashes give the distance of each pair: bit sets for relatives,
    /// the index for strangers.
    #[test]
    fn covering_genomes() {
        let s = |h: &[u64]| Sketch { hashes: h.to_vec(), scaled: 1 };
        // 1-4 are in most genomes, 5 and 6 in two, 7-9 in one alone
        let sk = [s(&[1, 2, 3]), s(&[1, 2, 3, 4]), s(&[2, 3, 4, 7]), s(&[5, 6]), s(&[5, 6, 8, 9]), s(&[])];
        let sizes = [10; 6];
        assert_eq!(covering(&sk, &sizes, 0, 10), [1]);
        // what was taken is worth nothing: the lineage without any so far comes next
        assert_eq!(covering(&sk, &sizes, 0, 20), [1, 3]);
        assert_eq!(covering(&sk, &sizes, 0, 4), [0usize; 0], "to the nearest genome");
        // it ends when nothing new is left, however much would fit
        assert_eq!(covering(&sk, &sizes, 0, 1000), [1, 3]);
        // genomes to take first are taken whatever they are worth
        assert_eq!(covering(&sk[4..].iter().chain(&sk[..4]).cloned().collect::<Vec<_>>(), &sizes, 2, 30), [0, 1, 3]);
        assert_eq!(covering(&[], &[], 0, 1000), [0usize; 0]);
    }

    #[test]
    fn distances_of_a_group() {
        let mut seed = 23u64;
        for (n, pool, take) in [(60u64, 300u64, 200u64), (60, 1_000_000, 200), (3, 40, 0), (5, 1, 1), (2, 64, 64)] {
            let sk: Vec<Sketch> = (0..n)
                .map(|_| {
                    let h: std::collections::BTreeSet<u64> = (0..take).map(|_| rng(&mut seed) % pool).collect();
                    Sketch { hashes: h.into_iter().collect(), scaled: 1 }
                })
                .collect();
            let ids: Vec<usize> = (0..n as usize).rev().collect();
            let d = distances(&ids, &sk);
            for (i, &a) in ids.iter().enumerate() {
                for (j, &b) in ids.iter().enumerate() {
                    let want = if i == j { 0.0 } else { distance(&sk[a], &sk[b]) };
                    assert_eq!(d[i * ids.len() + j], want, "{a} {b} of {n} genomes, {pool} hashes");
                }
            }
        }
    }

    #[test]
    fn newick() {
        let t = b"((GB_GCA_1.1:0.4,(RS_GCF_2.1:0.3,GB_GCA_3.1:0.2)100.0:0.1)'100.0:g__X; s__Y':0.2,GCA_4.1)root;";
        // leaves are accessions as they are written
        assert_eq!(newick_leaves(t), vec!["GB_GCA_1.1", "RS_GCF_2.1", "GB_GCA_3.1", "GCA_4.1"]);
        // quoted leaves, with a quote, a bracket and a comma in the label
        let t = b"(('GB_GCA_1.1':0.4,( 'RS_GCF_2.1':0.3,GB_GCA_3.1)'100.0:g__X''s':0.1)'x':0.2,\n'a ''(b),':1)'root';";
        assert_eq!(newick_leaves(t), vec!["GB_GCA_1.1", "RS_GCF_2.1", "GB_GCA_3.1", "a '(b),"]);
        assert_eq!(newick_leaves(b"('open"), vec!["open"]);
    }

    #[test]
    fn ordering_groups_relatives() {
        // two clades of 6 genomes each, interleaved in input order
        let mut seed = 11u64;
        let p = OrderParams { k: 21, scaled: 250, leaf_max: 5 };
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
