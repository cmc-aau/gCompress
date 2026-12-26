//! Genome ordering from FracMinHash sketches: within species, and of species.
//!
//! Each genome is sketched as the hashes of its canonical k-mers under a cutoff that all genomes
//! of its species share. Inside a species, genomes are ordered by the leaf order of an
//! average-linkage (UPGMA) tree. Of a species larger than `leaf_max`, the tree is one of its
//! `leaf_max` most different genomes, and the others are ordered around the nearest of these.
//! Consecutive genomes are then close relatives, which helps the pack's reference matcher, and
//! when the planner cuts a big species into packs it cuts along clusters.
//!
//! Species, of which many share a pack, are ordered level by level through their lineages
//! ([`order_lineages`]).

use anyhow::{bail, Result};
use rayon::prelude::*;

#[derive(Clone, Debug)]
pub struct OrderParams {
    /// k-mer length (<= 31).
    pub k: u32,
    /// One in this many different k-mers is kept in a sketch (FracMinHash's scaled factor). A
    /// genome too small to keep about [`MIN_HASHES`] that way keeps a larger share.
    pub scaled: u64,
    /// The most genomes in one UPGMA tree, which takes 4 bytes for each pair of them. A larger
    /// group is ordered around this many of its genomes.
    pub leaf_max: usize,
}

impl OrderParams {
    /// Check the parameters: k from 1 to 31, a scaled factor of at least one, and trees of at
    /// least one genome.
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
        OrderParams { k: 21, scaled: 1000, leaf_max: 50_000 }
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
    distance_at(a, b, a.scaled.max(b.scaled))
}

/// The scaled factor under which all of `ids` can be compared.
fn coarsest(ids: &[usize], sk: &[Sketch]) -> u64 {
    ids.iter().map(|&i| sk[i].scaled).max().unwrap_or(1)
}

fn distance_at(a: &Sketch, b: &Sketch, scaled: u64) -> f32 {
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

/// What a group of genomes needs to count the hashes that any two of them share, under the lowest
/// cutoff among them.
///
/// There are two ways to count. Hashes that many of the genomes have are a set of bits for each
/// genome. For the others, of which there can be far more, it touches less to go through the
/// genomes that have each of a genome's hashes, as skani does.
struct Shared {
    /// Hashes of each genome.
    sizes: Vec<usize>,
    words: usize,
    /// `words` for each genome: which of the common hashes it has.
    bits: Vec<u64>,
    /// The genomes that have each of the other hashes: where they are in `having`, ascending.
    lists: Vec<(usize, usize)>,
    having: Vec<u32>,
    /// The lists that each genome is in.
    lists_of: Vec<Vec<u32>>,
}

impl Shared {
    fn new(ids: &[usize], sk: &[Sketch]) -> Self {
        let n = ids.len();
        let scaled = coarsest(ids, sk);
        let of: Vec<&[u64]> = ids.iter().map(|&i| sk[i].at(scaled)).collect();
        let mut all: Vec<(u64, u32)> = of.iter().enumerate().flat_map(|(i, s)| s.iter().map(move |&h| (h, i as u32))).collect();
        all.par_sort_unstable();
        const FEW: usize = 16;
        let (mut lists, mut common) = (Vec::new(), Vec::new());
        let mut from = 0;
        for x in all.chunk_by(|x, y| x.0 == y.0) {
            // a hash of one genome alone is shared by no pair
            if x.len() > 1 {
                if x.len() * FEW > n { &mut common } else { &mut lists }.push((from, from + x.len()));
            }
            from += x.len();
        }
        // the hashes themselves, twice as large, are not needed any more
        let having: Vec<u32> = all.par_iter().map(|x| x.1).collect();
        drop(all);
        let words = common.len().div_ceil(64);
        let mut bits = vec![0u64; words * n];
        for (h, l) in common.into_iter().enumerate() {
            for &g in &having[l.0..l.1] {
                bits[g as usize * words + h / 64] |= 1 << (h % 64);
            }
        }
        let mut lists_of: Vec<Vec<u32>> = vec![Vec::new(); n];
        for (h, l) in lists.iter().enumerate() {
            for &g in &having[l.0..l.1] {
                lists_of[g as usize].push(h as u32);
            }
        }
        Shared { sizes: of.iter().map(|s| s.len()).collect(), words, bits, lists, having, lists_of }
    }

    /// Set `counts` to how many of the hashes that are not common genome `i` shares with each
    /// genome from `first` on.
    fn count(&self, i: usize, first: usize, counts: &mut [u32]) {
        counts.fill(0);
        for &h in &self.lists_of[i] {
            let l = self.lists[h as usize];
            let l = &self.having[l.0..l.1];
            for &g in &l[l.partition_point(|&g| (g as usize) < first)..] {
                match counts.get_mut(g as usize - first) {
                    Some(c) => *c += 1,
                    None => break,
                }
            }
        }
    }

    /// The distance of two genomes, which share `count` hashes that are not common.
    #[inline(always)]
    fn distance(&self, i: usize, j: usize, count: u32) -> f32 {
        let of = |i: usize| &self.bits[i * self.words..(i + 1) * self.words];
        jaccard(count as usize + common_ones(of(i), of(j)), self.sizes[i], self.sizes[j])
    }
}

/// All distances between the genomes `ids`, as a square matrix. The result is that of
/// [`distance`] for each pair, but for the cutoff, which is the lowest of the whole group.
fn distances(ids: &[usize], sk: &[Sketch]) -> Vec<f32> {
    let n = ids.len();
    let shared = Shared::new(ids, sk);
    let mut d = vec![0f32; n * n];
    // the upper half, in tiles whose bits stay in a core's cache
    const TILE: (usize, usize) = (16, 64);
    d.par_chunks_mut(n * TILE.0).enumerate().for_each_init(
        || vec![0u32; n * TILE.0],
        |counts, (t, rows)| {
            let top = t * TILE.0;
            for (i, c) in counts.chunks_mut(n).enumerate().take(rows.len() / n) {
                shared.count(top + i, top, &mut c[top..]);
            }
            for left in (top..n).step_by(TILE.1) {
                for (i, (row, c)) in rows.chunks_mut(n).zip(counts.chunks(n)).enumerate().map(|(i, x)| (top + i, x)) {
                    for j in left.max(i + 1)..(left + TILE.1).min(n) {
                        row[j] = shared.distance(i, j, c[j]);
                    }
                }
            }
        },
    );
    // the lower half
    const SIDE: usize = 64;
    for top in (0..n).step_by(SIDE) {
        for left in (top..n).step_by(SIDE) {
            for i in top..(top + SIDE).min(n) {
                for j in left.max(i + 1)..(left + SIDE).min(n) {
                    d[j * n + i] = d[i * n + j];
                }
            }
        }
    }
    d
}

/// Leaf order of an average-linkage tree over `n` leaves whose distances are the square matrix `d`,
/// via the nearest-neighbour-chain algorithm. At each merge the two subtrees are turned so that
/// their closest ends meet, by `between`: the distance of two leaves (`d` is overwritten).
fn leaf_order(mut d: Vec<f32>, n: usize, between: impl Fn(usize, usize) -> f32) -> Vec<usize> {
    if n <= 2 {
        return (0..n).collect();
    }
    // tree nodes: 0..n leaves, n.. internal: (left, right, flip left, flip right)
    let mut children: Vec<(usize, usize, bool, bool)> = Vec::with_capacity(n - 1);
    // first and last leaf of each node's (oriented) leaf sequence
    let mut ends: Vec<(usize, usize)> = (0..n).map(|i| (i, i)).collect();
    // the matrix has a row for each of `m` clusters, some of which were merged into others
    let mut m = n;
    let mut node_of: Vec<usize> = (0..n).collect();
    let mut size = vec![1f32; n];
    let mut active = vec![true; n];
    let mut n_active = n;
    let mut chain: Vec<usize> = Vec::new();
    while n_active > 1 {
        if n_active <= m / 2 && m > 64 {
            // Close the gaps in the matrix: what is left to read of it is smaller and closer
            // together. Nothing moves to a place that is yet to be read.
            let live: Vec<usize> = (0..m).filter(|&i| active[i]).collect();
            for (r, &i) in live.iter().enumerate() {
                for (c, &j) in live.iter().enumerate() {
                    d[r * live.len() + c] = d[i * m + j];
                }
            }
            m = live.len();
            d.truncate(m * m);
            chain.iter_mut().for_each(|x| *x = live.binary_search(x).unwrap());
            node_of = live.iter().map(|&i| node_of[i]).collect();
            size = live.iter().map(|&i| size[i]).collect();
            active = vec![true; m];
        }
        if chain.is_empty() {
            chain.push(active.iter().position(|&x| x).unwrap());
        }
        let a = *chain.last().unwrap();
        let prev = if chain.len() >= 2 { Some(chain[chain.len() - 2]) } else { None };
        let mut best = usize::MAX;
        let mut bd = f32::INFINITY;
        for (j, &x) in d[a * m..(a + 1) * m].iter().enumerate() {
            if x <= bd && j != a && active[j] && (x < bd || Some(j) == prev) {
                bd = x;
                best = j;
            }
        }
        if Some(best) == prev {
            chain.pop();
            chain.pop();
            let b = best;
            let (sa, sb) = (size[a], size[b]);
            let row: Vec<f32> = (0..m).map(|j| (sa * d[a * m + j] + sb * d[b * m + j]) / (sa + sb)).collect();
            d[a * m..(a + 1) * m].copy_from_slice(&row);
            // one place in each row, all far apart in memory
            d.par_chunks_mut(m).zip(&row).with_min_len(2048).for_each(|(r, &x)| r[a] = x);
            active[b] = false;
            n_active -= 1;
            size[a] = sa + sb;
            // orient the two subtrees so that the leaves meeting at the junction are closest
            let (na, nb) = (node_of[a], node_of[b]);
            let ((fa, la), (fb, lb)) = (ends[na], ends[nb]);
            let opts = [(false, false, la, fb), (true, false, fa, fb), (false, true, la, lb), (true, true, fa, lb)].map(|(ra, rb, x, y)| (ra, rb, between(x, y)));
            let &(ra, rb, _) = opts.iter().min_by(|x, y| x.2.total_cmp(&y.2)).unwrap();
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
            out.push(x);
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

/// `ids` (indices into `sk`) in the leaf order of one tree of them all.
fn one_tree(ids: &[usize], sk: &[Sketch]) -> Vec<usize> {
    if ids.len() <= 2 {
        return ids.to_vec();
    }
    let scaled = coarsest(ids, sk);
    let order = leaf_order(distances(ids, sk), ids.len(), |x, y| distance_at(&sk[ids[x]], &sk[ids[y]], scaled));
    order.into_iter().map(|x| ids[x]).collect()
}

/// Order `ids` (indices into `sk`) so that close relatives are adjacent. Fails if an id is not
/// one of `sk`, or the parameters do not pass [`OrderParams::check`].
pub fn order_cluster(ids: &[usize], sk: &[Sketch], p: &OrderParams) -> Result<Vec<usize>> {
    p.check()?;
    if let Some(&i) = ids.iter().find(|&&i| i >= sk.len()) {
        bail!("genome {i} has no sketch ({} sketches)", sk.len());
    }
    Ok(cluster(ids, sk, p.leaf_max, 0))
}

/// How often a group that stays too large for one tree is divided around another backbone.
const MAX_DEPTH: usize = 8;

/// One tree of at most `leaf_max` genomes. Of more genomes, a tree of a backbone: those most
/// different from each other. Every other genome goes to the nearest of the backbone, and the
/// genomes around each are ordered in the same way.
fn cluster(ids: &[usize], sk: &[Sketch], leaf_max: usize, depth: usize) -> Vec<usize> {
    if ids.len() <= leaf_max {
        return one_tree(ids, sk);
    }
    let mut around = backbone(ids, sk, leaf_max.max(2));
    if around.len() == 1 {
        return ids.to_vec(); // no differences between any
    }
    let middle: Vec<usize> = around.iter().map(|g| g[0].0).collect();
    let place: std::collections::HashMap<usize, usize> = middle.iter().enumerate().map(|(k, &i)| (i, k)).collect();
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for i in one_tree(&middle, sk) {
        let mut g = std::mem::take(&mut around[place[&i]]);
        if g.len() > leaf_max && depth == MAX_DEPTH {
            // genomes far from each other and all others, which split off a few at a time
            g.sort_by(|x, y| x.1.total_cmp(&y.1));
            groups.extend(g.chunks(leaf_max).map(|c| c.iter().map(|x| x.0).collect()));
        } else {
            groups.push(g.into_iter().map(|x| x.0).collect());
        }
    }
    join(in_rounds(&groups, leaf_max, |g| cluster(g, sk, leaf_max, depth + 1)), sk)
}

/// Up to `n` of the genomes `ids`, each the one farthest from all taken before it, and with each
/// the genomes it is the nearest to, with their distances; it is the first of them itself. Ends
/// early when no genome differs from the nearest taken.
fn backbone(ids: &[usize], sk: &[Sketch], n: usize) -> Vec<Vec<(usize, f32)>> {
    let shared = Shared::new(ids, sk);
    // for each genome, the distance to the nearest taken, and which of the taken that is
    let mut near: Vec<(f32, u32)> = vec![(f32::INFINITY, 0); ids.len()];
    let mut taken = vec![0];
    let piece = ids.len().div_ceil(4 * rayon::current_num_threads()).max(1000);
    loop {
        let (new, k) = (taken[taken.len() - 1], taken.len() as u32 - 1);
        let compare = |counts: &mut Vec<u32>, (p, near): (usize, &mut [(f32, u32)])| {
            let first = p * piece;
            counts.resize(near.len(), 0);
            shared.count(new, first, counts);
            let mut farthest = (0f32, 0);
            for (i, (x, &c)) in near.iter_mut().zip(counts.iter()).enumerate() {
                let d = if first + i == new { 0.0 } else { shared.distance(new, first + i, c) };
                if d < x.0 {
                    *x = (d, k);
                }
                if x.0 > farthest.0 {
                    farthest = (x.0, first + i);
                }
            }
            farthest
        };
        // the first in the list among equals, whatever the number of threads
        let farther = |x: (f32, usize), y: (f32, usize)| if y.0 > x.0 || (y.0 == x.0 && y.1 < x.1) { y } else { x };
        let next = near.par_chunks_mut(piece).enumerate().map_init(Vec::new, compare).reduce(|| (0.0, 0), farther);
        if next.0 <= 0.0 || taken.len() >= n {
            break;
        }
        taken.push(next.1);
    }
    let mut around: Vec<Vec<(usize, f32)>> = taken.iter().map(|&i| vec![(ids[i], 0.0)]).collect();
    for (i, &(d, k)) in near.iter().enumerate() {
        if i != taken[k as usize] {
            around[k as usize].push((ids[i], d));
        }
    }
    around
}

/// Sequences one after the other, each turned so that its nearer end follows the one before.
fn join(groups: Vec<Vec<usize>>, sk: &[Sketch]) -> Vec<usize> {
    let mut groups: Vec<Vec<usize>> = groups.into_iter().filter(|g| !g.is_empty()).collect();
    if let [a, b, ..] = &mut groups[..] {
        let to_b = |x: usize| [b[0], b[b.len() - 1]].map(|y| distance(&sk[x], &sk[y])).into_iter().fold(f32::INFINITY, f32::min);
        if to_b(a[0]) < to_b(a[a.len() - 1]) {
            a.reverse();
        }
    }
    let mut out: Vec<usize> = Vec::with_capacity(groups.iter().map(Vec::len).sum());
    for mut g in groups {
        if let Some(&last) = out.last() {
            if g.len() > 1 && distance(&sk[last], &sk[g[g.len() - 1]]) < distance(&sk[last], &sk[g[0]]) {
                g.reverse();
            }
        }
        out.append(&mut g);
    }
    out
}

/// `f` of every group, in parallel, but only as many at once as have distance matrices of about
/// 4 GB together, or one group with a larger one.
fn in_rounds(groups: &[Vec<usize>], leaf_max: usize, f: impl Fn(&[usize]) -> Vec<usize> + Sync) -> Vec<Vec<usize>> {
    const ROOM: u64 = 4_000_000_000;
    let mut out = Vec::with_capacity(groups.len());
    while out.len() < groups.len() {
        let rest = &groups[out.len()..];
        let mut room = ROOM;
        let fits = rest.iter().take_while(|g| {
            let need = if g.len() > leaf_max { ROOM } else { 4 * (g.len() as u64).pow(2) };
            let ok = need <= room;
            room = room.saturating_sub(need);
            ok
        });
        let n = fits.count().max(1);
        out.par_extend(rest[..n].par_iter().map(|g| f(g)));
    }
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
    p.check()?;
    if let Some(&i) = groups.iter().flatten().find(|&&i| i >= sk.len()) {
        bail!("genome {i} has no sketch ({} sketches)", sk.len());
    }
    Ok(in_rounds(groups, p.leaf_max, |g| cluster(g, sk, p.leaf_max, 0)))
}

/// Up to this many species stand for a genus (or any lineage for the one above it).
const STAND_INS: usize = 8;

/// Order lineages (names separated by `;`, the highest first) so that relatives are adjacent,
/// given the sketch of a genome of each: indices into `lineages`.
///
/// What a lineage holds stays together at every level. The lineages directly below another
/// (species of a genus, genera of a family, whatever the levels are) are ordered by a tree of
/// their own, from the mean distances between genomes of theirs.
pub fn order_lineages(lineages: &[&str], sk: &[Sketch], p: &OrderParams) -> Result<Vec<usize>> {
    p.check()?;
    if lineages.len() != sk.len() {
        bail!("{} lineages, but {} sketches", lineages.len(), sk.len());
    }
    let names: Vec<Vec<&str>> = lineages.iter().map(|l| l.split(';').map(str::trim).collect()).collect();
    let mut all: Vec<usize> = (0..lineages.len()).collect();
    all.sort_by(|&x, &y| names[x].cmp(&names[y]).then(x.cmp(&y)));
    Ok(below(&all, 0, &names, sk, p.leaf_max))
}

/// Order lineages that have their first `level` names in common. `members` is sorted by name.
fn below(members: &[usize], mut level: usize, names: &[Vec<&str>], sk: &[Sketch], leaf_max: usize) -> Vec<usize> {
    let (Some(&first), Some(&last)) = (members.first(), members.last()) else { return Vec::new() };
    if members.len() == 1 {
        return members.to_vec();
    }
    // the first level at which they differ: sorted, so all do what the first and last do
    while names[first].get(level).is_some() && names[first].get(level) == names[last].get(level) {
        level += 1;
    }
    // a lineage that ends here is one of its own
    let parts: Vec<&[usize]> = members.chunk_by(|&x, &y| names[x].get(level).is_some() && names[x].get(level) == names[y].get(level)).collect();
    // small ones side by side, large ones, with large matrices, one after the other
    let order = |m: &&[usize]| below(m, level + 1, names, sk, leaf_max);
    const LARGE: usize = 4000;
    let mut inside: Vec<Vec<usize>> = parts.par_iter().map(|m| if m.len() < LARGE { order(m) } else { Vec::new() }).collect();
    for (m, o) in parts.iter().zip(&mut inside).filter(|x| x.0.len() >= LARGE) {
        *o = order(m);
    }
    let n = inside.len();
    let order = if n > leaf_max {
        let one: Vec<usize> = inside.iter().map(|m| m[m.len() / 2]).collect();
        let place: std::collections::HashMap<usize, usize> = one.iter().enumerate().map(|(k, &i)| (i, k)).collect();
        cluster(&one, sk, leaf_max, 0).into_iter().map(|i| place[&i]).collect()
    } else if n > 2 {
        // evenly spaced ones of each stand for it
        let each = (leaf_max / n).clamp(1, STAND_INS);
        let mut ids = Vec::new();
        let ranges: Vec<std::ops::Range<usize>> = inside
            .iter()
            .map(|m| {
                let (from, k) = (ids.len(), m.len().min(each));
                ids.extend((0..k).map(|i| m[(2 * i + 1) * m.len() / (2 * k)]));
                from..ids.len()
            })
            .collect();
        let of_ids = distances(&ids, sk);
        let mean = |x: &std::ops::Range<usize>, y: &std::ops::Range<usize>| {
            x.clone().flat_map(|i| &of_ids[i * ids.len()..][y.clone()]).sum::<f32>() / (x.len() * y.len()) as f32
        };
        let d: Vec<f32> = ranges.iter().flat_map(|x| ranges.iter().map(move |y| (x, y))).map(|(x, y)| if x == y { 0.0 } else { mean(x, y) }).collect();
        let d0 = d.clone();
        leaf_order(d, n, |x, y| d0[x * n + y])
    } else {
        (0..n).collect()
    };
    join(order.into_iter().map(|k| std::mem::take(&mut inside[k])).collect(), sk)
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

    /// Third review, B64: genomes with nothing in common stay together around one of the backbone,
    /// which must neither recurse as deep as there are genomes nor take quadratic time.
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

    /// Sketches of `n` genomes: families of relatives, some of them the same.
    fn families(n: usize, seed: &mut u64) -> Vec<Sketch> {
        let roots: Vec<Vec<u64>> = (0..n.div_ceil(40)).map(|_| (0..60).map(|_| rng(seed) % 5000).collect()).collect();
        (0..n)
            .map(|_| {
                let root = &roots[(rng(seed) % roots.len() as u64) as usize];
                let own = rng(seed) % 12;
                let h: std::collections::BTreeSet<u64> = root[own as usize..].iter().copied().chain((0..own / 2).map(|_| rng(seed) % 5000)).collect();
                Sketch { hashes: h.into_iter().collect(), scaled: 1 }
            })
            .collect()
    }

    /// The backbone by its definition, whatever the number of threads.
    #[test]
    fn backbone_is_the_farthest_genomes() {
        let mut seed = 31u64;
        let sk = families(2500, &mut seed);
        let ids: Vec<usize> = (0..sk.len()).rev().collect();
        let n = 60;
        let d = |x: usize, y: usize| if x == y { 0.0 } else { distance(&sk[x], &sk[y]) };
        let mut want: Vec<Vec<(usize, f32)>> = vec![vec![(ids[0], 0.0)]];
        let mut near: Vec<(f32, usize)> = ids.iter().map(|&i| (d(ids[0], i), 0)).collect();
        while want.len() < n {
            let far = (0..ids.len()).fold(0, |a, i| if near[i].0 > near[a].0 { i } else { a });
            for (x, &i) in near.iter_mut().zip(&ids) {
                if d(ids[far], i) < x.0 {
                    *x = (d(ids[far], i), want.len());
                }
            }
            want.push(vec![(ids[far], 0.0)]);
        }
        for (&(x, k), &i) in near.iter().zip(&ids) {
            if want[k][0].0 != i {
                want[k].push((i, x));
            }
        }
        for threads in [1, 7] {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            let got = pool.install(|| backbone(&ids, &sk, n));
            assert!(got == want, "{threads} threads");
        }
        // it ends when all others are like one of those taken
        let same = vec![sk[0].clone(), sk[1].clone(), sk[0].clone(), sk[1].clone()];
        assert_eq!(backbone(&[0, 1, 2, 3], &same, 4), [[(0, 0.0), (2, 0.0)], [(1, 0.0), (3, 0.0)]]);
        assert_eq!(cluster(&[2, 0], &same, 1, 0), [2, 0]);
    }

    /// Every cluster that average linkage by its definition makes is in one piece in the order,
    /// also after the matrix was made smaller on the way.
    #[test]
    fn leaves_of_average_linkage() {
        let mut seed = 7u64;
        for n in [3usize, 65, 200] {
            let points: Vec<(f32, f32)> = (0..n).map(|_| ((rng(&mut seed) % 100_000) as f32, (rng(&mut seed) % 100_000) as f32)).collect();
            let between = |i: usize, j: usize| ((points[i].0 - points[j].0).powi(2) + (points[i].1 - points[j].1).powi(2)).sqrt();
            let d: Vec<f32> = (0..n * n).map(|x| between(x / n, x % n)).collect();
            let order = leaf_order(d, n, between);
            let mut at = vec![usize::MAX; n];
            order.iter().enumerate().for_each(|(k, &i)| at[i] = k);
            assert!(order.len() == n && !at.contains(&usize::MAX));
            let mut clusters: Vec<Vec<usize>> = (0..n).map(|i| vec![i]).collect();
            while clusters.len() > 1 {
                let mean = |x: &[usize], y: &[usize]| x.iter().flat_map(|&i| y.iter().map(move |&j| between(i, j) as f64)).sum::<f64>() / (x.len() * y.len()) as f64;
                let pairs = (0..clusters.len()).flat_map(|x| (0..x).map(move |y| (y, x)));
                let (x, y) = pairs.min_by(|a, b| mean(&clusters[a.0], &clusters[a.1]).total_cmp(&mean(&clusters[b.0], &clusters[b.1]))).unwrap();
                let merged = clusters.remove(y);
                clusters[x].extend(merged);
                let places = clusters[x].iter().map(|&i| at[i]);
                assert_eq!(places.clone().max().unwrap() - places.min().unwrap() + 1, clusters[x].len(), "of {n}");
            }
        }
    }

    /// A group with more genomes than fit one tree keeps families together, over several levels.
    #[test]
    fn large_groups_keep_relatives_together() {
        let mut seed = 43u64;
        // twelve strangers, and 100 relatives of each, a third of them like another
        let roots: Vec<Vec<u64>> = (0..12).map(|_| (0..200).map(|_| rng(&mut seed)).collect()).collect();
        let sk: Vec<Sketch> = (0..1200usize)
            .map(|i| {
                let h: std::collections::BTreeSet<u64> = roots[i % 12][(i / 12) % 67..].iter().copied().collect();
                Sketch { hashes: h.into_iter().collect(), scaled: 1 }
            })
            .collect();
        let ids: Vec<usize> = (0..sk.len()).collect();
        for leaf_max in [13, 50, 5000] {
            let o = order_cluster(&ids, &sk, &OrderParams { leaf_max, ..Default::default() }).unwrap();
            assert_eq!(o.iter().copied().collect::<std::collections::BTreeSet<_>>().len(), ids.len());
            assert_eq!(o.windows(2).filter(|w| w[0] % 12 != w[1] % 12).count(), 11, "at most {leaf_max} in a tree");
        }
    }

    #[test]
    fn lineages_level_by_level() {
        let mut seed = 59u64;
        let pool: Vec<u64> = (0..4000).map(|_| rng(&mut seed)).collect();
        // a genome as a window of the pool: the nearer two windows, the more they share
        let at = |x: usize| {
            let mut h = pool[x..x + 300].to_vec();
            h.sort_unstable();
            Sketch { hashes: h, scaled: 1 }
        };
        let order = |l: &[(&str, usize)], leaf_max: usize| -> Vec<usize> {
            let (names, sk): (Vec<&str>, Vec<Sketch>) = l.iter().map(|x| (x.0, at(x.1))).unzip();
            order_lineages(&names, &sk, &OrderParams { leaf_max, ..Default::default() }).unwrap()
        };
        let either = |o: Vec<usize>, want: &[usize]| {
            let back: Vec<usize> = want.iter().rev().copied().collect();
            assert!(o == want || o == back, "{o:?}, not {want:?}");
        };
        // by similarity, not by name
        either(order(&[("G;a", 0), ("G;b", 200), ("G;c", 100), ("G;d", 300)], 100), &[0, 2, 1, 3]);
        // genera stay whole, though F;c lies between the species of B, and turn towards each other
        either(order(&[("B;a", 300), ("B;b", 700), ("F;c", 500), ("F;d", 800), ("A;e", 0), ("A;f", 100)], 100), &[4, 5, 0, 1, 3, 2]);
        // lineages that end early, the same one twice, and none at all
        let mixed = [("", 0), ("G", 300), ("G;s", 350), ("G;t;u", 1000), ("G;s", 360), ("", 10), ("G;t;v", 1100)];
        for leaf_max in [2, 100] {
            let mut o = order(&mixed, leaf_max);
            let place = |i: usize| o.iter().position(|&x| x == i).unwrap();
            assert_eq!(place(2).abs_diff(place(4)), 1);
            assert_eq!(place(3).abs_diff(place(6)), 1);
            o.sort_unstable();
            assert_eq!(o, [0, 1, 2, 3, 4, 5, 6]);
        }
        // more species in a genus than a tree may have
        let many: Vec<(String, usize)> = (0..60).map(|i| (format!("G;{}", (i * 37) % 60), i * 60)).collect();
        let many: Vec<(&str, usize)> = many.iter().map(|x| (x.0.as_str(), x.1)).collect();
        either(order(&many, 100), &(0..60).collect::<Vec<_>>());
        let mut o = order(&many, 20);
        assert!(o.windows(2).filter(|w| w[0].abs_diff(w[1]) < 5).count() >= 50, "{o:?}");
        o.sort_unstable();
        assert_eq!(o, (0..60).collect::<Vec<_>>());
        assert_eq!(order(&[], 100), [0usize; 0]);
        assert!(order_lineages(&["a"], &[], &OrderParams::default()).is_err());
    }

    /// Groups come back in their order, however few fit in memory together.
    #[test]
    fn groups_in_rounds() {
        let groups: Vec<Vec<usize>> = (0..50).map(|i| vec![i; 1 + i % 7]).collect();
        for leaf_max in [3, 100] {
            assert_eq!(in_rounds(&groups, leaf_max, |g| g.to_vec()), groups);
        }
        assert_eq!(in_rounds(&[], 3, |g| g.to_vec()), [[0usize; 0]; 0]);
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
