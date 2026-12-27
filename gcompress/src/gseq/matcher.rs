//! Encoder-side match finder over a 2-bit symbol sequence.
//!
//! Every `step`-th position of the already-parsed prefix is indexed by the hash of its k-mer
//! (bucketed, most recent first). At each literal position the finder considers
//! 1. *rep* matches: continuing one of the most recently used alignment diagonals
//!    (cheap: SNPs, alternating references);
//! 2. forward and reverse-complement k-mer hits, extended forward and backwards into the
//!    pending literal run; each is classified as rep, *near* (small shift of the last
//!    diagonal, e.g. an indel) or *far*, and scored by bases covered minus estimated cost.
//!
//! The decoder needs none of this: it only copies.

#[derive(Clone, Debug)]
pub struct MatchParams {
    /// Seed span for the index (<= 32).
    pub k: u32,
    /// Spaced seed: ignore every third position of the span (codon wobble). Requires
    /// k % 3 == 2 so that the pattern is palindromic and serves reverse-complement lookups.
    pub spaced: bool,
    /// Index every `step`-th reference position.
    pub step: u32,
    /// Slots per hash bucket.
    pub slots: usize,
    /// Minimum length of a far match.
    pub min_match: u32,
    /// Minimum length of a rep match.
    pub min_rep: u32,
    /// Minimum length of a near match.
    pub min_near: u32,
    /// A rep match at least this long is taken without searching the index.
    pub rep_good: u32,
    /// Unused (kept for CLI compatibility).
    pub rep_bonus: u32,
    /// Diagonal jumps (length-0 matches that only set the predictor's diagonal): minimum
    /// identity over a 64-base window, in bases (0 disables jumps).
    pub jump_min: u32,
    /// A jump must beat the current diagonal's identity by this many bases.
    pub jump_margin: u32,
    /// Only look for jumps when the current diagonal predicted fewer than this many of the
    /// last 16 literals.
    pub jump_poor: u32,
    /// Development: account coded bits per category (slower; not part of the format).
    pub track_cost: bool,
}

impl Default for MatchParams {
    fn default() -> Self {
        MatchParams { k: 20, spaced: true, step: 8, slots: 8, min_match: 24, min_rep: 12, min_near: 12, rep_good: 64, rep_bonus: 0, jump_min: 44, jump_margin: 8, jump_poor: 12, track_cost: false }
    }
}

/// Number of recent diagonals kept for rep matches.
pub const N_REP: usize = 4;
/// Largest |shift| coded as a near match.
pub const NEAR_MAX: i64 = 1 << 16;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Match {
    pub rc: bool,
    /// Forward: first reference position copied. RC: reference position aligned with the
    /// first copied base (reference is read downwards, complemented).
    pub ref_start: u64,
    pub len: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Rep(u8),
    Near(i64),
    Far,
}

/// Literals, then a match or the end of a block: 20 bytes, where `(u64, Option<(Match, Kind)>)`
/// takes 48. Every token of a pack is held until the pack is parsed, and they were a third of
/// the peak memory of encoding a species pack (review E11). Positions and lengths fit 32 bits
/// (a stream holds fewer than 2^32 symbols) and a near shift fits 17.
#[derive(Clone, Copy, Debug)]
pub struct Token {
    lits: u32,
    ref_start: u32,
    len: u32,
    near: i32,
    /// bit 0: a match; bit 1: reverse complement; bits 2-3: 0 rep, 1 near, 2 far; bits 4-7:
    /// the rep slot
    tag: u8,
}

impl Token {
    /// `lits` literals, then the match `m`, or the end of the block.
    pub fn new(lits: u64, m: Option<(Match, Kind)>) -> Token {
        let small = |v: u64| u32::try_from(v).expect("a gseq stream holds fewer than 2^32 symbols");
        let lits = small(lits);
        match m {
            None => Token { lits, ref_start: 0, len: 0, near: 0, tag: 0 },
            Some((m, kind)) => {
                let (k, slot, near) = match kind {
                    Kind::Rep(i) => {
                        debug_assert!((i as usize) < 16);
                        (0u8, i, 0)
                    }
                    Kind::Near(d) => (1, 0, i32::try_from(d).expect("a near shift fits 32 bits")),
                    Kind::Far => (2, 0, 0),
                };
                Token { lits, ref_start: small(m.ref_start), len: small(m.len), near, tag: 1 | (m.rc as u8) << 1 | k << 2 | slot << 4 }
            }
        }
    }

    /// Literals before the match (or the end of the block).
    #[inline]
    pub fn lits(&self) -> u64 {
        self.lits as u64
    }

    /// The match, if the token has one.
    #[inline]
    pub fn m(&self) -> Option<(Match, Kind)> {
        if self.tag & 1 == 0 {
            return None;
        }
        let kind = match (self.tag >> 2) & 3 {
            0 => Kind::Rep(self.tag >> 4),
            1 => Kind::Near(self.near as i64),
            _ => Kind::Far,
        };
        Some((Match { rc: self.tag & 2 != 0, ref_start: self.ref_start as u64, len: self.len as u64 }, kind))
    }
}

/// An alignment diagonal: forward d = cur - ref; reverse complement d = cur + ref.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct Diag {
    pub rc: bool,
    pub d: i64,
}

impl Diag {
    pub fn of(m: &Match, cur: u64) -> Diag {
        if m.rc {
            Diag { rc: true, d: cur as i64 + m.ref_start as i64 }
        } else {
            Diag { rc: false, d: cur as i64 - m.ref_start as i64 }
        }
    }
    /// Reference position aligned with `pos`, if it is a valid source (0 <= ref < pos).
    #[inline]
    pub fn ref_at(&self, pos: u64) -> Option<u64> {
        let r = if self.rc { self.d - pos as i64 } else { pos as i64 - self.d };
        if r < 0 || r as u64 >= pos {
            None
        } else {
            Some(r as u64)
        }
    }
    /// As [`Diag::ref_at`], also requiring the reference to lie in the decodable scope.
    #[inline]
    pub fn ref_in(&self, pos: u64, sc: &Scope) -> Option<u64> {
        self.ref_at(pos).filter(|&r| sc.ok(r))
    }
}

/// Which earlier symbols a block may reference: `[0, anchor_end)` and `[block_start, pos)`.
/// The default (both 0) allows everything before `pos`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Scope {
    pub anchor_end: u64,
    pub block_start: u64,
}

impl Scope {
    #[inline(always)]
    pub fn ok(&self, r: u64) -> bool {
        r < self.anchor_end || r >= self.block_start
    }
    /// Longest forward copy allowed from reference `r`.
    #[inline(always)]
    pub fn fwd_cap(&self, r: u64) -> usize {
        if r < self.anchor_end && self.block_start > self.anchor_end {
            (self.anchor_end - r) as usize
        } else {
            usize::MAX
        }
    }
    /// Longest reverse-complement copy allowed from reference `q` (read downwards). The first
    /// block after the anchors follows them directly, and a copy may run from one into the other.
    #[inline(always)]
    pub fn rc_cap(&self, q: u64) -> usize {
        if q < self.anchor_end || self.block_start <= self.anchor_end {
            (q + 1) as usize
        } else {
            (q + 1 - self.block_start.min(q + 1)) as usize
        }
    }
}

/// Most-recently-used alignment diagonals; shared by encoder and decoder.
#[derive(Clone, Copy, Debug, Default)]
pub struct RepCache {
    pub diag: [Diag; N_REP],
    pub n: usize,
    pub scope: Scope,
}

impl RepCache {
    /// Start a new block: forget all diagonals and set the reference scope.
    pub fn reset(&mut self, scope: Scope) {
        *self = RepCache { scope, ..Default::default() };
    }
    /// Reference aligned with `pos` on diagonal `j`, within scope.
    #[inline]
    pub fn ref_at(&self, j: usize, pos: u64) -> Option<u64> {
        self.diag[j].ref_in(pos, &self.scope)
    }
    pub fn push(&mut self, d: Diag) {
        let j = self.diag[..self.n].iter().position(|&x| x == d).unwrap_or_else(|| {
            if self.n < N_REP {
                self.n += 1;
            }
            self.n - 1
        });
        self.diag.copy_within(0..j, 1);
        self.diag[0] = d;
    }
    /// Classify a match starting at `pos`.
    pub fn classify(&self, m: &Match, pos: u64) -> Kind {
        let d = Diag::of(m, pos);
        if let Some(j) = self.diag[..self.n].iter().position(|&x| x == d) {
            return Kind::Rep(j as u8);
        }
        if self.n > 0 && self.diag[0].rc == d.rc {
            let delta = d.d - self.diag[0].d;
            if delta != 0 && delta.abs() <= NEAR_MAX {
                return Kind::Near(delta);
            }
        }
        Kind::Far
    }
}

#[inline]
fn log2f(x: u64) -> i64 {
    64 - x.max(1).leading_zeros() as i64
}

/// Rough coding cost in bits of a match of a given kind (for parse decisions only).
#[inline]
fn kind_cost(k: Kind, pos: u64, m: &Match) -> i64 {
    match k {
        Kind::Rep(j) => 3 + j as i64,
        Kind::Near(d) => 8 + 2 * log2f(d.unsigned_abs()),
        Kind::Far => 6 + log2f(pos - m.ref_start),
    }
}

#[inline]
fn kmer_at(s: &[u8], p: usize, k: usize) -> u64 {
    let mut v = 0u64;
    for &b in &s[p..p + k] {
        v = (v << 2) | b as u64;
    }
    v
}

/// Bit mask selecting the seed's informative positions (2 bits per base, first base highest).
pub fn seed_mask(span: u32, spaced: bool) -> u64 {
    let mut m = 0u64;
    for j in 0..span {
        if !spaced || j % 3 != 2 {
            m |= 3u64 << (2 * (span - 1 - j));
        }
    }
    m
}

#[inline]
fn rc_kmer(v: u64, k: u32) -> u64 {
    // complement (3 - x) of every 2-bit symbol, then reverse symbol order
    let mut x = !v;
    x = ((x >> 2) & 0x3333_3333_3333_3333) | ((x & 0x3333_3333_3333_3333) << 2);
    x = ((x >> 4) & 0x0F0F_0F0F_0F0F_0F0F) | ((x & 0x0F0F_0F0F_0F0F_0F0F) << 4);
    x = x.swap_bytes();
    x >> (64 - 2 * k)
}

/// Length of the forward match S[p..] vs S[i..] (p < i), up to `n`.
#[inline]
fn extend_fwd(s: &[u8], p: usize, i: usize, cap: usize) -> usize {
    let n = s.len().min(i.saturating_add(cap));
    let mut l = 0;
    while i + l + 8 <= n {
        let a = u64::from_le_bytes(s[p + l..p + l + 8].try_into().unwrap());
        let b = u64::from_le_bytes(s[i + l..i + l + 8].try_into().unwrap());
        let x = a ^ b;
        if x != 0 {
            return l + (x.trailing_zeros() / 8) as usize;
        }
        l += 8;
    }
    while i + l < n && s[p + l] == s[i + l] {
        l += 1;
    }
    l
}

/// Length of the reverse-complement match: S[i+j] == 3 - S[q-j].
#[inline]
fn extend_rc(s: &[u8], q: usize, i: usize, cap: usize) -> usize {
    let n = s.len().min(i.saturating_add(cap)).min(i.saturating_add(q + 1));
    let mut l = 0;
    // eight at a time: the reference is read downwards and complemented (3 - x == x ^ 3)
    while i + l + 8 <= n {
        let a = u64::from_le_bytes(s[q - l - 7..q - l + 1].try_into().unwrap()).swap_bytes() ^ 0x0303_0303_0303_0303;
        let b = u64::from_le_bytes(s[i + l..i + l + 8].try_into().unwrap());
        let x = a ^ b;
        if x != 0 {
            return l + (x.trailing_zeros() / 8) as usize;
        }
        l += 8;
    }
    while i + l < n && s[i + l] == 3 - s[q - l] {
        l += 1;
    }
    l
}

/// Bucketed hash table of sampled k-mer positions. Each entry holds a 32-bit fingerprint of
/// the k-mer next to its position, so most false candidates are rejected without touching the
/// sequence (a random memory access).
pub(super) struct Index {
    table: Vec<u64>,
    /// first entry of bucket 0: chosen so that an eight-slot bucket is one cache line
    base: usize,
    buckets: u64,
    slots: usize,
}

const EMPTY: u64 = u64::MAX;

impl Index {
    pub fn new(n: usize, step: usize, slots: usize) -> Index {
        let entries = (n / step.max(1)).max(1);
        // as many buckets as the entries fill, not rounded up to a power of two (review E11)
        let buckets = entries.div_ceil(slots).max(1 << 12);
        let table = vec![EMPTY; buckets * slots + 8];
        let base = (64 - table.as_ptr() as usize % 64) % 64 / 8;
        Index { table, base, buckets: buckets as u64, slots }
    }
    #[inline]
    fn hash(&self, kmer: u64) -> (usize, u64) {
        let h = kmer.wrapping_add(0x632B_E59B_D9B4_E019).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        let h2 = (h ^ (h >> 29)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        // the top 32 bits of the hash, scaled to the number of buckets
        (self.base + ((((h >> 32) * self.buckets) >> 32) as usize) * self.slots, h2 >> 32)
    }
    #[inline]
    fn insert(&mut self, kmer: u64, pos: u32) {
        let (b, fp) = self.hash(kmer);
        let slot = &mut self.table[b..b + self.slots];
        slot.copy_within(0..self.slots - 1, 1);
        slot[0] = (fp << 32) | pos as u64;
    }
    fn clear(&mut self) {
        self.table.fill(EMPTY);
    }
    /// Index the positions of `spans`, each on its own (no k-mer runs from one into the next), on
    /// all threads: they are hashed first, and then each part of the table takes its own, in order,
    /// so that the table does not depend on the number of threads.
    pub fn insert_spans(&mut self, s: &[u8], p: &MatchParams, spans: &[(usize, usize)]) {
        // the hashes of a base take two bytes: a few pieces at a time
        const PIECE: usize = 1 << 20;
        const AT_ONCE: usize = 64;
        let (k, step, smask) = (p.k as usize, p.step as usize, seed_mask(p.k, p.spaced));
        let pieces: Vec<(usize, usize)> = spans
            .iter()
            .flat_map(|&(a, e)| {
                // the first positions of k-mers
                let (from, to) = (next_ins_carry(a, step), (e + 1).saturating_sub(k));
                (from..to).step_by(PIECE.next_multiple_of(step)).map(move |x| (x, to.min(x + PIECE.next_multiple_of(step))))
            })
            .collect();
        let (base, slots, buckets) = (self.base, self.slots, self.buckets as usize);
        let parts = rayon::current_num_threads().clamp(1, crate::share::MOST);
        let per = buckets.div_ceil(parts);
        for some in pieces.chunks(AT_ONCE) {
            // by piece and part of the table: which bucket of the part, and what goes in
            let hashed: Vec<Vec<Vec<(u32, u64)>>> = crate::share::map(some.len(), |i| {
                let (from, to) = some[i];
                let mut out: Vec<Vec<(u32, u64)>> = (0..parts).map(|_| Vec::with_capacity((to - from) / step / parts * 5 / 4)).collect();
                for q in (from..to).step_by(step) {
                    let (at, fp) = self.hash(kmer_at(s, q, k) & smask);
                    let bucket = (at - base) / slots;
                    out[bucket / per].push(((bucket % per) as u32, (fp << 32) | q as u64));
                }
                out
            });
            crate::share::each(self.table[base..base + buckets * slots].chunks_mut(per * slots), |part, table| {
                for piece in &hashed {
                    let entries = &piece[part];
                    for (j, &(bucket, entry)) in entries.iter().enumerate() {
                        if let Some(&(ahead, _)) = entries.get(j + 12) {
                            crate::hint::prefetch(table, ahead as usize * slots);
                        }
                        let slot = &mut table[bucket as usize * slots..][..slots];
                        slot.copy_within(0..slots - 1, 1);
                        slot[0] = entry;
                    }
                }
            });
        }
    }
    #[inline]
    fn prefetch(&self, kmer: u64) {
        crate::hint::prefetch(&self.table, self.hash(kmer).0);
    }
    /// Candidate positions whose fingerprint matches.
    #[inline]
    fn get(&self, kmer: u64) -> impl Iterator<Item = usize> + '_ {
        self.get_hashed(self.hash(kmer))
    }
    #[inline]
    fn prefetch_hashed(&self, h: (usize, u64)) {
        crate::hint::prefetch(&self.table, h.0);
    }
    #[inline]
    fn get_hashed(&self, (b, fp): (usize, u64)) -> impl Iterator<Item = usize> + '_ {
        self.table[b..b + self.slots].iter().take_while(|&&e| e != EMPTY).filter(move |&&e| e >> 32 == fp).map(|&e| (e & 0xFFFF_FFFF) as usize)
    }
}

#[derive(Default, Debug, Clone)]
pub struct ParseStats {
    pub literals: u64,
    pub matches: u64,
    pub rep_matches: u64,
    pub near_matches: u64,
    pub jumps: u64,
    pub rc_matches: u64,
    pub matched_bases: u64,
}

impl ParseStats {
    pub(super) fn add(&mut self, o: &ParseStats) {
        self.literals += o.literals;
        self.matches += o.matches;
        self.rep_matches += o.rep_matches;
        self.near_matches += o.near_matches;
        self.jumps += o.jumps;
        self.rc_matches += o.rc_matches;
        self.matched_bases += o.matched_bases;
    }
}

const JUMP_W: usize = 64;

/// A match the encoder may take: the bits it saves, where it starts, and how it is coded.
#[derive(Clone, Copy)]
struct Found {
    score: i64,
    start: usize,
    m: Match,
    kind: Kind,
}

impl Found {
    fn end(&self) -> usize {
        self.start + self.m.len as usize
    }
}

/// What a literal costs, in 16ths of a bit, by how many of the last 16 bases the most recent
/// diagonal predicted. The coder codes a base that was predicted in a small fraction of a bit, so
/// where the diagonal does well, another match saves far less than the 2 bits a base of a genome
/// takes on its own. The values were chosen by archive size, on 15 packs of R232 (DESIGN.md §27).
const LITERAL_COST: [i64; 17] = [32, 32, 32, 32, 30, 30, 28, 26, 24, 22, 18, 16, 12, 10, 6, 4, 1];

/// Number of positions in `[i, i + w)` where the diagonal predicts the base correctly.
#[inline]
fn ident(s: &[u8], dg: Diag, sc: &Scope, i: usize, w: usize) -> usize {
    // fast paths: the whole window's references are valid and contiguous
    if let Some(r0) = dg.ref_in(i as u64, sc) {
        let r0 = r0 as usize;
        // eight symbols at a time: symbols are 0..=3, so a byte of the XOR is zero where they agree
        const LOW: u64 = 0x0101_0101_0101_0101;
        let word = |a: &[u8; 8]| u64::from_le_bytes(*a);
        if !dg.rc {
            if r0 + w <= i && (r0 + w <= sc.anchor_end as usize || r0 >= sc.block_start as usize) {
                let (a, b) = (&s[r0..r0 + w], &s[i..i + w]);
                let mut diff = 0u32;
                let ((ca, ra), (cb, rb)) = (a.as_chunks::<8>(), b.as_chunks::<8>());
                for (x, y) in ca.iter().zip(cb) {
                    let v = word(x) ^ word(y);
                    diff += ((v | (v >> 1)) & LOW).count_ones();
                }
                let tail = ra.iter().zip(rb).filter(|(x, y)| x != y).count();
                return w - diff as usize - tail;
            }
        } else if r0 + 1 >= w && (r0 < sc.anchor_end as usize || r0 + 1 - w >= sc.block_start as usize) {
            // the reference read downwards and complemented (3 - x == x ^ 3): its chunks are
            // taken from the top, so the bytes left over are its first ones
            let (a, b) = (&s[r0 + 1 - w..=r0], &s[i..i + w]);
            let mut diff = 0u32;
            let ((ra, ca), (cb, rb)) = (a.as_rchunks::<8>(), b.as_chunks::<8>());
            for (x, y) in ca.iter().rev().zip(cb) {
                let v = (word(x).swap_bytes() ^ (3 * LOW)) ^ word(y);
                diff += ((v | (v >> 1)) & LOW).count_ones();
            }
            let tail = ra.iter().rev().zip(rb).filter(|(x, y)| 3 - **x != **y).count();
            return w - diff as usize - tail;
        }
    }
    let mut m = 0usize;
    for t in 0..w {
        if let Some(r) = dg.ref_in((i + t) as u64, sc) {
            let b = s[r as usize];
            let b = if dg.rc { 3 - b } else { b };
            m += (b == s[i + t]) as usize;
        }
    }
    m
}

/// Block layout of a pack's symbol stream. Block 0 starts at 0; blocks are coded with fresh
/// models. If `anchor_end > 0`, block 0 must be `[0, anchor_end)` and every later block may only
/// reference the anchors and itself (anchor mode); otherwise blocks may reference everything
/// before them.
#[derive(Clone, Debug)]
pub struct Blocks {
    pub starts: Vec<usize>,
    pub anchor_end: usize,
}

impl Blocks {
    pub fn single() -> Blocks {
        Blocks { starts: vec![0], anchor_end: 0 }
    }
    /// One block after a reference prefix of `prefix` symbols.
    pub fn after_prefix(prefix: usize) -> Blocks {
        Blocks { starts: vec![prefix], anchor_end: 0 }
    }
    pub fn scope(&self, b: usize) -> Scope {
        if b == 0 || self.anchor_end == 0 {
            Scope::default()
        } else {
            Scope { anchor_end: self.anchor_end as u64, block_start: self.starts[b] as u64 }
        }
    }
}

/// Parse `s` (symbols 0..=3, length < 2^32) into tokens. A token whose match has length 0 is
/// a *jump*: it only sets the alignment diagonal used by the literal predictor. Each block's
/// tokens end with a token without a match.
pub fn parse(s: &[u8], p: &MatchParams, blocks: &Blocks) -> (Vec<Token>, ParseStats) {
    let n = s.len();
    let k = p.k as usize;
    assert!(k > 0 && k <= 32 && n < u32::MAX as usize);
    assert!(!p.spaced || k % 3 == 2, "spaced seeds need span % 3 == 2");
    // `starts[0]` > 0: symbols before it are a reference prefix (indexed, never coded)
    let prefix = blocks.starts[0];
    assert!(prefix == 0 || blocks.anchor_end == 0, "a reference prefix cannot be combined with anchor mode");
    assert!(prefix <= n && blocks.starts.windows(2).all(|w| w[0] <= w[1]));
    assert!(blocks.anchor_end == 0 || blocks.starts.get(1).copied().unwrap_or(n) == blocks.anchor_end);
    let anchored = blocks.anchor_end > 0;
    let smask = seed_mask(p.k, p.spaced);
    let mut idx = Index::new(n, p.step as usize, p.slots.max(1));
    let mut tokens = Vec::new();
    let mut st = ParseStats::default();
    // anchor mode: later blocks index their own positions in a separate, per-block table so
    // that they never evict anchor entries or see other non-anchor genomes
    let max_blk = if anchored {
        (1..blocks.starts.len()).map(|b| blocks.starts.get(b + 1).copied().unwrap_or(n) - blocks.starts[b]).max().unwrap_or(0)
    } else {
        0
    };
    let mut own = Index::new(if anchored { max_blk } else { 0 }, p.step as usize, p.slots.max(1));

    for b in 0..blocks.starts.len() {
        let bs = blocks.starts[b];
        let be = blocks.starts.get(b + 1).copied().unwrap_or(n).min(n);
        let how = How { bs, be, scope: blocks.scope(b), smask, full_price: anchored };
        if anchored && b > 0 {
            own.clear();
            parse_block(s, p, &mut Two(&idx, &mut own), how, bs, &mut tokens, &mut st);
            continue;
        }
        // the reference, if any, is indexed by the first block, a batch at a time
        let from = if b == 0 && prefix > 0 { 0 } else { next_ins_carry(bs, p.step as usize) };
        let mut next_ins = parse_block(s, p, &mut One(&mut idx), how, from, &mut tokens, &mut st);
        if anchored && b == 0 {
            // index the anchors' tail k-mers that end exactly at the boundary
            while next_ins + k <= be {
                idx.insert(kmer_at(s, next_ins, k) & smask, next_ins as u32);
                next_ins += p.step as usize;
            }
        }
    }
    (tokens, st)
}

/// The indexes a block is parsed with: the one its matches are looked up in, one of its own if it
/// has that, and the one of the two its positions are added to.
trait Tables {
    fn main(&self) -> &Index;
    fn own(&self) -> Option<&Index>;
    fn indexed(&mut self) -> &mut Index;
}

/// One index for all.
struct One<'a>(&'a mut Index);

impl Tables for One<'_> {
    #[inline(always)]
    fn main(&self) -> &Index {
        self.0
    }
    #[inline(always)]
    fn own(&self) -> Option<&Index> {
        None
    }
    #[inline(always)]
    fn indexed(&mut self) -> &mut Index {
        self.0
    }
}

/// An index of earlier blocks that does not change, and the block's own.
struct Two<'a>(&'a Index, &'a mut Index);

impl Tables for Two<'_> {
    #[inline(always)]
    fn main(&self) -> &Index {
        self.0
    }
    #[inline(always)]
    fn own(&self) -> Option<&Index> {
        Some(self.1)
    }
    #[inline(always)]
    fn indexed(&mut self) -> &mut Index {
        self.1
    }
}

/// What to parse, and how.
#[derive(Clone, Copy)]
struct How {
    bs: usize,
    be: usize,
    scope: Scope,
    /// [`seed_mask`] of the parameters
    smask: u64,
    /// Every match saves the full price of the bases it covers (see `consider` below).
    full_price: bool,
}

/// Parse one block, `s[bs..be]`, and add its tokens to `tokens`. Its positions are indexed from
/// `next_ins` on; returns the first that is not.
fn parse_block<T: Tables>(s: &[u8], p: &MatchParams, tables: &mut T, how: How, mut next_ins: usize, tokens: &mut Vec<Token>, st: &mut ParseStats) -> usize {
    const AHEAD: usize = 16;
    const NEAR_AHEAD: usize = 8;
    let How { bs, be, scope, smask, full_price } = how;
    let (n, k) = (s.len(), p.k as usize);
    let kmask = if k == 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    let mut cache = RepCache::default();
    cache.reset(scope);
    let sc = cache.scope;
    let mut i = bs;
    let mut lit_start = bs;
    let mut roll = 0u64;
    let mut roll_pos = usize::MAX;
    let mut phits: u32 = 0;
    let mut jump_ok = bs;
    let mut seeds: [Diag; 32] = [Diag::default(); 32];
    // the k-mer AHEAD positions on, rolled like `roll`
    let mut ahead_roll = 0u64;
    let mut ahead_pos = usize::MAX;
    // hashes (forward, reverse complement) of the k-mers looked ahead at, by position
    let mut ring = [(usize::MAX, false, (0usize, 0u64), (0usize, 0u64)); AHEAD];
    // the position where the last match ended
    let mut after_match = usize::MAX;
    // a match found, and the position where it is taken if none that reaches farther turns up
    let mut held: Option<(Found, usize)> = None;

    while i < be {
        // positions passed since the last visit (many after a match): their buckets are
        // asked for a batch at a time before anything is written to them
        while next_ins + k <= i {
            let table = tables.indexed();
            let mut keys = [0u64; 16];
            let mut m = 0usize;
            while m < keys.len() && next_ins + m * p.step as usize + k <= i {
                keys[m] = kmer_at(s, next_ins + m * p.step as usize, k) & smask;
                table.prefetch(keys[m]);
                m += 1;
            }
            for &key in &keys[..m] {
                table.insert(key, next_ins as u32);
                next_ins += p.step as usize;
            }
        }
        if after_match == i {
            for q in i..i + NEAR_AHEAD {
                let near = ring[q % AHEAD];
                if near.0 != q {
                    break;
                }
                for pp in tables.main().get_hashed(near.2) {
                    crate::hint::prefetch(s, pp);
                }
                for pos in tables.main().get_hashed(near.3) {
                    crate::hint::prefetch(s, pos + k - 1);
                }
            }
        }
        let room = be - i;
        let mut best: Option<Found> = None;
        let mut best_rep_len = 0usize;
        let mut n_seeds = 0usize;
        let consider = |best: &mut Option<Found>, cs: usize, m: Match, kind: Kind| {
            let min = match kind {
                Kind::Rep(_) => p.min_rep,
                Kind::Near(_) => p.min_near,
                Kind::Far => p.min_match,
            } as u64;
            if m.len < min {
                return;
            }
            // going on along the same diagonal keeps the full price: a long match is cheaper
            // than a run of literals, however well they are predicted. So does every match
            // of a pack with anchors: a genome that may copy from a few anchors only is a
            // patchwork of them, and a match that moves to the anchor that fits better is
            // worth more than the bases it covers (REVIEW.md §14, B79)
            let per_base = if kind == Kind::Rep(0) || cache.n == 0 || full_price { 32 } else { LITERAL_COST[(phits & 0xFFFF).count_ones() as usize] };
            let score = per_base * m.len as i64 / 16 - kind_cost(kind, cs as u64, &m);
            if score > 0 && best.is_none_or(|b| score > b.score) {
                *best = Some(Found { score, start: cs, m, kind });
            }
        };
        for j in 0..cache.n {
            let dg = cache.diag[j];
            if let Some(r) = cache.ref_at(j, i as u64) {
                let l = if dg.rc {
                    extend_rc(s, r as usize, i, room.min(sc.rc_cap(r)))
                } else {
                    extend_fwd(s, r as usize, i, room.min(sc.fwd_cap(r)))
                };
                best_rep_len = best_rep_len.max(l);
                consider(&mut best, i, Match { rc: dg.rc, ref_start: r, len: l as u64 }, Kind::Rep(j as u8));
            }
        }
        if best_rep_len < p.rep_good as usize && i + k <= be {
            if roll_pos.wrapping_add(1) == i {
                roll = ((roll << 2) | s[i + k - 1] as u64) & kmask;
            } else if roll_pos != i {
                roll = kmer_at(s, i, k);
            }
            roll_pos = i;
            let fwd = roll & smask;
            let mut here = ring[i % AHEAD];
            if i + k + AHEAD <= be {
                if ahead_pos.wrapping_add(1) == i + AHEAD {
                    ahead_roll = ((ahead_roll << 2) | s[i + AHEAD + k - 1] as u64) & kmask;
                } else if ahead_pos != i + AHEAD {
                    ahead_roll = kmer_at(s, i + AHEAD, k);
                }
                ahead_pos = i + AHEAD;
                let (af, ar) = (ahead_roll & smask, rc_kmer(ahead_roll, p.k) & smask);
                let (hf, hr) = (tables.main().hash(af), tables.main().hash(ar));
                tables.main().prefetch_hashed(hf);
                tables.main().prefetch_hashed(hr);
                let slot = &mut ring[i % AHEAD];
                here = *slot;
                *slot = (i + AHEAD, af == ar, hf, hr);
                // the buckets asked for a while ago are here: ask for the sequence at their candidates
                let near = ring[(i + NEAR_AHEAD) % AHEAD];
                if near.0 == i + NEAR_AHEAD {
                    for pp in tables.main().get_hashed(near.2) {
                        crate::hint::prefetch(s, pp);
                        crate::hint::prefetch(s, (pp + 63).min(n - 1));
                    }
                    for pos in tables.main().get_hashed(near.3) {
                        crate::hint::prefetch(s, pos + k - 1);
                        crate::hint::prefetch(s, (pos + k - 1).saturating_sub(63));
                    }
                }
            }
            let lit_run = i - lit_start;
            if here.0 != i {
                let r = rc_kmer(roll, p.k) & smask;
                here = (i, r == fwd, tables.main().hash(fwd), tables.main().hash(r));
            }
            let own_get = |key: u64| tables.own().into_iter().flat_map(move |own| own.get(key));
            for pp in tables.main().get_hashed(here.2).chain(own_get(fwd)) {
                if !sc.ok(pp as u64) || pp >= i {
                    continue;
                }
                if n_seeds < seeds.len() {
                    seeds[n_seeds] = Diag { rc: false, d: (i - pp) as i64 };
                    n_seeds += 1;
                }
                let l = extend_fwd(s, pp, i, room.min(sc.fwd_cap(pp as u64)));
                if l < p.min_rep as usize {
                    continue;
                }
                let mut t = 0usize;
                while t < lit_run && pp > t && sc.ok((pp - 1 - t) as u64) && s[pp - 1 - t] == s[i - 1 - t] {
                    t += 1;
                }
                let m = Match { rc: false, ref_start: (pp - t) as u64, len: (l + t) as u64 };
                let kind = cache.classify(&m, (i - t) as u64);
                consider(&mut best, i - t, m, kind);
            }
            if !here.1 {
                let rck = if tables.own().is_some() { rc_kmer(roll, p.k) & smask } else { 0 };
                for pos in tables.main().get_hashed(here.3).chain(own_get(rck)) {
                    let q = pos + k - 1;
                    if q >= i || !sc.ok(pos as u64) || !sc.ok(q as u64) {
                        continue;
                    }
                    if n_seeds < seeds.len() {
                        seeds[n_seeds] = Diag { rc: true, d: (i + q) as i64 };
                        n_seeds += 1;
                    }
                    let l = extend_rc(s, q, i, room.min(sc.rc_cap(q as u64)));
                    if l < p.min_rep as usize {
                        continue;
                    }
                    let mut t = 0usize;
                    while t < lit_run && q + 1 + t < i - 1 - t && sc.ok((q + 1 + t) as u64) && s[i - 1 - t] == 3 - s[q + 1 + t] {
                        t += 1;
                    }
                    let m = Match { rc: true, ref_start: (q + t) as u64, len: (l + t) as u64 };
                    let kind = cache.classify(&m, (i - t) as u64);
                    consider(&mut best, i - t, m, kind);
                }
            }
        }
        // A match is held back while the next positions are searched, and gives way to one that
        // reaches farther. An alignment is found only where the index holds its k-mer, once in
        // `step` positions, so the first one found need not be the longest. What goes on along
        // the current diagonal is taken at once: holding it back too gains little more and
        // makes encoding slower (DESIGN.md §28).
        let mut take = None;
        if let Some(b) = best.filter(|b| held.is_none_or(|(h, _)| b.end() > h.end())) {
            if b.kind == Kind::Rep(0) {
                take = Some(b);
                held = None;
            } else {
                held = Some((b, (i + p.step as usize).min(b.end())));
            }
        }
        if take.is_none() {
            if held.is_none() {
                let poor = cache.n == 0 || (phits & 0xFFFF).count_ones() < p.jump_poor;
                // older cached diagonals are re-tested only every 16th position; seeds always
                let n_rep_c = if i & 15 == 0 { cache.n } else { 1.min(cache.n) };
                if p.jump_min > 0 && i >= jump_ok && poor && (n_seeds > 0 || n_rep_c > 1) && i + JUMP_W <= be {
                    let cur = if cache.n > 0 { ident(s, cache.diag[0], &sc, i, JUMP_W) } else { 0 };
                    let mut bj: Option<(usize, Diag)> = None;
                    let cands = seeds[..n_seeds].iter().chain(cache.diag[1.min(cache.n)..n_rep_c].iter());
                    for &dg in cands {
                        if cache.n > 0 && dg == cache.diag[0] {
                            continue;
                        }
                        if dg.ref_in(i as u64, &sc).is_none() {
                            continue;
                        }
                        let m = ident(s, dg, &sc, i, JUMP_W);
                        if m >= p.jump_min as usize && m >= cur + p.jump_margin as usize && bj.is_none_or(|b| m > b.0) {
                            bj = Some((m, dg));
                        }
                    }
                    if let Some((_, dg)) = bj {
                        let r = dg.ref_in(i as u64, &sc).unwrap();
                        let m = Match { rc: dg.rc, ref_start: r, len: 0 };
                        let kind = cache.classify(&m, i as u64);
                        st.literals += (i - lit_start) as u64;
                        st.jumps += 1;
                        tokens.push(Token::new((i - lit_start) as u64, Some((m, kind))));
                        cache.push(dg);
                        lit_start = i;
                        jump_ok = i + 1;
                        phits = 0xFFFF;
                        continue;
                    }
                }
            }
            if cache.n > 0 {
                let dg = cache.diag[0];
                if let Some(r) = cache.ref_at(0, i as u64) {
                    let bse = s[r as usize];
                    let bse = if dg.rc { 3 - bse } else { bse };
                    phits = (phits << 1) | (bse == s[i]) as u32;
                } else {
                    phits <<= 1;
                }
            }
            i += 1;
            if let Some((h, _)) = held.filter(|&(_, until)| i >= until) {
                take = Some(h);
                held = None;
            }
        }
        if let Some(Found { start: cs, m, kind, .. }) = take {
            debug_assert!(cs >= lit_start);
            debug_assert_eq!(cache.classify(&m, cs as u64), kind);
            st.literals += (cs - lit_start) as u64;
            st.matches += 1;
            st.rep_matches += matches!(kind, Kind::Rep(_)) as u64;
            st.near_matches += matches!(kind, Kind::Near(_)) as u64;
            st.rc_matches += m.rc as u64;
            st.matched_bases += m.len;
            tokens.push(Token::new((cs - lit_start) as u64, Some((m, kind))));
            cache.push(Diag::of(&m, cs as u64));
            i = cs + m.len as usize;
            lit_start = i;
            phits = 0xFFFF;
            // nothing was asked for ahead of the positions after a match: their buckets
            // are asked for here, and arrive while the k-mers of the match are indexed
            let mut kmer = 0u64;
            for q in i..(i + AHEAD).min((be + 1).saturating_sub(k)) {
                kmer = if q == i { kmer_at(s, q, k) } else { ((kmer << 2) | s[q + k - 1] as u64) & kmask };
                let (qf, qr) = (kmer & smask, rc_kmer(kmer, p.k) & smask);
                let (hf, hr) = (tables.main().hash(qf), tables.main().hash(qr));
                tables.main().prefetch_hashed(hf);
                tables.main().prefetch_hashed(hr);
                ring[q % AHEAD] = (q, qf == qr, hf, hr);
            }
            after_match = i;
        }
    }
    st.literals += (be - lit_start) as u64;
    tokens.push(Token::new((be - lit_start) as u64, None));
    next_ins
}

/// Blocks parsed side by side: `spans` of `s`, each of which may copy from what comes before the
/// first of them, which `idx` holds, and from itself. Returns the tokens of each, in order, passed
/// through `then` on the thread that found them.
pub(super) fn parse_apart<R: Send + Sync>(s: &[u8], p: &MatchParams, idx: &Index, spare: &Spare, spans: &[(usize, usize)], then: impl Fn(usize, Vec<Token>) -> R + Sync) -> Vec<(R, ParseStats)> {
    let first = spans[0].0;
    let smask = seed_mask(p.k, p.spaced);
    crate::share::map(spans.len(), |i| {
        let (bs, be) = spans[i];
        let mut own = spare.take();
        let mut st = ParseStats::default();
        let mut tokens = Vec::new();
        let scope = Scope { anchor_end: first as u64, block_start: bs as u64 };
        let how = How { bs, be, scope, smask, full_price: false };
        parse_block(s, p, &mut Two(idx, &mut own), how, next_ins_carry(bs, p.step as usize), &mut tokens, &mut st);
        spare.give(own);
        (then(i, tokens), st)
    })
}

/// Indexes for blocks of at most `largest` symbols, used again.
pub(super) struct Spare {
    free: std::sync::Mutex<Vec<Index>>,
    largest: usize,
    step: usize,
    slots: usize,
}

impl Spare {
    pub fn new(largest: usize, p: &MatchParams) -> Spare {
        Spare { free: Default::default(), largest, step: p.step as usize, slots: p.slots.max(1) }
    }
    fn take(&self) -> Index {
        let used = self.free.lock().unwrap_or_else(|e| e.into_inner()).pop();
        match used {
            Some(mut i) => {
                i.clear();
                i
            }
            None => Index::new(self.largest, self.step, self.slots),
        }
    }
    fn give(&self, i: Index) {
        self.free.lock().unwrap_or_else(|e| e.into_inner()).push(i);
    }
}

/// First indexed position at or after `bs` on the global sampling grid (`0, step, 2 step, ...`).
#[inline]
fn next_ins_carry(bs: usize, step: usize) -> usize {
    bs.div_ceil(step) * step
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rep_cache() {
        let mut c = RepCache::default();
        let a = Diag { rc: false, d: 10 };
        let b = Diag { rc: true, d: 500 };
        c.push(a);
        c.push(b);
        c.push(a);
        assert_eq!(c.n, 2);
        assert_eq!(c.diag[0], a);
        assert_eq!(c.diag[1], b);
        for d in 1..10 {
            c.push(Diag { rc: false, d: 100 + d });
        }
        assert_eq!(c.n, N_REP);
        assert_eq!(c.diag[0].d, 109);
        let m = Match { rc: false, ref_start: 1000 - 109, len: 30 };
        assert_eq!(c.classify(&m, 1000), Kind::Rep(0));
        let m = Match { rc: false, ref_start: 1000 - 112, len: 30 };
        assert_eq!(c.classify(&m, 1000), Kind::Near(3));
        let m = Match { rc: true, ref_start: 5, len: 3 };
        assert_eq!(c.classify(&m, 1000), Kind::Far);
        assert_eq!(Diag { rc: true, d: 20 }.ref_at(15), Some(5));
        assert_eq!(Diag { rc: true, d: 20 }.ref_at(9), None);
    }

    /// In a pack with anchors a match is priced in full (REVIEW.md §14, B79). A genome follows
    /// one anchor, and every other stretch of 64 bases is the same in a second anchor, where
    /// the first one differs in every 16th base: with anchors the stretch is copied from the
    /// second anchor; without them the first is followed on, since the bases it predicts
    /// wrongly cost less than a match elsewhere.
    #[test]
    fn matches_in_a_pack_with_anchors_keep_the_full_price() {
        const PIECE: usize = 64;
        const N: usize = 96 * PIECE;
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut rng = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let first: Vec<u8> = (0..N).map(|_| (rng() % 4) as u8).collect();
        let changed: Vec<u8> = first.iter().enumerate().map(|(i, &b)| if i % 16 == 7 { (b + 1) % 4 } else { b }).collect();
        // the second anchor: the changed pieces in another order, so that each has a place of its own
        let order: Vec<usize> = (0..N / PIECE).map(|j| (j * 37 + 11) % (N / PIECE)).collect();
        let mut s = first.clone();
        for &j in &order {
            s.extend_from_slice(&changed[j * PIECE..(j + 1) * PIECE]);
        }
        let anchors = s.len();
        for j in 0..N / PIECE {
            let from = if j % 2 == 0 { &first } else { &changed };
            s.extend_from_slice(&from[j * PIECE..(j + 1) * PIECE]);
        }
        let p = MatchParams::default();
        // matches that leave the alignments in use: far ones, and near ones beside them
        let moves = |blocks: &Blocks| {
            let (_, st) = parse(&s, &p, blocks);
            st.matches - st.rep_matches
        };
        let with = moves(&Blocks { starts: vec![0, anchors], anchor_end: anchors });
        let without = moves(&Blocks::single());
        assert!(with >= (N / PIECE / 2 - 4) as u64 && without <= 4, "matches elsewhere: {with} with anchors, {without} without");
    }

    #[test]
    fn spaced_mask_is_palindromic() {
        for span in [20u32, 23, 26, 29, 32] {
            let m = seed_mask(span, true);
            // reversing symbol order (rc without complement) must keep the mask
            assert_eq!(rc_kmer(!m & seed_mask(span, false), span) & seed_mask(span, false), m, "span {span}");
            assert_eq!(m.count_ones() / 2, span - span / 3);
        }
    }

    #[test]
    fn rc_kmer_works() {
        // ACGTT -> AACGT : A=0 C=1 G=2 T=3
        let s = [0u8, 1, 2, 3, 3];
        let r = [0u8, 0, 1, 2, 3];
        assert_eq!(rc_kmer(kmer_at(&s, 0, 5), 5), kmer_at(&r, 0, 5));
        let s32: Vec<u8> = (0..32).map(|i| (i * 7 % 4) as u8).collect();
        let r32: Vec<u8> = s32.iter().rev().map(|&b| 3 - b).collect();
        assert_eq!(rc_kmer(kmer_at(&s32, 0, 32), 32), kmer_at(&r32, 0, 32));
    }
}
