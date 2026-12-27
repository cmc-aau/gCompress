//! Literal model for nucleotides (2-bit symbols A=0 C=1 G=2 T=3).
//!
//! One adaptive frequency table, indexed by the previous six bases, gives the probability of
//! each base. Where a match diagonal predicts the base (see [`super::predict`]), a *hit flag*
//! is coded first: whether the base is the predicted one. Its probability is adaptive too, in
//! the context of the last 12 hits and misses and of the table's own probability for the
//! predicted base (one of 16 logit buckets). After a miss the base is coded among the other
//! three, with the table's probabilities scaled to fill the range. Without a prediction the
//! base is coded from the table directly. Every base is a single step of the range coder
//! (two after a miss), and the tables (32 KB and 128 KB) stay in the first two cache levels.
//!
//! This model replaced a mix of three context models with the diagonal prediction (REVIEW
//! S4): as small, and literals decode about twice as fast ([DESIGN.md] §19.4).
//!
//! The model is written twice. [`LitModel::encode`] is the definition, used by the encoder.
//! [`LitModel::decode_run`] decodes a run of literals with the same arithmetic;
//! `decode_matches_encode` holds the two together.

use super::coder::{Decoder, Encoder, FREQ_BITS};
use super::matcher::RepCache;

/// Order of the frequency table's context, in bases.
const ORDER: u32 = 6;
const NCTX: usize = 1 << (2 * ORDER);
/// A row's four probabilities always sum to 2^16.
const ROW_SUM: u32 = 1 << 16;
/// No probability in a row falls below this (each base keeps at least 2/4096 of the range).
const MIN_P: u32 = 32;
/// Each update moves a row 514/65536 (about 1/127.5) of the way towards the coded base.
const RATE: u32 = 514;
// The floor is a fixed point of the decay, and the decay never decreases as `x` grows, so a
// probability at or above the floor stays there and [`update`] needs no clamp.
const _: () = assert!(MIN_P - ((MIN_P * RATE) >> 16) == MIN_P);
/// Hit-flag contexts: the last 12 outcomes x 16 buckets of the predicted base's probability.
const FLAG_HIST_BITS: u32 = 12;
const FLAG_CTX: usize = 1 << (FLAG_HIST_BITS + 4);
const FLAG_RATE: u32 = 5;
const FLAG_MIN: i32 = 64;
const FLAG_MAX: i32 = 65472;

/// Logit bucket of a probability `p` (16 bits, given as `p >> 8`): round(ln(q / (1 - q)) + 8)
/// for the bin's centre q, clamped to 0..=15 (`probability_buckets` checks the table).
const P_BUCKET: [u8; 256] = [
    2, 3, 3, 4, 4, 4, 4, 4, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6,
    6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7,
    7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8,
    8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9,
    9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10,
    10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 11, 11, 11, 11, 11, 11, 11, 11, 11, 11,
    11, 12, 12, 12, 12, 12, 13, 13, 14,
];

/// RECIP[i] = 2^28 / (16 i): scales probabilities that sum to at most 16 i to 4,096ths.
static RECIP: [u32; 4097] = {
    let mut t = [0u32; 4097];
    let mut i = 1;
    while i < t.len() {
        t[i] = ((1u64 << 28) / (16 * i as u64)) as u32;
        i += 1;
    }
    t
};

type Row = [u16; 4];

#[derive(Clone)]
pub struct LitModel {
    /// Probabilities of the four bases (16 bits, summing to 2^16) by the previous six bases.
    rows: Box<[Row; NCTX]>,
    /// Probability (16 bits) that the predicted base is right, by flag context.
    flag: Box<[u16; FLAG_CTX]>,
    /// Recent prediction outcomes (1 = hit), newest in bit 0.
    pub(super) hits: u32,
}

impl Default for LitModel {
    fn default() -> Self {
        Self::new()
    }
}

/// Move `row` towards base `sym`: every other base loses 1/127.5 of its probability (down to
/// the floor), and `sym` takes the rest of the 2^16.
#[inline(always)]
fn update(row: &mut Row, sym: usize) {
    // The four 16-bit probabilities in one word, two to a half so that a product has room.
    // No branch on `sym`, and nothing goes through memory: all four decay, then `sym` gets
    // what the others leave. A probability of MIN_P or more never decays below MIN_P (it
    // stops falling at 127), so the floor needs no step of its own (`update_matches_definition`).
    const M: u64 = 0x0000_FFFF_0000_FFFF;
    let p = row[0] as u64 | (row[1] as u64) << 16 | (row[2] as u64) << 32 | (row[3] as u64) << 48;
    let (a, b) = (p & M, (p >> 16) & M);
    let ya = a - (((a * RATE as u64) >> 16) & M);
    let yb = b - (((b * RATE as u64) >> 16) & M);
    let t = ya + yb;
    let total = (t & 0xFFFF_FFFF) + (t >> 32);
    let lane = 16 * (sym as u32 & 3);
    let q = ya | (yb << 16);
    let q = (q & !(0xFFFFu64 << lane)) | ((ROW_SUM as u64 - total + ((q >> lane) & 0xFFFF)) << lane);
    *row = [q as u16, (q >> 16) as u16, (q >> 32) as u16, (q >> 48) as u16];
}

/// The definition of [`update`]: every other base loses 1/127.5 of its probability (down to
/// the floor), and `sym` takes the rest of the 2^16.
#[cfg(test)]
fn update_def(row: &mut Row, sym: usize) {
    let mut others = 0u32;
    for (k, v) in row.iter_mut().enumerate() {
        let x = *v as u32;
        let x = if k == sym { 0 } else { (x - ((x * RATE) >> 16)).max(MIN_P) };
        *v = x as u16;
        others += x;
    }
    row[sym] = (ROW_SUM - others) as u16;
}

#[inline(always)]
fn flag_update(v: &mut u16, hit: bool) {
    let x = *v as i32;
    let x = if hit { x + ((65535 - x) >> FLAG_RATE) } else { x - (x >> FLAG_RATE) };
    *v = x.clamp(FLAG_MIN, FLAG_MAX) as u16;
}

/// The flag's context and its probability of a hit (12 bits).
#[inline(always)]
fn flag_ctx(hits: u32, row: &Row, pred: usize) -> usize {
    ((hits & ((1 << FLAG_HIST_BITS) - 1)) as usize) << 4 | P_BUCKET[(row[pred] >> 8) as usize] as usize
}

/// Cumulative frequencies (4,096ths) of bases 1, 2 and 3; base 3 runs to 4,096.
#[inline(always)]
fn bounds4(row: &Row) -> [u32; 3] {
    let c1 = row[0] as u32 >> 4;
    let c2 = c1 + (row[1] as u32 >> 4);
    [c1, c2, c2 + (row[2] as u32 >> 4)]
}

/// Cumulative frequencies (4,096ths) of the second and third of the bases other than `pred`,
/// in base order; the third runs to 4,096.
#[inline(always)]
fn bounds3(row: &Row, pred: usize) -> [u32; 2] {
    let rest = ROW_SUM - row[pred] as u32;
    let scale = RECIP[rest.div_ceil(16) as usize];
    let other = |j: usize| row[j + (j >= pred) as usize] as u32;
    let fa = (other(0) * scale) >> 16;
    [fa, fa + ((other(1) * scale) >> 16)]
}

/// Where literals are decoded to: they are written one after another, and those before them read.
pub(super) trait Symbols {
    fn get(&self, i: usize) -> u8;
    fn put(&mut self, at: usize, sym: u8);
}

impl Symbols for [u8] {
    #[inline(always)]
    fn get(&self, i: usize) -> u8 {
        self[i]
    }
    #[inline(always)]
    fn put(&mut self, at: usize, sym: u8) {
        self[at] = sym;
    }
}

#[inline(always)]
fn sel(c: bool, a: u32, b: u32) -> u32 {
    std::hint::select_unpredictable(c, a, b)
}

impl LitModel {
    pub fn new() -> Self {
        let rows: Box<[Row; NCTX]> = vec![[(ROW_SUM / 4) as u16; 4]; NCTX].into_boxed_slice().try_into().unwrap();
        let flag: Box<[u16; FLAG_CTX]> = vec![1u16 << 15; FLAG_CTX].into_boxed_slice().try_into().unwrap();
        LitModel { rows, flag, hits: 0 }
    }

    /// Whether the diagonal predictor is active: it switches itself off after missing 12 of
    /// its last 16 predictions (chance level) and is re-armed by the next match or jump
    /// (saves the lookup in novel sequence, where it only guesses).
    #[inline(always)]
    pub fn wants_pred(&self) -> bool {
        (self.hits & 0xFFFF).count_ones() > 4
    }

    /// Reset the diagonal predictor's history after a match (the diagonal was just verified).
    #[inline]
    pub fn after_match(&mut self) {
        self.hits = 0xFFFF;
    }

    /// Reset the history after a jump (a new diagonal chosen for its local identity).
    #[inline]
    pub fn after_jump(&mut self) {
        self.hits = 0xFF7E;
    }

    /// Code one base given `hist` (previous bases, newest in the low 2 bits) and `pred`, the
    /// base aligned on the most recent match diagonal (4 = none).
    #[inline]
    pub fn encode(&mut self, c: &mut Encoder, hist: u64, pred: u8, sym: u8) {
        let ctx = (hist & (NCTX as u64 - 1)) as usize;
        let row = self.rows[ctx];
        let s = sym as usize;
        if pred < 4 {
            let pr = pred as usize;
            let f = &mut self.flag[flag_ctx(self.hits, &row, pr)];
            let p12 = (*f >> 4) as u32;
            let hit = s == pr;
            if hit {
                c.encode(0, p12);
            } else {
                c.encode(p12, (1 << FREQ_BITS) - p12);
                let [b1, b2] = bounds3(&row, pr);
                match s - (s > pr) as usize {
                    0 => c.encode(0, b1),
                    1 => c.encode(b1, b2 - b1),
                    _ => c.encode(b2, (1 << FREQ_BITS) - b2),
                }
            }
            flag_update(f, hit);
            self.hits = (self.hits << 1) | hit as u32;
        } else {
            let b = bounds4(&row);
            let lo = if s == 0 { 0 } else { b[s - 1] };
            let hi = if s == 3 { 1 << FREQ_BITS } else { b[s] };
            c.encode(lo, hi - lo);
        }
        update(&mut self.rows[ctx], s);
    }

    /// Decode `n` literals to positions `start..start + n` of `out` and return the history after
    /// them: the arithmetic of [`LitModel::encode`], once per literal with the diagonal prediction
    /// of [`super::predict`].
    pub(super) fn decode_run<S: Symbols + ?Sized>(&mut self, dref: &mut Decoder, out: &mut S, start: usize, n: usize, mut hist: u64, cache: &RepCache) -> u64 {
        // the coder's state in locals for the run
        let mut dloc = *dref;
        let d = &mut dloc;
        let mut hits = self.hits;
        // set bits among the last 16 outcomes, kept up to date below
        let mut c16 = (hits & 0xFFFF).count_ones();
        // Where the diagonal names a reference, once for the run instead of once per literal:
        // positions [p_lo, p_hi) of a stream without anchor blocks (any other scope takes the
        // general path). Forward, the reference of `pos` is pos - d (d >= 1, pos >= d); reverse
        // complement, d - pos, which is before `pos` while 2 pos > d and not negative while
        // pos <= d. `neg` is all ones for a reverse-complement diagonal.
        let plain = cache.scope == super::matcher::Scope::default();
        let (dd, neg, p_lo, p_hi) = match (cache.n > 0 && plain, cache.diag[0]) {
            (true, dg) if dg.rc && dg.d >= 0 => (dg.d as usize, usize::MAX, dg.d as usize / 2 + 1, (dg.d as usize).saturating_add(1)),
            (true, dg) if !dg.rc && dg.d >= 1 => (dg.d as usize, 0, dg.d as usize, usize::MAX),
            _ => (0, 0, usize::MAX, 0),
        };
        for pos in start..start + n {
            let ctx = (hist & (NCTX as u64 - 1)) as usize;
            let row = self.rows[ctx];
            let pred = if c16 <= 4 {
                4
            } else if !plain {
                super::predict(|i| out.get(i), cache, pos)
            } else if pos >= p_lo && pos < p_hi {
                out.get((pos.wrapping_sub(dd) ^ neg).wrapping_sub(neg)) ^ (neg as u8 & 3)
            } else {
                4
            };
            let sym = if pred < 4 {
                let pr = pred as usize;
                let f = &mut self.flag[flag_ctx(hits, &row, pr)];
                let (x, r) = d.target();
                let bound = r * (*f >> 4) as u32;
                let hit = x < bound;
                // no branch on the flag for the coder's state
                d.take(if hit { 0 } else { bound }, bound, !hit);
                flag_update(f, hit);
                let h = hit as u32;
                c16 = c16 + h - ((hits >> 15) & 1);
                hits = (hits << 1) | h;
                if hit {
                    pr
                } else {
                    let [b1, b2] = bounds3(&row, pr);
                    let (x, r) = d.target();
                    let (e1, e2) = (r * b1, r * b2);
                    let (g1, g2) = (x >= e1, x >= e2);
                    let k = g1 as usize + g2 as usize;
                    let lo = sel(g2, e2, sel(g1, e1, 0));
                    let hi = sel(g2, d.range, sel(g1, e2, e1));
                    d.take(lo, hi, false);
                    k + (k >= pr) as usize
                }
            } else {
                let b = bounds4(&row);
                let (x, r) = d.target();
                let e = [r * b[0], r * b[1], r * b[2]];
                let (g0, g1, g2) = (x >= e[0], x >= e[1], x >= e[2]);
                let k = g0 as usize + g1 as usize + g2 as usize;
                // the last symbol's slice ends where the range does: no branch on the symbol
                let lo = sel(g2, e[2], sel(g1, e[1], sel(g0, e[0], 0)));
                let hi = sel(g2, d.range, sel(g1, e[2], sel(g0, e[1], e[0])));
                d.take(lo, hi, false);
                k
            };
            let mut r = row;
            update(&mut r, sym);
            self.rows[ctx] = r;
            out.put(pos, sym as u8);
            hist = (hist << 2) | sym as u64;
        }
        self.hits = hits;
        *dref = dloc;
        hist
    }
}

#[cfg(test)]
mod tests {
    use super::super::matcher::{Diag, Scope};
    use super::super::predict;
    use super::*;

    #[test]
    fn probability_buckets() {
        for (i, &b) in P_BUCKET.iter().enumerate() {
            let q = (i as f64 * 256.0 + 128.0) / 65536.0;
            assert_eq!(b as f64, ((q / (1.0 - q)).ln() + 8.0).round().clamp(0.0, 15.0), "bin {i}");
        }
    }

    /// Every row the model can reach codes each base with a frequency of at least 1, and the
    /// three-way split after a miss leaves the last base at least 1 too.
    #[test]
    fn frequencies_stay_positive() {
        let mut seed = 7u64;
        let mut row: Row = [16384; 4];
        for step in 0..2_000_000u32 {
            // long runs of one base push the others down to the floor
            let sym = if step % 100_000 < 60_000 { (step / 100_000 % 4) as usize } else { (rng(&mut seed) & 3) as usize };
            update(&mut row, sym);
            assert_eq!(row.iter().map(|&v| v as u32).sum::<u32>(), ROW_SUM);
            assert!(row.iter().all(|&v| v as u32 >= MIN_P));
            let b = bounds4(&row);
            assert!(b[0] > 0 && b[1] > b[0] && b[2] > b[1] && b[2] < 1 << FREQ_BITS);
            for pred in 0..4 {
                let [b1, b2] = bounds3(&row, pred);
                assert!(b1 > 0 && b2 > b1 && b2 < 1 << FREQ_BITS, "row {row:?} pred {pred}");
            }
        }
    }

    #[test]
    fn update_matches_definition() {
        // a probability at or above the floor stays there without the clamp
        for x in MIN_P..=65535 {
            assert!(x - ((x * RATE) >> 16) >= MIN_P);
        }
        let mut seed = 99u64;
        let mut row: Row = [16384; 4];
        for step in 0..3_000_000u32 {
            let sym = if step % 100_000 < 70_000 { (step / 100_000 % 4) as usize } else { (rng(&mut seed) & 3) as usize };
            let mut want = row;
            update_def(&mut want, sym);
            update(&mut row, sym);
            assert_eq!(row, want, "step {step}");
        }
    }

    fn rng(seed: &mut u64) -> u64 {
        *seed ^= *seed << 13;
        *seed ^= *seed >> 7;
        *seed ^= *seed << 17;
        *seed
    }

    /// Literal runs coded with `encode` decode run by run with `decode_run`, leaving the same
    /// model state, with a forward and a reverse-complement diagonal, without one, with a
    /// diagonal that runs out of the sequence or out of scope; and bytes that no encoder wrote
    /// decode without a panic.
    #[test]
    fn decode_matches_encode() {
        const PREFIX: usize = 6000;
        const N: usize = 60_000;
        let cases: [(Option<Diag>, Scope, u64); 7] = [
            (None, Scope::default(), 0),
            (Some(Diag { rc: false, d: 37 }), Scope::default(), 85),
            (Some(Diag { rc: false, d: 1 }), Scope::default(), 60),
            (Some(Diag { rc: true, d: (2 * PREFIX + 20_000) as i64 }), Scope::default(), 95),
            (Some(Diag { rc: false, d: (PREFIX + 500) as i64 }), Scope::default(), 30),
            (Some(Diag { rc: false, d: 3000 }), Scope { anchor_end: 2000, block_start: PREFIX as u64 }, 90),
            (Some(Diag { rc: false, d: 5 }), Scope::default(), 0),
        ];
        for (case, &(diag, scope, identity)) in cases.iter().enumerate() {
            let mut seed = 0x9E37_79B9_7F4A_7C15u64 ^ (case as u64 + 1);
            let mut cache = RepCache::default();
            cache.reset(scope);
            if let Some(d) = diag {
                cache.push(d);
            }
            // the sequence: mostly what the diagonal predicts, where it predicts anything,
            // with a skewed base composition elsewhere
            let mut s: Vec<u8> = (0..PREFIX).map(|_| (rng(&mut seed) & 3) as u8).collect();
            for pos in PREFIX..PREFIX + N {
                let pr = predict(|i| s[i], &cache, pos);
                let r = rng(&mut seed);
                let b = if pr < 4 && r % 100 < identity { pr } else if r % 7 < 3 { 0 } else { ((r >> 8) & 3) as u8 };
                s.push(b);
            }
            // run lengths, and what happens between runs (0 nothing, 1 a match, 2 a jump)
            let mut runs = Vec::new();
            let mut left = N;
            while left > 0 {
                let k = ((rng(&mut seed) % 70) as usize).min(left);
                runs.push((k, rng(&mut seed) % 3));
                left -= k;
            }
            let between = |m: &mut LitModel, what: u64| match what {
                1 => m.after_match(),
                2 => m.after_jump(),
                _ => {}
            };
            // encode
            let mut me = LitModel::new();
            let mut e = Encoder::new();
            let (mut pos, mut he) = (PREFIX, 0u64);
            for &(k, what) in &runs {
                for _ in 0..k {
                    let pr = if me.wants_pred() { predict(|i| s[i], &cache, pos) } else { 4 };
                    me.encode(&mut e, he, pr, s[pos]);
                    he = (he << 2) | s[pos] as u64;
                    pos += 1;
                }
                between(&mut me, what);
            }
            let coded = e.finish();
            // case 6: bytes that are not a coded stream at all
            let data: Vec<u8> = if case == 6 { (0..N / 3).map(|_| rng(&mut seed) as u8).collect() } else { coded.clone() };

            let mut md = LitModel::new();
            let mut d = Decoder::new(&data);
            let mut sd = s[..PREFIX].to_vec();
            sd.resize(PREFIX + N, 0);
            let (mut pos, mut hd) = (PREFIX, 0u64);
            for &(k, what) in &runs {
                hd = md.decode_run(&mut d, &mut sd[..], pos, k, hd, &cache);
                pos += k;
                between(&mut md, what);
            }
            if case == 6 {
                continue;
            }
            assert!(sd == s, "case {case}: symbols differ");
            assert_eq!(he, hd, "case {case}: history");
            assert_eq!(me.hits, md.hits, "case {case}: hit history");
            assert!(me.rows == md.rows, "case {case}: frequency table");
            assert!(me.flag == md.flag, "case {case}: hit flag");
            // the decoder read the encoder's bytes and the 4 it flushed, no more
            assert_eq!(d.state().3, coded.len(), "case {case}: bytes read");
            // the predictor was in use, and went unused, where the case means it to
            let used = md.flag.iter().any(|&v| v != 1 << 15);
            assert_eq!(used, diag.is_some(), "case {case}");
        }
    }
}
