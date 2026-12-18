//! Context-mixing model for literal nucleotides (2-bit symbols A=0 C=1 G=2 T=3).
//!
//! Each base is coded as two binary decisions (high bit, then low bit given the high bit),
//! i.e. three tree nodes per context. Three context models (order-`lo` direct, order-`hi`
//! hashed, order-4 direct) are mixed in the logistic domain with weights selected by tree node.
//!
//! Tables are organised in 32-byte buckets holding the four contexts that differ only in the
//! newest base, so the next base's entries can be prefetched before the current one is coded.
//!
//! The model is written twice. [`LitModel::code`] is the definition: generic over the coder,
//! used by the encoder. [`LitModel::decode_run`] is the decoder's copy of the same arithmetic,
//! arranged for speed; `decode_run_matches_code` holds the two together.

use super::coder::{BitIo, Decoder, Logistic};
use super::matcher::RepCache;
use std::hint::select_unpredictable as sel;

/// Literal model sizes; stored in the gseq stream header.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LitParams {
    /// Order of the direct context (table: 4^lo entries x 8 bytes).
    pub lo: u32,
    /// Order of the hashed context.
    pub hi: u32,
    /// log2 of the hashed table's entries (x 8 bytes).
    pub hi_bits: u32,
}

impl Default for LitParams {
    fn default() -> Self {
        LitParams { lo: 8, hi: 12, hi_bits: 18 }
    }
}

impl LitParams {
    pub fn validate(&self) -> anyhow::Result<()> {
        if !(2..=13).contains(&self.lo) || !(2..=32).contains(&self.hi) || !(4..=28).contains(&self.hi_bits) {
            anyhow::bail!("invalid gseq literal model parameters {self:?}");
        }
        Ok(())
    }
}

const ORDER_O4: u32 = 4;
const RATE_LO: u32 = 4;
const RATE_HI: u32 = 4;
const RATE_O4: u32 = 6;
const LR_SHIFT: u32 = 11;
const N_IN: usize = 5;
/// Mixer weight sets: tree node x diagonal-predictor confidence bucket.
const N_WSET: usize = 3 * 20;

#[repr(C, align(32))]
#[derive(Clone, Copy)]
struct Bucket([[u16; 4]; 4]);

const INIT: Bucket = Bucket([[1 << 15; 4]; 4]);

pub struct LitModel {
    lo: Vec<Bucket>,
    hi: Vec<Bucket>,
    o4: Vec<[u16; 4]>,
    w: [[i32; N_IN]; N_WSET],
    lg: Logistic,
    /// Diagonal predictor: P(predicted bit is right) by recent hit history and tree level.
    dp: [[u16; 3]; 256],
    /// Recent prediction outcomes (1 = hit), newest in bit 0.
    hits: u32,
    lo_mask: u64,
    hi_mask: u64,
    hi_shift: u32,
}

#[inline(always)]
fn mask(sym: u32) -> u64 {
    if sym >= 32 {
        u64::MAX
    } else {
        (1u64 << (2 * sym)) - 1
    }
}

impl LitModel {
    pub fn new(p: LitParams) -> Self {
        LitModel {
            lo: vec![INIT; 1 << (2 * (p.lo - 1))],
            hi: vec![INIT; 1 << (p.hi_bits - 2)],
            o4: vec![[1 << 15; 4]; 1 << (2 * ORDER_O4)],
            w: [[22000, 22000, 22000, 0, 0]; N_WSET],
            lg: Logistic::new(),
            dp: [[1 << 15; 3]; 256],
            hits: 0,
            lo_mask: mask(p.lo - 1),
            hi_mask: mask(p.hi - 1),
            hi_shift: 64 - (p.hi_bits - 2),
        }
    }

    #[inline(always)]
    fn hi_bucket(&self, ctx: u64) -> usize {
        let h = ctx.wrapping_add(1).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        (h >> self.hi_shift) as usize
    }

    #[inline(always)]
    fn prefetch(&self, hist: u64) {
        let lo = (hist & self.lo_mask) as usize;
        let hi = self.hi_bucket(hist & self.hi_mask);
        #[cfg(target_arch = "x86_64")]
        unsafe {
            use std::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};
            _mm_prefetch(self.lo.as_ptr().add(lo) as *const i8, _MM_HINT_T0);
            _mm_prefetch(self.hi.as_ptr().add(hi) as *const i8, _MM_HINT_T0);
        }
        #[cfg(not(target_arch = "x86_64"))]
        let _ = (lo, hi);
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
    pub fn code<C: BitIo>(&mut self, c: &mut C, hist: u64, pred: u8, sym: u8) -> u8 {
        self.prefetch(hist);
        let sub = (hist & 3) as usize;
        let b_lo = ((hist >> 2) & self.lo_mask) as usize;
        let b_hi = self.hi_bucket((hist >> 2) & self.hi_mask);
        let i_o4 = (hist & mask(ORDER_O4)) as usize;
        let hctx = (self.hits & 0xFF) as usize;
        let conf = if pred < 4 { 1 + (self.hits & 0xFF).count_ones() as usize } else { 0 };
        let e1 = if pred < 4 { (pred >> 1) as i32 } else { -1 };
        let b1 = self.code_bit(c, b_lo, b_hi, sub, i_o4, 0, e1, hctx, conf, 0, ((sym >> 1) & 1) as u32);
        // second bit: after a first-bit hit the low bit completes the predicted base; after a
        // miss the same low bit means a transition (A<->G, C<->T), the commoner substitution
        let e2 = if pred < 4 { (pred & 1) as i32 } else { -1 };
        let lvl2 = if b1 as i32 == e1 { 1 } else { 2 };
        let b2 = self.code_bit(c, b_lo, b_hi, sub, i_o4, 1 + b1 as usize, e2, hctx, conf, lvl2, (sym & 1) as u32);
        let out = ((b1 << 1) | b2) as u8;
        if pred < 4 {
            self.hits = (self.hits << 1) | (out == pred) as u32;
        }
        out
    }

    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    fn code_bit<C: BitIo>(
        &mut self,
        c: &mut C,
        b_lo: usize,
        b_hi: usize,
        sub: usize,
        i_o4: usize,
        node: usize,
        expect: i32,
        hctx: usize,
        conf: usize,
        lvl: usize,
        bit: u32,
    ) -> u32 {
        let p_lo = &mut self.lo[b_lo].0[sub][node];
        let p_hi = &mut self.hi[b_hi].0[sub][node];
        let p_o4 = &mut self.o4[i_o4][node];
        let s_dp = if expect >= 0 {
            let s = self.lg.stretch((self.dp[hctx][lvl] >> 4) as u32);
            if expect == 1 {
                s
            } else {
                -s
            }
        } else {
            0
        };
        let st = [
            self.lg.stretch((*p_lo >> 4) as u32),
            self.lg.stretch((*p_hi >> 4) as u32),
            self.lg.stretch((*p_o4 >> 4) as u32),
            256,
            s_dp,
        ];
        let w = &mut self.w[node * 20 + (lvl == 2) as usize * 10 + conf];
        let mut dot: i64 = 0;
        for i in 0..N_IN {
            dot += w[i] as i64 * st[i] as i64;
        }
        let p = self.lg.squash((dot >> 16) as i32).clamp(1, 4095);
        let b = c.bit(bit, p);
        let err = ((b as i32) << 12) - p as i32;
        for i in 0..N_IN {
            w[i] += (st[i] * err) >> LR_SHIFT;
        }
        upd(p_lo, b, RATE_LO);
        upd(p_hi, b, RATE_HI);
        upd(p_o4, b, RATE_O4);
        if expect >= 0 {
            upd(&mut self.dp[hctx][lvl], (b as i32 == expect) as u32, 5);
        }
        b
    }
}

/// [`upd`] through a pointer and without a branch: the bit is close to random in novel sequence.
#[inline(always)]
unsafe fn upd_at(p: *mut u16, bit: bool, rate: u32) {
    // (65535 - v) >> rate == (65535 >> rate) - (v >> rate), so both cases of `upd` are
    // v - (v >> rate), plus 65535 >> rate for a 1. The value is read here rather than kept
    // from the mix, which would hold a register (or a stack slot) across the decode.
    let v = std::ptr::read_volatile(p);
    *p = v - (v >> rate) + (bit as u16) * (65535 >> rate);
}

/// Pointers to the model's tables, for the decode loop.
#[derive(Clone, Copy)]
struct Tabs {
    o4: *mut u16,
    w: *mut [i32; N_IN],
    dp: *mut u16,
    stretch: *const i16,
    squash: *const u16,
}

impl Tabs {
    #[inline(always)]
    unsafe fn st(&self, p: u16) -> i32 {
        *self.stretch.add((p >> 4) as usize) as i32
    }
    /// The mixed probability (12 bits) of inputs `st` under weight set `w`: the arithmetic of
    /// [`LitModel::code_bit`]. Without a prediction the fifth input is 0 and is left out.
    #[inline(always)]
    unsafe fn mix<const HAS: bool>(&self, w: *const [i32; N_IN], st: &[i32; N_IN]) -> u32 {
        let w = &*w;
        let mut dot = w[0] as i64 * st[0] as i64 + w[1] as i64 * st[1] as i64 + w[2] as i64 * st[2] as i64 + ((w[3] as i64) << 8);
        if HAS {
            dot += w[4] as i64 * st[4] as i64;
        }
        // the table holds 1..=4095, so the result needs no clamp
        *self.squash.add((((dot >> 16) as i32).clamp(-2047, 2047) + 2048) as usize) as u32
    }
}

#[inline(always)]
unsafe fn learn<const HAS: bool>(w: *mut [i32; N_IN], st: &[i32; N_IN], bit: u32, p: u32) {
    let err = ((bit as i32) << 12) - p as i32;
    let w = w as *mut i32;
    for (i, &x) in st.iter().enumerate().take(if HAS { N_IN } else { N_IN - 1 }) {
        // read again rather than keep the values loaded for the mix alive across the decode
        let q = w.add(i);
        *q = std::ptr::read_volatile(q).wrapping_add((x * err) >> LR_SHIFT);
    }
}

/// The arithmetic decoder's state in locals; [`Decoder::bit`] without a branch on the bit.
struct Arith<'a> {
    x1: u32,
    x2: u32,
    x: u32,
    data: &'a [u8],
    pos: usize,
}

impl Arith<'_> {
    #[inline(always)]
    fn bit(&mut self, p12: u32) -> u32 {
        let xmid = self.x1.wrapping_add(((self.x2 - self.x1) >> 12).wrapping_mul(p12));
        let bit = self.x <= xmid;
        self.x2 = sel(bit, xmid, self.x2);
        self.x1 = sel(bit, self.x1, xmid.wrapping_add(1));
        while (self.x1 ^ self.x2) & 0xff00_0000 == 0 {
            self.x1 <<= 8;
            self.x2 = (self.x2 << 8) | 255;
            self.x = (self.x << 8) | self.data.get(self.pos).copied().unwrap_or(0) as u32;
            self.pos += 1;
        }
        bit as u32
    }
}

/// Decode one base. `pl`, `ph` and `po` point at the four tree nodes of its three contexts;
/// `HAS` says whether there is a diagonal prediction `pred`, and `conf` is the weight-set
/// offset [`LitModel::code`] derives from it.
///
/// Both candidates for the second decision are mixed before the first is decoded: they
/// read different nodes, weight sets and predictor levels from those the first one updates.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
unsafe fn step<const HAS: bool>(t: Tabs, a: &mut Arith, pl: *mut u16, ph: *mut u16, po: *mut u16, hits: u32, conf: usize, pred: u8) -> u32 {
    let d = t.dp.add(3 * (hits & 0xFF) as usize);
    let (e1, e2) = ((pred >> 1) as u32, (pred & 1) as u32);
    let sd = |lvl: usize, e: u32| -> i32 {
        if !HAS {
            return 0;
        }
        // v if the expected bit is 1, -v if it is 0
        let v = t.st(*d.add(lvl));
        let m = e as i32 - 1;
        (v ^ m) - m
    };
    let s0 = [t.st(*pl), t.st(*ph), t.st(*po), 256, sd(0, e1)];
    let w0 = t.w.add(conf);
    let p0 = t.mix::<HAS>(w0, &s0);
    // after a first-bit hit the second decision is at level 1, otherwise at level 2
    let lv = if HAS { [1 + (e1 != 0) as usize, 1 + (e1 != 1) as usize] } else { [2, 2] };
    let ws = [t.w.add(20 + (lv[0] == 2) as usize * 10 + conf), t.w.add(40 + (lv[1] == 2) as usize * 10 + conf)];
    let ss = [[t.st(*pl.add(1)), t.st(*ph.add(1)), t.st(*po.add(1)), 256, sd(lv[0], e2)], [t.st(*pl.add(2)), t.st(*ph.add(2)), t.st(*po.add(2)), 256, sd(lv[1], e2)]];
    let ps = [t.mix::<HAS>(ws[0], &ss[0]), t.mix::<HAS>(ws[1], &ss[1])];

    let b1 = a.bit(p0);
    learn::<HAS>(w0, &s0, b1, p0);
    upd_at(pl, b1 != 0, RATE_LO);
    upd_at(ph, b1 != 0, RATE_HI);
    upd_at(po, b1 != 0, RATE_O4);
    if HAS {
        upd_at(d, b1 == e1, 5);
    }

    let k = b1 as usize;
    let p2 = sel(b1 != 0, ps[1], ps[0]);
    let b2 = a.bit(p2);
    learn::<HAS>(*ws.get_unchecked(k), ss.get_unchecked(k), b2, p2);
    upd_at(pl.add(1 + k), b2 != 0, RATE_LO);
    upd_at(ph.add(1 + k), b2 != 0, RATE_HI);
    upd_at(po.add(1 + k), b2 != 0, RATE_O4);
    if HAS {
        upd_at(d.add(*lv.get_unchecked(k)), b2 == e2, 5);
    }
    (b1 << 1) | b2
}

impl LitModel {
    /// Decode `n` literals into `s[start..start + n]` and return the history after them.
    ///
    /// This is [`LitModel::code`] called once per literal with the diagonal prediction of
    /// [`super::predict`], written for speed: the same arithmetic on the same state, so the
    /// probabilities are identical, but with the decoder's state in locals and no branch on
    /// a decoded bit.
    pub fn decode_run(&mut self, c: &mut Decoder, s: &mut [u8], start: usize, n: usize, mut hist: u64, cache: &RepCache) -> u64 {
        assert!(start <= s.len() && n <= s.len() - start);
        assert!(self.lg.stretch.len() == 4096 && self.lg.squash.len() == 4096);
        let (lo_mask, hi_mask, hi_shift) = (self.lo_mask, self.hi_mask, self.hi_shift);
        let hi_bucket = |ctx: u64| (ctx.wrapping_add(1).wrapping_mul(0x9E37_79B9_7F4A_7C15) >> hi_shift) as usize;
        let t = Tabs { o4: self.o4.as_mut_ptr() as *mut u16, w: self.w.as_mut_ptr(), dp: self.dp.as_mut_ptr() as *mut u16, stretch: self.lg.stretch.as_ptr(), squash: self.lg.squash.as_ptr() };
        let lo = self.lo.as_mut_ptr() as *mut u16;
        let hi = self.hi.as_mut_ptr() as *mut u16;
        let mut a = Arith { x1: c.x1, x2: c.x2, x: c.x, data: c.data, pos: c.pos };
        let mut hits = self.hits;
        // set bits among the last 8 and the last 16 outcomes, kept up to date below
        let (mut c8, mut c16) = ((hits & 0xFF).count_ones(), (hits & 0xFFFF).count_ones());
        // SAFETY: `lo` has `lo_mask + 1` buckets and `hi` has `2^(64 - hi_shift)` (see `new`),
        // each of 16 `u16`, so the bucket pointers are in range; `stretch` and `squash` have
        // 4,096 entries and are indexed by 12 bits; `o4` has 256 rows of 4, indexed by 8 bits;
        // `dp` has 256 rows of 3, indexed by 8 bits and a level below 3; weight sets are
        // indexed by at most 40 + 10 + 9 < N_WSET; `pos < start + n <= s.len()`.
        unsafe {
            let mut l = lo.add(16 * ((hist >> 2) & lo_mask) as usize);
            let mut h = hi.add(16 * hi_bucket((hist >> 2) & hi_mask));
            for pos in start..start + n {
                // the buckets of the next base are known before this one is decoded
                let nl = lo.add(16 * (hist & lo_mask) as usize);
                let nh = hi.add(16 * hi_bucket(hist & hi_mask));
                #[cfg(target_arch = "x86_64")]
                {
                    use std::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};
                    _mm_prefetch(nl as *const i8, _MM_HINT_T0);
                    _mm_prefetch(nh as *const i8, _MM_HINT_T0);
                }
                let sub = 4 * (hist & 3) as usize;
                let (pl, ph, po) = (l.add(sub), h.add(sub), t.o4.add(4 * (hist & 0xFF) as usize));
                let pred = if c16 > 4 { super::predict(s, cache, pos) } else { 4 };
                let out = if pred < 4 {
                    let out = step::<true>(t, &mut a, pl, ph, po, hits, 1 + c8 as usize, pred);
                    let hit = (out == pred as u32) as u32;
                    c8 = c8 + hit - ((hits >> 7) & 1);
                    c16 = c16 + hit - ((hits >> 15) & 1);
                    hits = (hits << 1) | hit;
                    out
                } else {
                    step::<false>(t, &mut a, pl, ph, po, hits, 0, 4)
                };
                *s.get_unchecked_mut(pos) = out as u8;
                hist = (hist << 2) | out as u64;
                l = nl;
                h = nh;
            }
        }
        self.hits = hits;
        (c.x1, c.x2, c.x, c.pos) = (a.x1, a.x2, a.x, a.pos);
        hist
    }
}

#[inline(always)]
fn upd(p: &mut u16, bit: u32, rate: u32) {
    if bit != 0 {
        *p += (65535 - *p) >> rate;
    } else {
        *p -= *p >> rate;
    }
}

#[cfg(test)]
mod tests {
    use super::super::coder::Encoder;
    use super::super::matcher::{Diag, Scope};
    use super::super::predict;
    use super::*;

    #[test]
    fn branchless_update_is_the_same() {
        for rate in [RATE_LO, 5, RATE_O4] {
            for v in 0..=u16::MAX {
                for bit in [0u32, 1] {
                    let (mut a, mut b) = (v, v);
                    upd(&mut a, bit, rate);
                    unsafe { upd_at(&mut b, bit != 0, rate) };
                    assert_eq!(a, b, "v={v} bit={bit} rate={rate}");
                }
            }
        }
    }

    fn rng(seed: &mut u64) -> u64 {
        *seed ^= *seed << 13;
        *seed ^= *seed >> 7;
        *seed ^= *seed << 17;
        *seed
    }

    /// Literal runs coded with `code` decode identically literal by literal with `code` and
    /// run by run with `decode_run`, leaving the same model and decoder state: with a forward
    /// and a reverse-complement diagonal, without one, with a diagonal that runs out of the
    /// sequence or out of scope, and on bytes that no encoder wrote.
    #[test]
    fn decode_run_matches_code() {
        const PREFIX: usize = 6000;
        const N: usize = 60_000;
        let lp = LitParams { lo: 6, hi: 11, hi_bits: 12 };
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
            // the sequence: mostly what the diagonal predicts, where it predicts anything
            let mut s: Vec<u8> = (0..PREFIX).map(|_| (rng(&mut seed) & 3) as u8).collect();
            for pos in PREFIX..PREFIX + N {
                let pr = predict(&s, &cache, pos);
                let b = if pr < 4 && rng(&mut seed) % 100 < identity { pr } else { (rng(&mut seed) & 3) as u8 };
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
            let mut m = LitModel::new(lp);
            let mut e = Encoder::new();
            let (mut pos, mut hist) = (PREFIX, 0u64);
            for &(k, what) in &runs {
                for _ in 0..k {
                    let pr = if m.wants_pred() { predict(&s, &cache, pos) } else { 4 };
                    m.code(&mut e, hist, pr, s[pos]);
                    hist = (hist << 2) | s[pos] as u64;
                    pos += 1;
                }
                between(&mut m, what);
            }
            let coded = e.finish();
            // case 6: bytes that are not a coded stream at all
            let data: Vec<u8> = if case == 6 { (0..N / 3).map(|_| rng(&mut seed) as u8).collect() } else { coded };

            // decode literal by literal
            let mut ma = LitModel::new(lp);
            let mut ca = Decoder::new(&data);
            let mut sa = s[..PREFIX].to_vec();
            sa.resize(PREFIX + N, 0);
            let (mut pos, mut ha) = (PREFIX, 0u64);
            for &(k, what) in &runs {
                for _ in 0..k {
                    let pr = if ma.wants_pred() { predict(&sa, &cache, pos) } else { 4 };
                    sa[pos] = ma.code(&mut ca, ha, pr, 0);
                    ha = (ha << 2) | sa[pos] as u64;
                    pos += 1;
                }
                between(&mut ma, what);
            }
            // decode run by run
            let mut mb = LitModel::new(lp);
            let mut cb = Decoder::new(&data);
            let mut sb = s[..PREFIX].to_vec();
            sb.resize(PREFIX + N, 0);
            let (mut pos, mut hb) = (PREFIX, 0u64);
            for &(k, what) in &runs {
                hb = mb.decode_run(&mut cb, &mut sb, pos, k, hb, &cache);
                pos += k;
                between(&mut mb, what);
            }

            if case != 6 {
                assert!(sa == s, "case {case}: `code` does not round-trip");
            }
            assert!(sa == sb, "case {case}: symbols differ");
            assert_eq!(ha, hb, "case {case}: history");
            assert_eq!((ca.x1, ca.x2, ca.x, ca.pos), (cb.x1, cb.x2, cb.x, cb.pos), "case {case}: decoder state");
            assert_eq!(ma.hits, mb.hits, "case {case}: hit history");
            assert!(ma.lo.iter().zip(&mb.lo).all(|(a, b)| a.0 == b.0), "case {case}: lo table");
            assert!(ma.hi.iter().zip(&mb.hi).all(|(a, b)| a.0 == b.0), "case {case}: hi table");
            assert!(ma.o4 == mb.o4, "case {case}: o4 table");
            assert!(ma.w == mb.w, "case {case}: weights");
            assert!(ma.dp == mb.dp, "case {case}: diagonal predictor");
            // the predictor was in use, and went unused, where the case means it to
            let used = mb.dp != [[1 << 15; 3]; 256];
            assert_eq!(used, diag.is_some(), "case {case}");
        }
    }
}
