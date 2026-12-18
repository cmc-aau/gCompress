//! Context-mixing model for literal nucleotides (2-bit symbols A=0 C=1 G=2 T=3).
//!
//! Each base is coded as two binary decisions (high bit, then low bit given the high bit),
//! i.e. three tree nodes per context. Three context models (order-`lo` direct, order-`hi`
//! hashed, order-4 direct) are mixed in the logistic domain with weights selected by tree node.
//!
//! Tables are organised in 32-byte buckets holding the four contexts that differ only in the
//! newest base, so the next base's entries can be prefetched before the current one is coded.

use super::coder::{BitIo, Logistic};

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

#[inline(always)]
fn upd(p: &mut u16, bit: u32, rate: u32) {
    if bit != 0 {
        *p += (65535 - *p) >> rate;
    } else {
        *p -= *p >> rate;
    }
}
