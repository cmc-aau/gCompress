//! Range coder (carry-less, 32-bit, 12-bit frequencies), adaptive bit models and a number
//! coder for lengths/distances.
//!
//! The coder codes a symbol as a slice `[cum, cum + freq)` of 4,096; a bit is the two-symbol
//! case. It is Subbotin's carry-less range coder: when the range gets small while the top
//! bytes of its two ends still differ, the range is cut back to the next 2^16 boundary, so no
//! carry ever reaches bytes already written. The last symbol of a distribution takes all of
//! the range above its start, so nothing is lost to rounding there.
//!
//! Model code for bits is written once against [`BitIo`], so the encoder and decoder run
//! exactly the same modelling steps: the encoder passes the real bit, the decoder ignores it
//! and returns the decoded one.

pub trait BitIo {
    /// Code one bit with probability `p12`/4096 that the bit is 1. Returns the bit.
    fn bit(&mut self, bit: u32, p12: u32) -> u32;
    /// Cost-accounting category (encoder only; no-op by default).
    fn set_cat(&mut self, _cat: usize) {}
}

/// Frequencies are in units of 1/4096.
pub const FREQ_BITS: u32 = 12;
const TOTAL: u32 = 1 << FREQ_BITS;
const TOP: u32 = 1 << 24;
const BOT: u32 = 1 << 16;

pub struct Encoder {
    low: u32,
    range: u32,
    pub out: Vec<u8>,
    /// Optional cost accounting (bits per category) for development.
    pub track: bool,
    pub cat: usize,
    pub cost: [f64; 8],
}

impl Default for Encoder {
    fn default() -> Self {
        Self::new()
    }
}

impl Encoder {
    pub fn new() -> Self {
        Encoder { low: 0, range: u32::MAX, out: Vec::new(), track: false, cat: 0, cost: [0.0; 8] }
    }

    /// Code the symbol that has `[cum, cum + freq)` of the 4,096: `freq > 0`, and
    /// `cum + freq == 4096` for the last symbol of the distribution.
    #[inline(always)]
    pub fn encode(&mut self, cum: u32, freq: u32) {
        debug_assert!(freq > 0 && cum + freq <= TOTAL);
        if self.track {
            self.cost[self.cat] -= (freq as f64 / TOTAL as f64).log2();
        }
        let r = self.range >> FREQ_BITS;
        let start = r * cum;
        self.low = self.low.wrapping_add(start);
        self.range = if cum + freq == TOTAL { self.range - start } else { r * freq };
        self.norm();
    }

    #[inline(always)]
    fn norm(&mut self) {
        loop {
            if (self.low ^ self.low.wrapping_add(self.range)) >= TOP {
                if self.range >= BOT {
                    break;
                }
                self.range = self.low.wrapping_neg() & (BOT - 1);
            }
            self.out.push((self.low >> 24) as u8);
            self.low <<= 8;
            self.range <<= 8;
        }
    }

    pub fn finish(&mut self) -> Vec<u8> {
        for _ in 0..4 {
            self.out.push((self.low >> 24) as u8);
            self.low <<= 8;
        }
        std::mem::take(&mut self.out)
    }
}

impl BitIo for Encoder {
    fn set_cat(&mut self, cat: usize) {
        self.cat = cat;
    }
    #[inline(always)]
    fn bit(&mut self, bit: u32, p12: u32) -> u32 {
        debug_assert!(p12 > 0 && p12 < TOTAL);
        // a 1 is the symbol [0, p12), a 0 the symbol [p12, 4096)
        if bit != 0 {
            self.encode(0, p12);
        } else {
            self.encode(p12, TOTAL - p12);
        }
        bit
    }
}

#[derive(Clone, Copy)]
pub struct Decoder<'a> {
    pub(super) low: u32,
    pub(super) range: u32,
    pub(super) code: u32,
    data: &'a [u8],
    pos: usize,
}

impl<'a> Decoder<'a> {
    pub fn new(data: &'a [u8]) -> Self {
        let mut d = Decoder { low: 0, range: u32::MAX, code: 0, data, pos: 0 };
        for _ in 0..4 {
            d.code = (d.code << 8) | d.next() as u32;
        }
        d
    }
    #[inline(always)]
    fn next(&mut self) -> u8 {
        let b = self.data.get(self.pos).copied().unwrap_or(0);
        self.pos += 1;
        b
    }
    /// True if the decoder consumed more bytes than were present (corrupt input).
    pub fn overrun(&self) -> bool {
        self.pos > self.data.len() + 4
    }
    /// The encoder's [`Encoder::norm`], reading a byte for each one it wrote.
    #[inline(always)]
    pub(super) fn norm(&mut self) {
        loop {
            if (self.low ^ self.low.wrapping_add(self.range)) >= TOP {
                if self.range >= BOT {
                    break;
                }
                self.range = self.low.wrapping_neg() & (BOT - 1);
            }
            self.code = (self.code << 8) | self.next() as u32;
            self.low <<= 8;
            self.range <<= 8;
        }
    }
    /// The offset of the code value in the range, and the range's unit for 1/4096.
    #[inline(always)]
    pub(super) fn target(&self) -> (u32, u32) {
        (self.code.wrapping_sub(self.low), self.range >> FREQ_BITS)
    }
    /// Take the symbol whose slice of the range is `[start, end)` (in range units, from
    /// [`Decoder::target`]); `last` says it is the distribution's last symbol.
    #[inline(always)]
    pub(super) fn take(&mut self, start: u32, end: u32, last: bool) {
        self.low = self.low.wrapping_add(start);
        self.range = if last { self.range - start } else { end - start };
        self.norm();
    }
    #[cfg(test)]
    pub(super) fn state(&self) -> (u32, u32, u32, usize) {
        (self.low, self.range, self.code, self.pos)
    }
}

impl BitIo for Decoder<'_> {
    #[inline(always)]
    fn bit(&mut self, _bit: u32, p12: u32) -> u32 {
        let (x, r) = self.target();
        let bound = r * p12;
        let bit = x < bound;
        // no branch on the decoded bit: it is the one thing here that cannot be predicted
        self.low = self.low.wrapping_add(std::hint::select_unpredictable(bit, 0, bound));
        self.range = std::hint::select_unpredictable(bit, bound, self.range - bound);
        self.norm();
        bit as u32
    }
}

/// Adaptive probability (16-bit, probability of a 1).
#[derive(Clone, Copy)]
pub struct Bm(pub u16);

impl Default for Bm {
    fn default() -> Self {
        Bm(1 << 15)
    }
}

impl Bm {
    #[inline(always)]
    pub fn p12(self) -> u32 {
        ((self.0 >> 4) as u32).clamp(1, 4095)
    }
    #[inline(always)]
    pub fn update(&mut self, bit: u32, rate: u32) {
        // towards 65535 for a 1 and towards 0 for a 0, without a branch on the bit:
        // (65535 - p) >> rate == (65535 >> rate) - (p >> rate)
        debug_assert!(bit <= 1);
        self.0 = self.0 - (self.0 >> rate) + bit as u16 * (65535 >> rate);
    }
    #[inline(always)]
    pub fn code<C: BitIo>(&mut self, c: &mut C, bit: u32) -> u32 {
        let b = c.bit(bit, self.p12());
        self.update(b, 4);
        b
    }
}

/// Codes non-negative integers: 6-bit bucket floor(log2(v+1)) via a bit tree, then the top
/// mantissa bits adaptively (per bucket) and the remaining bits flat.
#[derive(Clone)]
pub struct NumCoder {
    bucket: [Bm; 128],
    mant: Vec<[Bm; 16]>,
}

impl Default for NumCoder {
    fn default() -> Self {
        NumCoder { bucket: [Bm::default(); 128], mant: vec![[Bm::default(); 16]; 64] }
    }
}

impl NumCoder {
    pub fn code<C: BitIo>(&mut self, c: &mut C, v: u64) -> u64 {
        let x = v.wrapping_add(1);
        let b_enc = if x == 0 { 63 } else { 63 - x.leading_zeros() };
        let mut node = 1usize;
        let mut b = 0u32;
        for i in (0..6).rev() {
            let bit = self.bucket[node].code(c, (b_enc >> i) & 1);
            node = node * 2 + bit as usize;
            b = b * 2 + bit;
        }
        let top = b.min(4);
        let mut m = 0u64;
        let mut node = 1usize;
        for i in 0..top {
            let shift = b - 1 - i;
            let bit = self.mant[b as usize][node].code(c, ((x >> shift) & 1) as u32);
            node = node * 2 + bit as usize;
            m = m * 2 + bit as u64;
        }
        for i in top..b {
            let shift = b - 1 - i;
            let bit = c.bit(((x >> shift) & 1) as u32, 2048);
            m = m * 2 + bit as u64;
        }
        ((1u64 << b) | m).wrapping_sub(1)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coder_roundtrip() {
        let mut seed = 12345u64;
        let mut bits = Vec::new();
        let mut probs = Vec::new();
        for _ in 0..200_000 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let p = ((seed >> 33) % 4095 + 1) as u32;
            let r = ((seed >> 20) % 4096) as u32;
            bits.push((r < p) as u32);
            probs.push(p);
        }
        let mut e = Encoder::new();
        for (&b, &p) in bits.iter().zip(&probs) {
            e.bit(b, p);
        }
        let out = e.finish();
        let mut d = Decoder::new(&out);
        for (&b, &p) in bits.iter().zip(&probs) {
            assert_eq!(d.bit(0, p), b);
        }
    }

    #[test]
    fn bm_update_matches_its_definition() {
        for rate in 1..=8u32 {
            for v in 0..=u16::MAX {
                for bit in [0u32, 1] {
                    let want = if bit != 0 { v + ((65535 - v) >> rate) } else { v - (v >> rate) };
                    let mut b = Bm(v);
                    b.update(bit, rate);
                    assert_eq!(b.0, want, "v={v} bit={bit} rate={rate}");
                }
            }
        }
    }

    #[test]
    fn numcoder_roundtrip() {
        let vals: Vec<u64> = vec![0, 1, 2, 3, 7, 8, 100, 12345, 1 << 31, (1 << 40) + 17, u64::MAX - 1];
        let mut e = Encoder::new();
        let mut nc = NumCoder::default();
        for &v in &vals {
            assert_eq!(nc.code(&mut e, v), v);
        }
        let out = e.finish();
        let mut d = Decoder::new(&out);
        let mut nc = NumCoder::default();
        for &v in &vals {
            assert_eq!(nc.code(&mut d, 0), v);
        }
    }
}
