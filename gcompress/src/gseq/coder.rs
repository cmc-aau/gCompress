//! Binary arithmetic coder (carry-less, 32-bit, 12-bit probabilities), adaptive bit models,
//! a number coder for lengths/distances, and logistic stretch/squash tables.
//!
//! Model code is written once against [`BitIo`], so the encoder and decoder run exactly the
//! same modelling steps: the encoder passes the real bit, the decoder ignores it and returns the
//! decoded one.

pub trait BitIo {
    /// Code one bit with probability `p12`/4096 that the bit is 1. Returns the bit.
    fn bit(&mut self, bit: u32, p12: u32) -> u32;
    /// Cost-accounting category (encoder only; no-op by default).
    fn set_cat(&mut self, _cat: usize) {}
}

pub struct Encoder {
    x1: u32,
    x2: u32,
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
        Encoder { x1: 0, x2: u32::MAX, out: Vec::new(), track: false, cat: 0, cost: [0.0; 8] }
    }
    pub fn finish(&mut self) -> Vec<u8> {
        for _ in 0..4 {
            self.out.push((self.x1 >> 24) as u8);
            self.x1 <<= 8;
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
        debug_assert!(p12 > 0 && p12 < 4096);
        if self.track {
            let p = if bit != 0 { p12 } else { 4096 - p12 };
            self.cost[self.cat] -= (p as f64 / 4096.0).log2();
        }
        let xmid = self.x1 + ((self.x2 - self.x1) >> 12) * p12;
        if bit != 0 {
            self.x2 = xmid;
        } else {
            self.x1 = xmid + 1;
        }
        while (self.x1 ^ self.x2) & 0xff00_0000 == 0 {
            self.out.push((self.x2 >> 24) as u8);
            self.x1 <<= 8;
            self.x2 = (self.x2 << 8) | 255;
        }
        bit
    }
}

pub struct Decoder<'a> {
    pub(super) x1: u32,
    pub(super) x2: u32,
    pub(super) x: u32,
    pub(super) data: &'a [u8],
    pub(super) pos: usize,
}

impl<'a> Decoder<'a> {
    pub fn new(data: &'a [u8]) -> Self {
        let mut d = Decoder { x1: 0, x2: u32::MAX, x: 0, data, pos: 0 };
        for _ in 0..4 {
            d.x = (d.x << 8) | d.next() as u32;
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
}

impl BitIo for Decoder<'_> {
    #[inline(always)]
    fn bit(&mut self, _bit: u32, p12: u32) -> u32 {
        let xmid = self.x1 + ((self.x2 - self.x1) >> 12) * p12;
        let bit = self.x <= xmid;
        // no branch on the decoded bit: it is the one thing here that cannot be predicted
        self.x2 = std::hint::select_unpredictable(bit, xmid, self.x2);
        self.x1 = std::hint::select_unpredictable(bit, self.x1, xmid.wrapping_add(1));
        let bit = bit as u32;
        while (self.x1 ^ self.x2) & 0xff00_0000 == 0 {
            self.x1 <<= 8;
            self.x2 = (self.x2 << 8) | 255;
            self.x = (self.x << 8) | self.next() as u32;
        }
        bit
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

/// Logistic domain helpers (lpaq-style): stretch(p) = ln(p/(1-p)) scaled by 256,
/// squash its inverse; p in 12-bit units.
pub struct Logistic {
    pub(super) stretch: Vec<i16>,
    pub(super) squash: Vec<u16>,
}

impl Logistic {
    pub fn new() -> Self {
        let mut squash = vec![0u16; 4096];
        for (i, s) in squash.iter_mut().enumerate() {
            let d = i as f64 - 2048.0;
            let v = 4096.0 / (1.0 + (-d / 256.0).exp());
            *s = v.round().clamp(1.0, 4095.0) as u16;
        }
        // stretch = inverse of squash
        let mut stretch = vec![0i16; 4096];
        let mut pi = 0usize;
        for x in -2047i32..=2047 {
            let v = squash[(x + 2048) as usize] as usize;
            for s in stretch.iter_mut().take(v + 1).skip(pi) {
                *s = x as i16;
            }
            pi = v + 1;
        }
        for s in stretch.iter_mut().skip(pi) {
            *s = 2047;
        }
        Logistic { stretch, squash }
    }
    #[inline(always)]
    pub fn stretch(&self, p12: u32) -> i32 {
        self.stretch[p12 as usize] as i32
    }
    #[inline(always)]
    pub fn squash(&self, d: i32) -> u32 {
        self.squash[(d.clamp(-2047, 2047) + 2048) as usize] as u32
    }
}

impl Default for Logistic {
    fn default() -> Self {
        Self::new()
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

    #[test]
    fn logistic() {
        let l = Logistic::new();
        for p in [1u32, 100, 2048, 4000, 4095] {
            let s = l.stretch(p);
            let q = l.squash(s) as i32;
            assert!((q - p as i32).abs() <= 1 + p as i32 / 50, "p={p} s={s} q={q}");
        }
        assert_eq!(l.squash(0), 2048);
    }
}
