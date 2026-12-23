//! MD5 of several buffers at once.
//!
//! MD5 has a serial dependency from one step to the next, so one buffer cannot be hashed
//! faster by a wider CPU. Eight buffers can: with AVX2 each 32-bit lane of a 256-bit register
//! carries the state of a different buffer. A lane that finishes its buffer takes the next
//! one, so all eight stay busy until the queue is empty. Without AVX2 the buffers are hashed
//! one by one. The digests are identical to [`crate::pack::md5_of`] either way.

/// MD5 digests of `bufs`, in the same order.
pub fn md5_many(bufs: &[&[u8]]) -> Vec<[u8; 16]> {
    #[cfg(target_arch = "x86_64")]
    {
        if bufs.len() >= 2 && std::arch::is_x86_feature_detected!("avx2") {
            // The one other `unsafe` in gCompress (see `crate::hint`): Rust requires it to call
            // code compiled for a CPU feature that the build does not assume.
            #[allow(unsafe_code)]
            // SAFETY: AVX2 was just detected. Everything in `avx2` is safe code.
            return unsafe { avx2::md5_many(bufs) };
        }
    }
    bufs.iter().map(|b| crate::pack::md5_of(b)).collect()
}

#[cfg(target_arch = "x86_64")]
mod avx2 {
    use std::arch::x86_64::*;

    const LANES: usize = 8;
    const IV: [u32; 4] = [0x6745_2301, 0xefcd_ab89, 0x98ba_dcfe, 0x1032_5476];
    #[rustfmt::skip]
    const K: [u32; 64] = [
        0xd76aa478, 0xe8c7b756, 0x242070db, 0xc1bdceee, 0xf57c0faf, 0x4787c62a, 0xa8304613, 0xfd469501,
        0x698098d8, 0x8b44f7af, 0xffff5bb1, 0x895cd7be, 0x6b901122, 0xfd987193, 0xa679438e, 0x49b40821,
        0xf61e2562, 0xc040b340, 0x265e5a51, 0xe9b6c7aa, 0xd62f105d, 0x02441453, 0xd8a1e681, 0xe7d3fbc8,
        0x21e1cde6, 0xc33707d6, 0xf4d50d87, 0x455a14ed, 0xa9e3e905, 0xfcefa3f8, 0x676f02d9, 0x8d2a4c8a,
        0xfffa3942, 0x8771f681, 0x6d9d6122, 0xfde5380c, 0xa4beea44, 0x4bdecfa9, 0xf6bb4b60, 0xbebfbc70,
        0x289b7ec6, 0xeaa127fa, 0xd4ef3085, 0x04881d05, 0xd9d4d039, 0xe6db99e5, 0x1fa27cf8, 0xc4ac5665,
        0xf4292244, 0x432aff97, 0xab9423a7, 0xfc93a039, 0x655b59c3, 0x8f0ccc92, 0xffeff47d, 0x85845dd1,
        0x6fa87e4f, 0xfe2ce6e0, 0xa3014314, 0x4e0811a1, 0xf7537e82, 0xbd3af235, 0x2ad7d2bb, 0xeb86d391,
    ];

    /// What a lane reads next: `blocks` 64-byte blocks at `ptr`.
    #[derive(Clone, Copy)]
    struct Lane<'a> {
        data: &'a [u8],
        off: usize,
        blocks: usize,
        /// Index of the buffer being hashed, or `usize::MAX` for an idle lane.
        msg: usize,
        /// The padded tail of the buffer has still to be hashed.
        tail_pending: bool,
    }

    /// The last partial block of a message, padded: one or two blocks.
    struct Tail {
        bytes: [u8; 128],
        blocks: usize,
    }

    fn tail_of(m: &[u8]) -> Tail {
        let rest = &m[m.len() / 64 * 64..];
        let mut bytes = [0u8; 128];
        bytes[..rest.len()].copy_from_slice(rest);
        bytes[rest.len()] = 0x80;
        let blocks = if rest.len() < 56 { 1 } else { 2 };
        bytes[blocks * 64 - 8..blocks * 64].copy_from_slice(&((m.len() as u64).wrapping_mul(8)).to_le_bytes());
        Tail { bytes, blocks }
    }

    /// Word `j` of the block of each lane, lane `l` in element `l`: an 8x8 transpose of the
    /// sixteen 256-bit halves of the eight blocks.
    #[inline]
    #[target_feature(enable = "avx2")]
    fn load32(b: &[u8; 32]) -> __m256i {
        let w = |i: usize| i32::from_le_bytes([b[4 * i], b[4 * i + 1], b[4 * i + 2], b[4 * i + 3]]);
        _mm256_setr_epi32(w(0), w(1), w(2), w(3), w(4), w(5), w(6), w(7))
    }

    #[inline]
    #[target_feature(enable = "avx2")]
    fn load_words(blocks: [&[u8; 64]; LANES]) -> [__m256i; 16] {
        let mut w = [_mm256_setzero_si256(); 16];
        for half in 0..2 {
            let r: [__m256i; 8] = std::array::from_fn(|l| load32(blocks[l][32 * half..32 * half + 32].try_into().unwrap()));
            let t0 = _mm256_unpacklo_epi32(r[0], r[1]);
            let t1 = _mm256_unpackhi_epi32(r[0], r[1]);
            let t2 = _mm256_unpacklo_epi32(r[2], r[3]);
            let t3 = _mm256_unpackhi_epi32(r[2], r[3]);
            let t4 = _mm256_unpacklo_epi32(r[4], r[5]);
            let t5 = _mm256_unpackhi_epi32(r[4], r[5]);
            let t6 = _mm256_unpacklo_epi32(r[6], r[7]);
            let t7 = _mm256_unpackhi_epi32(r[6], r[7]);
            let u0 = _mm256_unpacklo_epi64(t0, t2);
            let u1 = _mm256_unpackhi_epi64(t0, t2);
            let u2 = _mm256_unpacklo_epi64(t1, t3);
            let u3 = _mm256_unpackhi_epi64(t1, t3);
            let u4 = _mm256_unpacklo_epi64(t4, t6);
            let u5 = _mm256_unpackhi_epi64(t4, t6);
            let u6 = _mm256_unpacklo_epi64(t5, t7);
            let u7 = _mm256_unpackhi_epi64(t5, t7);
            let o = 8 * half;
            w[o] = _mm256_permute2x128_si256(u0, u4, 0x20);
            w[o + 1] = _mm256_permute2x128_si256(u1, u5, 0x20);
            w[o + 2] = _mm256_permute2x128_si256(u2, u6, 0x20);
            w[o + 3] = _mm256_permute2x128_si256(u3, u7, 0x20);
            w[o + 4] = _mm256_permute2x128_si256(u0, u4, 0x31);
            w[o + 5] = _mm256_permute2x128_si256(u1, u5, 0x31);
            w[o + 6] = _mm256_permute2x128_si256(u2, u6, 0x31);
            w[o + 7] = _mm256_permute2x128_si256(u3, u7, 0x31);
        }
        w
    }

    /// One MD5 compression of eight blocks. The 64 steps are written out so that every shift
    /// count and message index is a constant.
    #[inline]
    #[target_feature(enable = "avx2")]
    fn compress(st: &mut [__m256i; 4], w: &[__m256i; 16]) {
        let ones = _mm256_set1_epi32(-1);
        let [mut a, mut b, mut c, mut d] = *st;
        macro_rules! f {
            ($b:ident, $c:ident, $d:ident) => {
                _mm256_xor_si256($d, _mm256_and_si256($b, _mm256_xor_si256($c, $d)))
            };
        }
        macro_rules! g {
            ($b:ident, $c:ident, $d:ident) => {
                _mm256_xor_si256($c, _mm256_and_si256($d, _mm256_xor_si256($b, $c)))
            };
        }
        macro_rules! h {
            ($b:ident, $c:ident, $d:ident) => {
                _mm256_xor_si256(_mm256_xor_si256($b, $c), $d)
            };
        }
        macro_rules! i {
            ($b:ident, $c:ident, $d:ident) => {
                _mm256_xor_si256($c, _mm256_or_si256($b, _mm256_xor_si256($d, ones)))
            };
        }
        macro_rules! step {
            ($f:ident, $a:ident, $b:ident, $c:ident, $d:ident, $k:literal, $m:literal, $s:literal) => {{
                let t = _mm256_add_epi32(_mm256_add_epi32($a, $f!($b, $c, $d)), _mm256_add_epi32(_mm256_set1_epi32(K[$k] as i32), w[$m]));
                $a = _mm256_add_epi32($b, _mm256_or_si256(_mm256_slli_epi32::<$s>(t), _mm256_srli_epi32::<{ 32 - $s }>(t)));
            }};
        }
        step!(f, a, b, c, d, 0, 0, 7);
        step!(f, d, a, b, c, 1, 1, 12);
        step!(f, c, d, a, b, 2, 2, 17);
        step!(f, b, c, d, a, 3, 3, 22);
        step!(f, a, b, c, d, 4, 4, 7);
        step!(f, d, a, b, c, 5, 5, 12);
        step!(f, c, d, a, b, 6, 6, 17);
        step!(f, b, c, d, a, 7, 7, 22);
        step!(f, a, b, c, d, 8, 8, 7);
        step!(f, d, a, b, c, 9, 9, 12);
        step!(f, c, d, a, b, 10, 10, 17);
        step!(f, b, c, d, a, 11, 11, 22);
        step!(f, a, b, c, d, 12, 12, 7);
        step!(f, d, a, b, c, 13, 13, 12);
        step!(f, c, d, a, b, 14, 14, 17);
        step!(f, b, c, d, a, 15, 15, 22);
        step!(g, a, b, c, d, 16, 1, 5);
        step!(g, d, a, b, c, 17, 6, 9);
        step!(g, c, d, a, b, 18, 11, 14);
        step!(g, b, c, d, a, 19, 0, 20);
        step!(g, a, b, c, d, 20, 5, 5);
        step!(g, d, a, b, c, 21, 10, 9);
        step!(g, c, d, a, b, 22, 15, 14);
        step!(g, b, c, d, a, 23, 4, 20);
        step!(g, a, b, c, d, 24, 9, 5);
        step!(g, d, a, b, c, 25, 14, 9);
        step!(g, c, d, a, b, 26, 3, 14);
        step!(g, b, c, d, a, 27, 8, 20);
        step!(g, a, b, c, d, 28, 13, 5);
        step!(g, d, a, b, c, 29, 2, 9);
        step!(g, c, d, a, b, 30, 7, 14);
        step!(g, b, c, d, a, 31, 12, 20);
        step!(h, a, b, c, d, 32, 5, 4);
        step!(h, d, a, b, c, 33, 8, 11);
        step!(h, c, d, a, b, 34, 11, 16);
        step!(h, b, c, d, a, 35, 14, 23);
        step!(h, a, b, c, d, 36, 1, 4);
        step!(h, d, a, b, c, 37, 4, 11);
        step!(h, c, d, a, b, 38, 7, 16);
        step!(h, b, c, d, a, 39, 10, 23);
        step!(h, a, b, c, d, 40, 13, 4);
        step!(h, d, a, b, c, 41, 0, 11);
        step!(h, c, d, a, b, 42, 3, 16);
        step!(h, b, c, d, a, 43, 6, 23);
        step!(h, a, b, c, d, 44, 9, 4);
        step!(h, d, a, b, c, 45, 12, 11);
        step!(h, c, d, a, b, 46, 15, 16);
        step!(h, b, c, d, a, 47, 2, 23);
        step!(i, a, b, c, d, 48, 0, 6);
        step!(i, d, a, b, c, 49, 7, 10);
        step!(i, c, d, a, b, 50, 14, 15);
        step!(i, b, c, d, a, 51, 5, 21);
        step!(i, a, b, c, d, 52, 12, 6);
        step!(i, d, a, b, c, 53, 3, 10);
        step!(i, c, d, a, b, 54, 10, 15);
        step!(i, b, c, d, a, 55, 1, 21);
        step!(i, a, b, c, d, 56, 8, 6);
        step!(i, d, a, b, c, 57, 15, 10);
        step!(i, c, d, a, b, 58, 6, 15);
        step!(i, b, c, d, a, 59, 13, 21);
        step!(i, a, b, c, d, 60, 4, 6);
        step!(i, d, a, b, c, 61, 11, 10);
        step!(i, c, d, a, b, 62, 2, 15);
        step!(i, b, c, d, a, 63, 9, 21);
        st[0] = _mm256_add_epi32(st[0], a);
        st[1] = _mm256_add_epi32(st[1], b);
        st[2] = _mm256_add_epi32(st[2], c);
        st[3] = _mm256_add_epi32(st[3], d);
    }

    #[target_feature(enable = "avx2")]
    pub fn md5_many(bufs: &[&[u8]]) -> Vec<[u8; 16]> {
        let tails: Vec<Tail> = bufs.iter().map(|m| tail_of(m)).collect();
        many(bufs, &tails)
    }

    #[target_feature(enable = "avx2")]
    fn many<'t>(bufs: &[&'t [u8]], tails: &'t [Tail]) -> Vec<[u8; 16]> {
        static ZERO: [u8; 64] = [0; 64];
        // longest first, so the lanes run out of work at about the same time
        let mut order: Vec<usize> = (0..bufs.len()).collect();
        order.sort_unstable_by_key(|&i| std::cmp::Reverse(bufs[i].len()));
        let mut queue = order.into_iter();
        let mut out = vec![[0u8; 16]; bufs.len()];
        let idle = Lane { data: &ZERO, off: 0, blocks: usize::MAX, msg: usize::MAX, tail_pending: false };
        let mut lanes = [idle; LANES];
        // the state of lane `l` is element `l` of each of the four words
        let mut state = [[0u32; LANES]; 4];
        let mut active = 0usize;
        // start a lane on the next message of the queue, or leave it idle
        let mut refill = |lane: &mut Lane<'t>, state: &mut [[u32; LANES]; 4], l: usize| -> bool {
            let Some(i) = queue.next() else {
                *lane = idle;
                return false;
            };
            for (w, iv) in state.iter_mut().zip(IV) {
                w[l] = iv;
            }
            let full = bufs[i].len() / 64;
            *lane = if full > 0 {
                Lane { data: bufs[i], off: 0, blocks: full, msg: i, tail_pending: true }
            } else {
                Lane { data: &tails[i].bytes, off: 0, blocks: tails[i].blocks, msg: i, tail_pending: false }
            };
            true
        };
        for (l, lane) in lanes.iter_mut().enumerate() {
            active += refill(lane, &mut state, l) as usize;
        }
        while active > 0 {
            // every lane has at least `run` blocks in a row: hash them without looking at the lanes
            let run = lanes.iter().map(|x| x.blocks).min().unwrap();
            let mut st: [__m256i; 4] = std::array::from_fn(|k| {
                let s = state[k].map(|v| v as i32);
                _mm256_setr_epi32(s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7])
            });
            let mut offs: [usize; LANES] = std::array::from_fn(|l| lanes[l].off);
            let stride: [usize; LANES] = std::array::from_fn(|l| if lanes[l].msg == usize::MAX { 0 } else { 64 });
            for _ in 0..run {
                let w = load_words(std::array::from_fn(|l| lanes[l].data[offs[l]..offs[l] + 64].try_into().unwrap()));
                compress(&mut st, &w);
                for l in 0..LANES {
                    offs[l] += stride[l];
                }
            }
            for k in 0..4 {
                let v = st[k];
                state[k] = [
                    _mm256_extract_epi32::<0>(v) as u32, _mm256_extract_epi32::<1>(v) as u32, _mm256_extract_epi32::<2>(v) as u32, _mm256_extract_epi32::<3>(v) as u32,
                    _mm256_extract_epi32::<4>(v) as u32, _mm256_extract_epi32::<5>(v) as u32, _mm256_extract_epi32::<6>(v) as u32, _mm256_extract_epi32::<7>(v) as u32,
                ];
            }
            for l in 0..LANES {
                let lane = &mut lanes[l];
                if lane.msg == usize::MAX {
                    continue;
                }
                lane.off = offs[l];
                lane.blocks -= run;
                if lane.blocks > 0 {
                    continue;
                }
                if lane.tail_pending {
                    let t = &tails[lane.msg];
                    *lane = Lane { data: &t.bytes, off: 0, blocks: t.blocks, msg: lane.msg, tail_pending: false };
                    continue;
                }
                for k in 0..4 {
                    out[lane.msg][4 * k..4 * k + 4].copy_from_slice(&state[k][l].to_le_bytes());
                }
                active -= 1;
                active += refill(lane, &mut state, l) as usize;
            }
        }
        out
    }
}

/// An MD5 in hexadecimal.
pub fn hex(md5: &[u8; 16]) -> String {
    const DIGITS: &[u8; 16] = b"0123456789abcdef";
    md5.iter().flat_map(|b| [DIGITS[usize::from(b >> 4)] as char, DIGITS[usize::from(b & 15)] as char]).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hexadecimal() {
        let md5: [u8; 16] = std::array::from_fn(|i| (i * 17 + usize::from(i == 3)) as u8);
        assert_eq!(hex(&md5), md5.iter().map(|b| format!("{b:02x}")).collect::<String>());
    }

    #[test]
    fn matches_single_buffer_md5() {
        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let data: Vec<u8> = (0..300_000).map(|_| next() as u8).collect();
        // every length around the padding boundaries, alone and in groups of every size
        let mut lens: Vec<usize> = (0..200).collect();
        lens.extend([255, 256, 257, 4095, 4096, 65_535, 65_536, 65_537, 123_456, 300_000]);
        for _ in 0..60 {
            lens.push(next() as usize % 20_000);
        }
        let bufs: Vec<&[u8]> = lens.iter().enumerate().map(|(i, &n)| &data[i % 97..i % 97 + n.min(data.len() - 97)]).collect();
        let expect: Vec<[u8; 16]> = bufs.iter().map(|b| crate::pack::md5_of(b)).collect();
        assert_eq!(md5_many(&bufs), expect);
        for n in [0, 1, 2, 3, 7, 8, 9, 15, 16, 17, 33] {
            assert_eq!(md5_many(&bufs[..n]), expect[..n], "{n} buffers");
            assert_eq!(md5_many(&bufs[bufs.len() - n..]), expect[bufs.len() - n..], "last {n} buffers");
        }
        assert_eq!(md5_many(&[b"abc".as_slice(), b"".as_slice()])[0], [0x90, 0x01, 0x50, 0x98, 0x3c, 0xd2, 0x4f, 0xb0, 0xd6, 0x96, 0x3f, 0x7d, 0x28, 0xe1, 0x7f, 0x72]);
    }
}
