//! A gzip encoder for genome FASTA.
//!
//! Deflate's match search finds little in DNA: most of what it saves is the two bits per base of
//! the Huffman code, and the short chance matches it takes instead cost more than they save. This
//! encoder writes literals with a Huffman code per block, and matches only for runs of one byte
//! (gaps of N). On bacterial genomes the files are smaller than zlib's level 9 and are written
//! tens of times faster than level 6. The output is an ordinary gzip member.

/// Whether this encoder makes a smaller file than zlib of `fasta`. It takes no matches between
/// headers, so a genome in very many short contigs is better left to zlib: over 197 genomes of
/// R232 the two are even where headers are 2% of the file, and zlib's is up to 17% smaller beyond.
pub fn suits(fasta: &[u8]) -> bool {
    let most = fasta.len() / 50;
    let mut headers = 0;
    let mut at = 0;
    while let Some(i) = memchr::memchr(b'>', &fasta[at..]) {
        let from = at + i;
        at = memchr::memchr(b'\n', &fasta[from..]).map_or(fasta.len(), |n| from + n);
        headers += at - from;
        if headers > most {
            return false;
        }
    }
    true
}

const BLOCK: usize = 128 << 10;
/// Literal codes of up to 14 bits: four of them and seven left-over bits fit in a word.
const MAX_LEN: u8 = 14;
const MIN_RUN: usize = 8;

/// Call `lit` for each group of literals and `run` for each run of 3 to 258 copies of the byte
/// before it.
#[inline(always)]
fn tokens<S>(d: &[u8], s: &mut S, mut lit: impl FnMut(&mut S, &[u8]), mut run: impl FnMut(&mut S, usize)) {
    let mut i = 0;
    while i + 8 <= d.len() {
        let c: &[u8; 8] = d[i..i + 8].try_into().unwrap();
        let w = u64::from_le_bytes(*c);
        if w != w.rotate_left(8) {
            lit(s, c);
            i += 8;
            continue;
        }
        let b = c[0];
        let n = d[i..].iter().take_while(|&&x| x == b).count();
        lit(s, &c[..1]);
        let mut left = n - 1;
        while left >= MIN_RUN - 1 {
            let l = left.min(258);
            run(s, l);
            left -= l;
        }
        i += n - left;
    }
    for k in i..d.len() {
        lit(s, &d[k..k + 1]);
    }
}

/// Deflate's code, extra bits and their value for a match of `len`.
fn len_code(len: usize) -> (usize, u32, u32) {
    if len == 258 {
        return (285, 0, 0);
    }
    let l = len as u32 - 3;
    if l < 8 {
        return (257 + l as usize, 0, 0);
    }
    let e = 29 - l.leading_zeros();
    (257 + (4 * e + 4 + ((l >> e) & 3)) as usize, e, l & ((1 << e) - 1))
}

/// Huffman code lengths of at most `max` bits.
fn lengths(freq: &[u32], max: u8) -> Vec<u8> {
    let mut f: Vec<u64> = freq.iter().map(|&x| x as u64).collect();
    loop {
        let mut leaves: Vec<(u64, usize)> = f.iter().enumerate().filter(|x| *x.1 > 0).map(|(i, &x)| (x, i)).collect();
        leaves.sort_unstable();
        let n = leaves.len();
        let mut out = vec![0u8; freq.len()];
        if n == 1 {
            out[leaves[0].1] = 1;
            return out;
        }
        // two queues: the leaves, and the inner nodes in the order they are made
        let mut weight: Vec<u64> = leaves.iter().map(|x| x.0).collect();
        let mut parent = vec![0usize; 2 * n - 1];
        let (mut a, mut b) = (0, n);
        for node in n..2 * n - 1 {
            let mut w = 0;
            for _ in 0..2 {
                let k = if a < n && (b >= node || weight[a] <= weight[b]) { &mut a } else { &mut b };
                w += weight[*k];
                parent[*k] = node;
                *k += 1;
            }
            weight.push(w);
        }
        let mut depth = vec![0u8; 2 * n - 1];
        for k in (0..2 * n - 2).rev() {
            depth[k] = depth[parent[k]] + 1;
        }
        if depth[..n].iter().all(|&d| d <= max) {
            for (k, x) in leaves.iter().enumerate() {
                out[x.1] = depth[k];
            }
            return out;
        }
        f.iter_mut().filter(|x| **x > 0).for_each(|x| *x = *x / 2 + 1);
    }
}

/// Canonical codes, bit-reversed as deflate writes them, with their lengths.
fn codes(len: &[u8]) -> Vec<(u32, u32)> {
    let mut count = [0u32; 16];
    len.iter().for_each(|&l| count[l as usize] += 1);
    count[0] = 0;
    let mut next = [0u32; 16];
    for l in 1..16 {
        next[l] = (next[l - 1] + count[l - 1]) << 1;
    }
    len.iter()
        .map(|&l| {
            if l == 0 {
                return (0, 0);
            }
            let c = next[l as usize];
            next[l as usize] += 1;
            (c.reverse_bits() >> (32 - l as u32), l as u32)
        })
        .collect()
}

struct Bits {
    out: Vec<u8>,
    pos: usize,
    acc: u64,
    n: u32,
}

impl Bits {
    /// Add `n` bits; at most 56 may be waiting before.
    #[inline(always)]
    fn add(&mut self, v: u32, n: u32) {
        self.acc |= (v as u64) << self.n;
        self.n += n;
    }
    #[inline(always)]
    fn flush(&mut self) {
        self.out[self.pos..self.pos + 8].copy_from_slice(&self.acc.to_le_bytes());
        let k = self.n >> 3;
        self.pos += k as usize;
        self.acc >>= 8 * k;
        self.n &= 7;
    }
    fn put(&mut self, v: u32, n: u32) {
        self.add(v, n);
        self.flush();
    }
}

fn block(data: &[u8], last: bool, w: &mut Bits) {
    let mut h = [[0u32; 256]; 4];
    let mut lens = [0u32; 30];
    {
        let mut s = (&mut h, &mut lens);
        tokens(
            data,
            &mut s,
            |s, l| {
                if let Ok(l) = <&[u8; 8]>::try_from(l) {
                    for (k, &b) in l.iter().enumerate() {
                        s.0[k & 3][b as usize] += 1;
                    }
                } else {
                    l.iter().for_each(|&b| s.0[0][b as usize] += 1);
                }
            },
            |s, n| s.1[len_code(n).0 - 256] += 1,
        );
    }
    let mut freq = vec![0u32; 286];
    for b in 0..256 {
        freq[b] = h[0][b] + h[1][b] + h[2][b] + h[3][b];
    }
    freq[256] = 1;
    freq[257..286].copy_from_slice(&lens[1..30]);
    let ll = lengths(&freq, MAX_LEN);
    let hlit = ll.iter().rposition(|&l| l > 0).unwrap() + 1;
    // the code lengths, with one distance code (distance 1) of one bit, run-length coded
    let mut seq: Vec<u8> = ll[..hlit.max(257)].to_vec();
    let nlit = seq.len();
    seq.push(1);
    let mut rl: Vec<(u8, u32, u32)> = Vec::new();
    let mut i = 0;
    while i < seq.len() {
        let v = seq[i];
        let mut n = seq[i..].iter().take_while(|&&x| x == v).count();
        i += n;
        if v != 0 {
            rl.push((v, 0, 0));
            n -= 1;
        }
        while n >= 3 {
            let (sym, bits, base, most) = if v != 0 { (16, 2, 3, 6) } else if n >= 11 { (18, 7, 11, 138) } else { (17, 3, 3, 10) };
            let k = n.min(most);
            rl.push((sym, (k - base) as u32, bits));
            n -= k;
        }
        rl.extend(std::iter::repeat_n((v, 0, 0), n));
    }
    let mut cf = [0u32; 19];
    rl.iter().for_each(|x| cf[x.0 as usize] += 1);
    let cl = lengths(&cf, 7);
    let cc = codes(&cl);
    const ORDER: [usize; 19] = [16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15];
    let hclen = ORDER.iter().rposition(|&s| cl[s] > 0).unwrap() + 1;
    let hclen = hclen.max(4);
    w.out.resize(w.pos + data.len() * 2 + 1024, 0);
    w.put(last as u32, 1);
    w.put(2, 2);
    w.put(nlit as u32 - 257, 5);
    w.put(0, 5);
    w.put(hclen as u32 - 4, 4);
    for &s in &ORDER[..hclen] {
        w.put(cl[s] as u32, 3);
    }
    for (s, extra, bits) in rl {
        w.put(cc[s as usize].0, cc[s as usize].1);
        w.put(extra, bits);
    }
    let c = codes(&ll);
    let lit: [(u32, u32); 256] = std::array::from_fn(|b| c[b]);
    tokens(
        data,
        w,
        |w, l| {
            if let Ok(l) = <&[u8; 8]>::try_from(l) {
                for q in l.as_chunks::<4>().0 {
                    for &b in q {
                        let (v, n) = lit[b as usize];
                        w.add(v, n);
                    }
                    w.flush();
                }
            } else {
                for &b in l {
                    w.put(lit[b as usize].0, lit[b as usize].1);
                }
            }
        },
        |w, n| {
            let (s, e, x) = len_code(n);
            w.put(c[s].0, c[s].1);
            w.put(x, e);
            w.put(0, 1);
        },
    );
    w.put(c[256].0, c[256].1);
}

/// `data` as one gzip member.
pub fn gzip(data: &[u8]) -> Vec<u8> {
    let mut w = Bits { out: Vec::with_capacity(data.len() / 3 + 4096), pos: 10, acc: 0, n: 0 };
    w.out.extend_from_slice(&[0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 255]);
    let n = data.len().div_ceil(BLOCK).max(1);
    for i in 0..n {
        block(&data[(i * BLOCK).min(data.len())..((i + 1) * BLOCK).min(data.len())], i + 1 == n, &mut w);
    }
    if w.n > 0 {
        w.n = 8;
        w.flush();
    }
    let mut crc = flate2::Crc::new();
    crc.update(data);
    w.out.truncate(w.pos);
    w.out.extend_from_slice(&crc.sum().to_le_bytes());
    w.out.extend_from_slice(&(data.len() as u32).to_le_bytes());
    w.out
}

#[cfg(test)]
mod tests {
    use std::io::Read;

    #[test]
    fn headers_decide() {
        let fasta = |contigs: usize, bases: usize| format!(">contig_1 of a genome with a name\n{}\n", "ACGT".repeat(bases / 4)).repeat(contigs).into_bytes();
        assert!(super::suits(&fasta(3, 100_000)));
        assert!(!super::suits(&fasta(500, 800)));
        assert!(super::suits(b"") && super::suits(b"ACGT"));
        assert!(!super::suits(b">only a header"));
    }

    #[test]
    fn zlib_reads_it_back() {
        let mut x = 1u64;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for case in 0..3000usize {
            let n = if case < 600 { case } else { rnd() as usize % 400_000 };
            let kind = rnd() % 5;
            let mut d: Vec<u8> = Vec::with_capacity(n + 1000);
            while d.len() < n {
                match kind {
                    0 => d.push(rnd() as u8),
                    1 => d.push(b"ACGT"[rnd() as usize % 4]),
                    2 => d.extend(std::iter::repeat_n(b"ACGTN\n"[rnd() as usize % 6], rnd() as usize % 700)),
                    3 => d.push((rnd().trailing_zeros() + 40) as u8),
                    _ => d.extend(std::iter::repeat_n(b'N', 1 + (rnd() as usize % 20) * (rnd() as usize % 2))),
                }
            }
            d.truncate(n);
            let z = super::gzip(&d);
            let mut back = Vec::new();
            flate2::read::GzDecoder::new(&z[..]).read_to_end(&mut back).unwrap_or_else(|e| panic!("case {case} kind {kind} n {n}: {e}"));
            assert!(back == d, "case {case} kind {kind} n {n}");
        }
    }
}
