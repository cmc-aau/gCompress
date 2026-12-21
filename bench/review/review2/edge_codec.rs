//! Review tests (agent_codec): structured random inputs through every decode path of gseq.
use gcompress::gseq::{self, GseqStream, MatchParams};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, m: usize) -> usize {
        (self.next() % m.max(1) as u64) as usize
    }
}

fn dna(r: &mut Rng, n: usize) -> Vec<u8> {
    (0..n).map(|_| b"ACGT"[r.below(4)]).collect()
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'a' => b't',
            b'c' => b'g',
            b'g' => b'c',
            b't' => b'a',
            x => x,
        })
        .collect()
}

/// A genome made of pieces of `pool` (earlier sequence): copies, reverse complements, mutated
/// copies, tandem repeats, novel sequence, N and IUPAC runs, lower case.
fn genome(r: &mut Rng, pool: &[u8], max: usize) -> Vec<u8> {
    let mut g = Vec::new();
    let target = r.below(max);
    while g.len() < target {
        let kind = r.below(12);
        let len = match r.below(4) {
            0 => 1 + r.below(30),
            1 => 1 + r.below(200),
            _ => 1 + r.below(3000),
        };
        let take = |r: &mut Rng, src: &[u8], len: usize| -> Vec<u8> {
            if src.is_empty() {
                return Vec::new();
            }
            let a = r.below(src.len());
            src[a..(a + len).min(src.len())].to_vec()
        };
        match kind {
            0 | 1 => g.extend(take(r, pool, len)),
            2 | 3 => g.extend(revcomp(&take(r, pool, len))),
            4 => {
                let mut p = take(r, pool, len);
                let rate = 1 + r.below(300);
                for b in p.iter_mut() {
                    if r.below(1000) < rate {
                        *b = b"ACGT"[r.below(4)];
                    }
                }
                if r.below(2) == 0 {
                    p = revcomp(&p);
                }
                // an indel now and then
                if !p.is_empty() && r.below(2) == 0 {
                    let at = r.below(p.len());
                    if r.below(2) == 0 {
                        p.remove(at);
                    } else {
                        p.insert(at, b"ACGT"[r.below(4)]);
                    }
                }
                g.extend(p);
            }
            5 => {
                // tandem repeat of a short unit
                let ul = 1 + r.below(40);
                let unit = dna(r, ul);
                for _ in 0..1 + r.below(60) {
                    g.extend_from_slice(&unit);
                }
            }
            6 => {
                // own earlier sequence, forward or reverse complement (also right at the end)
                let own = g.clone();
                let mut p = if r.below(3) == 0 && !own.is_empty() { own[own.len().saturating_sub(len)..].to_vec() } else { take(r, &own, len) };
                if r.below(2) == 0 {
                    p = revcomp(&p);
                }
                g.extend(p);
            }
            7 => g.extend(std::iter::repeat_n(b'N', if r.below(8) == 0 { 1 + r.below(20_000) } else { 1 + r.below(50) })),
            8 => g.extend((0..1 + r.below(12)).map(|_| b"RYKMSWBDHVNnrx*-"[r.below(16)])),
            9 => {
                let mut p = if r.below(2) == 0 { take(r, pool, len) } else { dna(r, len) };
                p.make_ascii_lowercase();
                g.extend(p);
            }
            _ => g.extend(dna(r, len)),
        }
    }
    g
}

fn check(all: &[u8], lens: &[u64], anchors: usize, reference: &[u8], r: &mut Rng, what: &str) {
    let p = MatchParams::default();
    let (enc, _) = if reference.is_empty() {
        gseq::encode_owned(all.to_vec(), &p, lens, anchors).unwrap()
    } else {
        gseq::encode_owned_ref(all.to_vec(), &p, lens, anchors, reference.to_vec()).unwrap()
    };
    let gs = GseqStream::open(&enc, all.len()).unwrap();
    let full = gs.decode_all_ref(reference).unwrap();
    assert!(full == all, "{what}: full decode differs");
    assert!(gs.decode_symbols(reference).unwrap() == gseq::symbols_of(all.to_vec()), "{what}: symbols differ");
    // each genome on its own, and all of them at once
    let mut off = 0usize;
    let mut ranges = Vec::new();
    for &l in lens {
        ranges.push((off, off + l as usize));
        off += l as usize;
    }
    for (i, &(a, b)) in ranges.iter().enumerate() {
        let v = gs.decode_ranges_ref(reference, &[(a, b)]).unwrap();
        assert!(v[0] == all[a..b], "{what}: genome {i} range differs");
    }
    for (v, &(a, b)) in gs.decode_ranges_ref(reference, &ranges).unwrap().iter().zip(&ranges) {
        assert!(v[..] == all[a..b], "{what}: ranges differ");
    }
    // random ranges and prefixes
    for _ in 0..12 {
        let a = r.below(all.len() + 1);
        let b = a + r.below(all.len() + 1 - a);
        let c = r.below(all.len() + 1);
        let d = c + r.below((all.len() + 1 - c).min(50));
        let v = gs.decode_ranges_ref(reference, &[(a, b), (c, d)]).unwrap();
        assert!(v[0] == all[a..b] && v[1] == all[c..d], "{what}: random range {a}..{b} / {c}..{d}");
        let e = r.below(all.len() + 1);
        assert!(gs.decode_prefix_ref(reference, e).unwrap() == all[..e], "{what}: prefix {e}");
    }
    for &(_, b) in &ranges {
        assert!(gs.decode_prefix_ref(reference, b).unwrap() == all[..b], "{what}: prefix at genome end {b}");
    }
}

#[test]
fn structured_fuzz() {
    let iters: usize = std::env::var("EDGE_ITERS").ok().and_then(|x| x.parse().ok()).unwrap_or(200);
    let seed: u64 = std::env::var("EDGE_SEED").ok().and_then(|x| x.parse().ok()).unwrap_or(1);
    let mut r = Rng(0x9E37_79B9_7F4A_7C15 ^ seed.wrapping_mul(0x1234_5677));
    for it in 0..iters {
        let n_genomes = 1 + r.below(7);
        let mut genomes: Vec<Vec<u8>> = Vec::new();
        let pl = 200 + r.below(6000);
        let mut pool = dna(&mut r, pl);
        let external = dna(&mut r, 3000);
        for gi in 0..n_genomes {
            let g = match r.below(10) {
                0 => Vec::new(),
                1 => {
                    let l = r.below(300);
                    vec![b'N'; l]
                }
                2 => {
                    let l = r.below(25);
                    dna(&mut r, l)
                }
                _ => genome(&mut r, &pool, 12_000),
            };
            pool.extend_from_slice(&g);
            if gi == 0 && r.below(4) == 0 {
                pool.extend_from_slice(&external);
            }
            genomes.push(g);
        }
        let all: Vec<u8> = genomes.concat();
        let lens: Vec<u64> = genomes.iter().map(|g| g.len() as u64).collect();
        let anchors = r.below(4);
        check(&all, &lens, anchors, &[], &mut r, &format!("iter {it} seed {seed} anchors {anchors}"));
        if r.below(3) == 0 {
            let reference = gseq::symbols_of(genome(&mut r, &pool, 8000));
            check(&all, &lens, 0, &reference, &mut r, &format!("iter {it} seed {seed} with reference"));
        }
    }
}

#[test]
fn hand_made_edges() {
    let mut r = Rng(77);
    let base = dna(&mut r, 5000);
    let rc = revcomp(&base);
    let cases: Vec<(Vec<Vec<u8>>, &str)> = vec![
        (vec![vec![b'N'; 100], base.clone(), base.clone()], "first genome without ACGT"),
        (vec![Vec::new(), Vec::new(), base.clone(), base.clone()], "empty anchors"),
        (vec![base.clone(), vec![b'N'; 3_000_000], base.clone()], "long N run"),
        (vec![base.clone(), rc.clone(), base.clone(), rc.clone()], "reverse complement of the whole previous genome"),
        (vec![[base.clone(), rc.clone()].concat()], "palindrome"),
        (vec![[rc[..2500].to_vec(), base[2500..].to_vec()].concat(), base.clone()], "hairpin"),
        (vec![b"A".to_vec(), b"C".to_vec(), b"G".to_vec(), b"T".to_vec(), b"N".to_vec(), b"a".to_vec()], "one residue each"),
        (vec![base[..19].to_vec(), base[..19].to_vec(), base[..20].to_vec(), base[..20].to_vec(), base[..21].to_vec(), base[..21].to_vec()], "contigs around the seed length"),
        (vec![vec![b'A'; 70_000], vec![b'T'; 70_000], b"ACGT".repeat(20_000)], "homopolymers and a short period"),
        (vec![base.iter().map(|b| b.to_ascii_lowercase()).collect(), base.clone(), b"nNnNnN".repeat(1000), b"RYKM".repeat(1000)], "case and IUPAC"),
    ];
    for (genomes, what) in &cases {
        let all: Vec<u8> = genomes.concat();
        let lens: Vec<u64> = genomes.iter().map(|g| g.len() as u64).collect();
        for anchors in 0..4 {
            check(&all, &lens, anchors, &[], &mut r, &format!("{what}, anchors {anchors}"));
        }
        let reference = gseq::symbols_of(base.clone());
        check(&all, &lens, 0, &reference, &mut r, &format!("{what}, reference"));
    }
}
