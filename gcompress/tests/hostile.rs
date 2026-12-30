//! Readers must return an error on bad input, never panic or ask for absurd amounts of memory.
//!
//! `hostile_lengths` hands the readers hand-made length fields (REVIEW B18). `mutation_fuzz`
//! flips bytes in valid packs and catalogues (REVIEW B19); checksums normally catch such damage
//! before a reader sees it, so this is what a reader does when they do not.
//!
//! The fuzz runs 300 mutations per input by default; set `GCOMPRESS_FUZZ_ITERS` for a long run
//! and `GCOMPRESS_FUZZ_SEED` for different mutations
//! (`GCOMPRESS_FUZZ_ITERS=20000 GCOMPRESS_FUZZ_SEED=7 cargo test --test hostile`). Run it
//! without `--release` as well: debug builds also panic on arithmetic overflow.

use gcompress::catalog::{Catalog, GenomeEntry, PackEntry};
use gcompress::pack::{self, CodecOptions};
use gcompress::varint::Writer;
use std::collections::BTreeMap;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::Mutex;

/// Where the last panic happened (set by the hook installed in [`quiet_panics`]).
static LAST_PANIC: Mutex<String> = Mutex::new(String::new());

/// Keep panics off stderr while they are being counted, remembering where each one was.
fn quiet_panics() {
    std::panic::set_hook(Box::new(|info| {
        let at = info.location().map(|l| format!("{}:{}", l.file(), l.line())).unwrap_or_default();
        *LAST_PANIC.lock().unwrap_or_else(|e| e.into_inner()) = at;
    }));
}

fn last_panic() -> String {
    LAST_PANIC.lock().unwrap_or_else(|e| e.into_inner()).clone()
}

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

fn panic_text(e: Box<dyn std::any::Any + Send>) -> String {
    e.downcast_ref::<String>().cloned().or_else(|| e.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_default()
}

/// Run `f`; a panic is recorded under `name` and its message, with `case` as an example.
fn run(sites: &mut BTreeMap<String, (usize, String)>, name: &str, case: &str, f: impl FnOnce()) {
    if let Err(e) = catch_unwind(AssertUnwindSafe(f)) {
        let key = format!("{name} at {}: {}", last_panic(), panic_text(e).chars().take(70).collect::<String>());
        sites.entry(key).or_insert((0, case.to_string())).0 += 1;
    }
}

fn report(sites: &BTreeMap<String, (usize, String)>) {
    for (site, (n, case)) in sites {
        eprintln!("PANIC x{n}: {site}   e.g. {case}");
    }
    assert!(sites.is_empty(), "{} distinct panic sites", sites.len());
}

/// A pack whose five streams are stored uncompressed.
fn stored_pack(n_genomes: u64, streams: [&[u8]; 5]) -> Vec<u8> {
    let mut w = Writer::new();
    w.fixed(b"GCZP");
    w.u8(1);
    w.uvar(n_genomes);
    w.u8(5);
    for s in streams {
        w.u8(0);
        w.uvar(s.len() as u64);
        w.uvar(s.len() as u64);
    }
    for s in streams {
        w.fixed(s);
    }
    w.buf
}

fn decode_and_render(bytes: &[u8]) -> anyhow::Result<()> {
    let d = pack::decode_pack(bytes)?;
    for i in 0..d.n_genomes() {
        d.render_genome(i, &mut Vec::new())?;
    }
    Ok(())
}

/// A gseq stream header up to and including the block table.
fn gseq_head(n_res: u64, n_sym: u64, blocks: &[(u64, u64)]) -> Writer {
    let mut w = Writer::new();
    w.fixed(b"GSQ5");
    w.uvar(n_res);
    w.uvar(n_sym);
    for min in [24u64, 12, 12] {
        w.uvar(min);
    }
    w.uvar(0); // anchor end
    w.uvar(blocks.len() as u64);
    for &(symbols, bytes) in blocks {
        w.uvar(symbols);
        w.uvar(bytes);
    }
    w
}

fn catalog_prefix() -> Writer {
    let mut w = Writer::new();
    w.fixed(b"GCZC");
    w.u8(1);
    for s in ["tool", "created", "params"] {
        w.str(s);
    }
    w
}

#[test]
fn hostile_lengths() {
    const HUGE: u64 = 1 << 60;
    type Case = Box<dyn Fn() -> anyhow::Result<()>>;
    let mut cases: Vec<(&str, Case)> = Vec::new();

    // catalogue
    let mut w = Writer::new();
    w.fixed(b"GCZC");
    w.u8(1);
    w.uvar(u64::MAX - 2); // string length: `pos + n` wraps
    let b = w.buf;
    cases.push(("catalogue string length", Box::new(move || Catalog::deserialize(&b).map(drop))));
    for (name, taxa, packs, genomes) in [("catalogue taxon count", HUGE, 0, 0), ("catalogue pack count", 0, HUGE, 0), ("catalogue genome count", 0, 0, HUGE)] {
        let mut w = catalog_prefix();
        w.uvar(taxa);
        if taxa == 0 {
            w.uvar(packs);
            if packs == 0 {
                w.uvar(genomes);
            }
        }
        let b = w.buf;
        cases.push((name, Box::new(move || Catalog::deserialize(&b).map(drop))));
    }
    let mut w = catalog_prefix();
    w.uvar(1);
    w.str("d__X");
    w.uvar(1);
    for v in [16u64, 10, 1, 100] {
        w.uvar(v); // pack: offset, length, genomes, FASTA bytes
    }
    w.u64le(7);
    w.uvar(1);
    w.str("GCF_1.1");
    w.uvar(1 << 32); // taxon id that only fits after truncation to 32 bits
    for v in [0u64, 0, 10, 10, 1] {
        w.uvar(v);
    }
    w.fixed(&[0; 16]);
    w.u8(0);
    let b = w.buf;
    cases.push(("catalogue id beyond 32 bits", Box::new(move || Catalog::deserialize(&b).map(drop))));

    // pack header
    let b = stored_pack(HUGE, [b"", b"", b"", b"", b""]);
    cases.push(("pack genome count", Box::new(move || decode_and_render(&b))));
    let mut w = Writer::new();
    w.fixed(b"GCZP");
    w.u8(1);
    w.uvar(0);
    w.u8(5);
    for i in 0..5 {
        w.u8(0);
        w.uvar(0);
        w.uvar(if i == 0 { u64::MAX - 3 } else { 0 }); // `off + comp_len` wraps
    }
    let (b, b0) = (w.buf.clone(), w.buf);
    cases.push(("pack stream length", Box::new(move || decode_and_render(&b))));
    cases.push(("pack stream length (symbols)", Box::new(move || pack::pack_symbols(&b0, &[]).map(drop))));
    let mut zs = Writer::new();
    zs.fixed(b"GCZP");
    zs.u8(1);
    zs.uvar(0);
    zs.u8(5);
    let frame = zstd::bulk::compress(b"ACGT", 3).unwrap();
    for i in 0..5 {
        zs.u8(if i == 1 { 1 } else { 0 });
        zs.uvar(if i == 1 { HUGE } else { 0 }); // zstd stream that claims 2^60 bytes
        zs.uvar(if i == 1 { frame.len() as u64 } else { 0 });
    }
    zs.fixed(&frame);
    let b = zs.buf;
    cases.push(("pack zstd stream size", Box::new(move || decode_and_render(&b))));

    // pack directory (stream 0), with consistent headers and lengths where needed
    let dir = |fields: &[u64]| {
        let mut w = Writer::new();
        for &f in fields {
            w.uvar(f);
        }
        w.buf
    };
    // structured genome: mode 0, records, width, final newline, exceptions, (record delta, width)*
    let d = dir(&[0, 1, 60, 1, HUGE]);
    let b = stored_pack(1, [&d, b"h\n", &[4], b"ACGT", b""]);
    cases.push(("directory exception count", Box::new(move || decode_and_render(&b))));
    let d = dir(&[0, 1, 60, 1, 2, u32::MAX as u64, 5, 9, 5]);
    let b = stored_pack(1, [&d, b"h\n", &[4], b"ACGT", b""]);
    cases.push(("directory exception index overflow", Box::new(move || decode_and_render(&b))));
    let d = dir(&[0, HUGE, 60, 1, 0]);
    let b = stored_pack(1, [&d, b"h\n", &[4], b"ACGT", b""]);
    cases.push(("directory record count", Box::new(move || decode_and_render(&b))));
    let d = dir(&[0, 2, 60, 1, 0]);
    let lens = dir(&[u64::MAX, 5]);
    let b = stored_pack(1, [&d, b"h\nh\n", &lens, b"ACGT", b""]);
    cases.push(("record lengths sum overflow", Box::new(move || decode_and_render(&b))));
    let d = dir(&[1, u64::MAX, 1, 2]);
    let b = stored_pack(2, [&d, b"", b"", b"", b"x"]);
    cases.push(("verbatim sizes sum overflow", Box::new(move || decode_and_render(&b))));
    let d = dir(&[1, 5]);
    let b = stored_pack(1, [&d, b"", b"", b"", b"x"]);
    cases.push(("verbatim size beyond stream", Box::new(move || decode_and_render(&b))));

    // gseq stream (stream 3)
    let gseq_pack = |payload: Vec<u8>, n_res: u64| {
        let mut w = Writer::new();
        w.fixed(b"GCZP");
        w.u8(1);
        w.uvar(0);
        w.u8(5);
        for i in 0..5 {
            w.u8(if i == 3 { 2 } else { 0 });
            w.uvar(if i == 3 { n_res } else { 0 });
            w.uvar(if i == 3 { payload.len() as u64 } else { 0 });
        }
        w.fixed(&payload);
        w.buf
    };
    let exc = zstd::bulk::compress(&[0u8; 4], 3).unwrap();
    for (name, n_res, n_sym, blocks) in [
        ("gseq block symbols overflow", 8u64, 8u64, vec![(u64::MAX, 1u64), (9, 1)]),
        ("gseq block bytes overflow", 8, 8, vec![(8, u64::MAX - 1), (0, 5)]),
        ("gseq residue count", HUGE, 8, vec![(8, 1)]),
        ("gseq residue count beyond format", (1 << 32) + 5, 8, vec![(8, 1)]),
    ] {
        let mut w = gseq_head(n_res, n_sym, &blocks);
        w.bytes(&exc);
        w.fixed(&[0; 16]);
        let b = gseq_pack(w.buf, n_res);
        cases.push((name, Box::new(move || decode_and_render(&b))));
    }
    // a stream in pieces: its blocks, then runs of (blocks, block their statistics start from + 1)
    let blocks = [(4u64, 1u64), (4, 1)];
    for (name, reference, blocks, runs) in [
        ("gseq pieces: no runs", 0u64, &blocks[..], &[][..]),
        ("gseq pieces: too few blocks in runs", 0, &blocks, &[(1u64, 0u64)]),
        ("gseq pieces: too many blocks in runs", 0, &blocks, &[(1, 0), (2, 1)]),
        ("gseq pieces: a run of no blocks", 0, &blocks, &[(2, 0), (0, 1)]),
        ("gseq pieces: statistics of the block itself", 0, &blocks, &[(1, 0), (1, 2)]),
        ("gseq pieces: statistics of the first block", 0, &blocks, &[(2, 1)]),
        ("gseq pieces: many runs", 0, &[(1, 0); 100], &[(1, 0); 100]),
        ("gseq pieces: run length", 0, &blocks, &[(HUGE, 0)]),
        ("gseq pieces: an empty block", 0, &[(8, 1), (0, 1)], &[(2, 0)]),
        ("gseq pieces: reference length", u32::MAX as u64 - 4, &blocks, &[(2, 0)]),
        ("gseq pieces: block symbols", 0, &[(4, 1), (u32::MAX as u64, 1)], &[(2, 0)]),
    ] {
        let mut w = Writer::new();
        w.fixed(b"GSQ7");
        let n = if blocks.len() > 2 { blocks.len() as u64 } else { 8 };
        for v in [n, n, reference] {
            w.uvar(v);
        }
        if reference > 0 {
            w.u64le(1);
        }
        for v in [24, 12, 12, blocks.len() as u64] {
            w.uvar(v);
        }
        for &(a, b) in blocks {
            w.uvar(a);
            w.uvar(b);
        }
        w.uvar(runs.len() as u64);
        for &(a, b) in runs {
            w.uvar(a);
            w.uvar(b);
        }
        w.bytes(&exc);
        w.fixed(&[0; 16]);
        let b = gseq_pack(w.buf, n);
        cases.push((name, Box::new(move || decode_and_render(&b))));
    }
    let mut w = gseq_head(8, 8, &[(8, 1)]);
    w.uvar(u64::MAX - 1); // exception block length
    let b = gseq_pack(w.buf, 8);
    cases.push(("gseq exception length", Box::new(move || decode_and_render(&b))));

    quiet_panics();
    let mut failures = Vec::new();
    for (name, case) in &cases {
        match catch_unwind(AssertUnwindSafe(case)) {
            Ok(Err(e)) => eprintln!("{name}: {e:#}"),
            Ok(Ok(())) => failures.push(format!("{name}: accepted")),
            Err(e) => failures.push(format!("{name}: PANIC at {}: {}", last_panic(), panic_text(e))),
        }
    }
    assert!(failures.is_empty(), "{} of {} cases:\n{}", failures.len(), cases.len(), failures.join("\n"));
}

fn dna(r: &mut Rng, n: usize) -> Vec<u8> {
    (0..n).map(|_| b"ACGT"[r.below(4)]).collect()
}

fn fasta(r: &mut Rng, base: &[u8]) -> Vec<u8> {
    let mut s = base.to_vec();
    for _ in 0..30 {
        let i = r.below(s.len());
        s[i] = b"ACGTNacgt"[r.below(9)];
    }
    let mut out = b">h1 x\n".to_vec();
    for c in s.chunks(60) {
        out.extend_from_slice(c);
        out.push(b'\n');
    }
    out.extend_from_slice(b">h2\nACGTNNNNacgt\n");
    out
}

#[test]
fn mutation_fuzz() {
    let iters: usize = std::env::var("GCOMPRESS_FUZZ_ITERS").ok().and_then(|s| s.parse().ok()).unwrap_or(300);
    quiet_panics();
    let mut sites = BTreeMap::new();
    let seed: u64 = std::env::var("GCOMPRESS_FUZZ_SEED").ok().and_then(|s| s.parse().ok()).unwrap_or(0x1234_5678_9abc_def1);
    let mut r = Rng(seed | 1);
    let base = dna(&mut r, 3000);
    let genomes: Vec<Vec<u8>> = (0..5)
        .map(|i| {
            if i == 3 {
                b"raw\r\n".to_vec()
            } else {
                fasta(&mut r, &base)
            }
        })
        .collect();
    let total: usize = genomes.iter().map(|g| g.len()).sum();
    let source = || genomes.iter().map(|g| Ok(g.clone()));
    for (anchors, pieces) in [(0usize, 0u64), (2, 0), (0, 700)] {
        let opts = CodecOptions { anchors, pieces, ..Default::default() };
        let (plain, _, _) = pack::encode_pack_from(source(), genomes.len(), total, &opts).unwrap();
        let header_len = pack::read_pack_header(&plain).unwrap().header_len;
        let syms = pack::pack_symbols(&plain, &[]).unwrap();
        let (with_ref, _, _) = pack::encode_pack_from_ref(source(), genomes.len(), total, &CodecOptions { pieces, ..Default::default() }, syms.clone()).unwrap();
        let zopts = CodecOptions { seq_codec: pack::SeqCodec::Zstd, ..Default::default() };
        let (zstd_seq, _, _) = pack::encode_pack_from(source(), genomes.len(), total, &zopts).unwrap();
        let none = Vec::new();
        for (tag, bytes, reference) in [("plain", &plain, &none), ("ref", &with_ref, &syms), ("zstd", &zstd_seq, &none)] {
            for it in 0..iters {
                let mut m = bytes.clone();
                let mut case = format!("anchors={anchors} pieces={pieces} {tag} it={it}");
                // half of the cases leave the pack header alone, so more of them reach the codecs
                let lo = if it % 2 == 0 { 0 } else { header_len.min(m.len() - 1) };
                for _ in 0..1 + r.below(3) {
                    let (i, x) = (lo + r.below(m.len() - lo), 1 + r.below(255) as u8);
                    m[i] ^= x;
                    case += &format!(" [{i}]^={x}");
                }
                if r.below(20) == 0 {
                    let l = r.below(m.len());
                    m.truncate(l);
                    case += &format!(" trunc {l}");
                }
                run(&mut sites, "decode_pack", &case, || {
                    if let Ok(d) = pack::decode_pack_ref(&m, None, reference) {
                        for i in 0..d.n_genomes() {
                            let _ = d.render_genome(i, &mut Vec::new());
                        }
                    }
                });
                run(&mut sites, "decode_subset", &case, || {
                    if let Ok(d) = pack::decode_pack_ref(&m, Some(&[1, 4]), reference) {
                        for i in [1usize, 4] {
                            let _ = d.render_genome(i, &mut Vec::new());
                        }
                    }
                });
                run(&mut sites, "pack_symbols", &case, || {
                    let _ = pack::pack_symbols(&m, reference);
                });
                run(&mut sites, "pack_index", &case, || {
                    if let Ok(index) = pack::read_pack_index(&m) {
                        for i in 0..index.n_genomes() {
                            for c in index.contigs(i).ok().flatten().unwrap_or_default() {
                                let _ = (c.name(), c.description());
                                // where the directory says the contig is, and a range past it
                                let _ = pack::decode_residue_ranges(&m, reference, &[(c.start, c.start + c.len as usize), (c.start, c.start + 7)]);
                            }
                        }
                    }
                });
            }
        }
    }

    let catalog = Catalog {
        tool_version: "t".into(),
        created: "now".into(),
        params: "p".into(),
        taxa: vec!["d__B;p__P;s__X y".into(), "d__A;s__Z".into()],
        packs: vec![
            PackEntry { offset: 16, len: 100, n_genomes: 2, raw_bytes: 1000, xxh3: 7, ref_pack: None },
            PackEntry { offset: 116, len: 100, n_genomes: 1, raw_bytes: 1000, xxh3: 7, ref_pack: Some(0) },
        ],
        genomes: (0..3).map(|i| GenomeEntry { accession: format!("GCF_{i}.1"), taxon: i % 2, pack: i / 2, index: i % 2, md5: [1; 16], ..Default::default() }).collect(),
        ..Default::default()
    };
    let ser = catalog.serialize();
    for it in 0..iters * 5 {
        let mut m = ser.clone();
        for _ in 0..1 + r.below(3) {
            let i = r.below(m.len());
            m[i] ^= 1 + r.below(255) as u8;
        }
        run(&mut sites, "catalogue", &format!("it={it}"), || {
            let _ = Catalog::deserialize(&m);
        });
    }

    // the sectioned catalogue: damage inside the sections (bytes, entry counts, kinds, order,
    // missing and repeated sections), stored with valid framing, and damage to the stored bytes
    let big = Catalog {
        meta: vec![("release".into(), "R1".into())],
        taxa: (0..40).map(|i| format!("d__B;p__P{};s__X {i}", i % 3)).collect(),
        genomes: (0..120)
            .map(|i| GenomeEntry {
                accession: format!("GCF_{i:09}.1"),
                taxon: i % 40,
                pack: i / 100,
                index: i % 100,
                raw_size: 1 << 22,
                seq_len: 4_000_000,
                n_records: i,
                md5: [i as u8; 16],
                raw_mode: i % 9 == 0,
                // and which are representatives (catalogue version 6)
                representative: i % 7 == 0,
            })
            .collect(),
        // a table directory too (catalogue version 4)
        tables: (0..2)
            .map(|k| gcompress::table::TableEntry {
                name: format!("t{k}"),
                offset: 16,
                len: 50,
                xxh3: 9,
                rows: 120,
                columns: vec![
                    gcompress::table::ColumnInfo {
                        name: "accession".into(),
                        ty: gcompress::table::ColType::Text,
                        nulls: 0,
                    },
                    gcompress::table::ColumnInfo {
                        name: "x".into(),
                        ty: gcompress::table::ColType::Real,
                        nulls: 7,
                    },
                ],
                source: "a.tsv".into(),
                added: "2026".into(),
            })
            .collect(),
        // and a gene set directory (catalogue version 5)
        gene_sets: vec![gcompress::genes::GeneSet {
            name: "prodigal".into(),
            profile: gcompress::genes::PROFILE_PRODIGAL,
            scores: false,
            source: "genes.tsv".into(),
            added: "2026".into(),
            blobs: (0..2)
                .map(|p| gcompress::genes::BlobRef {
                    pack: p,
                    offset: 16,
                    len: 40,
                    xxh3: 3,
                    slots: 3,
                    live: vec![gcompress::genes::Live { index: 0, slot: 0, genes: 4000 }, gcompress::genes::Live { index: 2, slot: 1, genes: 12 }],
                })
                .collect(),
        }],
        ..catalog.clone()
    };
    assert_eq!(Catalog::from_stored(&big.to_stored().unwrap()).unwrap().genomes.len(), 120);
    let sections = big.sections();
    let stored = big.to_stored().unwrap();
    for it in 0..iters * 5 {
        let mut s = sections.clone();
        for _ in 0..1 + r.below(3) {
            let k = r.below(s.len());
            match r.below(10) {
                0 => {
                    s[k].1 = [
                        0,
                        1,
                        s[k].1.wrapping_add(1),
                        s[k].1.saturating_sub(1),
                        u64::MAX,
                        1 << 40,
                    ][r.below(6)]
                }
                1 => s[k].0 = r.below(8) as u8,
                2 => {
                    s.remove(k);
                    if s.is_empty() {
                        s.push(sections[0].clone());
                    }
                }
                3 => {
                    let dup = s[k].clone();
                    s.insert(r.below(s.len() + 1), dup);
                }
                4 => {
                    let n = r.below(s[k].2.len() + 1);
                    s[k].2.truncate(n);
                }
                _ if !s[k].2.is_empty() => {
                    let i = r.below(s[k].2.len());
                    s[k].2[i] ^= 1 + r.below(255) as u8;
                }
                _ => {}
            }
        }
        let m = gcompress::catalog::pack_sections(&s).unwrap();
        run(&mut sites, "catalogue sections", &format!("it={it}"), || {
            let _ = Catalog::from_stored(&m);
        });
        let mut m = stored.clone();
        for _ in 0..1 + r.below(3) {
            let i = r.below(m.len().min(if it % 2 == 0 { 64 } else { usize::MAX }));
            m[i] ^= 1 + r.below(255) as u8;
        }
        run(&mut sites, "stored catalogue", &format!("it={it}"), || {
            let _ = Catalog::from_stored(&m);
        });
    }
    report(&sites);
}

/// A catalogue with valid checksums that places a pack beyond the file must not be opened
/// (reading that pack would allocate its claimed length).
#[test]
fn catalogue_pack_outside_archive() {
    use gcompress::archive::Archive;
    let dir = tempfile::tempdir().unwrap();
    let places = [("inside", 16u64, 4u64, true), ("long", 16, 1 << 50, false), ("wraps", u64::MAX - 1, 8, false), ("superblock", 8, 4, false), ("catalogue", 18, 4, false)];
    for ((name, offset, len, opens), genes) in places.into_iter().flat_map(|p| [(p, false), (p, true)]) {
        // the same for the genes of a pack that is inside
        let blob = gcompress::genes::BlobRef { offset, len, slots: 1, live: vec![gcompress::genes::Live::default()], ..Default::default() };
        let gene_sets = if genes { vec![gcompress::genes::GeneSet { name: "g".into(), profile: gcompress::genes::PROFILE_PRODIGAL, blobs: vec![blob], ..Default::default() }] } else { vec![] };
        let (offset, len) = if genes { (16, 4) } else { (offset, len) };
        let catalog = Catalog {
            gene_sets,
            taxa: vec!["d__X".into()],
            packs: vec![PackEntry { offset, len, n_genomes: 1, raw_bytes: 10, xxh3: 0, ref_pack: None }],
            genomes: vec![GenomeEntry { accession: "GCF_1.1".into(), ..Default::default() }],
            ..Default::default()
        };
        let cat = if genes { catalog.to_stored().unwrap() } else { zstd::bulk::compress(&catalog.serialize(), 3).unwrap() };
        let mut file = b"GCZARCH1".to_vec();
        file.extend_from_slice(&gcompress::archive::FORMAT_VERSION.to_le_bytes());
        file.extend_from_slice(&0u32.to_le_bytes());
        file.extend_from_slice(b"pack"); // four bytes of pack data at offset 16
        let cat_offset = file.len() as u64;
        file.extend_from_slice(&cat);
        file.extend_from_slice(b"GCZFOOT1");
        file.extend_from_slice(&cat_offset.to_le_bytes());
        file.extend_from_slice(&(cat.len() as u64).to_le_bytes());
        file.extend_from_slice(&xxhash_rust::xxh3::xxh3_64(&cat).to_le_bytes());
        file.extend_from_slice(&gcompress::archive::FORMAT_VERSION.to_le_bytes());
        file.extend_from_slice(&0u32.to_le_bytes());
        let path = dir.path().join(format!("{name}.gcz"));
        std::fs::write(&path, file).unwrap();
        match Archive::open(&path) {
            Ok(_) => assert!(opens, "{name}, genes {genes}: opened"),
            Err(e) => assert!(!opens && e.to_string().contains("outside the archive"), "{name}, genes {genes}: {e:#}"),
        }
    }
}

/// A genome with genes planted on both strands, its genes, and its contigs as genes see them.
fn genome_with_genes(r: &mut Rng) -> (Vec<gcompress::genes::Contig>, gcompress::genes::GenomeGenes) {
    use gcompress::genes::{Contig, Gene, GenomeGenes, Scores};
    const SENSE: [&[u8]; 6] = [b"GCT", b"AAA", b"CTG", b"GTT", b"TTC", b"CAG"];
    let comp = |b: &u8| match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'A',
    };
    let mut contigs = Vec::new();
    let mut g = GenomeGenes {
        version_line: "##gff-version  3".into(),
        source: "Prodigal_v2.6.3".into(),
        models: vec!["# Model Data: version=Prodigal.v2.6.3;run_type=Single;model=\"Ab initio\";gc_cont=50.00;transl_table=11;uses_sd=1".into()],
        rbs: vec!["None\tNone".into(), "GGA/GAG/AGG\t5-10bp".into()],
        scores: Some(Vec::new()),
        ..Default::default()
    };
    for c in 0..2 {
        let mut seq: Vec<u8> = Vec::new();
        let mut n = 0;
        for _ in 0..4 + r.below(4) {
            let spacer = 5 + r.below(40);
            seq.extend(dna(r, spacer));
            let mut gene = vec![[b"ATG".as_slice(), b"GTG", b"TTG"][r.below(3)].to_vec()];
            for _ in 0..5 + r.below(30) {
                gene.push(SENSE[r.below(SENSE.len())].to_vec());
            }
            gene.push([b"TAA".as_slice(), b"TAG", b"TGA"][r.below(3)].to_vec());
            let mut gene: Vec<u8> = gene.concat();
            let minus = r.below(2) == 1;
            if minus {
                gene = gene.iter().rev().map(comp).collect();
            }
            let start = seq.len() as u64 + 1;
            seq.extend(&gene);
            g.genes.push(Gene { start, end: seq.len() as u64, minus, partial: 0, rbs: r.below(2) as u32 });
            let mut v = [0i64; 7];
            for x in v.iter_mut() {
                *x = r.below(4000) as i64 - 2000;
            }
            g.scores.as_mut().unwrap().push(Scores { v, col6: v[1] / 10, negzero: 0 });
            n += 1;
        }
        seq.extend(dna(r, 10));
        contigs.push(Contig { header: format!("c{c} contig {c}").into_bytes(), seq });
        g.contig_model.push(0);
        g.contig_genes.push(n);
    }
    (contigs, g)
}

/// Gene blobs and GFF files damaged at random must be refused, never panic.
#[test]
fn gene_mutations() {
    use gcompress::genes::{encode_blob, parse_prodigal, render, Blob, BlobGenome, GeneInput, Want};
    quiet_panics();
    let iters: usize = std::env::var("GCOMPRESS_FUZZ_ITERS").ok().and_then(|s| s.parse().ok()).unwrap_or(300);
    let mut r = Rng(0x9e37_79b9_7f4a_7c15);
    let mut sites = BTreeMap::new();
    for case in 0..20 {
        let (contigs, g) = genome_with_genes(&mut r);
        let gff = render(&g, &contigs, Want::ALL).unwrap().gff;
        for keep in [false, true] {
            let (parsed, hash) = parse_prodigal(&GeneInput { gff: &gff, ..Default::default() }, &contigs, keep).unwrap_or_else(|e| panic!("case {case}: {e:#}"));
            let blob = encode_blob(&[BlobGenome::new(3, &parsed, hash, &contigs).unwrap()], keep).unwrap();
            let back = Blob::parse(&blob).unwrap().genome(0, &contigs).unwrap();
            assert_eq!(render(&back, &contigs, Want::ALL).unwrap().hash(), hash);
            for it in 0..iters / 10 {
                let mut m = blob.clone();
                for _ in 0..1 + r.below(3) {
                    let i = r.below(m.len());
                    m[i] ^= 1 + r.below(255) as u8;
                }
                if r.below(4) == 0 {
                    m.truncate(r.below(m.len()));
                }
                run(&mut sites, "gene blob", &format!("case={case} it={it}"), || {
                    if let Ok(b) = Blob::parse(&m) {
                        if let Ok(gg) = b.genome(0, &contigs) {
                            let _ = render(&gg, &contigs, Want::ALL);
                        }
                    }
                });
                let mut t = gff.clone();
                for _ in 0..1 + r.below(3) {
                    let i = r.below(t.len());
                    t[i] = b"0123456789\t;=-+.#\n ACGTxyz"[r.below(26)];
                }
                run(&mut sites, "GFF", &format!("case={case} it={it}"), || {
                    let _ = parse_prodigal(&GeneInput { gff: &t, ..Default::default() }, &contigs, keep);
                });
            }
        }
    }
    report(&sites);
}

/// An NCBI-style GFF of the genes of [`genome_with_genes`]: a region per contig, a gene and a CDS
/// line per gene, with locus tags, products, GO terms and a pseudogene.
fn ncbi_gff(contigs: &[gcompress::genes::Contig], g: &gcompress::genes::GenomeGenes) -> Vec<u8> {
    let mut out = String::from("##gff-version 3\n#!processor NCBI annotwriter\n");
    let mut gi = 0;
    for (c, contig) in contigs.iter().enumerate() {
        let name = String::from_utf8_lossy(contig.name()).into_owned();
        out += &format!("##sequence-region {name} 1 {}\n{name}\tRefSeq\tregion\t1\t{}\t.\t+\t.\tID={name}:1..{};gbkey=Src;mol_type=genomic DNA\n", contig.seq.len(), contig.seq.len(), contig.seq.len());
        for _ in 0..g.contig_genes[c] {
            let x = g.genes[gi];
            gi += 1;
            let (s, e, st) = (x.start, x.end, if x.minus { '-' } else { '+' });
            let tag = format!("T_{gi:05}");
            let pseudo = if gi % 5 == 0 { ";pseudo=true" } else { "" };
            out += &format!("{name}\t.\tgene\t{s}\t{e}\t.\t{st}\t.\tID=gene-{tag};Name=abc{gi};gbkey=Gene;gene=abc{gi};locus_tag={tag}{pseudo}\n");
            out += &format!("{name}\tProtein Homology\tCDS\t{s}\t{e}\t.\t{st}\t0\tID=cds-{tag};Parent=gene-{tag};Name=gnl|extdb|{tag};Ontology_term=GO:0001,GO:0002;gbkey=CDS;gene=abc{gi};go_function=x%2C y|0002||IEA;go_process=z|0001||IEA;locus_tag={tag};product=protein {gi}{pseudo};protein_id=gnl|extdb|{tag};transl_table=11\n");
        }
    }
    out.into_bytes()
}

/// Gene blobs of the generic profile, and NCBI GFF files, damaged at random must be refused,
/// never panic.
#[test]
fn gff_mutations() {
    use gcompress::genes::{GeneInput, Want};
    use gcompress::gff::{encode_blob, parse_ncbi, raw_contigs, BlobGenome, GffBlob, PROFILE_NCBI};
    quiet_panics();
    let iters: usize = std::env::var("GCOMPRESS_FUZZ_ITERS").ok().and_then(|s| s.parse().ok()).unwrap_or(300);
    let mut r = Rng(0x2545_f491_4f6c_dd1d);
    let mut sites = BTreeMap::new();
    for case in 0..20 {
        let (contigs, g) = genome_with_genes(&mut r);
        let fasta: Vec<u8> = contigs.iter().flat_map(|c| [b">".as_slice(), &c.header, b"\n", &c.seq, b"\n"].concat()).collect();
        let raw = raw_contigs(&fasta);
        let mut gff = ncbi_gff(&contigs, &g);
        if case % 2 == 1 {
            // as NCBI publishes it, with the genes' transcripts
            let text = String::from_utf8(gff).unwrap().replacen("\tRefSeq\tregion\t", "\tRefSeq\ttRNA\t", 1).replacen("gbkey=Src", "gbkey=tRNA;product=t", 1);
            gff = text.replacen("\n", "\n#!genome-build-accession NCBI_Assembly:GCA_1.1\n", 1).into_bytes();
        }
        let (parsed, hash) = parse_ncbi(&GeneInput { gff: &gff, ..Default::default() }, &raw).unwrap_or_else(|e| panic!("case {case}: {e:#}"));
        let names = vec![raw.iter().map(|c| c.name.clone()).collect::<Vec<_>>()];
        let blob = encode_blob(&[BlobGenome { index: 3, genes: &parsed, hash }], &names, PROFILE_NCBI).unwrap();
        let back = GffBlob::parse(&blob).unwrap().genome(0, &raw).unwrap();
        assert_eq!(back, parsed);
        let files = back.render(&raw, Want::ALL).unwrap();
        assert_eq!(files.gff, gff);
        assert_eq!(files.hash(), hash);
        for it in 0..iters / 10 {
            let mut m = blob.clone();
            for _ in 0..1 + r.below(3) {
                let i = r.below(m.len());
                m[i] ^= 1 + r.below(255) as u8;
            }
            if r.below(4) == 0 {
                m.truncate(r.below(m.len()));
            }
            run(&mut sites, "generic gene blob", &format!("case={case} it={it}"), || {
                if let Ok(b) = GffBlob::parse(&m) {
                    if let Ok(gg) = b.genome(0, &raw) {
                        let _ = gg.render(&raw, Want { rna: true, ..Want::ALL });
                    }
                }
            });
            let mut t = gff.clone();
            for _ in 0..1 + r.below(3) {
                let i = r.below(t.len());
                t[i] = b"0123456789\t;=-+.#\n %ACGTxyz"[r.below(27)];
            }
            run(&mut sites, "NCBI GFF", &format!("case={case} it={it}"), || {
                if let Ok((p, _)) = parse_ncbi(&GeneInput { gff: &t, ..Default::default() }, &raw) {
                    let b = encode_blob(&[BlobGenome { index: 0, genes: &p, hash: 0 }], &names, PROFILE_NCBI).unwrap();
                    let back = GffBlob::parse(&b).unwrap().genome(0, &raw).unwrap();
                    assert_eq!(back.render(&raw, Want::ALL).unwrap().gff, t);
                }
            });
        }
    }
    report(&sites);
}
