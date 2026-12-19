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
    for anchors in [0usize, 2] {
        let opts = CodecOptions { anchors, ..Default::default() };
        let (plain, _, _) = pack::encode_pack_from(source(), genomes.len(), total, &opts).unwrap();
        let header_len = pack::read_pack_header(&plain).unwrap().header_len;
        let syms = pack::pack_symbols(&plain, &[]).unwrap();
        let (with_ref, _, _) = pack::encode_pack_from_ref(source(), genomes.len(), total, &CodecOptions::default(), syms.clone()).unwrap();
        let zopts = CodecOptions { seq_codec: pack::SeqCodec::Zstd, ..Default::default() };
        let (zstd_seq, _, _) = pack::encode_pack_from(source(), genomes.len(), total, &zopts).unwrap();
        let none = Vec::new();
        for (tag, bytes, reference) in [("plain", &plain, &none), ("ref", &with_ref, &syms), ("zstd", &zstd_seq, &none)] {
            for it in 0..iters {
                let mut m = bytes.clone();
                let mut case = format!("anchors={anchors} {tag} it={it}");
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
                1 => s[k].0 = r.below(7) as u8,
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
    for (name, offset, len, opens) in [("inside", 16u64, 4u64, true), ("long", 16, 1 << 50, false), ("wraps", u64::MAX - 1, 8, false), ("superblock", 8, 4, false), ("catalogue", 18, 4, false)] {
        let catalog = Catalog {
            taxa: vec!["d__X".into()],
            packs: vec![PackEntry { offset, len, n_genomes: 1, raw_bytes: 10, xxh3: 0, ref_pack: None }],
            genomes: vec![GenomeEntry { accession: "GCF_1.1".into(), ..Default::default() }],
            ..Default::default()
        };
        let cat = zstd::bulk::compress(&catalog.serialize(), 3).unwrap();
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
            Ok(_) => assert!(opens, "{name}: opened"),
            Err(e) => assert!(!opens && e.to_string().contains("outside the archive"), "{name}: {e:#}"),
        }
    }
}
