//! Mutation fuzz of the column parsers (from the second review): damage *inside* the zstd
//! frames of table columns and gene-blob columns, with checksums and lengths made valid again,
//! so the column parsers see it. Run in a debug build, it also catches arithmetic overflow
//! (review B46). `tests/hostile.rs` and `table::tests::hostile_blobs` flip bytes of the
//! stored blobs, which the per-column checksums (tables) or zstd (genes) mostly stop.

use gcompress::varint::{Reader, Writer};
use std::collections::BTreeMap;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::Mutex;

static LAST_PANIC: Mutex<String> = Mutex::new(String::new());

fn quiet_panics() {
    std::panic::set_hook(Box::new(|info| {
        let at = info.location().map(|l| format!("{}:{}", l.file(), l.line())).unwrap_or_default();
        *LAST_PANIC.lock().unwrap_or_else(|e| e.into_inner()) = at;
    }));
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

fn run(sites: &mut BTreeMap<String, (usize, String)>, name: &str, case: &str, f: impl FnOnce()) {
    if let Err(e) = catch_unwind(AssertUnwindSafe(f)) {
        let at = LAST_PANIC.lock().unwrap_or_else(|e| e.into_inner()).clone();
        let key = format!("{name} at {at}: {}", panic_text(e).chars().take(90).collect::<String>());
        sites.entry(key).or_insert((0, case.to_string())).0 += 1;
    }
}

fn report(sites: &BTreeMap<String, (usize, String)>) {
    for (site, (n, case)) in sites {
        eprintln!("PANIC x{n}: {site}   e.g. {case}");
    }
    assert!(sites.is_empty(), "{} distinct panic sites", sites.len());
}

fn env(name: &str, default: u64) -> u64 {
    std::env::var(name).ok().and_then(|s| s.parse().ok()).unwrap_or(default)
}

/// Damage a decompressed column; returns a description.
fn damage(r: &mut Rng, raw: &mut Vec<u8>) -> String {
    let mut what = String::new();
    for _ in 0..1 + r.below(3) {
        match r.below(8) {
            0 if !raw.is_empty() => {
                let l = r.below(raw.len());
                raw.truncate(l);
                what += &format!(" trunc {l}");
            }
            1 => {
                let n = 1 + r.below(9);
                for _ in 0..n {
                    raw.push(r.next() as u8);
                }
                what += &format!(" grow {n}");
            }
            2 if !raw.is_empty() => {
                let i = r.below(raw.len());
                raw[i] = [0u8, 0xff, 0x80, 0x7f, 1, 8, 9][r.below(7)];
                what += &format!(" [{i}]={}", raw[i]);
            }
            3 if raw.len() > 8 => {
                // a run of 0xff: varints and planes at their largest
                let i = r.below(raw.len() - 8);
                let n = 1 + r.below(8);
                raw[i..i + n].fill(0xff);
                what += &format!(" ff[{i}..+{n}]");
            }
            _ if !raw.is_empty() => {
                let (i, x) = (r.below(raw.len()), 1 + r.below(255) as u8);
                raw[i] ^= x;
                what += &format!(" [{i}]^={x}");
            }
            _ => {}
        }
    }
    what
}


/// Rewrite byte planes (`[width][planes]` from `at`) eight bytes wide, with some values at the
/// extremes: the arithmetic that follows the plane reader sees numbers no encoder writes.
fn widen(r: &mut Rng, raw: &mut Vec<u8>, at: usize) -> String {
    let Some(&width) = raw.get(at) else { return String::new() };
    let width = width as usize;
    if width == 0 || width > 8 || !(raw.len() - at - 1).is_multiple_of(width) {
        return String::new();
    }
    let n = (raw.len() - at - 1) / width;
    let mut vals = vec![0u64; n];
    for k in 0..width {
        for (v, &b) in vals.iter_mut().zip(&raw[at + 1 + k * n..at + 1 + (k + 1) * n]) {
            *v |= u64::from(b) << (8 * k);
        }
    }
    let mut what = String::from(" widen");
    for _ in 0..1 + r.below(4) {
        if n == 0 {
            break;
        }
        let i = r.below(n);
        vals[i] = [u64::MAX, u64::MAX - 1, 1 << 63, (1 << 63) - 1, 1 << 62, u64::from(u32::MAX), u64::from(u32::MAX) + 1, r.next()][r.below(8)];
        what += &format!(" v[{i}]={:#x}", vals[i]);
    }
    raw.truncate(at);
    raw.push(8);
    for k in 0..8 {
        raw.extend(vals.iter().map(|v| (v >> (8 * k)) as u8));
    }
    what
}

// ---------------------------------------------------------------------------------------------
// tables

struct TCol {
    name: String,
    ty: u8,
    nulls: u64,
    raw: Vec<u8>,
}

fn table_parts(blob: &[u8]) -> (u64, Vec<TCol>) {
    let mut r = Reader::new(blob);
    assert_eq!(r.fixed(4).unwrap(), b"GCZT");
    assert_eq!(r.u8().unwrap(), 1);
    let rows = r.uvar().unwrap();
    let n = r.uvar().unwrap() as usize;
    let mut dir = Vec::new();
    for _ in 0..n {
        dir.push((r.str().unwrap(), r.u8().unwrap(), r.uvar().unwrap(), r.uvar().unwrap() as usize, r.u64le().unwrap()));
    }
    let cols = dir.into_iter().map(|(name, ty, nulls, len, _)| TCol { name, ty, nulls, raw: zstd::stream::decode_all(r.fixed(len).unwrap()).unwrap() }).collect();
    assert!(r.is_empty());
    (rows, cols)
}

fn table_blob(rows: u64, cols: &[TCol]) -> Vec<u8> {
    let frames: Vec<Vec<u8>> = cols.iter().map(|c| zstd::bulk::compress(&c.raw, 3).unwrap()).collect();
    let mut w = Writer::new();
    w.fixed(b"GCZT");
    w.u8(1);
    w.uvar(rows);
    w.uvar(cols.len() as u64);
    for (c, z) in cols.iter().zip(&frames) {
        w.str(&c.name);
        w.u8(c.ty);
        w.uvar(c.nulls);
        w.uvar(z.len() as u64);
        w.u64le(xxhash_rust::xxh3::xxh3_64(z));
    }
    for z in &frames {
        w.fixed(z);
    }
    w.buf
}

#[test]
fn table_column_mutations() {
    use gcompress::table::{encode_raw, summarise, RawTable, StoredTable};
    let iters = env("GCOMPRESS_FUZZ_ITERS", 300) as usize * 20;
    let mut r = Rng(env("GCOMPRESS_FUZZ_SEED", 0x1234_5678_9abc_def1) | 1);
    let dir = tempfile::tempdir().unwrap();
    let mut text = String::from("accession\tint\tbig\treal\tdec\tflag\tdate\tdict\tfree\tempty\n");
    for i in 0..300u64 {
        let null = |k: u64, s: String| if i % k == 0 { String::new() } else { s };
        text += &format!(
            "GCF_{i:09}.1\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t\n",
            null(7, format!("{}", i as i64 * 37 - 4000)),
            null(11, format!("{}", (i as i64 - 150) * 1_000_000_007_000)),
            null(5, format!("{:e}", (i as f64 + 0.123456789).powi(7))),
            null(9, format!("{:.2}", i as f64 / 7.0)),
            null(4, (if i % 3 == 0 { "t" } else { "f" }).to_string()),
            null(6, format!("20{:02}-{:02}-{:02}", i % 30, 1 + i % 12, 1 + i % 28)),
            null(8, ["Denmark", "Canada", "Australia: Brisbane", "é"][(i % 4) as usize].to_string()),
            null(10, format!("free text {i} \u{e9}\u{4e2d}")),
        );
    }
    let p = dir.path().join("t.tsv");
    std::fs::write(&p, text).unwrap();
    let mut raw = RawTable::read(&[p]).unwrap();
    raw.set_key(None).unwrap();
    let (nt, _) = encode_raw("t", &raw, &[], &|_| true, "t.tsv").unwrap();
    let (rows, cols) = table_parts(&nt.blob);
    eprintln!("table: {rows} rows; columns {:?}", cols.iter().map(|c| (c.name.as_str(), c.ty, c.nulls, c.raw.len())).collect::<Vec<_>>());
    // the rebuilt blob is the table
    let back = StoredTable::parse(table_blob(rows, &cols), 1 << 20).unwrap().decode_all().unwrap();
    assert_eq!(back.len(), cols.len());

    quiet_panics();
    let mut sites = BTreeMap::new();
    let (mut parsed, mut decoded) = (0usize, 0usize);
    for it in 0..iters {
        let mut m: Vec<TCol> = cols.iter().map(|c| TCol { name: c.name.clone(), ty: c.ty, nulls: c.nulls, raw: c.raw.clone() }).collect();
        let mut rows = rows;
        let k = r.below(m.len());
        let mut case = format!("it={it} col={}", m[k].name);
        if it % 3 == 0 && matches!(m[k].ty, 1 | 2 | 3 | 16) {
            // flags, presence bits, (real: mode and digits), then the planes
            let mut at = 1 + if m[k].raw[0] == 1 { (rows as usize).div_ceil(8) } else { 0 };
            if m[k].ty == 2 {
                at += if m[k].raw.get(at) == Some(&1) { 2 } else { 1 };
            }
            case += &widen(&mut r, &mut m[k].raw, at);
        } else {
            case += &damage(&mut r, &mut m[k].raw);
        }
        match r.below(12) {
            0 => {
                m[k].ty = r.below(8) as u8;
                case += &format!(" type={}", m[k].ty);
            }
            1 => {
                m[k].nulls = [0, 1, rows, m[k].nulls + 1, m[k].nulls.saturating_sub(1)][r.below(5)];
                case += &format!(" nulls={}", m[k].nulls);
            }
            2 => {
                rows = [0, 1, rows - 1, rows + 1, rows * 8, 1 << 20][r.below(6)];
                case += &format!(" rows={rows}");
            }
            3 => {
                // another column's payload under this column's type
                let j = r.below(m.len());
                m[k].raw = cols[j].raw.clone();
                case += &format!(" payload of {}", cols[j].name);
            }
            _ => {}
        }
        let blob = table_blob(rows, &m);
        run(&mut sites, "table", &case, || {
            let Ok(s) = StoredTable::parse(blob, 1 << 20) else { return };
            parsed += 1;
            for i in 0..s.n_columns() {
                let Ok(c) = s.decode(i) else { continue };
                decoded += 1;
                let mut out = String::new();
                for row in 0..s.rows {
                    let _ = c.cell(row);
                    c.write_text(row, &mut out);
                }
                let _ = summarise(&c);
                let _ = c.null_count();
            }
            if let Ok(all) = s.decode_all() {
                let _ = RawTable::from_columns(&s.names(), &all);
            }
        });
    }
    eprintln!("table fuzz: {iters} cases, {parsed} parsed, {decoded} columns decoded");
    report(&sites);
}

// ---------------------------------------------------------------------------------------------
// gene blobs

struct GBlob {
    flags: u8,
    entries: Vec<(u64, u64, u64, u64)>,
    cols: Vec<(String, Vec<u8>)>,
}

fn gene_parts(blob: &[u8]) -> GBlob {
    let mut r = Reader::new(blob);
    assert_eq!(r.fixed(4).unwrap(), b"GCZG");
    assert_eq!(r.u8().unwrap(), 1);
    let flags = r.u8().unwrap();
    let n = r.uvar().unwrap();
    let entries = (0..n).map(|_| (r.uvar().unwrap(), r.uvar().unwrap(), r.uvar().unwrap(), r.u64le().unwrap())).collect();
    let nc = r.uvar().unwrap();
    let dir: Vec<(String, u64, usize)> = (0..nc).map(|_| (r.str().unwrap(), r.uvar().unwrap(), r.uvar().unwrap() as usize)).collect();
    let cols = dir.into_iter().map(|(name, _, len)| (name, zstd::stream::decode_all(r.fixed(len).unwrap()).unwrap())).collect();
    assert!(r.is_empty());
    GBlob { flags, entries, cols }
}

fn gene_blob(b: &GBlob) -> Vec<u8> {
    let mut w = Writer::new();
    w.fixed(b"GCZG");
    w.u8(1);
    w.u8(b.flags);
    w.uvar(b.entries.len() as u64);
    for &(index, contigs, genes, hash) in &b.entries {
        w.uvar(index);
        w.uvar(contigs);
        w.uvar(genes);
        w.u64le(hash);
    }
    let frames: Vec<Vec<u8>> = b.cols.iter().map(|(_, raw)| zstd::bulk::compress(raw, 3).unwrap()).collect();
    w.uvar(b.cols.len() as u64);
    for ((name, raw), z) in b.cols.iter().zip(&frames) {
        w.str(name);
        w.uvar(raw.len() as u64);
        w.uvar(z.len() as u64);
    }
    for z in &frames {
        w.fixed(z);
    }
    w.buf
}

fn dna(r: &mut Rng, n: usize) -> Vec<u8> {
    (0..n).map(|_| b"ACGT"[r.below(4)]).collect()
}

/// As in `tests/hostile.rs`, with genes that run off the contig ends added by `edges`.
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

#[test]
fn gene_column_mutations() {
    use gcompress::genes::{encode_blob, parse_prodigal, render, Blob, BlobGenome, GeneInput, Want};
    let iters = env("GCOMPRESS_FUZZ_ITERS", 300) as usize * 5;
    let mut r = Rng(env("GCOMPRESS_FUZZ_SEED", 0x9e37_79b9_7f4a_7c15) | 1);
    quiet_panics();
    let mut sites = BTreeMap::new();
    let (mut parsed, mut genomes_ok, mut rendered) = (0usize, 0usize, 0usize);
    for keep in [false, true] {
        // three genomes in one blob
        let made: Vec<_> = (0..3).map(|_| genome_with_genes(&mut r)).collect();
        let mut inputs = Vec::new();
        for (contigs, g) in &made {
            let gff = render(g, contigs, Want::ALL).unwrap().gff;
            let (p, hash) = parse_prodigal(&GeneInput { gff: &gff, ..Default::default() }, contigs, keep).unwrap();
            inputs.push((p, hash));
        }
        let bgs: Vec<BlobGenome> = inputs.iter().zip(&made).enumerate().map(|(i, ((p, hash), (contigs, _)))| BlobGenome::new(i as u32 * 2, p, *hash, contigs).unwrap()).collect();
        let blob = encode_blob(&bgs, keep).unwrap();
        let parts = gene_parts(&blob);
        assert!(Blob::parse(&gene_blob(&parts)).is_ok());
        for it in 0..iters {
            let mut m = GBlob { flags: parts.flags, entries: parts.entries.clone(), cols: parts.cols.clone() };
            let k = r.below(m.cols.len());
            let mut case = format!("scores={keep} it={it} col={}", m.cols[k].0);
            if it % 3 == 0 && k >= 2 {
                case += &widen(&mut r, &mut m.cols[k].1, 0);
            } else {
                case += &damage(&mut r, &mut m.cols[k].1);
            }
            match r.below(10) {
                0 => {
                    let e = r.below(m.entries.len());
                    m.entries[e].1 = [0, 1, m.entries[e].1 + 1, m.entries[e].1.saturating_sub(1), 1 << 31][r.below(5)];
                    case += &format!(" entry {e} contigs={}", m.entries[e].1);
                }
                1 => {
                    let e = r.below(m.entries.len());
                    m.entries[e].2 = [0, 1, m.entries[e].2 + 1, m.entries[e].2.saturating_sub(1), 1 << 31][r.below(5)];
                    case += &format!(" entry {e} genes={}", m.entries[e].2);
                }
                2 => {
                    m.flags ^= 1;
                    case += " flags^=1";
                }
                3 => {
                    let j = r.below(m.cols.len());
                    m.cols[k].1 = parts.cols[j].1.clone();
                    case += &format!(" payload of {}", parts.cols[j].0);
                }
                _ => {}
            }
            let bytes = gene_blob(&m);
            run(&mut sites, "gene blob", &case, || {
                let Ok(b) = Blob::parse(&bytes) else { return };
                parsed += 1;
                for slot in 0..b.entries.len().min(4) {
                    // the genome's own contigs, and another genome's
                    for (contigs, _) in [&made[slot.min(2)], &made[(slot + 1) % 3]] {
                        if let Ok(gg) = b.genome(slot, contigs) {
                            genomes_ok += 1;
                            if render(&gg, contigs, Want::ALL).is_ok() {
                                rendered += 1;
                            }
                        }
                    }
                }
            });
        }
    }
    eprintln!("gene fuzz: {} cases, {parsed} parsed, {genomes_ok} genomes read, {rendered} rendered", iters * 2);
    report(&sites);
}
