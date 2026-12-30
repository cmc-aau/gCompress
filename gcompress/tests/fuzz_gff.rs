//! Mutation fuzz of the generic GFF profile's gene columns (third review, B70), as
//! `tests/fuzz_columns.rs` does for tables and Prodigal's: damage *inside* the zstd frames of a
//! gene blob, with lengths made valid again, so the column parsers see it. Run in a debug build, it also catches arithmetic overflow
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

#[allow(clippy::type_complexity)]
fn parts4(blob: &[u8]) -> (u8, Vec<(u64, u64, u64, u64, u64)>, Vec<(String, Vec<u8>)>) {
    let mut r = Reader::new(blob);
    assert_eq!(r.fixed(4).unwrap(), b"GCZG");
    assert_eq!(r.u8().unwrap(), 6);
    let p = r.u8().unwrap();
    let n = r.uvar().unwrap();
    let e = (0..n).map(|_| (r.uvar().unwrap(), r.uvar().unwrap(), r.uvar().unwrap(), r.uvar().unwrap(), r.u64le().unwrap())).collect();
    let nc = r.uvar().unwrap();
    let dir: Vec<(String, u64, usize)> = (0..nc).map(|_| (r.str().unwrap(), r.uvar().unwrap(), r.uvar().unwrap() as usize)).collect();
    let cols = dir.into_iter().map(|(name, _, len)| (name, zstd::stream::decode_all(r.fixed(len).unwrap()).unwrap())).collect();
    (p, e, cols)
}
fn blob4(p: u8, e: &[(u64, u64, u64, u64, u64)], cols: &[(String, Vec<u8>)]) -> Vec<u8> {
    let mut w = Writer::new();
    w.fixed(b"GCZG");
    w.u8(6);
    w.u8(p);
    w.uvar(e.len() as u64);
    for &(a, b, c, d, h) in e {
        w.uvar(a);
        w.uvar(b);
        w.uvar(c);
        w.uvar(d);
        w.u64le(h);
    }
    let fr: Vec<Vec<u8>> = cols.iter().map(|(_, r)| zstd::bulk::compress(r, 1).unwrap()).collect();
    w.uvar(cols.len() as u64);
    for ((n, r), z) in cols.iter().zip(&fr) {
        w.str(n);
        w.uvar(r.len() as u64);
        w.uvar(z.len() as u64);
    }
    for z in &fr {
        w.fixed(z);
    }
    w.buf
}
#[test]
fn generic_gene_column_mutations() {
    use gcompress::genes::{render, GeneInput, Want};
    use gcompress::gff::{encode_blob, parse_gff, raw_contigs, BlobGenome, GffBlob, PROFILE_GFF};
    let iters = env("GCOMPRESS_FUZZ_ITERS", 300) as usize * 10;
    let mut r = Rng(env("GCOMPRESS_FUZZ_SEED", 0x9e37_79b9_7f4a_7c15) | 1);
    quiet_panics();
    let mut sites = BTreeMap::new();
    let (mut parsed, mut ok, mut slow) = (0, 0, 0f64);
    let made: Vec<_> = (0..3)
        .map(|i| {
            let (c, g) = genome_with_genes(&mut r);
            let fasta: Vec<u8> = c.iter().flat_map(|c| [b">".as_slice(), &c.header, b"\n", &c.seq, b"\n"].concat()).collect();
            let raw = raw_contigs(&fasta);
            let _ = render(&g, &c, Want::ALL);
            let mut gff = ncbi_gff(&c, &g);
            if i > 0 {
                // a genome with transcripts, in a file of the kind NCBI publishes
                let mrna = |l: &str| l.replace("\tgene\t", "\tmRNA\t").replace("ID=gene-", "ID=rna-").replace("gbkey=Gene", "gbkey=mRNA;product=x");
                // spliced in genome 2: each gene in two exons, listed from its 5' end
                let two = |l: &str, id: [&str; 2], cds: bool| -> String {
                    let f: Vec<&str> = l.split('\t').collect();
                    let (s, e, minus): (u64, u64, bool) = (f[3].parse().unwrap(), f[4].parse().unwrap(), f[6] == "-");
                    let m = s + (e - s) / 2;
                    let mut parts = [(s, m), (m + 1, e)];
                    if minus {
                        parts.reverse();
                    }
                    let phase = (3 - (parts[0].1 - parts[0].0 + 1) % 3) % 3;
                    let line = |k: usize| {
                        let ph = if !cds { ".".to_string() } else if k == 0 { "0".into() } else { phase.to_string() };
                        format!("{}\t{}\t{}\t{}\t{}\t.\t{}\t{ph}\t{}\n", f[0], f[1], if cds { "CDS" } else { "exon" }, parts[k].0, parts[k].1, f[6], id[k])
                    };
                    line(0) + &line(1)
                };
                let exons = |l: &str| {
                    let tag = l.split("locus_tag=").nth(1).unwrap().split(';').next().unwrap();
                    let id = |k| format!("ID=exon-{tag}-{k};Parent=rna-{tag};Dbxref=GeneID:{};locus_tag={tag}", 100 + tag.len());
                    two(l, [&id(1), &id(2)], false)
                };
                let split = |l: &str| {
                    let a = l.split('\t').nth(8).unwrap().replace("Parent=gene-", "Parent=rna-");
                    two(l, [&a, &a], true)
                };
                let text = String::from_utf8(gff).unwrap().replace("annotwriter\n", "annotwriter\n#!genome-build-accession NCBI_Assembly:GCF_1.1\n");
                gff = text
                    .lines()
                    .map(|l| match (l.contains("\tgene\t"), i > 1 && l.contains("\tCDS\t")) {
                        (true, _) => format!("{l}\n{}\n{}", mrna(l), if i > 1 { exons(l) } else { String::new() }),
                        (_, true) => split(l),
                        _ => format!("{l}\n"),
                    })
                    .collect::<String>()
                    .into_bytes();
            }
            gff.extend_from_slice(b"##FASTA\n");
            for x in &raw {
                gff.extend_from_slice(&[b">".as_slice(), &x.name, b"\n"].concat());
                for l in x.seq.chunks(60) {
                    gff.extend_from_slice(l);
                    gff.push(b'\n');
                }
            }
            let inp = GeneInput { gff: &gff, ..Default::default() };
            let (p, _) = parse_gff(&inp, &raw, PROFILE_GFF).unwrap();
            // the records in another order, and one edited: order and corrections
            let f = p.render(&raw, Want { rna: true, ..Want::ALL }).unwrap();
            let t = String::from_utf8(f.faa).unwrap();
            let mut recs: Vec<String> = t.split('>').skip(1).map(|x| format!(">{x}")).collect();
            recs.reverse();
            recs[1] = recs[1].replacen("K", "W", 1);
            let faa = recs.concat();
            // and some transcripts, one edited
            let t = String::from_utf8(f.rna).unwrap();
            let mut recs: Vec<String> = t.split('>').skip(1).map(|x| format!(">{x}")).collect();
            if i > 0 {
                recs.swap(0, 2);
                recs.pop();
                recs[1] = recs[1].replacen("product=x", "product=y", 1);
            }
            let rna = recs.concat();
            let input = GeneInput { gff: &gff, fna: Some(&f.fna), faa: Some(faa.as_bytes()), rna: (i > 0).then_some(rna.as_bytes()), ..Default::default() };
            let (p, h) = parse_gff(&input, &raw, PROFILE_GFF).unwrap();
            (raw, p, h)
        })
        .collect();
    let names: Vec<Vec<Vec<u8>>> = made.iter().map(|m| m.0.iter().map(|c| c.name.clone()).collect()).collect();
    let bgs: Vec<BlobGenome> = made.iter().enumerate().map(|(i, m)| BlobGenome { index: i as u32, genes: &m.1, hash: m.2 }).collect();
    let blob = encode_blob(&bgs, &names, PROFILE_GFF).unwrap();
    let (p, e, cols) = parts4(&blob);
    let b = GffBlob::parse(&blob4(p, &e, &cols)).unwrap();
    for (i, m) in made.iter().enumerate() {
        assert_eq!(b.genome(i, &m.0).unwrap(), m.1);
    }
    for it in 0..iters {
        let mut m = cols.clone();
        let mut en = e.clone();
        let k = r.below(m.len());
        let mut case = format!("it={it} col={}", m[k].0);
        if it % 3 == 0 {
            case += &widen(&mut r, &mut m[k].1, 0);
        } else {
            case += &damage(&mut r, &mut m[k].1);
        }
        if r.below(10) == 0 {
            let x = r.below(3);
            match r.below(3) {
                0 => en[x].1 = [0, 1, 1 << 31][r.below(3)],
                1 => en[x].2 = [0, 1, u64::MAX, 1 << 40, en[x].2 + 1][r.below(5)],
                _ => en[x].3 = 1 << 31,
            }
            case += &format!(" entry {:?}", en[x]);
        }
        let bytes = blob4(p, &en, &m);
        let t = std::time::Instant::now();
        run(&mut sites, "generic blob", &case, || {
            let Ok(b) = GffBlob::parse(&bytes) else { return };
            parsed += 1;
            for slot in 0..3 {
                for w in [&made[slot], &made[(slot + 1) % 3]] {
                    if let Ok(g) = b.genome(slot, &w.0) {
                        let _ = g.fixed_records();
                        if g.render(&w.0, Want { rna: true, ..Want::ALL }).is_ok() {
                            ok += 1;
                        }
                    }
                }
            }
        });
        slow = slow.max(t.elapsed().as_secs_f64());
    }
    eprintln!("generic fuzz: {iters} cases, {parsed} parsed, {ok} rendered, slowest {slow:.3} s");
    report(&sites);
}
