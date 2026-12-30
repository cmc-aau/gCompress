use gcompress::archive::{append_archive, build_archive, AppendOptions, Archive, BuildOptions};
use gcompress::pack::CodecOptions;
use gcompress::plan::{plan_packs, read_genomes_tsv, PlanOptions};
use std::collections::HashMap;
use std::io::Write;
use std::sync::Mutex;

fn random_seq(n: usize, seed: &mut u64) -> Vec<u8> {
    (0..n)
        .map(|_| {
            *seed ^= *seed << 13;
            *seed ^= *seed >> 7;
            *seed ^= *seed << 17;
            b"ACGT"[(*seed % 4) as usize]
        })
        .collect()
}

fn fasta(records: &[(&str, &[u8])], width: usize) -> Vec<u8> {
    let mut out = Vec::new();
    for (h, s) in records {
        out.push(b'>');
        out.extend_from_slice(h.as_bytes());
        out.push(b'\n');
        for c in s.chunks(width) {
            out.extend_from_slice(c);
            out.push(b'\n');
        }
    }
    out
}

#[test]
fn build_extract_roundtrip() {
    let dir = tempfile::tempdir().unwrap();
    let mut seed = 0x9e3779b97f4a7c15u64;
    let base = random_seq(50_000, &mut seed);
    let taxa = [
        "d__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__G1 alpha",
        "d__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__G1 beta",
        "d__Bacteria;p__P1;c__C1;o__O1;f__F2;g__G2;s__G2 gamma",
        "d__Archaea;p__A1;c__C9;o__O9;f__F9;g__G9;s__G9 delta",
    ];
    let mut tsv = String::new();
    let mut expected: HashMap<String, Vec<u8>> = HashMap::new();
    for i in 0..24 {
        let mut s = base.clone();
        for k in 0..50 {
            let p = (i * 997 + k * 1013) % s.len();
            s[p] = b"ACGT"[(i + k) % 4];
        }
        let acc = format!("GCF_{:09}.1", i);
        let mut data = fasta(&[(&format!("ctg1 genome {i}"), &s[..30_000]), ("ctg2 plasmid", &s[30_000..])], if i % 5 == 0 { 60 } else { 80 });
        if i == 7 {
            data = b"weird\r\nnot fasta\r\n".to_vec(); // must be stored verbatim
        }
        if i == 8 {
            data.pop(); // no final newline
        }
        let path = if i % 2 == 0 {
            let p = dir.path().join(format!("{acc}.fna.gz"));
            let mut e = flate2::write::GzEncoder::new(std::fs::File::create(&p).unwrap(), flate2::Compression::fast());
            e.write_all(&data).unwrap();
            e.finish().unwrap();
            p
        } else {
            let p = dir.path().join(format!("{acc}.fna"));
            std::fs::write(&p, &data).unwrap();
            p
        };
        // spaces around an accession are not part of it
        let prefix = if i % 3 == 0 { " " } else { "" };
        tsv.push_str(&format!("{prefix}{acc}\t{}\t{}\n", path.display(), taxa[i % taxa.len()]));
        expected.insert(acc, data);
    }
    let tsv_path = dir.path().join("genomes.tsv");
    std::fs::write(&tsv_path, tsv).unwrap();

    let genomes = read_genomes_tsv(&tsv_path).unwrap();
    // small packs so the test exercises pooling and splitting
    let packs = plan_packs(&genomes, None, &PlanOptions { min_pack_bases: 150_000, max_pack_bases: 200_000, ..Default::default() });
    assert!(packs.len() > 2);
    for anchors in [0usize, 2] {
        check_archive(&dir, &genomes, &packs, &expected, anchors);
    }
    check_append(&dir, &genomes, &expected);
}

/// Packs that get a reference pack are split at its size, between 250 Mbp and the largest pack;
/// a stated size is taken as it is; packs without a reference are not split.
fn check_append_split(cat: &gcompress::catalog::Catalog, like: &gcompress::plan::InputGenome) {
    let none = HashMap::new();
    let largest = |reference: u64, taxonomy: &str, ref_pack_bases: Option<u64>| {
        let mut cat = cat.clone();
        cat.packs.iter_mut().for_each(|p| p.raw_bytes = reference);
        let n = 500; // 2.5 Gbp
        let new: Vec<_> = (0..n).map(|i| gcompress::plan::InputGenome { accession: format!("NEW_{i}"), taxonomy: taxonomy.into(), est_bases: 5_000_000, ..like.clone() }).collect();
        let (packs, refs) = gcompress::archive::plan_append(&cat, &none, &new, None, &PlanOptions { ref_pack_bases, ..Default::default() });
        assert_eq!(packs.iter().map(Vec::len).sum::<usize>(), n);
        (packs.iter().map(Vec::len).max().unwrap() * 5, refs.iter().all(Option::is_some))
    };
    let new_phylum = "d__Bacteria;p__P9;c__C9;o__O9;f__F9;g__G9;s__G9 nova";
    assert_eq!(largest(1_000_000, &like.taxonomy, None), (250, true));
    assert_eq!(largest(600_000_000, &like.taxonomy, None), (600, true));
    assert_eq!(largest(2_000_000_000, &like.taxonomy, None), (2000, true));
    // a pack and its reference have 4 Gbp together
    assert_eq!(largest(2_100_000_000, &like.taxonomy, None), (1900, true));
    assert_eq!(largest(1_000_000, &like.taxonomy, Some(1_000_000_000)), (1000, true));
    // no relative in the archive: split evenly, and only above the largest pack
    assert_eq!(largest(1_000_000, new_phylum, None), (1250, false));
}

/// Build from the first 16 genomes, then append the rest while removing one genome and
/// reclassifying the G2 species; the archive must then match a fresh catalogue.
fn check_append(dir: &tempfile::TempDir, genomes: &[gcompress::plan::InputGenome], expected: &HashMap<String, Vec<u8>>) {
    use gcompress::archive::{append_archive, AppendOptions};
    let out = dir.path().join("append.gcz");
    let opts = BuildOptions { codec: CodecOptions::default(), params: "test".into(), verbose: false, verify: true, ..Default::default() };
    let popts = PlanOptions { min_pack_bases: 150_000, max_pack_bases: 200_000, ..Default::default() };
    let first: Vec<_> = genomes[..16].to_vec();
    build_archive(&first, &plan_packs(&first, None, &popts), &out, &opts).unwrap();
    let len0 = std::fs::metadata(&out).unwrap().len();

    let ar = Archive::open(&out).unwrap();
    let (fresh, skipped) = ar.new_genomes(genomes.to_vec());
    assert_eq!((fresh.len(), skipped), (8, 16));
    let n_packs0 = ar.catalog.packs.len();
    drop(ar);
    let new_g2 = "d__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__G1 gamma";
    let retaxonomy: HashMap<String, String> = genomes
        .iter()
        .map(|g| {
            let a = gcompress::catalog::normalize_accession(&g.accession).to_string();
            (a, if g.taxonomy.contains("g__G2") { new_g2.to_string() } else { g.taxonomy.clone() })
        })
        .collect();
    let fresh: Vec<_> = fresh.into_iter().map(|mut g| {
        if g.taxonomy.contains("g__G2") {
            g.taxonomy = new_g2.to_string();
        }
        g
    }).collect();
    let (packs, refs) = {
        let ar = Archive::open(&out).unwrap();
        gcompress::archive::plan_append(&ar.catalog, &retaxonomy, &fresh, None, &popts)
    };
    assert_eq!(packs.iter().map(|p| p.len()).sum::<usize>(), 8);
    check_append_split(&Archive::open(&out).unwrap().catalog, &genomes[0]);
    let aopts = AppendOptions { remove: vec![" GCF_000000003.1".into()], retaxonomy, ..Default::default() };
    let s = append_archive(&out, &fresh, &packs, &refs, &opts, &aopts).unwrap();
    assert_eq!((s.build.n_genomes, s.removed), (8, 1));
    assert!(s.with_reference > 0, "new packs of existing taxa reference old packs");
    assert_eq!(s.retaxonomized, 4, "G2 genomes among the first 16");
    assert!(s.build.archive_bytes > len0);

    let ar = Archive::open(&out).unwrap();
    assert!(ar.catalog.packs.len() > n_packs0);
    assert!(ar.catalog.packs.iter().any(|p| p.ref_pack.is_some()));
    assert_eq!(ar.catalog.genomes.len(), 23);
    assert!(ar.resolve_accessions(["GCF_000000003.1"].into_iter()).1.len() == 1);
    assert_eq!(ar.catalog.genomes_in_taxon("g__G2").len(), 0);
    assert_eq!(ar.catalog.genomes_in_taxon("g__G1").len(), 12 + 6);
    assert_eq!(ar.catalog.genomes_in_taxon("d__Archaea").len(), 6 - 1);
    assert!(ar.catalog.taxa.iter().all(|t| !t.contains("g__G2")), "unused taxa are dropped");
    let got = Mutex::new(HashMap::new());
    let all: Vec<u32> = (0..ar.catalog.genomes.len() as u32).collect();
    ar.par_for_each(&all, true, |g, d| {
        got.lock().unwrap().insert(g.accession.clone(), d.to_vec());
        Ok(())
    })
    .unwrap();
    let mut want = expected.clone();
    want.remove("GCF_000000003.1");
    assert_eq!(got.into_inner().unwrap(), want);
    for id in 0..ar.catalog.genomes.len() as u32 {
        ar.par_for_each(&[id], true, |g, d| {
            assert_eq!(d, &want[&g.accession][..], "append {}", g.accession);
            Ok(())
        })
        .unwrap();
    }
}

fn check_archive(
    dir: &tempfile::TempDir,
    genomes: &[gcompress::plan::InputGenome],
    packs: &[Vec<usize>],
    expected: &HashMap<String, Vec<u8>>,
    anchors: usize,
) {
    let out = dir.path().join(format!("test_{anchors}.gcz"));
    let opts = BuildOptions { codec: CodecOptions { seq_level: 3, anchors, ..Default::default() }, params: "test".into(), verbose: false, verify: true, ..Default::default() };
    let summary = build_archive(genomes, packs, &out, &opts).unwrap();
    assert_eq!(summary.n_genomes, 24);
    assert_eq!(summary.raw_mode_genomes, 1);
    assert!(summary.archive_bytes < summary.raw_bytes / 5, "poor compression: {summary:?}");

    let ar = Archive::open(&out).unwrap();
    // all genomes, verified
    let got = Mutex::new(HashMap::new());
    let all: Vec<u32> = (0..ar.catalog.genomes.len() as u32).collect();
    ar.par_for_each(&all, true, |g, d| {
        got.lock().unwrap().insert(g.accession.clone(), d.to_vec());
        Ok(())
    })
    .unwrap();
    assert_eq!(&got.into_inner().unwrap(), expected);

    // every genome on its own (exercises partial pack decoding)
    for id in 0..ar.catalog.genomes.len() as u32 {
        ar.par_for_each(&[id], true, |g, d| {
            assert_eq!(d, &expected[&g.accession][..], "anchors={anchors} {}", g.accession);
            Ok(())
        })
        .unwrap();
    }

    // taxon queries
    assert_eq!(ar.catalog.genomes_in_taxon("g__G1").len(), 12);
    assert_eq!(ar.catalog.genomes_in_taxon("f__F2").len(), 6);
    assert_eq!(ar.catalog.genomes_in_taxon("d__Archaea").len(), 6);
    assert_eq!(ar.catalog.genomes_in_taxon("d__Bacteria;p__P1;c__C1;o__O1;f__F1").len(), 12);

    // single genome by accession (with GTDB prefix)
    let (ids, missing) = ar.resolve_accessions([" GCF_000000013.1", "GCF_999.1"].into_iter());
    assert_eq!(missing, vec!["GCF_999.1".to_string()]);
    let one = Mutex::new(Vec::new());
    ar.par_for_each(&ids, true, |_, d| {
        *one.lock().unwrap() = d.to_vec();
        Ok(())
    })
    .unwrap();
    assert_eq!(one.into_inner().unwrap(), expected["GCF_000000013.1"]);
}

#[test]
fn rejects_corruption() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("g.fna");
    std::fs::write(&p, b">a\nACGTACGT\n").unwrap();
    let tsv = dir.path().join("g.tsv");
    std::fs::write(&tsv, format!("GCF_1.1\t{}\ts__X\n", p.display())).unwrap();
    let genomes = read_genomes_tsv(&tsv).unwrap();
    let packs = plan_packs(&genomes, None, &PlanOptions::default());
    let out = dir.path().join("t.gcz");
    build_archive(&genomes, &packs, &out, &BuildOptions { codec: CodecOptions::default(), params: String::new(), verbose: false, verify: true, ..Default::default() }).unwrap();
    let mut bytes = std::fs::read(&out).unwrap();
    bytes[20] ^= 0xff; // inside the first pack
    std::fs::write(&out, &bytes).unwrap();
    let ar = Archive::open(&out).unwrap();
    assert!(ar.par_for_each(&[0], true, |_, _| Ok(())).is_err());
}

fn test_opts(anchors: usize) -> BuildOptions {
    BuildOptions { codec: CodecOptions { anchors, ..Default::default() }, params: String::new(), verbose: false, verify: true, ..Default::default() }
}

/// Write `files` (accession, content) plus a genome table; all one species.
fn write_inputs(dir: &std::path::Path, files: &[(&str, Vec<u8>)]) -> Vec<gcompress::plan::InputGenome> {
    let mut tsv = String::new();
    for (acc, data) in files {
        let p = dir.join(format!("{acc}.fna"));
        std::fs::write(&p, data).unwrap();
        tsv.push_str(&format!("{acc}\t{}\td__B;s__X\n", p.display()));
    }
    let t = dir.join("genomes.tsv");
    std::fs::write(&t, tsv).unwrap();
    read_genomes_tsv(&t).unwrap()
}

fn verify_all(path: &std::path::Path, files: &[(&str, Vec<u8>)]) {
    let ar = Archive::open(path).unwrap();
    let expected: HashMap<&str, &Vec<u8>> = files.iter().map(|(a, d)| (*a, d)).collect();
    assert_eq!(ar.catalog.genomes.len(), files.len());
    for id in 0..files.len() as u32 {
        // one at a time, so the partial-decode path is used as well
        ar.par_for_each(&[id], true, |g, d| {
            assert_eq!(&**d, &expected[g.accession.as_str()][..], "{}", g.accession);
            Ok(())
        })
        .unwrap();
    }
    let all: Vec<u32> = (0..files.len() as u32).collect();
    ar.par_for_each(&all, true, |_, _| Ok(())).unwrap();
}

/// Anchor mode makes a block per genome; genomes without any ACGT give empty blocks, which the
/// decoder used to reject ("bad gseq block count").
#[test]
fn anchors_with_genomes_lacking_acgt() {
    let dir = tempfile::tempdir().unwrap();
    let mut files: Vec<(&str, Vec<u8>)> = vec![("G_a.1", b">a\nA\n".to_vec())];
    for acc in ["G_n1.1", "G_n2.1", "G_n3.1", "G_n4.1"] {
        files.push((acc, format!("not fasta {acc}\n").into_bytes()));
    }
    files.push(("G_e.1", Vec::new()));
    files.push(("G_N.1", b">n\nNNNNNNNN\n".to_vec()));
    let genomes = write_inputs(dir.path(), &files);
    let packs = plan_packs(&genomes, None, &PlanOptions::default());
    for anchors in [0usize, 1, 3] {
        let out = dir.path().join(format!("a{anchors}.gcz"));
        build_archive(&genomes, &packs, &out, &test_opts(anchors)).unwrap();
        verify_all(&out, &files);
    }
    let out = dir.path().join("p.gcz");
    build_archive(&genomes, &packs, &out, &in_pieces(5)).unwrap();
    verify_all(&out, &files);
}

fn in_pieces(pieces: u64) -> BuildOptions {
    BuildOptions { codec: CodecOptions { pieces, ..Default::default() }, ..test_opts(0) }
}

/// Packs in pieces: with and without a reference pack, in a build and an append, within a memory
/// budget, with genomes that cannot be read, and whatever the number of threads.
#[test]
fn a_build_in_pieces() {
    let dir = tempfile::tempdir().unwrap();
    let mut seed = 12u64;
    let bases = [random_seq(30_000, &mut seed), random_seq(4_000, &mut seed)];
    let names: Vec<String> = (0..24).map(|i| format!("G_{i:02}.1")).collect();
    let files: Vec<(&str, Vec<u8>)> = names
        .iter()
        .enumerate()
        .map(|(i, acc)| {
            let mut s = bases[i % 2].clone();
            s[i * 100] = b'N';
            s[i * 90..i * 90 + 50].make_ascii_lowercase();
            (&acc[..], if i == 7 { b"not fasta".to_vec() } else { fasta(&[("c", &s), ("d", &s[..70 * i])], 70) })
        })
        .collect();
    let genomes = write_inputs(dir.path(), &files);
    let packs: Vec<Vec<usize>> = (0..6).map(|p| (4 * p..4 * p + 4).collect()).collect();
    let refs = vec![None, None, Some(0), Some(1), Some(0), Some(0)];
    let packs_of = |path: &std::path::Path| -> Vec<Vec<u8>> {
        let ar = Archive::open(path).unwrap();
        (0..ar.catalog.packs.len() as u32).map(|p| ar.read_pack_bytes(p).unwrap()).collect()
    };
    let out = dir.path().join("p.gcz");
    let mut made = Vec::new();
    for (max_memory, references) in [(None, Vec::new()), (Some(1), Vec::new()), (None, refs.clone())] {
        build_archive(&genomes, &packs, &out, &BuildOptions { max_memory, references, ..in_pieces(7_000) }).unwrap();
        verify_all(&out, &files);
        for threads in [1, 3] {
            rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap().install(|| verify_all(&out, &files));
        }
        made.push(packs_of(&out));
    }
    assert!(made[0] == made[1] && made[0][..2] == made[2][..2] && made[0][2..] != made[2][2..]);
    assert!(made[0].iter().all(|p| p.windows(4).any(|w| w == b"GSQ7")));

    // an archive of whole packs takes packs in pieces, and the other way round
    for (first, then) in [(test_opts(0), in_pieces(7_000)), (in_pieces(7_000), test_opts(0))] {
        build_archive(&genomes[..12], &packs[..3], &out, &first).unwrap();
        append_archive(&out, &genomes[12..], &[vec![0, 1, 2, 3], (4..12).collect()], &[Some(0), Some(2)], &then, &AppendOptions::default()).unwrap();
        verify_all(&out, &files);
    }

    // genomes that cannot be read, two of them in one pack: left out, or all told
    for i in [4, 6, 17] {
        std::fs::remove_file(&genomes[i].path).unwrap();
    }
    let e = build_archive(&genomes, &packs, &dir.path().join("x.gcz"), &in_pieces(7_000)).unwrap_err().to_string();
    assert!(e.contains("3 input file(s) cannot be read"), "{e}");
    // found when they are read, not when they are looked up: a gzip file that is cut short
    let gz = std::fs::read(&genomes[0].path).map(|d| gzip(&d)).unwrap();
    std::fs::write(&genomes[4].path, &gz[..gz.len() / 2]).unwrap();
    std::fs::write(&genomes[6].path, &gz[..gz.len() - 3]).unwrap();
    let s = build_archive(&genomes, &packs, &out, &BuildOptions { keep_going: true, ..in_pieces(7_000) }).unwrap();
    let mut failed: Vec<usize> = s.failed.iter().map(|f| f.0).collect();
    failed.sort_unstable();
    assert_eq!((failed, s.n_genomes), (vec![4, 6, 17], 21));
    let kept: Vec<_> = files.iter().enumerate().filter(|(i, _)| ![4, 6, 17].contains(i)).map(|(_, f)| f.clone()).collect();
    verify_all(&out, &kept);
}

fn gzip(data: &[u8]) -> Vec<u8> {
    use std::io::Write;
    let mut w = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    w.write_all(data).unwrap();
    w.finish().unwrap()
}

/// `BuildOptions::references`: packs copy from another of the same build. A reference pack that is
/// lost with `keep_going` leaves its packs without one, and those after it are renumbered; a plan
/// that cannot be written is refused.
#[test]
fn a_build_with_reference_packs() {
    let dir = tempfile::tempdir().unwrap();
    let mut seed = 11u64;
    let bases = [random_seq(20_000, &mut seed), random_seq(20_000, &mut seed)];
    let names: Vec<String> = (0..8).map(|i| format!("G_{i}.1")).collect();
    // genomes 0-3 of one lineage, 4-7 of another; 6 is stored verbatim
    let files: Vec<(&str, Vec<u8>)> = names
        .iter()
        .enumerate()
        .map(|(i, acc)| {
            let mut s = bases[i / 4].clone();
            s[i * 100] = b'N';
            (&acc[..], if i == 6 { b"not fasta".to_vec() } else { fasta(&[("c", &s)], 70) })
        })
        .collect();
    let genomes = write_inputs(dir.path(), &files);
    let packs = [vec![0, 1], vec![4], vec![2], vec![5, 6], vec![3], vec![7]];
    let refs = [None, None, Some(0), Some(1), Some(0), Some(1)];
    let opts = |refs: &[Option<u32>]| BuildOptions { references: refs.to_vec(), ..test_opts(0) };
    let out = dir.path().join("r.gcz");
    build_archive(&genomes, &packs, &out, &opts(&refs)).unwrap();
    verify_all(&out, &files);
    let of = |out: &std::path::Path| Archive::open(out).unwrap().catalog.packs.iter().map(|p| p.ref_pack).collect::<Vec<_>>();
    assert_eq!(of(&out), refs);
    let small: u64 = Archive::open(&out).unwrap().catalog.packs[2..].iter().map(|p| p.len).max().unwrap();
    assert!(small < 1000, "a pack that copies from its reference takes {small} bytes");

    let refused = |packs: &[Vec<usize>], o: BuildOptions, why: &str| {
        let e = build_archive(&genomes, packs, &dir.path().join("x.gcz"), &o).unwrap_err().to_string();
        assert!(e.contains(why), "{e}");
    };
    refused(&packs, opts(&refs[..5]), "one reference entry per pack");
    refused(&packs, opts(&[None, Some(0), None, None, None, None]), "must come after");
    refused(&packs, opts(&[None, None, None, None, Some(4), None]), "must come after");
    refused(&packs, opts(&[None, None, None, None, Some(9), Some(0)]), "copy from one of them");
    refused(&packs, BuildOptions { codec: CodecOptions { anchors: 1, ..Default::default() }, ..opts(&refs) }, "without anchors");

    // the first reference pack is lost, and one genome of a pack that copies from the second
    for i in [0, 1, 5] {
        std::fs::remove_file(&genomes[i].path).unwrap();
    }
    let e = build_archive(&genomes, &packs, &dir.path().join("x.gcz"), &opts(&refs)).unwrap_err().to_string();
    assert!(e.contains("3 input file(s) cannot be read"), "{e}");
    let left = dir.path().join("left.gcz");
    let s = build_archive(&genomes, &packs, &left, &BuildOptions { keep_going: true, ..opts(&refs) }).unwrap();
    assert_eq!((s.failed.iter().map(|f| f.0).collect::<Vec<_>>(), s.n_genomes, s.n_packs), (vec![0, 1, 5], 5, 5));
    assert_eq!(of(&left), [None, None, Some(0), None, Some(0)]);
    let kept: Vec<_> = files.iter().enumerate().filter(|(i, _)| ![0, 1, 5].contains(i)).map(|(_, f)| f.clone()).collect();
    verify_all(&left, &kept);
}

/// A killed append leaves bytes after the footer: the archive must still open, `repair` must
/// restore it exactly, and a later append must work over the stale tail.
#[test]
fn interrupted_append_is_recoverable() {
    use gcompress::archive::{append_archive, repair_archive, AppendOptions, Repair};
    let dir = tempfile::tempdir().unwrap();
    let mut seed = 7u64;
    let base = random_seq(20_000, &mut seed);
    let mut files: Vec<(&str, Vec<u8>)> = Vec::new();
    for (i, acc) in ["G_1.1", "G_2.1", "G_3.1", "G_4.1"].into_iter().enumerate() {
        let mut s = base.clone();
        s[i * 100] = b'N';
        files.push((acc, fasta(&[("c", &s)], 70)));
    }
    let genomes = write_inputs(dir.path(), &files);
    let out = dir.path().join("t.gcz");
    let first = genomes[..2].to_vec();
    build_archive(&first, &plan_packs(&first, None, &PlanOptions::default()), &out, &test_opts(0)).unwrap();
    let clean = std::fs::read(&out).unwrap();

    // tail that even contains a footer magic and a whole fake footer
    let mut damaged = clean.clone();
    damaged.extend_from_slice(&random_seq(5000, &mut seed));
    damaged.extend_from_slice(b"GCZFOOT1");
    damaged.extend_from_slice(&[0u8; 100]);
    std::fs::write(&out, &damaged).unwrap();
    let ar = Archive::open_quiet(&out).unwrap();
    assert_eq!(ar.trailing_bytes, (damaged.len() - clean.len()) as u64);
    assert_eq!(ar.file_len, clean.len() as u64);
    drop(ar);
    verify_all(&out, &files[..2]);

    assert_eq!(repair_archive(&out).unwrap(), Repair::Truncated((damaged.len() - clean.len()) as u64));
    assert_eq!(std::fs::read(&out).unwrap(), clean);
    assert_eq!(repair_archive(&out).unwrap(), Repair::Clean);

    // a final footer with damaged magic is not an interrupted append: opening it fails, so no
    // append cuts it off, and repair mends it
    let mut magic = clean.clone();
    let at = magic.len() - 40;
    magic[at] ^= 0x20;
    std::fs::write(&out, &magic).unwrap();
    let e = Archive::open_quiet(&out).err().unwrap().to_string();
    assert!(e.contains("last footer are damaged"), "{e}");
    assert_eq!(repair_archive(&out).unwrap(), Repair::FooterMended);
    assert_eq!(std::fs::read(&out).unwrap(), clean);

    // append straight over a stale tail
    std::fs::write(&out, &damaged).unwrap();
    let rest = genomes[2..].to_vec();
    let packs = plan_packs(&rest, None, &PlanOptions::default());
    let refs = vec![None; packs.len()];
    append_archive(&out, &rest, &packs, &refs, &test_opts(0), &AppendOptions::default()).unwrap();
    assert_eq!(Archive::open_quiet(&out).unwrap().trailing_bytes, 0);
    verify_all(&out, &files);
    // the same genomes cannot be appended twice
    assert!(append_archive(&out, &rest, &packs, &refs, &test_opts(0), &AppendOptions::default()).is_err());
    verify_all(&out, &files);
}

/// A damaged footer is an error, never a panic or a huge allocation.
#[test]
fn corrupt_footer_is_an_error() {
    let dir = tempfile::tempdir().unwrap();
    let files = vec![("G_1.1", b">a\nACGTACGTAC\n".to_vec())];
    let genomes = write_inputs(dir.path(), &files);
    let out = dir.path().join("t.gcz");
    build_archive(&genomes, &plan_packs(&genomes, None, &PlanOptions::default()), &out, &test_opts(0)).unwrap();
    let clean = std::fs::read(&out).unwrap();
    let n = clean.len();
    for off in 0..40 {
        for bit in [0x01u8, 0x80] {
            let mut b = clean.clone();
            b[n - 40 + off] ^= bit;
            std::fs::write(&out, &b).unwrap();
            // bytes 36..40 are reserved; everything else must be detected
            let r = Archive::open_quiet(&out);
            assert_eq!(r.is_err(), off < 36, "footer byte {off}");
        }
    }
    // truncation
    std::fs::write(&out, &clean[..n - 7]).unwrap();
    assert!(Archive::open_quiet(&out).is_err());
}

/// A failed build must leave an existing archive untouched and no temporary file behind.
#[test]
fn failed_build_keeps_existing_archive() {
    let dir = tempfile::tempdir().unwrap();
    let files = vec![("G_1.1", b">a\nACGTACGTAC\n".to_vec()), ("G_2.1", b">b\nACGTACGTAA\n".to_vec())];
    let genomes = write_inputs(dir.path(), &files);
    let packs = plan_packs(&genomes, None, &PlanOptions::default());
    let out = dir.path().join("t.gcz");
    build_archive(&genomes, &packs, &out, &test_opts(0)).unwrap();
    let clean = std::fs::read(&out).unwrap();
    std::fs::remove_file(dir.path().join("G_2.1.fna")).unwrap();
    assert!(gcompress::plan::check_inputs(&genomes).is_err());
    assert!(build_archive(&genomes, &packs, &out, &test_opts(0)).is_err());
    assert_eq!(std::fs::read(&out).unwrap(), clean);
    assert!(!dir.path().join("t.gcz.tmp").exists());

    // a temporary file left by a stopped build is replaced only with force; one being written
    // (locked) never
    let genomes = write_inputs(dir.path(), &files);
    let tmp = dir.path().join("t.gcz.tmp");
    std::fs::write(&tmp, b"left over").unwrap();
    let e = build_archive(&genomes, &packs, &out, &test_opts(0)).err().unwrap().to_string();
    assert!(e.contains("left by a write") && e.contains("--force"), "{e}");
    assert_eq!(std::fs::read(&tmp).unwrap(), b"left over");
    let held = std::fs::OpenOptions::new().write(true).open(&tmp).unwrap();
    held.lock().unwrap();
    let e = build_archive(&genomes, &packs, &out, &BuildOptions { force: true, ..test_opts(0) }).err().unwrap().to_string();
    assert!(e.contains("being written by another"), "{e}");
    drop(held);
    build_archive(&genomes, &packs, &out, &BuildOptions { force: true, ..test_opts(0) }).unwrap();
    assert!(!tmp.exists());
    assert_eq!(std::fs::read(&out).unwrap().len(), clean.len());
}

/// Accessions become file names, so the genome table must not smuggle in a path.
#[test]
fn rejects_unsafe_accessions() {
    let dir = tempfile::tempdir().unwrap();
    for bad in ["../escaped", "sub/dir", "a b", "..", "."] {
        let t = dir.path().join("bad.tsv");
        std::fs::write(&t, format!("{bad}\t/dev/null\ts__X\n")).unwrap();
        assert!(read_genomes_tsv(&t).is_err(), "{bad:?} accepted");
    }
    let t = dir.path().join("ok.tsv");
    std::fs::write(&t, "GCF_000005845.2\t/dev/null\ts__X\nmy-genome_1.v2\t/dev/null\ts__X\n").unwrap();
    assert_eq!(read_genomes_tsv(&t).unwrap().len(), 2);
}

/// The library's streaming iterator and single-genome read, and the memory-budgeted runner.
#[test]
fn stream_genome_and_budget() {
    use std::sync::atomic::{AtomicU64, Ordering};
    use std::sync::Arc;
    let dir = tempfile::tempdir().unwrap();
    let mut seed = 11u64;
    let base = random_seq(30_000, &mut seed);
    let files: Vec<(String, Vec<u8>)> = (0..9)
        .map(|i| {
            let mut s = base.clone();
            s[i * 100] = b'N';
            (format!("GCF_{i:09}.1"), fasta(&[("c1", &s[..20_000]), ("c2 x", &s[20_000..])], 80))
        })
        .collect();
    let named: Vec<(&str, Vec<u8>)> = files.iter().map(|(a, d)| (a.as_str(), d.clone())).collect();
    let genomes = write_inputs(dir.path(), &named);
    let out = dir.path().join("s.gcz");
    let packs = plan_packs(&genomes, None, &PlanOptions { min_pack_bases: 50_000, max_pack_bases: 100_000, ..Default::default() });
    assert!(packs.len() >= 3);
    build_archive(&genomes, &packs, &out, &BuildOptions { max_memory: Some(1), ..test_opts(0) }).unwrap();

    let mut ar = Archive::open(&out).unwrap();
    assert_eq!(ar.genome(" GCF_000000004.1").unwrap(), files[4].1);
    assert!(ar.genome("GCF_999999999.1").is_err());
    ar.max_memory = Some(1);
    let ar = Arc::new(ar);
    for verify in [false, true] {
        let mut got: Vec<(String, Vec<u8>)> = ar.stream((0..9).collect(), verify).map(|g| g.unwrap()).map(|g| (g.accession, g.fasta)).collect();
        got.sort();
        assert_eq!(got, files);
    }
    let all = ar.ids_in_taxon("s__G alpha");
    assert_eq!(ar.stream(all.clone(), false).map(|g| g.unwrap().taxonomy).filter(|t| t.ends_with("s__G alpha")).count(), all.len());
    // dropping the iterator early is fine, and an empty selection yields nothing
    let mut it = ar.stream((0..9).collect(), false);
    assert!(it.next().is_some());
    drop(it);
    assert_eq!(ar.stream(Vec::new(), true).count(), 0);

    // the runner never lets the items in progress exceed the budget, except one oversized item alone
    let costs: Vec<u64> = (0..200).map(|i| [10, 30, 70, 250, 5][i % 5]).collect();
    for budget in [1u64, 100, 300, 10_000] {
        let (now, peak, done) = (AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0));
        gcompress::archive::par_budgeted(&costs, Some(budget), |&c| c, |&c| {
            let c = c.min(budget);
            let n = now.fetch_add(c, Ordering::SeqCst) + c;
            peak.fetch_max(n, Ordering::SeqCst);
            std::thread::sleep(std::time::Duration::from_micros(200));
            now.fetch_sub(c, Ordering::SeqCst);
            done.fetch_add(1, Ordering::SeqCst);
            Ok(())
        })
        .unwrap();
        assert_eq!(done.load(Ordering::SeqCst), 200);
        assert!(peak.load(Ordering::SeqCst) <= budget.max(100), "budget {budget}: peak {}", peak.load(Ordering::SeqCst));
    }
    // an error stops what has not started and is returned; no budget runs everything too
    let started = AtomicU64::new(0);
    let r = gcompress::archive::par_budgeted(&costs, Some(60), |&c| c, |&c| {
        started.fetch_add(1, Ordering::SeqCst);
        if c == 70 { anyhow::bail!("item failed") } else { Ok(()) }
    });
    assert_eq!(r.unwrap_err().to_string(), "item failed");
    assert!(started.load(Ordering::SeqCst) < 200);
    let done = AtomicU64::new(0);
    gcompress::archive::par_budgeted(&costs, None, |&c| c, |_| {
        done.fetch_add(1, Ordering::SeqCst);
        Ok(())
    })
    .unwrap();
    assert_eq!(done.load(Ordering::SeqCst), 200);
}

/// Public library functions return an error for an argument out of range, rather than
/// panicking (review B47).
#[test]
fn library_rejects_bad_arguments() {
    use gcompress::archive::GeneReader;
    use gcompress::order::{order_cluster, sketch_fasta, OrderParams};
    use gcompress::table::{encode_raw, LoadedTable, RawTable};
    let dir = tempfile::tempdir().unwrap();
    let mut seed = 5u64;
    let files: Vec<(&str, Vec<u8>)> = ["GCF_000000001.1", "GCF_000000002.1"].iter().map(|a| (*a, fasta(&[("c1", &random_seq(5_000, &mut seed))], 80))).collect();
    let genomes = write_inputs(dir.path(), &files);
    let t = dir.path().join("t.tsv");
    std::fs::write(&t, "accession\tx\nGCF_000000001.1\t5\n").unwrap();
    let mut raw = RawTable::read(&[t]).unwrap();
    raw.set_key(None).unwrap();
    let held = |a: &str| genomes.iter().any(|g| g.accession == a);
    let (table, _) = encode_raw("t", &raw, &[], &held, "t.tsv").unwrap();
    let out = dir.path().join("a.gcz");
    let packs = plan_packs(&genomes, None, &PlanOptions::default());
    build_archive(&genomes, &packs, &out, &BuildOptions { tables: vec![table], ..test_opts(0) }).unwrap();
    let ar = Archive::open(&out).unwrap();
    let n = ar.catalog.genomes.len() as u32;
    let np = ar.catalog.packs.len() as u32;
    assert!(ar.read_pack_bytes(np).is_err());
    assert!(ar.read_pack_index(np).is_err());
    assert!(ar.read_pack_header(np).is_err());
    assert!(ar.decode_pack(np).is_err());
    assert!(ar.pack_symbols(u32::MAX).is_err());
    assert!(ar.par_for_each(&[0, n], false, |_, _| Ok(())).is_err());
    assert!(ar.genome_entry(n).is_err() && ar.genome_entry(0).is_ok());
    assert!(GeneReader::new(&ar, 99, &[0]).is_err());
    let lt = LoadedTable::load(&ar, &ar.catalog.tables[0]).unwrap();
    assert!(lt.column(1).is_ok() && lt.column(99).is_err());
    let fa = b">a\nACGTACGTACGTACGTACGTACGTACGTACGT\n";
    for (k, scaled, leaf_max) in [(0, 10, 10), (32, 10, 10), (21, 0, 10), (21, 10, 0)] {
        assert!(sketch_fasta(fa, &OrderParams { k, scaled, leaf_max }).is_err(), "k={k} scaled={scaled} leaf_max={leaf_max}");
    }
    let p = OrderParams { k: 21, scaled: 3, leaf_max: 2 };
    let sk = vec![sketch_fasta(fa, &p).unwrap(); 2];
    assert!(order_cluster(&[0, 1, 2], &sk, &p).is_err());
    assert!(order_cluster(&[0, 1], &sk, &OrderParams { leaf_max: 0, ..p.clone() }).is_err());
    // a pack plan naming a genome that is not there, or one twice
    let bad = dir.path().join("bad.gcz");
    assert!(build_archive(&genomes, &[vec![7]], &bad, &test_opts(0)).is_err());
    assert!(build_archive(&genomes, &[vec![0, 1, 0]], &bad, &test_opts(0)).is_err());
}

/// Genome and metadata tables: a byte-order mark, duplicates named by line, and tables that
/// select nothing (review B48).
#[test]
fn table_input_edge_cases() {
    use gcompress::table::{encode_raw, RawTable};
    let dir = tempfile::tempdir().unwrap();
    let t = dir.path().join("g.tsv");
    std::fs::write(&t, "\u{feff}GCF_000000001.1\t/dev/null\ts__X\n# note\n\nGCF_000000002.1\t/dev/null\ts__X\n").unwrap();
    let g = read_genomes_tsv(&t).unwrap();
    assert_eq!(g[0].accession, "GCF_000000001.1");
    std::fs::write(&t, "GCF_000000001.1\t/dev/null\ts__X\n# note\nGCF_000000001.1\t/dev/null\ts__X\n").unwrap();
    let e = format!("{:#}", read_genomes_tsv(&t).unwrap_err());
    assert!(e.contains("lines 1 and 3"), "{e}");
    std::fs::write(&t, "# nothing\n").unwrap();
    assert!(format!("{:#}", read_genomes_tsv(&t).unwrap_err()).contains("lists no genomes"));
    let m = dir.path().join("m.csv");
    std::fs::write(&m, "\u{feff}accession,x\nGCF_9.1,1\n").unwrap();
    let mut raw = RawTable::read(&[m]).unwrap();
    raw.set_key(None).unwrap();
    assert_eq!(raw.names[0], "accession");
    let e = encode_raw("m", &raw, &[], &|a| a == "GCF_1.1", "m.csv").err().expect("no row matches");
    assert!(format!("{e:#}").contains("none of the 1 accessions"), "{e:#}");
    assert!(encode_raw("m", &raw, &[], &|a| a == "GCF_9.1", "m.csv").is_ok());
}

/// The library takes accessions with spaces around them, as the command-line tool does, and
/// refuses a genome given twice. Nothing else is taken off an accession: one written with a
/// prefix is another genome.
#[test]
fn library_trims_accessions() {
    use gcompress::archive::{add_genes, append_archive, preview_append, AppendOptions, GeneAddOptions};
    use gcompress::genes::GeneRow;
    let dir = tempfile::tempdir().unwrap();
    let mut seed = 11u64;
    let accs = ["GCF_000000001.1", "GCF_000000002.1", "GCF_000000003.1"];
    let files: Vec<(&str, Vec<u8>)> = accs.iter().map(|a| (*a, fasta(&[("c1", &random_seq(5_000, &mut seed))], 80))).collect();
    let mut genomes = write_inputs(dir.path(), &files);
    for (g, spelt) in genomes.iter_mut().zip(["\tGCF_000000001.1 ", " GCF_000000002.1", "GCF_000000003.1 "]) {
        g.accession = spelt.to_string();
    }
    let out = dir.path().join("a.gcz");
    let reps = |a: &str| std::iter::once(a.to_string()).collect::<std::collections::HashSet<_>>();
    build_archive(&genomes[..2], &[vec![0, 1]], &out, &BuildOptions { representatives: reps(" GCF_000000001.1"), ..test_opts(0) }).unwrap();
    verify_all(&out, &files[..2]);
    let twice = [genomes[0].clone(), gcompress::plan::InputGenome { accession: accs[0].into(), ..genomes[0].clone() }];
    assert!(build_archive(&twice, &[vec![0, 1]], &dir.path().join("b.gcz"), &test_opts(0)).unwrap_err().to_string().contains("given twice"));
    let marked = || -> Vec<bool> { Archive::open(&out).unwrap().catalog.genomes.iter().map(|g| g.representative).collect() };
    assert_eq!(marked(), [true, false]);
    {
        let ar = Archive::open(&out).unwrap();
        assert_eq!(ar.catalog.genomes.iter().map(|g| g.accession.as_str()).collect::<Vec<_>>(), accs[..2]);
        assert_eq!(ar.catalog.lookup(&[" GCF_000000001.1", "RS_GCF_000000001.1", "GB_GCF_000000002.1"]), [Some(0), None, None]);
        // with a prefix it is a genome of its own, stored under that name
        let other = [gcompress::plan::InputGenome { accession: "RS_GCF_000000001.1".into(), ..genomes[0].clone() }, genomes[0].clone()];
        let both = dir.path().join("both.gcz");
        build_archive(&other, &[vec![0, 1]], &both, &test_opts(0)).unwrap();
        let mut names: Vec<String> = Archive::open(&both).unwrap().catalog.genomes.iter().map(|g| g.accession.clone()).collect();
        names.sort();
        assert_eq!(names, ["GCF_000000001.1", "RS_GCF_000000001.1"]);
    }
    // already there, in any spelling
    assert!(append_archive(&out, &genomes[..1], &[vec![0]], &[None], &test_opts(0), &AppendOptions::default()).is_err());
    let aopts = AppendOptions {
        representatives: Some(reps(" GCF_000000003.1")),
        retaxonomy: [(" GCF_000000001.1".to_string(), "d__B;s__Y".to_string())].into(),
        ..Default::default()
    };
    let s = preview_append(&out, &genomes[2..], &[vec![0]], &[None], &aopts).unwrap();
    assert_eq!((s.retaxonomized, s.build.n_genomes), (1, 1));
    append_archive(&out, &genomes[2..], &[vec![0]], &[None], &test_opts(0), &aopts).unwrap();
    verify_all(&out, &files);
    assert_eq!(marked(), [false, false, true]);
    assert_eq!(Archive::open(&out).unwrap().catalog.genomes_in_taxon("s__Y").len(), 1);
    // genes
    let gff = dir.path().join("g.gff");
    std::fs::write(&gff, "##gff-version 3\nc1\tX\trRNA\t3\t60\t.\t+\t.\tID=r\n").unwrap();
    let row = |a: &str| GeneRow { accession: a.into(), gff: gff.to_str().unwrap().into(), table: None, fna: None, faa: None, rna: None };
    let opts = GeneAddOptions { set: "x".into(), profile: gcompress::gff::PROFILE_GFF, ..Default::default() };
    assert!(add_genes(&out, &[row(" GCF_000000001.1"), row(accs[0])], &opts, None).err().unwrap().to_string().contains("twice"));
    assert_eq!(add_genes(&out, &[row(" GCF_000000001.1"), row(accs[1])], &opts, None).unwrap().genomes, 2);
}

/// Review 4 (B77, B78) through the library: an order and a new taxonomy may name genomes with
/// spaces around the accession, and a genes table that cannot be stored is refused before the build encodes anything.
#[test]
fn library_order_and_gene_rows() {
    use gcompress::archive::{plan_append, BuildGenes, GeneAddOptions};
    use gcompress::genes::GeneRow;
    let dir = tempfile::tempdir().unwrap();
    let mut seed = 23u64;
    let accs = ["GCF_000000001.1", "GCF_000000002.1", "GCF_000000003.1", "GCF_000000004.1"];
    let files: Vec<(&str, Vec<u8>)> = accs.iter().map(|a| (*a, fasta(&[("c1", &random_seq(5_000, &mut seed))], 80))).collect();
    let mut genomes = write_inputs(dir.path(), &files);
    for (g, species) in genomes.iter_mut().zip(["s__A", "s__B", "s__C", "s__D"]) {
        g.taxonomy = format!("d__B;{species}");
    }
    // an order decides where the species go: the same plan whatever the spelling of its keys
    let popts = PlanOptions { min_pack_bases: 1, max_pack_bases: 6_000, ..Default::default() };
    let order = |prefix: &str| -> HashMap<String, usize> { accs.iter().rev().enumerate().map(|(i, a)| (format!("{prefix}{a}"), i)).collect() };
    let plain = plan_packs(&genomes, Some(&order("")), &popts);
    assert_ne!(plain, plan_packs(&genomes, None, &popts));
    assert_eq!(plain, plan_packs(&genomes, Some(&order(" ")), &popts));

    // two genomes of a species in a pack each, and a third to append
    for g in genomes.iter_mut() {
        g.taxonomy = "d__B;s__X".into();
    }
    let out = dir.path().join("a.gcz");
    build_archive(&genomes[..2], &[vec![0], vec![1]], &out, &test_opts(0)).unwrap();
    let cat = Archive::open(&out).unwrap().catalog;
    let home = |retaxonomy: &HashMap<String, String>, order: Option<&HashMap<String, usize>>| plan_append(&cat, retaxonomy, &genomes[2..3], order, &PlanOptions::default()).1;
    // neither pack is nearer by taxonomy: the first one
    assert_eq!(home(&HashMap::new(), None), [Some(0)]);
    // beside the second genome in the order
    let beside: HashMap<String, usize> = [(" GCF_000000002.1".to_string(), 0), (" GCF_000000003.1".to_string(), 1)].into();
    assert_eq!(home(&HashMap::new(), Some(&beside)), [Some(1)]);
    // the first genome is given another species
    let moved: HashMap<String, String> = [(" GCF_000000001.1".to_string(), "d__B;s__Y".to_string())].into();
    assert_eq!(home(&moved, None), [Some(1)]);

    // genes: a genome twice, one that is not built, and genes that are not of the profile
    let gff = dir.path().join("g.gff");
    std::fs::write(&gff, "##gff-version 3\nc1\tX\trRNA\t3\t60\t.\t+\t.\tID=r\n").unwrap();
    let row = |a: &str| GeneRow { accession: a.into(), gff: gff.to_str().unwrap().into(), table: None, fna: None, faa: None, rna: None };
    let b = dir.path().join("b.gcz");
    let build = |rows: Vec<GeneRow>, profile: u8| {
        let genes = Some(BuildGenes { rows, options: GeneAddOptions { set: "x".into(), profile, ..Default::default() } });
        let r = build_archive(&genomes[..2], &[vec![0, 1]], &b, &BuildOptions { genes, ..test_opts(0) });
        let left: Vec<String> = std::fs::read_dir(dir.path()).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().into_owned()).filter(|n| n.starts_with("b.")).collect();
        (r.map(|s| s.genes.map(|g| g.genomes)).map_err(|e| format!("{e:#}")), left)
    };
    let generic = gcompress::gff::PROFILE_GFF;
    for (rows, profile, message) in [
        (vec![row(" GCF_000000001.1"), row(accs[0])], generic, "twice"),
        (vec![row(accs[0]), row(accs[3])], generic, "not in the genome table"),
        (vec![], generic, "lists no genomes"),
        (vec![row(accs[0])], gcompress::genes::PROFILE_PRODIGAL, "do not fit its genome with --gene-profile prodigal"),
    ] {
        let (r, left) = build(rows, profile);
        assert!(r.as_ref().is_err_and(|e| e.contains(message)), "{message}: {r:?}");
        assert!(left.is_empty(), "{message}: {left:?}");
    }
    assert_eq!(build(vec![row(" GCF_000000001.1"), row(accs[1])], generic), (Ok(Some(2)), vec!["b.gcz".to_string()]));
}
