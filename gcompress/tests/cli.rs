//! End-to-end tests of the command line: `info`, `extract --tar` and `extract --tag-headers`.

use std::collections::BTreeMap;
use std::io::Read;
use std::path::Path;
use std::process::{Command, Output};

const TAXA: [&str; 3] = [
    "d__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__G1 alpha",
    "d__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__G1 beta",
    "d__Archaea;p__A1;c__C9;o__O9;f__F9;g__G9;s__G9 delta",
];

fn gcompress(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_gcompress")).args(args).output().expect("running gcompress")
}

fn ok(args: &[&str]) -> Vec<u8> {
    let out = gcompress(args);
    assert!(out.status.success(), "gcompress {args:?} failed: {}", String::from_utf8_lossy(&out.stderr));
    out.stdout
}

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

/// Write genomes `range` (two contigs each, related within a species) and a genome table.
fn write_genomes(dir: &Path, range: std::ops::Range<usize>, tsv: &str) -> BTreeMap<String, Vec<u8>> {
    let mut seed = 0x9e3779b97f4a7c15u64;
    let base = random_seq(40_000, &mut seed);
    let mut table = String::new();
    let mut expected = BTreeMap::new();
    for i in range {
        let mut s = base.clone();
        for k in 0..40 {
            let p = (i * 997 + k * 1013) % s.len();
            s[p] = b"ACGT"[(i + k) % 4];
        }
        let mut data = Vec::new();
        for (name, part) in [(format!("ctg1 genome {i} a>b"), &s[..25_000]), ("ctg2".to_string(), &s[25_000..])] {
            data.extend_from_slice(format!(">{name}\n").as_bytes());
            for line in part.chunks(80) {
                data.extend_from_slice(line);
                data.push(b'\n');
            }
        }
        let acc = format!("GCF_{i:09}.1");
        let path = dir.join(format!("{acc}.fna"));
        std::fs::write(&path, &data).unwrap();
        table.push_str(&format!("{acc}\t{}\t{}\n", path.display(), TAXA[i % TAXA.len()]));
        expected.insert(acc, data);
    }
    std::fs::write(dir.join(tsv), table).unwrap();
    expected
}

/// Members of a tar stream, checking header checksums, padding and the end of the stream.
fn untar(data: &[u8]) -> BTreeMap<String, Vec<u8>> {
    fn field(b: &[u8]) -> &str {
        std::str::from_utf8(b).unwrap().trim_end_matches(['\0', ' '])
    }
    let mut out = BTreeMap::new();
    let mut pos = 0;
    loop {
        let h = &data[pos..pos + 512];
        if h.iter().all(|&b| b == 0) {
            break;
        }
        let mut blank = h.to_vec();
        blank[148..156].fill(b' ');
        let sum: u32 = blank.iter().map(|&b| u32::from(b)).sum();
        assert_eq!(u32::from_str_radix(field(&h[148..156]), 8).unwrap(), sum, "header checksum");
        assert_eq!(&h[257..263], b"ustar\0");
        assert_eq!(h[156], b'0');
        let size = usize::from_str_radix(field(&h[124..136]), 8).unwrap();
        pos += 512;
        assert!(out.insert(field(&h[..100]).to_string(), data[pos..pos + size].to_vec()).is_none(), "member written twice");
        let padded = size.div_ceil(512) * 512;
        assert!(data[pos + size..pos + padded].iter().all(|&b| b == 0), "member padding");
        pos += padded;
    }
    assert!(data.len() - pos >= 1024, "two zero blocks end a tar stream");
    assert!(data[pos..].iter().all(|&b| b == 0));
    assert_eq!(data.len() % 10_240, 0, "stream is padded to whole records");
    out
}

fn line<'a>(info: &'a str, label: &str) -> &'a str {
    info.lines().find(|l| l.trim_start().starts_with(label)).unwrap_or_else(|| panic!("no '{label}' line in:\n{info}"))
}

#[test]
fn info_tar_and_tagged_headers() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let expected = write_genomes(d, 0..12, "genomes.tsv");
    let archive = d.join("a.gcz");
    let (archive, tsv) = (archive.to_str().unwrap(), d.join("genomes.tsv"));
    ok(&["build", "-g", tsv.to_str().unwrap(), "-o", archive, "--min-pack-bases", "100000", "--max-pack-bases", "200000", "--verify", "-q"]);

    // info: one screen from the catalogue
    let info = String::from_utf8(ok(&["info", archive])).unwrap();
    assert!(line(&info, "Created").contains("Z, by gcompress "), "{info}");
    assert!(line(&info, "Genomes").contains("12 (Archaea 4, Bacteria 8)"), "{info}");
    assert!(line(&info, "Taxa").contains("2 domains, 2 phyla, 2 classes, 2 orders, 2 families, 2 genera, 3 species"), "{info}");
    assert!(line(&info, "Largest").contains("s__G1 alpha (4)"), "{info}");
    assert!(line(&info, "Sequence").contains("480.00 kbp (24 contigs)"), "{info}");
    assert!(line(&info, "Unused").ends_with("none"), "{info}");
    assert!(!info.contains("SystemTime"), "{info}");

    // tar: every genome once, byte for byte
    let members = untar(&ok(&["extract", archive, "--all", "--tar", "--verify"]));
    assert_eq!(members.len(), 12);
    for (acc, data) in &expected {
        assert_eq!(&members[&format!("{acc}.fna")], data, "{acc}");
    }
    let members = untar(&ok(&["extract", archive, "--taxon", "d__Archaea", "--tar", "--gzip", "1"]));
    assert_eq!(members.len(), 4);
    for (name, gz) in &members {
        let mut data = Vec::new();
        flate2::read::GzDecoder::new(&gz[..]).read_to_end(&mut data).unwrap();
        assert_eq!(&data, &expected[name.strip_suffix(".fna.gz").unwrap()], "{name}");
    }

    // tagged headers: the stream can be split back into the genomes
    let tagged = ok(&["extract", archive, "--all", "-c", "--tag-headers"]);
    let mut split: BTreeMap<String, Vec<u8>> = BTreeMap::new();
    let mut current = String::new();
    for l in tagged.split_inclusive(|&b| b == b'\n') {
        if l[0] == b'>' {
            let bar = l.iter().position(|&b| b == b'|').expect("tag separator");
            current = String::from_utf8(l[1..bar].to_vec()).unwrap();
            let g = split.entry(current.clone()).or_default();
            g.push(b'>');
            g.extend_from_slice(&l[bar + 1..]);
        } else {
            split.get_mut(&current).unwrap().extend_from_slice(l);
        }
    }
    assert_eq!(split, expected);
    let out = gcompress(&["extract", archive, "--all", "-c", "--tag-headers= "]);
    assert!(!out.status.success() && out.stdout.is_empty());

    // append with a removal: info reports the space that is no longer used
    write_genomes(d, 12..15, "more.tsv");
    std::fs::write(d.join("remove.txt"), "GCF_000000002.1\n").unwrap();
    ok(&["append", archive, "-g", d.join("more.tsv").to_str().unwrap(), "--remove", d.join("remove.txt").to_str().unwrap(), "--verify", "-q"]);
    let info = String::from_utf8(ok(&["info", archive])).unwrap();
    assert!(line(&info, "Genomes").contains("14 (Archaea 4, Bacteria 10)"), "{info}");
    assert!(line(&info, "Append").starts_with("Append         20"), "{info}");
    assert!(line(&info, "Unused").contains("only a rebuild reclaims it"), "{info}");
    assert!(line(&info, "removed").contains("1 genome:"), "{info}");
    assert!(line(&info, "catalogues").contains("from 1 append"), "{info}");
    assert_eq!(untar(&ok(&["extract", archive, "--all", "--tar"])).len(), 14);

    // a stream cut short by an error must fail in the reader as well
    let mut bytes = std::fs::read(archive).unwrap();
    bytes[100] ^= 0xff; // inside the first pack
    let bad = d.join("bad.gcz");
    std::fs::write(&bad, bytes).unwrap();
    let out = gcompress(&["extract", bad.to_str().unwrap(), "--all", "--tar"]);
    assert_eq!(out.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&out.stderr).contains("checksum mismatch"));
    let last = &out.stdout[out.stdout.len() - 512..];
    assert!(last.starts_with(b"EXTRACT_FAILED\0"), "the stream ends in a member with no bytes");
}

/// B8: a taxon that matches nothing is an error. B9: list files take comments.
/// B11: an append that changes nothing writes nothing, and unknown removals are reported.
#[test]
fn empty_matches_list_comments_and_noop_append() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    write_genomes(d, 0..6, "genomes.tsv");
    let archive = d.join("a.gcz");
    let (archive, tsv) = (archive.to_str().unwrap(), d.join("genomes.tsv"));
    let tsv = tsv.to_str().unwrap();
    ok(&["build", "-g", tsv, "-o", archive, "--min-pack-bases", "100000", "--max-pack-bases", "200000", "-q"]);
    let err = |out: &Output| String::from_utf8_lossy(&out.stderr).into_owned();

    // B8
    for args in [&["list", archive, "--taxon", "g__Nope"][..], &["extract", archive, "--taxon", "g__Nope", "--null"], &["extract", archive, "--taxon", "g__Nope", "--taxon", "g__G1", "--null"]] {
        let out = gcompress(args);
        assert_eq!(out.status.code(), Some(1), "{args:?}");
        assert!(err(&out).contains("no genomes in taxon 'g__Nope'"), "{}", err(&out));
    }
    assert_eq!(ok(&["list", archive, "--taxon", "g__G1"]).split(|&b| b == b'\n').filter(|l| !l.is_empty()).count(), 4);

    // B9
    let list = d.join("list.txt");
    std::fs::write(&list, "# accession\tnote\n\nRS_GCF_000000001.1\tfirst\n  # indented comment\nGCF_000000004.1\n").unwrap();
    assert_eq!(ok(&["list", archive, "--list", list.to_str().unwrap()]), b"GCF_000000001.1\nGCF_000000004.1\n");

    // B11: nothing new, an unknown removal and a comment: the file must not change
    let before = std::fs::read(archive).unwrap();
    let remove = d.join("remove.txt");
    std::fs::write(&remove, "# withdrawn\nGCF_999999999.1\n").unwrap();
    let out = gcompress(&["append", archive, "-g", tsv, "--remove", remove.to_str().unwrap(), "-q"]);
    assert!(out.status.success(), "{}", err(&out));
    assert!(err(&out).contains("1 accession(s) to remove are not in the archive: GCF_999999999.1"), "{}", err(&out));
    assert!(err(&out).contains("is unchanged"), "{}", err(&out));
    assert!(std::fs::read(archive).unwrap() == before, "a no-op append rewrote the archive");

    // a real removal still goes through, and the unknown one is still reported
    std::fs::write(&remove, "GCF_999999999.1\nGCF_000000004.1\n").unwrap();
    let out = gcompress(&["append", archive, "-g", tsv, "--remove", remove.to_str().unwrap(), "-q"]);
    assert!(out.status.success(), "{}", err(&out));
    assert!(err(&out).contains("1 accession(s) to remove are not in the archive") && err(&out).contains("1 removed"), "{}", err(&out));
    assert_eq!(ok(&["list", archive]).split(|&b| b == b'\n').filter(|l| !l.is_empty()).count(), 5);
    ok(&["verify", archive]);
}

/// `extract --nested`, `append --dry-run`, and pack limits checked before encoding (B13).
#[test]
fn nested_dirs_dry_run_and_size_limits() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let expected = write_genomes(d, 0..6, "genomes.tsv");
    // one accession that is not in the NCBI form
    let tsv = d.join("genomes.tsv");
    let mut table = std::fs::read_to_string(&tsv).unwrap();
    table.push_str(&format!("custom7\t{}\t{}\n", d.join("GCF_000000000.1.fna").display(), TAXA[0]));
    std::fs::write(&tsv, &table).unwrap();
    let archive = d.join("a.gcz");
    let (archive, tsv) = (archive.to_str().unwrap(), tsv.to_str().unwrap());
    ok(&["build", "-g", tsv, "-o", archive, "--min-pack-bases", "100000", "--max-pack-bases", "200000", "-q"]);
    let err = |out: &Output| String::from_utf8_lossy(&out.stderr).into_owned();

    // nested output
    let out = d.join("out");
    ok(&["extract", archive, "--all", "-O", out.to_str().unwrap(), "--nested", "--verify"]);
    for (acc, data) in &expected {
        let n = &acc[10..13];
        assert_eq!(&std::fs::read(out.join(format!("GCF/000/000/{n}/{acc}.fna"))).unwrap(), data, "{acc}");
        assert!(!out.join(format!("{acc}.fna")).exists());
    }
    assert_eq!(std::fs::read(out.join("custom7.fna")).unwrap(), expected["GCF_000000000.1"]);
    let gz = d.join("gz");
    ok(&["extract", archive, "--genome", "GCF_000000003.1", "-O", gz.to_str().unwrap(), "--nested", "--gzip", "1"]);
    assert!(gz.join("GCF/000/000/003/GCF_000000003.1.fna.gz").is_file());
    let no_dir = gcompress(&["extract", archive, "--all", "-c", "--nested"]);
    assert!(no_dir.status.code() == Some(1) && no_dir.stdout.is_empty() && err(&no_dir).contains("--nested arranges the files written by -O"), "{}", err(&no_dir));
    // the same layout as tar member names
    let tar = ok(&["extract", archive, "--all", "--tar", "--nested"]);
    let mut names: Vec<String> = Vec::new();
    let mut at = 0;
    while tar[at] != 0 {
        let h = &tar[at..at + 512];
        names.push(String::from_utf8(h[..100].split(|&b| b == 0).next().unwrap().to_vec()).unwrap());
        let size = usize::from_str_radix(std::str::from_utf8(&h[124..135]).unwrap(), 8).unwrap();
        at += 512 + size.div_ceil(512) * 512;
    }
    names.sort();
    assert_eq!(names.len(), 7);
    assert_eq!(names[0], "GCF/000/000/000/GCF_000000000.1.fna");
    assert_eq!(names[6], "custom7.fna");

    // dry run of an update: three new genomes, one removal, one reclassification
    write_genomes(d, 6..9, "more.tsv");
    let more = d.join("more.tsv");
    let new_taxonomy = "d__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__G1 renamed";
    let mut table = std::fs::read_to_string(&more).unwrap();
    table.push_str(&format!("GCF_000000001.1\t{}\t{new_taxonomy}\n", d.join("GCF_000000001.1.fna").display()));
    std::fs::write(&more, table).unwrap();
    let remove = d.join("remove.txt");
    std::fs::write(&remove, "GCF_000000002.1\nGCF_999999999.1\n").unwrap();
    let before = std::fs::read(archive).unwrap();
    let args = ["append", archive, "-g", more.to_str().unwrap(), "--remove", remove.to_str().unwrap(), "-q"];
    let dry = gcompress(&[&args[..], &["--dry-run"]].concat());
    assert!(dry.status.success(), "{}", err(&dry));
    assert!(std::fs::read(archive).unwrap() == before, "a dry run changed the archive");
    let listing = String::from_utf8(dry.stdout.clone()).unwrap();
    let rows: Vec<Vec<&str>> = listing.lines().skip(1).map(|l| l.split('\t').collect()).collect();
    assert!(listing.starts_with("action\taccession\t"), "{listing}");
    let of = |action: &str| {
        let mut v = rows.iter().filter(|r| r[0] == action).map(|r| r[1]).collect::<Vec<_>>();
        v.sort_unstable();
        v
    };
    assert_eq!(of("add"), ["GCF_000000006.1", "GCF_000000007.1", "GCF_000000008.1"], "{listing}");
    assert_eq!(of("remove"), ["GCF_000000002.1"], "{listing}");
    assert_eq!(of("reclassify"), ["GCF_000000001.1"], "{listing}");
    let re = rows.iter().find(|r| r[0] == "reclassify").unwrap();
    assert_eq!((re[2], re[3]), (TAXA[1], new_taxonomy));
    assert!(rows.iter().all(|r| r.len() == 5), "{listing}");
    assert!(err(&dry).contains("would add 3 genomes") && err(&dry).contains("remove 1 and reclassify 1"), "{}", err(&dry));
    assert!(err(&dry).contains("1 accession(s) to remove are not in the archive: GCF_999999999.1"), "{}", err(&dry));
    // the real run does what the dry run said
    let real = gcompress(&args);
    assert!(real.status.success(), "{}", err(&real));
    assert!(err(&real).contains("+3 genomes") && err(&real).contains("1 removed, 1 reclassified"), "{}", err(&real));
    let listed = String::from_utf8(ok(&["list", archive, "--long"])).unwrap();
    assert_eq!(listed.lines().count(), 7 + 3 - 1);
    assert!(listed.lines().any(|l| l.starts_with("GCF_000000001.1\t") && l.ends_with(new_taxonomy)), "{listed}");
    // the packs the dry run named are the packs the genomes went to
    for r in rows.iter().filter(|r| r[0] == "add") {
        assert!(listed.lines().any(|l| l.starts_with(&format!("{}\t{}\t", r[1], r[3]))), "{} not in pack {}:\n{listed}", r[1], r[3]);
    }

    // B13: a pack that cannot fit is refused before any input is read
    let big = d.join("big.tsv");
    std::fs::write(&big, format!("GCF_000000050.1\t{}\t{}\t5000000000\n", d.join("GCF_000000000.1.fna").display(), TAXA[0])).unwrap();
    let out_path = d.join("big.gcz");
    let build = gcompress(&["build", "-g", big.to_str().unwrap(), "-o", out_path.to_str().unwrap(), "-q"]);
    assert_eq!(build.status.code(), Some(1));
    assert!(err(&build).contains("exceed the 4294967294 bases one pack can hold") && err(&build).contains("genome GCF_000000050.1"), "{}", err(&build));
    assert!(!out_path.exists() && !d.join("big.gcz.tmp").exists());
    let build = gcompress(&["build", "-g", tsv, "-o", out_path.to_str().unwrap(), "--max-pack-bases", "5000000000"]);
    assert_eq!(build.status.code(), Some(2), "--max-pack-bases is capped");
}

/// B12: a genome that was removed and is added again is restored from its pack, not encoded
/// a second time. `extract -O` leaves no temporary files, and none after a failed write.
#[test]
fn removed_genomes_are_restored_and_extract_renames() {
    use gcompress::archive::Archive;
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let mut expected = write_genomes(d, 0..8, "all.tsv");
    let archive_path = d.join("a.gcz");
    let archive = archive_path.to_str().unwrap();
    let p = |name: &str| d.join(name).to_str().unwrap().to_string();
    let err = |out: &Output| String::from_utf8_lossy(&out.stderr).into_owned();
    ok(&["build", "-g", &p("all.tsv"), "-o", archive, "--min-pack-bases", "100000", "--max-pack-bases", "200000", "-q"]);
    let listing = |archive: &str| -> BTreeMap<String, (String, String)> {
        String::from_utf8(ok(&["list", archive, "--long"]))
            .unwrap()
            .lines()
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (f[0].to_string(), (f[1].to_string(), f[f.len() - 1].to_string()))
            })
            .collect()
    };
    let before = listing(archive);
    assert_eq!(before.len(), 8);
    assert!(Archive::open(&archive_path).unwrap().removed_genomes().unwrap().is_empty());

    // three removals over two appends; the second one also adds packs
    std::fs::write(p("r1.txt"), "GCF_000000002.1\nGCF_000000005.1\n").unwrap();
    ok(&["append", archive, "-g", &p("all.tsv"), "--remove", &p("r1.txt"), "-q"]);
    expected.extend(write_genomes(d, 8..10, "more.tsv"));
    std::fs::write(p("r2.txt"), "GCF_000000006.1\n").unwrap();
    ok(&["append", archive, "-g", &p("more.tsv"), "--remove", &p("r2.txt"), "-q"]);
    assert_eq!(listing(archive).len(), 7);
    let mut removed = Archive::open(&archive_path).unwrap().removed_genomes().unwrap();
    removed.sort_by(|a, b| a.entry.accession.cmp(&b.entry.accession));
    let got: Vec<(&str, &str)> = removed.iter().map(|r| (r.entry.accession.as_str(), r.taxonomy.as_str())).collect();
    assert_eq!(got, [("GCF_000000002.1", TAXA[2]), ("GCF_000000005.1", TAXA[2]), ("GCF_000000006.1", TAXA[0])]);

    // add the three again: one unchanged, one with new content, one with a new taxonomy
    let changed = {
        let mut data = expected["GCF_000000005.1"].clone();
        let at = data.len() / 2;
        data[at] = if data[at] == b'A' { b'C' } else { b'A' };
        data
    };
    std::fs::write(p("GCF_000000005.1.fna"), &changed).unwrap();
    expected.insert("GCF_000000005.1".into(), changed);
    let new_taxonomy = "d__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__G1 renamed";
    let table: String = [(2, TAXA[2]), (5, TAXA[2]), (6, new_taxonomy)].iter().map(|(i, t)| format!("GCF_{i:09}.1\t{}\t{t}\n", p(&format!("GCF_{i:09}.1.fna")))).collect();
    std::fs::write(p("again.tsv"), table).unwrap();
    let bytes_before = std::fs::read(archive).unwrap();
    let args = ["append", archive, "-g", &p("again.tsv"), "--verify", "-q"];
    let dry = gcompress(&[&args[..], &["--dry-run"]].concat());
    assert!(dry.status.success(), "{}", err(&dry));
    assert!(std::fs::read(archive).unwrap() == bytes_before, "a dry run changed the archive");
    let out = String::from_utf8(dry.stdout.clone()).unwrap();
    let mut rows: Vec<Vec<&str>> = out.lines().skip(1).map(|l| l.split('\t').collect()).collect();
    rows.sort();
    assert_eq!(rows.len(), 3, "{out}");
    assert_eq!(rows[0][..2], ["add", "GCF_000000005.1"], "{out}");
    assert_eq!(rows[1], ["restore", "GCF_000000002.1", TAXA[2], before["GCF_000000002.1"].0.as_str(), "-"], "{out}");
    assert_eq!(rows[2], ["restore", "GCF_000000006.1", new_taxonomy, before["GCF_000000006.1"].0.as_str(), "-"], "{out}");
    let n_packs = Archive::open(&archive_path).unwrap().catalog.packs.len();
    let real = gcompress(&args);
    assert!(real.status.success(), "{}", err(&real));
    assert!(err(&real).contains("+1 genomes in 1 packs") && err(&real).contains("2 restored"), "{}", err(&real));
    let after = listing(archive);
    assert_eq!(after.len(), 10);
    assert_eq!(after["GCF_000000002.1"], before["GCF_000000002.1"], "back in its pack");
    assert_eq!(after["GCF_000000006.1"], (before["GCF_000000006.1"].0.clone(), new_taxonomy.to_string()));
    assert_ne!(after["GCF_000000005.1"].0, before["GCF_000000005.1"].0, "changed content goes to a new pack");
    let ar = Archive::open(&archive_path).unwrap();
    assert_eq!(ar.catalog.packs.len(), n_packs + 1);
    let still: Vec<String> = ar.removed_genomes().unwrap().into_iter().map(|r| r.entry.accession).collect();
    assert_eq!(still, ["GCF_000000005.1"], "the old copy of the changed genome");
    drop(ar);
    ok(&["verify", archive]);

    // remove and restore once more: only a catalogue is written
    let len = std::fs::metadata(archive).unwrap().len();
    ok(&["append", archive, "-g", &p("again.tsv"), "--remove", &p("r2.txt"), "-q"]);
    let again = gcompress(&["append", archive, "-g", &p("again.tsv"), "-q"]);
    assert!(err(&again).contains("+0 genomes in 0 packs") && err(&again).contains("1 restored"), "{}", err(&again));
    assert_eq!(Archive::open(&archive_path).unwrap().catalog.packs.len(), n_packs + 1);
    assert!(std::fs::metadata(archive).unwrap().len() < len + 4000, "two catalogues, no pack");
    assert_eq!(listing(archive), after);

    // extract: every file is complete and has its final name
    let out_dir = d.join("out");
    ok(&["extract", archive, "--all", "-O", out_dir.to_str().unwrap(), "--verify"]);
    let names: Vec<String> = std::fs::read_dir(&out_dir).unwrap().map(|e| e.unwrap().file_name().into_string().unwrap()).collect();
    assert_eq!(names.len(), 10, "{names:?}");
    for (acc, data) in &expected {
        assert_eq!(&std::fs::read(out_dir.join(format!("{acc}.fna"))).unwrap(), data, "{acc}");
    }
    // a file that cannot be put in place: an error naming it, and no temporary file left
    let blocked = d.join("blocked");
    std::fs::create_dir_all(blocked.join("GCF_000000001.1.fna")).unwrap();
    let fail = gcompress(&["extract", archive, "--genome", "GCF_000000001.1", "-O", blocked.to_str().unwrap()]);
    assert_eq!(fail.status.code(), Some(1));
    assert!(err(&fail).contains("writing") && err(&fail).contains("blocked/GCF_000000001.1.fna"), "{}", err(&fail));
    let names: Vec<String> = std::fs::read_dir(&blocked).unwrap().map(|e| e.unwrap().file_name().into_string().unwrap()).collect();
    assert_eq!(names, ["GCF_000000001.1.fna"]);
    // an existing file is replaced
    std::fs::write(out_dir.join("GCF_000000001.1.fna"), "stale").unwrap();
    ok(&["extract", archive, "--genome", "GCF_000000001.1", "-O", out_dir.to_str().unwrap()]);
    assert_eq!(std::fs::read(out_dir.join("GCF_000000001.1.fna")).unwrap(), expected["GCF_000000001.1"]);
}
