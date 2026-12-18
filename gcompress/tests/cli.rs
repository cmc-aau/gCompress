//! End-to-end tests of the command line.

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
    assert!(line(&info, "Unused").contains("`gcompress compact` reclaims"), "{info}");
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
    let listed = String::from_utf8(ok(&["list", archive, "--long", "--no-header"])).unwrap();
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
        String::from_utf8(ok(&["list", archive, "--long", "--no-header"]))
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

/// `list --contigs` and `extract --region`, on gseq, anchor-mode and zstd packs and on a pack
/// with a reference.
#[test]
fn contigs_and_regions() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |name: &str| d.join(name).to_str().unwrap().to_string();
    let err = |out: &Output| String::from_utf8_lossy(&out.stderr).into_owned();
    let mut expected = write_genomes(d, 0..6, "genomes.tsv");
    // a genome with lower case, N runs and two line widths, and a file that is not FASTA
    let mut seed = 77u64;
    let mut s1 = random_seq(1000, &mut seed);
    s1[..30].fill(b'N');
    s1[100..180].make_ascii_lowercase();
    s1[500..520].fill(b'n');
    s1[995..].fill(b'N');
    let s2 = random_seq(333, &mut seed);
    let mut odd = b">c:1 first one\n".to_vec();
    for l in s1.chunks(60) {
        odd.extend_from_slice(l);
        odd.push(b'\n');
    }
    odd.extend_from_slice(b">second\tdescribed after a tab\n");
    for l in s2.chunks(70) {
        odd.extend_from_slice(l);
        odd.push(b'\n');
    }
    odd.extend_from_slice(b">empty\n");
    std::fs::write(p("odd.fna"), &odd).unwrap();
    std::fs::write(p("text.fna"), "not a FASTA file\r\n").unwrap();
    let mut table = std::fs::read_to_string(p("genomes.tsv")).unwrap();
    table.push_str(&format!("GCF_000000100.1\t{}\t{}\nGCF_000000101.1\t{}\t{}\n", p("odd.fna"), TAXA[0], p("text.fna"), TAXA[0]));
    std::fs::write(p("genomes.tsv"), &table).unwrap();
    expected.extend(write_genomes(d, 6..9, "more.tsv"));
    let records = |data: &[u8]| -> Vec<(String, Vec<u8>)> {
        let mut out: Vec<(String, Vec<u8>)> = Vec::new();
        for l in data.split(|&b| b == b'\n').filter(|l| !l.is_empty()) {
            match l[0] {
                b'>' => out.push((String::from_utf8(l[1..].to_vec()).unwrap(), Vec::new())),
                _ => out.last_mut().unwrap().1.extend_from_slice(l),
            }
        }
        out
    };

    for (variant, extra) in [("gseq", vec![]), ("anchors", vec!["--anchors", "2"]), ("zstd", vec!["--seq-codec", "zstd"])] {
        let archive = p(&format!("{variant}.gcz"));
        let archive = archive.as_str();
        ok(&[&["build", "-g", &p("genomes.tsv"), "-o", archive, "--min-pack-bases", "100000", "--max-pack-bases", "200000", "-q"][..], &extra[..]].concat());
        if variant == "gseq" {
            // new packs of existing species, which reference old packs
            let out = gcompress(&["append", archive, "-g", &p("more.tsv"), "-q"]);
            assert!(out.status.success() && err(&out).contains("+3 genomes") && !err(&out).contains("(0 with a reference pack"), "{}", err(&out));
        }
        let n_fasta = if variant == "gseq" { 9 } else { 6 };

        // contigs
        let listed = gcompress(&["list", archive, "--contigs", "--no-header"]);
        assert!(listed.status.success() && err(&listed).contains("1 genome(s) are stored verbatim"), "{variant}: {}", err(&listed));
        let text = String::from_utf8(listed.stdout).unwrap();
        let rows: Vec<Vec<&str>> = text.lines().map(|l| l.split('\t').collect()).collect();
        assert_eq!(rows.len(), 2 * n_fasta + 3, "{variant}");
        assert!(rows.iter().all(|r| r.len() == 4), "{text}");
        for i in 0..n_fasta {
            let acc = format!("GCF_{i:09}.1");
            let mine: Vec<&Vec<&str>> = rows.iter().filter(|r| r[0] == acc).collect();
            assert_eq!(mine.len(), 2);
            assert_eq!(mine[0][1..], ["ctg1", "25000", format!("genome {i} a>b").as_str()]);
            assert_eq!(mine[1][1..], ["ctg2", "15000", ""]);
        }
        let mine: Vec<&Vec<&str>> = rows.iter().filter(|r| r[0] == "GCF_000000100.1").collect();
        assert_eq!(mine[0][1..], ["c:1", "1000", "first one"]);
        assert_eq!(mine[1][1..], ["second", "333", "described after a tab"]);
        assert_eq!(mine[2][1..], ["empty", "0", ""]);
        let one = String::from_utf8(ok(&["list", archive, "--contigs", "--no-header", "--genome", "GCF_000000003.1"])).unwrap();
        assert_eq!(one.lines().count(), 2);
        assert_eq!(gcompress(&["list", archive, "--contigs", "--long"]).status.code(), Some(2));

        // whole contigs come out as they are in the file; ranges under NAME:FROM-TO
        let last = if variant == "gseq" { "GCF_000000008.1" } else { "GCF_000000005.1" };
        let last_ctg2 = records(&expected[last])[1].1.clone();
        let ctg1_3 = records(&expected["GCF_000000003.1"])[0].1.clone();
        let regions = [
            format!("{last}:ctg2"),
            "GCF_000000003.1:ctg1:1-1".to_string(),
            "RS_GCF_000000003.1:ctg1:24990-25000".to_string(),
            "GCF_000000003.1:ctg1:101-350".to_string(),
            "GCF_000000100.1:c:1".to_string(),
            "GCF_000000100.1:c:1:25-125".to_string(),
            "GCF_000000100.1:c:1:495-1000".to_string(),
            "GCF_000000100.1:second:300-333".to_string(),
            "GCF_000000100.1:empty".to_string(),
            format!("{last}:ctg2:14000-15000"),
        ];
        let args: Vec<&str> = ["extract", archive].into_iter().chain(regions.iter().flat_map(|r| ["--region", r.as_str()])).collect();
        let out = ok(&args);
        let got = records(&out);
        let want: Vec<(String, Vec<u8>)> = vec![
            ("ctg2".into(), last_ctg2.clone()),
            ("ctg1:1-1".into(), ctg1_3[..1].to_vec()),
            ("ctg1:24990-25000".into(), ctg1_3[24989..].to_vec()),
            ("ctg1:101-350".into(), ctg1_3[100..350].to_vec()),
            ("c:1 first one".into(), s1.clone()),
            ("c:1:25-125".into(), s1[24..125].to_vec()),
            ("c:1:495-1000".into(), s1[494..].to_vec()),
            ("second:300-333".into(), s2[299..].to_vec()),
            ("empty".into(), Vec::new()),
            ("ctg2:14000-15000".into(), last_ctg2[13999..].to_vec()),
        ];
        assert_eq!(got.len(), want.len(), "{variant}");
        for (g, w) in got.iter().zip(&want) {
            assert!(g == w, "{variant}: region {} differs", w.0);
        }
        // line widths follow the file: 80 for the generated genomes, 60 and 70 for the odd one
        let text = String::from_utf8(out).unwrap();
        let after = |h: &str| text.split_once(&format!(">{h}\n")).unwrap().1.lines().next().unwrap().len();
        assert_eq!((after("ctg1:101-350"), after("c:1 first one"), after("second:300-333")), (80, 60, 34));
        let whole = ok(&["extract", archive, "--region", &format!("{last}:ctg2"), "--region", &format!("{last}:ctg1")]);
        let file = &expected[last];
        let cut = file.windows(6).position(|w| w == b"\n>ctg2").unwrap() + 1;
        assert!(whole == [&file[cut..], &file[..cut]].concat(), "{variant}: whole contigs are the file's records");

        // a file of regions, and the accession in front of each name
        std::fs::write(p("regions.txt"), "# two regions\nGCF_000000100.1:second:1-10\tnote\n\nGCF_000000001.1:ctg2\n").unwrap();
        let tagged = records(&ok(&["extract", archive, "--regions", &p("regions.txt"), "--region", "GCF_000000002.1:ctg2:5-6", "--tag-headers=/"]));
        let names: Vec<&str> = tagged.iter().map(|r| r.0.as_str()).collect();
        assert_eq!(names, ["GCF_000000002.1/ctg2:5-6", "GCF_000000100.1/second:1-10", "GCF_000000001.1/ctg2"]);
        assert_eq!(tagged[1].1, s2[..10]);

        // what cannot be found is reported, the rest is still written, and the exit code says so
        let bad = ["GCF_000000001.1:ctg9", "GCF_000000001.1:ctg2:15000-15001", "GCF_999999999.1:ctg1", "GCF_000000101.1:x", "GCF_000000001.1:ctg2:0-5", "GCF_000000001.1:ctg2:9-5", "nocolon", "GCF_000000100.1:empty:1-1"];
        let args: Vec<&str> = ["extract", archive, "--region", "GCF_000000001.1:ctg2:1-80"].into_iter().chain(bad.iter().flat_map(|r| ["--region", *r])).collect();
        let out = gcompress(&args);
        assert_eq!(out.status.code(), Some(1), "{variant}");
        assert_eq!(records(&out.stdout).len(), 1);
        let e = err(&out);
        for needle in [
            "no contig named 'ctg9'",
            "has 15000 residues; 15000-15001 is outside it",
            "accession not in archive: GCF_999999999.1",
            "stored verbatim",
            "positions start at 1",
            "'nocolon' is not ACCESSION:CONTIG",
            "has 0 residues",
            "8 of 9 regions could not be extracted",
        ] {
            assert!(e.contains(needle), "{variant}: no '{needle}' in:\n{e}");
        }
        assert_eq!(e.matches("positions start at 1").count(), 2, "0-5 and 9-5: {e}");
        for conflict in [vec!["--all"], vec!["-O", "x"], vec!["--tar"], vec!["--gzip", "1"]] {
            let args: Vec<&str> = ["extract", archive, "--region", "GCF_000000001.1:ctg2"].into_iter().chain(conflict).collect();
            assert_eq!(gcompress(&args).status.code(), Some(2), "{args:?}");
        }
    }
}

/// `--representatives`: the listed genomes lead their pack, in a pack of one species and in
/// a pooled pack alike, on `build` and on `append`.
#[test]
fn representatives_lead_their_packs() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |name: &str| d.join(name).to_str().unwrap().to_string();
    let expected = write_genomes(d, 0..9, "genomes.tsv");
    // one representative per species (genome i has species i % 3), none of them the first by accession
    std::fs::write(p("reps.txt"), "# accession\tspecies\nGCF_000000006.1\talpha\nRS_GCF_000000004.1\tbeta\nGCF_000000005.1\tdelta\nGCF_000000099.1\tnot in the table\n").unwrap();
    let order = |archive: &str| -> Vec<(String, String)> {
        String::from_utf8(ok(&["list", archive, "--long", "--no-header"])).unwrap().lines().map(|l| l.split('\t').collect::<Vec<_>>()).map(|f| (f[1].to_string(), f[0][10..13].to_string())).collect()
    };
    let by_pack = |archive: &str| -> Vec<String> {
        let mut packs: BTreeMap<u32, Vec<String>> = BTreeMap::new();
        for (pack, genome) in order(archive) {
            packs.entry(pack.parse().unwrap()).or_default().push(genome);
        }
        packs.into_values().map(|g| g.join(" ")).collect()
    };

    // everything pooled into one pack: Archaea sort first, then the two Bacteria species
    let pooled = p("pooled.gcz");
    ok(&["build", "-g", &p("genomes.tsv"), "-o", &pooled, "-q"]);
    assert_eq!(by_pack(&pooled), ["002 005 008 000 003 006 001 004 007"]);
    ok(&["build", "-g", &p("genomes.tsv"), "-o", &pooled, "--representatives", &p("reps.txt"), "--force", "-q"]);
    assert_eq!(by_pack(&pooled), ["005 006 004 002 008 000 003 001 007"], "the three representatives, then the rest in order");
    assert!(String::from_utf8(ok(&["info", &pooled])).unwrap().contains("representatives=first"));

    // a pack per species: each representative is its pack's first genome
    let split = p("split.gcz");
    ok(&["build", "-g", &p("genomes.tsv"), "-o", &split, "--min-pack-bases", "100000", "--reps", &p("reps.txt"), "-q"]);
    assert_eq!(by_pack(&split), ["005 002 008", "006 000 003", "004 001 007"]);

    // appended genomes follow the same rule within their new packs
    write_genomes(d, 9..15, "more.tsv");
    std::fs::write(p("reps2.txt"), "GCF_000000013.1\nGCF_000000011.1\n").unwrap();
    ok(&["append", &pooled, "-g", &p("more.tsv"), "--representatives", &p("reps2.txt"), "--no-reference", "-q"]);
    assert_eq!(by_pack(&pooled)[1..], ["011 013 014 009 012 010"]);
    for archive in [&pooled, &split] {
        ok(&["verify", archive]);
    }
    let out = d.join("out");
    ok(&["extract", &split, "--all", "-O", out.to_str().unwrap(), "--verify"]);
    for (acc, data) in &expected {
        assert_eq!(&std::fs::read(out.join(format!("{acc}.fna"))).unwrap(), data, "{acc}");
    }
}

/// `--meta`, `list --columns` and its header row, `verify --quick`, `completions` and
/// `--max-memory`.
#[test]
fn metadata_columns_quick_verify_and_memory_budget() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |name: &str| d.join(name).to_str().unwrap().to_string();
    let expected = write_genomes(d, 0..12, "genomes.tsv");
    let archive = p("a.gcz");
    let text = |args: &[&str]| String::from_utf8(ok(args)).unwrap();

    // metadata: set at build, shown by info and stats, changed and removed by append
    ok(&["build", "-g", &p("genomes.tsv"), "-o", &archive, "--min-pack-bases", "100000", "--max-pack-bases", "200000", "--meta", "release=R1", "--meta", "note = two words = kept", "-q"]);
    let info = text(&["info", &archive]);
    assert!(info.contains("Metadata       release = R1\nMetadata       note = two words = kept\n"), "{info}");
    assert!(info.contains("(container v2, catalogue v3)"), "{info}");
    assert!(text(&["stats", &archive]).contains("meta.release\tR1\nmeta.note\ttwo words = kept\n"));
    let len0 = std::fs::metadata(&archive).unwrap().len();
    ok(&["append", &archive, "--meta", "release=R2", "--meta", "note=", "--meta", "source=test", "-q"]);
    let info = text(&["info", &archive]);
    assert!(info.contains("Metadata       release = R2\nMetadata       source = test\n") && !info.contains("note ="), "{info}");
    let len1 = std::fs::metadata(&archive).unwrap().len();
    assert!(len1 > len0, "a metadata change writes a new catalogue");
    // the same values again change nothing, and an append needs something to do
    let again = gcompress(&["append", &archive, "--meta", "release=R2"]);
    assert!(again.status.success() && String::from_utf8_lossy(&again.stderr).contains("is unchanged"));
    assert_eq!(std::fs::metadata(&archive).unwrap().len(), len1);
    assert_eq!(gcompress(&["append", &archive]).status.code(), Some(2));
    assert_eq!(gcompress(&["append", &archive, "--meta", "release=R2", "--prune"]).status.code(), Some(1));
    for bad in ["novalue", "=x", "two words=x"] {
        assert_eq!(gcompress(&["append", &archive, "--meta", bad]).status.code(), Some(2), "{bad}");
    }

    // list: header rows, chosen columns, MD5 of the file as it was added
    let long = text(&["list", &archive, "--long"]);
    assert_eq!(long.lines().next(), Some("accession\tpack\tfasta_bytes\tcontigs\tbases\ttaxonomy"));
    assert_eq!(long.lines().count(), 13);
    assert_eq!(text(&["list", &archive, "--long", "--no-header"]), long.split_once('\n').unwrap().1);
    assert_eq!(text(&["list", &archive]).lines().count(), 12, "a plain list has no header");
    let cols = text(&["list", &archive, "--columns", "accession,md5,fasta_bytes,genus,species,domain,verbatim,index,contigs,bases", "--genome", "GCF_000000005.1"]);
    let data = &expected["GCF_000000005.1"];
    let md5: String = gcompress::pack::md5_of(data).iter().map(|b| format!("{b:02x}")).collect();
    assert_eq!(cols, format!("accession\tmd5\tfasta_bytes\tgenus\tspecies\tdomain\tverbatim\tindex\tcontigs\tbases\nGCF_000000005.1\t{md5}\t{}\tG9\tG9 delta\tArchaea\tno\t1\t2\t40000\n", data.len()));
    assert_eq!(text(&["list", &archive, "--columns", "species", "--no-header", "--taxon", "g__G9"]), "G9 delta\n".repeat(4));
    assert_eq!(text(&["list", &archive, "--contigs", "--genome", "GCF_000000005.1"]).lines().next(), Some("accession\tcontig\tlength\tdescription"));
    let bad = gcompress(&["list", &archive, "--columns", "accession,size"]);
    assert!(bad.status.code() == Some(2) && String::from_utf8_lossy(&bad.stderr).contains("known: accession, pack"));
    assert_eq!(gcompress(&["list", &archive, "--columns", "md5", "--long"]).status.code(), Some(2));

    // completions name the commands
    for shell in ["bash", "zsh", "fish"] {
        let script = text(&["completions", shell]);
        assert!(script.contains("gcompress") && script.contains("subset") && script.contains("max-memory"), "{shell}");
    }

    // a memory budget too small for two packs still does everything, one pack at a time
    assert_eq!(text(&["-t", "4", "--max-memory", "1", "extract", &archive, "--all", "-c", "--tar"]).len(), text(&["-t", "4", "--max-memory", "0", "extract", &archive, "--all", "-c", "--tar"]).len());
    let small = p("budget.gcz");
    ok(&["-t", "4", "--max-memory", "300M", "build", "-g", &p("genomes.tsv"), "-o", &small, "--min-pack-bases", "100000", "--max-pack-bases", "200000", "--verify", "-q"]);
    ok(&["-t", "4", "--max-memory", "1K", "verify", &small]);
    let out = d.join("out");
    ok(&["--max-memory", "2.5G", "extract", &small, "--all", "-O", out.to_str().unwrap(), "--verify"]);
    for (acc, data) in &expected {
        assert_eq!(&std::fs::read(out.join(format!("{acc}.fna"))).unwrap(), data, "{acc}");
    }
    assert_eq!(gcompress(&["--max-memory", "lots", "verify", &small]).status.code(), Some(2));

    // verify --quick reads every pack and finds a flipped byte without decoding
    let quick = gcompress(&["verify", &archive, "--quick"]);
    assert!(quick.status.success() && String::from_utf8_lossy(&quick.stderr).contains("OK (quick): 3 packs"), "{}", String::from_utf8_lossy(&quick.stderr));
    let mut bytes = std::fs::read(&archive).unwrap();
    bytes[len0 as usize / 2] ^= 0x40;
    std::fs::write(&archive, &bytes).unwrap();
    let quick = gcompress(&["verify", &archive, "--quick"]);
    assert!(!quick.status.success() && String::from_utf8_lossy(&quick.stderr).contains("checksum mismatch in pack"), "{}", String::from_utf8_lossy(&quick.stderr));
}

/// `subset` and `compact` copy packs into a new archive; an archive in the layout of earlier
/// builds is still read and takes the new layout on its next append.
#[test]
fn subset_compact_and_old_layout() {
    use gcompress::archive::{Archive, FOOTER_LEN, FOOT_MAGIC};
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |name: &str| d.join(name).to_str().unwrap().to_string();
    let mut expected = write_genomes(d, 0..12, "genomes.tsv");
    let archive = p("a.gcz");
    let text = |args: &[&str]| String::from_utf8(ok(args)).unwrap();
    let extracted = |archive: &str, name: &str| -> BTreeMap<String, Vec<u8>> {
        let out = d.join(name);
        ok(&["extract", archive, "--all", "-O", out.to_str().unwrap(), "--verify"]);
        std::fs::read_dir(&out).unwrap().map(|e| e.unwrap()).map(|e| (e.file_name().to_str().unwrap().trim_end_matches(".fna").to_string(), std::fs::read(e.path()).unwrap())).collect()
    };
    ok(&["build", "-g", &p("genomes.tsv"), "-o", &archive, "--min-pack-bases", "100000", "--max-pack-bases", "200000", "--meta", "release=R1", "-q"]);

    // rewrite the catalogue the way builds before the sectioned layout stored it
    let old = p("old.gcz");
    {
        let ar = Archive::open(Path::new(&archive)).unwrap();
        let cat_start = ar.file_len - FOOTER_LEN - ar.catalog_bytes;
        let mut bytes = std::fs::read(&archive).unwrap();
        bytes.truncate(cat_start as usize);
        bytes[8..12].copy_from_slice(&1u32.to_le_bytes());
        let cat = zstd::bulk::compress(&ar.catalog.serialize(), 19).unwrap();
        bytes.extend_from_slice(&cat);
        bytes.extend_from_slice(FOOT_MAGIC);
        bytes.extend_from_slice(&cat_start.to_le_bytes());
        bytes.extend_from_slice(&(cat.len() as u64).to_le_bytes());
        bytes.extend_from_slice(&xxhash_rust::xxh3::xxh3_64(&cat).to_le_bytes());
        bytes.extend_from_slice(&1u32.to_le_bytes());
        bytes.extend_from_slice(&0u32.to_le_bytes());
        std::fs::write(&old, bytes).unwrap();
    }
    let info = text(&["info", &old]);
    assert!(info.contains("(container v1, catalogue v1)") && !info.contains("Metadata"), "{info}");
    assert_eq!(text(&["list", &old, "--long"]), text(&["list", &archive, "--long"]));
    assert_eq!(extracted(&old, "old_out"), expected);
    // an append to it (same species, so the new packs reference old ones) writes the new layout
    expected.extend(write_genomes(d, 12..18, "more.tsv"));
    std::fs::write(p("remove.txt"), "GCF_000000000.1\nGCF_000000003.1\nGCF_000000006.1\nGCF_000000009.1\nGCF_000000001.1\n").unwrap();
    let err = String::from_utf8(gcompress(&["append", &old, "-g", &p("more.tsv"), "--remove", &p("remove.txt"), "--verify"]).stderr).unwrap();
    assert!(!err.contains("(0 with a reference pack"), "{err}");
    for gone in ["GCF_000000000.1", "GCF_000000003.1", "GCF_000000006.1", "GCF_000000009.1", "GCF_000000001.1"] {
        expected.remove(gone);
    }
    let info = text(&["info", &old]);
    assert!(info.contains("(container v2, catalogue v3)"), "{info}");
    assert_eq!(extracted(&old, "appended_out"), expected);

    // subset: the genomes of the append only; the packs they reference come along
    let sub = p("sub.gcz");
    std::fs::write(p("want.txt"), "GCF_000000012.1\nGCF_000000016.1\nGCF_000000017.1\n").unwrap();
    let err = String::from_utf8(gcompress(&["subset", &old, "--list", &p("want.txt"), "-o", &sub]).stderr).unwrap();
    assert!(err.contains("[subset] 3 genomes in"), "{err}");
    assert!(err.contains("not selected and are not listed"), "{err}");
    let mut listed: Vec<String> = text(&["list", &sub]).lines().map(String::from).collect();
    listed.sort();
    assert_eq!(listed, ["GCF_000000012.1", "GCF_000000016.1", "GCF_000000017.1"]);
    let got = extracted(&sub, "sub_out");
    assert_eq!(got.len(), 3);
    assert!(got.iter().all(|(acc, data)| &expected[acc] == data));
    ok(&["verify", &sub]);
    ok(&["verify", &sub, "--quick"]);
    let info = text(&["info", &sub]);
    assert!(info.contains("\nSubset         20") && info.contains(": 3 of 13 genomes"), "{info}");
    assert!(std::fs::metadata(&sub).unwrap().len() < std::fs::metadata(&old).unwrap().len());
    // a taxon, and everything
    ok(&["subset", &old, "--taxon", "s__G9 delta", "-o", &sub, "--force"]);
    assert_eq!(text(&["list", &sub, "--columns", "species", "--no-header"]), "G9 delta\n".repeat(6));
    ok(&["verify", &sub]);
    // refusals: an existing output, the archive itself, nothing selected, an unknown accession
    assert_eq!(gcompress(&["subset", &old, "--all", "-o", &sub]).status.code(), Some(1));
    assert_eq!(gcompress(&["subset", &old, "--all", "-o", &old, "--force"]).status.code(), Some(1));
    assert_eq!(gcompress(&["subset", &old, "-o", &p("none.gcz")]).status.code(), Some(1));
    assert_eq!(gcompress(&["subset", &old, "--genome", "GCF_999999999.1", "-o", &p("none.gcz")]).status.code(), Some(1));
    assert!(!Path::new(&p("none.gcz")).exists() && !Path::new(&p("none.gcz.tmp")).exists());
    assert_eq!(extracted(&old, "still_out"), expected, "the source is untouched");

    // compact: the earlier catalogue and the pack left with no genomes go; the rest is the same
    let info = text(&["info", &old]);
    assert!(line(&info, "Unused").contains("`gcompress compact` reclaims"), "{info}");
    let compacted = p("compact.gcz");
    let err = String::from_utf8(gcompress(&["compact", &old, "-o", &compacted]).stderr).unwrap();
    assert!(err.contains("[compact] 13 genomes in"), "{err}");
    assert!(std::fs::metadata(&compacted).unwrap().len() < std::fs::metadata(&old).unwrap().len());
    assert_eq!(extracted(&compacted, "compact_out"), expected);
    assert_eq!(text(&["list", &compacted, "--columns", "accession,md5,taxonomy,fasta_bytes,contigs,bases"]), text(&["list", &old, "--columns", "accession,md5,taxonomy,fasta_bytes,contigs,bases"]));
    let info = text(&["info", &compacted]);
    assert!(info.contains("\nCompact        20") && !info.contains("catalogues "), "{info}");
    ok(&["verify", &compacted]);
    // a compacted archive can be appended to, and compacting an archive with nothing to drop changes nothing in size
    expected.extend(write_genomes(d, 18..21, "third.tsv"));
    ok(&["append", &compacted, "-g", &p("third.tsv"), "--verify", "-q"]);
    assert_eq!(extracted(&compacted, "compact_appended_out"), expected);
    let twice = p("twice.gcz");
    ok(&["compact", &p("sub.gcz"), "-o", &twice]);
    // (but for the note of the step in the catalogue)
    assert!(std::fs::metadata(&twice).unwrap().len().abs_diff(std::fs::metadata(&sub).unwrap().len()) < 64);
    assert_eq!(text(&["list", &twice, "--long"]), text(&["list", &sub, "--long"]));
}
