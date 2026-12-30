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
    assert!(line(&info, "catalogues").contains("from 1 change"), "{info}");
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
        assert!(err(&out).contains("No genomes in taxon 'g__Nope'"), "{}", err(&out));
    }
    assert_eq!(ok(&["list", archive, "--taxon", "g__G1"]).split(|&b| b == b'\n').filter(|l| !l.is_empty()).count(), 4);

    // B9
    let list = d.join("list.txt");
    std::fs::write(&list, "# accession\tnote\n\n GCF_000000001.1\tfirst\n  # indented comment\nGCF_000000004.1\n").unwrap();
    assert_eq!(ok(&["list", archive, "--list", list.to_str().unwrap()]), b"GCF_000000001.1\nGCF_000000004.1\n");

    // B11: nothing new, an unknown removal and a comment: the file must not change
    let before = std::fs::read(archive).unwrap();
    let remove = d.join("remove.txt");
    std::fs::write(&remove, "# withdrawn\nGCF_999999999.1\n").unwrap();
    let out = gcompress(&["append", archive, "-g", tsv, "--remove", remove.to_str().unwrap()]);
    assert!(out.status.success(), "{}", err(&out));
    assert!(err(&out).contains("1 accession(s) to remove are not in the archive: GCF_999999999.1"), "{}", err(&out));
    assert!(err(&out).contains("is unchanged"), "{}", err(&out));
    assert!(std::fs::read(archive).unwrap() == before, "a no-op append rewrote the archive");

    // a real removal still goes through, and the unknown one is still reported
    std::fs::write(&remove, "GCF_999999999.1\nGCF_000000004.1\n").unwrap();
    let out = gcompress(&["append", archive, "-g", tsv, "--remove", remove.to_str().unwrap()]);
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
    // review E8: no temporary directory is left; U4: a stopped extract is resumed, and a
    // file that is there is kept
    assert_eq!(std::fs::read_dir(&out).unwrap().filter_map(|e| e.ok()).filter(|e| e.file_name().to_string_lossy().starts_with('.')).count(), 0);
    let (gone, kept) = (out.join("GCF/000/000/002/GCF_000000002.1.fna"), out.join("GCF/000/000/004/GCF_000000004.1.fna"));
    std::fs::remove_file(&gone).unwrap();
    std::fs::remove_dir(gone.parent().unwrap()).unwrap();
    std::fs::write(&kept, "kept").unwrap();
    let resumed = gcompress(&["extract", archive, "--all", "-O", out.to_str().unwrap(), "--nested", "--skip-existing"]);
    assert!(resumed.status.success() && err(&resumed).contains("Skipping 6 genomes whose files are all in") && err(&resumed).contains("Extracted 1 genomes"), "{}", err(&resumed));
    assert_eq!(std::fs::read(&gone).unwrap(), expected["GCF_000000002.1"]);
    assert_eq!(std::fs::read(&kept).unwrap(), b"kept");
    let again = gcompress(&["extract", archive, "--genome", "GCF_000000004.1", "-O", out.to_str().unwrap(), "--nested"]);
    assert!(again.status.success() && err(&again).contains("is not empty: files of the same names are replaced"), "{}", err(&again));
    assert_eq!(std::fs::read(&kept).unwrap(), expected["GCF_000000004.1"]);
    fails(&["extract", archive, "--all", "-c", "--skip-existing"], "--skip-existing keeps the files already in the -O <dir>");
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
    let args = ["append", archive, "-g", more.to_str().unwrap(), "--remove", remove.to_str().unwrap()];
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
    assert!(err(&real).contains("Appended 3 genomes") && err(&real).contains("1 removed, 1 reclassified"), "{}", err(&real));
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
    let args = ["append", archive, "-g", &p("again.tsv"), "--verify"];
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
    assert!(err(&real).contains("Appended 1 genomes in 1 packs") && err(&real).contains("2 restored"), "{}", err(&real));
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
    let again = gcompress(&["append", archive, "-g", &p("again.tsv")]);
    assert!(err(&again).contains("Appended 0 genomes in 0 packs") && err(&again).contains("1 restored"), "{}", err(&again));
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
            let out = gcompress(&["append", archive, "-g", &p("more.tsv")]);
            assert!(out.status.success() && err(&out).contains("Appended 3 genomes") && !err(&out).contains("(0 with a reference pack"), "{}", err(&out));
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
            "GCF_000000003.1:ctg1:24990-25000".to_string(),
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
    std::fs::write(p("reps.txt"), "# accession\tspecies\nGCF_000000006.1\talpha\nGCF_000000004.1\tbeta\nGCF_000000005.1\tdelta\nGCF_000000099.1\tnot in the table\n").unwrap();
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
    assert!(info.contains("(container v3, catalogue v3)"), "{info}");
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
    assert!(bad.status.code() == Some(1) && String::from_utf8_lossy(&bad.stderr).contains("no column \"size\""), "{}", String::from_utf8_lossy(&bad.stderr));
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
fn subset_compact_and_old_versions() {
    use gcompress::archive::FOOTER_LEN;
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

    // archives of the formats before this sequence codec (container v1 and v2) are refused
    let old = p("old.gcz");
    {
        let mut bytes = std::fs::read(&archive).unwrap();
        let ver = bytes.len() - FOOTER_LEN as usize + 32;
        for v in [1u32, 2] {
            bytes[8..12].copy_from_slice(&v.to_le_bytes());
            bytes[ver..ver + 4].copy_from_slice(&v.to_le_bytes());
            std::fs::write(&old, &bytes).unwrap();
            let err = String::from_utf8(gcompress(&["info", &old]).stderr).unwrap();
            assert!(err.contains(&format!("archive format version {v} is from an older gCompress")), "{err}");
        }
    }
    std::fs::copy(&archive, &old).unwrap();
    // an append to it (same species, so the new packs reference old ones)
    expected.extend(write_genomes(d, 12..18, "more.tsv"));
    std::fs::write(p("remove.txt"), "GCF_000000000.1\nGCF_000000003.1\nGCF_000000006.1\nGCF_000000009.1\nGCF_000000001.1\n").unwrap();
    let err = String::from_utf8(gcompress(&["append", &old, "-g", &p("more.tsv"), "--remove", &p("remove.txt"), "--verify"]).stderr).unwrap();
    assert!(!err.contains("(0 with a reference pack"), "{err}");
    for gone in ["GCF_000000000.1", "GCF_000000003.1", "GCF_000000006.1", "GCF_000000009.1", "GCF_000000001.1"] {
        expected.remove(gone);
    }
    let info = text(&["info", &old]);
    assert!(info.contains("(container v3, catalogue v3)"), "{info}");
    assert_eq!(extracted(&old, "appended_out"), expected);

    // subset: the genomes of the append only; the packs they reference come along
    let sub = p("sub.gcz");
    std::fs::write(p("want.txt"), "GCF_000000012.1\nGCF_000000016.1\nGCF_000000017.1\n").unwrap();
    let err = String::from_utf8(gcompress(&["subset", &old, "--list", &p("want.txt"), "-o", &sub]).stderr).unwrap();
    assert!(err.contains("Wrote 3 genomes in"), "{err}");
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
    assert!(err.contains("Wrote 13 genomes in"), "{err}");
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

fn text_of(args: &[&str]) -> String {
    String::from_utf8(ok(args)).unwrap()
}

fn fails(args: &[&str], message: &str) {
    let out = gcompress(args);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success() && err.contains(message), "gcompress {args:?}: expected an error with {message:?}, got: {err}");
}

#[test]
fn tables_where_sql_and_their_lifecycle() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    write_genomes(d, 0..12, "genomes.tsv");
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    // a table with every type, missing values, and a row for a genome not in the archive
    let mut meta = String::from("accession\tcompleteness\tcontamination\tcountry\trep\tdate\tgenus\n");
    for i in 0..12 {
        let country = ["Denmark", "Spain", "none", "Denmark: Aarhus"][i % 4];
        meta.push_str(&format!("GCF_{i:09}.1\t{}\t{}\t{country}\t{}\t2020-01-{:02}\tX{}\n", 90 + i, i % 3, if i % 4 == 0 { "t" } else { "f" }, i + 1, i % 2));
    }
    meta.push_str("GCA_999999999.1\t50\t9\tFrance\tf\t2020-02-01\tX0\n");
    std::fs::write(d.join("meta.tsv"), &meta).unwrap();
    let (a, plain) = (p("a.gcz"), p("plain.gcz"));
    ok(&["build", "-g", &p("genomes.tsv"), "-o", &plain, "-q"]);
    assert!(line(&text_of(&["info", &plain]), "Created").contains("catalogue v3"), "no tables: still version 3");
    let build = gcompress(&["build", "-g", &p("genomes.tsv"), "-o", &a, "--table", &format!("metadata={}", p("meta.tsv"))]);
    assert!(build.status.success() && String::from_utf8_lossy(&build.stderr).contains("1 row for genomes not in the archive was left out"));
    let info = text_of(&["info", &a]);
    assert!(line(&info, "Created").contains("catalogue v4"), "{info}");
    assert!(line(&info, "Table").contains("metadata: 12 rows, 7 columns"), "{info}");
    assert_eq!(
        text_of(&["table", "schema", &a, "metadata"]),
        "column\ttype\tmissing\naccession\ttext\t0\ncompleteness\tinteger\t0\ncontamination\tinteger\t0\ncountry\ttext\t3\nrep\tboolean\t0\ndate\tdate\t0\ngenus\ttext\t0\n"
    );
    let genomes_schema = text_of(&["table", "schema", &a, "genomes"]);
    assert!(
        genomes_schema.contains("\ncompleteness\tinteger\ttable metadata\n") && genomes_schema.contains("\nmetadata_genus\ttext\ttable metadata\n"),
        "a name the catalogue has is prefixed: {genomes_schema}"
    );
    let summary = text_of(&["table", "schema", &a, "metadata", "--summary"]);
    assert!(summary.contains("90 to 101") && summary.contains("2020-01-01 to 2020-01-12") && summary.contains("\"Denmark\" (3)"), "{summary}");

    // --where alone, narrowing --taxon, with --all; --sql; --list - from stdin
    let w = "completeness >= 95 AND country LIKE 'Denmark%'";
    // genomes come in catalogue order
    let sorted = |t: String| -> Vec<String> {
        let mut v: Vec<String> = t.lines().map(String::from).collect();
        v.sort();
        v
    };
    assert_eq!(sorted(text_of(&["list", &a, "--where", w])), ["GCF_000000007.1", "GCF_000000008.1", "GCF_000000011.1"]);
    assert_eq!(text_of(&["list", &a, "--where", w, "--all"]), text_of(&["list", &a, "--where", w]));
    assert_eq!(sorted(text_of(&["list", &a, "--taxon", "s__G9 delta", "--where", w])), ["GCF_000000008.1", "GCF_000000011.1"]);
    assert_eq!(text_of(&["list", &a, "--where", "country IS NULL", "--columns", "accession,country,rep,date", "--no-header"]).lines().count(), 3);
    assert_eq!(text_of(&["list", &a, "--genome", "GCF_000000004.1", "--columns", "accession,rep,date,metadata_genus,genus,verbatim", "--no-header"]), "GCF_000000004.1\tt\t2020-01-05\tX0\tG1\tno\n");
    assert_eq!(sorted(text_of(&["list", &a, "--sql", "SELECT accession FROM metadata ORDER BY completeness DESC LIMIT 2"])), ["GCF_000000010.1", "GCF_000000011.1"]);
    let mut child =
        Command::new(env!("CARGO_BIN_EXE_gcompress")).args(["list", &a, "--list", "-", "--where", "rep"]).stdin(std::process::Stdio::piped()).stdout(std::process::Stdio::piped()).spawn().unwrap();
    std::io::Write::write_all(child.stdin.as_mut().unwrap(), b"GCF_000000004.1\nGCF_000000005.1\n").unwrap();
    assert_eq!(String::from_utf8(child.wait_with_output().unwrap().stdout).unwrap(), "GCF_000000004.1\n");
    let none = gcompress(&["list", &a, "--where", "completeness > 1000"]);
    assert!(none.status.code() == Some(1) && none.stdout.is_empty() && String::from_utf8_lossy(&none.stderr).contains("No genomes match"));

    // sql: grouping, window functions, CSV
    assert_eq!(text_of(&["sql", &a, "SELECT genus, count(*) AS n, sum(rep) FROM genomes GROUP BY genus ORDER BY genus"]), "genus\tn\tsum(rep)\nG1\t8\t2\nG9\t4\t1\n");
    assert_eq!(
        text_of(&[
            "sql",
            &a,
            "--no-header",
            "SELECT accession FROM (SELECT accession, row_number() OVER (PARTITION BY species ORDER BY completeness DESC) AS r FROM genomes) WHERE r = 1 ORDER BY accession"
        ]),
        "GCF_000000009.1\nGCF_000000010.1\nGCF_000000011.1\n"
    );
    assert_eq!(text_of(&["sql", &a, "--csv", "SELECT 'a,b' AS x, 1.5 AS y, NULL AS z"]), "x,y,z\n\"a,b\",1.5,\n");
    // only reading is allowed, one statement, and a misspelt column gets a suggestion
    for (bad, why) in [
        ("ATTACH 'x.db' AS x", "not authorized"),
        ("DELETE FROM genomes", "may not be modified"),
        ("PRAGMA table_info(genomes)", "not authorized"),
        ("CREATE TABLE t(x)", "not authorized"),
        ("SELECT load_extension('x')", "not authorized"),
    ] {
        fails(&["sql", &a, bad], why);
    }
    fails(&["sql", &a, "SELECT 1; SELECT 2"], "");
    fails(&["list", &a, "--where", "completenes > 1"], "did you mean completeness");
    assert!(!d.join("x.db").exists());

    // table add: a second table from CSV with another key; replace, merge, drop, export
    std::fs::write(d.join("extra.csv"), "id,note\nGCF_000000001.1,\"one, two\"\nGCF_000000002.1,\"say \"\"hi\"\"\"\n").unwrap();
    ok(&["table", "add", &a, "extra", &p("extra.csv"), "--key", "id", "-q"]);
    fails(&["table", "add", &a, "extra", &p("extra.csv"), "--key", "id"], "--replace or --merge");
    fails(&["table", "add", &a, "Bad-Name", &p("extra.csv")], "invalid table name");
    fails(&["table", "add", &a, "genomes", &p("extra.csv")], "is taken");
    // rows in catalogue order, where GCF_000000002.1 comes first
    let order = text_of(&["list", &a, "--columns", "accession", "--no-header"]);
    let at = |acc: &str| order.lines().position(|l| l == acc).unwrap();
    assert!(at("GCF_000000002.1") < at("GCF_000000001.1"), "{order}");
    assert_eq!(text_of(&["table", "export", &a, "extra"]), "accession\tnote\nGCF_000000002.1\tsay \"hi\"\nGCF_000000001.1\tone, two\n");
    std::fs::write(d.join("more.tsv"), "accession\tnote\tscore\nGCF_000000002.1\tchanged\t7\nGCF_000000003.1\tnew\t1\n").unwrap();
    ok(&["table", "add", &a, "extra", &p("more.tsv"), "--merge", "-q"]);
    assert_eq!(sorted(text_of(&["table", "export", &a, "extra"])), ["GCF_000000001.1\tone, two\t", "GCF_000000002.1\tchanged\t7", "GCF_000000003.1\tnew\t1", "accession\tnote\tscore"]);
    ok(&["table", "add", &a, "extra", &p("more.tsv"), "--replace", "--types", "score=real", "-q"]);
    assert_eq!(text_of(&["table", "schema", &a, "extra"]), "column\ttype\tmissing\naccession\ttext\t0\nnote\ttext\t0\nscore\treal\t0\n");
    assert_eq!(text_of(&["list", &a, "--where", "score > 5"]), "GCF_000000002.1\n");
    assert!(text_of(&["table", "export", &a, "metadata", "--columns", "accession,rep", "--no-header"]).lines().any(|l| l == "GCF_000000000.1\tt"));
    let unused = text_of(&["info", &a]);
    assert!(line(&unused, "catalogues").contains("replaced or dropped tables"), "{unused}");

    // subset keeps the rows of the genomes it keeps; compact keeps every table; both verify
    let (sub, comp) = (p("sub.gcz"), p("comp.gcz"));
    ok(&["subset", &a, "--where", "rep", "-o", &sub, "-q"]);
    assert_eq!(sorted(text_of(&["table", "export", &sub, "metadata", "--columns", "accession", "--no-header"])), ["GCF_000000000.1", "GCF_000000004.1", "GCF_000000008.1"]);
    assert_eq!(text_of(&["table", "export", &sub, "extra", "--no-header"]), "");
    ok(&["compact", &a, "-o", &comp, "-q"]);
    assert!(line(&text_of(&["info", &comp]), "Unused").ends_with("none"));
    assert_eq!(text_of(&["sql", &comp, "SELECT * FROM genomes"]), text_of(&["sql", &a, "SELECT * FROM genomes"]));
    for x in [&a, &sub, &comp] {
        ok(&["verify", x, "-q"]);
        ok(&["verify", x, "--quick", "-q"]);
    }

    // appends keep the tables; removed genomes are restored past a dropped table's blob
    std::fs::write(d.join("rm.txt"), "GCF_000000003.1\nGCF_000000006.1\n").unwrap();
    ok(&["append", &a, "--remove", &p("rm.txt"), "-q"]);
    ok(&["table", "drop", &a, "extra", "-q"]);
    fails(&["table", "drop", &a, "extra"], "no table");
    assert_eq!(text_of(&["list", &a, "--where", "completeness IS NOT NULL"]).lines().count(), 10);
    let restored = gcompress(&["append", &a, "-g", &p("genomes.tsv")]);
    assert!(String::from_utf8_lossy(&restored.stderr).contains("2 restored"), "{}", String::from_utf8_lossy(&restored.stderr));
    assert_eq!(text_of(&["list", &a, "--where", "completeness IS NOT NULL"]).lines().count(), 12);
    ok(&["verify", &a, "-q"]);
    // append --table replaces the table
    std::fs::write(d.join("meta2.tsv"), "accession\tcompleteness\nGCF_000000001.1\t1\n").unwrap();
    ok(&["append", &a, "--table", &format!("metadata={}", p("meta2.tsv")), "-q"]);
    assert_eq!(text_of(&["sql", &a, "--no-header", "SELECT count(*), sum(completeness) FROM metadata"]), "1\t1\n");

    // a damaged table is found by verify and by queries that read it, and does not stop genome extraction
    let ar = gcompress::archive::Archive::open(std::path::Path::new(&comp)).unwrap();
    let t = ar.catalog.tables.iter().find(|t| t.name == "metadata").unwrap().clone();
    drop(ar);
    let mut bytes = std::fs::read(&comp).unwrap();
    bytes[(t.offset + t.len / 2) as usize] ^= 0x40;
    std::fs::write(&comp, &bytes).unwrap();
    fails(&["verify", &comp, "--quick"], "checksum mismatch in table metadata");
    // (a query reads only the columns it names, each checked by its own checksum)
    fails(&["sql", &comp, "SELECT * FROM metadata"], "checksum mismatch");
    ok(&["extract", &comp, "--all", "--null", "--verify", "-q"]);
    ok(&["list", &comp, "--columns", "accession,genus"]);
}

/// An NCBI-style GFF of the first open reading frames on the plus strand of a genome's first
/// contig.
fn orf_gff(fasta: &[u8]) -> String {
    let text = String::from_utf8_lossy(fasta);
    let mut lines = text.lines();
    let name = lines.next().unwrap()[1..].split_whitespace().next().unwrap();
    let seq: Vec<u8> = lines.take_while(|l| !l.starts_with('>')).flat_map(|l| l.bytes()).collect();
    let mut out = format!("##gff-version 3\n#!processor NCBI annotwriter\n##sequence-region {name} 1 {}\n", seq.len());
    let (mut i, mut n) = (0, 0);
    while i + 3 <= seq.len() && n < 6 {
        if &seq[i..i + 3] == b"ATG" {
            let stop = (i..seq.len() - 2).step_by(3).find(|&j| matches!(&seq[j..j + 3], b"TAA" | b"TAG" | b"TGA"));
            if let Some(j) = stop.filter(|&j| j - i >= 60) {
                n += 1;
                let (s, e) = (i + 1, j + 3);
                out += &format!("{name}\tRefSeq\tgene\t{s}\t{e}\t.\t+\t.\tID=gene-T_{n:04};Name=T_{n:04};gbkey=Gene;locus_tag=T_{n:04}\n");
                out += &format!("{name}\tProtein Homology\tCDS\t{s}\t{e}\t.\t+\t0\tID=cds-P{n}.1;Parent=gene-T_{n:04};Name=P{n}.1;gbkey=CDS;locus_tag=T_{n:04};product=protein {n};protein_id=P{n}.1;transl_table=11\n");
                i = j + 3;
                continue;
            }
        }
        i += 1;
    }
    assert!(n >= 2, "too few reading frames");
    out
}

#[test]
fn ncbi_genes_add_extract_and_refusals() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let genomes = write_genomes(d, 0..3, "genomes.tsv");
    let archive = p("a.gcz");
    ok(&["build", "-g", &p("genomes.tsv"), "-o", &archive, "-q"]);
    let mut table = String::from("accession\tgff\n");
    let mut gffs = BTreeMap::new();
    for (acc, fasta) in &genomes {
        let gff = orf_gff(fasta);
        std::fs::write(p(&format!("{acc}.gff")), &gff).unwrap();
        table += &format!("{acc}\t{}\n", p(&format!("{acc}.gff")));
        gffs.insert(acc.clone(), gff);
    }
    std::fs::write(p("genes.tsv"), &table).unwrap();
    fails(&["genes", "add", &archive, "ncbi", &p("genes.tsv"), "--profile", "ncbi", "--gene-scores", "-q"], "--gene-scores applies to Prodigal's GFF files");
    ok(&["genes", "add", &archive, "ncbi", &p("genes.tsv"), "--profile", "ncbi", "-q"]);
    let info = text_of(&["info", &archive]);
    assert!(info.contains("NCBI"), "{info}");
    // a set keeps its profile
    fails(&["genes", "add", &archive, "ncbi", &p("genes.tsv"), "--replace", "-q"], "these are prodigal");
    // the files come back under NCBI's names; the GFF exactly
    let out = p("out");
    ok(&["extract", &archive, "--all", "--set", "ncbi", "--files", "gff,genes,proteins", "-O", &out, "--verify", "-q"]);
    for (acc, gff) in &gffs {
        assert_eq!(&std::fs::read_to_string(format!("{out}/{acc}_genomic.gff")).unwrap(), gff);
        let fna = std::fs::read_to_string(format!("{out}/{acc}_cds_from_genomic.fna")).unwrap();
        let faa = std::fs::read_to_string(format!("{out}/{acc}_translated_cds.faa")).unwrap();
        assert!(fna.contains("_cds_P1.1_1 [locus_tag=T_0001] [protein=protein 1] [protein_id=P1.1] [location="), "{fna}");
        assert!(faa.starts_with(&format!(">lcl|{}_prot_P1.1_1 ", gff.lines().nth(2).unwrap().split(' ').nth(1).unwrap())) && faa.lines().nth(1).unwrap().starts_with('M'), "{faa}");
    }
    // a CDS that does not end in a stop codon of this genome is refused, and nothing is written
    let before = std::fs::read(&archive).unwrap();
    let gff = &gffs["GCF_000000000.1"];
    let cds: Vec<&str> = gff.lines().find(|l| l.contains("\tCDS\t")).unwrap().split('\t').collect();
    let end: u64 = cds[4].parse().unwrap();
    let moved = gff.replacen(&format!("\tCDS\t{}\t{end}\t", cds[3]), &format!("\tCDS\t{}\t{}\t", cds[3], end - 3), 1);
    std::fs::write(p("moved.gff"), moved).unwrap();
    std::fs::write(p("moved.tsv"), table.replace(&p("GCF_000000000.1.gff"), &p("moved.gff"))).unwrap();
    let err = String::from_utf8(gcompress(&["genes", "add", &archive, "other", &p("moved.tsv"), "--profile", "ncbi", "-q"]).stderr).unwrap();
    assert!(err.contains("GCF_000000000.1") && err.contains("nothing was written"), "{err}");
    assert_eq!(std::fs::read(&archive).unwrap(), before);
}

/// The genes of a eukaryote: spliced, with a genetic code per CDS and transcripts, from the GFF
/// alone and with the caller's own files to check against.
#[test]
fn transcripts_and_mixed_genetic_codes() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let acc = "GCF_000000001.1";
    // the gene in 3 exons, 1..10, 21..21 and 31..40; the mitochondrial one with a TGA (table 4)
    let n1 = format!("ATGAAACCCGGTAAGTTCAGCGTAATTCAGTTGGGTTTAA{}", "ACGTTGCA".repeat(60));
    std::fs::write(p("g.fna"), format!(">n1\n{n1}\n>m1\nATGTGAAAATAA\n")).unwrap();
    std::fs::write(p("g.tsv"), format!("{acc}\t{}\t{}\n", p("g.fna"), TAXA[0])).unwrap();
    let feature = |kind: &str, (s, e): (u32, u32), phase: &str, attrs: &str| format!("n1\tRefSeq\t{kind}\t{s}\t{e}\t.\t+\t{phase}\t{attrs}\n");
    let mut gff = String::from("##gff-version 3\n#!genome-build-accession NCBI_Assembly:GCF_000000001.1\n");
    gff += &feature("gene", (1, 40), ".", "ID=gene-E1;Dbxref=GeneID:1;gbkey=Gene;locus_tag=E1");
    gff += &feature("mRNA", (1, 40), ".", "ID=rna-XM_1.1;Parent=gene-E1;Dbxref=GeneID:1;gbkey=mRNA;locus_tag=E1;product=one;transcript_id=XM_1.1");
    for (i, part) in [(1, 10), (21, 21), (31, 40)].into_iter().enumerate() {
        gff += &feature("exon", part, ".", &format!("ID=exon-XM_1.1-{i};Parent=rna-XM_1.1;gbkey=mRNA"));
    }
    for (part, phase) in [((1, 10), "0"), ((21, 21), "2"), ((31, 40), "1")] {
        gff += &feature("CDS", part, phase, "ID=cds-XP_1.1;Parent=rna-XM_1.1;Dbxref=GeneID:1;gbkey=CDS;locus_tag=E1;product=one;protein_id=XP_1.1");
    }
    gff += "m1\tRefSeq\tCDS\t1\t12\t.\t+\t0\tID=cds-YP_2.1;gbkey=CDS;locus_tag=E2;product=two;protein_id=YP_2.1;transl_table=4\n";
    std::fs::write(p("g.gff"), &gff).unwrap();
    let archive = p("a.gcz");
    ok(&["build", "-g", &p("g.tsv"), "-o", &archive, "-q"]);
    std::fs::write(p("none.tsv"), format!("{acc}\t{}\n", p("g.gff"))).unwrap();
    fails(&["genes", "add", &archive, "ncbi", &p("none.tsv"), "--profile", "ncbi", "-q"], "no translation table");
    std::fs::write(p("one.tsv"), format!("{acc}\t{}\t1\n", p("g.gff"))).unwrap();
    ok(&["genes", "add", &archive, "ncbi", &p("one.tsv"), "--profile", "ncbi", "-q"]);
    let names = ["_genomic.gff", "_cds_from_genomic.fna", "_translated_cds.faa", "_rna_from_genomic.fna"];
    let read = |out: &str| names.map(|n| std::fs::read_to_string(format!("{out}/{acc}{n}")).unwrap());
    ok(&["extract", &archive, "--all", "--files", "gff,genes,proteins,transcripts", "-O", &p("out"), "--verify", "-q"]);
    let [g, fna, faa, rna] = read(&p("out"));
    assert_eq!(g, gff);
    assert!(fna.contains("[location=join(1..10,21,31..40)] [gbkey=CDS]\nATGAAACCCGCTTGGGTTTAA\n"), "{fna}");
    assert_eq!(faa.lines().filter(|l| !l.starts_with('>')).collect::<Vec<_>>(), ["MKPAWV", "MWK"]);
    assert_eq!(rna, ">lcl|n1_mrna_XM_1.1_1 [locus_tag=E1] [db_xref=GeneID:1] [product=one] [transcript_id=XM_1.1] [location=join(1..10,21,31..40)] [gbkey=mRNA]\nATGAAACCCGCTTGGGTTTAA\n");
    // one kind of file, on stdout and under tags
    assert_eq!(text_of(&["extract", &archive, "--all", "--files", "transcripts", "-c", "-q"]), rna);
    assert!(text_of(&["extract", &archive, "--all", "--files", "transcripts", "-c", "--tag-headers", "-q"]).starts_with(&format!(">{acc}|lcl|n1_mrna")));
    let gz = ok(&["extract", &archive, "--all", "--files", "transcripts", "-c", "--gzip", "6", "-q"]);
    std::fs::write(p("rna.gz"), gz).unwrap();
    assert_eq!(gunzip(Path::new(&p("rna.gz"))), rna.as_bytes());
    // the caller's own transcripts, edited: they come back so, and the checksum is of them too
    std::fs::write(p("rna.fna"), rna.replace("product=one", "product=another")).unwrap();
    std::fs::write(p("own.tsv"), format!("{acc}\t{}\t1\t\t\t{}\n", p("g.gff"), p("rna.fna"))).unwrap();
    ok(&["genes", "add", &archive, "own", &p("own.tsv"), "--profile", "ncbi", "-q"]);
    ok(&["extract", &archive, "--all", "--set", "own", "--files", "gff,genes,proteins,transcripts", "-O", &p("own"), "--verify", "-q"]);
    assert_eq!(read(&p("own")), [gff.clone(), fna, faa, rna.replace("product=one", "product=another")]);
    ok(&["verify", &archive, "-q"]);
    // a transcript FASTA that is not there is told before anything is read
    std::fs::write(p("gone.tsv"), format!("{acc}\t{}\t1\t\t\t{}\n", p("g.gff"), p("gone.fna"))).unwrap();
    fails(&["genes", "add", &archive, "gone", &p("gone.tsv"), "--profile", "ncbi", "-q"], "gone.fna");
}

/// Second review, B20, B22, B24, B25 and B26: a genome removed before `genes add` is restored,
/// a failed final rename keeps the finished archive, output errors are reported, `--all` does
/// not mix with other selectors, and `--where` stays inside its filter.
#[test]
fn restore_past_genes_rename_output_errors_and_selection() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let genomes = write_genomes(d, 0..6, "genomes.tsv");
    let archive = p("a.gcz");
    ok(&["build", "-g", &p("genomes.tsv"), "-o", &archive, "-q"]);

    // B20: remove a genome, add genes to the others, then list it again: it is restored
    std::fs::write(p("rm.txt"), "GCF_000000004.1\n").unwrap();
    ok(&["append", &archive, "--remove", &p("rm.txt"), "-q"]);
    let mut table = String::from("accession\tgff\n");
    for (acc, fasta) in genomes.iter().filter(|(a, _)| a.as_str() != "GCF_000000004.1") {
        std::fs::write(p(&format!("{acc}.gff")), orf_gff(fasta)).unwrap();
        table += &format!("{acc}\t{}\n", p(&format!("{acc}.gff")));
    }
    std::fs::write(p("genes.tsv"), &table).unwrap();
    ok(&["genes", "add", &archive, "ncbi", &p("genes.tsv"), "--profile", "ncbi", "-q"]);
    let dry = text_of(&["append", &archive, "-g", &p("genomes.tsv"), "--dry-run"]);
    assert!(dry.lines().any(|l| l.starts_with("restore\tGCF_000000004.1\t")), "{dry}");
    let n_packs = gcompress::archive::Archive::open(Path::new(&archive)).unwrap().catalog.packs.len();
    let again = gcompress(&["append", &archive, "-g", &p("genomes.tsv")]);
    assert!(String::from_utf8_lossy(&again.stderr).contains("1 restored"), "{}", String::from_utf8_lossy(&again.stderr));
    assert_eq!(gcompress::archive::Archive::open(Path::new(&archive)).unwrap().catalog.packs.len(), n_packs, "nothing encoded again");
    ok(&["verify", &archive, "-q"]);

    // B22: the output is a directory, so the rename fails; the finished archive is kept
    let blocked = p("blocked.gcz");
    std::fs::create_dir(&blocked).unwrap();
    fails(&["build", "-g", &p("genomes.tsv"), "-o", &blocked, "--force", "-q"], "the finished archive is kept at");
    ok(&["verify", &format!("{blocked}.tmp"), "-q"]);
    fails(&["subset", &archive, "--all", "-o", &blocked, "--force", "-q"], "the finished archive is kept at");

    // B24: a write that fails is an error, not a truncated listing
    if Path::new("/dev/full").exists() {
        for args in [&["list", &archive][..], &["list", &archive, "--long"], &["taxa", &archive], &["stats", &archive, "--packs"]] {
            let full = std::fs::OpenOptions::new().write(true).open("/dev/full").unwrap();
            let out = Command::new(env!("CARGO_BIN_EXE_gcompress")).args(args).stdout(full).output().unwrap();
            assert_eq!(out.status.code(), Some(1), "gcompress {args:?} into a full disk: {}", String::from_utf8_lossy(&out.stderr));
        }
    }

    // B25: --all does not combine with a selector it would override
    for other in [&["--taxon", "s__G9 delta"][..], &["--genome", "GCF_000000001.1"], &["--list", &p("rm.txt")], &["--sql", "SELECT accession FROM genomes"]] {
        fails(&[&["list", &archive, "--all"][..], other].concat(), "cannot be used with");
    }
    assert_eq!(text_of(&["list", &archive, "--all", "--where", "contigs = 2"]).lines().count(), 6);

    // B26: --where is one expression; quoted parentheses are fine
    for (bad, why) in [
        ("1) UNION SELECT 999999 --", "closes a parenthesis it did not open"),
        ("1) OR (1", "closes a parenthesis it did not open"),
        ("(contigs = 2", "leaves a parenthesis open"),
        ("contigs = 2 -- x", "comment"),
        ("contigs = 2 /* x */", "comment"),
        ("contigs = 2; SELECT 1", "';'"),
        ("species = 'G1", "unclosed"),
    ] {
        fails(&["list", &archive, "--where", bad], why);
    }
    let quoted = text_of(&["list", &archive, "--taxon", "s__G9 delta", "--where", "(contigs = 2) AND species != 'a)b' AND \"genus\" != ')'"]);
    assert_eq!(quoted.lines().count(), 2, "{quoted}");
}

/// Second review, B30, B31 and B33: numbers a float would change stay text, a column of
/// numbers with a few other values is reported (and `--null` makes it numeric), and the
/// table rows of removed genomes are hidden until the genomes are restored.
#[test]
fn table_types_and_rows_of_removed_genomes() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    write_genomes(d, 0..6, "genomes.tsv");
    let a = p("a.gcz");
    ok(&["build", "-g", &p("genomes.tsv"), "-o", &a, "-q"]);
    let mut meta = String::from("accession\tcompleteness\tbig\n");
    for i in 0..6 {
        let completeness = ["90", "95", "100", "unknown", "97", "99"][i];
        let big = if i == 0 { "1234567890123456789" } else { "2.5" };
        meta += &format!("GCF_{i:09}.1\t{completeness}\t{big}\n");
    }
    std::fs::write(p("meta.tsv"), &meta).unwrap();
    let add = gcompress(&["table", "add", &a, "metadata", &p("meta.tsv")]);
    let log = String::from_utf8_lossy(&add.stderr);
    assert!(add.status.success(), "{log}");
    assert!(log.contains("column completeness: 1 of 6 values are not numbers (\"unknown\" (1))") && log.contains("--null \"unknown\""), "{log}");
    assert!(log.contains("column big: numbers such as \"1234567890123456789\""), "{log}");
    let schema = text_of(&["table", "schema", &a, "metadata"]);
    assert!(schema.contains("completeness\ttext") && schema.contains("big\ttext"), "{schema}");
    assert!(text_of(&["table", "export", &a, "metadata", "--columns", "big", "--no-header"]).lines().any(|l| l == "1234567890123456789"), "every digit kept");
    // with "unknown" read as missing the column is a number and compares as one
    let again = gcompress(&["table", "add", &a, "metadata", &p("meta.tsv"), "--replace", "--null", "unknown"]);
    assert!(!String::from_utf8_lossy(&again.stderr).contains("column completeness"), "{}", String::from_utf8_lossy(&again.stderr));
    assert!(text_of(&["table", "schema", &a, "metadata"]).contains("completeness\tinteger\t1"));
    let mut high: Vec<String> = text_of(&["list", &a, "--where", "completeness >= 95"]).lines().map(String::from).collect();
    high.sort();
    assert_eq!(high, ["GCF_000000001.1", "GCF_000000002.1", "GCF_000000004.1", "GCF_000000005.1"]);

    // B33: rows of removed genomes are hidden from queries and exports, and come back on restore
    std::fs::write(p("rm.txt"), "GCF_000000002.1\n").unwrap();
    ok(&["append", &a, "--remove", &p("rm.txt"), "-q"]);
    let ids = text_of(&["list", &a, "--sql", "SELECT accession FROM metadata"]);
    assert_eq!(ids.lines().count(), 5, "{ids}");
    assert!(!ids.contains("GCF_000000002.1"));
    assert_eq!(text_of(&["table", "export", &a, "metadata", "--no-header"]).lines().count(), 5);
    assert_eq!(text_of(&["sql", &a, "--no-header", "SELECT count(*) FROM metadata"]), "5\n");
    ok(&["append", &a, "-g", &p("genomes.tsv"), "-q"]);
    assert_eq!(text_of(&["table", "export", &a, "metadata", "--no-header"]).lines().count(), 6);
    assert_eq!(text_of(&["list", &a, "--where", "completeness = 100"]), "GCF_000000002.1\n");
}

/// `gc_cont=` values blanked: gCompress writes each gene's own GC where Prodigal writes that of
/// a window two bases off on the minus strand (see "Extracting genes" in the documentation).
fn mask_gc(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(i) = rest.find("gc_cont=") {
        out.push_str(&rest[..i + 8]);
        rest = rest[i + 8..].trim_start_matches(|c: char| c.is_ascii_digit() || c == '.');
    }
    out.push_str(rest);
    out
}

fn gunzip(path: &Path) -> Vec<u8> {
    let mut out = Vec::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path).unwrap()).read_to_end(&mut out).unwrap();
    out
}

/// The Prodigal profile end to end (review U13), on a genome cut from GTDB R232 and Prodigal
/// 2.6.3's own files for it (`tests/data/genes_input`): `genes add` with scores, the three files
/// back as Prodigal wrote them (gene GC aside, or exactly with `--caller-gc`, U3), `verify`, the
/// `genes` column, a refused GFF that writes nothing or with `--skip-refused` is skipped (U2),
/// `--replace` and `genes drop`.
#[test]
fn prodigal_genes_add_extract_replace_and_drop() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/genes_input");
    let acc = "GCF_037287565.1";
    let file = |ext: &str| input.join(format!("{acc}.{ext}.gz")).to_str().unwrap().to_string();
    std::fs::write(p("genomes.tsv"), format!("{acc}\t{}\t{}\n", file("fna"), TAXA[0])).unwrap();
    let archive = p("a.gcz");
    ok(&["build", "-g", &p("genomes.tsv"), "-o", &archive, "-q"]);
    let table = format!("accession\tgff\ttable\tgenes\tproteins\n{acc}\t{}\t\t{}\t{}\n", file("gff"), file("ffn"), file("faa"));
    std::fs::write(p("genes.tsv"), &table).unwrap();
    ok(&["genes", "add", &archive, "prodigal", &p("genes.tsv"), "--gene-scores", "-q"]);
    let info = text_of(&["info", &archive]);
    assert!(info.contains("prodigal: 1 genome of 1") && info.contains("with its scores"), "{info}");
    // the files back, under GTDB's names
    let out = p("out");
    ok(&["extract", &archive, "--all", "--files", "genome,gff,genes,proteins", "-O", &out, "--verify", "-q"]);
    assert_eq!(std::fs::read(format!("{out}/{acc}.fna")).unwrap(), gunzip(Path::new(&file("fna"))));
    for (ext, name) in [("gff", "gff"), ("ffn", "fna"), ("faa", "faa")] {
        let want = String::from_utf8(gunzip(Path::new(&file(ext)))).unwrap();
        let got = std::fs::read_to_string(format!("{out}/{acc}_protein.{name}")).unwrap();
        assert_eq!(mask_gc(&got), mask_gc(&want), "{acc}_protein.{name}");
        assert_ne!(got, want, "Prodigal's gene GC differs on the minus strand");
    }
    // with the caller's gene GC, byte for byte Prodigal's files
    let exact = p("exact");
    ok(&["extract", &archive, "--all", "--files", "gff,genes,proteins", "--caller-gc", "-O", &exact, "--verify", "-q"]);
    for (ext, name) in [("gff", "gff"), ("ffn", "fna"), ("faa", "faa")] {
        assert!(std::fs::read(format!("{exact}/{acc}_protein.{name}")).unwrap() == gunzip(Path::new(&file(ext))), "{acc}_protein.{name}");
    }
    fails(&["extract", &archive, "--all", "--caller-gc", "-c", "-q"], "--caller-gc applies to gene files");
    let gff = String::from_utf8(gunzip(Path::new(&file("gff")))).unwrap();
    let n_genes = gff.lines().filter(|l| l.contains("\tCDS\t")).count();
    ok(&["verify", &archive, "-q"]);
    assert_eq!(text_of(&["list", &archive, "--columns", "accession,genes", "--no-header"]), format!("{acc}\t{n_genes}\n"));
    // a set is added to once per genome, unless replaced
    fails(&["genes", "add", &archive, "prodigal", &p("genes.tsv"), "-q"], "--replace");
    // a gene that ends three bases early ends on no stop codon: nothing is written, and
    // --refused says why
    let before = std::fs::read(&archive).unwrap();
    let cds: Vec<&str> = gff.lines().find(|l| l.contains("\tCDS\t") && l.contains("\t+\t")).unwrap().split('\t').collect();
    let moved = gff.replacen(&format!("\t{}\t{}\t", cds[3], cds[4]), &format!("\t{}\t{}\t", cds[3], cds[4].parse::<u64>().unwrap() - 3), 1);
    std::fs::write(p("moved.gff"), moved).unwrap();
    std::fs::write(p("moved.tsv"), format!("{acc}\t{}\n", p("moved.gff"))).unwrap();
    let err = String::from_utf8(gcompress(&["genes", "add", &archive, "prodigal", &p("moved.tsv"), "--replace", "--refused", &p("refused.tsv"), "-q"]).stderr).unwrap();
    assert!(err.contains(acc) && err.contains("nothing was written"), "{err}");
    assert!(std::fs::read_to_string(p("refused.tsv")).unwrap().contains(acc));
    assert_eq!(std::fs::read(&archive).unwrap(), before);
    // skipped, the genome keeps its old genes; a run with nothing left to store writes nothing
    let err = String::from_utf8(gcompress(&["genes", "add", &archive, "prodigal", &p("moved.tsv"), "--replace", "--skip-refused", "-q"]).stderr).unwrap();
    assert!(err.contains("nothing was written"), "{err}");
    assert_eq!(std::fs::read(&archive).unwrap(), before);
    // two copies of the genome, one with genes that do not fit: the other is stored
    let two = p("two.gcz");
    std::fs::write(p("two_genomes.tsv"), format!("{acc}\t{}\t{}\nGCF_900000002.1\t{}\t{}\n", file("fna"), TAXA[0], file("fna"), TAXA[0])).unwrap();
    ok(&["build", "-g", &p("two_genomes.tsv"), "-o", &two, "-q"]);
    std::fs::write(p("two.tsv"), format!("{acc}\t{}\nGCF_900000002.1\t{}\n", p("moved.gff"), file("gff"))).unwrap();
    fails(&["genes", "add", &two, "prodigal", &p("two.tsv"), "-q"], "nothing was written");
    let err = String::from_utf8(gcompress(&["genes", "add", &two, "prodigal", &p("two.tsv"), "--skip-refused", "--refused", &p("refused2.tsv")]).stderr).unwrap();
    assert!(err.contains(&format!("Skipped 1 genome with refused genes: {acc}")), "{err}");
    assert!(std::fs::read_to_string(p("refused2.tsv")).unwrap().contains(acc));
    // the list of one run does not stand for the next, which refuses nothing
    std::fs::write(p("good.tsv"), format!("GCF_900000002.1\t{}\n", file("gff"))).unwrap();
    ok(&["genes", "add", &two, "prodigal", &p("good.tsv"), "--replace", "--refused", &p("refused2.tsv"), "-q"]);
    assert_eq!(std::fs::read_to_string(p("refused2.tsv")).unwrap(), "accession\treason\n");
    assert_eq!(text_of(&["list", &two, "--columns", "accession,genes", "--no-header"]), format!("{acc}\t\nGCF_900000002.1\t{n_genes}\n"));
    ok(&["verify", &two, "-q"]);
    // replaced from the GFF alone, the set keeps its scores
    std::fs::write(p("gff.tsv"), format!("{acc}\t{}\n", file("gff"))).unwrap();
    ok(&["genes", "add", &archive, "prodigal", &p("gff.tsv"), "--replace", "-q"]);
    ok(&["extract", &archive, "--all", "--files", "gff", "-c", "-q"]);
    // dropped, the genome has no genes, and an extract of them skips it or, asked to, fails
    ok(&["genes", "drop", &archive, "prodigal", "-q"]);
    assert!(!text_of(&["info", &archive]).contains("prodigal:"));
    fails(&["extract", &archive, "--all", "--files", "gff", "-c", "--require-genes", "-q"], "gene");
}

/// Review E4: the input files are checked while the packs are encoded. A missing file and a
/// file gCompress does not read stop `build` and `append`, the error lists both, and nothing is
/// written: no archive, no temporary file, the archive appended to unchanged.
#[test]
fn unreadable_inputs_stop_build_and_append() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    write_genomes(d, 0..12, "genomes.tsv");
    // genome 3 is missing, genome 8 is bzip2
    std::fs::remove_file(p("GCF_000000003.1.fna")).unwrap();
    std::fs::write(p("GCF_000000008.1.fna"), b"BZh91AY&SY not really bzip2").unwrap();
    let archive = p("a.gcz");
    let out = gcompress(&["build", "-g", &p("genomes.tsv"), "-o", &archive, "--min-pack-bases", "50000", "-t", "2"]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success() && err.contains("2 input file(s) cannot be read"), "{err}");
    assert!(err.contains("GCF_000000003.1") && err.contains("GCF_000000008.1: ") && err.contains("bzip2-compressed"), "{err}");
    assert!(!Path::new(&archive).exists() && !Path::new(&p("a.gcz.tmp")).exists());
    // the same files appended to an archive of the others
    let table = std::fs::read_to_string(p("genomes.tsv")).unwrap();
    let (good, bad): (Vec<&str>, Vec<&str>) = table.lines().partition(|l| !l.starts_with("GCF_000000003.1") && !l.starts_with("GCF_000000008.1"));
    std::fs::write(p("good.tsv"), good[..6].join("\n") + "\n").unwrap();
    ok(&["build", "-g", &p("good.tsv"), "-o", &archive, "-q"]);
    let before = std::fs::read(&archive).unwrap();
    std::fs::write(p("more.tsv"), [&good[6..], &bad[..]].concat().join("\n") + "\n").unwrap();
    fails(&["append", &archive, "-g", &p("more.tsv"), "-q"], "2 input file(s) cannot be read");
    assert_eq!(std::fs::read(&archive).unwrap(), before);
    // a dry run checks them too, before planning
    fails(&["append", &archive, "-g", &p("more.tsv"), "--dry-run", "-q"], "2 input file(s) cannot be read");
}

/// Review E10: `accession = x` is answered from an index, in `genomes` (all of it, or the
/// genomes of `--taxon`) and in a stored table, and gives what a scan gives: under another
/// collation, with `IN`, with a number or NULL, in a join; and a table's rows are stored in
/// catalogue order.
#[test]
fn sql_accession_index_and_table_order() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let genomes = write_genomes(d, 0..9, "genomes.tsv");
    let archive = p("a.gcz");
    ok(&["build", "-g", &p("genomes.tsv"), "-o", &archive, "-q"]);
    // the table in reverse order, with a row for a genome the archive does not have
    let mut table = String::from("accession\tscore\n");
    for (i, acc) in genomes.keys().enumerate().rev() {
        table += &format!("{acc}\t{i}\n");
    }
    table += "GCF_999999999.1\t99\n";
    std::fs::write(p("t.tsv"), table).unwrap();
    ok(&["table", "add", &archive, "t", &p("t.tsv"), "-q"]);
    let catalogue: Vec<String> = text_of(&["list", &archive, "--columns", "accession", "--no-header"]).lines().map(String::from).collect();
    let exported: Vec<String> = text_of(&["table", "export", &archive, "t"]).lines().skip(1).map(|l| l.split('\t').next().unwrap().to_string()).collect();
    assert_eq!(exported, catalogue, "rows in catalogue order");
    let acc = &catalogue[4];
    let q = |sql: &str| text_of(&["sql", &archive, sql]);
    assert_eq!(q(&format!("SELECT accession FROM genomes WHERE accession = '{acc}'")), format!("accession\n{acc}\n"));
    assert_eq!(q(&format!("SELECT accession FROM genomes WHERE accession = '{}' COLLATE NOCASE", acc.to_lowercase())), format!("accession\n{acc}\n"));
    assert_eq!(q(&format!("SELECT accession FROM genomes WHERE accession = 'RS_{acc}'")), "accession\n");
    assert_eq!(q("SELECT count(*) FROM genomes WHERE accession = 5 OR accession = NULL"), "count(*)\n0\n");
    assert_eq!(q(&format!("SELECT count(*) FROM genomes WHERE accession IN ('{acc}', '{}', 'nope')", catalogue[0])), "count(*)\n2\n");
    assert_eq!(q(&format!("SELECT score FROM t WHERE accession = '{acc}'")), q(&format!("SELECT score FROM t WHERE accession || '' = '{acc}'")));
    let joined = q("SELECT g.accession, t.score, g.bases FROM genomes g JOIN t ON t.accession = g.accession ORDER BY 1");
    let scanned = q("SELECT g.accession, t.score, g.bases FROM genomes g JOIN t ON t.accession || '' = g.accession || '' ORDER BY 1");
    assert_eq!(joined, scanned);
    assert_eq!(joined.lines().count(), 10);
    // SELECT * gives every column of the view, preloaded
    let star = q(&format!("SELECT * FROM genomes WHERE accession = '{acc}'"));
    assert!(star.lines().next().unwrap().ends_with("\tscore") && star.lines().count() == 2, "{star}");
    // the genomes of a taxon: the index of that selection
    let in_taxon = text_of(&["list", &archive, "--taxon", "s__G1 alpha", "--where", &format!("accession = '{acc}'"), "--columns", "accession", "--no-header"]);
    let alpha = text_of(&["list", &archive, "--taxon", "s__G1 alpha", "--columns", "accession", "--no-header"]);
    assert_eq!(in_taxon, if alpha.lines().any(|l| l == acc) { format!("{acc}\n") } else { String::new() });
    let other = alpha.lines().next().unwrap();
    assert_eq!(text_of(&["list", &archive, "--taxon", "s__G1 alpha", "--where", &format!("accession = '{other}'"), "--columns", "accession", "--no-header"]), format!("{other}\n"));
}

/// Review U11: a query's temporary storage is held within the memory budget, and `--timeout`
/// stops a query that runs on.
#[test]
fn sql_time_and_memory_limits() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    write_genomes(d, 0..3, "genomes.tsv");
    let archive = p("a.gcz");
    ok(&["build", "-g", &p("genomes.tsv"), "-o", &archive, "-q"]);
    let endless = "WITH RECURSIVE c(x) AS (SELECT 1 UNION ALL SELECT x+1 FROM c) SELECT count(*) FROM c";
    let t = std::time::Instant::now();
    fails(&["sql", &archive, endless, "--timeout", "0.5"], "time limit of 0.5 s");
    assert!(t.elapsed().as_secs() < 30);
    let big = "SELECT count(*) FROM (SELECT DISTINCT x FROM (WITH RECURSIVE c(x) AS (SELECT 1 UNION ALL SELECT x+1 FROM c LIMIT 1000000) SELECT printf('%040d', x) AS x FROM c))";
    fails(&["--max-memory", "20M", "sql", &archive, big], "more memory than the budget of 20 MB");
    assert_eq!(text_of(&["--max-memory", "0", "sql", &archive, big]), "count(*)\n1000000\n");
    fails(&["sql", &archive, "SELECT 1", "--timeout", "0"], "greater than 0");
}

/// Review U1 and U8: `build --keep-going` leaves out a missing, a bzip2 and a truncated gzip
/// input, in packs of their own and in a pooled pack, writes the rest and a genome table of
/// those left out, which `append` then takes; `build --dry-run` reports every problem a build
/// would meet before writing, and writes nothing.
#[test]
fn keep_going_and_a_dry_run_that_checks() {
    use std::io::Write as _;
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let expected = write_genomes(d, 0..12, "genomes.tsv");
    std::fs::remove_file(p("GCF_000000003.1.fna")).unwrap();
    std::fs::write(p("GCF_000000008.1.fna"), b"BZh91AY&SY not really bzip2").unwrap();
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(6));
    gz.write_all(&expected["GCF_000000010.1"]).unwrap();
    let gz = gz.finish().unwrap();
    std::fs::write(p("GCF_000000010.1.fna"), &gz[..gz.len() / 2]).unwrap();
    let err = |o: &Output| String::from_utf8_lossy(&o.stderr).into_owned();

    // the dry run: every problem, the plan, nothing written
    let dry = gcompress(&["build", "-g", &p("genomes.tsv"), "-o", &p("missing_dir/a.gcz"), "--table", &format!("meta={}", p("no_table.tsv")), "--dry-run"]);
    let e = err(&dry);
    assert!(!dry.status.success() && e.contains("the dry run found 3 problems"), "{e}");
    assert!(e.contains("output: cannot write") && e.contains("tables and genes:") && e.contains("input files: 2 input file(s) cannot be read"), "{e}");
    assert!(!String::from_utf8_lossy(&dry.stdout).is_empty(), "the plan is printed");
    assert!(!d.join("missing_dir").exists());
    // (a truncated gzip is found only when it is read)
    assert!(!e.contains("GCF_000000010.1"), "{e}");

    for (name, pack_args) in [("own.gcz", vec!["--min-pack-bases", "1", "--max-pack-bases", "1"]), ("pooled.gcz", vec![])] {
        let archive = p(name);
        let g = p("genomes.tsv");
        let mut args = vec!["build", "-g", &g, "-o", &archive, "--keep-going", "-t", "3"];
        args.extend(pack_args.iter().copied());
        let out = gcompress(&args);
        let e = err(&out);
        assert!(out.status.code() == Some(1) && e.contains("3 genomes could not be read and were left out") && e.contains(".failed.tsv"), "{e}");
        let listed = text_of(&["list", &archive]);
        assert_eq!(listed.lines().count(), 9, "{listed}");
        assert!(!listed.contains("GCF_000000003.1") && !listed.contains("GCF_000000008.1") && !listed.contains("GCF_000000010.1"));
        ok(&["verify", &archive, "-q"]);
        let failed = std::fs::read_to_string(format!("{archive}.failed.tsv")).unwrap();
        assert_eq!(failed.lines().map(|l| l.split('\t').next().unwrap()).collect::<Vec<_>>(), ["GCF_000000003.1", "GCF_000000008.1", "GCF_000000010.1"]);
        // fixed, they are appended from that list
        for acc in ["GCF_000000003.1", "GCF_000000008.1", "GCF_000000010.1"] {
            std::fs::write(p(&format!("{acc}.fna")), &expected[acc]).unwrap();
        }
        ok(&["append", &archive, "-g", &format!("{archive}.failed.tsv"), "-q"]);
        assert_eq!(text_of(&["list", &archive]).lines().count(), 12);
        ok(&["verify", &archive, "-q"]);
        for (acc, data) in &expected {
            assert_eq!(&ok(&["extract", &archive, "--genome", acc, "-c", "-q"]), data, "{acc}");
        }
        // broken again for the next round
        std::fs::remove_file(p("GCF_000000003.1.fna")).unwrap();
        std::fs::write(p("GCF_000000008.1.fna"), b"BZh91AY&SY not really bzip2").unwrap();
        std::fs::write(p("GCF_000000010.1.fna"), &gz[..gz.len() / 2]).unwrap();
    }
    fails(&["build", "-g", &p("genomes.tsv"), "-o", &p("x.gcz"), "--keep-going", "--dry-run"], "--keep-going applies to a build that writes");
}

/// `--pieces` of `build` and `append`: archives that read like any other, with every number of
/// threads, and that say how they were made.
#[test]
fn packs_in_pieces() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let expected = write_genomes(d, 0..60, "genomes.tsv");
    let table: Vec<String> = std::fs::read_to_string(p("genomes.tsv")).unwrap().lines().map(String::from).collect();
    std::fs::write(d.join("half.tsv"), table[..48].join("\n")).unwrap();
    let sizes = ["--min-pack-bases", "100000", "--max-pack-bases", "400000"];
    let build = |table: &str, archive: &str, more: &[&str]| gcompress(&[&["build", "-g", &p(table), "-o", &p(archive), "-q", "--verify"][..], &sizes, more].concat());
    let check = |archive: &str| {
        for threads in ["1", "2", "8"] {
            ok(&["-t", threads, "verify", &p(archive), "-q"]);
        }
        let all = untar(&ok(&["extract", &p(archive), "--all", "--tar", "-q"]));
        assert_eq!(all.len(), 60);
        for (name, data) in &all {
            assert_eq!(&expected[name.trim_end_matches(".fna")], data, "{name}");
        }
        for i in [0, 17, 59] {
            let acc = format!("GCF_{i:09}.1");
            assert_eq!(ok(&["extract", &p(archive), "--genome", &acc, "-c", "-q"]), expected[&acc]);
        }
    };
    for (archive, more) in [("a.gcz", &["--pieces", "10000"][..]), ("b.gcz", &["--pieces"]), ("c.gcz", &["--pieces=15000", "--shared-reference", "120000"])] {
        let o = build("genomes.tsv", archive, more);
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        check(archive);
    }
    let info = |archive: &str| text_of(&["info", &p(archive)]);
    assert!(info("a.gcz").contains("pieces=10000 ") && info("b.gcz").contains("pieces=600000 "), "{}", info("a.gcz"));
    // the same genomes, a little larger
    assert!(build("genomes.tsv", "plain.gcz", &[]).status.success() && !info("plain.gcz").contains("pieces="));
    let size = |archive: &str| std::fs::metadata(p(archive)).unwrap().len();
    assert!(size("a.gcz") > size("plain.gcz") && size("a.gcz") < size("plain.gcz") * 5 / 4, "{} {}", size("a.gcz"), size("plain.gcz"));

    assert!(build("half.tsv", "grown.gcz", &[]).status.success());
    ok(&["append", &p("grown.gcz"), "-g", &p("genomes.tsv"), "--pieces", "10000", "-q"]);
    assert!(info("grown.gcz").contains("pieces=10000 "));
    check("grown.gcz");

    fails(&["build", "-g", &p("genomes.tsv"), "-o", &p("x.gcz"), "--pieces", "--seq-codec", "zstd"], "--pieces needs the gseq codec");
    assert!(!build("genomes.tsv", "x.gcz", &["--pieces", "--anchors", "2"]).status.success());
    assert!(!build("genomes.tsv", "x.gcz", &["--pieces", "9999"]).status.success());
}

/// `build --shared-reference`: a taxonomy larger than one pack gets a reference pack that its other
/// packs copy from. The archive is smaller and reads, verifies, appends and copies like any other;
/// inputs that cannot be read are reported or left out in both kinds of pack.
#[test]
fn a_shared_reference_pack() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let err = |o: &Output| String::from_utf8_lossy(&o.stderr).into_owned();
    // 20 genomes of 40 kb of each of three species, each species related to the others
    let expected = write_genomes(d, 0..60, "genomes.tsv");
    let acc = |i: usize| format!("GCF_{i:09}.1");
    std::fs::write(d.join("reps.txt"), format!("{}\n{}\n", acc(30), acc(31))).unwrap();
    let packs_of = |archive: &str| -> Vec<Vec<String>> { text_of(&["stats", "--packs", archive]).lines().skip(1).map(|l| l.split('\t').map(String::from).collect()).collect() };
    let table: Vec<String> = std::fs::read_to_string(p("genomes.tsv")).unwrap().lines().map(String::from).collect();
    std::fs::write(d.join("half.tsv"), table[..48].join("\n")).unwrap();
    let sizes = ["--min-pack-bases", "100000", "--max-pack-bases", "200000"];
    let build = |table: &str, archive: &str, more: &[&str]| gcompress(&[&["build", "-g", &p(table), "-o", archive][..], &sizes, more].concat());

    let (plain, shared) = (p("plain.gcz"), p("shared.gcz"));
    assert!(build("genomes.tsv", &plain, &["-q"]).status.success());
    let args = ["--shared-reference", "120000", "--representatives", &p("reps.txt"), "--verify"];
    // the plan names the pack each copies from
    let dry = build("genomes.tsv", &shared, &[&args[..4], &["--dry-run"]].concat());
    assert!(dry.status.success(), "{}", err(&dry));
    let plan = String::from_utf8(dry.stdout).unwrap();
    let planned: Vec<&str> = plan.lines().map(|l| l.rsplit('\t').next().unwrap()).collect();
    let o = build("genomes.tsv", &shared, &args);
    assert!(o.status.success() && err(&o).contains("12 packs copy from 3 shared reference packs"), "{}", err(&o));
    let packs = packs_of(&shared);
    assert_eq!(packs.iter().map(|r| &r[4][..]).collect::<Vec<_>>(), planned);
    assert_eq!(planned[..3], ["-"; 3]);
    assert!(planned.len() == 15 && planned[3..].iter().all(|r| ["0", "1", "2"].contains(r)), "{planned:?}");
    assert!(std::fs::metadata(&shared).unwrap().len() < std::fs::metadata(&plain).unwrap().len());
    assert!(text_of(&["info", &shared]).contains("shared_reference=120000"));
    // the representatives are the first genomes of their reference packs
    let at = text_of(&["list", &shared, "--representatives", "--columns", "pack,index", "--no-header"]);
    assert!(at.lines().all(|l| ["0\t0", "1\t0", "2\t0"].contains(&l)) && at.lines().count() == 2, "{at}");

    let check = |archive: &str, n: usize| {
        ok(&["verify", archive, "-q"]);
        let all = untar(&ok(&["extract", archive, "--all", "--tar", "-q"]));
        assert_eq!(all.len(), n);
        for (name, data) in &all {
            assert_eq!(&expected[name.trim_end_matches(".fna")], data, "{name}");
        }
    };
    check(&shared, 60);
    for i in [0, 17, 30, 59] {
        assert_eq!(ok(&["extract", &shared, "--genome", &acc(i), "-c", "-q"]), expected[&acc(i)]);
    }
    // a part of it takes the reference pack along
    ok(&["subset", &shared, "--genome", &acc(59), "-o", &p("one.gcz"), "-q"]);
    assert_eq!(ok(&["extract", &p("one.gcz"), "--genome", &acc(59), "-c", "-q"]), expected[&acc(59)]);

    // genomes appended later copy from the shared reference pack of their species
    let grown = p("grown.gcz");
    assert!(build("half.tsv", &grown, &["--shared-reference", "120000", "-q"]).status.success());
    let before = packs_of(&grown).len();
    ok(&["append", &grown, "-g", &p("genomes.tsv"), "-q"]);
    let packs = packs_of(&grown);
    assert!(packs.len() > before && packs[before..].iter().all(|r| ["0", "1", "2"].contains(&&r[4][..])), "{packs:?}");
    check(&grown, 60);

    // nothing to share: said, and the archive is the usual one
    let o = gcompress(&["build", "-g", &p("genomes.tsv"), "-o", &p("small.gcz"), "--shared-reference"]);
    assert!(o.status.success() && err(&o).contains("--shared-reference changes nothing"), "{}", err(&o));
    assert!(packs_of(&p("small.gcz")).iter().all(|r| r[4] == "-"));
    fails(&["build", "-g", &p("genomes.tsv"), "-o", &p("x.gcz"), "--shared-reference", "--seq-codec", "zstd"], "needs the gseq codec");
    assert!(!build("genomes.tsv", &p("x.gcz"), &["--shared-reference", "--anchors", "2"]).status.success());
    assert!(!build("genomes.tsv", &p("x.gcz"), &["--shared-reference", "2000000001"]).status.success());

    // every genome of one reference pack, one of another, and one that copies cannot be read
    let members = |pack: &str| -> Vec<String> { text_of(&["list", &shared, "--columns", "pack,accession", "--no-header"]).lines().filter_map(|l| l.split_once('\t')).filter(|l| l.0 == pack).map(|l| l.1.to_string()).collect() };
    let mut bad = members("0");
    bad.push(members("1")[1].clone());
    bad.push(members("14")[0].clone());
    bad.sort();
    for a in &bad {
        std::fs::remove_file(p(&format!("{a}.fna"))).unwrap();
    }
    let o = build("genomes.tsv", &p("x.gcz"), &args);
    assert!(!o.status.success() && err(&o).contains(&format!("{} input file(s) cannot be read", bad.len())), "{}", err(&o));
    assert!(!d.join("x.gcz").exists());
    let left = p("left.gcz");
    let o = build("genomes.tsv", &left, &[&args[..], &["--keep-going"]].concat());
    assert_eq!(o.status.code(), Some(1), "{}", err(&o));
    let failed: Vec<String> = std::fs::read_to_string(format!("{left}.failed.tsv")).unwrap().lines().map(|l| l.split('\t').next().unwrap().to_string()).collect();
    assert_eq!(failed, bad);
    // the reference packs are made of genomes that can be read
    let packs = packs_of(&left);
    assert!(packs[..3].iter().all(|r| r[4] == "-") && packs[3..].iter().all(|r| ["0", "1", "2"].contains(&&r[4][..])), "{packs:?}");
    check(&left, 60 - bad.len());
}

/// Review E6: an in-place change leaves no side file when it finishes; one left by a change
/// that was killed names the footer in use, and a wrong one is not trusted.
#[test]
fn the_side_file_of_an_unfinished_change() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    write_genomes(d, 0..6, "genomes.tsv");
    let archive = p("a.gcz");
    ok(&["build", "-g", &p("genomes.tsv"), "-o", &archive, "-q"]);
    std::fs::write(p("t.tsv"), "accession\tx\nGCF_000000001.1\t1\n").unwrap();
    ok(&["table", "add", &archive, "t", &p("t.tsv"), "-q"]);
    let mark = format!("{archive}.appending");
    assert!(!Path::new(&mark).exists());
    let end = std::fs::metadata(&archive).unwrap().len();
    let listed = text_of(&["list", &archive]);
    // a killed append: bytes after the footer, among them something that looks like a footer
    let mut tail = vec![7u8; 3 << 20];
    tail[1000..1008].copy_from_slice(b"GCZFOOT1");
    let mut f = std::fs::OpenOptions::new().append(true).open(&archive).unwrap();
    std::io::Write::write_all(&mut f, &tail).unwrap();
    drop(f);
    for content in [format!("{end}\n"), "12345\n".to_string(), "nonsense".to_string()] {
        std::fs::write(&mark, &content).unwrap();
        let out = gcompress(&["list", &archive]);
        assert!(out.status.success() && String::from_utf8_lossy(&out.stdout) == listed, "{content}");
        assert!(String::from_utf8_lossy(&out.stderr).contains(&format!("ignoring {} bytes", 3 << 20)), "{content}");
    }
    let rep = gcompress(&["repair", &archive]);
    assert!(rep.status.success() && String::from_utf8_lossy(&rep.stderr).contains("removed"), "{}", String::from_utf8_lossy(&rep.stderr));
    assert!(!Path::new(&mark).exists());
    assert_eq!(std::fs::metadata(&archive).unwrap().len(), end);
}

/// Third review, B53: a tar stream ends properly whatever its length. The end can take up to a
/// record and a block, which one length in twenty needs.
#[test]
fn tar_streams_of_every_length() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let mut seed = 7u64;
    let mut table = String::new();
    let mut expected = BTreeMap::new();
    for i in 0..20 {
        let acc = format!("GCF_{i:09}.1");
        let mut data = b">c\n".to_vec();
        data.extend(random_seq(512 * i + 100, &mut seed));
        data.push(b'\n');
        std::fs::write(p(&format!("{acc}.fna")), &data).unwrap();
        table += &format!("{acc}\t{}\t{}\n", p(&format!("{acc}.fna")), TAXA[0]);
        expected.insert(format!("{acc}.fna"), data);
    }
    std::fs::write(p("g.tsv"), table).unwrap();
    ok(&["build", "-g", &p("g.tsv"), "-o", &p("a.gcz"), "-q"]);
    for (name, data) in &expected {
        let t = ok(&["extract", &p("a.gcz"), "--genome", name.trim_end_matches(".fna"), "--tar", "-q"]);
        assert!(t.len().is_multiple_of(10240) && t.ends_with(&[0; 1024]), "{name}: {}", t.len());
        assert_eq!(&untar(&t)[name], data, "{name}");
    }
}

/// Third review, B49: an old side file never makes a change or `repair` cut off committed
/// genomes, whichever name the archive is reached by, and one that cannot be replaced stops the
/// change.
#[test]
fn a_stale_side_file_loses_nothing() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    write_genomes(d, 0..6, "old.tsv");
    write_genomes(d, 0..12, "all.tsv");
    let (real, link) = (p("real.gcz"), p("link.gcz"));
    ok(&["build", "-g", &p("old.tsv"), "-o", &real, "-q"]);
    std::os::unix::fs::symlink("real.gcz", &link).unwrap();
    let old_end = std::fs::metadata(&real).unwrap().len();
    ok(&["append", &link, "-g", &p("all.tsv"), "-q"]);
    let committed = std::fs::read(&real).unwrap();
    std::fs::write(p("t.tsv"), "accession\tx\nGCF_000000001.1\t1\n").unwrap();
    for name in [&real, &link] {
        for change in [vec!["repair", name], vec!["table", "add", name, "t", &p("t.tsv"), "-q"]] {
            // an append before the last one was killed, and so was one after it
            let mut damaged = committed.clone();
            damaged.extend_from_slice(&[7; 5000]);
            std::fs::write(&real, &damaged).unwrap();
            for mark in [&real, &link] {
                std::fs::write(format!("{mark}.appending"), format!("{old_end}\n")).unwrap();
            }
            ok(&change);
            assert_eq!(text_of(&["list", name, "-q"]).lines().count(), 12, "{change:?}");
            ok(&["verify", name, "-q"]);
        }
    }
    // a side file that can be neither replaced nor removed (here: a directory of its name)
    let mark = format!("{real}.appending");
    let _ = std::fs::remove_file(&mark);
    std::fs::create_dir(&mark).unwrap();
    std::fs::write(&real, &committed).unwrap();
    fails(&["table", "add", &real, "t", &p("t.tsv"), "-q"], "neither replaced nor removed");
    assert!(std::fs::read(&real).unwrap() == committed);
}

/// Third review, B52 and B67: tables and genes of genomes that were left out, or restored.
#[test]
fn left_out_and_restored_genomes_with_tables_and_genes() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let genomes = write_genomes(d, 0..6, "g.tsv");
    let mut meta = String::from("accession\tx\n");
    genomes.keys().enumerate().for_each(|(i, a)| meta += &format!("{a}\t{i}\n"));
    std::fs::write(p("m.tsv"), &meta).unwrap();
    std::fs::rename(p("GCF_000000003.1.fna"), p("away")).unwrap();
    let kept = p("kept.gcz");
    let out = gcompress(&["build", "-g", &p("g.tsv"), "-o", &kept, "--keep-going", "--table", &format!("m={}", p("m.tsv")), "-q"]);
    assert_eq!(out.status.code(), Some(1));
    ok(&["verify", &kept, "-q"]);
    assert_eq!(text_of(&["sql", &kept, "SELECT count(*), sum(x) FROM m", "--no-header", "-q"]).trim(), "5\t12");
    // the list of an earlier build goes once nothing is left out
    std::fs::rename(p("away"), p("GCF_000000003.1.fna")).unwrap();
    assert!(d.join("kept.gcz.failed.tsv").exists());
    ok(&["build", "-g", &p("g.tsv"), "-o", &kept, "--keep-going", "--force", "-q"]);
    assert!(!d.join("kept.gcz.failed.tsv").exists());

    let archive = p("a.gcz");
    ok(&["build", "-g", &p("g.tsv"), "-o", &archive, "-q"]);
    // Prodigal-like genes are long to write by hand: take the genome that has them
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/genes_input");
    let acc = "GCF_037287565.1";
    let file = |ext: &str| input.join(format!("{acc}.{ext}.gz")).to_str().unwrap().to_string();
    let (one, two) = (acc.to_string(), "GCF_037287566.1");
    std::fs::write(p("one.tsv"), format!("{one}\t{}\t{}\n", file("fna"), TAXA[0])).unwrap();
    std::fs::write(p("two.tsv"), format!("{one}\t{0}\t{1}\n{two}\t{0}\t{1}\n", file("fna"), TAXA[0])).unwrap();
    std::fs::write(p("genes1.tsv"), format!("{one}\t{}\n", file("gff"))).unwrap();
    std::fs::write(p("genes2.tsv"), format!("{one}\t{0}\n{two}\t{0}\n", file("gff"))).unwrap();
    ok(&["append", &archive, "-g", &p("one.tsv"), "--genes", &format!("prodigal={}", p("genes1.tsv")), "-q"]);
    std::fs::write(p("remove"), &one).unwrap();
    ok(&["append", &archive, "--remove", &p("remove"), "-q"]);
    ok(&["append", &archive, "-g", &p("two.tsv"), "--genes", &format!("prodigal={}", p("genes2.tsv")), "-q"]);
    let n = text_of(&["list", &archive, "--genome", &one, "--genome", two, "--columns", "genes", "--no-header", "-q"]);
    let n: Vec<&str> = n.lines().collect();
    assert!(n.len() == 2 && n[0] == n[1] && n[0].parse::<u32>().unwrap() > 0, "{n:?}");
}

/// Third review, B55, B72 and U18: a list from a pipe is read once, an empty selection is an
/// error, a header row is not an accession, and `list` prints what it found.
#[test]
fn lists_from_pipes_and_tables() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    write_genomes(d, 0..6, "g.tsv");
    let archive = p("a.gcz");
    ok(&["build", "-g", &p("g.tsv"), "-o", &archive, "-q"]);
    let piped = |args: &[&str], text: &str| {
        let mut c = Command::new(env!("CARGO_BIN_EXE_gcompress")).args(args).stdin(std::process::Stdio::piped()).stdout(std::process::Stdio::piped()).stderr(std::process::Stdio::piped()).spawn().unwrap();
        std::io::Write::write_all(&mut c.stdin.take().unwrap(), text.as_bytes()).unwrap();
        c.wait_with_output().unwrap()
    };
    let two = "GCF_000000001.1\nGCF_000000004.1\n";
    for list in ["-", "/dev/stdin"] {
        let out = piped(&["list", &archive, "--list", list, "-q"], two);
        assert!(out.status.success() && out.stdout == two.as_bytes(), "{list}: {}", String::from_utf8_lossy(&out.stderr));
        let out = piped(&["extract", &archive, "--regions", list, "-q"], "GCF_000000001.1:ctg1:1-10\n");
        assert!(out.status.success() && out.stdout.starts_with(b">"), "{list}: {}", String::from_utf8_lossy(&out.stderr));
        assert!(!piped(&["list", &archive, "--list", list, "-q"], "").status.success());
    }
    fails(&["extract", &archive, "--genome", "", "--null", "-q"], "the accession is empty");
    std::fs::write(p("long.tsv"), ok(&["list", &archive, "--long", "-q"])).unwrap();
    assert_eq!(text_of(&["list", &archive, "--list", &p("long.tsv"), "-q"]).lines().count(), 6);
    let out = gcompress(&["list", &archive, "--genome", "GCF_000000002.1", "--genome", "GCF_999999999.1", "-q"]);
    assert!(out.status.code() == Some(1) && out.stdout == b"GCF_000000002.1\n");
    let out = gcompress(&["list", &archive, "--genome", "GCF_999999999.1", "--long", "-q"]);
    assert!(out.status.code() == Some(1) && out.stdout.is_empty());
}

/// Third review, B50, B56, B57, B61, B66 and B71: tables.
#[test]
fn tables_third_review() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let genomes = write_genomes(d, 0..6, "g.tsv");
    let archive = p("a.gcz");
    ok(&["build", "-g", &p("g.tsv"), "-o", &archive, "-q"]);
    let long = "x".repeat(1_200_000);
    let mut t = String::from("accession\tcompp\trowid\tphone\tnote\n");
    for (i, a) in genomes.keys().enumerate() {
        t += &format!("{a}\t{}\t{}\t+4512345{i}\t{}\n", 90 + i, 6 - i, if i == 2 { &long } else { "short" });
    }
    std::fs::write(p("m.tsv"), &t).unwrap();
    ok(&["table", "add", &archive, "m", &p("m.tsv"), "-q"]);
    // B50: an output that is an input, by any name
    let before = std::fs::read(&archive).unwrap();
    std::os::unix::fs::symlink(&archive, p("link")).unwrap();
    for out in [&archive, &p("link")] {
        fails(&["table", "export", &archive, "m", "-o", out, "-q"], "is the archive itself");
    }
    assert!(std::fs::read(&archive).unwrap() == before);
    let table = std::fs::read(p("g.tsv")).unwrap();
    fails(&["order", "-g", &p("g.tsv"), "-o", &p("g.tsv"), "-q"], "the output is an input too");
    assert!(std::fs::read(p("g.tsv")).unwrap() == table);
    // the table comes back as it was (its rows in the archive's order), the plus signs too
    let sorted = |t: &str| t.lines().map(String::from).collect::<std::collections::BTreeSet<_>>();
    assert!(sorted(&text_of(&["table", "export", &archive, "m", "-q"])) == sorted(&t));
    // B56: a misspelt column is an error in double quotes too
    let where_ = |w: &str| text_of(&["list", &archive, "--where", w, "-q"]).lines().count();
    assert_eq!(where_("\"compp\" >= 95"), 1);
    fails(&["list", &archive, "--where", "\"comp\" >= 95", "-q"], "did you mean compp?");
    // B61: a column named rowid is only a column
    assert_eq!(text_of(&["list", &archive, "--where", "compp = 90", "-q"]), "GCF_000000000.1\n");
    // B71: a long value also fits a table of one row
    ok(&["subset", &archive, "--genome", "GCF_000000002.1", "-o", &p("s.gcz"), "-q"]);
    ok(&["verify", &p("s.gcz"), "-q"]);
    // B57: --merge keeps the values of columns the new file lacks
    std::fs::write(p("z.tsv"), "accession\tz\tcompp\nGCF_000000001.1\t5\t10\n").unwrap();
    ok(&["table", "add", &archive, "m", &p("z.tsv"), "--merge", "-q"]);
    assert_eq!(text_of(&["sql", &archive, "SELECT compp, z, phone, note FROM m WHERE accession = 'GCF_000000001.1'", "--no-header", "-q"]), "10\t5\t+45123451\tshort\n");
    assert_eq!(text_of(&["sql", &archive, "SELECT count(z), count(compp), count(phone) FROM m", "--no-header", "-q"]), "1\t6\t6\n");
    // B66: an open quote is reported by its record, without splitting it again at every line
    let mut csv = String::from("accession,a\nx,1\ny,\"open\n");
    (0..100_000).for_each(|i| csv += &format!("GCF_{i:09}.1,2\n"));
    std::fs::write(p("bad.csv"), csv).unwrap();
    fails(&["table", "add", &archive, "c", &p("bad.csv"), "-q"], "the record of line 3: a quoted field is not closed");
}

/// Third review, B65 and E14: a zstd file that starts with a skippable frame (pzstd), and gzip
/// output, which any gzip reader takes.
#[test]
fn pzstd_input_and_gzip_output() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let genomes = write_genomes(d, 0..3, "g.tsv");
    let first = &genomes["GCF_000000000.1"];
    let mut z = vec![0x50, 0x2a, 0x4d, 0x18, 4, 0, 0, 0, 0, 0, 0, 0];
    z.extend(zstd::bulk::compress(first, 3).unwrap());
    std::fs::write(p("GCF_000000000.1.fna"), z).unwrap();
    // many short contigs: left to zlib
    let many: Vec<u8> = first.chunks(500).filter(|c| !c.contains(&b'>')).flat_map(|c| [b">a contig with a long name\n", c, b"\n"].concat()).collect();
    std::fs::write(p("GCF_000000001.1.fna"), &many).unwrap();
    let archive = p("a.gcz");
    ok(&["build", "-g", &p("g.tsv"), "-o", &archive, "-q"]);
    let out = p("out");
    ok(&["extract", &archive, "--all", "--gzip", "6", "-O", &out, "-q"]);
    let read = |n: usize| gunzip(Path::new(&format!("{out}/GCF_{n:09}.1.fna.gz")));
    assert!(&read(0) == first && read(1) == many && read(2) == genomes["GCF_000000002.1"]);
    for acc in genomes.keys() {
        let mut text = Vec::new();
        flate2::read::MultiGzDecoder::new(&ok(&["extract", &archive, "--genome", acc, "--gzip", "1", "-c", "-q"])[..]).read_to_end(&mut text).unwrap();
        assert!(text == ok(&["extract", &archive, "--genome", acc, "-c", "-q"]), "{acc}");
    }
}

/// Third review, B58, B59, B62 and B63: GFF files that would give wrong genes, and gCompress's
/// own files added again.
#[test]
fn gff_files_third_review() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    // six genes with TGA inside, which table 4 reads as W; one across the origin
    let gene = format!("ATG{}TGA{}TAA", "GCTAAA".repeat(8), "GGTCTT".repeat(8));
    let split = format!("ATG{}TAA", "GCAAAC".repeat(10));
    let (head, tail) = split.split_at(30);
    let mut seq = format!("{tail}CC");
    let mut gff = String::from("##gff-version 3\n");
    for i in 0..6 {
        gff += &format!("c1\tX\tCDS\t{}\t{}\t.\t+\t0\tID=g{i};locus_tag=T_{i}\n", seq.len() + 1, seq.len() + gene.len());
        seq += &gene;
        seq += "CC";
    }
    seq += head;
    let acc = "GCF_000000001.1";
    std::fs::write(p("g.fna"), format!(">c1\n{seq}\n")).unwrap();
    std::fs::write(p("g.tsv"), format!("{acc}\t{}\t{}\n", p("g.fna"), TAXA[0])).unwrap();
    let archive = p("a.gcz");
    ok(&["build", "-g", &p("g.tsv"), "-o", &archive, "-q"]);
    let add = |set: &str, gff: &str, table: u32| {
        std::fs::write(p("x.gff"), gff).unwrap();
        std::fs::write(p("genes.tsv"), format!("{acc}\t{}\t{table}\n", p("x.gff"))).unwrap();
        let o = gcompress(&["genes", "add", &archive, set, &p("genes.tsv"), "--profile", "gff", "-q"]);
        (o.status.success(), String::from_utf8_lossy(&o.stderr).into_owned())
    };
    let (done, e) = add("wrong", &gff, 11);
    assert!(!done && e.contains("6 of 6 CDS have stop codons of translation table 11 inside them"), "{e}");
    let (done, e) = add("right", &gff, 4);
    assert!(done, "{e}");
    // across the origin
    let n = seq.len();
    let two = format!("{gff}c1\tX\tCDS\t{}\t{n}\t.\t+\t0\tID=o\nc1\tX\tCDS\t1\t{}\t.\t+\t0\tID=o\n", n - 29, tail.len());
    let (done, e) = add("two", &two, 4);
    assert!(!done && e.contains("crosses the origin"), "{e}");
    let one = format!("{gff}c1\tX\tCDS\t{}\t{}\t.\t+\t0\tID=o\n", n - 29, n + tail.len());
    let (done, e) = add("one", &one, 4);
    assert!(done, "{e}");
    let faa = text_of(&["extract", &archive, "--all", "--set", "one", "--files", "proteins", "-c", "-q"]);
    assert!(faa.replace('\n', "").ends_with(&format!("M{}*", "AN".repeat(10))), "{faa}");
    // two genes of one ID are not one gene in two parts
    let (done, e) = add("shared", &gff.replace("ID=g1;", "ID=g0;"), 4);
    assert!(!done && e.contains("2 lines share this ID, and each is a complete gene"), "{e}");
    // an ID used again elsewhere in the genome
    let (done, e) = add("strands", &gff.replace("+\t0\tID=g1;", "-\t0\tID=g0;"), 4);
    assert!(!done && e.contains("CDS g0 at") && e.contains("this ID is used again on the other strand"), "{e}");
    // B69: genes that add up to far more than the genome
    let line = gff.lines().nth(1).unwrap();
    let many: String = (0..12_000).map(|i| line.replace("ID=g0;locus_tag=T_0", &format!("ID=h{i}\n"))).collect();
    let (done, e) = add("many", &format!("##gff-version 3\n{many}"), 4);
    assert!(!done && e.contains("more than 16 times"), "{e}");
    // proteins of another genome are stored, with a warning
    let right = text_of(&["extract", &archive, "--all", "--set", "right", "--files", "proteins", "-c", "-q"]);
    std::fs::write(p("x.gff"), &gff).unwrap();
    for (set, faa, warned) in [("own", right.clone(), false), ("other", right.replace("AK", "WC").replace("GL", "PH"), true)] {
        std::fs::write(p("x.faa"), faa).unwrap();
        std::fs::write(p("genes.tsv"), format!("{acc}\t{}\t4\t\t{}\n", p("x.gff"), p("x.faa"))).unwrap();
        let o = gcompress(&["genes", "add", &archive, set, &p("genes.tsv"), "--profile", "gff"]);
        let e = String::from_utf8_lossy(&o.stderr);
        assert!(o.status.success() && e.contains("Are they files of another genome?") == warned, "{e}");
    }
    // a line that is not a feature
    let (done, e) = add("columns", &gff.replace("locus_tag=T_2\n", "locus_tag=T_2\t\n"), 4);
    assert!(!done && e.contains("10 tab-separated columns"), "{e}");

    // two genomes may use the same names: the IDs are told apart by genome, and a stream of
    // both warns unless the names are tagged. Within a genome an ID is used once
    let mut rows = [String::new(), String::new(), String::new()];
    for n in 1..=2 {
        let (acc, gene) = (format!("GCF_00000000{n}.1"), format!("ATG{}TAA", ["GCTAAA", "GGTCTT"][n - 1].repeat(9)));
        std::fs::write(p(&format!("n{n}.fna")), format!(">contig_1\n{gene}\n>contig_2\n{gene}\n")).unwrap();
        rows[0] += &format!("{acc}\t{}\t{}\n", p(&format!("n{n}.fna")), TAXA[0]);
        for (k, ids) in [["contig_1_1", "contig_2_1"], ["gene_1", "gene_1"]].iter().enumerate() {
            let f = p(&format!("n{n}_{k}.gff"));
            std::fs::write(&f, format!("##gff-version 3\ncontig_1\tX\tCDS\t1\t{0}\t.\t+\t0\tID={1}\ncontig_2\tX\tCDS\t1\t{0}\t.\t+\t0\tID={2}\n", gene.len(), ids[0], ids[1])).unwrap();
            rows[k + 1] += &format!("{acc}\t{f}\t11\n");
        }
    }
    for (n, r) in ["n.tsv", "same.tsv", "reused.tsv"].iter().zip(&rows) {
        std::fs::write(p(n), r).unwrap();
    }
    let two = p("two.gcz");
    ok(&["build", "-g", &p("n.tsv"), "-o", &two, "-q"]);
    ok(&["genes", "add", &two, "s", &p("same.tsv"), "--profile", "gff", "-q"]);
    fails(&["genes", "add", &two, "r", &p("reused.tsv"), "--profile", "gff", "-q"], "CDS gene_1 at 1..60: this ID is used again on another sequence (contig_1 and contig_2)");
    let stream = |args: &[&str]| {
        let o = gcompress(&[&["extract", &two, "-c", "--files", "proteins"], args].concat());
        assert!(o.status.success());
        let names: std::collections::BTreeSet<String> = String::from_utf8_lossy(&o.stdout).lines().filter(|l| l.starts_with('>')).map(|l| l.split(' ').next().unwrap().to_string()).collect();
        (String::from_utf8_lossy(&o.stderr).contains("may occur in more than one of them"), names.len())
    };
    assert_eq!(stream(&["--all"]), (true, 2));
    assert_eq!(stream(&["--all", "--tag-headers"]), (false, 4));
    assert_eq!(stream(&["--genome", "GCF_000000001.1"]), (false, 2));

    // B62: genes extracted from a set without scores, added to an archive built anew
    let input = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/genes_input");
    let acc = "GCF_037287565.1";
    let file = |ext: &str| input.join(format!("{acc}.{ext}.gz")).to_str().unwrap().to_string();
    std::fs::write(p("g2.tsv"), format!("{acc}\t{}\t{}\n", file("fna"), TAXA[0])).unwrap();
    let out = |n: &str| std::fs::read(p(&format!("{n}/{acc}_protein.gff"))).unwrap();
    let mut gff = file("gff");
    for n in ["first", "again"] {
        let archive = p(&format!("{n}.gcz"));
        std::fs::write(p("genes.tsv"), format!("{acc}\t{gff}\n")).unwrap();
        ok(&["build", "-g", &p("g2.tsv"), "-o", &archive, "--genes", &format!("prodigal={}", p("genes.tsv")), "-q"]);
        ok(&["extract", &archive, "--all", "--files", "gff,genes,proteins", "-O", &p(n), "-q"]);
        gff = p(&format!("{n}/{acc}_protein.gff"));
    }
    assert!(out("first") == out("again"));
}

/// The bugs the third review left open: outputs over files that are not theirs (B50), a
/// boolean compared with its spelling (B60), options that did nothing, and numbers that look
/// like versions.
#[test]
fn outputs_booleans_and_options_third_review() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let genomes = write_genomes(d, 0..6, "g.tsv");
    let archive = p("a.gcz");
    ok(&["build", "-g", &p("g.tsv"), "-o", &archive, "-q"]);
    let mut t = String::from("accession\trep\tversion\tscore\tstrain\n");
    for (i, a) in genomes.keys().enumerate() {
        t += &format!("{a}\t{}\t{}\t{}\t{}\n", if i % 3 == 0 { "t" } else { "f" }, ["1.9", "1.10", "2.1"][i % 3], ["98.0", "97.53", "5"][i % 3], ["1E5", "7", "12"][i % 3]);
    }
    std::fs::write(p("m.tsv"), &t).unwrap();
    let o = gcompress(&["table", "add", &archive, "m", &p("m.tsv")]);
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(o.status.success() && e.contains("column version: the values are stored as numbers, so \"1.10\" is written back as 1.1;") && e.contains("column strain:") && e.contains("\"1E5\" is written back as 100000") && !e.contains("column score"), "{e}");

    // B60
    let n = |w: &str| text_of(&["list", &archive, "--where", w, "-q"]).lines().count();
    assert_eq!((n("rep"), n("rep = 1"), n("rep = '1'"), n("NOT rep"), n("rep IN (0)")), (2, 2, 2, 4, 4));
    for w in ["rep = 't'", "rep != 't'", "'f' = genomes.rep", "rep IN ('t', 'f')", "verbatim = 'no'"] {
        fails(&["list", &archive, "--where", w, "-q"], "is a boolean, which in SQL is 1");
    }
    fails(&["sql", &archive, "SELECT accession FROM m WHERE m.rep = 't'", "-q"], "write rep = 1 or rep = 0");

    // B50
    let before = std::fs::read(&archive).unwrap();
    std::fs::copy(&archive, p("b.gcz")).unwrap();
    fails(&["order", "-g", &p("g.tsv"), "-o", &p("b.gcz"), "-q"], "is a gCompress archive; it is not overwritten");
    fails(&["table", "export", &archive, "m", "-o", &p("b.gcz"), "-q"], "is a gCompress archive; it is not overwritten");
    assert!(std::fs::read(p("b.gcz")).unwrap() == before);
    std::fs::write(p("bad.gff"), "not a gff\n").unwrap();
    std::fs::write(p("genes.tsv"), format!("GCF_000000000.1\t{}\n", p("bad.gff"))).unwrap();
    for to in ["a.gcz", "genes.tsv", "bad.gff", "m.tsv"] {
        let was = std::fs::read(p(to)).unwrap();
        fails(&["genes", "add", &archive, "s", &p("genes.tsv"), "--refused", &p(to), "-q"], "is not a list of refused genomes");
        assert!(std::fs::read(p(to)).unwrap() == was, "{to}");
    }
    fails(&["genes", "add", &archive, "s", &p("genes.tsv"), "--refused", &p("none/r.tsv"), "-q"], "does not exist");
    // a list of its own is replaced
    for _ in 0..2 {
        fails(&["genes", "add", &archive, "s", &p("genes.tsv"), "--refused", &p("r.tsv"), "-q"], "GCF_000000000.1");
        assert!(std::fs::read_to_string(p("r.tsv")).unwrap().starts_with("accession\treason\nGCF_000000000.1\t"));
    }

    // options that would do nothing
    fails(&["extract", &archive, "--all", "--null", "-O", &p("out"), "-q"], "cannot be used with");
    fails(&["extract", &archive, "--region", "GCF_000000000.1:x", "--caller-gc", "-q"], "cannot be used with");
    fails(&["extract", &archive, "--region", "GCF_000000000.1:x", "--skip-existing", "-q"], "cannot be used with");
}

/// Third review, U15: `verify` names every damaged pack, and `extract --keep-going` gets the
/// rest out, whatever is damaged: packs, a reference pack, genes or a table.
#[test]
fn damage_is_listed_and_the_rest_extracted() {
    use gcompress::archive::Archive;
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let mut genomes = write_genomes(d, 0..6, "g.tsv");
    let good = p("a.gcz");
    let small = ["--min-pack-bases", "1", "--max-pack-bases", "1"];
    ok(&[&["build", "-g", &p("g.tsv"), "-o", &good, "-q"], &small[..]].concat());
    // more genomes of the same taxa, in packs with a reference
    genomes.extend(write_genomes(d, 6..12, "g2.tsv"));
    ok(&[&["append", &good, "-g", &p("g2.tsv"), "-q"], &small[..]].concat());
    let gff = |a: &str| p(&format!("{a}.gff"));
    let mut table = String::new();
    for (a, fasta) in &genomes {
        std::fs::write(gff(a), orf_gff(fasta)).unwrap();
        table += &format!("{a}\t{}\n", gff(a));
    }
    std::fs::write(p("genes.tsv"), table).unwrap();
    ok(&["genes", "add", &good, "s", &p("genes.tsv"), "--profile", "ncbi", "-q"]);
    std::fs::write(p("m.tsv"), genomes.keys().fold("accession\tx\n".to_string(), |t, a| t + a + "\t1\n")).unwrap();
    ok(&["table", "add", &good, "m", &p("m.tsv"), "-q"]);
    let clean = std::fs::read(&good).unwrap();
    let ar = Archive::open(Path::new(&good)).unwrap();
    let cat = &ar.catalog;
    assert!(cat.packs.len() == 12 && cat.packs.iter().any(|p| p.ref_pack.is_some()));
    let in_packs = |bad: &[u32]| -> std::collections::BTreeSet<String> {
        cat.genomes.iter().filter(|g| bad.contains(&g.pack) || cat.packs[g.pack as usize].ref_pack.is_some_and(|r| bad.contains(&r))).map(|g| g.accession.clone()).collect()
    };
    let bad = p("bad.gcz");
    let damage = |offsets: &[u64]| {
        let mut b = clean.clone();
        offsets.iter().for_each(|&o| b[o as usize] ^= 0x55);
        std::fs::write(&bad, b).unwrap();
    };
    let middle = |i: u32| cat.packs[i as usize].offset + cat.packs[i as usize].len / 2;
    let run = |args: &[&str]| {
        let o = gcompress(args);
        (o.status.success(), String::from_utf8_lossy(&o.stderr).into_owned())
    };
    let listed = |lost: &str| -> std::collections::BTreeSet<String> {
        let t = std::fs::read_to_string(p("lost.tsv")).unwrap();
        assert!(t.starts_with("accession\tpack\tlost\tproblem\n"), "{t}");
        t.lines().skip(1).map(|l| l.split('\t').collect::<Vec<_>>()).filter(|f| f[2] == lost).map(|f| f[0].to_string()).collect()
    };
    let referenced = cat.packs.iter().find_map(|p| p.ref_pack).unwrap();
    let dependent = cat.packs.iter().position(|p| p.ref_pack.is_some()).unwrap() as u32;
    let plain: Vec<u32> = (0..12).filter(|&i| cat.packs[i as usize].ref_pack.is_none() && !cat.packs.iter().any(|p| p.ref_pack == Some(i))).collect();
    let mut cases = vec![vec![referenced], vec![dependent], vec![referenced, dependent], (0..12).collect()];
    if plain.len() > 1 {
        cases.push(plain);
    }
    // the library, however it schedules the packs: every genome once, or reported lost once
    let every = |file: &str, lost: &std::collections::BTreeSet<String>| {
        use gcompress::archive::Each;
        use std::sync::Mutex;
        for threads in [1, 5] {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            for (k, max_memory) in [None, Some(1), Some(200 << 20), Some(1 << 40)].into_iter().enumerate() {
                for how in [Each::default(), Each { verify: true, ..Default::default() }, Each { slow: true, ..Default::default() }, Each { slow: true, verify: true, held_percent: 70, ..Default::default() }, Each { slow: true, work_percent: 2500, ..Default::default() }] {
                    let mut ar = Archive::open(Path::new(file)).unwrap();
                    ar.max_memory = max_memory;
                    let ids: Vec<u32> = (0..12).collect();
                    let (got, bad) = (Mutex::new(Vec::new()), Mutex::new(Vec::new()));
                    let go = || {
                        ar.par_for_each_or(
                            &ids,
                            how,
                            |_, ids, _| {
                                bad.lock().unwrap().extend(ids.iter().map(|&i| ar.catalog.genomes[i as usize].accession.clone()));
                                Ok(())
                            },
                            |g, fasta| {
                                assert!(fasta == &genomes[&g.accession], "{}", g.accession);
                                got.lock().unwrap().push(g.accession.clone());
                                Ok(())
                            },
                        )
                    };
                    // from outside the pool, and from one of its threads
                    if k % 2 == 0 { pool.install(go) } else { pool.in_place_scope(|_| go()) }.unwrap();
                    let (mut got, mut bad) = (got.into_inner().unwrap(), bad.into_inner().unwrap());
                    got.sort();
                    bad.sort();
                    assert_eq!(bad, lost.iter().cloned().collect::<Vec<_>>(), "{} {} {threads} {max_memory:?}", how.slow, how.verify);
                    assert_eq!(got, genomes.keys().filter(|a| !lost.contains(*a)).cloned().collect::<Vec<_>>(), "{} {} {threads} {max_memory:?}", how.slow, how.verify);
                    // an error of the caller's own ends the work, and is the one returned
                    let e = pool.install(|| ar.par_for_each_or(&ids, how, |_, _, _| Ok(()), |_, _| anyhow::bail!("disk full")));
                    assert!(lost.len() == 12 || e.unwrap_err().to_string() == "disk full");
                }
            }
        }
    };
    every(&good, &Default::default());
    for packs in cases {
        damage(&packs.iter().map(|&i| middle(i)).collect::<Vec<_>>());
        let want = in_packs(&packs);
        every(&bad, &want);
        for quick in [&["--quick"][..], &[]] {
            let (done, e) = run(&[&["verify", &bad, "--damaged", &p("lost.tsv"), "-q"], quick].concat());
            assert!(!done && e.contains(&format!("{} of 12 genomes are intact", 12 - want.len())), "{e}");
            assert!(packs.iter().all(|i| e.contains(&format!("checksum mismatch in pack {i}"))), "{packs:?}: {e}");
            assert_eq!(listed("genome"), want, "{packs:?} {quick:?}");
        }
        // by default the first damage stops the run
        let out = p("out");
        let _ = std::fs::remove_dir_all(&out);
        let (done, e) = run(&["extract", &bad, "--all", "-O", &out, "-q"]);
        assert!(!done && e.contains("--keep-going extracts the rest"), "{e}");
        let _ = std::fs::remove_dir_all(&out);
        for verify in [&["--verify"][..], &[]] {
            let (done, e) = run(&[&["extract", &bad, "--all", "-O", &out, "--keep-going", "--damaged", &p("lost.tsv"), "-q"], verify].concat());
            assert!(!done && e.contains("the rest was extracted"), "{e}");
            assert_eq!(listed("genome"), want);
            for (a, fasta) in &genomes {
                let f = format!("{out}/{a}.fna");
                assert!(if want.contains(a) { !Path::new(&f).exists() } else { &std::fs::read(&f).unwrap() == fasta }, "{a}");
            }
            assert_eq!(std::fs::read_dir(&out).unwrap().count(), 12 - want.len(), "no temporary file is left");
        }
        // a tar stream is complete, without them
        let o = gcompress(&["extract", &bad, "--all", "--tar", "--keep-going", "-q"]);
        assert!(!o.status.success() && untar(&o.stdout).len() == 12 - want.len());
    }

    // genes and a table: the genomes are all there
    let blob = &cat.gene_sets[0].blobs[3];
    damage(&[blob.offset + blob.len / 2, cat.tables[0].offset + cat.tables[0].len / 2]);
    let want: std::collections::BTreeSet<String> = cat.genomes.iter().filter(|g| g.pack == blob.pack).map(|g| g.accession.clone()).collect();
    for quick in [&["--quick"][..], &[]] {
        let (done, e) = run(&[&["verify", &bad, "--damaged", &p("lost.tsv"), "-q"], quick].concat());
        assert!(!done && e.contains("the genes of 1 genome cannot be read; 1 table cannot be read (m). 12 of 12 genomes are intact"), "{e}");
        assert_eq!((listed("genes s"), listed("genome").len()), (want.clone(), 0));
    }
    let out = p("genes_out");
    let (done, e) = run(&["extract", &bad, "--all", "--files", "genome,gff", "-O", &out, "--keep-going", "-q"]);
    assert!(!done && e.contains("the genes of 1 genome cannot be read; the rest was extracted"), "{e}");
    for (a, fasta) in &genomes {
        assert!(&std::fs::read(format!("{out}/{a}.fna")).unwrap() == fasta);
        assert_eq!(Path::new(&format!("{out}/{a}_genomic.gff")).exists(), !want.contains(a), "{a}");
    }
    // an intact archive has nothing to list, and the list replaces no other file
    std::fs::remove_file(p("lost.tsv")).unwrap();
    ok(&["verify", &good, "--damaged", &p("lost.tsv"), "-q"]);
    ok(&["extract", &good, "--all", "-O", &out, "--keep-going", "--damaged", &p("lost.tsv"), "-q"]);
    assert!(!Path::new(&p("lost.tsv")).exists());
    fails(&["verify", &good, "--damaged", &p("m.tsv"), "-q"], "is not a list of damaged genomes");
}

/// Third review, U16: an empty taxonomy field keeps the taxonomy stored, of a genome that is
/// restored too, and a table that changes most genomes is pointed out.
#[test]
fn an_empty_taxonomy_keeps_the_stored_one() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    write_genomes(d, 0..6, "g.tsv");
    let archive = p("a.gcz");
    ok(&["build", "-g", &p("g.tsv"), "-o", &archive, "-q"]);
    let taxa = || {
        let t = text_of(&["list", &archive, "--columns", "accession,taxonomy", "-q"]);
        t.lines().map(String::from).collect::<std::collections::BTreeSet<_>>()
    };
    let before = taxa();
    let table = std::fs::read_to_string(p("g.tsv")).unwrap();
    let with = |f: &dyn Fn(usize, &str) -> String| {
        let t: String = table.lines().enumerate().map(|(i, l)| {
            let c: Vec<&str> = l.split('\t').collect();
            format!("{}\t{}\t{}\n", c[0], c[1], f(i, c[2]))
        }).collect();
        std::fs::write(p("t.tsv"), t).unwrap();
    };
    let append = |more: &[&str]| {
        let o = gcompress(&[&["append", &archive, "-g", &p("t.tsv")], more].concat());
        let e = String::from_utf8_lossy(&o.stderr).into_owned();
        assert!(o.status.success(), "{e}");
        (String::from_utf8_lossy(&o.stdout).into_owned(), e)
    };
    // all empty: nothing changes, dry run or not
    with(&|_, _| String::new());
    let bytes = std::fs::read(&archive).unwrap();
    let (plan, _) = append(&["--dry-run"]);
    assert!(!plan.contains("reclassify"), "{plan}");
    let (_, e) = append(&[]);
    assert!(e.contains("6 genomes of the archive have no taxonomy in the genome table and keep the one stored") && std::fs::read(&archive).unwrap() == bytes, "{e}");
    // some empty, one changed
    with(&|i, t| match i {
        0 => format!("{t} b"),
        1..=3 => String::new(),
        _ => t.to_string(),
    });
    let (_, e) = append(&[]);
    assert!(e.contains("1 reclassified") && e.contains("3 genomes of the archive have") && !e.contains("Is it the right table"), "{e}");
    assert_eq!(taxa().difference(&before).count(), 1);
    // a removed genome comes back with the taxonomy it had
    std::fs::write(p("rm.txt"), "GCF_000000003.1\n").unwrap();
    let was = taxa();
    ok(&["append", &archive, "--remove", &p("rm.txt"), "-q"]);
    assert_eq!(taxa().len(), 1 + 5, "a header and five genomes");
    let (_, e) = append(&[]);
    assert!(e.contains("1 restored"), "{e}");
    assert_eq!(taxa(), was);
    // most genomes changed: said before anything is written
    with(&|_, t| t.rsplit(';').next().unwrap().to_string());
    let (_, e) = append(&["--dry-run"]);
    assert!(e.contains("6 of the 6 genomes it shares with the archive another taxonomy (first: GCF_") && e.contains("Is it the right table"), "{e}");
}

/// Third review, U17: `build` and `append --representatives` mark genomes, which are then
/// selected and listed, through every change of the archive.
#[test]
fn representatives_are_marked_and_selected() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let genomes = write_genomes(d, 0..6, "g.tsv");
    let acc = |i: usize| format!("GCF_{i:09}.1");
    let list = |f: &str, ids: &[usize]| std::fs::write(p(f), ids.iter().map(|&i| format!("{}\n", acc(i))).collect::<String>()).unwrap();
    let listed = |file: &str, more: &[&str]| -> Vec<usize> {
        let mut v: Vec<usize> = text_of(&[&["list", file, "-q"], more].concat()).lines().map(|l| l[4..13].parse().unwrap()).collect();
        v.sort();
        v
    };
    let a = p("a.gcz");
    ok(&["build", "-g", &p("g.tsv"), "-o", &a, "-q"]);
    // not said: an error that tells how, and a column with nothing in it
    fails(&["list", &a, "--representatives"], "does not say which genomes are representatives");
    fails(&["extract", &a, "--reps", "--null"], "append ARCHIVE --representatives FILE");
    assert_eq!(text_of(&["sql", &a, "--no-header", "SELECT count(representative) FROM genomes"]), "0\n");
    std::fs::write(p("m.tsv"), format!("accession\tgtdb_representative\n{}\tt\n{}\tf\n", acc(0), acc(1))).unwrap();
    ok(&["table", "add", &a, "metadata", &p("m.tsv"), "-q"]);
    fails(&["list", &a, "--representatives"], "--where gtdb_representative");

    // marked afterwards, without new genomes
    list("r.txt", &[0, 1, 2, 77]);
    assert!(text_of(&["append", &a, "--representatives", &p("r.txt"), "--dry-run", "-q"]).contains("representatives\t-\t-\t3 marked, 0 no longer"));
    assert!(gcompress(&["list", &a, "--representatives"]).status.code() == Some(1));
    ok(&["append", &a, "--representatives", &p("r.txt"), "-q"]);
    let reps = &["--representatives"][..];
    assert_eq!(listed(&a, reps), [0, 1, 2]);
    let same = std::fs::read(&a).unwrap();
    ok(&["append", &a, "--representatives", &p("r.txt"), "-q"]);
    assert!(std::fs::read(&a).unwrap() == same, "the same list again changes nothing");
    // among others, and with every other selection
    assert_eq!(listed(&a, &["--reps", "--taxon", "s__G1 beta"]), [1]);
    assert_eq!(listed(&a, &["--reps", "--genome", &format!("{},{}", acc(2), acc(5))]), [2]);
    assert_eq!(listed(&a, &["--reps", "--where", "accession > 'GCF_000000000.1'"]), [1, 2]);
    assert_eq!(listed(&a, &["--where", "representative AND domain = 'Archaea'"]), [2]);
    assert_eq!(text_of(&["list", &a, "--columns", "accession,representative", "--no-header", "--genome", &acc(0), "--genome", &acc(3)]), format!("{}\tyes\n{}\tno\n", acc(0), acc(3)));
    assert!(text_of(&["info", &a]).contains("3 representative genomes"));
    assert!(text_of(&["table", "schema", &a, "genomes"]).contains("representative\tboolean\tcatalogue"));
    let got = untar(&ok(&["extract", &a, "--reps", "--tar", "-q"]));
    assert!(got.len() == 3 && got.values().all(|f| genomes.values().any(|g| g == f)));

    // kept by an append that says nothing, by tables, a subset, a compact and a restore
    write_genomes(d, 6..9, "g2.tsv");
    ok(&["append", &a, "-g", &p("g2.tsv"), "-q"]);
    ok(&["subset", &a, "--genome", &format!("{},{}", acc(1), acc(4)), "-o", &p("s.gcz"), "-q"]);
    assert_eq!(listed(&p("s.gcz"), reps), [1]);
    std::fs::write(p("rm.txt"), format!("{}\n", acc(2))).unwrap();
    ok(&["append", &a, "--remove", &p("rm.txt"), "-q"]);
    assert_eq!(listed(&a, reps), [0, 1]);
    write_genomes(d, 0..6, "g.tsv");
    ok(&["append", &a, "-g", &p("g.tsv"), "-q"]);
    ok(&["compact", &a, "-o", &p("c.gcz"), "-q"]);
    assert_eq!((listed(&a, reps), listed(&p("c.gcz"), reps)), (vec![0, 1, 2], vec![0, 1, 2]));

    // a new list replaces the old one, over new genomes too; one that loses most says so
    write_genomes(d, 9..12, "g3.tsv");
    list("r2.txt", &[0, 1, 10]);
    let o = gcompress(&["append", &a, "-g", &p("g3.tsv"), "--representatives", &p("r2.txt")]);
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(o.status.success() && e.contains("1 is no longer") && !e.contains("Does it list"), "{e}");
    assert_eq!(listed(&a, reps), [0, 1, 10]);
    list("r3.txt", &[11]);
    let o = gcompress(&["append", &a, "--representatives", &p("r3.txt"), "--dry-run"]);
    assert!(String::from_utf8_lossy(&o.stderr).contains("Only 0 of the 3 genomes now marked"));
    list("r4.txt", &[88]);
    fails(&["append", &a, "--representatives", &p("r4.txt"), "-q"], "is in the archive or among the new genomes");
    // and from the start
    ok(&["build", "-g", &p("g.tsv"), "-o", &p("b.gcz"), "--representatives", &p("r.txt"), "--verify", "-q"]);
    assert_eq!(listed(&p("b.gcz"), reps), [0, 1, 2]);
    ok(&["verify", &p("b.gcz"), "-q"]);
    ok(&["verify", &a, "-q"]);
}

/// Bugs found by an outside review: what the archive says of a genome that is no
/// representative, representatives first in packs with a reference, merged tables and their
/// types, genomes without genes under --skip-existing, a ##FASTA section that starts with a
/// short contig, quoted trees, unreadable gene files, and the history of gene sets in `info`.
#[test]
fn outside_review() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let genomes = write_genomes(d, 0..6, "g.tsv");
    let a = p("a.gcz");
    let acc = |i: usize| format!("GCF_{i:09}.1");
    std::fs::write(p("r.txt"), format!("{}\n", acc(0))).unwrap();
    ok(&["build", "-g", &p("g.tsv"), "-o", &a, "--representatives", &p("r.txt"), "-q"]);
    let column = |i: usize| text_of(&["list", &a, "--genome", &acc(i), "--columns", "representative", "--no-header", "-q"]);
    assert_eq!((column(0), column(3)), ("yes\n".into(), "no\n".into()));

    // new genomes in packs with a reference: the representatives lead
    write_genomes(d, 0..18, "g2.tsv");
    let reps: Vec<String> = [0, 13, 14, 15].iter().map(|&i| acc(i)).collect();
    std::fs::write(p("r2.txt"), reps.join("\n")).unwrap();
    ok(&["append", &a, "-g", &p("g2.tsv"), "--representatives", &p("r2.txt"), "--verify", "-q"]);
    let mut packs: BTreeMap<String, Vec<(usize, bool)>> = BTreeMap::new();
    for l in text_of(&["list", &a, "--all", "--columns", "pack,index,representative", "--no-header", "-q"]).lines() {
        let f: Vec<&str> = l.split('\t').collect();
        packs.entry(f[0].into()).or_default().push((f[1].parse().unwrap(), f[2] == "yes"));
    }
    let referencing = text_of(&["stats", &a, "--packs"]).lines().skip(1).filter(|l| !l.ends_with("\t-")).count();
    assert!(referencing > 0);
    for v in packs.values_mut() {
        v.sort();
        assert!(v.windows(2).all(|w| w[0].1 >= w[1].1), "{v:?}");
    }

    // a merge without --types keeps the types given before
    std::fs::write(p("m.tsv"), format!("accession\tversion\n{}\t1.10\n", acc(1))).unwrap();
    ok(&["table", "add", &a, "m", &p("m.tsv"), "--types", "version=text", "-q"]);
    std::fs::write(p("m2.tsv"), format!("accession\tversion\n{}\t2.0\n", acc(2))).unwrap();
    ok(&["table", "add", &a, "m", &p("m2.tsv"), "--merge", "-q"]);
    assert_eq!(text_of(&["sql", &a, "SELECT version FROM m ORDER BY 1", "--no-header", "-q"]), "1.10\n2.0\n");

    // genes of two of the genomes; one file is missing at first
    let mut rows = String::new();
    for i in [0, 3] {
        // with the genome, whose first contig is shorter than the lines of the second
        std::fs::write(p(&format!("{i}.gff")), orf_gff(&genomes[&acc(i)])).unwrap();
        rows += &format!("{}\t{}\n", acc(i), p(&format!("{i}.gff")));
    }
    std::fs::write(p("genes.tsv"), &rows).unwrap();
    std::fs::write(p("missing.tsv"), format!("{rows}{}\t{}\n", acc(4), p("none.gff"))).unwrap();
    fails(&["build", "-g", &p("g.tsv"), "-o", &p("b.gcz"), "--genes", &format!("x={}", p("missing.tsv")), "-q"], "1 input file(s) cannot be read");
    assert!(!d.join("b.gcz").exists());
    ok(&["genes", "add", &a, "x", &p("genes.tsv"), "--profile", "gff", "-q"]);
    let info = text_of(&["info", &a]);
    assert!(line(&info, "Gene set").contains("add x 20") && !line(&info, "Build").contains('|'), "{info}");
    assert!(line(&info, "catalogues").contains("from 4 changes"), "{info}");
    // --skip-existing: a genome without genes has no files that could be there already
    let extract = || gcompress(&["extract", &a, "--genome", &format!("{},{}", acc(3), acc(4)), "--files", "proteins", "-O", &p("out"), "--skip-existing"]);
    let (first, second) = (extract(), extract());
    let (first, second) = (String::from_utf8_lossy(&first.stderr), String::from_utf8_lossy(&second.stderr));
    assert!(!first.contains("Skipping") && first.contains("no genes"), "{first}");
    assert!(second.contains("Skipping 1 genomes") && second.contains("no genes"), "{second}");

    // a GFF with its genome, the first contig shorter than the lines
    let (short, long) = ("ACGTTGCATT", "GATTACA".repeat(30));
    let wrapped = |w: usize| long.as_bytes().chunks(w).map(|c| format!("{}\n", std::str::from_utf8(c).unwrap())).collect::<String>();
    std::fs::write(p("s.fna"), format!(">s1\n{short}\n>s2\n{}", wrapped(80))).unwrap();
    std::fs::write(p("s.tsv"), format!("GCF_1.5\t{}\t{}\n1.5\t{}\t{}\n", p("s.fna"), TAXA[0], p("s.fna"), TAXA[0])).unwrap();
    ok(&["build", "-g", &p("s.tsv"), "-o", &p("s.gcz"), "-q"]);
    let gff = format!("##gff-version 3\ns2\tX\trRNA\t3\t60\t.\t+\t.\tID=r\n##FASTA\n>s1\n{short}\n>s2\n{}", wrapped(60));
    std::fs::write(p("s.gff"), &gff).unwrap();
    std::fs::write(p("sg.tsv"), format!("GCF_1.5\t{}\n", p("s.gff"))).unwrap();
    ok(&["genes", "add", &p("s.gcz"), "x", &p("sg.tsv"), "--profile", "gff", "-q"]);
    assert_eq!(text_of(&["extract", &p("s.gcz"), "--genome", "GCF_1.5", "--files", "gff", "-c", "-q"]), gff);
    // whole sequences on one line each, longer than the widths that are stored, with a header
    // of which only the second contig has more than a name
    std::fs::write(p("u.fna"), format!(">s1\n{short}\n>s2 more\n{}R\n", "GATTACA".repeat(60))).unwrap();
    std::fs::write(p("u.tsv"), format!("GCF_2.1\t{}\t{}\n", p("u.fna"), TAXA[0])).unwrap();
    ok(&["build", "-g", &p("u.tsv"), "-o", &p("u.gcz"), "-q"]);
    let gff = |header: &str, code: &str, lf: &str| format!("##gff-version 3\ns2\tX\trRNA\t3\t60\t.\t+\t.\tID=r\n##FASTA\n>s1\n{short}\n>{header}\n{}{code}\n", "GATTACA".repeat(60)).replace('\n', lf);
    std::fs::write(p("ug.tsv"), format!("GCF_2.1\t{}\n", p("u.gff"))).unwrap();
    for (i, (header, code)) in [("s2 more", "R"), ("s2", "N")].into_iter().enumerate() {
        let (gff, set) = (gff(header, code, "\n"), format!("x{i}"));
        std::fs::write(p("u.gff"), &gff).unwrap();
        ok(&["genes", "add", &p("u.gcz"), &set, &p("ug.tsv"), "--profile", "gff", "-q"]);
        assert_eq!(text_of(&["extract", &p("u.gcz"), "--genome", "GCF_2.1", "--files", "gff", "--set", &set, "-c", "-q"]), gff);
    }
    // the first difference is the one that no way of writing the genome explains
    std::fs::write(p("u.gff"), gff("s2", "N", "\n").replace("GATTACAN\n", "GATTACCN\n")).unwrap();
    fails(&["genes", "add", &p("u.gcz"), "y", &p("ug.tsv"), "--profile", "gff", "-q"], "ACCN");
    for text in [gff("s2", "N", "\r\n"), gff("s2", "N", "\n").replace("##FASTA\n", "##FASTA\r\n")] {
        std::fs::write(p("u.gff"), text).unwrap();
        fails(&["genes", "add", &p("u.gcz"), "y", &p("ug.tsv"), "--profile", "gff", "-q"], "CRLF line ends");
    }

    // a number for an accession compares as SQLite does everywhere else
    for w in ["accession = 1.5", "accession || '' = '1.5'"] {
        assert_eq!(text_of(&["list", &p("s.gcz"), "--where", w, "-q"]), "1.5\n", "{w}");
    }

    // a tree with quoted leaves places as many species as the same tree without quotes
    let order = |tree: &str| {
        std::fs::write(p("t.nwk"), tree).unwrap();
        let o = gcompress(&["order", "-g", &p("g.tsv"), "--tree", &p("t.nwk"), "-o", &p("order.txt")]);
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        std::fs::read_to_string(p("order.txt")).unwrap()
    };
    let plain = format!("(({}:1,{}:1):1,{}:1);", acc(2), acc(1), acc(0));
    let quoted = plain.replace("GCF_", "'GCF_").replace(".1:", ".1':");
    assert!(quoted.contains('\''));
    assert_eq!(order(&plain), order(&quoted));
    assert_ne!(order(&plain), order("(x:1,y:1);"));
}

/// Third review, U19 and U20: hints where nothing is found, one exit status for it, ranks by
/// name, `taxa` of a selection, several accessions at once, CRLF files, and no paths.
#[test]
fn hints_and_small_requests() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let genomes = write_genomes(d, 0..6, "g.tsv");
    let crlf = genomes["GCF_000000003.1"].iter().flat_map(|&b| if b == b'\n' { vec![b'\r', b'\n'] } else { vec![b] }).collect::<Vec<u8>>();
    std::fs::write(p("GCF_000000003.1.fna"), &crlf).unwrap();
    std::fs::write(p("order.txt"), genomes.keys().rev().map(|a| format!("{a}\n")).collect::<String>()).unwrap();
    let a = p("a.gcz");
    let o = gcompress(&["build", "-g", &p("g.tsv"), "-o", &a, "--order", &p("order.txt")]);
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(o.status.success() && e.contains("1 genome has CRLF line ends and is stored byte for byte"), "{e}");
    assert!(ok(&["extract", &a, "--genome", "GCF_000000003.1", "--stdout", "-q"]) == crlf);
    let e = String::from_utf8_lossy(&gcompress(&["list", &a, "--contigs", "--genome", "GCF_000000003.1"]).stderr).into_owned();
    assert!(e.contains("CRLF line ends are one cause"), "{e}");

    // U19: the same exit status for every selection without a genome
    let hint = "holds names without their rank prefix: 'G1 beta', not 's__G1 beta'";
    for w in ["species = 's__G1 beta'", "species = 'nothing'"] {
        for args in [&["list", &a, "--where", w][..], &["extract", &a, "--null", "--where", w], &["taxa", &a, "--where", w], &["extract", &a, "--null", "--sql", &format!("SELECT accession FROM genomes WHERE {w}")]] {
            let o = gcompress(args);
            let e = String::from_utf8_lossy(&o.stderr);
            assert!(o.status.code() == Some(1) && o.stdout.is_empty() && e.contains("o genomes selected"), "{args:?}: {e}");
            assert_eq!(e.contains(hint), w.contains("s__"), "{args:?}: {e}");
        }
    }
    let o = gcompress(&["sql", &a, "SELECT * FROM genomes WHERE species = 's__G1 beta'"]);
    assert!(o.status.success() && String::from_utf8_lossy(&o.stderr).contains(hint));
    let o = gcompress(&["sql", &a, "SELECT * FROM genomes WHERE species = 'G1 beta'"]);
    assert!(o.status.success() && !String::from_utf8_lossy(&o.stderr).contains("prefix"));

    // U20
    let t = text_of(&["taxa", &a, "-r", "species", "--taxon", "d__Bacteria"]);
    assert_eq!(t, "taxon\tgenomes\tpacks\ns__G1 alpha\t2\t1\ns__G1 beta\t2\t1\n");
    assert_eq!(text_of(&["taxa", &a, "-r", "Domain"]), text_of(&["taxa", &a, "-r", "d__"]));
    fails(&["taxa", &a, "-r", "strain"], "is not a rank");
    fails(&["taxa", &a, "--taxon", "g__Nope"], "not found in the archive");
    assert_eq!(text_of(&["list", &a, "--genome", "GCF_000000001.1,GCF_000000004.1"]), "GCF_000000004.1\nGCF_000000001.1\n", "in archive order");
    std::fs::write(p("0.gff"), orf_gff(&genomes["GCF_000000000.1"])).unwrap();
    std::fs::write(p("genes.tsv"), format!("GCF_000000000.1\t{}\n", p("0.gff"))).unwrap();
    ok(&["genes", "add", &a, "n", &p("genes.tsv"), "--profile", "ncbi", "-q"]);
    let (dir_name, bytes) = (d.to_str().unwrap(), std::fs::read(&a).unwrap());
    assert!(memchr::memmem::find(&bytes, dir_name.as_bytes()).is_none());
    let info = text_of(&["info", &a]);
    let params = text_of(&["stats", &a]);
    assert!(info.contains("order=order.txt") && info.contains("from genes.tsv") && params.contains("order=order.txt"), "{info}");
    assert!(!info.replace(&a, "").contains(dir_name) && !params.replace(&a, "").contains(dir_name), "{info}{params}");
}

/// Outside review, the small batch: genes of any profile while building and appending, what
/// `stats` counts, compressed tables and genes that cannot be read, and hints.
#[test]
fn outside_review_small_batch() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let acc = |i: usize| format!("GCF_{i:09}.1");
    let genomes = write_genomes(d, 0..4, "all.tsv");
    let rows = std::fs::read_to_string(p("all.tsv")).unwrap();
    let mut gene_rows = Vec::new();
    for (i, row) in rows.lines().enumerate() {
        std::fs::write(p(&format!("g{i}.tsv")), format!("{row}\n")).unwrap();
        std::fs::write(p(&format!("{i}.gff")), orf_gff(&genomes[&acc(i)])).unwrap();
        gene_rows.push(format!("{}\t{}\n", acc(i), p(&format!("{i}.gff"))));
        std::fs::write(p(&format!("genes{i}.tsv")), &gene_rows[i]).unwrap();
    }
    let genes = |set: &str, i: usize| format!("{set}={}", p(&format!("genes{i}.tsv")));
    let a = p("a.gcz");
    let build = |set: &str, more: &[&str]| [&["build", "-g", &p("g0.tsv"), "-o", &a, "--genes", &genes(set, 0), "-q"][..], more].concat().iter().map(|s| s.to_string()).collect::<Vec<_>>();
    let refs = |v: &[String]| v.iter().map(String::as_str).collect::<Vec<_>>().join("\u{1}");
    // scores are Prodigal's: refused before anything is built, in a dry run too
    for dry in [&[][..], &["--dry-run"]] {
        let args = build("ncbi", &[&["--gene-profile", "ncbi", "--gene-scores"][..], dry].concat());
        let o = gcompress(&refs(&args).split('\u{1}').collect::<Vec<_>>());
        assert!(!o.status.success() && String::from_utf8_lossy(&o.stderr).contains("--gene-scores applies to Prodigal's GFF files"), "{}", String::from_utf8_lossy(&o.stderr));
    }
    assert!(!d.join("a.gcz").exists());
    let args = build("ncbi", &["--gene-profile", "ncbi"]);
    ok(&refs(&args).split('\u{1}').collect::<Vec<_>>());
    fails(&["append", &a, "-g", &p("g1.tsv"), "--genes", &genes("ncbi", 1), "-q"], "add ncbi genes with --gene-profile ncbi");
    ok(&["append", &a, "-g", &p("g1.tsv"), "--genes", &genes("ncbi", 1), "--gene-profile", "ncbi", "-q"]);
    ok(&["append", &a, "-g", &p("g2.tsv"), "--genes", &genes("any", 2), "--gene-profile", "gff", "-q"]);
    for (i, set) in [(0, "ncbi"), (1, "ncbi"), (2, "any")] {
        let gff = text_of(&["extract", &a, "--genome", &acc(i), "--set", set, "--files", "gff", "-c", "-q"]);
        assert_eq!(gff, std::fs::read_to_string(p(&format!("{i}.gff"))).unwrap());
    }

    // `stats` counts tables, genes and unused space, as `info` does
    std::fs::write(p("t.tsv"), format!("accession\tx\n{}\t1\n", acc(0))).unwrap();
    ok(&["table", "add", &a, "t", &p("t.tsv"), "-q"]);
    let stat = |k: &str| -> u64 { text_of(&["stats", &a]).lines().find_map(|l| l.strip_prefix(&format!("{k}\t"))).unwrap().parse().unwrap() };
    assert_eq!((stat("tables"), stat("gene_sets"), stat("trailing_bytes")), (1, 2, 0));
    let counts = text_of(&["list", &a, "--all", "--columns", "genes_ncbi,genes_any", "--no-header", "-q"]);
    assert_eq!(stat("genes"), counts.split_whitespace().map(|n| n.parse::<u64>().unwrap()).sum::<u64>());
    let schema = text_of(&["table", "schema", &a]);
    assert_eq!(stat("table_bytes").to_string(), schema.lines().nth(1).unwrap().split('\t').nth(3).unwrap());
    let before = stat("unused_bytes");
    assert!(before > 0 && stat("gene_bytes") > 0, "earlier catalogues are unused space");
    ok(&["table", "drop", &a, "t", "-q"]);
    assert!(stat("unused_bytes") > before && stat("tables") == 0);

    // compressed in a way that is not read: named, not "not UTF-8"
    for (magic, what) in [(&b"BZh91AY&SY"[..], "bzip2"), (&[0xfd, b'7', b'z', b'X', b'Z', 0, 0, 4][..], "xz")] {
        let f = p(&format!("t.tsv.{what}"));
        std::fs::write(&f, magic).unwrap();
        let message = format!("is {what}-compressed; gCompress reads plain, gzip and zstd files");
        fails(&["table", "add", &a, "t", &f, "-q"], &message);
        fails(&["genes", "add", &a, "n", &f, "-q"], &message);
        std::fs::write(p("bad.tsv"), format!("{}\t{f}\n", acc(0))).unwrap();
        fails(&["genes", "add", &a, "n", &p("bad.tsv"), "--profile", "gff", "-q"], &message);
    }
    // a table that starts with a skippable frame, as pzstd writes one
    let mut z = vec![0x50, 0x2a, 0x4d, 0x18, 4, 0, 0, 0, 0, 0, 0, 0];
    z.extend(zstd::bulk::compress(&std::fs::read(p("t.tsv")).unwrap(), 3).unwrap());
    std::fs::write(p("t.tsv.zst"), z).unwrap();
    ok(&["table", "add", &a, "t", &p("t.tsv.zst"), "-q"]);
    // a file shorter than the longest magic
    std::fs::write(p("tiny.tsv"), "a\n").unwrap();
    assert!(gcompress(&["table", "add", &a, "u", &p("tiny.tsv"), "-q"]).status.code().is_some_and(|c| c <= 1));

    // a misspelt taxon, by its own name and at its place in a lineage
    fails(&["list", &a, "--taxon", "s__G1 alhpa"], "did you mean 's__G1 alpha'?");
    let lineage = TAXA[0].rsplit_once(';').unwrap().0;
    fails(&["list", &a, "--taxon", &format!("{lineage};s__G1 alhpa")], "s__G1 alpha'?");
}

/// `build --genes` writes the archive with its genes or not at all: refused genes leave an
/// archive at the output path alone, and the new one, without genes, is kept beside it.
#[test]
fn build_with_genes_is_all_or_nothing() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let acc = |i: usize| format!("GCF_{i:09}.1");
    let genomes = write_genomes(d, 0..4, "g.tsv");
    let (mut good, mut bad) = (String::new(), String::new());
    for i in 0..4 {
        std::fs::write(p(&format!("{i}.gff")), orf_gff(&genomes[&acc(i)])).unwrap();
        good += &format!("{}\t{}\n", acc(i), p(&format!("{i}.gff")));
        bad += &format!("{}\t{}\n", acc(i), p(if i == 2 { "bad.gff" } else { "0.gff" }));
    }
    std::fs::write(p("bad.gff"), "##gff-version 3\nnowhere\tX\tCDS\t1\t9\t.\t+\t0\tID=a\n").unwrap();
    std::fs::write(p("good.tsv"), good).unwrap();
    std::fs::write(p("bad.tsv"), bad).unwrap();
    let (a, kept) = (p("a.gcz"), p("a.without-genes.gcz"));
    let genes = |f: &str| format!("x={}", p(f));
    ok(&["build", "-g", &p("g.tsv"), "-o", &a, "--genes", &genes("good.tsv"), "--gene-profile", "gff", "-q"]);
    // nothing in a new archive is unused, and its genes are those given
    let stat = |k: &str| text_of(&["stats", &a]).lines().find_map(|l| l.strip_prefix(&format!("{k}\t")).map(String::from)).unwrap();
    assert_eq!((stat("unused_bytes"), stat("trailing_bytes"), stat("gene_sets")), ("0".into(), "0".into(), "1".into()));
    ok(&["verify", &a, "-q"]);
    assert_eq!(text_of(&["extract", &a, "--genome", &acc(3), "--files", "gff", "-c", "-q"]), std::fs::read_to_string(p("3.gff")).unwrap());

    let before = std::fs::read(&a).unwrap();
    let rebuild = ["build", "-g", &p("g.tsv"), "-o", &a, "--genes", &genes("bad.tsv"), "--gene-profile", "gff", "--force"];
    let o = gcompress(&rebuild);
    let e = String::from_utf8_lossy(&o.stderr).into_owned();
    assert!(!o.status.success() && e.contains("a.gcz was not written") && e.contains("a.without-genes.gcz") && e.contains("nowhere"), "{e}");
    assert!(std::fs::read(&a).unwrap() == before, "the archive at the output path must not change");
    assert!(!d.join("a.gcz.tmp").exists() && !d.join(".a.gcz.appending").exists());
    assert_eq!(text_of(&["extract", &kept, "--genome", &acc(2), "-c", "-q"]).as_bytes(), genomes[&acc(2)]);
    ok(&["verify", &kept, "-q"]);
    ok(&["genes", "add", &kept, "x", &p("good.tsv"), "--profile", "gff", "-q"]);
    // what was kept is not replaced without --force, in a dry run either
    for dry in [&[][..], &["--dry-run"]] {
        fails(&[&["build", "-g", &p("g.tsv"), "-o", &a.replace("a.gcz", "a"), "--genes", &genes("bad.tsv"), "--gene-profile", "gff"][..], dry].concat(), "kept by a build whose genes could not be stored");
    }

    // --keep-going leaves out a genome and its genes; the list of what was left out is written
    // also when the genes are refused
    std::fs::write(p(&format!("{}.fna", acc(1))), [0x1f, 0x8b, 8, 0, 0]).unwrap();
    for (f, archive) in [("good.tsv", "k.gcz"), ("bad.tsv", "l.without-genes.gcz")] {
        let out = p(if f == "good.tsv" { "k.gcz" } else { "l.gcz" });
        let o = gcompress(&["build", "-g", &p("g.tsv"), "-o", &out, "--genes", &genes(f), "--gene-profile", "gff", "--keep-going"]);
        assert!(!o.status.success() && std::fs::read_to_string(format!("{out}.failed.tsv")).unwrap().contains(&acc(1)), "{}", String::from_utf8_lossy(&o.stderr));
        assert_eq!(text_of(&["list", &p(archive), "--all", "--columns", "accession", "--no-header", "-q"]).lines().count(), 3);
    }
    assert!(!d.join("l.gcz").exists());
}

/// Outside review 2 (Carbon): merged tables, `genes drop`, subsets, and tables of an append.
#[test]
fn outside_review_two() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let acc = |i: usize| format!("GCF_{i:09}.1");
    let genomes = write_genomes(d, 0..6, "g.tsv");
    let a = p("a.gcz");
    std::fs::write(p("reps.txt"), acc(0)).unwrap();
    ok(&["build", "-g", &p("g.tsv"), "-o", &a, "--representatives", &p("reps.txt"), "-q"]);

    // --null says how the new file writes a missing value: values stored before stay
    std::fs::write(p("t.tsv"), format!("accession\tcode\tn\tempty\n{}\tunknown\t1.5\t\n{}\tb\t2.5\t\n", acc(0), acc(1))).unwrap();
    ok(&["table", "add", &a, "t", &p("t.tsv"), "--types", "empty=real", "-q"]);
    std::fs::write(p("u.tsv"), format!("accession\tcode\tn\n{}\tunknown\tunknown\n{}\tc\t7\n", acc(1), acc(2))).unwrap();
    ok(&["table", "add", &a, "t", &p("u.tsv"), "--merge", "--null", "unknown", "-q"]);
    let q = |sql: &str| text_of(&["sql", &a, sql, "--no-header", "-q"]);
    assert_eq!(q("SELECT code FROM t WHERE code IS NOT NULL ORDER BY accession").lines().collect::<Vec<_>>(), ["unknown", "c"]);
    // a column of numbers stays one, whatever the spelling of the new ones, and so does one
    // without values
    std::fs::write(p("v.tsv"), format!("accession\tn\n{}\t0.12345678901234567890\n", acc(3))).unwrap();
    let o = gcompress(&["table", "add", &a, "t", &p("v.tsv"), "--merge"]);
    assert!(o.status.success() && String::from_utf8_lossy(&o.stderr).contains("are rounded"), "{}", String::from_utf8_lossy(&o.stderr));
    let schema = text_of(&["table", "schema", &a, "t"]);
    for c in ["n", "empty"] {
        assert!(schema.lines().any(|l| l.starts_with(&format!("{c}\treal\t"))), "{c}: {schema}");
    }
    assert_eq!(q("SELECT count(*) FROM t WHERE n > 0.1 AND n < 3"), "2\n");
    // a stored value that does not fit is named as such, not as a line of the new file
    std::fs::write(p("w.tsv"), format!("accession\tn\n{}\t3\n", acc(3))).unwrap();
    fails(&["table", "add", &a, "t", &p("w.tsv"), "--merge", "--types", "code=integer", "-q"], &format!("the value stored for {}", acc(0)));

    // quoted names in a query
    assert_eq!(q("SELECT \"code\" FROM t WHERE [n] = 7 -- the genome's"), "c\n");

    // genes drop: an empty list changes nothing, a genome is named once
    std::fs::write(p("0.gff"), orf_gff(&genomes[&acc(0)])).unwrap();
    std::fs::write(p("genes.tsv"), format!("{}\t{}\n", acc(0), p("0.gff"))).unwrap();
    ok(&["genes", "add", &a, "x", &p("genes.tsv"), "--profile", "gff", "-q"]);
    let before = std::fs::read(&a).unwrap();
    std::fs::write(p("none.txt"), "# none\n").unwrap();
    fails(&["genes", "drop", &a, "x", "--list", &p("none.txt")], "lists no accessions");
    std::fs::write(p("twice.txt"), format!("{0}\n{0}\n", acc(1))).unwrap();
    fails(&["genes", "drop", &a, "x", "--list", &p("twice.txt")], "1 genome has no genes in set x");
    assert!(std::fs::read(&a).unwrap() == before);
    // only gene files wanted: genomes without genes are counted, not decoded
    let o = gcompress(&["extract", &a, "--all", "--files", "gff", "-O", &p("out")]);
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(o.status.success() && e.contains("Extracting 1 genomes") && e.contains("5 of the selected genomes have no genes"), "{e}");
    assert_eq!(std::fs::read_dir(p("out")).unwrap().count(), 1);

    // a subset without representatives still says that it has none, once appended to as well
    let s = p("s.gcz");
    ok(&["subset", &a, "--genome", &format!("{},{}", acc(1), acc(2)), "-o", &s, "-q"]);
    let marked = |s: &str| text_of(&["list", s, "--all", "--columns", "representative", "--no-header", "-q"]);
    assert_eq!(marked(&s), "no\nno\n");
    fails(&["list", &s, "--representatives"], "no genomes selected");
    ok(&["append", &s, "--meta", "a=b", "-q"]);
    assert_eq!(marked(&s), "no\nno\n");

    // the rows of a table given to an append are in the order the archive has after it, as
    // when the table is added later: both take the same bytes
    let b = p("b.gcz");
    let rows = std::fs::read_to_string(p("g.tsv")).unwrap();
    std::fs::write(p("first.tsv"), rows.lines().skip(3).map(|l| format!("{l}\n")).collect::<String>()).unwrap();
    std::fs::write(p("m.tsv"), (0..6).map(|i| format!("{}\t{}\n", acc(i), i * 977)).fold("accession\tv\n".to_string(), |t, l| t + &l)).unwrap();
    ok(&["build", "-g", &p("first.tsv"), "-o", &b, "-q"]);
    ok(&["append", &b, "-g", &p("g.tsv"), "--table", &format!("t={}", p("m.tsv")), "-q"]);
    let stored = || {
        let ar = gcompress::archive::Archive::open(std::path::Path::new(&b)).unwrap();
        let t = gcompress::table::LoadedTable::load(&ar, &ar.catalog.tables[0]).unwrap();
        (0..6).map(|r| format!("{:?}", t.column(0).unwrap().cell(r))).collect::<Vec<_>>()
    };
    let first = stored();
    ok(&["table", "add", &b, "t", &p("m.tsv"), "--replace", "-q"]);
    assert_eq!(first, stored());
}

/// Review 4 (REVIEW.md section 14): merging several files with different columns, the types of
/// a table merged into, a genes table checked before the build, a `##FASTA` section without a
/// final newline or with long lines, and what `info` says of a build with genes.
#[test]
fn fourth_review() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let acc = |i: usize| format!("GCF_{i:09}.1");
    let genomes = write_genomes(d, 0..12, "all.tsv");
    let rows = std::fs::read_to_string(p("all.tsv")).unwrap();
    let part = |name: &str, r: std::ops::Range<usize>| std::fs::write(p(name), rows.lines().skip(r.start).take(r.len()).map(|l| format!("{l}\n")).collect::<String>()).unwrap();
    part("g.tsv", 0..3);
    part("g2.tsv", 3..5);
    part("g3.tsv", 5..6);
    let a = p("a.gcz");
    ok(&["build", "-g", &p("g.tsv"), "-o", &a, "-q"]);
    // the rows are in the order of the archive: by accession here
    let export = |t: &str| {
        let text = text_of(&["table", "export", &a, t, "-q"]);
        let (header, rows) = text.split_once('\n').unwrap();
        let mut rows: Vec<&str> = rows.split_inclusive('\n').collect();
        rows.sort_unstable();
        format!("{header}\n{}", rows.concat())
    };

    // B73: each file of a merge changes the columns it has, and only for its own rows
    std::fs::write(p("s.tsv"), format!("accession\tx\ty\tflag\tday\tn\tr\n{}\t1\t10\tt\t2021-03-05\t5\t0.5\n{}\t2\t20\tf\t2021-03-06\t6\t1.5\n{}\t3\t30\tt\t2021-03-07\t7\t2.5\n", acc(0), acc(1), acc(2))).unwrap();
    ok(&["table", "add", &a, "m", &p("s.tsv"), "-q"]);
    std::fs::write(p("f1.tsv"), format!("accession\tx\n{}\t100\n", acc(0))).unwrap();
    std::fs::write(p("f2.csv"), format!("accession,y\n{},200\n", acc(1))).unwrap();
    ok(&["table", "add", &a, "m", &p("f1.tsv"), &p("f2.csv"), "--merge", "-q"]);
    let merged = format!("accession\tx\ty\tflag\tday\tn\tr\n{}\t100\t10\tt\t2021-03-05\t5\t0.5\n{}\t2\t200\tf\t2021-03-06\t6\t1.5\n{}\t3\t30\tt\t2021-03-07\t7\t2.5\n", acc(0), acc(1), acc(2));
    assert_eq!(export("m"), merged);
    // a genome that is new to the table has no value in the columns its file lacks
    std::fs::write(p("f3.tsv"), format!("accession\tx\n{}\t4\n{}\t\n", acc(2), acc(1))).unwrap();
    let before = std::fs::read(&a).unwrap();

    // B74: a column keeps its type, and a value that does not fit is refused, with where it is
    for (column, value, message) in [
        ("flag", "true", "column \"flag\", line 2: \"true\" is not a boolean written t or f"),
        ("day", "2021-3-05", "\"2021-3-05\" is not a date (YYYY-MM-DD)"),
        ("n", "many", "\"many\" is not a number, as the values the archive has for this column are; correct the value, or make the column text with --types n=text"),
        ("r", "high", "\"high\" is not a number"),
    ] {
        std::fs::write(p("bad.tsv"), format!("accession\t{column}\n{}\t{value}\n", acc(0))).unwrap();
        fails(&["table", "add", &a, "m", &p("bad.tsv"), "--merge", "-q"], message);
    }
    assert!(std::fs::read(&a).unwrap() == before);
    assert_eq!(text_of(&["list", &a, "--where", "flag = 1", "-q"]).lines().count(), 2);
    // an empty value in a file that has the column does replace
    ok(&["table", "add", &a, "m", &p("f3.tsv"), "--merge", "-q"]);
    assert_eq!(export("m"), merged.replace("\t3\t30", "\t4\t30").replace("\t2\t200", "\t\t200"));
    // B75: the spelling a number column gives up is told, as when the table was first added
    std::fs::write(p("r.tsv"), format!("accession\tr\tn\n{}\t0.10\t7.5\n", acc(0))).unwrap();
    let o = gcompress(&["table", "add", &a, "m", &p("r.tsv"), "--merge"]);
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(o.status.success() && e.contains("\"0.10\" is written back as 0.1"), "{e}");
    let schema = text_of(&["table", "schema", &a, "m", "-q"]);
    for line in ["x\tinteger\t1", "y\tinteger\t0", "flag\tboolean\t0", "day\tdate\t0", "n\treal\t0", "r\treal\t0"] {
        assert!(schema.lines().any(|l| l == line), "{line}: {schema}");
    }
    // and --types still makes a column text
    std::fs::write(p("bad.tsv"), format!("accession\tn\n{}\tmany\n", acc(0))).unwrap();
    ok(&["table", "add", &a, "m", &p("bad.tsv"), "--merge", "--types", "n=text", "-q"]);

    // B82: a byte order mark before a quoted header; B83: a header that starts like bzip2
    std::fs::write(p("q.csv"), format!("\u{feff}\"accession\",\"n,1\"\n{},4\n", acc(0))).unwrap();
    ok(&["table", "add", &a, "q", &p("q.csv"), "-q"]);
    assert_eq!(export("q"), format!("accession\tn,1\n{}\t4\n", acc(0)));
    std::fs::write(p("bz.tsv"), format!("BZhang_id\tv\n{}\t4\n", acc(0))).unwrap();
    ok(&["table", "add", &a, "bz", &p("bz.tsv"), "-q"]);
    std::fs::write(p("bz1.tsv"), format!("BZh1_id\tv\n{}\t4\n", acc(0))).unwrap();
    ok(&["table", "add", &a, "bz1", &p("bz1.tsv"), "-q"]);
    std::fs::write(p("real.tsv"), b"BZh91AY&SY\x00\x00").unwrap();
    fails(&["table", "add", &a, "bz2", &p("real.tsv"), "-q"], "bzip2-compressed");
    // a quote inside a quoted name
    fails(&["sql", &a, "SELECT \"n\"\"1\" FROM q"], "no such column: n\"1");

    // B77: the genes table is checked by --dry-run and before anything is encoded
    let mut table = String::new();
    for i in 0..6 {
        std::fs::write(p(&format!("{i}.gff")), orf_gff(&genomes[&acc(i)])).unwrap();
        table += &format!("{}\t{}\n", acc(i), p(&format!("{i}.gff")));
    }
    let lines: Vec<&str> = table.lines().collect();
    std::fs::write(p("genes.tsv"), lines[..3].join("\n")).unwrap();
    std::fs::write(p("genes2.tsv"), lines[3..5].join("\n")).unwrap();
    std::fs::write(p("genes3.tsv"), lines[5]).unwrap();
    std::fs::write(p("twice.tsv"), format!("{}\n {}\n", lines[..3].join("\n"), lines[0])).unwrap();
    let b = p("b.gcz");
    for dry in [&["--dry-run"][..], &[]] {
        let build = |genes: &str, profile: &str| [&["build", "-g", &p("g.tsv"), "-o", &b, "--genes", &format!("x={}", p(genes)), "--gene-profile", profile], dry].concat().iter().map(|s| s.to_string()).collect::<Vec<_>>();
        let run = |args: Vec<String>, message: &str| fails(&args.iter().map(|s| s.as_str()).collect::<Vec<_>>(), message);
        run(build("twice.tsv", "ncbi"), &format!("the genes table lists {} twice", acc(0)));
        run(build("genes.tsv", "prodigal"), &format!("the genes of {} ({}) do not fit its genome with --gene-profile prodigal", acc(0), p("0.gff")));
        assert_eq!(std::fs::read_dir(d).unwrap().filter(|e| e.as_ref().unwrap().file_name().to_string_lossy().starts_with("b.")).count(), 0);
    }
    // B84: the genes of a build are no change made to the archive
    ok(&["build", "-g", &p("g.tsv"), "-o", &b, "--genes", &format!("x={}", p("genes.tsv")), "--gene-profile", "ncbi", "-q"]);
    let info = text_of(&["info", &b]);
    assert!(info.lines().any(|l| l.starts_with("Gene set") && l.contains(" build x ")) && !info.contains("earlier catalogues"), "{info}");
    for args in [&["--dry-run"][..], &[]] {
        let append = |genes: &str, profile: &str| [&["append", &b, "-g", &p("g2.tsv"), "--genes", &format!("y={}", p(genes)), "--gene-profile", profile], args].concat().iter().map(|s| s.to_string()).collect::<Vec<_>>();
        let run = |args: Vec<String>, message: &str| fails(&args.iter().map(|s| s.as_str()).collect::<Vec<_>>(), message);
        run(append("genes2.tsv", "prodigal"), &format!("the genes of {} ", acc(3)));
        // a genome of the archive is checked as it is stored
        run(append("genes.tsv", "prodigal"), &format!("the genes of {} ", acc(0)));
    }
    ok(&["append", &b, "-g", &p("g2.tsv"), "-q"]);
    let info = text_of(&["info", &b]);
    assert!(info.contains("of earlier catalogues, from 1 change\n"), "{info}");
    // an append with genes is two: the genomes, then their genes
    ok(&["append", &b, "-g", &p("g3.tsv"), "--genes", &format!("x={}", p("genes3.tsv")), "--gene-profile", "ncbi", "-q"]);
    let info = text_of(&["info", &b]);
    assert!(info.contains("of earlier catalogues, from 3 changes\n"), "{info}");
    ok(&["verify", &b, "-q"]);
    assert_eq!(text_of(&["extract", &b, "--genome", &acc(5), "--files", "gff", "-c", "-q"]), orf_gff(&genomes[&acc(5)]));
    // an archive that marks its representatives and has none says so
    std::fs::write(p("reps.txt"), acc(0)).unwrap();
    ok(&["build", "-g", &p("g.tsv"), "-o", &p("r.gcz"), "--representatives", &p("reps.txt"), "-q"]);
    ok(&["subset", &p("r.gcz"), "--genome", &acc(1), "-o", &p("r1.gcz"), "-q"]);
    assert!(text_of(&["info", &p("r1.gcz")]).contains("no representative genomes: the archive marks them"));
    assert!(!text_of(&["info", &a]).contains("representative genomes"));

    // B81: a ##FASTA section whose last line has no newline; B80: lines longer than can be kept
    let fasta = String::from_utf8(genomes[&acc(0)].clone()).unwrap();
    let seqs: Vec<(String, String)> = fasta[1..].split("\n>").map(|r| (r.lines().next().unwrap().to_string(), r.lines().skip(1).collect::<String>())).collect();
    let section = |width: usize| seqs.iter().map(|(h, s)| format!(">{h}\n{}", s.as_bytes().chunks(width).map(|c| format!("{}\n", std::str::from_utf8(c).unwrap())).collect::<String>())).collect::<String>();
    std::fs::write(p("f.tsv"), format!("{}\t{}\n", acc(0), p("f.gff"))).unwrap();
    for (i, width) in [80, 255, usize::MAX].into_iter().enumerate() {
        let gff = format!("{}##FASTA\n{}", orf_gff(&genomes[&acc(0)]), section(width));
        let gff = gff.strip_suffix('\n').unwrap();
        std::fs::write(p("f.gff"), gff).unwrap();
        let set = format!("f{i}");
        ok(&["genes", "add", &a, &set, &p("f.tsv"), "--profile", "ncbi", "-q"]);
        assert_eq!(text_of(&["extract", &a, "--genome", &acc(0), "--files", "gff", "--set", &set, "-c", "-q"]), gff);
    }
    std::fs::write(p("f.gff"), format!("{}##FASTA\n{}", orf_gff(&genomes[&acc(0)]), section(300))).unwrap();
    fails(&["genes", "add", &a, "wide", &p("f.tsv"), "--profile", "ncbi", "-q"], "the ##FASTA section has lines of 300 letters");
    ok(&["verify", &a, "-q"]);

    // B76: packs that share a reference pack, one at a time within a budget too small for two
    let c = p("c.gcz");
    let small = ["--min-pack-bases", "1", "--max-pack-bases", "1"];
    part("first.tsv", 0..6);
    part("rest.tsv", 6..12);
    ok(&[&["build", "-g", &p("first.tsv"), "-o", &c, "-q"], &small[..]].concat());
    let o = gcompress(&[&["append", &c, "-g", &p("rest.tsv")], &small[..]].concat());
    assert!(o.status.success() && !String::from_utf8_lossy(&o.stderr).contains("(0 with a reference pack"), "{}", String::from_utf8_lossy(&o.stderr));
    let sorted = |budget: &str, threads: &str| {
        let text = text_of(&["-t", threads, "--max-memory", budget, "extract", &c, "--all", "-c", "-q"]);
        let mut records: Vec<&str> = text.split_inclusive('\n').collect();
        records.sort_unstable();
        records.concat()
    };
    let all = sorted("0", "4");
    assert_eq!(all.len(), genomes.values().map(|g| g.len()).sum::<usize>());
    for (budget, threads) in [("1", "4"), ("100K", "4"), ("65M", "8"), ("100M", "2"), ("100M", "1"), ("1", "1")] {
        assert!(all == sorted(budget, threads), "--max-memory {budget}, {threads} threads");
        ok(&["-t", threads, "--max-memory", budget, "verify", &c, "-q"]);
    }
}

/// gCompress is not tied to GTDB: accessions are kept as they are given (a leading `RS_` or
/// `GB_` is part of the name), a taxonomy is any lineage or none, an archive may name its
/// ranks and its column of representatives, and where an accession would be found without a
/// prefix the message says so.
#[test]
fn collections_without_gtdb() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    let files = write_genomes(d, 0..9, &p("gtdb.tsv"));
    let data: Vec<&Vec<u8>> = files.values().collect();
    let paths: Vec<String> = files.keys().map(|a| p(&format!("{a}.fna"))).collect();
    let names = ["RS_7", "GB_sample-1", "mouse.gut.bin.12", "strainX", "iso_2", "iso_3", "bare1", "bare2", "later"];
    let taxa = [
        "Bacteria;Firmicutes;Bacillus;Bacillus subtilis",
        "Bacteria;Firmicutes;Bacillus;Bacillus subtilis",
        "Bacteria; Firmicutes ;Bacillus;Bacillus cereus",
        "Bacteria;Proteobacteria;Vibrio",
        "k__Fungi;p__Asco;g__Candida;sp__Candida x",
        "k__Fungi;p__Asco;g__Candida;sp__Candida x",
        "",
        "",
        "Bacteria;Firmicutes;Bacillus;Bacillus novel",
    ];
    let sorted = |text: String| -> Vec<String> {
        let mut v: Vec<String> = text.lines().map(str::to_string).collect();
        v.sort();
        v
    };
    let row = |i: usize, taxonomy: &str| format!("{}\t{}\t{taxonomy}\n", names[i], paths[i]);
    std::fs::write(p("g.tsv"), (0..8).map(|i| row(i, taxa[i])).collect::<String>()).unwrap();
    let a = p("a.gcz");
    let built = gcompress(&["build", "-g", &p("g.tsv"), "-o", &a]);
    assert!(built.status.success() && !String::from_utf8_lossy(&built.stderr).contains("gcompress order"), "{}", String::from_utf8_lossy(&built.stderr));
    ok(&["verify", &a, "-q"]);

    // accessions: the names given, whole
    let mut listed: Vec<String> = text_of(&["list", &a]).lines().map(str::to_string).collect();
    listed.sort();
    let mut want: Vec<&str> = names[..8].to_vec();
    want.sort();
    assert_eq!(listed, want);
    assert_eq!(&ok(&["extract", &a, "--genome", "RS_7", "-c"]), data[0]);
    assert_eq!(&ok(&["extract", &a, "--genome", " GB_sample-1 ", "-c"]), data[1]);
    for (asked, meant) in [("7", None), ("RS_RS_7", Some("RS_7")), ("GB_strainX", Some("strainX"))] {
        let out = gcompress(&["list", &a, "--genome", asked]);
        let err = String::from_utf8_lossy(&out.stderr).to_string();
        assert!(!out.status.success() && err.contains(&format!("Accession not in the archive: {asked}")), "{err}");
        assert_eq!(err.contains("did you mean"), meant.is_some(), "{err}");
        assert!(meant.is_none_or(|m| err.contains(&format!("did you mean '{m}'"))), "{err}");
    }
    std::fs::write(p("list.txt"), "RS_strainX\nGB_iso_2\n").unwrap();
    fails(&["list", &a, "--list", &p("list.txt")], "did you mean 'strainX'");

    // taxa: the last name of each lineage, a place in it, or a prefix it is written with
    let taxa_of = |args: &[&str]| -> Vec<(String, String)> {
        text_of(&[&["taxa", &a][..], args].concat()).lines().skip(1).map(|l| { let f: Vec<&str> = l.split('\t').collect(); (f[0].to_string(), f[1].to_string()) }).collect()
    };
    let pairs = |v: &[(&str, &str)]| v.iter().map(|(x, y)| (x.to_string(), y.to_string())).collect::<Vec<_>>();
    assert_eq!(taxa_of(&[]), pairs(&[("Bacillus cereus", "1"), ("Bacillus subtilis", "2"), ("Vibrio", "1"), ("sp__Candida x", "2")]));
    assert_eq!(taxa_of(&["-r", "1"]), pairs(&[("Bacteria", "4"), ("k__Fungi", "2")]));
    assert_eq!(taxa_of(&["-r", "4"]), pairs(&[("Bacillus cereus", "1"), ("Bacillus subtilis", "2"), ("sp__Candida x", "2")]));
    assert_eq!(taxa_of(&["-r", "sp"]), pairs(&[("sp__Candida x", "2")]));
    assert_eq!(taxa_of(&["-r", "genus", "--taxon", "k__Fungi"]), pairs(&[("g__Candida", "2")]));
    fails(&["taxa", &a, "-r", "family"], "\"family\" is not a rank of this archive: it has the prefixes g, k, p, sp; a place in the lineage from 1 to 4");
    fails(&["taxa", &a, "-r", "5"], "is not a rank of this archive");
    assert_eq!(sorted(text_of(&["list", &a, "--taxon", "Bacillus"])), ["GB_sample-1", "RS_7", "mouse.gut.bin.12"]);
    let info = text_of(&["info", &a]);
    assert!(line(&info, "Genomes").contains("8 (Bacteria 4, Fungi 2, no taxonomy 2)"), "{info}");
    assert!(line(&info, "Taxa").contains("1 with k__, 1 phylum, 1 genus, 1 with sp__"), "{info}");

    // without names for the ranks, the columns domain to species hold what is written with d__ to s__
    assert_eq!(text_of(&["sql", &a, "--no-header", "SELECT count(*), count(nullif(domain, '')), count(nullif(genus, '')), count(representative) FROM genomes"]), "8\t0\t2\t0\n");

    // an archive that names its ranks and its column of representatives
    std::fs::write(p("reps.txt"), "RS_7\niso_2\n").unwrap();
    let b = p("b.gcz");
    ok(&["build", "-g", &p("g.tsv"), "-o", &b, "-q", "--ranks", "kingdom, phylum,genus,species", "--representative-column", "type_strain", "--representatives", &p("reps.txt")]);
    assert_eq!(
        sorted(text_of(&["list", &b, "--columns", "accession,kingdom,phylum,genus,species,type_strain", "--no-header", "--genome", "RS_7", "--genome", "mouse.gut.bin.12", "--genome", "iso_3", "--genome", "strainX", "--genome", "bare1"])),
        ["RS_7\tBacteria\tFirmicutes\tBacillus\tBacillus subtilis\tyes", "bare1\t\t\t\t\tno", "iso_3\tFungi\tAsco\tCandida\tCandida x\tno", "mouse.gut.bin.12\tBacteria\tFirmicutes\tBacillus\tBacillus cereus\tno", "strainX\tBacteria\tProteobacteria\tVibrio\t\tno"]
    );
    assert_eq!(sorted(text_of(&["list", &b, "--where", "genus = 'Bacillus' AND NOT type_strain"])), ["GB_sample-1", "mouse.gut.bin.12"]);
    assert_eq!(sorted(text_of(&["list", &b, "--representatives"])), ["RS_7", "iso_2"]);
    assert_eq!(text_of(&["sql", &b, "--no-header", "SELECT kingdom, count(*), sum(type_strain) FROM genomes GROUP BY 1 ORDER BY 1"]), "\t2\t0\nBacteria\t4\t1\nFungi\t2\t1\n");
    let schema = text_of(&["table", "schema", &b, "genomes"]);
    assert!(schema.contains("kingdom\ttext\tcatalogue") && schema.contains("type_strain\tboolean\tcatalogue") && !schema.contains("domain\t") && !schema.contains("\nrepresentative\t"), "{schema}");
    let info = text_of(&["info", &b]);
    assert!(info.contains("ranks = kingdom,phylum,genus,species") && line(&info, "Taxa").contains("kingdom 2, phylum 3, genus 3, species 3"), "{info}");
    assert_eq!(text_of(&["taxa", &b, "-r", "Genus"]).lines().skip(1).map(|l| l.split('\t').next().unwrap().to_string()).collect::<Vec<_>>(), ["Bacillus", "Vibrio", "g__Candida"]);
    let none = gcompress(&["list", &b, "--where", "species = 'sp__Candida x'"]);
    assert!(String::from_utf8_lossy(&none.stderr).contains("the column species holds names without their rank prefix: 'Candida x', not 'sp__Candida x'"), "{}", String::from_utf8_lossy(&none.stderr));
    for (ranks, message) in [("kingdom,pack", "is the name of another column"), ("a b", "cannot name a rank"), ("x,X", "is the name of another column"), ("type_strain", "is the name of another column")] {
        fails(&["build", "-g", &p("g.tsv"), "-o", &p("bad.gcz"), "--ranks", ranks, "--representative-column", "type_strain"], message);
        let before = std::fs::read(&b).unwrap();
        fails(&["append", &b, "--ranks", ranks], message);
        assert!(std::fs::read(&b).unwrap() == before && !d.join("bad.gcz").exists());
    }
    fails(&["append", &b, "--representative-column", "md5"], "is the name of another column");
    // the name the column had before it could be named
    fails(&["list", &b, "--where", "species_representative"], "no such column: species_representative; did you mean type_strain?");
    fails(&["list", &a, "--columns", "species_representative"], "did you mean representative?");

    // append: a new species goes beside its genus, whatever the names look like; the ranks can
    // be named anew, and the usual name of the column of representatives given back
    std::fs::write(p("more.tsv"), row(8, taxa[8])).unwrap();
    let dry = gcompress(&["append", &b, "-g", &p("more.tsv"), "--dry-run"]);
    assert!(dry.status.success() && String::from_utf8_lossy(&dry.stderr).contains("would add 1 genomes in 1 packs (1 with a reference pack)"), "{}", String::from_utf8_lossy(&dry.stderr));
    ok(&["append", &b, "-g", &p("more.tsv"), "-q", "--ranks", "domain,phylum,genus,species", "--representative-column", "representative"]);
    assert_eq!(text_of(&["list", &b, "--columns", "accession,domain,species,representative", "--no-header", "--genome", "later", "--genome", "RS_7"]), "RS_7\tBacteria\tBacillus subtilis\tyes\nlater\tBacteria\tBacillus novel\tno\n");
    assert!(!text_of(&["info", &b]).contains("representative_column"));
    assert_eq!(&ok(&["extract", &b, "--genome", "later", "-c"]), data[8]);
    ok(&["verify", &b, "-q"]);

    // files that name genomes with a prefix the archive does not have
    std::fs::write(p("m.tsv"), "accession\tsite\nRS_strainX\tsea\nGB_RS_7\tsoil\niso_2\tlab\nnobody\tx\n").unwrap();
    let added = gcompress(&["table", "add", &b, "m", &p("m.tsv")]);
    let err = String::from_utf8_lossy(&added.stderr).to_string();
    assert!(added.status.success() && err.contains("3 rows for genomes not in the archive were left out") && err.contains("2 of them are in the archive without the prefix of RS_strainX"), "{err}");
    std::fs::write(p("m2.tsv"), "accession\tsite\nGB_strainX\tsea\n").unwrap();
    fails(&["table", "add", &b, "m2", &p("m2.tsv")], "strainX is there: prefixes such as that of GB_strainX are not removed");
    std::fs::write(p("reps2.txt"), "RS_strainX\n").unwrap();
    fails(&["append", &b, "--representatives", &p("reps2.txt")], "strainX is there");
    fails(&["build", "-g", &p("g.tsv"), "-o", &p("bad.gcz"), "--representatives", &p("reps2.txt")], "strainX is there");
    std::fs::write(p("t.nwk"), "((RS_RS_7:1,GB_iso_2:1):1,RS_bare1:1);").unwrap();
    let o = gcompress(&["order", "-g", &p("g.tsv"), "--tree", &p("t.nwk"), "-o", &p("order.txt"), "--min-group", "2"]);
    let err = String::from_utf8_lossy(&o.stderr).to_string();
    assert!(o.status.success() && err.contains("None of the 3 tree leaves is an accession of the genome table") && err.contains("are not removed"), "{err}");
    assert_eq!(sorted(std::fs::read_to_string(p("order.txt")).unwrap()), want);

    // no taxonomy at all: `build` says what `order` is for, and is quiet when given an order
    std::fs::write(p("none.tsv"), (0..8).map(|i| row(i, "")).collect::<String>()).unwrap();
    let c = p("c.gcz");
    let built = gcompress(&["build", "-g", &p("none.tsv"), "-o", &c]);
    assert!(built.status.success() && String::from_utf8_lossy(&built.stderr).contains("No genome has a taxonomy and no order is given"), "{}", String::from_utf8_lossy(&built.stderr));
    ok(&["order", "-g", &p("none.tsv"), "-o", &p("o2.txt"), "-q"]);
    // the options that set which groups are ordered; the names they had are gone
    ok(&["order", "-g", &p("none.tsv"), "-o", &p("o3.txt"), "-q", "--min-group", "3", "--min-group-bases", "0"]);
    assert_eq!(std::fs::read(p("o2.txt")).unwrap(), std::fs::read(p("o3.txt")).unwrap());
    let help = text_of(&["order", "--help"]);
    assert!(help.contains("--min-group <") && help.contains("--min-group-bases <") && !help.contains("min-species"), "{help}");
    for old in ["--min-species", "--min-species-bases"] {
        fails(&["order", "-g", &p("none.tsv"), "-o", &p("o3.txt"), old, "3"], &format!("unexpected argument '{old}'"));
    }
    let built = gcompress(&["build", "-g", &p("none.tsv"), "-o", &c, "--force", "--order", &p("o2.txt")]);
    assert!(built.status.success() && !String::from_utf8_lossy(&built.stderr).contains("No genome has a taxonomy"), "{}", String::from_utf8_lossy(&built.stderr));
    let info = text_of(&["info", &c]);
    assert!(line(&info, "Genomes").contains('8') && line(&info, "Taxa").contains("none: no genome has a taxonomy"), "{info}");
    let none = gcompress(&["taxa", &c]);
    assert!(none.status.success() && none.stdout == b"taxon\tgenomes\tpacks\n" && String::from_utf8_lossy(&none.stderr).contains("None of the 8 genomes selected has a name at that rank"), "{}", String::from_utf8_lossy(&none.stderr));
    fails(&["taxa", &c, "-r", "1"], "the genomes of this archive have no taxonomy");
    ok(&["verify", &c, "-q"]);
}

/// A table's column that shares its name with a column of the archive, or of another table, has
/// another name where all columns are shown together. Every command that brings this about says
/// so, and so does a query that found nothing because it read the archive's column.
#[test]
fn renamed_table_columns_are_told() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    write_genomes(d, 0..4, &p("g.tsv"));
    let table = |head: &str, row: &dyn Fn(usize) -> String| format!("accession\t{head}\n{}", (0..4).map(|i| format!("GCF_{i:09}.1\t{}\n", row(i))).collect::<String>());
    std::fs::write(p("own.tsv"), table("representative\tgenus\tnote", &|i| format!("{}\tmine\tn{i}", if i == 1 { "t" } else { "f" }))).unwrap();
    std::fs::write(p("b.tsv"), table("note", &|i| format!("b{i}"))).unwrap();
    std::fs::write(p("plain.tsv"), table("site", &|i| format!("s{i}"))).unwrap();
    std::fs::write(p("counts.tsv"), table("genes", &|_| "5".to_string())).unwrap();
    // the messages about names, of a command that works
    let told = |args: &[&str]| -> Vec<String> {
        let out = gcompress(args);
        let err = String::from_utf8_lossy(&out.stderr).to_string();
        assert!(out.status.success(), "{args:?}: {err}");
        err.lines().filter(|l| l.contains("another name")).map(|l| l.split_once("WARN: ").unwrap().1.to_string()).collect()
    };
    let own = "Table own: 2 columns have another name in --where, `list --columns` and SQL's genomes, where the archive has its own column of the same name: representative is own_representative, genus is own_genus.";
    let (a, own_arg) = (p("a.gcz"), format!("own={}", p("own.tsv")));
    assert_eq!(told(&["build", "-g", &p("g.tsv"), "-o", &a, "--dry-run", "--table", &own_arg]), [own]);
    assert_eq!(told(&["build", "-g", &p("g.tsv"), "-o", &p("t.gcz"), "--table", &own_arg]), [own]);
    assert!(told(&["build", "-g", &p("g.tsv"), "-o", &a]).is_empty());
    assert_eq!(told(&["append", &a, "--dry-run", "--table", &own_arg]), [own]);
    assert!(told(&["table", "add", &a, "plain", &p("plain.tsv")]).is_empty());
    assert_eq!(told(&["table", "add", &a, "own", &p("own.tsv")]), [own]);

    // a query that reads the archive's column and finds nothing
    let hint = "representative is the archive's own column here, and that of table own is own_representative";
    fails(&["list", &a, "--where", "representative"], hint);
    let says = |q: &str| String::from_utf8_lossy(&gcompress(&["sql", &a, q]).stderr).contains("is the archive's own column here");
    assert!(says("SELECT accession FROM genomes WHERE Representative"));
    // none for the table by its own name, its column by the name it has, or another cause
    for q in ["SELECT accession FROM own WHERE representative AND note = 'x'", "SELECT accession FROM genomes WHERE own_genus = 'x'", "SELECT accession FROM genomes WHERE bases < 0 ORDER BY bases"] {
        assert!(!says(q), "{q}");
    }
    assert_eq!(text_of(&["list", &a, "--where", "own_representative"]), "GCF_000000001.1\n");
    // the table itself keeps its names
    assert!(text_of(&["table", "export", &a, "own"]).starts_with("accession\trepresentative\tgenus\tnote\n"));

    // a second table can change the name of a column stored earlier; once told, not again
    let other = |t: &str, now: &str| format!("Table {t}: 1 column {now}has another name in --where, `list --columns` and SQL's genomes, where another table has a column of the same name: note is {t}_note.");
    assert_eq!(told(&["table", "add", &a, "b", &p("b.tsv")]), [other("own", "now "), other("b", "")]);
    assert!(told(&["append", &a, "--meta", "x=1"]).is_empty());
    fails(&["list", &a, "--columns", "note"], "did you mean own_note, b_note?");
    fails(&["list", &a, "--where", "note = 'n1'"], "did you mean own_note, b_note?");
    // a name given to a rank, and the column `genes` that genes bring
    let ranked = told(&["append", &a, "--ranks", "domain,site"]);
    assert!(ranked.len() == 1 && ranked[0].starts_with("Table plain: 1 column now has") && ranked[0].ends_with("site is plain_site."), "{ranked:?}");
    assert!(told(&["table", "add", &a, "counts", &p("counts.tsv")]).is_empty());
    std::fs::write(p("g.gff"), "##gff-version 3\nctg1\tX\trRNA\t3\t60\t.\t+\t.\tID=r\n").unwrap();
    std::fs::write(p("genes.tsv"), format!("GCF_000000000.1\t{}\n", p("g.gff"))).unwrap();
    let with_genes = told(&["genes", "add", &a, "x", &p("genes.tsv"), "--profile", "gff"]);
    assert!(with_genes.len() == 1 && with_genes[0].ends_with("genes is counts_genes."), "{with_genes:?}");
}

/// `order` without a tree: species beside the ones they resemble, in their genus, from one genome
/// of each, and genomes within a species as before.
#[test]
fn order_places_lineages_by_similarity() {
    let dir = tempfile::tempdir().unwrap();
    let p = |n: &str| dir.path().join(n).to_str().unwrap().to_string();
    let mut seed = 77u64;
    let pool = random_seq(400_000, &mut seed);
    // a genome is a window of 60,000 bases: near windows share much
    let row = |name: &str, at: usize, taxonomy: &str| {
        std::fs::write(p(name), [&b">c\n"[..], &pool[at..at + 60_000], b"\n"].concat()).unwrap();
        format!("{name}\t{}\t{taxonomy}\t60000\n", p(name))
    };
    let rows = [
        row("b2", 100_000, "x;B;two"),
        row("a1", 0, "x;A;one"),
        row("a2", 40_000, "x;A;two"),
        row("a3", 20_000, "x;A;three"),
        row("a4", 21_000, "x;A;three"),
        row("b1", 80_000, "x;B;one"),
        row("c1", 61_000, "x;C;one"),
        row("c2", 90_000, "x;C;one"),
        row("c3", 62_000, "x;C;one"),
        // only one genome of a group too small to be ordered is read, the middle one by size
        format!("d1\t{}\tx;D;one\t50\n", p("missing")),
        row("d2", 300_000, "x;D;one"),
    ];
    std::fs::write(p("g.tsv"), rows.concat()).unwrap();
    let order = |args: &[&str]| -> Vec<String> {
        ok(&[&["order", "-g", &p("g.tsv"), "-o", &p("o.txt"), "-q"][..], args].concat());
        std::fs::read_to_string(p("o.txt")).unwrap().lines().map(str::to_string).collect()
    };
    let o = order(&[]);
    let place = |a: &str| o.iter().position(|x| x == a).unwrap();
    let near = |a: &str, b: &str| place(a).abs_diff(place(b));
    // 0, 20,000 and 40,000 in genus A, though "three" sorts between "one" and "two"
    assert_eq!((near("a1", "a2"), near("a3", "a4")), (3, 1), "{o:?}");
    assert_eq!(near("b1", "b2"), 1, "a genus stays whole: {o:?}");
    assert_eq!((near("c1", "c3"), near("c1", "c2") + near("c3", "c2")), (1, 3), "within the species: {o:?}");
    assert_eq!(o.len(), 11);
    // the same whatever the number of threads and the order of the table
    let mut shuffled = rows.clone();
    shuffled.reverse();
    std::fs::write(p("g.tsv"), shuffled.concat()).unwrap();
    assert_eq!(order(&["-t", "1"]), o);
    // an order that `build` takes
    std::fs::write(p("g.tsv"), rows.iter().filter(|r| !r.starts_with("d1")).cloned().collect::<String>()).unwrap();
    ok(&["build", "-g", &p("g.tsv"), "--order", &p("o.txt"), "-o", &p("a.gcz"), "-q"]);
    ok(&["verify", &p("a.gcz"), "-q"]);
    // with a tree no group is read for its place; one in no tree follows by taxonomy
    std::fs::write(p("g.tsv"), rows.concat()).unwrap();
    std::fs::write(p("t.nwk"), "((b1:1,a2:1):1,a1:1);").unwrap();
    assert_eq!(order(&["--tree", &p("t.nwk"), "--min-group-bases", "1000000"]), ["b1", "a2", "a1", "a3", "a4", "b2", "c1", "c2", "c3", "d1", "d2"]);
}
