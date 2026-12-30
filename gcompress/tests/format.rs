//! The on-disk format, pinned (review U13): `tests/data/fixture.gcz`, made by an earlier build
//! with `tests/data/make_fixture.sh`, must still open and decode to the digests in
//! `tests/data/fixture.tsv`: every genome's FASTA, every gene file of both gene sets, and the
//! metadata table. A change to the codec, the containers or the gene and table formats that
//! makes existing archives unreadable, or decode to anything else, fails here.
//!
//! For a deliberate format change, make the fixture again and write its digests with
//! `GCOMPRESS_FIXTURE_BLESS=1 cargo test --release --test format`, which first checks every
//! genome against the MD5 of its input file (`tests/data/fixture_inputs.md5`).

use gcompress::archive::Archive;
use gcompress::genes::Want;
use gcompress::table::LoadedTable;
use md5::{Digest, Md5};
use std::collections::BTreeMap;
use std::path::PathBuf;
use std::sync::Mutex;

fn data(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name)
}

fn md5_hex(bytes: &[u8]) -> String {
    Md5::digest(bytes).iter().map(|b| format!("{b:02x}")).collect()
}

/// What the fixture decodes to: one line per item, `kind<TAB>name<TAB>md5`.
fn digests(ar: &Archive) -> Vec<String> {
    let mut out = vec![format!("archive\tgenomes {} packs {} referencing {}", ar.catalog.genomes.len(), ar.catalog.packs.len(), ar.catalog.packs.iter().filter(|p| p.ref_pack.is_some()).count())];
    // genomes, decoded with every MD5 checked against the catalogue
    let ids: Vec<u32> = (0..ar.catalog.genomes.len() as u32).collect();
    let fasta: Mutex<BTreeMap<String, Vec<u8>>> = Mutex::new(BTreeMap::new());
    ar.par_for_each(&ids, true, |g, d| {
        fasta.lock().unwrap().insert(g.accession.clone(), std::mem::take(d));
        Ok(())
    })
    .unwrap_or_else(|e| panic!("the fixture's genomes no longer decode as they were written: {e:#}"));
    let fasta = fasta.into_inner().unwrap();
    for (acc, d) in &fasta {
        out.push(format!("genome\t{acc}\t{}", md5_hex(d)));
    }
    // the gene files of every gene set
    for set in &ar.catalog.gene_sets {
        for acc in fasta.keys() {
            match ar.gene_files(acc, Some(&set.name), Want::ALL) {
                Ok(f) => {
                    for (kind, bytes) in [("gff", &f.gff), ("genes", &f.fna), ("proteins", &f.faa)] {
                        out.push(format!("{kind}\t{}/{acc}\t{}", set.name, md5_hex(bytes)));
                    }
                }
                Err(e) if format!("{e}").contains("has no genes") => {}
                Err(e) => panic!("{acc} in gene set {}: {e:#}", set.name),
            }
        }
    }
    // each table, as `table export` would write its values
    for entry in &ar.catalog.tables {
        let t = LoadedTable::load(ar, entry).unwrap();
        let mut text = String::new();
        for &row in t.live_rows() {
            for c in 0..t.n_columns() {
                t.column(c).unwrap().write_text(row as usize, &mut text);
                text.push(if c + 1 == t.n_columns() { '\n' } else { '\t' });
            }
        }
        out.push(format!("table\t{}\t{}", entry.name, md5_hex(text.as_bytes())));
    }
    out
}

#[test]
fn fixture_decodes_as_when_it_was_made() {
    let ar = Archive::open(&data("fixture.gcz")).expect("the fixture no longer opens: the format has changed");
    let got = digests(&ar);
    if std::env::var_os("GCOMPRESS_FIXTURE_BLESS").is_some() {
        // every genome is its input file
        let inputs = std::fs::read_to_string(data("fixture_inputs.md5")).unwrap();
        for line in inputs.lines() {
            let (md5, file) = line.split_once("  ").unwrap();
            let acc = file.trim_end_matches(".fna");
            assert!(got.contains(&format!("genome\t{acc}\t{md5}")), "{acc} does not decode to its input");
        }
        std::fs::write(data("fixture.tsv"), got.join("\n") + "\n").unwrap();
        return;
    }
    let want = std::fs::read_to_string(data("fixture.tsv")).unwrap();
    let want: Vec<&str> = want.lines().collect();
    let differ: Vec<String> = want.iter().zip(&got).filter(|(w, g)| *w != g).map(|(w, g)| format!("  want {w}\n  got  {g}")).collect();
    assert!(differ.is_empty() && want.len() == got.len(), "the fixture decodes differently ({} of {} lines; {} expected):\n{}", differ.len(), got.len(), want.len(), differ.join("\n"));
}

/// The gene files of a stream are those of the batch call: each genome once, those without genes
/// left out. A stream that is dropped early stops.
#[test]
fn gene_files_as_a_stream() {
    let ar = std::sync::Arc::new(Archive::open(&data("fixture.gcz")).unwrap());
    let ids: Vec<u32> = (0..ar.catalog.genomes.len() as u32).collect();
    assert!(ar.stream_gene_files(ids.clone(), Some("nothing"), Want::ALL, false).is_err());
    for set in &ar.catalog.gene_sets {
        let bytes = |f: gcompress::genes::Files| [f.gff, f.fna, f.faa];
        let batch: BTreeMap<String, _> = ar.gene_files_of(&ids, Some(&set.name), Want::ALL).unwrap().into_iter().map(|(a, f)| (a, bytes(f))).collect();
        for verify in [false, true] {
            let streamed: Vec<_> = ar.stream_gene_files(ids.clone(), Some(&set.name), Want::ALL, verify).unwrap().map(|r| r.map(|(a, f)| (a, bytes(f))).unwrap()).collect();
            assert!(!batch.is_empty() && streamed.len() == batch.len(), "{}", set.name);
            assert_eq!(streamed.into_iter().collect::<BTreeMap<_, _>>(), batch, "{}", set.name);
        }
        let mut some = ar.stream_gene_files(ids.clone(), Some(&set.name), Want::ALL, false).unwrap();
        assert!(some.next().unwrap().is_ok());
    }
}

/// Gene blobs of the generic profile: version 4, which is no longer written, and version 6. The
/// files are as given, and their checksums those of the build that stored them.
#[test]
fn gff_gene_blobs() {
    for (name, transcripts) in [("genes_v4", 0), ("genes_v6", 2)] {
        let ar = std::sync::Arc::new(Archive::open(&data(&format!("{name}.gcz"))).unwrap());
        let (_, f) = ar.stream_gene_files(vec![0], None, Want { rna: true, ..Want::ALL }, true).unwrap().next().unwrap().unwrap();
        assert_eq!(String::from_utf8(f.gff).unwrap(), std::fs::read_to_string(data(&format!("{name}.gff"))).unwrap());
        assert_eq!(f.rna.split(|&b| b == b'\n').filter(|l| l.starts_with(b">")).count(), transcripts, "{name}");
        assert!(f.fna.starts_with(b">lcl|c1_cds_") && f.faa.starts_with(b">lcl|c1_prot_"), "{name}");
    }
}
