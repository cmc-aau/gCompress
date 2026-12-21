//! Review probe (scratch copy only): what public library functions do with bad arguments.
//! `GCZ` names an archive with tables and genes.

use gcompress::archive::{Archive, GeneReader, Region};
use gcompress::catalog::{Catalog, GenomeEntry};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::Arc;

fn probe<T: std::fmt::Debug>(name: &str, f: impl FnOnce() -> T) {
    let t0 = std::time::Instant::now();
    let r = catch_unwind(AssertUnwindSafe(f));
    if t0.elapsed().as_secs_f64() > 1.0 {
        println!("SLOW   {name}: {:.1} s", t0.elapsed().as_secs_f64());
    }
    match r {
        Ok(v) => {
            let s = format!("{v:?}");
            println!("ok     {name}: {}", s.chars().take(110).collect::<String>());
        }
        Err(e) => {
            let msg = e.downcast_ref::<String>().cloned().or_else(|| e.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_default();
            println!("PANIC  {name}: {}", msg.chars().take(110).collect::<String>());
        }
    }
}

fn err<T>(r: anyhow::Result<T>) -> String {
    match r {
        Ok(_) => "Ok".into(),
        Err(e) => format!("Err({e:#})"),
    }
}

#[test]
fn bad_arguments() {
    std::panic::set_hook(Box::new(|_| {}));
    let path = std::env::var("GCZ").expect("GCZ");
    let ar = Arc::new(Archive::open(path.as_ref()).unwrap());
    let n = ar.catalog.genomes.len() as u32;
    probe("read_pack_bytes(999)", || err(ar.read_pack_bytes(999)));
    probe("read_pack_index(999)", || err(ar.read_pack_index(999)));
    probe("read_pack_header(999)", || err(ar.read_pack_header(999)));
    probe("decode_pack(999)", || err(ar.decode_pack(999)));
    probe("pack_symbols(u32::MAX)", || err(ar.pack_symbols(u32::MAX)));
    probe("decode_pack_subset(0, Some(&[999]))", || err(ar.decode_pack_subset(0, Some(&[999]))));
    probe("decode_pack(0).render_genome(999)", || err(ar.decode_pack(0).and_then(|d| d.render_genome(999, &mut Vec::new()))));
    probe("par_for_each(&[n])", || err(ar.par_for_each(&[n], false, |_, _| Ok(()))));
    probe("stream(vec![n]).count()", || ar.stream(vec![n], false).map(|g| g.is_ok()).collect::<Vec<_>>());
    probe("stream(vec![0, n]) items", || ar.stream(vec![0, n], false).map(|g| g.is_ok()).collect::<Vec<_>>());
    probe("genome(\"\")", || err(ar.genome("")));
    probe("copy_to(&[n])", || err(ar.copy_to(&[n], "/nonexistent/x.gcz".as_ref(), "")));
    probe("GeneReader::new(set 99)", || {
        GeneReader::new(&ar, 99, &[0]);
    });
    probe("GeneReader::new(id n)", || {
        GeneReader::new(&ar, 0, &[n]);
    });
    probe("gene_files unknown set", || err(ar.gene_files(&ar.catalog.genomes[0].accession, Some("nope"), gcompress::genes::Want::ALL)));
    let acc = ar.catalog.genomes[0].accession.clone();
    let contig = String::from_utf8_lossy(ar.read_pack_index(ar.catalog.genomes[0].pack).unwrap().contigs(ar.catalog.genomes[0].index as usize).unwrap().unwrap()[0].name()).into_owned();
    for range in [Some((0, 0)), Some((5, 2)), Some((1, u64::MAX)), Some((u64::MAX, u64::MAX))] {
        probe(&format!("fetch_regions range {range:?}"), || err(ar.fetch_regions(&[Region { accession: acc.clone(), contig: contig.clone(), range }]).remove(0)));
    }
    probe("fetch_regions(&[])", || ar.fetch_regions(&[]).len());
    probe("contigs(999) of a pack index", || err(ar.read_pack_index(0).and_then(|i| i.contigs(999).map(|c| c.map(|v| v.len())))));
    if let Some(e) = ar.catalog.tables.first() {
        let t = gcompress::table::LoadedTable::load(&ar, e).unwrap();
        probe("LoadedTable::column(99)", || err(t.column(99).map(|_| ())));
        probe("LoadedTable::column_name(99)", || t.column_name(99).to_string());
        probe("Column::cell(row 10^6)", || format!("{:?}", t.column(1).unwrap().cell(1_000_000)));
    }
    #[cfg(feature = "sql")]
    {
        let view = Arc::new(gcompress::table::GenomeView::new(ar.clone()).unwrap());
        let sql = gcompress::sql::Sql::open(view.clone(), None).unwrap();
        probe("Sql::ids_where(\"1) UNION SELECT 99999999 --\")", || format!("{:?}", sql.ids_where("1) UNION SELECT 99999999 --").map(|v| v.len())));
        probe("Sql::ids_where(\"0) UNION SELECT -1 --\")", || format!("{:?}", sql.ids_where("0) UNION SELECT -1 --")));
        probe("Sql::open(ids=[n]) + SELECT accession", || {
            let s = gcompress::sql::Sql::open(view.clone(), Some(vec![n])).unwrap();
            err(s.first_column("SELECT accession FROM genomes"))
        });
    }
}

#[test]
fn bad_parameters() {
    std::panic::set_hook(Box::new(|_| {}));
    use gcompress::order::{order_cluster, sketch_fasta, OrderParams};
    use gcompress::plan::{plan_packs, InputGenome, PlanOptions};
    let fa = b">a\nACGTACGTACGTACGTACGTACGTACGTACGT\n";
    for (k, sketch) in [(0u32, 10usize), (32, 10), (21, 0)] {
        probe(&format!("order::sketch_fasta k={k} sketch={sketch}"), || sketch_fasta(fa, &OrderParams { k, sketch, leaf_max: 10 }).len());
    }
    let g = |i: usize, bases: u64| InputGenome { accession: format!("GCF_{i}.1"), path: "/nonexistent".into(), taxonomy: "d__B;s__X y".into(), est_bases: bases };
    let genomes: Vec<InputGenome> = (0..5).map(|i| g(i, 1000)).collect();
    probe("plan_packs min=0 max=0", || plan_packs(&genomes, None, &PlanOptions { min_pack_bases: 0, max_pack_bases: 0, representatives: Default::default() }).len());
    probe("plan_packs est_bases=u64::MAX", || plan_packs(&[g(0, u64::MAX), g(1, u64::MAX)], None, &PlanOptions::default()).len());
    probe("build_archive pack index out of range", || {
        let d = tempfile::tempdir().unwrap();
        err(gcompress::archive::build_archive(&genomes, &[vec![7]], &d.path().join("x.gcz"), &Default::default()))
    });
    probe("build_archive no genomes", || {
        let d = tempfile::tempdir().unwrap();
        let p = d.path().join("x.gcz");
        let r = err(gcompress::archive::build_archive(&[], &[], &p, &Default::default()));
        format!("{r}; opens: {}", err(Archive::open(&p)))
    });
    probe("table::format_date(i64::MAX)", || gcompress::table::format_date(i64::MAX));
    probe("table::format_date(i64::MIN)", || gcompress::table::format_date(i64::MIN));
    probe("timestamp::utc_iso(u64::MAX)", || gcompress::timestamp::utc_iso(u64::MAX));
    probe("timestamp::parse(9999-12-31T23:59:60Z)", || gcompress::timestamp::parse("9999-12-31T23:59:60Z"));
    probe("tar::header(size u64::MAX)", || err(gcompress::tar::header("a", u64::MAX, u64::MAX)));
    probe("tar::trailer(u64::MAX)", || gcompress::tar::trailer(u64::MAX));
    probe("catalog::nested_dir(\"\u{c0}B_000000000.1\")", || gcompress::catalog::nested_dir("\u{c0}B_000000000.1"));
    probe("fasta::tag_headers(empty)", || gcompress::fasta::tag_headers(b"", b"").len());
    probe("pack::encode_pack(&[])", || err(gcompress::pack::encode_pack(&[], &Default::default()).and_then(|(b, ..)| gcompress::pack::decode_pack(&b).map(|d| d.n_genomes()))));
    probe("md5mb::md5_many(&[])", || gcompress::md5mb::md5_many(&[]).len());
    probe("genes::contigs_of(b\"\")", || gcompress::genes::contigs_of(b"").len());
    probe("Region \"a:b:99999999999999999999-5\"", || err("a:b:99999999999999999999-5".parse::<Region>()));
    probe("varint Reader count(0) on empty", || err(gcompress::varint::Reader::new(&[]).count(0)));
    probe("par_budgeted budget 0", || err(gcompress::archive::par_budgeted(&[1u64, 2, 3], Some(0), |&c| c, |_| Ok(()))));
    probe("repair_archive(/etc/hostname)", || err(gcompress::archive::repair_archive("/etc/hostname".as_ref())));
    let sk: Vec<Vec<u64>> = (0..4).map(|i| vec![i, i + 1, i + 9]).collect();
    probe("order_cluster leaf_max=1 (2 ids)", || order_cluster(&[0, 1], &sk, &OrderParams { k: 21, sketch: 3, leaf_max: 2 }).len());
}

/// Stack overflow is not a panic: run alone (`--ignored`), it kills the test process.
#[test]
#[ignore]
fn order_cluster_leaf_max_zero() {
    use gcompress::order::{order_cluster, OrderParams};
    let sk: Vec<Vec<u64>> = (0..4).map(|i| vec![i, i + 1, i + 9]).collect();
    println!("{:?}", order_cluster(&[0, 1, 2, 3], &sk, &OrderParams { k: 21, sketch: 3, leaf_max: 0 }));
}

/// The cost of one `Catalog::lookup` on a catalogue the size of GTDB R232.
#[test]
fn lookup_cost() {
    let n = 901_341u32;
    let c = Catalog {
        taxa: vec!["d__B;s__X y".into()],
        genomes: (0..n).map(|i| GenomeEntry { accession: format!("GC{}_{:09}.{}", if i % 3 == 0 { 'A' } else { 'F' }, i * 37 % 999_999_937, 1 + i % 3), ..Default::default() }).collect(),
        ..Default::default()
    };
    let last = c.genomes[n as usize - 1].accession.clone();
    let mid = c.genomes[n as usize / 2].accession.clone();
    let t = std::time::Instant::now();
    let reps = 200;
    for _ in 0..reps {
        assert!(c.lookup(&[&last])[0].is_some());
        assert!(c.lookup(&[&mid])[0].is_some());
        assert!(c.lookup(&["GCF_none"])[0].is_none());
    }
    let per = t.elapsed().as_secs_f64() / (3.0 * reps as f64);
    let t = std::time::Instant::now();
    let idx = c.accession_index();
    let build = t.elapsed().as_secs_f64();
    let t = std::time::Instant::now();
    let mut hits = 0;
    for g in c.genomes.iter().step_by(9) {
        hits += idx.contains_key(g.accession.as_str()) as usize;
    }
    let per_idx = t.elapsed().as_secs_f64() / hits as f64;
    println!("lookup of one accession among {n}: {:.2} ms; accession_index: built in {:.0} ms, then {:.0} ns per lookup", per * 1e3, build * 1e3, per_idx * 1e9);
}
