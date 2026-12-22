use gcompress::archive::*;
use gcompress::plan::*;
fn seq(n: usize, mut s: u64) -> Vec<u8> { (0..n).map(|_| { s ^= s << 13; s ^= s >> 7; s ^= s << 17; b"ACGT"[(s % 4) as usize] }).collect() }
fn gen(d: &std::path::Path, k: usize) -> InputGenome {
    let p = d.join(format!("G{k}.fna")); let mut b = b">c\n".to_vec(); let mut s = seq(20000, 7); s[k * 10] = b'N'; b.extend(s); b.push(b'\n'); std::fs::write(&p, b).unwrap();
    InputGenome { accession: format!("G{k}"), path: p.display().to_string(), taxonomy: "d__B;g__G;s__G a".into(), est_bases: 20000 }
}
fn opts() -> BuildOptions { BuildOptions { verify: true, ..Default::default() } }
/// a reference pack that has a reference itself
#[test]
fn chained_reference() {
    let t = tempfile::tempdir().unwrap(); let d = t.path(); let a = d.join("a.gcz");
    build_archive(&[gen(d, 1)], &[vec![0]], &a, &opts()).unwrap();
    append_archive(&a, &[gen(d, 2)], &[vec![0]], &[Some(0)], &opts(), &AppendOptions::default()).unwrap();
    let r = append_archive(&a, &[gen(d, 3)], &[vec![0]], &[Some(1)], &opts(), &AppendOptions::default());
    println!("append: {:?}", r.as_ref().map(|s| s.build.n_genomes));
    println!("open: {:?}", Archive::open(&a).err());
    println!("repair: {:?}", repair_archive(&a));
}
#[test]
fn duplicate_accession_and_range() {
    let t = tempfile::tempdir().unwrap(); let d = t.path(); let a = d.join("a.gcz");
    let r = build_archive(&[gen(d, 1), gen(d, 1)], &[vec![0, 1]], &a, &opts()); println!("dup build: {:?}", r.map(|s| s.n_genomes));
    let r = std::panic::catch_unwind(|| append_archive(&a, &[gen(d, 3)], &[vec![0]], &[Some(9)], &opts(), &AppendOptions::default()).map(|_| ()));
    println!("ref out of range: {:?}", r.map_err(|_| "panic"));
    println!("{:?} trailing", Archive::open(&a).map(|a| a.trailing_bytes));
}
