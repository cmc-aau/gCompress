// old walk against the patched plan_append on random orders
use gcompress::{archive::plan_append, catalog::*, plan::*}; use std::collections::HashMap;
fn main() {
    let mut s = 12345u64; let mut r = |n: usize| { s ^= s << 13; s ^= s >> 7; s ^= s << 17; (s % n as u64) as usize };
    let taxa: Vec<String> = (0..4).map(|i| format!("d__B;p__P;c__C;o__O;f__F;g__G{};s__s{i}", i / 2)).collect();
    let mut h = 0u64;
    for _ in 0..3000 {
        let np = 1 + r(5);
        let packs: Vec<PackEntry> = (0..np).map(|i| PackEntry { n_genomes: 99, raw_bytes: 1000, ref_pack: if i > 0 && r(4) == 0 { Some(0) } else { None }, ..Default::default() }).collect();
        let genomes: Vec<GenomeEntry> = (0..r(20)).map(|i| GenomeEntry { accession: format!("O{i}"), taxon: r(4) as u32, pack: r(np) as u32, seq_len: 1 + r(50) as u64, ..Default::default() }).collect();
        let new: Vec<InputGenome> = (0..r(20)).map(|i| InputGenome { accession: format!("N{i}"), path: String::new(), taxonomy: taxa[r(4)].clone(), est_bases: 10 }).collect();
        let mut names: Vec<String> = genomes.iter().map(|g| g.accession.clone()).chain(new.iter().map(|g| g.accession.clone())).filter(|_| r(5) > 0).collect();
        for i in (1..names.len()).rev() { names.swap(i, r(i + 1)); }
        let ord: HashMap<String, usize> = names.into_iter().enumerate().map(|(i, n)| (n, i)).collect();
        let cat = Catalog { taxa: taxa.clone(), packs, genomes, ..Default::default() };
        let p = plan_append(&cat, &HashMap::new(), &new, Some(&ord), &PlanOptions { min_pack_bases: 1, max_pack_bases: 1000, ..Default::default() });
        for b in format!("{p:?}").bytes() { h = h.wrapping_mul(1099511628211).wrapping_add(b as u64); }
    }
    println!("plans hash {h:x}");
}
