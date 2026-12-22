use gcompress::{archive::plan_append, catalog::*, plan::*};
use std::{collections::HashMap, time::Instant};
fn main() {
    let t = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli";
    for n in [10_000usize, 20_000, 40_000] {
        for old in [0usize, 1] {
            let cat = Catalog { taxa: vec![t.into()], packs: vec![PackEntry { n_genomes: 1, raw_bytes: 5_000_000, ..Default::default() }],
                genomes: (0..old).map(|i| GenomeEntry { accession: format!("OLD{i}"), seq_len: 5_000_000, ..Default::default() }).collect(), ..Default::default() };
            let g: Vec<InputGenome> = (0..n).map(|i| InputGenome { accession: format!("N{i}"), path: String::new(), taxonomy: t.into(), est_bases: 5_000_000 }).collect();
            let mut ord: HashMap<String, usize> = g.iter().enumerate().map(|(i, g)| (g.accession.clone(), i)).collect();
            if old == 1 { ord.insert("OLD0".into(), n); }
            let t0 = Instant::now();
            let (p, r) = plan_append(&cat, &HashMap::new(), &g, Some(&ord), &PlanOptions::default());
            println!("new {n} old {old}: {:.2} s, {} packs, {} refs", t0.elapsed().as_secs_f64(), p.len(), r.iter().flatten().count());
        }
    }
}
