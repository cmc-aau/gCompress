//! Input genome table and the packing plan (which genomes are compressed together).

use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use std::collections::HashMap;
use std::io::{BufRead, BufReader};
use std::path::Path;

#[derive(Clone, Debug)]
pub struct InputGenome {
    pub accession: String,
    pub path: String,
    pub taxonomy: String,
    /// Genome size in bp (4th column), or an estimate from the file size.
    pub est_bases: u64,
}

/// Read a TSV with columns: accession, path to FASTA (.gz allowed), GTDB taxonomy
/// string, and optionally genome size in bp. Lines starting with '#' are ignored.
/// Check that every input file exists and is readable metadata-wise, before hours of encoding
/// reach the one that is not. Lists up to ten problems.
pub fn check_inputs(genomes: &[InputGenome]) -> Result<()> {
    let bad: Vec<String> = genomes
        .par_iter()
        .filter_map(|g| match std::fs::metadata(&g.path) {
            Ok(m) if m.is_file() => None,
            Ok(_) => Some(format!("{}: {} is not a file", g.accession, g.path)),
            Err(e) => Some(format!("{}: {}: {e}", g.accession, g.path)),
        })
        .collect();
    if !bad.is_empty() {
        let more = if bad.len() > 10 { format!("\n  ... and {} more", bad.len() - 10) } else { String::new() };
        bail!("{} input file(s) cannot be read:\n  {}{}", bad.len(), bad[..bad.len().min(10)].join("\n  "), more);
    }
    Ok(())
}

pub fn read_genomes_tsv(path: &Path) -> Result<Vec<InputGenome>> {
    let f = std::fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut out = Vec::new();
    let mut need_size = Vec::new();
    for (ln, line) in BufReader::new(f).lines().enumerate() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 3 {
            bail!("{}:{}: expected >= 3 tab-separated columns", path.display(), ln + 1);
        }
        let est = match cols.get(3) {
            Some(s) if !s.is_empty() => s.trim().parse::<u64>().with_context(|| format!("line {}: bad genome size", ln + 1))?,
            _ => {
                need_size.push(out.len());
                0
            }
        };
        let accession = crate::catalog::normalize_accession(cols[0]);
        crate::catalog::check_accession(accession).with_context(|| format!("{}:{}", path.display(), ln + 1))?;
        out.push(InputGenome {
            accession: accession.to_string(),
            path: cols[1].to_string(),
            taxonomy: cols[2].trim().to_string(),
            est_bases: est,
        });
    }
    // Estimate sizes from file sizes where not given (gz ~ 3.4x for bacterial FASTA).
    let est: Vec<(usize, u64)> = need_size
        .par_iter()
        .map(|&i| {
            let g = &out[i];
            let len = std::fs::metadata(&g.path).map(|m| m.len()).unwrap_or(0);
            let e = if g.path.ends_with(".gz") { (len as f64 * 3.4) as u64 } else { len };
            (i, e)
        })
        .collect();
    for (i, e) in est {
        out[i].est_bases = e;
    }
    let mut seen = HashMap::new();
    for (i, g) in out.iter().enumerate() {
        if let Some(j) = seen.insert(g.accession.clone(), i) {
            bail!("duplicate accession {} (lines {} and {})", g.accession, j + 1, i + 1);
        }
    }
    Ok(out)
}

/// Read an optional ordering file (one accession per line; extra columns ignored).
pub fn read_order(path: &Path) -> Result<HashMap<String, usize>> {
    let mut m = HashMap::new();
    for a in read_accessions(path)? {
        let n = m.len();
        m.entry(a).or_insert(n);
    }
    Ok(m)
}

/// Accessions from a list file (`extract --list`, `append --remove`, `--order`): the first
/// tab-separated field of each line, without GTDB's `RS_`/`GB_` prefix. Blank lines and lines
/// that start with `#` are skipped.
pub fn read_accessions(path: &Path) -> Result<Vec<String>> {
    let f = std::fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut out = Vec::new();
    for line in BufReader::new(f).lines() {
        let line = line.with_context(|| format!("reading {}", path.display()))?;
        let a = line.split('\t').next().unwrap_or("").trim();
        if !a.is_empty() && !a.starts_with('#') {
            out.push(crate::catalog::normalize_accession(a).to_string());
        }
    }
    Ok(out)
}

#[derive(Clone, Debug)]
pub struct PlanOptions {
    /// Species smaller than this are pooled with taxonomic neighbours until this size.
    pub min_pack_bases: u64,
    /// Packs are split so that they do not exceed this size (a single genome may).
    pub max_pack_bases: u64,
}

impl Default for PlanOptions {
    fn default() -> Self {
        PlanOptions { min_pack_bases: 200_000_000, max_pack_bases: 2_000_000_000 }
    }
}

/// Group genomes into packs.
///
/// Genomes are sorted by taxonomy string (so ranks nest: genus members are adjacent,
/// then family, ...), then by the optional order, then by accession. With an order, a species is
/// instead placed at its first listed genome (e.g. tree order of the representatives), and
/// species with no listed genome follow in taxonomy order. Species with at least
/// `min_pack_bases` form their own pack(s), split evenly so none exceeds `max_pack_bases`.
/// Smaller species are pooled greedily in taxonomy order until `min_pack_bases`.
pub fn plan_packs(genomes: &[InputGenome], order: Option<&HashMap<String, usize>>, opts: &PlanOptions) -> Vec<Vec<usize>> {
    let mut idx: Vec<usize> = (0..genomes.len()).collect();
    let rank = |i: usize| order.and_then(|o| o.get(&genomes[i].accession).copied()).unwrap_or(usize::MAX);
    // a species is placed at its first listed genome; species with none listed keep taxonomy order, last
    let mut srank: HashMap<&str, usize> = HashMap::new();
    for (i, g) in genomes.iter().enumerate() {
        let r = srank.entry(g.taxonomy.as_str()).or_insert(usize::MAX);
        *r = (*r).min(rank(i));
    }
    let sr = |i: usize| srank[genomes[i].taxonomy.as_str()];
    idx.sort_by(|&a, &b| {
        (sr(a), genomes[a].taxonomy.as_str(), rank(a), genomes[a].accession.as_str())
            .cmp(&(sr(b), genomes[b].taxonomy.as_str(), rank(b), genomes[b].accession.as_str()))
    });

    let mut packs: Vec<Vec<usize>> = Vec::new();
    let mut pool: Vec<usize> = Vec::new();
    let mut pool_bases = 0u64;
    let flush = |pool: &mut Vec<usize>, pool_bases: &mut u64, packs: &mut Vec<Vec<usize>>| {
        if !pool.is_empty() {
            packs.push(std::mem::take(pool));
            *pool_bases = 0;
        }
    };

    let mut i = 0;
    while i < idx.len() {
        let tax = &genomes[idx[i]].taxonomy;
        let mut j = i;
        let mut bases = 0u64;
        while j < idx.len() && &genomes[idx[j]].taxonomy == tax {
            bases += genomes[idx[j]].est_bases;
            j += 1;
        }
        let species = &idx[i..j];
        if bases >= opts.min_pack_bases {
            flush(&mut pool, &mut pool_bases, &mut packs);
            // Split into n roughly equal chunks: a genome goes to the chunk containing the
            // midpoint of its span in the cumulative base count.
            let n_chunks = bases.div_ceil(opts.max_pack_bases.max(1)).max(1);
            let mut chunks: Vec<Vec<usize>> = vec![Vec::new(); n_chunks as usize];
            let mut cum = 0u64;
            for &g in species {
                let e = genomes[g].est_bases;
                let mid = cum as u128 + e as u128 / 2;
                let k = ((mid * n_chunks as u128) / bases.max(1) as u128).min(n_chunks as u128 - 1) as usize;
                chunks[k].push(g);
                cum += e;
            }
            packs.extend(chunks.into_iter().filter(|c| !c.is_empty()));
        } else {
            if pool_bases + bases > opts.max_pack_bases {
                flush(&mut pool, &mut pool_bases, &mut packs);
            }
            pool.extend_from_slice(species);
            pool_bases += bases;
            if pool_bases >= opts.min_pack_bases {
                flush(&mut pool, &mut pool_bases, &mut packs);
            }
        }
        i = j;
    }
    flush(&mut pool, &mut pool_bases, &mut packs);
    packs
}

#[cfg(test)]
mod tests {
    use super::*;

    fn g(acc: &str, tax: &str, bases: u64) -> InputGenome {
        InputGenome { accession: acc.into(), path: String::new(), taxonomy: tax.into(), est_bases: bases }
    }

    #[test]
    fn packing() {
        let gs = vec![
            g("A1", "g__A;s__A big", 60),
            g("A2", "g__A;s__A big", 60),
            g("A3", "g__A;s__A big", 60),
            g("B1", "g__B;s__B one", 10),
            g("C1", "g__B;s__C one", 10),
            g("D1", "g__D;s__D one", 10),
            g("E1", "g__E;s__E one", 5),
        ];
        let opts = PlanOptions { min_pack_bases: 25, max_pack_bases: 100 };
        let packs = plan_packs(&gs, None, &opts);
        let names: Vec<Vec<&str>> = packs.iter().map(|p| p.iter().map(|&i| gs[i].accession.as_str()).collect()).collect();
        // big species (180 bp) split into 2 chunks of <= 90; small species pooled to >= 25
        assert_eq!(names, vec![vec!["A1"], vec!["A2", "A3"], vec!["B1", "C1", "D1"], vec!["E1"]]);
        let total: usize = packs.iter().map(|p| p.len()).sum();
        assert_eq!(total, gs.len());
    }

    #[test]
    fn ordering() {
        let gs = vec![g("X2", "s__X", 1), g("X1", "s__X", 1), g("X3", "s__X", 1)];
        let mut o = HashMap::new();
        o.insert("X3".to_string(), 0);
        o.insert("X2".to_string(), 1);
        let packs = plan_packs(&gs, Some(&o), &PlanOptions::default());
        let names: Vec<&str> = packs[0].iter().map(|&i| gs[i].accession.as_str()).collect();
        assert_eq!(names, vec!["X3", "X2", "X1"]);
    }
}
