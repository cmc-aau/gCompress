//! Input genome table and the packing plan (which genomes are compressed together).

use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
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

/// The largest genome size a genome table may state (1 Tbp): far above any genome, and small
/// enough that sums over millions of genomes cannot overflow.
pub const MAX_GENOME_BASES: u64 = 1 << 40;

/// Check that every input file is a file that can be opened and read, before hours of encoding
/// reach the one that is not. Lists up to ten problems.
pub fn check_inputs(genomes: &[InputGenome]) -> Result<()> {
    check_files("Checking input files", &genomes.iter().map(|g| (g.accession.as_str(), g.path.as_str())).collect::<Vec<_>>())
}

/// [`check_inputs`] for any files, as (accession, path); `label` names the progress bar. Many are
/// opened at once: on a network file system each takes tens of milliseconds.
pub fn check_files(label: &str, files: &[(&str, &str)]) -> Result<()> {
    let progress = crate::progress::Progress::new(label, files.len() as u64, crate::progress::Unit::Items);
    let bad: Vec<String> = files
        .par_iter()
        .filter_map(|&(accession, path)| {
            let r = check_file(accession, path);
            progress.inc(1);
            r
        })
        .collect();
    drop(progress);
    unreadable_inputs(&bad)
}

/// Why the input file of `g` cannot be read, if it cannot: it is missing, not a file, cannot
/// be opened or read (no permission, a failing disk), or is compressed in a way gCompress does
/// not read.
pub fn check_input(g: &InputGenome) -> Option<String> {
    check_file(&g.accession, &g.path)
}

fn check_file(accession: &str, path: &str) -> Option<String> {
    match std::fs::metadata(path) {
        Ok(m) if m.is_file() => {
            let mut head = [0u8; 6];
            match std::fs::File::open(path).and_then(|f| std::os::unix::fs::FileExt::read_at(&f, &mut head, 0)) {
                Ok(n) => match crate::archive::input_compression(&head[..n]) {
                    crate::archive::InputCompression::Unsupported(what) => Some(format!("{accession}: {path} is {what}-compressed; gCompress reads plain, gzip and zstd files")),
                    _ => None,
                },
                Err(e) => Some(format!("{accession}: {path}: {e}")),
            }
        }
        Ok(_) => Some(format!("{accession}: {path} is not a file")),
        Err(e) => Some(format!("{accession}: {path}: {e}")),
    }
}

/// The error for the input files `bad` (reasons from [`check_input`]); nothing when it is
/// empty. Lists ten.
pub fn unreadable_inputs(bad: &[String]) -> Result<()> {
    if !bad.is_empty() {
        let more = if bad.len() > 10 { format!("\n  ... and {} more", bad.len() - 10) } else { String::new() };
        bail!("{} input file(s) cannot be read:\n  {}{}", bad.len(), bad[..bad.len().min(10)].join("\n  "), more);
    }
    Ok(())
}

/// Uncompressed length of a file of `len` bytes: its length, or for a gzip file (by its magic,
/// whatever its name) the 32-bit length in its trailer. The trailer describes only the last
/// member and wraps at 4 GiB, so a value smaller than the file itself (block gzip, several
/// members, over 4 GiB) is not believed; the fallback is the usual 3.4x for bacterial FASTA,
/// which is also the estimate for a zstd file.
fn uncompressed_len(path: &Path, len: u64) -> u64 {
    use std::os::unix::fs::FileExt;
    let Ok(f) = std::fs::File::open(path) else { return len };
    let mut magic = [0u8; 4];
    if len < 18 || f.read_exact_at(&mut magic, 0).is_err() {
        return len;
    }
    let guess = (len as f64 * 3.4) as u64;
    match crate::archive::input_compression(&magic) {
        crate::archive::InputCompression::Gzip => {}
        // a zstd frame need not state its size: estimated as for gzip
        crate::archive::InputCompression::Zstd => return guess,
        _ => return len,
    }
    let mut tail = [0u8; 4];
    match f.read_exact_at(&mut tail, len - 4).map(|_| u64::from(u32::from_le_bytes(tail))) {
        Ok(n) if n >= len => n,
        _ => guess,
    }
}

/// Check, before anything is encoded, that every planned pack fits a gseq stream
/// ([`crate::gseq::MAX_RESIDUES`] residues, the reference pack's symbols included).
/// `ref_bases[i]` is an upper bound on the size of pack `i`'s reference, 0 without one.
/// Lists up to ten packs that do not fit.
pub fn check_pack_sizes(genomes: &[InputGenome], packs: &[Vec<usize>], ref_bases: &[u64]) -> Result<()> {
    let limit = crate::gseq::MAX_RESIDUES;
    let mut bad = Vec::new();
    for (i, p) in packs.iter().enumerate() {
        let bases: u64 = p.iter().map(|&g| genomes[g].est_bases).sum();
        let reference = ref_bases.get(i).copied().unwrap_or(0);
        if bases.saturating_add(reference) > limit {
            let with_ref = if reference > 0 { format!(" plus a reference pack of up to {reference}") } else { String::new() };
            let what = match p.len() {
                1 => format!("genome {}", genomes[p[0]].accession),
                n => format!("{n} genomes from {}", genomes[p[0]].accession),
            };
            bad.push(format!("pack {i} ({what}): about {bases} bases{with_ref}"));
        }
    }
    if !bad.is_empty() {
        let more = if bad.len() > 10 { format!("\n  ... and {} more", bad.len() - 10) } else { String::new() };
        bail!(
            "{} pack(s) exceed the {limit} bases one pack can hold:\n  {}{more}\nA single genome of that size cannot be stored; otherwise lower --max-pack-bases.",
            bad.len(),
            bad[..bad.len().min(10)].join("\n  ")
        );
    }
    Ok(())
}

/// Whether the first line of a table or list that is neither blank nor a comment is a header row:
/// its first column is called `accession`.
pub(crate) fn is_header_row(line: &str) -> bool {
    line.split('\t').next().unwrap_or("").trim().eq_ignore_ascii_case("accession")
}

/// Read a genome table: tab-separated accession, FASTA path, taxonomy and optionally the genome's
/// size in bases. Blank lines, lines that start with `#` and a header row are skipped.
pub fn read_genomes_tsv(path: &Path) -> Result<Vec<InputGenome>> {
    let f = std::fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut out = Vec::new();
    // the line each genome is on
    let mut line_of = Vec::new();
    let mut need_size = Vec::new();
    let mut first = true;
    for (ln, line) in BufReader::new(f).lines().enumerate() {
        let line = line.with_context(|| format!("{}:{}", path.display(), ln + 1))?;
        // a byte-order mark is not part of the first accession
        let line = if ln == 0 { line.strip_prefix('\u{feff}').unwrap_or(&line) } else { &line };
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if std::mem::take(&mut first) && is_header_row(line) {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 3 {
            bail!("{}:{}: expected >= 3 tab-separated columns", path.display(), ln + 1);
        }
        let est = match cols.get(3) {
            Some(s) if !s.is_empty() => match s.trim().parse::<u64>() {
                Ok(n) if n <= MAX_GENOME_BASES => n,
                _ => bail!("{}:{}: bad genome size {s:?} (a number of bases, at most {MAX_GENOME_BASES})", path.display(), ln + 1),
            },
            _ => {
                need_size.push(out.len());
                0
            }
        };
        let accession = crate::catalog::normalize_accession(cols[0]);
        crate::catalog::check_accession(accession).with_context(|| format!("{}:{}", path.display(), ln + 1))?;
        line_of.push(ln + 1);
        out.push(InputGenome {
            accession: accession.to_string(),
            path: cols[1].to_string(),
            taxonomy: cols[2].trim().to_string(),
            est_bases: est,
        });
    }
    // Sizes not given come from the file: its length (FASTA bytes, a little over the bases),
    // or for .gz the uncompressed length the gzip trailer records.
    let progress = match need_size.is_empty() {
        true => crate::progress::Progress::hidden(),
        false => crate::progress::Progress::new("Reading genome sizes", need_size.len() as u64, crate::progress::Unit::Items),
    };
    let est: Vec<(usize, u64)> = need_size
        .par_iter()
        .map(|&i| {
            let g = &out[i];
            let len = std::fs::metadata(&g.path).map(|m| m.len()).unwrap_or(0);
            let e = uncompressed_len(Path::new(&g.path), len).min(MAX_GENOME_BASES);
            progress.inc(1);
            (i, e)
        })
        .collect();
    drop(progress);
    for (i, e) in est {
        out[i].est_bases = e;
    }
    let mut seen = HashMap::new();
    for (i, g) in out.iter().enumerate() {
        if let Some(j) = seen.insert(g.accession.clone(), i) {
            bail!("{}: accession {} appears twice, on lines {} and {}", path.display(), g.accession, line_of[j], line_of[i]);
        }
    }
    if out.is_empty() {
        bail!("{} lists no genomes", path.display());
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
/// tab-separated field of each line. Blank lines and lines
/// that start with `#` are skipped. A path of `-` reads stdin.
pub fn read_accessions(path: &Path) -> Result<Vec<String>> {
    let f: Box<dyn std::io::Read> = if path.as_os_str() == "-" { Box::new(std::io::stdin()) } else { Box::new(std::fs::File::open(path).with_context(|| format!("opening {}", path.display()))?) };
    let mut out = Vec::new();
    let mut first = true;
    for line in BufReader::new(f).lines() {
        let line = line.with_context(|| format!("reading {}", path.display()))?;
        let a = line.split('\t').next().unwrap_or("").trim();
        // the header row of a table (`list --long`, a metadata table) is not an accession
        if first && is_header_row(&line) {
            first = false;
            continue;
        }
        if !a.is_empty() && !a.starts_with('#') {
            first = false;
            out.push(crate::catalog::normalize_accession(a).to_string());
        }
    }
    Ok(out)
}

#[derive(Clone, Debug)]
pub struct PlanOptions {
    /// Genomes with the same taxonomy (a species, for GTDB) that are fewer bases than this are pooled with taxonomic neighbours until this size.
    pub min_pack_bases: u64,
    /// Packs are split so that they do not exceed this size (a single genome may).
    pub max_pack_bases: u64,
    /// Split the packs that [`crate::archive::plan_append`] gives a reference pack at this many
    /// bases. `None`: at the size of the reference pack, but at least [`MIN_REF_PACK_BASES`] and
    /// at most `max_pack_bases`. One thread encodes a pack, so an append can take as long as its
    /// largest one; but each pack indexes its whole reference again, which must not become most
    /// of the work (review P2).
    pub ref_pack_bases: Option<u64>,
    /// Give each taxonomy that fills more than one pack of its own a *shared reference pack*: one of
    /// about this many bases, of genomes from all over it, that its other packs copy from. What its
    /// genomes have in common is then stored once and not once a pack. See [`plan_build`].
    pub shared_reference: Option<u64>,
    /// The representative genomes. They go to the front of their pack, ahead of every other
    /// genome in it, so that the genomes asked for most often need the least decoding.
    pub representatives: HashSet<String>,
}

/// See [`PlanOptions::ref_pack_bases`].
pub const MIN_REF_PACK_BASES: u64 = 250_000_000;

impl Default for PlanOptions {
    fn default() -> Self {
        PlanOptions { min_pack_bases: 200_000_000, max_pack_bases: 2_000_000_000, ref_pack_bases: None, shared_reference: None, representatives: HashSet::new() }
    }
}

/// Group genomes into packs.
///
/// Genomes are sorted by taxonomy string (so ranks nest: genus members are adjacent,
/// then family, ...), then by the optional order, then by accession.
/// Once the packs are formed, the representatives of each pack move to its front, keeping
/// their order. Which pack a genome is in does not depend on whether it is a representative:
/// without a taxonomy, or in a taxon with many of them, representatives stay with their relatives.
/// With an order, a species is
/// instead placed at its first listed genome (e.g. tree order of the representatives), and
/// species with no listed genome follow in taxonomy order. Species with at least
/// `min_pack_bases` form their own pack(s), split evenly so none exceeds `max_pack_bases`.
/// Smaller species are pooled greedily in taxonomy order until `min_pack_bases`.
///
/// [`PlanOptions::shared_reference`] is not used: see [`plan_build`].
pub fn plan_packs(genomes: &[InputGenome], order: Option<&HashMap<String, usize>>, opts: &PlanOptions) -> Vec<Vec<usize>> {
    let plan = plan_with(genomes, order, &PlanOptions { shared_reference: None, ..opts.clone() }, &|_, _, _| Ok(Vec::new()));
    plan.expect("only choosing the genomes of a reference pack can fail").0
}

/// [`plan_packs`] with shared reference packs, and for each pack the pack it copies from, if any:
/// what [`crate::archive::BuildOptions::references`] takes. Packs that copy from another come after
/// all those that do not. Genomes are read to choose those of the reference packs.
pub fn plan_build(genomes: &[InputGenome], order: Option<&HashMap<String, usize>>, opts: &PlanOptions) -> Result<BuildPlan> {
    plan_with(genomes, order, opts, &|species, size, is_representative| covering_genomes(genomes, species, size, is_representative))
}

/// Packs, and for each the pack it copies from.
pub type BuildPlan = (Vec<Vec<usize>>, Vec<Option<u32>>);

/// [`plan_build`], with the function that chooses the genomes of a reference pack: from the genomes
/// of a taxonomy, in order, about so many bases, given which genomes are representatives.
#[allow(clippy::type_complexity)]
fn plan_with(genomes: &[InputGenome], order: Option<&HashMap<String, usize>>, opts: &PlanOptions, choose: &dyn Fn(&[usize], u64, &[bool]) -> Result<Vec<usize>>) -> Result<BuildPlan> {
    let order = order.map(normalized_order);
    let order = order.as_ref();
    let mut idx: Vec<usize> = (0..genomes.len()).collect();
    // every key is computed once per genome, so the sort compares integers and, last, accessions;
    // a taxonomy's id is its place in sorted order, so ids sort as the strings do
    let rank: Vec<usize> = genomes.iter().map(|g| order.and_then(|o| o.get(crate::catalog::normalize_accession(&g.accession)).copied()).unwrap_or(usize::MAX)).collect();
    let mut taxa: Vec<&str> = genomes.iter().map(|g| g.taxonomy.as_str()).collect();
    taxa.sort_unstable();
    taxa.dedup();
    let tid_of: HashMap<&str, u32> = taxa.iter().enumerate().map(|(i, t)| (*t, i as u32)).collect();
    let tid: Vec<u32> = genomes.iter().map(|g| tid_of[g.taxonomy.as_str()]).collect();
    // a species is placed at its first listed genome; species with none listed keep taxonomy order, last
    let mut srank = vec![usize::MAX; taxa.len()];
    for (i, &t) in tid.iter().enumerate() {
        srank[t as usize] = srank[t as usize].min(rank[i]);
    }
    let representatives: HashSet<&str> = opts.representatives.iter().map(|a| crate::catalog::normalize_accession(a)).collect();
    let is_representative: Vec<bool> = genomes.iter().map(|g| representatives.contains(crate::catalog::normalize_accession(&g.accession))).collect();
    idx.sort_by(|&a, &b| {
        (srank[tid[a] as usize], tid[a], rank[a])
            .cmp(&(srank[tid[b] as usize], tid[b], rank[b]))
            .then_with(|| genomes[a].accession.cmp(&genomes[b].accession))
    });

    let mut packs: Vec<Vec<usize>> = Vec::new();
    // packs that copy from another, and which
    let mut dependants: Vec<(Vec<usize>, u32)> = Vec::new();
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
            let chosen: HashSet<usize> = match opts.shared_reference {
                Some(size) if bases > opts.max_pack_bases => choose(species, size, &is_representative)?.into_iter().collect(),
                _ => HashSet::new(),
            };
            let (reference, rest): (Vec<usize>, Vec<usize>) = species.iter().partition(|g| chosen.contains(g));
            if !reference.is_empty() && !rest.is_empty() {
                let size: u64 = reference.iter().map(|&g| genomes[g].est_bases).sum();
                // a pack and its reference share one position space
                let room = MAX_PACK_WITH_REFERENCE.saturating_sub(size).min(opts.max_pack_bases);
                dependants.extend(split_evenly(&rest, genomes, room).into_iter().map(|p| (p, packs.len() as u32)));
                packs.push(reference);
            } else {
                packs.extend(split_evenly(species, genomes, opts.max_pack_bases));
            }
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
    let mut refs = vec![None; packs.len()];
    for (p, reference) in dependants {
        packs.push(p);
        refs.push(Some(reference));
    }
    for p in &mut packs {
        representatives_first(p, |g| is_representative[g]);
    }
    Ok((packs, refs))
}

/// The bases a pack and its reference pack may have together: a little less than
/// [`crate::gseq::MAX_RESIDUES`], since sizes are estimates.
pub const MAX_PACK_WITH_REFERENCE: u64 = 4_000_000_000;

/// Split `species` into as few packs of at most `max` bases as it needs, of roughly equal size: a
/// genome goes to the one containing the midpoint of its span in the cumulative base count.
fn split_evenly(species: &[usize], genomes: &[InputGenome], max: u64) -> Vec<Vec<usize>> {
    let bases: u64 = species.iter().map(|&g| genomes[g].est_bases).sum();
    // no more chunks than genomes, whatever --max-pack-bases is
    let n_chunks = bases.div_ceil(max.max(1)).clamp(1, species.len().max(1) as u64);
    let mut chunks: Vec<Vec<usize>> = vec![Vec::new(); n_chunks as usize];
    let mut cum = 0u64;
    for &g in species {
        let e = genomes[g].est_bases;
        let mid = cum as u128 + e as u128 / 2;
        let k = ((mid * n_chunks as u128) / bases.max(1) as u128).min(n_chunks as u128 - 1) as usize;
        chunks[k].push(g);
        cum += e;
    }
    chunks.retain(|c| !c.is_empty());
    chunks
}

/// The genomes of `species` (in order) for a shared reference pack of about `size` bases: those that
/// together hold the most sequence that others have too ([`crate::order::covering`]),
/// representatives before all others. Reads and sketches up to [`REFERENCE_CANDIDATES`] of them,
/// none larger than `size`. A file that cannot be read is passed over: the build itself reports it.
fn covering_genomes(genomes: &[InputGenome], species: &[usize], size: u64, is_representative: &[bool]) -> Result<Vec<usize>> {
    let (first, others): (Vec<usize>, Vec<usize>) = species.iter().filter(|&&g| genomes[g].est_bases <= size).partition(|&&g| is_representative[g]);
    let first = spread(&first, REFERENCE_CANDIDATES);
    let others = spread(&others, REFERENCE_CANDIDATES - first.len());
    let params = crate::order::OrderParams::default();
    let sketched: Vec<Option<(usize, crate::order::Sketch)>> = first
        .par_iter()
        .chain(&others)
        .map(|&g| match crate::archive::read_genome_file(&genomes[g].path) {
            Ok(fasta) => Ok(Some((g, crate::order::sketch_fasta(&fasta, &params)?))),
            Err(_) => Ok(None),
        })
        .collect::<Result<_>>()?;
    let (candidates, sketches): (Vec<usize>, Vec<crate::order::Sketch>) = sketched.into_iter().flatten().unzip();
    let n_first = candidates.iter().take_while(|&&g| is_representative[g]).count();
    let sizes: Vec<u64> = candidates.iter().map(|&g| genomes[g].est_bases).collect();
    Ok(crate::order::covering(&sketches, &sizes, n_first, size).into_iter().map(|c| candidates[c]).collect())
}

/// How many genomes of a taxonomy are considered for its shared reference pack: 400 MB of sketches.
const REFERENCE_CANDIDATES: usize = 10_000;

/// Up to `n` of `ids`, evenly spaced.
fn spread(ids: &[usize], n: usize) -> Vec<usize> {
    let n = n.min(ids.len());
    (0..n).map(|k| ids[(2 * k + 1) * ids.len() / (2 * n)]).collect()
}

/// An order with its accessions as archives store them (without spaces around them); of two
/// that name the same genome, the earlier place counts.
pub(crate) fn normalized_order(order: &HashMap<String, usize>) -> HashMap<&str, usize> {
    let mut out: HashMap<&str, usize> = HashMap::with_capacity(order.len());
    for (k, &v) in order {
        out.entry(crate::catalog::normalize_accession(k)).and_modify(|r| *r = v.min(*r)).or_insert(v);
    }
    out
}

/// Move the representatives of `pack` to its front. They keep their order, and so do the others.
pub(crate) fn representatives_first(pack: &mut [usize], is_representative: impl Fn(usize) -> bool) {
    pack.sort_by_key(|&g| !is_representative(g));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn g(acc: &str, tax: &str, bases: u64) -> InputGenome {
        InputGenome { accession: acc.into(), path: String::new(), taxonomy: tax.into(), est_bases: bases }
    }

    #[test]
    fn shared_reference_packs() {
        // 40 genomes of A in accession order, 3 of B in one pack, C pooled
        let mut gs: Vec<InputGenome> = (0..40).map(|i| g(&format!("A{i:02}"), "s__A", 100)).collect();
        gs.extend((0..3).map(|i| g(&format!("B{i}"), "s__B", 100)));
        gs.push(g("C0", "s__C", 10));
        // every eighth genome, after the representatives
        let choose = |species: &[usize], size: u64, first: &[bool]| -> Result<Vec<usize>> {
            let (mut c, others): (Vec<usize>, Vec<usize>) = species.iter().partition(|&&g| first[g]);
            c.extend(others.into_iter().step_by(8));
            c.truncate(size as usize / 100);
            Ok(c)
        };
        let plan = |opts: &PlanOptions| plan_with(&gs, None, opts, &choose).unwrap();
        let base = PlanOptions { min_pack_bases: 200, max_pack_bases: 1000, representatives: ["A07".to_string()].into(), ..Default::default() };
        let (packs, refs) = plan(&base);
        assert_eq!(packs, plan_packs(&gs, None, &base));
        assert!(refs.iter().all(|r| r.is_none()) && refs.len() == packs.len());

        let shared = PlanOptions { shared_reference: Some(500), ..base.clone() };
        let (packs, refs) = plan(&shared);
        // the reference, B, C, then the 35 genomes left of A in four packs
        assert_eq!(refs, [None, None, None, Some(0), Some(0), Some(0), Some(0)]);
        assert_eq!(packs[0], [7, 0, 9, 17, 25], "the representative first");
        assert_eq!(packs[1], [40, 41, 42]);
        let mut all: Vec<usize> = packs.iter().flatten().copied().collect();
        all.sort_unstable();
        assert_eq!(all, (0..gs.len()).collect::<Vec<_>>());
        for p in &packs[3..] {
            assert!(p.is_sorted() && (8..=10).contains(&p.len()), "{p:?}");
        }
        assert_eq!(plan_packs(&gs, None, &shared), plan_packs(&gs, None, &base), "plan_packs has no reference packs");

        // a reference that is the whole group, or none of it: the usual packs
        for size in [0, 4000] {
            let all = |species: &[usize], size: u64, _: &[bool]| Ok(species[..size as usize / 100].to_vec());
            let (p, refs) = plan_with(&gs, None, &PlanOptions { shared_reference: Some(size), ..base.clone() }, &all).unwrap();
            assert!(refs.iter().all(|r| r.is_none()) && p == plan_packs(&gs, None, &base), "{p:?}");
        }
        // files that cannot be read are for the build to report
        assert_eq!(plan_build(&gs, None, &shared).unwrap().0, plan_packs(&gs, None, &base));
        assert_eq!(plan_build(&[], None, &shared).unwrap(), (vec![], vec![]));

        // a pack and its reference stay within one position space
        let big: Vec<InputGenome> = (0..100).map(|i| g(&format!("A{i:02}"), "s__A", 100_000_000)).collect();
        let (packs, refs) = plan_with(&big, None, &PlanOptions { max_pack_bases: 4_000_000_000, shared_reference: Some(2_000_000_000), ..Default::default() }, &|s, _, _| Ok(s[..20].to_vec())).unwrap();
        assert_eq!((packs[0].len(), packs.len()), (20, 5));
        assert!(refs[1..].iter().all(|&r| r == Some(0)) && packs[1..].iter().all(|p| p.len() == 20));
    }

    #[test]
    fn genome_table_header_row() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("g.tsv");
        let read = |text: &str| {
            std::fs::write(&p, text).unwrap();
            read_genomes_tsv(&p).map(|v| v.into_iter().map(|g| g.accession).collect::<Vec<_>>()).map_err(|e| format!("{e:#}"))
        };
        let row = "RS_GCF_1.1\ta.fna\td__Bacteria\t5\n";
        for head in ["", "accession\tpath\ttaxonomy\tbases\n", "\u{feff}Accession\tpath\ttaxonomy\n", "# made by hand\n\naccession\tpath\n"] {
            assert_eq!(read(&format!("{head}{row}")).unwrap(), ["RS_GCF_1.1"], "{head:?}");
        }
        // only the first row can be a header
        let e = read(&format!("{row}accession\tpath\n")).unwrap_err();
        assert!(e.contains(":2: expected >= 3"), "{e}");
        assert!(read("accession\tpath\ttaxonomy\n").unwrap_err().contains("lists no genomes"));
    }

    #[test]
    fn pack_size_limit() {
        let gs = vec![g("A1", "s__A", 3_000_000_000), g("A2", "s__A", 1_294_967_294), g("B1", "s__B", 5_000_000_000)];
        assert!(check_pack_sizes(&gs, &[vec![0, 1]], &[]).is_ok(), "exactly the limit fits");
        assert!(check_pack_sizes(&gs, &[vec![0, 1]], &[1]).is_err(), "a reference counts too");
        let e = check_pack_sizes(&gs, &[vec![0], vec![2], vec![0, 1, 2]], &[]).unwrap_err().to_string();
        assert!(e.contains("2 pack(s)") && e.contains("pack 1 (genome B1): about 5000000000 bases") && e.contains("pack 2 (3 genomes from A1)"), "{e}");
    }

    #[test]
    fn gzip_length_from_trailer() {
        use std::io::Write;
        let dir = tempfile::tempdir().unwrap();
        let data = b">c\n".iter().copied().chain(std::iter::repeat_n(b'A', 50_000)).collect::<Vec<u8>>();
        let one = dir.path().join("one.fna.gz");
        let mut e = flate2::write::GzEncoder::new(std::fs::File::create(&one).unwrap(), flate2::Compression::fast());
        e.write_all(&data).unwrap();
        e.finish().unwrap();
        let len = std::fs::metadata(&one).unwrap().len();
        assert_eq!(uncompressed_len(&one, len), data.len() as u64);
        // a trailer that cannot be the whole file (here: an empty last member) is not believed
        let two = dir.path().join("two.fna.gz");
        let mut bytes = std::fs::read(&one).unwrap();
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        e.write_all(b"").unwrap();
        bytes.extend(e.finish().unwrap());
        std::fs::write(&two, &bytes).unwrap();
        assert_eq!(uncompressed_len(&two, bytes.len() as u64), (bytes.len() as f64 * 3.4) as u64);
        // a file that cannot be read keeps its length; so does a plain file named .gz, whose
        // last four bytes are no gzip trailer
        assert_eq!(uncompressed_len(&dir.path().join("missing.gz"), 1000), 1000);
        let plain = dir.path().join("plain.fna.gz");
        std::fs::write(&plain, &data).unwrap();
        assert_eq!(uncompressed_len(&plain, data.len() as u64), data.len() as u64);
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
        let opts = PlanOptions { min_pack_bases: 25, max_pack_bases: 100, ..Default::default() };
        let packs = plan_packs(&gs, None, &opts);
        let names: Vec<Vec<&str>> = packs.iter().map(|p| p.iter().map(|&i| gs[i].accession.as_str()).collect()).collect();
        // big species (180 bp) split into 2 chunks of <= 90; small species pooled to >= 25
        assert_eq!(names, vec![vec!["A1"], vec!["A2", "A3"], vec!["B1", "C1", "D1"], vec!["E1"]]);
        let total: usize = packs.iter().map(|p| p.len()).sum();
        assert_eq!(total, gs.len());
    }

    #[test]
    fn representatives_first() {
        let gs = vec![
            g("A1", "g__A;s__A big", 60),
            g("A2", "g__A;s__A big", 60),
            g("GB_A3", "g__A;s__A big", 60),
            g("B1", "g__B;s__B one", 10),
            g("B2", "g__B;s__B one", 10),
            g("C1", "g__B;s__C one", 10),
        ];
        let mut o = HashMap::new();
        o.insert("A2".to_string(), 0);
        let names = |opts: &PlanOptions| -> Vec<Vec<&str>> { plan_packs(&gs, Some(&o), opts).iter().map(|p| p.iter().map(|&i| gs[i].accession.as_str()).collect()).collect() };
        let mut opts = PlanOptions { min_pack_bases: 25, max_pack_bases: 100, ..Default::default() };
        assert_eq!(names(&opts), vec![vec!["A2"], vec!["A1", "GB_A3"], vec!["B1", "B2", "C1"]]);
        // a representative leads the pack it is in anyway, together with the other
        // representatives of that pack; the other genomes keep their order
        opts.representatives = ["GB_A3", "B2", "C1", "Z9"].iter().map(|s| s.to_string()).collect();
        assert_eq!(names(&opts), vec![vec!["A2"], vec!["GB_A3", "A1"], vec!["B2", "C1", "B1"]]);
        // an accession is its whole name: A3 is not GB_A3
        opts.representatives = ["A3", "B2", "C1"].iter().map(|s| s.to_string()).collect();
        assert_eq!(names(&opts), vec![vec!["A2"], vec!["A1", "GB_A3"], vec!["B2", "C1", "B1"]]);
        // a species without a representative in the list stays where it was
        opts.representatives = ["C1"].iter().map(|s| s.to_string()).collect();
        assert_eq!(names(&opts), vec![vec!["A2"], vec!["A1", "GB_A3"], vec!["C1", "B1", "B2"]]);
    }

    /// Without a taxonomy all genomes are one group: its representatives stay in the packs of
    /// their relatives, and lead them, instead of filling the first packs.
    #[test]
    fn representatives_without_taxonomy() {
        let names = ["R1", "a", "b", "c", "R2", "d", "e", "R3", "R4"];
        let gs: Vec<InputGenome> = names.iter().map(|n| g(n, "", 10)).collect();
        let order: HashMap<String, usize> = names.iter().enumerate().map(|(i, n)| (n.to_string(), i)).collect();
        let packs = |representatives: &[&str]| -> Vec<Vec<&str>> {
            let opts = PlanOptions { min_pack_bases: 5, max_pack_bases: 30, representatives: representatives.iter().map(|s| s.to_string()).collect(), ..Default::default() };
            plan_packs(&gs, Some(&order), &opts).iter().map(|p| p.iter().map(|&i| gs[i].accession.as_str()).collect()).collect()
        };
        assert_eq!(packs(&[]), vec![vec!["R1", "a", "b"], vec!["c", "R2", "d"], vec!["e", "R3", "R4"]]);
        assert_eq!(packs(&["R1", "R2", "R3", "R4"]), vec![vec!["R1", "a", "b"], vec!["R2", "c", "d"], vec!["R3", "R4", "e"]]);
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
