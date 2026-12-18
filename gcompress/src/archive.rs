//! Archive container: superblock, packs, catalogue, footer.
//!
//! ```text
//! superblock (16 B): "GCZARCH1" | u32le format version | u32le reserved
//! pack payloads (any order; offsets in the catalogue)
//! catalogue: zstd-compressed `Catalog::serialize()`
//! footer (40 B): "GCZFOOT1" | u64le catalogue offset | u64le catalogue length
//!                | u64le xxh3 of compressed catalogue | u32le format version | u32le reserved
//! ```
//!
//! The catalogue always ends where its footer begins. `append` writes new packs, a new catalogue
//! and a new footer after the current footer, so a file may hold several footers; the last
//! complete one is the archive. Bytes after it (an append that was killed) are ignored on open
//! and removed by the next `append` or by `repair`.

use crate::catalog::{Catalog, GenomeEntry, PackEntry};
use crate::pack::{self, CodecOptions, DecodedPack, GenomeMeta, StreamInfo};
use crate::plan::InputGenome;
use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::os::unix::fs::FileExt;
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::mpsc::sync_channel;
use std::time::Instant;
use xxhash_rust::xxh3::xxh3_64;

pub const SUPER_MAGIC: &[u8; 8] = b"GCZARCH1";
pub const FOOT_MAGIC: &[u8; 8] = b"GCZFOOT1";
pub const FORMAT_VERSION: u32 = 1;
pub const SUPERBLOCK_LEN: u64 = 16;
pub const FOOTER_LEN: u64 = 40;

/// Read a genome file, transparently decompressing gzip (including multi-member).
pub fn read_genome_file(path: &str) -> Result<Vec<u8>> {
    let mut f = File::open(path).with_context(|| format!("opening {path}"))?;
    let mut buf = Vec::new();
    f.read_to_end(&mut buf)?;
    if buf.len() >= 2 && buf[0] == 0x1f && buf[1] == 0x8b {
        let mut out = Vec::with_capacity(buf.len() * 4);
        flate2::read::MultiGzDecoder::new(&buf[..]).read_to_end(&mut out).with_context(|| format!("gunzip {path}"))?;
        Ok(out)
    } else {
        Ok(buf)
    }
}

pub struct BuildOptions {
    pub codec: CodecOptions,
    pub params: String,
    pub verbose: bool,
    /// Decode every pack right after encoding it and check each genome's size and MD5 against
    /// the input, so a pack that cannot be read back is never written.
    pub verify: bool,
}

#[derive(Default, Debug)]
pub struct BuildSummary {
    pub n_genomes: usize,
    pub n_packs: usize,
    pub raw_bytes: u64,
    pub archive_bytes: u64,
    pub stream_raw: [u64; pack::N_STREAMS],
    pub stream_comp: [u64; pack::N_STREAMS],
    pub raw_mode_genomes: usize,
}

struct PackResult {
    pack_id: usize,
    bytes: Vec<u8>,
    metas: Vec<GenomeMeta>,
    infos: Vec<StreamInfo>,
}

/// Build an archive at `out`. It is written to `<out>.tmp` and renamed into place when
/// complete, so a failed build leaves neither a partial archive nor a damaged earlier one.
pub fn build_archive(genomes: &[InputGenome], packs: &[Vec<usize>], out: &Path, opts: &BuildOptions) -> Result<BuildSummary> {
    let mut tmp = out.as_os_str().to_owned();
    tmp.push(".tmp");
    let tmp = std::path::PathBuf::from(tmp);
    let r = build_archive_at(genomes, packs, &tmp, opts)
        .and_then(|s| std::fs::rename(&tmp, out).with_context(|| format!("renaming {} to {}", tmp.display(), out.display())).map(|_| s));
    if r.is_err() {
        let _ = std::fs::remove_file(&tmp);
    }
    r
}

fn build_archive_at(genomes: &[InputGenome], packs: &[Vec<usize>], out: &Path, opts: &BuildOptions) -> Result<BuildSummary> {
    let file = File::create(out).with_context(|| format!("creating {}", out.display()))?;
    let mut w = BufWriter::with_capacity(8 << 20, file);
    w.write_all(SUPER_MAGIC)?;
    w.write_all(&FORMAT_VERSION.to_le_bytes())?;
    w.write_all(&0u32.to_le_bytes())?;
    let mut taxa: Vec<String> = Vec::new();
    let mut taxon_id: HashMap<String, u32> = HashMap::new();
    for g in genomes {
        intern_taxon(&mut taxa, &mut taxon_id, &g.taxonomy);
    }
    let mut summary = BuildSummary { n_packs: packs.len(), ..Default::default() };
    let (pack_entries, mut genome_entries, pos) = write_packs(&mut w, 16, genomes, packs, 0, &taxon_id, opts, &mut summary, None)?;
    // genome table in plan order (pack, index) for locality
    genome_entries.sort_by_key(|g| (g.pack, g.index));
    summary.n_genomes = genome_entries.len();
    let catalog = Catalog {
        version: 0,
        tool_version: format!("gcompress {}", env!("CARGO_PKG_VERSION")),
        created: crate::timestamp::now_iso(),
        params: opts.params.clone(),
        taxa,
        packs: pack_entries,
        genomes: genome_entries,
    };
    summary.archive_bytes = write_catalog(&mut w, pos, &catalog)?;
    w.flush()?;
    w.get_ref().sync_all()?;
    Ok(summary)
}

fn intern_taxon(taxa: &mut Vec<String>, ids: &mut HashMap<String, u32>, t: &str) -> u32 {
    if let Some(&i) = ids.get(t) {
        return i;
    }
    let i = taxa.len() as u32;
    taxa.push(t.to_string());
    ids.insert(t.to_string(), i);
    i
}

/// Write the catalogue and footer at `pos`; returns the end offset.
fn write_catalog<W: Write>(w: &mut W, pos: u64, catalog: &Catalog) -> Result<u64> {
    let cat = zstd::bulk::compress(&catalog.serialize(), 19)?;
    w.write_all(&cat)?;
    w.write_all(FOOT_MAGIC)?;
    w.write_all(&pos.to_le_bytes())?;
    w.write_all(&(cat.len() as u64).to_le_bytes())?;
    w.write_all(&xxh3_64(&cat).to_le_bytes())?;
    w.write_all(&FORMAT_VERSION.to_le_bytes())?;
    w.write_all(&0u32.to_le_bytes())?;
    Ok(pos + cat.len() as u64 + FOOTER_LEN)
}

/// Encode `packs` in parallel and write them (in completion order) from offset `pos`.
/// Pack ids in the returned entries start at `pack_base`. Returns pack entries (indexed by
/// pack id - pack_base), genome entries, and the end offset.
#[allow(clippy::too_many_arguments)]
fn write_packs<W: Write>(
    w: &mut W,
    mut pos: u64,
    genomes: &[InputGenome],
    packs: &[Vec<usize>],
    pack_base: usize,
    taxon_id: &HashMap<String, u32>,
    opts: &BuildOptions,
    summary: &mut BuildSummary,
    refs: Option<(&[Option<u32>], &Archive)>,
) -> Result<(Vec<PackEntry>, Vec<GenomeEntry>, u64)> {
    let start = Instant::now();
    let abort = AtomicBool::new(false);
    let done_bases = AtomicU64::new(0);
    let threads = rayon::current_num_threads();
    let (tx, rx) = sync_channel::<Result<PackResult>>(threads.max(1));
    let mut pack_entries: Vec<Option<PackEntry>> = vec![None; packs.len()];
    let mut genome_entries: Vec<GenomeEntry> = Vec::with_capacity(packs.iter().map(|p| p.len()).sum());
    let base_raw = summary.raw_bytes;

    std::thread::scope(|s| -> Result<()> {
        let abort = &abort;
        let done_bases = &done_bases;
        s.spawn(move || {
            packs.par_iter().enumerate().for_each_with(tx, |tx, (pack_id, members)| {
                if abort.load(Ordering::Relaxed) {
                    return;
                }
                let r = (|| -> Result<PackResult> {
                    let hint: u64 = members.iter().map(|&gi| genomes[gi].est_bases).sum();
                    let reference = match refs.and_then(|(rs, ar)| rs[pack_id].map(|p| (p, ar))) {
                        Some((p, ar)) => ar.pack_symbols(p).with_context(|| format!("decoding reference pack {p}"))?,
                        None => Vec::new(),
                    };
                    let source = members.iter().map(|&gi| read_genome_file(&genomes[gi].path));
                    let (bytes, metas, infos) = pack::encode_pack_from_ref(source, members.len(), hint as usize, &opts.codec, reference)?;
                    if opts.verify {
                        // the encoder consumed the reference; decode it again now that the
                        // encoder's buffers are gone
                        let reference = match refs.and_then(|(rs, ar)| rs[pack_id].map(|p| (p, ar))) {
                            Some((p, ar)) => ar.pack_symbols(p)?,
                            None => Vec::new(),
                        };
                        let d = pack::decode_pack_ref(&bytes, None, &reference).with_context(|| format!("verify: pack {pack_id} cannot be decoded"))?;
                        let mut buf = Vec::new();
                        for (k, (m, &gi)) in metas.iter().zip(members).enumerate() {
                            buf.clear();
                            d.render_genome(k, &mut buf)?;
                            if buf.len() as u64 != m.raw_size || pack::md5_of(&buf) != m.md5 {
                                bail!("verify: {} does not decode to its input (pack {pack_id})", genomes[gi].accession);
                            }
                        }
                    }
                    done_bases.fetch_add(metas.iter().map(|m| m.raw_size).sum(), Ordering::Relaxed);
                    Ok(PackResult { pack_id, bytes, metas, infos })
                })();
                if r.is_err() {
                    abort.store(true, Ordering::Relaxed);
                }
                let _ = tx.send(r);
            });
        });

        let mut n_done = 0usize;
        let pos0 = pos;
        // any error here (a failed pack, or a failed write such as a full disk) must stop the
        // encoders: the guard sets `abort` however this closure is left
        struct AbortOnDrop<'a>(&'a AtomicBool, bool);
        impl Drop for AbortOnDrop<'_> {
            fn drop(&mut self) {
                if !self.1 {
                    self.0.store(true, Ordering::Relaxed);
                }
            }
        }
        let mut guard = AbortOnDrop(abort, false);
        for r in rx {
            let r = r?;
            w.write_all(&r.bytes).context("writing pack")?;
            let members = &packs[r.pack_id];
            let raw_bytes: u64 = r.metas.iter().map(|m| m.raw_size).sum();
            pack_entries[r.pack_id] = Some(PackEntry {
                offset: pos,
                len: r.bytes.len() as u64,
                n_genomes: members.len() as u32,
                raw_bytes,
                xxh3: xxh3_64(&r.bytes),
                ref_pack: refs.and_then(|(rs, _)| rs[r.pack_id]),
            });
            pos += r.bytes.len() as u64;
            for (k, (&gi, m)) in members.iter().zip(&r.metas).enumerate() {
                let g = &genomes[gi];
                genome_entries.push(GenomeEntry {
                    accession: g.accession.clone(),
                    taxon: taxon_id[g.taxonomy.as_str()],
                    pack: (pack_base + r.pack_id) as u32,
                    index: k as u32,
                    raw_size: m.raw_size,
                    seq_len: m.seq_len,
                    n_records: m.n_records,
                    md5: m.md5,
                    raw_mode: m.raw_mode,
                });
                summary.raw_mode_genomes += m.raw_mode as usize;
            }
            for (i, info) in r.infos.iter().enumerate() {
                summary.stream_raw[i] += info.raw_len;
                summary.stream_comp[i] += info.comp_len;
            }
            summary.raw_bytes += raw_bytes;
            n_done += 1;
            if opts.verbose && (n_done.is_multiple_of(10) || n_done == packs.len()) {
                let el = start.elapsed().as_secs_f64();
                eprintln!(
                    "[build] packs {}/{}  input {:.2} GB  ratio {:.1}x  {:.0} MB/s",
                    n_done,
                    packs.len(),
                    (summary.raw_bytes - base_raw) as f64 / 1e9,
                    (summary.raw_bytes - base_raw) as f64 / ((pos - pos0) as f64).max(1.0),
                    done_bases.load(Ordering::Relaxed) as f64 / 1e6 / el.max(1e-9)
                );
            }
        }
        guard.1 = true;
        Ok(())
    })?;

    let packs_final: Vec<PackEntry> = pack_entries
        .into_iter()
        .enumerate()
        .map(|(i, p)| p.with_context(|| format!("pack {i} missing")))
        .collect::<Result<_>>()?;
    Ok((packs_final, genome_entries, pos))
}

#[derive(Default)]
pub struct AppendOptions {
    /// Accessions to drop from the catalogue (their bytes stay in their packs).
    pub remove: Vec<String>,
    /// New taxonomy for existing genomes (accession -> taxonomy string).
    pub retaxonomy: HashMap<String, String>,
    /// Removed genomes to list again, each with the taxonomy to give it. They come from
    /// [`Archive::restorable`], which has checked that the input still has the stored content.
    pub restore: Vec<RemovedGenome>,
}

/// A contig of one genome, or part of one: `ACCESSION:CONTIG` or `ACCESSION:CONTIG:FROM-TO`,
/// with positions counted from 1 and both ends included.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Region {
    pub accession: String,
    /// The sequence name: the header line up to its first space or tab.
    pub contig: String,
    pub range: Option<(u64, u64)>,
}

impl std::str::FromStr for Region {
    type Err = anyhow::Error;

    fn from_str(s: &str) -> Result<Region> {
        let (accession, rest) = s.split_once(':').filter(|(a, c)| !a.is_empty() && !c.is_empty()).with_context(|| format!("'{s}' is not ACCESSION:CONTIG or ACCESSION:CONTIG:FROM-TO"))?;
        let accession = crate::catalog::normalize_accession(accession).to_string();
        // a trailing FROM-TO is a range; a contig name may itself contain colons
        if let Some((contig, range)) = rest.rsplit_once(':') {
            let ends = range.split_once('-').filter(|(a, b)| !a.is_empty() && !b.is_empty() && a.bytes().chain(b.bytes()).all(|c| c.is_ascii_digit()));
            if let (Some((a, b)), false) = (ends, contig.is_empty()) {
                let (a, b): (u64, u64) = (a.parse().with_context(|| format!("'{s}': bad position"))?, b.parse().with_context(|| format!("'{s}': bad position"))?);
                if a == 0 || a > b {
                    bail!("'{s}': positions start at 1 and FROM must not exceed TO");
                }
                return Ok(Region { accession, contig: contig.to_string(), range: Some((a, b)) });
            }
        }
        Ok(Region { accession, contig: rest.to_string(), range: None })
    }
}

/// What [`Archive::fetch_regions`] returns for one region.
#[derive(Clone, Debug)]
pub struct RegionSeq {
    /// The contig's header line, without `>`.
    pub header: Vec<u8>,
    /// First and last position returned, counted from 1 (the whole contig if no range was given).
    pub from: u64,
    pub to: u64,
    pub contig_len: u64,
    /// Line width of the contig in the original file.
    pub width: u32,
    pub seq: Vec<u8>,
}

/// A genome an append removed from the catalogue. Its bytes are still in its pack.
#[derive(Clone, Debug)]
pub struct RemovedGenome {
    /// Its catalogue entry when it was removed. `taxon` is not meaningful: see `taxonomy`.
    pub entry: GenomeEntry,
    pub taxonomy: String,
}

#[derive(Default, Debug)]
pub struct AppendSummary {
    pub build: BuildSummary,
    pub skipped_existing: usize,
    pub removed: usize,
    pub retaxonomized: usize,
    /// Genomes listed again from packs already in the archive, without encoding anything.
    pub restored: usize,
    pub old_bytes: u64,
    pub with_reference: usize,
    /// Accessions asked to be removed that are not in the archive.
    pub not_found: Vec<String>,
    /// Nothing was added, removed or reclassified, so nothing was written.
    pub unchanged: bool,
    /// Only from [`preview_append`]: removed genomes as (accession, taxonomy).
    pub removed_genomes: Vec<(String, String)>,
    /// Only from [`preview_append`]: reclassified genomes as (accession, old, new taxonomy).
    pub reclassified: Vec<(String, String, String)>,
    /// Only from [`preview_append`]: restored genomes as (accession, taxonomy, pack).
    pub restored_genomes: Vec<(String, String, u32)>,
}

/// Every genome to restore must still have a free place in its pack and an unused accession.
fn check_restore(cat: &Catalog, restore: &[RemovedGenome]) -> Result<()> {
    if restore.is_empty() {
        return Ok(());
    }
    let idx = cat.accession_index();
    let mut taken: std::collections::HashSet<(u32, u32)> = cat.genomes.iter().map(|g| (g.pack, g.index)).collect();
    let mut names = std::collections::HashSet::new();
    for r in restore {
        let e = &r.entry;
        let in_pack = cat.packs.get(e.pack as usize).is_some_and(|p| e.index < p.n_genomes);
        if !in_pack || idx.contains_key(e.accession.as_str()) || !names.insert(e.accession.as_str()) || !taken.insert((e.pack, e.index)) {
            bail!("append: {} cannot be restored to pack {} (was the archive changed by another append?)", e.accession, e.pack);
        }
    }
    Ok(())
}

/// Apply the removals and the reclassification of `aopts` to `cat` and count them in `sum`
/// (with `detail`, also list the genomes). Returns the id of every taxonomy string in `cat`.
fn edit_catalog(cat: &mut Catalog, aopts: &AppendOptions, sum: &mut AppendSummary, detail: bool) -> HashMap<String, u32> {
    let remove: std::collections::HashSet<&str> = aopts.remove.iter().map(|a| crate::catalog::normalize_accession(a)).collect();
    let before = cat.genomes.len();
    {
        let idx = cat.accession_index();
        sum.not_found = remove.iter().filter(|a| !idx.contains_key(**a)).map(|a| a.to_string()).collect();
        sum.not_found.sort();
    }
    if detail {
        sum.removed_genomes = cat.genomes.iter().filter(|g| remove.contains(g.accession.as_str())).map(|g| (g.accession.clone(), cat.taxa[g.taxon as usize].clone())).collect();
    }
    cat.genomes.retain(|g| !remove.contains(g.accession.as_str()));
    sum.removed = before - cat.genomes.len();
    let mut taxon_id: HashMap<String, u32> = cat.taxa.iter().enumerate().map(|(i, t)| (t.clone(), i as u32)).collect();
    for g in cat.genomes.iter_mut() {
        if let Some(t) = aopts.retaxonomy.get(&g.accession) {
            let id = intern_taxon(&mut cat.taxa, &mut taxon_id, t);
            if id != g.taxon {
                if detail {
                    sum.reclassified.push((g.accession.clone(), cat.taxa[g.taxon as usize].clone(), t.clone()));
                }
                g.taxon = id;
                sum.retaxonomized += 1;
            }
        }
    }
    for r in &aopts.restore {
        let taxon = intern_taxon(&mut cat.taxa, &mut taxon_id, &r.taxonomy);
        cat.genomes.push(GenomeEntry { taxon, ..r.entry.clone() });
        if detail {
            sum.restored_genomes.push((r.entry.accession.clone(), r.taxonomy.clone(), r.entry.pack));
        }
    }
    sum.restored = aopts.restore.len();
    if sum.restored > 0 {
        // keep the genome table in (pack, index) order
        cat.genomes.sort_by_key(|g| (g.pack, g.index));
    }
    taxon_id
}

/// What [`append_archive`] would do with the same arguments, without locking or writing
/// anything: its summary, plus the genomes that would be removed and reclassified.
pub fn preview_append(path: &Path, genomes: &[InputGenome], packs: &[Vec<usize>], refs: &[Option<u32>], aopts: &AppendOptions) -> Result<AppendSummary> {
    if refs.len() != packs.len() {
        bail!("append: one reference entry per pack expected");
    }
    let ar = Archive::open(path)?;
    if let Some(g) = { let idx = ar.catalog.accession_index(); genomes.iter().find(|g| idx.contains_key(g.accession.as_str())) } {
        bail!("append: {} is already in the archive", g.accession);
    }
    check_restore(&ar.catalog, &aopts.restore)?;
    let mut cat = ar.catalog.clone();
    let mut sum = AppendSummary { old_bytes: ar.file_len, ..Default::default() };
    edit_catalog(&mut cat, aopts, &mut sum, true);
    sum.unchanged = genomes.is_empty() && sum.removed == 0 && sum.retaxonomized == 0 && sum.restored == 0;
    sum.build.n_genomes = genomes.len();
    sum.build.n_packs = packs.len();
    sum.build.archive_bytes = ar.file_len;
    sum.with_reference = refs.iter().flatten().count();
    Ok(sum)
}

/// Plan the packs of genomes being appended and the reference pack of each.
///
/// Each new genome gets a *home*: the existing pack (one without a reference itself) of its
/// nearest old relative. With an `order` (see `gcompress order`, run on old and new genomes
/// together), that is the pack of the nearest old genome of the same species in that order.
/// Otherwise, or if its species has no old genome, it is the pack holding the most bases of its
/// species, failing that genus, then family. Genomes sharing a home form new packs that reference
/// it (split at `max_pack_bases`); genomes without a home are planned as in `build`.
/// `retaxonomy` gives the current taxonomy of old genomes (others keep the catalogue's).
pub fn plan_append(
    cat: &Catalog,
    retaxonomy: &HashMap<String, String>,
    genomes: &[InputGenome],
    order: Option<&HashMap<String, usize>>,
    opts: &crate::plan::PlanOptions,
) -> (Vec<Vec<usize>>, Vec<Option<u32>>) {
    fn key(t: &str, level: usize) -> Option<&str> {
        match level {
            0 => Some(t),
            1 => t.find(";s__").map(|i| &t[..i]),
            _ => t.find(";g__").map(|i| &t[..i]),
        }
    }
    let tax_of = |g: &GenomeEntry| -> &str { retaxonomy.get(&g.accession).map(|s| s.as_str()).unwrap_or(&cat.taxa[g.taxon as usize]) };
    let usable = |g: &GenomeEntry| cat.packs[g.pack as usize].ref_pack.is_none();
    let mut home: Vec<Option<u32>> = vec![None; genomes.len()];

    // 1. nearest old genome of the same species in the order
    if let Some(ord) = order {
        // (rank, Some(old genome) | None(new genome index))
        let mut seq: Vec<(usize, Result<usize, usize>)> = Vec::new();
        for (i, g) in cat.genomes.iter().enumerate() {
            if let Some(&r) = ord.get(&g.accession) {
                if usable(g) {
                    seq.push((r, Ok(i)));
                }
            }
        }
        for (i, g) in genomes.iter().enumerate() {
            if let Some(&r) = ord.get(crate::catalog::normalize_accession(&g.accession)) {
                seq.push((r, Err(i)));
            }
        }
        seq.sort_by_key(|x| x.0);
        let tax_at = |k: usize| -> &str {
            match seq[k].1 {
                Ok(o) => tax_of(&cat.genomes[o]),
                Err(n) => &genomes[n].taxonomy,
            }
        };
        for k in 0..seq.len() {
            let Err(ni) = seq[k].1 else { continue };
            let t = genomes[ni].taxonomy.as_str();
            let mut best: Option<(usize, u32)> = None;
            // walk left and right within the species' run
            let mut l = k;
            while l > 0 && tax_at(l - 1) == t {
                l -= 1;
                if let Ok(o) = seq[l].1 {
                    best = Some((k - l, cat.genomes[o].pack));
                    break;
                }
            }
            let mut r = k + 1;
            while r < seq.len() && tax_at(r) == t && best.is_none_or(|b| r - k < b.0) {
                if let Ok(o) = seq[r].1 {
                    best = Some((r - k, cat.genomes[o].pack));
                    break;
                }
                r += 1;
            }
            home[ni] = best.map(|b| b.1);
        }
    }

    // 2. taxonomy majority for the rest
    if home.iter().any(|h| h.is_none()) {
        let mut old: HashMap<(usize, &str), HashMap<u32, u64>> = HashMap::new();
        for g in cat.genomes.iter().filter(|g| usable(g)) {
            let t = tax_of(g);
            for level in 0..3 {
                if let Some(k) = key(t, level) {
                    *old.entry((level, k)).or_default().entry(g.pack).or_default() += g.seq_len.max(1);
                }
            }
        }
        for (i, g) in genomes.iter().enumerate() {
            if home[i].is_some() {
                continue;
            }
            for level in 0..3 {
                if let Some(m) = key(&g.taxonomy, level).and_then(|k| old.get(&(level, k))) {
                    home[i] = m.iter().max_by_key(|&(&p, &b)| (b, std::cmp::Reverse(p))).map(|(&p, _)| p);
                    break;
                }
            }
        }
    }

    // 3. group by home, in order; split each group at max_pack_bases (and the codec limit)
    const LIMIT: u64 = 4_000_000_000;
    let rank = |i: usize| order.and_then(|o| o.get(crate::catalog::normalize_accession(&genomes[i].accession)).copied()).unwrap_or(usize::MAX);
    let mut idx: Vec<usize> = (0..genomes.len()).collect();
    idx.sort_by(|&a, &b| (rank(a), genomes[a].taxonomy.as_str(), genomes[a].accession.as_str()).cmp(&(rank(b), genomes[b].taxonomy.as_str(), genomes[b].accession.as_str())));
    let mut groups: Vec<(u32, Vec<usize>)> = Vec::new();
    let mut gi: HashMap<u32, usize> = HashMap::new();
    let mut homeless: Vec<usize> = Vec::new();
    for &i in &idx {
        match home[i] {
            Some(p) if cat.packs[p as usize].raw_bytes + genomes[i].est_bases < LIMIT => {
                let k = *gi.entry(p).or_insert_with(|| {
                    groups.push((p, Vec::new()));
                    groups.len() - 1
                });
                groups[k].1.push(i);
            }
            _ => homeless.push(i),
        }
    }
    let mut packs = Vec::new();
    let mut refs = Vec::new();
    for (p, members) in groups {
        let cap = opts.max_pack_bases.min(LIMIT - cat.packs[p as usize].raw_bytes).max(1);
        let mut cur: Vec<usize> = Vec::new();
        let mut bases = 0u64;
        for i in members {
            let b = genomes[i].est_bases;
            if !cur.is_empty() && bases + b > cap {
                packs.push(std::mem::take(&mut cur));
                refs.push(Some(p));
                bases = 0;
            }
            cur.push(i);
            bases += b;
        }
        if !cur.is_empty() {
            packs.push(cur);
            refs.push(Some(p));
        }
    }
    if !homeless.is_empty() {
        let sub: Vec<InputGenome> = homeless.iter().map(|&i| genomes[i].clone()).collect();
        for pk in crate::plan::plan_packs(&sub, order, opts) {
            packs.push(pk.into_iter().map(|j| homeless[j]).collect());
            refs.push(None);
        }
    }
    (packs, refs)
}

/// Add genomes to an existing archive in place: new packs, then a new catalogue and footer are
/// written after the current end of file (the old catalogue becomes dead bytes). Existing packs
/// are not touched. On error the file is truncated back to its original length; if the process
/// is killed instead, the unfinished tail is ignored by [`Archive::open`] (the previous footer
/// is still in the file) and removed by the next append or by [`repair_archive`]. The file is
/// locked for the duration, so a second concurrent append fails instead of interleaving.
/// `genomes`/`packs`/`refs` come from [`plan_append`] (or `plan_packs` with no references) on
/// only the genomes to add; accessions already in the archive are skipped by the caller via
/// [`Archive::new_genomes`]. A pack with a reference matches against that existing pack, which is
/// then decoded whenever the new pack is.
pub fn append_archive(path: &Path, genomes: &[InputGenome], packs: &[Vec<usize>], refs: &[Option<u32>], opts: &BuildOptions, aopts: &AppendOptions) -> Result<AppendSummary> {
    if refs.len() != packs.len() {
        bail!("append: one reference entry per pack expected");
    }
    // lock before reading the catalogue, so two appends cannot both start from the same end
    let file = std::fs::OpenOptions::new().write(true).open(path).with_context(|| format!("opening {} for writing", path.display()))?;
    lock_exclusive(&file, path)?;
    let ar = Archive::open(path)?;
    let old_len = ar.file_len;
    if let Some(g) = { let idx = ar.catalog.accession_index(); genomes.iter().find(|g| idx.contains_key(g.accession.as_str())) } {
        bail!("append: {} is already in the archive (was it changed by another append?)", g.accession);
    }
    check_restore(&ar.catalog, &aopts.restore)?;
    if opts.verify {
        ar.verify_restore(&aopts.restore)?;
    }
    if ar.trailing_bytes > 0 {
        // left by an interrupted append
        file.set_len(old_len)?;
    }
    let mut cat = ar.catalog.clone();
    let mut sum = AppendSummary { old_bytes: old_len, ..Default::default() };

    // catalogue edits: removals and reclassification
    let mut taxon_id = edit_catalog(&mut cat, aopts, &mut sum, false);
    if genomes.is_empty() && sum.removed == 0 && sum.retaxonomized == 0 && sum.restored == 0 {
        // a new catalogue would only add dead space (31 MB each time on GTDB R232)
        sum.unchanged = true;
        sum.build.archive_bytes = old_len;
        return Ok(sum);
    }
    for g in genomes {
        intern_taxon(&mut cat.taxa, &mut taxon_id, &g.taxonomy);
    }
    // drop taxonomy strings no longer used
    let mut used = vec![false; cat.taxa.len()];
    for g in &cat.genomes {
        used[g.taxon as usize] = true;
    }
    for g in genomes {
        used[taxon_id[g.taxonomy.as_str()] as usize] = true;
    }
    let mut remap = vec![u32::MAX; cat.taxa.len()];
    let mut taxa = Vec::new();
    for (i, t) in cat.taxa.iter().enumerate() {
        if used[i] {
            remap[i] = taxa.len() as u32;
            taxa.push(t.clone());
        }
    }
    for g in cat.genomes.iter_mut() {
        g.taxon = remap[g.taxon as usize];
    }
    cat.taxa = taxa;
    let taxon_id: HashMap<String, u32> = cat.taxa.iter().enumerate().map(|(i, t)| (t.clone(), i as u32)).collect();

    let result = (|| -> Result<u64> {
        use std::io::{Seek, SeekFrom};
        let mut f = file.try_clone()?;
        f.seek(SeekFrom::Start(old_len))?;
        let mut w = BufWriter::with_capacity(8 << 20, f);
        sum.build.n_packs = packs.len();
        let none = vec![None; packs.len()];
        let refs = if opts.codec.anchors == 0 { refs } else { &none[..] };
        sum.with_reference = refs.iter().filter(|r| r.is_some()).count();
        let (pe, mut ge, pos) = write_packs(&mut w, old_len, genomes, packs, cat.packs.len(), &taxon_id, opts, &mut sum.build, Some((refs, &ar)))?;
        ge.sort_by_key(|g| (g.pack, g.index));
        sum.build.n_genomes = ge.len();
        cat.packs.extend(pe);
        cat.genomes.extend(ge);
        cat.params = format!("{} | append {}: {}", cat.params, crate::timestamp::now_iso(), opts.params);
        let end = write_catalog(&mut w, pos, &cat)?;
        w.flush()?;
        w.get_ref().sync_all()?;
        Ok(end)
    })();
    match result {
        Ok(end) => {
            sum.build.archive_bytes = end;
            Ok(sum)
        }
        Err(e) => {
            let _ = file.set_len(old_len);
            Err(e.context("append failed; archive restored to its previous state"))
        }
    }
}

pub struct Archive {
    file: File,
    pub catalog: Catalog,
    /// End of the archive: the byte after its footer.
    pub file_len: u64,
    /// Bytes in the file after `file_len` (an interrupted append); 0 normally.
    pub trailing_bytes: u64,
    /// Size of the compressed catalogue (it ends where the footer begins).
    pub catalog_bytes: u64,
    /// Container format version from the superblock.
    pub format_version: u32,
}


/// Take an exclusive advisory lock on an archive being modified (released when `file` closes).
fn lock_exclusive(file: &File, path: &Path) -> Result<()> {
    match file.try_lock() {
        Ok(()) => Ok(()),
        Err(std::fs::TryLockError::WouldBlock) => bail!("{} is being modified by another gcompress process", path.display()),
        Err(std::fs::TryLockError::Error(e)) => {
            eprintln!("warning: cannot lock {} ({e}); continuing without a lock", path.display());
            Ok(())
        }
    }
}

/// The compressed catalogue of the footer at `pos`, if those 40 bytes are a footer whose
/// catalogue ends exactly at `pos` and matches its checksum.
fn catalog_at(file: &File, pos: u64, strict: bool) -> Result<Option<Vec<u8>>> {
    let mut ft = [0u8; FOOTER_LEN as usize];
    file.read_exact_at(&mut ft, pos)?;
    if &ft[..8] != FOOT_MAGIC {
        return Ok(None);
    }
    let u64at = |o: usize| u64::from_le_bytes(ft[o..o + 8].try_into().unwrap());
    let (off, len, hash) = (u64at(8), u64at(16), u64at(24));
    let ver = u32::from_le_bytes(ft[32..36].try_into().unwrap());
    // the catalogue sits between the superblock and its footer; this also bounds the allocation
    if off < 16 || off.checked_add(len) != Some(pos) {
        if strict {
            bail!("corrupt archive footer");
        }
        return Ok(None);
    }
    if ver != FORMAT_VERSION {
        if strict {
            bail!("unsupported archive format version {ver}");
        }
        return Ok(None);
    }
    let mut cat = vec![0u8; len as usize];
    file.read_exact_at(&mut cat, off)?;
    if xxh3_64(&cat) != hash {
        if strict {
            bail!("catalogue checksum mismatch");
        }
        return Ok(None);
    }
    Ok(Some(cat))
}

/// Search backwards from the end of the file for the last complete footer.
fn find_last_footer(file: &File, file_len: u64) -> Result<Option<(u64, Vec<u8>)>> {
    const CHUNK: u64 = 8 << 20;
    let mut hi = file_len;
    let mut buf = Vec::new();
    while hi > 16 {
        let lo = hi.saturating_sub(CHUNK);
        // overlap the previous chunk so a magic straddling the boundary is seen
        let end = (hi + FOOT_MAGIC.len() as u64 - 1).min(file_len);
        buf.resize((end - lo) as usize, 0);
        file.read_exact_at(&mut buf, lo)?;
        for i in memchr::memmem::rfind_iter(&buf, FOOT_MAGIC) {
            let pos = lo + i as u64;
            if pos + FOOTER_LEN <= file_len {
                if let Some(cat) = catalog_at(file, pos, false)? {
                    return Ok(Some((pos, cat)));
                }
            }
        }
        hi = lo;
    }
    Ok(None)
}

/// Remove the bytes an interrupted append left after the last complete footer.
/// Returns the number of bytes removed (0 if the archive was already clean).
pub fn repair_archive(path: &Path) -> Result<u64> {
    let file = std::fs::OpenOptions::new().write(true).open(path).with_context(|| format!("opening {} for writing", path.display()))?;
    lock_exclusive(&file, path)?;
    let ar = Archive::open_quiet(path)?;
    if ar.trailing_bytes > 0 {
        file.set_len(ar.file_len)?;
        file.sync_all()?;
    }
    Ok(ar.trailing_bytes)
}

impl Archive {
    /// Open an archive. If the file does not end in a footer (an append was killed part-way),
    /// the last complete footer before the end is used and a warning is printed.
    pub fn open(path: &Path) -> Result<Archive> {
        let ar = Self::open_quiet(path)?;
        if ar.trailing_bytes > 0 {
            eprintln!(
                "warning: {}: ignoring {} bytes after the last complete footer (an append that is running or was interrupted); `gcompress repair` removes them",
                path.display(),
                ar.trailing_bytes
            );
        }
        Ok(ar)
    }

    /// [`Self::open`] without the warning; `trailing_bytes` tells whether there is a stale tail.
    pub fn open_quiet(path: &Path) -> Result<Archive> {
        let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
        let real_len = file.metadata()?.len();
        if real_len < 16 + FOOTER_LEN {
            bail!("{} is too small to be a gcompress archive", path.display());
        }
        let mut sb = [0u8; 16];
        file.read_exact_at(&mut sb, 0)?;
        if &sb[..8] != SUPER_MAGIC {
            bail!("{} is not a gcompress archive", path.display());
        }
        let (foot, cat) = match catalog_at(&file, real_len - FOOTER_LEN, true)? {
            Some(cat) => (real_len - FOOTER_LEN, cat),
            None => find_last_footer(&file, real_len)?.context("archive footer missing (incomplete write?)")?,
        };
        let raw = zstd::stream::decode_all(&cat[..])?;
        let catalog = Catalog::deserialize(&raw)?;
        // every pack lies between the superblock and the catalogue, so a pack's length is safe
        // to allocate and read
        let packs_end = foot - cat.len() as u64;
        if let Some(i) = catalog.packs.iter().position(|p| p.offset < SUPERBLOCK_LEN || p.offset.checked_add(p.len).is_none_or(|end| end > packs_end)) {
            bail!("catalogue places pack {i} outside the archive");
        }
        let file_len = foot + FOOTER_LEN;
        let format_version = u32::from_le_bytes(sb[8..12].try_into().unwrap());
        Ok(Archive { file, catalog, file_len, trailing_bytes: real_len - file_len, catalog_bytes: cat.len() as u64, format_version })
    }

    /// The subset of `genomes` whose accessions are not yet in the archive.
    pub fn new_genomes(&self, genomes: Vec<InputGenome>) -> (Vec<InputGenome>, usize) {
        let idx = self.catalog.accession_index();
        let n = genomes.len();
        let fresh: Vec<InputGenome> = genomes.into_iter().filter(|g| !idx.contains_key(crate::catalog::normalize_accession(&g.accession))).collect();
        let skipped = n - fresh.len();
        (fresh, skipped)
    }

    /// The genomes that appends have removed and whose bytes are still in their packs.
    ///
    /// The current catalogue no longer names them, but an append never overwrites: every
    /// earlier catalogue is still in the file, each one ending where the packs of the next
    /// append begin. Walking back through them gives the last entry of every removed genome.
    /// Nothing is read when the catalogue accounts for every genome of every pack.
    pub fn removed_genomes(&self) -> Result<Vec<RemovedGenome>> {
        let cat = &self.catalog;
        let stored: u64 = cat.packs.iter().map(|p| p.n_genomes as u64).sum();
        let n_removed = stored.saturating_sub(cat.genomes.len() as u64);
        let mut out = Vec::new();
        if n_removed == 0 {
            return Ok(out);
        }
        let mut known: std::collections::HashSet<(u32, u32)> = cat.genomes.iter().map(|g| (g.pack, g.index)).collect();
        // pack end -> pack start, to step back over the packs an append wrote
        let pack_start: HashMap<u64, u64> = cat.packs.iter().filter(|p| p.len > 0).map(|p| (p.offset + p.len, p.offset)).collect();
        let mut end = self.file_len - FOOTER_LEN - self.catalog_bytes;
        while (out.len() as u64) < n_removed {
            while let Some(&start) = pack_start.get(&end) {
                end = start;
            }
            // what lies before the packs of an append is the footer of the state it started from
            if end < SUPERBLOCK_LEN + FOOTER_LEN {
                break;
            }
            let Some(z) = catalog_at(&self.file, end - FOOTER_LEN, false)? else { break };
            end -= FOOTER_LEN + z.len() as u64;
            let Ok(old) = zstd::stream::decode_all(&z[..]).map_err(anyhow::Error::from).and_then(|raw| Catalog::deserialize(&raw)) else { break };
            for g in old.genomes {
                let in_pack = cat.packs.get(g.pack as usize).is_some_and(|p| g.index < p.n_genomes);
                if in_pack && known.insert((g.pack, g.index)) {
                    let taxonomy = old.taxa.get(g.taxon as usize).cloned().unwrap_or_default();
                    out.push(RemovedGenome { entry: g, taxonomy });
                }
            }
        }
        Ok(out)
    }

    /// Split genomes that are not in the catalogue into those that need no encoding and the
    /// rest. A genome needs none if an append removed it and its input file still has the
    /// stored length and MD5: listing it again is enough. The returned entries carry the
    /// taxonomy of the input, ready for [`AppendOptions::restore`]. Only inputs whose accession
    /// matches a removed genome are read.
    pub fn restorable(&self, genomes: Vec<InputGenome>) -> Result<(Vec<RemovedGenome>, Vec<InputGenome>)> {
        let removed = self.removed_genomes()?;
        if removed.is_empty() || genomes.is_empty() {
            return Ok((Vec::new(), genomes));
        }
        let mut by_accession: HashMap<&str, Vec<&RemovedGenome>> = HashMap::new();
        for r in &removed {
            by_accession.entry(r.entry.accession.as_str()).or_default().push(r);
        }
        let found: Vec<Option<RemovedGenome>> = genomes
            .par_iter()
            .map(|g| {
                let Some(candidates) = by_accession.get(crate::catalog::normalize_accession(&g.accession)) else { return Ok(None) };
                let data = read_genome_file(&g.path)?;
                let md5 = pack::md5_of(&data);
                let same = candidates.iter().find(|r| r.entry.raw_size == data.len() as u64 && r.entry.md5 == md5);
                Ok(same.map(|r| RemovedGenome { entry: r.entry.clone(), taxonomy: g.taxonomy.clone() }))
            })
            .collect::<Result<_>>()?;
        let (mut restore, mut fresh) = (Vec::new(), Vec::new());
        for (g, r) in genomes.into_iter().zip(found) {
            match r {
                Some(r) => restore.push(r),
                None => fresh.push(g),
            }
        }
        Ok((restore, fresh))
    }

    /// Decode every genome to restore from its pack and check its length and MD5.
    fn verify_restore(&self, restore: &[RemovedGenome]) -> Result<()> {
        let mut by_pack: BTreeMap<u32, Vec<&GenomeEntry>> = BTreeMap::new();
        for r in restore {
            by_pack.entry(r.entry.pack).or_default().push(&r.entry);
        }
        by_pack.par_iter().try_for_each(|(&p, entries)| {
            let want: Vec<usize> = entries.iter().map(|e| e.index as usize).collect();
            let d = self.decode_pack_subset(p, Some(&want)).with_context(|| format!("decoding pack {p}"))?;
            let mut buf = Vec::new();
            for e in entries {
                buf.clear();
                d.render_genome(e.index as usize, &mut buf)?;
                if buf.len() as u64 != e.raw_size || pack::md5_of(&buf) != e.md5 {
                    bail!("verify: {} in pack {p} does not decode to its input; it was not restored", e.accession);
                }
            }
            Ok(())
        })
    }

    pub fn read_pack_bytes(&self, pack: u32) -> Result<Vec<u8>> {
        let p = &self.catalog.packs[pack as usize];
        let mut buf = vec![0u8; p.len as usize];
        self.file.read_exact_at(&mut buf, p.offset)?;
        if xxh3_64(&buf) != p.xxh3 {
            bail!("checksum mismatch in pack {pack}");
        }
        Ok(buf)
    }

    /// A pack's directory, headers and record lengths. Only the start of the pack is read: the
    /// sequence, which is nearly all of it, is not.
    pub fn read_pack_index(&self, pack: u32) -> Result<pack::PackIndex> {
        let p = &self.catalog.packs[pack as usize];
        let mut buf = vec![0u8; p.len.min(64 << 10) as usize];
        self.file.read_exact_at(&mut buf, p.offset)?;
        let need = pack::index_len(&pack::read_pack_header(&buf)?)?;
        if need as u64 > p.len {
            bail!("pack {pack}: streams longer than the pack");
        }
        if need > buf.len() {
            let have = buf.len();
            buf.resize(need, 0);
            self.file.read_exact_at(&mut buf[have..], p.offset + have as u64)?;
        }
        pack::read_pack_index(&buf).with_context(|| format!("reading the index of pack {pack}"))
    }

    /// Fetch contigs or parts of contigs, one result per region and in the same order.
    /// Regions in one pack share one decode, which reads no more of the pack's sequence than
    /// the last of them needs.
    pub fn fetch_regions(&self, regions: &[Region]) -> Vec<Result<RegionSeq>> {
        let idx = self.catalog.accession_index();
        let mut out: Vec<Option<Result<RegionSeq>>> = regions.iter().map(|_| None).collect();
        // pack -> (region, genome index in the pack)
        let mut by_pack: BTreeMap<u32, Vec<(usize, usize)>> = BTreeMap::new();
        for (i, r) in regions.iter().enumerate() {
            match idx.get(crate::catalog::normalize_accession(&r.accession)) {
                Some(&id) => {
                    let g = &self.catalog.genomes[id as usize];
                    by_pack.entry(g.pack).or_default().push((i, g.index as usize));
                }
                None => out[i] = Some(Err(anyhow::anyhow!("accession not in archive: {}", r.accession))),
            }
        }
        let fetched: Vec<Vec<(usize, Result<RegionSeq>)>> = by_pack
            .par_iter()
            .map(|(&p, items)| match self.fetch_in_pack(p, items, regions) {
                Ok(v) => v,
                // a pack that cannot be read fails every region in it
                Err(e) => items.iter().map(|&(i, _)| (i, Err(anyhow::anyhow!("{e:#}")))).collect(),
            })
            .collect();
        for (i, r) in fetched.into_iter().flatten() {
            out[i] = Some(r);
        }
        out.into_iter().map(|r| r.expect("every region is answered")).collect()
    }

    fn fetch_in_pack(&self, p: u32, items: &[(usize, usize)], regions: &[Region]) -> Result<Vec<(usize, Result<RegionSeq>)>> {
        let index = self.read_pack_index(p)?;
        let mut out = Vec::with_capacity(items.len());
        // regions that were found, with their residue range in the pack's sequence
        let mut found: Vec<(usize, RegionSeq)> = Vec::new();
        let mut ranges: Vec<(usize, usize)> = Vec::new();
        for &(i, genome) in items {
            let r = &regions[i];
            let locate = || -> Result<(RegionSeq, (usize, usize))> {
                let contigs = index.contigs(genome)?.with_context(|| format!("{} is stored verbatim (its file is not FASTA), so it has no contigs", r.accession))?;
                let c = contigs.iter().find(|c| c.name() == r.contig.as_bytes()).with_context(|| format!("{} has no contig named '{}'", r.accession, r.contig))?;
                let (from, to) = r.range.unwrap_or((1, c.len));
                if r.range.is_some() && (from == 0 || from > to) {
                    bail!("{from}-{to} is not a range: positions start at 1 and FROM must not exceed TO");
                }
                if to > c.len {
                    bail!("contig '{}' of {} has {} residues; {from}-{to} is outside it", r.contig, r.accession, c.len);
                }
                let a = c.start + (from - 1) as usize;
                Ok((RegionSeq { header: c.header.to_vec(), from, to, contig_len: c.len, width: c.width, seq: Vec::new() }, (a, c.start + to as usize)))
            };
            match locate() {
                Ok((seq, range)) => {
                    found.push((i, seq));
                    ranges.push(range);
                }
                Err(e) => out.push((i, Err(e))),
            }
        }
        if !found.is_empty() {
            let seqs = pack::decode_residue_ranges(&self.read_pack_bytes(p)?, &self.reference_of(p)?, &ranges).with_context(|| format!("decoding pack {p}"))?;
            for ((i, mut r), seq) in found.into_iter().zip(seqs) {
                r.seq = seq;
                out.push((i, Ok(r)));
            }
        }
        Ok(out)
    }

    pub fn read_pack_header(&self, pack: u32) -> Result<pack::PackHeader> {
        let p = &self.catalog.packs[pack as usize];
        let n = p.len.min(512) as usize;
        let mut buf = vec![0u8; n];
        self.file.read_exact_at(&mut buf, p.offset)?;
        pack::read_pack_header(&buf)
    }

    pub fn decode_pack(&self, pack: u32) -> Result<DecodedPack> {
        self.decode_pack_subset(pack, None)
    }

    /// Symbols of the reference a pack needs (empty if it has none).
    fn reference_of(&self, pack: u32) -> Result<Vec<u8>> {
        match self.catalog.packs[pack as usize].ref_pack {
            Some(rp) => self.pack_symbols(rp).with_context(|| format!("decoding reference pack {rp} of pack {pack}")),
            None => Ok(Vec::new()),
        }
    }

    /// A pack's sequence symbols, for use as another pack's reference.
    pub fn pack_symbols(&self, pack: u32) -> Result<Vec<u8>> {
        pack::pack_symbols(&self.read_pack_bytes(pack)?, &self.reference_of(pack)?)
    }

    /// Decode a pack (only what genomes `want` need, if given), first decoding its reference.
    pub fn decode_pack_subset(&self, pack: u32, want: Option<&[usize]>) -> Result<DecodedPack> {
        let reference = self.reference_of(pack)?;
        pack::decode_pack_ref(&self.read_pack_bytes(pack)?, want, &reference)
    }

    /// Resolve accessions (RS_/GB_ prefixes allowed) to genome ids.
    pub fn resolve_accessions<'a>(&self, accs: impl Iterator<Item = &'a str>) -> (Vec<u32>, Vec<String>) {
        let idx = self.catalog.accession_index();
        let (mut found, mut missing) = (Vec::new(), Vec::new());
        for a in accs {
            let a = crate::catalog::normalize_accession(a);
            if a.is_empty() {
                continue;
            }
            match idx.get(a) {
                Some(&i) => found.push(i),
                None => missing.push(a.to_string()),
            }
        }
        (found, missing)
    }

    /// Decode the selected genomes in parallel (one task per pack; the genomes of a pack are
    /// then rendered in parallel too) and call `f` with each genome's catalogue entry and its
    /// FASTA bytes. `f` runs on many threads at once and in no particular order; it may take
    /// the buffer (`std::mem::take`) to hand it to another thread without copying.
    /// With `verify`, every genome's MD5 is checked against the catalogue.
    pub fn par_for_each<F>(&self, ids: &[u32], verify: bool, f: F) -> Result<()>
    where
        F: Fn(&GenomeEntry, &mut Vec<u8>) -> Result<()> + Sync,
    {
        let mut by_pack: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
        for &id in ids {
            by_pack.entry(self.catalog.genomes[id as usize].pack).or_default().push(id);
        }
        // one task per reference root: the root pack and the packs that reference it, so the
        // root is decoded once
        let mut by_root: BTreeMap<u32, Vec<(u32, Vec<u32>)>> = BTreeMap::new();
        for (pack, members) in by_pack {
            let root = self.catalog.packs[pack as usize].ref_pack.unwrap_or(pack);
            by_root.entry(root).or_default().push((pack, members));
        }
        type PackMembers = (u32, Vec<u32>);
        let groups: Vec<(u32, Vec<PackMembers>)> = by_root.into_iter().collect();
        let f = &f;
        // Render the genomes of a pack in parallel only when there are fewer packs than
        // threads (a taxon, a list): idle threads then take over MD5, gzip and writing. With
        // more packs every thread already has a pack to decode, and a thread waiting on a
        // parallel render starts decoding another pack while its own is still in memory: on all
        // of R232 at 48 threads that raised peak memory from 27 GB to 45 GB for no gain in speed.
        let par = groups.len() < rayon::current_num_threads();
        groups.par_iter().try_for_each(|(root, items)| -> Result<()> {
            let deps: Vec<&(u32, Vec<u32>)> = items.iter().filter(|(p, _)| p != root).collect();
            let mut root_syms: Option<Vec<u8>> = None;
            if let Some((_, members)) = items.iter().find(|(p, _)| p == root) {
                let d = self.decode_for(*root, members, !deps.is_empty(), &[])?;
                self.render_members(&d, members, verify, par, f)?;
                if !deps.is_empty() {
                    root_syms = Some(d.symbols()?);
                }
            }
            if deps.is_empty() {
                return Ok(());
            }
            let syms = match root_syms {
                Some(s) => s,
                None => self.pack_symbols(*root)?,
            };
            deps.par_iter().try_for_each(|(pack, members)| {
                let d = self.decode_for(*pack, members, false, &syms)?;
                self.render_members(&d, members, verify, par, f)
            })
        })
    }

    /// Decode a pack for `members`: only up to the last of them, unless they are the whole
    /// pack or `full` is requested. `reference` must be the pack's reference symbols, if any.
    fn decode_for(&self, pack: u32, members: &[u32], full: bool, reference: &[u8]) -> Result<DecodedPack> {
        let n_in_pack = self.catalog.packs[pack as usize].n_genomes as usize;
        let want: Vec<usize>;
        let w = if !full && members.len() < n_in_pack {
            want = members.iter().map(|&id| self.catalog.genomes[id as usize].index as usize).collect();
            Some(&want[..])
        } else {
            None
        };
        pack::decode_pack_ref(&self.read_pack_bytes(pack)?, w, reference)
    }

    fn render_members<F>(&self, d: &DecodedPack, members: &[u32], verify: bool, par: bool, f: &F) -> Result<()>
    where
        F: Fn(&GenomeEntry, &mut Vec<u8>) -> Result<()> + Sync,
    {
        // rendering, MD5 and the sink (gzip, file write) are per genome and independent
        let one = |buf: &mut Vec<u8>, id: u32| -> Result<()> {
            let g = &self.catalog.genomes[id as usize];
            buf.clear();
            d.render_genome(g.index as usize, buf)?;
            if verify && (buf.len() as u64 != g.raw_size || pack::md5_of(buf) != g.md5) {
                bail!("verification failed for {}", g.accession);
            }
            f(g, buf)
        };
        if par {
            members.par_iter().try_for_each_init(Vec::new, |buf, &id| one(buf, id))
        } else {
            let mut buf = Vec::new();
            members.iter().try_for_each(|&id| one(&mut buf, id))
        }
    }
}
