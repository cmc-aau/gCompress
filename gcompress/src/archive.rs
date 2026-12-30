//! Archive container: superblock, packs, catalogue, footer.
//!
//! ```text
//! superblock (16 B): "GCZARCH1" | u32le format version | u32le reserved
//! pack payloads (any order; offsets in the catalogue)
//! table blobs, if any (`crate::table`; offsets in the catalogue's table directory)
//! gene blobs, if any (`crate::genes`; offsets in the catalogue's gene set directory)
//! catalogue: `Catalog::to_stored()` (sections, each zstd-compressed)
//! footer (40 B): "GCZFOOT1" | u64le catalogue offset | u64le catalogue length
//!                | u64le xxh3 of compressed catalogue | u32le format version | u32le reserved
//! ```
//!
//! The catalogue always ends where its footer begins. `append` writes new packs, a new catalogue
//! and a new footer after the current footer, so a file may hold several footers; the last
//! complete one is the archive. Bytes after it (an append that was killed) are ignored on open
//! and removed by the next `append` or by `repair`.
//!
//! While it writes, an in-place change (`append`, tables, genes) keeps the archive's previous
//! end in a side file, `<archive>.appending`, so that a reader finds the footer in use at once
//! instead of searching back through what has been written so far (review E6).

use crate::catalog::{Catalog, GenomeEntry, PackEntry};
use crate::gseq::Reference;
use crate::genes::{self, BlobRef, GeneRow, GeneSet, Live};
use crate::pack::{self, CodecOptions, DecodedPack, GenomeMeta, StreamInfo};
use crate::plan::InputGenome;
use crate::table::{NewTable, TableEntry};
use anyhow::{anyhow, bail, Context, Result};
use rayon::prelude::*;
use std::borrow::Cow;
use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::os::unix::fs::FileExt;
use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::mpsc::sync_channel;
use std::time::Instant;
use xxhash_rust::xxh3::xxh3_64;

pub const SUPER_MAGIC: &[u8; 8] = b"GCZARCH1";
pub const FOOT_MAGIC: &[u8; 8] = b"GCZFOOT1";
/// Version 3: gseq streams are GSQ5/GSQ6 (range coder, single-table literal model).
/// Versions 1 and 2 (GSQ3/GSQ4 streams; version 2 with a sectioned catalogue) are not read.
pub const FORMAT_VERSION: u32 = 3;
pub const SUPERBLOCK_LEN: u64 = 16;
pub const FOOTER_LEN: u64 = 40;
/// Genomes whose MD5 is checked together: up to this many, or this many bytes of FASTA.
const VERIFY_BATCH_GENOMES: usize = 64;
const VERIFY_BATCH_BYTES: u64 = 64 << 20;

/// Read a genome file, transparently decompressing gzip (including multi-member).
pub fn read_genome_file(path: &str) -> Result<Vec<u8>> {
    let mut f = File::open(path).with_context(|| format!("opening {path}"))?;
    let mut buf = Vec::new();
    f.read_to_end(&mut buf)?;
    match input_compression(&buf) {
        InputCompression::Gzip => {
            let mut out = Vec::with_capacity(buf.len() * 4);
            flate2::read::MultiGzDecoder::new(&buf[..]).read_to_end(&mut out).with_context(|| format!("gunzip {path}"))?;
            Ok(out)
        }
        InputCompression::Zstd => {
            let mut out = Vec::with_capacity(buf.len() * 4);
            zstd::stream::read::Decoder::new(&buf[..])?.read_to_end(&mut out).with_context(|| format!("zstd -d {path}"))?;
            Ok(out)
        }
        InputCompression::Unsupported(what) => bail!("{path} is {what}-compressed; gCompress reads plain, gzip and zstd files"),
        InputCompression::Plain => Ok(buf),
    }
}

/// How an input file is compressed, by its first bytes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InputCompression {
    Plain,
    Gzip,
    Zstd,
    /// A format gCompress does not read (bzip2, xz), named.
    Unsupported(&'static str),
}

/// How a file that starts with `head` (its first 6 bytes, or all of a shorter file) is
/// compressed.
pub fn input_compression(head: &[u8]) -> InputCompression {
    if head.starts_with(&[0x1f, 0x8b]) {
        InputCompression::Gzip
    } else if head.starts_with(&[0x28, 0xb5, 0x2f, 0xfd]) || (head.len() >= 4 && head[0] & 0xf0 == 0x50 && head[1..4] == [0x2a, 0x4d, 0x18]) {
        // a frame, or a skippable frame before it (pzstd writes one first)
        InputCompression::Zstd
    } else if head.starts_with(b"BZh") && head.get(3).is_some_and(|b| (b'1'..=b'9').contains(b)) && (head.len() < 6 || head[4..6] == *b"1A" || head[4..6] == [0x17, 0x72]) {
        // "BZh", the block size, and the start of a block or of the end of an empty stream: a
        // table whose first column is named BZhang_id is none
        InputCompression::Unsupported("bzip2")
    } else if head.starts_with(&[0xfd, b'7', b'z', b'X', b'Z', 0]) {
        InputCompression::Unsupported("xz")
    } else {
        InputCompression::Plain
    }
}

#[derive(Default)]
pub struct BuildOptions {
    pub codec: CodecOptions,
    pub params: String,
    pub verbose: bool,
    /// Decode every pack right after encoding it and check each genome's size and MD5 against
    /// the input, so a pack that cannot be read back is never written.
    pub verify: bool,
    /// Free-form key/value pairs for the catalogue. On append a pair replaces the value of its
    /// key, and a pair with an empty value removes the key.
    pub meta: Vec<(String, String)>,
    /// Memory budget in bytes: a pack is started only while the estimated memory of the packs
    /// being encoded stays within it. `None` starts a pack on every thread, or, with
    /// [`CodecOptions::pieces`], one for every [`THREADS_PER_PACK`] threads.
    pub max_memory: Option<u64>,
    /// Replace `<out>.tmp` left by a build to the same output that was stopped (a build that
    /// is running is never replaced).
    pub force: bool,
    /// Tables of metadata to store (`build` only; `append` takes them in [`AppendOptions`]).
    pub tables: Vec<NewTable>,
    /// Leave out a genome whose input cannot be read, and go on (`build` only, review U1):
    /// its pack is encoded without it, and a pack with none left is not written.
    /// [`BuildSummary::failed`] lists them.
    pub keep_going: bool,
    /// Accessions of the representative genomes, which the catalogue then marks. `append`
    /// takes them in [`AppendOptions`].
    pub representatives: std::collections::HashSet<String>,
    /// The pack that each pack copies from, if any (`build` only; empty: none does), as
    /// [`crate::plan::plan_build`] gives them: packs that copy from another come after all those
    /// that do not.
    pub references: Vec<Option<u32>>,
    /// Genes to store with the genomes (`build` only; [`add_genes`] adds them to an archive).
    pub genes: Option<BuildGenes>,
}

/// The genes of a build: what [`add_genes`] takes. The rows of genomes that
/// [`BuildOptions::keep_going`] leaves out are left out too.
pub struct BuildGenes {
    pub rows: Vec<GeneRow>,
    pub options: GeneAddOptions,
}

/// The error of a build whose genomes were stored and whose genes were not: `out` was not
/// written, and the archive, complete but without genes, is kept beside it.
#[derive(Debug)]
pub struct GenesNotStored {
    pub out: std::path::PathBuf,
    /// The archive without genes ([`without_genes_path`]).
    pub kept: std::path::PathBuf,
    pub summary: BuildSummary,
    source: anyhow::Error,
}

impl std::fmt::Display for GenesNotStored {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{} was not written, as its genes could not be stored. The archive without genes is kept as {}: `gcompress genes add` can add them once they fit", self.out.display(), self.kept.display())
    }
}

impl std::error::Error for GenesNotStored {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(self.source.as_ref())
    }
}

/// Where a build of `out` keeps the archive if its genes cannot be stored:
/// `gtdb.without-genes.gcz` for `gtdb.gcz`.
pub fn without_genes_path(out: &Path) -> std::path::PathBuf {
    let name = out.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    out.with_file_name(format!("{}.without-genes.gcz", name.strip_suffix(".gcz").unwrap_or(&name)))
}

/// Check the genes table of a build against its genomes before anything is encoded: every row
/// names one of the genomes, none of them twice, and the genes of the first row fit its genome
/// and the profile (the wrong profile fails for every genome, so for the first).
pub fn check_build_genes(genomes: &[InputGenome], genes: &BuildGenes) -> Result<()> {
    let paths: HashMap<&str, &str> = genomes.iter().map(|g| (crate::catalog::normalize_accession(&g.accession), g.path.as_str())).collect();
    genes::check_gene_rows(&genes.rows, &|a| paths.contains_key(a))?;
    let o = &genes.options;
    if o.profile != genes::PROFILE_PRODIGAL && o.scores == Some(true) {
        bail!("--gene-scores applies to Prodigal's GFF files; other profiles keep every attribute");
    }
    let Some(first) = genes.rows.first() else { return Ok(()) };
    let data = read_genome_file(paths[crate::catalog::normalize_accession(&first.accession)])?;
    check_genes_of(&data, first, o.profile, o.scores.unwrap_or(false))
}

/// Check the genes of one row of a genes table against `data`, the FASTA text of its genome, as
/// adding them does.
pub fn check_genes_of(data: &[u8], row: &GeneRow, profile: u8, scores: bool) -> Result<()> {
    (|| -> Result<()> {
        let gff = genes::read_text_file(&row.gff)?;
        let fna = row.fna.as_deref().map(genes::read_text_file).transpose()?;
        let faa = row.faa.as_deref().map(genes::read_text_file).transpose()?;
        let rna = row.rna.as_deref().map(genes::read_text_file).transpose()?;
        let input = genes::GeneInput { gff: &gff, fna: fna.as_deref(), faa: faa.as_deref(), rna: rna.as_deref(), table: row.table };
        if crate::gff::is_generic(profile) {
            crate::gff::parse_gff(&input, &crate::gff::raw_contigs(data), profile)?;
        } else {
            let contigs = genes::contigs_of(data);
            let (gg, hash) = genes::parse_prodigal(&input, &contigs, scores)?;
            genes::BlobGenome::new(0, &gg, hash, &contigs)?;
        }
        Ok(())
    })()
    .with_context(|| format!("the genes of {} ({}) do not fit its genome with --gene-profile {}", row.accession, row.gff, genes::profile_name(profile)))
}

/// Check, before a build with genes, that [`without_genes_path`] is free or may be replaced.
pub fn check_without_genes(out: &Path, force: bool) -> Result<()> {
    let kept = without_genes_path(out);
    match kept.symlink_metadata() {
        Ok(m) if m.is_dir() => bail!("{} is a directory; the build would keep its archive there if the genes did not fit", kept.display()),
        Ok(_) if !force => bail!("{} exists, kept by a build whose genes could not be stored; add its genes with `gcompress genes add`, remove it, or replace it with --force", kept.display()),
        Ok(_) => match File::open(&kept).map(|f| f.try_lock()) {
            Ok(Err(std::fs::TryLockError::WouldBlock)) => bail!("{} is being modified by another gcompress process; --force would replace it if the genes did not fit", kept.display()),
            _ => Ok(()),
        },
        _ => Ok(()),
    }
}

/// Move the archive at `tmp` to [`without_genes_path`], or to a numbered name beside it where
/// that one may not be replaced: it appeared during the build, or a process is at work on it.
fn keep_without_genes(tmp: &Path, out: &Path, force: bool) -> std::io::Result<std::path::PathBuf> {
    let kept = without_genes_path(out);
    let busy = |p: &Path| File::open(p).is_ok_and(|f| matches!(f.try_lock(), Err(std::fs::TryLockError::WouldBlock)));
    let mut to = kept.clone();
    let mut n = 1;
    while to.symlink_metadata().is_ok() && !(n == 1 && force && !busy(&to)) {
        n += 1;
        if n > 1000 {
            return Err(std::io::Error::new(std::io::ErrorKind::AlreadyExists, "no free name"));
        }
        let name = kept.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
        to = kept.with_file_name(format!("{}.{n}.gcz", name.strip_suffix(".gcz").unwrap_or(&name)));
    }
    std::fs::rename(tmp, &to)?;
    Ok(to)
}

/// Estimated peak memory of encoding a pack of `bases` residues with `reference` reference
/// symbols: the FASTA text, the symbols, the matcher's index and the encoded pack. Measured
/// on one thread: 2.3 bytes per base for packs of one species (0.42 and 1.64 Gbp) and 3.5 for
/// a pack pooled from 600 species (1.20 Gbp); the larger figure is used. The share of a
/// reference is not measured and is taken to be the same.
pub fn build_memory(bases: u64, reference: u64) -> u64 {
    BUILD_MEMORY_BASE + (bases.saturating_add(reference)).saturating_mul(7) / 2
}
const BUILD_MEMORY_BASE: u64 = 64 << 20;

/// Apply `set` to catalogue metadata: a pair replaces the value of its key, in place, and an
/// empty value removes the key.
pub fn merge_meta(meta: &mut Vec<(String, String)>, set: &[(String, String)]) {
    for (k, v) in set {
        match (meta.iter().position(|(mk, _)| mk == k), v.is_empty()) {
            (Some(i), true) => {
                meta.remove(i);
            }
            (Some(i), false) => meta[i].1 = v.clone(),
            (None, true) => {}
            (None, false) => meta.push((k.clone(), v.clone())),
        }
    }
}

/// Run `f` on every item in parallel. With a `budget`, an item is started only while the
/// estimated memory (`cost`) of the items in progress, itself included, stays within the
/// budget; an item that exceeds the budget by itself runs alone. Items start in order. After
/// an error no further item is started, and the first error is returned.
pub fn par_budgeted<T, C, F>(items: &[T], budget: Option<u64>, cost: C, f: F) -> Result<()>
where
    T: Sync,
    C: Fn(&T) -> u64,
    F: Fn(&T) -> Result<()> + Sync,
{
    let Some(budget) = budget else {
        return items.par_iter().try_for_each(&f);
    };
    // Where the budget cannot hold anything back, the pool schedules the items itself. It
    // spreads its threads over the list, where the loop below takes the items in order: when
    // the large items sit together (the pooled packs of an archive do), taking them in order
    // has every thread on a large one at the same time.
    if largest_together(items, &cost) <= budget {
        return items.par_iter().try_for_each(&f);
    }
    let gate = Gate::new(budget);
    rayon::in_place_scope(|s| {
        for item in items {
            let Some(pass) = gate.enter(cost(item)) else { return };
            let (gate, f) = (&gate, &f);
            s.spawn(move |_| {
                let _pass = pass;
                if !gate.stopped() {
                    gate.note(f(item));
                }
            });
        }
    });
    gate.finish()
}

/// As [`par_budgeted`] for items that share their work out to the pool ([`crate::share`]), of which
/// at most `at_once` are started at a time.
fn par_sharing<T, C, F>(items: &[T], at_once: usize, budget: Option<u64>, cost: C, f: F) -> Result<()>
where
    T: Sync,
    C: Fn(&T) -> u64,
    F: Fn(&T) -> Result<()> + Sync,
{
    let (gate, places) = (Gate::new(budget.unwrap_or(u64::MAX)), Gate::new(at_once as u64));
    rayon::in_place_scope(|s| {
        for item in items {
            let (Some(pass), Some(place)) = (gate.enter(cost(item)), places.enter(1)) else { return };
            let (gate, f) = (&gate, &f);
            s.spawn(move |_| {
                let _held = (pass, place);
                if !gate.stopped() {
                    gate.note(f(item));
                }
            });
        }
    });
    gate.finish()
}

/// How many threads there are for each pack that is encoded in pieces ([`CodecOptions::pieces`]).
/// With fewer, packs would take more memory; with more, threads would often have nothing to do, for a
/// genome has only so many pieces.
pub const THREADS_PER_PACK: usize = 4;

/// Lets work start while the memory of what is running stays within a budget, and keeps the
/// first error, after which nothing starts.
struct Gate {
    state: std::sync::Mutex<(u64, Option<anyhow::Error>)>,
    cv: std::sync::Condvar,
    budget: u64,
}

/// The share of the budget one item holds, given back when it is dropped; then the share it
/// was let in under, if any, is let go of.
struct Pass<'a>(&'a Gate, u64, Option<Arc<Pass<'a>>>);

impl Drop for Pass<'_> {
    fn drop(&mut self) {
        self.0.lock().0 -= self.1;
        self.0.cv.notify_all();
    }
}

impl Gate {
    fn new(budget: u64) -> Gate {
        Gate { state: Default::default(), cv: Default::default(), budget: budget.max(1) }
    }

    fn lock(&self) -> std::sync::MutexGuard<'_, (u64, Option<anyhow::Error>)> {
        self.state.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// Wait until `cost` fits (an item over the budget runs alone); `None` after an error.
    fn enter(&self, cost: u64) -> Option<Pass<'_>> {
        let c = cost.clamp(1, self.budget);
        let mut st = self.lock();
        loop {
            if st.1.is_some() {
                return None;
            }
            if st.0 == 0 || st.0.saturating_add(c) <= self.budget {
                st.0 += c;
                return Some(Pass(self, c, None));
            }
            if rayon::current_thread_index().is_some() {
                // a pool thread must not sleep on work that only the pool can finish: it runs
                // queued tasks while it waits
                drop(st);
                if !matches!(rayon::yield_now(), Some(rayon::Yield::Executed)) {
                    std::thread::sleep(std::time::Duration::from_millis(1));
                }
                st = self.lock();
            } else {
                st = self.cv.wait(st).unwrap_or_else(|e| e.into_inner());
            }
        }
    }

    fn stopped(&self) -> bool {
        self.lock().1.is_some()
    }

    fn note(&self, r: Result<()>) {
        if let Err(e) = r {
            self.lock().1.get_or_insert(e);
            self.cv.notify_all();
        }
    }

    fn finish(self) -> Result<()> {
        self.state.into_inner().unwrap_or_else(|e| e.into_inner()).1.map_or(Ok(()), Err)
    }
}

/// A pack, and the ids of the genomes wanted from it.
type PackMembers = (u32, Vec<u32>);

/// Genomes to render and pass on, with their decoded pack and its share of the budget, which
/// are let go in this order.
struct Batch<'s> {
    ids: &'s [u32],
    pack: Arc<DecodedPack>,
    _pass: Arc<Pass<'s>>,
}

/// Decoding packs and passing on their genomes as tasks of a thread pool (see
/// [`Archive::par_for_each_or`]). A pack is decoded by one task, which leaves its genomes to
/// others and ends, and is freed by the last of them: no thread waits for a pack. A thread
/// that waits in a parallel loop takes up other work meanwhile, here the next pack, and its own
/// then stays in memory, and in the budget, until that one is done.
struct PackWork<'a, 's, F, D> {
    ar: &'a Archive,
    verify: bool,
    batch: u64,
    prepare: Option<&'a (dyn Fn(u32) + Sync)>,
    damaged: &'a D,
    f: &'a F,
    gate: &'s Gate,
    /// For the packs of a group that is over the budget by itself. Such a group runs alone,
    /// and its packs are decoded only as they fit in the budget, counted here.
    within: Option<&'s Gate>,
    held_percent: u64,
    /// How many tasks may work on genomes at once.
    lanes: usize,
    /// The genomes of the packs decoded so far, the oldest first, and how many tasks work
    /// through them.
    queue: std::sync::Mutex<(std::collections::VecDeque<Batch<'s>>, usize)>,
    /// Buffers to render into, used again: a set for each thread of the pool, which keeps them.
    /// Growing a buffer that another thread allocated waits for the allocator's lock on that
    /// thread's memory.
    spare: Vec<std::sync::Mutex<Vec<Vec<u8>>>>,
}

impl<'s, F, D> PackWork<'_, 's, F, D>
where
    F: Fn(&GenomeEntry, &mut Vec<u8>) -> Result<()> + Sync,
    D: Fn(u32, &[u32], anyhow::Error) -> Result<()> + Sync,
{
    /// The packs of one reference pack: `root` itself, if it is among them, and those that
    /// need it.
    fn group<'w>(&'w self, s: &rayon::Scope<'w>, root: u32, items: &'s [PackMembers], pass: Arc<Pass<'s>>) {
        let has_deps = items.iter().any(|(p, _)| *p != root);
        // the share of one pack: the group's, or its own of a group that is over the budget
        let over = self.within.filter(|_| self.ar.group_cost(root, items, self.held_percent) > self.gate.budget);
        let share_of = |pack: u32, members: &[u32]| -> Option<Arc<Pass<'s>>> {
            let Some(within) = over else { return Some(Arc::clone(&pass)) };
            let mut own = within.enter(self.ar.pack_cost(pack, members, root, has_deps, self.held_percent))?;
            own.2 = Some(Arc::clone(&pass));
            Some(Arc::new(own))
        };
        let mut root_syms = None;
        if let Some((_, members)) = items.iter().find(|(p, _)| *p == root) {
            if self.gate.stopped() {
                return;
            }
            let Some(pass) = share_of(root, members) else { return };
            match self.ar.decode_for(root, members, has_deps, Reference::default()) {
                Ok(d) => {
                    if has_deps {
                        // an error is met again, and reported for the packs it affects, below
                        root_syms = d.symbols().ok();
                    }
                    self.genomes(s, root, d, members, &pass);
                }
                Err(e) => self.gate.note((self.damaged)(root, members, e)),
            }
        }
        if !has_deps || self.gate.stopped() {
            return;
        }
        let deps: Vec<&'s PackMembers> = items.iter().filter(|(p, _)| *p != root).collect();
        let syms = share(root_syms.map_or_else(|| self.ar.pack_symbols(root), Ok), deps.len());
        for ((pack, members), syms) in deps.into_iter().zip(syms) {
            // waits here, at work on what is queued, until the pack fits
            let Some(pass) = share_of(*pack, members) else { return };
            if self.gate.stopped() {
                return;
            }
            s.spawn(move |s| {
                // dropped in reverse order: the memory first, then its share of the budget
                let (pass, syms) = (pass, syms);
                if self.gate.stopped() {
                    return;
                }
                let decoded = self.ar.decode_dependant(*pack, members, root, syms);
                match decoded {
                    Ok(d) => self.genomes(s, *pack, d, members, &pass),
                    Err(e) => self.gate.note((self.damaged)(*pack, members, e)),
                }
            });
        }
    }

    fn genomes<'w>(&'w self, s: &rayon::Scope<'w>, pack: u32, d: DecodedPack, members: &'s [u32], pass: &Arc<Pass<'s>>) {
        if let Some(prepare) = self.prepare {
            prepare(pack);
        }
        let d = Arc::new(d);
        let batches = self.ar.batches(members, self.verify, self.batch);
        let more = {
            let mut q = self.queue.lock().unwrap_or_else(|e| e.into_inner());
            let more = batches.len().min(self.lanes - q.1);
            q.0.extend(batches.into_iter().map(|ids| Batch { ids, pack: Arc::clone(&d), _pass: Arc::clone(pass) }));
            q.1 += more;
            more
        };
        drop(d);
        for _ in 0..more {
            s.spawn(|_| self.work_through());
        }
    }

    /// Take genomes from the queue until it is empty.
    fn work_through(&self) {
        let spare = rayon::current_thread_index().and_then(|i| self.spare.get(i));
        let mut bufs = spare.map(|s| std::mem::take(&mut *s.lock().unwrap_or_else(|e| e.into_inner()))).unwrap_or_default();
        loop {
            let next = {
                let mut q = self.queue.lock().unwrap_or_else(|e| e.into_inner());
                let next = q.0.pop_front();
                q.1 -= next.is_none() as usize;
                next
            };
            let Some(b) = next else { break };
            if !self.gate.stopped() {
                self.gate.note(self.ar.render_batch(&b.pack, b.ids, self.verify, &mut bufs, self.damaged, self.f));
            }
        }
        if let Some(s) = spare {
            *s.lock().unwrap_or_else(|e| e.into_inner()) = bufs;
        }
    }
}

/// The symbols of a reference pack, or why there are none, for each of the `n` packs that need
/// them. The last pack to start gets the memory itself (see [`Archive::decode_dependant`]).
fn share(syms: Result<Vec<u8>>, n: usize) -> Vec<SharedSymbols> {
    std::iter::repeat_n(syms.map(Arc::new).map_err(Arc::new), n).collect()
}

type SharedSymbols = std::result::Result<Arc<Vec<u8>>, Arc<anyhow::Error>>;

/// What [`Archive::par_for_each_or`] is told of its work.
#[derive(Clone, Copy, Default)]
pub struct Each<'a> {
    /// Check each genome's size and MD5 before it is passed on.
    pub verify: bool,
    /// The function takes much longer per genome than decoding does, as writing its gene files
    /// does: packs are then decoded a few at a time, and their genomes shared among all threads.
    pub slow: bool,
    /// Memory the function keeps for each genome until the last one of its pack is done, in
    /// percent of the genome's FASTA size. It counts towards [`Archive::max_memory`].
    pub held_percent: u64,
    /// Memory the function takes while it works on a genome, in percent of its FASTA size
    /// (0: little). Within a budget, only as many genomes are worked on at once as fit in half
    /// of it.
    pub work_percent: u64,
    /// Called with each pack before any of its genomes is passed on, by the task that decoded
    /// it: for what all of them need, which they would otherwise wait for one another to load.
    pub prepare: Option<&'a (dyn Fn(u32) + Sync)>,
}

/// The memory of one full pack (`--max-pack-bases`' default, 2 Gbp) as it is decoded.
const SLOW_PACK_BYTES: u64 = 2_500_000_000;

/// FASTA rendered at a time to check MD5s where [`Each::slow`] is set: enough for a few genomes.
const SLOW_BATCH_BYTES: u64 = 16 << 20;

/// The estimated memory of the largest items when every thread of the pool has one of them.
fn largest_together<T>(items: &[T], cost: impl Fn(&T) -> u64) -> u64 {
    largest_of(items, rayon::current_num_threads(), cost)
}

/// The estimated memory of the `n` largest items.
fn largest_of<T>(items: &[T], n: usize, cost: impl Fn(&T) -> u64) -> u64 {
    let mut costs: Vec<u64> = items.iter().map(cost).collect();
    costs.sort_unstable_by(|a, b| b.cmp(a));
    costs.iter().take(n).fold(0, |sum, &c| sum.saturating_add(c))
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
    /// Those of them with CRLF line ends.
    pub crlf_genomes: usize,
    /// With [`BuildOptions::keep_going`]: the genomes left out (indices into the genome list,
    /// in order) and why.
    pub failed: Vec<(usize, String)>,
    /// The genes stored, with [`BuildOptions::genes`].
    pub genes: Option<GeneAddSummary>,
}

struct PackResult {
    pack_id: usize,
    /// The genomes encoded: the pack's, less any left out with `keep_going`.
    members: Vec<usize>,
    bytes: Vec<u8>,
    metas: Vec<GenomeMeta>,
    infos: Vec<StreamInfo>,
}

/// Build an archive at `out`. It is written to `<out>.tmp` and renamed into place when
/// complete, genes included, so a failed build leaves neither a partial archive nor a damaged
/// earlier one. If only the genes fail, the archive without them is kept beside it
/// ([`GenesNotStored`]).
pub fn build_archive(genomes: &[InputGenome], packs: &[Vec<usize>], out: &Path, opts: &BuildOptions) -> Result<BuildSummary> {
    let genomes = &*checked_accessions(genomes)?;
    let mut placed = vec![false; genomes.len()];
    for &g in packs.iter().flatten() {
        match placed.get_mut(g) {
            None => bail!("pack plan names genome {g}, but there are {} genomes", genomes.len()),
            Some(true) => bail!("pack plan names genome {g} twice"),
            Some(p) => *p = true,
        }
    }
    check_references(packs.len(), opts)?;
    let names = crate::table::ViewNames::from_meta(&opts.meta)?;
    crate::table::check_view_width(&opts.tables.iter().map(|t| t.entry.clone()).collect::<Vec<_>>(), &[], &names)?;
    if let Some(genes) = &opts.genes {
        // before the genomes are encoded, which may take hours
        check_build_genes(genomes, genes)?;
        check_without_genes(out, opts.force)?;
    }
    write_then_rename(out, opts.force, |tmp| {
        let mut summary = build_archive_at(genomes, packs, tmp, opts)?;
        let Some(genes) = &opts.genes else { return Ok(summary) };
        let left_out: std::collections::HashSet<&str> = summary.failed.iter().map(|&(gi, _)| genomes[gi].accession.as_str()).collect();
        let rows: Cow<[GeneRow]> = match left_out.is_empty() {
            true => Cow::Borrowed(&genes.rows),
            false => Cow::Owned(genes.rows.iter().filter(|r| !left_out.contains(crate::catalog::normalize_accession(&r.accession))).cloned().collect()),
        };
        if rows.is_empty() && !left_out.is_empty() {
            return Ok(summary);
        }
        if opts.verbose {
            log::info!("Checking and storing the genes of {} genomes in gene set {}.", rows.len(), genes.options.set);
        }
        match add_genes_to_new(tmp, &rows, &genes.options, opts.max_memory) {
            Ok(s) => {
                summary.archive_bytes = s.archive_bytes;
                summary.genes = Some(s);
                Ok(summary)
            }
            // the genomes may have taken hours to encode
            Err(source) if Archive::open(tmp).is_ok() => {
                let kept = match keep_without_genes(tmp, out, opts.force) {
                    Ok(kept) => kept,
                    Err(e) => return Err(source.context(format!("the genes could not be stored, and the archive without them could not be kept as {} ({e})", without_genes_path(out).display()))),
                };
                sync_dir_of(&kept);
                Err(GenesNotStored { out: out.to_path_buf(), kept, summary, source }.into())
            }
            Err(e) => Err(e),
        }
    })
}

/// Check [`BuildOptions::references`] for a build of `n` packs.
fn check_references(n: usize, opts: &BuildOptions) -> Result<()> {
    let refs = &opts.references;
    if refs.iter().all(|r| r.is_none()) {
        return Ok(());
    }
    if refs.len() != n {
        bail!("one reference entry per pack expected: {} for {n} packs", refs.len());
    }
    let first = refs.iter().take_while(|r| r.is_none()).count();
    if let Some(i) = (first..n).find(|&i| refs[i].is_none_or(|r| r as usize >= first)) {
        bail!("pack {i}: a pack that copies from another must come after all those that do not, and copy from one of them");
    }
    if opts.codec.anchors > 0 || opts.codec.seq_codec != pack::SeqCodec::Gseq {
        bail!("reference packs need the gseq codec without anchors");
    }
    Ok(())
}

/// `genomes` with their accessions as archives store them (without spaces around them),
/// each checked to be usable as a file name and given once.
fn checked_accessions(genomes: &[InputGenome]) -> Result<Cow<'_, [InputGenome]>> {
    let mut seen = std::collections::HashSet::with_capacity(genomes.len());
    let mut as_stored = true;
    for g in genomes {
        let a = crate::catalog::normalize_accession(&g.accession);
        crate::catalog::check_accession(a)?;
        if !seen.insert(a) {
            bail!("genome {a} is given twice");
        }
        as_stored &= a == g.accession;
    }
    Ok(match as_stored {
        true => Cow::Borrowed(genomes),
        false => Cow::Owned(genomes.iter().map(|g| InputGenome { accession: crate::catalog::normalize_accession(&g.accession).to_string(), ..g.clone() }).collect()),
    })
}

/// Write a new archive to `<out>.tmp` with `write`, then rename it to `out`. The temporary
/// file is locked while it is written, so a second write to the same output fails at once
/// rather than writing into the same file. One left by a write that was stopped is replaced
/// only with `force`. A failed write removes the partial file, and so does Ctrl-C or SIGTERM
/// (see [`crate::cleanup`]). A failed rename keeps the finished archive at `<out>.tmp`, and the
/// error says so: it may have taken hours to write. The rename is synced to the directory.
fn write_then_rename<T>(out: &Path, force: bool, write: impl FnOnce(&Path) -> Result<T>) -> Result<T> {
    let mut tmp = out.as_os_str().to_owned();
    tmp.push(".tmp");
    let tmp = std::path::PathBuf::from(tmp);
    let existed = tmp.symlink_metadata().is_ok();
    // held until the rename
    let hold = std::fs::OpenOptions::new().write(true).create(true).truncate(false).open(&tmp).with_context(|| format!("creating {}", tmp.display()))?;
    match hold.try_lock() {
        Ok(()) => {}
        Err(std::fs::TryLockError::WouldBlock) => bail!("{} is being written by another gcompress process, to {}", tmp.display(), out.display()),
        Err(std::fs::TryLockError::Error(e)) => crate::progress::warn(format_args!("cannot lock {} ({e}); continuing without a lock", tmp.display())),
    }
    if existed && !force {
        bail!("{} exists, left by a write to {} that was stopped; remove it or pass --force", tmp.display(), out.display());
    }
    // an archive being changed in place is not replaced under the process that changes it, nor
    // changed while its replacement is written (held until the rename)
    let replaced = if out.is_file() { std::fs::OpenOptions::new().write(true).open(out).ok() } else { None };
    if let Some(Err(e)) = replaced.as_ref().map(|f| lock_exclusive(f, out).and_then(|()| check_same_file(f, out))) {
        if !existed {
            let _ = std::fs::remove_file(&tmp);
        }
        return Err(e);
    }
    let _registered = crate::cleanup::register(&tmp);
    let s = match write(&tmp) {
        Ok(s) => s,
        Err(e) => {
            let _ = std::fs::remove_file(&tmp);
            return Err(e);
        }
    };
    std::fs::rename(&tmp, out).with_context(|| format!("renaming {} to {}; the finished archive is kept at {}", tmp.display(), out.display(), tmp.display()))?;
    drop(hold);
    sync_dir_of(out);
    Ok(s)
}

/// Sync the directory of `path`, so that a rename into it survives a crash. A failure is
/// reported but not an error: the file itself is complete.
fn sync_dir_of(path: &Path) {
    let dir = match path.parent() {
        Some(d) if !d.as_os_str().is_empty() => d,
        _ => Path::new("."),
    };
    if let Err(e) = File::open(dir).and_then(|d| d.sync_all()) {
        crate::progress::warn(format_args!("cannot sync directory {} ({e}); the rename may not survive a crash", dir.display()));
    }
}

/// Write a catalogue and its footer after data written in place at the end of an archive:
/// the data reaches the disk before the footer that names it, so a crash cannot leave a
/// footer that points at data that was never written. `before` is the stored catalogue it
/// follows, whose unchanged sections are taken over.
fn commit_catalog(w: &mut BufWriter<File>, pos: u64, cat: &Catalog, before: &[u8]) -> Result<u64> {
    w.flush()?;
    w.get_ref().sync_data()?;
    let end = write_stored_catalog(w, pos, &cat.to_stored_after(before)?)?;
    w.flush()?;
    w.get_ref().sync_all()?;
    Ok(end)
}

/// (end, start) of every pack, table blob and gene blob a catalogue names.
fn data_ranges(cat: &Catalog) -> impl Iterator<Item = (u64, u64)> + '_ {
    let packs = cat.packs.iter().map(|p| (p.offset, p.len));
    let tables = cat.tables.iter().map(|t| (t.offset, t.len));
    let genes = cat.gene_sets.iter().flat_map(|s| s.blobs.iter().map(|b| (b.offset, b.len)));
    packs.chain(tables).chain(genes).filter(|&(_, len)| len > 0).filter_map(|(o, len)| Some((o.checked_add(len)?, o)))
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
    // the packs that copy from others are encoded once those are in the file
    let first = opts.references.iter().position(|r| r.is_some()).unwrap_or(packs.len());
    let (free, dependants) = packs.split_at(first);
    let check = InputCheck::new(packs);
    let check = (!opts.keep_going).then_some(&check);
    let (mut pack_entries, mut genome_entries, mut pos) = write_packs(&mut w, 16, genomes, free, 0, &taxon_id, opts, &mut summary, None, check)?;
    if !dependants.is_empty() {
        // with keep_going, a pack is not written if none of its genomes could be read
        let left_out = |g: &usize| summary.failed.binary_search_by_key(g, |f| f.0).is_ok();
        let mut written = 0..;
        let place: Vec<Option<u32>> = free.iter().map(|p| if p.iter().all(left_out) { None } else { written.next() }).collect();
        let refs: Vec<Option<u32>> = opts.references[first..].iter().map(|r| r.and_then(|r| place[r as usize])).collect();
        w.flush()?;
        let so_far = Archive::of_packs(File::open(out)?, pack_entries.clone());
        if opts.verbose {
            log::info!("Encoding the {} packs that copy from a reference pack.", dependants.len());
        }
        let (p, g, end) = write_packs(&mut w, pos, genomes, dependants, pack_entries.len(), &taxon_id, opts, &mut summary, Some((&refs, &so_far)), check)?;
        pack_entries.extend(p);
        genome_entries.extend(g);
        pos = end;
    }
    if !summary.failed.is_empty() {
        if genome_entries.is_empty() {
            bail!("none of the {} input files could be read (the first: {})", genomes.len(), summary.failed[0].1);
        }
        // only the taxa of the genomes stored
        let mut used = vec![u32::MAX; taxa.len()];
        let mut kept = Vec::new();
        for g in &mut genome_entries {
            let t = g.taxon as usize;
            if used[t] == u32::MAX {
                used[t] = kept.len() as u32;
                kept.push(std::mem::take(&mut taxa[t]));
            }
            g.taxon = used[t];
        }
        taxa = kept;
    }
    summary.n_packs = pack_entries.len();
    // genome table in plan order (pack, index) for locality
    genome_entries.sort_by_key(|g| (g.pack, g.index));
    summary.n_genomes = genome_entries.len();
    // a table has no rows for the genomes left out: it may hold no more rows than the packs
    // hold genomes, or it cannot be read
    let filtered: Vec<NewTable>;
    let mut new_tables = &opts.tables[..];
    if !summary.failed.is_empty() {
        let keep: std::collections::HashSet<&str> = genome_entries.iter().map(|g| g.accession.as_str()).collect();
        filtered = opts
            .tables
            .iter()
            .map(|t| Ok(crate::table::filter_table(&t.entry, t.blob.clone(), genomes.len() as u64, &keep)?.unwrap_or_else(|| NewTable { entry: t.entry.clone(), blob: t.blob.clone() })))
            .collect::<Result<_>>()?;
        new_tables = &filtered;
    }
    let (tables, pos) = write_tables(&mut w, pos, new_tables)?;
    let catalog = Catalog {
        version: 0,
        tool_version: format!("gcompress {}", env!("CARGO_PKG_VERSION")),
        created: crate::timestamp::now_iso(),
        params: opts.params.clone(),
        meta: opts.meta.iter().filter(|(_, v)| !v.is_empty()).cloned().collect(),
        taxa,
        packs: pack_entries,
        genomes: genome_entries,
        tables,
        gene_sets: Vec::new(),
        marks_representatives: false,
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

/// Write the blobs of `tables` from offset `pos`; returns their directory entries and the end
/// offset.
fn write_tables<W: Write>(w: &mut W, mut pos: u64, tables: &[NewTable]) -> Result<(Vec<TableEntry>, u64)> {
    let mut names = std::collections::HashSet::new();
    let mut out = Vec::with_capacity(tables.len());
    for t in tables {
        if !names.insert(t.entry.name.as_str()) {
            bail!("table {} given twice", t.entry.name);
        }
        w.write_all(&t.blob).context("writing table")?;
        out.push(TableEntry { offset: pos, len: t.blob.len() as u64, xxh3: xxh3_64(&t.blob), ..t.entry.clone() });
        pos += t.blob.len() as u64;
    }
    Ok((out, pos))
}

/// Write the catalogue and footer at `pos`; returns the end offset.
pub(crate) fn write_catalog<W: Write>(w: &mut W, pos: u64, catalog: &Catalog) -> Result<u64> {
    write_stored_catalog(w, pos, &catalog.to_stored()?)
}

fn write_stored_catalog<W: Write>(w: &mut W, pos: u64, cat: &[u8]) -> Result<u64> {
    w.write_all(cat)?;
    w.write_all(FOOT_MAGIC)?;
    w.write_all(&pos.to_le_bytes())?;
    w.write_all(&(cat.len() as u64).to_le_bytes())?;
    w.write_all(&xxh3_64(cat).to_le_bytes())?;
    w.write_all(&FORMAT_VERSION.to_le_bytes())?;
    w.write_all(&0u32.to_le_bytes())?;
    Ok(pos + cat.len() as u64 + FOOTER_LEN)
}

/// Threads that check the input files while packs are encoded: a file server answers lookups
/// from 8 threads as fast as from 512 (review E4).
const INPUT_CHECK_THREADS: usize = 8;

/// The input check (review E4): every input file is looked up, opened and its first bytes read, in
/// pack order, by threads of its own that run ahead of the encoders. The file server's lookups are
/// what take the time, and the encoders then find them cached. A file that cannot be read stops the
/// encoding; the others are still checked, so that the error lists them all.
struct InputCheck {
    order: Vec<usize>,
    next: std::sync::atomic::AtomicUsize,
    bad: std::sync::Mutex<Vec<(usize, String)>>,
}

impl InputCheck {
    fn new(packs: &[Vec<usize>]) -> InputCheck {
        InputCheck { order: packs.iter().flatten().copied().collect(), next: Default::default(), bad: Default::default() }
    }

    /// Check files until none is left, or until `stop`.
    fn run(&self, genomes: &[InputGenome], abort: &AtomicBool, stop: &AtomicBool) {
        loop {
            let found = !self.bad.lock().unwrap_or_else(|e| e.into_inner()).is_empty();
            // a failed encoder ends the check, unless the check has found a bad file
            if stop.load(Ordering::Relaxed) || (abort.load(Ordering::Relaxed) && !found) {
                return;
            }
            let i = self.next.fetch_add(1, Ordering::Relaxed);
            let Some(&gi) = self.order.get(i) else { return };
            if let Some(why) = crate::plan::check_input(&genomes[gi]) {
                let mut b = self.bad.lock().unwrap_or_else(|e| e.into_inner());
                if b.is_empty() {
                    log::warn!("{why}. Encoding stops; the other input files are still checked.");
                }
                b.push((gi, why));
                abort.store(true, Ordering::Relaxed);
            }
        }
    }
}

/// Encode `packs` in parallel and write them (in completion order) from offset `pos`. `check` runs
/// beside the encoding; it may hold the files of packs to be written later too. Without it, as with
/// [`BuildOptions::keep_going`], each pack checks its own files and leaves out those that fail.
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
    check: Option<&InputCheck>,
) -> Result<(Vec<PackEntry>, Vec<GenomeEntry>, u64)> {
    let representatives = normalized(&opts.representatives);
    let start = Instant::now();
    let abort = AtomicBool::new(false);
    let done_bases = AtomicU64::new(0);
    let keep_going = check.is_none();
    let failed: std::sync::Mutex<Vec<(usize, String)>> = std::sync::Mutex::new(Vec::new());
    let check_stop = AtomicBool::new(false);
    let threads = rayon::current_num_threads();
    let (tx, rx) = sync_channel::<Result<PackResult>>(threads.max(1));
    let mut pack_entries: Vec<Option<PackEntry>> = vec![None; packs.len()];
    let mut genome_entries: Vec<GenomeEntry> = Vec::with_capacity(packs.iter().map(|p| p.len()).sum());
    let base_raw = summary.raw_bytes;

    let encoded = std::thread::scope(|s| -> Result<()> {
        let abort = &abort;
        let done_bases = &done_bases;
        let check_stop = &check_stop;
        for _ in 0..INPUT_CHECK_THREADS {
            if let Some(check) = check {
                s.spawn(move || check.run(genomes, abort, check_stop));
            }
        }
        let failed = &failed;
        s.spawn(move || {
            let items: Vec<(usize, &Vec<usize>)> = packs.iter().enumerate().collect();
            let cost = |&(pack_id, members): &(usize, &Vec<usize>)| {
                let bases: u64 = members.iter().map(|&gi| genomes[gi].est_bases).sum();
                let reference = refs.and_then(|(rs, ar)| rs[pack_id].map(|p| ar.catalog.packs[p as usize].raw_bytes)).unwrap_or(0);
                build_memory(bases, reference)
            };
            let in_pieces = opts.codec.pieces > 0 && opts.codec.seq_codec == pack::SeqCodec::Gseq;
            let at_once = if in_pieces { threads.div_ceil(THREADS_PER_PACK) } else { threads };
            if let (Some(budget), true) = (opts.max_memory, opts.verbose) {
                let wanted = largest_of(&items, at_once, cost);
                if wanted > budget {
                    log::info!(
                        "The {} largest packs need an estimated {:.1} GB at once and the memory budget is {:.1} GB: fewer packs will be encoded at a time (see --max-memory)",
                        at_once.min(items.len()),
                        wanted as f64 / 1e9,
                        budget as f64 / 1e9
                    );
                }
            }
            let encode = |&(pack_id, members): &(usize, &Vec<usize>)| {
                if abort.load(Ordering::Relaxed) {
                    return Ok(());
                }
                let r = (|| -> Result<PackResult> {
                    let mut members: Vec<usize> = members.clone();
                    let leave_out = |gi: usize, why: String| {
                        let mut f = failed.lock().unwrap_or_else(|e| e.into_inner());
                        if f.is_empty() {
                            log::warn!("{why}. The genome is left out (--keep-going); the build goes on.");
                        }
                        f.push((gi, why));
                    };
                    if keep_going {
                        members.retain(|&gi| crate::plan::check_input(&genomes[gi]).map(|why| leave_out(gi, why)).is_none());
                    }
                    let (bytes, metas, infos) = loop {
                        if members.is_empty() {
                            return Ok(PackResult { pack_id, members, bytes: Vec::new(), metas: Vec::new(), infos: Vec::new() });
                        }
                        let hint: u64 = members.iter().map(|&gi| genomes[gi].est_bases).sum();
                        let reference = match refs.and_then(|(rs, ar)| rs[pack_id].map(|p| (p, ar))) {
                            Some((p, ar)) => ar.pack_symbols(p).with_context(|| format!("decoding reference pack {p}"))?,
                            None => Vec::new(),
                        };
                        // which member's file could not be read, if one could not
                        let unread = std::sync::Mutex::new(None);
                        let read = |k: usize| {
                            read_genome_file(&genomes[members[k]].path).inspect_err(|_| {
                                let mut first = unread.lock().unwrap_or_else(|e| e.into_inner());
                                *first = Some(first.map_or(k, |f: usize| f.min(k)));
                            })
                        };
                        let done = if in_pieces {
                            pack::encode_pack_parallel(read, members.len(), hint as usize, &opts.codec, reference)
                        } else {
                            pack::encode_pack_from_ref((0..members.len()).map(read), members.len(), hint as usize, &opts.codec, reference)
                        };
                        match done {
                            Ok(done) => break done,
                            // with keep_going: the pack again, without that genome
                            Err(e) => match unread.into_inner().unwrap_or_else(|e| e.into_inner()).filter(|_| keep_going) {
                                Some(k) => {
                                    let gi = members.remove(k);
                                    leave_out(gi, format!("{}: {e:#}", genomes[gi].accession));
                                }
                                None => return Err(e),
                            },
                        }
                    };
                    if opts.verify {
                        // the encoder consumed the reference; decode it again now that the
                        // encoder's buffers are gone
                        let reference = match refs.and_then(|(rs, ar)| rs[pack_id].map(|p| (p, ar))) {
                            Some((p, ar)) => ar.pack_symbols(p)?,
                            None => Vec::new(),
                        };
                        let d = pack::decode_pack_ref(&bytes, None, reference).with_context(|| format!("verify: pack {pack_id} cannot be decoded"))?;
                        let check = |buf: &mut Vec<u8>, k: usize| -> Result<()> {
                            buf.clear();
                            d.render_genome(k, buf)?;
                            if buf.len() as u64 != metas[k].raw_size || pack::md5_of(buf) != metas[k].md5 {
                                bail!("verify: {} does not decode to its input (pack {pack_id})", genomes[members[k]].accession);
                            }
                            Ok(())
                        };
                        if in_pieces {
                            crate::share::map(metas.len(), |k| check(&mut Vec::new(), k)).into_iter().collect::<Result<()>>()?;
                        } else {
                            let mut buf = Vec::new();
                            (0..metas.len()).try_for_each(|k| check(&mut buf, k))?;
                        }
                    }
                    done_bases.fetch_add(metas.iter().map(|m| m.raw_size).sum(), Ordering::Relaxed);
                    Ok(PackResult { pack_id, members, bytes, metas, infos })
                })();
                if r.is_err() {
                    abort.store(true, Ordering::Relaxed);
                }
                let _ = tx.send(r);
                Ok(())
            };
            // what encoding fails with has been sent
            let _ = match in_pieces {
                true => par_sharing(&items, at_once, opts.max_memory, cost, encode),
                false => par_budgeted(&items, opts.max_memory, cost, encode),
            };
            // every file of these packs has been read by now, unless the encoding stopped
            if !abort.load(Ordering::Relaxed) {
                check_stop.store(true, Ordering::Relaxed);
            }
        });

        let pos0 = pos;
        let progress = match opts.verbose {
            true => crate::progress::Progress::new("Encoding packs", packs.len() as u64, crate::progress::Unit::Items),
            false => crate::progress::Progress::hidden(),
        };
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
            if r.members.is_empty() {
                // every genome of the pack was left out (keep_going): no pack
                progress.inc(1);
                continue;
            }
            w.write_all(&r.bytes).context("writing pack")?;
            let members = &r.members;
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
                    representative: representatives.contains(g.accession.as_str()),
                });
                summary.raw_mode_genomes += m.raw_mode as usize;
                summary.crlf_genomes += m.crlf as usize;
            }
            for (i, info) in r.infos.iter().enumerate() {
                summary.stream_raw[i] += info.raw_len;
                summary.stream_comp[i] += info.comp_len;
            }
            summary.raw_bytes += raw_bytes;
            let el = start.elapsed().as_secs_f64();
            progress.set_detail(format!(
                "{:.2} GB read, {:.1}x, {:.0} MB/s",
                (summary.raw_bytes - base_raw) as f64 / 1e9,
                (summary.raw_bytes - base_raw) as f64 / ((pos - pos0) as f64).max(1.0),
                done_bases.load(Ordering::Relaxed) as f64 / 1e6 / el.max(1e-9)
            ));
            progress.inc(1);
        }
        guard.1 = true;
        Ok(())
    });
    let mut bad = check.map(|c| std::mem::take(&mut *c.bad.lock().unwrap_or_else(|e| e.into_inner()))).unwrap_or_default();
    if !bad.is_empty() {
        bad.sort_unstable();
        crate::plan::unreadable_inputs(&bad.into_iter().map(|(_, why)| why).collect::<Vec<_>>())?;
    }
    encoded?;
    if let Some(c) = check.filter(|c| opts.verbose && c.next.load(Ordering::Relaxed) >= c.order.len()) {
        log::debug!("All {} input files were checked beside the encoding.", c.order.len());
    }

    let mut failed = failed.into_inner().unwrap_or_else(|e| e.into_inner());
    failed.sort_unstable();
    // a pack whose genomes were all left out is not in the archive: the later ones move up
    let mut new_id = vec![u32::MAX; packs.len()];
    let mut packs_final: Vec<PackEntry> = Vec::with_capacity(packs.len());
    for (i, p) in pack_entries.into_iter().enumerate() {
        match p {
            Some(p) => {
                new_id[i] = (pack_base + packs_final.len()) as u32;
                packs_final.push(p);
            }
            None if keep_going && packs[i].iter().all(|gi| failed.binary_search_by_key(gi, |f| f.0).is_ok()) => {}
            None => bail!("pack {i} missing"),
        }
    }
    if packs_final.len() < packs.len() {
        for g in &mut genome_entries {
            g.pack = new_id[g.pack as usize - pack_base];
        }
    }
    summary.failed.extend(failed);
    summary.failed.sort_unstable();
    Ok((packs_final, genome_entries, pos))
}

#[derive(Default)]
pub struct AppendOptions {
    /// Accessions to drop from the catalogue (their bytes stay in their packs).
    pub remove: Vec<String>,
    /// New taxonomy for existing genomes (accession -> taxonomy string). An empty one is no
    /// taxonomy: the genome keeps the one it has.
    pub retaxonomy: HashMap<String, String>,
    /// Removed genomes to list again, each with the taxonomy to give it. They come from
    /// [`Archive::restorable`], which has checked that the input still has the stored content.
    pub restore: Vec<RemovedGenome>,
    /// Tables to store; each replaces the table of its name, if there is one.
    pub tables: Vec<NewTable>,
    /// Tables to drop, by name. Their blobs stay in the file, unused.
    pub drop_tables: Vec<String>,
    /// The state the caller planned this append on ([`Archive::state`]). If the archive has
    /// another one once it is locked, nothing is written: pack ids, a merged table or the
    /// genomes to restore could belong to an archive that is no longer there.
    pub base: Option<ArchiveState>,
    /// Accessions of the representative genomes: from now on these are the archive's, and no
    /// others. `None` keeps those it has.
    pub representatives: Option<std::collections::HashSet<String>>,
}

impl AppendOptions {
    fn changes_tables(&self) -> bool {
        !self.tables.is_empty() || !self.drop_tables.is_empty()
    }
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
    /// Tables written, and tables dropped.
    pub tables_written: usize,
    pub tables_dropped: usize,
    /// Genomes already in the archive that became representatives, and those that no longer are.
    pub marked: usize,
    pub unmarked: usize,
}

/// Every table to drop must exist.
/// Check that SQL can hold the tables an append leaves (see [`crate::table::check_view_width`]),
/// before anything is written.
fn check_tables_after(cat: &Catalog, aopts: &AppendOptions) -> Result<()> {
    if aopts.tables.is_empty() {
        return Ok(());
    }
    let mut after: Vec<crate::table::TableEntry> = cat.tables.iter().filter(|t| !aopts.drop_tables.contains(&t.name) && !aopts.tables.iter().any(|n| n.entry.name == t.name)).cloned().collect();
    after.extend(aopts.tables.iter().map(|t| t.entry.clone()));
    crate::table::check_view_width(&after, &cat.gene_sets, &crate::table::ViewNames::of(cat))
}

fn check_drop_tables(cat: &Catalog, aopts: &AppendOptions) -> Result<()> {
    for d in &aopts.drop_tables {
        if !cat.tables.iter().any(|t| &t.name == d) {
            bail!("the archive has no table {d}");
        }
    }
    Ok(())
}

/// Accessions as archives store them, to look up.
fn normalized(accessions: &std::collections::HashSet<String>) -> std::collections::HashSet<&str> {
    accessions.iter().map(|a| crate::catalog::normalize_accession(a)).collect()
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
    let retaxonomy: HashMap<&str, &String> = aopts.retaxonomy.iter().map(|(a, t)| (crate::catalog::normalize_accession(a), t)).collect();
    for g in cat.genomes.iter_mut() {
        if let Some(t) = retaxonomy.get(g.accession.as_str()).filter(|t| !t.is_empty()) {
            let id = intern_taxon(&mut cat.taxa, &mut taxon_id, t);
            if id != g.taxon {
                if detail {
                    sum.reclassified.push((g.accession.clone(), cat.taxa[g.taxon as usize].clone(), t.to_string()));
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
    if let Some(reps) = aopts.representatives.as_ref().map(normalized) {
        for g in cat.genomes.iter_mut() {
            let is = reps.contains(g.accession.as_str());
            sum.marked += (is && !g.representative) as usize;
            sum.unmarked += (!is && g.representative) as usize;
            g.representative = is;
        }
    }
    if sum.restored > 0 {
        // keep the genome table in (pack, index) order
        cat.genomes.sort_by_key(|g| (g.pack, g.index));
    }
    taxon_id
}

/// What [`append_archive`] would do with the same arguments, without locking or writing
/// anything: its summary, plus the genomes that would be removed and reclassified.
pub fn preview_append(path: &Path, genomes: &[InputGenome], packs: &[Vec<usize>], refs: &[Option<u32>], aopts: &AppendOptions) -> Result<AppendSummary> {
    let genomes = &*checked_accessions(genomes)?;
    if refs.len() != packs.len() {
        bail!("append: one reference entry per pack expected");
    }
    let ar = Archive::open(path)?;
    if let Some(g) = { let idx = ar.catalog.accession_index(); genomes.iter().find(|g| idx.contains_key(g.accession.as_str())) } {
        bail!("append: {} is already in the archive", g.accession);
    }
    check_restore(&ar.catalog, &aopts.restore)?;
    check_drop_tables(&ar.catalog, aopts)?;
    check_tables_after(&ar.catalog, aopts)?;
    let mut cat = ar.catalog.clone();
    let mut sum = AppendSummary { old_bytes: ar.file_len, tables_written: aopts.tables.len(), tables_dropped: aopts.drop_tables.len(), ..Default::default() };
    edit_catalog(&mut cat, aopts, &mut sum, true);
    sum.unchanged = genomes.is_empty() && sum.removed == 0 && sum.retaxonomized == 0 && sum.restored == 0 && sum.marked + sum.unmarked == 0 && !aopts.changes_tables();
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
/// it (split at [`crate::plan::PlanOptions::ref_pack_bases`]); genomes without a home are planned as in `build`.
/// `retaxonomy` gives the current taxonomy of old genomes (others keep the catalogue's).
pub fn plan_append(
    cat: &Catalog,
    retaxonomy: &HashMap<String, String>,
    genomes: &[InputGenome],
    order: Option<&HashMap<String, usize>>,
    opts: &crate::plan::PlanOptions,
) -> (Vec<Vec<usize>>, Vec<Option<u32>>) {
    // a lineage, then what it is in: without its last name, then without its last two (for
    // d__...;g__...;s__... the species, its genus and its family). The first name alone (a
    // domain or a kingdom) is too wide to be the home of a genome.
    fn key(t: &str, level: usize) -> Option<&str> {
        let mut t = t;
        for _ in 0..level {
            t = &t[..t.rfind(';')?];
        }
        (!t.is_empty() && (level == 0 || t.contains(';'))).then_some(t)
    }
    // callers may leave spaces around an accession, the catalogue never does
    let retaxonomy: HashMap<&str, &str> = retaxonomy.iter().map(|(k, v)| (crate::catalog::normalize_accession(k), v.as_str())).collect();
    let order_given = order;
    let order = order.map(crate::plan::normalized_order);
    let order = order.as_ref();
    let tax_of = |g: &GenomeEntry| -> &str { retaxonomy.get(g.accession.as_str()).copied().filter(|t| !t.is_empty()).unwrap_or(&cat.taxa[g.taxon as usize]) };
    let usable = |g: &GenomeEntry| cat.packs[g.pack as usize].ref_pack.is_none();
    let mut home: Vec<Option<u32>> = vec![None; genomes.len()];

    // 1. nearest old genome of the same species in the order
    if let Some(ord) = order {
        // (rank, Some(old genome) | None(new genome index))
        let mut seq: Vec<(usize, Result<usize, usize>)> = Vec::new();
        for (i, g) in cat.genomes.iter().enumerate() {
            if let Some(&r) = ord.get(g.accession.as_str()) {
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
        // the nearest old genome before, then after, each new one within its species' run; one
        // pass each way, and the one before wins a tie
        let mut best: Vec<Option<(usize, u32)>> = vec![None; seq.len()];
        let mut pass = |ks: &mut dyn Iterator<Item = usize>| {
            // the last old genome seen in this run
            let mut last: Option<(usize, u32)> = None;
            let mut prev: Option<usize> = None;
            for k in ks {
                if prev.is_some_and(|p| tax_at(p) != tax_at(k)) {
                    last = None;
                }
                prev = Some(k);
                match seq[k].1 {
                    Ok(o) => last = Some((k, cat.genomes[o].pack)),
                    Err(_) => {
                        if let Some((at, pack)) = last {
                            if best[k].is_none_or(|b| at.abs_diff(k) < b.0) {
                                best[k] = Some((at.abs_diff(k), pack));
                            }
                        }
                    }
                }
            }
        };
        pass(&mut (0..seq.len()));
        pass(&mut (0..seq.len()).rev());
        for (k, b) in best.into_iter().enumerate() {
            if let Err(ni) = seq[k].1 {
                home[ni] = b.map(|b| b.1);
            }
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

    // 3. group by home, in order; split each group at ref_pack_bases (and the codec limit)
    const LIMIT: u64 = 4_000_000_000;
    let rank = |i: usize| order.and_then(|o| o.get(crate::catalog::normalize_accession(&genomes[i].accession)).copied()).unwrap_or(usize::MAX);
    let mut idx: Vec<usize> = (0..genomes.len()).collect();
    idx.sort_by(|&a, &b| (rank(a), genomes[a].taxonomy.as_str(), genomes[a].accession.as_str()).cmp(&(rank(b), genomes[b].taxonomy.as_str(), genomes[b].accession.as_str())));
    let mut groups: Vec<(u32, Vec<usize>)> = Vec::new();
    let mut gi: HashMap<u32, usize> = HashMap::new();
    let mut homeless: Vec<usize> = Vec::new();
    for &i in &idx {
        match home[i] {
            Some(p) if cat.packs[p as usize].raw_bytes.saturating_add(genomes[i].est_bases) < LIMIT => {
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
        let split_at = opts.ref_pack_bases.unwrap_or_else(|| cat.packs[p as usize].raw_bytes.max(crate::plan::MIN_REF_PACK_BASES).min(opts.max_pack_bases));
        let cap = split_at.min(LIMIT - cat.packs[p as usize].raw_bytes).max(1);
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
    // representatives first, as in the packs `plan_packs` makes
    let representatives = normalized(&opts.representatives);
    for p in &mut packs {
        crate::plan::representatives_first(p, |g| representatives.contains(crate::catalog::normalize_accession(&genomes[g].accession)));
    }
    if !homeless.is_empty() {
        let sub: Vec<InputGenome> = homeless.iter().map(|&i| genomes[i].clone()).collect();
        for pk in crate::plan::plan_packs(&sub, order_given, opts) {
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
    let genomes = &*checked_accessions(genomes)?;
    if refs.len() != packs.len() {
        bail!("append: one reference entry per pack expected");
    }
    // lock before reading the catalogue, so two appends cannot both start from the same end
    let (file, ar) = open_for_change(path)?;
    let old_len = ar.file_len;
    if aopts.base.is_some_and(|b| b != ar.state) {
        bail!("{} was changed by another process since this command read it; nothing was written, run the command again", path.display());
    }
    if let Some(r) = refs.iter().flatten().find(|&&r| ar.catalog.packs.get(r as usize).is_none_or(|p| p.ref_pack.is_some())) {
        bail!("append: pack {r} cannot be a reference pack: it does not exist or has a reference itself");
    }
    if let Some(g) = { let idx = ar.catalog.accession_index(); genomes.iter().find(|g| idx.contains_key(g.accession.as_str())) } {
        bail!("append: {} is already in the archive (was it changed by another append?)", g.accession);
    }
    check_restore(&ar.catalog, &aopts.restore)?;
    check_drop_tables(&ar.catalog, aopts)?;
    check_tables_after(&ar.catalog, aopts)?;
    if opts.verify {
        ar.verify_restore(&aopts.restore)?;
    }
    let _mark = TailMark::new(path, old_len)?;
    if ar.trailing_bytes > 0 {
        // left by an interrupted append
        file.set_len(old_len)?;
    }
    let mut cat = ar.catalog.clone();
    let mut sum = AppendSummary { old_bytes: old_len, ..Default::default() };

    // catalogue edits: removals and reclassification
    let mut taxon_id = edit_catalog(&mut cat, aopts, &mut sum, false);
    let old_meta = cat.meta.clone();
    merge_meta(&mut cat.meta, &opts.meta);
    if cat.meta != old_meta {
        // the names of the ranks and of the column of representatives are metadata
        let names = crate::table::ViewNames::from_meta(&cat.meta)?;
        crate::table::check_view_width(&cat.tables, &cat.gene_sets, &names)?;
    }
    if genomes.is_empty() && sum.removed == 0 && sum.retaxonomized == 0 && sum.restored == 0 && sum.marked + sum.unmarked == 0 && cat.meta == old_meta && !aopts.changes_tables() {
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
        let (pe, mut ge, pos) = write_packs(&mut w, old_len, genomes, packs, cat.packs.len(), &taxon_id, opts, &mut sum.build, Some((refs, &ar)), Some(&InputCheck::new(packs)))?;
        ge.sort_by_key(|g| (g.pack, g.index));
        if let Some(reps) = aopts.representatives.as_ref().map(normalized) {
            ge.iter_mut().for_each(|g| g.representative = reps.contains(g.accession.as_str()));
        }
        sum.build.n_genomes = ge.len();
        cat.packs.extend(pe);
        cat.genomes.extend(ge);
        let (written, pos) = write_tables(&mut w, pos, &aopts.tables)?;
        cat.tables.retain(|t| !aopts.drop_tables.contains(&t.name) && !written.iter().any(|n| n.name == t.name));
        sum.tables_written = written.len();
        sum.tables_dropped = aopts.drop_tables.len();
        cat.tables.extend(written);
        cat.params = format!("{} | append {}: {}", cat.params, crate::timestamp::now_iso(), opts.params);
        commit_catalog(&mut w, pos, &cat, &ar.stored_catalog()?)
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
    /// Container format version, from the footer in use.
    pub format_version: u32,
    /// Memory budget in bytes for [`Self::par_for_each`]: a pack is decoded only while the
    /// estimated memory of the packs being decoded stays within it. `None` (the default)
    /// decodes a pack on every thread.
    pub max_memory: Option<u64>,
    /// Accession lookups made so far, and the index built once there have been enough of them
    /// (see [`Archive::lookup`]).
    lookups: AtomicU64,
    accession_index: std::sync::OnceLock<HashMap<u64, u32>>,
    /// Opened by [`Self::open_only`]: the catalogue holds only some of the genomes.
    pub partial: bool,
    /// Which state of the archive this is (see [`AppendOptions::base`]).
    pub state: ArchiveState,
}

/// One state of an archive: where it ends, and the checksum of its catalogue.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ArchiveState {
    end: u64,
    catalog_xxh3: u64,
}

/// Threads that parse the catalogue when an archive is opened.
const CATALOG_THREADS: usize = 8;

/// Accession lookups answered by scanning the genome table before [`Archive::lookup`] builds an
/// index: a scan of R232's 901,341 accessions takes about 4 ms, the index about ten times that.
const LOOKUPS_BEFORE_INDEX: u64 = 16;

/// A genome from [`Archive::stream`].
pub struct Genome {
    pub accession: String,
    /// The taxonomy: a lineage, its names separated by `;` (`d__...;s__...`), or empty.
    pub taxonomy: String,
    /// The FASTA file as it was given to `build`, byte for byte (decompressed).
    pub fasta: Vec<u8>,
}

/// Iterator over genomes decoded in the background; see [`Archive::stream`].
pub type GenomeStream = Stream<Genome>;

/// Iterator over what is decoded from genomes in the background: the genomes
/// ([`Archive::stream`]) or their gene files ([`Archive::stream_gene_files`]).
pub struct Stream<T> {
    rx: std::sync::mpsc::Receiver<Result<T>>,
    /// Set by the decoding thread once everything was sent.
    complete: std::sync::Arc<AtomicBool>,
    /// An error or the end was returned: nothing more comes.
    ended: bool,
}

impl<T> Iterator for Stream<T> {
    type Item = Result<T>;
    fn next(&mut self) -> Option<Self::Item> {
        if self.ended {
            return None;
        }
        match self.rx.recv() {
            Ok(Ok(g)) => Some(Ok(g)),
            Ok(Err(e)) => {
                self.ended = true;
                Some(Err(e))
            }
            // the decoding thread is gone: either it finished, or it stopped without saying why
            Err(_) => {
                self.ended = true;
                match self.complete.load(Ordering::Acquire) {
                    true => None,
                    false => Some(Err(anyhow!("the genome stream stopped before its last genome"))),
                }
            }
        }
    }
}

/// What [`Archive::copy_to`] wrote.
#[derive(Default, Debug)]
pub struct CopySummary {
    pub genomes: usize,
    pub packs: usize,
    /// Packs of the source that were not copied.
    pub packs_dropped: usize,
    /// Genomes that are in the copied packs but not in the new catalogue.
    pub unlisted_genomes: u64,
    pub source_bytes: u64,
    pub archive_bytes: u64,
}


/// The side file of an in-place change: the decimal end of the archive before it.
/// It lies beside the file itself, not beside a symbolic link to it, so that every name of the
/// archive finds the same one.
fn tail_mark_path(path: &Path) -> std::path::PathBuf {
    let path = std::fs::canonicalize(path).unwrap_or_else(|_| path.to_path_buf());
    let mut p = path.into_os_string();
    p.push(".appending");
    std::path::PathBuf::from(p)
}

/// Kept while an in-place change writes after the archive's end `old_len`: written (and synced)
/// before the first byte, removed when dropped, after the new footer is synced or the file cut
/// back. A change that is killed leaves it, still naming the footer in use.
struct TailMark(std::path::PathBuf);

impl TailMark {
    fn new(path: &Path, old_len: u64) -> Result<TailMark> {
        let mark = tail_mark_path(path);
        let written = File::create(&mark).and_then(|mut f| {
            writeln!(f, "{old_len}")?;
            f.sync_all()
        });
        if written.is_err() {
            // a stale mark must not outlive a change it does not describe: were this change
            // committed and a later one killed, it would name an end from before both
            match std::fs::remove_file(&mark) {
                Err(e) if e.kind() != std::io::ErrorKind::NotFound => bail!("{} was left by a change that was stopped and can be neither replaced nor removed ({e}); remove it first", mark.display()),
                _ => {}
            }
        }
        Ok(TailMark(mark))
    }
}

impl Drop for TailMark {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

/// The footer an in-place change that is running, or was killed, started from, if the side
/// file names one that is complete.
fn footer_from_mark(path: &Path, file: &File, file_len: u64) -> Result<Option<(u64, Vec<u8>)>> {
    let Ok(text) = std::fs::read_to_string(tail_mark_path(path)) else { return Ok(None) };
    let Some(end) = text.trim().parse::<u64>().ok().filter(|&e| e >= SUPERBLOCK_LEN + FOOTER_LEN && e <= file_len) else { return Ok(None) };
    Ok(catalog_at(file, end - FOOTER_LEN, false)?.map(|cat| (end - FOOTER_LEN, cat)))
}

/// Take an exclusive advisory lock on an archive being modified (released when `file` closes).
fn lock_exclusive(file: &File, path: &Path) -> Result<()> {
    match file.try_lock() {
        Ok(()) => Ok(()),
        Err(std::fs::TryLockError::WouldBlock) => bail!("{} is being modified by another gcompress process", path.display()),
        Err(std::fs::TryLockError::Error(e)) => {
            crate::progress::warn(format_args!("cannot lock {} ({e}); continuing without a lock", path.display()));
            Ok(())
        }
    }
}

/// Open the archive at `path` to change it in place: locked, and then read from the same file.
/// Its end is found without the side file, since what lies after it is cut off.
fn open_for_change(path: &Path) -> Result<(File, Archive)> {
    let file = std::fs::OpenOptions::new().read(true).write(true).open(path).with_context(|| format!("opening {} for writing", path.display()))?;
    lock_exclusive(&file, path)?;
    check_same_file(&file, path)?;
    let ar = Archive::from_file(file.try_clone()?, path, None, false)?;
    ar.warn_trailing(path);
    Ok((file, ar))
}

/// `path` must still name `file`: a rename (a `build --force`, a compacted copy moved into
/// place) may have replaced it since it was opened.
fn check_same_file(file: &File, path: &Path) -> Result<()> {
    use std::os::unix::fs::MetadataExt;
    let (a, b) = (file.metadata()?, std::fs::metadata(path).with_context(|| format!("opening {}", path.display()))?);
    if (a.dev(), a.ino()) != (b.dev(), b.ino()) {
        bail!("{} was replaced by another file meanwhile; run the command again", path.display());
    }
    Ok(())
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
    if (1..FORMAT_VERSION).contains(&ver) {
        bail!("archive format version {ver} is from an older gCompress, whose sequence codec this version does not read; rebuild the archive");
    }
    if ver == 0 || ver > FORMAT_VERSION {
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

/// Whether the last 40 bytes of the file are a footer whose magic is damaged and whose other
/// fields and catalogue are intact. Such an archive was complete: its end must not be taken for
/// the tail of an interrupted append and cut off.
fn damaged_final_magic(file: &File, file_len: u64) -> Result<bool> {
    let pos = file_len - FOOTER_LEN;
    let mut ft = [0u8; FOOTER_LEN as usize];
    file.read_exact_at(&mut ft, pos)?;
    if &ft[..8] == FOOT_MAGIC {
        return Ok(false);
    }
    let u64at = |o: usize| u64::from_le_bytes(ft[o..o + 8].try_into().unwrap());
    let (off, len, hash) = (u64at(8), u64at(16), u64at(24));
    let ver = u32::from_le_bytes(ft[32..36].try_into().unwrap());
    if off < SUPERBLOCK_LEN || off.checked_add(len) != Some(pos) || ver == 0 || ver > FORMAT_VERSION {
        return Ok(false);
    }
    let mut cat = vec![0u8; len as usize];
    file.read_exact_at(&mut cat, off)?;
    Ok(xxh3_64(&cat) == hash)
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

/// What [`repair_archive`] did.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Repair {
    /// Nothing to do.
    Clean,
    /// Removed this many bytes an interrupted append left after the last complete footer.
    Truncated(u64),
    /// Rewrote the magic of the final footer, whose catalogue was intact.
    FooterMended,
}

/// Remove the bytes an interrupted append left after the last complete footer, or mend the
/// magic of a final footer whose catalogue is intact.
pub fn repair_archive(path: &Path) -> Result<Repair> {
    let file = std::fs::OpenOptions::new().read(true).write(true).open(path).with_context(|| format!("opening {} for writing", path.display()))?;
    lock_exclusive(&file, path)?;
    check_same_file(&file, path)?;
    let len = file.metadata()?.len();
    if len >= SUPERBLOCK_LEN + FOOTER_LEN && damaged_final_magic(&file, len)? {
        file.write_all_at(FOOT_MAGIC, len - FOOTER_LEN)?;
        file.sync_all()?;
        Archive::open_quiet(path)?;
        return Ok(Repair::FooterMended);
    }
    let ar = Archive::from_file(file.try_clone()?, path, None, false)?;
    // left by a change that was killed; with the tail gone it names nothing
    let _mark = TailMark(tail_mark_path(path));
    if ar.trailing_bytes > 0 {
        file.set_len(ar.file_len)?;
        file.sync_all()?;
        return Ok(Repair::Truncated(ar.trailing_bytes));
    }
    Ok(Repair::Clean)
}

impl Archive {
    /// Open an archive. If the file does not end in a footer (an append was killed part-way),
    /// the last complete footer before the end is used and a warning is printed.
    pub fn open(path: &Path) -> Result<Archive> {
        let ar = Self::open_quiet(path)?;
        ar.warn_trailing(path);
        Ok(ar)
    }

    /// [`Self::open`] for a command that then changes the archive: the side file of an
    /// unfinished change is not used, so that a stale one cannot name an older state.
    pub fn open_to_change(path: &Path) -> Result<Archive> {
        let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
        let ar = Self::from_file(file, path, None, false)?;
        ar.warn_trailing(path);
        Ok(ar)
    }

    fn warn_trailing(&self, path: &Path) {
        if self.trailing_bytes > 0 {
            crate::progress::warn(format_args!(
                "{}: ignoring {} bytes after the last complete footer (an append that is running or was interrupted); `gcompress repair` removes them",
                path.display(),
                self.trailing_bytes
            ));
        }
    }

    /// [`Self::open`] without the warning; `trailing_bytes` tells whether there is a stale tail.
    pub fn open_quiet(path: &Path) -> Result<Archive> {
        Self::open_with(path, None)
    }

    /// [`Self::open`] for reading only the genomes of `accessions` (normalised, as
    /// [`crate::catalog::normalize_accession`] gives them): the catalogue holds only those
    /// genomes and their taxa ([`Catalog::from_stored_only`]), and [`Self::partial`] is set.
    /// Genome ids are those of the partial table. For a point lookup; nothing that writes the
    /// archive or reads all of its genomes may use it.
    pub fn open_only(path: &Path, accessions: &std::collections::HashSet<&str>) -> Result<Archive> {
        let ar = Self::open_with(path, Some(accessions))?;
        ar.warn_trailing(path);
        Ok(ar)
    }

    fn open_with(path: &Path, only: Option<&std::collections::HashSet<&str>>) -> Result<Archive> {
        for _ in 0..20 {
            let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
            let len = file.metadata()?.len();
            match Self::from_file(file.try_clone()?, path, only, true) {
                // cut back while it was read (a change that failed, or that removed the tail of
                // one before it): what is left is a whole archive
                Err(_) if file.metadata()?.len() < len => std::thread::sleep(std::time::Duration::from_millis(5)),
                r => return r,
            }
        }
        bail!("{} keeps changing while it is opened", path.display())
    }

    /// `use_mark`: find the footer in use through the side file of an unfinished change, if
    /// there is one. A reader may; a writer, which cuts off what follows the footer, must not.
    fn from_file(file: File, path: &Path, only: Option<&std::collections::HashSet<&str>>, use_mark: bool) -> Result<Archive> {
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
            None if damaged_final_magic(&file, real_len)? => {
                bail!("{}: the first bytes of the archive's last footer are damaged, though its catalogue is intact; `gcompress repair` mends them", path.display())
            }
            None => match if use_mark { footer_from_mark(path, &file, real_len)? } else { None } {
                Some(found) => found,
                None => find_last_footer(&file, real_len)?.context("archive footer missing (incomplete write?)")?,
            },
        };
        // on a few threads: on many, starting them and their memory costs more than the
        // parallel parse saves (R232's representatives: 0.12 s on 8 threads, 0.18 s on 96)
        let threads = rayon::current_num_threads().min(CATALOG_THREADS);
        let parse = || match only {
            Some(only) => Catalog::from_stored_only(&cat, only),
            None => Catalog::from_stored(&cat),
        };
        let catalog = match rayon::ThreadPoolBuilder::new().num_threads(threads).build() {
            Ok(pool) => pool.install(parse)?,
            Err(_) => parse()?,
        };
        // every pack lies between the superblock and the catalogue, so a pack's length is safe
        // to allocate and read
        let packs_end = foot - cat.len() as u64;
        if let Some(i) = catalog.packs.iter().position(|p| p.offset < SUPERBLOCK_LEN || p.offset.checked_add(p.len).is_none_or(|end| end > packs_end)) {
            bail!("catalogue places pack {i} outside the archive");
        }
        if let Some(t) = catalog.tables.iter().find(|t| t.offset < SUPERBLOCK_LEN || t.offset.checked_add(t.len).is_none_or(|end| end > packs_end)) {
            bail!("catalogue places table {} outside the archive", t.name);
        }
        if let Some(s) = catalog.gene_sets.iter().find(|s| s.blobs.iter().any(|b| b.offset < SUPERBLOCK_LEN || b.offset.checked_add(b.len).is_none_or(|end| end > packs_end))) {
            bail!("catalogue places genes of set {} outside the archive", s.name);
        }
        let file_len = foot + FOOTER_LEN;
        // the footer in use says how the archive is laid out now: an append to an older
        // archive leaves the superblock as it was
        let mut ver = [0u8; 4];
        file.read_exact_at(&mut ver, foot + 32)?;
        let state = ArchiveState { end: foot + FOOTER_LEN, catalog_xxh3: xxh3_64(&cat) };
        let format_version = u32::from_le_bytes(ver);
        Ok(Archive { file, catalog, file_len, trailing_bytes: real_len - file_len, catalog_bytes: cat.len() as u64, format_version, max_memory: None, lookups: AtomicU64::new(0), accession_index: Default::default(), partial: only.is_some(), state })
    }

    /// The packs written so far of an archive that has no catalogue yet: only for reading packs.
    fn of_packs(file: File, packs: Vec<PackEntry>) -> Archive {
        Archive {
            file,
            catalog: Catalog { packs, ..Default::default() },
            file_len: 0,
            trailing_bytes: 0,
            catalog_bytes: 0,
            format_version: FORMAT_VERSION,
            max_memory: None,
            lookups: AtomicU64::new(0),
            accession_index: Default::default(),
            partial: true,
            state: ArchiveState { end: 0, catalog_xxh3: 0 },
        }
    }

    /// The catalogue as it is stored.
    fn stored_catalog(&self) -> Result<Vec<u8>> {
        let mut z = vec![0u8; self.catalog_bytes as usize];
        self.file.read_exact_at(&mut z, self.file_len - FOOTER_LEN - self.catalog_bytes)?;
        Ok(z)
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
        // end -> start of every pack and blob, to step back over what an append, `table add` or
        // `genes add` wrote between the catalogue it started from and its own
        let mut pack_start: HashMap<u64, u64> = data_ranges(cat).collect();
        let mut end = self.file_len - FOOTER_LEN - self.catalog_bytes;
        while (out.len() as u64) < n_removed {
            while let Some(&start) = pack_start.get(&end) {
                end = start;
            }
            // what lies before the packs of an append is the footer of the state it started from
            if end < SUPERBLOCK_LEN + FOOTER_LEN {
                break;
            }
            let Some(z) = catalog_at(&self.file, end - FOOTER_LEN, false)? else {
                break;
            };
            end -= FOOTER_LEN + z.len() as u64;
            let Ok(old) = Catalog::from_stored(&z) else {
                break;
            };
            // tables and gene blobs this catalogue had and a later one replaced or dropped
            for (end, start) in data_ranges(&old) {
                pack_start.entry(end).or_insert(start);
            }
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
    /// taxonomy of the input (or, if it is empty, the one the genome had), ready for [`AppendOptions::restore`]. Only inputs whose accession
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
                let Some(candidates) = by_accession.get(crate::catalog::normalize_accession(&g.accession)) else {
                    return Ok(None);
                };
                let data = read_genome_file(&g.path)?;
                let md5 = pack::md5_of(&data);
                let same = candidates.iter().find(|r| r.entry.raw_size == data.len() as u64 && r.entry.md5 == md5);
                // with no taxonomy given, the one it had
                Ok(same.map(|r| RemovedGenome { entry: r.entry.clone(), taxonomy: if g.taxonomy.is_empty() { r.taxonomy.clone() } else { g.taxonomy.clone() } }))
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

    /// The blob of a table, checked against its checksum.
    pub fn read_table_bytes(&self, t: &TableEntry) -> Result<Vec<u8>> {
        let mut buf = vec![0u8; t.len as usize];
        self.file.read_exact_at(&mut buf, t.offset)?;
        if xxh3_64(&buf) != t.xxh3 {
            bail!("checksum mismatch in table {}", t.name);
        }
        Ok(buf)
    }

    /// The bytes of a gene blob, checked against the catalogue's checksum.
    pub fn read_gene_bytes(&self, b: &BlobRef) -> Result<Vec<u8>> {
        let len = usize::try_from(b.len).ok().filter(|_| b.offset.checked_add(b.len).is_some_and(|e| e <= self.file_len)).context("gene blob out of range")?;
        let mut buf = vec![0u8; len];
        self.file.read_exact_at(&mut buf, b.offset)?;
        if xxh3_64(&buf) != b.xxh3 {
            bail!("checksum mismatch in the gene blob at {} (pack {})", b.offset, b.pack);
        }
        Ok(buf)
    }

    /// A decoded gene blob.
    pub fn read_gene_blob(&self, b: &BlobRef) -> Result<genes::AnyBlob> {
        genes::AnyBlob::parse(&self.read_gene_bytes(b)?).with_context(|| format!("gene blob of pack {}", b.pack))
    }

    /// The gene set `name`, or the only one when `name` is `None`.
    pub fn gene_set(&self, name: Option<&str>) -> Result<usize> {
        let sets = &self.catalog.gene_sets;
        match name {
            Some(n) => sets.iter().position(|s| s.name == n).with_context(|| format!("the archive has no gene set {n}")),
            None => match sets.len() {
                0 => bail!("the archive holds no genes"),
                1 => Ok(0),
                _ => bail!("the archive has {} gene sets ({}); choose one with --set", sets.len(), sets.iter().map(|s| s.name.as_str()).collect::<Vec<_>>().join(", ")),
            },
        }
    }

    /// The gene files of one genome from gene set `set` (the only one when `None`).
    pub fn gene_files(&self, accession: &str, set: Option<&str>, want: genes::Want) -> Result<genes::Files> {
        let si = self.gene_set(set)?;
        let Some(id) = self.lookup(&[accession])[0] else { bail!("accession not in archive: {accession}") };
        let g = &self.catalog.genomes[id as usize];
        let r = GeneReader::new(self, si, &[id])?;
        if !r.has(g) {
            bail!("{accession} has no genes in gene set {}", self.catalog.gene_sets[si].name);
        }
        let fasta = self.genome(accession)?;
        r.files(g, &fasta, want, false)?.context("genes not found")
    }

    /// The gene files of the genomes `ids` in gene set `set`, each pack decoded once and the
    /// packs in parallel: (accession, files) for every genome that has genes in the set, in no
    /// particular order. All of them are held in memory.
    pub fn gene_files_of(&self, ids: &[u32], set: Option<&str>, want: genes::Want) -> Result<Vec<(String, genes::Files)>> {
        let si = self.gene_set(set)?;
        let r = GeneReader::new(self, si, ids)?;
        let with: Vec<u32> = ids.iter().copied().filter(|&id| self.catalog.genomes.get(id as usize).is_some_and(|g| r.has(g))).collect();
        let out = std::sync::Mutex::new(Vec::with_capacity(with.len()));
        self.par_for_each_or(&with, Each { slow: true, prepare: Some(&|p| r.prepare(p)), ..Default::default() }, |_, _, e| Err(e), |g, fasta| {
            if let Some(f) = r.files(g, fasta, want, false)? {
                out.lock().unwrap_or_else(|e| e.into_inner()).push((g.accession.clone(), f));
            }
            Ok(())
        })?;
        Ok(out.into_inner().unwrap_or_else(|e| e.into_inner()))
    }

    /// Read every gene blob and check its checksum; with `decode`, parse it too. Returns the
    /// blobs and bytes read.
    pub fn check_gene_blobs(&self, decode: bool) -> Result<(usize, u64)> {
        let blobs: Vec<&BlobRef> = self.catalog.gene_sets.iter().flat_map(|s| &s.blobs).collect();
        if let Some((.., e)) = self.damaged_gene_blobs(decode).into_iter().next() {
            return Err(e);
        }
        Ok((blobs.len(), blobs.iter().map(|b| b.len).sum()))
    }

    /// The gene blobs that fail [`Archive::check_gene_blobs`]: the gene set (its place in the
    /// catalogue), the blob and the reason.
    pub fn damaged_gene_blobs(&self, decode: bool) -> Vec<(usize, &BlobRef, anyhow::Error)> {
        let blobs: Vec<(usize, &BlobRef)> = self.catalog.gene_sets.iter().enumerate().flat_map(|(i, s)| s.blobs.iter().map(move |b| (i, b))).collect();
        let check = |b: &BlobRef| -> Result<()> {
            let bytes = self.read_gene_bytes(b)?;
            if decode {
                let blob = genes::AnyBlob::parse(&bytes).with_context(|| format!("gene blob of pack {}", b.pack))?;
                let entries = blob.entries();
                for l in &b.live {
                    let e = entries.get(l.slot as usize).context("gene set directory: slot out of range")?;
                    if e.0 != l.index || e.1 != l.genes {
                        bail!("gene blob of pack {} does not match the gene set directory", b.pack);
                    }
                }
            }
            Ok(())
        };
        blobs.par_iter().filter_map(|&(s, b)| check(b).err().map(|e| (s, b, e))).collect()
    }

    /// A table's blob, its directory read now and its columns when decoded.
    pub fn open_table(&self, t: &TableEntry) -> Result<crate::table::StoredTable> {
        crate::table::StoredTable::open(self.file.try_clone()?, t.offset, t.len, self.stored_genomes())
    }

    /// Genomes the packs hold, listed or not: no table has more rows.
    pub fn stored_genomes(&self) -> u64 {
        self.catalog.packs.iter().map(|p| u64::from(p.n_genomes)).sum()
    }

    /// Read every table, check its checksums and decode all its columns. Returns the tables
    /// and their total size.
    pub fn check_tables(&self, decode: bool) -> Result<(usize, u64)> {
        match self.damaged_tables(decode).into_iter().next() {
            Some((_, e)) => Err(e),
            None => Ok((self.catalog.tables.len(), self.catalog.tables.iter().map(|t| t.len).sum())),
        }
    }

    /// The tables that fail [`Archive::check_tables`], by name, each with the reason.
    pub fn damaged_tables(&self, decode: bool) -> Vec<(String, anyhow::Error)> {
        let check = |t: &TableEntry| -> Result<()> {
            let blob = self.read_table_bytes(t)?;
            if decode {
                let s = crate::table::StoredTable::parse(blob, self.stored_genomes()).with_context(|| format!("table {}", t.name))?;
                let cols = s.decode_all().with_context(|| format!("table {}", t.name))?;
                let mut seen = std::collections::HashSet::new();
                for r in 0..s.rows {
                    if let crate::table::Cell::Text(a) = cols[0].cell(r) {
                        if !seen.insert(a) {
                            bail!("table {}: accession {a} has two rows", t.name);
                        }
                    }
                }
            }
            Ok(())
        };
        self.catalog.tables.iter().filter_map(|t| check(t).err().map(|e| (t.name.clone(), e))).collect()
    }

    /// Pack `pack` of the catalogue, or an error naming it if there is no such pack.
    pub fn pack_entry(&self, pack: u32) -> Result<&PackEntry> {
        self.catalog.packs.get(pack as usize).with_context(|| format!("no pack {pack}: the archive has {}", self.catalog.packs.len()))
    }

    /// Genome `id` of the catalogue, or an error naming it if there is no such genome.
    pub fn genome_entry(&self, id: u32) -> Result<&GenomeEntry> {
        self.catalog.genomes.get(id as usize).with_context(|| format!("no genome {id}: the archive has {}", self.catalog.genomes.len()))
    }

    pub fn read_pack_bytes(&self, pack: u32) -> Result<Vec<u8>> {
        let p = self.pack_entry(pack)?;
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
        let p = self.pack_entry(pack)?;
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
        let ids = self.lookup(&regions.iter().map(|r| r.accession.as_str()).collect::<Vec<_>>());
        let mut out: Vec<Option<Result<RegionSeq>>> = regions.iter().map(|_| None).collect();
        // pack -> (region, genome index in the pack)
        let mut by_pack: BTreeMap<u32, Vec<(usize, usize)>> = BTreeMap::new();
        for (i, r) in regions.iter().enumerate() {
            match ids[i] {
                Some(id) => {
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
                let contigs = index.contigs(genome)?.with_context(|| format!("{} is stored verbatim (its file is not plain FASTA; CRLF line ends are one cause), so it has no contigs", r.accession))?;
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
            let seqs = pack::decode_residue_ranges(&self.read_pack_bytes(p)?, self.reference_of(p)?, &ranges).with_context(|| format!("decoding pack {p}"))?;
            for ((i, mut r), seq) in found.into_iter().zip(seqs) {
                r.seq = seq;
                out.push((i, Ok(r)));
            }
        }
        Ok(out)
    }

    pub fn read_pack_header(&self, pack: u32) -> Result<pack::PackHeader> {
        let p = self.pack_entry(pack)?;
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
        match self.pack_entry(pack)?.ref_pack {
            Some(rp) => self.pack_symbols(rp).with_context(|| format!("decoding reference pack {rp} of pack {pack}")),
            None => Ok(Vec::new()),
        }
    }

    /// A pack's sequence symbols, for use as another pack's reference.
    pub fn pack_symbols(&self, pack: u32) -> Result<Vec<u8>> {
        pack::pack_symbols(&self.read_pack_bytes(pack)?, self.reference_of(pack)?)
    }

    /// Decode a pack (only what genomes `want` need, if given), first decoding its reference.
    pub fn decode_pack_subset(&self, pack: u32, want: Option<&[usize]>) -> Result<DecodedPack> {
        let reference = self.reference_of(pack)?;
        pack::decode_pack_ref(&self.read_pack_bytes(pack)?, want, reference)
    }

    /// Check every pack against its checksum in the catalogue, without decoding anything.
    /// (The catalogue's own checksum is checked when the archive is opened.) Returns the
    /// number of packs and their bytes.
    pub fn check_packs(&self) -> Result<(usize, u64)> {
        match self.damaged_packs().into_iter().next() {
            Some((_, e)) => Err(e),
            None => Ok((self.catalog.packs.len(), self.catalog.packs.iter().map(|p| p.len).sum())),
        }
    }

    /// The packs that cannot be read or do not match their checksum, each with the reason.
    pub fn damaged_packs(&self) -> Vec<(u32, anyhow::Error)> {
        let ids: Vec<u32> = (0..self.catalog.packs.len() as u32).collect();
        let total = self.catalog.packs.iter().map(|p| p.len).sum();
        let progress = crate::progress::Progress::new("Checking packs", total, crate::progress::Unit::Bytes);
        ids.par_iter()
            .filter_map(|&p| {
                let r = self.read_pack_bytes(p);
                progress.inc(self.catalog.packs[p as usize].len);
                r.err().map(|e| (p, e))
            })
            .collect()
    }

    /// Write a new archive at `out` that holds the genomes `ids` of this one. Packs are copied
    /// as they are, checked against their checksums, so nothing is decoded or encoded: a pack
    /// is copied whole when any of its genomes is wanted or when a wanted pack references it.
    /// Earlier catalogues and packs with no wanted genome are left behind. `note` is added to
    /// the build parameters (e.g. `subset 2026-12-18T09:30:00Z: 12 of 500 genomes`).
    ///
    /// The archive is written to `<out>.tmp` and renamed when complete.
    pub fn copy_to(&self, ids: &[u32], out: &Path, note: &str, force: bool) -> Result<CopySummary> {
        let cat = &self.catalog;
        let mut ids = ids.to_vec();
        ids.sort_unstable();
        ids.dedup();
        if ids.last().is_some_and(|&i| i as usize >= cat.genomes.len()) {
            bail!("genome id out of range");
        }
        let mut keep = vec![false; cat.packs.len()];
        for &id in &ids {
            keep[cat.genomes[id as usize].pack as usize] = true;
        }
        for p in 0..cat.packs.len() {
            if let (true, Some(r)) = (keep[p], cat.packs[p].ref_pack) {
                keep[r as usize] = true;
            }
        }
        let mut new_id = vec![u32::MAX; cat.packs.len()];
        let kept: Vec<u32> = (0..cat.packs.len() as u32).filter(|&p| keep[p as usize]).collect();
        for (n, &p) in kept.iter().enumerate() {
            new_id[p as usize] = n as u32;
        }
        let write = |tmp: &Path| -> Result<CopySummary> {
            let file = File::create(tmp).with_context(|| format!("creating {}", tmp.display()))?;
            let mut w = BufWriter::with_capacity(8 << 20, file);
            w.write_all(SUPER_MAGIC)?;
            w.write_all(&FORMAT_VERSION.to_le_bytes())?;
            w.write_all(&0u32.to_le_bytes())?;
            let mut pos = SUPERBLOCK_LEN;
            let mut packs = Vec::with_capacity(kept.len());
            let total: u64 = kept.iter().map(|&p| cat.packs[p as usize].len).sum();
            let progress = crate::progress::Progress::new("Copying packs", total, crate::progress::Unit::Bytes);
            // read a few packs at a time in parallel; write them in order
            for chunk in kept.chunks(rayon::current_num_threads().clamp(1, 16)) {
                let bytes: Vec<Vec<u8>> = chunk.par_iter().map(|&p| self.read_pack_bytes(p)).collect::<Result<_>>()?;
                for (&p, b) in chunk.iter().zip(&bytes) {
                    w.write_all(b).context("writing pack")?;
                    progress.inc(b.len() as u64);
                    let old = &cat.packs[p as usize];
                    packs.push(PackEntry { offset: pos, ref_pack: old.ref_pack.map(|r| new_id[r as usize]), ..old.clone() });
                    pos += b.len() as u64;
                }
            }
            let mut taxon_new = vec![u32::MAX; cat.taxa.len()];
            let mut taxa = Vec::new();
            let mut genomes = Vec::with_capacity(ids.len());
            for &id in &ids {
                let g = &cat.genomes[id as usize];
                if taxon_new[g.taxon as usize] == u32::MAX {
                    taxon_new[g.taxon as usize] = taxa.len() as u32;
                    taxa.push(cat.taxa[g.taxon as usize].clone());
                }
                genomes.push(GenomeEntry { taxon: taxon_new[g.taxon as usize], pack: new_id[g.pack as usize], ..g.clone() });
            }
            genomes.sort_by_key(|g| (g.pack, g.index));
            // tables keep the rows of the genomes kept
            let keep: std::collections::HashSet<&str> = genomes.iter().map(|g| g.accession.as_str()).collect();
            let mut new_tables = Vec::with_capacity(cat.tables.len());
            for t in &cat.tables {
                let blob = self.read_table_bytes(t)?;
                match crate::table::filter_table(t, blob.clone(), self.stored_genomes(), &keep).with_context(|| format!("table {}", t.name))? {
                    Some(nt) => new_tables.push(nt),
                    None => new_tables.push(NewTable { entry: t.clone(), blob }),
                }
            }
            let (tables, mut pos) = write_tables(&mut w, pos, &new_tables)?;
            drop(new_tables);
            // gene blobs of the packs kept that still give genes of a genome kept
            let listed: std::collections::HashSet<(u32, u32)> = ids.iter().map(|&id| (cat.genomes[id as usize].pack, cat.genomes[id as usize].index)).collect();
            let mut gene_sets = Vec::with_capacity(cat.gene_sets.len());
            for set in &cat.gene_sets {
                let mut blobs = Vec::new();
                for b in &set.blobs {
                    let live: Vec<Live> = b.live.iter().filter(|l| listed.contains(&(b.pack, l.index))).copied().collect();
                    if live.is_empty() || new_id[b.pack as usize] == u32::MAX {
                        continue;
                    }
                    let bytes = self.read_gene_bytes(b)?;
                    w.write_all(&bytes).context("writing gene blob")?;
                    blobs.push(BlobRef { pack: new_id[b.pack as usize], offset: pos, live, ..b.clone() });
                    pos += bytes.len() as u64;
                }
                if !blobs.is_empty() {
                    gene_sets.push(GeneSet { blobs, ..set.clone() });
                }
            }
            let stored: u64 = packs.iter().map(|p| p.n_genomes as u64).sum();
            let summary = CopySummary {
                genomes: genomes.len(),
                packs: packs.len(),
                packs_dropped: cat.packs.len() - packs.len(),
                unlisted_genomes: stored.saturating_sub(genomes.len() as u64),
                source_bytes: self.file_len,
                archive_bytes: 0,
            };
            let new = Catalog {
                version: 0,
                tool_version: format!("gcompress {}", env!("CARGO_PKG_VERSION")),
                created: cat.created.clone(),
                params: format!("{} | {note}", cat.params),
                meta: cat.meta.clone(),
                taxa,
                packs,
                genomes,
                tables,
                gene_sets,
                // a selection without representatives still says that none of its genomes is one
                marks_representatives: cat.has_representatives(),
            };
            let end = write_catalog(&mut w, pos, &new)?;
            w.flush()?;
            w.get_ref().sync_all()?;
            Ok(CopySummary { archive_bytes: end, ..summary })
        };
        write_then_rename(out, force, write)
    }

    /// Genome ids of the taxon `query` (see [`Catalog::genomes_in_taxon`]).
    pub fn ids_in_taxon(&self, query: &str) -> Vec<u32> {
        self.catalog.genomes_in_taxon(query)
    }

    /// The FASTA file of one genome, as given to `build`.
    pub fn genome(&self, accession: &str) -> Result<Vec<u8>> {
        let Some(id) = self.lookup(&[accession])[0] else { bail!("accession not in archive: {accession}") };
        let out = std::sync::Mutex::new(Vec::new());
        self.par_for_each(&[id], false, |_, buf| {
            *out.lock().unwrap() = std::mem::take(buf);
            Ok(())
        })?;
        Ok(out.into_inner().unwrap())
    }

    /// Decode the genomes `ids` in the background and hand them over one at a time, in no
    /// particular order. At most `2 x threads` decoded genomes wait for the caller, so memory
    /// stays bounded however slowly they are consumed. Dropping the iterator stops the work.
    /// An error ends the stream after it is returned; a stream that stops early for any other
    /// reason (a panic) ends with an error too, so it is never taken for a complete one.
    ///
    /// The genomes are decoded on a thread pool of the stream's own, with as many threads as
    /// the current pool: its threads wait while the caller is busy, and other parallel work
    /// the caller does meanwhile (another stream, a query) must not have to wait for them.
    pub fn stream(self: &std::sync::Arc<Self>, ids: Vec<u32>, verify: bool) -> GenomeStream {
        self.stream_with(move |ar, send| {
            ar.par_for_each(&ids, verify, |g, buf| send(Genome { accession: g.accession.clone(), taxonomy: ar.catalog.taxa[g.taxon as usize].clone(), fasta: std::mem::take(buf) }))
        })
    }

    /// The gene files of the genomes `ids` in gene set `set` (the only one when `None`), one
    /// genome at a time as (accession, files) and otherwise as [`Archive::stream`] does it.
    /// Genomes without genes in the set are left out. With `verify`, each genome is checked
    /// against its MD5 and its gene files against their checksum.
    pub fn stream_gene_files(self: &std::sync::Arc<Self>, mut ids: Vec<u32>, set: Option<&str>, want: genes::Want, verify: bool) -> Result<Stream<(String, genes::Files)>> {
        let si = self.gene_set(set)?;
        Ok(self.stream_with(move |ar, send| {
            let r = GeneReader::new(ar, si, &ids)?;
            ids.retain(|&id| r.has(&ar.catalog.genomes[id as usize]));
            ar.par_for_each_or(&ids, Each { verify, slow: true, prepare: Some(&|p| r.prepare(p)), ..Default::default() }, |_, _, e| Err(e), |g, fasta| match r.files(g, fasta, want, verify)? {
                Some(f) => send((g.accession.clone(), f)),
                None => Ok(()),
            })
        }))
    }

    /// A stream of what `work` sends, on threads of its own.
    fn stream_with<T, W>(self: &std::sync::Arc<Self>, work: W) -> Stream<T>
    where
        T: Send + 'static,
        W: FnOnce(&Archive, &(dyn Fn(T) -> Result<()> + Sync)) -> Result<()> + Send + 'static,
    {
        let threads = rayon::current_num_threads().max(1);
        let (tx, rx) = sync_channel::<Result<T>>(2 * threads);
        let complete = std::sync::Arc::new(AtomicBool::new(false));
        let done = std::sync::Arc::clone(&complete);
        let ar = std::sync::Arc::clone(self);
        let run = move || {
            let pool = match rayon::ThreadPoolBuilder::new().num_threads(threads).thread_name(|i| format!("gcompress-stream-{i}")).build() {
                Ok(p) => p,
                Err(e) => {
                    let _ = tx.send(Err(anyhow!("starting the decoding threads: {e}")));
                    return;
                }
            };
            let gone = AtomicBool::new(false);
            let send = |item: T| {
                tx.send(Ok(item)).map_err(|_| {
                    gone.store(true, Ordering::Relaxed);
                    anyhow!("the genome stream was dropped")
                })
            };
            let decode = || work(&ar, &send);
            let r = match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| pool.install(decode))) {
                Ok(r) => r,
                Err(p) => {
                    let why = p.downcast_ref::<&str>().map(|s| s.to_string()).or_else(|| p.downcast_ref::<String>().cloned()).unwrap_or_else(|| "a panic".into());
                    Err(anyhow!("decoding stopped: {why}"))
                }
            };
            match r {
                Ok(()) => done.store(true, Ordering::Release),
                Err(e) if !gone.load(Ordering::Relaxed) => {
                    let _ = tx.send(Err(e));
                }
                Err(_) => {}
            }
        };
        if let Err(e) = std::thread::Builder::new().name("gcompress-stream".into()).spawn(run) {
            let (tx, rx) = sync_channel(1);
            let _ = tx.send(Err(anyhow!("starting the decoding thread: {e}")));
            return Stream { rx, complete, ended: false };
        }
        Stream { rx, complete, ended: false }
    }

    /// The genome ids of `accessions` (as [`Catalog::lookup`]). The first lookups scan the
    /// genome table; once there have been [`LOOKUPS_BEFORE_INDEX`], an index of the accessions
    /// is built and answers the rest.
    pub fn lookup(&self, accessions: &[&str]) -> Vec<Option<u32>> {
        let index = match self.accession_index.get() {
            Some(index) => index,
            None if self.lookups.fetch_add(accessions.len() as u64, Ordering::Relaxed) + (accessions.len() as u64) < LOOKUPS_BEFORE_INDEX => {
                return self.catalog.lookup(accessions);
            }
            None => self.accession_index.get_or_init(|| {
                let mut m = HashMap::with_capacity(self.catalog.genomes.len());
                for (id, g) in self.catalog.genomes.iter().enumerate() {
                    m.insert(xxh3_64(g.accession.as_bytes()), id as u32);
                }
                m
            }),
        };
        accessions
            .iter()
            .map(|a| {
                let a = crate::catalog::normalize_accession(a);
                match index.get(&xxh3_64(a.as_bytes())) {
                    Some(&id) if self.catalog.genomes[id as usize].accession == a => Some(id),
                    // two accessions with the same hash (the index holds one of them), or none
                    Some(_) => self.catalog.lookup(&[a])[0],
                    None => None,
                }
            })
            .collect()
    }

    /// Resolve accessions to genome ids: the ids found, and the
    /// accessions not in the archive.
    pub fn resolve_accessions<'a>(&self, accs: impl Iterator<Item = &'a str>) -> (Vec<u32>, Vec<String>) {
        let accs: Vec<&str> = accs.map(crate::catalog::normalize_accession).collect();
        let (mut found, mut missing) = (Vec::new(), Vec::new());
        for (a, id) in accs.iter().zip(self.lookup(&accs)) {
            match id {
                Some(i) => found.push(i),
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
    ///
    /// The first error stops the work: see [`Archive::par_for_each_or`] to go on past damage.
    pub fn par_for_each<F>(&self, ids: &[u32], verify: bool, f: F) -> Result<()>
    where
        F: Fn(&GenomeEntry, &mut Vec<u8>) -> Result<()> + Sync,
    {
        self.par_for_each_or(ids, Each { verify, ..Default::default() }, |_, _, e| Err(e), f)
    }

    /// [`Archive::par_for_each`], with a say in what happens when genomes cannot be read: a pack
    /// that is damaged, one whose reference pack is, or a genome that does not match its MD5
    /// (with `verify`). `damaged` gets the pack, the ids of the selected genomes that are lost
    /// with it, and the error; when it returns `Ok`, the work goes on without them. An error of
    /// `f` always stops it.
    pub fn par_for_each_or<F, D>(&self, ids: &[u32], how: Each<'_>, damaged: D, f: F) -> Result<()>
    where
        F: Fn(&GenomeEntry, &mut Vec<u8>) -> Result<()> + Sync,
        D: Fn(u32, &[u32], anyhow::Error) -> Result<()> + Sync,
    {
        let Each { verify, slow, held_percent, work_percent, prepare } = how;
        let damaged = &damaged;
        let mut by_pack: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
        for &id in ids {
            by_pack.entry(self.genome_entry(id)?.pack).or_default().push(id);
        }
        // one task per reference root: the root pack and the packs that reference it, so the
        // root is decoded once
        let mut by_root: BTreeMap<u32, Vec<(u32, Vec<u32>)>> = BTreeMap::new();
        for (pack, members) in by_pack {
            let root = self.catalog.packs[pack as usize].ref_pack.unwrap_or(pack);
            by_root.entry(root).or_default().push((pack, members));
        }
        let groups: Vec<(u32, Vec<PackMembers>)> = by_root.into_iter().collect();
        let f = &f;
        // Render the genomes of a pack in parallel only when there are fewer packs than
        // threads (a taxon, a list): idle threads then take over MD5, gzip and writing. With
        // more packs every thread already has a pack to decode, and a thread waiting on a
        // parallel render starts decoding another pack while its own is still in memory: on all
        // of R232 at 48 threads that raised peak memory from 27 GB to 45 GB for no gain in speed.
        // a group holds its packs' decoded sequence, their bytes, and the root's symbols: each
        // pack that references it is decoded behind them, in a copy but for the last
        let cost = |(root, items): &(u32, Vec<PackMembers>)| -> u64 { self.group_cost(*root, items, held_percent) };
        // When the memory budget holds packs back, threads are idle as well, and a pack is
        // only ever started within the budget: its genomes are rendered in parallel then too.
        // Rendering in parallel holds a buffer per thread (a batch of genomes when verifying),
        // which comes out of the budget; where that would take more than a quarter of it, the
        // genomes of a pack are rendered one after another.
        let batch = if slow { SLOW_BATCH_BYTES } else { VERIFY_BATCH_BYTES };
        let threads = rayon::current_num_threads() as u64;
        let largest = groups.iter().flat_map(|g| &g.1).flat_map(|i| &i.1).map(|&id| self.catalog.genomes[id as usize].raw_size).max().unwrap_or(0);
        let work = (largest as u128 * work_percent as u128 / 100) as u64 + if verify { batch } else { 16 << 20 };
        let lanes = match self.max_memory {
            Some(b) if work_percent > 0 => (b / 2 / work).clamp(1, threads),
            _ => threads,
        };
        let render = lanes * work;
        // Where `f` takes most of the time, a few packs give every thread work, and a pack on
        // each thread would only take memory: 129 GB for the proteins of a genus (review E17).
        let budget = match self.max_memory {
            b if !slow => b,
            b => Some(b.unwrap_or(u64::MAX).min(render + (4 + threads / 10) * SLOW_PACK_BYTES)),
        };
        let held_back = budget.is_some_and(|budget| largest_together(&groups, cost) > budget);
        let (par, budget) = match budget {
            Some(b) if work_percent > 0 || ((held_back || slow) && render <= b / 4) => (true, Some(b.saturating_sub(render))),
            budget => (groups.len() < rayon::current_num_threads(), budget),
        };
        if par {
            let gate = Gate::new(budget.unwrap_or(u64::MAX));
            let within = budget.map(Gate::new);
            let work = PackWork { ar: self, verify, batch, prepare, lanes: lanes as usize, queue: Default::default(), damaged, f, gate: &gate, within: within.as_ref(), held_percent, spare: (0..threads).map(|_| Default::default()).collect() };
            rayon::in_place_scope(|s| {
                for group in &groups {
                    let Some(pass) = gate.enter(cost(group)) else { return };
                    let work = &work;
                    s.spawn(move |s| work.group(s, group.0, &group.1, Arc::new(pass)));
                }
            });
            drop(work);
            return gate.finish();
        }
        par_budgeted(&groups, budget, cost, |(root, items)| -> Result<()> {
            let render = |d: &DecodedPack, members: &[u32]| {
                let mut bufs = Vec::new();
                self.batches(members, verify, batch).into_iter().try_for_each(|ids| self.render_batch(d, ids, verify, &mut bufs, damaged, f))
            };
            let deps: Vec<&PackMembers> = items.iter().filter(|(p, _)| p != root).collect();
            let mut root_syms: Option<Vec<u8>> = None;
            if let Some((_, members)) = items.iter().find(|(p, _)| p == root) {
                match self.decode_for(*root, members, !deps.is_empty(), Reference::default()) {
                    Ok(d) => {
                        render(&d, members)?;
                        if !deps.is_empty() {
                            // an error is met again, and reported for the packs it affects, below
                            root_syms = d.into_symbols().ok();
                        }
                    }
                    Err(e) => damaged(*root, members, e)?,
                }
            }
            if deps.is_empty() {
                return Ok(());
            }
            let syms = share(root_syms.map_or_else(|| self.pack_symbols(*root), Ok), deps.len());
            // a group over the budget runs alone: its packs then go a few at a time
            let over = budget.filter(|&b| self.group_cost(*root, items, held_percent) > b);
            let deps: Vec<(&PackMembers, std::sync::Mutex<Option<SharedSymbols>>)> = deps.into_iter().zip(syms.into_iter().map(|s| std::sync::Mutex::new(Some(s)))).collect();
            par_budgeted(
                &deps,
                over,
                |((pack, members), _)| self.pack_cost(*pack, members, *root, true, held_percent),
                |((pack, members), syms)| {
                    let Some(syms) = syms.lock().unwrap_or_else(|e| e.into_inner()).take() else { return Ok(()) };
                    match self.decode_dependant(*pack, members, *root, syms) {
                        Ok(d) => render(&d, members),
                        Err(e) => damaged(*pack, members, e),
                    }
                },
            )
        })
    }

    /// What one pack of the group of reference pack `root` holds while it is decoded and
    /// passed on: its decoded sequence and its bytes, a copy of the root's symbols to decode
    /// behind (but for the last pack), and what the caller keeps of its genomes.
    fn pack_cost(&self, pack: u32, members: &[u32], root: u32, has_deps: bool, held_percent: u64) -> u64 {
        let held = members.iter().map(|&id| self.catalog.genomes[id as usize].raw_size).sum::<u64>() / 100 * held_percent;
        let syms = if pack == root { 0 } else { self.catalog.packs[root as usize].raw_bytes };
        self.decode_memory(pack, members, pack == root && has_deps).saturating_add(syms).saturating_add(held)
    }

    /// [`Self::pack_cost`] of all the packs of a group.
    fn group_cost(&self, root: u32, items: &[PackMembers], held_percent: u64) -> u64 {
        let has_deps = items.iter().any(|(p, _)| *p != root);
        items.iter().fold(0u64, |sum, (pack, members)| sum.saturating_add(self.pack_cost(*pack, members, root, has_deps, held_percent)))
    }

    /// Estimated memory of decoding `pack` for `members`: its bytes and its sequence up to
    /// the last wanted genome (all of it when `full`), plus a share for rendered genomes.
    fn decode_memory(&self, pack: u32, members: &[u32], full: bool) -> u64 {
        let share = self.decode_bases(pack, members, full);
        self.catalog.packs[pack as usize].len + share + share / 8 + (64 << 20)
    }

    /// About how much sequence decoding `pack` for `members` gives.
    fn decode_bases(&self, pack: u32, members: &[u32], full: bool) -> u64 {
        let p = &self.catalog.packs[pack as usize];
        let last = members.iter().map(|&id| self.catalog.genomes[id as usize].index as u64 + 1).max().unwrap_or(0);
        if full || p.n_genomes == 0 { p.raw_bytes } else { (p.raw_bytes as u128 * last as u128 / p.n_genomes as u128) as u64 }
    }

    /// The error of a pack whose reference pack `root` is lost with error `e`: damage of its own
    /// is told first.
    fn damage_with_root(&self, pack: u32, root: u32, e: &anyhow::Error) -> anyhow::Error {
        self.read_pack_bytes(pack).err().unwrap_or_else(|| anyhow!("its reference pack {root} cannot be read: {e:#}"))
    }

    /// Decode a pack for `members` with the symbols of its reference pack `root` (see [`share`]).
    /// The last pack that needs them decodes in their memory, the others in a copy.
    fn decode_dependant(&self, pack: u32, members: &[u32], root: u32, syms: SharedSymbols) -> Result<DecodedPack> {
        match syms {
            Ok(syms) => self.decode_for(pack, members, false, syms.into()),
            Err(e) => Err(self.damage_with_root(pack, root, &e)),
        }
    }

    /// Decode a pack for `members`: only up to the last of them, unless they are the whole
    /// pack or `full` is requested. `reference` must be the pack's reference symbols, if any.
    fn decode_for(&self, pack: u32, members: &[u32], full: bool, reference: Reference) -> Result<DecodedPack> {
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

    fn render_batch<F, D>(&self, d: &DecodedPack, ids: &[u32], verify: bool, bufs: &mut Vec<Vec<u8>>, damaged: &D, f: &F) -> Result<()>
    where
        F: Fn(&GenomeEntry, &mut Vec<u8>) -> Result<()> + Sync,
        D: Fn(u32, &[u32], anyhow::Error) -> Result<()> + Sync,
    {
        let lost = |id: u32, e: anyhow::Error| damaged(self.catalog.genomes[id as usize].pack, &[id], e);
        if bufs.len() < ids.len() {
            bufs.resize_with(ids.len(), Vec::new);
        }
        let mut skip = [false; VERIFY_BATCH_GENOMES];
        for ((buf, &id), skip) in bufs.iter_mut().zip(ids).zip(&mut skip) {
            buf.clear();
            if let Err(e) = d.render_genome(self.catalog.genomes[id as usize].index as usize, buf) {
                lost(id, e)?;
                *skip = true;
            }
        }
        let digests = if verify { crate::md5mb::md5_many(&bufs[..ids.len()].iter().map(|b| &b[..]).collect::<Vec<_>>()) } else { Vec::new() };
        for (k, (buf, &id)) in bufs.iter_mut().zip(ids).enumerate() {
            let g = &self.catalog.genomes[id as usize];
            if skip[k] {
                continue;
            }
            if verify && (buf.len() as u64 != g.raw_size || digests[k] != g.md5) {
                lost(id, anyhow!("verification failed for {}", g.accession))?;
                continue;
            }
            f(g, buf)?;
        }
        Ok(())
    }

    /// The genomes of a pack in the batches they are rendered in: one at a time, or with
    /// `verify` up to `bytes` of FASTA, since eight buffers hash together several times faster
    /// than one after another (see `md5mb`).
    fn batches<'a>(&self, members: &'a [u32], verify: bool, bytes: u64) -> Vec<&'a [u32]> {
        if !verify {
            return members.chunks(1).collect();
        }
        let mut batches: Vec<&[u32]> = Vec::new();
        let (mut start, mut sum) = (0, 0u64);
        for (i, &id) in members.iter().enumerate() {
            sum += self.catalog.genomes[id as usize].raw_size;
            if sum >= bytes || i + 1 - start == VERIFY_BATCH_GENOMES {
                batches.push(&members[start..=i]);
                (start, sum) = (i + 1, 0);
            }
        }
        if start < members.len() {
            batches.push(&members[start..]);
        }
        batches
    }
}

/// How `genes add` stores genes.
#[derive(Clone, Debug)]
pub struct GeneAddOptions {
    /// The gene set: a new one is created.
    pub set: String,
    /// Keep Prodigal's scores. `None` takes the set's choice (no scores for a new set).
    pub scores: Option<bool>,
    /// Replace the genes of genomes that already have genes in the set.
    pub replace: bool,
    /// Where the genes come from, for the catalogue.
    pub source: String,
    /// The profile of the GFF files ([`genes::PROFILE_PRODIGAL`] or
    /// [`crate::gff::PROFILE_NCBI`] or [`crate::gff::PROFILE_GFF`]); a set keeps the profile it
    /// was created with.
    pub profile: u8,
    /// Store the genes of the genomes that fit and skip those refused (listed in the summary's
    /// `refused`), instead of writing nothing. A genome refused with `replace` keeps its old
    /// genes.
    pub skip_refused: bool,
}

impl Default for GeneAddOptions {
    fn default() -> Self {
        GeneAddOptions { set: String::new(), scores: None, replace: false, source: String::new(), profile: genes::PROFILE_PRODIGAL, skip_refused: false }
    }
}

#[derive(Debug, Default)]
pub struct GeneAddSummary {
    pub genomes: usize,
    pub genes: u64,
    pub blobs: usize,
    pub blob_bytes: u64,
    pub replaced: usize,
    pub scores: bool,
    pub profile: u8,
    /// FASTA records given with the genes and checked, and those a rule did not rebuild
    /// exactly, which got a stored correction.
    pub fasta_records: u64,
    pub fasta_fixed: u64,
    /// Genomes whose gene or protein FASTA looks like another genome's, by accession (see
    /// `GffGenome::foreign_fasta`).
    pub fasta_mismatched: Vec<String>,
    /// Why the proteins written for some genomes differ from their caller's (Prodigal's tables
    /// that do not follow NCBI, Prodigal before 2.6.3), with the number of genomes.
    pub caller_differences: BTreeMap<String, u64>,
    pub new_set: bool,
    pub old_bytes: u64,
    pub archive_bytes: u64,
    /// With `skip_refused`, the genomes skipped and why, by accession.
    pub refused: Vec<Refused>,
}

/// A genome whose genes were refused, and why.
#[derive(Debug, Clone)]
pub struct Refused {
    pub accession: String,
    pub reason: String,
}

/// Genes refused by [`add_genes`]: every genome was checked, and nothing was written.
#[derive(Debug)]
pub struct GenesRefused(pub Vec<Refused>);

impl std::fmt::Display for GenesRefused {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let n = self.0.len();
        writeln!(f, "the genes of {n} genome{} were refused, so nothing was written:", if n == 1 { "" } else { "s" })?;
        for r in self.0.iter().take(10) {
            writeln!(f, "  {}: {}", r.accession, r.reason.replace('\n', "\n    "))?;
        }
        if n > 10 {
            writeln!(f, "  ... and {} more", n - 10)?;
        }
        Ok(())
    }
}

impl std::error::Error for GenesRefused {}

/// A genome's genes checked against its sequence and ready for a blob.
struct CheckedGenes {
    index: u32,
    hash: u64,
    n_genes: u32,
    /// FASTA records checked, and those that needed a correction (generic profile).
    records: u64,
    fixed: u64,
    kind: Checked,
}

/// [`Each::held_percent`] and [`Each::work_percent`] of adding genes, by profile (measured on
/// *E. coli*; DESIGN.md §25).
const MEMORY_GFF: (u64, u64) = (70, 2500);
const MEMORY_PRODIGAL: (u64, u64) = (20, 800);

enum Checked {
    Prodigal { genes: genes::GenomeGenes, start_k: Vec<u32>, start_types: Vec<[u8; 4]> },
    Gff(crate::gff::PackedGenome),
}

/// Add the genes of `rows` to the gene set `opts.set` of the archive at `path`, in place, like
/// `append`: new gene blobs, then a new catalogue and footer, after the current end. Each GFF is
/// checked against its genome as stored (see [`genes::parse_prodigal`]); if any is refused, every
/// genome is still checked, nothing is kept, and the error is a [`GenesRefused`] listing them.
pub fn add_genes(path: &Path, rows: &[GeneRow], opts: &GeneAddOptions, max_memory: Option<u64>) -> Result<GeneAddSummary> {
    let (file, ar) = open_for_change(path)?;
    add_genes_in(path, file, ar, None, rows, opts, max_memory)
}

/// [`add_genes`] to an archive that was just written and has no name yet, at `tmp` (which the
/// caller has locked): the genes and the new catalogue take the place of its catalogue, so
/// nothing in the file is unused. If they fail, the catalogue is written back.
fn add_genes_to_new(tmp: &Path, rows: &[GeneRow], opts: &GeneAddOptions, max_memory: Option<u64>) -> Result<GeneAddSummary> {
    let file = std::fs::OpenOptions::new().read(true).write(true).open(tmp).with_context(|| format!("opening {}", tmp.display()))?;
    let ar = Archive::from_file(file.try_clone()?, tmp, None, false)?;
    let tail_len = ar.catalog_bytes + FOOTER_LEN;
    let mut tail = vec![0u8; tail_len as usize];
    file.read_exact_at(&mut tail, ar.file_len - tail_len)?;
    add_genes_in(tmp, file, ar, Some(tail), rows, opts, max_memory)
}

/// The work of [`add_genes`], or with `tail`, the catalogue and footer of a new archive, that of
/// [`add_genes_to_new`].
fn add_genes_in(path: &Path, file: File, mut ar: Archive, tail: Option<Vec<u8>>, rows: &[GeneRow], opts: &GeneAddOptions, max_memory: Option<u64>) -> Result<GeneAddSummary> {
    use std::sync::Mutex;
    genes::check_set_name(&opts.set)?;
    if rows.is_empty() {
        bail!("the genes table lists no genomes: nothing to add");
    }
    ar.max_memory = max_memory;
    // what is written goes here
    let old_len = ar.file_len - tail.as_ref().map_or(0, |t| t.len() as u64);
    let cat = &ar.catalog;
    let existing = cat.gene_sets.iter().position(|s| s.name == opts.set);
    if let Some(i) = existing {
        if cat.gene_sets[i].profile != opts.profile {
            bail!("gene set {} holds {} genes; these are {}", opts.set, genes::profile_name(cat.gene_sets[i].profile), genes::profile_name(opts.profile));
        }
    }
    if opts.profile != genes::PROFILE_PRODIGAL && opts.scores == Some(true) {
        bail!("--gene-scores applies to Prodigal's GFF files; other profiles keep every attribute");
    }
    let scores = match (existing.map(|i| cat.gene_sets[i].scores), opts.scores) {
        (Some(a), Some(b)) if a != b => bail!("gene set {} was created {} scores; --gene-scores applies only when a set is created", opts.set, if a { "with" } else { "without" }),
        (Some(a), _) => a,
        (None, b) => b.unwrap_or(false),
    };
    // every accession must be in the archive, once
    let mut ids = Vec::with_capacity(rows.len());
    let mut by_acc: HashMap<&str, &GeneRow> = HashMap::with_capacity(rows.len());
    let mut unknown = Vec::new();
    for (row, id) in rows.iter().zip(cat.lookup(&rows.iter().map(|r| r.accession.as_str()).collect::<Vec<_>>())) {
        let accession = crate::catalog::normalize_accession(&row.accession);
        if by_acc.insert(accession, row).is_some() {
            bail!("the genes table lists {accession} twice");
        }
        match id {
            Some(id) => ids.push(id),
            None => unknown.push(row.accession.as_str()),
        }
    }
    if !unknown.is_empty() {
        bail!("{} genome{} of the genes table {} not in the archive: {}{}", unknown.len(), if unknown.len() == 1 { "" } else { "s" }, if unknown.len() == 1 { "is" } else { "are" }, unknown[..unknown.len().min(10)].join(", "), if unknown.len() > 10 { ", ..." } else { "" });
    }
    // genomes that have genes in the set already
    let located = existing.map(|i| cat.gene_sets[i].locate()).unwrap_or_default();
    let present: Vec<u32> = ids.iter().copied().filter(|&id| located.contains_key(&(cat.genomes[id as usize].pack, cat.genomes[id as usize].index))).collect();
    if !present.is_empty() && !opts.replace {
        let accs: Vec<&str> = present.iter().take(10).map(|&id| cat.genomes[id as usize].accession.as_str()).collect();
        bail!("{} genome{} already {} genes in set {} (use --replace): {}{}", present.len(), if present.len() == 1 { "" } else { "s" }, if present.len() == 1 { "has" } else { "have" }, opts.set, accs.join(", "), if present.len() > 10 { ", ..." } else { "" });
    }
    let before = match &tail {
        Some(t) => t[..ar.catalog_bytes as usize].to_vec(),
        None => ar.stored_catalog()?,
    };
    // an archive without a name yet is removed when its build is stopped, not repaired
    let _mark = tail.is_none().then(|| TailMark::new(path, old_len)).transpose()?;
    if tail.is_none() && ar.trailing_bytes > 0 {
        // left by an interrupted append
        file.set_len(old_len)?;
    }
    let mut remaining: HashMap<u32, usize> = HashMap::new();
    for &id in &ids {
        *remaining.entry(cat.genomes[id as usize].pack).or_default() += 1;
    }
    let pending: Mutex<HashMap<u32, (usize, Vec<CheckedGenes>)>> = Mutex::new(remaining.into_iter().map(|(p, n)| (p, (n, Vec::new()))).collect());
    let refused: Mutex<Vec<Refused>> = Mutex::new(Vec::new());
    let any_refused = AtomicBool::new(false);
    let fasta_counts: Mutex<(u64, u64)> = Mutex::new((0, 0));
    let mismatched: Mutex<Vec<String>> = Mutex::new(Vec::new());
    let differences: Mutex<BTreeMap<String, u64>> = Mutex::new(BTreeMap::new());
    let mut out = file.try_clone()?;
    {
        use std::io::{Seek, SeekFrom};
        out.seek(SeekFrom::Start(old_len))?;
    }
    let writer: Mutex<(BufWriter<File>, u64, Vec<BlobRef>)> = Mutex::new((BufWriter::with_capacity(8 << 20, out), old_len, Vec::new()));
    // the genes of a pack's genomes wait for the last of them, and are then joined
    // the columns of a pack are compressed side by side, in a quarter of the budget
    let at_once = max_memory.map_or(usize::MAX, |b| (b / 4 / genes::COMPRESS_BYTES) as usize).clamp(1, rayon::current_num_threads());
    let (held_percent, work_percent) = if crate::gff::is_generic(opts.profile) { MEMORY_GFF } else { MEMORY_PRODIGAL };
    let progress = crate::progress::Progress::new("Adding genes", ids.len() as u64, crate::progress::Unit::Items);
    let result = (|| -> Result<GeneAddSummary> {
        ar.par_for_each_or(&ids, Each { slow: true, held_percent, work_percent, ..Default::default() }, |_, _, e| Err(e), |g, data| -> Result<()> {
            progress.inc(1);
            let row = by_acc[g.accession.as_str()];
            let checked = (|| -> Result<CheckedGenes> {
                let gff = genes::read_text_file(&row.gff)?;
                let fna = row.fna.as_deref().map(genes::read_text_file).transpose()?;
                let faa = row.faa.as_deref().map(genes::read_text_file).transpose()?;
                let rna = row.rna.as_deref().map(genes::read_text_file).transpose()?;
                let contigs = genes::contigs_of(data);
                let input = genes::GeneInput { gff: &gff, fna: fna.as_deref(), faa: faa.as_deref(), rna: rna.as_deref(), table: row.table };
                if crate::gff::is_generic(opts.profile) {
                    let raw = crate::gff::raw_contigs(data);
                    let (gg, hash) = crate::gff::parse_gff(&input, &raw, opts.profile)?;
                    let n_genes = gg.n_genes() as u32;
                    // the records of the caller's FASTA files (a gene FASTA may hold RNA genes too)
                    let count = |f: &Option<Vec<u8>>| f.as_deref().map_or(0, |f| f.starts_with(b">") as u64 + memchr::memmem::find_iter(f, b"\n>").count() as u64);
                    let records = count(&fna) + count(&faa) + count(&rna);
                    let fixed = gg.fixed_records();
                    let names: Vec<Vec<u8>> = raw.into_iter().map(|c| c.name).collect();
                    if gg.foreign_fasta {
                        mismatched.lock().unwrap_or_else(|e| e.into_inner()).push(g.accession.clone());
                    }
                    return Ok(CheckedGenes { index: g.index, hash, n_genes, records, fixed, kind: Checked::Gff(crate::gff::PackedGenome::new(g.index, &gg, hash, &names)?) });
                }
                let (gg, hash) = genes::parse_prodigal(&input, &contigs, scores)?;
                for d in genes::caller_differences(&gg) {
                    *differences.lock().unwrap_or_else(|e| e.into_inner()).entry(d).or_default() += 1;
                }
                let b = genes::BlobGenome::new(g.index, &gg, hash, &contigs)?;
                let (start_k, start_types) = (b.start_k, b.start_types);
                let n_genes = gg.n_genes() as u32;
                Ok(CheckedGenes { index: g.index, hash, n_genes, records: 0, fixed: 0, kind: Checked::Prodigal { genes: gg, start_k, start_types } })
            })();
            let checked = match checked {
                Ok(c) => Some(c),
                Err(e) => {
                    let reason = format!("{e:#}");
                    if !any_refused.swap(true, Ordering::Relaxed) {
                        let then = if opts.skip_refused { "it is skipped" } else { "the other genomes are still checked, but nothing will be written" };
                        log::warn!("The genes of {} are refused ({}); {then}.", g.accession, reason.replace('\n', " "));
                    }
                    refused.lock().unwrap_or_else(|e| e.into_inner()).push(Refused { accession: g.accession.clone(), reason });
                    if !opts.skip_refused {
                        return Ok(());
                    }
                    None
                }
            };
            if any_refused.load(Ordering::Relaxed) && !opts.skip_refused {
                // nothing will be written: only the checks go on
                return Ok(());
            }
            let done = {
                let mut p = pending.lock().unwrap_or_else(|e| e.into_inner());
                let entry = p.get_mut(&g.pack).context("pack not planned")?;
                entry.0 -= 1;
                entry.1.extend(checked);
                if entry.0 == 0 {
                    p.remove(&g.pack).map(|e| e.1)
                } else {
                    None
                }
            };
            let Some(mut members) = done else { return Ok(()) };
            if members.is_empty() {
                // every genome of the pack was refused
                return Ok(());
            }
            members.sort_by_key(|c| c.index);
            let live: Vec<Live> = members.iter().enumerate().map(|(slot, c)| Live { index: c.index, slot: slot as u32, genes: c.n_genes }).collect();
            {
                let mut f = fasta_counts.lock().unwrap_or_else(|e| e.into_inner());
                f.0 += members.iter().map(|c| c.records).sum::<u64>();
                f.1 += members.iter().map(|c| c.fixed).sum::<u64>();
            }
            let blob = if crate::gff::is_generic(opts.profile) {
                let packed: Vec<crate::gff::PackedGenome> = members.into_iter().filter_map(|c| if let Checked::Gff(p) = c.kind { Some(p) } else { None }).collect();
                crate::gff::encode_packed(&packed, opts.profile, at_once)?
            } else {
                let mut bgs = Vec::with_capacity(members.len());
                for c in members.iter_mut() {
                    if let Checked::Prodigal { genes, start_k, start_types } = &mut c.kind {
                        bgs.push(genes::BlobGenome { index: c.index, genes, hash: c.hash, start_k: std::mem::take(start_k), start_types: std::mem::take(start_types) });
                    }
                }
                genes::encode_blob_with(&bgs, scores, at_once)?
            };
            let mut w = writer.lock().unwrap_or_else(|e| e.into_inner());
            let offset = w.1;
            w.0.write_all(&blob).context("writing gene blob")?;
            w.1 += blob.len() as u64;
            w.2.push(BlobRef { pack: g.pack, offset, len: blob.len() as u64, xxh3: xxh3_64(&blob), slots: live.len() as u32, live });
            Ok(())
        })?;
        drop(progress);
        let mut refused = std::mem::take(&mut *refused.lock().unwrap_or_else(|e| e.into_inner()));
        refused.sort_by(|a, b| a.accession.cmp(&b.accession));
        let (mut w, pos, mut blobs) = writer.into_inner().unwrap_or_else(|e| e.into_inner());
        if !refused.is_empty() && (!opts.skip_refused || blobs.is_empty()) {
            return Err(GenesRefused(refused).into());
        }
        blobs.sort_by_key(|b| (b.pack, b.offset));
        let mut cat = ar.catalog.clone();
        // a genome refused keeps its old genes
        let skipped: std::collections::HashSet<&str> = refused.iter().map(|r| r.accession.as_str()).collect();
        let replaced = present.iter().filter(|&&id| !skipped.contains(ar.catalog.genomes[id as usize].accession.as_str())).count();
        let mut sum = GeneAddSummary { scores, profile: opts.profile, old_bytes: old_len, replaced, ..Default::default() };
        sum.blobs = blobs.len();
        (sum.fasta_records, sum.fasta_fixed) = *fasta_counts.lock().unwrap_or_else(|e| e.into_inner());
        sum.fasta_mismatched = std::mem::take(&mut mismatched.lock().unwrap_or_else(|e| e.into_inner()));
        sum.fasta_mismatched.sort();
        sum.caller_differences = std::mem::take(&mut *differences.lock().unwrap_or_else(|e| e.into_inner()));
        sum.blob_bytes = blobs.iter().map(|b| b.len).sum();
        sum.genomes = blobs.iter().map(|b| b.live.len()).sum();
        sum.genes = blobs.iter().flat_map(|b| &b.live).map(|l| l.genes as u64).sum();
        sum.refused = refused;
        let si = match existing {
            Some(i) => i,
            None => {
                sum.new_set = true;
                cat.gene_sets.push(GeneSet { name: opts.set.clone(), profile: opts.profile, scores, source: String::new(), added: crate::timestamp::now_iso(), blobs: Vec::new() });
                cat.gene_sets.len() - 1
            }
        };
        let set = &mut cat.gene_sets[si];
        // the genomes given now no longer take their genes from older blobs
        let given: std::collections::HashSet<(u32, u32)> = blobs.iter().flat_map(|b| b.live.iter().map(move |l| (b.pack, l.index))).collect();
        for b in set.blobs.iter_mut() {
            b.live.retain(|l| !given.contains(&(b.pack, l.index)));
        }
        set.blobs.retain(|b| !b.live.is_empty());
        set.blobs.extend(blobs);
        if !set.source.split("; ").any(|s| s == opts.source) {
            set.source = if set.source.is_empty() { opts.source.clone() } else { format!("{}; {}", set.source, opts.source) };
        }
        // "build": written with the genomes, where no earlier catalogue is left in the file
        let verb = match (tail.is_some(), present.is_empty()) {
            (true, _) => "build",
            (false, true) => "add",
            (false, false) => "replace",
        };
        cat.params = format!("{} | genes {verb} {} {}: {}", cat.params, opts.set, crate::timestamp::now_iso(), opts.source);
        let end = commit_catalog(&mut w, pos, &cat, &before)?;
        if tail.is_some() {
            // the footer is the end of the file, whatever the catalogue written first took
            file.set_len(end)?;
        }
        sum.archive_bytes = end;
        Ok(sum)
    })();
    match result {
        Ok(sum) => Ok(sum),
        Err(e) => {
            let _ = file.set_len(old_len);
            if let Some(t) = &tail {
                let _ = file.write_all_at(t, old_len);
            }
            let _ = file.sync_all();
            if e.is::<GenesRefused>() {
                Err(e)
            } else {
                Err(e.context("adding genes failed; archive restored to its previous state"))
            }
        }
    }
}

/// Drop the gene set `set`, or with `accessions` only the genes of those genomes, by writing a
/// new catalogue after the current end. The blobs stay in the file, unused, until `compact`.
/// Returns the genomes whose genes were dropped.
pub fn drop_genes(path: &Path, set: &str, accessions: Option<&[String]>) -> Result<u64> {
    let (file, ar) = open_for_change(path)?;
    let old_len = ar.file_len;
    let mut cat = ar.catalog.clone();
    let si = cat.gene_sets.iter().position(|s| s.name == set).with_context(|| format!("the archive has no gene set {set}"))?;
    if accessions.is_some_and(|a| a.is_empty()) {
        // a new catalogue would only add dead space
        return Ok(0);
    }
    let dropped = match accessions {
        None => cat.gene_sets.remove(si).n_genomes(),
        Some(accs) => {
            let ids = cat.lookup(&accs.iter().map(|a| crate::catalog::normalize_accession(a)).collect::<Vec<_>>());
            let located = cat.gene_sets[si].locate();
            let mut drop = std::collections::HashSet::new();
            let mut missing: Vec<&str> = Vec::new();
            for (a, id) in accs.iter().zip(ids) {
                match id.map(|id| (cat.genomes[id as usize].pack, cat.genomes[id as usize].index)).filter(|k| located.contains_key(k)) {
                    Some(k) => {
                        drop.insert(k);
                    }
                    None => missing.push(a.as_str()),
                }
            }
            let mut told = std::collections::HashSet::new();
            missing.retain(|a| told.insert(*a));
            if !missing.is_empty() {
                bail!("{} genome{} no genes in set {set}: {}{}", missing.len(), if missing.len() == 1 { " has" } else { "s have" }, missing[..missing.len().min(10)].join(", "), if missing.len() > 10 { ", ..." } else { "" });
            }
            let s = &mut cat.gene_sets[si];
            for b in s.blobs.iter_mut() {
                b.live.retain(|l| !drop.contains(&(b.pack, l.index)));
            }
            s.blobs.retain(|b| !b.live.is_empty());
            if s.blobs.is_empty() {
                cat.gene_sets.remove(si);
            }
            drop.len() as u64
        }
    };
    let _mark = TailMark::new(path, old_len)?;
    if ar.trailing_bytes > 0 {
        file.set_len(old_len)?;
    }
    cat.params = format!("{} | genes drop {set} {}", cat.params, crate::timestamp::now_iso());
    let result = (|| -> Result<()> {
        use std::io::{Seek, SeekFrom};
        let mut f = file.try_clone()?;
        f.seek(SeekFrom::Start(old_len))?;
        let mut w = BufWriter::new(f);
        commit_catalog(&mut w, old_len, &cat, &ar.stored_catalog()?)?;
        Ok(())
    })();
    if let Err(e) = result {
        let _ = file.set_len(old_len);
        return Err(e.context("dropping genes failed; archive restored to its previous state"));
    }
    Ok(dropped)
}

/// The gene files of genomes as they are decoded (see [`Archive::par_for_each`]): each gene
/// blob is read once, and dropped once the last genome asked for from it is done.
pub struct GeneReader<'a> {
    ar: &'a Archive,
    set: usize,
    located: HashMap<(u32, u32), (usize, u32, u32)>,
    #[allow(clippy::type_complexity)]
    cache: std::sync::Mutex<HashMap<usize, (std::sync::Arc<std::sync::OnceLock<std::result::Result<std::sync::Arc<genes::AnyBlob>, String>>>, usize)>>,
}

impl<'a> GeneReader<'a> {
    /// A reader for the genes of set `set` (an index into the catalogue's gene sets) of the
    /// genomes `ids`. It knows the genes of those genomes' packs only.
    pub fn new(ar: &'a Archive, set: usize, ids: &[u32]) -> Result<GeneReader<'a>> {
        let gs = ar.catalog.gene_sets.get(set).with_context(|| format!("no gene set {set}: the archive has {}", ar.catalog.gene_sets.len()))?;
        let mut packs = vec![false; ar.catalog.packs.len()];
        for &id in ids {
            packs[ar.genome_entry(id)?.pack as usize] = true;
        }
        let located = gs.locate_in(|p| packs.get(p as usize).copied().unwrap_or(false));
        let mut uses: HashMap<usize, usize> = HashMap::new();
        for &id in ids {
            let g = ar.genome_entry(id)?;
            if let Some(&(blob, ..)) = located.get(&(g.pack, g.index)) {
                *uses.entry(blob).or_default() += 1;
            }
        }
        let cache = uses.into_iter().map(|(b, n)| (b, (Default::default(), n))).collect();
        Ok(GeneReader { ar, set, located, cache: std::sync::Mutex::new(cache) })
    }

    /// The gene set: its place in the catalogue.
    pub fn set(&self) -> usize {
        self.set
    }

    /// The profile of the set.
    pub fn profile(&self) -> u8 {
        self.ar.catalog.gene_sets[self.set].profile
    }

    /// Load the genes of `pack`, for [`Each::prepare`]. An error is met again by its genomes.
    pub fn prepare(&self, pack: u32) {
        let blobs = &self.ar.catalog.gene_sets[self.set].blobs;
        let cells: Vec<(usize, _)> = self.cache.lock().unwrap_or_else(|e| e.into_inner()).iter().filter(|(&b, _)| blobs[b].pack == pack).map(|(&b, e)| (b, e.0.clone())).collect();
        for (b, cell) in cells {
            cell.get_or_init(|| self.load(b));
        }
    }

    fn load(&self, blob: usize) -> std::result::Result<Arc<genes::AnyBlob>, String> {
        self.ar.read_gene_blob(&self.ar.catalog.gene_sets[self.set].blobs[blob]).map(Arc::new).map_err(|e| format!("{e:#}"))
    }

    /// The genome has genes in the set.
    pub fn has(&self, g: &GenomeEntry) -> bool {
        self.located.contains_key(&(g.pack, g.index))
    }

    /// The gene files of genome `g`, whose FASTA is `fasta`, or `None` if it has no genes.
    /// With `verify`, all three files are written and checked against the stored checksum
    /// (with `want.caller_gc`, the files are then written again with the caller's gene GC).
    pub fn files(&self, g: &GenomeEntry, fasta: &[u8], want: genes::Want, verify: bool) -> Result<Option<genes::Files>> {
        let Some(&(bi, slot, _)) = self.located.get(&(g.pack, g.index)) else { return Ok(None) };
        let cell = self.cache.lock().unwrap_or_else(|e| e.into_inner()).get(&bi).map(|e| e.0.clone()).context("gene blob not planned")?;
        let blob = cell.get_or_init(|| self.load(bi));
        let result = (|| -> Result<genes::Files> {
            let blob = blob.as_ref().map_err(|e| anyhow::anyhow!("{e}"))?;
            let files = blob.files(slot as usize, fasta, if verify { genes::Want { rna: want.rna, ..genes::Want::ALL } } else { want })?;
            if verify && Some(files.hash()) != blob.entries().get(slot as usize).map(|e| e.2) {
                bail!("the gene files do not match their checksum");
            }
            match verify && want.caller_gc {
                true => blob.files(slot as usize, fasta, want),
                false => Ok(files),
            }
        })()
        .with_context(|| format!("genes of {}", g.accession));
        // the last genome of this blob lets it go
        let mut cache = self.cache.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(e) = cache.get_mut(&bi) {
            e.1 -= 1;
            if e.1 == 0 {
                cache.remove(&bi);
            }
        }
        result.map(Some)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Second review, B27: a stream whose decoding thread stops without finishing ends with an
    /// error, never as if it were complete.
    #[test]
    fn a_stream_that_stops_early_ends_with_an_error() {
        let genome = || Genome { accession: "A".into(), taxonomy: String::new(), fasta: Vec::new() };
        for (complete, want_error) in [(true, false), (false, true)] {
            let (tx, rx) = sync_channel(4);
            tx.send(Ok(genome())).unwrap();
            drop(tx);
            let mut s = GenomeStream { rx, complete: std::sync::Arc::new(AtomicBool::new(complete)), ended: false };
            assert!(matches!(s.next(), Some(Ok(_))));
            match s.next() {
                Some(Err(e)) => assert!(want_error && e.to_string().contains("stopped before its last genome")),
                None => assert!(!want_error),
                Some(Ok(_)) => panic!("one genome was sent"),
            }
            assert!(s.next().is_none(), "nothing after the end");
        }
    }
}
