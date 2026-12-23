//! The catalogue: genome table, taxonomy strings and pack table. Always loaded on open.
//!
//! As stored in an archive (version 3) it is a table of sections followed by the sections,
//! each its own zstd frame: a head, the pack table, and the taxonomy strings and the genome
//! table in chunks. The chunks are decompressed and parsed in parallel, and a genome chunk is
//! laid out by column. Version 4 adds a last section, the directory of the archive's tables
//! of metadata (`crate::table`); an archive without tables is still written as version 3.
//! Version 5 adds, last, the gene set directory (`crate::genes`), after the table directory
//! if there is one; an archive without genes is written as version 3 or 4.
//! Version 6 adds, last, which genomes are representatives (a bit each); an archive
//! that does not say is written as version 3, 4 or 5.
//! Versions 1 and 2 are one zstd frame over a single record stream; they are still read.

use crate::genes::GeneSet;
use crate::table::TableEntry;
use crate::varint::{Reader, Writer};
use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::sync::atomic::{AtomicU64, Ordering};

pub const CATALOG_MAGIC: &[u8; 4] = b"GCZC";
/// Version 1: no reference packs. Version 2 adds each pack's reference pack. Version 3 is the
/// sectioned layout and adds free-form metadata. Version 4 adds the table directory.
pub const CATALOG_VERSION: u8 = 3;
pub const CATALOG_VERSION_TABLES: u8 = 4;
pub const CATALOG_VERSION_GENES: u8 = 5;
pub const CATALOG_VERSION_REPS: u8 = 6;

const SEC_HEAD: u8 = 1;
const SEC_PACKS: u8 = 2;
const SEC_TAXA: u8 = 3;
const SEC_GENOMES: u8 = 4;
const SEC_TABLES: u8 = 5;
const SEC_GENES: u8 = 6;
const SEC_REPS: u8 = 7;
/// Entries per taxonomy and per genome chunk.
const TAXA_CHUNK: usize = 16_384;
const GENOME_CHUNK: usize = 32_768;
/// zstd level of the sections.
const SECTION_LEVEL: i32 = 19;
/// Upper bound on a decompressed section (a chunk is a few megabytes).
const MAX_SECTION_BYTES: u64 = 1 << 31;
/// Upper bound on the decompressed sections of a catalogue together: R232's take 46 MB. A small
/// file can hold very many sections that each expand to gigabytes.
const MAX_CATALOG_BYTES: u64 = 1 << 32;
/// Smallest genome entry in a version 3 chunk: accession length, six numbers, flags, MD5.
const MIN_GENOME_BYTES: usize = 24;

#[derive(Clone, Debug, Default)]
pub struct PackEntry {
    pub offset: u64,
    pub len: u64,
    pub n_genomes: u32,
    /// Sum of decompressed FASTA bytes of the pack's genomes.
    pub raw_bytes: u64,
    pub xxh3: u64,
    /// Pack whose sequence symbols this pack's sequence stream references (decoded first).
    /// A reference pack never has a reference itself.
    pub ref_pack: Option<u32>,
}

#[derive(Clone, Debug, Default)]
pub struct GenomeEntry {
    pub accession: String,
    pub taxon: u32,
    pub pack: u32,
    /// Index of the genome within its pack.
    pub index: u32,
    pub raw_size: u64,
    pub seq_len: u64,
    pub n_records: u32,
    pub md5: [u8; 16],
    pub raw_mode: bool,
    /// A representative genome, as `build` or `append --representatives` was told. When no
    /// genome is one, the archive does not say ([`Catalog::has_representatives`]).
    pub representative: bool,
}

#[derive(Clone, Debug, Default)]
pub struct Catalog {
    /// Version this catalogue was read as (set by [`Catalog::deserialize`]; not used on write).
    pub version: u8,
    pub tool_version: String,
    pub created: String,
    pub params: String,
    /// Free-form key/value pairs given at build or append time (e.g. `release` = `R232`).
    /// Stored from catalogue version 3 on.
    pub meta: Vec<(String, String)>,
    pub taxa: Vec<String>,
    pub packs: Vec<PackEntry>,
    pub genomes: Vec<GenomeEntry>,
    /// Tables of per-genome metadata (catalogue version 4).
    pub tables: Vec<TableEntry>,
    /// Gene sets (catalogue version 5).
    pub gene_sets: Vec<GeneSet>,
    /// The archive says which genomes are representatives, even if none of those in this
    /// catalogue is one.
    pub marks_representatives: bool,
}

/// Compress sections and put the section table in front: the stored form of a catalogue.
/// [`Catalog::to_stored`] is this over [`Catalog::sections`]; it is public so that tests can
/// store sections no writer would produce.
pub fn pack_sections(sections: &[(u8, u64, Vec<u8>)]) -> Result<Vec<u8>> {
    pack_sections_after(sections, &[])
}

/// [`pack_sections`] for a catalogue that follows `previous` (as stored; empty for none): a
/// section that has not changed is copied as it is stored, since decompressing it to compare is
/// some hundred times faster than compressing it.
fn pack_sections_after(sections: &[(u8, u64, Vec<u8>)], previous: &[u8]) -> Result<Vec<u8>> {
    let old = stored_sections(previous).unwrap_or_default();
    let mut nth: HashMap<u8, usize> = HashMap::new();
    let same_place: Vec<Option<&[u8]>> = sections
        .iter()
        .map(|(kind, items, _)| {
            let n = nth.entry(*kind).or_default();
            *n += 1;
            old.iter().filter(|o| o.0 == *kind).nth(*n - 1).filter(|o| o.1 == *items).map(|o| o.2)
        })
        .collect();
    let packed: Vec<Vec<u8>> = sections
        .par_iter()
        .zip(same_place)
        .map(|((_, _, raw), old)| match old {
            Some(z) if unzstd(z).is_ok_and(|o| o == *raw) => Ok(z.to_vec()),
            _ => zstd::bulk::compress(raw, SECTION_LEVEL),
        })
        .collect::<std::io::Result<_>>()?;
    let mut w = Writer::new();
    w.fixed(CATALOG_MAGIC);
    w.u8(if sections.iter().any(|s| s.0 == SEC_REPS) {
        CATALOG_VERSION_REPS
    } else if sections.iter().any(|s| s.0 == SEC_GENES) {
        CATALOG_VERSION_GENES
    } else if sections.iter().any(|s| s.0 == SEC_TABLES) {
        CATALOG_VERSION_TABLES
    } else {
        CATALOG_VERSION
    });
    w.uvar(sections.len() as u64);
    for ((kind, items, _), z) in sections.iter().zip(&packed) {
        w.u8(*kind);
        w.uvar(*items);
        w.uvar(z.len() as u64);
    }
    for z in &packed {
        w.fixed(z);
    }
    Ok(w.buf)
}

/// The sections of a stored catalogue, version 3 or later: kind, entries, stored bytes.
fn stored_sections(data: &[u8]) -> Result<Vec<(u8, u64, &[u8])>> {
    let mut r = Reader::new(data);
    if r.fixed(4)? != CATALOG_MAGIC || !(CATALOG_VERSION..=CATALOG_VERSION_REPS).contains(&r.u8()?) {
        bail!("not a sectioned catalogue");
    }
    let n = r.count(3)?;
    let table: Vec<(u8, u64, u64)> = (0..n).map(|_| Ok((r.u8()?, r.uvar()?, r.uvar()?))).collect::<Result<_>>()?;
    table.into_iter().map(|(kind, items, len)| Ok((kind, items, r.fixed(usize::try_from(len)?)?))).collect()
}

fn bit(bits: &[u8], i: usize) -> bool {
    bits[i / 8] >> (i % 8) & 1 != 0
}

/// The gene set directory, stored as `z` with `items` sets, of a catalogue of `n_packs` packs.
fn read_gene_dir(items: u64, z: &[u8], n_packs: usize) -> Result<Vec<GeneSet>> {
    let raw = unzstd(z)?;
    let mut r = Reader::new(&raw);
    // a set takes 9 bytes at least
    if items == 0 || items > (raw.len() / 9) as u64 {
        bail!("catalogue gene set directory holds fewer entries than it claims");
    }
    let sets = crate::genes::read_sets(&mut r, items)?;
    if !r.is_empty() {
        bail!("trailing bytes in catalogue gene set directory");
    }
    let mut names = std::collections::HashSet::new();
    for s in &sets {
        if !names.insert(s.name.as_str()) {
            bail!("catalogue names gene set {} twice", s.name);
        }
        if let Some(b) = s.blobs.iter().find(|b| b.pack as usize >= n_packs) {
            bail!("gene set {}: a blob of pack {} out of range", s.name, b.pack);
        }
    }
    Ok(sets)
}

/// Decompress one zstd section, refusing one that grows beyond [`MAX_SECTION_BYTES`].
fn unzstd(data: &[u8]) -> Result<Vec<u8>> {
    unzstd_within(data, MAX_SECTION_BYTES, &AtomicU64::new(0))
}

/// Decompress a section, one of several that may take `limit` bytes together and have taken
/// `used` so far. They are counted as they expand, before all of them are in memory.
fn unzstd_within(data: &[u8], limit: u64, used: &AtomicU64) -> Result<Vec<u8>> {
    use std::io::Read;
    let mut out = Vec::new();
    let mut r = zstd::stream::read::Decoder::new(data)?;
    loop {
        let n = r.by_ref().take(1 << 20).read_to_end(&mut out)? as u64;
        if n == 0 {
            return Ok(out);
        }
        if used.fetch_add(n, Ordering::Relaxed) + n > limit || out.len() as u64 > MAX_SECTION_BYTES {
            bail!("the catalogue is too large");
        }
    }
}

impl Catalog {
    /// The catalogue as stored in an archive: version 3, sectioned and compressed.
    pub fn to_stored(&self) -> Result<Vec<u8>> {
        pack_sections(&self.sections())
    }

    /// [`Self::to_stored`] for a change to an archive whose catalogue is stored as `previous`.
    pub fn to_stored_after(&self, previous: &[u8]) -> Result<Vec<u8>> {
        pack_sections_after(&self.sections(), previous)
    }

    /// The sections of the stored catalogue before compression, as (kind, entries, bytes).
    pub fn sections(&self) -> Vec<(u8, u64, Vec<u8>)> {
        let mut sections: Vec<(u8, u64, Vec<u8>)> = Vec::new();
        let mut w = Writer::new();
        w.str(&self.tool_version);
        w.str(&self.created);
        w.str(&self.params);
        w.uvar(self.meta.len() as u64);
        for (k, v) in &self.meta {
            w.str(k);
            w.str(v);
        }
        w.uvar(self.taxa.len() as u64);
        w.uvar(self.packs.len() as u64);
        w.uvar(self.genomes.len() as u64);
        sections.push((SEC_HEAD, 0, w.buf));
        let mut w = Writer::new();
        for p in &self.packs {
            w.uvar(p.offset);
            w.uvar(p.len);
            w.uvar(p.n_genomes as u64);
            w.uvar(p.raw_bytes);
            w.u64le(p.xxh3);
            w.uvar(p.ref_pack.map_or(0, |r| r as u64 + 1));
        }
        sections.push((SEC_PACKS, self.packs.len() as u64, w.buf));
        for chunk in self.taxa.chunks(TAXA_CHUNK) {
            let mut w = Writer::new();
            for t in chunk {
                w.str(t);
            }
            sections.push((SEC_TAXA, chunk.len() as u64, w.buf));
        }
        for chunk in self.genomes.chunks(GENOME_CHUNK) {
            let mut w = Writer::new();
            for g in chunk {
                w.uvar(g.accession.len() as u64);
            }
            for g in chunk {
                w.fixed(g.accession.as_bytes());
            }
            for g in chunk {
                w.uvar(g.taxon as u64);
            }
            for g in chunk {
                w.uvar(g.pack as u64);
            }
            for g in chunk {
                w.uvar(g.index as u64);
            }
            for g in chunk {
                w.uvar(g.raw_size);
            }
            for g in chunk {
                w.uvar(g.seq_len);
            }
            for g in chunk {
                w.uvar(g.n_records as u64);
            }
            for g in chunk {
                w.u8(g.raw_mode as u8);
            }
            for g in chunk {
                w.fixed(&g.md5);
            }
            sections.push((SEC_GENOMES, chunk.len() as u64, w.buf));
        }
        if !self.tables.is_empty() {
            let mut w = Writer::new();
            for t in &self.tables {
                t.write(&mut w);
            }
            sections.push((SEC_TABLES, self.tables.len() as u64, w.buf));
        }
        if !self.gene_sets.is_empty() {
            let mut w = Writer::new();
            crate::genes::write_sets(&self.gene_sets, &mut w);
            sections.push((SEC_GENES, self.gene_sets.len() as u64, w.buf));
        }
        if self.has_representatives() {
            let mut bits = vec![0u8; self.genomes.len().div_ceil(8)];
            for (i, _) in self.genomes.iter().enumerate().filter(|(_, g)| g.representative) {
                bits[i / 8] |= 1 << (i % 8);
            }
            sections.push((SEC_REPS, self.genomes.len() as u64, bits));
        }
        sections
    }

    /// Read a catalogue as stored in an archive, in any version.
    pub fn from_stored(data: &[u8]) -> Result<Catalog> {
        Self::from_stored_with(data, None)
    }

    /// [`Self::from_stored`] keeping only the genomes whose (normalised) accessions are in
    /// `only`, in catalogue order, and the taxa they use (review E7). The other entries are
    /// read but not built: a point lookup in R232 takes a third of the time and memory. Genome
    /// ids are those of this partial table, so such a catalogue is for reading those genomes and
    /// must never be written back. Packs, tables and gene sets are all there.
    pub fn from_stored_only(data: &[u8], only: &std::collections::HashSet<&str>) -> Result<Catalog> {
        Self::from_stored_with(data, Some(only))
    }

    fn from_stored_with(data: &[u8], only: Option<&std::collections::HashSet<&str>>) -> Result<Catalog> {
        if !data.starts_with(CATALOG_MAGIC) {
            // versions 1 and 2: one zstd frame over the record stream
            let mut c = Catalog::deserialize(&unzstd(data).context("decompressing the catalogue")?)?;
            if let Some(only) = only {
                c.keep_only(only);
            }
            return Ok(c);
        }
        let mut r = Reader::new(data);
        r.fixed(4)?;
        let v = r.u8()?;
        if !(CATALOG_VERSION..=CATALOG_VERSION_REPS).contains(&v) {
            bail!("unsupported catalogue version {v}");
        }
        // the section table: kind, items, stored length (3 bytes at least per section)
        let n = r.count(3)?;
        let mut table = Vec::with_capacity(n);
        for _ in 0..n {
            let kind = r.u8()?;
            let items = r.uvar()?;
            let len = r.uvar()?;
            table.push((kind, items, len));
        }
        let mut sections: Vec<(u8, u64, &[u8])> = Vec::with_capacity(n);
        for (kind, items, len) in table {
            if len > r.remaining() as u64 {
                bail!("catalogue section runs past the end");
            }
            sections.push((kind, items, r.fixed(len as usize)?));
        }
        if !r.is_empty() {
            bail!("trailing bytes in catalogue");
        }
        // version 6 ends with the representatives, after what version 3, 4 or 5 has;
        // version 5 ends with the gene set directory, version 4 with the table directory, which
        // version 5 has before its gene sets when there are tables
        let reps_sec = if v == CATALOG_VERSION_REPS {
            match sections.pop() {
                Some((SEC_REPS, items, z)) => Some((items, z)),
                _ => bail!("unexpected catalogue sections"),
            }
        } else {
            None
        };
        let last = |sections: &[(u8, u64, &[u8])], kind: u8| sections.last().is_some_and(|s| s.0 == kind);
        let gene_sec = if v == CATALOG_VERSION_GENES || (v == CATALOG_VERSION_REPS && last(&sections, SEC_GENES)) {
            match sections.pop() {
                Some((SEC_GENES, items, z)) => Some((items, z)),
                _ => bail!("unexpected catalogue sections"),
            }
        } else {
            None
        };
        let table_sec = if v == CATALOG_VERSION_TABLES || (v >= CATALOG_VERSION_GENES && last(&sections, SEC_TABLES)) {
            match sections.pop() {
                Some((SEC_TABLES, items, z)) => Some((items, z)),
                _ => bail!("unexpected catalogue sections"),
            }
        } else {
            None
        };
        let kinds: Vec<u8> = sections.iter().map(|s| s.0).collect();
        let n_taxa_sec = kinds.iter().filter(|&&k| k == SEC_TAXA).count();
        let n_gen_sec = kinds.iter().filter(|&&k| k == SEC_GENOMES).count();
        // head, packs, then the taxonomy chunks, then the genome chunks
        let ordered = kinds.len() == 2 + n_taxa_sec + n_gen_sec
            && kinds.first() == Some(&SEC_HEAD)
            && kinds.get(1) == Some(&SEC_PACKS)
            && kinds[2..2 + n_taxa_sec].iter().all(|&k| k == SEC_TAXA)
            && kinds[2 + n_taxa_sec..].iter().all(|&k| k == SEC_GENOMES);
        if !ordered {
            bail!("unexpected catalogue sections");
        }
        let used = AtomicU64::new(0);
        let raw: Vec<Vec<u8>> = sections.par_iter().map(|(_, _, z)| unzstd_within(z, MAX_CATALOG_BYTES, &used)).collect::<Result<_>>()?;

        let mut r = Reader::new(&raw[0]);
        let mut c = Catalog { version: v, tool_version: r.str()?, created: r.str()?, params: r.str()?, ..Default::default() };
        let n_meta = r.count(2)?;
        for _ in 0..n_meta {
            c.meta.push((r.str()?, r.str()?));
        }
        let (nt, np, ng) = (r.uvar()?, r.uvar()?, r.uvar()?);
        if !r.is_empty() {
            bail!("trailing bytes in catalogue head");
        }
        // every count is checked against the bytes that hold its entries before anything is
        // allocated for it: a taxon takes 1 byte at least, a pack 13, a genome 24
        let items = |from: usize, to: usize, min: usize| -> Result<(Vec<usize>, u64)> {
            let mut starts = Vec::with_capacity(to - from);
            let mut total = 0u64;
            for i in from..to {
                if sections[i].1 > (raw[i].len() / min) as u64 {
                    bail!("catalogue section holds fewer entries than it claims");
                }
                starts.push(total as usize);
                total += sections[i].1;
            }
            Ok((starts, total))
        };
        let (_, packs_total) = items(1, 2, 13)?;
        let (_, taxa_total) = items(2, 2 + n_taxa_sec, 1)?;
        let (genome_starts, genomes_total) = items(2 + n_taxa_sec, sections.len(), MIN_GENOME_BYTES)?;
        if (packs_total, taxa_total, genomes_total) != (np, nt, ng) {
            bail!("catalogue sections do not add up to the counts in its head");
        }

        let mut r = Reader::new(&raw[1]);
        c.packs.reserve(np as usize);
        for _ in 0..np {
            c.packs.push(PackEntry { offset: r.uvar()?, len: r.uvar()?, n_genomes: r.u32()?, raw_bytes: r.uvar()?, xxh3: r.u64le()?, ref_pack: r.u32()?.checked_sub(1) });
        }
        if !r.is_empty() {
            bail!("trailing bytes in catalogue pack table");
        }
        c.check_references()?;

        // The chunks are parsed by a dozen tasks at most. Every string is an allocation, and
        // on a machine with many cores, spreading them over all the threads costs more in the
        // allocator than it saves.
        const TASKS: usize = 12;
        let reps = reps_sec.map(|(items, z)| -> Result<Vec<u8>> {
            let bits = unzstd(z)?;
            // a bit for each genome, none past the last (none is set in a selection from an
            // archive that marks representatives and has none of them)
            let past = ng % 8 != 0 && bits.last().is_some_and(|b| b >> (ng % 8) != 0);
            if items != ng || bits.len() as u64 != ng.div_ceil(8) || past {
                bail!("bad catalogue section of representatives");
            }
            Ok(bits)
        });
        let reps = reps.transpose()?;
        c.marks_representatives = reps.is_some();
        if let Some(only) = only {
            return c.parse_only(only, &raw, &sections, n_taxa_sec, gene_sec, table_sec, reps.as_deref());
        }
        let taxa: Vec<Vec<String>> = (2..2 + n_taxa_sec)
            .into_par_iter()
            .with_min_len(n_taxa_sec.div_ceil(TASKS).max(1))
            .map(|i| {
                let mut r = Reader::new(&raw[i]);
                let v = (0..sections[i].1).map(|_| r.str()).collect::<Result<Vec<String>>>()?;
                if !r.is_empty() {
                    bail!("trailing bytes in catalogue taxonomy");
                }
                Ok(v)
            })
            .collect::<Result<_>>()?;
        c.taxa = taxa.into_iter().flatten().collect();

        // Each chunk fills its own stretch of the genome table. On a large archive, touching
        // the table's memory for the first time on one thread costs more than everything else
        // here, so it is allocated by a parallel collect, which writes each element from the
        // thread that produces it, and then filled in place by the threads that parse it.
        let mut genomes: Vec<GenomeEntry> = (0..ng as usize).into_par_iter().map(|_| GenomeEntry::default()).collect();
        let mut slices: Vec<&mut [GenomeEntry]> = Vec::with_capacity(n_gen_sec);
        let mut rest = &mut genomes[..];
        for k in 0..n_gen_sec {
            let end = genome_starts.get(k + 1).copied().unwrap_or(ng as usize);
            let (head, tail) = rest.split_at_mut(end - genome_starts[k]);
            slices.push(head);
            rest = tail;
        }
        let (n_taxa, n_packs) = (c.taxa.len(), c.packs.len());
        // the gene set directory is read beside the genome table (review E7): it needs only
        // the pack count
        let parse_genes = || match gene_sec {
            Some((items, z)) => read_gene_dir(items, z, n_packs),
            None => Ok(Vec::new()),
        };
        let parse_genomes = || slices.into_par_iter().enumerate().with_min_len(n_gen_sec.div_ceil(TASKS).max(1)).try_for_each(|(k, out)| -> Result<()> {
            let mut r = Reader::new(&raw[2 + n_taxa_sec + k]);
            let n = out.len();
            let lens: Vec<usize> = (0..n).map(|_| r.count(1)).collect::<Result<_>>()?;
            for (g, &len) in out.iter_mut().zip(&lens) {
                g.accession = String::from_utf8(r.fixed(len)?.to_vec())?;
            }
            for g in out.iter_mut() {
                g.taxon = r.u32()?;
            }
            for g in out.iter_mut() {
                g.pack = r.u32()?;
            }
            for g in out.iter_mut() {
                g.index = r.u32()?;
            }
            for g in out.iter_mut() {
                g.raw_size = r.uvar()?;
            }
            for g in out.iter_mut() {
                g.seq_len = r.uvar()?;
            }
            for g in out.iter_mut() {
                g.n_records = r.u32()?;
            }
            let flags = r.fixed(n)?;
            let md5 = r.fixed(16 * n)?;
            if !r.is_empty() {
                bail!("trailing bytes in catalogue genome table");
            }
            for (i, g) in out.iter_mut().enumerate() {
                g.raw_mode = flags[i] != 0;
                g.md5.copy_from_slice(&md5[16 * i..16 * i + 16]);
                if g.taxon as usize >= n_taxa || g.pack as usize >= n_packs {
                    bail!("catalogue entry out of range for {}", g.accession);
                }
            }
            Ok(())
        });
        let (parsed, gene_sets) = rayon::join(parse_genomes, parse_genes);
        parsed?;
        c.gene_sets = gene_sets?;
        if let Some(bits) = &reps {
            genomes.iter_mut().enumerate().for_each(|(i, g)| g.representative = bit(bits, i));
        }
        c.genomes = genomes;
        c.read_tables(table_sec)?;
        Ok(c)
    }

    /// The table directory, if the catalogue has one.
    fn read_tables(&mut self, table_sec: Option<(u64, &[u8])>) -> Result<()> {
        let c = self;
        if let Some((items, z)) = table_sec {
            let raw = unzstd(z)?;
            let mut r = Reader::new(&raw);
            // an entry takes 20 bytes at least
            if items == 0 || items > (raw.len() / 20) as u64 {
                bail!("catalogue table directory holds fewer entries than it claims");
            }
            for _ in 0..items {
                c.tables.push(TableEntry::read(&mut r)?);
            }
            if !r.is_empty() {
                bail!("trailing bytes in catalogue table directory");
            }
            let mut names = std::collections::HashSet::new();
            if let Some(t) = c.tables.iter().find(|t| !names.insert(t.name.as_str())) {
                bail!("catalogue names table {} twice", t.name);
            }
        }
        Ok(())
    }

    /// The rest of [`Self::from_stored_only`], after the head and the packs: the genomes of
    /// `only` and their taxa, then the tables and gene sets.
    #[allow(clippy::too_many_arguments)]
    fn parse_only(
        mut self,
        only: &std::collections::HashSet<&str>,
        raw: &[Vec<u8>],
        sections: &[(u8, u64, &[u8])],
        n_taxa_sec: usize,
        gene_sec: Option<(u64, &[u8])>,
        table_sec: Option<(u64, &[u8])>,
        reps: Option<&[u8]>,
    ) -> Result<Catalog> {
        // the taxa as slices of the sections; only those used become strings
        let mut taxa: Vec<&str> = Vec::new();
        for i in 2..2 + n_taxa_sec {
            let mut r = Reader::new(&raw[i]);
            for _ in 0..sections[i].1 {
                taxa.push(std::str::from_utf8(r.bytes()?)?);
            }
            if !r.is_empty() {
                bail!("trailing bytes in catalogue taxonomy");
            }
        }
        self.marks_representatives = reps.is_some();
        let n_packs = self.packs.len();
        // where each genome chunk starts in the genome table
        let starts: Vec<usize> = sections.iter().scan(0, |at, s| Some(std::mem::replace(at, *at + if s.0 == SEC_GENOMES { s.1 as usize } else { 0 }))).collect();
        let chunks: Vec<Vec<GenomeEntry>> = (2 + n_taxa_sec..sections.len())
            .into_par_iter()
            .map(|i| -> Result<Vec<GenomeEntry>> {
                let mut r = Reader::new(&raw[i]);
                let n = sections[i].1 as usize;
                let lens: Vec<usize> = (0..n).map(|_| r.count(1)).collect::<Result<_>>()?;
                let mut hits: Vec<(usize, GenomeEntry)> = Vec::new();
                for (k, &len) in lens.iter().enumerate() {
                    let a = std::str::from_utf8(r.fixed(len)?)?;
                    if only.contains(a) {
                        hits.push((k, GenomeEntry { accession: a.to_string(), ..Default::default() }));
                    }
                }
                // each column is read through, and kept for the hits
                let mut column = |set: &mut dyn FnMut(&mut GenomeEntry, u64), wide: bool| -> Result<()> {
                    let mut h = hits.iter_mut().peekable();
                    for k in 0..n {
                        let v = if wide { r.uvar()? } else { r.u32()? as u64 };
                        if let Some((_, g)) = h.next_if(|(at, _)| *at == k) {
                            set(g, v);
                        }
                    }
                    Ok(())
                };
                column(&mut |g, v| g.taxon = v as u32, false)?;
                column(&mut |g, v| g.pack = v as u32, false)?;
                column(&mut |g, v| g.index = v as u32, false)?;
                column(&mut |g, v| g.raw_size = v, true)?;
                column(&mut |g, v| g.seq_len = v, true)?;
                column(&mut |g, v| g.n_records = v as u32, false)?;
                let flags = r.fixed(n)?;
                let md5 = r.fixed(16 * n)?;
                if !r.is_empty() {
                    bail!("trailing bytes in catalogue genome table");
                }
                for (k, g) in hits.iter_mut() {
                    g.raw_mode = flags[*k] != 0;
                    g.representative = reps.is_some_and(|bits| bit(bits, starts[i] + *k));
                    g.md5.copy_from_slice(&md5[16 * *k..16 * *k + 16]);
                    if g.taxon as usize >= taxa.len() || g.pack as usize >= n_packs {
                        bail!("catalogue entry out of range for {}", g.accession);
                    }
                }
                Ok(hits.into_iter().map(|(_, g)| g).collect())
            })
            .collect::<Result<_>>()?;
        self.genomes = chunks.into_iter().flatten().collect();
        let mut used = vec![u32::MAX; taxa.len()];
        for g in &mut self.genomes {
            let t = g.taxon as usize;
            if used[t] == u32::MAX {
                used[t] = self.taxa.len() as u32;
                self.taxa.push(taxa[t].to_string());
            }
            g.taxon = used[t];
        }
        self.read_tables(table_sec)?;
        if let Some((items, z)) = gene_sec {
            self.gene_sets = read_gene_dir(items, z, n_packs)?;
        }
        Ok(self)
    }

    /// Keep only the genomes of `only` and the taxa they use (see [`Self::from_stored_only`]).
    fn keep_only(&mut self, only: &std::collections::HashSet<&str>) {
        self.marks_representatives = self.has_representatives();
        self.genomes.retain(|g| only.contains(g.accession.as_str()));
        let mut used = vec![u32::MAX; self.taxa.len()];
        let mut kept = Vec::new();
        for g in &mut self.genomes {
            let t = g.taxon as usize;
            if used[t] == u32::MAX {
                used[t] = kept.len() as u32;
                kept.push(std::mem::take(&mut self.taxa[t]));
            }
            g.taxon = used[t];
        }
        self.taxa = kept;
    }

    /// Whether the archive says which genomes are representatives.
    pub fn has_representatives(&self) -> bool {
        self.marks_representatives || self.genomes.iter().any(|g| g.representative)
    }

    fn check_references(&self) -> Result<()> {
        let np = self.packs.len();
        for (i, p) in self.packs.iter().enumerate() {
            if let Some(rp) = p.ref_pack {
                if rp as usize >= np || rp as usize == i || self.packs[rp as usize].ref_pack.is_some() {
                    bail!("bad reference pack for pack {i}");
                }
            }
        }
        Ok(())
    }

    /// The record stream of catalogue versions 1 and 2 (before compression), as builds before
    /// the sectioned layout wrote it: version 2 when a pack has a reference pack. It does not
    /// hold `meta`. Nothing writes it into archives any more; it is kept so that reading old
    /// archives stays tested.
    pub fn serialize(&self) -> Vec<u8> {
        let mut w = Writer::new();
        let v2 = self.packs.iter().any(|p| p.ref_pack.is_some());
        w.fixed(CATALOG_MAGIC);
        w.u8(if v2 { 2 } else { 1 });
        w.str(&self.tool_version);
        w.str(&self.created);
        w.str(&self.params);
        w.uvar(self.taxa.len() as u64);
        for t in &self.taxa {
            w.str(t);
        }
        w.uvar(self.packs.len() as u64);
        for p in &self.packs {
            w.uvar(p.offset);
            w.uvar(p.len);
            w.uvar(p.n_genomes as u64);
            w.uvar(p.raw_bytes);
            w.u64le(p.xxh3);
            if v2 {
                w.uvar(p.ref_pack.map_or(0, |r| r as u64 + 1));
            }
        }
        w.uvar(self.genomes.len() as u64);
        for g in &self.genomes {
            w.str(&g.accession);
            w.uvar(g.taxon as u64);
            w.uvar(g.pack as u64);
            w.uvar(g.index as u64);
            w.uvar(g.raw_size);
            w.uvar(g.seq_len);
            w.uvar(g.n_records as u64);
            w.fixed(&g.md5);
            w.u8(g.raw_mode as u8);
        }
        w.buf
    }

    pub fn deserialize(data: &[u8]) -> Result<Catalog> {
        let mut r = Reader::new(data);
        if r.fixed(4)? != CATALOG_MAGIC {
            bail!("bad catalogue magic");
        }
        let v = r.u8()?;
        if v == 0 || v > 2 {
            bail!("unsupported catalogue version {v}");
        }
        let mut c = Catalog { version: v, tool_version: r.str()?, created: r.str()?, params: r.str()?, ..Default::default() };
        // counts are checked against the bytes that follow (the smallest taxon, pack and genome
        // entries take 1, 12 and 24 bytes), so a bad count cannot ask for memory
        let nt = r.count(1)?;
        c.taxa = (0..nt).map(|_| r.str()).collect::<Result<_>>()?;
        let np = r.count(12)?;
        c.packs.reserve(np);
        for _ in 0..np {
            c.packs.push(PackEntry {
                offset: r.uvar()?,
                len: r.uvar()?,
                n_genomes: r.u32()?,
                raw_bytes: r.uvar()?,
                xxh3: r.u64le()?,
                ref_pack: if v >= 2 { r.u32()?.checked_sub(1) } else { None },
            });
        }
        c.check_references()?;
        let ng = r.count(24)?;
        c.genomes.reserve(ng);
        for _ in 0..ng {
            c.genomes.push(GenomeEntry {
                accession: r.str()?,
                taxon: r.u32()?,
                pack: r.u32()?,
                index: r.u32()?,
                raw_size: r.uvar()?,
                seq_len: r.uvar()?,
                n_records: r.u32()?,
                md5: r.fixed(16)?.try_into().unwrap(),
                raw_mode: r.u8()? != 0,
                representative: false,
            });
        }
        if !r.is_empty() {
            bail!("trailing bytes in catalogue");
        }
        for g in &c.genomes {
            if g.taxon as usize >= c.taxa.len() || g.pack as usize >= c.packs.len() {
                bail!("catalogue entry out of range for {}", g.accession);
            }
        }
        Ok(c)
    }

    pub fn accession_index(&self) -> HashMap<&str, u32> {
        self.genomes.iter().enumerate().map(|(i, g)| (g.accession.as_str(), i as u32)).collect()
    }

    /// The genome id of each accession, `None` where the archive
    /// does not hold it. One pass over the genome table, which for a handful of accessions is
    /// several times cheaper than building [`Self::accession_index`].
    pub fn lookup(&self, accessions: &[&str]) -> Vec<Option<u32>> {
        let mut found = vec![None; accessions.len()];
        let mut wanted: HashMap<&str, Vec<usize>> = HashMap::with_capacity(accessions.len());
        for (i, a) in accessions.iter().enumerate() {
            wanted.entry(normalize_accession(a)).or_default().push(i);
        }
        if wanted.len() <= 4 {
            for (a, at) in &wanted {
                if let Some(id) = self.genomes.iter().position(|g| g.accession == *a) {
                    at.iter().for_each(|&i| found[i] = Some(id as u32));
                }
            }
            return found;
        }
        for (id, g) in self.genomes.iter().enumerate() {
            if let Some(at) = wanted.get(g.accession.as_str()) {
                at.iter().for_each(|&i| found[i] = Some(id as u32));
            }
        }
        found
    }

    /// Genome ids whose taxonomy matches `query`.
    /// A query containing ';' matches a taxonomy prefix at rank boundaries
    /// (e.g. "d__Bacteria;p__Pseudomonadota"); otherwise it must equal one rank,
    /// e.g. "g__Escherichia" or "s__Escherichia coli".
    pub fn genomes_in_taxon(&self, query: &str) -> Vec<u32> {
        let q = query.trim();
        let hit: Vec<bool> = self.taxa.iter().map(|t| taxon_matches(t, q)).collect();
        self.genomes
            .iter()
            .enumerate()
            .filter(|(_, g)| hit[g.taxon as usize])
            .map(|(i, _)| i as u32)
            .collect()
    }
}

impl Catalog {
    /// Taxa close to `query`, which matched no genome, for a "did you mean" (review U6): the
    /// name in another case or without its rank prefix ("Escherichia coli" for
    /// "s__Escherichia coli"), names that extend it with a suffix as GTDB writes them ("s__Helicobacter
    /// pylori_C" for "s__Helicobacter pylori") or that it extends, and else names a few edits
    /// away. A lineage ("d__Bacteria;p__…") is matched as far as it goes and its first rank
    /// that matches nothing is suggested among the archive's names at that place. At most
    /// `max`, with how many more there are.
    pub fn suggest_taxa(&self, query: &str, max: usize) -> (Vec<String>, usize) {
        let q = query.trim();
        let comps: Vec<&str> = q.split(';').map(str::trim).collect();
        // the names at the first rank of the lineage that matches nothing, under its matched prefix
        let mut prefix = 0;
        while prefix + 1 < comps.len() && self.taxa.iter().any(|t| taxon_matches(t, &comps[..=prefix].join(";"))) {
            prefix += 1;
        }
        let head = comps[..prefix].join(";");
        let names: HashSet<&str> = if comps.len() == 1 {
            self.taxa.iter().flat_map(|t| t.split(';')).collect()
        } else {
            self.taxa.iter().filter(|t| head.is_empty() || taxon_matches(t, &head)).filter_map(|t| t.split(';').nth(prefix)).collect()
        };
        let want = comps[prefix];
        let lower = want.to_lowercase();
        fn bare(n: &str) -> &str {
            n.split_once("__").map_or(n, |(_, b)| b)
        }
        let mut near: Vec<&str> = names
            .iter()
            .copied()
            .filter(|n| {
                let nl = n.to_lowercase();
                // a GTDB suffix: "_A", "_C", "_12345"
                let extends = |long: &str, short: &str| long.strip_prefix(short).and_then(|r| r.strip_prefix('_')).is_some_and(|r| !r.is_empty() && r.chars().all(char::is_alphanumeric));
                nl == lower || bare(&nl) == lower || extends(&nl, &lower) || extends(bare(&nl), &lower) || extends(&lower, &nl)
            })
            .collect();
        near.sort_unstable();
        if near.is_empty() {
            // a few edits away, among names of the same rank when the query gives one
            let rank = want.split_once("__").map(|(r, _)| r);
            let pool = names.iter().copied().filter(|n| rank.is_none_or(|r| n.split_once("__").is_some_and(|(nr, _)| nr == r)));
            let close = crate::table::closest(want, pool);
            near = close.iter().filter_map(|c| names.get(c.as_str()).copied()).collect();
        }
        let more = near.len().saturating_sub(max);
        let full = |n: &str| if head.is_empty() { n.to_string() } else { format!("{head};{n}") };
        (near.into_iter().take(max).map(full).collect(), more)
    }

    /// "No genomes in taxon 'q'", with what it may have meant.
    pub fn taxon_miss(&self, query: &str) -> String {
        let (near, more) = self.suggest_taxa(query, 5);
        format!("no genomes in taxon '{}'{}", query.trim(), did_you_mean(&near, more))
    }

    /// "Accession not in the archive: a", with what each may have meant; `None` past the
    /// first [`MISSES_SHOWN`], which a count stands for.
    pub fn accession_misses(&self, missing: &[String]) -> Vec<String> {
        let shown: Vec<&str> = missing.iter().take(MISSES_SHOWN).map(String::as_str).collect();
        let mut out: Vec<String> = shown.iter().zip(self.suggest_accessions(&shown)).map(|(a, near)| format!("accession not in the archive: {a}{}", did_you_mean(&near, 0))).collect();
        if missing.len() > MISSES_SHOWN {
            out.push(format!("... and {} more accessions not in the archive", crate::progress::commas((missing.len() - MISSES_SHOWN) as u64)));
        }
        out
    }

    /// Accessions of the archive that `acc` (not in it) may have meant: the same assembly with
    /// another version, its GenBank/RefSeq twin (GCA_ for GCF_, or the reverse), or, first, the
    /// accession without a leading `RS_` or `GB_` (which is not removed for it). One list per
    /// accession, built from one pass over the catalogue.
    pub fn suggest_accessions(&self, accs: &[&str]) -> Vec<Vec<String>> {
        // the assembly's number, without its GCA_/GCF_ and its version
        fn number(a: &str) -> Option<&str> {
            // also of an accession written with a source's prefix (RS_GCF_...), which is then
            // suggested without it
            let (_, rest) = without_source_prefix(a).unwrap_or(a.trim()).split_once('_')?;
            Some(rest.split('.').next().unwrap_or(rest))
        }
        let upper: Vec<String> = accs.iter().map(|a| a.trim().to_ascii_uppercase()).collect();
        let mut wanted: HashMap<&str, Vec<usize>> = HashMap::new();
        for (i, a) in upper.iter().enumerate() {
            if let Some(n) = number(a) {
                wanted.entry(n).or_default().push(i);
            }
        }
        let mut bare: HashMap<&str, Vec<usize>> = HashMap::new();
        for (i, a) in accs.iter().enumerate() {
            if let Some(b) = without_source_prefix(a) {
                bare.entry(b).or_default().push(i);
            }
        }
        let mut out = vec![Vec::new(); accs.len()];
        if wanted.is_empty() && bare.is_empty() {
            return out;
        }
        for g in &self.genomes {
            for &i in bare.get(g.accession.as_str()).into_iter().flatten() {
                out[i].retain(|a| *a != g.accession);
                out[i].insert(0, g.accession.clone());
                out[i].truncate(3);
            }
            for &i in number(&g.accession).and_then(|n| wanted.get(n)).into_iter().flatten() {
                if out[i].len() < 3 && !out[i].contains(&g.accession) {
                    out[i].push(g.accession.clone());
                }
            }
        }
        out
    }
}

/// How many accessions not in the archive are named one by one.
pub const MISSES_SHOWN: usize = 10;

/// "; did you mean a, b or c (and N more)?", or nothing.
pub fn did_you_mean(near: &[String], more: usize) -> String {
    let more = if more > 0 { format!(" (and {more} more)") } else { String::new() };
    match near {
        [] => String::new(),
        [one] => format!("; did you mean '{one}'{more}?"),
        [rest @ .., last] => format!("; did you mean {} or '{last}'{more}?", rest.iter().map(|n| format!("'{n}'")).collect::<Vec<_>>().join(", ")),
    }
}

pub fn taxon_matches(taxonomy: &str, query: &str) -> bool {
    if query.contains(';') {
        taxonomy == query || (taxonomy.starts_with(query) && taxonomy.as_bytes().get(query.len()) == Some(&b';'))
    } else {
        taxonomy.split(';').any(|r| r == query)
    }
}

/// Accessions name output files, so they must be safe as a single path component: not empty,
/// not `.` or `..`, and free of path separators, whitespace and control characters.
pub fn check_accession(a: &str) -> anyhow::Result<()> {
    if a.is_empty() || a == "." || a == ".." || a.chars().any(|c| c == '/' || c == '\\' || c.is_whitespace() || c.is_control()) {
        anyhow::bail!("invalid accession {a:?}: it must be usable as a file name (no '/', '\\', spaces or control characters)");
    }
    Ok(())
}

/// Directory for an accession in the layout of the NCBI genomes FTP site:
/// `GCF_000005845.2` gives `GCF/000/005/845`, so no directory holds more than a thousand
/// assemblies (and their versions). `None` for accessions of any other form.
pub fn nested_dir(accession: &str) -> Option<String> {
    let (prefix, rest) = accession.split_once('_')?;
    let digits = rest.split('.').next()?;
    let ok = prefix.len() == 3 && prefix.bytes().all(|b| b.is_ascii_uppercase()) && digits.len() == 9 && digits.bytes().all(|b| b.is_ascii_digit());
    ok.then(|| {
        format!(
            "{prefix}/{}/{}/{}",
            &digits[..3],
            &digits[3..6],
            &digits[6..]
        )
    })
}

/// An accession as archives store it: as it is given, without spaces around it. Nothing else is
/// taken off: the files given to gCompress must name a genome the same way everywhere.
pub fn normalize_accession(a: &str) -> &str {
    a.trim()
}

/// `a` without a leading `RS_` or `GB_`, if it has one. Some sources (GTDB's taxonomy, metadata
/// and tree files) write accessions so. gCompress does not remove the prefix; this is for
/// saying so where an accession is not found and would be without it.
pub fn without_source_prefix(a: &str) -> Option<&str> {
    let a = a.trim();
    a.strip_prefix("RS_").or_else(|| a.strip_prefix("GB_")).filter(|r| !r.is_empty())
}

/// What to tell of `unknown` accessions of which some are `known` without their `RS_` or `GB_`
/// (empty if none is).
pub fn source_prefix_hint<'a>(unknown: impl Iterator<Item = &'a str>, known: &dyn Fn(&str) -> bool) -> String {
    match unknown.filter_map(|a| without_source_prefix(a).filter(|r| known(r)).map(|r| (a.trim(), r))).next() {
        Some((a, r)) => format!(" ({r} is there: prefixes such as that of {a} are not removed, so take them off in the file)"),
        None => String::new(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Sections share one budget, and are stopped as they expand (review 13, B9).
    #[test]
    fn sections_share_a_budget() {
        let z = zstd::bulk::compress(&vec![0u8; 3 << 20], 3).unwrap();
        let used = AtomicU64::new(0);
        assert_eq!(unzstd_within(&z, 7 << 20, &used).unwrap().len(), 3 << 20);
        assert_eq!(unzstd_within(&z, 7 << 20, &used).unwrap().len(), 3 << 20);
        assert!(unzstd_within(&z, 7 << 20, &used).unwrap_err().to_string().contains("too large"));
    }

    #[test]
    fn roundtrip_and_query() {
        let c = Catalog {
            version: 0,
            tool_version: "t".into(),
            created: "now".into(),
            params: "p".into(),
            meta: vec![],
            tables: vec![],
            gene_sets: vec![],
            marks_representatives: false,
            taxa: vec![
                "d__Bacteria;p__P;c__C;o__O;f__F;g__Escherichia;s__Escherichia coli".into(),
                "d__Bacteria;p__P;c__C;o__O;f__F;g__Escherichia_A;s__Escherichia_A sp1".into(),
            ],
            packs: vec![PackEntry { offset: 16, len: 100, n_genomes: 2, raw_bytes: 1000, xxh3: 7, ref_pack: None }],
            genomes: vec![
                GenomeEntry { accession: "GCF_1.1".into(), taxon: 0, pack: 0, index: 0, md5: [1; 16], ..Default::default() },
                GenomeEntry { accession: "GCA_2.1".into(), taxon: 1, pack: 0, index: 1, raw_mode: true, ..Default::default() },
            ],
        };
        let d = Catalog::deserialize(&c.serialize()).unwrap();
        assert_eq!(d.genomes.len(), 2);
        assert_eq!(d.version, 1);
        assert_eq!(d.genomes[1].accession, "GCA_2.1");
        assert!(d.genomes[1].raw_mode);
        assert_eq!(d.packs[0].xxh3, 7);
        assert_eq!(d.genomes_in_taxon("g__Escherichia"), vec![0]);
        assert_eq!(d.genomes_in_taxon("f__F"), vec![0, 1]);
        assert_eq!(d.genomes_in_taxon("d__Bacteria;p__P;c__C;o__O;f__F;g__Escherichia"), vec![0]);
        assert_eq!(d.genomes_in_taxon("d__Bacteria;p__P;c__C;o__O;f__F;g__Esch"), Vec::<u32>::new());
        // review U6: what a miss may have meant
        let near = |q: &str| d.suggest_taxa(q, 5).0;
        assert_eq!(near("Escherichia coli"), ["s__Escherichia coli"]);
        assert_eq!(near("s__escherichia coli"), ["s__Escherichia coli"]);
        assert_eq!(near("g__Escherichia_B"), ["g__Escherichia"]);
        assert_eq!(near("g__Escherichi"), ["g__Escherichia", "g__Escherichia_A"]);
        assert_eq!(near("Escherichia"), ["g__Escherichia", "g__Escherichia_A"]);
        assert_eq!(near("d__Bacteria;p__P;c__C;o__O;f__F;g__Esch"), ["d__Bacteria;p__P;c__C;o__O;f__F;g__Escherichia", "d__Bacteria;p__P;c__C;o__O;f__F;g__Escherichia_A"]);
        assert_eq!(near("d__Bacteria;p__Q"), ["d__Bacteria;p__P"]);
        assert!(near("s__Zzzzqqq").is_empty());
        assert_eq!(d.taxon_miss("g__Escherichi"), "no genomes in taxon 'g__Escherichi'; did you mean 'g__Escherichia' or 'g__Escherichia_A'?");
        assert_eq!(d.suggest_accessions(&["GCF_1", "GCF_1.2", "RS_GCA_1.1", "gca_2.1", "GCF_3.1", "nonsense"]), [vec!["GCF_1.1".to_string()], vec!["GCF_1.1".into()], vec!["GCF_1.1".into()], vec!["GCA_2.1".into()], vec![], vec![]]);
        let many: Vec<String> = (0..25).map(|i| format!("GCF_{i}.9")).collect();
        let lines = d.accession_misses(&many);
        assert_eq!(lines.len(), MISSES_SHOWN + 1);
        assert_eq!(lines[1], "accession not in the archive: GCF_1.9; did you mean 'GCF_1.1'?");
        assert_eq!(lines[MISSES_SHOWN], "... and 15 more accessions not in the archive");
        // accessions are kept as they are given, apart from spaces around them
        assert_eq!(normalize_accession(" RS_GCF_1.1\t"), "RS_GCF_1.1");
        assert_eq!((without_source_prefix("RS_GCF_1.1"), without_source_prefix(" GB_x"), without_source_prefix("GCF_1.1"), without_source_prefix("RS_")), (Some("GCF_1.1"), Some("x"), None, None));
        // the accession without its prefix is suggested first, and said to be there
        assert_eq!(d.suggest_accessions(&["RS_GCA_2.1", "GB_GCF_1.1"]), [vec!["GCA_2.1".to_string()], vec!["GCF_1.1".into()]]);
        assert!(source_prefix_hint(["zzz", "RS_GCA_2.1"].into_iter(), &|a| a == "GCA_2.1").contains("GCA_2.1 is there"));
        assert_eq!(source_prefix_hint(["zzz", "RS_GCA_2.1"].into_iter(), &|_| false), "");
        assert_eq!(nested_dir("GCF_000005845.2").as_deref(), Some("GCF/000/005/845"));
        assert_eq!(nested_dir("GCA_963974225.1").as_deref(), Some("GCA/963/974/225"));
        assert_eq!(nested_dir("GCA_963974225").as_deref(), Some("GCA/963/974/225"));
        for other in ["GCF_1.1", "genome7", "GCF_00000584.2", "gcf_000005845.2", "GCF_0000058459.1", "GCF_00000584x.1", ""] {
            assert_eq!(nested_dir(other), None, "{other}");
        }
        assert_eq!(c.serialize()[4], 1, "no references: version 1");
        let mut c2 = c.clone();
        c2.packs.push(PackEntry { ref_pack: Some(0), ..c.packs[0].clone() });
        let ser = c2.serialize();
        assert_eq!(ser[4], 2);
        let d2 = Catalog::deserialize(&ser).unwrap();
        assert_eq!((d2.packs[0].ref_pack, d2.packs[1].ref_pack), (None, Some(0)));
        c2.packs[0].ref_pack = Some(1); // chains are not allowed
        assert!(Catalog::deserialize(&c2.serialize()).is_err());
        assert!(Catalog::from_stored(&c2.to_stored().unwrap()).is_err());
    }

    /// A catalogue of `n` genomes with every field varied.
    fn sample(n: usize) -> Catalog {
        let taxa: Vec<String> = (0..n / 3 + 1).map(|i| format!("d__Bacteria;p__P{};s__Species number {i}", i % 7)).collect();
        let packs: Vec<PackEntry> =
            (0..n / 50 + 2).map(|i| PackEntry { offset: 16 + 1000 * i as u64, len: 999, n_genomes: 50, raw_bytes: 1 << 33, xxh3: (i as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15), ref_pack: (i % 3 == 2).then(|| i as u32 - 1) }).collect();
        let genomes: Vec<GenomeEntry> = (0..n)
            .map(|i| GenomeEntry {
                accession: if i == 5 { "ü-not-ascii".into() } else { format!("GCF_{:09}.{}", i * 7919 % 1_000_003, i % 3 + 1) },
                taxon: (i / 3) as u32,
                pack: (i / 50) as u32,
                index: (i % 50) as u32,
                raw_size: 1_000_000 + (i as u64) * (1 << 30),
                seq_len: 900_000 + i as u64,
                n_records: (i % 400) as u32,
                md5: std::array::from_fn(|k| (i * 31 + k * 7) as u8),
                raw_mode: i % 11 == 0,
                representative: false,
            })
            .collect();
        Catalog {
            version: 0,
            tool_version: "gcompress 9".into(),
            created: "2026".into(),
            params: "p=1".into(),
            meta: vec![
                ("release".into(), "R232".into()),
                ("note".into(), "a b = c".into()),
            ],
            taxa,
            packs,
            genomes,
            tables: vec![],
            gene_sets: vec![],
            marks_representatives: false,
        }
    }

    #[test]
    fn stored_roundtrip_and_old_versions() {
        // sizes around the chunk boundaries, and an empty catalogue
        for n in [0, 1, 49, GENOME_CHUNK - 1, GENOME_CHUNK, GENOME_CHUNK + 1, 3 * TAXA_CHUNK + 5, 2 * GENOME_CHUNK + 77] {
            let c = sample(n);
            let stored = c.to_stored().unwrap();
            let d = Catalog::from_stored(&stored).unwrap();
            assert_eq!(d.version, 3);
            // with a table, version 4, read back the same
            let mut t = c.clone();
            t.tables.push(crate::table::TableEntry {
                name: "meta".into(),
                offset: 16,
                len: 100,
                xxh3: 5,
                rows: n as u64,
                columns: vec![
                    crate::table::ColumnInfo {
                        name: "accession".into(),
                        ty: crate::table::ColType::Text,
                        nulls: 0,
                    },
                    crate::table::ColumnInfo {
                        name: "x".into(),
                        ty: crate::table::ColType::Boolean(2),
                        nulls: 3,
                    },
                ],
                source: "a.tsv".into(),
                added: "2026".into(),
            });
            let st = t.to_stored().unwrap();
            assert_eq!(st[4], 4);
            let dt = Catalog::from_stored(&st).unwrap();
            assert_eq!((dt.version, &dt.tables), (4, &t.tables));
            assert_eq!(dt.genomes.len(), n);
            assert_eq!(
                format!(
                    "{:?}",
                    (
                        &d.tool_version,
                        &d.created,
                        &d.params,
                        &d.meta,
                        &d.taxa,
                        &d.packs,
                        &d.genomes
                    )
                ),
                format!(
                    "{:?}",
                    (
                        &c.tool_version,
                        &c.created,
                        &c.params,
                        &c.meta,
                        &c.taxa,
                        &c.packs,
                        &c.genomes
                    )
                ),
                "{n} genomes"
            );
            // the layout older builds wrote reads back the same, without the metadata
            let old = Catalog::from_stored(&zstd::bulk::compress(&c.serialize(), 3).unwrap()).unwrap();
            assert_eq!(old.version, if c.packs.iter().any(|p| p.ref_pack.is_some()) { 2 } else { 1 });
            assert!(old.meta.is_empty());
            assert_eq!(format!("{:?}", (&old.taxa, &old.packs, &old.genomes)), format!("{:?}", (&c.taxa, &c.packs, &c.genomes)));
            // cut short anywhere, it is an error
            for cut in [0, 3, 4, 5, 9, stored.len() / 2, stored.len() - 1] {
                assert!(Catalog::from_stored(&stored[..cut.min(stored.len() - 1)]).is_err(), "{n} genomes cut at {cut}");
            }
        }
    }

    /// Review E7: a partial catalogue holds exactly the genomes asked for, in catalogue
    /// order, as the whole one has them, with their taxa; the rest as the whole one has it.
    #[test]
    fn a_partial_catalogue_holds_the_genomes_asked_for() {
        let mut c = sample(2 * GENOME_CHUNK + 77);
        c.gene_sets = vec![GeneSet { name: "g".into(), profile: crate::genes::PROFILE_PRODIGAL, blobs: vec![crate::genes::BlobRef { pack: 3, slots: 2, ..Default::default() }], ..Default::default() }];
        let stored = c.to_stored().unwrap();
        let whole = Catalog::from_stored(&stored).unwrap();
        let picks = [0, 1, 5, GENOME_CHUNK - 1, GENOME_CHUNK, GENOME_CHUNK + 3, 2 * GENOME_CHUNK + 76];
        let mut asked: Vec<&str> = picks.iter().rev().map(|&i| c.genomes[i].accession.as_str()).collect();
        asked.push("GCF_999999999.9");
        let only: std::collections::HashSet<&str> = asked.into_iter().collect();
        let part = Catalog::from_stored_only(&stored, &only).unwrap();
        assert_eq!(part.genomes.len(), picks.len());
        for (g, &i) in part.genomes.iter().zip(&picks) {
            let w = &whole.genomes[i];
            assert_eq!((&g.accession, g.pack, g.index, g.raw_size, g.seq_len, g.n_records, g.md5, g.raw_mode), (&w.accession, w.pack, w.index, w.raw_size, w.seq_len, w.n_records, w.md5, w.raw_mode));
            assert_eq!(part.taxa[g.taxon as usize], whole.taxa[w.taxon as usize]);
        }
        // the taxa of those genomes only, each once
        let mut used: Vec<u32> = part.genomes.iter().map(|g| g.taxon).collect();
        used.dedup();
        assert_eq!(used, (0..part.taxa.len() as u32).collect::<Vec<_>>());
        assert_eq!((part.packs.len(), part.gene_sets.len(), &part.meta, &part.params), (whole.packs.len(), 1, &whole.meta, &whole.params));
        // nothing asked for that is there
        let none: std::collections::HashSet<&str> = ["nope"].into_iter().collect();
        let empty = Catalog::from_stored_only(&stored, &none).unwrap();
        assert!(empty.genomes.is_empty() && empty.taxa.is_empty());
        // the catalogue of versions 1 and 2
        let old = Catalog::from_stored_only(&zstd::bulk::compress(&c.serialize(), 3).unwrap(), &only).unwrap();
        assert_eq!(old.genomes.iter().map(|g| (&g.accession, &old.taxa[g.taxon as usize])).collect::<Vec<_>>(), part.genomes.iter().map(|g| (&g.accession, &part.taxa[g.taxon as usize])).collect::<Vec<_>>());
    }

    #[test]
    fn lookup_matches_the_index() {
        let c = sample(5000);
        let idx = c.accession_index();
        let mut asked: Vec<String> = c.genomes.iter().step_by(97).map(|g| g.accession.clone()).collect();
        asked.push("GCF_missing.1".into());
        asked.push(format!("RS_{}", c.genomes[1234].accession));
        asked.push(c.genomes[97].accession.clone()); // asked for twice
        for n in [0, 1, 2, 4, 5, asked.len()] {
            let q: Vec<&str> = asked[asked.len() - n..].iter().map(|s| s.as_str()).collect();
            let expect: Vec<Option<u32>> = q.iter().map(|a| idx.get(normalize_accession(a)).copied()).collect();
            assert_eq!(c.lookup(&q), expect, "{n} accessions");
        }
    }

    /// Third review, U17: the representatives are read back with every other section beside
    /// them, whole or for a few accessions, and a bad section is refused.
    #[test]
    fn representatives_are_stored() {
        for n in [1, 8, 9, GENOME_CHUNK + 13] {
            let mut c = sample(n);
            let plain = c.to_stored().unwrap();
            assert!(!Catalog::from_stored(&plain).unwrap().has_representatives());
            for i in (0..n).step_by(3) {
                c.genomes[i].representative = true;
            }
            let stored = c.to_stored().unwrap();
            assert_eq!(stored[4], CATALOG_VERSION_REPS);
            let d = Catalog::from_stored(&stored).unwrap();
            assert!(d.genomes.iter().zip(&c.genomes).all(|(a, b)| a.representative == b.representative && a.accession == b.accession));
            let some: std::collections::HashSet<&str> = [0, n / 2, n - 1].iter().map(|&i| c.genomes[i].accession.as_str()).collect();
            let few = Catalog::from_stored_only(&stored, &some).unwrap();
            assert_eq!(few.genomes.len(), some.len());
            for g in &few.genomes {
                assert_eq!(g.representative, c.genomes.iter().find(|x| x.accession == g.accession).unwrap().representative, "{}", g.accession);
            }
            let good = c.sections();
            type Section = (u8, u64, Vec<u8>);
            let with = |f: &dyn Fn(&mut Section)| {
                let mut s = good.clone();
                f(s.last_mut().unwrap());
                Catalog::from_stored(&pack_sections(&s).unwrap())
            };
            assert!(with(&|_| ()).is_ok());
            assert!(with(&|s| s.2.push(0)).is_err() && with(&|s| s.1 += 1).is_err());
            // none of the genomes is one, and the archive says so
            let none = with(&|s| s.2.fill(0)).unwrap();
            assert!(none.has_representatives() && none.genomes.iter().all(|g| !g.representative));
            assert!(Catalog::from_stored(&none.to_stored().unwrap()).unwrap().has_representatives());
            assert!(with(&|s| { s.2.pop(); }).is_err());
            if n % 8 != 0 {
                assert!(with(&|s| *s.2.last_mut().unwrap() |= 0x80).is_err(), "a bit past the last genome");
            }
        }
    }
}
