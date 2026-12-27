//! gCompress: a taxonomy-aware compressed archive for large collections of genome assemblies.
//!
//! An archive is a set of independently decodable *packs* (groups of related genomes)
//! plus a *catalogue* mapping genomes and their taxa to packs. See `docs/DESIGN.md`.
//!
//! # Reading an archive
//!
//! [`archive::Archive`] is the entry point. Genomes are identified by their position in the
//! catalogue (`u32` ids); [`archive::Archive::resolve_accessions`] and
//! [`archive::Archive::ids_in_taxon`] turn accessions and taxa into ids.
//!
//! ```no_run
//! use gcompress::archive::Archive;
//! use std::sync::Arc;
//!
//! # fn main() -> anyhow::Result<()> {
//! let ar = Arc::new(Archive::open("gtdb.gcz".as_ref())?);
//!
//! // one genome: the FASTA file as it was added, byte for byte
//! let fasta: Vec<u8> = ar.genome("GCF_000005845.2")?;
//!
//! // a taxon, streamed: genomes are decoded on the thread pool and arrive in no particular
//! // order; memory stays bounded however slowly they are consumed
//! for genome in ar.stream(ar.ids_in_taxon("g__Escherichia"), false) {
//!     let genome = genome?;
//!     println!("{}\t{}\t{} bytes", genome.accession, genome.taxonomy, genome.fasta.len());
//! }
//!
//! // the same without the channel: a callback run on many threads at once
//! let all: Vec<u32> = (0..ar.catalog.genomes.len() as u32).collect();
//! ar.par_for_each(&all, false, |entry, fasta| {
//!     let _ = (&entry.accession, fasta.len());
//!     Ok(())
//! })?;
//!
//! // contig names and lengths without decoding sequence, and part of a contig
//! let entry = &ar.catalog.genomes[ar.catalog.lookup(&["GCF_000005845.2"])[0].unwrap() as usize];
//! if let Some(contigs) = ar.read_pack_index(entry.pack)?.contigs(entry.index as usize)? {
//!     for c in contigs {
//!         println!("{}\t{}", String::from_utf8_lossy(c.name()), c.len);
//!     }
//! }
//! let region: gcompress::archive::Region = "GCF_000005845.2:NC_000913.3:1001-2000".parse()?;
//! let seq = ar.fetch_regions(&[region]).remove(0)?;
//! assert_eq!(seq.seq.len(), 1000);
//! # Ok(())
//! # }
//! ```
//!
//! The catalogue ([`catalog::Catalog`]) is public: `ar.catalog.genomes` has each genome's
//! accession, taxon, sizes and MD5, and `ar.catalog.taxa` the taxonomy strings.
//!
//! # Writing
//!
//! [`plan::plan_packs`] groups genomes into packs, [`archive::build_archive`] writes an
//! archive, [`archive::append_archive`] adds to one, and [`archive::Archive::copy_to`] writes
//! a selection to a new archive without re-encoding. The command-line tool in `main.rs` is a
//! thin layer over these.
//!
//! The API is not yet stable: it may change between 0.x releases. A Python module built on
//! it is in `python/`. A guide to both is at <https://cmc-aau.github.io/gCompress/library/overview.html>.

// Unsafe code is allowed in marked places only: `hint::prefetch`, the AVX2 dispatch in `md5mb`
// and `order`, the buffer that threads decode into in `gseq::shared`, and SQLite's virtual tables
// and heap limit in `sql` (docs/DESIGN.md §19.8).
#![deny(unsafe_code)]

pub mod archive;
pub mod catalog;
pub mod cleanup;
pub mod dnagz;
pub mod fasta;
pub mod genes;
pub mod gff;
pub mod gseq;
mod hint;
pub mod md5mb;
pub mod order;
pub mod pack;
pub mod plan;
pub mod progress;
mod share;
#[cfg(feature = "sql")]
pub mod sql;
pub mod sysmem;
pub mod table;
pub mod tar;
pub mod timestamp;
pub mod varint;
