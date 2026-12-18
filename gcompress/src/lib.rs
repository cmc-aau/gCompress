//! gCompress: a taxonomy-aware compressed archive for large collections of genome assemblies.
//!
//! An archive is a set of independently decodable *packs* (groups of related genomes)
//! plus a *catalogue* mapping genomes and GTDB taxa to packs. See `docs/DESIGN.md`.
//!
//! Library entry points: [`archive::build_archive`], [`archive::Archive::open`],
//! [`archive::Archive::par_for_each`].

pub mod archive;
pub mod catalog;
pub mod fasta;
pub mod gseq;
pub mod order;
pub mod pack;
pub mod plan;
pub mod tar;
pub mod timestamp;
pub mod varint;
