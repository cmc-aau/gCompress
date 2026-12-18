//! The catalogue: genome table, taxonomy strings and pack table. Always loaded on open.

use crate::varint::{Reader, Writer};
use anyhow::{bail, Result};
use std::collections::HashMap;

pub const CATALOG_MAGIC: &[u8; 4] = b"GCZC";
/// Version 1: no reference packs. Version 2 adds each pack's reference pack; it is written only
/// when some pack has one, so archives without references stay readable by older builds.
pub const CATALOG_VERSION: u8 = 2;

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
}

#[derive(Clone, Debug, Default)]
pub struct Catalog {
    /// Version this catalogue was read as (set by [`Catalog::deserialize`]; not used on write).
    pub version: u8,
    pub tool_version: String,
    pub created: String,
    pub params: String,
    pub taxa: Vec<String>,
    pub packs: Vec<PackEntry>,
    pub genomes: Vec<GenomeEntry>,
}

impl Catalog {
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
        if v == 0 || v > CATALOG_VERSION {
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
        for (i, p) in c.packs.iter().enumerate() {
            if let Some(rp) = p.ref_pack {
                if rp as usize >= np || rp as usize == i || c.packs[rp as usize].ref_pack.is_some() {
                    bail!("bad reference pack for pack {i}");
                }
            }
        }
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

pub fn taxon_matches(taxonomy: &str, query: &str) -> bool {
    if query.contains(';') {
        taxonomy == query || (taxonomy.starts_with(query) && taxonomy.as_bytes().get(query.len()) == Some(&b';'))
    } else {
        taxonomy.split(';').any(|r| r == query)
    }
}

/// Strip GTDB's "RS_"/"GB_" prefixes from an accession.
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
    ok.then(|| format!("{prefix}/{}/{}/{}", &digits[..3], &digits[3..6], &digits[6..]))
}

pub fn normalize_accession(a: &str) -> &str {
    let a = a.trim();
    if a.len() > 3 && (a.starts_with("RS_") || a.starts_with("GB_")) {
        &a[3..]
    } else {
        a
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip_and_query() {
        let c = Catalog {
            version: 0,
            tool_version: "t".into(),
            created: "now".into(),
            params: "p".into(),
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
        assert_eq!(normalize_accession("RS_GCF_1.1"), "GCF_1.1");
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
    }
}
