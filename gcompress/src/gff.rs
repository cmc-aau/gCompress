//! The generic gene profile (docs/GENES.md §5.5): any GFF3 file, stored line by line in
//! columns so that it comes back exactly, and NCBI's gene and protein FASTA (PGAP's
//! `cds_from_genomic` and `translated_cds`) rebuilt from its CDS lines and the genome.
//!
//! A gene blob of this profile:
//!
//! ```text
//! "GCZG" | u8 version 6 | u8 profile | uvar genomes
//! per genome: uvar index in its pack | uvar contigs | uvar lines | uvar genes | u64le xxh3
//! uvar columns; per column: name | uvar raw length | uvar stored length
//! the columns, one zstd frame each
//! ```
//!
//! Each line of a GFF is either a feature (nine columns on one of the genome's sequences) or
//! another line (comments, directives), kept as text. A feature is stored as its contig, a
//! *shape* (source, type, strand, phase and the attribute keys, as one dictionary entry), its
//! coordinates, its score, and one value per attribute, in a column of its own key.
//!
//! Most of a line is said by the lines before it ([`Relations`]). Its coordinates are stored as
//! what they differ from its parent's: an exon follows the exon before it, and the parts of a
//! CDS lie in the exons. A value names the line's locus tag, its coordinates, or the accession
//! of its transcript or protein by a marker byte; new accessions are steps from the last; and a
//! value formed as on the last line of its kind is one byte. Versions 2 and 4 have only steps
//! from the line before, and markers for the locus tag, `seqid:start..end` and equal values.
//!
//! The FASTA files are rebuilt by rule. When the genes table gives the caller's own files,
//! each record that a rule does not rebuild exactly gets a correction (the bytes between the
//! common prefix and suffix), so those files come back exactly too.

use crate::genes::{self, Files, Want};
use crate::varint::{Reader, Writer};
use anyhow::{bail, Context, Result};
use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::Read;

pub const BLOB_VERSION: u8 = 2;
/// Blobs with a FASTA form per genome, the `##FASTA` section and a stored record order.
pub const BLOB_VERSION_FORMS: u8 = 4;
/// Blobs whose lines are stored by what they say of each other ([`Relations`]), and whose genomes
/// may have [`STYLE_EXT`]. The version written; the two above are read.
pub const BLOB_VERSION_RELATIONS: u8 = 6;
/// Profile of a gene set: NCBI's GFF (PGAP, RefSeq and GenBank annotation) and its
/// `cds_from_genomic` and `translated_cds` FASTA files.
pub const PROFILE_NCBI: u8 = 2;
/// Profile of a gene set: any GFF3, with the gene and protein FASTA in the form of the caller
/// that wrote it (see `FORM_*`).
pub const PROFILE_GFF: u8 = 3;

/// The generic profiles.
pub fn is_generic(profile: u8) -> bool {
    profile == PROFILE_NCBI || profile == PROFILE_GFF
}

/// FASTA forms. NCBI's `cds_from_genomic` and `translated_cds` files.
pub const FORM_NCBI: u8 = 0;
/// `>locus_tag product` (Bakta, Prokka); the gene FASTA also holds the features whose types
/// [`GffGenome::ffn_types`] lists.
pub const FORM_LOCUS: u8 = 1;
/// `>ID` (FragGeneScan).
pub const FORM_ID: u8 = 2;
/// Prodigal's headers, `>seqid_n # start # end # strand # attributes`, for callers that write
/// no FASTA of their own.
pub const FORM_PRODIGAL: u8 = 3;
const FORMS: u8 = 4;

/// Marker bytes in attribute values: the line's locus tag; a `locus_tag` that is the previous
/// one plus one; a `locus_tag` equal to the previous one; the line's `seqid:start..end`;
/// [`M_REF`], [`M_LAST`] and [`M_GO`].
const M_LOCUS: u8 = 1;
const M_NEXT: u8 = 2;
const M_SAME: u8 = 3;
const M_COORDS: u8 = 4;
/// A value equal to an earlier value of the same line, whose position follows in one byte, plus
/// [`REF_BASE`] so that it is never a newline.
const M_REF: u8 = 5;
const REF_BASE: u8 = 0x20;
/// A value equal to the last value of its key, on an earlier line.
const M_LAST: u8 = 6;
/// An `Ontology_term` that lists the GO IDs of the line's `go_process`, `go_function` and
/// `go_component`, in that order, as NCBI writes it.
const M_GO: u8 = 7;

/// The `Ontology_term` NCBI writes for a line's `go_*` attributes.
fn ontology_term(f: &Feature) -> Option<String> {
    let mut ids = Vec::new();
    for key in ["go_process", "go_function", "go_component"] {
        if let Some(v) = f.attr(key) {
            for item in v.split(',') {
                ids.push(format!("GO:{}", item.split('|').nth(1)?));
            }
        }
    }
    (!ids.is_empty()).then(|| ids.join(","))
}

/// Default line width of NCBI's FASTA files: PGAP's own, and those NCBI publishes.
const NCBI_WIDTH: u8 = 70;
const SITE_WIDTH: u8 = 80;

/// One sequence of a genome, as NCBI's tools read it: its name (the header up to the first
/// space) and its letters, in upper case.
#[derive(Clone, Debug, Default)]
pub struct RawContig {
    pub name: Vec<u8>,
    pub seq: Vec<u8>,
    /// The whole header line, without `>`.
    pub header: Vec<u8>,
}

/// The contigs of a FASTA file: letters only, in upper case, IUPAC codes kept.
pub fn raw_contigs(fasta: &[u8]) -> Vec<RawContig> {
    let mut out: Vec<RawContig> = Vec::new();
    for line in fasta.split(|&b| b == b'\n') {
        if let Some(h) = line.strip_prefix(b">") {
            let h = h.strip_suffix(b"\r").unwrap_or(h);
            let end = h.iter().position(|&b| b == b' ' || b == b'\t').unwrap_or(h.len());
            out.push(RawContig { name: h[..end].to_vec(), seq: Vec::with_capacity(genes::record_room(fasta, h)), header: h.to_vec() });
        } else if let Some(c) = out.last_mut() {
            c.seq.extend(line.iter().filter(|b| b.is_ascii_alphabetic()).map(|b| b.to_ascii_uppercase()));
        }
    }
    out
}

/// One feature line.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Feature {
    pub contig: u32,
    pub source: String,
    pub ftype: String,
    pub start: u64,
    pub end: u64,
    pub score: String,
    pub strand: u8,
    pub phase: u8,
    /// The attribute column with values left out: `;`-separated pieces, where a piece with
    /// `=` takes the next value.
    pub layout: String,
    pub values: Vec<String>,
}

impl Feature {
    /// The keys of the values, in order.
    fn keys(&self) -> impl Iterator<Item = &str> {
        layout_keys(&self.layout)
    }

    /// The first value of attribute `key`, as written (percent-encoded).
    pub fn attr(&self, key: &str) -> Option<&str> {
        self.keys().position(|k| k == key).map(|i| self.values[i].as_str())
    }

    fn attrs_text(&self) -> String {
        let mut out = String::with_capacity(self.layout.len() + self.values.iter().map(|v| v.len()).sum::<usize>());
        let mut vals = self.values.iter();
        for (i, piece) in self.layout.split(';').enumerate() {
            if i > 0 {
                out.push(';');
            }
            out.push_str(piece);
            if piece.contains('=') {
                out.push_str(vals.next().map(|s| s.as_str()).unwrap_or(""));
            }
        }
        out
    }
}

fn layout_keys(layout: &str) -> impl Iterator<Item = &str> {
    layout.split(';').filter_map(|p| p.strip_suffix('='))
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Line {
    Feature(Feature),
    Other(String),
}

/// A correction to a rebuilt FASTA record: `kind` 0 and 1 are the header and sequence of the
/// gene FASTA, 2 and 3 of the protein FASTA, 4 and 5 of the transcript FASTA. The record keeps its first `pre` and last `suf`
/// bytes, with `mid` between them.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Fix {
    pub record: u32,
    pub kind: u8,
    pub pre: u32,
    pub suf: u32,
    pub mid: Vec<u8>,
}

/// The stored genes of one genome in the generic profile.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct GffGenome {
    pub lines: Vec<Line>,
    pub final_newline: bool,
    /// Translation table of CDS lines that state none (0: none given).
    pub table: u32,
    /// Line widths of the gene and protein FASTA (0: one line per record).
    pub widths: [u8; 2],
    pub fixes: Vec<Fix>,
    /// The translation table used to predict the ends of genes (never for output).
    pub ptable: u32,
    /// For each feature, how its end is stored: 0 as a length; else from the genome, as
    /// candidate k - 1 (see [`end_candidates`]).
    pub ends: Vec<u32>,
    /// Header habits of the FASTA files (`STYLE_*` bits), chosen to fit the files given.
    pub style: u8,
    /// The FASTA form (`FORM_*`).
    pub form: u8,
    /// [`FORM_LOCUS`]: the types of features other than CDS in the gene FASTA, comma-separated.
    pub ffn_types: String,
    /// Line width of the GFF's `##FASTA` section, which is the genome (0: no section).
    pub trailer: u8,
    /// How the `##FASTA` section writes the genome: bit 0, headers are whole header lines, not
    /// names ([`TRAILER_FULL`]); bit 1, IUPAC codes other than N are written as N
    /// ([`TRAILER_N`], Prokka); bit 2, each sequence is on one line, however long
    /// ([`TRAILER_UNWRAPPED`]; `trailer` is then 1); bit 3, the last line has no newline
    /// ([`TRAILER_NO_NEWLINE`]).
    pub trailer_how: u8,
    /// The order of the gene, protein and transcript FASTA records when it is not the rule's:
    /// output record i is rule record `order[k][i]` (empty: the rule's order; for the proteins of
    /// [`STYLE_SITE`], the genes' order). Transcripts may be left out.
    pub order: [Vec<u32>; 3],
    /// With [`STYLE_EXT`]: the form of the transcript FASTA (`FORM_*`), and `RNA_*` flags.
    pub rna_form: u8,
    /// With [`STYLE_EXT`]: the line width of the transcript FASTA (0: one line per record).
    pub rna_width: u8,
    /// Whether most sequences of the gene or the protein FASTA given have little in common with
    /// the genes': the files of another genome, probably. Set by the parser, not stored.
    pub foreign_fasta: bool,
}

/// A pseudo CDS without a protein_id has an empty key in its record ID (GenBank), not its
/// locus tag (RefSeq and PGAP).
pub const STYLE_EMPTY_KEY: u8 = 1;
/// Partial pseudo CDS state `[partial=5']`, `[partial=3']` or `[partial=5',3']` (NCBI's files).
pub const STYLE_PARTIAL: u8 = 2;
/// Records state the CDS's own cross-references as `[db_xref=...]` (NCBI's files).
pub const STYLE_DB_XREF: u8 = 4;
const STYLES: u8 = 8;
/// Column 8 is the reading frame, not the phase, except on a CDS with a `start_range`
/// (FragGeneScan): the CDS is read from its first base.
pub const STYLE_FRAME: u8 = 8;
/// The headers and order of the files NCBI publishes (see [`site_header`]), which differ from
/// PGAP's own output; with [`FORM_NCBI`].
pub const STYLE_SITE: u8 = 16;
/// The genome's record has a transcript FASTA form, and its checksum is of the transcripts too.
pub const STYLE_EXT: u8 = 128;

/// Flags of [`GffGenome::rna_form`], for NCBI's form: a transcript without a `transcript_id` has
/// only a number in its name, not its locus tag.
pub const RNA_NO_LOCUS: u8 = 16;
/// The file holds mRNAs that NCBI usually leaves out: those that state no `transcript_id`, no
/// product and not that they are partial.
pub const RNA_ALL: u8 = 32;
const RNA_FORM: u8 = 15;

/// Longest stretch scanned for the start codons of a minus-strand gene.
const MAX_SCAN: usize = 200_000;

fn minus_codon(seq: &[u8], i: usize) -> [u8; 3] {
    [complement(seq[i + 2]), complement(seq[i + 1]), complement(seq[i])]
}

/// Features whose end is predicted.
fn predictable(f: &Feature) -> bool {
    matches!(f.ftype.as_str(), "gene" | "CDS" | "pseudogene") && (f.strand == b'+' || f.strand == b'-')
}

/// The possible right ends of a gene whose left end is `start`. On the plus strand: the ends of
/// the first 16 in-frame stop codons. On the minus strand, where the left end must be a stop
/// codon: the ends of the in-frame start codons after it, up to the next stop, nearest last
/// counted from the far end.
fn end_candidates(seq: &[u8], start: u64, minus: bool, code: &[u8; 64], table: u32) -> Vec<u64> {
    let mut out = Vec::new();
    let s = start as usize - 1;
    if !minus {
        let mut i = s;
        while i + 3 <= seq.len() && out.len() < 16 {
            if amino(code, [seq[i], seq[i + 1], seq[i + 2]]) == b'*' {
                out.push(i as u64 + 3);
            }
            i += 3;
        }
        return out;
    }
    if s + 3 > seq.len() || amino(code, minus_codon(seq, s)) != b'*' {
        return out;
    }
    let starts = start_codons(table);
    let mut i = s + 3;
    while i + 3 <= seq.len() && i - s <= MAX_SCAN {
        let c = minus_codon(seq, i);
        if amino(code, c) == b'*' {
            break;
        }
        if starts.iter().any(|x| **x == c) {
            out.push(i as u64 + 3);
        }
        i += 3;
    }
    out.reverse();
    out
}

/// How the end of feature `f` is stored (see [`GffGenome::ends`]).
fn end_code(seq: &[u8], f: &Feature, table: u32) -> u32 {
    let Some(code) = genes::stop_code(table) else { return 0 };
    if !predictable(f) || f.start > f.end || f.end > seq.len() as u64 {
        return 0;
    }
    let c = end_candidates(seq, f.start, f.strand == b'-', code, table);
    c.iter().position(|&e| e == f.end).map_or(0, |i| i as u32 + 1)
}

/// The end codes of a genome's features: 0 for those that go by their parent's end.
fn end_codes(g: &GffGenome, contigs: &[RawContig]) -> Vec<u32> {
    let mut rel = Relations::new();
    g.features()
        .map(|f| {
            rel.enter(f.contig as i64);
            let place = Place { ty: 0, role: role(&f.ftype), parent: rel.parent(f.attr("Parent")), strand: f.strand, goes_on: false };
            rel.add(&place, f);
            match place.parent {
                Some(_) => 0,
                None => end_code(&contigs[f.contig as usize].seq, f, g.ptable),
            }
        })
        .collect()
}

fn end_from_code(seq: &[u8], start: u64, minus: bool, k: u32, table: u32) -> Result<u64> {
    let code = genes::stop_code(table).context("corrupt gene blob: prediction table")?;
    if start == 0 || start > seq.len() as u64 {
        bail!("corrupt gene blob: feature outside its contig");
    }
    end_candidates(seq, start, minus, code, table).get(k as usize - 1).copied().context("corrupt gene blob: end index")
}

fn parse_coord(s: &str) -> Option<u64> {
    s.parse::<u64>().ok().filter(|v| v.to_string() == s)
}

/// Decode GFF3 percent-escapes (`%2C` to `,`).
pub fn unescape(s: &str) -> String {
    if !s.contains('%') {
        return s.to_string();
    }
    let b = s.as_bytes();
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'%' && i + 2 < b.len() {
            if let Some(v) = s.get(i + 1..i + 3).and_then(|h| u8::from_str_radix(h, 16).ok()) {
                out.push(v);
                i += 3;
                continue;
            }
        }
        out.push(b[i]);
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

/// The IUPAC complement of a base.
fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' | b'U' => b'A',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        x @ (b'S' | b'W' | b'N') => x,
        _ => b'N',
    }
}

/// The bases an IUPAC code stands for.
fn expand(b: u8) -> &'static [u8] {
    match b {
        b'A' => b"A",
        b'C' => b"C",
        b'G' => b"G",
        b'T' | b'U' => b"T",
        b'R' => b"AG",
        b'Y' => b"CT",
        b'S' => b"CG",
        b'W' => b"AT",
        b'K' => b"GT",
        b'M' => b"AC",
        b'B' => b"CGT",
        b'D' => b"AGT",
        b'H' => b"ACT",
        b'V' => b"ACG",
        _ => b"ACGT",
    }
}

fn idx(b: u8) -> usize {
    match b {
        b'T' => 0,
        b'C' => 1,
        b'A' => 2,
        _ => 3,
    }
}

/// The amino acid of a codon, as NCBI translates it: an ambiguous codon gives the amino acid
/// all its readings share, or `X`.
fn amino(code: &[u8; 64], c: [u8; 3]) -> u8 {
    if let Some(&aa) = code.get(genes::codon_index(c[0], c[1], c[2])) {
        return aa;
    }
    let mut aa = 0u8;
    for &a in expand(c[0]) {
        for &b in expand(c[1]) {
            for &d in expand(c[2]) {
                let x = code[idx(a) * 16 + idx(b) * 4 + idx(d)];
                if aa == 0 {
                    aa = x;
                } else if aa != x {
                    return b'X';
                }
            }
        }
    }
    aa
}

/// [`amino`] as in the files NCBI publishes: an ambiguous codon with two readings may also be B
/// (Asp or Asn), Z (Glu or Gln) or J (Leu or Ile).
fn site_amino(code: &[u8; 64], c: [u8; 3]) -> u8 {
    let aa = amino(code, c);
    if aa != b'X' {
        return aa;
    }
    let mut seen = 0u32;
    for &a in expand(c[0]) {
        for &b in expand(c[1]) {
            for &d in expand(c[2]) {
                seen |= 1 << (code[idx(a) * 16 + idx(b) * 4 + idx(d)] & 31);
            }
        }
    }
    let of = |x: u8, y: u8| 1u32 << (x & 31) | 1 << (y & 31);
    match seen {
        s if s == of(b'D', b'N') => b'B',
        s if s == of(b'E', b'Q') => b'Z',
        s if s == of(b'I', b'L') => b'J',
        _ => b'X',
    }
}

/// NCBI's start codons of each genetic code.
fn start_codons(table: u32) -> &'static [&'static [u8; 3]] {
    match table {
        1 => &[b"ATG", b"CTG", b"TTG"],
        2 => &[b"ATA", b"ATC", b"ATG", b"ATT", b"GTG"],
        3 => &[b"ATA", b"ATG", b"GTG"],
        4 => &[b"ATA", b"ATC", b"ATG", b"ATT", b"CTG", b"GTG", b"TTA", b"TTG"],
        5 => &[b"ATA", b"ATC", b"ATG", b"ATT", b"GTG", b"TTG"],
        9 | 21 => &[b"ATG", b"GTG"],
        11 => &[b"ATA", b"ATC", b"ATG", b"ATT", b"CTG", b"GTG", b"TTG"],
        12 => &[b"ATG", b"CTG"],
        13 => &[b"ATA", b"ATG", b"GTG", b"TTG"],
        23 => &[b"ATG", b"ATT", b"GTG"],
        24 | 33 => &[b"ATG", b"CTG", b"GTG", b"TTG"],
        25 => &[b"ATG", b"GTG", b"TTG"],
        26 => &[b"ATG", b"CTG"],
        32 => &[b"ATA", b"ATC", b"ATG", b"ATT", b"CTG", b"GTG", b"TTG"],
        _ => &[b"ATG"],
    }
}

/// One letter for an amino acid of `transl_except`.
fn aa_letter(name: &str) -> u8 {
    match name {
        "Sec" => b'U',
        "Pyl" => b'O',
        "TERM" | "Ter" => b'*',
        "Ala" => b'A',
        "Arg" => b'R',
        "Asn" => b'N',
        "Asp" => b'D',
        "Cys" => b'C',
        "Gln" => b'Q',
        "Glu" => b'E',
        "Gly" => b'G',
        "His" => b'H',
        "Ile" => b'I',
        "Leu" => b'L',
        "Lys" => b'K',
        "Met" => b'M',
        "Phe" => b'F',
        "Pro" => b'P',
        "Ser" => b'S',
        "Thr" => b'T',
        "Trp" => b'W',
        "Tyr" => b'Y',
        "Val" => b'V',
        _ => b'X',
    }
}

/// The `(pos:...,aa:...)` items of a decoded `transl_except` value: the genome positions of the
/// codon (first and last base) and the amino acid, with the text around each.
fn transl_excepts(v: &str) -> Vec<(u64, u64, String)> {
    let mut out = Vec::new();
    let mut rest = v;
    while let Some(i) = rest.find("(pos:") {
        rest = &rest[i + 5..];
        let Some(close) = rest.find(",aa:") else { break };
        let pos = rest[..close].trim_start_matches("complement(").trim_end_matches(')');
        let after = &rest[close + 4..];
        let aa_end = after.find(')').unwrap_or(after.len());
        if let Some((a, b)) = pos.split_once("..") {
            if let (Ok(a), Ok(b)) = (a.parse(), b.parse()) {
                out.push((a, b, after[..aa_end].to_string()));
            }
        } else if let Ok(a) = pos.parse::<u64>() {
            out.push((a, a, after[..aa_end].to_string()));
        }
        rest = &after[aa_end..];
    }
    out
}

/// A CDS as the FASTA files have it: the CDS lines with one `ID`.
#[derive(Clone, Debug)]
pub struct CdsRecord {
    /// Feature indices into the genome's features, in file order.
    pub parts: Vec<usize>,
    pub contig: u32,
    pub minus: bool,
    /// The parts' intervals, ascending.
    pub iv: Vec<(u64, u64)>,
    /// Phase of the part holding the 5' end.
    pub phase5: u64,
    pub lo_partial: bool,
    pub hi_partial: bool,
    pub pseudo: bool,
}

impl CdsRecord {
    fn five_partial(&self) -> bool {
        if self.minus {
            self.hi_partial
        } else {
            self.lo_partial
        }
    }

    fn three_partial(&self) -> bool {
        if self.minus {
            self.lo_partial
        } else {
            self.hi_partial
        }
    }

    /// Bases from the 5' end before genome position `pos`, along the CDS.
    fn offset_of(&self, lo: u64, hi: u64) -> Option<u64> {
        let mut acc = 0;
        if !self.minus {
            for &(s, e) in &self.iv {
                if s <= lo && lo <= e {
                    return Some(acc + lo - s);
                }
                acc += e - s + 1;
            }
        } else {
            for &(s, e) in self.iv.iter().rev() {
                if s <= hi && hi <= e {
                    return Some(acc + e - hi);
                }
                acc += e - s + 1;
            }
        }
        None
    }
}

/// The CDS records of a genome's features, in order of their first line. With `frame`, column
/// 8 is not the phase (see [`STYLE_FRAME`]).
pub fn cds_records(feats: &[&Feature], frame: bool) -> Vec<CdsRecord> {
    let mut by_id: HashMap<&str, usize> = HashMap::new();
    let mut out: Vec<CdsRecord> = Vec::new();
    for (i, f) in feats.iter().enumerate() {
        if f.ftype != "CDS" {
            continue;
        }
        let rec = match f.attr("ID") {
            Some(id) => match by_id.get(id) {
                Some(&r) => Some(r),
                None => {
                    by_id.insert(id, out.len());
                    None
                }
            },
            None => None,
        };
        match rec {
            Some(r) => out[r].parts.push(i),
            None => out.push(CdsRecord { parts: vec![i], contig: f.contig, minus: f.strand == b'-', iv: Vec::new(), phase5: 0, lo_partial: false, hi_partial: false, pseudo: false }),
        }
    }
    for r in out.iter_mut() {
        let ps: Vec<&Feature> = r.parts.iter().map(|&i| feats[i]).collect();
        r.iv = ps.iter().map(|f| (f.start, f.end)).collect();
        r.iv.sort();
        let five = if r.minus { ps.iter().max_by_key(|f| f.end) } else { ps.iter().min_by_key(|f| f.start) };
        r.phase5 = five.map_or(0, |f| if f.phase.is_ascii_digit() { (f.phase - b'0') as u64 } else { 0 });
        r.lo_partial = ps.iter().any(|f| f.attr("start_range").is_some());
        r.hi_partial = ps.iter().any(|f| f.attr("end_range").is_some());
        r.pseudo = ps.iter().any(|f| matches!(f.attr("pseudo"), Some("true" | "True")));
        if frame && !r.five_partial() {
            r.phase5 = 0;
        }
    }
    out
}

/// The first value of `key` over a record's lines, decoded.
fn rec_attr(feats: &[&Feature], r: &CdsRecord, key: &str) -> Option<String> {
    r.parts.iter().find_map(|&i| feats[i].attr(key)).map(unescape)
}

/// The bases of a record on its own strand, from its 5' end (phase included).
fn rec_bases(r: &CdsRecord, seq: &[u8]) -> Result<Vec<u8>> {
    let len = seq.len() as u64;
    let mut out = Vec::new();
    for &(s, e) in &r.iv {
        if s == 0 || s > e || e > 2 * len {
            bail!("part {s}..{e} lies outside its contig ({len} bases)");
        }
        if e <= len {
            out.extend_from_slice(&seq[s as usize - 1..e as usize]);
        } else if s > len {
            // past the origin of a circular sequence
            out.extend_from_slice(&seq[(s - len) as usize - 1..(e - len) as usize]);
        } else {
            // across the origin of a circular sequence
            out.extend_from_slice(&seq[s as usize - 1..]);
            out.extend_from_slice(&seq[..(e - len) as usize]);
        }
    }
    if r.minus {
        out.reverse();
        for b in out.iter_mut() {
            *b = complement(*b);
        }
    }
    Ok(out)
}

/// A record's translation table.
fn rec_table(feats: &[&Feature], r: &CdsRecord, default: u32) -> Result<u32> {
    match rec_attr(feats, r, "transl_table") {
        Some(t) => t.parse::<u32>().ok().filter(|&t| genes::genetic_code(t).is_some()).with_context(|| format!("transl_table={t} is not a translation table gCompress knows")),
        None if default != 0 => Ok(default),
        None => bail!("no translation table: the CDS states no transl_table and the genes table gives none"),
    }
}

/// Mark the last codon of a record with a complete 3' end as its stop where it ends a gene but
/// codes inside one (tables 27, 28 and 31); in every other table it is `*` already.
fn final_stop(r: &CdsRecord, nt: &[u8], table: u32, p: &mut [u8]) {
    let n = nt.len();
    if !r.three_partial() && n >= 3 && n.is_multiple_of(3) && genes::ends_gene(table, [nt[n - 3], nt[n - 2], nt[n - 1]]) {
        if let Some(last) = p.last_mut() {
            *last = b'*';
        }
    }
}

/// The protein of a record as NCBI writes it; with `site`, in the files it publishes.
fn rec_protein(feats: &[&Feature], r: &CdsRecord, bases: &[u8], table: u32, site: bool) -> Result<Vec<u8>> {
    let code = genes::genetic_code(table).context("unknown translation table")?;
    let amino = if site { site_amino } else { amino };
    let nt = &bases[(r.phase5 as usize).min(bases.len())..];
    let mut p: Vec<u8> = nt.as_chunks::<3>().0.iter().map(|&c| amino(code, c)).collect();
    if nt.len() % 3 == 2 {
        let a = amino(code, [nt[nt.len() - 2], nt[nt.len() - 1], b'N']);
        if a != b'X' {
            p.push(a);
        }
    }
    // (NCBI looks for a start only in a CDS read from its first base)
    let starts = !r.five_partial() && (!site || r.phase5 == 0);
    if starts && nt.len() >= 3 && !p.is_empty() {
        p[0] = if !r.pseudo || start_codons(table).iter().any(|c| c[..] == nt[..3]) { b'M' } else { b'-' };
    }
    final_stop(r, nt, table, &mut p);
    if let Some(te) = rec_attr(feats, r, "transl_except") {
        for (lo, hi, aa) in transl_excepts(&te) {
            if let Some(off) = r.offset_of(lo, hi) {
                if off >= r.phase5 {
                    let i = ((off - r.phase5) / 3) as usize;
                    if i < p.len() {
                        p[i] = aa_letter(&aa);
                    }
                }
            }
        }
    }
    if p.last() == Some(&b'*') {
        p.pop();
    }
    Ok(p)
}

/// The `[location=...]` of a record. With `site`, a part of one base is one number.
fn location(r: &CdsRecord, len: u64, site: bool) -> String {
    let mut iv = Vec::with_capacity(r.iv.len() + 1);
    for &(s, e) in &r.iv {
        if e > len && s <= len && len > 0 {
            // across the origin of a circular sequence
            iv.extend([(s, len), (1, e - len)]);
        } else if s > len && len > 0 {
            iv.push((s - len, e - len));
        } else {
            iv.push((s, e));
        }
    }
    let n = iv.len();
    let mut parts = Vec::with_capacity(n);
    for (i, &(s, e)) in iv.iter().enumerate() {
        let lo = if i == 0 && r.lo_partial { "<" } else { "" };
        let hi = if i == n - 1 && r.hi_partial { ">" } else { "" };
        parts.push(match site && s == e {
            true => format!("{}{s}", if lo.is_empty() { hi } else { lo }),
            false => format!("{lo}{s}..{hi}{e}"),
        });
    }
    let loc = if n == 1 { parts.pop().unwrap_or_default() } else { format!("join({})", parts.join(",")) };
    if r.minus {
        format!("complement({loc})")
    } else {
        loc
    }
}

/// A header (without `>`) as the text before and after the record's number, or all of it before
/// where a form has no number.
type Head = (String, String);

/// The gene FASTA header of a record, as PGAP writes it; the protein FASTA's has `_prot_` for
/// `_cds_`.
fn ncbi_header(feats: &[&Feature], r: &CdsRecord, contig: &RawContig, style: u8, xrefs: &HashMap<String, String>) -> Head {
    let a = |k: &str| rec_attr(feats, r, k);
    let pid = a("protein_id").map(|p| p.rsplit('|').next().unwrap_or("").to_string());
    let key = match &pid {
        Some(p) => format!("{p}_"),
        None if r.pseudo && style & STYLE_EMPTY_KEY != 0 => String::new(),
        None => a("locus_tag").map_or(String::new(), |l| format!("{l}_")),
    };
    let name = format!("lcl|{}_cds_{key}", String::from_utf8_lossy(&contig.name));
    let mut h = String::new();
    if let Some(g) = a("gene") {
        let _ = write!(h, " [gene={g}]");
    }
    if let Some(l) = a("locus_tag") {
        let _ = write!(h, " [locus_tag={l}]");
    }
    if style & STYLE_DB_XREF != 0 {
        if let Some(x) = db_xref(feats, r, xrefs) {
            let _ = write!(h, " [db_xref={x}]");
        }
    }
    if let Some(p) = a("product") {
        let _ = write!(h, " [protein={p}]");
    }
    if r.pseudo {
        h.push_str(" [pseudo=true]");
        let (five, three) = if r.minus { (r.hi_partial, r.lo_partial) } else { (r.lo_partial, r.hi_partial) };
        if style & STYLE_PARTIAL != 0 && (five || three) {
            h.push_str(match (five, three) {
                (true, true) => " [partial=5',3']",
                (true, false) => " [partial=5']",
                _ => " [partial=3']",
            });
        }
    }
    if let Some(x) = a("exception") {
        let _ = write!(h, " [exception={x}]");
    }
    if let Some(te) = a("transl_except") {
        let _ = write!(h, " [transl_except={}]", cds_transl_except(r, &te));
    }
    if r.phase5 != 0 {
        let _ = write!(h, " [frame={}]", r.phase5 + 1);
    }
    if let Some(p) = pid {
        let _ = write!(h, " [protein_id={p}]");
    }
    let _ = write!(h, " [location={}] [gbkey={}]", location(r, contig.seq.len() as u64, false), a("gbkey").unwrap_or_else(|| "CDS".into()));
    (name, h)
}

/// The features that others name as their parent, by ID (as written): genes and transcripts.
fn features_by_id<'a>(feats: &[&'a Feature]) -> HashMap<&'a str, &'a Feature> {
    let mut ids = HashMap::new();
    for f in feats.iter().filter(|f| f.ftype != "CDS" && f.ftype != "exon") {
        if let Some(id) = f.attr("ID") {
            ids.entry(id).or_insert(*f);
        }
    }
    ids
}

/// The first parent of a feature.
fn parent<'a>(f: &Feature, ids: &HashMap<&str, &'a Feature>) -> Option<&'a Feature> {
    ids.get(f.attr("Parent")?.split(',').next()?).copied()
}

/// The cross-references of `f` in the files NCBI publishes: its own (not the sequence's, nor its
/// gene's), then its `GeneID`. A feature with none of its own has its `GeneID` if it is, or is
/// coded by, a transcript with a `transcript_id`, else all it shares with its gene. A CDS whose
/// parent is a gene, as in bacteria, has only its own, else those it shares.
fn site_xref(f: &Feature, ids: &HashMap<&str, &Feature>) -> Option<String> {
    let text = unescape(f.attr("Dbxref")?);
    let up = parent(f, ids);
    let mut gene = up;
    for _ in 0..8 {
        let Some(next) = gene.and_then(|g| parent(g, ids)) else { break };
        gene = Some(next);
    }
    let of_gene = gene.and_then(|g| g.attr("Dbxref")).map(unescape).unwrap_or_default();
    let of_gene: Vec<&str> = of_gene.split(',').collect();
    let mine: Vec<&str> = text.split(',').filter(|x| !matches!(x.split(':').next(), Some("GenBank" | "Genbank" | "NCBI_GP"))).collect();
    let id = |x: &&str| x.starts_with("GeneID:");
    let in_gene = f.ftype == "CDS" && up.is_none_or(|u| matches!(u.ftype.as_str(), "gene" | "pseudogene"));
    let own: Vec<&str> = mine.iter().copied().filter(|x| (in_gene || !id(x)) && !of_gene.contains(x)).collect();
    let transcript = if f.ftype == "CDS" { up } else { Some(f) }.is_some_and(|t| t.attr("transcript_id").is_some());
    let pick = match (own.is_empty(), in_gene) {
        (false, true) => own,
        (true, true) => mine,
        (true, false) if !transcript => mine,
        _ => own.into_iter().chain(mine.into_iter().filter(id)).collect(),
    };
    (!pick.is_empty()).then(|| pick.join(","))
}

/// `[partial=...]` of a record in the files NCBI publishes: an end that is cut off by the
/// sequence's own end is not named.
fn site_partial(r: &CdsRecord, len: u64) -> &'static str {
    let lo = r.lo_partial && r.iv.first().is_some_and(|x| x.0 > 1);
    let hi = r.hi_partial && r.iv.last().is_some_and(|x| x.1 < len);
    match if r.minus { (hi, lo) } else { (lo, hi) } {
        (true, true) => " [partial=5',3']",
        (true, false) => " [partial=5']",
        (false, true) => " [partial=3']",
        _ => "",
    }
}

/// `transl_except` with the positions counted from the 5' end of the CDS.
fn cds_transl_except(r: &CdsRecord, te: &str) -> String {
    let mut t = String::new();
    for (lo, hi, aa) in transl_excepts(te) {
        let Some(o) = r.offset_of(lo, hi) else { return te.to_string() };
        let sep = if t.is_empty() { "" } else { "," };
        let _ = write!(t, "{sep}(pos:{}..{},aa:{aa})", o + 1, o + 3);
    }
    t
}

/// The gene FASTA header of a record in the files NCBI publishes (`cds_from_genomic.fna`).
fn site_header(feats: &[&Feature], r: &CdsRecord, contig: &RawContig, style: u8, ids: &HashMap<&str, &Feature>) -> Head {
    let a = |k: &str| rec_attr(feats, r, k);
    let len = contig.seq.len() as u64;
    let pid = a("protein_id").map(|p| p.rsplit('|').next().unwrap_or("").to_string());
    let key = match &pid {
        Some(p) => format!("{p}_"),
        None if r.pseudo && style & STYLE_EMPTY_KEY != 0 => String::new(),
        None => a("locus_tag").map_or(String::new(), |l| format!("{l}_")),
    };
    let mut h = String::new();
    let mut tag = |k: &str, v: Option<String>| {
        if let Some(v) = v {
            let _ = write!(h, " [{k}={v}]");
        }
    };
    tag("gene", a("gene"));
    tag("locus_tag", a("locus_tag"));
    tag("db_xref", site_xref(feats[r.parts[0]], ids));
    tag("protein", a("product"));
    tag("pseudo", r.pseudo.then(|| "true".into()));
    tag("pseudogene", a("pseudogene"));
    tag("frame", (r.phase5 != 0).then(|| (r.phase5 + 1).to_string()));
    h.push_str(site_partial(r, len));
    let mut tag = |k: &str, v: Option<String>| {
        if let Some(v) = v {
            let _ = write!(h, " [{k}={v}]");
        }
    };
    tag("exception", a("exception"));
    tag("transl_except", a("transl_except").map(|t| cds_transl_except(r, &t)));
    tag("protein_id", pid);
    tag("location", Some(location(r, len, true)));
    tag("gbkey", Some(a("gbkey").unwrap_or_else(|| "CDS".into())));
    (format!("lcl|{}_cds_{key}", String::from_utf8_lossy(&contig.name)), h)
}

/// The header of a transcript in NCBI's `rna_from_genomic.fna`.
fn rna_header(f: &Feature, r: &CdsRecord, contig: &RawContig, form: u8, ids: &HashMap<&str, &Feature>) -> Head {
    let a = |k: &str| f.attr(k).map(unescape);
    let len = contig.seq.len() as u64;
    let gbkey = a("gbkey").unwrap_or_default();
    let tid = a("transcript_id");
    let key = tid.clone().or_else(|| a("locus_tag").filter(|_| form & RNA_NO_LOCUS == 0)).map_or(String::new(), |k| format!("{k}_"));
    let mut h = String::new();
    let class = (gbkey == "ncRNA").then(|| {
        a("ncrna_class").unwrap_or_else(|| match f.ftype.as_str() {
            "lnc_RNA" => "lncRNA".into(),
            "ncRNA" => "other".into(),
            t => t.into(),
        })
    });
    let before = [("gene", a("gene")), ("locus_tag", a("locus_tag")), ("db_xref", site_xref(f, ids)), ("product", a("product")), ("ncRNA_class", class), ("pseudo", r.pseudo.then(|| "true".into())), ("pseudogene", a("pseudogene"))];
    let after = [("exception", a("exception")), ("transcript_id", tid), ("location", Some(location(r, len, true))), ("gbkey", Some(gbkey.clone()))];
    for (i, tags) in [&before[..], &after[..]].into_iter().enumerate() {
        for (k, v) in tags {
            if let Some(v) = v {
                let _ = write!(h, " [{k}={v}]");
            }
        }
        if i == 0 {
            h.push_str(site_partial(r, len));
        }
    }
    (format!("lcl|{}_{}_{key}", String::from_utf8_lossy(&contig.name), gbkey.to_lowercase().replace('_', "")), h)
}

/// A feature that is a transcript, whatever its caller.
fn is_transcript(f: &Feature) -> bool {
    f.ftype != "CDS" && f.ftype != "exon" && (f.ftype.ends_with("RNA") || f.ftype.ends_with("transcript"))
}

/// The transcripts of a genome, each with its header, by rule: the features that are RNA, each
/// made of its `exon` lines, or of its own span if it has none. NCBI's are in order of their
/// position, others' in the GFF's.
fn transcripts(feats: &[&Feature], contigs: &[RawContig], form: u8) -> Result<Vec<(CdsRecord, Head)>> {
    let ncbi = form & RNA_FORM == FORM_NCBI;
    let ids = features_by_id(feats);
    let mut parts: HashMap<(&str, bool), Vec<(u64, u64)>> = HashMap::new();
    for f in feats.iter().filter(|f| f.start <= f.end && (f.ftype == "exon" || f.ftype == "CDS" && !ncbi)) {
        for p in f.attr("Parent").into_iter().flat_map(|p| p.split(',')).filter(|p| ids.get(p).is_some_and(|t| t.contig == f.contig)) {
            parts.entry((p, f.ftype == "exon")).or_default().push((f.start, f.end));
        }
    }
    let mut recs = Vec::new();
    for (i, f) in feats.iter().enumerate() {
        let wanted = match ncbi {
            true => {
                let mrna = f.attr("gbkey") == Some("mRNA");
                let known = matches!(f.attr("gbkey"), Some("mRNA" | "tRNA" | "rRNA" | "ncRNA" | "misc_RNA" | "tmRNA" | "precursor_RNA"));
                let left_out = mrna && form & RNA_ALL == 0 && ["transcript_id", "product", "partial"].iter().all(|k| f.attr(k).is_none());
                known && !left_out && f.ftype != "exon" && f.ftype != "CDS"
            }
            false => is_transcript(f),
        };
        if !wanted || f.start > f.end {
            continue;
        }
        let mut r = feature_record(i, f);
        // the exons, else (for callers that write none) the coding parts
        if let Some(iv) = f.attr("ID").and_then(|id| parts.get(&(id, true)).or_else(|| parts.get(&(id, false)))) {
            r.iv = iv.clone();
            r.iv.sort_unstable();
        }
        r.lo_partial = f.attr("start_range").is_some();
        r.hi_partial = f.attr("end_range").is_some();
        r.pseudo = f.attr("pseudo") == Some("true");
        recs.push(r);
    }
    if ncbi {
        recs = by_position(recs, contigs, true)?;
    }
    check_bases(&recs, 0, contigs)?;
    recs.into_iter()
        .map(|r| {
            let f = feats[r.parts[0]];
            let contig = contigs.get(r.contig as usize).context("feature on a contig the genome lacks")?;
            let head = match form & RNA_FORM {
                FORM_NCBI => rna_header(f, &r, contig, form, &ids),
                FORM_LOCUS => (caller_header(FORM_LOCUS, feats, &r, 0, contig), String::new()),
                _ => (f.attr("ID").or_else(|| f.attr("transcript_id")).map_or_else(|| coords_of(&contig.name, f), unescape), String::new()),
            };
            Ok((r, head))
        })
        .collect()
}

/// The records `order` picks of `recs`, numbered.
fn in_order<'a, T>(recs: &'a [T], order: &'a [u32]) -> Result<Vec<(usize, &'a T)>> {
    if order.is_empty() {
        return Ok(recs.iter().enumerate().map(|(i, r)| (i + 1, r)).collect());
    }
    let mut taken = vec![false; recs.len()];
    let mut out = Vec::with_capacity(recs.len().min(order.len()));
    for (n, &i) in order.iter().enumerate() {
        if std::mem::replace(taken.get_mut(i as usize).context("corrupt gene blob: record order")?, true) {
            bail!("corrupt gene blob: record order");
        }
        out.push((n + 1, &recs[i as usize]));
    }
    Ok(out)
}

/// The cross-references NCBI writes for a CDS: those of its own (not GenBank or NCBI_GP, the
/// protein's, nor its gene's), else those it shares with its gene.
fn db_xref(feats: &[&Feature], r: &CdsRecord, xrefs: &HashMap<String, String>) -> Option<String> {
    let cds = rec_attr(feats, r, "Dbxref")?;
    let gene = rec_attr(feats, r, "Parent").and_then(|p| xrefs.get(&p)).map_or("", |s| s.as_str());
    let gene: Vec<&str> = gene.split(',').collect();
    let mine: Vec<&str> = cds.split(',').filter(|x| !matches!(x.split(':').next(), Some("GenBank" | "Genbank" | "NCBI_GP"))).collect();
    let own: Vec<&str> = mine.iter().copied().filter(|x| !gene.contains(x)).collect();
    let pick = if own.is_empty() { mine } else { own };
    (!pick.is_empty()).then(|| pick.join(","))
}

/// The cross-references of the features other than CDS, by ID.
fn feature_xrefs(feats: &[&Feature]) -> HashMap<String, String> {
    feats.iter().filter(|f| f.ftype != "CDS").filter_map(|f| Some((unescape(f.attr("ID")?), unescape(f.attr("Dbxref")?)))).collect()
}

/// One FASTA record: header line (without `>`) and sequence.
type Record = (Vec<u8>, Vec<u8>);

/// Check the summed bases of `recs`, and of `more`, against the genome's (review B69).
fn check_bases(recs: &[CdsRecord], more: u64, contigs: &[RawContig]) -> Result<()> {
    let sum = recs.iter().flat_map(|r| &r.iv).fold(more, |n, &(s, e)| n.saturating_add(e.saturating_sub(s) + 1));
    genes::check_gene_bases(sum, contigs.iter().map(|c| c.seq.len() as u64).sum())
}

/// The CDS records of a genome in NCBI's form and the rule's order, with their headers.
fn ncbi_heads(g: &GffGenome, feats: &[&Feature], contigs: &[RawContig]) -> Result<Vec<(CdsRecord, Head)>> {
    let site = g.style & STYLE_SITE != 0;
    let recs = by_position(cds_records(feats, g.style & STYLE_FRAME != 0), contigs, site)?;
    check_bases(&recs, 0, contigs)?;
    let xrefs = if g.style & STYLE_DB_XREF != 0 { feature_xrefs(feats) } else { HashMap::new() };
    let ids = if site { features_by_id(feats) } else { HashMap::new() };
    Ok(recs
        .into_iter()
        .map(|r| {
            let contig = &contigs[r.contig as usize];
            let head = if site { site_header(feats, &r, contig, g.style, &ids) } else { ncbi_header(feats, &r, contig, g.style, &xrefs) };
            (r, head)
        })
        .collect())
}

/// The gene and protein records of a genome, by rule.
fn ncbi_records(g: &GffGenome, contigs: &[RawContig], want_fna: bool, want_faa: bool) -> Result<(Vec<Record>, Vec<Record>)> {
    let feats: Vec<&Feature> = g.features().collect();
    let recs = ncbi_heads(g, &feats, contigs)?;
    // the numbers are those of the file, so a stored order comes before them
    let order = |k: usize| -> &[u32] {
        match g.style & STYLE_SITE != 0 {
            true if k == 1 && g.order[1].is_empty() => &g.order[0],
            true => &g.order[k],
            false => &[],
        }
    };
    let (mut fna, mut faa) = (Vec::new(), Vec::new());
    if want_fna {
        for (n, (r, (name, tags))) in in_order(&recs, order(0))? {
            let bases = rec_bases(r, &contigs[r.contig as usize].seq)?;
            fna.push((format!("{name}{n}{tags}").into_bytes(), bases[(r.phase5 as usize).min(bases.len())..].to_vec()));
        }
    }
    if want_faa {
        for (n, (r, (name, tags))) in in_order(&recs, order(1))? {
            let bases = rec_bases(r, &contigs[r.contig as usize].seq)?;
            let prot = rec_protein(&feats, r, &bases, rec_table(&feats, r, g.table)?, g.style & STYLE_SITE != 0)?;
            faa.push((format!("{}{n}{tags}", name.replacen("_cds_", "_prot_", 1)).into_bytes(), prot));
        }
    }
    if [&fna, &faa].iter().any(|f| !f.is_empty() && f.len() != recs.len()) {
        bail!("corrupt gene blob: the record order does not fit");
    }
    Ok((fna, faa))
}

/// The transcript records of a genome, in the stored order.
fn rna_records(g: &GffGenome, contigs: &[RawContig]) -> Result<Vec<Record>> {
    let feats: Vec<&Feature> = g.features().collect();
    let form = g.rna_layout().0;
    let recs = transcripts(&feats, contigs, form)?;
    in_order(&recs, &g.order[2])?
        .into_iter()
        .map(|(n, (r, (name, tags)))| {
            let head = if form & RNA_FORM == FORM_NCBI { format!("{name}{n}{tags}") } else { name.clone() };
            Ok((head.into_bytes(), rec_bases(r, &contigs[r.contig as usize].seq)?))
        })
        .collect()
}

/// The protein of a record as Prodigal-family callers write it (Bakta, Prokka, FragGeneScan and
/// [`FORM_PRODIGAL`]): the first residue is M when the first codon is ATG, GTG or TTG; with
/// `transl_except` applied; a final stop dropped unless `keep_stop`.
fn caller_protein(feats: &[&Feature], r: &CdsRecord, bases: &[u8], table: u32, keep_stop: bool) -> Result<Vec<u8>> {
    let code = genes::genetic_code(table).context("unknown translation table")?;
    let nt = &bases[(r.phase5 as usize).min(bases.len())..];
    let mut p: Vec<u8> = nt.as_chunks::<3>().0.iter().map(|&c| amino(code, c)).collect();
    if nt.len() >= 3 && matches!(&nt[..3], b"ATG" | b"GTG" | b"TTG") {
        p[0] = b'M';
    }
    final_stop(r, nt, table, &mut p);
    if let Some(te) = rec_attr(feats, r, "transl_except") {
        for (lo, hi, aa) in transl_excepts(&te) {
            if let Some(off) = r.offset_of(lo, hi) {
                if off >= r.phase5 {
                    let i = ((off - r.phase5) / 3) as usize;
                    if i < p.len() {
                        p[i] = aa_letter(&aa);
                    }
                }
            }
        }
    }
    if !keep_stop && p.last() == Some(&b'*') {
        p.pop();
    }
    Ok(p)
}

/// A one-part record for a feature that is not a CDS (the gene FASTA of [`FORM_LOCUS`]).
fn feature_record(i: usize, f: &Feature) -> CdsRecord {
    CdsRecord { parts: vec![i], contig: f.contig, minus: f.strand == b'-', iv: vec![(f.start, f.end)], phase5: 0, lo_partial: false, hi_partial: false, pseudo: false }
}

/// The header of a record in a form other than NCBI's. `n` counts the records of its contig.
fn caller_header(form: u8, feats: &[&Feature], r: &CdsRecord, n: usize, contig: &RawContig) -> String {
    let a = |k: &str| rec_attr(feats, r, k);
    match form {
        FORM_LOCUS => {
            let key = a("locus_tag").or_else(|| a("ID")).unwrap_or_default();
            match a("product") {
                Some(p) => format!("{key} {p}"),
                None => key,
            }
        }
        FORM_ID => a("ID").unwrap_or_default(),
        _ => {
            let lo = r.iv.first().map_or(0, |x| x.0);
            let hi = r.iv.last().map_or(0, |x| x.1);
            format!("{}_{n} # {lo} # {hi} # {} # {}", String::from_utf8_lossy(&contig.name), if r.minus { "-1" } else { "1" }, feats[r.parts[0]].attrs_text())
        }
    }
}

/// The gene and protein records of a genome in a form other than NCBI's, in GFF order.
fn caller_records(g: &GffGenome, contigs: &[RawContig], want_fna: bool, want_faa: bool) -> Result<(Vec<Record>, Vec<Record>)> {
    let feats: Vec<&Feature> = g.features().collect();
    let recs = cds_records(&feats, g.style & STYLE_FRAME != 0);
    let mut first: HashMap<usize, usize> = HashMap::with_capacity(recs.len());
    for (k, r) in recs.iter().enumerate() {
        first.insert(r.parts[0], k);
    }
    let types: Vec<&str> = if g.form == FORM_LOCUS { g.ffn_types.split(',').filter(|t| !t.is_empty()).collect() } else { Vec::new() };
    let others = feats.iter().filter(|f| f.ftype != "CDS" && types.contains(&f.ftype.as_str())).fold(0u64, |n, f| n.saturating_add(f.end.saturating_sub(f.start) + 1));
    check_bases(&recs, others, contigs)?;
    let mut per_contig: HashMap<u32, usize> = HashMap::new();
    let (mut fna, mut faa) = (Vec::new(), Vec::new());
    for (i, f) in feats.iter().enumerate() {
        let (r, cds) = match first.get(&i) {
            Some(&k) => (std::borrow::Cow::Borrowed(&recs[k]), true),
            None if f.ftype != "CDS" && types.contains(&f.ftype.as_str()) => (std::borrow::Cow::Owned(feature_record(i, f)), false),
            None => continue,
        };
        let contig = contigs.get(r.contig as usize).context("feature on a contig the genome lacks")?;
        let n = per_contig.entry(r.contig).or_insert(0);
        if cds {
            *n += 1;
        }
        let head = caller_header(g.form, &feats, &r, *n, contig).into_bytes();
        let bases = rec_bases(&r, &contig.seq)?;
        if want_faa && cds {
            let table = rec_table(&feats, &r, g.table)?;
            faa.push((head.clone(), caller_protein(&feats, &r, &bases, table, g.form == FORM_PRODIGAL)?));
        }
        if want_fna {
            fna.push((head, bases[(r.phase5 as usize).min(bases.len())..].to_vec()));
        }
    }
    Ok((fna, faa))
}

/// The records of a genome by rule, in the stored order.
fn records(g: &GffGenome, contigs: &[RawContig], want_fna: bool, want_faa: bool) -> Result<(Vec<Record>, Vec<Record>)> {
    let (mut fna, mut faa) = rule_records(g, contigs, want_fna, want_faa)?;
    for (k, recs) in [&mut fna, &mut faa].into_iter().enumerate() {
        let order = &g.order[k];
        if order.is_empty() || recs.is_empty() || g.style & STYLE_SITE != 0 {
            continue;
        }
        if order.len() != recs.len() {
            bail!("corrupt gene blob: the record order does not fit");
        }
        let mut taken: Vec<Option<Record>> = std::mem::take(recs).into_iter().map(Some).collect();
        for &i in order {
            recs.push(taken.get_mut(i as usize).and_then(Option::take).context("corrupt gene blob: record order")?);
        }
    }
    Ok((fna, faa))
}

fn rule_records(g: &GffGenome, contigs: &[RawContig], want_fna: bool, want_faa: bool) -> Result<(Vec<Record>, Vec<Record>)> {
    if g.form == FORM_NCBI {
        ncbi_records(g, contigs, want_fna, want_faa)
    } else {
        caller_records(g, contigs, want_fna, want_faa)
    }
}

/// The output position of each record: where `given`'s headers appear in `rule`'s, when they
/// are the same headers in another order.
fn find_order(rule: &[Record], given: &[Record]) -> Option<Vec<u32>> {
    if rule.len() != given.len() || rule.iter().zip(given).all(|(a, b)| a.0 == b.0) {
        return None;
    }
    let mut at: HashMap<&[u8], std::collections::VecDeque<u32>> = HashMap::new();
    for (i, r) in rule.iter().enumerate() {
        at.entry(r.0.as_slice()).or_default().push_back(i as u32);
    }
    given.iter().map(|g| at.get_mut(g.0.as_slice()).and_then(|q| q.pop_front())).collect()
}

/// A header of a given file as [`Head`]: the text before and after its number, if it has one.
fn split_head(h: &[u8], numbered: bool) -> (Vec<u8>, Vec<u8>) {
    let end = if numbered { h.iter().position(|&b| b == b' ').unwrap_or(h.len()) } else { h.len() };
    let digits = if numbered { h[..end].iter().rev().take_while(|b| b.is_ascii_digit()).count() } else { 0 };
    (h[..end - digits].to_vec(), h[end..].to_vec())
}

/// The rule's record for each record of a given file, and how many headers have none: a record
/// with the same header but for its number, else one with the same name, else any left. `None`
/// if there are fewer than the file has.
fn match_records(rule: &[(CdsRecord, Head)], given: &[(Vec<u8>, Vec<u8>)]) -> Option<(Vec<u32>, usize)> {
    use std::collections::VecDeque;
    if rule.len() < given.len() {
        return None;
    }
    let mut whole: HashMap<(&[u8], &[u8]), VecDeque<u32>> = HashMap::new();
    let mut named: HashMap<&[u8], VecDeque<u32>> = HashMap::new();
    for (i, (_, (name, tags))) in rule.iter().enumerate() {
        whole.entry((name.as_bytes(), tags.as_bytes())).or_default().push_back(i as u32);
        named.entry(name.as_bytes()).or_default().push_back(i as u32);
    }
    let mut taken = vec![false; rule.len()];
    let mut order: Vec<Option<u32>> = given.iter().map(|(a, b)| whole.get_mut(&(&a[..], &b[..])).and_then(|q| q.pop_front()).inspect(|&i| taken[i as usize] = true)).collect();
    let misses = order.iter().filter(|o| o.is_none()).count();
    for (o, (name, _)) in order.iter_mut().zip(given).filter(|(o, _)| o.is_none()) {
        *o = named.get_mut(&name[..]).and_then(|q| std::iter::from_fn(|| q.pop_front()).find(|&i| !taken[i as usize])).inspect(|&i| taken[i as usize] = true);
    }
    let left: Vec<u32> = (0..rule.len() as u32).filter(|&i| !taken[i as usize]).collect();
    let mut left = left.into_iter();
    Some((order.into_iter().map(|o| o.or_else(|| left.next())).collect::<Option<_>>()?, misses))
}

/// Whether `order` takes all of `n` records as they are.
fn is_plain(order: &[u32], n: usize) -> bool {
    order.len() == n && order.iter().enumerate().all(|(i, &x)| i == x as usize)
}

pub const TRAILER_FULL: u8 = 1;
pub const TRAILER_N: u8 = 2;
pub const TRAILER_UNWRAPPED: u8 = 4;
/// The section's last line has no newline (the file ends with a base).
pub const TRAILER_NO_NEWLINE: u8 = 8;

/// The `##FASTA` section: the genome, with headers and letters as `how` says
/// ([`GffGenome::trailer_how`]) and lines of `width`.
fn trailer_text(contigs: &[RawContig], width: u8, how: u8) -> Vec<u8> {
    let mut out = Vec::new();
    let width = if how & TRAILER_UNWRAPPED != 0 { usize::MAX } else { width.max(1) as usize };
    for c in contigs {
        out.push(b'>');
        out.extend_from_slice(if how & TRAILER_FULL != 0 { &c.header } else { &c.name });
        out.push(b'\n');
        for line in c.seq.chunks(width) {
            if how & TRAILER_N != 0 {
                out.extend(line.iter().map(|&b| if matches!(b, b'A' | b'C' | b'G' | b'T') { b } else { b'N' }));
            } else {
                out.extend_from_slice(line);
            }
            out.push(b'\n');
        }
    }
    if how & TRAILER_NO_NEWLINE != 0 {
        out.pop();
    }
    out
}

/// The FASTA form a GFF's caller writes, from its comments and sources, when no FASTA files
/// are given: the form, the feature types of its gene FASTA, and its line widths.
fn guess_form(g: &GffGenome) -> (u8, String, [u8; 2]) {
    let comment = |t: &str| g.lines.iter().any(|l| matches!(l, Line::Other(s) if s.contains(t)));
    let cds: Vec<&Feature> = g.features().filter(|f| f.ftype == "CDS").collect();
    let types = |skip: &[&str]| {
        let mut t: Vec<&str> = Vec::new();
        for f in g.features() {
            if f.ftype != "CDS" && !skip.contains(&f.ftype.as_str()) && !t.contains(&f.ftype.as_str()) {
                t.push(&f.ftype);
            }
        }
        t.join(",")
    };
    if comment("#!processor NCBI") || cds.iter().any(|f| f.attr("gbkey").is_some()) {
        (FORM_NCBI, String::new(), [NCBI_WIDTH; 2])
    } else if comment("Annotated with Bakta") {
        (FORM_LOCUS, types(&["region", "crispr-repeat", "crispr-spacer", "gap"]), [0, 0])
    } else if cds.iter().any(|f| f.source.starts_with("Prodigal:")) && cds.iter().all(|f| f.attr("locus_tag").is_some()) {
        // Prokka
        (FORM_LOCUS, types(&["repeat_region", "region", "gap"]), [60, 60])
    } else if cds.first().is_some_and(|f| f.source == "FGS") {
        (FORM_ID, String::new(), [0, 0])
    } else {
        (FORM_PRODIGAL, String::new(), [70, 60])
    }
}

/// Records in NCBI's order, contig by contig: by first line, except that one across the origin
/// of its contig comes first on it. With `site`, by position: lowest base first, then the
/// longest, then the plus strand.
fn by_position(recs: Vec<CdsRecord>, contigs: &[RawContig], site: bool) -> Result<Vec<CdsRecord>> {
    let mut rank: HashMap<u32, usize> = HashMap::new();
    for r in &recs {
        let n = rank.len();
        rank.entry(r.contig).or_insert(n);
    }
    let mut keyed = Vec::with_capacity(recs.len());
    for r in recs {
        let len = contigs.get(r.contig as usize).context("feature on a contig the genome lacks")?.seq.len() as u64;
        let crosses = r.iv.iter().any(|&(_, e)| e > len);
        let at = match (site, r.iv.first(), r.iv.last()) {
            (true, Some(a), Some(b)) => (a.0, std::cmp::Reverse(b.1), r.minus),
            _ => (0, std::cmp::Reverse(0), false),
        };
        keyed.push(((rank[&r.contig], !crosses, at), r));
    }
    keyed.sort_by_key(|k| k.0);
    Ok(keyed.into_iter().map(|k| k.1).collect())
}

fn write_fasta(out: &mut Vec<u8>, recs: &[Record], width: u8) {
    for (h, s) in recs {
        out.push(b'>');
        out.extend_from_slice(h);
        out.push(b'\n');
        if width == 0 {
            out.extend_from_slice(s);
            out.push(b'\n');
        } else {
            for line in s.chunks(width as usize) {
                out.extend_from_slice(line);
                out.push(b'\n');
            }
        }
    }
}

fn read_fasta_records(text: &[u8]) -> Result<(Vec<Record>, u8)> {
    let mut recs: Vec<Record> = Vec::new();
    let mut width = 0usize;
    let mut cur_lines = 0;
    for line in text.split(|&b| b == b'\n') {
        if let Some(h) = line.strip_prefix(b">") {
            recs.push((h.to_vec(), Vec::new()));
            cur_lines = 0;
        } else if let Some(r) = recs.last_mut() {
            if cur_lines == 0 && !line.is_empty() {
                width = width.max(line.len());
            }
            cur_lines += 1;
            r.1.extend_from_slice(line);
        } else if !line.is_empty() {
            bail!("text before the first FASTA header");
        }
    }
    Ok((recs, u8::try_from(width).unwrap_or(0)))
}

/// The bytes between the common prefix and suffix of `rule` and `given`.
fn diff(rule: &[u8], given: &[u8]) -> (u32, u32, Vec<u8>) {
    let pre = rule.iter().zip(given).take_while(|(a, b)| a == b).count();
    let max_suf = rule.len().min(given.len()) - pre;
    let suf = rule.iter().rev().zip(given.iter().rev()).take(max_suf).take_while(|(a, b)| a == b).count();
    (pre as u32, suf as u32, given[pre..given.len() - suf].to_vec())
}

fn apply(rule: &[u8], f: &Fix) -> Result<Vec<u8>> {
    let (pre, suf) = (f.pre as usize, f.suf as usize);
    if pre + suf > rule.len() {
        bail!("corrupt gene blob: a FASTA correction does not fit");
    }
    let mut out = Vec::with_capacity(pre + f.mid.len() + suf);
    out.extend_from_slice(&rule[..pre]);
    out.extend_from_slice(&f.mid);
    out.extend_from_slice(&rule[rule.len() - suf..]);
    Ok(out)
}

impl GffGenome {
    pub fn features(&self) -> impl Iterator<Item = &Feature> {
        self.lines.iter().filter_map(|l| match l {
            Line::Feature(f) => Some(f),
            Line::Other(_) => None,
        })
    }

    /// The form and line width of the transcript FASTA: as stored, or what goes with the form of
    /// the gene FASTA.
    fn rna_layout(&self) -> (u8, u8) {
        match (self.style & STYLE_EXT != 0, self.form) {
            (true, _) => (self.rna_form, self.rna_width),
            (_, FORM_NCBI | FORM_LOCUS) => (self.form, self.widths[0]),
            _ => (FORM_ID, self.widths[0]),
        }
    }

    /// FASTA records that have a stored correction.
    pub fn fixed_records(&self) -> u64 {
        let mut v: Vec<(u8, u32)> = self.fixes.iter().map(|f| (f.kind / 2, f.record)).collect();
        v.dedup();
        v.len() as u64
    }

    /// Genes: the CDS records.
    pub fn n_genes(&self) -> usize {
        let feats: Vec<&Feature> = self.features().collect();
        cds_records(&feats, false).len()
    }

    /// The GFF, and the gene and protein FASTA files, of these genes on `contigs`.
    pub fn render(&self, contigs: &[RawContig], want: Want) -> Result<Files> {
        let ext = self.style & STYLE_EXT != 0;
        let mut f = Files { rna_checked: ext, ..Default::default() };
        if want.gff {
            let n = self.lines.len();
            for (i, l) in self.lines.iter().enumerate() {
                match l {
                    Line::Other(s) => f.gff.extend_from_slice(s.as_bytes()),
                    Line::Feature(x) => {
                        let c = contigs.get(x.contig as usize).context("feature on a contig the genome lacks")?;
                        f.gff.extend_from_slice(&c.name);
                        let _ = std::io::Write::write_fmt(&mut f.gff, format_args!("\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", x.source, x.ftype, x.start, x.end, x.score, x.strand as char, x.phase as char, x.attrs_text()));
                    }
                }
                if i + 1 < n || self.final_newline {
                    f.gff.push(b'\n');
                }
            }
        }
        if want.gff && self.trailer != 0 {
            f.gff.extend_from_slice(b"##FASTA\n");
            f.gff.extend_from_slice(&trailer_text(contigs, self.trailer, self.trailer_how));
        }
        if want.fna || want.faa {
            let (mut fna, mut faa) = records(self, contigs, want.fna, want.faa)?;
            for fix in self.fixes.iter().filter(|f| f.kind < 4) {
                let recs = if fix.kind < 2 { &mut fna } else { &mut faa };
                if recs.is_empty() {
                    continue;
                }
                let r = recs.get_mut(fix.record as usize).context("corrupt gene blob: a correction to a record that does not exist")?;
                let target = if fix.kind % 2 == 0 { &mut r.0 } else { &mut r.1 };
                *target = apply(target, fix)?;
            }
            write_fasta(&mut f.fna, &fna, self.widths[0]);
            write_fasta(&mut f.faa, &faa, self.widths[1]);
        }
        if want.rna || want.checked && ext {
            let mut rna = rna_records(self, contigs)?;
            for fix in self.fixes.iter().filter(|f| f.kind >= 4) {
                let r = rna.get_mut(fix.record as usize).context("corrupt gene blob: a correction to a record that does not exist")?;
                let target = if fix.kind % 2 == 0 { &mut r.0 } else { &mut r.1 };
                *target = apply(target, fix)?;
            }
            write_fasta(&mut f.rna, &rna, self.rna_layout().1);
        }
        Ok(f)
    }
}

/// The input of one genome (see [`genes::GeneInput`]).
pub fn parse_ncbi(input: &genes::GeneInput, contigs: &[RawContig]) -> Result<(GffGenome, u64)> {
    parse_gff(input, contigs, PROFILE_NCBI)
}

/// The input of one genome for a generic profile: with [`PROFILE_NCBI`] the FASTA files are
/// NCBI's; with [`PROFILE_GFF`] their form is chosen to fit the files given, or else from the
/// GFF.
pub fn parse_gff(input: &genes::GeneInput, contigs: &[RawContig], profile: u8) -> Result<(GffGenome, u64)> {
    let text = std::str::from_utf8(input.gff).context("the GFF is not UTF-8 text")?;
    if text.is_empty() {
        bail!("the GFF file is empty");
    }
    // the carriage returns of a file without that section are stored like any other text, where
    // they can be; behind one, the genome is written with LF
    if text.starts_with("##FASTA\r\n") || text.contains("\n##FASTA\r\n") {
        bail!("the GFF has CRLF line ends; convert it to LF (e.g. with dos2unix)");
    }
    // a ##FASTA section (Bakta, Prokka) must be the genome; it is not stored
    let (text, trailer) = match text.strip_prefix("##FASTA\n").map(|t| (0, t)).or_else(|| text.find("\n##FASTA\n").map(|i| (i + 1, &text[i + 9..]))) {
        Some((at, rest)) => (&text[..at], Some(rest)),
        None => (text, None),
    };
    if let Some(t) = input.table {
        if genes::genetic_code(t).is_none() {
            bail!("translation table {t} is not one gCompress knows");
        }
    }
    let by_name: HashMap<&[u8], u32> = contigs.iter().enumerate().map(|(i, c)| (c.name.as_slice(), i as u32)).collect();
    if by_name.len() != contigs.len() {
        bail!("the genome has two sequences with the same name");
    }
    let mut g = GffGenome { final_newline: text.ends_with('\n') || text.is_empty(), table: input.table.unwrap_or(0), widths: [NCBI_WIDTH; 2], ..Default::default() };
    if let Some(t) = trailer {
        // the longest line: a contig shorter than the lines of the others may come first
        let width = t.lines().filter(|l| !l.starts_with('>')).map(str::len).max().unwrap_or(0);
        // any contig may be the first whose header is more than its name
        let full = t.lines().filter_map(|l| l.strip_prefix('>')).zip(contigs).any(|(h, c)| h.as_bytes() != &c.name[..]);
        if width == 0 {
            bail!("the ##FASTA section has no sequence");
        }
        g.trailer_how = if full { TRAILER_FULL } else { 0 };
        if !t.ends_with('\n') {
            g.trailer_how |= TRAILER_NO_NEWLINE;
        }
        g.trailer = u8::try_from(width).unwrap_or_else(|_| {
            // longer lines are whole sequences
            g.trailer_how |= TRAILER_UNWRAPPED;
            1
        });
        if g.trailer_how & TRAILER_UNWRAPPED != 0 && t.lines().filter(|l| !l.starts_with('>')).count() > contigs.len() {
            bail!("the ##FASTA section has lines of {width} letters: a section is stored with lines of up to 255 letters, or with each sequence on one line");
        }
        let as_is = trailer_text(contigs, g.trailer, g.trailer_how);
        if t.as_bytes() != as_is {
            // Prokka writes IUPAC codes as N
            g.trailer_how |= TRAILER_N;
            let with_n = trailer_text(contigs, g.trailer, g.trailer_how);
            if t.as_bytes() != with_n {
                // told against the one that agrees for longer
                let agree = |x: &[u8]| t.bytes().zip(x).take_while(|(a, b)| a == *b).count();
                let nearer = if agree(&with_n) > agree(&as_is) { &with_n } else { &as_is };
                genes::first_difference("##FASTA section (the genome, as the GFF holds it)", t.as_bytes(), nearer)?;
            }
        }
    }
    let body = text.strip_suffix('\n').unwrap_or(text);
    let mut circular = std::collections::HashSet::new();
    for (i, line) in body.split('\n').enumerate() {
        let n = i + 1;
        if line.bytes().any(|b| b < 0x20 && b != b'\t' && b != b'\r') {
            bail!("line {n}: control character");
        }
        if line == "##FASTA" || line.starts_with(">") {
            bail!("line {n}: sequence outside a ##FASTA section");
        }
        if let Some(rest) = line.strip_prefix("##sequence-region") {
            let f: Vec<&str> = rest.split_whitespace().collect();
            if f.len() == 3 {
                let c = by_name.get(f[0].as_bytes()).with_context(|| format!("line {n}: ##sequence-region names {}, which is not a sequence of the genome", f[0]))?;
                let len = contigs[*c as usize].seq.len();
                if f[1] != "1" || f[2] != len.to_string() {
                    bail!("line {n}: ##sequence-region gives {} {}..{}; the genome's sequence has {len} bases", f[0], f[1], f[2]);
                }
            }
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() != 9 && !line.starts_with('#') && !line.trim().is_empty() {
            bail!("line {n}: {} tab-separated columns; a GFF3 feature has 9", f.len());
        }
        if f.len() == 9 && f[8].ends_with('\r') && !f[8].ends_with(";\r") {
            bail!("line {n}: the GFF has CRLF line ends; convert it to LF (e.g. with dos2unix)");
        }
        if line.starts_with('#') || f.len() != 9 {
            g.lines.push(Line::Other(line.to_string()));
            continue;
        }
        let contig = *by_name.get(f[0].as_bytes()).with_context(|| format!("line {n}: sequence {} is not a sequence of the genome", f[0]))?;
        let (Some(start), Some(end)) = (parse_coord(f[3]), parse_coord(f[4])) else { bail!("line {n}: bad coordinates {}..{}", f[3], f[4]) };
        let len = contigs[contig as usize].seq.len() as u64;
        // a gene across the origin of a circular sequence goes on past its end, and an exon of it
        // may lie wholly there
        if f[8].split(';').any(|a| a == "Is_circular=true") {
            circular.insert(contig);
        }
        if start == 0 || start > len && (!circular.contains(&contig) || end < start) || end > 2 * len {
            bail!("line {n}: {} {start}..{end} lies outside the genome's sequence ({len} bases)", f[2]);
        }
        let strand = match f[6] {
            "+" | "-" | "." | "?" => f[6].as_bytes()[0],
            s => bail!("line {n}: bad strand {s}"),
        };
        let phase = match f[7] {
            "0" | "1" | "2" | "." => f[7].as_bytes()[0],
            s => bail!("line {n}: bad phase {s}"),
        };
        let mut layout = String::with_capacity(f[8].len());
        let mut values = Vec::new();
        for (k, piece) in f[8].split(';').enumerate() {
            if k > 0 {
                layout.push(';');
            }
            match piece.split_once('=') {
                Some((key, v)) => {
                    layout.push_str(key);
                    layout.push('=');
                    values.push(v.to_string());
                }
                None => layout.push_str(piece),
            }
        }
        let feat = Feature { contig, source: f[1].to_string(), ftype: f[2].to_string(), start, end, score: f[5].to_string(), strand, phase, layout, values };
        if feat.ftype == "CDS" && (feat.strand != b'+' && feat.strand != b'-' || start > end) {
            bail!("line {n}: a CDS must have a strand and start <= end");
        }
        g.lines.push(Line::Feature(feat));
    }
    // the CDS must fit the genome: same contig for all parts, a known table, a stop codon at
    // the 3' end unless the gene is partial there or a pseudogene. A caller that writes its
    // reading frame in column 8 (FragGeneScan) fails this until column 8 is read as such.
    let checked = check_cds(&g, contigs, false);
    if checked.is_err() && check_cds(&g, contigs, true).is_ok() {
        g.style |= STYLE_FRAME;
    } else {
        checked?;
    }
    // the ends of genes, from the genome where they can be
    // (by the table most CDS have: the mitochondrial genes of a eukaryote have another)
    let mut tables: std::collections::BTreeMap<u32, usize> = Default::default();
    for f in g.features().filter(|f| f.ftype == "CDS") {
        *tables.entry(f.attr("transl_table").and_then(|t| t.parse().ok()).unwrap_or(g.table)).or_default() += 1;
    }
    let most = tables.into_iter().filter(|&(t, _)| genes::genetic_code(t).is_some()).max_by_key(|&(t, n)| (n, std::cmp::Reverse(t)));
    g.ptable = most.map_or(if g.table == 0 { 11 } else { g.table }, |m| m.0);
    g.ends = end_codes(&g, contigs);
    // the stored form must give the GFF back exactly
    let files = g.render(contigs, Want::ALL)?;
    genes::first_difference("GFF", input.gff, &files.gff)?;
    // the form and header habits that fit the caller's own FASTA files best
    let frame = g.style & STYLE_FRAME;
    if let Some(given) = input.fna.or(input.faa) {
        let (recs, _) = read_fasta_records(given)?;
        let prot = input.fna.is_none();
        let given_heads: std::collections::HashSet<&[u8]> = recs.iter().map(|r| r.0.as_slice()).collect();
        let mut candidates: Vec<(u8, u8, String)> = (0..STYLES).map(|style| (FORM_NCBI, style, String::new())).collect();
        candidates.extend([0, STYLE_EMPTY_KEY].map(|style| (FORM_NCBI, STYLE_SITE | STYLE_EXT | style, String::new())));
        if profile == PROFILE_GFF {
            // the feature types of the gene FASTA: those whose locus tag or ID heads a record
            let keys: std::collections::HashSet<&[u8]> = recs.iter().map(|r| r.0.split(|&b| b == b' ').next().unwrap_or(&[])).collect();
            let mut types: Vec<&str> = Vec::new();
            for f in g.features() {
                let key = f.attr("locus_tag").or_else(|| f.attr("ID")).map(unescape).unwrap_or_default();
                if f.ftype != "CDS" && keys.contains(key.as_bytes()) && !types.contains(&f.ftype.as_str()) {
                    types.push(&f.ftype);
                }
            }
            let types = if prot { String::new() } else { types.join(",") };
            candidates.extend([(FORM_LOCUS, 0, types), (FORM_ID, 0, String::new()), (FORM_PRODIGAL, 0, String::new())]);
        }
        let given_texts: std::collections::HashSet<(Vec<u8>, Vec<u8>)> = recs.iter().map(|r| split_head(&r.0, true)).collect();
        let mut best = ((usize::MAX, 0), 0);
        for (i, (form, style, types)) in candidates.iter().enumerate() {
            (g.form, g.style, g.ffn_types) = (*form, style | frame, types.clone());
            let misses = if g.form == FORM_NCBI {
                // by their text first: with records in another order, their numbers differ
                let feats: Vec<&Feature> = g.features().collect();
                let (mut text, mut whole) = (0, 0);
                let heads = ncbi_heads(&g, &feats, contigs)?;
                for (i, (_, (name, tags))) in heads.iter().enumerate() {
                    let name = if prot { name.replacen("_cds_", "_prot_", 1) } else { name.clone() };
                    whole += !given_heads.contains(format!("{name}{}{tags}", i + 1).as_bytes()) as usize;
                    text += !given_texts.contains(&(name.into_bytes(), tags.clone().into_bytes())) as usize;
                }
                (text + recs.len().abs_diff(heads.len()), whole)
            } else {
                let (fna, faa) = rule_records(&g, contigs, !prot, prot)?;
                let heads = if prot { faa } else { fna };
                let n = heads.iter().filter(|h| !given_heads.contains(h.0.as_slice())).count() + recs.len().abs_diff(heads.len());
                (n, n)
            };
            if misses < best.0 {
                best = (misses, i);
            }
        }
        let (form, style, types) = candidates.swap_remove(best.1);
        (g.form, g.style, g.ffn_types) = (form, style | frame, types);
    } else if profile == PROFILE_GFF {
        let (form, types, widths) = guess_form(&g);
        (g.form, g.ffn_types, g.widths) = (form, types, widths);
    }
    // NCBI's own annotation of an assembly, without its FASTA files: they are those it publishes
    const BUILD: &str = "#!genome-build-accession NCBI_Assembly:";
    if let (None, FORM_NCBI, Some(of)) = (input.fna.or(input.faa), g.form, g.lines.iter().find_map(|l| if let Line::Other(s) = l { s.strip_prefix(BUILD) } else { None })) {
        g.style |= STYLE_SITE | STYLE_EXT | if of.starts_with("GCA_") { STYLE_EMPTY_KEY } else { 0 };
        g.widths = [SITE_WIDTH; 2];
    }
    if g.form == FORM_NCBI && g.style & STYLE_SITE != 0 {
        let given = [input.fna, input.faa];
        for (k, given) in given.into_iter().enumerate().filter_map(|(k, x)| Some((k, x?))) {
            let feats: Vec<&Feature> = g.features().collect();
            let mut rule = ncbi_heads(&g, &feats, contigs)?;
            if k == 1 {
                rule.iter_mut().for_each(|r| r.1 .0 = r.1 .0.replacen("_cds_", "_prot_", 1));
            }
            let heads: Vec<_> = read_fasta_records(given)?.0.iter().map(|r| split_head(&r.0, true)).collect();
            // another number of records is told below
            let Some((order, _)) = match_records(&rule, &heads).filter(|_| rule.len() == heads.len()) else { continue };
            let expected = if k == 1 && !g.order[0].is_empty() { order == g.order[0] } else { is_plain(&order, rule.len()) };
            if !expected {
                g.order[k] = order;
            }
        }
    }
    // corrections for the caller's own FASTA files
    let mut foreign_fasta = false;
    let (rule_fna, rule_faa) = rule_records(&g, contigs, true, true)?;
    for (k, (given, rule)) in [(input.fna, &rule_fna), (input.faa, &rule_faa)].into_iter().enumerate() {
        let Some(given) = given else { continue };
        let (recs, width) = read_fasta_records(given)?;
        let what = if k == 0 { "gene FASTA" } else { "protein FASTA" };
        if recs.len() != rule.len() {
            bail!("the {what} has {} records; the GFF gives {}", recs.len(), rule.len());
        }
        g.widths[k] = width;
        // records in another order (FragGeneScan, on several threads)
        let rule = match find_order(rule, &recs).filter(|_| g.style & STYLE_SITE == 0) {
            Some(order) => {
                let mut taken: Vec<Option<&Record>> = rule.iter().map(Some).collect();
                let permuted: Vec<Record> = order.iter().map(|&i| taken[i as usize].take().cloned().unwrap_or_default()).collect();
                g.order[k] = order;
                std::borrow::Cow::Owned(permuted)
            }
            None => std::borrow::Cow::Borrowed(rule),
        };
        let mut foreign = 0;
        for (i, (a, b)) in rule.iter().zip(&recs).enumerate() {
            for (part, (x, y)) in [(&a.0, &b.0), (&a.1, &b.1)].into_iter().enumerate() {
                if x != y {
                    let (pre, suf, mid) = diff(x, y);
                    // position by position, as another genetic code changes residues throughout
                    let same = x.iter().zip(y.iter()).filter(|(p, q)| p == q).count().max((pre + suf) as usize);
                    foreign += (part == 1 && same * 2 < y.len()) as usize;
                    g.fixes.push(Fix { record: i as u32, kind: (2 * k + part) as u8, pre, suf, mid });
                }
            }
        }
        foreign_fasta |= foreign * 2 > recs.len();
    }
    if let Some(given) = input.rna {
        g.style |= STYLE_EXT;
        let (recs, width) = read_fasta_records(given)?;
        let feats: Vec<&Feature> = g.features().collect();
        let mut best: Option<((usize, usize), u8, Vec<u32>)> = None;
        let mut most = 0;
        for form in [0, RNA_NO_LOCUS, RNA_ALL, RNA_ALL | RNA_NO_LOCUS].into_iter().chain((profile == PROFILE_GFF).then_some([FORM_LOCUS, FORM_ID]).into_iter().flatten()) {
            let rule = transcripts(&feats, contigs, form)?;
            most = most.max(rule.len());
            let heads: Vec<_> = recs.iter().map(|r| split_head(&r.0, form & RNA_FORM == FORM_NCBI)).collect();
            let Some((order, misses)) = match_records(&rule, &heads) else { continue };
            let misses = (misses, rule.len() - recs.len());
            if best.as_ref().is_none_or(|b| misses < b.0) {
                best = Some((misses, form, if is_plain(&order, rule.len()) { Vec::new() } else { order }));
            }
        }
        let Some((_, form, order)) = best else { bail!("the transcript FASTA has {} records; the GFF gives {most}", recs.len()) };
        if recs.is_empty() && most > 0 {
            bail!("the transcript FASTA is empty; the GFF gives {most} transcripts");
        }
        drop(feats);
        (g.rna_form, g.rna_width, g.order[2]) = (form, width, order);
        for (i, (x, y)) in rna_records(&g, contigs)?.iter().zip(&recs).enumerate() {
            for (part, (x, y)) in [(&x.0, &y.0), (&x.1, &y.1)].into_iter().enumerate().filter(|(_, (x, y))| x != y) {
                let (pre, suf, mid) = diff(x, y);
                g.fixes.push(Fix { record: i as u32, kind: 4 + part as u8, pre, suf, mid });
            }
        }
    } else if g.style & STYLE_EXT != 0 {
        g.rna_form = FORM_NCBI;
        g.rna_width = g.widths[0];
    }
    g.fixes.sort_by_key(|f| (f.kind / 2, f.record, f.kind));
    check_stored(&g, contigs)?;
    // not stored, so set after the check that what is stored reads back the same
    g.foreign_fasta = foreign_fasta;
    let files = g.render(contigs, Want::ALL)?;
    if let Some(fna) = input.fna {
        genes::first_difference("gene FASTA", fna, &files.fna)?;
    }
    if let Some(faa) = input.faa {
        genes::first_difference("protein FASTA", faa, &files.faa)?;
    }
    if let Some(rna) = input.rna {
        genes::first_difference("transcript FASTA", rna, &files.rna)?;
    }
    Ok((g, files.hash()))
}


/// Check that the CDS fit the genome: one contig and strand per CDS, a known translation table
/// (the CDS's own, else the genes table's), and a stop codon at the 3' end unless the CDS is
/// partial there or a pseudogene. With `frame`, column 8 is not the phase ([`STYLE_FRAME`]).
fn check_cds(g: &GffGenome, contigs: &[RawContig], frame: bool) -> Result<()> {
    let feats: Vec<&Feature> = g.features().collect();
    // CDS with a stop codon before their last, which only a wrong table gives in numbers: none
    // of five callers' CDS (pseudo aside) in 15 genomes had one; 83% had with table 11 for 4 or 25
    let (mut n_cds, mut stopped, mut first_stopped) = (0usize, 0usize, None);
    let recs = cds_records(&feats, frame);
    check_bases(&recs, 0, contigs)?;
    for r in recs {
        let f0 = feats[r.parts[0]];
        let id = f0.attr("ID").unwrap_or("(no ID)");
        let what = || format!("CDS {id} at {}..{}", f0.start, f0.end);
        if let Some(&i) = r.parts.iter().find(|&&i| feats[i].contig != r.contig) {
            let name = |c: u32| String::from_utf8_lossy(&contigs[c as usize].name).into_owned();
            bail!("{}: this ID is used again on another sequence ({} and {}); lines that share an ID are parts of one gene, so each gene of a genome needs its own ID", what(), name(r.contig), name(feats[i].contig));
        }
        if r.parts.iter().any(|&i| (feats[i].strand == b'-') != r.minus) {
            bail!("{}: this ID is used again on the other strand; lines that share an ID are parts of one gene, so each gene of a genome needs its own ID", what());
        }
        let table = rec_table(&feats, &r, g.table).with_context(what)?;
        let len = contigs[r.contig as usize].seq.len() as u64;
        let bases = rec_bases(&r, &contigs[r.contig as usize].seq).with_context(what)?;
        // lines that share an ID are the parts of one CDS; parts that are each a gene from start
        // codon to stop codon are genes given the same ID by mistake
        if r.iv.len() > 1 && !r.pseudo {
            let mut whole = true;
            for &part in &r.iv {
                let nt = rec_bases(&CdsRecord { iv: vec![part], ..r.clone() }, &contigs[r.contig as usize].seq).with_context(what)?;
                whole = nt.len() >= 6 && nt.len().is_multiple_of(3) && start_codons(table).iter().any(|c| c[..] == nt[..3]) && genes::ends_gene(table, [nt[nt.len() - 3], nt[nt.len() - 2], nt[nt.len() - 1]]);
                if !whole {
                    break;
                }
            }
            if whole {
                bail!("{}: {} lines share this ID, and each is a complete gene, from start codon to stop codon; give each gene its own ID", what(), r.iv.len());
            }
        }
        // two lines, one to the contig's end and one from its start: the joined parts run in
        // ascending order, which is wrong for a CDS across the origin (a spliced gene that is cut
        // off at both ends of a short contig looks the same, but says that it is partial)
        if r.iv.len() > 1 && !r.pseudo && !r.lo_partial && !r.hi_partial && r.iv[0].0 == 1 && r.iv.last().is_some_and(|&(_, e)| e == len) {
            let tail_first = |iv: &[(u64, u64)]| {
                let at = iv.windows(2).position(|w| w[1].0 > w[0].1 + 1).map_or(0, |i| i + 1);
                [&iv[at..], &iv[..at]].concat()
            };
            let turned = rec_bases(&CdsRecord { iv: tail_first(&r.iv), ..r.clone() }, &contigs[r.contig as usize].seq)?;
            let stop = |b: &[u8]| b.len() >= 3 && genes::ends_gene(table, [b[b.len() - 3], b[b.len() - 2], b[b.len() - 1]]);
            if stop(&turned) && !stop(&bases) {
                bail!("{}: crosses the origin of its sequence in two lines; write it as one line that ends past the sequence's end, as GFF3 and NCBI do", what());
            }
        }
        // a CDS whose 3' end is within two codons of its contig's end is cut off there, however
        // its caller marks it (§5.5): most callers end it at the last whole codon, FragGeneScan
        // one codon before
        let at_edge = if r.minus { r.iv.first().is_some_and(|&(s, _)| s <= 6) } else { r.iv.last().is_some_and(|&(_, e)| e + 6 > len && e <= len) };
        if !r.pseudo && !r.three_partial() && !at_edge {
            let nt = &bases[(r.phase5 as usize).min(bases.len())..];
            let code = genes::stop_code(table).context("unknown translation table")?;
            if nt.len() % 3 != 0 || nt.len() < 3 || amino(code, [nt[nt.len() - 3], nt[nt.len() - 2], nt[nt.len() - 1]]) != b'*' {
                let past = r.iv.last().map_or(0, |&(_, e)| e.saturating_sub(len));
                if (1..3).contains(&past) {
                    bail!("{} ({}): ends {past} bases past the end of its contig ({len} bases)", what(), if r.minus { '-' } else { '+' });
                }
                bail!("{} ({}): does not end in a stop codon of translation table {table}", what(), if r.minus { '-' } else { '+' });
            }
        }
        if !r.pseudo {
            n_cds += 1;
            let code = genes::genetic_code(table).context("unknown translation table")?;
            let nt = &bases[(r.phase5 as usize).min(bases.len())..];
            let codons = nt.as_chunks::<3>().0;
            let inside = codons.iter().take(codons.len().saturating_sub(1)).filter(|&&c| amino(code, c) == b'*').count();
            let excused = if inside == 0 { 0 } else { rec_attr(&feats, &r, "transl_except").map_or(0, |t| transl_excepts(&t).len()) };
            if inside > excused {
                stopped += 1;
                first_stopped.get_or_insert_with(|| (what(), table));
            }
        }
    }
    if let Some((what, table)) = first_stopped.filter(|_| stopped >= 5 && stopped * 20 > n_cds) {
        bail!("{stopped} of {n_cds} CDS have stop codons of translation table {table} inside them (first: {what}): is table {table} the genome's?");
    }
    Ok(())
}

fn replace(s: &[u8], pat: &[u8], marker: u8) -> Vec<u8> {
    let mut out = Vec::with_capacity(s.len());
    let mut i = 0;
    while i < s.len() {
        if s[i..].starts_with(pat) {
            out.push(marker);
            i += pat.len();
        } else {
            out.push(s[i]);
            i += 1;
        }
    }
    out
}

fn decode_value(s: &[u8], locus: &str, prev_locus: &str, coords: &str) -> Result<String> {
    if s == [M_SAME] {
        return Ok(prev_locus.to_string());
    }
    if s == [M_NEXT] {
        return next_tag(prev_locus).context("corrupt gene blob: locus tag");
    }
    let mut out = Vec::with_capacity(s.len() + 16);
    for &b in s {
        match b {
            M_LOCUS => out.extend_from_slice(locus.as_bytes()),
            M_COORDS => out.extend_from_slice(coords.as_bytes()),
            _ => out.push(b),
        }
    }
    String::from_utf8(out).context("corrupt gene blob: attribute value")
}

/// The locus tag after `t`: its trailing number plus one, as wide as before.
fn next_tag(t: &str) -> Option<String> {
    let digits = t.bytes().rev().take_while(|b| b.is_ascii_digit()).count();
    if digits == 0 || digits > 18 {
        return None;
    }
    let (head, num) = t.split_at(t.len() - digits);
    let v: u64 = num.parse().ok()?;
    Some(format!("{head}{:0w$}", v + 1, w = digits))
}

/// A genome to store in a blob.
pub struct BlobGenome<'a> {
    pub index: u32,
    pub genes: &'a GffGenome,
    pub hash: u64,
}

#[rustfmt::skip]
const FIXED: [&str; 28] = [
    "head", "other", "kind", "contig", "shape_dict", "shape", "start", "len", "score", "fix_rec", "fix_kind", "fix_pre", "fix_suf", "fix_mid", "end", "order",
    "child_start", "child_end", "part_gap", "part_last", "part_len", "exon", "exon_start", "exon_end", "locus_step", "id_step", "cds_step", "gene_id_step",
];
/// How many of the columns above a blob of this version has.
fn fixed_columns(version: u8) -> usize {
    match version {
        BLOB_VERSION => 15,
        BLOB_VERSION_FORMS => 16,
        _ => FIXED.len(),
    }
}
const C_HEAD: usize = 0;
const C_OTHER: usize = 1;
const C_KIND: usize = 2;
const C_CONTIG: usize = 3;
const C_SHAPE_DICT: usize = 4;
const C_SHAPE: usize = 5;
const C_START: usize = 6;
const C_LEN: usize = 7;
const C_SCORE: usize = 8;
const C_FIX_REC: usize = 9;
const C_FIX_KIND: usize = 10;
const C_FIX_PRE: usize = 11;
const C_FIX_SUF: usize = 12;
const C_FIX_MID: usize = 13;
const C_END: usize = 14;
const C_ORDER: usize = 15;
/// A line with a parent: its start from the parent's, and its end from the parent's.
const C_CHILD_START: usize = 16;
const C_CHILD_END: usize = 17;
/// An exon, or another part of its parent: the gap to the part before it, whether it goes on to
/// the parent's end, and if not, its length.
const C_PART_GAP: usize = 18;
const C_PART_LAST: usize = 19;
const C_PART_LEN: usize = 20;
/// A CDS part in an exon: how many exons on (0: in none), and what it leaves out at each end.
const C_EXON: usize = 21;
const C_EXON_START: usize = 22;
const C_EXON_END: usize = 23;
/// Steps to the numbers of locus tags, IDs and GeneIDs.
const C_LOCUS_STEP: usize = 24;
const C_ID_STEP: usize = 25;
const C_CDS_STEP: usize = 26;
const C_GENE_ID_STEP: usize = 27;
/// The columns of version 6 blobs that hold a number of values only the lines themselves tell:
/// each genome's head states it.
const COUNTED: [usize; 15] = [C_START, C_LEN, C_END, C_CHILD_START, C_CHILD_END, C_PART_GAP, C_PART_LAST, C_PART_LEN, C_EXON, C_EXON_START, C_EXON_END, C_LOCUS_STEP, C_ID_STEP, C_CDS_STEP, C_GENE_ID_STEP];
/// Attribute value columns are named `v:<key>`.
const VALUE_PREFIX: &str = "v:";

fn shape_key(f: &Feature, strand: u8, phase: u8) -> String {
    format!("{}\t{}\t{}\t{}\t{}", f.source, f.ftype, strand as char, phase as char, f.layout)
}

/// Marker bytes of version 6 blobs, besides those above: the line's start and its end; the same
/// form as the last value of this key on a line of its kind ([`Place::kind`]); a number, stored as a step in a
/// column of its own; the accession in the last `ID` of a transcript or gene, and of a CDS; the
/// last GeneID; the digits the line's locus tag ends in; and the line's place among the lines of
/// its type and parent.
const M_START: u8 = 8;
const M_END: u8 = 9;
const M_TEMPLATE: u8 = 11;
const M_NUMBER: u8 = 12;
const M_TRANSCRIPT: u8 = 14;
const M_PROTEIN: u8 = 15;
const M_GENE_ID: u8 = 16;
const M_LOCUS_NUMBER: u8 = 17;
const M_COUNT: u8 = 18;
/// In a shape: the strand of the line's parent; the phase that follows from the part before.
const AS_PREDICTED: u8 = b'=';

/// Accessions longer than this are not named by a marker, which bounds what a value can grow to.
const MAX_NAMED: usize = 256;
/// Accessions shorter than this would be found by chance.
const MIN_NAMED: usize = 4;
/// Largest step stored for a number. The accessions of proteins that many genomes share (WP_)
/// are in no order; as text, they are found again in the pack's other genomes.
const MAX_STEP: i64 = 1 << 20;

/// The integer columns of a version 6 blob whose lengths each genome's head states.
trait Ints {
    /// The next value of column `c`: `v` when storing, the stored one when reading.
    fn int(&mut self, c: usize, v: impl FnOnce() -> u64) -> Result<u64>;

    fn step(&mut self, c: usize, v: impl FnOnce() -> i64) -> Result<i64> {
        self.int(c, || genes::zigzag(v())).map(genes::unzigzag)
    }
}

struct Storing<'a>(&'a mut Vec<Vec<u64>>);

impl Ints for Storing<'_> {
    fn int(&mut self, c: usize, v: impl FnOnce() -> u64) -> Result<u64> {
        let v = v();
        self.0[c].push(v);
        Ok(v)
    }
}

/// The columns of [`COUNTED`] of one genome: where the next value of each is, and where they end.
struct Reading<'a> {
    ints: &'a [Vec<u64>],
    at: [(usize, usize); COUNTED.len()],
}

impl Ints for Reading<'_> {
    fn int(&mut self, c: usize, _: impl FnOnce() -> u64) -> Result<u64> {
        let k = COUNTED.iter().position(|&x| x == c).context("internal error: column")?;
        let (at, end) = &mut self.at[k];
        let v = self.ints[c].get(*at).filter(|_| at < end).context("corrupt gene blob: integer column")?;
        *at += 1;
        Ok(*v)
    }
}

/// How the type of a line bears on its coordinates.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Role {
    /// A stretch of its parent, from which the parent is joined.
    Exon,
    Cds,
    /// Any other part, such as a UTR.
    Part,
    /// The sequence itself.
    Sequence,
    Other,
}

fn role(ftype: &str) -> Role {
    match ftype {
        "exon" => Role::Exon,
        "CDS" => Role::Cds,
        "intron" => Role::Part,
        "region" | "contig" | "chromosome" | "scaffold" => Role::Sequence,
        t if t.contains("UTR") => Role::Part,
        _ => Role::Other,
    }
}

/// The lines of one type with the same parent.
struct Siblings {
    ty: usize,
    n: usize,
    last: (i64, i64),
    /// The phase of the next one.
    phase: u8,
}

/// A line that others name as their parent.
struct Span {
    at: (i64, i64),
    strand: u8,
    siblings: Vec<Siblings>,
    exons: Vec<(i64, i64)>,
    /// The exon after the one that held the last CDS part.
    next_exon: usize,
}

/// A line as far as its shape and its parent tell.
#[derive(Clone, Copy)]
struct Place {
    ty: usize,
    role: Role,
    parent: Option<usize>,
    strand: u8,
    /// A line that goes on with the CDS of the line before: the forms of its values are others'.
    goes_on: bool,
}

impl Place {
    /// What [`Relations::templates`] go by.
    fn kind(&self) -> usize {
        2 * self.ty + self.goes_on as usize
    }
}

/// What the lines of a gene tell of each other: the same steps are taken when a GFF is stored
/// and when it is read, each time from the lines before.
#[derive(Default)]
struct Relations {
    contig: i64,
    /// The end of the last line without a parent.
    root_end: i64,
    spans: Vec<Span>,
    by_id: HashMap<String, usize>,
    /// The parts of genes on the minus strand run from their 5' end, right to left.
    descending: bool,
    locus: String,
    /// The accession of the last transcript or gene, and of the last CDS.
    transcript: String,
    protein: String,
    gene_id: String,
    /// The last number, and its width, after each text that came before one: of locus tags, of
    /// the IDs of CDS, and of other IDs.
    numbers: [HashMap<String, (i64, usize)>; 3],
    /// The step of the last transcript's number, which that of its protein mostly takes too.
    step: i64,
    /// The last value of each key.
    last: Vec<Option<String>>,
    /// The last stored form of the values of each kind of line and key.
    templates: Vec<Vec<Vec<u8>>>,
}

const N_LOCUS: usize = 0;
const N_CDS: usize = 1;
const N_ID: usize = 2;

/// The last run of digits of `s` that is long enough to count in: where it starts and ends.
fn number_in(s: &str) -> Option<(usize, usize)> {
    let b = s.as_bytes();
    let mut end = b.len();
    while end > 0 {
        if !b[end - 1].is_ascii_digit() {
            end -= 1;
            continue;
        }
        let start = b[..end].iter().rposition(|c| !c.is_ascii_digit()).map_or(0, |i| i + 1);
        if (4..=15).contains(&(end - start)) {
            return Some((start, end));
        }
        end = start;
    }
    None
}

/// The digits after the first `GeneID:` of a `Dbxref`, if they are a plain number.
fn gene_id_in(s: &str) -> Option<(usize, usize)> {
    let start = s.find("GeneID:")? + 7;
    let n = s.as_bytes()[start..].iter().take_while(|c| c.is_ascii_digit()).count();
    ((1..=15).contains(&n) && (n == 1 || s.as_bytes()[start] != b'0')).then_some((start, start + n))
}

/// The digits a locus tag ends in.
fn locus_number(s: &str) -> Option<&str> {
    let n = s.bytes().rev().take_while(|b| b.is_ascii_digit()).count();
    (MIN_NAMED..=15).contains(&n).then(|| &s[s.len() - n..])
}

/// An ID without its `gene-`, `rna-`, `cds-` or `transcript:`.
fn accession_in(id: &str) -> &str {
    match id.find(['-', ':']) {
        Some(i) if i > 0 && id.as_bytes()[..i].iter().all(|b| b.is_ascii_lowercase()) => &id[i + 1..],
        _ => id,
    }
}

fn named(s: &str) -> bool {
    (MIN_NAMED..=MAX_NAMED).contains(&s.len())
}

fn off(what: &str) -> anyhow::Error {
    anyhow::anyhow!("corrupt gene blob: {what}")
}

/// What the values of a line may name, besides what [`Relations`] holds.
struct Naming<'a> {
    place: Place,
    locus: &'a str,
    /// Empty for the `Parent`, which is read before the coordinates.
    coords: &'a str,
    start: u64,
    end: u64,
}

impl Relations {
    fn new() -> Relations {
        Relations { descending: true, ..Default::default() }
    }

    /// Go to the line's sequence. Parents are looked for on the same sequence only.
    fn enter(&mut self, contig: i64) {
        if contig != self.contig {
            self.contig = contig;
            self.root_end = 0;
            self.spans.clear();
            self.by_id.clear();
        }
    }

    /// The line `Parent` names, or the first one it does.
    fn parent(&self, value: Option<&str>) -> Option<usize> {
        let v = value?;
        self.by_id.get(v).or_else(|| self.by_id.get(v.split(',').next()?)).copied()
    }

    fn siblings(&self, p: &Place) -> Option<&Siblings> {
        self.spans[p.parent?].siblings.iter().find(|g| g.ty == p.ty)
    }

    /// The phase a line has if it continues the part before it.
    fn phase(&self, p: &Place) -> u8 {
        match p.role {
            Role::Cds => self.siblings(p).map_or(b'0', |g| g.phase),
            _ => b'.',
        }
    }

    /// The start and end of a line, `known` when storing. A line without a parent follows the one
    /// before it. `end` gives the end that code `k` stands for (see [`GffGenome::ends`]).
    fn coords(&mut self, io: &mut impl Ints, p: &Place, known: (i64, i64), k: u32, mut end: impl FnMut(i64, u32) -> Result<i64>) -> Result<(i64, i64)> {
        let (s, e) = known;
        let Some(pi) = p.parent else {
            let k = u32::try_from(io.int(C_END, || k as u64)?).map_err(|_| off("feature"))?;
            let start = self.root_end.wrapping_add(io.step(C_START, || s.wrapping_sub(self.root_end))?);
            let end = match k {
                0 => start.wrapping_add(io.step(C_LEN, || e.wrapping_sub(s))?),
                _ => end(start, k)?,
            };
            if p.role != Role::Sequence {
                self.root_end = end;
            }
            return Ok((start, end));
        };
        let descending = self.descending && p.strand == b'-';
        let span = &mut self.spans[pi];
        let (ps, pe) = span.at;
        let gi = match span.siblings.iter().position(|g| g.ty == p.ty) {
            Some(i) => i,
            None => {
                span.siblings.push(Siblings { ty: p.ty, n: 0, last: (0, 0), phase: b'0' });
                span.siblings.len() - 1
            }
        };
        let (n, last) = (span.siblings[gi].n, span.siblings[gi].last);
        let mut at = None;
        if p.role == Role::Cds && !span.exons.is_empty() {
            // a stretch of an exon: which one, from the one after the last, and what is left out
            // at its two ends
            let (x, m) = (&span.exons, span.exons.len());
            let from = span.next_exon;
            let holds = |i: &usize| {
                let (a, b) = x[(from + i) % m];
                a <= s && e <= b
            };
            let skip = io.int(C_EXON, || (0..m).find(holds).map_or(0, |i| i as u64 + 1))?;
            if skip > 0 {
                let i = (from + (skip - 1) as usize % m) % m;
                let (a, b) = x[i];
                span.next_exon = i + 1;
                let lo = io.step(C_EXON_START, || s.wrapping_sub(a))?;
                let hi = io.step(C_EXON_END, || b.wrapping_sub(e))?;
                at = Some((a.wrapping_add(lo), b.wrapping_sub(hi)));
            }
        }
        let (start, end) = match (at, p.role) {
            (Some(at), _) => at,
            (None, Role::Exon | Role::Cds | Role::Part) => {
                // from the end of the part before it, or of the parent; on to the parent's other
                // end, or a length
                let base = match (n, descending) {
                    (0, false) => ps,
                    (0, true) => pe,
                    (_, false) => last.1.wrapping_add(1),
                    (_, true) => last.0.wrapping_sub(1),
                };
                let gap = io.step(C_PART_GAP, || if descending { base.wrapping_sub(e) } else { s.wrapping_sub(base) })?;
                let reaches = io.int(C_PART_LAST, || (if descending { s == ps } else { e == pe }) as u64)? != 0;
                let len = if reaches { 0 } else { io.step(C_PART_LEN, || e.wrapping_sub(s))? };
                match (descending, reaches) {
                    (false, _) => {
                        let start = base.wrapping_add(gap);
                        (start, if reaches { pe } else { start.wrapping_add(len) })
                    }
                    (true, _) => {
                        let end = base.wrapping_sub(gap);
                        (if reaches { ps } else { end.wrapping_sub(len) }, end)
                    }
                }
            }
            _ => {
                let lo = io.step(C_CHILD_START, || s.wrapping_sub(ps))?;
                let hi = io.step(C_CHILD_END, || pe.wrapping_sub(e))?;
                (ps.wrapping_add(lo), pe.wrapping_sub(hi))
            }
        };
        if n > 0 && p.strand == b'-' && p.role != Role::Other {
            self.descending = start < last.0;
        }
        if p.role == Role::Exon {
            span.exons.push((start, end));
        }
        let g = &mut span.siblings[gi];
        g.n += 1;
        g.last = (start, end);
        Ok((start, end))
    }

    /// Take note of a line, once all of it is known.
    fn add(&mut self, p: &Place, f: &Feature) {
        if let (Some(pi), Role::Cds) = (p.parent, p.role) {
            if let Some(g) = self.spans[pi].siblings.iter_mut().find(|g| g.ty == p.ty) {
                let len = (f.end as i64).wrapping_sub(f.start as i64).wrapping_add(1);
                let phase = if f.phase.is_ascii_digit() { (f.phase - b'0') as i64 } else { 0 };
                g.phase = b'0' + phase.wrapping_sub(len).rem_euclid(3) as u8;
            }
        }
        if p.role == Role::Exon {
            return;
        }
        if let Some(id) = f.attr("ID") {
            if !self.by_id.contains_key(id) {
                self.by_id.insert(id.to_string(), self.spans.len());
                self.spans.push(Span { at: (f.start as i64, f.end as i64), strand: f.strand, siblings: Vec::new(), exons: Vec::new(), next_exon: 0 });
            }
        }
    }

    /// The line's place among those of its type and parent, once its coordinates are known.
    fn count(&self, p: &Place) -> usize {
        self.siblings(p).map_or(0, |g| g.n)
    }

    /// Whether the line, whose coordinates are known, goes on with a CDS.
    fn goes_on(&self, p: &Place) -> bool {
        p.role == Role::Cds && self.count(p) > 1
    }

    /// Where an `ID` holds a number that no other marker stands for.
    fn fresh_number(&self, id: &str, line: &Naming) -> Option<(usize, usize)> {
        let known = |s: &str| named(s) && id.contains(s);
        if id.len() > MAX_NAMED || line.place.role == Role::Exon || known(line.locus) || known(&self.transcript) || known(&self.protein) || id.contains(line.coords) {
            return None;
        }
        number_in(id)
    }

    /// The step to number `n` of `width` digits from the last one after `head`, if it is near.
    fn step_to(&self, which: usize, head: &str, digits: &str) -> Option<i64> {
        let &(last, width) = self.numbers[which].get(head)?;
        let n: i64 = digits.parse().ok()?;
        (width == digits.len() && (n - last).abs() < MAX_STEP).then_some(n - last)
    }

    /// Take note of the number after `head`.
    fn counted(&mut self, which: usize, head: &str, digits: &str) {
        if let Ok(n) = digits.parse() {
            match self.numbers[which].get_mut(head) {
                Some(x) => *x = (n, digits.len()),
                None => {
                    self.numbers[which].insert(head.to_string(), (n, digits.len()));
                }
            }
        }
    }

    /// The number a step leads to.
    fn number_after(&self, which: usize, head: &str, step: i64) -> Result<String> {
        let &(last, width) = self.numbers[which].get(head).context("corrupt gene blob: number")?;
        let n = last.checked_add(step).filter(|&n| n >= 0).context("corrupt gene blob: number")?;
        Some(format!("{n:0width$}")).filter(|s| s.len() == width).context("corrupt gene blob: number")
    }

    fn store_locus(&mut self, io: &mut impl Ints, kind: usize, col: usize, v: &str) -> Result<Vec<u8>> {
        let out = if v == self.locus && !v.is_empty() {
            vec![M_SAME]
        } else if next_tag(&self.locus).as_deref() == Some(v) {
            vec![M_NEXT]
        } else {
            let head = locus_number(v).map(|d| (&v[..v.len() - d.len()], d));
            match head.and_then(|(head, d)| Some((head, self.step_to(N_LOCUS, head, d)?))) {
                Some((head, step)) => {
                    io.step(C_LOCUS_STEP, || step)?;
                    let same = locus_number(&self.locus).is_some_and(|d| self.locus[..self.locus.len() - d.len()] == *head);
                    let mut out = if same { Vec::new() } else { head.as_bytes().to_vec() };
                    out.push(M_NUMBER);
                    out
                }
                None => v.as_bytes().to_vec(),
            }
        };
        self.saw_locus(v);
        Ok(self.shorten(kind, col, out))
    }

    fn read_locus(&mut self, io: &mut impl Ints, kind: usize, col: usize, raw: &[u8]) -> Result<String> {
        let raw = self.form(kind, col, raw)?;
        let v = match raw.split_last() {
            Some((&M_NUMBER, head)) => {
                let head = match head {
                    [] => locus_number(&self.locus).map(|d| &self.locus[..self.locus.len() - d.len()]).context("corrupt gene blob: locus tag")?,
                    _ => std::str::from_utf8(head)?,
                };
                let step = io.step(C_LOCUS_STEP, || 0)?;
                format!("{head}{}", self.number_after(N_LOCUS, head, step)?)
            }
            _ => decode_value(&raw, "", &self.locus, "")?,
        };
        self.saw_locus(&v);
        Ok(v)
    }

    fn saw_locus(&mut self, v: &str) {
        if v == self.locus {
            return;
        }
        if let Some(d) = locus_number(v) {
            self.counted(N_LOCUS, &v[..v.len() - d.len()], d);
        }
        self.locus = v.to_string();
    }

    /// Remember a value of key `key` (column `col`), and the accession or number in it.
    fn saw(&mut self, key: &str, col: usize, v: &str, line: &Naming) {
        match key {
            "ID" => {
                let which = if line.place.role == Role::Cds { N_CDS } else { N_ID };
                if let Some((a, b)) = self.fresh_number(v, line) {
                    let step = self.step_to(which, &v[..a], &v[a..b]).unwrap_or(0);
                    self.step = if which == N_ID { step } else { 0 };
                    self.counted(which, &v[..a], &v[a..b]);
                }
                let slot = match line.place.role {
                    Role::Exon => None,
                    Role::Cds => Some(&mut self.protein),
                    _ => Some(&mut self.transcript),
                };
                if let Some(slot) = slot {
                    slot.clear();
                    slot.push_str(Some(accession_in(v)).filter(|a| named(a)).unwrap_or(""));
                }
            }
            "Dbxref" => {
                if let Some((a, b)) = gene_id_in(v).filter(|&(a, b)| v[a..b] != self.gene_id) {
                    self.gene_id = v[a..b].to_string();
                }
            }
            _ => {}
        }
        if self.last.len() <= col {
            self.last.resize(col + 1, None);
        }
        match &mut self.last[col] {
            Some(x) if x == v => {}
            Some(x) => {
                x.clear();
                x.push_str(v);
            }
            x => *x = Some(v.to_string()),
        }
    }

    fn last(&self, col: usize) -> Option<&str> {
        self.last.get(col)?.as_deref()
    }

    fn template(&mut self, kind: usize, col: usize) -> &mut Vec<u8> {
        if self.templates.len() <= kind {
            self.templates.resize(kind + 1, Vec::new());
        }
        let t = &mut self.templates[kind];
        if t.len() <= col {
            t.resize(col + 1, Vec::new());
        }
        &mut t[col]
    }

    /// A form as stored: as one byte when it is the last one of its kind.
    fn shorten(&mut self, kind: usize, col: usize, form: Vec<u8>) -> Vec<u8> {
        let t = self.template(kind, col);
        if !form.is_empty() && *t == form {
            return vec![M_TEMPLATE];
        }
        t.clone_from(&form);
        form
    }

    /// The form that `raw` stands for.
    fn form(&mut self, kind: usize, col: usize, raw: &[u8]) -> Result<Vec<u8>> {
        let t = self.template(kind, col);
        if raw != [M_TEMPLATE] {
            t.clear();
            t.extend_from_slice(raw);
        } else if t.is_empty() {
            return Err(off("value reference"));
        }
        Ok(t.clone())
    }

    /// Store a value, `others` being the ways to say that it is another one's. The form that the
    /// last line of this kind had is taken if it will do.
    fn store(&mut self, io: &mut impl Ints, key: &str, col: usize, v: &str, line: &Naming, mut others: Vec<Vec<u8>>) -> Result<Vec<u8>> {
        let kind = line.place.kind();
        let t = self.template(kind, col);
        if others.contains(t) {
            return Ok(vec![M_TEMPLATE]);
        }
        let as_before = !matches!(t.first(), None | Some(&(M_REF | M_LAST | M_GO)));
        if others.is_empty() || as_before {
            let (form, step) = self.spell(key, v, line);
            if others.is_empty() || form == *self.template(kind, col) {
                if let Some((c, step)) = step {
                    io.step(c, || step)?;
                }
                return Ok(self.shorten(kind, col, form));
            }
        }
        Ok(self.shorten(kind, col, others.swap_remove(0)))
    }

    /// A value with markers for what they can name, and the step of its number, if it has one.
    fn spell(&self, key: &str, v: &str, line: &Naming) -> (Vec<u8>, Option<(usize, i64)>) {
        let mut s = Vec::with_capacity(v.len());
        let mut number = None;
        if key == "ID" {
            let (which, c) = if line.place.role == Role::Cds { (N_CDS, C_CDS_STEP) } else { (N_ID, C_ID_STEP) };
            if let Some((a, b, step)) = self.fresh_number(v, line).and_then(|(a, b)| Some((a, b, self.step_to(which, &v[..a], &v[a..b])?))) {
                number = Some((c, if which == N_CDS { step - self.step } else { step }));
                s.extend_from_slice(&v.as_bytes()[..a]);
                s.push(M_NUMBER);
                s.extend_from_slice(&v.as_bytes()[b..]);
            }
        }
        if number.is_none() {
            let gene = if key == "Dbxref" { gene_id_in(v) } else { None };
            let marker = gene.and_then(|(a, b)| {
                if v[a..b] == self.gene_id {
                    return Some((a, b, M_GENE_ID, 0));
                }
                let step = v[a..b].parse::<i64>().ok()?.checked_sub(self.gene_id.parse::<i64>().ok()?)?;
                (step.abs() < MAX_STEP).then_some((a, b, M_NUMBER, step))
            });
            match marker {
                Some((a, b, m, step)) => {
                    if m == M_NUMBER {
                        number = Some((C_GENE_ID_STEP, step));
                    }
                    s.extend_from_slice(&v.as_bytes()[..a]);
                    s.push(m);
                    s.extend_from_slice(&v.as_bytes()[b..]);
                }
                None => s.extend_from_slice(v.as_bytes()),
            }
            let name = |s: &mut Vec<u8>, what: &str, m: u8| {
                if s.len() >= what.len() && memchr::memmem::find(s, what.as_bytes()).is_some() {
                    *s = replace(s, what.as_bytes(), m);
                }
            };
            if !line.coords.is_empty() {
                name(&mut s, line.coords, M_COORDS);
                if key == "start_range" || key == "end_range" {
                    name(&mut s, &line.start.to_string(), M_START);
                    name(&mut s, &line.end.to_string(), M_END);
                }
            }
            if line.locus.len() >= 3 {
                name(&mut s, line.locus, M_LOCUS);
            }
            if named(&self.transcript) {
                name(&mut s, &self.transcript, M_TRANSCRIPT);
            }
            if named(&self.protein) {
                name(&mut s, &self.protein, M_PROTEIN);
            }
            if let Some(d) = locus_number(line.locus) {
                name(&mut s, d, M_LOCUS_NUMBER);
            }
            if key == "ID" && line.place.parent.is_some() {
                let n = self.count(&line.place).to_string();
                if let Some(head) = s.strip_suffix(n.as_bytes()).filter(|h| h.last().is_some_and(|b| !b.is_ascii_digit())) {
                    let at = head.len();
                    s.truncate(at);
                    s.push(M_COUNT);
                }
            }
        }
        (s, number)
    }

    /// The value of a form that [`Relations::spell`] gave.
    fn read_value(&mut self, io: &mut impl Ints, key: &str, raw: &[u8], line: &Naming) -> Result<String> {
        let mut out = Vec::with_capacity(raw.len() + 24);
        for &b in raw {
            match b {
                M_LOCUS => out.extend_from_slice(line.locus.as_bytes()),
                M_COORDS => out.extend_from_slice(line.coords.as_bytes()),
                M_START => out.extend_from_slice(line.start.to_string().as_bytes()),
                M_END => out.extend_from_slice(line.end.to_string().as_bytes()),
                M_TRANSCRIPT => out.extend_from_slice(self.transcript.as_bytes()),
                M_PROTEIN => out.extend_from_slice(self.protein.as_bytes()),
                M_GENE_ID => out.extend_from_slice(self.gene_id.as_bytes()),
                M_LOCUS_NUMBER => out.extend_from_slice(locus_number(line.locus).unwrap_or("").as_bytes()),
                M_COUNT => out.extend_from_slice(self.count(&line.place).to_string().as_bytes()),
                M_NUMBER if key == "ID" => {
                    let (which, c) = if line.place.role == Role::Cds { (N_CDS, C_CDS_STEP) } else { (N_ID, C_ID_STEP) };
                    let mut step = io.step(c, || 0)?;
                    if which == N_CDS {
                        step = step.checked_add(self.step).context("corrupt gene blob: number")?;
                    }
                    let n = self.number_after(which, std::str::from_utf8(&out)?, step)?;
                    out.extend_from_slice(n.as_bytes());
                }
                M_NUMBER if key == "Dbxref" => {
                    let step = io.step(C_GENE_ID_STEP, || 0)?;
                    let n = self.gene_id.parse::<i64>().ok().and_then(|n| n.checked_add(step)).filter(|&n| n >= 0).context("corrupt gene blob: number")?;
                    out.extend_from_slice(n.to_string().as_bytes());
                }
                0..0x20 => return Err(off("attribute value")),
                _ => out.push(b),
            }
        }
        String::from_utf8(out).context("corrupt gene blob: attribute value")
    }
}


/// The `seqid:start..end` of a feature, which NCBI's IDs of regions and other features hold.
fn coords_of(name: &[u8], f: &Feature) -> String {
    format!("{}:{}..{}", String::from_utf8_lossy(name), f.start, f.end)
}

/// Write a gene blob of the generic profile. `names` gives each genome's contig names, which
/// the coordinate marker needs.
pub fn encode_packed(genomes: &[PackedGenome], profile: u8, at_once: usize) -> Result<Vec<u8>> {
    let (names_out, raws) = merge_columns(genomes.iter().map(|g| Columns::read(&zstd::bulk::decompress(&g.columns, g.raw_len)?)))?;
    let mut w = Writer::new();
    w.fixed(genes::GENE_MAGIC);
    w.u8(BLOB_VERSION_RELATIONS);
    w.u8(profile);
    w.uvar(genomes.len() as u64);
    for g in genomes {
        w.uvar(g.index as u64);
        w.uvar(g.n_contigs as u64);
        w.uvar(g.n_lines as u64);
        w.uvar(g.n_genes as u64);
        w.u64le(g.hash);
    }
    let frames = genes::compress_columns(&raws, at_once)?;
    w.uvar(raws.len() as u64);
    for ((name, raw), z) in names_out.iter().zip(&raws).zip(&frames) {
        w.str(name);
        w.uvar(raw.len() as u64);
        w.uvar(z.len() as u64);
    }
    for z in &frames {
        w.fixed(z);
    }
    Ok(w.buf)
}

/// [`encode_packed`] for genomes at hand, with the names of their sequences.
pub fn encode_blob(genomes: &[BlobGenome], names: &[Vec<Vec<u8>>], profile: u8) -> Result<Vec<u8>> {
    if genomes.len() != names.len() {
        bail!("contig names missing");
    }
    let packed = genomes.iter().zip(names).map(|(g, n)| PackedGenome::new(g.index, g.genes, g.hash, n)).collect::<Result<Vec<_>>>()?;
    encode_packed(&packed, profile, rayon::current_num_threads())
}

/// Check that the stored form of `g` gives it back: the columns of a blob holding only it are
/// read back, without compressing them, and compared.
pub fn check_stored(g: &GffGenome, contigs: &[RawContig]) -> Result<()> {
    let names: Vec<Vec<u8>> = contigs.iter().map(|c| c.name.clone()).collect();
    let (cols, raws) = merge_columns(std::iter::once(columns_of(g, &names)))?;
    let entry = Entry { index: 0, contigs: contigs.len() as u32, lines: g.lines.len() as u64, genes: 0, hash: 0 };
    let back = GffBlob::from_columns(PROFILE_NCBI, BLOB_VERSION_RELATIONS, vec![entry], &cols, raws).and_then(|b| b.genome(0, contigs)).context("internal error: the stored genes cannot be read back")?;
    if back != *g {
        let line = back.lines.iter().zip(&g.lines).position(|(a, b)| a != b).map_or(String::new(), |i| format!(" (line {})", i + 1));
        bail!("internal error: the stored genes do not give the GFF back{line}");
    }
    Ok(())
}

/// The columns of one genome's genes, with its own shape and key numbering: what
/// [`merge_columns`] joins into the columns of a blob.
#[derive(Default)]
struct Columns {
    head: Vec<u8>,
    other: Vec<u8>,
    score: Vec<u8>,
    /// The distinct shapes, in the order they appear.
    shapes: Vec<String>,
    /// The integer columns by their place in [`FIXED`] (empty for the columns that are not).
    ints: Vec<Vec<u64>>,
    fix_mid: Vec<u8>,
    /// The attribute keys in the order they appear, each with its values.
    keys: Vec<(String, Vec<u8>)>,
}

fn columns_of(g: &GffGenome, names: &[Vec<u8>]) -> Result<Columns> {
    let mut head = Writer::new();
    let mut fix_mid = Writer::new();
    let mut c = Columns { ints: vec![Vec::new(); FIXED.len()], ..Default::default() };
    let ints = &mut c.ints;
    let mut shape_ids: HashMap<String, u64> = HashMap::new();
    let mut key_ids: HashMap<&str, usize> = HashMap::new();
    head.u8(g.final_newline as u8);
    head.uvar(g.table as u64);
    head.uvar(g.ptable as u64);
    head.u8(g.widths[0]);
    head.u8(g.widths[1]);
    head.u8(g.style);
    head.uvar(g.fixes.len() as u64);
    head.u8(g.form);
    head.u8(g.trailer);
    head.u8(g.trailer_how);
    head.str(&g.ffn_types);
    let ext = g.style & STYLE_EXT != 0;
    for (k, o) in g.order.iter().enumerate() {
        if k == 2 {
            if !ext {
                break;
            }
            head.u8(g.rna_form);
            head.u8(g.rna_width);
        }
        head.uvar(o.len() as u64);
        // records mostly follow each other: as steps from the one after the last
        let mut next = 0i64;
        ints[C_ORDER].extend(o.iter().map(|&x| match ext {
            true => genes::zigzag(x as i64 - std::mem::replace(&mut next, x as i64 + 1)),
            false => x as u64,
        }));
    }
    if g.ends.len() != g.features().count() {
        bail!("end codes missing");
    }
    let mut fi = 0usize;
    let mut rel = Relations::new();
    let mut types: HashMap<&str, usize> = HashMap::new();
    for l in &g.lines {
        let f = match l {
            Line::Other(s) => {
                ints[C_KIND].push(1);
                c.other.extend_from_slice(s.as_bytes());
                c.other.push(b'\n');
                continue;
            }
            Line::Feature(f) => f,
        };
        ints[C_KIND].push(0);
        ints[C_CONTIG].push(genes::zigzag(f.contig as i64 - rel.contig));
        rel.enter(f.contig as i64);
        let next = types.len();
        let mut place = Place { ty: *types.entry(&f.ftype).or_insert(next), role: role(&f.ftype), parent: rel.parent(f.attr("Parent")), strand: f.strand, goes_on: false };
        let strand = if place.parent.is_some_and(|p| rel.spans[p].strand == f.strand) { AS_PREDICTED } else { f.strand };
        let phase = if rel.phase(&place) == f.phase { AS_PREDICTED } else { f.phase };
        let sk = shape_key(f, strand, phase);
        let next = shape_ids.len() as u64;
        ints[C_SHAPE].push(*shape_ids.entry(sk).or_insert_with_key(|sk| {
            c.shapes.push(sk.clone());
            next
        }));
        c.score.extend_from_slice(f.score.as_bytes());
        c.score.push(b'\n');
        let cols: Vec<usize> = f
            .keys()
            .map(|key| match key_ids.get(key) {
                Some(&k) => k,
                None => {
                    key_ids.insert(key, c.keys.len());
                    c.keys.push((key.to_string(), Vec::new()));
                    c.keys.len() - 1
                }
            })
            .collect();
        if let Some(i) = f.values.iter().position(|v| v.bytes().any(|b| b < 0x20)) {
            bail!("control character in attribute {}", f.keys().nth(i).unwrap_or(""));
        }
        let mut stored: Vec<Vec<u8>> = vec![Vec::new(); cols.len()];
        // the locus tag and the parent first: the coordinates go by the parent's
        let (li, pi) = (f.keys().position(|k| k == "locus_tag"), f.keys().position(|k| k == "Parent"));
        if let Some(j) = li {
            stored[j] = rel.store_locus(&mut Storing(ints), place.kind(), cols[j], &f.values[j])?;
        }
        let locus = li.map_or("", |j| f.values[j].as_str());
        if let Some(j) = pi {
            let line = Naming { place, locus, coords: "", start: 0, end: 0 };
            let v = f.values[j].as_str();
            let others = if v.len() >= 2 && rel.last(cols[j]) == Some(v) { vec![vec![M_LAST]] } else { Vec::new() };
            stored[j] = rel.store(&mut Storing(ints), "Parent", cols[j], v, &line, others)?;
            rel.saw("Parent", cols[j], v, &line);
        }
        rel.coords(&mut Storing(ints), &place, (f.start as i64, f.end as i64), g.ends[fi], |_, _| Ok(f.end as i64))?;
        place.goes_on = rel.goes_on(&place);
        fi += 1;
        let coords = coords_of(names.get(f.contig as usize).context("contig out of range")?, f);
        let line = Naming { place, locus, coords: &coords, start: f.start, end: f.end };
        let go = ontology_term(f);
        for (i, (key, v)) in f.keys().zip(&f.values).enumerate() {
            if Some(i) == li || Some(i) == pi {
                continue;
            }
            // a reference never points at an Ontology_term, which is filled in last
            let refable = |j: usize| f.keys().nth(j) != Some("Ontology_term");
            let mut others = Vec::new();
            if let Some(j) = f.values[..i].iter().position(|x| x == v).filter(|&j| v.len() >= 2 && j < 0xc0 && refable(j)) {
                others.push(vec![M_REF, j as u8 + REF_BASE]);
            }
            if key == "Ontology_term" {
                // read last of all, so it is not looked for on the lines before
                if go.as_deref() == Some(v.as_str()) {
                    others.push(vec![M_GO]);
                }
            } else if v.len() >= 2 && rel.last(cols[i]) == Some(v.as_str()) {
                others.push(vec![M_LAST]);
            }
            stored[i] = rel.store(&mut Storing(ints), key, cols[i], v, &line, others)?;
            rel.saw(key, cols[i], v, &line);
        }
        for (&k, s) in cols.iter().zip(&stored) {
            c.keys[k].1.extend_from_slice(s);
            c.keys[k].1.push(b'\n');
        }
        rel.add(&place, f);
    }
    for k in COUNTED {
        head.uvar(ints[k].len() as u64);
    }
    let mut prev_rec = 0i64;
    for fx in &g.fixes {
        ints[C_FIX_REC].push(genes::zigzag(fx.record as i64 - prev_rec));
        prev_rec = fx.record as i64;
        ints[C_FIX_KIND].push(fx.kind as u64);
        ints[C_FIX_PRE].push(fx.pre as u64);
        ints[C_FIX_SUF].push(fx.suf as u64);
        fix_mid.bytes(&fx.mid);
    }
    c.head = head.buf;
    c.fix_mid = fix_mid.buf;
    Ok(c)
}

impl Columns {
    fn write(&self) -> Vec<u8> {
        let mut w = Writer::new();
        for b in [&self.head, &self.other, &self.score, &self.fix_mid] {
            w.bytes(b);
        }
        w.uvar(self.shapes.len() as u64);
        self.shapes.iter().for_each(|s| w.str(s));
        for col in &self.ints {
            w.uvar(col.len() as u64);
            col.iter().for_each(|&x| w.uvar(x));
        }
        w.uvar(self.keys.len() as u64);
        for (k, v) in &self.keys {
            w.str(k);
            w.bytes(v);
        }
        w.buf
    }

    fn read(raw: &[u8]) -> Result<Columns> {
        let mut r = Reader::new(raw);
        let (head, other, score, fix_mid) = (r.bytes()?.to_vec(), r.bytes()?.to_vec(), r.bytes()?.to_vec(), r.bytes()?.to_vec());
        let shapes = (0..r.count(1)?).map(|_| r.str()).collect::<Result<_>>()?;
        let mut ints = Vec::with_capacity(FIXED.len());
        for _ in 0..FIXED.len() {
            ints.push((0..r.count(1)?).map(|_| r.uvar()).collect::<Result<_>>()?);
        }
        let keys = (0..r.count(2)?).map(|_| Ok((r.str()?, r.bytes()?.to_vec()))).collect::<Result<_>>()?;
        Ok(Columns { head, other, score, shapes, ints, fix_mid, keys })
    }
}

/// The genes of one genome, ready to be stored: its columns, compressed. A blob holds the
/// genomes of a whole pack, and this is what each takes in memory until the last one is
/// checked: some 0.2 MB for *E. coli*, where its parsed lines take 20 MB (review E18).
pub struct PackedGenome {
    pub index: u32,
    pub hash: u64,
    n_contigs: usize,
    n_lines: usize,
    n_genes: usize,
    columns: Vec<u8>,
    raw_len: usize,
}

impl PackedGenome {
    /// `names` are the names of the genome's sequences.
    pub fn new(index: u32, genes: &GffGenome, hash: u64, names: &[Vec<u8>]) -> Result<PackedGenome> {
        let raw = columns_of(genes, names)?.write();
        Ok(PackedGenome { index, hash, n_contigs: names.len(), n_lines: genes.lines.len(), n_genes: genes.n_genes(), columns: zstd::bulk::compress(&raw, 1)?, raw_len: raw.len() })
    }
}

/// The columns of a blob: those of its genomes one after another, with one numbering of the
/// shapes and keys, both in the order they first appear.
fn merge_columns(genomes: impl Iterator<Item = Result<Columns>>) -> Result<(Vec<String>, Vec<Vec<u8>>)> {
    let mut all = Columns { ints: vec![Vec::new(); FIXED.len()], ..Default::default() };
    let mut shape_ids: HashMap<String, u64> = HashMap::new();
    let mut key_ids: HashMap<String, usize> = HashMap::new();
    let mut shape_dict = Writer::new();
    for g in genomes {
        let mut g = g?;
        all.head.append(&mut g.head);
        all.other.append(&mut g.other);
        all.score.append(&mut g.score);
        all.fix_mid.append(&mut g.fix_mid);
        let ids: Vec<u64> = g
            .shapes
            .into_iter()
            .map(|s| {
                let next = shape_ids.len() as u64;
                *shape_ids.entry(s).or_insert_with_key(|s| {
                    shape_dict.str(s);
                    next
                })
            })
            .collect();
        for x in &mut g.ints[C_SHAPE] {
            *x = *ids.get(*x as usize).context("shape out of range")?;
        }
        for (a, b) in all.ints.iter_mut().zip(&mut g.ints) {
            a.append(b);
        }
        for (k, mut v) in g.keys {
            let i = *key_ids.entry(k).or_insert_with_key(|k| {
                all.keys.push((k.clone(), Vec::new()));
                all.keys.len() - 1
            });
            all.keys[i].1.append(&mut v);
        }
    }
    let mut names_out: Vec<String> = FIXED.iter().map(|s| s.to_string()).collect();
    let mut raws: Vec<Vec<u8>> = (0..FIXED.len())
        .map(|c| match c {
            C_HEAD => std::mem::take(&mut all.head),
            C_OTHER => std::mem::take(&mut all.other),
            C_SHAPE_DICT => std::mem::take(&mut shape_dict.buf),
            C_SCORE => std::mem::take(&mut all.score),
            C_FIX_MID => std::mem::take(&mut all.fix_mid),
            _ => genes::planes(&std::mem::take(&mut all.ints[c])),
        })
        .collect();
    for (k, v) in all.keys {
        names_out.push(format!("{VALUE_PREFIX}{k}"));
        raws.push(v);
    }
    Ok((names_out, raws))
}

/// One genome in a blob's directory.
#[derive(Clone, Copy, Debug)]
pub struct Entry {
    pub index: u32,
    pub contigs: u32,
    pub lines: u64,
    pub genes: u32,
    pub hash: u64,
}

/// Where a genome's data starts in each column.
#[derive(Clone, Debug, Default)]
struct Cursor {
    head: usize,
    other: usize,
    line: usize,
    feat: usize,
    len: usize,
    score: usize,
    fix: usize,
    fix_mid: usize,
    order: usize,
    vals: Vec<usize>,
    /// Version 6: in each column of [`COUNTED`].
    counted: [usize; COUNTED.len()],
}

/// A decoded gene blob of the generic profile.
pub struct GffBlob {
    pub profile: u8,
    version: u8,
    /// Columns before the value columns.
    nfixed: usize,
    pub entries: Vec<Entry>,
    raws: Vec<Vec<u8>>,
    ints: Vec<Vec<u64>>,
    shapes: Vec<(String, String, u8, u8, String)>,
    /// For each shape, the value column of each of its keys.
    shape_cols: Vec<Vec<usize>>,
    /// The attribute keys, by value column.
    keys: Vec<String>,
    /// For each shape, a number for its feature type.
    shape_types: Vec<usize>,
    starts: Vec<Cursor>,
}

/// What the `head` column holds of a genome: the genome without its lines, and how many
/// corrections and record numbers it has in their columns.
struct GenomeHead {
    genome: GffGenome,
    n_fix: u64,
    n_order: [u64; 3],
    /// Version 6: how many values it has in each column of [`COUNTED`].
    counted: [u64; COUNTED.len()],
}

fn read_head(h: &mut Reader, version: u8) -> Result<GenomeHead> {
    let mut g = GffGenome { final_newline: h.u8()? != 0, table: h.u32()?, ptable: h.u32()?, ..Default::default() };
    g.widths = [h.u8()?, h.u8()?];
    g.style = h.u8()?;
    let known = match version {
        BLOB_VERSION => STYLES - 1,
        BLOB_VERSION_FORMS => (STYLES - 1) | STYLE_FRAME,
        _ => (STYLES - 1) | STYLE_FRAME | STYLE_SITE | STYLE_EXT,
    };
    if g.style & !known != 0 {
        bail!("corrupt gene blob: style");
    }
    let n_fix = h.uvar()?;
    let mut n_order = [0; 3];
    if version != BLOB_VERSION {
        g.form = h.u8()?;
        g.trailer = h.u8()?;
        g.trailer_how = h.u8()?;
        if g.trailer_how > (TRAILER_FULL | TRAILER_N | TRAILER_UNWRAPPED | TRAILER_NO_NEWLINE) {
            bail!("corrupt gene blob: FASTA section");
        }
        g.ffn_types = h.str()?;
        if g.form >= FORMS {
            bail!("corrupt gene blob: FASTA form");
        }
        n_order[0] = h.uvar()?;
        n_order[1] = h.uvar()?;
        if g.style & STYLE_EXT != 0 {
            g.rna_form = h.u8()?;
            g.rna_width = h.u8()?;
            if g.rna_form & RNA_FORM > FORM_ID || g.rna_form & !(RNA_FORM | RNA_NO_LOCUS | RNA_ALL) != 0 {
                bail!("corrupt gene blob: transcript form");
            }
            n_order[2] = h.uvar()?;
        }
    }
    let mut counted = [0; COUNTED.len()];
    if version == BLOB_VERSION_RELATIONS {
        for n in &mut counted {
            *n = h.uvar()?;
        }
    }
    Ok(GenomeHead { genome: g, n_fix, n_order, counted })
}

fn next_line<'a>(data: &'a [u8], pos: &mut usize) -> Result<&'a [u8]> {
    let rest = data.get(*pos..).context("corrupt gene blob: text column")?;
    let n = memchr::memchr(b'\n', rest).context("corrupt gene blob: text column")?;
    *pos += n + 1;
    Ok(&rest[..n])
}

impl GffBlob {
    /// Parse a blob whose magic and version 2 the caller has checked.
    pub fn parse(bytes: &[u8]) -> Result<GffBlob> {
        let mut r = Reader::new(bytes);
        if r.fixed(4).ok() != Some(&genes::GENE_MAGIC[..]) {
            bail!("not a gene blob of the generic profile");
        }
        let version = r.u8()?;
        if !matches!(version, BLOB_VERSION | BLOB_VERSION_FORMS | BLOB_VERSION_RELATIONS) {
            bail!("not a gene blob of the generic profile");
        }
        let nfixed = fixed_columns(version);
        let profile = r.u8()?;
        if !is_generic(profile) {
            bail!("unknown gene profile {profile}");
        }
        let n = r.count(12)?;
        let mut entries = Vec::with_capacity(n);
        for _ in 0..n {
            entries.push(Entry { index: r.u32()?, contigs: r.u32()?, lines: r.uvar()?, genes: r.u32()?, hash: r.u64le()? });
        }
        let n_cols = r.count(3)?;
        if n_cols < nfixed {
            bail!("corrupt gene blob: {n_cols} columns");
        }
        let mut dir = Vec::with_capacity(n_cols);
        for c in 0..n_cols {
            let name = r.str()?;
            let fits = match FIXED[..nfixed].get(c) {
                Some(&f) => name == f,
                None => name.starts_with(VALUE_PREFIX),
            };
            if !fits {
                bail!("corrupt gene blob: column {name}");
            }
            dir.push((name, r.uvar()?, r.uvar()?));
        }
        let mut raws = Vec::with_capacity(n_cols);
        for (_, raw_len, len) in &dir {
            if *raw_len > 1 << 34 || *len > r.remaining() as u64 {
                bail!("corrupt gene blob: column length");
            }
            // grown as the frame expands, not reserved from a length the blob states
            let mut out = Vec::new();
            zstd::stream::read::Decoder::new(r.fixed(*len as usize)?)?.take(raw_len + 1).read_to_end(&mut out)?;
            if out.len() as u64 != *raw_len {
                bail!("corrupt gene blob: column length");
            }
            raws.push(out);
        }
        if !r.is_empty() {
            bail!("trailing bytes in gene blob");
        }
        let names: Vec<String> = dir.into_iter().map(|d| d.0).collect();
        GffBlob::from_columns(profile, version, entries, &names, raws)
    }

    /// A blob from its directory and decompressed columns.
    fn from_columns(profile: u8, version: u8, entries: Vec<Entry>, names: &[String], raws: Vec<Vec<u8>>) -> Result<GffBlob> {
        let n = entries.len();
        let nfixed = fixed_columns(version);
        let keys: Vec<String> = names.iter().filter_map(|c| c.strip_prefix(VALUE_PREFIX)).map(str::to_string).collect();
        if names.len() != raws.len() || keys.len() + nfixed != raws.len() {
            bail!("corrupt gene blob: columns");
        }
        let mut ints = vec![Vec::new(); FIXED.len()];
        for c in 0..nfixed {
            if ![C_HEAD, C_OTHER, C_SHAPE_DICT, C_SCORE, C_FIX_MID].contains(&c) {
                ints[c] = genes::unplanes(&raws[c])?;
            }
        }
        let key_ids: HashMap<&str, usize> = keys.iter().enumerate().map(|(i, k)| (k.as_str(), i)).collect();
        let mut shapes = Vec::new();
        let mut shape_cols = Vec::new();
        let mut d = Reader::new(&raws[C_SHAPE_DICT]);
        while !d.is_empty() {
            let s = d.str()?;
            let f: Vec<&str> = s.splitn(5, '\t').collect();
            if f.len() != 5 || f[2].len() != 1 || f[3].len() != 1 {
                bail!("corrupt gene blob: shape");
            }
            shape_cols.push(layout_keys(f[4]).map(|k| key_ids.get(k).copied().context("corrupt gene blob: attribute key without a column")).collect::<Result<Vec<_>>>()?);
            shapes.push((f[0].to_string(), f[1].to_string(), f[2].as_bytes()[0], f[3].as_bytes()[0], f[4].to_string()));
        }
        // where each genome starts in each column
        let mut starts = Vec::with_capacity(n);
        let mut cur = Cursor { vals: vec![0; keys.len()], ..Default::default() };
        let mut h = Reader::new(&raws[C_HEAD]);
        for e in &entries {
            cur.head = h.pos();
            starts.push(cur.clone());
            let head = read_head(&mut h, version)?;
            let n_fix = usize::try_from(head.n_fix).ok().filter(|&n| n <= ints[C_FIX_REC].len()).context("corrupt gene blob: corrections")?;
            for k in head.n_order {
                let k = usize::try_from(k).ok().filter(|&k| k <= ints[C_ORDER].len()).context("corrupt gene blob: record order")?;
                cur.order = cur.order.checked_add(k).context("corrupt gene blob: record order")?;
            }
            for ((at, n), c) in cur.counted.iter_mut().zip(head.counted).zip(COUNTED) {
                *at = usize::try_from(n).ok().and_then(|n| at.checked_add(n)).filter(|&x| x <= ints[c].len()).context("corrupt gene blob: line counts")?;
            }
            let end = cur.line.checked_add(e.lines as usize).filter(|&x| x <= ints[C_KIND].len()).context("corrupt gene blob: line counts")?;
            for li in cur.line..end {
                if ints[C_KIND][li] == 1 {
                    next_line(&raws[C_OTHER], &mut cur.other)?;
                } else {
                    let s = *ints[C_SHAPE].get(cur.feat).context("corrupt gene blob: shapes")? as usize;
                    for &k in shape_cols.get(s).context("corrupt gene blob: shape index")? {
                        next_line(&raws[nfixed + k], &mut cur.vals[k])?;
                    }
                    next_line(&raws[C_SCORE], &mut cur.score)?;
                    if version != BLOB_VERSION_RELATIONS && *ints[C_END].get(cur.feat).context("corrupt gene blob: ends")? == 0 {
                        cur.len += 1;
                    }
                    cur.feat += 1;
                }
            }
            cur.line = end;
            let mut m = Reader::new(raws[C_FIX_MID].get(cur.fix_mid..).context("corrupt gene blob: corrections")?);
            for _ in 0..n_fix {
                m.bytes()?;
            }
            cur.fix_mid += m.pos();
            cur.fix += n_fix;
        }
        let coords = match version {
            BLOB_VERSION_RELATIONS => COUNTED.iter().zip(cur.counted).all(|(&c, n)| ints[c].len() == n),
            _ => [C_START, C_END].iter().all(|&c| ints[c].len() == cur.feat) && ints[C_LEN].len() == cur.len,
        };
        let ok = cur.line == ints[C_KIND].len()
            && coords
            && [C_CONTIG, C_SHAPE].iter().all(|&c| ints[c].len() == cur.feat)
            && [C_FIX_REC, C_FIX_KIND, C_FIX_PRE, C_FIX_SUF].iter().all(|&c| ints[c].len() == cur.fix)
            && ints[C_ORDER].len() == cur.order;
        if !ok {
            bail!("corrupt gene blob: column lengths do not match its directory");
        }
        let mut types: HashMap<&str, usize> = HashMap::new();
        let shape_types = shapes
            .iter()
            .map(|(_, t, ..): &(String, String, u8, u8, String)| {
                let next = types.len();
                *types.entry(t).or_insert(next)
            })
            .collect();
        Ok(GffBlob { profile, version, nfixed, entries, raws, ints, shapes, shape_cols, keys, shape_types, starts })
    }

    pub fn slot_of(&self, index: u32) -> Option<usize> {
        self.entries.iter().position(|e| e.index == index)
    }

    /// The genes of the genome in `slot`, whose contigs are `contigs`.
    pub fn genome(&self, slot: usize, contigs: &[RawContig]) -> Result<GffGenome> {
        let e = self.entries.get(slot).context("gene blob slot out of range")?;
        if contigs.len() != e.contigs as usize {
            bail!("the genes are of a genome with {} contigs; this one has {}", e.contigs, contigs.len());
        }
        let mut c = self.starts[slot].clone();
        let mut h = Reader::new(&self.raws[C_HEAD][c.head..]);
        let GenomeHead { genome: mut g, n_fix, n_order, counted } = read_head(&mut h, self.version)?;
        let n_fix = usize::try_from(n_fix).ok().filter(|&n| n <= self.ints[C_FIX_REC].len()).context("corrupt gene blob: corrections")?;
        let ext = g.style & STYLE_EXT != 0;
        for (order, n) in g.order.iter_mut().zip(n_order) {
            let o = self.ints[C_ORDER].get(c.order..c.order.saturating_add(n as usize)).context("corrupt gene blob: record order")?;
            let mut next = 0i64;
            for &x in o {
                let v = if ext { u32::try_from(next.wrapping_add(genes::unzigzag(x))) } else { u32::try_from(x) };
                let v = v.map_err(|_| anyhow::anyhow!("corrupt gene blob: record order"))?;
                next = v as i64 + 1;
                order.push(v);
            }
            c.order += n as usize;
        }
        if self.version == BLOB_VERSION_RELATIONS {
            self.related_lines(&mut g, &mut c, e.lines as usize, counted, contigs)?;
        } else {
            self.lines(&mut g, &mut c, e.lines as usize, contigs)?;
        }
        let mut m = Reader::new(&self.raws[C_FIX_MID][c.fix_mid..]);
        let mut prev = 0i64;
        for k in c.fix..c.fix + n_fix {
            let record = prev.checked_add(genes::unzigzag(self.ints[C_FIX_REC][k])).context("corrupt gene blob: corrections")?;
            prev = record;
            g.fixes.push(Fix {
                record: u32::try_from(record).map_err(|_| anyhow::anyhow!("corrupt gene blob: correction"))?,
                kind: self.ints[C_FIX_KIND][k] as u8,
                pre: self.ints[C_FIX_PRE][k] as u32,
                suf: self.ints[C_FIX_SUF][k] as u32,
                mid: m.bytes()?.to_vec(),
            });
        }
        Ok(g)
    }

    /// The lines of a genome in a blob of version 6.
    fn related_lines(&self, g: &mut GffGenome, c: &mut Cursor, n: usize, counted: [u64; COUNTED.len()], contigs: &[RawContig]) -> Result<()> {
        let bad = || off("feature");
        let mut io = Reading { ints: &self.ints, at: std::array::from_fn(|i| (c.counted[i], c.counted[i].saturating_add(counted[i] as usize))) };
        let mut rel = Relations::new();
        for li in c.line..c.line + n {
            if self.ints[C_KIND][li] == 1 {
                let s = next_line(&self.raws[C_OTHER], &mut c.other)?;
                g.lines.push(Line::Other(String::from_utf8(s.to_vec()).context("corrupt gene blob: text")?));
                continue;
            }
            let i = c.feat;
            c.feat += 1;
            let contig = u32::try_from(rel.contig.wrapping_add(genes::unzigzag(self.ints[C_CONTIG][i]))).ok().filter(|&x| (x as usize) < contigs.len()).ok_or_else(bad)?;
            rel.enter(contig as i64);
            let si = self.ints[C_SHAPE][i] as usize;
            let (source, ftype, strand, phase, layout) = self.shapes.get(si).ok_or_else(bad)?;
            let cols = &self.shape_cols[si];
            let raw: Vec<&[u8]> = cols.iter().map(|&k| next_line(&self.raws[self.nfixed + k], &mut c.vals[k])).collect::<Result<_>>()?;
            let mut values = vec![String::new(); cols.len()];
            let key = |j: usize| self.keys[cols[j]].as_str();
            let mut place = Place { ty: self.shape_types[si], role: role(ftype), parent: None, strand: *strand, goes_on: false };
            let (li, pi) = ((0..cols.len()).find(|&j| key(j) == "locus_tag"), (0..cols.len()).find(|&j| key(j) == "Parent"));
            if let Some(j) = li {
                values[j] = rel.read_locus(&mut io, place.kind(), cols[j], raw[j])?;
            }
            let locus = li.map_or(String::new(), |j| values[j].clone());
            if let Some(j) = pi {
                let line = Naming { place, locus: &locus, coords: "", start: 0, end: 0 };
                let form = rel.form(place.kind(), cols[j], raw[j])?;
                values[j] = match form[..] {
                    [M_LAST] => rel.last(cols[j]).ok_or_else(|| off("value reference"))?.to_string(),
                    _ => rel.read_value(&mut io, "Parent", &form, &line)?,
                };
                rel.saw("Parent", cols[j], &values[j], &line);
                place.parent = rel.parent(Some(&values[j]));
            }
            if *strand == AS_PREDICTED {
                place.strand = rel.spans[place.parent.ok_or_else(bad)?].strand;
            }
            let phase = if *phase == AS_PREDICTED { rel.phase(&place) } else { *phase };
            let mut k_end = 0;
            let (start, end) = rel.coords(&mut io, &place, (0, 0), 0, |start, k| {
                k_end = k;
                Ok(end_from_code(&contigs[contig as usize].seq, u64::try_from(start)?, place.strand == b'-', k, g.ptable)? as i64)
            })?;
            g.ends.push(k_end);
            place.goes_on = rel.goes_on(&place);
            // as the parser has them
            if start < 1 || end < 0 || end < start && (place.role == Role::Cds || start as u64 > contigs[contig as usize].seq.len() as u64) {
                return Err(bad());
            }
            let score = String::from_utf8(next_line(&self.raws[C_SCORE], &mut c.score)?.to_vec())?;
            let mut f = Feature { contig, source: source.clone(), ftype: ftype.clone(), start: start as u64, end: end as u64, score, strand: place.strand, phase, layout: layout.clone(), values };
            let coords = coords_of(&contigs[contig as usize].name, &f);
            let line = Naming { place, locus: &locus, coords: &coords, start: f.start, end: f.end };
            let mut terms = Vec::new();
            for (j, v) in raw.iter().enumerate() {
                if Some(j) == li || Some(j) == pi {
                    continue;
                }
                let form = rel.form(place.kind(), cols[j], v)?;
                f.values[j] = match form[..] {
                    [M_REF, r] if r >= REF_BASE && ((r - REF_BASE) as usize) < j => f.values[(r - REF_BASE) as usize].clone(),
                    [M_REF, ..] => return Err(off("value reference")),
                    [M_LAST] => rel.last(cols[j]).ok_or_else(|| off("value reference"))?.to_string(),
                    // filled in below, once the go_ attributes are known
                    [M_GO] => {
                        terms.push(j);
                        continue;
                    }
                    _ => rel.read_value(&mut io, key(j), &form, &line)?,
                };
                rel.saw(key(j), cols[j], &f.values[j], &line);
            }
            for j in terms {
                f.values[j] = ontology_term(&f).context("corrupt gene blob: Ontology_term")?;
            }
            rel.add(&place, &f);
            g.lines.push(Line::Feature(f));
        }
        Ok(())
    }

    /// The lines of a genome in a blob of versions 2 and 4.
    fn lines(&self, g: &mut GffGenome, c: &mut Cursor, n: usize, contigs: &[RawContig]) -> Result<()> {
        let (mut prev_contig, mut prev_start, mut prev_len) = (0i64, 0i64, 0i64);
        let mut prev_locus = String::new();
        let mut last: Vec<Option<String>> = vec![None; self.raws.len() - self.nfixed];
        let bad = || anyhow::anyhow!("corrupt gene blob: feature");
        for li in c.line..c.line + n {
            if self.ints[C_KIND][li] == 1 {
                let s = next_line(&self.raws[C_OTHER], &mut c.other)?;
                g.lines.push(Line::Other(String::from_utf8(s.to_vec()).context("corrupt gene blob: text")?));
                continue;
            }
            let i = c.feat;
            c.feat += 1;
            let contig = prev_contig.wrapping_add(genes::unzigzag(self.ints[C_CONTIG][i]));
            if contig != prev_contig {
                prev_start = 0;
            }
            prev_contig = contig;
            let contig = u32::try_from(contig).ok().filter(|&x| (x as usize) < contigs.len()).ok_or_else(bad)?;
            let start = prev_start.wrapping_add(genes::unzigzag(self.ints[C_START][i]));
            prev_start = start;
            if start < 1 {
                return Err(bad());
            }
            let si = self.ints[C_SHAPE][i] as usize;
            let (source, ftype, strand, phase, layout) = self.shapes.get(si).ok_or_else(bad)?;
            let k = u32::try_from(self.ints[C_END][i]).map_err(|_| bad())?;
            g.ends.push(k);
            let len = if k == 0 {
                let v = prev_len.wrapping_add(genes::unzigzag(*self.ints[C_LEN].get(c.len).ok_or_else(bad)?));
                c.len += 1;
                v
            } else {
                end_from_code(&contigs[contig as usize].seq, start as u64, *strand == b'-', k, g.ptable)? as i64 - start
            };
            prev_len = len;
            let end = start.checked_add(len).ok_or_else(bad)?;
            if end < 0 {
                return Err(bad());
            }
            let score = String::from_utf8(next_line(&self.raws[C_SCORE], &mut c.score)?.to_vec())?;
            let mut f = Feature { contig, source: source.clone(), ftype: ftype.clone(), start: start as u64, end: end as u64, score, strand: *strand, phase: *phase, layout: layout.clone(), values: Vec::new() };
            let coords = coords_of(&contigs[contig as usize].name, &f);
            let raw: Vec<&[u8]> = self.shape_cols[si].iter().map(|&k| next_line(&self.raws[self.nfixed + k], &mut c.vals[k])).collect::<Result<_>>()?;
            // the locus tag first: other values may name it
            let keys: Vec<&str> = layout_keys(layout).collect();
            let li = keys.iter().position(|&k| k == "locus_tag");
            let locus = match li {
                Some(j) => decode_value(raw[j], "", &prev_locus, &coords)?,
                None => String::new(),
            };
            for (j, v) in raw.iter().enumerate() {
                let value = match v {
                    _ if Some(j) == li => locus.clone(),
                    [M_REF, r] if *r >= REF_BASE && ((*r - REF_BASE) as usize) < j => f.values[(*r - REF_BASE) as usize].clone(),
                    [M_REF, ..] => bail!("corrupt gene blob: value reference"),
                    [M_LAST] => last[self.shape_cols[si][j]].clone().context("corrupt gene blob: value reference")?,
                    // filled in below, once the go_ attributes are known
                    [M_GO] => String::new(),
                    _ => decode_value(v, &locus, &prev_locus, &coords)?,
                };
                f.values.push(value);
            }
            for (j, v) in raw.iter().enumerate() {
                if *v == [M_GO] {
                    f.values[j] = ontology_term(&f).context("corrupt gene blob: Ontology_term")?;
                }
            }
            for (j, &k) in self.shape_cols[si].iter().enumerate() {
                last[k] = Some(f.values[j].clone());
            }
            if li.is_some() {
                prev_locus = locus;
            }
            g.lines.push(Line::Feature(f));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn contigs() -> Vec<RawContig> {
        //          1        10        20        30        40        50
        let s1 = b"CCATGAAACCCTGAGGGTAAATTTGGGCCCATGTTTCATTTACAYTGGGNNN".to_vec();
        vec![RawContig { name: b"c1".to_vec(), seq: s1, header: b"c1 first".to_vec() }, RawContig { name: b"c2".to_vec(), seq: b"ATGAAATAG".to_vec(), header: b"c2".to_vec() }]
    }

    fn gff() -> String {
        [
            "##gff-version 3",
            "#!processor NCBI annotwriter",
            "##sequence-region c1 1 52",
            "c1\tRefSeq\tregion\t1\t52\t.\t+\t.\tID=c1:1..52;Dbxref=taxon:1;gbkey=Src",
            "c1\t.\tgene\t3\t20\t.\t+\t.\tID=gene-T_0001;Name=abc;gbkey=Gene;gene=abc;locus_tag=T_0001",
            "c1\tProtein Homology\tCDS\t3\t20\t.\t+\t0\tID=cds-T_0001;Parent=gene-T_0001;Name=gnl|extdb|T_0001;gbkey=CDS;gene=abc;locus_tag=T_0001;product=a protein%2C small;protein_id=gnl|extdb|T_0001;transl_except=(pos:12..14%2Caa:Sec);transl_table=11",
            "c1\t.\tgene\t29\t49\t.\t-\t.\tID=gene-T_0002;gbkey=Gene;locus_tag=T_0002;pseudo=true",
            "c1\tProtein Homology\tCDS\t29\t49\t.\t-\t0\tID=cds-T_0002;Parent=gene-T_0002;gbkey=CDS;locus_tag=T_0002;product=gone;pseudo=true;transl_table=11",
            "c2\tProtein Homology\tCDS\t1\t9\t.\t+\t0\tID=cds-T_0003;locus_tag=T_0003;product=tiny;protein_id=T_0003;transl_table=11",
            "",
        ]
        .join("\n")
    }

    /// Lines that the coding by relations could take for others: whatever they hold comes back.
    #[test]
    fn odd_relations() {
        let c = vec![RawContig { name: b"c1".to_vec(), seq: vec![b'A'; 5000], header: b"c1".to_vec() }, RawContig { name: b"c2".to_vec(), seq: vec![b'C'; 5000], header: b"c2".to_vec() }];
        let lines = [
            "c1 region 1 5000 . + . ID=c1:1..5000",
            // a parent named before it is there; two parents; a parent of another sequence
            "c1 mRNA 100 900 . + . ID=rna-XM_0012.1;Parent=gene-A1",
            "c1 gene 100 900 . + . ID=gene-A1;locus_tag=A1",
            "c1 mRNA 100 900 . + . ID=rna-XM_0013.1;Parent=gene-A1,gene-B;locus_tag=A1",
            "c1 mRNA 90 950 . - . ID=rna-XM_0009.1;Parent=gene-A1;locus_tag=A1",
            // the parts of a minus-strand gene in either order, past the ends of their parent
            "c1 exon 800 950 . - . ID=exon-XM_0009.1-1;Parent=rna-XM_0009.1",
            "c1 exon 80 200 . - . ID=exon-XM_0009.1-2;Parent=rna-XM_0009.1",
            "c1 exon 300 400 . - . ID=exon-XM_0009.1-4;Parent=rna-XM_0009.1",
            "c1 exon 500 600 . - . ID=exon-XM_0009.1-4;Parent=rna-XM_0009.1",
            "c1 exon 700 710 . . . ID=exon-XM_0009.1-05;Parent=rna-XM_0009.1",
            // CDS parts: one exon twice, in no exon, back to an earlier exon, with odd phases
            "c1 CDS 850 940 . - 1 ID=cds-XP_0009.1;Parent=rna-XM_0009.1;pseudo=true;transl_table=1",
            "c1 CDS 800 848 . - 2 ID=cds-XP_0009.1;Parent=rna-XM_0009.1;pseudo=true;transl_table=1",
            "c1 CDS 650 660 . - 0 ID=cds-XP_0009.1;Parent=rna-XM_0009.1;pseudo=true;transl_table=1",
            "c1 CDS 80 200 . - 0 ID=cds-XP_0009.1;Parent=rna-XM_0009.1;pseudo=true;transl_table=1",
            "c1 CDS 850 900 . - 0 ID=cds-XP_0010.1;Parent=rna-XM_0009.1;pseudo=true;transl_table=1",
            // introns and UTRs, a line whose start is after its end, and an ID used again
            "c1 intron 201 299 . - . Parent=rna-XM_0009.1",
            "c1 five_prime_UTR 940 930 . - . ID=rna-XM_0009.1;Parent=rna-XM_0009.1",
            // numbers that go back, change their width, or are too far, and an ID that is its own parent
            "c1 tRNA 1000 1010 . + . ID=rna-XM_0001.1;locus_tag=T_0999;Dbxref=GeneID:12,GeneID:9",
            "c1 tRNA 1000 1010 . + . ID=rna-XM_00001.1;locus_tag=T_1000;Dbxref=GeneID:012",
            "c1 tRNA 1000 1010 . + . ID=rna-XM_99999.1;locus_tag=T_0998;Dbxref=GeneID:999999999999999",
            "c1 tRNA 1000 1010 . + . ID=rna-XM_100000.1;locus_tag=U_0998;Dbxref=GeneID:1000000000000000",
            "c1 tRNA 1000 1010 . + . ID=;locus_tag=;Dbxref=GeneID:;Name=",
            "c1 tRNA 1000 1010 . + . ID=9999;Parent=9999;locus_tag=9999;Name=9999;start_range=.,1000;end_range=1010,1010",
            "c1 gene 1000 1010 . + . ID=a;ID=b;Parent=9999;Parent=a;locus_tag=1;locus_tag=2;Name=1;Name=2",
            "c1 gene 1000 1010 . + . ID=a1000;Ontology_term=GO:0001;Ontology_term=GO:0001;go_function=x|0001||IEA",
            "c1 gene 1000 1010 . + . ID=a1001;Ontology_term=GO:0001;Ontology_term=GO:0001;go_function=x|0001||IEA",
            "c1 gene 1000 1010 . + . ID=a1002;Ontology_term=GO:0001",
            "c2 exon 1 5 . + . Parent=gene-A1",
            "c1 exon 1 5 . + . Parent=gene-A1",
            "c1 region 5000 5000 . ? . ID=x;Parent=x",
            "c1 region 5000 5000 . ? 1 ID=y;Parent=x",
            "c2 gene 7 5000 . - 2 ID=gene-Z",
        ];
        let gff: String = lines.iter().map(|l| l.replacen(' ', "\t.\t", 1).replace(' ', "\t") + "\n").collect();
        for profile in [PROFILE_NCBI, PROFILE_GFF] {
            // `parse_gff` reads back what it would store, and compares
            let (g, _) = parse_gff(&genes::GeneInput { gff: gff.as_bytes(), ..Default::default() }, &c, profile).unwrap();
            assert_eq!(g.render(&c, Want::ALL).unwrap().gff, gff.as_bytes());
        }
    }

    #[test]
    fn round_trip() {
        let c = contigs();
        let gff = gff();
        let (g, hash) = parse_ncbi(&genes::GeneInput { gff: gff.as_bytes(), ..Default::default() }, &c).unwrap();
        assert_eq!(g.n_genes(), 3);
        let files = g.render(&c, Want::ALL).unwrap();
        assert_eq!(String::from_utf8(files.gff.clone()).unwrap(), gff);
        let faa = String::from_utf8(files.faa.clone()).unwrap();
        assert!(faa.starts_with(">lcl|c1_prot_T_0001_1 [gene=abc] [locus_tag=T_0001] [protein=a protein, small] [transl_except=(pos:10..12,aa:Sec)] [protein_id=T_0001] [location=3..20] [gbkey=CDS]\nMKPUG\n"), "{faa}");
        assert!(faa.contains("[pseudo=true] [location=complement(29..49)]"), "{faa}");
        let fna = String::from_utf8(files.fna.clone()).unwrap();
        assert!(fna.contains("\nATGAAACCCTGAGGGTAA\n"), "{fna}");
        // with the caller's own FASTA, edited: the edits are corrections
        let fna2 = fna.replace("tiny", "very tiny");
        let (g2, hash2) = parse_ncbi(&genes::GeneInput { gff: gff.as_bytes(), fna: Some(fna2.as_bytes()), faa: Some(files.faa.as_slice()), ..Default::default() }, &c).unwrap();
        assert_eq!(g2.fixes.len(), 1);
        let names = vec![c.iter().map(|x| x.name.clone()).collect::<Vec<_>>(); 2];
        let blob = encode_blob(&[BlobGenome { index: 3, genes: &g, hash }, BlobGenome { index: 9, genes: &g2, hash: hash2 }], &names, PROFILE_NCBI).unwrap();
        let b = GffBlob::parse(&blob).unwrap();
        assert_eq!(b.slot_of(9), Some(1));
        assert_eq!(b.genome(0, &c).unwrap(), g);
        let back = b.genome(1, &c).unwrap();
        assert_eq!(back, g2);
        assert_eq!(back.render(&c, Want::ALL).unwrap().fna, fna2.as_bytes());
        assert_eq!(back.render(&c, Want::ALL).unwrap().hash(), hash2);
    }

    #[test]
    fn refusals() {
        let c = contigs();
        let gff = gff();
        let refused = |text: &str| parse_ncbi(&genes::GeneInput { gff: text.as_bytes(), ..Default::default() }, &c).is_err();
        assert!(!refused(&gff));
        // a CDS moved by a codon no longer ends in a stop
        assert!(refused(&gff.replace("CDS\t3\t20", "CDS\t3\t23")));
        // but one cut off at its contig's end need not
        assert!(!refused(&gff.replace("CDS\t1\t9", "CDS\t1\t8")));
        assert!(refused(&gff.replace("CDS\t1\t9", "CDS\t1\t3")));
        // another sequence name, another length
        assert!(refused(&gff.replace("c2\t", "c3\t")));
        assert!(refused(&gff.replace("c1 1 52", "c1 1 53")));
        // outside the sequence
        assert!(refused(&gff.replace("CDS\t1\t9", "CDS\t1\t19")));
        // the parts of a CDS across the origin in ascending order, unless it is a gene cut off
        // at both ends of its contig
        let c3 = vec![RawContig { name: b"c1".to_vec(), seq: b"CCCTAAGGGGATGAAA".to_vec(), header: b"c1".to_vec() }];
        let two = |partial: &str| {
            let line = |s: u32, e: u32| format!("c1\t.\tCDS\t{s}\t{e}\t.\t+\t0\tID=x;{partial}transl_table=1\n");
            parse_ncbi(&genes::GeneInput { gff: (line(1, 6) + &line(11, 16)).as_bytes(), ..Default::default() }, &c3)
        };
        assert!(two("").is_err_and(|e| format!("{e:#}").contains("crosses the origin")));
        assert!(two("start_range=.,1;end_range=16,.;").is_ok());
        // an exon wholly past the end of its sequence, which must be circular
        let past = |circular: &str| {
            let region = format!("c1\t.\tregion\t1\t16\t.\t+\t.\tID=r{circular}\n");
            let line = |s: u32, e: u32| format!("c1\t.\tCDS\t{s}\t{e}\t.\t+\t0\tID=x;gbkey=CDS;transl_table=1\n");
            let gff = region + &line(11, 16) + &line(17, 22);
            let (g, _) = parse_ncbi(&genes::GeneInput { gff: gff.as_bytes(), ..Default::default() }, &c3)?;
            assert_eq!(g.render(&c3, Want::ALL)?.gff, gff.as_bytes());
            anyhow::Ok(String::from_utf8(g.render(&c3, Want::ALL)?.fna)?)
        };
        assert!(past("").is_err_and(|e| format!("{e:#}").contains("lies outside")));
        let c1 = &c3[..1];
        let turned = "c1\t.\tregion\t1\t16\t.\t+\t.\tID=r;Is_circular=true\nc1\t.\ttRNA\t20\t4\t.\t+\t.\tID=t\n";
        assert!(parse_ncbi(&genes::GeneInput { gff: turned.as_bytes(), ..Default::default() }, c1).is_err_and(|e| format!("{e:#}").contains("lies outside")));
        assert_eq!(past(";Is_circular=true").unwrap(), ">lcl|c1_cds_1 [location=join(11..16,1..6)] [gbkey=CDS]\nATGAAACCCTAA\n");
        // no translation table, unless the genes table gives one
        let none = gff.replace(";transl_table=11", "");
        assert!(refused(&none));
        assert!(parse_ncbi(&genes::GeneInput { gff: none.as_bytes(), table: Some(11), ..Default::default() }, &c).is_ok());
        // one that a CDS states is its own, whatever the genes table gives
        let hash = |table| parse_ncbi(&genes::GeneInput { gff: gff.as_bytes(), table, ..Default::default() }, &c).unwrap().1;
        assert_eq!(hash(Some(4)), hash(None));
    }

    /// NCBI's header habits, chosen from the files given; a CDS across the origin; two
    /// exceptions in one CDS.
    #[test]
    fn ncbi_habits() {
        let c = contigs();
        let gff = gff()
            .replace("gene=abc;locus_tag=T_0001\n", "gene=abc;locus_tag=T_0001;Dbxref=GeneID:7\n")
            .replace("Parent=gene-T_0001;", "Parent=gene-T_0001;Dbxref=GenBank:T_0001,GeneID:7;")
            .replace("transl_except=(pos:12..14%2Caa:Sec)", "transl_except=(pos:12..14%2Caa:Sec),(pos:15..17%2Caa:Sec)")
            .replace("ID=cds-T_0002;", "ID=cds-T_0002;start_range=.,29;")
            + "c2\tProtein Homology\tCDS\t4\t12\t.\t+\t0\tID=cds-T_0004;locus_tag=T_0004;product=round;pseudo=true;transl_table=11\n";
        let (mut g, _) = parse_ncbi(&genes::GeneInput { gff: gff.as_bytes(), ..Default::default() }, &c).unwrap();
        assert_eq!(g.style, 0);
        let plain = String::from_utf8(g.render(&c, Want::ALL).unwrap().fna).unwrap();
        assert!(plain.contains(">lcl|c1_cds_T_0001_1 [gene=abc] [locus_tag=T_0001] [protein=a protein, small] [transl_except=(pos:10..12,aa:Sec),(pos:13..15,aa:Sec)] [protein_id=T_0001]"), "{plain}");
        assert!(plain.contains(">lcl|c1_cds_T_0002_2 [locus_tag=T_0002] [protein=gone] [pseudo=true] [location=complement(<29..49)]"), "{plain}");
        // across the origin: first on its contig, its location in two parts
        let c2 = plain.find(">lcl|c2_cds_T_0004_3 [locus_tag=T_0004] [protein=round] [pseudo=true] [location=join(4..9,1..3)]").expect(&plain);
        assert!(c2 < plain.find(">lcl|c2_cds_T_0003_4").expect(&plain), "{plain}");
        assert!(plain.contains("\nAAATAGATG\n"), "{plain}");
        // NCBI's own files: cross-references, partial pseudo CDS and GenBank's empty key
        g.style = STYLE_EMPTY_KEY | STYLE_PARTIAL | STYLE_DB_XREF;
        let files = g.render(&c, Want::ALL).unwrap();
        let fna = String::from_utf8(files.fna.clone()).unwrap();
        assert!(fna.contains("[locus_tag=T_0001] [db_xref=GeneID:7] [protein="), "{fna}");
        assert!(fna.contains(">lcl|c1_cds_2 [locus_tag=T_0002] [protein=gone] [pseudo=true] [partial=3'] [location=complement(<29..49)]"), "{fna}");
        let (g2, _) = parse_ncbi(&genes::GeneInput { gff: gff.as_bytes(), fna: Some(&files.fna), faa: Some(&files.faa), ..Default::default() }, &c).unwrap();
        assert_eq!((g2.style, g2.fixes.len()), (g.style, 0));
    }

    /// Other callers' forms: Bakta's `>locus_tag product` with an RNA gene in the gene FASTA and
    /// the genome in a `##FASTA` section (IUPAC codes as N, as Prokka writes them); a frame in
    /// column 8 and records in another order (FragGeneScan).
    #[test]
    fn caller_forms() {
        let c = contigs();
        let gff = [
            "##gff-version 3",
            "# Annotated with Bakta",
            "c1\tPyrodigal\tCDS\t3\t20\t.\t+\t0\tID=B_1;locus_tag=B_1;product=one%2C small",
            "c1\tInfernal\ttRNA\t29\t49\t.\t-\t.\tID=B_2;locus_tag=B_2;product=tRNA-Gly",
            "c2\tPyrodigal\tCDS\t1\t9\t.\t+\t0\tID=B_3;locus_tag=B_3",
            "##FASTA",
            ">c1",
            "CCATGAAACCCTGAGGGTAAATTTGGGCCCATGTTTCATTTACANTGGGNNN",
            ">c2",
            "ATGAAATAG",
            "",
        ]
        .join("\n");
        let fna = ">B_1 one, small\nATGAAACCCTGAGGGTAA\n>B_2 tRNA-Gly\nCCCARTGTAAATGAAACATGG\n>B_3\nATGAAATAG\n";
        let faa = ">B_1 one, small\nMKP*G\n>B_3\nMK\n";
        let input = genes::GeneInput { gff: gff.as_bytes(), fna: Some(fna.as_bytes()), faa: Some(faa.as_bytes()), table: Some(11), ..Default::default() };
        let (g, hash) = parse_gff(&input, &c, PROFILE_GFF).unwrap();
        assert_eq!((g.form, g.ffn_types.as_str(), g.trailer, g.trailer_how, g.fixes.len()), (FORM_LOCUS, "tRNA", 52, TRAILER_N, 0));
        let names = vec![c.iter().map(|x| x.name.clone()).collect::<Vec<_>>()];
        let blob = encode_blob(&[BlobGenome { index: 0, genes: &g, hash }], &names, PROFILE_GFF).unwrap();
        let back = GffBlob::parse(&blob).unwrap().genome(0, &c).unwrap();
        assert_eq!(back, g);
        let files = back.render(&c, Want::ALL).unwrap();
        assert_eq!((files.gff.as_slice(), files.fna.as_slice(), files.faa.as_slice()), (gff.as_bytes(), fna.as_bytes(), faa.as_bytes()));
        // without the FASTA files, the form is guessed from the GFF
        let (g2, _) = parse_gff(&genes::GeneInput { gff: gff.as_bytes(), table: Some(11), ..Default::default() }, &c, PROFILE_GFF).unwrap();
        assert_eq!(g2.render(&c, Want::ALL).unwrap().faa, faa.as_bytes());
        // a genome that is not the GFF's
        assert!(parse_gff(&genes::GeneInput { gff: gff.replace("TTTACAN", "TTTACAG").as_bytes(), table: Some(11), ..Default::default() }, &c, PROFILE_GFF).is_err());

        // FragGeneScan: column 8 is its frame; FASTA records in another order
        let gff = "##gff-version 3\nc1\tFGS\tCDS\t3\t20\t.\t+\t2\tID=c1_3_20_+;product=predicted protein\nc2\tFGS\tCDS\t1\t9\t.\t+\t1\tID=c2_1_9_+;product=predicted protein\n";
        let fna = ">c2_1_9_+\nATGAAATAG\n>c1_3_20_+\nATGAAACCCTGAGGGTAA\n";
        let faa = ">c2_1_9_+\nMK\n>c1_3_20_+\nMKP*G\n";
        let input = genes::GeneInput { gff: gff.as_bytes(), fna: Some(fna.as_bytes()), faa: Some(faa.as_bytes()), table: Some(11), ..Default::default() };
        let (g, hash) = parse_gff(&input, &c, PROFILE_GFF).unwrap();
        assert_eq!((g.form, g.style & STYLE_FRAME, &g.order, g.fixes.len()), (FORM_ID, STYLE_FRAME, &[vec![1, 0], vec![1, 0], vec![]], 0));
        let blob = encode_blob(&[BlobGenome { index: 0, genes: &g, hash }], &names, PROFILE_GFF).unwrap();
        let files = GffBlob::parse(&blob).unwrap().genome(0, &c).unwrap().render(&c, Want::ALL).unwrap();
        assert_eq!((files.fna.as_slice(), files.faa.as_slice()), (fna.as_bytes(), faa.as_bytes()));
        // with the NCBI profile, column 8 is the phase: the CDS no longer end in a stop
        assert!(parse_gff(&genes::GeneInput { gff: gff.as_bytes(), table: Some(11), ..Default::default() }, &c, PROFILE_NCBI).is_ok_and(|(g, _)| g.style & STYLE_FRAME != 0));
    }

    /// A small eukaryote as NCBI publishes it: 130 bases of `n1`, with a gene of three exons (one
    /// of a single base) and two isoforms, and a partial gene inside the sequence and one at its
    /// edge; and a mitochondrion `m1`, whose gene states table 4.
    fn eukaryote() -> (Vec<RawContig>, String) {
        // T1: 1..10, 21..21 and 31..40, 21 bases: ATG AAA CCC G|C|T TGG GTT TAA with parts of
        // 10, 1 and 10; its isoform leaves out the middle base's exon and starts at 25
        let mut n1 = vec![b'A'; 130];
        n1[..10].copy_from_slice(b"ATGAAACCCG");
        n1[10..20].copy_from_slice(b"GTAAGTTCAG");
        n1[20] = b'C';
        n1[21..30].copy_from_slice(b"GTAATTCAG");
        n1[30..40].copy_from_slice(b"TTGGGTTTAA");
        // a minus-strand gene without its start: 60..68, read TGG TTT TAA
        n1[59..68].copy_from_slice(b"TTAAAACCA");
        // a gene that runs over the right edge: 122..130
        n1[121..130].copy_from_slice(b"ATGGGGCCC");
        // table 4: TGA is W
        let m1 = b"ATGTGAAAATAA".to_vec();
        let contigs = vec![RawContig { name: b"n1".to_vec(), seq: n1, header: b"n1 chromosome I".to_vec() }, RawContig { name: b"m1".to_vec(), seq: m1, header: b"m1 mitochondrion".to_vec() }];
        let gff = [
            "##gff-version 3",
            "#!processor NCBI annotwriter",
            "#!genome-build-accession NCBI_Assembly:GCF_000000001.1",
            "##sequence-region n1 1 130",
            "n1\tRefSeq\tgene\t1\t40\t.\t+\t.\tID=gene-E1;Dbxref=GeneID:1;gbkey=Gene;locus_tag=E1",
            "n1\tRefSeq\tmRNA\t1\t40\t.\t+\t.\tID=rna-XM_1.1;Parent=gene-E1;Dbxref=GeneID:1,GenBank:XM_1.1;gbkey=mRNA;locus_tag=E1;product=one%2C long;transcript_id=XM_1.1",
            "n1\tRefSeq\texon\t1\t10\t.\t+\t.\tID=exon-XM_1.1-1;Parent=rna-XM_1.1;gbkey=mRNA",
            "n1\tRefSeq\texon\t21\t21\t.\t+\t.\tID=exon-XM_1.1-2;Parent=rna-XM_1.1;gbkey=mRNA",
            "n1\tRefSeq\texon\t31\t40\t.\t+\t.\tID=exon-XM_1.1-3;Parent=rna-XM_1.1;gbkey=mRNA",
            "n1\tRefSeq\tCDS\t1\t10\t.\t+\t0\tID=cds-XP_1.1;Parent=rna-XM_1.1;Dbxref=GeneID:1,InterPro:IPR1,GenBank:XP_1.1;gbkey=CDS;locus_tag=E1;product=one%2C long;protein_id=XP_1.1",
            "n1\tRefSeq\tCDS\t21\t21\t.\t+\t2\tID=cds-XP_1.1;Parent=rna-XM_1.1;Dbxref=GeneID:1,InterPro:IPR1,GenBank:XP_1.1;gbkey=CDS;locus_tag=E1;product=one%2C long;protein_id=XP_1.1",
            "n1\tRefSeq\tCDS\t31\t40\t.\t+\t1\tID=cds-XP_1.1;Parent=rna-XM_1.1;Dbxref=GeneID:1,InterPro:IPR1,GenBank:XP_1.1;gbkey=CDS;locus_tag=E1;product=one%2C long;protein_id=XP_1.1",
            "n1\tRefSeq\tgene\t60\t68\t.\t-\t.\tID=gene-E2;Dbxref=GeneID:2;end_range=68,.;gbkey=Gene;locus_tag=E2;partial=true",
            "n1\tRefSeq\tmRNA\t60\t68\t.\t-\t.\tID=rna-XM_2.1;Parent=gene-E2;Dbxref=GeneID:2,GenBank:XM_2.1;end_range=68,.;gbkey=mRNA;locus_tag=E2;partial=true;product=two;transcript_id=XM_2.1",
            "n1\tRefSeq\texon\t60\t68\t.\t-\t.\tID=exon-XM_2.1-1;Parent=rna-XM_2.1;gbkey=mRNA",
            "n1\tRefSeq\tCDS\t60\t68\t.\t-\t0\tID=cds-XP_2.1;Parent=rna-XM_2.1;Dbxref=GeneID:2,GenBank:XP_2.1;end_range=68,.;exception=low-quality sequence region;gbkey=CDS;locus_tag=E2;partial=true;product=two;protein_id=XP_2.1",
            "n1\tRefSeq\tpseudogene\t80\t89\t.\t+\t.\tID=gene-E3;gbkey=Gene;locus_tag=E3;pseudo=true",
            "n1\tRefSeq\tmRNA\t80\t89\t.\t+\t.\tID=rna-E3;Parent=gene-E3;gbkey=mRNA;locus_tag=E3;pseudo=true",
            "n1\tRefSeq\tgene\t91\t99\t.\t+\t.\tID=gene-E4;Dbxref=GeneID:4;gbkey=Gene;locus_tag=E4",
            "n1\tRefSeq\tlnc_RNA\t91\t99\t.\t+\t.\tID=rna-XR_4.1;Parent=gene-E4;Dbxref=RFAM:RF4,GeneID:4;gbkey=ncRNA;locus_tag=E4;product=four;transcript_id=XR_4.1",
            "n1\tRefSeq\ttRNA\t101\t109\t.\t+\t.\tID=rna-E5;Parent=gene-E5;gbkey=tRNA;locus_tag=E5;product=tRNA-Gly",
            "n1\tRefSeq\tCDS\t122\t130\t.\t+\t0\tID=cds-XP_6.1;Dbxref=GeneID:6,GenBank:XP_6.1;end_range=130,.;gbkey=CDS;locus_tag=E6;partial=true;product=six;protein_id=XP_6.1",
            "m1\tRefSeq\tCDS\t1\t12\t.\t+\t0\tID=cds-YP_7.1;Dbxref=GenBank:YP_7.1,GeneID:7;gbkey=CDS;gene=cox1;locus_tag=E7;product=seven;protein_id=YP_7.1;transl_table=4",
            "",
        ]
        .join("\n");
        (contigs, gff)
    }

    /// NCBI's files of a eukaryote: spliced genes, their headers, a genetic code per CDS, and
    /// `rna_from_genomic`.
    #[test]
    fn spliced_genes_and_transcripts() {
        let (c, gff) = eukaryote();
        // a table for the CDS that state none is asked for, and leaves the others theirs
        let none = parse_ncbi(&genes::GeneInput { gff: gff.as_bytes(), ..Default::default() }, &c).unwrap_err();
        assert!(format!("{none:#}").contains("no translation table"), "{none:#}");
        let input = genes::GeneInput { gff: gff.as_bytes(), table: Some(1), ..Default::default() };
        let (g, hash) = parse_ncbi(&input, &c).unwrap();
        assert_eq!((g.style, g.ptable, g.n_genes()), (STYLE_SITE | STYLE_EXT, 1, 4));
        let files = g.render(&c, Want::ALL).unwrap();
        let text = |b: &[u8]| String::from_utf8(b.to_vec()).unwrap();
        assert_eq!(text(&files.gff), gff);
        let fna = "\
>lcl|n1_cds_XP_1.1_1 [locus_tag=E1] [db_xref=InterPro:IPR1,GeneID:1] [protein=one, long] [protein_id=XP_1.1] [location=join(1..10,21,31..40)] [gbkey=CDS]
ATGAAACCCGCTTGGGTTTAA
>lcl|n1_cds_XP_2.1_2 [locus_tag=E2] [db_xref=GeneID:2] [protein=two] [partial=5'] [exception=low-quality sequence region] [protein_id=XP_2.1] [location=complement(60..>68)] [gbkey=CDS]
TGGTTTTAA
>lcl|n1_cds_XP_6.1_3 [locus_tag=E6] [db_xref=GeneID:6] [protein=six] [protein_id=XP_6.1] [location=122..>130] [gbkey=CDS]
ATGGGGCCC
>lcl|m1_cds_YP_7.1_4 [gene=cox1] [locus_tag=E7] [db_xref=GeneID:7] [protein=seven] [protein_id=YP_7.1] [location=1..12] [gbkey=CDS]
ATGTGAAAATAA
";
        assert_eq!(text(&files.fna), fna);
        let prot: Vec<String> = text(&files.faa).lines().filter(|l| !l.starts_with('>')).map(str::to_string).collect();
        assert_eq!(prot, ["MKPAWV", "WF", "MGP", "MWK"]);
        // the pseudogene's mRNA, which states nothing but its locus tag, is left out
        let rna = "\
>lcl|n1_mrna_XM_1.1_1 [locus_tag=E1] [db_xref=GeneID:1] [product=one, long] [transcript_id=XM_1.1] [location=join(1..10,21,31..40)] [gbkey=mRNA]
ATGAAACCCGCTTGGGTTTAA
>lcl|n1_mrna_XM_2.1_2 [locus_tag=E2] [db_xref=GeneID:2] [product=two] [partial=5'] [transcript_id=XM_2.1] [location=complement(60..>68)] [gbkey=mRNA]
TGGTTTTAA
>lcl|n1_ncrna_XR_4.1_3 [locus_tag=E4] [db_xref=RFAM:RF4,GeneID:4] [product=four] [ncRNA_class=lncRNA] [transcript_id=XR_4.1] [location=91..99] [gbkey=ncRNA]
AAAAAAAAA
>lcl|n1_trna_E5_4 [locus_tag=E5] [product=tRNA-Gly] [location=101..109] [gbkey=tRNA]
AAAAAAAAA
";
        assert_eq!(text(&files.rna), rna);
        assert_eq!(files.hash(), hash);
        // the checksum is of the transcripts too
        assert_ne!(Files { rna: b">x\n".to_vec(), ..files.clone() }.hash(), hash);
        let names = vec![c.iter().map(|x| x.name.clone()).collect::<Vec<_>>(); 3];
        let store = |all: &[(&GffGenome, u64)]| encode_blob(&all.iter().enumerate().map(|(i, x)| BlobGenome { index: i as u32, genes: x.0, hash: x.1 }).collect::<Vec<_>>(), &names[..all.len()], PROFILE_NCBI).unwrap();

        // the caller's own files: another tRNA name, the pseudogene's mRNA, a record edited, and
        // CDS in another order; all from what is stored
        let numbered = |recs: &[&str], split: &str| recs.iter().enumerate().map(|(i, r)| r.replacen(split, &format!("{} ", i + 1), 1)).collect::<String>();
        let rna2 = numbered(
            &[
                ">lcl|n1_mrna_XM_1.1_# [locus_tag=E1] [db_xref=GeneID:1] [product=one, long] [transcript_id=XM_1.1] [location=join(1..10,21,31..40)] [gbkey=mRNA]\nATGAAACCCGCTTGGGTTTAA\n",
                ">lcl|n1_mrna_XM_2.1_# [locus_tag=E2] [db_xref=GeneID:2] [product=two, edited] [partial=5'] [transcript_id=XM_2.1] [location=complement(60..>68)] [gbkey=mRNA]\nTGGTTTTAA\n",
                ">lcl|n1_mrna_# [locus_tag=E3] [pseudo=true] [location=80..89] [gbkey=mRNA]\nAAAAAAAAAA\n",
                ">lcl|n1_trna_# [locus_tag=E5] [product=tRNA-Gly] [location=101..109] [gbkey=tRNA]\nAAAAAAAAA\n",
            ],
            "# ",
        );
        let swap = |t: &str| {
            let r: Vec<&str> = t.split(">lcl").skip(1).collect();
            format!(">lcl{}>lcl{}>lcl{}>lcl{}", r[1].replacen(".1_2 ", ".1_1 ", 1), r[0].replacen(".1_1 ", ".1_2 ", 1), r[2], r[3])
        };
        let (fna2, faa2) = (swap(fna), swap(&text(&files.faa)));
        let own = genes::GeneInput { fna: Some(fna2.as_bytes()), faa: Some(faa2.as_bytes()), rna: Some(rna2.as_bytes()), ..input };
        let (g2, hash2) = parse_ncbi(&own, &c).unwrap();
        // one order for genes and proteins; the ncRNA is left out; one correction
        assert_eq!((g2.rna_form, &g2.order, g2.fixes.len()), (RNA_ALL | RNA_NO_LOCUS, &[vec![1, 0, 2, 3], vec![], vec![0, 1, 2, 4]], 1));
        // beside a genome of a kind that older builds read
        let old = contigs();
        let old_gff = self::gff();
        let (g0, hash0) = parse_ncbi(&genes::GeneInput { gff: old_gff.as_bytes(), ..Default::default() }, &old).unwrap();
        assert_eq!(g0.style & STYLE_EXT, 0);
        assert_eq!(store(&[(&g0, hash0)])[4], BLOB_VERSION_RELATIONS);
        let blob = store(&[(&g, hash), (&g0, hash0), (&g2, hash2)]);
        assert_eq!(blob[4], BLOB_VERSION_RELATIONS);
        let b = GffBlob::parse(&blob).unwrap();
        assert_eq!((b.genome(0, &c).unwrap(), b.genome(1, &old).unwrap(), b.genome(2, &c).unwrap()), (g, g0, g2));
        let back = b.genome(2, &c).unwrap().render(&c, Want::ALL).unwrap();
        assert_eq!((text(&back.gff), text(&back.fna), text(&back.faa), text(&back.rna)), (gff.clone(), fna2, faa2, rna2));
        assert_eq!(back.hash(), hash2);
        // more transcripts than the GFF has
        let more = format!("{rna}>x\nA\n>y\nA\n");
        assert!(parse_ncbi(&genes::GeneInput { rna: Some(more.as_bytes()), ..input }, &c).is_err_and(|e| format!("{e:#}").contains("the transcript FASTA has 6 records; the GFF gives 5")));
    }

    /// The transcripts of other callers: named by ID, from their exons, else their coding parts.
    #[test]
    fn transcripts_of_other_callers() {
        let (c, _) = eukaryote();
        let gff = "##gff-version 3\nn1\tA\tgene\t1\t40\t.\t+\t.\tID=g1\nn1\tA\tmRNA\t1\t40\t.\t+\t.\tID=t1;Parent=g1\nn1\tA\texon\t1\t10\t.\t+\t.\tParent=t1,t2\nn1\tA\texon\t21\t21\t.\t+\t.\tParent=t1\nn1\tA\texon\t31\t40\t.\t+\t.\tParent=t1,t2\nn1\tA\ttranscript\t1\t40\t.\t+\t.\tID=t2;Parent=g1\nn1\tA\tmRNA\t60\t99\t.\t-\t.\tID=t3\nn1\tA\tCDS\t60\t68\t.\t-\t0\tID=c3;Parent=t3;pseudo=true\n";
        let (g, _) = parse_gff(&genes::GeneInput { gff: gff.as_bytes(), table: Some(1), ..Default::default() }, &c, PROFILE_GFF).unwrap();
        assert_eq!(g.style & STYLE_EXT, 0);
        let files = g.render(&c, Want { rna: true, ..Want::NONE }).unwrap();
        let rna = String::from_utf8(files.rna).unwrap();
        assert_eq!(rna, ">t1\nATGAAACCCGCTTGGGTTTAA\n>t2\nATGAAACCCGTTGGGTTTAA\n>t3\nTGGTTTTAA\n");
        // given, they are kept with the caller's own names and checked
        let own = rna.replace(">t2", ">t2 CDS=1-20");
        let (g, hash) = parse_gff(&genes::GeneInput { gff: gff.as_bytes(), rna: Some(own.as_bytes()), table: Some(1), ..Default::default() }, &c, PROFILE_GFF).unwrap();
        let files = g.render(&c, Want::ALL).unwrap();
        assert_eq!((String::from_utf8(files.rna.clone()).unwrap(), files.hash(), g.fixes.len()), (own, hash, 1));
    }

    /// A value that repeats the 11th of its line: the reference must not be a newline byte.
    #[test]
    fn many_attributes() {
        let c = contigs();
        let attrs: Vec<String> = (0..12).map(|i| format!("k{i}=v{}", if i == 11 { 10 } else { i })).collect();
        let gff = format!("##gff-version 3\nc1\t.\tregion\t1\t52\t.\t+\t.\t{}\n", attrs.join(";"));
        let (g, _) = parse_ncbi(&genes::GeneInput { gff: gff.as_bytes(), ..Default::default() }, &c).unwrap();
        check_stored(&g, &c).unwrap();
    }

    #[test]
    fn start_codons_match_ncbi() {
        for t in (1..=33).filter(|&t| genes::genetic_code(t).is_some()) {
            let starts = genes::starts_line(t).unwrap();
            let mut want: Vec<[u8; 3]> = Vec::new();
            for (i, &m) in starts.iter().enumerate() {
                if m == b'M' {
                    want.push([b"TCAG"[i / 16], b"TCAG"[i / 4 % 4], b"TCAG"[i % 4]]);
                }
            }
            want.sort_unstable();
            let mut got: Vec<[u8; 3]> = start_codons(t).iter().map(|c| **c).collect();
            got.sort_unstable();
            assert_eq!(got, want, "table {t}");
        }
    }

    #[test]
    fn helpers() {
        assert_eq!(next_tag("GC005845_000009").as_deref(), Some("GC005845_000010"));
        assert_eq!(next_tag("abc"), None);
        assert_eq!(unescape("a%2Cb%3Bc%"), "a,b;c%");
        let code = genes::genetic_code(11).unwrap();
        assert_eq!(amino(code, *b"GCN"), b'A');
        assert_eq!(amino(code, *b"GAN"), b'X');
        assert_eq!(amino(code, *b"TAR"), b'*');
        assert_eq!([*b"RAT", *b"SAA", *b"MTA", *b"GCN", *b"NNN"].map(|c| site_amino(code, c)), *b"BZJAX");
        assert_eq!(diff(b"abcdef", b"abXYef"), (2, 2, b"XY".to_vec()));
        assert_eq!(transl_excepts("(pos:complement(10..12),aa:Sec)"), vec![(10, 12, "Sec".to_string())]);
    }
}
