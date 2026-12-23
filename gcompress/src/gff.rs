//! The generic gene profile (docs/GENES.md §5.5): any GFF3 file, stored line by line in
//! columns so that it comes back exactly, and NCBI's gene and protein FASTA (PGAP's
//! `cds_from_genomic` and `translated_cds`) rebuilt from its CDS lines and the genome.
//!
//! A gene blob of this profile:
//!
//! ```text
//! "GCZG" | u8 version 2 | u8 profile | uvar genomes
//! per genome: uvar index in its pack | uvar contigs | uvar lines | uvar genes | u64le xxh3
//! uvar columns; per column: name | uvar raw length | uvar stored length
//! the columns, one zstd frame each
//! ```
//!
//! Each line of a GFF is either a feature (nine columns on one of the genome's sequences) or
//! another line (comments, directives), kept as text. A feature is stored as its contig, its
//! start as a step from the previous feature's, its length as a step from the previous
//! feature's, a *shape* (source, type, strand, phase and the attribute keys, as one dictionary
//! entry), its score, and one value per attribute, in a column of its own key. Values name the
//! line's locus tag, or its `seqid:start..end`, by a marker byte instead.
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

/// Default line width of NCBI's FASTA files.
const NCBI_WIDTH: u8 = 70;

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
/// gene FASTA, 2 and 3 of the protein FASTA. The record keeps its first `pre` and last `suf`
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
    /// Translation table of CDS lines that state none (0: every CDS states one).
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
    /// The order of the gene and protein FASTA records when it is not the rule's: output record
    /// i is rule record `order[k][i]` (empty: the rule's order).
    pub order: [Vec<u32>; 2],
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
        if s == 0 || s > e || s > len || e > 2 * len {
            bail!("CDS part {s}..{e} lies outside its contig ({len} bases)");
        }
        if e <= len {
            out.extend_from_slice(&seq[s as usize - 1..e as usize]);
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

/// The protein of a record as NCBI writes it.
fn rec_protein(feats: &[&Feature], r: &CdsRecord, bases: &[u8], table: u32) -> Result<Vec<u8>> {
    let code = genes::genetic_code(table).context("unknown translation table")?;
    let nt = &bases[(r.phase5 as usize).min(bases.len())..];
    let mut p: Vec<u8> = nt.as_chunks::<3>().0.iter().map(|&c| amino(code, c)).collect();
    if nt.len() % 3 == 2 {
        let a = amino(code, [nt[nt.len() - 2], nt[nt.len() - 1], b'N']);
        if a != b'X' {
            p.push(a);
        }
    }
    if !r.five_partial() && nt.len() >= 3 && !p.is_empty() {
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

fn location(r: &CdsRecord, len: u64) -> String {
    let mut iv = Vec::with_capacity(r.iv.len() + 1);
    for &(s, e) in &r.iv {
        if e > len && s <= len && len > 0 {
            // across the origin of a circular sequence
            iv.extend([(s, len), (1, e - len)]);
        } else {
            iv.push((s, e));
        }
    }
    let n = iv.len();
    let mut parts = Vec::with_capacity(n);
    for (i, &(s, e)) in iv.iter().enumerate() {
        let lo = if i == 0 && r.lo_partial { "<" } else { "" };
        let hi = if i == n - 1 && r.hi_partial { ">" } else { "" };
        parts.push(format!("{lo}{s}..{hi}{e}"));
    }
    let loc = if n == 1 { parts.pop().unwrap_or_default() } else { format!("join({})", parts.join(",")) };
    if r.minus {
        format!("complement({loc})")
    } else {
        loc
    }
}

/// The gene FASTA header of a record (without `>`), as PGAP writes it; the protein FASTA's has
/// `_prot_` for `_cds_`.
fn ncbi_header(feats: &[&Feature], r: &CdsRecord, n: usize, contig: &RawContig, style: u8, xrefs: &HashMap<String, String>) -> String {
    let a = |k: &str| rec_attr(feats, r, k);
    let pid = a("protein_id").map(|p| p.rsplit('|').next().unwrap_or("").to_string());
    let key = match &pid {
        Some(p) => format!("{p}_"),
        None if r.pseudo && style & STYLE_EMPTY_KEY != 0 => String::new(),
        None => a("locus_tag").map_or(String::new(), |l| format!("{l}_")),
    };
    let mut h = format!("lcl|{}_cds_{key}{n}", String::from_utf8_lossy(&contig.name));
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
        let mut t = String::new();
        for (lo, hi, aa) in transl_excepts(&te) {
            match r.offset_of(lo, hi) {
                Some(o) => {
                    let sep = if t.is_empty() { "" } else { "," };
                    let _ = write!(t, "{sep}(pos:{}..{},aa:{aa})", o + 1, o + 3);
                }
                None => {
                    t = te.clone();
                    break;
                }
            }
        }
        let _ = write!(h, " [transl_except={t}]");
    }
    if r.phase5 != 0 {
        let _ = write!(h, " [frame={}]", r.phase5 + 1);
    }
    if let Some(p) = pid {
        let _ = write!(h, " [protein_id={p}]");
    }
    let _ = write!(h, " [location={}] [gbkey={}]", location(r, contig.seq.len() as u64), a("gbkey").unwrap_or_else(|| "CDS".into()));
    h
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

/// The gene and protein records of a genome, by rule.
fn ncbi_records(g: &GffGenome, contigs: &[RawContig], want_fna: bool, want_faa: bool) -> Result<(Vec<Record>, Vec<Record>)> {
    let feats: Vec<&Feature> = g.features().collect();
    let recs = ordered_records(&feats, contigs, g.style & STYLE_FRAME != 0)?;
    check_bases(&recs, 0, contigs)?;
    let xrefs = if g.style & STYLE_DB_XREF != 0 { feature_xrefs(&feats) } else { HashMap::new() };
    let (mut fna, mut faa) = (Vec::new(), Vec::new());
    for (k, r) in recs.iter().enumerate() {
        let contig = &contigs[r.contig as usize];
        let head = ncbi_header(&feats, r, k + 1, contig, g.style, &xrefs);
        let bases = rec_bases(r, &contig.seq)?;
        if want_faa {
            let table = rec_table(&feats, r, g.table)?;
            let prot = rec_protein(&feats, r, &bases, table)?;
            faa.push((head.replacen("_cds_", "_prot_", 1).into_bytes(), prot));
        }
        if want_fna {
            fna.push((head.into_bytes(), bases[(r.phase5 as usize).min(bases.len())..].to_vec()));
        }
    }
    Ok((fna, faa))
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
        if order.is_empty() || recs.is_empty() {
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

/// The CDS records in NCBI's order: by first line, except that a CDS across the origin of its
/// contig comes first on that contig.
fn ordered_records(feats: &[&Feature], contigs: &[RawContig], frame: bool) -> Result<Vec<CdsRecord>> {
    let mut recs = cds_records(feats, frame);
    let mut rank: HashMap<u32, usize> = HashMap::new();
    for r in &recs {
        let n = rank.len();
        rank.entry(r.contig).or_insert(n);
    }
    let mut keyed = Vec::with_capacity(recs.len());
    for r in recs.drain(..) {
        let len = contigs.get(r.contig as usize).context("CDS on a contig the genome lacks")?.seq.len() as u64;
        let crosses = r.iv.iter().any(|&(s, e)| s <= len && e > len);
        keyed.push(((rank[&r.contig], !crosses), r));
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
        let mut f = Files::default();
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
            for fix in &self.fixes {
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
        if start == 0 || start > len || end > 2 * len {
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
    let checked = check_cds(&g, input, contigs, false);
    if checked.is_err() && check_cds(&g, input, contigs, true).is_ok() {
        g.style |= STYLE_FRAME;
    } else {
        checked?;
    }
    // the ends of genes, from the genome where they can be
    g.ptable = match g.table {
        0 => g.features().find(|f| f.ftype == "CDS").and_then(|f| f.attr("transl_table")).and_then(|t| t.parse().ok()).filter(|&t| genes::genetic_code(t).is_some()).unwrap_or(11),
        t => t,
    };
    g.ends = g.features().map(|f| end_code(&contigs[f.contig as usize].seq, f, g.ptable)).collect();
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
        let mut best = (usize::MAX, 0);
        for (i, (form, style, types)) in candidates.iter().enumerate() {
            (g.form, g.style, g.ffn_types) = (*form, style | frame, types.clone());
            let (fna, faa) = rule_records(&g, contigs, !prot, prot)?;
            let heads = if prot { faa } else { fna };
            let misses = heads.iter().filter(|h| !given_heads.contains(h.0.as_slice())).count() + recs.len().abs_diff(heads.len());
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
        let rule = match find_order(rule, &recs) {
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
    Ok((g, files.hash()))
}


/// Check that the CDS fit the genome: one contig and strand per CDS, a known translation table
/// that the genes table does not contradict, and a stop codon at the 3' end unless the CDS is
/// partial there or a pseudogene. With `frame`, column 8 is not the phase ([`STYLE_FRAME`]).
fn check_cds(g: &GffGenome, input: &genes::GeneInput, contigs: &[RawContig], frame: bool) -> Result<()> {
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
        if let (Some(stated), Some(given)) = (rec_attr(&feats, &r, "transl_table"), input.table) {
            if stated != given.to_string() {
                bail!("{}: the GFF states translation table {stated}, the genes table {given}", what());
            }
        }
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
        // ascending order, which is wrong for a CDS across the origin
        if r.iv.len() > 1 && !r.pseudo && r.iv[0].0 == 1 && r.iv.last().is_some_and(|&(_, e)| e == len) {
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

/// The value as stored: the line's locus tag and coordinates replaced by markers.
fn encode_value(key: &str, v: &str, locus: Option<&str>, prev_locus: &str, coords: &str) -> Vec<u8> {
    if key == "locus_tag" {
        if v == prev_locus && !v.is_empty() {
            return vec![M_SAME];
        }
        if next_tag(prev_locus).as_deref() == Some(v) {
            return vec![M_NEXT];
        }
        return v.as_bytes().to_vec();
    }
    let mut s = v.as_bytes().to_vec();
    if v.contains(coords) {
        s = replace(&s, coords.as_bytes(), M_COORDS);
    }
    if let Some(l) = locus.filter(|l| l.len() >= 3) {
        s = replace(&s, l.as_bytes(), M_LOCUS);
    }
    s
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

const FIXED: [&str; 16] = ["head", "other", "kind", "contig", "shape_dict", "shape", "start", "len", "score", "fix_rec", "fix_kind", "fix_pre", "fix_suf", "fix_mid", "end", "order"];
/// Version 2 blobs have the first 15 columns.
const FIXED_V2: usize = 15;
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
/// Attribute value columns are named `v:<key>`.
const VALUE_PREFIX: &str = "v:";

fn shape_key(f: &Feature) -> String {
    format!("{}\t{}\t{}\t{}\t{}", f.source, f.ftype, f.strand as char, f.phase as char, f.layout)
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
    w.u8(BLOB_VERSION_FORMS);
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
    let back = GffBlob::from_columns(PROFILE_NCBI, BLOB_VERSION_FORMS, vec![entry], &cols, raws).and_then(|b| b.genome(0, contigs)).context("internal error: the stored genes cannot be read back")?;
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
    let mut key_ids: HashMap<String, usize> = HashMap::new();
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
    for o in &g.order {
        head.uvar(o.len() as u64);
        ints[C_ORDER].extend(o.iter().map(|&x| x as u64));
    }
    let (mut prev_contig, mut prev_start, mut prev_len) = (0i64, 0i64, 0i64);
    let mut prev_locus = String::new();
    if g.ends.len() != g.features().count() {
        bail!("end codes missing");
    }
    let mut fi = 0usize;
    let mut last: HashMap<&str, &str> = HashMap::new();
    for l in &g.lines {
        match l {
            Line::Other(s) => {
                ints[C_KIND].push(1);
                c.other.extend_from_slice(s.as_bytes());
                c.other.push(b'\n');
            }
            Line::Feature(f) => {
                ints[C_KIND].push(0);
                if f.contig as i64 != prev_contig {
                    prev_start = 0;
                }
                ints[C_CONTIG].push(genes::zigzag(f.contig as i64 - prev_contig));
                prev_contig = f.contig as i64;
                ints[C_START].push(genes::zigzag(f.start as i64 - prev_start));
                prev_start = f.start as i64;
                let len = f.end as i64 - f.start as i64;
                ints[C_END].push(g.ends[fi] as u64);
                if g.ends[fi] == 0 {
                    ints[C_LEN].push(genes::zigzag(len - prev_len));
                }
                fi += 1;
                prev_len = len;
                let sk = shape_key(f);
                let next = shape_ids.len() as u64;
                let id = *shape_ids.entry(sk.clone()).or_insert_with(|| {
                    c.shapes.push(sk);
                    next
                });
                ints[C_SHAPE].push(id);
                c.score.extend_from_slice(f.score.as_bytes());
                c.score.push(b'\n');
                let name = names.get(f.contig as usize).context("contig out of range")?;
                let coords = coords_of(name, f);
                let locus = f.attr("locus_tag");
                let go = ontology_term(f);
                for (i, (key, v)) in f.keys().zip(&f.values).enumerate() {
                    if v.bytes().any(|b| b < 0x20) {
                        bail!("control character in attribute {key}");
                    }
                    let ki = match key_ids.get(key) {
                        Some(&k) => k,
                        None => {
                            key_ids.insert(key.to_string(), c.keys.len());
                            c.keys.push((key.to_string(), Vec::new()));
                            c.keys.len() - 1
                        }
                    };
                    // a reference never points at an Ontology_term, which is filled in last
                    let refable = |j: usize| f.keys().nth(j) != Some("Ontology_term");
                    match f.values[..i].iter().position(|x| x == v).filter(|&j| key != "locus_tag" && v.len() >= 2 && j < 0xc0 && refable(j)) {
                        Some(j) => c.keys[ki].1.extend_from_slice(&[M_REF, j as u8 + REF_BASE]),
                        None if key == "Ontology_term" && go.as_deref() == Some(v.as_str()) => c.keys[ki].1.push(M_GO),
                        None if key != "locus_tag" && v.len() >= 2 && last.get(key) == Some(&v.as_str()) => c.keys[ki].1.push(M_LAST),
                        None => c.keys[ki].1.extend_from_slice(&encode_value(key, v, locus, &prev_locus, &coords)),
                    }
                    c.keys[ki].1.push(b'\n');
                }
                for (key, v) in f.keys().zip(&f.values) {
                    last.insert(key, v);
                }
                if let Some(l) = locus {
                    prev_locus = l.to_string();
                }
            }
        }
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
    starts: Vec<Cursor>,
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
        if version != BLOB_VERSION && version != BLOB_VERSION_FORMS {
            bail!("not a gene blob of the generic profile");
        }
        let nfixed = if version == BLOB_VERSION { FIXED_V2 } else { FIXED.len() };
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
        let nfixed = if version == BLOB_VERSION { FIXED_V2 } else { FIXED.len() };
        let keys: Vec<String> = names.iter().filter_map(|c| c.strip_prefix(VALUE_PREFIX)).map(str::to_string).collect();
        if names.len() != raws.len() || keys.len() + nfixed != raws.len() {
            bail!("corrupt gene blob: columns");
        }
        let mut ints = vec![Vec::new(); FIXED.len()];
        for c in [C_KIND, C_CONTIG, C_SHAPE, C_START, C_LEN, C_FIX_REC, C_FIX_KIND, C_FIX_PRE, C_FIX_SUF, C_END, C_ORDER] {
            if c < nfixed {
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
            h.u8()?;
            h.uvar()?;
            h.uvar()?;
            h.u8()?;
            h.u8()?;
            h.u8()?;
            let n_fix = usize::try_from(h.uvar()?).ok().filter(|&n| n <= ints[C_FIX_REC].len()).context("corrupt gene blob: corrections")?;
            if version != BLOB_VERSION {
                h.u8()?;
                h.u8()?;
                h.u8()?;
                h.str()?;
                for _ in 0..2 {
                    let k = usize::try_from(h.uvar()?).ok().filter(|&k| k <= ints[C_ORDER].len()).context("corrupt gene blob: record order")?;
                    cur.order = cur.order.checked_add(k).context("corrupt gene blob: record order")?;
                }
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
                    if *ints[C_END].get(cur.feat).context("corrupt gene blob: ends")? == 0 {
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
        let ok = cur.line == ints[C_KIND].len()
            && [C_CONTIG, C_SHAPE, C_START, C_END].iter().all(|&c| ints[c].len() == cur.feat)
            && ints[C_LEN].len() == cur.len
            && [C_FIX_REC, C_FIX_KIND, C_FIX_PRE, C_FIX_SUF].iter().all(|&c| ints[c].len() == cur.fix)
            && ints[C_ORDER].len() == cur.order;
        if !ok {
            bail!("corrupt gene blob: column lengths do not match its directory");
        }
        Ok(GffBlob { profile, version, nfixed, entries, raws, ints, shapes, shape_cols, starts })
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
        let mut g = GffGenome { final_newline: h.u8()? != 0, table: h.u32()?, ptable: h.u32()?, ..Default::default() };
        g.widths = [h.u8()?, h.u8()?];
        g.style = h.u8()?;
        if g.style >= if self.version == BLOB_VERSION { STYLES } else { STYLES * 2 } {
            bail!("corrupt gene blob: style");
        }
        let n_fix = usize::try_from(h.uvar()?).ok().filter(|&n| n <= self.ints[C_FIX_REC].len()).context("corrupt gene blob: corrections")?;
        if self.version != BLOB_VERSION {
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
            for order in &mut g.order {
                let n = h.uvar()? as usize;
                let o = self.ints[C_ORDER].get(c.order..c.order.saturating_add(n)).context("corrupt gene blob: record order")?;
                *order = o.iter().map(|&x| u32::try_from(x).map_err(|_| anyhow::anyhow!("corrupt gene blob: record order"))).collect::<Result<_>>()?;
                c.order += n;
            }
        }
        let (mut prev_contig, mut prev_start, mut prev_len) = (0i64, 0i64, 0i64);
        let mut prev_locus = String::new();
        let mut last: Vec<Option<String>> = vec![None; self.raws.len() - self.nfixed];
        let bad = || anyhow::anyhow!("corrupt gene blob: feature");
        for li in c.line..c.line + e.lines as usize {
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
        let (g2, hash2) = parse_ncbi(&genes::GeneInput { gff: gff.as_bytes(), fna: Some(fna2.as_bytes()), faa: Some(files.faa.as_slice()), table: None }, &c).unwrap();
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
        // no translation table, unless the genes table gives one; tables that disagree
        let none = gff.replace(";transl_table=11", "");
        assert!(refused(&none));
        assert!(parse_ncbi(&genes::GeneInput { gff: none.as_bytes(), table: Some(11), ..Default::default() }, &c).is_ok());
        assert!(parse_ncbi(&genes::GeneInput { gff: gff.as_bytes(), table: Some(4), ..Default::default() }, &c).is_err());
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
        let (g2, _) = parse_ncbi(&genes::GeneInput { gff: gff.as_bytes(), fna: Some(&files.fna), faa: Some(&files.faa), table: None }, &c).unwrap();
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
        let input = genes::GeneInput { gff: gff.as_bytes(), fna: Some(fna.as_bytes()), faa: Some(faa.as_bytes()), table: Some(11) };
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
        let input = genes::GeneInput { gff: gff.as_bytes(), fna: Some(fna.as_bytes()), faa: Some(faa.as_bytes()), table: Some(11) };
        let (g, hash) = parse_gff(&input, &c, PROFILE_GFF).unwrap();
        assert_eq!((g.form, g.style & STYLE_FRAME, &g.order, g.fixes.len()), (FORM_ID, STYLE_FRAME, &[vec![1, 0], vec![1, 0]], 0));
        let blob = encode_blob(&[BlobGenome { index: 0, genes: &g, hash }], &names, PROFILE_GFF).unwrap();
        let files = GffBlob::parse(&blob).unwrap().genome(0, &c).unwrap().render(&c, Want::ALL).unwrap();
        assert_eq!((files.fna.as_slice(), files.faa.as_slice()), (fna.as_bytes(), faa.as_bytes()));
        // with the NCBI profile, column 8 is the phase: the CDS no longer end in a stop
        assert!(parse_gff(&genes::GeneInput { gff: gff.as_bytes(), table: Some(11), ..Default::default() }, &c, PROFILE_NCBI).is_ok_and(|(g, _)| g.style & STYLE_FRAME != 0));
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
        assert_eq!(diff(b"abcdef", b"abXYef"), (2, 2, b"XY".to_vec()));
        assert_eq!(transl_excepts("(pos:complement(10..12),aa:Sec)"), vec![(10, 12, "Sec".to_string())]);
    }
}
