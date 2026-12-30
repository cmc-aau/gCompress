//! Genes stored as coordinates (docs/GENES.md).
//!
//! A *gene set* keeps, for some of an archive's genomes, the gene calls of a GFF file without
//! the gene sequences. A gene is stored as its left end, strand, partial flags and RBS fields;
//! its right end, start codon and GC are worked out from the genome, its sequence is cut from
//! the genome and its protein is translated with the table its GFF states. Prodigal's scores
//! are kept only when asked for. From the stored fields and the genome, Prodigal's three files
//! come back: the GFF, the gene FASTA and the protein FASTA, with the gene GC computed from
//! each gene's own bases.
//!
//! The genes of a pack's genomes are stored in *gene blobs*, written after the packs:
//!
//! ```text
//! "GCZG" | u8 version | u8 flags (bit 0: scores kept) | uvar genomes
//! per genome: uvar index in its pack | uvar contigs | uvar genes | u64le xxh3 of its files
//! uvar columns; per column: name | uvar raw length | uvar stored length
//! the columns, one zstd frame each: integers as byte planes, text as is
//! ```
//!
//! A pack may have several blobs in one set (one per `genes add`); the catalogue's gene set
//! directory says which blob holds the genes of each genome.

use crate::varint::{Reader, Writer};
use anyhow::{bail, Context, Result};
use std::collections::HashMap;
use std::io::Read;
use xxhash_rust::xxh3::Xxh3;

pub const GENE_MAGIC: &[u8; 4] = b"GCZG";
const GENE_VERSION: u8 = 1;
/// A Prodigal blob with genomes of Pyrodigal's or Prodigal-gv's variants of the format (bits 1
/// to 3 of a genome's flags byte).
const GENE_VERSION_VARIANTS: u8 = 3;
/// A Prodigal blob with a genome whose `seqhdr`s end in a carriage return (bit 4 of its flags):
/// its FASTA has CRLF line ends, and Prodigal keeps the `\r` of each header line.
const GENE_VERSION_CR: u8 = 5;
const FLAG_SCORES: u8 = 1;
/// zstd level of the columns.
pub(crate) const COLUMN_LEVEL: i32 = 19;

/// Compress the columns of a gene blob, up to `at_once` side by side: the genes of a full pack
/// are most of a minute's work at this level, and with only a few packs open other threads have
/// time. A large column takes some 100 MB ([`COMPRESS_BYTES`]) while it is compressed.
pub(crate) fn compress_columns(raws: &[Vec<u8>], at_once: usize) -> std::io::Result<Vec<Vec<u8>>> {
    use rayon::prelude::*;
    let next = std::sync::atomic::AtomicUsize::new(0);
    let done: Vec<std::sync::OnceLock<Vec<u8>>> = raws.iter().map(|_| Default::default()).collect();
    (0..at_once.clamp(1, raws.len().max(1))).into_par_iter().with_max_len(1).try_for_each(|_| -> std::io::Result<()> {
        while let Some(i) = Some(next.fetch_add(1, std::sync::atomic::Ordering::Relaxed)).filter(|&i| i < raws.len()) {
            let _ = done[i].set(zstd::bulk::compress(&raws[i], COLUMN_LEVEL)?);
        }
        Ok(())
    })?;
    Ok(done.into_iter().map(|c| c.into_inner().unwrap_or_default()).collect())
}

/// See [`compress_columns`].
pub(crate) const COMPRESS_BYTES: u64 = 100 << 20;
/// Upper bound on a decompressed column.
const MAX_COLUMN_BYTES: u64 = 1 << 34;
/// Profile of a gene set: what its GFF files look like.
pub const PROFILE_PRODIGAL: u8 = 1;

/// The attributes of a Prodigal CDS line, in Prodigal's order.
const ATTR_KEYS: [&str; 13] = ["ID", "partial", "start_type", "rbs_motif", "rbs_spacer", "gc_cont", "conf", "score", "cscore", "sscore", "rscore", "uscore", "tscore"];
/// The attributes that also head each record of the gene and protein FASTA files.
const FASTA_KEYS: usize = 6;
/// Scores, in the order of [`ATTR_KEYS`] from `conf` on.
const N_SCORES: usize = 7;
const CONF: usize = 0;
const SCORE: usize = 1;
const CSCORE: usize = 2;
const SSCORE: usize = 3;
const RSCORE: usize = 4;
const USCORE: usize = 5;
const TSCORE: usize = 6;
/// Bit of [`Scores::negzero`] for column 6 of the GFF line.
const NEGZERO_COL6: u8 = 1 << 7;
/// Partial flags: the gene runs off the left or the right end of its contig.
const LEFT: u8 = 2;
const RIGHT: u8 = 1;

/// NCBI genetic codes: the amino acids of the codons in TCAG order, and the "Starts" line
/// (`M` an initiation codon, `*` a codon that can end a gene), for every table of
/// <https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi> (updated 2024-09-23; numbers 7, 8
/// and 17–20 are not used). `genetic_codes_match_ncbi` checks them against the page's strings.
#[rustfmt::skip]
const CODES: [(u32, &[u8; 64], &[u8; 64]); 27] = [
    (1, b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"---M------**--*----M---------------M----------------------------"),
    (2, b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG", b"----------**--------------------MMMM----------**---M------------"),
    (3, b"FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"----------**----------------------MM---------------M------------"),
    (4, b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"--MM------**-------M------------MMMM---------------M------------"),
    (5, b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG", b"---M------**--------------------MMMM---------------M------------"),
    (6, b"FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"--------------*--------------------M----------------------------"),
    (9, b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG", b"----------**-----------------------M---------------M------------"),
    (10, b"FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"----------**-----------------------M----------------------------"),
    (11, b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"---M------**--*----M------------MMMM---------------M------------"),
    (12, b"FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"----------**--*----M---------------M----------------------------"),
    (13, b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG", b"---M------**----------------------MM---------------M------------"),
    (14, b"FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG", b"-----------*-----------------------M----------------------------"),
    (15, b"FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"----------*---*--------------------M----------------------------"),
    (16, b"FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"----------*---*--------------------M----------------------------"),
    (21, b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG", b"----------**-----------------------M---------------M------------"),
    (22, b"FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"------*---*---*--------------------M----------------------------"),
    (23, b"FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"--*-------**--*-----------------M--M---------------M------------"),
    (24, b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG", b"---M------**-------M---------------M---------------M------------"),
    (25, b"FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"---M------**-----------------------M---------------M------------"),
    (26, b"FFLLSSSSYY**CC*WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"----------**--*----M---------------M----------------------------"),
    (27, b"FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"--------------*--------------------M----------------------------"),
    (28, b"FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"----------**--*--------------------M----------------------------"),
    (29, b"FFLLSSSSYYYYCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"--------------*--------------------M----------------------------"),
    (30, b"FFLLSSSSYYEECC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"--------------*--------------------M----------------------------"),
    (31, b"FFLLSSSSYYEECCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"----------**-----------------------M----------------------------"),
    (32, b"FFLLSSSSYY*WCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", b"---M------*---*----M------------MMMM---------------M------------"),
    (33, b"FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG", b"---M-------*-------M---------------M---------------M------------"),
];

/// The amino acids of NCBI genetic code `table`, for codons in TCAG order.
pub fn genetic_code(table: u32) -> Option<&'static [u8; 64]> {
    CODES.iter().find(|(t, _, _)| *t == table).map(|(_, c, _)| *c)
}

/// Every genetic code with `*` for each codon that can end a gene: the same as [`CODES`] but for
/// tables 27, 28 and 31, where a codon codes inside a gene and ends one at its 3' end.
static STOP_CODES: [[u8; 64]; CODES.len()] = {
    let mut out = [[0u8; 64]; CODES.len()];
    let mut t = 0;
    while t < CODES.len() {
        let mut i = 0;
        while i < 64 {
            out[t][i] = if CODES[t].2[i] == b'*' { b'*' } else { CODES[t].1[i] };
            i += 1;
        }
        t += 1;
    }
    out
};

/// Genetic code `table` for finding where genes end: its amino acids, with `*` for every codon
/// that can end a gene (see [`STOP_CODES`]). Proteins are translated with [`genetic_code`].
pub fn stop_code(table: u32) -> Option<&'static [u8; 64]> {
    CODES.iter().position(|(t, _, _)| *t == table).map(|i| &STOP_CODES[i])
}

/// NCBI's "Starts" line of genetic code `table`, for codons in TCAG order: `M` where the codon
/// can start a gene, `*` where it can end one.
pub fn starts_line(table: u32) -> Option<&'static [u8; 64]> {
    CODES.iter().find(|(t, _, _)| *t == table).map(|(_, _, s)| *s)
}

/// Whether codon `c` can end a gene in `table`: a stop codon, or, in tables 27, 28 and 31, a
/// codon that codes for an amino acid inside a gene but ends one at its 3' end.
pub fn ends_gene(table: u32, c: [u8; 3]) -> bool {
    stop_code(table).is_some_and(|code| amino(code, &c) == b'*')
}

/// The index of a base in TCAG order, the order of the genetic codes' codons; 4 for any other
/// byte. In this order a base's complement has its index with bit 1 flipped (T-A, C-G).
static BASE_INDEX: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'T' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'A' as usize] = 2;
    t[b'G' as usize] = 3;
    t
};

/// The index of codon `a b c` in a genetic code; 64 or more if it has an N.
#[inline(always)]
pub(crate) fn codon_index(a: u8, b: u8, c: u8) -> usize {
    let (a, b, c) = (BASE_INDEX[a as usize] as usize, BASE_INDEX[b as usize] as usize, BASE_INDEX[c as usize] as usize);
    if (a | b | c) & 4 != 0 { 64 } else { a * 16 + b * 4 + c }
}

/// The index of the minus-strand codon whose bases are `seq[i..i + 3]` on the plus strand.
#[inline(always)]
fn minus_codon_index(seq: &[u8], i: usize) -> usize {
    let (a, b, c) = (BASE_INDEX[seq[i + 2] as usize] as usize, BASE_INDEX[seq[i + 1] as usize] as usize, BASE_INDEX[seq[i] as usize] as usize);
    if (a | b | c) & 4 != 0 { 64 } else { (a ^ 2) * 16 + (b ^ 2) * 4 + (c ^ 2) }
}

/// The indices of ATG, GTG and TTG, the start codons.
const START_INDICES: [usize; 3] = [35, 51, 3];

/// The amino acid of a codon (three bases of a gene's own strand); `X` if it has an N.
#[inline(always)]
fn amino(code: &[u8; 64], c: &[u8]) -> u8 {
    code.get(codon_index(c[0], c[1], c[2])).copied().unwrap_or(b'X')
}

/// The complement of a base of a contig as gCompress reads it (A, C, G, T or N).
static COMPLEMENT: [u8; 256] = {
    let mut t = [b'N'; 256];
    t[b'A' as usize] = b'T';
    t[b'C' as usize] = b'G';
    t[b'G' as usize] = b'C';
    t[b'T' as usize] = b'A';
    t
};

fn complement(b: u8) -> u8 {
    COMPLEMENT[b as usize]
}

fn is_start(c: &[u8]) -> bool {
    matches!(c, b"ATG" | b"GTG" | b"TTG")
}

/// The codon of the minus strand whose bases are `seq[i..i + 3]` on the plus strand.
fn minus_codon(seq: &[u8], i: usize) -> [u8; 3] {
    [complement(seq[i + 2]), complement(seq[i + 1]), complement(seq[i])]
}

/// One sequence of a genome, as a gene caller reads it.
#[derive(Clone, Debug, Default)]
pub struct Contig {
    /// The header line, without `>`.
    pub header: Vec<u8>,
    /// Letters only: A, C, G and T in upper case, any other letter as N (Prodigal's view).
    pub seq: Vec<u8>,
}

impl Contig {
    /// The sequence name: the header up to its first space or tab.
    pub fn name(&self) -> &[u8] {
        let end = self.header.iter().position(|&b| b == b' ' || b == b'\t').unwrap_or(self.header.len());
        &self.header[..end]
    }
}

/// The name the gene caller of `source` gives contig `c`: its name, or for a header line with
/// none, `Prodigal_Seq_<n>` as Prodigal and Prodigal-gv write (Pyrodigal leaves it empty).
fn seq_id<'a>(source: &str, c: usize, contig: &'a Contig) -> std::borrow::Cow<'a, [u8]> {
    match contig.name() {
        b"" if !source.starts_with("pyrodigal") => format!("Prodigal_Seq_{}", c + 1).into_bytes().into(),
        name => name.into(),
    }
}

/// The bytes between a header of `fasta` and the next one: room for a sequence that then never
/// has to grow.
pub(crate) fn record_room(fasta: &[u8], header: &[u8]) -> usize {
    let from = (header.as_ptr() as usize + header.len()).saturating_sub(fasta.as_ptr() as usize).min(fasta.len());
    memchr::memchr(b'>', &fasta[from..]).unwrap_or(fasta.len() - from)
}

/// The contigs of a FASTA file, as a gene caller reads them: a header line starts a record,
/// and of the lines that follow, only the characters from `A` to `z` count, as Prodigal reads
/// them.
pub fn contigs_of(fasta: &[u8]) -> Vec<Contig> {
    // each byte as Prodigal reads it: A, C, G and T in either case as themselves, any other
    // character from `A` to `z` as N, and the rest dropped (0). No table: this vectorizes
    fn view(b: u8) -> u8 {
        let u = b & 0xdf;
        let base = (u == b'A') | (u == b'C') | (u == b'G') | (u == b'T');
        let letter = b.wrapping_sub(b'A') <= b'z' - b'A';
        (if base { u } else { b'N' }) & (letter as u8).wrapping_neg()
    }
    let mut out: Vec<Contig> = Vec::new();
    for line in memchr::memchr_iter(b'\n', fasta).chain([fasta.len()]).scan(0, |from, end| {
        let line = &fasta[(*from).min(end)..end];
        *from = end + 1;
        Some(line)
    }) {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if let Some(h) = line.strip_prefix(b">") {
            out.push(Contig { header: h.to_vec(), seq: Vec::with_capacity(record_room(fasta, h)) });
        } else if let Some(c) = out.last_mut() {
            let from = c.seq.len();
            c.seq.extend(line.iter().map(|&b| view(b)));
            if memchr::memchr(0, &c.seq[from..]).is_some() {
                let mut to = from;
                for i in from..c.seq.len() {
                    if c.seq[i] != 0 {
                        c.seq[to] = c.seq[i];
                        to += 1;
                    }
                }
                c.seq.truncate(to);
            }
        }
    }
    out
}

/// One gene. Positions count from 1, both ends included, on the plus strand.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Gene {
    pub start: u64,
    pub end: u64,
    pub minus: bool,
    /// [`LEFT`] and [`RIGHT`]: the gene runs off that end of its contig.
    pub partial: u8,
    /// Index of its RBS motif and spacer in [`GenomeGenes::rbs`].
    pub rbs: u32,
}

/// Prodigal's scores of one gene, in hundredths, and column 6 of its GFF line in tenths.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Scores {
    pub v: [i64; N_SCORES],
    pub col6: i64,
    /// Values printed as `-0.00` (bit i for score i) or `-0.0` ([`NEGZERO_COL6`]).
    pub negzero: u8,
}

/// The stored genes of one genome.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct GenomeGenes {
    /// `##gff-version  3`, as written.
    pub version_line: String,
    /// The `seqhdr` of the Sequence Data lines is the whole header line, not just its name.
    pub full_headers: bool,
    /// The GFF's gene IDs are `<contig name>_<n>`, not `<seqnum>_<n>` (Pyrodigal); the FASTA
    /// headers keep `<seqnum>_<n>`.
    pub id_by_name: bool,
    /// Each gene states `genetic_code=<its contig's table>` after `rbs_spacer` (Prodigal-gv).
    pub genetic_code_attr: bool,
    /// The version line is repeated before each contig's Sequence Data line (Pyrodigal).
    pub version_per_contig: bool,
    /// Every `seqhdr` ends in the carriage return of a header line with a CRLF line end, which
    /// Prodigal keeps in it (and leaves out of the sequence name).
    pub header_cr: bool,
    /// Column 2 of the gene lines.
    pub source: String,
    /// The distinct `# Model Data:` lines.
    pub models: Vec<String>,
    /// The Model Data line of each contig, as an index into `models`.
    pub contig_model: Vec<u32>,
    /// Translation table for the contigs whose Model Data line states none (0: every line
    /// states one).
    pub table: u32,
    /// Genes on each contig.
    pub contig_genes: Vec<u32>,
    /// RBS motif and spacer, `motif\tspacer`.
    pub rbs: Vec<String>,
    pub genes: Vec<Gene>,
    /// One per gene when scores are kept.
    pub scores: Option<Vec<Scores>>,
}

/// The translation table a Model Data line states, if any.
fn model_table(line: &str) -> Option<u32> {
    let rest = &line[line.find("transl_table=")? + "transl_table=".len()..];
    let end = rest.bytes().position(|b| !b.is_ascii_digit()).unwrap_or(rest.len());
    rest[..end].parse().ok()
}

impl GenomeGenes {
    /// The translation table of each contig.
    pub fn contig_tables(&self) -> Result<Vec<u32>> {
        self.contig_model
            .iter()
            .map(|&m| {
                let line = self.models.get(m as usize).context("Model Data line out of range")?;
                match (model_table(line), self.table) {
                    (Some(t), _) => Ok(t),
                    (None, 0) => bail!("no translation table: a Model Data line states none"),
                    (None, t) => Ok(t),
                }
            })
            .collect()
    }

    pub fn n_genes(&self) -> usize {
        self.genes.len()
    }
}

/// A number printed with `decimals` digits after the point, as an integer, and whether it was
/// printed as a negative zero. `None` unless it is printed as `%.{decimals}f` would print it.
fn parse_fixed(s: &str, decimals: usize) -> Option<(i64, bool)> {
    let (neg, body) = match s.strip_prefix('-') {
        Some(b) => (true, b),
        None => (false, s),
    };
    let (int, frac) = body.split_once('.')?;
    let digits = |t: &str| !t.is_empty() && t.bytes().all(|b| b.is_ascii_digit());
    if !digits(int) || !digits(frac) || frac.len() != decimals || (int.len() > 1 && int.starts_with('0')) || int.len() > 12 {
        return None;
    }
    let v = int.parse::<i64>().ok()? * 10i64.pow(decimals as u32) + frac.parse::<i64>().ok()?;
    Some(if neg { (-v, v == 0) } else { (v, false) })
}

fn push_fixed(out: &mut Vec<u8>, v: i64, negzero: bool, decimals: usize) {
    use std::io::Write;
    if v < 0 || negzero {
        out.push(b'-');
    }
    let (a, p) = (v.unsigned_abs(), 10u64.pow(decimals as u32));
    let _ = write!(out, "{}.{:0w$}", a / p, a % p, w = decimals);
}

/// Column 6 as predicted from `score`: tenths, rounded half away from zero.
fn predict_col6(score: i64) -> i64 {
    let t = ((score.unsigned_abs() + 5) / 10) as i64;
    if score < 0 {
        -t
    } else {
        t
    }
}

/// The GC content of bases `[s, e]` (from 1), as `%.3f` prints it.
fn gene_gc(seq: &[u8], s: u64, e: u64) -> String {
    let bases = &seq[s as usize - 1..e as usize];
    let gc = bases.iter().filter(|&&b| b == b'G' || b == b'C').count();
    format!("{:.3}", gc as f64 / bases.len() as f64)
}

/// The `gc_cont` the gene caller wrote for a gene, which ties a GFF to the sequence it was called
/// on: the share of the gene's bases that are not A or T (the caller reads every letter other
/// than A, C, G and T as N, and counts N as G or C). On the minus strand, Prodigal and Pyrodigal
/// (`calc_orf_gc`) count the stop codon and then each later codon's bases two positions to the
/// right (past the contig's end counts as A or T); Prodigal-gv (`own_minus`) counts the gene's own.
fn caller_gc(seq: &[u8], g: &Gene, own_minus: bool) -> String {
    let gc = |i: usize| (i < seq.len() && seq[i] != b'A' && seq[i] != b'T') as usize;
    let (s, e) = (g.start as usize - 1, g.end as usize);
    let n: usize = if !g.minus || own_minus {
        (s..e).map(gc).sum()
    } else {
        (s..s + 3).map(gc).sum::<usize>() + (1..(e - s) / 3).map(|k| (s + 3 * k + 2..s + 3 * k + 5).map(gc).sum::<usize>()).sum::<usize>()
    };
    format!("{:.3}", n as f64 / (e - s) as f64)
}

/// The right end of a gene whose 3' (plus strand) or 5' (minus strand) end runs off the right
/// end of its contig: the last whole codon.
fn edge_end(len: u64, s: u64) -> u64 {
    s - 1 + 3 * ((len + 1 - s) / 3)
}

/// The right end of a complete plus-strand gene starting at `s`: the end of its first in-frame
/// stop codon.
fn stop_end(seq: &[u8], s: u64, code: &[u8; 64]) -> Option<u64> {
    let mut i = s as usize - 1;
    while i + 3 <= seq.len() {
        if amino(code, &seq[i..i + 3]) == b'*' {
            return Some(i as u64 + 3);
        }
        i += 3;
    }
    None
}

/// The right ends of the candidate start codons of a minus-strand gene whose left end is `s`:
/// in-frame ATG, GTG and TTG from the codon after the stop (from the first codon when the 3' end
/// runs off the contig) up to the next in-frame stop or the contig's end, nearest first. They
/// replace what `out` holds, which is used again for every gene: a list of its own for each of
/// R232's 3 billion genes had the threads waiting for the allocator.
fn start_candidates(seq: &[u8], s: u64, left_partial: bool, code: &[u8; 64], out: &mut Vec<u64>) {
    out.clear();
    let mut i = s as usize - 1 + if left_partial { 0 } else { 3 };
    while i + 3 <= seq.len() {
        let k = minus_codon_index(seq, i);
        if code.get(k) == Some(&b'*') {
            break;
        }
        if START_INDICES.contains(&k) {
            out.push(i as u64 + 3);
        }
        i += 3;
    }
}

/// How a gene's right end is stored: derived by rule, or as the index of its start codon among
/// the candidates, counted from the far end (minus-strand genes with a complete 5' end).
fn right_end_index(seq: &[u8], g: &Gene, code: &[u8; 64], c: &mut Vec<u64>) -> Result<Option<u32>> {
    let len = seq.len() as u64;
    if g.minus && g.partial & LEFT == 0 && amino(code, &minus_codon(seq, g.start as usize - 1)) != b'*' {
        bail!("does not end in a stop codon");
    }
    if g.partial & RIGHT != 0 {
        if g.end != edge_end(len, g.start) {
            bail!("runs off the right end of its contig but does not end at its last whole codon");
        }
        return Ok(None);
    }
    if !g.minus {
        return match stop_end(seq, g.start, code) {
            Some(e) if e == g.end => Ok(None),
            Some(e) => bail!("does not end at its first in-frame stop codon (at {e})"),
            None => bail!("has no in-frame stop codon"),
        };
    }
    start_candidates(seq, g.start, g.partial & LEFT != 0, code, c);
    match c.iter().position(|&e| e == g.end) {
        Some(i) => Ok(Some((c.len() - 1 - i) as u32)),
        None => bail!("does not start at an in-frame start codon after its stop codon"),
    }
}

/// The right end of a gene from its stored form; `k` is the start index for a minus-strand
/// gene with a complete 5' end, and `c` a list to work in.
fn right_end(seq: &[u8], start: u64, minus: bool, partial: u8, k: Option<u64>, code: &[u8; 64], c: &mut Vec<u64>) -> Result<u64> {
    let len = seq.len() as u64;
    if partial & RIGHT != 0 {
        return Ok(edge_end(len, start));
    }
    if !minus {
        return stop_end(seq, start, code).context("corrupt gene blob: a gene has no stop codon");
    }
    start_candidates(seq, start, partial & LEFT != 0, code, c);
    let k = k.context("corrupt gene blob: start index missing")? as usize;
    if k >= c.len() {
        bail!("corrupt gene blob: start index out of range");
    }
    Ok(c[c.len() - 1 - k])
}

/// The bases of a gene, on its own strand, in place of what `out` holds.
fn gene_bases(seq: &[u8], g: &Gene, out: &mut Vec<u8>) {
    out.clear();
    let b = &seq[g.start as usize - 1..g.end as usize];
    if g.minus {
        out.extend(b.iter().rev().map(|&x| complement(x)));
    } else {
        out.extend_from_slice(b);
    }
}

/// The 5' end runs off the contig.
fn five_edge(g: &Gene) -> bool {
    g.partial & if g.minus { RIGHT } else { LEFT } != 0
}

fn start_type_str(t: &[u8; 4]) -> &str {
    std::str::from_utf8(if t[3] == 0 { &t[..3] } else { &t[..] }).unwrap_or("?")
}

/// The input of one genome: its GFF, and optionally the gene and protein FASTA files to check
/// against, and a translation table for contigs whose GFF states none.
#[derive(Clone, Copy, Debug, Default)]
pub struct GeneInput<'a> {
    pub gff: &'a [u8],
    pub fna: Option<&'a [u8]>,
    pub faa: Option<&'a [u8]>,
    /// The transcript FASTA (generic profiles only).
    pub rna: Option<&'a [u8]>,
    pub table: Option<u32>,
}

/// Check that a Prodigal GFF was called on `contigs`, and return what is stored of it and the
/// xxh3 of the files gCompress writes for it. The GFF, and the gene and protein files when
/// given, must come back exactly from what is stored, apart from the gene GC (computed from
/// the gene) and, when scores are not kept, the scores.
pub fn parse_prodigal(input: &GeneInput, contigs: &[Contig], keep_scores: bool) -> Result<(GenomeGenes, u64)> {
    let text = std::str::from_utf8(input.gff).context("the GFF is not UTF-8 text")?;
    if text.is_empty() {
        bail!("the GFF file is empty");
    }
    let body = text.strip_suffix('\n').context("the GFF does not end with a newline")?;
    let mut lines = body.split('\n').enumerate();
    let version_line = lines.next().map(|(_, l)| l).unwrap_or("");
    if !version_line.starts_with("##gff-version") {
        bail!("line 1 is not a ##gff-version line");
    }
    let mut g = GenomeGenes { version_line: version_line.to_string(), scores: keep_scores.then(Vec::new), ..Default::default() };
    if let Some(t) = input.table {
        if genetic_code(t).is_none() {
            bail!("translation table {t} is not one gCompress knows");
        }
    }
    // the GFF as gCompress gives it back: Prodigal's, with gene GC from the gene
    let mut expected: Vec<u8> = Vec::with_capacity(input.gff.len());
    expected.extend_from_slice(version_line.as_bytes());
    expected.push(b'\n');
    let mut gene_gcs: Vec<String> = Vec::new();
    let mut candidates = Vec::new();
    let mut seqhdrs: Vec<&str> = Vec::new();
    // where the Sequence Data line of each contig goes in `expected`, once the header choice is known
    let mut marks: Vec<usize> = Vec::new();
    let mut model_ids: HashMap<&str, u32> = HashMap::new();
    let mut rbs_ids: HashMap<String, u32> = HashMap::new();
    let mut code: &[u8; 64] = CODES[0].1;
    let mut cur_table = 0u32;
    let mut table_used = false;
    let mut repeats = 0usize;
    while let Some((i, line)) = lines.next() {
        let n = i + 1;
        if line == version_line && !seqhdrs.is_empty() {
            // Pyrodigal: before every contig's Sequence Data line
            repeats += 1;
            expected.extend_from_slice(line.as_bytes());
            expected.push(b'\n');
            continue;
        }
        if let Some(rest) = line.strip_prefix("# Sequence Data: ") {
            let c = seqhdrs.len();
            let contig = contigs.get(c).with_context(|| format!("line {n}: the GFF has more sequences than the genome ({})", contigs.len()))?;
            let name = String::from_utf8_lossy(contig.name());
            let rest = rest.strip_prefix(&format!("seqnum={};", c + 1)).with_context(|| format!("line {n}: expected seqnum={}", c + 1))?;
            let rest = rest.strip_prefix(&format!("seqlen={};", contig.seq.len())).with_context(|| format!("line {n}: contig {} ({name}) has {} bases in the genome: {line}", c + 1, contig.seq.len()))?;
            let hdr = rest.strip_prefix("seqhdr=\"").and_then(|r| r.strip_suffix('"')).with_context(|| format!("line {n}: expected seqhdr=\"...\""))?;
            seqhdrs.push(hdr);
            let model = match lines.next() {
                Some((_, l)) if l.starts_with("# Model Data: ") => l,
                _ => bail!("line {}: expected a # Model Data line", n + 1),
            };
            let id = *model_ids.entry(model).or_insert_with(|| {
                g.models.push(model.to_string());
                (g.models.len() - 1) as u32
            });
            g.contig_model.push(id);
            g.contig_genes.push(0);
            let table = match (model_table(model), input.table) {
                (Some(a), Some(b)) if a != b => bail!("line {}: the GFF states translation table {a}, the genes table {b}", n + 1),
                (Some(a), _) => a,
                (None, Some(b)) => {
                    table_used = true;
                    b
                }
                (None, None) => bail!("line {}: no translation table: the Model Data line states no transl_table and the genes table gives none", n + 1),
            };
            code = stop_code(table).with_context(|| format!("line {}: translation table {table} is not one gCompress knows", n + 1))?;
            cur_table = table;
            marks.push(expected.len());
            expected.extend_from_slice(model.as_bytes());
            expected.push(b'\n');
            continue;
        }
        if line.starts_with('#') {
            bail!("line {n}: unexpected comment line: {line}");
        }
        let c = seqhdrs.len().checked_sub(1).with_context(|| format!("line {n}: a gene before the first # Sequence Data line"))?;
        let contig = &contigs[c];
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() != 9 {
            bail!("line {n}: expected 9 tab-separated columns, found {}", f.len());
        }
        let id = seq_id(f[1], c, contig);
        if f[0].as_bytes() != &*id {
            bail!("line {n}: sequence {} is not contig {} of the genome ({})", f[0], c + 1, String::from_utf8_lossy(&id));
        }
        if g.genes.is_empty() {
            g.source = f[1].to_string();
        } else if f[1] != g.source {
            bail!("line {n}: source {} differs from the first gene's ({})", f[1], g.source);
        }
        if f[2] != "CDS" || f[7] != "0" {
            bail!("line {n}: expected a CDS with phase 0");
        }
        let pos = |s: &str| s.parse::<u64>().ok().filter(|v| v.to_string() == s);
        let (Some(s), Some(e)) = (pos(f[3]), pos(f[4])) else { bail!("line {n}: bad coordinates") };
        let minus = match f[6] {
            "+" => false,
            "-" => true,
            _ => bail!("line {n}: bad strand {}", f[6]),
        };
        let attrs = f[8].strip_suffix(';').with_context(|| format!("line {n}: the attributes do not end with ';'"))?;
        let mut pieces: Vec<&str> = attrs.split(';').collect();
        // Prodigal-gv: genetic_code=<table> after rbs_spacer, on every gene or none
        let gcode = pieces.get(5).is_some_and(|p| p.starts_with("genetic_code="));
        if g.genes.is_empty() {
            g.genetic_code_attr = gcode;
        } else if gcode != g.genetic_code_attr {
            bail!("line {n}: genetic_code is stated on some genes and not others");
        }
        if gcode {
            let v = pieces.remove(5);
            if v != format!("genetic_code={cur_table}") {
                bail!("line {n}: {v}, but the contig's translation table is {cur_table}");
            }
        }
        let mut vals = [""; 13];
        // a GFF that gCompress wrote from a set without scores ends at gc_cont
        let unscored = !keep_scores && f[5] == "." && pieces.len() == FASTA_KEYS;
        let n_keys = if unscored { FASTA_KEYS } else { ATTR_KEYS.len() };
        let mut it = pieces.into_iter();
        for (k, key) in ATTR_KEYS[..n_keys].iter().enumerate() {
            vals[k] = it.next().and_then(|kv| kv.strip_prefix(key)).and_then(|r| r.strip_prefix('=')).with_context(|| format!("line {n}: expected attribute {key} (Prodigal's attributes, in Prodigal's order)"))?;
        }
        if it.next().is_some() {
            bail!("line {n}: more attributes than Prodigal writes");
        }
        g.contig_genes[c] += 1;
        let k = g.contig_genes[c];
        // Prodigal numbers genes by contig number (1_1); Pyrodigal by contig name (contig_1)
        let by_num = format!("{}_{k}", c + 1);
        let by_name = format!("{name}_{k}", name = String::from_utf8_lossy(contig.name()));
        if g.genes.is_empty() {
            g.id_by_name = vals[0] != by_num && vals[0] == by_name;
        }
        let want_id = if g.id_by_name { &by_name } else { &by_num };
        if vals[0] != *want_id {
            bail!("line {n}: ID {} is not {want_id}", vals[0]);
        }
        let partial = match vals[1] {
            "00" => 0,
            "01" => RIGHT,
            "10" => LEFT,
            "11" => LEFT | RIGHT,
            p => bail!("line {n}: bad partial flags {p}"),
        };
        let rbs = format!("{}\t{}", vals[3], vals[4]);
        let next_rbs = rbs_ids.len() as u32;
        let rbs_id = *rbs_ids.entry(rbs.clone()).or_insert(next_rbs);
        if rbs_id == next_rbs {
            g.rbs.push(rbs);
        }
        if parse_fixed(vals[5], 3).is_none() {
            bail!("line {n}: bad gc_cont {}", vals[5]);
        }
        let mut sc = Scores::default();
        for k in 0..if unscored { 0 } else { N_SCORES } {
            let (v, nz) = parse_fixed(vals[6 + k], 2).with_context(|| format!("line {n}: bad {} {}", ATTR_KEYS[6 + k], vals[6 + k]))?;
            sc.v[k] = v;
            sc.negzero |= (nz as u8) << k;
        }
        let (col6, nz) = if unscored { Some((0, false)) } else { parse_fixed(f[5], 1) }.with_context(|| format!("line {n}: bad score {} in column 6", f[5]))?;
        sc.col6 = col6;
        sc.negzero |= if nz { NEGZERO_COL6 } else { 0 };
        let len = contig.seq.len() as u64;
        if s == 0 || s > e || e > len {
            bail!("line {n}: gene {}..{e} lies outside contig {} ({len} bases)", s, String::from_utf8_lossy(contig.name()));
        }
        if (e - s + 1) % 3 != 0 {
            bail!("line {n}: gene length {} is not a multiple of 3", e - s + 1);
        }
        let gene = Gene { start: s, end: e, minus, partial, rbs: rbs_id };
        right_end_index(&contig.seq, &gene, code, &mut candidates).with_context(|| {
            let why = prodigal_table_bug(cur_table).map_or(String::new(), |b| format!(" ({b}; gCompress follows NCBI)"));
            format!("line {n}: the gene at {s}..{e} ({}) does not fit the genome's sequence{why}", f[6])
        })?;
        // the one value of the GFF that depends on every base of a gene: as the caller computes
        // it, or as gCompress writes it (a GFF that gCompress extracted)
        let gc = gene_gc(&contig.seq, s, e);
        let caller = caller_gc(&contig.seq, &gene, f[1].ends_with("-gv"));
        if vals[5] != caller && vals[5] != gc {
            bail!("line {n}: the gene at {s}..{e} ({}) has gc_cont={}, but its bases in the genome as stored give {caller}: the genes were called on a different sequence", f[6], vals[5]);
        }
        // the line as gCompress writes it
        expected.extend_from_slice(f[..5].join("\t").as_bytes());
        expected.push(b'\t');
        expected.extend_from_slice(if keep_scores { f[5] } else { "." }.as_bytes());
        expected.extend_from_slice(format!("\t{}\t0\t", f[6]).as_bytes());
        let cut = if keep_scores { ATTR_KEYS.len() } else { FASTA_KEYS };
        for (k, key) in ATTR_KEYS[..cut].iter().enumerate() {
            let v = if *key == "gc_cont" { gc.as_str() } else { vals[k] };
            expected.extend_from_slice(format!("{key}={v};").as_bytes());
            if *key == "rbs_spacer" && g.genetic_code_attr {
                expected.extend_from_slice(format!("genetic_code={cur_table};").as_bytes());
            }
        }
        expected.push(b'\n');
        gene_gcs.push(gc);
        g.genes.push(gene);
        if let Some(v) = g.scores.as_mut() {
            v.push(sc);
        }
    }
    if seqhdrs.len() != contigs.len() {
        bail!("the GFF describes {} sequences; the genome has {}", seqhdrs.len(), contigs.len());
    }
    if repeats != 0 && repeats != contigs.len() - 1 {
        bail!("the version line is repeated {repeats} times; expected once per contig after the first, or never");
    }
    g.version_per_contig = repeats != 0;
    // seqhdr is either every contig's name or every contig's whole header line; with CRLF
    // line ends, Prodigal keeps the '\r' at its end
    g.header_cr = !seqhdrs.is_empty() && seqhdrs.iter().all(|h| h.ends_with('\r'));
    let strip = |h: &str| -> Vec<u8> { h.as_bytes()[..h.len() - usize::from(g.header_cr)].to_vec() };
    g.full_headers = seqhdrs.iter().zip(contigs).any(|(h, c)| strip(h) != c.name());
    for (i, (h, c)) in seqhdrs.iter().zip(contigs).enumerate() {
        let want: &[u8] = if g.full_headers { &c.header } else { c.name() };
        if strip(h) != want {
            bail!("contig {}: seqhdr \"{h}\" is neither the name nor the header line of the genome's contig ({})", i + 1, String::from_utf8_lossy(&c.header));
        }
    }
    if table_used {
        g.table = input.table.unwrap_or(0);
    }
    // put the Sequence Data lines in
    let mut exp = Vec::with_capacity(expected.len() + 64 * contigs.len());
    let mut from = 0;
    for (c, &m) in marks.iter().enumerate() {
        exp.extend_from_slice(&expected[from..m]);
        sequence_data_line(&mut exp, c, &contigs[c], &g);
        from = m;
    }
    exp.extend_from_slice(&expected[from..]);
    let files = render(&g, contigs, Want::ALL)?;
    first_difference("GFF", &exp, &files.gff)?;
    let with_gc = |fasta: &[u8]| -> Vec<u8> {
        let mut out = Vec::with_capacity(fasta.len());
        let mut gcs = gene_gcs.iter();
        for line in fasta.split_inclusive(|&b| b == b'\n') {
            if line.starts_with(b">") {
                if let (Some(p), Some(gc)) = (memchr::memmem::rfind(line, b";gc_cont="), gcs.next()) {
                    out.extend_from_slice(&line[..p + 9]);
                    out.extend_from_slice(gc.as_bytes());
                    out.push(b'\n');
                    continue;
                }
            }
            out.extend_from_slice(line);
        }
        out
    };
    if let Some(fna) = input.fna {
        first_difference("gene FASTA", &with_gc(fna), &files.fna)?;
    }
    if let Some(faa) = input.faa {
        first_difference("protein FASTA", &with_gc(faa), &files.faa).map_err(|e| match caller_differences(&g).first() {
            Some(d) => e.context(format!("{d}, and gCompress writes the proteins NCBI's table and Prodigal 2.6.3 give")),
            None => e,
        })?;
    }
    Ok((g, files.hash()))
}

/// How Prodigal 2.6.3 translates the tables whose proteins it gets wrong, against NCBI's
/// genetic codes, which gCompress follows.
pub fn prodigal_table_bug(table: u32) -> Option<&'static str> {
    match table {
        10 => Some("Prodigal translates TGA as W in table 10, where NCBI's table 10 has C"),
        16 => Some("Prodigal translates TAG as X in table 16, where NCBI's table 16 has L"),
        24 => Some("Prodigal ends genes at TGA and translates AGA and AGG as R in table 24, where NCBI's table 24 has W, S and K"),
        _ => None,
    }
}

/// Whether a Model Data line is from Prodigal older than 2.6.3, which wrote the first residue of
/// some 5'-partial genes differently.
fn old_prodigal(model: &str) -> bool {
    let Some(i) = model.find("version=Prodigal.v") else { return false };
    let mut v: Vec<u32> = model[i + 18..].split(|c: char| !c.is_ascii_digit() && c != '.').next().unwrap_or("").split('.').map_while(|x| x.parse().ok()).collect();
    // 2.50 and 2.60 are 2.5.0 and 2.6.0
    if let [major, minor @ 10..=99] = v[..] {
        v = vec![major, minor / 10, minor % 10];
    }
    !v.is_empty() && v < vec![2, 6, 3]
}

/// Why the proteins gCompress writes for a genome's genes may differ from its caller's protein
/// FASTA: tables Prodigal translates unlike NCBI, and Prodigal before 2.6.3.
pub fn caller_differences(g: &GenomeGenes) -> Vec<String> {
    let mut out = Vec::new();
    let mut tables = g.contig_tables().unwrap_or_default();
    tables.sort_unstable();
    tables.dedup();
    out.extend(tables.into_iter().filter_map(prodigal_table_bug).map(String::from));
    if let Some(m) = g.models.iter().find(|m| old_prodigal(m)) {
        let v = m.split("version=").nth(1).and_then(|r| r.split(';').next()).unwrap_or("");
        out.push(format!("the GFF is from {v}, which translates the first codon of a 5'-partial gene unlike Prodigal 2.6.3"));
    }
    out
}

/// Fail with the first line where `given` (as gCompress would write it) and `rebuilt` differ.
pub(crate) fn first_difference(what: &str, given: &[u8], rebuilt: &[u8]) -> Result<()> {
    if given == rebuilt {
        return Ok(());
    }
    let (mut a, mut b) = (given.split(|&x| x == b'\n'), rebuilt.split(|&x| x == b'\n'));
    let mut n = 0;
    loop {
        n += 1;
        match (a.next(), b.next()) {
            (Some(x), Some(y)) if x == y => continue,
            (x, y) => {
                let show = |l: Option<&[u8]>| l.map_or("(end of file)".to_string(), |l| String::from_utf8_lossy(l).into_owned());
                bail!("the {what} rebuilt from the genome differs at line {n}:\n  given:   {}\n  rebuilt: {}", show(x), show(y));
            }
        }
    }
}

fn sequence_data_line(out: &mut Vec<u8>, c: usize, contig: &Contig, g: &GenomeGenes) {
    out.extend_from_slice(format!("# Sequence Data: seqnum={};seqlen={};seqhdr=\"", c + 1, contig.seq.len()).as_bytes());
    out.extend_from_slice(if g.full_headers { &contig.header } else { contig.name() });
    if g.header_cr {
        out.push(b'\r');
    }
    out.extend_from_slice(b"\"\n");
}

/// Which files to write.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Want {
    pub gff: bool,
    pub fna: bool,
    pub faa: bool,
    /// The transcripts (the generic profiles; Prodigal's genes have none).
    pub rna: bool,
    /// Whatever else the stored checksum is of: the transcripts too, for some genomes.
    pub checked: bool,
    /// Write each gene's `gc_cont` as its gene caller computed it, not the GC of the gene itself
    /// (Prodigal's profile; see [`caller_gc`]). The files then differ from those the stored
    /// checksum is of.
    pub caller_gc: bool,
}

impl Want {
    /// The files that the stored checksum is of.
    pub const ALL: Want = Want { gff: true, fna: true, faa: true, rna: false, checked: true, caller_gc: false };
    pub const NONE: Want = Want { gff: false, fna: false, faa: false, rna: false, checked: false, caller_gc: false };
}

/// The files of one genome's genes.
#[derive(Clone, Debug, Default)]
pub struct Files {
    pub gff: Vec<u8>,
    pub fna: Vec<u8>,
    pub faa: Vec<u8>,
    pub rna: Vec<u8>,
    /// The genome's checksum is of the transcripts too.
    pub rna_checked: bool,
}

impl Files {
    /// The checksum stored for a genome: xxh3 over its GFF, gene FASTA and protein FASTA, and its
    /// transcript FASTA where it is stored with a form of its own.
    pub fn hash(&self) -> u64 {
        let mut h = Xxh3::new();
        for f in [&self.gff, &self.fna, &self.faa].into_iter().chain(self.rna_checked.then_some(&self.rna)) {
            h.update(&(f.len() as u64).to_le_bytes());
            h.update(f);
        }
        h.digest()
    }
}

/// Refuse genes whose bases, summed, are many times their genome's: written out they would take
/// memory without bound, from a gene set of a few bytes (review B69). Genes cover a genome
/// about once, whatever the caller.
pub fn check_gene_bases(genes: u64, genome: u64) -> Result<()> {
    if genes > genome.saturating_mul(16).saturating_add(1 << 20) {
        bail!("the genes add up to {genes} bases, more than 16 times the {genome} of the genome");
    }
    Ok(())
}

fn wrap(out: &mut Vec<u8>, s: &[u8], width: usize) {
    for line in s.chunks(width) {
        out.extend_from_slice(line);
        out.push(b'\n');
    }
}

/// Write the files of a genome's genes: Prodigal's GFF, gene FASTA and protein FASTA.
pub fn render(g: &GenomeGenes, contigs: &[Contig], want: Want) -> Result<Files> {
    if want.rna {
        bail!("these are Prodigal's genes, which have no transcripts");
    }
    if want.fna || want.faa {
        let genes = g.genes.iter().fold(0u64, |n, x| n.saturating_add(x.end.saturating_sub(x.start) + 1));
        check_gene_bases(genes, contigs.iter().map(|c| c.seq.len() as u64).sum())?;
    }
    use std::io::Write;
    if contigs.len() != g.contig_genes.len() {
        bail!("the genes are of a genome with {} contigs; this one has {}", g.contig_genes.len(), contigs.len());
    }
    let tables = g.contig_tables()?;
    let mut f = Files::default();
    // room for about all of each file
    let bases = g.genes.iter().fold(0usize, |n, x| n.saturating_add((x.end.saturating_sub(x.start) + 1) as usize)).min(contigs.iter().map(|c| c.seq.len()).sum::<usize>() * 2);
    let n = g.genes.len();
    if want.gff {
        f.gff.reserve(n * if g.scores.is_some() { 260 } else { 170 } + 200 * contigs.len());
    }
    if want.fna {
        f.fna.reserve(bases + bases / 70 + 200 * n);
    }
    if want.faa {
        f.faa.reserve(bases / 3 + bases / 180 + 200 * n);
    }
    if want.gff {
        f.gff.extend_from_slice(g.version_line.as_bytes());
        f.gff.push(b'\n');
    }
    let mut gi = 0usize;
    let mut attrs: Vec<u8> = Vec::with_capacity(256);
    let (mut protein, mut head, mut on_strand) = (Vec::new(), Vec::new(), Vec::new());
    for (c, contig) in contigs.iter().enumerate() {
        if want.gff {
            if c > 0 && g.version_per_contig {
                f.gff.extend_from_slice(g.version_line.as_bytes());
                f.gff.push(b'\n');
            }
            sequence_data_line(&mut f.gff, c, contig, g);
            f.gff.extend_from_slice(g.models[g.contig_model[c] as usize].as_bytes());
            f.gff.push(b'\n');
        }
        let code = genetic_code(tables[c]).with_context(|| format!("translation table {} is not one gCompress knows", tables[c]))?;
        let stops = stop_code(tables[c]).with_context(|| format!("translation table {} is not one gCompress knows", tables[c]))?;
        let name = &*seq_id(&g.source, c, contig);
        for k in 1..=g.contig_genes[c] as usize {
            let gene = g.genes.get(gi).context("fewer genes than the contigs count")?;
            let sc = g.scores.as_ref().and_then(|v| v.get(gi));
            gi += 1;
            if gene.start == 0 || gene.start > gene.end || gene.end > contig.seq.len() as u64 {
                bail!("gene {}_{k} lies outside its contig", c + 1);
            }
            if gene.end - gene.start < 2 && !five_edge(gene) {
                bail!("gene {}_{k} is shorter than its start codon", c + 1);
            }
            let st = start_key(&contig.seq, gene);
            let (motif, spacer) = g.rbs.get(gene.rbs as usize).and_then(|r| r.split_once('\t')).context("RBS index out of range")?;
            let partial = match gene.partial {
                0 => "00",
                RIGHT => "01",
                LEFT => "10",
                _ => "11",
            };
            // the attributes after ID
            attrs.clear();
            let _ = write!(attrs, ";partial={partial};start_type={};rbs_motif={motif};rbs_spacer={spacer}", start_type_str(&st));
            if g.genetic_code_attr {
                let _ = write!(attrs, ";genetic_code={}", tables[c]);
            }
            let gc = match want.caller_gc {
                true => caller_gc(&contig.seq, gene, g.source.ends_with("-gv")),
                false => gene_gc(&contig.seq, gene.start, gene.end),
            };
            let _ = write!(attrs, ";gc_cont={gc}");
            let strand = if gene.minus { '-' } else { '+' };
            if want.gff {
                f.gff.extend_from_slice(name);
                let _ = write!(f.gff, "\t{}\tCDS\t{}\t{}\t", g.source, gene.start, gene.end);
                match sc {
                    Some(sc) => push_fixed(&mut f.gff, sc.col6, sc.negzero & NEGZERO_COL6 != 0, 1),
                    None => f.gff.push(b'.'),
                }
                let _ = write!(f.gff, "\t{strand}\t0\tID=");
                if g.id_by_name {
                    f.gff.extend_from_slice(contig.name());
                    let _ = write!(f.gff, "_{k}");
                } else {
                    let _ = write!(f.gff, "{}_{k}", c + 1);
                }
                f.gff.extend_from_slice(&attrs);
                if let Some(sc) = sc {
                    for k in 0..N_SCORES {
                        let _ = write!(f.gff, ";{}=", ATTR_KEYS[6 + k]);
                        push_fixed(&mut f.gff, sc.v[k], sc.negzero >> k & 1 != 0, 2);
                    }
                }
                f.gff.extend_from_slice(b";\n");
            }
            if !(want.fna || want.faa) {
                continue;
            }
            head.clear();
            head.push(b'>');
            head.extend_from_slice(name);
            let _ = write!(head, "_{k} # {} # {} # {} # ID={}_{k}", gene.start, gene.end, if gene.minus { "-1" } else { "1" }, c + 1);
            head.extend_from_slice(&attrs);
            head.push(b'\n');
            if want.fna {
                f.fna.extend_from_slice(&head);
                gene_bases(&contig.seq, gene, &mut on_strand);
                wrap(&mut f.fna, &on_strand, 70);
            }
            if want.faa {
                f.faa.extend_from_slice(&head);
                let three_edge = gene.partial & if gene.minus { LEFT } else { RIGHT } != 0;
                let on = &contig.seq[gene.start as usize - 1..gene.end as usize];
                let letter = |code: &[u8; 64], k: usize| code.get(k).copied().unwrap_or(b'X');
                protein.clear();
                if gene.minus {
                    protein.extend(on.as_rchunks::<3>().1.iter().rev().map(|c| letter(code, minus_codon_index(c, 0))));
                } else {
                    protein.extend(on.as_chunks::<3>().0.iter().map(|c| letter(code, codon_index(c[0], c[1], c[2]))));
                }
                // the stop codon, which in tables 27, 28 and 31 codes inside a gene
                if let (Some(last), false) = (protein.last_mut(), three_edge) {
                    let at = if gene.minus { on.len() % 3 } else { on.len() / 3 * 3 - 3 };
                    let c = &on[at..at + 3];
                    *last = letter(stops, if gene.minus { minus_codon_index(c, 0) } else { codon_index(c[0], c[1], c[2]) });
                }
                if let (Some(first), true) = (protein.first_mut(), !five_edge(gene) && is_start(&st[..3])) {
                    *first = b'M';
                }
                wrap(&mut f.faa, &protein, 60);
            }
        }
    }
    if gi != g.genes.len() {
        bail!("more genes than the contigs count");
    }
    Ok(f)
}

pub(crate) fn zigzag(v: i64) -> u64 {
    ((v << 1) ^ (v >> 63)) as u64
}

pub(crate) fn unzigzag(v: u64) -> i64 {
    ((v >> 1) as i64) ^ -((v & 1) as i64)
}

/// Values as byte planes: the width in bytes, then byte 0 of every value, byte 1...
pub(crate) fn planes(vals: &[u64]) -> Vec<u8> {
    // one byte wide at least, so that the number of values can be read back
    let width = vals.iter().map(|v| (64 - v.leading_zeros()).div_ceil(8).max(1)).max().unwrap_or(0) as usize;
    let mut out = Vec::with_capacity(1 + width * vals.len());
    out.push(width as u8);
    for k in 0..width {
        out.extend(vals.iter().map(|v| (v >> (8 * k)) as u8));
    }
    out
}

pub(crate) fn unplanes(data: &[u8]) -> Result<Vec<u64>> {
    let (&width, rest) = data.split_first().context("empty column")?;
    let width = width as usize;
    if width > 8 || (width == 0 && !rest.is_empty()) {
        bail!("corrupt gene blob: bad column width");
    }
    if width == 0 {
        return Ok(Vec::new());
    }
    if rest.len() % width != 0 {
        bail!("corrupt gene blob: column length");
    }
    let n = rest.len() / width;
    let mut out = vec![0u64; n];
    for k in 0..width {
        for (o, &b) in out.iter_mut().zip(&rest[k * n..(k + 1) * n]) {
            *o |= u64::from(b) << (8 * k);
        }
    }
    Ok(out)
}

/// A genome to store in a blob: its index in its pack, its genes, and the xxh3 of its files.
pub struct BlobGenome<'a> {
    pub index: u32,
    pub genes: &'a GenomeGenes,
    pub hash: u64,
    /// The start index of each minus-strand gene with a complete 5' end, in gene order.
    pub start_k: Vec<u32>,
    /// The start type of each gene, when scores are kept.
    pub start_types: Vec<[u8; 4]>,
}

impl<'a> BlobGenome<'a> {
    /// A genome to store, with what is worked out from its sequence `contigs`.
    pub fn new(index: u32, genes: &'a GenomeGenes, hash: u64, contigs: &[Contig]) -> Result<BlobGenome<'a>> {
        let tables = genes.contig_tables()?;
        if contigs.len() != genes.contig_genes.len() {
            bail!("the genes are of a genome with {} contigs; this one has {}", genes.contig_genes.len(), contigs.len());
        }
        let mut b = BlobGenome { index, genes, hash, start_k: Vec::new(), start_types: Vec::new() };
        let mut candidates = Vec::new();
        let mut gi = 0;
        for (c, contig) in contigs.iter().enumerate() {
            let code = stop_code(tables[c]).context("unknown translation table")?;
            for gene in genes.genes.get(gi..gi + genes.contig_genes[c] as usize).context("gene counts do not add up")? {
                if let Some(k) = right_end_index(&contig.seq, gene, code, &mut candidates)? {
                    b.start_k.push(k);
                }
                if genes.scores.is_some() {
                    b.start_types.push(start_key(&contig.seq, gene));
                }
            }
            gi += genes.contig_genes[c] as usize;
        }
        Ok(b)
    }
}

/// Column names, in the order they are stored.
const COLUMNS: [&str; 17] = [
    "text", "rbs_dict", "contig_model", "contig_genes", "gap", "strand_partial", "rbs", "start_k", "negzero", "conf", "cscore", "uscore", "rscore", "tscore", "sscore", "score", "col6",
];
const C_TEXT: usize = 0;
const C_RBS_DICT: usize = 1;
const C_CONTIG_MODEL: usize = 2;
const C_CONTIG_GENES: usize = 3;
const C_GAP: usize = 4;
const C_SP: usize = 5;
const C_RBS: usize = 6;
const C_START_K: usize = 7;
const C_NEGZERO: usize = 8;
/// The first score column.
const C_SCORES: usize = 9;
/// Columns stored without scores.
const N_BASE_COLUMNS: usize = C_NEGZERO;

/// Write the gene blob of some genomes of one pack.
pub fn encode_blob(genomes: &[BlobGenome], scores: bool) -> Result<Vec<u8>> {
    encode_blob_with(genomes, scores, rayon::current_num_threads())
}

/// [`encode_blob`], compressing up to `at_once` columns side by side.
pub(crate) fn encode_blob_with(genomes: &[BlobGenome], scores: bool, at_once: usize) -> Result<Vec<u8>> {
    let mut text = Writer::new();
    let mut dict = Writer::new();
    let mut dict_ids: HashMap<&str, u64> = HashMap::new();
    let mut ints: Vec<Vec<u64>> = vec![Vec::new(); COLUMNS.len()];
    for bg in genomes {
        let g = bg.genes;
        if g.scores.is_some() != scores {
            bail!("genes with and without scores in one gene set");
        }
        text.str(&g.version_line);
        text.str(&g.source);
        text.uvar(g.models.len() as u64);
        for m in &g.models {
            text.str(m);
        }
        text.uvar(g.table as u64);
        text.u8(g.full_headers as u8 | (g.id_by_name as u8) << 1 | (g.genetic_code_attr as u8) << 2 | (g.version_per_contig as u8) << 3 | (g.header_cr as u8) << 4);
        let rbs: Vec<u64> = g
            .rbs
            .iter()
            .map(|r| {
                let next = dict_ids.len() as u64;
                *dict_ids.entry(r.as_str()).or_insert_with(|| {
                    dict.str(r);
                    next
                })
            })
            .collect();
        ints[C_CONTIG_MODEL].extend(g.contig_model.iter().map(|&m| m as u64));
        ints[C_CONTIG_GENES].extend(g.contig_genes.iter().map(|&n| n as u64));
        let mut gi = 0usize;
        // predictions of rscore and tscore: the last value of the same RBS or start type
        let mut rtab: HashMap<u32, i64> = HashMap::new();
        let mut ttab: HashMap<[u8; 4], i64> = HashMap::new();
        let mut k_iter = bg.start_k.iter();
        for &n in &g.contig_genes {
            let mut prev_end = 0i64;
            for gene in &g.genes[gi..gi + n as usize] {
                ints[C_GAP].push(zigzag(gene.start as i64 - prev_end));
                prev_end = gene.end as i64;
                ints[C_SP].push(gene.minus as u64 | (gene.partial as u64) << 1);
                ints[C_RBS].push(rbs[gene.rbs as usize]);
                if gene.minus && gene.partial & RIGHT == 0 {
                    ints[C_START_K].push(*k_iter.next().context("start index missing")? as u64);
                }
            }
            if let Some(sv) = &g.scores {
                for (j, sc) in sv[gi..gi + n as usize].iter().enumerate() {
                    let gene = &g.genes[gi + j];
                    let key = bg.start_types[gi + j];
                    let v = &sc.v;
                    ints[C_NEGZERO].push(sc.negzero as u64);
                    ints[C_SCORES].push(zigzag(10000 - v[CONF]));
                    ints[C_SCORES + 1].push(zigzag(v[CSCORE]));
                    ints[C_SCORES + 2].push(zigzag(v[USCORE]));
                    let r = rtab.insert(gene.rbs, v[RSCORE]).unwrap_or(0);
                    ints[C_SCORES + 3].push(zigzag(v[RSCORE] - r));
                    let t = ttab.insert(key, v[TSCORE]).unwrap_or(0);
                    ints[C_SCORES + 4].push(zigzag(v[TSCORE] - t));
                    ints[C_SCORES + 5].push(zigzag(v[SSCORE] - (v[RSCORE] + v[USCORE] + v[TSCORE])));
                    ints[C_SCORES + 6].push(zigzag(v[SCORE] - (v[CSCORE] + v[SSCORE])));
                    ints[C_SCORES + 7].push(zigzag(sc.col6 - predict_col6(v[SCORE])));
                }
            }
            gi += n as usize;
        }
        if gi != g.genes.len() || k_iter.next().is_some() {
            bail!("gene counts do not add up");
        }
    }
    let n_cols = if scores { COLUMNS.len() } else { N_BASE_COLUMNS };
    let raws: Vec<Vec<u8>> = (0..n_cols)
        .map(|c| match c {
            C_TEXT => std::mem::take(&mut text.buf),
            C_RBS_DICT => std::mem::take(&mut dict.buf),
            _ => planes(&ints[c]),
        })
        .collect();
    let mut w = Writer::new();
    w.fixed(GENE_MAGIC);
    // version 3 or 5 only when a genome needs it, so that older builds still read the rest
    let version = if genomes.iter().any(|bg| bg.genes.header_cr) {
        GENE_VERSION_CR
    } else if genomes.iter().any(|bg| bg.genes.id_by_name || bg.genes.genetic_code_attr || bg.genes.version_per_contig) {
        GENE_VERSION_VARIANTS
    } else {
        GENE_VERSION
    };
    w.u8(version);
    w.u8(if scores { FLAG_SCORES } else { 0 });
    w.uvar(genomes.len() as u64);
    for bg in genomes {
        w.uvar(bg.index as u64);
        w.uvar(bg.genes.contig_genes.len() as u64);
        w.uvar(bg.genes.genes.len() as u64);
        w.u64le(bg.hash);
    }
    let frames = compress_columns(&raws, at_once)?;
    w.uvar(n_cols as u64);
    for (c, (raw, z)) in raws.iter().zip(&frames).enumerate() {
        w.str(COLUMNS[c]);
        w.uvar(raw.len() as u64);
        w.uvar(z.len() as u64);
    }
    for z in &frames {
        w.fixed(z);
    }
    Ok(w.buf)
}

/// A gene's start type, the key of its tscore prediction: its start codon, or `Edge`.
fn start_key(seq: &[u8], g: &Gene) -> [u8; 4] {
    if five_edge(g) {
        *b"Edge"
    } else if g.minus {
        let c = minus_codon(seq, g.end as usize - 3);
        [c[0], c[1], c[2], 0]
    } else {
        let i = g.start as usize - 1;
        [seq[i], seq[i + 1], seq[i + 2], 0]
    }
}

/// One genome in a blob's directory.
#[derive(Clone, Copy, Debug)]
pub struct BlobEntry {
    pub index: u32,
    pub contigs: u32,
    pub genes: u32,
    pub hash: u64,
}

struct GenomeHead {
    version_line: String,
    source: String,
    models: Vec<String>,
    table: u32,
    full_headers: bool,
    id_by_name: bool,
    genetic_code_attr: bool,
    version_per_contig: bool,
    header_cr: bool,
}

/// A decoded gene blob.
pub struct Blob {
    pub scores: bool,
    pub entries: Vec<BlobEntry>,
    heads: Vec<GenomeHead>,
    rbs: Vec<String>,
    cols: Vec<Vec<u64>>,
    /// Where each genome starts in the per-contig, per-gene and start-index columns.
    starts: Vec<(usize, usize, usize)>,
}

impl Blob {
    pub fn parse(bytes: &[u8]) -> Result<Blob> {
        let mut r = Reader::new(bytes);
        if r.fixed(4).ok() != Some(&GENE_MAGIC[..]) {
            bail!("not a gene blob");
        }
        let v = r.u8()?;
        if v != GENE_VERSION && v != GENE_VERSION_VARIANTS && v != GENE_VERSION_CR {
            bail!("unsupported gene blob version {v}");
        }
        let scores = r.u8()? & FLAG_SCORES != 0;
        let n = r.count(11)?;
        let mut entries = Vec::with_capacity(n);
        for _ in 0..n {
            entries.push(BlobEntry { index: r.u32()?, contigs: r.u32()?, genes: r.u32()?, hash: r.u64le()? });
        }
        let n_cols = r.count(3)?;
        let want = if scores { COLUMNS.len() } else { N_BASE_COLUMNS };
        if n_cols != want {
            bail!("corrupt gene blob: {n_cols} columns");
        }
        let mut dir = Vec::with_capacity(n_cols);
        for want in &COLUMNS[..n_cols] {
            let name = r.str()?;
            if name != *want {
                bail!("corrupt gene blob: column {name}");
            }
            dir.push((r.uvar()?, r.uvar()?));
        }
        // a column of numbers holds a value of at most 8 bytes per gene or per contig
        let per_item = entries.iter().map(|e| u64::from(e.genes)).sum::<u64>().max(entries.iter().map(|e| u64::from(e.contigs)).sum());
        let number_bound = 1 + 8 * per_item;
        let mut raws = Vec::with_capacity(n_cols);
        for (c, &(raw_len, len)) in dir.iter().enumerate() {
            let bound = if c <= C_RBS_DICT { MAX_COLUMN_BYTES } else { number_bound.min(MAX_COLUMN_BYTES) };
            if raw_len > bound || len > r.remaining() as u64 {
                bail!("corrupt gene blob: column length");
            }
            // grown as the frame expands, not reserved from a length the blob states
            let mut out = Vec::new();
            zstd::stream::read::Decoder::new(r.fixed(len as usize)?)?.take(raw_len + 1).read_to_end(&mut out)?;
            if out.len() as u64 != raw_len {
                bail!("corrupt gene blob: column length");
            }
            raws.push(out);
        }
        if !r.is_empty() {
            bail!("trailing bytes in gene blob");
        }
        let mut heads = Vec::with_capacity(n);
        let mut t = Reader::new(&raws[C_TEXT]);
        for _ in 0..n {
            let version_line = t.str()?;
            let source = t.str()?;
            let nm = t.count(1)?;
            let models = (0..nm).map(|_| t.str()).collect::<Result<_>>()?;
            let table = t.u32()?;
            let flags = t.u8()?;
            if flags > match v { GENE_VERSION => 1, GENE_VERSION_VARIANTS => 15, _ => 31 } {
                bail!("corrupt gene blob: genome flags");
            }
            heads.push(GenomeHead { version_line, source, models, table, full_headers: flags & 1 != 0, id_by_name: flags & 2 != 0, genetic_code_attr: flags & 4 != 0, version_per_contig: flags & 8 != 0, header_cr: flags & 16 != 0 });
        }
        let mut d = Reader::new(&raws[C_RBS_DICT]);
        let mut rbs = Vec::new();
        while !d.is_empty() {
            rbs.push(d.str()?);
        }
        let mut cols = vec![Vec::new(); COLUMNS.len()];
        for c in C_CONTIG_MODEL..n_cols {
            cols[c] = unplanes(&raws[c])?;
        }
        // where each genome starts
        let mut starts = Vec::with_capacity(n);
        let (mut ci, mut gi, mut ki) = (0usize, 0usize, 0usize);
        for e in &entries {
            starts.push((ci, gi, ki));
            let (nc, ng) = (e.contigs as usize, e.genes as usize);
            let sp = cols[C_SP].get(gi..gi + ng).context("corrupt gene blob: gene counts")?;
            ki += sp.iter().filter(|&&x| x & 1 != 0 && (x >> 1) as u8 & RIGHT == 0).count();
            ci += nc;
            gi += ng;
        }
        let per_gene = if scores { COLUMNS.len() } else { N_BASE_COLUMNS };
        let ok = cols[C_CONTIG_MODEL].len() == ci
            && cols[C_CONTIG_GENES].len() == ci
            && (C_GAP..per_gene).filter(|&c| c != C_START_K).all(|c| cols[c].len() == gi)
            && cols[C_START_K].len() == ki;
        if !ok {
            bail!("corrupt gene blob: column lengths do not match its directory");
        }
        Ok(Blob { scores, entries, heads, rbs, cols, starts })
    }

    /// The position of the genome with this index in its pack, if the blob holds it.
    pub fn slot_of(&self, index: u32) -> Option<usize> {
        self.entries.iter().position(|e| e.index == index)
    }

    /// The genes of the genome in `slot`, with `contigs` its sequence.
    pub fn genome(&self, slot: usize, contigs: &[Contig]) -> Result<GenomeGenes> {
        let e = self.entries.get(slot).context("gene blob slot out of range")?;
        let h = &self.heads[slot];
        if contigs.len() != e.contigs as usize {
            bail!("the genes are of a genome with {} contigs; this one has {}", e.contigs, contigs.len());
        }
        let (ci, gi, ki) = self.starts[slot];
        let nc = e.contigs as usize;
        let c = &self.cols;
        let mut g = GenomeGenes {
            version_line: h.version_line.clone(),
            full_headers: h.full_headers,
            id_by_name: h.id_by_name,
            genetic_code_attr: h.genetic_code_attr,
            version_per_contig: h.version_per_contig,
            header_cr: h.header_cr,
            source: h.source.clone(),
            models: h.models.clone(),
            contig_model: c[C_CONTIG_MODEL][ci..ci + nc].iter().map(|&m| m as u32).collect(),
            table: h.table,
            contig_genes: c[C_CONTIG_GENES][ci..ci + nc].iter().map(|&m| m as u32).collect(),
            rbs: self.rbs.clone(),
            genes: Vec::with_capacity(e.genes as usize),
            scores: self.scores.then(|| Vec::with_capacity(e.genes as usize)),
        };
        if g.contig_model.iter().any(|&m| m as usize >= g.models.len()) || g.contig_genes.iter().map(|&n| n as u64).sum::<u64>() != e.genes as u64 {
            bail!("corrupt gene blob: contig columns");
        }
        let tables = g.contig_tables()?;
        let (mut gi, mut ki) = (gi, ki);
        let mut rtab: HashMap<u32, i64> = HashMap::new();
        let mut ttab: HashMap<[u8; 4], i64> = HashMap::new();
        let mut candidates = Vec::new();
        for (cn, contig) in contigs.iter().enumerate() {
            let code = stop_code(tables[cn]).with_context(|| format!("translation table {} is not one gCompress knows", tables[cn]))?;
            let len = contig.seq.len() as i64;
            let mut prev_end = 0i64;
            for _ in 0..g.contig_genes[cn] {
                let start = prev_end.checked_add(unzigzag(c[C_GAP][gi])).context("corrupt gene blob: gene position")?;
                let sp = c[C_SP][gi];
                let (minus, partial) = (sp & 1 != 0, (sp >> 1) as u8);
                if start < 1 || start > len || sp > 7 {
                    bail!("corrupt gene blob: gene outside its contig");
                }
                let k = if minus && partial & RIGHT == 0 {
                    ki += 1;
                    Some(c[C_START_K][ki - 1])
                } else {
                    None
                };
                let end = right_end(&contig.seq, start as u64, minus, partial, k, code, &mut candidates)?;
                if end < start as u64 {
                    bail!("corrupt gene blob: gene shorter than a codon");
                }
                let rbs = u32::try_from(c[C_RBS][gi]).ok().filter(|&r| (r as usize) < g.rbs.len()).context("corrupt gene blob: RBS index")?;
                let gene = Gene { start: start as u64, end, minus, partial, rbs };
                if let Some(sv) = g.scores.as_mut() {
                    // stored values of a damaged blob may be anything: the arithmetic wraps, and
                    // the genome's checksum finds the result wrong
                    let s = |k: usize| unzigzag(c[C_SCORES + k][gi]);
                    let mut v = [0i64; N_SCORES];
                    v[CONF] = 10000i64.wrapping_sub(s(0));
                    v[CSCORE] = s(1);
                    v[USCORE] = s(2);
                    v[RSCORE] = rtab.get(&rbs).copied().unwrap_or(0).wrapping_add(s(3));
                    rtab.insert(rbs, v[RSCORE]);
                    let key = start_key(&contig.seq, &gene);
                    v[TSCORE] = ttab.get(&key).copied().unwrap_or(0).wrapping_add(s(4));
                    ttab.insert(key, v[TSCORE]);
                    v[SSCORE] = v[RSCORE].wrapping_add(v[USCORE]).wrapping_add(v[TSCORE]).wrapping_add(s(5));
                    v[SCORE] = v[CSCORE].wrapping_add(v[SSCORE]).wrapping_add(s(6));
                    sv.push(Scores { v, col6: predict_col6(v[SCORE]).wrapping_add(s(7)), negzero: c[C_NEGZERO][gi] as u8 });
                }
                g.genes.push(gene);
                prev_end = end as i64;
                gi += 1;
            }
        }
        Ok(g)
    }
}

/// The name of a profile, as `genes add --profile` takes it.
pub fn profile_name(profile: u8) -> &'static str {
    match profile {
        PROFILE_PRODIGAL => "prodigal",
        crate::gff::PROFILE_NCBI => "ncbi",
        crate::gff::PROFILE_GFF => "gff",
        _ => "unknown",
    }
}

/// A profile by name.
pub fn profile_by_name(name: &str) -> Result<u8> {
    match name {
        "prodigal" => Ok(PROFILE_PRODIGAL),
        "ncbi" => Ok(crate::gff::PROFILE_NCBI),
        "gff" => Ok(crate::gff::PROFILE_GFF),
        _ => bail!("unknown gene profile {name:?}: use prodigal, ncbi or gff"),
    }
}

/// The ends of the file names of a genome's genes in a profile (GFF, genes, proteins and
/// transcripts): GTDB's names for Prodigal's files, NCBI's for NCBI's, and `.gff`, `.ffn`, `.faa`
/// and `.transcripts.fna` for other callers'.
pub fn file_suffixes(profile: u8) -> [&'static str; 4] {
    match profile {
        crate::gff::PROFILE_NCBI => ["_genomic.gff", "_cds_from_genomic.fna", "_translated_cds.faa", "_rna_from_genomic.fna"],
        crate::gff::PROFILE_GFF => [".gff", ".ffn", ".faa", ".transcripts.fna"],
        _ => ["_protein.gff", "_protein.fna", "_protein.faa", "_transcripts.fna"],
    }
}

/// A gene blob of either profile.
pub enum AnyBlob {
    Prodigal(Blob),
    Gff(crate::gff::GffBlob),
}

impl AnyBlob {
    pub fn parse(bytes: &[u8]) -> Result<AnyBlob> {
        match bytes.get(4) {
            Some(&GENE_VERSION | &GENE_VERSION_VARIANTS | &GENE_VERSION_CR) => Ok(AnyBlob::Prodigal(Blob::parse(bytes)?)),
            Some(&crate::gff::BLOB_VERSION | &crate::gff::BLOB_VERSION_FORMS | &crate::gff::BLOB_VERSION_RELATIONS) => Ok(AnyBlob::Gff(crate::gff::GffBlob::parse(bytes)?)),
            Some(v) if bytes.starts_with(GENE_MAGIC) => bail!("unsupported gene blob version {v}"),
            _ => bail!("not a gene blob"),
        }
    }

    /// The genomes of the blob: index in the pack, genes and checksum of each.
    pub fn entries(&self) -> Vec<(u32, u32, u64)> {
        match self {
            AnyBlob::Prodigal(b) => b.entries.iter().map(|e| (e.index, e.genes, e.hash)).collect(),
            AnyBlob::Gff(b) => b.entries.iter().map(|e| (e.index, e.genes, e.hash)).collect(),
        }
    }

    /// The files of the genome in `slot`, whose FASTA is `fasta`.
    pub fn files(&self, slot: usize, fasta: &[u8], want: Want) -> Result<Files> {
        match self {
            AnyBlob::Prodigal(b) => {
                let contigs = contigs_of(fasta);
                render(&b.genome(slot, &contigs)?, &contigs, want)
            }
            AnyBlob::Gff(b) => {
                let contigs = crate::gff::raw_contigs(fasta);
                b.genome(slot, &contigs)?.render(&contigs, want)
            }
        }
    }
}

/// A gene set as the catalogue's gene set directory records it.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct GeneSet {
    pub name: String,
    pub profile: u8,
    pub scores: bool,
    /// Where the genes came from: the genes table(s) read.
    pub source: String,
    /// When it was created (ISO 8601, UTC).
    pub added: String,
    pub blobs: Vec<BlobRef>,
}

/// A gene blob, and the genomes whose genes are read from it.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct BlobRef {
    pub pack: u32,
    pub offset: u64,
    pub len: u64,
    pub xxh3: u64,
    /// Genomes in the blob.
    pub slots: u32,
    /// The genomes whose genes this blob gives, by index in the pack, in index order.
    pub live: Vec<Live>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Live {
    pub index: u32,
    pub slot: u32,
    pub genes: u32,
}

impl GeneSet {
    pub fn n_genomes(&self) -> u64 {
        self.blobs.iter().map(|b| b.live.len() as u64).sum()
    }

    pub fn n_genes(&self) -> u64 {
        self.blobs.iter().flat_map(|b| &b.live).map(|l| l.genes as u64).sum()
    }

    pub fn stored_bytes(&self) -> u64 {
        self.blobs.iter().map(|b| b.len).sum()
    }

    /// Where the genes of each genome are: (pack, index) to (blob, slot, genes).
    pub fn locate(&self) -> HashMap<(u32, u32), (usize, u32, u32)> {
        self.locate_in(|_| true)
    }

    /// [`GeneSet::locate`] for the genomes of the packs for which `pack` is true.
    pub fn locate_in(&self, pack: impl Fn(u32) -> bool) -> HashMap<(u32, u32), (usize, u32, u32)> {
        let mut m = HashMap::new();
        for (bi, b) in self.blobs.iter().enumerate().filter(|(_, b)| pack(b.pack)) {
            m.reserve(b.live.len());
            for l in &b.live {
                m.insert((b.pack, l.index), (bi, l.slot, l.genes));
            }
        }
        m
    }
}

/// A gene set name: lowercase letters, digits and `_`, starting with a letter.
pub fn check_set_name(name: &str) -> Result<()> {
    let ok = name.len() <= 64 && name.bytes().next().is_some_and(|b| b.is_ascii_lowercase()) && name.bytes().all(|b| b.is_ascii_lowercase() || b.is_ascii_digit() || b == b'_');
    if !ok {
        bail!("invalid gene set name {name:?}: use lowercase letters, digits and '_', starting with a letter");
    }
    Ok(())
}

/// The gene set directory of the catalogue.
pub fn write_sets(sets: &[GeneSet], w: &mut Writer) {
    for s in sets {
        w.str(&s.name);
        w.u8(s.profile);
        w.u8(s.scores as u8);
        w.str(&s.source);
        w.str(&s.added);
        w.uvar(s.blobs.len() as u64);
        for b in &s.blobs {
            w.uvar(b.pack as u64);
            w.uvar(b.offset);
            w.uvar(b.len);
            w.u64le(b.xxh3);
            w.uvar(b.slots as u64);
            w.uvar(b.live.len() as u64);
        }
    }
    // the genomes, by column: index and slot as steps from the previous genome of the blob
    let live = || sets.iter().flat_map(|s| &s.blobs).map(|b| &b.live);
    for l in live() {
        let mut prev = 0u32;
        for x in l {
            w.uvar((x.index - prev) as u64);
            prev = x.index;
        }
    }
    for l in live() {
        let mut prev = 0i64;
        for x in l {
            w.uvar(zigzag(x.slot as i64 - prev));
            prev = x.slot as i64;
        }
    }
    for l in live() {
        for x in l {
            w.uvar(x.genes as u64);
        }
    }
}

pub fn read_sets(r: &mut Reader, n: u64) -> Result<Vec<GeneSet>> {
    let mut sets = Vec::new();
    for _ in 0..n {
        let mut s = GeneSet { name: r.str()?, profile: r.u8()?, scores: r.u8()? != 0, source: r.str()?, added: r.str()?, blobs: Vec::new() };
        check_set_name(&s.name)?;
        if s.profile != PROFILE_PRODIGAL && !crate::gff::is_generic(s.profile) {
            bail!("gene set {}: unknown profile {}", s.name, s.profile);
        }
        let nb = r.count(13)?;
        for _ in 0..nb {
            let b = BlobRef { pack: r.u32()?, offset: r.uvar()?, len: r.uvar()?, xxh3: r.u64le()?, slots: r.u32()?, live: Vec::new() };
            let n_live = r.count(3)?;
            if n_live > b.slots as usize {
                bail!("gene set {}: a blob lists more genomes than it holds", s.name);
            }
            s.blobs.push(BlobRef { live: vec![Live::default(); n_live], ..b });
        }
        sets.push(s);
    }
    for s in sets.iter_mut() {
        for b in s.blobs.iter_mut() {
            let mut prev = 0u32;
            for x in b.live.iter_mut() {
                x.index = prev.checked_add(r.u32()?).context("gene set directory: index overflow")?;
                prev = x.index;
            }
        }
    }
    for s in sets.iter_mut() {
        for b in s.blobs.iter_mut() {
            let mut prev = 0i64;
            for x in b.live.iter_mut() {
                let slot = prev + unzigzag(r.uvar()?);
                x.slot = u32::try_from(slot).ok().filter(|&v| v < b.slots).context("gene set directory: slot out of range")?;
                prev = slot;
            }
        }
    }
    for s in sets.iter_mut() {
        for b in s.blobs.iter_mut() {
            for x in b.live.iter_mut() {
                x.genes = r.u32()?;
            }
        }
    }
    Ok(sets)
}

/// Read a text file, decompressing gzip or zstd; one compressed with bzip2 or xz is refused.
pub fn read_text_file(path: &str) -> Result<Vec<u8>> {
    crate::archive::read_genome_file(path)
}

/// One row of a genes table.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct GeneRow {
    pub accession: String,
    pub gff: String,
    pub table: Option<u32>,
    pub fna: Option<String>,
    pub faa: Option<String>,
    pub rna: Option<String>,
}

/// Check the rows of a genes table: there are some, no genome is named twice, and `known` has
/// each of them.
pub fn check_gene_rows(rows: &[GeneRow], known: &dyn Fn(&str) -> bool) -> Result<()> {
    if rows.is_empty() {
        bail!("the genes table lists no genomes");
    }
    let mut seen = std::collections::HashSet::with_capacity(rows.len());
    let mut unknown = Vec::new();
    for r in rows {
        let a = crate::catalog::normalize_accession(&r.accession);
        if !seen.insert(a) {
            bail!("the genes table lists {a} twice");
        }
        if !known(a) {
            unknown.push(r.accession.as_str());
        }
    }
    if !unknown.is_empty() {
        let n = unknown.len();
        let hint = crate::catalog::source_prefix_hint(unknown.iter().copied(), known);
        bail!("{n} genome{} of the genes table {} not in the genome table or the archive: {}{}{hint}", if n == 1 { "" } else { "s" }, if n == 1 { "is" } else { "are" }, unknown[..n.min(10)].join(", "), if n > 10 { ", ..." } else { "" });
    }
    Ok(())
}

/// Read a genes table: tab-separated accession, GFF path, and optionally the translation table
/// and the gene, protein and transcript FASTA paths (for the check at build). Empty fields are left out;
/// lines starting with `#`, and a header row (first column `accession`), are skipped.
pub fn read_genes_table(path: &std::path::Path) -> Result<Vec<GeneRow>> {
    let text = read_text_file(&path.to_string_lossy())?;
    let text = String::from_utf8(text).with_context(|| format!("{} is not UTF-8 text", path.display()))?;
    // a byte-order mark is not part of the first accession
    let text = text.strip_prefix('\u{feff}').unwrap_or(&text);
    let mut rows = Vec::new();
    let mut first = true;
    for (i, line) in text.lines().enumerate() {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if std::mem::take(&mut first) && crate::plan::is_header_row(line) {
            continue;
        }
        let f: Vec<&str> = line.split('\t').map(str::trim).collect();
        if f.len() < 2 || f[0].is_empty() || f[1].is_empty() {
            bail!("{} line {}: expected accession and GFF path", path.display(), i + 1);
        }
        let opt = |k: usize| f.get(k).filter(|s| !s.is_empty()).map(|s| s.to_string());
        let table = match opt(2) {
            Some(t) => Some(t.parse::<u32>().ok().filter(|&t| genetic_code(t).is_some()).with_context(|| format!("{} line {}: {t} is not a translation table gCompress knows", path.display(), i + 1))?),
            None => None,
        };
        rows.push(GeneRow { accession: crate::catalog::normalize_accession(f[0]).to_string(), gff: f[1].to_string(), table, fna: opt(3), faa: opt(4), rna: opt(5) });
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn contig(name: &str, seq: &str) -> Contig {
        Contig { header: name.as_bytes().to_vec(), seq: seq.as_bytes().to_vec() }
    }

    #[test]
    fn genes_table_header_row() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("genes.tsv");
        for head in ["", "accession\tgff\n", "# made by hand\nAccession\tgff\n"] {
            std::fs::write(&p, format!("{head}GCF_1.1\ta.gff\n")).unwrap();
            let rows = read_genes_table(&p).unwrap();
            assert_eq!(rows.iter().map(|r| r.accession.as_str()).collect::<Vec<_>>(), ["GCF_1.1"], "{head:?}");
        }
    }

    /// The strings of NCBI's page, as copied from it (table, AAs, Starts).
    const NCBI_PAGE: &str = "
        1 FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG ---M------**--*----M---------------M----------------------------
        2 FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG ----------**--------------------MMMM----------**---M------------
        3 FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG ----------**----------------------MM---------------M------------
        4 FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG --MM------**-------M------------MMMM---------------M------------
        5 FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG ---M------**--------------------MMMM---------------M------------
        6 FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG --------------*--------------------M----------------------------
        9 FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG ----------**-----------------------M---------------M------------
        10 FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG ----------**-----------------------M----------------------------
        11 FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG ---M------**--*----M------------MMMM---------------M------------
        12 FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG ----------**--*----M---------------M----------------------------
        13 FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG ---M------**----------------------MM---------------M------------
        14 FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG -----------*-----------------------M----------------------------
        15 FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG ----------*---*--------------------M----------------------------
        16 FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG ----------*---*--------------------M----------------------------
        21 FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG ----------**-----------------------M---------------M------------
        22 FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG ------*---*---*--------------------M----------------------------
        23 FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG --*-------**--*-----------------M--M---------------M------------
        24 FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG ---M------**-------M---------------M---------------M------------
        25 FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG ---M------**-----------------------M---------------M------------
        26 FFLLSSSSYY**CC*WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG ----------**--*----M---------------M----------------------------
        27 FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG --------------*--------------------M----------------------------
        28 FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG ----------**--*--------------------M----------------------------
        29 FFLLSSSSYYYYCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG --------------*--------------------M----------------------------
        30 FFLLSSSSYYEECC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG --------------*--------------------M----------------------------
        31 FFLLSSSSYYEECCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG ----------**-----------------------M----------------------------
        32 FFLLSSSSYY*WCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG ---M------*---*----M------------MMMM---------------M------------
        33 FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG ---M-------*-------M---------------M---------------M------------
    ";

    #[test]
    fn genetic_codes_match_ncbi() {
        let page: Vec<(u32, &str, &str)> = NCBI_PAGE
            .lines()
            .filter(|l| !l.trim().is_empty())
            .map(|l| {
                let f: Vec<&str> = l.split_whitespace().collect();
                (f[0].parse().unwrap(), f[1], f[2])
            })
            .collect();
        assert_eq!(page.len(), CODES.len());
        for ((t, aas, starts), (ct, c, cs)) in page.iter().zip(CODES) {
            assert_eq!((*t, aas.as_bytes(), starts.as_bytes()), (ct, &c[..], &cs[..]), "table {t}");
        }
        // the differences from the standard code that the three tables of B35 are known for
        assert_eq!(amino(genetic_code(10).unwrap(), b"TGA"), b'C');
        assert_eq!(amino(genetic_code(16).unwrap(), b"TAG"), b'L');
        assert_eq!(amino(genetic_code(24).unwrap(), b"TGA"), b'W');
        assert_eq!(amino(genetic_code(24).unwrap(), b"AGA"), b'S');
        assert_eq!(amino(genetic_code(24).unwrap(), b"AGG"), b'K');
        // a codon that codes inside a gene and ends one at its 3' end
        assert!(ends_gene(28, *b"TAA") && amino(genetic_code(28).unwrap(), b"TAA") == b'Q');
        assert!(ends_gene(31, *b"TAG") && !ends_gene(31, *b"TGA"));
        assert!(ends_gene(11, *b"TGA") && !ends_gene(11, *b"TGG") && !ends_gene(11, *b"TNA"));
    }

    #[test]
    fn caller_gene_gc() {
        let seq = b"TTAAAGCGAGCA";
        let minus = Gene { start: 1, end: 9, minus: true, ..Default::default() };
        // Prodigal: the stop TTA, then GCG and AGC, each two bases right of its codon
        assert_eq!(caller_gc(seq, &minus, false), "0.556");
        // Prodigal-gv, and the plus strand: the gene's own bases
        assert_eq!(caller_gc(seq, &minus, true), "0.333");
        assert_eq!(caller_gc(seq, &Gene { minus: false, ..minus }, false), "0.333");
        // N counts as G or C; past the contig's end as A or T
        assert_eq!(caller_gc(b"NTAAAA", &Gene { start: 1, end: 6, ..Default::default() }, false), "0.167");
        assert_eq!(caller_gc(b"TAAGGG", &Gene { start: 1, end: 6, minus: true, ..Default::default() }, false), "0.167");
    }

    #[test]
    fn prodigal_versions() {
        assert!(old_prodigal("# Model Data: version=Prodigal.v2.6.2;run_type=Single;transl_table=11"));
        assert!(old_prodigal("# Model Data: version=Prodigal.v2.60;run_type=Single"));
        assert!(old_prodigal("# Model Data: version=Prodigal.v2.50;run_type=Single"));
        assert!(!old_prodigal("# Model Data: version=Prodigal.v2.6.3;run_type=Single;transl_table=11"));
        assert!(!old_prodigal("# Model Data: version=Prodigal.v2.11.0-gv;run_type=Single"));
        assert!(!old_prodigal("# Model Data: version=pyrodigal.v3.6.3;run_type=Single"));
        assert!(prodigal_table_bug(11).is_none() && prodigal_table_bug(24).is_some());
    }

    #[test]
    fn codes() {
        for (t, c, _) in CODES {
            assert!(c.iter().filter(|&&a| a == b'*').count() <= 4, "table {t}");
        }
        assert_eq!(genetic_code(1), genetic_code(11));
        assert_eq!(amino(genetic_code(11).unwrap(), b"TGA"), b'*');
        assert_eq!(amino(genetic_code(4).unwrap(), b"TGA"), b'W');
        assert_eq!(amino(genetic_code(25).unwrap(), b"TGA"), b'G');
        assert_eq!(amino(genetic_code(11).unwrap(), b"ATG"), b'M');
        assert_eq!(amino(genetic_code(11).unwrap(), b"ANG"), b'X');
    }

    /// The table lookups agree with reading codons base by base: every codon of A, C, G, T and
    /// N, on both strands.
    #[test]
    fn codon_lookups() {
        let order = b"TCAG";
        let code = genetic_code(11).unwrap();
        for a in b"ACGTN" {
            for b in b"ACGTN" {
                for c in b"ACGTN" {
                    let seq = [*a, *b, *c];
                    let pos = |x: u8| order.iter().position(|&o| o == x);
                    let want = match (pos(*a), pos(*b), pos(*c)) {
                        (Some(i), Some(j), Some(k)) => code[i * 16 + j * 4 + k],
                        _ => b'X',
                    };
                    assert_eq!(amino(code, &seq), want);
                    let minus = minus_codon(&seq, 0);
                    assert_eq!(code.get(minus_codon_index(&seq, 0)).copied().unwrap_or(b'X'), amino(code, &minus));
                    assert_eq!(START_INDICES.contains(&minus_codon_index(&seq, 0)), is_start(&minus));
                }
            }
        }
        let c = contigs_of(b">a\r\nacgtRYn-*.\r\n\nAC\n>b\n>c\nG");
        assert_eq!(c.iter().map(|c| c.seq.as_slice()).collect::<Vec<_>>(), [&b"ACGTNNNAC"[..], b"", b"G"]);
    }

    #[test]
    fn fixed_numbers() {
        assert_eq!(parse_fixed("-12.04", 2), Some((-1204, false)));
        assert_eq!(parse_fixed("-0.00", 2), Some((0, true)));
        assert_eq!(parse_fixed("100.00", 2), Some((10000, false)));
        assert_eq!(parse_fixed("1.0", 2), None);
        assert_eq!(parse_fixed("01.00", 2), None);
        let mut out = Vec::new();
        push_fixed(&mut out, -1204, false, 2);
        push_fixed(&mut out, 0, true, 1);
        push_fixed(&mut out, 5, false, 2);
        assert_eq!(out, b"-12.04-0.00.05");
    }

    #[test]
    fn view() {
        let c = contigs_of(b">a desc\nACgtRN\r\nac-gt\n>b\n\n");
        assert_eq!(c.len(), 2);
        assert_eq!(c[0].name(), b"a");
        assert_eq!(c[0].seq, b"ACGTNNACGT");
        assert_eq!(c[1].seq, b"");
    }

    /// A gene too short for a start codon, which only a caller of the library can ask for.
    #[test]
    fn a_gene_without_a_start_codon() {
        let contigs = [contig("c1", "ATGAAATAG")];
        for (start, end, minus, partial, ok) in [(9, 9, false, 0, false), (1, 2, true, 0, false), (1, 2, true, RIGHT, true), (7, 9, false, 0, true)] {
            let g = GenomeGenes {
                version_line: "##gff-version  3".into(),
                source: "Prodigal_v2.6.3".into(),
                models: vec!["# Model Data: version=Prodigal.v2.6.3;transl_table=11".into()],
                contig_model: vec![0],
                contig_genes: vec![1],
                rbs: vec!["None\tNone".into()],
                genes: vec![Gene { start, end, minus, partial, rbs: 0 }],
                ..Default::default()
            };
            match render(&g, &contigs, Want::ALL) {
                Ok(_) => assert!(ok, "{start}..{end}"),
                Err(e) => assert!(!ok && e.to_string().contains("shorter than its start codon"), "{start}..{end}: {e:#}"),
            }
        }
    }

    /// A small genome with genes on both strands, partial at both ends, rebuilt exactly.
    #[test]
    fn round_trip() {
        //            1        10        20        30        40        50        60
        let s1 = "ATGAAACCCGGGTAAATTGCCCTTTAAAGGGTAGCAATGTTTCATTTACACTGTCAAAGGG";
        // + gene 1..15 (ATG...TAA); + gene 17..34 (TTG ... TAG); - gene: codons on the minus
        // strand of 38..60: rc of 38..60
        let contigs = vec![contig("c1 first contig", s1), contig("c2", "CCCATGAAATAGGG")];
        let model = "# Model Data: version=Prodigal.v2.6.3;run_type=Single;model=\"Ab initio\";gc_cont=40.00;transl_table=11;uses_sd=1";
        let mut gff = String::from("##gff-version  3\n");
        gff += &format!("# Sequence Data: seqnum=1;seqlen={};seqhdr=\"c1\"\n{model}\n", s1.len());
        let gene = |c: &Contig, cn: usize, k: usize, s: u64, e: u64, strand: char, p: &str, st: &str| {
            let gc = gene_gc(&c.seq, s, e);
            format!("{}\tProdigal_v2.6.3\tCDS\t{s}\t{e}\t1.5\t{strand}\t0\tID={cn}_{k};partial={p};start_type={st};rbs_motif=None;rbs_spacer=None;gc_cont={gc};conf=59.17;score=1.62;cscore=-3.10;sscore=4.72;rscore=-0.00;uscore=0.79;tscore=3.25;\n", String::from_utf8_lossy(c.name()))
        };
        gff += &gene(&contigs[0], 1, 1, 1, 15, '+', "00", "ATG");
        gff += &gene(&contigs[0], 1, 2, 17, 34, '+', "00", "TTG");
        // minus-strand gene running off the right end: its left end is a stop (TTA = rc TAA)
        let s = 46u64;
        let c0 = &contigs[0];
        assert_eq!(&minus_codon(&c0.seq, s as usize - 1), b"TAA");
        gff += &gene(c0, 1, 3, s, edge_end(c0.seq.len() as u64, s), '-', "01", "Edge");
        gff += &format!("# Sequence Data: seqnum=2;seqlen=14;seqhdr=\"c2\"\n{model}\n");
        gff += &gene(&contigs[1], 2, 1, 4, 12, '+', "00", "ATG");
        for keep in [false, true] {
            let (g, hash) = parse_prodigal(&GeneInput { gff: gff.as_bytes(), ..Default::default() }, &contigs, keep).unwrap();
            assert_eq!(g.genes.len(), 4);
            let files = render(&g, &contigs, Want::ALL).unwrap();
            if keep {
                assert_eq!(String::from_utf8(files.gff.clone()).unwrap(), gff);
            }
            assert!(files.faa.starts_with(b">c1_1 # 1 # 15 # 1 # ID=1_1;"));
            let blob = encode_blob(&[BlobGenome::new(7, &g, hash, &contigs).unwrap()], keep).unwrap();
            let b = Blob::parse(&blob).unwrap();
            assert_eq!(b.slot_of(7), Some(0));
            let back = b.genome(0, &contigs).unwrap();
            assert_eq!(back.genes, g.genes);
            assert_eq!(back.scores, g.scores);
            assert_eq!(render(&back, &contigs, Want::ALL).unwrap().hash(), hash);
        }
        // a gene moved by one base no longer fits
        let moved = gff.replace("\t17\t34\t", "\t18\t35\t");
        assert!(parse_prodigal(&GeneInput { gff: moved.as_bytes(), ..Default::default() }, &contigs, false).is_err());

        // Pyrodigal: IDs from contig names, the version line before every contig; Prodigal-gv:
        // a genetic_code attribute equal to the contig's table
        let pyrodigal = gff.replace("ID=1_", "ID=c1_").replace("ID=2_", "ID=c2_").replace("\n# Sequence Data: seqnum=2", "\n##gff-version  3\n# Sequence Data: seqnum=2");
        let gv = gff.replace("rbs_spacer=None;", "rbs_spacer=None;genetic_code=11;");
        for (text, flags) in [(&pyrodigal, (true, false, true)), (&gv, (false, true, false))] {
            let (g, hash) = parse_prodigal(&GeneInput { gff: text.as_bytes(), ..Default::default() }, &contigs, true).unwrap();
            assert_eq!((g.id_by_name, g.genetic_code_attr, g.version_per_contig), flags);
            let blob = encode_blob(&[BlobGenome::new(7, &g, hash, &contigs).unwrap()], true).unwrap();
            assert_eq!(blob[4], GENE_VERSION_VARIANTS);
            let back = Blob::parse(&blob).unwrap().genome(0, &contigs).unwrap();
            let files = render(&back, &contigs, Want::ALL).unwrap();
            assert_eq!(String::from_utf8(files.gff).unwrap(), *text);
            // FASTA headers keep Prodigal's IDs
            assert!(files.faa.starts_with(b">c1_1 # 1 # 15 # 1 # ID=1_1;"));
        }
        // a genetic code that is not the contig's table, or on some genes only
        for bad in [gv.replace("genetic_code=11;", "genetic_code=4;"), gv.replacen("genetic_code=11;", "", 1)] {
            assert!(parse_prodigal(&GeneInput { gff: bad.as_bytes(), ..Default::default() }, &contigs, true).is_err());
        }
        // no translation table
        let none = gff.replace(";transl_table=11", "");
        let e = parse_prodigal(&GeneInput { gff: none.as_bytes(), ..Default::default() }, &contigs, false).unwrap_err();
        assert!(format!("{e:#}").contains("no translation table"), "{e:#}");
        // ... unless the genes table gives one
        assert!(parse_prodigal(&GeneInput { gff: none.as_bytes(), table: Some(11), ..Default::default() }, &contigs, false).is_ok());
        // tables that disagree
        assert!(parse_prodigal(&GeneInput { gff: gff.as_bytes(), table: Some(4), ..Default::default() }, &contigs, false).is_err());
        // a contig of another length
        let short = vec![contig("c1", &s1[..59]), contigs[1].clone()];
        assert!(parse_prodigal(&GeneInput { gff: gff.as_bytes(), ..Default::default() }, &short, false).is_err());
        // a genome stored with CRLF line ends: Prodigal keeps the '\r' of each header line in
        // seqhdr, and leaves it out of the sequence name (review B48)
        let crlf = gff.replace("seqhdr=\"c1\"", "seqhdr=\"c1 first contig\r\"").replace("seqhdr=\"c2\"", "seqhdr=\"c2\r\"");
        let (g, hash) = parse_prodigal(&GeneInput { gff: crlf.as_bytes(), ..Default::default() }, &contigs, true).unwrap();
        assert!(g.header_cr && g.full_headers);
        let blob = encode_blob(&[BlobGenome::new(7, &g, hash, &contigs).unwrap()], true).unwrap();
        assert_eq!(blob[4], GENE_VERSION_CR);
        let back = Blob::parse(&blob).unwrap().genome(0, &contigs).unwrap();
        assert_eq!(String::from_utf8(render(&back, &contigs, Want::ALL).unwrap().gff).unwrap(), crlf);
        // a header line with no name: Prodigal calls the contig Prodigal_Seq_<n>
        let unnamed = vec![contigs[0].clone(), contig("", "CCCATGAAATAGGG")];
        let prod = gff.replace("seqhdr=\"c2\"", "seqhdr=\"\"").replace("c2\tProdigal", "Prodigal_Seq_2\tProdigal");
        let (g, _) = parse_prodigal(&GeneInput { gff: prod.as_bytes(), ..Default::default() }, &unnamed, true).unwrap();
        let files = render(&g, &unnamed, Want::ALL).unwrap();
        assert_eq!(String::from_utf8(files.gff).unwrap(), prod);
        assert!(files.faa.windows(18).any(|w| w == b">Prodigal_Seq_2_1 "));
        // ... and Pyrodigal leaves it empty
        let pyro = gff.replace("seqhdr=\"c2\"", "seqhdr=\"\"").replace("c2\tProdigal", "\tProdigal").replace("Prodigal_v2.6.3\t", "pyrodigal_v3.7.1\t");
        let (g, _) = parse_prodigal(&GeneInput { gff: pyro.as_bytes(), ..Default::default() }, &unnamed, true).unwrap();
        assert_eq!(String::from_utf8(render(&g, &unnamed, Want::ALL).unwrap().gff).unwrap(), pyro);
        assert!(parse_prodigal(&GeneInput { gff: prod.replace("Prodigal_Seq_2\t", "\t").as_bytes(), ..Default::default() }, &unnamed, true).is_err());
    }

    #[test]
    fn set_directory() {
        let sets = vec![GeneSet {
            name: "prodigal".into(),
            profile: PROFILE_PRODIGAL,
            scores: false,
            source: "genes.tsv".into(),
            added: "2026-12-21T00:00:00Z".into(),
            blobs: vec![BlobRef { pack: 3, offset: 100, len: 50, xxh3: 9, slots: 4, live: vec![Live { index: 0, slot: 0, genes: 10 }, Live { index: 5, slot: 3, genes: 2 }] }],
        }];
        let mut w = Writer::new();
        write_sets(&sets, &mut w);
        let mut r = Reader::new(&w.buf);
        assert_eq!(read_sets(&mut r, 1).unwrap(), sets);
        assert!(r.is_empty());
    }
}
