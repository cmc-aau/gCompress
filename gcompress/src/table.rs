//! Tables of per-genome metadata: reading TSV and CSV files, the column store an archive keeps
//! them in, and the genome view that joins them to the catalogue (docs/METADATA.md).
//!
//! A table is stored as one blob between the packs and the catalogue, and named in the
//! catalogue's table directory ([`TableEntry`]):
//!
//! ```text
//! "GCZT" | u8 version | uvar rows | uvar columns
//! per column: str name | u8 type | uvar missing values | uvar stored length | u64le xxh3
//! per column: its stored bytes, one zstd frame
//! ```
//!
//! Column 0 is the key, `accession`. Inside a frame: a flag byte (bit 0: some values are
//! missing), then if so a presence bitmap (one bit per row, set where a value is present),
//! then the present values:
//!
//! - integer, boolean (0/1) and date (days since 1970-01-01): zigzag-encoded, as *byte
//!   planes*: a width byte (the bytes the largest value needs), then the lowest byte of every
//!   value, then the next byte of every value, and so on. Planes put bytes of similar entropy
//!   together, which zstd compresses better than varints.
//! - real: a mode byte. Mode 1, when every value is a decimal with at most 15 digits after
//!   the point (as numbers read from text are): the number of digits k, then the values times
//!   10^k as integers, in byte planes. Mode 2 is mode 1 for a column whose every value was
//!   written with exactly k digits after the point: it is read back with those k digits
//!   (review U10; readers before it refuse the mode). Mode 0: the IEEE 754 bits, in byte planes.
//! - text: a mode byte, then either the length of every value and their bytes (mode 0), or a
//!   dictionary (count, lengths, bytes) and the dictionary index of every value (mode 1).
//!
//! Every count and length is checked against the bytes that hold it before anything is
//! allocated, as in the catalogue and pack readers (DESIGN §19.1).

use crate::archive::Archive;
use crate::catalog::normalize_accession;
use crate::varint::{Reader, Writer};
use anyhow::{anyhow, bail, Context, Result};
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};
use std::sync::{Arc, OnceLock};
use xxhash_rust::xxh3::xxh3_64;

pub const TABLE_MAGIC: &[u8; 4] = b"GCZT";
const TABLE_VERSION: u8 = 1;
/// zstd level of the column frames.
const COLUMN_LEVEL: i32 = 17;
/// Columns are encoded on this many threads at most: each holds a column and a zstd context,
/// so memory grows with threads while time hardly does past this (R232's 1.2 GB table: 3.2 GB
/// and 44 s on 8 threads, 4.2 GB and 35 s on 16, 7.0 GB and 33 s on 96).
const ENCODE_THREADS: usize = 16;
/// Upper bound on a decompressed column frame.
const MAX_COLUMN_BYTES: u64 = 1 << 31;

/// Upper bound on the decompressed frame of a column of `rows` rows (see [`MAX_COLUMN_BYTES`]):
/// 32 bytes a row for numbers, dates and flags, which take at most 10, and 16 KiB a row for
/// text. A column over it is refused when stored, so a damaged or crafted frame cannot expand
/// past it when read.
fn column_bound(ty: ColType, rows: usize) -> u64 {
    let per_row: u64 = if ty == ColType::Text { 16 << 10 } else { 32 };
    (64u64 << 20).saturating_add((rows as u64).saturating_mul(per_row)).min(MAX_COLUMN_BYTES)
}
/// Cells read as a missing value (NULL), as written here.
pub const NULL_SPELLINGS: [&str; 5] = ["", "NA", "N/A", "na", "n/a"];
/// Words read as a missing value in any case: `none`, `None`, `NULL`, `Null`, ...
pub const NULL_WORDS: [&str; 2] = ["none", "null"];
/// The spellings of true and false a boolean column may use; the column keeps its own.
const BOOL_SPELLINGS: [(&str, &str); 7] = [("t", "f"), ("true", "false"), ("True", "False"), ("TRUE", "FALSE"), ("yes", "no"), ("Yes", "No"), ("YES", "NO")];
/// Name of the key column, and of the virtual table over the catalogue.
pub const KEY: &str = "accession";
pub const GENOMES: &str = "genomes";

fn is_null(s: &str) -> bool {
    NULL_SPELLINGS.contains(&s) || NULL_WORDS.iter().any(|w| s.eq_ignore_ascii_case(w))
}

// ---------------------------------------------------------------------------------------------
// types and the table directory

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ColType {
    Integer,
    Real,
    /// With the index of its spelling in [`BOOL_SPELLINGS`].
    Boolean(u8),
    Date,
    Text,
}

impl ColType {
    pub fn code(self) -> u8 {
        match self {
            ColType::Integer => 1,
            ColType::Real => 2,
            ColType::Date => 3,
            ColType::Text => 4,
            ColType::Boolean(k) => 16 + k,
        }
    }

    pub fn from_code(c: u8) -> Result<ColType> {
        Ok(match c {
            1 => ColType::Integer,
            2 => ColType::Real,
            3 => ColType::Date,
            4 => ColType::Text,
            c if (16..16 + BOOL_SPELLINGS.len() as u8).contains(&c) => ColType::Boolean(c - 16),
            _ => bail!("unknown column type {c}"),
        })
    }

    /// How a boolean column writes true and false.
    pub fn spellings(self) -> Option<(&'static str, &'static str)> {
        match self {
            ColType::Boolean(k) => BOOL_SPELLINGS.get(k as usize).copied(),
            _ => None,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            ColType::Integer => "integer",
            ColType::Real => "real",
            ColType::Boolean(_) => "boolean",
            ColType::Date => "date",
            ColType::Text => "text",
        }
    }

    /// A type named on the command line (`--types col=TYPE`). A boolean takes its spelling
    /// from the data, so it is given here with spelling 0.
    pub fn parse(s: &str) -> Result<ColType> {
        Ok(match s.trim().to_ascii_lowercase().as_str() {
            "integer" | "int" => ColType::Integer,
            "real" | "float" | "double" => ColType::Real,
            "boolean" | "bool" => ColType::Boolean(0),
            "date" => ColType::Date,
            "text" | "string" => ColType::Text,
            other => bail!("unknown type {other:?} (known: integer, real, boolean, date, text)"),
        })
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ColumnInfo {
    pub name: String,
    pub ty: ColType,
    /// Rows where the value is missing.
    pub nulls: u64,
}

/// A table as the catalogue's table directory names it.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct TableEntry {
    pub name: String,
    pub offset: u64,
    pub len: u64,
    pub xxh3: u64,
    pub rows: u64,
    pub columns: Vec<ColumnInfo>,
    /// Where it came from: the files read.
    pub source: String,
    /// When it was added (ISO 8601, UTC).
    pub added: String,
}

impl TableEntry {
    pub fn write(&self, w: &mut Writer) {
        w.str(&self.name);
        w.uvar(self.offset);
        w.uvar(self.len);
        w.u64le(self.xxh3);
        w.uvar(self.rows);
        w.uvar(self.columns.len() as u64);
        for c in &self.columns {
            w.str(&c.name);
            w.u8(c.ty.code());
            w.uvar(c.nulls);
        }
        w.str(&self.source);
        w.str(&self.added);
    }

    pub fn read(r: &mut Reader) -> Result<TableEntry> {
        let mut t = TableEntry { name: r.str()?, offset: r.uvar()?, len: r.uvar()?, xxh3: r.u64le()?, rows: r.uvar()?, ..Default::default() };
        // a column takes 3 bytes at least: name length, type, missing count
        let n = r.count(3)?;
        for _ in 0..n {
            t.columns.push(ColumnInfo { name: r.str()?, ty: ColType::from_code(r.u8()?)?, nulls: r.uvar()? });
        }
        t.source = r.str()?;
        t.added = r.str()?;
        check_table_name(&t.name)?;
        if t.columns.first().is_none_or(|c| c.name != KEY) {
            bail!("table {}: the first column is not `{KEY}`", t.name);
        }
        Ok(t)
    }
}

/// A table name is a lowercase SQL identifier: letters, digits and `_`, starting with a letter.
/// `genomes` is taken by the virtual table over the catalogue.
pub fn check_table_name(name: &str) -> Result<()> {
    let ok = name.len() <= 64
        && name.bytes().next().is_some_and(|b| b.is_ascii_lowercase())
        && name.bytes().all(|b| b.is_ascii_lowercase() || b.is_ascii_digit() || b == b'_')
        && !name.starts_with("sqlite_");
    if !ok {
        bail!("invalid table name {name:?}: use lowercase letters, digits and '_', starting with a letter");
    }
    if name == GENOMES {
        bail!("the table name `{GENOMES}` is taken (it names the catalogue in SQL)");
    }
    Ok(())
}

/// A table ready to be written into an archive: its directory entry (offset not yet set) and
/// its blob.
pub struct NewTable {
    pub entry: TableEntry,
    pub blob: Vec<u8>,
}

// ---------------------------------------------------------------------------------------------
// decoded columns

/// Strings stored end to end.
#[derive(Clone, Default, Debug)]
pub struct Strings {
    data: String,
    ends: Vec<usize>,
}

impl Strings {
    fn push(&mut self, s: &str) {
        self.data.push_str(s);
        self.ends.push(self.data.len());
    }
    pub fn len(&self) -> usize {
        self.ends.len()
    }
    pub fn is_empty(&self) -> bool {
        self.ends.is_empty()
    }
    pub fn get(&self, i: usize) -> &str {
        let start = if i == 0 { 0 } else { self.ends[i - 1] };
        &self.data[start..self.ends[i]]
    }
}

#[derive(Clone, Debug)]
pub enum Values {
    /// Integers, booleans (0/1) and dates (days since 1970-01-01), one per row.
    Int(Vec<i64>),
    Real(Vec<f64>),
    /// The distinct strings, and for every row the index of its string.
    Text(Strings, Vec<u32>),
}

/// One column, decoded: a value for every row, and which rows have none.
#[derive(Clone, Debug)]
pub struct Column {
    pub ty: ColType,
    /// `true` where the value is missing; empty when none is.
    missing: Vec<bool>,
    pub values: Values,
    /// A real column whose every value was written with this many digits after the point
    /// ("0.10", "2.50"): its text keeps them (review U10). `None`: the shortest form.
    pub digits: Option<u8>,
}

/// One value of a column, typed.
#[derive(Clone, Debug, PartialEq)]
pub enum Cell<'a> {
    Null,
    Int(i64),
    Real(f64),
    Bool(bool),
    /// Days since 1970-01-01.
    Date(i64),
    Text(&'a str),
    Owned(String),
}

impl Column {
    pub fn len(&self) -> usize {
        match &self.values {
            Values::Int(v) => v.len(),
            Values::Real(v) => v.len(),
            Values::Text(_, v) => v.len(),
        }
    }
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
    pub fn is_null(&self, row: usize) -> bool {
        !self.missing.is_empty() && self.missing[row]
    }
    pub fn null_count(&self) -> u64 {
        self.missing.iter().filter(|&&m| m).count() as u64
    }

    /// The value of row `row`. Panics if there is no such row, as indexing a slice does.
    pub fn cell(&self, row: usize) -> Cell<'_> {
        if self.is_null(row) {
            return Cell::Null;
        }
        match (&self.values, self.ty) {
            (Values::Int(v), ColType::Boolean(_)) => Cell::Bool(v[row] != 0),
            (Values::Int(v), ColType::Date) => Cell::Date(v[row]),
            (Values::Int(v), _) => Cell::Int(v[row]),
            (Values::Real(v), _) => Cell::Real(v[row]),
            (Values::Text(s, idx), _) => Cell::Text(s.get(idx[row] as usize)),
        }
    }

    /// The value as text, as `table export` writes it; nothing for a missing value.
    pub fn write_text(&self, row: usize, out: &mut String) {
        use std::fmt::Write;
        match self.cell(row) {
            Cell::Null => {}
            Cell::Int(v) => {
                let _ = write!(out, "{v}");
            }
            Cell::Real(v) => match self.digits {
                Some(k) => {
                    let _ = write!(out, "{v:.*}", k as usize);
                }
                None => write_real(v, out),
            },
            Cell::Bool(b) => {
                let (t, f) = match self.ty {
                    ColType::Boolean(k) => BOOL_SPELLINGS[k as usize],
                    _ => ("t", "f"),
                };
                out.push_str(if b { t } else { f });
            }
            Cell::Date(d) => out.push_str(&format_date(d)),
            Cell::Text(s) => out.push_str(s),
            Cell::Owned(s) => out.push_str(&s),
        }
    }

    /// The rows `keep`, in that order.
    fn take(&self, keep: &[u32]) -> Column {
        let missing = if self.missing.is_empty() { Vec::new() } else { keep.iter().map(|&r| self.missing[r as usize]).collect() };
        let values = match &self.values {
            Values::Int(v) => Values::Int(keep.iter().map(|&r| v[r as usize]).collect()),
            Values::Real(v) => Values::Real(keep.iter().map(|&r| v[r as usize]).collect()),
            Values::Text(s, idx) => Values::Text(s.clone(), keep.iter().map(|&r| idx[r as usize]).collect()),
        };
        Column { ty: self.ty, missing, values, digits: self.digits }
    }
}

/// A real as text: the shortest form that reads back as the same number, in exponent form
/// only when it is very large or very small.
pub fn write_real(v: f64, out: &mut String) {
    use std::fmt::Write;
    let a = v.abs();
    if a != 0.0 && !(1e-6..1e16).contains(&a) {
        let _ = write!(out, "{v:e}");
    } else {
        let _ = write!(out, "{v}");
    }
}

/// Days since 1970-01-01 of a valid date `YYYY-MM-DD`.
pub fn parse_date(s: &str) -> Option<i64> {
    let b = s.as_bytes();
    if b.len() != 10 || b[4] != b'-' || b[7] != b'-' {
        return None;
    }
    let num = |r: std::ops::Range<usize>| -> Option<i64> { b[r.clone()].iter().all(u8::is_ascii_digit).then(|| s[r].parse().ok()).flatten() };
    let (y, m, d) = (num(0..4)?, num(5..7)?, num(8..10)?);
    let leap = (y % 4 == 0 && y % 100 != 0) || y % 400 == 0;
    let days_in = [31, if leap { 29 } else { 28 }, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31];
    if !(1..=12).contains(&m) || d < 1 || d > days_in[m as usize - 1] {
        return None;
    }
    // days from civil (H. Hinnant)
    let y = if m <= 2 { y - 1 } else { y };
    let era = y.div_euclid(400);
    let yoe = y - era * 400;
    let mp = (m + 9) % 12;
    let doy = (153 * mp + 2) / 5 + d - 1;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    Some(era * 146_097 + doe - 719_468)
}

pub fn format_date(days: i64) -> String {
    // a stored date may be any number: far-off ones print as some far-off date
    let z = days.wrapping_add(719_468);
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    format!("{y:04}-{m:02}-{d:02}")
}

// ---------------------------------------------------------------------------------------------
// type inference and parsing of cells

/// An integer as written by a program: an optional '-', no leading zeros, fits 64 bits.
fn parse_int(s: &str) -> Option<i64> {
    let digits = s.strip_prefix('-').unwrap_or(s);
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) || (digits.len() > 1 && digits.starts_with('0')) {
        return None;
    }
    s.parse().ok()
}

/// A decimal number: digits, '.', an exponent and signs only (so not "inf" or "nan"), and no
/// leading zeros (so "007" stays text, as an identifier would).
fn parse_real(s: &str) -> Option<f64> {
    if !s.bytes().any(|b| b.is_ascii_digit()) || !s.bytes().all(|b| b.is_ascii_digit() || matches!(b, b'.' | b'e' | b'E' | b'+' | b'-')) {
        return None;
    }
    let b = s.trim_start_matches(['-', '+']).as_bytes();
    if (b.len() > 1 && b[0] == b'0' && b[1].is_ascii_digit()) || s.starts_with('+') {
        return None; // an identifier or a telephone number, not a quantity
    }
    s.parse::<f64>().ok().filter(|v| v.is_finite())
}

/// A number as (negative, significant digits, exponent) with value 0.DIGITS x 10^exponent:
/// the same for every spelling of one decimal value ("1.50", "15e-1", "1.5"). Zero is
/// (false, "", 0).
fn decimal_key(s: &str) -> Option<(bool, Vec<u8>, i64)> {
    let (neg, rest) = match s.as_bytes().first()? {
        b'-' => (true, &s[1..]),
        b'+' => (false, &s[1..]),
        _ => (false, s),
    };
    let (mantissa, exp) = match rest.find(['e', 'E']) {
        Some(at) => (&rest[..at], rest[at + 1..].parse::<i64>().ok()?),
        None => (rest, 0),
    };
    let (int, frac) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    let mut digits: Vec<u8> = int.bytes().chain(frac.bytes()).collect();
    if digits.is_empty() || !digits.iter().all(u8::is_ascii_digit) {
        return None;
    }
    let mut point = int.len() as i64 + exp;
    let lead = digits.iter().take_while(|&&d| d == b'0').count();
    digits.drain(..lead);
    point -= lead as i64;
    while digits.last() == Some(&b'0') {
        digits.pop();
    }
    if digits.is_empty() {
        return Some((false, digits, 0));
    }
    Some((neg, digits, point))
}

/// Whether a number survives being stored as a 64-bit float: reading it back gives the same
/// decimal value. Up to 15 significant digits always do; longer ones are compared.
fn exact_as_real(s: &str) -> bool {
    let Some((_, digits, point)) = decimal_key(s) else { return false };
    if digits.len() <= 15 && (-290..=290).contains(&point) {
        return true;
    }
    s.parse::<f64>().is_ok_and(|v| v.is_finite() && decimal_key(&format!("{v:e}")) == decimal_key(s))
}

fn bool_spelling(s: &str) -> Option<(u8, bool)> {
    BOOL_SPELLINGS.iter().enumerate().find_map(|(k, (t, f))| (s == *t).then_some((k as u8, true)).or((s == *f).then_some((k as u8, false))))
}

/// The type of a column from all its values: integer, else real, else boolean, else date,
/// else text. A column with no values is text.
#[cfg(test)]
fn infer(cells: &[&str]) -> ColType {
    infer_noted(cells, &is_null).0
}

/// [`infer`], with the cells `null` accepts read as missing, and a note when the type may
/// surprise: numbers kept as text because a float would change them, or a column of numbers
/// that is text because of a few other values (it then compares as text: "100" < "95").
fn infer_noted(cells: &[&str], null: &dyn Fn(&str) -> bool) -> (ColType, Option<String>) {
    let (mut int, mut real, mut date) = (true, true, true);
    let mut boolean: Option<u8> = None;
    let mut bool_ok = true;
    let mut any = false;
    let mut inexact: Option<&str> = None;
    let ty = 'ty: {
        for s in cells.iter().filter(|s| !null(s)) {
            any = true;
            int = int && parse_int(s).is_some();
            real = real && (int || parse_real(s).is_some());
            if real && inexact.is_none() && !(int && s.len() <= 15) && !exact_as_real(s) {
                inexact = Some(s);
            }
            date = date && parse_date(s).is_some();
            if bool_ok {
                match (bool_spelling(s), boolean) {
                    (Some((k, _)), None) => boolean = Some(k),
                    (Some((k, _)), Some(b)) if k == b => {}
                    _ => bool_ok = false,
                }
            }
            if !int && !real && !date && !bool_ok {
                break 'ty ColType::Text;
            }
        }
        match () {
            _ if !any => ColType::Text,
            _ if int => ColType::Integer,
            _ if real && inexact.is_none() => ColType::Real,
            _ if real => {
                let note = format!("numbers such as {:?} have more digits than a number column keeps, so the column is text (and compares as text); --types COLUMN=real stores them rounded", inexact.unwrap_or_default());
                return (ColType::Text, Some(note));
            }
            _ if bool_ok => ColType::Boolean(boolean.unwrap_or(0)),
            _ if date => ColType::Date,
            _ => ColType::Text,
        }
    };
    if ty == ColType::Real {
        return (ty, respelt(cells, null));
    }
    if ty != ColType::Text {
        return (ty, None);
    }
    // mostly numbers (four in five or more): say which values make it text
    let present: Vec<&str> = cells.iter().copied().filter(|s| !null(s)).collect();
    let numbers = present.iter().filter(|s| parse_int(s).is_some() || parse_real(s).is_some()).count();
    if present.len() < 3 || numbers * 5 < present.len() * 4 {
        return (ty, None);
    }
    let mut others: BTreeMap<&str, usize> = BTreeMap::new();
    for s in present.iter().filter(|s| parse_int(s).is_none() && parse_real(s).is_none()) {
        *others.entry(s).or_default() += 1;
    }
    let mut top: Vec<(&str, usize)> = others.into_iter().collect();
    top.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(b.0)));
    let shown: Vec<String> = top.iter().take(3).map(|(v, n)| format!("{v:?} ({n})")).collect();
    let first = top.first().map_or("", |t| t.0);
    let note = format!(
        "{} of {} values are not numbers ({}{}), so the column is text and compares as text (\"100\" < \"95\"). If they mean a missing value, add the table again with `table add --replace --null {first:?}`",
        present.len() - numbers,
        present.len(),
        shown.join(", "),
        if top.len() > 3 { ", ..." } else { "" }
    );
    (ty, Some(note))
}

/// A note for a column of numbers that look like versions or identifiers, whose spelling a
/// number does not keep: `1.10` next to `1.9` (programs that write numbers end them in zeros
/// only when all have the same decimals, or in `.0`), and `1E5`.
fn respelt(cells: &[&str], null: &dyn Fn(&str) -> bool) -> Option<String> {
    let mut mixed = false;
    let (mut width, mut zero, mut exponent) = (None, None, None);
    for s in cells.iter().copied().filter(|s| !null(s)) {
        let d = plain_decimals(s);
        mixed |= *width.get_or_insert(d) != d;
        if zero.is_none() && d.is_some_and(|d| d >= 2) && s.ends_with('0') {
            zero = Some(s);
        }
        if exponent.is_none() && s.split_once(['e', 'E']).is_some_and(|(a, b)| [a, b].iter().all(|x| !x.is_empty() && x.bytes().all(|c| c.is_ascii_digit()))) {
            exponent = Some(s);
        }
    }
    let s = zero.filter(|_| mixed).or(exponent)?;
    let mut out = String::new();
    write_real(s.parse().ok()?, &mut out);
    Some(format!("the values are stored as numbers, so {s:?} is written back as {out}; if they are versions or identifiers, add the table again with `table add --replace --types COLUMN=text`"))
}

/// Parse the cells of a column as `ty`. `rows` gives the input row of each cell, for errors.
fn parse_column(name: &str, ty: ColType, cells: &[&str], rows: &dyn Fn(usize) -> String, null: &dyn Fn(&str) -> bool) -> Result<Column> {
    let n = cells.len();
    let missing: Vec<bool> = cells.iter().map(|s| null(s)).collect();
    let missing = if missing.iter().any(|&m| m) { missing } else { Vec::new() };
    let bad = |i: usize| {
        anyhow!(
            "column {name:?}, {}: {:?} is not {}",
            rows(i),
            cells[i],
            match ty {
                ColType::Integer => "an integer",
                ColType::Real => "a number",
                ColType::Boolean(_) => "a boolean (t/f, true/false or yes/no, spelt the same way throughout)",
                ColType::Date => "a date (YYYY-MM-DD)",
                ColType::Text => "text",
            }
        )
    };
    let present = |i: usize| missing.is_empty() || !missing[i];
    let (ty, values) = match ty {
        ColType::Integer | ColType::Date => {
            let mut v = vec![0i64; n];
            for i in (0..n).filter(|&i| present(i)) {
                v[i] = if ty == ColType::Date { parse_date(cells[i]) } else { parse_int(cells[i]) }.ok_or_else(|| bad(i))?;
            }
            (ty, Values::Int(v))
        }
        ColType::Real => {
            let mut v = vec![0f64; n];
            for i in (0..n).filter(|&i| present(i)) {
                v[i] = parse_real(cells[i]).ok_or_else(|| bad(i))?;
            }
            // the digits after the point, when every value has the same number of them
            let mut digits: Option<Option<usize>> = None;
            for i in (0..n).filter(|&i| present(i)) {
                let d = plain_decimals(cells[i]);
                if *digits.get_or_insert(d) != d {
                    digits = Some(None);
                    break;
                }
            }
            let digits = digits.flatten().filter(|&k| k < POW10.len() && exact_at(&(0..n).filter(|&i| present(i)).map(|i| v[i]).collect::<Vec<_>>(), k));
            return Ok(Column { ty, missing, values: Values::Real(v), digits: digits.map(|k| k as u8) });
        }
        ColType::Boolean(_) => {
            let mut v = vec![0i64; n];
            let mut spelling = None;
            for i in (0..n).filter(|&i| present(i)) {
                let (k, b) = bool_spelling(cells[i]).ok_or_else(|| bad(i))?;
                if *spelling.get_or_insert(k) != k {
                    return Err(bad(i));
                }
                v[i] = i64::from(b);
            }
            (ColType::Boolean(spelling.unwrap_or(0)), Values::Int(v))
        }
        ColType::Text => {
            let mut s = Strings::default();
            let mut ids: HashMap<&str, u32> = HashMap::new();
            let mut idx = vec![0u32; n];
            for i in (0..n).filter(|&i| present(i)) {
                idx[i] = *ids.entry(cells[i]).or_insert_with(|| {
                    s.push(cells[i]);
                    (s.len() - 1) as u32
                });
            }
            (ty, Values::Text(s, idx))
        }
    };
    Ok(Column { ty, missing, values, digits: None })
}

/// The digits after the point of a number written plainly ("-12.50": 2, "7": 0); `None` for
/// any other form ("1e3", ".5", "+1").
fn plain_decimals(s: &str) -> Option<usize> {
    let body = s.strip_prefix('-').unwrap_or(s);
    let (whole, frac) = body.split_once('.').unwrap_or((body, ""));
    let ok = !whole.is_empty() && whole.bytes().all(|b| b.is_ascii_digit()) && frac.bytes().all(|b| b.is_ascii_digit()) && body.contains('.') != frac.is_empty();
    ok.then_some(frac.len())
}

/// Whether every value is `n / 10^k` for an integer `n` below 2^53, read back exactly.
fn exact_at(vals: &[f64], k: usize) -> bool {
    vals.iter().all(|&v| {
        let n = (v * POW10[k]).round();
        // through i64, as the decoder does: -0.0 comes back as 0.0, so it is not taken
        n.abs() < 9_007_199_254_740_992.0 && ((n as i64) as f64 / POW10[k]).to_bits() == v.to_bits()
    })
}

// ---------------------------------------------------------------------------------------------
// encoding

/// Powers of ten, all exact as doubles.
const POW10: [f64; 16] = [1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15];

/// Values as byte planes: the width in bytes, then byte 0 of every value, byte 1 of every value...
fn write_planes(w: &mut Writer, vals: &[u64]) {
    let width = vals.iter().map(|v| (64 - v.leading_zeros()).div_ceil(8)).max().unwrap_or(0) as usize;
    w.u8(width as u8);
    let mut plane = vec![0u8; vals.len()];
    for k in 0..width {
        for (p, v) in plane.iter_mut().zip(vals) {
            *p = (v >> (8 * k)) as u8;
        }
        w.fixed(&plane);
    }
}

fn read_planes(r: &mut Reader, n: usize) -> Result<Vec<u64>> {
    let width = r.u8()? as usize;
    if width > 8 {
        bail!("byte planes {width} wide");
    }
    let bytes = r.fixed(n.checked_mul(width).context("planes overflow")?)?;
    let mut out = vec![0u64; n];
    for k in 0..width {
        for (o, &b) in out.iter_mut().zip(&bytes[k * n..(k + 1) * n]) {
            *o |= u64::from(b) << (8 * k);
        }
    }
    Ok(out)
}

/// The digits after the point that every value needs, if each is `n / 10^k` for an integer
/// `n` below 2^53, read back exactly.
fn decimal_digits(vals: &[f64]) -> Option<usize> {
    (0..POW10.len()).find(|&k| exact_at(vals, k))
}

fn zigzag(v: i64) -> u64 {
    ((v << 1) ^ (v >> 63)) as u64
}
fn unzigzag(v: u64) -> i64 {
    ((v >> 1) as i64) ^ -((v & 1) as i64)
}

/// A column's frame before compression.
fn encode_column(c: &Column) -> Vec<u8> {
    let mut w = Writer::new();
    let n = c.len();
    let has_missing = c.missing.iter().any(|&m| m);
    w.u8(u8::from(has_missing));
    if has_missing {
        let mut bits = vec![0u8; n.div_ceil(8)];
        for (i, &m) in c.missing.iter().enumerate() {
            if !m {
                bits[i / 8] |= 1 << (i % 8);
            }
        }
        w.fixed(&bits);
    }
    let rows = (0..n).filter(|&i| !c.is_null(i));
    match &c.values {
        Values::Int(v) => write_planes(&mut w, &rows.map(|i| zigzag(v[i])).collect::<Vec<_>>()),
        Values::Real(v) => {
            let vals: Vec<f64> = rows.map(|i| v[i]).collect();
            // mode 2: as mode 1, at the scale every value was written with, which the text keeps
            if let Some(k) = c.digits.filter(|&k| exact_at(&vals, k as usize)) {
                w.u8(2);
                w.u8(k);
                write_planes(&mut w, &vals.iter().map(|&x| zigzag((x * POW10[k as usize]).round() as i64)).collect::<Vec<_>>());
                return w.buf;
            }
            match decimal_digits(&vals) {
                Some(k) => {
                    w.u8(1);
                    w.u8(k as u8);
                    write_planes(&mut w, &vals.iter().map(|&x| zigzag((x * POW10[k]).round() as i64)).collect::<Vec<_>>());
                }
                None => {
                    w.u8(0);
                    write_planes(&mut w, &vals.iter().map(|x| x.to_bits()).collect::<Vec<_>>());
                }
            }
        }
        Values::Text(s, idx) => {
            let rows: Vec<usize> = rows.collect();
            // a dictionary when values repeat: fewer than a quarter are distinct
            let mut used = vec![false; s.len()];
            rows.iter().for_each(|&i| used[idx[i] as usize] = true);
            let distinct = used.iter().filter(|&&u| u).count();
            if distinct * 4 < rows.len() {
                // only the strings in use, numbered in order of first use
                let mut new_id = vec![u32::MAX; s.len()];
                let mut dict: Vec<u32> = Vec::with_capacity(distinct);
                for &i in &rows {
                    let k = idx[i] as usize;
                    if new_id[k] == u32::MAX {
                        new_id[k] = dict.len() as u32;
                        dict.push(k as u32);
                    }
                }
                w.u8(1);
                w.uvar(dict.len() as u64);
                dict.iter().for_each(|&k| w.uvar(s.get(k as usize).len() as u64));
                dict.iter().for_each(|&k| w.fixed(s.get(k as usize).as_bytes()));
                rows.iter().for_each(|&i| w.uvar(u64::from(new_id[idx[i] as usize])));
            } else {
                w.u8(0);
                rows.iter().for_each(|&i| w.uvar(s.get(idx[i] as usize).len() as u64));
                rows.iter().for_each(|&i| w.fixed(s.get(idx[i] as usize).as_bytes()));
            }
        }
    }
    w.buf
}

/// A column, encoded and compressed, with its directory entry.
fn frame(name: &str, c: &Column) -> Result<(ColumnInfo, Vec<u8>)> {
    let raw = encode_column(c);
    let bound = column_bound(c.ty, c.len());
    if raw.len() as u64 > bound {
        bail!("column {name}: {} bytes, more than the {bound} a column of {} rows may hold", raw.len(), c.len());
    }
    let z = zstd::bulk::compress(&raw, COLUMN_LEVEL)?;
    Ok((ColumnInfo { name: name.to_string(), ty: c.ty, nulls: c.null_count() }, z))
}

/// Run `f` on a pool of at most [`ENCODE_THREADS`] threads.
fn encode_pool<T: Send>(f: impl FnOnce() -> T + Send) -> Result<T> {
    let n = rayon::current_num_threads().min(ENCODE_THREADS);
    Ok(rayon::ThreadPoolBuilder::new().num_threads(n).build()?.install(f))
}

/// The blob of a table whose column 0 is the key, and its directory entry.
fn encode_table(name: &str, names: &[String], cols: &[Column], source: &str) -> Result<NewTable> {
    let rows = cols.first().map_or(0, |c| c.len());
    let parts: Vec<(ColumnInfo, Vec<u8>)> = encode_pool(|| names.par_iter().zip(cols).map(|(n, c)| frame(n, c)).collect::<Result<_>>())??;
    assemble(name, rows, parts, source)
}

fn assemble(name: &str, rows: usize, parts: Vec<(ColumnInfo, Vec<u8>)>, source: &str) -> Result<NewTable> {
    let mut w = Writer::new();
    w.fixed(TABLE_MAGIC);
    w.u8(TABLE_VERSION);
    w.uvar(rows as u64);
    w.uvar(parts.len() as u64);
    let mut columns = Vec::with_capacity(parts.len());
    let mut frames = Vec::with_capacity(parts.len());
    for (info, z) in parts {
        w.str(&info.name);
        w.u8(info.ty.code());
        w.uvar(info.nulls);
        w.uvar(z.len() as u64);
        w.u64le(xxh3_64(&z));
        columns.push(info);
        frames.push(z);
    }
    for z in &frames {
        w.fixed(z);
    }
    let blob = w.buf;
    let entry =
        TableEntry { name: name.to_string(), offset: 0, len: blob.len() as u64, xxh3: xxh3_64(&blob), rows: rows as u64, columns, source: source.to_string(), added: crate::timestamp::now_iso() };
    Ok(NewTable { entry, blob })
}

// ---------------------------------------------------------------------------------------------
// decoding

struct StoredColumn {
    name: String,
    ty: ColType,
    nulls: u64,
    start: usize,
    len: usize,
    xxh3: u64,
}

/// A hasher for string keys: xxh3, much faster than the default for a million accessions.
#[derive(Clone, Copy, Default)]
pub struct FastHash;

impl std::hash::BuildHasher for FastHash {
    type Hasher = FastHasher;
    fn build_hasher(&self) -> FastHasher {
        FastHasher(0)
    }
}

pub struct FastHasher(u64);

impl std::hash::Hasher for FastHasher {
    fn write(&mut self, bytes: &[u8]) {
        self.0 = xxhash_rust::xxh3::xxh3_64_with_seed(bytes, self.0);
    }
    fn finish(&self) -> u64 {
        self.0
    }
}

/// Where a table's column frames are: in memory, or in the archive at an offset.
enum Frames {
    Mem(Vec<u8>),
    File(std::fs::File, u64),
}

/// A table's blob, its directory parsed; columns are decoded on demand.
pub struct StoredTable {
    frames: Frames,
    pub rows: usize,
    cols: Vec<StoredColumn>,
}

impl StoredTable {
    /// Parse a blob. `max_rows` bounds the rows it may claim: a table has a row for a genome
    /// of the archive at most, so the number of genomes in its packs.
    pub fn parse(bytes: Vec<u8>, max_rows: u64) -> Result<StoredTable> {
        let (rows, cols) = Self::directory(&bytes, bytes.len() as u64, max_rows)?;
        Ok(StoredTable { frames: Frames::Mem(bytes), rows, cols })
    }

    /// The blob of `len` bytes at `offset` in `file`, reading only its directory now and each
    /// column's frame when it is decoded. The checksum over the whole blob is not checked:
    /// each frame has its own, and the caller compares the directory with the catalogue's.
    pub fn open(file: std::fs::File, offset: u64, len: u64, max_rows: u64) -> Result<StoredTable> {
        use std::os::unix::fs::FileExt;
        let mut want = len.min(64 << 10);
        loop {
            let mut head = vec![0u8; want as usize];
            file.read_exact_at(&mut head, offset)?;
            match Self::directory(&head, len, max_rows) {
                Ok((rows, cols)) => return Ok(StoredTable { frames: Frames::File(file, offset), rows, cols }),
                // a directory longer than what was read: read more
                Err(_) if want < len => want = len.min(want * 16),
                Err(e) => return Err(e),
            }
        }
    }

    /// Parse the directory at the start of `head`, the first bytes of a blob of `len` bytes.
    fn directory(head: &[u8], len: u64, max_rows: u64) -> Result<(usize, Vec<StoredColumn>)> {
        let mut r = Reader::new(head);
        if r.fixed(4)? != TABLE_MAGIC {
            bail!("not a table");
        }
        let v = r.u8()?;
        if v != TABLE_VERSION {
            bail!("unsupported table version {v}");
        }
        let rows = r.uvar()?;
        if rows > max_rows || rows >= u64::from(u32::MAX) {
            bail!("table claims {rows} rows, more than the archive has genomes");
        }
        // a column's directory entry takes 12 bytes at least
        let n = r.count(12)?;
        let mut cols = Vec::with_capacity(n);
        let mut total = 0u64;
        for _ in 0..n {
            let (name, ty, nulls, len, xxh3) = (r.str()?, ColType::from_code(r.u8()?)?, r.uvar()?, r.uvar()?, r.u64le()?);
            if nulls > rows {
                bail!("column {name}: more missing values than rows");
            }
            total = total.checked_add(len).context("column lengths overflow")?;
            cols.push(StoredColumn { name, ty, nulls, start: 0, len: len as usize, xxh3 });
        }
        if Some(total) != len.checked_sub(r.pos() as u64) {
            bail!("column lengths do not add up to the blob");
        }
        let mut at = r.pos();
        for c in cols.iter_mut() {
            c.start = at;
            at += c.len;
        }
        if cols.first().is_none_or(|c| c.name != KEY || c.ty != ColType::Text || c.nulls != 0) {
            bail!("the first column is not a complete `{KEY}` column");
        }
        let mut seen = HashSet::new();
        if let Some(c) = cols.iter().find(|c| !seen.insert(c.name.as_str())) {
            bail!("column {} appears twice", c.name);
        }
        Ok((rows as usize, cols))
    }

    /// Whether the directory says what the catalogue's entry for the table says.
    pub fn matches(&self, e: &TableEntry) -> bool {
        self.rows as u64 == e.rows && self.cols.len() == e.columns.len() && self.cols.iter().zip(&e.columns).all(|(c, i)| c.name == i.name && c.ty == i.ty && c.nulls == i.nulls)
    }

    pub fn n_columns(&self) -> usize {
        self.cols.len()
    }
    pub fn name(&self, i: usize) -> &str {
        &self.cols[i].name
    }
    pub fn ty(&self, i: usize) -> ColType {
        self.cols[i].ty
    }
    pub fn names(&self) -> Vec<String> {
        self.cols.iter().map(|c| c.name.clone()).collect()
    }

    /// Decode column `i`, checking its checksum and every count in it.
    pub fn decode(&self, i: usize) -> Result<Column> {
        let c = &self.cols[i];
        self.decode_inner(i).with_context(|| format!("column {}", c.name))
    }

    fn decode_inner(&self, i: usize) -> Result<Column> {
        use std::os::unix::fs::FileExt;
        let c = &self.cols[i];
        let read;
        let z: &[u8] = match &self.frames {
            Frames::Mem(b) => &b[c.start..c.start + c.len],
            Frames::File(f, offset) => {
                let mut buf = vec![0u8; c.len];
                f.read_exact_at(&mut buf, offset + c.start as u64)?;
                read = buf;
                &read
            }
        };
        if xxh3_64(z) != c.xxh3 {
            bail!("checksum mismatch");
        }
        let bound = column_bound(c.ty, self.rows);
        let mut raw = Vec::new();
        zstd::stream::read::Decoder::new(z)?.take(bound + 1).read_to_end(&mut raw)?;
        if raw.len() as u64 > bound {
            bail!("column is too large");
        }
        let n = self.rows;
        let mut r = Reader::new(&raw);
        let flags = r.u8()?;
        if flags > 1 {
            bail!("unknown flags {flags}");
        }
        let missing: Vec<bool> = if flags == 1 {
            let bits = r.fixed(n.div_ceil(8))?;
            if !n.is_multiple_of(8) && bits[n / 8] >> (n % 8) != 0 {
                bail!("presence bits set past the last row");
            }
            (0..n).map(|i| bits[i / 8] & (1 << (i % 8)) == 0).collect()
        } else {
            Vec::new()
        };
        let nulls = missing.iter().filter(|&&m| m).count();
        if nulls as u64 != c.nulls {
            bail!("missing values do not match the directory");
        }
        let present = n - nulls;
        let is_present = |i: usize| missing.is_empty() || !missing[i];
        // spread the present values over the rows
        let spread = |vals: Vec<u64>| -> Vec<u64> {
            if missing.is_empty() {
                return vals;
            }
            let mut out = vec![0u64; n];
            let mut it = vals.into_iter();
            for (i, o) in out.iter_mut().enumerate() {
                if is_present(i) {
                    *o = it.next().unwrap_or(0);
                }
            }
            out
        };
        let mut digits = None;
        let values = match c.ty {
            ColType::Integer | ColType::Date | ColType::Boolean(_) => {
                let v: Vec<i64> = spread(read_planes(&mut r, present)?).into_iter().map(unzigzag).collect();
                if matches!(c.ty, ColType::Boolean(_)) && v.iter().any(|x| !(0..=1).contains(x)) {
                    bail!("boolean value out of range");
                }
                Values::Int(v)
            }
            ColType::Real => match r.u8()? {
                0 => Values::Real(spread(read_planes(&mut r, present)?).into_iter().map(f64::from_bits).collect()),
                mode @ (1 | 2) => {
                    let k = r.u8()? as usize;
                    let p = *POW10.get(k).ok_or_else(|| anyhow!("{k} decimal digits"))?;
                    if mode == 2 {
                        digits = Some(k as u8);
                    }
                    Values::Real(spread(read_planes(&mut r, present)?).into_iter().map(|x| unzigzag(x) as f64 / p).collect())
                }
                m => bail!("unknown real mode {m}"),
            },
            ColType::Text => {
                // every present value takes a byte at least
                if present > r.remaining() {
                    bail!("fewer values than rows");
                }
                let mode = r.u8()?;
                let n_strings = match mode {
                    0 => present,
                    1 => r.count(1)?,
                    _ => bail!("unknown text mode {mode}"),
                };
                if n_strings > r.remaining() {
                    bail!("more strings than bytes");
                }
                let lens: Vec<usize> = (0..n_strings).map(|_| r.count(1)).collect::<Result<_>>()?;
                let total: usize = lens.iter().sum();
                let bytes = r.fixed(total)?;
                let data = std::str::from_utf8(bytes).context("text is not UTF-8")?;
                let mut ends = Vec::with_capacity(n_strings);
                let mut at = 0;
                for l in lens {
                    at += l;
                    if !data.is_char_boundary(at) {
                        bail!("a string ends inside a character");
                    }
                    ends.push(at);
                }
                let strings = Strings { data: data.to_string(), ends };
                let mut idx = vec![0u32; n];
                let mut k = 0u32;
                for i in (0..n).filter(|&i| is_present(i)) {
                    idx[i] = if mode == 0 {
                        k += 1;
                        k - 1
                    } else {
                        let j = r.uvar()?;
                        if j >= n_strings as u64 {
                            bail!("dictionary index out of range");
                        }
                        j as u32
                    };
                }
                Values::Text(strings, idx)
            }
        };
        if !r.is_empty() {
            bail!("trailing bytes");
        }
        Ok(Column { ty: c.ty, missing, values, digits })
    }

    /// The whole table, decoded.
    pub fn decode_all(&self) -> Result<Vec<Column>> {
        (0..self.cols.len()).into_par_iter().map(|i| self.decode(i)).collect()
    }
}

/// Keep the rows of a table whose accession is in `keep` (for `subset` and `compact`).
/// `None` when every row is kept, so the blob can be copied as it is.
pub fn filter_table(entry: &TableEntry, blob: Vec<u8>, max_rows: u64, keep: &HashSet<&str>) -> Result<Option<NewTable>> {
    let t = StoredTable::parse(blob, max_rows)?;
    let keys = t.decode(0)?;
    let rows: Vec<u32> = (0..t.rows).filter(|&r| matches!(keys.cell(r), Cell::Text(a) if keep.contains(a))).map(|r| r as u32).collect();
    if rows.len() == t.rows {
        return Ok(None);
    }
    let cols: Vec<Column> = t.decode_all()?.iter().map(|c| c.take(&rows)).collect();
    let mut nt = encode_table(&entry.name, &t.names(), &cols, &entry.source)?;
    nt.entry.added = entry.added.clone();
    Ok(Some(nt))
}

// ---------------------------------------------------------------------------------------------
// reading TSV and CSV files

/// One column as read: its cells end to end (4 GB of text at most).
#[derive(Default)]
struct RawColumn {
    data: String,
    ends: Vec<u32>,
}

impl RawColumn {
    fn push(&mut self, s: &str) {
        self.data.push_str(s);
        self.ends.push(u32::try_from(self.data.len()).unwrap_or(u32::MAX));
    }
    fn check(&self, name: &str) -> Result<()> {
        if self.data.len() >= u32::MAX as usize {
            bail!("column {name} holds more than 4 GB of text");
        }
        Ok(())
    }
    fn get(&self, i: usize) -> &str {
        let start = if i == 0 { 0 } else { self.ends[i - 1] as usize };
        &self.data[start..self.ends[i] as usize]
    }
}

/// Tables as read from files, every value still text. Several files are stacked by column
/// name; a column a file lacks is missing for its rows.
#[derive(Default)]
pub struct RawTable {
    pub names: Vec<String>,
    cols: Vec<RawColumn>,
    pub rows: usize,
    /// For each row, its file (index into `files`) and line, for messages.
    origin: Vec<(u32, u64)>,
    pub files: Vec<String>,
    /// For each file, the names of its columns: a row has no value, rather than an empty one, in
    /// a column its file lacks (empty: every row has every column).
    file_cols: Vec<HashSet<String>>,
    /// The types columns have in the archive, for a table merged into: a column stored as text
    /// or as real stays that, so `--types` need not be given again. A column without values is
    /// text when no other type was asked for; it is left out.
    stored_types: HashMap<String, ColType>,
    /// Of a merged table: the columns only the archive's has, whose values are all stored ones.
    stored_only: HashSet<String>,
}

/// A decompressor on a thread of its own, read here a block at a time, so inflating and parsing
/// overlap. Dropping it stops the thread.
struct Ahead {
    rx: std::sync::mpsc::Receiver<std::io::Result<Vec<u8>>>,
    buf: Vec<u8>,
    pos: usize,
}

impl Ahead {
    fn new(mut r: impl Read + Send + 'static) -> Result<Ahead> {
        let (tx, rx) = std::sync::mpsc::sync_channel(8);
        std::thread::Builder::new().name("gcompress-inflate".into()).spawn(move || loop {
            let mut b = Vec::with_capacity(1 << 20);
            let item = r.by_ref().take(1 << 20).read_to_end(&mut b).map(|_| b);
            let last = item.as_ref().map_or(true, |b| b.is_empty());
            if tx.send(item).is_err() || last {
                break;
            }
        })?;
        Ok(Ahead { rx, buf: Vec::new(), pos: 0 })
    }
}

impl Read for Ahead {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        let b = self.fill_buf()?;
        let n = b.len().min(out.len());
        out[..n].copy_from_slice(&b[..n]);
        self.consume(n);
        Ok(n)
    }
}

impl BufRead for Ahead {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        if self.pos == self.buf.len() {
            // an empty block is the end; after it, or an error, the channel is closed
            self.buf = match self.rx.recv() {
                Ok(b) => b?,
                Err(_) => Vec::new(),
            };
            self.pos = 0;
        }
        Ok(&self.buf[self.pos..])
    }
    fn consume(&mut self, n: usize) {
        self.pos += n;
    }
}

fn open_text(path: &Path) -> Result<Box<dyn BufRead>> {
    use crate::archive::InputCompression;
    let mut f = std::fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
    // read, not sought: the table may be a pipe
    let mut magic = Vec::with_capacity(6);
    f.by_ref().take(6).read_to_end(&mut magic)?;
    let kind = crate::archive::input_compression(&magic);
    let head = std::io::Cursor::new(magic).chain(f);
    Ok(match kind {
        InputCompression::Gzip => Box::new(Ahead::new(flate2::read::MultiGzDecoder::new(head))?),
        InputCompression::Zstd => Box::new(Ahead::new(zstd::stream::read::Decoder::new(head)?)?),
        InputCompression::Unsupported(what) => bail!("{} is {what}-compressed; gCompress reads plain, gzip and zstd files", path.display()),
        InputCompression::Plain => Box::new(BufReader::with_capacity(1 << 20, head)),
    })
}

/// Is `path` CSV (by its name: `.csv`, `.csv.gz`, `.csv.zst`)? Otherwise it is TSV.
fn is_csv(path: &Path) -> bool {
    let name = path.file_name().map(|n| n.to_string_lossy().to_ascii_lowercase()).unwrap_or_default();
    [".csv", ".csv.gz", ".csv.zst"].iter().any(|e| name.ends_with(e))
}

/// Read one record: a line of TSV, or a CSV record (which may span lines inside quotes).
/// Returns the line it ended on.
fn read_record(r: &mut dyn BufRead, csv: bool, line: &mut u64, buf: &mut Vec<u8>, fields: &mut Vec<String>) -> Result<bool> {
    fields.clear();
    buf.clear();
    if r.read_until(b'\n', buf)? == 0 {
        return Ok(false);
    }
    *line += 1;
    if !csv {
        if buf.last() == Some(&b'\n') {
            buf.pop();
        }
        if buf.last() == Some(&b'\r') {
            buf.pop();
        }
        let s = std::str::from_utf8(buf).map_err(|_| anyhow!("line {line} is not UTF-8"))?;
        fields.extend(s.split('\t').map(str::to_string));
        return Ok(true);
    }
    // CSV (RFC 4180): fields in double quotes may hold commas, quotes (doubled) and line
    // breaks. A quote opens a quoted field only at the start of a field: elsewhere, as in
    // `5" long`, it is part of the value.
    let first = *line;
    loop {
        let text = std::str::from_utf8(buf).map_err(|_| anyhow!("line {line} is not UTF-8"))?;
        let text = text.strip_suffix('\n').map(|t| t.strip_suffix('\r').unwrap_or(t)).unwrap_or(text);
        if split_csv(text, fields) {
            return Ok(true);
        }
        // the field ends in a line with a quote; splitting the record again at every line would
        // take time quadratic in its length
        loop {
            let from = buf.len();
            if r.read_until(b'\n', buf)? == 0 {
                bail!("the record of line {first}: a quoted field is not closed");
            }
            *line += 1;
            if buf[from..].contains(&b'"') {
                break;
            }
        }
    }
}

/// Split one CSV record into `fields`; false if it ends inside a quoted field (the record goes
/// on in the next line).
fn split_csv(s: &str, fields: &mut Vec<String>) -> bool {
    fields.clear();
    let mut cur = String::new();
    let (mut quoted, mut start) = (false, true);
    let mut chars = s.chars().peekable();
    while let Some(c) = chars.next() {
        if quoted {
            match c {
                '"' if chars.peek() == Some(&'"') => {
                    chars.next();
                    cur.push('"');
                }
                '"' => quoted = false,
                c => cur.push(c),
            }
            continue;
        }
        match c {
            ',' => {
                fields.push(std::mem::take(&mut cur));
                start = true;
                continue;
            }
            '"' if start => quoted = true,
            c => cur.push(c),
        }
        start = false;
    }
    fields.push(cur);
    !quoted
}

/// The file of [`RawTable::origin`] for a row of the table merged into.
const STORED: u32 = u32::MAX;

impl RawTable {
    /// Read and stack `paths`: TSV, or CSV by name; plain, gzip or zstd.
    pub fn read(paths: &[PathBuf]) -> Result<RawTable> {
        let mut t = RawTable::default();
        let mut index: HashMap<String, usize> = HashMap::new();
        for (fi, path) in paths.iter().enumerate() {
            let ctx = || format!("reading {}", path.display());
            let mut r = open_text(path).with_context(ctx)?;
            // a byte order mark is not part of the first header, quoted or not
            if r.fill_buf().with_context(ctx)?.starts_with("\u{feff}".as_bytes()) {
                r.consume(3);
            }
            let csv = is_csv(path);
            let (mut line, mut buf, mut fields) = (0u64, Vec::new(), Vec::new());
            if !read_record(&mut *r, csv, &mut line, &mut buf, &mut fields).with_context(ctx)? {
                bail!("{} is empty", path.display());
            }
            let mut map = Vec::with_capacity(fields.len());
            let mut seen = HashSet::new();
            for (k, name) in fields.iter().enumerate() {
                let name = name.trim_start_matches('\u{feff}').trim();
                let name = if name.is_empty() { format!("column_{}", k + 1) } else { name.to_string() };
                if !seen.insert(name.clone()) {
                    bail!("{}: column {name:?} appears twice in the header", path.display());
                }
                let at = *index.entry(name.clone()).or_insert_with(|| {
                    t.names.push(name.clone());
                    let mut c = RawColumn::default();
                    // missing for the rows of earlier files
                    (0..t.rows).for_each(|_| c.push(""));
                    t.cols.push(c);
                    t.cols.len() - 1
                });
                map.push(at);
            }
            let mut filled = vec![false; t.cols.len()];
            t.files.push(path.display().to_string());
            t.file_cols.push(map.iter().map(|&c| t.names[c].clone()).collect());
            if !csv {
                // TSV: cells go straight from the line into their columns
                let in_file: HashSet<usize> = map.iter().copied().collect();
                let absent: Vec<usize> = (0..t.cols.len()).filter(|c| !in_file.contains(c)).collect();
                loop {
                    buf.clear();
                    if r.read_until(b'\n', &mut buf).with_context(ctx)? == 0 {
                        break;
                    }
                    line += 1;
                    while matches!(buf.last(), Some(b'\n' | b'\r')) {
                        buf.pop();
                    }
                    if buf.is_empty() {
                        continue;
                    }
                    let s = std::str::from_utf8(&buf).map_err(|_| anyhow!("{}, line {line}: not UTF-8", path.display()))?;
                    let n = memchr::memchr_iter(b'\t', s.as_bytes()).count() + 1;
                    if n != map.len() {
                        bail!("{}, line {line}: {n} fields, but the header has {}", path.display(), map.len());
                    }
                    for (k, v) in s.split('\t').enumerate() {
                        t.cols[map[k]].push(v);
                    }
                    for &c in &absent {
                        t.cols[c].push("");
                    }
                    t.origin.push((fi as u32, line));
                    t.rows += 1;
                }
                continue;
            }
            while read_record(&mut *r, csv, &mut line, &mut buf, &mut fields).with_context(ctx)? {
                if fields.len() == 1 && fields[0].is_empty() {
                    continue; // blank line
                }
                if fields.len() != map.len() {
                    bail!("{}, line {line}: {} fields, but the header has {}", path.display(), fields.len(), map.len());
                }
                filled.iter_mut().for_each(|f| *f = false);
                for (k, v) in fields.iter().enumerate() {
                    t.cols[map[k]].push(v);
                    filled[map[k]] = true;
                }
                for (c, &f) in t.cols.iter_mut().zip(&filled) {
                    if !f {
                        c.push("");
                    }
                }
                t.origin.push((fi as u32, line));
                t.rows += 1;
            }
        }
        for (c, name) in t.cols.iter_mut().zip(&t.names) {
            c.check(name)?;
            c.data.shrink_to_fit();
            c.ends.shrink_to_fit();
        }
        Ok(t)
    }

    fn origin(&self, row: usize) -> String {
        let (f, l) = self.origin[row];
        match self.files.get(f as usize) {
            Some(name) if self.files.len() > 1 => format!("{name} line {l}"),
            _ if f == STORED => format!("the stored table (row {l})"),
            _ => format!("line {l}"),
        }
    }

    /// Where the value of row `row` in column `name` comes from.
    fn origin_of(&self, row: usize, name: &str) -> String {
        match self.origin[row].0 == STORED || self.stored_only.contains(name) {
            true => format!("the value stored for {}", self.cols[0].get(row)),
            false => self.origin(row),
        }
    }

    /// Make the values in `nulls` missing, in every column but the key. Before a merge, so that
    /// the values already stored are not touched.
    pub fn set_missing(&mut self, nulls: &[String]) {
        if nulls.is_empty() {
            return;
        }
        for c in self.cols.iter_mut().skip(1).filter(|c| c.ends.iter().enumerate().any(|(r, _)| nulls.iter().any(|n| n == c.get(r)))) {
            let mut kept = RawColumn::default();
            for r in 0..c.ends.len() {
                let s = c.get(r);
                kept.push(if nulls.iter().any(|n| n == s) { "" } else { s });
            }
            *c = kept;
        }
    }

    /// A table decoded from an archive, back as text (for `table add --merge`).
    pub fn from_loaded(t: &LoadedTable) -> Result<RawTable> {
        let (names, rows) = (t.names(), t.rows());
        let cols: Vec<(RawColumn, Option<ColType>)> = (0..names.len())
            .into_par_iter()
            .with_max_len(1)
            .map(|i| {
                let c = t.decode_column(i)?;
                let (mut raw, mut s) = (RawColumn::default(), String::new());
                for r in 0..rows {
                    s.clear();
                    c.write_text(r, &mut s);
                    raw.push(&s);
                }
                raw.data.shrink_to_fit();
                let ty = Some(t.column_type(i)).filter(|&ty| !raw.data.is_empty() || ty != ColType::Text);
                Ok((raw, ty))
            })
            .collect::<Result<_>>()?;
        let (cols, types): (Vec<_>, Vec<_>) = cols.into_iter().unzip();
        let stored_types = names.iter().cloned().zip(types).filter_map(|(n, ty)| Some((n, ty?))).collect();
        Ok(RawTable { names, rows, cols, stored_types, stored_only: HashSet::new(), file_cols: Vec::new(), files: vec!["the archive".into()], origin: (0..rows).map(|r| (0, r as u64 + 1)).collect() })
    }

    /// As [`Self::from_loaded`], from columns already decoded.
    pub fn from_columns(names: &[String], cols: &[Column]) -> RawTable {
        let rows = cols.first().map_or(0, |c| c.len());
        let mut t = RawTable { names: names.to_vec(), rows, files: vec!["the archive".into()], origin: (0..rows).map(|r| (0, r as u64 + 1)).collect(), ..Default::default() };
        let mut s = String::new();
        for c in cols {
            let mut raw = RawColumn::default();
            for r in 0..rows {
                s.clear();
                c.write_text(r, &mut s);
                raw.push(&s);
            }
            t.cols.push(raw);
        }
        t
    }

    /// `self` with the rows of `newer` in place of its own for the same key, the rows of
    /// `newer` with a new key added, and the columns of both. Both have the key in column 0.
    pub fn merge(self, newer: RawTable) -> RawTable {
        let replaced: HashSet<&str> = (0..newer.rows).map(|r| newer.cols[0].get(r)).collect();
        let old_row: HashMap<&str, usize> = (0..self.rows).map(|r| (self.cols[0].get(r), r)).collect();
        let mut out = RawTable { files: newer.files.clone(), stored_types: self.stored_types.clone(), ..Default::default() };
        let mut names = newer.names.clone();
        for n in &self.names {
            if !names.contains(n) {
                names.push(n.clone());
            }
        }
        out.names = names;
        out.stored_only = self.names.iter().filter(|n| !newer.names.contains(n)).cloned().collect();
        out.cols = (0..out.names.len()).map(|_| RawColumn::default()).collect();
        let pos = |t: &RawTable| -> Vec<Option<usize>> { out.names.iter().map(|n| t.names.iter().position(|m| m == n)).collect() };
        let (old_pos, new_pos) = (pos(&self), pos(&newer));
        // for each new file, the columns it has: the key, and those of its header
        let given: Vec<Vec<bool>> = newer.file_cols.iter().map(|f| out.names.iter().enumerate().map(|(i, n)| i == 0 || f.contains(n)).collect()).collect();
        for r in (0..self.rows).filter(|&r| !replaced.contains(self.cols[0].get(r))) {
            for (c, p) in out.cols.iter_mut().zip(&old_pos) {
                c.push(p.map_or("", |p| self.cols[p].get(r)));
            }
            out.origin.push((STORED, r as u64 + 1));
        }
        for r in 0..newer.rows {
            // a column the row's file lacks keeps the genome's old value, also when another of
            // the new files has that column
            let old = old_row.get(newer.cols[0].get(r));
            let given = given.get(newer.origin[r].0 as usize);
            for (i, ((c, p), q)) in out.cols.iter_mut().zip(&new_pos).zip(&old_pos).enumerate() {
                c.push(match (p, q, old) {
                    (Some(p), _, _) if given.is_none_or(|g| g[i]) => newer.cols[*p].get(r),
                    (_, Some(q), Some(&o)) => self.cols[*q].get(o),
                    _ => "",
                });
            }
            out.origin.push(newer.origin[r]);
        }
        out.rows = out.origin.len();
        out
    }

    /// Put the key column first, named `accession`, with accessions normalised. `key` names it;
    /// by default it is the column `accession`, else the first column.
    pub fn set_key(&mut self, key: Option<&str>) -> Result<()> {
        let k = match key {
            Some(k) => self.names.iter().position(|n| n == k).ok_or_else(|| anyhow!("no column {k:?} for the key (columns: {})", self.names.join(", ")))?,
            None => self.names.iter().position(|n| n == KEY).unwrap_or(0),
        };
        if self.names.is_empty() {
            bail!("the table has no columns");
        }
        if k != 0 {
            self.names.swap(0, k);
            self.cols.swap(0, k);
        }
        if self.names.iter().skip(1).any(|n| n == KEY) {
            bail!("the table has a column {KEY:?} that is not its key (the key is {:?}); rename it, or use --key {KEY}", self.names[0]);
        }
        self.names[0] = KEY.to_string();
        let mut keys = RawColumn::default();
        for r in 0..self.rows {
            keys.push(normalize_accession(self.cols[0].get(r)));
        }
        self.cols[0] = keys;
        Ok(())
    }
}

/// The error for a merged column whose values are no longer all of the type `ty` that the archive
/// has for it: the first value that is not, and where it comes from.
fn misfit(raw: &RawTable, c: usize, keep: &[usize], cells: &[&str], ty: ColType, null: &dyn Fn(&str) -> bool) -> anyhow::Error {
    let name = &raw.names[c];
    let what = match ty {
        ColType::Boolean(k) => {
            let (t, f) = BOOL_SPELLINGS.get(k as usize).copied().unwrap_or(BOOL_SPELLINGS[0]);
            format!("a boolean written {t} or {f}")
        }
        ColType::Date => "a date (YYYY-MM-DD)".to_string(),
        _ => "a number".to_string(),
    };
    let fits = |s: &str| match ty {
        ColType::Boolean(k) => bool_spelling(s).is_some_and(|(spelling, _)| spelling == k),
        ColType::Date => parse_date(s).is_some(),
        _ => parse_real(s).is_some(),
    };
    let hint = format!("correct the value, or make the column text with --types {name}=text");
    match (0..cells.len()).find(|&i| !null(cells[i]) && !fits(cells[i])) {
        Some(i) => anyhow!("column {name:?}, {}: {:?} is not {what}, as the values the archive has for this column are; {hint}", raw.origin_of(keep[i], name), cells[i]),
        None => anyhow!("column {name:?}: its values are not all {what}, as those the archive has for this column are; {hint}"),
    }
}

/// What happened to the rows of a table being added.
#[derive(Default, Debug)]
pub struct ImportReport {
    pub rows_read: usize,
    pub rows_kept: usize,
    /// Rows whose accession is not in the archive (dropped).
    pub not_in_archive: usize,
    /// The first of them that is in the archive without a leading `RS_` or `GB_`, and how many
    /// are: the file names its genomes another way than the archive does.
    pub prefixed: Option<(String, usize)>,
    /// Rows with no accession (dropped).
    pub no_key: usize,
    /// Columns whose inferred type may surprise, as (column, why).
    pub notes: Vec<(String, String)>,
}

/// Turn `raw` (its key set with [`RawTable::set_key`]) into a table: the rows whose accession
/// `in_archive` accepts, every column typed (by `types`, else inferred), and encoded.
pub fn encode_raw(name: &str, raw: &RawTable, types: &[(String, ColType)], in_archive: &(dyn Fn(&str) -> bool + Sync), source: &str) -> Result<(NewTable, ImportReport)> {
    encode_raw_with(name, raw, types, &[], in_archive, source)
}

/// [`encode_raw`], with `nulls` read as missing values besides [`NULL_SPELLINGS`] and
/// [`NULL_WORDS`].
pub fn encode_raw_with(name: &str, raw: &RawTable, types: &[(String, ColType)], nulls: &[String], in_archive: &(dyn Fn(&str) -> bool + Sync), source: &str) -> Result<(NewTable, ImportReport)> {
    encode_raw_ranked(name, raw, types, nulls, &|a| in_archive(a).then_some(0), source)
}

/// [`encode_raw_with`], with the rows stored in the order of `rank`: an accession's place in
/// the catalogue, `None` for one that is not in the archive. Rows of equal rank keep their
/// input order. In catalogue order a table compresses better (R232's metadata: 22% smaller)
/// and a scan joined to the catalogue reads it in order (review E10).
pub fn encode_raw_ranked(name: &str, raw: &RawTable, types: &[(String, ColType)], nulls: &[String], rank: &(dyn Fn(&str) -> Option<u64> + Sync), source: &str) -> Result<(NewTable, ImportReport)> {
    check_table_name(name)?;
    check_column_names(&raw.names)?;
    let null = |s: &str| is_null(s) || nulls.iter().any(|n| n == s);
    for (c, _) in types {
        if !raw.names.iter().any(|n| n == c) || c == KEY {
            bail!("--types: no column {c:?} to set the type of");
        }
    }
    let mut rep = ImportReport { rows_read: raw.rows, ..Default::default() };
    let mut seen: HashMap<&str, usize> = HashMap::with_capacity(raw.rows);
    let mut keep: Vec<(u64, usize)> = Vec::with_capacity(raw.rows);
    for r in 0..raw.rows {
        let a = raw.cols[0].get(r);
        if a.is_empty() {
            rep.no_key += 1;
            continue;
        }
        if let Some(&first) = seen.get(a) {
            bail!("accession {a} appears twice: {} and {}", raw.origin(first), raw.origin(r));
        }
        seen.insert(a, r);
        if let Some(k) = rank(a) {
            keep.push((k, r));
        } else {
            rep.not_in_archive += 1;
            if crate::catalog::without_source_prefix(a).is_some_and(|bare| rank(bare).is_some()) {
                rep.prefixed.get_or_insert_with(|| (a.to_string(), 0)).1 += 1;
            }
        }
    }
    rep.rows_kept = keep.len();
    if keep.is_empty() {
        let first = (0..raw.rows).map(|r| raw.cols[0].get(r)).find(|a| !a.is_empty());
        match first {
            None => bail!("table {name} has no rows with an accession"),
            Some(a) => {
                let hint = crate::catalog::source_prefix_hint(rep.prefixed.iter().map(|p| p.0.as_str()), &|a| rank(a).is_some());
                bail!("none of the {} accessions of table {name} is a genome of the archive (the first is {a}){hint}", raw.rows - rep.no_key)
            }
        }
    }
    drop(seen);
    keep.sort_by_key(|&(k, _)| k);
    let keep: Vec<usize> = keep.into_iter().map(|(_, r)| r).collect();
    // each column is typed, encoded and compressed in one go, so only a few are held at once
    // each column framed, with a note on its inferred type when that may surprise
    type Framed = ((ColumnInfo, Vec<u8>), Option<String>);
    let parts: Vec<Framed> = encode_pool(|| {
        (0..raw.names.len())
            .into_par_iter()
            .with_max_len(1)
            .map(|c| {
                let cells: Vec<&str> = keep.iter().map(|&r| raw.cols[c].get(r)).collect();
                let (ty, note) = match types.iter().find(|(n, _)| *n == raw.names[c]) {
                    _ if c == 0 => (ColType::Text, None),
                    Some(t) => (t.1, None),
                    None => {
                        let inferred = infer_noted(&cells, &null);
                        match raw.stored_types.get(&raw.names[c]) {
                            // text that now looks like numbers: 1.10 would become 1.1
                            Some(ColType::Text) => (ColType::Text, None),
                            Some(&ty) if cells.iter().all(|s| null(s)) => (ty, None),
                            Some(ColType::Integer) if inferred.0 == ColType::Integer => inferred,
                            // numbers stay numbers, whatever the spelling of the new ones
                            Some(ColType::Integer | ColType::Real) if cells.iter().all(|s| null(s) || parse_real(s).is_some()) => {
                                let note = match cells.iter().find(|s| !null(s) && !exact_as_real(s)) {
                                    Some(s) => Some(format!("the archive has this column as numbers, so those with more digits than a number column keeps, such as {s:?}, are rounded; --types COLUMN=text keeps them as written")),
                                    None => respelt(&cells, &null),
                                };
                                (ColType::Real, note)
                            }
                            // and no stored type is given up for text unasked: filters on the
                            // column would stop finding anything
                            Some(&ty) if inferred.0 == ColType::Text => return Err(misfit(raw, c, &keep, &cells, ty, &null)),
                            _ => inferred,
                        }
                    }
                };
                let col = parse_column(&raw.names[c], ty, &cells, &|i| raw.origin_of(keep[i], &raw.names[c]), &null)?;
                drop(cells);
                Ok((frame(&raw.names[c], &col)?, note))
            })
            .collect::<Result<_>>()
    })??;
    let (parts, notes): (Vec<_>, Vec<_>) = parts.into_iter().unzip();
    rep.notes = raw.names.iter().zip(notes).filter_map(|(n, note)| Some((n.clone(), note?))).collect();
    Ok((assemble(name, keep.len(), parts, source)?, rep))
}

// ---------------------------------------------------------------------------------------------
// tables loaded from an archive, and the genome view

/// A table of an archive: its blob read and checked, its key matched to genomes, its other
/// columns decoded the first time they are asked for.
pub struct LoadedTable {
    pub entry: TableEntry,
    stored: StoredTable,
    cols: Vec<OnceLock<std::result::Result<Column, String>>>,
    /// The row of each genome of the catalogue, `u32::MAX` where it has none.
    pub genome_row: Vec<u32>,
    /// The rows of genomes in the catalogue, in order: a genome that an append removed keeps
    /// its row in the stored table, hidden until it is restored.
    live: Vec<u32>,
}

impl LoadedTable {
    pub fn load(ar: &Archive, entry: &TableEntry) -> Result<LoadedTable> {
        let stored = ar.open_table(entry).with_context(|| format!("table {}", entry.name))?;
        if !stored.matches(entry) {
            bail!("table {}: the blob does not match the catalogue", entry.name);
        }
        let keys = stored.decode(0).with_context(|| format!("table {}", entry.name))?;
        // rows are stored in catalogue order (review E10): walk both together, and fall back to a
        // hash map when a key is not where that order puts it (tables of earlier builds)
        let in_order = || -> Option<Vec<u32>> {
            let mut out = vec![u32::MAX; ar.catalog.genomes.len()];
            let mut r = 0;
            for (g, o) in ar.catalog.genomes.iter().zip(&mut out) {
                if r < stored.rows && matches!(keys.cell(r), Cell::Text(a) if a == g.accession) {
                    *o = r as u32;
                    r += 1;
                }
            }
            (r == stored.rows).then_some(out)
        };
        if let Some(genome_row) = in_order() {
            let live = (0..stored.rows as u32).collect();
            let cols = (0..stored.n_columns()).map(|i| if i == 0 { OnceLock::from(Ok(keys.clone())) } else { OnceLock::new() }).collect();
            return Ok(LoadedTable { entry: entry.clone(), stored, cols, genome_row, live });
        }
        // keys are unique and normalised when the table is added; any other key matches no genome
        let row_of: HashMap<&str, u32, FastHash> = {
            let mut m = HashMap::with_capacity_and_hasher(stored.rows, FastHash);
            for r in 0..stored.rows {
                if let Cell::Text(a) = keys.cell(r) {
                    m.insert(a, r as u32);
                }
            }
            m
        };
        let genome_row: Vec<u32> = ar.catalog.genomes.par_iter().with_min_len(1 << 14).map(|g| row_of.get(g.accession.as_str()).copied().unwrap_or(u32::MAX)).collect();
        drop(row_of);
        let mut live: Vec<u32> = genome_row.iter().copied().filter(|&r| r != u32::MAX).collect();
        live.par_sort_unstable();
        let cols = (0..stored.n_columns()).map(|i| if i == 0 { OnceLock::from(Ok(keys.clone())) } else { OnceLock::new() }).collect();
        Ok(LoadedTable { entry: entry.clone(), stored, cols, genome_row, live })
    }

    /// Rows stored, those of removed genomes included.
    pub fn rows(&self) -> usize {
        self.stored.rows
    }
    /// The rows of the genomes in the catalogue, in order: what queries and exports see.
    pub fn live_rows(&self) -> &[u32] {
        &self.live
    }
    pub fn n_columns(&self) -> usize {
        self.stored.n_columns()
    }
    /// The name of column `i`. Panics if there is no such column (see [`Self::n_columns`]).
    pub fn column_name(&self, i: usize) -> &str {
        self.stored.name(i)
    }
    pub fn column_type(&self, i: usize) -> ColType {
        self.stored.ty(i)
    }
    pub fn names(&self) -> Vec<String> {
        self.stored.names()
    }
    pub fn position(&self, name: &str) -> Option<usize> {
        (0..self.n_columns()).find(|&i| self.column_name(i) == name)
    }

    /// Column `i`, decoded on first use.
    pub fn column(&self, i: usize) -> Result<&Column> {
        let cell = self.cols.get(i).with_context(|| format!("table {} has no column {i}: it has {}", self.entry.name, self.cols.len()))?;
        cell.get_or_init(|| self.stored.decode(i).map_err(|e| format!("table {}: {e:#}", self.entry.name))).as_ref().map_err(|e| anyhow!("{e}"))
    }

    /// Column `i`, decoded for this call only: for work that needs each column once and must not
    /// hold the whole table.
    pub fn decode_column(&self, i: usize) -> Result<Column> {
        self.stored.decode(i).with_context(|| format!("table {}", self.entry.name))
    }

    /// Decode the columns `idx` in parallel (they are otherwise decoded one at a time, as
    /// they are first asked for).
    pub fn preload(&self, idx: &[usize]) -> Result<()> {
        idx.par_iter().try_for_each(|&i| self.column(i).map(|_| ()))
    }
}

/// A column of the catalogue, as `list --columns` and SQL name it.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum CatColumn {
    Accession,
    Pack,
    Index,
    FastaBytes,
    Contigs,
    Bases,
    Md5,
    Verbatim,
    /// A representative genome; missing when the archive does not say.
    Representative,
    Taxonomy,
    /// One rank of the taxonomy, by its prefix letter.
    Rank(char),
    /// One rank of the taxonomy, by its place in the lineage (from 0), in an archive that names
    /// its ranks.
    Level(u8),
    /// The number of genes of a genome in a gene set (by its index); missing without genes.
    Genes(usize),
}

/// The columns every archive has under the same name.
pub const FIXED_COLUMNS: [(&str, CatColumn); 9] = [
    ("accession", CatColumn::Accession),
    ("pack", CatColumn::Pack),
    ("index", CatColumn::Index),
    ("fasta_bytes", CatColumn::FastaBytes),
    ("contigs", CatColumn::Contigs),
    ("bases", CatColumn::Bases),
    ("md5", CatColumn::Md5),
    ("verbatim", CatColumn::Verbatim),
    ("taxonomy", CatColumn::Taxonomy),
];

/// The columns for the ranks of an archive that does not name them: those of a lineage written
/// `d__...;p__...;...;s__...`, by the prefix of each name.
pub const PREFIX_RANKS: [(&str, char); 7] = [("domain", 'd'), ("phylum", 'p'), ("class", 'c'), ("order", 'o'), ("family", 'f'), ("genus", 'g'), ("species", 's')];

/// The metadata key (`--meta`) under which an archive names the ranks of its lineages, in
/// order and separated by commas, and the one for the name of the column that says which
/// genomes are representatives.
pub const META_RANKS: &str = "ranks";
pub const META_REPRESENTATIVE: &str = "representative_column";
/// The name of that column unless the archive gives another.
pub const REPRESENTATIVE: &str = "representative";
/// The most ranks an archive may name.
pub const MAX_RANKS: usize = 64;

/// How an archive names the catalogue columns that are its own to name.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ViewNames {
    /// The ranks of a lineage, first to last: column `ranks[i]` is the `i`th name of the
    /// taxonomy. `None`: the columns of [`PREFIX_RANKS`].
    pub ranks: Option<Vec<String>>,
    pub representative: String,
}

impl Default for ViewNames {
    fn default() -> Self {
        ViewNames { ranks: None, representative: REPRESENTATIVE.to_string() }
    }
}

impl ViewNames {
    /// From an archive's metadata, checked: names that SQL takes unquoted, no two the same and
    /// none that of a column every archive has.
    pub fn from_meta(meta: &[(String, String)]) -> Result<ViewNames> {
        let get = |key: &str| meta.iter().rev().find(|(k, _)| k == key).map(|(_, v)| v.trim()).filter(|v| !v.is_empty());
        let mut names = ViewNames::default();
        let name_ok = |n: &str| n.chars().next().is_some_and(|c| c.is_ascii_alphabetic() || c == '_') && n.chars().all(|c| c.is_ascii_alphanumeric() || c == '_');
        if let Some(r) = get(META_REPRESENTATIVE) {
            if !name_ok(r) {
                bail!("{r:?} cannot name the column of representatives: letters, digits and _, not starting with a digit");
            }
            names.representative = r.to_string();
        }
        if let Some(list) = get(META_RANKS) {
            let ranks: Vec<String> = list.split(',').map(|r| r.trim().to_string()).collect();
            if ranks.len() > MAX_RANKS {
                bail!("{} ranks, more than {MAX_RANKS}", ranks.len());
            }
            if let Some(bad) = ranks.iter().find(|r| !name_ok(r)) {
                bail!("{bad:?} cannot name a rank: letters, digits and _, not starting with a digit (ranks are given as NAME,NAME,...)");
            }
            names.ranks = Some(ranks);
        }
        let mut seen: std::collections::HashSet<String> = FIXED_COLUMNS.iter().map(|c| c.0.to_string()).chain(["genes".to_string()]).collect();
        for n in std::iter::once(&names.representative).chain(names.ranks.iter().flatten()) {
            // `genes_SET` counts the genes of a set
            if !seen.insert(n.to_lowercase()) || n.to_lowercase().starts_with("genes_") {
                bail!("{n:?} is the name of another column of the genomes: the ranks and the column of representatives need names of their own");
            }
        }
        Ok(names)
    }

    /// Of an archive; names that cannot be used (written by hand with `--meta` by a build that
    /// did not check them) count as not given.
    pub fn of(cat: &crate::catalog::Catalog) -> ViewNames {
        ViewNames::from_meta(&cat.meta).unwrap_or_default()
    }

    /// The catalogue's columns under these names, in the order `SELECT *` gives them.
    pub fn columns(&self) -> Vec<(String, CatColumn)> {
        let mut out: Vec<(String, CatColumn)> = FIXED_COLUMNS[..8].iter().map(|(n, c)| (n.to_string(), *c)).collect();
        out.push((self.representative.clone(), CatColumn::Representative));
        out.push((FIXED_COLUMNS[8].0.to_string(), FIXED_COLUMNS[8].1));
        match &self.ranks {
            Some(ranks) => out.extend(ranks.iter().enumerate().map(|(i, r)| (r.clone(), CatColumn::Level(i as u8)))),
            None => out.extend(PREFIX_RANKS.iter().map(|(n, r)| (n.to_string(), CatColumn::Rank(*r)))),
        }
        out
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ViewColumn {
    Catalog(CatColumn),
    /// Table, column.
    Table(usize, usize),
}

/// The catalogue joined with every table of an archive: one row per genome, with the
/// catalogue's columns and every column of every table (missing where a genome has no row).
/// A table column is named as in its table, or `TABLE_COLUMN` where that name is taken by a
/// catalogue column or another table. This is what SQL calls `genomes`, and what
/// `list --columns` reads.
pub struct GenomeView {
    pub archive: Arc<Archive>,
    pub tables: Vec<LoadedTable>,
    pub columns: Vec<(String, ViewColumn)>,
    /// Genes per genome of each gene set, by (pack, index), worked out when first asked for.
    #[allow(clippy::type_complexity)]
    gene_counts: Vec<std::sync::OnceLock<HashMap<(u32, u32), u32>>>,
    /// Per rank column (in the order of [`PREFIX_RANKS`], or of the ranks the archive names) and
    /// taxon, where the rank's name is in the taxonomy string: a scan over a rank would
    /// otherwise split the string for every genome.
    ranks: Vec<OnceLock<Vec<(u32, u32)>>>,
    has_representatives: OnceLock<bool>,
}

/// The most columns SQLite holds in a table (`SQLITE_MAX_COLUMN`): a stored table and the
/// `genomes` view must keep within it.
pub const MAX_SQL_COLUMNS: usize = 2000;

/// Check that SQL can hold a table's columns and tell their names apart, which it does without
/// regard to case.
pub fn check_column_names(names: &[String]) -> Result<()> {
    if names.len() > MAX_SQL_COLUMNS {
        bail!("{} columns, more than the {MAX_SQL_COLUMNS} SQL holds in a table", names.len());
    }
    let mut seen: HashMap<String, &str> = HashMap::with_capacity(names.len());
    for n in names {
        if n.contains('\0') {
            bail!("column name {n:?} holds a NUL character");
        }
        if let Some(prev) = seen.insert(n.to_lowercase(), n) {
            bail!("columns {prev:?} and {n:?} differ only in case, which SQL does not tell apart; rename one");
        }
    }
    Ok(())
}

/// Check that the `genomes` view over `tables` and `gene_sets` stays within the columns SQLite
/// holds.
pub fn check_view_width(tables: &[TableEntry], gene_sets: &[crate::genes::GeneSet], names: &ViewNames) -> Result<()> {
    let n = view_columns(tables, gene_sets, names).len();
    if n > MAX_SQL_COLUMNS {
        bail!("the genomes view of SQL would have {n} columns, more than the {MAX_SQL_COLUMNS} SQLite holds; leave out columns, or drop a table");
    }
    Ok(())
}

/// The columns of the genome view over `tables`, by name: the catalogue's, the gene counts of
/// the gene sets (`genes`, or `genes_SET` when there are several), then every table's but its
/// key, as `TABLE_COLUMN` where a name is taken, with `_2`, `_3`, ... after a name that is still
/// taken. No two names are equal ignoring case.
pub fn view_columns(tables: &[TableEntry], gene_sets: &[crate::genes::GeneSet], names: &ViewNames) -> Vec<(String, ViewColumn)> {
    let mut columns: Vec<(String, ViewColumn)> = names.columns().into_iter().map(|(n, c)| (n, ViewColumn::Catalog(c))).collect();
    for (i, s) in gene_sets.iter().enumerate() {
        let name = if gene_sets.len() == 1 { "genes".to_string() } else { format!("genes_{}", s.name) };
        columns.push((name, ViewColumn::Catalog(CatColumn::Genes(i))));
    }
    let n_catalog = columns.len();
    let mut count: HashMap<String, usize> = HashMap::new();
    for t in tables {
        for c in t.columns.iter().skip(1) {
            *count.entry(c.name.to_lowercase()).or_default() += 1;
        }
    }
    let mut taken: std::collections::HashSet<String> = columns.iter().map(|c| c.0.to_lowercase()).collect();
    for (ti, t) in tables.iter().enumerate() {
        for (i, c) in t.columns.iter().enumerate().skip(1) {
            let n = &c.name;
            // SQL names are not case-sensitive
            let clash = count[&n.to_lowercase()] > 1 || columns[..n_catalog].iter().any(|c| c.0.eq_ignore_ascii_case(n));
            let mut name = if clash { format!("{}_{n}", t.name) } else { n.clone() };
            if taken.contains(&name.to_lowercase()) {
                let k = (2..).find(|k| !taken.contains(&format!("{name}_{k}").to_lowercase())).unwrap_or(2);
                name = format!("{name}_{k}");
            }
            taken.insert(name.to_lowercase());
            columns.push((name, ViewColumn::Table(ti, i)));
        }
    }
    columns
}

/// A column of a table that the genome view shows under another name than its own.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Renamed {
    pub table: String,
    pub column: String,
    /// Its name in the view.
    pub shown: String,
    /// Its own name is that of a column of the catalogue there, and else of another table's.
    pub by_catalog: bool,
}

/// The columns of `tables` that [`view_columns`] gives another name than their own.
pub fn renamed_columns(tables: &[TableEntry], gene_sets: &[crate::genes::GeneSet], names: &ViewNames) -> Vec<Renamed> {
    let columns = view_columns(tables, gene_sets, names);
    let of_catalog = |n: &str| columns.iter().any(|(c, v)| matches!(v, ViewColumn::Catalog(_)) && c.eq_ignore_ascii_case(n));
    let mut out = Vec::new();
    for (shown, col) in &columns {
        if let ViewColumn::Table(t, i) = *col {
            let column = &tables[t].columns[i].name;
            if column != shown {
                out.push(Renamed { table: tables[t].name.clone(), column: column.clone(), shown: shown.clone(), by_catalog: of_catalog(column) });
            }
        }
    }
    out
}

impl GenomeView {
    /// Load every table of `archive` (only their keys are decoded).
    pub fn new(archive: Arc<Archive>) -> Result<GenomeView> {
        let tables: Vec<LoadedTable> = archive.catalog.tables.par_iter().map(|e| LoadedTable::load(&archive, e)).collect::<Result<_>>()?;
        let columns = view_columns(&archive.catalog.tables, &archive.catalog.gene_sets, &ViewNames::of(&archive.catalog));
        let gene_counts = archive.catalog.gene_sets.iter().map(|_| Default::default()).collect();
        Ok(GenomeView { archive, tables, columns, gene_counts, ranks: rank_caches(), has_representatives: Default::default() })
    }

    /// The catalogue's columns only; no table is read.
    pub fn catalog_only(archive: Arc<Archive>) -> GenomeView {
        let columns = view_columns(&[], &[], &ViewNames::of(&archive.catalog));
        GenomeView { archive, tables: Vec::new(), columns, gene_counts: Vec::new(), ranks: rank_caches(), has_representatives: Default::default() }
    }

    /// The value of column `col` for genome `id` as text, as `list` writes it (nothing when
    /// it is missing).
    pub fn write_text(&self, id: u32, col: ViewColumn, out: &mut String) -> Result<()> {
        match col {
            ViewColumn::Table(t, i) => {
                let t = &self.tables[t];
                let row = t.genome_row[id as usize];
                if row != u32::MAX {
                    t.column(i)?.write_text(row as usize, out);
                }
            }
            ViewColumn::Catalog(_) => match self.cell(id, col)? {
                Cell::Int(v) => out.push_str(&v.to_string()),
                Cell::Text(s) => out.push_str(s),
                Cell::Owned(s) => out.push_str(&s),
                Cell::Bool(b) => out.push_str(if b { "yes" } else { "no" }),
                _ => {}
            },
        }
        Ok(())
    }

    pub fn find(&self, name: &str) -> Option<ViewColumn> {
        self.columns.iter().find(|c| c.0 == name).or_else(|| self.columns.iter().find(|c| c.0.eq_ignore_ascii_case(name))).map(|c| c.1)
    }

    /// The names closest to `name`, for "did you mean" in error messages.
    pub fn closest(&self, name: &str) -> Vec<String> {
        // the column of representatives under the name it had before it could be named
        if name.eq_ignore_ascii_case("species_representative") {
            return self.columns.iter().filter(|c| c.1 == ViewColumn::Catalog(CatColumn::Representative)).map(|c| c.0.clone()).collect();
        }
        // a table's column of that very name, which has another one here
        let own: Vec<String> = self.columns.iter().filter(|(_, c)| matches!(*c, ViewColumn::Table(t, i) if self.tables[t].column_name(i).eq_ignore_ascii_case(name))).map(|c| c.0.clone()).collect();
        if !own.is_empty() {
            return own;
        }
        closest(name, self.columns.iter().map(|c| c.0.as_str()))
    }

    /// The value of column `col` for genome `id`.
    pub fn cell(&self, id: u32, col: ViewColumn) -> Result<Cell<'_>> {
        let cat = &self.archive.catalog;
        let g = &cat.genomes[id as usize];
        Ok(match col {
            ViewColumn::Catalog(c) => match c {
                CatColumn::Accession => Cell::Text(&g.accession),
                CatColumn::Pack => Cell::Int(i64::from(g.pack)),
                CatColumn::Index => Cell::Int(i64::from(g.index)),
                CatColumn::FastaBytes => Cell::Int(g.raw_size as i64),
                CatColumn::Contigs => Cell::Int(i64::from(g.n_records)),
                CatColumn::Bases => Cell::Int(g.seq_len as i64),
                CatColumn::Md5 => Cell::Owned(crate::md5mb::hex(&g.md5)),
                CatColumn::Verbatim => Cell::Bool(g.raw_mode),
                CatColumn::Representative => match *self.has_representatives.get_or_init(|| cat.has_representatives()) {
                    true => Cell::Bool(g.representative),
                    false => Cell::Null,
                },
                CatColumn::Taxonomy => Cell::Text(&cat.taxa[g.taxon as usize]),
                // the name without its "g__" prefix; empty when the taxonomy lacks the rank
                CatColumn::Rank(r) => {
                    let k = PREFIX_RANKS.iter().position(|x| x.1 == r).unwrap_or(0);
                    self.rank_cell(g.taxon, k, &|t| rank_of(t, r))
                }
                CatColumn::Level(i) => self.rank_cell(g.taxon, i as usize, &|t| level_of(t, i as usize)),
                CatColumn::Genes(s) => {
                    let counts = self.gene_counts[s].get_or_init(|| cat.gene_sets[s].locate().into_iter().map(|(k, v)| (k, v.2)).collect());
                    match counts.get(&(g.pack, g.index)) {
                        Some(&n) => Cell::Int(i64::from(n)),
                        None => Cell::Null,
                    }
                }
            },
            ViewColumn::Table(t, i) => {
                let t = &self.tables[t];
                match t.genome_row[id as usize] {
                    u32::MAX => Cell::Null,
                    row => t.column(i)?.cell(row as usize),
                }
            }
        })
    }

    /// The name of taxon `taxon` in rank column `k`, which `name` finds in a taxonomy string.
    fn rank_cell(&self, taxon: u32, k: usize, name: &dyn Fn(&str) -> &str) -> Cell<'_> {
        let cat = &self.archive.catalog;
        let text = &cat.taxa[taxon as usize];
        let Some(cache) = self.ranks.get(k) else { return Cell::Text(name(text)) };
        let spans = cache.get_or_init(|| {
            cat.taxa
                .iter()
                .map(|t| {
                    let n = name(t);
                    let at = if n.is_empty() { 0 } else { n.as_ptr() as usize - t.as_ptr() as usize };
                    (at as u32, (at + n.len()) as u32)
                })
                .collect()
        });
        let (a, b) = spans[taxon as usize];
        Cell::Text(&text[a as usize..b as usize])
    }

    /// Decode the table columns among `cols` in parallel, ahead of a scan.
    pub fn preload(&self, cols: &[ViewColumn]) -> Result<()> {
        cols.par_iter().try_for_each(|c| match c {
            ViewColumn::Table(t, i) => self.tables[*t].column(*i).map(|_| ()),
            ViewColumn::Catalog(_) => Ok(()),
        })
    }
}

fn rank_caches() -> Vec<OnceLock<Vec<(u32, u32)>>> {
    (0..MAX_RANKS).map(|_| OnceLock::new()).collect()
}

/// A name of a lineage without the prefix some taxonomies write before it: `Escherichia` for
/// `g__Escherichia`. A prefix is one to three letters before `__`.
pub fn bare_name(name: &str) -> &str {
    match name.split_once("__") {
        Some((p, rest)) if (1..=3).contains(&p.len()) && p.bytes().all(|b| b.is_ascii_alphabetic()) => rest,
        _ => name,
    }
}

/// Which name of a lineage a rank is: what `taxa -r` lists.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum RankPick {
    /// The last name: the taxon the genome is placed in.
    Last,
    /// The name at this place, from 0.
    Level(usize),
    /// The name written with this prefix (`g` for `g__Escherichia`).
    Prefix(String),
}

impl RankPick {
    /// The name of `taxonomy` at this rank, as it is written; `None` if it has none.
    pub fn name<'a>(&self, taxonomy: &'a str) -> Option<&'a str> {
        match self {
            RankPick::Last => taxonomy.rsplit(';').next(),
            RankPick::Level(i) => taxonomy.split(';').nth(*i),
            RankPick::Prefix(p) => taxonomy.split(';').find(|n| n.trim_start().strip_prefix(p.as_str()).is_some_and(|r| r.starts_with("__"))),
        }
        .filter(|n| !n.trim().is_empty())
    }

    /// The rank `asked` for in the archive of `cat`: one of the ranks it names, a prefix its
    /// lineages are written with (or domain to species for d to s), or a place in the lineage
    /// counted from 1. `None` asks for the last name of each lineage.
    pub fn of(cat: &crate::catalog::Catalog, asked: Option<&str>) -> Result<RankPick> {
        let Some(asked) = asked.map(str::trim).filter(|a| !a.is_empty()) else { return Ok(RankPick::Last) };
        let names = ViewNames::of(cat);
        if let Some(i) = names.ranks.iter().flatten().position(|r| r.eq_ignore_ascii_case(asked)) {
            return Ok(RankPick::Level(i));
        }
        let depth = cat.taxa.iter().filter(|t| !t.is_empty()).map(|t| t.split(';').count()).max().unwrap_or(0);
        if let Ok(n) = asked.parse::<usize>() {
            if (1..=depth).contains(&n) {
                return Ok(RankPick::Level(n - 1));
            }
        }
        let mut prefixes: std::collections::BTreeSet<&str> = std::collections::BTreeSet::new();
        for n in cat.taxa.iter().flat_map(|t| t.split(';')).map(str::trim) {
            let bare = bare_name(n);
            if bare.len() < n.len() {
                prefixes.insert(&n[..n.len() - bare.len() - 2]);
            }
        }
        let short = asked.trim_end_matches('_');
        let wanted = PREFIX_RANKS.iter().find(|(n, _)| n.eq_ignore_ascii_case(short)).map_or(short.to_string(), |(_, c)| c.to_string());
        if let Some(p) = prefixes.iter().find(|p| **p == wanted).or_else(|| prefixes.iter().find(|p| p.eq_ignore_ascii_case(&wanted))) {
            return Ok(RankPick::Prefix(p.to_string()));
        }
        let mut have = Vec::new();
        if let Some(r) = &names.ranks {
            have.push(r.join(", "));
        }
        if !prefixes.is_empty() {
            have.push(format!("the prefixes {}", prefixes.iter().copied().collect::<Vec<_>>().join(", ")));
        }
        match depth {
            0 => {}
            1 => have.push("1 (the place in the lineage)".to_string()),
            n => have.push(format!("a place in the lineage from 1 to {n}")),
        }
        if have.is_empty() {
            bail!("{asked:?} is not a rank: the genomes of this archive have no taxonomy");
        }
        bail!("{asked:?} is not a rank of this archive: it has {}", have.join("; "))
    }
}

/// The `i`th name (from 0) of a taxonomy string, without spaces around it and without its
/// prefix ("" when the lineage is shorter).
pub fn level_of(taxonomy: &str, i: usize) -> &str {
    if taxonomy.is_empty() {
        return "";
    }
    taxonomy.split(';').nth(i).map_or("", |n| bare_name(n.trim()))
}

/// The name of rank `r` in a taxonomy string, without its prefix ("" when it lacks the rank).
pub fn rank_of(taxonomy: &str, r: char) -> &str {
    taxonomy
        .split(';')
        .find_map(|t| {
            let t = t.trim();
            let mut c = t.chars();
            (c.next() == Some(r) && t[r.len_utf8()..].starts_with("__")).then(|| &t[r.len_utf8() + 2..])
        })
        .unwrap_or("")
}

/// Up to three of `names` closest to `name` by edit distance (ignoring case), if any is close.
pub fn closest<'a>(name: &str, names: impl Iterator<Item = &'a str>) -> Vec<String> {
    let limit = (name.chars().count() / 3).max(2);
    let text = name.to_lowercase();
    let want: Vec<char> = text.chars().collect();
    // kept from one name to the next: GTDB has 200,000 of them
    let (mut lower, mut chars, mut prev, mut cur) = (String::new(), Vec::new(), Vec::new(), Vec::new());
    let mut scored: Vec<(usize, &str)> = Vec::new();
    for n in names {
        lower.clear();
        if n.is_ascii() {
            lower.push_str(n);
            lower.make_ascii_lowercase();
        } else {
            lower.push_str(&n.to_lowercase());
        }
        // a name that contains the word asked for counts as close too
        if name.len() >= 3 && lower.len() >= text.len() && lower.contains(&text) {
            scored.push((usize::from(lower != text), n));
            continue;
        }
        chars.clear();
        chars.extend(lower.chars());
        if let Some(d) = distance_within(&want, &chars, limit, &mut prev, &mut cur) {
            scored.push((d, n));
        }
    }
    scored.sort();
    scored.into_iter().take(3).map(|(_, n)| n.to_string()).collect()
}

/// The edit distance of `a` and `b` if it is at most `limit`. `prev` and `cur` are room for it.
fn distance_within(a: &[char], b: &[char], limit: usize, prev: &mut Vec<usize>, cur: &mut Vec<usize>) -> Option<usize> {
    if a.len().abs_diff(b.len()) > limit {
        return None;
    }
    prev.clear();
    prev.extend(0..=b.len());
    for (i, x) in a.iter().enumerate() {
        cur.clear();
        cur.push(i + 1);
        let mut least = i + 1;
        for (j, y) in b.iter().enumerate() {
            let d = (prev[j + 1] + 1).min(cur[j] + 1).min(prev[j] + usize::from(x != y));
            least = least.min(d);
            cur.push(d);
        }
        // no later row has a smaller value than the least of this one
        if least > limit {
            return None;
        }
        std::mem::swap(prev, cur);
    }
    Some(prev[b.len()]).filter(|&d| d <= limit)
}

/// A summary of a column for `table schema --summary`: missing values, distinct values, and
/// the range (numbers, dates) or the most common values (text, booleans).
pub fn summarise(c: &Column) -> String {
    let n = c.len();
    let present: Vec<usize> = (0..n).filter(|&r| !c.is_null(r)).collect();
    if present.is_empty() {
        return "no values".into();
    }
    match (&c.values, c.ty) {
        (Values::Int(v), ColType::Integer) => {
            let (lo, hi) = present.iter().fold((i64::MAX, i64::MIN), |(lo, hi), &r| (lo.min(v[r]), hi.max(v[r])));
            format!("{lo} to {hi}")
        }
        (Values::Int(v), ColType::Date) => {
            let (lo, hi) = present.iter().fold((i64::MAX, i64::MIN), |(lo, hi), &r| (lo.min(v[r]), hi.max(v[r])));
            format!("{} to {}", format_date(lo), format_date(hi))
        }
        (Values::Real(v), _) => {
            let (lo, hi) = present.iter().fold((f64::MAX, f64::MIN), |(lo, hi), &r| (lo.min(v[r]), hi.max(v[r])));
            let (mut a, mut b) = (String::new(), String::new());
            match c.digits {
                Some(k) => {
                    a = format!("{lo:.*}", k as usize);
                    b = format!("{hi:.*}", k as usize);
                }
                None => {
                    write_real(lo, &mut a);
                    write_real(hi, &mut b);
                }
            }
            format!("{a} to {b}")
        }
        _ => {
            let mut counts: HashMap<String, usize, FastHash> = HashMap::with_hasher(FastHash);
            if let Values::Text(strings, idx) = &c.values {
                // by reference first: most values repeat
                let mut by_ref: HashMap<&str, usize, FastHash> = HashMap::with_hasher(FastHash);
                for &r in &present {
                    *by_ref.entry(strings.get(idx[r] as usize)).or_default() += 1;
                }
                counts.extend(by_ref.into_iter().map(|(k, v)| (k.to_string(), v)));
            } else {
                let mut s = String::new();
                for &r in &present {
                    s.clear();
                    c.write_text(r, &mut s);
                    *counts.entry(s.clone()).or_default() += 1;
                }
            }
            let distinct = counts.len();
            let mut top: Vec<(usize, String)> = counts.into_iter().map(|(k, v)| (v, k)).collect();
            top.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
            let shown: Vec<String> = top
                .iter()
                .take(3)
                .map(|(n, v)| {
                    let v = if v.chars().count() > 40 { format!("{}…", v.chars().take(40).collect::<String>()) } else { v.clone() };
                    format!("{v:?} ({n})")
                })
                .collect();
            let sql = if let ColType::Boolean(k) = c.ty { format!("; in SQL {} is 1 and {} is 0", BOOL_SPELLINGS[k as usize].0, BOOL_SPELLINGS[k as usize].1) } else { String::new() };
            format!("{distinct} distinct; most common {}{sql}", shown.join(", "))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn raw(text: &str, csv: bool) -> RawTable {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join(if csv { "t.csv" } else { "t.tsv" });
        std::fs::write(&p, text).unwrap();
        RawTable::read(&[p]).unwrap()
    }

    fn roundtrip(t: &NewTable) -> (StoredTable, Vec<Column>) {
        let s = StoredTable::parse(t.blob.clone(), 1 << 20).unwrap();
        let cols = s.decode_all().unwrap();
        (s, cols)
    }

    fn texts(c: &Column) -> Vec<String> {
        (0..c.len())
            .map(|r| {
                let mut s = String::new();
                c.write_text(r, &mut s);
                s
            })
            .collect()
    }

    #[test]
    fn inference() {
        assert_eq!(infer(&["1", "-2", "", "none"]), ColType::Integer);
        assert_eq!(infer(&["1", "2.5"]), ColType::Real);
        assert_eq!(infer(&["1e5", "NA"]), ColType::Real);
        assert_eq!(infer(&["007", "1"]), ColType::Text, "leading zeros are not numbers");
        assert_eq!(infer(&["inf"]), ColType::Text);
        assert_eq!(infer(&["99999999999999999999"]), ColType::Text, "a float would change it");
        assert_eq!(infer(&["1234567890123456789", "2.5"]), ColType::Text, "with a real, the integer would lose digits");
        assert_eq!(infer(&["123456789012345678", "2"]), ColType::Integer, "integers keep every digit");
        assert_eq!(infer(&["0.1", "1e-300", "12345.678901234", "-0.0"]), ColType::Real);
        assert_eq!(infer(&["0.30000000000000004"]), ColType::Real, "17 digits that a float keeps");
        let (ty, note) = infer_noted(&["90", "95", "100", "unknown", "97", "98", "99", "91", "92", "93"], &is_null);
        assert_eq!(ty, ColType::Text);
        assert!(note.unwrap().contains("1 of 10 values are not numbers (\"unknown\" (1))"));
        let null = |s: &str| is_null(s) || s == "unknown";
        assert_eq!(infer_noted(&["90", "100", "unknown"], &null), (ColType::Integer, None));
        assert_eq!(infer_noted(&["strain 1", "2", "3"], &is_null), (ColType::Text, None), "mostly text: no note");
        assert_eq!(infer(&["t", "f", "t"]), ColType::Boolean(0));
        assert_eq!(infer(&["True", "False"]), ColType::Boolean(2));
        assert_eq!(infer(&["t", "false"]), ColType::Text, "mixed spellings");
        assert_eq!(infer(&["2020-02-29", "1970-01-01"]), ColType::Date);
        assert_eq!(infer(&["2021-02-29"]), ColType::Text);
        assert_eq!(infer(&["", "none"]), ColType::Text);
        for d in [-700_000, -1, 0, 1, 365, 18_000, 2_932_896] {
            assert_eq!(parse_date(&format_date(d)), Some(d), "{d}");
        }
        assert_eq!(parse_date("1970-01-01"), Some(0));
        assert_eq!(parse_date("2000-03-01"), Some(11_017));
    }

    #[test]
    fn csv_and_tsv() {
        let t = raw("accession,note,n\nGCF_1.1,\"a, \"\"quoted\"\"\nline\",3\r\nGCF_2.1,plain,\n", true);
        assert_eq!(t.names, ["accession", "note", "n"]);
        assert_eq!(t.rows, 2);
        assert_eq!(t.cols[1].get(0), "a, \"quoted\"\nline");
        assert_eq!(t.cols[2].get(1), "");
        let t = raw("x\ty\n1\t\"q\"\n", false);
        assert_eq!(t.cols[1].get(0), "\"q\"", "TSV has no quoting");
        // a quote that does not open a field is part of the value (review B48)
        let t = raw("accession,size,note\nGCF_1.1,5\" long,\"x\"\"y\"\nGCF_2.1,a\"b\"c,\n", true);
        assert_eq!(t.rows, 2);
        assert_eq!(t.cols[1].get(0), "5\" long");
        assert_eq!(t.cols[2].get(0), "x\"y");
        assert_eq!(t.cols[1].get(1), "a\"b\"c");
    }

    #[test]
    fn stacking_merge_and_roundtrip() {
        let dir = tempfile::tempdir().unwrap();
        let (a, b) = (dir.path().join("a.tsv"), dir.path().join("b.tsv.gz"));
        std::fs::write(&a, "accession\tcomp\tflag\tdate\tcountry\nGCF_1.1\t99.5\tt\t2020-01-02\tDenmark\n GCA_2.1 \t50\tf\tnone\tDenmark\n").unwrap();
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        std::io::Write::write_all(&mut gz, b"country\taccession\textra\nSpain\tGCF_3.1\tx\nFrance\tGCF_9.1\ty\n").unwrap();
        std::fs::write(&b, gz.finish().unwrap()).unwrap();
        let mut t = RawTable::read(&[a, b]).unwrap();
        assert_eq!(t.names, ["accession", "comp", "flag", "date", "country", "extra"]);
        t.set_key(None).unwrap();
        let known = |a: &str| a != "GCF_9.1";
        let (nt, rep) = encode_raw("meta", &t, &[], &known, "a.tsv").unwrap();
        assert_eq!((rep.rows_read, rep.rows_kept, rep.not_in_archive), (4, 3, 1));
        let tys: Vec<ColType> = nt.entry.columns.iter().map(|c| c.ty).collect();
        assert_eq!(tys, [ColType::Text, ColType::Real, ColType::Boolean(0), ColType::Date, ColType::Text, ColType::Text]);
        let (s, cols) = roundtrip(&nt);
        assert_eq!(s.rows, 3);
        assert_eq!(texts(&cols[0]), ["GCF_1.1", "GCA_2.1", "GCF_3.1"]);
        assert_eq!(texts(&cols[1]), ["99.5", "50", ""]);
        assert_eq!(texts(&cols[2]), ["t", "f", ""]);
        assert_eq!(texts(&cols[3]), ["2020-01-02", "", ""]);
        assert_eq!(texts(&cols[4]), ["Denmark", "Denmark", "Spain"]);
        assert_eq!(cols[3].cell(0), Cell::Date(18_263));
        assert_eq!(nt.entry.columns[3].nulls, 2);

        // a forced type, and one the values do not fit
        let (nt2, _) = encode_raw("meta", &t, &[("comp".into(), ColType::Text)], &known, "").unwrap();
        assert_eq!(nt2.entry.columns[1].ty, ColType::Text);
        let e = encode_raw("meta", &t, &[("country".into(), ColType::Integer)], &known, "").err().unwrap();
        assert!(format!("{e:#}").contains("\"Denmark\" is not an integer"), "{e:#}");

        // merge: new values replace old ones by key; a column the new file lacks keeps its old values
        let old = RawTable::from_columns(&s.names(), &cols);
        let mut newer = raw("accession\tcomp\tnew\nGCF_3.1\t70\tz\nGCF_4.1\t1\tw\n", false);
        newer.set_key(None).unwrap();
        let m = old.merge(newer);
        let (nt3, _) = encode_raw("meta", &m, &[], &|_| true, "").unwrap();
        let (_, c3) = roundtrip(&nt3);
        assert_eq!(texts(&c3[0]), ["GCF_1.1", "GCA_2.1", "GCF_3.1", "GCF_4.1"]);
        assert_eq!(texts(&c3[1]), ["99.5", "50", "70", "1"]);
        let country = nt3.entry.columns.iter().position(|c| c.name == "country").unwrap();
        assert_eq!(texts(&c3[country]), ["Denmark", "Denmark", "Spain", ""]);

        // filtering
        let keep: HashSet<&str> = ["GCF_1.1", "GCF_3.1"].into_iter().collect();
        let f = filter_table(&nt.entry, nt.blob.clone(), 1 << 20, &keep).unwrap().unwrap();
        let (_, fc) = roundtrip(&f);
        assert_eq!(texts(&fc[4]), ["Denmark", "Spain"]);
        let all: HashSet<&str> = ["GCF_1.1", "GCA_2.1", "GCF_3.1"].into_iter().collect();
        assert!(filter_table(&nt.entry, nt.blob.clone(), 1 << 20, &all).unwrap().is_none());
    }

    /// Merging keeps a column stored as text or as numbers what it is (integers become real
    /// with a number that is none); other values that do not fit are refused, which
    /// `tests/cli.rs` checks. A byte order mark before a space is taken off the first column's name.
    #[test]
    fn merge_keeps_types() {
        let read = |t: &str| {
            let mut t = raw(t, false);
            t.set_key(None).unwrap();
            t
        };
        let first = read("\u{feff} accession\tversion\tlen\tn\tempty\nGCF_1.1\t1.10\t5\t1\t\nGCF_2.1\t2.0\t6\t2\t\n");
        let types = [("version".to_string(), ColType::Text), ("len".to_string(), ColType::Real)];
        let (nt, _) = encode_raw("m", &first, &types, &|_| true, "").unwrap();
        let merge = |new: &str| {
            let (stored, cols) = roundtrip(&nt);
            let mut old = RawTable::from_columns(&stored.names(), &cols);
            old.stored_types = (0..cols.len()).filter(|&i| i != 4).map(|i| (stored.name(i).to_string(), stored.ty(i))).collect();
            let (m, _) = encode_raw("m", &old.merge(read(new)), &[], &|_| true, "").unwrap();
            let (s, c) = roundtrip(&m);
            let ty = |n: &str| s.ty(s.names().iter().position(|x| x == n).unwrap());
            (ty("version"), ty("len"), ty("n"), ty("empty"), texts(&c[1]))
        };
        let (version, len, n, empty, values) = merge("accession\tversion\tlen\tn\tempty\nGCF_3.1\t3.20\t7\t2.5\t8\n");
        assert_eq!((version, len, n, empty), (ColType::Text, ColType::Real, ColType::Real, ColType::Integer));
        assert_eq!(values, ["1.10", "2.0", "3.20"]);
        // a number that a real cannot hold exactly is rounded, as it would have been at first
        assert_eq!(merge("accession\tlen\nGCF_3.1\t1234567890123456789\n").1, ColType::Real);
        assert_eq!(merge("accession\tlen\nGCF_3.1\t1234567890.123456789\n").1, ColType::Real);
        // integers stay integers, and become real with a number that is none
        assert_eq!(merge("accession\tn\nGCF_3.1\t7\n").2, ColType::Integer);
        assert_eq!(merge("accession\tn\nGCF_3.1\t12345678901234567890.5\n").2, ColType::Real);
    }

    #[test]
    fn keys_and_names() {
        let mut t = raw("id\taccession\n1\tx\n", false);
        assert!(t.set_key(Some("id")).is_err(), "another column is named accession");
        let mut t2 = raw("id\tv\nGCF_1.1\t1\n GCF_1.1\t2\n", false);
        t2.set_key(Some("id")).unwrap();
        let e = encode_raw("meta", &t2, &[], &|_| true, "").err().unwrap();
        assert!(format!("{e}").contains("appears twice"), "{e}");
        // an accession with a prefix is another genome: its row is left out, and counted
        let mut t3 = raw("id\tv\nGCF_1.1\t1\nRS_GCF_1.1\t2\nGB_GCF_7.1\t3\n", false);
        t3.set_key(Some("id")).unwrap();
        let (_, rep) = encode_raw("meta", &t3, &[], &|a| a == "GCF_1.1", "").unwrap();
        assert_eq!((rep.rows_kept, rep.not_in_archive, rep.prefixed), (1, 2, Some(("RS_GCF_1.1".to_string(), 1))));
        let e = encode_raw("meta", &raw("accession\tv\nRS_GCF_1.1\t2\n", false), &[], &|a| a == "GCF_1.1", "").err().unwrap();
        assert!(format!("{e}").contains("GCF_1.1 is there"), "{e}");
        let _ = &mut t;
        for bad in ["", "Meta", "1x", "genomes", "a-b", "sqlite_x"] {
            assert!(check_table_name(bad).is_err(), "{bad}");
        }
        check_table_name("gtdb_r232").unwrap();
    }

    #[test]
    fn dictionary_and_large() {
        let mut text = String::from("accession\tsp\tuniq\tx\n");
        for i in 0..5000 {
            text.push_str(&format!("G_{i}\tspecies {}\tu{i}\t{}\n", i % 7, if i % 3 == 0 { "".to_string() } else { format!("{}", i as f64 / 3.0) }));
        }
        let mut t = raw(&text, false);
        t.set_key(None).unwrap();
        let (nt, _) = encode_raw("big", &t, &[], &|_| true, "").unwrap();
        let (_, cols) = roundtrip(&nt);
        assert_eq!(texts(&cols[1])[4999], "species 1");
        assert_eq!(texts(&cols[2])[17], "u17");
        assert_eq!(cols[3].cell(1), Cell::Real(1.0 / 3.0));
        assert!(cols[3].is_null(3));
    }

    /// Review U10: a real column written with a fixed number of decimals keeps them; GTDB's
    /// `na` is a missing value.
    #[test]
    fn reals_keep_their_decimals_and_na_is_missing() {
        let t = raw("accession\tfixed\tmixed\tzero\tsci\tnote\nG1\t0.10\t0.1\t5\t1e3\tna\nG2\t2.50\t0.25\t7\t2.5\tx\nG3\t\t3\t\t0.5\tn/a\nG4\t-3.00\t\t9\t\ty\nG5\tNULL\tnull\tNone\tNONE\tNull\nG6\t1.00\tnone\t1\t2\tnullable\n", false);
        let (nt, _) = encode_raw("t", &t, &[("zero".into(), ColType::Real)], &|_| true, "").unwrap();
        let (_, cols) = roundtrip(&nt);
        let text = |c: &Column| (0..c.len()).map(|r| {
            let mut s = String::new();
            c.write_text(r, &mut s);
            s
        }).collect::<Vec<_>>();
        assert_eq!(cols[1].ty, ColType::Real);
        assert_eq!(text(&cols[1]), ["0.10", "2.50", "", "-3.00", "", "1.00"]);
        assert_eq!(text(&cols[2]), ["0.1", "0.25", "3", "", "", ""]);
        assert_eq!(text(&cols[3]), ["5", "7", "", "9", "", "1"]);
        assert_eq!(text(&cols[4]), ["1000", "2.5", "0.5", "", "", "2"]);
        assert_eq!(cols[1].cell(1), Cell::Real(2.5));
        // none and null in any case are missing; a word that only starts with one is not
        assert_eq!(text(&cols[5]), ["", "x", "", "y", "", "nullable"]);
        assert_eq!(cols[5].null_count(), 3);
        assert_eq!((cols[1].null_count(), cols[2].null_count(), cols[3].null_count()), (2, 3, 2));
        assert!(summarise(&cols[1]).starts_with("-3.00 to 2.50"), "{}", summarise(&cols[1]));
    }

    #[test]
    fn reals_and_planes() {
        // decimals (mode 1), then values that are not (mode 0), with nulls among them
        let decimals = ["54.71225475460901", "-3.5", "0", "1.44e-07", "", "100", "123456.789"];
        let others = ["0.1", "-0.0", "1e300", "5e-324", "", "0.30000000000000004", "-7.25"];
        let ints = ["0", "-1", "9223372036854775807", "-9223372036854775808", "", "255", "256"];
        let mut text = String::from("accession\td\to\ti\n");
        for (r, ((d, o), i)) in decimals.iter().zip(&others).zip(&ints).enumerate() {
            text.push_str(&format!("G{r}\t{d}\t{o}\t{i}\n"));
        }
        let mut t = raw(&text, false);
        t.set_key(None).unwrap();
        let (nt, _) = encode_raw("r", &t, &[], &|_| true, "").unwrap();
        let (_, cols) = roundtrip(&nt);
        for (c, src) in [(1, &decimals), (2, &others)] {
            assert_eq!(cols[c].ty, ColType::Real);
            for (r, v) in src.iter().enumerate() {
                match cols[c].cell(r) {
                    Cell::Null => assert!(v.is_empty()),
                    Cell::Real(x) => assert_eq!(x.to_bits(), v.parse::<f64>().unwrap().to_bits(), "{v}"),
                    other => panic!("{other:?}"),
                }
            }
        }
        assert_eq!(cols[3].ty, ColType::Integer);
        assert_eq!(texts(&cols[3]), ints);
        assert_eq!(decimal_digits(&[1.44e-7, 54.71225475460901]), Some(14));
        assert_eq!(decimal_digits(&[-0.0]), None);
        assert_eq!(decimal_digits(&[0.1, 0.2]), Some(1));
        assert_eq!(decimal_digits(&[1e300]), None);
    }

    #[test]
    fn hostile_blobs() {
        let mut t = raw("accession\tv\tw\nA\t1\tx\nB\t\ty\n", false);
        t.set_key(None).unwrap();
        let (nt, _) = encode_raw("t", &t, &[], &|_| true, "").unwrap();
        // too many rows for the archive
        assert!(StoredTable::parse(nt.blob.clone(), 1).is_err());
        // every single-byte change is caught, by a check or the column checksums
        for i in 0..nt.blob.len() {
            let mut b = nt.blob.clone();
            b[i] ^= 0x5a;
            if let Ok(s) = StoredTable::parse(b, 1 << 20) {
                let all = s.decode_all();
                let same = all.as_ref().is_ok_and(|c| texts(&c[1]) == ["1", ""] && texts(&c[2]) == ["x", "y"] && texts(&c[0]) == ["A", "B"]);
                assert!(all.is_err() || same || s.names() != ["accession", "v", "w"], "byte {i}");
            }
        }
        // cut short anywhere
        for cut in 0..nt.blob.len() {
            assert!(StoredTable::parse(nt.blob[..cut].to_vec(), 1 << 20).and_then(|s| s.decode_all()).is_err(), "cut at {cut}");
        }
    }

    #[test]
    fn rank_and_closest() {
        assert_eq!(rank_of("d__Bacteria;p__P1;g__Esch;s__Esch coli", 'g'), "Esch");
        assert_eq!(rank_of("d__Bacteria", 's'), "");
        // by place, for archives that name their ranks: with or without a prefix
        assert_eq!((level_of("Bacteria; Pseudomonadota;g__Esch", 1), level_of("Bacteria;P;g__Esch", 2), level_of("Bacteria", 1), level_of("", 0)), ("Pseudomonadota", "Esch", "", ""));
        assert_eq!((bare_name("g__Esch"), bare_name("sp__X y"), bare_name("a__b__c"), bare_name("my__name__"), bare_name("long__x"), bare_name("9__x"), bare_name("__x")), ("Esch", "X y", "b__c", "name__", "long__x", "9__x", "__x"));
        // the names an archive gives its ranks and its column of representatives
        let meta = |pairs: &[(&str, &str)]| pairs.iter().map(|(k, v)| (k.to_string(), v.to_string())).collect::<Vec<_>>();
        let n = ViewNames::from_meta(&meta(&[("release", "1"), (META_RANKS, "kingdom, genus,species"), (META_REPRESENTATIVE, "type_strain")])).unwrap();
        assert_eq!((n.ranks.as_deref(), n.representative.as_str()), (Some(&["kingdom".to_string(), "genus".into(), "species".into()][..]), "type_strain"));
        let cols: Vec<String> = n.columns().into_iter().map(|c| c.0).collect();
        assert_eq!(cols, ["accession", "pack", "index", "fasta_bytes", "contigs", "bases", "md5", "verbatim", "type_strain", "taxonomy", "kingdom", "genus", "species"]);
        let usual: Vec<String> = ViewNames::default().columns().into_iter().map(|c| c.0).collect();
        assert_eq!(usual[8..], ["representative", "taxonomy", "domain", "phylum", "class", "order", "family", "genus", "species"]);
        for bad in [[(META_RANKS, "a,,b")], [(META_RANKS, "a b")], [(META_RANKS, "a,A")], [(META_RANKS, "pack")], [(META_RANKS, "genes")], [(META_RANKS, "Genes_prodigal")], [(META_RANKS, "1st")], [(META_RANKS, "representative")], [(META_REPRESENTATIVE, "md5")], [(META_REPRESENTATIVE, "a-b")]] {
            assert!(ViewNames::from_meta(&meta(&bad)).is_err(), "{bad:?}");
        }
        assert!(ViewNames::from_meta(&meta(&[(META_RANKS, "representative"), (META_REPRESENTATIVE, "rep")])).is_ok());
        // which name of a lineage `taxa -r` lists
        let t = "d__Bacteria;p__P1;g__Esch;s__Esch coli";
        assert_eq!((RankPick::Last.name(t), RankPick::Level(1).name(t), RankPick::Level(9).name(t), RankPick::Prefix("g".into()).name(t), RankPick::Prefix("f".into()).name(t), RankPick::Last.name("")), (Some("s__Esch coli"), Some("p__P1"), None, Some("g__Esch"), None, None));
        let names = ["checkm2_completeness", "checkm2_contamination", "genus", "gc_percentage"];
        assert_eq!(closest("checkm2_completenes", names.iter().copied())[0], "checkm2_completeness");
        assert_eq!(closest("completeness", names.iter().copied()), ["checkm2_completeness"]);
        assert!(closest("zzzzzz", names.iter().copied()).is_empty());
        assert_eq!(closest("GÉNUS", ["génus", "genus", "species"].into_iter()), ["génus", "genus"]);
        // against the plain distance, with and without the limit reached
        fn plain(a: &[char], b: &[char]) -> usize {
            match (a, b) {
                ([], x) | (x, []) => x.len(),
                ([x, a1 @ ..], [y, b1 @ ..]) => (plain(a1, b1) + usize::from(x != y)).min(plain(a1, b) + 1).min(plain(a, b1) + 1),
            }
        }
        let words: Vec<Vec<char>> = ["", "a", "ab", "ba", "abcab", "bcaab", "ccccc", "abcabc", "xbcabz"].iter().map(|w| w.chars().collect()).collect();
        let (mut prev, mut cur) = (Vec::new(), Vec::new());
        for a in &words {
            for b in &words {
                for limit in 0..7 {
                    assert_eq!(distance_within(a, b, limit, &mut prev, &mut cur), Some(plain(a, b)).filter(|&d| d <= limit), "{a:?} {b:?} {limit}");
                }
            }
        }
    }
}
