//! Lossless decomposition of a FASTA file into headers, sequence lengths, residues and a
//! compact layout description, plus the inverse rendering.
//!
//! A file is *structured* when it is a series of records `>header\n` followed by sequence
//! lines where every line except the last has the same width W and the last has 1..=W
//! residues, with no empty lines, no `\r`, and nothing before the first `>`. A missing final
//! newline is allowed. Everything else falls back to [`Layout::Raw`] (stored verbatim).
//! Callers must still check `render(parse(x)) == x`; `encode` in `pack.rs` does.

use anyhow::{bail, Result};
use std::collections::HashMap;

#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct StructuredLayout {
    pub n_records: u32,
    /// Default line width for the file.
    pub width: u32,
    /// (record index, width) for records whose width differs from `width`, ascending.
    pub exceptions: Vec<(u32, u32)>,
    pub final_newline: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Layout {
    Structured(StructuredLayout),
    Raw,
}

pub struct Parsed<'a> {
    pub layout: Layout,
    /// Header lines without the leading '>' (never contain '\n').
    pub headers: Vec<&'a [u8]>,
    pub seq_lens: Vec<u64>,
    /// Residues of all records concatenated, newlines removed.
    pub seq: Vec<u8>,
}

pub fn parse(data: &[u8]) -> Parsed<'_> {
    parse_structured(data).unwrap_or(Parsed {
        layout: Layout::Raw,
        headers: Vec::new(),
        seq_lens: Vec::new(),
        seq: Vec::new(),
    })
}

struct Rec {
    first: u64,
    multi: bool,
}

fn parse_structured(data: &[u8]) -> Option<Parsed<'_>> {
    if data.is_empty() || data[0] != b'>' || memchr::memchr(b'\r', data).is_some() {
        return None;
    }
    let final_newline = *data.last().unwrap() == b'\n';
    let body = if final_newline { &data[..data.len() - 1] } else { data };

    let mut headers: Vec<&[u8]> = Vec::new();
    let mut seq_lens = Vec::new();
    let mut recs: Vec<Rec> = Vec::new();
    let mut seq = Vec::with_capacity(data.len());

    let (mut first, mut lines, mut last, mut len) = (0u64, 0u64, 0u64, 0u64);
    let mut start = 0usize;
    for end in memchr::memchr_iter(b'\n', body).chain(std::iter::once(body.len())) {
        let line = &body[start..end];
        start = end + 1;
        if line.first() == Some(&b'>') {
            if !headers.is_empty() {
                seq_lens.push(len);
                recs.push(Rec { first, multi: lines > 1 });
            }
            headers.push(&line[1..]);
            first = 0;
            lines = 0;
            last = 0;
            len = 0;
        } else {
            if line.is_empty() {
                return None;
            }
            let l = line.len() as u64;
            if lines == 0 {
                first = l;
            } else if last != first || l > first {
                // a non-final line was short, or a later line is longer than the first
                return None;
            }
            last = l;
            lines += 1;
            len += l;
            seq.extend_from_slice(line);
        }
    }
    seq_lens.push(len);
    recs.push(Rec { first, multi: lines > 1 });

    // Default width: most common width among multi-line records (ties -> larger width),
    // otherwise the longest single line.
    let mut counts: HashMap<u64, usize> = HashMap::new();
    for r in recs.iter().filter(|r| r.multi) {
        *counts.entry(r.first).or_default() += 1;
    }
    let width = counts
        .iter()
        .max_by_key(|(w, c)| (**c, **w))
        .map(|(w, _)| *w)
        .unwrap_or_else(|| recs.iter().map(|r| r.first).max().unwrap_or(0));
    if width > u32::MAX as u64 || recs.len() > u32::MAX as usize {
        return None;
    }
    let mut exceptions = Vec::new();
    for (i, r) in recs.iter().enumerate() {
        if (r.multi && r.first != width) || (!r.multi && r.first > width) {
            if r.first > u32::MAX as u64 {
                return None;
            }
            exceptions.push((i as u32, r.first as u32));
        }
    }
    Some(Parsed {
        layout: Layout::Structured(StructuredLayout {
            n_records: recs.len() as u32,
            width: width as u32,
            exceptions,
            final_newline,
        }),
        headers,
        seq_lens,
        seq,
    })
}

/// Append the FASTA text described by the parts to `out`.
pub fn render<'h>(
    layout: &StructuredLayout,
    headers: impl Iterator<Item = &'h [u8]>,
    seq_lens: &[u64],
    seq: &[u8],
    out: &mut Vec<u8>,
) -> Result<()> {
    if seq_lens.len() != layout.n_records as usize {
        bail!("record count mismatch");
    }
    let total: u64 = seq_lens.iter().sum();
    if total as usize != seq.len() {
        bail!("sequence length mismatch");
    }
    out.reserve(seq.len() + seq.len() / layout.width.max(1) as usize + 256 * seq_lens.len());
    let mut exc = layout.exceptions.iter().peekable();
    let mut pos = 0usize;
    let mut n = 0usize;
    for (i, h) in headers.enumerate() {
        if i >= seq_lens.len() {
            bail!("too many headers");
        }
        out.push(b'>');
        out.extend_from_slice(h);
        out.push(b'\n');
        let mut w = layout.width as usize;
        if let Some(&&(ri, rw)) = exc.peek() {
            if ri as usize == i {
                w = rw as usize;
                exc.next();
            }
        }
        let len = seq_lens[i] as usize;
        if len > 0 {
            if w == 0 {
                bail!("zero line width for non-empty record");
            }
            for chunk in seq[pos..pos + len].chunks(w) {
                out.extend_from_slice(chunk);
                out.push(b'\n');
            }
        }
        pos += len;
        n += 1;
    }
    if n != seq_lens.len() {
        bail!("too few headers");
    }
    if !layout.final_newline {
        out.pop();
    }
    Ok(())
}

/// Parse and verify that rendering reproduces the input exactly; otherwise return Raw.
pub fn parse_checked(data: &[u8]) -> Parsed<'_> {
    let p = parse(data);
    if let Layout::Structured(ref l) = p.layout {
        let mut out = Vec::with_capacity(data.len());
        let ok = render(l, p.headers.iter().copied(), &p.seq_lens, &p.seq, &mut out).is_ok()
            && out == data;
        if !ok {
            return Parsed { layout: Layout::Raw, headers: Vec::new(), seq_lens: Vec::new(), seq: Vec::new() };
        }
    }
    p
}

/// `data` with `tag` inserted after the `>` of every header line, so that
/// `>contig1 desc` of genome `GCF_1.1` becomes `>GCF_1.1|contig1 desc` for the tag `GCF_1.1|`.
pub fn tag_headers(tag: &[u8], data: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(data.len() + data.len() / 64);
    let mut pos = 0;
    for i in memchr::memchr_iter(b'>', data) {
        if i == 0 || data[i - 1] == b'\n' {
            out.extend_from_slice(&data[pos..=i]);
            out.extend_from_slice(tag);
            pos = i + 1;
        }
    }
    out.extend_from_slice(&data[pos..]);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tags_only_header_lines() {
        assert_eq!(tag_headers(b"G1|", b">a x>y\nAC\nGT\n>b\nAC"), b">G1|a x>y\nAC\nGT\n>G1|b\nAC");
        assert_eq!(tag_headers(b"G1|", b">\n"), b">G1|\n");
        assert_eq!(tag_headers(b"G1|", b""), b"");
        assert_eq!(tag_headers(b"G1|", b"ACGT\n"), b"ACGT\n");
    }

    fn roundtrip(s: &[u8]) -> bool {
        let p = parse(s);
        match &p.layout {
            Layout::Raw => false,
            Layout::Structured(l) => {
                let mut out = Vec::new();
                render(l, p.headers.iter().copied(), &p.seq_lens, &p.seq, &mut out).unwrap();
                assert_eq!(out, s, "render mismatch for {:?}", String::from_utf8_lossy(s));
                true
            }
        }
    }

    #[test]
    fn structured_cases() {
        assert!(roundtrip(b">a desc\nACGT\nAC\n>b\nAAAA\nCCCC\n"));
        assert!(roundtrip(b">a\nACGT\nAC")); // no final newline
        assert!(roundtrip(b">a\n>b\nAC\n")); // header-only record
        assert!(roundtrip(b">\nNNNN\n")); // empty header
        assert!(roundtrip(b">only\n")); // single empty record
        assert!(roundtrip(b">only")); // header only, no newline
        assert!(roundtrip(b">a\nacgtRYKM\nnn\n")); // lowercase / IUPAC preserved
        assert!(roundtrip(b">a\nACGTACGT\n>b\nACGTACGTACGT\n")); // single lines, longer than default
        assert!(roundtrip(b">a\nACG\nACG\nA\n>b\nACGTA\nACGTA\n>c\nACGTA\nAC\n")); // mixed widths
    }

    #[test]
    fn raw_cases() {
        assert!(!roundtrip(b""));
        assert!(!roundtrip(b"ACGT\n")); // no header
        assert!(!roundtrip(b">a\r\nACGT\r\n")); // CRLF
        assert!(!roundtrip(b">a\nACGT\n\n")); // trailing empty line
        assert!(!roundtrip(b">a\nAC\nACGT\n")); // second line longer
        assert!(!roundtrip(b">a\nACGT\nAC\nACGT\n")); // short line in the middle
        assert!(!roundtrip(b"\n>a\nACGT\n")); // leading empty line
    }

    #[test]
    fn widths() {
        let p = parse(b">a\nACG\nACG\nA\n>b\nACGTA\nACGTA\n>c\nACGTA\nAC\n");
        match p.layout {
            Layout::Structured(l) => {
                assert_eq!(l.width, 5);
                assert_eq!(l.exceptions, vec![(0, 3)]);
            }
            _ => panic!(),
        }
        assert_eq!(p.seq_lens, vec![7, 10, 7]);
    }

    #[test]
    fn checked_falls_back() {
        assert_eq!(parse_checked(b">a\r\nAC\n").layout, Layout::Raw);
        assert!(matches!(parse_checked(b">a\nAC\n").layout, Layout::Structured(_)));
    }
}
