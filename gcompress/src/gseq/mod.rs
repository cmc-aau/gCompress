//! `gseq`: the gCompress sequence codec.
//!
//! Residues are split into a 2-bit ACGT symbol stream plus *exceptions* (runs of any other
//! byte, e.g. N or IUPAC codes, removed from the symbol stream) and *case runs* (lowercase
//! acgt). The symbol stream is parsed into literals and matches (forward, reverse-complement,
//! or "rep" matches that continue the previous alignment diagonal, e.g. across a SNP) and
//! entropy-coded with a range coder. Literals use one order-6 frequency table and a hit flag
//! for the base the last match diagonal predicts ([`lit`]).
//!
//! Payload layout:
//! ```text
//! "GSQ5" | n_residues | n_symbols | min_far | min_rep | min_near
//!        | anchor_end | n_blocks | per block: (n_symbols, coded_len) | exc_len | exc (zstd)
//!        | coded bytes of each block
//! ```
//! `"GSQ6"` adds the length and xxh3 of a reference prefix after `n_symbols`. `"GSQ7"` is a stream
//! in pieces ([`encode_pieces`]), which several threads can code and decode ([`pieces`]):
//! ```text
//! "GSQ7" | n_residues | n_symbols | n_reference | xxh3 (if n_reference > 0) | min_far | min_rep
//!        | min_near | n_blocks | per block: (n_symbols, coded_len)
//!        | n_runs | per run: (n_blocks, block its statistics start from + 1, or 0)
//!        | exc_len | exc (zstd) | coded bytes of each block
//! ```
//! `"GSQ3"` and
//! `"GSQ4"` were the same layout with a binary arithmetic coder, a context-mixing literal
//! model and its three sizes after `min_near`; they are no longer read.

pub mod coder;
pub mod lit;
pub mod matcher;
mod pieces;
mod shared;

use crate::varint::{Reader, Writer};
use anyhow::{bail, Context, Result};
use coder::{Bm, Decoder, Encoder, NumCoder};
use lit::LitModel;
use std::sync::Arc;
pub use matcher::{MatchParams, ParseStats};
use coder::BitIo;
use matcher::{Blocks, Diag, Kind, Match, RepCache, Scope, Token, N_REP};

const MAGIC: &[u8; 4] = b"GSQ5";
/// Same as GSQ5 plus a reference prefix (symbols of another stream that matches may use).
const MAGIC_REF: &[u8; 4] = b"GSQ6";
/// Pieces that are coded and decoded side by side, with or without a reference prefix.
const MAGIC_PIECES: &[u8; 4] = b"GSQ7";

const SYM_OF: [u8; 256] = {
    let mut t = [255u8; 256];
    t[b'A' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b'a' as usize] = 0;
    t[b'c' as usize] = 1;
    t[b'g' as usize] = 2;
    t[b't' as usize] = 3;
    t
};

#[derive(Default, Debug, Clone)]
pub struct EncodeStats {
    pub parse: ParseStats,
    pub n_residues: u64,
    pub n_symbols: u64,
    pub exc_bytes: u64,
    pub coder_bytes: u64,
    /// Bits by category (only with `MatchParams::track_cost`).
    pub cost: [f64; 8],
}

pub const COST_NAMES: [&str; 8] = ["lit_run", "literal", "kind", "rep_len", "near", "far_dist", "len", "jump_flag"];

/// How many residues [`plain_symbols`] takes at once.
const PLAIN: usize = 64;

/// The symbols of residues that are all uppercase ACGT, and whether they are (the symbols mean
/// nothing if not). Arithmetic like [`to_ascii`], so that it vectorises.
#[inline]
fn plain_symbols(mut b: [u8; PLAIN]) -> ([u8; PLAIN], bool) {
    let residues = b;
    for x in &mut b {
        let y = (*x >> 1) & 3; // A 0, C 1, T 2, G 3
        *x = y ^ (y >> 1);
    }
    let mut back = b;
    to_ascii(&mut back);
    (b, back == residues)
}

/// Split residues into symbols, exception runs and lowercase runs, in place: on return `buf`
/// holds the 2-bit symbols. Returns the serialised exception and case lists.
fn split_in_place(buf: &mut Vec<u8>) -> Vec<u8> {
    let n = buf.len();
    let mut exc_runs = Writer::new();
    let mut case_runs = Writer::new();
    let (mut n_exc, mut n_case) = (0u64, 0u64);
    let (mut last_exc_end, mut last_case_end) = (0usize, 0usize);
    let mut w = 0usize; // write index (<= read index)
    let mut i = 0usize;
    let mut plain_from = 0usize; // where to look for uppercase ACGT again
    while i < n {
        while i >= plain_from && i + PLAIN <= n {
            let (syms, plain) = plain_symbols(buf[i..i + PLAIN].try_into().unwrap());
            if !plain {
                plain_from = i + PLAIN;
                break;
            }
            buf[w..w + PLAIN].copy_from_slice(&syms);
            w += PLAIN;
            i += PLAIN;
        }
        if i == n {
            break;
        }
        let b = buf[i];
        let s = SYM_OF[b as usize];
        if s == 255 {
            let mut j = i + 1;
            while j < n && buf[j] == b {
                j += 1;
            }
            exc_runs.uvar((i - last_exc_end) as u64);
            exc_runs.uvar((j - i - 1) as u64);
            exc_runs.u8(b);
            n_exc += 1;
            last_exc_end = j;
            i = j;
            continue;
        }
        if b >= b'a' {
            let mut j = i + 1;
            while j < n && buf[j] >= b'a' && SYM_OF[buf[j] as usize] != 255 {
                j += 1;
            }
            case_runs.uvar((i - last_case_end) as u64);
            case_runs.uvar((j - i - 1) as u64);
            n_case += 1;
            last_case_end = j;
            for k in i..j {
                buf[w] = SYM_OF[buf[k] as usize];
                w += 1;
            }
            i = j;
            continue;
        }
        buf[w] = s;
        w += 1;
        i += 1;
    }
    buf.truncate(w);
    buf.shrink_to_fit();
    let mut exc = Writer::new();
    exc.uvar(n_exc);
    exc.fixed(&exc_runs.buf);
    exc.uvar(n_case);
    exc.fixed(&case_runs.buf);
    exc.buf
}

/// Map 2-bit symbols to `ACGT` in place. Arithmetic rather than a table lookup so the loop
/// vectorises (about 5x faster): 65 + 2*b0 + 6*b1 + 11*(b0 & b1) gives 65, 67, 71, 84.
#[inline]
fn to_ascii(buf: &mut [u8]) {
    for x in buf {
        let (b0, b1) = (*x & 1, (*x >> 1) & 1);
        *x = 65 + 2 * b0 + 6 * b1 + 11 * (b0 & b1);
    }
}

/// Expand `buf` (first `n_sym` bytes: symbols; length `n_res`) into residues in place, with the
/// help of other threads if `shared`.
fn join_in_place(buf: &mut [u8], n_sym: usize, exc: &[u8], shared: bool) -> Result<()> {
    let n_res = buf.len();
    let mut r = Reader::new(exc);
    // exception runs as (residue start, length, byte)
    let n_exc = r.count(3)?;
    let mut runs: Vec<(usize, usize, u8)> = Vec::with_capacity(n_exc);
    let mut rpos = 0usize;
    let mut in_exc = 0usize;
    for _ in 0..n_exc {
        let (start, len) = next_run(&mut r, &mut rpos, n_res, "exception run")?;
        runs.push((start, len, r.u8()?));
        in_exc += len;
    }
    if n_sym + in_exc != n_res {
        bail!("residue count mismatch ({} + {} vs {})", n_sym, in_exc, n_res);
    }
    // walk backwards: symbols move right by the exception bases before them
    let mut src = n_sym; // end of unexpanded symbols
    let mut dst = n_res; // end of expanded residues
    let to_ascii = |part: &mut [u8]| if !shared { to_ascii(part) };
    if shared {
        pieces::to_ascii_shared(&mut buf[..n_sym]);
    }
    for &(start, len, b) in runs.iter().rev() {
        let tail = dst - (start + len);
        buf.copy_within(src - tail..src, start + len);
        to_ascii(&mut buf[start + len..start + len + tail]);
        src -= tail;
        buf[start..start + len].fill(b);
        dst = start;
    }
    debug_assert_eq!(src, dst);
    to_ascii(&mut buf[..dst]);
    let n_case = r.count(2)?;
    let mut pos = 0usize;
    for _ in 0..n_case {
        let (start, len) = next_run(&mut r, &mut pos, n_res, "case run")?;
        for x in &mut buf[start..start + len] {
            *x |= 0x20;
        }
    }
    Ok(())
}

/// As [`join_in_place`] for the first `buf.len()` residues only: `buf` starts with their
/// `n_sym` symbols, and `runs` and `case` are the parsed lists of the whole stream.
fn join_prefix(buf: &mut [u8], n_sym: usize, runs: &[(usize, usize, u8)], case: &[(usize, usize)]) {
    let end = buf.len();
    let (mut src, mut dst) = (n_sym, end);
    let n_runs = runs.partition_point(|r| r.0 < end);
    for &(start, len, b) in runs[..n_runs].iter().rev() {
        // the last run may reach beyond the prefix
        let run_end = (start + len).min(end);
        let tail = dst - run_end;
        buf.copy_within(src - tail..src, run_end);
        to_ascii(&mut buf[run_end..run_end + tail]);
        src -= tail;
        buf[start..run_end].fill(b);
        dst = start;
    }
    debug_assert_eq!(src, dst);
    to_ascii(&mut buf[..dst]);
    for &(start, len) in case.iter().take_while(|c| c.0 < end) {
        for x in &mut buf[start..(start + len).min(end)] {
            *x |= 0x20;
        }
    }
}

/// The next run of a delta-coded run list (gap from the end of the previous run, length - 1):
/// `(start, len)` with `*pos <= start` and `start + len <= limit`. Advances `*pos` to its end.
fn next_run(r: &mut Reader, pos: &mut usize, limit: usize, what: &str) -> Result<(usize, usize)> {
    let (gap, len_minus_1) = (r.uvar()?, r.uvar()?);
    let start = (*pos as u64).checked_add(gap);
    let end = start.and_then(|s| s.checked_add(len_minus_1)).and_then(|e| e.checked_add(1));
    match (start, end) {
        (Some(start), Some(end)) if end <= limit as u64 => {
            *pos = end as usize;
            Ok((start as usize, (end - start) as usize))
        }
        _ => bail!("corrupt gseq stream: {what} out of range"),
    }
}

/// Models shared by encoder and decoder; the order of coding calls defines the format.
#[derive(Clone)]
struct Models {
    lits: [NumCoder; 3],
    is_jump: [Bm; 3],
    /// match kind tree: [is_rep], then [rep index bits] or [is_near]
    is_rep: [Bm; 2],
    rep_idx: [[Bm; N_REP]; 2],
    is_near: [Bm; 2],
    near_sign: Bm,
    near: NumCoder,
    rc: [Bm; 2],
    dist: NumCoder,
    len_rep: [NumCoder; 2],
    len_near: NumCoder,
    len_far: NumCoder,
    lit: LitModel,
}

impl Models {
    fn new() -> Self {
        Models {
            lits: [NumCoder::default(), NumCoder::default(), NumCoder::default()],
            is_jump: [Bm::default(); 3],
            is_rep: [Bm::default(); 2],
            rep_idx: [[Bm::default(); N_REP]; 2],
            is_near: [Bm::default(); 2],
            near_sign: Bm::default(),
            near: NumCoder::default(),
            rc: [Bm::default(); 2],
            dist: NumCoder::default(),
            len_rep: [NumCoder::default(), NumCoder::default()],
            len_near: NumCoder::default(),
            len_far: NumCoder::default(),
            lit: LitModel::new(),
        }
    }
}

/// Base aligned with `pos` on the most recent match diagonal (4 if none).
#[inline(always)]
fn predict(sym_at: impl Fn(usize) -> u8, cache: &RepCache, pos: usize) -> u8 {
    if cache.n == 0 {
        return 4;
    }
    let d = cache.diag[0];
    match cache.ref_at(0, pos as u64) {
        Some(r) => {
            let b = sym_at(r as usize);
            if d.rc {
                3 - b
            } else {
                b
            }
        }
        None => 4,
    }
}

/// Context history at `pos`, using only symbols of the current block (from `bs`).
#[inline]
fn hist_at(sym_at: impl Fn(usize) -> u8, bs: usize, pos: usize) -> u64 {
    // the literal model reads the last six symbols only
    let start = pos.saturating_sub(6).max(bs);
    let mut h = 0u64;
    for i in start..pos {
        h = (h << 2) | sym_at(i) as u64;
    }
    h
}


/// Minimum lengths, stored in the stream header.
#[derive(Clone, Copy)]
struct Mins {
    far: u64,
    rep: u64,
    near: u64,
}

/// Code the kind/geometry/length of one match. The encoder passes the true values; the
/// decoder passes dummies and receives the decoded match. `cache` must be identical on both
/// sides; it is not updated here.
#[allow(clippy::too_many_arguments)]
fn code_match<C: BitIo>(c: &mut C, m: &mut Models, cache: &RepCache, pos: u64, prev_match: bool, lctx: usize, mins: Mins, enc: Option<(Match, Kind)>) -> Result<(Match, Kind)> {
    let pm = prev_match as usize;
    let (em, ek) = enc.unwrap_or((Match { rc: false, ref_start: 0, len: 1 }, Kind::Far));
    let set_cat = |c: &mut C, k: usize| c.set_cat(k);
    set_cat(c, 7);
    let jump = m.is_jump[lctx].code(c, (em.len == 0) as u32) == 1;
    // which candidates are valid rep diagonals at this position
    let has_rep = cache.n > 0;
    let kind;
    if has_rep {
        set_cat(c, 2);
        let is_rep = m.is_rep[pm].code(c, matches!(ek, Kind::Rep(_)) as u32);
        if is_rep == 1 {
            // unary rep index
            let ej = if let Kind::Rep(j) = ek { j as usize } else { 0 };
            let mut j = 0usize;
            while j + 1 < cache.n {
                if m.rep_idx[pm][j].code(c, (ej > j) as u32) == 0 {
                    break;
                }
                j += 1;
            }
            kind = Kind::Rep(j as u8);
        } else {
            let en = matches!(ek, Kind::Near(_)) as u32;
            kind = if m.is_near[pm].code(c, en) == 1 {
                let ed = if let Kind::Near(d) = ek { d } else { 1 };
                set_cat(c, 4);
                let neg = m.near_sign.code(c, (ed < 0) as u32);
                // a decoded number can be anything up to 2^64 - 1 in a corrupt stream
                let mag = m.near.code(c, ed.unsigned_abs().wrapping_sub(1)).checked_add(1).filter(|&x| x <= u32::MAX as u64).context("corrupt gseq stream: bad diagonal shift")?;
                Kind::Near(if neg == 1 { -(mag as i64) } else { mag as i64 })
            } else {
                Kind::Far
            };
        }
    } else {
        kind = Kind::Far;
        debug_assert!(enc.is_none() || ek == Kind::Far);
    }
    let out = match kind {
        Kind::Rep(j) => {
            set_cat(c, 3);
            let dg = cache.diag[j as usize];
            let r = cache.ref_at(j as usize, pos).ok_or_else(|| anyhow::anyhow!("corrupt gseq stream: rep before start"))?;
            let len = if jump { 0 } else { match_len(m.len_rep[(j > 0) as usize].code(c, em.len.wrapping_sub(mins.rep)), mins.rep)? };
            Match { rc: dg.rc, ref_start: r, len }
        }
        Kind::Near(delta) => {
            set_cat(c, 6);
            let dg = cache.diag[0];
            let nd = Diag { rc: dg.rc, d: dg.d + delta };
            let r = nd.ref_in(pos, &cache.scope).ok_or_else(|| anyhow::anyhow!("corrupt gseq stream: near before start"))?;
            let len = if jump { 0 } else { match_len(m.len_near.code(c, em.len.wrapping_sub(mins.near)), mins.near)? };
            Match { rc: dg.rc, ref_start: r, len }
        }
        Kind::Far => {
            set_cat(c, 5);
            let rc = m.rc[0].code(c, em.rc as u32) == 1;
            let d = m.dist.code(c, pos.wrapping_sub(em.ref_start).wrapping_sub(1)).checked_add(1).filter(|&d| d <= pos && cache.scope.ok(pos - d)).context("corrupt gseq stream: distance beyond start")?;
            set_cat(c, 6);
            let len = if jump { 0 } else { match_len(m.len_far.code(c, em.len.wrapping_sub(mins.far)), mins.far)? };
            Match { rc, ref_start: pos - d, len }
        }
    };
    debug_assert!(enc.is_none() || (out == em && kind == ek), "enc {em:?} {ek:?} -> {out:?} {kind:?}");
    Ok((out, kind))
}

/// The most residues one stream can hold, and the most symbols of a stream and its reference
/// together: positions are 32-bit. A pack's sequence is one stream.
pub const MAX_RESIDUES: u64 = u32::MAX as u64 - 1;

/// A match length from its coded value and the minimum for its kind.
#[inline]
fn match_len(coded: u64, min: u64) -> Result<u64> {
    coded.checked_add(min).filter(|&l| l <= u32::MAX as u64).context("corrupt gseq stream: bad match length")
}

/// Code the tokens of each block with fresh models.
fn encode_symbols(s: &[u8], tokens: &[Token], p: &MatchParams, blocks: &Blocks) -> (Vec<Vec<u8>>, [f64; 8]) {
    let mut out = Vec::with_capacity(blocks.starts.len());
    let mut cost = [0f64; 8];
    let mut tokens = tokens.iter();
    for (b, &bs) in blocks.starts.iter().enumerate() {
        let be = blocks.starts.get(b + 1).copied().unwrap_or(s.len());
        let (bytes, c) = encode_block(s, &mut tokens, p, bs, be, blocks.scope(b), &mut Models::new());
        cost.iter_mut().zip(c).for_each(|(a, x)| *a += x);
        out.push(bytes);
    }
    debug_assert!(tokens.next().is_none());
    (out, cost)
}

/// Code block `[bs, be)`, taking its tokens from `tokens`, with the models `m`. Returns its bytes and
/// their cost by category (see [`EncodeStats::cost`]).
fn encode_block<'t>(s: &[u8], tokens: &mut impl Iterator<Item = &'t Token>, p: &MatchParams, bs: usize, be: usize, scope: Scope, m: &mut Models) -> (Vec<u8>, [f64; 8]) {
    let mins = Mins { far: p.min_match as u64, rep: p.min_rep as u64, near: p.min_near as u64 };
    let mut c = Encoder::new();
    c.track = p.track_cost;
    let mut pos = bs;
    let mut hist = 0u64;
    let mut cache = RepCache::default();
    cache.reset(scope);
    let mut lctx = 0usize;
    loop {
        let t = tokens.next().expect("token stream ends early");
        if pos == be {
            // empty tail token of this block
            debug_assert!(t.m().is_none() && t.lits() == 0);
            break;
        }
        c.cat = 0;
        m.lits[lctx].code(&mut c, t.lits());
        c.cat = 1;
        for _ in 0..t.lits() {
            let sym = s[pos];
            let pr = if m.lit.wants_pred() { predict(|i| s[i], &cache, pos) } else { 4 };
            m.lit.encode(&mut c, hist, pr, sym);
            hist = (hist << 2) | sym as u64;
            pos += 1;
        }
        if pos == be {
            debug_assert!(t.m().is_none());
            break;
        }
        let (mt, kind) = t.m().expect("token stream ends early");
        code_match(&mut c, m, &cache, pos as u64, t.lits() == 0, lctx, mins, Some((mt, kind))).expect("encoder match");
        cache.push(Diag::of(&mt, pos as u64));
        if mt.len == 0 {
            m.lit.after_jump();
            lctx = 2;
            continue;
        }
        m.lit.after_match();
        lctx = matches!(kind, Kind::Rep(_)) as usize;
        pos += mt.len as usize;
        hist = hist_at(|i| s[i], bs, pos);
    }
    (c.finish(), c.cost)
}

/// Where the symbols of a block are decoded to: one after another, from what comes before them.
/// Positions are those of the whole stream, and those written to follow on each other.
trait Sink {
    fn literals(&mut self, m: &mut LitModel, c: &mut Decoder, pos: usize, n: usize, hist: u64, cache: &RepCache) -> u64;
    /// Copy `len` symbols from `r` on to `pos`, which is after `r`; or, for `copy_rc`, the
    /// complements of `r`, `r - 1` and so on (`len <= r + 1`).
    fn copy(&mut self, pos: usize, r: usize, len: usize) -> Result<()>;
    fn copy_rc(&mut self, pos: usize, r: usize, len: usize) -> Result<()>;
    fn hist(&self, bs: usize, pos: usize) -> u64;
}

impl Sink for [u8] {
    #[inline]
    fn literals(&mut self, m: &mut LitModel, c: &mut Decoder, pos: usize, n: usize, hist: u64, cache: &RepCache) -> u64 {
        m.decode_run(c, &mut self[..pos + n], pos, n, hist, cache)
    }
    #[inline]
    fn copy(&mut self, pos: usize, r: usize, len: usize) -> Result<()> {
        if r + len <= pos {
            self.copy_within(r..r + len, pos);
        } else {
            for j in 0..len {
                self[pos + j] = self[r + j];
            }
        }
        Ok(())
    }
    #[inline]
    fn copy_rc(&mut self, pos: usize, r: usize, len: usize) -> Result<()> {
        let (src, dst) = self.split_at_mut(pos);
        for (d, &b) in dst[..len].iter_mut().zip(src[r + 1 - len..=r].iter().rev()) {
            *d = 3 - b;
        }
        Ok(())
    }
    #[inline]
    fn hist(&self, bs: usize, pos: usize) -> u64 {
        hist_at(|i| self[i], bs, pos)
    }
}

impl lit::Symbols for shared::Block<'_> {
    #[inline(always)]
    fn get(&self, i: usize) -> u8 {
        shared::Block::get(self, i)
    }
    #[inline(always)]
    fn put(&mut self, at: usize, sym: u8) {
        debug_assert_eq!(at, self.pos());
        shared::Block::put(self, sym);
    }
}

impl Sink for shared::Block<'_> {
    fn literals(&mut self, m: &mut LitModel, c: &mut Decoder, pos: usize, n: usize, mut hist: u64, cache: &RepCache) -> u64 {
        // a long run bit by bit: neither does it wait for all that its predictions need before it
        // starts, nor do others wait for all of it
        const SOME: usize = 512;
        for from in (pos..pos + n).step_by(SOME) {
            let some = SOME.min(pos + n - from);
            // without predictions, there are none until the next match or jump
            if cache.n > 0 && m.wants_pred() {
                let (d, a, e) = (cache.diag[0], from as i64, (from + some) as i64);
                let (lo, hi) = if d.rc { (d.d - e + 1, d.d - a + 1) } else { (a - d.d, e - d.d) };
                self.want(lo.max(0) as usize, hi.max(0) as usize);
            }
            hist = m.decode_run(c, self, from, some, hist, cache);
            self.tell_sometimes();
        }
        hist
    }
    fn copy(&mut self, pos: usize, r: usize, len: usize) -> Result<()> {
        debug_assert_eq!(pos, self.pos());
        if !shared::Block::copy(self, r, len) {
            bail!("corrupt gseq stream: match out of range");
        }
        self.tell_sometimes();
        Ok(())
    }
    fn copy_rc(&mut self, pos: usize, r: usize, len: usize) -> Result<()> {
        debug_assert_eq!(pos, self.pos());
        if !shared::Block::copy_rc(self, r, len) {
            bail!("corrupt gseq stream: match out of range");
        }
        self.tell_sometimes();
        Ok(())
    }
    #[inline]
    fn hist(&self, bs: usize, pos: usize) -> u64 {
        hist_at(|i| self.get(i), bs, pos)
    }
}

/// Decode block `[bs, be)` to `s` (earlier referenced blocks already there, or on their way),
/// stopping once position `stop` (<= be) is reached. `m` are the models to start from, and at the
/// end those the block leaves.
#[allow(clippy::too_many_arguments)]
fn decode_symbols<S: Sink + ?Sized>(data: &[u8], s: &mut S, bs: usize, be: usize, stop: usize, scope: Scope, mins: Mins, m: &mut Models) -> Result<()> {
    let n = be;
    let mut c = Decoder::new(data);
    let mut pos = bs;
    let mut hist = 0u64;
    let mut cache = RepCache::default();
    cache.reset(scope);
    let mut lctx = 0usize;
    // the encoder never jumps twice at one position, so every other token moves on: a stream
    // that does is corrupt, and the tokens of a block number at most twice its symbols
    let mut jumped_at = usize::MAX;
    while pos < stop {
        let lits = m.lits[lctx].code(&mut c, 0);
        if lits > (n - pos) as u64 {
            bail!("corrupt gseq stream: literal run beyond end");
        }
        // a run or copy that goes on beyond `stop` ends there: the rest is not wanted, and the
        // buffer may have no room for it
        let lits = (lits as usize).min(stop - pos);
        if lits > 0 {
            hist = s.literals(&mut m.lit, &mut c, pos, lits, hist, &cache);
            pos += lits;
        }
        if pos == stop {
            break;
        }
        if c.overrun() {
            bail!("corrupt gseq stream: truncated");
        }
        let (mt, kind) = code_match(&mut c, m, &cache, pos as u64, lits == 0, lctx, mins, None)?;
        let len = mt.len as usize;
        if len == 0 {
            if jumped_at == pos {
                bail!("corrupt gseq stream: two jumps at one position");
            }
            jumped_at = pos;
            cache.push(Diag::of(&mt, pos as u64));
            m.lit.after_jump();
            lctx = 2;
            continue;
        }
        if len > n - pos {
            bail!("corrupt gseq stream: bad match length");
        }
        let r = mt.ref_start as usize;
        // in anchor mode a copy stays within the anchors or this block: what lies between them
        // may not have been decoded
        if len > if mt.rc { scope.rc_cap(mt.ref_start) } else { scope.fwd_cap(mt.ref_start) } {
            bail!("corrupt gseq stream: match out of range");
        }
        let len = len.min(stop - pos);
        if mt.rc {
            if len > r + 1 {
                bail!("corrupt gseq stream: rc match before start");
            }
            s.copy_rc(pos, r, len)?;
        } else {
            s.copy(pos, r, len)?;
        }
        cache.push(Diag::of(&mt, pos as u64));
        m.lit.after_match();
        lctx = matches!(kind, Kind::Rep(_)) as usize;
        pos += len;
        hist = s.hist(bs, pos);
    }
    if stop == be && c.overrun() {
        bail!("corrupt gseq stream: truncated");
    }
    Ok(())
}

/// Encode residues (any bytes except '\n'; ACGT/acgt are modelled, the rest are exceptions)
/// as a single block.
pub fn encode(res: &[u8], p: &MatchParams) -> Result<(Vec<u8>, EncodeStats)> {
    encode_owned(res.to_vec(), p, &[], 0)
}

/// Symbol position of residue position `r`, given exception runs `(start, len)` sorted by start.
fn sym_of(runs: &[(usize, usize)], cum: &[usize], r: usize) -> usize {
    let idx = runs.partition_point(|x| x.0 < r);
    let mut before = cum[idx];
    if idx > 0 {
        let (st, len) = runs[idx - 1];
        if r < st + len {
            before = cum[idx - 1] + (r - st);
        }
    }
    r - before
}

/// Parse the exception list into runs `(start, len, byte)`, cumulative exception bases before
/// each run, and case runs `(start, len)`.
#[allow(clippy::type_complexity)]
fn parse_exc(exc: &[u8], n_res: usize) -> Result<(Vec<(usize, usize, u8)>, Vec<usize>, Vec<(usize, usize)>)> {
    let mut r = Reader::new(exc);
    let n_exc = r.count(3)?;
    let mut runs = Vec::with_capacity(n_exc);
    let mut cum = Vec::with_capacity(n_exc + 1);
    cum.push(0usize);
    let mut rpos = 0usize;
    for _ in 0..n_exc {
        let (start, len) = next_run(&mut r, &mut rpos, n_res, "exception run")?;
        runs.push((start, len, r.u8()?));
        // runs do not overlap and end by n_res, so this sum cannot overflow
        cum.push(cum.last().unwrap() + len);
    }
    let n_case = r.count(2)?;
    let mut case = Vec::with_capacity(n_case);
    let mut pos = 0usize;
    for _ in 0..n_case {
        case.push(next_run(&mut r, &mut pos, n_res, "case run")?);
    }
    Ok((runs, cum, case))
}

/// As [`encode`], reusing the residue buffer for the symbol stream (halves peak memory).
///
/// `genome_res` lists the residue count of each genome in order (may be empty). With
/// `anchors > 0` and more than `anchors` genomes, the first `anchors` genomes form block 0 and
/// every later genome is its own block that may reference only the anchors and itself, so a
/// single genome can be decoded without the rest of the pack.
pub fn encode_owned(buf: Vec<u8>, p: &MatchParams, genome_res: &[u64], anchors: usize) -> Result<(Vec<u8>, EncodeStats)> {
    encode_owned_ref(buf, p, genome_res, anchors, Vec::new())
}

/// 2-bit symbols (0..=3) of residues, for use as a reference: non-ACGT runs are removed.
pub fn symbols_of(mut residues: Vec<u8>) -> Vec<u8> {
    split_in_place(&mut residues);
    residues
}

/// Like [`encode_owned`], but matches may also use `reference` (2-bit symbols, see
/// [`symbols_of`] and [`GseqStream::decode_symbols`]); decoding then needs the same reference.
/// Anchor mode is ignored when a reference is given.
pub fn encode_owned_ref(buf: Vec<u8>, p: &MatchParams, genome_res: &[u64], anchors: usize, reference: Vec<u8>) -> Result<(Vec<u8>, EncodeStats)> {
    encode_split(buf, p, genome_res, if anchors > 0 { Split::Anchors(anchors) } else { Split::None }, reference)
}

/// Like [`encode_owned_ref`], in pieces of about `piece` residues (at least 1), which the threads of
/// the current pool code side by side, and which several threads can decode ([`pieces`]). The bytes
/// do not depend on the number of threads. They are 1 to 2% more than without pieces, for pieces of
/// [`PIECE`].
pub fn encode_pieces(buf: Vec<u8>, p: &MatchParams, genome_res: &[u64], piece: u64, reference: Vec<u8>) -> Result<(Vec<u8>, EncodeStats)> {
    encode_split(buf, p, genome_res, Split::Pieces(usize::try_from(piece).unwrap_or(usize::MAX)), reference)
}

/// The size of pieces that suits bacterial genomes: a smaller one costs more space, and with a larger
/// one a genome gives fewer threads work.
pub const PIECE: u64 = 600_000;

/// How a stream is divided into blocks.
enum Split {
    None,
    Anchors(usize),
    Pieces(usize),
}

fn encode_split(mut buf: Vec<u8>, p: &MatchParams, genome_res: &[u64], split: Split, reference: Vec<u8>) -> Result<(Vec<u8>, EncodeStats)> {
    let n_res = buf.len();
    if n_res as u64 > MAX_RESIDUES {
        bail!("gseq: stream too large ({} residues)", n_res);
    }
    if !genome_res.is_empty() && genome_res.iter().sum::<u64>() != n_res as u64 {
        bail!("gseq: genome residue counts do not add up");
    }
    let exc = split_in_place(&mut buf);
    let prefix = reference.len();
    if (prefix + buf.len()) as u64 > MAX_RESIDUES {
        bail!("gseq: stream plus reference too large");
    }
    let ref_hash = if prefix > 0 { xxhash_rust::xxh3::xxh3_64(&reference) } else { 0 };
    let syms = if prefix > 0 {
        let mut v = reference;
        v.reserve_exact(buf.len());
        v.extend_from_slice(&buf);
        drop(buf);
        v
    } else {
        buf
    };
    // where the symbols of each genome end
    let genome_ends = || -> Result<Vec<usize>> {
        let (runs, cum, _) = parse_exc(&exc, n_res)?;
        let runs2: Vec<(usize, usize)> = runs.iter().map(|&(a, l, _)| (a, l)).collect();
        let mut r = 0usize;
        Ok(genome_res
            .iter()
            .map(|&gl| {
                r += gl as usize;
                prefix + sym_of(&runs2, &cum, r)
            })
            .collect())
    };
    let mut steps = Vec::new();
    let blocks = match split {
        Split::Pieces(piece) => {
            let mut ends = genome_ends()?;
            if ends.is_empty() {
                ends.push(syms.len());
            }
            let (starts, side_by_side) = pieces::cut(prefix, &ends, piece);
            steps = side_by_side;
            Blocks { starts, anchor_end: 0 }
        }
        _ if prefix > 0 => Blocks::after_prefix(prefix),
        Split::Anchors(anchors) if genome_res.len() > anchors => {
            let ends = genome_ends()?;
            let mut starts = vec![0usize];
            starts.extend_from_slice(&ends[anchors - 1..ends.len() - 1]);
            let anchor_end = starts[1];
            Blocks { starts, anchor_end }
        }
        _ => Blocks::single(),
    };
    let exc_z = zstd::bulk::compress(&exc, 19)?;
    drop(exc);
    // the statistics of blocks start from those of others in pieces only
    let (coded, runs, pst, cost) = if let Split::Pieces(_) = split {
        let (coded, runs, pst, cost) = pieces::encode(&syms, &blocks.starts, &steps, p);
        (coded, Some(runs), pst, cost)
    } else {
        let (tokens, pst) = matcher::parse(&syms, p, &blocks);
        let (coded, cost) = encode_symbols(&syms, &tokens, p, &blocks);
        (coded, None, pst, cost)
    };
    let mut w = Writer::new();
    w.fixed(match (&runs, prefix) {
        (Some(_), _) => MAGIC_PIECES,
        (None, 0) => MAGIC,
        (None, _) => MAGIC_REF,
    });
    w.uvar(n_res as u64);
    w.uvar((syms.len() - prefix) as u64);
    if prefix > 0 || runs.is_some() {
        w.uvar(prefix as u64);
    }
    if prefix > 0 {
        w.u64le(ref_hash);
    }
    w.uvar(p.min_match as u64);
    w.uvar(p.min_rep as u64);
    w.uvar(p.min_near as u64);
    if runs.is_none() {
        w.uvar(blocks.anchor_end as u64);
    }
    w.uvar(blocks.starts.len() as u64);
    for (b, cb) in coded.iter().enumerate() {
        let be = blocks.starts.get(b + 1).copied().unwrap_or(syms.len());
        w.uvar((be - blocks.starts[b]) as u64);
        w.uvar(cb.len() as u64);
    }
    if let Some(runs) = &runs {
        w.uvar(runs.len() as u64);
        for r in runs {
            w.uvar(r.blocks as u64);
            w.uvar(r.source.map_or(0, |s| s as u64 + 1));
        }
    }
    w.uvar(exc_z.len() as u64);
    w.fixed(&exc_z);
    let coder_bytes: usize = coded.iter().map(|c| c.len()).sum();
    for cb in &coded {
        w.fixed(cb);
    }
    let st = EncodeStats {
        parse: pst,
        n_residues: n_res as u64,
        n_symbols: (syms.len() - prefix) as u64,
        exc_bytes: exc_z.len() as u64,
        coder_bytes: coder_bytes as u64,
        cost,
    };
    Ok((w.buf, st))
}

/// A parsed gseq payload: decode everything, or only some residue ranges.
pub struct GseqStream<'a> {
    n_res: usize,
    /// own symbols (after the reference prefix)
    n_sym: usize,
    /// reference prefix length and hash (0 = none)
    prefix: usize,
    ref_hash: u64,
    mins: Mins,
    blocks: Blocks,
    /// (offset, length) of each block's coded bytes within `data`
    spans: Vec<(usize, usize)>,
    /// blocks from the first on, up to that of the next, whose statistics start from those another
    /// block ends with (`None`, and all blocks where there are no entries: from nothing)
    sources: Vec<(usize, Option<usize>)>,
    data: &'a [u8],
    exc: Vec<u8>,
}

/// The symbols of a reference pack, for a stream that needs them.
pub enum Reference<'r> {
    Borrowed(&'r [u8]),
    /// Handed over: the stream is decoded behind them, in their memory.
    Owned(Vec<u8>),
    /// Shared with other streams: copied and let go of, or taken over by the last that holds it.
    Shared(Arc<Vec<u8>>),
}

impl Reference<'_> {
    pub fn symbols(&self) -> &[u8] {
        match self {
            Reference::Borrowed(s) => s,
            Reference::Owned(s) => s,
            Reference::Shared(s) => s,
        }
    }
}

impl Default for Reference<'_> {
    fn default() -> Self {
        Reference::Borrowed(&[])
    }
}

impl<'r> From<&'r [u8]> for Reference<'r> {
    fn from(s: &'r [u8]) -> Self {
        Reference::Borrowed(s)
    }
}

impl<'r, const N: usize> From<&'r [u8; N]> for Reference<'r> {
    fn from(s: &'r [u8; N]) -> Self {
        Reference::Borrowed(s)
    }
}

impl<'r> From<&'r Vec<u8>> for Reference<'r> {
    fn from(s: &'r Vec<u8>) -> Self {
        Reference::Borrowed(s)
    }
}

impl From<Vec<u8>> for Reference<'_> {
    fn from(s: Vec<u8>) -> Self {
        Reference::Owned(s)
    }
}

impl From<Arc<Vec<u8>>> for Reference<'_> {
    fn from(s: Arc<Vec<u8>>) -> Self {
        Reference::Shared(s)
    }
}

impl<'a> GseqStream<'a> {
    pub fn open(data: &'a [u8], n_residues_expected: usize) -> Result<Self> {
        let mut r = Reader::new(data);
        let magic = r.fixed(4)?;
        let in_pieces = magic == MAGIC_PIECES;
        let has_ref = if magic == MAGIC {
            false
        } else if magic == MAGIC_REF || in_pieces {
            true
        } else if magic == b"GSQ3" || magic == b"GSQ4" {
            bail!("gseq stream of an older gCompress (an earlier literal model); rebuild the archive with this version");
        } else {
            bail!("bad gseq magic");
        };
        // the encoder refuses streams of 2^32 - 1 residues or more
        let n_res = r.u32()? as usize;
        if n_res != n_residues_expected || n_res as u64 > MAX_RESIDUES {
            bail!("gseq residue count mismatch");
        }
        let n_sym = r.u32()? as usize;
        if n_sym > n_res {
            bail!("gseq symbol count exceeds residues");
        }
        let prefix = if has_ref { r.u32()? as usize } else { 0 };
        let ref_hash = if prefix > 0 || (has_ref && !in_pieces) { r.u64le()? } else { 0 };
        if prefix as u64 + n_sym as u64 > MAX_RESIDUES {
            bail!("gseq reference too large");
        }
        let mins = Mins { far: r.u32()? as u64, rep: r.u32()? as u64, near: r.u32()? as u64 };
        let anchor_end = if in_pieces { 0 } else { r.uvar()? as usize };
        let nb = r.uvar()? as usize;
        // every block has at least two bytes in the table below (a block may hold no symbols:
        // anchor mode makes one per genome, and a genome can lack ACGT entirely)
        if nb == 0 || nb > data.len() / 2 {
            bail!("bad gseq block count");
        }
        let mut starts = Vec::with_capacity(nb);
        let mut lens = Vec::with_capacity(nb);
        let mut sp = prefix;
        for _ in 0..nb {
            starts.push(sp);
            // symbols of the block, then its coded bytes; both are bounded by what was read above
            sp = sp.checked_add(r.u32()? as usize).filter(|&e| e <= prefix + n_sym).context("bad gseq block table")?;
            lens.push(r.count(1)?);
        }
        if sp != prefix + n_sym || anchor_end > n_sym || (anchor_end > 0 && (prefix > 0 || starts.get(1) != Some(&anchor_end))) {
            bail!("bad gseq block table");
        }
        let mut sources = Vec::new();
        if in_pieces {
            // a block takes setting up its statistics, however little it holds: no empty ones
            if nb > 1 && (starts.windows(2).any(|w| w[0] == w[1]) || starts[nb - 1] == sp) {
                bail!("bad gseq block table");
            }
            let n_runs = r.count(2)?;
            if n_runs > pieces::MAX_SOURCES {
                bail!("bad gseq statistics table");
            }
            let mut first = 0usize;
            for _ in 0..n_runs {
                let (blocks, source) = (r.u32()? as usize, r.u32()? as usize);
                if blocks == 0 || blocks > nb - first || source > first {
                    bail!("bad gseq statistics table");
                }
                sources.push((first, source.checked_sub(1)));
                first += blocks;
            }
            if first != nb {
                bail!("bad gseq statistics table");
            }
        }
        let exc_z = r.bytes()?;
        let exc = crate::pack::unzstd(exc_z, 24 * n_res as u64 + 1024).context("gseq exception list")?;
        let mut off = r.pos();
        let mut spans = Vec::with_capacity(nb);
        for l in lens {
            if l > data.len() - off {
                bail!("truncated gseq stream");
            }
            spans.push((off, l));
            off += l;
        }
        Ok(GseqStream { n_res, n_sym, prefix, ref_hash, mins, blocks: Blocks { starts, anchor_end }, spans, sources, data, exc })
    }

    /// Length of the reference (in symbols) this stream needs; 0 if none.
    pub fn ref_len(&self) -> usize {
        self.prefix
    }

    /// A symbol buffer holding the reference followed by room for `len` symbols. A
    /// reference that is handed over is extended where it is: as large as a pack, it takes
    /// longer to copy into new memory than many a stream takes to decode.
    fn sym_buf(&self, reference: Reference, len: usize) -> Result<Vec<u8>> {
        let symbols = reference.symbols();
        if symbols.len() != self.prefix {
            bail!("gseq: reference of {} symbols given, stream needs {}", symbols.len(), self.prefix);
        }
        if self.prefix > 0 && xxhash_rust::xxh3::xxh3_64(symbols) != self.ref_hash {
            bail!("gseq: wrong reference (hash mismatch)");
        }
        let len = self.prefix + len;
        let extend = |mut buf: Vec<u8>| {
            // these pages are written here, so `len` should be no more than is decoded
            buf.reserve_exact(len - buf.len());
            buf.resize(len, 0);
            buf
        };
        let copy = |symbols: &[u8]| {
            // zeroed by the allocator, so pages a partial decode never reaches are never touched
            let mut buf = vec![0u8; len];
            buf[..symbols.len()].copy_from_slice(symbols);
            buf
        };
        Ok(match reference {
            Reference::Owned(buf) if self.prefix > 0 => extend(buf),
            // a user that is not the last lets go as soon as it has its copy
            Reference::Shared(buf) => Arc::try_unwrap(buf).map_or_else(|buf| copy(&buf), extend),
            reference => copy(reference.symbols()),
        })
    }

    /// Drop the reference from the front of a symbol buffer and give its memory back, so that
    /// it is not kept for as long as the genomes behind it are.
    fn drop_prefix(&self, buf: &mut Vec<u8>, symbols: usize, len: usize) {
        if self.prefix > 0 {
            buf.copy_within(self.prefix..self.prefix + symbols, 0);
        }
        buf.truncate(len);
        if self.prefix > 0 {
            buf.shrink_to_fit();
        }
    }

    /// Decode this stream's 2-bit symbols (non-ACGT runs removed), e.g. to serve as a reference.
    pub fn decode_symbols<'r>(&self, reference: impl Into<Reference<'r>>) -> Result<Vec<u8>> {
        let mut buf = self.sym_buf(reference.into(), self.n_sym)?;
        self.decode_whole(&mut buf)?;
        self.drop_prefix(&mut buf, self.n_sym, self.n_sym);
        Ok(buf)
    }

    pub fn n_blocks(&self) -> usize {
        self.blocks.starts.len()
    }

    fn block_end(&self, b: usize) -> usize {
        self.blocks.starts.get(b + 1).copied().unwrap_or(self.prefix + self.n_sym)
    }

    fn decode_block(&self, b: usize, buf: &mut [u8], stop: usize) -> Result<()> {
        let (o, l) = self.spans[b];
        let be = self.block_end(b);
        decode_symbols(&self.data[o..o + l], buf, self.blocks.starts[b], be, stop.min(be), self.blocks.scope(b), self.mins, &mut Models::new())
    }

    /// Decode every block.
    fn decode_whole(&self, buf: &mut [u8]) -> Result<()> {
        let blocks: Vec<(usize, usize)> = (0..self.n_blocks()).map(|b| (b, self.block_end(b))).collect();
        self.decode_blocks(&mut buf[..self.prefix + self.n_sym], &blocks)
    }

    /// Decode all residues.
    pub fn decode_all(&self) -> Result<Vec<u8>> {
        self.decode_all_ref(&[][..])
    }

    /// Decode all residues of a stream built with a reference. A reference that is not needed
    /// afterwards is best handed over as a `Vec`: a borrowed one is copied.
    pub fn decode_all_ref<'r>(&self, reference: impl Into<Reference<'r>>) -> Result<Vec<u8>> {
        let mut buf = self.sym_buf(reference.into(), self.n_sym.max(self.n_res))?;
        self.decode_whole(&mut buf)?;
        self.drop_prefix(&mut buf, self.n_sym, self.n_res);
        join_in_place(&mut buf, self.n_sym, &self.exc, self.n_blocks() > 1)?;
        Ok(buf)
    }

    /// Whether the stream is in anchor mode, where a block can be decoded without the blocks
    /// between it and the anchors.
    pub fn anchored(&self) -> bool {
        self.blocks.anchor_end > 0
    }

    /// Decode residues `[0, end)` only: decoding stops at the symbol that `end` falls on, and
    /// the prefix is expanded in place, so the cost is that of a stream of `end` residues.
    pub fn decode_prefix_ref<'r>(&self, reference: impl Into<Reference<'r>>, end: usize) -> Result<Vec<u8>> {
        if end >= self.n_res {
            if end > self.n_res {
                bail!("residue range out of bounds");
            }
            return self.decode_all_ref(reference);
        }
        let (runs, cum, case) = parse_exc(&self.exc, self.n_res)?;
        if self.n_sym + cum.last().copied().unwrap_or(0) != self.n_res {
            bail!("residue count mismatch in gseq stream");
        }
        let runs2: Vec<(usize, usize)> = runs.iter().map(|&(a, l, _)| (a, l)).collect();
        let n_sym = sym_of(&runs2, &cum, end);
        let stop = self.prefix + n_sym;
        let mut buf = self.sym_buf(reference.into(), end)?;
        let blocks: Vec<(usize, usize)> = (0..self.n_blocks()).take_while(|&b| self.blocks.starts[b] < stop).map(|b| (b, stop.min(self.block_end(b)))).collect();
        self.decode_blocks(&mut buf, &blocks)?;
        self.drop_prefix(&mut buf, n_sym, end);
        join_prefix(&mut buf, n_sym, &runs, &case);
        Ok(buf)
    }

    /// Decode only the residue ranges `[a, b)`, decoding the blocks they need (plus the anchors
    /// in anchor mode, or every earlier block otherwise). Returns the residues of each range.
    pub fn decode_ranges(&self, ranges: &[(usize, usize)]) -> Result<Vec<Vec<u8>>> {
        self.decode_ranges_ref(&[][..], ranges)
    }

    /// [`Self::decode_ranges`] for a stream built with a reference.
    pub fn decode_ranges_ref<'r>(&self, reference: impl Into<Reference<'r>>, ranges: &[(usize, usize)]) -> Result<Vec<Vec<u8>>> {
        let pf = self.prefix;
        let (runs, cum, case) = parse_exc(&self.exc, self.n_res)?;
        if self.n_sym + cum.last().copied().unwrap_or(0) != self.n_res {
            bail!("residue count mismatch in gseq stream");
        }
        let runs2: Vec<(usize, usize)> = runs.iter().map(|&(a, l, _)| (a, l)).collect();
        let nb = self.n_blocks();
        let mut need = vec![false; nb];
        // symbol position up to which each block must be decoded
        let mut stop = vec![0usize; nb];
        for &(a, b) in ranges {
            if a > b || b > self.n_res {
                bail!("residue range out of bounds");
            }
            if a == b {
                continue;
            }
            let (sa, sb) = (pf + sym_of(&runs2, &cum, a), pf + sym_of(&runs2, &cum, b));
            if sa == sb {
                continue;
            }
            let first = self.blocks.starts.partition_point(|&x| x <= sa) - 1;
            let last = self.blocks.starts.partition_point(|&x| x < sb) - 1;
            for bb in first..=last {
                need[bb] = true;
                stop[bb] = stop[bb].max(sb.min(self.block_end(bb)));
            }
        }
        if let Some(last) = need.iter().rposition(|&x| x) {
            // referenced blocks must be decoded completely
            let full: Vec<usize> = if self.blocks.anchor_end > 0 { if last > 0 { vec![0] } else { vec![] } } else { (0..last).collect() };
            for bb in full {
                need[bb] = true;
                stop[bb] = self.block_end(bb);
            }
        }
        let end = (0..nb).filter(|&b| need[b]).map(|b| stop[b] - pf).max().unwrap_or(0);
        let mut syms = self.sym_buf(reference.into(), end)?;
        let blocks: Vec<(usize, usize)> = (0..nb).filter(|&b| need[b]).map(|b| (b, stop[b])).collect();
        self.decode_blocks(&mut syms, &blocks)?;
        let mut out = Vec::with_capacity(ranges.len());
        for &(a, b) in ranges {
            let mut v = Vec::with_capacity(b - a);
            let mut ri = runs.partition_point(|x| x.0 + x.1 <= a);
            let mut cur = a;
            while cur < b {
                if ri < runs.len() && runs[ri].0 <= cur {
                    let (st, len, byte) = runs[ri];
                    let e = (st + len).min(b);
                    v.resize(v.len() + (e - cur), byte);
                    cur = e;
                    ri += 1;
                    continue;
                }
                let e = if ri < runs.len() { runs[ri].0.min(b) } else { b };
                let s0 = pf + sym_of(&runs2, &cum, cur);
                let n0 = v.len();
                v.extend_from_slice(syms.get(s0..s0 + (e - cur)).context("gseq: exception list inconsistent with symbols")?);
                to_ascii(&mut v[n0..]);
                cur = e;
            }
            let ci = case.partition_point(|x| x.0 + x.1 <= a);
            for &(st, len) in &case[ci..] {
                if st >= b {
                    break;
                }
                let (x0, x1) = (st.max(a), (st + len).min(b));
                for x in &mut v[x0 - a..x1 - a] {
                    *x |= 0x20;
                }
            }
            out.push(v);
        }
        Ok(out)
    }
}

pub fn decode(data: &[u8], n_residues_expected: usize) -> Result<Vec<u8>> {
    GseqStream::open(data, n_residues_expected)?.decode_all()
}

pub fn decode_ref<'r>(data: &[u8], n_residues_expected: usize, reference: impl Into<Reference<'r>>) -> Result<Vec<u8>> {
    GseqStream::open(data, n_residues_expected)?.decode_all_ref(reference)
}

#[cfg(test)]
mod tests {
    /// Blocks of plain residues are split as single residues are, wherever others lie.
    #[test]
    fn split_matches_reference() {
        let mut seed = 5u64;
        for n in [0, 1, 63, 64, 65, 127, 128, 129, 1000] {
            for others in 0..12 {
                let mut v = random_dna(n, &mut seed);
                for _ in 0..others.min(n) {
                    let i = (rng(&mut seed) % n as u64) as usize;
                    let j = (i + 1 + (rng(&mut seed) % 70) as usize).min(n);
                    let b = b"acgtNnRUu-\xff\0"[(rng(&mut seed) % 12) as usize];
                    let j = if rng(&mut seed) & 1 == 0 { i + 1 } else { j };
                    v[i..j].fill(b);
                }
                let want: Vec<u8> = v.iter().map(|&b| SYM_OF[b as usize]).filter(|&s| s != 255).collect();
                let mut buf = v.clone();
                let exc = split_in_place(&mut buf);
                assert_eq!(buf, want);
                buf.resize(n, 0);
                for shared in [false, true] {
                    let mut buf = buf.clone();
                    join_in_place(&mut buf, want.len(), &exc, shared).unwrap();
                    assert_eq!(buf, v);
                }
            }
        }
        for b in 0..=255u8 {
            let mut v = [b'A'; PLAIN];
            v[17] = b;
            assert_eq!(plain_symbols(v).1, b"ACGT".contains(&b), "{b}");
        }
    }

    #[test]
    fn to_ascii_matches_table() {
        let mut v: Vec<u8> = (0..1000u32).map(|i| (i % 4) as u8).collect();
        let want: Vec<u8> = v.iter().map(|&x| b"ACGT"[x as usize]).collect();
        to_ascii(&mut v);
        assert_eq!(v, want);
    }

    use super::*;

    fn rng(seed: &mut u64) -> u64 {
        *seed ^= *seed << 13;
        *seed ^= *seed >> 7;
        *seed ^= *seed << 17;
        *seed
    }

    fn random_dna(n: usize, seed: &mut u64) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[(rng(seed) % 4) as usize]).collect()
    }

    fn revcomp(s: &[u8]) -> Vec<u8> {
        s.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                x => x,
            })
            .collect()
    }

    fn roundtrip(res: &[u8]) -> EncodeStats {
        let (enc, st) = encode(res, &MatchParams::default()).unwrap();
        let dec = decode(&enc, res.len()).unwrap();
        assert!(dec == res, "gseq roundtrip mismatch (len {})", res.len());
        st
    }

    #[test]
    fn small_and_edge_cases() {
        roundtrip(b"");
        roundtrip(b"A");
        roundtrip(b"NNNN");
        roundtrip(b"acgtNNNNacgtRYKMacgt");
        roundtrip(b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT");
        roundtrip(&vec![b'A'; 10_000]);
        roundtrip(b"*-.XACGT\x01\xff");
    }

    #[test]
    fn redundant_collection() {
        let mut seed = 42u64;
        let base = random_dna(200_000, &mut seed);
        let mut all = base.clone();
        for g in 0..6 {
            let mut v = base.clone();
            for _ in 0..300 {
                let p = (rng(&mut seed) % v.len() as u64) as usize;
                v[p] = b"ACGT"[(rng(&mut seed) % 4) as usize];
            }
            // an insertion, a deletion, an N run, lowercase, and an inverted segment
            v.splice(1000..1000, random_dna(37, &mut seed));
            v.drain(5000..5050);
            v.splice(9000..9100, std::iter::repeat_n(b'N', 100));
            for b in &mut v[20_000..20_500] {
                *b = b.to_ascii_lowercase();
            }
            let inv = revcomp(&v[50_000..80_000]);
            v.splice(50_000..80_000, inv);
            if g % 2 == 1 {
                v = revcomp(&v);
            }
            all.extend_from_slice(&v);
        }
        let st = roundtrip(&all);
        let enc_bytes = st.coder_bytes + st.exc_bytes;
        // 7 genomes x 200 kb: first costs ~50 KB at ~2 bits/base, the rest should be cheap
        assert!(enc_bytes < 80_000, "poor compression: {enc_bytes} bytes, {st:?}");
        assert!(st.parse.rc_matches > 0 && st.parse.rep_matches > 0);
    }

    fn mutate(v: &[u8], rate_per_1000: u64, seed: &mut u64) -> Vec<u8> {
        v.iter()
            .map(|&b| if rng(seed) % 1000 < rate_per_1000 { b"ACGT"[(rng(seed) % 4) as usize] } else { b })
            .collect()
    }

    #[test]
    fn divergent_homologue_uses_jumps() {
        let mut seed = 99u64;
        let base = random_dna(300_000, &mut seed);
        // ~85% identity (each base replaced with p=0.2, a quarter of those unchanged)
        // plus a 1-3 base indel every ~400 bases, so the diagonal keeps shifting
        let sub = mutate(&base, 200, &mut seed);
        let mut div = Vec::with_capacity(sub.len());
        let mut i = 0usize;
        while i < sub.len() {
            let run = 300 + (rng(&mut seed) % 200) as usize;
            div.extend_from_slice(&sub[i..(i + run).min(sub.len())]);
            i += run;
            let k = 1 + (rng(&mut seed) % 3) as usize;
            if rng(&mut seed).is_multiple_of(2) {
                div.extend(random_dna(k, &mut seed));
            } else {
                i += k;
            }
        }
        let mut all = base.clone();
        all.extend_from_slice(&div);
        let st = roundtrip(&all);
        assert!(st.parse.jumps + st.parse.near_matches > 100, "{st:?}");
        // the second copy must cost far less than 2 bits/base (first copy ~2 bits/base)
        let second = (st.coder_bytes + st.exc_bytes) as f64 - 0.25 * 300_000.0;
        assert!(second < 0.15 * div.len() as f64, "second copy {second} bytes; {st:?}");
    }

    #[test]
    fn anchor_blocks_decode_independently() {
        let mut seed = 5u64;
        let base = random_dna(60_000, &mut seed);
        let mut genomes: Vec<Vec<u8>> = Vec::new();
        for g in 0..7 {
            let mut v = mutate(&base, 5 + g, &mut seed);
            v.splice(100..100, random_dna(50 + g as usize, &mut seed));
            if g % 2 == 0 {
                v.splice(2000..2000, std::iter::repeat_n(b'N', 30 + g as usize));
                for b in &mut v[4000..4100] {
                    *b = b.to_ascii_lowercase();
                }
            }
            if g == 3 {
                v = revcomp(&v);
            }
            genomes.push(v);
        }
        genomes.insert(4, Vec::new()); // an empty genome (e.g. a raw-mode file)
        let all: Vec<u8> = genomes.concat();
        let lens: Vec<u64> = genomes.iter().map(|g| g.len() as u64).collect();
        for anchors in [0usize, 1, 2, 3] {
            let (enc, _) = encode_owned(all.clone(), &MatchParams::default(), &lens, anchors).unwrap();
            let gs = GseqStream::open(&enc, all.len()).unwrap();
            if anchors > 0 {
                assert_eq!(gs.n_blocks(), 1 + genomes.len() - anchors);
            }
            assert!(gs.decode_all().unwrap() == all, "anchors={anchors}");
            let mut off = 0usize;
            for g in &genomes {
                let r = gs.decode_ranges(&[(off, off + g.len())]).unwrap();
                assert!(r[0] == *g, "anchors={anchors} genome at {off}");
                off += g.len();
            }
            // a partial range across a boundary
            let r = gs.decode_ranges(&[(1990, 2100), (all.len() - 70_000, all.len() - 50_000)]).unwrap();
            assert!(r[0] == all[1990..2100] && r[1] == all[all.len() - 70_000..all.len() - 50_000]);
        }
    }

    /// Genomes of different sizes that are related, with other bytes than ACGT in some.
    fn related(n: usize, seed: &mut u64) -> Vec<Vec<u8>> {
        let base = random_dna(40_000, seed);
        let mut genomes: Vec<Vec<u8>> = (0..n)
            .map(|g| {
                let mut v = mutate(&base, 3 + g as u64, seed);
                v.truncate([40_000, 700, 25_000, 0, 39_000][g % 5]);
                if g % 5 == 2 {
                    v[2_000..2_100].fill(b'N');
                    v[4_000..4_300].make_ascii_lowercase();
                    v = revcomp(&v);
                }
                v
            })
            .collect();
        genomes.push(b"NNNN".to_vec());
        genomes
    }

    /// A stream in pieces has the same bytes whatever the number of threads that made it, and gives
    /// back what went in on any number of threads: all, a part or a prefix of it.
    #[test]
    fn pieces_roundtrip() {
        let mut seed = 77u64;
        let genomes = related(16, &mut seed);
        let all = genomes.concat();
        let lens: Vec<u64> = genomes.iter().map(|g| g.len() as u64).collect();
        let reference = symbols_of(mutate(&genomes[0], 10, &mut seed));
        let p = MatchParams::default();
        let whole = encode_owned(all.clone(), &p, &lens, 0).unwrap().0.len();
        let pools: Vec<_> = [1, 2, 7].map(|n| rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap()).into();
        for (piece, reference) in [(1_000, &[][..]), (6_000, &[]), (6_000, &reference), (1 << 40, &[])] {
            let made: Vec<Vec<u8>> = pools.iter().map(|pool| pool.install(|| encode_pieces(all.clone(), &p, &lens, piece, reference.to_vec())).unwrap().0).collect();
            assert!(made.iter().all(|m| *m == made[0]), "pieces of {piece}: the bytes depend on the threads");
            assert!(made[0].starts_with(b"GSQ7"));
            let gs = GseqStream::open(&made[0], all.len()).unwrap();
            if piece > all.len() as u64 {
                assert_eq!(gs.n_blocks(), 1);
            } else {
                assert!(gs.n_blocks() > 50 * 1_000 / piece as usize && gs.sources.len() > 3);
            }
            assert!(piece < 6_000 || made[0].len() < whole * 3 / 2, "{} bytes in pieces, {whole} without", made[0].len());
            for pool in &pools {
                pool.install(|| {
                    assert!(gs.decode_all_ref(reference).unwrap() == all);
                    assert!(gs.decode_symbols(reference).unwrap() == symbols_of(all.clone()));
                    let mut off = 0;
                    for g in &genomes {
                        assert!(gs.decode_ranges_ref(reference, &[(off, off + g.len())]).unwrap()[0] == *g);
                        assert!(gs.decode_prefix_ref(reference, off).unwrap() == all[..off]);
                        off += g.len();
                    }
                    let (a, b) = (39_990, 90_123);
                    assert!(gs.decode_ranges_ref(reference, &[(a, a + 1), (b, b + 3_000)]).unwrap() == [&all[a..a + 1], &all[b..b + 3_000]]);
                });
            }
            assert!(gs.decode_all_ref(vec![0; reference.len() + 1]).is_err());
        }
        // nothing at all, and nothing that is a base
        for v in [&b""[..], b"NNNNNNN"] {
            let enc = encode_pieces(v.to_vec(), &p, &[v.len() as u64], 100, Vec::new()).unwrap().0;
            assert_eq!(decode(&enc, v.len()).unwrap(), v);
        }
    }

    /// Damage in one of the blocks is an error or other symbols, on any number of threads, and no
    /// thread waits for a block that failed.
    #[test]
    fn damaged_pieces_end() {
        let mut seed = 99u64;
        let genomes = related(9, &mut seed);
        let all = genomes.concat();
        let lens: Vec<u64> = genomes.iter().map(|g| g.len() as u64).collect();
        let enc = encode_pieces(all.clone(), &MatchParams::default(), &lens, 3_000, Vec::new()).unwrap().0;
        let pools: Vec<_> = [1, 4].map(|n| rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap()).into();
        let mut failed = 0;
        for i in 0..400 {
            let mut bad = enc.clone();
            // the tables at the front get their share
            let at = rng(&mut seed) as usize % if i % 4 == 0 { 200 } else { bad.len() };
            bad[at] ^= 1 << (rng(&mut seed) % 8);
            let got: Vec<_> = pools.iter().map(|pool| pool.install(|| decode(&bad, all.len()))).collect();
            match (&got[0], &got[1]) {
                (Ok(a), Ok(b)) => assert!(a == b, "byte {at}"),
                (Err(_), Err(_)) => failed += 1,
                _ => panic!("byte {at}: one of them fails: {:?}", got.iter().map(|g| g.is_ok()).collect::<Vec<_>>()),
            }
        }
        assert!(failed > 50);
    }

    #[test]
    fn prefix_decode_matches_full_decode() {
        let mut seed = 0x5eed_1234_abcd_ef01u64;
        let base = random_dna(30_000, &mut seed);
        let mut all = Vec::new();
        for _ in 0..6 {
            all.extend_from_slice(&mutate(&base, 20, &mut seed));
        }
        // exception runs and lower-case runs, some touching each other and both ends
        let n = all.len();
        for (a, len, b) in [(0, 7, b'N'), (5_000, 300, b'N'), (5_300, 2, b'R'), (61_000, 1, b'Y'), (n - 50, 50, b'N')] {
            all[a..a + len].fill(b);
        }
        for (a, len) in [(3, 20), (5_250, 100), (90_000, 5_000), (n - 60, 30)] {
            all[a..a + len].make_ascii_lowercase();
        }
        let reference = symbols_of(mutate(&base, 10, &mut seed));
        let lens = vec![(n / 6) as u64; 6];
        let streams = [
            (encode_owned(all.clone(), &MatchParams::default(), &[], 0).unwrap().0, Vec::new()),
            (encode_owned(all.clone(), &MatchParams::default(), &lens, 2).unwrap().0, Vec::new()),
            (encode_owned_ref(all.clone(), &MatchParams::default(), &[], 0, reference.clone()).unwrap().0, reference),
        ];
        for (i, (enc, reference)) in streams.iter().enumerate() {
            let gs = GseqStream::open(enc, n).unwrap();
            assert_eq!(gs.anchored(), i == 1);
            assert_eq!(gs.decode_all_ref(reference).unwrap(), all);
            let mut ends = vec![0, 1, 6, 7, 8, 5_000, 5_001, 5_299, 5_300, 5_301, 5_302, 5_350, 61_000, 61_001, n / 6, n / 3, 92_000, n - 60, n - 50, n - 49, n - 1, n];
            ends.extend((0..40).map(|_| rng(&mut seed) as usize % (n + 1)));
            for end in ends {
                assert!(gs.decode_prefix_ref(reference, end).unwrap() == all[..end], "stream {i}, prefix {end}");
                let v = gs.decode_prefix_ref(reference.clone(), end).unwrap();
                assert!(v == all[..end], "stream {i}, prefix {end}, reference handed over");
                // two that share a reference: the first copies it, the last takes it over
                let shared = Arc::new(reference.clone());
                for r in [shared.clone(), shared] {
                    assert!(gs.decode_prefix_ref(r, end).unwrap() == all[..end], "stream {i}, prefix {end}, reference shared");
                }
            }
            assert!(gs.decode_prefix_ref(reference, n + 1).is_err());
        }
    }

    /// A copy that runs from the anchors into another genome's block is refused: a decoder of
    /// one genome does not have those symbols.
    #[test]
    fn copies_stay_in_scope() {
        let mut seed = 5u64;
        let mut s: Vec<u8> = (0..3_000).map(|_| (rng(&mut seed) % 4) as u8).collect();
        let p = MatchParams::default();
        let blocks = Blocks { starts: vec![0, 1_000, 2_000], anchor_end: 1_000 };
        let mins = Mins { far: p.min_match as u64, rep: p.min_rep as u64, near: p.min_near as u64 };
        for (len, rc, ok) in [(100usize, false, false), (30, false, true), (100, true, true)] {
            let r = 970usize;
            for j in 0..len {
                s[2_000 + j] = if rc { 3 - s[r - j] } else { s[r + j] };
            }
            let m = Match { rc, ref_start: r as u64, len: len as u64 };
            let tokens = [Token::new(1_000, None), Token::new(1_000, None), Token::new(0, Some((m, Kind::Far))), Token::new(1_000 - len as u64, None)];
            let (data, _) = encode_symbols(&s, &tokens, &p, &blocks);
            let mut got = s.clone();
            got[2_000..].fill(0);
            let done = decode_symbols(&data[2], &mut got[..], 2_000, 3_000, 3_000, blocks.scope(2), mins, &mut Models::new());
            assert_eq!(done.is_ok(), ok, "{len} {rc}: {done:?}");
            assert!(!ok || got == s);
        }
    }

    /// The first block after the anchors follows them directly, so a reverse-complement copy may
    /// run from one into the other. The encoder makes such copies, and they must be read.
    #[test]
    fn copies_across_the_end_of_the_anchors() {
        let mut seed = 11u64;
        for own in 1..40usize {
            let anchor = random_dna(3_000, &mut seed);
            let mut first = random_dna(1_000, &mut seed);
            let across = [&anchor[2_600..], &first[..own]].concat();
            first.extend(revcomp(&across));
            first.extend(random_dna(500, &mut seed));
            let second = [random_dna(200, &mut seed), revcomp(&across), random_dna(200, &mut seed)].concat();
            let lens = [anchor.len() as u64, first.len() as u64, second.len() as u64];
            let all = [anchor, first, second].concat();
            let (enc, _) = encode_owned(all.clone(), &MatchParams::default(), &lens, 1).unwrap();
            let gs = GseqStream::open(&enc, all.len()).unwrap();
            assert!(gs.decode_all().unwrap_or_else(|e| panic!("{own} bases beyond the anchors: {e:#}")) == all, "{own}");
            let mut off = 0;
            for len in lens.map(|l| l as usize) {
                assert!(gs.decode_ranges(&[(off, off + len)]).unwrap()[0] == all[off..off + len], "{own}");
                off += len;
            }
        }
    }

    #[test]
    fn reference_prefix_roundtrip() {
        let mut seed = 77u64;
        let mut base = random_dna(200_000, &mut seed);
        base[1000..1100].fill(b'N');
        // reference: residues of an "old pack"; new stream: two mutated copies plus novel sequence
        let reference = symbols_of(base.clone());
        let mut new = Vec::new();
        for c in 0..2 {
            let mut g = base.clone();
            for _ in 0..400 {
                let i = (rng(&mut seed) % g.len() as u64) as usize;
                g[i] = b"ACGT"[(rng(&mut seed) % 4) as usize];
            }
            if c == 1 {
                g = revcomp(&g);
                g[5000..5010].copy_from_slice(b"acgtnRYacg");
            }
            new.extend_from_slice(&g);
        }
        new.extend(random_dna(20_000, &mut seed));
        let p = MatchParams::default();
        let (plain, _) = encode(&new, &p).unwrap();
        let (with_ref, _) = encode_owned_ref(new.clone(), &p, &[], 0, reference.clone()).unwrap();
        assert!(with_ref.len() * 3 < plain.len(), "reference must help: {} vs {}", with_ref.len(), plain.len());
        let gs = GseqStream::open(&with_ref, new.len()).unwrap();
        assert_eq!(gs.ref_len(), reference.len());
        assert_eq!(gs.decode_all_ref(&reference).unwrap(), new);
        // handed over: decoded in the reference's memory, and only the residues are kept
        let own = gs.decode_all_ref(reference.clone()).unwrap();
        assert!(own == new && own.capacity() < new.len() + reference.len());
        assert_eq!(gs.decode_symbols(reference.clone()).unwrap(), symbols_of(new.clone()));
        assert!(gs.decode_all_ref(reference[1..].to_vec()).is_err(), "reference too short");
        assert_eq!(gs.decode_symbols(&reference).unwrap(), symbols_of(new.clone()));
        let ranges = [(0usize, 10usize), (199_990, 200_500), (204_990, 205_020), (new.len() - 7, new.len())];
        for (r, v) in ranges.iter().zip(gs.decode_ranges_ref(&reference, &ranges).unwrap()) {
            assert_eq!(&v[..], &new[r.0..r.1]);
        }
        assert!(gs.decode_all().is_err(), "missing reference");
        let mut wrong = reference.clone();
        wrong[7] ^= 1;
        assert!(gs.decode_all_ref(&wrong).is_err(), "wrong reference");
        // streams without a reference keep the GSQ5 format
        assert_eq!(&plain[..4], b"GSQ5");
        assert_eq!(&with_ref[..4], b"GSQ6");
    }

    /// A stream of zero-length matches (jumps) that never moves on is refused at once, rather
    /// than decoded at minutes of CPU per MB (review B46).
    #[test]
    fn hostile_zero_length_tokens() {
        assert_eq!(std::mem::size_of::<Token>(), 20);
        for t in [None, Some((Match { rc: true, ref_start: u32::MAX as u64 - 1, len: 7 }, Kind::Rep(3))), Some((Match { rc: false, ref_start: 0, len: 0 }, Kind::Near(-65536))), Some((Match { rc: true, ref_start: 9, len: 1 << 31 }, Kind::Far))] {
            let tok = Token::new(u32::MAX as u64, t);
            assert_eq!((tok.lits(), tok.m()), (u32::MAX as u64, t));
        }
        let mut seed = 1u64;
        let s: Vec<u8> = (0..400).map(|_| (rng(&mut seed) % 4) as u8).collect();
        let p = MatchParams::default();
        let blocks = Blocks::single();
        let mut tokens = vec![
            Token::new(100, Some((Match { rc: false, ref_start: 50, len: 0 }, Kind::Far))),
            Token::new(0, Some((Match { rc: false, ref_start: 40, len: 0 }, Kind::Near(10)))),
        ];
        for i in 0..100_000 {
            // back to the diagonal that is second in the cache
            tokens.push(Token::new(0, Some((Match { rc: false, ref_start: if i % 2 == 0 { 50 } else { 40 }, len: 0 }, Kind::Rep(1)))));
        }
        tokens.push(Token::new(300, None));
        let (coded, _) = encode_symbols(&s, &tokens, &p, &blocks);
        let mut exc = Writer::new();
        exc.uvar(0);
        exc.uvar(0);
        let exc_z = zstd::bulk::compress(&exc.buf, 19).unwrap();
        let mut w = Writer::new();
        w.fixed(MAGIC);
        w.uvar(400);
        w.uvar(400);
        w.uvar(p.min_match as u64);
        w.uvar(p.min_rep as u64);
        w.uvar(p.min_near as u64);
        w.uvar(0);
        w.uvar(1);
        w.uvar(400);
        w.uvar(coded[0].len() as u64);
        w.uvar(exc_z.len() as u64);
        w.fixed(&exc_z);
        w.fixed(&coded[0]);
        let t = std::time::Instant::now();
        let e = decode(&w.buf, 400).expect_err("refused");
        assert!(format!("{e}").contains("two jumps at one position"), "{e}");
        assert!(t.elapsed().as_secs_f64() < 1.0);
    }

    #[test]
    fn corrupt_input_is_rejected_or_differs() {
        let mut seed = 7u64;
        let base = random_dna(50_000, &mut seed);
        let mut all = base.clone();
        all.extend_from_slice(&base);
        let (mut enc, _) = encode(&all, &MatchParams::default()).unwrap();
        let n = enc.len();
        enc[n - 10] ^= 0x55;
        if let Ok(d) = decode(&enc, all.len()) {
            assert_ne!(d, all);
        }
    }
}
