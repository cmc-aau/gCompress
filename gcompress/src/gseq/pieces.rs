//! A stream in pieces, for several threads: how genomes are cut, coded and decoded side by side.
//!
//! Each genome is cut into pieces of about the same size, and genomes that are smaller than a piece
//! are put together. A piece is a block: it is coded on its own, and may copy from everything before
//! its genome and from itself, not from the other pieces of its genome, so that these are parsed
//! side by side. A very long genome is taken a number of pieces at a time ([`Step`]s), each of
//! which copies from those before it.
//!
//! The statistics of a block do not start from nothing, which would cost a pack of one species 5%:
//! they start as another block, some way back, left them ([`parent`]). A decoder needs that block
//! first, and one that is far enough back is long finished.
//!
//! When decoding, threads take the blocks in order, and one that copies from a block that is still
//! being decoded waits until that one has come far enough ([`super::shared`]).

use super::matcher::{self, Index, ParseStats, Scope, Spare};
use super::shared::Shared;
use super::*;
use std::collections::HashMap;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Mutex, OnceLock};

/// The most pieces parsed side by side: those of one genome see nothing of each other.
const STEP_PIECES: usize = 16;

/// The most blocks a stream may have statistics start from (see [`parent`]: their number is about
/// the logarithm of that of the steps). A decoder keeps 200 KB for each.
pub(super) const MAX_SOURCES: usize = 64;

/// Consecutive blocks whose statistics start alike: from those of the block `source` when it was
/// done, or from nothing.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Run {
    pub blocks: usize,
    pub source: Option<usize>,
}

/// Cut genomes, `ends` being where in the symbols each ends, into pieces of about `piece` symbols.
/// Returns where each piece begins, and how many are parsed side by side at a time.
pub(super) fn cut(start: usize, ends: &[usize], piece: usize) -> (Vec<usize>, Vec<usize>) {
    let piece = piece.max(1);
    // genomes, or small ones put together
    let mut parts: Vec<(usize, usize)> = Vec::new();
    let mut from = start;
    for &end in ends {
        match parts.last_mut() {
            _ if end == from => {}
            Some(last) if end - last.0 <= piece => last.1 = end,
            _ => parts.push((from, end)),
        }
        from = end;
    }
    let (mut starts, mut steps) = (Vec::new(), Vec::new());
    for (a, e) in parts {
        let n = ((e - a + piece / 2) / piece).max(1);
        starts.extend((0..n).map(|i| a + ((e - a) as u128 * i as u128 / n as u128) as usize));
        let s = n.div_ceil(STEP_PIECES);
        steps.extend((0..s).map(|i| n * (i + 1) / s - n * i / s));
    }
    if starts.is_empty() {
        // a stream has a block, if an empty one
        (starts, steps) = (vec![start], vec![1]);
    }
    (starts, steps)
}

/// The step whose first block the blocks of step `s` have their statistics from: between half way
/// back and the beginning, at one of few places.
fn parent(s: usize) -> Option<usize> {
    match s {
        0 => None,
        1 => Some(0),
        s => Some(1 << (s - 1).ilog2()),
    }
}

/// The blocks of `syms` from `starts[0]` on, coded; what comes before is a reference.
pub(super) fn encode(syms: &[u8], starts: &[usize], steps: &[usize], p: &MatchParams) -> (Vec<Vec<u8>>, Vec<Run>, ParseStats, [f64; 8]) {
    let mut idx = Index::new(syms.len(), p.step as usize, p.slots.max(1));
    if starts[0] > 0 {
        idx.insert_spans(syms, p, &[(0, starts[0])]);
    }
    let spans: Vec<(usize, usize)> = starts.iter().enumerate().map(|(b, &a)| (a, starts.get(b + 1).copied().unwrap_or(syms.len()))).collect();
    let spare = Spare::new(spans.iter().map(|&(a, e)| e - a).max().unwrap_or(0), p);
    let mut coded = Vec::with_capacity(spans.len());
    let mut runs: Vec<Run> = Vec::new();
    // the statistics that later steps start from, by step, and the first block of each such step
    let mut kept: HashMap<usize, (Models, usize)> = HashMap::new();
    let mut st = ParseStats::default();
    let mut cost = [0f64; 8];
    let mut first = 0;
    for (s, &n) in steps.iter().enumerate() {
        let spans = &spans[first..first + n];
        let from = parent(s).map(|q| &kept[&q]);
        let run = Run { blocks: n, source: from.map(|f| f.1) };
        match runs.last_mut() {
            Some(last) if last.source == run.source => last.blocks += n,
            _ => runs.push(run),
        }
        let done = matcher::parse_apart(syms, p, &idx, &spare, spans, |i, tokens| {
            let mut m = from.map_or_else(Models::new, |f| f.0.clone());
            // a decoder reads the block as one that may copy from everything before it
            let (bytes, cost) = encode_block(syms, &mut tokens.iter(), p, spans[i].0, spans[i].1, Scope::default(), &mut m);
            (bytes, cost, (i == 0).then_some(m))
        });
        for ((bytes, c, m), parsed) in done {
            if let Some(m) = m.filter(|_| s == 0 || s.is_power_of_two()) {
                kept.insert(s, (m, first));
            }
            coded.push(bytes);
            st.add(&parsed);
            cost.iter_mut().zip(c).for_each(|(a, x)| *a += x);
        }
        first += n;
        if first < starts.len() {
            idx.insert_spans(syms, p, spans);
        }
    }
    (coded, runs, st, cost)
}

impl GseqStream<'_> {
    /// The block whose final statistics block `b` starts from.
    fn source(&self, b: usize) -> Option<usize> {
        self.sources.get(self.sources.partition_point(|&(first, _)| first <= b).checked_sub(1)?)?.1
    }

    /// Decode `blocks` into `buf`, which holds the symbols from the reference's first on, each up to
    /// the position given with it. They are in order, and all that they copy from are among them.
    pub(super) fn decode_blocks(&self, buf: &mut [u8], blocks: &[(usize, usize)]) -> Result<()> {
        let alone = |b: usize| self.source(b).is_none();
        if let (&[(b, stop)], true) = (blocks, blocks.iter().all(|x| alone(x.0))) {
            return self.decode_block(b, buf, stop);
        }
        let kept: HashMap<usize, OnceLock<Models>> = blocks.iter().filter_map(|&(b, _)| Some((self.source(b)?, OnceLock::new()))).collect();
        /// Whatever happens to a block, those that wait for its statistics get some.
        struct Keep<'a>(Option<&'a OnceLock<Models>>);
        impl Drop for Keep<'_> {
            fn drop(&mut self) {
                if let Some(k) = self.0 {
                    k.get_or_init(Models::new);
                }
            }
        }
        let shared = Shared::new(buf, &self.blocks.starts, blocks.iter().map(|&(b, _)| b));
        let failed = AtomicBool::new(false);
        // the first block that fails is told of: others may fail because of it
        let error: Mutex<Option<(usize, anyhow::Error)>> = Mutex::new(None);
        crate::share::out(blocks.len(), |i| {
            let (b, stop) = blocks[i];
            let _keep = Keep(kept.get(&b));
            let scope = self.blocks.scope(b);
            let mut out = shared.block(b, stop, if self.anchored() { self.blocks.anchor_end } else { usize::MAX });
            if failed.load(Ordering::Relaxed) {
                return;
            }
            let mut m = self.source(b).map_or_else(Models::new, |s| kept[&s].wait().clone());
            let (o, l) = self.spans[b];
            match decode_symbols(&self.data[o..o + l], &mut out, self.blocks.starts[b], self.block_end(b), stop, scope, self.mins, &mut m) {
                Ok(()) => {
                    if let Some(k) = kept.get(&b) {
                        let _ = k.set(m);
                    }
                }
                Err(e) => {
                    failed.store(true, Ordering::Relaxed);
                    let mut first = error.lock().unwrap_or_else(|e| e.into_inner());
                    if first.as_ref().is_none_or(|f| b < f.0) {
                        *first = Some((b, e));
                    }
                }
            }
        });
        error.into_inner().unwrap_or_else(|e| e.into_inner()).map_or(Ok(()), |(_, e)| Err(e))
    }
}

/// [`to_ascii`] on the threads that are free.
pub(super) fn to_ascii_shared(buf: &mut [u8]) {
    const PART: usize = 4 << 20;
    crate::share::each(buf.chunks_mut(PART), |_, part| to_ascii(part));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn genomes_are_cut_into_pieces() {
        // small genomes together, empty ones left out, a large one in pieces, the next on its own
        assert_eq!(cut(7, &[10, 10, 50, 107, 117, 367, 380], 100), (vec![7, 107, 117, 200, 283, 367], vec![1, 1, 3, 1]));
        assert_eq!(cut(0, &[], 100), (vec![0], vec![1]));
        assert_eq!(cut(5, &[5, 5], 100), (vec![5], vec![1]));
        // a very long one, a number of pieces at a time
        let (starts, steps) = cut(0, &[4_000], 100);
        assert_eq!((starts.len(), steps), (40, vec![13, 13, 14]));
        assert!(starts.windows(2).all(|w| w[1] - w[0] == 100));
        assert_eq!(cut(0, &[3], 0).0, [0, 1, 2]);
    }

    /// The statistics a step starts from are of an earlier step, and of one of few.
    #[test]
    fn statistics_come_from_few_steps() {
        let mut sources = std::collections::HashSet::new();
        for s in 1..100_000 {
            let q = parent(s).unwrap();
            assert!(q < s && (q == 0 || q.is_power_of_two()));
            sources.insert(q);
        }
        assert!(parent(0).is_none() && sources.len() + 1 < MAX_SOURCES / 2);
    }
}
