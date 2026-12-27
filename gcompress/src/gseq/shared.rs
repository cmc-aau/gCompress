//! One symbol buffer that several threads fill, each a block of its own, while they read what the
//! others have finished.
//!
//! This is one of the few places where gCompress uses `unsafe` (`docs/DESIGN.md` §19.8): a thread
//! writes to a part of the buffer while others read parts next to it, which safe Rust has no way to
//! say. What makes it sound is checked here, not left to the decoder, so that no stream, however
//! damaged, can break it:
//!
//! - A block has one [`Block`], ever, and only that writes to the block's symbols, front to back.
//! - Symbols of another block are read only once its progress, stored with `Release` after they were
//!   written and loaded here with `Acquire`, has passed them. They are not written again.
//! - Every read and write is checked against these limits, whatever was asked for.
#![allow(unsafe_code)]

use crate::share::pause;
use std::marker::PhantomData;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

/// A block says how far it is each time it has decoded about this many symbols.
const TELL: usize = 4096;

/// Nothing is written to the block any more, whether all of it was decoded or not.
const FINISHED: usize = usize::MAX;

/// How far a block is decoded, on a cache line of its own.
#[repr(align(128))]
struct Progress {
    upto: AtomicUsize,
    taken: AtomicBool,
}

/// A buffer whose blocks are decoded side by side.
pub(super) struct Shared<'a> {
    ptr: *mut u8,
    len: usize,
    starts: &'a [usize],
    progress: Vec<Progress>,
    buf: PhantomData<&'a mut [u8]>,
}

// SAFETY: the buffer is lent out for writing for as long as this lives, and is reached only through
// `Block`, which keeps to the rules above.
unsafe impl Sync for Shared<'_> {}

impl<'a> Shared<'a> {
    /// `buf` with blocks that begin at `starts` (in order), of which `decode` says which will be
    /// decoded. The others, and what comes before the first block, are there to be read as they are.
    pub fn new(buf: &'a mut [u8], starts: &'a [usize], decode: impl IntoIterator<Item = usize>) -> Self {
        assert!(starts.windows(2).all(|w| w[0] <= w[1]));
        let mut progress: Vec<Progress> = starts.iter().map(|_| Progress { upto: AtomicUsize::new(FINISHED), taken: AtomicBool::new(true) }).collect();
        for b in decode {
            progress[b] = Progress { upto: AtomicUsize::new(starts[b]), taken: AtomicBool::new(false) };
        }
        Shared { ptr: buf.as_mut_ptr(), len: buf.len(), starts, progress, buf: PhantomData }
    }

    fn end(&self, b: usize) -> usize {
        self.starts.get(b + 1).copied().unwrap_or(self.len).min(self.len)
    }

    /// Block `b`, to be decoded up to `stop`. Symbols of earlier blocks can be read before `limit`.
    /// Whoever reads them may have to wait for the blocks they are in, so those must be under way:
    /// blocks are taken in order.
    pub fn block(&self, b: usize, stop: usize, limit: usize) -> Block<'_> {
        assert!(!self.progress[b].taken.swap(true, Ordering::Relaxed), "a block is decoded once");
        let start = self.starts[b];
        Block { of: self, b, start, stop: stop.min(self.end(b)), limit: limit.min(start), pos: start, told: start, ready: (0, 0), finished: 0 }
    }
}

/// One block while it is decoded. When it is dropped, nothing waits for it any more.
pub(super) struct Block<'s> {
    of: &'s Shared<'s>,
    b: usize,
    start: usize,
    stop: usize,
    limit: usize,
    /// everything in the block before this is written
    pos: usize,
    told: usize,
    /// symbols of earlier blocks known to be decoded
    ready: (usize, usize),
    /// how many blocks from the first one on are known to be finished
    finished: usize,
}

impl Drop for Block<'_> {
    fn drop(&mut self) {
        self.of.progress[self.b].upto.store(FINISHED, Ordering::Release);
    }
}

impl Block<'_> {
    #[inline(always)]
    fn readable(&self, lo: usize, hi: usize) -> bool {
        // in the earlier blocks, in this one, or from the end of those into this one
        lo <= hi && ((lo >= self.ready.0 && hi <= self.ready.1) || (hi <= self.pos && (lo >= self.start || (lo >= self.ready.0 && self.ready.1 == self.start))))
    }

    /// Wait until those of the symbols `[lo, hi)` that lie in earlier blocks are decoded.
    #[inline(always)]
    pub fn want(&mut self, lo: usize, hi: usize) {
        let hi = hi.min(self.limit);
        if lo < hi && (lo < self.ready.0 || hi > self.ready.1) {
            self.wait_for(lo, hi);
        }
    }

    #[cold]
    #[inline(never)]
    fn wait_for(&mut self, lo: usize, hi: usize) {
        let of = self.of;
        while self.finished < self.b && of.progress[self.finished].upto.load(Ordering::Acquire) == FINISHED {
            self.finished += 1;
        }
        let all = of.starts[self.finished].min(self.start);
        if hi <= all {
            self.ready = (0, all);
            return;
        }
        // what comes before the first block was there from the start
        let mut b = of.starts.partition_point(|&s| s <= lo).saturating_sub(1);
        let from = if lo < of.starts[0] { 0 } else { of.starts[b] };
        loop {
            let end = of.end(b);
            let mut upto = of.progress[b].upto.load(Ordering::Acquire);
            if upto < hi.min(end) {
                // others may be waiting for this block in turn
                self.tell();
                let mut turn = 0;
                while upto < hi.min(end) {
                    pause(&mut turn);
                    upto = of.progress[b].upto.load(Ordering::Acquire);
                }
            }
            self.ready = (from, upto.min(end));
            if hi <= end {
                return;
            }
            b += 1;
        }
    }

    #[inline(always)]
    fn tell(&mut self) {
        self.told = self.pos;
        self.of.progress[self.b].upto.store(self.pos, Ordering::Release);
    }

    #[inline(always)]
    pub fn tell_sometimes(&mut self) {
        if self.pos - self.told >= TELL {
            self.tell();
        }
    }

    /// The symbol at `i`, which must be in this block or have been asked for with [`Self::want`].
    #[inline(always)]
    pub fn get(&self, i: usize) -> u8 {
        assert!((i >= self.ready.0 && i < self.ready.1) || (i >= self.start && i < self.pos), "a symbol that may not be decoded yet");
        // SAFETY: decoded, by this thread or by one whose progress was seen to pass it, and `i` is
        // in the buffer because `ready` and `pos` never go beyond it
        unsafe { *self.of.ptr.add(i) }
    }

    /// Write the block's next symbol.
    #[inline(always)]
    pub fn put(&mut self, sym: u8) {
        assert!(self.pos < self.stop);
        // SAFETY: in the buffer, in this block, and not passed by its progress: nobody else uses it
        unsafe { *self.of.ptr.add(self.pos) = sym };
        self.pos += 1;
    }

    /// The block's next `len` symbols are those from `r` on, some of which they may be themselves.
    /// `false` if they cannot be.
    pub fn copy(&mut self, r: usize, len: usize) -> bool {
        self.want(r, r.saturating_add(len));
        if len > self.stop - self.pos || r >= self.pos || !self.readable(r, (r + len).min(self.pos)) {
            return false;
        }
        let ptr = self.of.ptr;
        if r + len <= self.pos {
            // SAFETY: the source is decoded (checked above) and the target, which begins where it
            // ends or later, is the next part of this block
            unsafe { std::ptr::copy_nonoverlapping(ptr.add(r), ptr.add(self.pos), len) };
        } else {
            for j in 0..len {
                // SAFETY: as above, and `r + j` is before the position written to
                unsafe { *ptr.add(self.pos + j) = *ptr.add(r + j) };
            }
        }
        self.pos += len;
        true
    }

    /// The block's next `len` symbols are the complements of `r`, `r - 1` and so on.
    pub fn copy_rc(&mut self, r: usize, len: usize) -> bool {
        if len > self.stop - self.pos || r >= self.pos || len > r + 1 {
            return false;
        }
        let lo = r + 1 - len;
        self.want(lo, r + 1);
        if !self.readable(lo, r + 1) {
            return false;
        }
        // SAFETY: as in `copy`; the source ends before the target begins
        let (src, dst) = unsafe { (std::slice::from_raw_parts(self.of.ptr.add(lo), len), std::slice::from_raw_parts_mut(self.of.ptr.add(self.pos), len)) };
        for (d, &x) in dst.iter_mut().zip(src.iter().rev()) {
            *d = 3 - x;
        }
        self.pos += len;
        true
    }

    pub fn pos(&self) -> usize {
        self.pos
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What a block may read and write is checked, whatever it is asked for.
    #[test]
    fn a_block_keeps_to_its_limits() {
        let mut buf = vec![1u8; 40];
        let starts = [10usize, 20, 30];
        let sh = Shared::new(&mut buf, &starts, [1, 2]);
        let mut b = sh.block(1, 25, 20);
        // before its first symbol there is nothing of the block to copy, and it does not reach beyond its stop
        assert!(!b.copy(20, 1) && !b.copy(5, 6) && !b.copy_rc(3, 5) && !b.copy_rc(20, 1) && !b.copy(usize::MAX, 2));
        // from before the first block into one that is not decoded here, then its own symbols
        assert!(b.copy(9, 2) && b.copy_rc(21, 1) && b.pos() == 23);
        assert_eq!((b.get(9), b.get(22)), (1, 2));
        b.put(3);
        assert!(b.copy(23, 1) && b.pos() == 25 && !b.copy(9, 1));
        drop(b);
        let mut c = sh.block(2, 40, 30);
        assert!(c.copy(18, 5) && c.copy_rc(24, 2) && c.copy(33, 3));
        drop(c);
        assert_eq!(buf[20..], [1, 1, 2, 3, 3, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 0, 0, 1, 2, 0]);
    }

    #[test]
    #[should_panic(expected = "may not be decoded yet")]
    fn a_symbol_not_decoded_is_not_read() {
        let mut buf = vec![0u8; 20];
        let sh = Shared::new(&mut buf, &[0, 10], [0, 1]);
        sh.block(1, 20, 10).get(5);
    }

    #[test]
    #[should_panic(expected = "decoded once")]
    fn a_block_is_taken_once() {
        let mut buf = vec![0u8; 20];
        let sh = Shared::new(&mut buf, &[0, 10], [0, 1]);
        drop(sh.block(1, 20, 10));
        sh.block(1, 20, 10);
    }
}
