//! Work that one thread shares with those of the pool that have nothing else to do.
//!
//! A thread that waits in one of rayon's own parallel loops takes up other work of the pool
//! meanwhile. Where the loop is one of many short steps in a pack, and the other work a part of
//! another pack or all of one, the pack waits for that each time, and stays in memory. Here a thread
//! works on its own loop only, and then waits for those that helped it to finish their last part.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::OnceLock;

/// Threads that work on one loop: more would mostly wait for each other.
pub const MOST: usize = 16;

/// Do `work(0)`, `work(1)` and so on up to `n`, begun in this order, on this thread and on up to
/// [`MOST`] in all.
pub fn out(n: usize, work: impl Fn(usize) + Sync) {
    struct Leave<'a>(&'a AtomicUsize);
    impl Drop for Leave<'_> {
        fn drop(&mut self) {
            self.0.fetch_sub(1, Ordering::Release);
        }
    }
    let (next, helping) = (AtomicUsize::new(0), AtomicUsize::new(0));
    let some = || loop {
        let i = next.fetch_add(1, Ordering::Relaxed);
        if i >= n {
            return;
        }
        work(i);
    };
    let helpers = if n > 1 { rayon::current_num_threads().min(MOST).min(n) - 1 } else { 0 };
    if helpers == 0 {
        return some();
    }
    rayon::in_place_scope(|s| {
        for _ in 0..helpers {
            s.spawn(|_| {
                helping.fetch_add(1, Ordering::SeqCst);
                let _leave = Leave(&helping);
                some();
            });
        }
        some();
        // those that have not started have nothing to do any more; the others are about to end
        let mut turn = 0;
        while helping.load(Ordering::SeqCst) > 0 {
            pause(&mut turn);
        }
    });
}

/// As [`out`], with what each part gives, in order.
pub fn map<R: Send + Sync>(n: usize, work: impl Fn(usize) -> R + Sync) -> Vec<R> {
    let done: Vec<OnceLock<R>> = (0..n).map(|_| OnceLock::new()).collect();
    out(n, |i| {
        let _ = done[i].set(work(i));
    });
    // a part that panicked has been passed on by now
    done.into_iter().map(|r| r.into_inner().expect("every part is done")).collect()
}

/// As [`out`] for parts of something that is written to: each is handed over once.
pub fn each<T: Send>(parts: impl Iterator<Item = T>, work: impl Fn(usize, T) + Sync) {
    let parts: Vec<std::sync::Mutex<Option<T>>> = parts.map(|p| std::sync::Mutex::new(Some(p))).collect();
    out(parts.len(), |i| {
        let part = parts[i].lock().unwrap_or_else(|e| e.into_inner()).take();
        if let Some(part) = part {
            work(i, part);
        }
    });
}

/// Wait a little, longer the more often it was done: another thread is about to get there.
pub fn pause(turn: &mut u32) {
    *turn += 1;
    match *turn {
        0..=100 => std::hint::spin_loop(),
        101..=300 => std::thread::yield_now(),
        _ => std::thread::sleep(std::time::Duration::from_micros(50)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_part_is_done_once() {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        for n in [0, 1, 3, 1000] {
            let work = || {
                assert_eq!(map(n, |i| 2 * i), (0..n).map(|i| 2 * i).collect::<Vec<_>>());
                let mut v = vec![0usize; n];
                each(v.chunks_mut(7), |i, part| part.iter_mut().enumerate().for_each(|(j, x)| *x += 7 * i + j));
                assert!(v.iter().enumerate().all(|(i, &x)| x == i));
            };
            work();
            pool.install(work);
        }
    }

    /// Loops within loops, on fewer threads than there are loops at a time.
    #[test]
    fn loops_in_loops() {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build().unwrap();
        let sums = pool.install(|| map(20, |a| map(20, |b| map(10, |c| a * b * c).iter().sum::<usize>()).iter().sum::<usize>()));
        assert_eq!(sums.iter().sum::<usize>(), 190 * 190 * 45);
    }

    /// A part that panics ends the loop with that panic; nothing waits for it for ever.
    #[test]
    fn a_panic_is_passed_on() {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        for bad in [0, 50, 99] {
            let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                pool.install(|| {
                    out(100, |i| {
                        std::thread::sleep(std::time::Duration::from_micros(100));
                        if i == bad {
                            std::panic::resume_unwind(Box::new("a part"));
                        }
                    })
                })
            }));
            assert!(r.is_err());
        }
    }
}
