//! A cache prefetch: one of the few places where gCompress uses `unsafe` (others start the AVX2
//! code of [`crate::md5mb`] and [`crate::order`] once the CPU is known to have AVX2, or let threads fill one buffer). Stable Rust has no safe
//! prefetch, and the codec's table lookups are 31–50% slower to encode and up to 17% slower to
//! decode without one (`docs/DESIGN.md` §19.8).

/// Ask the CPU to bring element `i` of `table` into its caches. Only a hint: nothing is read
/// that the program sees, an index past the end does no harm, and on other architectures it
/// does nothing.
#[inline(always)]
pub fn prefetch<T>(table: &[T], i: usize) {
    let p = table.as_ptr().wrapping_add(i);
    #[cfg(target_arch = "x86_64")]
    #[allow(unsafe_code)]
    // SAFETY: a prefetch cannot fault, whatever the address, and changes no state the program
    // can observe.
    unsafe {
        use std::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};
        _mm_prefetch(p as *const i8, _MM_HINT_T0);
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = p;
}
