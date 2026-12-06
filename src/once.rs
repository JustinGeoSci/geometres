// src/once.rs

//! A value computed once and then read, for `no_std`.
//!
//! [`Once`] does what `std::sync::OnceLock` did for the simplicity verdict
//! of a prepared mask, with `core`'s atomics alone, so it needs neither
//! `std` nor `unsafe`. The verdict stays lazy because most of a small mask's
//! preparation was that check, and a mask asked only point questions never
//! needs it. (Line and ring boxes don't use it: they are computed at
//! construction and kept in plain fields, which reads faster.)
//!
//! # Why it is correct
//!
//! The value is stored as `N` 64-bit words, each loaded and stored whole,
//! plus a `ready` flag. To fill the cache a thread computes the value,
//! stores its words, then stores `ready` with `Release`. A reader loads
//! `ready` with `Acquire`; when it sees the flag set, the `Release`/`Acquire`
//! pair guarantees it also sees every word stored before the flag.
//!
//! Two threads can find the cache empty at the same time and both compute.
//! That is harmless only because of what the cache is used for: every value
//! it holds is a **pure function of data that can't change** after the value
//! owning the cache was built (a mask's parts). Both
//! threads store the same bits, word for word, so a reader never meets a mix
//! of two different results: no two different results exist.
//!
//! **That condition is the whole argument.** A cache over anything that can
//! change, or a function whose result depends on more than its owner's
//! immutable data, would break it, and must not use this type.
//!
//! # The words
//!
//! The cache needs atomic loads and stores only, never a read-modify-write.
//! Where the target has 64-bit atomics, a word is one `AtomicU64`. Where it
//! has only 32-bit ones (many 32-bit embedded targets), a word is a pair of
//! `AtomicU32`. A reader may then see the two halves at different moments,
//! but each half only ever holds the one value every writer stores, so the
//! pair still reads back whole. The pair is compiled and tested on every
//! target, and the single word on every target that has it; the target
//! decides which one the cache uses.

use core::fmt;
use core::marker::PhantomData;
#[cfg(target_has_atomic = "64")]
use core::sync::atomic::AtomicU64;
use core::sync::atomic::{AtomicU32, Ordering};

/// A type the cache can hold: a fixed number of 64-bit words, converted
/// both ways without loss.
pub(crate) trait Packed<const N: usize>: Copy {
    /// The value as `N` words.
    fn pack(self) -> [u64; N];
    /// The value back from `pack`'s words; `unpack(v.pack()) == v`, bit for
    /// bit.
    fn unpack(words: [u64; N]) -> Self;
}

/// One 64-bit word that is loaded and stored atomically.
pub(crate) trait Word {
    /// A word holding zero.
    const EMPTY: Self;
    /// The word's value.
    fn load(&self) -> u64;
    /// Sets the word's value.
    fn store(&self, v: u64);
}

// `AtomicU64` exists only where the target has 64-bit atomics.
#[cfg(target_has_atomic = "64")]
impl Word for AtomicU64 {
    const EMPTY: Self = AtomicU64::new(0);
    fn load(&self) -> u64 {
        AtomicU64::load(self, Ordering::Relaxed)
    }
    fn store(&self, v: u64) {
        AtomicU64::store(self, v, Ordering::Relaxed);
    }
}

/// A 64-bit word as two 32-bit atomics, high half first, for targets
/// without 64-bit atomics (module documentation).
#[cfg_attr(
    all(target_has_atomic = "64", not(test)),
    expect(dead_code, reason = "used only where the target lacks 64-bit atomics")
)]
pub(crate) struct Pair(AtomicU32, AtomicU32);

impl Word for Pair {
    const EMPTY: Self = Pair(AtomicU32::new(0), AtomicU32::new(0));
    fn load(&self) -> u64 {
        let hi = self.0.load(Ordering::Relaxed);
        let lo = self.1.load(Ordering::Relaxed);
        (u64::from(hi) << 32) | u64::from(lo)
    }
    #[expect(
        clippy::cast_possible_truncation,
        reason = "each half keeps exactly 32 bits of the word, by design"
    )]
    fn store(&self, v: u64) {
        self.0.store((v >> 32) as u32, Ordering::Relaxed);
        self.1.store(v as u32, Ordering::Relaxed);
    }
}

#[cfg(target_has_atomic = "64")]
type Slot = AtomicU64;
#[cfg(not(target_has_atomic = "64"))]
type Slot = Pair;

/// A `T` computed at most once per racing thread, then read (module
/// documentation).
pub(crate) type Once<T, const N: usize> = Cache<T, Slot, N>;

/// The cache over a given word type; [`Once`] picks the target's.
pub(crate) struct Cache<T, W, const N: usize> {
    ready: AtomicU32,
    words: [W; N],
    held: PhantomData<T>,
}

impl<T: Packed<N>, W: Word, const N: usize> Cache<T, W, N> {
    /// An empty cache.
    pub(crate) const fn new() -> Self {
        Self {
            ready: AtomicU32::new(0),
            words: [const { W::EMPTY }; N],
            held: PhantomData,
        }
    }

    /// The cached value, if one has been published.
    pub(crate) fn get(&self) -> Option<T> {
        if self.ready.load(Ordering::Acquire) == 0 {
            return None;
        }
        Some(T::unpack(core::array::from_fn(|i| self.words[i].load())))
    }

    /// The cached value, computing it with `f` first if none is published.
    /// `f` must be a pure function of data that can't change after `self`'s
    /// owner was built (module documentation).
    pub(crate) fn get_or_init(&self, f: impl FnOnce() -> T) -> T {
        if let Some(v) = self.get() {
            return v;
        }
        let v = f();
        self.publish(v);
        v
    }

    fn publish(&self, v: T) {
        for (slot, w) in self.words.iter().zip(v.pack()) {
            slot.store(w);
        }
        self.ready.store(1, Ordering::Release);
    }
}

impl<T: Packed<N>, W: Word, const N: usize> Clone for Cache<T, W, N> {
    /// A clone keeps a published value, as `OnceLock`'s does.
    fn clone(&self) -> Self {
        let c = Self::new();
        if let Some(v) = self.get() {
            c.publish(v);
        }
        c
    }
}

impl<T: Packed<N> + fmt::Debug, W: Word, const N: usize> fmt::Debug for Cache<T, W, N> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.get() {
            Some(v) => f.debug_tuple("Once").field(&v).finish(),
            None => f.write_str("Once(<unset>)"),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::sync::atomic::AtomicUsize;

    /// Four words, each with both halves set.
    #[derive(Clone, Copy, Debug, PartialEq)]
    struct Four([u64; 4]);

    impl Packed<4> for Four {
        fn pack(self) -> [u64; 4] {
            self.0
        }
        fn unpack(w: [u64; 4]) -> Self {
            Four(w)
        }
    }

    const VALUE: Four = Four([0x0123_4567_89ab_cdef, u64::MAX, 0, 0x8000_0000_0000_0001]);

    /// Computed once, read back, cloned with the value; an empty cache
    /// clones empty.
    fn publishes_once<W: Word>() {
        let calls = AtomicUsize::new(0);
        let c: Cache<Four, W, 4> = Cache::new();
        assert_eq!(c.get(), None);
        let f = || {
            calls.fetch_add(1, Ordering::Relaxed);
            VALUE
        };
        assert_eq!(c.get_or_init(f), VALUE);
        assert_eq!(c.get_or_init(f), VALUE);
        assert_eq!(calls.load(Ordering::Relaxed), 1);
        assert_eq!(c.clone().get(), Some(VALUE));
        assert_eq!(Cache::<Four, W, 4>::new().clone().get(), None);
        assert_eq!(
            std::format!("{:?}", Cache::<Four, W, 4>::new()),
            "Once(<unset>)"
        );
    }

    /// Both word types where the target has both: the one it uses and the
    /// other.
    #[test]
    fn publishes_once_and_reads_back() {
        #[cfg(target_has_atomic = "64")]
        publishes_once::<AtomicU64>();
        publishes_once::<Pair>();
    }

    /// Eight threads fill one cache at once, through a barrier, many times
    /// over: every thread reads the value the function gives.
    fn racing<W: Word + Sync>() {
        for _ in 0..1_000 {
            let c: Cache<Four, W, 4> = Cache::new();
            let gate = std::sync::Barrier::new(8);
            std::thread::scope(|s| {
                for _ in 0..8 {
                    s.spawn(|| {
                        gate.wait();
                        assert_eq!(c.get_or_init(|| VALUE), VALUE);
                        assert_eq!(c.get(), Some(VALUE));
                    });
                }
            });
        }
    }

    /// Both word types where the target has both.
    #[test]
    fn racing_initializers_agree() {
        #[cfg(target_has_atomic = "64")]
        racing::<AtomicU64>();
        racing::<Pair>();
    }
}
