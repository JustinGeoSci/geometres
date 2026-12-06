// src/ops/distance/keys.rs

//! Order keys for the `f64` distances: selecting the nearest or farthest
//! pair without taking a square root per pair.
//!
//! # What a key is
//!
//! The `f64` distance of a pair is `norm(dx, dy) = √s / scale`, where
//! `scale` is one of `2⁻⁶⁰⁰`, `1`, and `2⁶⁰⁰`, chosen from the larger of
//! `|dx|` and `|dy|`, and `s = x² + y²` is computed from the exactly
//! prescaled `x = dx·scale` and `y = dy·scale`. The prescale keeps `s`
//! positive and normal for every finite nonzero difference: with `m` the
//! scaled larger component, `m²` lies in about `[2⁻⁹⁴⁸, 2¹⁰²⁰)`, and
//! `s ∈ [m², 2m²]`.
//!
//! The key of the pair is the integer
//!
//! ```text
//! key = bits(s) + shift · 2⁵²,   shift = +1200, 0, −1200  for  scale = 2⁻⁶⁰⁰, 1, 2⁶⁰⁰
//! ```
//!
//! held in an `i128`, with `KEY_ZERO = i128::MIN` for a zero difference and
//! `KEY_INF = i128::MAX` for a non-finite one.
//!
//! # Why keys order exactly as the distances
//!
//! - **Keys order as `s / scale²`.** The bits of a positive normal `f64`,
//!   read as an integer, are `(e + 1023)·2⁵² + mantissa`, which increases
//!   with the value. Adding `shift·2⁵²` adds `shift` to the exponent field
//!   and leaves the mantissa alone, so it multiplies the represented value
//!   by `2^shift` exactly, on an exponent scale that is allowed to run past
//!   the `f64` range. `s·2^shift` is `s / scale²`: the squared distance as
//!   computed, put back on one common scale with no rounding.
//! - **The distance is a monotone function of `s / scale²`.** It is
//!   `fl(√s) / scale`. The square root is correctly rounded, hence
//!   monotone, and dividing by a power of two is exact while the result is
//!   normal, so in the normal range the distance is `fl(√(s / scale²))`:
//!   multiplying by `2^k` commutes with rounding to nearest when neither
//!   side leaves the normal range. A subnormal distance needs
//!   `s / scale² < 2⁻²⁰⁴⁴`, which only the `2⁶⁰⁰` class reaches, and inside
//!   one class `fl(fl(√s)·2⁻⁶⁰⁰)` is a composition of monotone roundings.
//!   Every subnormal distance is below every normal one.
//!
//! So `key₁ < key₂` implies `distance₁ ≤ distance₂`: the pair with the least
//! key has the least distance, and [`Key::finish`] of the least key is the
//! `fminimum` of the distances, bit for bit. The same holds for maxima and
//! for any min/max composition of them, such as the discrete Fréchet
//! program. Equal distances can have different keys (many `s` share one
//! rounded root); that never changes a selected value, only, possibly, which
//! of several equally distant pairs a tie-sensitive search remembers.
//!
//! # Finishing a key
//!
//! [`Key::finish`] recovers the distance from the key alone. It reads the
//! key in the class whose `s` is a normal `f64`: the `1` class when the
//! key lies in `[2⁵², 2047·2⁵²)`, the `2⁶⁰⁰` class below that range, and
//! the `2⁻⁶⁰⁰` class above it. A key of the `2⁻⁶⁰⁰` class can fall inside
//! the `1` range (and one of the `2⁶⁰⁰` class too). Read in the `1` class,
//! it gives `fl(√(s·2^shift))`, which is the original
//! `fl(√s)·2^(shift/2)`, because both results are normal there (a key in
//! the `1` range has `s / scale² ≥ 2⁻¹⁰²²`, a root of at least `2⁻⁵¹¹`)
//! and scaling commutes with rounding. So `finish(norm_key(dx, dy))` is
//! `norm(dx, dy)` bit for bit, whatever class computed it.

use crate::types::Coord2d;
use elementa::f64::{fabs, fmaximum, ldexp, next_up, sqrt};

use super::Element;

/// The prescale thresholds and factors, each an exact power of two:
/// `ldexp(1.0, n)` is exact for every `n` in `[-1022, 1023]`.
const TWO_P510: f64 = ldexp(1.0, 510);
const TWO_M511: f64 = ldexp(1.0, -511);
const TWO_P600: f64 = ldexp(1.0, 600);
const TWO_M600: f64 = ldexp(1.0, -600);

/// The exponent shift of the `2⁻⁶⁰⁰` class, in units of `2⁵²`.
const SHIFT: i128 = 1200 << 52;
/// The first key of the `1` class's normal range: the bits of `2⁻¹⁰²²`.
const NORMAL_LO: i128 = 1 << 52;
/// One past the last: the bits of `+∞`.
const NORMAL_HI: i128 = 0x7FF << 52;

/// An order key of an `f64` distance (module documentation). Comparing two
/// keys compares the distances they finish to, with ties possible only
/// among equal distances.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct Key(i128);

impl Key {
    /// The key of a zero distance, below every other key.
    pub(crate) const ZERO: Key = Key(i128::MIN);
    /// The key of a distance that overflowed, above every other key.
    pub(crate) const INF: Key = Key(i128::MAX);

    /// The `f64` distance this key stands for: `norm` of the difference
    /// that produced it, bit for bit (module documentation).
    #[must_use]
    pub(crate) fn finish(self) -> f64 {
        match self.0 {
            i128::MIN => 0.0,
            i128::MAX => f64::INFINITY,
            k if k >= NORMAL_HI => sqrt(s_of(k - SHIFT)) / TWO_M600,
            k if k >= NORMAL_LO => sqrt(s_of(k)),
            k => sqrt(s_of(k + SHIFT)) / TWO_P600,
        }
    }

    /// An `f64` at least [`Self::finish`], without the square root: for the
    /// pruning radius, which may overstate but never understate.
    ///
    /// With `s = f·2^(2j)`, `f ∈ [1, 4)`, the root is `√f · 2^j`. The table
    /// holds, for each of 128 intervals of `f`, a value at least the root
    /// of the interval's upper end (`next_up` of a correctly rounded root),
    /// so the entry times `2^j` is an `f64` at least `√s`, and hence at
    /// least `fl(√s)`. Multiplying by `2^j` and dividing by `scale` are
    /// exact while the result is normal; outside that range the function
    /// returns the exact [`Self::finish`] instead. The entries overstate the
    /// root by under 0.8%.
    #[must_use]
    pub(crate) fn root_at_least(self) -> f64 {
        let (k, scale) = match self.0 {
            i128::MIN => return 0.0,
            i128::MAX => return f64::INFINITY,
            k if k >= NORMAL_HI => (k - SHIFT, TWO_M600),
            k if k >= NORMAL_LO => (k, 1.0),
            _ => return self.finish(),
        };
        let bits = bits_of(k);
        let e = exponent_of(bits);
        // `f`'s interval: the parity of the exponent picks `[1, 2)` or
        // `[2, 4)`, and the top six mantissa bits pick one of 64 pieces.
        let index = (usize::from(e & 1 == 1) << 6) | top_six(bits);
        // `j` lies in [-511, 510] for the `1` class and in [-90, 424] for the
        // `2⁻⁶⁰⁰` class, so `ldexp` is exact; the division by `2⁻⁶⁰⁰` can
        // only overflow, to `+∞`, which a caller treats as an unpruned scan.
        let j = e.div_euclid(2);
        ldexp(ROOT_TABLE[index], j) / scale
    }
}

/// The `f64` whose bits are `k`, a key already moved into the normal range.
fn s_of(k: i128) -> f64 {
    f64::from_bits(bits_of(k))
}

/// `k` as `u64` bits; `k` lies in `[2⁵², 2047·2⁵²)` by the callers' match.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "the callers pass only keys in the normal range, which fit in 63 bits"
)]
fn bits_of(k: i128) -> u64 {
    k as u64
}

/// The unbiased exponent of a positive normal `f64` given by its bits.
fn exponent_of(bits: u64) -> i32 {
    ((bits >> 52) as i32) - 1023
}

/// The top six mantissa bits of an `f64` given by its bits.
fn top_six(bits: u64) -> usize {
    ((bits >> 46) & 0x3F) as usize
}

/// `ROOT_TABLE[i]` for `i < 64` is at least `√(1 + (i + 1)/64)`, and for
/// `i ≥ 64` at least `√(2·(1 + (i − 63)/64))`: `next_up` of the correctly
/// rounded root of the interval's upper end, which is exactly
/// representable. Built at compile time.
const ROOT_TABLE: [f64; 128] = root_table();

#[expect(
    clippy::cast_precision_loss,
    reason = "the piece number is below 64, exact in f64"
)]
const fn root_table() -> [f64; 128] {
    let mut t = [0.0; 128];
    let mut i = 0;
    while i < 128 {
        let piece = (i % 64) as f64;
        let base = if i < 64 { 1.0 } else { 2.0 };
        let hi = base * (1.0 + (piece + 1.0) / 64.0);
        t[i] = next_up(sqrt(hi));
        i += 1;
    }
    t
}

/// The key of the distance `‖(dx, dy)‖` (module documentation).
#[must_use]
pub(crate) fn norm_key(dx: f64, dy: f64) -> Key {
    let m = fmaximum(fabs(dx), fabs(dy));
    if m == 0.0 {
        return Key::ZERO;
    }
    if !m.is_finite() {
        return Key::INF;
    }
    let (scale, shift) = if m >= TWO_P510 {
        (TWO_M600, SHIFT)
    } else if m <= TWO_M511 {
        (TWO_P600, -SHIFT)
    } else {
        (1.0, 0)
    };
    let (x, y) = (dx * scale, dy * scale);
    let s = x * x + y * y;
    Key(i128::from(s.to_bits()) + shift)
}

/// The key of the `f64` distance from `p` to the closed segment `ab`: the
/// clamped projection, then the norm, with exactly the arithmetic of the
/// value form (the bound is in the module documentation of `distance`).
/// When the projection's products overflow, the nearer endpoint.
#[must_use]
pub(crate) fn point_segment_key(p: Coord2d, a: Coord2d, b: Coord2d) -> Key {
    let (ux, uy) = (b.x - a.x, b.y - a.y);
    let (wx, wy) = (p.x - a.x, p.y - a.y);
    let dot = wx * ux + wy * uy;
    let len2 = ux * ux + uy * uy;
    if !dot.is_finite() || !len2.is_finite() {
        return norm_key(wx, wy).min(norm_key(p.x - b.x, p.y - b.y));
    }
    if dot <= 0.0 || len2 == 0.0 {
        return norm_key(wx, wy);
    }
    if dot >= len2 {
        return norm_key(p.x - b.x, p.y - b.y);
    }
    let t = dot / len2;
    norm_key(wx - t * ux, wy - t * uy)
}

/// The key of the `f64` distance between two elements of non-intersecting
/// geometries: for two segments, the least of the four endpoint-to-segment
/// keys (step 3 of `distance`'s decomposition).
#[must_use]
#[expect(
    clippy::many_single_char_names,
    reason = "the names of the value form in `distance`, which this mirrors line for line"
)]
pub(crate) fn pair_key(a: Element, b: Element) -> Key {
    match (a, b) {
        (Element::Point(p), Element::Point(q)) => norm_key(p.x - q.x, p.y - q.y),
        (Element::Point(p), Element::Segment(s, t))
        | (Element::Segment(s, t), Element::Point(p)) => point_segment_key(p, s, t),
        (Element::Segment(a1, a2), Element::Segment(b1, b2)) => point_segment_key(a1, b1, b2)
            .min(point_segment_key(a2, b1, b2))
            .min(point_segment_key(b1, a1, a2))
            .min(point_segment_key(b2, a1, a2)),
    }
}

/// A running minimum over pair keys that keeps the finished distance of the
/// least key seen, computing a square root only when the minimum improves.
/// Its [`value`](Self::value) after any sequence of offers is the
/// `fminimum` of the offered pairs' distances, bit for bit.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Nearest {
    key: Key,
    value: f64,
}

impl Nearest {
    /// No pair offered yet: `+∞`.
    pub(crate) const fn new() -> Self {
        Self {
            key: Key::INF,
            value: f64::INFINITY,
        }
    }

    /// Offers one pair's key.
    #[inline]
    pub(crate) fn offer(&mut self, k: Key) {
        if k < self.key {
            self.key = k;
            self.value = k.finish();
        }
    }

    /// The least distance offered so far.
    #[inline]
    pub(crate) const fn value(&self) -> f64 {
        self.value
    }
}

#[cfg(test)]
mod tests;
