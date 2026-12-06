// src/minmax.rs

//! Selections between two `f64` values, bit for bit those of `elementa`'s
//! `fmin`, `fmax`, `fminimum`, and `fmaximum`, with a fast path.
//!
//! `elementa` orders values by their bit patterns: it moves both operands
//! to integer registers, tests each for NaN and maps each to an order key.
//! That decides every case, ties between `-0.0` and `0.0` and NaNs
//! included, but in the crate's inner loops (the Fréchet and Hausdorff
//! dynamic programs, the exact kernel's box screens) it costs several times
//! a float comparison.
//!
//! Each function here settles three cases itself and passes the rest to
//! `elementa`:
//!
//! 1. **`x < y` or `y < x`.** Neither operand is NaN, and the lesser one
//!    precedes the other in IEEE 754's total order, which `elementa`'s
//!    order key preserves on non-NaN values. So `elementa` would return
//!    that operand, and so does the function. The pick is written as a
//!    select on the comparison rather than a branch, so the compiler can
//!    use a conditional move; on unordered data a branch here is
//!    mispredicted about half the time.
//! 2. **`x == y` and `x != 0.0`.** Neither operand is NaN (a NaN equals
//!    nothing), and binary64 has one encoding for each non-zero value,
//!    infinities included, so the two operands have the same bits. Either
//!    one is `elementa`'s answer. This case matters: on surveyed parcels,
//!    where neighbors share coordinates, about two in five selections are
//!    ties, and nearly all of them are between non-zero values.
//! 3. **Everything else:** a tie between zeros (`-0.0` against `0.0`, where
//!    the sign of the answer is the whole question) or a NaN operand. These
//!    go to `elementa` unchanged, through a function kept out of line and
//!    marked cold, so the rare case doesn't grow every inner loop that
//!    selects.
//!
//! So each function returns exactly `elementa`'s bits on every input, and
//! only its speed differs.
//!
//! The `bridge_` functions are the earlier form: the comparison asked by
//! branches, and every tie passed to `elementa`. They return the same bits.
//! Nothing in the library calls them; they are kept so the fast path can be
//! put back to that form by pointing the four functions at them.

#![expect(
    clippy::float_cmp,
    reason = "the tie case asks for exact equality: equal non-zero values have the same bits"
)]
#![expect(
    clippy::needless_bitwise_bool,
    reason = "`|` and `&` evaluate every comparison, so the pick stays a select and not a branch"
)]

// ===========================================================================
// The four selections
// ===========================================================================

/// `elementa::f64::fmin`, bit for bit: the lesser value, `-0.0` below
/// `0.0`, a NaN operand ignored.
#[inline]
#[must_use]
pub(crate) fn fmin(x: f64, y: f64) -> f64 {
    let lt = x < y;
    let gt = y < x;
    let pick = if lt { x } else { y };
    if lt | gt | ((x == y) & (x != 0.0)) {
        pick
    } else {
        rare_fmin(x, y)
    }
}

/// `elementa::f64::fmax`, bit for bit: the greater value, `0.0` above
/// `-0.0`, a NaN operand ignored.
#[inline]
#[must_use]
pub(crate) fn fmax(x: f64, y: f64) -> f64 {
    let lt = x < y;
    let gt = y < x;
    let pick = if gt { x } else { y };
    if lt | gt | ((x == y) & (x != 0.0)) {
        pick
    } else {
        rare_fmax(x, y)
    }
}

/// `elementa::f64::fminimum`, bit for bit: the lesser value, `-0.0` below
/// `0.0`, a NaN operand propagated.
#[inline]
#[must_use]
pub(crate) fn fminimum(x: f64, y: f64) -> f64 {
    let lt = x < y;
    let gt = y < x;
    let pick = if lt { x } else { y };
    if lt | gt | ((x == y) & (x != 0.0)) {
        pick
    } else {
        rare_fminimum(x, y)
    }
}

/// `elementa::f64::fmaximum`, bit for bit: the greater value, `0.0` above
/// `-0.0`, a NaN operand propagated.
#[inline]
#[must_use]
pub(crate) fn fmaximum(x: f64, y: f64) -> f64 {
    let lt = x < y;
    let gt = y < x;
    let pick = if gt { x } else { y };
    if lt | gt | ((x == y) & (x != 0.0)) {
        pick
    } else {
        rare_fmaximum(x, y)
    }
}

// ===========================================================================
// The rare case: a tie between zeros, or a NaN
// ===========================================================================

#[cold]
#[inline(never)]
fn rare_fmin(x: f64, y: f64) -> f64 {
    elementa::f64::fmin(x, y)
}

#[cold]
#[inline(never)]
fn rare_fmax(x: f64, y: f64) -> f64 {
    elementa::f64::fmax(x, y)
}

#[cold]
#[inline(never)]
fn rare_fminimum(x: f64, y: f64) -> f64 {
    elementa::f64::fminimum(x, y)
}

#[cold]
#[inline(never)]
fn rare_fmaximum(x: f64, y: f64) -> f64 {
    elementa::f64::fmaximum(x, y)
}

// ===========================================================================
// The earlier form, kept to revert to
// ===========================================================================

/// `elementa::f64::fmin`, bit for bit, by branches; every tie goes to
/// `elementa`.
#[cfg_attr(
    not(test),
    expect(
        dead_code,
        reason = "kept to revert the fast path to; see the module doc"
    )
)]
#[inline]
#[must_use]
pub(crate) fn bridge_fmin(x: f64, y: f64) -> f64 {
    if x < y {
        x
    } else if y < x {
        y
    } else {
        elementa::f64::fmin(x, y)
    }
}

/// `elementa::f64::fmax`, bit for bit, by branches; every tie goes to
/// `elementa`.
#[cfg_attr(
    not(test),
    expect(
        dead_code,
        reason = "kept to revert the fast path to; see the module doc"
    )
)]
#[inline]
#[must_use]
pub(crate) fn bridge_fmax(x: f64, y: f64) -> f64 {
    if x > y {
        x
    } else if y > x {
        y
    } else {
        elementa::f64::fmax(x, y)
    }
}

/// `elementa::f64::fminimum`, bit for bit, by branches; every tie goes to
/// `elementa`.
#[cfg_attr(
    not(test),
    expect(
        dead_code,
        reason = "kept to revert the fast path to; see the module doc"
    )
)]
#[inline]
#[must_use]
pub(crate) fn bridge_fminimum(x: f64, y: f64) -> f64 {
    if x < y {
        x
    } else if y < x {
        y
    } else {
        elementa::f64::fminimum(x, y)
    }
}

/// `elementa::f64::fmaximum`, bit for bit, by branches; every tie goes to
/// `elementa`.
#[cfg_attr(
    not(test),
    expect(
        dead_code,
        reason = "kept to revert the fast path to; see the module doc"
    )
)]
#[inline]
#[must_use]
pub(crate) fn bridge_fmaximum(x: f64, y: f64) -> f64 {
    if x > y {
        x
    } else if y > x {
        y
    } else {
        elementa::f64::fmaximum(x, y)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Values that exercise every case: both zeros, both infinities,
    /// subnormals, ordinary values, and NaNs with different payloads and
    /// signs.
    fn samples() -> Vec<f64> {
        let mut v = vec![
            0.0,
            -0.0,
            1.0,
            -1.0,
            f64::MIN_POSITIVE,
            -f64::MIN_POSITIVE,
            f64::from_bits(1),
            f64::from_bits(1 | (1 << 63)),
            f64::MAX,
            f64::MIN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
            -f64::NAN,
            f64::from_bits(0x7ff0_0000_0000_0001),
            f64::from_bits(0xfff8_0000_0000_dead),
            1.5,
            elementa::f64::next_up(1.5),
        ];
        let mut s = 0x9e37_79b9_7f4a_7c15_u64;
        for _ in 0..200 {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            v.push(f64::from_bits(s));
        }
        v
    }

    /// The four selections of one form against `elementa`, on every
    /// ordered pair of samples. Each sample is also paired with itself,
    /// which covers the tie case on every value.
    fn check(name: &str, f: [fn(f64, f64) -> f64; 4]) {
        let v = samples();
        for &x in &v {
            for &y in &v {
                let (x, y) = (core::hint::black_box(x), core::hint::black_box(y));
                let want = [
                    elementa::f64::fmin(x, y),
                    elementa::f64::fmax(x, y),
                    elementa::f64::fminimum(x, y),
                    elementa::f64::fmaximum(x, y),
                ];
                for (k, label) in ["fmin", "fmax", "fminimum", "fmaximum"].iter().enumerate() {
                    assert_eq!(
                        f[k](x, y).to_bits(),
                        want[k].to_bits(),
                        "{name}{label}({x:?}, {y:?})"
                    );
                }
            }
        }
    }

    /// Every pair of samples, in both orders: each selection returns
    /// exactly `elementa`'s bits. A fast path that disagreed with the total
    /// order on some pair, or took a tie between zeros itself, would fail
    /// here.
    #[test]
    fn each_selection_is_bit_identical_to_elementa() {
        check("", [fmin, fmax, fminimum, fmaximum]);
    }

    /// The earlier form returns the same bits, so reverting to it changes
    /// no result.
    #[test]
    fn each_bridge_selection_is_bit_identical_to_elementa() {
        check(
            "bridge_",
            [bridge_fmin, bridge_fmax, bridge_fminimum, bridge_fmaximum],
        );
    }
}
