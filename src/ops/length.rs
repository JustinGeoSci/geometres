// src/ops/length.rs

//! Arc length and perimeter, with a proven bound.
//!
//! Each edge length is `elementa`'s correctly rounded `hypot` of the two
//! coordinate differences, and the edge lengths are added with the
//! compensated sum [`Accum`].
//!
//! # The bound
//!
//! Write `u = 2⁻⁵³` and let `L` be the true length of an edge, from the
//! exact coordinates. For one edge:
//!
//! - **The differences.** `fl(b.x − a.x)` is the true difference times
//!   `(1 + δ)` with `|δ| ≤ u` (and exact whenever the result is subnormal,
//!   or the operands are within a factor of two, by Sterbenz's lemma), and
//!   likewise for `y`. Scaling both components by factors in `[1 − u,
//!   1 + u]` scales their Euclidean norm by a factor in the same interval.
//! - **The root.** `hypot` is correctly rounded: within half an ulp, a
//!   relative `u`, of the norm of the computed differences, or within
//!   `2⁻¹⁰⁷⁵` absolutely when the result is subnormal. It never overflows or
//!   underflows in between, as `√(dx² + dy²)` can.
//!
//! So **`|edge_length(a, b) − L| ≤ (2u + u²)·L + 2⁻¹⁰⁷⁵`**. For a sum of `m`
//! edge lengths `ℓ̂ᵢ`, [`Accum`] adds at most `ε·|Σℓ̂ᵢ| + γ_m²·Σℓ̂ᵢ`
//! (`ε = u`, `γ_m = m·ε / (1 − m·ε)`; see `accum`), so a length or perimeter
//! `r` satisfies
//!
//! > **`|r − ΣLᵢ| ≤ (2u + u²)·ΣLᵢ + m·2⁻¹⁰⁷⁵ + (u + γ_m²)·Σℓ̂ᵢ`.**
//!
//! The bound holds whenever every coordinate difference is finite. A
//! difference that overflows gives `+∞`, never a finite wrong value. Every
//! edge of a valid line or ring joins two distinct vertices, so every term
//! is positive and so is the result: the sign is certified.

use crate::accum::Accum;
use crate::types::{Coord2d, LineString, LinearRing, Polygon};
use elementa::f64::hypot;

/// Length of the edge `a → b`: the correctly rounded `hypot` of the two
/// coordinate differences.
///
/// Within `(2u + u²)·L + 2⁻¹⁰⁷⁵` of the true length `L`, with `u = 2⁻⁵³`:
/// each computed difference is within a relative `u` of the true one,
/// which scales the norm by at most a factor `1 ± u`, and the correctly
/// rounded `hypot` adds at most one more relative `u`, or `2⁻¹⁰⁷⁵`
/// absolutely when the result is subnormal. A non-finite input or
/// an overflowing difference gives a non-finite result; the result is never
/// negative, and is positive for distinct points. [`length`],
/// [`ring_perimeter`] and [`perimeter`] are compensated sums of this
/// function.
#[must_use]
pub fn edge_length(a: Coord2d, b: Coord2d) -> f64 {
    hypot(b.x - a.x, b.y - a.y)
}

/// Total arc length of a `LineString`: the sum of the Euclidean distances
/// between consecutive vertices.
///
/// With `m` edges of true lengths `Lᵢ` and computed lengths `ℓᵢ`
/// ([`edge_length`]), the result `r` satisfies
/// `|r − ΣLᵢ| ≤ (2u + u²)·ΣLᵢ + m·2⁻¹⁰⁷⁵ + (u + γ_m²)·Σℓᵢ`, where
/// `u = 2⁻⁵³` and `γ_m = m·u / (1 − m·u)`: the edges' bound plus the
/// compensated sum's ([`Accum`](crate::accum::Accum)). It is positive, and
/// [`ring_perimeter`] and [`perimeter`] have the same bound over their
/// edges.
pub fn length(line: &LineString) -> f64 {
    let mut acc = Accum::new();
    for w in line.coords().as_slice().windows(2) {
        acc.add(edge_length(w[0], w[1]));
    }
    acc.value()
}

/// Perimeter of a `LinearRing`, including the closing edge.
pub fn ring_perimeter(ring: &LinearRing) -> f64 {
    let mut acc = Accum::new();
    for (a, b) in ring.edges() {
        acc.add(edge_length(a, b));
    }
    acc.value()
}

/// Perimeter of a `Polygon`'s exterior ring. Hole rings are not included;
/// add `ring_perimeter(hole)` for each of `polygon.holes()` for the total.
pub fn perimeter(polygon: &Polygon) -> f64 {
    ring_perimeter(polygon.exterior())
}
