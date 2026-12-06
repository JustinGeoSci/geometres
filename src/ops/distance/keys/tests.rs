// src/ops/distance/keys/tests.rs

//! Tests for the order keys: they order exactly as the `f64` distances,
//! finish to the same bits, bound the root from above, and every search
//! built on them returns what the value forms return, bit for bit.

#![allow(
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::cast_sign_loss,
    clippy::many_single_char_names
)]

use super::{Key, NORMAL_HI, NORMAL_LO, ROOT_TABLE, SHIFT, norm_key, pair_key, point_segment_key};
use crate::ops::distance::{
    Element, distance_brute, distance_indexed, distance_pruned, norm, pair_distance, point_segment,
};
use crate::ops::hausdorff::{directed_brute, directed_indexed};
use crate::types::{Coord2d, CoordSeq, LineString};
use alloc::vec::Vec;
use elementa::f64::{fmaximum, fminimum, ldexp, next_down, next_up, sqrt};

// ===========================================================================
// Fixtures
// ===========================================================================

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

fn c(x: f64, y: f64) -> Coord2d {
    Coord2d::new(x, y)
}

/// Exponents that matter for the keys: every class, both sides of each
/// class threshold, subnormal differences, and the top of the range.
const EXPONENTS: [i32; 22] = [
    -1074, -1060, -1022, -1000, -700, -600, -540, -512, -511, -510, -300, 0, 20, 300, 509, 510,
    511, 540, 700, 900, 1000, 1022,
];

/// A difference near `2^e`: random mantissa and sign, sometimes zero,
/// sometimes exactly a power of two.
fn diff(r: &mut Rng, e: i32) -> f64 {
    let m = match r.below(8) {
        0 => 0.0,
        1 => 1.0,
        _ => 1.0 + r.unit(),
    };
    let v = ldexp(m, e);
    if r.below(2) == 0 { v } else { -v }
}

/// A random difference pair across the classes; occasionally one component
/// far below the other, so its square is flushed.
fn diff_pair(r: &mut Rng) -> (f64, f64) {
    let e1 = EXPONENTS[r.below(EXPONENTS.len() as u64) as usize];
    let e2 = if r.below(3) == 0 {
        EXPONENTS[r.below(EXPONENTS.len() as u64) as usize]
    } else {
        e1 - r.below(4) as i32
    };
    (diff(r, e1), diff(r, e2.max(-1074)))
}

// ===========================================================================
// The key ordering
// ===========================================================================

/// `finish(norm_key(d)) == norm(d)` bit for bit, and comparing keys gives
/// the order of the distances, across every scale class.
#[test]
fn keys_order_as_norms() {
    let mut r = Rng(0x4B45_5953);
    let mut samples: Vec<(Key, f64)> = Vec::new();
    for _ in 0..60_000 {
        let (dx, dy) = diff_pair(&mut r);
        let (k, v) = (norm_key(dx, dy), norm(dx, dy));
        assert_eq!(
            k.finish().to_bits(),
            v.to_bits(),
            "finish of ({dx:e}, {dy:e})"
        );
        samples.push((k, v));
    }
    // Distances that straddle each class threshold.
    for &t in &[ldexp(1.0, 510), ldexp(1.0, -511)] {
        for m in [
            next_down(next_down(t)),
            next_down(t),
            t,
            next_up(t),
            next_up(next_up(t)),
        ] {
            for y in [0.0, m * 0.5, next_down(m)] {
                let (k, v) = (norm_key(m, y), norm(m, y));
                assert_eq!(
                    k.finish().to_bits(),
                    v.to_bits(),
                    "threshold ({m:e}, {y:e})"
                );
                samples.push((k, v));
            }
        }
    }
    samples.sort_by_key(|a| a.0);
    for w in samples.windows(2) {
        assert!(
            w[0].1 <= w[1].1,
            "key order {:?} < {:?} but {:e} > {:e}",
            w[0].0,
            w[1].0,
            w[0].1,
            w[1].1
        );
    }
    // And the converse: a strictly smaller distance has a strictly smaller key.
    samples.sort_by(|a, b| a.1.total_cmp(&b.1));
    for w in samples.windows(2) {
        if w[0].1 < w[1].1 {
            assert!(
                w[0].0 < w[1].0,
                "{:e} < {:e} but keys not ordered",
                w[0].1,
                w[1].1
            );
        }
    }
}

/// The zero and overflow keys sit below and above every other key.
#[test]
fn zero_and_infinity_bracket_every_key() {
    let mut r = Rng(0x5A45_524F);
    assert_eq!(norm_key(0.0, -0.0), Key::ZERO);
    // A difference that overflowed is infinite; the largest finite one is not.
    assert_eq!(norm_key(f64::MAX - (-f64::MAX), 1.0), Key::INF);
    assert!(norm_key(f64::MAX, -f64::MAX) < Key::INF);
    assert_eq!(Key::ZERO.finish(), 0.0);
    assert_eq!(Key::INF.finish(), f64::INFINITY);
    for _ in 0..20_000 {
        let (dx, dy) = diff_pair(&mut r);
        let k = norm_key(dx, dy);
        if k != Key::ZERO && k != Key::INF {
            assert!(Key::ZERO < k && k < Key::INF);
        }
    }
    // The tiniest distance is still above zero.
    assert!(norm_key(f64::from_bits(1), 0.0) > Key::ZERO);
}

/// The point-to-segment key mirrors the value form, including its overflow
/// branch.
#[test]
fn segment_keys_finish_to_the_value_form() {
    let mut r = Rng(0x5345_474B);
    for _ in 0..30_000 {
        let e = EXPONENTS[r.below(EXPONENTS.len() as u64) as usize].min(1000);
        let pt = |r: &mut Rng| {
            let e2 = e - r.below(3) as i32;
            c(diff(r, e), diff(r, e2))
        };
        let (p, a, b) = (pt(&mut r), pt(&mut r), pt(&mut r));
        assert_eq!(
            point_segment_key(p, a, b).finish().to_bits(),
            point_segment(p, a, b).to_bits(),
            "{p:?} {a:?} {b:?}"
        );
        let (s, t) = (Element::Segment(a, b), Element::Segment(p, b));
        assert_eq!(
            pair_key(s, t).finish().to_bits(),
            pair_distance(s, t).to_bits()
        );
    }
}

// ===========================================================================
// The root bound
// ===========================================================================

/// Every table entry is at least the root of its interval's upper end, and
/// `root_at_least` is never below `finish`, and within 0.8% of it in the
/// normal range.
#[test]
fn radius_bound_is_never_below_the_root() {
    for (i, &u) in ROOT_TABLE.iter().enumerate() {
        let base = if i < 64 { 1.0 } else { 2.0 };
        let hi = base * (1.0 + ((i % 64) as f64 + 1.0) / 64.0);
        assert!(u >= sqrt(hi), "entry {i}");
        assert!(u * u >= hi, "entry {i} squared");
    }
    let mut r = Rng(0x524F_4F54);
    let mut checked = 0;
    for _ in 0..60_000 {
        let (dx, dy) = diff_pair(&mut r);
        let k = norm_key(dx, dy);
        let (lo, up) = (k.finish(), k.root_at_least());
        assert!(up >= lo, "({dx:e}, {dy:e}): bound {up:e} below {lo:e}");
        if k.0 >= NORMAL_LO && k.0 < NORMAL_HI + SHIFT && lo.is_normal() && up.is_finite() {
            assert!(
                up <= lo * 1.008,
                "({dx:e}, {dy:e}): bound {up:e} far above {lo:e}"
            );
            checked += 1;
        }
    }
    // Keys just below each interval's upper end, where the bound is tightest.
    for i in 0..128_i32 {
        let base: f64 = if i < 64 { 1.0 } else { 2.0 };
        let hi = base * (1.0 + (f64::from(i % 64) + 1.0) / 64.0);
        for scale in [ldexp(1.0, -40), 1.0, ldexp(1.0, 40)] {
            let s = next_down(hi) * scale * scale;
            let k = norm_key(sqrt(s), 0.0);
            assert!(k.root_at_least() >= k.finish(), "interval {i}");
        }
    }
    assert!(checked > 20_000, "{checked}");
}

/// A seed just below an interval's upper end and a nearer element just
/// outside an understated window: the indexed Hausdorff search must still
/// find the nearer element.
#[test]
fn the_radius_reaches_an_element_at_the_seed_distance() {
    let d = 128.0 - 1e-10;
    let nearer = 128.0 - 2e-10;
    let vs = [c(0.0, 0.0)];
    let es = [Element::Point(c(d, 0.0)), Element::Point(c(0.0, nearer))];
    let delta = 64.0 * (f64::EPSILON / 2.0) * 1e-12;
    let brute = directed_brute(&vs, &es);
    assert_eq!(brute, nearer);
    assert_eq!(
        directed_indexed(&vs, &es, delta).unwrap().to_bits(),
        brute.to_bits()
    );
}

// ===========================================================================
// Searches on keys against the value forms
// ===========================================================================

/// Points and segments at one scale, sometimes mixing in a far one.
fn elements(r: &mut Rng, n: usize, e: i32, off: f64) -> Vec<Element> {
    let mut out = Vec::new();
    let unit = ldexp(1.0, e);
    let mut at = c(off * unit, 0.0);
    for _ in 0..n {
        let next = c(
            at.x + (r.unit() - 0.3) * unit,
            at.y + (r.unit() - 0.5) * unit,
        );
        if r.below(4) == 0 {
            out.push(Element::Point(next));
        } else {
            out.push(Element::Segment(at, next));
        }
        at = next;
    }
    out
}

/// The value forms' `h(vs → es)`: `fmaximum` of `fminimum`s of distances.
fn directed_reference(vs: &[Coord2d], es: &[Element]) -> f64 {
    let mut worst = 0.0_f64;
    for &v in vs {
        let mut best = f64::INFINITY;
        for &e in es {
            best = fminimum(best, pair_distance(Element::Point(v), e));
        }
        worst = fmaximum(worst, best);
    }
    worst
}

/// The value forms' discrete Fréchet program.
fn frechet_reference(p: &[Coord2d], q: &[Coord2d]) -> f64 {
    let (rows, cols) = if p.len() >= q.len() { (p, q) } else { (q, p) };
    let mut row = alloc::vec![f64::INFINITY; cols.len()];
    for (i, &a) in rows.iter().enumerate() {
        let mut diag = f64::INFINITY;
        for (j, &b) in cols.iter().enumerate() {
            let up = row[j];
            let left = if j > 0 { row[j - 1] } else { f64::INFINITY };
            let from = if i == 0 && j == 0 {
                0.0
            } else {
                fminimum(fminimum(up, left), diag)
            };
            diag = up;
            row[j] = fmaximum(pair_distance(Element::Point(a), Element::Point(b)), from);
        }
    }
    row[cols.len() - 1]
}

fn vertices(es: &[Element]) -> Vec<Coord2d> {
    es.iter()
        .map(|e| match *e {
            Element::Point(p) | Element::Segment(p, _) => p,
        })
        .collect()
}

/// `distance`'s keyed searches, Hausdorff's and Fréchet's return the value
/// forms' results bit for bit, at every scale class and across classes.
#[test]
fn keyed_selections_match_the_value_forms() {
    let mut r = Rng(0x5345_4C45);
    let scales = [-560, -511, -100, 0, 30, 509, 512, 560];
    let mut cases = 0;
    for case in 0..240 {
        let e = scales[case % scales.len()];
        let e2 = if case % 3 == 0 {
            scales[(case / 3) % scales.len()]
        } else {
            e
        };
        let (n, m) = (5 + r.below(30) as usize, 5 + r.below(90) as usize);
        let ea = elements(&mut r, n, e, 0.0);
        let eb = elements(&mut r, m, e2, 3.0);
        let delta = 64.0 * (f64::EPSILON / 2.0) * ldexp(4.0, e.max(e2) + 7);
        let want = distance_brute(&ea, &eb);
        assert_eq!(
            distance_pruned(&ea, &eb, delta).to_bits(),
            want.to_bits(),
            "pruned, case {case}"
        );
        assert_eq!(
            distance_indexed(&ea, &eb, delta).unwrap().to_bits(),
            want.to_bits(),
            "indexed, case {case}"
        );
        let va = vertices(&ea);
        let h = directed_reference(&va, &eb);
        assert_eq!(
            directed_brute(&va, &eb).to_bits(),
            h.to_bits(),
            "directed brute, case {case}"
        );
        assert_eq!(
            directed_indexed(&va, &eb, delta).unwrap().to_bits(),
            h.to_bits(),
            "directed indexed, case {case}"
        );
        let vb = vertices(&eb);
        if let (Ok(la), Ok(lb)) = (
            LineString::new(CoordSeq::new(va.clone())),
            LineString::new(CoordSeq::new(vb.clone())),
        ) && la.coords().as_slice() != lb.coords().as_slice()
        {
            let f = crate::ops::frechet_distance(&la, &lb).unwrap();
            assert_eq!(
                f.to_bits(),
                frechet_reference(&va, &vb).to_bits(),
                "frechet, case {case}"
            );
        }
        cases += 1;
    }
    assert_eq!(cases, 240);
}
