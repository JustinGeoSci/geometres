// src/ops/simplify/tests.rs

//! Unit tests for `ops::simplify`: the RDP core on bare coordinate lists.
//! The vouch is tested through the public API in `tests/simplify.rs`.

#![allow(
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::cast_precision_loss,
    clippy::many_single_char_names
)]

use super::{beyond, segment_key, simplify_chain, simplify_ring};
use crate::types::Coord2d;

fn c(x: f64, y: f64) -> Coord2d {
    Coord2d::new(x, y)
}

/// A point as written in the constant tables below.
type P = (f64, f64);

fn at(p: P) -> Coord2d {
    c(p.0, p.1)
}

#[test]
fn segment_key_is_the_squared_distance_inside_and_to_the_endpoints() {
    let (a, b) = (c(0.0, 0.0), c(10.0, 0.0));
    assert_eq!(segment_key(c(5.0, 3.0), a, b), Some(9.0));
    assert_eq!(segment_key(c(5.0, 0.0), a, b), Some(0.0));
    // Beyond the ends: squared distance to the nearer endpoint, a 3-4-5 triangle.
    assert_eq!(segment_key(c(-3.0, 4.0), a, b), Some(25.0));
    assert_eq!(segment_key(c(13.0, -4.0), a, b), Some(25.0));
    // Degenerate chord: squared distance to the point.
    assert_eq!(segment_key(c(3.0, 4.0), a, a), Some(25.0));
    // Overflow in a product is reported, not read as a finite key.
    assert_eq!(
        segment_key(c(0.0, 1e200), c(-1e200, 0.0), c(1e200, 0.0)),
        None
    );
}

/// Vertices whose squared `f64` distance misjudges the tolerance by a
/// rounding, found by an exact rational search: `(p, a, b, tolerance)`.
/// Each in the first list is truly beyond `tolerance`, each in the second
/// truly within it.
const BEYOND_BY_A_ROUNDING: [(P, P, P, f64); 3] = [
    (
        (-343.557_044_995_399_5, -720.970_756_047_346_5),
        (-352.334_470_333_675_3, -698.301_652_150_996_2),
        (-337.241_023_029_689_9, -741.058_023_484_242),
        0.730_795_970_382_354_1,
    ),
    (
        (-886.907_098_620_824_6, 12.136_381_392_203_777),
        (-884.002_150_450_586_4, 14.871_466_378_840_523),
        (-930.252_584_606_387_9, 8.236_034_745_079_11),
        2.294_822_723_612_886_4,
    ),
    (
        (-714.641_520_395_387_6, -758.514_751_621_062),
        (-711.489_833_285_124_9, -764.415_523_843_263_3),
        (-730.641_650_874_931_4, -732.802_887_931_260_1),
        0.361_927_519_852_280_9,
    ),
];

const WITHIN_BY_A_ROUNDING: [(P, P, P, f64); 3] = [
    (
        (196.235_633_417_212_28, -244.361_101_627_398_88),
        (154.205_897_234_997_34, -206.639_050_698_439_63),
        (201.831_407_794_289_36, -251.980_782_636_664),
        1.660_174_598_234_126,
    ),
    (
        (477.789_254_047_076_6, -441.575_682_952_522),
        (458.890_578_878_435_24, -424.124_470_219_626_9),
        (506.908_063_627_693_4, -462.317_892_394_130_7),
        1.893_220_857_739_491_8,
    ),
    (
        (-731.114_391_888_256_5, -8.808_706_854_340_217),
        (-696.030_930_678_990_4, -22.073_799_048_388_764),
        (-742.110_204_974_246_7, -5.252_213_394_949_251),
        0.429_863_088_320_057_7,
    ),
];

/// The tolerance is decided exactly: a vertex truly beyond it is kept and
/// one truly within it is dropped, where the `f64` comparison of squared
/// distances would decide each the other way.
#[test]
fn a_vertex_at_the_tolerance_is_decided_exactly() {
    for (p, a, b, tol) in BEYOND_BY_A_ROUNDING {
        let (p, a, b) = (at(p), at(a), at(b));
        assert!(beyond(p, a, b, tol));
        assert_eq!(
            simplify_chain(&[a, p, b], tol),
            vec![a, p, b],
            "{p:?} is beyond {tol}"
        );
    }
    for (p, a, b, tol) in WITHIN_BY_A_ROUNDING {
        let (p, a, b) = (at(p), at(a), at(b));
        assert!(!beyond(p, a, b, tol));
        assert_eq!(
            simplify_chain(&[a, p, b], tol),
            vec![a, b],
            "{p:?} is within {tol}"
        );
    }
}

/// Chords where the first vertex has the larger `f64` key but the second
/// is the farther, and the tolerance lies between their true distances:
/// `(a, p1, p2, b, tolerance)`, found by an exact rational search.
const NEAR_TIES: [(P, P, P, P, f64); 3] = [
    (
        (46.984_601_221_612_14, -363.244_760_867_527_36),
        (61.142_330_752_069_874, -365.677_631_141_356_4),
        (72.321_148_459_857_7, -366.765_525_221_519_7),
        (84.247_326_914_238_22, -366.871_074_468_071_6),
        1.050_115_141_172_666_8,
    ),
    (
        (-322.988_018_084_278_1, -252.165_220_117_296_6),
        (-332.021_698_818_624_7, -237.704_861_234_732_3),
        (-343.778_250_148_161_65, -225.284_079_769_536_67),
        (-362.176_522_516_067_85, -210.762_615_233_311_2),
        3.379_558_127_960_186_3,
    ),
    (
        (-119.585_255_912_725_53, 374.996_431_060_737_7),
        (-105.448_736_180_787_69, 379.852_312_413_673_6),
        (-90.861_619_425_820_7, 386.484_465_373_531_8),
        (-70.961_533_396_168_96, 397.103_607_593_598_4),
        1.430_492_692_473_768,
    ),
];

/// A chord whose `f64`-farthest vertex is within tolerance still splits at
/// a vertex beyond it, so no dropped vertex is ever beyond tolerance.
#[test]
fn a_near_tie_still_keeps_the_vertex_beyond_tolerance() {
    for (a, p1, p2, b, tol) in NEAR_TIES {
        let (a, p1, p2, b) = (at(a), at(p1), at(p2), at(b));
        assert!(!beyond(p1, a, b, tol) && beyond(p2, a, b, tol));
        let out = simplify_chain(&[a, p1, p2, b], tol);
        assert!(out.contains(&p2), "{p2:?} is beyond {tol} of the chord");
    }
}

#[test]
fn collinear_interior_vertices_go_at_any_positive_tolerance() {
    let pts = [c(0.0, 0.0), c(1.0, 0.0), c(2.0, 0.0), c(3.0, 0.0)];
    assert_eq!(simplify_chain(&pts, 1e-300), vec![c(0.0, 0.0), c(3.0, 0.0)]);
}

#[test]
fn the_farthest_vertex_is_kept_and_the_chain_split_there() {
    let pts = [
        c(0.0, 0.0),
        c(1.0, 0.1),
        c(2.0, 2.0),
        c(3.0, 0.1),
        c(4.0, 0.0),
    ];
    // (1, 0.1) is 1.8/√8 ≈ 0.636 from the chord (0,0)-(2,2).
    assert_eq!(
        simplify_chain(&pts, 0.7),
        vec![c(0.0, 0.0), c(2.0, 2.0), c(4.0, 0.0)]
    );
    assert_eq!(simplify_chain(&pts, 0.6), pts.to_vec());
    assert_eq!(simplify_chain(&pts, 10.0), vec![c(0.0, 0.0), c(4.0, 0.0)]);
}

#[test]
fn a_vertex_exactly_at_the_tolerance_is_dropped() {
    // "Not greater than" drops it: the contract is "moves nothing by more
    // than the tolerance".
    let pts = [c(0.0, 0.0), c(1.0, 1.0), c(2.0, 0.0)];
    assert_eq!(simplify_chain(&pts, 1.0), vec![c(0.0, 0.0), c(2.0, 0.0)]);
    assert_eq!(simplify_chain(&pts, 0.999_999_999), pts.to_vec());
}

#[test]
fn ties_go_to_the_first_vertex_attaining_the_maximum() {
    // Two vertices at the same distance; the first splits, then the second
    // is on the chord of its own half and is dropped.
    let pts = [c(0.0, 0.0), c(1.0, 1.0), c(2.0, 1.0), c(3.0, 0.0)];
    // (2,1) is 1/√5 ≈ 0.447 from the chord (1,1)-(3,0) of its half.
    assert_eq!(
        simplify_chain(&pts, 0.4),
        vec![c(0.0, 0.0), c(1.0, 1.0), c(2.0, 1.0), c(3.0, 0.0)]
    );
    assert_eq!(
        simplify_chain(&pts, 0.5),
        vec![c(0.0, 0.0), c(1.0, 1.0), c(3.0, 0.0)]
    );
    let pts = [
        c(0.0, 0.0),
        c(1.0, 1.0),
        c(2.0, 1.0),
        c(3.0, 1.0),
        c(4.0, 0.0),
    ];
    let got = simplify_chain(&pts, 0.5);
    assert_eq!(
        got,
        vec![c(0.0, 0.0), c(1.0, 1.0), c(3.0, 1.0), c(4.0, 0.0)]
    );
}

#[test]
fn a_ring_anchors_at_vertex_zero_and_its_antipode() {
    // A square with a vertex in the middle of each edge: the midpoints go,
    // the corners stay, whichever vertex the ring starts at.
    let sq = [
        c(0.0, 0.0),
        c(1.0, 0.0),
        c(2.0, 0.0),
        c(2.0, 1.0),
        c(2.0, 2.0),
        c(1.0, 2.0),
        c(0.0, 2.0),
        c(0.0, 1.0),
    ];
    let corners = vec![c(0.0, 0.0), c(2.0, 0.0), c(2.0, 2.0), c(0.0, 2.0)];
    assert_eq!(simplify_ring(&sq, 0.1), corners);
    // Starting at a midpoint: the anchor is kept as a vertex of the ring.
    // It lies exactly on the chord between its neighbors, but RDP never
    // drops its anchor. That is the one asymmetry of anchoring, and the
    // vertex kept is the input's own rather than a constructed one.
    let rotated: Vec<Coord2d> = sq[1..].iter().chain(&sq[..1]).copied().collect();
    let got = simplify_ring(&rotated, 0.1);
    assert_eq!(got.len(), 5);
    assert_eq!(got[0], c(1.0, 0.0));
    for corner in &corners {
        assert!(got.contains(corner));
    }
}

#[test]
fn the_closing_edge_is_simplified_like_any_other() {
    // Vertices 0 and n-1 bracket a nearly straight closing stretch: both are
    // dropped in favor of the far corners. An open-chain port would have
    // kept them because they are "the ends".
    let ring = [
        c(1.0, 0.0),
        c(2.0, 0.0),
        c(2.0, 2.0),
        c(0.0, 2.0),
        c(0.0, 0.0),
        c(0.5, 0.0),
    ];
    let got = simplify_ring(&ring, 0.1);
    // Anchor (1,0) is kept by construction; (0.5,0) is between (0,0) and the
    // anchor on the closing arc and goes.
    assert!(!got.contains(&c(0.5, 0.0)));
    assert!(got.contains(&c(0.0, 0.0)) && got.contains(&c(2.0, 0.0)));
}

#[test]
fn a_ring_can_collapse_to_two_vertices() {
    // A thin triangle at a tolerance above its height: only the anchor and
    // its antipode survive. The vouch, not this function, refuses that.
    let tri = [c(0.0, 0.0), c(1.0, 0.1), c(2.0, 0.0)];
    assert_eq!(simplify_ring(&tri, 1.0), vec![c(0.0, 0.0), c(2.0, 0.0)]);
}

#[test]
fn a_long_monotone_chain_does_not_overflow_the_stack() {
    // Textbook recursive RDP recurses once per vertex on a monotone spiral;
    // the explicit stack does not care.
    let pts: Vec<Coord2d> = (0..200_000).map(f64::from).map(|t| c(t, t * t)).collect();
    let got = simplify_chain(&pts, 1e-9);
    assert_eq!(got.len(), pts.len());
}

/// Every vertex RDP drops, from chains and rings at several scales, is
/// within `tolerance` of the chord between the kept vertices around it,
/// decided exactly.
#[test]
fn every_dropped_vertex_is_within_tolerance() {
    let mut state = 0x5349_4D50_u64;
    let mut unit = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut dropped = 0usize;
    for case in 0..400 {
        let scale = [1e-3, 1.0, 1e3, 1e6][case % 4];
        let n = 4 + (case % 40);
        let mut pts = Vec::with_capacity(n);
        let (mut x, mut y) = (1_000.0 * scale, -500.0 * scale);
        for _ in 0..n {
            x += (unit() - 0.2) * scale;
            y += (unit() - 0.5) * scale;
            pts.push(c(x, y));
        }
        let tol = unit() * scale;
        let ring = case % 3 == 0;
        let out = if ring {
            simplify_ring(&pts, tol)
        } else {
            simplify_chain(&pts, tol)
        };
        // Walk the input, matching kept vertices in order.
        let kept: Vec<usize> = {
            let mut k = Vec::new();
            let mut j = 0;
            for (i, p) in pts.iter().enumerate() {
                if j < out.len() && *p == out[j] {
                    k.push(i);
                    j += 1;
                }
            }
            assert_eq!(j, out.len(), "case {case}: output is a subsequence");
            k
        };
        let mut spans: Vec<(usize, usize)> = kept.windows(2).map(|w| (w[0], w[1])).collect();
        if ring {
            spans.push((kept[kept.len() - 1], kept[0] + n));
        }
        for (lo, hi) in spans {
            let (a, b) = (pts[lo % n], pts[hi % n]);
            for m in lo + 1..hi {
                assert!(
                    !beyond(pts[m % n], a, b, tol),
                    "case {case}: dropped {:?} beyond {tol}",
                    pts[m % n]
                );
                dropped += 1;
            }
        }
    }
    assert!(dropped > 2_000, "{dropped} dropped vertices checked");
}
