# geometres

Exact, non-constructive computational geometry over `f64` coordinates, with validation, DE-9IM predicates, and certified measurement.

`geometres` is a pure-Rust library of geometry types and the operations that
can be decided without constructing a new coordinate: validation, the
complete DE-9IM topological predicates, and measurements whose sign is
certified and whose magnitude carries a documented bound. It provides validated 
2D and 3D geometry types; `relate` and the ten named predicates, for any two 
geometries, collections included; prepared polygonal masks; validation that reports 
every invalidity; area, length, distance, and the Hausdorff and Fréchet distances; 
hulls, Delaunay triangulation, simplification, and coverage operations; a spatial 
index; and a deterministic binary codec. It is `no_std` with `alloc`. 

Floating-point geometry fails silently. A sign computed in `f64` near a
degenerate configuration can come out wrong, and a predicate built on it
returns a plausible answer that is simply false. `geometres` decides every
sign exactly, so its predicates never return such an answer.

## The guarantee

Every result is decided exactly, or carries a documented bound.

- **Every predicate is exact.** Every sign decision is an exact predicate
from [`arithmetica`](https://crates.io/crates/arithmetica), so a predicate
never returns a plausible wrong answer on near-degenerate input.
- **No coordinate is constructed.** No public function returns a coordinate
that is not an input coordinate. Selecting among input values is allowed (an
envelope takes the least and greatest of its coordinates); computing new ones
is not.
- **Every value that exists is valid.** Every constructor validates, so a
value has passed its checks. The two checks construction leaves to later are
reported by `validity_issues`.
- **Every quantity has a documented bound.** A measurement's sign is
certified and its magnitude is within a stated bound of the true value, and
`distance` is exactly `0.0` if and only if the operands intersect.
- **Every simplification is vouched for.** A simplified result is checked
exactly or refused, never returned as though it were valid.
- **No result depends on the platform's math library.** Every floating-point
function the crate calls comes from [`elementa`](https://crates.io/crates/elementa)
and is correctly rounded.

**An operation does not refuse its input because the input is invalid.**
`validate` is the tool for detecting invalid geometry, and a caller who
operates on invalid geometry receives a result that is not vouched for.

## Geometry types

`Point`, `LineString`, `LinearRing`, `Polygon`, `MultiPoint`,
`MultiLineString`, `MultiPolygon`, `GeometryCollection`, the `Geometry` enum
over all of them, and the axis-aligned `Envelope`. A value that exists has
passed its constructor's checks. Its coordinates are finite, a ring has at
least three distinct vertices, a polygon's exterior runs counterclockwise and
its holes clockwise, each hole lies inside the exterior, and the parts of a
`MultiPolygon` meet at most at finitely many points. The two checks
construction leaves to later are described under Validity.

The `3d` feature adds `Coord3d` and the 3D counterparts of each type. Their
topology operates on the XY projection, and their winding is certified by the
same routine as in 2D.

## Predicates

`relate` computes one exact DE-9IM matrix for any two geometries, in any
combination of types, collections included. The free functions `equals`,
`disjoint`, `intersects`, `touches`, `crosses`, `within`, `contains`,
`overlaps`, `covers`, and `covered_by` each read that matrix one way, and each
is also a method on `Relation` and on `IntersectionMatrix`. A collection is
accepted when its polygonal elements together form a valid `MultiPolygon`,
and refused with `GeometryError::CollectionElementsOverlap` otherwise.

`PreparedPolygonal` prepares a polygonal mask once for repeated queries
(`relate`, `intersects`, `contains`, `covers`, `within`, `locate`,
`locate_on_line`, `dwithin`, and `distance`). Every prepared answer is
**identical** to the answer of the unprepared operation. Preparation changes
the cost of a query rather than its result.

## Validity

`validate`, `validate_line`, and `validate_multipolygon` take raw coordinates
and return every reason they cannot form a valid geometry, by ring and vertex
index. A constructed geometry has passed every check except two, which
construction leaves to later: ring self-intersection and a disconnected
interior. `validity_issues` reports those, at any depth of a collection, and
`is_valid` answers yes or no. Orientation is decided by a certified area sign,
and self-contact, ring placement, and the connectivity of the interior by
exact tests.

## Operations

Each operation states what it guarantees. "Exact" means every decision is an
exact predicate on input coordinates, and no coordinate is constructed.

| Operation | Guarantee |
|---|---|
| `area`, `signed_area` | Certified sign; computed as if in twice the working precision, with the bound documented |
| `length`, `perimeter` | Compensated sum of correctly rounded edge lengths; within `(2u + u²)·L` of each edge's true length, plus the sum's documented bound |
| `distance` | Exactly `0.0` if and only if the operands intersect; otherwise positive and within a documented relative bound of the true distance |
| `dwithin` | Exact |
| `hausdorff_within`, `frechet_within` | Exact |
| `hausdorff_distance`, `frechet_distance` | Exactly `0.0` when the exact zero test holds; otherwise within a documented relative bound |
| `is_simple` | Exact, by the OGC definition for each type |
| `boundary`, `normalize`, `reverse`, `unique_points` | Exact; every output coordinate is an input coordinate |
| `line_merge`, `line_merge_directed`, `line_sequence`, `shared_paths`, `split_by_point` | Exact; every output coordinate is an input coordinate |
| `convex_hull` | Exact; the hull's vertices are input points |
| `concave_hull` | The threshold is a selection rule in `f64`; the result, a valid polygon of input vertices that contains every input point, is certified exactly or refused |
| `delaunay` | Exact and canonical; every decision is `orient2d` or `incircle`, and cocircular ties are broken by a fixed rule, so the triangulation depends only on the point set |
| `simplify` | The tolerance is decided exactly, so every dropped vertex is within it; which vertex splits a chord is an `f64` choice; the result is vouched exactly or refused |
| `simplify_vw` | Vertex choice in `f64`; the result is vouched exactly or refused |
| `simplify_preserve_topology` | The tolerance is decided exactly, every topological check is exact, and the result is vouched exactly |
| `split_pinches` | Exact; the loops are runs of the ring's own edges |
| `coverage_validate`, `coverage_validate_with_gap` | Exact, including the gap-width test |
| `coverage_simplify` | Every removal is decided by exact topology checks, shared edges are simplified once, and the result is checked exactly |
| `coverage_union`, `polygonize_noded` | Exact; every output vertex is an input vertex |

The `codec` module is a deterministic binary encoding of every type,
round-trip exact and validating on decode. The `index` module answers
candidate queries over polygon parts and edges, with no false negatives.

## Examples

```rust
use geometres::ops::{area, distance, length, validate};
use geometres::predicates::{relate, touches};
use geometres::{Coord2d, CoordSeq, LineString, LinearRing, Polygon};

let square = |x0: f64| {
    let coords = [(x0, 0.0), (x0 + 1.0, 0.0), (x0 + 1.0, 1.0), (x0, 1.0)]
        .iter()
        .map(|&(x, y)| Coord2d::new(x, y))
        .collect();
    let ring = LinearRing::new(CoordSeq::new(coords)).expect("valid ring");
    Polygon::new_simple(ring).expect("valid polygon")
};

// Two unit squares that share an edge.
let (a, b) = (square(0.0), square(1.0));

// One exact DE-9IM matrix, read by every predicate.
let r = relate(&a, &b).expect("valid operands");
assert_eq!(r.matrix().to_string(), "FF2F11212");
assert!(r.touches() && !r.overlaps());
assert!(touches(&a, &b).expect("valid operands"));

// Measurements: an exact zero distance on contact, and a certified area.
assert_eq!(distance(&a, &b).expect("valid operands"), 0.0);
assert_eq!(area(&a), 1.0);

// Every edge length is correctly rounded, so the 3-4-5 triangle is exact.
let line = LineString::new(CoordSeq::new(vec![Coord2d::new(0.0, 0.0), Coord2d::new(3.0, 4.0)]))
    .expect("valid line");
assert_eq!(length(&line), 5.0);

// Validation reports every reason, by ring and vertex; here, a clockwise exterior.
let clockwise = CoordSeq::new(vec![
    Coord2d::new(0.0, 0.0),
    Coord2d::new(0.0, 1.0),
    Coord2d::new(1.0, 1.0),
    Coord2d::new(1.0, 0.0),
]);
assert!(!validate(&[clockwise]).is_empty());
```

## Tested targets

The full test suite passes on:

| Target | How it was tested |
|---|---|
| `x86_64-pc-windows-msvc` | Native; release profile |
| `x86_64-unknown-linux-gnu` | Native; release profile |
| `x86_64-unknown-none` | Build only (`no_std` check) |
| `thumbv7em-none-eabihf` | Build only (`no_std` check, no 64-bit atomics) |

## What it does not do

- **It constructs no coordinates.** Intersection points, offsets, centroids,
and rounding belong to algorithms built on top of this crate, which vouch for
their results with its exact primitives (the `exact`, `accum`, and `codec`
modules).
- **It repairs nothing.** An invalid geometry is reported, by `validate`, not
made valid.
- **It reads no files and knows no coordinate reference systems.** It takes
coordinates as `f64` values and returns geometric results.

## Design

- `#![no_std]` with `alloc`. The `unstable-counters` diagnostic feature,
outside semver, needs `std`.
- `#![forbid(unsafe_code)]`.
- Depends on [`arithmetica`](https://crates.io/crates/arithmetica) for exact
predicates, [`elementa`](https://crates.io/crates/elementa) for correctly
rounded floating-point functions, and [`situs`](https://crates.io/crates/situs)
for spatial indexing. No `situs` type appears in the public API.
- Minimum supported Rust version: 1.88, edition 2024.

## Documentation

API documentation is on [docs.rs](https://docs.rs/geometres). Each
operation's documentation states its guarantee and the argument behind it.

## References

- *OpenGIS Implementation Standard for Geographic Information, Simple Feature Access, Part 1: Common Architecture.* OGC 06-103r4, version 1.2.1. Open Geospatial Consortium, 2011. The DE-9IM matrix and the named predicates.
- T. Ogita, S. M. Rump, and S. Oishi. "Accurate Sum and Dot Product." *SIAM Journal on Scientific Computing* 26(6), 2005, pp. 1955–1988. The compensated dot product behind area and length.
- U. Ramer. "An Iterative Procedure for the Polygonal Approximation of Plane Curves." *Computer Graphics and Image Processing* 1(3), 1972, pp. 244–256.
- D. H. Douglas and T. K. Peucker. "Algorithms for the Reduction of the Number of Points Required to Represent a Digitized Line or its Caricature." *The Canadian Cartographer* 10(2), 1973, pp. 112–122.
- M. Visvalingam and J. D. Whyatt. "Line Generalisation by Repeated Elimination of Points." *The Cartographic Journal* 30(1), 1993, pp. 46–51.
- A. M. Andrew. "Another Efficient Algorithm for Convex Hulls in Two Dimensions." *Information Processing Letters* 9(5), 1979, pp. 216–219.
- A. Bowyer. "Computing Dirichlet Tessellations." *The Computer Journal* 24(2), 1981, pp. 162–166.
- D. F. Watson. "Computing the n-dimensional Delaunay Tessellation with Application to Voronoi Polytopes." *The Computer Journal* 24(2), 1981, pp. 167–172.
- O. Devillers, S. Pion, and M. Teillaud. "Walking in a Triangulation." *International Journal of Foundations of Computer Science* 13(2), 2002, pp. 181–199.
- T. Eiter and H. Mannila. "Computing Discrete Fréchet Distance." Technical Report CD-TR 94/64, Christian Doppler Laboratory for Expert Systems, TU Wien, 1994.
- A. Hatcher. *Algebraic Topology.* Cambridge University Press, 2002. Theorem 3.44, behind the count of a polygon's interior components.

## License

Licensed under either of

- Apache License, Version 2.0 ([LICENSE-APACHE](LICENSE-APACHE))
- MIT license ([LICENSE-MIT](LICENSE-MIT))

at your option. See also [NOTICE](NOTICE).

Unless you explicitly state otherwise, any contribution intentionally
submitted for inclusion in the work by you, as defined in the Apache-2.0
license, shall be dual licensed as above, without any additional terms or
conditions.
