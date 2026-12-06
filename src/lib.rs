// src/lib.rs

//! Exact, non-constructive computational geometry over `f64` coordinates.
//!
//! `geometres` provides validated geometry types, the complete DE-9IM matrix
//! and the predicates read from it, validation that reports every
//! invalidity, and measurements whose sign is certified and whose magnitude
//! carries a documented bound. Every sign decision is an exact predicate from
//! the `arithmetica` crate, so no predicate returns a plausible wrong answer
//! on near-degenerate input. The name is the Greek *geōmétrēs*, a measurer
//! of land.
//!
//! # Guarantees
//!
//! - **Every public function validates, decides a predicate exactly, or
//!   returns a bounded quantity.** A quantity's sign is certified and its
//!   magnitude has a documented bound ([`ops::area`], [`ops::length`],
//!   [`accum::Accum`]).
//! - **No public function returns a coordinate that is not an input
//!   coordinate.** Selecting among input values is allowed; computing new
//!   ones is not.
//! - **Every value that exists is valid.** Each constructor validates, so a
//!   value has passed its checks. The two checks construction leaves to
//!   later are reported by [`ops::validity_issues`].
//! - **No result depends on the platform's math library.** Every
//!   floating-point function the crate calls comes from the `elementa`
//!   crate and is correctly rounded.
//!
//! # What it does not do
//!
//! - **It constructs no coordinates.** Algorithms that do (the planar
//!   arrangement, rounding to `f64`, overlay, offset, centroid, and
//!   tessellation) are built on top of this crate and vouch for their results
//!   with its primitives. The [`exact`], [`accum`], and [`codec`] modules are
//!   the public surface they use.
//! - **It knows no formats.** It takes coordinates as `f64` values and
//!   returns geometric results, with no knowledge of GIS file formats,
//!   coordinate reference systems, or geographic features.
//!
//! # `no_std` with `alloc`
//!
//! The library needs only `core` and `alloc`. The `unstable-counters` diagnostic
//! feature, outside semver, needs `std`.

#![cfg_attr(not(test), no_std)]
#![forbid(unsafe_code)]
#![cfg_attr(docsrs, feature(doc_cfg))]
#![deny(clippy::unwrap_used)]
#![warn(missing_docs)]
#![warn(
    clippy::std_instead_of_core,
    clippy::std_instead_of_alloc,
    clippy::alloc_instead_of_core
)]

extern crate alloc;
// Only the unstable counters need `std`, for their per-thread state; every
// other build of the library links `core` and `alloc` alone. Nothing else in
// the library may name `std`, and `clippy.toml` and the crate's `std` lints
// hold it to that.
#[cfg(feature = "unstable-counters")]
extern crate std;

/// Increments a counter of the `counters` module by one, or by `$n`, on the
/// calling thread.
///
/// Without the `unstable-counters` feature this expands to an empty block:
/// the argument is not evaluated and nothing is compiled. Crate-internal; the
/// counters are read through `counters::snapshot`.
macro_rules! count {
    ($name:ident) => {
        count!($name, 1u64)
    };
    ($name:ident, $n:expr) => {{
        #[cfg(feature = "unstable-counters")]
        {
            $crate::counters::add(|c| &c.$name, u64::try_from($n).unwrap_or(u64::MAX));
        }
    }};
}
pub(crate) use count;

pub mod accum;
pub mod codec;
#[cfg(feature = "unstable-counters")]
pub mod counters;

/// Not API: outside semver, and may change or disappear in any release.
///
/// It exists only to hold this `compile_fail` doctest, which proves that
/// without the `unstable-counters` feature the counters do not exist: the
/// item is compiled only then, and the doctest must fail to compile because
/// `geometres::counters` cannot be found.
///
/// ```compile_fail,E0433
/// let _ = geometres::counters::snapshot();
/// ```
#[cfg(not(feature = "unstable-counters"))]
#[doc(hidden)]
pub mod __counters_absent_check {}
pub mod error;
pub mod exact;
pub mod index;
mod minmax;
mod once;
pub mod ops;
pub mod predicates;
pub mod prepared;
pub mod topology;
pub mod types;

#[cfg(feature = "3d")]
#[cfg_attr(docsrs, doc(cfg(feature = "3d")))]
pub mod types3d;

pub use error::GeometryError;
pub use types::{
    Coord2d, CoordSeq, LineString, LinearRing, MultiLineString, MultiPoint, MultiPolygon, Point,
    Polygon,
};

#[cfg(feature = "3d")]
#[cfg_attr(docsrs, doc(cfg(feature = "3d")))]
pub use types3d::{
    Coord3d, CoordSeq3d, LineString3d, LinearRing3d, MultiPolygon3d, Point3d, Polygon3d,
};
