#![forbid(unsafe_code)]
//! `.meph` v1: compact, deterministic Chebyshev ephemeris container for `Malik-Eph`.
//!
//! # Binary specification (all fields little-endian)
//!
//! ## Header (64 bytes)
//! | off | type    | field                                                   |
//! |-----|---------|---------------------------------------------------------|
//! | 0   | [u8; 4] | magic `MEPH`                                            |
//! | 4   | u16     | version = `1`                                           |
//! | 6   | u16     | flags (reserved, 0)                                     |
//! | 8   | u32     | header length = 64                                      |
//! | 12  | u32     | segment count `S`                                       |
//! | 16  | f64     | `start_jd` (min over segments, TDB)                     |
//! | 24  | f64     | `end_jd` (max over segments, TDB)                       |
//! | 32  | f64     | `emrat` (Earth/Moon mass ratio)                         |
//! | 40  | u64     | total file length in bytes                              |
//! | 48  | u64     | FNV-1a 64 of the whole file with this field as zeros    |
//! | 56  | [u8; 8] | reserved, 0                                             |
//!
//! ## Directory (`S` entries of 64 bytes, starting at offset 64)
//! | off | type | field                                   |
//! |-----|------|-----------------------------------------|
//! | 0   | u16  | `Body` id                               |
//! | 2   | u8   | `QualityFlag`                           |
//! | 3   | u8   | `Encoding` (0 = Float64, 1 = QuantizedI32) |
//! | 4   | u16  | Chebyshev degree `N` (`<= 64`)          |
//! | 6   | u16  | reserved                                |
//! | 8   | f64  | `segment_start_jd`                      |
//! | 16  | f64  | `segment_end_jd`                        |
//! | 24  | f64  | `granule_days` `g`                      |
//! | 32  | u64  | absolute `byte_offset` of payload       |
//! | 40  | u64  | `byte_len` of payload                   |
//! | 48  | u32  | granule count                           |
//! | 52  | [u8; 12] | reserved                            |
//!
//! ## Payload
//! Granule `i` covers `[start + i g, start + (i+1) g]`, normalized time
//! `t = (jd - mid) / (g/2) in [-1, 1]`.
//! - `Float64`: `x[0..=N], y[0..=N], z[0..=N]` as `f64` (`24 (N+1)` bytes).
//! - `QuantizedI32`: `c0_x, c0_y, c0_z: f64`, `scale: f32`, then `i32` values
//!   `q_k` for x, y, z (`k = 1..=N`) with `c_k = q_k * scale / k^2`
//!   (`28 + 12 N` bytes). The `k^2` weighting keeps the error of the
//!   derivative series bounded (velocity error `<= N scale / g`).
//!
//! When several segments of a body overlap, the first in directory order wins.

pub mod archive;
pub mod chebyshev;
pub mod checksum;
pub mod layout;
pub mod reader;
pub mod segment;
pub mod writer;

pub use archive::EphemerisArchive;
pub use chebyshev::{
    clenshaw_rva, clenshaw_rva_with, evaluate_state, fit_chebyshev_granule, MAX_DEGREE,
};
pub use layout::{Encoding, SegmentEntry, MAGIC, VERSION};
pub use reader::MephReader;
pub use segment::{fit_chebyshev_segment, ChebyshevSegment};
pub use writer::MephWriter;

/// Kept for workspace bootstrap compatibility.
pub fn crate_ready() -> bool {
    true
}
