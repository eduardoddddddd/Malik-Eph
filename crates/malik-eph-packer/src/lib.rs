#![forbid(unsafe_code)]
//! `malik-eph-packer`: offline builder of `.meph` archives from public-domain NASA data.
//!
//! - [`daf`]: NAIF DAF/SPK `.bsp` reader (Chebyshev Type 2 / Type 3, `de440.bsp`,
//!   `de441.bsp`) plus a Type 2 writer.
//! - [`ascii_de`]: JPL DE ASCII `header.44x` + `ascp*.44x` parser.
//! - [`horizons`]: NASA JPL Horizons REST client (barycentric ICRF vectors).
//! - [`ias15`]: 15th-order Gauss-Radau integrator (Rein & Spiegel 2015).
//! - [`nbody`]: Sun + planets (DE441) + solar 1PN Schwarzschild force model, propagation.
//! - [`pack`]: Chebyshev re-fitting, quality-flag policy and the minor-body pipeline
//!   (Horizons anchors at 1600 / 2500 CE → −4000 / +4000).
//! - [`reference`]: NASA Horizons fixture, self-contained mini-pack and verification.
//! - [`validation`]: massive NASA Horizons validation fixture (apparent places of every
//!   body) and the official `de440s.bsp` download + re-pack.
//! - [`kepler`]: Standish approximate planets (offline fallback perturbers only).
//!
//! Storage convention: Moon geocentric, every other body SSB-relative; ICRF; AU, AU/day; TDB.

pub mod ascii_de;
pub mod constants;
pub mod daf;
pub mod ephemeris;
pub mod error;
pub mod horizons;
pub mod ias15;
pub mod kepler;
pub mod nbody;
pub mod pack;
pub mod reference;
pub mod validation;

pub use ascii_de::{parse_header, AsciiEphemeris, DeHeader};
pub use daf::{write_spk_type2, SpkFile, SpkSegment, SpkType2Segment};
pub use ephemeris::{barycentric, PlanetaryEphemeris, PosVel, TableEphemeris, TabulatedStates};
pub use error::{PackerError, Result};
pub use ias15::{Acceleration, DenseStep, Ias15, Ias15Config};
pub use kepler::KeplerPlanets;
pub use nbody::{Particle, Propagation, SunRef, Trajectory};
pub use pack::{
    fit_body, fit_trajectory, integrated_quality, pack_planetary, propagate_minor_bodies,
    write_meph, MinorBodyJob,
};
pub use reference::{build_reference_minipack, verify_pack, Fixture, VerifyRow};

/// Kept for workspace bootstrap compatibility.
pub fn crate_ready() -> bool {
    true
}
