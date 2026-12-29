#![forbid(unsafe_code)]
//! Astronomical events on closed UT1 intervals. All positions are apparent,
//! of date. Supply a DE archive or any other [EphemerisSource] covering the
//! interval, light time, and (for eclipses) the surrounding syzygy.
//!
//! The solvers work in days relative to a two-part Julian date. The numerical
//! tolerance does not include errors in the ephemeris, Delta T or atmosphere.
//!
//! ```
//! use malik_eph_events::{Events, JulianDate, Eclipse, EphError};
//! use malik_eph_format::MephReader;
//!
//! fn eclipses_2026(data: &[u8]) -> Result<Vec<Eclipse>, EphError> {
//!     let source = MephReader::new(data)?;
//!     let start = JulianDate::from_f64(2461041.5);
//!     Events::new(&source).find_solar_eclipses(start, start.add_days(365.0))
//! }
//! ```
mod angles;
mod eclipse;
mod horizon;
mod solve;

pub use angles::*;
pub use eclipse::*;
pub use horizon::*;
pub use malik_eph_astrometry::EphemerisSource;
pub use malik_eph_core::{Body, EphError, JulianDate};

use malik_eph_astrometry::{to_spherical, vector_in_frame, FrameOfDate};
use malik_eph_core::{CoordFrame, Vec3, AU_METERS, EARTH_EQUATORIAL_RADIUS_M};
use malik_eph_time::{gast_rad, ut1_to_tt};

type Result<T> = std::result::Result<T, EphError>;

/// Bind a source once for repeated searches without global state.
pub struct Events<'a, S: ?Sized> {
    source: &'a S,
}

impl<'a, S: EphemerisSource + ?Sized> Events<'a, S> {
    pub fn new(source: &'a S) -> Self {
        Self { source }
    }

    fn ecliptic(&self, body: Body, ut: JulianDate) -> Result<(f64, f64)> {
        let v = vector_in_frame(
            self.source,
            body,
            ut1_to_tt(ut),
            CoordFrame::EclipticTropicalOfDate,
        )?
        .0;
        let (lon, lat, r) = to_spherical(v);
        if !r.is_finite() || r == 0.0 {
            return Err(EphError::InvalidArgument("invalid ecliptic vector"));
        }
        Ok((lon, lat))
    }

    // True equator of date, in equatorial Earth radii.
    fn equatorial(&self, body: Body, ut: JulianDate) -> Result<Vec3> {
        let v = vector_in_frame(
            self.source,
            body,
            ut1_to_tt(ut),
            CoordFrame::EquatorialOfDate,
        )?
        .0;
        if !v.norm().is_finite() || v.norm() == 0.0 {
            return Err(EphError::InvalidArgument("invalid equatorial vector"));
        }
        Ok(v * (AU_METERS / EARTH_EQUATORIAL_RADIUS_M))
    }
}

fn gast(ut: JulianDate) -> f64 {
    let tt = ut1_to_tt(ut);
    let frame = FrameOfDate::new(tt);
    gast_rad(ut, tt, frame.dpsi_rad, frame.mean_obliquity_rad)
}

pub fn crate_ready() -> bool {
    true
}

#[cfg(test)]
mod tests;
