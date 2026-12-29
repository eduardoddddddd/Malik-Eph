#![forbid(unsafe_code)]
//! Immutable ephemerides. UT means UT1, longitudes are positive east, and
//! searches include both endpoints. Allow extra coverage for light time,
//! finite differences and the syzygies surrounding an eclipse.
//!
//! ```
//! use malik_eph::{Body, CoordFrame, Ephemeris, EphError, JulianDate};
//! fn mars(bytes: &[u8], ut: JulianDate) -> Result<f64, EphError> {
//!     let eph = Ephemeris::from_bytes(bytes)?;
//!     Ok(eph.calc_ut(Body::Mars, ut, CoordFrame::EclipticTropicalOfDate)?.lon_deg)
//! }
//! ```
/// Compiles the Rust snippets of the project README, so that they cannot go stale.
#[cfg(doctest)]
#[doc = include_str!("../../../README.md")]
struct ReadmeDoctests;

mod catalog;
mod orientation;
mod sidereal;
mod stars;

pub use catalog::FIXED_STARS;
pub use malik_eph_astrometry as astrometry;
pub use malik_eph_core as core;
pub use malik_eph_events as events;
pub use malik_eph_format as format;
pub use malik_eph_houses as houses;
pub use malik_eph_time as time;
pub use orientation::{cotrans, obliquity_nutation_tt, obliquity_nutation_ut, ObliquityNutation};
pub use sidereal::Ayanamsa;
pub use stars::FixedStar;

pub use core::{
    ApparentPosition, Body, CoordFrame, EphError, HouseCusps, HouseSystem, JulianDate, QualityFlag,
};
pub use events::{
    Eclipse, EclipseKind, HorizonEvent, HorizonKind, HorizonOptions, LocalEclipse, Observer,
    Station, StationKind,
};
pub use format::{EphemerisArchive, MephReader};
pub use time::{CalendarDate, CalendarMode};

use astrometry::FrameOfDate;
use events::Events;
use std::{fs, io, path::Path};
use yoke::{Yoke, Yokeable};

type Result<T> = std::result::Result<T, EphError>;

// Keep the validated, borrowing readers tied to their backing buffers.
// Yoke checks covariance at compile time and drops the view before the bytes.
#[derive(Yokeable)]
struct View<'a>(EphemerisArchive<'a>);

enum Storage<'a> {
    Borrowed(EphemerisArchive<'a>),
    Owned(Yoke<View<'static>, Vec<Vec<u8>>>),
}

/// A validated archive shared by any number of readers, e.g. via
/// [`std::sync::Arc`]. Owned constructors return an `Ephemeris<'static>`;
/// borrowed constructors retain the lifetime of the underlying bytes.
pub struct Ephemeris<'a>(Storage<'a>);

impl Ephemeris<'static> {
    /// Takes ownership of a single pack without copying its payload.
    pub fn from_vec(bytes: Vec<u8>) -> Result<Self> {
        Self::from_packs(vec![bytes])
    }

    /// Takes packs in descending priority. Each lookup uses the first pack
    /// covering both body and time. The lunar pack supplies the mass ratio.
    pub fn from_packs(packs: Vec<Vec<u8>>) -> Result<Self> {
        if packs.is_empty() {
            return Err(EphError::InvalidArgument("expected at least one pack"));
        }
        let view = Yoke::<View<'static>, _>::try_attach_to_cart(packs, |buffers| {
            let mut archive = EphemerisArchive::new();
            for bytes in buffers {
                archive.push_bytes(bytes)?;
            }
            Ok::<_, EphError>(View(archive))
        })?;
        Ok(Self(Storage::Owned(view)))
    }

    /// Reads a .meph file and closes it before returning.
    pub fn from_path(path: impl AsRef<Path>) -> io::Result<Self> {
        Self::from_paths([path])
    }

    /// Reads a priority cascade (highest first). Parse errors are wrapped
    /// as [`io::ErrorKind::InvalidData`] with the original [`EphError`].
    pub fn from_paths(paths: impl IntoIterator<Item = impl AsRef<Path>>) -> io::Result<Self> {
        let packs = paths.into_iter().map(fs::read).collect::<io::Result<_>>()?;
        Self::from_packs(packs).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
    }
}

impl<'a> Ephemeris<'a> {
    /// Opens a borrowed .meph pack without copying the bytes.
    pub fn from_bytes(bytes: &'a [u8]) -> Result<Self> {
        let mut archive = EphemerisArchive::new();
        archive.push_bytes(bytes)?;
        Ok(Self::from_archive(archive))
    }

    /// Binds an existing cascade without parsing it again. An empty archive
    /// is sufficient for calendar, sidereal and house calculations.
    pub fn from_archive(archive: EphemerisArchive<'a>) -> Self {
        Self(Storage::Borrowed(archive))
    }

    /// Read-only access to the validated source.
    pub fn archive(&self) -> &EphemerisArchive<'_> {
        match &self.0 {
            Storage::Borrowed(archive) => archive,
            Storage::Owned(view) => &view.get().0,
        }
    }

    /// Geocentric angles, distance and daily speeds at UT1.
    pub fn calc_ut(
        &self,
        body: Body,
        ut: JulianDate,
        frame: CoordFrame,
    ) -> Result<ApparentPosition> {
        self.calc_tt(body, time::ut1_to_tt(ut), frame)
    }

    /// Geocentric position at terrestrial time. Angles in degrees, distance in AU.
    pub fn calc_tt(
        &self,
        body: Body,
        tt: JulianDate,
        frame: CoordFrame,
    ) -> Result<ApparentPosition> {
        if !tt.as_f64().is_finite() {
            return Err(EphError::InvalidArgument("non-finite Julian date"));
        }
        astrometry::apparent_position(self.archive(), body, tt, frame)
    }

    /// Cusps, angles and speeds using UT1 rotation and TT true obliquity.
    pub fn houses(
        &self,
        ut: JulianDate,
        lat_deg: f64,
        lon_deg: f64,
        system: HouseSystem,
    ) -> Result<HouseCusps> {
        let (gast, eps) = orientation(ut);
        houses::compute_houses(gast, lat_deg, lon_deg, eps, system)
    }

    /// Houses from local apparent sidereal angle and true obliquity, in degrees.
    pub fn houses_armc(
        &self,
        armc_deg: f64,
        lat_deg: f64,
        obliquity_deg: f64,
        system: HouseSystem,
    ) -> Result<HouseCusps> {
        houses::compute_houses_from_armc(armc_deg, lat_deg, obliquity_deg, system)
    }

    /// First solar return to a tropical longitude in the UT1 interval.
    pub fn solcross_ut(
        &self,
        target_deg: f64,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Option<JulianDate>> {
        Events::new(self.archive()).solcross_ut(target_deg, start, end)
    }

    /// First lunar return to a tropical longitude in the UT1 interval.
    pub fn mooncross_ut(
        &self,
        target_deg: f64,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Option<JulianDate>> {
        Events::new(self.archive()).mooncross_ut(target_deg, start, end)
    }

    /// First tropical crossing in either direction, or None if absent.
    pub fn longitude_crossing(
        &self,
        body: Body,
        target_deg: f64,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Option<JulianDate>> {
        Events::new(self.archive()).find_longitude_crossing(body, target_deg, start, end)
    }

    /// Changes between direct and retrograde motion in the UT1 interval.
    pub fn stations(&self, body: Body, start: JulianDate, end: JulianDate) -> Result<Vec<Station>> {
        Events::new(self.archive()).find_stations(body, start, end)
    }

    /// Topocentric risings, settings and both transits for a WGS84 site.
    pub fn rise_set_transit(
        &self,
        body: Body,
        start: JulianDate,
        end: JulianDate,
        site: Observer,
        options: HorizonOptions,
    ) -> Result<Vec<HorizonEvent>> {
        Events::new(self.archive()).find_rise_set_transit(body, start, end, site, options)
    }

    /// Global solar eclipses with maximum in the UT1 interval.
    pub fn solar_eclipses(&self, start: JulianDate, end: JulianDate) -> Result<Vec<Eclipse>> {
        Events::new(self.archive()).find_solar_eclipses(start, end)
    }

    /// Global lunar eclipses with maximum in the UT1 interval.
    pub fn lunar_eclipses(&self, start: JulianDate, end: JulianDate) -> Result<Vec<Eclipse>> {
        Events::new(self.archive()).find_lunar_eclipses(start, end)
    }

    /// Circumstances at a WGS84 site within one day of `near` (UT1).
    /// None means no global eclipse. A global eclipse may be invisible here.
    pub fn local_eclipse(&self, near: JulianDate, site: Observer) -> Result<Option<LocalEclipse>> {
        Events::new(self.archive()).local_eclipse_circumstances(
            near,
            site.geolat_deg,
            site.geolon_deg,
            site.height_m,
        )
    }

    /// Greenwich apparent sidereal time in degrees [0, 360) at UT1.
    pub fn sidereal_time(&self, ut: JulianDate) -> f64 {
        orientation(ut).0
    }

    /// Civil date to two-part JD, preserving the time scale of the input.
    pub fn julday(&self, date: CalendarDate, mode: CalendarMode) -> Result<JulianDate> {
        date.to_jd(mode)
    }

    /// Two-part JD to civil date, with day fraction measured from midnight.
    pub fn revjul(&self, jd: JulianDate, mode: CalendarMode) -> Result<CalendarDate> {
        time::jd_to_calendar(jd, mode)
    }
}

fn orientation(ut: JulianDate) -> (f64, f64) {
    let tt = time::ut1_to_tt(ut);
    let frame = FrameOfDate::new(tt);
    let gast = time::gast_deg(ut, tt, frame.dpsi_rad, frame.mean_obliquity_rad);
    (gast, frame.true_obliquity_rad.to_degrees())
}
