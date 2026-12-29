//! Orientation of the Earth's axis (obliquity, nutation) and the rotation between
//! equatorial and ecliptic coordinates. Analytical, no `.meph` archive needed.
use crate::{
    astrometry::{to_spherical, FrameOfDate},
    core::{Mat3, Vec3},
    stars::check_date,
    time, EphError, JulianDate, Result,
};

/// Obliquity of the ecliptic and nutation of date, in degrees.
///
/// Mean obliquity IAU 2006 / Vondrak 2011, nutation IAU 2000B with the IAU 2006
/// adjustments: the same values used by positions, houses and sidereal time.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ObliquityNutation {
    /// Mean obliquity plus nutation in obliquity.
    pub true_obliquity_deg: f64,
    pub mean_obliquity_deg: f64,
    /// Nutation in longitude, Δψ.
    pub nutation_longitude_deg: f64,
    /// Nutation in obliquity, Δε.
    pub nutation_obliquity_deg: f64,
}

/// Obliquity and nutation at terrestrial time.
pub fn obliquity_nutation_tt(tt: JulianDate) -> Result<ObliquityNutation> {
    check_date(tt)?;
    let f = FrameOfDate::new(tt);
    Ok(ObliquityNutation {
        true_obliquity_deg: f.true_obliquity_rad.to_degrees(),
        mean_obliquity_deg: f.mean_obliquity_rad.to_degrees(),
        nutation_longitude_deg: f.dpsi_rad.to_degrees(),
        nutation_obliquity_deg: f.deps_rad.to_degrees(),
    })
}

/// Obliquity and nutation at UT1.
pub fn obliquity_nutation_ut(ut: JulianDate) -> Result<ObliquityNutation> {
    check_date(ut)?;
    obliquity_nutation_tt(time::ut1_to_tt(ut))
}

/// Rotates spherical coordinates (degrees) about the equinox axis by an angle:
/// `+obliquity` converts equatorial (RA, Dec) to ecliptic (longitude, latitude) and
/// `-obliquity` converts ecliptic to equatorial. Returns `([0, 360), [-90, 90])`.
pub fn cotrans(lon_deg: f64, lat_deg: f64, angle_deg: f64) -> Result<(f64, f64)> {
    if !(lon_deg.is_finite() && angle_deg.is_finite() && (-90.0..=90.0).contains(&lat_deg)) {
        return Err(EphError::InvalidArgument(
            "expected finite angles and a latitude in [-90, 90]",
        ));
    }
    let ((sl, cl), (sb, cb)) = (
        lon_deg.to_radians().sin_cos(),
        lat_deg.to_radians().sin_cos(),
    );
    let v = Mat3::rot_x(angle_deg.to_radians()).mul_vec(Vec3::new(cb * cl, cb * sl, sb));
    let (lon, lat, _) = to_spherical(v);
    Ok((lon, lat))
}
