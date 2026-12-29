//! Geocentric apparent place pipeline (USNO NOVAS / *Explanatory Supplement* formulation):
//! barycentric Earth reconstruction, light-time iteration, solar gravitational light
//! deflection, relativistic (Lorentz) annual aberration and rotation to the true equator /
//! true ecliptic of date.

use malik_eph_core::{
    wrap_deg_360, wrap_deg_signed_180, ApparentPosition, Body, CoordFrame, EphError, JulianDate,
    QualityFlag, StateVector, Vec3, EMRAT_DE441, LIGHT_TIME_DAYS_PER_AU, SPEED_OF_LIGHT_AU_PER_DAY,
    TWO_GM_SUN_OVER_C2_AU,
};
use malik_eph_format::{EphemerisArchive, MephReader};
use malik_eph_time::tt_to_tdb;

use crate::frames::FrameOfDate;
use crate::lunar;

/// Half-step (days) of the symmetric finite difference used for speeds.
pub const SPEED_STEP_DAYS: f64 = 1e-4;

/// Number of light-time refinements after the initial geometric estimate.
pub const LIGHT_TIME_ITERATIONS: usize = 3;

/// Source of ICRS state vectors (AU, AU/day) on the TDB time scale.
///
/// Convention (JPL DE): [`Body::Moon`] is **geocentric**; every other body (including
/// [`Body::Sun`] and [`Body::EarthMoonBarycenter`]) is **barycentric** (SSB).
pub trait EphemerisSource {
    /// State of `body` at `jd_tdb`.
    fn state(&self, body: Body, jd_tdb: JulianDate)
        -> Result<(StateVector, QualityFlag), EphError>;

    /// Earth/Moon mass ratio of the underlying ephemeris.
    fn emrat(&self) -> f64 {
        EMRAT_DE441
    }
}

impl EphemerisSource for MephReader<'_> {
    fn state(
        &self,
        body: Body,
        jd_tdb: JulianDate,
    ) -> Result<(StateVector, QualityFlag), EphError> {
        MephReader::state(self, body, jd_tdb)
    }

    fn emrat(&self) -> f64 {
        MephReader::emrat(self)
    }
}

impl EphemerisSource for EphemerisArchive<'_> {
    fn state(
        &self,
        body: Body,
        jd_tdb: JulianDate,
    ) -> Result<(StateVector, QualityFlag), EphError> {
        EphemerisArchive::state(self, body, jd_tdb)
    }

    fn emrat(&self) -> f64 {
        self.packs().first().map_or(EMRAT_DE441, |p| p.emrat())
    }
}

impl<S: EphemerisSource + ?Sized> EphemerisSource for &S {
    fn state(
        &self,
        body: Body,
        jd_tdb: JulianDate,
    ) -> Result<(StateVector, QualityFlag), EphError> {
        (**self).state(body, jd_tdb)
    }

    fn emrat(&self) -> f64 {
        (**self).emrat()
    }
}

/// Barycentric Earth state from the EMB and the geocentric Moon:
/// `r_E = r_EMB − r_Moon / (1 + emrat)` (same for velocity and acceleration).
pub fn earth_barycentric<S: EphemerisSource + ?Sized>(
    src: &S,
    jd_tdb: JulianDate,
) -> Result<(StateVector, QualityFlag), EphError> {
    let (emb, q1) = src.state(Body::EarthMoonBarycenter, jd_tdb)?;
    let (moon, q2) = src.state(Body::Moon, jd_tdb)?;
    let k = 1.0 / (1.0 + src.emrat());
    Ok((
        StateVector {
            pos: emb.pos - moon.pos * k,
            vel: emb.vel - moon.vel * k,
            acc: emb.acc - moon.acc * k,
        },
        worst(q1, q2),
    ))
}

/// Barycentric (SSB) state of any physical body, rebuilding the Moon from EMB + geocentric Moon.
pub fn body_barycentric<S: EphemerisSource + ?Sized>(
    src: &S,
    body: Body,
    jd_tdb: JulianDate,
) -> Result<(StateVector, QualityFlag), EphError> {
    match body {
        Body::Moon => {
            let (emb, q1) = src.state(Body::EarthMoonBarycenter, jd_tdb)?;
            let (moon, q2) = src.state(Body::Moon, jd_tdb)?;
            let k = src.emrat() / (1.0 + src.emrat());
            Ok((
                StateVector {
                    pos: emb.pos + moon.pos * k,
                    vel: emb.vel + moon.vel * k,
                    acc: emb.acc + moon.acc * k,
                },
                worst(q1, q2),
            ))
        }
        Body::Earth => earth_barycentric(src, jd_tdb),
        _ => src.state(body, jd_tdb),
    }
}

/// Least reliable of two quality flags.
#[inline]
pub(crate) fn worst(a: QualityFlag, b: QualityFlag) -> QualityFlag {
    if (b as u8) > (a as u8) {
        b
    } else {
        a
    }
}

/// Gravitational deflection of light by the Sun (PPN γ = 1, vector form of the
/// *Explanatory Supplement* / NOVAS `grav_vec`).
///
/// - `p`: geocentric (observer -> body) vector,
/// - `q`: heliocentric (Sun -> body) vector,
/// - `e`: heliocentric (Sun -> observer) vector.
///
/// Returns the deflected vector with the same length as `p`.
pub fn solar_light_deflection(p: Vec3, q: Vec3, e: Vec3) -> Vec3 {
    let pmag = p.norm();
    let emag = e.norm();
    let qmag = q.norm();
    if pmag == 0.0 || emag == 0.0 || qmag == 0.0 {
        return p;
    }
    let ph = p * (1.0 / pmag);
    let eh = e * (1.0 / emag);
    let qh = q * (1.0 / qmag);
    let pdotq = ph.dot(qh);
    let edotp = eh.dot(ph);
    let qdote = qh.dot(eh);
    // Body (almost) exactly behind the Sun: formula singular, deflection undefined.
    let fac2 = 1.0 + qdote;
    if fac2.abs() < 1e-10 {
        return p;
    }
    let fac1 = TWO_GM_SUN_OVER_C2_AU / emag;
    let d = ph + (eh * pdotq - qh * edotp) * (fac1 / fac2);
    d.normalized() * pmag
}

/// Exact special-relativistic (Lorentz) annual aberration of the vector `p` (AU) for an
/// observer moving with barycentric velocity `v_obs` (AU/day). Returns a vector of length `|p|`.
pub fn relativistic_aberration(p: Vec3, v_obs: Vec3) -> Vec3 {
    let pmag = p.norm();
    let vmag = v_obs.norm();
    if pmag == 0.0 || vmag == 0.0 {
        return p;
    }
    let u = p * (1.0 / pmag);
    let beta = v_obs * (1.0 / SPEED_OF_LIGHT_AU_PER_DAY);
    let b2 = beta.norm_sq();
    let gamma_inv = (1.0 - b2).sqrt();
    let f1 = u.dot(beta);
    let f2 = 1.0 + f1 / (1.0 + gamma_inv);
    let out = (u * gamma_inv + beta * f2) * (1.0 / (1.0 + f1));
    out.normalized() * pmag
}

/// Result of the geometric part of the reduction at one instant.
#[derive(Debug, Clone, Copy)]
pub struct GeocentricPlace {
    /// Astrometric geocentric vector (light-time corrected only), ICRS, AU.
    pub astrometric_icrs: Vec3,
    /// Apparent geocentric vector (light-time, deflection, aberration), GCRS ≈ ICRS axes, AU.
    pub apparent_icrs: Vec3,
    /// Light-time (days).
    pub light_time_days: f64,
    pub quality: QualityFlag,
}

/// Runs the geocentric reduction for a physical `body` at TT instant `jd_tt`.
pub fn geocentric_place<S: EphemerisSource + ?Sized>(
    src: &S,
    body: Body,
    jd_tt: JulianDate,
) -> Result<GeocentricPlace, EphError> {
    if matches!(body, Body::Earth) {
        return Err(EphError::InvalidArgument(
            "geocentric position of the Earth is undefined",
        ));
    }
    let t = tt_to_tdb(jd_tt);
    let (earth, qe) = earth_barycentric(src, t)?;
    let (b0, _) = body_barycentric(src, body, t)?;
    let mut tau = (b0.pos - earth.pos).norm() * LIGHT_TIME_DAYS_PER_AU;
    let mut pos = b0.pos;
    let mut quality = qe;
    for _ in 0..LIGHT_TIME_ITERATIONS {
        let (b, qb) = body_barycentric(src, body, t.add_days(-tau))?;
        pos = b.pos;
        quality = worst(qe, qb);
        tau = (pos - earth.pos).norm() * LIGHT_TIME_DAYS_PER_AU;
    }
    let p = pos - earth.pos;

    let deflected = if matches!(body, Body::Sun) {
        p
    } else {
        // Sun at the retarded epoch of the body for q, at the observation epoch for e.
        let (sun_obs, _) = src.state(Body::Sun, t)?;
        let (sun_ret, _) = src.state(Body::Sun, t.add_days(-tau))?;
        solar_light_deflection(p, pos - sun_ret.pos, earth.pos - sun_obs.pos)
    };
    let apparent = relativistic_aberration(deflected, earth.vel);
    Ok(GeocentricPlace {
        astrometric_icrs: p,
        apparent_icrs: apparent,
        light_time_days: tau,
        quality,
    })
}

/// Cartesian vector (AU) of `body` in `frame` at TT instant `jd_tt`.
///
/// Physical bodies go through the full apparent reduction (`Icrs` returns the astrometric
/// light-time corrected place); lunar orbital points come from [`crate::lunar`].
pub fn vector_in_frame<S: EphemerisSource + ?Sized>(
    src: &S,
    body: Body,
    jd_tt: JulianDate,
    frame: CoordFrame,
) -> Result<(Vec3, QualityFlag), EphError> {
    let fod = FrameOfDate::new(jd_tt);
    if lunar::is_lunar_point(body) {
        let (v_ecl, q) = lunar::lunar_point_ecliptic(src, body, jd_tt, &fod)?;
        let v = match frame {
            CoordFrame::EclipticTropicalOfDate => v_ecl,
            CoordFrame::EquatorialOfDate => malik_eph_core::Mat3::rot_x(fod.true_obliquity_rad)
                .transpose()
                .mul_vec(v_ecl),
            CoordFrame::Icrs => fod.icrs_to_true_ecliptic.transpose().mul_vec(v_ecl),
        };
        return Ok((v, q));
    }
    let place = geocentric_place(src, body, jd_tt)?;
    let v = match frame {
        CoordFrame::EclipticTropicalOfDate => {
            fod.icrs_to_true_ecliptic.mul_vec(place.apparent_icrs)
        }
        CoordFrame::EquatorialOfDate => fod.icrs_to_true_equator.mul_vec(place.apparent_icrs),
        CoordFrame::Icrs => place.astrometric_icrs,
    };
    Ok((v, place.quality))
}

/// Spherical coordinates `(lon_deg in [0,360), lat_deg, r)` of a Cartesian vector.
pub fn to_spherical(v: Vec3) -> (f64, f64, f64) {
    let rxy = v.x.hypot(v.y);
    let lon = wrap_deg_360(v.y.atan2(v.x).to_degrees());
    let lat = v.z.atan2(rxy).to_degrees();
    (lon, lat, v.norm())
}

/// Apparent geocentric position of `body` at `jd_tt` (TT) in `frame`, with speeds from a
/// symmetric finite difference over `±SPEED_STEP_DAYS` of the full reduction (precession,
/// nutation, light-time, deflection and aberration all included).
pub fn apparent_position<S: EphemerisSource + ?Sized>(
    src: &S,
    body: Body,
    jd_tt: JulianDate,
    frame: CoordFrame,
) -> Result<ApparentPosition, EphError> {
    let (v0, quality) = vector_in_frame(src, body, jd_tt, frame)?;
    let (vm, _) = vector_in_frame(src, body, jd_tt.add_days(-SPEED_STEP_DAYS), frame)?;
    let (vp, _) = vector_in_frame(src, body, jd_tt.add_days(SPEED_STEP_DAYS), frame)?;
    let (lon, lat, r) = to_spherical(v0);
    let (lon_m, lat_m, r_m) = to_spherical(vm);
    let (lon_p, lat_p, r_p) = to_spherical(vp);
    let h2 = 2.0 * SPEED_STEP_DAYS;
    Ok(ApparentPosition {
        lon_deg: lon,
        lat_deg: lat,
        distance_au: r,
        lon_speed_deg_per_day: wrap_deg_signed_180(lon_p - lon_m) / h2,
        lat_speed_deg_per_day: (lat_p - lat_m) / h2,
        dist_speed_au_per_day: (r_p - r_m) / h2,
        quality,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn aberration_magnitude_is_about_20_arcsec() {
        // Observer moving at 30 km/s perpendicular to the line of sight.
        let v = Vec3::new(0.0, 30.0e3 * 86_400.0 / malik_eph_core::AU_METERS, 0.0);
        let p = Vec3::new(1.0, 0.0, 0.0);
        let a = relativistic_aberration(p, v);
        let ang = a.y.atan2(a.x).to_degrees() * 3600.0;
        assert!((ang - 20.64).abs() < 0.05, "{ang}");
        assert!((a.norm() - 1.0).abs() < 1e-15);
    }

    #[test]
    fn deflection_at_limb_is_about_1_75_arcsec() {
        // Star direction grazing the solar limb seen from 1 AU.
        let rs = malik_eph_core::SUN_RADIUS_M / malik_eph_core::AU_METERS;
        let e = Vec3::new(-1.0, 0.0, 0.0); // Sun -> observer
        let p = Vec3::new(1.0e6, rs * 1.0e6, 0.0); // very distant source just past the limb
        let q = p - e;
        let d = solar_light_deflection(p, q, e);
        let ang = (d.normalized().y.atan2(d.normalized().x) - p.y.atan2(p.x)).to_degrees() * 3600.0;
        assert!((ang - 1.75).abs() < 0.02, "{ang}");
    }
}
