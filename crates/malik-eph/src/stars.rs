//! Uniform space motion with differential light time (Butkevich & Lindegren,
//! A&A 570, A62, 2014). The catalogue epoch is a *reception* epoch.
use crate::{
    astrometry::{self, FrameOfDate, ARCSEC_TO_RAD, SPEED_STEP_DAYS},
    core::{
        wrap_deg_signed_180, StateVector, Vec3, AU_METERS, JD_J2000, SECONDS_PER_DAY,
        SPEED_OF_LIGHT_AU_PER_DAY as C,
    },
    time, ApparentPosition, Body, CalendarMode, CoordFrame, EphError, Ephemeris, JulianDate,
    QualityFlag, Result, FIXED_STARS,
};

/// Six-parameter ICRS record at J2000. Proper motions are per Julian year.
/// Radial velocity is positive for recession.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FixedStar {
    pub name: &'static str,
    pub hip: u32,
    pub ra_deg: f64,
    pub dec_deg: f64,
    pub pm_ra_cos_dec_mas_yr: f64,
    pub pm_dec_mas_yr: f64,
    pub parallax_mas: f64,
    pub radial_velocity_km_s: f64,
}

pub(crate) fn check_date(tt: JulianDate) -> Result<()> {
    time::jd_to_calendar(tt, CalendarMode::Auto).map(|_| ())
}

impl FixedStar {
    /// ASCII case-insensitive IAU name. Also accepts the Spanish Aldebarán.
    pub fn by_name(name: &str) -> Option<&'static Self> {
        let name = match name.trim() {
            "Aldebarán" | "aldebarán" | "ALDEBARÁN" => "Aldebaran",
            other => other,
        };
        FIXED_STARS
            .iter()
            .find(|s| s.name.eq_ignore_ascii_case(name))
    }

    pub fn by_hip(hip: u32) -> Option<&'static Self> {
        FIXED_STARS.iter().find(|s| s.hip == hip)
    }

    /// Astrometric barycentric ICRS vector (AU) at TT, without annual effects.
    /// No planetary archive required.
    pub fn barycentric_icrs(&self, tt: JulianDate) -> Result<Vec3> {
        check_date(tt)?;
        Ok(self.ray(tt, StateVector::default())?.0)
    }

    // Astrometric ray and range rate, AU and AU/day. Use the measured Doppler
    // RV as a kinematic estimate. Convert observed angular rates to transverse
    // velocity at emission via dt_reception / dt_emission = 1 + vr/c.
    fn ray(&self, tt: JulianDate, observer: StateVector) -> Result<(Vec3, f64)> {
        const MAS: f64 = ARCSEC_TO_RAD / 1000.0;
        if !(0.0..360.0).contains(&self.ra_deg)
            || !(-90.0..=90.0).contains(&self.dec_deg)
            || !self.parallax_mas.is_finite()
            || self.parallax_mas <= 0.0
        {
            return Err(EphError::InvalidArgument(
                "invalid stellar coordinates or parallax",
            ));
        }
        let (sa, ca) = self.ra_deg.to_radians().sin_cos();
        let (sd, cd) = self.dec_deg.to_radians().sin_cos();
        let u = Vec3::new(cd * ca, cd * sa, sd);
        let east = Vec3::new(-sa, ca, 0.0);
        let north = u.cross(east);
        let d = 1.0 / (self.parallax_mas * MAS);
        let vr = self.radial_velocity_km_s * 1000.0 * SECONDS_PER_DAY / AU_METERS;
        let mu = east * self.pm_ra_cos_dec_mas_yr + north * self.pm_dec_mas_yr;
        let v = u * vr + mu * (MAS / 365.25 * d * (1.0 + vr / C));
        if !v.norm_sq().is_finite() || v.norm_sq() >= C * C {
            return Err(EphError::InvalidArgument("invalid stellar velocity"));
        }

        // Solve t_emit = t - (|d*u + v*t_emit - observer| - d)/c.
        // Rationalize the range difference to retain precision for distant stars.
        let days = (tt.high - JD_J2000) + tt.low;
        let mut emit = days;
        for _ in 0..8 {
            let shift = v * emit - observer.pos;
            let ray = u * d + shift;
            let range = ray.norm();
            let delta = (2.0 * d * u.dot(shift) + shift.norm_sq()) / (range + d);
            let dir = ray.normalized();
            let slope = 1.0 + dir.dot(v) / C;
            let correction = (emit - days + delta / C) / slope;
            if correction.abs() < 1e-9 && range > 0.0 {
                // Implicit derivative, avoiding differences of parsec-scale ranges.
                return Ok((ray, dir.dot(v - observer.vel) / slope));
            }
            emit -= correction;
        }
        Err(EphError::ConvergenceFailure("stellar light time"))
    }
}

impl Ephemeris<'_> {
    /// Geocentric star at UT1. See [Self::star_tt] for archive requirements.
    pub fn star_ut(
        &self,
        star: &FixedStar,
        ut: JulianDate,
        frame: CoordFrame,
    ) -> Result<ApparentPosition> {
        check_date(ut)?;
        self.star_tt(star, time::ut1_to_tt(ut), frame)
    }

    /// Geocentric star at TT. Requires EMB and Moon. Apparent frames also
    /// require the Sun. Allow ±SPEED_STEP_DAYS of TDB coverage for rates.
    pub fn star_tt(
        &self,
        star: &FixedStar,
        tt: JulianDate,
        frame: CoordFrame,
    ) -> Result<ApparentPosition> {
        check_date(tt)?;
        let at = |t| self.star_place(star, t, frame);
        let (lon_deg, lat_deg, distance_au, dist_speed_au_per_day) = at(tt)?;
        let (lm, bm, ..) = at(tt.add_days(-SPEED_STEP_DAYS))?;
        let (lp, bp, ..) = at(tt.add_days(SPEED_STEP_DAYS))?;
        Ok(ApparentPosition {
            lon_deg,
            lat_deg,
            distance_au,
            dist_speed_au_per_day,
            lon_speed_deg_per_day: wrap_deg_signed_180(lp - lm) / (2.0 * SPEED_STEP_DAYS),
            lat_speed_deg_per_day: (bp - bm) / (2.0 * SPEED_STEP_DAYS),
            quality: QualityFlag::Analytical,
        })
    }

    pub(crate) fn star_place(
        &self,
        star: &FixedStar,
        tt: JulianDate,
        frame: CoordFrame,
    ) -> Result<(f64, f64, f64, f64)> {
        let tdb = time::tt_to_tdb(tt);
        let (earth, _) = astrometry::earth_barycentric(self.archive(), tdb)?;
        let (p, rate) = star.ray(tt, earth)?;
        let vector = if frame == CoordFrame::Icrs {
            p
        } else {
            // Distant-source deflection: the ray passes the Sun near reception.
            let (sun, _) = self.archive().state(Body::Sun, tdb)?;
            let e = earth.pos - sun.pos;
            let deflected = astrometry::solar_light_deflection(p, p + e, e);
            let apparent = astrometry::relativistic_aberration(deflected, earth.vel);
            let axes = FrameOfDate::new(tt);
            if frame == CoordFrame::EquatorialOfDate {
                axes.icrs_to_true_equator.mul_vec(apparent)
            } else {
                axes.icrs_to_true_ecliptic.mul_vec(apparent)
            }
        };
        let (lon, lat, r) = astrometry::to_spherical(vector);
        Ok((lon, lat, r, rate))
    }
}
