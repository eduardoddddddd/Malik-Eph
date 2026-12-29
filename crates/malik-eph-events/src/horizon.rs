use crate::angles::angle_crosses;
use crate::solve::{crosses, root, span, TOL};
use crate::{gast, Body, EphError, EphemerisSource, Events, JulianDate, Result};
use malik_eph_core::{
    wrap_deg_signed_180, Vec3, EARTH_EQUATORIAL_RADIUS_M as R, EARTH_FLATTENING_WGS84,
    MOON_RADIUS_M, SUN_RADIUS_M,
};

/// Geodetic WGS84, east longitude positive.
#[derive(Debug, Clone, Copy)]
pub struct Observer {
    pub geolat_deg: f64,
    pub geolon_deg: f64,
    pub height_m: f64,
}

impl Observer {
    pub(crate) fn validate(self) -> Result<()> {
        if !(-90.0..=90.0).contains(&self.geolat_deg)
            || !(-180.0..=180.0).contains(&self.geolon_deg)
        {
            return Err(EphError::InvalidGeographicCoordinates {
                lat_deg: self.geolat_deg,
                lon_deg: self.geolon_deg,
            });
        }
        if !self.height_m.is_finite() || self.height_m <= -R * (1.0 - EARTH_FLATTENING_WGS84) {
            return Err(EphError::InvalidArgument("invalid observer height"));
        }
        Ok(())
    }

    // Geocentric position (Earth radii) and local vertical in the same frame.
    fn vectors(self, theta: f64) -> (Vec3, Vec3) {
        let (s, c) = self.geolat_deg.to_radians().sin_cos();
        let (st, ct) = theta.sin_cos();
        let k = (1.0 - EARTH_FLATTENING_WGS84).powi(2);
        let n = 1.0 / (c * c + k * s * s).sqrt();
        let h = self.height_m / R;
        let rho = (n + h) * c;
        (
            Vec3::new(rho * ct, rho * st, (n * k + h) * s),
            Vec3::new(c * ct, c * st, s),
        )
    }

    pub(crate) fn fundamental(self, mu: f64, d: f64) -> Vec3 {
        let p = self.vectors(mu + self.geolon_deg.to_radians()).0;
        let (s, c) = d.sin_cos();
        Vec3::new(p.y, p.z * c - p.x * s, p.x * c + p.z * s)
    }
}

#[derive(Debug, Clone, Copy)]
pub struct HorizonOptions {
    pub disc_center: bool,
    pub refraction: bool,
    pub pressure_hpa: f64,
    pub temperature_c: f64,
}

impl Default for HorizonOptions {
    fn default() -> Self {
        Self {
            disc_center: false,
            refraction: true,
            pressure_hpa: 1010.0,
            temperature_c: 10.0,
        }
    }
}

impl HorizonOptions {
    pub fn geometric() -> Self {
        Self {
            disc_center: true,
            refraction: false,
            ..Self::default()
        }
    }

    // Standard horizontal refraction at zero apparent altitude.
    fn lift(self) -> Result<f64> {
        if !self.refraction {
            return Ok(0.0);
        }
        if !(self.pressure_hpa >= 0.0
            && self.pressure_hpa.is_finite()
            && self.temperature_c > -273.15
            && self.temperature_c.is_finite())
        {
            return Err(EphError::InvalidArgument("invalid atmosphere"));
        }
        Ok(34.0 / 60.0 * (self.pressure_hpa / 1010.0) * (283.15 / (273.15 + self.temperature_c)))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HorizonKind {
    Rise,
    Set,
    UpperTransit,
    LowerTransit,
}

#[derive(Debug, Clone, Copy)]
pub struct HorizonEvent {
    pub jd: JulianDate,
    pub kind: HorizonKind,
    /// Unrefracted topocentric altitude of the centre.
    pub altitude_deg: f64,
}

// Equatorial radii (m), IAU planetary radii. Minor bodies treated as points.
fn radius(body: Body) -> f64 {
    match body {
        Body::Sun => SUN_RADIUS_M,
        Body::Moon => MOON_RADIUS_M,
        Body::Mercury => 2_439_700.0,
        Body::Venus => 6_051_800.0,
        Body::Mars => 3_396_200.0,
        Body::Jupiter => 71_492_000.0,
        Body::Saturn => 60_268_000.0,
        Body::Uranus => 25_559_000.0,
        Body::Neptune => 24_764_000.0,
        Body::Pluto => 1_188_300.0,
        _ => 0.0,
    }
}

pub(crate) struct Horizontal {
    pub altitude: f64,
    pub clearance: f64,
    hour: f64,
}

impl<S: EphemerisSource + ?Sized> Events<'_, S> {
    pub(crate) fn horizontal(
        &self,
        body: Body,
        jd: JulianDate,
        site: Observer,
        opts: HorizonOptions,
    ) -> Result<Horizontal> {
        let theta = gast(jd) + site.geolon_deg.to_radians();
        let (eye, up) = site.vectors(theta);
        // Vector subtraction includes horizontal parallax, also in centre mode.
        let ray = self.equatorial(body, jd)? - eye;
        let altitude = ray.dot(up).atan2(ray.cross(up).norm()).to_degrees();
        let limb = if opts.disc_center {
            0.0
        } else {
            (radius(body) / (R * ray.norm())).asin().to_degrees()
        };
        let hour = wrap_deg_signed_180((theta - ray.y.atan2(ray.x)).to_degrees());
        let clearance = altitude + limb + opts.lift()?;
        if !clearance.is_finite() {
            return Err(EphError::InvalidArgument("invalid horizontal position"));
        }
        Ok(Horizontal {
            altitude,
            clearance,
            hour,
        })
    }

    /// Events at the local astronomical horizon (no terrain or sea horizon dip).
    /// Circumpolar days can have transits alone.
    pub fn find_rise_set_transit(
        &self,
        body: Body,
        start: JulianDate,
        end: JulianDate,
        site: Observer,
        opts: HorizonOptions,
    ) -> Result<Vec<HorizonEvent>> {
        use HorizonKind::*;
        site.validate()?;
        let limit = span(start, end)?;
        let sample = |t| self.horizontal(body, start.add_days(t), site, opts);
        let alt = |t| Ok(sample(t)?.clearance);
        // Split at actual extrema, which can differ from meridian crossings
        // when declination changes quickly near a grazing rise or set.
        let slope = |t: f64| -> Result<f64> { Ok(alt(t + 1e-5)? - alt(t - 1e-5)?) };
        let mut out = Vec::new();
        let mut a = 0.0;
        let mut left = sample(a)?;
        let mut da = slope(a)?;
        loop {
            let b = (a + (left.clearance.abs() / 360.0).clamp(1.0 / 48.0, 1.0 / 8.0)).min(limit);
            let right = sample(b)?;
            let db = slope(b)?;
            for (shift, kind) in [(0.0, UpperTransit), (180.0, LowerTransit)] {
                let angle = |h: f64| wrap_deg_signed_180(h - shift);
                if angle_crosses(angle(left.hour), angle(right.hour)) {
                    let t = root(a, b, |t| Ok(angle(sample(t)?.hour)))?;
                    out.push((t, kind));
                }
            }
            let mut segment = |u, v, hu, hv| -> Result<()> {
                if crosses(hu, hv) && hu != hv {
                    out.push((root(u, v, alt)?, if hv > hu { Rise } else { Set }));
                }
                Ok(())
            };
            if da * db < 0.0 {
                let m = root(a, b, slope)?;
                let hm = alt(m)?;
                segment(a, m, left.clearance, hm)?;
                segment(m, b, hm, right.clearance)?;
            } else {
                segment(a, b, left.clearance, right.clearance)?;
            }
            if b == limit {
                break;
            }
            (a, left, da) = (b, right, db);
        }
        out.sort_by(|x, y| x.0.total_cmp(&y.0));
        out.dedup_by(|x, y| x.1 == y.1 && (x.0 - y.0).abs() < TOL);
        out.into_iter()
            .map(|(t, kind)| {
                Ok(HorizonEvent {
                    jd: start.add_days(t),
                    kind,
                    altitude_deg: sample(t)?.altitude,
                })
            })
            .collect()
    }
}
