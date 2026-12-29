//! Classical Bessel geometry. The fundamental plane passes through the
//! geocentre, perpendicular to the shadow axis. Its positive x points east,
//! y north and z towards the source of the shadow (anti-Sun for lunar).
use crate::solve::{minimum, root, span};
use crate::{
    gast, Body, EphemerisSource, Events, HorizonKind, HorizonOptions, JulianDate, LunarPhase,
    Observer, Result,
};
use malik_eph_core::{
    wrap_deg_360, Vec3, AU_METERS, EARTH_EQUATORIAL_RADIUS_M as R, EARTH_FLATTENING_WGS84 as F,
    MOON_RADIUS_M,
};

// Conventional lunar radii in equatorial Earth radii for the outer and
// inner contacts (NASA GSFC, SEbeselm/SEbeselm2001/SE2026Aug12Tbeselm.html).
const K1: f64 = 0.272_488;
const K2: f64 = 0.272_281;
const B: f64 = 1.0 - F;
const E2: f64 = 1.0 - B * B;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EclipseKind {
    Total,
    Annular,
    Hybrid,
    Partial,
    Penumbral,
}

/// Linear quantities in equatorial Earth radii. d (declination) and mu
/// (Greenwich hour angle) in degrees. Solar l2 is negative in the umbra.
/// For lunar eclipses x,y locate the Moon relative to Earth's shadow,
/// and l1,l2 are positive penumbral and umbral radii at lunar distance.
#[derive(Debug, Clone, Copy)]
pub struct BesselianElements {
    pub x: f64,
    pub y: f64,
    pub d: f64,
    pub l1: f64,
    pub l2: f64,
    pub mu: f64,
    pub tan_f1: f64,
    pub tan_f2: f64,
}

#[derive(Debug, Clone, Copy)]
pub struct Eclipse {
    /// Eclipsed body, Sun or Moon.
    pub body: Body,
    pub jd_max: JulianDate,
    pub kind: EclipseKind,
    /// Signed minimum axis distance, north positive.
    pub gamma: f64,
    /// Solar diameter ratio for central eclipses, covered fraction of diameter
    /// for partial eclipses. Lunar: umbral, or penumbral if penumbral only.
    pub magnitude: f64,
    pub penumbral_magnitude: Option<f64>,
    pub umbral_magnitude: Option<f64>,
    pub elements: BesselianElements,
}

#[derive(Debug, Clone, Copy)]
pub struct LocalEclipse {
    pub global: Eclipse,
    pub visible: bool,
    /// Maximum during the observable part, including a rise or set boundary.
    pub jd_max: Option<JulianDate>,
    pub kind: Option<EclipseKind>,
    pub magnitude: f64,
    pub altitude_deg: Option<f64>,
}

impl BesselianElements {
    fn distance(self) -> f64 {
        self.x.hypot(self.y)
    }

    // Orthogonal projection of the oblate Earth onto the plane.
    fn minor_sq(self) -> f64 {
        1.0 - E2 * self.d.to_radians().cos().powi(2)
    }

    fn interior(self) -> f64 {
        1.0 - self.x * self.x - self.y * self.y / self.minor_sq()
    }

    // Solve the WGS84 quadratic for the sunward intersection. Off the
    // disc, use the closest point on the elliptical limb (normal foot).
    fn surface(self) -> (f64, f64) {
        let b2 = self.minor_sq();
        let (s, c) = self.d.to_radians().sin_cos();
        let z0 = -E2 * s * c / b2;
        let h = self.interior();
        if h >= 0.0 {
            return (0.0, z0 * self.y + B * (h / b2).sqrt());
        }
        let b = b2.sqrt();
        let mut a = self.y.atan2(self.x * b);
        for _ in 0..5 {
            let (sa, ca) = a.sin_cos();
            let f = self.x * sa - b * self.y * ca + (b2 - 1.0) * sa * ca;
            let df = self.x * ca + b * self.y * sa + (b2 - 1.0) * (ca * ca - sa * sa);
            a -= f / df;
        }
        let y = b * a.sin();
        ((self.x - a.cos()).hypot(self.y - y), z0 * y)
    }

    fn cones(self, z: f64) -> (f64, f64) {
        (self.l1 - z * self.tan_f1, self.l2 - z * self.tan_f2)
    }

    fn lunar_magnitudes(self) -> (f64, f64) {
        let r = MOON_RADIUS_M / R;
        (
            (self.l1 + r - self.distance()) / (2.0 * r),
            (self.l2 + r - self.distance()) / (2.0 * r),
        )
    }
}

fn lunar_kind(umbra: f64) -> EclipseKind {
    if umbra >= 1.0 {
        EclipseKind::Total
    } else if umbra > 0.0 {
        EclipseKind::Partial
    } else {
        EclipseKind::Penumbral
    }
}

fn solar_kind(separation: f64, inner: f64) -> EclipseKind {
    if separation > inner.abs() {
        EclipseKind::Partial
    } else if inner < 0.0 {
        EclipseKind::Total
    } else {
        EclipseKind::Annular
    }
}

impl<S: EphemerisSource + ?Sized> Events<'_, S> {
    /// Instantaneous elements near new Moon. The returned mu already
    /// includes Earth rotation in UT1, so do not subtract Delta T again.
    pub fn solar_elements(&self, ut: JulianDate) -> Result<BesselianElements> {
        self.elements(ut, true)
    }

    /// Instantaneous elements near full Moon, in the anti-solar frame.
    pub fn lunar_elements(&self, ut: JulianDate) -> Result<BesselianElements> {
        self.elements(ut, false)
    }

    fn elements(&self, ut: JulianDate, solar: bool) -> Result<BesselianElements> {
        let sun = self.equatorial(Body::Sun, ut)?;
        let moon = self.equatorial(Body::Moon, ut)?;
        let axis = if solar { sun - moon } else { -sun };
        // Conventional eclipse semidiameter at 1 AU (959.63 arcsec).
        let rs = (959.63_f64 / 3600.0).to_radians().sin() * AU_METERS / R;
        if axis.norm() <= rs + 1.0 + 1.0 / 85.0 {
            return Err(crate::EphError::InvalidArgument("invalid shadow axis"));
        }
        let z = axis.normalized();
        let east = Vec3::new(-z.y, z.x, 0.0).normalized();
        let north = z.cross(east);
        let x = moon.dot(east);
        let y = moon.dot(north);
        let depth = moon.dot(z);
        let d = z.z.atan2(z.x.hypot(z.y));
        let mu = wrap_deg_360((gast(ut) - z.y.atan2(z.x)).to_degrees());
        let cone = |r: f64| ((rs + r) / axis.norm()).asin();
        let (f1, f2, l1, l2) = if solar {
            let (a, b) = (cone(K1), cone(-K2));
            (
                a,
                b,
                depth * a.tan() + K1 / a.cos(),
                depth * b.tan() - K2 / b.cos(),
            )
        } else {
            // Radius along the Moon's position angle with Danjon's 1/85
            // atmospheric enlargement (NASA GSFC, LEcat5/shadow.html).
            let minor = (1.0 - E2 * d.cos().powi(2)).sqrt();
            let denom = x.hypot(y / minor);
            let re = if denom == 0.0 {
                1.0
            } else {
                x.hypot(y) / denom
            } + 1.0 / 85.0;
            let (a, b) = (cone(re), cone(-re));
            (
                a,
                b,
                re / a.cos() + depth * a.tan(),
                re / b.cos() - depth * b.tan(),
            )
        };
        Ok(BesselianElements {
            x,
            y,
            d: d.to_degrees(),
            mu,
            l1,
            l2,
            tan_f1: f1.tan(),
            tan_f2: f2.tan(),
        })
    }

    /// Check the full central line. Its ends are tangencies with the
    /// ellipsoid. Even a short annular section at sunrise makes it hybrid.
    fn central_kind(&self, jd: JulianDate) -> Result<EclipseKind> {
        let elements = |t| self.elements(jd.add_days(t), true);
        let limb = |t| Ok(elements(t)?.interior());
        let a = root(-0.2, 0.0, limb)?;
        let b = root(0.0, 0.2, limb)?;
        let inner = |t| -> Result<f64> {
            let e = elements(t)?;
            Ok(e.cones(e.surface().1).1)
        };
        let smallest = inner(minimum(a, b, inner)?)?;
        let largest = inner(a)?.max(inner(b)?);
        Ok(if smallest < 0.0 && largest > 0.0 {
            EclipseKind::Hybrid
        } else if smallest < 0.0 {
            EclipseKind::Total
        } else {
            EclipseKind::Annular
        })
    }

    fn eclipses(&self, start: JulianDate, end: JulianDate, solar: bool) -> Result<Vec<Eclipse>> {
        let duration = span(start, end)?;
        let phase = if solar {
            LunarPhase::NewMoon
        } else {
            LunarPhase::FullMoon
        };
        let mut events = Vec::new();
        // Pad for greatest eclipse falling inside even if conjunction is outside.
        for syzygy in self.phases(start.add_days(-0.15), end.add_days(0.15), &[phase])? {
            let jd = syzygy.jd;
            if self.ecliptic(Body::Moon, jd)?.1.abs() >= 1.65 {
                continue;
            }
            // Solve d(x^2+y^2)/dt = 0. A five-point derivative avoids
            // subtractive noise at the bottom of a shallow minimum.
            let rho2 = |t| -> Result<f64> {
                let e = self.elements(jd.add_days(t), solar)?;
                Ok(e.x * e.x + e.y * e.y)
            };
            let h = 0.0005;
            let t = root(-0.15, 0.15, |t| {
                Ok(8.0 * (rho2(t + h)? - rho2(t - h)?) - (rho2(t + 2.0 * h)? - rho2(t - 2.0 * h)?))
            })?;
            let jd_max = jd.add_days(t);
            let offset = (jd_max.high - start.high) + (jd_max.low - start.low);
            if !(0.0..=duration).contains(&offset) {
                continue;
            }
            let e = self.elements(jd_max, solar)?;
            let gamma = e.distance().copysign(e.y);
            let (body, kind, magnitude, penumbral_magnitude, umbral_magnitude) = if solar {
                let (sep, z) = e.surface();
                let (outer, inner) = e.cones(z);
                if sep >= outer {
                    continue;
                }
                let kind = if e.interior() >= 0.0 {
                    self.central_kind(jd_max)?
                } else {
                    solar_kind(sep, inner)
                };
                let mag = if kind == EclipseKind::Partial {
                    (outer - sep) / (outer + inner)
                } else {
                    (outer - inner) / (outer + inner)
                };
                (Body::Sun, kind, mag, None, None)
            } else {
                let (pen, umb) = e.lunar_magnitudes();
                if pen <= 0.0 {
                    continue;
                }
                (
                    Body::Moon,
                    lunar_kind(umb),
                    if umb > 0.0 { umb } else { pen },
                    Some(pen),
                    Some(umb),
                )
            };
            events.push(Eclipse {
                body,
                jd_max,
                kind,
                gamma,
                magnitude,
                penumbral_magnitude,
                umbral_magnitude,
                elements: e,
            });
        }
        Ok(events)
    }

    /// Global maxima within the requested interval. Allow 0.5 day of
    /// extra ephemeris coverage on both sides for search and light time.
    pub fn find_solar_eclipses(
        &self,
        start_jd: JulianDate,
        end_jd: JulianDate,
    ) -> Result<Vec<Eclipse>> {
        self.eclipses(start_jd, end_jd, true)
    }

    pub fn find_lunar_eclipses(
        &self,
        start_jd: JulianDate,
        end_jd: JulianDate,
    ) -> Result<Vec<Eclipse>> {
        self.eclipses(start_jd, end_jd, false)
    }

    /// Solar or lunar eclipse with global maximum within one day of jd_near.
    /// None means no eclipse. Visibility requires some overlap while the
    /// upper limb is above the standard refracted astronomical horizon.
    pub fn local_eclipse_circumstances(
        &self,
        jd_near: JulianDate,
        geolat_deg: f64,
        geolon_deg: f64,
        height_m: f64,
    ) -> Result<Option<LocalEclipse>> {
        let site = Observer {
            geolat_deg,
            geolon_deg,
            height_m,
        };
        site.validate()?;
        let (start, end) = (jd_near.add_days(-1.0), jd_near.add_days(1.0));
        let global = match self.find_solar_eclipses(start, end)?.into_iter().next() {
            Some(e) => e,
            None => match self.find_lunar_eclipses(start, end)?.into_iter().next() {
                Some(e) => e,
                None => return Ok(None),
            },
        };
        let solar = global.body == Body::Sun;
        let jd = global.jd_max;
        // Maximise overlap, including when maximum is cut off by the horizon.
        // For lunar eclipses use the same closest approach as the catalog
        // whenever it is observable. Otherwise take the nearer horizon.
        let overlap = |t| -> Result<f64> {
            let e = self.elements(jd.add_days(t), solar)?;
            if !solar {
                return Ok(e.lunar_magnitudes().0);
            }
            let p = site.fundamental(e.mu.to_radians(), e.d.to_radians());
            let (outer, inner) = e.cones(p.z);
            Ok((outer - (e.x - p.x).hypot(e.y - p.y)) / (outer + inner))
        };
        let opts = HorizonOptions::default();
        let horizontal = |t| self.horizontal(global.body, jd.add_days(t), site, opts);
        let mut result = LocalEclipse {
            global,
            visible: false,
            jd_max: None,
            kind: None,
            magnitude: 0.0,
            altitude_deg: None,
        };
        let mut bounds = vec![-0.25];
        for event in self.find_rise_set_transit(
            global.body,
            jd.add_days(-0.25),
            jd.add_days(0.25),
            site,
            opts,
        )? {
            if matches!(event.kind, HorizonKind::Rise | HorizonKind::Set) {
                bounds.push((event.jd.high - jd.high) + (event.jd.low - jd.low));
            }
        }
        bounds.push(0.25);
        let mut best = 0.0;
        for pair in bounds.windows(2) {
            let (a, b) = (pair[0], pair[1]);
            if horizontal((a + b) * 0.5)?.clearance < 0.0 {
                continue;
            }
            let t = if solar {
                minimum(a, b, |t| Ok(-overlap(t)?))?
            } else {
                0.0_f64.clamp(a, b)
            };
            let score = overlap(t)?;
            if score <= best {
                continue;
            }
            best = score;
            let peak = jd.add_days(t);
            let e = self.elements(peak, solar)?;
            let (kind, mag) = if solar {
                let p = site.fundamental(e.mu.to_radians(), e.d.to_radians());
                let (outer, inner) = e.cones(p.z);
                let kind = solar_kind((e.x - p.x).hypot(e.y - p.y), inner);
                let magnitude = if kind == EclipseKind::Partial {
                    score
                } else {
                    (outer - inner) / (outer + inner)
                };
                (kind, magnitude)
            } else {
                let (pen, umb) = e.lunar_magnitudes();
                (lunar_kind(umb), if umb > 0.0 { umb } else { pen })
            };
            result = LocalEclipse {
                global,
                visible: true,
                jd_max: Some(peak),
                kind: Some(kind),
                magnitude: mag,
                altitude_deg: Some(horizontal(t)?.altitude),
            };
        }
        Ok(Some(result))
    }
}
