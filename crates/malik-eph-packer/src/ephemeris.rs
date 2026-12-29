//! Common ephemeris abstraction over every input the packer understands (SPK `.bsp`, ASCII
//! DE `ascp*`, `.meph` packs, Horizons tables, integrated trajectories, Keplerian model).
//!
//! Storage convention (identical to JPL DE and `.meph`): [`Body::Moon`] is **geocentric**;
//! every other body is relative to the Solar-System Barycenter (SSB), ICRF axes, AU and AU/day,
//! time argument in TDB Julian Days.

use malik_eph_core::{Body, JulianDate, Vec3};
use malik_eph_format::{EphemerisArchive, MephReader};

use crate::error::{PackerError, Result};

/// Position and velocity (AU, AU/day).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct PosVel {
    pub pos: Vec3,
    pub vel: Vec3,
}

impl PosVel {
    pub const fn new(pos: Vec3, vel: Vec3) -> Self {
        Self { pos, vel }
    }
}

/// Source of body states in the JPL storage convention.
pub trait PlanetaryEphemeris {
    /// State of `body` at TDB Julian Date `jd` (Moon geocentric, others SSB).
    fn state(&mut self, body: Body, jd: f64) -> Result<PosVel>;

    /// Earth/Moon mass ratio of the underlying ephemeris.
    fn emrat(&self) -> f64 {
        crate::constants::EMRAT
    }

    /// `(start, end)` TDB coverage of `body`, if known.
    fn coverage(&self, body: Body) -> Option<(f64, f64)>;
}

impl<E: PlanetaryEphemeris + ?Sized> PlanetaryEphemeris for &mut E {
    fn state(&mut self, body: Body, jd: f64) -> Result<PosVel> {
        (**self).state(body, jd)
    }
    fn emrat(&self) -> f64 {
        (**self).emrat()
    }
    fn coverage(&self, body: Body) -> Option<(f64, f64)> {
        (**self).coverage(body)
    }
}

impl<E: PlanetaryEphemeris + ?Sized> PlanetaryEphemeris for Box<E> {
    fn state(&mut self, body: Body, jd: f64) -> Result<PosVel> {
        (**self).state(body, jd)
    }
    fn emrat(&self) -> f64 {
        (**self).emrat()
    }
    fn coverage(&self, body: Body) -> Option<(f64, f64)> {
        (**self).coverage(body)
    }
}

/// SSB-relative state of any body, rebuilding Earth and Moon from EMB + geocentric Moon:
/// `r_E = r_EMB − r_M/(1+μ)`, `r_Moon = r_EMB + r_M μ/(1+μ)` with `μ = EMRAT`.
pub fn barycentric<E: PlanetaryEphemeris + ?Sized>(
    eph: &mut E,
    body: Body,
    jd: f64,
) -> Result<PosVel> {
    match body {
        Body::Earth | Body::Moon => {
            let emb = eph.state(Body::EarthMoonBarycenter, jd)?;
            let moon = eph.state(Body::Moon, jd)?;
            let mu = eph.emrat();
            let k = if body == Body::Earth {
                -1.0 / (1.0 + mu)
            } else {
                mu / (1.0 + mu)
            };
            Ok(PosVel::new(emb.pos + moon.pos * k, emb.vel + moon.vel * k))
        }
        _ => eph.state(body, jd),
    }
}

/// `.meph` packs as an input (e.g. re-packing or propagating over a DE441 planetary pack).
impl PlanetaryEphemeris for MephReader<'_> {
    fn state(&mut self, body: Body, jd: f64) -> Result<PosVel> {
        let (s, _) = MephReader::state(self, body, JulianDate::from_f64(jd))?;
        Ok(PosVel::new(s.pos, s.vel))
    }
    fn emrat(&self) -> f64 {
        MephReader::emrat(self)
    }
    fn coverage(&self, body: Body) -> Option<(f64, f64)> {
        self.body_range(body)
    }
}

impl PlanetaryEphemeris for EphemerisArchive<'_> {
    fn state(&mut self, body: Body, jd: f64) -> Result<PosVel> {
        let (s, _) = EphemerisArchive::state(self, body, JulianDate::from_f64(jd))?;
        Ok(PosVel::new(s.pos, s.vel))
    }
    fn emrat(&self) -> f64 {
        self.packs()
            .first()
            .map_or(crate::constants::EMRAT, |p| p.emrat())
    }
    fn coverage(&self, body: Body) -> Option<(f64, f64)> {
        self.packs()
            .iter()
            .filter_map(|p| p.body_range(body))
            .fold(None, |acc, (lo, hi)| match acc {
                None => Some((lo, hi)),
                Some((a, b)) => Some((a.min(lo), b.max(hi))),
            })
    }
}

/// Time-ordered table of states (e.g. Horizons vectors) with cubic Hermite interpolation.
///
/// With position and velocity at both ends of each interval the interpolant is C¹ and its
/// error is `≈ h⁴ |r⁗| / 384` (≈ 10 m for the Moon at a 6 h step, < 1 m for planets at 1 day).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct TabulatedStates {
    jd: Vec<f64>,
    states: Vec<PosVel>,
}

impl TabulatedStates {
    /// Builds a table, sorting by time and dropping duplicate epochs.
    pub fn new(mut rows: Vec<(f64, PosVel)>) -> Result<Self> {
        rows.retain(|(t, _)| t.is_finite());
        rows.sort_by(|a, b| a.0.total_cmp(&b.0));
        rows.dedup_by(|a, b| a.0 == b.0);
        if rows.len() < 2 {
            return Err(PackerError::Argument(
                "a state table needs at least two distinct epochs".into(),
            ));
        }
        let (jd, states) = rows.into_iter().unzip();
        Ok(Self { jd, states })
    }

    /// Covered `(first, last)` epochs.
    pub fn span(&self) -> (f64, f64) {
        (self.jd[0], self.jd[self.jd.len() - 1])
    }

    /// Number of rows.
    pub fn len(&self) -> usize {
        self.jd.len()
    }

    /// True if the table is empty (never, by construction).
    pub fn is_empty(&self) -> bool {
        self.jd.is_empty()
    }

    /// Interpolated state at `t` (tolerates 1e-6 day of overshoot at the ends).
    pub fn interpolate(&self, t: f64) -> Result<PosVel> {
        let (lo, hi) = self.span();
        if !(t >= lo - 1e-6 && t <= hi + 1e-6) {
            return Err(PackerError::Coverage {
                what: "tabulated states".into(),
                jd: t,
            });
        }
        let i = match self.jd.partition_point(|&x| x <= t) {
            0 => 0,
            p => (p - 1).min(self.jd.len() - 2),
        };
        let (t0, t1) = (self.jd[i], self.jd[i + 1]);
        let (a, b) = (self.states[i], self.states[i + 1]);
        let h = t1 - t0;
        let s = (t - t0) / h;
        let (s2, s3) = (s * s, s * s * s);
        let h00 = 2.0 * s3 - 3.0 * s2 + 1.0;
        let h10 = s3 - 2.0 * s2 + s;
        let h01 = -2.0 * s3 + 3.0 * s2;
        let h11 = s3 - s2;
        let pos = a.pos * h00 + a.vel * (h10 * h) + b.pos * h01 + b.vel * (h11 * h);
        let d00 = (6.0 * s2 - 6.0 * s) / h;
        let d10 = 3.0 * s2 - 4.0 * s + 1.0;
        let d01 = (-6.0 * s2 + 6.0 * s) / h;
        let d11 = 3.0 * s2 - 2.0 * s;
        let vel = a.pos * d00 + a.vel * d10 + b.pos * d01 + b.vel * d11;
        Ok(PosVel::new(pos, vel))
    }
}

/// A set of per-body tables acting as an ephemeris.
#[derive(Debug, Clone, Default)]
pub struct TableEphemeris {
    tables: Vec<(Body, TabulatedStates)>,
    emrat: Option<f64>,
}

impl TableEphemeris {
    pub fn new() -> Self {
        Self::default()
    }

    /// Adds (or replaces) the table of `body`.
    pub fn insert(&mut self, body: Body, table: TabulatedStates) {
        self.tables.retain(|(b, _)| *b != body);
        self.tables.push((body, table));
    }

    /// Overrides the Earth/Moon mass ratio.
    pub fn set_emrat(&mut self, emrat: f64) {
        self.emrat = Some(emrat);
    }

    /// Bodies present.
    pub fn bodies(&self) -> Vec<Body> {
        self.tables.iter().map(|(b, _)| *b).collect()
    }

    /// Table of `body`.
    pub fn table(&self, body: Body) -> Option<&TabulatedStates> {
        self.tables.iter().find(|(b, _)| *b == body).map(|(_, t)| t)
    }
}

impl PlanetaryEphemeris for TableEphemeris {
    fn state(&mut self, body: Body, jd: f64) -> Result<PosVel> {
        self.table(body)
            .ok_or(PackerError::Eph(malik_eph_core::EphError::UnsupportedBody(
                body,
            )))?
            .interpolate(jd)
    }
    fn emrat(&self) -> f64 {
        self.emrat.unwrap_or(crate::constants::EMRAT)
    }
    fn coverage(&self, body: Body) -> Option<(f64, f64)> {
        self.table(body).map(TabulatedStates::span)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hermite_is_exact_for_cubics() {
        let f = |t: f64| Vec3::new(t * t * t - 2.0 * t, 0.5 * t * t, 3.0);
        let df = |t: f64| Vec3::new(3.0 * t * t - 2.0, t, 0.0);
        let rows = (0..5)
            .map(|i| {
                let t = i as f64 * 1.5;
                (t, PosVel::new(f(t), df(t)))
            })
            .collect();
        let tab = TabulatedStates::new(rows).unwrap();
        for t in [0.1, 1.7, 3.3, 5.9] {
            let s = tab.interpolate(t).unwrap();
            assert!((s.pos - f(t)).norm() < 1e-12);
            assert!((s.vel - df(t)).norm() < 1e-12);
        }
        assert!(tab.interpolate(-1.0).is_err());
    }
}
