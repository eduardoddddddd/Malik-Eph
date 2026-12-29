//! NASA Horizons reference fixture (`tests/fixtures/nasa_horizons_reference.json`): loading,
//! self-contained mini-pack generation and verification of any pack against it.
//!
//! # Mini-pack contents
//! 1. **Local windows** (`±WINDOW_HALF_DAYS` around every fixture epoch, `Observational`):
//!    all bodies with JPL vectors at that epoch (Sun, Mercury, Venus, Earth, Moon, and the
//!    minor bodies when present) are integrated as a mutually attracting N-body system with
//!    IAS15 + solar 1PN, the outer planets acting through the Keplerian model. Stored as Sun,
//!    Mercury, Venus, EMB, geocentric Moon and minor bodies.
//! 2. **Continuous minor-body arc** 1976-10-01 → 2027-01-31 (`NumericalIntegration`):
//!    Chiron, Ceres, Pallas, Juno and Vesta propagated from their J2000 Horizons states.
//!    Their 1976 and 2026 Horizons vectors are *independent* checks of the propagator.

use std::path::Path;

use malik_eph_core::{Body, JulianDate, Mat3, QualityFlag, Vec3};
use malik_eph_format::{ChebyshevSegment, Encoding, MephReader};
use serde::Deserialize;

use crate::constants::{body_from_name, gm_earth, gm_moon, gm_of, EMRAT, MINOR_BODIES};
use crate::ephemeris::{barycentric, PlanetaryEphemeris, PosVel};
use crate::error::{PackerError, Result};
use crate::ias15::Ias15Config;
use crate::kepler::KeplerPlanets;
use crate::nbody::{Particle, Propagation, SunRef, Trajectory};
use crate::pack::{fit_body, fit_trajectory, write_meph};

/// Half width (days) of the local windows around fixture epochs.
pub const WINDOW_HALF_DAYS: f64 = 2.0;
/// Epoch of the minor-body anchor states (J2000.0 TDB).
pub const MINOR_ANCHOR_JD: f64 = 2_451_545.0;
/// Continuous minor-body arc: 1976-10-01 0h TDB.
pub const MINOR_ARC_START: f64 = 2_443_052.5;
/// Continuous minor-body arc: 2027-01-31 0h TDB.
pub const MINOR_ARC_END: f64 = 2_461_436.5;

/// One barycentric Horizons vector of the fixture.
#[derive(Debug, Clone, PartialEq, Deserialize)]
pub struct FixtureVector {
    pub body: String,
    pub jd_tdb: f64,
    #[serde(default)]
    pub date_tdb: String,
    pub x_au: f64,
    pub y_au: f64,
    pub z_au: f64,
    pub vx_au_d: f64,
    pub vy_au_d: f64,
    pub vz_au_d: f64,
}

impl FixtureVector {
    pub fn state(&self) -> PosVel {
        PosVel::new(
            Vec3::new(self.x_au, self.y_au, self.z_au),
            Vec3::new(self.vx_au_d, self.vy_au_d, self.vz_au_d),
        )
    }
}

/// One apparent geocentric Horizons row of the fixture.
#[derive(Debug, Clone, PartialEq, Deserialize)]
pub struct FixtureApparent {
    pub body: String,
    pub date_ut: String,
    pub ra_app_deg: f64,
    pub dec_app_deg: f64,
    pub distance_au: f64,
    pub radial_vel_kms: f64,
    pub ecl_lon_app_deg: f64,
    pub ecl_lat_app_deg: f64,
}

/// The NASA reference fixture.
#[derive(Debug, Clone, PartialEq, Deserialize)]
pub struct Fixture {
    #[serde(default)]
    pub source: String,
    pub barycentric_vectors: Vec<FixtureVector>,
    #[serde(default)]
    pub apparent_geocentric: Vec<FixtureApparent>,
}

impl Fixture {
    /// Parses the fixture JSON.
    pub fn parse(json: &str) -> Result<Self> {
        serde_json::from_str(json).map_err(|e| PackerError::Parse(format!("fixture JSON: {e}")))
    }

    /// Loads the fixture from disk.
    pub fn load(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| PackerError::Io(format!("{}: {e}", path.display())))?;
        Self::parse(&text)
    }

    /// Sorted distinct epochs of the barycentric vectors.
    pub fn epochs(&self) -> Vec<f64> {
        let mut e: Vec<f64> = self.barycentric_vectors.iter().map(|v| v.jd_tdb).collect();
        e.sort_by(f64::total_cmp);
        e.dedup();
        e
    }

    /// Barycentric state of `body` at exactly `jd`, if present.
    pub fn state(&self, body: Body, jd: f64) -> Option<PosVel> {
        self.barycentric_vectors
            .iter()
            .find(|v| v.jd_tdb == jd && body_from_name(&v.body) == Some(body))
            .map(FixtureVector::state)
    }

    /// All `(body, state)` at `jd`.
    pub fn states_at(&self, jd: f64) -> Vec<(Body, PosVel)> {
        self.barycentric_vectors
            .iter()
            .filter(|v| v.jd_tdb == jd)
            .filter_map(|v| body_from_name(&v.body).map(|b| (b, v.state())))
            .collect()
    }
}

/// Mars .. Pluto (system barycenters, as in JPL DE).
pub const OUTER_PLANETS: [Body; 6] = [
    Body::Mars,
    Body::Jupiter,
    Body::Saturn,
    Body::Uranus,
    Body::Neptune,
    Body::Pluto,
];

/// Outer planets *without* JPL vectors at the epoch act on the local windows through the
/// Keplerian model; those with vectors are integrated as particles.
fn outer_perturbers(present: &[Body]) -> Vec<(Body, f64)> {
    OUTER_PLANETS
        .iter()
        .filter(|b| !present.contains(b))
        .map(|b| (*b, gm_of(*b)))
        .collect()
}

/// Integrates the local N-body window around a fixture epoch.
fn local_window(fx: &Fixture, epoch: f64) -> Result<Option<Trajectory>> {
    let states = fx.states_at(epoch);
    let mut parts: Vec<Particle> = states
        .iter()
        .filter(|(b, _)| *b != Body::EarthMoonBarycenter)
        .map(|(b, s)| {
            let gm = match b {
                Body::Earth => gm_earth(EMRAT),
                Body::Moon => gm_moon(EMRAT),
                _ => gm_of(*b),
            };
            Particle {
                body: *b,
                gm,
                state: *s,
            }
        })
        .collect();
    // Deterministic order: by body id.
    parts.sort_by_key(|p| p.body as u16);
    let Some(sun) = parts.iter().position(|p| p.body == Body::Sun) else {
        return Ok(None);
    };
    let present: Vec<Body> = parts.iter().map(|p| p.body).collect();
    let prop = Propagation {
        epoch_jd: epoch,
        particles: parts,
        externals: outer_perturbers(&present),
        sun: SunRef::Particle(sun),
        relativity: true,
        config: Ias15Config {
            initial_dt: 0.05,
            max_dt: 0.25,
            ..Ias15Config::default()
        },
    };
    prop.run(
        &mut KeplerPlanets,
        &[epoch - WINDOW_HALF_DAYS, epoch + WINDOW_HALF_DAYS],
    )
    .map(Some)
}

/// Segments of one local window (Sun, Mercury, Venus, EMB, geocentric Moon, Mars .. Pluto and
/// minor bodies, whichever have JPL vectors at the epoch).
fn window_segments(traj: &Trajectory, epoch: f64) -> Result<Vec<ChebyshevSegment>> {
    let (a, b) = (epoch - WINDOW_HALF_DAYS, epoch + WINDOW_HALF_DAYS);
    let q = QualityFlag::Observational;
    let has = |x: Body| traj.bodies().contains(&x);
    let mut out = Vec::new();
    for body in [Body::Sun, Body::Mercury, Body::Venus] {
        if has(body) {
            out.push(fit_body(|jd| Ok(traj.state(body, jd)?.pos), body, q, a, b)?);
        }
    }
    if has(Body::Earth) && has(Body::Moon) {
        let k = 1.0 / (1.0 + EMRAT);
        let emb = |jd: f64| -> Result<Vec3> {
            let e = traj.state(Body::Earth, jd)?.pos;
            let m = traj.state(Body::Moon, jd)?.pos;
            Ok(e + (m - e) * k)
        };
        out.push(fit_body(emb, Body::EarthMoonBarycenter, q, a, b)?);
        let moon = |jd: f64| -> Result<Vec3> {
            Ok(traj.state(Body::Moon, jd)?.pos - traj.state(Body::Earth, jd)?.pos)
        };
        out.push(fit_body(moon, Body::Moon, q, a, b)?);
    }
    for body in OUTER_PLANETS.into_iter().chain(MINOR_BODIES) {
        if has(body) {
            out.push(fit_body(|jd| Ok(traj.state(body, jd)?.pos), body, q, a, b)?);
        }
    }
    Ok(out)
}

/// Segments of every local window of the fixture (`Observational`, `±WINDOW_HALF_DAYS`).
pub fn local_window_segments(fx: &Fixture) -> Result<Vec<ChebyshevSegment>> {
    let mut segs = Vec::new();
    for epoch in fx.epochs() {
        if let Some(traj) = local_window(fx, epoch)? {
            segs.extend(window_segments(&traj, epoch)?);
        }
    }
    Ok(segs)
}

/// Heliocentric ecliptic J2000 states (AU and AU/day) missing from the fixture.
/// Bretagnon & Francou, VSOP87A check values for JD 2451545.0 TDB:
/// https://github.com/ctdk/vsop87/blob/master/vsop87.chk
const OUTER_J2000: [(Body, [f64; 3], [f64; 3]); 5] = [
    (
        Body::Mars,
        [1.3907159264, -0.0134157043, -0.0344677967],
        [0.0006714930, 0.0151872479, 0.0003016546],
    ),
    (
        Body::Jupiter,
        [4.0011740268, 2.9385810077, -0.1017837501],
        [-0.0045683226, 0.0064432013, 0.0000755806],
    ),
    (
        Body::Saturn,
        [6.4064068573, 6.5699929449, -0.3690768029],
        [-0.0042923542, 0.0038903162, 0.0001029504],
    ),
    (
        Body::Uranus,
        [14.4318934159, -13.7343162527, -0.2381421963],
        [0.0026781013, 0.0026726895, -0.0000247716],
    ),
    (
        Body::Neptune,
        [16.8121116576, -24.9916630908, 0.1272190171],
        [0.0025792564, 0.0017769299, -0.0000959082],
    ),
];

/// Integrate the Sun and planets with the minor bodies. Independent mean
/// Kepler orbits omit the Jupiter-Saturn perturbations over this 50-year arc.
pub fn propagate_minor_arc(fx: &Fixture) -> Result<Trajectory> {
    let mut parts: Vec<Particle> = MINOR_BODIES
        .iter()
        .filter_map(|b| fx.state(*b, MINOR_ANCHOR_JD).map(|s| Particle::new(*b, s)))
        .collect();
    if parts.is_empty() {
        return Err(PackerError::Argument(
            "fixture has no minor-body states at J2000".into(),
        ));
    }
    let sun_index = parts.len();
    for body in [
        Body::Sun,
        Body::Mercury,
        Body::Venus,
        Body::EarthMoonBarycenter,
    ] {
        let state = fx
            .state(body, MINOR_ANCHOR_JD)
            .ok_or_else(|| PackerError::Argument(format!("missing J2000 state for {body:?}")))?;
        parts.push(Particle::new(body, state));
    }
    let sun = parts[sun_index].state;
    let rotation = Mat3::rot_x(-(84_381.448_f64 / 3600.0).to_radians());
    let rotate = |[x, y, z]: [f64; 3]| rotation.mul_vec(Vec3::new(x, y, z));
    for (body, pos, vel) in OUTER_J2000 {
        let state = PosVel::new(sun.pos + rotate(pos), sun.vel + rotate(vel));
        parts.push(Particle::new(body, state));
    }
    parts.push(Particle::new(
        Body::Pluto,
        KeplerPlanets.state(Body::Pluto, MINOR_ANCHOR_JD)?,
    ));
    Propagation {
        epoch_jd: MINOR_ANCHOR_JD,
        particles: parts,
        externals: vec![],
        sun: SunRef::Particle(sun_index),
        relativity: true,
        config: Ias15Config::default(),
    }
    .run(&mut KeplerPlanets, &[MINOR_ARC_START, MINOR_ARC_END])
}

/// Builds the self-contained reference mini-pack (`.meph` bytes) from the fixture.
pub fn build_reference_minipack(fx: &Fixture) -> Result<Vec<u8>> {
    let mut segs = local_window_segments(fx)?;
    let arc = propagate_minor_arc(fx)?;
    for &body in arc.bodies().iter().filter(|b| MINOR_BODIES.contains(b)) {
        segs.extend(fit_trajectory(
            &arc,
            body,
            MINOR_ARC_START,
            MINOR_ARC_END,
            36_525.0,
        )?);
    }
    write_meph(&segs, EMRAT, Encoding::Float64)
}

/// Comparison of a pack with one fixture vector.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VerifyRow {
    pub body: Body,
    pub jd_tdb: f64,
    pub pos_err_au: f64,
    pub vel_err_au_d: f64,
    pub quality: QualityFlag,
}

/// Compares every fixture vector covered by `pack` (Earth and Moon rebuilt from EMB +
/// geocentric Moon). Vectors outside the pack's coverage are skipped.
pub fn verify_pack(pack: &MephReader<'_>, fx: &Fixture) -> Vec<VerifyRow> {
    let mut rows = Vec::new();
    let mut src = pack.clone();
    for v in &fx.barycentric_vectors {
        let Some(body) = body_from_name(&v.body) else {
            continue;
        };
        let jd = JulianDate::from_f64(v.jd_tdb);
        let stored = if matches!(body, Body::Earth | Body::Moon) {
            [Body::EarthMoonBarycenter, Body::Moon]
        } else {
            [body, body]
        };
        if !stored.iter().all(|b| pack.covers(*b, jd)) {
            continue;
        }
        let Ok(ours) = barycentric(&mut src, body, v.jd_tdb) else {
            continue;
        };
        let quality = stored
            .iter()
            .filter_map(|b| pack.find_segment(*b, jd).map(|e| e.quality))
            .max_by_key(|q| *q as u8)
            .unwrap_or(QualityFlag::Observational);
        let truth = v.state();
        rows.push(VerifyRow {
            body,
            jd_tdb: v.jd_tdb,
            pos_err_au: (ours.pos - truth.pos).norm(),
            vel_err_au_d: (ours.vel - truth.vel).norm(),
            quality,
        });
    }
    rows
}

/// Row with the largest **absolute** position error (a NaN counts as the largest).
///
/// Acceptance limits in AU must be checked against this row: the row with the largest
/// *relative* error can hide a larger absolute error of a more distant body.
pub fn worst_absolute(rows: &[VerifyRow]) -> Option<&VerifyRow> {
    rows.iter()
        .max_by(|a, b| a.pos_err_au.abs().total_cmp(&b.pos_err_au.abs()))
}

/// Same comparison against any ephemeris (no quality information).
pub fn verify_ephemeris<E: PlanetaryEphemeris + ?Sized>(
    eph: &mut E,
    fx: &Fixture,
) -> Vec<VerifyRow> {
    fx.barycentric_vectors
        .iter()
        .filter_map(|v| {
            let body = body_from_name(&v.body)?;
            let ours = barycentric(eph, body, v.jd_tdb).ok()?;
            let truth = v.state();
            Some(VerifyRow {
                body,
                jd_tdb: v.jd_tdb,
                pos_err_au: (ours.pos - truth.pos).norm(),
                vel_err_au_d: (ours.vel - truth.vel).norm(),
                quality: QualityFlag::Observational,
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn worst_absolute_is_not_masked_by_a_larger_relative_error() {
        let row = |body, pos_err_au| VerifyRow {
            body,
            jd_tdb: 2_451_545.0,
            pos_err_au,
            vel_err_au_d: 0.0,
            quality: QualityFlag::Observational,
        };
        // Sun at 0.005 AU from the SSB: 1e-6 relative. Pluto at 30 AU: only 7e-10 relative,
        // but its 2e-8 AU error is the one that breaks a 1e-8 AU limit.
        let rows = [row(Body::Sun, 5e-9), row(Body::Pluto, 2e-8)];
        assert_eq!(worst_absolute(&rows).unwrap().body, Body::Pluto);
        let rows = [row(Body::Pluto, 2e-8), row(Body::Mars, f64::NAN)];
        assert!(worst_absolute(&rows).unwrap().pos_err_au.is_nan());
        assert!(worst_absolute(&[]).is_none());
    }
}
