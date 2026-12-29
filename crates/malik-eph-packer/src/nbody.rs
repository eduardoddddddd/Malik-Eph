//! Gravitational N-body force model and propagation driver.
//!
//! Particles (asteroids, centaurs, or – for local windows – the Sun and inner planets) move
//! under:
//! - Newtonian point-mass attraction of external perturbers read from a
//!   [`PlanetaryEphemeris`] (DE440/DE441 or the Keplerian fallback);
//! - mutual Newtonian attraction among particles with `GM > 0`;
//! - the post-Newtonian solar Schwarzschild term (1PN, PPN β = γ = 1; the Sun-dominated limit
//!   of the Einstein-Infeld-Hoffmann equations, *Explanatory Supplement* eq. 8.1 restricted to
//!   the Sun):
//!
//!   `a_GR = GM☉ / (c² r³) [ (4 GM☉ / r − v²) r + 4 (r·v) v ]` (heliocentric `r`, `v`).

use malik_eph_core::{Body, Vec3, SPEED_OF_LIGHT_AU_PER_DAY};

use crate::constants::{gm_of, GM_SUN, PERTURBERS};
use crate::ephemeris::{barycentric, PlanetaryEphemeris, PosVel};
use crate::error::{PackerError, Result};
use crate::ias15::{Acceleration, DenseStep, Ias15, Ias15Config};

/// Where the Sun's state comes from (for the relativistic term).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SunRef {
    /// Index into the external perturber list.
    External(usize),
    /// Index into the integrated particle list.
    Particle(usize),
    /// No relativistic term.
    None,
}

/// Initial condition of an integrated particle (SSB, ICRF).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Particle {
    pub body: Body,
    pub gm: f64,
    pub state: PosVel,
}

impl Particle {
    /// Particle with the default `GM` of `body`.
    pub fn new(body: Body, state: PosVel) -> Self {
        Self {
            body,
            gm: gm_of(body),
            state,
        }
    }
}

/// Force model bound to an ephemeris. Integrator time = days since `epoch_jd` (TDB).
pub struct NBodyForce<'e, E: PlanetaryEphemeris + ?Sized> {
    eph: &'e mut E,
    epoch_jd: f64,
    externals: Vec<(Body, f64)>,
    particle_gm: Vec<f64>,
    sun: SunRef,
    gr: bool,
    ext: Vec<PosVel>,
    evaluations: usize,
}

impl<'e, E: PlanetaryEphemeris + ?Sized> NBodyForce<'e, E> {
    /// Builds the force model. `externals` are `(body, GM)` pairs evaluated from `eph`.
    pub fn new(
        eph: &'e mut E,
        epoch_jd: f64,
        externals: Vec<(Body, f64)>,
        particle_gm: Vec<f64>,
        sun: SunRef,
        gr: bool,
    ) -> Self {
        let ext = vec![PosVel::default(); externals.len()];
        Self {
            eph,
            epoch_jd,
            externals,
            particle_gm,
            sun,
            gr,
            ext,
            evaluations: 0,
        }
    }

    /// Number of force evaluations performed so far.
    pub fn evaluations(&self) -> usize {
        self.evaluations
    }
}

#[inline]
fn v3(s: &[f64], i: usize) -> Vec3 {
    Vec3::new(s[3 * i], s[3 * i + 1], s[3 * i + 2])
}

#[inline]
fn add3(s: &mut [f64], i: usize, v: Vec3) {
    s[3 * i] += v.x;
    s[3 * i + 1] += v.y;
    s[3 * i + 2] += v.z;
}

/// Schwarzschild 1PN acceleration of a particle with heliocentric `r`, `v`.
pub fn schwarzschild_acceleration(r: Vec3, v: Vec3) -> Vec3 {
    let c2 = SPEED_OF_LIGHT_AU_PER_DAY * SPEED_OF_LIGHT_AU_PER_DAY;
    let rn = r.norm();
    let k = GM_SUN / (c2 * rn * rn * rn);
    (r * (4.0 * GM_SUN / rn - v.norm_sq()) + v * (4.0 * r.dot(v))) * k
}

impl<E: PlanetaryEphemeris + ?Sized> Acceleration for NBodyForce<'_, E> {
    fn eval(&mut self, t: f64, x: &[f64], v: &[f64], a: &mut [f64]) -> Result<()> {
        self.evaluations += 1;
        let jd = self.epoch_jd + t;
        for (slot, (body, _)) in self.ext.iter_mut().zip(&self.externals) {
            *slot = barycentric(self.eph, *body, jd)?;
        }
        let np = self.particle_gm.len();
        a.iter_mut().for_each(|c| *c = 0.0);
        for i in 0..np {
            let ri = v3(x, i);
            let mut acc = Vec3::ZERO;
            for (s, (_, gm)) in self.ext.iter().zip(&self.externals) {
                let d = s.pos - ri;
                let r2 = d.norm_sq();
                acc = acc + d * (gm / (r2 * r2.sqrt()));
            }
            for (j, &gm) in self.particle_gm.iter().enumerate() {
                if j == i || gm == 0.0 {
                    continue;
                }
                let d = v3(x, j) - ri;
                let r2 = d.norm_sq();
                acc = acc + d * (gm / (r2 * r2.sqrt()));
            }
            add3(a, i, acc);
        }
        if self.gr {
            let sun = match self.sun {
                SunRef::External(k) => Some((self.ext[k], usize::MAX)),
                SunRef::Particle(k) => Some((PosVel::new(v3(x, k), v3(v, k)), k)),
                SunRef::None => None,
            };
            if let Some((s, skip)) = sun {
                for i in (0..np).filter(|&i| i != skip) {
                    add3(
                        a,
                        i,
                        schwarzschild_acceleration(v3(x, i) - s.pos, v3(v, i) - s.vel),
                    );
                }
            }
        }
        if a.iter().any(|c| !c.is_finite()) {
            return Err(PackerError::Numerical(format!(
                "non-finite acceleration at JD {jd}"
            )));
        }
        Ok(())
    }
}

/// Dense (continuous) trajectory of a set of particles.
#[derive(Debug, Clone)]
pub struct Trajectory {
    epoch_jd: f64,
    bodies: Vec<Body>,
    /// Steps sorted by increasing `lo()`.
    steps: Vec<DenseStep>,
}

impl Trajectory {
    /// Particles in storage order.
    pub fn bodies(&self) -> &[Body] {
        &self.bodies
    }

    /// Covered `(start, end)` TDB Julian Dates.
    pub fn span(&self) -> (f64, f64) {
        match (self.steps.first(), self.steps.last()) {
            (Some(f), Some(l)) => (self.epoch_jd + f.lo(), self.epoch_jd + l.hi()),
            _ => (self.epoch_jd, self.epoch_jd),
        }
    }

    /// Number of integrator steps.
    pub fn step_count(&self) -> usize {
        self.steps.len()
    }

    /// State of particle `index` at TDB `jd` (1e-6 day tolerance at the ends).
    pub fn state_of(&self, index: usize, jd: f64) -> Result<PosVel> {
        let t = jd - self.epoch_jd;
        let (lo, hi) = self.span();
        if self.steps.is_empty() || !(jd >= lo - 1e-6 && jd <= hi + 1e-6) {
            return Err(PackerError::Coverage {
                what: format!("integrated trajectory of {:?}", self.bodies.get(index)),
                jd,
            });
        }
        let k = self
            .steps
            .partition_point(|s| s.lo() <= t)
            .saturating_sub(1);
        let st = &self.steps[k];
        let c = 3 * index;
        Ok(PosVel::new(
            Vec3::new(
                st.position(c, t),
                st.position(c + 1, t),
                st.position(c + 2, t),
            ),
            Vec3::new(
                st.velocity(c, t),
                st.velocity(c + 1, t),
                st.velocity(c + 2, t),
            ),
        ))
    }

    /// State of `body` at TDB `jd`.
    pub fn state(&self, body: Body, jd: f64) -> Result<PosVel> {
        let i = self
            .bodies
            .iter()
            .position(|b| *b == body)
            .ok_or(PackerError::Eph(malik_eph_core::EphError::UnsupportedBody(
                body,
            )))?;
        self.state_of(i, jd)
    }
}

/// External perturber list `(body, GM)` for minor-body propagation (Sun + planets, EMB).
pub fn default_perturbers() -> Vec<(Body, f64)> {
    PERTURBERS.iter().map(|b| (*b, gm_of(*b))).collect()
}

/// Integration request.
#[derive(Debug, Clone)]
pub struct Propagation {
    /// Common epoch of all particle states (TDB JD).
    pub epoch_jd: f64,
    pub particles: Vec<Particle>,
    /// External perturbers `(body, GM)`.
    pub externals: Vec<(Body, f64)>,
    /// Solar relativistic term.
    pub sun: SunRef,
    pub relativity: bool,
    pub config: Ias15Config,
}

impl Propagation {
    /// Minor bodies (test particles with their small masses) under Sun + planets + 1PN.
    pub fn minor_bodies(epoch_jd: f64, particles: Vec<Particle>) -> Self {
        Self {
            epoch_jd,
            particles,
            externals: default_perturbers(),
            sun: SunRef::External(0),
            relativity: true,
            config: Ias15Config {
                initial_dt: 2.0,
                max_dt: 40.0,
                ..Ias15Config::default()
            },
        }
    }

    /// Integrates from `epoch_jd` to every target in `targets` (in either direction) and
    /// returns one dense trajectory spanning all of them.
    pub fn run<E: PlanetaryEphemeris + ?Sized>(
        &self,
        eph: &mut E,
        targets: &[f64],
    ) -> Result<Trajectory> {
        if self.particles.is_empty() {
            return Err(PackerError::Argument("nothing to propagate".into()));
        }
        let x0: Vec<f64> = self
            .particles
            .iter()
            .flat_map(|p| [p.state.pos.x, p.state.pos.y, p.state.pos.z])
            .collect();
        let v0: Vec<f64> = self
            .particles
            .iter()
            .flat_map(|p| [p.state.vel.x, p.state.vel.y, p.state.vel.z])
            .collect();
        let gms = self.particles.iter().map(|p| p.gm).collect::<Vec<_>>();
        let mut force = NBodyForce::new(
            eph,
            self.epoch_jd,
            self.externals.clone(),
            gms,
            self.sun,
            self.relativity,
        );
        let lo = targets.iter().copied().fold(self.epoch_jd, f64::min) - self.epoch_jd;
        let hi = targets.iter().copied().fold(self.epoch_jd, f64::max) - self.epoch_jd;
        let mut back = Vec::new();
        let mut fwd = Vec::new();
        if lo < 0.0 {
            let mut it = Ias15::new(0.0, x0.clone(), v0.clone(), self.config)?;
            it.integrate_to(&mut force, lo, |s| back.push(s.clone()))?;
        }
        if hi > 0.0 {
            let mut it = Ias15::new(0.0, x0, v0, self.config)?;
            it.integrate_to(&mut force, hi, |s| fwd.push(s.clone()))?;
        }
        back.reverse();
        back.extend(fwd);
        Ok(Trajectory {
            epoch_jd: self.epoch_jd,
            bodies: self.particles.iter().map(|p| p.body).collect(),
            steps: back,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Ephemeris with a single Sun fixed at the origin.
    struct FixedSun;
    impl PlanetaryEphemeris for FixedSun {
        fn state(&mut self, body: Body, _jd: f64) -> Result<PosVel> {
            match body {
                Body::Sun => Ok(PosVel::default()),
                b => Err(PackerError::Eph(malik_eph_core::EphError::UnsupportedBody(
                    b,
                ))),
            }
        }
        fn coverage(&self, _b: Body) -> Option<(f64, f64)> {
            None
        }
    }

    fn circular(r: f64) -> PosVel {
        let v = (GM_SUN / r).sqrt();
        PosVel::new(Vec3::new(r, 0.0, 0.0), Vec3::new(0.0, v, 0.0))
    }

    #[test]
    fn two_body_circular_orbit_is_exact() {
        let r = 2.7;
        let p = Propagation {
            epoch_jd: 2_451_545.0,
            particles: vec![Particle {
                body: Body::Ceres,
                gm: 0.0,
                state: circular(r),
            }],
            externals: vec![(Body::Sun, GM_SUN)],
            sun: SunRef::None,
            relativity: false,
            config: Ias15Config::default(),
        };
        let n = (GM_SUN / (r * r * r)).sqrt();
        let traj = p
            .run(
                &mut FixedSun,
                &[2_451_545.0 + 36_525.0, 2_451_545.0 - 3_652.5],
            )
            .unwrap();
        for dt in [-3_652.5, -100.25, 0.0, 777.7, 20_000.0, 36_525.0] {
            let s = traj.state(Body::Ceres, 2_451_545.0 + dt).unwrap();
            let expect = Vec3::new(r * (n * dt).cos(), r * (n * dt).sin(), 0.0);
            assert!(
                (s.pos - expect).norm() < 1e-10,
                "dt={dt}: {:e}",
                (s.pos - expect).norm()
            );
        }
    }

    /// Mercury-like orbit: GR perihelion advance `6πGM/(c² a (1−e²))` per orbit (≈ 43″/cy).
    #[test]
    fn schwarzschild_perihelion_precession() {
        let (a, e) = (0.387_098_93, 0.205_630_69);
        let rp = a * (1.0 - e);
        let vp = (GM_SUN * (1.0 + e) / rp).sqrt();
        let state = PosVel::new(Vec3::new(rp, 0.0, 0.0), Vec3::new(0.0, vp, 0.0));
        let mk = |gr: bool| Propagation {
            epoch_jd: 2_451_545.0,
            particles: vec![Particle {
                body: Body::Mercury,
                gm: 0.0,
                state,
            }],
            externals: vec![(Body::Sun, GM_SUN)],
            sun: SunRef::External(0),
            relativity: gr,
            config: Ias15Config::default(),
        };
        let t0 = 2_451_545.0;
        let end = t0 + 36_525.0;
        let lrl_angle = |s: PosVel| {
            // Laplace-Runge-Lenz vector direction (points to perihelion).
            let h = s.pos.cross(s.vel);
            let ev = s.vel.cross(h) * (1.0 / GM_SUN) - s.pos.normalized();
            ev.y.atan2(ev.x)
        };
        let period = core::f64::consts::TAU * (a * a * a / GM_SUN).sqrt();
        // Orbit-averaged osculating perihelion removes the short-period 1PN terms.
        let mean_angle = |traj: &Trajectory, from: f64| {
            (0..64)
                .map(|k| {
                    lrl_angle(
                        traj.state(Body::Mercury, from + period * k as f64 / 64.0)
                            .unwrap(),
                    )
                })
                .sum::<f64>()
                / 64.0
        };
        let with = mk(true).run(&mut FixedSun, &[end]).unwrap();
        let without = mk(false).run(&mut FixedSun, &[end]).unwrap();
        let c2 = SPEED_OF_LIGHT_AU_PER_DAY * SPEED_OF_LIGHT_AU_PER_DAY;
        let per_orbit = 6.0 * core::f64::consts::PI * GM_SUN / (c2 * a * (1.0 - e * e));
        let arcsec = |x: f64| x.to_degrees() * 3600.0;
        let span = end - period - t0;
        let measured = (mean_angle(&with, end - period) - mean_angle(&with, t0)) * 36_525.0 / span;
        let newtonian = lrl_angle(without.state(Body::Mercury, end).unwrap());
        let expected = per_orbit * 36_525.0 / period;
        assert!(arcsec(newtonian).abs() < 1e-3);
        assert!(
            (arcsec(measured) - arcsec(expected)).abs() < 0.02,
            "{} vs {}",
            arcsec(measured),
            arcsec(expected)
        );
        assert!((arcsec(expected) - 42.98).abs() < 0.1);
    }
}
