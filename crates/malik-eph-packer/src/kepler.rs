//! Low-precision analytic planetary model: E. M. Standish, *Keplerian Elements for Approximate
//! Positions of the Major Planets* (JPL Solar System Dynamics, public domain), Table 1
//! (mean ecliptic and equinox of J2000, valid 1800–2050, errors of a few arcminutes at most).
//!
//! It is **only** a self-contained fallback perturber model for offline tests and quick
//! experiments; production packs must use DE440/DE441 (`.bsp` / ASCII) as perturbers.

use malik_eph_core::{Body, EphError, Vec3};

use crate::constants::{
    GM_EMB, GM_JUPITER, GM_MARS, GM_MERCURY, GM_NEPTUNE, GM_PLUTO, GM_SATURN, GM_SUN, GM_URANUS,
    GM_VENUS,
};
use crate::ephemeris::{PlanetaryEphemeris, PosVel};
use crate::error::{PackerError, Result};

/// J2000 obliquity used by Standish for these elements (23.43928°) to rotate to ICRF axes.
const OBLIQUITY_J2000_DEG: f64 = 23.439_28;

/// `[a, e, I, L, ϖ, Ω]` and their rates per Julian century (AU, degrees).
struct Elements {
    body: Body,
    gm: f64,
    el: [f64; 6],
    rate: [f64; 6],
}

const TABLE1: [Elements; 9] = [
    Elements {
        body: Body::Mercury,
        gm: GM_MERCURY,
        el: [
            0.387_099_27,
            0.205_635_93,
            7.004_979_02,
            252.250_323_5,
            77.457_796_28,
            48.330_765_93,
        ],
        rate: [
            0.000_000_37,
            0.000_019_06,
            -0.005_947_49,
            149_472.674_111_75,
            0.160_476_89,
            -0.125_340_81,
        ],
    },
    Elements {
        body: Body::Venus,
        gm: GM_VENUS,
        el: [
            0.723_335_66,
            0.006_776_72,
            3.394_676_05,
            181.979_099_5,
            131.602_467_18,
            76.679_842_55,
        ],
        rate: [
            0.000_003_9,
            -0.000_041_07,
            -0.000_788_9,
            58_517.815_387_29,
            0.002_683_29,
            -0.277_694_18,
        ],
    },
    Elements {
        body: Body::EarthMoonBarycenter,
        gm: GM_EMB,
        el: [
            1.000_002_61,
            0.016_711_23,
            -0.000_015_31,
            100.464_571_66,
            102.937_681_93,
            0.0,
        ],
        rate: [
            0.000_005_62,
            -0.000_043_92,
            -0.012_946_68,
            35_999.372_449_81,
            0.323_273_64,
            0.0,
        ],
    },
    Elements {
        body: Body::Mars,
        gm: GM_MARS,
        el: [
            1.523_710_34,
            0.093_394_1,
            1.849_691_42,
            -4.553_432_05,
            -23.943_629_59,
            49.559_538_91,
        ],
        rate: [
            0.000_018_47,
            0.000_078_82,
            -0.008_131_31,
            19_140.302_684_99,
            0.444_410_88,
            -0.292_573_43,
        ],
    },
    Elements {
        body: Body::Jupiter,
        gm: GM_JUPITER,
        el: [
            5.202_887,
            0.048_386_24,
            1.304_396_95,
            34.396_440_51,
            14.728_479_83,
            100.473_909_09,
        ],
        rate: [
            -0.000_116_07,
            -0.000_132_53,
            -0.001_837_14,
            3_034.746_127_75,
            0.212_526_68,
            0.204_691_06,
        ],
    },
    Elements {
        body: Body::Saturn,
        gm: GM_SATURN,
        el: [
            9.536_675_94,
            0.053_861_79,
            2.485_991_87,
            49.954_244_23,
            92.598_878_31,
            113.662_424_48,
        ],
        rate: [
            -0.001_250_6,
            -0.000_509_91,
            0.001_936_09,
            1_222.493_622_01,
            -0.418_972_16,
            -0.288_677_94,
        ],
    },
    Elements {
        body: Body::Uranus,
        gm: GM_URANUS,
        el: [
            19.189_164_64,
            0.047_257_44,
            0.772_637_83,
            313.238_104_51,
            170.954_276_3,
            74.016_925_03,
        ],
        rate: [
            -0.001_961_76,
            -0.000_043_97,
            -0.002_429_39,
            428.482_027_85,
            0.408_052_81,
            0.042_405_89,
        ],
    },
    Elements {
        body: Body::Neptune,
        gm: GM_NEPTUNE,
        el: [
            30.069_922_76,
            0.008_590_48,
            1.770_043_47,
            -55.120_029_69,
            44.964_762_27,
            131.784_225_74,
        ],
        rate: [
            0.000_262_91,
            0.000_051_05,
            0.000_353_72,
            218.459_453_25,
            -0.322_414_64,
            -0.012_627_24,
        ],
    },
    Elements {
        body: Body::Pluto,
        gm: GM_PLUTO,
        el: [
            39.482_116_75,
            0.248_827_3,
            17.140_012_06,
            238.929_038_33,
            224.068_916_29,
            110.303_936_84,
        ],
        rate: [
            -0.000_315_96,
            0.000_051_7,
            0.000_048_18,
            145.207_805_15,
            -0.040_629_42,
            -0.011_834_82,
        ],
    },
];

/// Solves Kepler's equation `E − e sin E = M` (radians) by Newton iteration.
pub fn solve_kepler(m: f64, e: f64) -> f64 {
    let m = m.rem_euclid(core::f64::consts::TAU);
    let mut ecc = if e < 0.8 { m } else { core::f64::consts::PI };
    for _ in 0..60 {
        let f = ecc - e * ecc.sin() - m;
        let d = f / (1.0 - e * ecc.cos());
        ecc -= d;
        if d.abs() < 1e-15 {
            break;
        }
    }
    ecc
}

/// Heliocentric J2000-ecliptic state of an element set at `T` centuries from J2000.
fn heliocentric_ecliptic(el: &Elements, t: f64) -> (Vec3, Vec3) {
    let deg = core::f64::consts::PI / 180.0;
    let v: Vec<f64> = (0..6).map(|i| el.el[i] + el.rate[i] * t).collect();
    let (a, e, inc, l, varpi, node) = (v[0], v[1], v[2] * deg, v[3] * deg, v[4] * deg, v[5] * deg);
    let omega = varpi - node;
    let m = l - varpi;
    let ecc = solve_kepler(m, e);
    let n = el.rate[3] * deg / 36_525.0; // mean motion, rad/day
    let edot = n / (1.0 - e * ecc.cos());
    let sq = (1.0 - e * e).sqrt();
    let (xp, yp) = (a * (ecc.cos() - e), a * sq * ecc.sin());
    let (vxp, vyp) = (-a * ecc.sin() * edot, a * sq * ecc.cos() * edot);
    let (so, co) = omega.sin_cos();
    let (sn, cn) = node.sin_cos();
    let (si, ci) = inc.sin_cos();
    let rot = |x: f64, y: f64| {
        Vec3::new(
            (co * cn - so * sn * ci) * x + (-so * cn - co * sn * ci) * y,
            (co * sn + so * cn * ci) * x + (-so * sn + co * cn * ci) * y,
            (so * si) * x + (co * si) * y,
        )
    };
    (rot(xp, yp), rot(vxp, vyp))
}

/// Ecliptic J2000 → ICRF (equatorial) rotation.
fn ecliptic_to_icrf(v: Vec3) -> Vec3 {
    let (s, c) = (OBLIQUITY_J2000_DEG.to_radians()).sin_cos();
    Vec3::new(v.x, c * v.y - s * v.z, s * v.y + c * v.z)
}

/// Keplerian planets with a mass-weighted barycentric Sun. Moon is not modelled.
#[derive(Debug, Clone, Copy, Default)]
pub struct KeplerPlanets;

impl KeplerPlanets {
    /// Heliocentric ICRF states of all 9 modelled bodies. Velocities are 5-point (4th-order)
    /// central differences of the full time-dependent element model, so secular element
    /// rates are included (truncation ≲ 1e-12 AU/day even for Mercury at perihelion).
    fn heliocentric_all(jd: f64) -> [(Body, f64, PosVel); 9] {
        const H: f64 = 0.05;
        // Offset first so the ±H step is exact (JD ulp ≈ 5e-10 day would spoil the difference).
        let days = jd - crate::constants::JD_J2000;
        let cy = |d: f64| (days + d) / 36_525.0;
        core::array::from_fn(|i| {
            let el = &TABLE1[i];
            let r = heliocentric_ecliptic(el, cy(0.0)).0;
            let p = |k: f64| heliocentric_ecliptic(el, cy(k * H)).0;
            let v = (p(-2.0) - p(2.0) + (p(1.0) - p(-1.0)) * 8.0) * (1.0 / (12.0 * H));
            (
                el.body,
                el.gm,
                PosVel::new(ecliptic_to_icrf(r), ecliptic_to_icrf(v)),
            )
        })
    }

    /// Barycentric Sun: `r_☉ = −Σ μ_i r_i / Σ μ` (planets heliocentric).
    fn sun_offset(all: &[(Body, f64, PosVel); 9]) -> PosVel {
        let total = GM_SUN + all.iter().map(|x| x.1).sum::<f64>();
        let mut p = Vec3::ZERO;
        let mut v = Vec3::ZERO;
        for (_, gm, s) in all {
            p = p + s.pos * *gm;
            v = v + s.vel * *gm;
        }
        PosVel::new(p * (-1.0 / total), v * (-1.0 / total))
    }
}

impl PlanetaryEphemeris for KeplerPlanets {
    fn state(&mut self, body: Body, jd: f64) -> Result<PosVel> {
        if !jd.is_finite() {
            return Err(PackerError::Argument("non-finite JD".into()));
        }
        let all = Self::heliocentric_all(jd);
        let sun = Self::sun_offset(&all);
        if body == Body::Sun {
            return Ok(sun);
        }
        all.iter()
            .find(|x| x.0 == body)
            .map(|x| PosVel::new(x.2.pos + sun.pos, x.2.vel + sun.vel))
            .ok_or(PackerError::Eph(EphError::UnsupportedBody(body)))
    }

    fn coverage(&self, body: Body) -> Option<(f64, f64)> {
        (body == Body::Sun || TABLE1.iter().any(|e| e.body == body))
            .then_some((f64::NEG_INFINITY, f64::INFINITY))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kepler_equation_converges() {
        for &e in &[0.0, 0.1, 0.5, 0.9, 0.99] {
            for k in 0..20 {
                let m = k as f64 * 0.33;
                let ecc = solve_kepler(m, e);
                let resid = ecc - e * ecc.sin() - m.rem_euclid(core::f64::consts::TAU);
                assert!(resid.abs() < 1e-12, "e={e} m={m}");
            }
        }
    }

    #[test]
    fn velocity_matches_finite_difference() {
        let mut k = KeplerPlanets;
        for body in [
            Body::Mercury,
            Body::EarthMoonBarycenter,
            Body::Jupiter,
            Body::Sun,
        ] {
            let jd = 2_451_545.0 + 1234.5;
            let s = k.state(body, jd).unwrap();
            let p1 = k.state(body, jd + 0.01).unwrap().pos;
            let p0 = k.state(body, jd - 0.01).unwrap().pos;
            let fd = (p1 - p0) * (1.0 / 0.02);
            assert!((fd - s.vel).norm() < 1e-6 * s.vel.norm(), "{body:?}");
        }
    }
}
