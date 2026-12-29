//! Lunar orbital points referred to the true ecliptic and equinox of date:
//! mean / true (osculating) ascending node and mean / osculating apogee ("Lilith").
//!
//! - Mean elements: Delaunay arguments of Simon et al. (1994) (`l`, `F`, `Ω`, referred to the
//!   mean equinox of date), plus nutation in longitude `Δψ` to reach the true equinox.
//! - Osculating elements: two-body Kepler elements of the geometric geocentric lunar state
//!   (`h = r × v`, Laplace-Runge-Lenz eccentricity vector) with `μ = GM_Earth + GM_Moon`.

use malik_eph_core::{wrap_deg_360, Body, EphError, JulianDate, QualityFlag, Vec3, AU_METERS};
use malik_eph_time::tt_to_tdb;

use crate::apparent::EphemerisSource;
use crate::frames::{centuries_tt, FrameOfDate};

/// `GM_Earth + GM_Moon` in `AU^3/day^2`: NASA JPL DE440 / DE441 header constant `GMB`
/// (`0.899701139294734660E-09`, identical in both ephemerides).
pub const GM_EARTH_MOON_AU3_PER_DAY2: f64 = 8.997_011_392_947_347e-10;

/// Mean Earth-Moon distance (semi-major axis of the mean orbit), 384 399 km, in AU.
pub const MOON_MEAN_DISTANCE_AU: f64 = 384_399_000.0 / AU_METERS;

/// Mean eccentricity of the lunar orbit.
pub const MOON_MEAN_ECCENTRICITY: f64 = 0.054_9;

/// True if `body` is an analytical / osculating lunar orbital point handled by this module.
#[inline]
pub fn is_lunar_point(body: Body) -> bool {
    matches!(
        body,
        Body::MeanNode | Body::TrueNode | Body::MeanLilith | Body::OsculatingLilith
    )
}

/// Mean inclination of the lunar orbit to the ecliptic (degrees).
pub const MOON_MEAN_INCLINATION_DEG: f64 = 5.145_396_4;

/// Horner evaluation of an angle in arcseconds and its derivative, returned in
/// degrees and degrees per TT day.
fn angle_rate(t: f64, coefficients: &[f64]) -> (f64, f64) {
    let (a, da) = coefficients
        .iter()
        .rev()
        .fold((0.0, 0.0), |(a, da), &k| (a * t + k, da * t + a));
    (
        wrap_deg_360(a / 3600.0),
        da / (3600.0 * malik_eph_core::DAYS_PER_JULIAN_CENTURY),
    )
}

/// Mean ascending node Ω and its rate (deg, deg/day, mean equinox of date).
pub fn mean_node_with_rate(jd_tt: JulianDate) -> (f64, f64) {
    angle_rate(
        centuries_tt(jd_tt),
        &[
            450_160.398_036,
            -6_962_890.543_1,
            7.472_2,
            0.007_702,
            -0.000_059_39,
        ],
    )
}

/// Mean longitude of the lunar ascending node Ω (deg, mean equinox of date).
pub fn mean_node_longitude_deg(jd_tt: JulianDate) -> f64 {
    mean_node_with_rate(jd_tt).0
}

// Argument of apogee ω = F − l + 180° (Simon et al. 1994). Subtract the
// coefficients first to avoid subtracting two large lunar angles at distant epochs.
fn apogee_argument(jd_tt: JulianDate) -> (f64, f64) {
    angle_rate(
        centuries_tt(jd_tt),
        &[
            497_911.277_196,
            21_611_339.630_0,
            -44.630_4,
            -0.052_672,
            0.000_248_87,
        ],
    )
}

/// Conventional unprojected mean longitude Ω + ω (deg, mean equinox of date).
/// For the ecliptic longitude used by MeanLilith see [mean_lilith_with_rate].
pub fn mean_apogee_longitude_deg(jd_tt: JulianDate) -> f64 {
    wrap_deg_360(mean_node_longitude_deg(jd_tt) + apogee_argument(jd_tt).0)
}

/// Ecliptic projection of the mean lunar apogee and its analytical rate (deg, deg/day,
/// mean equinox of date). MeanLilith uses Ω + atan2(cos i sin ω, cos ω), differing
/// from [mean_apogee_longitude_deg] by up to about 6.9 arcminutes. Latitude is zero.
pub fn mean_lilith_with_rate(jd_tt: JulianDate) -> (f64, f64) {
    let (node, node_rate) = mean_node_with_rate(jd_tt);
    let (arg, arg_rate) = apogee_argument(jd_tt);
    let (s, x) = arg.to_radians().sin_cos();
    let ci = MOON_MEAN_INCLINATION_DEG.to_radians().cos();
    let y = ci * s;
    (
        wrap_deg_360(node + y.atan2(x).to_degrees()),
        node_rate + arg_rate * ci / (x * x + y * y),
    )
}

/// Geometric geocentric lunar state `(r, v)` rotated to the true ecliptic and equinox of date.
pub fn moon_state_ecliptic_of_date<S: EphemerisSource + ?Sized>(
    src: &S,
    jd_tt: JulianDate,
    fod: &FrameOfDate,
) -> Result<(Vec3, Vec3, QualityFlag), EphError> {
    let (moon, q) = src.state(Body::Moon, tt_to_tdb(jd_tt))?;
    let m = fod.icrs_to_true_ecliptic;
    Ok((m.mul_vec(moon.pos), m.mul_vec(moon.vel), q))
}

/// Osculating ascending node: unit direction in the ecliptic of date scaled by the radius of the
/// osculating orbit at the node.
pub fn osculating_node(r: Vec3, v: Vec3) -> Vec3 {
    let h = r.cross(v);
    let om = h.x.atan2(-h.y);
    let n = Vec3::new(om.cos(), om.sin(), 0.0);
    let e_vec = eccentricity_vector(r, v);
    let p = h.norm_sq() / GM_EARTH_MOON_AU3_PER_DAY2;
    let denom = 1.0 + e_vec.dot(n);
    let dist = if denom > 0.0 { p / denom } else { r.norm() };
    n * dist
}

/// Laplace-Runge-Lenz eccentricity vector `e = (v × (r × v)) / μ − r / |r|`.
pub fn eccentricity_vector(r: Vec3, v: Vec3) -> Vec3 {
    let h = r.cross(v);
    v.cross(h) * (1.0 / GM_EARTH_MOON_AU3_PER_DAY2) - r * (1.0 / r.norm())
}

/// Osculating apogee: direction `−e/|e|` scaled to the apogee distance `a (1 + e)`.
pub fn osculating_apogee(r: Vec3, v: Vec3) -> Vec3 {
    let e_vec = eccentricity_vector(r, v);
    let e = e_vec.norm();
    let inv_a = 2.0 / r.norm() - v.norm_sq() / GM_EARTH_MOON_AU3_PER_DAY2;
    let dist = if inv_a > 0.0 && e > 0.0 {
        (1.0 + e) / inv_a
    } else {
        r.norm()
    };
    if e == 0.0 {
        return r * (-1.0);
    }
    e_vec * (-dist / e)
}

/// Cartesian vector (AU) of a lunar point in the true ecliptic and equinox of date.
pub fn lunar_point_ecliptic<S: EphemerisSource + ?Sized>(
    src: &S,
    body: Body,
    jd_tt: JulianDate,
    fod: &FrameOfDate,
) -> Result<(Vec3, QualityFlag), EphError> {
    let dpsi_deg = fod.dpsi_rad.to_degrees();
    let on_ecliptic = |lon_deg: f64, dist: f64| {
        let (s, c) = lon_deg.to_radians().sin_cos();
        Vec3::new(c * dist, s * dist, 0.0)
    };
    match body {
        Body::MeanNode => Ok((
            on_ecliptic(
                mean_node_longitude_deg(jd_tt) + dpsi_deg,
                MOON_MEAN_DISTANCE_AU,
            ),
            QualityFlag::Analytical,
        )),
        Body::MeanLilith => Ok((
            on_ecliptic(
                mean_lilith_with_rate(jd_tt).0 + dpsi_deg,
                MOON_MEAN_DISTANCE_AU * (1.0 + MOON_MEAN_ECCENTRICITY),
            ),
            QualityFlag::Analytical,
        )),
        Body::TrueNode => {
            let (r, v, q) = moon_state_ecliptic_of_date(src, jd_tt, fod)?;
            Ok((osculating_node(r, v), q))
        }
        Body::OsculatingLilith => {
            let (r, v, q) = moon_state_ecliptic_of_date(src, jd_tt, fod)?;
            Ok((osculating_apogee(r, v), q))
        }
        _ => Err(EphError::UnsupportedBody(body)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use malik_eph_core::JD_J2000;

    #[test]
    fn mean_node_at_j2000_and_rate() {
        let j = JulianDate::new(JD_J2000, 0.0);
        assert!((mean_node_longitude_deg(j) - 125.044_555).abs() < 1e-5);
        // Regression of the node: ~ -19.3413°/yr.
        let y = JulianDate::new(JD_J2000 + 365.25, 0.0);
        let d = malik_eph_core::wrap_deg_signed_180(
            mean_node_longitude_deg(y) - mean_node_longitude_deg(j),
        );
        assert!((d + 19.341).abs() < 0.01, "{d}");
    }

    #[test]
    fn mean_apogee_rate_is_about_40_7_deg_per_year() {
        let j = JulianDate::new(JD_J2000, 0.0);
        let y = JulianDate::new(JD_J2000 + 365.25, 0.0);
        let d = malik_eph_core::wrap_deg_signed_180(
            mean_apogee_longitude_deg(y) - mean_apogee_longitude_deg(j),
        );
        assert!((d - 40.69).abs() < 0.02, "{d}");
        // Mean perigee at J2000 is 83.353° (Simon et al. 1994): apogee 263.353°.
        assert!((mean_apogee_longitude_deg(j) - 263.353).abs() < 1e-3);
    }

    #[test]
    fn osculating_elements_of_circular_orbit() {
        // Circular orbit inclined 5° with node at 30°.
        let mu = GM_EARTH_MOON_AU3_PER_DAY2;
        let a = MOON_MEAN_DISTANCE_AU;
        let vc = (mu / a).sqrt();
        let (so, co) = 30f64.to_radians().sin_cos();
        let (si, ci) = 5f64.to_radians().sin_cos();
        // At the node: r along node direction, v perpendicular in the inclined plane.
        let r = Vec3::new(co * a, so * a, 0.0);
        let v = Vec3::new(-so * ci * vc, co * ci * vc, si * vc);
        let n = osculating_node(r, v);
        assert!((n.y.atan2(n.x).to_degrees() - 30.0).abs() < 1e-10);
        assert!((n.norm() - a).abs() < 1e-12);
    }
}
