#![forbid(unsafe_code)]
//! Astrological house systems for `Malik-Eph`, computed by classical spherical trigonometry.
//!
//! All formulas are derived from classical spherical astronomy (celestial sphere geometry of
//! horizon, meridian, prime vertical, equator and ecliptic), see e.g. the *Explanatory Supplement
//! to the Astronomical Almanac* and Meeus, *Astronomical Algorithms* (ascendant / midheaven).
//!
//! Conventions:
//! - `armc` is the Right Ascension of the MC (local apparent sidereal time) in degrees, evaluated
//!   in **UT1** (`GAST + east longitude`).
//! - `true_obliquity` is the true obliquity of the ecliptic of date (mean + nutation), in **TT**.
//! - Geographic latitude is positive North, longitude positive East.
//! - Cusp index 0 is House 1, index 9 is House 10.
//!
//! Polar guard: inside the polar circles (`|φ| >= 90° − ε`) the latitude-dependent quadrant systems
//! (Placidus, Koch, Alcabitius, Regiomontanus, Campanus, Topocentric) become ill-defined (circumpolar
//! ecliptic degrees, non-monotonic cusps). In that case — or whenever a semi-arc system meets
//! `|tan φ · tan δ| >= 1` — the intermediate cusps are resolved with Porphyry and
//! `polar_fallback = true` is reported. The ASC is always the *real* eastern intersection of the
//! ecliptic with the horizon.

use malik_eph_core::{wrap_deg_360, wrap_deg_signed_180, Vec3};
pub use malik_eph_core::{EphError, HouseCusps, HouseSystem};

/// Default rate of advance of the ARMC (sidereal rotation of the Earth) in degrees per UT1 day.
pub const DEFAULT_ARMC_RATE_DEG_PER_DAY: f64 = 360.985_647_366_29;

/// ARMC half-step (degrees) for centered finite-difference speeds.
const SPEED_STEP_DEG: f64 = 1e-3;

/// Placidus convergence tolerance on the right-ascension offset (degrees).
const PLACIDUS_TOL_DEG: f64 = 1e-12;

/// Maximum fixed-point iterations before switching to bisection for Placidus.
const PLACIDUS_MAX_FIXED_POINT_ITER: usize = 500;

/// Kept for workspace bootstrap compatibility.
pub fn crate_ready() -> bool {
    true
}

// ── Degree trigonometry ─────────────────────────────────────────────────────

#[inline]
fn sind(x: f64) -> f64 {
    x.to_radians().sin()
}

#[inline]
fn cosd(x: f64) -> f64 {
    x.to_radians().cos()
}

#[inline]
fn tand(x: f64) -> f64 {
    x.to_radians().tan()
}

#[inline]
fn atan2d(y: f64, x: f64) -> f64 {
    y.atan2(x).to_degrees()
}

#[inline]
fn asind(x: f64) -> f64 {
    x.clamp(-1.0, 1.0).asin().to_degrees()
}

#[inline]
fn acosd(x: f64) -> f64 {
    x.clamp(-1.0, 1.0).acos().to_degrees()
}

// ── Primary angles ──────────────────────────────────────────────────────────

/// Ecliptic longitude of the ecliptic point with right ascension `ra_deg` (projection along hour
/// circles). For `ra = ARMC` this is the Midheaven.
#[inline]
fn ra_to_ecliptic(ra_deg: f64, eps_deg: f64) -> f64 {
    wrap_deg_360(atan2d(sind(ra_deg), cosd(ra_deg) * cosd(eps_deg)))
}

/// Ecliptic longitude of the equator point with right ascension `ra_deg` projected along circles
/// of celestial latitude (orthogonally onto the ecliptic).
#[inline]
fn equator_point_to_ecliptic(ra_deg: f64, eps_deg: f64) -> f64 {
    wrap_deg_360(atan2d(sind(ra_deg) * cosd(eps_deg), cosd(ra_deg)))
}

/// Declination of the ecliptic point at longitude `lon_deg` (zero ecliptic latitude).
#[inline]
fn ecliptic_declination(lon_deg: f64, eps_deg: f64) -> f64 {
    asind(sind(eps_deg) * sind(lon_deg))
}

/// Semi-diurnal arc `acos(−tan φ · tan δ)` in degrees, or `None` for circumpolar / never-rising
/// declinations (`|tan φ · tan δ| >= 1`, the polar guard condition).
#[inline]
fn semi_diurnal_arc(lat_deg: f64, dec_deg: f64) -> Option<f64> {
    let t = tand(lat_deg) * tand(dec_deg);
    if t.is_nan() || t.abs() >= 1.0 {
        None
    } else {
        Some(acosd(-t))
    }
}

/// Pole height `p` such that `tan p = k · tan φ`, evaluated without overflow at `|φ| = 90°`.
#[inline]
fn scaled_pole(k: f64, lat_deg: f64) -> f64 {
    atan2d(k * sind(lat_deg), cosd(lat_deg))
}

/// Ecliptic point whose oblique ascension under pole height `pole_deg` equals `oa_deg`
/// (the "ascendant" of a fictitious horizon whose east point has right ascension `oa_deg`).
///
/// `tan λ = sin OA / (cos OA · cos ε − tan p · sin ε)`, multiplied through by `cos p >= 0`
/// to keep the correct quadrant and stay finite at `p = ±90°`.
#[inline]
fn asc_from_oa(oa_deg: f64, pole_deg: f64, eps_deg: f64) -> f64 {
    let cp = cosd(pole_deg);
    let y = sind(oa_deg) * cp;
    let x = cosd(oa_deg) * cosd(eps_deg) * cp - sind(pole_deg) * sind(eps_deg);
    wrap_deg_360(atan2d(y, x))
}

/// Midheaven (upper-meridian ecliptic point): `λ = atan2(sin ARMC, cos ARMC · cos ε)`.
pub fn midheaven_deg(armc_deg: f64, true_obliquity_deg: f64) -> f64 {
    ra_to_ecliptic(armc_deg, true_obliquity_deg)
}

/// Ascendant: the ecliptic point on the **eastern** horizon, valid at every latitude
/// (including inside the polar circles, where the classical formula may return the western point).
pub fn ascendant_deg(armc_deg: f64, geolat_deg: f64, true_obliquity_deg: f64) -> f64 {
    let asc = asc_from_oa(armc_deg + 90.0, geolat_deg, true_obliquity_deg);
    // Sign of (ecliptic direction · east point) for the classical solution:
    // cos ε · cos φ + sin φ · sin ε · sin ARMC. Negative => western intersection, flip it.
    let east = cosd(true_obliquity_deg) * cosd(geolat_deg)
        + sind(geolat_deg) * sind(true_obliquity_deg) * sind(armc_deg);
    if east < 0.0 {
        wrap_deg_360(asc + 180.0)
    } else {
        asc
    }
}

/// Converts an equatorial-of-date direction to ecliptic longitude.
#[inline]
fn vec_to_ecliptic_lon(v: Vec3, eps_deg: f64) -> f64 {
    let ye = v.y * cosd(eps_deg) + v.z * sind(eps_deg);
    wrap_deg_360(atan2d(ye, v.x))
}

/// Vertex: western intersection of the ecliptic with the prime vertical.
pub fn vertex_deg(armc_deg: f64, geolat_deg: f64, true_obliquity_deg: f64) -> f64 {
    let (st, ct) = (sind(armc_deg), cosd(armc_deg));
    let (sp, cp) = (sind(geolat_deg), cosd(geolat_deg));
    let (se, ce) = (sind(true_obliquity_deg), cosd(true_obliquity_deg));
    // Pole of the prime vertical = horizon North point; pole of the ecliptic.
    let north = Vec3::new(-sp * ct, -sp * st, cp);
    let ecl_pole = Vec3::new(0.0, -se, ce);
    let east = Vec3::new(-st, ct, 0.0);
    let mut line = north.cross(ecl_pole);
    if line.norm() < 1e-14 {
        // Ecliptic coincides with the prime vertical: take the western horizon point (DSC).
        return wrap_deg_360(ascendant_deg(armc_deg, geolat_deg, true_obliquity_deg) + 180.0);
    }
    if line.dot(east) > 0.0 {
        line = -line;
    }
    vec_to_ecliptic_lon(line, true_obliquity_deg)
}

/// Equatorial Ascendant (East Point): ecliptic longitude of the equator's east point
/// (`RA = ARMC + 90°`) projected orthogonally onto the ecliptic.
pub fn equatorial_ascendant_deg(armc_deg: f64, true_obliquity_deg: f64) -> f64 {
    equator_point_to_ecliptic(armc_deg + 90.0, true_obliquity_deg)
}

// ── House systems ───────────────────────────────────────────────────────────

/// Positions at one instant (no speeds).
#[derive(Debug, Clone, Copy)]
struct Snapshot {
    cusps: [f64; 12],
    asc: f64,
    mc: f64,
    vertex: f64,
    equasc: f64,
    polar_fallback: bool,
}

/// Builds a full cusp set from the six eastern cusps (10, 11, 12, 1, 2, 3) plus opposites.
fn quadrant_cusps(mc: f64, c11: f64, c12: f64, asc: f64, c2: f64, c3: f64) -> [f64; 12] {
    let mut c = [0.0; 12];
    c[9] = wrap_deg_360(mc);
    c[10] = wrap_deg_360(c11);
    c[11] = wrap_deg_360(c12);
    c[0] = wrap_deg_360(asc);
    c[1] = wrap_deg_360(c2);
    c[2] = wrap_deg_360(c3);
    for i in [9usize, 10, 11, 0, 1, 2] {
        c[(i + 6) % 12] = wrap_deg_360(c[i] + 180.0);
    }
    c
}

fn porphyry(asc: f64, mc: f64) -> [f64; 12] {
    let upper = wrap_deg_360(asc - mc) / 3.0; // MC -> ASC
    let ic = wrap_deg_360(mc + 180.0);
    let lower = wrap_deg_360(ic - asc) / 3.0; // ASC -> IC
    quadrant_cusps(
        mc,
        mc + upper,
        mc + 2.0 * upper,
        asc,
        asc + lower,
        asc + 2.0 * lower,
    )
}

/// Placidus cusp: ecliptic point whose meridian distance is `frac` of its semi-diurnal arc
/// (`diurnal = true`, houses 11/12) or semi-nocturnal arc (`diurnal = false`, houses 3/2).
///
/// Unknown `x`: RA offset from the MC (diurnal) or from the IC (nocturnal). Solved by fixed-point
/// iteration `x = frac · arc(δ(λ(x)))`, with a bisection safety net if it fails to contract.
fn placidus_cusp(armc: f64, lat: f64, eps: f64, frac: f64, diurnal: bool) -> Option<f64> {
    let ra_of = |x: f64| if diurnal { armc + x } else { armc + 180.0 - x };
    let arc_of = |x: f64| -> Option<f64> {
        let dec = ecliptic_declination(ra_to_ecliptic(ra_of(x), eps), eps);
        let sda = semi_diurnal_arc(lat, dec)?;
        Some(if diurnal { sda } else { 180.0 - sda })
    };

    let mut x = frac * 90.0;
    let mut converged = false;
    for _ in 0..PLACIDUS_MAX_FIXED_POINT_ITER {
        let nx = frac * arc_of(x)?;
        let done = (nx - x).abs() < PLACIDUS_TOL_DEG;
        x = nx;
        if done {
            converged = true;
            break;
        }
    }
    if !converged {
        // h(x) = x - frac·arc(x): h(0) < 0, h(180) > 0 since frac <= 2/3 and arc < 180.
        let (mut lo, mut hi) = (0.0_f64, 180.0_f64);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if mid - frac * arc_of(mid)? < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
            if hi - lo < PLACIDUS_TOL_DEG {
                break;
            }
        }
        x = 0.5 * (lo + hi);
    }
    Some(ra_to_ecliptic(ra_of(x), eps))
}

fn placidus(armc: f64, lat: f64, eps: f64, asc: f64, mc: f64) -> Option<[f64; 12]> {
    let c11 = placidus_cusp(armc, lat, eps, 1.0 / 3.0, true)?;
    let c12 = placidus_cusp(armc, lat, eps, 2.0 / 3.0, true)?;
    let c2 = placidus_cusp(armc, lat, eps, 2.0 / 3.0, false)?;
    let c3 = placidus_cusp(armc, lat, eps, 1.0 / 3.0, false)?;
    Some(quadrant_cusps(mc, c11, c12, asc, c2, c3))
}

/// Koch: trisection of the MC degree's semi-diurnal arc `D`; cusps are the ascendants of the
/// birthplace at ARMC `θ ± k·D/3` (the MC degree rose at `θ − D`, the IC degree rises at `θ + D`).
fn koch(armc: f64, lat: f64, eps: f64, asc: f64, mc: f64) -> Option<[f64; 12]> {
    let d = semi_diurnal_arc(lat, ecliptic_declination(mc, eps))?;
    let asc_at = |theta: f64| asc_from_oa(theta + 90.0, lat, eps);
    Some(quadrant_cusps(
        mc,
        asc_at(armc - 2.0 * d / 3.0),
        asc_at(armc - d / 3.0),
        asc,
        asc_at(armc + d / 3.0),
        asc_at(armc + 2.0 * d / 3.0),
    ))
}

/// Alcabitius: trisection of the ASC's semi-diurnal / semi-nocturnal arcs in right ascension,
/// projected onto the ecliptic along hour circles.
fn alcabitius(armc: f64, lat: f64, eps: f64, asc: f64, mc: f64) -> Option<[f64; 12]> {
    let sda = semi_diurnal_arc(lat, ecliptic_declination(asc, eps))?;
    let sna = 180.0 - sda;
    let ecl = |ra: f64| ra_to_ecliptic(ra, eps);
    Some(quadrant_cusps(
        mc,
        ecl(armc + sda / 3.0),
        ecl(armc + 2.0 * sda / 3.0),
        asc,
        ecl(armc + sda + sna / 3.0),
        ecl(armc + sda + 2.0 * sna / 3.0),
    ))
}

/// Regiomontanus: equator divided every 30° from the meridian, projected by great circles through
/// the North/South points of the horizon (pole height `tan p = tan φ · sin H`).
fn regiomontanus(armc: f64, lat: f64, eps: f64, asc: f64, mc: f64) -> [f64; 12] {
    let cusp = |h: f64| asc_from_oa(armc + h, scaled_pole(sind(h), lat), eps);
    quadrant_cusps(mc, cusp(30.0), cusp(60.0), asc, cusp(120.0), cusp(150.0))
}

/// Campanus: prime vertical divided every 30° from the zenith, projected by great circles through
/// the North/South points of the horizon. The prime-vertical angle `A` maps to the equatorial
/// hour angle `H` by `tan H = cos φ · tan A`, then to a Regiomontanus-like pole height.
fn campanus(armc: f64, lat: f64, eps: f64, asc: f64, mc: f64) -> [f64; 12] {
    let cusp = |a: f64| {
        let h = atan2d(cosd(lat) * sind(a), cosd(a));
        asc_from_oa(armc + h, scaled_pole(sind(h), lat), eps)
    };
    quadrant_cusps(mc, cusp(30.0), cusp(60.0), asc, cusp(120.0), cusp(150.0))
}

/// Topocentric (Polich–Page): pole heights `tan p = tan φ / 3` and `2 · tan φ / 3`.
fn topocentric(armc: f64, lat: f64, eps: f64, asc: f64, mc: f64) -> [f64; 12] {
    let p1 = scaled_pole(1.0 / 3.0, lat);
    let p2 = scaled_pole(2.0 / 3.0, lat);
    quadrant_cusps(
        mc,
        asc_from_oa(armc + 30.0, p1, eps),
        asc_from_oa(armc + 60.0, p2, eps),
        asc,
        asc_from_oa(armc + 120.0, p2, eps),
        asc_from_oa(armc + 150.0, p1, eps),
    )
}

fn snapshot(armc: f64, lat: f64, eps: f64, system: HouseSystem) -> Snapshot {
    let armc = wrap_deg_360(armc);
    let asc = ascendant_deg(armc, lat, eps);
    let mc = midheaven_deg(armc, eps);
    let vertex = vertex_deg(armc, lat, eps);
    let equasc = equatorial_ascendant_deg(armc, eps);
    let inside_polar_circle = lat.abs() >= 90.0 - eps;

    let mut polar_fallback = false;
    let mut quadrant = |native: Option<[f64; 12]>| match native {
        Some(c) if !inside_polar_circle && c.iter().all(|v| v.is_finite()) => c,
        _ => {
            polar_fallback = true;
            porphyry(asc, mc)
        }
    };

    let cusps = match system {
        HouseSystem::Porphyry => porphyry(asc, mc),
        HouseSystem::Equal => core::array::from_fn(|i| wrap_deg_360(asc + 30.0 * i as f64)),
        HouseSystem::WholeSign => {
            let start = (asc / 30.0).floor() * 30.0;
            core::array::from_fn(|i| wrap_deg_360(start + 30.0 * i as f64))
        }
        HouseSystem::Morinus => {
            core::array::from_fn(|i| equator_point_to_ecliptic(armc + 90.0 + 30.0 * i as f64, eps))
        }
        HouseSystem::Placidus => {
            let native = if inside_polar_circle {
                None
            } else {
                placidus(armc, lat, eps, asc, mc)
            };
            quadrant(native)
        }
        HouseSystem::Koch => quadrant(koch(armc, lat, eps, asc, mc)),
        HouseSystem::Alcabitius => quadrant(alcabitius(armc, lat, eps, asc, mc)),
        HouseSystem::Regiomontanus => quadrant(Some(regiomontanus(armc, lat, eps, asc, mc))),
        HouseSystem::Campanus => quadrant(Some(campanus(armc, lat, eps, asc, mc))),
        HouseSystem::Topocentric => quadrant(Some(topocentric(armc, lat, eps, asc, mc))),
    };

    Snapshot {
        cusps,
        asc,
        mc,
        vertex,
        equasc,
        polar_fallback,
    }
}

// ── Public API ──────────────────────────────────────────────────────────────

fn validate(armc: f64, lat: f64, eps: f64, rate: f64) -> Result<(), EphError> {
    if !armc.is_finite() {
        return Err(EphError::InvalidArgument("ARMC must be finite"));
    }
    if !lat.is_finite() || lat.abs() > 90.0 {
        return Err(EphError::InvalidGeographicCoordinates {
            lat_deg: lat,
            lon_deg: 0.0,
        });
    }
    if !eps.is_finite() || !(0.0..90.0).contains(&eps) {
        return Err(EphError::InvalidArgument(
            "true obliquity must be finite and within [0, 90) degrees",
        ));
    }
    if !rate.is_finite() {
        return Err(EphError::InvalidArgument("ARMC rate must be finite"));
    }
    Ok(())
}

/// Computes house cusps, angles and speeds from the local sidereal angle `ARMC`, using the default
/// sidereal rate [`DEFAULT_ARMC_RATE_DEG_PER_DAY`] for speeds.
pub fn compute_houses_from_armc(
    armc_deg: f64,
    geolat_deg: f64,
    true_obliquity_deg: f64,
    system: HouseSystem,
) -> Result<HouseCusps, EphError> {
    compute_houses_from_armc_with_rate(
        armc_deg,
        geolat_deg,
        true_obliquity_deg,
        system,
        DEFAULT_ARMC_RATE_DEG_PER_DAY,
    )
}

/// Like [`compute_houses_from_armc`] with an explicit ARMC rate (`deg/day`) for the speeds.
///
/// Speeds are centered finite differences in ARMC (wrap-safe), scaled by `armc_rate_deg_per_day`.
/// Whole Sign cusps are piecewise constant, so their speeds are reported as `0.0`.
pub fn compute_houses_from_armc_with_rate(
    armc_deg: f64,
    geolat_deg: f64,
    true_obliquity_deg: f64,
    system: HouseSystem,
    armc_rate_deg_per_day: f64,
) -> Result<HouseCusps, EphError> {
    validate(
        armc_deg,
        geolat_deg,
        true_obliquity_deg,
        armc_rate_deg_per_day,
    )?;
    let armc = wrap_deg_360(armc_deg);
    let (lat, eps) = (geolat_deg, true_obliquity_deg);

    let now = snapshot(armc, lat, eps, system);
    let plus = snapshot(armc + SPEED_STEP_DEG, lat, eps, system);
    let minus = snapshot(armc - SPEED_STEP_DEG, lat, eps, system);

    let scale = armc_rate_deg_per_day / (2.0 * SPEED_STEP_DEG);
    let speed = |a: f64, b: f64| wrap_deg_signed_180(a - b) * scale;

    let cusp_speeds: [f64; 12] = if system == HouseSystem::WholeSign {
        [0.0; 12]
    } else {
        core::array::from_fn(|i| speed(plus.cusps[i], minus.cusps[i]))
    };

    Ok(HouseCusps {
        cusps: now.cusps,
        cusp_speeds,
        asc: now.asc,
        mc: now.mc,
        armc,
        vertex: now.vertex,
        equasc: now.equasc,
        asc_speed: speed(plus.asc, minus.asc),
        mc_speed: speed(plus.mc, minus.mc),
        armc_speed: armc_rate_deg_per_day,
        polar_fallback: now.polar_fallback,
    })
}

/// Computes houses from apparent Greenwich sidereal time (`GAST`, UT1-based) and geographic
/// coordinates: `ARMC = GAST + east longitude`.
pub fn compute_houses(
    gast_deg: f64,
    geolat_deg: f64,
    geolon_deg: f64,
    true_obliquity_deg: f64,
    system: HouseSystem,
) -> Result<HouseCusps, EphError> {
    compute_houses_with_rate(
        gast_deg,
        geolat_deg,
        geolon_deg,
        true_obliquity_deg,
        system,
        DEFAULT_ARMC_RATE_DEG_PER_DAY,
    )
}

/// Like [`compute_houses`] with an explicit ARMC rate (`deg/day`).
pub fn compute_houses_with_rate(
    gast_deg: f64,
    geolat_deg: f64,
    geolon_deg: f64,
    true_obliquity_deg: f64,
    system: HouseSystem,
    armc_rate_deg_per_day: f64,
) -> Result<HouseCusps, EphError> {
    if !geolon_deg.is_finite()
        || geolon_deg.abs() > 360.0
        || !geolat_deg.is_finite()
        || geolat_deg.abs() > 90.0
    {
        return Err(EphError::InvalidGeographicCoordinates {
            lat_deg: geolat_deg,
            lon_deg: geolon_deg,
        });
    }
    if !gast_deg.is_finite() {
        return Err(EphError::InvalidArgument("GAST must be finite"));
    }
    compute_houses_from_armc_with_rate(
        wrap_deg_360(gast_deg + geolon_deg),
        geolat_deg,
        true_obliquity_deg,
        system,
        armc_rate_deg_per_day,
    )
}

#[cfg(test)]
mod tests;
