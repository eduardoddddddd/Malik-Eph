//! Unit tests: every system is checked against its *geometric definition*, evaluated with
//! independent vector algebra on the celestial sphere (not with the production formulas).

use super::*;

const EPS: f64 = 23.436_7;
const MADRID: f64 = 40.4;
const REYKJAVIK: f64 = 64.1;
const TROMSO: f64 = 69.6;
const BUENOS_AIRES: f64 = -34.6;

const ALL: [HouseSystem; 10] = [
    HouseSystem::Placidus,
    HouseSystem::Koch,
    HouseSystem::Porphyry,
    HouseSystem::Regiomontanus,
    HouseSystem::Campanus,
    HouseSystem::Equal,
    HouseSystem::WholeSign,
    HouseSystem::Alcabitius,
    HouseSystem::Morinus,
    HouseSystem::Topocentric,
];

/// Systems where cusp 1 == ASC and cusp 10 == MC.
const QUADRANT: [HouseSystem; 7] = [
    HouseSystem::Placidus,
    HouseSystem::Koch,
    HouseSystem::Porphyry,
    HouseSystem::Regiomontanus,
    HouseSystem::Campanus,
    HouseSystem::Alcabitius,
    HouseSystem::Topocentric,
];

/// Latitude-dependent systems subject to the polar guard.
const POLAR_GUARDED: [HouseSystem; 6] = [
    HouseSystem::Placidus,
    HouseSystem::Koch,
    HouseSystem::Regiomontanus,
    HouseSystem::Campanus,
    HouseSystem::Alcabitius,
    HouseSystem::Topocentric,
];

const ARMCS: [f64; 9] = [0.0, 15.0, 45.3, 90.0, 123.4, 200.0, 270.0, 289.9, 359.9999];

fn houses(armc: f64, lat: f64, sys: HouseSystem) -> HouseCusps {
    compute_houses_from_armc(armc, lat, EPS, sys).expect("valid input")
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    wrap_deg_signed_180(a - b).abs() <= tol
}

// ── Independent sphere geometry (equatorial frame of date) ─────────────────

fn ecl_vec(lon: f64) -> Vec3 {
    Vec3::new(cosd(lon), sind(lon) * cosd(EPS), sind(lon) * sind(EPS))
}
fn eq_vec(ra: f64, dec: f64) -> Vec3 {
    Vec3::new(cosd(dec) * cosd(ra), cosd(dec) * sind(ra), sind(dec))
}
fn zenith(armc: f64, lat: f64) -> Vec3 {
    eq_vec(armc, lat)
}
fn east(armc: f64) -> Vec3 {
    eq_vec(armc + 90.0, 0.0)
}
fn north_point(armc: f64, lat: f64) -> Vec3 {
    Vec3::new(-sind(lat) * cosd(armc), -sind(lat) * sind(armc), cosd(lat))
}
fn ra_dec(lon: f64) -> (f64, f64) {
    let v = ecl_vec(lon);
    (wrap_deg_360(atan2d(v.y, v.x)), asind(v.z))
}
fn semi_diurnal(dec: f64, lat: f64) -> f64 {
    acosd(-tand(lat) * tand(dec))
}

#[test]
fn crate_ready_flag() {
    assert!(crate_ready());
}

// ── Angles ─────────────────────────────────────────────────────────────────

#[test]
fn mc_is_on_upper_meridian() {
    for &armc in &ARMCS {
        let mc = midheaven_deg(armc, EPS);
        let (ra, _) = ra_dec(mc);
        assert!(close(ra, armc, 1e-9), "armc={armc} mc={mc} ra={ra}");
    }
}

#[test]
fn asc_is_on_eastern_horizon_at_all_latitudes() {
    for lat in [
        -89.0,
        -70.0,
        BUENOS_AIRES,
        0.0,
        MADRID,
        REYKJAVIK,
        TROMSO,
        80.0,
        89.9,
        90.0,
    ] {
        for &armc in &ARMCS {
            let asc = ascendant_deg(armc, lat, EPS);
            let p = ecl_vec(asc);
            assert!(
                p.dot(zenith(armc, lat)).abs() < 1e-9,
                "lat={lat} armc={armc}"
            );
            assert!(
                p.dot(east(armc)) >= -1e-12,
                "western ASC lat={lat} armc={armc}"
            );
        }
    }
}

#[test]
fn vertex_is_western_on_prime_vertical() {
    for lat in [BUENOS_AIRES, 10.0, MADRID, REYKJAVIK, TROMSO] {
        for &armc in &ARMCS {
            let vx = vertex_deg(armc, lat, EPS);
            let p = ecl_vec(vx);
            assert!(
                p.dot(north_point(armc, lat)).abs() < 1e-9,
                "lat={lat} armc={armc}"
            );
            assert!(
                p.dot(east(armc)) <= 1e-12,
                "eastern vertex lat={lat} armc={armc}"
            );
        }
    }
}

#[test]
fn equatorial_ascendant_is_ascendant_at_equator() {
    for &armc in &ARMCS {
        let ea = equatorial_ascendant_deg(armc, EPS);
        assert!((0.0..360.0).contains(&ea));
        // Geometric definition: ecliptic point on the eastern horizon of latitude 0°,
        // i.e. on the hour circle of the equator's east point (RA = ARMC + 90°).
        let p = ecl_vec(ea);
        assert!(p.dot(zenith(armc, 0.0)).abs() < 1e-9, "armc={armc}");
        assert!(p.dot(east(armc)) > 0.0, "armc={armc}");
        let (ra, _) = ra_dec(ea);
        assert!(close(ra, armc + 90.0, 1e-9), "armc={armc}");
        assert!(
            close(ea, ascendant_deg(armc, 0.0, EPS), 1e-9),
            "armc={armc}"
        );
        // It is NOT the Morinus (orthogonal) projection away from the cardinal points.
        let a = wrap_deg_360(armc + 90.0);
        if (a - 90.0 * (a / 90.0).round()).abs() > 1.0 {
            assert!(!close(
                ea,
                equator_point_to_ecliptic(armc + 90.0, EPS),
                1e-3
            ));
        }
    }
    // Cardinal boundary: ARMC = 270° gives exactly 0° (not 359.9999999999998°).
    assert_eq!(equatorial_ascendant_deg(270.0, EPS), 0.0);
}

#[test]
fn armc_and_reported_angles_match() {
    let h = houses(-30.0, MADRID, HouseSystem::Placidus);
    assert!((h.armc - 330.0).abs() < 1e-12);
    assert!(close(h.mc, midheaven_deg(330.0, EPS), 0.0));
    assert!(close(h.asc, ascendant_deg(330.0, MADRID, EPS), 0.0));
}

// ── Structural properties ──────────────────────────────────────────────────

#[test]
fn opposite_cusps_are_symmetric_for_all_systems() {
    for sys in ALL {
        for lat in [BUENOS_AIRES, MADRID, REYKJAVIK, TROMSO, -75.0] {
            for &armc in &ARMCS {
                let h = houses(armc, lat, sys);
                for i in 0..6 {
                    let expect = wrap_deg_360(h.cusps[i] + 180.0);
                    assert!(
                        close(h.cusps[i + 6], expect, 1e-9),
                        "{sys:?} lat={lat} armc={armc} i={i}"
                    );
                }
            }
        }
    }
}

#[test]
fn quadrant_systems_anchor_asc_and_mc() {
    for sys in QUADRANT {
        for lat in [BUENOS_AIRES, MADRID, REYKJAVIK, TROMSO] {
            for &armc in &ARMCS {
                let h = houses(armc, lat, sys);
                assert!(close(h.cusps[0], h.asc, 1e-12), "{sys:?} cusp1");
                assert!(close(h.cusps[9], h.mc, 1e-12), "{sys:?} cusp10");
            }
        }
    }
}

#[test]
fn cusps_are_in_range_and_ordered_outside_polar_circle() {
    for sys in ALL {
        for lat in [BUENOS_AIRES, 0.0, MADRID, REYKJAVIK] {
            for &armc in &ARMCS {
                let h = houses(armc, lat, sys);
                assert!(!h.polar_fallback, "{sys:?} lat={lat}");
                for i in 0..12 {
                    assert!((0.0..360.0).contains(&h.cusps[i]));
                    let step = wrap_deg_360(h.cusps[(i + 1) % 12] - h.cusps[i]);
                    assert!(
                        step > 0.0 && step < 180.0,
                        "{sys:?} lat={lat} armc={armc} i={i}"
                    );
                }
            }
        }
    }
}

#[test]
fn equator_semi_arc_systems_coincide() {
    // At φ = 0 all semi-arc / projection-from-horizon systems reduce to hour-circle projection
    // of RA = ARMC + 30k.
    for &armc in &ARMCS {
        let base = houses(armc, 0.0, HouseSystem::Regiomontanus);
        for sys in [
            HouseSystem::Placidus,
            HouseSystem::Koch,
            HouseSystem::Campanus,
            HouseSystem::Alcabitius,
            HouseSystem::Topocentric,
        ] {
            let h = houses(armc, 0.0, sys);
            for i in 0..12 {
                assert!(
                    close(h.cusps[i], base.cusps[i], 1e-9),
                    "{sys:?} armc={armc} i={i}"
                );
            }
        }
        for (i, c) in base.cusps.iter().enumerate() {
            let ra = armc + 90.0 + 30.0 * i as f64;
            assert!(close(*c, ra_to_ecliptic(ra, EPS), 1e-9));
        }
    }
}

// ── Geometric definition of each system ───────────────────────────────────

#[test]
fn placidus_trisects_semi_arcs() {
    for lat in [BUENOS_AIRES, MADRID, REYKJAVIK, 66.0] {
        for &armc in &ARMCS {
            let h = houses(armc, lat, HouseSystem::Placidus);
            assert!(!h.polar_fallback);
            // Houses 11, 12: hour angle = -(k/3)·SDA.
            for (idx, k) in [(10usize, 1.0), (11, 2.0)] {
                let (ra, dec) = ra_dec(h.cusps[idx]);
                let ha = wrap_deg_signed_180(armc - ra);
                let want = -k / 3.0 * semi_diurnal(dec, lat);
                assert!((ha - want).abs() < 1e-9, "lat={lat} armc={armc} idx={idx}");
            }
            // Houses 3, 2: distance from lower meridian = (k/3)·SNA.
            for (idx, k) in [(2usize, 1.0), (1, 2.0)] {
                let (ra, dec) = ra_dec(h.cusps[idx]);
                let from_ic = wrap_deg_signed_180(armc + 180.0 - ra);
                let want = k / 3.0 * (180.0 - semi_diurnal(dec, lat));
                assert!(
                    (from_ic - want).abs() < 1e-9,
                    "lat={lat} armc={armc} idx={idx}"
                );
            }
        }
    }
}

#[test]
fn koch_cusps_rise_at_trisected_times_of_mc_degree() {
    for lat in [BUENOS_AIRES, MADRID, REYKJAVIK] {
        for &armc in &ARMCS {
            let h = houses(armc, lat, HouseSystem::Koch);
            let (_, dec_mc) = ra_dec(h.mc);
            let d = semi_diurnal(dec_mc, lat);
            for (idx, k) in [(10usize, -2.0), (11, -1.0), (1, 1.0), (2, 2.0)] {
                let t = armc + k * d / 3.0;
                let p = ecl_vec(h.cusps[idx]);
                assert!(
                    p.dot(zenith(t, lat)).abs() < 1e-9,
                    "lat={lat} armc={armc} idx={idx}"
                );
                assert!(p.dot(east(t)) > 0.0);
            }
        }
    }
}

#[test]
fn regiomontanus_cusps_lie_on_circles_through_equator_divisions() {
    for lat in [BUENOS_AIRES, MADRID, REYKJAVIK] {
        for &armc in &ARMCS {
            let h = houses(armc, lat, HouseSystem::Regiomontanus);
            let n = north_point(armc, lat);
            for (idx, hdeg) in [(10usize, 30.0), (11, 60.0), (1, 120.0), (2, 150.0)] {
                let normal = n.cross(eq_vec(armc + hdeg, 0.0));
                let p = ecl_vec(h.cusps[idx]);
                assert!(
                    p.dot(normal).abs() < 1e-9,
                    "lat={lat} armc={armc} idx={idx}"
                );
            }
        }
    }
}

#[test]
fn campanus_cusps_lie_on_circles_through_prime_vertical_divisions() {
    for lat in [BUENOS_AIRES, MADRID, REYKJAVIK] {
        for &armc in &ARMCS {
            let h = houses(armc, lat, HouseSystem::Campanus);
            let (z, e, n) = (zenith(armc, lat), east(armc), north_point(armc, lat));
            for (idx, a) in [(10usize, 30.0), (11, 60.0), (1, 120.0), (2, 150.0)] {
                let pv = z * cosd(a) + e * sind(a);
                let normal = n.cross(pv);
                let p = ecl_vec(h.cusps[idx]);
                assert!(
                    p.dot(normal).abs() < 1e-9,
                    "lat={lat} armc={armc} idx={idx}"
                );
            }
        }
    }
}

#[test]
fn alcabitius_trisects_asc_semi_arcs_in_ra() {
    for lat in [BUENOS_AIRES, MADRID, REYKJAVIK] {
        for &armc in &ARMCS {
            let h = houses(armc, lat, HouseSystem::Alcabitius);
            let (_, dec_asc) = ra_dec(h.asc);
            let sda = semi_diurnal(dec_asc, lat);
            let sna = 180.0 - sda;
            for (idx, ra) in [
                (10usize, armc + sda / 3.0),
                (11, armc + 2.0 * sda / 3.0),
                (1, armc + sda + sna / 3.0),
                (2, armc + sda + 2.0 * sna / 3.0),
            ] {
                let (got, _) = ra_dec(h.cusps[idx]);
                assert!(close(got, ra, 1e-9), "lat={lat} armc={armc} idx={idx}");
            }
        }
    }
}

#[test]
fn topocentric_uses_polich_page_poles_and_tracks_placidus() {
    for lat in [BUENOS_AIRES, MADRID] {
        for &armc in &ARMCS {
            let t = houses(armc, lat, HouseSystem::Topocentric);
            let p = houses(armc, lat, HouseSystem::Placidus);
            // Cusp 11 lies on the horizon of pole height atan(tan φ / 3) whose east point is ARMC+30.
            let pole = atand_ratio(tand(lat) / 3.0);
            let v = ecl_vec(t.cusps[10]);
            assert!(v.dot(zenith(armc + 30.0 - 90.0, pole)).abs() < 1e-9);
            // Polich–Page was designed as a close approximation of Placidus.
            for i in 0..12 {
                assert!(
                    close(t.cusps[i], p.cusps[i], 1.0),
                    "lat={lat} armc={armc} i={i}"
                );
            }
        }
    }
}

fn atand_ratio(x: f64) -> f64 {
    x.atan().to_degrees()
}

#[test]
fn porphyry_trisects_ecliptic_quadrants() {
    let h = houses(123.4, MADRID, HouseSystem::Porphyry);
    let q = wrap_deg_360(h.asc - h.mc) / 3.0;
    assert!(close(h.cusps[10], h.mc + q, 1e-12));
    assert!(close(h.cusps[11], h.mc + 2.0 * q, 1e-12));
    let r = wrap_deg_360(h.mc + 180.0 - h.asc) / 3.0;
    assert!(close(h.cusps[1], h.asc + r, 1e-12));
    assert!(close(h.cusps[2], h.asc + 2.0 * r, 1e-12));
}

#[test]
fn equal_and_whole_sign() {
    for &armc in &ARMCS {
        let e = houses(armc, MADRID, HouseSystem::Equal);
        let w = houses(armc, MADRID, HouseSystem::WholeSign);
        for i in 0..12 {
            assert!(close(e.cusps[i], e.asc + 30.0 * i as f64, 1e-12));
            assert_eq!(w.cusps[i] % 30.0, 0.0);
            assert!(close(e.cusp_speeds[i], e.asc_speed, 1e-6));
            assert_eq!(w.cusp_speeds[i], 0.0);
        }
        // Sign containing the ASC, with round-off at a sign boundary resolved upwards.
        let sign_start = wrap_deg_360(((w.asc + 1e-12) / 30.0).floor() * 30.0);
        assert_eq!(w.cusps[0], sign_start, "armc={armc} asc={}", w.asc);
    }
}

#[test]
fn whole_sign_cardinal_boundary_is_clean() {
    // ARMC = 270°: ASC is exactly 0° Aries at any latitude outside the polar singularity;
    // the round-off value 359.9999999999998° must not shift all 12 houses by 30°.
    for lat in [BUENOS_AIRES, 0.0, MADRID, REYKJAVIK] {
        let w = houses(270.0, lat, HouseSystem::WholeSign);
        assert_eq!(w.asc, 0.0, "lat={lat}");
        for (i, &c) in w.cusps.iter().enumerate() {
            assert_eq!(c, 30.0 * i as f64, "lat={lat} i={i}");
        }
        // ARMC = 90°: ASC = 180° (Libra) up to round-off; houses start at Libra.
        let w = houses(90.0, lat, HouseSystem::WholeSign);
        assert!(close(w.asc, 180.0, 1e-12), "lat={lat}");
        assert_eq!(w.cusps[0], 180.0, "lat={lat} asc={}", w.asc);
    }
    // Genuine interior points still use the containing sign.
    assert_eq!(whole_sign_start(29.999_999), 0.0);
    assert_eq!(whole_sign_start(30.0 - 1e-13), 30.0);
    assert_eq!(whole_sign_start(360.0 - 1e-13), 0.0);
    assert_eq!(whole_sign_start(0.0), 0.0);
    assert_eq!(whole_sign_start(359.5), 330.0);
}

#[test]
fn morinus_projects_equator_orthogonally() {
    for &armc in &ARMCS {
        let h = houses(armc, REYKJAVIK, HouseSystem::Morinus);
        assert!(close(
            h.cusps[0],
            equator_point_to_ecliptic(armc + 90.0, EPS),
            1e-12
        ));
        for (i, &c) in h.cusps.iter().enumerate() {
            // Ecliptic point whose great circle through the ecliptic poles meets the equator at
            // RA = ARMC + 90 + 30i: the ecliptic-pole meridian plane contains the equator point.
            let q = eq_vec(armc + 90.0 + 30.0 * i as f64, 0.0);
            let k = Vec3::new(0.0, -sind(EPS), cosd(EPS));
            let normal = k.cross(q);
            assert!(ecl_vec(c).dot(normal).abs() < 1e-9);
            assert!(ecl_vec(c).dot(q) > 0.0);
        }
        // Morinus is latitude independent.
        let other = houses(armc, BUENOS_AIRES, HouseSystem::Morinus);
        assert_eq!(h.cusps, other.cusps);
    }
}

// ── Polar guard ────────────────────────────────────────────────────────────

#[test]
fn polar_fallback_inside_arctic_circle() {
    for lat in [TROMSO, -TROMSO, 80.0, 89.5, 90.0, -90.0] {
        for &armc in &ARMCS {
            let porph = houses(armc, lat, HouseSystem::Porphyry);
            for sys in POLAR_GUARDED {
                let h = houses(armc, lat, sys);
                assert!(h.polar_fallback, "{sys:?} lat={lat}");
                for i in 0..12 {
                    assert!(h.cusps[i].is_finite() && h.cusp_speeds[i].is_finite());
                    assert!(
                        close(h.cusps[i], porph.cusps[i], 1e-12),
                        "{sys:?} lat={lat} i={i}"
                    );
                }
            }
            for sys in [
                HouseSystem::Porphyry,
                HouseSystem::Equal,
                HouseSystem::WholeSign,
                HouseSystem::Morinus,
            ] {
                assert!(!houses(armc, lat, sys).polar_fallback);
            }
        }
    }
}

#[test]
fn no_fallback_below_polar_circle() {
    for sys in ALL {
        for lat in [REYKJAVIK, -REYKJAVIK, 66.0, MADRID, BUENOS_AIRES] {
            for &armc in &ARMCS {
                assert!(!houses(armc, lat, sys).polar_fallback, "{sys:?} lat={lat}");
            }
        }
    }
}

// ── Speeds ─────────────────────────────────────────────────────────────────

#[test]
fn mc_speed_matches_analytic_derivative() {
    for &armc in &ARMCS {
        let h = houses(armc, MADRID, HouseSystem::Placidus);
        let (s, c) = (sind(armc), cosd(armc));
        let dmc = cosd(EPS) / (c * c * cosd(EPS).powi(2) + s * s);
        assert!(
            (h.mc_speed - dmc * DEFAULT_ARMC_RATE_DEG_PER_DAY).abs() < 1e-4,
            "armc={armc}"
        );
        assert_eq!(h.armc_speed, DEFAULT_ARMC_RATE_DEG_PER_DAY);
    }
}

#[test]
fn speeds_are_positive_and_wrap_safe() {
    for sys in ALL {
        for lat in [BUENOS_AIRES, MADRID, REYKJAVIK] {
            // ARMC straddling 0° Aries.
            for armc in [359.9995, 0.0, 0.0005] {
                let h = houses(armc, lat, sys);
                assert!(h.mc_speed > 0.0 && h.mc_speed < 1000.0);
                assert!(h.asc_speed > 0.0 && h.asc_speed < 5000.0);
                for s in h.cusp_speeds {
                    assert!(s.is_finite() && (0.0..5000.0).contains(&s), "{sys:?} {s}");
                }
            }
        }
    }
}

/// Independent numerical derivative of the ASC (wrap-safe), deg/day.
fn asc_fd_speed(armc: f64, lat: f64) -> f64 {
    let h = 1e-5;
    let d =
        wrap_deg_signed_180(ascendant_deg(armc + h, lat, EPS) - ascendant_deg(armc - h, lat, EPS));
    d / (2.0 * h) * DEFAULT_ARMC_RATE_DEG_PER_DAY
}

#[test]
fn asc_speed_matches_numerical_derivative() {
    for lat in [BUENOS_AIRES, 0.0, MADRID, REYKJAVIK, -60.0] {
        for &armc in &ARMCS {
            let h = houses(armc, lat, HouseSystem::Placidus);
            let fd = asc_fd_speed(armc, lat);
            assert!(
                (h.asc_speed - fd).abs() < 1e-4 * fd.abs().max(1.0),
                "lat={lat} armc={armc}: {} vs {fd}",
                h.asc_speed
            );
        }
    }
}

#[test]
fn asc_speed_has_no_spike_across_polar_inversion() {
    // Inside the polar circle the eastern ASC switches intersection (constant 180° offset);
    // the speed must follow the analytic branch derivative, never ±180°/dt (≈ −32 M°/day).
    for lat in [TROMSO, 80.0, -75.0, 89.9] {
        let mut armc = 0.0;
        while armc < 360.0 {
            for sys in [
                HouseSystem::Placidus,
                HouseSystem::Equal,
                HouseSystem::Porphyry,
                HouseSystem::WholeSign,
            ] {
                let h = houses(armc, lat, sys);
                assert!(
                    h.asc_speed.is_finite() && h.asc_speed.abs() < 1e5,
                    "{sys:?} lat={lat} armc={armc}: {}",
                    h.asc_speed
                );
                for s in h.cusp_speeds {
                    assert!(
                        s.is_finite() && s.abs() < 1e5,
                        "{sys:?} lat={lat} armc={armc}: {s}"
                    );
                }
            }
            armc += 0.137;
        }
        // Exactly at an inversion (east component = 0) the branch derivative is 0, finite.
        let s_th = -cosd(EPS) * cosd(lat) / (sind(lat) * sind(EPS));
        if s_th.abs() <= 1.0 {
            let armc = wrap_deg_360(asind(s_th));
            let h = houses(armc, lat, HouseSystem::Equal);
            assert!(
                h.asc_speed.abs() < 1.0,
                "lat={lat} armc={armc}: {}",
                h.asc_speed
            );
            assert!(h.cusp_speeds.iter().all(|&s| s == h.asc_speed));
        }
    }
}

#[test]
fn porphyry_speeds_are_analytic_trisections() {
    for lat in [MADRID, TROMSO] {
        let h = houses(123.4, lat, HouseSystem::Porphyry);
        let q = (h.asc_speed - h.mc_speed) / 3.0;
        assert!((h.cusp_speeds[10] - (h.mc_speed + q)).abs() < 1e-9);
        assert!((h.cusp_speeds[11] - (h.mc_speed + 2.0 * q)).abs() < 1e-9);
        assert!((h.cusp_speeds[1] - (h.asc_speed - q)).abs() < 1e-9);
        for i in 0..6 {
            assert_eq!(h.cusp_speeds[i], h.cusp_speeds[i + 6]);
        }
        // Agrees with a finite difference away from branch flips.
        let p = houses(123.4 + 1e-5, lat, HouseSystem::Porphyry);
        let m = houses(123.4 - 1e-5, lat, HouseSystem::Porphyry);
        for i in 0..12 {
            let fd =
                wrap_deg_signed_180(p.cusps[i] - m.cusps[i]) / 2e-5 * DEFAULT_ARMC_RATE_DEG_PER_DAY;
            assert!(
                (h.cusp_speeds[i] - fd).abs() < 1e-3 * fd.abs().max(1.0),
                "lat={lat} i={i}"
            );
        }
    }
}

#[test]
fn polar_circle_singularity_is_deterministic() {
    let lat = 90.0 - EPS;
    for (lat, armc, want) in [(lat, 270.0, 0.0), (-lat, 90.0, 180.0)] {
        assert_eq!(ascendant_deg(armc, lat, EPS), want, "lat={lat}");
        for sys in ALL {
            let h = houses(armc, lat, sys);
            assert_eq!(h.asc, want, "{sys:?} lat={lat}");
            assert!(h.polar_fallback, "{sys:?} lat={lat}");
            assert!(h.asc_speed.is_finite());
            assert!((h.asc_speed - 0.5 * cosd(EPS) * DEFAULT_ARMC_RATE_DEG_PER_DAY).abs() < 1e-9);
            for i in 0..12 {
                assert!(
                    h.cusps[i].is_finite() && h.cusp_speeds[i].is_finite(),
                    "{sys:?} i={i}"
                );
            }
        }
        // The returned point is the horizon east point, which lies on the ecliptic there.
        let p = ecl_vec(want);
        assert!(p.dot(zenith(armc, lat)).abs() < 1e-9);
        assert!(p.dot(east(armc)) > 0.999_999);
    }
}

#[test]
fn custom_rate_scales_speeds() {
    let a =
        compute_houses_from_armc_with_rate(77.0, MADRID, EPS, HouseSystem::Koch, 360.0).unwrap();
    let b =
        compute_houses_from_armc_with_rate(77.0, MADRID, EPS, HouseSystem::Koch, 180.0).unwrap();
    assert!((a.asc_speed - 2.0 * b.asc_speed).abs() < 1e-9);
    assert_eq!(b.armc_speed, 180.0);
    for i in 0..12 {
        assert!((a.cusp_speeds[i] - 2.0 * b.cusp_speeds[i]).abs() < 1e-9);
    }
}

// ── API / validation ───────────────────────────────────────────────────────

#[test]
fn compute_houses_uses_gast_plus_east_longitude() {
    let lon = -3.7; // Madrid
    let gast = 100.0;
    let a = compute_houses(gast, MADRID, lon, EPS, HouseSystem::Placidus).unwrap();
    let b = compute_houses_from_armc(gast + lon, MADRID, EPS, HouseSystem::Placidus).unwrap();
    assert_eq!(a, b);
    assert!((a.armc - 96.3).abs() < 1e-12);
}

#[test]
fn invalid_inputs_are_rejected() {
    let p = HouseSystem::Placidus;
    assert!(compute_houses_from_armc(f64::NAN, 0.0, EPS, p).is_err());
    assert!(compute_houses_from_armc(0.0, 90.1, EPS, p).is_err());
    assert!(compute_houses_from_armc(0.0, f64::INFINITY, EPS, p).is_err());
    assert!(compute_houses_from_armc(0.0, 0.0, -1.0, p).is_err());
    assert!(compute_houses_from_armc(0.0, 0.0, 90.0, p).is_err());
    assert!(compute_houses_from_armc_with_rate(0.0, 0.0, EPS, p, f64::NAN).is_err());
    assert!(compute_houses(0.0, 0.0, 400.0, EPS, p).is_err());
    assert!(compute_houses(f64::NAN, 0.0, 0.0, EPS, p).is_err());
}

#[test]
fn degree_trig_is_exact_at_cardinal_angles() {
    for (x, s, c) in [
        (0.0, 0.0, 1.0),
        (90.0, 1.0, 0.0),
        (180.0, 0.0, -1.0),
        (270.0, -1.0, 0.0),
        (360.0, 0.0, 1.0),
        (-90.0, -1.0, 0.0),
        (720.0, 0.0, 1.0),
    ] {
        let (ss, cc) = sincosd(x);
        assert_eq!((ss, cc), (s, c), "{x}");
        assert!(ss.is_sign_positive() || ss != 0.0, "-0.0 at {x}");
    }
}

#[test]
fn whole_sign_cardinal_boundary_armc_270_inside_polar_band() {
    // ARMC = 270°, φ = 66.5°, ε = 23.4367°: the ASC is exactly 0° Aries. `sin 360°` round-off
    // used to give 359.99999999999494° and shift all twelve Whole Sign houses by 30°.
    let h = compute_houses_from_armc(270.0, 66.5, EPS, HouseSystem::WholeSign).unwrap();
    assert_eq!(h.asc, 0.0, "ASC {}", h.asc);
    for (i, c) in h.cusps.iter().enumerate() {
        assert_eq!(*c, 30.0 * i as f64, "cusp {}", i + 1);
    }
    let e = compute_houses_from_armc(270.0, 66.5, EPS, HouseSystem::Equal).unwrap();
    assert_eq!(e.cusps[0], 0.0);
}

#[test]
fn ascendant_rate_free_of_cancellation_near_polar_circle() {
    // φ + ε = 90° (tan φ · tan ε ≈ 1), ARMC 1e-7° past 270°. Reference from 80-digit
    // decimal evaluation of the same closed form on the exact f64 inputs: 51.637315735108…
    let r = ascendant_rate(270.000_000_1, 66.563_3, EPS);
    assert!((r - 51.637_315_735_108_3).abs() < 1e-6 * 51.64, "{r}");
    // Farther from the singularity (reference 0.458750536778632…).
    let r = ascendant_rate(270.001, 66.563_3, EPS);
    assert!((r - 0.458_750_536_778_632).abs() < 1e-9, "{r}");
    // And consistent with a centered difference of the ascendant itself.
    let (t, h) = (270.000_000_1, 1e-11);
    let fd = wrap_deg_signed_180(
        ascendant_deg(t + h, 66.563_3, EPS) - ascendant_deg(t - h, 66.563_3, EPS),
    ) / (2.0 * h);
    assert!((fd - 51.637_315_735).abs() < 0.05, "{fd}");
}
