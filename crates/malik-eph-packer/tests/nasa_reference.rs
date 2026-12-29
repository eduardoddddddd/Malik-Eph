//! Verification of the packer against NASA JPL Horizons
//! (`tests/fixtures/nasa_horizons_reference.json`, genuine public-domain JPL vectors).
//!
//! 1. IAS15 + Sun/planets + solar 1PN propagation of Chiron, Ceres, Pallas, Juno and Vesta from
//!    their J2000 Horizons states reproduces the *independent* Horizons states of 1976 and 2026.
//! 2. The self-contained mini-pack is deterministic, carries the right quality flags and
//!    reproduces every fixture vector (Earth and Moon rebuilt from EMB + geocentric Moon).
//! 3. End to end: the mini-pack fed to `malik-eph-astrometry` gives Horizons' apparent
//!    geocentric distances.

use std::path::PathBuf;

use malik_eph_astrometry::apparent_position;
use malik_eph_core::{Body, CoordFrame, JulianDate, QualityFlag};
use malik_eph_format::MephReader;
use malik_eph_packer::constants::{body_from_name, MINOR_BODIES};
use malik_eph_packer::reference::{
    propagate_minor_arc, MINOR_ANCHOR_JD, MINOR_ARC_END, MINOR_ARC_START,
};
use malik_eph_packer::{build_reference_minipack, verify_pack, Fixture};
use malik_eph_time::{calendar_to_jd, ut1_to_tt, utc_to_tt, CalendarMode};

fn fixture() -> Fixture {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/nasa_horizons_reference.json");
    Fixture::load(&path).expect("fixture")
}

#[test]
fn minor_body_propagation_matches_independent_horizons_states() {
    let fx = fixture();
    let traj = propagate_minor_arc(&fx).unwrap();
    let (lo, hi) = traj.span();
    assert!(lo <= MINOR_ARC_START + 1e-9 && hi >= MINOR_ARC_END - 1e-9);
    let mut checked = 0;
    for body in MINOR_BODIES {
        for jd in fx.epochs() {
            if jd == MINOR_ANCHOR_JD || !(MINOR_ARC_START..=MINOR_ARC_END).contains(&jd) {
                continue;
            }
            let Some(truth) = fx.state(body, jd) else {
                continue;
            };
            let ours = traj.state(body, jd).unwrap();
            let dp = (ours.pos - truth.pos).norm();
            let dist = truth.pos.norm();
            // Angular error seen from the barycenter, arcseconds.
            let arcsec = (dp / dist).to_degrees() * 3600.0;
            println!("{body:?} JD {jd}: |dr| = {dp:.3e} AU ({arcsec:.3}\")");
            // Keplerian (Standish Table 1, ~20' Jupiter/Saturn error without Great Inequality)
            // limits this offline fallback check (~2" for outer Chiron, ~1-2' for main-belt asteroids
            // near Jupiter resonances); with DE441 `.bsp` perturbers the same IAS15 code is sub-arcsec.
            assert!(arcsec < 5.0, "{body:?} at {jd}: {arcsec}\"");
            checked += 1;
        }
    }
    assert_eq!(checked, 10);
}

#[test]
fn minipack_reproduces_fixture_vectors() {
    let fx = fixture();
    let bytes = build_reference_minipack(&fx).unwrap();
    // Deterministic output.
    assert_eq!(bytes, build_reference_minipack(&fx).unwrap());
    let pack = MephReader::new(&bytes).unwrap();

    let rows = verify_pack(&pack, &fx);
    assert_eq!(
        rows.len(),
        fx.barycentric_vectors.len(),
        "every vector covered"
    );
    for r in &rows {
        println!(
            "{:?} JD {}: dr = {:.2e} AU, dv = {:.2e} AU/d ({:?})",
            r.body, r.jd_tdb, r.pos_err_au, r.vel_err_au_d, r.quality
        );
        assert_eq!(r.quality, QualityFlag::Observational);
        // ≈ 1.5 m in position, the floor set by f64 Julian-Date node times.
        assert!(
            r.pos_err_au < 1e-11,
            "{:?} {} pos {:e}",
            r.body,
            r.jd_tdb,
            r.pos_err_au
        );
        assert!(
            r.vel_err_au_d < 1e-10,
            "{:?} {} vel {:e}",
            r.body,
            r.jd_tdb,
            r.vel_err_au_d
        );
    }

    // Quality flags of the continuous minor-body arc between the windows.
    let mid = JulianDate::from_f64(2_455_000.0);
    // The offline fixture predates the inclusion of Pholus.
    let packed = MINOR_BODIES
        .into_iter()
        .filter(|b| fx.state(*b, MINOR_ANCHOR_JD).is_some());
    for body in packed {
        let (_, q) = pack.state(body, mid).unwrap();
        assert_eq!(q, QualityFlag::NumericalIntegration);
    }
    // Local windows around ancient epochs, nothing in between.
    assert!(pack.covers(Body::Moon, JulianDate::from_f64(1_591_463.5 + 1.9)));
    assert!(!pack.covers(Body::Moon, JulianDate::from_f64(1_591_463.5 + 3.0)));
}

/// Parses Horizons `"YYYY-Mon-DD hh:mm[:ss.fff]"` (UT) into a Julian Date.
fn parse_ut(s: &str) -> JulianDate {
    let months = [
        "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
    ];
    let clean = s.trim().trim_start_matches("A.D. ").trim();
    let (date, time) = clean.split_once(' ').unwrap();
    let mut d = date.split('-');
    let y: i32 = d.next().unwrap().parse().unwrap();
    let month = d.next().unwrap();
    let m = months.iter().position(|x| *x == month).unwrap() as u32 + 1;
    let day: u32 = d.next().unwrap().parse().unwrap();
    let mut t = time.split(':');
    let hh: f64 = t.next().unwrap().parse().unwrap();
    let mm: f64 = t.next().unwrap().parse().unwrap();
    let ss: f64 = t.next().map_or(0.0, |x| x.parse().unwrap());
    calendar_to_jd(
        y,
        m,
        day,
        (hh * 3600.0 + mm * 60.0 + ss) / 86_400.0,
        CalendarMode::Auto,
    )
    .unwrap()
}

#[test]
fn minipack_feeds_astrometry_with_horizons_distances() {
    let fx = fixture();
    let bytes = build_reference_minipack(&fx).unwrap();
    let pack = MephReader::new(&bytes).unwrap();
    let mut checked = 0;
    for row in &fx.apparent_geocentric {
        let Some(body) = body_from_name(&row.body) else {
            continue;
        };
        // Horizons observer tables label UT1 before 1962 and UTC from 1962 on.
        let ut = parse_ut(&row.date_ut);
        let jd_tt = if ut.as_f64() < 2_437_665.5 {
            ut1_to_tt(ut)
        } else {
            utc_to_tt(ut)
        };
        let Ok(app) = apparent_position(&pack, body, jd_tt, CoordFrame::EquatorialOfDate) else {
            continue;
        };
        let err = (app.distance_au - row.distance_au).abs();
        println!("{body:?} {}: Δdistance = {err:.2e} AU", row.date_ut);
        // Horizons' distance is the light-time corrected range; modern UTC->TT is exact (< 2e-8 AU),
        // while pre-atomic 1650 UT1->TT carries ~1 s historical ΔT model difference (~2e-7 AU on fast Mercury).
        let tol_au = if ut.as_f64() < 2_437_665.5 {
            5e-7
        } else {
            2e-8
        };
        assert!(err < tol_au, "{body:?} {} Δ={err:e}", row.date_ut);
        checked += 1;
    }
    // Sun, Moon, Mercury, Venus, Chiron, Ceres, Pallas, Juno, Vesta at 5 epochs.
    assert_eq!(checked, 45);
}
