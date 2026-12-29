//! Hito 9: massive offline validation against NASA JPL Horizons
//! (`tests/fixtures/nasa_horizons_validation.json`, genuine public-domain JPL data fetched with
//! `malik-eph-packer fetch-validation`; no network needed here).
//!
//! The fixture holds, for 346 epochs from −3000 to +3000 (280 for the minor bodies, 1600-2500),
//! barycentric DE441 vectors and apparent geocentric places (RA/Dec and ecliptic longitude /
//! latitude of date) of the Sun, Moon, Mercury, Venus, **Mars, Jupiter, Saturn, Uranus,
//! Neptune, Pluto**, Chiron, Ceres, Pallas, Juno and Vesta: 5206 vectors, 4860 places.
//!
//! 1. A `.meph` pack is rebuilt from the JPL vectors alone (IAS15 local windows) and must
//!    reproduce every vector.
//! 2. That pack goes through the full `malik-eph-astrometry` reduction (light-time, solar
//!    deflection, Lorentz aberration, frame of date). Horizons expresses places of date with the
//!    IAU 1976/1980 precession-nutation (+ EOP corrections when available) while `malik-eph`
//!    uses IAU 2006 / Vondrák 2011 + IAU 2000B + frame bias: the two frames differ by a rigid
//!    rotation common to every body (0.05″ in 1962-2027, 0.3″/century outside, ~10″ at −3000).
//!    That rotation is fitted per epoch (3 unknowns, ≥ 20 equations) and every body must agree
//!    with Horizons to < 0.02″ (measured ≤ 0.0004″, the rounding of Horizons' output).
//! 3. The fitted rotation itself must stay within the known model-difference envelope.

use std::path::PathBuf;

use malik_eph_core::{Body, CoordFrame, QualityFlag};
use malik_eph_format::{Encoding, MephReader};
use malik_eph_packer::constants::EMRAT;
use malik_eph_packer::reference::{local_window_segments, verify_pack, OUTER_PLANETS};
use malik_eph_packer::validation::{
    compare_apparent, frame_fits, is_minor, validation_epochs, FrameFit, ValidationFixture,
    APPARENT_BODIES, DE440S_GRID,
};
use malik_eph_packer::write_meph;

/// Required agreement with NASA JPL Horizons (arcsec).
const MAX_ARCSEC: f64 = 0.02;

fn fixture() -> ValidationFixture {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/nasa_horizons_validation.json");
    ValidationFixture::load(&path).expect("fixture")
}

fn window_pack(fx: &ValidationFixture) -> Vec<u8> {
    let segs = local_window_segments(&fx.as_reference_fixture()).expect("windows");
    write_meph(&segs, EMRAT, Encoding::Float64).expect("pack")
}

fn centuries(jd: f64) -> f64 {
    (jd - 2_451_545.0) / 36_525.0
}

#[test]
fn fixture_covers_every_body_and_era() {
    let fx = fixture();
    let plan = validation_epochs();
    assert_eq!(plan.len(), 346);
    assert_eq!(fx.apparent_count(), 4860);
    assert_eq!(fx.vector_count(), 5206);
    for body in APPARENT_BODIES.into_iter().chain([Body::Earth]) {
        let rec = fx
            .record(body)
            .unwrap_or_else(|| panic!("{body:?} missing"));
        let n = if is_minor(body) { 280 } else { 346 };
        assert_eq!(rec.vectors.len(), n, "{body:?} vectors");
        if body != Body::Earth {
            assert_eq!(rec.apparent.len(), n, "{body:?} apparent");
        }
        let (lo, hi) = rec
            .apparent
            .iter()
            .chain(&rec.vectors)
            .fold((f64::MAX, f64::MIN), |(a, b), r| (a.min(r[0]), b.max(r[0])));
        if is_minor(body) {
            assert!(lo < 2_306_000.0 && hi > 2_634_000.0, "{body:?} 1600..2500");
        } else {
            // −3000 .. +3000.
            assert!(
                lo < 626_000.0 && hi > 2_816_000.0,
                "{body:?} span {lo}..{hi}"
            );
        }
    }
    // Mars .. Pluto in every era, with 220 epochs inside the de440s.bsp span.
    for body in OUTER_PLANETS {
        let rec = fx.record(body).unwrap();
        let modern = rec
            .apparent
            .iter()
            .filter(|r| (DE440S_GRID.0..=DE440S_GRID.1).contains(&r[0]))
            .count();
        assert_eq!(modern, 220, "{body:?}");
        assert!(rec.apparent.iter().filter(|r| r[0] < 2_305_447.5).count() >= 46);
        assert!(rec.apparent.iter().filter(|r| r[0] > 2_634_166.5).count() >= 20);
    }
}

#[test]
fn window_pack_reproduces_every_jpl_vector() {
    let fx = fixture();
    let bytes = window_pack(&fx);
    let pack = MephReader::new(&bytes).unwrap();
    let rows = verify_pack(&pack, &fx.as_reference_fixture());
    assert_eq!(rows.len(), fx.vector_count(), "every vector covered");
    let mut outer = 0;
    for r in &rows {
        assert_eq!(r.quality, QualityFlag::Observational);
        // ≈ 1.5 m, the floor set by f64 Julian-Date node times.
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
        outer += usize::from(OUTER_PLANETS.contains(&r.body));
    }
    assert_eq!(outer, 6 * 346);
}

fn max_residual(fits: &[FrameFit], body: Body) -> (usize, f64) {
    let res: Vec<f64> = fits
        .iter()
        .flat_map(|f| f.residuals.iter().filter(|r| r.0 == body).map(|r| r.1))
        .collect();
    (res.len(), res.iter().copied().fold(0.0, f64::max))
}

#[test]
fn apparent_places_match_horizons_to_20_milliarcsec() {
    let fx = fixture();
    let bytes = window_pack(&fx);
    let pack = MephReader::new(&bytes).unwrap();
    let fits = frame_fits(&pack, &fx, &APPARENT_BODIES, 10, |_| true);
    // Every epoch, both frames (equatorial and tropical ecliptic of date).
    assert_eq!(fits.len(), 2 * 346);
    for frame in [
        CoordFrame::EquatorialOfDate,
        CoordFrame::EclipticTropicalOfDate,
    ] {
        let n: usize = fits
            .iter()
            .filter(|f| f.frame == frame)
            .map(|f| f.residuals.len())
            .sum();
        assert_eq!(n, fx.apparent_count(), "{frame:?}: every place checked");
    }
    let mut total = 0;
    for body in APPARENT_BODIES {
        let (n, max) = max_residual(&fits, body);
        println!("{body:?}: {n} places (RA/Dec + λ/β of date), max residual {max:.5}\"");
        assert!(n >= 2 * 280, "{body:?}");
        assert!(max < MAX_ARCSEC, "{body:?}: {max}\"");
        // Measured ≤ 0.0004″ (Horizons prints 1e-7° ≈ 0.36 mas): regression guard.
        assert!(max < 0.002, "{body:?}: {max}\" regressed");
        total += n;
    }
    assert_eq!(total, 2 * 4860);

    // Light-time corrected distances (frame independent).
    let checks = compare_apparent(&pack, &fx, &APPARENT_BODIES, |_, _| true);
    assert_eq!(checks.len(), 4860);
    for c in &checks {
        assert!(
            c.distance_rel < 1e-8,
            "{:?} {} Δr/r = {:e}",
            c.body,
            c.jd_tt,
            c.distance_rel
        );
        // The absolute error of date equals the common frame rotation (body independent).
        let rot = fits
            .iter()
            .find(|f| f.jd_tt == c.jd_tt && f.frame == CoordFrame::EquatorialOfDate)
            .unwrap()
            .rotation_arcsec;
        assert!(
            c.equatorial_arcsec <= rot + MAX_ARCSEC,
            "{:?} {}",
            c.body,
            c.jd_tt
        );
    }
}

#[test]
fn frame_rotation_is_the_precession_nutation_model_difference() {
    let fx = fixture();
    let bytes = window_pack(&fx);
    let pack = MephReader::new(&bytes).unwrap();
    let fits = frame_fits(&pack, &fx, &APPARENT_BODIES, 10, |_| true);
    for f in &fits {
        let t = centuries(f.jd_tt);
        // IAU 1976 precession-rate error ≈ 0.3″/cy (plus nutation / bias offsets).
        assert!(
            f.rotation_arcsec < 0.1 + 0.4 * t.abs(),
            "{} {:?}: {}",
            f.jd_tt,
            f.frame,
            f.rotation_arcsec
        );
        // 1962-2027: Horizons applies IERS EOP pole corrections, only the equinox / bias
        // convention (≈ 0.05″) remains.
        if (2_437_665.5..2_461_771.5).contains(&f.jd_tt) {
            assert!(
                f.rotation_arcsec < 0.08,
                "{}: {}",
                f.jd_tt,
                f.rotation_arcsec
            );
        }
    }
}
