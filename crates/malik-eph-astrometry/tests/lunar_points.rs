//! Lunar nodes and Lilith on genuine NASA JPL lunar state vectors (fixture snapshots).

mod common;

use common::{load_fixture, snapshots, NasaSnapshot};
use malik_eph_astrometry::{apparent_position, EphemerisSource, FrameOfDate};
use malik_eph_core::{
    wrap_deg_signed_180, Body, CoordFrame, EphError, JulianDate, QualityFlag, StateVector,
};

/// Source with no data at all: analytical points must not need it.
struct NoSource;

impl EphemerisSource for NoSource {
    fn state(&self, body: Body, _: JulianDate) -> Result<(StateVector, QualityFlag), EphError> {
        Err(EphError::UnsupportedBody(body))
    }
}

fn modern_snapshots() -> Vec<NasaSnapshot> {
    let fx = load_fixture();
    let mut v: Vec<_> = snapshots(&fx)
        .into_values()
        .filter(|s| s.t0 > 2_440_000.0 && s.t0 < 2_470_000.0)
        .collect();
    v.sort_by(|a, b| a.t0.total_cmp(&b.t0));
    v
}

#[test]
fn true_node_oscillates_around_mean_node() {
    for snap in modern_snapshots() {
        let jd = snap.nominal_tt();
        let ecl = CoordFrame::EclipticTropicalOfDate;
        let mean = apparent_position(&snap, Body::MeanNode, jd, ecl).unwrap();
        let tru = apparent_position(&snap, Body::TrueNode, jd, ecl).unwrap();
        let d = wrap_deg_signed_180(tru.lon_deg - mean.lon_deg);
        println!(
            "{}: mean node {:.4}° ({:+.5}°/d), true node {:.4}° ({:+.5}°/d), diff {d:+.3}°",
            snap.key,
            mean.lon_deg,
            mean.lon_speed_deg_per_day,
            tru.lon_deg,
            tru.lon_speed_deg_per_day
        );
        // Solar perturbation amplitude of the node is ~1.6°.
        assert!(d.abs() < 2.0);
        assert!(mean.lat_deg.abs() < 1e-12 && tru.lat_deg.abs() < 1e-9);
        assert!((mean.lon_speed_deg_per_day + 0.052_95).abs() < 1e-4);
        assert!(tru.lon_speed_deg_per_day > -0.5 && tru.lon_speed_deg_per_day < 0.3);
        assert_eq!(mean.quality, QualityFlag::Analytical);
        assert_eq!(tru.quality, QualityFlag::Observational);
        // Node radius: on the lunar orbit (356 000 .. 407 000 km).
        let km = tru.distance_au * malik_eph_core::AU_METERS / 1000.0;
        assert!((350_000.0..410_000.0).contains(&km), "{km}");
    }
}

#[test]
fn osculating_lilith_stays_near_mean_apogee() {
    for snap in modern_snapshots() {
        let jd = snap.nominal_tt();
        let ecl = CoordFrame::EclipticTropicalOfDate;
        let mean = apparent_position(&snap, Body::MeanLilith, jd, ecl).unwrap();
        let osc = apparent_position(&snap, Body::OsculatingLilith, jd, ecl).unwrap();
        let d = wrap_deg_signed_180(osc.lon_deg - mean.lon_deg);
        println!(
            "{}: mean Lilith {:.4}° ({:+.5}°/d), osculating {:.4}° lat {:+.3}° ({:+.4}°/d), diff {d:+.2}°",
            snap.key,
            mean.lon_deg,
            mean.lon_speed_deg_per_day,
            osc.lon_deg,
            osc.lat_deg,
            osc.lon_speed_deg_per_day
        );
        // The osculating apogee swings up to ~±30° around the mean one.
        assert!(d.abs() < 35.0);
        // Apogee lies on the inclined lunar orbit: |β| ≤ i ≈ 5.3°.
        assert!(osc.lat_deg.abs() < 5.4);
        // Ecliptic projection modulates d(omega)/dt by [cos(i), 1/cos(i)] (~±0.00067°/day around 0.11140°/day).
        assert!((mean.lon_speed_deg_per_day - 0.111_40).abs() < 8e-4);
        let km = osc.distance_au * malik_eph_core::AU_METERS / 1000.0;
        assert!((395_000.0..420_000.0).contains(&km), "{km}");
    }
}

#[test]
fn lunar_points_frames_are_consistent() {
    let snap = modern_snapshots().remove(1);
    let jd = snap.nominal_tt();
    for body in [
        Body::MeanNode,
        Body::TrueNode,
        Body::MeanLilith,
        Body::OsculatingLilith,
    ] {
        let ecl = apparent_position(&snap, body, jd, CoordFrame::EclipticTropicalOfDate).unwrap();
        let eq = apparent_position(&snap, body, jd, CoordFrame::EquatorialOfDate).unwrap();
        let icrs = apparent_position(&snap, body, jd, CoordFrame::Icrs).unwrap();
        assert!((ecl.distance_au - eq.distance_au).abs() < 1e-15);
        assert!((ecl.distance_au - icrs.distance_au).abs() < 1e-15);
        // A point on the true ecliptic at λ has declination sin δ = sin ε sin λ.
        if ecl.lat_deg.abs() < 1e-9 {
            let eps = FrameOfDate::new(jd).true_obliquity_rad;
            let dec = (eps.sin() * ecl.lon_deg.to_radians().sin())
                .asin()
                .to_degrees();
            assert!((dec - eq.lat_deg).abs() < 1e-10, "{body:?}");
        }
    }
}

#[test]
fn mean_points_need_no_ephemeris_and_wrap_through_aries() {
    // The mean node crosses 0° Aries around 2006-06 (Ω ≈ 0): scan a few days around it.
    let mut crossed = false;
    for k in 0..40 {
        let jd = JulianDate::new(2_453_880.5 + f64::from(k), 0.0);
        let p = apparent_position(
            &NoSource,
            Body::MeanNode,
            jd,
            CoordFrame::EclipticTropicalOfDate,
        )
        .unwrap();
        assert!((0.0..360.0).contains(&p.lon_deg));
        assert!(
            (p.lon_speed_deg_per_day + 0.053).abs() < 0.01,
            "speed broke at wrap: {}",
            p.lon_speed_deg_per_day
        );
        crossed |= p.lon_deg > 359.0;
    }
    assert!(crossed, "scan did not include the 0° Aries crossing");
    assert!(apparent_position(
        &NoSource,
        Body::TrueNode,
        JulianDate::new(2_451_545.0, 0.0),
        CoordFrame::EclipticTropicalOfDate
    )
    .is_err());
}
