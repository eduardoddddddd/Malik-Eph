//! Validation of the apparent geocentric reduction against NASA JPL Horizons
//! (`tests/fixtures/nasa_horizons_reference.json`, genuine JPL DE barycentric vectors injected
//! through a mock `EphemerisSource`, see `common/mod.rs`).
//!
//! # What Horizons does differently (frame convention, not physics)
//!
//! Horizons reduces with the IAU 1976/1980 precession-nutation model and measures ecliptic
//! coordinates from the "ICRF ecliptic" (obliquity 84381.448″ about the ICRS x-axis), corrected
//! by IERS EOP celestial-pole offsets inside the EOP era (1962 → present + predictions).
//! Malik-Eph uses IAU 2006/2000 (mandatory clean-room spec). The consequences, all verified here:
//!
//! 1. **EOP era (1976, 2000, 2026):** both frames differ by one *constant* rotation fully fixed by
//!    published constants (`φ̄0`, `γ̄0` of IAU 2006 vs `ε = 84381.448″`): ≈ 0.05″ in longitude.
//!    After applying that parameter-free conversion, Malik-Eph matches Horizons to < 0.05″
//!    (in practice ≈ 1 mas) for Sun, Moon, Mercury, Venus, Chiron, Ceres, Pallas, Juno, Vesta.
//! 2. **All epochs:** after removing a single rigid rotation per epoch, the reduction physics
//!    (light-time, solar deflection, Lorentz aberration) agrees with Horizons to < 0.05″.
//! 3. **Outside the EOP era (1650, 2500):** the fitted rotation equals the known IAU 1976 − P03
//!    general-precession discrepancy (≈ −0.30″/century · T), and Horizons' ΔT model at 1650
//!    differs by ≈ 1 s from Malik-Eph's (calibrated from geocentric distances alone).
//!
//! Mars and Jupiter rows have no barycentric vectors in the fixture and are skipped.

mod common;

use common::{body_from_name, load_fixture, snapshots, Json, NasaSnapshot, UTC_ERA_START_JD};
use malik_eph_astrometry::{
    apparent_position, fukushima_williams_angles, geocentric_place, nutation_iau2000b,
    ARCSEC_TO_RAD,
};
use malik_eph_core::{
    wrap_deg_signed_180, ApparentPosition, Body, CoordFrame, JulianDate, Mat3, Vec3, AU_METERS,
    JD_J2000, SPEED_OF_LIGHT_AU_PER_DAY,
};

const RAD_TO_ARCSEC: f64 = 1.0 / ARCSEC_TO_RAD;

/// Horizons apparent row for one body/epoch.
struct Row {
    name: String,
    body: Body,
    ra: f64,
    dec: f64,
    lon: f64,
    lat: f64,
    dist: f64,
    rv_kms: f64,
}

/// Malik-Eph evaluation of one row.
struct Ours {
    eq: ApparentPosition,
    ec: ApparentPosition,
}

fn rows_for(fx: &Json, snap: &NasaSnapshot) -> Vec<Row> {
    fx.arr("apparent_geocentric")
        .iter()
        .filter(|a| a.str("date_ut")[..20] == snap.key && snap.states.contains_key(a.str("body")))
        .map(|a| Row {
            name: a.str("body").to_string(),
            body: body_from_name(a.str("body")),
            ra: a.num("ra_app_deg"),
            dec: a.num("dec_app_deg"),
            lon: a.num("ecl_lon_app_deg"),
            lat: a.num("ecl_lat_app_deg"),
            dist: a.num("distance_au"),
            rv_kms: a.num("radial_vel_kms"),
        })
        .collect()
}

fn evaluate(snap: &NasaSnapshot, rows: &[Row], jd_tt: JulianDate) -> Vec<Ours> {
    rows.iter()
        .map(|r| {
            let eq = apparent_position(snap, r.body, jd_tt, CoordFrame::EquatorialOfDate).unwrap();
            let ec =
                apparent_position(snap, r.body, jd_tt, CoordFrame::EclipticTropicalOfDate).unwrap();
            assert!((eq.distance_au - ec.distance_au).abs() < 1e-14);
            Ours { eq, ec }
        })
        .collect()
}

fn unit(lon_deg: f64, lat_deg: f64) -> Vec3 {
    let (sl, cl) = lon_deg.to_radians().sin_cos();
    let (sb, cb) = lat_deg.to_radians().sin_cos();
    Vec3::new(cb * cl, cb * sl, sb)
}

fn sep_arcsec(a: Vec3, b: Vec3) -> f64 {
    a.cross(b).norm().atan2(a.dot(b)) * RAD_TO_ARCSEC
}

fn spherical(v: Vec3) -> (f64, f64) {
    (
        v.y.atan2(v.x).to_degrees(),
        v.z.atan2(v.x.hypot(v.y)).to_degrees(),
    )
}

/// TT offset (days) `Horizons − Malik-Eph` from range residuals: `R_H − R ≈ Ṙ · δt`.
fn estimate_dt_days(rows: &[Row], ours: &[Ours]) -> f64 {
    let (num, den) = rows.iter().zip(ours).fold((0.0, 0.0), |(n, d), (r, o)| {
        let rdot = o.ec.dist_speed_au_per_day;
        (n + rdot * (r.dist - o.ec.distance_au), d + rdot * rdot)
    });
    num / den
}

/// Least-squares small rotation `ω` with `h ≈ u + ω × u`.
fn fit_rotation(pairs: &[(Vec3, Vec3)]) -> Vec3 {
    let mut m = [[0.0; 3]; 3];
    let mut rhs = Vec3::ZERO;
    for (u, h) in pairs {
        let uu = [u.x, u.y, u.z];
        for (i, row) in m.iter_mut().enumerate() {
            for (j, x) in row.iter_mut().enumerate() {
                *x += f64::from(u8::from(i == j)) - uu[i] * uu[j];
            }
        }
        rhs = rhs + u.cross(*h - *u);
    }
    let det = |a: [[f64; 3]; 3]| {
        a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
    };
    let d = det(m);
    let b = [rhs.x, rhs.y, rhs.z];
    let mut w = [0.0; 3];
    for (k, wk) in w.iter_mut().enumerate() {
        let mut mk = m;
        for (i, row) in mk.iter_mut().enumerate() {
            row[k] = b[i];
        }
        *wk = det(mk) / d;
    }
    Vec3::new(w[0], w[1], w[2])
}

/// Constant rotation IAU 2006 ecliptic -> Horizons "ICRF ecliptic" (EOP era):
/// `C = R1(84381.448″) · R3(−γ̄0) · R1(−φ̄0)` (IAU 2006 Fukushima-Williams angles at J2000).
fn horizons_ecliptic_convention() -> Mat3 {
    let (gamb0, phib0, _, _) = fukushima_williams_angles(JulianDate::new(JD_J2000, 0.0));
    Mat3::rot_x(84_381.448 * ARCSEC_TO_RAD)
        .mul_mat(Mat3::rot_z(-gamb0))
        .mul_mat(Mat3::rot_x(-phib0))
}

/// Same conversion for the true equator of date, using Horizons' IAU 1976 obliquity of date.
fn horizons_equatorial_convention(jd_tt: JulianDate) -> Mat3 {
    let t = jd_tt.julian_centuries_j2000();
    let (_, deps) = nutation_iau2000b(jd_tt);
    let eps76 = (84_381.448 + t * (-46.815_0 + t * (-0.000_59 + t * 0.001_813))) * ARCSEC_TO_RAD;
    let eps06 = malik_eph_astrometry::mean_obliquity_rad(jd_tt);
    Mat3::rot_x(-(eps76 + deps))
        .mul_mat(horizons_ecliptic_convention())
        .mul_mat(Mat3::rot_x(eps06 + deps))
}

fn epochs() -> (Json, Vec<NasaSnapshot>) {
    let fx = load_fixture();
    let mut snaps: Vec<NasaSnapshot> = snapshots(&fx)
        .into_values()
        .filter(|s| !rows_for(&fx, s).is_empty())
        .collect();
    snaps.sort_by(|a, b| a.t0.total_cmp(&b.t0));
    (fx, snaps)
}

fn is_eop_era(t0: f64) -> bool {
    (UTC_ERA_START_JD..2_462_137.5).contains(&t0) // 1962-01-01 .. 2029-01-01
}

#[test]
fn fixture_coverage() {
    let (fx, snaps) = epochs();
    let n: usize = snaps.iter().map(|s| rows_for(&fx, s).len()).sum();
    // 5 epochs x 9 bodies with NASA vectors (Sun, Moon, Mercury, Venus, Chiron, 4 asteroids).
    assert_eq!(snaps.len(), 5);
    assert_eq!(n, 45);
}

/// EOP era: absolute agreement with Horizons < 0.05″ after the parameter-free convention
/// conversion; raw IAU 2006 vs Horizons within 0.1″.
#[test]
fn eop_era_absolute_agreement_with_horizons() {
    let (fx, snaps) = epochs();
    let c_ecl = horizons_ecliptic_convention();
    let mut checked = 0;
    for snap in snaps.iter().filter(|s| is_eop_era(s.t0)) {
        let rows = rows_for(&fx, snap);
        let jd_tt = snap.nominal_tt();
        let ours = evaluate(snap, &rows, jd_tt);
        let c_eq = horizons_equatorial_convention(jd_tt);

        let dt_s = estimate_dt_days(&rows, &ours) * 86_400.0;
        assert!(
            dt_s.abs() < 0.05,
            "{}: UTC->TT timing offset {dt_s} s",
            snap.key
        );

        for (r, o) in rows.iter().zip(&ours) {
            let u_ec = unit(o.ec.lon_deg, o.ec.lat_deg);
            let u_eq = unit(o.eq.lon_deg, o.eq.lat_deg);
            let h_ec = unit(r.lon, r.lat);
            let h_eq = unit(r.ra, r.dec);

            let raw_ec = sep_arcsec(u_ec, h_ec);
            let raw_eq = sep_arcsec(u_eq, h_eq);
            let (lon_c, lat_c) = spherical(c_ecl.mul_vec(u_ec));
            let (ra_c, dec_c) = spherical(c_eq.mul_vec(u_eq));
            let d_lon = wrap_deg_signed_180(lon_c - r.lon) * 3600.0 * r.lat.to_radians().cos();
            let d_lat = (lat_c - r.lat) * 3600.0;
            let d_ra = wrap_deg_signed_180(ra_c - r.ra) * 3600.0 * r.dec.to_radians().cos();
            let d_dec = (dec_c - r.dec) * 3600.0;
            let d_rel = (o.ec.distance_au - r.dist) / r.dist;
            // Our speed is d/dt of the light-time distance D(t) = |r_b(t − D/c) − r_E(t)|,
            // i.e. (û·Δv) / (1 + û·v_b/c); Horizons' `deldot` is the instantaneous û·Δv.
            let place = geocentric_place(snap, r.body, jd_tt).unwrap();
            let u_icrs = place.astrometric_icrs.normalized();
            let v_b = snap.states[&r.name].v;
            let rv = o.ec.dist_speed_au_per_day
                * (1.0 + u_icrs.dot(v_b) / SPEED_OF_LIGHT_AU_PER_DAY)
                * AU_METERS
                / 86_400.0
                / 1000.0;
            println!(
                "{:8} {}  raw ecl {raw_ec:.4}\" eq {raw_eq:.4}\" | conv dLon {d_lon:+.4}\" dLat {d_lat:+.4}\" dRA {d_ra:+.4}\" dDec {d_dec:+.4}\" | dR/R {d_rel:+.1e} dRdot {:+.5} km/s",
                r.name, snap.key, rv - r.rv_kms
            );
            assert!(
                raw_ec < 0.1 && raw_eq < 0.1,
                "{} {}: raw frame offset",
                r.name,
                snap.key
            );
            // Ecliptic values are published to 1e-7 deg: tight check.
            assert!(
                d_lon.abs() < 0.05 && d_lat.abs() < 0.05,
                "{} {} ecliptic",
                r.name,
                snap.key
            );
            // RA/Dec are published to 1e-5 deg (0.036″ quantization).
            assert!(
                d_ra.abs() < 0.05 && d_dec.abs() < 0.05,
                "{} {} equatorial",
                r.name,
                snap.key
            );
            assert!(
                d_rel.abs() < 1e-10,
                "{} {} distance {d_rel:e}",
                r.name,
                snap.key
            );
            assert!(
                (rv - r.rv_kms).abs() < 1e-4,
                "{} {} range rate",
                r.name,
                snap.key
            );
            checked += 1;
        }
    }
    assert_eq!(checked, 27);
}

/// All epochs: after calibrating Horizons' ΔT from ranges and removing one rigid rotation per
/// epoch, every body agrees to < 0.05″ (light-time, deflection and aberration validated).
#[test]
fn reduction_physics_matches_horizons_at_all_epochs() {
    let (fx, snaps) = epochs();
    for snap in &snaps {
        let rows = rows_for(&fx, snap);
        let jd0 = snap.nominal_tt();
        let dt = estimate_dt_days(&rows, &evaluate(snap, &rows, jd0));
        println!(
            "{}: Horizons TT - Malik-Eph TT = {:+.3} s",
            snap.key,
            dt * 86_400.0
        );
        assert!(dt.abs() * 86_400.0 < 3.0, "ΔT model difference too large");
        let jd_tt = jd0.add_days(dt);
        let ours = evaluate(snap, &rows, jd_tt);

        let pairs: Vec<(Vec3, Vec3)> = rows
            .iter()
            .zip(&ours)
            .map(|(r, o)| (unit(o.ec.lon_deg, o.ec.lat_deg), unit(r.lon, r.lat)))
            .collect();
        let w = fit_rotation(&pairs);
        println!(
            "   omega = ({:+.4}, {:+.4}, {:+.4})\"",
            w.x * RAD_TO_ARCSEC,
            w.y * RAD_TO_ARCSEC,
            w.z * RAD_TO_ARCSEC
        );
        for ((u, h), (r, o)) in pairs.iter().zip(rows.iter().zip(&ours)) {
            let post = sep_arcsec(*u + w.cross(*u), *h);
            let d_rel = (o.ec.distance_au - r.dist) / r.dist;
            println!("   {:8} post-fit {post:.4}\"  dR/R {d_rel:+.1e}", r.name);
            assert!(post < 0.05, "{} {}: post-fit {post}", r.name, snap.key);
            assert!(
                d_rel.abs() < 1e-9,
                "{} {}: distance {d_rel:e}",
                r.name,
                snap.key
            );
        }

        // The fitted rotation is the convention offset: constant in the EOP era...
        if is_eop_era(snap.t0) {
            let c = horizons_ecliptic_convention();
            let pred = Vec3::new(c.m[2][1], c.m[0][2], c.m[1][0]);
            let diff = (w - pred).norm() * RAD_TO_ARCSEC;
            assert!(
                diff < 0.005,
                "{}: convention rotation mismatch {diff}\"",
                snap.key
            );
        } else {
            // ...and the IAU 1976 vs P03 general precession drift outside it.
            let t = (snap.t0 - JD_J2000) / 36_525.0;
            let p03 = t
                * (5_028.796_195
                    + t * (1.105_434_8
                        + t * (0.000_079_64 + t * (-0.000_023_857 + t * -0.000_000_038_3))));
            let p76 = t * (5_029.096_6 + t * (1.111_13 + t * -0.000_006));
            let c = horizons_ecliptic_convention();
            let wz_pred = -(p03 - p76) + c.m[1][0] * RAD_TO_ARCSEC;
            let wz = w.z * RAD_TO_ARCSEC;
            println!("   IAU1976 - P03 predicted omega_z = {wz_pred:+.4}\"");
            assert!(
                (wz - wz_pred).abs() < 0.15,
                "{}: {wz} vs {wz_pred}",
                snap.key
            );
        }
    }
}
