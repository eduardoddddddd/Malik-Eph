use malik_eph::{
    astrometry::{to_spherical, FrameOfDate},
    core::{
        wrap_deg_360, wrap_deg_signed_180, Vec3, AU_METERS, EMRAT_DE441, JD_J2000, SECONDS_PER_DAY,
        SPEED_OF_LIGHT_AU_PER_DAY,
    },
    format::{fit_chebyshev_segment, Encoding, MephWriter},
    time, Ayanamsa, Body, CalendarDate, CalendarMode, CoordFrame, Ephemeris, EphemerisArchive,
    FixedStar, JulianDate, QualityFlag, FIXED_STARS,
};

const EPOCH: JulianDate = JulianDate::new(JD_J2000, 0.0);

fn near(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() < tolerance,
        "{actual} vs {expected}"
    );
}

fn date(year: i32) -> JulianDate {
    CalendarDate::new(year, 1, 1, 0.5)
        .to_jd(CalendarMode::Auto)
        .unwrap()
}

// Earth at +1 AU on y, moving at 30 km/s along +z. A star on x has
// separate parallax and aberration signatures in the two coordinates.
fn sky(tt: JulianDate) -> Ephemeris<'static> {
    let epoch = time::tt_to_tdb(tt).as_f64();
    let mut writer = MephWriter::new(EMRAT_DE441);
    for body in [Body::EarthMoonBarycenter, Body::Moon, Body::Sun] {
        let segment = fit_chebyshev_segment(
            |jd| match body {
                Body::EarthMoonBarycenter => Vec3::new(
                    0.0,
                    1.0,
                    (jd - epoch) * 30000.0 * SECONDS_PER_DAY / AU_METERS,
                ),
                Body::Moon => Vec3::ZERO,
                _ => Vec3::new(-1.0, 1.0, 0.0),
            },
            body,
            QualityFlag::NumericalIntegration,
            epoch - 2.0,
            epoch + 2.0,
            4.0,
            8,
        )
        .unwrap();
        writer.add_segment(&segment, Encoding::Float64).unwrap();
    }
    Ephemeris::from_vec(writer.finish().unwrap()).unwrap()
}

fn axis_star() -> FixedStar {
    FixedStar {
        name: "test",
        hip: 0,
        ra_deg: 0.0,
        dec_deg: 0.0,
        pm_ra_cos_dec_mas_yr: 0.0,
        pm_dec_mas_yr: 0.0,
        parallax_mas: 1000.0,
        radial_velocity_km_s: 0.0,
    }
}

#[test]
fn j2000_horizons_observer() {
    // Reconstruct a local tangent for each body from the repository's JPL
    // snapshot. Only the position at the central epoch is under test here.
    let data: serde_json::Value = serde_json::from_str(include_str!(
        "../../../tests/fixtures/nasa_horizons_reference.json"
    ))
    .unwrap();
    let state = |name: &str| {
        let row = data["barycentric_vectors"]
            .as_array()
            .unwrap()
            .iter()
            .find(|r| r["body"] == name && r["jd_tdb"] == JD_J2000)
            .unwrap();
        let get = |key: &str| row[key].as_f64().unwrap();
        (
            Vec3::new(get("x_au"), get("y_au"), get("z_au")),
            Vec3::new(get("vx_au_d"), get("vy_au_d"), get("vz_au_d")),
        )
    };
    let (earth, velocity) = state("Earth");
    let (moon, lunar_velocity) = state("Moon");
    let mut writer = MephWriter::new(EMRAT_DE441);
    for (body, (p, v)) in [
        (Body::Sun, state("Sun")),
        (Body::EarthMoonBarycenter, state("EMB")),
        (Body::Moon, (moon - earth, lunar_velocity - velocity)),
    ] {
        let segment = fit_chebyshev_segment(
            |jd| p + v * (jd - JD_J2000),
            body,
            QualityFlag::NumericalIntegration,
            JD_J2000 - 2.0,
            JD_J2000 + 2.0,
            4.0,
            8,
        )
        .unwrap();
        writer.add_segment(&segment, Encoding::Float64).unwrap();
    }
    let eph = Ephemeris::from_vec(writer.finish().unwrap()).unwrap();

    // Independent first-order reduction: parallax and v/c, J2000 obliquity
    // and rounded nutation in longitude. Allow for frame bias, higher-order
    // aberration and solar deflection omitted from this approximation.
    let (se, ce) = (84381.406_f64 / 3600.0).to_radians().sin_cos();
    for name in ["Regulus", "Spica", "Aldebaran", "Antares", "Sirius", "Vega"] {
        let s = FixedStar::by_name(name).unwrap();
        let (sa, ca) = s.ra_deg.to_radians().sin_cos();
        let (sd, cd) = s.dec_deg.to_radians().sin_cos();
        let ray = Vec3::new(ca * cd, sa * cd, sd)
            - earth * (s.parallax_mas / 3600000.0).to_radians()
            + velocity * (1.0 / SPEED_OF_LIGHT_AU_PER_DAY);
        let approx = (ray.y * ce + ray.z * se).atan2(ray.x).to_degrees() - 13.932 / 3600.0;
        let p = eph
            .star_tt(s, EPOCH, CoordFrame::EclipticTropicalOfDate)
            .unwrap();
        near(wrap_deg_signed_180(p.lon_deg - approx) * 3600.0, 0.0, 0.08);
    }
}

#[test]
fn catalogue_identity_and_epoch() {
    assert_eq!(FIXED_STARS.len(), 64);
    assert_eq!(FixedStar::by_name("Aldebarán"), FixedStar::by_hip(21421));
    assert_eq!(FixedStar::by_name("  rEGULUS ").unwrap().hip, 49669);
    assert!(FixedStar::by_name("unknown").is_none());
    for (i, s) in FIXED_STARS.iter().enumerate() {
        assert!(s.hip > 0 && !s.name.is_empty());
        assert!(!FIXED_STARS[..i]
            .iter()
            .any(|t| t.hip == s.hip || t.name.eq_ignore_ascii_case(s.name)));
        let (ra, dec, r) = to_spherical(s.barycentric_icrs(EPOCH).unwrap());
        near(ra, s.ra_deg, 1e-10);
        near(dec, s.dec_deg, 1e-10);
        near(r * s.parallax_mas, 206264806.2471, 0.001);
    }
}

#[test]
fn perspective_and_light_time() {
    let mut s = axis_star();
    s.radial_velocity_km_s = 100.0;
    let v = 100000.0 * SECONDS_PER_DAY / AU_METERS;
    let future = EPOCH.add_days(365250.0);
    let initial = s.barycentric_icrs(EPOCH).unwrap().x;
    near(
        s.barycentric_icrs(future).unwrap().x - initial,
        365250.0 * v / (1.0 + v / SPEED_OF_LIGHT_AU_PER_DAY),
        1e-8,
    );
    s.pm_ra_cos_dec_mas_yr = 1000.0;
    let angle = |s: &FixedStar| to_spherical(s.barycentric_icrs(future).unwrap()).0 * 3600.0;
    near(angle(&s), 907.25, 0.1);
    s.radial_velocity_km_s = -100.0;
    assert!(angle(&s) > 1110.0);
    s.parallax_mas = 0.0;
    assert!(s.barycentric_icrs(EPOCH).is_err());
}

#[test]
fn annual_parallax_aberration_and_frames() {
    let eph = sky(EPOCH);
    let s = axis_star();
    let icrs = eph.star_tt(&s, EPOCH, CoordFrame::Icrs).unwrap();
    near(wrap_deg_signed_180(icrs.lon_deg) * 3600.0, -1.0, 1e-6);
    near(icrs.lat_deg, 0.0, 1e-10);
    let eq = eph
        .star_tt(&s, EPOCH, CoordFrame::EquatorialOfDate)
        .unwrap();
    let (sa, ca) = eq.lon_deg.to_radians().sin_cos();
    let (sd, cd) = eq.lat_deg.to_radians().sin_cos();
    let unit = Vec3::new(ca * cd, sa * cd, sd);
    let axes = FrameOfDate::new(EPOCH);
    let gcrs = axes.icrs_to_true_equator.transpose().mul_vec(unit);
    near(gcrs.z.asin().to_degrees() * 3600.0, 20.641, 0.002);
    let ecl = eph
        .star_tt(&s, EPOCH, CoordFrame::EclipticTropicalOfDate)
        .unwrap();
    let (lon, lat, _) = to_spherical(axes.icrs_to_true_ecliptic.mul_vec(gcrs));
    near(lon, ecl.lon_deg, 1e-10);
    near(lat, ecl.lat_deg, 1e-10);
    assert_eq!(
        eph.star_ut(&s, EPOCH, CoordFrame::Icrs),
        eph.star_tt(&s, time::ut1_to_tt(EPOCH), CoordFrame::Icrs)
    );
}

#[test]
fn long_term_coverage_and_true_pushya() {
    for tt in [
        date(-4000),
        date(0),
        date(1550),
        EPOCH,
        date(2450),
        date(4000),
    ] {
        let eph = sky(tt);
        for s in &FIXED_STARS {
            let p = eph
                .star_tt(s, tt, CoordFrame::EclipticTropicalOfDate)
                .unwrap();
            assert!((0.0..360.0).contains(&p.lon_deg) && p.lat_deg.abs() <= 90.0);
            assert!(p.distance_au > 0.0 && p.distance_au.is_finite());
            assert!(p.lon_speed_deg_per_day.is_finite() && p.lat_speed_deg_per_day.is_finite());
            assert!(p.dist_speed_au_per_day.is_finite());
            if s.hip == 42911 {
                let offset = eph.ayanamsa_tt(Ayanamsa::TruePushya, tt).unwrap();
                near(wrap_deg_360(p.lon_deg - offset), 106.0, 1e-10);
            }
        }
        for mode in Ayanamsa::ALL {
            let mean = mode.mean_deg(tt).unwrap();
            let apparent = eph.ayanamsa_tt(mode, tt).unwrap();
            assert!((0.0..360.0).contains(&mean) && (0.0..360.0).contains(&apparent));
            if !matches!(mode, Ayanamsa::TruePushya | Ayanamsa::GalacticCenter) {
                near(
                    wrap_deg_signed_180(apparent - mean),
                    FrameOfDate::new(tt).dpsi_rad.to_degrees(),
                    1e-10,
                );
            }
        }
    }
}

#[test]
fn reference_origins_and_invalid_requests() {
    let expected = [
        24.7404, 23.8571, 22.4110, 23.7605, 22.4788, 27.8096, 20.2478, 26.8517, 22.7220, 0.0,
        0.6984, 20.0575,
    ];
    for (i, value) in expected.into_iter().enumerate() {
        let mode = Ayanamsa::from_id(i as i32).unwrap();
        near(mode.mean_deg(EPOCH).unwrap(), value, 0.0001);
        assert!(mode.mean_deg(JulianDate::new(f64::NAN, 0.0)).is_err());
    }
    near(
        Ayanamsa::B1950
            .mean_deg(JulianDate::from_f64(2433282.42345905))
            .unwrap(),
        0.0,
        1e-10,
    );
    // Indian Astronomical Ephemeris 2019, 2019 Jan 1 noon TT.
    near(
        Ayanamsa::Lahiri
            .mean_deg(JulianDate::from_f64(2458485.0))
            .unwrap(),
        24.0 + 7.0 / 60.0 + 21.20 / 3600.0,
        0.3 / 3600.0,
    );
    let empty = Ephemeris::from_archive(EphemerisArchive::new());
    assert!(empty.ayanamsa_tt(Ayanamsa::TruePushya, EPOCH).is_err());
    assert!(empty
        .star_tt(&axis_star(), EPOCH, CoordFrame::Icrs)
        .is_err());
}
