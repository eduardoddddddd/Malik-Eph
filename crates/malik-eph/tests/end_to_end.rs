#![forbid(unsafe_code)]
mod support;
use malik_eph::{core::JD_J2000, format::Encoding, *};
use std::sync::Barrier;

const UT: JulianDate = JulianDate::new(JD_J2000, 0.0);
const ECL: CoordFrame = CoordFrame::EclipticTropicalOfDate;

#[test]
fn constructors_priority_and_errors() {
    let bytes = support::sky();
    let borrowed = Ephemeris::from_bytes(&bytes).unwrap();
    let mut archive = EphemerisArchive::new();
    archive.push_bytes(&bytes).unwrap();
    let owned = Ephemeris::from_vec(bytes.clone()).unwrap();
    let expected = borrowed.calc_ut(Body::Mars, UT, ECL).unwrap();
    assert!((expected.lon_deg - 75.0).abs() < 0.02);
    assert!((expected.distance_au - 1.5).abs() < 1e-8);
    assert_eq!(expected.quality, QualityFlag::NumericalIntegration);
    for eph in [owned, Ephemeris::from_archive(archive)] {
        assert_eq!(
            eph.calc_tt(Body::Mars, time::ut1_to_tt(UT), ECL).unwrap(),
            expected
        );
        assert!(matches!(
            eph.calc_ut(Body::Mars, UT.add_days(21.0), ECL),
            Err(EphError::OutOfRange { .. })
        ));
        assert!(matches!(
            eph.calc_ut(Body::Venus, UT, ECL),
            Err(EphError::UnsupportedBody(Body::Venus))
        ));
    }
    assert!(matches!(
        Ephemeris::from_bytes(&bytes[..100]),
        Err(EphError::CorruptArchive(_))
    ));
    assert!(Ephemeris::from_packs(vec![]).is_err());

    let first = support::pack(&[Body::Mars], Encoding::QuantizedI32);
    let path = std::env::temp_dir().join(format!("malik-eph-{}", std::process::id()));
    std::fs::create_dir(&path).unwrap();
    let files = [path.join("first.meph"), path.join("fallback.meph")];
    std::fs::write(&files[0], first).unwrap();
    std::fs::write(&files[1], bytes).unwrap();
    let cascade = Ephemeris::from_paths(&files).unwrap();
    for file in files {
        std::fs::remove_file(file).unwrap();
    }
    std::fs::remove_dir(path).unwrap();
    assert_eq!(cascade.archive().resolve(Body::Mars, UT), Some(0));
    assert_eq!(cascade.archive().resolve(Body::Moon, UT), Some(1));
    assert!(
        (cascade.calc_ut(Body::Mars, UT, ECL).unwrap().lon_deg - expected.lon_deg).abs() < 1e-6
    );
}

#[test]
fn calendar_rotation_and_houses() {
    let eph = Ephemeris::from_archive(EphemerisArchive::new());
    let date = CalendarDate::new(2000, 1, 1, 0.5 + 1e-11);
    let jd = eph.julday(date, CalendarMode::Auto).unwrap();
    assert_eq!(eph.revjul(jd, CalendarMode::Auto).unwrap(), date);
    assert!(eph
        .julday(CalendarDate::new(1582, 10, 9, 0.0), CalendarMode::Auto)
        .is_err());
    let gast = eph.sidereal_time(UT);
    assert!((gast - 280.457).abs() < 0.001);
    let h = eph.houses(UT, 40.4, -3.7, HouseSystem::Placidus).unwrap();
    let eps = astrometry::FrameOfDate::new(time::ut1_to_tt(UT))
        .true_obliquity_rad
        .to_degrees();
    assert_eq!(
        h,
        eph.houses_armc(gast - 3.7, 40.4, eps, HouseSystem::Placidus)
            .unwrap()
    );
    assert_eq!(h.asc, h.cusps[0]);
    assert!(h.armc_speed > 360.0);
}

#[test]
fn returns_stations_and_visibility() {
    let eph = Ephemeris::from_vec(support::sky()).unwrap();
    let (a, b) = (UT.add_days(-1.0), UT.add_days(1.0));
    for (body, jd) in [
        (Body::Sun, eph.solcross_ut(0.0, a, b)),
        (Body::Moon, eph.mooncross_ut(0.0, a, b)),
    ] {
        let jd = jd.unwrap().unwrap();
        assert_eq!(Some(jd), eph.longitude_crossing(body, 360.0, a, b).unwrap());
        assert!((jd.as_f64() - JD_J2000).abs() < 0.02);
        let lon = eph.calc_ut(body, jd, ECL).unwrap().lon_deg;
        assert!(core::wrap_deg_signed_180(lon).abs() < 1e-7);
    }
    assert!(eph.solcross_ut(180.0, a, b).unwrap().is_none());
    let stations = eph.stations(Body::Mars, a, b).unwrap();
    assert_eq!(stations.len(), 1);
    assert_eq!(stations[0].kind, StationKind::Retrograde);
    let site = Observer {
        geolat_deg: 0.0,
        geolon_deg: 80.0,
        height_m: 0.0,
    };
    let horizon = eph
        .rise_set_transit(Body::Sun, a, b, site, HorizonOptions::default())
        .unwrap();
    for kind in [
        HorizonKind::Rise,
        HorizonKind::Set,
        HorizonKind::UpperTransit,
        HorizonKind::LowerTransit,
    ] {
        assert!(horizon.iter().any(|e| e.kind == kind));
    }
    let solar = eph.solar_eclipses(a, b).unwrap();
    assert_eq!(solar.len(), 1);
    assert_eq!(solar[0].body, Body::Sun);
    let lunar = eph
        .lunar_eclipses(UT.add_days(14.0), UT.add_days(16.0))
        .unwrap();
    assert_eq!(lunar.len(), 1);
    assert_eq!(lunar[0].body, Body::Moon);
    let local = eph.local_eclipse(UT, site).unwrap().unwrap();
    assert!(local.visible && local.jd_max.is_some());
    assert!(
        !eph.local_eclipse(
            UT,
            Observer {
                geolon_deg: -100.0,
                ..site
            }
        )
        .unwrap()
        .unwrap()
        .visible
    );
    assert!(eph.local_eclipse(UT.add_days(6.0), site).unwrap().is_none());
}

#[test]
fn sixteen_readers_share_one_archive() {
    fn send_sync<T: Send + Sync>() {}
    send_sync::<Ephemeris<'static>>();
    let eph = Ephemeris::from_vec(support::sky()).unwrap();
    let barrier = Barrier::new(16);
    std::thread::scope(|scope| {
        for i in 0..16 {
            let jd = UT.add_days(i as f64 / 16.0);
            let expected = eph.calc_ut(Body::Mars, jd, ECL).unwrap();
            let (eph, barrier) = (&eph, &barrier);
            scope.spawn(move || {
                barrier.wait();
                for _ in 0..32 {
                    assert_eq!(eph.calc_ut(Body::Mars, jd, ECL).unwrap(), expected);
                }
            });
        }
    });
}
