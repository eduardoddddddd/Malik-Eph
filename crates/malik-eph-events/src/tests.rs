use super::*;
use malik_eph_astrometry::{frame_bias_matrix, mean_obliquity_rad, precession_matrix};
use malik_eph_core::{wrap_deg_signed_180, Mat3, QualityFlag, StateVector};
use malik_eph_time::tdb_to_tt;

// Independent, low-precision analytical test sky (Meeus, Astronomical
// Algorithms, ch. 25, 47, truncated periodic terms). No eclipse dates,
// catalog elements or expected event times enter this source. In this
// geocentric mock the moving Sun's light time supplies solar aberration.
struct Sky;

fn polar(lon: f64, lat: f64, r: f64) -> Vec3 {
    let (sl, cl) = lon.sin_cos();
    let (sb, cb) = lat.sin_cos();
    Vec3::new(r * cl * cb, r * sl * cb, r * sb)
}

fn moon(t: f64) -> Vec3 {
    let l = (218.3164477 + 481267.88123421 * t - 0.0015786 * t * t).to_radians();
    let d = (297.8501921 + 445267.1114034 * t - 0.0018819 * t * t).to_radians();
    let m = (357.5291092 + 35999.0502909 * t - 0.0001536 * t * t).to_radians();
    let p = (134.9633964 + 477198.8675055 * t + 0.0087414 * t * t).to_radians();
    let f = (93.2720950 + 483202.0175233 * t - 0.0036539 * t * t).to_radians();
    let e = 1.0 - 0.002516 * t - 0.0000074 * t * t;
    let a1 = (119.75 + 131.849 * t).to_radians();
    let a2 = (53.09 + 479264.29 * t).to_radians();
    let a3 = (313.45 + 481266.484 * t).to_radians();
    let mut dl = 3958.0 * a1.sin() + 1962.0 * (l - f).sin() + 318.0 * a2.sin();
    let mut dr = 0.0;
    for (nd, nm, np, nf, longitude, radius) in [
        (0, 0, 1, 0, 6288774, -20905355),
        (2, 0, -1, 0, 1274027, -3699111),
        (2, 0, 0, 0, 658314, -2955968),
        (0, 0, 2, 0, 213618, -569925),
        (0, 1, 0, 0, -185116, 48888),
        (0, 0, 0, 2, -114332, -3149),
        (2, 0, -2, 0, 58793, 246158),
        (2, -1, -1, 0, 57066, -152138),
        (2, 0, 1, 0, 53322, -170733),
        (2, -1, 0, 0, 45758, -204586),
        (0, 1, -1, 0, -40923, -129620),
        (1, 0, 0, 0, -34720, 108743),
        (0, 1, 1, 0, -30383, 104755),
        (2, 0, 0, -2, 15327, 10321),
        (0, 0, 1, 2, -12528, 0),
        (0, 0, 1, -2, 10980, 79661),
        (4, 0, -1, 0, 10675, -34782),
        (0, 0, 3, 0, 10034, -23210),
        (4, 0, -2, 0, 8548, -21636),
        (2, 1, -1, 0, -7888, 24208),
        (2, 1, 0, 0, -6766, 30824),
        (1, 0, -1, 0, -5163, -8379),
        (1, 1, 0, 0, 4987, -16675),
        (2, -1, 1, 0, 4036, -12831),
        (2, 0, 2, 0, 3994, -10445),
        (4, 0, 0, 0, 3861, -11650),
        (2, 0, -3, 0, 3665, 14403),
        (0, 1, -2, 0, -2689, -7003),
        (2, 0, -1, 2, -2602, 0),
        (2, -1, -2, 0, 2390, 10056),
        (1, 0, 1, 0, -2348, 6322),
        (2, -2, 0, 0, 2236, -9884),
        (0, 1, 2, 0, -2120, 5751),
        (0, 2, 0, 0, -2069, 0),
        (2, -2, -1, 0, 2048, -4950),
        (2, 0, 1, -2, -1773, 4130),
        (2, 0, 0, 2, -1595, 0),
        (4, -1, -1, 0, 1215, -3958),
        (0, 0, 2, 2, -1110, 0),
        (3, 0, -1, 0, -892, 3258),
        (2, 1, 1, 0, -810, 2616),
        (4, -1, -2, 0, 759, -1897),
        (0, 2, -1, 0, -713, -2117),
        (2, 2, -1, 0, -700, 2354),
        (2, 1, -2, 0, 691, 0),
        (2, -1, 0, -2, 596, 0),
        (4, 0, 1, 0, 549, -1423),
        (0, 0, 4, 0, 537, -1117),
        (4, -1, 0, 0, 520, -1571),
        (1, 0, -2, 0, -487, -1739),
        (2, 1, 0, -2, -399, 0),
        (0, 0, 2, -2, -381, -4421),
        (1, 1, 1, 0, 351, 0),
        (3, 0, -2, 0, -340, 0),
        (4, 0, -3, 0, 330, 0),
        (2, -1, 2, 0, 327, 0),
        (0, 2, 1, 0, -323, 1165),
        (1, 1, -1, 0, 299, 0),
        (2, 0, 3, 0, 294, 0),
        (2, 0, -1, -2, 0, 8752),
    ] {
        let arg = nd as f64 * d + nm as f64 * m + np as f64 * p + nf as f64 * f;
        let scale = e.powi(i32::abs(nm));
        dl += scale * longitude as f64 * arg.sin();
        dr += scale * radius as f64 * arg.cos();
    }
    let mut db = -2235.0 * l.sin()
        + 382.0 * a3.sin()
        + 175.0 * ((a1 - f).sin() + (a1 + f).sin())
        + 127.0 * (l - p).sin()
        - 115.0 * (l + p).sin();
    for (nd, nm, np, nf, lat) in [
        (0, 0, 0, 1, 5128122),
        (0, 0, 1, 1, 280602),
        (0, 0, 1, -1, 277693),
        (2, 0, 0, -1, 173237),
        (2, 0, -1, 1, 55413),
        (2, 0, -1, -1, 46271),
        (2, 0, 0, 1, 32573),
        (0, 0, 2, 1, 17198),
        (2, 0, 1, -1, 9266),
        (0, 0, 2, -1, 8822),
        (2, -1, 0, -1, 8216),
        (2, 0, -2, -1, 4324),
        (2, 0, 1, 1, 4200),
        (2, 1, 0, -1, -3359),
        (2, -1, -1, 1, 2463),
        (2, -1, 0, 1, 2211),
        (2, -1, -1, -1, 2065),
        (0, 1, -1, -1, -1870),
        (4, 0, -1, -1, 1828),
        (0, 1, 0, 1, -1794),
        (0, 0, 0, 3, -1749),
        (0, 1, -1, 1, -1565),
        (1, 0, 0, 1, -1491),
        (0, 1, 1, 1, -1475),
        (0, 1, 1, -1, -1410),
        (0, 1, 0, -1, -1344),
        (1, 0, 0, -1, -1335),
        (0, 0, 3, 1, 1107),
        (4, 0, 0, -1, 1021),
        (4, 0, -1, 1, 833),
        (0, 0, 1, -3, 777),
        (4, 0, -2, 1, 671),
        (2, 0, 0, -3, 607),
        (2, 0, 2, -1, 596),
        (2, -1, 1, -1, 491),
        (2, 0, -2, 1, -451),
        (0, 0, 3, -1, 439),
        (2, 0, 2, 1, 422),
        (2, 0, -3, -1, 421),
        (2, 1, -1, 1, -366),
        (2, 1, 0, 1, -351),
        (4, 0, 0, 1, 331),
        (2, -1, 1, 1, 315),
        (2, -2, 0, -1, 302),
        (0, 0, 1, 3, -283),
        (2, 1, 1, -1, -229),
        (1, 1, 0, -1, 223),
        (1, 1, 0, 1, 223),
        (0, 1, -2, -1, -220),
        (2, 1, -1, -1, -220),
        (1, 0, 1, 1, -185),
        (2, -1, -2, -1, 181),
        (0, 1, 2, 1, -177),
        (4, 0, -2, -1, 176),
        (4, -1, -1, -1, 166),
        (1, 0, 1, -1, -164),
        (4, 0, 1, -1, 132),
        (1, 0, -1, -1, -119),
        (4, -1, 0, -1, 115),
        (2, -2, 0, 1, 107),
    ] {
        let arg = nd as f64 * d + nm as f64 * m + np as f64 * p + nf as f64 * f;
        db += e.powi(i32::abs(nm)) * lat as f64 * arg.sin();
    }
    polar(
        l + (dl * 1e-6).to_radians(),
        (db * 1e-6).to_radians(),
        (385000560.0 + dr) / AU_METERS,
    )
}

impl EphemerisSource for Sky {
    fn state(&self, body: Body, tdb: JulianDate) -> Result<(StateVector, QualityFlag)> {
        let tt = tdb_to_tt(tdb);
        let t = tt.julian_centuries_j2000();
        let v = match body {
            Body::Sun => {
                let m = (357.52911 + 35999.05029 * t - 0.0001537 * t * t).to_radians();
                let c = (1.914602 - 0.004817 * t) * m.sin()
                    + (0.019993 - 0.000101 * t) * (2.0 * m).sin()
                    + 0.000289 * (3.0 * m).sin();
                let l = (280.46646 + 36000.76983 * t + 0.0003032 * t * t + c).to_radians();
                let e = 0.016708634 - 0.000042037 * t;
                polar(
                    l,
                    0.0,
                    1.000001018 * (1.0 - e * e) / (1.0 + e * (m + c.to_radians()).cos()),
                )
            }
            Body::Moon => moon(t),
            Body::EarthMoonBarycenter => moon(t) * (1.0 / (1.0 + self.emrat())),
            // Artificial direct/retrograde/direct loop near Aries at J2000.
            Body::Mercury => {
                let u = (tt.high - 2451545.0) + tt.low;
                polar((u * u * u / 3.0 - u).to_radians(), 0.0, 0.8)
            }
            _ => return Err(EphError::UnsupportedBody(body)),
        };
        let mat = Mat3::rot_x(mean_obliquity_rad(tt))
            .mul_mat(precession_matrix(tt))
            .mul_mat(frame_bias_matrix());
        Ok((
            StateVector {
                pos: mat.transpose().mul_vec(v),
                ..StateVector::default()
            },
            QualityFlag::Analytical,
        ))
    }
}

fn jd(day: f64) -> JulianDate {
    JulianDate::from_f64(day)
}

fn close(actual: f64, expected: f64, tol: f64) {
    assert!(
        (actual - expected).abs() < tol,
        "{actual} vs {expected} +/- {tol}"
    );
}

// Fred Espenak & Jean Meeus, NASA GSFC Five Millennium catalogs.
// https://eclipse.gsfc.nasa.gov/SEcat5/SE1901-2000.html
// https://eclipse.gsfc.nasa.gov/SEcat5/SE2001-2100.html
// Times are TD (TT), NOT UT1. Tolerances include the analytical sky.
#[test]
fn nasa_solar_catalog() {
    use EclipseKind::*;
    let engine = Events::new(&Sky);
    for (date, kind, seconds, gamma, mag) in [
        (2451401.5, Total, 11 * 3600 + 4 * 60 + 9, 0.5062, 1.0286),
        (2460231.5, Annular, 18 * 3600 + 41, 0.3753, 0.9520),
        (2461264.5, Total, 17 * 3600 + 47 * 60 + 6, 0.8977, 1.0386),
        (2460054.5, Hybrid, 4 * 3600 + 17 * 60 + 56, -0.3952, 1.0132),
        (2460763.5, Partial, 10 * 3600 + 48 * 60 + 36, 1.0405, 0.9376),
    ] {
        let events = engine
            .find_solar_eclipses(jd(date), jd(date + 1.0))
            .unwrap();
        assert_eq!(events.len(), 1);
        let e = events[0];

        assert_eq!(e.kind, kind);
        close(
            (ut1_to_tt(e.jd_max).as_f64() - date) * 86400.0,
            seconds as f64,
            90.0,
        );
        close(e.gamma, gamma, 0.004);
        close(e.magnitude, mag, 0.005);
        assert!(e.elements.tan_f1 > e.elements.tan_f2 && e.elements.tan_f2 > 0.0044);
    }
}

// https://eclipse.gsfc.nasa.gov/LEcat5/LE2001-2100.html
#[test]
fn nasa_lunar_catalog() {
    use EclipseKind::*;
    let engine = Events::new(&Sky);
    for (date, kind, seconds, gamma, pen, umb) in [
        (2459891.5, Total, 11 * 3600 + 22, 0.2570, 2.4143, 1.3589),
        (
            2460394.5,
            Penumbral,
            7 * 3600 + 13 * 60 + 59,
            1.0609,
            0.9557,
            -0.1325,
        ),
        (
            2460245.5,
            Partial,
            20 * 3600 + 15 * 60 + 18,
            0.9471,
            1.1181,
            0.1220,
        ),
    ] {
        let events = engine
            .find_lunar_eclipses(jd(date), jd(date + 1.0))
            .unwrap();
        assert_eq!(events.len(), 1);
        let e = events[0];

        assert_eq!(e.kind, kind);
        close(
            (ut1_to_tt(e.jd_max).as_f64() - date) * 86400.0,
            seconds as f64,
            90.0,
        );
        close(e.gamma, gamma, 0.004);
        close(e.penumbral_magnitude.unwrap(), pen, 0.009);
        close(e.umbral_magnitude.unwrap(), umb, 0.009);
    }
}

#[test]
fn spain_and_far_side() {
    let engine = Events::new(&Sky);
    let at = |lat, lon, height| {
        engine
            .local_eclipse_circumstances(jd(2461265.25), lat, lon, height)
            .unwrap()
            .unwrap()
    };
    let burgos = at(42.34, -3.70, 850.0);

    assert!(burgos.visible);
    assert_eq!(burgos.kind, Some(EclipseKind::Total));
    assert!(burgos.magnitude > 1.0);
    let madrid = at(40.4168, -3.7038, 650.0);

    assert_eq!(madrid.kind, Some(EclipseKind::Partial));
    assert!((0.95..1.0).contains(&madrid.magnitude));
    let dark = at(-42.34, 176.30, 0.0);
    assert!(!dark.visible && dark.jd_max.is_none());
}

#[test]
fn aries_in_both_directions_and_antipode() {
    for direction in [-1.0, 1.0] {
        let residual = |t: f64| Ok(wrap_deg_signed_180(360.0 + direction * 0.2 * (t - 0.5)));
        let (a, b) = (residual(0.0).unwrap(), residual(1.0).unwrap());
        assert!(angles::angle_crosses(a, b));
        close(solve::root(0.0, 1.0, residual).unwrap(), 0.5, 1e-10);
        assert!(!angles::angle_crosses(
            179.9 * direction,
            -179.9 * direction
        ));
    }
    let engine = Events::new(&Sky);
    let date = jd(2460389.5);
    let t = engine
        .solcross_ut(360.0, date, date.add_days(1.0))
        .unwrap()
        .unwrap();
    close((t.as_f64() - date.as_f64()) * 24.0, 3.10, 0.2);
    close(
        wrap_deg_signed_180(engine.ecliptic(Body::Sun, t).unwrap().0),
        0.0,
        1e-8,
    );
    assert!(engine
        .solcross_ut(180.0, date, date.add_days(1.0))
        .unwrap()
        .is_none());
    let t = engine
        .mooncross_ut(0.0, date, date.add_days(30.0))
        .unwrap()
        .unwrap();
    close(
        wrap_deg_signed_180(engine.ecliptic(Body::Moon, t).unwrap().0),
        0.0,
        1e-7,
    );
}

#[test]
fn retrograde_and_short_return() {
    let engine = Events::new(&Sky);
    let (a, b) = (jd(2451542.0), jd(2451548.0));
    let stations = engine.find_stations(Body::Mercury, a, b).unwrap();
    assert_eq!(stations.len(), 2);
    assert_eq!(stations[0].kind, StationKind::Retrograde);
    assert_eq!(stations[1].kind, StationKind::Direct);
    for s in &stations {
        let p = |t| {
            engine
                .position(Body::Mercury, s.jd.add_days(t))
                .unwrap()
                .lon_speed_deg_per_day
        };
        close(p(0.0), 0.0, 1e-8);
        assert!(p(-1e-8) * p(1e-8) < 0.0);
    }
    let first = stations[0];
    let ret = engine
        .find_longitude_crossing(Body::Mercury, 0.0, first.jd, b)
        .unwrap()
        .unwrap();
    let pos = engine.position(Body::Mercury, ret).unwrap();
    close(wrap_deg_signed_180(pos.lon_deg), 0.0, 1e-8);
    assert!(pos.lon_speed_deg_per_day < 0.0);
    // Both endpoints are below the target, with only ~5 minutes between roots.
    let target = first.longitude_deg - 0.000003;
    let t = engine
        .find_longitude_crossing(
            Body::Mercury,
            target,
            first.jd.add_days(-0.06),
            first.jd.add_days(0.06),
        )
        .unwrap()
        .unwrap();
    assert!(t.as_f64() < first.jd.as_f64());
    close(engine.ecliptic(Body::Mercury, t).unwrap().0, target, 1e-9);
}

#[test]
fn eight_octants_once_in_order() {
    let start = jd(2460378.5);
    let engine = Events::new(&Sky);
    let phases = engine
        .find_lunar_phases(start, start.add_days(29.0))
        .unwrap();
    assert_eq!(phases.len(), 8);
    for (i, p) in phases.iter().enumerate() {
        let elong = engine.ecliptic(Body::Moon, p.jd).unwrap().0
            - engine.ecliptic(Body::Sun, p.jd).unwrap().0;
        assert_eq!(p.phase as usize, i);
        close(wrap_deg_signed_180(elong - 45.0 * i as f64), 0.0, 1e-7);
    }
    assert!(phases
        .windows(2)
        .all(|p| p[0].jd.as_f64() < p[1].jd.as_f64()));
}

#[test]
fn equinox_and_atmosphere() {
    use HorizonKind::*;
    let engine = Events::new(&Sky);
    let site = Observer {
        geolat_deg: 0.0,
        geolon_deg: 0.0,
        height_m: 0.0,
    };
    let day = jd(2460389.5);
    let search = |opts| {
        engine
            .find_rise_set_transit(Body::Sun, day, day.add_days(1.0), site, opts)
            .unwrap()
    };
    let geo = search(HorizonOptions::geometric());
    let std = search(HorizonOptions::default());
    let thin = search(HorizonOptions {
        pressure_hpa: 750.0,
        temperature_c: 25.0,
        ..HorizonOptions::default()
    });
    assert_eq!(
        geo.iter().map(|x| x.kind).collect::<Vec<_>>(),
        [LowerTransit, Rise, UpperTransit, Set]
    );
    for (i, hour) in [0.12, 6.12, 12.12, 18.12].iter().enumerate() {
        close((geo[i].jd.as_f64() - day.as_f64()) * 24.0, *hour, 0.03);
    }
    for i in [1, 3] {
        close(geo[i].altitude_deg, 0.0, 1e-7);
        close(std[i].altitude_deg, -0.834, 0.005);
        let sign = if i == 1 { -1.0 } else { 1.0 };
        let delay = |event: HorizonEvent| sign * (event.jd.as_f64() - geo[i].jd.as_f64()) * 1440.0;
        assert!(delay(std[i]) > delay(thin[i]) && delay(thin[i]) > 0.0);
        close(delay(std[i]), 3.34, 0.03);
    }
}

#[test]
fn lunar_parallax_planet_and_polar_day() {
    let engine = Events::new(&Sky);
    let day = jd(2460389.5);
    let site = Observer {
        geolat_deg: 40.4,
        geolon_deg: -3.7,
        height_m: 600.0,
    };
    let opts = HorizonOptions::geometric();
    let events = engine
        .find_rise_set_transit(Body::Moon, day, day.add_days(1.1), site, opts)
        .unwrap();
    for kind in [HorizonKind::Rise, HorizonKind::Set] {
        let e = events.iter().find(|e| e.kind == kind).unwrap();
        close(e.altitude_deg, 0.0, 1e-7);
        let m = engine.equatorial(Body::Moon, e.jd).unwrap();
        let up = polar(
            gast(e.jd) + site.geolon_deg.to_radians(),
            site.geolat_deg.to_radians(),
            1.0,
        );
        let geo_alt = m.normalized().dot(up).asin().to_degrees();
        assert!((0.85..1.1).contains(&geo_alt));
    }
    let start = jd(2451544.5);
    let planet = engine
        .find_rise_set_transit(Body::Mercury, start, start.add_days(1.0), site, opts)
        .unwrap();
    assert_eq!(planet.len(), 4);
    let solstice = day.add_days(93.0);
    let polar = engine
        .find_rise_set_transit(
            Body::Sun,
            solstice,
            solstice.add_days(1.0),
            Observer {
                geolat_deg: 80.0,
                ..site
            },
            opts,
        )
        .unwrap();
    assert_eq!(polar.len(), 2);
    assert!(polar.iter().all(|e| e.altitude_deg > 10.0));
}

#[test]
fn local_lunar_and_empty_searches() {
    let engine = Events::new(&Sky);
    let peak = jd(2459891.96);
    let local = |lon| {
        engine
            .local_eclipse_circumstances(peak, 20.0, lon, 0.0)
            .unwrap()
            .unwrap()
    };
    assert_eq!(local(-155.0).kind, Some(EclipseKind::Total));
    assert!(!local(15.0).visible);
    assert!(engine
        .local_eclipse_circumstances(peak.add_days(6.0), 0.0, 0.0, 0.0)
        .unwrap()
        .is_none());
    assert!(engine
        .local_eclipse_circumstances(peak, 91.0, 0.0, 0.0)
        .is_err());
    assert!(engine.find_lunar_phases(peak, peak.add_days(-1.0)).is_err());
    assert!(engine.find_solar_eclipses(jd(f64::NAN), peak).is_err());
    assert!(matches!(
        engine.find_stations(Body::Pluto, peak, peak),
        Err(EphError::UnsupportedBody(Body::Pluto))
    ));
}

// https://eclipse.gsfc.nasa.gov/SEbeselm/SEbeselm2001/SE2026Aug12Tbeselm.html
#[test]
fn eight_besselian_elements_at_nasa_epoch() {
    let tt = jd(2461265.25); // 18:00 TT
    let ut = malik_eph_time::tt_to_ut1(tt);
    let e = Events::new(&Sky).solar_elements(ut).unwrap();
    close(e.x, 0.475593, 0.006);
    close(e.y, 0.771161, 0.003);
    close(e.d, 14.79667, 0.003);
    close(e.l1, 0.537954, 0.0001);
    close(e.l2, -0.008142, 0.0001);
    // Polynomial tabulated with Delta T = 0 for mu.
    let rotation = malik_eph_time::delta_t_seconds(ut) * 360.985647 / 86400.0;
    close(e.mu, 88.74776 - rotation, 0.008);
    close(e.tan_f1, 0.0046141, 0.0000005);
    close(e.tan_f2, 0.0045911, 0.0000005);
}

#[test]
fn eclipse_interval_selects_maximum_even_without_syzygy() {
    let engine = Events::new(&Sky);
    let start = jd(2461264.5);
    let peak = engine
        .find_solar_eclipses(start, start.add_days(1.0))
        .unwrap()[0]
        .jd_max;
    let narrow = engine
        .find_solar_eclipses(peak.add_days(-0.0001), peak.add_days(0.0001))
        .unwrap();
    assert_eq!(narrow.len(), 1);
    close(narrow[0].jd_max.as_f64(), peak.as_f64(), 1e-8);
    assert!(engine
        .find_solar_eclipses(start, peak.add_days(-0.0001))
        .unwrap()
        .is_empty());
}

proptest::proptest! {
    #[test]
    fn brent_precision_for_wrapped_angles(
        target in -720.0_f64..720.0,
        t in 0.00001_f64..0.99999,
        speed in 0.001_f64..18.0,
        retrograde in proptest::bool::ANY
    ) {
        let v = if retrograde { -speed } else { speed };
        let f = |x:f64| {
            let dt = x-t;
            let lon = (target+v*dt*(1.0+dt*dt)).rem_euclid(360.0);
            Ok(wrap_deg_signed_180(lon-target))
        };
        let actual = solve::root(0.0,1.0,f).unwrap();
        proptest::prop_assert!((actual-t).abs()<1e-8);
    }
}

#[test]
fn packed_archive_matches_direct_search() {
    use malik_eph_format::{fit_chebyshev_segment, Encoding, MephReader, MephWriter};
    let mut writer = MephWriter::new(Sky.emrat());
    for body in [Body::Sun, Body::Moon, Body::EarthMoonBarycenter] {
        let segment = fit_chebyshev_segment(
            |t| Sky.state(body, jd(t)).unwrap().0.pos,
            body,
            QualityFlag::Analytical,
            2461263.0,
            2461267.0,
            1.0,
            12,
        )
        .unwrap();
        writer.add_segment(&segment, Encoding::Float64).unwrap();
    }
    let bytes = writer.finish().unwrap();
    let pack = MephReader::new(&bytes).unwrap();
    let (a, b) = (jd(2461264.5), jd(2461265.5));
    let event = Events::new(&pack).find_solar_eclipses(a, b).unwrap()[0];
    let direct = Events::new(&Sky).find_solar_eclipses(a, b).unwrap()[0];
    assert_eq!(event.kind, EclipseKind::Total);
    close(event.gamma, direct.gamma, 1e-8);
    close(event.jd_max.as_f64(), direct.jd_max.as_f64(), 1e-8);
    assert!(matches!(
        Events::new(&pack).find_solar_eclipses(a, b.add_days(10.0)),
        Err(EphError::OutOfRange { .. })
    ));
}

#[test]
fn full_year_rejects_non_eclipsing_syzygies() {
    use EclipseKind::*;
    let (a, b) = (jd(2459945.5), jd(2460310.5)); // 2023
    let engine = Events::new(&Sky);
    let kinds = |events: Vec<Eclipse>| events.into_iter().map(|e| e.kind).collect::<Vec<_>>();
    assert_eq!(
        kinds(engine.find_solar_eclipses(a, b).unwrap()),
        [Hybrid, Annular]
    );
    assert_eq!(
        kinds(engine.find_lunar_eclipses(a, b).unwrap()),
        [Penumbral, Partial]
    );
}

/// A short polar night near the June solstice. Both crossings occur
/// inside one 30-minute step and neither endpoint is below the horizon.
#[test]
fn grazing_midnight_sun() {
    let site = Observer {
        geolat_deg: 66.55,
        geolon_deg: 0.0,
        height_m: 0.0,
    };
    let engine = Events::new(&Sky);
    let midnight = jd(2460482.5);
    let events = engine
        .find_rise_set_transit(
            Body::Sun,
            midnight.add_days(-1.0 / 96.0),
            midnight.add_days(1.0 / 96.0),
            site,
            HorizonOptions::geometric(),
        )
        .unwrap();
    assert_eq!(
        events.iter().map(|ev| ev.kind).collect::<Vec<_>>(),
        [
            HorizonKind::Set,
            HorizonKind::LowerTransit,
            HorizonKind::Rise
        ]
    );
    assert!(events[1].altitude_deg < 0.0);
    for i in [0, 2] {
        close(events[i].altitude_deg, 0.0, 1e-7);
    }
}
