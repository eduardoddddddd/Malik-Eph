use malik_eph_core::{
    Body, EphError, JulianDate, QualityFlag, Vec3, EMRAT_DE441, GM_SUN_AU3_PER_DAY2, JD_J2000,
};
use malik_eph_format::{
    fit_chebyshev_segment, Encoding, EphemerisArchive, MephReader, MephWriter, MAGIC,
};
use proptest::prelude::*;

/// Synthetic two-body heliocentric orbit with exact position, velocity and acceleration.
#[derive(Debug, Clone, Copy)]
struct Kepler {
    a: f64,
    e: f64,
    inc: f64,
    node: f64,
    peri: f64,
    m0: f64,
}

impl Kepler {
    fn mean_motion(&self) -> f64 {
        (GM_SUN_AU3_PER_DAY2 / (self.a * self.a * self.a)).sqrt()
    }

    fn rotate(&self, v: Vec3) -> Vec3 {
        let (so, co) = self.node.sin_cos();
        let (si, ci) = self.inc.sin_cos();
        let (sw, cw) = self.peri.sin_cos();
        let x1 = cw * v.x - sw * v.y;
        let y1 = sw * v.x + cw * v.y;
        let y2 = ci * y1;
        let z2 = si * y1;
        Vec3::new(co * x1 - so * y2, so * x1 + co * y2, z2)
    }

    /// Returns (pos, vel, acc) at `jd`.
    fn state(&self, jd: f64) -> (Vec3, Vec3, Vec3) {
        let n = self.mean_motion();
        let m = self.m0 + n * (jd - JD_J2000);
        let mut ea = m;
        for _ in 0..50 {
            let d = (ea - self.e * ea.sin() - m) / (1.0 - self.e * ea.cos());
            ea -= d;
            if d.abs() < 1e-16 {
                break;
            }
        }
        let (se, ce) = ea.sin_cos();
        let b = self.a * (1.0 - self.e * self.e).sqrt();
        let edot = n / (1.0 - self.e * ce);
        let pos = self.rotate(Vec3::new(self.a * (ce - self.e), b * se, 0.0));
        let vel = self.rotate(Vec3::new(-self.a * se * edot, b * ce * edot, 0.0));
        let r = pos.norm();
        let acc = pos * (-GM_SUN_AU3_PER_DAY2 / (r * r * r));
        (pos, vel, acc)
    }
}

const EARTH_LIKE: Kepler = Kepler {
    a: 1.000_001,
    e: 0.0167,
    inc: 0.4091,
    node: 0.0,
    peri: 1.796,
    m0: 6.24,
};

fn max_err(a: Vec3, b: Vec3) -> f64 {
    let d = a - b;
    d.x.abs().max(d.y.abs()).max(d.z.abs())
}

fn pack(
    orbit: Kepler,
    body: Body,
    quality: QualityFlag,
    start: f64,
    end: f64,
    enc: Encoding,
) -> Vec<u8> {
    let seg =
        fit_chebyshev_segment(|jd| orbit.state(jd).0, body, quality, start, end, 8.0, 10).unwrap();
    let mut w = MephWriter::new(EMRAT_DE441);
    w.add_segment(&seg, enc).unwrap();
    w.finish().unwrap()
}

fn check_orbit(orbit: Kepler, enc: Encoding, samples: usize) -> (f64, f64, f64) {
    let start = JD_J2000 - 200.0;
    let end = JD_J2000 + 200.0;
    let bytes = pack(
        orbit,
        Body::Mars,
        QualityFlag::Observational,
        start,
        end,
        enc,
    );
    let r = MephReader::new(&bytes).unwrap();
    let (mut ep, mut ev, mut ea) = (0.0_f64, 0.0_f64, 0.0_f64);
    for i in 0..=samples {
        let jd = start + (end - start) * i as f64 / samples as f64;
        let (sv, q) = r.state(Body::Mars, JulianDate::from_f64(jd)).unwrap();
        assert_eq!(q, QualityFlag::Observational);
        let (p, v, a) = orbit.state(jd);
        ep = ep.max(max_err(sv.pos, p));
        ev = ev.max(max_err(sv.vel, v));
        ea = ea.max(max_err(sv.acc, a));
    }
    (ep, ev, ea)
}

#[test]
fn float64_keplerian_roundtrip() {
    let (ep, ev, ea) = check_orbit(EARTH_LIKE, Encoding::Float64, 4001);
    assert!(ep < 1e-10, "pos err {ep:e}");
    assert!(ev < 1e-10, "vel err {ev:e}");
    assert!(ea < 1e-9, "acc err {ea:e}");
}

#[test]
fn quantized_keplerian_roundtrip_and_size() {
    let (ep, ev, ea) = check_orbit(EARTH_LIKE, Encoding::QuantizedI32, 4001);
    assert!(ep < 1e-10, "pos err {ep:e}");
    assert!(ev < 1e-10, "vel err {ev:e}");
    assert!(ea < 1e-9, "acc err {ea:e}");

    let s = JD_J2000;
    let f = pack(
        EARTH_LIKE,
        Body::Earth,
        QualityFlag::Observational,
        s,
        s + 800.0,
        Encoding::Float64,
    );
    let q = pack(
        EARTH_LIKE,
        Body::Earth,
        QualityFlag::Observational,
        s,
        s + 800.0,
        Encoding::QuantizedI32,
    );
    assert!(
        (q.len() as f64) < 0.6 * f.len() as f64,
        "{} vs {}",
        q.len(),
        f.len()
    );
}

#[test]
fn writer_is_deterministic_and_header_is_consistent() {
    let s = JD_J2000;
    let a = pack(
        EARTH_LIKE,
        Body::Venus,
        QualityFlag::Observational,
        s,
        s + 64.0,
        Encoding::Float64,
    );
    let b = pack(
        EARTH_LIKE,
        Body::Venus,
        QualityFlag::Observational,
        s,
        s + 64.0,
        Encoding::Float64,
    );
    assert_eq!(a, b);
    assert_eq!(a[..4], MAGIC);
    let r = MephReader::new(&a).unwrap();
    assert_eq!(r.start_jd(), s);
    assert_eq!(r.end_jd(), s + 64.0);
    assert_eq!(r.emrat(), EMRAT_DE441);
    let seg = r.segments()[0];
    assert_eq!(seg.body, Body::Venus);
    assert_eq!(seg.granule_count, 8);
    assert_eq!(seg.degree, 10);
}

#[test]
fn corruption_is_detected() {
    let s = JD_J2000;
    let good = pack(
        EARTH_LIKE,
        Body::Mars,
        QualityFlag::Observational,
        s,
        s + 64.0,
        Encoding::QuantizedI32,
    );
    assert!(MephReader::new(&good).is_ok());

    for &at in &[0usize, 5, 20, 70, good.len() / 2, good.len() - 1] {
        let mut bad = good.clone();
        bad[at] ^= 0x01;
        assert!(
            matches!(MephReader::new(&bad), Err(EphError::CorruptArchive(_))),
            "flip at {at} not detected"
        );
    }
    assert!(matches!(
        MephReader::new(&good[..good.len() - 4]),
        Err(EphError::CorruptArchive(_))
    ));
    assert!(matches!(
        MephReader::new(&good[..10]),
        Err(EphError::CorruptArchive(_))
    ));
}

#[test]
fn errors_for_missing_body_and_out_of_range() {
    let s = JD_J2000;
    let bytes = pack(
        EARTH_LIKE,
        Body::Mars,
        QualityFlag::Observational,
        s,
        s + 64.0,
        Encoding::Float64,
    );
    let r = MephReader::new(&bytes).unwrap();
    assert_eq!(
        r.state(Body::Jupiter, JulianDate::from_f64(s)).unwrap_err(),
        EphError::UnsupportedBody(Body::Jupiter)
    );
    assert!(matches!(
        r.state(Body::Mars, JulianDate::from_f64(s + 65.0)),
        Err(EphError::OutOfRange { .. })
    ));
    // Segment endpoints are inclusive.
    assert!(r.state(Body::Mars, JulianDate::from_f64(s + 64.0)).is_ok());
    assert!(r.state(Body::Mars, JulianDate::from_f64(s)).is_ok());
}

#[test]
fn multi_pack_cascade() {
    let modern_orbit = EARTH_LIKE;
    let historic_orbit = Kepler {
        a: 1.5,
        ..EARTH_LIKE
    };
    let modern = pack(
        modern_orbit,
        Body::Mars,
        QualityFlag::Observational,
        JD_J2000 - 80.0,
        JD_J2000 + 80.0,
        Encoding::Float64,
    );

    // Historic pack: wider Mars range plus a Ceres segment, two segments in one file, built
    // from an integration with a different Earth/Moon mass ratio.
    const EMRAT_HISTORIC: f64 = 81.300_7;
    let mut w = MephWriter::new(EMRAT_HISTORIC);
    let hs = JD_J2000 - 400.0;
    let he = JD_J2000 + 400.0;
    let mars = fit_chebyshev_segment(
        |jd| historic_orbit.state(jd).0,
        Body::Mars,
        QualityFlag::NumericalIntegration,
        hs,
        he,
        8.0,
        10,
    )
    .unwrap();
    let ceres = fit_chebyshev_segment(
        |jd| historic_orbit.state(jd).0,
        Body::Ceres,
        QualityFlag::ChaoticExtrapolation,
        hs,
        he,
        16.0,
        12,
    )
    .unwrap();
    w.add_segment(&mars, Encoding::QuantizedI32).unwrap();
    w.add_segment(&ceres, Encoding::Float64).unwrap();
    let historic = w.finish().unwrap();

    let mut arch = EphemerisArchive::new();
    arch.push_bytes(&modern).unwrap();
    arch.push_bytes(&historic).unwrap();

    // Inside modern window: modern pack wins.
    let jd = JD_J2000 + 10.25;
    let (sv, q) = arch.state(Body::Mars, JulianDate::from_f64(jd)).unwrap();
    assert_eq!(q, QualityFlag::Observational);
    assert!(max_err(sv.pos, modern_orbit.state(jd).0) < 1e-10);
    assert_eq!(arch.resolve(Body::Mars, JulianDate::from_f64(jd)), Some(0));

    // Outside modern window: falls back to historic pack.
    let jd = JD_J2000 - 300.5;
    let (sv, q) = arch.state(Body::Mars, JulianDate::from_f64(jd)).unwrap();
    assert_eq!(q, QualityFlag::NumericalIntegration);
    assert!(max_err(sv.pos, historic_orbit.state(jd).0) < 1e-10);
    assert_eq!(arch.resolve(Body::Mars, JulianDate::from_f64(jd)), Some(1));

    // EMRAT follows the pack that served the request.
    let (_, _, em) = arch
        .state_with_emrat(Body::Mars, JulianDate::from_f64(JD_J2000 + 10.25))
        .unwrap();
    assert_eq!(em, EMRAT_DE441);
    let (sv2, q2, em) = arch
        .state_with_emrat(Body::Mars, JulianDate::from_f64(jd))
        .unwrap();
    assert_eq!(em, EMRAT_HISTORIC);
    assert_eq!(q2, q);
    assert_eq!(max_err(sv2.pos, sv.pos), 0.0);
    assert!(arch
        .state_with_emrat(Body::Pluto, JulianDate::from_f64(JD_J2000))
        .is_err());

    // Body only in the historic pack.
    let (_, q) = arch
        .state(Body::Ceres, JulianDate::from_f64(JD_J2000))
        .unwrap();
    assert_eq!(q, QualityFlag::ChaoticExtrapolation);

    // Errors aggregate over packs.
    match arch.state(Body::Mars, JulianDate::from_f64(JD_J2000 + 1000.0)) {
        Err(EphError::OutOfRange { min_jd, max_jd, .. }) => {
            assert_eq!(min_jd, hs);
            assert_eq!(max_jd, he);
        }
        other => panic!("unexpected {other:?}"),
    }
    assert_eq!(
        arch.state(Body::Pluto, JulianDate::from_f64(JD_J2000))
            .unwrap_err(),
        EphError::UnsupportedBody(Body::Pluto)
    );
}

#[test]
fn two_part_julian_date_precision() {
    let s = JD_J2000;
    let bytes = pack(
        EARTH_LIKE,
        Body::Mars,
        QualityFlag::Observational,
        s,
        s + 64.0,
        Encoding::Float64,
    );
    let r = MephReader::new(&bytes).unwrap();
    // A 1e-9 day (86 µs) step in the low part is below f64 resolution of a
    // single JD (~4.7e-10 d granularity) but must be resolved by the two-part path.
    let dt = 1e-9;
    let a = r
        .state(Body::Mars, JulianDate::new(s + 20.0, 0.25 + dt))
        .unwrap()
        .0;
    let b = r
        .state(Body::Mars, JulianDate::new(s + 20.0, 0.25))
        .unwrap()
        .0;
    let expected = b.vel * dt;
    let got = a.pos - b.pos;
    assert!(max_err(got, expected) < 1e-15, "{got:?} vs {expected:?}");
}

#[test]
fn writer_rejects_invalid_input() {
    let w = MephWriter::new(EMRAT_DE441);
    assert!(w.finish().is_err());
    let mut seg = fit_chebyshev_segment(
        |jd| EARTH_LIKE.state(jd).0,
        Body::Mars,
        QualityFlag::Observational,
        JD_J2000,
        JD_J2000 + 16.0,
        8.0,
        6,
    )
    .unwrap();
    seg.coeffs.pop();
    let mut w = MephWriter::new(EMRAT_DE441);
    assert!(w.add_segment(&seg, Encoding::Float64).is_err());
}

fn orbit_strategy() -> impl Strategy<Value = Kepler> {
    use std::f64::consts::TAU;
    (
        0.7f64..6.0,
        0.0f64..0.3,
        0.0f64..1.2,
        0.0f64..TAU,
        0.0f64..TAU,
        0.0f64..TAU,
    )
        .prop_map(|(a, e, inc, node, peri, m0)| Kepler {
            a,
            e,
            inc,
            node,
            peri,
            m0,
        })
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(48))]

    #[test]
    fn prop_keplerian_both_encodings(orbit in orbit_strategy(), offset in -150.0f64..150.0, frac in 0.0f64..1.0) {
        let start = JD_J2000 - 200.0;
        let end = JD_J2000 + 200.0;
        for enc in [Encoding::Float64, Encoding::QuantizedI32] {
            let bytes = pack(orbit, Body::Ceres, QualityFlag::NumericalIntegration, start, end, enc);
            let r = MephReader::new(&bytes).unwrap();
            for k in 0..16 {
                let jd = JulianDate::new(JD_J2000 + offset.trunc() + k as f64 * 3.0, frac);
                let (sv, q) = r.state(Body::Ceres, jd).unwrap();
                prop_assert_eq!(q, QualityFlag::NumericalIntegration);
                let (p, v, a) = orbit.state(jd.as_f64());
                prop_assert!(max_err(sv.pos, p) < 1e-10, "{:?} pos {:e}", enc, max_err(sv.pos, p));
                prop_assert!(max_err(sv.vel, v) < 1e-10, "{:?} vel {:e}", enc, max_err(sv.vel, v));
                prop_assert!(max_err(sv.acc, a) < 1e-9, "{:?} acc {:e}", enc, max_err(sv.acc, a));
            }
        }
    }

    #[test]
    fn prop_any_bit_flip_is_detected(byte in 0usize..4096, bit in 0u8..8) {
        let s = JD_J2000;
        let good = pack(EARTH_LIKE, Body::Mars, QualityFlag::Observational, s, s + 64.0, Encoding::QuantizedI32);
        let at = byte % good.len();
        let mut bad = good.clone();
        bad[at] ^= 1 << bit;
        prop_assert!(MephReader::new(&bad).is_err());
    }
}
