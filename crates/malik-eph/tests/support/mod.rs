//! Synthetic, coplanar geocentric sky. At J2000 both luminaries pass
//! longitude zero, their relative rate is 12 degrees/day. Mars reverses.
use malik_eph::{
    core::{Vec3, EMRAT_DE441, JD_J2000},
    format::{fit_chebyshev_segment, Encoding, MephWriter},
    Body, QualityFlag,
};

pub fn pack(bodies: &[Body], encoding: Encoding) -> Vec<u8> {
    let mut writer = MephWriter::new(EMRAT_DE441);
    for &body in bodies {
        let segment = fit_chebyshev_segment(
            |jd| {
                let t = jd - JD_J2000;
                let (lon, r) = match body {
                    Body::Sun => (t, 1.0),
                    Body::Moon => (13.0 * t, 0.0025),
                    Body::EarthMoonBarycenter => (13.0 * t, 0.0025 / (1.0 + EMRAT_DE441)),
                    Body::Mars => (75.0 - 0.1 * t * t, 1.5),
                    _ => unreachable!(),
                };
                let (s, c) = lon.to_radians().sin_cos();
                let (se, ce) = 23.44_f64.to_radians().sin_cos();
                Vec3::new(r * c, r * s * ce, r * s * se)
            },
            body,
            QualityFlag::NumericalIntegration,
            JD_J2000 - 20.0,
            JD_J2000 + 20.0,
            4.0,
            12,
        )
        .unwrap();
        writer.add_segment(&segment, encoding).unwrap();
    }
    writer.finish().unwrap()
}

pub fn sky() -> Vec<u8> {
    pack(
        &[Body::Sun, Body::Moon, Body::EarthMoonBarycenter, Body::Mars],
        Encoding::Float64,
    )
}
