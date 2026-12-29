//! Long-term precession of Vondrák, Capitaine & Wallace (2011), *A&A* 534, A22
//! ("New precession expressions, valid for long time intervals"), with the erratum of
//! *A&A* 541, C1 (2012).
//!
//! The ecliptic pole (`P_A`, `Q_A`) and the equator pole (`X_A`, `Y_A`), referred to the mean
//! equator and equinox of J2000.0, are each modelled by a cubic polynomial plus 8 (ecliptic) /
//! 14 (equator) long-period terms. Accuracy: a few mas around J2000 (consistent with IAU 2006
//! P03 there) and a few arcseconds over historical times. At ±200 000 years
//! the authors estimate errors below one degree (Sect. 6.5).
//!
//! The coefficients below are the published tables of the paper (scientific specification).

use malik_eph_core::{JulianDate, Mat3, Vec3};

use crate::frames::{centuries_tt, ARCSEC_TO_RAD, OBLIQUITY_J2000_RAD};

const TWO_PI: f64 = core::f64::consts::TAU;

/// Ecliptic pole polynomials `P_A`, `Q_A` (arcsec; coefficients of `T^0..T^3`).
const PQ_POL: [[f64; 4]; 2] = [
    [5_851.607_687, -0.118_900_0, -0.000_289_13, 0.000_000_101],
    [-1_600.886_300, 1.168_981_8, -0.000_000_20, -0.000_000_437],
];

/// Ecliptic pole periodic terms: `(period [centuries], C_P, C_Q, S_P, S_Q)` (arcsec).
const PQ_PER: [[f64; 5]; 8] = [
    [
        708.15,
        -5_486.751_211,
        -684.661_560,
        667.666_730,
        -5_523.863_691,
    ],
    [
        2_309.00,
        -17.127_623,
        2_446.283_880,
        -2_354.886_252,
        -549.747_450,
    ],
    [
        1_620.00,
        -617.517_403,
        399.671_049,
        -428.152_441,
        -310.998_056,
    ],
    [492.20, 413.442_940, -356.652_376, 376.202_861, 421.535_876],
    [1_183.00, 78.614_193, -186.387_003, 184.778_874, -36.776_172],
    [
        622.00,
        -180.732_815,
        -316.800_070,
        335.321_713,
        -145.278_396,
    ],
    [882.00, -87.676_083, 198.296_701, -185.138_669, -34.744_450],
    [547.00, 46.140_315, 101.135_679, -120.972_830, 22.885_731],
];

/// Equator pole polynomials `X_A`, `Y_A` (arcsec; coefficients of `T^0..T^3`).
const XY_POL: [[f64; 4]; 2] = [
    [5_453.282_155, 0.425_284_1, -0.000_371_73, -0.000_000_152],
    [-73_750.930_350, -0.767_545_2, -0.000_187_25, 0.000_000_231],
];

/// Equator pole periodic terms: `(period [centuries], C_X, C_Y, S_X, S_Y)` (arcsec).
const XY_PER: [[f64; 5]; 14] = [
    [
        256.75,
        -819.940_624,
        75_004.344_875,
        81_491.287_984,
        1_558.515_853,
    ],
    [
        708.15,
        -8_444.676_815,
        624.033_993,
        787.163_481,
        7_774.939_698,
    ],
    [
        274.20,
        2_600.009_459,
        1_251.136_893,
        1_251.296_102,
        -2_219.534_038,
    ],
    [
        241.45,
        2_755.175_630,
        -1_102.212_834,
        -1_257.950_837,
        -2_523.969_396,
    ],
    [
        2_309.00,
        -167.659_835,
        -2_660.664_980,
        -2_966.799_730,
        247.850_422,
    ],
    [492.20, 871.855_056, 699.291_817, 639.744_522, -846.485_643],
    [396.10, 44.769_698, 153.167_220, 131.600_209, -1_393.124_055],
    [
        288.90,
        -512.313_065,
        -950.865_637,
        -445.040_117,
        368.526_116,
    ],
    [231.10, -819.415_595, 499.754_645, 584.522_874, 749.045_012],
    [
        1_610.00,
        -538.071_099,
        -145.188_210,
        -89.756_563,
        444.704_518,
    ],
    [620.00, -189.793_622, 558.116_553, 524.429_630, 235.934_465],
    [157.87, -402.922_932, -23.923_029, -13.549_067, 374.049_623],
    [
        220.30,
        179.516_345,
        -165.405_086,
        -210.157_124,
        -171.330_180,
    ],
    [1_200.00, -9.814_756, 9.344_131, -44.919_798, -22.899_655],
];

#[inline]
fn cubic(t: f64, c: &[f64; 4]) -> f64 {
    ((c[3] * t + c[2]) * t + c[1]) * t + c[0]
}

/// `(a, b)` in radians from polynomial + periodic series at `t` Julian centuries.
fn series<const N: usize>(t: f64, pol: &[[f64; 4]; 2], per: &[[f64; 5]; N]) -> (f64, f64) {
    let mut a = cubic(t, &pol[0]);
    let mut b = cubic(t, &pol[1]);
    let w = TWO_PI * t;
    for row in per {
        let (s, c) = (w / row[0]).sin_cos();
        a += c * row[1] + s * row[3];
        b += c * row[2] + s * row[4];
    }
    (a * ARCSEC_TO_RAD, b * ARCSEC_TO_RAD)
}

/// Unit vector of the mean ecliptic pole of date, in the J2000.0 mean equatorial frame.
pub fn ltp_ecliptic_pole_t(t: f64) -> Vec3 {
    let (p, q) = series(t, &PQ_POL, &PQ_PER);
    let z = (1.0 - p * p - q * q).max(0.0).sqrt();
    let (s, c) = OBLIQUITY_J2000_RAD.sin_cos();
    Vec3::new(p, -q * c - z * s, -q * s + z * c)
}

/// Unit vector of the mean equator pole (CIP mean pole) of date, J2000.0 mean equatorial frame.
pub fn ltp_equator_pole_t(t: f64) -> Vec3 {
    let (x, y) = series(t, &XY_POL, &XY_PER);
    let w = (1.0 - x * x - y * y).max(0.0).sqrt();
    Vec3::new(x, y, w)
}

/// Long-term precession matrix at `t` Julian centuries (TT) from J2000.0:
/// mean equator and equinox of J2000.0 -> mean equator and equinox of date.
pub fn ltp_precession_matrix_t(t: f64) -> Mat3 {
    let peqr = ltp_equator_pole_t(t);
    let pecl = ltp_ecliptic_pole_t(t);
    // Equinox: ascending node of the ecliptic on the equator.
    let eqx = peqr.cross(pecl).normalized();
    let mid = peqr.cross(eqx);
    Mat3 {
        m: [
            [eqx.x, eqx.y, eqx.z],
            [mid.x, mid.y, mid.z],
            [peqr.x, peqr.y, peqr.z],
        ],
    }
}

/// Long-term precession matrix (Vondrák et al. 2011) at `jd_tt` (TT).
pub fn ltp_precession_matrix(jd_tt: JulianDate) -> Mat3 {
    ltp_precession_matrix_t(centuries_tt(jd_tt))
}

/// Long-term mean obliquity of date (rad): angle between the LTP equator and ecliptic poles.
pub fn ltp_mean_obliquity_rad(jd_tt: JulianDate) -> f64 {
    let t = centuries_tt(jd_tt);
    let pe = ltp_equator_pole_t(t);
    let pc = ltp_ecliptic_pole_t(t);
    pe.cross(pc).norm().atan2(pe.dot(pc))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::frames::{
        long_term_precession_weight, mean_obliquity_long_term_rad, mean_obliquity_rad,
        precession_matrix, precession_matrix_long_term,
    };
    use malik_eph_core::JD_J2000;

    const MAS: f64 = 1e-3 * ARCSEC_TO_RAD;

    fn jd(t: f64) -> JulianDate {
        JulianDate::new(JD_J2000 + 36_525.0 * t, 0.0)
    }

    fn max_diff(a: Mat3, b: Mat3) -> f64 {
        let mut d: f64 = 0.0;
        for i in 0..3 {
            for j in 0..3 {
                d = d.max((a.m[i][j] - b.m[i][j]).abs());
            }
        }
        d
    }

    #[test]
    fn published_precession_matrix() {
        // Vondrák et al. (2011), Appendix A.5 (1375 BCE). Rebuild A.3 from A.1/A.2
        // after adding the 2012 erratum to Q_A: +0.000630″ cos(2πT/882).
        let expected = Mat3 {
            m: [
                [
                    0.684_733_909_271_266_4,
                    0.666_477_936_491_748,
                    0.294_867_145_785_675_1,
                ],
                [
                    -0.666_694_822_433_781_2,
                    0.736_256_364_537_221_1,
                    -0.115_950_762_905_741_3,
                ],
                [
                    -0.294_376_437_973_690_3,
                    -0.117_190_980_233_702_58,
                    0.948_477_088_240_820_9,
                ],
            ],
        };
        let p = precession_matrix_long_term(JulianDate::from_f64(1_219_339.078));
        let d = max_diff(p, expected);
        assert!(d < 1e-13, "{d:e}");
    }

    #[test]
    fn ltp_matches_p03_near_j2000() {
        // Published LTP vs IAU 2006: identical at J2000, a few mas within ±5 centuries.
        for (t, tol_mas) in [
            (0.0, 0.01),
            (-1.0, 1.0),
            (1.0, 1.0),
            (-2.0, 2.5),
            (2.0, 2.5),
        ] {
            let d = max_diff(precession_matrix(jd(t)), ltp_precession_matrix(jd(t)));
            assert!(d < tol_mas * MAS, "T={t}: {} mas", d / MAS);
            let de = (mean_obliquity_rad(jd(t)) - ltp_mean_obliquity_rad(jd(t))).abs();
            assert!(de < tol_mas * MAS, "T={t}: obliquity {} mas", de / MAS);
        }
        for t in [-5.0, 5.0] {
            let d = max_diff(precession_matrix(jd(t)), ltp_precession_matrix(jd(t)));
            assert!(d < 10.0 * MAS, "T={t}: {} mas", d / MAS);
        }
    }

    #[test]
    fn ltp_obliquity_and_pole_sanity() {
        // Obliquity at J2000 = 84381.406″; −4000 CE ≈ 24.1°.
        let e0 = ltp_mean_obliquity_rad(jd(0.0));
        assert!((e0 - OBLIQUITY_J2000_RAD).abs() < 0.01 * MAS);
        let e = ltp_mean_obliquity_rad(jd(-60.0)).to_degrees();
        assert!((24.0..24.2).contains(&e), "{e}");
        // Orthonormal precession matrix everywhere, ±2000 centuries.
        for t in [-2000.0, -60.0, 0.0, 60.0, 2000.0] {
            let p = ltp_precession_matrix(jd(t));
            assert!(max_diff(p.mul_mat(p.transpose()), Mat3::IDENTITY) < 1e-15);
        }
        // General precession ≈ 50.29″/yr: one century moves the equinox ≈ 5029″ in longitude.
        let p = ltp_precession_matrix(jd(1.0));
        let pole = ltp_ecliptic_pole_t(0.0);
        // J2000 equinox expressed in the frame of date, then rotated to the ecliptic of date.
        let x = p.mul_vec(Vec3::new(1.0, 0.0, 0.0));
        let eps = ltp_mean_obliquity_rad(jd(1.0));
        let ye = x.y * eps.cos() + x.z * eps.sin();
        let lon = ye.atan2(x.x) / ARCSEC_TO_RAD;
        assert!((lon - 5028.8).abs() < 2.0, "{lon}");
        assert!(pole.norm() > 0.999_999_999);
    }

    #[test]
    fn long_term_switch_is_p03_inside_and_ltp_outside() {
        for t in [-4.0, -1.0, 0.0, 0.27, 3.99, 4.0] {
            assert_eq!(precession_matrix_long_term(jd(t)), precession_matrix(jd(t)));
            assert_eq!(
                mean_obliquity_long_term_rad(jd(t)),
                mean_obliquity_rad(jd(t))
            );
            assert_eq!(long_term_precession_weight(jd(t)), 0.0);
        }
        for t in [-60.0, -5.0, 5.0, 40.0] {
            assert_eq!(
                precession_matrix_long_term(jd(t)),
                ltp_precession_matrix(jd(t))
            );
            assert_eq!(long_term_precession_weight(jd(t)), 1.0);
        }
    }

    #[test]
    fn long_term_blend_is_continuous_and_orthonormal() {
        let h = 1e-9;
        for edge in [-5.0, -4.0, 4.0, 5.0] {
            // Across 2h, physical precession alone moves ~0.010 mas. Compare each side
            // to the continuation of the endpoint model at the same instant.
            for date in [jd(edge - h), jd(edge), jd(edge + h)] {
                let (p, eps) = if edge.abs() == 5.0 {
                    (ltp_precession_matrix(date), ltp_mean_obliquity_rad(date))
                } else {
                    (precession_matrix(date), mean_obliquity_rad(date))
                };
                let d = max_diff(precession_matrix_long_term(date), p);
                assert!(d < 0.001 * MAS, "edge {edge}: {} mas", d / MAS);
                assert!((mean_obliquity_long_term_rad(date) - eps).abs() < 0.001 * MAS);
            }
        }
        for k in 0..=20 {
            let t = 4.0 + 0.05 * f64::from(k);
            for s in [-1.0, 1.0] {
                let m = precession_matrix_long_term(jd(s * t));
                assert!(max_diff(m.mul_mat(m.transpose()), Mat3::IDENTITY) < 1e-15);
                // Always between the two models (they differ by < 10 mas here).
                let p03 = precession_matrix(jd(s * t));
                assert!(max_diff(m, p03) < 10.0 * MAS);
            }
        }
    }
}
