//! Earth rotation: ERA (IAU 2000), GMST (IAU 2006, Capitaine et al. 2003) and GAST.
//!
//! Strict scale separation: the rotation angle is always evaluated from **UT1**, while the
//! precession-dependent polynomial, the fundamental arguments and the complementary terms of
//! the equation of the equinoxes are evaluated from **TT**.

use core::f64::consts::TAU;

use malik_eph_core::{JulianDate, JD_J2000};

/// Arcseconds to radians.
const ARCSEC_TO_RAD: f64 = core::f64::consts::PI / 648_000.0;
/// Arcseconds in a full circle.
const TURNAS: f64 = 1_296_000.0;

#[inline]
fn wrap_tau(a: f64) -> f64 {
    let r = a.rem_euclid(TAU);
    if r >= TAU {
        0.0
    } else {
        r
    }
}

/// Earth Rotation Angle `θ = 2π(0.7790572732640 + 1.00273781191135448·Du)` in radians `[0, 2π)`.
///
/// `Du = JD(UT1) − 2451545.0`. Following the IAU ERA00 formulation, the `1·Du` turn term is
/// replaced by the day fractions of **both** parts of the date, `frac(high) + frac(low)`, taken
/// directly from the two-part JD (J2000.0 is an integer day, so whole turns drop out exactly);
/// only the small `0.00273…·Du` term uses the collapsed `Du`.
pub fn earth_rotation_angle_rad(jd_ut1: JulianDate) -> f64 {
    let (d1, d2) = (jd_ut1.high, jd_ut1.low);
    let frac = (d1 % 1.0) + (d2 % 1.0);
    let du = (d1 - JD_J2000) + d2;
    wrap_tau(TAU * (frac + 0.779_057_273_264_0 + 0.002_737_811_911_354_48 * du))
}

/// Greenwich Mean Sidereal Time (IAU 2006) in radians `[0, 2π)`.
///
/// `GMST = ERA(UT1) + (0.014506 + 4612.156534 t + 1.3915817 t² − 0.00000044 t³
///  − 0.000029956 t⁴ − 0.0000000368 t⁵)″`, with `t` in Julian centuries of TT since J2000.
pub fn gmst_rad(jd_ut1: JulianDate, jd_tt: JulianDate) -> f64 {
    let t = jd_tt.julian_centuries_j2000();
    let poly = 0.014_506
        + t * (4_612.156_534
            + t * (1.391_581_7
                + t * (-0.000_000_44 + t * (-0.000_029_956 + t * -0.000_000_036_8))));
    wrap_tau(earth_rotation_angle_rad(jd_ut1) + poly * ARCSEC_TO_RAD)
}

/// GMST in degrees `[0, 360)`.
#[inline]
pub fn gmst_deg(jd_ut1: JulianDate, jd_tt: JulianDate) -> f64 {
    gmst_rad(jd_ut1, jd_tt).to_degrees()
}

/// Delaunay fundamental arguments `(l, l', F, D, Ω)` in radians (IERS Conventions 2003, Simon et al. 1994).
fn fundamental_arguments(t: f64) -> [f64; 5] {
    let arg = |c: [f64; 5]| -> f64 {
        let s = c[0] + t * (c[1] + t * (c[2] + t * (c[3] + t * c[4])));
        (s % TURNAS) * ARCSEC_TO_RAD
    };
    [
        arg([
            485_868.249_036,
            1_717_915_923.217_8,
            31.879_2,
            0.051_635,
            -0.000_244_70,
        ]),
        arg([
            1_287_104.793_048,
            129_596_581.048_1,
            -0.553_2,
            0.000_136,
            -0.000_011_49,
        ]),
        arg([
            335_779.526_232,
            1_739_527_262.847_8,
            -12.751_2,
            -0.001_037,
            0.000_004_17,
        ]),
        arg([
            1_072_260.703_692,
            1_602_961_601.209_0,
            -6.370_6,
            0.006_593,
            -0.000_031_69,
        ]),
        arg([
            450_160.398_036,
            -6_962_890.543_1,
            7.472_2,
            0.007_702,
            -0.000_059_39,
        ]),
    ]
}

/// Complementary-terms series (IERS 2003): multipliers of `(l, l', F, D, Ω)`, sine and cosine
/// coefficients in arcseconds.
/// Luni-solar terms down to 0.14 µas are kept (omitted planetary terms are < 0.1 µas each).
const CT_T0: [([i8; 5], f64, f64); 25] = [
    ([0, 0, 0, 0, 1], 2_640.96e-6, -0.39e-6),
    ([0, 0, 0, 0, 2], 63.52e-6, -0.02e-6),
    ([0, 0, 2, -2, 3], 11.75e-6, 0.01e-6),
    ([0, 0, 2, -2, 1], 11.21e-6, 0.01e-6),
    ([0, 0, 2, -2, 2], -4.55e-6, 0.00),
    ([0, 0, 2, 0, 3], 2.02e-6, 0.00),
    ([0, 0, 2, 0, 1], 1.98e-6, 0.00),
    ([0, 0, 0, 0, 3], -1.72e-6, 0.00),
    ([0, 1, 0, 0, 1], -1.41e-6, -0.01e-6),
    ([0, 1, 0, 0, -1], -1.26e-6, -0.01e-6),
    ([1, 0, 0, 0, -1], -0.63e-6, 0.00),
    ([1, 0, 0, 0, 1], -0.63e-6, 0.00),
    ([0, 1, 2, -2, 3], 0.46e-6, 0.00),
    ([0, 1, 2, -2, 1], 0.45e-6, 0.00),
    ([0, 0, 4, -4, 4], 0.36e-6, 0.00),
    ([0, 0, 2, 0, 0], 0.32e-6, 0.00),
    ([0, 0, 2, 0, 2], 0.28e-6, 0.00),
    ([1, 0, 2, 0, 3], 0.27e-6, 0.00),
    ([1, 0, 2, 0, 1], 0.26e-6, 0.00),
    ([0, 0, 2, -2, 0], -0.21e-6, 0.00),
    ([0, 1, -2, 2, -3], 0.19e-6, 0.00),
    ([0, 1, -2, 2, -1], 0.18e-6, 0.00),
    ([0, 0, 0, 2, 0], 0.15e-6, 0.00),
    ([1, 0, 0, -2, 1], 0.14e-6, 0.00),
    ([1, 0, 0, -2, -1], 0.14e-6, 0.00),
];

/// Complementary terms of the equation of the equinoxes (radians), evaluated in TT.
pub fn equation_of_equinoxes_complementary_rad(jd_tt: JulianDate) -> f64 {
    let t = jd_tt.julian_centuries_j2000();
    let fa = fundamental_arguments(t);
    let arg_of = |m: &[i8; 5]| -> f64 {
        m.iter()
            .zip(fa.iter())
            .map(|(&k, &a)| f64::from(k) * a)
            .sum()
    };
    let s0: f64 = CT_T0
        .iter()
        .map(|(m, s, c)| {
            let a = arg_of(m);
            s * a.sin() + c * a.cos()
        })
        .sum();
    let s1 = -0.87e-6 * fa[4].sin();
    (s0 + s1 * t) * ARCSEC_TO_RAD
}

/// Equation of the equinoxes (IAU 2000) `Δψ·cos ε_A + CT` in radians.
///
/// `mean_obliquity_rad` must be the **mean** obliquity of date `ε_A` (IAU 2006, TT), as in the
/// IAU 2000 definition of the equation of the equinoxes; passing the true obliquity
/// `ε_A + Δε` changes the result by `Δψ·sin ε·Δε` (≲ 1e-10 rad).
#[inline]
pub fn equation_of_equinoxes_rad(
    jd_tt: JulianDate,
    nutation_dpsi_rad: f64,
    mean_obliquity_rad: f64,
) -> f64 {
    nutation_dpsi_rad * mean_obliquity_rad.cos() + equation_of_equinoxes_complementary_rad(jd_tt)
}

/// Greenwich Apparent Sidereal Time in radians `[0, 2π)`: GMST(UT1, TT) + equation of the equinoxes.
///
/// `nutation_dpsi_rad` is the nutation in longitude and `mean_obliquity_rad` the **mean**
/// obliquity of date `ε_A` (TT), which the IAU 2000 equation of the equinoxes multiplies by
/// `cos ε_A` (see [`equation_of_equinoxes_rad`]).
pub fn gast_rad(
    jd_ut1: JulianDate,
    jd_tt: JulianDate,
    nutation_dpsi_rad: f64,
    mean_obliquity_rad: f64,
) -> f64 {
    wrap_tau(
        gmst_rad(jd_ut1, jd_tt)
            + equation_of_equinoxes_rad(jd_tt, nutation_dpsi_rad, mean_obliquity_rad),
    )
}

/// Greenwich Apparent Sidereal Time in degrees `[0, 360)` (`mean_obliquity_rad` as in [`gast_rad`]).
#[inline]
pub fn gast_deg(
    jd_ut1: JulianDate,
    jd_tt: JulianDate,
    nutation_dpsi_rad: f64,
    mean_obliquity_rad: f64,
) -> f64 {
    malik_eph_core::wrap_deg_360(
        gast_rad(jd_ut1, jd_tt, nutation_dpsi_rad, mean_obliquity_rad).to_degrees(),
    )
}

#[cfg(test)]
// SOFA reference vectors are kept digit-for-digit as published.
#[allow(clippy::excessive_precision)]
mod tests {
    use super::*;

    // Reference values: IAU SOFA validation suite (published test vectors).
    const MJD0: f64 = 2_400_000.5;

    #[test]
    fn era_sofa_vector() {
        let era = earth_rotation_angle_rad(JulianDate::new(MJD0, 54_388.0));
        assert!((era - 0.402_283_724_002_815_810_2).abs() < 1e-12, "{era}");
    }

    #[test]
    fn era_at_j2000() {
        let era = earth_rotation_angle_rad(JulianDate::new(JD_J2000, 0.0));
        assert!((era - TAU * 0.779_057_273_264_0).abs() < 1e-14);
        // One UT1 day later ERA has advanced by 2π·1.00273781191135448.
        let e2 = earth_rotation_angle_rad(JulianDate::new(JD_J2000 + 1.0, 0.0));
        let adv = (e2 - era).rem_euclid(TAU);
        assert!((adv - TAU * 0.002_737_811_911_354_48).abs() < 1e-12);
    }

    #[test]
    fn era_independent_of_two_part_split() {
        let reference = earth_rotation_angle_rad(JulianDate::new(MJD0, 54_388.0));
        for (hi, lo) in [
            (2_454_388.5, 0.0),
            (2_454_388.0, 0.5),
            (2_454_389.0, -0.5),
            (0.5, 2_454_388.0),
            (JD_J2000, 2_454_388.5 - JD_J2000),
        ] {
            let era = earth_rotation_angle_rad(JulianDate::new(hi, lo));
            let d =
                (era - reference + core::f64::consts::PI).rem_euclid(TAU) - core::f64::consts::PI;
            assert!(d.abs() < 1e-12, "({hi}, {lo}) -> {era} vs {reference}");
        }
        // A 1 µs UT1 step in the low part is resolved (≈ 7.29e-11 rad).
        let a = earth_rotation_angle_rad(JulianDate::new(2_454_388.5, 0.0));
        let b = earth_rotation_angle_rad(JulianDate::new(2_454_388.5, 1e-6 / 86_400.0));
        let step = b - a;
        assert!((step - 7.292_115e-11).abs() < 1e-14, "{step}");
    }

    #[test]
    fn complementary_terms_table_entries() {
        // IERS 2003 eect00: +0.28 µas·sin(2F + 2Ω) and +0.15 µas·sin(2D).
        assert!(CT_T0
            .iter()
            .any(|&(m, s, c)| m == [0, 0, 2, 0, 2] && s == 0.28e-6 && c == 0.0));
        assert!(CT_T0
            .iter()
            .any(|&(m, s, c)| m == [0, 0, 0, 2, 0] && s == 0.15e-6 && c == 0.0));
        assert!(!CT_T0.iter().any(|&(m, ..)| m == [0, 0, 2, 2, 2]));
    }

    #[test]
    fn gmst06_sofa_vector() {
        let jd = JulianDate::new(MJD0, 53_736.0);
        let g = gmst_rad(jd, jd);
        assert!((g - 1.754_174_971_870_091_203).abs() < 1e-12, "{g}");
    }

    #[test]
    fn gmst_at_j2000_degrees() {
        let jd = JulianDate::new(JD_J2000, 0.0);
        // ERA(J2000) = 360°·0.7790572732640 plus the 0.014506″ IAU 2006 constant term.
        let expected = 360.0 * 0.779_057_273_264_0 + 0.014_506 / 3600.0;
        assert!((gmst_deg(jd, jd) - expected).abs() < 1e-10);
    }

    #[test]
    fn ut1_and_tt_are_separate() {
        let ut1 = JulianDate::new(MJD0, 53_736.0);
        let tt = ut1.add_days(65.0 / 86_400.0);
        let a = gmst_rad(ut1, ut1);
        let b = gmst_rad(ut1, tt);
        // TT only enters the slow polynomial: a 65 s shift changes GMST by ~ 4.6e-10 rad.
        assert!((a - b).abs() < 1e-9);
        assert!(a != b);
        // UT1 drives rotation: 65 s shift changes GMST by ~ 4.7e-3 rad.
        let c = gmst_rad(tt, tt);
        assert!((c - a).abs() > 4e-3);
    }

    #[test]
    fn complementary_terms_sofa_vector() {
        let ct = equation_of_equinoxes_complementary_rad(JulianDate::new(MJD0, 53_736.0));
        assert!((ct - 0.204_608_500_488_512_526_4e-8).abs() < 2e-11, "{ct}");
    }

    #[test]
    fn equation_of_equinoxes_sofa_vector() {
        let ee = equation_of_equinoxes_rad(
            JulianDate::new(MJD0, 53_736.0),
            -0.963_090_910_711_558_239_3e-5,
            0.409_078_976_335_650_990_0,
        );
        assert!(
            (ee - (-0.883_419_323_536_796_547_9e-5)).abs() < 2e-11,
            "{ee}"
        );
    }

    #[test]
    fn gast_is_gmst_plus_ee_and_wrapped() {
        let jd = JulianDate::new(MJD0, 53_736.0);
        let dpsi = -0.963_090_910_711_558_239_3e-5;
        let eps = 0.409_078_976_335_650_990_0;
        let gast = gast_rad(jd, jd, dpsi, eps);
        let expected = gmst_rad(jd, jd) + equation_of_equinoxes_rad(jd, dpsi, eps);
        assert!((gast - expected).abs() < 1e-15);
        // SOFA iauGst06a for this epoch is 1.754166137675019159 (full IAU 2000A nutation).
        assert!((gast - 1.754_166_137_675_019_159).abs() < 1e-9, "{gast}");
        let deg = gast_deg(jd, jd, dpsi, eps);
        assert!((0.0..360.0).contains(&deg));
        assert!((deg - gast.to_degrees()).abs() < 1e-12);
    }
}
