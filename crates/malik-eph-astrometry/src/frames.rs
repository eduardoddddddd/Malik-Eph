//! IAU 2006 celestial reference frame: Frame Bias, P03 precession, mean obliquity and the
//! combined ICRS -> true equator / true ecliptic of date rotations.
//!
//! Sources (public domain / IAU-IERS specifications):
//! - IAU 2006 Resolution B1, Capitaine, Wallace & Chapront (2003) "P03" precession.
//! - Hilton et al. (2006), Fukushima-Williams angle parameterization.
//! - IERS Conventions (2010), chapter 5 (frame bias offsets `ξ0`, `η0`, `dα0`).
//!
//! All rotation matrices use the frame-rotation convention of [`Mat3::rot_x`] /
//! [`Mat3::rot_z`] (a positive angle rotates the axes counter-clockwise).

use malik_eph_core::{JulianDate, Mat3};

use crate::nutation::{nutation_iau2000b, nutation_matrix};

/// Arcseconds to radians.
pub const ARCSEC_TO_RAD: f64 = core::f64::consts::PI / 648_000.0;

/// IAU 2006 mean obliquity at J2000.0 (`ε0 = 84381.406″`) in radians.
pub const OBLIQUITY_J2000_RAD: f64 = 84_381.406 * ARCSEC_TO_RAD;

/// Frame bias: ICRS pole offset `ξ0` (IERS 2010), arcsec.
pub const BIAS_XI0_ARCSEC: f64 = -0.016_617_0;
/// Frame bias: ICRS pole offset `η0` (IERS 2010), arcsec.
pub const BIAS_ETA0_ARCSEC: f64 = -0.006_819_2;
/// Frame bias: ICRS right-ascension origin offset `dα0` (IERS 2010), arcsec.
pub const BIAS_DA0_ARCSEC: f64 = -0.014_6;

#[inline]
fn poly(t: f64, c: &[f64]) -> f64 {
    c.iter().rev().fold(0.0, |acc, &k| acc * t + k)
}

/// Julian centuries of TT since J2000.0.
#[inline]
pub fn centuries_tt(jd_tt: JulianDate) -> f64 {
    jd_tt.julian_centuries_j2000()
}

/// Frame bias matrix `B` (ICRS -> mean equator and equinox of J2000.0):
/// `B = R1(−η0) · R2(ξ0) · R3(dα0)`.
pub fn frame_bias_matrix() -> Mat3 {
    Mat3::rot_x(-BIAS_ETA0_ARCSEC * ARCSEC_TO_RAD)
        .mul_mat(Mat3::rot_y(BIAS_XI0_ARCSEC * ARCSEC_TO_RAD))
        .mul_mat(Mat3::rot_z(BIAS_DA0_ARCSEC * ARCSEC_TO_RAD))
}

/// P03 mean obliquity of the ecliptic `ε_A(t)` in radians (IAU 2006).
pub fn mean_obliquity_rad(jd_tt: JulianDate) -> f64 {
    let t = centuries_tt(jd_tt);
    poly(
        t,
        &[
            84_381.406,
            -46.836_769,
            -0.000_183_1,
            0.002_003_40,
            -0.000_000_576,
            -0.000_000_043_4,
        ],
    ) * ARCSEC_TO_RAD
}

/// P03 equinox-based precession angles `(ψ_A, ω_A, χ_A)` in radians (Capitaine et al. 2003).
pub fn precession_angles_p03(jd_tt: JulianDate) -> (f64, f64, f64) {
    let t = centuries_tt(jd_tt);
    let psi_a = poly(
        t,
        &[
            0.0,
            5_038.481_507,
            -1.079_006_9,
            -0.001_140_45,
            0.000_132_851,
            -0.000_000_095_1,
        ],
    );
    let omega_a = poly(
        t,
        &[
            84_381.406,
            -0.025_754,
            0.051_262_3,
            -0.007_725_03,
            -0.000_000_467,
            0.000_000_333_7,
        ],
    );
    let chi_a = poly(
        t,
        &[
            0.0,
            10.556_403,
            -2.381_429_2,
            -0.001_211_97,
            0.000_170_663,
            -0.000_000_056_0,
        ],
    );
    (
        psi_a * ARCSEC_TO_RAD,
        omega_a * ARCSEC_TO_RAD,
        chi_a * ARCSEC_TO_RAD,
    )
}

/// Precession matrix `P(t)` (mean J2000.0 -> mean equator and equinox of date), P03:
/// `P = R3(χ_A) · R1(−ω_A) · R3(−ψ_A) · R1(ε0)`.
pub fn precession_matrix(jd_tt: JulianDate) -> Mat3 {
    let (psi_a, omega_a, chi_a) = precession_angles_p03(jd_tt);
    Mat3::rot_z(chi_a)
        .mul_mat(Mat3::rot_x(-omega_a))
        .mul_mat(Mat3::rot_z(-psi_a))
        .mul_mat(Mat3::rot_x(OBLIQUITY_J2000_RAD))
}

/// IAU 2006 Fukushima-Williams angles `(γ̄, φ̄, ψ̄, ε_A)` in radians (frame bias included).
pub fn fukushima_williams_angles(jd_tt: JulianDate) -> (f64, f64, f64, f64) {
    let t = centuries_tt(jd_tt);
    let gamb = poly(
        t,
        &[
            -0.052_928,
            10.556_378,
            0.493_204_4,
            -0.000_312_38,
            -0.000_002_788,
            0.000_000_026_0,
        ],
    );
    let phib = poly(
        t,
        &[
            84_381.412_819,
            -46.811_016,
            0.051_126_8,
            0.000_532_89,
            -0.000_000_440,
            -0.000_000_017_6,
        ],
    );
    let psib = poly(
        t,
        &[
            -0.041_775,
            5_038.481_484,
            1.558_417_5,
            -0.000_185_22,
            -0.000_026_452,
            -0.000_000_014_8,
        ],
    );
    (
        gamb * ARCSEC_TO_RAD,
        phib * ARCSEC_TO_RAD,
        psib * ARCSEC_TO_RAD,
        mean_obliquity_rad(jd_tt),
    )
}

/// Bias-precession(-nutation) matrix from Fukushima-Williams angles:
/// `R1(−(ε_A+Δε)) · R3(−(ψ̄+Δψ)) · R1(φ̄) · R3(γ̄)`. With `dpsi = deps = 0` this is `P · B`.
pub fn fw_matrix(jd_tt: JulianDate, dpsi_rad: f64, deps_rad: f64) -> Mat3 {
    let (gamb, phib, psib, eps_a) = fukushima_williams_angles(jd_tt);
    Mat3::rot_x(-(eps_a + deps_rad))
        .mul_mat(Mat3::rot_z(-(psib + dpsi_rad)))
        .mul_mat(Mat3::rot_x(phib))
        .mul_mat(Mat3::rot_z(gamb))
}

/// Complete Earth-orientation frame of date at one TT instant.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FrameOfDate {
    /// Nutation in longitude `Δψ` (rad).
    pub dpsi_rad: f64,
    /// Nutation in obliquity `Δε` (rad).
    pub deps_rad: f64,
    /// Mean obliquity `ε_A` (rad).
    pub mean_obliquity_rad: f64,
    /// True obliquity `ε = ε_A + Δε` (rad).
    pub true_obliquity_rad: f64,
    /// ICRS -> true equator and equinox of date (`N · P · B`).
    pub icrs_to_true_equator: Mat3,
    /// ICRS -> true ecliptic and equinox of date (`R1(ε) · N · P · B`).
    pub icrs_to_true_ecliptic: Mat3,
}

impl FrameOfDate {
    /// Evaluates precession, nutation and obliquity at `jd_tt` (TT).
    pub fn new(jd_tt: JulianDate) -> Self {
        let (dpsi, deps) = nutation_iau2000b(jd_tt);
        let eps_a = mean_obliquity_rad(jd_tt);
        let eps = eps_a + deps;
        let npb = nutation_matrix(eps_a, dpsi, deps)
            .mul_mat(precession_matrix(jd_tt))
            .mul_mat(frame_bias_matrix());
        Self {
            dpsi_rad: dpsi,
            deps_rad: deps,
            mean_obliquity_rad: eps_a,
            true_obliquity_rad: eps,
            icrs_to_true_equator: npb,
            icrs_to_true_ecliptic: Mat3::rot_x(eps).mul_mat(npb),
        }
    }
}

/// ICRS -> true equator and equinox of date (`N · P · B`), `jd_tt` in TT.
pub fn icrs_to_true_equator_matrix(jd_tt: JulianDate) -> Mat3 {
    FrameOfDate::new(jd_tt).icrs_to_true_equator
}

/// ICRS -> true ecliptic and equinox of date (`RotX(ε_true) · N · P · B`), `jd_tt` in TT.
pub fn icrs_to_true_ecliptic_matrix(jd_tt: JulianDate) -> Mat3 {
    FrameOfDate::new(jd_tt).icrs_to_true_ecliptic
}

#[cfg(test)]
mod tests {
    use super::*;
    use malik_eph_core::JD_J2000;

    fn max_diff(a: Mat3, b: Mat3) -> f64 {
        let mut d: f64 = 0.0;
        for i in 0..3 {
            for j in 0..3 {
                d = d.max((a.m[i][j] - b.m[i][j]).abs());
            }
        }
        d
    }

    const MAS: f64 = 1e-3 * ARCSEC_TO_RAD;

    #[test]
    fn mean_obliquity_reference_value() {
        // IAU 2006 obliquity at MJD 54388.0 TT (published reference value 0.4090749229387258204 rad).
        let eps = mean_obliquity_rad(JulianDate::new(2_400_000.5, 54_388.0));
        assert!((eps - 0.409_074_922_938_725_8).abs() < 1e-14, "{eps}");
    }

    #[test]
    fn fukushima_williams_reference_values() {
        // IAU 2006 F-W angles at MJD 50123.9999 TT (published reference values).
        let (g, p, s, e) = fukushima_williams_angles(JulianDate::new(2_400_000.5, 50_123.999_9));
        assert!((g - -0.224_338_767_099_799_6e-5).abs() < 1e-16, "{g}");
        assert!((p - 0.409_101_460_239_131_3).abs() < 1e-12, "{p}");
        assert!((s - -0.950_195_417_801_303_2e-3).abs() < 1e-14, "{s}");
        assert!((e - 0.409_101_431_658_736_7).abs() < 1e-12, "{e}");
    }

    #[test]
    fn bias_matches_fukushima_williams_at_j2000() {
        let b = frame_bias_matrix();
        let fw = fw_matrix(JulianDate::new(JD_J2000, 0.0), 0.0, 0.0);
        assert!(max_diff(b, fw) < 0.01 * MAS, "{}", max_diff(b, fw) / MAS);
    }

    #[test]
    fn p03_times_bias_matches_fukushima_williams() {
        // Both truncated P03 parameterizations agree at the µas level within ±5 centuries;
        // they drift apart only far outside (≈3 mas at +1065 y, ≈0.12″ at −2000 y).
        for (centuries, tol_mas) in [
            (-20.0, 200.0),
            (-3.5, 0.01),
            (-0.24, 0.001),
            (0.0, 0.001),
            (0.27, 0.001),
            (5.0, 0.05),
            (10.65, 5.0),
        ] {
            let jd = JulianDate::new(JD_J2000 + 36_525.0 * centuries, 0.0);
            let pb = precession_matrix(jd).mul_mat(frame_bias_matrix());
            let fw = fw_matrix(jd, 0.0, 0.0);
            let d = max_diff(pb, fw);
            assert!(d < tol_mas * MAS, "T={centuries}: {} mas", d / MAS);
        }
    }

    #[test]
    fn frame_of_date_matches_fw_npb() {
        let jd = JulianDate::new(2_461_404.0, 0.0);
        let f = FrameOfDate::new(jd);
        let fw = fw_matrix(jd, f.dpsi_rad, f.deps_rad);
        assert!(max_diff(f.icrs_to_true_equator, fw) < 0.05 * MAS);
        // orthonormality
        let i = f
            .icrs_to_true_ecliptic
            .mul_mat(f.icrs_to_true_ecliptic.transpose());
        assert!(max_diff(i, Mat3::IDENTITY) < 1e-15);
    }
}
