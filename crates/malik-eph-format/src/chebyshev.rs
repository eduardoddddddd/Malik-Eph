//! Chebyshev series: Clenshaw (r, v, a) evaluation and Gauss-Lobatto fitting.
//!
//! A granule of half-width `h` days centred on `jd_mid` represents each axis as
//! `f(t) = sum_{k=0}^{N} c_k T_k(t)` with `t = (jd - jd_mid) / h in [-1, 1]`.
//! Then `pos = f(t)`, `vel = f'(t) / h` and `acc = f''(t) / h^2`.

use malik_eph_core::{EphError, QualityFlag, StateVector, Vec3};

/// Largest Chebyshev degree accepted by the format.
pub const MAX_DEGREE: u16 = 64;

/// Clenshaw recurrence returning `(f(t), f'(t), f''(t))` for a coefficient accessor.
///
/// Uses the differentiated recurrences
/// `b_k = c_k + 2t b_{k+1} - b_{k+2}`,
/// `b'_k = 2 b_{k+1} + 2t b'_{k+1} - b'_{k+2}`,
/// `b''_k = 4 b'_{k+1} + 2t b''_{k+1} - b''_{k+2}`,
/// and `f = c_0 + t b_1 - b_2`, `f' = b_1 + t b'_1 - b'_2`, `f'' = 2 b'_1 + t b''_1 - b''_2`.
/// Allocation-free.
#[inline]
pub fn clenshaw_rva_with<F: Fn(usize) -> f64>(degree: usize, coef: F, t: f64) -> (f64, f64, f64) {
    let two_t = 2.0 * t;
    let (mut b1, mut b2) = (0.0_f64, 0.0_f64);
    let (mut d1, mut d2) = (0.0_f64, 0.0_f64);
    let (mut s1, mut s2) = (0.0_f64, 0.0_f64);
    let mut k = degree;
    while k >= 1 {
        let b = coef(k) + two_t * b1 - b2;
        let d = 2.0 * b1 + two_t * d1 - d2;
        let s = 4.0 * d1 + two_t * s1 - s2;
        b2 = b1;
        b1 = b;
        d2 = d1;
        d1 = d;
        s2 = s1;
        s1 = s;
        k -= 1;
    }
    (
        coef(0) + t * b1 - b2,
        b1 + t * d1 - d2,
        2.0 * d1 + t * s1 - s2,
    )
}

/// Clenshaw `(f, f', f'')` over a plain coefficient slice `c_0..=c_N`.
#[inline]
pub fn clenshaw_rva(coeffs: &[f64], t: f64) -> (f64, f64, f64) {
    match coeffs.len() {
        0 => (0.0, 0.0, 0.0),
        n => clenshaw_rva_with(n - 1, |k| coeffs[k], t),
    }
}

/// Evaluates a 3-axis granule at `t_norm in [-1, 1]` into position (AU),
/// velocity (AU/day) and acceleration (AU/day^2). Allocation-free.
#[inline]
pub fn evaluate_state(
    cx: &[f64],
    cy: &[f64],
    cz: &[f64],
    t_norm: f64,
    half_span_days: f64,
    quality: QualityFlag,
) -> (StateVector, QualityFlag) {
    let (px, vx, ax) = clenshaw_rva(cx, t_norm);
    let (py, vy, ay) = clenshaw_rva(cy, t_norm);
    let (pz, vz, az) = clenshaw_rva(cz, t_norm);
    (
        assemble_state([px, py, pz], [vx, vy, vz], [ax, ay, az], half_span_days),
        quality,
    )
}

/// Scales normalized-time derivatives by the granule half span.
#[inline]
pub(crate) fn assemble_state(
    p: [f64; 3],
    dp: [f64; 3],
    d2p: [f64; 3],
    half_span_days: f64,
) -> StateVector {
    let inv_h = 1.0 / half_span_days;
    let inv_h2 = inv_h * inv_h;
    StateVector {
        pos: Vec3::new(p[0], p[1], p[2]),
        vel: Vec3::new(dp[0] * inv_h, dp[1] * inv_h, dp[2] * inv_h),
        acc: Vec3::new(d2p[0] * inv_h2, d2p[1] * inv_h2, d2p[2] * inv_h2),
    }
}

/// Chebyshev-Gauss-Lobatto node `t_j = cos(pi j / N)`, `j = 0..=N`.
#[inline]
pub fn lobatto_node(j: usize, degree: usize) -> f64 {
    (core::f64::consts::PI * j as f64 / degree as f64).cos()
}

/// Fits one granule of degree `N >= 1` by interpolation at the `N + 1`
/// Chebyshev-Gauss-Lobatto nodes (discrete cosine transform of type I).
///
/// `f` is sampled at `jd = mid_jd + half_span_days * t_j`. Returns the
/// coefficients `[cx, cy, cz]`, each of length `N + 1`.
pub fn fit_chebyshev_granule<F: FnMut(f64) -> Vec3>(
    mut f: F,
    mid_jd: f64,
    half_span_days: f64,
    degree: u16,
) -> Result<[Vec<f64>; 3], EphError> {
    if degree == 0 || degree > MAX_DEGREE {
        return Err(EphError::InvalidArgument(
            "Chebyshev degree must be in 1..=MAX_DEGREE",
        ));
    }
    if !(half_span_days.is_finite() && half_span_days > 0.0) || !mid_jd.is_finite() {
        return Err(EphError::InvalidArgument(
            "granule span must be finite and positive",
        ));
    }
    let n = usize::from(degree);
    let mut samples = Vec::with_capacity(n + 1);
    for j in 0..=n {
        let v = f(mid_jd + half_span_days * lobatto_node(j, n));
        if !(v.x.is_finite() && v.y.is_finite() && v.z.is_finite()) {
            return Err(EphError::InvalidArgument(
                "fitted function returned a non-finite value",
            ));
        }
        samples.push(v);
    }
    let mut out = [vec![0.0; n + 1], vec![0.0; n + 1], vec![0.0; n + 1]];
    let two_n = 2 * n;
    for k in 0..=n {
        let mut acc = [0.0_f64; 3];
        for (j, s) in samples.iter().enumerate() {
            // cos(pi j k / N) with the argument reduced exactly modulo 2N.
            let c = (core::f64::consts::PI * ((j * k) % two_n) as f64 / n as f64).cos();
            let w = if j == 0 || j == n { 0.5 } else { 1.0 };
            acc[0] += w * s.x * c;
            acc[1] += w * s.y * c;
            acc[2] += w * s.z * c;
        }
        let norm = if k == 0 || k == n {
            1.0 / n as f64
        } else {
            2.0 / n as f64
        };
        for (o, a) in out.iter_mut().zip(acc) {
            o[k] = a * norm;
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clenshaw_matches_cubic_and_derivatives() {
        // t^3 = (3 T1 + T3) / 4
        let c = [0.0, 0.75, 0.0, 0.25];
        for &t in &[-1.0, -0.3, 0.0, 0.42, 1.0] {
            let (f, d, s) = clenshaw_rva(&c, t);
            assert!((f - t * t * t).abs() < 1e-15);
            assert!((d - 3.0 * t * t).abs() < 1e-14);
            assert!((s - 6.0 * t).abs() < 1e-14);
        }
    }

    #[test]
    fn clenshaw_degree_zero_and_empty() {
        assert_eq!(clenshaw_rva(&[2.5], 0.3), (2.5, 0.0, 0.0));
        assert_eq!(clenshaw_rva(&[], 0.3), (0.0, 0.0, 0.0));
    }

    #[test]
    fn fit_reproduces_polynomial_exactly() {
        // mid = 0 keeps the sampled abscissae exact (no JD-magnitude rounding).
        let mid = 0.0;
        let h = 16.0;
        let poly = |jd: f64| {
            let t = (jd - mid) / h;
            Vec3::new(1.0 + t - 2.0 * t * t * t, 0.5 * t * t, -t)
        };
        let [cx, cy, cz] = fit_chebyshev_granule(poly, mid, h, 5).unwrap();
        for &t in &[-1.0, -0.7, 0.1, 0.9, 1.0] {
            let (sv, q) = evaluate_state(&cx, &cy, &cz, t, h, QualityFlag::Analytical);
            assert_eq!(q, QualityFlag::Analytical);
            assert!((sv.pos.x - (1.0 + t - 2.0 * t * t * t)).abs() < 1e-13);
            assert!((sv.vel.x - (1.0 - 6.0 * t * t) / h).abs() < 1e-13);
            assert!((sv.acc.x - (-12.0 * t) / (h * h)).abs() < 1e-13);
            assert!((sv.pos.y - 0.5 * t * t).abs() < 1e-13);
            assert!((sv.vel.z + 1.0 / h).abs() < 1e-13);
        }
    }

    #[test]
    fn fit_rejects_bad_arguments() {
        let f = |_: f64| Vec3::ZERO;
        assert!(fit_chebyshev_granule(f, 0.0, 1.0, 0).is_err());
        assert!(fit_chebyshev_granule(f, 0.0, -1.0, 4).is_err());
        assert!(fit_chebyshev_granule(|_| Vec3::new(f64::NAN, 0.0, 0.0), 0.0, 1.0, 4).is_err());
    }
}
