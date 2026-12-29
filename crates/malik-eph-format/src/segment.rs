//! In-memory Chebyshev segments and the Gauss-Lobatto segment fitter.

use malik_eph_core::{Body, EphError, QualityFlag, Vec3};

use crate::chebyshev::{fit_chebyshev_granule, MAX_DEGREE};
use crate::layout::SegmentEntry;

/// A contiguous run of equal-length Chebyshev granules for one body.
///
/// Granule `i` covers `[start_jd + i g, start_jd + (i + 1) g]`. Coefficients are
/// stored granule-major: `x[0..=N], y[0..=N], z[0..=N]` per granule.
#[derive(Debug, Clone, PartialEq)]
pub struct ChebyshevSegment {
    pub body: Body,
    pub quality: QualityFlag,
    pub start_jd: f64,
    pub end_jd: f64,
    pub granule_days: f64,
    pub degree: u16,
    pub coeffs: Vec<f64>,
}

impl ChebyshevSegment {
    /// Number of granules implied by the time range and granule length.
    ///
    /// Returns `0` when the range / granule length is invalid or would overflow the `u32`
    /// on-disk layout; use [`Self::try_granule_count`] to get the reason.
    pub fn granule_count(&self) -> usize {
        self.try_granule_count().map_or(0, |n| n as usize)
    }

    /// Number of granules implied by the time range and granule length, validated against
    /// the `u32` layout (never loops, never saturates silently).
    pub fn try_granule_count(&self) -> Result<u32, EphError> {
        SegmentEntry::required_granules(self.start_jd, self.end_jd, self.granule_days)
    }

    /// Coefficients `[cx, cy, cz]` of granule `i`.
    pub fn granule(&self, i: usize) -> [&[f64]; 3] {
        let n1 = usize::from(self.degree) + 1;
        let base = i * 3 * n1;
        [
            &self.coeffs[base..base + n1],
            &self.coeffs[base + n1..base + 2 * n1],
            &self.coeffs[base + 2 * n1..base + 3 * n1],
        ]
    }

    /// Checks internal consistency (ranges, degree, coefficient count, finiteness).
    pub fn validate(&self) -> Result<(), EphError> {
        if !(self.start_jd.is_finite() && self.end_jd.is_finite() && self.start_jd < self.end_jd) {
            return Err(EphError::InvalidArgument(
                "segment requires finite start_jd < end_jd",
            ));
        }
        if !(self.granule_days.is_finite() && self.granule_days > 0.0) {
            return Err(EphError::InvalidArgument(
                "granule_days must be finite and positive",
            ));
        }
        if self.degree > MAX_DEGREE {
            return Err(EphError::InvalidArgument("degree exceeds MAX_DEGREE"));
        }
        let count = self.try_granule_count()? as usize;
        if self.coeffs.len() != count * 3 * (usize::from(self.degree) + 1) {
            return Err(EphError::InvalidArgument(
                "coefficient count does not match granules/degree",
            ));
        }
        if self.coeffs.iter().any(|c| !c.is_finite()) {
            return Err(EphError::InvalidArgument(
                "non-finite Chebyshev coefficient",
            ));
        }
        Ok(())
    }
}

/// Fits `f(jd) -> Vec3` over `[start_jd, end_jd]` into granules of `granule_days`
/// using Chebyshev-Gauss-Lobatto interpolation of the given degree.
///
/// Lobatto nodes include both granule endpoints, so the packed position is
/// continuous across granule boundaries. Tabulated data can be packed by
/// wrapping an interpolator in the closure.
pub fn fit_chebyshev_segment<F: FnMut(f64) -> Vec3>(
    mut f: F,
    body: Body,
    quality: QualityFlag,
    start_jd: f64,
    end_jd: f64,
    granule_days: f64,
    degree: u16,
) -> Result<ChebyshevSegment, EphError> {
    let mut seg = ChebyshevSegment {
        body,
        quality,
        start_jd,
        end_jd,
        granule_days,
        degree,
        coeffs: Vec::new(),
    };
    if degree == 0 {
        return Err(EphError::InvalidArgument("fitting requires degree >= 1"));
    }
    if !(start_jd.is_finite() && end_jd.is_finite() && start_jd < end_jd)
        || !(granule_days.is_finite() && granule_days > 0.0)
    {
        return Err(EphError::InvalidArgument(
            "invalid segment range or granule length",
        ));
    }
    let count = seg.try_granule_count()? as usize;
    let half = 0.5 * granule_days;
    seg.coeffs.reserve(count * 3 * (usize::from(degree) + 1));
    for i in 0..count {
        let mid = start_jd + (i as f64 + 0.5) * granule_days;
        let [cx, cy, cz] = fit_chebyshev_granule(&mut f, mid, half, degree)?;
        seg.coeffs.extend_from_slice(&cx);
        seg.coeffs.extend_from_slice(&cy);
        seg.coeffs.extend_from_slice(&cz);
    }
    seg.validate()?;
    Ok(seg)
}
