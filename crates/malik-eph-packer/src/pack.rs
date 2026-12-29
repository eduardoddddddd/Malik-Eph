//! Building `.meph` archives: Chebyshev re-fitting of any [`PlanetaryEphemeris`], the
//! quality-flag policy, and the minor-body propagation pipeline (1600/2500 anchors →
//! −4000 / +4000).

use malik_eph_core::{Body, QualityFlag, Vec3};
use malik_eph_format::{fit_chebyshev_segment, ChebyshevSegment, Encoding, MephWriter};

use crate::constants::{JD_1600, JD_2500, JD_700};
use crate::ephemeris::{PlanetaryEphemeris, PosVel, TabulatedStates};
use crate::error::{PackerError, Result};
use crate::nbody::{Particle, Propagation, Trajectory};

/// Granule length (days) and Chebyshev degree used when packing a body.
///
/// Chosen like the DE sub-intervals (Moon 4 d, Mercury 8 d, Venus/EMB/Sun 16 d, outer
/// planets 32 d) with a couple of extra degrees, so the re-fit error stays below ~1 m.
pub const fn packing_params(body: Body) -> (f64, u16) {
    match body {
        Body::Moon => (4.0, 14),
        Body::Mercury => (8.0, 14),
        Body::Venus | Body::EarthMoonBarycenter | Body::Earth | Body::Sun => (16.0, 13),
        Body::Mars => (16.0, 12),
        Body::Jupiter => (32.0, 11),
        Body::Saturn => (32.0, 10),
        Body::Uranus | Body::Neptune | Body::Pluto => (32.0, 9),
        Body::Chiron | Body::Pholus => (32.0, 11),
        _ => (16.0, 12),
    }
}

/// Granule length `<= max_granule` that tiles `[start, end]` exactly (format rule
/// `n g >= span` with `n = ceil(span / g)`).
pub fn granule_plan(start: f64, end: f64, max_granule: f64) -> Result<(f64, usize)> {
    let span = end - start;
    if !(span > 0.0 && max_granule > 0.0 && span.is_finite()) {
        return Err(PackerError::Argument(format!(
            "invalid packing window [{start}, {end}]"
        )));
    }
    let n = (span / max_granule).ceil().max(1.0);
    let mut g = span / n;
    for _ in 0..64 {
        let mut count = (span / g).ceil().max(1.0);
        while count * g < span {
            count += 1.0;
        }
        if count == n {
            return Ok((g, n as usize));
        }
        g = g.next_up();
    }
    Err(PackerError::Numerical(
        "could not tile packing window".into(),
    ))
}

/// Fits `f` over `[start, end]` for `body` with its default granule/degree.
pub fn fit_body<F>(
    mut f: F,
    body: Body,
    quality: QualityFlag,
    start: f64,
    end: f64,
) -> Result<ChebyshevSegment>
where
    F: FnMut(f64) -> Result<Vec3>,
{
    let (gmax, degree) = packing_params(body);
    fit_with(&mut f, body, quality, start, end, gmax, degree)
}

/// Fits `f` with explicit granule length bound and degree.
pub fn fit_with<F>(
    f: &mut F,
    body: Body,
    quality: QualityFlag,
    start: f64,
    end: f64,
    max_granule: f64,
    degree: u16,
) -> Result<ChebyshevSegment>
where
    F: FnMut(f64) -> Result<Vec3>,
{
    let (g, _) = granule_plan(start, end, max_granule)?;
    let mut err: Option<PackerError> = None;
    let seg = fit_chebyshev_segment(
        |jd| match f(jd) {
            Ok(v) => v,
            Err(e) => {
                err.get_or_insert(e);
                Vec3::ZERO
            }
        },
        body,
        quality,
        start,
        end,
        g,
        degree,
    )?;
    match err {
        Some(e) => Err(e),
        None => Ok(seg),
    }
}

/// Serializes segments into a `.meph` archive (directory order = slice order).
pub fn write_meph(
    segments: &[ChebyshevSegment],
    emrat: f64,
    encoding: Encoding,
) -> Result<Vec<u8>> {
    let mut w = MephWriter::new(emrat);
    for s in segments {
        w.add_segment(s, encoding)?;
    }
    Ok(w.finish()?)
}

/// Re-fits `bodies` of a planetary ephemeris (SPK, ASCII DE, Horizons tables…) over
/// `[start, end]`, splitting long spans into chunks of at most `chunk_days`.
pub fn pack_planetary<E: PlanetaryEphemeris + ?Sized>(
    eph: &mut E,
    bodies: &[Body],
    start: f64,
    end: f64,
    quality: QualityFlag,
    chunk_days: f64,
) -> Result<Vec<ChebyshevSegment>> {
    let mut out = Vec::new();
    for &body in bodies {
        let (lo, hi) = match eph.coverage(body) {
            Some((a, b)) => (start.max(a), end.min(b)),
            None => (start, end),
        };
        if hi <= lo {
            return Err(PackerError::Coverage {
                what: format!("{body:?} in requested window"),
                jd: start,
            });
        }
        let mut t = lo;
        while t < hi {
            let t1 = if hi - t > chunk_days {
                t + chunk_days
            } else {
                hi
            };
            out.push(fit_body(
                |jd| Ok(eph.state(body, jd)?.pos),
                body,
                quality,
                t,
                t1,
            )?);
            t = t1;
        }
    }
    Ok(out)
}

/// Quality flag of a minor-body coordinate obtained by numerical integration.
///
/// - Inside `[1600, 2500]` (JPL observational arc) the integration is anchored on Horizons
///   states → [`QualityFlag::NumericalIntegration`] unless the data comes straight from a
///   Horizons table (see [`table_quality`]).
/// - Chiron before 700 CE or after 2500 CE → [`QualityFlag::ChaoticExtrapolation`].
/// - Main-belt asteroids anywhere → [`QualityFlag::NumericalIntegration`].
pub fn integrated_quality(body: Body, jd: f64) -> QualityFlag {
    let centaur = matches!(body, Body::Chiron | Body::Pholus);
    if centaur && (jd < JD_700 || jd > JD_2500) {
        QualityFlag::ChaoticExtrapolation
    } else {
        QualityFlag::NumericalIntegration
    }
}

/// Quality of data taken directly from JPL (Horizons tables, DE kernels).
pub const fn table_quality() -> QualityFlag {
    QualityFlag::Observational
}

/// Epochs where [`integrated_quality`] may change for `body`.
fn quality_breaks(body: Body) -> &'static [f64] {
    match body {
        Body::Chiron | Body::Pholus => &[JD_700, JD_2500],
        _ => &[],
    }
}

/// Fits an integrated trajectory over `[start, end]`, splitting at quality boundaries.
pub fn fit_trajectory(
    traj: &Trajectory,
    body: Body,
    start: f64,
    end: f64,
    chunk_days: f64,
) -> Result<Vec<ChebyshevSegment>> {
    let mut cuts = vec![start];
    cuts.extend(
        quality_breaks(body)
            .iter()
            .copied()
            .filter(|&b| b > start && b < end),
    );
    cuts.push(end);
    let mut out = Vec::new();
    for w in cuts.windows(2) {
        let (a, b) = (w[0], w[1]);
        let q = integrated_quality(body, 0.5 * (a + b));
        let mut t = a;
        while t < b {
            let t1 = if b - t > chunk_days {
                t + chunk_days
            } else {
                b
            };
            out.push(fit_body(
                |jd| Ok(traj.state(body, jd)?.pos),
                body,
                q,
                t,
                t1,
            )?);
            t = t1;
        }
    }
    Ok(out)
}

/// Inputs of the minor-body pipeline.
#[derive(Debug, Clone)]
pub struct MinorBodyJob {
    /// Barycentric states at the lower anchor (normally 1600 CE).
    pub anchor_start: (f64, Vec<(Body, PosVel)>),
    /// Barycentric states at the upper anchor (normally 2500 CE).
    pub anchor_end: (f64, Vec<(Body, PosVel)>),
    /// Optional Horizons tables covering the observational arc (packed as `Observational`).
    pub observational: Vec<(Body, TabulatedStates)>,
    /// Output window (normally −4000 .. +4000).
    pub window: (f64, f64),
    /// Maximum days per `.meph` segment.
    pub chunk_days: f64,
}

impl MinorBodyJob {
    /// Standard job: anchors at 1600 / 2500, window −4000 / +4000.
    pub fn standard(start_states: Vec<(Body, PosVel)>, end_states: Vec<(Body, PosVel)>) -> Self {
        Self {
            anchor_start: (JD_1600, start_states),
            anchor_end: (JD_2500, end_states),
            observational: Vec::new(),
            window: (
                crate::constants::JD_MINUS_4000,
                crate::constants::JD_PLUS_4000,
            ),
            chunk_days: 36_525.0,
        }
    }
}

fn particles(states: &[(Body, PosVel)]) -> Vec<Particle> {
    states.iter().map(|(b, s)| Particle::new(*b, *s)).collect()
}

/// Runs the minor-body pipeline over a planetary ephemeris (DE441 recommended):
/// 1. lower anchor integrated backwards to `window.0`;
/// 2. upper anchor integrated forwards to `window.1`;
/// 3. the arc between anchors from Horizons tables when given, otherwise integrated forward
///    from the lower anchor.
///
/// Every integrated span is flagged by [`integrated_quality`].
pub fn propagate_minor_bodies<E: PlanetaryEphemeris + ?Sized>(
    eph: &mut E,
    job: &MinorBodyJob,
) -> Result<Vec<ChebyshevSegment>> {
    let (ja, ref sa) = job.anchor_start;
    let (jb, ref sb) = job.anchor_end;
    let (w0, w1) = job.window;
    if !(w0 <= ja && ja < jb && jb <= w1) {
        return Err(PackerError::Argument(
            "minor-body job needs window.0 <= anchor_start < anchor_end <= window.1".into(),
        ));
    }
    let mut segs = Vec::new();
    let missing_table = |b: Body| !job.observational.iter().any(|(x, _)| *x == b);
    let mut targets = vec![w0];
    if sa.iter().any(|(b, _)| missing_table(*b)) {
        targets.push(jb);
    }
    let low = Propagation::minor_bodies(ja, particles(sa)).run(eph, &targets)?;
    let high = Propagation::minor_bodies(jb, particles(sb)).run(eph, &[w1])?;
    for (body, _) in sa {
        if w0 < ja {
            segs.extend(fit_trajectory(&low, *body, w0, ja, job.chunk_days)?);
        }
        match job.observational.iter().find(|(b, _)| b == body) {
            Some((_, table)) => {
                let (t0, t1) = table.span();
                let mut t = t0.max(ja);
                let end = t1.min(jb);
                while t < end {
                    let e = if end - t > job.chunk_days {
                        t + job.chunk_days
                    } else {
                        end
                    };
                    segs.push(fit_body(
                        |jd| Ok(table.interpolate(jd)?.pos),
                        *body,
                        table_quality(),
                        t,
                        e,
                    )?);
                    t = e;
                }
            }
            None => segs.extend(fit_trajectory(&low, *body, ja, jb, job.chunk_days)?),
        }
    }
    for (body, _) in sb {
        if jb < w1 {
            segs.extend(fit_trajectory(&high, *body, jb, w1, job.chunk_days)?);
        }
    }
    Ok(segs)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kepler::KeplerPlanets;
    use malik_eph_core::JulianDate;
    use malik_eph_format::MephReader;

    #[test]
    fn granule_plan_tiles_exactly() {
        for (a, b, g) in [
            (0.0, 100.0, 16.0),
            (2_451_545.0, 2_451_545.0 + 1e-3, 4.0),
            (1.0e6, 3.1e6, 32.0),
        ] {
            let (gg, n) = granule_plan(a, b, g).unwrap();
            assert!(gg <= g * (1.0 + 1e-12));
            assert!(n as f64 * gg >= b - a);
        }
        assert!(granule_plan(1.0, 1.0, 4.0).is_err());
    }

    #[test]
    fn quality_policy() {
        assert_eq!(
            integrated_quality(Body::Ceres, 0.0),
            QualityFlag::NumericalIntegration
        );
        assert_eq!(
            integrated_quality(Body::Chiron, JD_700 - 1.0),
            QualityFlag::ChaoticExtrapolation
        );
        assert_eq!(
            integrated_quality(Body::Chiron, JD_700 + 1.0),
            QualityFlag::NumericalIntegration
        );
        assert_eq!(
            integrated_quality(Body::Chiron, JD_2500 + 1.0),
            QualityFlag::ChaoticExtrapolation
        );
    }

    #[test]
    fn planetary_pack_matches_source() {
        let mut k = KeplerPlanets;
        let bodies = [Body::Sun, Body::Mercury, Body::Jupiter];
        let (a, b) = (2_451_545.0, 2_451_545.0 + 400.0);
        let segs = pack_planetary(&mut k, &bodies, a, b, QualityFlag::Analytical, 150.0).unwrap();
        assert_eq!(segs.len(), 9);
        let bytes = write_meph(&segs, crate::constants::EMRAT, Encoding::Float64).unwrap();
        let r = MephReader::new(&bytes).unwrap();
        for i in 0..97 {
            let jd = a + i as f64 * 4.123;
            for body in bodies {
                let (s, q) = r.state(body, JulianDate::from_f64(jd)).unwrap();
                let e = k.state(body, jd).unwrap();
                assert_eq!(q, QualityFlag::Analytical);
                // Floor: Lobatto nodes are absolute f64 JDs (ulp ≈ 4.7e-10 d), i.e. ≈ 2e-11 AU
                // for Mercury at perihelion (0.034 AU/d). Truncation itself is far smaller.
                assert!(
                    (s.pos - e.pos).norm() < 3e-11,
                    "{body:?} {:e}",
                    (s.pos - e.pos).norm()
                );
                assert!((s.vel - e.vel).norm() < 1e-10);
            }
        }
    }
}
