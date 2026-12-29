use crate::solve::{crosses, root, span, TOL};
use crate::{Body, EphError, EphemerisSource, Events, JulianDate, Result};
use malik_eph_astrometry::apparent_position;
use malik_eph_core::{wrap_deg_360, wrap_deg_signed_180, ApparentPosition, CoordFrame};
use malik_eph_time::ut1_to_tt;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StationKind {
    Retrograde,
    Direct,
}

#[derive(Debug, Clone, Copy)]
pub struct Station {
    pub jd: JulianDate,
    pub longitude_deg: f64,
    pub kind: StationKind,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum LunarPhase {
    NewMoon,
    WaxingCrescent,
    FirstQuarter,
    WaxingGibbous,
    FullMoon,
    WaningGibbous,
    LastQuarter,
    WaningCrescent,
}

impl LunarPhase {
    pub fn elongation_deg(self) -> f64 {
        self as u8 as f64 * 45.0
    }
}

#[derive(Debug, Clone, Copy)]
pub struct PhaseEvent {
    pub jd: JulianDate,
    pub phase: LunarPhase,
}

pub(crate) fn angle_crosses(a: f64, b: f64) -> bool {
    crosses(a, b) && (b - a).abs() < 180.0
}

impl<S: EphemerisSource + ?Sized> Events<'_, S> {
    pub(super) fn position(&self, body: Body, jd: JulianDate) -> Result<ApparentPosition> {
        let p = apparent_position(
            self.source,
            body,
            ut1_to_tt(jd),
            CoordFrame::EclipticTropicalOfDate,
        )?;
        if !p.lon_speed_deg_per_day.is_finite() || !p.lon_deg.is_finite() || p.distance_au <= 0.0 {
            return Err(EphError::InvalidArgument("invalid apparent place"));
        }
        Ok(p)
    }

    /// First apparent tropical crossing, in either direction. Split a step
    /// at a station before testing its endpoints, so a short return loop
    /// cannot hide a pair of crossings on the same side of the target.
    pub fn find_longitude_crossing(
        &self,
        body: Body,
        target_deg: f64,
        start_jd: JulianDate,
        end_jd: JulianDate,
    ) -> Result<Option<JulianDate>> {
        let end = span(start_jd, end_jd)?;
        if !target_deg.is_finite() {
            return Err(EphError::InvalidArgument("nonfinite target"));
        }
        let target = wrap_deg_360(target_deg);
        let offset = |lon| wrap_deg_signed_180(lon - target);
        let residual = |t| Ok(offset(self.ecliptic(body, start_jd.add_days(t))?.0));
        let speed = |t| {
            Ok(self
                .position(body, start_jd.add_days(t))?
                .lon_speed_deg_per_day)
        };
        let mut a = 0.0;
        let mut p = self.position(body, start_jd)?;
        let mut left = offset(p.lon_deg);
        if left == 0.0 {
            return Ok(Some(start_jd));
        }
        while a < end {
            let v = p.lon_speed_deg_per_day;
            let step = (left.abs().min(30.0) / v.abs().max(0.01)).clamp(0.125, 2.0);
            let b = (a + step).min(end);
            let q = self.position(body, start_jd.add_days(b))?;
            if v * q.lon_speed_deg_per_day < 0.0 {
                let turn = root(a, b, speed)?;
                let mid = residual(turn)?;
                if angle_crosses(left, mid) {
                    return Ok(Some(start_jd.add_days(root(a, turn, residual)?)));
                }
                a = turn;
                left = mid;
            }
            let right = offset(q.lon_deg);
            if angle_crosses(left, right) {
                return Ok(Some(start_jd.add_days(root(a, b, residual)?)));
            }
            (a, p, left) = (b, q, right);
        }
        Ok(None)
    }

    pub fn solcross_ut(
        &self,
        target_deg: f64,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Option<JulianDate>> {
        self.find_longitude_crossing(Body::Sun, target_deg, start, end)
    }

    pub fn mooncross_ut(
        &self,
        target_deg: f64,
        start: JulianDate,
        end: JulianDate,
    ) -> Result<Option<JulianDate>> {
        self.find_longitude_crossing(Body::Moon, target_deg, start, end)
    }

    /// Stations are sign changes in the astrometry pipeline's apparent speed.
    pub fn find_stations(
        &self,
        body: Body,
        start_jd: JulianDate,
        end_jd: JulianDate,
    ) -> Result<Vec<Station>> {
        let end = span(start_jd, end_jd)?;
        let speed = |t| {
            Ok(self
                .position(body, start_jd.add_days(t))?
                .lon_speed_deg_per_day)
        };
        let mut out = Vec::new();
        let mut a = 0.0;
        let mut va = speed(a)?;
        let mut last = -1.0;
        let (min_step, max_step) = match body {
            Body::TrueNode | Body::OsculatingLilith => (0.05, 0.2),
            _ => (0.25, 2.0),
        };
        loop {
            let b = (a + (va.abs() * 4.0).clamp(min_step, max_step)).min(end);
            let vb = speed(b)?;
            if crosses(va, vb) {
                let t = root(a, b, speed)?;
                if t - last > TOL {
                    let before = if va == 0.0 { speed(t - 0.001)? } else { va };
                    let after = if vb == 0.0 { speed(t + 0.001)? } else { vb };
                    if before * after < 0.0 {
                        let jd = start_jd.add_days(t);
                        out.push(Station {
                            jd,
                            longitude_deg: self.ecliptic(body, jd)?.0,
                            kind: if after < 0.0 {
                                StationKind::Retrograde
                            } else {
                                StationKind::Direct
                            },
                        });
                        last = t;
                    }
                }
            }
            if b == end {
                break;
            }
            (a, va) = (b, vb);
        }
        Ok(out)
    }

    /// All eight octants of apparent Moon minus Sun longitude, in time order.
    pub fn find_lunar_phases(
        &self,
        start_jd: JulianDate,
        end_jd: JulianDate,
    ) -> Result<Vec<PhaseEvent>> {
        use LunarPhase::*;
        self.phases(
            start_jd,
            end_jd,
            &[
                NewMoon,
                WaxingCrescent,
                FirstQuarter,
                WaxingGibbous,
                FullMoon,
                WaningGibbous,
                LastQuarter,
                WaningCrescent,
            ],
        )
    }

    pub(crate) fn phases(
        &self,
        start: JulianDate,
        end: JulianDate,
        phases: &[LunarPhase],
    ) -> Result<Vec<PhaseEvent>> {
        let span = span(start, end)?;
        let elongation = |t| -> Result<f64> {
            let jd = start.add_days(t);
            Ok(self.ecliptic(Body::Moon, jd)?.0 - self.ecliptic(Body::Sun, jd)?.0)
        };
        let mut out = Vec::new();
        let mut a = 0.0;
        let mut left = elongation(a)?;
        let mut rate = 12.2;
        loop {
            // Less than one octant per step even at perigee.
            let step = (25.0_f64 / rate).clamp(0.5, 2.0);
            let b = (a + step).min(span);
            let right = elongation(b)?;
            for &phase in phases {
                let delta = |x: f64| wrap_deg_signed_180(x - phase.elongation_deg());
                if (a == 0.0 || delta(left) != 0.0) && angle_crosses(delta(left), delta(right)) {
                    let t = root(a, b, |t| Ok(delta(elongation(t)?)))?;
                    out.push(PhaseEvent {
                        jd: start.add_days(t),
                        phase,
                    });
                }
            }
            if b == span {
                break;
            }
            rate = wrap_deg_signed_180(right - left).abs() / (b - a);
            (a, left) = (b, right);
        }
        Ok(out)
    }
}
