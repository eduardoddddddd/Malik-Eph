use crate::{EphError, JulianDate, Result};

pub(crate) const TOL: f64 = 2e-10;

pub(crate) fn span(start: JulianDate, end: JulianDate) -> Result<f64> {
    let days = (end.high - start.high) + (end.low - start.low);
    if !start.as_f64().is_finite() || !end.as_f64().is_finite() || !days.is_finite() || days < 0.0 {
        return Err(EphError::InvalidArgument(
            "expected finite increasing UT1 dates",
        ));
    }
    Ok(days)
}

pub(crate) fn crosses(a: f64, b: f64) -> bool {
    a == 0.0 || b == 0.0 || a.is_sign_negative() != b.is_sign_negative()
}

// Brent-Dekker. Keep b as the best endpoint. Reject interpolation if
// it does not contract the previous step, or leaves the safe subinterval.
pub(crate) fn root(mut a: f64, mut b: f64, f: impl Fn(f64) -> Result<f64>) -> Result<f64> {
    let (mut fa, mut fb) = (f(a)?, f(b)?);
    let fail = EphError::ConvergenceFailure("Brent root");
    if !crosses(fa, fb) || !fa.is_finite() || !fb.is_finite() {
        return Err(fail);
    }
    if fa.abs() < fb.abs() {
        std::mem::swap(&mut a, &mut b);
        std::mem::swap(&mut fa, &mut fb);
    }
    let (mut c, mut fc, mut d) = (a, fa, a);
    let mut bisected = true;
    for _ in 0..100 {
        if fb == 0.0 || (a - b).abs() <= TOL {
            return Ok(b);
        }
        let mut s = if fa != fc && fb != fc {
            a * fb * fc / ((fa - fb) * (fa - fc))
                + b * fa * fc / ((fb - fa) * (fb - fc))
                + c * fa * fb / ((fc - fa) * (fc - fb))
        } else {
            b - fb * (b - a) / (fb - fa)
        };
        let prev = if bisected { b - c } else { c - d };
        let ratio = (s - b) / (a - b);
        bisected = !(0.0..0.75).contains(&ratio)
            || (s - b).abs() >= prev.abs() * 0.5
            || prev.abs() < TOL
            || s == b;
        if bisected {
            s = b + (a - b) * 0.5;
        }
        if s == b || s == a {
            return Ok(b);
        }
        let fs = f(s)?;
        if !fs.is_finite() {
            return Err(fail);
        }
        (d, c, fc) = (c, b, fb);
        if crosses(fa, fs) {
            (b, fb) = (s, fs);
        } else {
            (a, fa) = (s, fs);
        }
        if fa.abs() < fb.abs() {
            std::mem::swap(&mut a, &mut b);
            std::mem::swap(&mut fa, &mut fb);
        }
    }
    Err(fail)
}

/// Golden-section minimization of a smooth unimodal function.
pub(crate) fn minimum(mut a: f64, mut b: f64, f: impl Fn(f64) -> Result<f64>) -> Result<f64> {
    const R: f64 = 0.618_033_988_749_894_9;
    let (mut c, mut d) = (b - R * (b - a), a + R * (b - a));
    let (mut fc, mut fd) = (f(c)?, f(d)?);
    for _ in 0..80 {
        if b - a <= TOL {
            break;
        }
        if fc < fd {
            (b, d, fd) = (d, c, fc);
            c = b - R * (b - a);
            fc = f(c)?;
        } else {
            (a, c, fc) = (c, d, fd);
            d = a + R * (b - a);
            fd = f(d)?;
        }
    }
    Ok(a + (b - a) * 0.5)
}
