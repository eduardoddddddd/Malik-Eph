//! `IAS15`: 15th-order implicit Gauss-Radau integrator with adaptive step size
//! (Everhart 1985; Rein & Spiegel 2015, MNRAS 446, 1424).
//!
//! # Method
//! Within a step `t0 .. t0 + dt` the acceleration is expanded as a degree-7 polynomial in the
//! step fraction `s in [0, 1]`:
//!
//! `a(s) = a0 + Σ_{k=1..7} b_k s^k`
//!
//! which integrates analytically to
//!
//! `x(s) = x0 + s dt v0 + s² dt² [a0/2 + Σ b_k s^k / ((k+1)(k+2))]`,
//! `v(s) = v0 + s dt [a0 + Σ b_k s^k / (k+1)]`.
//!
//! The `b_k` are found by predictor-corrector iteration on the 8 Gauss-Radau nodes `h_0 = 0 <
//! h_1 < … < h_7 < 1` (roots of `P_8 + P_7` mapped to `[0, 1]`), using the Newton divided
//! differences `g_k = a[h_0..h_k]` and the exact Newton→power conversion. Nodes and conversion
//! coefficients are derived at construction time from their definition (no magic tables).
//!
//! Step control follows IAS15: `ε_b = max|b_7| / max|a|`, `dt_new = dt (ε / ε_b)^{1/7}`; a step
//! whose proposed successor shrinks by more than `safety` is rejected and redone. The polynomial
//! of the accepted step is re-expanded around the next step start to predict its `b_k`.
//! Positions and velocities are accumulated with compensated (Kahan) summation, and every
//! accepted step is exposed as a [`DenseStep`] (continuous output).

use crate::error::{PackerError, Result};

/// Number of `b` coefficients (polynomial degree of the acceleration).
const NB: usize = 7;
/// Values stored per component of a dense step: `x0, v0, a0, b1..b7`.
const DENSE_STRIDE: usize = 3 + NB;

/// Acceleration field `a(t, x, v)` for `3N` flattened Cartesian components.
pub trait Acceleration {
    /// Writes accelerations into `a` (same length as `x`). `t` is the integrator time.
    fn eval(&mut self, t: f64, x: &[f64], v: &[f64], a: &mut [f64]) -> Result<()>;
}

impl<F: FnMut(f64, &[f64], &[f64], &mut [f64]) -> Result<()>> Acceleration for F {
    fn eval(&mut self, t: f64, x: &[f64], v: &[f64], a: &mut [f64]) -> Result<()> {
        self(t, x, v, a)
    }
}

/// Integrator settings.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ias15Config {
    /// Dimensionless accuracy parameter (`1e-9` is IAS15's machine-precision default).
    pub epsilon: f64,
    /// First trial step (time units, sign ignored).
    pub initial_dt: f64,
    /// Smallest step allowed before steps are accepted unconditionally.
    pub min_dt: f64,
    /// Largest step allowed.
    pub max_dt: f64,
    /// Rejection threshold on `dt_new / dt`.
    pub safety: f64,
    /// Maximum predictor-corrector sweeps per step.
    pub max_iterations: usize,
}

impl Default for Ias15Config {
    fn default() -> Self {
        Self {
            epsilon: 1e-9,
            initial_dt: 1.0,
            min_dt: 1e-8,
            max_dt: 100.0,
            safety: 0.25,
            max_iterations: 12,
        }
    }
}

/// Continuous output of one accepted step.
#[derive(Debug, Clone, PartialEq)]
pub struct DenseStep {
    /// Step start time.
    pub t0: f64,
    /// Signed step length.
    pub dt: f64,
    data: Vec<f64>,
}

impl DenseStep {
    /// Earlier end of the step.
    pub fn lo(&self) -> f64 {
        self.t0.min(self.t0 + self.dt)
    }

    /// Later end of the step.
    pub fn hi(&self) -> f64 {
        self.t0.max(self.t0 + self.dt)
    }

    /// Number of Cartesian components.
    pub fn components(&self) -> usize {
        self.data.len() / DENSE_STRIDE
    }

    #[inline]
    fn coeffs(&self, comp: usize) -> &[f64] {
        &self.data[comp * DENSE_STRIDE..(comp + 1) * DENSE_STRIDE]
    }

    /// Position component `comp` at time `t` (extrapolates polynomially outside the step).
    pub fn position(&self, comp: usize, t: f64) -> f64 {
        let c = self.coeffs(comp);
        let s = (t - self.t0) / self.dt;
        let mut acc = 0.5 * c[2];
        let mut sk = 1.0;
        for k in 1..=NB {
            sk *= s;
            acc += c[2 + k] * sk / ((k + 1) * (k + 2)) as f64;
        }
        c[0] + s * self.dt * c[1] + s * s * self.dt * self.dt * acc
    }

    /// Velocity component `comp` at time `t`.
    pub fn velocity(&self, comp: usize, t: f64) -> f64 {
        let c = self.coeffs(comp);
        let s = (t - self.t0) / self.dt;
        let mut acc = c[2];
        let mut sk = 1.0;
        for k in 1..=NB {
            sk *= s;
            acc += c[2 + k] * sk / (k + 1) as f64;
        }
        c[1] + s * self.dt * acc
    }
}

/// Legendre `P_n(x)` and `P_{n-1}(x)`.
fn legendre_pair(n: usize, x: f64) -> (f64, f64) {
    let (mut p0, mut p1) = (1.0, x);
    if n == 0 {
        return (1.0, 0.0);
    }
    for k in 1..n {
        let p2 = ((2 * k + 1) as f64 * x * p1 - k as f64 * p0) / (k + 1) as f64;
        p0 = p1;
        p1 = p2;
    }
    (p1, p0)
}

/// Gauss-Radau nodes on `[0, 1]` (left endpoint fixed) for 8 points: `h_0 = 0` and the 7
/// interior roots of `P_8(x) + P_7(x)` with `s = (x + 1) / 2`, refined by Newton iteration.
pub fn radau_nodes() -> [f64; 8] {
    // Coarse starting values; Newton converges quadratically to full precision.
    const GUESS: [f64; 7] = [0.0563, 0.1802, 0.3526, 0.5472, 0.7342, 0.8853, 0.9775];
    let mut h = [0.0; 8];
    for (j, g) in GUESS.iter().enumerate() {
        let mut x = 2.0 * g - 1.0;
        for _ in 0..50 {
            let (p8, p7) = legendre_pair(8, x);
            let (_, p6) = legendre_pair(7, x);
            // P'_n = n (x P_n - P_{n-1}) / (x^2 - 1)
            let d8 = 8.0 * (x * p8 - p7) / (x * x - 1.0);
            let d7 = 7.0 * (x * p7 - p6) / (x * x - 1.0);
            let dx = (p8 + p7) / (d8 + d7);
            x -= dx;
            if dx.abs() < 1e-17 {
                break;
            }
        }
        h[j + 1] = 0.5 * (x + 1.0);
    }
    h
}

/// `C[k][m]`: coefficient of `s^m` in `Π_{j<k} (s - h_j)` (Newton → power basis).
fn newton_to_power(h: &[f64; 8]) -> [[f64; 8]; 8] {
    let mut c = [[0.0; 8]; 8];
    c[0][0] = 1.0;
    for k in 1..8 {
        for m in 0..8 {
            let shifted = if m > 0 { c[k - 1][m - 1] } else { 0.0 };
            c[k][m] = shifted - h[k - 1] * c[k - 1][m];
        }
    }
    c
}

/// Binomial coefficient for small arguments.
fn binom(n: usize, k: usize) -> f64 {
    let mut r = 1.0;
    for i in 0..k {
        r = r * (n - i) as f64 / (i + 1) as f64;
    }
    r
}

/// Outcome of one step attempt.
enum Attempt {
    Accepted { step: DenseStep, dt_next: f64 },
    Rejected { dt_retry: f64 },
}

/// Adaptive IAS15 integrator state.
#[derive(Debug, Clone)]
pub struct Ias15 {
    cfg: Ias15Config,
    h: [f64; 8],
    c: [[f64; 8]; 8],
    n: usize,
    t: f64,
    x: Vec<f64>,
    v: Vec<f64>,
    csx: Vec<f64>,
    csv: Vec<f64>,
    /// Predicted `b_k`, layout `[(k-1) * n + i]`.
    b: Vec<f64>,
    dt_next: f64,
    accepted: usize,
    rejected: usize,
}

impl Ias15 {
    /// New integrator at time `t0` with flattened positions `x` and velocities `v`.
    pub fn new(t0: f64, x: Vec<f64>, v: Vec<f64>, cfg: Ias15Config) -> Result<Self> {
        if x.len() != v.len() || x.is_empty() {
            return Err(PackerError::Argument(
                "IAS15 needs equally sized, non-empty position/velocity arrays".into(),
            ));
        }
        if !(t0.is_finite()
            && cfg.epsilon.is_finite()
            && cfg.epsilon > 0.0
            && cfg.min_dt.is_finite()
            && cfg.min_dt > 0.0
            && cfg.max_dt.is_finite()
            && cfg.max_dt >= cfg.min_dt
            && cfg.initial_dt.is_finite()
            && cfg.initial_dt != 0.0
            && cfg.safety.is_finite()
            && cfg.safety > 0.0
            && cfg.safety < 1.0
            && x.iter().all(|v| v.is_finite())
            && v.iter().all(|v| v.is_finite()))
        {
            return Err(PackerError::Argument("invalid IAS15 configuration".into()));
        }
        let h = radau_nodes();
        let n = x.len();
        Ok(Self {
            c: newton_to_power(&h),
            h,
            n,
            t: t0,
            csx: vec![0.0; n],
            csv: vec![0.0; n],
            b: vec![0.0; NB * n],
            dt_next: cfg.initial_dt.abs().min(cfg.max_dt),
            x,
            v,
            cfg,
            accepted: 0,
            rejected: 0,
        })
    }

    /// Current time.
    pub fn time(&self) -> f64 {
        self.t
    }

    /// Current positions.
    pub fn positions(&self) -> &[f64] {
        &self.x
    }

    /// Current velocities.
    pub fn velocities(&self) -> &[f64] {
        &self.v
    }

    /// `(accepted, rejected)` step counters.
    pub fn step_counts(&self) -> (usize, usize) {
        (self.accepted, self.rejected)
    }

    /// Integrates up to exactly `t_end` (forwards or backwards), calling `on_step` for every
    /// accepted step.
    pub fn integrate_to<A, F>(&mut self, acc: &mut A, t_end: f64, mut on_step: F) -> Result<()>
    where
        A: Acceleration + ?Sized,
        F: FnMut(&DenseStep),
    {
        if !t_end.is_finite() {
            return Err(PackerError::Argument("non-finite integration end".into()));
        }
        let dir = if t_end >= self.t { 1.0 } else { -1.0 };
        let mut dt = dir * self.dt_next.abs();
        loop {
            let remaining = t_end - self.t;
            if remaining * dir <= 1e-12 * (1.0 + self.t.abs()) {
                self.t = t_end;
                return Ok(());
            }
            if dt.abs() > remaining.abs() {
                self.rescale_b(remaining / dt);
                dt = remaining;
            }
            match self.attempt(acc, dt)? {
                Attempt::Accepted { step, dt_next } => {
                    self.accepted += 1;
                    on_step(&step);
                    self.dt_next = dt_next.abs();
                    dt = dt_next;
                }
                Attempt::Rejected { dt_retry } => {
                    self.rejected += 1;
                    dt = dt_retry;
                }
            }
        }
    }

    /// `b_k *= q^k`: same polynomial, step length scaled by `q` from the same start.
    fn rescale_b(&mut self, q: f64) {
        let n = self.n;
        let mut qk = 1.0;
        for k in 0..NB {
            qk *= q;
            for v in &mut self.b[k * n..(k + 1) * n] {
                *v *= qk;
            }
        }
    }

    fn attempt<A: Acceleration + ?Sized>(&mut self, acc: &mut A, dt: f64) -> Result<Attempt> {
        let n = self.n;
        let h = self.h;
        let c = self.c;
        let mut a = vec![0.0; 8 * n];
        acc.eval(self.t, &self.x, &self.v, &mut a[..n])?;
        if !a[..n].iter().all(|v| v.is_finite()) {
            return Err(PackerError::Numerical(
                "IAS15 acceleration produced non-finite values".into(),
            ));
        }
        let mut b = self.b.clone();
        // g from the predicted b (back-substitution of the unit-triangular conversion).
        let mut g = vec![0.0; NB * n];
        for i in 0..n {
            for k in (1..=NB).rev() {
                let mut s = b[(k - 1) * n + i];
                for kk in k + 1..=NB {
                    s -= g[(kk - 1) * n + i] * c[kk][k];
                }
                g[(k - 1) * n + i] = s;
            }
        }
        let mut xs = vec![0.0; n];
        let mut vs = vec![0.0; n];
        let mut prev_err = f64::INFINITY;
        for iter in 0..self.cfg.max_iterations {
            let b7_old: Vec<f64> = b[(NB - 1) * n..].to_vec();
            for j in 1..=NB {
                let s = h[j];
                for i in 0..n {
                    let (mut px, mut pv) = (0.5 * a[i], a[i]);
                    let mut sk = 1.0;
                    for k in 1..=NB {
                        sk *= s;
                        let bk = b[(k - 1) * n + i];
                        px += bk * sk / ((k + 1) * (k + 2)) as f64;
                        pv += bk * sk / (k + 1) as f64;
                    }
                    xs[i] = self.x[i] + s * dt * self.v[i] + s * s * dt * dt * px;
                    vs[i] = self.v[i] + s * dt * pv;
                }
                let (head, tail) = a.split_at_mut(j * n);
                acc.eval(self.t + s * dt, &xs, &vs, &mut tail[..n])?;
                if !tail[..n].iter().all(|v| v.is_finite()) {
                    return Err(PackerError::Numerical(
                        "IAS15 acceleration produced non-finite values".into(),
                    ));
                }
                for i in 0..n {
                    // Newton divided difference g_j = a[h_0..h_j].
                    let mut gj = (tail[i] - head[i]) / h[j];
                    for k in 1..j {
                        gj = (gj - g[(k - 1) * n + i]) / (h[j] - h[k]);
                    }
                    g[(j - 1) * n + i] = gj;
                    for m in 1..=NB {
                        let mut bm = 0.0;
                        for k in m..=NB {
                            bm += g[(k - 1) * n + i] * c[k][m];
                        }
                        b[(m - 1) * n + i] = bm;
                    }
                }
            }
            let max_a = a.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
            let max_db7 = b[(NB - 1) * n..]
                .iter()
                .zip(&b7_old)
                .fold(0.0_f64, |m, (x, y)| m.max((x - y).abs()));
            let err = if max_a > 0.0 { max_db7 / max_a } else { 0.0 };
            if !err.is_finite() {
                return Err(PackerError::Numerical(
                    "IAS15 predictor-corrector produced non-finite values".into(),
                ));
            }
            if err < 1e-16 || (iter >= 2 && err >= prev_err) {
                break;
            }
            prev_err = err;
        }

        // Step-size control.
        let last = &a[NB * n..];
        let max_a = last.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        let max_b7 = b[(NB - 1) * n..]
            .iter()
            .fold(0.0_f64, |m, v| m.max(v.abs()));
        let eps_b = if max_a > 0.0 { max_b7 / max_a } else { 0.0 };
        let mut dt_new = if eps_b > 0.0 {
            dt * (self.cfg.epsilon / eps_b).powf(1.0 / NB as f64)
        } else {
            dt / self.cfg.safety
        };
        if !dt_new.is_finite() {
            return Err(PackerError::Numerical(
                "IAS15 step size is not finite".into(),
            ));
        }
        let cap = self.cfg.max_dt.min(dt.abs() / self.cfg.safety);
        let lo = self.cfg.min_dt.min(cap);
        dt_new = dt_new.signum() * dt_new.abs().clamp(lo, cap);
        if dt_new.abs() < self.cfg.safety * dt.abs() && dt.abs() > self.cfg.min_dt {
            self.b = b;
            self.rescale_b(dt_new / dt);
            return Ok(Attempt::Rejected { dt_retry: dt_new });
        }

        // Accept: dense output, compensated update, predict next b.
        let mut data = Vec::with_capacity(n * DENSE_STRIDE);
        for i in 0..n {
            data.push(self.x[i]);
            data.push(self.v[i]);
            data.push(a[i]);
            for k in 0..NB {
                data.push(b[k * n + i]);
            }
            let (mut sx, mut sv) = (0.5 * a[i], a[i]);
            for k in 1..=NB {
                let bk = b[(k - 1) * n + i];
                sx += bk / ((k + 1) * (k + 2)) as f64;
                sv += bk / (k + 1) as f64;
            }
            let dx = dt * self.v[i] + dt * dt * sx;
            let dv = dt * sv;
            kahan_add(&mut self.x[i], &mut self.csx[i], dx);
            kahan_add(&mut self.v[i], &mut self.csv[i], dv);
        }
        let step = DenseStep {
            t0: self.t,
            dt,
            data,
        };
        self.t += dt;
        let q = dt_new / dt;
        for i in 0..n {
            let mut coef = [0.0; NB + 1];
            coef[0] = a[i];
            for k in 1..=NB {
                coef[k] = b[(k - 1) * n + i];
            }
            let mut qk = 1.0;
            for k in 1..=NB {
                qk *= q;
                let mut s = 0.0;
                for (m, cm) in coef.iter().enumerate().skip(k) {
                    s += cm * binom(m, k);
                }
                self.b[(k - 1) * n + i] = s * qk;
            }
        }
        Ok(Attempt::Accepted {
            step,
            dt_next: dt_new,
        })
    }
}

#[inline]
fn kahan_add(sum: &mut f64, comp: &mut f64, value: f64) {
    let y = value - *comp;
    let t = *sum + y;
    *comp = (t - *sum) - y;
    *sum = t;
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn radau_nodes_are_roots() {
        let h = radau_nodes();
        assert_eq!(h[0], 0.0);
        for w in h.windows(2) {
            assert!(w[0] < w[1]);
        }
        for s in &h[1..] {
            let x = 2.0 * s - 1.0;
            let (p8, p7) = legendre_pair(8, x);
            assert!((p8 + p7).abs() < 1e-14, "residual at {s}");
        }
        // Published IAS15 spacing (Rein & Spiegel 2015), first and last interior nodes.
        assert!((h[1] - 0.056_262_560_536_922_1).abs() < 1e-15);
        assert!((h[7] - 0.977_520_613_561_287_5).abs() < 1e-15);
    }

    #[test]
    fn newton_conversion_is_exact_for_polynomials() {
        let h = radau_nodes();
        let c = newton_to_power(&h);
        for (k, row) in c.iter().enumerate() {
            assert_eq!(row[k], 1.0);
        }
        // Product evaluated directly vs expanded.
        let s = 0.37;
        for (k, row) in c.iter().enumerate() {
            let direct: f64 = (0..k).map(|j| s - h[j]).product();
            let expanded: f64 = row
                .iter()
                .enumerate()
                .map(|(m, v)| v * s.powi(m as i32))
                .sum();
            assert!((direct - expanded).abs() < 1e-15);
        }
    }

    /// Harmonic oscillator `x'' = -x`: exact solution `cos t`.
    #[test]
    fn harmonic_oscillator_long_run() {
        let mut ode = |_t: f64, x: &[f64], _v: &[f64], a: &mut [f64]| -> Result<()> {
            a[0] = -x[0];
            Ok(())
        };
        let cfg = Ias15Config {
            initial_dt: 0.1,
            ..Ias15Config::default()
        };
        let mut it = Ias15::new(0.0, vec![1.0], vec![0.0], cfg).unwrap();
        let mut steps = Vec::new();
        it.integrate_to(&mut ode, 200.0, |s| steps.push(s.clone()))
            .unwrap();
        assert_eq!(it.time(), 200.0);
        assert!((it.positions()[0] - 200f64.cos()).abs() < 1e-12);
        assert!((it.velocities()[0] + 200f64.sin()).abs() < 1e-12);
        // Dense output inside steps.
        for st in steps.iter().step_by(7) {
            let tm = st.t0 + 0.4 * st.dt;
            assert!((st.position(0, tm) - tm.cos()).abs() < 1e-12);
            assert!((st.velocity(0, tm) + tm.sin()).abs() < 1e-12);
        }
        // Backwards to the start recovers the initial condition.
        it.integrate_to(&mut ode, 0.0, |_| {}).unwrap();
        assert!((it.positions()[0] - 1.0).abs() < 1e-12);
    }

    #[test]
    fn short_final_step_and_nan_acceleration_are_safe() {
        // Sub-min_dt integration span must not panic inside clamp().
        let mut ode = |_t: f64, x: &[f64], _v: &[f64], a: &mut [f64]| -> Result<()> {
            a[0] = -x[0];
            Ok(())
        };
        let mut it = Ias15::new(0.0, vec![1.0], vec![0.0], Ias15Config::default()).unwrap();
        it.integrate_to(&mut ode, 1e-10, |_| {}).unwrap();
        assert!((it.positions()[0] - 1.0).abs() < 1e-14);

        // Invalid config (max_dt < min_dt) rejected upfront.
        let bad_cfg = Ias15Config {
            min_dt: 1.0,
            max_dt: 0.5,
            ..Ias15Config::default()
        };
        assert!(Ias15::new(0.0, vec![1.0], vec![0.0], bad_cfg).is_err());

        // NaN acceleration must return Err rather than silently producing NaN positions.
        let mut nan_ode = |_t: f64, _x: &[f64], _v: &[f64], a: &mut [f64]| -> Result<()> {
            a[0] = f64::NAN;
            Ok(())
        };
        let mut it2 = Ias15::new(0.0, vec![1.0], vec![0.0], Ias15Config::default()).unwrap();
        assert!(it2.integrate_to(&mut nan_ode, 1.0, |_| {}).is_err());
    }
}
