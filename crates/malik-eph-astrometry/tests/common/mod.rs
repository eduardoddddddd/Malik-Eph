//! Shared test support: a minimal JSON reader for the NASA JPL Horizons fixture and a mock
//! [`EphemerisSource`] that propagates the fixture's genuine JPL barycentric state vectors.
//!
//! The fixture `tests/fixtures/nasa_horizons_reference.json` provides, for each epoch, the
//! barycentric ICRS state vectors (Sun, Moon, Earth, EMB, Mercury, Venus, Chiron, asteroids) at
//! the nominal TDB instant. The mock propagates each vector over the small interval needed
//! (ΔT + light-time + speed step, < 0.2 d) with an RK4 two-body integrator (Sun for
//! heliocentric bodies; Earth+Moon plus the solar tide for the geocentric Moon).

#![allow(dead_code)]

use std::collections::HashMap;

use malik_eph_astrometry::EphemerisSource;
use malik_eph_core::{
    Body, EphError, JulianDate, QualityFlag, StateVector, Vec3, EMRAT_DE441, GM_SUN_AU3_PER_DAY2,
};
use malik_eph_time::{ut1_to_tt, utc_to_tt};

// ── Minimal JSON reader (objects, arrays, strings, numbers) ────────────────────────────────

#[derive(Debug, Clone)]
pub enum Json {
    Num(f64),
    Str(String),
    Arr(Vec<Json>),
    Obj(Vec<(String, Json)>),
    Other,
}

impl Json {
    pub fn get(&self, key: &str) -> Option<&Json> {
        match self {
            Json::Obj(kv) => kv.iter().find(|(k, _)| k == key).map(|(_, v)| v),
            _ => None,
        }
    }
    pub fn num(&self, key: &str) -> f64 {
        match self.get(key) {
            Some(Json::Num(x)) => *x,
            other => panic!("field {key} is not a number: {other:?}"),
        }
    }
    pub fn str(&self, key: &str) -> &str {
        match self.get(key) {
            Some(Json::Str(s)) => s,
            other => panic!("field {key} is not a string: {other:?}"),
        }
    }
    pub fn arr(&self, key: &str) -> &[Json] {
        match self.get(key) {
            Some(Json::Arr(a)) => a,
            other => panic!("field {key} is not an array: {other:?}"),
        }
    }
}

struct Parser<'a> {
    s: &'a [u8],
    i: usize,
}

impl Parser<'_> {
    fn ws(&mut self) {
        while self.i < self.s.len() && self.s[self.i].is_ascii_whitespace() {
            self.i += 1;
        }
    }

    fn value(&mut self) -> Json {
        self.ws();
        match self.s[self.i] {
            b'{' => {
                self.i += 1;
                let mut kv = Vec::new();
                loop {
                    self.ws();
                    if self.s[self.i] == b'}' {
                        self.i += 1;
                        break;
                    }
                    let Json::Str(k) = self.value() else {
                        panic!("bad key")
                    };
                    self.ws();
                    assert_eq!(self.s[self.i], b':');
                    self.i += 1;
                    let v = self.value();
                    kv.push((k, v));
                    self.ws();
                    if self.s[self.i] == b',' {
                        self.i += 1;
                    }
                }
                Json::Obj(kv)
            }
            b'[' => {
                self.i += 1;
                let mut a = Vec::new();
                loop {
                    self.ws();
                    if self.s[self.i] == b']' {
                        self.i += 1;
                        break;
                    }
                    a.push(self.value());
                    self.ws();
                    if self.s[self.i] == b',' {
                        self.i += 1;
                    }
                }
                Json::Arr(a)
            }
            b'"' => {
                self.i += 1;
                let start = self.i;
                while self.s[self.i] != b'"' {
                    if self.s[self.i] == b'\\' {
                        self.i += 1;
                    }
                    self.i += 1;
                }
                let out = String::from_utf8_lossy(&self.s[start..self.i]).into_owned();
                self.i += 1;
                Json::Str(out)
            }
            b't' | b'f' | b'n' => {
                while self.i < self.s.len() && self.s[self.i].is_ascii_alphabetic() {
                    self.i += 1;
                }
                Json::Other
            }
            _ => {
                let start = self.i;
                while self.i < self.s.len()
                    && matches!(
                        self.s[self.i],
                        b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E'
                    )
                {
                    self.i += 1;
                }
                let txt = std::str::from_utf8(&self.s[start..self.i]).unwrap();
                Json::Num(txt.parse().unwrap_or_else(|_| panic!("bad number {txt}")))
            }
        }
    }
}

pub fn load_fixture() -> Json {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/fixtures/nasa_horizons_reference.json"
    );
    let bytes = std::fs::read(path).expect("NASA Horizons fixture missing");
    Parser { s: &bytes, i: 0 }.value()
}

// ── Mock provider: NASA vectors propagated with RK4 two-body dynamics ──────────────────────

/// `GM_Earth + GM_Moon` (DE440), AU^3/day^2.
const GM_EMB: f64 = 0.899_701_139_019_987e-9;

#[derive(Clone, Copy)]
pub struct Pv {
    pub r: Vec3,
    pub v: Vec3,
}

fn rk4<F: Fn(f64, Vec3) -> Vec3>(mut s: Pv, dt: f64, acc: F) -> Pv {
    if dt == 0.0 {
        return s;
    }
    let n = ((dt.abs() / 0.001).ceil() as usize).max(1);
    let h = dt / n as f64;
    let mut t = 0.0;
    for _ in 0..n {
        let (r, v) = (s.r, s.v);
        let k1v = acc(t, r);
        let k1r = v;
        let k2v = acc(t + h / 2.0, r + k1r * (h / 2.0));
        let k2r = v + k1v * (h / 2.0);
        let k3v = acc(t + h / 2.0, r + k2r * (h / 2.0));
        let k3r = v + k2v * (h / 2.0);
        let k4v = acc(t + h, r + k3r * h);
        let k4r = v + k3v * h;
        s = Pv {
            r: r + (k1r + k2r * 2.0 + k3r * 2.0 + k4r) * (h / 6.0),
            v: v + (k1v + k2v * 2.0 + k3v * 2.0 + k4v) * (h / 6.0),
        };
        t += h;
    }
    s
}

fn kepler_acc(gm: f64, r: Vec3) -> Vec3 {
    let d = r.norm();
    r * (-gm / (d * d * d))
}

/// Barycentric NASA states of every fixture body at one nominal epoch.
pub struct NasaSnapshot {
    /// Nominal epoch (TDB, and the same numeric value is the nominal UT of the apparent rows).
    pub t0: f64,
    /// Calendar key `YYYY-Mon-DD hh:mm:ss`.
    pub key: String,
    /// Barycentric states at `t0` keyed by fixture body name.
    pub states: HashMap<String, Pv>,
}

impl NasaSnapshot {
    fn sun(&self, dt: f64) -> Pv {
        let s = self.states["Sun"];
        Pv {
            r: s.r + s.v * dt,
            v: s.v,
        }
    }

    fn heliocentric(&self, name: &str, gm: f64, dt: f64) -> Pv {
        let sun0 = self.states["Sun"];
        let b = self.states[name];
        let h0 = Pv {
            r: b.r - sun0.r,
            v: b.v - sun0.v,
        };
        let h = rk4(h0, dt, |_, r| kepler_acc(gm, r));
        let s = self.sun(dt);
        Pv {
            r: s.r + h.r,
            v: s.v + h.v,
        }
    }

    fn moon_geocentric(&self, dt: f64) -> Pv {
        let m = self.states["Moon"];
        let e = self.states["Earth"];
        let sun0 = self.states["Sun"];
        let g0 = Pv {
            r: m.r - e.r,
            v: m.v - e.v,
        };
        let e_h = e.r - sun0.r;
        let e_hv = e.v - sun0.v;
        rk4(g0, dt, |t, r| {
            let earth_from_sun = e_h + e_hv * t;
            kepler_acc(GM_EMB, r) + kepler_acc(GM_SUN_AU3_PER_DAY2, earth_from_sun + r)
                - kepler_acc(GM_SUN_AU3_PER_DAY2, earth_from_sun)
        })
    }

    /// Nominal UT of the snapshot converted to TT the way Horizons labels "UT":
    /// UTC (leap seconds) from 1962 on, UT1 with ΔT before.
    pub fn nominal_tt(&self) -> JulianDate {
        let jd = JulianDate::from_f64(self.t0);
        if self.t0 >= UTC_ERA_START_JD {
            utc_to_tt(jd)
        } else {
            ut1_to_tt(jd)
        }
    }
}

/// 1962-01-01: start of Horizons' UTC/EOP era.
pub const UTC_ERA_START_JD: f64 = 2_437_665.5;

impl EphemerisSource for NasaSnapshot {
    fn state(
        &self,
        body: Body,
        jd_tdb: JulianDate,
    ) -> Result<(StateVector, QualityFlag), EphError> {
        let dt = (jd_tdb.high - self.t0) + jd_tdb.low;
        assert!(dt.abs() < 0.2, "mock propagation interval too long: {dt}");
        let pv = match body {
            Body::Sun => self.sun(dt),
            Body::Moon => self.moon_geocentric(dt),
            Body::EarthMoonBarycenter => self.heliocentric("EMB", GM_SUN_AU3_PER_DAY2 + GM_EMB, dt),
            _ => {
                let name = format!("{body:?}");
                if !self.states.contains_key(&name) {
                    return Err(EphError::UnsupportedBody(body));
                }
                self.heliocentric(&name, GM_SUN_AU3_PER_DAY2, dt)
            }
        };
        Ok((
            StateVector {
                pos: pv.r,
                vel: pv.v,
                acc: Vec3::ZERO,
            },
            QualityFlag::Observational,
        ))
    }

    fn emrat(&self) -> f64 {
        EMRAT_DE441
    }
}

pub fn body_from_name(name: &str) -> Body {
    match name {
        "Sun" => Body::Sun,
        "Moon" => Body::Moon,
        "Mercury" => Body::Mercury,
        "Venus" => Body::Venus,
        "Mars" => Body::Mars,
        "Jupiter" => Body::Jupiter,
        "Chiron" => Body::Chiron,
        "Ceres" => Body::Ceres,
        "Pallas" => Body::Pallas,
        "Juno" => Body::Juno,
        "Vesta" => Body::Vesta,
        other => panic!("unknown body {other}"),
    }
}

/// Snapshots keyed by calendar string `YYYY-Mon-DD hh:mm:ss` (era prefix stripped).
pub fn snapshots(fx: &Json) -> HashMap<String, NasaSnapshot> {
    let mut out: HashMap<String, NasaSnapshot> = HashMap::new();
    for v in fx.arr("barycentric_vectors") {
        let date = v.str("date_tdb");
        let key = date.trim_start_matches("A.D. ").trim_start_matches("B.C. ")[..20].to_string();
        let t0 = v.num("jd_tdb");
        let snap = out.entry(key.clone()).or_insert_with(|| NasaSnapshot {
            t0,
            key,
            states: HashMap::new(),
        });
        assert_eq!(snap.t0, t0);
        snap.states.insert(
            v.str("body").to_string(),
            Pv {
                r: Vec3::new(v.num("x_au"), v.num("y_au"), v.num("z_au")),
                v: Vec3::new(v.num("vx_au_d"), v.num("vy_au_d"), v.num("vz_au_d")),
            },
        );
    }
    out
}
