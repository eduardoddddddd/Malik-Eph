//! NASA JPL Horizons REST client (`https://ssd.jpl.nasa.gov/api/horizons.api`, public domain
//! US Government service) for barycentric ICRF state vectors.
//!
//! Requests use `EPHEM_TYPE=VECTORS`, `REF_PLANE=FRAME` (ICRF equator), `OUT_UNITS=AU-D`,
//! `TIME_TYPE=TDB`, `VEC_TABLE=2` (state) and `CSV_FORMAT=YES`, so every data row between
//! `$$SOE` / `$$EOE` reads `JDTDB, Calendar Date, X, Y, Z, VX, VY, VZ,`. Parsing is fully
//! offline-testable; only [`fetch_vectors`] touches the network.

use malik_eph_core::{Body, Vec3};

use crate::ephemeris::{PosVel, TabulatedStates};
use crate::error::{PackerError, Result};

/// Base URL of the Horizons API.
pub const HORIZONS_URL: &str = "https://ssd.jpl.nasa.gov/api/horizons.api";

/// Maximum rows requested per call (Horizons caps output at ~90 000 lines).
pub const MAX_ROWS_PER_REQUEST: usize = 50_000;

/// Horizons `COMMAND` for a body (`;` marks small-body designations).
pub fn horizons_command(body: Body) -> Option<&'static str> {
    Some(match body {
        Body::Sun => "10",
        Body::Mercury => "1",
        Body::Venus => "2",
        Body::EarthMoonBarycenter => "3",
        Body::Earth => "399",
        Body::Moon => "301",
        Body::Mars => "4",
        Body::Jupiter => "5",
        Body::Saturn => "6",
        Body::Uranus => "7",
        Body::Neptune => "8",
        Body::Pluto => "9",
        Body::Chiron => "2060;",
        Body::Pholus => "5145;",
        Body::Ceres => "1;",
        Body::Pallas => "2;",
        Body::Juno => "3;",
        Body::Vesta => "4;",
        _ => return None,
    })
}

/// Horizons `CENTER` matching the JPL storage convention (geocentric Moon, SSB otherwise).
pub fn horizons_center(body: Body) -> &'static str {
    if body == Body::Moon {
        "500@399"
    } else {
        "500@0"
    }
}

/// Time selection of a vectors request.
#[derive(Debug, Clone, PartialEq)]
pub enum TimeSpec {
    /// Explicit list of TDB Julian Dates (`TLIST`).
    List(Vec<f64>),
    /// Uniform grid `start..=stop` every `step_days` (`START_TIME`/`STOP_TIME`/`STEP_SIZE`).
    Range {
        start: f64,
        stop: f64,
        step_days: f64,
    },
}

/// A Horizons vectors request.
#[derive(Debug, Clone, PartialEq)]
pub struct VectorsQuery {
    pub command: String,
    pub center: String,
    pub time: TimeSpec,
}

impl VectorsQuery {
    /// Request for `body` in the JPL storage convention.
    pub fn for_body(body: Body, time: TimeSpec) -> Result<Self> {
        let command = horizons_command(body).ok_or_else(|| {
            PackerError::Argument(format!("{body:?} has no Horizons designation"))
        })?;
        Ok(Self {
            command: command.to_string(),
            center: horizons_center(body).to_string(),
            time,
        })
    }

    /// `(key, value)` query parameters (values already quoted as Horizons expects).
    pub fn params(&self) -> Vec<(&'static str, String)> {
        let q = |s: &str| format!("'{s}'");
        let mut p = vec![
            ("format", "json".to_string()),
            ("COMMAND", q(&self.command)),
            ("OBJ_DATA", q("NO")),
            ("MAKE_EPHEM", q("YES")),
            ("EPHEM_TYPE", q("VECTORS")),
            ("CENTER", q(&self.center)),
            ("REF_PLANE", q("FRAME")),
            ("REF_SYSTEM", q("ICRF")),
            ("VEC_TABLE", q("2")),
            ("VEC_CORR", q("NONE")),
            ("OUT_UNITS", q("AU-D")),
            ("CSV_FORMAT", q("YES")),
            ("VEC_LABELS", q("NO")),
            ("TIME_TYPE", q("TDB")),
        ];
        match &self.time {
            TimeSpec::List(jds) => {
                let list = jds
                    .iter()
                    .map(|j| format!("{j:.9}"))
                    .collect::<Vec<_>>()
                    .join(" ");
                p.push(("TLIST_TYPE", q("JD")));
                p.push(("TLIST", q(&list)));
            }
            TimeSpec::Range {
                start,
                stop,
                step_days,
            } => {
                p.push(("START_TIME", q(&format!("JD {start:.9}"))));
                p.push(("STOP_TIME", q(&format!("JD {stop:.9}"))));
                p.push(("STEP_SIZE", q(&step_size(*step_days))));
            }
        }
        p
    }

    /// Full request URL (percent-encoded).
    pub fn url(&self) -> String {
        let qs = self
            .params()
            .iter()
            .map(|(k, v)| format!("{k}={}", percent_encode(v)))
            .collect::<Vec<_>>()
            .join("&");
        format!("{HORIZONS_URL}?{qs}")
    }
}

/// Horizons `STEP_SIZE` for a step in days (minutes when fractional).
fn step_size(days: f64) -> String {
    if (days - days.round()).abs() < 1e-12 && days >= 1.0 {
        format!("{} d", days.round() as i64)
    } else {
        format!("{} m", (days * 1440.0).round().max(1.0) as i64)
    }
}

fn percent_encode(s: &str) -> String {
    let mut out = String::with_capacity(s.len() * 3);
    for b in s.bytes() {
        if b.is_ascii_alphanumeric() || b"-_.~".contains(&b) {
            out.push(b as char);
        } else {
            out.push_str(&format!("%{b:02X}"));
        }
    }
    out
}

/// One parsed Horizons row.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HorizonsRow {
    pub jd_tdb: f64,
    pub state: PosVel,
}

/// Extracts the `result` text of a Horizons JSON response (or reports its `error`).
pub fn result_text(json: &str) -> Result<String> {
    let v: serde_json::Value = serde_json::from_str(json)
        .map_err(|e| PackerError::Parse(format!("Horizons JSON: {e}")))?;
    if let Some(err) = v.get("error").and_then(|e| e.as_str()) {
        return Err(PackerError::Network(format!("Horizons error: {err}")));
    }
    v.get("result")
        .and_then(|r| r.as_str())
        .map(str::to_string)
        .ok_or_else(|| PackerError::Parse("Horizons JSON without `result`".into()))
}

/// Parses the CSV vector table between `$$SOE` and `$$EOE`.
pub fn parse_vectors(result: &str) -> Result<Vec<HorizonsRow>> {
    let soe = result.find("$$SOE").ok_or_else(|| {
        let hint: String = result.lines().rev().take(6).collect::<Vec<_>>().join(" | ");
        PackerError::Parse(format!("Horizons output without $$SOE ({hint})"))
    })?;
    let eoe = result[soe..]
        .find("$$EOE")
        .map(|i| soe + i)
        .ok_or_else(|| PackerError::Parse("Horizons output without $$EOE".into()))?;
    let mut rows = Vec::new();
    for line in result[soe + 5..eoe].lines() {
        let line = line.trim();
        if line.is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split(',').map(str::trim).collect();
        if f.len() < 8 {
            return Err(PackerError::Parse(format!(
                "Horizons row too short: `{line}`"
            )));
        }
        let num = |s: &str| {
            s.parse::<f64>()
                .map_err(|_| PackerError::Parse(format!("Horizons number `{s}`")))
        };
        rows.push(HorizonsRow {
            jd_tdb: num(f[0])?,
            state: PosVel::new(
                Vec3::new(num(f[2])?, num(f[3])?, num(f[4])?),
                Vec3::new(num(f[5])?, num(f[6])?, num(f[7])?),
            ),
        });
    }
    if rows.is_empty() {
        return Err(PackerError::Parse("Horizons returned no vectors".into()));
    }
    Ok(rows)
}

/// Writes rows in the CSV layout read back by [`parse_vectors`] (exact `f64` round trip).
pub fn write_vectors(body: Body, rows: &[HorizonsRow]) -> String {
    use std::fmt::Write;
    let mut out = format!(
        "NASA/JPL Horizons API vectors, ICRF, AU, AU/day, TDB\n\
         Target: {body:?} ({}) Center: {}\n\
         JDTDB, Calendar Date (omitted), X, Y, Z, VX, VY, VZ,\n$$SOE\n",
        horizons_command(body).unwrap_or("?"),
        horizons_center(body)
    );
    for r in rows {
        let (p, v) = (r.state.pos, r.state.vel);
        writeln!(
            out,
            "{:.9}, , {:e}, {:e}, {:e}, {:e}, {:e}, {:e},",
            r.jd_tdb, p.x, p.y, p.z, v.x, v.y, v.z
        )
        .expect("writing to a String cannot fail");
    }
    out.push_str("$$EOE\n");
    out
}

/// Performs one HTTP request and parses the vectors (network access).
pub fn fetch_vectors(query: &VectorsQuery) -> Result<Vec<HorizonsRow>> {
    let mut req = ureq::get(HORIZONS_URL).timeout(std::time::Duration::from_secs(300));
    for (k, v) in query.params() {
        req = req.query(k, &v);
    }
    let body = req
        .call()
        .map_err(|e| PackerError::Network(e.to_string()))?
        .into_string()
        .map_err(|e| PackerError::Network(e.to_string()))?;
    parse_vectors(&result_text(&body)?)
}

/// Fetches a uniform table for `body`, splitting into requests of at most
/// [`MAX_ROWS_PER_REQUEST`] rows (network access).
pub fn fetch_table(body: Body, start: f64, stop: f64, step_days: f64) -> Result<TabulatedStates> {
    if !(stop > start && step_days > 0.0) {
        return Err(PackerError::Argument("invalid Horizons time range".into()));
    }
    let chunk = step_days * (MAX_ROWS_PER_REQUEST - 1) as f64;
    let mut rows = Vec::new();
    let mut t = start;
    while t < stop {
        let t1 = (t + chunk).min(stop);
        let q = VectorsQuery::for_body(
            body,
            TimeSpec::Range {
                start: t,
                stop: t1,
                step_days,
            },
        )?;
        rows.extend(fetch_vectors(&q)?.into_iter().map(|r| (r.jd_tdb, r.state)));
        t = t1;
    }
    TabulatedStates::new(rows)
}

/// Fetches single states of `body` at the given epochs (network access).
pub fn fetch_states(body: Body, epochs: &[f64]) -> Result<Vec<HorizonsRow>> {
    fetch_vectors(&VectorsQuery::for_body(
        body,
        TimeSpec::List(epochs.to_vec()),
    )?)
}

#[cfg(test)]
mod tests {
    use super::*;

    const SAMPLE: &str = r#"{"signature":{"source":"NASA/JPL Horizons API","version":"1.2"},"result":"*******\nTarget body name: 1 Ceres (A801 AA)\n$$SOE\n2451545.000000000, A.D. 2000-Jan-01 12:00:00.0000, -2.377688419283057E+00,  8.003434398591540E-01,  8.315542066096426E-01, -3.698058189813466E-03, -9.016489316009047E-03, -3.369617463434620E-03,\n2451546.000000000, A.D. 2000-Jan-02 00:00:00.0000, -2.381383606839063E+00,  7.913245829478310E-01,  8.281833396386200E-01, -3.692248155066543E-03, -9.021269609773260E-03, -3.372146005497398E-03,\n$$EOE\n*******\n"}"#;

    #[test]
    fn parses_json_csv_vectors() {
        let rows = parse_vectors(&result_text(SAMPLE).unwrap()).unwrap();
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[0].jd_tdb, 2_451_545.0);
        assert!((rows[0].state.pos.x + 2.377_688_419_283_057).abs() < 1e-15);
        assert!((rows[1].state.vel.z + 3.372_146_005_497_398e-3).abs() < 1e-18);
    }

    #[test]
    fn written_tables_parse_back_exactly() {
        let rows = parse_vectors(&result_text(SAMPLE).unwrap()).unwrap();
        assert_eq!(
            parse_vectors(&write_vectors(Body::Pholus, &rows)).unwrap(),
            rows
        );
    }

    #[test]
    fn reports_api_errors() {
        let e = result_text(r#"{"error":"bad COMMAND"}"#).unwrap_err();
        assert!(matches!(e, PackerError::Network(_)));
        assert!(parse_vectors("no table here").is_err());
    }

    #[test]
    fn builds_queries() {
        let q = VectorsQuery::for_body(Body::Chiron, TimeSpec::List(vec![2_305_447.5])).unwrap();
        let url = q.url();
        assert!(url.starts_with(HORIZONS_URL));
        assert!(url.contains("COMMAND=%272060%3B%27"));
        assert!(url.contains("CENTER=%27500%400%27"));
        assert!(url.contains("TLIST=%272305447.500000000%27"));
        let m = VectorsQuery::for_body(
            Body::Moon,
            TimeSpec::Range {
                start: 2_451_545.0,
                stop: 2_451_546.0,
                step_days: 0.25,
            },
        )
        .unwrap();
        let p = m.params();
        assert!(p.contains(&("CENTER", "'500@399'".to_string())));
        assert!(p.contains(&("STEP_SIZE", "'360 m'".to_string())));
        assert_eq!(step_size(10.0), "10 d");
    }
}
