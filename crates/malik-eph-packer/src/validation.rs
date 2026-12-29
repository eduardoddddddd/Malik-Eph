//! Massive validation against NASA JPL Horizons (Hito 9).
//!
//! # Fixture (`tests/fixtures/nasa_horizons_validation.json`)
//! For every body (Sun, Moon, Mercury .. Pluto, Chiron, Ceres, Pallas, Juno, Vesta, plus the
//! Earth for the vectors) and every epoch of [`validation_epochs`]:
//! - barycentric ICRF state vectors (`EPHEM_TYPE=VECTORS`, `CENTER=500@0`, TDB, AU, AU/day);
//! - apparent geocentric places (`EPHEM_TYPE=OBSERVER`, `CENTER=500@399`, `TIME_TYPE=TT`,
//!   quantities 2 / 20 / 31: apparent RA/Dec of date, range + range-rate and apparent ecliptic
//!   longitude/latitude of date), `EXTRA_PREC=YES`.
//!
//! Epochs cover antiquity (−3000 .. 1550, DE441), the modern era 1600 .. 2500 (dense inside the
//! `de440s.bsp` span 1850 .. 2150) and the future 2500 .. 3000. Minor bodies only inside the
//! JPL small-body arc 1600 .. 2500. Observer epochs are TT Julian Dates numerically equal to
//! the TDB vector epochs (|TT − TDB| < 2 ms).
//!
//! # Checks
//! - [`compare_apparent`]: any [`EphemerisSource`] (a `de440s` `.meph`, or the self-contained
//!   window pack built from the fixture vectors) through the full `malik-eph-astrometry`
//!   reduction against the Horizons apparent places (great-circle errors in arcsec).
//! - [`de440s`]: download of the official NASA `de440s.bsp`, full re-pack into `.meph`.

use std::path::Path;

use malik_eph_astrometry::{to_spherical, vector_in_frame, EphemerisSource};
use malik_eph_core::{Body, CoordFrame, JulianDate, Vec3};
use serde::{Deserialize, Serialize};

use crate::constants::{body_from_name, body_name};
use crate::error::{PackerError, Result};
use crate::horizons::{result_text, HORIZONS_URL};
use crate::reference::{Fixture, FixtureVector};

/// Bodies with apparent places in the validation fixture.
pub const APPARENT_BODIES: [Body; 15] = [
    Body::Sun,
    Body::Moon,
    Body::Mercury,
    Body::Venus,
    Body::Mars,
    Body::Jupiter,
    Body::Saturn,
    Body::Uranus,
    Body::Neptune,
    Body::Pluto,
    Body::Chiron,
    Body::Ceres,
    Body::Pallas,
    Body::Juno,
    Body::Vesta,
];

/// Lower edge of the JPL small-body arc used for minor bodies (1600-01-02).
pub const MINOR_FIXTURE_START: f64 = 2_305_448.5;
/// Upper edge of the JPL small-body arc used for minor bodies (2499-12-31).
pub const MINOR_FIXTURE_END: f64 = 2_634_165.5;
/// Inner span of `de440s.bsp` used for the dense modern grid (1850-01-10 .. 2150-01-05).
pub const DE440S_GRID: (f64, f64) = (2_396_766.5, 2_506_336.5);

/// Is `body` a JPL small body (Horizons small-body arc only)?
pub fn is_minor(body: Body) -> bool {
    matches!(
        body,
        Body::Chiron | Body::Pholus | Body::Ceres | Body::Pallas | Body::Juno | Body::Vesta
    )
}

/// Horizons `COMMAND` used by the fixture (planets as system barycenters, like DE).
pub fn fixture_command(body: Body) -> Option<&'static str> {
    Some(match body {
        Body::Sun => "10",
        Body::Moon => "301",
        Body::Earth => "399",
        Body::Mercury => "199",
        Body::Venus => "299",
        Body::Mars => "4",
        Body::Jupiter => "5",
        Body::Saturn => "6",
        Body::Uranus => "7",
        Body::Neptune => "8",
        Body::Pluto => "9",
        Body::Chiron => "2060;",
        Body::Ceres => "1;",
        Body::Pallas => "2;",
        Body::Juno => "3;",
        Body::Vesta => "4;",
        _ => return None,
    })
}

/// Deterministic epoch plan `(jd, minor bodies included)`.
///
/// - 46 ancient / medieval epochs, −3000 .. 1550 (planets, Sun, Moon);
/// - 24 epochs 1600 .. 1850, 220 inside `de440s` 1850 .. 2150, 36 epochs 2150 .. 2500;
/// - 20 future epochs 2500 .. 3000 (planets, Sun, Moon).
///
/// Times of day follow the golden-ratio sequence (rounded to 1e-4 d) so every phase of the
/// Moon's diurnal / monthly motion is sampled.
pub fn validation_epochs() -> Vec<(f64, bool)> {
    let mut out = Vec::new();
    let mut k = 0usize;
    let mut grid = |a: f64, b: f64, n: usize, minor: bool, out: &mut Vec<(f64, bool)>| {
        let step = (b - a) / (n - 1) as f64;
        for i in 0..n {
            let frac = ((k as f64 * 0.618_033_988_749_895).fract() * 1e4).round() / 1e4;
            k += 1;
            let jd = (a + i as f64 * step).floor() + 0.5 + frac.min(0.9999);
            let jd = jd.min(b);
            out.push((
                jd,
                minor && (MINOR_FIXTURE_START..=MINOR_FIXTURE_END).contains(&jd),
            ));
        }
    };
    // −3000-01-01 (≈ JD 625 673) .. 1550.
    grid(625_700.0, 2_287_000.0, 46, false, &mut out);
    grid(MINOR_FIXTURE_START, 2_396_700.0, 24, true, &mut out);
    grid(DE440S_GRID.0, DE440S_GRID.1, 220, true, &mut out);
    grid(2_506_400.0, MINOR_FIXTURE_END - 1.0, 36, true, &mut out);
    // 2500 .. 3000-01-01 (JD 2 816 787.5).
    grid(2_634_300.0, 2_816_700.0, 20, false, &mut out);
    out
}

/// One apparent geocentric Horizons row: `[jd_tt, ra_deg, dec_deg, delta_au, deldot_km_s,
/// ecl_lon_deg, ecl_lat_deg]`.
pub type ApparentRow = [f64; 7];
/// One barycentric Horizons vector: `[jd_tdb, x, y, z, vx, vy, vz]` (AU, AU/day).
pub type VectorRow = [f64; 7];

/// Per-body data of the validation fixture.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BodyRecord {
    pub body: String,
    pub horizons_command: String,
    pub vectors: Vec<VectorRow>,
    #[serde(default)]
    pub apparent: Vec<ApparentRow>,
}

/// The massive NASA JPL Horizons validation fixture.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ValidationFixture {
    pub source: String,
    pub description: String,
    pub bodies: Vec<BodyRecord>,
}

impl ValidationFixture {
    /// Parses the fixture JSON.
    pub fn parse(json: &str) -> Result<Self> {
        serde_json::from_str(json).map_err(|e| PackerError::Parse(format!("fixture JSON: {e}")))
    }

    /// Loads the fixture from disk.
    pub fn load(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| PackerError::Io(format!("{}: {e}", path.display())))?;
        Self::parse(&text)
    }

    /// Record of `body`.
    pub fn record(&self, body: Body) -> Option<&BodyRecord> {
        self.bodies
            .iter()
            .find(|r| body_from_name(&r.body) == Some(body))
    }

    /// Total number of apparent rows.
    pub fn apparent_count(&self) -> usize {
        self.bodies.iter().map(|r| r.apparent.len()).sum()
    }

    /// Total number of barycentric vectors.
    pub fn vector_count(&self) -> usize {
        self.bodies.iter().map(|r| r.vectors.len()).sum()
    }

    /// Barycentric vectors as a [`Fixture`] (input of the local-window mini-pack).
    pub fn as_reference_fixture(&self) -> Fixture {
        let mut barycentric_vectors = Vec::new();
        for r in &self.bodies {
            for v in &r.vectors {
                barycentric_vectors.push(FixtureVector {
                    body: r.body.clone(),
                    jd_tdb: v[0],
                    date_tdb: String::new(),
                    x_au: v[1],
                    y_au: v[2],
                    z_au: v[3],
                    vx_au_d: v[4],
                    vy_au_d: v[5],
                    vz_au_d: v[6],
                });
            }
        }
        Fixture {
            source: self.source.clone(),
            barycentric_vectors,
            apparent_geocentric: Vec::new(),
        }
    }
}

// ── Horizons OBSERVER requests ───────────────────────────────────────────────────────────────

/// Query parameters of an apparent geocentric OBSERVER table at TT Julian Dates.
pub fn observer_params(command: &str, jd_tt: &[f64]) -> Vec<(&'static str, String)> {
    let q = |s: &str| format!("'{s}'");
    let list = jd_tt
        .iter()
        .map(|j| format!("{j:.6}"))
        .collect::<Vec<_>>()
        .join(" ");
    vec![
        ("format", "json".to_string()),
        ("COMMAND", q(command)),
        ("OBJ_DATA", q("NO")),
        ("MAKE_EPHEM", q("YES")),
        ("EPHEM_TYPE", q("OBSERVER")),
        ("CENTER", q("500@399")),
        ("TLIST_TYPE", q("JD")),
        ("TLIST", q(&list)),
        ("TIME_TYPE", q("TT")),
        ("CAL_FORMAT", q("JD")),
        ("QUANTITIES", q("2,20,31")),
        ("ANG_FORMAT", q("DEG")),
        ("EXTRA_PREC", q("YES")),
        ("APPARENT", q("AIRLESS")),
        ("CSV_FORMAT", q("YES")),
    ]
}

/// Query parameters of barycentric ICRF vectors at TDB Julian Dates.
pub fn vector_params(command: &str, jd_tdb: &[f64]) -> Vec<(&'static str, String)> {
    let q = |s: &str| format!("'{s}'");
    let list = jd_tdb
        .iter()
        .map(|j| format!("{j:.6}"))
        .collect::<Vec<_>>()
        .join(" ");
    vec![
        ("format", "json".to_string()),
        ("COMMAND", q(command)),
        ("OBJ_DATA", q("NO")),
        ("MAKE_EPHEM", q("YES")),
        ("EPHEM_TYPE", q("VECTORS")),
        ("CENTER", q("500@0")),
        ("REF_PLANE", q("FRAME")),
        ("REF_SYSTEM", q("ICRF")),
        ("VEC_TABLE", q("2")),
        ("VEC_CORR", q("NONE")),
        ("OUT_UNITS", q("AU-D")),
        ("CSV_FORMAT", q("YES")),
        ("VEC_LABELS", q("NO")),
        ("TIME_TYPE", q("TDB")),
        ("TLIST_TYPE", q("JD")),
        ("TLIST", q(&list)),
    ]
}

/// Data lines between `$$SOE` and `$$EOE` plus the CSV header line preceding the table.
fn table_lines(result: &str) -> Result<(Option<&str>, Vec<&str>)> {
    let soe = result.find("$$SOE").ok_or_else(|| {
        let hint: String = result.lines().rev().take(8).collect::<Vec<_>>().join(" | ");
        PackerError::Parse(format!("Horizons output without $$SOE ({hint})"))
    })?;
    let eoe = result[soe..]
        .find("$$EOE")
        .map(|i| soe + i)
        .ok_or_else(|| PackerError::Parse("Horizons output without $$EOE".into()))?;
    let header = result[..soe]
        .lines()
        .rev()
        .find(|l| l.contains(',') && !l.trim_start().starts_with('*'));
    let rows = result[soe + 5..eoe]
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty())
        .collect();
    Ok((header, rows))
}

fn num(s: &str) -> Result<f64> {
    s.trim()
        .parse::<f64>()
        .map_err(|_| PackerError::Parse(format!("Horizons number `{s}`")))
}

/// Parses an OBSERVER CSV table (quantities 2, 20, 31 in degrees, `CAL_FORMAT=JD`).
pub fn parse_observer(result: &str) -> Result<Vec<ApparentRow>> {
    let (header, rows) = table_lines(result)?;
    let header =
        header.ok_or_else(|| PackerError::Parse("observer table without header".into()))?;
    let cols: Vec<&str> = header.split(',').map(str::trim).collect();
    let find = |pred: &dyn Fn(&str) -> bool, what: &str| {
        cols.iter().position(|c| pred(c)).ok_or_else(|| {
            PackerError::Parse(format!("observer column `{what}` missing in `{header}`"))
        })
    };
    let i_jd = find(&|c| c.starts_with("Date") && c.contains("JD"), "Date JD")?;
    let i_ra = find(&|c| c.starts_with("R.A."), "R.A.")?;
    let i_dec = find(&|c| c.starts_with("DEC"), "DEC")?;
    let i_delta = find(&|c| c == "delta", "delta")?;
    let i_deldot = find(&|c| c == "deldot", "deldot")?;
    let i_lon = find(&|c| c.starts_with("ObsEcLon"), "ObsEcLon")?;
    let i_lat = find(&|c| c.starts_with("ObsEcLat"), "ObsEcLat")?;
    let mut out = Vec::with_capacity(rows.len());
    for line in rows {
        let f: Vec<&str> = line.split(',').collect();
        let get = |i: usize| -> Result<f64> {
            f.get(i)
                .ok_or_else(|| PackerError::Parse(format!("observer row too short: `{line}`")))
                .and_then(|s| num(s))
        };
        out.push([
            get(i_jd)?,
            get(i_ra)?,
            get(i_dec)?,
            get(i_delta)?,
            get(i_deldot)?,
            get(i_lon)?,
            get(i_lat)?,
        ]);
    }
    Ok(out)
}

/// Parses a VECTORS CSV table (`JDTDB, date, X, Y, Z, VX, VY, VZ`).
pub fn parse_vector_rows(result: &str) -> Result<Vec<VectorRow>> {
    let (_, rows) = table_lines(result)?;
    rows.iter()
        .map(|line| {
            let f: Vec<&str> = line.split(',').collect();
            if f.len() < 8 {
                return Err(PackerError::Parse(format!(
                    "vector row too short: `{line}`"
                )));
            }
            Ok([
                num(f[0])?,
                num(f[2])?,
                num(f[3])?,
                num(f[4])?,
                num(f[5])?,
                num(f[6])?,
                num(f[7])?,
            ])
        })
        .collect()
}

/// One GET request to the Horizons API returning the `result` text (network access).
pub fn horizons_get(params: &[(&'static str, String)]) -> Result<String> {
    let mut last = String::new();
    for attempt in 0..4u64 {
        if attempt > 0 {
            std::thread::sleep(std::time::Duration::from_secs(5 * attempt));
        }
        let mut req = ureq::get(HORIZONS_URL).timeout(std::time::Duration::from_secs(300));
        for (k, v) in params {
            req = req.query(k, v);
        }
        match req.call() {
            Ok(resp) => {
                let body = resp
                    .into_string()
                    .map_err(|e| PackerError::Network(e.to_string()))?;
                return result_text(&body);
            }
            Err(e) => last = e.to_string(),
        }
    }
    Err(PackerError::Network(last))
}

/// Epochs per Horizons request.
const EPOCHS_PER_REQUEST: usize = 60;

/// Downloads the complete validation fixture from NASA JPL Horizons (network access).
pub fn fetch_validation_fixture(mut log: impl FnMut(&str)) -> Result<ValidationFixture> {
    let plan = validation_epochs();
    let mut bodies = Vec::new();
    let mut vector_bodies: Vec<Body> = APPARENT_BODIES.to_vec();
    vector_bodies.insert(2, Body::Earth);
    for body in vector_bodies {
        let command = fixture_command(body)
            .ok_or_else(|| PackerError::Argument(format!("{body:?} has no Horizons id")))?;
        let epochs: Vec<f64> = plan
            .iter()
            .filter(|(_, minor)| !is_minor(body) || *minor)
            .map(|(jd, _)| *jd)
            .collect();
        let mut vectors = Vec::new();
        let mut apparent = Vec::new();
        for chunk in epochs.chunks(EPOCHS_PER_REQUEST) {
            vectors.extend(parse_vector_rows(&horizons_get(&vector_params(
                command, chunk,
            ))?)?);
            if body != Body::Earth {
                apparent.extend(parse_observer(&horizons_get(&observer_params(
                    command, chunk,
                ))?)?);
            }
        }
        if vectors.len() != epochs.len() || (body != Body::Earth && apparent.len() != epochs.len())
        {
            return Err(PackerError::Parse(format!(
                "{body:?}: {} epochs requested, {} vectors / {} apparent rows returned",
                epochs.len(),
                vectors.len(),
                apparent.len()
            )));
        }
        log(&format!(
            "{:<8} COMMAND {:<6} {} vectors, {} apparent rows",
            body_name(body),
            command,
            vectors.len(),
            apparent.len()
        ));
        bodies.push(BodyRecord {
            body: body_name(body).to_string(),
            horizons_command: command.to_string(),
            vectors,
            apparent,
        });
    }
    Ok(ValidationFixture {
        source: format!("NASA JPL Horizons Public Domain REST API ({HORIZONS_URL})"),
        description: "vectors: [JD_TDB, X, Y, Z, VX, VY, VZ] AU & AU/d, ICRF, CENTER=500@0; \
            apparent: [JD_TT, RA_app, DEC_app (true equator & equinox of date, deg), delta (AU), \
            deldot (km/s), ObsEcLon, ObsEcLat (apparent ecliptic of date, deg)], CENTER=500@399, \
            QUANTITIES=2,20,31, EXTRA_PREC=YES, AIRLESS"
            .to_string(),
        bodies,
    })
}

// ── Apparent-place comparison ────────────────────────────────────────────────────────────────

/// Great-circle angle between two directions `(lon, lat)` in degrees, result in arcsec.
pub fn separation_arcsec(lon1: f64, lat1: f64, lon2: f64, lat2: f64) -> f64 {
    let a = Vec3::new(
        lat1.to_radians().cos() * lon1.to_radians().cos(),
        lat1.to_radians().cos() * lon1.to_radians().sin(),
        lat1.to_radians().sin(),
    );
    let b = Vec3::new(
        lat2.to_radians().cos() * lon2.to_radians().cos(),
        lat2.to_radians().cos() * lon2.to_radians().sin(),
        lat2.to_radians().sin(),
    );
    // atan2(|a×b|, a·b): accurate for tiny angles.
    a.cross(b).norm().atan2(a.dot(b)).to_degrees() * 3600.0
}

/// Comparison of one apparent place with Horizons.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ApparentCheck {
    pub body: Body,
    pub jd_tt: f64,
    /// Great-circle error of the apparent RA/Dec of date (arcsec).
    pub equatorial_arcsec: f64,
    /// Great-circle error of the apparent ecliptic longitude/latitude of date (arcsec).
    pub ecliptic_arcsec: f64,
    /// Error of the tropical (ecliptic) longitude alone (arcsec, signed ours − Horizons).
    pub longitude_arcsec: f64,
    /// Relative error of the light-time corrected distance.
    pub distance_rel: f64,
}

/// Compares every apparent row of `bodies` whose epoch passes `keep` (rows the source cannot
/// serve are skipped).
pub fn compare_apparent<S: EphemerisSource + ?Sized>(
    src: &S,
    fx: &ValidationFixture,
    bodies: &[Body],
    keep: impl Fn(Body, f64) -> bool,
) -> Vec<ApparentCheck> {
    let mut out = Vec::new();
    for &body in bodies {
        let Some(rec) = fx.record(body) else { continue };
        for row in &rec.apparent {
            let jd_tt = row[0];
            if !keep(body, jd_tt) {
                continue;
            }
            let jd = JulianDate::from_f64(jd_tt);
            let Ok((eq, _)) = vector_in_frame(src, body, jd, CoordFrame::EquatorialOfDate) else {
                continue;
            };
            let Ok((ecl, _)) = vector_in_frame(src, body, jd, CoordFrame::EclipticTropicalOfDate)
            else {
                continue;
            };
            let (ra, dec, dist) = to_spherical(eq);
            let (lon, lat, _) = to_spherical(ecl);
            let mut dlon = (lon - row[5]).rem_euclid(360.0);
            if dlon >= 180.0 {
                dlon -= 360.0;
            }
            out.push(ApparentCheck {
                body,
                jd_tt,
                equatorial_arcsec: separation_arcsec(ra, dec, row[1], row[2]),
                ecliptic_arcsec: separation_arcsec(lon, lat, row[5], row[6]),
                longitude_arcsec: dlon * 3600.0 * row[6].to_radians().cos(),
                distance_rel: (dist - row[3]).abs() / row[3],
            });
        }
    }
    out
}

/// Unit vector of `(lon, lat)` in degrees.
fn unit(lon_deg: f64, lat_deg: f64) -> Vec3 {
    let (sl, cl) = lon_deg.to_radians().sin_cos();
    let (sb, cb) = lat_deg.to_radians().sin_cos();
    Vec3::new(cb * cl, cb * sl, sb)
}

/// Solves the 3×3 symmetric system `a x = b` (Cramer); `None` if singular.
fn solve3(a: [[f64; 3]; 3], b: [f64; 3]) -> Option<[f64; 3]> {
    let det = |m: [[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det(a);
    if d.abs() < 1e-12 {
        return None;
    }
    let mut x = [0.0; 3];
    for (k, xk) in x.iter_mut().enumerate() {
        let mut m = a;
        for r in 0..3 {
            m[r][k] = b[r];
        }
        *xk = det(m) / d;
    }
    Some(x)
}

/// Least-squares infinitesimal rotation `ω` (rad) with `h_i ≈ u_i + ω × u_i` for unit vectors.
///
/// Normal equations: `Σ (I − u uᵀ) ω = Σ u × (h − u)`.
pub fn fit_rotation(pairs: &[(Vec3, Vec3)]) -> Option<Vec3> {
    let mut a = [[0.0; 3]; 3];
    let mut b = [0.0; 3];
    for (u, h) in pairs {
        let uu = [u.x, u.y, u.z];
        for (r, ar) in a.iter_mut().enumerate() {
            for (c, arc) in ar.iter_mut().enumerate() {
                *arc += f64::from(u8::from(r == c)) - uu[r] * uu[c];
            }
        }
        let rhs = u.cross(*h - *u);
        b[0] += rhs.x;
        b[1] += rhs.y;
        b[2] += rhs.z;
    }
    solve3(a, b).map(|w| Vec3::new(w[0], w[1], w[2]))
}

/// Common frame-of-date rotation at one epoch and the per-body residuals after removing it.
#[derive(Debug, Clone, PartialEq)]
pub struct FrameFit {
    pub jd_tt: f64,
    pub frame: CoordFrame,
    /// Magnitude of the fitted common rotation (arcsec): the precession-nutation model
    /// difference between `malik-eph` (IAU 2006 P03 / Vondrák 2011 + IAU 2000B + frame bias)
    /// and Horizons' frame of date (IAU 1976/1980 + EOP corrections where available).
    pub rotation_arcsec: f64,
    /// `(body, residual arcsec)` after removing the common rotation.
    pub residuals: Vec<(Body, f64)>,
}

/// For every epoch with at least `min_bodies` apparent rows, fits the common rotation between
/// our apparent places and Horizons' (separately in the equatorial and ecliptic frames of date)
/// and returns the per-body residuals. With ≥ 10 bodies (≥ 20 equations for 3 unknowns) any
/// body-dependent error — ephemeris, light-time, deflection, aberration, Earth state — remains
/// in the residuals; only a rigid rotation of the frame of date is absorbed.
pub fn frame_fits<S: EphemerisSource + ?Sized>(
    src: &S,
    fx: &ValidationFixture,
    bodies: &[Body],
    min_bodies: usize,
    keep: impl Fn(f64) -> bool,
) -> Vec<FrameFit> {
    let Some(sun) = fx.record(Body::Sun) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    for jd_tt in sun.apparent.iter().map(|r| r[0]).filter(|j| keep(*j)) {
        let jd = JulianDate::from_f64(jd_tt);
        for frame in [
            CoordFrame::EquatorialOfDate,
            CoordFrame::EclipticTropicalOfDate,
        ] {
            let mut pairs = Vec::new();
            let mut names = Vec::new();
            for &body in bodies {
                let Some(row) = fx
                    .record(body)
                    .and_then(|r| r.apparent.iter().find(|a| a[0] == jd_tt))
                else {
                    continue;
                };
                let Ok((v, _)) = vector_in_frame(src, body, jd, frame) else {
                    continue;
                };
                let h = if frame == CoordFrame::EquatorialOfDate {
                    unit(row[1], row[2])
                } else {
                    unit(row[5], row[6])
                };
                pairs.push((v.normalized(), h));
                names.push(body);
            }
            if pairs.len() < min_bodies {
                continue;
            }
            let Some(w) = fit_rotation(&pairs) else {
                continue;
            };
            let rad = 180.0 / core::f64::consts::PI * 3600.0;
            let residuals = names
                .iter()
                .zip(&pairs)
                .map(|(b, (u, h))| {
                    let model = (*u + w.cross(*u)).normalized();
                    (*b, model.cross(*h).norm().atan2(model.dot(*h)) * rad)
                })
                .collect();
            out.push(FrameFit {
                jd_tt,
                frame,
                rotation_arcsec: w.norm() * rad,
                residuals,
            });
        }
    }
    out
}

/// Per-body statistics `(body, count, max equatorial, max ecliptic, rms equatorial)`.
pub fn summarize(checks: &[ApparentCheck]) -> Vec<(Body, usize, f64, f64, f64)> {
    let mut out: Vec<(Body, usize, f64, f64, f64)> = Vec::new();
    for c in checks {
        let i = match out.iter().position(|o| o.0 == c.body) {
            Some(i) => i,
            None => {
                out.push((c.body, 0, 0.0, 0.0, 0.0));
                out.len() - 1
            }
        };
        let o = &mut out[i];
        o.1 += 1;
        o.2 = o.2.max(c.equatorial_arcsec);
        o.3 = o.3.max(c.ecliptic_arcsec);
        o.4 += c.equatorial_arcsec * c.equatorial_arcsec;
    }
    for o in &mut out {
        o.4 = (o.4 / o.1.max(1) as f64).sqrt();
    }
    out
}

/// Official NASA `de440s.bsp` download and full re-pack.
pub mod de440s {
    use std::io::Read;
    use std::path::Path;

    use malik_eph_format::Encoding;

    use crate::constants::{EMRAT, PLANETARY_BODIES};
    use crate::daf::SpkFile;
    use crate::ephemeris::PlanetaryEphemeris;
    use crate::error::{PackerError, Result};
    use crate::pack::{pack_planetary, table_quality, write_meph};

    /// Official NASA JPL location of the short DE440 kernel (1849-12-26 .. 2150-01-22).
    pub const DE440S_URL: &str = "https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp";
    /// DE440 Earth/Moon mass ratio (`EMRAT` of the DE440 header, identical in DE441).
    pub const EMRAT_DE440: f64 = EMRAT;

    /// Downloads `url` to `dest` unless it already exists (network access). Returns the size.
    pub fn download_if_missing(url: &str, dest: &Path) -> Result<u64> {
        if let Ok(meta) = std::fs::metadata(dest) {
            if meta.len() > 0 {
                return Ok(meta.len());
            }
        }
        if let Some(dir) = dest.parent() {
            std::fs::create_dir_all(dir)?;
        }
        let resp = ureq::get(url)
            .timeout(std::time::Duration::from_secs(1800))
            .call()
            .map_err(|e| PackerError::Network(e.to_string()))?;
        let mut bytes = Vec::new();
        resp.into_reader()
            .read_to_end(&mut bytes)
            .map_err(|e| PackerError::Network(e.to_string()))?;
        if bytes.len() < 1024 || &bytes[..7] != b"DAF/SPK" {
            return Err(PackerError::Parse(format!("{url} is not a DAF/SPK kernel")));
        }
        let tmp = dest.with_extension("part");
        std::fs::write(&tmp, &bytes)?;
        std::fs::rename(&tmp, dest)?;
        Ok(bytes.len() as u64)
    }

    /// Re-packs every planetary body of an SPK kernel over its full common span.
    pub fn pack_spk(spk_path: &Path) -> Result<Vec<u8>> {
        let mut spk = SpkFile::open(spk_path)?;
        spk.set_emrat(EMRAT_DE440);
        let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
        for b in PLANETARY_BODIES {
            let (a, z) = spk.coverage(b).ok_or_else(|| PackerError::Coverage {
                what: format!("{b:?} in {}", spk_path.display()),
                jd: 0.0,
            })?;
            lo = lo.max(a);
            hi = hi.min(z);
        }
        let segs = pack_planetary(
            &mut spk,
            &PLANETARY_BODIES,
            lo,
            hi,
            table_quality(),
            36_525.0,
        )?;
        write_meph(&segs, EMRAT_DE440, Encoding::Float64)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const OBSERVER: &str = "*******\n Date_________JDTT, , , R.A.__(a-apparent)__DEC., DEC_(a-apparent), delta, deldot, ObsEcLon, ObsEcLat,\n*******\n$$SOE\n2451545.000000000, , , 281.286030213, -23.034060432, 0.98332762413112, -0.0195123, 280.3689188, 0.0002266,\n2460000.500000000,*,m, 336.718276370, -8.374302024, 0.99006453402398, 0.2471281, 338.4110000, -0.0001000,\n$$EOE\n";

    #[test]
    fn parses_observer_csv_by_column_names() {
        let rows = parse_observer(OBSERVER).unwrap();
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[0][0], 2_451_545.0);
        assert_eq!(rows[0][1], 281.286_030_213);
        assert_eq!(rows[0][3], 0.983_327_624_131_12);
        assert_eq!(rows[1][5], 338.411);
        assert_eq!(rows[1][6], -0.0001);
        assert!(parse_observer("$$SOE\n1,2\n$$EOE").is_err());
    }

    #[test]
    fn parses_vector_csv() {
        let txt = "$$SOE\n2451545.000000000, A.D. 2000-Jan-01 12:00:00.0000, 1.0E+00, 2.0E+00, 3.0E+00, 4.0E-03, 5.0E-03, 6.0E-03,\n$$EOE";
        assert_eq!(
            parse_vector_rows(txt).unwrap(),
            vec![[2_451_545.0, 1.0, 2.0, 3.0, 4e-3, 5e-3, 6e-3]]
        );
    }

    #[test]
    fn requests_tt_apparent_places_and_tdb_vectors() {
        let p = observer_params("4", &[2_451_545.0]);
        for (k, v) in [
            ("CENTER", "'500@399'"),
            ("TIME_TYPE", "'TT'"),
            ("QUANTITIES", "'2,20,31'"),
            ("EXTRA_PREC", "'YES'"),
            ("TLIST", "'2451545.000000'"),
        ] {
            assert!(p.contains(&(k, v.to_string())), "{k}={v}");
        }
        let v = vector_params("2060;", &[2_451_545.5]);
        assert!(v.contains(&("CENTER", "'500@0'".to_string())));
        assert!(v.contains(&("TIME_TYPE", "'TDB'".to_string())));
        assert_eq!(fixture_command(Body::Mars), Some("4"));
        assert_eq!(fixture_command(Body::Vesta), Some("4;"));
    }

    #[test]
    fn separation_and_rotation_fit() {
        assert!((separation_arcsec(10.0, 0.0, 10.0 + 1.0 / 3600.0, 0.0) - 1.0).abs() < 1e-9);
        assert!(separation_arcsec(359.9999, 5.0, 359.9999, 5.0).abs() < 1e-12);
        // A known small rotation is recovered; residuals vanish.
        let w = Vec3::new(1e-6, -2e-6, 0.5e-6);
        let pairs: Vec<(Vec3, Vec3)> = (0..12)
            .map(|i| unit(f64::from(i) * 31.0, f64::from(i % 5) * 17.0 - 34.0))
            .map(|u| (u, (u + w.cross(u)).normalized()))
            .collect();
        let fit = fit_rotation(&pairs).unwrap();
        assert!((fit - w).norm() < 1e-11, "{fit:?}");
        assert!(fit_rotation(&pairs[..1]).is_none());
    }

    #[test]
    fn epoch_plan_is_deterministic_and_spread() {
        let plan = validation_epochs();
        assert_eq!(plan, validation_epochs());
        assert_eq!(plan.len(), 346);
        assert_eq!(plan.iter().filter(|(_, m)| *m).count(), 280);
        // Local windows of ±2 days never overlap.
        let mut jds: Vec<f64> = plan.iter().map(|p| p.0).collect();
        jds.sort_by(f64::total_cmp);
        assert!(jds.windows(2).all(|w| w[1] - w[0] > 4.0 + 1e-9));
        let inside = jds
            .iter()
            .filter(|j| (DE440S_GRID.0..=DE440S_GRID.1).contains(*j))
            .count();
        assert_eq!(inside, 220);
    }
}
