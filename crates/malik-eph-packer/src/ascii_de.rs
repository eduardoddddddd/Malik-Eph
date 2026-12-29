//! Parser for the JPL DE ASCII distribution (`header.440` / `header.441` and the
//! `ascpNNNNN.44x` coefficient files, public domain, `ssd.jpl.nasa.gov/ftp/eph/planets/ascii`).
//!
//! # Header groups
//! - `GROUP 1030`: `start_jd end_jd block_days`.
//! - `GROUP 1040` / `1041`: constant names / values (`AU`, `EMRAT`, `DENUM`, `GM*` …).
//! - `GROUP 1050`: three rows over the items `[Mercury, Venus, EMB, Mars, Jupiter, Saturn,
//!   Uranus, Neptune, Pluto, Moon (geocentric), Sun, nutations, librations, …]`:
//!   1-based coefficient offset, coefficients per component, sub-intervals per block.
//!
//! # Data blocks
//! `"<block#> <ncoeff>"` followed by `ncoeff` numbers (Fortran `D` exponents, three per line,
//! zero-padded): `[start_jd, end_jd, coefficients…]`. For item `i` with offset `o`, `n`
//! coefficients and `s` sub-intervals, sub-interval `k`, component `c` occupies
//! `o − 1 + (k·3 + c)·n .. + n`. Positions are km of `τ ∈ [−1, 1]` over the sub-interval.

use malik_eph_core::{Body, Vec3};
use malik_eph_format::clenshaw_rva;

use crate::ephemeris::{PlanetaryEphemeris, PosVel};
use crate::error::{PackerError, Result};

/// Item order of the DE ASCII layout (GROUP 1050 columns).
pub const DE_ITEMS: [Body; 11] = [
    Body::Mercury,
    Body::Venus,
    Body::EarthMoonBarycenter,
    Body::Mars,
    Body::Jupiter,
    Body::Saturn,
    Body::Uranus,
    Body::Neptune,
    Body::Pluto,
    Body::Moon,
    Body::Sun,
];

/// Parsed DE header.
#[derive(Debug, Clone, PartialEq)]
pub struct DeHeader {
    pub ncoeff: usize,
    pub start_jd: f64,
    pub end_jd: f64,
    pub block_days: f64,
    pub constants: Vec<(String, f64)>,
    /// `(offset, ncoef, nsub)` per item (GROUP 1050 columns).
    pub layout: Vec<(usize, usize, usize)>,
}

impl DeHeader {
    /// Value of a named constant (e.g. `"AU"`, `"EMRAT"`, `"DENUM"`).
    pub fn constant(&self, name: &str) -> Option<f64> {
        self.constants
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(name))
            .map(|(_, v)| *v)
    }
}

/// Parses a Fortran real (`0.123D+03`, `1.5E-2`, `42`).
pub fn parse_fortran_f64(tok: &str) -> Result<f64> {
    tok.trim()
        .replace(['D', 'd'], "E")
        .parse::<f64>()
        .map_err(|_| PackerError::Parse(format!("bad number `{tok}`")))
}

fn groups(text: &str) -> Vec<(u32, Vec<&str>)> {
    let mut out: Vec<(u32, Vec<&str>)> = Vec::new();
    for line in text.lines() {
        let t = line.trim();
        if let Some(rest) = t.strip_prefix("GROUP") {
            if let Ok(id) = rest.trim().parse::<u32>() {
                out.push((id, Vec::new()));
                continue;
            }
        }
        if let Some(last) = out.last_mut() {
            last.1.extend(t.split_whitespace());
        }
    }
    out
}

/// Parses `header.44x`.
pub fn parse_header(text: &str) -> Result<DeHeader> {
    let first = text.lines().next().unwrap_or("");
    let ncoeff = first
        .split("NCOEFF=")
        .nth(1)
        .and_then(|s| s.split_whitespace().next())
        .and_then(|s| s.parse::<usize>().ok())
        .ok_or_else(|| PackerError::Parse("header: missing NCOEFF".into()))?;
    let gs = groups(text);
    let group = |id: u32| {
        gs.iter()
            .find(|(g, _)| *g == id)
            .map(|(_, toks)| toks.as_slice())
            .ok_or_else(|| PackerError::Parse(format!("header: missing GROUP {id}")))
    };
    let g1030 = group(1030)?;
    if g1030.len() < 3 {
        return Err(PackerError::Parse("header: GROUP 1030 too short".into()));
    }
    let start_jd = parse_fortran_f64(g1030[0])?;
    let end_jd = parse_fortran_f64(g1030[1])?;
    let block_days = parse_fortran_f64(g1030[2])?;
    let names = group(1040)?;
    let values = group(1041)?;
    let n: usize = names
        .first()
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| PackerError::Parse("header: GROUP 1040 count".into()))?;
    if names.len() < n + 1 || values.len() < n + 1 {
        return Err(PackerError::Parse(
            "header: constant groups truncated".into(),
        ));
    }
    let constants = (0..n)
        .map(|i| Ok((names[i + 1].to_string(), parse_fortran_f64(values[i + 1])?)))
        .collect::<Result<Vec<_>>>()?;
    let g1050 = group(1050)?;
    if g1050.len() < 3 * DE_ITEMS.len() || g1050.len() % 3 != 0 {
        return Err(PackerError::Parse("header: GROUP 1050 malformed".into()));
    }
    let cols = g1050.len() / 3;
    let num = |s: &str| {
        s.parse::<usize>()
            .map_err(|_| PackerError::Parse(format!("header: bad integer `{s}`")))
    };
    let layout = (0..cols)
        .map(|c| {
            Ok((
                num(g1050[c])?,
                num(g1050[cols + c])?,
                num(g1050[2 * cols + c])?,
            ))
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(DeHeader {
        ncoeff,
        start_jd,
        end_jd,
        block_days,
        constants,
        layout,
    })
}

/// One coefficient block.
#[derive(Debug, Clone, PartialEq)]
struct Block {
    start: f64,
    end: f64,
    coeffs: Vec<f64>,
}

/// In-memory DE ephemeris built from a header and any number of `ascp` files.
#[derive(Debug, Clone, PartialEq)]
pub struct AsciiEphemeris {
    header: DeHeader,
    au_km: f64,
    emrat: f64,
    blocks: Vec<Block>,
}

impl AsciiEphemeris {
    /// Creates an empty ephemeris from a parsed header.
    pub fn new(header: DeHeader) -> Result<Self> {
        let au_km = header.constant("AU").unwrap_or(crate::constants::AU_KM);
        let emrat = header.constant("EMRAT").unwrap_or(crate::constants::EMRAT);
        for (o, n, s) in header.layout.iter().take(DE_ITEMS.len()) {
            if *o == 0 || o - 1 + 3 * n * s > header.ncoeff {
                return Err(PackerError::Parse("header: layout exceeds NCOEFF".into()));
            }
        }
        Ok(Self {
            header,
            au_km,
            emrat,
            blocks: Vec::new(),
        })
    }

    /// Header.
    pub fn header(&self) -> &DeHeader {
        &self.header
    }

    /// Number of loaded blocks.
    pub fn block_count(&self) -> usize {
        self.blocks.len()
    }

    /// Loads an `ascp` data file (blocks are merged, duplicates at file seams dropped).
    pub fn load_data(&mut self, text: &str) -> Result<usize> {
        let mut added = 0;
        let mut lines = text.lines().filter(|l| !l.trim().is_empty());
        let padded = self.header.ncoeff.div_ceil(3) * 3;
        while let Some(head) = lines.next() {
            let h: Vec<&str> = head.split_whitespace().collect();
            if h.len() != 2 {
                return Err(PackerError::Parse(format!(
                    "ascp: bad block header `{head}`"
                )));
            }
            let n: usize = h[1]
                .parse()
                .map_err(|_| PackerError::Parse(format!("ascp: bad block header `{head}`")))?;
            if n != self.header.ncoeff {
                return Err(PackerError::Parse(format!(
                    "ascp: block has {n} coefficients, header says {}",
                    self.header.ncoeff
                )));
            }
            let mut vals = Vec::with_capacity(padded);
            while vals.len() < n {
                let line = lines
                    .next()
                    .ok_or_else(|| PackerError::Parse("ascp: truncated block".into()))?;
                for t in line.split_whitespace() {
                    vals.push(parse_fortran_f64(t)?);
                }
            }
            vals.truncate(n);
            let (start, end) = (vals[0], vals[1]);
            if end.partial_cmp(&start) != Some(std::cmp::Ordering::Greater) {
                return Err(PackerError::Parse("ascp: block with end <= start".into()));
            }
            if self.blocks.iter().all(|b| b.start != start) {
                self.blocks.push(Block {
                    start,
                    end,
                    coeffs: vals,
                });
                added += 1;
            }
        }
        self.blocks.sort_by(|a, b| a.start.total_cmp(&b.start));
        Ok(added)
    }

    fn block_for(&self, jd: f64) -> Option<&Block> {
        let i = self.blocks.partition_point(|b| b.start <= jd);
        let cand = i.checked_sub(1).map(|k| &self.blocks[k]);
        match cand {
            Some(b) if jd <= b.end + 1e-9 => Some(b),
            _ => self
                .blocks
                .first()
                .filter(|b| jd >= b.start - 1e-9 && jd <= b.end),
        }
    }

    /// Raw item state in km, km/day (`item` = GROUP 1050 column).
    pub fn item_state_km(&self, item: usize, jd: f64) -> Result<(Vec3, Vec3)> {
        let (o, n, s) = *self
            .header
            .layout
            .get(item)
            .ok_or_else(|| PackerError::Argument(format!("no DE item {item}")))?;
        let b = self.block_for(jd).ok_or_else(|| PackerError::Coverage {
            what: format!("DE ASCII item {item}"),
            jd,
        })?;
        let span = (b.end - b.start) / s as f64;
        let k = (((jd - b.start) / span).floor().max(0.0) as usize).min(s - 1);
        let t0 = b.start + k as f64 * span;
        let tau = 2.0 * (jd - t0) / span - 1.0;
        let mut p = [0.0; 3];
        let mut v = [0.0; 3];
        for c in 0..3 {
            let base = o - 1 + (k * 3 + c) * n;
            let (f, df, _) = clenshaw_rva(&b.coeffs[base..base + n], tau);
            p[c] = f;
            v[c] = df * 2.0 / span;
        }
        Ok((Vec3::new(p[0], p[1], p[2]), Vec3::new(v[0], v[1], v[2])))
    }
}

impl PlanetaryEphemeris for AsciiEphemeris {
    fn state(&mut self, body: Body, jd: f64) -> Result<PosVel> {
        let item = DE_ITEMS
            .iter()
            .position(|b| *b == body)
            .ok_or(PackerError::Eph(malik_eph_core::EphError::UnsupportedBody(
                body,
            )))?;
        let (p, v) = self.item_state_km(item, jd)?;
        let k = 1.0 / self.au_km;
        Ok(PosVel::new(p * k, v * k))
    }

    fn emrat(&self) -> f64 {
        self.emrat
    }

    fn coverage(&self, body: Body) -> Option<(f64, f64)> {
        if !DE_ITEMS.contains(&body) {
            return None;
        }
        Some((self.blocks.first()?.start, self.blocks.last()?.end))
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// Writes a number in DE ASCII style (`D` exponent).
    fn fortran(v: f64) -> String {
        format!("{v:.17E}").replace('E', "D")
    }

    /// Minimal header with 11 items, 2 coefficients each, 1 sub-interval (except Moon: 2).
    pub(crate) fn synthetic() -> (String, String) {
        let mut offs = Vec::new();
        let mut o = 3;
        for i in 0..11 {
            let (n, s) = if i == 9 { (3, 2) } else { (2, 1) };
            offs.push((o, n, s));
            o += 3 * n * s;
        }
        let ncoeff = o - 1;
        let row = |f: &dyn Fn(&(usize, usize, usize)) -> usize| {
            offs.iter()
                .map(|x| format!("{:6}", f(x)))
                .collect::<String>()
        };
        let header = format!(
            "KSIZE= {}    NCOEFF= {ncoeff}\n\nGROUP   1010\n\nJPL TEST EPHEMERIS\n\nGROUP   1030\n\n  2451536.50  2451600.50  32.\n\nGROUP   1040\n\n     3\n  DENUM   AU      EMRAT\n\nGROUP   1041\n\n     3\n  {}  {}  {}\n\nGROUP   1050\n\n{}\n{}\n{}\n\nGROUP   1070\n\n",
            2 * ncoeff,
            fortran(441.0),
            fortran(149_597_870.7),
            fortran(81.300_568_221_497_22),
            row(&|x| x.0),
            row(&|x| x.1),
            row(&|x| x.2),
        );
        let mut data = String::new();
        for (blk, start) in [(1, 2_451_536.5), (2, 2_451_568.5)] {
            let mut c = vec![0.0; ncoeff];
            c[0] = start;
            c[1] = start + 32.0;
            for (i, (o, n, s)) in offs.iter().enumerate() {
                for k in 0..*s {
                    for comp in 0..3 {
                        let base = o - 1 + (k * 3 + comp) * n;
                        // x(τ) = A + B τ with A = 1e6 (i+1) + comp, B = 1000 (k+1)
                        c[base] = 1e6 * (i as f64 + 1.0) + comp as f64 + blk as f64;
                        c[base + 1] = 1000.0 * (k as f64 + 1.0);
                    }
                }
            }
            data.push_str(&format!("{blk:6}{ncoeff:6}\n"));
            let padded = ncoeff.div_ceil(3) * 3;
            c.resize(padded, 0.0);
            for chunk in c.chunks(3) {
                data.push_str(&format!(
                    "  {}  {}  {}\n",
                    fortran(chunk[0]),
                    fortran(chunk[1]),
                    fortran(chunk[2])
                ));
            }
        }
        (header, data)
    }

    #[test]
    fn parses_header_and_blocks() {
        let (h, d) = synthetic();
        let header = parse_header(&h).unwrap();
        assert_eq!(header.layout.len(), 11);
        assert_eq!(header.block_days, 32.0);
        assert_eq!(header.constant("DENUM"), Some(441.0));
        let mut eph = AsciiEphemeris::new(header).unwrap();
        assert_eq!(eph.load_data(&d).unwrap(), 2);
        // Re-loading the same file adds nothing (seam de-duplication).
        assert_eq!(eph.load_data(&d).unwrap(), 0);
        // Sun (item 10) in block 2 at its midpoint: τ = 0 → A.
        let (p, v) = eph.item_state_km(10, 2_451_584.5).unwrap();
        assert!((p.x - (11e6 + 2.0)).abs() < 1e-6);
        assert!((v.x - 1000.0 * 2.0 / 32.0).abs() < 1e-9);
        // Moon (item 9) second sub-interval: slope B = 2000 km over 16 days.
        let (_, v) = eph.item_state_km(9, 2_451_556.5).unwrap();
        assert!((v.y - 2000.0 * 2.0 / 16.0).abs() < 1e-9);
        let s = eph.state(Body::Sun, 2_451_584.5).unwrap();
        assert!((s.pos.x - (11e6 + 2.0) / 149_597_870.7).abs() < 1e-15);
        assert!(eph.state(Body::Sun, 2_451_700.0).is_err());
        assert_eq!(eph.coverage(Body::Moon), Some((2_451_536.5, 2_451_600.5)));
    }

    #[test]
    fn fortran_numbers() {
        assert_eq!(parse_fortran_f64("0.1D+03").unwrap(), 100.0);
        assert_eq!(parse_fortran_f64("-2.5d-1").unwrap(), -0.25);
        assert!(parse_fortran_f64("abc").is_err());
    }
}
