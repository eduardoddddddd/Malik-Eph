//! NASA NAIF DAF/SPK kernel reader (Chebyshev **Type 2** position-only and **Type 3**
//! position+velocity segments), as used by `de440.bsp` / `de441.bsp` (public domain).
//!
//! # DAF layout (NAIF *DAF Required Reading*)
//! The file is a sequence of 1024-byte records. Record 1 (file record):
//!
//! | bytes  | field                                                   |
//! |--------|---------------------------------------------------------|
//! | 0..8   | `LOCIDW` = `"DAF/SPK "`                                 |
//! | 8..12  | `ND` (doubles per summary; 2 for SPK)                   |
//! | 12..16 | `NI` (integers per summary; 6 for SPK)                  |
//! | 16..76 | `LOCIFN` internal file name                             |
//! | 76..80 | `FWARD`: first summary record                           |
//! | 80..84 | `BWARD`: last summary record                            |
//! | 84..88 | `FREE`: first free double-precision address             |
//! | 88..96 | `LOCFMT` = `"LTL-IEEE"` or `"BIG-IEEE"`                 |
//!
//! Summary records hold three control doubles (`NEXT`, `PREV`, `NSUM`) followed by `NSUM`
//! summaries of `ND + ceil(NI/2)` doubles; each is `[start_et, end_et]` + the integers
//! `[target, center, frame, type, begin_addr, end_addr]`. Addresses are 1-based indices of
//! 8-byte words. ET = TDB seconds past J2000.
//!
//! # SPK Type 2 / 3 segment
//! `N` records of `RSIZE` doubles followed by the directory `[INIT, INTLEN, RSIZE, N]`.
//! A record is `[MID, RADIUS, X(0..=d), Y(0..=d), Z(0..=d)]` (+ `VX, VY, VZ` for Type 3), in
//! km (km/s) of the Chebyshev variable `τ = (et − MID) / RADIUS`.

use std::io::{Read, Seek, SeekFrom};

use malik_eph_core::{Body, Vec3};
use malik_eph_format::clenshaw_rva;

use crate::constants::{naif_id, AU_KM, JD_J2000, SECONDS_PER_DAY};
use crate::ephemeris::{PlanetaryEphemeris, PosVel};
use crate::error::{PackerError, Result};

const RECORD: usize = 1024;

/// One SPK segment descriptor.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpkSegment {
    pub start_et: f64,
    pub end_et: f64,
    pub target: i32,
    pub center: i32,
    pub frame: i32,
    pub data_type: i32,
    pub begin: u64,
    pub end: u64,
    /// Type 2/3 directory.
    pub init: f64,
    pub intlen: f64,
    pub rsize: usize,
    pub n_records: usize,
}

impl SpkSegment {
    /// Coverage in TDB Julian Days.
    pub fn jd_range(&self) -> (f64, f64) {
        (et_to_jd(self.start_et), et_to_jd(self.end_et))
    }

    fn components(&self) -> usize {
        if self.data_type == 3 {
            6
        } else {
            3
        }
    }

    /// Chebyshev degree of Type 2 / Type 3 records, or `None` for other SPK segment types.
    pub fn degree(&self) -> Option<usize> {
        if self.data_type != 2 && self.data_type != 3 {
            return None;
        }
        let comps = self.components();
        if self.rsize < 2 + comps || !(self.rsize - 2).is_multiple_of(comps) {
            return None;
        }
        Some((self.rsize - 2) / comps - 1)
    }
}

/// TDB seconds past J2000 → Julian Date.
pub fn et_to_jd(et: f64) -> f64 {
    JD_J2000 + et / SECONDS_PER_DAY
}

/// Julian Date → TDB seconds past J2000.
pub fn jd_to_et(jd: f64) -> f64 {
    (jd - JD_J2000) * SECONDS_PER_DAY
}

/// SPK kernel reader over any seekable byte source (file or memory).
#[derive(Debug)]
pub struct SpkFile<R: Read + Seek> {
    src: R,
    little: bool,
    segments: Vec<SpkSegment>,
    /// Cache: (segment index, record index, record doubles).
    cache: Option<(usize, usize, Vec<f64>)>,
    emrat: f64,
}

impl SpkFile<std::io::BufReader<std::fs::File>> {
    /// Opens a `.bsp` from disk.
    pub fn open(path: &std::path::Path) -> Result<Self> {
        let f = std::fs::File::open(path)
            .map_err(|e| PackerError::Io(format!("{}: {e}", path.display())))?;
        Self::new(std::io::BufReader::new(f))
    }
}

impl SpkFile<std::io::Cursor<Vec<u8>>> {
    /// Parses an in-memory kernel.
    pub fn from_bytes(bytes: Vec<u8>) -> Result<Self> {
        Self::new(std::io::Cursor::new(bytes))
    }
}

impl<R: Read + Seek> SpkFile<R> {
    /// Parses the file record and every summary record.
    pub fn new(mut src: R) -> Result<Self> {
        let mut rec = vec![0u8; RECORD];
        read_exact_at(&mut src, 0, &mut rec)?;
        if &rec[..7] != b"DAF/SPK" {
            return Err(PackerError::Parse(
                "not a DAF/SPK file (LOCIDW mismatch)".into(),
            ));
        }
        let little = match &rec[88..96] {
            b"LTL-IEEE" => true,
            b"BIG-IEEE" => false,
            _ => i32::from_le_bytes(rec[8..12].try_into().unwrap_or([0; 4])) == 2,
        };
        let rd_i32 = |b: &[u8], o: usize| {
            let a: [u8; 4] = b[o..o + 4].try_into().unwrap_or([0; 4]);
            if little {
                i32::from_le_bytes(a)
            } else {
                i32::from_be_bytes(a)
            }
        };
        let nd = rd_i32(&rec, 8);
        let ni = rd_i32(&rec, 12);
        if nd != 2 || ni != 6 {
            return Err(PackerError::Parse(format!(
                "unexpected SPK summary format ND={nd} NI={ni}"
            )));
        }
        let fward = rd_i32(&rec, 76);
        let summary_doubles = 2 + 3; // ND + (NI + 1) / 2
        let mut segments = Vec::new();
        let mut next = fward;
        let mut guard = 0;
        while next > 0 {
            guard += 1;
            if guard > 100_000 {
                return Err(PackerError::Parse("summary record chain loops".into()));
            }
            read_exact_at(&mut src, (next as u64 - 1) * RECORD as u64, &mut rec)?;
            let d = |i: usize| rd_f64(&rec, i * 8, little);
            let nsum = d(2) as usize;
            if 3 + nsum * summary_doubles > RECORD / 8 {
                return Err(PackerError::Parse("summary count exceeds record".into()));
            }
            for s in 0..nsum {
                let base = (3 + s * summary_doubles) * 8;
                let ints: Vec<i32> = (0..6).map(|k| rd_i32(&rec, base + 16 + 4 * k)).collect();
                let begin = u64::try_from(ints[4]).unwrap_or(0);
                let end = u64::try_from(ints[5]).unwrap_or(0);
                if begin == 0 || end < begin + 3 {
                    return Err(PackerError::Parse("invalid SPK segment addresses".into()));
                }
                segments.push(SpkSegment {
                    start_et: rd_f64(&rec, base, little),
                    end_et: rd_f64(&rec, base + 8, little),
                    target: ints[0],
                    center: ints[1],
                    frame: ints[2],
                    data_type: ints[3],
                    begin,
                    end,
                    init: 0.0,
                    intlen: 0.0,
                    rsize: 0,
                    n_records: 0,
                });
            }
            next = d(0) as i32;
        }
        let mut file = Self {
            src,
            little,
            segments,
            cache: None,
            emrat: crate::constants::EMRAT,
        };
        let mut buf = [0u8; 32];
        for i in 0..file.segments.len() {
            let seg = file.segments[i];
            if seg.data_type != 2 && seg.data_type != 3 {
                continue;
            }
            read_exact_at(&mut file.src, (seg.end - 4) * 8, &mut buf)?;
            let s = &mut file.segments[i];
            s.init = rd_f64(&buf, 0, little);
            s.intlen = rd_f64(&buf, 8, little);
            let raw_rsize = rd_f64(&buf, 16, little);
            let raw_nrec = rd_f64(&buf, 24, little);
            let seg_words = seg.end - seg.begin + 1;
            let as_usize = |x: f64| -> Option<usize> {
                if x.is_finite() && x >= 1.0 && x <= (usize::MAX as f64) && x.fract() == 0.0 {
                    Some(x as usize)
                } else {
                    None
                }
            };
            let (Some(rsize), Some(n_records)) = (as_usize(raw_rsize), as_usize(raw_nrec)) else {
                return Err(PackerError::Parse(format!(
                    "non-integer Type {} directory sizes for target {}",
                    s.data_type, s.target
                )));
            };
            s.rsize = rsize;
            s.n_records = n_records;
            let comps = s.components();
            let total_words = (s.n_records as u64)
                .checked_mul(s.rsize as u64)
                .and_then(|p| p.checked_add(4));
            if !s.init.is_finite()
                || !s.intlen.is_finite()
                || s.intlen <= 0.0
                || s.rsize < 2 + comps
                || !(s.rsize - 2).is_multiple_of(comps)
                || s.rsize.checked_mul(8).is_none()
                || total_words != Some(seg_words)
            {
                return Err(PackerError::Parse(format!(
                    "inconsistent Type {} directory for target {}",
                    s.data_type, s.target
                )));
            }
        }
        Ok(file)
    }

    /// All segment descriptors in file order.
    pub fn segments(&self) -> &[SpkSegment] {
        &self.segments
    }

    /// Overrides the EMRAT reported through [`PlanetaryEphemeris`] (not stored in SPK files).
    pub fn set_emrat(&mut self, emrat: f64) {
        self.emrat = emrat;
    }

    /// Segment for `target` covering `et`; later segments take precedence (SPK rule).
    fn find(&self, target: i32, et: f64) -> Option<usize> {
        let tol = 1e-3;
        self.segments.iter().rposition(|s| {
            s.target == target
                && (s.data_type == 2 || s.data_type == 3)
                && et >= s.start_et - tol
                && et <= s.end_et + tol
        })
    }

    /// State (km, km/s) of `target` relative to its segment center.
    pub fn segment_state(&mut self, idx: usize, et: f64) -> Result<(Vec3, Vec3, i32)> {
        let seg = self.segments[idx];
        let rec_idx =
            (((et - seg.init) / seg.intlen).floor().max(0.0) as usize).min(seg.n_records - 1);
        let cached = matches!(&self.cache, Some((s, r, _)) if *s == idx && *r == rec_idx);
        if !cached {
            let byte_len = seg
                .rsize
                .checked_mul(8)
                .ok_or_else(|| PackerError::Parse("SPK record byte length overflow".into()))?;
            let mut bytes = vec![0u8; byte_len];
            let word_off = (rec_idx as u64)
                .checked_mul(seg.rsize as u64)
                .ok_or_else(|| PackerError::Parse("SPK record word offset overflow".into()))?;
            let addr = (seg.begin - 1)
                .checked_add(word_off)
                .and_then(|w| w.checked_mul(8))
                .ok_or_else(|| PackerError::Parse("SPK record byte address overflow".into()))?;
            read_exact_at(&mut self.src, addr, &mut bytes)?;
            let little = self.little;
            let rec = (0..seg.rsize)
                .map(|i| rd_f64(&bytes, i * 8, little))
                .collect();
            self.cache = Some((idx, rec_idx, rec));
        }
        let rec = match &self.cache {
            Some((_, _, r)) => r,
            None => unreachable_cache()?,
        };
        let (mid, radius) = (rec[0], rec[1]);
        let degree = seg
            .degree()
            .ok_or_else(|| PackerError::Parse("unsupported SPK segment type".into()))?;
        let n1 = degree + 1;
        let tau = (et - mid) / radius;
        let mut p = [0.0; 3];
        let mut v = [0.0; 3];
        for k in 0..3 {
            let (f, df, _) = clenshaw_rva(&rec[2 + k * n1..2 + (k + 1) * n1], tau);
            p[k] = f;
            v[k] = df / radius;
        }
        if seg.data_type == 3 {
            for (k, vk) in v.iter_mut().enumerate() {
                let (f, _, _) = clenshaw_rva(&rec[2 + (3 + k) * n1..2 + (4 + k) * n1], tau);
                *vk = f;
            }
        }
        Ok((
            Vec3::new(p[0], p[1], p[2]),
            Vec3::new(v[0], v[1], v[2]),
            seg.center,
        ))
    }

    /// State (km, km/s) of `target` relative to the SSB (NAIF 0), chaining centers.
    pub fn state_ssb_km(&mut self, target: i32, et: f64) -> Result<(Vec3, Vec3)> {
        let mut pos = Vec3::ZERO;
        let mut vel = Vec3::ZERO;
        let mut id = target;
        for _ in 0..16 {
            if id == 0 {
                return Ok((pos, vel));
            }
            let idx = self.find(id, et).ok_or_else(|| PackerError::Coverage {
                what: format!("SPK target {id}"),
                jd: et_to_jd(et),
            })?;
            let (p, v, center) = self.segment_state(idx, et)?;
            pos = pos + p;
            vel = vel + v;
            id = center;
        }
        Err(PackerError::Parse("SPK center chain too deep".into()))
    }

    /// State of `target` relative to `observer` in AU and AU/day.
    pub fn state_au(&mut self, target: i32, observer: i32, jd: f64) -> Result<PosVel> {
        let et = jd_to_et(jd);
        let (pt, vt) = self.state_ssb_km(target, et)?;
        let (po, vo) = self.state_ssb_km(observer, et)?;
        let k = 1.0 / AU_KM;
        Ok(PosVel::new(
            (pt - po) * k,
            (vt - vo) * (k * SECONDS_PER_DAY),
        ))
    }

    /// Coverage (JD) of `target` as the hull of its segments.
    pub fn target_range(&self, target: i32) -> Option<(f64, f64)> {
        self.segments
            .iter()
            .filter(|s| s.target == target)
            .map(SpkSegment::jd_range)
            .reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)))
    }
}

fn unreachable_cache<T>() -> Result<T> {
    Err(PackerError::Numerical("SPK record cache empty".into()))
}

impl<R: Read + Seek> PlanetaryEphemeris for SpkFile<R> {
    fn state(&mut self, body: Body, jd: f64) -> Result<PosVel> {
        match body {
            Body::Moon => self.state_au(301, 399, jd),
            _ => {
                let id = naif_id(body).ok_or(PackerError::Eph(
                    malik_eph_core::EphError::UnsupportedBody(body),
                ))?;
                self.state_au(id, 0, jd)
            }
        }
    }

    fn emrat(&self) -> f64 {
        self.emrat
    }

    fn coverage(&self, body: Body) -> Option<(f64, f64)> {
        let id = if body == Body::Moon {
            301
        } else {
            naif_id(body)?
        };
        self.target_range(id)
    }
}

fn read_exact_at<R: Read + Seek>(src: &mut R, offset: u64, buf: &mut [u8]) -> Result<()> {
    src.seek(SeekFrom::Start(offset))?;
    src.read_exact(buf)
        .map_err(|e| PackerError::Parse(format!("truncated DAF file at byte {offset}: {e}")))
}

fn rd_f64(b: &[u8], o: usize, little: bool) -> f64 {
    let a: [u8; 8] = b[o..o + 8].try_into().unwrap_or([0; 8]);
    if little {
        f64::from_le_bytes(a)
    } else {
        f64::from_be_bytes(a)
    }
}

// ── Writer (used to build test kernels and to export packs back to SPK) ──────────────────

/// A Type 2 segment to be written: equal-length records of Chebyshev coefficients (km).
#[derive(Debug, Clone, PartialEq)]
pub struct SpkType2Segment {
    pub target: i32,
    pub center: i32,
    /// NAIF frame code (1 = J2000/ICRF).
    pub frame: i32,
    /// Start ET of the first record (seconds past J2000 TDB).
    pub init: f64,
    /// Record length in seconds.
    pub intlen: f64,
    /// Chebyshev degree.
    pub degree: usize,
    /// Per record: `X(0..=d), Y(0..=d), Z(0..=d)` in km.
    pub records: Vec<Vec<f64>>,
}

impl SpkType2Segment {
    /// Samples `f(et) -> km` into Chebyshev records over `[init, init + n intlen]`.
    pub fn fit<F: FnMut(f64) -> Vec3>(
        target: i32,
        center: i32,
        init: f64,
        intlen: f64,
        n: usize,
        degree: usize,
        mut f: F,
    ) -> Self {
        let mut records = Vec::with_capacity(n);
        for r in 0..n {
            let mid = init + (r as f64 + 0.5) * intlen;
            let half = 0.5 * intlen;
            // Chebyshev interpolation at Gauss-Chebyshev nodes (first kind).
            let m = degree + 1;
            let samples: Vec<Vec3> = (0..m)
                .map(|j| {
                    let x = (core::f64::consts::PI * (j as f64 + 0.5) / m as f64).cos();
                    f(mid + half * x)
                })
                .collect();
            let mut rec = vec![0.0; 3 * m];
            for k in 0..m {
                let mut acc = [0.0; 3];
                for (j, s) in samples.iter().enumerate() {
                    let w = (core::f64::consts::PI * k as f64 * (j as f64 + 0.5) / m as f64).cos();
                    acc[0] += s.x * w;
                    acc[1] += s.y * w;
                    acc[2] += s.z * w;
                }
                let norm = if k == 0 { 1.0 } else { 2.0 } / m as f64;
                for c in 0..3 {
                    rec[c * m + k] = acc[c] * norm;
                }
            }
            records.push(rec);
        }
        Self {
            target,
            center,
            frame: 1,
            init,
            intlen,
            degree,
            records,
        }
    }
}

/// Serializes Type 2 segments as a little-endian DAF/SPK kernel.
pub fn write_spk_type2(segments: &[SpkType2Segment]) -> Result<Vec<u8>> {
    // One summary record holds (128 − 3) / 5 = 25 summaries.
    if segments.is_empty() || segments.len() > 25 {
        return Err(PackerError::Argument(
            "write_spk_type2 supports 1..=25 segments".into(),
        ));
    }
    let mut out = vec![0u8; 3 * RECORD];
    out[..8].copy_from_slice(b"DAF/SPK ");
    out[8..12].copy_from_slice(&2i32.to_le_bytes());
    out[12..16].copy_from_slice(&6i32.to_le_bytes());
    let name = b"MALIK-EPH TEST SPK";
    out[16..16 + name.len()].copy_from_slice(name);
    for b in &mut out[16 + name.len()..76] {
        *b = b' ';
    }
    out[76..80].copy_from_slice(&2i32.to_le_bytes());
    out[80..84].copy_from_slice(&2i32.to_le_bytes());
    out[88..96].copy_from_slice(b"LTL-IEEE");
    let ftp = b"FTPSTR:\r:\n:\r\n:\r\x00:\x81:\x10\xce:ENDFTP";
    out[699..699 + ftp.len()].copy_from_slice(ftp);
    // Name record (record 3): blanks.
    for b in &mut out[2 * RECORD..3 * RECORD] {
        *b = b' ';
    }
    let mut summaries = Vec::new();
    for seg in segments {
        let rsize = 2 + 3 * (seg.degree + 1);
        if seg.records.iter().any(|r| r.len() != 3 * (seg.degree + 1)) {
            return Err(PackerError::Argument("record length mismatch".into()));
        }
        let begin = out.len() / 8 + 1;
        for (i, r) in seg.records.iter().enumerate() {
            let mid = seg.init + (i as f64 + 0.5) * seg.intlen;
            out.extend_from_slice(&mid.to_le_bytes());
            out.extend_from_slice(&(0.5 * seg.intlen).to_le_bytes());
            for c in r {
                out.extend_from_slice(&c.to_le_bytes());
            }
        }
        for v in [seg.init, seg.intlen, rsize as f64, seg.records.len() as f64] {
            out.extend_from_slice(&v.to_le_bytes());
        }
        let end = out.len() / 8;
        let start_et = seg.init;
        let end_et = seg.init + seg.intlen * seg.records.len() as f64;
        summaries.push((
            start_et,
            end_et,
            [
                seg.target,
                seg.center,
                seg.frame,
                2,
                begin as i32,
                end as i32,
            ],
        ));
    }
    let free = (out.len() / 8 + 1) as i32;
    out[84..88].copy_from_slice(&free.to_le_bytes());
    // Summary record (record 2).
    let base = RECORD;
    out[base..base + 8].copy_from_slice(&0f64.to_le_bytes());
    out[base + 8..base + 16].copy_from_slice(&0f64.to_le_bytes());
    out[base + 16..base + 24].copy_from_slice(&(summaries.len() as f64).to_le_bytes());
    for (i, (s, e, ints)) in summaries.iter().enumerate() {
        let o = base + (3 + i * 5) * 8;
        out[o..o + 8].copy_from_slice(&s.to_le_bytes());
        out[o + 8..o + 16].copy_from_slice(&e.to_le_bytes());
        for (k, v) in ints.iter().enumerate() {
            out[o + 16 + 4 * k..o + 20 + 4 * k].copy_from_slice(&v.to_le_bytes());
        }
    }
    // Pad to a whole record.
    let pad = (RECORD - out.len() % RECORD) % RECORD;
    out.extend(std::iter::repeat_n(0u8, pad));
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kepler::KeplerPlanets;

    fn km(p: PosVel) -> Vec3 {
        p.pos * AU_KM
    }

    /// Synthetic geocentric Moon (km) used by the test kernel.
    fn moon_geo(et: f64) -> Vec3 {
        let w = core::f64::consts::TAU / (27.321_661 * SECONDS_PER_DAY);
        let r = 384_400.0;
        Vec3::new(
            r * (w * et).cos(),
            r * (w * et).sin(),
            0.1 * r * (w * et).sin(),
        )
    }

    /// Builds a kernel with the DE structure (Sun/EMB/Mercury bary → SSB, Moon/Earth → EMB).
    fn synthetic_kernel() -> Vec<u8> {
        let init = jd_to_et(2_451_500.0);
        let day = SECONDS_PER_DAY;
        let bary = |b: Body| {
            let mut kk = KeplerPlanets;
            move |et: f64| km(kk.state(b, et_to_jd(et)).unwrap())
        };
        let sun = SpkType2Segment::fit(10, 0, init, 16.0 * day, 8, 11, bary(Body::Sun));
        let emb = SpkType2Segment::fit(
            3,
            0,
            init,
            16.0 * day,
            8,
            13,
            bary(Body::EarthMoonBarycenter),
        );
        let mer = SpkType2Segment::fit(1, 0, init, 8.0 * day, 16, 13, bary(Body::Mercury));
        let mu = crate::constants::EMRAT;
        let moon = SpkType2Segment::fit(301, 3, init, 4.0 * day, 32, 13, move |et| {
            moon_geo(et) * (mu / (1.0 + mu))
        });
        let earth = SpkType2Segment::fit(399, 3, init, 4.0 * day, 32, 13, move |et| {
            moon_geo(et) * (-1.0 / (1.0 + mu))
        });
        write_spk_type2(&[sun, emb, mer, moon, earth]).unwrap()
    }

    #[test]
    fn roundtrip_synthetic_de_structure() {
        let bytes = synthetic_kernel();
        assert_eq!(bytes.len() % RECORD, 0);
        let mut spk = SpkFile::from_bytes(bytes).unwrap();
        assert_eq!(spk.segments().len(), 5);
        assert_eq!(spk.segments()[1].degree(), Some(13));
        let mut kep = KeplerPlanets;
        for jd in [2_451_500.0, 2_451_545.3, 2_451_600.77, 2_451_627.9] {
            for b in [Body::Sun, Body::EarthMoonBarycenter, Body::Mercury] {
                let s = PlanetaryEphemeris::state(&mut spk, b, jd).unwrap();
                let e = kep.state(b, jd).unwrap();
                assert!(
                    (s.pos - e.pos).norm() < 1e-11,
                    "{b:?} pos {:e}",
                    (s.pos - e.pos).norm()
                );
                assert!(
                    (s.vel - e.vel).norm() < 1e-10,
                    "{b:?} vel {:e}",
                    (s.vel - e.vel).norm()
                );
            }
            // Geocentric Moon = 301 − 399 (both about EMB).
            let m = PlanetaryEphemeris::state(&mut spk, Body::Moon, jd).unwrap();
            assert!((m.pos * AU_KM - moon_geo(jd_to_et(jd))).norm() < 1e-4);
            // Earth from EMB + Moon matches the 399 chain.
            let e = crate::ephemeris::barycentric(&mut spk, Body::Earth, jd).unwrap();
            let direct = spk.state_au(399, 0, jd).unwrap();
            assert!((e.pos - direct.pos).norm() < 1e-13);
        }
        assert!(PlanetaryEphemeris::state(&mut spk, Body::Sun, 2_400_000.0).is_err());
        let (lo, hi) = spk.coverage(Body::Sun).unwrap();
        assert!((lo - 2_451_500.0).abs() < 1e-9 && (hi - 2_451_628.0).abs() < 1e-9);
    }

    #[test]
    fn rejects_garbage() {
        assert!(SpkFile::from_bytes(vec![0u8; 2048]).is_err());
        let mut bytes = synthetic_kernel();
        bytes.truncate(3000);
        assert!(SpkFile::from_bytes(bytes).is_err());
    }

    #[test]
    fn rejects_overflowing_and_nan_directory_and_non_type2_degree() {
        // Unsupported SPK segment type returns None rather than underflowing rsize - 2.
        let non_t2 = SpkSegment {
            start_et: 0.0,
            end_et: 1.0,
            target: 1,
            center: 0,
            frame: 1,
            data_type: 13,
            begin: 257,
            end: 260,
            init: 0.0,
            intlen: 0.0,
            rsize: 0,
            n_records: 0,
        };
        assert_eq!(non_t2.degree(), None);

        // Craft a minimal 3-record DAF/SPK whose Type 2 directory has RSIZE * N == 2^64 (mod 2^64 == 0)
        // or INTLEN == NaN; both must be rejected cleanly without panicking or allocating 16 TiB.
        let craft = |intlen: f64, rsize: f64, nrec: f64| -> Vec<u8> {
            let mut b = vec![0u8; 3 * RECORD];
            b[..7].copy_from_slice(b"DAF/SPK");
            b[8..12].copy_from_slice(&2_i32.to_le_bytes());
            b[12..16].copy_from_slice(&6_i32.to_le_bytes());
            b[76..80].copy_from_slice(&2_i32.to_le_bytes());
            b[88..96].copy_from_slice(b"LTL-IEEE");
            // Summary record #2: next=0, prev=0, nsum=1
            b[RECORD + 16..RECORD + 24].copy_from_slice(&1.0_f64.to_le_bytes());
            let base = RECORD + 24;
            b[base..base + 8].copy_from_slice(&0.0_f64.to_le_bytes());
            b[base + 8..base + 16].copy_from_slice(&1.0_f64.to_le_bytes());
            let ints = [1_i32, 0, 1, 2, 257, 260];
            for (k, v) in ints.iter().enumerate() {
                b[base + 16 + 4 * k..base + 20 + 4 * k].copy_from_slice(&v.to_le_bytes());
            }
            // Directory at words 257..=260 -> byte offset 256 * 8 = 2048 (record #3)
            let dir = 2 * RECORD;
            b[dir..dir + 8].copy_from_slice(&0.0_f64.to_le_bytes());
            b[dir + 8..dir + 16].copy_from_slice(&intlen.to_le_bytes());
            b[dir + 16..dir + 24].copy_from_slice(&rsize.to_le_bytes());
            b[dir + 24..dir + 32].copy_from_slice(&nrec.to_le_bytes());
            b
        };
        // 2^41 * 2^23 == 2^64 (wraps to 0 in u64 without checked_mul)
        assert!(
            SpkFile::from_bytes(craft(1.0, (1_u64 << 41) as f64, (1_u64 << 23) as f64)).is_err()
        );
        // NaN INTLEN on an otherwise valid 1-record segment
        let mut valid = synthetic_kernel();
        let spk = SpkFile::from_bytes(valid.clone()).unwrap();
        let end0 = spk.segments()[0].end as usize;
        let intlen_off = (end0 - 4) * 8 + 8;
        valid[intlen_off..intlen_off + 8].copy_from_slice(&f64::NAN.to_le_bytes());
        assert!(SpkFile::from_bytes(valid).is_err());
    }
}
