//! Zero-copy `.meph` v1 reader over a borrowed byte slice.

use malik_eph_core::{Body, EphError, JulianDate, QualityFlag, StateVector};

use crate::chebyshev::{assemble_state, clenshaw_rva_with};
use crate::layout::{
    rd_f32, rd_f64, rd_i32, rd_u16, rd_u32, rd_u64, Encoding, SegmentEntry, DIR_ENTRY_LEN,
    HEADER_LEN, MAGIC, VERSION,
};
use crate::writer::file_checksum;

/// Validated view over a `.meph` archive. Evaluation is lock-free and allocation-free.
#[derive(Debug, Clone)]
pub struct MephReader<'a> {
    bytes: &'a [u8],
    start_jd: f64,
    end_jd: f64,
    emrat: f64,
    checksum: u64,
    entries: Vec<SegmentEntry>,
}

impl<'a> MephReader<'a> {
    /// Parses the header and directory, verifying magic, version, length,
    /// checksum and every segment's bounds.
    pub fn new(bytes: &'a [u8]) -> Result<Self, EphError> {
        if bytes.len() < HEADER_LEN {
            return Err(EphError::CorruptArchive("file shorter than header"));
        }
        if bytes[..4] != MAGIC {
            return Err(EphError::CorruptArchive("bad magic (expected MEPH)"));
        }
        if rd_u16(bytes, 4) != VERSION {
            return Err(EphError::CorruptArchive("unsupported .meph version"));
        }
        if rd_u32(bytes, 8) as usize != HEADER_LEN {
            return Err(EphError::CorruptArchive("unexpected header length"));
        }
        if rd_u64(bytes, 40) != bytes.len() as u64 {
            return Err(EphError::CorruptArchive(
                "file length mismatch (truncated?)",
            ));
        }
        let checksum = rd_u64(bytes, 48);
        if file_checksum(bytes) != checksum {
            return Err(EphError::CorruptArchive("checksum mismatch"));
        }
        let count = rd_u32(bytes, 12) as usize;
        let dir_end = count
            .checked_mul(DIR_ENTRY_LEN)
            .and_then(|d| d.checked_add(HEADER_LEN))
            .filter(|&d| d <= bytes.len())
            .ok_or(EphError::CorruptArchive("directory out of bounds"))?;
        let mut entries = Vec::with_capacity(count);
        for i in 0..count {
            let at = HEADER_LEN + i * DIR_ENTRY_LEN;
            let e = SegmentEntry::decode(&bytes[at..at + DIR_ENTRY_LEN], bytes.len())?;
            if e.byte_offset < dir_end as u64 {
                return Err(EphError::CorruptArchive(
                    "segment payload overlaps directory",
                ));
            }
            entries.push(e);
        }
        let start_jd = rd_f64(bytes, 16);
        let end_jd = rd_f64(bytes, 24);
        if !(start_jd.is_finite() && end_jd.is_finite() && start_jd <= end_jd) {
            return Err(EphError::CorruptArchive("invalid archive time range"));
        }
        Ok(Self {
            bytes,
            start_jd,
            end_jd,
            emrat: rd_f64(bytes, 32),
            checksum,
            entries,
        })
    }

    pub fn start_jd(&self) -> f64 {
        self.start_jd
    }

    pub fn end_jd(&self) -> f64 {
        self.end_jd
    }

    pub fn emrat(&self) -> f64 {
        self.emrat
    }

    pub fn checksum(&self) -> u64 {
        self.checksum
    }

    /// Segment directory in on-disk order.
    pub fn segments(&self) -> &[SegmentEntry] {
        &self.entries
    }

    /// True if any segment stores `body`.
    pub fn has_body(&self, body: Body) -> bool {
        self.entries.iter().any(|e| e.body == body)
    }

    /// Time span `[min, max]` covered by `body`, if present.
    pub fn body_range(&self, body: Body) -> Option<(f64, f64)> {
        self.entries
            .iter()
            .filter(|e| e.body == body)
            .fold(None, |acc, e| {
                let (lo, hi) = acc.unwrap_or((e.segment_start_jd, e.segment_end_jd));
                Some((lo.min(e.segment_start_jd), hi.max(e.segment_end_jd)))
            })
    }

    /// First segment (directory order) of `body` covering `jd`.
    pub fn find_segment(&self, body: Body, jd: JulianDate) -> Option<&SegmentEntry> {
        self.entries.iter().find(|e| {
            if e.body != body {
                return false;
            }
            let off = offset_days(jd, e.segment_start_jd);
            off >= 0.0 && off <= e.segment_end_jd - e.segment_start_jd
        })
    }

    /// True if `body` is covered at `jd`.
    pub fn covers(&self, body: Body, jd: JulianDate) -> bool {
        self.find_segment(body, jd).is_some()
    }

    /// Evaluates position (AU), velocity (AU/day) and acceleration (AU/day^2)
    /// of `body` at TDB Julian Date `jd`.
    pub fn state(
        &self,
        body: Body,
        jd: JulianDate,
    ) -> Result<(StateVector, QualityFlag), EphError> {
        match self.find_segment(body, jd) {
            Some(e) => Ok(self.evaluate_entry(e, jd)),
            None => match self.body_range(body) {
                Some((min_jd, max_jd)) => Err(EphError::OutOfRange {
                    jd: jd.as_f64(),
                    min_jd,
                    max_jd,
                }),
                None => Err(EphError::UnsupportedBody(body)),
            },
        }
    }

    /// Evaluates a directory entry at `jd` (clamped into the segment). Zero-alloc.
    pub fn evaluate_entry(&self, e: &SegmentEntry, jd: JulianDate) -> (StateVector, QualityFlag) {
        let g = e.granule_days;
        let h = 0.5 * g;
        let off = offset_days(jd, e.segment_start_jd);
        let last = e.granule_count.saturating_sub(1) as f64;
        let idx = (off / g).floor().clamp(0.0, last);
        let t = ((off - (idx + 0.5) * g) / h).clamp(-1.0, 1.0);
        let n = usize::from(e.degree);
        let glen = e.encoding.granule_len(e.degree);
        let base = e.byte_offset as usize + idx as usize * glen;
        let b = &self.bytes[base..base + glen];

        let mut p = [0.0; 3];
        let mut dp = [0.0; 3];
        let mut d2p = [0.0; 3];
        match e.encoding {
            Encoding::Float64 => {
                for axis in 0..3 {
                    let ab = axis * (n + 1) * 8;
                    (p[axis], dp[axis], d2p[axis]) =
                        clenshaw_rva_with(n, |k| rd_f64(b, ab + k * 8), t);
                }
            }
            Encoding::QuantizedI32 => {
                let scale = f64::from(rd_f32(b, 24));
                for axis in 0..3 {
                    let c0 = rd_f64(b, axis * 8);
                    let qb = 28 + axis * n * 4;
                    (p[axis], dp[axis], d2p[axis]) = clenshaw_rva_with(
                        n,
                        |k| {
                            if k == 0 {
                                c0
                            } else {
                                f64::from(rd_i32(b, qb + (k - 1) * 4)) * scale / (k * k) as f64
                            }
                        },
                        t,
                    );
                }
            }
        }
        (assemble_state(p, dp, d2p, h), e.quality)
    }
}

/// `jd - start` evaluated on the two-part date to avoid cancellation.
#[inline]
fn offset_days(jd: JulianDate, start: f64) -> f64 {
    (jd.high - start) + jd.low
}
