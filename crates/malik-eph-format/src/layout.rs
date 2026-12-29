//! Binary layout constants and little-endian primitives of the `.meph` v1 container.

use malik_eph_core::{Body, EphError, QualityFlag};

use crate::chebyshev::MAX_DEGREE;

/// File magic.
pub const MAGIC: [u8; 4] = *b"MEPH";
/// Format version written and accepted by this crate.
pub const VERSION: u16 = 1;
/// Fixed header length in bytes.
pub const HEADER_LEN: usize = 64;
/// Fixed directory entry length in bytes.
pub const DIR_ENTRY_LEN: usize = 64;
/// Byte offset of the 64-bit checksum field inside the header.
pub const CHECKSUM_OFFSET: usize = 48;

/// Largest quantized magnitude used by [`Encoding::QuantizedI32`] (kept below `i32::MAX`).
pub(crate) const QUANT_MAX: f64 = 2_147_483_000.0;

/// Per-segment coefficient encoding.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum Encoding {
    /// Raw `f64` Chebyshev coefficients `c_0..=c_N` for x, y and z.
    Float64 = 0,
    /// Per granule: `c_0` of each axis as `f64`, one `f32` scale and
    /// derivative-weighted `i32` integers `q_k = round(c_k k^2 / scale)`, `k = 1..=N`.
    QuantizedI32 = 1,
}

impl Encoding {
    /// Decodes the on-disk tag.
    pub const fn from_u8(v: u8) -> Option<Self> {
        match v {
            0 => Some(Self::Float64),
            1 => Some(Self::QuantizedI32),
            _ => None,
        }
    }

    /// Bytes per granule for a given degree.
    pub const fn granule_len(self, degree: u16) -> usize {
        let n = degree as usize;
        match self {
            Self::Float64 => 3 * (n + 1) * 8,
            Self::QuantizedI32 => 3 * 8 + 4 + 3 * n * 4,
        }
    }
}

/// Decodes an on-disk quality tag.
pub const fn quality_from_u8(v: u8) -> Option<QualityFlag> {
    match v {
        0 => Some(QualityFlag::Observational),
        1 => Some(QualityFlag::NumericalIntegration),
        2 => Some(QualityFlag::ChaoticExtrapolation),
        3 => Some(QualityFlag::Analytical),
        _ => None,
    }
}

/// Parsed directory entry describing one segment.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SegmentEntry {
    pub body: Body,
    pub quality: QualityFlag,
    pub segment_start_jd: f64,
    pub segment_end_jd: f64,
    pub granule_days: f64,
    pub degree: u16,
    pub encoding: Encoding,
    pub granule_count: u32,
    /// Absolute byte offset of the segment payload within the file.
    pub byte_offset: u64,
    pub byte_len: u64,
}

impl SegmentEntry {
    /// Largest granule count accepted by the on-disk `u32` field (one integer of headroom is
    /// kept for the bounded coverage adjustment).
    pub(crate) const MAX_GRANULES: u32 = u32::MAX - 1;

    /// Number of granules needed to cover `[start, end]` with `granule_days`.
    ///
    /// Guarantees exact coverage `n · g >= end − start` (no tolerance is subtracted before
    /// `ceil`, so the tail of the last granule never leaves sub-millisecond gaps uncovered).
    ///
    /// Always terminates: the quotient is validated (`granule_days > 0`, finite ratio not
    /// above `u32::MAX − 1`) before any integer arithmetic, and at most two unit adjustments
    /// are applied on top of `ceil(ratio)` to absorb floating-point rounding of the quotient.
    /// A ratio beyond `f64` integer precision can therefore never spin a `n += 1` loop.
    pub(crate) fn required_granules(
        start: f64,
        end: f64,
        granule_days: f64,
    ) -> Result<u32, EphError> {
        if !(granule_days.is_finite() && granule_days > 0.0) {
            return Err(EphError::InvalidArgument(
                "granule_days must be finite and positive",
            ));
        }
        let span = end - start;
        if !span.is_finite() || span <= 0.0 {
            return Err(EphError::InvalidArgument(
                "segment span must be finite and positive",
            ));
        }
        let ratio = span / granule_days;
        if !ratio.is_finite() || ratio > f64::from(Self::MAX_GRANULES) {
            return Err(EphError::InvalidArgument(
                "segment needs more granules than the u32 layout allows",
            ));
        }
        // `ratio <= u32::MAX - 1`, so the cast is exact and cannot saturate.
        let mut n = (ratio.ceil() as u32).max(1);
        // Bounded correction against the quotient rounding down across an integer.
        for _ in 0..2 {
            if Self::covers_span(f64::from(n), start, end, granule_days) {
                break;
            }
            n = n.saturating_add(1);
        }
        if !Self::covers_span(f64::from(n), start, end, granule_days) {
            return Err(EphError::InvalidArgument(
                "granule count cannot cover segment span exactly",
            ));
        }
        Ok(n)
    }

    /// True if `count` granules of `granule_days` cover `[start, end]` exactly.
    #[inline]
    pub(crate) fn covers_span(count: f64, start: f64, end: f64, granule_days: f64) -> bool {
        count * granule_days >= end - start
    }

    pub(crate) fn encode(&self, out: &mut Vec<u8>) {
        out.extend_from_slice(&(self.body as u16).to_le_bytes());
        out.push(self.quality as u8);
        out.push(self.encoding as u8);
        out.extend_from_slice(&self.degree.to_le_bytes());
        out.extend_from_slice(&0u16.to_le_bytes());
        out.extend_from_slice(&self.segment_start_jd.to_le_bytes());
        out.extend_from_slice(&self.segment_end_jd.to_le_bytes());
        out.extend_from_slice(&self.granule_days.to_le_bytes());
        out.extend_from_slice(&self.byte_offset.to_le_bytes());
        out.extend_from_slice(&self.byte_len.to_le_bytes());
        out.extend_from_slice(&self.granule_count.to_le_bytes());
        out.extend_from_slice(&[0u8; 12]);
    }

    /// Parses and validates an entry against a file of `file_len` bytes.
    pub(crate) fn decode(b: &[u8], file_len: usize) -> Result<Self, EphError> {
        let body =
            Body::from_id(rd_u16(b, 0)).ok_or(EphError::CorruptArchive("unknown body id"))?;
        let quality =
            quality_from_u8(b[2]).ok_or(EphError::CorruptArchive("unknown quality flag"))?;
        let encoding =
            Encoding::from_u8(b[3]).ok_or(EphError::CorruptArchive("unknown encoding"))?;
        let degree = rd_u16(b, 4);
        let entry = Self {
            body,
            quality,
            encoding,
            degree,
            segment_start_jd: rd_f64(b, 8),
            segment_end_jd: rd_f64(b, 16),
            granule_days: rd_f64(b, 24),
            byte_offset: rd_u64(b, 32),
            byte_len: rd_u64(b, 40),
            granule_count: rd_u32(b, 48),
        };
        if degree > MAX_DEGREE {
            return Err(EphError::CorruptArchive(
                "segment degree exceeds MAX_DEGREE",
            ));
        }
        if !(entry.segment_start_jd.is_finite()
            && entry.segment_end_jd.is_finite()
            && entry.segment_start_jd < entry.segment_end_jd)
        {
            return Err(EphError::CorruptArchive("invalid segment time range"));
        }
        if !(entry.granule_days.is_finite() && entry.granule_days > 0.0) {
            return Err(EphError::CorruptArchive("invalid granule length"));
        }
        let need = Self::required_granules(
            entry.segment_start_jd,
            entry.segment_end_jd,
            entry.granule_days,
        )
        .map_err(|_| EphError::CorruptArchive("granule count does not cover segment"))?;
        if entry.granule_count == 0
            || entry.granule_count < need
            || !Self::covers_span(
                f64::from(entry.granule_count),
                entry.segment_start_jd,
                entry.segment_end_jd,
                entry.granule_days,
            )
        {
            return Err(EphError::CorruptArchive(
                "granule count does not cover segment",
            ));
        }
        let expect_len = (entry.granule_count as u64)
            .checked_mul(encoding.granule_len(degree) as u64)
            .ok_or(EphError::CorruptArchive("segment size overflow"))?;
        if entry.byte_len != expect_len {
            return Err(EphError::CorruptArchive("segment byte length mismatch"));
        }
        let end = entry
            .byte_offset
            .checked_add(entry.byte_len)
            .ok_or(EphError::CorruptArchive("segment offset overflow"))?;
        if entry.byte_offset < HEADER_LEN as u64 || end > file_len as u64 {
            return Err(EphError::CorruptArchive("segment payload out of bounds"));
        }
        Ok(entry)
    }
}

// ── Little-endian readers (callers guarantee bounds) ─────────────────────────

#[inline]
pub(crate) fn rd_u16(b: &[u8], at: usize) -> u16 {
    u16::from_le_bytes([b[at], b[at + 1]])
}

#[inline]
pub(crate) fn rd_u32(b: &[u8], at: usize) -> u32 {
    let mut a = [0u8; 4];
    a.copy_from_slice(&b[at..at + 4]);
    u32::from_le_bytes(a)
}

#[inline]
pub(crate) fn rd_i32(b: &[u8], at: usize) -> i32 {
    let mut a = [0u8; 4];
    a.copy_from_slice(&b[at..at + 4]);
    i32::from_le_bytes(a)
}

#[inline]
pub(crate) fn rd_f32(b: &[u8], at: usize) -> f32 {
    f32::from_bits(rd_u32(b, at))
}

#[inline]
pub(crate) fn rd_u64(b: &[u8], at: usize) -> u64 {
    let mut a = [0u8; 8];
    a.copy_from_slice(&b[at..at + 8]);
    u64::from_le_bytes(a)
}

#[inline]
pub(crate) fn rd_f64(b: &[u8], at: usize) -> f64 {
    f64::from_bits(rd_u64(b, at))
}

#[cfg(test)]
mod tests {
    use super::SegmentEntry;

    #[test]
    fn required_granules_cover_span_exactly() {
        // Old rule `ceil(ratio - 1e-9)` left the last ~1e-9 granule uncovered.
        let (start, g) = (2_451_545.0, 32.0);
        let end = start + 10.0 * g + 1e-7; // ~8.6 ms past 10 granules
        let n = SegmentEntry::required_granules(start, end, g).unwrap();
        assert_eq!(n, 11);
        assert!(SegmentEntry::covers_span(f64::from(n), start, end, g));
        assert!(!SegmentEntry::covers_span(10.0, start, end, g));

        // Exact multiples do not gain a spurious extra granule.
        assert_eq!(
            SegmentEntry::required_granules(0.0, 320.0, 32.0).unwrap(),
            10
        );
        assert_eq!(SegmentEntry::required_granules(0.0, 1.0, 4.0).unwrap(), 1);

        // Quotients that round near an integer still cover the span.
        for (s, e, g) in [
            (0.0, 0.3, 0.1),
            (0.0, 0.7, 0.1),
            (2_451_545.0, 2_451_545.9, 0.3),
        ] {
            let n = SegmentEntry::required_granules(s, e, g).unwrap();
            assert!(
                SegmentEntry::covers_span(f64::from(n), s, e, g),
                "{s} {e} {g} -> {n}"
            );
        }
    }

    #[test]
    fn required_granules_one_nanoday_past_boundary() {
        // 1e-9 day (~86 µs) beyond 100 granules: needs exactly one more granule.
        let (start, g) = (2_451_545.0, 1.0);
        let end = start + 100.0 * g + 1e-9;
        let n = SegmentEntry::required_granules(start, end, g).unwrap();
        assert!(SegmentEntry::covers_span(f64::from(n), start, end, g));
        assert_eq!(n, 101);
        // Same on a deep-time segment (−4000 BCE scale JD) with a long span.
        let (start, end) = (-740_000.0, -740_000.0 + 3_000_000.0 + 1e-9);
        let n = SegmentEntry::required_granules(start, end, 1.0).unwrap();
        assert!(SegmentEntry::covers_span(f64::from(n), start, end, 1.0));
    }

    #[test]
    fn required_granules_rejects_huge_ratio_immediately() {
        // span / 1e-18 ≈ 1e18: far beyond u32 and f64 integer precision -> error, no loop.
        assert!(SegmentEntry::required_granules(2_451_545.0, 2_451_546.0, 1e-18).is_err());
        // Exactly above the u32 budget.
        assert!(SegmentEntry::required_granules(0.0, f64::from(u32::MAX), 1.0).is_err());
        assert!(SegmentEntry::required_granules(0.0, 0.0, 1.0).is_err());
        assert!(SegmentEntry::required_granules(1.0, 0.0, 1.0).is_err());
        // Invalid granule lengths.
        for g in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(SegmentEntry::required_granules(0.0, 1.0, g).is_err(), "{g}");
        }
        assert!(SegmentEntry::required_granules(0.0, f64::INFINITY, 1.0).is_err());
        // Largest accepted count still succeeds.
        let max = f64::from(SegmentEntry::MAX_GRANULES);
        assert_eq!(
            SegmentEntry::required_granules(0.0, max, 1.0).unwrap(),
            SegmentEntry::MAX_GRANULES
        );
    }
}
