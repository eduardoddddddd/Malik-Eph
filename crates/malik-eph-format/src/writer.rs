//! Deterministic `.meph` v1 writer.

use malik_eph_core::EphError;

use crate::checksum::Fnv1a64;
use crate::layout::{
    Encoding, SegmentEntry, CHECKSUM_OFFSET, DIR_ENTRY_LEN, HEADER_LEN, MAGIC, QUANT_MAX, VERSION,
};
use crate::segment::ChebyshevSegment;

/// Builds a `.meph` archive in memory. Output bytes depend only on the inputs.
#[derive(Debug, Clone)]
pub struct MephWriter {
    emrat: f64,
    entries: Vec<SegmentEntry>,
    payloads: Vec<Vec<u8>>,
}

impl MephWriter {
    /// Creates a writer recording the Earth/Moon mass ratio `emrat`.
    pub fn new(emrat: f64) -> Self {
        Self {
            emrat,
            entries: Vec::new(),
            payloads: Vec::new(),
        }
    }

    /// Number of segments added so far.
    pub fn segment_count(&self) -> usize {
        self.entries.len()
    }

    /// Encodes and appends a segment. Directory order equals insertion order,
    /// and earlier segments win when ranges of the same body overlap.
    pub fn add_segment(
        &mut self,
        seg: &ChebyshevSegment,
        encoding: Encoding,
    ) -> Result<(), EphError> {
        seg.validate()?;
        let count = seg.granule_count();
        let glen = encoding.granule_len(seg.degree);
        let mut payload = Vec::with_capacity(count * glen);
        for i in 0..count {
            let g = seg.granule(i);
            match encoding {
                Encoding::Float64 => {
                    for axis in g {
                        for c in axis {
                            payload.extend_from_slice(&c.to_le_bytes());
                        }
                    }
                }
                Encoding::QuantizedI32 => encode_quantized(&g, &mut payload)?,
            }
        }
        debug_assert_eq!(payload.len(), count * glen);
        self.entries.push(SegmentEntry {
            body: seg.body,
            quality: seg.quality,
            segment_start_jd: seg.start_jd,
            segment_end_jd: seg.end_jd,
            granule_days: seg.granule_days,
            degree: seg.degree,
            encoding,
            granule_count: count as u32,
            byte_offset: 0,
            byte_len: payload.len() as u64,
        });
        self.payloads.push(payload);
        Ok(())
    }

    /// Serializes header, directory and payloads, and stamps the FNV-1a 64 checksum.
    pub fn finish(&self) -> Result<Vec<u8>, EphError> {
        if self.entries.is_empty() {
            return Err(EphError::InvalidArgument(
                "a .meph archive needs at least one segment",
            ));
        }
        if !self.emrat.is_finite() {
            return Err(EphError::InvalidArgument("emrat must be finite"));
        }
        let start = self
            .entries
            .iter()
            .map(|e| e.segment_start_jd)
            .fold(f64::INFINITY, f64::min);
        let end = self
            .entries
            .iter()
            .map(|e| e.segment_end_jd)
            .fold(f64::NEG_INFINITY, f64::max);
        let dir_end = HEADER_LEN + self.entries.len() * DIR_ENTRY_LEN;
        let total = dir_end + self.payloads.iter().map(Vec::len).sum::<usize>();

        let mut out = Vec::with_capacity(total);
        out.extend_from_slice(&MAGIC);
        out.extend_from_slice(&VERSION.to_le_bytes());
        out.extend_from_slice(&0u16.to_le_bytes()); // flags
        out.extend_from_slice(&(HEADER_LEN as u32).to_le_bytes());
        out.extend_from_slice(&(self.entries.len() as u32).to_le_bytes());
        out.extend_from_slice(&start.to_le_bytes());
        out.extend_from_slice(&end.to_le_bytes());
        out.extend_from_slice(&self.emrat.to_le_bytes());
        out.extend_from_slice(&(total as u64).to_le_bytes());
        out.extend_from_slice(&0u64.to_le_bytes()); // checksum placeholder
        out.extend_from_slice(&[0u8; 8]);
        debug_assert_eq!(out.len(), HEADER_LEN);

        let mut offset = dir_end as u64;
        for e in &self.entries {
            let mut e = *e;
            e.byte_offset = offset;
            offset += e.byte_len;
            e.encode(&mut out);
        }
        for p in &self.payloads {
            out.extend_from_slice(p);
        }
        debug_assert_eq!(out.len(), total);

        let sum = file_checksum(&out);
        out[CHECKSUM_OFFSET..CHECKSUM_OFFSET + 8].copy_from_slice(&sum.to_le_bytes());
        Ok(out)
    }
}

/// FNV-1a 64 over the whole file with the checksum field read as zeros.
pub(crate) fn file_checksum(bytes: &[u8]) -> u64 {
    let mut h = Fnv1a64::new();
    h.update(&bytes[..CHECKSUM_OFFSET]);
    h.update_zeros(8);
    h.update(&bytes[CHECKSUM_OFFSET + 8..]);
    h.finish()
}

/// Granule layout: `c0_x, c0_y, c0_z: f64`, `scale: f32`, then `q_k: i32` for
/// x (k = 1..=N), y and z, with `c_k = q_k * scale / k^2`.
///
/// Weighting by `k^2` makes the quantization error of `c_k` shrink as `1/k^2`,
/// bounding the velocity error by `N * scale / (2 h)` instead of `~N^3`.
fn encode_quantized(g: &[&[f64]; 3], out: &mut Vec<u8>) -> Result<(), EphError> {
    let n = g[0].len() - 1;
    let mut max_w = 0.0_f64;
    for axis in g {
        for (k, c) in axis.iter().enumerate().skip(1) {
            max_w = max_w.max(c.abs() * (k * k) as f64);
        }
    }
    // Round the scale up so that |q_k| <= QUANT_MAX always holds.
    let mut scale = ((max_w / QUANT_MAX) * (1.0 + 1e-6)) as f32;
    if !scale.is_finite() {
        return Err(EphError::InvalidArgument(
            "coefficients too large for QuantizedI32",
        ));
    }
    if !scale.is_normal() {
        scale = f32::MIN_POSITIVE;
    }
    let scale_f64 = f64::from(scale);
    for axis in g {
        out.extend_from_slice(&axis[0].to_le_bytes());
    }
    out.extend_from_slice(&scale.to_le_bytes());
    for axis in g {
        for k in 1..=n {
            let q = (axis[k] * (k * k) as f64 / scale_f64).round();
            if q.abs() > f64::from(i32::MAX) {
                return Err(EphError::InvalidArgument("quantized coefficient overflow"));
            }
            out.extend_from_slice(&(q as i32).to_le_bytes());
        }
    }
    Ok(())
}
