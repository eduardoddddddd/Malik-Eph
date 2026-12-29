//! Prioritized cascade of `.meph` packs (e.g. modern high-precision pack first,
//! long-span historical pack as fallback).

use malik_eph_core::{Body, EphError, JulianDate, QualityFlag, StateVector};

use crate::reader::MephReader;

/// Ordered list of packs; the first pack covering `(body, jd)` answers.
#[derive(Debug, Clone, Default)]
pub struct EphemerisArchive<'a> {
    packs: Vec<MephReader<'a>>,
}

impl<'a> EphemerisArchive<'a> {
    pub fn new() -> Self {
        Self { packs: Vec::new() }
    }

    /// Builds an archive from packs in priority order (highest first).
    pub fn from_packs(packs: Vec<MephReader<'a>>) -> Self {
        Self { packs }
    }

    /// Appends a pack with lower priority than all existing ones.
    pub fn push(&mut self, pack: MephReader<'a>) {
        self.packs.push(pack);
    }

    /// Parses `bytes` and appends it as the lowest-priority pack.
    pub fn push_bytes(&mut self, bytes: &'a [u8]) -> Result<(), EphError> {
        self.packs.push(MephReader::new(bytes)?);
        Ok(())
    }

    pub fn packs(&self) -> &[MephReader<'a>] {
        &self.packs
    }

    /// Index of the pack that would answer `(body, jd)`.
    pub fn resolve(&self, body: Body, jd: JulianDate) -> Option<usize> {
        self.packs.iter().position(|p| p.covers(body, jd))
    }

    /// Evaluates `body` at `jd` through the cascade.
    pub fn state(
        &self,
        body: Body,
        jd: JulianDate,
    ) -> Result<(StateVector, QualityFlag), EphError> {
        for p in &self.packs {
            if let Some(e) = p.find_segment(body, jd) {
                return Ok(p.evaluate_entry(e, jd));
            }
        }
        let range = self
            .packs
            .iter()
            .filter_map(|p| p.body_range(body))
            .reduce(|(a, b), (c, d)| (a.min(c), b.max(d)));
        match range {
            Some((min_jd, max_jd)) => Err(EphError::OutOfRange {
                jd: jd.as_f64(),
                min_jd,
                max_jd,
            }),
            None => Err(EphError::UnsupportedBody(body)),
        }
    }
}
