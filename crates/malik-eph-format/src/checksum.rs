//! FNV-1a 64-bit checksum (public-domain algorithm by Fowler, Noll & Vo).

/// FNV-1a 64-bit offset basis.
pub const FNV1A64_OFFSET: u64 = 0xcbf2_9ce4_8422_2325;
/// FNV-1a 64-bit prime.
pub const FNV1A64_PRIME: u64 = 0x0000_0100_0000_01b3;

/// Incremental FNV-1a 64 hasher.
#[derive(Debug, Clone, Copy)]
pub struct Fnv1a64 {
    state: u64,
}

impl Default for Fnv1a64 {
    fn default() -> Self {
        Self::new()
    }
}

impl Fnv1a64 {
    /// Creates a hasher initialised with the FNV offset basis.
    #[inline]
    pub const fn new() -> Self {
        Self {
            state: FNV1A64_OFFSET,
        }
    }

    /// Feeds a byte slice.
    #[inline]
    pub fn update(&mut self, bytes: &[u8]) {
        let mut h = self.state;
        for &b in bytes {
            h ^= u64::from(b);
            h = h.wrapping_mul(FNV1A64_PRIME);
        }
        self.state = h;
    }

    /// Feeds `n` zero bytes (used to blank the checksum field itself).
    #[inline]
    pub fn update_zeros(&mut self, n: usize) {
        let mut h = self.state;
        for _ in 0..n {
            h = h.wrapping_mul(FNV1A64_PRIME);
        }
        self.state = h;
    }

    /// Returns the current digest.
    #[inline]
    pub const fn finish(self) -> u64 {
        self.state
    }
}

/// One-shot FNV-1a 64 of a byte slice.
#[inline]
pub fn fnv1a64(bytes: &[u8]) -> u64 {
    let mut h = Fnv1a64::new();
    h.update(bytes);
    h.finish()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn known_vectors() {
        // Reference vectors from the FNV specification.
        assert_eq!(fnv1a64(b""), 0xcbf2_9ce4_8422_2325);
        assert_eq!(fnv1a64(b"a"), 0xaf63_dc4c_8601_ec8c);
        assert_eq!(fnv1a64(b"foobar"), 0x8594_4171_f739_67e8);
    }

    #[test]
    fn zeros_match_explicit_zero_bytes() {
        let mut a = Fnv1a64::new();
        a.update(b"xy");
        a.update_zeros(8);
        a.update(b"z");
        let mut b = Fnv1a64::new();
        b.update(b"xy");
        b.update(&[0u8; 8]);
        b.update(b"z");
        assert_eq!(a.finish(), b.finish());
    }
}
