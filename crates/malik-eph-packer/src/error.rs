//! Error type of the packer.

use core::fmt;

use malik_eph_core::EphError;

/// Every failure the packer can report (I/O, malformed NASA files, network, numerics).
#[derive(Debug, Clone, PartialEq)]
pub enum PackerError {
    /// File-system or stream failure.
    Io(String),
    /// Malformed DAF/SPK, ASCII DE, Horizons or fixture input.
    Parse(String),
    /// HTTP / Horizons API failure.
    Network(String),
    /// Requested epoch outside the data available for a body.
    Coverage { what: String, jd: f64 },
    /// Numerical failure (non-finite state, integrator breakdown).
    Numerical(String),
    /// Invalid user argument.
    Argument(String),
    /// Error bubbled up from the core / `.meph` format crates.
    Eph(EphError),
}

impl fmt::Display for PackerError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(m) => write!(f, "I/O error: {m}"),
            Self::Parse(m) => write!(f, "parse error: {m}"),
            Self::Network(m) => write!(f, "network error: {m}"),
            Self::Coverage { what, jd } => write!(f, "no coverage for {what} at JD {jd}"),
            Self::Numerical(m) => write!(f, "numerical error: {m}"),
            Self::Argument(m) => write!(f, "invalid argument: {m}"),
            Self::Eph(e) => write!(f, "ephemeris error: {e}"),
        }
    }
}

impl std::error::Error for PackerError {}

impl From<EphError> for PackerError {
    fn from(e: EphError) -> Self {
        Self::Eph(e)
    }
}

impl From<std::io::Error> for PackerError {
    fn from(e: std::io::Error) -> Self {
        Self::Io(e.to_string())
    }
}

/// Shorthand result type.
pub type Result<T> = core::result::Result<T, PackerError>;
