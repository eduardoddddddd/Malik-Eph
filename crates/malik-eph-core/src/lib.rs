#![forbid(unsafe_code)]
//! Core astronomical types, physical IAU constants, and 3D vector/matrix math for `Malik-Eph`.

use core::fmt;
use core::ops::{Add, Mul, Neg, Sub};

// ── IAU / JPL Physical Constants (Public Domain) ─────────────────────────────

/// Exact IAU 2012 Resolution B2 Astronomical Unit in meters.
pub const AU_METERS: f64 = 149_597_870_700.0;

/// Exact SI speed of light in meters per second.
pub const SPEED_OF_LIGHT_MPS: f64 = 299_792_458.0;

/// Seconds per Julian day.
pub const SECONDS_PER_DAY: f64 = 86_400.0;

/// Speed of light in Astronomical Units per Julian day (`c * 86400 / AU`).
pub const SPEED_OF_LIGHT_AU_PER_DAY: f64 = (SPEED_OF_LIGHT_MPS * SECONDS_PER_DAY) / AU_METERS;

/// Light-time for 1 AU in Julian days (`1 / c_au_per_day`, ~0.00577551833109 days).
pub const LIGHT_TIME_DAYS_PER_AU: f64 = AU_METERS / (SPEED_OF_LIGHT_MPS * SECONDS_PER_DAY);

/// Heliocentric gravitational parameter `GM_Sun` in `AU^3 / day^2` (JPL DE440/DE441 value).
pub const GM_SUN_AU3_PER_DAY2: f64 = 2.959_122_082_855_911e-4;

/// Relativistic factor `2 * GM_Sun / c^2` in AU (Shapiro light deflection constant, ~1.97412574e-8 AU).
pub const TWO_GM_SUN_OVER_C2_AU: f64 =
    2.0 * GM_SUN_AU3_PER_DAY2 / (SPEED_OF_LIGHT_AU_PER_DAY * SPEED_OF_LIGHT_AU_PER_DAY);

/// Default Earth/Moon mass ratio `M_Earth / M_Moon` from NASA JPL DE440/DE441.
pub const EMRAT_DE441: f64 = 81.30056822149722;

/// Julian Date of J2000.0 epoch (`2000-01-01T12:00:00 TT/TDB`).
pub const JD_J2000: f64 = 2_451_545.0;

/// Days per Julian century.
pub const DAYS_PER_JULIAN_CENTURY: f64 = 36_525.0;

/// WGS84 / IERS Earth equatorial radius in meters.
pub const EARTH_EQUATORIAL_RADIUS_M: f64 = 6_378_137.0;

/// WGS84 Earth flattening `f = 1 / 298.257223563`.
pub const EARTH_FLATTENING_WGS84: f64 = 1.0 / 298.257_223_563;

/// Mean lunar radius in meters (IAU working group value for eclipse geometry).
pub const MOON_RADIUS_M: f64 = 1_737_400.0;

/// Nominal solar photospheric radius in meters (IAU 2015 Resolution B3).
pub const SUN_RADIUS_M: f64 = 695_700_000.0;

// ── Domain Enumerations ──────────────────────────────────────────────────────

/// Celestial bodies and orbital points supported by `Malik-Eph`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u16)]
pub enum Body {
    Sun = 0,
    Moon = 1,
    Mercury = 2,
    Venus = 3,
    Mars = 4,
    Jupiter = 5,
    Saturn = 6,
    Uranus = 7,
    Neptune = 8,
    Pluto = 9,
    MeanNode = 10,
    TrueNode = 11,
    MeanLilith = 12,
    OsculatingLilith = 13,
    Earth = 14,
    Chiron = 15,
    Pholus = 16,
    Ceres = 17,
    Pallas = 18,
    Juno = 19,
    Vesta = 20,
    /// Internal JPL storage target: Earth-Moon Barycenter relative to SSB.
    EarthMoonBarycenter = 100,
}

impl Body {
    /// Converts a raw numeric ID into a `Body`, if valid.
    pub const fn from_id(id: u16) -> Option<Self> {
        match id {
            0 => Some(Self::Sun),
            1 => Some(Self::Moon),
            2 => Some(Self::Mercury),
            3 => Some(Self::Venus),
            4 => Some(Self::Mars),
            5 => Some(Self::Jupiter),
            6 => Some(Self::Saturn),
            7 => Some(Self::Uranus),
            8 => Some(Self::Neptune),
            9 => Some(Self::Pluto),
            10 => Some(Self::MeanNode),
            11 => Some(Self::TrueNode),
            12 => Some(Self::MeanLilith),
            13 => Some(Self::OsculatingLilith),
            14 => Some(Self::Earth),
            15 => Some(Self::Chiron),
            16 => Some(Self::Pholus),
            17 => Some(Self::Ceres),
            18 => Some(Self::Pallas),
            19 => Some(Self::Juno),
            20 => Some(Self::Vesta),
            100 => Some(Self::EarthMoonBarycenter),
            _ => None,
        }
    }
}

/// Provenance and physical reliability of an evaluated coordinate.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum QualityFlag {
    /// Backed directly by observational JPL ephemeris (e.g. DE440/DE441 or JPL#171 in 1600–2500).
    Observational = 0,
    /// Numerically integrated over DE441 for stable main-belt orbits outside modern window.
    NumericalIntegration = 1,
    /// Extrapolated beyond Lyapunov predictability horizon (e.g. Centaur Chiron prior to ~700 CE).
    ChaoticExtrapolation = 2,
    /// Analytical orbital element formula (e.g. Mean Lunar Node / Mean Lilith).
    Analytical = 3,
}

/// Coordinate reference system for output angles.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum CoordFrame {
    /// Apparent True Ecliptic and Equinox of Date (tropical astrological longitude & latitude).
    EclipticTropicalOfDate,
    /// Apparent True Equator and Equinox of Date (right ascension & declination).
    EquatorialOfDate,
    /// Astrometric J2000 / ICRS equatorial frame.
    Icrs,
}

/// Astrological house division system.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum HouseSystem {
    Placidus,
    Koch,
    Porphyry,
    Regiomontanus,
    Campanus,
    Equal,
    WholeSign,
    Alcabitius,
    Morinus,
    Topocentric,
}

impl HouseSystem {
    /// Resolves single-letter traditional codes (`'P'`, `'K'`, `'O'`, `'R'`, `'C'`, `'E'`/`'A'`, `'W'`, `'B'`, `'M'`, `'T'`).
    pub const fn from_code(ch: u8) -> Option<Self> {
        match ch.to_ascii_uppercase() {
            b'P' => Some(Self::Placidus),
            b'K' => Some(Self::Koch),
            b'O' => Some(Self::Porphyry),
            b'R' => Some(Self::Regiomontanus),
            b'C' => Some(Self::Campanus),
            b'E' | b'A' => Some(Self::Equal),
            b'W' => Some(Self::WholeSign),
            b'B' => Some(Self::Alcabitius),
            b'M' => Some(Self::Morinus),
            b'T' => Some(Self::Topocentric),
            _ => None,
        }
    }
}

// ── Core Mathematical Types ──────────────────────────────────────────────────

/// Two-part Julian Date `(high + low)` preserving sub-microsecond resolution across 30,000 years.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct JulianDate {
    pub high: f64,
    pub low: f64,
}

impl JulianDate {
    #[inline]
    pub const fn new(high: f64, low: f64) -> Self {
        Self { high, low }
    }

    #[inline]
    pub const fn from_f64(jd: f64) -> Self {
        let high = jd.trunc();
        let low = jd - high;
        Self { high, low }
    }

    #[inline]
    pub const fn as_f64(self) -> f64 {
        self.high + self.low
    }

    #[inline]
    pub fn add_days(self, days: f64) -> Self {
        let d_hi = days.trunc();
        let d_lo = days - d_hi;
        let s_lo = self.low + d_lo;
        let carry = s_lo.trunc();
        Self {
            high: self.high + d_hi + carry,
            low: s_lo - carry,
        }
    }

    /// Julian centuries since J2000.0 (`(JD - 2451545.0) / 36525.0`), evaluated without catastrophic cancellation.
    #[inline]
    pub fn julian_centuries_j2000(self) -> f64 {
        ((self.high - JD_J2000) + self.low) / DAYS_PER_JULIAN_CENTURY
    }
}

/// 3D Cartesian vector (typically AU, AU/day, or AU/day^2).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vec3 {
    pub const ZERO: Self = Self { x: 0.0, y: 0.0, z: 0.0 };

    #[inline]
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    #[inline]
    pub fn dot(self, rhs: Self) -> f64 {
        self.x * rhs.x + self.y * rhs.y + self.z * rhs.z
    }

    #[inline]
    pub fn cross(self, rhs: Self) -> Self {
        Self {
            x: self.y * rhs.z - self.z * rhs.y,
            y: self.z * rhs.x - self.x * rhs.z,
            z: self.x * rhs.y - self.y * rhs.x,
        }
    }

    #[inline]
    pub fn norm_sq(self) -> f64 {
        self.dot(self)
    }

    #[inline]
    pub fn norm(self) -> f64 {
        self.norm_sq().sqrt()
    }

    #[inline]
    pub fn normalized(self) -> Self {
        let n = self.norm();
        if n == 0.0 {
            Self::ZERO
        } else {
            self * (1.0 / n)
        }
    }
}

impl Add for Vec3 {
    type Output = Self;
    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self::new(self.x + rhs.x, self.y + rhs.y, self.z + rhs.z)
    }
}

impl Sub for Vec3 {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.x - rhs.x, self.y - rhs.y, self.z - rhs.z)
    }
}

impl Mul<f64> for Vec3 {
    type Output = Self;
    #[inline]
    fn mul(self, s: f64) -> Self {
        Self::new(self.x * s, self.y * s, self.z * s)
    }
}

impl Neg for Vec3 {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Self::new(-self.x, -self.y, -self.z)
    }
}

/// 3x3 rotation / transformation matrix in row-major order.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Mat3 {
    pub m: [[f64; 3]; 3],
}

impl Mat3 {
    pub const IDENTITY: Self = Self {
        m: [
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ],
    };

    #[inline]
    pub fn mul_vec(self, v: Vec3) -> Vec3 {
        Vec3::new(
            self.m[0][0] * v.x + self.m[0][1] * v.y + self.m[0][2] * v.z,
            self.m[1][0] * v.x + self.m[1][1] * v.y + self.m[1][2] * v.z,
            self.m[2][0] * v.x + self.m[2][1] * v.y + self.m[2][2] * v.z,
        )
    }

    #[inline]
    pub fn mul_mat(self, rhs: Self) -> Self {
        let mut out = [[0.0; 3]; 3];
        let mut i = 0;
        while i < 3 {
            let mut j = 0;
            while j < 3 {
                out[i][j] = self.m[i][0] * rhs.m[0][j]
                    + self.m[i][1] * rhs.m[1][j]
                    + self.m[i][2] * rhs.m[2][j];
                j += 1;
            }
            i += 1;
        }
        Self { m: out }
    }

    #[inline]
    pub const fn transpose(self) -> Self {
        Self {
            m: [
                [self.m[0][0], self.m[1][0], self.m[2][0]],
                [self.m[0][1], self.m[1][1], self.m[2][1]],
                [self.m[0][2], self.m[1][2], self.m[2][2]],
            ],
        }
    }

    /// Rotation around X-axis by `angle_rad` (right-handed astronomical convention: equatorial -> ecliptic uses `+obliquity`).
    #[inline]
    pub fn rot_x(angle_rad: f64) -> Self {
        let (s, c) = angle_rad.sin_cos();
        Self {
            m: [
                [1.0, 0.0, 0.0],
                [0.0, c, s],
                [0.0, -s, c],
            ],
        }
    }

    /// Rotation around Y-axis by `angle_rad`.
    #[inline]
    pub fn rot_y(angle_rad: f64) -> Self {
        let (s, c) = angle_rad.sin_cos();
        Self {
            m: [
                [c, 0.0, -s],
                [0.0, 1.0, 0.0],
                [s, 0.0, c],
            ],
        }
    }

    /// Rotation around Z-axis by `angle_rad`.
    #[inline]
    pub fn rot_z(angle_rad: f64) -> Self {
        let (s, c) = angle_rad.sin_cos();
        Self {
            m: [
                [c, s, 0.0],
                [-s, c, 0.0],
                [0.0, 0.0, 1.0],
            ],
        }
    }
}

/// 6-DOF + acceleration Cartesian state vector (`AU`, `AU/day`, `AU/day^2`).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct StateVector {
    pub pos: Vec3,
    pub vel: Vec3,
    pub acc: Vec3,
}

/// Evaluated spherical coordinates and speeds for a celestial body.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ApparentPosition {
    /// Longitude or Right Ascension in degrees `[0, 360)`.
    pub lon_deg: f64,
    /// Latitude or Declination in degrees `[-90, +90]`.
    pub lat_deg: f64,
    /// Geocentric distance in AU.
    pub distance_au: f64,
    /// Speed in longitude / RA in `deg/day` (negative indicates retrograde motion).
    pub lon_speed_deg_per_day: f64,
    /// Speed in latitude / Dec in `deg/day`.
    pub lat_speed_deg_per_day: f64,
    /// Radial distance speed in `AU/day`.
    pub dist_speed_au_per_day: f64,
    /// Ephemeris quality / provenance indicator.
    pub quality: QualityFlag,
}

/// Complete astrological house cusps, primary angles, and their angular speeds (`deg/day`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HouseCusps {
    /// Cusps 1..=12 in degrees `[0, 360)` (index 0 corresponds to House 1).
    pub cusps: [f64; 12],
    /// Cusp angular speeds in `deg/day`.
    pub cusp_speeds: [f64; 12],
    pub asc: f64,
    pub mc: f64,
    pub armc: f64,
    pub vertex: f64,
    pub equasc: f64,
    pub asc_speed: f64,
    pub mc_speed: f64,
    pub armc_speed: f64,
    /// True if circumpolar fallback (e.g. Porphyry at high Arctic latitude) was triggered.
    pub polar_fallback: bool,
}

// ── Angle Helpers ────────────────────────────────────────────────────────────

/// Normalizes an angle in degrees into `[0.0, 360.0)`.
#[inline]
pub fn wrap_deg_360(deg: f64) -> f64 {
    let r = deg % 360.0;
    if r < 0.0 {
        if r + 360.0 == 360.0 { 0.0 } else { r + 360.0 }
    } else {
        r
    }
}

/// Normalizes a signed angular difference in degrees into `[-180.0, +180.0)`.
#[inline]
pub fn wrap_deg_signed_180(deg: f64) -> f64 {
    let r = wrap_deg_360(deg + 180.0) - 180.0;
    if r == 180.0 { -180.0 } else { r }
}

// ── Error Type ───────────────────────────────────────────────────────────────

/// Unified error type across `Malik-Eph`.
#[derive(Debug, Clone, PartialEq)]
pub enum EphError {
    OutOfRange { jd: f64, min_jd: f64, max_jd: f64 },
    UnsupportedBody(Body),
    CorruptArchive(&'static str),
    InvalidGeographicCoordinates { lat_deg: f64, lon_deg: f64 },
    ConvergenceFailure(&'static str),
    InvalidArgument(&'static str),
}

impl fmt::Display for EphError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OutOfRange { jd, min_jd, max_jd } => write!(
                f,
                "Julian Date {jd:.4} outside loaded ephemeris range [{min_jd:.1}, {max_jd:.1}]"
            ),
            Self::UnsupportedBody(b) => write!(f, "Body {b:?} is not present in loaded archive"),
            Self::CorruptArchive(msg) => write!(f, "Invalid or corrupt .meph archive: {msg}"),
            Self::InvalidGeographicCoordinates { lat_deg, lon_deg } => {
                write!(f, "Invalid geographic coordinates ({lat_deg}, {lon_deg})")
            }
            Self::ConvergenceFailure(ctx) => write!(f, "Numerical solver failed to converge: {ctx}"),
            Self::InvalidArgument(msg) => write!(f, "Invalid argument: {msg}"),
        }
    }
}

impl std::error::Error for EphError {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn angle_wrapping_handles_boundaries() {
        assert_eq!(wrap_deg_360(-0.0001).round(), 360.0);
        assert!((wrap_deg_360(360.5) - 0.5).abs() < 1e-12);
        assert!((wrap_deg_signed_180(359.0) - (-1.0)).abs() < 1e-12);
        assert!((wrap_deg_signed_180(-359.0) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn julian_date_two_part_preserves_precision() {
        let jd = JulianDate::new(JD_J2000, 1e-9);
        let next = jd.add_days(0.5);
        assert_eq!(next.high, JD_J2000);
        assert!((next.low - (0.5 + 1e-9)).abs() < 1e-15);
    }

    #[test]
    fn rotation_matrix_is_orthogonal() {
        let r = Mat3::rot_x(23.4392911_f64.to_radians());
        let v = Vec3::new(1.0, 2.0, 3.0);
        let back = r.transpose().mul_vec(r.mul_vec(v));
        assert!((back.x - v.x).abs() < 1e-14);
        assert!((back.y - v.y).abs() < 1e-14);
        assert!((back.z - v.z).abs() < 1e-14);
    }
}
