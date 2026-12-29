#![forbid(unsafe_code)]
//! `malik-eph-astrometry`: relativistic ICRS -> apparent geocentric reduction for `Malik-Eph`.
//!
//! - [`frames`]: IAU 2006 frame bias, P03 precession, mean obliquity, `N · P · B` and the
//!   true ecliptic of date.
//! - [`nutation`]: IAU 2000B nutation (77 luni-solar terms + planetary offset).
//! - [`apparent`]: NOVAS-style apparent place (barycentric Earth, light-time, solar
//!   deflection, Lorentz aberration) with finite-difference speeds.
//! - [`lunar`]: mean / true lunar node and mean / osculating lunar apogee (Lilith).
//!
//! Time arguments: every `jd_tt` is Terrestrial Time; ephemeris lookups are made in TDB
//! (via `malik_eph_time::tt_to_tdb`).

pub mod apparent;
pub mod frames;
pub mod ltp;
pub mod lunar;
pub mod nutation;

pub use apparent::{
    apparent_position, body_barycentric, earth_barycentric, geocentric_place,
    relativistic_aberration, solar_light_deflection, to_spherical, vector_in_frame,
    EphemerisSource, GeocentricPlace, LIGHT_TIME_ITERATIONS, SPEED_STEP_DAYS,
};
pub use frames::{
    frame_bias_matrix, fukushima_williams_angles, fw_matrix, icrs_to_true_ecliptic_matrix,
    icrs_to_true_equator_matrix, mean_obliquity_rad, precession_angles_p03, precession_matrix,
    FrameOfDate, ARCSEC_TO_RAD,
};
pub use lunar::{
    eccentricity_vector, mean_apogee_longitude_deg, mean_lilith_with_rate, mean_node_with_rate, mean_node_longitude_deg, osculating_apogee,
    osculating_node, GM_EARTH_MOON_AU3_PER_DAY2,
};
pub use nutation::{nutation_iau2000b, nutation_iau2000b_or_extended, nutation_matrix};

pub fn crate_ready() -> bool {
    true
}
