#![forbid(unsafe_code)]
//! `malik-eph-time`: astronomical calendars (−4000..+4000), time scales
//! (UTC/TAI/TT/TDB/UT1), ΔT and IAU 2000/2006 Earth rotation / sidereal time.
//!
//! All instants are two-part [`JulianDate`]s. Earth-rotation quantities take UT1, while
//! precession-dependent quantities take TT, and the two are never conflated.
//!
//! Sources (public domain / open scientific specifications only):
//! * Calendars: integer Julian Day Number algorithms (Fliegel & Van Flandern 1968; Richards,
//!   *Explanatory Supplement to the Astronomical Almanac*, 3rd ed., ch. 15).
//! * `TAI − UTC`: IERS Bulletin C / USNO `tai-utc.dat`.
//! * `TDB − TT`: Fairhead & Bretagnon (1990), A&A 229, 240.
//! * ΔT: Stephenson, Morrison & Hohenkerk (2016) long-term parabola; NASA/GSFC Espenak & Meeus
//!   polynomials (Morrison & Stephenson 2004); Astronomical Almanac / IERS observed values.
//! * ERA, GMST: IAU 2000 Resolution B1.8, Capitaine, Wallace & Chapront (2003), IERS Conventions.

pub use malik_eph_core::JulianDate;

pub mod calendar;
pub mod delta_t;
pub mod scales;
pub mod sidereal;

pub use calendar::{
    calendar_to_jd, days_in_month, is_leap_year, jd_to_calendar, resolve_calendar, Calendar,
    CalendarDate, CalendarMode,
};
pub use delta_t::{decimal_year, delta_t_for_year, delta_t_seconds, smh2016_parabola};
pub use scales::{
    tai_minus_utc_seconds, tai_to_tt, tai_to_utc, tdb_minus_tt_seconds, tdb_to_tt, tt_to_tai,
    tt_to_tdb, tt_to_ut1, tt_to_utc, ut1_to_tt, utc_to_tai, utc_to_tt, utc_to_ut1,
    TT_MINUS_TAI_SECONDS,
};
pub use sidereal::{
    earth_rotation_angle_rad, equation_of_equinoxes_complementary_rad, equation_of_equinoxes_rad,
    gast_deg, gast_rad, gmst_deg, gmst_rad,
};

/// Kept for compatibility with the workspace bootstrap.
pub fn crate_ready() -> bool {
    true
}
