//! Proleptic Julian / Gregorian calendars <-> two-part Julian Dates.
//!
//! Astronomical year numbering is used throughout: year `0` = 1 BCE, year `-355` = 356 BCE.
//! All day-number arithmetic is performed with exact integer (Euclidean) division, so the
//! conversion is exact for every date in the supported range and the inverse
//! [`jd_to_calendar`] recovers the original date bit-for-bit when the `JulianDate` was produced
//! by [`calendar_to_jd`].

use malik_eph_core::{EphError, JulianDate};

/// Earliest supported astronomical year (generous margin around the −4000 design target).
pub const MIN_YEAR: i32 = -5000;
/// Latest supported astronomical year (generous margin around the +4000 design target).
pub const MAX_YEAR: i32 = 5000;

/// Julian Day Number of 1582-10-15 (first day of the Gregorian calendar, Inter gravissimas).
pub const GREGORIAN_REFORM_JDN: i64 = 2_299_161;

/// Calendar selection policy when converting between civil dates and Julian Dates.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum CalendarMode {
    /// Proleptic Gregorian calendar for every date.
    Gregorian,
    /// Proleptic Julian calendar for every date.
    Julian,
    /// Julian before 1582-10-15, Gregorian from 1582-10-15 onwards (dates 1582-10-05..=14 do not exist).
    #[default]
    Auto,
}

/// A concrete (resolved) calendar.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Calendar {
    Gregorian,
    Julian,
}

/// Civil calendar date with a fractional day (`0.0` = midnight, `0.5` = noon).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CalendarDate {
    /// Astronomical year (`0` = 1 BCE).
    pub year: i32,
    /// Month `1..=12`.
    pub month: u32,
    /// Day of month `1..=31`.
    pub day: u32,
    /// Fraction of the day elapsed since midnight, in `[0, 1)`.
    pub day_fraction: f64,
}

impl CalendarDate {
    #[inline]
    pub const fn new(year: i32, month: u32, day: u32, day_fraction: f64) -> Self {
        Self {
            year,
            month,
            day,
            day_fraction,
        }
    }

    /// Builds a date from hours, minutes and (fractional) seconds.
    pub fn from_hms(
        year: i32,
        month: u32,
        day: u32,
        hour: u32,
        minute: u32,
        second: f64,
    ) -> Result<Self, EphError> {
        if hour > 23 || minute > 59 || !(0.0..60.0).contains(&second) {
            return Err(EphError::InvalidArgument("time of day out of range"));
        }
        let secs = f64::from(hour) * 3600.0 + f64::from(minute) * 60.0 + second;
        Ok(Self::new(year, month, day, secs / 86_400.0))
    }

    /// Splits the day fraction into `(hour, minute, second)`.
    pub fn hms(&self) -> (u32, u32, f64) {
        let total = (self.day_fraction * 86_400.0).clamp(0.0, 86_400.0 - 1e-9);
        let hour = (total / 3600.0).floor();
        let rem = total - hour * 3600.0;
        let minute = (rem / 60.0).floor();
        let second = rem - minute * 60.0;
        (hour as u32, minute as u32, second)
    }

    /// Converts this date to a two-part Julian Date.
    #[inline]
    pub fn to_jd(&self, mode: CalendarMode) -> Result<JulianDate, EphError> {
        calendar_to_jd(self.year, self.month, self.day, self.day_fraction, mode)
    }
}

/// Leap-year rule of the given calendar (astronomical year numbering).
#[inline]
pub fn is_leap_year(year: i32, calendar: Calendar) -> bool {
    match calendar {
        Calendar::Julian => year.rem_euclid(4) == 0,
        Calendar::Gregorian => {
            (year.rem_euclid(4) == 0 && year.rem_euclid(100) != 0) || year.rem_euclid(400) == 0
        }
    }
}

/// Number of days in `month` of `year`, or `0` for an invalid month.
pub fn days_in_month(year: i32, month: u32, calendar: Calendar) -> u32 {
    match month {
        1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
        4 | 6 | 9 | 11 => 30,
        2 if is_leap_year(year, calendar) => 29,
        2 => 28,
        _ => 0,
    }
}

/// Resolves which calendar a civil date belongs to under `mode`.
///
/// In [`CalendarMode::Auto`] the ten dropped days 1582-10-05..=1582-10-14 are rejected.
pub fn resolve_calendar(
    year: i32,
    month: u32,
    day: u32,
    mode: CalendarMode,
) -> Result<Calendar, EphError> {
    match mode {
        CalendarMode::Gregorian => Ok(Calendar::Gregorian),
        CalendarMode::Julian => Ok(Calendar::Julian),
        CalendarMode::Auto => {
            let key = (year, month, day);
            if key >= (1582, 10, 15) {
                Ok(Calendar::Gregorian)
            } else if key <= (1582, 10, 4) {
                Ok(Calendar::Julian)
            } else {
                Err(EphError::InvalidArgument(
                    "date 1582-10-05..=1582-10-14 does not exist in the Julian/Gregorian (Auto) calendar",
                ))
            }
        }
    }
}

/// Integer Julian Day Number (day beginning at noon) of a civil date.
pub(crate) fn jdn_from_civil(year: i64, month: i64, day: i64, calendar: Calendar) -> i64 {
    let a = (14 - month).div_euclid(12);
    let y = year + 4800 - a;
    let m = month + 12 * a - 3;
    let base = day + (153 * m + 2).div_euclid(5) + 365 * y + y.div_euclid(4);
    match calendar {
        Calendar::Gregorian => base - y.div_euclid(100) + y.div_euclid(400) - 32_045,
        Calendar::Julian => base - 32_083,
    }
}

/// Inverse of [`jdn_from_civil`].
pub(crate) fn civil_from_jdn(jdn: i64, calendar: Calendar) -> (i64, i64, i64) {
    let (b, c) = match calendar {
        Calendar::Gregorian => {
            let a = jdn + 32_044;
            let b = (4 * a + 3).div_euclid(146_097);
            (b, a - (146_097 * b).div_euclid(4))
        }
        Calendar::Julian => (0, jdn + 32_082),
    };
    let d = (4 * c + 3).div_euclid(1461);
    let e = c - (1461 * d).div_euclid(4);
    let m = (5 * e + 2).div_euclid(153);
    let day = e - (153 * m + 2).div_euclid(5) + 1;
    let month = m + 3 - 12 * m.div_euclid(10);
    let year = 100 * b + d - 4800 + m.div_euclid(10);
    (year, month, day)
}

/// Converts a civil date to a two-part Julian Date.
///
/// The result is `high = JDN − 0.5` (the JD of the preceding midnight, exactly representable)
/// and `low = day_fraction`, which keeps full sub-microsecond resolution of the time of day.
pub fn calendar_to_jd(
    year: i32,
    month: u32,
    day: u32,
    day_fraction: f64,
    mode: CalendarMode,
) -> Result<JulianDate, EphError> {
    if !(MIN_YEAR..=MAX_YEAR).contains(&year) {
        return Err(EphError::InvalidArgument(
            "year outside supported range -5000..=5000",
        ));
    }
    if !(1..=12).contains(&month) {
        return Err(EphError::InvalidArgument("month must be in 1..=12"));
    }
    if !day_fraction.is_finite() || !(0.0..1.0).contains(&day_fraction) {
        return Err(EphError::InvalidArgument("day_fraction must be in [0, 1)"));
    }
    let calendar = resolve_calendar(year, month, day, mode)?;
    if day == 0 || day > days_in_month(year, month, calendar) {
        return Err(EphError::InvalidArgument("day out of range for month"));
    }
    let jdn = jdn_from_civil(i64::from(year), i64::from(month), i64::from(day), calendar);
    Ok(JulianDate::new(jdn as f64 - 0.5, day_fraction))
}

/// Converts a two-part Julian Date back to a civil date (exact inverse of [`calendar_to_jd`]).
pub fn jd_to_calendar(jd: JulianDate, mode: CalendarMode) -> Result<CalendarDate, EphError> {
    if !jd.high.is_finite() || !jd.low.is_finite() {
        return Err(EphError::InvalidArgument("non-finite Julian Date"));
    }
    // Shift to midnight-based days: t = JD + 0.5, split into integer day and fraction.
    let t = jd.high + 0.5;
    let t_floor = t.floor();
    let mut frac = (t - t_floor) + jd.low;
    let mut carry = frac.floor();
    frac -= carry;
    if frac >= 1.0 {
        // Rounding of a value infinitesimally below an integer.
        frac = 0.0;
        carry += 1.0;
    }
    let day_number = t_floor + carry;
    if day_number.abs() > 1.0e9 {
        return Err(EphError::InvalidArgument(
            "Julian Date outside supported calendar range",
        ));
    }
    let jdn = day_number as i64;
    let calendar = match mode {
        CalendarMode::Gregorian => Calendar::Gregorian,
        CalendarMode::Julian => Calendar::Julian,
        CalendarMode::Auto if jdn >= GREGORIAN_REFORM_JDN => Calendar::Gregorian,
        CalendarMode::Auto => Calendar::Julian,
    };
    let (y, m, d) = civil_from_jdn(jdn, calendar);
    let year = i32::try_from(y)
        .map_err(|_| EphError::InvalidArgument("Julian Date outside supported calendar range"))?;
    Ok(CalendarDate::new(year, m as u32, d as u32, frac))
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    fn jd(y: i32, m: u32, d: u32, f: f64, mode: CalendarMode) -> f64 {
        calendar_to_jd(y, m, d, f, mode).unwrap().as_f64()
    }

    #[test]
    fn j2000_epoch() {
        assert_eq!(jd(2000, 1, 1, 0.5, CalendarMode::Auto), 2_451_545.0);
        let c = jd_to_calendar(JulianDate::new(2_451_545.0, 0.0), CalendarMode::Auto).unwrap();
        assert_eq!((c.year, c.month, c.day), (2000, 1, 1));
        assert!((c.day_fraction - 0.5).abs() < 1e-15);
    }

    #[test]
    fn julian_day_zero_and_minus_4000() {
        assert_eq!(jd(-4712, 1, 1, 0.5, CalendarMode::Auto), 0.0);
        assert_eq!(jd(-4000, 1, 1, 0.0, CalendarMode::Auto), 260_057.5);
        // -4000 is a Gregorian leap year (divisible by 400).
        assert!(calendar_to_jd(-4000, 2, 29, 0.0, CalendarMode::Gregorian).is_ok());
        assert!(calendar_to_jd(-4000, 1, 1, 0.0, CalendarMode::Gregorian).is_ok());
    }

    #[test]
    fn gregorian_reform_1582() {
        let last_julian = jd(1582, 10, 4, 0.0, CalendarMode::Auto);
        let first_greg = jd(1582, 10, 15, 0.0, CalendarMode::Auto);
        assert_eq!(first_greg - last_julian, 1.0);
        assert_eq!(first_greg, 2_299_160.5);
        assert!(calendar_to_jd(1582, 10, 10, 0.0, CalendarMode::Auto).is_err());
        assert!(calendar_to_jd(1582, 10, 10, 0.0, CalendarMode::Julian).is_ok());
        assert!(calendar_to_jd(1582, 10, 10, 0.0, CalendarMode::Gregorian).is_ok());
        let c = jd_to_calendar(JulianDate::new(2_299_160.5, 0.0), CalendarMode::Auto).unwrap();
        assert_eq!((c.year, c.month, c.day), (1582, 10, 15));
        let c = jd_to_calendar(JulianDate::new(2_299_159.5, 0.0), CalendarMode::Auto).unwrap();
        assert_eq!((c.year, c.month, c.day), (1582, 10, 4));
        // Same instant (Gregorian 1582-10-15) is 1582-10-05 in the proleptic Julian calendar.
        let c = jd_to_calendar(JulianDate::new(2_299_160.5, 0.0), CalendarMode::Julian).unwrap();
        assert_eq!((c.year, c.month, c.day), (1582, 10, 5));
    }

    #[test]
    fn known_historical_dates() {
        // 356 BCE July 20 (Julian), traditional birth of Alexander: astronomical year -355.
        assert_eq!(jd(-355, 7, 20, 0.0, CalendarMode::Auto), 1_591_594.5);
        let c = jd_to_calendar(JulianDate::new(1_591_594.5, 0.0), CalendarMode::Auto).unwrap();
        assert_eq!((c.year, c.month, c.day), (-355, 7, 20));
        // 1976-10-11 20:32 Madrid (CET, UTC+1) = 19:32 UTC.
        let d = CalendarDate::from_hms(1976, 10, 11, 19, 32, 0.0).unwrap();
        let j = d.to_jd(CalendarMode::Auto).unwrap();
        assert!((j.as_f64() - 2_443_063.313_888_889).abs() < 1e-8);
        assert_eq!(jd(2026, 12, 29, 0.0, CalendarMode::Auto), 2_461_403.5);
        assert_eq!(jd(3015, 1, 1, 0.0, CalendarMode::Auto), 2_822_265.5);
        // 1 BCE (year 0) is a leap year in both calendars.
        assert!(calendar_to_jd(0, 2, 29, 0.0, CalendarMode::Julian).is_ok());
        assert!(calendar_to_jd(0, 2, 29, 0.0, CalendarMode::Gregorian).is_ok());
        assert!(calendar_to_jd(1900, 2, 29, 0.0, CalendarMode::Gregorian).is_err());
        assert!(calendar_to_jd(1900, 2, 29, 0.0, CalendarMode::Julian).is_ok());
    }

    #[test]
    fn invalid_inputs_rejected() {
        assert!(calendar_to_jd(2000, 13, 1, 0.0, CalendarMode::Auto).is_err());
        assert!(calendar_to_jd(2000, 4, 31, 0.0, CalendarMode::Auto).is_err());
        assert!(calendar_to_jd(2000, 4, 0, 0.0, CalendarMode::Auto).is_err());
        assert!(calendar_to_jd(2000, 4, 1, 1.0, CalendarMode::Auto).is_err());
        assert!(calendar_to_jd(2000, 4, 1, f64::NAN, CalendarMode::Auto).is_err());
        assert!(jd_to_calendar(JulianDate::new(f64::NAN, 0.0), CalendarMode::Auto).is_err());
    }

    #[test]
    fn hms_round_trip() {
        let d = CalendarDate::from_hms(2026, 12, 29, 23, 59, 59.5).unwrap();
        let (h, m, s) = d.hms();
        assert_eq!((h, m), (23, 59));
        assert!((s - 59.5).abs() < 1e-6);
    }

    #[test]
    fn arbitrary_two_part_split_is_handled() {
        // 2000-01-01 18:00 expressed with a different (high, low) split.
        let c = jd_to_calendar(JulianDate::new(2_451_545.0, 0.25), CalendarMode::Auto).unwrap();
        assert_eq!((c.year, c.month, c.day), (2000, 1, 1));
        assert!((c.day_fraction - 0.75).abs() < 1e-15);
        let c = jd_to_calendar(JulianDate::new(2_451_546.0, -0.75), CalendarMode::Auto).unwrap();
        assert_eq!((c.year, c.month, c.day), (2000, 1, 1));
        assert!((c.day_fraction - 0.75).abs() < 1e-15);
    }

    fn mode_strategy() -> impl Strategy<Value = CalendarMode> {
        prop_oneof![
            Just(CalendarMode::Gregorian),
            Just(CalendarMode::Julian),
            Just(CalendarMode::Auto)
        ]
    }

    proptest! {
        #[test]
        fn calendar_jd_round_trip(
            year in -4000i32..=4000,
            month in 1u32..=12,
            day in 1u32..=31,
            frac in 0.0f64..1.0,
            mode in mode_strategy(),
        ) {
            let cal = match resolve_calendar(year, month, day, mode) {
                Ok(c) => c,
                Err(_) => return Ok(()),
            };
            prop_assume!(day <= days_in_month(year, month, cal));
            let j = calendar_to_jd(year, month, day, frac, mode).unwrap();
            let back = jd_to_calendar(j, mode).unwrap();
            prop_assert_eq!((back.year, back.month, back.day), (year, month, day));
            prop_assert!((back.day_fraction - frac).abs() < 1e-12);
        }

        #[test]
        fn jd_calendar_round_trip(jdn in 260_000i64..=3_182_000, frac in 0.0f64..1.0, mode in mode_strategy()) {
            let j = JulianDate::new(jdn as f64 - 0.5, frac);
            let c = jd_to_calendar(j, mode).unwrap();
            let back = c.to_jd(mode).unwrap();
            prop_assert_eq!(back.high, j.high);
            prop_assert!((back.low - j.low).abs() < 1e-12);
        }

        #[test]
        fn consecutive_days_are_consecutive(jdn in 260_000i64..=3_182_000) {
            for cal in [Calendar::Julian, Calendar::Gregorian] {
                let (y, m, d) = civil_from_jdn(jdn, cal);
                prop_assert_eq!(jdn_from_civil(y, m, d, cal), jdn);
                let (y2, m2, d2) = civil_from_jdn(jdn + 1, cal);
                prop_assert!((y2, m2, d2) > (y, m, d));
            }
        }
    }
}
