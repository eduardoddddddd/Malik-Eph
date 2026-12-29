//! Time-scale conversions: UTC ↔ TAI ↔ TT ↔ TDB, and UT1 ↔ TT via ΔT.
//!
//! * `TAI − UTC`: USNO/IERS table — rate-based "rubber second" offsets 1961–1971 and integer
//!   leap seconds from 1972-01-01 (last: 2017-01-01, 37 s; none announced through 2026).
//!   Offsets change at 0h UTC of the listed dates; the 86 401-second leap day itself is not
//!   modelled (the step is applied at the following midnight).
//! * `TT = TAI + 32.184 s` (exact, IAU 1991).
//! * `TDB − TT`: geocentric periodic series of Fairhead & Bretagnon (1990), truncated to the
//!   terms above ~0.05 µs (truncation error ≲ 1 µs over ±several millennia of J2000).
//! * Before 1961-01-01 UTC is undefined; it is taken as UT1 and `TT = UT1 + ΔT`.

use malik_eph_core::{EphError, JulianDate, SECONDS_PER_DAY};

use crate::delta_t::delta_t_seconds;

/// `TT − TAI` in seconds (exact by definition).
pub const TT_MINUS_TAI_SECONDS: f64 = 32.184;

/// MJD zero point.
const MJD_ZERO: f64 = 2_400_000.5;

/// JD (0h UTC) from which UTC is defined (1961-01-01).
pub const UTC_START_JD: f64 = 2_437_300.5;

/// Pre-1972 drift segments: `(start JD, base s, reference MJD, rate s/day)`,
/// `TAI − UTC = base + (MJD − ref) · rate`.
const DRIFT: [(f64, f64, f64, f64); 13] = [
    (2_437_300.5, 1.422_818_0, 37_300.0, 0.001_296), // 1961-01-01
    (2_437_512.5, 1.372_818_0, 37_300.0, 0.001_296), // 1961-08-01
    (2_437_665.5, 1.845_858_0, 37_665.0, 0.001_123_2), // 1962-01-01
    (2_438_334.5, 1.945_858_0, 37_665.0, 0.001_123_2), // 1963-11-01
    (2_438_395.5, 3.240_130_0, 38_761.0, 0.001_296), // 1964-01-01
    (2_438_486.5, 3.340_130_0, 38_761.0, 0.001_296), // 1964-04-01
    (2_438_639.5, 3.440_130_0, 38_761.0, 0.001_296), // 1964-09-01
    (2_438_761.5, 3.540_130_0, 38_761.0, 0.001_296), // 1965-01-01
    (2_438_820.5, 3.640_130_0, 38_761.0, 0.001_296), // 1965-03-01
    (2_438_942.5, 3.740_130_0, 38_761.0, 0.001_296), // 1965-07-01
    (2_439_004.5, 3.840_130_0, 38_761.0, 0.001_296), // 1965-09-01
    (2_439_126.5, 4.313_170_0, 39_126.0, 0.002_592), // 1966-01-01
    (2_439_887.5, 4.213_170_0, 39_126.0, 0.002_592), // 1968-02-01
];

/// Integer leap-second era: `(start JD at 0h UTC, TAI − UTC seconds)`.
const LEAP_SECONDS: [(f64, f64); 28] = [
    (2_441_317.5, 10.0), // 1972-01-01
    (2_441_499.5, 11.0), // 1972-07-01
    (2_441_683.5, 12.0), // 1973-01-01
    (2_442_048.5, 13.0), // 1974-01-01
    (2_442_413.5, 14.0), // 1975-01-01
    (2_442_778.5, 15.0), // 1976-01-01
    (2_443_144.5, 16.0), // 1977-01-01
    (2_443_509.5, 17.0), // 1978-01-01
    (2_443_874.5, 18.0), // 1979-01-01
    (2_444_239.5, 19.0), // 1980-01-01
    (2_444_786.5, 20.0), // 1981-07-01
    (2_445_151.5, 21.0), // 1982-07-01
    (2_445_516.5, 22.0), // 1983-07-01
    (2_446_247.5, 23.0), // 1985-07-01
    (2_447_161.5, 24.0), // 1988-01-01
    (2_447_892.5, 25.0), // 1990-01-01
    (2_448_257.5, 26.0), // 1991-01-01
    (2_448_804.5, 27.0), // 1992-07-01
    (2_449_169.5, 28.0), // 1993-07-01
    (2_449_534.5, 29.0), // 1994-07-01
    (2_450_083.5, 30.0), // 1996-01-01
    (2_450_630.5, 31.0), // 1997-07-01
    (2_451_179.5, 32.0), // 1999-01-01
    (2_453_736.5, 33.0), // 2006-01-01
    (2_454_832.5, 34.0), // 2009-01-01
    (2_456_109.5, 35.0), // 2012-07-01
    (2_457_204.5, 36.0), // 2015-07-01
    (2_457_754.5, 37.0), // 2017-01-01
];

#[inline]
fn add_seconds(jd: JulianDate, seconds: f64) -> JulianDate {
    jd.add_days(seconds / SECONDS_PER_DAY)
}

/// Seconds from `b` to `a` (`a − b`), computed part-wise to avoid cancellation.
#[inline]
fn diff_seconds(a: JulianDate, b: JulianDate) -> f64 {
    ((a.high - b.high) + (a.low - b.low)) * SECONDS_PER_DAY
}

/// `TAI − UTC` in seconds at the given UTC instant, or `None` before 1961-01-01 (UTC undefined).
pub fn tai_minus_utc_seconds(jd_utc: JulianDate) -> Option<f64> {
    if !(jd_utc.high.is_finite() && jd_utc.low.is_finite()) {
        return None;
    }
    // Compare against epochs part-wise: collapsing to a single f64 (ulp ≈ 40 µs at JD 2.4e6)
    // could round an instant just before midnight onto the epoch itself.
    let at_or_after = |epoch: f64| (jd_utc.high - epoch) + jd_utc.low >= 0.0;
    if !at_or_after(UTC_START_JD) {
        return None;
    }
    if let Some(&(_, s)) = LEAP_SECONDS
        .iter()
        .rev()
        .find(|&&(start, _)| at_or_after(start))
    {
        return Some(s);
    }
    let &(_, base, mjd_ref, rate) = DRIFT
        .iter()
        .rev()
        .find(|&&(start, ..)| at_or_after(start))?;
    let mjd = (jd_utc.high - MJD_ZERO) + jd_utc.low;
    Some(base + (mjd - mjd_ref) * rate)
}

/// UTC → TAI (errors before 1961-01-01).
pub fn utc_to_tai(jd_utc: JulianDate) -> Result<JulianDate, EphError> {
    let dat = tai_minus_utc_seconds(jd_utc).ok_or(EphError::InvalidArgument(
        "UTC is undefined before 1961-01-01; use UT1 + Delta-T",
    ))?;
    Ok(add_seconds(jd_utc, dat))
}

/// TAI → UTC (iterative inverse of [`utc_to_tai`]).
pub fn tai_to_utc(jd_tai: JulianDate) -> Result<JulianDate, EphError> {
    let mut utc = jd_tai;
    for _ in 0..4 {
        let dat = tai_minus_utc_seconds(utc).ok_or(EphError::InvalidArgument(
            "UTC is undefined before 1961-01-01; use UT1 + Delta-T",
        ))?;
        utc = add_seconds(jd_tai, -dat);
    }
    Ok(utc)
}

/// TAI → TT.
#[inline]
pub fn tai_to_tt(jd_tai: JulianDate) -> JulianDate {
    add_seconds(jd_tai, TT_MINUS_TAI_SECONDS)
}

/// TT → TAI.
#[inline]
pub fn tt_to_tai(jd_tt: JulianDate) -> JulianDate {
    add_seconds(jd_tt, -TT_MINUS_TAI_SECONDS)
}

/// UTC → TT. Before 1961 UTC is treated as UT1 and `TT = UT1 + ΔT`.
pub fn utc_to_tt(jd_utc: JulianDate) -> JulianDate {
    match utc_to_tai(jd_utc) {
        Ok(tai) => tai_to_tt(tai),
        Err(_) => ut1_to_tt(jd_utc),
    }
}

/// TT → UTC (iterative inverse of [`utc_to_tt`]).
pub fn tt_to_utc(jd_tt: JulianDate) -> JulianDate {
    let mut utc = jd_tt;
    for _ in 0..6 {
        let offset = diff_seconds(utc_to_tt(utc), utc);
        utc = add_seconds(jd_tt, -offset);
    }
    utc
}

/// UT1 → TT using [`delta_t_seconds`].
#[inline]
pub fn ut1_to_tt(jd_ut1: JulianDate) -> JulianDate {
    add_seconds(jd_ut1, delta_t_seconds(jd_ut1))
}

/// TT → UT1 (iterative inverse of [`ut1_to_tt`]).
pub fn tt_to_ut1(jd_tt: JulianDate) -> JulianDate {
    let mut ut1 = jd_tt;
    for _ in 0..4 {
        ut1 = add_seconds(jd_tt, -delta_t_seconds(ut1));
    }
    ut1
}

/// UTC → UT1 given the IERS `DUT1 = UT1 − UTC` value in seconds.
#[inline]
pub fn utc_to_ut1(jd_utc: JulianDate, dut1_seconds: f64) -> JulianDate {
    add_seconds(jd_utc, dut1_seconds)
}

/// Fairhead & Bretagnon (1990) terms: `(amplitude s, frequency rad/Julian millennium, phase rad)`.
const FB_T0: [(f64, f64, f64); 40] = [
    (1_656.674_564e-6, 6_283.075_849_991, 6.240_054_195),
    (22.417_471e-6, 5_753.384_884_897, 4.296_977_442),
    (13.839_792e-6, 12_566.151_699_983, 6.196_904_410),
    (4.770_086e-6, 529.690_965_095, 0.444_401_603),
    (4.676_740e-6, 6_069.776_754_553, 4.021_195_093),
    (2.256_707e-6, 213.299_095_438, 5.543_113_262),
    (1.694_205e-6, -3.523_118_349, 5.025_132_748),
    (1.554_905e-6, 77_713.771_467_920, 5.198_467_090),
    (1.276_839e-6, 7_860.419_392_439, 5.988_822_341),
    (1.193_379e-6, 5_223.693_919_802, 3.649_823_730),
    (1.115_322e-6, 3_930.209_696_220, 1.422_745_069),
    (0.794_185e-6, 11_506.769_769_794, 2.322_313_077),
    (0.447_061e-6, 26.298_319_800, 3.615_796_498),
    (0.435_206e-6, -398.149_003_408, 4.349_338_347),
    (0.600_309e-6, 1_577.343_542_448, 2.678_271_909),
    (0.496_817e-6, 6_208.294_251_424, 5.696_701_824),
    (0.486_306e-6, 5_884.926_846_583, 0.520_007_179),
    (0.432_392e-6, 74.781_598_567, 2.435_898_309),
    (0.468_597e-6, 6_244.942_814_354, 5.866_398_759),
    (0.375_510e-6, 5_507.553_238_667, 4.103_476_804),
    (0.243_085e-6, -775.522_611_324, 3.651_837_925),
    (0.173_435e-6, 18_849.227_549_974, 6.153_743_485),
    (0.230_685e-6, 5_856.477_659_115, 4.773_852_582),
    (0.203_747e-6, 12_036.460_734_888, 4.333_987_818),
    (0.143_935e-6, -796.298_006_816, 5.957_517_795),
    (0.159_080e-6, 10_977.078_804_699, 1.890_075_226),
    (0.119_979e-6, 38.133_035_638, 4.551_585_768),
    (0.118_971e-6, 5_486.777_843_175, 1.914_547_226),
    (0.116_120e-6, 1_059.381_930_189, 0.873_504_123),
    (0.137_927e-6, 11_790.629_088_659, 1.135_934_669),
    (0.098_358e-6, 2_544.314_419_883, 0.092_793_886),
    (0.101_868e-6, -5_573.142_801_634, 5.984_503_847),
    (0.080_164e-6, 206.185_548_437, 2.095_377_709),
    (0.079_645e-6, 4_694.002_954_708, 2.949_233_637),
    (0.062_617e-6, 20.775_395_492, 2.654_394_814),
    (0.075_019e-6, 2_942.463_423_292, 4.980_931_759),
    (0.064_397e-6, 5_746.271_337_896, 1.280_308_748),
    (0.063_814e-6, 5_760.498_431_898, 4.167_901_731),
    (0.048_042e-6, 2_146.165_416_475, 1.495_846_011),
    (0.048_373e-6, 155.420_399_434, 2.251_573_730),
];

const FB_T1: [(f64, f64, f64); 6] = [
    (102.156_724e-6, 6_283.075_849_991, 4.249_032_005),
    (1.706_807e-6, 12_566.151_699_983, 4.205_904_248),
    (0.269_668e-6, 213.299_095_438, 3.400_290_479),
    (0.265_919e-6, 529.690_965_095, 5.836_047_367),
    (0.210_568e-6, -3.523_118_349, 6.262_738_348),
    (0.077_996e-6, 5_223.693_919_802, 4.670_344_204),
];

const FB_T2: [(f64, f64, f64); 3] = [
    (4.322_990e-6, 6_283.075_849_991, 2.642_893_748),
    (0.406_495e-6, 0.0, 4.712_388_980),
    (0.122_605e-6, 12_566.151_699_983, 2.438_140_634),
];

const FB_T3: [(f64, f64, f64); 1] = [(0.143_388e-6, 6_283.075_849_991, 1.131_453_581)];

#[inline]
fn fb_sum(terms: &[(f64, f64, f64)], t: f64) -> f64 {
    terms.iter().map(|&(a, f, p)| a * (f * t + p).sin()).sum()
}

/// Geocentric `TDB − TT` in seconds (Fairhead & Bretagnon 1990 periodic series).
///
/// The argument may be TT or TDB: the series varies by < 1e-12 s across their ~1.7 ms difference.
pub fn tdb_minus_tt_seconds(jd_tt: JulianDate) -> f64 {
    let t = jd_tt.julian_centuries_j2000() / 10.0; // Julian millennia
    fb_sum(&FB_T0, t) + t * (fb_sum(&FB_T1, t) + t * (fb_sum(&FB_T2, t) + t * fb_sum(&FB_T3, t)))
}

/// TT → TDB.
#[inline]
pub fn tt_to_tdb(jd_tt: JulianDate) -> JulianDate {
    add_seconds(jd_tt, tdb_minus_tt_seconds(jd_tt))
}

/// TDB → TT.
#[inline]
pub fn tdb_to_tt(jd_tdb: JulianDate) -> JulianDate {
    let tt = add_seconds(jd_tdb, -tdb_minus_tt_seconds(jd_tdb));
    add_seconds(jd_tdb, -tdb_minus_tt_seconds(tt))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calendar::{calendar_to_jd, CalendarMode};

    fn jd(y: i32, m: u32, d: u32, f: f64) -> JulianDate {
        calendar_to_jd(y, m, d, f, CalendarMode::Gregorian).unwrap()
    }

    #[test]
    fn leap_second_table_dates_match_calendar() {
        let dates = [
            (1972, 1),
            (1972, 7),
            (1973, 1),
            (1974, 1),
            (1975, 1),
            (1976, 1),
            (1977, 1),
            (1978, 1),
            (1979, 1),
            (1980, 1),
            (1981, 7),
            (1982, 7),
            (1983, 7),
            (1985, 7),
            (1988, 1),
            (1990, 1),
            (1991, 1),
            (1992, 7),
            (1993, 7),
            (1994, 7),
            (1996, 1),
            (1997, 7),
            (1999, 1),
            (2006, 1),
            (2009, 1),
            (2012, 7),
            (2015, 7),
            (2017, 1),
        ];
        for (i, &(y, m)) in dates.iter().enumerate() {
            assert_eq!(jd(y, m, 1, 0.0).as_f64(), LEAP_SECONDS[i].0, "{y}-{m}");
            assert_eq!(LEAP_SECONDS[i].1, 10.0 + i as f64);
        }
        let drift = [
            (1961, 1),
            (1961, 8),
            (1962, 1),
            (1963, 11),
            (1964, 1),
            (1964, 4),
            (1964, 9),
            (1965, 1),
            (1965, 3),
            (1965, 7),
            (1965, 9),
            (1966, 1),
            (1968, 2),
        ];
        for (i, &(y, m)) in drift.iter().enumerate() {
            assert_eq!(jd(y, m, 1, 0.0).as_f64(), DRIFT[i].0, "{y}-{m}");
        }
    }

    #[test]
    fn tai_minus_utc_values() {
        assert_eq!(tai_minus_utc_seconds(jd(1960, 6, 1, 0.0)), None);
        let v = tai_minus_utc_seconds(jd(1971, 12, 31, 0.999)).unwrap();
        assert!((v - 9.89).abs() < 0.01, "{v}");
        assert_eq!(tai_minus_utc_seconds(jd(1972, 1, 1, 0.0)), Some(10.0));
        assert_eq!(tai_minus_utc_seconds(jd(1976, 10, 11, 0.8)), Some(15.0));
        assert_eq!(tai_minus_utc_seconds(jd(2016, 12, 31, 0.99)), Some(36.0));
        assert_eq!(tai_minus_utc_seconds(jd(2017, 1, 1, 0.0)), Some(37.0));
        assert_eq!(tai_minus_utc_seconds(jd(2026, 12, 29, 0.0)), Some(37.0));
    }

    #[test]
    fn leap_second_epoch_compared_part_wise() {
        // 2016-12-31 23:59:59.999990 UTC: 10 µs before the 2017-01-01 step (below the f64 ulp
        // of a collapsed JD, ≈ 40 µs) must still give 36 s.
        let epoch = 2_457_754.5;
        let just_before = JulianDate::new(2_457_754.0, 0.5 - 10e-6 / SECONDS_PER_DAY);
        assert_eq!(
            just_before.as_f64(),
            epoch,
            "collapsed JD rounds onto the epoch"
        );
        assert_eq!(tai_minus_utc_seconds(just_before), Some(36.0));
        let alt = JulianDate::new(epoch, -10e-6 / SECONDS_PER_DAY);
        assert_eq!(tai_minus_utc_seconds(alt), Some(36.0));
        assert_eq!(
            tai_minus_utc_seconds(JulianDate::new(epoch, 0.0)),
            Some(37.0)
        );
        assert_eq!(
            tai_minus_utc_seconds(JulianDate::new(2_457_754.0, 0.5)),
            Some(37.0)
        );
        // Same for the UTC origin.
        assert_eq!(
            tai_minus_utc_seconds(JulianDate::new(UTC_START_JD, -1e-6 / SECONDS_PER_DAY)),
            None
        );
    }

    #[test]
    fn utc_tt_round_trip_and_offsets() {
        let utc = jd(2026, 12, 29, 0.5);
        let tt = utc_to_tt(utc);
        assert!((diff_seconds(tt, utc) - 69.184).abs() < 1e-6);
        let back = tt_to_utc(tt);
        assert!(diff_seconds(back, utc).abs() < 1e-6);

        let utc = jd(1965, 5, 5, 0.3);
        let back = tai_to_utc(utc_to_tai(utc).unwrap()).unwrap();
        assert!(diff_seconds(back, utc).abs() < 1e-6);

        // Pre-1961: falls back to Delta-T.
        let utc = jd(1900, 1, 1, 0.0);
        let tt = utc_to_tt(utc);
        assert!((diff_seconds(tt, utc) - delta_t_seconds(utc)).abs() < 1e-6);
        assert!(diff_seconds(tt_to_utc(tt), utc).abs() < 1e-6);
    }

    #[test]
    fn ut1_tt_round_trip_ancient() {
        let ut1 = calendar_to_jd(-355, 7, 20, 0.25, CalendarMode::Auto).unwrap();
        let tt = ut1_to_tt(ut1);
        assert!(diff_seconds(tt, ut1) > 14_000.0);
        assert!(diff_seconds(tt_to_ut1(tt), ut1).abs() < 1e-6);
    }

    #[test]
    fn tdb_minus_tt_matches_kaplan_short_series() {
        // USNO Circular 179 eq. 2.6 (accuracy ~10 µs) as an independent cross-check.
        for k in -40..=40 {
            let t_tt = JulianDate::new(2_451_545.0 + f64::from(k) * 913.0, 0.123);
            let t = t_tt.julian_centuries_j2000();
            let kaplan = 0.001_657 * (628.3076 * t + 6.2401).sin()
                + 0.000_022 * (575.3385 * t + 4.2970).sin()
                + 0.000_014 * (1256.6152 * t + 6.1969).sin()
                + 0.000_005 * (606.9777 * t + 4.0212).sin()
                + 0.000_005 * (52.9691 * t + 0.4444).sin()
                + 0.000_002 * (21.3299 * t + 5.5431).sin()
                + 0.000_010 * t * (628.3076 * t + 4.2490).sin();
            let fb = tdb_minus_tt_seconds(t_tt);
            assert!((fb - kaplan).abs() < 2.0e-5, "{k}: {fb} vs {kaplan}");
            assert!(fb.abs() < 1.8e-3);
        }
    }

    #[test]
    fn tdb_tt_round_trip() {
        let tt = JulianDate::new(2_461_404.5, 0.123_456);
        let back = tdb_to_tt(tt_to_tdb(tt));
        assert!(diff_seconds(back, tt).abs() < 1e-9);
    }
}
