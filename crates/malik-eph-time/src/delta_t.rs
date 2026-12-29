//! `ΔT = TT − UT1` from −4000 BCE to +4000 CE (and beyond, by extrapolation).
//!
//! Model, by epoch (`y` = decimal year, see [`decimal_year`]):
//!
//! | Range              | Source                                                                                         |
//! |--------------------|------------------------------------------------------------------------------------------------|
//! | `y < −1000`        | Stephenson, Morrison & Hohenkerk (2016) long-term parabola `ΔT = −320 + 32.5·((y−1825)/100)²` |
//! | `−1000 ≤ y < −500` | C¹ cubic Hermite bridge between the SMH 2016 parabola and the polynomial below                |
//! | `−500 ≤ y < 1600`  | NASA/GSFC Espenak & Meeus (2006) polynomials (fit to Morrison & Stephenson 2004), public domain |
//! | `1600 ≤ y < 1620`  | C¹ cubic Hermite bridge                                                                         |
//! | `1620 ≤ y ≤ 2026`  | Embedded table of observed values (Astronomical Almanac / IERS), piecewise cubic Hermite       |
//! | `2026 < y < 2200`  | C¹ cubic Hermite bridge from the last observed value to the SMH 2016 parabola                   |
//! | `y ≥ 2200`         | SMH 2016 long-term parabola                                                                    |
//!
//! Every junction is continuous in value and first derivative, so root-finders that iterate
//! over UT never see a jump in ΔT.
//!
//! Note: the detailed SMH 2016/2021 cubic-spline coefficient table (−720..+2016) is not embedded
//! yet; for −500..+1600 the Morrison & Stephenson (2004)-based polynomials are used instead
//! (differences are well below the historical uncertainty of ΔT in that era).

use malik_eph_core::{JulianDate, JD_J2000};

/// Days per Julian year.
const DAYS_PER_JULIAN_YEAR: f64 = 365.25;

/// Observed ΔT (seconds) at the beginning of each listed year.
///
/// 1620–1998: Astronomical Almanac historical values (2-year spacing).
/// 1999–2026: annual values derived from IERS `UT1 − UTC` and the leap-second table.
const OBSERVED: &[(f64, f64)] = &[
    (1620.0, 121.0),
    (1622.0, 112.0),
    (1624.0, 103.0),
    (1626.0, 95.0),
    (1628.0, 88.0),
    (1630.0, 82.0),
    (1632.0, 77.0),
    (1634.0, 72.0),
    (1636.0, 68.0),
    (1638.0, 63.0),
    (1640.0, 60.0),
    (1642.0, 56.0),
    (1644.0, 53.0),
    (1646.0, 51.0),
    (1648.0, 48.0),
    (1650.0, 46.0),
    (1652.0, 44.0),
    (1654.0, 42.0),
    (1656.0, 40.0),
    (1658.0, 38.0),
    (1660.0, 35.0),
    (1662.0, 33.0),
    (1664.0, 31.0),
    (1666.0, 29.0),
    (1668.0, 26.0),
    (1670.0, 24.0),
    (1672.0, 22.0),
    (1674.0, 20.0),
    (1676.0, 18.0),
    (1678.0, 16.0),
    (1680.0, 14.0),
    (1682.0, 12.0),
    (1684.0, 11.0),
    (1686.0, 10.0),
    (1688.0, 9.0),
    (1690.0, 8.0),
    (1692.0, 7.0),
    (1694.0, 7.0),
    (1696.0, 7.0),
    (1698.0, 7.0),
    (1700.0, 7.0),
    (1702.0, 7.0),
    (1704.0, 8.0),
    (1706.0, 8.0),
    (1708.0, 9.0),
    (1710.0, 9.0),
    (1712.0, 9.0),
    (1714.0, 9.0),
    (1716.0, 9.0),
    (1718.0, 10.0),
    (1720.0, 10.0),
    (1722.0, 10.0),
    (1724.0, 10.0),
    (1726.0, 10.0),
    (1728.0, 10.0),
    (1730.0, 10.0),
    (1732.0, 10.0),
    (1734.0, 11.0),
    (1736.0, 11.0),
    (1738.0, 11.0),
    (1740.0, 11.0),
    (1742.0, 11.0),
    (1744.0, 12.0),
    (1746.0, 12.0),
    (1748.0, 12.0),
    (1750.0, 12.0),
    (1752.0, 13.0),
    (1754.0, 13.0),
    (1756.0, 13.0),
    (1758.0, 14.0),
    (1760.0, 14.0),
    (1762.0, 14.0),
    (1764.0, 14.0),
    (1766.0, 15.0),
    (1768.0, 15.0),
    (1770.0, 15.0),
    (1772.0, 15.0),
    (1774.0, 15.0),
    (1776.0, 16.0),
    (1778.0, 16.0),
    (1780.0, 16.0),
    (1782.0, 16.0),
    (1784.0, 16.0),
    (1786.0, 16.0),
    (1788.0, 16.0),
    (1790.0, 16.0),
    (1792.0, 15.0),
    (1794.0, 15.0),
    (1796.0, 14.0),
    (1798.0, 13.0),
    (1800.0, 13.1),
    (1802.0, 12.5),
    (1804.0, 12.2),
    (1806.0, 12.0),
    (1808.0, 12.0),
    (1810.0, 12.0),
    (1812.0, 12.0),
    (1814.0, 12.0),
    (1816.0, 12.0),
    (1818.0, 11.9),
    (1820.0, 11.6),
    (1822.0, 11.0),
    (1824.0, 10.2),
    (1826.0, 9.2),
    (1828.0, 8.2),
    (1830.0, 7.1),
    (1832.0, 6.2),
    (1834.0, 5.6),
    (1836.0, 5.4),
    (1838.0, 5.3),
    (1840.0, 5.4),
    (1842.0, 5.6),
    (1844.0, 5.9),
    (1846.0, 6.2),
    (1848.0, 6.5),
    (1850.0, 6.8),
    (1852.0, 7.1),
    (1854.0, 7.3),
    (1856.0, 7.5),
    (1858.0, 7.6),
    (1860.0, 7.7),
    (1862.0, 7.3),
    (1864.0, 6.2),
    (1866.0, 5.2),
    (1868.0, 2.7),
    (1870.0, 1.4),
    (1872.0, -1.2),
    (1874.0, -2.8),
    (1876.0, -3.8),
    (1878.0, -4.8),
    (1880.0, -5.5),
    (1882.0, -5.3),
    (1884.0, -5.6),
    (1886.0, -5.7),
    (1888.0, -5.9),
    (1890.0, -6.0),
    (1892.0, -6.3),
    (1894.0, -6.5),
    (1896.0, -6.2),
    (1898.0, -4.7),
    (1900.0, -2.8),
    (1902.0, -0.1),
    (1904.0, 2.6),
    (1906.0, 5.3),
    (1908.0, 7.7),
    (1910.0, 10.4),
    (1912.0, 13.3),
    (1914.0, 16.0),
    (1916.0, 18.2),
    (1918.0, 20.2),
    (1920.0, 21.1),
    (1922.0, 22.4),
    (1924.0, 23.5),
    (1926.0, 23.8),
    (1928.0, 24.3),
    (1930.0, 24.0),
    (1932.0, 23.9),
    (1934.0, 23.9),
    (1936.0, 23.7),
    (1938.0, 24.0),
    (1940.0, 24.3),
    (1942.0, 25.3),
    (1944.0, 26.2),
    (1946.0, 27.3),
    (1948.0, 28.2),
    (1950.0, 29.1),
    (1952.0, 30.0),
    (1954.0, 30.7),
    (1956.0, 31.4),
    (1958.0, 32.2),
    (1960.0, 33.1),
    (1962.0, 34.0),
    (1964.0, 35.0),
    (1966.0, 36.5),
    (1968.0, 38.3),
    (1970.0, 40.2),
    (1972.0, 42.2),
    (1974.0, 44.5),
    (1976.0, 46.5),
    (1978.0, 48.5),
    (1980.0, 50.5),
    (1982.0, 52.2),
    (1984.0, 53.8),
    (1986.0, 54.9),
    (1988.0, 55.8),
    (1990.0, 56.9),
    (1992.0, 58.3),
    (1994.0, 60.0),
    (1996.0, 61.6),
    (1998.0, 63.0),
    (1999.0, 63.47),
    (2000.0, 63.83),
    (2001.0, 64.09),
    (2002.0, 64.30),
    (2003.0, 64.47),
    (2004.0, 64.57),
    (2005.0, 64.69),
    (2006.0, 64.85),
    (2007.0, 65.15),
    (2008.0, 65.46),
    (2009.0, 65.78),
    (2010.0, 66.07),
    (2011.0, 66.32),
    (2012.0, 66.60),
    (2013.0, 66.91),
    (2014.0, 67.28),
    (2015.0, 67.64),
    (2016.0, 68.10),
    (2017.0, 68.59),
    (2018.0, 68.97),
    (2019.0, 69.22),
    (2020.0, 69.36),
    (2021.0, 69.36),
    (2022.0, 69.29),
    (2023.0, 69.20),
    (2024.0, 69.17),
    (2025.0, 69.13),
    (2026.0, 69.10),
];

/// Start of the future bridge onto the long-term parabola.
const FUTURE_PARABOLA_YEAR: f64 = 2200.0;
/// Start of the ancient bridge between the long-term parabola and the Espenak–Meeus polynomial.
const ANCIENT_PARABOLA_YEAR: f64 = -1000.0;
const ANCIENT_POLY_YEAR: f64 = -500.0;
const MEDIEVAL_POLY_END: f64 = 1600.0;

/// Decimal (Julian-year) epoch of a Julian Date: `2000.0 + (JD − 2451545) / 365.25`.
#[inline]
pub fn decimal_year(jd: JulianDate) -> f64 {
    2000.0 + ((jd.high - JD_J2000) + jd.low) / DAYS_PER_JULIAN_YEAR
}

/// `ΔT = TT − UT1` in seconds for a Julian Date on the UT1 (≈ UTC) scale.
#[inline]
pub fn delta_t_seconds(jd_ut: JulianDate) -> f64 {
    delta_t_for_year(decimal_year(jd_ut))
}

/// `ΔT = TT − UT1` in seconds for a decimal year.
pub fn delta_t_for_year(y: f64) -> f64 {
    if !y.is_finite() {
        return f64::NAN;
    }
    let first = OBSERVED[0];
    let last = OBSERVED[OBSERVED.len() - 1];
    if y < ANCIENT_PARABOLA_YEAR {
        smh2016_parabola(y)
    } else if y < ANCIENT_POLY_YEAR {
        hermite(
            y,
            (
                ANCIENT_PARABOLA_YEAR,
                smh2016_parabola(ANCIENT_PARABOLA_YEAR),
                smh2016_parabola_rate(ANCIENT_PARABOLA_YEAR),
            ),
            (
                ANCIENT_POLY_YEAR,
                espenak_meeus(ANCIENT_POLY_YEAR),
                numeric_rate(espenak_meeus, ANCIENT_POLY_YEAR),
            ),
        )
    } else if y < MEDIEVAL_POLY_END {
        espenak_meeus(y)
    } else if y < first.0 {
        hermite(
            y,
            (
                MEDIEVAL_POLY_END,
                espenak_meeus(MEDIEVAL_POLY_END),
                numeric_rate(espenak_meeus, MEDIEVAL_POLY_END),
            ),
            (first.0, first.1, table_slope(0)),
        )
    } else if y <= last.0 {
        table_interpolate(y)
    } else if y < FUTURE_PARABOLA_YEAR {
        hermite(
            y,
            (last.0, last.1, table_slope(OBSERVED.len() - 1)),
            (
                FUTURE_PARABOLA_YEAR,
                smh2016_parabola(FUTURE_PARABOLA_YEAR),
                smh2016_parabola_rate(FUTURE_PARABOLA_YEAR),
            ),
        )
    } else {
        smh2016_parabola(y)
    }
}

/// Stephenson, Morrison & Hohenkerk (2016) long-term parabola (seconds).
#[inline]
pub fn smh2016_parabola(y: f64) -> f64 {
    let u = (y - 1825.0) / 100.0;
    -320.0 + 32.5 * u * u
}

#[inline]
fn smh2016_parabola_rate(y: f64) -> f64 {
    let u = (y - 1825.0) / 100.0;
    2.0 * 32.5 * u / 100.0
}

/// Espenak & Meeus (NASA/GSFC 2006) polynomials for −500..+1600 (Morrison & Stephenson 2004 fit).
///
/// The two published polynomials disagree by ~0.09 s at their common boundary (year 500); a
/// 40-year C¹ Hermite blend removes that step.
fn espenak_meeus(y: f64) -> f64 {
    const BLEND_START: f64 = 480.0;
    const BLEND_END: f64 = 520.0;
    if (BLEND_START..BLEND_END).contains(&y) {
        let h = 0.01;
        let d0 =
            (espenak_meeus_raw(BLEND_START + h) - espenak_meeus_raw(BLEND_START - h)) / (2.0 * h);
        let d1 = (espenak_meeus_raw(BLEND_END + h) - espenak_meeus_raw(BLEND_END - h)) / (2.0 * h);
        return hermite(
            y,
            (BLEND_START, espenak_meeus_raw(BLEND_START), d0),
            (BLEND_END, espenak_meeus_raw(BLEND_END), d1),
        );
    }
    espenak_meeus_raw(y)
}

fn espenak_meeus_raw(y: f64) -> f64 {
    if y < 500.0 {
        let u = y / 100.0;
        10583.6
            + u * (-1014.41
                + u * (33.78311
                    + u * (-5.952053 + u * (-0.1798452 + u * (0.022174192 + u * 0.0090316521)))))
    } else {
        let u = (y - 1000.0) / 100.0;
        1574.2
            + u * (-556.01
                + u * (71.23472
                    + u * (0.319781 + u * (-0.8503463 + u * (-0.005050998 + u * 0.0083572073)))))
    }
}

#[inline]
fn numeric_rate(f: fn(f64) -> f64, y: f64) -> f64 {
    // One-sided difference inside the polynomial's own validity range.
    let h = 0.01;
    if y >= MEDIEVAL_POLY_END - 1.0 {
        (f(y) - f(y - h)) / h
    } else {
        (f(y + h) - f(y)) / h
    }
}

/// Cubic Hermite interpolation between `(x0, v0, slope0)` and `(x1, v1, slope1)`.
#[inline]
fn hermite(x: f64, p0: (f64, f64, f64), p1: (f64, f64, f64)) -> f64 {
    let (x0, v0, d0) = p0;
    let (x1, v1, d1) = p1;
    let h = x1 - x0;
    let t = (x - x0) / h;
    let t2 = t * t;
    let t3 = t2 * t;
    (2.0 * t3 - 3.0 * t2 + 1.0) * v0
        + (t3 - 2.0 * t2 + t) * h * d0
        + (-2.0 * t3 + 3.0 * t2) * v1
        + (t3 - t2) * h * d1
}

/// Node derivative of the observed table (weighted three-point formula for uneven spacing).
fn table_slope(i: usize) -> f64 {
    let n = OBSERVED.len();
    if i == 0 {
        let (x0, y0) = OBSERVED[0];
        let (x1, y1) = OBSERVED[1];
        return (y1 - y0) / (x1 - x0);
    }
    if i == n - 1 {
        let (x0, y0) = OBSERVED[n - 2];
        let (x1, y1) = OBSERVED[n - 1];
        return (y1 - y0) / (x1 - x0);
    }
    let (xa, ya) = OBSERVED[i - 1];
    let (xb, yb) = OBSERVED[i];
    let (xc, yc) = OBSERVED[i + 1];
    let h0 = xb - xa;
    let h1 = xc - xb;
    let s0 = (yb - ya) / h0;
    let s1 = (yc - yb) / h1;
    (s0 * h1 + s1 * h0) / (h0 + h1)
}

fn table_interpolate(y: f64) -> f64 {
    // Index of the last node <= y.
    let idx = OBSERVED.partition_point(|&(x, _)| x <= y);
    let i = idx.saturating_sub(1).min(OBSERVED.len() - 2);
    let (x0, v0) = OBSERVED[i];
    let (x1, v1) = OBSERVED[i + 1];
    hermite(y, (x0, v0, table_slope(i)), (x1, v1, table_slope(i + 1)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calendar::{calendar_to_jd, CalendarMode};

    fn dt(y: i32, m: u32, d: u32) -> f64 {
        delta_t_seconds(calendar_to_jd(y, m, d, 0.0, CalendarMode::Auto).unwrap())
    }

    #[test]
    fn table_is_strictly_increasing_in_time() {
        assert!(OBSERVED.windows(2).all(|w| w[1].0 > w[0].0));
    }

    #[test]
    fn modern_values() {
        assert!((dt(2000, 1, 1) - 63.83).abs() < 0.05);
        // 1976-10-11: ~47.3 s
        let v = dt(1976, 10, 11);
        assert!((v - 47.3).abs() < 0.5, "{v}");
        // 2026-12-29: ~69.1 s
        let v = dt(2026, 12, 29);
        assert!((v - 69.1).abs() < 0.3, "{v}");
        assert!((dt(1900, 1, 1) + 2.8).abs() < 0.1);
    }

    #[test]
    fn ancient_356_bce() {
        // Alexander's birth year (356 BCE = astronomical -355): ~14 850 s (≈ 4.1 h).
        let v = dt(-355, 7, 20);
        assert!((14_500.0..15_300.0).contains(&v), "{v}");
    }

    #[test]
    fn far_past_and_future_follow_smh_parabola() {
        let v = delta_t_for_year(3015.0);
        assert!((v - smh2016_parabola(3015.0)).abs() < 1e-9);
        assert!((v - 4282.3).abs() < 0.5, "{v}");
        let v = dt(3015, 1, 1);
        assert!((v - 4282.3).abs() < 1.0, "{v}");
        let v = delta_t_for_year(-4000.0);
        assert!((v - smh2016_parabola(-4000.0)).abs() < 1e-9);
        assert!(v > 100_000.0);
        let v = delta_t_for_year(4000.0);
        assert!((v - (-320.0 + 32.5 * 21.75 * 21.75)).abs() < 1e-9);
    }

    #[test]
    fn junctions_are_continuous() {
        let first = OBSERVED[0].0;
        let last = OBSERVED[OBSERVED.len() - 1].0;
        for &x in &[
            ANCIENT_PARABOLA_YEAR,
            ANCIENT_POLY_YEAR,
            480.0,
            500.0,
            520.0,
            MEDIEVAL_POLY_END,
            first,
            last,
            FUTURE_PARABOLA_YEAR,
        ] {
            let a = delta_t_for_year(x - 1e-7);
            let b = delta_t_for_year(x + 1e-7);
            assert!((a - b).abs() < 0.01, "jump at {x}: {a} vs {b}");
        }
    }

    #[test]
    fn smooth_everywhere() {
        // No step larger than physically plausible between consecutive months.
        let mut y = -4000.0;
        let mut prev = delta_t_for_year(y);
        while y < 4000.0 {
            y += 1.0 / 12.0;
            let v = delta_t_for_year(y);
            assert!(v.is_finite());
            assert!((v - prev).abs() < 10.0, "step at {y}: {prev} -> {v}");
            prev = v;
        }
    }

    #[test]
    fn non_finite_is_nan() {
        assert!(delta_t_for_year(f64::NAN).is_nan());
    }
}
