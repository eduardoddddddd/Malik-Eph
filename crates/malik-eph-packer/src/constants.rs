//! Physical constants (NASA JPL DE440/DE441 public-domain header values) and the
//! epoch boundaries of the quality policy.

use malik_eph_core::{Body, EMRAT_DE441, GM_SUN_AU3_PER_DAY2};

/// Astronomical unit in kilometres (IAU 2012 Resolution B2, DE440 `AU`).
pub const AU_KM: f64 = 149_597_870.700;
/// Seconds per day.
pub const SECONDS_PER_DAY: f64 = 86_400.0;
/// J2000.0 TDB as a Julian Date (SPICE ephemeris time origin).
pub const JD_J2000: f64 = 2_451_545.0;

/// `GM` of the Sun (AU^3/day^2).
pub const GM_SUN: f64 = GM_SUN_AU3_PER_DAY2;
/// `GM` of Mercury (DE440 `GM1`).
pub const GM_MERCURY: f64 = 4.912_500_194_889_318e-11;
/// `GM` of Venus (DE440 `GM2`).
pub const GM_VENUS: f64 = 7.243_452_332_644_119e-10;
/// `GM` of the Earth-Moon system (DE440 `GMB`).
pub const GM_EMB: f64 = 8.997_011_390_199_871e-10;
/// `GM` of the Mars system (DE440 `GM4`).
pub const GM_MARS: f64 = 9.549_548_695_550_77e-11;
/// `GM` of the Jupiter system (DE440 `GM5`).
pub const GM_JUPITER: f64 = 2.825_345_840_833_87e-7;
/// `GM` of the Saturn system (DE440 `GM6`).
pub const GM_SATURN: f64 = 8.459_706_073_245_03e-8;
/// `GM` of the Uranus system (DE440 `GM7`).
pub const GM_URANUS: f64 = 1.292_024_825_782_96e-8;
/// `GM` of the Neptune system (DE440 `GM8`).
pub const GM_NEPTUNE: f64 = 1.524_357_347_885_11e-8;
/// `GM` of the Pluto system (DE440 `GM9`).
pub const GM_PLUTO: f64 = 2.175_096_464_893_358e-12;

/// `GM` of (1) Ceres, 62.6 km^3/s^2 (Dawn) in AU^3/day^2.
pub const GM_CERES: f64 = 1.3964e-13;
/// `GM` of (2) Pallas, ~13.6 km^3/s^2.
pub const GM_PALLAS: f64 = 3.03e-14;
/// `GM` of (3) Juno, ~1.8 km^3/s^2.
pub const GM_JUNO: f64 = 4.0e-15;
/// `GM` of (4) Vesta, 17.29 km^3/s^2 (Dawn).
pub const GM_VESTA: f64 = 3.855e-14;

/// Earth `GM` derived from `GMB` and `EMRAT`.
pub fn gm_earth(emrat: f64) -> f64 {
    GM_EMB * emrat / (1.0 + emrat)
}

/// Moon `GM` derived from `GMB` and `EMRAT`.
pub fn gm_moon(emrat: f64) -> f64 {
    GM_EMB / (1.0 + emrat)
}

/// Default Earth/Moon mass ratio written into packs.
pub const EMRAT: f64 = EMRAT_DE441;

/// `GM` (AU^3/day^2) of a body treated as a point mass, `0` for massless entries.
pub fn gm_of(body: Body) -> f64 {
    match body {
        Body::Sun => GM_SUN,
        Body::Mercury => GM_MERCURY,
        Body::Venus => GM_VENUS,
        Body::EarthMoonBarycenter => GM_EMB,
        Body::Earth => gm_earth(EMRAT),
        Body::Moon => gm_moon(EMRAT),
        Body::Mars => GM_MARS,
        Body::Jupiter => GM_JUPITER,
        Body::Saturn => GM_SATURN,
        Body::Uranus => GM_URANUS,
        Body::Neptune => GM_NEPTUNE,
        Body::Pluto => GM_PLUTO,
        Body::Ceres => GM_CERES,
        Body::Pallas => GM_PALLAS,
        Body::Juno => GM_JUNO,
        Body::Vesta => GM_VESTA,
        _ => 0.0,
    }
}

// ── Epoch boundaries (TDB Julian Dates; verified against `malik-eph-time` in tests) ──

/// 1600-01-01 00:00 (Gregorian): lower edge of the JPL small-body observational arc.
pub const JD_1600: f64 = 2_305_447.5;
/// 2500-01-01 00:00 (Gregorian): upper edge of the JPL small-body observational arc.
pub const JD_2500: f64 = 2_634_166.5;
/// 700-01-01 00:00 (Julian): Chiron's Lyapunov predictability horizon (close Saturn/Uranus
/// encounters make its orbit chaotic beyond a few millennia).
pub const JD_700: f64 = 1_976_732.5;
/// Astronomical year −4000, January 1 (Julian calendar): design lower bound.
pub const JD_MINUS_4000: f64 = 260_057.5;
/// Year +4000, January 1 (Gregorian): design upper bound.
pub const JD_PLUS_4000: f64 = 3_182_029.5;

/// Main-belt asteroids and centaurs propagated by the packer.
pub const MINOR_BODIES: [Body; 6] = [
    Body::Chiron,
    Body::Pholus,
    Body::Ceres,
    Body::Pallas,
    Body::Juno,
    Body::Vesta,
];

/// Bodies packed from a planetary ephemeris (Moon geocentric, the rest SSB-relative).
pub const PLANETARY_BODIES: [Body; 11] = [
    Body::Sun,
    Body::Mercury,
    Body::Venus,
    Body::EarthMoonBarycenter,
    Body::Moon,
    Body::Mars,
    Body::Jupiter,
    Body::Saturn,
    Body::Uranus,
    Body::Neptune,
    Body::Pluto,
];

/// Massive perturbers acting on minor bodies (EMB stands in for Earth + Moon).
pub const PERTURBERS: [Body; 10] = [
    Body::Sun,
    Body::Mercury,
    Body::Venus,
    Body::EarthMoonBarycenter,
    Body::Mars,
    Body::Jupiter,
    Body::Saturn,
    Body::Uranus,
    Body::Neptune,
    Body::Pluto,
];

/// NAIF integer ID of a body as stored in JPL SPK kernels (planets as system barycenters).
pub const fn naif_id(body: Body) -> Option<i32> {
    match body {
        Body::Sun => Some(10),
        Body::Mercury => Some(1),
        Body::Venus => Some(2),
        Body::EarthMoonBarycenter => Some(3),
        Body::Mars => Some(4),
        Body::Jupiter => Some(5),
        Body::Saturn => Some(6),
        Body::Uranus => Some(7),
        Body::Neptune => Some(8),
        Body::Pluto => Some(9),
        Body::Moon => Some(301),
        Body::Earth => Some(399),
        Body::Chiron => Some(2_002_060),
        Body::Ceres => Some(2_000_001),
        Body::Pallas => Some(2_000_002),
        Body::Juno => Some(2_000_003),
        Body::Vesta => Some(2_000_004),
        Body::Pholus => Some(2_005_145),
        _ => None,
    }
}

/// Parses a body name (case-insensitive, English names plus `emb`).
pub fn body_from_name(name: &str) -> Option<Body> {
    Some(match name.trim().to_ascii_lowercase().as_str() {
        "sun" => Body::Sun,
        "moon" => Body::Moon,
        "mercury" => Body::Mercury,
        "venus" => Body::Venus,
        "earth" => Body::Earth,
        "emb" | "earth-moon barycenter" | "earthmoonbarycenter" => Body::EarthMoonBarycenter,
        "mars" => Body::Mars,
        "jupiter" => Body::Jupiter,
        "saturn" => Body::Saturn,
        "uranus" => Body::Uranus,
        "neptune" => Body::Neptune,
        "pluto" => Body::Pluto,
        "chiron" | "2060" => Body::Chiron,
        "pholus" | "5145" => Body::Pholus,
        "ceres" | "1" => Body::Ceres,
        "pallas" | "2" => Body::Pallas,
        "juno" | "3" => Body::Juno,
        "vesta" | "4" => Body::Vesta,
        _ => return None,
    })
}

/// Canonical English name of a body.
pub const fn body_name(body: Body) -> &'static str {
    match body {
        Body::Sun => "Sun",
        Body::Moon => "Moon",
        Body::Mercury => "Mercury",
        Body::Venus => "Venus",
        Body::Mars => "Mars",
        Body::Jupiter => "Jupiter",
        Body::Saturn => "Saturn",
        Body::Uranus => "Uranus",
        Body::Neptune => "Neptune",
        Body::Pluto => "Pluto",
        Body::MeanNode => "MeanNode",
        Body::TrueNode => "TrueNode",
        Body::MeanLilith => "MeanLilith",
        Body::OsculatingLilith => "OsculatingLilith",
        Body::Earth => "Earth",
        Body::Chiron => "Chiron",
        Body::Pholus => "Pholus",
        Body::Ceres => "Ceres",
        Body::Pallas => "Pallas",
        Body::Juno => "Juno",
        Body::Vesta => "Vesta",
        Body::EarthMoonBarycenter => "EMB",
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use malik_eph_time::{calendar_to_jd, CalendarMode};

    fn jd(y: i32, mode: CalendarMode) -> f64 {
        calendar_to_jd(y, 1, 1, 0.0, mode).unwrap().as_f64()
    }

    #[test]
    fn epoch_constants_match_calendar() {
        assert_eq!(JD_1600, jd(1600, CalendarMode::Gregorian));
        assert_eq!(JD_2500, jd(2500, CalendarMode::Gregorian));
        assert_eq!(JD_700, jd(700, CalendarMode::Julian));
        assert_eq!(JD_MINUS_4000, jd(-4000, CalendarMode::Julian));
        assert_eq!(JD_PLUS_4000, jd(4000, CalendarMode::Gregorian));
    }

    #[test]
    fn names_roundtrip() {
        for b in PLANETARY_BODIES.iter().chain(MINOR_BODIES.iter()) {
            assert_eq!(body_from_name(body_name(*b)), Some(*b));
        }
    }

    #[test]
    fn every_minor_body_can_be_fetched() {
        // `build-pack` and `fetch-horizons` iterate over this list: Pholus was once missing.
        assert!(MINOR_BODIES.contains(&Body::Pholus));
        for b in MINOR_BODIES {
            assert!(crate::horizons::horizons_command(b).is_some(), "{b:?}");
        }
    }

    #[test]
    fn earth_moon_split_sums_to_gmb() {
        let s = gm_earth(EMRAT) + gm_moon(EMRAT);
        assert!((s - GM_EMB).abs() < 1e-24);
    }
}
