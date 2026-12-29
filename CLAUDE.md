# Clean-Room Engineering Constitution & Agent Guidelines (`Malik-Eph`)

## 1. STRICT CLEAN-ROOM MANDATE (NON-NEGOTIABLE)
- **NEVER** read, inspect, copy, translate, or reference source code from AGPL/GPL ephemeris libraries (such as `sweph`, `CSwissEph`, `libswe`, `pyswisseph`, or GPL astronomical code).
- **ALL** equations, constants, and algorithms MUST come strictly from public-domain / open scientific specifications:
  1. **NASA JPL DE440 / DE441** specification & ASCII/binary header format (US Government Public Domain, 17 U.S.C. § 105).
  2. **NASA JPL Horizons** public REST API & `testpo.440`/`testpo.441` verification vectors (Public Domain).
  3. **US Naval Observatory (USNO) NOVAS** / *Explanatory Supplement to the Astronomical Almanac* equations for relativistic light-time, gravitational Shapiro deflection, and Lorentz annual aberration (Public Domain).
  4. **IAU Resolutions (2000, 2006, 2012, 2015):** Frame Bias matrix, Capitaine et al. (2003) P03 Precession, IAU 2000A/2000B Nutation series, Earth Rotation Angle (`ERA`), and `GAST`.
  5. **IERS** leap seconds & historical $\Delta T$, plus **Stephenson, Morrison & Hohenkerk (2016 / 2021)** *Proc. R. Soc. A* $\Delta T$ splines/parabolas for −4000 BCE to +4000 CE.
  6. **Classical Spherical Astronomy & Besselian Eclipse Theory** (Chauvenet / Bessel / Meeus) and **Rein & Spiegel (2015) `IAS15`** 15th-order Gauss-Radau N-body integration.

## 2. CODE QUALITY & SAFETY RULES
- Every crate EXCEPT `malik-eph-ffi` MUST keep `#![forbid(unsafe_code)]` at the top of `src/lib.rs`.
- Zero mutable global state (`static mut`, global mutexes). Everything must be `Send + Sync` and deterministic.
- Never modify root `Cargo.toml` or sibling crates outside the paths assigned to your Mesa task unless your task explicitly owns those paths.
- Run `cargo test` and `cargo clippy -- -D warnings` on your crate before marking any task complete.

## 3. NUMERICAL PRECISION STANDARDS
- **Two-part Julian Dates `(jd_high, jd_low)`:** Preserve sub-millisecond temporal resolution across `−4000 BCE .. +4000 CE`.
- **UT1 vs TT separation:** Earth rotation (`ERA`, `GMST`, `GAST`, `ARMC`, house angles) MUST evaluate rotation angle in `UT1`, while precession, nutation, obliquity $\varepsilon$, and ephemeris polynomials MUST evaluate in `TT` / `TDB`.
- **Wrap-around safety:** Angular root-finders (`cross_ut`, stations, house cusps) MUST normalize angular differences into `[-180.0, +180.0)` so crossings near `359°59' -> 0°00'` Aries never fail or invert direction.
