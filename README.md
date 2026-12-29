# Malik-Eph

**Clean-room, lock-free, high-precision astronomical & astrological ephemeris engine in pure Rust.**

Licensed under **`MIT OR Apache-2.0`** — free for both open-source and proprietary commercial software on macOS, iOS, iPadOS, Windows, Linux, Android, and WebAssembly, with zero copyleft/AGPL obligations and zero licensing fees.

## Design Goals

1. **100% Clean-Room Engineering:** Built strictly from public-domain primary sources and international astronomical standards:
   - **NASA JPL DE440 / DE441** public-domain planetary & lunar Chebyshev ephemerides (−13,200 BCE to +17,191 CE, packed by default into modular `.meph` archives covering **4000 BCE – 4000 CE**).
   - **NASA JPL Horizons** public-domain state vectors (`JPL#171` & main-belt solutions) + 15th-order N-body propagation (`IAS15`) for **2060 Chiron** and major asteroids (**1 Ceres, 2 Pallas, 3 Juno, 4 Vesta**).
   - **IAU 2000A / 2006** resolutions (Frame Bias, Capitaine P03 Precession, IAU 2000A/B Nutation, Earth Rotation Angle `ERA` & `GAST`).
   - **USNO NOVAS** public-domain relativistic astrometric pipeline (iterative light-time, solar gravitational Shapiro deflection, Lorentz relativistic annual aberration).
   - **IERS** `finals2000A` / leap-second tables + **Stephenson, Morrison & Hohenkerk (2016/2021)** historical $\Delta T$ curves.
   - **Besselian Elements** on the WGS84 ellipsoid for global and local solar & lunar eclipses.
2. **Thread-Safe & Lock-Free (`Send + Sync`):** `#![forbid(unsafe_code)]` across all core computation crates. Zero mutable global state: calculate thousands of charts or birth-time rectification candidates concurrently across all CPU cores.
3. **Universal Language Bindings:** Native Rust API (`malik-eph`) plus a clean C ABI (`malik-eph-ffi`, `cdylib` + `staticlib`) ready for Swift/Xcode (`.xcframework`), Go, C#, Kotlin/Android, Python, and WebAssembly.

## Workspace Architecture

| Crate | Purpose |
|---|---|
| `malik-eph-core` | Shared types (`Body`, `HouseSystem`, `QualityFlag`, `StateVector`, `Vec3`, `Mat3`) & IAU physical constants |
| `malik-eph-time` | Julian/Gregorian calendars (−4000..+4000), two-part JD, `UTC`/`TAI`/`TT`/`TDB`/`UT1`, $\Delta T$, `ERA` & `GAST` |
| `malik-eph-format` | Compact `.meph` binary Chebyshev container & lock-free Clenshaw $(\mathbf{r}, \mathbf{v}, \mathbf{a})$ evaluator |
| `malik-eph-astrometry` | Relativistic ICRS $\rightarrow$ apparent geocentric tropical/equatorial pipeline, IAU 2006/2000A, Lunar Nodes & Lilith |
| `malik-eph-houses` | 10 spherical-trigonometry house systems (Placidus, Regiomontanus, Campanus, Porphyry, Koch, Equal, Whole Sign, Alcabitius, Morinus, Topocentric) + angular speeds |
| `malik-eph-events` | Exact Solar/Lunar/planetary crossings, retrograde stations, topocentric rise/set/transit, and Besselian eclipses |
| `malik-eph-packer` | Offline CLI packer ingesting NASA JPL DE441/DE440 + JPL Horizons vectors & `IAS15` asteroid/centaur propagator |
| `malik-eph-ffi` | C-ABI (`extern "C"`) shared/static library and `malik_eph.h` header for Swift, Go, C#, Kotlin, and Python |
| `malik-eph` | High-level ergonomic Rust facade |

## License

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or [MIT License](LICENSE-MIT) at your option.
