<div align="center">

# Malik-Eph

**Clean-room, lock-free, high-precision astronomical & astrological ephemeris engine in pure Rust**

[![License: MIT OR Apache-2.0](https://img.shields.io/badge/License-MIT%20OR%20Apache--2.0-2ea44f?style=for-the-badge)](LICENSE-MIT)
[![Rust](https://img.shields.io/badge/Rust-Pure%20Safe%20Core-f74c00?style=for-the-badge&logo=rust&logoColor=white)](Cargo.toml)
[![NASA JPL](https://img.shields.io/badge/Data-NASA%20JPL%20DE440%20%2F%20DE441-0b3d91?style=for-the-badge)](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/)
[![Epoch Span](https://img.shields.io/badge/Span-4000%20BCE%20%E2%80%93%204000%20CE-7c3aed?style=for-the-badge)](#data-packs-meph)
[![Concurrency](https://img.shields.io/badge/Concurrency-Lock--Free%20Send%20%2B%20Sync-0284c7?style=for-the-badge)](#why-malik-eph)
[![Apple & Cross-Platform](https://img.shields.io/badge/Targets-macOS%20%7C%20iOS%20%7C%20Windows%20%7C%20Linux%20%7C%20WASM-111827?style=for-the-badge&logo=apple&logoColor=white)](#integrating-into-macos-ios--ipados-xcode--swift)

*Built from first principles on public-domain NASA JPL Chebyshev ephemerides, USNO NOVAS relativistic astrometry, IAU 2006 + Vondrák (2011) long-term precession, IAU 2000B nutation, and Rein & Spiegel (2015) `IAS15` 15th-order N-body propagation — with **zero** AGPL/GPL code and **zero** commercial royalties.*

</div>

---

## Table of Contents

1. [Why Malik-Eph?](#why-malik-eph)
2. [Supported Bodies, Stars, Houses & Events](#supported-bodies-stars-houses--events)
3. [Architecture](#architecture)
4. [Data Packs (`.meph`) & Packer CLI](#data-packs-meph--packer-cli)
5. [Quickstart: Rust](#quickstart-rust)
6. [Integrating into macOS, iOS & iPadOS (Xcode / Swift `.xcframework`)](#integrating-into-macos-ios--ipados-xcode--swift)
7. [Integrating from C / C++ / Python / Windows / Go](#integrating-from-c--c--python--windows--go)
8. [Drop-In Migration Guide from Swiss Ephemeris (`swe_*` → `malik_eph_*`)](#drop-in-migration-guide-from-swiss-ephemeris-swe_--malik_eph_)
9. [Scientific Standards & Clean-Room Provenance](#scientific-standards--clean-room-provenance)
10. [License](#license)

---

## Why Malik-Eph?

Most commercial and open-source astrology or astronomy apps face a hard licensing and architectural wall when embedding legacy C ephemeris libraries: strict **AGPLv3** copyleft (incompatible with the Apple App Store) or recurring commercial seat/term licenses, plus global mutable C state requiring process-wide mutexes.

**Malik-Eph** solves both problems permanently:

| Capability | Legacy C Ephemerides | **Malik-Eph** |
| :--- | :--- | :--- |
| **License** | AGPLv3 or paid commercial contract | **`MIT OR Apache-2.0`** (100% free for App Store, SaaS & closed-source commercial apps) |
| **Clean-Room Provenance** | 1990s C codebase | **100% clean-room Rust** from public-domain NASA JPL, USNO & IAU papers |
| **Thread Safety** | Global mutable state / process lock | **Immutable, lock-free `Send + Sync`** — saturate all CPU cores in parallel |
| **Memory Safety** | Manual C pointers & fixed buffers | **`#![forbid(unsafe_code)]`** across all 8 computation crates + panic-guarded C ABI |
| **Planetary Foundation** | DE431 / compressed `.se1` | **NASA JPL DE440 / DE441** + cascading `.meph` Chebyshev archives (`Float64` or `QuantizedI32`) |
| **Chiron & Asteroids** | Pre-baked external `.se1` files | Built-in **15th-order Gauss-Radau `IAS15`** relativistic (1PN) N-body propagator anchored on JPL Horizons |
| **Deep-History Precession** | Short-arc polynomial drift | **Capitaine P03 + Vondrák, Capitaine & Wallace (2011)** valid across ±200,000 years |
| **Apple & Mobile Ready** | Manual C target & TLS workarounds | Turnkey **`MalikEph.xcframework`** (`malik_eph.h` + Clang/Swift `module.modulemap`) |

---

## Supported Bodies, Stars, Houses & Events

### Celestial Bodies & Points
- **Luminaries & Major Planets:** `Sun`, `Moon`, `Mercury`, `Venus`, `Mars`, `Jupiter`, `Saturn`, `Uranus`, `Neptune`, `Pluto` (plus `EarthMoonBarycenter`).
- **Lunar Nodes & Apogees:**
  - `MeanNode` & `TrueNode` (osculating instantaneous lunar orbital angular momentum vector $\mathbf{r} \times \mathbf{v}$).
  - `MeanLilith` (Meeus/Chapront mean lunar apogee rigorously projected onto the true ecliptic of date with analytical velocity) & `OsculatingLilith` (instantaneous Laplace-Runge-Lenz eccentricity vector).
- **Centaurs & Major Asteroids:** **`2060 Chiron`**, **`1 Ceres`**, **`2 Pallas`**, **`3 Juno`**, **`4 Vesta`** (and `5145 Pholus`), carrying explicit provenance flags (`Observational`, `NumericalIntegration`, or `ChaoticExtrapolation` beyond Chiron's ~700 CE Lyapunov horizon).
- **64 IAU / Hipparcos 3D Fixed Stars:** Propagated with 6-parameter uniform space motion ($\alpha, \delta, \mu_{\alpha*}, \mu_\delta, \varpi, v_r$) and differential Rømer light-time (Butkevich & Lindegren 2014), annual parallax, solar Shapiro deflection, and relativistic aberration (`Regulus`, `Spica`, `Aldebaran`, `Antares`, `Fomalhaut`, `Sirius`, `Algol`, `Alcyone`, `Vega`, `Arcturus`, etc.; full catalogue provenance and credits in [`crates/malik-eph/STARS.md`](crates/malik-eph/STARS.md)).

### Coordinate Frames & 12 Sidereal Ayanamsas
- **Coordinate Frames:** `EclipticTropicalOfDate` (apparent geocentric true ecliptic & equinox of date), `EquatorialOfDate` (apparent RA/Dec of date), and astrometric `Icrs`.
- **12 Sidereal Ayanamsas (Mean & Apparent):** `FaganBradley`, `Lahiri`, `Raman`, `Krishnamurti` (KP), `Yukteshwar`, `DeLuce`, `Hipparcos`, `GalacticCenter` (Sgr A*), `TruePushya` ($\delta$ Cancri), `J2000`, `B1950`, and `UshaShashi`.

### 10 Spherical-Trigonometry House Systems
- `Placidus` (`'P'`), `Koch` (`'K'`), `Porphyry` (`'O'`), `Regiomontanus` (`'R'`), `Campanus` (`'C'`), `Equal` (`'E'`), `WholeSign` (`'W'`), `Alcabitius` (`'B'`), `Morinus` (`'M'`), and `Topocentric` / Polich-Page (`'T'`).
- Returns all **12 cusps**, **12 cusp speeds (°/day)**, angles (`ASC`, `MC`, `ARMC`, `Vertex`, `Equatorial ASC`), **angle speeds**, and automatic Arctic/Antarctic **polar fallback** indication (`polar_fallback`).

### Exact Astronomical & Astrological Events
- **Exact Longitude Crossings (Solar & Lunar Returns, Ingresses):** Wrap-safe Brent–Dekker/Newton solver (`solcross_ut`, `mooncross_ut`, `longitude_crossing`) handling $359^\circ \leftrightarrow 0^\circ$ wraparound and multi-station retrograde loops.
- **Retrograde & Direct Stations:** Exact stationary instants ($\dot{\lambda} = 0$) and longitudes (`stations`).
- **Topocentric Rise, Set & Meridian Transits:** WGS84 geodetic observer, diurnal parallax, apparent solar/lunar semi-diameter (upper limb vs disc center), and Bennett/Saemundsson atmospheric refraction (`rise_set_transit`).
- **Global & Local Solar and Lunar Eclipses:** Full **Besselian elements** on the WGS84 ellipsoid classifying `Total`, `Annular`, `Hybrid`, `Partial`, and `Penumbral` eclipses worldwide plus local site visibility, magnitude, maximum JD, and solar/lunar altitude (`solar_eclipses`, `lunar_eclipses`, `local_eclipse`).

---

## Architecture

```mermaid
flowchart TD
    NASA["NASA JPL DE440 / DE441 (.bsp / ASCII)<br/>+ JPL Horizons Vectors"] --> PACKER["malik-eph-packer<br/>SPICE DAF Parser + IAS15 1PN N-Body Propagator"]
    PACKER --> MEPH[".meph Binary Chebyshev Archives<br/>(Float64 or QuantizedI32 Cascade)"]
    MEPH --> FORMAT["malik-eph-format<br/>Zero-Alloc Clenshaw (pos, vel, acc)"]
    TIME["malik-eph-time<br/>Calendars (-4000..+4000), UTC/TAI/TT/TDB, ΔT, ERA/GAST"] --> ASTRO["malik-eph-astrometry<br/>USNO NOVAS Relativistic Pipeline<br/>Vondrák 2011 + IAU 2006/2000B + Nodes & Lilith"]
    FORMAT --> ASTRO
    TIME --> HOUSES["malik-eph-houses<br/>10 House Systems + Cusp/Angle Speeds"]
    ASTRO --> EVENTS["malik-eph-events<br/>Returns, Stations, Rise/Set & Besselian Eclipses"]
    ASTRO --> FACADE["malik-eph<br/>Immutable Send + Sync Rust Facade<br/>+ 64 3D Fixed Stars & 12 Ayanamsas"]
    HOUSES --> FACADE
    EVENTS --> FACADE
    FACADE --> FFI["malik-eph-ffi<br/>Panic-Safe C ABI (malik_eph.h + module.modulemap)"]
    FFI --> APPS["Swift / Xcode (.xcframework) • C/C++ • Python • Go • C# • Kotlin"]
```

| Crate | Safety | Responsibility |
| :--- | :---: | :--- |
| `malik-eph-core` | `#![forbid(unsafe_code)]` | Core types (`Body`, `HouseSystem`, `QualityFlag`, `JulianDate`, `Vec3`, `Mat3`) & IAU constants |
| `malik-eph-time` | `#![forbid(unsafe_code)]` | Proleptic Julian/Gregorian calendars (`−4000..+4000`), two-part `JulianDate`, `UTC/TAI/TT/TDB`, $\Delta T$, `ERA`/`GAST` |
| `malik-eph-format` | `#![forbid(unsafe_code)]` | `.meph` v1 binary Chebyshev container (`FNV-1a 64` checksum) & lock-free Clenshaw evaluator |
| `malik-eph-astrometry` | `#![forbid(unsafe_code)]` | Relativistic ICRS → apparent geocentric pipeline, Shapiro *cazimi* regularization, Vondrák 2011, Nodes & Lilith |
| `malik-eph-houses` | `#![forbid(unsafe_code)]` | 10 spherical-trigonometry house systems, analytical/central speeds & Arctic polar guards |
| `malik-eph-events` | `#![forbid(unsafe_code)]` | Exact returns/ingresses, retrograde stations, topocentric rise/set/transit & WGS84 Besselian eclipses |
| `malik-eph-packer` | `#![forbid(unsafe_code)]` | Offline NASA `.bsp` / ASCII DE reader, JPL Horizons client, `IAS15` propagator & `.meph` builder |
| `malik-eph` | `#![forbid(unsafe_code)]` | Ergonomic Rust `Ephemeris` facade (`Yoke`-backed zero-copy or owned cascades), 64 3D stars & 12 Ayanamsas |
| `malik-eph-ffi` | Audited `extern "C"` | Panic-safe C ABI (`cdylib` + `staticlib`), `include/malik_eph.h` & `include/module.modulemap` |

---

## Data Packs (`.meph`) & Packer CLI

Just like legacy libraries load `.se1` files from an `ephe/` folder, **Malik-Eph** reads compact, checksummed (`FNV-1a 64`) **`.meph`** Chebyshev archives. Because `Ephemeris::from_paths` and `malik_eph_open_paths` support **priority cascades**, you can bundle a tiny modern pack inside your mobile app and optionally attach the full 8,000-year historical pack on desktop or on demand:

| Pack Profile | NASA Source Kernel | Epoch Coverage | Measured `.meph` Size (`QuantizedI32`, 17 bodies) | Recommended Use |
| :--- | :--- | :---: | :---: | :--- |
| **Compact Modern** | `de440s.bsp` (31 MB raw) + Horizons | **1849 – 2150 CE** (300 yrs) | **20.3 MB** | App Store iOS / iPadOS / Web / Mobile apps |
| **Extended 11-Century** | `de440.bsp` (114 MB raw) + Horizons/IAS15 | **1550 – 2650 CE** (1,100 yrs) | **74.4 MB** | macOS / Windows / Desktop commercial apps |
| **Full Historical** | `de441_part-1/2.bsp` (3.1 GB raw) + IAS15 | **4000 BCE – 4000 CE** (8,000 yrs) | **541 MB** | Historical research, servers & on-demand pack |

The 17 bodies are the Sun, Moon, eight planets and Pluto (stored with the Earth-Moon barycenter), Chiron, Pholus, Ceres, Pallas, Juno and Vesta. Lunar nodes and Lilith are derived from the Moon. The packs are not stored in this repository: build them as shown below.

> **Note:** Calendar conversions (`julday` / `revjul`), sidereal time (`sidereal_time`), obliquity and nutation (`obliquity_nutation_ut`), equatorial ↔ ecliptic rotation (`cotrans`), all **10 house systems** (`houses` / `houses_armc`), and **mean sidereal Ayanamsas** (`mean_ayanamsa_tt`) are purely analytical and require **no `.meph` file at all**.

### Generating `.meph` Archives with `malik-eph-packer`

Download public-domain NASA kernels from [`naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/`](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/) and run `malik-eph-packer`:

```bash
# 0. Optional: minor-body tables from NASA JPL Horizons (1600-2500 CE, about one minute, 75 MB).
#    Without --horizons-dir the pack holds the Sun, Moon and planets only.
cargo run --release -p malik-eph-packer -- fetch-horizons --out-dir data/raw/horizons

# 1. Compact modern pack for mobile apps (1849-2150 CE)
cargo run --release -p malik-eph-packer -- build-pack \
  --spk /path/to/de440s.bsp \
  --horizons-dir data/raw/horizons \
  --output dist/malik_de440s_1849_2150.meph

# 2. Extended pack (1550-2650 CE)
cargo run --release -p malik-eph-packer -- build-pack \
  --spk /path/to/de440.bsp \
  --horizons-dir data/raw/horizons \
  --output dist/malik_de440_1550_2650.meph

# 3. Full 8,000-year historical pack (-4000 to +4000) from DE441
cargo run --release -p malik-eph-packer -- build-pack \
  --spk /path/to/de441_part-1.bsp \
  --spk /path/to/de441_part-2.bsp \
  --horizons-dir data/raw/horizons \
  --start-year -4000 --end-year 4000 \
  --output dist/malik_de441_full_-4000_4000.meph

# 4. Check any finished pack against 4,860 apparent places and 5,206 vectors of NASA JPL Horizons
cargo run --release -p malik-eph-packer -- validate-de440s --pack dist/malik_de440s_1849_2150.meph
```

Tables are matched by file name (`chiron*`, `pholus*`, `ceres*`, `pallas*`, `juno*`, `vesta*`); `build-pack` reports any that is missing. Their step matters: the default 4 days keeps interpolation errors below 0.001", whereas 16-day tables degrade Juno to 0.07".

### Measured Accuracy

Largest differences from NASA JPL Horizons, measured with step 4 on the quantized packs themselves:

| Pack | Common to all bodies | Sun and planets, after removing it | Moon, after removing it | Chiron and asteroids, after removing it |
| :--- | :---: | :---: | :---: | :---: |
| DE440s, 1849-2150 | 0.37" | 0.001" | 0.009" | 0.001" |
| DE440, 1550-2650 | 2.1" | 0.017" (†) | 0.22" | 0.017" (†) |
| DE441, −4000 to +4000 (checked −3000 to +3000) | 10.9" | 0.0003" | 0.0004" | 0.0005" |

(†) Mostly an artefact of the adjustment, which includes the Moon: the barycentric vectors of the Sun and planets agree with Horizons to 6e-11 AU (about 8 m) in all three packs.


- **"Common to all bodies"** is a rigid rotation of the frame of date, not an error of any particular body: Horizons uses the IAU 1976/1980 precession-nutation, corrected with observed Earth orientation where available, while Malik-Eph uses IAU 2006/2000B. It is about 0.05" for 1962-2027 and grows by roughly 0.3" per century outside. A direct, unadjusted comparison with Horizons shows this difference.
- **"After removing it"** is what remains for each body: the error of the ephemeris, the light-time, deflection and aberration, and the archive encoding.
- **Moon.** Horizons follows DE441. DE440 and DE441 model the lunar core differently and drift apart away from the present; a 1550-2650 pack built from DE441 instead of DE440 agrees with Horizons to 0.0003".
- **Not covered by these figures:** Pholus, absent from the bundled fixture (20 separate dates, 1811-2099, agree with Horizons as closely as the other bodies); minor bodies outside 1600-2500 CE (IAS15 integration, flagged through `quality`), and civil dates in antiquity, where the uncertainty of ΔT dominates.

---

## Quickstart: Rust

Add `malik-eph` to your `Cargo.toml`:

```toml
[dependencies]
malik-eph = { git = "https://github.com/eduardoddddddd/Malik-Eph" }
```

```rust,no_run
use std::sync::Arc;
use malik_eph::{
    Ayanamsa, Body, CalendarDate, CalendarMode, CoordFrame, Ephemeris, FixedStar,
    HouseSystem, Observer,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Load one pack or a priority cascade (Send + Sync: share freely via Arc across threads!)
    let eph = Arc::new(Ephemeris::from_path("dist/malik_de440_1550_2650.meph")?);

    // 1. Civil UTC/UT1 date -> two-part Julian Date (1990-05-15 14:30 UT)
    let date = CalendarDate::new(1990, 5, 15, 14.5 / 24.0);
    let ut = eph.julday(date, CalendarMode::Auto)?;

    // 2. Planetary, nodal, Lilith & Chiron apparent tropical positions
    for body in [
        Body::Sun, Body::Moon, Body::Mercury, Body::Venus, Body::Mars,
        Body::Jupiter, Body::Saturn, Body::Uranus, Body::Neptune, Body::Pluto,
        Body::TrueNode, Body::MeanLilith, Body::Chiron, Body::Ceres,
    ] {
        let pos = eph.calc_ut(body, ut, CoordFrame::EclipticTropicalOfDate)?;
        let retro = if pos.lon_speed_deg_per_day < 0.0 { "R" } else { "D" };
        println!("{body:?}: {:.4}° ({retro}, {:.4}°/day)", pos.lon_deg, pos.lon_speed_deg_per_day);
    }

    // 3. 10 House systems (Madrid: 40.4168° N, -3.7038° E, Placidus)
    let houses = eph.houses(ut, 40.4168, -3.7038, HouseSystem::Placidus)?;
    println!("ASC: {:.4}° | MC: {:.4}° | House 1..12: {:?}", houses.asc, houses.mc, houses.cusps);

    // 4. Fixed star (Regulus) & Sidereal Ayanamsa (Lahiri)
    let regulus = FixedStar::by_name("Regulus").unwrap();
    let star_pos = eph.star_ut(regulus, ut, CoordFrame::EclipticTropicalOfDate)?;
    let lahiri = eph.ayanamsa_ut(Ayanamsa::Lahiri, ut)?;
    println!("Regulus tropical: {:.4}° | Lahiri sidereal: {:.4}°",
             star_pos.lon_deg, (star_pos.lon_deg - lahiri).rem_euclid(360.0));

    // 5. Exact Solar Return & Local Eclipse check
    let natal_sun = eph.calc_ut(Body::Sun, ut, CoordFrame::EclipticTropicalOfDate)?.lon_deg;
    let sr_start = eph.julday(CalendarDate::new(2026, 5, 14, 0.0), CalendarMode::Gregorian)?;
    let sr_end   = eph.julday(CalendarDate::new(2026, 5, 17, 0.0), CalendarMode::Gregorian)?;
    if let Some(jd_sr) = eph.solcross_ut(natal_sun, sr_start, sr_end)? {
        println!("2026 Exact Solar Return JD(UT): {:.6}", jd_sr.as_f64());
    }

    let madrid = Observer { geolat_deg: 40.4168, geolon_deg: -3.7038, height_m: 667.0 };
    let aug_2026 = eph.julday(CalendarDate::new(2026, 8, 12, 18.0 / 24.0), CalendarMode::Gregorian)?;
    if let Some(ecl) = eph.local_eclipse(aug_2026, madrid)? {
        println!("Aug 2026 Solar Eclipse in Madrid: visible={}, mag={:.3}", ecl.visible, ecl.magnitude);
    }
    Ok(())
}
```

---

## Integrating into macOS, iOS & iPadOS (Xcode / Swift)

`malik-eph-ffi` ships with [`crates/malik-eph-ffi/include/malik_eph.h`](crates/malik-eph-ffi/include/malik_eph.h) and [`crates/malik-eph-ffi/include/module.modulemap`](crates/malik-eph-ffi/include/module.modulemap), exposing a clean Clang module **`import MalikEph`** directly to Swift with **zero Objective-C bridging headers**.

### Step 1 — Build `MalikEph.xcframework` on your Mac

Run the included one-command builder script on macOS:

```bash
./scripts/build-xcframework.sh
```

This compiles `libmalik_eph_ffi.a` in `--release` mode for macOS (`arm64` + `x86_64`), iOS (`arm64`), and iOS Simulator (`arm64` + `x86_64`), outputting **`dist/MalikEph.xcframework`**.

### Step 2 — Add to Xcode, XcodeGen (`project.yml`), or Swift Package Manager

- **Swift Package (`Package.swift`):**
  ```swift
  .binaryTarget(
      name: "MalikEph",
      path: "Vendor/MalikEph.xcframework"
  )
  ```
- **XcodeGen (`project.yml`):**
  ```yaml
  targets:
    YourAstroApp:
      dependencies:
        - framework: Vendor/MalikEph.xcframework
          embed: false # staticlib inside xcframework links directly into your app binary
      resources:
        - path: Resources/malik_de440_1550_2650.meph
  ```
- **App Sandbox Safe:** Because `Malik-Eph` links statically and reads `.meph` directly from `Bundle.main.url(forResource:withExtension:)` (or memory via `malik_eph_open_bytes`), it passes **Apple App Store & App Sandbox review** on macOS, iOS, and iPadOS out of the box.

### Step 3 — Call `MalikEph` from Swift (Lock-Free!)

Unlike `CSwissEph` (which required a global `NSRecursiveLock` on Apple platforms), a `MalikEphHandle` is **100% immutable and thread-safe** — open it once at app startup and query it concurrently from Swift `TaskGroup`s, `DispatchQueue.concurrentPerform`, or SwiftUI background actors:

```swift
import Foundation
import MalikEph

public final class EphemerisEngine: @unchecked Sendable {
    private let handle: OpaquePointer

    public init(bundleResource name: String = "malik_de440_1550_2650") throws {
        guard let url = Bundle.main.url(forResource: name, withExtension: "meph") else {
            throw NSError(domain: "MalikEph", code: -7,
                          userInfo: [NSLocalizedDescriptionKey: "Missing \(name).meph in bundle"])
        }
        var out: OpaquePointer?
        var errBuf = [CChar](repeating: 0, count: 256)
        let rc = url.path.withCString { cPath -> Int32 in
            var paths: [UnsafePointer<CChar>?] = [cPath]
            return malik_eph_open_paths(&paths, 1, &out, &errBuf, errBuf.count)
        }
        guard rc == MALIK_OK, let h = out else {
            throw NSError(domain: "MalikEph", code: Int(rc),
                          userInfo: [NSLocalizedDescriptionKey: String(cString: errBuf)])
        }
        self.handle = h
    }

    deinit {
        malik_eph_close(handle, nil, 0)
    }

    /// Split a Double JD into two-part MalikJd (preserving sub-millisecond fractional precision).
    @inline(__always)
    public static func splitJD(_ jd: Double) -> MalikJd {
        let hi = jd.rounded(.down)
        return MalikJd(high: hi, low: jd - hi)
    }

    public func planetTropical(body: Int32, jdUT: Double) throws -> MalikPosition {
        var pos = MalikPosition()
        var errBuf = [CChar](repeating: 0, count: 256)
        let rc = malik_eph_calc_ut(handle, body, Self.splitJD(jdUT), Int32(MALIK_TROPICAL),
                                   &pos, &errBuf, errBuf.count)
        guard rc == MALIK_OK else {
            throw NSError(domain: "MalikEph", code: Int(rc),
                          userInfo: [NSLocalizedDescriptionKey: String(cString: errBuf)])
        }
        return pos
    }

    public static func houses(jdUT: Double, lat: Double, lon: Double,
                              system: Character = "P") throws -> MalikHouses {
        var h = MalikHouses()
        var errBuf = [CChar](repeating: 0, count: 256)
        let code = Int32(system.asciiValue ?? UInt8(ascii: "P"))
        let rc = malik_eph_houses(splitJD(jdUT), lat, lon, code, &h, &errBuf, errBuf.count)
        guard rc == MALIK_OK else {
            throw NSError(domain: "MalikEph", code: Int(rc),
                          userInfo: [NSLocalizedDescriptionKey: String(cString: errBuf)])
        }
        return h
    }
}
```

---

## Integrating from C / C++ / Python / Windows / Go

Build the shared (`.dll` / `.dylib` / `.so`) and static (`.lib` / `.a`) libraries for your host OS:

```bash
cargo build --release -p malik-eph-ffi
```

- **Header:** [`crates/malik-eph-ffi/include/malik_eph.h`](crates/malik-eph-ffi/include/malik_eph.h)
- **Windows:** `target/release/malik_eph_ffi.dll` (+ import library `malik_eph_ffi.dll.lib` or static `malik_eph_ffi.lib`)
- **Linux:** `target/release/libmalik_eph_ffi.so` / `libmalik_eph_ffi.a`
- **macOS:** `target/release/libmalik_eph_ffi.dylib` / `libmalik_eph_ffi.a`

### Python (`ctypes` example — zero dependencies)

```python
import ctypes

lib = ctypes.CDLL("./target/release/malik_eph_ffi.dll")  # or libmalik_eph_ffi.dylib / .so

class MalikJd(ctypes.Structure):
    _fields_ = [("high", ctypes.c_double), ("low", ctypes.c_double)]

class MalikPosition(ctypes.Structure):
    _fields_ = [
        ("lon_deg", ctypes.c_double),
        ("lat_deg", ctypes.c_double),
        ("distance_au", ctypes.c_double),
        ("lon_speed_deg_per_day", ctypes.c_double),
        ("lat_speed_deg_per_day", ctypes.c_double),
        ("dist_speed_au_per_day", ctypes.c_double),
        ("quality", ctypes.c_int32),
    ]

handle = ctypes.c_void_p()
path = ctypes.c_char_p(b"dist/malik_de440_1550_2650.meph")
paths = (ctypes.c_char_p * 1)(path)
assert lib.malik_eph_open_paths(paths, 1, ctypes.byref(handle), None, 0) == 0

pos = MalikPosition()
assert lib.malik_eph_calc_ut(handle, 0, MalikJd(2451545.0, 0.0), 0, ctypes.byref(pos), None, 0) == 0
print(f"Sun @ J2000 UT: {pos.lon_deg:.6f}° ({pos.lon_speed_deg_per_day:.6f}°/day)")
lib.malik_eph_close(handle, None, 0)
```

---

## Drop-In Migration Guide from Swiss Ephemeris (`swe_*` → `malik_eph_*`)

Body IDs `0..20` (`MALIK_SUN = 0` through `MALIK_VESTA = 20`, including `MALIK_MEAN_NODE = 10`, `MALIK_TRUE_NODE = 11`, `MALIK_MEAN_LILITH = 12`, `MALIK_OSCULATING_LILITH = 13`, `MALIK_CHIRON = 15`) and house system ASCII codes (`'P'`, `'K'`, `'O'`, `'R'`, `'C'`, `'E'`, `'W'`, `'B'`, `'M'`, `'T'`) are intentionally aligned with standard astrological conventions so migrating an existing facade (such as `SwissEphemerisAccess.swift`) takes minutes:

| Legacy `CSwissEph` Call | `Malik-Eph` C / Swift Replacement | Key Improvements & Notes |
| :--- | :--- | :--- |
| `swe_set_ephe_path(dir)` | `malik_eph_open_paths(paths, n, &h, ...)` | Returns an immutable, thread-safe `MalikEphHandle*` (remove global locks!) |
| `swe_close()` | `malik_eph_close(h, ...)` | Releases handle cleanly |
| `swe_julday(y, m, d, hr, cal)` | `malik_eph_julday(MalikDate{y, m, d, hr/24.0}, mode, &jd, ...)` | Returns two-part `MalikJd { high, low }`; `MALIK_AUTO` auto-switches at `1582-10-15` |
| `swe_revjul(jd, cal, ...)` | `malik_eph_revjul(jd, mode, &date, ...)` | Exact inverse calendar conversion across `−4000..+4000` |
| `swe_calc_ut(jd, body, SEFLG_SWIEPH\|SEFLG_SPEED, xx, err)` | `malik_eph_calc_ut(h, body, jd, MALIK_TROPICAL, &pos, ...)` | Speeds are **always** computed; pass `MALIK_EQUATORIAL` for `SEFLG_EQUATORIAL` |
| `swe_fixstar2_ut(name, jd, flags, xx, err)` | `malik_eph_star_hip(name, &hip, ...)` + `malik_eph_star_ut(h, hip, jd, frame, &pos, ...)` | 3D 6-parameter space motion + relativistic aberration |
| `swe_get_ayanamsa_ut(jd)` | `malik_eph_ayanamsa_ut(h, MALIK_AYA_LAHIRI, jd, &aya, ...)` | Supports 12 Ayanamsas (`mean` & `apparent`) |
| `swe_sidtime(jd)` | `malik_eph_sidereal_time(jd, &gast_deg, ...)` | Note: returns **degrees** `[0, 360)` (divide by `15.0` if your caller expects hours) |
| `swe_calc_ut(jd, SE_ECL_NUT, 0, xx, err)` | `malik_eph_obliquity_nutation_ut(jd, &o, ...)` | `xx[0..3]` = `o.true_obliquity_deg`, `o.mean_obliquity_deg`, `o.nutation_longitude_deg`, `o.nutation_obliquity_deg`; needs no handle |
| `swe_cotrans(in, out, eps)` | `malik_eph_cotrans(lon, lat, eps, &dir, ...)` | Same sign: `-eps` ecliptic → equatorial, `+eps` equatorial → ecliptic; the distance is unchanged and not passed |
| `swe_sidtime0(jd, eps, nut)` | `malik_eph_sidereal_time(jd, &gast_deg, ...)` | Obliquity and nutation of date are computed internally; returns degrees |
| `swe_houses_ex2(jd, 0, lat, lon, sys, cusps, ascmc, ...)` | `malik_eph_houses(jd, lat, lon, sys, &houses, ...)` | **0-indexed** `houses.cusps[0..11]` = Houses `1..12` (legacy `cusps[1..12]` had dummy `cusps[0]`) |
| `swe_houses_armc_ex2(armc, lat, eps, sys, ...)` | `malik_eph_houses_armc(armc, lat, eps, sys, &houses, ...)` | Same `MalikHouses` struct (`asc`, `mc`, `armc`, `vertex`, `equasc` + speeds) |
| `swe_solcross_ut(lon, jd0, 0, err)` | `malik_eph_solcross_ut(h, lon, jd0, jd_end, &jd_hit, ...)` | Explicit `[start, end]` search window (e.g. `[jd0, jd0 + 370.0]`) |
| `swe_mooncross_ut(lon, jd0, 0, err)` | `malik_eph_mooncross_ut(h, lon, jd0, jd_end, &jd_hit, ...)` | Explicit `[start, end]` search window (e.g. `[jd0, jd0 + 30.0]`) |
| `swe_rise_trans(jd, body, ..., geopos, atpress, attemp, &tret, err)` | `malik_eph_rise_set_transit(h, body, start, end, site, opts, events, cap, &n, ...)` | Note: `MalikObserver` takes `{ lat_deg, lon_deg, height_m }` (legacy `geopos` was `[lon, lat, h]`) |
| `swe_sol_eclipse_when_glob` / `swe_lun_eclipse_when` | `malik_eph_solar_eclipses` / `malik_eph_lunar_eclipses` | Returns all global eclipses in `[start, end]` with full Besselian elements |
| `swe_sol_eclipse_how` / `swe_lun_eclipse_how` | `malik_eph_local_eclipse(h, jd_near, site, &local, ...)` | Unified WGS84 local circumstances (`visible`, `kind`, `jd_max`, `magnitude`, `altitude_deg`) |

---

## Scientific Standards & Clean-Room Provenance

`Malik-Eph` was engineered under a strict **Clean-Room Constitution**: no AGPL/GPL source file was ever consulted, translated, or copied. Every algorithm derives directly from public-domain institutional releases and peer-reviewed astronomical literature:

- **Planetary & Lunar Ephemerides:** Park, R. S., Folkner, W. M., Williams, J. G., & Boggs, D. H. (2021), *The JPL Planetary and Lunar Ephemerides DE440 and DE441*, *The Astronomical Journal*, 161(3), 105 (Public-domain NASA NAIF SPICE `.bsp` & ASCII kernels).
- **Small-Body Horizons & N-Body Integration:** NASA JPL Solar System Dynamics (`ssd.jpl.nasa.gov/api/horizons.api`, public domain); Rein, H., & Spiegel, D. S. (2015), *IAS15: a fast, adaptive, high-order integrator for gravitational dynamics, accurate to machine precision over a billion orbits*, *MNRAS*, 446(2), 1424–1437, coupled with 1PN solar Schwarzschild relativistic acceleration. Validated to **`0.003" – 0.07"`** against independent 50-year NASA Horizons trajectories.
- **Relativistic Astrometric Reduction:** Kaplan, G. H., et al. (2011), *User's Guide to NOVAS Version C3.1*, US Naval Observatory Circular 180 (public domain) — iterative barycentric light-time, solar gravitational Shapiro deflection (with smooth solar-disc regularization for *cazimi* superior conjunctions), and special-relativistic Lorentz aberration.
- **Precession, Nutation & Earth Rotation:** Capitaine, N., Wallace, P. T., & Chapront, J. (2003), *P03* IAU 2006 precession; Vondrák, J., Capitaine, N., & Wallace, P. (2011), *New precession expressions, valid for long time intervals*, *A&A*, 534, A22; McCarthy, D. D., & Luzum, B. J. (2003), IAU 2000B nutation; IAU 2006 Earth Rotation Angle (`ERA`) & `GAST`.
- **Time Scales & $\Delta T$:** Fairhead, L., & Bretagnon, P. (1990), `TT − TDB`; IERS Bulletin C & `finals2000A` (`1972–present`); Stephenson, F. R., Morrison, L. V., & Hohenkerk, C. Y. (2016/2021), *Measurement of the Earth's rotation: 720 BC to AD 2015*, *Proc. R. Soc. A*, 472, 20160404.
- **3D Stellar Propagation:** names, HIP numbers and J2000 directions from the IAU Working Group on Star Names (WGSN); proper motions, parallaxes and radial velocities compiled from several published measurements, including the Hipparcos New Reduction (van Leeuwen, F., 2007, *A&A*, 474, 653), as referenced star by star in [`STARS.md`](crates/malik-eph/STARS.md); Butkevich, A. G., & Lindegren, L. (2014), *Rigorous treatment of barycentric stellar motion*, *A&A*, 570, A62.
- **Eclipse Theory:** Chauvenet, W. (1891) & Explanatory Supplement to the Astronomical Almanac (3rd ed., Urban & Seidelmann, 2013), Besselian fundamental plane geometry on the WGS84 reference ellipsoid.

---

## License

Licensed under either of:

- **Apache License, Version 2.0** ([`LICENSE-APACHE`](LICENSE-APACHE) or <http://www.apache.org/licenses/LICENSE-2.0>)
- **MIT License** ([`LICENSE-MIT`](LICENSE-MIT) or <http://opensource.org/licenses/MIT>)

at your option. Free for commercial, App Store, SaaS, academic, and open-source software worldwide.
