# Malik-Eph · v0.1

A clean-room Rust ephemeris for planetary positions, fixed stars, sidereal
longitudes, houses and event searches. The same engine is available through
a [C ABI](crates/malik-eph-ffi/include/malik_eph.h) with a Swift module map.

**64 named stars** · **12 sidereal origins** · **10 house systems** ·
**MIT OR Apache-2.0** for the code

## Run the examples

From the workspace root with stable Rust and a native linker installed, run

```sh
cargo run -p malik-eph --example stars
cargo run -p malik-eph --example sidereal
```

[stars.rs](examples/stars.rs) prints J2000 barycentric right ascension and
declination. [sidereal.rs](examples/sidereal.rs) converts a mean tropical
longitude of 12° under every convention. Both run offline with the embedded
catalogue and need no ephemeris file.

For geocentric apparent positions, supply a [`.meph` archive](crates/malik-eph-format)
covering J2000 with the Earth–Moon barycentre (EMB), geocentric Moon and Sun.

```sh
cargo run -p malik-eph --example stars -- /path/to/solar-system.meph
```

Planetary data are distributed separately. Coverage depends on the loaded
packs. A missing body or an out-of-range lookup returns an error.

## Rust

Add `malik-eph = { path = "crates/malik-eph" }` to your dependencies, adjusting
the path relative to your manifest. This example computes Regulus in the
apparent Lahiri zodiac at J2000 TT.

```rust
use malik_eph::{core::wrap_deg_360, Ayanamsa, CoordFrame, Ephemeris, FixedStar, JulianDate};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args_os().nth(1).ok_or("expected a .meph file")?;
    let eph = Ephemeris::from_path(path)?;
    let tt = JulianDate::new(2_451_545.0, 0.0);
    let star = FixedStar::by_name("Regulus").ok_or("unknown star")?;
    let p = eph.star_tt(star, tt, CoordFrame::EclipticTropicalOfDate)?;
    let offset = eph.ayanamsa_tt(Ayanamsa::Lahiri, tt)?;
    println!("{:.6}°", wrap_deg_360(p.lon_deg - offset));
    Ok(())
}
```

Use `FixedStar::by_hip(49669)` for a stable identifier or iterate
`FIXED_STARS`. For planets, use `calc_tt(Body::Mars, tt, frame)`. UT variants
take **UT1**. Give a Julian date as a whole day plus a separate fractional
part to preserve small intervals. Civil years use astronomical numbering
(year 0 is 1 BCE). Longitudes increase eastward.

| Quantity | Rust entry point | Data required |
|---|---|---|
| Barycentric ICRS vector in AU | `star.barycentric_icrs(tt)` | Embedded record |
| Geocentric astrometric RA/Dec | `eph.star_tt(star, tt, CoordFrame::Icrs)` | EMB and Moon |
| Apparent equatorial or tropical angles | `eph.star_tt`, `eph.star_ut` | EMB, Moon and Sun |
| Mean ayanamsa | `mode.mean_deg(tt)` | None beyond embedded data |
| Apparent ayanamsa | `eph.ayanamsa_tt`, `eph.ayanamsa_ut` | Stellar origins need EMB, Moon and Sun |

## Sidereal conventions

Subtract the offset from a tropical longitude of the **same date and kind**
and reduce modulo 360°. Use a mean offset for mean coordinates and the
apparent offset for true-of-date longitudes. The latter includes nutation
in longitude. Stellar origins track the actual projected direction, including
annual effects in the apparent calculation. Greenwich apparent sidereal time
(`sidereal_time`) measures Earth's rotation and serves a different purpose.

Several traditions have multiple published definitions. These are the
v0.1 choices, with degrees rounded only for the last column. J1900 is
JD 2415020.0 TT. Fixed origins follow the moving equinox projected onto the
reference ecliptic. IDs are local to the Malik-Eph ABI.

| ID | Convention | Reference | Mean at J2000 |
|---:|---|---|---:|
| 0 | Fagan–Bradley | 24°02′31.36″ at JD 2433282.5 | 24.740412° |
| 1 | Lahiri | Indian Astronomical Ephemeris, 23°51′25.53″ at J2000 | 23.857092° |
| 2 | Raman | 21°00′52″ at J1900 | 22.411025° |
| 3 | Krishnamurti (KP) | 22°21′50″ at J1900 | 23.760470° |
| 4 | Yukteshwar | 21°04′56″ at J1900 | 22.478803° |
| 5 | De Luce | 26°24′47″ at J1900 | 27.809636° |
| 6 | Hipparcos (Hipparchus) | Mercier, −9°20′ at JD 1674484 | 20.247790° |
| 7 | Galactic Center | Sgr A* at 240° | 26.851732° |
| 8 | True Pushya | δ Cancri (HIP 42911) at 106° | 22.721993° |
| 9 | J2000 | Zero at JD 2451545.0 | 0.000000° |
| 10 | B1950 | Zero at JD 2433282.42345905 | 0.698370° |
| 11 | Usha–Shashi | 18°39′39.46″ at J1900 | 20.057542° |

For historical background see [Ayanamshas in Sidereal Astrology](https://www.astro.com/astrology/in_ayanamsha_e.htm).
These offsets specify conventions. A different epoch, rounding rule, reference
plane or precession model can change the result.

## C and Swift

Build the library with `cargo build -p malik-eph-ffi`. The [header](crates/malik-eph-ffi/include/malik_eph.h)
defines the status codes, structures, units and ownership rules. The
[module map](crates/malik-eph-ffi/include/module.modulemap) exposes the same
functions to Swift. [C](examples/sidereal.c) and [Swift](examples/sidereal.swift)
examples both print HIP 49669 and the mean Lahiri offset without a pack.

On Windows with Clang, Swift and the MSVC linker, run from PowerShell

```powershell
$inc = "crates/malik-eph-ffi/include"
$lib = "target/debug/malik_eph_ffi.dll.lib"
clang -std=c11 -I $inc examples/sidereal.c $lib -o target/debug/ayan-c.exe
swiftc -module-cache-path target/swift-cache -I $inc examples/sidereal.swift $lib -o target/debug/ayan-swift.exe
.\target\debug\ayan-c.exe
.\target\debug\ayan-swift.exe
```

On Linux or macOS with the corresponding toolchains, link the native build

```sh
cc -std=c11 -Icrates/malik-eph-ffi/include examples/sidereal.c -Ltarget/debug -lmalik_eph_ffi -Wl,-rpath,"$PWD/target/debug" -o target/debug/ayan-c
swiftc -I crates/malik-eph-ffi/include examples/sidereal.swift -Ltarget/debug -lmalik_eph_ffi -Xlinker -rpath -Xlinker "$PWD/target/debug" -o target/debug/ayan-swift
./target/debug/ayan-c
./target/debug/ayan-swift
```

For apparent positions, open a handle with `malik_eph_open_paths` or
`malik_eph_open_bytes`, resolve a name with `malik_eph_star_hip`, then call
`malik_eph_star_tt` and `malik_eph_ayanamsa_tt`. Check each return code before
reading the output. Close the handle once all readers have finished.
See the [complete C client](crates/malik-eph-ffi/tests/client.c) and
[binding notes](crates/malik-eph-ffi/README.md).

## Precision and scope

* **Dates and frames.** TT drives orientation and TDB drives archive lookups.
  The UT1 conversion depends on historical ΔT. The shared reduction uses IAU
  frame bias, P03 precession within four centuries of J2000, a smooth transition
  to Vondrák, Capitaine & Wallace (2011) by five centuries and IAU 2000B
  nutation. The design interval is −4000 through +4000.
* **Stellar motion.** J2000 directions and parallaxes define 3D positions.
  Both proper-motion components and a Doppler radial velocity estimate define
  uniform space motion. The solver accounts for differential light time and
  perspective. Apparent frames include annual parallax, solar light deflection
  and relativistic aberration. The [data notes](crates/malik-eph/STARS.md)
  detail measurement sources and limitations, particularly for binaries.
* **Reported quantities.** Angles are in degrees and distances in AU. Rates
  are per day. Stellar angular rates use centred samples at ±0.0001 day,
  requiring archive margin. The range rate is differentiated analytically.
  Stellar quality is `Analytical`. Return precision is not a measurement
  uncertainty. A 1 mas/year proper-motion error alone accumulates to about
  6 arcseconds over 6000 years.
* **Verification.** Tests cover all 64 records at six epochs, including both
  ends of the interval, and isolate parallax and aberration using a synthetic
  observer. A separate first-order check uses [JPL Horizons state vectors](tests/fixtures/nasa_horizons_reference.json)
  at J2000 for the six example stars, with a 0.08″ tolerance. Other tests
  check a 2019 Lahiri reference within 0.3″ and the apparent Pushya
  alignment. These checks do not establish an absolute stellar error
  bound over eight millennia.

## Clean-room architecture

The implementation follows published scientific equations and standards.
Calculation crates forbid unsafe Rust. The FFI crate handles pointers, error
translation and ownership. An immutable archive can be shared across threads.
The catalogue is compiled into the facade, with no network or data generation
step at runtime.

| Workspace crate | Responsibility |
|---|---|
| `malik-eph-core` | Vectors, matrices, two-part dates, constants and errors |
| `malik-eph-time` | Calendars, time scales, ΔT, Earth rotation and GAST |
| `malik-eph-format` | Validated .meph readers and Chebyshev evaluation |
| `malik-eph-astrometry` | Earth reconstruction, relativistic reductions, frames and lunar points |
| `malik-eph-houses` | House systems, angles and speeds |
| `malik-eph-events` | Crossings, stations, rise/set, transits and eclipses |
| `malik-eph-packer` | Offline preparation of ephemeris packs |
| `malik-eph` | Rust facade, star catalogue, space motion and sidereal origins |
| `malik-eph-ffi` | C ABI, shared and static libraries, Swift module map |

## Verification

The full integration suite also needs a native C11 compiler.

```sh
cargo test -p malik-eph -p malik-eph-ffi --examples
cargo test -p malik-eph -p malik-eph-ffi
cargo clippy -p malik-eph -p malik-eph-ffi -- -D warnings
```

## License

The code is dual-licensed under [MIT](LICENSE-MIT) or
[Apache-2.0](LICENSE-APACHE), at your option. Preserve the
[stellar data credits](crates/malik-eph/STARS.md) when redistributing the
catalogue. External ephemeris packs have their own provenance and terms.
