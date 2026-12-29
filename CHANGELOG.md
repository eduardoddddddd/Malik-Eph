# Changelog

## Unreleased

Fixes from an external audit of v0.1.0. No existing function changes its signature or its results.

### Fixed

- **`validate-de440s`** selected the row with the largest *relative* error and applied the
  absolute 1e-8 AU limit to that row only, so a larger absolute error of a distant body could go
  unnoticed. Every row is now held to the limit, and NaN fails. The `cargo test` suite already
  checked every row.
- **Minor-body accuracy of the packs.** Tables sampled every 16 days gave interpolation errors of
  up to 0.072" (Juno), 0.042" (Pallas) and 0.027" (Vesta). With 4-day tables every minor body
  in the test fixture agrees with NASA JPL Horizons to 0.001" in the 1849-2150 pack.
- **Pholus** was declared in the API but `build-pack` never loaded its table. It is now packed,
  and tables that are missing are reported instead of being skipped silently.
- **README:** the accuracy figure (0.0012") described a Float64 planetary pack after removing the
  frame rotation; it is replaced by measurements of the distributed packs. Also corrected: the
  checksum is FNV-1a 64 (not CRC32), the nutation is IAU 2000B (not 2000A), the origin of the
  stellar data, the pack sizes (the 8,000-year pack was an estimate; built and measured, it takes
  541 MB), and four stray `?` that kept the Rust quickstart from compiling.
- **`LICENSE-APACHE`** contained only the notice; it now holds the full Apache 2.0 text.

### Added

- `obliquity_nutation_ut` / `obliquity_nutation_tt` and `cotrans` in the Rust facade, exported to C as
  `malik_eph_obliquity_nutation_ut`, `malik_eph_obliquity_nutation_tt` and `malik_eph_cotrans`
  (equivalents of `SE_ECL_NUT` and `swe_cotrans`). The C ABI version stays at 1: additions only.
- `malik-eph-packer fetch-horizons` downloads the minor-body tables used by `build-pack`.
- `malik-eph-packer validate-de440s --pack <archive.meph>` checks a finished pack.
- The Rust snippet of the README is compiled by `cargo test`.

## 0.1.0 - 2026-12-29

First release.
