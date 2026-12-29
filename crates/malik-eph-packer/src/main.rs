#![forbid(unsafe_code)]
//! `malik-eph-packer` command line.
//!
//! ```text
//! malik-eph-packer fetch-validation [--out tests/fixtures/nasa_horizons_validation.json]
//! malik-eph-packer validate-de440s  [--cache data/cache] [--fixture <json>] [--max-arcsec 0.02]
//! ```
//!
//! `fetch-validation` downloads the massive NASA JPL Horizons fixture (vectors + apparent
//! places of Sun, Moon, Mercury .. Pluto, Chiron, Ceres, Pallas, Juno and Vesta).
//! `validate-de440s` downloads the official NASA `de440s.bsp` into the cache (git-ignored),
//! re-packs it into `de440s.meph` and checks every apparent place of the fixture inside the
//! kernel span (equatorial and tropical ecliptic of date) against Horizons.

use std::path::{Path, PathBuf};
use std::process::ExitCode;

use malik_eph_core::Body;
use malik_eph_format::MephReader;
use malik_eph_packer::constants::body_name;
use malik_eph_packer::reference::verify_pack;
use malik_eph_packer::validation::{
    compare_apparent, de440s, fetch_validation_fixture, frame_fits, summarize, ValidationFixture,
    APPARENT_BODIES,
};
use malik_eph_packer::{PackerError, Result};

const DEFAULT_FIXTURE: &str = "tests/fixtures/nasa_horizons_validation.json";

fn arg(args: &[String], name: &str) -> Option<String> {
    args.iter()
        .position(|a| a == name)
        .and_then(|i| args.get(i + 1).cloned())
}

fn fetch(args: &[String]) -> Result<()> {
    let out = PathBuf::from(arg(args, "--out").unwrap_or_else(|| DEFAULT_FIXTURE.into()));
    let fx = fetch_validation_fixture(|m| println!("{m}"))?;
    let json = serde_json::to_string(&fx).map_err(|e| PackerError::Parse(e.to_string()))?;
    if let Some(dir) = out.parent() {
        std::fs::create_dir_all(dir)?;
    }
    // One body record per line keeps the diff readable.
    let json = json.replace("},{\"body\"", "},\n{\"body\"");
    std::fs::write(&out, json + "\n")?;
    println!(
        "{}: {} vectors, {} apparent places",
        out.display(),
        fx.vector_count(),
        fx.apparent_count()
    );
    Ok(())
}

fn validate(args: &[String]) -> Result<bool> {
    let cache = PathBuf::from(arg(args, "--cache").unwrap_or_else(|| "data/cache".into()));
    let fixture = PathBuf::from(arg(args, "--fixture").unwrap_or_else(|| DEFAULT_FIXTURE.into()));
    let max_arcsec: f64 = arg(args, "--max-arcsec")
        .map(|s| s.parse().map_err(|_| PackerError::Argument(format!("--max-arcsec {s}"))))
        .transpose()?
        .unwrap_or(0.02);
    let bsp = cache.join("de440s.bsp");
    let size = de440s::download_if_missing(de440s::DE440S_URL, &bsp)?;
    println!("{} ({size} bytes)", bsp.display());
    let meph_path = cache.join("de440s.meph");
    let bytes = pack_cached(&bsp, &meph_path)?;
    let pack = MephReader::new(&bytes)?;
    let (lo, hi) = (pack.start_jd(), pack.end_jd());
    println!("{}: {} bytes, JD {lo} .. {hi}", meph_path.display(), bytes.len());

    let fx = ValidationFixture::load(&fixture)?;
    // Light-time margin: Pluto ≈ 0.3 d.
    let inside = |_: Body, jd: f64| jd > lo + 2.0 && jd < hi - 2.0;
    let checks = compare_apparent(&pack, &fx, &APPARENT_BODIES, inside);
    println!("\n1) Absolute apparent places of date vs Horizons (arcsec, diagnostic):");
    println!("{:<8} {:>6} {:>12} {:>12} {:>12}", "body", "n", "max RA/Dec", "max λ/β", "rms RA/Dec");
    for (body, n, eq, ecl, rms) in summarize(&checks) {
        println!("{:<8} {n:>6} {eq:>12.5} {ecl:>12.5} {rms:>12.5}", body_name(body));
    }
    let max_dist = checks.iter().map(|c| c.distance_rel).fold(0.0, f64::max);
    println!("{} places, max relative distance error {max_dist:.2e}", checks.len());

    let fits = frame_fits(&pack, &fx, &APPARENT_BODIES, 10, |jd| inside(Body::Sun, jd));
    let max_rot = fits.iter().map(|f| f.rotation_arcsec).fold(0.0, f64::max);
    println!(
        "\n2) Common frame-of-date rotation (IAU 2006/2000B + bias vs Horizons IAU 1976/1980 + EOP): \
         max {max_rot:.4}\""
    );
    println!("   Residuals after removing it, equatorial and tropical ecliptic of date (arcsec):");
    let mut ok = !fits.is_empty() && checks.len() >= 1000;
    for body in APPARENT_BODIES {
        let res: Vec<f64> = fits
            .iter()
            .flat_map(|f| f.residuals.iter().filter(|r| r.0 == body).map(|r| r.1))
            .collect();
        if res.is_empty() {
            continue;
        }
        let max = res.iter().copied().fold(0.0, f64::max);
        let flag = if max < max_arcsec { "" } else { "  <-- FAIL" };
        ok &= flag.is_empty();
        println!("   {:<8} {:>6} max {max:.5}{flag}", body_name(body), res.len());
    }

    let rows = verify_pack(&pack, &fx.as_reference_fixture());
    let max_ang = rows
        .iter()
        .map(|r| {
            let d = fx
                .record(r.body)
                .and_then(|rec| rec.vectors.iter().find(|v| v[0] == r.jd_tdb))
                .map_or(1.0, |v| (v[1] * v[1] + v[2] * v[2] + v[3] * v[3]).sqrt());
            (r.pos_err_au / d.max(1e-3), r.body, r.pos_err_au)
        })
        .fold((0.0, Body::Sun, 0.0), |a, b| if b.0 > a.0 { b } else { a });
    println!(
        "\n3) {} barycentric vectors (DE440s pack vs Horizons DE441): worst {:?} |dr| = {:.3e} AU",
        rows.len(),
        max_ang.1,
        max_ang.2
    );
    ok &= rows.len() >= 1000 && max_ang.2 < 1e-8;
    println!("{}", if ok { "PASS" } else { "FAIL" });
    Ok(ok)
}

/// Re-packs `bsp` into `meph` unless a pack newer than the kernel already exists.
fn pack_cached(bsp: &Path, meph: &Path) -> Result<Vec<u8>> {
    let fresh = match (std::fs::metadata(bsp), std::fs::metadata(meph)) {
        (Ok(b), Ok(m)) => match (b.modified(), m.modified()) {
            (Ok(tb), Ok(tm)) => tm >= tb,
            _ => false,
        },
        _ => false,
    };
    if fresh {
        return Ok(std::fs::read(meph)?);
    }
    let bytes = de440s::pack_spk(bsp)?;
    std::fs::write(meph, &bytes)?;
    Ok(bytes)
}

fn usage() {
    eprintln!(
        "usage:\n  malik-eph-packer fetch-validation [--out {DEFAULT_FIXTURE}]\n  \
         malik-eph-packer validate-de440s [--cache data/cache] [--fixture {DEFAULT_FIXTURE}] \
         [--max-arcsec 0.02]"
    );
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let result = match args.first().map(String::as_str) {
        Some("fetch-validation") => fetch(&args).map(|()| true),
        Some("validate-de440s") => validate(&args),
        _ => {
            usage();
            return ExitCode::from(2);
        }
    };
    match result {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::FAILURE,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}
