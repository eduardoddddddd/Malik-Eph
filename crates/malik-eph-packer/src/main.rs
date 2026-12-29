#![forbid(unsafe_code)]
//! `malik-eph-packer` command line.
//!
//! ```text
//! malik-eph-packer build-pack --spk <kernel.bsp> [--spk <part2.bsp>] [--horizons-dir <dir>]
//!                             [--start-year <yr> | --start-jd <jd>]
//!                             [--end-year <yr>   | --end-jd <jd>]
//!                             [--encoding quantized|float64] --output <archive.meph>
//! malik-eph-packer fetch-horizons   --out-dir <dir> [--step-days 4]
//! malik-eph-packer fetch-validation [--out tests/fixtures/nasa_horizons_validation.json]
//! malik-eph-packer validate-de440s  [--pack <archive.meph>] [--cache data/cache]
//!                                   [--fixture <json>] [--max-arcsec 0.02]
//! ```

use std::fs::File;
use std::io::BufReader;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use malik_eph_core::Body;
use malik_eph_format::{Encoding, MephReader};
use malik_eph_packer::constants::{
    body_name, EMRAT, JD_1600, JD_2500, JD_J2000, MINOR_BODIES, PLANETARY_BODIES,
};
use malik_eph_packer::horizons::{
    fetch_vectors, parse_vectors, write_vectors, TimeSpec, VectorsQuery, MAX_ROWS_PER_REQUEST,
};
use malik_eph_packer::pack::{
    fit_body, pack_planetary, propagate_minor_bodies, table_quality, write_meph, MinorBodyJob,
};
use malik_eph_packer::reference::{verify_pack, worst_absolute};
use malik_eph_packer::validation::{
    compare_apparent, de440s, fetch_validation_fixture, frame_fits, summarize, ValidationFixture,
    APPARENT_BODIES,
};
use malik_eph_packer::{PackerError, PlanetaryEphemeris, PosVel, Result, SpkFile, TabulatedStates};

/// Largest accepted position error of any barycentric vector (AU), about 1.5 km.
const MAX_VECTOR_AU: f64 = 1e-8;

const DEFAULT_FIXTURE: &str = "tests/fixtures/nasa_horizons_validation.json";

fn arg(args: &[String], name: &str) -> Option<String> {
    args.iter()
        .position(|a| a == name)
        .and_then(|i| args.get(i + 1).cloned())
}

fn args_multi(args: &[String], name: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut i = 0;
    while i + 1 < args.len() {
        if args[i] == name {
            out.push(args[i + 1].clone());
            i += 2;
        } else {
            i += 1;
        }
    }
    out
}

/// Cascade of one or more `.bsp` files (e.g. `de441_part-1.bsp` + `de441_part-2.bsp`).
struct SpkCascade {
    files: Vec<SpkFile<BufReader<File>>>,
}

impl SpkCascade {
    fn open(paths: &[PathBuf]) -> Result<Self> {
        if paths.is_empty() {
            return Err(PackerError::Argument(
                "build-pack requires at least one --spk <path.bsp>".into(),
            ));
        }
        let mut files = Vec::with_capacity(paths.len());
        for p in paths {
            let mut spk = SpkFile::open(p)?;
            spk.set_emrat(EMRAT);
            files.push(spk);
        }
        Ok(Self { files })
    }
}

impl PlanetaryEphemeris for SpkCascade {
    fn state(&mut self, body: Body, jd: f64) -> Result<PosVel> {
        let mut last_err = None;
        for f in &mut self.files {
            match f.state(body, jd) {
                Ok(s) => return Ok(s),
                Err(e) => last_err = Some(e),
            }
        }
        Err(last_err.unwrap_or(PackerError::Coverage {
            what: format!("{body:?}"),
            jd,
        }))
    }

    fn emrat(&self) -> f64 {
        EMRAT
    }

    fn coverage(&self, body: Body) -> Option<(f64, f64)> {
        self.files
            .iter()
            .filter_map(|f| f.coverage(body))
            .fold(None, |acc, (a, b)| match acc {
                None => Some((a, b)),
                Some((lo, hi)) => Some((lo.min(a), hi.max(b))),
            })
    }
}

/// Approximate January 1 00:00 TDB Julian Date for an astronomical year (`--start-year`/`--end-year`).
fn year_to_jd(year: f64) -> f64 {
    JD_J2000 - 0.5 + (year - 2000.0) * 365.25
}

fn load_horizons_tables(dir: &Path) -> Result<Vec<(Body, TabulatedStates)>> {
    let read_dir =
        std::fs::read_dir(dir).map_err(|e| PackerError::Io(format!("{}: {e}", dir.display())))?;
    let files: Vec<PathBuf> = read_dir
        .filter_map(|e| e.ok().map(|x| x.path()))
        .filter(|p| p.is_file())
        .collect();

    let mut out = Vec::new();
    for body in MINOR_BODIES {
        let prefix = body_name(body).to_ascii_lowercase();
        let Some(path) = files.iter().find(|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.to_ascii_lowercase().starts_with(&prefix))
        }) else {
            println!(
                "No Horizons table `{prefix}*` in {}: {body:?} left out",
                dir.display()
            );
            continue;
        };
        let txt = std::fs::read_to_string(path)
            .map_err(|e| PackerError::Io(format!("{}: {e}", path.display())))?;
        let rows = parse_vectors(&txt)?
            .into_iter()
            .map(|r| (r.jd_tdb, r.state))
            .collect();
        let table = TabulatedStates::new(rows)?;
        println!(
            "Loaded Horizons table for {:?} from {} ({} rows, JD {:.1}..{:.1})",
            body,
            path.display(),
            table.len(),
            table.span().0,
            table.span().1
        );
        out.push((body, table));
    }
    Ok(out)
}

fn build_pack(args: &[String]) -> Result<()> {
    let spk_paths: Vec<PathBuf> = args_multi(args, "--spk")
        .into_iter()
        .map(PathBuf::from)
        .collect();
    let out_path = PathBuf::from(
        arg(args, "--output")
            .or_else(|| arg(args, "--out"))
            .ok_or_else(|| PackerError::Argument("missing --output <path.meph>".into()))?,
    );
    let encoding = match arg(args, "--encoding").as_deref().unwrap_or("quantized") {
        "quantized" | "i32" => Encoding::QuantizedI32,
        "float64" | "f64" => Encoding::Float64,
        other => {
            return Err(PackerError::Argument(format!(
                "unknown --encoding `{other}` (expected `quantized` or `float64`)"
            )))
        }
    };

    let mut cascade = SpkCascade::open(&spk_paths)?;
    let (mut spk_lo, mut spk_hi) = (f64::NEG_INFINITY, f64::INFINITY);
    for b in PLANETARY_BODIES {
        let (a, z) = cascade.coverage(b).ok_or_else(|| PackerError::Coverage {
            what: format!("{b:?} in SPK inputs"),
            jd: 0.0,
        })?;
        spk_lo = spk_lo.max(a);
        spk_hi = spk_hi.min(z);
    }

    let parse_f64 = |flag: &str| -> Result<Option<f64>> {
        arg(args, flag)
            .map(|s| {
                s.parse::<f64>()
                    .map_err(|_| PackerError::Argument(format!("{flag} {s}")))
            })
            .transpose()
    };
    let req_lo = parse_f64("--start-jd")?
        .or_else(|| parse_f64("--start-year").ok().flatten().map(year_to_jd))
        .unwrap_or(spk_lo);
    let req_hi = parse_f64("--end-jd")?
        .or_else(|| parse_f64("--end-year").ok().flatten().map(year_to_jd))
        .unwrap_or(spk_hi);
    let lo = req_lo.max(spk_lo);
    let hi = req_hi.min(spk_hi);
    if !lo.is_finite() || !hi.is_finite() || hi <= lo {
        return Err(PackerError::Argument(format!(
            "empty effective packing window [{lo}, {hi}] (SPK common span is [{spk_lo}, {spk_hi}])"
        )));
    }

    println!(
        "Packing 11 planetary bodies over JD {lo:.2} .. {hi:.2} ({:.1} yrs, encoding={encoding:?})...",
        (hi - lo) / 365.25
    );
    let chunk_days = 36_525.0;
    let mut segs = pack_planetary(
        &mut cascade,
        &PLANETARY_BODIES,
        lo,
        hi,
        table_quality(),
        chunk_days,
    )?;

    if let Some(hdir) = arg(args, "--horizons-dir") {
        let tables = load_horizons_tables(Path::new(&hdir))?;
        if !tables.is_empty() {
            let all_inside_tables = tables
                .iter()
                .all(|(_, t)| lo >= t.span().0 && hi <= t.span().1);
            if all_inside_tables {
                println!("Window lies inside Horizons observational arc; fitting minor bodies directly...");
                for (body, table) in &tables {
                    let mut t = lo;
                    while t < hi {
                        let t1 = (t + chunk_days).min(hi);
                        segs.push(fit_body(
                            |jd| Ok(table.interpolate(jd)?.pos),
                            *body,
                            table_quality(),
                            t,
                            t1,
                        )?);
                        t = t1;
                    }
                }
            } else {
                // Propagate outside the Horizons observational arc using IAS15 1PN N-body integration.
                // Leave a 2-day safety margin inside SPK perturber bounds for IAS15 Radau nodes.
                let prop_lo = lo.max(spk_lo + 2.0);
                let prop_hi = hi.min(spk_hi - 2.0);
                let tbl_lo = tables
                    .iter()
                    .map(|(_, t)| t.span().0)
                    .fold(f64::NEG_INFINITY, f64::max);
                let tbl_hi = tables
                    .iter()
                    .map(|(_, t)| t.span().1)
                    .fold(f64::INFINITY, f64::min);
                let ja = tbl_lo.max(prop_lo);
                let jb = tbl_hi.min(prop_hi);
                let mut start_states = Vec::new();
                let mut end_states = Vec::new();
                for &b in &MINOR_BODIES {
                    if let Some((_, t)) = tables.iter().find(|(tb, _)| *tb == b) {
                        start_states.push((b, t.interpolate(ja)?));
                        end_states.push((b, t.interpolate(jb)?));
                    }
                }
                println!(
                    "Propagating {} minor bodies with IAS15 1PN over JD {prop_lo:.2} .. {prop_hi:.2} (anchors {ja:.1}, {jb:.1})...",
                    start_states.len()
                );
                let job = MinorBodyJob {
                    anchor_start: (ja, start_states),
                    anchor_end: (jb, end_states),
                    observational: tables,
                    window: (prop_lo, prop_hi),
                    chunk_days,
                };
                segs.extend(propagate_minor_bodies(&mut cascade, &job)?);
            }
        }
    }

    let bytes = write_meph(&segs, EMRAT, encoding)?;
    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    std::fs::write(&out_path, &bytes)?;
    let reader = MephReader::new(&bytes)?;
    println!(
        "Wrote {} ({:.2} MB, {} segments, JD {:.2} .. {:.2})",
        out_path.display(),
        bytes.len() as f64 / (1024.0 * 1024.0),
        reader.segments().len(),
        reader.start_jd(),
        reader.end_jd()
    );
    Ok(())
}

/// Downloads the minor-body tables read by `build-pack --horizons-dir` (JPL arc 1600..2500).
fn fetch_horizons(args: &[String]) -> Result<()> {
    let dir = PathBuf::from(
        arg(args, "--out-dir")
            .ok_or_else(|| PackerError::Argument("missing --out-dir <dir>".into()))?,
    );
    let step = arg(args, "--step-days").map_or(Ok(4), |s| {
        s.parse::<u32>()
            .ok()
            .filter(|d| (1..=32).contains(d))
            .ok_or_else(|| PackerError::Argument(format!("--step-days {s} (expected 1..=32)")))
    })?;
    std::fs::create_dir_all(&dir)?;
    // Horizons serves one request at a time per client, so the tables are fetched in series.
    for body in MINOR_BODIES {
        let mut rows = Vec::new();
        let mut start = JD_1600;
        while start < JD_2500 {
            let stop = (start + f64::from(step) * (MAX_ROWS_PER_REQUEST - 1) as f64).min(JD_2500);
            let time = TimeSpec::Range {
                start,
                stop,
                step_days: f64::from(step),
            };
            rows.extend(fetch_vectors(&VectorsQuery::for_body(body, time)?)?);
            start = stop;
        }
        // The arc is rarely a multiple of the step: close it with its exact end.
        if rows.last().is_some_and(|r| r.jd_tdb < JD_2500) {
            let time = TimeSpec::List(vec![JD_2500]);
            rows.extend(fetch_vectors(&VectorsQuery::for_body(body, time)?)?);
        }
        rows.dedup_by(|a, b| a.jd_tdb == b.jd_tdb);
        let name = body_name(body).to_ascii_lowercase();
        let path = dir.join(format!("{name}_1600_2500_{step}d.txt"));
        std::fs::write(&path, write_vectors(body, &rows))?;
        println!("{}: {} rows", path.display(), rows.len());
    }
    Ok(())
}

fn fetch(args: &[String]) -> Result<()> {
    let out = PathBuf::from(arg(args, "--out").unwrap_or_else(|| DEFAULT_FIXTURE.into()));
    let fx = fetch_validation_fixture(|m| println!("{m}"))?;
    let json = serde_json::to_string(&fx).map_err(|e| PackerError::Parse(e.to_string()))?;
    if let Some(dir) = out.parent() {
        std::fs::create_dir_all(dir)?;
    }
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
        .map(|s| {
            s.parse()
                .map_err(|_| PackerError::Argument(format!("--max-arcsec {s}")))
        })
        .transpose()?
        .unwrap_or(0.02);
    // Either an archive ready for distribution or a fresh Float64 re-pack of de440s.bsp.
    let (meph_path, bytes) = if let Some(p) = arg(args, "--pack").map(PathBuf::from) {
        let bytes =
            std::fs::read(&p).map_err(|e| PackerError::Io(format!("{}: {e}", p.display())))?;
        (p, bytes)
    } else {
        let bsp = cache.join("de440s.bsp");
        let size = de440s::download_if_missing(de440s::DE440S_URL, &bsp)?;
        println!("{} ({size} bytes)", bsp.display());
        let p = cache.join("de440s.meph");
        let bytes = pack_cached(&bsp, &p)?;
        (p, bytes)
    };
    let pack = MephReader::new(&bytes)?;
    let (lo, hi) = (pack.start_jd(), pack.end_jd());
    println!(
        "{}: {} bytes, JD {lo} .. {hi}",
        meph_path.display(),
        bytes.len()
    );

    let fx = ValidationFixture::load(&fixture)?;
    let inside = |_: Body, jd: f64| jd > lo + 2.0 && jd < hi - 2.0;
    let checks = compare_apparent(&pack, &fx, &APPARENT_BODIES, inside);
    println!("\n1) Absolute apparent places of date vs Horizons (arcsec, diagnostic):");
    println!(
        "{:<8} {:>6} {:>12} {:>12} {:>12}",
        "body", "n", "max RA/Dec", "max λ/β", "rms RA/Dec"
    );
    for (body, n, eq, ecl, rms) in summarize(&checks) {
        println!(
            "{:<8} {n:>6} {eq:>12.5} {ecl:>12.5} {rms:>12.5}",
            body_name(body)
        );
    }
    let max_dist = checks.iter().map(|c| c.distance_rel).fold(0.0, f64::max);
    println!(
        "{} places, max relative distance error {max_dist:.2e}",
        checks.len()
    );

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
        println!(
            "   {:<8} {:>6} max {max:.5}{flag}",
            body_name(body),
            res.len()
        );
    }

    let rows = verify_pack(&pack, &fx.as_reference_fixture());
    println!(
        "\n3) {} barycentric vectors (pack vs Horizons DE441), largest |dr| per body (AU):",
        rows.len()
    );
    for body in APPARENT_BODIES.into_iter().chain([Body::Earth]) {
        let of_body: Vec<_> = rows.iter().filter(|r| r.body == body).copied().collect();
        if let Some(w) = worst_absolute(&of_body) {
            println!(
                "   {:<8} {:>6} max {:.3e}",
                body_name(body),
                of_body.len(),
                w.pos_err_au
            );
        }
    }
    // Every row is held to the limit, whatever its distance (a NaN fails too).
    ok &= rows.len() >= 1000 && worst_absolute(&rows).is_some_and(|w| w.pos_err_au < MAX_VECTOR_AU);
    println!("{}", if ok { "PASS" } else { "FAIL" });
    Ok(ok)
}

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
        "usage:\n  \
         malik-eph-packer build-pack --spk <kernel.bsp> [--spk <part2.bsp>] [--horizons-dir <dir>]\n                              \
         [--start-year <yr> | --start-jd <jd>] [--end-year <yr> | --end-jd <jd>]\n                              \
         [--encoding quantized|float64] --output <archive.meph>\n  \
         malik-eph-packer fetch-horizons --out-dir <dir> [--step-days 4]\n  \
         malik-eph-packer fetch-validation [--out {DEFAULT_FIXTURE}]\n  \
         malik-eph-packer validate-de440s [--pack <archive.meph>] [--cache data/cache] [--fixture {DEFAULT_FIXTURE}] [--max-arcsec 0.02]"
    );
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let result = match args.first().map(String::as_str) {
        Some("build-pack") => build_pack(&args).map(|()| true),
        Some("fetch-horizons") => fetch_horizons(&args).map(|()| true),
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
