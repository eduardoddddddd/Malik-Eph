//! With an optional .meph path also print apparent, geocentric longitudes.
use malik_eph::{astrometry::to_spherical, CoordFrame, Ephemeris, FixedStar, JulianDate};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let tt = JulianDate::new(2451545.0, 0.0);
    let eph = std::env::args_os()
        .nth(1)
        .map(Ephemeris::from_path)
        .transpose()?;
    println!("J2000 TT       HIP     ICRS RA      ICRS Dec   Apparent tropical");
    for name in ["Regulus", "Spica", "Aldebaran", "Antares", "Sirius", "Vega"] {
        let star = FixedStar::by_name(name).ok_or("missing catalogue star")?;
        let (ra, dec, _) = to_spherical(star.barycentric_icrs(tt)?);
        print!("{name:<12} {:>6} {ra:>11.6}° {dec:>11.6}°", star.hip);
        if let Some(eph) = &eph {
            let p = eph.star_tt(star, tt, CoordFrame::EclipticTropicalOfDate)?;
            print!(" {0:>12.6}°", p.lon_deg);
        }
        println!();
    }
    Ok(())
}

#[test]
fn sirius_j2000() {
    let star = FixedStar::by_name("Sirius").unwrap();
    let (ra, dec, _) = to_spherical(
        star.barycentric_icrs(JulianDate::from_f64(2451545.0))
            .unwrap(),
    );
    assert!((ra - 101.287).abs() < 0.001 && (dec + 16.716).abs() < 0.001);
}
