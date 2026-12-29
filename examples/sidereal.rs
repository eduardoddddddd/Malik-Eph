//! Mean offsets and sidereal longitudes for a mean tropical longitude.
use malik_eph::{core::wrap_deg_360, Ayanamsa, EphError, JulianDate};

fn main() -> Result<(), EphError> {
    let tt = JulianDate::from_f64(2451545.0);
    let tropical = 12.0;
    println!("J2000 TT           Mean offset   Sidereal (tropical 12°)");
    for mode in Ayanamsa::ALL {
        let offset = mode.mean_deg(tt)?;
        let longitude = wrap_deg_360(tropical - offset);
        println!(
            "{:<18} {offset:>10.6}° {longitude:>12.6}°",
            format!("{mode:?}")
        );
    }
    Ok(())
}

#[test]
fn mean_offsets() {
    main().unwrap();
    let zero = Ayanamsa::J2000
        .mean_deg(JulianDate::from_f64(2451545.0))
        .unwrap();
    assert_eq!(zero, 0.0);
}
