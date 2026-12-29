//! Sidereal origins. The mean offset belongs to the mean equinox, while
//! apparent longitudes use the true equinox and apparent stellar anchors.
use crate::{
    astrometry::{
        frame_bias_matrix,
        frames::{mean_obliquity_long_term_rad, precession_matrix_long_term},
        to_spherical, FrameOfDate,
    },
    core::{wrap_deg_360, Mat3, Vec3, JD_J2000},
    stars::check_date,
    time, CoordFrame, EphError, Ephemeris, FixedStar, JulianDate, Result,
};

/// Subtract the offset from a tropical longitude and reduce modulo 360°.
/// Discriminants are the stable Malik-Eph C identifiers.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[repr(i32)]
pub enum Ayanamsa {
    FaganBradley = 0,
    Lahiri = 1,
    Raman = 2,
    Krishnamurti = 3,
    Yukteshwar = 4,
    DeLuce = 5,
    Hipparcos = 6,
    GalacticCenter = 7,
    TruePushya = 8,
    J2000 = 9,
    B1950 = 10,
    UshaShashi = 11,
}

// Sagittarius A*, J2000 radio position, Reid & Brunthaler (2020) proper
// motion. Approximate 8.2 kpc distance and negligible radial motion.
const SGR_A: FixedStar = FixedStar {
    name: "Sgr A*",
    hip: 0,
    ra_deg: 266.4168370833333,
    dec_deg: -29.00781055555556,
    pm_ra_cos_dec_mas_yr: -3.156,
    pm_dec_mas_yr: -5.585,
    parallax_mas: 1.0 / 8.2,
    radial_velocity_km_s: 0.0,
};

fn mean_ecliptic(tt: JulianDate) -> Mat3 {
    Mat3::rot_x(mean_obliquity_long_term_rad(tt)).mul_mat(precession_matrix_long_term(tt))
}

impl Ayanamsa {
    pub const ALL: [Self; 12] = [
        Self::FaganBradley,
        Self::Lahiri,
        Self::Raman,
        Self::Krishnamurti,
        Self::Yukteshwar,
        Self::DeLuce,
        Self::Hipparcos,
        Self::GalacticCenter,
        Self::TruePushya,
        Self::J2000,
        Self::B1950,
        Self::UshaShashi,
    ];

    pub fn from_id(id: i32) -> Option<Self> {
        Self::ALL.iter().copied().find(|&a| a as i32 == id)
    }

    /// Mean offset in [0,360) degrees, TT. No archive or nutation.
    /// For stellar origins this uses the propagated barycentric direction.
    pub fn mean_deg(self, tt: JulianDate) -> Result<f64> {
        self.offset(tt, None)
    }

    fn offset(self, tt: JulianDate, apparent: Option<&Ephemeris<'_>>) -> Result<f64> {
        check_date(tt)?;
        let stellar = |star: &FixedStar, target: f64| -> Result<f64> {
            let lon = if let Some(eph) = apparent {
                eph.star_place(star, tt, CoordFrame::EclipticTropicalOfDate)?
                    .0
            } else {
                let icrs = star.barycentric_icrs(tt)?;
                to_spherical(mean_ecliptic(tt).mul_vec(frame_bias_matrix().mul_vec(icrs))).0
            };
            Ok(wrap_deg_360(lon - target))
        };

        // Historical definitions and variants are tabulated in the README.
        const J1900: f64 = JD_J2000 - 36525.0;
        const B1950: f64 = 2433282.42345905;
        let dms = |d: f64, m: f64, s: f64| d + (m + s / 60.0) / 60.0;
        let (epoch, offset) = match self {
            Self::FaganBradley => (2433282.5, dms(24.0, 2.0, 31.36)),
            Self::Lahiri => (JD_J2000, dms(23.0, 51.0, 25.53)),
            Self::Raman => (J1900, dms(21.0, 0.0, 52.0)),
            Self::Krishnamurti => (J1900, dms(22.0, 21.0, 50.0)),
            Self::Yukteshwar => (J1900, dms(21.0, 4.0, 56.0)),
            Self::DeLuce => (J1900, dms(26.0, 24.0, 47.0)),
            Self::Hipparcos => (1674484.0, -dms(9.0, 20.0, 0.0)),
            Self::J2000 => (JD_J2000, 0.0),
            Self::B1950 => (B1950, 0.0),
            Self::UshaShashi => (J1900, dms(18.0, 39.0, 39.46)),
            Self::GalacticCenter => return stellar(&SGR_A, 240.0),
            Self::TruePushya => {
                let delta_cnc = FixedStar::by_hip(42911)
                    .ok_or(EphError::InvalidArgument("missing Delta Cancri"))?;
                return stellar(delta_cnc, 106.0);
            }
        };
        // Project the moving equinox into the reference ecliptic. Subtract
        // its westward displacement; a fixed annual rate would drift.
        let equinox = mean_ecliptic(tt)
            .transpose()
            .mul_vec(Vec3::new(1.0, 0.0, 0.0));
        let v = mean_ecliptic(JulianDate::from_f64(epoch)).mul_vec(equinox);
        let nutation = apparent.map_or(0.0, |_| FrameOfDate::new(tt).dpsi_rad.to_degrees());
        Ok(wrap_deg_360(
            offset - v.y.atan2(v.x).to_degrees() + nutation,
        ))
    }
}

impl Ephemeris<'_> {
    /// Apparent offset in degrees at TT. Only stellar anchors require a pack.
    pub fn ayanamsa_tt(&self, mode: Ayanamsa, tt: JulianDate) -> Result<f64> {
        mode.offset(tt, Some(self))
    }

    /// Apparent offset in degrees at UT1.
    pub fn ayanamsa_ut(&self, mode: Ayanamsa, ut: JulianDate) -> Result<f64> {
        check_date(ut)?;
        self.ayanamsa_tt(mode, time::ut1_to_tt(ut))
    }
}
