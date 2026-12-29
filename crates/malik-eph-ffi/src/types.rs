//! C layouts. Never pass a Rust enum, bool, Option or Vec across the ABI.
use malik_eph::{
    CalendarDate, EclipseKind, EphError, HorizonKind, HorizonOptions, JulianDate, Observer,
    StationKind,
};

#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct MalikJd {
    pub high: f64,
    pub low: f64,
}

impl From<JulianDate> for MalikJd {
    fn from(j: JulianDate) -> Self {
        Self {
            high: j.high,
            low: j.low,
        }
    }
}
impl MalikJd {
    pub(crate) fn checked(self) -> Result<JulianDate, EphError> {
        let jd = JulianDate::new(self.high, self.low);
        // Keep even analytical event searches in the engine's calendar domain.
        malik_eph::time::jd_to_calendar(jd, malik_eph::CalendarMode::Auto)?;
        Ok(jd)
    }
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct MalikDate {
    pub year: i32,
    pub month: u32,
    pub day: u32,
    pub day_fraction: f64,
}
impl From<CalendarDate> for MalikDate {
    fn from(d: CalendarDate) -> Self {
        Self {
            year: d.year,
            month: d.month,
            day: d.day,
            day_fraction: d.day_fraction,
        }
    }
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct MalikObserver {
    pub lat_deg: f64,
    pub lon_deg: f64,
    pub height_m: f64,
}
impl From<MalikObserver> for Observer {
    fn from(o: MalikObserver) -> Self {
        Self {
            geolat_deg: o.lat_deg,
            geolon_deg: o.lon_deg,
            height_m: o.height_m,
        }
    }
}

#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct MalikHorizonOptions {
    pub disc_center: i32,
    pub refraction: i32,
    pub pressure_hpa: f64,
    pub temperature_c: f64,
}
impl TryFrom<MalikHorizonOptions> for HorizonOptions {
    type Error = EphError;
    fn try_from(o: MalikHorizonOptions) -> Result<Self, Self::Error> {
        if !matches!(o.disc_center, 0 | 1) || !matches!(o.refraction, 0 | 1) {
            return Err(EphError::InvalidArgument(
                "expected 0 or 1 for horizon flags",
            ));
        }
        Ok(Self {
            disc_center: o.disc_center == 1,
            refraction: o.refraction == 1,
            pressure_hpa: o.pressure_hpa,
            temperature_c: o.temperature_c,
        })
    }
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct MalikPosition {
    pub lon_deg: f64,
    pub lat_deg: f64,
    pub distance_au: f64,
    pub lon_speed_deg_per_day: f64,
    pub lat_speed_deg_per_day: f64,
    pub dist_speed_au_per_day: f64,
    pub quality: i32,
}
impl From<malik_eph::ApparentPosition> for MalikPosition {
    fn from(p: malik_eph::ApparentPosition) -> Self {
        Self {
            lon_deg: p.lon_deg,
            lat_deg: p.lat_deg,
            distance_au: p.distance_au,
            lon_speed_deg_per_day: p.lon_speed_deg_per_day,
            lat_speed_deg_per_day: p.lat_speed_deg_per_day,
            dist_speed_au_per_day: p.dist_speed_au_per_day,
            quality: p.quality as i32,
        }
    }
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct MalikObliquityNutation {
    pub true_obliquity_deg: f64,
    pub mean_obliquity_deg: f64,
    pub nutation_longitude_deg: f64,
    pub nutation_obliquity_deg: f64,
}
impl From<malik_eph::ObliquityNutation> for MalikObliquityNutation {
    fn from(o: malik_eph::ObliquityNutation) -> Self {
        Self {
            true_obliquity_deg: o.true_obliquity_deg,
            mean_obliquity_deg: o.mean_obliquity_deg,
            nutation_longitude_deg: o.nutation_longitude_deg,
            nutation_obliquity_deg: o.nutation_obliquity_deg,
        }
    }
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct MalikDirection {
    pub lon_deg: f64,
    pub lat_deg: f64,
}
impl From<(f64, f64)> for MalikDirection {
    fn from((lon_deg, lat_deg): (f64, f64)) -> Self {
        Self { lon_deg, lat_deg }
    }
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct MalikHouses {
    pub cusps: [f64; 12],
    pub cusp_speeds: [f64; 12],
    pub asc: f64,
    pub mc: f64,
    pub armc: f64,
    pub vertex: f64,
    pub equasc: f64,
    pub asc_speed: f64,
    pub mc_speed: f64,
    pub armc_speed: f64,
    pub polar_fallback: i32,
}
impl From<malik_eph::HouseCusps> for MalikHouses {
    fn from(h: malik_eph::HouseCusps) -> Self {
        Self {
            cusps: h.cusps,
            cusp_speeds: h.cusp_speeds,
            asc: h.asc,
            mc: h.mc,
            armc: h.armc,
            vertex: h.vertex,
            equasc: h.equasc,
            asc_speed: h.asc_speed,
            mc_speed: h.mc_speed,
            armc_speed: h.armc_speed,
            polar_fallback: h.polar_fallback.into(),
        }
    }
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct MalikStation {
    pub jd: MalikJd,
    pub longitude_deg: f64,
    pub kind: i32,
}
impl From<malik_eph::Station> for MalikStation {
    fn from(s: malik_eph::Station) -> Self {
        Self {
            jd: s.jd.into(),
            longitude_deg: s.longitude_deg,
            kind: match s.kind {
                StationKind::Retrograde => 0,
                StationKind::Direct => 1,
            },
        }
    }
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct MalikHorizonEvent {
    pub jd: MalikJd,
    pub altitude_deg: f64,
    pub kind: i32,
}
impl From<malik_eph::HorizonEvent> for MalikHorizonEvent {
    fn from(e: malik_eph::HorizonEvent) -> Self {
        Self {
            jd: e.jd.into(),
            altitude_deg: e.altitude_deg,
            kind: match e.kind {
                HorizonKind::Rise => 0,
                HorizonKind::Set => 1,
                HorizonKind::UpperTransit => 2,
                HorizonKind::LowerTransit => 3,
            },
        }
    }
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct MalikElements {
    pub x: f64,
    pub y: f64,
    pub d: f64,
    pub l1: f64,
    pub l2: f64,
    pub mu: f64,
    pub tan_f1: f64,
    pub tan_f2: f64,
}

fn kind(k: EclipseKind) -> i32 {
    match k {
        EclipseKind::Total => 1,
        EclipseKind::Annular => 2,
        EclipseKind::Hybrid => 3,
        EclipseKind::Partial => 4,
        EclipseKind::Penumbral => 5,
    }
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct MalikEclipse {
    pub body: i32,
    pub kind: i32,
    pub jd_max: MalikJd,
    pub gamma: f64,
    pub magnitude: f64,
    pub penumbral_magnitude: f64,
    pub umbral_magnitude: f64,
    pub elements: MalikElements,
}
impl From<malik_eph::Eclipse> for MalikEclipse {
    fn from(e: malik_eph::Eclipse) -> Self {
        let b = e.elements;
        Self {
            body: e.body as i32,
            kind: kind(e.kind),
            jd_max: e.jd_max.into(),
            gamma: e.gamma,
            magnitude: e.magnitude,
            penumbral_magnitude: e.penumbral_magnitude.unwrap_or(f64::NAN),
            umbral_magnitude: e.umbral_magnitude.unwrap_or(f64::NAN),
            elements: MalikElements {
                x: b.x,
                y: b.y,
                d: b.d,
                l1: b.l1,
                l2: b.l2,
                mu: b.mu,
                tan_f1: b.tan_f1,
                tan_f2: b.tan_f2,
            },
        }
    }
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct MalikLocalEclipse {
    pub global: MalikEclipse,
    pub visible: i32,
    pub kind: i32,
    pub jd_max: MalikJd,
    pub magnitude: f64,
    pub altitude_deg: f64,
}
impl From<malik_eph::LocalEclipse> for MalikLocalEclipse {
    fn from(e: malik_eph::LocalEclipse) -> Self {
        Self {
            global: e.global.into(),
            visible: e.visible.into(),
            kind: e.kind.map_or(0, kind),
            jd_max: e.jd_max.map(Into::into).unwrap_or(MalikJd {
                high: f64::NAN,
                low: f64::NAN,
            }),
            magnitude: e.magnitude,
            altitude_deg: e.altitude_deg.unwrap_or(f64::NAN),
        }
    }
}
