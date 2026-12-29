//! C ABI. See `include/malik_eph.h` for layouts, units and status codes.
//!
//! # Safety
//! Pass only live handles from this library. Close exactly once after all
//! readers finish. All non-null pointers must be aligned, valid for their
//! declared lengths and remain live for the call. Inputs are immutable.
//! Writable buffers (including error messages and counts) must be exclusive
//! and disjoint from all other arguments. Paths are NUL-terminated UTF-8.
#![deny(unsafe_op_in_unsafe_fn)]

mod types;
use malik_eph::{Ayanamsa, CalendarDate, CalendarMode, Ephemeris, EphemerisArchive, FixedStar};
use malik_eph_core::{Body, CoordFrame, EphError, HouseSystem};
use std::borrow::Cow;
use std::ffi::{c_char, CStr};
use std::panic::{catch_unwind, UnwindSafe};
use std::{ptr, slice};
pub use types::*;

/// Opaque to C. Its allocation and all archive bytes belong to Rust.
pub struct MalikEphHandle(Ephemeris<'static>);

pub const MALIK_OK: i32 = 0;
pub const MALIK_NOT_FOUND: i32 = 1;
pub const MALIK_INVALID: i32 = -1;
pub const MALIK_ARCHIVE: i32 = -2;
pub const MALIK_RANGE: i32 = -3;
pub const MALIK_BODY: i32 = -4;
pub const MALIK_COORDINATES: i32 = -5;
pub const MALIK_CONVERGENCE: i32 = -6;
pub const MALIK_IO: i32 = -7;
pub const MALIK_BUFFER: i32 = -8;
pub const MALIK_PANIC: i32 = -9;

struct Error(i32, String);
type Result<T> = std::result::Result<T, Error>;

impl From<EphError> for Error {
    fn from(e: EphError) -> Self {
        let code = match e {
            EphError::OutOfRange { .. } => MALIK_RANGE,
            EphError::UnsupportedBody(_) => MALIK_BODY,
            EphError::CorruptArchive(_) => MALIK_ARCHIVE,
            EphError::InvalidGeographicCoordinates { .. } => MALIK_COORDINATES,
            EphError::ConvergenceFailure(_) => MALIK_CONVERGENCE,
            EphError::InvalidArgument(_) => MALIK_INVALID,
        };
        Self(code, e.to_string())
    }
}

fn invalid(message: &str) -> Error {
    Error(MALIK_INVALID, message.into())
}
fn found<T>(value: Option<T>) -> Result<T> {
    value.ok_or_else(|| Error(MALIK_NOT_FOUND, "no event in interval".into()))
}

fn check<T>(p: *const T, n: usize) -> Result<()> {
    if p.is_null() || !p.is_aligned() || n > isize::MAX as usize / size_of::<T>() {
        return Err(invalid("null, misaligned or oversized buffer"));
    }
    Ok(())
}

// The caller guarantees a writable buffer of len bytes, or NULL to opt out.
unsafe fn boundary(
    err: *mut c_char,
    len: usize,
    f: impl FnOnce() -> Result<()> + UnwindSafe,
) -> i32 {
    let (code, message): (_, Cow<'_, str>) = match catch_unwind(f) {
        Ok(Ok(())) => (MALIK_OK, Cow::Borrowed("")),
        Ok(Err(Error(code, msg))) => (code, Cow::Owned(msg)),
        Err(payload) => {
            // A custom panic payload can itself panic on drop.
            std::mem::forget(payload);
            (MALIK_PANIC, Cow::Borrowed("internal Rust panic"))
        }
    };
    if !err.is_null() && len > 0 {
        let n = message.floor_char_boundary(len - 1);
        // SAFETY: n < len and the message cannot alias caller storage.
        unsafe {
            ptr::copy_nonoverlapping(message.as_ptr(), err.cast(), n);
            err.add(n).write(0);
        }
    }
    code
}

// Centralize the unwind barrier so every symbol, including close, uses it.
macro_rules! entry {
    ($name:ident($($arg:ident: $ty:ty),* $(,)?) $body:block) => {
        #[doc = concat!("C entry point `", stringify!($name), "`. See `malik_eph.h`.")]
        /// # Safety
        /// Follow the [crate's pointer and lifetime rules](crate#safety).
        #[no_mangle]
        pub unsafe extern "C" fn $name(
            $($arg: $ty,)*
            err: *mut c_char, err_len: usize,
        ) -> i32 {
            let call = || -> Result<()> { $body };
            // SAFETY: the error buffer follows the exported pointer contract.
            unsafe { boundary(err, err_len, call) }
        }
    }
}

entry!(malik_eph_open_bytes(data: *const u8, len: usize, out: *mut *mut MalikEphHandle) {
    check(out, 1)?;
    check(data, len)?;
    // SAFETY: data covers len bytes. No reference escapes this call.
    let bytes = unsafe { slice::from_raw_parts(data, len) }.to_vec();
    let eph = Ephemeris::from_vec(bytes)?;
    // SAFETY: out is a checked, exclusive handle slot.
    unsafe { out.write(Box::into_raw(Box::new(MalikEphHandle(eph)))) };
    Ok(())
});

entry!(malik_eph_open_paths(
    paths: *const *const c_char, count: usize, out: *mut *mut MalikEphHandle,
) {
    check(out, 1)?;
    check(paths, count)?;
    if count == 0 {
        return Err(invalid("empty path list"));
    }
    // SAFETY: array and NUL-terminated strings are borrowed for this call.
    let paths = unsafe { slice::from_raw_parts(paths, count) }
        .iter()
        .map(|&p| {
            check(p, 1)?;
            unsafe { CStr::from_ptr(p) }.to_str().map_err(|_| invalid("expected UTF-8 path"))
        })
        .collect::<Result<Vec<_>>>()?;
    let eph = Ephemeris::from_paths(paths).map_err(|e| {
        match e.get_ref().and_then(|x| x.downcast_ref::<EphError>()) {
            Some(source) => source.clone().into(),
            None => Error(MALIK_IO, e.to_string()),
        }
    })?;
    // SAFETY: out is a checked, exclusive handle slot.
    unsafe { out.write(Box::into_raw(Box::new(MalikEphHandle(eph)))) };
    Ok(())
});

entry!(malik_eph_close(handle: *mut MalikEphHandle) {
    if !handle.is_null() {
        check(handle, 1)?;
        // SAFETY: ownership returns exactly once after the last reader.
        unsafe { drop(Box::from_raw(handle)) };
    }
    Ok(())
});

fn body(id: i32) -> Result<Body> {
    u16::try_from(id)
        .ok()
        .and_then(Body::from_id)
        .ok_or_else(|| invalid("unknown body id"))
}
fn frame(id: i32) -> Result<CoordFrame> {
    match id {
        0 => Ok(CoordFrame::EclipticTropicalOfDate),
        1 => Ok(CoordFrame::EquatorialOfDate),
        2 => Ok(CoordFrame::Icrs),
        _ => Err(invalid("unknown coordinate frame")),
    }
}
fn zodiac(id: i32) -> Result<Ayanamsa> {
    Ayanamsa::from_id(id).ok_or_else(|| invalid("unknown ayanamsa"))
}
fn star(hip: u32) -> Result<&'static FixedStar> {
    FixedStar::by_hip(hip).ok_or_else(|| Error(MALIK_NOT_FOUND, "unknown HIP number".into()))
}
fn system(id: i32) -> Result<HouseSystem> {
    u8::try_from(id)
        .ok()
        .and_then(HouseSystem::from_code)
        .ok_or_else(|| invalid("unknown house system"))
}
fn calendar(id: i32) -> Result<CalendarMode> {
    match id {
        0 => Ok(CalendarMode::Auto),
        1 => Ok(CalendarMode::Gregorian),
        2 => Ok(CalendarMode::Julian),
        _ => Err(invalid("unknown calendar")),
    }
}

// Date, sidereal and house functions do not require a pack.
fn empty() -> Ephemeris<'static> {
    Ephemeris::from_archive(EphemerisArchive::new())
}

macro_rules! scalar {
    ($name:ident($($arg:ident: $ty:ty),* $(,)?) -> $output:ty, $value:expr) => {
        entry!($name($($arg: $ty,)* out: *mut $output) {
            check(out, 1)?;
            let result: $output = ($value).into();
            // SAFETY: one exclusive output slot, written only on success.
            unsafe { out.write(result) };
            Ok(())
        });
    };
}

scalar!(
    malik_eph_julday(date: MalikDate, mode: i32) -> MalikJd,
    empty().julday(
        CalendarDate::new(date.year, date.month, date.day, date.day_fraction),
        calendar(mode)?
    )?
);
scalar!(
    malik_eph_revjul(jd: MalikJd, mode: i32) -> MalikDate,
    empty().revjul(jd.checked()?, calendar(mode)?)?
);
scalar!(
    malik_eph_sidereal_time(ut: MalikJd) -> f64,
    empty().sidereal_time(ut.checked()?)
);
scalar!(
    malik_eph_obliquity_nutation_ut(ut: MalikJd) -> MalikObliquityNutation,
    malik_eph::obliquity_nutation_ut(ut.checked()?)?
);
scalar!(
    malik_eph_obliquity_nutation_tt(tt: MalikJd) -> MalikObliquityNutation,
    malik_eph::obliquity_nutation_tt(tt.checked()?)?
);
scalar!(
    malik_eph_cotrans(lon: f64, lat: f64, angle: f64) -> MalikDirection,
    malik_eph::cotrans(lon, lat, angle)?
);
scalar!(
    malik_eph_houses(ut: MalikJd, lat: f64, lon: f64, code: i32) -> MalikHouses,
    empty().houses(ut.checked()?, lat, lon, system(code)?)?
);
scalar!(
    malik_eph_houses_armc(armc: f64, lat: f64, eps: f64, code: i32) -> MalikHouses,
    empty().houses_armc(armc, lat, eps, system(code)?)?
);

// Limit the shared reference to the body of the operation.
macro_rules! read_handle {
    ($handle:ident,$eph:ident,$value:expr) => {{
        check($handle, 1)?;
        // SAFETY: the caller keeps this allocation alive through all reads.
        let $eph = unsafe { &(*$handle).0 };
        $value
    }};
}

scalar!(
    malik_eph_mean_ayanamsa_tt(mode: i32, tt: MalikJd) -> f64,
    zodiac(mode)?.mean_deg(tt.checked()?)?
);
scalar!(
    malik_eph_ayanamsa_tt(h: *const MalikEphHandle, mode: i32, tt: MalikJd) -> f64,
    read_handle!(h, e, e.ayanamsa_tt(zodiac(mode)?, tt.checked()?)?)
);
scalar!(
    malik_eph_ayanamsa_ut(h: *const MalikEphHandle, mode: i32, ut: MalikJd) -> f64,
    read_handle!(h, e, e.ayanamsa_ut(zodiac(mode)?, ut.checked()?)?)
);
scalar!(malik_eph_star_hip(name: *const c_char) -> u32, {
    check(name, 1)?;
    // SAFETY: caller supplies a live, NUL-terminated UTF-8 string.
    let name = unsafe { CStr::from_ptr(name) }
        .to_str()
        .map_err(|_| invalid("expected UTF-8 name"))?;
    FixedStar::by_name(name)
        .ok_or_else(|| Error(MALIK_NOT_FOUND, "unknown star".into()))?
        .hip
});
scalar!(
    malik_eph_star_tt(h: *const MalikEphHandle, hip: u32, tt: MalikJd, coord: i32) -> MalikPosition,
    read_handle!(h, e, e.star_tt(star(hip)?, tt.checked()?, frame(coord)?)?)
);
scalar!(
    malik_eph_star_ut(h: *const MalikEphHandle, hip: u32, ut: MalikJd, coord: i32) -> MalikPosition,
    read_handle!(h, e, e.star_ut(star(hip)?, ut.checked()?, frame(coord)?)?)
);
scalar!(
    malik_eph_calc_ut(h: *const MalikEphHandle, id: i32, ut: MalikJd, coord: i32) -> MalikPosition,
    read_handle!(h, e, e.calc_ut(body(id)?, ut.checked()?, frame(coord)?)?)
);
scalar!(
    malik_eph_calc_tt(h: *const MalikEphHandle, id: i32, tt: MalikJd, coord: i32) -> MalikPosition,
    read_handle!(h, e, e.calc_tt(body(id)?, tt.checked()?, frame(coord)?)?)
);
scalar!(
    malik_eph_solcross_ut(
        h: *const MalikEphHandle,
        target: f64,
        start: MalikJd,
        end: MalikJd,
    ) -> MalikJd,
    read_handle!(
        h,
        e,
        found(e.solcross_ut(target, start.checked()?, end.checked()?)?)?
    )
);
scalar!(
    malik_eph_mooncross_ut(
        h: *const MalikEphHandle,
        target: f64,
        start: MalikJd,
        end: MalikJd,
    ) -> MalikJd,
    read_handle!(
        h,
        e,
        found(e.mooncross_ut(target, start.checked()?, end.checked()?)?)?
    )
);
scalar!(
    malik_eph_longitude_crossing(
        h: *const MalikEphHandle,
        id: i32,
        target: f64,
        start: MalikJd,
        end: MalikJd,
    ) -> MalikJd,
    read_handle!(
        h,
        e,
        found(e.longitude_crossing(body(id)?, target, start.checked()?, end.checked()?)?)?
    )
);
scalar!(
    malik_eph_local_eclipse(
        h: *const MalikEphHandle,
        near: MalikJd,
        site: MalikObserver,
    ) -> MalikLocalEclipse,
    read_handle!(h, e, found(e.local_eclipse(near.checked()?, site.into())?)?)
);

macro_rules! list {
    ($name:ident($($arg:ident: $ty:ty),* $(,)?) -> $output:ty, $eph:ident, $value:expr) => {
        entry!($name(
            handle: *const MalikEphHandle, $($arg: $ty,)*
            out: *mut $output, capacity: usize, count: *mut usize,
        ) {
            check(count, 1)?;
            if capacity != 0 {
                check(out, capacity)?;
            }
            let items = read_handle!(handle, $eph, $value);
            // SAFETY: count is a separate, writable size_t.
            unsafe { count.write(items.len()) };
            if out.is_null() {
                return Ok(());
            }
            if capacity < items.len() {
                return Err(Error(MALIK_BUFFER, "insufficient output capacity".into()));
            }
            for (i, item) in items.into_iter().enumerate() {
                // SAFETY: i < items.len() <= capacity in caller-owned storage.
                unsafe { out.add(i).write(item.into()) };
            }
            Ok(())
        });
    }
}
list!(
    malik_eph_stations(id: i32, start: MalikJd, end: MalikJd) -> MalikStation,
    e,
    e.stations(body(id)?, start.checked()?, end.checked()?)?
);
list!(
    malik_eph_rise_set_transit(
        id: i32,
        start: MalikJd,
        end: MalikJd,
        site: MalikObserver,
        options: MalikHorizonOptions,
    ) -> MalikHorizonEvent,
    e,
    e.rise_set_transit(
        body(id)?,
        start.checked()?,
        end.checked()?,
        site.into(),
        options.try_into()?
    )?
);
list!(
    malik_eph_solar_eclipses(start: MalikJd, end: MalikJd) -> MalikEclipse,
    e,
    e.solar_eclipses(start.checked()?, end.checked()?)?
);
list!(
    malik_eph_lunar_eclipses(start: MalikJd, end: MalikJd) -> MalikEclipse,
    e,
    e.lunar_eclipses(start.checked()?, end.checked()?)?
);

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn unwind_is_translated_and_truncated() {
        let mut err = [1; 5];
        let status = unsafe { boundary(err.as_mut_ptr(), err.len(), || panic!("test")) };
        assert_eq!(status, MALIK_PANIC);
        assert_eq!(err[4], 0);
        assert_ne!(err[0], 0);
    }
}
