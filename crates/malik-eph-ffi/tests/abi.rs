#[path = "../../malik-eph/tests/support/mod.rs"]
mod support;

use malik_eph::{core::JD_J2000, Body, CoordFrame, Ephemeris, JulianDate};
use malik_eph_ffi::*;
use std::{ptr, sync::Barrier};

const NOW: MalikJd = MalikJd {
    high: JD_J2000,
    low: 0.0,
};

fn open() -> *mut MalikEphHandle {
    let pack = support::sky();
    let mut h = ptr::null_mut();
    let status =
        unsafe { malik_eph_open_bytes(pack.as_ptr(), pack.len(), &mut h, ptr::null_mut(), 0) };
    assert_eq!(status, MALIK_OK);
    assert!(!h.is_null());
    h
}

#[test]
fn shared_handle_sixteen_concurrent_callers() {
    fn send_sync<T: Send + Sync>() {}
    send_sync::<MalikEphHandle>();
    let h = open();
    let reference = Ephemeris::from_vec(support::sky()).unwrap();
    let barrier = Barrier::new(16);
    // SAFETY: the owner closes only after the scoped threads have joined.
    let shared = unsafe { &*h };
    let inputs: Vec<_> = (0..16)
        .map(|i| {
            let jd = JulianDate::new(JD_J2000, i as f64 / 16.0);
            let mars = reference
                .calc_ut(Body::Mars, jd, CoordFrame::EclipticTropicalOfDate)
                .unwrap();
            (MalikJd::from(jd), MalikPosition::from(mars))
        })
        .collect();
    std::thread::scope(|scope| {
        for (jd, expected) in inputs {
            let barrier = &barrier;
            scope.spawn(move || {
                let mut err = [0; 64];
                let mut p = MalikPosition::default();
                barrier.wait();
                for _ in 0..32 {
                    // Error state is local and cleared by the next successful read.
                    unsafe {
                        assert_eq!(
                            malik_eph_calc_ut(
                                shared,
                                3,
                                jd,
                                0,
                                &mut p,
                                err.as_mut_ptr(),
                                err.len()
                            ),
                            MALIK_BODY
                        );
                        assert_ne!(err[0], 0);
                        assert_eq!(
                            malik_eph_calc_ut(
                                shared,
                                4,
                                jd,
                                0,
                                &mut p,
                                err.as_mut_ptr(),
                                err.len()
                            ),
                            MALIK_OK
                        );
                    }
                    assert_eq!(err[0], 0);
                    assert_eq!(p, expected);
                }
            });
        }
    });
    assert_eq!(unsafe { malik_eph_close(h, ptr::null_mut(), 0) }, MALIK_OK);
}

#[test]
fn invalid_inputs_leave_outputs_untouched() {
    let mut err = [42; 8];
    let mut p = MalikPosition {
        lon_deg: 123.0,
        ..Default::default()
    };
    let mut h = ptr::null_mut();
    let null = ptr::null_mut();
    unsafe {
        assert_eq!(
            malik_eph_open_bytes(ptr::null(), 1, &mut h, err.as_mut_ptr(), 4),
            MALIK_INVALID
        );
        assert_ne!(err[0], 0);
        assert_eq!(err[3], 0);
        assert_eq!(err[4], 42);
        assert_eq!(
            malik_eph_open_bytes(b"bad".as_ptr(), 3, &mut h, err.as_mut_ptr(), 1),
            MALIK_ARCHIVE
        );
        assert!(h.is_null());
        assert_eq!(err[0], 0);
        let paths = [ptr::null()];
        assert_eq!(
            malik_eph_open_paths(paths.as_ptr(), 1, &mut h, null, 0),
            MALIK_INVALID
        );
        let paths = [c"missing-test-data.meph".as_ptr()];
        assert_eq!(
            malik_eph_open_paths(paths.as_ptr(), 1, &mut h, null, 0),
            MALIK_IO
        );
        assert_eq!(malik_eph_close(h, null, 0), MALIK_OK);
        assert_eq!(
            malik_eph_calc_ut(h, 0, NOW, 0, &mut p, null, 0),
            MALIK_INVALID
        );
        h = open();
        assert_eq!(
            malik_eph_calc_ut(h, 0, NOW, 0, ptr::null_mut(), null, 0),
            MALIK_INVALID
        );
        assert_eq!(
            malik_eph_calc_ut(h, 65536, NOW, 0, &mut p, null, 0),
            MALIK_INVALID
        );
        assert_eq!(
            malik_eph_calc_tt(h, 0, NOW, -1, &mut p, null, 0),
            MALIK_INVALID
        );
        let invalid = MalikJd {
            low: f64::NAN,
            ..NOW
        };
        assert_eq!(
            malik_eph_calc_ut(h, 0, invalid, 0, &mut p, null, 0),
            MALIK_INVALID
        );
        assert_eq!(
            malik_eph_calc_ut(h, 0, MalikJd::default(), 0, &mut p, null, 0),
            MALIK_RANGE
        );
        assert_eq!(p.lon_deg, 123.0);
        let mut next = NOW;
        assert_eq!(
            malik_eph_solcross_ut(h, 180.0, NOW, NOW, &mut next, null, 0),
            MALIK_NOT_FOUND
        );
        assert_eq!(next, NOW);
        let mut n = 1;
        assert_eq!(
            malik_eph_stations(h, 0, NOW, NOW, ptr::null_mut(), 1, &mut n, null, 0),
            MALIK_INVALID
        );
        assert_eq!(
            malik_eph_stations(h, 0, NOW, NOW, ptr::null_mut(), 0, &mut n, null, 0),
            MALIK_OK
        );
        assert_eq!(n, 0);
        assert_eq!(malik_eph_close(h, null, 0), MALIK_OK);
    }
}
