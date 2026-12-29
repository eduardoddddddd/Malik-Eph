//! Property tests: no NaN / panic for any system over latitudes `[-89.5, 89.5]`.

use malik_eph_core::{wrap_deg_360, wrap_deg_signed_180};
use malik_eph_houses::{compute_houses, compute_houses_from_armc, HouseSystem};
use proptest::prelude::*;

const ALL: [HouseSystem; 10] = [
    HouseSystem::Placidus,
    HouseSystem::Koch,
    HouseSystem::Porphyry,
    HouseSystem::Regiomontanus,
    HouseSystem::Campanus,
    HouseSystem::Equal,
    HouseSystem::WholeSign,
    HouseSystem::Alcabitius,
    HouseSystem::Morinus,
    HouseSystem::Topocentric,
];

proptest! {
    #![proptest_config(ProptestConfig::with_cases(512))]

    #[test]
    fn houses_are_finite_and_symmetric(
        armc in -720.0f64..720.0,
        lat in -89.5f64..=89.5,
        eps in 22.0f64..24.6,
        sys_idx in 0usize..10,
    ) {
        let sys = ALL[sys_idx];
        let h = compute_houses_from_armc(armc, lat, eps, sys).unwrap();
        let scalars = [h.asc, h.mc, h.armc, h.vertex, h.equasc, h.asc_speed, h.mc_speed, h.armc_speed];
        prop_assert!(scalars.iter().all(|v| v.is_finite()), "{:?}", h);
        for i in 0..12 {
            prop_assert!(h.cusps[i].is_finite() && h.cusp_speeds[i].is_finite(), "{:?}", h);
            prop_assert!((0.0..360.0).contains(&h.cusps[i]));
        }
        for i in 0..6 {
            let d = wrap_deg_signed_180(h.cusps[i + 6] - wrap_deg_360(h.cusps[i] + 180.0));
            prop_assert!(d.abs() < 1e-9, "{:?} i={}", sys, i);
        }
        prop_assert_eq!(h.polar_fallback && lat.abs() < 90.0 - eps, false);
    }

    #[test]
    fn gast_entry_point_never_panics(
        gast in 0.0f64..360.0,
        lat in -89.5f64..=89.5,
        lon in -180.0f64..180.0,
        sys_idx in 0usize..10,
    ) {
        let h = compute_houses(gast, lat, lon, 23.4392911, ALL[sys_idx]).unwrap();
        prop_assert!(h.cusps.iter().chain(h.cusp_speeds.iter()).all(|v| v.is_finite()));
    }
}
