// Regression tests for the house cusp/angle speed divergence near an
// ecliptic-horizon tangency (geolat + eps ≈ 90°, ARMC ≈ 90°/270°).
//
// Before the fix, finite-difference house systems (APC, Sunshine, Pullen SD/SR,
// Sripati, Carter) and the analytic `asc_dash` angle speeds produced physically
// absurd rates above 10^6 °/day. Neither C's 90° straddle guard nor Timothy van
// der Ham's per-cusp raw-sample guard catches the steep continuous shoulder. The
// fix is a magnitude cap (MAX_PLAUSIBLE_HOUSE_SPEED = 30000 °/day) in
// `houses_armc` that zeroes any speed exceeding a physically plausible rate.
//
// The cap *bounds* the pathology; it does not *eliminate* it. Because the
// divergence is continuous, near-tangency geometries leave a residual "gray band"
// of bounded-but-bogus speeds in (~3165, 30000] that survive the cap unchanged —
// an accepted known boundary (swisseph-rs/162). These tests assert the extreme
// blow-up is gone (worst <= cap), NOT that every artifact is removed.
use swisseph::houses::houses_armc;
use swisseph::types::HouseSystem;

const ARMCS: f64 = 1.002_737_909_35 * 360.0; // ARMC deg per day (sidereal)
const CAP: f64 = 30_000.0; // mirrors src/houses.rs MAX_PLAUSIBLE_HOUSE_SPEED

fn max_abs_cusp_speed(r: &swisseph::houses::HouseResult) -> f64 {
    r.cusp_speeds[1..=12]
        .iter()
        .fold(0.0_f64, |m, s| m.max(s.abs()))
}

// Alois's exact swetest case. Before the fix the C library and this port both
// emitted house 1 = 318°51'19.8492 / 3073100°/day and Ascendant / 2890205°/day.
//   swetest -b1.1.2000 -ut12:00 -house-10.46061837,66.5607089,Y -speed
#[test]
fn apc_alois_exact_case_is_capped() {
    let geolat = 66.560_708_9;
    let armc = 269.996_454_1; // ARMC 269°59'47.2346" from the b1.1.2000 12:00 UT case
    let eps = 23.437_676_7; // true obliquity of date, 23°26'15.6362"
    let r = houses_armc(armc, geolat, eps, HouseSystem::APC, None).unwrap();

    // Position must be unchanged by the speed fix (still matches C).
    assert!(
        (r.cusps[1] - 318.855_513).abs() < 1e-3,
        "cusp1 position should match C, got {}",
        r.cusps[1]
    );

    // Demonstrate why van der Ham's raw-sample guard cannot catch this: the two
    // raw cusp[1] probes differ by < 90° under swe_difdeg2n, so it stays silent.
    let darmc = (1.0 / 86400.0) * ARMCS;
    let hm = houses_armc(armc - darmc, geolat, eps, HouseSystem::APC, None).unwrap();
    let hp = houses_armc(armc + darmc, geolat, eps, HouseSystem::APC, None).unwrap();
    let difdeg2n = |a: f64, b: f64| {
        let mut d = (a - b) % 360.0;
        if d > 180.0 {
            d -= 360.0;
        } else if d <= -180.0 {
            d += 360.0;
        }
        d
    };
    // hm/hp positions come straight out of calc_h, so this is the same shoulder.
    let raw_delta1 = difdeg2n(hp.cusps[1], hm.cusps[1]).abs();
    assert!(
        raw_delta1 < 90.0,
        "the shoulder that defeats the raw-sample guard requires this < 90°, got {raw_delta1}"
    );

    // The fix: the ~3.07e6 °/day divergence is zeroed.
    assert_eq!(
        r.cusp_speeds[1], 0.0,
        "cusp1 speed should be zeroed by the domain guard, got {}",
        r.cusp_speeds[1]
    );
    // The analytic Ascendant angle speed (was 2.89e6 °/day) is zeroed too.
    assert_eq!(
        r.ascmc_speeds.ascendant, 0.0,
        "ascendant angle speed should be zeroed, got {}",
        r.ascmc_speeds.ascendant
    );
}

// Sweep ARMC across the exact tangency and confirm no speed ever exceeds the cap,
// while legitimate speeds below it are preserved.
#[test]
fn apc_sweep_across_tangency_respects_cap() {
    let eps = 23.439_291_1_f64;
    let geolat = 90.0 - eps; // ≈ 66.5607° — ecliptic tangent to horizon at ARMC=270

    let mut worst = 0.0_f64;
    let mut worst_armc = 0.0;
    for k in -200..=200 {
        let armc = 270.0 + (k as f64) * 0.00002;
        let r = houses_armc(armc, geolat, eps, HouseSystem::APC, None).unwrap();
        for s in &r.cusp_speeds[1..=12] {
            if s.abs() > worst {
                worst = s.abs();
                worst_armc = armc;
            }
        }
    }
    // Every value above the cap has been zeroed; nothing survives above it.
    assert!(
        worst <= CAP,
        "cap breached: {worst:.1} °/day at armc={worst_armc:.6} (pre-fix this was ~1.5e7)"
    );

    // At the exact tangency the pre-fix blow-up (max ~1.5e7 °/day) must be gone.
    let at_270 = houses_armc(270.0, geolat, eps, HouseSystem::APC, None).unwrap();
    assert!(
        max_abs_cusp_speed(&at_270) <= CAP,
        "armc=270 still divergent: {}",
        max_abs_cusp_speed(&at_270)
    );

    // Placidus (analytic cusp speeds) stays bounded at the identical geometry.
    if let Ok(p) = houses_armc(270.0, geolat, eps, HouseSystem::Placidus, None) {
        assert!(
            max_abs_cusp_speed(&p) <= CAP,
            "placidus cusp speed unexpectedly divergent: {}",
            max_abs_cusp_speed(&p)
        );
    }
}
