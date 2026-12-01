//! JPL → Moshier fallback on `BEYOND_EPH_LIMITS` (swisseph-rs/184).
//!
//! C falls back to Moshier when the JPL file does not cover `tjd` (or the
//! light-time point) and `tjd` is inside the Moshier window, returning
//! `flags_used` with MOSEPH in place of JPLEPH. Unreachable with de441 (its
//! range contains the Moshier window), so this uses de200.eph
//! (2305424.5..2513392.5), whose edges sit inside the window. Covers main
//! planets, Moon, true node, asteroid, fictitious body and planet moon at both
//! edges, the light-time straddle, and tjd outside the Moshier window (error).
//! Generator: `tests/c-gen/gen_jpl_moshier_fallback.c`.
//!
//! de200.eph is not shipped; copy it into `ephe/` (the test panics without it).

use serde::Deserialize;
use swisseph::{Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource};

#[derive(Deserialize)]
struct Case {
    body: i32,
    jd: f64,
    flags: u32,
    retflag: i32,
    output: [f64; 6],
}

const START: f64 = 2305424.5;

/// (position, speed) tolerance per C outcome and body.
fn tolerance(kind: &str, body: Body, flags: CalcFlags) -> (f64, f64) {
    match (kind, body) {
        // DE200 is denum 200: C skips the ICRS frame bias, the port does not yet
        // (swisseph-rs/185). ~23 mas; amplified ~10x for the node.
        ("JPL", Body::TrueNode) => (5e-5, 1e-5),
        ("JPL", _) => (1e-5, 1e-5),
        // Moshier node speed: CLAUDE.md <stateless_tolerance> section 3.
        ("MOS", Body::TrueNode) => (1e-9, 5e-6),
        // Stateful-C Moshier asteroid / fictitious class (tests/golden/asteroid.rs).
        ("MOS", Body::Ceres | Body::Fictitious(_)) => (5e-7, 1e-7),
        // Known Moshier planet-moon pipeline gap (tests/golden/plmoon.rs moseph_tolerance).
        ("MOS", Body::PlanetMoon(_)) => (5e-2, 1e-4),
        // After a light-time-point fallback C's deflection reads the stale JPL Sun
        // (psdp->x) left by the successful tjd evaluation: ~2e-9 deg for Mars. The
        // NOGDEFL cases match at 1e-9, isolating the residue to deflection.
        ("MOS", _) if !flags.contains(CalcFlags::NOGDEFL) => (5e-9, 1e-7),
        _ => (1e-9, 1e-7),
    }
}

#[test]
fn jpl_moshier_fallback_matches_c() {
    let cases: Vec<Case> = serde_json::from_str(
        &std::fs::read_to_string(super::golden_data_path("jpl_moshier_fallback.json")).unwrap(),
    )
    .unwrap();
    let eph = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Jpl,
        ephe_path: Some(crate::ephe_dir()),
        jpl_filename: Some("de200.eph".into()),
        planet_moon_numbers: vec![9501],
        ..EphemerisConfig::default()
    })
    .expect("de200.eph required in ephe/");

    let mut failures = Vec::new();
    let (mut errs, mut fallbacks, mut jpl) = (0, 0, 0);
    for c in &cases {
        let body = Body::try_from(c.body).unwrap();
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let kind = if c.retflag < 0 {
            "ERR"
        } else if c.retflag & CalcFlags::MOSEPH.bits() as i32 != 0 {
            "MOS"
        } else {
            "JPL"
        };
        let label = format!("[C {kind}] body={body:?} jd={} flags={flags:?}", c.jd);
        let res = eph.calc(c.jd, body, flags);
        if c.retflag < 0 {
            if let Ok(r) = res {
                failures.push(format!("{label}: C errors, got {:?}", r.data));
            }
            errs += 1;
            continue;
        }
        let r = match res {
            Ok(r) => r,
            Err(e) => {
                failures.push(format!("{label}: C succeeds (rc={}), got {e}", c.retflag));
                continue;
            }
        };
        if r.flags_used.bits() as i32 != c.retflag {
            failures.push(format!(
                "{label}: retflag C={} Rust={}",
                c.retflag,
                r.flags_used.bits()
            ));
        }
        if c.retflag & CalcFlags::MOSEPH.bits() as i32 != 0 {
            fallbacks += 1;
        } else {
            jpl += 1;
        }
        // C's non-SPEED fictitious result after a light-time-point fallback adds the
        // STALE JPL barycentric Sun (psdp->x, written by the Earth's jplplan before
        // app_pos_etc_sun failed) to a Moshier heliocentric orbit in swi_osc_el_plan
        // (swemplan.c:680) — ~0.01 deg off for Cupido. Its SPEED path re-evaluates the
        // Sun and is correct; compare against C's SPEED case at the same jd instead.
        let expected = if matches!(body, Body::Fictitious(_))
            && kind == "MOS"
            && !flags.contains(CalcFlags::SPEED)
            && c.jd > START
        {
            &cases
                .iter()
                .find(|o| {
                    o.body == c.body
                        && o.jd == c.jd
                        && o.flags == (CalcFlags::JPLEPH | CalcFlags::SPEED).bits()
                })
                .expect("SPEED twin case")
                .output
        } else {
            &c.output
        };
        let ncomp = if flags.contains(CalcFlags::SPEED) {
            6
        } else {
            3
        };
        for k in 0..ncomp {
            let (pos_eps, spd_eps) = tolerance(kind, body, flags);
            let eps = if k < 3 { pos_eps } else { spd_eps };
            let diff = (expected[k] - r.data[k]).abs();
            if diff > eps {
                failures.push(format!(
                    "{label}[{k}]: C={} Rust={} diff={diff:e} eps={eps:e}",
                    expected[k], r.data[k]
                ));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} failures:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert_eq!((errs, fallbacks, jpl), (60, 127, 93));
}
