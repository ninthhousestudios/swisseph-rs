//! `.se1` file selection with a partial install: only `sepl_18.se1` +
//! `semo_18.se1` (swisseph-rs/181).
//!
//! C 2.10.04 `sweph()` returns `NOT_AVAILABLE` when the file named for the
//! selection date is not installed, even if an installed file covers the
//! evaluation date (the overlap past a nominal block end), and `swecalc` falls
//! back to Moshier. The generator (`tests/c-gen/gen_partial_install.c`) builds
//! the same two-file subset from symlinks into `ephe/`; this test builds it
//! under `CARGO_TARGET_TMPDIR`.
//!
//! Known divergence, asserted rather than skipped: the first `FIRST_DAY_WINDOW`
//! days of `sepl_18` (its predecessor `sepl_12` absent). There the light-time
//! epoch falls before `tfstart`, C's `sweph()` returns `NOT_AVAILABLE`, and C
//! redoes the planet with Moshier while reusing state from the aborted SWIEPH
//! pass (Mars up to 1.03e-8 deg off C's own pure-Moshier result; sweph.c:1129)
//! or, for the Moon, returns ERR. Rust falls back to a clean Moshier
//! computation. Mixed-backend SPEED3 stencils at this edge: `speed3_edge.rs`
//! (swisseph-rs/42).

use serde::Deserialize;
use std::path::PathBuf;
use swisseph::{Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource};

/// The installed subset: must match `subset[]` in the generator.
const SUBSET: [&str; 2] = ["sepl_18.se1", "semo_18.se1"];

/// `sepl_18.se1` tfstart (= 1800-01-01 0h): the start of this install's
/// planet coverage, whose predecessor file is absent.
const SEPL_TFSTART: f64 = 2_378_496.5;
/// Covers every one-way light-time (Pluto ~0.23 d).
const FIRST_DAY_WINDOW: f64 = 0.3;
/// Known C mixed-state divergence bound on positions in the window (measured 1.03e-8).
const WINDOW_POS_EPS: f64 = 2e-8;
/// Window bound on SPEED speeds: C's analytic Moshier speed after the aborted
/// SWIEPH pass, the same mixed-state divergence as the positions (measured 1.04e-8).
const WINDOW_SPEED_EPS: f64 = 2e-8;
/// Speed bound for SPEED3 results computed by Moshier: Rust's pure-Moshier
/// Moon SPEED3 at 1800 differs from C's pure-Moshier by 1.2e-7 independent of
/// file selection (no file involved), just above the calc golden's 1e-7. This
/// is FP noise, not a bug. The three Moon samples differ from C's by ~1.5e-12
/// deg each, and C's t+dt parabola derivative amplifies that by ~4/dt = 8e4
/// (docs/golden-testing.md § FP fidelity item 5, swisseph-rs/183).
const MOSEPH_SPEED3_EPS: f64 = 2e-7;

#[derive(Deserialize)]
struct Case {
    body: i32,
    body_name: String,
    edge: String,
    jd: f64,
    flags: u32,
    flag_name: String,
    retflags: i32,
    output: [f64; 6],
}

fn body_from_c_id(id: i32) -> Body {
    match id {
        0 => Body::Sun,
        1 => Body::Moon,
        4 => Body::Mars,
        9 => Body::Pluto,
        _ => panic!("unexpected body id {id}"),
    }
}

pub(super) fn subset_dir() -> PathBuf {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("partial-install-18");
    std::fs::create_dir_all(&dir).expect("create subset dir");
    for name in SUBSET {
        let dst = dir.join(name);
        if !dst.exists() {
            std::os::unix::fs::symlink(crate::ephe_dir().join(name), &dst)
                .expect("symlink subset file");
        }
    }
    dir
}

#[test]
fn golden_partial_install() {
    let eph = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ephe_path: Some(subset_dir()),
        ..crate::se2_config()
    })
    .expect("partial Swiss install loads");
    let path = super::golden_data_path("partial_install.json");
    let cases: Vec<Case> = serde_json::from_str(
        &std::fs::read_to_string(&path).expect("partial_install.json readable"),
    )
    .expect("partial_install.json parses");
    assert!(
        cases.len() >= 500,
        "expected 500+ cases, got {}",
        cases.len()
    );

    let moshier = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Moshier,
        ..crate::se2_config()
    })
    .expect("Moshier ephemeris");
    let ephmask = (CalcFlags::MOSEPH | CalcFlags::SWIEPH | CalcFlags::JPLEPH).bits();
    let mut failures = Vec::new();
    let mut window_cases = 0;
    for (i, c) in cases.iter().enumerate() {
        let label = format!(
            "case {i} {} {} jd={:.5} {}",
            c.body_name, c.edge, c.jd, c.flag_name
        );
        let body = body_from_c_id(c.body);
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let result = eph.calc(c.jd, body, flags);
        // Window cases are those where C fell back (or failed) because the
        // body's light-time epoch precedes tfstart; later in the window C is
        // back on SWIEPH and the case is checked normally.
        let c_fell_back = c.retflags < 0 || c.retflags as u32 & CalcFlags::MOSEPH.bits() != 0;
        let in_window =
            c_fell_back && (SEPL_TFSTART..SEPL_TFSTART + FIRST_DAY_WINDOW).contains(&c.jd);

        if in_window {
            // Rust: a clean Moshier fallback, positions bit-identical to the
            // Moshier backend. A SPEED3 stencil point past tfstart may be on
            // SWIEPH, as in C (mixed stencil, tests/golden/speed3_edge.rs), so
            // its speed carries C's position contamination over 2dt.
            window_cases += 1;
            let mos_flags = (flags - CalcFlags::SWIEPH) | CalcFlags::MOSEPH;
            let clean = moshier.calc(c.jd, body, mos_flags).expect("Moshier calc");
            match &result {
                Ok(r)
                    if r.flags_used.bits() & ephmask == CalcFlags::MOSEPH.bits()
                        && r.data[..3] == clean.data[..3] => {}
                Ok(r) => failures.push(format!(
                    "{label}: window case not the clean Moshier result (flags {:#x})",
                    r.flags_used.bits()
                )),
                Err(e) => failures.push(format!("{label}: window case error: {e}")),
            }
            if let (false, Ok(r)) = (c.retflags < 0, &result) {
                let speed_eps = if flags.contains(CalcFlags::SPEED3) {
                    2.0 * WINDOW_POS_EPS
                        / (2.0
                            * swisseph::calc::speed3_interval(
                                body,
                                crate::se2_config().se2_semantics,
                            ))
                } else {
                    WINDOW_SPEED_EPS
                };
                for k in 0..6 {
                    let diff = (c.output[k] - r.data[k]).abs();
                    let eps = if k < 3 { WINDOW_POS_EPS } else { speed_eps };
                    if diff > eps {
                        failures.push(format!("{label} [{k}]: window diff {diff:.3e}"));
                    }
                }
            }
            continue;
        }

        let r = match (c.retflags < 0, result) {
            (true, Err(_)) => continue,
            (true, Ok(r)) => {
                failures.push(format!(
                    "{label}: C error, Rust ok with flags {:#x}",
                    r.flags_used.bits()
                ));
                continue;
            }
            (false, Err(e)) => {
                failures.push(format!("{label}: error: {e}"));
                continue;
            }
            (false, Ok(r)) => r,
        };
        let retflags = c.retflags as u32;
        if r.flags_used.bits() & ephmask != retflags & ephmask {
            failures.push(format!(
                "{label}: ephemeris flags {:#x}, C {:#x}",
                r.flags_used.bits() & ephmask,
                retflags & ephmask
            ));
        }
        let moseph_speed3 =
            flags.contains(CalcFlags::SPEED3) && r.flags_used.contains(CalcFlags::MOSEPH);
        for k in 0..6 {
            let diff = (c.output[k] - r.data[k]).abs();
            // As file_boundary: positions and speeds 1e-10 (worst speed 4.5e-11,
            // swisseph-rs/290).
            let eps = match (k < 3, moseph_speed3) {
                (true, _) => 1e-10,
                (false, true) => MOSEPH_SPEED3_EPS,
                (false, false) => 1e-10,
            };
            if diff > eps {
                failures.push(format!(
                    "{label} [{k}]: expected {:.15e}, got {:.15e}, diff {diff:.3e}",
                    c.output[k], r.data[k]
                ));
            }
        }
    }
    assert!(window_cases > 0, "no cases in the first-day window");
    if !failures.is_empty() {
        for f in failures.iter().take(60) {
            eprintln!("{f}");
        }
        panic!("{} element failures (showing first 60)", failures.len());
    }
}
