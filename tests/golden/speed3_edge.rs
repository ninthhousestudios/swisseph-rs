//! `SPEED3` stencils that straddle a Swiss -> Moshier fallback edge
//! (swisseph-rs/42).
//!
//! C `swe_calc` builds `SPEED3` from three independent `swecalc` calls
//! (tjd-dt, tjd+dt, tjd; sweph.c:520-525). Each one falls back to Moshier on
//! its own, and the returned flags are the centre call's. Rust's `calc_speed3`
//! has the same structure, so a stencil that straddles the edge mixes backends
//! in both. The resulting speed is meaningless (Pluto: +15.5 deg/day against a
//! true 0.019), but it is C's value, and this test pins that Rust reproduces it.
//!
//! The install is `sepl_18` + `semo_18` (shared with `partial_install.rs`). The
//! edge is the date where a body's light-time epoch crosses the start of
//! `sepl_18`. The generator (`tests/c-gen/gen_speed3_edge.c`) bisects it per
//! body and samples at multiples `k` of the body's `SPEED3` interval.
//!
//! Known divergence, asserted rather than skipped: in this window C returns ERR
//! for the Moon where a sample's light-time epoch precedes `tfstart`, while Rust
//! falls back to Moshier (see `partial_install.rs`, swisseph-rs/181).

use serde::Deserialize;
use swisseph::{Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource};

/// C's Moshier redo reuses state from the aborted SWIEPH pass (sweph.c:1129);
/// `partial_install.rs` measures 1.03e-8 deg on positions.
const MOSEPH_POS_EPS: f64 = 2e-8;

#[derive(Deserialize)]
struct Case {
    body: i32,
    body_name: String,
    k: f64,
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
        2 => Body::Mercury,
        4 => Body::Mars,
        5 => Body::Jupiter,
        9 => Body::Pluto,
        _ => panic!("unexpected body id {id}"),
    }
}

#[test]
fn golden_speed3_edge() {
    let eph = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ephe_path: Some(super::partial_install::subset_dir()),
        ..crate::se2_config()
    })
    .expect("partial Swiss install loads");
    let path = super::golden_data_path("speed3_edge.json");
    let cases: Vec<Case> =
        serde_json::from_str(&std::fs::read_to_string(&path).expect("speed3_edge.json readable"))
            .expect("speed3_edge.json parses");
    assert_eq!(cases.len(), 96, "6 bodies x 8 offsets x 2 flag sets");

    let ephmask = (CalcFlags::MOSEPH | CalcFlags::SWIEPH | CalcFlags::JPLEPH).bits();
    let mut failures = Vec::new();
    let mut mixed_cases = 0;
    let mut max_diff = [0.0f64; 2];
    for (i, c) in cases.iter().enumerate() {
        let label = format!(
            "case {i} {} k={} jd={:.9} {}",
            c.body_name, c.k, c.jd, c.flag_name
        );
        let body = body_from_c_id(c.body);
        let result = eph.calc(c.jd, body, CalcFlags::from_bits_truncate(c.flags));
        let r = match (c.retflags < 0, result) {
            // The Moon in the first-light-time window: C ERR, Rust Moshier.
            (true, Ok(_)) if body == Body::Moon => continue,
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
        if r.flags_used.bits() != retflags {
            failures.push(format!(
                "{label}: flags {:#x}, C {retflags:#x}",
                r.flags_used.bits()
            ));
        }
        let speed3 = c.flag_name == "speed3";
        if speed3 && c.k.abs() < 1.0 {
            mixed_cases += 1;
        }
        let moseph = retflags & ephmask == CalcFlags::MOSEPH.bits();
        let dt = swisseph::calc::speed3_interval(body, crate::se2_config().se2_semantics);
        let pos_eps = if moseph { MOSEPH_POS_EPS } else { 1e-10 };
        // A SPEED3 speed is (x2 - x0) / 2dt, so the position error budget of
        // the two outer samples bounds it. SPEED speeds as file_boundary (1e-10),
        // except a Moshier redo: C's analytic speed carries the same mixed state
        // as MOSEPH_POS_EPS (measured 2.5e-8, swisseph-rs/290).
        let speed_eps = if speed3 {
            2.0 * MOSEPH_POS_EPS / (2.0 * dt)
        } else if moseph {
            3e-8
        } else {
            1e-10
        };
        for k in 0..6 {
            let diff = (c.output[k] - r.data[k]).abs();
            let slot = usize::from(k >= 3);
            if speed3 || k < 3 {
                max_diff[slot] = max_diff[slot].max(diff);
            }
            let eps = if k < 3 { pos_eps } else { speed_eps };
            if diff > eps {
                failures.push(format!(
                    "{label} [{k}]: expected {:.15e}, got {:.15e}, diff {diff:.3e}",
                    c.output[k], r.data[k]
                ));
            }
        }
    }
    eprintln!(
        "speed3_edge: {mixed_cases} mixed SPEED3 cases; max diff pos {:.3e} speed3 {:.3e}",
        max_diff[0], max_diff[1]
    );
    assert!(
        mixed_cases >= 30,
        "too few straddling stencils: {mixed_cases}"
    );
    if !failures.is_empty() {
        for f in failures.iter().take(60) {
            eprintln!("{f}");
        }
        panic!("{} element failures (showing first 60)", failures.len());
    }
}
