//! A partial `.se1` file set falls back to Moshier per file, not wholesale
//! (swisseph-rs/206).
//!
//! - only `sepl_18`: the planet file serves Sun/planets/Earth; the missing
//!   Moon file is replaced by C's `swi_moshmoon` inside `sweplan()` (the Earth
//!   = EMB - Moon offset and the `SE_MOON` result itself, flags keep SWIEPH).
//!   The osculating node/apogee read only the Moon file: Moshier.
//! - only `semo_18`: everything needing the planet file (incl. the Moon,
//!   whose `sweplan()` needs the barycentric Sun first) is Moshier; the
//!   osculating node/apogee stay SWIEPH.
//! - empty dir: everything Moshier. A Swiss config with no files still
//!   constructs, so BARYCTR with no ephemeris bit is a Swiss request that
//!   falls back (C's implicit SWIEPH), not the Moshier gate.
//!
//! Generator: `tests/c-gen/gen_partial_files.c` (same subsets, symlinked).

use serde::Deserialize;
use std::path::PathBuf;
use swisseph::{Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource};

#[derive(Deserialize)]
struct Case {
    scenario: String,
    body: i32,
    jd: f64,
    flags: u32,
    retflags: i32,
    serr: String,
    output: [f64; 6],
}

fn scenario_files(name: &str) -> &'static [&'static str] {
    match name {
        "sepl_only" => &["sepl_18.se1"],
        "semo_only" => &["semo_18.se1"],
        "empty" => &[],
        other => panic!("unknown scenario {other}"),
    }
}

fn scenario_dir(name: &str) -> PathBuf {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("partial-files-{name}"));
    std::fs::create_dir_all(&dir).expect("create scenario dir");
    for file in scenario_files(name) {
        let dst = dir.join(file);
        if !dst.exists() {
            std::os::unix::fs::symlink(crate::ephe_dir().join(file), &dst)
                .expect("symlink scenario file");
        }
    }
    dir
}

#[test]
fn golden_partial_files() {
    let cases: Vec<Case> = serde_json::from_str(
        &std::fs::read_to_string(super::golden_data_path("partial_files.json"))
            .expect("partial_files.json readable"),
    )
    .expect("partial_files.json parses");
    assert!(
        cases.len() >= 600,
        "expected 600+ cases, got {}",
        cases.len()
    );

    let ephs: Vec<(&str, Ephemeris)> = ["sepl_only", "semo_only", "empty"]
        .into_iter()
        .map(|name| {
            let eph = Ephemeris::new(EphemerisConfig {
                ephemeris_source: EphemerisSource::Swiss,
                ephe_path: Some(scenario_dir(name)),
                ..crate::se2_config()
            })
            .unwrap_or_else(|e| panic!("{name}: partial Swiss set loads: {e}"));
            (name, eph)
        })
        .collect();

    let mut failures = Vec::new();
    for c in &cases {
        let eph = &ephs
            .iter()
            .find(|(n, _)| *n == c.scenario)
            .expect("scenario ephemeris")
            .1;
        let body = Body::try_from(c.body).expect("body id");
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let tag = format!("{} {body:?} jd={} flags={:#x}", c.scenario, c.jd, c.flags);
        let r = match (c.retflags < 0, eph.calc(c.jd, body, flags)) {
            (true, Err(_)) => continue,
            (true, Ok(r)) => {
                failures.push(format!("{tag}: C error {:?}, Rust ok {:?}", c.serr, r.data));
                continue;
            }
            (false, Err(e)) => {
                failures.push(format!("{tag}: Rust error {e}"));
                continue;
            }
            (false, Ok(r)) => r,
        };
        // No ephemeris bit requested: C echoes none on success (and MOSEPH
        // on a fallback); Rust reports the config source (Swiss) instead.
        let ephmask = (CalcFlags::SWIEPH | CalcFlags::JPLEPH | CalcFlags::MOSEPH).bits();
        let mut want = c.retflags as u32;
        if flags.bits() & ephmask == 0 && want & ephmask == 0 {
            want |= CalcFlags::SWIEPH.bits();
        }
        if r.flags_used.bits() != want {
            failures.push(format!(
                "{tag}: flags_used {:#x} != C {want:#x}",
                r.flags_used.bits()
            ));
        }
        // calc_sweph's tolerances: positions and speeds 1e-10 (worst speed 3.5e-11,
        // swisseph-rs/290). On the Moshier fallback the osculating node/apogee carry
        // the documented Moshier speed artifact (CLAUDE.md <stateless_tolerance> §3,
        // 5e-6), and a SPEED3 Moon carries partial_install's MOSEPH_SPEED3_EPS
        // parabola amplification (measured 5.0e-8). On Swiss the node/apogee speed
        // carries the same §3 cache effect at the 1e-4-day interval: C's speed vs a
        // central difference of its own cold positions differs by 4.1e-8 (apogee,
        // jd 2378526.5, probed in swisseph-rs/290); Rust equals the cold difference.
        let moseph = r.flags_used.contains(CalcFlags::MOSEPH);
        let osc = matches!(body, Body::TrueNode | Body::OscuApogee);
        let moshier_speed3 = moseph && flags.contains(CalcFlags::SPEED3);
        for k in 0..6 {
            let eps = match (k < 3, osc, moseph, moshier_speed3) {
                (true, ..) => 1e-10,
                (false, true, true, _) => 5e-6,
                (false, true, false, _) => 5e-8,
                (false, false, _, true) => 1e-7,
                (false, false, _, false) => 1e-10,
            };
            let diff = (r.data[k] - c.output[k]).abs();
            if diff > eps {
                failures.push(format!(
                    "{tag} [{k}]: {} != C {}, diff {diff:.3e}",
                    r.data[k], c.output[k]
                ));
            }
        }
    }
    if !failures.is_empty() {
        for f in failures.iter().take(60) {
            eprintln!("{f}");
        }
        panic!("{} failures (showing first 60)", failures.len());
    }
}
