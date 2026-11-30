//! `.se1` file selection at every 600-year file boundary (swisseph-rs/168).
//!
//! C 2.10.04 chooses the file for every evaluation of one `swe_calc` by the calc
//! date plus the first-day rule, and is history-independent; the generator
//! (`tests/c-gen/gen_file_boundary.c`) therefore runs WITHOUT `swe_close()`
//! between cases. The stateless port must match each case at the standard
//! tolerances — no boundary relaxation.

use serde::Deserialize;
use swisseph::{Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource};

#[derive(Deserialize)]
struct Case {
    body: i32,
    body_name: String,
    jd: f64,
    flags: u32,
    flag_name: String,
    retflags: u32,
    output: [f64; 6],
}

fn body_from_c_id(id: i32) -> Body {
    match id {
        0 => Body::Sun,
        1 => Body::Moon,
        2 => Body::Mercury,
        5 => Body::Jupiter,
        9 => Body::Pluto,
        17 => Body::Ceres,
        _ => panic!("unexpected body id {id}"),
    }
}

#[test]
fn golden_file_boundary() {
    let eph = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ephe_path: Some(crate::ephe_dir()),
        ..EphemerisConfig::default()
    })
    .expect("Swiss ephemeris loads");
    let path = super::golden_data_path("file_boundary.json");
    let cases: Vec<Case> =
        serde_json::from_str(&std::fs::read_to_string(&path).expect("file_boundary.json readable"))
            .expect("file_boundary.json parses");
    assert!(
        cases.len() >= 3500,
        "expected 3500+ cases, got {}",
        cases.len()
    );

    let mut failures = Vec::new();
    for (i, c) in cases.iter().enumerate() {
        let label = format!("case {i} {} jd={:.5} {}", c.body_name, c.jd, c.flag_name);
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let result = match eph.calc(c.jd, body_from_c_id(c.body), flags) {
            Ok(r) => r,
            Err(e) => {
                failures.push(format!("{label}: error: {e}"));
                continue;
            }
        };
        let ephmask = (CalcFlags::MOSEPH | CalcFlags::SWIEPH | CalcFlags::JPLEPH).bits();
        if result.flags_used.bits() & ephmask != c.retflags & ephmask {
            failures.push(format!(
                "{label}: ephemeris flags {:#x}, C {:#x}",
                result.flags_used.bits() & ephmask,
                c.retflags & ephmask
            ));
        }
        for k in 0..6 {
            let diff = (c.output[k] - result.data[k]).abs();
            // Positions 1e-10 as in calc_sweph; speeds 1e-7 for the documented
            // deflection-speed geometry (CLAUDE.md <stateless_tolerance> §1).
            let eps = if k < 3 { 1e-10 } else { 1e-7 };
            if diff > eps {
                failures.push(format!(
                    "{label} [{k}]: expected {:.15e}, got {:.15e}, diff {diff:.3e}",
                    c.output[k], result.data[k]
                ));
            }
        }
    }
    if !failures.is_empty() {
        for f in failures.iter().take(40) {
            eprintln!("{f}");
        }
        panic!("{} element failures (showing first 40)", failures.len());
    }
}
