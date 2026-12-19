//! Star-based sidereal ayanamsa (True Citra) at `.se1` file boundaries
//! (swisseph-rs/182).
//!
//! The ayanamsa's `swe_fixstar` runs inside `swe_calc`, so C chooses the file
//! for the star's Earth/Sun evaluations by the outer calc date. Calc dates sit
//! in each sepl file's first-day window (`jd0 + 1 ± eps`), where an inner
//! evaluation (e.g. `tjd - FIXSTAR_DT`) and the calc date straddle `tfstart + 1`.
//! The `ayanamsa` cases pin the other side: a direct `swe_get_ayanamsa_ex` runs
//! outside any `swe_calc`, so each evaluation chooses by its own date.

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

#[derive(Deserialize)]
struct AyaCase {
    jd: f64,
    daya: f64,
}

#[derive(Deserialize)]
struct GoldenData {
    calc: Vec<Case>,
    ayanamsa: Vec<AyaCase>,
}

fn body_from_c_id(id: i32) -> Body {
    match id {
        0 => Body::Sun,
        1 => Body::Moon,
        4 => Body::Mars,
        _ => panic!("unexpected body id {id}"),
    }
}

#[test]
fn golden_fixstar_aya_boundary() {
    let mut cfg = EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ..crate::se3_config()
    };
    cfg.set_sidereal_mode(27, 0.0, 0.0); // SE_SIDM_TRUE_CITRA
    let eph = Ephemeris::new(cfg).expect("Swiss ephemeris loads");
    let path = super::golden_data_path("fixstar_aya_boundary.json");
    let data: GoldenData = serde_json::from_str(
        &std::fs::read_to_string(&path).expect("fixstar_aya_boundary.json readable"),
    )
    .expect("fixstar_aya_boundary.json parses");
    let cases = &data.calc;
    assert!(
        cases.len() >= 1500,
        "expected 1500+ calc cases, got {}",
        cases.len()
    );
    assert!(
        data.ayanamsa.len() >= 250,
        "expected 250+ ayanamsa cases, got {}",
        data.ayanamsa.len()
    );

    let mut max = [0.0f64; 6];
    let mut failures = Vec::new();
    for (i, c) in cases.iter().enumerate() {
        let label = format!("case {i} {} jd={:.6} {}", c.body_name, c.jd, c.flag_name);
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
            max[k] = max[k].max(diff);
            // Positions and SPEED speeds 1e-10 (worst speed 2.8e-11). SPEED3 speeds
            // 2e-9: the outer samples' longitudes differ from C by 1-2 ULP, which
            // the (x2 - x0) / 2dt quotient turns into 5.7e-10 / 1.14e-9 (swisseph-rs/290).
            let eps = match (k < 3, c.flag_name == "speed3") {
                (true, _) | (false, false) => 1e-10,
                (false, true) => 2e-9,
            };
            if diff > eps {
                failures.push(format!(
                    "{label} [{k}]: expected {:.15e}, got {:.15e}, diff {diff:.3e}",
                    c.output[k], result.data[k]
                ));
            }
        }
    }
    let mut max_aya = 0.0f64;
    for c in &data.ayanamsa {
        match eph.get_ayanamsa_ex(c.jd, CalcFlags::SWIEPH) {
            Ok(daya) => {
                let diff = (daya - c.daya).abs();
                max_aya = max_aya.max(diff);
                if diff > 1e-10 {
                    failures.push(format!(
                        "ayanamsa jd={:.6}: expected {:.15e}, got {daya:.15e}, diff {diff:.3e}",
                        c.jd, c.daya
                    ));
                }
            }
            Err(e) => failures.push(format!("ayanamsa jd={:.6}: error: {e}", c.jd)),
        }
    }
    eprintln!("fixstar_aya_boundary max |diff| ayanamsa: {max_aya:.3e}");
    eprintln!("fixstar_aya_boundary max |diff| per component: {max:?}");
    if !failures.is_empty() {
        for f in failures.iter().take(40) {
            eprintln!("{f}");
        }
        panic!("{} element failures (showing first 40)", failures.len());
    }
}
