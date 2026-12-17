//! Apparent Moon around Earth (EMB) segment boundaries of the Swiss files (swisseph-rs/264).
//!
//! Adjacent EMB segments differ by some 10 m. Until SE3 3.01.00 the Earth at `t` and at
//! `t - dt` came from different segments during the light-time (~1.3 s) after a boundary, a
//! step of up to 47 mas. The generator (`tests/c-gen/gen_moon_segment_boundary.c`) samples
//! the Moon every 0.2 s across boundaries, at standard tolerances.

use serde::Deserialize;
use swisseph::{Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource, TopoPosition};

#[derive(Deserialize)]
struct MoonCase {
    kind: String,
    boundary: f64,
    jd: f64,
    flags: u32,
    flag_name: String,
    output: [f64; 6],
}

#[derive(Deserialize)]
struct CrossCase {
    x2cross: f64,
    jd_start: f64,
    jd_result: f64,
}

#[derive(Deserialize)]
struct GoldenData {
    moon: Vec<MoonCase>,
    mooncross: Vec<CrossCase>,
}

fn load() -> GoldenData {
    let path = super::golden_data_path("moon_segment_boundary.json");
    serde_json::from_str(&std::fs::read_to_string(path).expect("golden JSON readable"))
        .expect("golden JSON parses")
}

fn se3_ephemeris() -> Ephemeris {
    Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        topographic: Some(TopoPosition {
            longitude: 8.55,
            latitude: 47.37,
            altitude: 400.0,
        }),
        ..crate::se3_config()
    })
    .expect("Swiss ephemeris loads")
}

#[test]
fn golden_moon_segment_boundary() {
    let eph = se3_ephemeris();
    let cases = load().moon;
    assert_eq!(cases.len(), 11 * 30 * 7);
    let mut failures = Vec::new();
    for c in &cases {
        let r = eph
            .calc(c.jd, Body::Moon, CalcFlags::from_bits_truncate(c.flags))
            .unwrap_or_else(|e| panic!("{} jd={}: {e}", c.flag_name, c.jd));
        for k in 0..6 {
            let diff = (c.output[k] - r.data[k]).abs();
            // As file_boundary.rs: positions 1e-10, speeds 1e-7.
            let eps = if k < 3 { 1e-10 } else { 1e-7 };
            if diff > eps {
                failures.push(format!(
                    "{} {:.6} {:+.1} s {} [{k}]: expected {:.15e}, got {:.15e}, diff {diff:.3e}",
                    c.kind,
                    c.boundary,
                    (c.jd - c.boundary) * 86400.0,
                    c.flag_name,
                    c.output[k],
                    r.data[k]
                ));
            }
        }
    }
    for f in failures.iter().take(40) {
        eprintln!("{f}");
    }
    assert!(failures.is_empty(), "{} element failures", failures.len());
}

#[test]
fn golden_mooncross_segment_boundary() {
    let eph = se3_ephemeris();
    for c in load().mooncross {
        let jd = eph
            .mooncross_ut(c.x2cross, c.jd_start, CalcFlags::SWIEPH)
            .expect("mooncross_ut converges");
        // 1e-9 day = 0.09 ms, two f64 steps at this date; the old step gave 8.4e-8.
        let diff = (jd - c.jd_result).abs();
        assert!(diff < 1e-9, "got {jd}, expected {}", c.jd_result);
    }
}
