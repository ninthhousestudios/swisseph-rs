//! SE1 evaluation at exactly a body's file `tfend` (swisseph-rs/169).
//!
//! C 2.10.04 `get_new_segment` clamps `iseg == nndx` (one past the last
//! segment, reachable because the range check accepts `jd == tfend`) to
//! `nndx - 1`. Numbered-asteroid files are single files, so C's file selection
//! cannot step to a neighbour and `swe_calc` at `tfend` evaluates that edge.
//! Generator: `tests/c-gen/gen_tfend_edge.c`.

use serde::Deserialize;
use swisseph::{Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource};

#[derive(Deserialize)]
struct EdgeCase {
    body: i32,
    jd: f64,
    flags: u32,
    retflag: u32,
    output: [f64; 6],
}

#[test]
fn asteroid_at_exact_file_tfend_matches_c() {
    let cases: Vec<EdgeCase> = serde_json::from_str(
        &std::fs::read_to_string(super::golden_data_path("tfend_edge.json")).unwrap(),
    )
    .unwrap();
    let eph = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ephe_path: Some(crate::ephe_dir()),
        asteroid_numbers: cases.iter().map(|c| c.body - 10000).collect(),
        ..EphemerisConfig::default()
    })
    .unwrap();

    assert_eq!(cases.len(), 4);
    for c in &cases {
        let label = format!("body={} jd={}", c.body, c.jd);
        let body = Body::try_from(c.body).unwrap();
        let r = eph
            .calc(c.jd, body, CalcFlags::from_bits_truncate(c.flags))
            .unwrap_or_else(|e| panic!("{label}: {e}"));
        assert_eq!(
            r.flags_used,
            CalcFlags::from_bits_truncate(c.retflag),
            "{label}: retflag"
        );
        for k in 0..3 {
            super::assert_f64_eps(&format!("{label}[{k}]"), c.output[k], r.data[k], 1e-9);
        }
    }
}
