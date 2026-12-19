//! JPL Moon at the DE file's start edge (swisseph-rs/169).
//!
//! C 2.10.04 `app_pos_etc_moon` returns `BEYOND_EPH_LIMITS` when the
//! light-time-retarded epoch precedes the JPL file start (before, it computed
//! from unset `xx[]`/`xe[]`). `swecalc` then falls back to Moshier only when
//! `tjd` is inside `MOSHLUEPH_START..END`; de441 starts far outside that
//! window, so C errors there and so must we. Cases straddle the ~1.56e-5 d
//! Moon light-time: apparent errors until the retarded epoch is in range,
//! TRUEPOS (no retardation) succeeds from `tjd == start`, SPEED errors with
//! the apparent position. Generator: `tests/c-gen/gen_jpl_moon_edge.c`.

use serde::Deserialize;
use swisseph::{Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource, Error};

#[derive(Deserialize)]
struct EdgeCase {
    jd: f64,
    flags: u32,
    retflag: i32,
    output: [f64; 6],
}

#[test]
fn jpl_moon_at_de_start_edge_matches_c() {
    let cases: Vec<EdgeCase> = serde_json::from_str(
        &std::fs::read_to_string(super::golden_data_path("jpl_moon_edge.json")).unwrap(),
    )
    .unwrap();
    let eph = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Jpl,
        ..crate::se3_config()
    })
    .expect("de441.eph required in ephe/");

    assert_eq!(cases.len(), 18);
    let (mut errs, mut oks) = (0, 0);
    for c in &cases {
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let label = format!("jd={} flags={flags:?}", c.jd);
        let res = eph.calc(c.jd, Body::Moon, flags);
        if c.retflag < 0 {
            assert!(
                matches!(res, Err(Error::BeyondEphemerisLimits { .. })),
                "{label}: C errors, got {:?}",
                res.as_ref().map(|r| r.data)
            );
            errs += 1;
            continue;
        }
        let r = res.unwrap_or_else(|e| panic!("{label}: C succeeds, got {e}"));
        assert_eq!(r.flags_used.bits() as i32, c.retflag, "{label}: retflag");
        for k in 0..6 {
            // Speeds match C exactly (swisseph-rs/290 measured 0).
            let eps = if k < 3 { 1e-9 } else { 1e-10 };
            super::assert_f64_eps(&format!("{label}[{k}]"), c.output[k], r.data[k], eps);
        }
        oks += 1;
    }
    assert_eq!((errs, oks), (9, 9));
}
