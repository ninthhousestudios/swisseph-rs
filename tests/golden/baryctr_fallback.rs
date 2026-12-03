//! `SEFLG_BARYCTR` with a requested Swiss/JPL ephemeris that is not installed
//! (swisseph-rs/211).
//!
//! C's "barycentric Moshier positions are not supported." gate (sweph.c:660)
//! tests the REQUESTED `SEFLG_MOSEPH` bit before any fallback. With SWIEPH,
//! JPLEPH or no ephemeris bit requested and no files, the gate does not fire:
//! the nodes and apsides return zeros with the requested flags kept. A
//! MOSEPH request trips the gate for every body.
//!
//! Known divergence, asserted rather than skipped (swisseph-rs/212): C falls
//! the planets back to Moshier and computes Moshier's heliocentric frame as
//! "barycentric" (Moon/Mars/Earth OK, the Sun ERR); Rust's Moshier backend
//! rejects BARYCTR with `Error::UnsupportedFlags`.
//! Generator: `tests/c-gen/gen_baryctr_fallback.c` (empty ephemeris dir).

use serde::Deserialize;
use swisseph::{Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource, Error};

#[derive(Deserialize)]
struct Case {
    body: i32,
    jd: f64,
    flags: u32,
    retflag: i32,
    serr: String,
    output: [f64; 6],
}

const MOSHIER_GATE: &str = "barycentric Moshier positions are not supported.";

#[test]
fn baryctr_fallback_matches_c() {
    let cases: Vec<Case> = serde_json::from_str(
        &std::fs::read_to_string(super::golden_data_path("baryctr_fallback.json")).unwrap(),
    )
    .unwrap();
    // An `Ephemeris` with no files is Moshier-configured (a Swiss config
    // without files fails construction), so `flags` alone carries the
    // Swiss/JPL request, as C's do.
    let eph = Ephemeris::new(EphemerisConfig::default()).unwrap();

    let mut failures = Vec::new();
    for c in &cases {
        let body = Body::try_from(c.body).unwrap();
        let flags = CalcFlags::from_bits_truncate(c.flags);
        // No EPHMASK bit: C's implicit default is SWIEPH, Rust's is the config
        // source (Moshier here) — covered by the test below instead.
        if !flags.intersects(CalcFlags::SWIEPH | CalcFlags::JPLEPH | CalcFlags::MOSEPH) {
            continue;
        }
        let tag = format!("{body:?} jd={} flags={:#x}", c.jd, c.flags);
        let got = eph.calc(c.jd, body, flags);
        match got {
            Ok(r) if c.retflag >= 0 => {
                if r.flags_used.bits() as i32 != c.retflag {
                    failures.push(format!(
                        "{tag}: flags_used {:#x} != C {:#x}",
                        r.flags_used.bits(),
                        c.retflag
                    ));
                }
                if r.data != c.output {
                    failures.push(format!("{tag}: {:?} != C {:?}", r.data, c.output));
                }
            }
            Err(Error::CError(msg)) if c.retflag < 0 && c.serr == MOSHIER_GATE => {
                if msg != MOSHIER_GATE {
                    failures.push(format!("{tag}: serr {msg:?}"));
                }
            }
            // C ERR on the fallback (the Sun): the missing-file serr is not ported.
            Err(_) if c.retflag < 0 => {}
            // swisseph-rs/212: C computes Moshier-heliocentric-as-barycentric.
            Err(Error::UnsupportedFlags(f))
                if f == CalcFlags::BARYCTR
                    && matches!(body, Body::Moon | Body::Mars | Body::Earth) => {}
            other => failures.push(format!(
                "{tag}: Rust {:?} vs C rc={} serr={:?}",
                other.map(|r| (r.data, r.flags_used)),
                c.retflag,
                c.serr
            )),
        }
    }
    assert!(
        failures.is_empty(),
        "{} failures:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

/// A config-level Moshier source with no ephemeris bit in `flags` is a
/// requested Moshier: the gate fires (the `unwrap_or(config)` half of the fix).
#[test]
fn baryctr_moshier_config_default_is_gated() {
    let eph = Ephemeris::new(EphemerisConfig::default()).unwrap();
    assert_eq!(eph.config().ephemeris_source, EphemerisSource::Moshier);
    for body in [Body::MeanNode, Body::IntpApogee, Body::Mars] {
        match eph.calc(2451545.0, body, CalcFlags::BARYCTR | CalcFlags::SPEED) {
            Err(Error::CError(m)) => assert_eq!(m, MOSHIER_GATE, "{body:?}"),
            other => panic!("{body:?}: {:?}", other.map(|r| r.data)),
        }
    }
}
