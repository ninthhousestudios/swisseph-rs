//! `SEFLG_BARYCTR` with a requested Swiss/JPL ephemeris that is not installed
//! (swisseph-rs/211).
//!
//! C's "barycentric Moshier positions are not supported." gate (sweph.c:660)
//! tests the REQUESTED `SEFLG_MOSEPH` bit before any fallback. With SWIEPH,
//! JPLEPH or no ephemeris bit requested and no files, the gate does not fire:
//! the nodes and apsides return zeros with the requested flags kept. A
//! MOSEPH request trips the gate for every body.
//!
//! The planets fall back to Moshier, whose heliocentric frame C computes as
//! "barycentric" (Moon/Mars/Earth OK); the barycentric Sun has no fallback
//! and errors (swisseph-rs/212).
//! Generator: `tests/c-gen/gen_baryctr_fallback.c` (empty ephemeris dir).

use serde::Deserialize;
use swisseph::{Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource, Error, NodApsMethod};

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
    // A Moshier-configured `Ephemeris` with no files, so `flags` alone
    // carries the Swiss/JPL request, as C's do (a Swiss config with an empty
    // dir is covered by partial_files.rs).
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
                // Moon/Mars are bitwise. Earth carries the pre-existing Moshier
                // HELCTR Earth residual (~1e-13° position, ~3e-11°/day speed;
                // C's HELCTR and fallback-BARYCTR Earth are identical), so it
                // gets `calc_helctr`'s 1e-9 / 1e-7 tolerances.
                let ok = if body == Body::Earth {
                    (0..6).all(|k| {
                        (r.data[k] - c.output[k]).abs() <= if k >= 3 { 1e-7 } else { 1e-9 }
                    })
                } else {
                    r.data == c.output
                };
                if !ok {
                    failures.push(format!("{tag}: {:?} != C {:?}", r.data, c.output));
                }
            }
            Err(Error::CError(msg)) if c.retflag < 0 && c.serr == MOSHIER_GATE => {
                if msg != MOSHIER_GATE {
                    failures.push(format!("{tag}: serr {msg:?}"));
                }
            }
            // C ERR on the fallback (the Sun): the missing-file serr is not ported.
            Err(Error::EphemerisNotAvailable {
                body: Body::Sun, ..
            }) if c.retflag < 0 && body == Body::Sun => {}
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

#[derive(Deserialize)]
struct NodApsCase {
    body: i32,
    jd: f64,
    flags: u32,
    retflag: i32,
    serr: String,
    ascending: [f64; 6],
    descending: [f64; 6],
    perihelion: [f64; 6],
    aphelion: [f64; 6],
}

/// `nod_aps` `SE_NODBIT_OSCU_BAR` on the same fallback (swisseph-rs/212): C
/// samples beyond-6-AU bodies with `swe_calc(.. | SEFLG_BARYCTR)`, which on a
/// Swiss/JPL -> Moshier fallback computes Moshier's heliocentric frame; a
/// requested MOSEPH trips the gate (Saturn, Pluto). Tolerances are the
/// osculating battery's (`nodaps::osc_tolerance`): the Moshier-requested rows
/// carry the same sub-1e-10 position / speed residuals as the fallback rows.
/// Generator: `tests/c-gen/gen_nodaps_bar_fallback.c` (empty ephemeris dir).
#[test]
fn nodaps_oscu_bar_fallback_matches_c() {
    let cases: Vec<NodApsCase> = serde_json::from_str(
        &std::fs::read_to_string(super::golden_data_path("nodaps_bar_fallback.json")).unwrap(),
    )
    .unwrap();
    let eph = Ephemeris::new(EphemerisConfig::default()).unwrap();

    let mut failures = Vec::new();
    for c in &cases {
        let body = Body::try_from(c.body).unwrap();
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let tag = format!("{body:?} jd={} flags={:#x}", c.jd, c.flags);
        match eph.nod_aps(c.jd, body, flags, NodApsMethod::OSCU_BAR) {
            Ok(r) if c.retflag >= 0 => {
                for (name, got, want) in [
                    ("asc", r.ascending, c.ascending),
                    ("desc", r.descending, c.descending),
                    ("peri", r.perihelion, c.perihelion),
                    ("aphe", r.aphelion, c.aphelion),
                ] {
                    for k in 0..6 {
                        let diff = (got[k] - want[k]).abs();
                        if diff > super::nodaps::osc_tolerance(name, k) {
                            failures.push(format!(
                                "{tag} {name}[{k}]: {} != C {}, diff {diff:.3e}",
                                got[k], want[k]
                            ));
                        }
                    }
                }
            }
            Err(Error::CError(msg)) if c.retflag < 0 => {
                if msg != c.serr {
                    failures.push(format!("{tag}: serr {msg:?} != C {:?}", c.serr));
                }
            }
            other => failures.push(format!(
                "{tag}: Rust {:?} vs C rc={} serr={:?}",
                other.map(|r| r.ascending),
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

#[derive(Deserialize)]
struct PctrCase {
    body: i32,
    center: i32,
    jd: f64,
    flags: u32,
    retflag: i32,
    serr: String,
    output: [f64; 6],
}

/// `calc_pctr` on the same fallback (swisseph-rs/212): C's `swe_calc_pctr`
/// passes the requested ephemeris bits to its internal BARYCTR `swe_calc`s,
/// so a Swiss/JPL request computes Moshier's heliocentric frame as
/// "barycentric" and keeps the requested bit in the returned flags; any pair
/// with the Sun errors; a requested MOSEPH trips the gate.
/// Generator: `tests/c-gen/gen_pctr_fallback.c` (empty ephemeris dir).
#[test]
fn pctr_fallback_matches_c() {
    let cases: Vec<PctrCase> = serde_json::from_str(
        &std::fs::read_to_string(super::golden_data_path("pctr_fallback.json")).unwrap(),
    )
    .unwrap();
    let eph = Ephemeris::new(EphemerisConfig::default()).unwrap();

    let mut failures = Vec::new();
    for c in &cases {
        let body = Body::try_from(c.body).unwrap();
        let center = Body::try_from(c.center).unwrap();
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let tag = format!("{body:?}/{center:?} jd={} flags={:#x}", c.jd, c.flags);
        match eph.calc_pctr(c.jd, body, center, flags) {
            Ok(r) if c.retflag >= 0 => {
                if r.flags_used.bits() as i32 != c.retflag {
                    failures.push(format!(
                        "{tag}: flags_used {:#x} != C {:#x}",
                        r.flags_used.bits(),
                        c.retflag
                    ));
                }
                // `pctr.rs` tolerances, except the speed with a Moshier Earth
                // center (~3e-11°/day via aberration's xxctr - xxctr2): the same
                // Moshier Earth speed residual `baryctr_fallback_matches_c` sees.
                let speed_eps = if center == Body::Earth {
                    1e-10
                } else {
                    super::pctr::SPEED_EPS
                };
                for k in 0..6 {
                    let eps = if k >= 3 {
                        speed_eps
                    } else {
                        super::pctr::POS_EPS
                    };
                    let diff = (r.data[k] - c.output[k]).abs();
                    if diff > eps {
                        failures.push(format!(
                            "{tag}[{k}]: {} != C {}, diff {diff:.3e}",
                            r.data[k], c.output[k]
                        ));
                    }
                }
            }
            Err(Error::CError(msg)) if c.retflag < 0 && c.serr == MOSHIER_GATE => {
                if msg != MOSHIER_GATE {
                    failures.push(format!("{tag}: serr {msg:?}"));
                }
            }
            // C ERR on the fallback (the Sun): the missing-file serr is not ported.
            Err(Error::EphemerisNotAvailable {
                body: Body::Sun, ..
            }) if c.retflag < 0 && (body == Body::Sun || center == Body::Sun) => {}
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
