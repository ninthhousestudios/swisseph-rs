//! SE3 ephemeris fallback semantics (swisseph-rs/248, docs/c-ref-se3-delta.md D52, D53, D56).
//!
//! SE3 has no Moshier and no JPL → Swiss retry: a missing file or a date beyond the JPL/Swiss
//! range is an error where 2.10.04 substituted another backend. `Se2Semantics::ephemeris_fallback`
//! keeps the 2.10.04 substitution; the fallback golden suites (baryctr_fallback,
//! jpl_moshier_fallback, partial_files, partial_install, ...) run with it through
//! `se2_config`. These tests pin the SE3 side and contrast it with the switch on.

use std::path::PathBuf;

use swisseph::{
    Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource, Error, FictitiousId, Se2Semantics,
};

/// 1500-01-01: before de200.eph (1600-2170), inside the Moshier window.
const JD_1500: f64 = 2_268_932.5;
/// 1000-01-01: outside the embedded 1200-2400 data and the `sepl_18` subset.
const JD_1000: f64 = 2_086_302.5;
/// 1900-01-01: inside `sepl_18.se1`.
const JD_1900: f64 = 2_415_020.5;

fn fallback() -> Se2Semantics {
    Se2Semantics {
        ephemeris_fallback: true,
        ..Se2Semantics::default()
    }
}

fn with(config: EphemerisConfig, sem: Se2Semantics) -> Ephemeris {
    Ephemeris::new(EphemerisConfig {
        se2_semantics: sem,
        ..config
    })
    .expect("ephemeris")
}

/// An install of only the given files of `ephe/`, as symlinks under `CARGO_TARGET_TMPDIR`.
fn subset(name: &str, files: &[&str]) -> PathBuf {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(name);
    std::fs::create_dir_all(&dir).expect("create subset dir");
    for f in files {
        let dst = dir.join(f);
        if !dst.exists() {
            std::os::unix::fs::symlink(crate::ephe_dir().join(f), &dst).expect("symlink");
        }
    }
    dir
}

fn swiss(dir: PathBuf) -> EphemerisConfig {
    EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ephe_path: Some(dir),
        ..EphemerisConfig::default()
    }
}

fn de200() -> EphemerisConfig {
    EphemerisConfig {
        ephemeris_source: EphemerisSource::Jpl,
        ephe_path: Some(crate::ephe_dir()),
        jpl_filename: Some("de200.eph".into()),
        ..EphemerisConfig::default()
    }
}

fn is_beyond(r: &Result<swisseph::CalcResult, Error>) -> bool {
    matches!(r, Err(Error::BeyondEphemerisLimits { .. }))
}

/// A requested Swiss source with no Swiss files loaded (the clamp): SE3 errors for every body
/// that needs ephemeris data; file-free bodies still compute.
#[test]
fn swieph_request_without_swiss_files() {
    let flags = CalcFlags::SWIEPH | CalcFlags::SPEED;
    let se3 = with(EphemerisConfig::default(), Se2Semantics::default());
    for body in [Body::Moon, Body::Mars, Body::TrueNode, Body::Sun] {
        match se3.calc(JD_1900, body, flags) {
            Err(Error::EphemerisNotAvailable {
                body: b,
                source: EphemerisSource::Swiss,
            }) => assert_eq!(b, body),
            other => panic!(
                "{body:?}: expected EphemerisNotAvailable, got {:?}",
                other.err()
            ),
        }
    }
    let r = se3
        .calc(JD_1900, Body::MeanNode, flags)
        .expect("mean node is file-free");
    assert!(r.flags_used.contains(CalcFlags::SWIEPH));
    assert!(matches!(
        se3.calc_pctr(JD_1900, Body::Mars, Body::Venus, flags),
        Err(Error::EphemerisNotAvailable { .. })
    ));
    assert!(matches!(
        se3.fixstar2("Aldebaran", JD_1900, flags),
        Err(Error::EphemerisNotAvailable { .. })
    ));
    // An explicit Moshier request is not a fallback.
    se3.calc(JD_1900, Body::Moon, CalcFlags::MOSEPH)
        .expect("explicit Moshier");

    let se2 = with(EphemerisConfig::default(), fallback());
    let r = se2
        .calc(JD_1900, Body::Moon, flags)
        .expect("Moshier fallback");
    assert!(r.flags_used.contains(CalcFlags::MOSEPH));
}

/// D53: a requested JPL file that is not loaded is an error, not a Swiss retry, except for
/// the barycentric Sun (sweph.c `sweph_sbar`).
#[test]
fn jpleph_request_without_jpl_file() {
    let flags = CalcFlags::JPLEPH | CalcFlags::SPEED;
    let se3 = with(swiss(crate::ephe_dir()), Se2Semantics::default());
    assert!(matches!(
        se3.calc(JD_1900, Body::Mars, flags),
        Err(Error::EphemerisNotAvailable {
            body: Body::Mars,
            source: EphemerisSource::Jpl,
        })
    ));
    assert!(matches!(
        se3.calc(JD_1900, Body::Sun, flags),
        Err(Error::EphemerisNotAvailable { .. })
    ));
    let r = se3
        .calc(JD_1900, Body::Sun, flags | CalcFlags::BARYCTR)
        .expect("barycentric Sun retries Swiss");
    assert!(r.flags_used.contains(CalcFlags::SWIEPH));

    let se2 = with(swiss(crate::ephe_dir()), fallback());
    let r = se2.calc(JD_1900, Body::Mars, flags).expect("Swiss retry");
    assert!(r.flags_used.contains(CalcFlags::SWIEPH));
}

/// D52 on the JPL backend: a date before de200.eph is an error for planets, the Moon, the
/// osculating node, asteroids and fictitious bodies; 2.10.04 redoes them with Moshier.
#[test]
fn jpl_beyond_range() {
    let flags = CalcFlags::JPLEPH | CalcFlags::SPEED;
    let fict = Body::Fictitious(FictitiousId::new(40).expect("Cupido"));
    let se3 = with(de200(), Se2Semantics::default());
    let se2 = with(de200(), fallback());
    for body in [Body::Mars, Body::Moon, Body::TrueNode, fict] {
        assert!(is_beyond(&se3.calc(JD_1500, body, flags)), "{body:?}");
        let r = se2.calc(JD_1500, body, flags).expect("Moshier fallback");
        assert!(r.flags_used.contains(CalcFlags::MOSEPH), "{body:?}");
    }
}

/// D52 on the Swiss backend: no planet file for the date (only `sepl_18`/`semo_18` installed).
#[test]
fn swiss_file_missing() {
    let flags = CalcFlags::SWIEPH | CalcFlags::SPEED;
    let dir = subset("fallback-se3-18", &["sepl_18.se1", "semo_18.se1"]);
    let fict = Body::Fictitious(FictitiousId::new(40).expect("Cupido"));
    let se3 = with(swiss(dir.clone()), Se2Semantics::default());
    let se2 = with(swiss(dir), fallback());
    for body in [Body::Mars, Body::Moon, Body::TrueNode, fict] {
        assert!(is_beyond(&se3.calc(JD_1000, body, flags)), "{body:?}");
        let r = se2.calc(JD_1000, body, flags).expect("Moshier fallback");
        assert!(r.flags_used.contains(CalcFlags::MOSEPH), "{body:?}");
    }
}

/// D52: a planet file without its Moon file. 2.10.04 puts the Moshier Moon into the
/// Earth = EMB - Moon step and keeps SWIEPH; SE3 errors. (With `embedded-ephe` the built-in
/// `.se3` supplies the Moon, so this runs only without it.)
#[cfg(not(feature = "embedded-ephe"))]
#[test]
fn swiss_moon_file_missing() {
    let flags = CalcFlags::SWIEPH | CalcFlags::SPEED;
    let dir = subset("fallback-se3-18-nomoon", &["sepl_18.se1"]);
    let se3 = with(swiss(dir.clone()), Se2Semantics::default());
    assert!(is_beyond(&se3.calc(JD_1900, Body::Mars, flags)));
    let se2 = with(swiss(dir), fallback());
    let r = se2.calc(JD_1900, Body::Mars, flags).expect("Moshier Moon");
    assert!(r.flags_used.contains(CalcFlags::SWIEPH));
}

/// D56: Ceres..Vesta only within MAINAST_START..MAINAST_END (-7800..8400), although the
/// `.se3` files carry them further.
#[test]
fn main_asteroid_range() {
    let jd_8700 = 4_898_000.5;
    let flags = CalcFlags::SWIEPH | CalcFlags::SPEED;
    let se3 = with(
        swiss(crate::ephe_se3_install_dir()),
        Se2Semantics::default(),
    );
    for body in [Body::Ceres, Body::Pallas, Body::Juno, Body::Vesta] {
        match se3.calc(jd_8700, body, flags) {
            Err(Error::BeyondEphemerisLimits { start, end, .. }) => {
                assert_eq!((start, end), (-1_127_891.5, 4_789_096.5), "{body:?}");
            }
            other => panic!(
                "{body:?}: expected the MAINAST range error, got {:?}",
                other.err()
            ),
        }
        se3.calc(4_789_000.5, body, flags)
            .unwrap_or_else(|e| panic!("{body:?} inside the range: {e}"));
    }
    let se2 = with(swiss(crate::ephe_se3_install_dir()), fallback());
    let r = se2.calc(jd_8700, Body::Ceres, flags);
    assert!(
        !matches!(r, Err(Error::BeyondEphemerisLimits { start, .. }) if start == -1_127_891.5),
        "the range check is SE3-only: {:?}",
        r.err()
    );
}
