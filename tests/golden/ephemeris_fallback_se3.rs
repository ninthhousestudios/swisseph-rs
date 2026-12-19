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

// ---------------------------------------------------------------------------------------------
// Golden: C SE3 (swisseph-rs/249). Generator `tests/c-gen/gen_ephemeris_fallback_se3.c`.
// ---------------------------------------------------------------------------------------------

#[derive(serde::Deserialize)]
struct GoldenCase {
    #[serde(rename = "fn")]
    func: String,
    scenario: String,
    body: i32,
    center: i32,
    jd: f64,
    flags: u32,
    retflag: i32,
    serr: String,
    output: Vec<f64>,
}

/// Embedded 1200-01-01 .. 2400-01-01 (C SE3's built-in sepl_12/sepl_18, D54).
const BUILTIN: std::ops::Range<f64> = 2_159_357.5..2_597_641.5;

/// The config C's scenario sees (see the generator header). The port opens numbered asteroid
/// files only when declared, so every scenario declares Eros; in the empty dir that makes
/// `Ephemeris::new` fail with `FileNotFound`, the port's form of C's "se00433s.se1 not found".
fn scenario_ephemeris(scenario: &str, asteroid: bool) -> Result<Ephemeris, Error> {
    let se3_dir = crate::ephe_se3_install_dir();
    let config = match scenario {
        "se3" => swiss(se3_dir),
        "empty" => swiss(subset("fallback-se3-golden-empty", &[])),
        // `Ephemeris::new` rejects a missing JPL file; the port's "JPL requested, none
        // loaded" is a Swiss config asked for JPLEPH (the `effective_config` clamp).
        "jpl_missing" => swiss(se3_dir),
        "de200" => EphemerisConfig {
            ephemeris_source: EphemerisSource::Jpl,
            ephe_path: Some(se3_dir),
            jpl_filename: Some("de200.eph".into()),
            ..EphemerisConfig::default()
        },
        other => panic!("unknown scenario {other}"),
    };
    Ephemeris::new(EphemerisConfig {
        asteroid_numbers: if asteroid { vec![433] } else { Vec::new() },
        ..config
    })
}

/// The error variants this suite distinguishes (`swisseph::ErrorKind` is not exported).
#[derive(Debug, PartialEq, Eq)]
enum ErrorKind {
    EphemerisNotAvailable,
    FileNotFound,
    BeyondEphemerisLimits,
    Other,
}

fn kind(e: &Error) -> ErrorKind {
    match e {
        Error::EphemerisNotAvailable { .. } => ErrorKind::EphemerisNotAvailable,
        Error::FileNotFound(_) => ErrorKind::FileNotFound,
        Error::BeyondEphemerisLimits { .. } => ErrorKind::BeyondEphemerisLimits,
        _ => ErrorKind::Other,
    }
}

/// The error variant the port returns for C's ERR, from the scenario and C's message.
fn expected_kind(scenario: &str, body: Body, serr: &str) -> ErrorKind {
    if scenario == "empty" && matches!(body, Body::Asteroid(_)) {
        // Construction fails: the declared asteroid file is not installed.
        ErrorKind::FileNotFound
    } else if scenario == "empty" && !cfg!(feature = "embedded-ephe") {
        // No Swiss file at all: the requested source is not served (check_source_served).
        // With `embedded-ephe` the built-in files are loaded and the date decides (below).
        ErrorKind::EphemerisNotAvailable
    } else if matches!(
        body,
        Body::Chiron
            | Body::Pholus
            | Body::Ceres
            | Body::Pallas
            | Body::Juno
            | Body::Vesta
            | Body::Asteroid(_)
    ) && (serr.contains(".se3' not found")
        || serr.contains("upper limit")
        || serr.contains("lower limit"))
    {
        // An asteroid with no file for the date: `asteroid_file_for` reports the
        // body unavailable (no 2.10.04 Moshier redo keys on it), where C names whichever
        // file it missed first (the planet file for Earth, or the asteroid's range).
        ErrorKind::EphemerisNotAvailable
    } else if serr.contains("de_missing.eph' not found") {
        // D53: the requested JPL file is not loaded.
        ErrorKind::EphemerisNotAvailable
    } else if serr.contains(".se1' not found") {
        // A numbered asteroid's own file is missing.
        ErrorKind::FileNotFound
    } else if serr.contains(".se3' not found")
        || serr.contains("outside JPL eph. range")
        || serr.contains("outside mean node range")
        || serr.contains("not available at JD")
        // C's stale message when a light-time point lands before de200 (fictitious body).
        || serr.contains("geographic position has not been set")
        // C 3.02.00 returns ERR without a message for a fictitious body outside the built-in
        // range in an empty dir (before: "sepl_*.se3' not found", plus a seorbel.txt notice).
        || (serr.is_empty() && scenario == "empty" && matches!(body, Body::Fictitious(_)))
    {
        // D52/D56: no file serves the date, or the date is outside the body's range.
        ErrorKind::BeyondEphemerisLimits
    } else {
        panic!("unmapped C error message: {serr}")
    }
}

/// Every D52/D53/D56 path against C SE3: an ERR in C is the mapped `Err` variant in the port;
/// an OK (file-free bodies, the barycentric Sun's Swiss retry, in-range control dates, the
/// built-in 1200-2400 data) matches C's values and ephemeris bit.
#[test]
fn golden_ephemeris_fallback_se3() {
    use swisseph::NodApsMethod;
    let cases: Vec<GoldenCase> = serde_json::from_str(
        &std::fs::read_to_string(crate::golden_data_path("ephemeris_fallback_se3.json"))
            .expect("ephemeris_fallback_se3.json readable"),
    )
    .expect("ephemeris_fallback_se3.json parses");
    assert!(cases.iter().any(|c| c.retflag < 0) && cases.iter().any(|c| c.retflag >= 0));

    let mut ephs = std::collections::HashMap::new();
    let mut failures = Vec::new();
    let (mut errs, mut oks, mut skipped) = (0, 0, 0);
    for (i, c) in cases.iter().enumerate() {
        let body = Body::try_from(c.body).expect("valid body id");
        let asteroid = matches!(body, Body::Asteroid(_));
        let eph = match ephs
            .entry((c.scenario.as_str(), asteroid))
            .or_insert_with(|| scenario_ephemeris(&c.scenario, asteroid))
        {
            Ok(eph) => eph,
            Err(e) => {
                // Only the empty dir may fail to construct, and C errors there too.
                assert_eq!(c.scenario, "empty", "{e}");
                let want = expected_kind(&c.scenario, body, &c.serr);
                if c.retflag >= 0 || kind(e) != want {
                    failures.push(format!(
                        "case {i}: C rc {} {}, port new() {e}",
                        c.retflag, c.serr
                    ));
                }
                errs += 1;
                continue;
            }
        };
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let label = format!(
            "case {i} {} {} body={} center={} jd={} flags={:#x}",
            c.func, c.scenario, c.body, c.center, c.jd, c.flags
        );
        let got: Result<(Vec<f64>, Option<CalcFlags>), Error> = match c.func.as_str() {
            "calc" => eph
                .calc(c.jd, body, flags)
                .map(|r| (r.data.to_vec(), Some(r.flags_used))),
            "pctr" => {
                let center = Body::try_from(c.center).expect("valid center id");
                eph.calc_pctr(c.jd, body, center, flags)
                    .map(|r| (r.data.to_vec(), Some(r.flags_used)))
            }
            "nodaps" => eph
                .nod_aps(c.jd, body, flags, NodApsMethod::OSCU_BAR)
                .map(|r| {
                    let v = [r.ascending, r.descending, r.perihelion, r.aphelion].concat();
                    (v, None)
                }),
            other => panic!("unknown fn {other}"),
        };

        if c.retflag < 0 {
            errs += 1;
            let want = expected_kind(&c.scenario, body, &c.serr);
            match got {
                Err(e) if kind(&e) == want => {}
                Err(e) => failures.push(format!("{label}: want {want:?}, got {e} ({})", c.serr)),
                Ok(_) => failures.push(format!("{label}: want {want:?}, got Ok ({})", c.serr)),
            }
            continue;
        }
        let (data, flags_used) = match got {
            Ok(v) => v,
            // C SE3 always has the built-in 1200-2400 files; without `embedded-ephe` the port
            // has no data for an empty directory there.
            Err(Error::EphemerisNotAvailable { .. })
                if !cfg!(feature = "embedded-ephe")
                    && c.scenario == "empty"
                    && BUILTIN.contains(&c.jd) =>
            {
                skipped += 1;
                continue;
            }
            Err(e) => {
                failures.push(format!("{label}: want Ok, got {e}"));
                continue;
            }
        };
        oks += 1;
        if let Some(fu) = flags_used {
            // C's barycentric Sun, on a JPL file that fails to open, jumps to its Swiss code
            // without clearing JPLEPH (sweph.c `sweph_sbar`); the port reports the source
            // used, SWIEPH, as its pleph NOT_AVAILABLE branch does.
            let c_eph = if c.scenario == "jpl_missing" && body == Body::Sun {
                CalcFlags::SWIEPH.bits()
            } else {
                c.retflag as u32 & 7
            };
            let r_eph = fu.bits() & 7;
            if c_eph != r_eph {
                failures.push(format!(
                    "{label}: ephemeris bits C {c_eph:#x} vs port {r_eph:#x}"
                ));
            }
        }
        for (k, (&e, &g)) in c.output.iter().zip(&data).enumerate() {
            let eps = if c.func == "nodaps" {
                let point = ["asc", "desc", "peri", "aphe"][k / 6];
                crate::nodaps::osc_tolerance(point, k % 6, body, flags)
            } else if k >= 3 && matches!(body, Body::TrueNode | Body::OscuApogee) {
                // C's osculating speed vs its own cold positions (truenode.rs, measured 3.1e-9).
                5e-9
            } else if k >= 3 {
                1e-10
            } else {
                1e-9
            };
            let diff = (e - g).abs();
            if diff > eps {
                failures.push(format!(
                    "{label} [{k}]: C {e:.15e} port {g:.15e} diff {diff:.3e} > {eps:.0e}"
                ));
            }
        }
    }
    eprintln!("ephemeris_fallback_se3: {errs} ERR, {oks} OK, {skipped} skipped (no embedded-ephe)");
    assert!(
        failures.is_empty(),
        "{} failures:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
