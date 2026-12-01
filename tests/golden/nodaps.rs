use serde::Deserialize;
use std::collections::HashMap;
use swisseph::{
    Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource, NodApsMethod, NodesApsides,
};

#[derive(Deserialize)]
struct MeanCase {
    body: i32,
    body_name: String,
    jd: f64,
    flags: u32,
    flag_name: String,
    #[allow(dead_code)]
    retflag: i32,
    asc: [f64; 6],
    desc: [f64; 6],
    peri: [f64; 6],
    aphe: [f64; 6],
}

#[derive(Deserialize)]
struct GoldenData {
    mean: Vec<MeanCase>,
    oscu: Vec<MeanCase>,
    oscu_bar: Vec<MeanCase>,
    fopoint: Vec<MeanCase>,
    helctr_bary_mean: Vec<MeanCase>,
    helctr_bary_osc: Vec<MeanCase>,
}

/// Ephemeris cache keyed by backend, shared across the osculating batteries
/// (which mix `SEFLG_MOSEPH`/`SEFLG_SWIEPH`/`SEFLG_JPLEPH` cases in the same JSON file).
fn ephemeris_for(cache: &mut HashMap<EphemerisSource, Ephemeris>, flags: CalcFlags) -> &Ephemeris {
    let source = if flags.contains(CalcFlags::JPLEPH) {
        EphemerisSource::Jpl
    } else if flags.contains(CalcFlags::SWIEPH) {
        EphemerisSource::Swiss
    } else {
        EphemerisSource::Moshier
    };
    cache.entry(source).or_insert_with(|| {
        let config = match source {
            EphemerisSource::Moshier => EphemerisConfig::default(),
            EphemerisSource::Swiss => EphemerisConfig {
                ephemeris_source: EphemerisSource::Swiss,
                ephe_path: Some(crate::ephe_dir()),
                ..Default::default()
            },
            EphemerisSource::Jpl => EphemerisConfig {
                ephemeris_source: EphemerisSource::Jpl,
                ephe_path: Some(crate::ephe_dir()),
                jpl_filename: Some("de441.eph".into()),
                ..Default::default()
            },
        };
        Ephemeris::new(config).expect("Ephemeris::new")
    })
}

/// Tolerance for one osculating-branch component `k` (0..2 = position, 3..5 =
/// speed) of the given node/apsis `point`.
///
/// Positions match C to ~3e-11° on all three backends (swisseph-rs/187 fixed the
/// double frame bias, the missing nutation-rate term and C's stale save area —
/// docs/swisseph-c-potential-bugs.md §8, §12). Speeds are central differences of
/// those positions (`dt` = 1e-4 d for the Moon), so a ~2e-11° position residual
/// shows up as ~2.6e-7°/day on the Moon's perigee/apogee. The descending-node speed
/// floor covers one case, Jupiter 1950-Jan-1 (SWIEPH; 2.4e-6 JPL), where the node
/// is inside the solar disk: deflection and aberration together leave 6.6e-6°/day,
/// and with either one off it matches exactly. Per CLAUDE.md, that deflection-speed
/// residual is not chased further.
fn osc_tolerance(point: &str, k: usize) -> f64 {
    match (point, k >= 3) {
        (_, false) => 1e-10,
        ("desc", true) => 1e-5,
        (_, true) => 5e-7,
    }
}

fn check_case(
    eph: &Ephemeris,
    method: NodApsMethod,
    i: usize,
    c: &MeanCase,
    failures: &mut Vec<String>,
) {
    let body = Body::try_from(c.body).expect("valid body id");
    let flags = CalcFlags::from_bits_truncate(c.flags);
    let label = format!("case {i} {} tjd={:.1} {}", c.body_name, c.jd, c.flag_name);

    let NodesApsides {
        ascending,
        descending,
        perihelion,
        aphelion,
    } = match eph.nod_aps(c.jd, body, flags, method) {
        Ok(r) => r,
        Err(e) => {
            failures.push(format!("{label}: error: {e}"));
            return;
        }
    };

    for (name, expected, got) in [
        ("asc", &c.asc, &ascending),
        ("desc", &c.desc, &descending),
        ("peri", &c.peri, &perihelion),
        ("aphe", &c.aphe, &aphelion),
    ] {
        for k in 0..6 {
            let eps = osc_tolerance(name, k);
            let diff = (expected[k] - got[k]).abs();
            if diff > eps {
                failures.push(format!(
                    "{label} {name}[{k}]: expected {:.15e}, got {:.15e}, diff {diff:.3e} > eps {eps:.1e}",
                    expected[k], got[k]
                ));
            }
        }
    }
}

fn load() -> GoldenData {
    let path = super::golden_data_path("nodaps.json");
    let data = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("Failed to read {}: {e}", path.display()));
    serde_json::from_str(&data)
        .unwrap_or_else(|e| panic!("Failed to parse {}: {e}", path.display()))
}

/// Tolerance for one mean-branch component `k` (0..2 = position, 3..5 = speed).
///
/// Raw geometry and apparent output alike match C to ~2e-13° / ~4e-9°/day, for every
/// point, including Jupiter's ill-conditioned descending node (docs/swisseph-c-potential-bugs.md §7).
/// The apparent descending node used to need 1e-3°. That gap was C's no-op save-area
/// restore (§12), not FP-ordering noise (swisseph-rs/187).
fn tolerance(k: usize) -> f64 {
    if k >= 3 { 1e-8 } else { 1e-9 }
}

/// Mean nodes & apsides via `Ephemeris::nod_aps` (`swe_nod_aps`, method
/// `SE_NODBIT_MEAN`): 200 Moshier cases — 10 bodies {Sun, Moon,
/// Mercury..Neptune, Earth} × 4 epochs (incl. pre-1900 1800-Jan-1) × 5 flag combos
/// {SPEED, SPEED|EQUATORIAL, no_speed, SPEED|TRUEPOS, SPEED|EQUATORIAL|TRUEPOS}.
///
/// Tolerances: see [`tolerance`] (1e-9 / 1e-8 for every point and flag combo).
/// Sun/Earth nodes are exact zeros (no ecliptic node for Earth's orbit).
#[test]
fn golden_nodaps_mean() {
    let data = load();
    let cases = &data.mean;
    assert!(
        cases.len() >= 200,
        "expected 200+ cases, got {}",
        cases.len()
    );

    // All mean-branch golden cases use the Moshier backend (SEFLG_MOSEPH).
    let mut ephemerides: HashMap<(), Ephemeris> = HashMap::new();

    let mut failures = Vec::new();
    for (i, c) in cases.iter().enumerate() {
        let body = Body::try_from(c.body).expect("valid body id");
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let eph = ephemerides
            .entry(())
            .or_insert_with(|| Ephemeris::new(EphemerisConfig::default()).expect("Ephemeris::new"));

        let label = format!("case {i} {} tjd={:.1} {}", c.body_name, c.jd, c.flag_name);

        let NodesApsides {
            ascending,
            descending,
            perihelion,
            aphelion,
        } = match eph.nod_aps(c.jd, body, flags, NodApsMethod::MEAN) {
            Ok(r) => r,
            Err(e) => {
                failures.push(format!("{label}: error: {e}"));
                continue;
            }
        };

        for (name, expected, got) in [
            ("asc", &c.asc, &ascending),
            ("desc", &c.desc, &descending),
            ("peri", &c.peri, &perihelion),
            ("aphe", &c.aphe, &aphelion),
        ] {
            for k in 0..6 {
                let eps = tolerance(k);
                let diff = (expected[k] - got[k]).abs();
                if diff > eps {
                    failures.push(format!(
                        "{label} {name}[{k}]: expected {:.15e}, got {:.15e}, diff {diff:.3e} > eps {eps:.1e}",
                        expected[k], got[k]
                    ));
                }
            }
        }
    }

    if !failures.is_empty() {
        let n = failures.len();
        for f in failures.iter().take(40) {
            eprintln!("{f}");
        }
        panic!("{n} failures (showing first 40)");
    }
}

/// Osculating nodes & apsides via `Ephemeris::nod_aps` (`swe_nod_aps`, method
/// `SE_NODBIT_OSCU`): 108 cases — 9 bodies {Moon, Mercury..Neptune, Pluto} × 4
/// epochs (incl. a pre-1900 epoch nudged off the sepl_18 .se1 file boundary —
/// see `osc_epochs` in `tests/c-gen/gen_nodaps.c`) × 3 backends {MOSEPH,
/// SWIEPH, JPLEPH (de441)}, all with `SEFLG_SPEED` (the 3-position
/// central-difference speed is always exercised).
///
/// Tolerances: see [`osc_tolerance`].
#[test]
fn golden_nodaps_oscu() {
    let data = load();
    let cases = &data.oscu;
    assert!(
        cases.len() >= 108,
        "expected 108+ cases, got {}",
        cases.len()
    );

    let mut ephemerides: HashMap<EphemerisSource, Ephemeris> = HashMap::new();
    let mut failures = Vec::new();
    for (i, c) in cases.iter().enumerate() {
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let eph = ephemeris_for(&mut ephemerides, flags);
        check_case(eph, NodApsMethod::OSCU, i, c, &mut failures);
    }

    if !failures.is_empty() {
        let n = failures.len();
        for f in failures.iter().take(40) {
            eprintln!("{f}");
        }
        panic!("{n} failures (showing first 40)");
    }
}

/// Osculating-about-the-barycenter nodes & apsides (`SE_NODBIT_OSCU_BAR`): 8
/// SWIEPH cases — Jupiter/Saturn/Pluto (beyond the 6 AU threshold, so the
/// ellipse is genuinely barycentric) and Mercury (inside it, so this collapses
/// to the same heliocentric ellipse as plain `OSCU`) × 2 epochs. Moshier has
/// no real barycentric frame — `SE_NODBIT_OSCU_BAR` there returns
/// `Error::UnsupportedFlags`, matching `calc_inner`'s general `BARYCTR` gate;
/// this battery is SWIEPH-only so it never exercises that path.
#[test]
fn golden_nodaps_oscu_bar() {
    let data = load();
    let cases = &data.oscu_bar;
    assert!(cases.len() >= 8, "expected 8+ cases, got {}", cases.len());

    let mut ephemerides: HashMap<EphemerisSource, Ephemeris> = HashMap::new();
    let mut failures = Vec::new();
    for (i, c) in cases.iter().enumerate() {
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let eph = ephemeris_for(&mut ephemerides, flags);
        check_case(eph, NodApsMethod::OSCU_BAR, i, c, &mut failures);
    }

    if !failures.is_empty() {
        let n = failures.len();
        for f in failures.iter().take(40) {
            eprintln!("{f}");
        }
        panic!("{n} failures (showing first 40)");
    }
}

/// HELCTR/BARYCTR observer-frame coverage for the mean branch (A.5.1) — added
/// after a review found `transform_nodaps_output` ignored these flags and
/// always returned geocentric output regardless of what was requested. 12
/// cases — Mercury/Jupiter × 2 epochs × {SWIEPH|HELCTR, SWIEPH|BARYCTR,
/// MOSEPH|HELCTR}, method `SE_NODBIT_MEAN`.
#[test]
fn golden_nodaps_helctr_bary_mean() {
    let data = load();
    let cases = &data.helctr_bary_mean;
    assert!(cases.len() >= 12, "expected 12+ cases, got {}", cases.len());

    let mut ephemerides: HashMap<EphemerisSource, Ephemeris> = HashMap::new();
    let mut failures = Vec::new();
    for (i, c) in cases.iter().enumerate() {
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let eph = ephemeris_for(&mut ephemerides, flags);
        let body = Body::try_from(c.body).expect("valid body id");
        let label = format!("case {i} {} tjd={:.1} {}", c.body_name, c.jd, c.flag_name);

        let NodesApsides {
            ascending,
            descending,
            perihelion,
            aphelion,
        } = match eph.nod_aps(c.jd, body, flags, NodApsMethod::MEAN) {
            Ok(r) => r,
            Err(e) => {
                failures.push(format!("{label}: error: {e}"));
                continue;
            }
        };

        for (name, expected, got) in [
            ("asc", &c.asc, &ascending),
            ("desc", &c.desc, &descending),
            ("peri", &c.peri, &perihelion),
            ("aphe", &c.aphe, &aphelion),
        ] {
            for k in 0..6 {
                let eps = tolerance(k);
                let diff = (expected[k] - got[k]).abs();
                if diff > eps {
                    failures.push(format!(
                        "{label} {name}[{k}]: expected {:.15e}, got {:.15e}, diff {diff:.3e} > eps {eps:.1e}",
                        expected[k], got[k]
                    ));
                }
            }
        }
    }

    if !failures.is_empty() {
        let n = failures.len();
        for f in failures.iter().take(40) {
            eprintln!("{f}");
        }
        panic!("{n} failures (showing first 40)");
    }
}

/// HELCTR/BARYCTR observer-frame coverage for the osculating branch: 12 cases
/// — Jupiter/Pluto × 2 epochs × {SWIEPH|HELCTR, SWIEPH|BARYCTR,
/// MOSEPH|HELCTR}, method `SE_NODBIT_OSCU`.
#[test]
fn golden_nodaps_helctr_bary_osc() {
    let data = load();
    let cases = &data.helctr_bary_osc;
    assert!(cases.len() >= 12, "expected 12+ cases, got {}", cases.len());

    let mut ephemerides: HashMap<EphemerisSource, Ephemeris> = HashMap::new();
    let mut failures = Vec::new();
    for (i, c) in cases.iter().enumerate() {
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let eph = ephemeris_for(&mut ephemerides, flags);
        check_case(eph, NodApsMethod::OSCU, i, c, &mut failures);
    }

    if !failures.is_empty() {
        let n = failures.len();
        for f in failures.iter().take(40) {
            eprintln!("{f}");
        }
        panic!("{n} failures (showing first 40)");
    }
}

/// `SE_NODBIT_FOPOINT` (2nd focal point instead of aphelion), combined with
/// `SE_NODBIT_OSCU`: 6 MOSEPH cases — Moon/Mars/Jupiter × 2 epochs.
#[test]
fn golden_nodaps_fopoint() {
    let data = load();
    let cases = &data.fopoint;
    assert!(cases.len() >= 6, "expected 6+ cases, got {}", cases.len());

    let mut ephemerides: HashMap<EphemerisSource, Ephemeris> = HashMap::new();
    let mut failures = Vec::new();
    for (i, c) in cases.iter().enumerate() {
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let eph = ephemeris_for(&mut ephemerides, flags);
        check_case(
            eph,
            NodApsMethod::OSCU | NodApsMethod::FOPOINT,
            i,
            c,
            &mut failures,
        );
    }

    if !failures.is_empty() {
        let n = failures.len();
        for f in failures.iter().take(40) {
            eprintln!("{f}");
        }
        panic!("{n} failures (showing first 40)");
    }
}

/// `SEFLG_TOPOCTR` without a configured topographic position must be
/// rejected, not silently degrade to a geocentric result (a review found
/// `Ephemeris::nod_aps` had no such guard, unlike `Ephemeris::calc`).
#[test]
fn nod_aps_rejects_topoctr_without_config() {
    let eph = Ephemeris::new(EphemerisConfig::default()).expect("Ephemeris::new");
    let err = eph
        .nod_aps(
            2451545.0,
            Body::Mercury,
            CalcFlags::MOSEPH | CalcFlags::TOPOCTR,
            NodApsMethod::MEAN,
        )
        .expect_err("TOPOCTR without config.topographic must error");
    assert!(
        err.to_string().contains("topocentric"),
        "unexpected error: {err}"
    );
}
