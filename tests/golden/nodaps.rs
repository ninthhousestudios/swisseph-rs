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
    method: u32,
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
    asteroid: Vec<MeanCase>,
    asteroid_after_calc: Vec<MeanCase>,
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
pub(super) fn osc_tolerance(point: &str, k: usize) -> f64 {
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
    check_case_with(eph, method, false, i, c, failures);
}

/// [`check_case`], optionally through `nod_aps_after_calc` (C's `swe_calc`
/// then `swe_nod_aps`).
fn check_case_with(
    eph: &Ephemeris,
    method: NodApsMethod,
    after_calc: bool,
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
    } = match if after_calc {
        eph.nod_aps_after_calc(c.jd, body, flags, method)
    } else {
        eph.nod_aps(c.jd, body, flags, method)
    } {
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
/// no real barycentric frame — `SE_NODBIT_OSCU_BAR` there returns the same
/// `Error::CError` text as `calc`'s Moshier `BARYCTR` gate (see
/// `nodaps_oscu_bar_moshier_error`); this battery is SWIEPH-only.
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

/// `nod_aps_after_calc` reproduces C's `swe_calc(te, ipl, fl)` followed by
/// `swe_nod_aps(te, ipl, fl, OSCU)` with `fl` lacking SPEED, the sequence swetest
/// runs (swisseph-rs/207). C's date-keyed obliquity cache then carries the
/// JPLHOR_APPROX obliquity into `swe_nod_aps`, which strips the flag itself.
/// Nutation is refreshed by `swe_nod_aps`'s own SPEED calc, including before
/// 1962, where JPLHOR_APPROX switches nutation to IAU 1980 (the 2430000.5 Moon
/// row catches a stale-nutation model). Without a Horizons flag the two entry
/// points agree.
///
/// Expected values: C 2.10.04 libswe, de441.eph, `swe_close` between cases,
/// `fl = SEFLG_JPLEPH | (hor ? SEFLG_JPLHOR : 0)` (no EOP file, so JPLHOR
/// falls back to JPLHOR_APPROX); columns asc, desc, peri, aphe longitude.
#[test]
fn oscu_after_calc_keeps_jplhor_obliquity() {
    if !crate::ephe_dir().join("de441.eph").exists() {
        eprintln!("SKIP: ephe/de441.eph not found");
        return;
    }
    #[rustfmt::skip]
    let cases: [(f64, i32, bool, [f64; 4]); 12] = [
        (2451544.5, 1, false, [123.97967671994289, 303.97967671994354, 72.23231017580147, 252.23231017580096]),
        (2451544.5, 1, true, [123.97976593486982, 303.97976593486976, 72.23230995899229, 252.23230995899232]),
        (2451544.5, 3, false, [321.32979573922216, 270.0320996002021, 234.45911112730818, 293.3801227468003]),
        (2451544.5, 3, true, [321.3296778561941, 270.03216776611333, 234.45911075169644, 293.380122662559]),
        (2451544.5, 9, false, [110.54356903461623, 289.9826330406393, 226.60006721566464, 44.035118368562365]),
        (2451544.5, 9, true, [110.543599783489, 289.98266222249697, 226.60006535326673, 44.035116356231114]),
        (2430000.5, 1, false, [185.5521543308337, 5.552154330833079, 202.37992154498593, 22.37992154498503]),
        (2430000.5, 1, true, [185.5521455140813, 5.552145514080984, 202.3799213537473, 22.37992135374772]),
        (2430000.5, 3, false, [330.04212825851096, 272.9592187016898, 242.52023175435252, 296.21441398899844]),
        (2430000.5, 3, true, [330.0420742802858, 272.9592740646689, 242.52023147219145, 296.2144139134416]),
        (2430000.5, 9, false, [109.59351600863515, 289.36157083328806, 225.40470858666592, 42.65665802614042]),
        (2430000.5, 9, true, [109.59354131501549, 289.36159484048113, 225.4047070212719, 42.65665634233182]),
    ];
    let mut cache = HashMap::new();
    let eph = ephemeris_for(&mut cache, CalcFlags::JPLEPH);
    for (jd, ipl, hor, want) in cases {
        let body = Body::try_from(ipl).expect("valid body");
        let flags = if hor {
            CalcFlags::JPLEPH | CalcFlags::DPSIDEPS_1980
        } else {
            CalcFlags::JPLEPH
        };
        let r = eph
            .nod_aps_after_calc(jd, body, flags, NodApsMethod::OSCU)
            .expect("nod_aps_after_calc");
        let got = [
            r.ascending[0],
            r.descending[0],
            r.perihelion[0],
            r.aphelion[0],
        ];
        for k in 0..4 {
            assert!(
                (got[k] - want[k]).abs() < 1e-9,
                "jd={jd} ipl={ipl} hor={hor} point {k}: got {} want {}",
                got[k],
                want[k]
            );
        }
        if !hor {
            let cold = eph
                .nod_aps(jd, body, flags, NodApsMethod::OSCU)
                .expect("nod_aps");
            assert_eq!(
                cold, r,
                "jd={jd} ipl={ipl}: no Horizons flag, no cache effect"
            );
        }
    }
}

/// `SE_NODBIT_OSCU_BAR` on Moshier for a planet beyond 6 AU (Pluto; Jupiter
/// stays heliocentric and succeeds): C's `swe_nod_aps` calls `swe_calc` with
/// `SEFLG_MOSEPH|SEFLG_BARYCTR` and returns rc=-1 with its serr (C 2.10.04
/// probe), so Rust gives the same `CError` as `calc` (swisseph-rs/211).
#[test]
fn nodaps_oscu_bar_moshier_error() {
    let eph = Ephemeris::new(EphemerisConfig::default()).unwrap();
    match eph.nod_aps(
        2451545.0,
        Body::Pluto,
        CalcFlags::MOSEPH | CalcFlags::SPEED,
        NodApsMethod::OSCU_BAR,
    ) {
        Err(swisseph::Error::CError(m)) => {
            assert_eq!(m, "barycentric Moshier positions are not supported.")
        }
        other => panic!("{:?}", other.map(|r| r.ascending)),
    }
}

/// `.se1` asteroids (Chiron, Ceres, 433 Eros) under every planetary source:
/// like `calc`, `nod_aps` reads the asteroid from its seas/se* file and takes
/// only the Sun from the Moshier/JPL source (swisseph-rs/210, which errored
/// with `EphemerisNotAvailable` for Moshier and JPL). Each source runs on an
/// `Ephemeris` configured for it, both entry points, MEAN (which falls through
/// to the osculating branch for asteroids) and OSCU, with and without SPEED.
/// C: 2.10.04 libswe; `asteroid_after_calc` runs `swe_calc` first.
#[test]
fn golden_nodaps_asteroid() {
    let data = load();
    let mut ephemerides: HashMap<EphemerisSource, Ephemeris> = HashMap::new();
    let mut failures = Vec::new();
    for (after_calc, cases) in [(false, &data.asteroid), (true, &data.asteroid_after_calc)] {
        assert!(cases.len() >= 60, "expected 60+ cases, got {}", cases.len());
        for (i, c) in cases.iter().enumerate() {
            let flags = CalcFlags::from_bits_truncate(c.flags);
            let source = if flags.contains(CalcFlags::JPLEPH) {
                EphemerisSource::Jpl
            } else if flags.contains(CalcFlags::SWIEPH) {
                EphemerisSource::Swiss
            } else {
                EphemerisSource::Moshier
            };
            let eph = ephemerides.entry(source).or_insert_with(|| {
                Ephemeris::new(EphemerisConfig {
                    ephemeris_source: source,
                    ephe_path: Some(crate::ephe_dir()),
                    jpl_filename: (source == EphemerisSource::Jpl).then(|| "de441.eph".into()),
                    asteroid_numbers: vec![433],
                    ..Default::default()
                })
                .expect("Ephemeris::new")
            });
            let method = NodApsMethod::from_bits_truncate(c.method);
            check_case_with(eph, method, after_calc, i, c, &mut failures);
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

/// IntpApogee/IntpPerigee are point bodies like the other nodes/apsides:
/// `nod_aps` rejects them with `InvalidBody` on every backend. C passes them
/// through its guard and returns NaN (swisseph-c-potential-bugs.md §13;
/// swisseph-rs/213, which failed late with `EphemerisNotAvailable`).
#[test]
fn nodaps_rejects_interpolated_apsides() {
    let mut cache = HashMap::new();
    for flags in [CalcFlags::MOSEPH, CalcFlags::SWIEPH, CalcFlags::JPLEPH] {
        let eph = ephemeris_for(&mut cache, flags);
        for (body, raw) in [(Body::IntpApogee, 21), (Body::IntpPerigee, 22)] {
            for method in [NodApsMethod::MEAN, NodApsMethod::OSCU] {
                match eph.nod_aps(2451545.0, body, flags | CalcFlags::SPEED, method) {
                    Err(swisseph::Error::InvalidBody(r)) => assert_eq!(r, raw),
                    other => panic!("{flags:?} {body:?}: {:?}", other.map(|r| r.ascending)),
                }
            }
        }
    }
}
