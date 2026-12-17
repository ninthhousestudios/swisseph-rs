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

/// Swiss/JPL base config for the golden-data cases: the split generator's files oracle
/// (swisseph-rs/240).
fn golden_files() -> EphemerisConfig {
    crate::files_config("nodaps")
}

/// Swiss/JPL base config for the hardcoded C 2.10.04 probes in this file.
fn se2_files() -> EphemerisConfig {
    EphemerisConfig {
        ephe_path: Some(crate::ephe_dir()),
        ..crate::se2_config()
    }
}

/// Ephemeris cache keyed by backend, shared across the osculating batteries
/// (which mix `SEFLG_MOSEPH`/`SEFLG_SWIEPH`/`SEFLG_JPLEPH` cases). Moshier is always on the
/// se2 oracle; Swiss/JPL start from `files` ([`golden_files`] or [`se2_files`]).
fn ephemeris_for(
    cache: &mut HashMap<EphemerisSource, Ephemeris>,
    flags: CalcFlags,
    files: fn() -> EphemerisConfig,
) -> &Ephemeris {
    let source = if flags.contains(CalcFlags::JPLEPH) {
        EphemerisSource::Jpl
    } else if flags.contains(CalcFlags::SWIEPH) {
        EphemerisSource::Swiss
    } else {
        EphemerisSource::Moshier
    };
    cache.entry(source).or_insert_with(|| {
        let config = match source {
            EphemerisSource::Moshier => crate::se2_config(),
            EphemerisSource::Swiss => EphemerisConfig {
                ephemeris_source: EphemerisSource::Swiss,
                ..files()
            },
            EphemerisSource::Jpl => EphemerisConfig {
                ephemeris_source: EphemerisSource::Jpl,
                jpl_filename: Some("de441.eph".into()),
                ..files()
            },
            other => unreachable!("source derived from SWIEPH/JPLEPH flags only: {other:?}"),
        };
        Ephemeris::new(config).expect("Ephemeris::new")
    })
}

/// Tolerance for one osculating-branch component `k` (0..2 = position, 3..5 =
/// speed) of the given node/apsis `point`.
///
/// Positions match C to ~3e-11° on all three backends (swisseph-rs/187 fixed the
/// double frame bias, the missing nutation-rate term and 2.10.04's stale save area —
/// docs/swisseph-c-potential-bugs.md §8, §12). Speeds are central differences of
/// those positions (`dt` = 1e-4 d for the Moon), so a ~2e-11° position residual
/// shows up as ~2.6e-7°/day on the Moon's perigee/apogee. The descending-node speed
/// floor covers one case, Jupiter 1950-Jan-1 (SWIEPH; 2.4e-6 JPL), where the node
/// is inside the solar disk: deflection and aberration together leave 6.6e-6°/day,
/// and with either one off it matches exactly. Per CLAUDE.md, that deflection-speed
/// residual is not chased further. The Moon's NONUT samples (also J2000/SIDEREAL, which force
/// NONUT in SE3) differ from C's by ~1e-14 relative (Swiss Moon evaluation, measured
/// sample by sample), which reaches 5.2e-7 deg/day on the 2024 perigee speed
/// (nodes_se3, swisseph-rs/233); only those get 6e-7 (swisseph-rs/242).
pub(super) fn osc_tolerance(point: &str, k: usize, body: Body, flags: CalcFlags) -> f64 {
    let moon_nonut = body == Body::Moon
        && flags.intersects(CalcFlags::NONUT | CalcFlags::J2000 | CalcFlags::SIDEREAL);
    match (point, k >= 3) {
        (_, false) => 1e-10,
        ("desc", true) => 1e-5,
        (_, true) if moon_nonut => 6e-7,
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
            let eps = osc_tolerance(name, k, body, flags);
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

/// Split generator (swisseph-rs/240): the Moshier half (`nodaps.json`, se2) and the
/// Swiss/JPL half (`nodaps_files.json`, its `golden-oracle-files` oracle), section by section.
fn load() -> GoldenData {
    let mut data: GoldenData = crate::load_json("nodaps.json");
    let files: GoldenData = crate::load_json("nodaps_files.json");
    data.mean.extend(files.mean);
    data.oscu.extend(files.oscu);
    data.oscu_bar.extend(files.oscu_bar);
    data.fopoint.extend(files.fopoint);
    data.helctr_bary_mean.extend(files.helctr_bary_mean);
    data.helctr_bary_osc.extend(files.helctr_bary_osc);
    data.asteroid.extend(files.asteroid);
    data.asteroid_after_calc.extend(files.asteroid_after_calc);
    data
}

/// Tolerance for one mean-branch component `k` (0..2 = position, 3..5 = speed).
///
/// Raw geometry and apparent output alike match C to ~2e-13° / ~4e-9°/day, for every
/// point, including Jupiter's ill-conditioned descending node (docs/swisseph-c-potential-bugs.md §7).
/// The apparent descending node used to need 1e-3°. That gap was 2.10.04's no-op save-area
/// restore (§12, fixed in SE3 3.02.00), not FP-ordering noise (swisseph-rs/187, 261).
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
            .or_insert_with(|| Ephemeris::new(crate::se2_config()).expect("Ephemeris::new"));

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
        let eph = ephemeris_for(&mut ephemerides, flags, golden_files);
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
        let eph = ephemeris_for(&mut ephemerides, flags, golden_files);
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

/// Speed tolerance (deg/day) for a mean descending node seen from the Sun's centre with light
/// deflection on. The observer sits in the deflecting body, and Jupiter's descending node then
/// gets a deflection "speed" of ~5e-3 deg/day (3e-5 with NOGDEFL). `swi_deflect_light` takes it
/// as a difference over `DEFL_SPEED_INTV` = 5e-7 d of ~5 AU vectors. One ulp of the deflected
/// position (9e-16 AU) is then ~2e-9 AU/day of speed, and sub-ulp input changes move the result
/// in steps of 1.3-2.7e-9 AU/day (measured by perturbing the Rust input). SE3's precession speed
/// (D13) changes that input by 2e-10 AU/day. That moved C's result by ~1e-8 AU/day (1.1e-7
/// deg/day), while Rust's, from the same input bit for bit, stayed on the SE2 value
/// (swisseph-rs/233). Same floor as `<stateless_tolerance>` §1: not chased.
const HELCTR_DEFL_SPEED_FLOOR: f64 = 2e-7;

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
        let eph = ephemeris_for(&mut ephemerides, flags, golden_files);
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
                let eps = if name == "desc" && k >= 3 && flags.contains(CalcFlags::HELCTR) {
                    HELCTR_DEFL_SPEED_FLOOR
                } else {
                    tolerance(k)
                };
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
        let eph = ephemeris_for(&mut ephemerides, flags, golden_files);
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
        let eph = ephemeris_for(&mut ephemerides, flags, golden_files);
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
    let eph = ephemeris_for(&mut cache, CalcFlags::JPLEPH, se2_files);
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

/// SPEED + JPLHOR_APPROX before 1962 (where APPROX would switch to IAU 1976
/// precession / IAU 1980 nutation) is plain `nod_aps`: it strips the flag
/// (swecl.c:5121), so the result equals the no-Horizons call (swisseph-rs/209).
/// C's swetest shows up to ~2e-5° (7e-4° for a low-inclination node) more:
/// that is libswe's date-keyed nutation cache, not the library — see CLAUDE.md
/// `<stateless_tolerance>` §4. `nod_aps_after_calc` deliberately does not
/// emulate that leak with SPEED, so it must equal the cold call here.
///
/// Expected values: C 2.10.04 libswe, de441.eph, cold cache (`swe_close` and
/// no preceding `swe_calc`), `SEFLG_JPLEPH|SEFLG_SPEED|SEFLG_JPLHOR_APPROX`,
/// `SE_NODBIT_OSCU`; per point `[lon, lat, lon_speed]`, order asc, desc, peri, aphe.
#[test]
fn oscu_speed_jplhor_approx_pre1962_cold() {
    if !crate::ephe_dir().join("de441.eph").exists() {
        eprintln!("SKIP: ephe/de441.eph not found");
        return;
    }
    #[rustfmt::skip]
    let cases: [(f64, i32, [[f64; 3]; 4]); 20] = [
        (2305447.5, 0, [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [276.1369072704431, -3.147462606289012e-05, 0.0015815691160872916], [96.136902875126, 3.133454798751778e-05, 0.001581572002746892]]),
        (2305447.5, 1, [[300.3988274549266, 3.655506382499241e-13, -0.02146509739879768], [120.39882745492658, -3.167882832180575e-13, -0.021465097459269198], [24.5814683086141, 5.22036744725659, -1.3453121506695565], [204.5814683086153, -5.220367447257014, -1.3453121508029573]]),
        (2305447.5, 2, [[297.8679306172273, 1.9366544581668467e-05, 1.120555844018531], [262.9737686549903, 1.2849128915038124e-05, 0.7427670237339599], [291.7271341796535, 1.3648665556878847, 1.3441025618939837], [270.78169609970223, -1.0725091244556613, 0.7021040825470781]]),
        (2305447.5, 3, [[323.70350394330944, 3.481330324557566e-05, 1.534031472403411], [268.59055501960773, 9.99045696323617e-06, 0.5905599435680386], [237.16408412209194, 4.206855362697047, 1.60147683449668], [290.93623605048896, -1.1778855605177205, 0.5881337458228493]]),
        (2305447.5, 4, [[5.0815448286366, 1.3825865125896867e-05, 0.0707091340878273], [246.86956557730076, 7.385196804604041e-06, 0.37038406520376355], [308.6958874185362, -1.1577887633562616, 0.40678957348003775], [184.71714058258658, 2.398484208470296, -0.07183233225862394]]),
        (2305447.5, 5, [[95.5195753259088, 4.038735057181806e-06, -0.23740274535325753], [276.93295292206363, 2.833077442139571e-06, 0.16214877696987962], [355.7809341109115, -1.2862650126326176, 0.048087945536349756], [197.19052133216823, 1.3161183994708139, 0.023368111469426595]]),
        (2305447.5, 6, [[111.38886320804117, 2.174791162496521e-06, -0.12133825796076997], [289.2488745354467, 1.6668928445946419e-06, 0.08950181898220654], [87.9354962483943, -1.0019889609719619, -0.11856968336485953], [270.1769803475131, 0.8168611324213161, 0.09159436045406162]]),
        (2305447.5, 7, [[70.38217858125267, 1.0468871824820235e-06, -0.047585604832612205], [253.15486677217888, 1.0146940601427753e-06, 0.04490495362371686], [166.14021419380944, 0.7897980960214669, -0.016610501742928593], [340.8639818137832, -0.7545163214459234, 0.029236420293264963]]),
        (2305447.5, 8, [[128.2561302878891, 7.136751044185807e-07, -0.030123111842702947], [306.5324654812125, 7.190862206553582e-07, 0.028571536790481165], [83.18961277634186, -1.286329941496109, -0.011624090504737693], [264.22269063959976, 1.2084598967814824, 0.05080751791526002]]),
        (2305447.5, 9, [[105.20432787526933, 5.631814998330736e-07, -0.025032286157531728], [284.9237460892555, 6.798405155680443e-07, 0.02875358835939735], [220.58889773668093, 15.519087517623117, 0.017582900338386075], [37.83841453561079, -15.924091516919084, -0.01029674586185796]]),
        (2433282.5, 0, [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [282.0919103778339, -0.00014160060228998297, 0.0007540110957439374], [102.0919143033892, 0.00014168328970808362, 0.0007539956877726359]]),
        (2433282.5, 1, [[12.560950708145931, -4.3705510702412424e-13, -0.1471954234453198], [192.560950708145, 7.428374286105112e-13, -0.14719542343548245], [201.6515120112249, -0.7945667071188736, -1.9022943463231348], [21.651512011225254, 0.7945667071197067, -1.9022943464616793]]),
        (2433282.5, 2, [[297.4463341669231, -2.5315838906243345e-05, 1.153243218908023], [264.1601908502408, -1.6083098603414335e-05, 0.7358862989828742], [289.90248238742504, 1.4592876955024863, 1.3858177450170983], [272.49856944804895, -1.1090901772816808, 0.6982377380520364]]),
        (2433282.5, 3, [[321.8909569733851, -4.81453719701238e-05, 1.7157154004833755], [269.92910561051406, -1.2602345971374781e-05, 0.5894214289156602], [234.91348571035465, 3.81470603900134, 1.3581902131542072], [293.10855253252845, -1.22288598809832, 0.5892946892757864]]),
        (2433282.5, 4, [[7.338898689215174, -1.839233362071239e-05, 0.04150157471145623], [248.51335961403987, -9.202554537693711e-06, 0.37116449018809405], [312.60730355397595, -1.1676993550407837, 0.4015644850314056], [191.35236601998295, 2.1655312738805557, 0.01687365661745139]]),
        (2433282.5, 5, [[99.95900202632237, -5.094320665865084e-06, -0.2390417567231679], [279.9651488050926, -2.8911146759168536e-06, 0.13469941103190802], [2.3260762756861366, -1.295219278769161, 0.027305536231513668], [203.76728299430775, 1.2692022361498791, 0.04281716405301864]]),
        (2433282.5, 6, [[114.84591153521221, -2.6884339631813837e-06, -0.11958638896513181], [292.0626718406616, -2.036693397677537e-06, 0.08955418342677213], [89.16813177385636, -1.0862078571627716, -0.12399427420542074], [271.1936046869694, 0.8840531003899562, 0.08866135249048687]]),
        (2433282.5, 7, [[72.41283021081907, -1.2449835280915703e-06, -0.048334893116288], [255.01163863274346, -1.1831040527878266e-06, 0.04571011248574407], [174.33260964464174, 0.777507243324742, -0.019329761445588615], [348.7403048517977, -0.752707093125702, 0.013601155894122629]]),
        (2433282.5, 8, [[132.28804146951362, -8.210360686112968e-07, -0.02880830628705481], [310.3316134657363, -8.100284483620207e-07, 0.028060102390972747], [32.48602847313673, -1.7853625188997313, -0.013475499509007489], [215.90071119708637, 1.7378407024993061, 0.01394938603698224]]),
        (2433282.5, 9, [[109.92373299824558, -6.268197468082153e-07, -0.02451685945948161], [289.40239018658565, -7.452762441889342e-07, 0.02867880948928475], [226.5353232074981, 15.31637905138244, 0.020535970707432516], [43.96690810234314, -15.788977424029316, -0.0120685959788962]]),
    ];
    const POINTS: [&str; 4] = ["asc", "desc", "peri", "aphe"];
    let mut cache = HashMap::new();
    let eph = ephemeris_for(&mut cache, CalcFlags::JPLEPH, se2_files);
    let hor = CalcFlags::JPLEPH | CalcFlags::SPEED | CalcFlags::JPLHOR_APPROX;
    let plain = CalcFlags::JPLEPH | CalcFlags::SPEED;
    let mut failures = Vec::new();
    for (jd, ipl, want) in cases {
        let body = Body::try_from(ipl).expect("valid body");
        let r = eph
            .nod_aps(jd, body, hor, NodApsMethod::OSCU)
            .expect("nod_aps");
        let got = [r.ascending, r.descending, r.perihelion, r.aphelion];
        for (p, (g, w)) in got.iter().zip(want.iter()).enumerate() {
            for (j, k) in [0usize, 1, 3].into_iter().enumerate() {
                let d = (g[k] - w[j]).abs();
                let d = if k == 0 { d.min(360.0 - d) } else { d };
                if d > osc_tolerance(POINTS[p], k, body, hor) {
                    failures.push(format!(
                        "jd={jd} ipl={ipl} {}[{k}]: got {} want {} (diff {d:e})",
                        POINTS[p], g[k], w[j]
                    ));
                }
            }
        }
        let cold_plain = eph
            .nod_aps(jd, body, plain, NodApsMethod::OSCU)
            .expect("nod_aps");
        assert_eq!(
            r, cold_plain,
            "jd={jd} ipl={ipl}: JPLHOR_APPROX is stripped"
        );
        let after = eph
            .nod_aps_after_calc(jd, body, hor, NodApsMethod::OSCU)
            .expect("nod_aps_after_calc");
        assert_eq!(r, after, "jd={jd} ipl={ipl}: SPEED leak is not emulated");
    }
    assert!(
        failures.is_empty(),
        "{} failures:\n{}",
        failures.len(),
        failures.join("\n")
    );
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
                let base = if source == EphemerisSource::Moshier {
                    se2_files()
                } else {
                    golden_files()
                };
                Ephemeris::new(EphemerisConfig {
                    ephemeris_source: source,
                    jpl_filename: (source == EphemerisSource::Jpl).then(|| "de441.eph".into()),
                    asteroid_numbers: vec![433],
                    ..base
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
        let eph = ephemeris_for(&mut cache, flags, golden_files);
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
