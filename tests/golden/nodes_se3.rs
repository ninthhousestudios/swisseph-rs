//! SE3 nodes, apsides and mean lunar elements (swisseph-rs/233, docs/c-ref-se3-delta.md D15,
//! D24-D29) on Swiss (.se3) and JPL (de441.eph). Golden data: `tests/c-gen/gen_nodes_se3.c`
//! (se3 oracle), see its header for the coverage.

use std::collections::HashMap;

use serde::Deserialize;
use swisseph::{
    Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource, NodApsMethod, NodesApsides,
};

#[derive(Deserialize)]
struct CalcCase {
    backend: String,
    body: i32,
    jd: f64,
    flags: u32,
    flag_name: String,
    sid_mode: i32,
    out: [f64; 6],
}

#[derive(Deserialize)]
struct NodApsCase {
    backend: String,
    body: i32,
    jd: f64,
    flags: u32,
    flag_name: String,
    sid_mode: i32,
    method: u32,
    asc: [f64; 6],
    desc: [f64; 6],
    peri: [f64; 6],
    aphe: [f64; 6],
}

#[derive(Deserialize)]
struct Data {
    calc: Vec<CalcCase>,
    nodaps: Vec<NodApsCase>,
    after_calc: Vec<NodApsCase>,
}

fn load() -> Data {
    let path = crate::golden_data_path("nodes_se3.json");
    serde_json::from_str(
        &std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display())),
    )
    .expect("parse nodes_se3.json")
}

/// One `Ephemeris` per (backend, sid_mode), SE3 config on `ephe_se3_install_dir`.
struct Ephemerides(HashMap<(String, i32), Ephemeris>);

impl Ephemerides {
    fn get(&mut self, backend: &str, sid_mode: i32) -> &Ephemeris {
        self.0
            .entry((backend.to_string(), sid_mode))
            .or_insert_with(|| {
                let source = match backend {
                    "SWIEPH" => EphemerisSource::Swiss,
                    "JPLEPH" => EphemerisSource::Jpl,
                    other => panic!("unexpected backend {other}"),
                };
                let mut config = EphemerisConfig {
                    ephemeris_source: source,
                    jpl_filename: (source == EphemerisSource::Jpl).then(|| "de441.eph".into()),
                    ..crate::se3_config()
                };
                if sid_mode != 0 {
                    config.set_sidereal_mode(sid_mode, 0.0, 0.0);
                }
                Ephemeris::new(config).expect("ephemeris for nodes_se3 (ephe/se3, de441.eph)")
            })
    }
}

fn report(failures: &[String]) {
    if !failures.is_empty() {
        for f in failures.iter().take(40) {
            eprintln!("{f}");
        }
        panic!("{} failures (showing first 40)", failures.len());
    }
}

/// `SE_MEAN_NODE` / `SE_MEAN_APOG` positions and speeds (D24 tables, D3 obliquity rate,
/// D13 precession speed).
#[test]
fn golden_nodes_se3_mean_elements() {
    let data = load();
    assert!(data.calc.len() >= 500, "got {}", data.calc.len());
    let mut ephs = Ephemerides(HashMap::new());
    let mut failures = Vec::new();
    for (i, c) in data.calc.iter().enumerate() {
        let eph = ephs.get(&c.backend, c.sid_mode);
        let body = Body::try_from(c.body).expect("C body id");
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let label = format!(
            "case {i} {} {body:?} jd={:.1} {}",
            c.backend, c.jd, c.flag_name
        );
        let got = match eph.calc(c.jd, body, flags) {
            Ok(r) => r.data,
            Err(e) => {
                failures.push(format!("{label}: error: {e}"));
                continue;
            }
        };
        // Positions and speeds both bit-close: no deflection, no numerical differencing
        // beyond C's own (MEAN_NODE_SPEED_INTV).
        for k in 0..6 {
            let eps = 1e-10;
            let diff = (c.out[k] - got[k]).abs();
            if diff > eps {
                failures.push(format!(
                    "{label} [{k}]: expected {:.15e}, got {:.15e}, diff {diff:.3e} > {eps:.0e}",
                    c.out[k], got[k]
                ));
            }
        }
    }
    report(&failures);
}

fn check_nodaps(
    eph: &Ephemeris,
    c: &NodApsCase,
    label: &str,
    failures: &mut Vec<String>,
    tol: impl Fn(&str, usize, Body, CalcFlags) -> f64,
) {
    let body = Body::try_from(c.body).expect("C body id");
    let flags = CalcFlags::from_bits_truncate(c.flags);
    let method = NodApsMethod::from_bits_truncate(c.method);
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
            let eps = tol(name, k, body, flags);
            let diff = (expected[k] - got[k]).abs();
            if diff > eps {
                failures.push(format!(
                    "{label} {name}[{k}]: expected {:.15e}, got {:.15e}, diff {diff:.3e} > {eps:.0e}",
                    expected[k], got[k]
                ));
            }
        }
    }
}

/// `swe_nod_aps`: Moon mean at remote epochs (D24), planets mean (D25) and osculating (D27),
/// J2000 (D26, D28), SIDEREAL (D28).
#[test]
fn golden_nodes_se3_nodaps() {
    let data = load();
    assert!(data.nodaps.len() >= 800, "got {}", data.nodaps.len());
    let mut ephs = Ephemerides(HashMap::new());
    let mut failures = Vec::new();
    for (i, c) in data.nodaps.iter().enumerate() {
        let eph = ephs.get(&c.backend, c.sid_mode);
        let label = format!(
            "case {i} {} body={} method={} jd={:.1} {}",
            c.backend, c.body, c.method, c.jd, c.flag_name
        );
        check_nodaps(eph, c, &label, &mut failures, |point, k, body, flags| {
            tolerance(c.method, point, k, body, flags)
        });
    }
    report(&failures);
}

/// Mean points: positions 1e-10, speeds 1e-8, except the descending node, where Jupiter's at
/// J2000 lies 0.02 deg from the Sun. Deflection then gives it 4e-3 deg/day of speed and a
/// 1.1e-7 deg/day rounding floor, as in nodaps.rs `HELCTR_DEFL_SPEED_FLOOR`. Osculating points:
/// [`crate::nodaps::osc_tolerance`].
fn tolerance(method: u32, point: &str, k: usize, body: Body, flags: CalcFlags) -> f64 {
    if method == NodApsMethod::MEAN.bits() {
        match (point, k >= 3) {
            (_, false) => 1e-10,
            ("desc", true) => 2e-7,
            (_, true) => 1e-8,
        }
    } else {
        crate::nodaps::osc_tolerance(point, k, body, flags)
    }
}

/// C's `swe_calc` then `swe_nod_aps` with the Horizons flags equals a stateless `nod_aps`
/// under SE3 (D15): no obliquity/nutation leak.
#[test]
fn golden_nodes_se3_after_calc() {
    let data = load();
    assert_eq!(data.after_calc.len(), 24);
    let mut ephs = Ephemerides(HashMap::new());
    let mut failures = Vec::new();
    for (i, c) in data.after_calc.iter().enumerate() {
        let eph = ephs.get(&c.backend, c.sid_mode);
        let label = format!("case {i} body={} jd={:.1} {}", c.body, c.jd, c.flag_name);
        check_nodaps(eph, c, &label, &mut failures, |point, k, body, flags| {
            crate::nodaps::osc_tolerance(point, k, body, flags)
        });
    }
    report(&failures);
}

/// Largest position difference (longitude/latitude in deg, distance in AU) between `nod_aps`
/// with and without SPEED, over all four points. Fails on a case above `eps`, if given.
fn max_speed_flag_shift(
    source: EphemerisSource,
    sem: swisseph::Se2Semantics,
    eps: Option<f64>,
) -> f64 {
    let eph = Ephemeris::new(EphemerisConfig {
        ephemeris_source: source,
        jpl_filename: (source == EphemerisSource::Jpl).then(|| "de441.eph".into()),
        se2_semantics: sem,
        ..crate::se3_config()
    })
    .expect("ephemeris (ephe/se3, de441.eph)");
    let backend = if source == EphemerisSource::Jpl {
        CalcFlags::JPLEPH
    } else {
        CalcFlags::SWIEPH
    };
    let mut max = 0.0f64;
    let mut failures = Vec::new();
    for body in [
        Body::Sun,
        Body::Moon,
        Body::Mercury,
        Body::Mars,
        Body::Jupiter,
        Body::Pluto,
        Body::Chiron,
    ] {
        for method in [
            NodApsMethod::MEAN,
            NodApsMethod::OSCU,
            NodApsMethod::OSCU_BAR,
        ] {
            for frame in [
                CalcFlags::empty(),
                CalcFlags::J2000,
                CalcFlags::HELCTR,
                CalcFlags::BARYCTR,
            ] {
                for jd in [2_415_020.5, 2_451_545.0, 2_460_310.5] {
                    let flags = backend | frame;
                    let label = format!("{source:?} {body:?} {method:?} {frame:?} jd={jd}");
                    let run = |f| {
                        let r = eph
                            .nod_aps(jd, body, f, method)
                            .unwrap_or_else(|e| panic!("{label}: {e}"));
                        [r.ascending, r.descending, r.perihelion, r.aphelion]
                    };
                    let (with, without) = (run(flags | CalcFlags::SPEED), run(flags));
                    for (point, (a, b)) in ["asc", "desc", "peri", "aphe"]
                        .iter()
                        .zip(with.iter().zip(&without))
                    {
                        for k in 0..3 {
                            let mut d = (a[k] - b[k]).abs();
                            if k == 0 {
                                d = d.min(360.0 - d);
                            }
                            max = max.max(d);
                            if eps.is_some_and(|eps| d > eps) {
                                failures.push(format!("{label} {point}[{k}]: {d:.3e}"));
                            }
                        }
                    }
                }
            }
        }
    }
    report(&failures);
    max
}

/// D63: SPEED does not change the positions of any of the four points. Under the SE 2.10.04
/// rule it did, so the same comparison must show a shift there.
#[test]
fn nod_aps_speed_flag_keeps_positions() {
    for source in [EphemerisSource::Swiss, EphemerisSource::Jpl] {
        let se3 = max_speed_flag_shift(source, swisseph::Se2Semantics::default(), Some(1e-10));
        let se2 = max_speed_flag_shift(
            source,
            swisseph::Se2Semantics {
                nodes_apsides: true,
                ..swisseph::Se2Semantics::default()
            },
            None,
        );
        eprintln!("{source:?}: max shift SE3 {se3:.3e}, SE2 {se2:.3e}");
        assert!(
            se2 > 1e-5,
            "{source:?}: the SE2 rule shifts positions: {se2:.3e}"
        );
    }
}
