use serde::Deserialize;
use swisseph::{Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource};

#[derive(Deserialize)]
struct CalcCase {
    body: i32,
    #[allow(dead_code)]
    body_name: String,
    jd: f64,
    flags: u32,
    flag_name: String,
    retflag: u32,
    output: [f64; 6],
}

/// Split generator (swisseph-rs/240): Moshier rows from se2, Swiss/JPL rows from the
/// `golden-oracle-files` oracle.
fn load() -> Vec<CalcCase> {
    crate::load_split("fictitious")
}

#[test]
fn golden_fictitious() {
    let eph_moshier = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Moshier,
        ephe_path: Some(crate::ephe_dir()),
        ..crate::se2_config()
    })
    .unwrap();

    let eph_sweph = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ..crate::files_config("fictitious")
    })
    .unwrap();

    let cases = load();
    assert!(
        cases.len() >= 240,
        "expected 240+ cases, got {}",
        cases.len()
    );

    let mut failures = Vec::new();
    for (i, c) in cases.iter().enumerate() {
        let body = Body::fictitious(c.body).unwrap_or_else(|e| {
            panic!("case {i} body={}: {e}", c.body);
        });
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let eph = if flags.contains(CalcFlags::SWIEPH) {
            &eph_sweph
        } else {
            &eph_moshier
        };

        let result = match eph.calc(c.jd, body, flags) {
            Ok(r) => r,
            Err(e) => {
                failures.push(format!(
                    "case {i} body={} ({}) jd={:.1} {}: error: {e}",
                    c.body, c.body_name, c.jd, c.flag_name
                ));
                continue;
            }
        };

        let label = format!(
            "case {i} body={} ({}) jd={:.1} {}",
            c.body, c.body_name, c.jd, c.flag_name
        );

        let retflag_expected = CalcFlags::from_bits_truncate(c.retflag);
        let retflag_mask = CalcFlags::SWIEPH | CalcFlags::MOSEPH | CalcFlags::SPEED;
        if result.flags_used & retflag_mask != retflag_expected & retflag_mask {
            failures.push(format!(
                "{label}: retflag mismatch: expected {:?}, got {:?}",
                retflag_expected & retflag_mask,
                result.flags_used & retflag_mask,
            ));
        }

        for k in 0..6 {
            let diff = (c.output[k] - result.data[k]).abs();
            let is_swieph = flags.contains(CalcFlags::SWIEPH);
            let eps = if k >= 3 && is_swieph {
                1e-10
            } else if k >= 3 {
                1e-7
            } else if is_swieph {
                5e-9
            } else {
                1e-9
            };
            if diff > eps {
                failures.push(format!(
                    "{label} [{k}]: expected {:.15e}, got {:.15e}, diff {diff:.3e} (eps {eps:.0e})",
                    c.output[k], result.data[k]
                ));
            }
        }
    }

    if !failures.is_empty() {
        let n = failures.len();
        for f in failures.iter().take(200) {
            eprintln!("{f}");
        }
        panic!("{n} element failures (showing first 200)");
    }
}

/// D59 (swisseph-rs/241): independent check of the HELCTR|SPEED light-time speed, which SE3 C
/// got wrong (mixed barycentric/heliocentric distance) until se3work e117c89. The light-time
/// part of the speed, apparent minus TRUEPOS, must equal the time derivative of the light-time
/// displacement, apparent minus TRUEPOS position (central difference, h = 0.01 d).
/// The difference cancels the element rates that the Keplerian velocity of `osc_el_plan` leaves
/// out (Vulcan's position derivative differs from its speed by ~0.03 deg/day in C too).
/// Measured: Vulcan <= 2.5e-6 deg/day (the back-extrapolation uses that velocity), the others
/// <= 1.2e-8. The bug fails it on every body (Vulcan 0.73 deg/day, White Moon 7e-3, Uranians
/// up to 1.3e-4).
#[test]
fn fictitious_helctr_lt_speed() {
    let eph = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ..crate::files_config("fictitious")
    })
    .unwrap();
    let base = CalcFlags::SWIEPH | CalcFlags::HELCTR;
    let h = 0.01;
    let mut failures = Vec::new();
    for ipl in [40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 55, 56] {
        let body = Body::fictitious(ipl).unwrap();
        let eps = if ipl == 55 { 1e-5 } else { 5e-8 };
        for jd in [2451545.0, 2415020.0, 2460600.5, 2305447.5] {
            let pos = |t: f64, f: CalcFlags| eph.calc(t, body, f).unwrap().data;
            let app = pos(jd, base | CalcFlags::SPEED);
            let tru = pos(jd, base | CalcFlags::SPEED | CalcFlags::TRUEPOS);
            let (ap, am) = (pos(jd + h, base), pos(jd - h, base));
            let (tp, tm) = (
                pos(jd + h, base | CalcFlags::TRUEPOS),
                pos(jd - h, base | CalcFlags::TRUEPOS),
            );
            for k in 0..3 {
                let mut lt_p = ap[k] - tp[k];
                let mut lt_m = am[k] - tm[k];
                if k == 0 {
                    lt_p = (lt_p + 180.0).rem_euclid(360.0) - 180.0;
                    lt_m = (lt_m + 180.0).rem_euclid(360.0) - 180.0;
                }
                let fd = (lt_p - lt_m) / (2.0 * h);
                let diff = (app[3 + k] - tru[3 + k] - fd).abs();
                if diff > eps {
                    failures.push(format!(
                        "body={ipl} jd={jd:.1} [{}]: light-time speed {:.3e}, d/dt of displacement {fd:.3e}, diff {diff:.3e} (eps {eps:.0e})",
                        3 + k,
                        app[3 + k] - tru[3 + k]
                    ));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[derive(Deserialize)]
struct BuiltinCase {
    body: i32,
    jd: f64,
    flags: u32,
    retflag: i32,
    output: [f64; 6],
}

/// The built-in fictitious bodies (C `swi_builtin_fict[]`), used when no `seorbel.txt` is
/// found (swisseph-rs/253, /270, c-ref-se3-delta.md D61, D71). The dir holds only
/// `sepl_12.se3`/`sepl_18.se3`, as in `gen_fictitious_builtin.c`. Bodies 40..69 are the 30
/// built-in records; 70 is past the last one, so C and the port error.
///
/// VEA (65) is 80000 AU away: one ulp of a coordinate (1.46e-11 AU) is 2.9e-5 AU/day in the
/// deflection speed, a difference over `DEFL_SPEED_INTV` = 5e-7 d. With NOGDEFL the port equals
/// C bit for bit, so only its geocentric AU/day components get a wider tolerance.
#[test]
fn golden_fictitious_builtin() {
    let dir = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("fictitious-builtin");
    std::fs::create_dir_all(&dir).expect("create dir");
    for f in ["sepl_12.se3", "sepl_18.se3"] {
        let dst = dir.join(f);
        if !dst.exists() {
            std::os::unix::fs::symlink(crate::ephe_se3_dir().join(f), &dst).expect("symlink");
        }
    }
    assert!(!dir.join("seorbel.txt").exists());
    let eph = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ephe_path: Some(dir),
        ..EphemerisConfig::default()
    })
    .expect("ephemeris");

    let cases: Vec<BuiltinCase> = crate::load_json("fictitious_builtin.json");
    assert_eq!(cases.len(), 31 * 7 * 4);
    let mut failures = Vec::new();
    for c in &cases {
        let body = Body::fictitious(c.body).expect("fictitious id");
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let label = format!("body={} jd={:.1} flags={:#x}", c.body, c.jd, c.flags);
        match (eph.calc(c.jd, body, flags), c.retflag < 0) {
            (Err(_), true) => {}
            (Err(e), false) => failures.push(format!("{label}: error: {e}")),
            (Ok(_), true) => failures.push(format!("{label}: C errors, port succeeds")),
            (Ok(r), false) => {
                for k in 0..6 {
                    let diff = (c.output[k] - r.data[k]).abs();
                    let au_per_day = k == 5 || (k >= 3 && flags.contains(CalcFlags::XYZ));
                    let eps = if c.body == 65 && au_per_day && !flags.contains(CalcFlags::HELCTR) {
                        6e-5
                    } else if k >= 3 {
                        5e-7
                    } else {
                        5e-9
                    };
                    if diff > eps {
                        failures.push(format!(
                            "{label} [{k}]: expected {:.15e}, got {:.15e}, diff {diff:.3e}",
                            c.output[k], r.data[k]
                        ));
                    }
                }
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} failures\n{}",
        failures.len(),
        failures.join("\n")
    );
}
