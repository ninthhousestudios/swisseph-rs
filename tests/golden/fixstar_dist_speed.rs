//! SE3 fixed-star distance speed (SE3 §29.3 g, swisseph-rs/224, D47): `fixstar2` + SPEED
//! returns the geometric radial velocity relative to the observer as the distance speed.
//! Golden data: `tests/c-gen/gen_fixstar_dist_speed.c` (se3 oracle). Ecliptic-of-date
//! angular speeds wait for swisseph-rs/229 (D3) and are not asserted; positions and the
//! distance speed are, in every frame (see the generator header).

use serde::Deserialize;
use swisseph::{CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource};

#[derive(Deserialize)]
struct Case {
    backend: String,
    star: String,
    jd: f64,
    flags: u32,
    flag_name: String,
    retflag: u32,
    output: [f64; 6],
}

/// C's `swe_set_sid_mode(SE_SIDM_LAHIRI, 0, 0)` in the generator.
const SIDM_LAHIRI: i32 = 1;

fn eph(source: EphemerisSource) -> Ephemeris {
    let mut config = EphemerisConfig {
        ephemeris_source: source,
        ephe_path: Some(crate::ephe_se3_install_dir()),
        jpl_filename: (source == EphemerisSource::Jpl).then(|| "de441.eph".to_string()),
        ..EphemerisConfig::default()
    };
    config.set_sidereal_mode(SIDM_LAHIRI, 0.0, 0.0);
    Ephemeris::new(config).expect("ephemeris for fixstar_dist_speed (ephe/de441.eph, ephe/se3)")
}

/// Radial velocity of a Cartesian position+speed vector.
fn radial(x: &[f64; 6]) -> f64 {
    let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
    (x[0] * x[3] + x[1] * x[4] + x[2] * x[5]) / r
}

#[test]
fn golden_fixstar_dist_speed() {
    let path = crate::golden_data_path("fixstar_dist_speed.json");
    let cases: Vec<Case> = serde_json::from_str(
        &std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display())),
    )
    .expect("parse fixstar_dist_speed.json");
    assert_eq!(cases.len(), 720, "case count");

    let sweph = eph(EphemerisSource::Swiss);
    let jpl = eph(EphemerisSource::Jpl);

    let mut failures = Vec::new();
    for (i, c) in cases.iter().enumerate() {
        let eph = match c.backend.as_str() {
            "sweph" => &sweph,
            "jpl" => &jpl,
            other => panic!("unexpected backend {other}"),
        };
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let label = format!(
            "case {i} {} {} jd={:.1} {}",
            c.backend, c.star, c.jd, c.flag_name
        );
        let result = match eph.fixstar2(&c.star, c.jd, flags) {
            Ok((_, r)) => r,
            Err(e) => {
                failures.push(format!("{label}: error: {e}"));
                continue;
            }
        };
        if result.flags_used.bits() != c.retflag {
            failures.push(format!(
                "{label}: flags_used {:#x}, C retflag {:#x}",
                result.flags_used.bits(),
                c.retflag
            ));
        }
        let got = result.data;
        let mut check = |what: &str, want: f64, got: f64, eps: f64| {
            let diff = (want - got).abs();
            if diff > eps {
                failures.push(format!(
                    "{label} {what}: expected {want:.15e}, got {got:.15e}, diff {diff:.3e} > eps {eps:.1e}"
                ));
            }
        };
        // Date frames carry the D3 obliquity-rate and D13 precession-speed changes
        // (swisseph-rs/229) in their angular speeds; J2000 frames do not.
        let angular_speeds_comparable =
            flags.contains(CalcFlags::J2000) && !flags.contains(CalcFlags::SIDEREAL);
        if flags.contains(CalcFlags::XYZ) {
            let dist = (c.output[0].powi(2) + c.output[1].powi(2) + c.output[2].powi(2)).sqrt();
            for k in 0..3 {
                check(&format!("[{k}]"), c.output[k], got[k], 1e-12 * dist);
                if angular_speeds_comparable {
                    check(
                        &format!("[{}]", k + 3),
                        c.output[k + 3],
                        got[k + 3],
                        1e-12 * dist,
                    );
                }
            }
            // The radial velocity is frame-independent (D3 is perpendicular to x).
            check("radial", radial(&c.output), radial(&got), 1e-12 * dist);
        } else {
            let ang = if flags.contains(CalcFlags::RADIANS) {
                1e-10
            } else {
                1e-8
            };
            let dist = c.output[2];
            check("[0]", c.output[0], got[0], ang);
            check("[1]", c.output[1], got[1], ang);
            check("[2]", c.output[2], got[2], 1e-12 * dist);
            if angular_speeds_comparable {
                check("[3]", c.output[3], got[3], ang);
                check("[4]", c.output[4], got[4], ang);
            }
            check("[5]", c.output[5], got[5], 1e-12 * dist);
        }
    }
    if !failures.is_empty() {
        for f in failures.iter().take(60) {
            eprintln!("{f}");
        }
        panic!("{} failures (showing first 60)", failures.len());
    }
}
