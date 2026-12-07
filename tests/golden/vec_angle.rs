//! SE3 `swi_vec_angle` (SE3 §29.3 h, m, swisseph-rs/225, D31/D45): small angles between two
//! directions via `atan2(|x × y|, x · y)` instead of `acos` of the dot product. Golden data:
//! `tests/c-gen/gen_vec_angle.c` (se3 oracle): ECL_T0/SSY_PLANE sidereal houses near the
//! Lahiri t0 and `pheno` attr[0..3]. Eclipses, the Moon and other pending deltas are left out
//! (see the generator header).

use serde::Deserialize;
use swisseph::{CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource, Se2Semantics};

#[derive(Deserialize)]
struct HouseCase {
    tjd_ut: f64,
    geolat: f64,
    geolon: f64,
    hsys: String,
    sid_mode: i32,
    cusps: [f64; 12],
    cusp_speed: [f64; 12],
    ascmc: [f64; 8],
    ascmc_speed: [f64; 8],
}

#[derive(Deserialize)]
struct PhenoCase {
    ipl: i32,
    tjd_et: f64,
    iflag: u32,
    retflag: u32,
    attr: [f64; 4],
}

#[derive(Deserialize)]
struct Data {
    houses: Vec<HouseCase>,
    pheno: Vec<PhenoCase>,
}

fn load() -> Data {
    let path = crate::golden_data_path("vec_angle.json");
    serde_json::from_str(
        &std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display())),
    )
    .expect("parse vec_angle.json")
}

fn config(acos_angles: bool) -> EphemerisConfig {
    EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ephe_path: Some(crate::ephe_se3_install_dir()),
        se2_semantics: Se2Semantics {
            acos_angles,
            ..Se2Semantics::default()
        },
        ..EphemerisConfig::default()
    }
}

/// Failures of every house case against the se3 data, `|diff| <= tol` on positions and
/// `tol_speed` on speeds.
fn house_failures(data: &Data, acos_angles: bool, tol: f64, tol_speed: f64) -> Vec<String> {
    let mut failures = Vec::new();
    for (i, c) in data.houses.iter().enumerate() {
        let mut cfg = config(acos_angles);
        cfg.set_sidereal_mode(c.sid_mode, 0.0, 0.0);
        let eph = Ephemeris::new(cfg).expect("ephemeris for vec_angle houses (ephe/se3)");
        let label = format!(
            "houses case {i} ({} tjd_ut={} geolat={} sid_mode={})",
            c.hsys, c.tjd_ut, c.geolat, c.sid_mode
        );
        let r = match eph.houses_ex2(
            c.tjd_ut,
            CalcFlags::SIDEREAL,
            c.geolat,
            c.geolon,
            super::houses::parse_hsys(&c.hsys),
        ) {
            Ok(r) => r,
            Err(e) => {
                failures.push(format!("{label}: error: {e}"));
                continue;
            }
        };
        let mut check = |what: String, want: f64, got: f64, eps: f64| {
            let diff = (want - got).abs();
            if diff > eps {
                failures.push(format!(
                    "{label} {what}: expected {want:.17e}, got {got:.17e}, diff {diff:.3e} > {eps:.1e}"
                ));
            }
        };
        for h in 1..=12 {
            check(format!("cusp[{h}]"), c.cusps[h - 1], r.cusps[h], tol);
            check(
                format!("cusp_speed[{h}]"),
                c.cusp_speed[h - 1],
                r.cusp_speeds[h],
                tol_speed,
            );
        }
        let (a, asp) = (r.ascmc.as_array(), r.ascmc_speeds.as_array());
        for j in 0..8 {
            check(format!("ascmc[{j}]"), c.ascmc[j], a[j], tol);
            check(
                format!("ascmc_speed[{j}]"),
                c.ascmc_speed[j],
                asp[j],
                tol_speed,
            );
        }
    }
    failures
}

fn report(failures: &[String]) {
    if !failures.is_empty() {
        for f in failures.iter().take(40) {
            eprintln!("{f}");
        }
        panic!("{} failures (showing first 40)", failures.len());
    }
}

const HOUSE_TOL: f64 = 0.0;
const HOUSE_SPEED_TOL: f64 = 0.0;

#[test]
fn houses_ecl_t0_ssy_plane() {
    let data = load();
    assert_eq!(data.houses.len(), 768, "case count");
    report(&house_failures(&data, false, HOUSE_TOL, HOUSE_SPEED_TOL));
}

/// The suite is sensitive to the change: SE 2.10.04's acos misses the se3 data.
#[test]
fn houses_acos_misses_se3() {
    let data = load();
    let n = house_failures(&data, true, HOUSE_TOL, f64::INFINITY).len();
    assert!(
        n > 0,
        "acos angles match the se3 data: the suite does not test D45"
    );
}

#[test]
fn pheno_attr_0_to_3() {
    let data = load();
    assert_eq!(data.pheno.len(), 156, "case count");
    let eph = Ephemeris::new(config(false)).expect("ephemeris for vec_angle pheno (ephe/se3)");
    let labels = ["phase_angle", "phase", "elongation", "apparent_diameter"];
    let mut failures = Vec::new();
    for (i, c) in data.pheno.iter().enumerate() {
        let flags = CalcFlags::from_bits_truncate(c.iflag);
        let label = format!(
            "pheno case {i} ipl={} tjd={} iflag={:#x}",
            c.ipl, c.tjd_et, c.iflag
        );
        let (r, retflag) = match eph.pheno(c.tjd_et, super::calc::body_from_c_id(c.ipl), flags) {
            Ok(r) => r,
            Err(e) => {
                failures.push(format!("{label}: error: {e}"));
                continue;
            }
        };
        if retflag.bits() != c.retflag {
            failures.push(format!(
                "{label}: retflag {:#x}, C {:#x}",
                retflag.bits(),
                c.retflag
            ));
        }
        let got = [r.phase_angle, r.phase, r.elongation, r.apparent_diameter];
        for k in 0..4 {
            let diff = (c.attr[k] - got[k]).abs();
            if diff > 1e-9 {
                failures.push(format!(
                    "{label} [{}]: expected {:.17e}, got {:.17e}, diff {diff:.3e}",
                    labels[k], c.attr[k], got[k]
                ));
            }
        }
    }
    report(&failures);
}
