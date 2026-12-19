//! The built-in fixed stars (`embedded-stars`, swisseph-rs/271) vs C SE3 3.02.00 without a star
//! file: every sequential number, name and designation, plus wildcards and failures.

use serde::Deserialize;
use swisseph::{CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource};

#[derive(Deserialize)]
struct Case {
    star: String,
    retflag: i32,
    star_out: String,
    xx: [f64; 6],
    mag_ret: i32,
    mag: f64,
}

#[derive(Deserialize)]
struct GoldenData {
    numbers: Vec<Case>,
    keys: Vec<Case>,
}

#[test]
fn golden_fixstar_builtin() {
    // Planet files only, so that the Earth does not need `embedded-ephe`.
    let dir = crate::ephe_se3_dir();
    assert!(!dir.join("sefstars.txt").exists());
    let eph = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ephe_path: Some(dir),
        ..EphemerisConfig::default()
    })
    .expect("ephemeris");

    let data: GoldenData = crate::load_json("fixstar_builtin.json");
    assert!(data.numbers.len() > 1000 && data.keys.len() > 2000);
    let flags = CalcFlags::SWIEPH | CalcFlags::SPEED;
    let mut failures = Vec::new();
    for c in data.numbers.iter().chain(&data.keys) {
        let star = &c.star;
        match (eph.fixstar2(star, 2_451_545.0, flags), c.retflag < 0) {
            (Err(_), true) => {}
            (Err(e), false) => failures.push(format!("'{star}': error {e}")),
            (Ok((name, _)), true) => failures.push(format!("'{star}': found '{name}', C errors")),
            (Ok((name, r)), false) => {
                if name != c.star_out {
                    failures.push(format!("'{star}': got '{name}', C '{}'", c.star_out));
                }
                for (k, (got, want)) in r.data.iter().zip(&c.xx).enumerate() {
                    let diff = (got - want).abs();
                    let eps = match k {
                        0 | 1 => 1e-9,
                        2 => 1e-12 * want.abs(),
                        _ => 1e-10,
                    };
                    if diff > eps {
                        failures.push(format!("'{star}' [{k}]: diff {diff:.3e}"));
                    }
                }
            }
        }
        match (eph.fixstar2_mag(star), c.mag_ret < 0) {
            (Err(_), true) => {}
            (Ok((_, mag)), false) if mag == c.mag => {}
            (got, _) => failures.push(format!("'{star}' mag: {got:?}, C {} {}", c.mag_ret, c.mag)),
        }
    }
    assert!(
        failures.is_empty(),
        "{} failures\n{}",
        failures.len(),
        failures.join("\n")
    );
}
