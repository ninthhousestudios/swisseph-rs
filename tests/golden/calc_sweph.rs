use serde::Deserialize;
use swisseph::{CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource};

#[derive(Deserialize)]
struct CalcCase {
    body: i32,
    body_name: String,
    jd: f64,
    flags: u32,
    flag_name: String,
    output: [f64; 6],
}

fn load() -> Vec<CalcCase> {
    let path = super::golden_data_path("calc_sweph.json");
    let data = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("Failed to read {}: {e}", path.display()));
    serde_json::from_str(&data)
        .unwrap_or_else(|e| panic!("Failed to parse {}: {e}", path.display()))
}

fn body_from_c_id(id: i32) -> swisseph::Body {
    use swisseph::Body;
    match id {
        0 => Body::Sun,
        1 => Body::Moon,
        2 => Body::Mercury,
        3 => Body::Venus,
        4 => Body::Mars,
        5 => Body::Jupiter,
        6 => Body::Saturn,
        7 => Body::Uranus,
        8 => Body::Neptune,
        9 => Body::Pluto,
        _ => panic!("unexpected body id {id}"),
    }
}

#[test]
fn golden_calc_sweph() {
    let eph = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ephe_path: Some(crate::ephe_dir()),
        ..EphemerisConfig::default()
    })
    .unwrap();
    let cases = load();
    assert!(
        cases.len() >= 900,
        "expected 900+ cases, got {}",
        cases.len()
    );

    let mut failures = Vec::new();
    for (i, c) in cases.iter().enumerate() {
        let body = body_from_c_id(c.body);
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let result = match eph.calc(c.jd, body, flags) {
            Ok(r) => r,
            Err(e) => {
                failures.push(format!(
                    "case {i} {} jd={:.1} {}: error: {e}",
                    c.body_name, c.jd, c.flag_name
                ));
                continue;
            }
        };

        let label = format!("case {i} {} jd={:.1} {}", c.body_name, c.jd, c.flag_name);

        for k in 0..6 {
            let diff = (c.output[k] - result.data[k]).abs();
            // Speed components (k>=3): the stateless deflection geometry uses sun@t
            // instead of C's globally-cached sun@(t-dt). The difference is <0.06 mas
            // in speed — well below any practical significance. See swisseph-rs/41.
            // SPEED3 at the sepl_18 file boundary (2378496.5) needs no relaxation:
            // since C 2.10.04 every evaluation of one swe_calc picks its file by the
            // calc date (swisseph-rs/168), which the stateless port reproduces.
            let eps = if k >= 3 { 1e-7 } else { 1e-10 };
            if diff > eps {
                failures.push(format!(
                    "{label} [{k}]: expected {:.15e}, got {:.15e}, diff {diff:.3e}",
                    c.output[k], result.data[k]
                ));
            }
        }
    }

    if !failures.is_empty() {
        let n = failures.len();
        for f in failures.iter().take(3000) {
            eprintln!("{f}");
        }
        panic!("{n} element failures (showing first 200)");
    }
}
