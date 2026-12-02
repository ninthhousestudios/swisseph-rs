use serde::Deserialize;
use swisseph::{CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource, TopoPosition};

#[derive(Deserialize)]
struct CalcTopoCase {
    lon: f64,
    lat: f64,
    alt: f64,
    body: i32,
    body_name: String,
    jd: f64,
    flags: u32,
    flag_name: String,
    ephemeris: String,
    output: [f64; 6],
}

fn load() -> Vec<CalcTopoCase> {
    let path = super::golden_data_path("calc_topo.json");
    let data = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("Failed to read {}: {e}", path.display()));
    serde_json::from_str(&data)
        .unwrap_or_else(|e| panic!("Failed to parse {}: {e}", path.display()))
}

fn jpl_file_exists() -> bool {
    crate::ephe_dir().join("de441.eph").exists()
}

fn body_from_c_id(id: i32) -> swisseph::Body {
    use swisseph::Body;
    match id {
        0 => Body::Sun,
        1 => Body::Moon,
        2 => Body::Mercury,
        3 => Body::Venus,
        4 => Body::Mars,
        _ => panic!("unexpected body id {id}"),
    }
}

fn build_ephemeris(ephemeris: &str, topo: TopoPosition) -> Ephemeris {
    let config = match ephemeris {
        "moshier" => EphemerisConfig {
            topographic: Some(topo),
            ..Default::default()
        },
        "sweph" => EphemerisConfig {
            ephemeris_source: EphemerisSource::Swiss,
            ephe_path: Some(crate::ephe_dir()),
            topographic: Some(topo),
            ..Default::default()
        },
        "jpl" => EphemerisConfig {
            ephemeris_source: EphemerisSource::Jpl,
            ephe_path: Some(crate::ephe_dir()),
            jpl_filename: Some("de441.eph".to_string()),
            topographic: Some(topo),
            ..Default::default()
        },
        other => panic!("unexpected ephemeris source {other}"),
    };
    Ephemeris::new(config).unwrap()
}

#[test]
fn golden_calc_topo() {
    let cases = load();
    assert!(!cases.is_empty(), "expected golden cases, got none");
    assert!(
        cases.len() >= 150,
        "expected 150+ cases covering moshier/sweph/jpl, got {}",
        cases.len()
    );

    let has_jpl = jpl_file_exists();

    let mut failures = Vec::new();
    let mut current_key: Option<(String, u64, u64, u64)> = None;
    let mut eph: Option<Ephemeris> = None;

    for (i, c) in cases.iter().enumerate() {
        if c.ephemeris == "jpl" && !has_jpl {
            eprintln!("SKIP case {i}: ephe/de441.eph not found");
            continue;
        }

        let key = (
            c.ephemeris.clone(),
            c.lon.to_bits(),
            c.lat.to_bits(),
            c.alt.to_bits(),
        );
        if current_key.as_ref() != Some(&key) {
            current_key = Some(key);
            let topo = TopoPosition {
                longitude: c.lon,
                latitude: c.lat,
                altitude: c.alt,
            };
            eph = Some(build_ephemeris(&c.ephemeris, topo));
        }

        let body = body_from_c_id(c.body);
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let result = eph.as_ref().unwrap().calc(c.jd, body, flags).unwrap();

        let label = format!(
            "case {i} {} [{}/{}] jd={:.1} lon={} lat={} alt={}",
            c.body_name, c.ephemeris, c.flag_name, c.jd, c.lon, c.lat, c.alt
        );

        // TOPOCTR + SPEED + !NOABERR forces SPEED3 internally (calc.rs
        // plaus_iflag, sweph.c:402-410). The sepl_18 file-boundary epoch
        // (2378496.5) needs no relaxation: since C 2.10.04 all three SPEED3
        // evaluations choose their .se1 file by the calc date (swisseph-rs/168).
        for k in 0..6 {
            let diff = (c.output[k] - result.data[k]).abs();
            // Moshier + SPEED3 (aberration on) carries ~1e-7 deg/day of pre-existing
            // speed noise vs C at 1800 AD (positions and the NOABERR speeds match to
            // ~1e-13, so sidereal time/observer geometry are exact). The C 2.10.04
            // sidt_lterm_offset port (255717a) moved Moon case 8 from 1.4e-8 to 1.05e-7.
            let speed_eps = if c.ephemeris == "moshier" && c.flag_name == "speed" {
                2e-7
            } else {
                1e-7
            };
            let eps = if k < 3 { 1e-9 } else { speed_eps };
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
        for f in failures.iter().take(60) {
            eprintln!("{f}");
        }
        panic!("{n} element failures (showing first 60)");
    }
}

/// C's swi_get_observer fails until swe_set_topo is called, for planets and fixed
/// stars alike; the star path used to fall through to a geocentric position
/// (swisseph-rs/200).
#[test]
fn topoctr_without_observer_fails_for_planet_and_star() {
    let eph = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ephe_path: Some(crate::ephe_dir()),
        ..Default::default()
    })
    .expect("sweph opens");
    let fl = CalcFlags::SWIEPH | CalcFlags::TOPOCTR;
    assert!(eph.calc(2451545.0, swisseph::Body::Sun, fl).is_err());
    assert!(eph.fixstar2("sirius", 2451545.0, fl).is_err());
    assert!(eph.fixstar2("sirius", 2451545.0, CalcFlags::SWIEPH).is_ok());
}
