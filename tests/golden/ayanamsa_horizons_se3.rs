//! Ayanamsa and Gauquelin sector with the JPL Horizons flags (SE3 3.02.00 §28.3 l,
//! swisseph-rs/277). Golden data: `tests/c-gen/gen_ayanamsa_horizons_se3.c` (se3 oracle).
//!
//! C masks the flags of the ayanamsa core to the ephemeris bits, so JPLHOR/JPLHOR_APPROX reach
//! only the nutation, and C 3.02's nutation without EOP tables turns JPLHOR into nothing
//! (Swiss) or JPLHOR_APPROX (JPL).

use std::collections::HashMap;

use serde::Deserialize;
use swisseph::{Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource};

#[derive(Deserialize)]
struct AyaCase {
    backend: String,
    sid_mode: i32,
    sid_name: String,
    flags: u32,
    flag_name: String,
    jd: f64,
    aya: f64,
    aya_ut: f64,
}

#[derive(Deserialize)]
struct GauqCase {
    backend: String,
    body: i32,
    flags: u32,
    flag_name: String,
    jd_ut: f64,
    geopos: [f64; 3],
    sector: f64,
}

#[derive(Deserialize)]
struct Data {
    ayanamsa: Vec<AyaCase>,
    gauquelin: Vec<GauqCase>,
}

fn load() -> Data {
    let path = crate::golden_data_path("ayanamsa_horizons_se3.json");
    serde_json::from_str(
        &std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display())),
    )
    .expect("parse ayanamsa_horizons_se3.json")
}

/// One `Ephemeris` per (backend, sid_mode), SE3 config on `ephe_se3_install_dir`. "NONE" (no
/// ephemeris bit in the flags) is C's default, the Swiss ephemeris.
struct Ephemerides(HashMap<(String, i32), Ephemeris>);

impl Ephemerides {
    fn get(&mut self, backend: &str, sid_mode: i32) -> &Ephemeris {
        self.0
            .entry((backend.to_string(), sid_mode))
            .or_insert_with(|| {
                let source = match backend {
                    "SWIEPH" | "NONE" => EphemerisSource::Swiss,
                    "JPLEPH" => EphemerisSource::Jpl,
                    other => panic!("unexpected backend {other}"),
                };
                let mut config = EphemerisConfig {
                    ephemeris_source: source,
                    jpl_filename: (source == EphemerisSource::Jpl).then(|| "de441.eph".into()),
                    ..crate::se3_config()
                };
                config.set_sidereal_mode(sid_mode, 0.0, 0.0);
                Ephemeris::new(config).expect("ephemeris (ephe/se3, de441.eph)")
            })
    }
}

fn check(
    label: &str,
    expected: f64,
    got: Result<f64, swisseph::Error>,
    eps: f64,
) -> Option<String> {
    match got {
        Ok(v) if (v - expected).abs() <= eps => None,
        Ok(v) => Some(format!(
            "{label}: expected {expected:.15e}, got {v:.15e}, diff {:.3e} > {eps:.0e}",
            (v - expected).abs()
        )),
        Err(e) => Some(format!("{label}: error: {e}")),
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

/// `swe_get_ayanamsa_ex[_ut]` x {SWIEPH, JPLEPH, none} x {plain, JPLHOR, JPLHOR_APPROX, both}
/// x {-, NONUT}, at the standard ayanamsa tolerance (tests/golden/ayanamsa.rs).
#[test]
fn golden_ayanamsa_horizons_se3() {
    let data = load();
    assert_eq!(data.ayanamsa.len(), 3 * 3 * 4 * 2 * 3);
    let mut ephs = Ephemerides(HashMap::new());
    let mut failures = Vec::new();
    for (i, c) in data.ayanamsa.iter().enumerate() {
        let eph = ephs.get(&c.backend, c.sid_mode);
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let label = format!(
            "case {i} {} {} {} jd={:.1}",
            c.backend, c.sid_name, c.flag_name, c.jd
        );
        failures.extend(check(&label, c.aya, eph.get_ayanamsa_ex(c.jd, flags), 1e-8));
        failures.extend(check(
            &format!("{label} ut"),
            c.aya_ut,
            eph.get_ayanamsa_ut(c.jd, flags),
            1e-8,
        ));
    }
    report(&failures);
}

/// `swe_gauquelin_sector` imeth 0 with JPLHOR / JPLHOR_APPROX: the raw flags reach the
/// nutation that builds the ARMC.
#[test]
fn golden_gauquelin_horizons_se3() {
    let data = load();
    assert_eq!(data.gauquelin.len(), 2 * 3 * 2 * 3);
    let mut ephs = Ephemerides(HashMap::new());
    let mut failures = Vec::new();
    for (i, c) in data.gauquelin.iter().enumerate() {
        let eph = ephs.get(&c.backend, 0);
        let body = Body::try_from(c.body).expect("C body id");
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let label = format!(
            "case {i} {} {body:?} {} jd={:.1}",
            c.backend, c.flag_name, c.jd_ut
        );
        let got = eph.gauquelin_sector(c.jd_ut, body, None, flags, 0, c.geopos, 0.0, 0.0);
        failures.extend(check(&label, c.sector, got, 1e-8));
    }
    report(&failures);
}
