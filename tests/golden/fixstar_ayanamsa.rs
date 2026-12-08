use serde::Deserialize;
use swisseph::types::Body;
use swisseph::{CalcFlags, EphemerisConfig, EphemerisSource};

#[derive(Deserialize)]
struct AyaCase {
    iflag: u32,
    idx: i32,
    tjd: f64,
    daya: f64,
    retflag: u32,
}

#[derive(Deserialize)]
struct CalcCase {
    iflag: u32,
    idx: i32,
    tjd: f64,
    lon: f64,
    lon_speed: f64,
}

#[derive(Deserialize)]
struct GoldenData {
    ayanamsa: Vec<AyaCase>,
    calc: Vec<CalcCase>,
}

/// Split generator: Moshier rows from se2 (`fixstar_ayanamsa.json`), Swiss rows from the
/// `golden-oracle-files` oracle (`fixstar_ayanamsa_files.json`). The Swiss galactic-centre
/// modes cover SE3's ICRS ",SgrA*" built-in (D49, swisseph-rs/237).
fn load() -> GoldenData {
    crate::load_split_sections!("fixstar_ayanamsa", GoldenData; ayanamsa, calc)
}

/// The case's backend flag (`MOSEPH` or `SWIEPH`) and an ephemeris for it in sidereal mode
/// `idx`.
fn make_eph(iflag: u32, idx: i32) -> (CalcFlags, swisseph::Ephemeris) {
    let backend = CalcFlags::from_bits_truncate(iflag);
    let mut cfg = if backend.contains(CalcFlags::MOSEPH) {
        EphemerisConfig {
            ephemeris_source: EphemerisSource::Moshier,
            ephe_path: Some(crate::ephe_dir()),
            ..crate::se2_config()
        }
    } else {
        assert_eq!(
            backend,
            CalcFlags::SWIEPH,
            "unexpected backend flag {iflag:#x}"
        );
        EphemerisConfig {
            ephemeris_source: EphemerisSource::Swiss,
            ..crate::files_config("fixstar_ayanamsa")
        }
    };
    cfg.set_sidereal_mode(idx, 0.0, 0.0);
    (backend, swisseph::Ephemeris::new(cfg).unwrap())
}

#[test]
fn golden_fixstar_ayanamsa() {
    let data = load();

    assert_eq!(data.ayanamsa.len(), 2 * 12 * 4, "unexpected case count");
    assert_eq!(data.calc.len(), 2 * 12 * 4, "unexpected calc case count");

    let mut failures: Vec<String> = Vec::new();

    for (i, c) in data.ayanamsa.iter().enumerate() {
        let (backend, eph) = make_eph(c.iflag, c.idx);
        let label = format!("case {i} {backend:?} idx={} tjd={:.1}", c.idx, c.tjd);

        match eph.get_ayanamsa_ex(c.tjd, backend) {
            Ok(daya) => {
                let diff = (daya - c.daya).abs();
                if diff > 1e-8 {
                    failures.push(format!(
                        "{label}: expected {:.17e}, got {:.17e}, diff {diff:.3e}",
                        c.daya, daya
                    ));
                }
                let _ = c.retflag; // retflag for ayanamsa is epheflag; not exposed by our API
            }
            Err(e) => {
                failures.push(format!("{label}: error {e}"));
            }
        }
    }

    if !failures.is_empty() {
        for f in &failures {
            eprintln!("{f}");
        }
        panic!("{} fixstar_ayanamsa failures", failures.len());
    }
}

#[test]
fn golden_fixstar_ayanamsa_nonut() {
    // Spot-check with NONUT — ensures the nutation branch is also tested.
    let data = load();
    let mut failures: Vec<String> = Vec::new();

    for c in data.ayanamsa.iter().filter(|c| c.tjd == 2451545.0) {
        let (backend, eph) = make_eph(c.iflag, c.idx);
        // We don't have a separate no-nut golden value; just confirm it doesn't error.
        let label = format!("NONUT {backend:?} idx={}", c.idx);
        if let Err(e) = eph.get_ayanamsa_ex(c.tjd, backend | CalcFlags::NONUT) {
            failures.push(format!("{label}: {e}"));
        }
    }

    if !failures.is_empty() {
        for f in &failures {
            eprintln!("{f}");
        }
        panic!("{} fixstar_ayanamsa NONUT failures", failures.len());
    }
}

#[test]
fn golden_fixstar_ayanamsa_calc_sidereal() {
    let data = load();
    let mut failures: Vec<String> = Vec::new();

    for (i, c) in data.calc.iter().enumerate() {
        let (backend, eph) = make_eph(c.iflag, c.idx);
        let label = format!("calc case {i} {backend:?} idx={} tjd={:.1}", c.idx, c.tjd);

        match eph.calc(
            c.tjd,
            Body::Sun,
            backend | CalcFlags::SIDEREAL | CalcFlags::SPEED,
        ) {
            Ok(result) => {
                let lon = result.data[0];
                let diff = (lon - c.lon).abs();
                if diff > 1e-8 {
                    failures.push(format!(
                        "{label}: lon expected {:.17e}, got {:.17e}, diff {diff:.3e}",
                        c.lon, lon
                    ));
                }
                // Longitude speed exercises the fixed-star ayanamsa speed path
                // (daya speed feeding apply_sidereal). Finite-difference vs C, so
                // a looser tolerance than position, matching the fixstar speed tol.
                let lon_sp = result.data[3];
                let sp_diff = (lon_sp - c.lon_speed).abs();
                if sp_diff > 1e-6 {
                    failures.push(format!(
                        "{label}: lon_speed expected {:.17e}, got {:.17e}, diff {sp_diff:.3e}",
                        c.lon_speed, lon_sp
                    ));
                }
            }
            Err(e) => {
                failures.push(format!("{label}: error {e}"));
            }
        }
    }

    if !failures.is_empty() {
        for f in &failures {
            eprintln!("{f}");
        }
        panic!("{} fixstar_ayanamsa calc failures", failures.len());
    }
}
