use serde::Deserialize;
use std::collections::HashMap;
use swisseph::{Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource, TopoPosition};

#[derive(Deserialize)]
struct IntpCase {
    body: i32,
    body_name: String,
    jd: f64,
    flags: u32,
    flag_name: String,
    eph_name: String,
    /// C `sid_mode` passed to `swe_set_sid_mode` (0 = tropical).
    sid_mode: i32,
    retflag: i32,
    /// C's error text when `retflag < 0`, else empty.
    serr: String,
    output: [f64; 6],
}

fn load() -> Vec<IntpCase> {
    let path = super::golden_data_path("intp_apsides.json");
    let data = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("Failed to read {}: {e}", path.display()));
    serde_json::from_str(&data)
        .unwrap_or_else(|e| panic!("Failed to parse {}: {e}", path.display()))
}

fn body_from_c_id(id: i32) -> Body {
    match id {
        21 => Body::IntpApogee,
        22 => Body::IntpPerigee,
        _ => panic!("unexpected body id {id}"),
    }
}

/// Observer matching gen_intp_apsides.c's `swe_set_topo(10, 50, 100)`.
const TOPO: TopoPosition = TopoPosition {
    longitude: 10.0,
    latitude: 50.0,
    altitude: 100.0,
};

fn make_eph(eph_name: &str, sid_mode: i32) -> Ephemeris {
    let mut cfg = match eph_name {
        "MOSEPH" => EphemerisConfig::default(),
        "SWIEPH" => EphemerisConfig {
            ephemeris_source: EphemerisSource::Swiss,
            ephe_path: Some(crate::ephe_dir()),
            ..EphemerisConfig::default()
        },
        "JPLEPH" => EphemerisConfig {
            ephemeris_source: EphemerisSource::Jpl,
            ephe_path: Some(crate::ephe_dir()),
            jpl_filename: Some("de441.eph".to_string()),
            ..EphemerisConfig::default()
        },
        other => panic!("unexpected backend {other}"),
    };
    cfg.topographic = Some(TOPO);
    if sid_mode != 0 {
        cfg.set_sidereal_mode(sid_mode, 0.0, 0.0);
    }
    Ephemeris::new(cfg).expect("Ephemeris::new")
}

/// `SE_INTP_APOG` / `SE_INTP_PERG` through `Ephemeris::calc` (C `intp_apsides` +
/// `swi_intp_apsides`, swisseph-rs/195): 852 cases over 2 bodies × {MOSEPH,
/// SWIEPH, JPLEPH} — 11 tropical flag combos × 9 epochs (incl. the MOSHLUEPH
/// range edges), 4 sidereal combos × 9 epochs, HELCTR/BARYCTR, and out-of-range
/// errors with C's exact text.
///
/// Pure Moshier lunar math on every backend, no global cache in play: positions
/// and speeds 1e-12 (bit-near). The returned flags echo the requested backend bit.
#[test]
fn golden_intp_apsides() {
    let cases = load();
    assert!(
        cases.len() >= 852,
        "expected 852+ cases, got {}",
        cases.len()
    );
    if !crate::ephe_dir().join("de441.eph").exists() {
        panic!("de441.eph missing from ephe/");
    }

    let mut ephemerides: HashMap<(String, i32), Ephemeris> = HashMap::new();
    let mut failures = Vec::new();
    for (i, c) in cases.iter().enumerate() {
        let body = body_from_c_id(c.body);
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let eph = ephemerides
            .entry((c.eph_name.clone(), c.sid_mode))
            .or_insert_with(|| make_eph(&c.eph_name, c.sid_mode));
        let label = format!(
            "case {i} {} jd={} {} {} sid={}",
            c.body_name, c.jd, c.eph_name, c.flag_name, c.sid_mode
        );

        let result = eph.calc(c.jd, body, flags);
        if c.retflag < 0 {
            match result {
                Err(e) if e.to_string() == c.serr => {}
                Err(e) => failures.push(format!("{label}: error {e:?}, expected {:?}", c.serr)),
                Ok(r) => failures.push(format!("{label}: Ok({:?}), expected error", r.data)),
            }
            continue;
        }
        let result = match result {
            Ok(r) => r,
            Err(e) => {
                failures.push(format!("{label}: error: {e}"));
                continue;
            }
        };
        if result.flags_used.bits() as i32 != c.retflag {
            failures.push(format!(
                "{label}: retflag mismatch (expected {:#x}, got {:#x})",
                c.retflag,
                result.flags_used.bits()
            ));
        }
        for k in 0..6 {
            let eps = 1e-12;
            let diff = (c.output[k] - result.data[k]).abs();
            if diff > eps {
                failures.push(format!(
                    "{label} [{k}]: expected {:.15e}, got {:.15e}, diff {diff:.3e} > eps {eps:.1e}",
                    c.output[k], result.data[k]
                ));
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
