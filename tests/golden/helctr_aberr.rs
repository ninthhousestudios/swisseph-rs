//! SE3 heliocentric aberration (SE3 §29.3 f, swisseph-rs/223): `SEFLG_HELCTR` positions
//! include the aberration from the Sun's barycentric motion, and `flags_used` matches SE3's
//! returned flags. Golden data: `tests/c-gen/gen_helctr_aberr.c` (se3 oracle), Moon included
//! since swisseph-rs/230. Ecliptic-of-date speeds are kept out (see the generator header).

use serde::Deserialize;
use swisseph::{Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource};

#[derive(Deserialize)]
struct Case {
    kind: String,
    backend: String,
    body: i32,
    center: i32,
    jd: f64,
    flags: u32,
    flag_name: String,
    retflag: u32,
    output: [f64; 6],
}

fn eph(source: EphemerisSource) -> Ephemeris {
    Ephemeris::new(EphemerisConfig {
        ephemeris_source: source,
        ephe_path: Some(crate::ephe_se3_install_dir()),
        jpl_filename: (source == EphemerisSource::Jpl).then(|| "de441.eph".to_string()),
        asteroid_numbers: vec![433],
        planet_moon_numbers: vec![9501, 9599],
        ..EphemerisConfig::default()
    })
    .expect("ephemeris for helctr_aberr (ephe/de441.eph, ephe/se3, ephe/sat)")
}

#[test]
fn golden_helctr_aberr() {
    let path = crate::golden_data_path("helctr_aberr.json");
    let cases: Vec<Case> = serde_json::from_str(
        &std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display())),
    )
    .expect("parse helctr_aberr.json");
    assert!(
        cases.len() >= 1000,
        "expected 1000+ cases, got {}",
        cases.len()
    );

    let sweph = eph(EphemerisSource::Swiss);
    let jpl = eph(EphemerisSource::Jpl);

    let mut failures = Vec::new();
    for (i, c) in cases.iter().enumerate() {
        let eph = match c.backend.as_str() {
            "sweph" => &sweph,
            "jpl" => &jpl,
            other => panic!("unexpected backend {other}"),
        };
        let body = Body::try_from(c.body).expect("C body id");
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let label = format!(
            "case {i} {} {} body={} center={} jd={:.1} {}",
            c.kind, c.backend, c.body, c.center, c.jd, c.flag_name
        );
        let result = match c.kind.as_str() {
            "calc" => eph.calc(c.jd, body, flags),
            "pctr" => eph.calc_pctr(
                c.jd,
                body,
                Body::try_from(c.center).expect("C center id"),
                flags,
            ),
            other => panic!("unexpected kind {other}"),
        };
        let result = match result {
            Ok(r) => r,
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
        for k in 0..6 {
            let diff = (c.output[k] - result.data[k]).abs();
            // Speeds match C exactly (swisseph-rs/290 measured 0).
            let eps = if k >= 3 { 1e-10 } else { 1e-9 };
            if diff > eps {
                failures.push(format!(
                    "{label} [{k}]: expected {:.15e}, got {:.15e}, diff {diff:.3e} > eps {eps:.1e}",
                    c.output[k], result.data[k]
                ));
            }
        }
    }
    if !failures.is_empty() {
        for f in failures.iter().take(60) {
            eprintln!("{f}");
        }
        panic!("{} failures (showing first 60)", failures.len());
    }
}
