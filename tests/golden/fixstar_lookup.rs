//! swe_fixstar2 name resolution vs C (swisseph-rs/214): duplicated traditional names resolve to
//! the FIRST sefstars.txt record, '%' wildcards to the first match in sorted-skey order, plus a
//! few Bayer lookups. Positions are compared so a same-named but different record is caught.

use serde::Deserialize;
use swisseph::{CalcFlags, EphemerisConfig, EphemerisSource};

#[derive(Deserialize)]
struct LookupCase {
    kind: String,
    star: String,
    tjd: f64,
    iflag: u32,
    xx: [f64; 6],
    retflag: i32,
    star_out: String,
}

#[derive(Deserialize)]
struct GoldenData {
    cases: Vec<LookupCase>,
}

#[test]
fn golden_fixstar_name_lookup() {
    let path = super::golden_data_path("fixstar_lookup.json");
    let data: GoldenData = serde_json::from_str(
        &std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("Failed to read {}: {e}", path.display())),
    )
    .unwrap_or_else(|e| panic!("Failed to parse {}: {e}", path.display()));
    assert!(data.cases.len() >= 80, "unexpected case count");

    let eph = swisseph::Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ephe_path: Some(crate::ephe_dir()),
        ..Default::default()
    })
    .expect("ephemeris");

    let mut failures: Vec<String> = Vec::new();
    for c in &data.cases {
        let label = format!("{} '{}'", c.kind, c.star);
        let flags = CalcFlags::from_bits_truncate(c.iflag);
        match eph.fixstar2(&c.star, c.tjd, flags) {
            Err(e) => {
                if c.retflag >= 0 {
                    failures.push(format!("{label}: error {e}, C found '{}'", c.star_out));
                }
            }
            Ok((name, res)) => {
                if c.retflag < 0 {
                    failures.push(format!("{label}: found '{name}', C errors"));
                    continue;
                }
                if name != c.star_out {
                    failures.push(format!("{label}: got '{name}', C '{}'", c.star_out));
                }
                for k in 0..3 {
                    let d = (res.data[k] - c.xx[k]).abs();
                    let tol = if k == 2 { 1e-6 * c.xx[k].abs() } else { 1e-8 };
                    if d > tol {
                        failures.push(format!("{label}: xx[{k}] diff {d:.3e}"));
                    }
                }
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} fixstar lookup failures:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
