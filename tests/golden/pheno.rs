use serde::Deserialize;
use swisseph::{Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource};

#[derive(Deserialize)]
struct PhenoCase {
    tjd_et: f64,
    ipl: i32,
    body_name: String,
    iflag: u32,
    flag_name: String,
    retflag: i32,
    attr: [f64; 6],
}

/// Split generator (swisseph-rs/240): Moshier rows from se2, Swiss/JPL rows from the
/// `golden-oracle-files` oracle.
fn load() -> Vec<PhenoCase> {
    crate::load_split("pheno")
}

fn body_from_c_id(id: i32) -> Body {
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
        15 => Body::Chiron,
        16 => Body::Pholus,
        17 => Body::Ceres,
        18 => Body::Pallas,
        19 => Body::Juno,
        20 => Body::Vesta,
        id if id >= 10000 => Body::asteroid(id - 10000).unwrap(),
        _ => panic!("unexpected body id {id}"),
    }
}

/// `swe_pheno` (`Ephemeris::pheno`): phase angle, illuminated fraction, elongation, apparent
/// diameter, apparent magnitude, and Moon horizontal parallax. 159 cases total:
/// - Sun..Pluto (10) × 4 epochs × {MOSEPH, MOSEPH|TRUEPOS, SWIEPH} = 120 (branches 5a-5j)
/// - Chiron/Pholus/Ceres/Pallas/Juno/Vesta × 4 epochs × SWIEPH = 24 (§5k via MAG_ELEM)
/// - Eros(433)/Nessus(7066)/Eris(136199) × 4 epochs × SWIEPH = 12 (§5k via SE1 H/G metadata)
/// - Saturn × 3 epochs between ring-plane crossings × SWIEPH = 3 (D41 ring tilt 0)
#[test]
fn golden_pheno() {
    let moshier = Ephemeris::new(crate::se2_config()).unwrap();
    let sweph = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        asteroid_numbers: vec![433, 7066, 136199],
        ..crate::files_config("pheno")
    })
    .unwrap();

    let cases = load();
    assert!(
        cases.len() >= 156,
        "expected 156+ cases, got {}",
        cases.len()
    );

    let attr_labels = [
        "phase_angle",
        "phase",
        "elongation",
        "apparent_diameter",
        "apparent_magnitude",
        "horizontal_parallax",
    ];

    let mut failures = Vec::new();
    for (i, c) in cases.iter().enumerate() {
        let body = body_from_c_id(c.ipl);
        let flags = CalcFlags::from_bits_truncate(c.iflag);
        let eph = if flags.contains(CalcFlags::SWIEPH) {
            &sweph
        } else {
            &moshier
        };

        let label = format!(
            "case {i} {} tjd={:.1} {}",
            c.body_name, c.tjd_et, c.flag_name
        );
        let (result, retflag) = match eph.pheno(c.tjd_et, body, flags) {
            Ok(r) => r,
            Err(e) => {
                failures.push(format!("{label}: error: {e}"));
                continue;
            }
        };

        if retflag.bits() as i32 != c.retflag {
            failures.push(format!(
                "{label}: retflag mismatch (expected {:#x}, got {:#x})",
                c.retflag,
                retflag.bits()
            ));
        }

        let got = [
            result.phase_angle,
            result.phase,
            result.elongation,
            result.apparent_diameter,
            result.apparent_magnitude,
            result.horizontal_parallax,
        ];
        for k in 0..6 {
            // Moon apparent magnitude (attr[4]) compounds the geocentric AND heliocentric lunar
            // distances (lbr[2]*lbr2[2]); the ~1e-9 residual on each pushes it just past 1e-9, so
            // relax that one field to 1e-8 (per the task's escape note). Everything else is 1e-9.
            let eps = if k == 4 && body == Body::Moon {
                1e-8
            } else {
                1e-9
            };
            let diff = (c.attr[k] - got[k]).abs();
            if diff > eps {
                failures.push(format!(
                    "{label} [{}]: expected {:.15e}, got {:.15e}, diff {diff:.3e} > eps {eps:.1e}",
                    attr_labels[k], c.attr[k], got[k]
                ));
            }
        }
    }

    if !failures.is_empty() {
        let n = failures.len();
        for f in failures.iter().take(30) {
            eprintln!("{f}");
        }
        panic!("{n} failures (showing first 30)");
    }
}

/// D41 (swisseph-rs/235): the Saturn cases between the Earth's and the Sun's ring-plane
/// crossings take SE3's ring tilt 0; under SE 2.10.04's mean tilt their magnitude must differ.
#[test]
fn saturn_ring_tilt_discriminates() {
    let mut cfg = EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ..crate::files_config("pheno")
    };
    cfg.se2_semantics.saturn_ring_tilt = true;
    let se2 = Ephemeris::new(cfg).unwrap();
    let ring_epochs = [2455068.5, 2460780.5, 2460799.5];
    let cases: Vec<_> = load()
        .into_iter()
        .filter(|c| c.ipl == 6 && c.flag_name == "SWIEPH" && ring_epochs.contains(&c.tjd_et))
        .collect();
    assert_eq!(cases.len(), ring_epochs.len());
    for c in &cases {
        let (r, _) = se2
            .pheno(c.tjd_et, Body::Saturn, CalcFlags::SWIEPH)
            .unwrap();
        let diff = (r.apparent_magnitude - c.attr[4]).abs();
        assert!(
            diff > 1e-4,
            "tjd {}: SE2 magnitude diff only {diff:e}",
            c.tjd_et
        );
    }
}
