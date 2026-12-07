use serde::Deserialize;
use swisseph::config::EphemerisConfig;
use swisseph::constants::TIDAL_DEFAULT;
use swisseph::deltat;
use swisseph::types::*;

#[derive(Deserialize)]
struct DeltaTCase {
    model: String,
    tidal: String,
    tjd: f64,
    expected: f64,
}

#[derive(Deserialize)]
struct GoldenData {
    deltat: Vec<DeltaTCase>,
}

/// Split generator (swisseph-rs/240): the "moseph" pass (Moshier tidal acceleration) from
/// se2 (`deltat.json`), the "default" pass from the `golden-oracle-files` oracle
/// (`deltat_files.json`).
fn load() -> GoldenData {
    crate::load_split_sections!("deltat", GoldenData; deltat)
}

pub(crate) fn parse_model(name: &str) -> DeltaTModel {
    match name {
        "StephensonMorrison1984" => DeltaTModel::StephensonMorrison1984,
        "Stephenson1997" => DeltaTModel::Stephenson1997,
        "StephensonMorrison2004" => DeltaTModel::StephensonMorrison2004,
        "EspenakMeeus2006" => DeltaTModel::EspenakMeeus2006,
        "StephensonEtc2016" => DeltaTModel::StephensonEtc2016,
        "StephensonEtc2020" => DeltaTModel::StephensonEtc2020,
        _ => panic!("Unknown delta-T model: {name}"),
    }
}

fn config_for_model(model: DeltaTModel, tidal: &str) -> EphemerisConfig {
    let tidal_acceleration = match tidal {
        // Default config is Moshier -> TIDAL_DE404, same as C's SEFLG_MOSEPH.
        "moseph" => None,
        // C's swe_deltat_ex(tjd, -1, ..) sentinel -> SE_TIDAL_DEFAULT.
        "default" => Some(TIDAL_DEFAULT),
        _ => panic!("Unknown tidal mode: {tidal}"),
    };
    let base = if tidal == "moseph" {
        crate::se2_config()
    } else {
        crate::files_config("deltat")
    };
    EphemerisConfig {
        tidal_acceleration,
        astro_models: AstroModels {
            delta_t: model,
            ..base.astro_models
        },
        ..base
    }
}

#[test]
fn golden_deltat() {
    let data = load();
    assert_eq!(
        data.deltat.len(),
        684,
        "expected 684 golden cases (2 tidal modes × 6 models × 57 epochs)"
    );
    for (i, c) in data.deltat.iter().enumerate() {
        let model = parse_model(&c.model);
        let config = config_for_model(model, &c.tidal);
        let result = deltat::calc_deltat(c.tjd, &config);
        let label = format!("case {i} ({}/{} tjd={:.6})", c.model, c.tidal, c.tjd);
        super::assert_f64_exact(&label, c.expected, result);
    }
}

// ---------------------------------------------------------------------------
// External delta-T table: swe_deltat.txt / sedeltat.txt (C init_dt, swisseph-rs/215)
// ---------------------------------------------------------------------------

#[derive(Deserialize)]
struct DeltaTFileCase {
    fixture: String,
    model: String,
    tjd: f64,
    expected: f64,
}

#[derive(Deserialize)]
struct FileGoldenData {
    deltat_file: Vec<DeltaTFileCase>,
}

/// Fixture dirs: `upstream` = upstream ephe/swe_deltat.txt (2001-2033) plus a decoy
/// sedeltat.txt that must lose; `fallback` = sedeltat.txt only, overriding 1620/1700 and
/// 2015-2040 with format edge cases; `gapped` = swe_deltat.txt 2001-2040 missing 2037.
/// The table is loaded through `Ephemeris::new`, the production path.
#[test]
fn golden_deltat_file() {
    let path = super::golden_data_path("deltat_file.json");
    let data: FileGoldenData =
        serde_json::from_str(&std::fs::read_to_string(&path).expect("read deltat_file.json"))
            .expect("parse deltat_file.json");
    assert_eq!(data.deltat_file.len(), 1818);
    let fixture_dir = super::golden_data_path("deltat-file");
    let mut ephs = std::collections::HashMap::new();
    let mut differs_from_builtin = std::collections::HashMap::<&str, usize>::new();
    for (i, c) in data.deltat_file.iter().enumerate() {
        let model = parse_model(&c.model);
        let eph = ephs.entry((c.fixture.clone(), model)).or_insert_with(|| {
            let config = EphemerisConfig {
                ephe_path: Some(fixture_dir.join(&c.fixture)),
                astro_models: AstroModels {
                    delta_t: model,
                    ..AstroModels::default()
                },
                ..EphemerisConfig::default()
            };
            swisseph::Ephemeris::new(config).expect("Ephemeris::new on fixture dir")
        });
        assert!(
            eph.config().delta_t_table.is_some(),
            "{}: no table loaded",
            c.fixture
        );
        let result = deltat::calc_deltat(c.tjd, eph.config());
        let label = format!("case {i} ({}/{} tjd={:.6})", c.fixture, c.model, c.tjd);
        super::assert_f64_exact(&label, c.expected, result);
        let builtin = deltat::calc_deltat(c.tjd, &config_for_model(model, "moseph"));
        if builtin != result {
            *differs_from_builtin.entry(&c.fixture).or_default() += 1;
        }
    }
    // Non-vacuity: every fixture must actually move delta-T somewhere.
    for f in ["upstream", "fallback", "gapped"] {
        assert!(
            differs_from_builtin.get(f).copied().unwrap_or(0) > 100,
            "{f}: file barely changes delta-T ({differs_from_builtin:?})"
        );
    }
}

/// Without a delta-T file in `ephe_path` (the repo `ephe/` holds only the inactive copy),
/// `Ephemeris::new` leaves the built-in table in place.
#[test]
fn no_deltat_file_keeps_builtin_table() {
    let eph = swisseph::Ephemeris::new(EphemerisConfig {
        ephe_path: Some(super::ephe_dir()),
        ..EphemerisConfig::default()
    })
    .expect("Ephemeris::new");
    assert!(eph.config().delta_t_table.is_none());
}
