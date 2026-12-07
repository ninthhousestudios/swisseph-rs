mod asteroid;
mod ayanamsa;
mod ayanamsa_calc;
mod azalt;
mod baryctr_fallback;
mod calc;
mod calc_helctr;
mod calc_jpl;
mod calc_models;
mod calc_sweph;
mod calc_topo;
mod corrections;
mod crossings;
mod date;
mod deltat;
mod eclipse;
mod fictitious;
mod fictitious_elements;
mod file_boundary;
mod fixstar;
mod fixstar_aya_boundary;
mod fixstar_ayanamsa;
mod fixstar_lookup;
mod heliacal;
mod heliacal_internals;
mod houses;
mod intp_apsides;
mod jpl_denum;
mod jpl_header;
mod jpl_moon_edge;
mod jpl_moshier_fallback;
mod jpl_pleph;
mod math;
mod mean_elements;
mod moshier_backend;
mod moshier_moon;
mod moshier_planet;
mod nodaps;
mod nutation;
mod obliquity_bias;
mod orbit;
// Missing-file scenarios: the embedded 1200-2400 data fills the absent blocks.
#[cfg(not(feature = "embedded-ephe"))]
mod partial_files;
// Missing-file scenarios: the embedded 1200-2400 data fills the absent blocks.
#[cfg(not(feature = "embedded-ephe"))]
mod partial_install;
mod pctr;
mod pctr_asteroid_smoke;
mod pheno;
mod plmoon;
mod precession;
mod riseset;
mod se1_header;
mod se3;
mod sidereal_time;
mod source_consistency;
// Missing-file scenarios: the embedded 1200-2400 data fills the absent blocks.
#[cfg(not(feature = "embedded-ephe"))]
mod speed3_edge;
mod split_deg;
mod sweph_eval;
mod tfend_edge;
mod truenode;
mod utilities;

use std::path::PathBuf;

use swisseph::EphemerisConfig;
use swisseph::types::{AstroModels, PrecessionModel};

/// Astro models matching the se2 (C 2.10.04) oracle's defaults. SE3 made VondrakOwen the
/// default precession (swisseph-rs/222); 2.10.04's default is Vondrák 2011. Every suite on the
/// se2 oracle builds its models from this, not from `AstroModels::default()`.
fn se2_astro_models() -> AstroModels {
    AstroModels {
        prec_longterm: PrecessionModel::Vondrak2011,
        prec_shortterm: PrecessionModel::Vondrak2011,
        ..AstroModels::default()
    }
}

/// `EphemerisConfig::default()` with [`se2_astro_models`]: the config for se2-oracle suites.
fn se2_config() -> EphemerisConfig {
    EphemerisConfig {
        astro_models: se2_astro_models(),
        ..EphemerisConfig::default()
    }
}

/// The crate-local ephemeris directory (`swisseph-rs/ephe`) — the same directory the C
/// generators read (`tests/c-gen` → `../../ephe`). Every golden test reads ephe data from here.
fn ephe_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("ephe")
}

/// The SE3 compressed planet files `ephe/se3/sepl*.se3`, copied from
/// `../swisseph3/ephe/` — the files the se3 C oracle reads (swisseph-rs/220).
fn ephe_se3_dir() -> PathBuf {
    let dir = ephe_dir().join("se3");
    assert!(
        dir.join("sepl_18.se3").exists(),
        "copy ../swisseph3/ephe/sepl*.se3 into {}",
        dir.display()
    );
    dir
}

fn golden_data_path(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("golden-data")
        .join(name)
}

fn assert_f64_exact(label: &str, expected: f64, actual: f64) {
    assert!(
        expected.to_bits() == actual.to_bits(),
        "{label}: expected {expected:.20} (bits {:016x}), got {actual:.20} (bits {:016x})",
        expected.to_bits(),
        actual.to_bits(),
    );
}

#[allow(dead_code)]
fn assert_f64_eps(label: &str, expected: f64, actual: f64, eps: f64) {
    let diff = (expected - actual).abs();
    assert!(
        diff <= eps,
        "{label}: expected {expected:.20}, got {actual:.20}, diff {diff:.20e} > eps {eps:.20e}",
    );
}
mod debug_sun;
#[cfg(feature = "embedded-ephe")]
mod embedded;
mod file_data;
