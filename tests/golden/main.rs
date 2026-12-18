mod asteroid;
mod ayanamsa;
mod ayanamsa_calc;
mod ayanamsa_horizons_se3;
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
mod deltat_se3;
mod eclipse;
mod ephemeris_fallback_se3;
mod fictitious;
mod fictitious_elements;
mod file_boundary;
mod fixstar;
mod fixstar_aya_boundary;
mod fixstar_ayanamsa;
#[cfg(feature = "embedded-stars")]
mod fixstar_builtin;
mod fixstar_dist_speed;
mod fixstar_lookup;
mod helctr_aberr;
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
mod moon_segment_boundary;
mod moshier_backend;
mod moshier_moon;
mod moshier_planet;
mod moshier_se3_speeds;
mod nodaps;
mod nodes_se3;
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
mod vec_angle;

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

/// `EphemerisConfig::default()` with [`se2_astro_models`] and the transitional SE2 semantics
/// switches ([`swisseph::Se2Semantics`]): the config for se2-oracle suites.
fn se2_config() -> EphemerisConfig {
    EphemerisConfig {
        astro_models: se2_astro_models(),
        se2_semantics: swisseph::Se2Semantics {
            helctr_noaberr: true,
            fixstar_numeric_dist_speed: true,
            acos_angles: true,
            deltat_table_2033: true,
            apparent_speeds: true,
            moon_light_time: true,
            speed3: true,
            topo_observer: true,
            earth_ellipsoid: true,
            nodes_apsides: true,
            eclipses: true,
            saturn_ring_tilt: true,
            rise_trans: true,
            heliacal_fast_rise_set: true,
            builtin_sgra_fk5: true,
            utc_ut1_after_table: true,
            ephemeris_fallback: true,
        },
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

/// The C oracle a golden JSON was generated against (docs/golden-testing.md § "C oracles").
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Oracle {
    /// Swiss Ephemeris 2.10.04 (`../swisseph`).
    Se2,
    /// Swiss Ephemeris 3.00 (`../swisseph3`).
    Se3,
}

/// The oracle of a split generator's files half (swisseph-rs/240): the first word of the
/// `golden-oracle-files:` line in `tests/c-gen/gen_<generator>.c`, the same line
/// `tools/regen-golden.sh` reads, so flipping it and regenerating also flips the test config.
fn files_oracle(generator: &str) -> Oracle {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/c-gen")
        .join(format!("gen_{generator}.c"));
    let src = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("Failed to read {}: {e}", path.display()));
    let word = src
        .lines()
        .find_map(|l| l.split_once("golden-oracle-files:"))
        .and_then(|(_, rest)| rest.split_whitespace().next())
        .unwrap_or_else(|| panic!("{}: no 'golden-oracle-files:' line", path.display()));
    match word {
        "se2" => Oracle::Se2,
        "se3" => Oracle::Se3,
        other => panic!("{}: unknown oracle '{other}'", path.display()),
    }
}

/// `EphemerisConfig` for the files half of split generator `generator`: the ephe directory
/// and astro models its oracle used. Callers set `ephemeris_source` (and anything else).
fn files_config(generator: &str) -> EphemerisConfig {
    match files_oracle(generator) {
        Oracle::Se2 => EphemerisConfig {
            ephe_path: Some(ephe_dir()),
            ..se2_config()
        },
        Oracle::Se3 => se3_config(),
    }
}

/// `EphemerisConfig::default()` (SE3 models and semantics) reading [`ephe_se3_install_dir`]:
/// the config for se3-oracle suites. Callers set `ephemeris_source` (and anything else).
fn se3_config() -> EphemerisConfig {
    EphemerisConfig {
        ephe_path: Some(ephe_se3_install_dir()),
        ..EphemerisConfig::default()
    }
}

/// What C SE3 sees through `SE_EPHE_PATH=swisseph-rs/ephe:swisseph3/ephe`: every entry of
/// `ephe/` except the `sepl/semo/seas*.se1` files SE3 refuses, plus the `.se3` planet files
/// from `ephe/se3/`. Built once as a symlink tree under `CARGO_TARGET_TMPDIR`.
fn ephe_se3_install_dir() -> PathBuf {
    static DIR: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();
    DIR.get_or_init(|| {
        let dst = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("ephe-se3-install");
        if dst.join("sepl_18.se3").exists() {
            return dst;
        }
        // Build beside the target and rename, so concurrent test processes never see a
        // half-built tree.
        let tmp = dst.with_extension(format!("tmp{}", std::process::id()));
        std::fs::create_dir_all(&tmp).expect("invariant: CARGO_TARGET_TMPDIR is writable");
        let link = |src: PathBuf, name: &std::ffi::OsStr| {
            std::os::unix::fs::symlink(&src, tmp.join(name))
                .unwrap_or_else(|e| panic!("symlink {}: {e}", src.display()));
        };
        let se1_family = |n: &str| {
            n.ends_with(".se1") && ["sepl", "semo", "seas"].iter().any(|p| n.starts_with(p))
        };
        for dir in [ephe_dir(), ephe_se3_dir()] {
            for entry in std::fs::read_dir(&dir).expect("invariant: ephe dir is readable") {
                let entry = entry.expect("invariant: ephe dir entry is readable");
                let name = entry.file_name();
                let n = name.to_string_lossy();
                let wanted = if dir == ephe_dir() {
                    n != "se3" && !se1_family(&n)
                } else {
                    n.ends_with(".se3")
                };
                if wanted {
                    link(entry.path(), &name);
                }
            }
        }
        if std::fs::rename(&tmp, &dst).is_err() {
            // Another process won the race; its tree is identical.
            let _ = std::fs::remove_dir_all(&tmp);
        }
        dst
    })
    .clone()
}

/// Deserialize `tests/golden-data/<name>`.
fn load_json<T: serde::de::DeserializeOwned>(name: &str) -> T {
    let path = golden_data_path(name);
    let data = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("Failed to read {}: {e}", path.display()));
    serde_json::from_str(&data)
        .unwrap_or_else(|e| panic!("Failed to parse {}: {e}", path.display()))
}

/// Both halves of split generator output `<stem>`, for array-shaped JSON: the Moshier half
/// `<stem>.json` (se2) followed by the files half `<stem>_files.json` ([`files_oracle`]).
fn load_split<T: serde::de::DeserializeOwned>(stem: &str) -> Vec<T> {
    let mut cases: Vec<T> = load_json(&format!("{stem}.json"));
    cases.extend(load_json::<Vec<T>>(&format!("{stem}_files.json")));
    cases
}

/// Both halves of split generator output `<stem>` for object-shaped JSON: deserialize
/// `<stem>.json` (Moshier, se2) and `<stem>_files.json` ([`files_oracle`]) as `$ty` and
/// append each listed `Vec` section of the files half to the Moshier half.
macro_rules! load_split_sections {
    ($stem:literal, $ty:ty; $($section:ident),+ $(,)?) => {{
        let mut data: $ty = crate::load_json(concat!($stem, ".json"));
        let files: $ty = crate::load_json(concat!($stem, "_files.json"));
        $(data.$section.extend(files.$section);)+
        data
    }};
}
pub(crate) use load_split_sections;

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
