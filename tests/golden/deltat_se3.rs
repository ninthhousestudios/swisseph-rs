//! Golden tests for the SE3 delta T table (2027.0 IERS value, table end 2027) and the fixed
//! leap-second table (SE3 §29.3 j, e; swisseph-rs/226). Data: `tests/c-gen/gen_deltat_se3.c`
//! (oracle se3). Also the tidal acceleration of `swe_deltat_ex(t, 0 | SWIEPH)` (D20) and UTC after
//! the leap-second table, UTC = TAI − 37 s with no switch to UT1 (D23) (swisseph-rs/238).

use serde::Deserialize;
use swisseph::Ephemeris;
use swisseph::config::EphemerisConfig;
use swisseph::constants::TIDAL_DEFAULT;
use swisseph::date::{jdet_to_utc, jdut1_to_utc, utc_to_jd};
use swisseph::types::{
    AstroModels, CalendarType, DeltaT, EphemerisSource, JdTt, JdUt1, UtcComponents,
};

#[derive(Deserialize)]
struct DeltaTCase {
    model: String,
    tjd: f64,
    expected: f64,
}

#[derive(Deserialize)]
struct Utc {
    year: i32,
    month: i32,
    day: i32,
    hour: i32,
    minute: i32,
    second: f64,
}

#[derive(Deserialize)]
struct UtcToJdCase {
    #[serde(flatten)]
    utc: Utc,
    ok: bool,
    tt: f64,
    ut1: f64,
}

#[derive(Deserialize)]
struct JdToUtcCase {
    jd: f64,
    #[serde(flatten)]
    utc: Utc,
}

#[derive(Deserialize)]
struct TidAccCase {
    warm: bool,
    iflag: i32,
    tjd: f64,
    expected: f64,
}

#[derive(Deserialize)]
struct Data {
    deltat: Vec<DeltaTCase>,
    deltat_tidacc: Vec<TidAccCase>,
    utc_to_jd: Vec<UtcToJdCase>,
    jdet_to_utc: Vec<JdToUtcCase>,
    jdut1_to_utc: Vec<JdToUtcCase>,
}

fn load() -> Data {
    let path = super::golden_data_path("deltat_se3.json");
    let raw = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("Failed to read {}: {e}", path.display()));
    serde_json::from_str(&raw).unwrap_or_else(|e| panic!("Failed to parse {}: {e}", path.display()))
}

/// C's `swe_deltat_ex(tjd, -1)` sentinel: SE_TIDAL_DEFAULT.
fn eph() -> Ephemeris {
    Ephemeris::new(EphemerisConfig {
        tidal_acceleration: Some(TIDAL_DEFAULT),
        ..EphemerisConfig::default()
    })
    .expect("Ephemeris::new")
}

#[test]
fn golden_deltat_se3_table() {
    let data = load();
    assert!(!data.deltat.is_empty());
    for c in &data.deltat {
        let config = EphemerisConfig {
            astro_models: AstroModels {
                delta_t: super::deltat::parse_model(&c.model),
                ..AstroModels::default()
            },
            tidal_acceleration: Some(TIDAL_DEFAULT),
            ..EphemerisConfig::default()
        };
        let actual = swisseph::deltat::calc_deltat(c.tjd, &config);
        super::assert_f64_exact(
            &format!("deltat {} tjd={}", c.model, c.tjd),
            c.expected,
            actual,
        );
    }
}

fn assert_utc(label: &str, expected: &Utc, actual: &UtcComponents) {
    assert_eq!(
        (
            expected.year,
            expected.month,
            expected.day,
            expected.hour,
            expected.minute
        ),
        (
            actual.year,
            actual.month,
            actual.day,
            actual.hour,
            actual.minute
        ),
        "{label}: date/hour/minute"
    );
    super::assert_f64_exact(&format!("{label}: second"), expected.second, actual.second);
}

/// D20: SE3 `swe_deltat_ex(t, 0 | SWIEPH)` takes the tidal acceleration from the SWIEPH file,
/// cold or with the files open. The port has no ephemeris-flag argument: a Swiss `Ephemeris`
/// resolves it from its Moon file at construction (stateless, so `warm` is moot).
#[test]
fn golden_deltat_tidacc_se3() {
    let data = load();
    assert!(!data.deltat_tidacc.is_empty());
    let eph = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ..super::se3_config()
    })
    .expect("Ephemeris::new");
    for c in &data.deltat_tidacc {
        let actual = eph.delta_t(JdUt1(c.tjd));
        super::assert_f64_exact(
            &format!("deltat_ex iflag={} warm={} tjd={}", c.iflag, c.warm, c.tjd),
            c.expected,
            actual,
        );
    }
}

#[test]
fn golden_utc_to_jd_se3() {
    let data = load();
    let eph = eph();
    for c in &data.utc_to_jd {
        let u = &c.utc;
        let label = format!(
            "utc_to_jd {}-{:02}-{:02} {:02}:{:02}:{}",
            u.year, u.month, u.day, u.hour, u.minute, u.second
        );
        let utc = UtcComponents {
            year: u.year,
            month: u.month,
            day: u.day,
            hour: u.hour,
            minute: u.minute,
            second: u.second,
        };
        let r = utc_to_jd(&utc, CalendarType::Gregorian, eph.leap_seconds(), &eph);
        match r {
            Ok(jd) => {
                assert!(c.ok, "{label}: C rejected, Rust accepted");
                super::assert_f64_exact(&format!("{label}: tt"), c.tt, jd.tt.0);
                super::assert_f64_exact(&format!("{label}: ut1"), c.ut1, jd.ut1.0);
            }
            Err(e) => assert!(!c.ok, "{label}: Rust rejected ({e}), C accepted"),
        }
    }
}

#[test]
fn golden_jd_to_utc_se3() {
    let data = load();
    let eph = eph();
    for c in &data.jdet_to_utc {
        let actual = jdet_to_utc(
            JdTt(c.jd),
            CalendarType::Gregorian,
            eph.leap_seconds(),
            &eph,
        );
        assert_utc(&format!("jdet_to_utc {}", c.jd), &c.utc, &actual);
    }
    for c in &data.jdut1_to_utc {
        let actual = jdut1_to_utc(
            JdUt1(c.jd),
            CalendarType::Gregorian,
            eph.leap_seconds(),
            &eph,
        );
        assert_utc(&format!("jdut1_to_utc {}", c.jd), &c.utc, &actual);
    }
}
