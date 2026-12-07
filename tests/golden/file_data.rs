use swisseph::config::EphemerisConfig;
use swisseph::context::Ephemeris;
use swisseph::types::{EphemerisSource, FileDataKind};

fn make_swiss_eph() -> Option<Ephemeris> {
    let dir = crate::ephe_dir();
    if !dir.join("sepl_18.se1").exists() {
        return None;
    }
    let config = EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ephe_path: Some(dir),
        ..Default::default()
    };
    Ephemeris::new(config).ok()
}

fn make_moshier_eph() -> Ephemeris {
    Ephemeris::new(EphemerisConfig::default()).unwrap()
}

#[test]
fn moshier_returns_none_for_all_kinds() {
    let eph = make_moshier_eph();
    let jd = 2451545.0;
    assert!(eph.file_data(FileDataKind::Planet, jd).is_none());
    assert!(eph.file_data(FileDataKind::Moon, jd).is_none());
    // Main asteroids load regardless of source; embedded-ephe supplies them.
    #[cfg(not(feature = "embedded-ephe"))]
    assert!(eph.file_data(FileDataKind::MainAsteroid, jd).is_none());
    assert!(eph.file_data(FileDataKind::Asteroid, jd).is_none());
    assert!(eph.file_data(FileDataKind::PlanetMoon, jd).is_none());
}

#[test]
fn swiss_planet_file_data() {
    let eph = match make_swiss_eph() {
        Some(e) => e,
        None => return,
    };
    let jd = 2451545.0; // J2000, well inside sepl_18's range
    let fd = eph.file_data(FileDataKind::Planet, jd).unwrap();
    assert!(fd.path.to_string_lossy().contains("sepl"));
    assert!(fd.start_jd <= jd);
    assert!(fd.end_jd >= jd);
    assert!(fd.denum > 0);
}

#[test]
fn swiss_moon_file_data() {
    let eph = match make_swiss_eph() {
        Some(e) => e,
        None => return,
    };
    let jd = 2451545.0;
    let fd = eph.file_data(FileDataKind::Moon, jd).unwrap();
    assert!(fd.path.to_string_lossy().contains("semo"));
    assert!(fd.start_jd <= jd);
    assert!(fd.end_jd >= jd);
    assert!(fd.denum > 0);
}

#[test]
fn swiss_main_asteroid_file_data() {
    let eph = match make_swiss_eph() {
        Some(e) => e,
        None => return,
    };
    let jd = 2451545.0;
    let fd = eph.file_data(FileDataKind::MainAsteroid, jd).unwrap();
    assert!(fd.path.to_string_lossy().contains("seas"));
    assert!(fd.start_jd <= jd);
    assert!(fd.end_jd >= jd);
}

#[test]
fn swiss_planet_boundary_selects_correct_file() {
    let eph = match make_swiss_eph() {
        Some(e) => e,
        None => return,
    };
    // C 2.10.04 first-day rule: within the first day of a century file
    // (t < tfstart + 1) the previous file is used if it still covers t. Expected
    // file names are what C reports via `swe_get_current_file_data` after a
    // `swe_calc` at each epoch (`swetest -bj<jd> -p0/-p1/-pD -lim -eswe`).
    // sepl_18/seas_18 start at 2378496.5; semo_18 starts at 2378487.555371.
    let cases: [(f64, FileDataKind, &str); 9] = [
        (2378495.5, FileDataKind::Planet, "sepl_12"),
        (2378495.5, FileDataKind::Moon, "semo_12"),
        (2378495.5, FileDataKind::MainAsteroid, "seas_12"),
        (2378496.5, FileDataKind::Planet, "sepl_12"),
        (2378496.5, FileDataKind::Moon, "semo_18"),
        (2378496.5, FileDataKind::MainAsteroid, "seas_12"),
        (2378497.6, FileDataKind::Planet, "sepl_18"),
        (2378497.6, FileDataKind::Moon, "semo_18"),
        (2378497.6, FileDataKind::MainAsteroid, "seas_18"),
    ];
    for (jd, kind, expected) in cases {
        let Some(fd) = eph.file_data(kind, jd) else {
            panic!("no file for {kind:?} at jd={jd}");
        };
        let name = fd
            .path
            .file_stem()
            .map(|s| s.to_string_lossy().into_owned());
        assert_eq!(
            name.as_deref(),
            Some(expected),
            "{kind:?} at jd={jd}: got {}",
            fd.path.display()
        );
        assert!(fd.start_jd <= jd && fd.end_jd >= jd);
    }
}

#[test]
fn swiss_out_of_range_returns_none() {
    let eph = match make_swiss_eph() {
        Some(e) => e,
        None => return,
    };
    // Very far future — beyond any .se1 file range
    let jd = 9999999.0;
    assert!(eph.file_data(FileDataKind::Planet, jd).is_none());
}

#[test]
fn asteroid_and_planet_moon_always_none() {
    let eph = match make_swiss_eph() {
        Some(e) => e,
        None => return,
    };
    let jd = 2451545.0;
    assert!(eph.file_data(FileDataKind::Asteroid, jd).is_none());
    assert!(eph.file_data(FileDataKind::PlanetMoon, jd).is_none());
}

#[test]
fn file_data_kind_try_from_valid() {
    assert_eq!(FileDataKind::try_from(0).unwrap(), FileDataKind::Planet);
    assert_eq!(FileDataKind::try_from(1).unwrap(), FileDataKind::Moon);
    assert_eq!(
        FileDataKind::try_from(2).unwrap(),
        FileDataKind::MainAsteroid
    );
    assert_eq!(FileDataKind::try_from(3).unwrap(), FileDataKind::Asteroid);
    assert_eq!(FileDataKind::try_from(4).unwrap(), FileDataKind::PlanetMoon);
}

#[test]
fn file_data_kind_try_from_invalid() {
    assert!(FileDataKind::try_from(5).is_err());
    assert!(FileDataKind::try_from(-1).is_err());
}

#[cfg(feature = "jpl")]
#[test]
fn jpl_planet_file_data() {
    let dir = crate::ephe_dir();
    let jpl_path = dir.join("de441.eph");
    if !jpl_path.exists() {
        return;
    }
    let config = EphemerisConfig {
        ephemeris_source: EphemerisSource::Jpl,
        ephe_path: Some(dir),
        jpl_filename: Some("de441.eph".into()),
        ..Default::default()
    };
    let eph = Ephemeris::new(config).unwrap();
    let jd = 2451545.0;
    let fd = eph.file_data(FileDataKind::Planet, jd).unwrap();
    assert!(fd.path.to_string_lossy().contains("de441"));
    assert_eq!(fd.denum, 441);
    assert!(fd.start_jd <= jd);
    assert!(fd.end_jd >= jd);
}
