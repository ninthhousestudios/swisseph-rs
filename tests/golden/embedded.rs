//! Embedded 1200-2400 ephemeris (`embedded-ephe`, swisseph-rs/221).
//!
//! The compiled-in `sepl_12.se3` / `sepl_18.se3` are byte-identical to C SE3's
//! `SE3_BUILTIN` arrays and to `ephe/se3/sepl_{12,18}.se3`, so the oracle here
//! is the on-disk path, which `se3.rs` already holds to C SE3: with no files at
//! all, every calc in 1200-2400 must equal the calc with just those two files
//! on disk, bit for bit. Outside the embedded range the calc errors, as in C
//! SE3; only `Se2Semantics::ephemeris_fallback` substitutes Moshier there
//! (swisseph-rs/248).

use std::path::PathBuf;

use swisseph::{Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource, FileDataKind};

const EMBEDDED: [&str; 2] = ["sepl_12.se3", "sepl_18.se3"];
/// 1200-01-01 0h Julian: start of `sepl_12`.
const JD_1200: f64 = 2_159_357.5;
/// 2400-01-01 0h Gregorian: nominal end of `sepl_18`.
const JD_2400: f64 = 2_597_641.5;

/// A disk install of `names` from `src`, symlinked under `CARGO_TARGET_TMPDIR/tag`.
fn install(tag: &str, src: &std::path::Path, names: &[&str]) -> PathBuf {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(tag);
    std::fs::create_dir_all(&dir).expect("create install dir");
    for name in names {
        let dst = dir.join(name);
        if !dst.exists() {
            std::os::unix::fs::symlink(src.join(name), &dst).expect("symlink ephemeris file");
        }
    }
    dir
}

/// Disk install of exactly the two embedded files.
fn disk_dir() -> PathBuf {
    install("embedded-se3-disk", &crate::ephe_se3_dir(), &EMBEDDED)
}

fn swiss(ephe_path: Option<PathBuf>) -> Ephemeris {
    Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ephe_path,
        ..EphemerisConfig::default()
    })
    .expect("Swiss ephemeris")
}

const BODIES: [Body; 16] = [
    Body::Sun,
    Body::Moon,
    Body::Mercury,
    Body::Venus,
    Body::Mars,
    Body::Jupiter,
    Body::Saturn,
    Body::Uranus,
    Body::Neptune,
    Body::Pluto,
    Body::TrueNode,
    Body::OscuApogee,
    Body::Chiron,
    Body::Ceres,
    Body::Pallas,
    Body::Vesta,
];

fn sample_dates() -> Vec<f64> {
    // Every ~3 years across both blocks, plus the first days of each block
    // and the 1800 boundary (first-day rule between the two embedded files).
    let mut dates: Vec<f64> = (0..400)
        .map(|i| JD_1200 + 0.5 + i as f64 * 1095.37)
        .collect();
    let jd_1800 = 2_378_496.5;
    for edge in [JD_1200, jd_1800] {
        dates.extend([0.0, 0.1, 0.3, 0.7, 0.99, 1.0, 1.5].map(|d| edge + d));
    }
    dates.extend([JD_2400 - 1.0, JD_2400 - 0.2]);
    dates.retain(|&jd| jd < JD_2400);
    dates
}

#[test]
fn no_files_equals_disk_se3_bitwise() {
    let embedded = swiss(None);
    let disk = swiss(Some(disk_dir()));
    let flag_sets = [
        CalcFlags::SWIEPH | CalcFlags::SPEED,
        CalcFlags::SWIEPH | CalcFlags::SPEED | CalcFlags::EQUATORIAL | CalcFlags::J2000,
        CalcFlags::SWIEPH | CalcFlags::SPEED3,
        CalcFlags::SWIEPH | CalcFlags::SPEED | CalcFlags::HELCTR,
    ];
    let mut n = 0;
    for jd in sample_dates() {
        for body in BODIES {
            for flags in flag_sets {
                let label = format!("{body:?} jd={jd} flags={:#x}", flags.bits());
                match (disk.calc(jd, body, flags), embedded.calc(jd, body, flags)) {
                    (Ok(d), Ok(e)) => {
                        assert_eq!(d.flags_used, e.flags_used, "{label}: flags_used");
                        for k in 0..6 {
                            crate::assert_f64_exact(
                                &format!("{label} [{k}]"),
                                d.data[k],
                                e.data[k],
                            );
                        }
                    }
                    (Err(d), Err(e)) => assert_eq!(d.to_string(), e.to_string(), "{label}"),
                    (d, e) => panic!("{label}: disk {:?} vs embedded {:?}", d.err(), e.err()),
                }
                n += 1;
            }
        }
    }
    assert!(n > 25_000, "only {n} comparisons");
}

/// Inside the range the result is Swiss data, not a Moshier fallback.
#[test]
fn no_files_in_range_is_swieph() {
    let eph = swiss(None);
    for jd in [JD_1200 + 0.5, 2_451_545.0, JD_2400 - 0.5] {
        for body in [Body::Sun, Body::Moon, Body::Pluto, Body::Ceres] {
            let r = eph
                .calc(jd, body, CalcFlags::SWIEPH | CalcFlags::SPEED)
                .expect("calc");
            assert!(
                r.flags_used.contains(CalcFlags::SWIEPH)
                    && !r.flags_used.contains(CalcFlags::MOSEPH),
                "{body:?} jd={jd}: flags {:#x}",
                r.flags_used.bits()
            );
        }
    }
    let fd = eph
        .file_data(FileDataKind::Planet, 2_451_545.0)
        .expect("file data");
    assert_eq!(fd.path, PathBuf::from("sepl_18.se3"));
    assert_eq!(fd.denum, 441);
}

/// Outside 1200-2400 with no files: an error, as C SE3 (D52, swisseph-rs/248).
#[test]
fn no_files_out_of_range_errors() {
    let eph = swiss(None);
    for jd in [JD_1200 - 400.0, JD_2400 + 400.0, 1_721_425.5, 2_816_787.5] {
        for body in [Body::Sun, Body::Moon, Body::Mars, Body::Pluto] {
            let r = eph.calc(jd, body, CalcFlags::SWIEPH | CalcFlags::SPEED);
            let Err(e @ swisseph::Error::BeyondEphemerisLimits { start, end, .. }) = &r else {
                panic!("{body:?} jd={jd}: {:?}", r.err());
            };
            // The range is the embedded coverage, not a [0, 0] placeholder (swisseph-rs/256).
            assert!(
                *start > 0.0 && *start <= JD_1200 + 1.0 && *end >= JD_2400 - 1.0,
                "{body:?} jd={jd}: range [{start}, {end}]"
            );
            let msg = e.to_string();
            assert!(!msg.contains("[0, 0]"), "{msg}");
        }
    }
}

/// Outside 1200-2400 with no files under `Se2Semantics::ephemeris_fallback`:
/// Moshier, signalled in flags_used, and equal to what an empty disk install
/// gives (the pre-feature behaviour).
#[test]
fn no_files_out_of_range_falls_back_to_moshier_se2() {
    let eph = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        se2_semantics: swisseph::Se2Semantics {
            ephemeris_fallback: true,
            ..Default::default()
        },
        ..EphemerisConfig::default()
    })
    .expect("Swiss ephemeris");
    let moshier = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Moshier,
        tidal_acceleration: eph.config().tidal_acceleration,
        ..EphemerisConfig::default()
    })
    .expect("Moshier ephemeris");
    for jd in [JD_1200 - 400.0, JD_2400 + 400.0, 1_721_425.5, 2_816_787.5] {
        for body in [Body::Sun, Body::Moon, Body::Mars, Body::Pluto] {
            let r = eph
                .calc(jd, body, CalcFlags::SWIEPH | CalcFlags::SPEED)
                .expect("calc");
            assert!(
                r.flags_used.contains(CalcFlags::MOSEPH)
                    && !r.flags_used.contains(CalcFlags::SWIEPH),
                "{body:?} jd={jd}: flags {:#x}",
                r.flags_used.bits()
            );
            let m = moshier
                .calc(jd, body, CalcFlags::MOSEPH | CalcFlags::SPEED)
                .expect("Moshier");
            for k in 0..6 {
                crate::assert_f64_exact(&format!("{body:?} jd={jd} [{k}]"), m.data[k], r.data[k]);
            }
        }
    }
}

/// On-disk files win over the embedded data for their block: with the
/// `.se1` install, 1800-2400 is served by `sepl_18.se1`, not the embedded
/// `.se3` (whose Moon/asteroid data differ, `se3.rs`).
#[test]
fn disk_files_take_precedence() {
    let eph = swiss(Some(crate::ephe_dir()));
    let jd = 2_451_545.0;
    let fd = eph
        .file_data(FileDataKind::Planet, jd)
        .expect("planet file");
    assert_eq!(fd.path, crate::ephe_dir().join("sepl_18.se1"));
    let fd = eph.file_data(FileDataKind::Moon, jd).expect("moon file");
    assert_eq!(fd.path, crate::ephe_dir().join("semo_18.se1"));
}

/// A partial disk install is completed per family: with only `sepl_18.se1`
/// and `semo_18.se1`, 1200-1800 comes from the embedded `sepl_12.se3`.
#[test]
fn partial_install_filled_per_block() {
    let eph = swiss(Some(install(
        "embedded-partial-18",
        &crate::ephe_dir(),
        &["sepl_18.se1", "semo_18.se1"],
    )));
    let fd = eph
        .file_data(FileDataKind::Planet, 2_200_000.5)
        .expect("planet file");
    assert_eq!(fd.path, PathBuf::from("sepl_12.se3"));
    let fd = eph
        .file_data(FileDataKind::Moon, 2_200_000.5)
        .expect("moon file");
    assert_eq!(fd.path, PathBuf::from("sepl_12.se3"));
    let fd = eph
        .file_data(FileDataKind::Planet, 2_451_545.0)
        .expect("planet file");
    assert!(fd.path.ends_with("sepl_18.se1"), "{}", fd.path.display());
    let fd = eph
        .file_data(FileDataKind::MainAsteroid, 2_451_545.0)
        .expect("seas file");
    assert_eq!(fd.path, PathBuf::from("sepl_18.se3"));
}
