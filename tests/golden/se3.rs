//! SE3 compressed ephemeris files `sepl*.se3` (swisseph-rs/220).
//!
//! One `.se3` holds the planets, the Moon and (where available) the main
//! asteroids of its 600-year block in the `.se1` layout. Its data equals that
//! block's `sepl` + `semo` + `seas` `.se1` data, so a Swiss-backend calc against
//! an `.se3`-only directory must equal the `.se1`-only result bit for bit,
//! errors included, with four measured exceptions (see [`Window`]):
//!
//! 1. The Moon in the first day of each block. `semo_*.se1` starts ~9 days
//!    before its block, but the `.se3` starts on the block boundary. The
//!    first-day rule therefore serves the Moon from the previous block's `.se3`.
//!    C SE3 does the same; `sweph_eval` checks it against the se3 C oracle.
//!    Every geocentric body depends on the Moon through Earth = EMB - Moon.
//! 2. `seplm132.se3` (-13200..-12600) was regenerated. Every body's data
//!    differs from `seplm132.se1`, and so do its `tfend`s.
//! 3. `seplm42.se3` (-4200..-3600) was replaced upstream by a rebuilt file
//!    (c9a4dbe, swisseph-rs/272); the `.se1` still has the old data. Bounded by
//!    [`M42_POS_EPS`] and [`M42_SPEED_EPS`]. `file_boundary` and
//!    `fixstar_aya_boundary` check the new data against the se3 C oracle.
//! 4. Chiron in `sepl_06.se3` and Pholus in `seplm30.se3` have different data and
//!    ranges from the `seas` files.
//!
//! In the other windows the results must still agree within [`WINDOW_POS_EPS`]
//! and [`WINDOW_SPEED_EPS`]. Requires the 51 `sepl*.se3` files in `ephe/se3/`.

use std::path::{Path, PathBuf};
use swisseph::sweph_file::{SwissEphFile, open_ephemeris_files};
use swisseph::types::FileDataKind;
use swisseph::{Body, CalcFlags, CalcResult, Ephemeris, EphemerisConfig, EphemerisSource, Error};

/// Sanity bound on position components inside a [`Window`] (deg, deg, AU).
/// Only meant to catch a wrong body or frame (errors of degrees). The
/// osculating apogee amplifies the Moon's file switch: up to 1.5e-4 deg
/// measured (jd 5884824.6), and 2.1e-7 AU on Chiron's differing data.
const WINDOW_POS_EPS: f64 = 1e-3;
/// Sanity bound on speed components inside a [`Window`]: osculating apogee
/// SPEED3 measured 3.0e-3 deg/day.
const WINDOW_SPEED_EPS: f64 = 1e-2;
/// Position bound for the rebuilt `seplm42.se3` against the old `.se1` data:
/// 1.8e-5 deg measured (osculating apogee), 3.9e-6 deg on the planets.
const M42_POS_EPS: f64 = 5e-5;
/// Speed bound for `seplm42`: osculating apogee SPEED3 measured 5.8e-5 deg/day.
const M42_SPEED_EPS: f64 = 2e-4;
/// Margin around a window edge: light-time (Pluto ~0.23 d) plus the speed stencil.
const MARGIN: f64 = 0.3;

/// A directory of symlinks: every `sepl`/`semo`/`seas` `.se1` from `ephe/`
/// plus the named `.se3` files.
fn mixed_dir(se3: &[&str]) -> PathBuf {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("se3-mixed");
    std::fs::create_dir_all(&dir).expect("create mixed dir");
    let link = |src: PathBuf, name: &str| {
        let dst = dir.join(name);
        if !dst.exists() {
            std::os::unix::fs::symlink(src, &dst).expect("symlink");
        }
    };
    for entry in std::fs::read_dir(crate::ephe_dir()).expect("read ephe") {
        let name = entry.expect("dir entry").file_name();
        let name = name.to_string_lossy();
        let family = ["sepl", "semo", "seas"].iter().any(|p| name.starts_with(p));
        if family && name.ends_with(".se1") {
            link(crate::ephe_dir().join(&*name), &name);
        }
    }
    for name in se3 {
        link(crate::ephe_se3_dir().join(name), name);
    }
    dir
}

fn eph(dir: &Path, source: EphemerisSource) -> Ephemeris {
    Ephemeris::new(EphemerisConfig {
        ephemeris_source: source,
        ephe_path: Some(dir.to_path_buf()),
        ..EphemerisConfig::default()
    })
    .expect("ephemeris loads")
}

const BODIES: [Body; 19] = [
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
    Body::Earth,
    Body::TrueNode,
    Body::OscuApogee,
    Body::Chiron,
    Body::Pholus,
    Body::Ceres,
    Body::Pallas,
    Body::Juno,
    Body::Vesta,
];

fn flag_sets() -> [CalcFlags; 5] {
    let swi = CalcFlags::SWIEPH;
    [
        swi | CalcFlags::SPEED,
        swi | CalcFlags::SPEED3,
        swi | CalcFlags::SPEED | CalcFlags::HELCTR,
        swi | CalcFlags::SPEED | CalcFlags::BARYCTR,
        swi | CalcFlags::SPEED | CalcFlags::EQUATORIAL | CalcFlags::J2000,
    ]
}

fn se1_planet_files() -> Vec<SwissEphFile> {
    open_ephemeris_files(&crate::ephe_dir(), "sepl").expect("open sepl")
}

fn file_range(files: &[SwissEphFile], name: &str, body_id: i32) -> (f64, f64) {
    let f = files
        .iter()
        .find(|f| f.path().ends_with(name))
        .unwrap_or_else(|| panic!("{name} not loaded"));
    let pd = f.planet_data(body_id).expect("body in file");
    (pd.tfstart, pd.tfend)
}

/// Where `.se3` and `.se1` legitimately differ (module docs).
struct Window {
    /// Planet block starts (Moon first-day rule).
    block_starts: Vec<f64>,
    /// Date ranges whose data differs, per body (`None` = every body).
    data: Vec<(Option<Body>, f64, f64)>,
    /// Date range of the rebuilt `seplm42.se3`.
    m42: (f64, f64),
}

impl Window {
    fn new() -> Self {
        let se1 = se1_planet_files();
        let block_starts = se1[1..].iter().map(|f| f.header().time_range.0).collect();
        let seas = open_ephemeris_files(&crate::ephe_dir(), "seas").expect("open seas");
        let se3 = open_ephemeris_files(&crate::ephe_se3_dir(), "sepl").expect("open se3");
        let m132 = se1[0].header().time_range;
        let mut data = vec![(None, f64::NEG_INFINITY, m132.1)];
        for (body, id, block) in [(Body::Chiron, 12, "_06"), (Body::Pholus, 13, "m30")] {
            let a = file_range(&seas, &format!("seas{block}.se1"), id);
            let b = file_range(&se3, &format!("sepl{block}.se3"), id);
            data.push((Some(body), a.0.min(b.0), a.1.max(b.1)));
        }
        let m42 = se1
            .iter()
            .find(|f| f.path().ends_with("seplm42.se1"))
            .expect("seplm42.se1 loaded")
            .header()
            .time_range;
        Self {
            block_starts,
            data,
            m42,
        }
    }

    /// Position and speed bounds at `jd`, `None` where bitwise equality holds.
    fn eps(&self, body: Body, jd: f64) -> Option<(f64, f64)> {
        let near = |lo: f64, hi: f64| jd >= lo - MARGIN && jd <= hi + MARGIN;
        if self.block_starts.iter().any(|&t0| near(t0, t0 + 1.0))
            || self
                .data
                .iter()
                .any(|&(b, lo, hi)| b.is_none_or(|b| b == body) && near(lo, hi))
        {
            Some((WINDOW_POS_EPS, WINDOW_SPEED_EPS))
        } else if near(self.m42.0, self.m42.1) {
            Some((M42_POS_EPS, M42_SPEED_EPS))
        } else {
            None
        }
    }
}

/// The date sweep: 600 evenly spaced dates across the Swiss file range plus,
/// at every planet-file start, the first-day-rule window on both sides.
fn dates() -> Vec<f64> {
    let files = se1_planet_files();
    let lo = files.first().expect("sepl files").header().time_range.0;
    let hi = files.last().expect("sepl files").header().time_range.1;
    let mut jds: Vec<f64> = (0..600)
        .map(|i| lo + 2.0 + (hi - lo - 4.0) * f64::from(i) / 599.0)
        .collect();
    for f in &files[1..] {
        let t0 = f.header().time_range.0;
        for off in [-0.5, 0.0, 0.1, 0.5, 0.99, 1.0, 1.01, 1.5, 3.0] {
            jds.push(t0 + off);
        }
    }
    jds
}

/// `CalcResult` has no `Debug`; compare and print its fields.
fn show(r: Result<CalcResult, Error>) -> Result<([f64; 6], CalcFlags), Error> {
    r.map(|r| (r.data, r.flags_used))
}

/// Every (body, flags, date) must agree between `a` and `b`: bitwise outside
/// `window`, within the window bounds inside it; errors by their text.
/// Returns successful calcs per body and how many calcs fell in the window.
fn assert_same(
    a: &Ephemeris,
    b: &Ephemeris,
    jds: &[f64],
    bodies: &[Body],
    window: &Window,
) -> (Vec<usize>, usize) {
    let mut failures = Vec::new();
    let mut ok = vec![0; bodies.len()];
    let mut windowed = 0;
    for (bi, &body) in bodies.iter().enumerate() {
        for flags in flag_sets() {
            for &jd in jds {
                let label = format!("{body:?} jd={jd:.5} {flags:?}");
                let eps = window.eps(body, jd);
                windowed += usize::from(eps.is_some());
                match (show(a.calc(jd, body, flags)), show(b.calc(jd, body, flags))) {
                    (Ok(x), Ok(y)) => {
                        ok[bi] += 1;
                        let same = if let Some((pos_eps, speed_eps)) = eps {
                            x.0.iter().zip(&y.0).enumerate().all(|(i, (p, q))| {
                                let eps = if i < 3 { pos_eps } else { speed_eps };
                                let d = (p - q).abs();
                                d <= eps || (i == 0 && (360.0 - d).abs() <= eps)
                            })
                        } else {
                            x.0.iter()
                                .zip(&y.0)
                                .all(|(p, q)| p.to_bits() == q.to_bits())
                        };
                        if x.1 != y.1 || !same {
                            failures.push(format!("{label}: {x:?} != {y:?}"));
                        }
                    }
                    (Err(x), Err(y)) if x.to_string() == y.to_string() => {}
                    (x, y) => failures.push(format!("{label}: {x:?} vs {y:?}")),
                }
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} mismatches:\n{}",
        failures.len(),
        failures[..failures.len().min(30)].join("\n")
    );
    (ok, windowed)
}

#[test]
fn se3_only_equals_se1_only() {
    let se1 = eph(&crate::ephe_dir(), EphemerisSource::Swiss);
    let se3 = eph(&crate::ephe_se3_dir(), EphemerisSource::Swiss);
    let jds = dates();
    let (ok, windowed) = assert_same(&se1, &se3, &jds, &BODIES, &Window::new());
    let total = BODIES.len() * flag_sets().len() * jds.len();
    assert!(
        windowed * 2 < total,
        "window covers {windowed} of {total} calcs"
    );
    for (body, n) in BODIES.iter().zip(&ok) {
        assert!(*n > 0, "{body:?}: no successful calc in the sweep");
    }
    // Swiss data actually came from the .se3 (no silent Moshier fallback).
    let jd = 2_451_545.0;
    for body in [Body::Mars, Body::Moon, Body::Chiron] {
        let r = se3
            .calc(jd, body, CalcFlags::SWIEPH | CalcFlags::SPEED)
            .expect("calc");
        assert!(
            r.flags_used.contains(CalcFlags::SWIEPH),
            "{body:?}: {:?}",
            r.flags_used
        );
    }
    for kind in [
        FileDataKind::Planet,
        FileDataKind::Moon,
        FileDataKind::MainAsteroid,
    ] {
        let fd = se3.file_data(kind, jd).expect("file data");
        assert!(
            fd.path.ends_with("sepl_18.se3"),
            "{kind:?}: {}",
            fd.path.display()
        );
    }
}

/// The Moon on the first day of a block comes from the previous block's
/// `.se3` (module docs, exception 1).
#[test]
fn se3_moon_first_day_uses_previous_block() {
    let se3 = eph(&crate::ephe_se3_dir(), EphemerisSource::Swiss);
    let t0 = 2_378_496.5; // 1800-01-01, start of sepl_18
    let fd = se3
        .file_data(FileDataKind::Moon, t0 + 0.5)
        .expect("file data");
    assert!(fd.path.ends_with("sepl_12.se3"), "{}", fd.path.display());
    let fd = se3
        .file_data(FileDataKind::Moon, t0 + 1.0)
        .expect("file data");
    assert!(fd.path.ends_with("sepl_18.se3"), "{}", fd.path.display());
}

/// Main asteroids load from the ephe path under every source; with only
/// `.se3` installed they come from `sepl*.se3`.
#[test]
fn se3_main_asteroids_under_moshier() {
    let se1 = eph(&crate::ephe_dir(), EphemerisSource::Moshier);
    let se3 = eph(&crate::ephe_se3_dir(), EphemerisSource::Moshier);
    let flags = CalcFlags::MOSEPH | CalcFlags::SPEED;
    for body in [Body::Chiron, Body::Pholus, Body::Ceres, Body::Vesta] {
        for jd in [2_305_447.5, 2_451_545.0, 2_600_000.0] {
            let x = se1.calc(jd, body, flags).expect("se1");
            let y = se3.calc(jd, body, flags).expect("se3");
            assert_eq!(
                x.data.map(f64::to_bits),
                y.data.map(f64::to_bits),
                "{body:?} {jd}"
            );
        }
    }
}

/// Chiron's data spans 675..4650 AD. Outside that its block's `.se3` lacks
/// it, and the result is the `.se1` install's error, not a neighbour file.
#[test]
fn se3_asteroid_out_of_range() {
    let se1 = eph(&crate::ephe_dir(), EphemerisSource::Swiss);
    let se3 = eph(&crate::ephe_se3_dir(), EphemerisSource::Swiss);
    let flags = CalcFlags::SWIEPH | CalcFlags::SPEED;
    for jd in [1_721_423.5, 1_900_000.0, 3_500_000.0] {
        let x = show(se1.calc(jd, Body::Chiron, flags));
        let y = show(se3.calc(jd, Body::Chiron, flags));
        assert!(y.is_err(), "Chiron jd={jd}: {y:?}");
        assert_eq!(format!("{x:?}"), format!("{y:?}"), "Chiron jd={jd}");
    }
    // The 1 AD block's .se3 exists and serves the planets.
    let fd = se3
        .file_data(FileDataKind::Planet, 1_721_423.5)
        .expect("file data");
    assert!(fd.path.ends_with("sepl_00.se3"), "{}", fd.path.display());
}

/// A mixed install prefers the `.se3` for its block and the `.se1` elsewhere;
/// results are unchanged either way.
#[test]
fn se3_mixed_install_prefers_se3_per_block() {
    let mixed = eph(
        &mixed_dir(&["sepl_18.se3", "sepl_24.se3"]),
        EphemerisSource::Swiss,
    );
    let se1 = eph(&crate::ephe_dir(), EphemerisSource::Swiss);
    let cases = [
        (
            2_378_496.5 + 10.0,
            "sepl_18.se3",
            "sepl_18.se3",
            "sepl_18.se3",
        ),
        (2_451_545.0, "sepl_18.se3", "sepl_18.se3", "sepl_18.se3"),
        (2_600_000.0, "sepl_24.se3", "sepl_24.se3", "sepl_24.se3"),
        (2_305_447.5, "sepl_12.se1", "semo_12.se1", "seas_12.se1"),
        (2_830_000.0, "sepl_30.se1", "semo_30.se1", "seas_30.se1"),
    ];
    for (jd, pl, mo, ast) in cases {
        for (kind, want) in [
            (FileDataKind::Planet, pl),
            (FileDataKind::Moon, mo),
            (FileDataKind::MainAsteroid, ast),
        ] {
            let fd = mixed.file_data(kind, jd).expect("file data");
            assert!(
                fd.path.ends_with(want),
                "{kind:?} jd={jd}: {}",
                fd.path.display()
            );
        }
    }
    // Boundaries into, between and out of the .se3 blocks.
    let starts: Vec<f64> = se1_planet_files()
        .iter()
        .filter(|f| {
            ["sepl_18.se1", "sepl_24.se1", "sepl_30.se1"]
                .iter()
                .any(|n| f.path().ends_with(n))
        })
        .map(|f| f.header().time_range.0)
        .collect();
    assert_eq!(starts.len(), 3);
    let jds: Vec<f64> = starts
        .iter()
        .flat_map(|&t| (-4..=8).map(move |k| t + 0.25 * f64::from(k)))
        .chain([2_305_447.5, 2_451_545.0, 2_600_000.0, 2_830_000.0])
        .collect();
    assert_same(&se1, &mixed, &jds, &BODIES, &Window::new());
}
