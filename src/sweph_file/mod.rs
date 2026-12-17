// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Ninth House Studios LLC

//! Swiss Ephemeris `.se1` / `.se3` binary file reader (the two share one layout).
//!
//! Low-level internals; exposed for golden tests and advanced use.

mod evaluate;
mod parse;
mod segment;
pub mod types;

pub use evaluate::evaluate_body;
pub(crate) use segment::segment_end;

use std::path::{Path, PathBuf};

use memmap2::Mmap;

use crate::error::Error;
use crate::types::Body;

pub use types::{
    AsteroidMeta, ByteOrder, FileHeader, FileType, PlanetFileData, SEI_FLG_HELIO, SEI_SUNBARY,
};

/// Where a [`SwissEphFile`]'s bytes live.
enum Source {
    /// An on-disk file, memory-mapped.
    Mapped(Mmap),
    /// Data compiled into the binary (`embedded-ephe`).
    #[cfg_attr(
        not(feature = "embedded-ephe"),
        expect(dead_code, reason = "constructed only with embedded-ephe")
    )]
    Static(&'static [u8]),
}

impl Source {
    fn bytes(&self) -> &[u8] {
        match self {
            Source::Mapped(m) => m,
            Source::Static(b) => b,
        }
    }
}

/// A parsed `.se1` / `.se3` ephemeris file, memory-mapped from disk or
/// compiled in.
pub struct SwissEphFile {
    path: PathBuf,
    source: Source,
    header: FileHeader,
    planets: Vec<PlanetFileData>,
    /// Start century of the nominal 600-year block this file is named for
    /// (C `swi_gen_filename`'s `icty`), for the century-named planet, moon and
    /// main-asteroid files. `None` for single-file bodies (numbered asteroids,
    /// planetary moons), which C serves from one file for all dates.
    nominal_block: Option<i32>,
}

impl SwissEphFile {
    /// Open and parse the `.se1` file at `path`, memory-mapping its contents.
    pub fn open(path: &Path) -> Result<Self, Error> {
        let file_type = detect_file_type(path)?;
        let file =
            std::fs::File::open(path).map_err(|_| Error::FileNotFound(path.to_path_buf()))?;
        // SAFETY: the caller must ensure the file is not truncated, replaced, or
        // modified by another process while this mapping is live. Ephemeris .se1
        // files are static data installed once and never mutated at runtime.
        let mmap = unsafe { Mmap::map(&file) }
            .map_err(|e| Error::FileFormat(format!("mmap failed: {e}")))?;
        Self::from_source(path.to_path_buf(), Source::Mapped(mmap), file_type)
    }

    /// Parse a file compiled into the binary. `name` is its file name
    /// (`sepl_18.se3`), which stands in for the path.
    #[cfg(feature = "embedded-ephe")]
    fn from_static(name: &str, bytes: &'static [u8]) -> Result<Self, Error> {
        let path = PathBuf::from(name);
        let file_type = detect_file_type(&path)?;
        Self::from_source(path, Source::Static(bytes), file_type)
    }

    fn from_source(path: PathBuf, source: Source, file_type: FileType) -> Result<Self, Error> {
        let (header, planets) = parse::parse_file(source.bytes(), file_type)?;
        // The file's midpoint lies well inside its nominal block: neighbouring
        // files overlap by days, while a block spans six centuries.
        let nominal_block = match file_type {
            FileType::Planet | FileType::Moon | FileType::MainAsteroid => {
                let (t0, t1) = header.time_range;
                Some(nominal_block(0.5 * (t0 + t1)))
            }
            FileType::Asteroid | FileType::PlanetaryMoon => None,
        };
        Ok(Self {
            path,
            source,
            header,
            planets,
            nominal_block,
        })
    }

    /// Return the file path this file was opened from (for an embedded file,
    /// its bare file name, e.g. `sepl_18.se3`).
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// Return the parsed file header.
    pub fn header(&self) -> &FileHeader {
        &self.header
    }

    /// Look up the per-body metadata for `body_id`, if present in this file.
    pub fn planet_data(&self, body_id: i32) -> Option<&PlanetFileData> {
        self.planets.iter().find(|p| p.body_id == body_id)
    }

    /// Return the per-body metadata for every body stored in this file.
    pub fn planets(&self) -> &[PlanetFileData] {
        &self.planets
    }

    /// Return the raw file bytes.
    pub fn bytes(&self) -> &[u8] {
        self.source.bytes()
    }

    /// True if this file is compiled into the binary rather than read from disk.
    pub fn is_embedded(&self) -> bool {
        matches!(self.source, Source::Static(_))
    }
}

fn detect_file_type(path: &Path) -> Result<FileType, Error> {
    let stem = path.file_stem().and_then(|s| s.to_str()).unwrap_or("");
    if stem.starts_with("sepl") {
        Ok(FileType::Planet)
    } else if stem.starts_with("semo") {
        Ok(FileType::Moon)
    } else if stem.starts_with("seas") {
        Ok(FileType::MainAsteroid)
    } else if stem.starts_with("sepm") {
        Ok(FileType::PlanetaryMoon)
    } else if (stem.starts_with("se") && stem.len() > 2 && stem.as_bytes()[2].is_ascii_digit())
        || (stem.starts_with('s') && stem.len() > 1 && stem.as_bytes()[1].is_ascii_digit())
    {
        Ok(FileType::Asteroid)
    } else {
        Err(Error::FileFormat(format!(
            "unrecognized SE1 file type: {}",
            path.display()
        )))
    }
}

/// Map public Body enum to the body ID used in SE1 file ipl[] arrays.
/// Returns None for bodies not stored in SE1 files (mean nodes, fictitious, etc.).
/// Note: Body::Sun and Body::Earth both map to 0 (the EMB entry in planet files).
pub fn body_file_id(body: Body) -> Option<i32> {
    match body {
        Body::Sun | Body::Earth => Some(0),
        Body::Moon => Some(1),
        Body::Mercury => Some(2),
        Body::Venus => Some(3),
        Body::Mars => Some(4),
        Body::Jupiter => Some(5),
        Body::Saturn => Some(6),
        Body::Uranus => Some(7),
        Body::Neptune => Some(8),
        Body::Pluto => Some(9),
        Body::Chiron => Some(12),
        Body::Pholus => Some(13),
        Body::Ceres => Some(14),
        Body::Pallas => Some(15),
        Body::Juno => Some(16),
        Body::Vesta => Some(17),
        Body::Asteroid(id) => Some(10000 + id.mpc_number()),
        Body::PlanetMoon(id) => Some(9000 + id.encoded()),
        _ => None,
    }
}

/// File-name stem of numbered asteroid `mpc`'s `.se1` file: `se00433`, `s123456`.
pub fn asteroid_file_stem(mpc: i32) -> String {
    if mpc > 99999 {
        format!("s{mpc:06}")
    } else {
        format!("se{mpc:05}")
    }
}

fn asteroid_file_candidates(dir: &Path, mpc: i32) -> [std::path::PathBuf; 4] {
    let base = asteroid_file_stem(mpc);
    let subdir = format!("ast{}", mpc / 1000);
    [
        dir.join(&subdir).join(format!("{base}.se1")),
        dir.join(&subdir).join(format!("{base}s.se1")),
        dir.join(format!("{base}.se1")),
        dir.join(format!("{base}s.se1")),
    ]
}

/// True if any candidate `.se1` file for numbered asteroid `mpc` exists under `dir`.
///
/// Lets a bulk caller (e.g. swetest's `-astpos`, which iterates every named
/// asteroid) pre-filter to only the numbers it can actually load, so eagerly
/// constructing the `Ephemeris` doesn't fail on the first absent file.
pub fn asteroid_file_exists(dir: &Path, mpc: i32) -> bool {
    asteroid_file_candidates(dir, mpc)
        .iter()
        .any(|p| p.exists())
}

/// Open the `.se1` file for numbered asteroid `mpc`, trying the standard and
/// short-name candidate paths under `dir` in order.
pub fn open_asteroid_file(dir: &Path, mpc: i32) -> Result<SwissEphFile, Error> {
    let candidates = asteroid_file_candidates(dir, mpc);
    for path in &candidates {
        match SwissEphFile::open(path) {
            Ok(f) => return Ok(f),
            Err(Error::FileNotFound(_)) => continue,
            Err(e) => return Err(e),
        }
    }
    Err(Error::FileNotFound(candidates[0].clone()))
}

/// Open the `.se1` file for planetary moon `raw_id`, trying the `sat/` subdirectory
/// then the flat directory, and verifying the file actually contains the requested body.
pub fn open_planet_moon_file(dir: &Path, raw_id: i32) -> Result<SwissEphFile, Error> {
    let primary = dir.join("sat").join(format!("sepm{raw_id}.se1"));
    match SwissEphFile::open(&primary) {
        Ok(f) => {
            if f.planet_data(raw_id).is_none() {
                return Err(Error::FileFormat(format!(
                    "sepm file does not contain body {raw_id}: {}",
                    primary.display()
                )));
            }
            return Ok(f);
        }
        Err(Error::FileNotFound(_)) => {}
        Err(e) => return Err(e),
    }
    let flat = dir.join(format!("sepm{raw_id}.se1"));
    match SwissEphFile::open(&flat) {
        Ok(f) => {
            if f.planet_data(raw_id).is_none() {
                return Err(Error::FileFormat(format!(
                    "sepm file does not contain body {raw_id}: {}",
                    flat.display()
                )));
            }
            Ok(f)
        }
        Err(Error::FileNotFound(_)) => Err(Error::FileNotFound(primary)),
        Err(e) => Err(e),
    }
}

/// Open the century-named ephemeris files in `dir` for one file family
/// (`prefix` = `sepl`, `semo` or `seas`), sorted ascending by each file's
/// `time_range.0`.
///
/// Every SE3 compressed file `sepl*.se3` is included too, whatever the
/// prefix: one `.se3` holds the planets, the Moon and (where available) the
/// main asteroids of its 600-year block, in the `.se1` binary layout, so it
/// serves all three families (C SE3 `sweph.c` ~2256). Where a block has both,
/// the `.se3` wins and that block's `.se1` is dropped. C SE3 refuses
/// `sepl`/`semo`/`seas` `.se1` files outright; mixed installs are deliberately
/// accepted here. A body absent from its block's `.se3` (an asteroid outside
/// its range) is then not available, as in C, rather than served by the
/// dropped `.se1` or a neighbour (swisseph-rs/220).
pub fn open_ephemeris_files(dir: &Path, prefix: &str) -> Result<Vec<SwissEphFile>, Error> {
    let mut se1 = Vec::new();
    let mut se3 = Vec::new();
    let entries = std::fs::read_dir(dir).map_err(|_| Error::FileNotFound(dir.to_path_buf()))?;
    for entry in entries {
        let entry = entry.map_err(|_| Error::FileNotFound(dir.to_path_buf()))?;
        let name = entry.file_name();
        let name_str = name.to_string_lossy();
        if name_str.starts_with(prefix) && name_str.ends_with(".se1") {
            se1.push(SwissEphFile::open(&entry.path())?);
        } else if name_str.starts_with("sepl") && name_str.ends_with(".se3") {
            se3.push(SwissEphFile::open(&entry.path())?);
        }
    }
    se1.retain(|f| !se3.iter().any(|g| g.nominal_block == f.nominal_block));
    let mut files = se1;
    files.append(&mut se3);
    files.sort_by(|a, b| {
        a.header()
            .time_range
            .0
            .partial_cmp(&b.header().time_range.0)
            .unwrap_or_else(|| panic!("time_range comparsion between files {} and {} failed. some ephemeris files are corrupted", a.path.display(), b.path.display()))
    });
    Ok(files)
}

/// The century-named files for one family (`prefix` = `sepl`, `semo` or
/// `seas`): those on disk in `dir` ([`open_ephemeris_files`]), then, with the
/// `embedded-ephe` feature, the compiled-in `sepl_12.se3` / `sepl_18.se3` for
/// every 600-year block that has no file of this family on disk.
///
/// C SE3 (`swi_fopen_embedded`, sweph.c ~2096/2159) falls back to the
/// built-in data only when the file it names is not found, and the built-ins
/// count as existing for the first-day rule; here they are simply in the list
/// [`find_file_for_jd`] chooses from. Per family, so a disk install of only
/// `sepl_18.se1` still gets the Moon of 1800-2400 from the embedded `.se3`.
/// Without the feature this is `open_ephemeris_files`, or empty for no `dir`.
pub fn ephemeris_files(dir: Option<&Path>, prefix: &str) -> Result<Vec<SwissEphFile>, Error> {
    #[cfg_attr(
        not(feature = "embedded-ephe"),
        expect(unused_mut, reason = "mutated only with embedded-ephe")
    )]
    let mut files = match dir {
        Some(dir) => open_ephemeris_files(dir, prefix)?,
        None => Vec::new(),
    };
    #[cfg(feature = "embedded-ephe")]
    {
        for (name, bytes) in swisseph_rs_se3_data::FILES {
            let f = SwissEphFile::from_static(name, bytes)?;
            if !files.iter().any(|g| g.nominal_block == f.nominal_block) {
                files.push(f);
            }
        }
        files.sort_by(|a, b| a.header().time_range.0.total_cmp(&b.header().time_range.0));
    }
    Ok(files)
}

/// Start century of the nominal 600-year file block containing `jd`: the
/// `icty` that C's `swi_gen_filename` (swephlib.c:3793) names a `sepl`/`semo`/
/// `seas` file by. Gregorian calendar from 1600 (jd 2305447.5), Julian before.
fn nominal_block(jd: f64) -> i32 {
    const NCTIES: i32 = 6;
    let cal = if jd >= 2_305_447.5 {
        crate::types::CalendarType::Gregorian
    } else {
        crate::types::CalendarType::Julian
    };
    let (year, _, _, _) = crate::date::revjul(jd, cal);
    let mut icty = year / 100;
    if year < 0 && year % 100 != 0 {
        icty -= 1;
    }
    // C's `%` truncates toward zero like Rust's, so the decrement loop matches.
    while icty % NCTIES != 0 {
        icty -= 1;
    }
    icty
}

/// File name C's `swi_gen_filename` (swephlib.c:3793) gives the planet
/// (`moon == false`, `sepl`) or Moon (`semo`) file for date `jd`:
/// `sepl_18.se1`, `seplm204.se1`.
pub fn century_file_name(jd: f64, moon: bool) -> String {
    let icty = nominal_block(jd);
    let prefix = if moon { "semo" } else { "sepl" };
    let sign = if icty < 0 { 'm' } else { '_' };
    format!("{prefix}{sign}{:02}.se1", icty.abs())
}

/// The file C's `sweph()` opens when choosing by date `t` (before checking
/// that it contains the evaluation date). For century-named files: the file
/// `swi_gen_filename(t)` names, except within the first day of that file
/// (`t < tfstart + 1`), which belongs to the previous file if it exists — the
/// 2.10.04 first-day rule (sweph.c:2401-2422, SE3 sweph.c:2149). Single-file
/// bodies: the file holding `body_id`.
///
/// Like C, a century file is chosen by name only: whether it holds `body_id`
/// is checked afterwards ([`find_file_for_jd`]). An `.se3` can lack a main
/// asteroid (Chiron outside 675..4650), and C then returns `NOT_AVAILABLE`
/// rather than look for the body in another block's file.
fn choose_file(files: &[SwissEphFile], body_id: i32, t: f64) -> Option<&SwissEphFile> {
    let in_block = |block: i32| files.iter().find(|f| f.nominal_block == Some(block));
    let first = files.iter().find(|f| f.planet_data(body_id).is_some())?;
    if first.nominal_block.is_none() {
        return Some(first);
    }
    let named = in_block(nominal_block(t))?;
    if t < named.header().time_range.0 + 1.0 {
        let prev_block = nominal_block(t - 1000.0);
        if Some(prev_block) != named.nominal_block
            && let Some(prev) = in_block(prev_block)
        {
            return Some(prev);
        }
    }
    Some(named)
}

fn file_covers(f: &SwissEphFile, body_id: i32, jd: f64) -> bool {
    let (t0, t1) = f.header().time_range;
    jd >= t0
        && jd <= t1
        && f.planet_data(body_id)
            .is_some_and(|pd| jd >= pd.tfstart && jd <= pd.tfend)
}

/// Select the ephemeris file for evaluating `body_id` at `jd` within a
/// calculation for date `jd_calc` — a pure port of C 2.10.04 `sweph()`'s file
/// selection (sweph.c:2321-2471).
///
/// The file is chosen by `tsel`: `jd_calc` when `jd` is within one day of it
/// (light-time-corrected epochs and SPEED3/speed stencil points of the same
/// call), else `jd` itself; see [`choose_file`] for the naming + first-day
/// rule. If that file does not contain `jd`, the choice is repeated by `jd`
/// itself (C's `goto reselect`). If no file is named for `tsel`, C returns
/// `NOT_AVAILABLE` without the reselect, and so does this (`None`).
///
/// C 2.10.04 keeps an open file only while `tsel` stays in the range a fresh
/// search would choose it for, so its file choice is history-independent and
/// this stateless function reproduces it exactly. Pass `jd_calc = jd` (which
/// reduces `tsel` to `jd`) in two cases: evaluations outside any `swe_calc`
/// call (C's `have_tjd_calc == FALSE`, e.g. a direct `swe_fixstar`), and
/// evaluations that are each their own C `swe_calc` (every `swe_calc_pctr` and
/// `swe_nod_aps` sample, sweph.c:8455, swecl.c:5286), where `tjd_calc` is the
/// sample's own date.
pub fn find_file_for_jd(
    files: &[SwissEphFile],
    body_id: i32,
    jd: f64,
    jd_calc: f64,
) -> Option<&SwissEphFile> {
    let tsel = if (jd - jd_calc).abs() <= 1.0 {
        jd_calc
    } else {
        jd
    };
    let f = choose_file(files, body_id, tsel)?;
    if file_covers(f, body_id, jd) {
        return Some(f);
    }
    // C checks the body only after the date: a file whose range holds `jd`
    // but which lacks the body is final (SE3 sweph.c:2267).
    let (t0, t1) = f.header().time_range;
    if jd >= t0 && jd <= t1 && f.planet_data(body_id).is_none() {
        return None;
    }
    if tsel != jd {
        let f = choose_file(files, body_id, jd)?;
        if file_covers(f, body_id, jd) {
            return Some(f);
        }
    }
    None
}

/// The error for a [`find_file_for_jd`] miss: `BeyondEphemerisLimits` with the
/// span of the loaded `files` that carry `body_id` (earliest `tfstart` to latest
/// `tfend`). `jd` may lie inside it (gaps; a file's lead-in before its named
/// block, which [`choose_file`] does not select). With no file
/// carrying the body, the range is `[0, 0]`.
pub(crate) fn beyond_files(files: &[SwissEphFile], body_id: i32, jd: f64) -> Error {
    let span = files
        .iter()
        .filter_map(|f| f.planet_data(body_id))
        .map(|pd| (pd.tfstart, pd.tfend))
        .reduce(|(a0, a1), (b0, b1)| (a0.min(b0), a1.max(b1)));
    let (start, end) = span.unwrap_or((0.0, 0.0));
    Error::BeyondEphemerisLimits {
        jd_tt: jd,
        start,
        end,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn _assert_send_sync() {
        fn assert_send<T: Send>() {}
        fn assert_sync<T: Sync>() {}
        assert_send::<SwissEphFile>();
        assert_sync::<SwissEphFile>();
    }

    fn ephe_dir() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("ephe")
    }

    /// 2400-01-01 0h Gregorian: nominal start of the `sepl_24` block.
    const JD_2400: f64 = 2_597_641.5;
    /// Earth-Moon barycenter, present in every `sepl` file.
    const EMB: i32 = 0;

    fn open_sepl(names: &[&str]) -> Option<Vec<SwissEphFile>> {
        names
            .iter()
            .map(|n| SwissEphFile::open(&ephe_dir().join(n)).ok())
            .collect()
    }

    /// C's `goto reselect` (sweph.c:2459): the file chosen by `tsel` (the calc
    /// date) does not contain `jd`, so the choice is repeated by `jd`. Real
    /// files overlap their neighbours, which makes this unreachable with a full
    /// install, so the coverage is doctored: `sepl_18` ends 5 days before its
    /// nominal block end, and `sepl_24` starts a day before its own (real files
    /// start exactly at the block start, so `jd` would fall in `sepl_24`'s first
    /// day and the first-day rule would pick `sepl_18` again).
    #[test]
    fn find_file_for_jd_reselects_by_jd() {
        let Some(mut files) = open_sepl(&["sepl_18.se1", "sepl_24.se1"]) else {
            return;
        };
        let cut = JD_2400 - 5.0;
        files[0].header.time_range.1 = cut;
        for p in &mut files[0].planets {
            p.tfend = cut;
        }
        let start = JD_2400 - 1.0;
        files[1].header.time_range.0 = start;
        for p in &mut files[1].planets {
            p.tfstart = start;
        }
        let jd_calc = JD_2400 - 0.4; // names sepl_18
        let jd = JD_2400 + 0.5; // within a day: tsel = jd_calc
        let chosen =
            find_file_for_jd(&files, EMB, jd, jd_calc).expect("reselect by jd finds sepl_24");
        assert_eq!(chosen.nominal_block, Some(24));
    }

    /// C returns `NOT_AVAILABLE` when the file named for `tsel` is not
    /// installed, even if an installed neighbour covers `jd` (sepl_18 runs ~10
    /// days past 2400-01-01): no reselect, no covering-file fallback.
    #[test]
    fn find_file_for_jd_missing_named_file_is_none() {
        let Some(files) = open_sepl(&["sepl_18.se1"]) else {
            return;
        };
        let jd = JD_2400 + 2.0;
        assert!(
            file_covers(&files[0], EMB, jd),
            "sepl_18 overlaps past 2400"
        );
        assert!(find_file_for_jd(&files, EMB, jd, jd).is_none());
    }

    #[test]
    fn asteroid_eros_se1() {
        let path = ephe_dir().join("ast0/se00433s.se1");
        if !path.exists() {
            return;
        }
        let f = SwissEphFile::open(&path).unwrap();
        assert_eq!(f.header().file_type, FileType::Asteroid);
        assert_eq!(f.planets()[0].body_id, 10433);
        assert_eq!(f.header().time_range, (2268922.5, 2488522.5));
        let meta = f.header().asteroid.as_ref().unwrap();
        assert_eq!(meta.h, 10.38);
        assert_eq!(meta.g, 0.15);
        assert_eq!(meta.name, "Eros");
        assert_eq!(f.path(), path);
    }

    #[test]
    fn asteroid_eris_6digit_se1() {
        let path = ephe_dir().join("ast136/s136199s.se1");
        if !path.exists() {
            return;
        }
        let f = SwissEphFile::open(&path).unwrap();
        assert_eq!(f.header().file_type, FileType::Asteroid);
        assert_eq!(f.planets()[0].body_id, 146199);
        let meta = f.header().asteroid.as_ref().unwrap();
        assert!(meta.name.contains("Eris"), "name was: {}", meta.name);
    }

    #[test]
    fn open_asteroid_file_eros() {
        let dir = ephe_dir();
        if !dir.join("ast0/se00433s.se1").exists() {
            return;
        }
        let f = open_asteroid_file(&dir, 433).unwrap();
        assert_eq!(f.planets()[0].body_id, 10433);
    }

    #[test]
    fn open_asteroid_file_missing() {
        let dir = ephe_dir();
        let result = open_asteroid_file(&dir, 99999);
        assert!(result.is_err());
    }

    #[test]
    fn detect_file_type_6digit() {
        let path = Path::new("/tmp/s136108s.se1");
        assert_eq!(detect_file_type(path).unwrap(), FileType::Asteroid);
    }

    #[test]
    fn ephemeris_new_with_asteroids() {
        let dir = ephe_dir();
        if !dir.join("ast0/se00433s.se1").exists() {
            return;
        }
        let config = crate::config::EphemerisConfig {
            ephe_path: Some(dir),
            asteroid_numbers: vec![433],
            ..Default::default()
        };
        let eph = crate::context::Ephemeris::new(config);
        assert!(eph.is_ok());
    }

    #[test]
    fn asteroid_quaoar_se1() {
        let path = ephe_dir().join("ast50/se50000s.se1");
        if !path.exists() {
            return;
        }
        let f = SwissEphFile::open(&path).unwrap();
        assert_eq!(f.header().file_type, FileType::Asteroid);
        assert_eq!(f.planets()[0].body_id, 60000);
        let meta = f.header().asteroid.as_ref().unwrap();
        assert!(meta.name.contains("Quaoar"), "name was: {}", meta.name);
    }

    #[test]
    fn ephemeris_calc_quaoar() {
        let dir = ephe_dir();
        if !dir.join("ast50/se50000s.se1").exists() {
            return;
        }
        let config = crate::config::EphemerisConfig {
            ephe_path: Some(dir),
            asteroid_numbers: vec![50000],
            ..Default::default()
        };
        let eph = crate::context::Ephemeris::new(config).unwrap();
        let body = crate::types::Body::Asteroid(crate::types::AsteroidId::new(50000).unwrap());
        let result = eph.calc_ut(2460000.5, body, crate::flags::CalcFlags::SPEED);
        assert!(result.is_ok(), "Quaoar calc failed: {:?}", result.err());
    }

    #[test]
    fn ephemeris_new_missing_asteroid_errors() {
        let dir = ephe_dir();
        let config = crate::config::EphemerisConfig {
            ephe_path: Some(dir),
            asteroid_numbers: vec![99999],
            ..Default::default()
        };
        let eph = crate::context::Ephemeris::new(config);
        assert!(eph.is_err());
    }

    #[test]
    fn ephemeris_new_asteroid_numbers_without_path_errors() {
        let config = crate::config::EphemerisConfig {
            asteroid_numbers: vec![433],
            ..Default::default()
        };
        let eph = crate::context::Ephemeris::new(config);
        assert!(eph.is_err());
    }

    #[test]
    fn detect_file_type_planet_moon() {
        let path = Path::new("/tmp/sepm9401.se1");
        assert_eq!(detect_file_type(path).unwrap(), FileType::PlanetaryMoon);
    }

    #[test]
    fn planet_moon_jupiter_cob() {
        let dir = ephe_dir();
        let path = dir.join("sat/sepm9599.se1");
        if !path.exists() {
            return;
        }
        let f = SwissEphFile::open(&path).unwrap();
        assert_eq!(f.header().file_type, FileType::PlanetaryMoon);
        assert_eq!(f.planets()[0].body_id, 9599);
        assert_eq!(f.header().time_range, (2378491.5, 2524591.5));
        assert_eq!(f.planets()[0].dseg, 4.0);
        assert_eq!(f.planets()[0].ncoe, 39);
        assert_eq!(f.planets()[0].rmax, 100.0 / 1_000_000.0);
        assert!(f.header().asteroid.is_none());
        assert_eq!(f.header().planet_moon_name.as_deref(), Some("Jupiter/COB"));
    }

    #[test]
    fn planet_moon_phobos() {
        let dir = ephe_dir();
        let path = dir.join("sat/sepm9401.se1");
        if !path.exists() {
            return;
        }
        let f = SwissEphFile::open(&path).unwrap();
        assert_eq!(f.header().file_type, FileType::PlanetaryMoon);
        assert_eq!(f.planets()[0].body_id, 9401);
        assert_eq!(f.header().time_range, (2415015.5, 2469075.5));
        assert_eq!(f.planets()[0].dseg, 1.0);
        assert_eq!(f.planets()[0].ncoe, 40);
        // Mars-moon fine-scale: raw 10000 / 1e6
        assert_eq!(f.planets()[0].rmax, 10000.0 / 1_000_000.0);
    }

    #[test]
    fn planet_moon_io() {
        let dir = ephe_dir();
        let path = dir.join("sat/sepm9501.se1");
        if !path.exists() {
            return;
        }
        let f = SwissEphFile::open(&path).unwrap();
        assert_eq!(f.header().file_type, FileType::PlanetaryMoon);
        assert_eq!(f.planets()[0].body_id, 9501);
        // Ordinary branch: raw 10 / 1e3
        assert_eq!(f.planets()[0].rmax, 10.0 / 1000.0);
    }

    #[test]
    fn open_planet_moon_file_via_sat_subdir() {
        let dir = ephe_dir();
        if !dir.join("sat/sepm9599.se1").exists() {
            return;
        }
        let f = open_planet_moon_file(&dir, 9599).unwrap();
        assert_eq!(f.planets()[0].body_id, 9599);
    }

    #[test]
    fn open_planet_moon_file_missing() {
        let dir = ephe_dir();
        let result = open_planet_moon_file(&dir, 9098);
        assert!(matches!(result, Err(Error::FileNotFound(_))));
    }

    #[test]
    fn ephemeris_new_with_planet_moons() {
        let dir = ephe_dir();
        if !dir.join("sat/sepm9599.se1").exists() {
            return;
        }
        let config = crate::config::EphemerisConfig {
            ephe_path: Some(dir),
            planet_moon_numbers: vec![9599, 9401],
            ..Default::default()
        };
        let eph = crate::context::Ephemeris::new(config);
        assert!(eph.is_ok());
    }

    #[test]
    fn ephemeris_new_planet_moon_missing_file_errors() {
        let dir = ephe_dir();
        let config = crate::config::EphemerisConfig {
            ephe_path: Some(dir),
            planet_moon_numbers: vec![9098],
            ..Default::default()
        };
        let eph = crate::context::Ephemeris::new(config);
        assert!(matches!(eph, Err(Error::FileNotFound(_))));
    }

    #[test]
    fn ephemeris_new_planet_moon_invalid_range_errors() {
        let dir = ephe_dir();
        let config = crate::config::EphemerisConfig {
            ephe_path: Some(dir),
            planet_moon_numbers: vec![12345],
            ..Default::default()
        };
        let eph = crate::context::Ephemeris::new(config);
        assert!(matches!(eph, Err(Error::InvalidBody(12345))));
    }

    #[test]
    fn ephemeris_new_planet_moon_without_path_errors() {
        let config = crate::config::EphemerisConfig {
            planet_moon_numbers: vec![9599],
            ..Default::default()
        };
        let eph = crate::context::Ephemeris::new(config);
        assert!(eph.is_err());
    }
}
