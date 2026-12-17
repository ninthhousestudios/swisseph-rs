use serde::Deserialize;
use swisseph::eclipse::{EclipseHow, EclipseWhere, SolarEclipseGlobal, SolarEclipseLocal};
use swisseph::{Body, CalcFlags, EclipseFlags, Ephemeris, EphemerisConfig, EphemerisSource};

#[derive(Deserialize)]
struct SolWhereCase {
    tjd_ut: f64,
    nonut: bool,
    retval: i32,
    geopos: [f64; 10],
    attr: [f64; 11],
    dcore: [f64; 7],
}

#[derive(Deserialize)]
struct SolHowCase {
    tjd_ut: f64,
    geopos: [f64; 3],
    retval: i32,
    attr: [f64; 11],
}

#[derive(Deserialize)]
struct SolWhenGlobCase {
    tjd_start: f64,
    backward: bool,
    retval: i32,
    tret: [f64; 10],
}

#[derive(Deserialize)]
struct SolWhenLocCase {
    geopos: [f64; 3],
    tjd_start: f64,
    backward: bool,
    retval: i32,
    tret: [f64; 10],
    attr: [f64; 11],
}

#[derive(Deserialize)]
struct LunHowCase {
    tjd_ut: f64,
    geopos: [f64; 3],
    retval: i32,
    attr: [f64; 11],
}

#[derive(Deserialize)]
struct LunWhenCase {
    tjd_start: f64,
    backward: bool,
    retval: i32,
    tret: [f64; 8],
}

#[derive(Deserialize)]
struct LunWhenLocCase {
    geopos: [f64; 3],
    tjd_start: f64,
    backward: bool,
    retval: i32,
    tret: [f64; 10],
    attr: [f64; 11],
}

#[derive(Deserialize)]
struct OccWhereCase {
    tjd_ut: f64,
    ipl: i32,
    starname: Option<String>,
    retval: i32,
    geopos: [f64; 10],
    dcore: [f64; 7],
}

#[derive(Deserialize)]
struct OccWhenGlobCase {
    tjd_start: f64,
    ipl: i32,
    starname: Option<String>,
    backward: bool,
    retval: i32,
    tret: [f64; 10],
}

#[derive(Deserialize)]
struct OccWhenLocCase {
    geopos: [f64; 3],
    tjd_start: f64,
    ipl: i32,
    starname: Option<String>,
    backward: bool,
    retval: i32,
    tret: [f64; 10],
    attr: [f64; 11],
}

#[derive(Deserialize)]
struct OccWhenGlobIfltypeCase {
    tjd_start: f64,
    ipl: i32,
    starname: Option<String>,
    ifltype: i32,
    retval: i32,
    tret: [f64; 10],
}

#[derive(Deserialize)]
struct SolGlobIfltypeCase {
    tjd_start: f64,
    ifltype: i32,
    backward: bool,
    retval: i32,
    tret: [f64; 10],
}

#[derive(Deserialize)]
struct SolHowAt {
    geopos: [f64; 3],
    retval: i32,
    attr: [f64; 11],
}

/// Local circumstances at the maximum `tjd_ut` of a `sol_glob_ifltype` search: `where_*` from
/// `swe_sol_eclipse_where`, `how` from `swe_sol_eclipse_how` at the place found and 2.7° north
/// of it, `loc_*` from `swe_sol_eclipse_when_loc` started 10 days earlier at the place.
#[derive(Deserialize)]
struct SolAtMaxCase {
    tjd_ut: f64,
    where_retval: i32,
    geopos: [f64; 2],
    where_attr: [f64; 11],
    dcore: [f64; 7],
    how: Vec<SolHowAt>,
    loc_retval: i32,
    loc_tret: [f64; 10],
    loc_attr: [f64; 11],
}

/// `swe_lun_occult_where` at the maximum `tjd_ut` of a forward `swe_lun_occult_when_glob`
/// search from `tjd_start`.
#[derive(Deserialize)]
struct OccAtMaxCase {
    tjd_start: f64,
    ipl: i32,
    starname: Option<String>,
    glob_retval: i32,
    tjd_ut: f64,
    retval: i32,
    geopos: [f64; 10],
    dcore: [f64; 7],
}

#[derive(Deserialize)]
struct GoldenData {
    sol_where: Vec<SolWhereCase>,
    sol_how: Vec<SolHowCase>,
    sol_when_glob: Vec<SolWhenGlobCase>,
    sol_when_loc: Vec<SolWhenLocCase>,
    lun_how: Vec<LunHowCase>,
    lun_when: Vec<LunWhenCase>,
    lun_when_loc: Vec<LunWhenLocCase>,
    occ_where: Vec<OccWhereCase>,
    occ_when_glob: Vec<OccWhenGlobCase>,
    occ_when_loc: Vec<OccWhenLocCase>,
    occ_when_glob_ifltype: Vec<OccWhenGlobIfltypeCase>,
    occ_where_asteroid: Vec<OccWhereCase>,
    sol_glob_ifltype: Vec<SolGlobIfltypeCase>,
    sol_at_max: Vec<SolAtMaxCase>,
    occ_at_max: Vec<OccAtMaxCase>,
}

/// Split generator (swisseph-rs/240): every section runs the same cases with Moshier
/// (`eclipse.json`, se2) and with the Swiss files (`eclipse_files.json`, its
/// `golden-oracle-files` oracle, swisseph-rs/234). `occ_where_asteroid`, `sol_glob_ifltype`,
/// `sol_at_max`, `occ_at_max` and some `occ_when_glob_ifltype` cases are files-only.
fn load() -> GoldenData {
    crate::load_json("eclipse.json")
}

fn load_files() -> GoldenData {
    crate::load_json("eclipse_files.json")
}

/// Swiss ephemeris for the files half (`golden-oracle-files` oracle), with the fixed-star
/// catalog and Eros.
fn make_eph_files() -> Ephemeris {
    Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        asteroid_numbers: vec![433],
        ..crate::files_config("eclipse")
    })
    .unwrap()
}

/// Moshier ephemeris for the se2 half (`se2_config()`).
fn make_eph_moshier() -> Ephemeris {
    Ephemeris::new(crate::se2_config()).unwrap()
}

/// One test per half and section: `<section>` (Moshier, se2) and `<section>_files` (Swiss).
macro_rules! both_halves {
    ($($name:ident, $files:ident, $cases:ident, $moshier_eph:expr;)*) => {$(
        #[test]
        fn $name() {
            $cases(&load(), &$moshier_eph, CalcFlags::MOSEPH);
        }

        #[test]
        fn $files() {
            let data = load_files();
            assert!(!data.$name.is_empty(), "eclipse_files.json: empty {}", stringify!($name));
            $cases(&data, &make_eph_files(), CalcFlags::SWIEPH);
        }
    )*};
}

both_halves! {
    sol_where, sol_where_files, sol_where_cases, make_eph_moshier();
    sol_how, sol_how_files, sol_how_cases, make_eph_moshier();
    sol_when_glob, sol_when_glob_files, sol_when_glob_cases, make_eph_moshier();
    sol_when_loc, sol_when_loc_files, sol_when_loc_cases, make_eph_moshier();
    lun_how, lun_how_files, lun_how_cases, make_eph_moshier();
    lun_when, lun_when_files, lun_when_cases, make_eph_moshier();
    lun_when_loc, lun_when_loc_files, lun_when_loc_cases, make_eph_moshier();
    occ_where, occ_where_files, occ_where_cases, make_eph();
    occ_when_glob, occ_when_glob_files, occ_when_glob_cases, make_eph();
    occ_when_glob_ifltype, occ_when_glob_ifltype_files, occ_when_glob_ifltype_cases, make_eph();
    occ_when_loc, occ_when_loc_files, occ_when_loc_cases, make_eph();
}

/// Ephemeris with `ephe_path` set (unlike this file's other tests' `se2_config()`) so the
/// occ_where/occ_when_glob Aldebaran cases can load the fixed-star catalog (same setup as
/// `tests/golden/fixstar.rs`).
fn make_eph() -> Ephemeris {
    let config = EphemerisConfig {
        ephe_path: Some(crate::ephe_dir()),
        ..crate::se2_config()
    };
    Ephemeris::new(config).unwrap()
}

/// `swe_sol_eclipse_where` (`Ephemeris::sol_eclipse_where`): shadow-cone geometry only. C's
/// `attr[]` beyond index 3 (`dcore[0]`, core shadow diameter) comes from `eclipse_how`, which is
/// a later task (RSE 6, swisseph-rs/73) -- not asserted here.
///
/// `dcore[1..6]` (penumbra diameter, shadow-axis distance, fundamental-plane diameters, cone
/// half-angle cosines) come from `swi_test_eclipse_where_dcore`, a non-static test-only hook
/// added to `../swisseph/swecl.c` (see `tests/c-gen/gen_eclipse.c`) -- C's public
/// `swe_sol_eclipse_where` never exposes these beyond `dcore[0]`, so they have no other oracle
/// (Codex review, swisseph-rs/72).
fn sol_where_cases(data: &GoldenData, ephe: &Ephemeris, eflag: CalcFlags) {
    for (i, c) in data.sol_where.iter().enumerate() {
        let label = format!("sol_where[{i}][tjd_ut={},nonut={}]", c.tjd_ut, c.nonut);
        let ifl = eflag
            | if c.nonut {
                CalcFlags::NONUT
            } else {
                CalcFlags::empty()
            };
        let result = ephe
            .sol_eclipse_where(c.tjd_ut, ifl)
            .unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));

        assert_where(&label, c.retval, &c.geopos, &c.dcore, &result, 1e-7);
        super::assert_f64_eps(
            &format!("{label}.core_diameter_km"),
            c.attr[3],
            result.core_diameter_km,
            1e-7,
        );
    }
}

fn assert_sol_how(label: &str, retval: i32, attr: &[f64; 11], result: &EclipseHow) {
    assert_eq!(
        retval,
        result.flags.bits() as i32,
        "{label}: retval mismatch (expected {:#x}, got {:#x})",
        retval,
        result.flags.bits()
    );
    super::assert_f64_eps(
        &format!("{label}.magnitude"),
        attr[0],
        result.magnitude,
        1e-7,
    );
    super::assert_f64_eps(
        &format!("{label}.diameter_ratio"),
        attr[1],
        result.diameter_ratio,
        1e-7,
    );
    super::assert_f64_eps(
        &format!("{label}.obscuration"),
        attr[2],
        result.obscuration,
        1e-7,
    );
    super::assert_f64_eps(
        &format!("{label}.core_diameter_km"),
        attr[3],
        result.core_diameter_km,
        1e-7,
    );
    super::assert_f64_eps(&format!("{label}.azimuth"), attr[4], result.azimuth, 1e-7);
    super::assert_f64_eps(
        &format!("{label}.true_altitude"),
        attr[5],
        result.true_altitude,
        1e-7,
    );
    super::assert_f64_eps(
        &format!("{label}.apparent_altitude"),
        attr[6],
        result.apparent_altitude,
        1e-7,
    );
    super::assert_f64_eps(
        &format!("{label}.elongation"),
        attr[7],
        result.elongation,
        1e-7,
    );
    super::assert_f64_eps(
        &format!("{label}.nasa_magnitude"),
        attr[8],
        result.nasa_magnitude,
        1e-7,
    );
    super::assert_f64_eps(
        &format!("{label}.saros_series"),
        attr[9],
        result.saros_series,
        1e-7,
    );
    super::assert_f64_eps(
        &format!("{label}.saros_member"),
        attr[10],
        result.saros_member,
        1e-7,
    );
}

/// `swe_sol_eclipse_how` (`Ephemeris::sol_eclipse_how`): local circumstances (magnitude,
/// obscuration, contact geometry, az/alt, NASA magnitude, Saros series/member) at an observer.
/// Same epochs as `sol_where` (incl. the no-eclipse epoch, exercising the horizon-visibility /
/// "no eclipse here" clearing path) crossed with a near-central and an off-track observer.
fn sol_how_cases(data: &GoldenData, ephe: &Ephemeris, eflag: CalcFlags) {
    for (i, c) in data.sol_how.iter().enumerate() {
        let label = format!("sol_how[{i}][tjd_ut={},geopos={:?}]", c.tjd_ut, c.geopos);
        let result = ephe
            .sol_eclipse_how(c.tjd_ut, eflag, c.geopos)
            .unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));

        assert_sol_how(&label, c.retval, &c.attr, &result);
    }
}

fn assert_sol_glob(label: &str, retval: i32, tret: &[f64; 10], result: &SolarEclipseGlobal) {
    assert_eq!(
        retval,
        result.flags.bits() as i32,
        "{label}: retval mismatch (expected {:#x}, got {:#x})",
        retval,
        result.flags.bits()
    );
    super::assert_f64_eps(
        &format!("{label}.tret[0] (time_maximum)"),
        tret[0],
        result.time_maximum,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.tret[1] (time_ra_conjunction)"),
        tret[1],
        result.time_ra_conjunction,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.tret[2] (time_begin)"),
        tret[2],
        result.time_begin,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.tret[3] (time_end)"),
        tret[3],
        result.time_end,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.tret[4] (time_totality_begin)"),
        tret[4],
        result.time_totality_begin,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.tret[5] (time_totality_end)"),
        tret[5],
        result.time_totality_end,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.tret[6] (time_centerline_begin)"),
        tret[6],
        result.time_centerline_begin,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.tret[7] (time_centerline_end)"),
        tret[7],
        result.time_centerline_end,
        1e-5,
    );
}

/// `swe_sol_eclipse_when_glob` (`Ephemeris::sol_eclipse_when_glob`): global next/previous solar
/// eclipse search. `ifltype` fixed at "all types" (0) per the golden-data generator; `tjd_start`
/// x `backward` battery exercises both search directions from two epochs, landing on a mix of
/// total/annular/partial-noncentral eclipses.
fn sol_when_glob_cases(data: &GoldenData, ephe: &Ephemeris, eflag: CalcFlags) {
    for (i, c) in data.sol_when_glob.iter().enumerate() {
        let label = format!(
            "sol_when_glob[{i}][tjd_start={},backward={}]",
            c.tjd_start, c.backward
        );
        let result = ephe
            .sol_eclipse_when_glob(c.tjd_start, eflag, EclipseFlags::empty(), c.backward)
            .unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));

        assert_sol_glob(&label, c.retval, &c.tret, &result);
    }
}

fn assert_sol_loc(
    label: &str,
    retval: i32,
    tret: &[f64; 10],
    attr: &[f64; 11],
    result: &SolarEclipseLocal,
) {
    assert_eq!(
        retval,
        result.flags.bits() as i32,
        "{label}: retval mismatch (expected {:#x}, got {:#x})",
        retval,
        result.flags.bits()
    );
    super::assert_f64_eps(
        &format!("{label}.tret[0] (time_maximum)"),
        tret[0],
        result.time_maximum,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.tret[1] (time_first_contact)"),
        tret[1],
        result.time_first_contact,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.tret[2] (time_second_contact)"),
        tret[2],
        result.time_second_contact,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.tret[3] (time_third_contact)"),
        tret[3],
        result.time_third_contact,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.tret[4] (time_fourth_contact)"),
        tret[4],
        result.time_fourth_contact,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.tret[5] (time_sunrise)"),
        tret[5],
        result.time_sunrise,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.tret[6] (time_sunset)"),
        tret[6],
        result.time_sunset,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.attr.magnitude"),
        attr[0],
        result.attr.magnitude,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.attr.diameter_ratio"),
        attr[1],
        result.attr.diameter_ratio,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.attr.obscuration"),
        attr[2],
        result.attr.obscuration,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.attr.core_diameter_km"),
        attr[3],
        result.attr.core_diameter_km,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.attr.azimuth"),
        attr[4],
        result.attr.azimuth,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.attr.true_altitude"),
        attr[5],
        result.attr.true_altitude,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.attr.apparent_altitude"),
        attr[6],
        result.attr.apparent_altitude,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.attr.elongation"),
        attr[7],
        result.attr.elongation,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.attr.nasa_magnitude"),
        attr[8],
        result.attr.nasa_magnitude,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.attr.saros_series"),
        attr[9],
        result.attr.saros_series,
        1e-5,
    );
    super::assert_f64_eps(
        &format!("{label}.attr.saros_member"),
        attr[10],
        result.attr.saros_member,
        1e-5,
    );
}

/// `swe_sol_eclipse_when_loc` (`Ephemeris::sol_eclipse_when_loc`): local next/previous solar
/// eclipse search, visible-from-`geopos` (topocentric, unlike `sol_when_glob`'s geocentric
/// search). `tret[]` index semantics differ from `sol_when_glob`'s: `tret[1]/[4]` = 1st/4th
/// (penumbra) contact, `tret[2]/[3]` = 2nd/3rd (umbra) contact -- see `SolarEclipseLocal`'s doc
/// comments. Two observers (near-central for the sol_where set; Chile, near the 2019/2020
/// tracks) x 2 start epochs x 2 search directions.
fn sol_when_loc_cases(data: &GoldenData, ephe: &Ephemeris, eflag: CalcFlags) {
    for (i, c) in data.sol_when_loc.iter().enumerate() {
        let label = format!(
            "sol_when_loc[{i}][geopos={:?},tjd_start={},backward={}]",
            c.geopos, c.tjd_start, c.backward
        );
        let result = ephe
            .sol_eclipse_when_loc(c.tjd_start, eflag, c.geopos, c.backward)
            .unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));

        assert_sol_loc(&label, c.retval, &c.tret, &c.attr, &result);
    }
}

/// `swe_lun_eclipse_how` (`Ephemeris::lun_eclipse_how`): geocentric shadow-cone geometry plus the
/// Moon's azimuth/altitude at a single observer (Zurich). Three epochs: a total eclipse visible
/// from Zurich, a total eclipse geocentrically but with the Moon below Zurich's horizon
/// (exercises the horizon-visibility "no eclipse here" clearing path -- `retval == 0` while
/// `umbral_magnitude`/`saros_*` stay populated from the geocentric geometry), and a small partial
/// eclipse.
fn lun_how_cases(data: &GoldenData, ephe: &Ephemeris, eflag: CalcFlags) {
    for (i, c) in data.lun_how.iter().enumerate() {
        let label = format!("lun_how[{i}][tjd_ut={},geopos={:?}]", c.tjd_ut, c.geopos);
        let result = ephe
            .lun_eclipse_how(c.tjd_ut, eflag, c.geopos)
            .unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));

        assert_eq!(
            c.retval,
            result.flags.bits() as i32,
            "{label}: retval mismatch (expected {:#x}, got {:#x})",
            c.retval,
            result.flags.bits()
        );
        super::assert_f64_eps(
            &format!("{label}.attr[0] (umbral_magnitude)"),
            c.attr[0],
            result.umbral_magnitude,
            1e-7,
        );
        super::assert_f64_eps(
            &format!("{label}.attr[1] (penumbral_magnitude)"),
            c.attr[1],
            result.penumbral_magnitude,
            1e-7,
        );
        super::assert_f64_eps(
            &format!("{label}.attr[4] (azimuth)"),
            c.attr[4],
            result.azimuth,
            1e-7,
        );
        super::assert_f64_eps(
            &format!("{label}.attr[5] (true_altitude)"),
            c.attr[5],
            result.true_altitude,
            1e-7,
        );
        super::assert_f64_eps(
            &format!("{label}.attr[6] (apparent_altitude)"),
            c.attr[6],
            result.apparent_altitude,
            1e-7,
        );
        super::assert_f64_eps(
            &format!("{label}.attr[7] (distance_from_opposition)"),
            c.attr[7],
            result.distance_from_opposition,
            1e-7,
        );
        super::assert_f64_eps(
            &format!("{label}.attr[8] (umbral_magnitude duplicate)"),
            c.attr[8],
            result.umbral_magnitude,
            1e-7,
        );
        super::assert_f64_eps(
            &format!("{label}.attr[9] (saros_series)"),
            c.attr[9],
            result.saros_series,
            1e-7,
        );
        super::assert_f64_eps(
            &format!("{label}.attr[10] (saros_member)"),
            c.attr[10],
            result.saros_member,
            1e-7,
        );
    }
}

/// `swe_lun_eclipse_when` (`Ephemeris::lun_eclipse_when`): global next/previous lunar eclipse
/// search, purely geocentric. `ifltype` fixed at "all types" (0) per the golden-data generator;
/// `tjd_start` x `backward` battery lands on a mix of total/partial/penumbral eclipses (incl. a
/// partial-only case where `tret[4]`/`tret[5]` (totality) stay `0.0`, and a penumbral-only case
/// where `tret[2..=5]` all stay `0.0`).
fn lun_when_cases(data: &GoldenData, ephe: &Ephemeris, eflag: CalcFlags) {
    for (i, c) in data.lun_when.iter().enumerate() {
        let label = format!(
            "lun_when[{i}][tjd_start={},backward={}]",
            c.tjd_start, c.backward
        );
        let result = ephe
            .lun_eclipse_when(c.tjd_start, eflag, EclipseFlags::empty(), c.backward)
            .unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));

        assert_eq!(
            c.retval,
            result.flags.bits() as i32,
            "{label}: retval mismatch (expected {:#x}, got {:#x})",
            c.retval,
            result.flags.bits()
        );
        super::assert_f64_eps(
            &format!("{label}.tret[0] (time_maximum)"),
            c.tret[0],
            result.time_maximum,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[2] (time_partial_begin)"),
            c.tret[2],
            result.time_partial_begin,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[3] (time_partial_end)"),
            c.tret[3],
            result.time_partial_end,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[4] (time_totality_begin)"),
            c.tret[4],
            result.time_totality_begin,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[5] (time_totality_end)"),
            c.tret[5],
            result.time_totality_end,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[6] (time_penumbral_begin)"),
            c.tret[6],
            result.time_penumbral_begin,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[7] (time_penumbral_end)"),
            c.tret[7],
            result.time_penumbral_end,
            1e-5,
        );
    }
}

/// `swe_lun_eclipse_when_loc` (`Ephemeris::lun_eclipse_when_loc`): local next/previous lunar
/// eclipse search, visible-from-`geopos`, with moonrise/moonset clipping. Same `tret[]` index
/// semantics as `lun_when` (unlike solar's differing global/local layouts), plus `tret[8]`/
/// `tret[9]` for moonrise/moonset.
fn lun_when_loc_cases(data: &GoldenData, ephe: &Ephemeris, eflag: CalcFlags) {
    for (i, c) in data.lun_when_loc.iter().enumerate() {
        let label = format!(
            "lun_when_loc[{i}][geopos={:?},tjd_start={},backward={}]",
            c.geopos, c.tjd_start, c.backward
        );
        let result = ephe
            .lun_eclipse_when_loc(c.tjd_start, eflag, c.geopos, c.backward)
            .unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));

        assert_eq!(
            c.retval,
            result.flags.bits() as i32,
            "{label}: retval mismatch (expected {:#x}, got {:#x})",
            c.retval,
            result.flags.bits()
        );
        super::assert_f64_eps(
            &format!("{label}.tret[0] (time_maximum)"),
            c.tret[0],
            result.time_maximum,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[2] (time_partial_begin)"),
            c.tret[2],
            result.time_partial_begin,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[3] (time_partial_end)"),
            c.tret[3],
            result.time_partial_end,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[4] (time_totality_begin)"),
            c.tret[4],
            result.time_totality_begin,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[5] (time_totality_end)"),
            c.tret[5],
            result.time_totality_end,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[6] (time_penumbral_begin)"),
            c.tret[6],
            result.time_penumbral_begin,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[7] (time_penumbral_end)"),
            c.tret[7],
            result.time_penumbral_end,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[8] (time_moonrise)"),
            c.tret[8],
            result.time_moonrise,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[9] (time_moonset)"),
            c.tret[9],
            result.time_moonset,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.attr[0] (umbral_magnitude)"),
            c.attr[0],
            result.attr.umbral_magnitude,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.attr[1] (penumbral_magnitude)"),
            c.attr[1],
            result.attr.penumbral_magnitude,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.attr[4] (azimuth)"),
            c.attr[4],
            result.attr.azimuth,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.attr[5] (true_altitude)"),
            c.attr[5],
            result.attr.true_altitude,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.attr[6] (apparent_altitude)"),
            c.attr[6],
            result.attr.apparent_altitude,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.attr[7] (distance_from_opposition)"),
            c.attr[7],
            result.attr.distance_from_opposition,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.attr[9] (saros_series)"),
            c.attr[9],
            result.attr.saros_series,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.attr[10] (saros_member)"),
            c.attr[10],
            result.attr.saros_member,
            1e-5,
        );
    }
}

fn assert_where(
    label: &str,
    retval: i32,
    geopos: &[f64],
    dcore: &[f64; 7],
    result: &EclipseWhere,
    geo_eps: f64,
) {
    assert_eq!(
        retval,
        result.flags.bits() as i32,
        "{label}: retval mismatch (expected {:#x}, got {:#x})",
        retval,
        result.flags.bits()
    );
    super::assert_f64_eps(
        &format!("{label}.central_longitude"),
        geopos[0],
        result.central_longitude,
        geo_eps,
    );
    super::assert_f64_eps(
        &format!("{label}.central_latitude"),
        geopos[1],
        result.central_latitude,
        geo_eps,
    );
    super::assert_f64_eps(
        &format!("{label}.core_diameter_km (dcore[0])"),
        dcore[0],
        result.core_diameter_km,
        1e-7,
    );
    super::assert_f64_eps(
        &format!("{label}.penumbra_diameter_km"),
        dcore[1],
        result.penumbra_diameter_km,
        1e-7,
    );
    super::assert_f64_eps(
        &format!("{label}.shadow_axis_distance_km"),
        dcore[2],
        result.shadow_axis_distance_km,
        1e-2,
    );
    super::assert_f64_eps(
        &format!("{label}.umbra_diameter_fundamental_km"),
        dcore[3],
        result.umbra_diameter_fundamental_km,
        1e-2,
    );
    super::assert_f64_eps(
        &format!("{label}.penumbra_diameter_fundamental_km"),
        dcore[4],
        result.penumbra_diameter_fundamental_km,
        1e-2,
    );
    super::assert_f64_eps(
        &format!("{label}.cos_umbra_half_angle"),
        dcore[5],
        result.cos_umbra_half_angle,
        1e-7,
    );
    super::assert_f64_eps(
        &format!("{label}.cos_penumbra_half_angle"),
        dcore[6],
        result.cos_penumbra_half_angle,
        1e-7,
    );
}

/// `swe_lun_occult_where` (`Ephemeris::lun_occult_where`): shadow-cone geometry for two planets
/// (Venus, Mars), one fixed star (Aldebaran, via `starname`; `ipl` is then just C's `-1` sentinel,
/// translated verbatim through `Body::try_from` -- unused once `starname` is set), and
/// numbered-asteroid Pluto (`SE_AST_OFFSET + 134340` -> `Body::Asteroid`), which
/// `lun_occult_where` aliases to `Body::Pluto`; the golden value is C's own aliased-to-Pluto
/// result, so a broken alias fails here (loudly, since MOSEPH has no bare-asteroid ephemeris).
/// `dcore[1..6]` come from the same `swi_test_eclipse_where_dcore` test-only hook `sol_where`
/// uses (generic over `ipl`/`starname` already).
fn occ_where_cases(data: &GoldenData, ephe: &Ephemeris, eflag: CalcFlags) {
    for (i, c) in data.occ_where.iter().enumerate() {
        let label = format!(
            "occ_where[{i}][tjd_ut={},ipl={},starname={:?}]",
            c.tjd_ut, c.ipl, c.starname
        );
        let body = Body::try_from(c.ipl).unwrap();
        let result = ephe
            .lun_occult_where(c.tjd_ut, body, c.starname.as_deref(), eflag)
            .unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));

        assert_where(&label, c.retval, &c.geopos, &c.dcore, &result, 1e-7);
    }
}

/// `swe_lun_occult_when_glob` (`Ephemeris::lun_occult_when_glob`): global occultation search for
/// the same four occulted bodies as `occ_where`, `ifltype = 0` (all types valid for the occulted
/// body), both search directions.
fn occ_when_glob_cases(data: &GoldenData, ephe: &Ephemeris, eflag: CalcFlags) {
    for (i, c) in data.occ_when_glob.iter().enumerate() {
        let label = format!(
            "occ_when_glob[{i}][tjd_start={},ipl={},starname={:?},backward={}]",
            c.tjd_start, c.ipl, c.starname, c.backward
        );
        let body = Body::try_from(c.ipl).unwrap();
        let result = ephe
            .lun_occult_when_glob(
                c.tjd_start,
                body,
                c.starname.as_deref(),
                eflag,
                EclipseFlags::empty(),
                c.backward,
            )
            .unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));

        assert_eq!(
            c.retval,
            result.flags.bits() as i32,
            "{label}: retval mismatch (expected {:#x}, got {:#x})",
            c.retval,
            result.flags.bits()
        );
        super::assert_f64_eps(
            &format!("{label}.tret[0] (time_maximum)"),
            c.tret[0],
            result.time_maximum,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[1] (time_ra_conjunction)"),
            c.tret[1],
            result.time_ra_conjunction,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[2] (time_begin)"),
            c.tret[2],
            result.time_begin,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[3] (time_end)"),
            c.tret[3],
            result.time_end,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[4] (time_totality_begin)"),
            c.tret[4],
            result.time_totality_begin,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[5] (time_totality_end)"),
            c.tret[5],
            result.time_totality_end,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[6] (time_centerline_begin)"),
            c.tret[6],
            result.time_centerline_begin,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[7] (time_centerline_end)"),
            c.tret[7],
            result.time_centerline_end,
            1e-5,
        );
    }
}

/// The type mask was rejected before the search: `CError`, not the `BeyondEphemerisLimits` of a
/// search that ran to the end of the ephemeris (D70).
fn assert_rejected<T: std::fmt::Debug>(
    label: &str,
    retval: i32,
    result: &Result<T, swisseph::Error>,
) {
    assert!(
        matches!(result, Err(swisseph::Error::CError(_))),
        "{label}: expected a rejected type mask (C retval {retval}), got {result:?}"
    );
}

/// `swe_lun_occult_when_glob` with a non-empty `ifltype` (swisseph-rs/92 follow-up): exercises the
/// type-filter logic the `ifltype = 0` `occ_when_glob` battery never reaches. Covers the retry that
/// skips non-matching types (`PARTIAL` searching past the nearer total occultations of Venus), the
/// pass-through when the first occultation already matches (`TOTAL`), and the two hard-error returns
/// (`ANNULAR` for a planet, `PARTIAL | CENTRAL`). C signals an error with `retval < 0`; the Rust
/// port returns `Err` for those, so those cases assert an error instead of comparing `tret`.
fn occ_when_glob_ifltype_cases(data: &GoldenData, ephe: &Ephemeris, eflag: CalcFlags) {
    for (i, c) in data.occ_when_glob_ifltype.iter().enumerate() {
        let label = format!(
            "occ_when_glob_ifltype[{i}][ipl={},starname={:?},ifltype={:#x}]",
            c.ipl, c.starname, c.ifltype
        );
        let body = Body::try_from(c.ipl).unwrap();
        let ifltype = EclipseFlags::from_bits(c.ifltype as u32)
            .unwrap_or_else(|| panic!("{label}: bad ifltype bits {:#x}", c.ifltype));
        let result = ephe.lun_occult_when_glob(
            c.tjd_start,
            body,
            c.starname.as_deref(),
            eflag,
            ifltype,
            false,
        );

        if c.retval < 0 {
            assert_rejected(&label, c.retval, &result);
            continue;
        }

        let result = result.unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));
        assert_eq!(
            c.retval,
            result.flags.bits() as i32,
            "{label}: retval mismatch (expected {:#x}, got {:#x})",
            c.retval,
            result.flags.bits()
        );
        let got = [
            result.time_maximum,
            result.time_ra_conjunction,
            result.time_begin,
            result.time_end,
            result.time_totality_begin,
            result.time_totality_end,
            result.time_centerline_begin,
            result.time_centerline_end,
        ];
        for (slot, &g) in got.iter().enumerate() {
            super::assert_f64_eps(&format!("{label}.tret[{slot}]"), c.tret[slot], g, 1e-5);
        }
    }
}

/// `swe_lun_occult_when_loc` (`Ephemeris::lun_occult_when_loc`): local occultation search visible
/// from Zurich, for the same Venus (finite disc) and Aldebaran (point-source star) bodies as
/// `occ_where`/`occ_when_glob`, both search directions. The star cases exercise the point-source
/// contact-1/4-aliased-from-2/3 branch (swecl.c:2696-2699, c-ref-occultation.md §3 step 9); the
/// Venus/forward case exercises `OCC_BEG_DAYLIGHT`/`OCC_END_DAYLIGHT` (retval bits 8192/16384).
/// Cases 4-7 use observers where the body rises or sets mid-occultation, so `time_rise`/`time_set`
/// (tret[5]/[6]) are non-zero -- rise and set for each of Venus and Aldebaran (swisseph-rs/93).
fn occ_when_loc_cases(data: &GoldenData, ephe: &Ephemeris, eflag: CalcFlags) {
    for (i, c) in data.occ_when_loc.iter().enumerate() {
        let label = format!(
            "occ_when_loc[{i}][geopos={:?},tjd_start={},ipl={},starname={:?},backward={}]",
            c.geopos, c.tjd_start, c.ipl, c.starname, c.backward
        );
        let body = Body::try_from(c.ipl).unwrap();
        let result = ephe
            .lun_occult_when_loc(
                c.tjd_start,
                body,
                c.starname.as_deref(),
                eflag,
                c.geopos,
                c.backward,
            )
            .unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));

        assert_eq!(
            c.retval,
            result.flags.bits() as i32,
            "{label}: retval mismatch (expected {:#x}, got {:#x})",
            c.retval,
            result.flags.bits()
        );
        super::assert_f64_eps(
            &format!("{label}.tret[0] (time_maximum)"),
            c.tret[0],
            result.time_maximum,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[1] (time_first_contact)"),
            c.tret[1],
            result.time_first_contact,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[2] (time_second_contact)"),
            c.tret[2],
            result.time_second_contact,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[3] (time_third_contact)"),
            c.tret[3],
            result.time_third_contact,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[4] (time_fourth_contact)"),
            c.tret[4],
            result.time_fourth_contact,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[5] (time_rise)"),
            c.tret[5],
            result.time_rise,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.tret[6] (time_set)"),
            c.tret[6],
            result.time_set,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.attr.magnitude"),
            c.attr[0],
            result.attr.magnitude,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.attr.diameter_ratio"),
            c.attr[1],
            result.attr.diameter_ratio,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.attr.obscuration"),
            c.attr[2],
            result.attr.obscuration,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.attr.core_diameter_km"),
            c.attr[3],
            result.attr.core_diameter_km,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.attr.azimuth"),
            c.attr[4],
            result.attr.azimuth,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.attr.true_altitude"),
            c.attr[5],
            result.attr.true_altitude,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.attr.apparent_altitude"),
            c.attr[6],
            result.attr.apparent_altitude,
            1e-5,
        );
        super::assert_f64_eps(
            &format!("{label}.attr.elongation"),
            c.attr[7],
            result.attr.elongation,
            1e-5,
        );
    }
}

/// `swe_lun_occult_where` with numbered asteroid Eros (433) via SWIEPH, exercising
/// `body_radius_au`'s asteroid-metadata branch.
#[test]
fn occ_where_asteroid() {
    let data = load_files();
    assert!(!data.occ_where_asteroid.is_empty());
    let ephe = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        asteroid_numbers: vec![433],
        ..crate::files_config("eclipse")
    })
    .unwrap();
    for (i, c) in data.occ_where_asteroid.iter().enumerate() {
        let label = format!("occ_where_asteroid[{i}][tjd_ut={},ipl={}]", c.tjd_ut, c.ipl);
        let body = Body::try_from(c.ipl).unwrap();
        let result = ephe
            .lun_occult_where(c.tjd_ut, body, c.starname.as_deref(), CalcFlags::SWIEPH)
            .unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));

        assert_where(&label, c.retval, &c.geopos, &c.dcore, &result, 2e-7);
    }
}

/// `swe_sol_eclipse_when_glob` over the type masks SE3 normalises differently (D37: CENTRAL or
/// NONCENTRAL alone, combinations of types) and starts across 1000-3000 (D36 maximum). Files
/// half only: SE 2.10.04 searched to the end of the ephemeris for some of these masks.
#[test]
fn sol_glob_ifltype_files() {
    let data = load_files();
    assert!(!data.sol_glob_ifltype.is_empty());
    let ephe = make_eph_files();
    for (i, c) in data.sol_glob_ifltype.iter().enumerate() {
        let label = format!(
            "sol_glob_ifltype[{i}][tjd_start={},ifltype={:#x},backward={}]",
            c.tjd_start, c.ifltype, c.backward
        );
        let ifltype = EclipseFlags::from_bits(c.ifltype as u32)
            .unwrap_or_else(|| panic!("{label}: unknown ifltype bits"));
        let result =
            ephe.sol_eclipse_when_glob(c.tjd_start, CalcFlags::SWIEPH, ifltype, c.backward);
        if c.retval < 0 {
            assert_rejected(&label, c.retval, &result);
            continue;
        }
        let result = result.unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));
        assert_sol_glob(&label, c.retval, &c.tret, &result);
    }
}

/// HYBRID|NONCENTRAL does not exist: the occultation search for the Sun rejects it like the solar
/// search. No golden: C searches to the end of the ephemeris there (swisseph-rs/276). HYBRID alone
/// finds the same eclipse in both searches.
#[test]
fn occ_sun_noncentral_hybrid_rejected() {
    let ephe = make_eph_files();
    let search = |ifltype| {
        ephe.lun_occult_when_glob(
            2451545.0,
            Body::Sun,
            None,
            CalcFlags::SWIEPH,
            ifltype,
            false,
        )
    };
    let mask = EclipseFlags::HYBRID | EclipseFlags::NONCENTRAL;
    for mask in [mask, mask | EclipseFlags::PENUMBRAL] {
        assert_rejected(&format!("occult Sun {mask:?}"), -1, &search(mask));
        let solar = ephe.sol_eclipse_when_glob(2451545.0, CalcFlags::SWIEPH, mask, false);
        assert_rejected(&format!("solar {mask:?}"), -1, &solar);
    }
    let hybrid = search(EclipseFlags::HYBRID).unwrap();
    assert_eq!(hybrid.flags, EclipseFlags::HYBRID | EclipseFlags::CENTRAL);
    // C 3.02.00: 2005 Apr 8
    super::assert_f64_eps(
        "hybrid.time_maximum",
        2453469.358169,
        hybrid.time_maximum,
        1e-5,
    );
}

/// Place, local circumstances and local search at each `sol_glob_ifltype` maximum: D34 place,
/// D32 core shadow/type/attr[1]/contacts 2-3, D33 attr[8] (incl. the non-central annular
/// eclipse of 2014-04-29 and a non-central total one).
#[test]
fn sol_at_max_files() {
    let data = load_files();
    assert!(!data.sol_at_max.is_empty());
    let ephe = make_eph_files();
    for (i, c) in data.sol_at_max.iter().enumerate() {
        let label = format!("sol_at_max[{i}][tjd_ut={}]", c.tjd_ut);
        let result = ephe
            .sol_eclipse_where(c.tjd_ut, CalcFlags::SWIEPH)
            .unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));
        assert_where(
            &format!("{label}.where"),
            c.where_retval,
            &c.geopos,
            &c.dcore,
            &result,
            1e-7,
        );
        super::assert_f64_eps(
            &format!("{label}.where.core_diameter_km"),
            c.where_attr[3],
            result.core_diameter_km,
            1e-7,
        );
        for (h, how) in c.how.iter().enumerate() {
            let hlabel = format!("{label}.how[{h}][geopos={:?}]", how.geopos);
            let result = ephe
                .sol_eclipse_how(c.tjd_ut, CalcFlags::SWIEPH, how.geopos)
                .unwrap_or_else(|e| panic!("{hlabel}: unexpected error {e}"));
            assert_sol_how(&hlabel, how.retval, &how.attr, &result);
        }
        let lpos = [c.geopos[0], c.geopos[1], 0.0];
        let result = ephe
            .sol_eclipse_when_loc(c.tjd_ut - 10.0, CalcFlags::SWIEPH, lpos, false)
            .unwrap_or_else(|e| panic!("{label}.loc: unexpected error {e}"));
        assert_sol_loc(
            &format!("{label}.loc"),
            c.loc_retval,
            &c.loc_tret,
            &c.loc_attr,
            &result,
        );
    }
}

/// `swe_lun_occult_where` at the maximum of the next occultation of Venus, Mars, Aldebaran,
/// Jupiter (2001-05-21, which SE3 no longer misses, D34) and Saturn: D36 maximum, D34 place,
/// D32 core shadow and type.
#[test]
fn occ_at_max_files() {
    let data = load_files();
    assert!(!data.occ_at_max.is_empty());
    let ephe = make_eph_files();
    for (i, c) in data.occ_at_max.iter().enumerate() {
        let label = format!(
            "occ_at_max[{i}][tjd_start={},ipl={},starname={:?}]",
            c.tjd_start, c.ipl, c.starname
        );
        let body = Body::try_from(c.ipl).unwrap();
        let glob = ephe
            .lun_occult_when_glob(
                c.tjd_start,
                body,
                c.starname.as_deref(),
                CalcFlags::SWIEPH,
                EclipseFlags::empty(),
                false,
            )
            .unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));
        assert_eq!(
            c.glob_retval,
            glob.flags.bits() as i32,
            "{label}: glob retval"
        );
        super::assert_f64_eps(
            &format!("{label}.time_maximum"),
            c.tjd_ut,
            glob.time_maximum,
            1e-5,
        );
        let result = ephe
            .lun_occult_where(c.tjd_ut, body, c.starname.as_deref(), CalcFlags::SWIEPH)
            .unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));
        assert_where(&label, c.retval, &c.geopos, &c.dcore, &result, 1e-7);
    }
}
