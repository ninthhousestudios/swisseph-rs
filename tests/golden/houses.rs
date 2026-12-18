use serde::Deserialize;
use swisseph::houses::houses_armc;
use swisseph::types::HouseSystem;
use swisseph::{CalcFlags, Ephemeris, EphemerisConfig, SiderealBits};

#[derive(Deserialize)]
struct AnglesSpecialCase {
    armc: f64,
    geolat: f64,
    eps: f64,
    ascmc: [f64; 8],
    ascmc_speed: [f64; 8],
}

#[derive(Deserialize)]
struct EqualFamilyCase {
    hsys: String,
    armc: f64,
    geolat: f64,
    eps: f64,
    cusps: [f64; 12],
    cusp_speed: [f64; 12],
}

#[derive(Deserialize)]
struct QuadArithCase {
    hsys: String,
    armc: f64,
    geolat: f64,
    eps: f64,
    cusps: [f64; 12],
    cusp_speed: [f64; 12],
}

#[derive(Deserialize)]
struct GreatCircleCase {
    hsys: String,
    armc: f64,
    geolat: f64,
    eps: f64,
    cusps: [f64; 12],
    cusp_speed: [f64; 12],
}

#[derive(Deserialize)]
struct IterativeCase {
    hsys: String,
    armc: f64,
    geolat: f64,
    eps: f64,
    cusps: [f64; 12],
    cusp_speed: [f64; 12],
}

#[derive(Deserialize)]
struct Gauquelin36Case {
    armc: f64,
    geolat: f64,
    eps: f64,
    // serde's array impl tops out at 32 elements; 36 cusps need a Vec.
    cusps: Vec<f64>,
    cusp_speed: Vec<f64>,
}

#[derive(Deserialize)]
struct ClosedFormMiscCase {
    hsys: String,
    armc: f64,
    geolat: f64,
    eps: f64,
    cusps: [f64; 12],
    cusp_speed: [f64; 12],
}

#[derive(Deserialize)]
struct SunshineCase {
    hsys: String,
    armc: f64,
    geolat: f64,
    eps: f64,
    sundec: f64,
    cusps: [f64; 12],
    cusp_speed: [f64; 12],
}

#[derive(Deserialize)]
struct UtWrapperCase {
    tjd_ut: f64,
    geolat: f64,
    geolon: f64,
    hsys: String,
    nonut: bool,
    cusps: [f64; 12],
    cusp_speed: [f64; 12],
    ascmc: [f64; 8],
    ascmc_speed: [f64; 8],
}

#[derive(Deserialize)]
struct SiderealTradCase {
    tjd_ut: f64,
    geolat: f64,
    geolon: f64,
    hsys: String,
    cusps: [f64; 12],
    cusp_speed: [f64; 12],
    ascmc: [f64; 8],
    ascmc_speed: [f64; 8],
}

#[derive(Deserialize)]
struct SiderealGeomCase {
    tjd_ut: f64,
    geolat: f64,
    geolon: f64,
    hsys: String,
    sid_mode: i32,
    cusps: [f64; 12],
    cusp_speed: [f64; 12],
    ascmc: [f64; 8],
    ascmc_speed: [f64; 8],
}

#[derive(Deserialize)]
struct HousePosCase {
    hsys: String,
    armc: f64,
    geolat: f64,
    eps: f64,
    xpin: [f64; 2],
    sundec: f64,
    hpos: f64,
    err: bool,
}

/// swisseph-rs/279: `swe_house_pos` D/O/S with ARMC in (90, 180), compared bit for bit.
#[derive(Deserialize)]
struct HousePosMcCase {
    hsys: String,
    armc: f64,
    geolat: f64,
    eps: f64,
    xpin: [f64; 2],
    hpos: f64,
}

#[derive(Deserialize)]
struct GauquelinSectorCase {
    tjd_ut: f64,
    ipl: i32,
    imeth: i32,
    geolon: f64,
    geolat: f64,
    dgsect: f64,
}

#[derive(Deserialize)]
struct GauquelinRisesetCase {
    tjd_ut: f64,
    ipl: i32,
    imeth: i32,
    #[serde(default)]
    starname: Option<String>,
    geolon: f64,
    geolat: f64,
    dgsect: f64,
    retval: i32,
}

#[derive(Deserialize)]
struct GoldenData {
    angles_special: Vec<AnglesSpecialCase>,
    equal_family: Vec<EqualFamilyCase>,
    quad_arith: Vec<QuadArithCase>,
    great_circle: Vec<GreatCircleCase>,
    iterative: Vec<IterativeCase>,
    gauquelin36: Vec<Gauquelin36Case>,
    closed_form_misc: Vec<ClosedFormMiscCase>,
    sunshine: Vec<SunshineCase>,
    ut_wrapper: Vec<UtWrapperCase>,
    sidereal_trad: Vec<SiderealTradCase>,
    sidereal_geom: Vec<SiderealGeomCase>,
    house_pos: Vec<HousePosCase>,
    house_pos_mc: Vec<HousePosMcCase>,
    gauquelin_riseset: Vec<GauquelinRisesetCase>,
    gauquelin_sector: Vec<GauquelinSectorCase>,
    speed_edges: Vec<SpeedEdgeCase>,
    speed_edges_ut: Vec<SpeedEdgeUtCase>,
}

/// swisseph-rs/163: C 2.10.04 analytic cusp speeds at tangency / near-polar / equator /
/// Sunshine exact-landing inputs, all 25 letters. `None` = C printed a non-finite value.
#[derive(Deserialize)]
struct SpeedEdgeCase {
    hsys: String,
    armc: f64,
    geolat: f64,
    eps: f64,
    sundec: f64,
    retc: i32,
    cusps: Vec<Option<f64>>,
    cusp_speed: Vec<Option<f64>>,
    ascmc_speed: [f64; 8],
}

/// swisseph-rs/163: `swe_houses_ex2` paths whose speed contract changed in 2.10.04.
#[derive(Deserialize)]
struct SpeedEdgeUtCase {
    tjd_ut: f64,
    geolat: f64,
    geolon: f64,
    iflag: i32,
    sid_mode: i32,
    hsys: String,
    retc: i32,
    cusps: Vec<f64>,
    cusp_speed: Vec<f64>,
    ascmc: [f64; 8],
    ascmc_speed: [f64; 8],
}

/// Split generator (swisseph-rs/240), split by section: `gauquelin_riseset` and
/// `gauquelin_sector` are Moshier (`houses.json`, se2); every other section uses no
/// ephemeris or Swiss (`houses_files.json`, its `golden-oracle-files` oracle).
fn load() -> GoldenData {
    crate::load_split_sections!("houses", GoldenData;
        angles_special, equal_family, quad_arith, great_circle, iterative, gauquelin36,
        closed_form_misc, sunshine, ut_wrapper, sidereal_trad, sidereal_geom, house_pos,
        house_pos_mc, gauquelin_riseset, gauquelin_sector, speed_edges, speed_edges_ut)
}

/// Config for the files-half sections that build an `Ephemeris`.
fn files_config() -> EphemerisConfig {
    crate::files_config("houses")
}

pub(super) fn parse_hsys(s: &str) -> HouseSystem {
    HouseSystem::try_from(s.as_bytes()[0])
        .unwrap_or_else(|e| panic!("Unknown house system {s}: {e}"))
}

#[test]
fn angles_special() {
    let data = load();
    assert_eq!(
        data.angles_special.len(),
        30,
        "expected 30 golden cases (6 armc x 5 geolat x 1 eps)"
    );
    for (i, c) in data.angles_special.iter().enumerate() {
        // The special points are system-independent; 'P' was used by the C generator,
        // but only Equal-family systems are ported so far, so use Equal here.
        let result = houses_armc(c.armc, c.geolat, c.eps, HouseSystem::Equal, None)
            .unwrap_or_else(|e| panic!("case {i}: houses_armc failed: {e}"));

        let actual = result.ascmc.as_array();
        let actual_speed = result.ascmc_speeds.as_array();
        let label_base = format!(
            "case {i} (armc={:.6} geolat={:.6} eps={:.6})",
            c.armc, c.geolat, c.eps
        );
        for j in 0..8 {
            super::assert_f64_exact(&format!("{label_base} ascmc[{j}]"), c.ascmc[j], actual[j]);
            super::assert_f64_exact(
                &format!("{label_base} ascmc_speed[{j}]"),
                c.ascmc_speed[j],
                actual_speed[j],
            );
        }
    }
}

#[test]
fn quad_arith() {
    let data = load();
    assert_eq!(
        data.quad_arith.len(),
        192,
        "expected 192 golden cases (6 systems x 6 armc x 5 geolat + 12 Alcabitius near-polar)"
    );
    for (i, c) in data.quad_arith.iter().enumerate() {
        let hsys = parse_hsys(&c.hsys);
        let result = houses_armc(c.armc, c.geolat, c.eps, hsys, None)
            .unwrap_or_else(|e| panic!("case {i} ({}): houses_armc failed: {e}", c.hsys));

        // All six systems have closed-form speeds since C 2.10.04 (swisseph-rs/163): exact.
        let speed_eps = 0.0;

        let label_base = format!(
            "case {i} ({} armc={:.6} geolat={:.6} eps={:.6})",
            c.hsys, c.armc, c.geolat, c.eps
        );
        for h in 1..=12usize {
            super::assert_f64_eps(
                &format!("{label_base} cusp[{h}]"),
                c.cusps[h - 1],
                result.cusps[h],
                1e-9,
            );
            super::assert_f64_eps(
                &format!("{label_base} cusp_speed[{h}]"),
                c.cusp_speed[h - 1],
                result.cusp_speeds[h],
                speed_eps,
            );
        }
    }
}

#[test]
fn great_circle() {
    let data = load();
    assert_eq!(
        data.great_circle.len(),
        150,
        "expected 150 golden cases (5 systems x 6 armc x 5 geolat x 1 eps)"
    );
    for (i, c) in data.great_circle.iter().enumerate() {
        let hsys = parse_hsys(&c.hsys);
        let result = houses_armc(c.armc, c.geolat, c.eps, hsys, None)
            .unwrap_or_else(|e| panic!("case {i} ({}): houses_armc failed: {e}", c.hsys));

        let label_base = format!(
            "case {i} ({} armc={:.6} geolat={:.6} eps={:.6})",
            c.hsys, c.armc, c.geolat, c.eps
        );
        for h in 1..=12usize {
            super::assert_f64_eps(
                &format!("{label_base} cusp[{h}]"),
                c.cusps[h - 1],
                result.cusps[h],
                1e-9,
            );
            super::assert_f64_eps(
                &format!("{label_base} cusp_speed[{h}]"),
                c.cusp_speed[h - 1],
                result.cusp_speeds[h],
                1e-9,
            );
        }
    }
}

#[test]
fn iterative() {
    let data = load();
    assert_eq!(
        data.iterative.len(),
        84,
        "expected 84 golden cases (2 systems x 6 armc x 7 geolat incl. polar x 1 eps)"
    );
    for (i, c) in data.iterative.iter().enumerate() {
        let hsys = parse_hsys(&c.hsys);
        let result = houses_armc(c.armc, c.geolat, c.eps, hsys, None)
            .unwrap_or_else(|e| panic!("case {i} ({}): houses_armc failed: {e}", c.hsys));

        let label_base = format!(
            "case {i} ({} armc={:.6} geolat={:.6} eps={:.6})",
            c.hsys, c.armc, c.geolat, c.eps
        );
        for h in 1..=12usize {
            super::assert_f64_eps(
                &format!("{label_base} cusp[{h}]"),
                c.cusps[h - 1],
                result.cusps[h],
                1e-9,
            );
            // Placidus plac_speed / Koch ad3 chain (C 2.10.04): exact.
            super::assert_f64_eps(
                &format!("{label_base} cusp_speed[{h}]"),
                c.cusp_speed[h - 1],
                result.cusp_speeds[h],
                0.0,
            );
        }
    }
}

#[test]
fn gauquelin36() {
    let data = load();
    assert_eq!(
        data.gauquelin36.len(),
        42,
        "expected 42 golden cases (6 armc x 7 geolat incl. polar x 1 eps)"
    );
    for (i, c) in data.gauquelin36.iter().enumerate() {
        let result = houses_armc(c.armc, c.geolat, c.eps, HouseSystem::Gauquelin, None)
            .unwrap_or_else(|e| panic!("case {i}: houses_armc failed: {e}"));

        let label_base = format!(
            "case {i} (G armc={:.6} geolat={:.6} eps={:.6})",
            c.armc, c.geolat, c.eps
        );
        for h in 1..=36usize {
            super::assert_f64_eps(
                &format!("{label_base} cusp[{h}]"),
                c.cusps[h - 1],
                result.cusps[h],
                1e-9,
            );
            // plac_speed (C 2.10.04); residual is FP noise on the ~1e-14 cusp differences.
            super::assert_f64_eps(
                &format!("{label_base} cusp_speed[{h}]"),
                c.cusp_speed[h - 1],
                result.cusp_speeds[h],
                1e-12,
            );
        }
    }
}

#[test]
fn equal_family() {
    let data = load();
    assert_eq!(
        data.equal_family.len(),
        150,
        "expected 150 golden cases (5 systems x 6 armc x 5 geolat x 1 eps)"
    );
    for (i, c) in data.equal_family.iter().enumerate() {
        let hsys = parse_hsys(&c.hsys);
        let result = houses_armc(c.armc, c.geolat, c.eps, hsys, None)
            .unwrap_or_else(|e| panic!("case {i} ({}): houses_armc failed: {e}", c.hsys));

        let label_base = format!(
            "case {i} ({} armc={:.6} geolat={:.6} eps={:.6})",
            c.hsys, c.armc, c.geolat, c.eps
        );
        for h in 1..=12usize {
            super::assert_f64_exact(
                &format!("{label_base} cusp[{h}]"),
                c.cusps[h - 1],
                result.cusps[h],
            );
            super::assert_f64_exact(
                &format!("{label_base} cusp_speed[{h}]"),
                c.cusp_speed[h - 1],
                result.cusp_speeds[h],
            );
        }
    }
}

#[test]
fn closed_form_misc() {
    let data = load();
    assert_eq!(
        data.closed_form_misc.len(),
        120,
        "expected 120 golden cases (4 systems x 6 armc x 5 geolat x 1 eps)"
    );
    for (i, c) in data.closed_form_misc.iter().enumerate() {
        let hsys = parse_hsys(&c.hsys);
        let result = houses_armc(c.armc, c.geolat, c.eps, hsys, None)
            .unwrap_or_else(|e| panic!("case {i} ({}): houses_armc failed: {e}", c.hsys));

        let label_base = format!(
            "case {i} ({} armc={:.6} geolat={:.6} eps={:.6})",
            c.hsys, c.armc, c.geolat, c.eps
        );
        for h in 1..=12usize {
            super::assert_f64_eps(
                &format!("{label_base} cusp[{h}]"),
                c.cusps[h - 1],
                result.cusps[h],
                1e-9,
            );
            // U/Y/L/Q speeds are closed form since C 2.10.04 (swisseph-rs/163): exact.
            let speed_eps = 0.0;
            super::assert_f64_eps(
                &format!("{label_base} cusp_speed[{h}]"),
                c.cusp_speed[h - 1],
                result.cusp_speeds[h],
                speed_eps,
            );
        }
    }
}

#[test]
fn sunshine() {
    let data = load();
    assert_eq!(
        data.sunshine.len(),
        76,
        "expected 76 golden cases (60: 2 systems x 6 armc x 5 geolat, 1 sundec per case; \
         + 16: 2 systems x 2 armc x geolat in {{70,-70}} x sundec in {{23,-23}}, all four of \
         which satisfy |tand(geolat)*tand(sundec)|>=1 -- circumpolar-Sun combinations that \
         exercise Makransky's sunshine_init ERR -> Porphyry fallback (do_interpol stays false \
         on that path; Treindl never short-circuits on it and is included at the same \
         combinations for contrast)"
    );
    for (i, c) in data.sunshine.iter().enumerate() {
        let hsys = parse_hsys(&c.hsys);
        let result = houses_armc(c.armc, c.geolat, c.eps, hsys, Some(c.sundec))
            .unwrap_or_else(|e| panic!("case {i} ({}): houses_armc failed: {e}", c.hsys));

        let label_base = format!(
            "case {i} ({} armc={:.6} geolat={:.6} eps={:.6} sundec={:.6})",
            c.hsys, c.armc, c.geolat, c.eps, c.sundec
        );
        // The polar-battery cases (|geolat|=70, outside the standard battery's max of 64) are
        // the only ones that can trigger Makransky's circumpolar ERR; at those combinations 'i'
        // falls back to fill_porphyry (closed-form, already bitwise-exact elsewhere — see
        // quad_arith's 'O' cases) rather than the quadrant case-split, so it gets the tighter
        // tolerance too.
        let fallback = hsys == HouseSystem::SunshineAlt && c.geolat.abs() > 64.0;
        // Sunshine is closed-form per house (Treindl directly, Makransky via a quadrant case
        // split); Makransky's case split may need the looser tolerance.
        let cusp_eps = if hsys == HouseSystem::SunshineAlt && !fallback {
            1e-8
        } else {
            1e-9
        };
        for h in 1..=12usize {
            super::assert_f64_eps(
                &format!("{label_base} cusp[{h}]"),
                c.cusps[h - 1],
                result.cusps[h],
                cusp_eps,
            );
            // Treindl AscDash / Makransky slope (C 2.10.04) and the Porphyry fallback: exact.
            let speed_eps = 0.0;
            super::assert_f64_eps(
                &format!("{label_base} cusp_speed[{h}]"),
                c.cusp_speed[h - 1],
                result.cusp_speeds[h],
                speed_eps,
            );
        }
    }
}

#[test]
fn sunshine_requires_sundec() {
    let err = houses_armc(0.0, 51.5, 23.4392911, HouseSystem::Sunshine, None)
        .expect_err("Sunshine without sundec must error");
    assert!(matches!(err, swisseph::error::Error::CError(_)));
}

#[test]
fn ut_wrapper() {
    // gen_houses sets the ephe path for every case, so C's Sunshine Sun declination comes from
    // the Swiss files (before swisseph-rs/240 it silently fell back to Moshier).
    let eph = Ephemeris::new(EphemerisConfig {
        ephemeris_source: swisseph::EphemerisSource::Swiss,
        ..files_config()
    })
    .unwrap();
    let data = load();
    assert_eq!(
        data.ut_wrapper.len(),
        42,
        "expected 42 golden cases (36: 6 triples x 6 systems + 6: 1 triple x 6 systems NONUT)"
    );
    for (i, c) in data.ut_wrapper.iter().enumerate() {
        let hsys = parse_hsys(&c.hsys);
        let flags = if c.nonut {
            CalcFlags::NONUT
        } else {
            CalcFlags::empty()
        };
        let result = eph
            .houses_ex2(c.tjd_ut, flags, c.geolat, c.geolon, hsys)
            .unwrap_or_else(|e| panic!("case {i} ({}): houses_ex2 failed: {e}", c.hsys));

        let label_base = format!(
            "case {i} ({} tjd_ut={:.6} geolat={:.6} geolon={:.6} nonut={})",
            c.hsys, c.tjd_ut, c.geolat, c.geolon, c.nonut
        );
        for h in 1..=12usize {
            super::assert_f64_eps(
                &format!("{label_base} cusp[{h}]"),
                c.cusps[h - 1],
                result.cusps[h],
                1e-7,
            );
            super::assert_f64_eps(
                &format!("{label_base} cusp_speed[{h}]"),
                c.cusp_speed[h - 1],
                result.cusp_speeds[h],
                1e-6,
            );
        }
        let actual_ascmc = result.ascmc.as_array();
        let actual_ascmc_speed = result.ascmc_speeds.as_array();
        for j in 0..8 {
            super::assert_f64_eps(
                &format!("{label_base} ascmc[{j}]"),
                c.ascmc[j],
                actual_ascmc[j],
                1e-7,
            );
            super::assert_f64_eps(
                &format!("{label_base} ascmc_speed[{j}]"),
                c.ascmc_speed[j],
                actual_ascmc_speed[j],
                1e-6,
            );
        }
    }
}

#[test]
fn sidereal_trad() {
    let mut config = files_config();
    config.set_sidereal_mode(1 /* Lahiri */, 0.0, 0.0);
    let eph = Ephemeris::new(config).unwrap();
    let data = load();
    assert_eq!(
        data.sidereal_trad.len(),
        9,
        "expected 9 golden cases (3 systems x 3 triples)"
    );
    for (i, c) in data.sidereal_trad.iter().enumerate() {
        let hsys = parse_hsys(&c.hsys);
        let result = eph
            .houses_ex2(c.tjd_ut, CalcFlags::SIDEREAL, c.geolat, c.geolon, hsys)
            .unwrap_or_else(|e| panic!("case {i} ({}): houses_ex2 failed: {e}", c.hsys));

        let label_base = format!(
            "case {i} ({} tjd_ut={:.6} geolat={:.6} geolon={:.6})",
            c.hsys, c.tjd_ut, c.geolat, c.geolon
        );
        for h in 1..=12usize {
            super::assert_f64_eps(
                &format!("{label_base} cusp[{h}]"),
                c.cusps[h - 1],
                result.cusps[h],
                1e-7,
            );
            super::assert_f64_eps(
                &format!("{label_base} cusp_speed[{h}]"),
                c.cusp_speed[h - 1],
                result.cusp_speeds[h],
                1e-6,
            );
        }
        let actual_ascmc = result.ascmc.as_array();
        let actual_ascmc_speed = result.ascmc_speeds.as_array();
        for j in 0..8 {
            super::assert_f64_eps(
                &format!("{label_base} ascmc[{j}]"),
                c.ascmc[j],
                actual_ascmc[j],
                1e-7,
            );
            super::assert_f64_eps(
                &format!("{label_base} ascmc_speed[{j}]"),
                c.ascmc_speed[j],
                actual_ascmc_speed[j],
                1e-6,
            );
        }
    }
}

#[test]
fn sidereal_geom() {
    let data = load();
    assert_eq!(
        data.sidereal_geom.len(),
        24,
        "expected 24 golden cases (2 sid_modes x 4 systems x 3 triples)"
    );
    for (i, c) in data.sidereal_geom.iter().enumerate() {
        let hsys = parse_hsys(&c.hsys);
        let mut config = files_config();
        config.set_sidereal_mode(c.sid_mode, 0.0, 0.0);
        let eph = Ephemeris::new(config).unwrap();
        let result = eph
            .houses_ex2(c.tjd_ut, CalcFlags::SIDEREAL, c.geolat, c.geolon, hsys)
            .unwrap_or_else(|e| panic!("case {i} ({}): houses_ex2 failed: {e}", c.hsys));

        let label_base = format!(
            "case {i} ({} tjd_ut={:.6} geolat={:.6} geolon={:.6} sid_mode={})",
            c.hsys, c.tjd_ut, c.geolat, c.geolon, c.sid_mode
        );
        for h in 1..=12usize {
            super::assert_f64_eps(
                &format!("{label_base} cusp[{h}]"),
                c.cusps[h - 1],
                result.cusps[h],
                1e-7,
            );
            super::assert_f64_eps(
                &format!("{label_base} cusp_speed[{h}]"),
                c.cusp_speed[h - 1],
                result.cusp_speeds[h],
                1e-6,
            );
        }
        let actual_ascmc = result.ascmc.as_array();
        let actual_ascmc_speed = result.ascmc_speeds.as_array();
        for j in 0..8 {
            super::assert_f64_eps(
                &format!("{label_base} ascmc[{j}]"),
                c.ascmc[j],
                actual_ascmc[j],
                1e-7,
            );
            super::assert_f64_eps(
                &format!("{label_base} ascmc_speed[{j}]"),
                c.ascmc_speed[j],
                actual_ascmc_speed[j],
                1e-6,
            );
        }
    }
}

#[test]
fn house_pos() {
    let data = load();
    assert_eq!(
        data.house_pos.len(),
        150,
        "expected 150 golden cases (25 systems x 2 armc/geolat/eps triples x 3 xpin)"
    );
    for (i, c) in data.house_pos.iter().enumerate() {
        let hsys = parse_hsys(&c.hsys);
        let label = format!(
            "case {i} ({} armc={:.6} geolat={:.6} eps={:.6} xpin=[{:.6},{:.6}])",
            c.hsys, c.armc, c.geolat, c.eps, c.xpin[0], c.xpin[1]
        );
        let result =
            swisseph::houses::house_pos(c.armc, c.geolat, c.eps, hsys, c.xpin, Some(c.sundec));
        if c.err {
            result
                .err()
                .unwrap_or_else(|| panic!("{label}: expected Err, got Ok"));
        } else {
            let hpos = result.unwrap_or_else(|e| panic!("{label}: house_pos failed: {e}"));
            super::assert_f64_eps(&format!("{label} hpos"), c.hpos, hpos, 1e-7);
        }
    }
}

/// C 3.02 takes the MC of `hpos_A`/`hpos_O` as `swe_degnorm(swi_armc_to_mc())`; the pre-3.01
/// copy normalized before the `+180` too, a last-digit difference for ARMC in (90, 180)
/// (SE3 3.02.00 §28.3 e). Pure math, so bit for bit.
#[test]
fn house_pos_mc() {
    let data = load();
    assert_eq!(
        data.house_pos_mc.len(),
        108,
        "expected 108 golden cases (3 systems x 6 armc x 2 geolat x 3 xpin)"
    );
    for (i, c) in data.house_pos_mc.iter().enumerate() {
        let hsys = parse_hsys(&c.hsys);
        let label = format!(
            "case {i} ({} armc={} geolat={} xpin=[{},{}])",
            c.hsys, c.armc, c.geolat, c.xpin[0], c.xpin[1]
        );
        let hpos = swisseph::houses::house_pos(c.armc, c.geolat, c.eps, hsys, c.xpin, None)
            .unwrap_or_else(|e| panic!("{label}: house_pos failed: {e}"));
        super::assert_f64_exact(&format!("{label} hpos"), c.hpos, hpos);
    }
}

#[test]
fn gauquelin_sector() {
    let eph = Ephemeris::new(crate::se2_config()).unwrap();
    let data = load();
    assert_eq!(
        data.gauquelin_sector.len(),
        36,
        "expected 36 golden cases (6 tjd_ut/geolat/geolon triples x 3 bodies x 2 imeth)"
    );
    for (i, c) in data.gauquelin_sector.iter().enumerate() {
        let body = swisseph::types::Body::try_from(c.ipl)
            .unwrap_or_else(|e| panic!("case {i}: unknown body {}: {e}", c.ipl));
        let label = format!(
            "case {i} (ipl={} imeth={} tjd_ut={:.6} geolon={:.6} geolat={:.6})",
            c.ipl, c.imeth, c.tjd_ut, c.geolon, c.geolat
        );
        let dgsect = eph
            .gauquelin_sector_geometric(
                c.tjd_ut,
                body,
                None,
                c.imeth,
                CalcFlags::empty(),
                c.geolon,
                c.geolat,
            )
            .unwrap_or_else(|e| panic!("{label}: gauquelin_sector_geometric failed: {e}"));
        super::assert_f64_eps(&format!("{label} dgsect"), c.dgsect, dgsect, 1e-6);
    }
}

#[test]
fn gauquelin_riseset() {
    let eph = Ephemeris::new(crate::se2_config()).unwrap();
    let eph_star = Ephemeris::new(EphemerisConfig {
        ephe_path: Some(crate::ephe_dir()),
        ..crate::se2_config()
    })
    .unwrap();
    let data = load();
    assert_eq!(
        data.gauquelin_riseset.len(),
        78,
        "expected 78 golden cases (72 planet + 6 star)"
    );
    for (i, c) in data.gauquelin_riseset.iter().enumerate() {
        let body = swisseph::types::Body::try_from(c.ipl)
            .unwrap_or_else(|e| panic!("case {i}: unknown body {}: {e}", c.ipl));
        let starname = c.starname.as_deref();
        let label = format!(
            "case {i} (ipl={} imeth={} star={:?} tjd_ut={:.6} geolon={:.6} geolat={:.6})",
            c.ipl, c.imeth, starname, c.tjd_ut, c.geolon, c.geolat
        );
        let geopos = [c.geolon, c.geolat, 0.0];
        let e = if starname.is_some() { &eph_star } else { &eph };
        let result = e.gauquelin_sector(
            c.tjd_ut,
            body,
            starname,
            CalcFlags::empty(),
            c.imeth,
            geopos,
            0.0,
            0.0,
        );
        if c.retval < 0 {
            result
                .err()
                .unwrap_or_else(|| panic!("{label}: expected Err (retval={}), got Ok", c.retval));
        } else {
            let dgsect = result.unwrap_or_else(|e| panic!("{label}: gauquelin_sector failed: {e}"));
            // Star rise/set cases have a wider tolerance: rise_trans's star path
            // lacks per-call TOPOCTR support (codebase-map riseset note).
            let eps = if starname.is_some() && c.imeth >= 2 {
                1e-5
            } else {
                1e-6
            };
            super::assert_f64_eps(&format!("{label} dgsect"), c.dgsect, dgsect, eps);
        }
    }
}

/// `|expected - actual| <= tol * max(1, |expected|)`: the tangency speeds reach ~4e4 deg/day,
/// so an absolute bound would be either meaningless there or too loose elsewhere.
fn assert_rel(label: &str, expected: f64, actual: f64, tol: f64) {
    let bound = tol * expected.abs().max(1.0);
    let diff = (expected - actual).abs();
    assert!(
        diff <= bound,
        "{label}: expected {expected:.17e}, got {actual:.17e}, diff {diff:.3e} > {bound:.3e}"
    );
}

#[test]
fn speed_edges() {
    let data = load();
    assert_eq!(
        data.speed_edges.len(),
        325,
        "expected 13 edge points x 25 house systems"
    );
    for (i, c) in data.speed_edges.iter().enumerate() {
        let hsys = parse_hsys(&c.hsys);
        let label = format!(
            "case {i} ({} armc={} geolat={} sundec={} retc={})",
            c.hsys, c.armc, c.geolat, c.sundec, c.retc
        );
        let r = houses_armc(c.armc, c.geolat, c.eps, hsys, Some(c.sundec))
            .unwrap_or_else(|e| panic!("{label}: houses_armc failed: {e}"));
        let ito = c.cusps.len();
        let check = |what: &str, h: usize, exp: Option<f64>, act: f64| match exp {
            Some(e) => assert_rel(&format!("{label} {what}[{h}]"), e, act, 1e-12),
            None => assert!(
                !act.is_finite(),
                "{label} {what}[{h}]: C non-finite, got {act}"
            ),
        };
        for h in 1..=ito {
            check("cusp", h, c.cusps[h - 1], r.cusps[h]);
            check("cusp_speed", h, c.cusp_speed[h - 1], r.cusp_speeds[h]);
        }
        // Gauquelin failure (C retc < 0) clears 13..36; C's side is proven by the generator's
        // -999 pre-fill, so a defined 0 there is C's write, not an untouched element.
        if c.hsys == "G" {
            let cleared = (13..=36).all(|h| r.cusps[h] == 0.0 && r.cusp_speeds[h] == 0.0);
            assert_eq!(
                cleared,
                c.retc < 0,
                "{label}: cusps 13..36 cleared={cleared}, but C retc={}",
                c.retc
            );
        }
        let asp = r.ascmc_speeds.as_array();
        for j in 0..8 {
            assert_rel(
                &format!("{label} ascmc_speed[{j}]"),
                c.ascmc_speed[j],
                asp[j],
                1e-12,
            );
        }
    }
}

#[test]
fn speed_edges_ut() {
    let data = load();
    assert_eq!(data.speed_edges_ut.len(), 16);
    for (i, c) in data.speed_edges_ut.iter().enumerate() {
        let hsys = parse_hsys(&c.hsys);
        // gen_houses sets the ephe path before this section, so the Sunshine Sun
        // declination comes from the SE1 files on the C side.
        let mut config = EphemerisConfig {
            ephemeris_source: swisseph::EphemerisSource::Swiss,
            ..files_config()
        };
        if c.sid_mode >= 0 {
            config.set_sidereal_mode(c.sid_mode, 0.0, 0.0);
        }
        let eph = Ephemeris::new(config).unwrap();
        let flags = CalcFlags::from_bits_truncate(c.iflag as u32);
        let label = format!(
            "case {i} ({} tjd_ut={} geolat={} iflag={} sid_mode={} retc={})",
            c.hsys, c.tjd_ut, c.geolat, c.iflag, c.sid_mode, c.retc
        );
        let r = eph
            .houses_ex2(c.tjd_ut, flags, c.geolat, c.geolon, hsys)
            .unwrap_or_else(|e| panic!("{label}: houses_ex2 failed: {e}"));
        // ECL_T0 / SSY_PLANE positions are exact: the shift subtracts dvpxe, ayan_t0 (and x00)
        // one at a time like C, not as a pre-summed shift (1 ulp off). The other cases keep
        // 1e-12 for the Sunshine Sun declination, which is 1 ulp off C on the SE1 path.
        let geom = SiderealBits::from_bits_truncate(c.sid_mode.max(0) as u32)
            .intersects(SiderealBits::ECL_T0 | SiderealBits::SSY_PLANE);
        let pos_tol = if geom { 0.0 } else { 1e-12 };
        for h in 1..=c.cusps.len() {
            assert_rel(
                &format!("{label} cusp[{h}]"),
                c.cusps[h - 1],
                r.cusps[h],
                pos_tol,
            );
            assert_rel(
                &format!("{label} cusp_speed[{h}]"),
                c.cusp_speed[h - 1],
                r.cusp_speeds[h],
                1e-12,
            );
        }
        let (a, asp) = (r.ascmc.as_array(), r.ascmc_speeds.as_array());
        for j in 0..8 {
            assert_rel(&format!("{label} ascmc[{j}]"), c.ascmc[j], a[j], pos_tol);
            assert_rel(
                &format!("{label} ascmc_speed[{j}]"),
                c.ascmc_speed[j],
                asp[j],
                1e-12,
            );
        }
    }
}

/// swisseph-rs/188: `houses_ex` is C's `swe_houses_ex` (NULL speed arrays). It must return the
/// same positions as `houses_ex2` bit-for-bit, and zero speeds instead of speeds built without
/// the ayanamsa rate. True Citra exercises the star-based ayanamsa path whose rate sampling the
/// speedless path skips.
#[test]
fn houses_ex_speedless_matches_ex2_positions() {
    let tjd_ut = 2451545.0;
    let (geolat, geolon) = (28.6, 77.2);
    for sid_mode in [
        0,  /* Fagan/Bradley */
        1,  /* Lahiri */
        27, /* True Citra */
    ] {
        let mut config = EphemerisConfig {
            ephe_path: Some(crate::ephe_dir()),
            ..Default::default()
        };
        config.set_sidereal_mode(sid_mode, 0.0, 0.0);
        let eph = Ephemeris::new(config).unwrap();
        for flags in [
            CalcFlags::empty(),
            CalcFlags::SIDEREAL,
            CalcFlags::SIDEREAL | CalcFlags::RADIANS,
        ] {
            for hsys in [
                HouseSystem::Placidus,
                HouseSystem::Koch,
                HouseSystem::Gauquelin,
            ] {
                let label = format!("sid_mode={sid_mode} flags={flags:?} hsys={hsys:?}");
                let ex = eph.houses_ex(tjd_ut, flags, geolat, geolon, hsys).unwrap();
                let ex2 = eph.houses_ex2(tjd_ut, flags, geolat, geolon, hsys).unwrap();
                for i in 0..37 {
                    assert_eq!(
                        ex.cusps[i].to_bits(),
                        ex2.cusps[i].to_bits(),
                        "{label} cusp[{i}]"
                    );
                    assert_eq!(ex.cusp_speeds[i], 0.0, "{label} cusp_speed[{i}]");
                }
                let (a, a2) = (ex.ascmc.as_array(), ex2.ascmc.as_array());
                for i in 0..8 {
                    assert_eq!(a[i].to_bits(), a2[i].to_bits(), "{label} ascmc[{i}]");
                }
                assert_eq!(ex.ascmc_speeds.as_array(), [0.0; 8], "{label} ascmc_speed");
            }
        }
    }
}
