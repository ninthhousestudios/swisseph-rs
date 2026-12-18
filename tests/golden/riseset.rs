use serde::Deserialize;
use swisseph::{Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource, Error, RiseSetFlags};

#[derive(Deserialize)]
struct FullCase {
    geopos: [f64; 3],
    #[allow(dead_code)]
    geopos_name: String,
    body: String,
    tjd_ut: f64,
    rsmi: String,
    retval: i32,
    tret0: f64,
}

#[derive(Deserialize)]
struct DipCase {
    geopos: [f64; 3],
    #[allow(dead_code)]
    geopos_name: String,
    tjd_ut: f64,
    atpress: f64,
    retval: i32,
    tret0: f64,
}

#[derive(Deserialize)]
struct MtransFlagsCase {
    geopos: [f64; 3],
    #[allow(dead_code)]
    geopos_name: String,
    body: String,
    tjd_ut: f64,
    rsmi: String,
    retval: i32,
    tret0: f64,
}

#[derive(Deserialize)]
struct FastCase {
    geopos: [f64; 3],
    #[allow(dead_code)]
    geopos_name: String,
    body: String,
    tjd_ut: f64,
    rsmi: String,
    retval: i32,
    tret0: f64,
}

#[derive(Deserialize)]
struct AsteroidCase {
    geopos: [f64; 3],
    #[allow(dead_code)]
    geopos_name: String,
    body: String,
    tjd_ut: f64,
    rsmi: String,
    iflag: u32,
    retval: i32,
    tret0: f64,
}

#[derive(Deserialize)]
struct GoldenData {
    full: Vec<FullCase>,
    dip: Vec<DipCase>,
    mtrans_flags: Vec<MtransFlagsCase>,
    fast: Vec<FastCase>,
    asteroid: Vec<AsteroidCase>,
    #[serde(default)]
    swiss: Vec<FullCase>,
    #[serde(default)]
    pole: Vec<FullCase>,
}

/// Split generator (swisseph-rs/240), split by section: `asteroid` is Swiss
/// (`riseset_files.json`, its `golden-oracle-files` oracle, read by [`load_files`]); every other
/// section is Moshier (`riseset.json`, se2).
fn load() -> GoldenData {
    crate::load_json("riseset.json")
}

fn load_files() -> GoldenData {
    crate::load_json("riseset_files.json")
}

fn body_of(s: &str) -> Body {
    match s {
        "Sun" => Body::Sun,
        "Moon" => Body::Moon,
        other => panic!("Unknown body: {other}"),
    }
}

fn rsmi_of(s: &str) -> RiseSetFlags {
    match s {
        "RISE" => RiseSetFlags::RISE,
        "SET" => RiseSetFlags::SET,
        "MTRANSIT" => RiseSetFlags::MTRANSIT,
        "ITRANSIT" => RiseSetFlags::ITRANSIT,
        other => panic!("Unknown rsmi: {other}"),
    }
}

#[test]
fn full() {
    let data = load();
    let ephe = Ephemeris::new(crate::se2_config()).unwrap();
    for (i, c) in data.full.iter().enumerate() {
        let body = body_of(&c.body);
        let rsmi = rsmi_of(&c.rsmi) | RiseSetFlags::FORCE_SLOW;
        let label = format!(
            "full[{i}][geopos={:?},body={},tjd_ut={},rsmi={}]",
            c.geopos, c.body, c.tjd_ut, c.rsmi
        );
        let actual = ephe.rise_trans_true_hor(
            c.tjd_ut,
            body,
            None,
            CalcFlags::MOSEPH,
            rsmi,
            c.geopos,
            1013.25,
            15.0,
            0.0,
        );
        if c.retval == -2 {
            match actual {
                Err(Error::CircumpolarBody) => {}
                other => panic!("{label}: expected CircumpolarBody, got {other:?}"),
            }
        } else {
            let result = actual.unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));
            super::assert_f64_eps(&format!("{label}.time"), c.tret0, result.time, 1e-6);
        }
    }
}

/// Covers the `horhgt == -100` auto-dip sentinel combined with `atpress == 0`: calc_dip must
/// receive `atpress` unmodified (not routed through the atpress-auto-estimate used elsewhere),
/// per swecl.c:4415-4416.
#[test]
fn dip() {
    let data = load();
    let ephe = Ephemeris::new(crate::se2_config()).unwrap();
    for (i, c) in data.dip.iter().enumerate() {
        let label = format!(
            "dip[{i}][geopos={:?},tjd_ut={},atpress={}]",
            c.geopos, c.tjd_ut, c.atpress
        );
        let actual = ephe.rise_trans_true_hor(
            c.tjd_ut,
            Body::Sun,
            None,
            CalcFlags::MOSEPH,
            RiseSetFlags::RISE
                | RiseSetFlags::NO_REFRACTION
                | RiseSetFlags::DISC_CENTER
                | RiseSetFlags::FORCE_SLOW,
            c.geopos,
            c.atpress,
            15.0,
            -100.0,
        );
        if c.retval == -2 {
            match actual {
                Err(Error::CircumpolarBody) => {}
                other => panic!("{label}: expected CircumpolarBody, got {other:?}"),
            }
        } else {
            let result = actual.unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));
            super::assert_f64_eps(&format!("{label}.time"), c.tret0, result.time, 1e-6);
        }
    }
}

/// `swe_rise_trans`'s fast path (`rise_set_fast`), dispatched via `Ephemeris::rise_trans`.
/// Also sanity-checks that the fast and full algorithms agree to ~1e-5 day for the same inputs.
#[test]
fn fast() {
    let data = load();
    let ephe = Ephemeris::new(crate::se2_config()).unwrap();
    for (i, c) in data.fast.iter().enumerate() {
        let body = body_of(&c.body);
        let rsmi = rsmi_of(&c.rsmi);
        let label = format!(
            "fast[{i}][geopos={:?},body={},tjd_ut={},rsmi={}]",
            c.geopos, c.body, c.tjd_ut, c.rsmi
        );
        let actual = ephe.rise_trans(
            c.tjd_ut,
            body,
            None,
            CalcFlags::MOSEPH,
            rsmi,
            c.geopos,
            1013.25,
            15.0,
        );
        assert_eq!(c.retval, 0, "{label}: unexpected non-OK C retval");
        let result = actual.unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));
        super::assert_f64_eps(&format!("{label}.time"), c.tret0, result.time, 1e-6);

        let full = ephe
            .rise_trans_true_hor(
                c.tjd_ut,
                body,
                None,
                CalcFlags::MOSEPH,
                rsmi,
                c.geopos,
                1013.25,
                15.0,
                0.0,
            )
            .unwrap_or_else(|e| panic!("{label}: full algorithm unexpected error {e}"));
        super::assert_f64_eps(
            &format!("{label}.fast_vs_full"),
            full.time,
            result.time,
            1e-5,
        );
    }
}

/// Covers `calc_mer_trans` with `SEFLG_NONUT | SEFLG_TRUEPOS` set on `epheflag`: C masks
/// `epheflag` down to `SEFLG_EPHMASK` only for meridian transits (swecl.c:4701), dropping
/// NONUT/TRUEPOS -- unlike the rise/set branch, which keeps them (swecl.c:4425).
#[test]
fn mtrans_flags() {
    let data = load();
    let ephe = Ephemeris::new(crate::se2_config()).unwrap();
    for (i, c) in data.mtrans_flags.iter().enumerate() {
        let body = body_of(&c.body);
        let rsmi = rsmi_of(&c.rsmi);
        let label = format!(
            "mtrans_flags[{i}][geopos={:?},body={},tjd_ut={},rsmi={}]",
            c.geopos, c.body, c.tjd_ut, c.rsmi
        );
        let actual = ephe.rise_trans_true_hor(
            c.tjd_ut,
            body,
            None,
            CalcFlags::MOSEPH | CalcFlags::NONUT | CalcFlags::TRUEPOS,
            rsmi,
            c.geopos,
            1013.25,
            15.0,
            0.0,
        );
        if c.retval == -2 {
            match actual {
                Err(Error::CircumpolarBody) => {}
                other => panic!("{label}: expected CircumpolarBody, got {other:?}"),
            }
        } else {
            let result = actual.unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));
            super::assert_f64_eps(&format!("{label}.time"), c.tret0, result.time, 1e-6);
        }
    }
}

/// Rise/set/transit for numbered asteroid Eros (433) via SWIEPH, exercising `disc_diameter_m`'s
/// asteroid-metadata branch.
#[test]
fn asteroid() {
    let data = load_files();
    assert!(!data.asteroid.is_empty());
    let ephe = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        asteroid_numbers: vec![433],
        ..crate::files_config("riseset")
    })
    .unwrap();
    for (i, c) in data.asteroid.iter().enumerate() {
        let body = Body::asteroid(433).unwrap();
        let rsmi = rsmi_of(&c.rsmi) | RiseSetFlags::FORCE_SLOW;
        let flags = CalcFlags::from_bits_truncate(c.iflag);
        let label = format!(
            "asteroid[{i}][body={},tjd_ut={},rsmi={}]",
            c.body, c.tjd_ut, c.rsmi
        );
        let actual = ephe.rise_trans_true_hor(
            c.tjd_ut, body, None, flags, rsmi, c.geopos, 1013.25, 15.0, 0.0,
        );
        if c.retval == -2 {
            match actual {
                Err(Error::CircumpolarBody) => {}
                other => panic!("{label}: expected CircumpolarBody, got {other:?}"),
            }
        } else {
            let result = actual.unwrap_or_else(|e| panic!("{label}: unexpected error {e}"));
            super::assert_f64_eps(&format!("{label}.time"), c.tret0, result.time, 1e-6);
        }
    }
}

/// `swe_rise_trans` (dispatcher) on SWIEPH against SE3 (swisseph-rs/235): the fast-method
/// latitude limits 56°/63° (D42; lat 58 and 64 straddle them) and the transit step
/// `mdd / (360.985647 - ra_speed)` with fixed stars recomputed every iteration (D43). Also
/// checks the cases discriminate: under SE 2.10.04's `rise_trans` semantics some must miss.
#[test]
fn swiss() {
    let data = load_files();
    assert!(!data.swiss.is_empty());
    let run = |se2: bool| -> Vec<String> {
        let mut cfg = EphemerisConfig {
            ephemeris_source: EphemerisSource::Swiss,
            ..crate::files_config("riseset")
        };
        cfg.se2_semantics.rise_trans = se2;
        let ephe = Ephemeris::new(cfg).unwrap();
        let mut failures = Vec::new();
        for (i, c) in data.swiss.iter().enumerate() {
            let (body, star) = match c.body.as_str() {
                "Jupiter" => (Body::Jupiter, None),
                "Polaris" | "Sirius" => (Body::Sun, Some(c.body.as_str())),
                b => (body_of(b), None),
            };
            let label = format!(
                "swiss[{i}][{},{},tjd_ut={},{}]",
                c.geopos_name, c.body, c.tjd_ut, c.rsmi
            );
            let actual = ephe.rise_trans(
                c.tjd_ut,
                body,
                star,
                CalcFlags::SWIEPH,
                rsmi_of(&c.rsmi),
                c.geopos,
                1013.25,
                15.0,
            );
            match (c.retval, actual) {
                (-2, Err(Error::CircumpolarBody)) => {}
                (0, Ok(r)) if (r.time - c.tret0).abs() <= 1e-6 => {}
                (_, other) => failures.push(format!(
                    "{label}: expected retval {} tret0 {}, got {other:?}",
                    c.retval, c.tret0
                )),
            }
        }
        failures
    };
    let failures = run(false);
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    let se2_failures = run(true);
    assert!(
        se2_failures
            .iter()
            .any(|f| f.contains("lat58") && f.contains("Moon")),
        "D42 not exercised: {se2_failures:#?}"
    );
    assert!(
        se2_failures
            .iter()
            .any(|f| f.contains("Polaris") && f.contains("TRANSIT")),
        "D43 not exercised: {se2_failures:#?}"
    );
}

/// `swe_rise_trans_true_hor` at or near a pole on SWIEPH (swisseph-rs/281). At lat +-90 the
/// altitude is flat and the culmination times are NaN or inf; C 3.02 never inserts those into
/// the mesh and keeps at most 4 culminations. The port inserted them and returned `Ok(inf)`.
#[test]
fn pole() {
    let data = load_files();
    assert!(!data.pole.is_empty());
    let cfg = EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ..crate::files_config("riseset")
    };
    let ephe = Ephemeris::new(cfg).unwrap();
    for (i, c) in data.pole.iter().enumerate() {
        let star = (c.body != "Sun").then_some(c.body.as_str());
        let label = format!(
            "pole[{i}][lat={},{},tjd_ut={},{}]",
            c.geopos[1], c.body, c.tjd_ut, c.rsmi
        );
        let actual = ephe.rise_trans_true_hor(
            c.tjd_ut,
            Body::Sun,
            star,
            CalcFlags::SWIEPH,
            rsmi_of(&c.rsmi) | RiseSetFlags::FORCE_SLOW,
            c.geopos,
            1013.25,
            15.0,
            0.0,
        );
        match (c.retval, actual) {
            (-2, Err(Error::CircumpolarBody)) => {}
            (0, Ok(r)) => super::assert_f64_exact(&format!("{label}.time"), c.tret0, r.time),
            (_, other) => panic!("{label}: expected retval {}, got {other:?}", c.retval),
        }
    }
}

/// Fixed-star rise with `GEOCTR_NO_ECL_LAT` (swisseph-rs/286): checked against an independent
/// brute-force root of the refracted altitude, NOT against C. C's `rise_app_height` writes the
/// equatorial `swe_azalt_rev` round trip of each refracted sample back into the star's `xc`
/// (swecl.c:4581), which with this flag holds ECLIPTIC coordinates, so every later sample
/// reads RA/dec as lon (lat zeroed) and C's rise times are off by up to ~0.2 day. The port
/// keeps the ecliptic position, so its result is the true crossing: the first time after
/// `tjd_ut` at which the apparent altitude of the zero-latitude ecliptic point rises through
/// the horizon.
#[test]
fn geoctr_no_ecl_lat_star() {
    use swisseph::AzAltDir;
    let ephe = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ..crate::files_config("riseset")
    })
    .unwrap();
    let geopos = [10.0, 47.0, 0.0];
    let (atpress, attemp) = (1013.25, 15.0);
    let mut checked = 0;
    for star in ["Aldebaran", "Spica", "Regulus", "Mintaka"] {
        for k in 0..10 {
            let tjd_ut = 2460000.5 + f64::from(k) * 37.3;
            let label = format!("{star}@{tjd_ut}");
            let r = ephe
                .rise_trans(
                    tjd_ut,
                    Body::Sun,
                    Some(star),
                    CalcFlags::SWIEPH,
                    RiseSetFlags::RISE | RiseSetFlags::GEOCTR_NO_ECL_LAT | RiseSetFlags::FORCE_SLOW,
                    geopos,
                    atpress,
                    attemp,
                )
                .unwrap_or_else(|e| panic!("{label}: {e:?}"));

            // Reference: the star's geocentric ecliptic longitude at the ET of `tjd_ut` (as
            // the search fixes it once), latitude zeroed by the flag.
            let lon = ephe
                .fixstar2_ut(star, tjd_ut, CalcFlags::SWIEPH)
                .unwrap()
                .1
                .data[0];
            let h = |t: f64| {
                ephe.azalt(
                    t,
                    AzAltDir::EclToHor,
                    geopos,
                    atpress,
                    attemp,
                    0.0065,
                    [lon, 0.0],
                )[2]
            };
            let step = 1.0 / 1440.0;
            let (mut a, mut b) = (tjd_ut, tjd_ut + step);
            while !(h(a) < 0.0 && h(b) >= 0.0) {
                a = b;
                b += step;
                assert!(b < tjd_ut + 1.5, "{label}: reference found no rise");
            }
            for _ in 0..60 {
                let m = 0.5 * (a + b);
                if h(m) < 0.0 { a = m } else { b = m }
            }
            let dt = (r.time - a).abs();
            assert!(
                dt < 1e-6,
                "{label}: port {} vs reference {a}: {dt:e} day",
                r.time
            );
            checked += 1;
        }
    }
    assert_eq!(checked, 40);
}
