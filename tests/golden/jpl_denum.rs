//! Pre-DE403 JPL files skip the ICRS→J2000 frame bias (swisseph-rs/185).
//!
//! C gates every `swi_bias` on `swi_get_denum(..) >= 403`; DE200 (denum 200) is
//! already FK5/J2000. `swe_calc` is covered by `jpl_moshier_fallback`; this covers
//! the other gated paths: fixstar (FK5 path + step-10 bias with its BARYCTR
//! exception), `swe_calc_pctr`, and osculating `swe_nod_aps`
//! (`swi_plan_for_osc_elem`). Without the gate every value is off by ~23 mas.
//!
//! Skipped, pending unrelated pre-existing gaps that reproduce with de441 too:
//! fixstar BARYCTR (swisseph-rs/186) and JPL osculating nod_aps
//! (swisseph-rs/187). The nod_aps denum gate is therefore unverified until 187.
//! Generator: `tests/c-gen/gen_jpl_denum.c`.
//!
//! de200.eph is not shipped; copy it into `ephe/` (the test panics without it).

use serde::Deserialize;
use swisseph::{Body, CalcFlags, Ephemeris, EphemerisConfig, EphemerisSource};

#[derive(Deserialize)]
struct StarCase {
    star: String,
    jd: f64,
    flags: u32,
    output: [f64; 6],
}

#[derive(Deserialize)]
struct PctrCase {
    body: i32,
    center: i32,
    jd: f64,
    flags: u32,
    output: [f64; 6],
}

#[derive(Deserialize)]
struct Data {
    fixstar: Vec<StarCase>,
    pctr: Vec<PctrCase>,
    /// Consumed once swisseph-rs/187 lands: {body, jd, flags, retflag, outputs[4][6]}.
    nodaps: Vec<serde::de::IgnoredAny>,
}

const POS_EPS: f64 = 1e-9;
/// Deflection-speed class (CLAUDE.md <stateless_tolerance> section 1).
const SPD_EPS: f64 = 1e-7;

/// Planetocentric retarded-time class (tests/golden/pctr.rs, swisseph-rs/99).
const PCTR_EPS: f64 = 3e-8;

fn check(
    label: &str,
    expected: &[f64; 6],
    actual: &[f64; 6],
    (pos_eps, spd_eps): (f64, f64),
    failures: &mut Vec<String>,
) {
    for k in 0..6 {
        let eps = if k < 3 { pos_eps } else { spd_eps };
        let diff = (expected[k] - actual[k]).abs();
        if diff > eps {
            failures.push(format!(
                "{label}[{k}]: C={} Rust={} diff={diff:e}",
                expected[k], actual[k]
            ));
        }
    }
}

#[test]
fn jpl_denum_200_skips_frame_bias_like_c() {
    let data: Data = serde_json::from_str(
        &std::fs::read_to_string(super::golden_data_path("jpl_denum.json")).unwrap(),
    )
    .unwrap();
    let eph = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Jpl,
        ephe_path: Some(crate::ephe_dir()),
        jpl_filename: Some("de200.eph".into()),
        ..EphemerisConfig::default()
    })
    .expect("de200.eph required in ephe/");

    let mut failures = Vec::new();
    let mut fixstars = 0;
    for c in &data.fixstar {
        let flags = CalcFlags::from_bits_truncate(c.flags);
        if flags.contains(CalcFlags::BARYCTR) {
            continue; // swisseph-rs/186
        }
        fixstars += 1;
        let label = format!("fixstar {} jd={} flags={flags:?}", c.star, c.jd);
        match eph.fixstar2(&c.star, c.jd, flags) {
            Ok((_, r)) => check(
                &label,
                &c.output,
                &r.data,
                (POS_EPS, SPD_EPS),
                &mut failures,
            ),
            Err(e) => failures.push(format!("{label}: {e}")),
        }
    }
    for c in &data.pctr {
        let flags = CalcFlags::from_bits_truncate(c.flags);
        let body = Body::try_from(c.body).unwrap();
        let center = Body::try_from(c.center).unwrap();
        let label = format!("pctr {body:?}/{center:?} jd={}", c.jd);
        match eph.calc_pctr(c.jd, body, center, flags) {
            Ok(r) => check(
                &label,
                &c.output,
                &r.data,
                (PCTR_EPS, PCTR_EPS),
                &mut failures,
            ),
            Err(e) => failures.push(format!("{label}: {e}")),
        }
    }
    // data.nodaps: swisseph-rs/187.
    assert!(!data.nodaps.is_empty());
    assert!(
        failures.is_empty(),
        "{} failures:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert_eq!((fixstars, data.pctr.len()), (18, 6));
}
