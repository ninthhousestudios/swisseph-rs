//! The Moshier backend shares the SE3 apparent-speed terms (swisseph-rs/229: D1 light-time
//! step, D2 aberration speed, D3 obliquity rate, D13 precession speed). SE3 has no Moshier, so
//! no C oracle covers that combination (docs/golden-testing.md § "No-oracle combinations").
//! Checked compositionally: the SE2 -> SE3 change of every speed component must be the same on
//! Moshier as on the Swiss backend (which the se3 suites check against SE3 C). The change is
//! 3e-6..1.5e-5 deg/day in latitude speed; Moshier's own speeds differ from DE441's by up to
//! ~2e-6 deg/day, but that difference is the same under both semantics (measured <= 1e-8).

use swisseph::types::{Body, EphemerisSource};
use swisseph::{CalcFlags, Ephemeris, EphemerisConfig};

const EPOCHS: [f64; 4] = [2451545.0, 2415020.5, 2460600.5, 2378496.5];

fn speeds(eph: &Ephemeris, jd: f64, body: Body, flags: CalcFlags) -> [f64; 3] {
    let d = eph
        .calc(jd, body, CalcFlags::SPEED | flags)
        .unwrap_or_else(|e| panic!("{body:?} at {jd}: {e}"))
        .data;
    [d[3], d[4], d[5]]
}

#[test]
fn moshier_se3_speed_change_matches_swiss() {
    let moshier = Ephemeris::new(EphemerisConfig::default()).expect("Moshier");
    let moshier_se2 = Ephemeris::new(crate::se2_config()).expect("Moshier, SE2 semantics");
    let swiss = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ..crate::se3_config()
    })
    .expect("Swiss, SE3 files");
    let swiss_se2 = Ephemeris::new(EphemerisConfig {
        ephemeris_source: EphemerisSource::Swiss,
        ephe_path: Some(crate::ephe_dir()),
        ..crate::se2_config()
    })
    .expect("Swiss, SE2 semantics");

    // Ecliptic of date (D1-D3, D13) and EQUATORIAL (no D3: only D1, D2, D13). Mercury and
    // Venus exercise the Moshier niter=0 light-time form with a fast-changing light-time.
    for flags in [CalcFlags::empty(), CalcFlags::EQUATORIAL] {
        for jd in EPOCHS {
            for body in [
                Body::Sun,
                Body::Mercury,
                Body::Venus,
                Body::Mars,
                Body::Jupiter,
            ] {
                let m3 = speeds(&moshier, jd, body, flags);
                let m2 = speeds(&moshier_se2, jd, body, flags);
                let s3 = speeds(&swiss, jd, body, flags);
                let s2 = speeds(&swiss_se2, jd, body, flags);
                for k in 0..3 {
                    let moshier_change = m3[k] - m2[k];
                    let swiss_change = s3[k] - s2[k];
                    assert!(
                        (moshier_change - swiss_change).abs() < 5e-8,
                        "{body:?} at {jd} {flags:?} speed [{}]: SE3 change Moshier \
                         {moshier_change:e}, Swiss {swiss_change:e}",
                        k + 3
                    );
                }
                // The probe discriminates: the ecliptic latitude-speed change (D3) is far
                // above the bound.
                if flags.is_empty() {
                    assert!(
                        (m3[1] - m2[1]).abs() > 1e-6,
                        "{body:?} at {jd}: latitude-speed change {:e}",
                        m3[1] - m2[1]
                    );
                }
            }
        }
    }
}
