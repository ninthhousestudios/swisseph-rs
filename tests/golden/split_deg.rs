//! Golden tests for `swe_split_deg` with `SE_SPLIT_DEG_NAKSHATRA` (swisseph-rs/216).
//! Data: `tests/c-gen/gen_split_deg.c`.

use serde::Deserialize;
use swisseph::flags::SplitDegFlags;
use swisseph::math;
use swisseph::types::SiderealMode;

#[derive(Deserialize)]
struct Case {
    /// -1 = `swe_set_sid_mode` never called (C default state).
    sid_mode: i32,
    ddeg: f64,
    flags: u32,
    deg: i32,
    min: i32,
    sec: i32,
    secfr: f64,
    sign: i32,
}

#[derive(Deserialize)]
struct Data {
    cases: Vec<Case>,
}

#[test]
fn golden_split_deg_nakshatra() {
    let raw = std::fs::read_to_string(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/golden-data/split_deg.json"),
    )
    .expect("split_deg.json readable");
    let data: Data = serde_json::from_str(&raw).expect("split_deg.json parses");
    assert!(!data.cases.is_empty());
    for (i, c) in data.cases.iter().enumerate() {
        let flags = SplitDegFlags::from_bits(c.flags).expect("known split-deg flags");
        let mode = if c.sid_mode < 0 {
            None
        } else {
            Some(SiderealMode::try_from(c.sid_mode).expect("known sidereal mode"))
        };
        let actual = math::split_degrees_for_mode(c.ddeg, flags, mode);
        let label = format!(
            "split_deg[{i}](ddeg={}, flags={:#x}, sid_mode={})",
            c.ddeg, c.flags, c.sid_mode
        );
        assert_eq!(actual.degrees, c.deg, "{label}: degrees");
        assert_eq!(actual.minutes, c.min, "{label}: minutes");
        assert_eq!(actual.seconds, c.sec, "{label}: seconds");
        super::assert_f64_exact(&format!("{label}: secfr"), c.secfr, actual.second_fraction);
        assert_eq!(actual.sign, c.sign, "{label}: sign");
        if mode.is_none() {
            let default = math::split_degrees(c.ddeg, flags);
            assert_eq!(default, actual, "{label}: split_degrees == default mode");
        }
    }
}
