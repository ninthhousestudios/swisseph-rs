use serde::Deserialize;
use swisseph::sweph_file::{SwissEphFile, evaluate_body, find_file_for_jd, open_ephemeris_files};

#[derive(Deserialize)]
struct EvalCase {
    body_id: i32,
    jd: f64,
    x: f64,
    y: f64,
    z: f64,
    vx: f64,
    vy: f64,
    vz: f64,
    neval: usize,
}

#[derive(Deserialize)]
struct GoldenData {
    cases: Vec<EvalCase>,
}

#[test]
fn evaluate_body_matches_c() {
    let data: GoldenData = serde_json::from_str(
        &std::fs::read_to_string(super::golden_data_path("sweph_eval.json")).unwrap(),
    )
    .unwrap();

    // se3 oracle: C reads the .se3 files, so does this test (swisseph-rs/220).
    let dir = crate::ephe_se3_dir();
    let planet_files = open_ephemeris_files(&dir, "sepl").unwrap();
    let moon_files = open_ephemeris_files(&dir, "semo").unwrap();

    // At sepl_18's tfstart (2378496.5) the first-day rule serves the epoch
    // from sepl_12 — for the Moon too, since in SE3 it lives in sepl_*.se3,
    // whose start is the planet file's; find_file_for_jd ports that rule, so
    // boundary cases are bitwise-exact like every other (swisseph-rs/168).
    let mut tested = 0;
    for case in &data.cases {
        let files: &[SwissEphFile] = if case.body_id == 1 {
            &moon_files
        } else {
            &planet_files
        };
        let file = match find_file_for_jd(files, case.body_id, case.jd, case.jd) {
            Some(f) => f,
            None => continue,
        };
        let (result, neval) = match evaluate_body(file, case.body_id, case.jd, true) {
            Ok(r) => r,
            Err(swisseph::Error::BeyondEphemerisLimits { .. }) => continue,
            Err(e) => panic!("unexpected error for body{}@{}: {e}", case.body_id, case.jd),
        };
        tested += 1;
        let label = format!("body{}@{:.1}", case.body_id, case.jd);

        assert_eq!(neval, case.neval, "{label}:neval");
        super::assert_f64_exact(&format!("{label}:x"), case.x, result[0]);
        super::assert_f64_exact(&format!("{label}:y"), case.y, result[1]);
        super::assert_f64_exact(&format!("{label}:z"), case.z, result[2]);
        super::assert_f64_exact(&format!("{label}:vx"), case.vx, result[3]);
        super::assert_f64_exact(&format!("{label}:vy"), case.vy, result[4]);
        super::assert_f64_exact(&format!("{label}:vz"), case.vz, result[5]);
    }
    assert!(
        tested >= 70,
        "expected at least 70 cases, only tested {tested}"
    );
}

/// 2.10.04 `get_new_segment` fix (swisseph-rs/169): the range check accepts
/// `jd == tfend`, where `(jd - tfstart) / dseg == nndx` indexes one past the
/// last segment. C now clamps to `nndx - 1`; an unclamped read gives garbage
/// (upstream: an asteroid at its upper limit returned r = 38 AU, not 3.5 AU).
/// The position at exactly `tfend` must continue the last segment.
#[test]
fn evaluate_body_at_exact_tfend_uses_last_segment() {
    let dir = crate::ephe_dir();
    let paths = [
        dir.join("sepl_18.se1"),
        dir.join("semo_18.se1"),
        dir.join("seplm06.se1"),
        dir.join("ast0/se00005s.se1"),
    ];
    let mut checked = 0;
    for path in &paths {
        let file = SwissEphFile::open(path).unwrap();
        for planet in file.planets() {
            let id = planet.body_id;
            let label = format!("{}:body{id}@tfend={}", path.display(), planet.tfend);
            let (at_end, _) = evaluate_body(&file, id, planet.tfend, true)
                .unwrap_or_else(|e| panic!("{label}: {e}"));
            let inside = planet.tfend - 1e-3;
            let (near, _) = evaluate_body(&file, id, inside, true).unwrap();
            for i in 0..3 {
                // 1e-3 day of motion: bounded by |v| * 1e-3 plus slack.
                let tol = near[i + 3].abs() * 2e-3 + 1e-9;
                assert!(
                    (at_end[i] - near[i]).abs() <= tol,
                    "{label}: coord {i} at tfend {} vs inside {} (tol {tol})",
                    at_end[i],
                    near[i]
                );
            }
            checked += 1;
        }
    }
    assert!(checked >= 10, "only checked {checked} bodies");
}
