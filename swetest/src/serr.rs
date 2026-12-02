//! C swetest's `serr_warn` for plaus_iflag's JPLHOR notice (swisseph-rs/191).
//!
//! plaus_iflag (sweph.c:6394) writes "JPL Horizons mode ... only with the JPL file;
//! ignored" into `serr` on every `swe_calc` that requests JPLHOR[_APPROX] without the
//! JPL file. Whether that text is still in `serr` when the call returns depends on
//! global C state, and swetest copies the first non-empty `serr` into `serr_warn`
//! (swetest.c:1814). Two things wipe it:
//!
//! - opening an ephemeris file: sweph.c:2396 clears `serr` after a successful file
//!   search. C keeps one open file per slot (`swed.fidat[ifno]`) for the whole run, so
//!   only a calc whose date needs a different file than the slot holds clears it.
//! - `lunar_osc_elem` (true node, osculating apogee) clears it unconditionally
//!   (sweph.c:5531); `swe_pheno`, `swe_fixstar_mag`, `swe_deltat_ex` and
//!   `swe_time_equ`, called after the `swe_calc`, overwrite it.
//!
//! The asteroid path saves the Earth step's `serr` into `serr2`, clears `serr` before
//! reading the asteroid file and restores it as "sun: <text>" (sweph.c:1115-1143).
//!
//! The library is stateless, so this models C's planet and moon file slots here.
//! Verified against C 2.10.04 swetest one `-p` list at a time (e.g. `-p0` silent,
//! `-p01`/`-p0 -n2`/`-p0 -emos` warn, `-pt0`/`-pt1` silent, `-p0D` warns with "sun: ").

use std::path::PathBuf;

use swisseph::Ephemeris;
use swisseph::flags::CalcFlags;
use swisseph::types::{Body, FileDataKind};

use crate::args::{BodySpec, SweTestArgs};
use crate::compute::resolve_body;

const JPLHOR_IGNORED: &str =
    "JPL Horizons mode (SEFLG_JPLHOR, SEFLG_JPLHOR_APPROX) only with the JPL file; ignored";

/// The SE1 files C's planet (`fidat[0]`) and moon (`fidat[1]`) slots hold.
#[derive(Default)]
pub(crate) struct OpenFiles {
    planet: Option<PathBuf>,
    moon: Option<PathBuf>,
}

/// Which file slots a C calc reads.
#[derive(Clone, Copy)]
enum Slots {
    None,
    /// `lunar_osc_elem` reads only the moon file.
    Moon,
    /// Any calc that evaluates the Earth (sepl + semo: Earth = EMB - Moon).
    PlanetAndMoon,
}

impl OpenFiles {
    /// Point `slot` at the file serving `tjd`; true if that is a newly opened file.
    fn open(slot: &mut Option<PathBuf>, eph: &Ephemeris, kind: FileDataKind, tjd: f64) -> bool {
        let Some(fd) = eph.file_data(kind, tjd) else {
            return false;
        };
        if slot.as_ref() == Some(&fd.path) {
            return false;
        }
        *slot = Some(fd.path);
        true
    }

    /// Record the files a calc at `tjd` reads; true if C would have opened one.
    fn touch(&mut self, eph: &Ephemeris, slots: Slots, tjd: f64) -> bool {
        match slots {
            Slots::None => false,
            Slots::Moon => Self::open(&mut self.moon, eph, FileDataKind::Moon, tjd),
            Slots::PlanetAndMoon => {
                let planet = Self::open(&mut self.planet, eph, FileDataKind::Planet, tjd);
                let moon = Self::open(&mut self.moon, eph, FileDataKind::Moon, tjd);
                planet || moon
            }
        }
    }

    /// Record the files read by the `-d` reference body's `swe_calc`. Its `serr` is
    /// never copied into `serr_warn` (swetest.c:1819), but its file opens persist.
    pub(crate) fn touch_diff_body(&mut self, eph: &Ephemeris, body: Option<Body>, tjd: f64) {
        if let Some(b) = body {
            self.touch(eph, body_slots(b), tjd);
        }
    }

    /// The `serr` C's swetest is left with after computing `spec`, when plaus_iflag
    /// strips JPLHOR for want of the JPL file. Updates the slot model either way.
    pub(crate) fn jplhor_ignored_serr(
        &mut self,
        eph: &Ephemeris,
        spec: &BodySpec,
        args: &SweTestArgs,
        iflag: CalcFlags,
        tjd_tt: f64,
    ) -> Option<String> {
        let body = resolve_body(spec, args);
        let fmt = args.format.as_str();
        if skipped_by_c(spec, body, iflag, args.orbital_elements) {
            return None;
        }
        let slots = match spec {
            BodySpec::Labels => return None,
            // The -xs/-xv/-xz bodies by spec: C computes them even where this port
            // fails to resolve the number.
            BodySpec::FixedStar
            | BodySpec::TimeEquation
            | BodySpec::Asteroid
            | BodySpec::PlanetMoon
            | BodySpec::Fictitious => Slots::PlanetAndMoon,
            BodySpec::DeltaT | BodySpec::SiderealTime | BodySpec::Ayanamsha => Slots::None,
            _ => body.map_or(Slots::None, body_slots),
        };
        let opened = self.touch(eph, slots, tjd_tt);
        // A topocentric body that reads the files gets its observer from
        // swi_get_observer, whose swe_deltat_ex clears serr (sweph.c:7658,
        // swephlib.c:2733); the mean node/apogee and interpolated apsides do not.
        let observer = iflag.contains(CalcFlags::TOPOCTR) && matches!(slots, Slots::PlanetAndMoon);
        let overwritten = observer
            || match spec {
                BodySpec::DeltaT | BodySpec::TimeEquation => true,
                BodySpec::FixedStar => fmt.contains('='),
                _ => fmt.contains(['+', '-', '*', '/', '=']),
            };
        if opened || overwritten {
            return None;
        }
        match body {
            Some(Body::TrueNode | Body::OscuApogee) => None,
            _ if matches!(spec, BodySpec::Asteroid) => Some(format!("sun: {JPLHOR_IGNORED}")),
            Some(b) if is_asteroid(b) => Some(format!("sun: {JPLHOR_IGNORED}")),
            _ => Some(JPLHOR_IGNORED.to_owned()),
        }
    }
}

fn body_slots(body: Body) -> Slots {
    match body {
        Body::MeanNode
        | Body::MeanApogee
        | Body::IntpApogee
        | Body::IntpPerigee
        | Body::EclipticNutation => Slots::None,
        Body::TrueNode | Body::OscuApogee => Slots::Moon,
        _ => Slots::PlanetAndMoon,
    }
}

/// Bodies on sweph.c's `do_asteroid` path.
fn is_asteroid(body: Body) -> bool {
    matches!(
        body,
        Body::Chiron
            | Body::Pholus
            | Body::Ceres
            | Body::Pallas
            | Body::Juno
            | Body::Vesta
            | Body::Asteroid(_)
    )
}

/// The bodies C's main loop `continue`s past without any calc (swetest.c:1696-1708).
fn skipped_by_c(
    spec: &BodySpec,
    body: Option<Body>,
    iflag: CalcFlags,
    orbital_elements: bool,
) -> bool {
    if !matches!(spec, BodySpec::Planet(_)) {
        return false;
    }
    let node_or_apogee = matches!(
        body,
        Some(Body::MeanNode | Body::TrueNode | Body::MeanApogee | Body::OscuApogee)
    );
    if iflag.contains(CalcFlags::HELCTR) {
        node_or_apogee || body == Some(Body::Sun)
    } else if iflag.contains(CalcFlags::BARYCTR) {
        node_or_apogee
    } else {
        body == Some(Body::Earth) && !orbital_elements
    }
}

// ---------------------------------------------------------------------------
// The `serr` of a failed swe_calc (swetest.c:1798-1813, swisseph-rs/198)
// ---------------------------------------------------------------------------

/// C's `ipl` whitelist for printing a failed calc's `error: <serr>` line
/// (swetest.c:1799-1808). Others (mean/osculating apogee, Earth, 23..39) fail silently
/// but still update `serr_save`.
pub(crate) fn prints_calc_error(spec: &BodySpec, ipl: i32) -> bool {
    // Sun..Pluto, nodes (and FIXSTAR = -10); Chiron..Vesta, interpolated apsides;
    // Cupido..SE_FICT_MAX; planetary moons and asteroids; the -py time equation.
    use swisseph::constants::{FICT_MAX, FICT_OFFSET, PLMOON_OFFSET};
    matches!(spec, BodySpec::FixedStar | BodySpec::TimeEquation)
        || ipl <= 11
        || (15..=22).contains(&ipl)
        || (FICT_OFFSET..=FICT_MAX).contains(&ipl)
        || ipl >= PLMOON_OFFSET
}

/// C's `jd_and_date` (sweph.c:2237): "JD 2451545.0 = 01.01.2000[j][ h:mm:ss TT]".
fn jd_and_date(tjd: f64) -> String {
    let mut s = if (tjd * 10.0 - (tjd * 10.0 + 0.5).floor()).abs() < 1e-6 {
        format!("JD {tjd:.1} = ")
    } else {
        format!("JD {tjd:.6} = ")
    };
    let cal = crate::compute::calendar_for_jd(tjd);
    let (y, m, d, hour) = swisseph::date::revjul(tjd, cal);
    s.push_str(&format!("{d:02}.{m:02}.{y:04}"));
    if cal == swisseph::types::CalendarType::Julian {
        s.push('j');
    }
    if hour != 0.0 {
        let p = swisseph::math::split_degrees(hour, swisseph::flags::SplitDegFlags::ROUND_SEC);
        s.push_str(&format!(
            " {}:{:02}:{:02} TT",
            p.degrees, p.minutes, p.seconds
        ));
    }
    s
}

/// The ephemeris path as C's `swe_set_ephe_path` stores it: with a trailing `/`.
fn ephe_path_display(args: &SweTestArgs) -> String {
    let mut p = args.ephe_dir.clone().unwrap_or_else(|| ".".to_owned());
    if !p.ends_with('/') {
        p.push('/');
    }
    p
}

/// The `serr` C's swe_calc leaves for `spec` when this port's calc fails with `err`
/// (`None`: this port could not resolve the body number, which C rejects in
/// swe_calc as an illegal planet number). Falls back to the Rust error text where
/// the C wording is not modelled.
pub(crate) fn calc_serr(
    spec: &BodySpec,
    ipl: i32,
    err: Option<&swisseph::Error>,
    args: &SweTestArgs,
    tjd_tt: f64,
) -> String {
    use swisseph::Error;
    use swisseph::constants::{
        CHIRON_END, CHIRON_START, MOSHLUEPH_END, MOSHLUEPH_START, PHOLUS_END, PHOLUS_START,
    };
    let Some(err) = err else {
        return format!("illegal planet number {ipl}.");
    };
    let body = resolve_body(spec, args);
    match (err, body) {
        (Error::EphemerisNotAvailable { .. }, Some(Body::Asteroid(_))) => {
            asteroid_serr(ipl - swisseph::constants::AST_OFFSET, args, tjd_tt)
        }
        (Error::BeyondEphemerisLimits { jd_tt, .. }, Some(b @ (Body::Chiron | Body::Pholus))) => {
            let (name, start, end) = if b == Body::Chiron {
                ("Chiron", CHIRON_START, CHIRON_END)
            } else {
                ("Pholus", PHOLUS_START, PHOLUS_END)
            };
            format!(
                "{name} not available at {}; restricted to {} - {}",
                jd_and_date(*jd_tt),
                jd_and_date(start),
                jd_and_date(end)
            )
        }
        (
            Error::BeyondEphemerisLimits { jd_tt, start, end },
            Some(Body::IntpApogee | Body::IntpPerigee),
        ) => {
            format!(
                "interpolated apsides not available at {}; restricted to {} - {}",
                jd_and_date(*jd_tt),
                jd_and_date(*start),
                jd_and_date(*end)
            )
        }
        (Error::BeyondEphemerisLimits { jd_tt, start, end }, Some(b))
            if *start == MOSHLUEPH_START && *end == MOSHLUEPH_END =>
        {
            let which = if matches!(
                b,
                Body::Moon | Body::TrueNode | Body::OscuApogee | Body::MeanNode | Body::MeanApogee
            ) {
                "Moshier's Moon range"
            } else {
                "Moshier planet range"
            };
            format!("jd {jd_tt:.6} outside {which} {start:.2} .. {end:.2} ")
        }
        // The file backend's sentinel range: no file serves the date and C did not
        // fall back to Moshier (outside its window), so sweph() returned its serr.
        (Error::BeyondEphemerisLimits { jd_tt, start, end }, Some(b))
            if *start == 0.0
                && *end == 0.0
                && matches!(
                    b,
                    Body::Sun
                        | Body::Earth
                        | Body::Moon
                        | Body::Mercury
                        | Body::Venus
                        | Body::Mars
                        | Body::Jupiter
                        | Body::Saturn
                        | Body::Uranus
                        | Body::Neptune
                        | Body::Pluto
                        | Body::TrueNode
                        | Body::OscuApogee
                ) =>
        {
            // The node/apogee read the Moon file first (swemoon) and name it by the
            // failing sample's date; everything else opens the planet file for the
            // Earth/barycentric Sun first, chosen by the calc date.
            if matches!(b, Body::TrueNode | Body::OscuApogee) {
                planet_file_serr(true, args, *jd_tt)
            } else {
                planet_file_serr(false, args, tjd_tt)
            }
        }
        (Error::FileFormat(msg), Some(Body::Fictitious(_)))
            if msg.starts_with("elements for planet") =>
        {
            // swemplan.c:756/904: the line counter has run to the end of seorbel.txt.
            let path =
                std::path::Path::new(args.ephe_dir.as_deref().unwrap_or(".")).join("seorbel.txt");
            let iline = std::fs::read_to_string(path).map_or(0, |s| s.lines().count());
            format!(
                "error in file seorbel.txt, line {iline:7}: elements for planet {:7} not found",
                ipl - swisseph::constants::FICT_OFFSET
            )
        }
        // sweph.c:8383: C's text ends in a newline, printed as an empty line.
        (Error::CError(msg), _) if msg.ends_with("must not be identical") => format!("{msg}\n"),
        (Error::FileFormat(msg), _) if msg.starts_with("star not found: ") => {
            // sweph.c:7907
            format!("star {} not found", &msg["star not found: ".len()..])
        }
        _ => err.to_string(),
    }
}

/// sweph.c:2385-2393 (file named for `tjd` not installed) or sweph.c:2472-2503
/// (installed, `tjd` outside its range) for the planet or Moon file.
fn planet_file_serr(moon: bool, args: &SweTestArgs, tjd: f64) -> String {
    let name = swisseph::sweph_file::century_file_name(tjd, moon);
    let path = std::path::Path::new(args.ephe_dir.as_deref().unwrap_or(".")).join(&name);
    match swisseph::sweph_file::SwissEphFile::open(&path) {
        Ok(f) => {
            let (t0, t1) = f.header().time_range;
            let lim = if tjd < t0 {
                format!("{} < lower limit {};", jd_and_date(tjd), jd_and_date(t0))
            } else {
                format!("{} > upper limit {};", jd_and_date(tjd), jd_and_date(t1))
            };
            let kind = if moon { "moon" } else { "planets" };
            format!("{kind} eph. file ({name}): {lim}")
        }
        Err(_) => format!(
            "SwissEph file '{name}' not found in PATH '{}'",
            ephe_path_display(args)
        ),
    }
}

/// sweph.c:2637 (no file) or sweph.c:2480-2500 (file present, date outside its range).
fn asteroid_serr(mpc: i32, args: &SweTestArgs, tjd: f64) -> String {
    let dir = std::path::Path::new(args.ephe_dir.as_deref().unwrap_or("."));
    let stem = swisseph::sweph_file::asteroid_file_stem(mpc);
    match swisseph::sweph_file::open_asteroid_file(dir, mpc) {
        // C names the file it generated (the long name), not the one it opened.
        Ok(f) => {
            let (t0, t1) = f.header().time_range;
            let lim = if tjd < t0 {
                format!("{} < lower limit {};", jd_and_date(tjd), jd_and_date(t0))
            } else {
                format!("{} > upper limit {};", jd_and_date(tjd), jd_and_date(t1))
            };
            format!("asteroid No. {mpc} ({stem}.se1): {lim}")
        }
        Err(_) => {
            format!(
                "SwissEph file '{stem}s.se1' not found in PATH '{}'",
                ephe_path_display(args)
            )
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::args::parse_args;

    /// The `serr_warn` C 2.10.04 swetest prints for `-b1.1.2000 -jplhor <opts>` with
    /// `steps` dates (days after 1.1.2000), the body loop of compute.rs without output.
    fn first_warning(opts: &[&str], steps: &[f64]) -> Option<String> {
        let edir = format!("-edir{}/../ephe", env!("CARGO_MANIFEST_DIR"));
        let argv: Vec<String> = ["swetest", edir.as_str(), "-b1.1.2000", "-jplhor"]
            .iter()
            .chain(opts)
            .map(|s| (*s).to_owned())
            .collect();
        let args = parse_args(&argv).expect("valid swetest args");
        let eph = Ephemeris::new(args.to_ephemeris_config()).expect("ephemeris opens");
        let iflag = args.build_iflag();
        let mut files = OpenFiles::default();
        let mut warn = None;
        for dt in steps {
            for spec in args.body_specs() {
                let serr = files.jplhor_ignored_serr(&eph, &spec, &args, iflag, 2451544.5 + dt);
                warn = warn.or(serr);
            }
        }
        warn
    }

    const W: &str = JPLHOR_IGNORED;

    #[test]
    fn file_opening_calc_clears_the_notice() {
        assert_eq!(first_warning(&["-p0"], &[0.0]), None);
        assert_eq!(first_warning(&["-p1"], &[0.0]), None);
        assert_eq!(first_warning(&["-p01"], &[0.0]).as_deref(), Some(W));
        assert_eq!(first_warning(&["-p0"], &[0.0, 1.0]).as_deref(), Some(W));
        assert_eq!(first_warning(&["-p0", "-emos"], &[0.0]).as_deref(), Some(W));
    }

    #[test]
    fn a_new_600_year_file_clears_it_again() {
        // 2000, 2400 (sepl_24 opens), 2800 (still sepl_24) → only step 3 keeps it.
        let y = 365.25;
        assert_eq!(first_warning(&["-p0"], &[0.0, 400.0 * y]), None);
        assert_eq!(
            first_warning(&["-p0"], &[0.0, 300.0 * y, 600.0 * y]).as_deref(),
            Some(W)
        );
    }

    #[test]
    fn bodies_that_read_no_file_keep_it() {
        assert_eq!(first_warning(&["-pm"], &[0.0]).as_deref(), Some(W));
        assert_eq!(first_warning(&["-po"], &[0.0]).as_deref(), Some(W));
        assert_eq!(first_warning(&["-pq"], &[0.0]), None);
        assert_eq!(first_warning(&["-py0"], &[0.0]).as_deref(), Some(W));
    }

    #[test]
    fn lunar_osc_elem_clears_it_and_opens_only_the_moon_file() {
        assert_eq!(first_warning(&["-pt"], &[0.0, 1.0]), None);
        assert_eq!(first_warning(&["-pt", "-emos"], &[0.0]), None);
        assert_eq!(first_warning(&["-pt0"], &[0.0]), None);
    }

    #[test]
    fn asteroids_report_the_earth_steps_notice_as_sun() {
        let sun = format!("sun: {W}");
        assert_eq!(first_warning(&["-pD"], &[0.0]), None);
        assert_eq!(first_warning(&["-p0D"], &[0.0]), Some(sun.clone()));
        assert_eq!(first_warning(&["-ps", "-xs433"], &[0.0, 1.0]), Some(sun));
    }

    #[test]
    fn pheno_and_observer_overwrite_it() {
        assert_eq!(first_warning(&["-p0", "-fPl+"], &[0.0, 1.0]), None);
        assert_eq!(first_warning(&["-p0", "-topo10,50,0"], &[0.0, 1.0]), None);
        assert_eq!(
            first_warning(&["-pm", "-topo10,50,0"], &[0.0]).as_deref(),
            Some(W)
        );
    }

    #[test]
    fn bodies_c_skips_are_not_computed() {
        assert_eq!(first_warning(&["-p0", "-hel"], &[0.0, 1.0]), None);
        assert_eq!(first_warning(&["-pC"], &[0.0, 1.0]), None);
    }

    /// C's serr for the first `-p` body of `opts` at 1.1.2000 (or `jd`).
    fn failed_serr(opts: &[&str], jd: f64) -> (String, bool) {
        let edir = format!("-edir{}/../ephe", env!("CARGO_MANIFEST_DIR"));
        let argv: Vec<String> = ["swetest", edir.as_str(), "-b1.1.2000"]
            .iter()
            .chain(opts)
            .map(|s| (*s).to_owned())
            .collect();
        let args = parse_args(&argv).expect("valid swetest args");
        let eph = Ephemeris::new(args.to_ephemeris_config()).expect("ephemeris opens");
        let spec = args.body_specs().remove(0);
        let ipl = crate::compute::spec_ipl(&spec, &args);
        let err = resolve_body(&spec, &args).map(|b| {
            crate::compute::calc_body(&eph, &args, jd, b, args.build_iflag())
                .err()
                .expect("calc fails")
        });
        (
            calc_serr(&spec, ipl, err.as_ref(), &args, jd),
            prints_calc_error(&spec, ipl),
        )
    }

    // C 2.10.04 swetest output (swisseph-rs/199).
    const JD_M20000: f64 = -5583942.5; // 1.1.-20000

    #[test]
    fn moshier_outside_its_range_fails() {
        let (serr, printed) = failed_serr(&["-p0", "-emos"], JD_M20000);
        assert_eq!(
            serr,
            "jd -5583942.500000 outside Moshier planet range 625000.50 .. 2818000.50 "
        );
        assert!(printed);
        let (serr, _) = failed_serr(&["-p1", "-emos"], JD_M20000);
        assert_eq!(
            serr,
            "jd -5583942.500000 outside Moshier's Moon range 625000.50 .. 2818000.50 "
        );
    }

    #[test]
    fn swiss_without_a_file_outside_the_moshier_window_names_the_file() {
        let dir = format!("{}/../ephe/", env!("CARGO_MANIFEST_DIR"));
        for body in ["-p0", "-p1"] {
            let (serr, printed) = failed_serr(&[body], JD_M20000);
            assert_eq!(
                serr,
                format!("SwissEph file 'seplm204.se1' not found in PATH '{dir}'")
            );
            assert!(printed);
        }
        let (serr, _) = failed_serr(&["-p0"], 9025909.5); // 1.1.20000
        assert_eq!(
            serr,
            format!("SwissEph file 'sepl_198.se1' not found in PATH '{dir}'")
        );
        // The node names the Moon file by its first sample (tjd - 1e-4), here
        // in the year -13201.
        let (serr, _) = failed_serr(&["-pt"], -3100242.5);
        assert_eq!(
            serr,
            format!("SwissEph file 'semom138.se1' not found in PATH '{dir}'")
        );
        let (serr, _) = failed_serr(&["-pt"], -3100240.5);
        assert_eq!(
            serr,
            "moon eph. file (semom132.se1): JD -3100240.500100 = 02.01.-13200j 23:59:51 TT \
             < lower limit JD -3027203.379535 = 21.12.-13001j 2:53:28 TT;"
        );
    }

    #[test]
    fn planetocentric_errors() {
        let (serr, _) = failed_serr(&["-p0", "-pc"], 2451544.5);
        assert_eq!(serr, "ipl and iplctr (= 0) must not be identical\n");
        let (serr, _) = failed_serr(&["-p1", "-pc", "-emos"], 2451544.5);
        assert_eq!(serr, "barycentric Moshier positions are not supported.");
    }

    #[test]
    fn jd_and_date_matches_c() {
        assert_eq!(jd_and_date(2451544.5), "JD 2451544.5 = 01.01.2000");
        assert_eq!(jd_and_date(-105192.5), "JD -105192.5 = 01.01.-5000j");
        assert_eq!(
            jd_and_date(2451545.0),
            "JD 2451545.0 = 01.01.2000 12:00:00 TT"
        );
    }

    #[test]
    fn missing_asteroid_file_names_the_short_file_and_path() {
        let (serr, printed) = failed_serr(&["-ps", "-xs50"], 2451544.5);
        let dir = format!("{}/../ephe/", env!("CARGO_MANIFEST_DIR"));
        assert_eq!(
            serr,
            format!("SwissEph file 'se00050s.se1' not found in PATH '{dir}'")
        );
        assert!(printed);
    }

    #[test]
    fn asteroid_before_its_file_names_the_long_file() {
        let (serr, _) = failed_serr(&["-ps", "-xs433"], -105192.5);
        assert_eq!(
            serr,
            "asteroid No. 433 (se00433.se1): JD -105192.5 = 01.01.-5000j < lower limit \
             JD 2268922.5 = 22.12.1499j;"
        );
    }

    #[test]
    fn chiron_out_of_range() {
        let (serr, _) = failed_serr(&["-pD"], -105192.5);
        assert_eq!(
            serr,
            "Chiron not available at JD -105192.5 = 01.01.-5000j; restricted to \
             JD 1967601.5 = 01.01.0675j - JD 3419437.5 = 01.01.4650"
        );
    }

    #[test]
    fn unresolved_and_unlisted_bodies_fail_silently() {
        assert_eq!(
            failed_serr(&["-pz", "-xz0"], 2451544.5),
            ("illegal planet number 39.".to_owned(), false)
        );
        assert!(!prints_calc_error(&BodySpec::Planet(Body::MeanApogee), 12));
        assert!(!prints_calc_error(&BodySpec::Planet(Body::Earth), 14));
        assert!(prints_calc_error(&BodySpec::Planet(Body::Chiron), 15));
    }

    #[test]
    fn missing_fictitious_elements_count_seorbel_lines() {
        let (serr, printed) = failed_serr(&["-pz", "-xz100"], 2451544.5);
        assert_eq!(
            serr,
            "error in file seorbel.txt, line      96: elements for planet      99 not found"
        );
        assert!(printed);
    }
}
