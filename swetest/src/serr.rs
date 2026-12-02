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
}
