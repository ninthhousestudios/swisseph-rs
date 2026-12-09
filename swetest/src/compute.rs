use swisseph::constants::{AST_OFFSET, FICT_OFFSET_1};
use swisseph::flags::CalcFlags;
use swisseph::types::{Body, CalendarType};
use swisseph::{Ephemeris, EphemerisConfig};

use crate::args::{BodySpec, DiffMode, StepUnit, SweTestArgs, TimeMode, c_atoi};
use crate::format::{self, FormatContext, FormatNeeds};
use crate::liberr::{self, LibResult};

const VERSION: &str = "0.1.0";
pub(crate) const GREG_BOUNDARY_JD: f64 = 2299161.0; // 15 Oct 1582

pub(crate) fn calendar_for_jd(jd: f64) -> CalendarType {
    if jd < GREG_BOUNDARY_JD {
        CalendarType::Julian
    } else {
        CalendarType::Gregorian
    }
}

fn calendar_for_date(year: i32, month: i32, day: i32) -> CalendarType {
    if year < 1582 || (year == 1582 && (month < 10 || (month == 10 && day < 15))) {
        CalendarType::Julian
    } else {
        CalendarType::Gregorian
    }
}

fn parse_date_string(s: &str) -> (i32, i32, i32) {
    let parts: Vec<&str> = s.split('.').collect();
    match parts.len() {
        3 => {
            let d = parts[0].parse::<i32>().unwrap_or(1);
            let m = parts[1].parse::<i32>().unwrap_or(1);
            let y = parts[2].parse::<i32>().unwrap_or(2000);
            (y, m, d)
        }
        2 => {
            let d = parts[0].parse::<i32>().unwrap_or(1);
            let m = parts[1].parse::<i32>().unwrap_or(1);
            (2000, m, d)
        }
        1 => {
            let y = parts[0].parse::<i32>().unwrap_or(2000);
            (y, 1, 1)
        }
        _ => (2000, 1, 1),
    }
}

fn parse_time_string(s: &str) -> f64 {
    if s.is_empty() {
        return 0.0;
    }
    let parts: Vec<&str> = if s.contains(':') {
        s.split(':').collect()
    } else {
        s.split('.').collect()
    };
    let h = parts
        .first()
        .and_then(|p| p.parse::<f64>().ok())
        .unwrap_or(0.0);
    if parts.len() == 1 {
        if s.contains(':') {
            return h;
        }
        return s.parse::<f64>().unwrap_or(0.0);
    }
    let m = parts
        .get(1)
        .and_then(|p| p.parse::<f64>().ok())
        .unwrap_or(0.0);
    let sec = parts
        .get(2)
        .and_then(|p| p.parse::<f64>().ok())
        .unwrap_or(0.0);
    h + m / 60.0 + sec / 3600.0
}

pub(crate) struct EpochInfo {
    /// The instant in the input time scale: TT for ET input, local mean time for LMT
    /// input, UT otherwise. Steps advance and the header date is shown in this scale.
    pub(crate) tjd_in: f64,
    pub(crate) tjd_ut: f64,
    pub(crate) tjd_tt: f64,
    /// Delta T in days, as evaluated by C swetest (not `tjd_tt - tjd_ut`, which loses
    /// ~4e-5 s to the JD ULP).
    pub(crate) delta_t: f64,
    pub(crate) year: i32,
    pub(crate) month: i32,
    pub(crate) day: i32,
    pub(crate) hour: f64,
    pub(crate) cal: CalendarType,
    pub(crate) is_ut: bool,
}

/// Resolve `(tjd_ut, tjd_tt, delta_t)` from an input instant `t` in the input time scale
/// (see [`EpochInfo::tjd_in`]). Mirrors C swetest.c:1546-1600: delta T is first evaluated
/// at `t` itself — for LMT input that is the local-mean-time JD, before the longitude
/// shift to UT — and for TT input re-evaluated at `t - delt` (the approximate UT).
fn ut_tt_from(t: f64, args: &SweTestArgs, config: &EphemerisConfig) -> (f64, f64, f64) {
    let delt = swisseph::deltat::calc_deltat(t, config);
    match args.time_mode {
        TimeMode::ET => {
            let delt = swisseph::deltat::calc_deltat(t - delt, config);
            (t - delt, t, delt)
        }
        TimeMode::LMT => {
            // C: `t -= geopos[0] / 15.0 / 24.0` — same expression for bit-identical UT.
            let ut = t - args.geo_longitude / 15.0 / 24.0;
            (ut, ut + delt, delt)
        }
        TimeMode::UT | TimeMode::UTC | TimeMode::LAT => (t, t + delt, delt),
    }
}

pub(crate) fn resolve_start_jd(args: &SweTestArgs, eph: &Ephemeris) -> EpochInfo {
    let config = eph.config();
    let thour = parse_time_string(&args.time_input);
    let is_ut = matches!(
        args.time_mode,
        TimeMode::UT | TimeMode::UTC | TimeMode::LMT | TimeMode::LAT
    );

    // C's `jut` (swetest.c:1447-1507): the input hour, except for JD and -utc dates.
    let mut jut = thour;
    let (year, month, day, tjd) = match &args.begin_date {
        None => {
            let jd = swisseph::date::julday(2000, 1, 1, 0.0, CalendarType::Gregorian);
            (2000, 1, 1, jd + thour / 24.0)
        }
        Some(s) => {
            let trimmed = s.trim();
            if trimmed.starts_with('j') || trimmed.starts_with('J') {
                let jd: f64 = trimmed[1..].parse().unwrap_or(2451545.0);
                let cal = calendar_for_jd(jd);
                // C swetest.c:1447-1465: a JD date ignores the -t/-ut time, and `jut`
                // is the JD's own revjul hour.
                let (y, m, d, h) = swisseph::date::revjul(jd, cal);
                jut = h;
                (y, m, d, jd)
            } else {
                let (y, m, d) = parse_date_string(trimmed);
                let cal = calendar_for_date(y, m, d);
                let tjd = if args.time_mode == TimeMode::UTC {
                    jut = 0.0;
                    utc_date_to_ut1(y, m, d, &args.time_input, cal, eph)
                } else {
                    swisseph::date::julday(y, m, d, 0.0, cal) + thour / 24.0
                };
                (y, m, d, tjd)
            }
        }
    };

    let cal = calendar_for_date(year, month, day);

    let (tjd_ut, tjd_tt, delta_t) = ut_tt_from(tjd, args, config);

    EpochInfo {
        tjd_in: tjd,
        tjd_ut,
        tjd_tt,
        delta_t,
        year,
        month,
        day,
        hour: jut,
        cal,
        is_ut,
    }
}

/// C swetest.c:1493-1503: a -utc date is `swe_utc_to_jd` of the `-t` time read as
/// `sscanf("%d:%d:%lf")`, and the start epoch is the resulting UT1. C exits on an
/// invalid date or time.
fn utc_date_to_ut1(
    year: i32,
    month: i32,
    day: i32,
    time: &str,
    cal: CalendarType,
    eph: &Ephemeris,
) -> f64 {
    let (hour, minute, second) = scan_utc_time(time);
    let utc = swisseph::types::UtcComponents {
        year,
        month,
        day,
        hour,
        minute,
        second,
    };
    match swisseph::date::utc_to_jd(&utc, cal, eph.leap_seconds(), eph) {
        Ok(r) => r.ut1.0,
        Err(e) => {
            // C's serr texts (swedate.c:387, 395).
            let serr = match e {
                swisseph::Error::InvalidDate { .. } => {
                    format!("invalid date: year = {year}, month = {month}, day = {day}")
                }
                _ => format!("invalid time: {hour}:{minute}:{second:.2}"),
            };
            println!(" error in swe_utc_to_jd(): {serr}");
            std::process::exit(-1);
        }
    }
}

/// C `sscanf(s, "%d:%d:%lf", &ih, &im, &ds)` with fields defaulting to 0: parsing
/// stops at the first field that fails to match.
fn scan_utc_time(s: &str) -> (i32, i32, f64) {
    let (h, rest) = scan_int(s);
    let Some(h) = h else { return (0, 0, 0.0) };
    let Some(rest) = rest.strip_prefix(':') else {
        return (h, 0, 0.0);
    };
    let (m, rest) = scan_int(rest);
    let Some(m) = m else { return (h, 0, 0.0) };
    let Some(rest) = rest.strip_prefix(':') else {
        return (h, m, 0.0);
    };
    let rest = rest.trim_start();
    let end = rest
        .char_indices()
        .find(|&(i, c)| !(c.is_ascii_digit() || c == '.' || (i == 0 && (c == '-' || c == '+'))))
        .map_or(rest.len(), |(i, _)| i);
    (h, m, rest[..end].parse::<f64>().unwrap_or(0.0))
}

/// C `%d`: optional leading whitespace and sign, then digits.
fn scan_int(s: &str) -> (Option<i32>, &str) {
    let t = s.trim_start();
    let sign_len = usize::from(t.starts_with(['-', '+']));
    let digits = t[sign_len..].bytes().take_while(u8::is_ascii_digit).count();
    if digits == 0 {
        return (None, s);
    }
    let end = sign_len + digits;
    (t[..end].parse().ok(), &t[end..])
}

/// Epoch of step `istep` (1-based), mirroring C swetest.c:1516-1535. `t` is C's loop
/// variable after its `t += tstep` increment (day steps accumulate, exactly as C does);
/// `jut` is C's `jut`, which `swe_revjul` overwrites with the previous step's hour.
fn step_jd(args: &SweTestArgs, istep: i32, start: &EpochInfo, t: f64, jut: f64) -> f64 {
    let n = f64::from(istep - 1);
    match args.step_unit {
        StepUnit::Days => t,
        StepUnit::Minutes => start.tjd_in + n * args.step_size / 1440.0,
        StepUnit::Seconds => start.tjd_in + n * args.step_size / 86400.0,
        StepUnit::Years => {
            let y = start.year + (istep - 1) * args.step_size as i32;
            let cal = calendar_for_date(y, start.month, start.day);
            swisseph::date::julday(y, start.month, start.day, jut, cal)
        }
        StepUnit::Months => {
            let total_months = start.month + (istep - 1) * args.step_size as i32;
            let y = start.year + (total_months - 1) / 12;
            let m = (total_months - 1) % 12 + 1;
            let cal = calendar_for_date(y, m, start.day);
            swisseph::date::julday(y, m, start.day, jut, cal)
        }
    }
}

pub(crate) fn format_time(hour: f64) -> String {
    let mut total_sec = (hour * 3600.0).round() as i64;
    if total_sec < 0 {
        total_sec += 86400;
    }
    let h = (total_sec / 3600) % 24;
    let m = (total_sec % 3600) / 60;
    let s = total_sec % 60;
    format!("{h:>2}:{m:02}:{s:02}")
}

/// C `jd_to_time_string` (swetest.c:4124): `"  % 2d:%02d:%02d"` truncated after a
/// half-millisecond rounding, with `.%03d` milliseconds appended only when nonzero.
fn jd_to_time_string(jut: f64) -> String {
    let mut t2 = jut + 0.5 / 3_600_000.0;
    let h = t2 as i32;
    let mut s = format!("  {}:", c_space_int(h, 2));
    t2 = (t2 - f64::from(h)) * 60.0;
    s.push_str(&format!("{:02}:", t2 as i32));
    t2 = (t2 - f64::from(t2 as i32)) * 60.0;
    s.push_str(&format!("{:02}", t2 as i32));
    t2 = (t2 - f64::from(t2 as i32)) * 1000.0;
    if t2 as i32 > 0 {
        s.push_str(&format!(".{:03}", t2 as i32));
    }
    s
}

/// C `printf("% *d", width, v)`: a space replaces the sign of a non-negative value.
fn c_space_int(v: i32, width: usize) -> String {
    let body = if v < 0 {
        v.to_string()
    } else {
        format!(" {v}")
    };
    format!("{body:>width$}")
}

fn sidereal_mode_name(sid_mode: i32) -> String {
    swisseph::types::SiderealMode::try_from(sid_mode)
        .ok()
        .and_then(|m| m.name().map(|s| s.to_owned()))
        .unwrap_or_else(|| format!("mode {sid_mode}"))
}

/// Per-step epoch as C's loop sees it: UT/TT from the input-scale `t`, and the
/// calendar fields from `swe_revjul(t)` (swetest.c:1546-1553).
pub(crate) fn epoch_at(
    t: f64,
    args: &SweTestArgs,
    config: &EphemerisConfig,
    is_ut: bool,
) -> EpochInfo {
    let (tjd_ut, tjd_tt, delta_t) = ut_tt_from(t, args, config);
    let cal = calendar_for_jd(t);
    let (year, month, day, hour) = swisseph::date::revjul(t, cal);
    EpochInfo {
        tjd_in: t,
        tjd_ut,
        tjd_tt,
        delta_t,
        year,
        month,
        day,
        hour,
        cal,
        is_ut,
    }
}

/// The `-head`-suppressible block of C swetest.c:1554-1645. Returns `false` when it
/// printed C's "option -house requires option -ut" notice, which disables houses.
pub(crate) fn print_header(
    args: &SweTestArgs,
    eph: &Ephemeris,
    info: &EpochInfo,
    iflag: CalcFlags,
) -> bool {
    let rflag = format::round_flag(args);
    let ep = args.extra_precision;
    let dms = |x: f64| format::dms(x, rflag, ep);
    let cal_str = if info.cal == CalendarType::Gregorian {
        "greg."
    } else {
        "jul."
    };
    // C labels only LMT specially; -lat/-utc are plain UT (swetest.c:1568-1574).
    let time_label = match args.time_mode {
        TimeMode::LMT => "LMT",
        _ if info.is_ut => "UT",
        _ => "TT",
    };
    print!(
        "\ndate (dmy) {}.{}.{:04} {cal_str}{} {time_label}\t\tversion {VERSION}",
        info.day,
        info.month,
        info.year,
        jd_to_time_string(info.hour),
    );
    if args.time_mode == TimeMode::LMT {
        print!("\nLMT: {:.9}", info.tjd_in);
    }
    print!(
        "\nUT:  {:.9}     delta t: {:.6} sec",
        info.tjd_ut,
        info.delta_t * 86400.0
    );
    print!("\nTT:  {:.9}", info.tjd_tt);
    if args.sidereal {
        match eph.get_ayanamsa_ex(info.tjd_tt, iflag) {
            Ok(aya) => print!(
                "   ayanamsa = {} ({})",
                dms(aya),
                sidereal_mode_name(args.sid_mode)
            ),
            Err(e) => {
                println!("   error in swe_get_ayanamsa_ex(): {e}");
                std::process::exit(1);
            }
        }
    }
    if args.have_geopos {
        print!(
            "\ngeo. long {:.6}, lat {:.6}, alt {:.6}",
            args.geo_longitude, args.geo_latitude, args.geo_elevation,
        );
    }
    let no_nut = args.sidereal || iflag.contains(CalcFlags::NONUT);
    let ecl_nut = eph
        .calc(info.tjd_tt, Body::EclipticNutation, iflag)
        .lib_ok(format_args!("calc(EclipticNutation) for the header"))
        .map_or([0.0; 6], |r| r.data);
    if !args.planet_selection.contains('o') {
        if no_nut {
            // C prints x[0] = eps + nutlo[1], but under NONUT `swi_check_nutation`
            // never fills its nutation cache, so nutlo stays 0: the mean obliquity.
            print!("\n{:<15} {}", "Epsilon (m)", dms(ecl_nut[1]));
        } else {
            print!(
                "\n{:<15} {}{}{}",
                "Epsilon (t/m)",
                dms(ecl_nut[0]),
                args.gap,
                dms(ecl_nut[1])
            );
        }
    }
    if !args.planet_selection.contains('n') && !no_nut {
        print!(
            "\nNutation        {}{}{}",
            dms(ecl_nut[2]),
            args.gap,
            dms(ecl_nut[3])
        );
    }
    println!();
    if args.do_houses {
        if !info.is_ut {
            println!("option -house requires option -ut for Universal Time");
            return false;
        }
        let hsys = swisseph::types::HouseSystem::try_from(args.house_system as u8)
            .map(|h| h.name().to_owned())
            .unwrap_or_default();
        println!(
            "Houses system {} ({hsys}) for long={}, lat={}",
            args.house_system,
            dms(args.geo_longitude),
            dms(args.geo_latitude)
        );
    }
    true
}

pub(crate) fn make_asteroid_body(num: i32) -> Option<Body> {
    swisseph::types::AsteroidId::new(num)
        .ok()
        .map(Body::Asteroid)
}

pub(crate) fn body_to_ipl(body: Body) -> i32 {
    match body {
        Body::Sun => 0,
        Body::Moon => 1,
        Body::Mercury => 2,
        Body::Venus => 3,
        Body::Mars => 4,
        Body::Jupiter => 5,
        Body::Saturn => 6,
        Body::Uranus => 7,
        Body::Neptune => 8,
        Body::Pluto => 9,
        Body::MeanNode => 10,
        Body::TrueNode => 11,
        Body::MeanApogee => 12,
        Body::OscuApogee => 13,
        Body::Earth => 14,
        Body::Chiron => 15,
        Body::Pholus => 16,
        Body::Ceres => 17,
        Body::Pallas => 18,
        Body::Juno => 19,
        Body::Vesta => 20,
        Body::IntpApogee => 21,
        Body::IntpPerigee => 22,
        Body::EclipticNutation => -1,
        Body::Fictitious(id) => id.raw_id(),
        Body::Asteroid(id) => 10000 + id.mpc_number(),
        Body::PlanetMoon(id) => id.encoded(),
    }
}

pub(crate) fn body_name(eph: &Ephemeris, spec: &BodySpec, args: &SweTestArgs) -> String {
    match spec {
        BodySpec::Planet(body) => eph.get_planet_name(*body),
        BodySpec::Asteroid | BodySpec::PlanetMoon | BodySpec::Fictitious => {
            match resolve_body(spec, args) {
                Some(body) => eph.get_planet_name(body),
                None => spec_ipl(spec, args).to_string(),
            }
        }
        BodySpec::FixedStar => args.star_name.clone().unwrap_or_else(|| "star ?".into()),
        BodySpec::EclipticNutation => "Ecl. Nut.".into(),
        BodySpec::Labels => String::new(),
        BodySpec::DeltaT => "Delta T".into(),
        BodySpec::TimeEquation => "Time Equ.".into(),
        BodySpec::SiderealTime => "Sid. Time".into(),
        BodySpec::Ayanamsha => "Ayanamsha".into(),
    }
}

/// C body number for a selection letter (swetest.c 1690-1695): `s` ->
/// `atoi(sastno) + 10000`, `v` -> `atoi(spmoon)`, `z` -> `atoi(shyp) +
/// SE_FICT_OFFSET_1`; 0 for selections that are not bodies.
pub(crate) fn spec_ipl(spec: &BodySpec, args: &SweTestArgs) -> i32 {
    match spec {
        BodySpec::Planet(b) => body_to_ipl(*b),
        BodySpec::Asteroid => c_atoi(&args.asteroid_number).saturating_add(AST_OFFSET),
        BodySpec::PlanetMoon => c_atoi(&args.planet_moon),
        BodySpec::Fictitious => c_atoi(&args.fictitious).saturating_add(FICT_OFFSET_1),
        BodySpec::FixedStar => -10, // SE_FIXSTAR
        _ => 0,
    }
}

pub(crate) fn resolve_body(spec: &BodySpec, args: &SweTestArgs) -> Option<Body> {
    match spec {
        BodySpec::Planet(body) => Some(*body),
        BodySpec::Asteroid | BodySpec::PlanetMoon | BodySpec::Fictitious => {
            Body::try_from(spec_ipl(spec, args)).ok()
        }
        BodySpec::EclipticNutation => Some(Body::EclipticNutation),
        _ => None,
    }
}

#[allow(clippy::too_many_arguments)]
#[allow(clippy::type_complexity)]
/// The body calc swetest makes for the position, equator and cartesian columns:
/// `swe_calc_pctr` around the `-pc` center, else `swe_calc` (swetest.c:1721,
/// 1848, 1917, 1939). Other calcs (azalt, house position, diff body) stay
/// geocentric, as in C.
pub(crate) fn calc_body(
    eph: &Ephemeris,
    args: &SweTestArgs,
    tjd_tt: f64,
    body: Body,
    iflag: CalcFlags,
) -> Result<[f64; 6], swisseph::Error> {
    match args.planetocentric {
        Some(ctr) => {
            let center = Body::try_from(ctr).map_err(|_| swisseph::Error::InvalidBody(ctr))?;
            eph.calc_pctr(tjd_tt, body, center, iflag)
        }
        None => eph.calc(tjd_tt, body, iflag),
    }
    .map(|r| r.data)
}

fn compute_supplementary(
    eph: &Ephemeris,
    x: &[f64; 6],
    body: Option<Body>,
    star: Option<&str>,
    failed: bool,
    tjd_tt: f64,
    tjd_ut: f64,
    iflag: CalcFlags,
    needs: &FormatNeeds,
    args: &SweTestArgs,
) -> (
    // (xequ, xaz, xcart, xecart, hpos, hposj, armc_val, attr)
    Option<[f64; 6]>,
    Option<[f64; 3]>,
    Option<[f64; 6]>,
    Option<[f64; 6]>,
    Option<f64>,
    Option<f64>,
    Option<f64>,
    Option<[f64; 6]>,
) {
    let mut xequ = None;
    let mut xaz = None;
    let mut xcart = None;
    let mut xecart = None;
    let mut hpos = None;
    let mut hposj = None;
    let mut armc_val = None;
    let mut attr = None;

    // The body's position under `fl`. After a failed primary calc, C's follow-up
    // swe_calc calls fail too and leave their arrays zeroed.
    let calc = |fl: CalcFlags| -> Option<[f64; 6]> {
        if failed {
            return Some([0.0; 6]);
        }
        match star {
            Some(s) => eph
                .fixstar2(s, tjd_tt, fl)
                .lib_ok(format_args!("fixstar2({s}, {fl:?})"))
                .map(|(_, r)| r.data),
            None => body
                .and_then(|b| {
                    eph.calc(tjd_tt, b, fl)
                        .lib_ok(format_args!("calc({b:?}, {fl:?})"))
                })
                .map(|r| r.data),
        }
    };
    // The columns C computes with swe_calc_pctr under -pc.
    let calc_pos = |fl: CalcFlags| -> Option<[f64; 6]> {
        if failed || star.is_some() {
            return calc(fl);
        }
        body.and_then(|b| {
            calc_body(eph, args, tjd_tt, b, fl).lib_ok(format_args!("calc_body({b:?}, {fl:?})"))
        })
    };

    if needs.equatorial {
        let iflag2 = iflag | CalcFlags::EQUATORIAL;
        xequ = calc_pos(iflag2);
    }

    if needs.azalt {
        let whicheph = iflag & (CalcFlags::SWIEPH | CalcFlags::JPLEPH | CalcFlags::MOSEPH);
        let iflgt = whicheph | CalcFlags::EQUATORIAL | CalcFlags::TOPOCTR;
        if let Some(r) = calc(iflgt) {
            let geopos = [args.geo_longitude, args.geo_latitude, args.geo_elevation];
            let xin = [r[0], r[1]];
            let az_result = eph.azalt(
                tjd_ut,
                swisseph::azalt::AzAltDir::EquToHor,
                geopos,
                args.atmosphere[0],
                args.atmosphere[1],
                0.0,
                xin,
            );
            xaz = Some(az_result);
        }
    } else if needs.zenith
        && let Some(ref eq) = xequ
    {
        let geopos = [args.geo_longitude, args.geo_latitude, args.geo_elevation];
        let xin = [eq[0], eq[1]];
        let az_result = eph.azalt(
            tjd_ut,
            swisseph::azalt::AzAltDir::EquToHor,
            geopos,
            args.atmosphere[0],
            args.atmosphere[1],
            0.0,
            xin,
        );
        xaz = Some(az_result);
    }

    if needs.ecl_cartesian {
        let iflag2 = iflag | CalcFlags::XYZ;
        xcart = calc_pos(iflag2);
    }

    if needs.equ_cartesian {
        let iflag2 = iflag | CalcFlags::XYZ | CalcFlags::EQUATORIAL;
        xecart = calc_pos(iflag2);
    }

    if needs.house_pos {
        let sidt = swisseph::sidereal_time::sidereal_time(tjd_ut, eph.config());
        let armc = swisseph::math::normalize_degrees(sidt * 15.0 + args.geo_longitude);
        armc_val = Some(armc);
        if let Some(ecl_nut) = eph
            .calc(tjd_tt, Body::EclipticNutation, CalcFlags::empty())
            .lib_ok(format_args!("calc(EclipticNutation) for house_pos"))
        {
            let xobl = ecl_nut.data[0];
            let hsys = swisseph::types::HouseSystem::try_from(args.house_system as u8)
                .unwrap_or(swisseph::types::HouseSystem::Placidus);
            // C's house_pos reads the primary `x` (swetest.c:1953): planetocentric
            // under -pc, and stale after a failed swe_calc_pctr.
            {
                let xsv = *x;
                if args.hpos_method >= 2 && hsys == swisseph::types::HouseSystem::Gauquelin {
                    let geopos = [args.geo_longitude, args.geo_latitude, args.geo_elevation];
                    // With a star name the body is ignored.
                    let target = body.or(star.map(|_| Body::Sun)).filter(|_| !failed);
                    if let Some(target) = target
                        && let Some(hp) = eph
                            .gauquelin_sector(
                                tjd_ut,
                                target,
                                star,
                                iflag,
                                args.hpos_method,
                                geopos,
                                0.0,
                                0.0,
                            )
                            .lib_ok(format_args!("gauquelin_sector({target:?})"))
                    {
                        hposj = Some(hp);
                        hpos = Some((hp - 1.0) * 10.0);
                    }
                } else {
                    let mut xpin = [xsv[0], xsv[1]];
                    if args.hpos_method == 1 {
                        xpin[1] = 0.0;
                    }
                    if let Some(hp) =
                        swisseph::houses::house_pos(armc, args.geo_latitude, xobl, hsys, xpin, None)
                            .lib_ok(format_args!("house_pos({hsys:?})"))
                    {
                        hposj = Some(hp);
                        if hsys == swisseph::types::HouseSystem::Gauquelin {
                            hpos = Some((hp - 1.0) * 10.0);
                        } else {
                            hpos = Some((hp - 1.0) * 30.0);
                        }
                    }
                }
            }
        }
    } else if needs.equatorial {
        // armc needed for meridian distance even without full house_pos
        let sidt = swisseph::sidereal_time::sidereal_time(tjd_ut, eph.config());
        armc_val = Some(swisseph::math::normalize_degrees(
            sidt * 15.0 + args.geo_longitude,
        ));
    }

    // swe_pheno fails like the calc and leaves attr zeroed. A fixed star gets only
    // its magnitude (swetest.c:1714-1718).
    if needs.phenomena && (failed || star.is_some()) {
        let mut a = [0.0; 6];
        if let Some(s) = star.filter(|_| !failed)
            && let Some((_, mag)) = eph
                .fixstar2_mag(s)
                .lib_ok(format_args!("fixstar2_mag({s})"))
        {
            a[4] = mag;
        }
        attr = Some(a);
    } else if needs.phenomena
        && star.is_none()
        && let Some(body) = body
        && let Some(pheno) = eph
            .pheno(tjd_tt, body, iflag)
            .lib_ok(format_args!("pheno({body:?})"))
    {
        attr = Some([
            pheno.0.phase_angle,
            pheno.0.phase,
            pheno.0.elongation,
            pheno.0.apparent_diameter,
            pheno.0.apparent_magnitude,
            pheno.0.horizontal_parallax,
        ]);
    }

    (xequ, xaz, xcart, xecart, hpos, hposj, armc_val, attr)
}

fn apply_diff(x: &mut [f64; 6], x2: &[f64; 6], mode: DiffMode) {
    match mode {
        DiffMode::Diff | DiffMode::DiffHelio => {
            x[0] = swisseph::math::diff_degrees(x[0], x2[0]);
            for i in 1..6 {
                x[i] -= x2[i];
            }
        }
        DiffMode::DiffAbs => {
            x[0] = swisseph::math::midpoint_degrees(x[0], x2[0]);
            for i in 1..6 {
                x[i] = (x[i] + x2[i]) / 2.0;
            }
        }
        DiffMode::None => {}
    }
}

/// C swetest's run-wide state that outlives a body: `serr_save` (swetest.c:1813)
/// and the file-static result arrays `x`/`xequ`/`xcart`/`xcartq` (swetest.c:781).
/// `swe_calc` zeroes its output on failure, but `swe_calc_pctr` returns ERR
/// without touching it (sweph.c:8383, 8397-8402), so under `-pc` a failed body
/// prints the arrays the previous body left behind — post-diff, and zeros only
/// before the first body. (swisseph-rs/201)
#[derive(Default)]
pub(crate) struct CStatics {
    serr_save: String,
    x: [f64; 6],
    xequ: [f64; 6],
    xcart: [f64; 6],
    xcartq: [f64; 6],
}

#[allow(clippy::too_many_arguments)]
fn compute_body(
    eph: &Ephemeris,
    spec: &BodySpec,
    args: &SweTestArgs,
    tjd_tt: f64,
    tjd_ut: f64,
    iflag: CalcFlags,
    needs: &FormatNeeds,
    info: &EpochInfo,
    is_first: bool,
    show_file_limit: &mut bool,
    statics: &mut CStatics,
) {
    let name = body_name(eph, spec, args);

    match spec {
        BodySpec::Labels => return,
        BodySpec::DeltaT => {
            let dt = swisseph::deltat::calc_deltat(tjd_ut, eph.config());
            let dt_sec = dt * 86400.0;
            println!("{name:<15} {dt_sec:.6} sec");
            return;
        }
        BodySpec::TimeEquation => {
            match eph.time_equ(tjd_ut) {
                Ok(e) => {
                    let e_sec = e * 86400.0;
                    let sign = if e_sec < 0.0 { "-" } else { "" };
                    let abs_sec = e_sec.abs();
                    let m = (abs_sec / 60.0) as i32;
                    let s = abs_sec - m as f64 * 60.0;
                    println!("{name:<15} {sign}{m}m {s:.2}s");
                }
                Err(e) => println!("{name:<15} error: {e}"),
            }
            return;
        }
        BodySpec::SiderealTime => {
            let sidt = swisseph::sidereal_time::sidereal_time(tjd_ut, eph.config());
            println!("{name:<15} {}", format_time(sidt));
            return;
        }
        BodySpec::Ayanamsha => {
            match eph.get_ayanamsa_ex(tjd_tt, iflag) {
                Ok(aya) => println!("{name:<15} {aya:.7}"),
                Err(e) => println!("{name:<15} error: {e}"),
            }
            return;
        }
        _ => {}
    }

    // For bodies that go through the format engine
    let is_fixstar = matches!(spec, BodySpec::FixedStar);
    let star_name = if is_fixstar {
        args.star_name.as_deref()
    } else {
        None
    };

    // Primary computation. A failed calc prints C's `error: <serr>` line (deduped
    // against the previous one, for whitelisted bodies only) and then a zero row,
    // like swetest.c:1798-1813.
    let ipl = spec_ipl(spec, args);
    let result = if is_fixstar {
        let Some(ref star) = args.star_name else {
            println!("{name:<15} error: no star name (-xf)");
            return;
        };
        eph.fixstar2(star, tjd_tt, iflag)
            .map(|(canonical, result)| (canonical, result.data))
            .map_err(Some)
    } else {
        match resolve_body(spec, args) {
            Some(body) => calc_body(eph, args, tjd_tt, body, iflag)
                .map(|data| (name.clone(), data))
                .map_err(Some),
            None => Err(None),
        }
    };
    let failed = result.is_err();
    // A failed swe_calc_pctr leaves C's static arrays as the last body left them.
    let pctr_failed =
        args.planetocentric.is_some() && !is_fixstar && matches!(result, Err(Some(_)));
    let (calc_name, mut data) = result.unwrap_or_else(|e| {
        let serr = crate::serr::calc_serr(
            spec,
            ipl,
            e.as_ref(),
            args,
            eph.config().ephemeris_source,
            tjd_tt,
        );
        if serr != statics.serr_save && crate::serr::prints_calc_error(spec, ipl) {
            println!("error: {serr}");
        }
        statics.serr_save = serr;
        let x = if pctr_failed { statics.x } else { [0.0; 6] };
        (name.clone(), x)
    });

    let body = resolve_body(spec, args);

    if *show_file_limit
        && let Some(b) = body
        && let Some(fd) = eph.file_data_for_body(b, tjd_tt)
    {
        let cal = calendar_for_jd(fd.start_jd);
        let (y0, m0, d0, _) = swisseph::date::revjul(fd.start_jd, cal);
        let (y1, m1, d1, _) = swisseph::date::revjul(fd.end_jd, cal);
        println!(
            "range {}: {:.1} = {}.{:02}.{:04} to {:.1} = {}.{:02}.{:04} de={}",
            fd.path.display(),
            fd.start_jd,
            d0,
            m0,
            y0,
            fd.end_jd,
            d1,
            m1,
            y1,
            fd.denum
        );
        *show_file_limit = false;
    }

    // Supplementary computations
    // C's follow-up swe_calc calls fail the same way and leave their arrays zeroed.
    let (mut xequ, mut xaz, mut xcart, mut xecart, mut hpos, mut hposj, armc, attr) =
        compute_supplementary(
            eph, &data, body, star_name, failed, tjd_tt, tjd_ut, iflag, needs, args,
        );
    if pctr_failed {
        // The xequ/xcart/xcartq swe_calc_pctr calls fail the same way.
        for (col, stale) in [
            (&mut xequ, statics.xequ),
            (&mut xcart, statics.xcart),
            (&mut xecart, statics.xcartq),
        ] {
            if let Some(v) = col {
                *v = stale;
            }
        }
    }

    // Differential/midpoint mode (swetest.c:1818-1840, 1853-1954). C's swe_calc
    // zeroes x2 on failure, so a failing reference body still diffs (against
    // zeros); only the main-position calc prints its `error: <serr>`.
    let diff = if args.diff_mode != DiffMode::None {
        let diff_spec = crate::args::letter_to_body(args.diff_planet);
        let ref_body = resolve_body(&diff_spec, args);
        let helio = if args.diff_mode == DiffMode::DiffHelio {
            CalcFlags::HELCTR
        } else {
            CalcFlags::empty()
        };
        let ref_calc = |fl: CalcFlags| -> Result<[f64; 6], Option<swisseph::Error>> {
            match ref_body {
                Some(b) => eph
                    .calc(tjd_tt, b, fl | helio)
                    .map(|r| r.data)
                    .map_err(Some),
                None => Err(None),
            }
        };
        let x2 = ref_calc(iflag).unwrap_or_else(|e| {
            let ipl2 = spec_ipl(&diff_spec, args);
            let serr = crate::serr::calc_serr(
                &diff_spec,
                ipl2,
                e.as_ref(),
                args,
                eph.config().ephemeris_source,
                tjd_tt,
            );
            println!("error: {serr}");
            [0.0; 6]
        });
        apply_diff(&mut data, &x2, args.diff_mode);
        // Follow-up ref calcs: C zeroes on failure; report library errors.
        let ref_or_zero = |fl: CalcFlags| -> [f64; 6] {
            ref_calc(fl).unwrap_or_else(|e| {
                if let Some(e) = e {
                    liberr::report(format_args!("calc(diff reference, {fl:?})"), &e);
                }
                [0.0; 6]
            })
        };
        if let Some(ref mut eq) = xequ {
            apply_diff(
                eq,
                &ref_or_zero(iflag | CalcFlags::EQUATORIAL),
                args.diff_mode,
            );
        }
        if let Some(ref mut cart) = xcart {
            apply_diff(cart, &ref_or_zero(iflag | CalcFlags::XYZ), args.diff_mode);
        }
        if let Some(ref mut ecart) = xecart {
            let fl = iflag | CalcFlags::XYZ | CalcFlags::EQUATORIAL;
            apply_diff(ecart, &ref_or_zero(fl), args.diff_mode);
        }
        if let Some(ref mut az) = xaz {
            let whicheph = iflag & (CalcFlags::SWIEPH | CalcFlags::JPLEPH | CalcFlags::MOSEPH);
            let xt = ref_or_zero(whicheph | CalcFlags::EQUATORIAL | CalcFlags::TOPOCTR);
            let az2 = eph.azalt(
                tjd_ut,
                swisseph::azalt::AzAltDir::EquToHor,
                [args.geo_longitude, args.geo_latitude, args.geo_elevation],
                args.atmosphere[0],
                args.atmosphere[1],
                0.0,
                [xt[0], xt[1]],
            );
            match args.diff_mode {
                DiffMode::Diff | DiffMode::DiffHelio => {
                    az[0] = swisseph::math::diff_degrees(az[0], az2[0]);
                    az[1] -= az2[1];
                    az[2] -= az2[2];
                }
                DiffMode::DiffAbs => {
                    az[0] = swisseph::math::midpoint_degrees(az[0], az2[0]);
                    az[1] = (az[1] + az2[1]) / 2.0;
                    az[2] = (az[2] + az2[2]) / 2.0;
                }
                DiffMode::None => unreachable!(),
            }
        }
        if hpos.is_some() {
            hpos = Some(0.0);
            hposj = Some(0.0);
        }
        // C prints 'P' as "%.3s-%.3s" with no padding, and 'p' as "ipl-ipldiff";
        // the "Hel" suffix only reaches the -list_hor label (swetest.c:2185, 2224-2250).
        let ref_name = body_name(eph, &diff_spec, args);
        let pn: String = calc_name.chars().take(3).collect();
        let rn: String = ref_name.chars().take(3).collect();
        let ipl2 = spec_ipl(&diff_spec, args);
        let (name, ipl_label) = match args.diff_mode {
            DiffMode::Diff => (format!("{pn}-{rn}"), format!("{ipl}-{ipl2}")),
            DiffMode::DiffHelio => (format!("{pn}-{rn}"), format!("{ipl}-{ipl2}hel")),
            DiffMode::DiffAbs => (format!("{pn}/{rn}"), format!("{ipl}/{ipl2}")),
            DiffMode::None => unreachable!(),
        };
        Some(crate::format::DiffLabels {
            name,
            ipl: ipl_label,
        })
    } else {
        None
    };

    statics.x = data;
    for (stale, col) in [
        (&mut statics.xequ, xequ),
        (&mut statics.xcart, xcart),
        (&mut statics.xcartq, xecart),
    ] {
        if let Some(v) = col {
            *stale = v;
        }
    }

    let ctx = FormatContext {
        name: calc_name,
        diff,
        ipl,
        body,
        jd: if info.is_ut { tjd_ut } else { tjd_tt },
        tjd_ut,
        tjd_tt,
        year: info.year,
        month: info.month,
        day: info.day,
        hour: info.hour,
        cal: info.cal,
        is_ut: info.is_ut,
        data,
        xequ,
        xaz,
        xcart,
        xecart,
        hpos,
        hposj,
        armc,
        attr,
        args,
        is_label: false,
        is_house: false,
        is_ayanamsa: false,
        is_first,
    };

    if args.horizontal {
        if !is_first {
            print!("{}", args.gap);
        }
        print!("{}", format::format_line(&ctx, eph));
    } else {
        println!("{}", format::format_line(&ctx, eph));
    }
}

fn print_houses(args: &SweTestArgs, eph: &Ephemeris, info: &EpochInfo, iflag: CalcFlags) {
    let hsys = swisseph::types::HouseSystem::try_from(args.house_system as u8)
        .unwrap_or(swisseph::types::HouseSystem::Placidus);
    let nhouses: usize = if args.house_system == 'G' { 36 } else { 12 };

    let result = match eph.houses_ex2(
        info.tjd_ut,
        iflag,
        args.geo_latitude,
        args.geo_longitude,
        hsys,
    ) {
        Ok(r) => r,
        Err(e) => {
            println!("Houses error: {e}");
            return;
        }
    };

    let ascmc_arr = result.ascmc.as_array();
    let ascmc_speed_arr = result.ascmc_speeds.as_array();

    for ipl in 1..=(nhouses + 8) {
        let (name, lon, spd) = if ipl <= nhouses {
            (
                format!("house {:>2}", ipl),
                result.cusps[ipl],
                result.cusp_speeds[ipl],
            )
        } else {
            let idx = ipl - nhouses - 1;
            (
                ASCMC_NAMES[idx].to_owned(),
                ascmc_arr[idx],
                ascmc_speed_arr[idx],
            )
        };

        let mut data = [0.0_f64; 6];
        data[0] = lon;
        data[1] = 0.0;
        data[2] = 1.0;
        data[3] = spd;

        let xequ = if ipl > nhouses && (ipl - nhouses - 1) == 2 {
            // ARMC is already equatorial — copy directly
            Some(data)
        } else {
            None
        };

        let ctx = FormatContext {
            name,
            diff: None,
            ipl: ipl as i32,
            body: None,
            jd: if info.is_ut { info.tjd_ut } else { info.tjd_tt },
            tjd_ut: info.tjd_ut,
            tjd_tt: info.tjd_tt,
            year: info.year,
            month: info.month,
            day: info.day,
            hour: info.hour,
            cal: info.cal,
            is_ut: info.is_ut,
            data,
            xequ,
            xaz: None,
            xcart: None,
            xecart: None,
            hpos: None,
            hposj: None,
            armc: None,
            attr: None,
            args,
            is_label: false,
            is_house: true,
            is_ayanamsa: false,
            is_first: true,
        };

        println!("{}", format::format_line(&ctx, eph));
    }
}

const ASCMC_NAMES: [&str; 8] = [
    "Ascendant",
    "MC",
    "ARMC",
    "Vertex",
    "equat. Asc.",
    "co-Asc. W.Koch",
    "co-Asc Munkasey",
    "Polar Asc.",
];

pub fn run(args: &SweTestArgs, eph: &Ephemeris) {
    let iflag = args.build_iflag();
    let config = eph.config();
    let start = resolve_start_jd(args, eph);
    let needs = format::scan_format_needs(&args.format);
    let mut do_houses = args.do_houses;

    let step_count = if args.step_count == 0 {
        20
    } else {
        args.step_count
    };

    let mut show_file_limit = args.show_file_limit;
    // C's serr_save and static result arrays, for the whole run.
    let mut statics = CStatics::default();

    // C's loop variables: `t` accumulates `tstep` (swetest.c:1516) and `jut` holds
    // the previous step's revjul hour, which the year/month steps reuse.
    // C's serr_warn (swetest.c:1814): the first non-fatal swe_calc warning, printed
    // after the step loop. The ones reachable here: plaus_iflag's JPLHOR notice
    // (sweph.c:6394) when JPLHOR[_APPROX] is requested without -ejpl and not stripped
    // first by -sid; the ephemeris fallback notices, JPL -> Swiss when the -ejpl file
    // is missing and Swiss -> Moshier when a planet/moon file is — whether these
    // survive the calc depends on C's open-file state, see serr.rs — and, with -ejpl,
    // -jplhor falling back to JPLHOR_APPROX for want of an EOP file
    // (sweph.c:6407-6426), for every body plaus_iflag leaves the flag on.
    let warn_state = crate::serr::WarnState::for_run(args, eph);
    let mut serr_warn: Option<String> = None;
    let mut open_files = crate::serr::OpenFiles::default();
    let diff_body = (args.diff_mode != DiffMode::None)
        .then(|| resolve_body(&crate::args::letter_to_body(args.diff_planet), args))
        .flatten();

    let mut t = start.tjd_in;
    let mut jut = start.hour;
    for istep in 1..=step_count {
        if istep > 1 {
            t += args.step_size;
        }
        t = step_jd(args, istep, &start, t, jut);
        let tjd_step = t;

        let info = epoch_at(tjd_step, args, config, start.is_ut);
        let (tjd_ut, tjd_tt) = (info.tjd_ut, info.tjd_tt);
        jut = info.hour;

        if args.with_header
            && (istep == 1 || args.with_header_always)
            && !print_header(args, eph, &info, iflag)
        {
            do_houses = false;
        }

        if args.do_ayanamsa && !args.sidereal {
            match eph.get_ayanamsa_ex(tjd_tt, iflag) {
                Ok(aya) => {
                    let name = format!("Ayanamsha {}", sidereal_mode_name(args.sid_mode));
                    let mut data = [0.0_f64; 6];
                    data[0] = aya;
                    let ctx = FormatContext {
                        name,
                        diff: None,
                        ipl: -1,
                        body: None,
                        jd: if info.is_ut { tjd_ut } else { tjd_tt },
                        tjd_ut,
                        tjd_tt,
                        year: info.year,
                        month: info.month,
                        day: info.day,
                        hour: info.hour,
                        cal: info.cal,
                        is_ut: info.is_ut,
                        data,
                        xequ: None,
                        xaz: None,
                        xcart: None,
                        xecart: None,
                        hpos: None,
                        hposj: None,
                        armc: None,
                        attr: None,
                        args,
                        is_label: false,
                        is_house: false,
                        is_ayanamsa: true,
                        is_first: true,
                    };
                    println!("{}", format::format_line(&ctx, eph));
                }
                Err(e) => println!("Ayanamsha       error: {e}"),
            }
            continue;
        }

        let bodies = args.body_specs();
        let mut is_first = true;
        for spec in &bodies {
            if skipped_for_center(resolve_body(spec, args), iflag, args.orbital_elements) {
                continue;
            }
            if warn_state.any() {
                let serr = open_files.calc_warning(eph, spec, args, iflag, tjd_tt, warn_state);
                if serr_warn.is_none() {
                    serr_warn = serr;
                }
                open_files.touch_diff_body(eph, args, diff_body, tjd_tt);
            }
            compute_body(
                eph,
                spec,
                args,
                tjd_tt,
                tjd_ut,
                iflag,
                &needs,
                &info,
                is_first,
                &mut show_file_limit,
                &mut statics,
            );
            is_first = false;
            if args.orbital_elements {
                crate::special::print_orbital_elements(args, eph, spec, tjd_tt, iflag);
            }
        }
        if args.horizontal {
            println!();
        }

        if do_houses {
            print_houses(args, eph, &info, iflag);
        }
    }
    if let Some(w) = serr_warn {
        println!("\nwarning: {w}");
    }
}

/// Whether C swetest skips this body for the requested center before any computation
/// (swetest.c:1696-1708): heliocentric drops the Sun and the lunar nodes/apsides,
/// barycentric the lunar nodes/apsides, geocentric the Earth (unless `-orbel`).
fn skipped_for_center(body: Option<Body>, iflag: CalcFlags, orbital_elements: bool) -> bool {
    let Some(body) = body else {
        return false;
    };
    let lunar = matches!(
        body,
        Body::MeanNode | Body::TrueNode | Body::MeanApogee | Body::OscuApogee
    );
    if iflag.contains(CalcFlags::HELCTR) {
        body == Body::Sun || lunar
    } else if iflag.contains(CalcFlags::BARYCTR) {
        lunar
    } else {
        body == Body::Earth && !orbital_elements
    }
}

/// Whether C swetest computes this entry through a `swe_calc` that keeps SEFLG_JPLHOR:
/// not for the lunar nodes/apsides and fictitious bodies, which plaus_iflag strips
/// (sweph.c:6398-6404), nor for entries computed without `swe_calc` (checked against
/// C 2.10.04 swetest, one `-p` letter at a time).
pub(crate) fn has_horizons_mode(spec: &BodySpec) -> bool {
    match spec {
        BodySpec::Planet(b) => !matches!(
            b,
            Body::MeanNode
                | Body::TrueNode
                | Body::MeanApogee
                | Body::OscuApogee
                | Body::IntpApogee
                | Body::IntpPerigee
                | Body::Fictitious(_)
        ),
        BodySpec::Asteroid
        | BodySpec::FixedStar
        | BodySpec::PlanetMoon
        | BodySpec::EclipticNutation
        | BodySpec::SiderealTime
        | BodySpec::Ayanamsha => true,
        BodySpec::Fictitious | BodySpec::Labels | BodySpec::DeltaT | BodySpec::TimeEquation => {
            false
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::args::parse_args;

    fn start(opts: &[&str]) -> EpochInfo {
        let edir = format!("-edir{}/../ephe", env!("CARGO_MANIFEST_DIR"));
        let argv: Vec<String> = ["swetest", edir.as_str()]
            .iter()
            .chain(opts)
            .map(|s| (*s).to_owned())
            .collect();
        let args = parse_args(&argv).expect("valid swetest args");
        let eph = Ephemeris::new(args.to_ephemeris_config()).expect("ephemeris opens");
        resolve_start_jd(&args, &eph)
    }

    /// C 2.10.04 swetest `UT:` lines (swisseph-rs/196).
    #[test]
    fn utc_input_is_converted_to_ut1() {
        let s = start(&["-b1.1.2000", "-utc12:00:00"]);
        assert!((s.tjd_ut - 2451545.00000411).abs() < 1e-9, "{}", s.tjd_ut);
        assert_eq!(s.hour, 0.0);
        let s = start(&["-b31.12.2016", "-utc23:59:60.5"]);
        assert!((s.tjd_ut - 2457754.500001047).abs() < 1e-9, "{}", s.tjd_ut);
        // Pre-1972 UTC is UT1.
        let s = start(&["-b1.1.1960", "-utc6:30"]);
        assert_eq!(
            s.tjd_ut,
            swisseph::date::julday(1960, 1, 1, 6.5, CalendarType::Gregorian)
        );
    }

    #[test]
    fn jd_date_ignores_the_input_time() {
        for t in ["-ut12:00", "-t12", "-utc12:00"] {
            let s = start(&["-bj2451545", t]);
            assert_eq!(s.tjd_in, 2451545.0, "{t}");
            assert_eq!(s.hour, 12.0, "{t}");
        }
    }

    #[test]
    fn utc_time_scans_like_c_sscanf() {
        assert_eq!(scan_utc_time("12:30:15.5"), (12, 30, 15.5));
        assert_eq!(scan_utc_time("12"), (12, 0, 0.0));
        assert_eq!(scan_utc_time("12.5"), (12, 0, 0.0));
        assert_eq!(scan_utc_time("6:30"), (6, 30, 0.0));
        assert_eq!(scan_utc_time(""), (0, 0, 0.0));
    }
}
