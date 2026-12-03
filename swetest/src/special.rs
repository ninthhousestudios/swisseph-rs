use swisseph::Ephemeris;
use swisseph::flags::{CalcFlags, EclipseFlags, HeliacalFlags, RiseSetFlags};
use swisseph::types::{Body, CalendarType};

use crate::args::{BodySpec, EclipseFilters, SpecialEvent, SweTestArgs, TimeMode};
use crate::compute;
use crate::format;
use crate::liberr::LibResult;

// ---------------------------------------------------------------------------
// Shared helpers
// ---------------------------------------------------------------------------

/// C `hms` (swetest.c:4016): `dms` of the hour rounded to 0.1 s, with the degree
/// sign and the minute mark turned into ':' and the string cut after the tenths.
fn hms(hours: f64, leading_zeros: bool) -> String {
    let flags = if leading_zeros {
        format::DmsFlags::LZEROES
    } else {
        format::DmsFlags::empty()
    };
    let s = format::dms(hours + 0.5 / 36000.0, flags, false);
    let Some(deg) = s.find(format::DEGREE_SIGN) else {
        return s;
    };
    let mut out: Vec<u8> = s.as_bytes()[..deg].to_vec();
    out.push(b':');
    out.extend_from_slice(&s.as_bytes()[deg + format::DEGREE_SIGN.len()..]);
    if let Some(b) = out.get_mut(deg + 3) {
        *b = b':';
    }
    out.truncate(deg + 8);
    String::from_utf8(out).unwrap_or_default()
}

/// C `hms_from_tjd` (swetest.c:4005): time of day of a JD, with a trailing blank.
fn hms_from_tjd(tjd: f64) -> String {
    // fmod twice, like C: the first may be negative.
    let x = ((tjd % 1.0) + 1.5) % 1.0;
    format!("{} ", hms(x * 24.0, true))
}

/// C `get_gregjul`: calendar suffix glued to eclipse dates, by the input calendar.
fn get_gregjul(cal: CalendarType, year: i32) -> &'static str {
    match cal {
        CalendarType::Julian => "jul",
        CalendarType::Gregorian if year < 1700 => "greg",
        _ => "",
    }
}

fn jd_to_date(jd: f64) -> (i32, i32, i32, f64, CalendarType) {
    let cal = compute::calendar_for_jd(jd);
    let (y, m, d, h) = swisseph::date::revjul(jd, cal);
    (y, m, d, h, cal)
}

fn eclipse_ifltype(f: &EclipseFilters) -> EclipseFlags {
    let mut flags = EclipseFlags::empty();
    if f.total {
        flags |= EclipseFlags::TOTAL;
    }
    if f.annular {
        flags |= EclipseFlags::ANNULAR;
    }
    if f.annular_total {
        flags |= EclipseFlags::HYBRID;
    }
    if f.partial {
        flags |= EclipseFlags::PARTIAL;
    }
    if f.penumbral {
        flags |= EclipseFlags::PENUMBRAL;
    }
    if f.central {
        flags |= EclipseFlags::CENTRAL;
    }
    if f.noncentral {
        flags |= EclipseFlags::NONCENTRAL;
    }
    flags
}

fn geopos(args: &SweTestArgs) -> [f64; 3] {
    [args.geo_longitude, args.geo_latitude, args.geo_elevation]
}

fn build_epheflag(args: &SweTestArgs) -> CalcFlags {
    args.build_iflag() & (CalcFlags::SWIEPH | CalcFlags::JPLEPH | CalcFlags::MOSEPH)
}

/// C `dms(x, BIT_ROUND_SEC)`.
fn dms_round_sec(deg: f64) -> String {
    format::dms(deg, format::DmsFlags::ROUND_SEC, false)
}

fn resolve_first_body(args: &SweTestArgs) -> (Option<Body>, Option<String>) {
    let specs = args.body_specs();
    if let Some(spec) = specs.first() {
        match spec {
            BodySpec::FixedStar => (None, args.star_name.clone()),
            _ => (compute::resolve_body(spec, args), None),
        }
    } else {
        (Some(Body::Sun), None)
    }
}

fn apply_gap(s: &str, args: &SweTestArgs) -> String {
    if args.have_gap_parameter {
        s.replace('\t', &args.gap)
    } else {
        s.to_owned()
    }
}

fn do_print(s: &str, args: &SweTestArgs) {
    print!("{}", apply_gap(s, args));
}

// ---------------------------------------------------------------------------
// Rise/set + meridian transit
// ---------------------------------------------------------------------------

fn rise_set_flags(args: &SweTestArgs) -> RiseSetFlags {
    let mut rsmi = RiseSetFlags::empty();
    if args.no_refrac {
        rsmi |= RiseSetFlags::NO_REFRACTION;
    }
    if args.disc_center {
        rsmi |= RiseSetFlags::DISC_CENTER;
    }
    if args.disc_bottom {
        rsmi |= RiseSetFlags::DISC_BOTTOM;
    }
    if args.hindu {
        rsmi |= RiseSetFlags::HINDU_RISING;
    }
    rsmi
}

/// C `ut_to_lmt_lat` (swetest.c:2858): shift an output UT to LMT/LAT when asked.
fn ut_to_lmt_lat(eph: &Ephemeris, args: &SweTestArgs, t_ut: f64) -> f64 {
    match args.time_mode {
        TimeMode::LMT => t_ut + args.geo_longitude / 360.0,
        TimeMode::LAT => {
            let lmt = t_ut + args.geo_longitude / 360.0;
            eph.lmt_to_lat(lmt, args.geo_longitude)
                .lib_ok(format_args!("lmt_to_lat"))
                .unwrap_or(lmt)
        }
        _ => t_ut,
    }
}

/// C `print_rise_set_line` (swetest.c:2904); a time of 0 means "none".
fn print_rise_set_line(eph: &Ephemeris, args: &SweTestArgs, trise: f64, tset: f64) {
    let gap = |s: &mut String| {
        if args.have_gap_parameter {
            s.push('\t');
        }
    };
    let event = |s: &mut String, t: f64| {
        if t == 0.0 {
            s.push_str("         -\t           -    ");
        } else {
            let (y, m, d, jut, _) = jd_to_date(t);
            s.push_str(&format!("{d:>2}.{m:02}.{y:04}\t{}    ", hms(jut, true)));
        }
    };
    let trise = if trise != 0.0 {
        ut_to_lmt_lat(eph, args, trise)
    } else {
        0.0
    };
    let tset = if tset != 0.0 {
        ut_to_lmt_lat(eph, args, tset)
    } else {
        0.0
    };
    let mut s = String::from("rise     ");
    gap(&mut s);
    event(&mut s, trise);
    gap(&mut s);
    s.push_str("set      ");
    gap(&mut s);
    event(&mut s, tset);
    if trise != 0.0 && tset != 0.0 {
        gap(&mut s);
        s.push_str("dt =");
        gap(&mut s);
        s.push_str(&hms((tset - trise) * 24.0, true));
    }
    s.push('\n');
    do_print(&s, args);
}

/// C `call_rise_set` rise/set branch (swetest.c:2943-3035).
fn call_rise_set(args: &SweTestArgs, eph: &Ephemeris, start_ut: f64) {
    let epheflag = build_epheflag(args);
    let rsmi_base = rise_set_flags(args);
    let geo = geopos(args);
    let (body, starname) = resolve_first_body(args);
    let body = body.unwrap_or(Body::Sun);
    let has_star = starname.as_deref().is_some_and(|s| !s.is_empty());
    let nstep = args.step_count;

    let ipl = compute::body_to_ipl(body);
    let dayfrac = if geo[1].abs() < 60.0 && !has_star && (0..=9).contains(&ipl) {
        0.01
    } else {
        0.0001
    };

    print_geo_header(args, true);

    // Ok(Some) = event found, Ok(None) = C's -2 (circumpolar), Err = C's ERR.
    let rise_trans = |t: f64, rsmi: RiseSetFlags| -> Option<f64> {
        match eph.rise_trans(
            t,
            body,
            starname.as_deref(),
            epheflag,
            rsmi | rsmi_base,
            geo,
            args.atmosphere[0],
            args.atmosphere[1],
        ) {
            Ok(r) => Some(r.time),
            Err(swisseph::Error::CircumpolarBody) => None,
            Err(e) => {
                print!("{e}");
                std::process::exit(0);
            }
        }
    };

    let mut tnext = start_ut;
    let mut last_was_empty = false;
    while tnext < start_ut + f64::from(nstep) {
        // Skip days on which a circumpolar object cannot rise or set.
        if last_was_empty
            && !has_star
            && let Ok(r) = eph.calc_ut(tnext, body, epheflag | CalcFlags::EQUATORIAL)
        {
            let edist = geo[1] + r.data[1];
            let edist2 = geo[1] - r.data[1];
            if edist - 2.0 > 90.0
                || edist + 2.0 < -90.0
                || edist2 - 2.0 > 90.0
                || edist2 + 2.0 < -90.0
            {
                tnext += 1.0;
                continue;
            }
        }
        let mut trise = rise_trans(tnext, RiseSetFlags::RISE);
        let mut tset = None;
        for _ in 0..2 {
            tset = rise_trans(tnext, RiseSetFlags::SET);
            if tset.is_some() {
                break;
            }
            if let Some(tr) = trise {
                tnext = tr;
            }
        }
        if let (Some(tr), Some(ts)) = (trise, tset)
            && tr > ts
        {
            trise = None; // ignore rises happening before setting
        }
        match (trise, tset) {
            (Some(tr), Some(ts)) => {
                print_rise_set_line(eph, args, tr, ts);
                last_was_empty = false;
                tnext = ts + dayfrac;
            }
            (Some(tr), None) => {
                print_rise_set_line(eph, args, tr, 0.0);
                last_was_empty = false;
                tnext = tr + dayfrac;
            }
            (None, Some(ts)) => {
                tnext = ts + dayfrac;
                print_rise_set_line(eph, args, 0.0, ts);
                last_was_empty = false;
            }
            (None, None) => {
                if !last_was_empty {
                    print_rise_set_line(eph, args, 0.0, 0.0);
                }
                tnext += 1.0;
                last_was_empty = true;
            }
        }
        if nstep == 1 {
            break;
        }
    }
}

/// C `call_rise_set` meridian-transit branch (swetest.c:3036-3069). The header and its
/// blank line come from the shared prologue of `call_rise_set` (swetest.c:2960-2963).
fn call_meridian_transit(args: &SweTestArgs, eph: &Ephemeris, start_ut: f64, cal: CalendarType) {
    let epheflag = build_epheflag(args);
    let geo = geopos(args);
    let (body, starname) = resolve_first_body(args);
    let body = body.unwrap_or(Body::Sun);
    let nstep = args.step_count;

    print_geo_header(args, true);

    let transit = |t: f64, rsmi: RiseSetFlags| {
        eph.rise_trans(
            t,
            body,
            starname.as_deref(),
            epheflag,
            rsmi,
            geo,
            args.atmosphere[0],
            args.atmosphere[1],
        )
        .map(|r| r.time)
    };
    let date_time = |t: f64| {
        let (y, m, d, jut) = swisseph::date::revjul(t, cal);
        format!("{d:>2}.{m:02}.{y:04}\t{}", hms(jut, true))
    };

    let mut t_ut = start_ut;
    for _ in 0..nstep {
        let (mut tm, mut ti) = match (
            transit(t_ut, RiseSetFlags::MTRANSIT),
            transit(t_ut, RiseSetFlags::ITRANSIT),
        ) {
            (Ok(tm), Ok(ti)) => (tm, ti),
            (Err(e), _) | (_, Err(e)) => {
                print!("{e}");
                return;
            }
        };
        let tret1sv = ti;
        tm = ut_to_lmt_lat(eph, args, tm);
        ti = ut_to_lmt_lat(eph, args, ti);
        let mut s = String::from("mtransit ");
        push_gap(&mut s, args);
        if tm == 0.0 || tm > ti {
            s.push_str("         -\t           -    ");
        } else {
            s.push_str(&date_time(tm));
            s.push_str("    ");
        }
        push_gap(&mut s, args);
        s.push_str("itransit ");
        push_gap(&mut s, args);
        if ti == 0.0 {
            s.push_str("         -\t           -    \n");
        } else {
            s.push_str(&date_time(ti));
            s.push('\n');
        }
        do_print(&s, args);
        t_ut = tret1sv + 0.001;
    }
}

// ---------------------------------------------------------------------------
// Eclipses and occultations
// ---------------------------------------------------------------------------

/// C `ECL_LUN_*` / `ECL_SOL_*` (swetest.c:826-831): eclipse codes of the `-hocal` listing.
const ECL_LUN_PENUMBRAL: i32 = 1;
const ECL_LUN_PARTIAL: i32 = 2;
const ECL_LUN_TOTAL: i32 = 3;
const ECL_SOL_PARTIAL: i32 = 4;
const ECL_SOL_ANNULAR: i32 = 5;
const ECL_SOL_TOTAL: i32 = 6;

/// C `SEARCH_RANGE_LUNAR_CYCLES` (swetest.c:716).
const SEARCH_RANGE_LUNAR_CYCLES: i32 = 20000;

/// The prologue shared by C's special-event callers: `geo. long ...` (no trailing
/// newline) under the header when the event is local, then one newline.
fn print_geo_header(args: &SweTestArgs, local: bool) {
    if local && args.with_header {
        print!(
            "\ngeo. long {:.6}, lat {:.6}, alt {:.6}",
            args.geo_longitude, args.geo_latitude, args.geo_elevation
        );
    }
    println!();
}

/// C `if (have_gap_parameter) sprintf(sout + strlen(sout), "\t")`.
fn push_gap(s: &mut String, args: &SweTestArgs) {
    if args.have_gap_parameter {
        s.push('\t');
    }
}

/// C's loop `for (i = 0; i < 10; i++) if (tret[i] != 0) ut_to_lmt_lat(...)`.
fn tret_to_lmt_lat(eph: &Ephemeris, args: &SweTestArgs, tret: &mut [f64; 10]) {
    for t in tret.iter_mut().filter(|t| **t != 0.0) {
        *t = ut_to_lmt_lat(eph, args, *t);
    }
}

/// C `sprintf(s, "%d min %4.2f sec", (int) dt, fmod(dt, 1) * 60)` of the minutes
/// between `t_from` and `t_to`.
fn duration(t_from: f64, t_to: f64) -> String {
    let dt = (t_to - t_from) * 24.0 * 60.0;
    format!("{} min {:4.2} sec", dt as i32, (dt % 1.0) * 60.0)
}

/// C `sprintf(.., "dt=%.1f", swe_deltat_ex(tret[0], whicheph, serr) * 86400.0)`.
fn deltat_field(eph: &Ephemeris, t: f64) -> String {
    format!(
        "dt={:.1}",
        swisseph::deltat::calc_deltat(t, eph.config()) * 86400.0
    )
}

/// A contact column: `"%s "` of `hms_from_tjd(t)` when `show`, else `dash`.
fn push_contact(s: &mut String, t: f64, show: bool, dash: &str) {
    if show {
        s.push_str(&hms_from_tjd(t));
        s.push(' ');
    } else {
        s.push_str(dash);
    }
}

/// Second line of a local solar eclipse or occultation: duration of totality, then
/// the four contacts where visible, then delta T.
fn push_local_contacts(
    s: &mut String,
    args: &SweTestArgs,
    eph: &Ephemeris,
    ecl: EclipseFlags,
    tret: &[f64; 10],
) {
    s.push_str(&format!("\t{}\t", duration(tret[2], tret[3])));
    for (i, vis) in [
        (1, EclipseFlags::PARTBEG_VISIBLE),
        (2, EclipseFlags::TOTBEG_VISIBLE),
        (3, EclipseFlags::TOTEND_VISIBLE),
        (4, EclipseFlags::PARTEND_VISIBLE),
    ] {
        push_contact(s, tret[i], ecl.contains(vis), "   -         ");
        push_gap(s, args);
    }
    s.push_str(&deltat_field(eph, tret[0]));
    s.push('\n');
}

/// Second line of a global solar eclipse or occultation: begin, totality begin/end,
/// end, then delta T.
fn push_global_contacts(s: &mut String, args: &SweTestArgs, eph: &Ephemeris, tret: &[f64; 10]) {
    s.push('\t');
    push_contact(s, tret[2], true, "");
    push_gap(s, args);
    push_contact(s, tret[4], tret[4] != 0.0, "   -         ");
    push_gap(s, args);
    push_contact(s, tret[5], tret[5] != 0.0, "   -         ");
    push_gap(s, args);
    s.push_str(&hms_from_tjd(tret[3]));
    push_gap(s, args);
    s.push_str(&deltat_field(eph, tret[0]));
    s.push('\n');
}

/// The C `attr[]` array of an `EclipseHow`.
fn how_attr(how: &swisseph::eclipse::EclipseHow) -> [f64; 11] {
    [
        how.magnitude,
        how.diameter_ratio,
        how.obscuration,
        how.core_diameter_km,
        how.azimuth,
        how.true_altitude,
        how.apparent_altitude,
        how.elongation,
        how.nasa_magnitude,
        how.saros_series,
        how.saros_member,
    ]
}

/// C `attr[]` of a lunar `swe_lun_eclipse_how`.
fn lunar_attr(how: &swisseph::eclipse::LunarEclipseHow) -> [f64; 11] {
    [
        how.umbral_magnitude,
        how.penumbral_magnitude,
        0.0,
        0.0,
        how.azimuth,
        how.true_altitude,
        how.apparent_altitude,
        how.distance_from_opposition,
        how.umbral_magnitude,
        how.saros_series,
        how.saros_member,
    ]
}

/// C `sprintf(saros, "%d/%d", (int) attr[9], (int) attr[10])`.
fn saros(attr: &[f64; 11]) -> String {
    format!("{}/{}", attr[9] as i32, attr[10] as i32)
}

/// C `-hocal` line: `"%04d%s %02d %02d %02d.%02d %d",` with the time rounded to minutes.
fn hocal_line(y: i32, sgj: &str, m: i32, d: i32, jut: f64, ecl_type: i32) -> String {
    let p = swisseph::math::split_degrees(jut, swisseph::flags::SplitDegFlags::ROUND_MIN);
    format!(
        "\"{y:04}{sgj} {m:02} {d:02} {:02}.{:02} {ecl_type}\",\n",
        p.degrees, p.minutes
    )
}

/// The search filter C builds from `-total`, `-partial`, ...: all of `all_types` when
/// none of them was given (swetest.c:3111, 3363, 3592).
fn search_flag(args: &SweTestArgs, all_types: EclipseFlags) -> EclipseFlags {
    let f = eclipse_ifltype(&args.eclipse_filters);
    if f.intersects(all_types) {
        f
    } else {
        f | all_types
    }
}

fn direction(args: &SweTestArgs) -> f64 {
    if args.backward { -1.0 } else { 1.0 }
}

/// C `call_solar_eclipse` (swetest.c:3354-3582).
fn call_solar_eclipse(args: &SweTestArgs, eph: &Ephemeris, start_ut: f64, cal: CalendarType) {
    let ifl = build_epheflag(args);
    let search = search_flag(args, EclipseFlags::ALLTYPES_SOLAR);
    let geo = geopos(args);
    let local = args.eclipse_filters.local;
    let dir = direction(args);

    print_geo_header(args, local);
    let mut t_ut = start_ut;
    let mut ii = 0;
    while ii < args.step_count {
        let ok = if local {
            solar_eclipse_local(args, eph, cal, ifl, search, &geo, &mut t_ut)
        } else {
            solar_eclipse_global(args, eph, cal, ifl, search, &mut t_ut)
        };
        match ok {
            Ok(true) => ii += 1,
            Ok(false) => {}
            Err(e) => {
                print!("{e}");
                return;
            }
        }
        t_ut += dir;
    }
}

/// One step of C's `-solecl -local` loop. Returns whether an eclipse of a requested type
/// was printed (C's `ii--` otherwise).
fn solar_eclipse_local(
    args: &SweTestArgs,
    eph: &Ephemeris,
    cal: CalendarType,
    ifl: CalcFlags,
    search: EclipseFlags,
    geo: &[f64; 3],
    t_ut: &mut f64,
) -> Result<bool, swisseph::Error> {
    let r = eph.sol_eclipse_when_loc(*t_ut, ifl, *geo, args.backward)?;
    let ecl = r.flags;
    let attr = how_attr(&r.attr);
    let mut tret = [
        r.time_maximum,
        r.time_first_contact,
        r.time_second_contact,
        r.time_third_contact,
        r.time_fourth_contact,
        r.time_sunrise,
        r.time_sunset,
        0.0,
        0.0,
        0.0,
    ];
    *t_ut = tret[0];
    let mut s = String::new();
    for (bit, name) in [
        (EclipseFlags::TOTAL, "total   "),
        (EclipseFlags::ANNULAR, "annular "),
        (EclipseFlags::PARTIAL, "partial "),
    ] {
        if search.contains(bit) && ecl.contains(bit) {
            name.clone_into(&mut s);
        }
    }
    if s.is_empty() {
        return Ok(false);
    }
    push_gap(&mut s, args);
    tret_to_lmt_lat(eph, args, &mut tret);
    *t_ut = tret[0];
    let (y, m, d, jut) = swisseph::date::revjul(*t_ut, cal);
    let sgj = get_gregjul(cal, y);
    s.push_str(&format!(
        "{d:>2}.{m:02}.{y:04}{sgj}\t{}\t{:.4}/{:.4}/{:.4}\tsaros {}\t{:.6}\n",
        hms(jut, true),
        attr[8],
        attr[0],
        attr[2],
        saros(&attr),
        *t_ut
    ));
    push_local_contacts(&mut s, args, eph, ecl, &tret);
    do_print(&s, args);
    Ok(true)
}

/// One step of C's global `-solecl` loop.
fn solar_eclipse_global(
    args: &SweTestArgs,
    eph: &Ephemeris,
    cal: CalendarType,
    ifl: CalcFlags,
    search: EclipseFlags,
    t_ut: &mut f64,
) -> Result<bool, swisseph::Error> {
    let r = eph.sol_eclipse_when_glob(*t_ut, ifl, search, args.backward)?;
    let ecl = r.flags;
    let mut tret = [
        r.time_maximum,
        r.time_ra_conjunction,
        r.time_begin,
        r.time_end,
        r.time_totality_begin,
        r.time_totality_end,
        r.time_centerline_begin,
        r.time_centerline_end,
        0.0,
        0.0,
    ];
    *t_ut = tret[0];
    let mut s = String::new();
    let mut ecl_type = 0;
    for (bit, name, typ) in [
        (EclipseFlags::TOTAL, "total", ECL_SOL_TOTAL),
        (EclipseFlags::ANNULAR, "annular", ECL_SOL_ANNULAR),
        (EclipseFlags::HYBRID, "ann-tot", ECL_SOL_ANNULAR),
        (EclipseFlags::PARTIAL, "partial", ECL_SOL_PARTIAL),
    ] {
        if ecl.contains(bit) {
            name.clone_into(&mut s);
            ecl_type = typ;
        }
    }
    if ecl.contains(EclipseFlags::NONCENTRAL) && !ecl.contains(EclipseFlags::PARTIAL) {
        s.push_str(" non-central");
    }
    s.push_str(" solar\t");
    // C swe_sol_eclipse_where: eclipse_where for the place, eclipse_how there for attr[].
    let w = eph.sol_eclipse_where(*t_ut, ifl)?;
    let geopos_max = [w.central_longitude, w.central_latitude, 0.0];
    let mut attr = how_attr(&eph.eclipse_how_at(*t_ut, Body::Sun, None, ifl, geopos_max)?);
    attr[3] = w.core_diameter_km;
    tret_to_lmt_lat(eph, args, &mut tret);
    let (y, m, d, jut) = swisseph::date::revjul(tret[0], cal);
    let sgj = get_gregjul(cal, y);
    let mut short = format!(
        "{s}\t{d:>2}.{m:>2}.{y:>4}{sgj}\t{}\t{:.3}",
        hms(jut, false),
        attr[8]
    );
    s.push_str(&format!(
        "{d:>2}.{m:02}.{y:04}{sgj}\t{}\t{:.6} km\t{:.4}/{:.4}/{:.4}\tsaros {}\t{:.6}\n",
        hms(jut, false),
        attr[3],
        attr[8],
        attr[0],
        attr[2],
        saros(&attr),
        tret[0]
    ));
    push_global_contacts(&mut s, args, eph, &tret);
    s.push_str(&format!(
        "\t{}\t{}\t",
        dms_round_sec(geopos_max[0]),
        dms_round_sec(geopos_max[1])
    ));
    short.push('\t');
    if !ecl.intersects(EclipseFlags::PARTIAL | EclipseFlags::NONCENTRAL) {
        let loc = eph.sol_eclipse_when_loc(*t_ut - 10.0, ifl, geopos_max, false)?;
        if (loc.time_maximum - *t_ut).abs() > 2.0 {
            println!("when_loc returns wrong date");
        }
        attr = how_attr(&loc.attr);
        let dur = duration(loc.time_second_contact, loc.time_third_contact);
        s.push_str(&dur);
        short.push_str(&dur);
    }
    short.push_str(&format!("\t{}\t{}", attr[9] as i32, attr[10] as i32));
    s.push('\n');
    short.push('\n');
    if args.eclipse_filters.hocal {
        s = hocal_line(y, sgj, m, d, jut, ecl_type);
    }
    if args.short_output {
        print!("{short}");
    } else {
        do_print(&s, args);
    }
    Ok(true)
}

/// C `call_lunar_eclipse` (swetest.c:3101-3352).
fn call_lunar_eclipse(args: &SweTestArgs, eph: &Ephemeris, start_ut: f64, cal: CalendarType) {
    let ifl = build_epheflag(args);
    let search = search_flag(args, EclipseFlags::ALLTYPES_LUNAR);
    let geo = geopos(args);
    let local = args.eclipse_filters.local;

    print_geo_header(args, local);
    let mut t_ut = start_ut;
    for _ in 0..args.step_count {
        let res = if args.eclipse_filters.how {
            lunar_eclipse_how(args, eph, ifl, &geo, t_ut)
        } else if local {
            lunar_eclipse_local(args, eph, cal, ifl, &geo, &mut t_ut)
        } else {
            lunar_eclipse_global(args, eph, cal, ifl, search, &geo, &mut t_ut)
        };
        if let Err(e) = res {
            print!("{e}");
            return;
        }
        t_ut += direction(args);
    }
}

/// C `-lunecl -how`: eclipse type and umbral magnitude at the given time.
fn lunar_eclipse_how(
    args: &SweTestArgs,
    eph: &Ephemeris,
    ifl: CalcFlags,
    geo: &[f64; 3],
    t_ut: f64,
) -> Result<(), swisseph::Error> {
    let how = eph.lun_eclipse_how(t_ut, ifl, *geo)?;
    let typ = if how.flags.contains(EclipseFlags::TOTAL) {
        "total"
    } else if how.flags.contains(EclipseFlags::PARTIAL) {
        "partial"
    } else if how.flags.contains(EclipseFlags::PENUMBRAL) {
        "penumbral"
    } else {
        ""
    };
    let s = if typ.is_empty() {
        "no lunar eclipse \n".to_owned()
    } else {
        format!("{typ} lunar eclipse: {:.6} o/o \n", how.umbral_magnitude)
    };
    do_print(&s, args);
    Ok(())
}

/// The lunar eclipse type word (C: `strcpy` in the order total, penumbral, partial,
/// so the last matching flag wins) and the `-hocal` code.
fn lunar_type(ecl: EclipseFlags, total: &'static str) -> (&'static str, i32) {
    let mut out = ("", 0);
    for (bit, name, typ) in [
        (EclipseFlags::TOTAL, total, ECL_LUN_TOTAL),
        (EclipseFlags::PENUMBRAL, "penumb. ", ECL_LUN_PENUMBRAL),
        (EclipseFlags::PARTIAL, "partial ", ECL_LUN_PARTIAL),
    ] {
        if ecl.contains(bit) {
            out = (name, typ);
        }
    }
    out
}

/// C `sout_short` of a lunar eclipse.
fn lunar_short(
    s: &str,
    (y, m, d, jut): (i32, i32, i32, f64),
    sgj: &str,
    attr: &[f64; 11],
    tret: &[f64; 10],
) -> String {
    format!(
        "{s}\t{d:>2}.{m:>2}.{y:>4}{sgj}\t{}\t{:.3}\t{}\t{}\n",
        hms(jut, false),
        attr[8],
        duration(tret[2], tret[3]),
        saros(attr)
    )
}

/// One step of C's `-lunecl -local` loop.
fn lunar_eclipse_local(
    args: &SweTestArgs,
    eph: &Ephemeris,
    cal: CalendarType,
    ifl: CalcFlags,
    geo: &[f64; 3],
    t_ut: &mut f64,
) -> Result<(), swisseph::Error> {
    let r = eph.lun_eclipse_when_loc(*t_ut, ifl, *geo, args.backward)?;
    let ecl = r.flags;
    let attr = lunar_attr(&r.attr);
    let mut tret = [
        r.time_maximum,
        0.0,
        r.time_partial_begin,
        r.time_partial_end,
        r.time_totality_begin,
        r.time_totality_end,
        r.time_penumbral_begin,
        r.time_penumbral_end,
        r.time_moonrise,
        r.time_moonset,
    ];
    tret_to_lmt_lat(eph, args, &mut tret);
    *t_ut = tret[0];
    let mut s = lunar_type(ecl, "total   ").0.to_owned();
    s.push_str("lunar eclipse\t");
    let (y, m, d, jut) = swisseph::date::revjul(*t_ut, cal);
    let sgj = get_gregjul(cal, y);
    let short = lunar_short(&s, (y, m, d, jut), sgj, &attr, &tret);
    s.push_str(&format!(
        "{d:>2}.{m:02}.{y:04}{sgj}\t{}\t{:.4}/{:.4}\tsaros {}\t{:.6}\n",
        hms(jut, true),
        attr[0],
        attr[1],
        saros(&attr),
        *t_ut
    ));
    push_gap(&mut s, args);
    if ecl.contains(EclipseFlags::PENUMBBEG_VISIBLE) {
        s.push_str(&format!("  {} ", hms_from_tjd(tret[6])));
    } else {
        s.push_str("      -         ");
    }
    for (i, vis) in [
        (2, EclipseFlags::PARTBEG_VISIBLE),
        (4, EclipseFlags::TOTBEG_VISIBLE),
        (5, EclipseFlags::TOTEND_VISIBLE),
        (3, EclipseFlags::PARTEND_VISIBLE),
        (7, EclipseFlags::PENUMBEND_VISIBLE),
    ] {
        push_gap(&mut s, args);
        push_contact(&mut s, tret[i], ecl.contains(vis), "    -         ");
    }
    push_gap(&mut s, args);
    s.push_str(&deltat_field(eph, tret[0]));
    s.push('\n');
    print_lunar(args, &s, &short);
    Ok(())
}

/// One step of C's global `-lunecl` loop.
fn lunar_eclipse_global(
    args: &SweTestArgs,
    eph: &Ephemeris,
    cal: CalendarType,
    ifl: CalcFlags,
    search: EclipseFlags,
    geo: &[f64; 3],
    t_ut: &mut f64,
) -> Result<(), swisseph::Error> {
    let r = eph.lun_eclipse_when(*t_ut, ifl, search, args.backward)?;
    let mut tret = [
        r.time_maximum,
        0.0,
        r.time_partial_begin,
        r.time_partial_end,
        r.time_totality_begin,
        r.time_totality_end,
        r.time_penumbral_begin,
        r.time_penumbral_end,
        0.0,
        0.0,
    ];
    *t_ut = tret[0];
    let (typ, ecl_type) = lunar_type(r.flags, "total ");
    let mut s = format!("{typ}lunar eclipse\t");
    let attr = lunar_attr(&eph.lun_eclipse_how(*t_ut, ifl, *geo)?);
    tret_to_lmt_lat(eph, args, &mut tret);
    *t_ut = tret[0];
    // The place where the Moon is in the zenith at maximum.
    let xx = eph
        .calc_ut(*t_ut, Body::Moon, ifl | CalcFlags::EQUATORIAL)?
        .data;
    let (y, m, d, jut) = swisseph::date::revjul(*t_ut, cal);
    let mut lon = swisseph::math::normalize_degrees(
        xx[0] - swisseph::sidereal_time::sidereal_time(*t_ut, eph.config()) * 15.0,
    );
    if lon > 180.0 {
        lon -= 360.0;
    }
    let lat = xx[1];
    let sgj = get_gregjul(cal, y);
    let short = lunar_short(&s, (y, m, d, jut), sgj, &attr, &tret);
    s.push_str(&format!(
        "{d:>2}.{m:02}.{y:04}{sgj}\t{}\t{:.4}/{:.4}\tsaros {}\t{:.6}\n",
        hms(jut, true),
        attr[0],
        attr[1],
        saros(&attr),
        *t_ut
    ));
    push_gap(&mut s, args);
    s.push_str(&format!("  {} ", hms_from_tjd(tret[6])));
    for i in [2, 4, 5, 3] {
        push_gap(&mut s, args);
        push_contact(&mut s, tret[i], tret[i] != 0.0, "   -         ");
    }
    push_gap(&mut s, args);
    s.push_str(&hms_from_tjd(tret[7]));
    push_gap(&mut s, args);
    s.push_str(&deltat_field(eph, tret[0]));
    s.push('\n');
    if args.eclipse_filters.hocal {
        s = hocal_line(y, sgj, m, d, jut, ecl_type);
    }
    s.push_str(&format!(
        "\t{}\t{}\n",
        dms_round_sec(lon),
        dms_round_sec(lat)
    ));
    print_lunar(args, &s, &short);
    Ok(())
}

fn print_lunar(args: &SweTestArgs, s: &str, short: &str) {
    if args.short_output {
        print!("{short}");
    } else {
        do_print(s, args);
    }
}

/// C `call_lunar_occultation` (swetest.c:3584-3790).
fn call_occultation(args: &SweTestArgs, eph: &Ephemeris, start_ut: f64, cal: CalendarType) {
    let ifl = build_epheflag(args);
    let mut search = search_flag(args, EclipseFlags::ALLTYPES_SOLAR);
    let geo = geopos(args);
    let local = args.eclipse_filters.local;
    let dir = direction(args);

    let (body, starname) = resolve_first_body(args);
    let starname = starname.as_deref().filter(|s| !s.is_empty());
    // C swetest.c:1323: no occultation of the Moon by the Moon.
    let body = match body {
        Some(Body::Moon) | None => Body::Mercury,
        Some(b) => b,
    };
    let is_sun = starname.is_none() && body == Body::Sun;
    if local && !is_sun {
        search &= !(EclipseFlags::ANNULAR | EclipseFlags::HYBRID);
        if search.is_empty() {
            search = EclipseFlags::ALLTYPES_SOLAR;
        }
    }
    let occ = Occultation {
        body,
        starname,
        is_sun,
        ifl,
        search,
    };

    print_geo_header(args, local);
    let mut t_ut = start_ut;
    let mut ii = 0;
    let mut nloops = 0;
    while ii < args.step_count {
        nloops += 1;
        if nloops > SEARCH_RANGE_LUNAR_CYCLES {
            println!(
                "event search ended after {SEARCH_RANGE_LUNAR_CYCLES} lunar cycles at jd={t_ut:.6}"
            );
            return;
        }
        let res = if local {
            occultation_local(args, eph, cal, &occ, &geo, &mut t_ut)
        } else {
            occultation_global(args, eph, cal, &occ, &mut t_ut)
        };
        match res {
            Ok(true) => ii += 1,
            Ok(false) => {}
            Err(e) => {
                print!("{e}");
                return;
            }
        }
        t_ut += dir;
    }
}

/// The occulted object and search settings shared by the occultation steps.
struct Occultation<'a> {
    body: Body,
    starname: Option<&'a str>,
    is_sun: bool,
    ifl: CalcFlags,
    search: EclipseFlags,
}

/// One step of C's `-occult -local` loop. C searches one lunar cycle at a time
/// (`SE_ECL_ONE_TRY`); the library searches until it finds one, which lands on the same
/// event. Returns whether an occultation of a requested type was printed.
fn occultation_local(
    args: &SweTestArgs,
    eph: &Ephemeris,
    cal: CalendarType,
    occ: &Occultation<'_>,
    geo: &[f64; 3],
    t_ut: &mut f64,
) -> Result<bool, swisseph::Error> {
    let r = eph.lun_occult_when_loc(*t_ut, occ.body, occ.starname, occ.ifl, *geo, args.backward)?;
    let ecl = r.flags;
    let attr = how_attr(&r.attr);
    let mut tret = [
        r.time_maximum,
        r.time_first_contact,
        r.time_second_contact,
        r.time_third_contact,
        r.time_fourth_contact,
        r.time_rise,
        r.time_set,
        0.0,
        0.0,
        0.0,
    ];
    *t_ut = tret[0];
    tret_to_lmt_lat(eph, args, &mut tret);
    let mut s = String::new();
    let mut has_found = false;
    for (bit, name) in [
        (EclipseFlags::TOTAL, "total"),
        (EclipseFlags::ANNULAR, "annular"),
        (EclipseFlags::PARTIAL, "partial"),
    ] {
        if occ.search.contains(bit) && ecl.contains(bit) {
            s.push_str(name);
            has_found = true;
        }
    }
    if !occ.is_sun {
        let beg = ecl.contains(EclipseFlags::OCC_BEG_DAYLIGHT);
        let end = ecl.contains(EclipseFlags::OCC_END_DAYLIGHT);
        s.push_str(match (beg, end) {
            (true, true) => "(daytime)",
            (true, false) => "(sunset) ",
            (false, true) => "(sunrise)",
            (false, false) => "",
        });
    }
    push_gap(&mut s, args);
    while s.len() < 17 {
        s.push(' ');
    }
    if !has_found {
        return Ok(false);
    }
    let (y, m, d, jut) = swisseph::date::revjul(tret[0], cal);
    s.push_str(&format!(
        "{d:>2}.{m:02}.{y:04}\t{}\t{:.6}\t{:.6}\n",
        hms(jut, true),
        attr[0],
        tret[0]
    ));
    push_local_contacts(&mut s, args, eph, ecl, &tret);
    do_print(&s, args);
    Ok(true)
}

/// One step of C's global `-occult` loop.
fn occultation_global(
    args: &SweTestArgs,
    eph: &Ephemeris,
    cal: CalendarType,
    occ: &Occultation<'_>,
    t_ut: &mut f64,
) -> Result<bool, swisseph::Error> {
    let r = eph.lun_occult_when_glob(
        *t_ut,
        occ.body,
        occ.starname,
        occ.ifl,
        occ.search,
        args.backward,
    )?;
    let ecl = r.flags;
    let mut s = String::new();
    let mut ecl_type = 0;
    for (bit, name, typ) in [
        (EclipseFlags::TOTAL, "total   ", ECL_SOL_TOTAL),
        (EclipseFlags::ANNULAR, "annular ", ECL_SOL_ANNULAR),
        (EclipseFlags::HYBRID, "ann-tot ", ECL_SOL_ANNULAR),
        (EclipseFlags::PARTIAL, "partial ", ECL_SOL_PARTIAL),
    ] {
        if ecl.contains(bit) {
            name.clone_into(&mut s);
            ecl_type = typ;
        }
    }
    if ecl.contains(EclipseFlags::NONCENTRAL) && !ecl.contains(EclipseFlags::PARTIAL) {
        s.push_str("non-central ");
    }
    let mut tret = [
        r.time_maximum,
        r.time_ra_conjunction,
        r.time_begin,
        r.time_end,
        r.time_totality_begin,
        r.time_totality_end,
        r.time_centerline_begin,
        r.time_centerline_end,
        0.0,
        0.0,
    ];
    *t_ut = tret[0];
    // C swe_lun_occult_where: eclipse_where for the place, eclipse_how there for attr[].
    let w = eph.lun_occult_where(*t_ut, occ.body, occ.starname, occ.ifl)?;
    let geopos_max = [w.central_longitude, w.central_latitude, 0.0];
    let mut attr =
        how_attr(&eph.eclipse_how_at(*t_ut, occ.body, occ.starname, occ.ifl, geopos_max)?);
    attr[3] = w.core_diameter_km;
    tret_to_lmt_lat(eph, args, &mut tret);
    let (y, m, d, jut) = swisseph::date::revjul(tret[0], cal);
    s.push_str(&format!(
        "{d:>2}.{m:02}.{y:04}\t{}\t{:.6} km\t{:.6}\t{:.6}\n",
        hms(jut, true),
        attr[3],
        attr[0],
        tret[0]
    ));
    push_global_contacts(&mut s, args, eph, &tret);
    let round_min = |x: f64| format::dms(x, format::DmsFlags::ROUND_MIN, false);
    s.push_str(&format!(
        "\t{}\t{}",
        round_min(geopos_max[0]),
        round_min(geopos_max[1])
    ));
    if !ecl.intersects(EclipseFlags::PARTIAL | EclipseFlags::NONCENTRAL) {
        let loc = eph.lun_occult_when_loc(
            *t_ut - 10.0,
            occ.body,
            occ.starname,
            occ.ifl,
            geopos_max,
            false,
        )?;
        if (loc.time_maximum - *t_ut).abs() > 2.0 {
            println!("when_loc returns wrong date");
        }
        s.push_str(&format!(
            "\t{}",
            duration(loc.time_second_contact, loc.time_third_contact)
        ));
    }
    s.push('\n');
    if args.eclipse_filters.hocal {
        s = hocal_line(y, "", m, d, jut, ecl_type);
    }
    do_print(&s, args);
    Ok(true)
}

// ---------------------------------------------------------------------------
// Heliacal events
// ---------------------------------------------------------------------------

fn call_heliacal(args: &SweTestArgs, eph: &Ephemeris, start_ut: f64) {
    use swisseph::heliacal::HeliacalEventType;

    let epheflag = build_epheflag(args);
    let geo = geopos(args);
    let nstep = if args.step_count == 0 {
        1
    } else {
        args.step_count
    };

    let (body, starname) = resolve_first_body(args);
    let object_name = if let Some(ref s) = starname {
        s.clone()
    } else if let Some(b) = body {
        eph.get_planet_name(b)
    } else {
        "Sun".to_owned()
    };

    let mut datm = args.atmosphere;
    let mut dobs = [0.0_f64; 6];
    dobs[..args.observer_params.len().min(6)]
        .copy_from_slice(&args.observer_params[..args.observer_params.len().min(6)]);

    let mut helflag = HeliacalFlags::from_bits_truncate(args.hel_flag as u32);
    if args.hel_using_av {
        helflag |= HeliacalFlags::AV;
    }

    if args.with_header {
        do_print(
            &format!(
                "\ngeo. long {:.6}, lat {:.6}, alt {:.6}\n\n",
                args.geo_longitude, args.geo_latitude, args.geo_elevation
            ),
            args,
        );
    }

    let event_type = match args.search_flag {
        1 => HeliacalEventType::MorningFirst,
        2 => HeliacalEventType::EveningLast,
        3 => HeliacalEventType::EveningFirst,
        4 => HeliacalEventType::MorningLast,
        _ => HeliacalEventType::MorningFirst,
    };

    let event_name = |et: HeliacalEventType| -> &'static str {
        match et {
            HeliacalEventType::MorningFirst => "heliacal rising ",
            HeliacalEventType::EveningLast => "heliacal setting",
            HeliacalEventType::EveningFirst => "evening first   ",
            HeliacalEventType::MorningLast => "morning last    ",
            HeliacalEventType::AcronymchalRising => "evening rising  ",
            HeliacalEventType::AcronymchalSetting => "morning setting ",
        }
    };

    let mut t_ut = start_ut;

    for _ in 0..nstep {
        let result = match eph.heliacal_ut(
            t_ut,
            &geo,
            &mut datm,
            &mut dobs,
            &object_name,
            event_type,
            epheflag,
            helflag,
        ) {
            Ok(r) => r,
            Err(e) => {
                eprintln!("error: {e}");
                return;
            }
        };

        let tjd = result.start_visible;
        let (y, m, d, _, _cal) = jd_to_date(tjd);

        if helflag.contains(HeliacalFlags::AV) {
            do_print(
                &format!(
                    "{} {}: {}/{:02}/{:02} {} UT ({:.5})\n",
                    object_name,
                    event_name(event_type),
                    y,
                    m,
                    d,
                    hms_from_tjd(tjd).trim(),
                    tjd,
                ),
                args,
            );
        } else {
            let opt_time = if result.optimum_visibility != 0.0 {
                hms_from_tjd(result.optimum_visibility).trim().to_owned()
            } else {
                "-".to_owned()
            };
            let end_time = if result.end_visible != 0.0 {
                hms_from_tjd(result.end_visible).trim().to_owned()
            } else {
                "-".to_owned()
            };
            let dur = if result.end_visible != 0.0 && result.start_visible != 0.0 {
                (result.end_visible - result.start_visible) * 1440.0
            } else {
                0.0
            };
            do_print(
                &format!(
                    "{} {}: {}/{:02}/{:02} {} UT ({:.5}), opt {opt_time}, end {end_time}, dur {dur:.1} min\n",
                    object_name,
                    event_name(event_type),
                    y,
                    m,
                    d,
                    hms_from_tjd(tjd).trim(),
                    tjd,
                ),
                args,
            );
        }

        t_ut = tjd + 1.0;
    }
}

// ---------------------------------------------------------------------------
// Orbital elements
// ---------------------------------------------------------------------------

/// C `orbital_elements` (swetest.c:2871), called after each body's position line.
pub(crate) fn print_orbital_elements(
    args: &SweTestArgs,
    eph: &Ephemeris,
    spec: &BodySpec,
    tjd_tt: f64,
    iflag: CalcFlags,
) {
    let Some(body) = compute::resolve_body(spec, args) else {
        return;
    };
    // C's own pre-check (swecl.c:5800); its serr ends in "\n", printed with "%s\n".
    // SE_MEAN_NODE..SE_OSCU_APOG = 10..13, SE_INTP_APOG/PERG = 21/22.
    let ipl = compute::body_to_ipl(body);
    if ipl <= 0 || matches!(ipl, 10..=13 | 21 | 22) {
        println!("error in swe_get_orbital_elements(): object {ipl} not valid\n");
        return;
    }
    match eph.get_orbital_elements(tjd_tt, body, iflag) {
        Ok(el) => {
            let peri_jd = el.perihelion_passage;
            let (py, pm, pd, pjut, _pcal) = jd_to_date(peri_jd);
            let sdateperi = format!("{pd:>2}.{pm:02}.{py:04},{}", hms(pjut, true),);

            println!("semiaxis         \t{:.6}", el.semi_major_axis);
            println!("eccentricity     \t{:.6}", el.eccentricity);
            println!("inclination      \t{:.6}", el.inclination);
            println!("asc. node       \t{:.6}", el.ascending_node);
            println!("arg. pericenter  \t{:.6}", el.arg_perihelion);
            println!("pericenter       \t{:.6}", el.perihelion_lon);
            println!("mean longitude   \t{:.6}", el.mean_longitude);
            println!("mean anomaly     \t{:.6}", el.mean_anomaly);
            println!("ecc. anomaly     \t{:.6}", el.eccentric_anomaly);
            println!("true anomaly     \t{:.6}", el.true_anomaly);
            println!(
                "time pericenter  \t{:.6} {sdateperi}",
                el.perihelion_passage
            );
            println!("dist. pericenter \t{:.6}", el.perihelion_distance);
            println!("dist. apocenter  \t{:.6}", el.aphelion_distance);
            println!("mean daily motion\t{:.6}", el.mean_daily_motion);
            println!("sid. period (y)  \t{:.6}", el.sidereal_period);
            println!("trop. period (y) \t{:.6}", el.tropical_period);
            println!("synodic cycle (d)\t{:.6}", el.synodic_period);
        }
        Err(e) => println!("{e}"),
    }
}

// ---------------------------------------------------------------------------
// Main dispatch
// ---------------------------------------------------------------------------

pub fn run(args: &SweTestArgs, eph: &Ephemeris) {
    let start = compute::resolve_start_jd(args, eph);
    // C hands the RAW input JD (`tjd`, swetest.c:1511) to do_special_event as `t_ut`, before
    // any ET->UT or LMT->UT conversion: special events treat the -b date as UT in every
    // time mode. `tjd_ut` would shift the search start by delta T (swisseph-rs/193).
    let t_ut = start.tjd_in;

    if let Some(event) = args.special_event {
        match event {
            SpecialEvent::RiseSet => call_rise_set(args, eph, t_ut),
            SpecialEvent::MeridianTransit => call_meridian_transit(args, eph, t_ut, start.cal),
            SpecialEvent::SolarEclipse => call_solar_eclipse(args, eph, t_ut, start.cal),
            SpecialEvent::LunarEclipse => call_lunar_eclipse(args, eph, t_ut, start.cal),
            SpecialEvent::Occultation => call_occultation(args, eph, t_ut, start.cal),
            SpecialEvent::Heliacal => call_heliacal(args, eph, t_ut),
        }
    }
}
