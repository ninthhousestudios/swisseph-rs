use swisseph::Ephemeris;
use swisseph::flags::{CalcFlags, EclipseFlags, HeliacalFlags, RiseSetFlags};
use swisseph::types::{Body, CalendarType};

use crate::args::{BodySpec, EclipseFilters, SpecialEvent, SweTestArgs, TimeMode};
use crate::compute;
use crate::format;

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

fn hms_from_tjd(tjd: f64) -> String {
    let mut x = (tjd + 0.5) % 1.0;
    if x < 0.0 {
        x += 1.0;
    }
    format!("{} ", hms(x * 24.0, true))
}

fn get_gregjul(cal: CalendarType, year: i32) -> &'static str {
    match cal {
        CalendarType::Julian => " jul",
        CalendarType::Gregorian if year < 1700 => " greg",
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

fn saros_str(series: f64, member: f64) -> String {
    format!("{}/{}", series as i32, member as i32)
}

fn eclipse_type_str(flags: EclipseFlags) -> &'static str {
    if flags.contains(EclipseFlags::TOTAL) {
        "total"
    } else if flags.contains(EclipseFlags::HYBRID) {
        "ann-tot"
    } else if flags.contains(EclipseFlags::ANNULAR) {
        "annular"
    } else if flags.contains(EclipseFlags::PARTIAL) {
        "partial"
    } else if flags.contains(EclipseFlags::PENUMBRAL) {
        "penumbral"
    } else {
        ""
    }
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
            eph.lmt_to_lat(lmt, args.geo_longitude).unwrap_or(lmt)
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

    if args.with_header {
        print!(
            "\ngeo. long {:.6}, lat {:.6}, alt {:.6}",
            geo[0], geo[1], geo[2]
        );
    }
    println!();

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

fn call_meridian_transit(args: &SweTestArgs, eph: &Ephemeris, start_ut: f64) {
    let epheflag = build_epheflag(args);
    let geo = geopos(args);
    let (body, starname) = resolve_first_body(args);
    let body = body.unwrap_or(Body::Sun);

    let nstep = if args.step_count == 0 {
        1
    } else {
        args.step_count
    };

    if args.with_header {
        do_print(
            &format!(
                "\ngeo. long {:.6}, lat {:.6}, alt {:.6}\n\n",
                args.geo_longitude, args.geo_latitude, args.geo_elevation
            ),
            args,
        );
    }

    let mut t_ut = start_ut;

    for _ in 0..nstep {
        let mt_result = eph.rise_trans(
            t_ut,
            body,
            starname.as_deref(),
            epheflag,
            RiseSetFlags::MTRANSIT,
            geo,
            args.atmosphere[0],
            args.atmosphere[1],
        );
        let it_search_t = mt_result.as_ref().map(|r| r.time).unwrap_or(t_ut);
        let it_result = eph.rise_trans(
            it_search_t,
            body,
            starname.as_deref(),
            epheflag,
            RiseSetFlags::ITRANSIT,
            geo,
            args.atmosphere[0],
            args.atmosphere[1],
        );

        let mut line = String::new();
        line.push_str("mtransit ");
        if let Ok(r) = &mt_result {
            let (y, m, d, jut, _) = jd_to_date(r.time);
            line.push_str(&format!("{d:>2}.{m:02}.{y:04}\t{}    ", hms(jut, true)));
        } else {
            line.push_str("         -\t           -    ");
        }
        line.push_str("itransit ");
        if let Ok(r) = &it_result {
            let (y, m, d, jut, _) = jd_to_date(r.time);
            line.push_str(&format!("{d:>2}.{m:02}.{y:04}\t{}    ", hms(jut, true)));
        } else {
            line.push_str("         -\t           -    ");
        }
        line.push('\n');
        do_print(&line, args);

        if let Ok(r) = mt_result {
            t_ut = r.time + 0.001;
        } else {
            t_ut += 1.0;
        }
    }
}

// ---------------------------------------------------------------------------
// Solar eclipse
// ---------------------------------------------------------------------------

fn call_solar_eclipse(args: &SweTestArgs, eph: &Ephemeris, start_ut: f64) {
    let ifl = build_epheflag(args);
    let ifltype = eclipse_ifltype(&args.eclipse_filters);
    let geo = geopos(args);
    let nstep = if args.step_count == 0 {
        1
    } else {
        args.step_count
    };

    if args.eclipse_filters.how {
        call_solar_eclipse_how(args, eph, start_ut, ifl, &geo);
        return;
    }

    if args.eclipse_filters.local {
        if args.with_header {
            do_print(
                &format!(
                    "\ngeo. long {:.6}, lat {:.6}, alt {:.6}\n\n",
                    args.geo_longitude, args.geo_latitude, args.geo_elevation
                ),
                args,
            );
        }
        call_solar_eclipse_local(args, eph, start_ut, ifl, ifltype, &geo, nstep);
    } else {
        do_print("\n", args);
        call_solar_eclipse_global(args, eph, start_ut, ifl, ifltype, nstep);
    }
}

fn call_solar_eclipse_how(
    args: &SweTestArgs,
    eph: &Ephemeris,
    tjd_ut: f64,
    ifl: CalcFlags,
    geo: &[f64; 3],
) {
    match eph.sol_eclipse_how(tjd_ut, ifl, *geo) {
        Ok(how) => {
            let typ = eclipse_type_str(how.flags);
            if typ.is_empty() {
                do_print("no solar eclipse\n", args);
            } else {
                do_print(
                    &format!("{typ} solar eclipse: {:.6}\n", how.magnitude),
                    args,
                );
            }
        }
        Err(e) => eprintln!("error: {e}"),
    }
}

fn call_solar_eclipse_local(
    args: &SweTestArgs,
    eph: &Ephemeris,
    start_ut: f64,
    ifl: CalcFlags,
    ifltype: EclipseFlags,
    geo: &[f64; 3],
    nstep: i32,
) {
    let mut t_ut = start_ut;
    let mut ii = 0;

    while ii < nstep {
        let result = match eph.sol_eclipse_when_loc(t_ut, ifl, *geo, args.backward) {
            Ok(r) => r,
            Err(e) => {
                eprintln!("error: {e}");
                return;
            }
        };

        let ecl = result.attr.flags;
        if !ifltype.is_empty() && (ecl & ifltype).is_empty() {
            t_ut = result.time_maximum + (if args.backward { -10.0 } else { 10.0 });
            continue;
        }

        let typ = if ecl.contains(EclipseFlags::TOTAL) {
            "total   "
        } else if ecl.contains(EclipseFlags::ANNULAR) {
            "annular "
        } else {
            "partial "
        };

        let tmax = result.time_maximum;
        let (y, m, d, jut, cal) = jd_to_date(tmax);
        let sgj = get_gregjul(cal, y);
        let saros = saros_str(result.attr.saros_series, result.attr.saros_member);

        let mut s = format!(
            "{typ}solar eclipse\t{d:>2}.{m:02}.{y:04}{sgj}\t{}\t{:.4}/{:.4}/{:.4}\tsaros {saros}\t{tmax:.6}\n",
            hms(jut, true),
            result.attr.nasa_magnitude,
            result.attr.magnitude,
            result.attr.obscuration,
        );

        // Contacts
        let mut cline = String::from("\t");
        for &(t, _vis) in &[
            (result.time_first_contact, EclipseFlags::VISIBLE),
            (result.time_second_contact, EclipseFlags::VISIBLE),
            (result.time_third_contact, EclipseFlags::VISIBLE),
            (result.time_fourth_contact, EclipseFlags::VISIBLE),
        ] {
            if t != 0.0 {
                cline.push_str(&format!("{} ", hms_from_tjd(t)));
            } else {
                cline.push_str("   -         ");
            }
        }
        let dt = swisseph::deltat::calc_deltat(tmax, eph.config()) * 86400.0;
        let cline_trimmed = cline.trim_end();
        s.push_str(cline_trimmed);
        s.push_str(&format!(" dt={dt:.1}\n"));
        do_print(&s, args);

        t_ut = tmax + (if args.backward { -10.0 } else { 10.0 });
        ii += 1;
    }
}

fn call_solar_eclipse_global(
    args: &SweTestArgs,
    eph: &Ephemeris,
    start_ut: f64,
    ifl: CalcFlags,
    ifltype: EclipseFlags,
    nstep: i32,
) {
    let mut t_ut = start_ut;

    for _ in 0..nstep {
        let result = match eph.sol_eclipse_when_glob(t_ut, ifl, ifltype, args.backward) {
            Ok(r) => r,
            Err(e) => {
                eprintln!("error: {e}");
                return;
            }
        };

        let tmax = result.time_maximum;
        let ecl = result.flags;

        let where_result = eph.sol_eclipse_where(tmax, ifl);
        let how_result = if let Ok(ref w) = where_result {
            eph.sol_eclipse_how(tmax, ifl, [w.central_longitude, w.central_latitude, 0.0])
                .ok()
        } else {
            None
        };

        let mut typ = eclipse_type_str(ecl).to_owned();
        if ecl.contains(EclipseFlags::NONCENTRAL) && !ecl.contains(EclipseFlags::PARTIAL) {
            typ.push_str(" non-central");
        }

        let (y, m, d, jut, cal) = jd_to_date(tmax);
        let sgj = get_gregjul(cal, y);
        let attr = how_result.as_ref();
        let path_km = attr.map(|a| a.core_diameter_km).unwrap_or(0.0);
        let nasa_mag = attr.map(|a| a.nasa_magnitude).unwrap_or(0.0);
        let mag = attr.map(|a| a.magnitude).unwrap_or(0.0);
        let obsc = attr.map(|a| a.obscuration).unwrap_or(0.0);
        let saros = attr
            .map(|a| saros_str(a.saros_series, a.saros_member))
            .unwrap_or_default();

        let mut s = format!(
            "{typ} solar\t{d:>2}.{m:02}.{y:04}{sgj}\t{}\t{path_km:.6} km\t{nasa_mag:.4}/{mag:.4}/{obsc:.4}\tsaros {saros}\t{tmax:.6}\n",
            hms(jut, false),
        );

        // Contact times
        let mut cline = String::from("\t");
        for &t in &[
            result.time_begin,
            result.time_totality_begin,
            result.time_totality_end,
            result.time_end,
        ] {
            if t != 0.0 {
                cline.push_str(&format!("{} ", hms_from_tjd(t)));
            } else {
                cline.push_str("   -         ");
            }
        }
        let dt = swisseph::deltat::calc_deltat(tmax, eph.config()) * 86400.0;
        let cline_trimmed = cline.trim_end();
        s.push_str(cline_trimmed);
        s.push_str(&format!(" dt={dt:.1}\n"));

        // Geographic coordinates of maximum, then a tab and, for central total/
        // annular eclipses, the duration of totality there (swetest.c:3529-3546).
        if let Ok(ref w) = where_result {
            let geopos_max = [w.central_longitude, w.central_latitude, 0.0];
            s.push_str(&format!(
                "\t{}\t{}\t",
                dms_round_sec(geopos_max[0]),
                dms_round_sec(geopos_max[1]),
            ));
            if !ecl.intersects(EclipseFlags::PARTIAL | EclipseFlags::NONCENTRAL) {
                match eph.sol_eclipse_when_loc(tmax - 10.0, ifl, geopos_max, false) {
                    Ok(loc) => {
                        if (loc.time_maximum - tmax).abs() > 2.0 {
                            s.push_str("when_loc returns wrong date\n");
                        }
                        let dt = (loc.time_third_contact - loc.time_second_contact) * 24.0 * 60.0;
                        s.push_str(&format!("{} min {:4.2} sec", dt as i32, (dt % 1.0) * 60.0));
                    }
                    Err(e) => {
                        do_print(&s, args);
                        print!("{e}");
                        return;
                    }
                }
            }
            s.push('\n');
        }

        do_print(&s, args);

        t_ut = tmax + (if args.backward { -10.0 } else { 10.0 });
    }
}

// ---------------------------------------------------------------------------
// Lunar eclipse
// ---------------------------------------------------------------------------

fn call_lunar_eclipse(args: &SweTestArgs, eph: &Ephemeris, start_ut: f64) {
    let ifl = build_epheflag(args);
    let ifltype = eclipse_ifltype(&args.eclipse_filters);
    let geo = geopos(args);
    let nstep = if args.step_count == 0 {
        1
    } else {
        args.step_count
    };

    if args.eclipse_filters.how {
        match eph.lun_eclipse_how(start_ut, ifl, geo) {
            Ok(how) => {
                let typ = eclipse_type_str(how.flags);
                if typ.is_empty() {
                    do_print("no lunar eclipse\n", args);
                } else {
                    do_print(
                        &format!("{typ} lunar eclipse: {:.6} o/o\n", how.umbral_magnitude),
                        args,
                    );
                }
            }
            Err(e) => eprintln!("error: {e}"),
        }
        return;
    }

    if args.eclipse_filters.local {
        if args.with_header {
            do_print(
                &format!(
                    "\ngeo. long {:.6}, lat {:.6}, alt {:.6}\n\n",
                    args.geo_longitude, args.geo_latitude, args.geo_elevation
                ),
                args,
            );
        }
        call_lunar_eclipse_local(args, eph, start_ut, ifl, ifltype, &geo, nstep);
    } else {
        do_print("\n", args);
        call_lunar_eclipse_global(args, eph, start_ut, ifl, ifltype, &geo, nstep);
    }
}

fn call_lunar_eclipse_local(
    args: &SweTestArgs,
    eph: &Ephemeris,
    start_ut: f64,
    ifl: CalcFlags,
    ifltype: EclipseFlags,
    geo: &[f64; 3],
    nstep: i32,
) {
    let mut t_ut = start_ut;

    for _ in 0..nstep {
        let result = match eph.lun_eclipse_when_loc(t_ut, ifl, *geo, args.backward) {
            Ok(r) => r,
            Err(e) => {
                eprintln!("error: {e}");
                return;
            }
        };

        let ecl = result.attr.flags;
        if !ifltype.is_empty() && (ecl & ifltype).is_empty() {
            t_ut = result.time_maximum + (if args.backward { -25.0 } else { 25.0 });
            continue;
        }

        let typ = if ecl.contains(EclipseFlags::TOTAL) {
            "total   "
        } else if ecl.contains(EclipseFlags::PENUMBRAL) {
            "penumb. "
        } else {
            "partial "
        };

        let tmax = result.time_maximum;
        let (y, m, d, jut, cal) = jd_to_date(tmax);
        let sgj = get_gregjul(cal, y);
        let saros = saros_str(result.attr.saros_series, result.attr.saros_member);

        let mut s = format!(
            "{typ}lunar eclipse\t{d:>2}.{m:02}.{y:04}{sgj}\t{}\t{:.4}/{:.4}\tsaros {saros}\t{tmax:.6}\n",
            hms(jut, true),
            result.attr.umbral_magnitude,
            result.attr.penumbral_magnitude,
        );

        // Visibility-gated phase times
        let mut cline = String::from("\t");
        let contacts = [
            (result.time_penumbral_begin, EclipseFlags::PENUMBBEG_VISIBLE),
            (result.time_partial_begin, EclipseFlags::PARTBEG_VISIBLE),
            (result.time_totality_begin, EclipseFlags::TOTBEG_VISIBLE),
            (result.time_totality_end, EclipseFlags::TOTEND_VISIBLE),
            (result.time_partial_end, EclipseFlags::PARTEND_VISIBLE),
        ];
        for (t, vis_flag) in contacts {
            if t != 0.0 && ecl.contains(vis_flag) {
                cline.push_str(&format!("  {} ", hms_from_tjd(t)));
            } else {
                cline.push_str("      -         ");
            }
        }
        let dt = swisseph::deltat::calc_deltat(tmax, eph.config()) * 86400.0;
        let cline_trimmed = cline.trim_end();
        s.push_str(cline_trimmed);
        s.push_str(&format!(" dt={dt:.1}\n"));
        do_print(&s, args);

        t_ut = tmax + (if args.backward { -25.0 } else { 25.0 });
    }
}

fn call_lunar_eclipse_global(
    args: &SweTestArgs,
    eph: &Ephemeris,
    start_ut: f64,
    ifl: CalcFlags,
    ifltype: EclipseFlags,
    geo: &[f64; 3],
    nstep: i32,
) {
    let mut t_ut = start_ut;

    for _ in 0..nstep {
        let result = match eph.lun_eclipse_when(t_ut, ifl, ifltype, args.backward) {
            Ok(r) => r,
            Err(e) => {
                eprintln!("error: {e}");
                return;
            }
        };

        let tmax = result.time_maximum;
        let ecl = result.flags;

        let how = eph.lun_eclipse_how(tmax, ifl, *geo).ok();

        let typ = if ecl.contains(EclipseFlags::TOTAL) {
            "total "
        } else if ecl.contains(EclipseFlags::PENUMBRAL) {
            "penumb. "
        } else {
            "partial "
        };

        let (y, m, d, jut, cal) = jd_to_date(tmax);
        let sgj = get_gregjul(cal, y);
        let attr_mag = how.as_ref().map(|h| h.umbral_magnitude).unwrap_or(0.0);
        let attr_dr = how.as_ref().map(|h| h.penumbral_magnitude).unwrap_or(0.0);
        let saros = how
            .as_ref()
            .map(|h| saros_str(h.saros_series, h.saros_member))
            .unwrap_or_default();

        let mut s = format!(
            "{typ}lunar eclipse\t{d:>2}.{m:02}.{y:04}{sgj}\t{}\t{attr_mag:.4}/{attr_dr:.4}\tsaros {saros}\t{tmax:.6}\n",
            hms(jut, true),
        );

        // Contact times (ungated for global)
        let mut cline = String::from("\t");
        let contacts = [
            result.time_penumbral_begin,
            result.time_partial_begin,
            result.time_totality_begin,
            result.time_totality_end,
            result.time_partial_end,
            result.time_penumbral_end,
        ];
        for t in contacts {
            if t != 0.0 {
                cline.push_str(&format!("{} ", hms_from_tjd(t)));
            } else {
                cline.push_str("   -         ");
            }
        }
        let dt = swisseph::deltat::calc_deltat(tmax, eph.config()) * 86400.0;
        let cline_trimmed = cline.trim_end();
        s.push_str(cline_trimmed);
        s.push_str(&format!(" dt={dt:.1}\n"));
        do_print(&s, args);

        t_ut = tmax + (if args.backward { -1.0 } else { 1.0 });
    }
}

// ---------------------------------------------------------------------------
// Occultation
// ---------------------------------------------------------------------------

fn call_occultation(args: &SweTestArgs, eph: &Ephemeris, start_ut: f64) {
    let ifl = build_epheflag(args);
    let ifltype = eclipse_ifltype(&args.eclipse_filters);
    let geo = geopos(args);
    let nstep = if args.step_count == 0 {
        1
    } else {
        args.step_count
    };

    let (mut body, starname) = resolve_first_body(args);
    if body == Some(Body::Moon) {
        body = Some(Body::Mercury);
    }
    let body = body.unwrap_or(Body::Mercury);

    do_print("\n", args);

    if args.eclipse_filters.local {
        if args.with_header {
            do_print(
                &format!(
                    "geo. long {:.6}, lat {:.6}, alt {:.6}\n\n",
                    args.geo_longitude, args.geo_latitude, args.geo_elevation
                ),
                args,
            );
        }
        call_occultation_local(
            args,
            eph,
            start_ut,
            ifl,
            ifltype,
            body,
            starname.as_deref(),
            &geo,
            nstep,
        );
    } else {
        call_occultation_global(
            args,
            eph,
            start_ut,
            ifl,
            ifltype,
            body,
            starname.as_deref(),
            nstep,
        );
    }
}

#[allow(clippy::too_many_arguments)]
fn call_occultation_local(
    args: &SweTestArgs,
    eph: &Ephemeris,
    start_ut: f64,
    ifl: CalcFlags,
    ifltype: EclipseFlags,
    body: Body,
    starname: Option<&str>,
    geo: &[f64; 3],
    nstep: i32,
) {
    let mut t_ut = start_ut;
    let mut ii = 0;

    while ii < nstep {
        let result = match eph.lun_occult_when_loc(t_ut, body, starname, ifl, *geo, args.backward) {
            Ok(r) => r,
            Err(e) => {
                eprintln!("error: {e}");
                return;
            }
        };

        let ecl = result.flags;
        if ecl.is_empty() {
            t_ut += if args.backward { -10.0 } else { 10.0 };
            continue;
        }

        if !ifltype.is_empty() && (ecl & ifltype).is_empty() {
            t_ut = result.time_maximum + (if args.backward { -10.0 } else { 10.0 });
            continue;
        }

        let typ = eclipse_type_str(ecl);
        let tmax = result.time_maximum;
        let (y, m, d, jut, _cal) = jd_to_date(tmax);

        let mut s = format!(
            "{typ:<17}{d:>2}.{m:02}.{y:04}\t{}\t{:.6}\t{tmax:.6}\n",
            hms(jut, true),
            result.attr.magnitude,
        );

        // Contacts
        let mut cline = String::from("\t");
        for t in [
            result.time_first_contact,
            result.time_second_contact,
            result.time_third_contact,
            result.time_fourth_contact,
        ] {
            if t != 0.0 {
                cline.push_str(&format!("{} ", hms_from_tjd(t)));
            } else {
                cline.push_str("   -         ");
            }
        }
        let dt = swisseph::deltat::calc_deltat(tmax, eph.config()) * 86400.0;
        let cline_trimmed = cline.trim_end();
        s.push_str(cline_trimmed);
        s.push_str(&format!(" dt={dt:.1}\n"));
        do_print(&s, args);

        t_ut = tmax + (if args.backward { -1.0 } else { 1.0 });
        ii += 1;
    }
}

#[allow(clippy::too_many_arguments)]
fn call_occultation_global(
    args: &SweTestArgs,
    eph: &Ephemeris,
    start_ut: f64,
    ifl: CalcFlags,
    ifltype: EclipseFlags,
    body: Body,
    starname: Option<&str>,
    nstep: i32,
) {
    let mut t_ut = start_ut;
    let mut ii = 0;

    while ii < nstep {
        let result =
            match eph.lun_occult_when_glob(t_ut, body, starname, ifl, ifltype, args.backward) {
                Ok(r) => r,
                Err(e) => {
                    eprintln!("error: {e}");
                    return;
                }
            };

        let ecl = result.flags;
        if ecl.is_empty() {
            t_ut += if args.backward { -1.0 } else { 1.0 };
            continue;
        }

        let tmax = result.time_maximum;

        let mut typ = eclipse_type_str(ecl).to_owned();
        if ecl.contains(EclipseFlags::NONCENTRAL) && !ecl.contains(EclipseFlags::PARTIAL) {
            typ.push_str(" non-central");
        }

        let where_result = eph.lun_occult_where(tmax, body, starname, ifl);

        let (y, m, d, jut, _cal) = jd_to_date(tmax);
        let path_km = where_result
            .as_ref()
            .ok()
            .map(|w| w.core_diameter_km)
            .unwrap_or(0.0);

        let mut s = format!(
            "{typ:<17}{d:>2}.{m:02}.{y:04}\t{}\t{path_km:.6} km\t{tmax:.6}\n",
            hms(jut, true),
        );

        // Contact times
        let mut cline = String::from("\t");
        for t in [
            result.time_begin,
            result.time_totality_begin,
            result.time_totality_end,
            result.time_end,
        ] {
            if t != 0.0 {
                cline.push_str(&format!("{} ", hms_from_tjd(t)));
            } else {
                cline.push_str("   -         ");
            }
        }
        let dt = swisseph::deltat::calc_deltat(tmax, eph.config()) * 86400.0;
        let cline_trimmed = cline.trim_end();
        s.push_str(cline_trimmed);
        s.push_str(&format!(" dt={dt:.1}\n"));

        // Geographic coordinates
        if let Ok(ref w) = where_result {
            s.push_str(&format!(
                "\t{}\t{}\n",
                dms_round_sec(w.central_longitude),
                dms_round_sec(w.central_latitude),
            ));
        }

        do_print(&s, args);

        t_ut = tmax + (if args.backward { -1.0 } else { 1.0 });
        ii += 1;
    }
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
    let start = compute::resolve_start_jd(args, eph.config());

    if let Some(event) = args.special_event {
        match event {
            SpecialEvent::RiseSet => call_rise_set(args, eph, start.tjd_ut),
            SpecialEvent::MeridianTransit => call_meridian_transit(args, eph, start.tjd_ut),
            SpecialEvent::SolarEclipse => call_solar_eclipse(args, eph, start.tjd_ut),
            SpecialEvent::LunarEclipse => call_lunar_eclipse(args, eph, start.tjd_ut),
            SpecialEvent::Occultation => call_occultation(args, eph, start.tjd_ut),
            SpecialEvent::Heliacal => call_heliacal(args, eph, start.tjd_ut),
        }
    }
}
