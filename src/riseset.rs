// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Ninth House Studios LLC

//! Rise / set / meridian transit. Port of `swe_rise_trans_true_hor` and `calc_mer_trans`
//! (`swecl.c`). See `docs/c-ref-riseset.md`. The fast-path optimization (`rise_set_fast`) and
//! the top-level `swe_rise_trans` dispatcher are a separate module (RSE 4).
//!
//! [`Ephemeris::rise_trans_true_hor`](crate::context::Ephemeris::rise_trans_true_hor) is the
//! public entry point (in `context.rs`, matching how [`crate::azalt`]'s geometry cores are
//! wrapped by `Ephemeris::azalt`/`azalt_rev`); the functions here take `&Ephemeris` explicitly
//! since the algorithm interleaves many `calc`/`azalt`/`azalt_rev` calls.

use crate::azalt::{AzAltDir, HorDir, RefracDir};
use crate::config::{EphemerisConfig, TopoPosition};
use crate::constants::{
    AUNIT, DEGTORAD, LAPSE_RATE, RADTODEG, RISE_SET_GEOALT_MAX, RISE_SET_GEOALT_MIN,
};
use crate::context::Ephemeris;
use crate::error::Error;
use crate::flags::{CalcFlags, RiseSetFlags};
use crate::types::Body;
use std::cell::Cell;

/// Result of a rise/set/transit search: a single Julian Day, UT. Port of C's `tret[0]`
/// (`swe_rise_trans_true_hor` only ever fills a single time slot for this family of events).
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct RiseSetResult {
    /// Julian Day (UT) of the rise, set, or transit event.
    pub time: f64,
}

/// 15-point culmination pre-pass sampling window: `jmax = 14` (15 points), spaced `twohrs`
/// apart, spanning `[tjd_ut - 2h, tjd_ut + 26h]`. See docs/c-ref-riseset.md §5.2.
const JMAX: usize = 14;
const TWOHRS: f64 = 1.0 / 12.0;
/// Size of C's `tculm[4]` in `rise_trans_true_hor` (swecl.c:4605): extrema past the 4th are
/// dropped, as C 3.02 does (swisseph-rs/281).
const MAX_CULMINATIONS: usize = 4;

/// `iflag` selector bits kept from the caller's `epheflag` in the rise/set branch
/// (docs/c-ref-riseset.md §5.1, swecl.c:4425): the ephemeris-source bits are vestigial in this
/// stateless port (the backend is `Ephemeris`'s own configured `ephemeris_source`, same as every
/// other `calc`/`calc_ut` call), but the mask is replicated for structural fidelity.
const IFLAG_KEEP_MASK: CalcFlags = CalcFlags::JPLEPH
    .union(CalcFlags::SWIEPH)
    .union(CalcFlags::MOSEPH)
    .union(CalcFlags::NONUT)
    .union(CalcFlags::TRUEPOS);

/// `iflag` selector bits kept from the caller's `epheflag` in `calc_mer_trans` (swecl.c:4701:
/// `iflag &= SEFLG_EPHMASK`) -- deliberately narrower than [`IFLAG_KEEP_MASK`]: C drops
/// `NONUT`/`TRUEPOS` here, unlike the rise/set branch.
const MER_TRANS_IFLAG_KEEP_MASK: CalcFlags = CalcFlags::JPLEPH
    .union(CalcFlags::SWIEPH)
    .union(CalcFlags::MOSEPH);

/// Full rise/set/transit algorithm. Port of `swe_rise_trans_true_hor` (swecl.c:4387-4686).
#[allow(clippy::too_many_arguments)]
pub(crate) fn rise_trans_true_hor(
    eph: &Ephemeris,
    tjd_ut: f64,
    body: Body,
    starname: Option<&str>,
    epheflag: CalcFlags,
    mut rsmi: RiseSetFlags,
    geopos: [f64; 3],
    atpress: f64,
    attemp: f64,
    mut horhgt: f64,
) -> Result<RiseSetResult, Error> {
    if !(RISE_SET_GEOALT_MIN..=RISE_SET_GEOALT_MAX).contains(&geopos[2]) {
        return Err(Error::CError(format!(
            "observer altitude {} outside valid range [{RISE_SET_GEOALT_MIN}, {RISE_SET_GEOALT_MAX}]",
            geopos[2]
        )));
    }

    // Unlike `azalt`/`refrac_extended`, `calc_dip` does not auto-estimate atpress from height
    // when atpress == 0 -- C passes the caller's raw atpress straight through (swecl.c:4415-4416,
    // calc_dip itself at swecl.c:3158-3168). Do not route this through `resolve_atpress`.
    if horhgt == -100.0 {
        horhgt = 0.0001 + crate::azalt::calc_dip(geopos[2], atpress, attemp, LAPSE_RATE);
    }

    // Pluto asteroid-number alias (swecl.c:4402-4404): ipl == SE_AST_OFFSET + 134340.
    let body = match body {
        Body::Asteroid(id) if id.mpc_number() == 134340 => Body::Pluto,
        b => b,
    };

    let mut iflag = epheflag & IFLAG_KEEP_MASK;
    let geoctr_no_ecl_lat = rsmi.contains(RiseSetFlags::GEOCTR_NO_ECL_LAT);
    let tohor_flag = if geoctr_no_ecl_lat {
        AzAltDir::EclToHor
    } else {
        iflag |= CalcFlags::EQUATORIAL | CalcFlags::TOPOCTR;
        AzAltDir::EquToHor
    };

    // TOPOCTR needs a topographic position -- thread `geopos` through a local config override
    // rather than requiring it to match `eph`'s own configured topographic position (mirrors
    // C's per-call `swe_set_topo`, but stateless; see Ephemeris::calc_with_config's doc comment).
    let topo_config = {
        let mut c = eph.effective_config(iflag, eph.config()).into_owned();
        c.topographic = Some(TopoPosition {
            longitude: geopos[0],
            latitude: geopos[1],
            altitude: geopos[2],
        });
        c
    };

    if rsmi.intersects(RiseSetFlags::MTRANSIT | RiseSetFlags::ITRANSIT) {
        return calc_mer_trans(
            eph,
            tjd_ut,
            body,
            starname,
            epheflag,
            rsmi,
            geopos,
            &topo_config,
        );
    }

    if !rsmi.intersects(RiseSetFlags::RISE | RiseSetFlags::SET) {
        rsmi |= RiseSetFlags::RISE;
    }

    let is_fixstar = starname.is_some_and(|s| !s.is_empty());

    if !is_fixstar
        && body == Body::Sun
        && let Some(depression) = twilight_depression(rsmi)
    {
        rsmi |= RiseSetFlags::NO_REFRACTION | RiseSetFlags::DISC_CENTER;
        horhgt = -depression;
    }

    // Fixed-star position computed ONCE and reused for the whole search (swecl.c:4660-4663,
    // §5.2 step 3) -- proper motion is negligible over the ~28h sampling window. A `Cell`
    // because C's `xc` is not constant: `rise_app_height` overwrites it with the
    // `swe_azalt_rev` round trip of each refracted mesh sample (swecl.c:4581), and the next
    // sample reads the overwritten value. The drift is a few ULPs, but near a pole the flat
    // altitude curve turns it into ~1e-9 day (swisseph-rs/283). Local to the call, so the
    // port stays stateless.
    let star_pos: Option<Cell<[f64; 3]>> = match starname.filter(|s| !s.is_empty()) {
        Some(name) => {
            let x = fixstar_at_observer(eph, name, tjd_ut, iflag, &topo_config)?;
            Some(Cell::new([x[0], x[1], x[2]]))
        }
        None => None,
    };

    let dd_m = disc_diameter_m(eph, body, is_fixstar, rsmi);

    // Position at `t` (UT): reused fixed-star position, or a fresh topocentric `calc_ut`.
    let resolve_xc = |t: f64| -> Result<[f64; 3], Error> {
        let mut xc = match &star_pos {
            Some(p) => p.get(),
            None => {
                let r = eph.calc_ut_with_config(t, body, iflag, &topo_config)?;
                [r.data[0], r.data[1], r.data[2]]
            }
        };
        if geoctr_no_ecl_lat {
            xc[1] = 0.0;
        }
        Ok(xc)
    };

    // Signed disc-limb offset (degrees) at a resolved position.
    let rdi_of = |xc: [f64; 3]| -> f64 {
        let radius = disc_radius_deg(rsmi, body, dd_m, xc[2]);
        if rsmi.contains(RiseSetFlags::DISC_BOTTOM) {
            -radius
        } else {
            radius
        }
    };

    // Mesh sample at `t`: (h, detect_alt) -- port of §5.2 steps 4-10 / §5.3 / §5.4's per-point
    // recompute.
    let sample = |t: f64| -> Result<(f64, f64), Error> {
        let xc = resolve_xc(t)?;
        let rdi = rdi_of(xc);
        let (h, detect, xc2) = mesh_h_and_detect(
            eph,
            t,
            [xc[0], xc[1]],
            rdi,
            rsmi,
            tohor_flag,
            geopos,
            atpress,
            attemp,
            horhgt,
        );
        // C's round trip writes equatorial coordinates into `xc` even with
        // GEOCTR_NO_ECL_LAT, whose `xc` is ecliptic, and then reads them as ecliptic. That
        // is a frame error, not rounding, and moves C's star rise times by up to ~0.2 day, so
        // it is deliberately not ported. `tests/golden/riseset.rs::geoctr_no_ecl_lat_star`
        // checks this path against a brute-force altitude root, not against C
        // (docs/swisseph-c-potential-bugs.md #16, swisseph-rs/286).
        if !geoctr_no_ecl_lat && let (Some(p), Some(xc2)) = (&star_pos, xc2) {
            p.set([xc2[0], xc2[1], xc[2]]);
        }
        Ok((h, detect))
    };

    // Culmination-refinement sample at `t`: always true-limb-altitude minus `horhgt`,
    // regardless of the `NO_REFRACTION` bit (§5.2 step 11, second bullet).
    let refine_sample = |t: f64| -> Result<f64, Error> {
        let xc = resolve_xc(t)?;
        let rdi = rdi_of(xc);
        let [_, true_alt] = azimuth_true_limb_alt(
            eph,
            t,
            [xc[0], xc[1]],
            rdi,
            tohor_flag,
            geopos,
            atpress,
            attemp,
        );
        Ok(true_alt - horhgt)
    };

    // --- §5.2: 15-point culmination pre-pass ------------------------------------------------
    let mut tc: Vec<f64> = Vec::with_capacity(JMAX + 5);
    let mut hv: Vec<f64> = Vec::with_capacity(JMAX + 5);
    let mut detect: Vec<f64> = Vec::with_capacity(JMAX + 1);
    let mut tculm: Vec<f64> = Vec::with_capacity(MAX_CULMINATIONS);

    // `t` is ACCUMULATED (`t += twohrs`, swecl.c:4464), not `tjd_ut - twohrs + ii * twohrs`:
    // the two differ by ULPs of the JD, which move the bisection brackets and so every
    // rise/set result by multiples of ~0.04 ms (swisseph-rs/193).
    let mut t = tjd_ut - TWOHRS;
    for ii in 0..=JMAX {
        if ii > 0 {
            t += TWOHRS;
        }
        let (h, detect_alt) = sample(t)?;
        tc.push(t);
        hv.push(h);
        detect.push(detect_alt);

        if ii > 1 {
            let dc = [detect[ii - 2], detect[ii - 1], detect[ii]];
            let is_max = dc[1] > dc[0] && dc[1] > dc[2];
            let is_min = dc[1] < dc[0] && dc[1] < dc[2];
            if is_max || is_min {
                let mut dt = TWOHRS;
                let mut tcu = t - dt;
                let (dtint, _) = crate::math::find_maximum(dc[0], dc[1], dc[2], dt);
                tcu += dtint + dt;
                dt /= 3.0;
                while dt > 0.0001 {
                    // Accumulated like C's `tt = tcu - dt; ...; tt += dt` (swecl.c:4534).
                    let tt0 = tcu - dt;
                    let tt1 = tt0 + dt;
                    let tt2 = tt1 + dt;
                    let a0 = refine_sample(tt0)?;
                    let a1 = refine_sample(tt1)?;
                    let a2 = refine_sample(tt2)?;
                    let (dtint, _) = crate::math::find_maximum(a0, a1, a2, dt);
                    tcu += dtint + dt;
                    dt /= 3.0;
                }
                // C 3.02 keeps at most 4 (`if (nculm < 3) { nculm++; tculm[nculm] = tcu; }`,
                // swecl.c:4725, nculm starts at -1). Near a pole a star's altitude can have 5-7
                // extrema; the later ones are refined (errors still propagate) but dropped.
                // Up to 3.01 C wrote past tculm[4] (swisseph-rs/281).
                if tculm.len() < MAX_CULMINATIONS {
                    tculm.push(tcu);
                }
            }
        }
    }

    // --- §5.3: insert culminations into the mesh --------------------------------------------
    // C (swecl.c:4735-4755) inserts before the first `tc[j]`, j >= 1, with `tculm[i] < tc[j]`,
    // and skips a culmination that is not below any of them. On a pole the altitude is flat,
    // `find_maximum` divides by zero and `tcu` is NaN or inf: C never inserts those, so they must
    // not reach the mesh, where a NaN height passes the sign test below as a crossing
    // (swisseph-rs/281).
    for &tcu in &tculm {
        if let Some(slot) = (1..tc.len()).find(|&j| tcu < tc[j]) {
            let (h, _) = sample(tcu)?;
            tc.insert(slot, tcu);
            hv.insert(slot, h);
        }
    }

    // --- §5.4: zero-crossing search, sign change + 20-iteration bisection -------------------
    for ii in 1..tc.len() {
        if hv[ii - 1] * hv[ii] >= 0.0 {
            continue;
        }
        let rising = hv[ii - 1] < hv[ii];
        if rising && !rsmi.contains(RiseSetFlags::RISE) {
            continue;
        }
        if !rising && !rsmi.contains(RiseSetFlags::SET) {
            continue;
        }

        let mut t2 = [tc[ii - 1], tc[ii]];
        let mut dc = [hv[ii - 1], hv[ii]];
        let mut t = t2[0];
        for _ in 0..20 {
            t = (t2[0] + t2[1]) / 2.0;
            let (aha, _) = sample(t)?;
            if aha * dc[0] <= 0.0 {
                dc[1] = aha;
                t2[1] = t;
            } else {
                dc[0] = aha;
                t2[0] = t;
            }
        }

        if t > tjd_ut {
            return Ok(RiseSetResult { time: t });
        }
    }

    Err(Error::CircumpolarBody)
}

/// Fast rise/set algorithm: semi-diurnal-arc estimate + Newton iteration. Port of
/// `rise_set_fast` (swecl.c:4203-4325, docs/c-ref-riseset.md §3). Only valid for
/// `|geopos[1]| <= 56` (`<= 63` for the Sun; SE 2.10.04: 60/65), never for fixed stars or twilight -- eligibility is
/// the caller's ([`crate::context::Ephemeris::rise_trans`]) responsibility. Unlike the full
/// algorithm, this never signals circumpolar/`Error::CircumpolarBody`: the semi-diurnal-arc
/// clamps (`sda`) just produce a (possibly meaningless) estimate that the Newton loop "refines"
/// anyway (§3.2).
#[allow(clippy::too_many_arguments)]
pub(crate) fn rise_set_fast(
    eph: &Ephemeris,
    tjd_ut0: f64,
    body: Body,
    epheflag: CalcFlags,
    rsmi: RiseSetFlags,
    geopos: [f64; 3],
    atpress: f64,
    attemp: f64,
) -> Result<RiseSetResult, Error> {
    let nloop = if body == Body::Moon { 4 } else { 2 };
    let facrise = if rsmi.contains(RiseSetFlags::SET) {
        -1.0
    } else {
        1.0
    };
    let geoctr_no_ecl_lat = rsmi.contains(RiseSetFlags::GEOCTR_NO_ECL_LAT);

    let topo_config = {
        let mut c = eph.effective_config(epheflag, eph.config()).into_owned();
        c.topographic = Some(TopoPosition {
            longitude: geopos[0],
            latitude: geopos[1],
            altitude: geopos[2],
        });
        c
    };

    // §3.1 setup: `iflagtopo` for the semi-diurnal-arc step always carries EQUATORIAL (needs
    // RA/dec), TOPOCTR unless GEOCTR_NO_ECL_LAT.
    let iflag_base = epheflag & IFLAG_KEEP_MASK;
    let mut iflagtopo_sda = iflag_base | CalcFlags::EQUATORIAL;
    if !geoctr_no_ecl_lat {
        iflagtopo_sda |= CalcFlags::TOPOCTR;
    }

    // §3.3 step 3: horizontal-conversion working flags -- geocentric ecliptic if
    // GEOCTR_NO_ECL_LAT, else topocentric equatorial.
    let (tohor_flag, iflagtopo_newton) = if geoctr_no_ecl_lat {
        (AzAltDir::EclToHor, iflag_base)
    } else {
        (
            AzAltDir::EquToHor,
            iflag_base | CalcFlags::EQUATORIAL | CalcFlags::TOPOCTR,
        )
    };

    // §3.3 step 1: resolve atpress once, reused for every iteration.
    let atpress = crate::azalt::resolve_atpress(atpress, geopos[2]);

    // §3.3 step 2: refraction at the horizon, computed once, reused every iteration.
    let mut dret = [0.0; 4];
    crate::azalt::refrac_extended(
        0.000001,
        0.0,
        atpress,
        attemp,
        LAPSE_RATE,
        RefracDir::AppToTrue,
        &mut dret,
    );
    let refr = dret[1] - dret[0];

    let mut tjd_ut = tjd_ut0;
    let mut is_second_run = false;
    let tr = loop {
        // §3.2: semi-diurnal-arc estimate.
        let r = eph.calc_ut_with_config(tjd_ut, body, iflagtopo_sda, &topo_config)?;
        let decl = r.data[1];
        let mut sda = -(geopos[1] * DEGTORAD).tan() * (decl * DEGTORAD).tan();
        sda = if sda >= 1.0 {
            10.0
        } else if sda <= -1.0 {
            180.0
        } else {
            sda.acos() * RADTODEG
        };
        let armc = eph.azalt_armc_eps(tjd_ut, geopos[0]).0;
        let md = crate::math::normalize_degrees(r.data[0] - armc);
        let mdrise = crate::math::normalize_degrees(sda * facrise);
        let mut dmd = crate::math::normalize_degrees(md - mdrise);
        if dmd > 358.0 {
            dmd -= 360.0;
        }
        let mut tr = tjd_ut + dmd / 360.0;

        // §3.3: Newton iteration.
        for _ in 0..nloop {
            let r = eph.calc_ut_with_config(tr, body, iflagtopo_newton, &topo_config)?;
            let mut xx = [r.data[0], r.data[1], r.data[2]];
            if geoctr_no_ecl_lat {
                xx[1] = 0.0;
            }
            let rdi = get_sun_rad_plus_refr(eph, body, xx[2], rsmi, refr);
            let xaz = eph.azalt(
                tr,
                tohor_flag,
                geopos,
                atpress,
                attemp,
                LAPSE_RATE,
                [xx[0], xx[1]],
            );
            let xaz2 = eph.azalt(
                tr + 0.001,
                tohor_flag,
                geopos,
                atpress,
                attemp,
                LAPSE_RATE,
                [xx[0], xx[1]],
            );
            let dd = xaz2[1] - xaz[1];
            let dalt = xaz[1] + rdi;
            let dt = (dalt / dd / 1000.0).clamp(-0.1, 0.1);
            tr -= dt;
        }

        // §3.2 step 5: retry-next-day guard, at most one retry.
        if tr < tjd_ut0 && !is_second_run {
            tjd_ut += 0.5;
            is_second_run = true;
            continue;
        }
        break tr;
    };

    Ok(RiseSetResult { time: tr })
}

/// Target horizon-altitude offset (degrees): disc angular radius (signed by limb) plus
/// refraction. Port of `get_sun_rad_plus_refr` (swecl.c:4176-4194, §3.4). `dist_au` is the
/// body's distance (AU); `refr` is the once-computed horizon refraction (§3.3 step 2).
fn get_sun_rad_plus_refr(
    eph: &Ephemeris,
    body: Body,
    dist_au: f64,
    rsmi: RiseSetFlags,
    refr: f64,
) -> f64 {
    let mut rdi = 0.0;
    if !rsmi.contains(RiseSetFlags::DISC_CENTER) {
        let dd_m = disc_diameter_m(eph, body, false, rsmi);
        rdi = disc_radius_deg(rsmi, body, dd_m, dist_au);
    }
    if rsmi.contains(RiseSetFlags::DISC_BOTTOM) {
        rdi = -rdi;
    }
    if !rsmi.contains(RiseSetFlags::NO_REFRACTION) {
        rdi += refr;
    }
    rdi
}

/// Disc angular radius (degrees) at a given distance. `dd_m` is the resolved disc diameter
/// (meters; `0` for fixed stars / `DISC_CENTER`). Port of §5.2 steps 5-6.
fn disc_radius_deg(rsmi: RiseSetFlags, body: Body, dd_m: f64, dist_au: f64) -> f64 {
    if dd_m == 0.0 {
        return 0.0;
    }
    let curdist = if rsmi.contains(RiseSetFlags::FIXED_DISC_SIZE) {
        match body {
            Body::Sun => 1.0,
            Body::Moon => 0.00257,
            _ => dist_au,
        }
    } else {
        dist_au
    };
    (dd_m / 2.0 / AUNIT / curdist).asin() * RADTODEG
}

/// Disc diameter (meters), resolved once per search. `0` for fixed stars or `DISC_CENTER`;
/// `PLANETARY_DIAMETERS[raw_id]` for `raw_id` in range; numbered asteroids use the SE1
/// orbital-element diameter; else `0`. Port of §5.2 step 5.
fn disc_diameter_m(eph: &Ephemeris, body: Body, is_fixstar: bool, rsmi: RiseSetFlags) -> f64 {
    if is_fixstar || rsmi.contains(RiseSetFlags::DISC_CENTER) {
        return 0.0;
    }
    let raw = body.to_raw_id();
    if (0..crate::constants::PLANETARY_DIAMETERS.len() as i32).contains(&raw) {
        crate::constants::PLANETARY_DIAMETERS[raw as usize]
    } else if let Some(meta) = eph.asteroid_meta(body) {
        meta.diameter_km * 1000.0
    } else {
        0.0
    }
}

/// Civil/nautical/astronomical twilight depression (degrees). Priority: each bit-check is
/// unconditional (not `else if`), so if multiple are set simultaneously astronomical
/// (checked last) wins. Port of `rdi_twilight` (swecl.c:4164-4174).
fn twilight_depression(rsmi: RiseSetFlags) -> Option<f64> {
    let mut depression = None;
    if rsmi.contains(RiseSetFlags::CIVIL_TWILIGHT) {
        depression = Some(6.0);
    }
    if rsmi.contains(RiseSetFlags::NAUTIC_TWILIGHT) {
        depression = Some(12.0);
    }
    if rsmi.contains(RiseSetFlags::ASTRO_TWILIGHT) {
        depression = Some(18.0);
    }
    depression
}

/// `[azimuth, true-altitude-with-limb-adjustment]` at `t`, before horhgt/refraction handling.
/// Shared first step of every altitude sample (docs/c-ref-riseset.md §5.2 steps 7-8).
#[allow(clippy::too_many_arguments)]
fn azimuth_true_limb_alt(
    eph: &Ephemeris,
    t: f64,
    xc: [f64; 2],
    rdi_signed: f64,
    tohor_flag: AzAltDir,
    geopos: [f64; 3],
    atpress: f64,
    attemp: f64,
) -> [f64; 2] {
    let xh = eph.azalt(t, tohor_flag, geopos, atpress, attemp, LAPSE_RATE, xc);
    [xh[0], xh[1] + rdi_signed]
}

/// Mesh altitude sample: returns `(h, detect_alt, xc_rev)`. `h` is the horhgt/refraction-adjusted
/// value compared against zero for rise/set; `detect_alt` is the value used for culmination
/// detection (the un-refracted limb altitude, except when `NO_REFRACTION` is set, in which case
/// it equals `h` -- both are the same mutated `xh[ii][1]` in C). The third value is the
/// `swe_azalt_rev` position C writes back into `xc` (None with `NO_REFRACTION`, where C returns
/// before the round trip). Port of §5.2 steps 7-10.
#[allow(clippy::too_many_arguments)]
fn mesh_h_and_detect(
    eph: &Ephemeris,
    t: f64,
    xc: [f64; 2],
    rdi_signed: f64,
    rsmi: RiseSetFlags,
    tohor_flag: AzAltDir,
    geopos: [f64; 3],
    atpress: f64,
    attemp: f64,
    horhgt: f64,
) -> (f64, f64, Option<[f64; 2]>) {
    let [az, true_alt] =
        azimuth_true_limb_alt(eph, t, xc, rdi_signed, tohor_flag, geopos, atpress, attemp);
    if rsmi.contains(RiseSetFlags::NO_REFRACTION) {
        let v = true_alt - horhgt;
        (v, v, None)
    } else {
        let xc2 = eph.azalt_rev(t, HorDir::HorToEqu, geopos, [az, true_alt]);
        let xh2 = eph.azalt(
            t,
            AzAltDir::EquToHor,
            geopos,
            atpress,
            attemp,
            LAPSE_RATE,
            xc2,
        );
        (xh2[2] - horhgt, true_alt, Some(xc2))
    }
}

/// C `swe_fixstar(starname, tjd_et, iflag, ..)` as the rise/transit search calls it: at the
/// ET of `tjd_ut`, and with TOPOCTR for the observer of `topo_config` (C's `swe_set_topo`),
/// whose diurnal aberration moves a star by up to ~0.3" (~0.02 s of transit time).
fn fixstar_at_observer(
    eph: &Ephemeris,
    name: &str,
    tjd_ut: f64,
    iflag: CalcFlags,
    topo_config: &EphemerisConfig,
) -> Result<[f64; 6], Error> {
    let tjd_et = tjd_ut + crate::deltat::calc_deltat(tjd_ut, topo_config);
    Ok(eph
        .fixstar2_with_config(name, tjd_et, iflag, topo_config)?
        .1
        .data)
}

/// Meridian/anti-meridian transit. Port of `calc_mer_trans` (swecl.c:4688-4748).
#[allow(clippy::too_many_arguments)]
fn calc_mer_trans(
    eph: &Ephemeris,
    tjd_ut: f64,
    body: Body,
    starname: Option<&str>,
    epheflag: CalcFlags,
    rsmi: RiseSetFlags,
    geopos: [f64; 3],
    topo_config: &EphemerisConfig,
) -> Result<RiseSetResult, Error> {
    let se2 = topo_config.se2_semantics.rise_trans;
    let mut iflag =
        (epheflag & MER_TRANS_IFLAG_KEEP_MASK) | CalcFlags::EQUATORIAL | CalcFlags::TOPOCTR;
    // SE3 (D43): with speed, for the body's motion in right ascension in the step below.
    if !se2 {
        iflag |= CalcFlags::SPEED;
    }
    let star = starname.filter(|s| !s.is_empty());

    let (armc0, _) = eph.azalt_armc_eps(tjd_ut, geopos[0]);

    // [ra, dec, ra speed]
    let position = |t: f64| -> Result<[f64; 3], Error> {
        let x = if let Some(name) = star {
            fixstar_at_observer(eph, name, t, iflag, topo_config)?
        } else {
            eph.calc_ut_with_config(t, body, iflag, topo_config)?.data
        };
        Ok([x[0], x[1], x[3]])
    };

    let mut x = position(tjd_ut)?;
    let mut t = tjd_ut;
    let mut arxc = if rsmi.contains(RiseSetFlags::ITRANSIT) {
        crate::math::normalize_degrees(armc0 + 180.0)
    } else {
        armc0
    };

    for i in 0..4 {
        let mut mdd = crate::math::normalize_degrees(x[0] - arxc);
        if i > 0 && mdd > 180.0 {
            mdd -= 360.0;
        }
        // The meridian moves 360.985647°/day relative to the equinox, the body x[2]°/day in
        // right ascension (SE 2.10.04: `mdd / 361`, neglecting the body's motion).
        if se2 {
            t += mdd / 361.0;
        } else {
            t += mdd / (360.985647 - x[2]);
        }

        let (armc, _) = eph.azalt_armc_eps(t, geopos[0]);
        arxc = if rsmi.contains(RiseSetFlags::ITRANSIT) {
            crate::math::normalize_degrees(armc + 180.0)
        } else {
            armc
        };

        // SE3 (D43): a fixed star too, its apparent RA changes (aberration, nutation).
        if !(se2 && star.is_some()) {
            x = position(t)?;
        }
    }

    Ok(RiseSetResult { time: t })
}
