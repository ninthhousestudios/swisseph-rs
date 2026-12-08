// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Ninth House Studios LLC

//! Observer geocentric offset for topocentric calculations.
//!
//! Low-level internals; exposed for golden tests and advanced use.

use crate::config::{EphemerisConfig, TopoPosition};
use crate::constants::*;
use crate::flags::CalcFlags;
use crate::math::{cartesian_to_polar, polar_to_cartesian_with_speed};
use crate::precession::precess;
use crate::types::{AstroModels, FrameTransform, PrecessionDirection};

/// Observer's geocentric offset (position + velocity, AU / AU-day) in the
/// frame the pipeline adds it in: ICRS for DE403+ ephemerides, else J2000.
/// Port of SE3 `swi_get_observer` (docs/c-ref-se3-delta.md D9-D11): the observer
/// sits on the true pole and true equator (apparent sidereal time, true obliquity,
/// also under SEFLG_NONUT), is rotated to the mean equator of date, precessed to
/// J2000 and frame-biased to the ICRS.
///
/// Under `Se2Semantics::topo_observer` it keeps SE 2.10.04's NONUT-forced mean-frame
/// path (docs/c-ref-topocentric.md §3.1–§3.2): mean sidereal time on the mean equator,
/// no frame bias.
pub(crate) fn get_observer(
    jd_tt: f64,
    topo: &TopoPosition,
    flags: CalcFlags,
    config: &EphemerisConfig,
    models: &AstroModels,
) -> [f64; 6] {
    let sem = config.se2_semantics;
    let tjd_ut = jd_tt - crate::deltat::calc_deltat(jd_tt, config);

    let epsm = crate::obliquity::obliquity(jd_tt, flags, models).eps;
    let (eps, nut) = if sem.topo_observer {
        (epsm, 0.0)
    } else {
        let n = crate::nutation::nutation(jd_tt, flags - CalcFlags::NONUT, models);
        (epsm + n.deps, n.dpsi)
    };
    let sidt =
        crate::sidereal_time::sidereal_time0(tjd_ut, eps * RADTODEG, nut * RADTODEG, config) * 15.0;

    let cosfi = (topo.latitude * DEGTORAD).cos();
    let sinfi = (topo.latitude * DEGTORAD).sin();
    let f = sem.earth_oblateness();
    let re = sem.earth_radius();
    let cc = 1.0 / (cosfi * cosfi + (1.0 - f) * (1.0 - f) * sinfi * sinfi).sqrt();
    let ss = (1.0 - f) * (1.0 - f) * cc;
    let cosl = ((topo.longitude + sidt) * DEGTORAD).cos();
    let sinl = ((topo.longitude + sidt) * DEGTORAD).sin();
    let h = topo.altitude;

    let mut xobs = [
        (re * cc + h) * cosfi * cosl,
        (re * cc + h) * cosfi * sinl,
        (re * ss + h) * sinfi,
        0.0,
        0.0,
        0.0,
    ];

    // swi_cartpol (position only) then swi_polcart_sp (position+speed) — not a
    // single _sp round trip, matching C's asymmetric conversion exactly.
    let polar = cartesian_to_polar([xobs[0], xobs[1], xobs[2]]);
    xobs = polar_to_cartesian_with_speed([polar[0], polar[1], polar[2], EARTH_ROT_SPEED, 0.0, 0.0]);

    for v in xobs.iter_mut() {
        *v /= AUNIT;
    }

    if !sem.topo_observer {
        true_to_mean_equator(&mut xobs, eps, nut, epsm);
    }

    let mut pos3 = [xobs[0], xobs[1], xobs[2]];
    precess(
        &mut pos3,
        jd_tt,
        flags,
        models,
        PrecessionDirection::DateToJ2000,
    );
    xobs[0] = pos3[0];
    xobs[1] = pos3[1];
    xobs[2] = pos3[2];
    crate::calc::precess_speed(
        &mut xobs,
        jd_tt,
        flags,
        models,
        PrecessionDirection::DateToJ2000,
        sem,
    );
    // J2000 → ICRS: the pipeline adds the observer to ICRS positions and applies the frame
    // bias afterwards. `models` already carries the `denum >= 403` gate (bias::models_for_denum).
    if !sem.topo_observer && !flags.contains(CalcFlags::ICRS) {
        crate::bias::frame_bias(
            &mut xobs,
            jd_tt,
            flags | CalcFlags::SPEED,
            models,
            FrameTransform::J2000ToGcrs,
        );
    }

    xobs
}

/// True equator of date → mean equator of date for position and speed: `R_x(eps)` to the
/// true ecliptic, `R_z(nut)` to the mean equinox, `R_x(-epsm)` to the mean equator. Written
/// out as C's three explicit rotations (sweph.c 7429-7439) for bit fidelity.
fn true_to_mean_equator(x: &mut [f64; 6], eps: f64, nut: f64, epsm: f64) {
    for i in [0, 3] {
        let (ce, se) = (eps.cos(), eps.sin());
        let y = x[i + 1] * ce + x[i + 2] * se;
        let z = -x[i + 1] * se + x[i + 2] * ce;
        x[i + 1] = y;
        x[i + 2] = z;
        let (cn, sn) = (nut.cos(), nut.sin());
        let y = x[i] * cn + x[i + 1] * sn;
        let z = -x[i] * sn + x[i + 1] * cn;
        x[i] = y;
        x[i + 1] = z;
        let (ce, se) = ((-epsm).cos(), (-epsm).sin());
        let y = x[i + 1] * ce + x[i + 2] * se;
        let z = -x[i + 1] * se + x[i + 2] * ce;
        x[i + 1] = y;
        x[i + 2] = z;
    }
}
