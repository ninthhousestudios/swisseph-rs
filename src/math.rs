// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Ninth House Studios LLC

//! Pure math utilities: angle normalization, coordinate transforms (cartesian ↔
//! polar, ecliptic ↔ equatorial), Chebyshev evaluation, polynomial evaluation,
//! and degree splitting.

use std::f64::consts::PI;

use crate::constants::{DEG180, DEG360, DEGTORAD, J0000, J2000, J4000, RADTODEG, TWOPI};
use crate::flags::SplitDegFlags;
use crate::types::{DegreeParts, SiderealMode};

// ---------------------------------------------------------------------------
// Angle normalization
// ---------------------------------------------------------------------------

/// Normalize an angle to `[0, 360)` degrees.
pub fn normalize_degrees(x: f64) -> f64 {
    let mut y = x % 360.0;
    if y.abs() < 1e-13 {
        y = 0.0;
    }
    if y < 0.0 {
        y += 360.0;
    }
    y
}

/// Normalize an angle to `[0, 2π)` radians.
pub fn normalize_radians(x: f64) -> f64 {
    let mut y = x % TWOPI;
    if y.abs() < 1e-13 {
        y = 0.0;
    }
    if y < 0.0 {
        y += TWOPI;
    }
    y
}

/// Reduce an angle (radians) into `[0, 2π)`, without the near-zero snapping of
/// [`normalize_radians`].
pub fn mod_2pi(x: f64) -> f64 {
    let mut y = x % TWOPI;
    if y < 0.0 {
        y += TWOPI;
    }
    y
}

/// Reduce a centisecond angle into `[0, 1_296_000)` (i.e. `[0, 360)` degrees in centiseconds).
pub fn mods3600(x: f64) -> f64 {
    x - 1_296_000.0 * (x / 1_296_000.0).floor()
}

// ---------------------------------------------------------------------------
// Angle differences
// ---------------------------------------------------------------------------

/// Difference `p1 - p2` normalized to `[0, 360)` degrees (unsigned).
pub fn diff_degrees_norm(p1: f64, p2: f64) -> f64 {
    normalize_degrees(p1 - p2)
}

/// Signed difference `p1 - p2` in degrees, in `[-180, 180)`.
pub fn diff_degrees(p1: f64, p2: f64) -> f64 {
    let dif = normalize_degrees(p1 - p2);
    if dif >= 180.0 { dif - 360.0 } else { dif }
}

/// Signed difference `p1 - p2` in radians, in `[-π, π)`.
pub fn diff_radians(p1: f64, p2: f64) -> f64 {
    let dif = normalize_radians(p1 - p2);
    if dif >= PI { dif - TWOPI } else { dif }
}

// ---------------------------------------------------------------------------
// Midpoints
// ---------------------------------------------------------------------------

/// Midpoint of two angles (degrees), taking the shorter arc between them.
pub fn midpoint_degrees(x1: f64, x0: f64) -> f64 {
    let d = diff_degrees(x1, x0);
    normalize_degrees(x0 + d / 2.0)
}

/// Midpoint of two angles (radians), taking the shorter arc between them.
pub fn midpoint_radians(x1: f64, x0: f64) -> f64 {
    DEGTORAD * midpoint_degrees(x1 * RADTODEG, x0 * RADTODEG)
}

// ---------------------------------------------------------------------------
// Centisecond angle functions
// ---------------------------------------------------------------------------

/// Normalize a centisecond angle to `[0, DEG360)`.
pub fn csnorm(mut p: i32) -> i32 {
    if p < 0 {
        loop {
            p += DEG360;
            if p >= 0 {
                break;
            }
        }
    } else if p >= DEG360 {
        loop {
            p -= DEG360;
            if p < DEG360 {
                break;
            }
        }
    }
    p
}

/// Difference `p1 - p2` normalized to `[0, DEG360)` centiseconds (unsigned).
pub fn difcsn(p1: i32, p2: i32) -> i32 {
    csnorm(p1 - p2)
}

/// Signed difference `p1 - p2` in centiseconds, in `[-DEG180, DEG180)`.
pub fn difcs2n(p1: i32, p2: i32) -> i32 {
    let dif = csnorm(p1 - p2);
    if dif >= DEG180 { dif - DEG360 } else { dif }
}

// ---------------------------------------------------------------------------
// Utility
// ---------------------------------------------------------------------------

/// Round a float to the nearest integer, rounding halves away from zero (C `d2l`).
pub fn d2l(x: f64) -> i32 {
    if x >= 0.0 {
        (x + 0.5) as i32
    } else {
        -((0.5 - x) as i32)
    }
}

// ---------------------------------------------------------------------------
// Chebyshev evaluation (Broucke/Clenshaw, ACM algorithm 446)
// ---------------------------------------------------------------------------

/// Evaluate a Chebyshev series at `x` (Broucke/Clenshaw recurrence, ACM algorithm 446).
pub fn chebyshev_eval(x: f64, coeffs: &[f64]) -> f64 {
    let x2 = x * 2.0;
    let mut br = 0.0;
    let mut brp2 = 0.0;
    let mut brpp = 0.0;
    for &c in coeffs.iter().rev() {
        brp2 = brpp;
        brpp = br;
        br = x2 * brpp - brp2 + c;
    }
    (br - brp2) * 0.5
}

/// Evaluate the derivative of a Chebyshev series at `x` (Broucke/Clenshaw recurrence).
pub fn chebyshev_deriv(x: f64, coeffs: &[f64]) -> f64 {
    let ncf = coeffs.len();
    if ncf <= 1 {
        return 0.0;
    }
    let x2 = x * 2.0;
    let mut bf = 0.0;
    let mut bj = 0.0;
    let mut xjp2 = 0.0;
    let mut xjpl = 0.0;
    let mut bjp2 = 0.0;
    let mut bjpl = 0.0;
    for j in (1..ncf).rev() {
        let dj = (j + j) as f64;
        let xj = coeffs[j] * dj + xjp2;
        bj = x2 * bjpl - bjp2 + xj;
        bf = bjp2;
        bjp2 = bjpl;
        bjpl = bj;
        xjp2 = xjpl;
        xjpl = xj;
    }
    (bj - bf) * 0.5
}

// ---------------------------------------------------------------------------
// Vector algebra (swephlib.c: swi_cross_prod, swi_dot_prod_unit)
// ---------------------------------------------------------------------------

/// Distance `|x|` and radial velocity `x·v/|x|` of a Cartesian position+speed
/// vector, evaluated as C's `dot_prod(x, v) / sqrt(square_sum(x))`.
pub(crate) fn radial_speed(x: &[f64; 6]) -> (f64, f64) {
    let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
    (r, (x[0] * x[3] + x[1] * x[4] + x[2] * x[5]) / r)
}

/// Cross product `a × b`. Port of `swi_cross_prod` (swephlib.c:160-165).
pub fn cross_prod(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Cosine of the angle between `x` and `y`, clamped to `[-1,1]`. Port of
/// `swi_dot_prod_unit` (swephlib.c:453-464).
pub fn dot_prod_unit(x: [f64; 3], y: [f64; 3]) -> f64 {
    let mut dop = x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
    let e1 = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
    let e2 = (y[0] * y[0] + y[1] * y[1] + y[2] * y[2]).sqrt();
    dop /= e1;
    dop /= e2;
    dop.clamp(-1.0, 1.0)
}

/// Angle between `x` and `y` in radians, `0..=pi`, accurate at all angles. Port of
/// `swi_vec_angle` (SE3 swephlib.c:463): `atan2(|x × y|, x · y)`. Replaces
/// `acos(dot_prod_unit(x, y))`, whose result steps by ~1.5e-8 rad near 0 because the cosine
/// steps by 1.1e-16 near 1. Neither input needs to be a unit vector.
pub fn vec_angle(x: [f64; 3], y: [f64; 3]) -> f64 {
    let c = cross_prod(x, y);
    (c[0] * c[0] + c[1] * c[1] + c[2] * c[2])
        .sqrt()
        .atan2(x[0] * y[0] + x[1] * y[1] + x[2] * y[2])
}

// ---------------------------------------------------------------------------
// Coordinate transforms — basic
// ---------------------------------------------------------------------------

/// Rotate a Cartesian vector about the X axis by angle `eps` (radians).
pub fn rotate_x(pos: [f64; 3], eps: f64) -> [f64; 3] {
    let sineps = eps.sin();
    let coseps = eps.cos();
    rotate_x_sincos(pos, sineps, coseps)
}

/// Rotate a Cartesian vector about the X axis, given precomputed `sin`/`cos` of the angle.
pub fn rotate_x_sincos(pos: [f64; 3], sineps: f64, coseps: f64) -> [f64; 3] {
    [
        pos[0],
        pos[1] * coseps + pos[2] * sineps,
        -pos[1] * sineps + pos[2] * coseps,
    ]
}

/// Convert a Cartesian vector to polar `[longitude, latitude, distance]` (radians, radians,
/// same unit as input).
pub fn cartesian_to_polar(x: [f64; 3]) -> [f64; 3] {
    if x[0] == 0.0 && x[1] == 0.0 && x[2] == 0.0 {
        return [0.0; 3];
    }
    let rxy_sq = x[0] * x[0] + x[1] * x[1];
    let dist = (rxy_sq + x[2] * x[2]).sqrt();
    let rxy = rxy_sq.sqrt();
    let mut lon = x[1].atan2(x[0]);
    if lon < 0.0 {
        lon += TWOPI;
    }
    let lat = if rxy == 0.0 {
        if x[2] >= 0.0 { PI / 2.0 } else { -(PI / 2.0) }
    } else {
        (x[2] / rxy).atan()
    };
    [lon, lat, dist]
}

/// Convert polar `[longitude, latitude, distance]` (radians, radians, any unit) to Cartesian.
pub fn polar_to_cartesian(l: [f64; 3]) -> [f64; 3] {
    let cosl1 = l[1].cos();
    [
        l[2] * cosl1 * l[0].cos(),
        l[2] * cosl1 * l[0].sin(),
        l[2] * l[1].sin(),
    ]
}

// ---------------------------------------------------------------------------
// Coordinate transforms — with speed (Jacobian velocity transform)
// ---------------------------------------------------------------------------

/// Convert Cartesian position+velocity `[x, y, z, vx, vy, vz]` to polar position+speed
/// `[lon, lat, dist, dlon/dt, dlat/dt, ddist/dt]` (radians and radians/time).
pub fn cartesian_to_polar_with_speed(x: [f64; 6]) -> [f64; 6] {
    if x[0] == 0.0 && x[1] == 0.0 && x[2] == 0.0 {
        let speed = (x[3] * x[3] + x[4] * x[4] + x[5] * x[5]).sqrt();
        let vel_dir = cartesian_to_polar([x[3], x[4], x[5]]);
        return [vel_dir[0], vel_dir[1], 0.0, 0.0, 0.0, speed];
    }
    if x[3] == 0.0 && x[4] == 0.0 && x[5] == 0.0 {
        let pos = cartesian_to_polar([x[0], x[1], x[2]]);
        return [pos[0], pos[1], pos[2], 0.0, 0.0, 0.0];
    }
    let rxy_sq = x[0] * x[0] + x[1] * x[1];
    let rxyz = (rxy_sq + x[2] * x[2]).sqrt();
    let rxy = rxy_sq.sqrt();
    let mut lon = x[1].atan2(x[0]);
    if lon < 0.0 {
        lon += TWOPI;
    }
    let lat = (x[2] / rxy).atan();
    let coslon = x[0] / rxy;
    let sinlon = x[1] / rxy;
    let coslat = rxy / rxyz;
    let sinlat = x[2] / rxyz;
    let xx3 = x[3] * coslon + x[4] * sinlon;
    let xx4 = -x[3] * sinlon + x[4] * coslon;
    let speed_lon = xx4 / rxy;
    let xx4b = -sinlat * xx3 + coslat * x[5];
    let xx5 = coslat * xx3 + sinlat * x[5];
    let speed_lat = xx4b / rxyz;
    [lon, lat, rxyz, speed_lon, speed_lat, xx5]
}

/// Convert polar position+speed `[lon, lat, dist, dlon/dt, dlat/dt, ddist/dt]` (radians,
/// radians/time) to Cartesian position+velocity `[x, y, z, vx, vy, vz]`.
pub fn polar_to_cartesian_with_speed(l: [f64; 6]) -> [f64; 6] {
    if l[3] == 0.0 && l[4] == 0.0 && l[5] == 0.0 {
        let pos = polar_to_cartesian([l[0], l[1], l[2]]);
        return [pos[0], pos[1], pos[2], 0.0, 0.0, 0.0];
    }
    let coslon = l[0].cos();
    let sinlon = l[0].sin();
    let coslat = l[1].cos();
    let sinlat = l[1].sin();
    let xx0 = l[2] * coslat * coslon;
    let xx1 = l[2] * coslat * sinlon;
    let xx2 = l[2] * sinlat;
    let rxyz = l[2];
    let rxy = (xx0 * xx0 + xx1 * xx1).sqrt();
    let xx5 = l[5];
    let xx4 = l[4] * rxyz;
    let x5 = sinlat * xx5 + coslat * xx4;
    let xx3 = coslat * xx5 - sinlat * xx4;
    let xx4b = l[3] * rxy;
    let x3 = coslon * xx3 - sinlon * xx4b;
    let x4 = sinlon * xx3 + coslon * xx4b;
    [xx0, xx1, xx2, x3, x4, x5]
}

// ---------------------------------------------------------------------------
// Coordinate system conversion (ecliptic ↔ equatorial, degree-level wrappers)
// ---------------------------------------------------------------------------

/// Rotate a polar position `[longitude, latitude, distance]` (degrees, degrees, any unit)
/// about the X axis by obliquity `eps` (degrees) — the ecliptic/equatorial coordinate swap.
pub fn cotrans(xpo: [f64; 3], eps: f64) -> [f64; 3] {
    let e = eps * DEGTORAD;
    let x = [xpo[0] * DEGTORAD, xpo[1] * DEGTORAD, 1.0];
    let cart = polar_to_cartesian(x);
    let rotated = rotate_x(cart, e);
    let result = cartesian_to_polar(rotated);
    [result[0] * RADTODEG, result[1] * RADTODEG, xpo[2]]
}

/// Like [`cotrans`] but also rotates the speed components, given a polar position+speed
/// `[lon, lat, dist, dlon/dt, dlat/dt, ddist/dt]` (degrees, degrees/day) and obliquity `eps`
/// (degrees).
pub fn cotrans_with_speed(xpo: [f64; 6], eps: f64) -> [f64; 6] {
    let e = eps * DEGTORAD;
    let x = [
        xpo[0] * DEGTORAD,
        xpo[1] * DEGTORAD,
        1.0,
        xpo[3] * DEGTORAD,
        xpo[4] * DEGTORAD,
        xpo[5],
    ];
    let cart = polar_to_cartesian_with_speed(x);
    let pos = rotate_x([cart[0], cart[1], cart[2]], e);
    let vel = rotate_x([cart[3], cart[4], cart[5]], e);
    let result = cartesian_to_polar_with_speed([pos[0], pos[1], pos[2], vel[0], vel[1], vel[2]]);
    [
        result[0] * RADTODEG,
        result[1] * RADTODEG,
        xpo[2],
        result[3] * RADTODEG,
        result[4] * RADTODEG,
        xpo[5],
    ]
}

// ---------------------------------------------------------------------------
// Degree splitting
// ---------------------------------------------------------------------------

/// Split a decimal degree value into sign, degrees, minutes, seconds, and a fractional-second
/// remainder, applying the rounding/zodiacal-sign/nakshatra options in `flags`. Port of
/// `swe_split_deg` with C's default (non-Sheoran) sidereal mode; see [`split_degrees_for_mode`].
pub fn split_degrees(ddeg: f64, flags: SplitDegFlags) -> DegreeParts {
    split_degrees_for_mode(ddeg, flags, None)
}

/// [`split_degrees`] with the sidereal mode C's `swe_split_deg` reads from global state.
///
/// Only [`SplitDegFlags::NAKSHATRA`] depends on it: C `split_deg_nakshatra` shifts the input by
/// 3°20' when `(sid_mode & SE_SIDM_TRUE_SHEORAN) == SE_SIDM_TRUE_SHEORAN` (Sheoran "Vedic"
/// ayanamsa: 0 Aries = 3°20' Ashvini). That bit test matches `TrueSheoran` (39) and also
/// `User` (255) — a C quirk reproduced here. `None` is C's never-set default (Fagan/Bradley).
pub fn split_degrees_for_mode(
    mut ddeg: f64,
    flags: SplitDegFlags,
    sidereal_mode: Option<SiderealMode>,
) -> DegreeParts {
    let mut sign = 1i32;
    if ddeg < 0.0 {
        // C checks the sign before NAKSHATRA: negative input takes the plain path.
        sign = -1;
        ddeg = -ddeg;
    } else if flags.contains(SplitDegFlags::NAKSHATRA) {
        let sheoran = matches!(
            sidereal_mode,
            Some(SiderealMode::TrueSheoran | SiderealMode::User)
        );
        return split_degrees_nakshatra(ddeg, flags, sheoran);
    }
    let mut dadd = split_round_add(flags);
    if flags.contains(SplitDegFlags::KEEP_DEG) {
        if (ddeg + dadd) as i32 - ddeg as i32 > 0 {
            dadd = 0.0;
        }
    } else if flags.contains(SplitDegFlags::KEEP_SIGN) && ddeg % 30.0 + dadd >= 30.0 {
        dadd = 0.0;
    }
    ddeg += dadd;
    if flags.contains(SplitDegFlags::ZODIACAL) {
        sign = (ddeg / 30.0) as i32;
        if sign == 12 {
            sign = 0;
        }
        ddeg %= 30.0;
    }
    split_dms(ddeg, flags, sign)
}

/// Port of C `split_deg_nakshatra` (swephlib.c): 27 nakshatras of 13°20'; `sign` carries the
/// nakshatra index (0-26). ZODIACAL is ignored on this path, as in C. Input is non-negative
/// (the caller routes negatives to the plain path), so C's `ddeg < 0` branch is dead.
fn split_degrees_nakshatra(mut ddeg: f64, flags: SplitDegFlags, sheoran: bool) -> DegreeParts {
    const NAKSHATRA_SIZE: f64 = 13.33333333333333;
    // C computes the KEEP_* reference before the Sheoran shift.
    let ddeg_help = ddeg % NAKSHATRA_SIZE;
    if sheoran {
        ddeg = normalize_degrees(ddeg + 3.33333333333333);
    }
    let mut dadd = split_round_add(flags);
    if flags.contains(SplitDegFlags::KEEP_DEG) {
        if (ddeg_help + dadd) as i32 - ddeg_help as i32 > 0 {
            dadd = 0.0;
        }
    } else if flags.contains(SplitDegFlags::KEEP_SIGN) && ddeg_help + dadd >= NAKSHATRA_SIZE {
        dadd = 0.0;
    }
    ddeg += dadd;
    let mut nakshatra = (ddeg / NAKSHATRA_SIZE) as i32;
    if nakshatra == 27 {
        nakshatra = 0; // rounding up from 359.9999
    }
    ddeg %= NAKSHATRA_SIZE;
    split_dms(ddeg, flags, nakshatra)
}

/// Rounding increment selected by the ROUND_* flags (DEG wins over MIN over SEC).
fn split_round_add(flags: SplitDegFlags) -> f64 {
    if flags.contains(SplitDegFlags::ROUND_DEG) {
        0.5
    } else if flags.contains(SplitDegFlags::ROUND_MIN) {
        0.5 / 60.0
    } else if flags.contains(SplitDegFlags::ROUND_SEC) {
        0.5 / 3600.0
    } else {
        0.0
    }
}

/// Shared degree/minute/second extraction tail of C `swe_split_deg` and `split_deg_nakshatra`,
/// including the 2.10.04 zeroing of the fields below the rounding unit.
fn split_dms(mut ddeg: f64, flags: SplitDegFlags, sign: i32) -> DegreeParts {
    let degrees = ddeg as i32;
    ddeg -= degrees as f64;
    let minutes = (ddeg * 60.0) as i32;
    ddeg -= minutes as f64 / 60.0;
    let seconds = (ddeg * 3600.0) as i32;
    let second_fraction = if !flags
        .intersects(SplitDegFlags::ROUND_DEG | SplitDegFlags::ROUND_MIN | SplitDegFlags::ROUND_SEC)
    {
        ddeg * 3600.0 - seconds as f64
    } else {
        0.0
    };
    DegreeParts {
        degrees,
        minutes: if flags.contains(SplitDegFlags::ROUND_DEG) {
            0
        } else {
            minutes
        },
        seconds: if flags.intersects(SplitDegFlags::ROUND_DEG | SplitDegFlags::ROUND_MIN) {
            0
        } else {
            seconds
        },
        second_fraction,
        sign,
    }
}

/// Evaluate a polynomial at `x` via Horner's method, with `coeffs` ordered lowest-degree first.
pub fn poly_eval(coeffs: &[f64], x: f64) -> f64 {
    coeffs.iter().rev().fold(0.0, |acc, &c| acc * x + c)
}

// ---------------------------------------------------------------------------
// Parabola interpolation (swecl.c: find_maximum/find_zero) — shared by the
// rise/set module and (future) eclipse contact-time refinement
// ---------------------------------------------------------------------------

/// Parabola-fit extremum through 3 equally-spaced samples `y00` (x=-1), `y11` (x=0, the
/// *middle* sample), `y2` (x=+1, the *rightmost/most-recent* sample), real spacing `dx`. Port
/// of `find_maximum` (swecl.c:4133-4146; see docs/c-ref-riseset.md §1).
///
/// Returns `(dxret, yret)`: `dxret` is the extremum's time offset **relative to the `y2`
/// sample** (not the middle one) — callers do `t_extremum = t_of_y2_sample + dxret`. `yret` is
/// the extremum value. No domain check: a caller passing collinear samples (`a == 0`) gets a
/// division by zero, matching C (never hit in practice — samples come from real altitude
/// curves with curvature).
pub fn find_maximum(y00: f64, y11: f64, y2: f64, dx: f64) -> (f64, f64) {
    let c = y11;
    let b = (y2 - y00) / 2.0;
    let a = (y2 + y00) / 2.0 - c;
    let x = -b / 2.0 / a;
    let y = (4.0 * a * c - b * b) / 4.0 / a;
    let dxret = (x - 1.0) * dx;
    (dxret, y)
}

/// Parabola-fit root(s) through 3 equally-spaced samples (same layout/convention as
/// [`find_maximum`]). Port of `find_zero` (swecl.c:4148-4162; see docs/c-ref-riseset.md §1).
///
/// Returns `None` if the parabola never crosses zero (negative discriminant); otherwise
/// `Some((dxret1, dxret2))`, both root offsets relative to the `y2` sample (`x1` uses `+sqrt`,
/// `x2` uses `-sqrt` — order is fixed, not sorted).
pub fn find_zero(y00: f64, y11: f64, y2: f64, dx: f64) -> Option<(f64, f64)> {
    let c = y11;
    let b = (y2 - y00) / 2.0;
    let a = (y2 + y00) / 2.0 - c;
    if b * b - 4.0 * a * c < 0.0 {
        return None;
    }
    let x1 = (-b + (b * b - 4.0 * a * c).sqrt()) / 2.0 / a;
    let x2 = (-b - (b * b - 4.0 * a * c).sqrt()) / 2.0 / a;
    Some(((x1 - 1.0) * dx, (x2 - 1.0) * dx))
}

/// Convert ARMC (RA of Midheaven, degrees) to MC ecliptic longitude (degrees).
/// Port of `swi_armc_to_mc` (swehouse.c:872–888).
pub fn armc_to_mc(armc_deg: f64, eps_deg: f64) -> f64 {
    let armc_rad = armc_deg.to_radians();
    let mut mc = armc_rad
        .tan()
        .atan2(eps_deg.to_radians().cos())
        .to_degrees();
    if armc_deg > 90.0 && armc_deg <= 270.0 {
        mc += 180.0;
    }
    normalize_degrees(mc)
}

// ---------------------------------------------------------------------------
// Owen 1990 shared utilities
// ---------------------------------------------------------------------------

/// Owen 1990 Chebyshev-interval reference epochs (Julian Days, TT), 5 forty-Julian-century
/// intervals centered so `jd` always falls within one.
pub const OWEN_T0S: [f64; 5] = [-3392455.5, -470455.5, 2451544.5, 5373544.5, 8295544.5];

/// Select the Owen 1990 Chebyshev interval containing `jd`: returns `(t0, icof)`, the interval's
/// reference epoch and index into [`OWEN_T0S`].
pub fn owen_t0_icof(jd: f64) -> (f64, usize) {
    let mut t0 = OWEN_T0S[0];
    let mut icof = 0;
    for i in 1..5 {
        if jd >= (OWEN_T0S[i - 1] + OWEN_T0S[i]) / 2.0 {
            t0 = OWEN_T0S[i];
            icof = i;
        }
    }
    (t0, icof)
}

/// Owen 1990 Chebyshev basis polynomials `T_0..T_9` evaluated at `jd`'s normalized interval
/// position. Returns `(icof, k)`: the interval index (into the model coefficient tables) and
/// the 10 basis values.
pub fn owen_chebyshev_basis(jd: f64) -> (usize, [f64; 10]) {
    let (t0, icof) = owen_t0_icof(jd);
    let x = (jd - t0) / 36525.0 / 40.0;
    let mut tau = [0.0; 10];
    tau[1] = x;
    for i in 2..=9 {
        tau[i] = x * tau[i - 1];
    }
    let k = [
        1.0,
        tau[1],
        2.0 * tau[2] - 1.0,
        4.0 * tau[3] - 3.0 * tau[1],
        8.0 * tau[4] - 8.0 * tau[2] + 1.0,
        16.0 * tau[5] - 20.0 * tau[3] + 5.0 * tau[1],
        32.0 * tau[6] - 48.0 * tau[4] + 18.0 * tau[2] - 1.0,
        64.0 * tau[7] - 112.0 * tau[5] + 56.0 * tau[3] - 7.0 * tau[1],
        128.0 * tau[8] - 256.0 * tau[6] + 160.0 * tau[4] - 32.0 * tau[2] + 1.0,
        256.0 * tau[9] - 576.0 * tau[7] + 432.0 * tau[5] - 120.0 * tau[3] + 9.0 * tau[1],
    ];
    (icof, k)
}

// ---------------------------------------------------------------------------
// Unit tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normalize_degrees_basics() {
        assert_eq!(normalize_degrees(0.0), 0.0);
        assert_eq!(normalize_degrees(360.0), 0.0);
        assert_eq!(normalize_degrees(-90.0), 270.0);
        assert_eq!(normalize_degrees(720.0), 0.0);
        assert_eq!(normalize_degrees(450.0), 90.0);
    }

    #[test]
    fn near_zero_guard() {
        assert_eq!(normalize_degrees(1e-14), 0.0);
        assert_eq!(normalize_degrees(-1e-14), 0.0);
        assert_eq!(normalize_radians(1e-14), 0.0);
        assert_eq!(normalize_radians(-1e-14), 0.0);
    }

    #[test]
    fn mod_2pi_no_guard() {
        let tiny = 1e-14;
        assert_eq!(mod_2pi(tiny), tiny);
    }

    #[test]
    fn diff_degrees_signed() {
        assert_eq!(diff_degrees(10.0, 350.0), 20.0);
        assert_eq!(diff_degrees(350.0, 10.0), -20.0);
        assert_eq!(diff_degrees(0.0, 0.0), 0.0);
    }

    #[test]
    fn midpoint_degrees_wrap() {
        let mid = midpoint_degrees(350.0, 10.0);
        assert_eq!(mid, 0.0);
    }

    #[test]
    fn csnorm_basics() {
        assert_eq!(csnorm(0), 0);
        assert_eq!(csnorm(DEG360), 0);
        assert_eq!(csnorm(-1), DEG360 - 1);
        assert_eq!(csnorm(DEG360 + 100), 100);
    }

    #[test]
    fn d2l_rounding() {
        assert_eq!(d2l(0.5), 1);
        assert_eq!(d2l(-0.5), -1);
        assert_eq!(d2l(1.5), 2);
        assert_eq!(d2l(-1.5), -2);
        assert_eq!(d2l(0.0), 0);
    }

    #[test]
    fn chebyshev_t0() {
        // T₀(t) = 1: single coeff [2.0] → value should be 1.0
        // Broucke: with coef=[c], br = x2*0 - 0 + c = c, brp2 = 0, result = (c - 0) * 0.5 = c/2
        assert_eq!(chebyshev_eval(0.5, &[2.0]), 1.0);
        assert_eq!(chebyshev_eval(-0.3, &[2.0]), 1.0);
    }

    #[test]
    fn chebyshev_t1() {
        // T₁(t) = t: coeffs [0.0, 1.0]
        // Broucke with these coeffs should give t
        let t = 0.7;
        let result = chebyshev_eval(t, &[0.0, 1.0]);
        assert!(
            (result - t).abs() < 1e-15,
            "T₁({t}) = {result}, expected {t}"
        );
    }

    #[test]
    fn chebyshev_deriv_t2() {
        // T₂(t) = 2t²-1, T₂'(t) = 4t
        // Coeffs for T₂: [-1.0, 0.0, 1.0] (in Chebyshev basis: c₀=-1, c₁=0, c₂=1 → T₂ itself)
        // Wait — actually Broucke uses the convention that sum = Σ cⱼTⱼ with T₀ halved
        // For a pure T₂ polynomial: c₀=0, c₁=0, c₂=1 → function value = T₂(t)
        // Derivative = 4t
        let t = 0.3;
        let result = chebyshev_deriv(t, &[0.0, 0.0, 1.0]);
        let expected = 4.0 * t;
        assert!(
            (result - expected).abs() < 1e-14,
            "T₂'({t}) = {result}, expected {expected}"
        );
    }

    #[test]
    fn cartpol_roundtrip() {
        let original = [1.0, 2.0, 3.0];
        let polar = cartesian_to_polar(original);
        let back = polar_to_cartesian(polar);
        for i in 0..3 {
            assert!(
                (original[i] - back[i]).abs() < 1e-15,
                "component {i}: {} vs {}",
                original[i],
                back[i]
            );
        }
    }

    #[test]
    fn cartpol_zero() {
        assert_eq!(cartesian_to_polar([0.0, 0.0, 0.0]), [0.0; 3]);
    }

    #[test]
    fn cartpol_pole() {
        let result = cartesian_to_polar([0.0, 0.0, 1.0]);
        assert!((result[1] - PI / 2.0).abs() < 1e-15);
        let result_neg = cartesian_to_polar([0.0, 0.0, -1.0]);
        assert!((result_neg[1] + PI / 2.0).abs() < 1e-15);
    }

    #[test]
    fn cartpol_sp_zero_position() {
        let input = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0];
        let result = cartesian_to_polar_with_speed(input);
        assert_eq!(result[2], 0.0);
        assert_eq!(result[3], 0.0);
        assert_eq!(result[4], 0.0);
        assert!((result[5] - 1.0).abs() < 1e-15);
    }

    #[test]
    fn cartpol_sp_zero_speed() {
        let input = [1.0, 1.0, 1.0, 0.0, 0.0, 0.0];
        let result = cartesian_to_polar_with_speed(input);
        assert_eq!(result[3], 0.0);
        assert_eq!(result[4], 0.0);
        assert_eq!(result[5], 0.0);
        assert!(result[2] > 0.0);
    }

    #[test]
    fn polcart_sp_roundtrip() {
        let polar = [1.0, 0.5, 2.0, 0.1, 0.05, 0.3];
        let cart = polar_to_cartesian_with_speed(polar);
        let back = cartesian_to_polar_with_speed(cart);
        for i in 0..6 {
            assert!(
                (polar[i] - back[i]).abs() < 1e-14,
                "component {i}: {} vs {}",
                polar[i],
                back[i]
            );
        }
    }

    #[test]
    fn rotate_x_identity() {
        let pos = [1.0, 2.0, 3.0];
        let rotated = rotate_x(pos, 0.0);
        for i in 0..3 {
            assert!(
                (pos[i] - rotated[i]).abs() < 1e-15,
                "component {i}: {} vs {}",
                pos[i],
                rotated[i]
            );
        }
    }

    #[test]
    fn find_maximum_symmetric_parabola() {
        // y = 4 - 3x^2 sampled at x = -1, 0, 1 -> y00=1, y11=4, y2=1. Vertex at x=0, y=4.
        let (dxret, yret) = find_maximum(1.0, 4.0, 1.0, 2.0);
        assert!((yret - 4.0).abs() < 1e-12);
        // Vertex (x=0) is one middle-sample-spacing (dx=2) before the y2 sample (x=1).
        assert!((dxret - -2.0).abs() < 1e-12);
    }

    #[test]
    fn find_zero_known_roots() {
        // y = x^2 - 1 sampled at x = -1, 0, 1 -> y00=0, y11=-1, y2=0. Roots at x=-1, x=1.
        let (dxret1, dxret2) = find_zero(0.0, -1.0, 0.0, 1.0).expect("real roots");
        // Root at x=1 (the y2 sample itself) -> offset 0.
        assert!((dxret1 - 0.0).abs() < 1e-12);
        // Root at x=-1 -> two dx-units before the y2 sample.
        assert!((dxret2 - -2.0).abs() < 1e-12);
    }

    #[test]
    fn find_zero_no_real_root() {
        // y = x^2 + 1 sampled at x = -1, 0, 1 -> never crosses zero.
        assert!(find_zero(2.0, 1.0, 2.0, 1.0).is_none());
    }

    #[test]
    fn split_degrees_basic() {
        let result = split_degrees(123.456789, SplitDegFlags::empty());
        assert_eq!(result.degrees, 123);
        assert_eq!(result.minutes, 27);
        assert_eq!(result.sign, 1);
    }

    #[test]
    fn split_degrees_negative() {
        let result = split_degrees(-45.5, SplitDegFlags::empty());
        assert_eq!(result.sign, -1);
        assert_eq!(result.degrees, 45);
        assert_eq!(result.minutes, 30);
    }

    #[test]
    fn split_degrees_zodiacal() {
        let result = split_degrees(95.0, SplitDegFlags::ZODIACAL);
        assert_eq!(result.sign, 3);
        assert_eq!(result.degrees, 5);
    }

    #[test]
    fn split_degrees_round_sec() {
        let result = split_degrees(10.999999, SplitDegFlags::ROUND_SEC);
        assert_eq!(result.second_fraction, 0.0);
    }
}

// ---------------------------------------------------------------------------
// VondrakOwen span selection (shared by precession and obliquity)
// ---------------------------------------------------------------------------

/// 200 years in days: width of each Owen↔Vondrák transition band.
const VONDRAK_OWEN_BAND: f64 = 2.0 * 36525.0;

/// Which model(s) [`PrecessionModel::VondrakOwen`](crate::types::PrecessionModel::VondrakOwen)
/// uses at a given epoch.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum VondrakOwenSpan {
    /// Before year −200 or after 4200.
    Owen,
    /// Years 0 to 4000.
    Vondrak,
    /// Inside a 200-year transition band.
    Blend(VondrakOwenBlend),
}

/// Linear weight inside a transition band: `w` runs 0→1 with time across the band and is the
/// weight of the model at the band's later edge (Vondrák before J2000, Owen after), as in C.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct VondrakOwenBlend {
    w: f64,
    before_j2000: bool,
}

impl VondrakOwenBlend {
    /// Mix an Owen and a Vondrák value with C's operand order (bitwise fidelity).
    pub(crate) fn mix(self, owen: f64, vondrak: f64) -> f64 {
        let w = self.w;
        if self.before_j2000 {
            (1.0 - w) * owen + w * vondrak
        } else {
            (1.0 - w) * vondrak + w * owen
        }
    }
}

/// Port of the span test shared by C SE3 `swi_epsiln` and `swi_precess` for
/// `SEMOD_PREC_VONDRAK_OWEN`, with `blend_weight` (swephlib.c SE3 888–894).
pub(crate) fn vondrak_owen_span(jd: f64) -> VondrakOwenSpan {
    if jd <= J0000 - VONDRAK_OWEN_BAND || jd > J4000 + VONDRAK_OWEN_BAND {
        return VondrakOwenSpan::Owen;
    }
    if jd > J0000 && jd <= J4000 {
        return VondrakOwenSpan::Vondrak;
    }
    let (j1, j2) = if jd <= J0000 {
        (J0000 - VONDRAK_OWEN_BAND, J0000)
    } else {
        (J4000, J4000 + VONDRAK_OWEN_BAND)
    };
    let w = if jd <= j1 {
        0.0
    } else if jd >= j2 {
        1.0
    } else {
        (jd - j1) / (j2 - j1)
    };
    VondrakOwenSpan::Blend(VondrakOwenBlend {
        w,
        before_j2000: jd < J2000,
    })
}
