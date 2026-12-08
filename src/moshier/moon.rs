// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Ninth House Studios LLC

//! Moshier lunar series evaluator (`moshmoon2`), mean elements, mean node, and
//! mean apogee.
//!
//! Low-level internals; exposed for golden tests and advanced use.

use std::f64::consts::PI;

use crate::constants::{
    AUNIT, CORR_MNODE_JD_T0GREG, CORR_MNODE_JD_T0JUL, CORR_MNODE_JD_T1JUL, CORR_MNODE_JD_T2JUL,
    DEGTORAD, J2000, JPL_DE431_END, JPL_DE431_START, MOON_MEAN_DIST, MOON_MEAN_ECC, MOON_MEAN_INCL,
    MOSHNDEPH_END, MOSHNDEPH_START, RADTODEG, STR,
};
use crate::error::Error;
use crate::math::{
    cartesian_to_polar, mod_2pi, mods3600, normalize_degrees, polar_to_cartesian, rotate_x,
};

use super::moon_tables::*;

/// Mean lunar theory arguments (arcseconds) at a given time, before the `STR`
/// arcsecond-to-radian conversion.
pub struct MeanElements {
    /// Mean anomaly of the Sun.
    pub m: f64,
    /// Mean longitude of the lunar ascending node (F argument).
    pub nf: f64,
    /// Mean anomaly of the Moon.
    pub mp: f64,
    /// Mean elongation of the Moon from the Sun.
    pub d: f64,
    /// Mean longitude of the Moon.
    pub swelp: f64,
}

struct PlanetaryElements {
    ve: f64,
    ea: f64,
    ma: f64,
    ju: f64,
    sa: f64,
}

struct MoonState {
    t: f64,
    ve: f64,
    ea: f64,
    ma: f64,
    ju: f64,
    sa: f64,
    l: f64,
    l1: f64,
    l2: f64,
    l3: f64,
    l4: f64,
    b: f64,
    f_arg: f64,
    moonpol: [f64; 3],
    ss: [[f64; 8]; 5],
    cc: [[f64; 8]; 5],
}

/// Computes the mean lunar theory arguments at Julian centuries `t` since J2000.
pub fn mean_elements(t: f64) -> MeanElements {
    mean_elements_t2(t, t * t)
}

/// [`mean_elements`] with an explicitly-supplied `t2` for the higher-degree
/// secular terms. Exists because C's `mean_elements()` reads a *global* `T2`
/// that `swi_mean_lunar_elements` does NOT refresh after `T -= 1/36525` — its
/// one-day-earlier evaluation multiplies the secular terms by the ORIGINAL
/// `T2`, not `(T−1day)²`. [`mean_lunar_elements`] relies on this to reproduce
/// C's node/perigee speeds bit-for-bit; every other caller passes `t2 = t*t`.
fn mean_elements_t2(t: f64, t2: f64) -> MeanElements {
    let frac_t = t % 1.0;

    let m = mods3600(129600000.0 * frac_t - 3418.961646 * t + 1287104.76154)
        + ((((((((1.62e-20 * t - 1.0390e-17) * t - 3.83508e-15) * t + 4.237343e-13) * t
            + 8.8555011e-11)
            * t
            - 4.77258489e-8)
            * t
            - 1.1297037031e-5)
            * t
            + 1.4732069041e-4)
            * t
            - 0.552891801772)
            * t2;

    let nf =
        mods3600(1739232000.0 * frac_t + 295263.0983 * t - 2.079419901760e-01 * t + 335779.55755)
            + ((Z[2] * t + Z[1]) * t + Z[0]) * t2;

    let mp =
        mods3600(1717200000.0 * frac_t + 715923.4728 * t - 2.035946368532e-01 * t + 485868.28096)
            + ((Z[5] * t + Z[4]) * t + Z[3]) * t2;

    let d =
        mods3600(1601856000.0 * frac_t + 1105601.4603 * t + 3.962893294503e-01 * t + 1072260.73512)
            + ((Z[8] * t + Z[7]) * t + Z[6]) * t2;

    let swelp =
        mods3600(1731456000.0 * frac_t + 1108372.83264 * t - 6.784914260953e-01 * t + 785939.95571)
            + ((Z[11] * t + Z[10]) * t + Z[9]) * t2;

    MeanElements {
        m,
        nf,
        mp,
        d,
        swelp,
    }
}

fn mean_elements_pl(t: f64, t2: f64) -> PlanetaryElements {
    let ve = mods3600(210664136.4335482 * t + 655127.283046)
        + ((((((((-9.36e-023 * t - 1.95e-20) * t + 6.097e-18) * t + 4.43201e-15) * t
            + 2.509418e-13)
            * t
            - 3.0622898e-10)
            * t
            - 2.26602516e-9)
            * t
            - 1.4244812531e-5)
            * t
            + 0.005871373088)
            * t2;

    let ea = mods3600(129597742.26669231 * t + 361679.214649)
        + ((((((((-1.16e-22 * t + 2.976e-19) * t + 2.8460e-17) * t - 1.08402e-14) * t
            - 1.226182e-12)
            * t
            + 1.7228268e-10)
            * t
            + 1.515912254e-7)
            * t
            + 8.863982531e-6)
            * t
            - 2.0199859001e-2)
            * t2;

    let ma = mods3600(68905077.59284 * t + 1279559.78866) + (-1.043e-5 * t + 9.38012e-3) * t2;

    let ju =
        mods3600(10925660.428608 * t + 123665.342120) + (1.543273e-5 * t - 3.06037836351e-1) * t2;

    let sa = mods3600(4399609.65932 * t + 180278.89694)
        + ((4.475946e-8 * t - 6.874806e-5) * t + 7.56161437443e-1) * t2;

    PlanetaryElements { ve, ea, ma, ju, sa }
}

fn sscc(k: usize, arg: f64, n: usize, ss: &mut [[f64; 8]; 5], cc: &mut [[f64; 8]; 5]) {
    let su = arg.sin();
    let cu = arg.cos();
    ss[k][0] = su;
    cc[k][0] = cu;
    let mut sv = 2.0 * su * cu;
    let mut cv = cu * cu - su * su;
    ss[k][1] = sv;
    cc[k][1] = cv;
    for i in 2..n {
        let s = su * cv + cu * sv;
        cv = cu * cv - su * sv;
        sv = s;
        ss[k][i] = sv;
        cc[k][i] = cv;
    }
}

fn chewm(
    table: &[i16],
    nlines: usize,
    nangles: usize,
    typflg: u8,
    ans: &mut [f64; 3],
    ss: &[[f64; 8]; 5],
    cc: &[[f64; 8]; 5],
) {
    let mut p = 0;
    for _ in 0..nlines {
        let mut sv = 0.0f64;
        let mut cv = 0.0f64;
        let mut k1 = false;
        for m in 0..nangles {
            let j = table[p] as i32;
            p += 1;
            if j != 0 {
                let k = (j.unsigned_abs() - 1) as usize;
                let su = if j < 0 { -ss[m][k] } else { ss[m][k] };
                let cu = cc[m][k];
                if !k1 {
                    sv = su;
                    cv = cu;
                    k1 = true;
                } else {
                    let ff = su * cv + cu * sv;
                    cv = cu * cv - su * sv;
                    sv = ff;
                }
            }
        }
        match typflg {
            1 => {
                let j = table[p] as f64;
                p += 1;
                let k = table[p] as f64;
                p += 1;
                ans[0] += (10000.0 * j + k) * sv;
                let j = table[p] as f64;
                p += 1;
                let k = table[p] as f64;
                p += 1;
                if k != 0.0 {
                    ans[2] += (10000.0 * j + k) * cv;
                }
            }
            2 => {
                let j = table[p] as f64;
                p += 1;
                let k = table[p] as f64;
                p += 1;
                ans[0] += j * sv;
                ans[2] += k * cv;
            }
            3 => {
                let j = table[p] as f64;
                p += 1;
                let k = table[p] as f64;
                p += 1;
                ans[1] += (10000.0 * j + k) * sv;
            }
            4 => {
                let j = table[p] as f64;
                p += 1;
                ans[1] += j * sv;
            }
            _ => unreachable!(),
        }
    }
}

fn moon1(s: &mut MoonState, me: &MeanElements) {
    for i in 0..5 {
        for j in 0..8 {
            s.ss[i][j] = 0.0;
            s.cc[i][j] = 0.0;
        }
    }

    sscc(0, STR * me.d, 6, &mut s.ss, &mut s.cc);
    sscc(1, STR * me.m, 4, &mut s.ss, &mut s.cc);
    sscc(2, STR * me.mp, 4, &mut s.ss, &mut s.cc);
    sscc(3, STR * me.nf, 4, &mut s.ss, &mut s.cc);

    s.moonpol[0] = 0.0;
    s.moonpol[1] = 0.0;
    s.moonpol[2] = 0.0;

    // Phase A: T² series
    chewm(&LRT2, NLRT2, 4, 2, &mut s.moonpol, &s.ss, &s.cc);
    chewm(&BT2, NBT2, 4, 4, &mut s.moonpol, &s.ss, &s.cc);

    // Planetary perturbation terms — Phase A
    let f = 18.0 * s.ve - 16.0 * s.ea;
    s.f_arg = f;

    // Term 1: 18V - 16E - l
    let g = STR * (f - me.mp);
    let cg = g.cos();
    let sg = g.sin();
    s.l = 6.367278 * cg + 12.747036 * sg;
    s.l1 = 23123.70 * cg - 10570.02 * sg;
    s.l2 = Z[12] * cg + Z[13] * sg;
    s.moonpol[2] += 5.01 * cg + 2.72 * sg;

    // Term 2: 10V - 3E - l
    let g = STR * (10.0 * s.ve - 3.0 * s.ea - me.mp);
    let cg = g.cos();
    let sg = g.sin();
    s.l += -0.253102 * cg + 0.503359 * sg;
    s.l1 += 1258.46 * cg + 707.29 * sg;
    s.l2 += Z[14] * cg + Z[15] * sg;

    // Term 3: 8V - 13E
    let g = STR * (8.0 * s.ve - 13.0 * s.ea);
    let cg = g.cos();
    let sg = g.sin();
    s.l += -0.187231 * cg - 0.127481 * sg;
    s.l1 += -319.87 * cg - 18.34 * sg;
    s.l2 += Z[16] * cg + Z[17] * sg;

    let a = 4.0 * s.ea - 8.0 * s.ma + 3.0 * s.ju;

    // Term 4: 4E - 8M + 3J
    let g = STR * a;
    let cg = g.cos();
    let sg = g.sin();
    s.l += -0.866287 * cg + 0.248192 * sg;
    s.l1 += 41.87 * cg + 1053.97 * sg;
    s.l2 += Z[18] * cg + Z[19] * sg;

    // Term 5: 4E - 8M + 3J - l
    let g = STR * (a - me.mp);
    let cg = g.cos();
    let sg = g.sin();
    s.l += -0.165009 * cg + 0.044176 * sg;
    s.l1 += 4.67 * cg + 201.55 * sg;

    // Term 6: 18V - 16E
    let g = STR * f;
    let cg = g.cos();
    let sg = g.sin();
    s.l += 0.330401 * cg + 0.661362 * sg;
    s.l1 += 1202.67 * cg - 555.59 * sg;
    s.l2 += Z[20] * cg + Z[21] * sg;

    // Term 7: 18V - 16E - 2l
    let g = STR * (f - 2.0 * me.mp);
    let cg = g.cos();
    let sg = g.sin();
    s.l += 0.352185 * cg + 0.705041 * sg;
    s.l1 += 1283.59 * cg - 586.43 * sg;

    // Term 8: 2J - 5S
    let g = STR * (2.0 * s.ju - 5.0 * s.sa);
    let cg = g.cos();
    let sg = g.sin();
    s.l += -0.034700 * cg + 0.160041 * sg;
    s.l2 += Z[22] * cg + Z[23] * sg;

    // Term 9: L - F
    let g = STR * (me.swelp - me.nf);
    let cg = g.cos();
    let sg = g.sin();
    s.l += 0.000116 * cg + 7.063040 * sg;
    s.l1 += 298.8 * sg;

    // T³ terms
    let sg = (STR * me.m).sin();
    s.l3 = Z[24] * sg;
    s.l4 = 0.0;

    // Radius corrections (T³ relative to T² base)
    let g = STR * (2.0 * me.d - me.m);
    s.moonpol[2] += -0.2655 * g.cos() * s.t;

    let g = STR * (me.m - me.mp);
    s.moonpol[2] += -0.1568 * g.cos() * s.t;

    let g = STR * (me.m + me.mp);
    s.moonpol[2] += 0.1309 * g.cos() * s.t;

    let g = STR * (2.0 * (me.d + me.m) - me.mp);
    s.moonpol[2] += 0.5568 * g.cos() * s.t;

    s.l2 += s.moonpol[0];

    let g = STR * (2.0 * me.d - me.m - me.mp);
    s.moonpol[2] += -0.1910 * g.cos() * s.t;

    s.moonpol[1] *= s.t;
    s.moonpol[2] *= s.t;

    // Phase B: T¹ series
    s.moonpol[0] = 0.0;

    chewm(&BT, NBT, 4, 4, &mut s.moonpol, &s.ss, &s.cc);
    chewm(&LRT, NLRT, 4, 1, &mut s.moonpol, &s.ss, &s.cc);

    // Latitude perturbations — Phase B
    let g = STR * (f - me.mp - me.nf - 2355767.6);
    s.moonpol[1] += -1127.0 * g.sin();

    let g = STR * (f - me.mp + me.nf - 235353.6);
    s.moonpol[1] += -1123.0 * g.sin();

    let g = STR * (s.ea + me.d + 51987.6);
    s.moonpol[1] += 1303.0 * g.sin();

    let g = STR * me.swelp;
    s.moonpol[1] += 342.0 * g.sin();

    // Longitude+speed perturbations — Phase B
    // Term 10: 2V - 3E
    let g = STR * (2.0 * s.ve - 3.0 * s.ea);
    let cg = g.cos();
    let sg = g.sin();
    s.l += -0.343550 * cg - 0.000276 * sg;
    s.l1 += 105.90 * cg + 336.53 * sg;

    // Term 11: 18V - 16E - 2D
    let g = STR * (f - 2.0 * me.d);
    let cg = g.cos();
    let sg = g.sin();
    s.l += 0.074668 * cg + 0.149501 * sg;
    s.l1 += 271.77 * cg - 124.20 * sg;

    // Term 12: 18V - 16E - 2D - l
    let g = STR * (f - 2.0 * me.d - me.mp);
    let cg = g.cos();
    let sg = g.sin();
    s.l += 0.073444 * cg + 0.147094 * sg;
    s.l1 += 265.24 * cg - 121.16 * sg;

    // Term 13: 18V - 16E + 2D - l
    let g = STR * (f + 2.0 * me.d - me.mp);
    let cg = g.cos();
    let sg = g.sin();
    s.l += 0.072844 * cg + 0.145829 * sg;
    s.l1 += 265.18 * cg - 121.29 * sg;

    // Term 14: 18V - 16E + 2(D - l)
    let g = STR * (f + 2.0 * (me.d - me.mp));
    let cg = g.cos();
    let sg = g.sin();
    s.l += 0.070201 * cg + 0.140542 * sg;
    s.l1 += 255.36 * cg - 116.79 * sg;

    // Term 15: E + D - F
    let g = STR * (s.ea + me.d - me.nf);
    let cg = g.cos();
    let sg = g.sin();
    s.l += 0.288209 * cg - 0.025901 * sg;
    s.l1 += -63.51 * cg - 240.14 * sg;

    // Term 16: 2E - 3J + 2D - l
    let g = STR * (2.0 * s.ea - 3.0 * s.ju + 2.0 * me.d - me.mp);
    let cg = g.cos();
    let sg = g.sin();
    s.l += 0.077865 * cg + 0.438460 * sg;
    s.l1 += 210.57 * cg + 124.84 * sg;

    // Term 17: E - 2Ma
    let g = STR * (s.ea - 2.0 * s.ma);
    let cg = g.cos();
    let sg = g.sin();
    s.l += -0.216579 * cg + 0.241702 * sg;
    s.l1 += 197.67 * cg + 125.23 * sg;

    // Term 18: 4E - 8Ma + 3J + l
    let g = STR * (a + me.mp);
    let cg = g.cos();
    let sg = g.sin();
    s.l += -0.165009 * cg + 0.044176 * sg;
    s.l1 += 4.67 * cg + 201.55 * sg;

    // Term 19: 4E - 8Ma + 3J + 2D - l
    let g = STR * (a + 2.0 * me.d - me.mp);
    let cg = g.cos();
    let sg = g.sin();
    s.l += -0.133533 * cg + 0.041116 * sg;
    s.l1 += 6.95 * cg + 187.07 * sg;

    // Term 20: 4E - 8Ma + 3J - 2D + l
    let g = STR * (a - 2.0 * me.d + me.mp);
    let cg = g.cos();
    let sg = g.sin();
    s.l += -0.133430 * cg + 0.041079 * sg;
    // 6.28 is a verbatim perturbation amplitude (arcsec), not an approximation of TAU.
    #[allow(clippy::approx_constant)]
    {
        s.l1 += 6.28 * cg + 169.08 * sg;
    }

    // Term 21: 3V - 4E
    let g = STR * (3.0 * s.ve - 4.0 * s.ea);
    let cg = g.cos();
    let sg = g.sin();
    s.l += -0.175074 * cg + 0.003035 * sg;
    s.l1 += 49.17 * cg + 150.57 * sg;

    // Term 22: 2(E + D - l) - 3J + 213534"
    let g = STR * (2.0 * (s.ea + me.d - me.mp) - 3.0 * s.ju + 213534.0);
    s.l1 += 158.4 * g.sin();

    s.l1 += s.moonpol[0];

    let aa = 0.1 * s.t;
    s.moonpol[1] *= aa;
    s.moonpol[2] *= aa;
}

fn moon2(s: &mut MoonState, me: &MeanElements) {
    let f = s.f_arg;

    let g = STR * (2.0 * (s.ea - s.ju + me.d) - me.mp + 648431.172);
    s.l += 1.14307 * g.sin();

    let g = STR * (s.ve - s.ea + 648035.568);
    s.l += 0.82155 * g.sin();

    let g = STR * (3.0 * (s.ve - s.ea) + 2.0 * me.d - me.mp + 647933.184);
    s.l += 0.64371 * g.sin();

    let g = STR * (s.ea - s.ju + 4424.04);
    s.l += 0.63880 * g.sin();

    let g = STR * (me.swelp + me.mp - me.nf + 4.68);
    s.l += 0.49331 * g.sin();

    let g = STR * (me.swelp - me.mp - me.nf + 4.68);
    s.l += 0.4914 * g.sin();

    let g = STR * (me.swelp + me.nf + 2.52);
    s.l += 0.36061 * g.sin();

    let g = STR * (2.0 * s.ve - 2.0 * s.ea + 736.2);
    s.l += 0.30154 * g.sin();

    let g = STR * (2.0 * s.ea - 3.0 * s.ju + 2.0 * me.d - 2.0 * me.mp + 36138.2);
    s.l += 0.28282 * g.sin();

    let g = STR * (2.0 * s.ea - 2.0 * s.ju + 2.0 * me.d - 2.0 * me.mp + 311.0);
    s.l += 0.24516 * g.sin();

    let g = STR * (s.ea - s.ju - 2.0 * me.d + me.mp + 6275.88);
    s.l += 0.21117 * g.sin();

    let g = STR * (2.0 * (s.ea - s.ma) - 846.36);
    s.l += 0.19444 * g.sin();

    let g = STR * (2.0 * (s.ea - s.ju) + 1569.96);
    s.l -= 0.18457 * g.sin();

    let g = STR * (2.0 * (s.ea - s.ju) - me.mp - 55.8);
    s.l += 0.18256 * g.sin();

    let g = STR * (s.ea - s.ju - 2.0 * me.d + 6490.08);
    s.l += 0.16499 * g.sin();

    let g = STR * (s.ea - 2.0 * s.ju - 212378.4);
    s.l += 0.16427 * g.sin();

    let g = STR * (2.0 * (s.ve - s.ea - me.d) + me.mp + 1122.48);
    s.l += 0.16088 * g.sin();

    let g = STR * (s.ve - s.ea - me.mp + 32.04);
    s.l -= 0.15350 * g.sin();

    let g = STR * (s.ea - s.ju - me.mp + 4488.88);
    s.l += 0.14346 * g.sin();

    let g = STR * (2.0 * (s.ve - s.ea + me.d) - me.mp - 8.64);
    s.l += 0.13594 * g.sin();

    let g = STR * (2.0 * (s.ve - s.ea - me.d) + 1319.76);
    s.l += 0.13432 * g.sin();

    let g = STR * (s.ve - s.ea - 2.0 * me.d + me.mp - 56.16);
    s.l -= 0.13122 * g.sin();

    let g = STR * (s.ve - s.ea + me.mp + 54.36);
    s.l -= 0.12722 * g.sin();

    let g = STR * (3.0 * (s.ve - s.ea) - me.mp + 433.8);
    s.l += 0.12539 * g.sin();

    let g = STR * (s.ea - s.ju + me.mp + 4002.12);
    s.l += 0.10994 * g.sin();

    let g = STR * (20.0 * s.ve - 21.0 * s.ea - 2.0 * me.d + me.mp - 317511.72);
    s.l += 0.10652 * g.sin();

    let g = STR * (26.0 * s.ve - 29.0 * s.ea - me.mp + 270002.52);
    s.l += 0.10490 * g.sin();

    let g = STR * (3.0 * s.ve - 4.0 * s.ea + me.d - me.mp - 322765.56);
    s.l += 0.10386 * g.sin();

    // Latitude terms
    let g = STR * (me.swelp + 648002.556);
    s.b = 8.04508 * g.sin();

    let g = STR * (s.ea + me.d + 996048.252);
    s.b += 1.51021 * g.sin();

    let g = STR * (f - me.mp + me.nf + 95554.332);
    s.b += 0.63037 * g.sin();

    let g = STR * (f - me.mp - me.nf + 95553.792);
    s.b += 0.63014 * g.sin();

    let g = STR * (me.swelp - me.mp + 2.9);
    s.b += 0.45587 * g.sin();

    let g = STR * (me.swelp + me.mp + 2.5);
    s.b += -0.41573 * g.sin();

    let g = STR * (me.swelp - 2.0 * me.nf + 3.2);
    s.b += 0.32623 * g.sin();

    let g = STR * (me.swelp - 2.0 * me.d + 2.5);
    s.b += 0.29855 * g.sin();
}

fn moon3(s: &mut MoonState, me: &MeanElements) {
    s.moonpol[0] = 0.0;
    chewm(&LR, NLR, 4, 1, &mut s.moonpol, &s.ss, &s.cc);
    chewm(&MB, NMB, 4, 3, &mut s.moonpol, &s.ss, &s.cc);

    s.l += (((s.l4 * s.t + s.l3) * s.t + s.l2) * s.t + s.l1) * s.t * 1.0e-5;

    s.moonpol[0] = me.swelp + s.l + 1.0e-4 * s.moonpol[0];
    s.moonpol[1] = 1.0e-4 * s.moonpol[1] + s.b;
    s.moonpol[2] = 1.0e-4 * s.moonpol[2] + 385000.52899;
}

fn moon4(s: &mut MoonState) {
    s.moonpol[2] /= AUNIT / 1000.0;
    s.moonpol[0] = STR * mods3600(s.moonpol[0]);
    s.moonpol[1] *= STR;
}

/// Runs the Moshier lunar series (`moon1..moon4`) on explicit mean arguments
/// and returns `moonpol` (lon, lat in radians; distance in AU). `t` is Julian
/// centuries since J2000 (C's global `T`, read by `moon1`/`moon3`).
fn moon_polar(t: f64, me: &MeanElements, pl: &PlanetaryElements) -> [f64; 3] {
    let mut s = MoonState {
        t,
        ve: pl.ve,
        ea: pl.ea,
        ma: pl.ma,
        ju: pl.ju,
        sa: pl.sa,
        l: 0.0,
        l1: 0.0,
        l2: 0.0,
        l3: 0.0,
        l4: 0.0,
        b: 0.0,
        f_arg: 0.0,
        moonpol: [0.0; 3],
        ss: [[0.0; 8]; 5],
        cc: [[0.0; 8]; 5],
    };
    moon1(&mut s, me);
    moon2(&mut s, me);
    moon3(&mut s, me);
    moon4(&mut s);
    s.moonpol
}

/// Computes the Moon's geocentric ecliptic-of-date polar position (longitude,
/// latitude in radians; distance in AU) at `jd` via the Moshier lunar series.
pub fn moshmoon2(jd: f64) -> [f64; 3] {
    let t = (jd - J2000) / 36525.0;
    let t2 = t * t;
    moon_polar(t, &mean_elements(t), &mean_elements_pl(t, t2))
}

/// Interpolated lunar apogee (`apogee = true`) or perigee at `jd`: the Moshier
/// Moon's ecliptic-of-date polar position (lon, lat in radians; distance in AU)
/// at the mean anomaly where its distance is extremal, found by iterated
/// parabolic interpolation over `MP`. Port of C `swi_intp_apsides`
/// (swemmoon.c:1854-1913).
///
/// C quirks kept: only `NF, D, SWELP, MP` are re-wrapped with `mods3600`; the
/// planetary arguments are offset by the step but never shifted by `dMP`; and
/// the result is the centre sample of the LAST pass, taken before that pass's
/// own parabola correction (which is computed and discarded).
pub fn intp_apsides_polar(jd: f64, apogee: bool) -> [f64; 3] {
    let z_mp = 27.55454988;
    let f_nf = 27.212220817 / z_mp;
    let f_d = 29.530588835 / z_mp;
    let f_lp = 27.321582 / z_mp;
    let f_m = 365.2596359 / z_mp;
    let f_ve = 224.7008001 / z_mp;
    let f_ea = 365.2563629 / z_mp;
    let f_ma = 686.9798519 / z_mp;
    let f_ju = 4332.589348 / z_mp;
    let f_sa = 10759.22722 / z_mp;
    let t = (jd - J2000) / 36525.0;
    let t2 = t * t;
    let me = mean_elements(t);
    let pl = mean_elements_pl(t, t2);
    let s_nf = mods3600(me.nf);
    let s_d = mods3600(me.d);
    let s_lp = mods3600(me.swelp);
    let s_mp = mods3600(me.mp);
    let (mut mp, niter) = if apogee { (648000.0, 4) } else { (0.0, 5) };
    let mut dd = 18000.0;
    let mut pol = [0.0; 3];
    for _ in 0..=niter {
        let d_mp = s_mp - mp;
        let m_lp = s_lp - d_mp;
        let m_nf = s_nf - d_mp;
        let m_d = s_d - d_mp;
        let mut m_mp = s_mp - d_mp;
        let mut rsv = [0.0; 3];
        for (ii, r) in rsv.iter_mut().enumerate() {
            // C: `(ii-1)*dd` is int*double, then `/f*` left to right.
            let off = (ii as f64 - 1.0) * dd;
            let sample_me = MeanElements {
                m: me.m + off / f_m,
                nf: m_nf + off / f_nf,
                mp: m_mp + off,
                d: m_d + off / f_d,
                swelp: m_lp + off / f_lp,
            };
            let sample_pl = PlanetaryElements {
                ve: pl.ve + off / f_ve,
                ea: pl.ea + off / f_ea,
                ma: pl.ma + off / f_ma,
                ju: pl.ju + off / f_ju,
                sa: pl.sa + off / f_sa,
            };
            let moonpol = moon_polar(t, &sample_me, &sample_pl);
            if ii == 1 {
                pol = moonpol;
            }
            *r = moonpol[2];
        }
        let mut c_mp =
            (1.5 * rsv[0] - 2.0 * rsv[1] + 0.5 * rsv[2]) / (rsv[0] + rsv[2] - 2.0 * rsv[1]);
        c_mp *= dd;
        c_mp -= dd;
        m_mp += c_mp;
        mp = m_mp;
        dd /= 10.0;
    }
    pol
}

/// Correction table C applies to the Moshier mean node and mean apogee, which are fitted to
/// a JPL ephemeris (`corr_mean_node`/`corr_mean_apog`, swisseph-rs/233, D24).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeanElementCorr {
    /// SE 2.10.04: one DE431-derived table on a Gregorian-century grid, zero 0-3000 CE,
    /// whatever the ephemeris.
    Se2,
    /// SE3 with an ephemeris before DE430: no correction.
    Uncorrected,
    /// SE3 with a DE430-439 ephemeris.
    De431,
    /// SE3 with a DE440+ ephemeris.
    De441,
}

impl MeanElementCorr {
    /// SE3's table for an ephemeris of DE number `denum` (C `swi_get_denum(SEI_MOON, iflag)`).
    pub fn for_denum(denum: i32) -> Self {
        match denum {
            ..430 => Self::Uncorrected,
            430..440 => Self::De431,
            _ => Self::De441,
        }
    }
}

/// Mean node (`node = true`) or mean apogee correction at `jd`, degrees.
fn corr_mean(jd: f64, corr: MeanElementCorr, node: bool) -> f64 {
    if !(JPL_DE431_START..=JPL_DE431_END).contains(&jd) {
        return 0.0;
    }
    let table: &[f64] = match (corr, node) {
        (MeanElementCorr::Se2, true) => &MEAN_NODE_CORR,
        (MeanElementCorr::Se2, false) => &MEAN_APSIS_CORR,
        (MeanElementCorr::Uncorrected, _) => return 0.0,
        (MeanElementCorr::De431, true) => &MEAN_NODE_CORR_DE431,
        (MeanElementCorr::De431, false) => &MEAN_APSIS_CORR_DE431,
        (MeanElementCorr::De441, true) => &MEAN_NODE_CORR_DE441,
        (MeanElementCorr::De441, false) => &MEAN_APSIS_CORR_DE441,
    };
    if corr == MeanElementCorr::Se2 {
        let dj = jd - CORR_MNODE_JD_T0GREG;
        let dayscty = 36524.25;
        let i = (dj / dayscty).floor() as usize;
        let dfrac = (dj - i as f64 * dayscty) / dayscty;
        return table[i] + dfrac * (table[i + 1] - table[i]);
    }
    // SE3 (swemmoon.c:1081-1111, 1153-1185): Julian-century grid, uncorrected inside
    // (1000, 3000) Julian, and the band-edge samples forced to 0 so the correction ramps
    // linearly to zero across the century next to the band.
    if jd > CORR_MNODE_JD_T1JUL && jd < CORR_MNODE_JD_T2JUL {
        return 0.0;
    }
    let dayscty = 36525.0;
    let dj = jd - CORR_MNODE_JD_T0JUL;
    let i = (dj / dayscty).floor() as usize;
    let dfrac = (dj - i as f64 * dayscty) / dayscty;
    let mut dcor0 = table[i];
    let mut dcor1 = table[i + 1];
    if CORR_MNODE_JD_T0JUL + (i + 1) as f64 * dayscty == CORR_MNODE_JD_T1JUL {
        dcor1 = 0.0;
    }
    if CORR_MNODE_JD_T0JUL + i as f64 * dayscty == CORR_MNODE_JD_T2JUL {
        dcor0 = 0.0;
    }
    dcor0 + dfrac * (dcor1 - dcor0)
}

fn corr_mean_node(jd: f64, corr: MeanElementCorr) -> f64 {
    corr_mean(jd, corr, true)
}

fn corr_mean_apog(jd: f64, corr: MeanElementCorr) -> f64 {
    corr_mean(jd, corr, false)
}

/// Computes the mean lunar ascending node's ecliptic-of-date polar position at
/// `jd` (`SE_MEAN_NODE`), applying the mean-node correction table `corr`.
pub fn mean_node(jd: f64, corr: MeanElementCorr) -> Result<[f64; 3], Error> {
    if !(MOSHNDEPH_START..=MOSHNDEPH_END).contains(&jd) {
        return Err(Error::BeyondEphemerisLimits {
            jd_tt: jd,
            start: MOSHNDEPH_START,
            end: MOSHNDEPH_END,
        });
    }
    let t = (jd - J2000) / 36525.0;
    let me = mean_elements(t);
    let dcor = corr_mean_node(jd, corr) * 3600.0;
    let lon = mod_2pi((me.swelp - me.nf - dcor) * STR);
    Ok([lon, 0.0, MOON_MEAN_DIST / AUNIT])
}

/// Computes the mean lunar apogee (perigee-opposite point)'s ecliptic-of-date
/// polar position at `jd` (`SE_MEAN_APOG`), applying the mean-apsis and mean-node
/// correction tables `corr`.
pub fn mean_apogee(jd: f64, corr: MeanElementCorr) -> Result<[f64; 3], Error> {
    if !(MOSHNDEPH_START..=MOSHNDEPH_END).contains(&jd) {
        return Err(Error::BeyondEphemerisLimits {
            jd_tt: jd,
            start: MOSHNDEPH_START,
            end: MOSHNDEPH_END,
        });
    }
    let t = (jd - J2000) / 36525.0;
    let me = mean_elements(t);

    let mut pol = [
        mod_2pi((me.swelp - me.mp) * STR + PI),
        0.0,
        MOON_MEAN_DIST * (1.0 + MOON_MEAN_ECC) / AUNIT,
    ];

    let dcor = corr_mean_apog(jd, corr) * DEGTORAD;
    pol[0] = mod_2pi(pol[0] - dcor);

    let node = mod_2pi((me.swelp - me.nf) * STR - corr_mean_node(jd, corr) * DEGTORAD);
    pol[0] = mod_2pi(pol[0] - node);

    let cart = polar_to_cartesian(pol);
    let cart = rotate_x(cart, -MOON_MEAN_INCL * DEGTORAD);
    pol = cartesian_to_polar(cart);

    pol[0] = mod_2pi(pol[0] + node);
    Ok(pol)
}

/// Mean lunar node & perigee longitudes (degrees) plus their daily speeds, for
/// `swe_nod_aps`'s Moon/MEAN branch. Port of `swi_mean_lunar_elements`
/// (swemmoon.c:1742-1761) — distinct from [`mean_node`]/[`mean_apogee`] (used by
/// `SE_MEAN_NODE`/`SE_MEAN_APOG`) in that it returns numerical speeds in one call.
///
/// Returns `(node, dnode, peri, dperi)`: node longitude, node speed, perigee
/// longitude, perigee speed — all degrees / degrees-per-day.
///
/// **Known C inconsistency (ported verbatim):** the correction-table subtraction
/// is applied only to the current-epoch `node`/`peri`, never to the one-day-earlier
/// values used for the speed estimate — so `dnode`/`dperi` are speeds of the *raw*
/// (uncorrected) mean longitude. Golden-test parity requires this asymmetry.
pub fn mean_lunar_elements(tjd: f64, corr: MeanElementCorr) -> (f64, f64, f64, f64) {
    let t = (tjd - J2000) / 36525.0;
    let t2 = t * t;
    let me = mean_elements_t2(t, t2);
    let mut node = normalize_degrees((me.swelp - me.nf) * STR * RADTODEG);
    let mut peri = normalize_degrees((me.swelp - me.mp) * STR * RADTODEG);

    // Step back exactly one day (1/36525 centuries) for the speed estimate.
    // NOTE: C reuses the ORIGINAL `T2` here (its global is not refreshed after
    // `T -= 1/36525`), so the secular terms multiply by `t2`, not `(t-1day)²`.
    let me_prev = mean_elements_t2(t - 1.0 / 36525.0, t2);
    let mut dnode = normalize_degrees(node - (me_prev.swelp - me_prev.nf) * STR * RADTODEG);
    // Fold into (-360, 0] so dnode is the small negative daily node rate, not a
    // degnorm-wrapped value near 360.
    dnode -= 360.0;
    let dperi = normalize_degrees(peri - (me_prev.swelp - me_prev.mp) * STR * RADTODEG);

    node = normalize_degrees(node - corr_mean_node(tjd, corr));
    peri = normalize_degrees(peri - corr_mean_apog(tjd, corr));
    (node, dnode, peri, dperi)
}
