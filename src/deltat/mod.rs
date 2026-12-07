// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Ninth House Studios LLC

//! Delta-T (TT − UT1) model dispatcher.
//!
//! Low-level internals; exposed for golden tests and advanced use.

/// Generated delta-T historical and tidal-acceleration tables.
pub mod data;
/// External `swe_deltat.txt` table override (C `init_dt`).
pub mod table;

use crate::config::EphemerisConfig;
use crate::constants::*;
use crate::types::*;
use data::*;

// ---------------------------------------------------------------------------
// Tidal acceleration correction (swephlib.c v2.10.04:3316–3334)
// ---------------------------------------------------------------------------

/// Since C 2.10.04: pivot 1955.5 and coefficient 0.000091072 (was 1955.0 / 0.000091,
/// the "simplified AA version"). Affects every model that calls it.
fn adjust_for_tidacc(
    ans: f64,
    y: f64,
    tid_acc: f64,
    tid_acc0: f64,
    adjust_after_1955: bool,
) -> f64 {
    if y < 1955.5 || adjust_after_1955 {
        let b = y - 1955.5;
        ans + (-0.000091072) * (tid_acc - tid_acc0) * b * b
    } else {
        ans
    }
}

// ---------------------------------------------------------------------------
// Tidal acceleration resolver (swephlib.c:3198–3240)
// ---------------------------------------------------------------------------

fn resolve_tidal_acceleration(config: &EphemerisConfig) -> f64 {
    if let Some(ta) = config.tidal_acceleration
        && ta != TIDAL_AUTOMATIC
    {
        return ta;
    }
    match config.ephemeris_source {
        EphemerisSource::Moshier => TIDAL_DE404,
        // File backends: the effective tid_acc comes from the open file's denum,
        // resolved once at `Ephemeris::new` into `config.tidal_acceleration`
        // (so the branch above returns it). This fallback only fires for configs
        // built without going through `Ephemeris::new` (e.g. standalone deltaT
        // tests), where C's `swi_get_tid_acc` has no open file and lands on the
        // `default:` case → SE_TIDAL_DEFAULT (DE441 since C 2.10.04).
        EphemerisSource::Jpl | EphemerisSource::Swiss => TIDAL_DEFAULT,
    }
}

/// Map an ephemeris DE number to its tidal-acceleration constant, mirroring the
/// `swi_get_tid_acc` switch (swephlib.c:3223–3236). Unknown denums fall to the
/// library default (DE441 since C 2.10.04).
pub(crate) fn denum_to_tid_acc(denum: i32) -> f64 {
    match denum {
        200 => TIDAL_DE200,
        403 => TIDAL_DE403,
        404 => TIDAL_DE404,
        405 => TIDAL_DE405,
        406 => TIDAL_DE406,
        421 => TIDAL_DE421,
        422 => TIDAL_DE422,
        430 => TIDAL_DE430,
        431 => TIDAL_DE431,
        440 | 441 => TIDAL_DE441,
        _ => TIDAL_DEFAULT,
    }
}

// ---------------------------------------------------------------------------
// Long-term parabola: Morrison & Stephenson (swephlib.c:2841–2846)
// ---------------------------------------------------------------------------

fn deltat_longterm_morrison_stephenson(tjd: f64) -> f64 {
    let y = 2000.0 + (tjd - J2000) / 365.2425;
    let u = (y - 1820.0) / 100.0;
    -20.0 + 32.0 * u * u
}

// ---------------------------------------------------------------------------
// Stephenson & Morrison 1984 (inline in calc_deltat, swephlib.c:2656–2668)
// ---------------------------------------------------------------------------

fn deltat_stephenson_morrison_1984(tjd: f64) -> f64 {
    let y = 2000.0 + (tjd - J2000) / 365.25;
    let ans = if y >= 948.0 {
        let b = 0.01 * (y - 2000.0);
        (23.58 * b + 100.3) * b + 101.6
    } else {
        let b = 0.01 * (y - 2000.0) + 3.75;
        35.0 * b * b + 40.0
    };
    ans / 86400.0
}

// ---------------------------------------------------------------------------
// Stephenson 1997 (swephlib.c:2848–2887)
// ---------------------------------------------------------------------------

fn deltat_stephenson_morrison_1997(tjd: f64, tid_acc: f64) -> f64 {
    let y = 2000.0 + (tjd - J2000) / 365.25;

    if y < -500.0 {
        let b = (y - 1735.0) * 0.01;
        let mut ans = -20.0 + 35.0 * b * b;
        ans = adjust_for_tidacc(ans, y, tid_acc, TIDAL_26, false);

        if y >= -600.0 {
            let ans2 = adjust_for_tidacc(DT97[0], -500.0, tid_acc, TIDAL_26, false);
            let b3 = (-500.0 - 1735.0) * 0.01;
            let ans3 = adjust_for_tidacc(-20.0 + 35.0 * b3 * b3, y, tid_acc, TIDAL_26, false);
            let dd = ans3 - ans2;
            let b_blend = (y - (-600.0)) * 0.01;
            ans -= dd * b_blend;
        }
        ans / 86400.0
    } else {
        let iy = ((y.floor() - TAB97_START as f64) / TAB97_STEP as f64) as usize;
        let dd = (y - (TAB97_START as f64 + TAB97_STEP as f64 * iy as f64)) / TAB97_STEP as f64;
        let mut ans = DT97[iy] + (DT97[iy + 1] - DT97[iy]) * dd;
        ans = adjust_for_tidacc(ans, y, tid_acc, TIDAL_26, false);
        ans / 86400.0
    }
}

// ---------------------------------------------------------------------------
// Stephenson & Morrison 2004 (swephlib.c:2890–2933)
// ---------------------------------------------------------------------------

fn deltat_stephenson_morrison_2004(tjd: f64, tid_acc: f64) -> f64 {
    let y = 2000.0 + (tjd - J2000) / 365.2425;

    if y < -1000.0 {
        let mut ans = deltat_longterm_morrison_stephenson(tjd);
        ans = adjust_for_tidacc(ans, y, tid_acc, TIDAL_26, false);

        if y >= -1100.0 {
            let ans2 = adjust_for_tidacc(DT2[0], -1000.0, tid_acc, TIDAL_26, false);
            let tjd0 = (-1000.0 - 2000.0) * 365.2425 + J2000;
            let ans3 = deltat_longterm_morrison_stephenson(tjd0);
            let ans3 = adjust_for_tidacc(ans3, y, tid_acc, TIDAL_26, false);
            let dd = ans3 - ans2;
            let b = (y - (-1100.0)) * 0.01;
            ans -= dd * b;
        }
        ans / 86400.0
    } else {
        // Mixed-year bug: outer routing uses Gregorian, table indexing uses Julian
        let y_jul = 2000.0 + (tjd - 2451557.5) / 365.25;
        let iy = ((y_jul.floor() - TAB2_START as f64) / TAB2_STEP as f64) as usize;
        let dd = (y_jul - (TAB2_START as f64 + TAB2_STEP as f64 * iy as f64)) / TAB2_STEP as f64;
        let mut ans = DT2[iy] + (DT2[iy + 1] - DT2[iy]) * dd;
        ans = adjust_for_tidacc(ans, y, tid_acc, TIDAL_26, false);
        ans / 86400.0
    }
}

// ---------------------------------------------------------------------------
// Cubic spline lookup shared by the 2016 and 2020 models
// ---------------------------------------------------------------------------

/// Evaluate a `[jd_beg, jd_end, c0, c1, c2, c3]` delta-T spline (seconds). `None` when
/// `tjd` lies outside the table (C's `irec == -1`).
fn eval_dt_spline(tjd: f64, table: &[[f64; 6]]) -> Option<f64> {
    for row in table {
        if tjd < row[0] {
            break;
        }
        if tjd < row[1] {
            let t = (tjd - row[0]) / (row[1] - row[0]);
            return Some(row[2] + row[3] * t + row[4] * t * t + row[5] * t * t * t);
        }
    }
    None
}

// ---------------------------------------------------------------------------
// Stephenson et al. 2016 (swephlib.c:3001–3036)
// ---------------------------------------------------------------------------

fn deltat_stephenson_etc_2016(tjd: f64, tid_acc: f64) -> f64 {
    let y = 2000.0 + (tjd - J2000) / 365.2425;

    let dt = match eval_dt_spline(tjd, &DTCF16) {
        Some(v) => v,
        None if y < -720.0 => {
            let t = (y - 1825.0) / 100.0;
            -320.0 + 32.5 * t * t - 179.7337208
        }
        None => {
            let t = (y - 1825.0) / 100.0;
            -320.0 + 32.5 * t * t + 269.4790417
        }
    };

    let dt = adjust_for_tidacc(dt, y, tid_acc, TIDAL_STEPHENSON_2016, true);
    dt / 86400.0
}

// ---------------------------------------------------------------------------
// Morrison, Stephenson, Hohenkerk & Zawilski 2020 (swephlib.c v2.10.04:3044–3093)
// ---------------------------------------------------------------------------

fn deltat_stephenson_etc_2020(tjd: f64, tid_acc: f64) -> f64 {
    let dyear = 2000.0 + (tjd - J2000) / 365.25;

    let dt = match eval_dt_spline(tjd, &DTCF20) {
        Some(v) => v,
        None => {
            // C (swephlib.c v2.10.04:3049-3051) calls swe_revjul unconditionally
            // at function entry; its year is only read here, on the spline-miss
            // path. revjul is pure, so deferring it is bit-exact and spares the
            // default (2020) model a calendar conversion on every pre-1962 call.
            let cal = if tjd < 2299160.5 {
                CalendarType::Julian
            } else {
                CalendarType::Gregorian
            };
            let (iyear, _, _, _) = crate::date::revjul(tjd, cal);
            if iyear < -720 {
                // Horizons long-term parabola, T in centuries since 1825 Jan 1.0.
                let t = (tjd - 2387627.5) / 36525.0;
                65.62 + 31.351922682 * t * t
            } else {
                // C's future branch: unreachable in practice (only called before
                // 1962), kept for parity with the C function.
                let t = (dyear - 1825.0) / 100.0;
                -320.0 + 32.5 * t * t
            }
        }
    };

    let dt = adjust_for_tidacc(dt, dyear, tid_acc, TIDAL_STEPHENSON_2020, true);
    dt / 86400.0
}

// ---------------------------------------------------------------------------
// Espenak & Meeus 2006 (swephlib.c:3038–3084)
// ---------------------------------------------------------------------------

fn deltat_espenak_meeus_1620(tjd: f64, tid_acc: f64) -> f64 {
    let y = 2000.0 + (tjd - J2000) / 365.2425;

    let ans = if y < -500.0 {
        deltat_longterm_morrison_stephenson(tjd)
    } else if y < 500.0 {
        let u = y / 100.0;
        (((((0.0090316521 * u + 0.022174192) * u - 0.1798452) * u - 5.952053) * u + 33.78311) * u
            - 1014.41)
            * u
            + 10583.6
    } else if y < 1600.0 {
        let u = (y - 1000.0) / 100.0;
        (((((0.0083572073 * u - 0.005050998) * u - 0.8503463) * u + 0.319781) * u + 71.23472) * u
            - 556.01)
            * u
            + 1574.2
    } else if y < 1700.0 {
        let u = y - 1600.0;
        120.0 - 0.9808 * u - 0.01532 * u * u + u * u * u / 7129.0
    } else if y < 1800.0 {
        let u = y - 1700.0;
        (((-u / 1174000.0 + 0.00013336) * u - 0.0059285) * u + 0.1603) * u + 8.83
    } else if y < 1860.0 {
        let u = y - 1800.0;
        ((((((0.000000000875 * u - 0.0000001699) * u + 0.0000121272) * u - 0.00037436) * u
            + 0.0041116)
            * u
            + 0.0068612)
            * u
            - 0.332447)
            * u
            + 13.72
    } else if y < 1900.0 {
        let u = y - 1860.0;
        ((((u / 233174.0 - 0.0004473624) * u + 0.01680668) * u - 0.251754) * u + 0.5737) * u + 7.62
    } else if y < 1920.0 {
        let u = y - 1900.0;
        (((-0.000197 * u + 0.0061966) * u - 0.0598939) * u + 1.494119) * u - 2.79
    } else if y < 1941.0 {
        let u = y - 1920.0;
        21.20 + 0.84493 * u - 0.076100 * u * u + 0.0020936 * u * u * u
    } else if y < 1961.0 {
        let u = y - 1950.0;
        29.07 + 0.407 * u - u * u / 233.0 + u * u * u / 2547.0
    } else if y < 1986.0 {
        let u = y - 1975.0;
        45.45 + 1.067 * u - u * u / 260.0 - u * u * u / 718.0
    } else if y < 2005.0 {
        let u = y - 2000.0;
        ((((0.00002373599 * u + 0.000651814) * u + 0.0017275) * u - 0.060374) * u + 0.3345) * u
            + 63.86
    } else {
        0.0
    };

    let ans = adjust_for_tidacc(ans, y, tid_acc, TIDAL_26, false);
    ans / 86400.0
}

// ---------------------------------------------------------------------------
// Tabulated + Bessel interpolation + future extrapolation (swephlib.c:2733–2839)
// ---------------------------------------------------------------------------

fn deltat_aa(tjd: f64, tid_acc: f64, model: DeltaTModel, dt: &[f64]) -> f64 {
    let tabend = TABSTART as f64 + dt.len() as f64 - 1.0;
    let y = 2000.0 + (tjd - 2451544.5) / 365.25;

    if y <= tabend {
        bessel_interpolation(y, tid_acc, dt)
    } else {
        future_extrapolation(y, tabend, model, dt)
    }
}

fn bessel_interpolation(y: f64, tid_acc: f64, dt: &[f64]) -> f64 {
    let tabsiz = dt.len();
    let p_int = y.floor();
    let iy = (p_int - TABSTART as f64) as usize;
    let p = y - p_int;

    let mut ans = dt[iy];

    // First order
    let k = iy + 1;
    if k >= tabsiz {
        let ans = adjust_for_tidacc(ans, y, tid_acc, TIDAL_26, false);
        return ans / 86400.0;
    }
    ans += p * (dt[k] - dt[iy]);

    // Guard for second differences
    if iy < 1 || iy + 2 >= tabsiz {
        let ans = adjust_for_tidacc(ans, y, tid_acc, TIDAL_26, false);
        return ans / 86400.0;
    }

    // First differences with boundary zero-padding
    let mut d = [0.0_f64; 5];
    let k_start = iy as i32 - 2;
    for (i, di) in d.iter_mut().enumerate() {
        let k = k_start + i as i32;
        if k >= 0 && (k + 1) < tabsiz as i32 {
            *di = dt[(k + 1) as usize] - dt[k as usize];
        }
    }

    // Second differences
    for i in 0..4 {
        d[i] = d[i + 1] - d[i];
    }
    let mut b = 0.25 * p * (p - 1.0);
    ans += b * (d[1] + d[2]);

    // Guard for third differences
    if iy + 2 >= tabsiz {
        let ans = adjust_for_tidacc(ans, y, tid_acc, TIDAL_26, false);
        return ans / 86400.0;
    }

    // Third differences
    for i in 0..3 {
        d[i] = d[i + 1] - d[i];
    }
    b *= 2.0 / 3.0;
    ans += (p - 0.5) * b * d[1];

    // Guard for fourth differences
    if iy < 2 || iy + 3 > tabsiz {
        let ans = adjust_for_tidacc(ans, y, tid_acc, TIDAL_26, false);
        return ans / 86400.0;
    }

    // Fourth differences
    for i in 0..2 {
        d[i] = d[i + 1] - d[i];
    }
    let b = 0.125 * b * (p + 1.0) * (p - 2.0);
    ans += b * (d[0] + d[1]);

    let ans = adjust_for_tidacc(ans, y, tid_acc, TIDAL_26, false);
    ans / 86400.0
}

fn future_extrapolation(y: f64, tabend: f64, model: DeltaTModel, dt: &[f64]) -> f64 {
    let stephenson = matches!(
        model,
        DeltaTModel::StephensonEtc2016 | DeltaTModel::StephensonEtc2020
    );
    let (mut ans, ans2) = if stephenson && y < 2500.0 {
        let b = y - 2000.0;
        let a = b * b * b * 121.0 / 30000000.0 + b * b / 1250.0 + b * 521.0 / 3000.0 + 64.0;
        let b2 = tabend - 2000.0;
        let a2 = b2 * b2 * b2 * 121.0 / 30000000.0 + b2 * b2 / 1250.0 + b2 * 521.0 / 3000.0 + 64.0;
        (a, a2)
    } else if stephenson {
        let b = 0.01 * (y - 2000.0);
        (b * b * 32.5 + 42.5, 0.0)
    } else {
        let b = 0.01 * (y - 1820.0);
        let a = -20.0 + 31.0 * b * b;
        let b2 = 0.01 * (tabend - 1820.0);
        let a2 = -20.0 + 31.0 * b2 * b2;
        (a, a2)
    };

    // 100-year transition blend
    if y <= tabend + 100.0 && !(stephenson && y >= 2500.0) {
        let ans3 = dt[dt.len() - 1];
        let dd = ans2 - ans3;
        ans += dd * (y - (tabend + 100.0)) * 0.01;
    }

    ans / 86400.0
}

// ---------------------------------------------------------------------------
// Main dispatcher (swephlib.c:2545–2699)
// ---------------------------------------------------------------------------

/// Computes Delta-T (TT − UT1, in days) at Julian day `tjd` using the delta-T
/// model and tidal-acceleration setting configured in `config`, dispatching
/// across historical tables, polynomial fits, and future extrapolation by epoch.
pub fn calc_deltat(tjd: f64, config: &EphemerisConfig) -> f64 {
    if let Some(dt) = config.delta_t_userdef {
        return dt;
    }
    let model = config.astro_models.delta_t;
    // C's static dt[] after init_dt: the file override when one was loaded. (C's 1600-1620
    // blends read dt[0] without calling init_dt, so they see the override only once some
    // earlier call reached the table — the stateless port always uses it.)
    let builtin = config.se2_semantics.deltat_table();
    let dt = config
        .delta_t_table
        .as_ref()
        .map_or(builtin, |t| t.values());
    // A loaded table always reaches past 2000 (DeltaTTable::parse), so it is never empty.
    let dt_1620 = dt.first().copied().unwrap_or(DT[0]);
    let tid_acc = resolve_tidal_acceleration(config);
    let y = 2000.0 + (tjd - J2000) / 365.25;
    let y_greg = 2000.0 + (tjd - J2000) / 365.2425;

    match model {
        DeltaTModel::StephensonEtc2020 if tjd < 2437665.5 => {
            let mut dt = deltat_stephenson_etc_2020(tjd, tid_acc);
            if tjd >= 2436665.5 {
                dt += (1.0 - (2437665.5 - tjd) / 1000.0) * 0.379071 / 86400.0;
            }
            dt
        }
        DeltaTModel::StephensonEtc2016 if tjd < 2435108.5 => {
            let mut dt = deltat_stephenson_etc_2016(tjd, tid_acc);
            if tjd >= 2434108.5 {
                dt += (1.0 - (2435108.5 - tjd) / 1000.0) * 0.6610218 / 86400.0;
            }
            dt
        }
        // Verbatim epoch bound from the C source; full digits preserved.
        #[allow(clippy::excessive_precision)]
        DeltaTModel::EspenakMeeus2006 if tjd < 2317746.13090277789 => {
            deltat_espenak_meeus_1620(tjd, tid_acc)
        }
        DeltaTModel::StephensonMorrison2004 if y < 1620.0 => {
            if y < 1600.0 {
                deltat_stephenson_morrison_2004(tjd, tid_acc)
            } else {
                let dd = (y - 1600.0) / 20.0;
                let ans = DT2[26] + dd * (dt_1620 - DT2[26]);
                let ans = adjust_for_tidacc(ans, y_greg, tid_acc, TIDAL_26, false);
                ans / 86400.0
            }
        }
        DeltaTModel::Stephenson1997 if y < 1620.0 => {
            if y < 1600.0 {
                deltat_stephenson_morrison_1997(tjd, tid_acc)
            } else {
                let dd = (y - 1600.0) / 20.0;
                let ans = DT97[42] + dd * (dt_1620 - DT97[42]);
                let ans = adjust_for_tidacc(ans, y_greg, tid_acc, TIDAL_26, false);
                ans / 86400.0
            }
        }
        DeltaTModel::StephensonMorrison1984 if y < 1620.0 => deltat_stephenson_morrison_1984(tjd),
        _ if y >= 1620.0 => deltat_aa(tjd, tid_acc, model, dt),
        _ => 0.0 / 86400.0,
    }
}
