//! The astro-models report C swetest prints at `end_main` when `-amod` is given
//! (C `swe_get_astro_models`, swephlib.c; swetest.c:1378 builds it, :2103 prints it).
//!
//! C builds the report once at setup, before any calculation and before `-tidacc`
//! is applied, so the JPL ephemeris number and tidal acceleration it shows are the
//! setup-time values (`SE_DE_NUMBER`, or 403 for Moshier; `SE_TIDAL_DEFAULT`), not
//! those of the files or `-tidacc` the run actually used.
//!
//! The model-name helpers write into one shared buffer and leave it untouched for an
//! unknown model code, exactly as C's `get_*_model(…, s)` do, so an out-of-range code
//! repeats the previous line's name (C: `-amod…,9` prints "Sid. time: none" after
//! "Frame bias: none"). The one exception is an unknown Delta T code, the first name
//! C asks for: its buffer is uninitialised stack memory in C; here it is empty.
//!
//! C writes the report into `char smod[2000]`; the full `+` listing exceeds that
//! (≈2030 bytes on Swiss, more under `-ejpl -jplhor[a]`, where C's output comes out
//! truncated). That overflow is undefined behaviour in C; this port prints the
//! whole report.

use std::fmt::Write as _;

use swisseph::constants::TIDAL_DEFAULT;
use swisseph::flags::CalcFlags;
use swisseph::types::AstroModels;

use crate::args::{AmodArg, NSE_MODELS};

/// C `SE_DE_NUMBER`: the JPL ephemeris number `swi_get_denum` reports before any
/// ephemeris file has been opened (non-Moshier).
const SE_DE_NUMBER: i32 = 441;
/// `swi_get_denum` for `SEFLG_MOSEPH`.
const MOSHIER_DENUM: i32 = 403;

// Slot indices (C `SE_MODEL_*`).
const DELTAT: usize = 0;
const PREC_LONGTERM: usize = 1;
const PREC_SHORTTERM: usize = 2;
const NUT: usize = 3;
const BIAS: usize = 4;
const JPLHOR_MODE: usize = 5;
const JPLHORA_MODE: usize = 6;
const SIDT: usize = 7;

// Highest model number per kind (C `SEMOD_N*`).
const NDELTAT: i32 = 6;
const NPREC: i32 = 12;
const NNUT: i32 = 5;
const NBIAS: i32 = 3;
const NSIDT: i32 = 4;

/// C `SEMOD_*_DEFAULT` per slot, from the library's own defaults.
fn default_codes() -> [i32; NSE_MODELS] {
    let d = AstroModels::default();
    [
        d.delta_t as i32,
        d.prec_longterm as i32,
        d.prec_shortterm as i32,
        d.nutation as i32,
        d.bias as i32,
        d.jplhor_mode as i32,
        d.jplhora_mode as i32,
        d.sidereal_time as i32,
    ]
}

fn or_default(code: i32, default: i32) -> i32 {
    if code == 0 { default } else { code }
}

/// C `get_deltat_model`.
fn deltat_model(code: i32, s: &mut String) {
    let name = match or_default(code, default_codes()[DELTAT]) {
        1 => "Stephenson/Morrison 1984 (before 1600)",
        2 => "Stephenson 1997 (before 1600)",
        3 => "Stephenson/Morrison 2004 (before 1600)",
        4 => "Espenak/Meeus 2006 (before 1633)",
        5 => "Stephenson/Morrison/Hohenkerk 2016 (before 1955)",
        6 => "Morrison/Stephenson/Hohenkerk/Zawilski 2020 (before 1962)",
        _ => return,
    };
    set(s, name);
}

/// C `get_precession_model`.
fn precession_model(code: i32, iflag: CalcFlags, s: &mut String) {
    if iflag.contains(CalcFlags::JPLEPH) {
        if iflag.contains(CalcFlags::DPSIDEPS_1980) {
            set(s, "IAU 1976 (Lieske) / Owen 1990 before 1799");
            return;
        }
        if iflag.contains(CalcFlags::JPLHOR_APPROX) {
            set(
                s,
                "Vondrak 2011 / IAU 1976 (Lieske) before 1962 / Owen 1990 before 1799",
            );
            return;
        }
    }
    let name = match or_default(code, default_codes()[PREC_LONGTERM]) {
        1 => "IAU 1976 (Lieske)",
        2 => "Laskar 1986",
        3 => "Williams 1994 / Epsilon Laskar 1986",
        4 => "Williams 1994",
        5 => "Simon 1994",
        6 => "IAU 2000 (Lieske 1976, Mathews 2002)",
        7 => "Bretagnon 2003",
        8 => "IAU 2006 (Capitaine & alii)",
        9 => "Vondrák 2011",
        10 => "Owen 1990",
        11 => "Newcomb 1895",
        12 => "Vondrák 2011 (+-2000 years), Owen 1990 beyond",
        _ => return,
    };
    set(s, name);
}

/// C `get_nutation_model`. The JPL Horizons sub-modes come from the current
/// model codes, not from `code`.
fn nutation_model(code: i32, codes: &[i32; NSE_MODELS], iflag: CalcFlags, s: &mut String) {
    let defaults = default_codes();
    let jplhormod = or_default(codes[JPLHOR_MODE], defaults[JPLHOR_MODE]);
    let jplhoramod = or_default(codes[JPLHORA_MODE], defaults[JPLHORA_MODE]);
    let name = match or_default(code, defaults[NUT]) {
        1 => Some("IAU 1980 (Wahr)"),
        2 => Some("Herring 1986"),
        3 => Some("IAU 2000A (Mathews)"),
        4 => Some("IAU 2000B (Mathews)"),
        5 => Some("Woolard 1953"),
        _ => None,
    };
    if let Some(name) = name {
        set(s, name);
    }
    if !iflag.contains(CalcFlags::JPLEPH) {
        return;
    }
    if iflag.contains(CalcFlags::DPSIDEPS_1980) {
        set(s, "IAU 1980 (Wahr)");
        s.push_str("\n+ daily corrections to dpsi/deps 1962-today");
        // C SEMOD_JPLHOR_LONG_AGREEMENT
        s.push_str(if jplhormod == 1 {
            "\n  good agreement with JPL Horizons between 1800 and today"
        } else {
            "\n  defaults to SEFLG_JPLEPH_APPROX before 1962"
        });
    } else if iflag.contains(CalcFlags::JPLHOR_APPROX) {
        s.push_str("\n+ some corrections, approximating JPL Horizons");
        s.push_str(match jplhoramod {
            1 => " (SEMOD_JPLHORA_1)",
            2 => " (SEMOD_JPLHORA_2)",
            _ => " (SEMOD_JPLHORA_3)",
        });
    }
}

/// C `get_frame_bias_model`.
fn frame_bias_model(code: i32, s: &mut String) {
    let name = match or_default(code, default_codes()[BIAS]) {
        1 => "none",
        2 => "IAU 2000",
        3 => "IAU 2006",
        _ => return,
    };
    set(s, name);
}

/// C `get_sidt_model`.
fn sidt_model(code: i32, s: &mut String) {
    let name = match or_default(code, default_codes()[SIDT]) {
        1 => "IAU 1976",
        2 => "IAU 2006 (Capitaine 2003)",
        3 => "IERS Convention 2010",
        4 => "IERS Convention 2010 + long-term extension by Astrodienst",
        _ => return,
    };
    set(s, name);
}

fn set(s: &mut String, name: &str) {
    s.clear();
    s.push_str(name);
}

/// The report C swetest prints after all other output when `-amod` is given.
/// `iflag` is the run's calculation flags (ephemeris and JPL Horizons bits matter).
pub fn report(amod: &AmodArg, iflag: CalcFlags) -> String {
    let codes = &amod.codes;
    let defaults = default_codes();
    let list_all_models = amod.text.contains('+');

    // C `samod0`: the codes with each slot's default shown as 0.
    let mut samod0 = String::new();
    for (code, default) in codes.iter().zip(defaults) {
        let shown = if *code == default { 0 } else { *code };
        let _ = write!(samod0, "{shown},");
    }

    let denum = if iflag.contains(CalcFlags::MOSEPH) {
        MOSHIER_DENUM
    } else {
        SE_DE_NUMBER
    };
    let mut out = String::new();
    let mut s = String::new();
    let _ = writeln!(
        out,
        "JPL eph. {denum}; tidal acc. Moon used by SE: {TIDAL_DEFAULT:.4}"
    );
    if iflag.contains(CalcFlags::JPLEPH) {
        if iflag.contains(CalcFlags::DPSIDEPS_1980) {
            out.push_str("JPL Horizons method:\n");
        }
        if iflag.contains(CalcFlags::JPLHOR_APPROX) {
            out.push_str("JPL Horizons method (approximation):\n");
        }
    } else if iflag.contains(CalcFlags::SWIEPH) {
        out.push_str("Swiss Ephemeris compressed files sepl*/semo*\n");
    } else {
        out.push_str("Moshier semi-analytical approximation\n");
    }
    deltat_model(codes[DELTAT], &mut s);
    let _ = writeln!(out, "Delta T (long-term): {s}");
    precession_model(codes[PREC_LONGTERM], iflag, &mut s);
    let _ = writeln!(out, "Precession: {s}");
    if codes[PREC_LONGTERM] != codes[PREC_SHORTTERM]
        && !iflag.intersects(CalcFlags::DPSIDEPS_1980 | CalcFlags::JPLHOR_APPROX)
    {
        precession_model(codes[PREC_SHORTTERM], iflag, &mut s);
        let _ = writeln!(out, "+ short-term model: {s}");
    }
    nutation_model(codes[NUT], codes, iflag, &mut s);
    let _ = writeln!(out, "Nutation: {s}");
    frame_bias_model(codes[BIAS], &mut s);
    let _ = writeln!(out, "Frame bias: {s}");
    sidt_model(codes[SIDT], &mut s);
    let _ = writeln!(out, "Sid. time: {s}");
    out.push_str("swetest parameters:      D P P N B J J S\n");
    let _ = writeln!(
        out,
        "                    -amod{samod0} -tidacc{TIDAL_DEFAULT:.6}"
    );

    if !list_all_models {
        let _ = writeln!(
            out,
            "For list of all available astronomical models, add a '+' to the version string\n\
             (swetest parameter -amod{}+ or -amod{samod0}+)",
            amod.text
        );
        return out;
    }

    let mut list = |title: &str, n: i32, default: i32, name: &mut dyn FnMut(i32, &mut String)| {
        out.push_str(title);
        for i in (0..=n).filter(|&i| i != default) {
            let _ = write!(out, "  ({i})");
            if i == 0 {
                let _ = write!(out, " (={default})");
            }
            name(i, &mut s);
            let _ = writeln!(out, ": {s}");
        }
    };
    list(
        "DELTA T MODELS (D)\n",
        NDELTAT,
        defaults[DELTAT],
        &mut |i, s| deltat_model(i, s),
    );
    list(
        "PRECESSION MODELS (P P) (long-term/short-term)\n",
        NPREC,
        defaults[PREC_LONGTERM],
        &mut |i, s| precession_model(i, iflag, s),
    );
    list("NUTATION MODELS (N)\n", NNUT, defaults[NUT], &mut |i, s| {
        nutation_model(i, codes, iflag, s)
    });
    list(
        "FRAME BIAS MODELS (B)\n",
        NBIAS,
        defaults[BIAS],
        &mut |i, s| frame_bias_model(i, s),
    );
    list(
        "JPL HORIZONS MODELS (J) (with SEFLG_JPLEPH|SEFLG_JPLHOR).\n\
         \x20 IAU 1980 (Wahr) + daily corrections to dpsi/deps 1962-today.\n\
         \x20 (0 (=1): between 1799 and 1962, dpsi/deps of 20-jan-1962 are used.\n\
         \x20          For times beyond the dpsi/deps table, the last tabulated values are used.\n\
         \x20          Beyond 1799 and 2201, precession Owen 1990 is used..\n\
         \x20 Documentation in swephexp.h under 'methods of JPL Horizons'\n\
         JPL HORIZONS APPROXIMATION (J) (with SEFLG_JPLEPH|SEFLG_JPLHORA)\n\
         \x20 Documentation in swephexp.h under 'methods of JPL Horizons'\n\
         SIDEREAL TIME MODELS (S)\n",
        NSIDT,
        defaults[SIDT],
        &mut |i, s| sidt_model(i, s),
    );
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::args::parse_args;

    fn amod(text: &str) -> AmodArg {
        let argv = ["swetest".to_string(), format!("-amod{text}")];
        parse_args(&argv)
            .expect("valid -amod")
            .amod
            .expect("-amod sets amod")
    }

    // Expected strings are C 2.10.04 swetest output (`-b1.1.2000 -p0 -head -amod…`), with the
    // precession default moved to SE3's model 12 (swisseph-rs/222).

    #[test]
    fn swiss_report_with_hint_shows_defaults_as_zero() {
        assert_eq!(
            report(&amod("5,12,12,4"), CalcFlags::SWIEPH),
            "JPL eph. 441; tidal acc. Moon used by SE: -25.9360\n\
             Swiss Ephemeris compressed files sepl*/semo*\n\
             Delta T (long-term): Stephenson/Morrison/Hohenkerk 2016 (before 1955)\n\
             Precession: Vondrák 2011 (+-2000 years), Owen 1990 beyond\n\
             Nutation: IAU 2000B (Mathews)\n\
             Frame bias: IAU 2006\n\
             Sid. time: IERS Convention 2010 + long-term extension by Astrodienst\n\
             swetest parameters:      D P P N B J J S\n\
             \x20                   -amod5,0,0,0,0,0,0,0, -tidacc-25.936000\n\
             For list of all available astronomical models, add a '+' to the version string\n\
             (swetest parameter -amod5,12,12,4+ or -amod5,0,0,0,0,0,0,0,+)\n"
        );
    }

    #[test]
    fn jplhora_report_and_unknown_code_repeats_previous_name() {
        // Sid. time code 9 is unknown: C leaves the buffer holding "none" from Frame bias.
        assert_eq!(
            report(
                &amod("1,5,8,1,1,0,1,9"),
                CalcFlags::JPLEPH | CalcFlags::JPLHOR_APPROX
            ),
            "JPL eph. 441; tidal acc. Moon used by SE: -25.9360\n\
             JPL Horizons method (approximation):\n\
             Delta T (long-term): Stephenson/Morrison 1984 (before 1600)\n\
             Precession: Vondrak 2011 / IAU 1976 (Lieske) before 1962 / Owen 1990 before 1799\n\
             Nutation: IAU 1980 (Wahr)\n\
             + some corrections, approximating JPL Horizons (SEMOD_JPLHORA_1)\n\
             Frame bias: none\n\
             Sid. time: none\n\
             swetest parameters:      D P P N B J J S\n\
             \x20                   -amod1,5,8,1,1,0,1,9, -tidacc-25.936000\n\
             For list of all available astronomical models, add a '+' to the version string\n\
             (swetest parameter -amod1,5,8,1,1,0,1,9+ or -amod1,5,8,1,1,0,1,9,+)\n"
        );
    }

    #[test]
    fn plus_lists_all_models() {
        assert_eq!(
            report(&amod("1,5,8,1,1,0,2,9+"), CalcFlags::MOSEPH),
            include_str!("../testdata/amod-list-moshier.txt")
        );
    }

    #[test]
    fn default_codes_match_c_semod_defaults() {
        // SEMOD_DELTAT/PREC/PREC_SHORT/NUT/BIAS/JPLHOR/JPLHORA/SIDT_DEFAULT
        assert_eq!(default_codes(), [6, 12, 12, 4, 3, 1, 3, 4]);
    }
}
