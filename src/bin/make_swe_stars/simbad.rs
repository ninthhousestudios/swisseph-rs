// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Ninth House Studios LLC

//! Parser for SIMBAD `sim-id` responses in `output.format=ASCII` (swisseph-rs/244).
//!
//! Every field is located by its label, never by line number, and anything that is not
//! the SIMBAD ASCII format (e.g. the HTML "Page unavailable" page CDS serves to scripted
//! requests during outages) is an error rather than a partial entry. Pure text in, data
//! out: no network, so it is shared with `tests/simbad_parse.rs` under default features.

/// One star's sefstars.txt fields, as SIMBAD reports them.
#[derive(Debug, Clone, PartialEq)]
pub struct SimbadResult {
    /// Every `NAME ...` identifier, in full and in SIMBAD order ("North Star", not "North").
    pub names: Vec<String>,
    /// Main identifier without its object-type prefix and spaces: `* alf UMi` -> `alfUMi`.
    pub nomen_name: String,
    /// `HIP nnnn`, if SIMBAD lists a Hipparcos identifier.
    pub hip_id: Option<String>,
    pub ra_hour: String,
    pub ra_minute: String,
    pub ra_sec: String,
    pub dec_degree: String,
    pub dec_minute: String,
    pub dec_sec: String,
    pub pmra: String,
    pub pmde: String,
    pub rad_vel: String,
    pub parallax: String,
    /// V magnitude; `0` when SIMBAD has no `Flux V` line.
    pub mag_v: String,
}

const ASCII_HEADER: &str = "C.D.S.";
const ERROR_PREFIX: &str = "!!";
const IDENTIFIERS_LABEL: &str = "Identifiers (";
const ICRS_LABEL: &str = "Coordinates(ICRS";
const PM_LABEL: &str = "Proper motions:";
const PARALLAX_LABEL: &str = "Parallax:";
const RV_LABEL: &str = "Radial Velocity:";
const FLUX_V_LABEL: &str = "Flux V";

/// Queries each `sim-id` base in `mirrors` in turn through `fetch` (base -> body).
/// Moves on only when this mirror is not answering as SIMBAD: a transport error
/// (incl. HTTP error status) or a body that is not SIMBAD ASCII. Any SIMBAD ASCII body
/// is final, so a SIMBAD-level error such as `!! 'X': No known catalog could be found`
/// is not retried.
pub fn query_mirrors(
    mirrors: &[&str],
    mut fetch: impl FnMut(&str) -> Result<String, String>,
) -> Result<SimbadResult, String> {
    let mut failures = Vec::new();
    for &base in mirrors {
        match fetch(base) {
            Ok(body) if is_simbad_ascii(&body) => return parse_simbad_response(&body),
            Ok(body) => failures.push(format!("{base}: {}", not_ascii_error(&body))),
            Err(e) => failures.push(format!("{base}: {e}")),
        }
    }
    Err(format!(
        "no SIMBAD mirror answered: {}",
        failures.join("; ")
    ))
}

/// An object record opens with the `C.D.S.` banner; an error reply (unknown identifier)
/// opens directly with its `!!` line.
fn is_simbad_ascii(text: &str) -> bool {
    first_line(text).is_some_and(|l| l.starts_with(ASCII_HEADER) || l.starts_with(ERROR_PREFIX))
}

fn first_line(text: &str) -> Option<&str> {
    text.lines().map(str::trim).find(|l| !l.is_empty())
}

fn not_ascii_error(text: &str) -> String {
    let what = if text.trim_start().starts_with('<') {
        "an HTML page"
    } else {
        "not SIMBAD ASCII"
    };
    format!(
        "response is {what} (expected a `{ASCII_HEADER}` header or `{ERROR_PREFIX}` error line); first line: {:?}",
        first_line(text).unwrap_or("")
    )
}

/// Parses one SIMBAD ASCII `sim-id` response.
pub fn parse_simbad_response(text: &str) -> Result<SimbadResult, String> {
    if !is_simbad_ascii(text) {
        return Err(not_ascii_error(text));
    }
    if let Some(err) = text
        .lines()
        .find(|l| l.trim_start().starts_with(ERROR_PREFIX))
    {
        return Err(format!("SIMBAD error: {}", err.trim()));
    }

    let nomen_name = parse_main_id(text)?;

    let icrs = labeled_values(text, ICRS_LABEL, ':')?;
    let [ra_hour, ra_minute, ra_sec, dec_degree, dec_minute, dec_sec] =
        take_numbers::<6>(&icrs, ICRS_LABEL)?;
    let [pmra, pmde] = take_numbers::<2>(&labeled_values(text, PM_LABEL, ':')?, PM_LABEL)?;
    let [parallax] =
        take_numbers::<1>(&labeled_values(text, PARALLAX_LABEL, ':')?, PARALLAX_LABEL)?;
    let [rad_vel] = take_numbers::<1>(&labeled_values(text, RV_LABEL, ':')?, RV_LABEL)?;
    let mag_v = match labeled_values(text, FLUX_V_LABEL, ':') {
        Ok(v) => {
            let [m] = take_numbers::<1>(&v, FLUX_V_LABEL)?;
            m
        }
        Err(_) => String::from("0"),
    };

    let idents = identifiers(text)?;
    let names = idents
        .iter()
        .filter_map(|id| id.strip_prefix("NAME "))
        .map(|n| n.trim().to_owned())
        .collect();
    let hip_id = idents
        .iter()
        .find_map(|id| id.strip_prefix("HIP "))
        .map(|n| format!("HIP {}", n.trim()));

    Ok(SimbadResult {
        names,
        nomen_name,
        hip_id,
        ra_hour,
        ra_minute,
        ra_sec,
        dec_degree,
        dec_minute,
        dec_sec,
        pmra,
        pmde,
        rad_vel,
        parallax,
        mag_v,
    })
}

/// `Object * alf UMi  ---  ** ---  OID=...` -> `alfUMi`. A leading object-type token
/// ending in `*` (`*`, `V*`, `**`) is dropped and the remaining tokens are joined.
fn parse_main_id(text: &str) -> Result<String, String> {
    let line = text
        .lines()
        .find_map(|l| l.strip_prefix("Object "))
        .ok_or("no `Object` line")?;
    let main_id = line.split("  ---").next().unwrap_or(line);
    let mut tokens: Vec<&str> = main_id.split_whitespace().collect();
    if tokens.len() > 1 && tokens[0].ends_with('*') {
        tokens.remove(0);
    }
    if tokens.is_empty() {
        return Err(format!("empty main identifier in `Object {line}`"));
    }
    Ok(tokens.concat())
}

/// Whitespace-split values after `sep` on the line whose text starts with `label`.
fn labeled_values<'a>(text: &'a str, label: &str, sep: char) -> Result<Vec<&'a str>, String> {
    let line = text
        .lines()
        .find(|l| l.starts_with(label))
        .ok_or_else(|| format!("no `{label}` line"))?;
    let (_, rest) = line
        .split_once(sep)
        .ok_or_else(|| format!("`{label}` line has no `{sep}`: {line:?}"))?;
    Ok(rest.split_whitespace().collect())
}

/// The first `N` values, each required to be a number (SIMBAD writes `~` for unknown).
fn take_numbers<const N: usize>(values: &[&str], label: &str) -> Result<[String; N], String> {
    if values.len() < N {
        return Err(format!("`{label}` has {} values, need {N}", values.len()));
    }
    let mut out: [String; N] = std::array::from_fn(|_| String::new());
    for (slot, v) in out.iter_mut().zip(values) {
        if v.parse::<f64>().is_err() {
            return Err(format!("`{label}` value {v:?} is not a number"));
        }
        *slot = (*v).to_owned();
    }
    Ok(out)
}

/// The `Identifiers (n):` section up to the next blank line, split on runs of two or
/// more spaces (SIMBAD pads idents into columns; one ident's own words are single-spaced).
/// Live captures (swisseph-rs/247: alf UMi, alf Cen, alf CMa) show three fixed 37-char
/// columns after a 3-space indent, so the split holds for idents up to 35 chars; the
/// longest seen was 28.
fn identifiers(text: &str) -> Result<Vec<&str>, String> {
    let mut lines = text
        .lines()
        .skip_while(|l| !l.starts_with(IDENTIFIERS_LABEL));
    lines
        .next()
        .ok_or_else(|| format!("no `{IDENTIFIERS_LABEL}` section"))?;
    Ok(lines
        .skip_while(|l| l.trim().is_empty())
        .take_while(|l| !l.trim().is_empty())
        .flat_map(|l| l.split("  "))
        .map(str::trim)
        .filter(|id| !id.is_empty())
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Byte-for-byte live capture of `sim-id?Ident=alf+UMi&...&output.format=ASCII` from
    /// the simbad.harvard.edu mirror on 2026-12-08, while simbad.cds.unistra.fr served only
    /// its "Page unavailable" page (swisseph-rs/247). Do not hand-edit.
    const ALF_UMI: &str = include_str!("fixtures/simbad-alf-umi.txt");

    /// Byte-for-byte live reply of the simbad.harvard.edu mirror to `sim-id?Ident=Reglus`
    /// on 2026-12-14: no `C.D.S.` banner (swisseph-rs/259). Do not hand-edit.
    const NOT_FOUND: &str = include_str!("fixtures/simbad-not-found.txt");

    #[test]
    fn alf_umi_names_in_full() {
        let r = parse_simbad_response(ALF_UMI).expect("fixture parses");
        for name in ["Polaris", "North Star", "Lodestar"] {
            assert!(
                r.names.iter().any(|n| n == name),
                "{name} missing: {:?}",
                r.names
            );
        }
        assert!(
            !r.names.iter().any(|n| n == "North"),
            "truncated name: {:?}",
            r.names
        );
    }

    #[test]
    fn alf_umi_fields_by_label() {
        let r = parse_simbad_response(ALF_UMI).expect("fixture parses");
        assert_eq!(r.nomen_name, "alfUMi");
        assert_eq!(r.hip_id.as_deref(), Some("HIP 11767"));
        assert_eq!(
            [&r.ra_hour, &r.ra_minute, &r.ra_sec],
            ["02", "31", "49.09456"]
        );
        assert_eq!(
            [&r.dec_degree, &r.dec_minute, &r.dec_sec],
            ["+89", "15", "50.7923"]
        );
        assert_eq!([&r.pmra, &r.pmde], ["44.48", "-11.85"]);
        assert_eq!(r.parallax, "7.54");
        assert_eq!(r.rad_vel, "-16.42");
        assert_eq!(r.mag_v, "2.02");
    }

    #[test]
    fn shifted_lines_still_parse() {
        // An extra line near the top shifts every field; label parsing must not care.
        let shifted = ALF_UMI.replacen('\n', "\nextra banner line\n", 1);
        assert_eq!(
            parse_simbad_response(&shifted),
            parse_simbad_response(ALF_UMI)
        );
    }

    #[test]
    fn html_page_is_an_error() {
        let html = "<!doctype html>\n<html lang=\"en\">\n<head><title>Page unavailable \u{2014} CDS</title>";
        let err = parse_simbad_response(html).expect_err("HTML must not parse");
        assert!(err.contains("HTML"), "{err}");
    }

    #[test]
    fn simbad_error_is_an_error() {
        let with_banner = format!("C.D.S.  -  SIMBAD4\n\n{NOT_FOUND}");
        for text in [NOT_FOUND, with_banner.as_str()] {
            let err = parse_simbad_response(text).expect_err("not-found must not parse");
            assert_eq!(
                err,
                "SIMBAD error: !! 'Reglus': No known catalog could be found"
            );
        }
    }

    #[test]
    fn missing_field_is_an_error() {
        let text: String = ALF_UMI
            .lines()
            .filter(|l| !l.starts_with(PARALLAX_LABEL))
            .map(|l| format!("{l}\n"))
            .collect();
        let err = parse_simbad_response(&text).expect_err("missing parallax");
        assert!(err.contains(PARALLAX_LABEL), "{err}");
    }

    #[test]
    fn unknown_value_is_an_error() {
        let text = ALF_UMI.replace("Radial Velocity: -16.42", "Radial Velocity: ~");
        let err = parse_simbad_response(&text).expect_err("`~` RV");
        assert!(err.contains(RV_LABEL), "{err}");
    }

    const OUTAGE_HTML: &str = "<!doctype html>\n<title>Page unavailable \u{2014} CDS</title>";
    const MIRRORS: [&str; 2] = ["cds", "harvard"];

    /// Fetches through a fixed per-base response table, recording which bases were tried.
    fn fetch_from<'a>(
        tried: &'a mut Vec<String>,
        responses: &'a [(&str, Result<&str, &str>)],
    ) -> impl FnMut(&str) -> Result<String, String> + 'a {
        move |base| {
            tried.push(base.to_owned());
            let (_, r) = responses
                .iter()
                .find(|(b, _)| *b == base)
                .expect("invariant: every mirror has a scripted response");
            r.map(str::to_owned).map_err(str::to_owned)
        }
    }

    #[test]
    fn healthy_first_mirror_is_not_bypassed() {
        let mut tried = Vec::new();
        let responses = [("cds", Ok(ALF_UMI)), ("harvard", Err("unused"))];
        let r = query_mirrors(&MIRRORS, fetch_from(&mut tried, &responses));
        assert_eq!(r, parse_simbad_response(ALF_UMI));
        assert_eq!(tried, ["cds"]);
    }

    #[test]
    fn outage_page_falls_back() {
        let mut tried = Vec::new();
        let responses = [("cds", Ok(OUTAGE_HTML)), ("harvard", Ok(ALF_UMI))];
        let r = query_mirrors(&MIRRORS, fetch_from(&mut tried, &responses));
        assert_eq!(r, parse_simbad_response(ALF_UMI));
        assert_eq!(tried, ["cds", "harvard"]);
    }

    #[test]
    fn transport_error_falls_back() {
        let mut tried = Vec::new();
        let responses = [("cds", Err("http status: 404")), ("harvard", Ok(ALF_UMI))];
        let r = query_mirrors(&MIRRORS, fetch_from(&mut tried, &responses));
        assert_eq!(r, parse_simbad_response(ALF_UMI));
        assert_eq!(tried, ["cds", "harvard"]);
    }

    #[test]
    fn simbad_error_does_not_fall_back() {
        let mut tried = Vec::new();
        let responses = [("cds", Ok(NOT_FOUND)), ("harvard", Ok(ALF_UMI))];
        let err = query_mirrors(&MIRRORS, fetch_from(&mut tried, &responses))
            .expect_err("not-found is final");
        assert!(err.contains("No known catalog could be found"), "{err}");
        assert_eq!(tried, ["cds"]);
    }

    #[test]
    fn all_mirrors_down_reports_each() {
        let mut tried = Vec::new();
        let responses = [("cds", Ok(OUTAGE_HTML)), ("harvard", Err("timeout"))];
        let err = query_mirrors(&MIRRORS, fetch_from(&mut tried, &responses))
            .expect_err("nothing answered");
        assert!(err.contains("cds: response is an HTML page"), "{err}");
        assert!(err.contains("harvard: timeout"), "{err}");
    }

    #[test]
    fn main_id_prefixes() {
        let id = |s: &str| parse_main_id(&format!("Object {s}  ---  * ---  OID=@1\n"));
        assert_eq!(id("* alf UMi").as_deref(), Ok("alfUMi"));
        assert_eq!(id("*  48 Lib").as_deref(), Ok("48Lib"));
        assert_eq!(id("V* T CrB").as_deref(), Ok("TCrB"));
        assert_eq!(id("M  31").as_deref(), Ok("M31"));
    }
}
