// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Ninth House Studios LLC

//! Offline sefstars.txt maintenance shared by `make-swe-stars` and `tests/sefstars_file.rs`.
//! Std-only so the integration test can include it via `#[path]` without the `star-tools`
//! feature.

use std::collections::HashSet;
use std::fs;

// ---------------------------------------------------------------------------
// Offline file maintenance: prefix-order invariant and stock-name merge.
//
// C's legacy swe_fixstar (used internally by swe_rise_trans, calc_mer_trans,
// occultations, heliacal and the true-star ayanamsas) scans the file linearly
// and returns the FIRST line whose space-stripped, lowercased name starts with
// the search string. swe_fixstar2 and Rust are exact-match. The two agree on
// every exact name iff no name is a strict prefix of a name on an earlier line
// of a different star (swisseph-rs/245).
// ---------------------------------------------------------------------------

/// Search key of a star name: spaces stripped, lowercased (C fixstar_format_search_name).
fn name_key(name: &str) -> String {
    name.chars()
        .filter(|c| *c != ' ')
        .collect::<String>()
        .to_lowercase()
}

fn is_data_line(line: &str) -> bool {
    let t = line.trim();
    !t.is_empty() && !t.starts_with('#')
}

/// Name and Bayer fields of a data line, trimmed.
fn name_and_bayer(line: &str) -> (&str, &str) {
    let mut fields = line.split(',');
    let name = fields.next().unwrap_or("").trim();
    let bayer = fields.next().unwrap_or("").trim();
    (name, bayer)
}

/// One star's run of consecutive same-Bayer data lines, with the comment lines
/// that precede it. Moving a unit moves its comments with it.
struct Unit {
    lines: Vec<String>,
    bayer: String,
}

impl Unit {
    fn data_lines(&self) -> impl Iterator<Item = &str> {
        self.lines
            .iter()
            .map(String::as_str)
            .filter(|l| is_data_line(l))
    }

    /// Whether two units describe the same physical star: same Bayer key, or records
    /// within [`MATCH_TOLERANCE_ARCSEC`] (duplicate records under another key, e.g.
    /// `gamLeo`/`gam01Leo`, `nuVir`/`nu.Vir`).
    fn same_star(&self, other: &Unit) -> bool {
        if self.bayer == other.bayer {
            return true;
        }
        let pos = |u: &Unit| u.data_lines().next().and_then(line_position);
        matches!((pos(self), pos(other)), (Some(a), Some(b)) if separation_arcsec(a, b) <= MATCH_TOLERANCE_ARCSEC)
    }

    fn name_keys(&self) -> Vec<String> {
        self.data_lines()
            .map(|l| name_key(name_and_bayer(l).0))
            .filter(|k| !k.is_empty())
            .collect()
    }
}

struct SefFile {
    prologue: Vec<String>,
    units: Vec<Unit>,
    epilogue: Vec<String>,
}

impl SefFile {
    fn parse(content: &str) -> SefFile {
        let mut prologue = Vec::new();
        let mut units: Vec<Unit> = Vec::new();
        let mut pending: Vec<String> = Vec::new();
        for line in content.lines() {
            if !is_data_line(line) {
                pending.push(line.to_owned());
                continue;
            }
            let bayer = name_and_bayer(line).1;
            match units.last_mut() {
                Some(unit) if unit.bayer == bayer => {
                    unit.lines.append(&mut pending);
                    unit.lines.push(line.to_owned());
                }
                last => {
                    if last.is_none() {
                        // The file header stays put; only the `#0#` star header lines
                        // directly above the first record belong to the first unit.
                        let split = pending
                            .iter()
                            .rposition(|l| !l.starts_with("#0#"))
                            .map_or(0, |i| i + 1);
                        prologue = pending.drain(..split).collect();
                    }
                    let mut lines = std::mem::take(&mut pending);
                    lines.push(line.to_owned());
                    units.push(Unit {
                        lines,
                        bayer: bayer.to_owned(),
                    });
                }
            }
        }
        SefFile {
            prologue,
            units,
            epilogue: pending,
        }
    }

    fn render(&self) -> String {
        let mut out = String::new();
        let all = self
            .prologue
            .iter()
            .chain(self.units.iter().flat_map(|u| u.lines.iter()))
            .chain(self.epilogue.iter());
        for line in all {
            out.push_str(line);
            out.push('\n');
        }
        out
    }

    /// Every name that is a strict prefix of a name of an earlier unit of a different
    /// star, with the first such earlier unit.
    fn violations(&self) -> Vec<Violation> {
        // Every (key, unit) sorted by key: the names a key is a prefix of form one
        // contiguous run starting at the key itself.
        let mut index: Vec<(String, usize)> = self
            .units
            .iter()
            .enumerate()
            .flat_map(|(u, unit)| unit.name_keys().into_iter().map(move |k| (k, u)))
            .collect();
        index.sort();
        let mut out = Vec::new();
        for (i, (short, later)) in index.iter().enumerate() {
            // Only a key's first occurrence matters: both lookups return the first of
            // exact duplicates, so a later duplicate is unreachable by either.
            if i > 0 && index[i - 1].0 == *short {
                continue;
            }
            let start = index.partition_point(|(k, _)| k.as_str() < short.as_str());
            let hit = index[start..]
                .iter()
                .take_while(|(k, _)| k.starts_with(short.as_str()))
                .filter(|(long, earlier)| {
                    long.len() > short.len()
                        && earlier < later
                        && !self.units[*earlier].same_star(&self.units[*later])
                })
                .min_by_key(|(_, earlier)| *earlier);
            if let Some((long, earlier)) = hit {
                out.push(Violation {
                    later: *later,
                    earlier: *earlier,
                    short: short.clone(),
                    long: long.clone(),
                });
            }
        }
        out.sort_by_key(|v| (v.later, v.earlier));
        out
    }

    /// Move the later unit of each violation to just before the earlier one until none
    /// remain. Moving a unit earlier never breaks its own names; it can expose units it
    /// jumped over, which later passes fix. A cycle (two stars each owning a prefix of the
    /// other's name) has no valid order and is reported.
    fn fix_order(&mut self) -> Result<Vec<String>, String> {
        let mut moves = Vec::new();
        let limit = self.units.len() * 2;
        while let Some(v) = self.violations().into_iter().next() {
            if moves.len() >= limit {
                return Err(format!(
                    "prefix order did not converge; last: '{}' ({}) vs '{}' ({})",
                    v.short, self.units[v.later].bayer, v.long, self.units[v.earlier].bayer
                ));
            }
            moves.push(format!(
                "moved {} before {} ('{}' is a prefix of '{}')",
                self.units[v.later].bayer, self.units[v.earlier].bayer, v.short, v.long
            ));
            let unit = self.units.remove(v.later);
            self.units.insert(v.earlier, unit);
        }
        Ok(moves)
    }
}

struct Violation {
    later: usize,
    earlier: usize,
    short: String,
    long: String,
}

pub fn run_check_order(path: &str) -> i32 {
    let content = match fs::read_to_string(path) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("Error reading '{path}': {e}");
            return 2;
        }
    };
    let file = SefFile::parse(&content);
    let violations = file.violations();
    for v in &violations {
        println!(
            "'{}' ({}) is a prefix of earlier '{}' ({})",
            v.short, file.units[v.later].bayer, v.long, file.units[v.earlier].bayer
        );
    }
    println!("{} prefix-order violation(s) in {path}", violations.len());
    i32::from(!violations.is_empty())
}

/// Stock 2-letter Greek prefixes to the 3-letter SIMBAD style used in our file.
fn stock_greek(abbr: &str) -> Option<&'static str> {
    Some(match abbr {
        "al" => "alf",
        "be" => "bet",
        "ga" => "gam",
        "de" => "del",
        "ep" => "eps",
        "ze" => "zet",
        "et" => "eta",
        "th" => "tet",
        "io" => "iot",
        "ka" => "kap",
        "la" => "lam",
        "mu" => "mu.",
        "nu" => "nu.",
        "xi" => "ksi",
        "om" => "omi",
        "pi" => "pi.",
        "rh" => "rho",
        "si" => "sig",
        "ta" => "tau",
        "up" => "ups",
        "ph" => "phi",
        "ch" => "chi",
        "ps" => "psi",
        _ => return None,
    })
}

/// Our Bayer key for a stock one: `alUMi` → `alfUMi`, `ga-1And` → `gam01And`.
/// Keys without a 2-letter Greek prefix pass through unchanged (Flamsteed, catalogue ids).
fn map_stock_bayer(stock: &str) -> String {
    let (Some(greek), Some(rest)) = (stock.get(..2), stock.get(2..)) else {
        return stock.to_owned();
    };
    let Some(ours) = stock_greek(greek) else {
        return stock.to_owned();
    };
    let (component, constellation) = match rest.strip_prefix('-') {
        Some(r) => {
            let end = r.find(|c: char| !c.is_ascii_digit()).unwrap_or(r.len());
            (&r[..end], &r[end..])
        }
        None => ("", rest),
    };
    if !constellation.starts_with(|c: char| c.is_ascii_uppercase()) {
        return stock.to_owned();
    }
    match component.parse::<u32>() {
        Ok(n) => format!("{ours}{n:02}{constellation}"),
        Err(_) => format!("{ours}{constellation}"),
    }
}

/// ICRS/J2000 position (RA, Dec) in degrees from a data line, for sanity-checking a mapping.
fn line_position(line: &str) -> Option<(f64, f64)> {
    let f: Vec<&str> = line.split(',').map(str::trim).collect();
    let num = |i: usize| f.get(i).and_then(|s| s.parse::<f64>().ok());
    let ra = (num(3)? + num(4)? / 60.0 + num(5)? / 3600.0) * 15.0;
    let dec_abs = num(6)?.abs() + num(7)? / 60.0 + num(8)? / 3600.0;
    let dec = if f[6].starts_with('-') {
        -dec_abs
    } else {
        dec_abs
    };
    Some((ra, dec))
}

/// Angular separation in arcseconds (small-angle, adequate for a match check).
fn separation_arcsec(a: (f64, f64), b: (f64, f64)) -> f64 {
    let dra = (a.0 - b.0) * a.1.to_radians().cos();
    let dde = a.1 - b.1;
    (dra * dra + dde * dde).sqrt() * 3600.0
}

/// Records this close are one star: a mapped stock star must sit within it of our
/// record, and prefix order ignores pairs of records this close.
const MATCH_TOLERANCE_ARCSEC: f64 = 60.0;

pub fn run_merge(stock_path: Option<&str>, target: &str, dry_run: bool) -> i32 {
    let content = match fs::read_to_string(target) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("Error reading '{target}': {e}");
            return 2;
        }
    };
    let mut file = SefFile::parse(&content);

    if let Some(stock_path) = stock_path {
        let stock = match fs::read_to_string(stock_path) {
            Ok(c) => c,
            Err(e) => {
                eprintln!("Error reading '{stock_path}': {e}");
                return 2;
            }
        };
        merge_stock_names(&mut file, &stock);
    }

    match file.fix_order() {
        Ok(moves) => {
            for m in &moves {
                eprintln!("  {m}");
            }
            eprintln!("{} unit move(s) for prefix order", moves.len());
        }
        Err(e) => {
            eprintln!("Error: {e}");
            return 1;
        }
    }

    if dry_run {
        return 0;
    }
    if let Err(e) = fs::write(target, file.render()) {
        eprintln!("Error writing '{target}': {e}");
        return 2;
    }
    0
}

/// Insert one alias line per stock name missing from `file`, inside the block of the
/// star it maps to, carrying that block's astrometry. Reports what it could not place.
fn merge_stock_names(file: &mut SefFile, stock: &str) {
    let mut known: HashSet<String> = file.units.iter().flat_map(Unit::name_keys).collect();
    let mut added = 0usize;
    let mut unplaced: Vec<String> = Vec::new();

    for line in stock.lines().filter(|l| is_data_line(l)) {
        let (name, stock_bayer) = name_and_bayer(line);
        let key = name_key(name);
        if key.is_empty() || known.contains(&key) {
            continue;
        }
        let ours = map_stock_bayer(stock_bayer);
        // Exact Bayer first; case-insensitive as a fallback for stock typos (`80Uma`),
        // which the position check below guards against case-distinct stars (gSco/GSco).
        let found = file.units.iter().position(|u| u.bayer == ours).or_else(|| {
            file.units
                .iter()
                .position(|u| u.bayer.eq_ignore_ascii_case(&ours))
        });
        let Some(idx) = found else {
            unplaced.push(format!("{name} ({stock_bayer} -> {ours}: not in file)"));
            continue;
        };
        let unit = &mut file.units[idx];
        let first = unit
            .data_lines()
            .next()
            .expect("invariant: a unit holds at least one data line")
            .to_owned();
        if let (Some(a), Some(b)) = (line_position(line), line_position(&first)) {
            let sep = separation_arcsec(a, b);
            if sep > MATCH_TOLERANCE_ARCSEC {
                unplaced.push(format!(
                    "{name} ({stock_bayer} -> {ours}: positions differ by {sep:.0}\")"
                ));
                continue;
            }
        }
        let rest = first
            .split_once(',')
            .map(|(_, rest)| rest)
            .expect("invariant: a data line has a comma");
        unit.lines.push(format!("{name},{rest}"));
        known.insert(key);
        added += 1;
    }

    eprintln!("{added} stock name(s) added as aliases");
    for u in &unplaced {
        eprintln!("  not placed: {u}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn repo_file(rel: &str) -> std::path::PathBuf {
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join(rel)
    }

    #[test]
    fn stock_bayer_mapping() {
        assert_eq!(map_stock_bayer("alUMi"), "alfUMi");
        assert_eq!(map_stock_bayer("ga-1And"), "gam01And");
        assert_eq!(map_stock_bayer("mu-2Sco"), "mu.02Sco");
        assert_eq!(map_stock_bayer("xiAnd"), "ksiAnd");
        assert_eq!(map_stock_bayer("61Cyg"), "61Cyg");
        assert_eq!(map_stock_bayer("V2500 Oph"), "V2500 Oph");
        assert_eq!(map_stock_bayer("SgrA*"), "SgrA*");
    }

    #[test]
    fn fix_order_moves_short_name_first() {
        let text = "# header\n\
                    #0# siOct\n\
                    Polaris Australis,sigOct,ICRS,21,08,46.8,-88,57,23.4,25.75,4.98,11.9,11.61,5.42\n\
                    #0# alUMi\n\
                    Polaris,alfUMi,ICRS,02,31,49.1,+89,15,50.8,44.48,-11.85,-16.42,7.54,2.02\n";
        let mut file = SefFile::parse(text);
        assert_eq!(file.violations().len(), 1);
        let moves = file.fix_order().expect("orderable");
        assert_eq!(moves.len(), 1);
        assert!(file.violations().is_empty());
        let out = file.render();
        assert!(out.starts_with("# header\n#0# alUMi\nPolaris,"), "{out}");
    }

    #[test]
    fn exact_duplicates_are_not_violations() {
        let text = "Dabih,betCap,ICRS,20,21,0,-14,46,52,0,0,0,0,3\n\
                    Dabih,bet01Cap,ICRS,20,21,0,-14,46,52,0,0,0,0,3\n";
        assert!(SefFile::parse(text).violations().is_empty());
    }

    #[test]
    fn same_star_records_are_not_violations() {
        // Two records of Algieba under different keys, under a second of arc apart:
        // reordering them would only change which duplicate "Algieba" resolves to.
        let text = "Gamma Leonis 01,gam01Leo,ICRS,10,19,58.427,+19,50,28.53,0,0,0,0,1.98\n\
                    Algieba,gam01Leo,ICRS,10,19,58.427,+19,50,28.53,0,0,0,0,1.98\n\
                    Gamma Leonis,gamLeo,ICRS,10,19,58.35056,+19,50,29.3468,0,0,0,0,0\n\
                    Algieba,gamLeo,ICRS,10,19,58.35056,+19,50,29.3468,0,0,0,0,0\n";
        assert!(SefFile::parse(text).violations().is_empty());
    }

    /// swisseph-rs/245: legacy C swe_fixstar (first-prefix match) and exact-match
    /// fixstar2 resolve every name in the shipped file to the same star.
    #[test]
    fn shipped_sefstars_prefix_order() {
        let content =
            fs::read_to_string(repo_file("ephe/sefstars.txt")).expect("ephe/sefstars.txt");
        let file = SefFile::parse(&content);
        let msgs: Vec<String> = file
            .violations()
            .iter()
            .map(|v| format!("'{}' after '{}'", v.short, v.long))
            .collect();
        assert!(msgs.is_empty(), "prefix-order violations: {msgs:?}");
    }

    /// swisseph-rs/274: every designation is also a name (`alfVir,alfVir,...`), so a bare
    /// "alfVir" resolves like ",alfVir". Older copies of this catalogue lack that line.
    #[test]
    fn shipped_sefstars_designations_are_names() {
        let content =
            fs::read_to_string(repo_file("ephe/sefstars.txt")).expect("ephe/sefstars.txt");
        let records: Vec<_> = content
            .lines()
            .filter(|l| is_data_line(l))
            .map(name_and_bayer)
            .collect();
        let names: std::collections::HashSet<_> = records.iter().map(|r| r.0).collect();
        let missing: std::collections::BTreeSet<_> = records
            .iter()
            .map(|r| r.1)
            .filter(|b| !names.contains(b))
            .collect();
        assert!(
            missing.is_empty(),
            "designations without a name line: {missing:?}"
        );
    }

    /// ephe/ is untracked: the catalogue's master copy is `sefstars.txt` in the
    /// ephemeris-data repo. Edit it there and copy it here.
    #[test]
    fn shipped_sefstars_matches_master() {
        let master_path = repo_file("../ephemeris-data/sefstars.txt");
        let Ok(master) = fs::read(&master_path) else {
            eprintln!("skipping: {} not found", master_path.display());
            return;
        };
        let shipped = fs::read(repo_file("ephe/sefstars.txt")).expect("ephe/sefstars.txt");
        assert!(
            shipped == master,
            "ephe/sefstars.txt differs from {}: copy the master here",
            master_path.display()
        );
    }

    /// Stock SE3 names our file cannot carry: the star itself is absent from it.
    const STOCK_EXCLUSIONS: &[&str] = &["barnard'sstar", "pipirima"];

    /// swisseph-rs/243: every traditional name of the stock SE3 catalogue resolves
    /// on the shipped file.
    #[test]
    fn shipped_sefstars_covers_stock_names() {
        let stock_path = repo_file("../swisseph3/ephe/optional/sefstars.txt");
        let Ok(stock) = fs::read_to_string(&stock_path) else {
            eprintln!("skipping: {} not found", stock_path.display());
            return;
        };
        let catalog = swisseph::stars::load_catalog(Some(&repo_file("ephe")));
        let missing: Vec<&str> = stock
            .lines()
            .filter(|l| is_data_line(l))
            .map(|l| name_and_bayer(l).0)
            .filter(|n| !n.is_empty() && !STOCK_EXCLUSIONS.contains(&name_key(n).as_str()))
            .filter(|n| catalog.search(n).is_err())
            .collect();
        assert!(
            missing.is_empty(),
            "stock names not resolvable: {missing:?}"
        );
    }
}
