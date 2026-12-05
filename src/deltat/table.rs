// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Ninth House Studios LLC

//! External delta-T table override — port of C `init_dt` (swephlib.c:3249–3293, oracle 255717a).
//!
//! C reads `swe_deltat.txt` (else `sedeltat.txt`) from the ephemeris path once per process, at
//! the first table lookup, writing `dt[year - 1620] = value` into its static table. The
//! stateless port parses the file once in [`Ephemeris::new`](crate::Ephemeris::new) into an
//! immutable [`DeltaTTable`] carried by
//! [`EphemerisConfig::delta_t_table`](crate::config::EphemerisConfig::delta_t_table).

use std::path::Path;
use std::sync::Arc;

use super::data::{DT, TABSIZ, TABSTART};

/// C `TABSIZ_SPACE`: room for 100 file-supplied years past the built-in table end.
pub const TABSIZ_SPACE: usize = TABSIZ + 100;

/// C `init_dt` scans for the table end starting at year 2001.
const SCAN_START: usize = (2001 - TABSTART) as usize;

/// File names C `init_dt` tries in the ephemeris path, in order.
pub const DELTAT_FILE_NAMES: [&str; 2] = ["swe_deltat.txt", "sedeltat.txt"];

/// The yearly delta-T table (seconds, 1 January of each year from 1620) used by the
/// tabulated/extrapolated delta-T branch. Its length is C's `tabsiz`, so the table end year
/// (`1620 + len - 1`) also moves the start of the future extrapolation.
#[derive(Debug, Clone, PartialEq)]
pub struct DeltaTTable {
    values: Arc<[f64]>,
}

impl DeltaTTable {
    /// Load `swe_deltat.txt` (else `sedeltat.txt`) from `dir`. `None` when neither file can be
    /// read — like C, a missing file is silent.
    pub fn load(dir: &Path) -> Option<Self> {
        DELTAT_FILE_NAMES
            .iter()
            .find_map(|name| std::fs::read(dir.join(name)).ok())
            .map(|bytes| Self::parse(&bytes))
    }

    /// Apply a delta-T file's contents over the built-in table, exactly as C `init_dt`.
    ///
    /// Each line is `year value`; lines whose first non-blank character is `#` or a newline
    /// are skipped. The year is C `atoi` of the line; the value is C `atof` of the text four
    /// bytes past the first non-blank character (C's fixed `sp += 4`). Years whose index falls
    /// outside `0..TABSIZ_SPACE` are ignored (C silently skips the upper overflow; a negative
    /// index is an out-of-bounds write in C, so no C behaviour exists to match).
    ///
    /// The resulting table ends before the first zero entry at or after year 2001, so a file
    /// with a gap (or a zero value) truncates the table there.
    pub fn parse(contents: &[u8]) -> Self {
        let mut dt = [0.0_f64; TABSIZ_SPACE];
        dt[..TABSIZ].copy_from_slice(&DT);
        for line in contents.split_inclusive(|&b| b == b'\n') {
            apply_line(&mut dt, line);
        }
        let tabsiz = dt
            .iter()
            .enumerate()
            .skip(SCAN_START)
            .find(|&(_, &v)| v == 0.0)
            .map_or(TABSIZ_SPACE, |(i, _)| i);
        Self {
            values: dt.iter().copied().take(tabsiz).collect(),
        }
    }

    /// Yearly delta-T values in seconds, index 0 = 1620.
    pub fn values(&self) -> &[f64] {
        &self.values
    }
}

fn apply_line(dt: &mut [f64; TABSIZ_SPACE], line: &[u8]) {
    let start = line
        .iter()
        .position(|&b| b != b' ' && b != b'\t')
        .unwrap_or(line.len());
    if matches!(line.get(start), Some(b'#' | b'\n')) {
        return;
    }
    let tab_index = c_atoi(line) - i64::from(TABSTART);
    let Some(slot) = usize::try_from(tab_index)
        .ok()
        .and_then(|idx| dt.get_mut(idx))
    else {
        return;
    };
    let rest = line.get(start + 4..).unwrap_or(&[]);
    let value_start = rest
        .iter()
        .position(|&b| b != b' ' && b != b'\t')
        .unwrap_or(rest.len());
    *slot = c_atof(rest.get(value_start..).unwrap_or(&[]));
}

fn is_c_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r')
}

fn skip_c_space(s: &[u8]) -> &[u8] {
    let n = s.iter().take_while(|&&b| is_c_space(b)).count();
    s.get(n..).unwrap_or(&[])
}

/// C `atoi`: leading whitespace, optional sign, decimal digits; 0 when none. Saturates instead
/// of C's undefined overflow (any saturated year is out of table range anyway).
fn c_atoi(s: &[u8]) -> i64 {
    let s = skip_c_space(s);
    let (neg, digits) = match s.split_first() {
        Some((b'-', rest)) => (true, rest),
        Some((b'+', rest)) => (false, rest),
        _ => (false, s),
    };
    let mag = digits
        .iter()
        .take_while(|b| b.is_ascii_digit())
        .fold(0_i64, |acc, &b| {
            acc.saturating_mul(10).saturating_add(i64::from(b - b'0'))
        });
    if neg { -mag } else { mag }
}

/// C `atof` for decimal input: leading whitespace, then the longest
/// `[+-]?digits[.digits][(e|E)[+-]?digits]` prefix; 0 when there is no mantissa digit.
/// Rust's `f64` parse and glibc `strtod` are both correctly rounded, so the values agree
/// bit-for-bit. (Hex floats, `inf`, `nan` — not delta-T values — parse as 0 here.)
fn c_atof(s: &[u8]) -> f64 {
    let s = skip_c_space(s);
    let digits_from = |i: usize| {
        s.get(i..)
            .unwrap_or(&[])
            .iter()
            .take_while(|b| b.is_ascii_digit())
            .count()
    };
    let mut end = usize::from(matches!(s.first(), Some(b'+' | b'-')));
    let int_digits = digits_from(end);
    end += int_digits;
    let mut frac_digits = 0;
    if s.get(end) == Some(&b'.') {
        frac_digits = digits_from(end + 1);
        end += 1 + frac_digits;
    }
    if int_digits + frac_digits == 0 {
        return 0.0;
    }
    if matches!(s.get(end), Some(b'e' | b'E')) {
        let mut exp_end = end + 1;
        if matches!(s.get(exp_end), Some(b'+' | b'-')) {
            exp_end += 1;
        }
        let exp_digits = digits_from(exp_end);
        if exp_digits > 0 {
            end = exp_end + exp_digits;
        }
    }
    s.get(..end)
        .and_then(|t| std::str::from_utf8(t).ok())
        .and_then(|t| t.parse().ok())
        .unwrap_or(0.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn atoi_atof_match_c_prefix_semantics() {
        assert_eq!(c_atoi(b"  2023 69.2"), 2023);
        assert_eq!(c_atoi(b"-12x"), -12);
        assert_eq!(c_atoi(b"#2023"), 0);
        assert_eq!(c_atof(b"69.2039\n"), 69.2039);
        assert_eq!(c_atof(b".5"), 0.5);
        assert_eq!(c_atof(b"7.e1x"), 70.0);
        assert_eq!(c_atof(b"3e"), 3.0);
        assert_eq!(c_atof(b"abc"), 0.0);
        assert_eq!(c_atof(b"."), 0.0);
    }

    #[test]
    fn empty_file_is_builtin_table() {
        assert_eq!(DeltaTTable::parse(b"").values(), &DT[..]);
    }

    #[test]
    fn override_extend_and_gap() {
        let t = DeltaTTable::parse(
            b"# comment\n\n  \t\n 1620 130.5\n\t2034\t 70.1\n2035 70.4\n2037 71.0\n99999 1\n",
        );
        assert_eq!(t.values()[0], 130.5);
        // 2036 is missing: the table ends at 2035.
        assert_eq!(t.values().len(), 2035 - 1620 + 1);
        assert_eq!(t.values()[2034 - 1620], 70.1);
    }

    #[test]
    fn short_year_reads_value_at_fixed_offset() {
        // C `sp += 4` from the first non-blank char: "1620 5" → value text "5".
        let t = DeltaTTable::parse(b"1620 5\n");
        assert_eq!(t.values()[0], 5.0);
    }

    #[test]
    fn zero_in_scan_range_truncates() {
        let t = DeltaTTable::parse(b"2010 0\n");
        assert_eq!(t.values().len(), 2010 - 1620);
    }
}
