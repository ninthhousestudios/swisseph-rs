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

#[cfg(test)]
use super::data::DT;
use super::data::TABSTART;
use crate::cparse::{c_atof, c_atoi};

/// C `TABSIZ_SPACE - TABSIZ`: room for 100 file-supplied years past the built-in table end.
pub const TABSIZ_EXTRA: usize = 100;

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
    /// Load `swe_deltat.txt` (else `sedeltat.txt`) from `dir` over the built-in table `base`.
    /// `None` when neither file can be read — like C, a missing file is silent.
    pub fn load(dir: &Path, base: &[f64]) -> Option<Self> {
        DELTAT_FILE_NAMES
            .iter()
            .find_map(|name| std::fs::read(dir.join(name)).ok())
            .map(|bytes| Self::parse(&bytes, base))
    }

    /// Apply a delta-T file's contents over the built-in table `base` (yearly values from 1620),
    /// exactly as C `init_dt`.
    ///
    /// Each line is `year value`; lines whose first non-blank character is `#` or a newline
    /// are skipped. The year is C `atoi` of the line; the value is C `atof` of the text four
    /// bytes past the first non-blank character (C's fixed `sp += 4`). Years whose index falls
    /// outside `0..base.len() + TABSIZ_EXTRA` are ignored (C silently skips the upper overflow; a negative
    /// index is an out-of-bounds write in C, so no C behaviour exists to match).
    ///
    /// The resulting table ends before the first zero entry at or after year 2001, so a file
    /// with a gap (or a zero value) truncates the table there.
    pub fn parse(contents: &[u8], base: &[f64]) -> Self {
        let space = base.len() + TABSIZ_EXTRA;
        let mut dt = vec![0.0_f64; space];
        dt[..base.len()].copy_from_slice(base);
        for line in contents.split_inclusive(|&b| b == b'\n') {
            apply_line(&mut dt, line);
        }
        let tabsiz = dt
            .iter()
            .enumerate()
            .skip(SCAN_START)
            .find(|&(_, &v)| v == 0.0)
            .map_or(space, |(i, _)| i);
        dt.truncate(tabsiz);
        Self { values: dt.into() }
    }

    /// Yearly delta-T values in seconds, index 0 = 1620.
    pub fn values(&self) -> &[f64] {
        &self.values
    }
}

fn apply_line(dt: &mut [f64], line: &[u8]) {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_file_is_builtin_table() {
        assert_eq!(DeltaTTable::parse(b"", &DT).values(), &DT[..]);
    }

    #[test]
    fn override_extend_and_gap() {
        let t = DeltaTTable::parse(
            b"# comment\n\n  \t\n 1620 130.5\n\t2028\t 70.1\n2029 70.4\n2031 71.0\n99999 1\n",
            &DT,
        );
        assert_eq!(t.values()[0], 130.5);
        // 2030 is missing: the table ends at 2029.
        assert_eq!(t.values().len(), 2029 - 1620 + 1);
        assert_eq!(t.values()[2028 - 1620], 70.1);
    }

    #[test]
    fn short_year_reads_value_at_fixed_offset() {
        // C `sp += 4` from the first non-blank char: "1620 5" → value text "5".
        let t = DeltaTTable::parse(b"1620 5\n", &DT);
        assert_eq!(t.values()[0], 5.0);
    }

    #[test]
    fn zero_in_scan_range_truncates() {
        let t = DeltaTTable::parse(b"2010 0\n", &DT);
        assert_eq!(t.values().len(), 2010 - 1620);
    }
}
