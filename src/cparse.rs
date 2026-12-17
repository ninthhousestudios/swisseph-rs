// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Ninth House Studios LLC

//! C stdlib numeric prefix parsing (`atoi`, `atof`) for readers that must accept exactly what
//! the C library accepts: the `swe_deltat.txt` loader and swetest's argument parser. Also
//! `read_text_lossy`, for the text data files C reads as plain bytes.

use std::path::Path;

/// Read a text data file whose encoding C does not care about. Bytes that are not UTF-8 (a
/// Latin-1 name or comment) are replaced, so that such a file is not rejected as a whole.
pub(crate) fn read_text_lossy(path: &Path) -> std::io::Result<String> {
    let bytes = std::fs::read(path)?;
    Ok(String::from_utf8(bytes)
        .unwrap_or_else(|e| String::from_utf8_lossy(e.as_bytes()).into_owned()))
}

fn is_c_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r')
}

fn skip_c_space(s: &[u8]) -> &[u8] {
    let n = s.iter().take_while(|&&b| is_c_space(b)).count();
    s.get(n..).unwrap_or(&[])
}

/// C `atoi`: leading whitespace, optional sign, decimal digits; 0 when none. Saturates instead
/// of C's undefined overflow.
pub fn c_atoi(s: &[u8]) -> i64 {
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

/// C `atof` for decimal input (after C `isspace` whitespace): leading whitespace, then the longest
/// `[+-]?digits[.digits][(e|E)[+-]?digits]` prefix; 0 when there is no mantissa digit.
/// Rust's `f64` parse and glibc `strtod` are both correctly rounded, so the values agree
/// bit-for-bit. (Hex floats, `inf`, `nan` — not delta-T values — parse as 0 here.)
pub fn c_atof(s: &[u8]) -> f64 {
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
    fn signs_and_whitespace() {
        assert_eq!(c_atof(b" -1.5e2x"), -150.0);
        assert_eq!(c_atof(b"+2"), 2.0);
        assert_eq!(c_atoi(b"\t+7"), 7);
        assert_eq!(c_atoi(b""), 0);
    }
}
