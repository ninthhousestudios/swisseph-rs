// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Ninth House Studios LLC

//! The two Swiss Ephemeris SE3 files that the C library (SE3 3.00,
//! `SE3_BUILTIN`) compiles in: `sepl_12.se3` (1200-1800 CE) and
//! `sepl_18.se3` (1800-2400 CE). Each holds the planets, the Moon and the main
//! asteroids of its 600-year block in the `.se1` binary layout.
//!
//! Byte-identical to C's `sepl_12.c` / `sepl_18.c` arrays. Used by
//! `swisseph-rs` with its `embedded-ephe` feature; a separate crate so the
//! main crate's download stays small when the feature is off.

/// `(file name, bytes)` of every embedded file, ascending by block.
pub static FILES: [(&str, &[u8]); 2] = [
    ("sepl_12.se3", include_bytes!("../data/sepl_12.se3")),
    ("sepl_18.se3", include_bytes!("../data/sepl_18.se3")),
];
