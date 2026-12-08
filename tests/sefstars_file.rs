// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Ninth House Studios LLC

//! Runs the shipped-catalogue checks of `make-swe-stars`' file model under default
//! features: the prefix-order invariant (swisseph-rs/245) and stock SE3 name coverage
//! (swisseph-rs/243). The tests live in the included module.

#[expect(
    dead_code,
    reason = "the CLI entry points of the shared module are used by make-swe-stars only"
)]
#[path = "../src/bin/make_swe_stars/sefstars_file.rs"]
mod sefstars_file;
