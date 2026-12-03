//! Library errors that swetest drops to keep stdout matching C are reported on
//! stderr instead, so a library failure can't look like a CLI formatting diff.
//!
//! Where C prints nothing or zeros after a failed call, swetest has to do the
//! same on stdout. But a silent `if let Ok(..)` there makes a real library bug
//! (e.g. `nod_aps` erroring where C computes, swisseph-rs/210) look like a blank
//! column. Every such discard goes through [`LibResult::lib_ok`] or [`report`].
//! stdout stays byte-comparable with C, and stderr names the failing call.
//!
//! Not for errors C reports itself: those keep their C-style stdout rendering
//! (see `serr.rs`). Not for intentional probes where an error is the expected
//! answer (missing asteroid files in `astpos.rs`).

use std::fmt;

/// Report a discarded library error on stderr.
pub(crate) fn report(call: fmt::Arguments<'_>, e: &swisseph::Error) {
    eprintln!("swetest: library error in {call}: {e}");
}

pub(crate) trait LibResult<T> {
    /// `Ok(v)` -> `Some(v)`; `Err(e)` -> [`report`] and `None`.
    fn lib_ok(self, call: fmt::Arguments<'_>) -> Option<T>;

    /// [`lib_ok`](Self::lib_ok), except `Error::InvalidBody` goes unreported:
    /// for calls whose body contract rejects whole classes the same way C
    /// does (nod_aps: node/apsis points, swecl.c:5138; orbital elements:
    /// Sun/nodes/apsides, swecl.c:5783). swetest requests them for every listed
    /// body, so reporting them would bury the real failures in noise.
    fn lib_ok_or_rejected(self, call: fmt::Arguments<'_>) -> Option<T>;
}

impl<T> LibResult<T> for Result<T, swisseph::Error> {
    fn lib_ok(self, call: fmt::Arguments<'_>) -> Option<T> {
        self.inspect_err(|e| report(call, e)).ok()
    }

    fn lib_ok_or_rejected(self, call: fmt::Arguments<'_>) -> Option<T> {
        self.inspect_err(|e| {
            if !matches!(e, swisseph::Error::InvalidBody(_)) {
                report(call, e);
            }
        })
        .ok()
    }
}
