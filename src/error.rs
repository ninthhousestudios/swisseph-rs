// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Ninth House Studios LLC

//! Error types for the Swiss Ephemeris calculation pipeline.

use std::fmt;
use std::path::PathBuf;

use crate::flags::CalcFlags;
use crate::types::{Body, EphemerisSource, SiderealMode};

/// Errors returned by ephemeris calculations and configuration validation.
///
/// Marked `#[non_exhaustive]`: new variants may be added in minor releases, so
/// downstream matches need a wildcard arm.
#[derive(Debug)]
#[non_exhaustive]
pub enum Error {
    /// A raw integer body ID has no corresponding [`Body`] variant.
    InvalidBody(i32),
    /// The requested [`CalcFlags`] combination is not supported for the given operation.
    UnsupportedFlags(CalcFlags),
    /// The byte value does not map to a known [`HouseSystem`](crate::types::HouseSystem).
    InvalidHouseSystem(u8),
    /// The integer does not map to a known [`SiderealMode`].
    InvalidSiderealMode(i32),
    /// The integer does not map to a known [`CalendarType`](crate::types::CalendarType).
    InvalidCalendarType(i32),
    /// The integer does not map to a known [`DeltaTModel`](crate::types::DeltaTModel).
    InvalidDeltaTModel(i32),
    /// The integer does not map to a known [`PrecessionModel`](crate::types::PrecessionModel).
    InvalidPrecessionModel(i32),
    /// The year/month/day combination is not a valid calendar date.
    InvalidDate {
        /// Calendar year.
        year: i32,
        /// Calendar month (1-12).
        month: i32,
        /// Day of month (fractional, may include a time-of-day component).
        day: f64,
    },
    /// The requested body is not available from the configured ephemeris source.
    EphemerisNotAvailable {
        /// The body that was requested.
        body: Body,
        /// The ephemeris source it was requested from.
        source: EphemerisSource,
    },
    /// No loaded ephemeris data covers the Julian Day (TT).
    ///
    /// For the Swiss Ephemeris files, `start..end` spans every loaded file that
    /// carries the body. `jd_tt` may lie inside it: files can leave gaps, and a
    /// file is chosen by the 600-year block its name covers, so the few days a
    /// file holds before its block do not serve a date whose block has no file.
    /// The range is `[0, 0]` when no loaded file carries the body.
    BeyondEphemerisLimits {
        /// The requested Julian Day, TT.
        jd_tt: f64,
        /// Start of the available range (Julian Day, TT).
        start: f64,
        /// End of the available range (Julian Day, TT).
        end: f64,
    },
    /// An ephemeris data file could not be found at the expected path.
    FileNotFound(PathBuf),
    /// An ephemeris data file is malformed or has an unexpected binary layout.
    FileFormat(String),
    /// The body is circumpolar at the given geographic latitude (never rises or never sets).
    CircumpolarBody,
    /// The hour/minute/second combination is not a valid time of day.
    InvalidTime {
        /// Hour of day (0-23).
        hour: i32,
        /// Minute of hour (0-59).
        minute: i32,
        /// Second of minute (fractional; may be up to 61 to allow for leap seconds).
        second: f64,
    },
    /// A leap second was requested on a date that has none in the IERS table.
    InvalidLeapSecond {
        /// Calendar year.
        year: i32,
        /// Calendar month (1-12).
        month: i32,
        /// Day of month.
        day: i32,
    },
    /// The ephemeris backend is compiled out or not yet implemented.
    UnsupportedEphemeris(EphemerisSource),
    /// The sidereal mode requires fixed-star data that is not yet available.
    SiderealModeRequiresFixedStars(SiderealMode),
    /// An iterative search (e.g. a crossing refinement) failed to converge.
    NoConvergence,
    /// A catch-all for error messages ported from C's string-buffer error reporting.
    CError(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidBody(id) => write!(f, "invalid body ID: {id}"),
            Self::UnsupportedFlags(flags) => write!(f, "unsupported flags: {flags:?}"),
            Self::InvalidHouseSystem(c) => write!(f, "invalid house system: '{}'", *c as char),
            Self::InvalidSiderealMode(id) => write!(f, "invalid sidereal mode: {id}"),
            Self::InvalidCalendarType(id) => write!(f, "invalid calendar type: {id}"),
            Self::InvalidDeltaTModel(id) => write!(f, "invalid delta-T model: {id}"),
            Self::InvalidPrecessionModel(id) => write!(f, "invalid precession model: {id}"),
            Self::InvalidDate { year, month, day } => {
                write!(f, "invalid date: {year}-{month}-{day}")
            }
            Self::EphemerisNotAvailable { body, source } => {
                write!(f, "ephemeris not available for {body:?} from {source:?}")
            }
            Self::BeyondEphemerisLimits { jd_tt, start, end } => {
                if start >= end {
                    write!(f, "no ephemeris data for JD {jd_tt}")
                } else if jd_tt < start || jd_tt > end {
                    write!(f, "JD {jd_tt} outside ephemeris range [{start}, {end}]")
                } else {
                    write!(
                        f,
                        "no ephemeris file serves JD {jd_tt} (loaded files span [{start}, {end}])"
                    )
                }
            }
            Self::FileNotFound(path) => write!(f, "file not found: {}", path.display()),
            Self::FileFormat(msg) => write!(f, "file format error: {msg}"),
            Self::CircumpolarBody => write!(f, "body is circumpolar (no rise/set)"),
            Self::InvalidTime {
                hour,
                minute,
                second,
            } => {
                write!(f, "invalid time: {hour}:{minute}:{second}")
            }
            Self::InvalidLeapSecond { year, month, day } => {
                write!(f, "no leap second on {year}-{month:02}-{day:02}")
            }
            Self::UnsupportedEphemeris(source) => {
                write!(f, "ephemeris source {source:?} is not yet supported")
            }
            Self::SiderealModeRequiresFixedStars(mode) => {
                write!(
                    f,
                    "sidereal mode {mode:?} requires the fixed-star subsystem (not yet implemented)"
                )
            }
            Self::NoConvergence => write!(f, "iterative search failed to converge"),
            Self::CError(msg) => write!(f, "{msg}"),
        }
    }
}

impl std::error::Error for Error {}

/// Field-less mirror of [`Error`]'s variants, one-to-one.
///
/// [`Error`] is `#[non_exhaustive]`, so crates outside this one cannot match it
/// exhaustively. [`Error::kind`] matches it exhaustively *here*, so adding an
/// `Error` variant fails to compile until it gets a kind; `ErrorKind` itself is
/// exhaustive, so adding a kind fails to compile in every downstream exhaustive
/// match (e.g. the FFI error-code table) until it is mapped there too.
/// Not part of the stable API.
#[doc(hidden)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ErrorKind {
    InvalidBody,
    UnsupportedFlags,
    InvalidHouseSystem,
    InvalidSiderealMode,
    InvalidCalendarType,
    InvalidDeltaTModel,
    InvalidPrecessionModel,
    InvalidDate,
    EphemerisNotAvailable,
    BeyondEphemerisLimits,
    FileNotFound,
    FileFormat,
    CircumpolarBody,
    InvalidTime,
    InvalidLeapSecond,
    UnsupportedEphemeris,
    SiderealModeRequiresFixedStars,
    NoConvergence,
    CError,
}

impl Error {
    /// The variant of this error as a field-less [`ErrorKind`]. Not part of the stable API.
    #[doc(hidden)]
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::InvalidBody(_) => ErrorKind::InvalidBody,
            Self::UnsupportedFlags(_) => ErrorKind::UnsupportedFlags,
            Self::InvalidHouseSystem(_) => ErrorKind::InvalidHouseSystem,
            Self::InvalidSiderealMode(_) => ErrorKind::InvalidSiderealMode,
            Self::InvalidCalendarType(_) => ErrorKind::InvalidCalendarType,
            Self::InvalidDeltaTModel(_) => ErrorKind::InvalidDeltaTModel,
            Self::InvalidPrecessionModel(_) => ErrorKind::InvalidPrecessionModel,
            Self::InvalidDate { .. } => ErrorKind::InvalidDate,
            Self::EphemerisNotAvailable { .. } => ErrorKind::EphemerisNotAvailable,
            Self::BeyondEphemerisLimits { .. } => ErrorKind::BeyondEphemerisLimits,
            Self::FileNotFound(_) => ErrorKind::FileNotFound,
            Self::FileFormat(_) => ErrorKind::FileFormat,
            Self::CircumpolarBody => ErrorKind::CircumpolarBody,
            Self::InvalidTime { .. } => ErrorKind::InvalidTime,
            Self::InvalidLeapSecond { .. } => ErrorKind::InvalidLeapSecond,
            Self::UnsupportedEphemeris(_) => ErrorKind::UnsupportedEphemeris,
            Self::SiderealModeRequiresFixedStars(_) => ErrorKind::SiderealModeRequiresFixedStars,
            Self::NoConvergence => ErrorKind::NoConvergence,
            Self::CError(_) => ErrorKind::CError,
        }
    }
}
