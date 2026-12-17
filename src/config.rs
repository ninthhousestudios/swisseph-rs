// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Ninth House Studios LLC

//! Read-only ephemeris configuration types (`EphemerisConfig`, `TopoPosition`). Leaf module —
//! depends only on `flags`/`types`, so `calc`/`ayanamsa`/etc. can import config without cycling
//! back through `context`.

use std::path::PathBuf;

use crate::flags::SiderealBits;
use crate::types::{AstroModels, EphemerisSource, SiderealMode};

/// Geographic position for topocentric calculations. Replaces C's `swe_set_topo`.
#[derive(Debug, Clone, Copy)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct TopoPosition {
    /// Geographic longitude in degrees, east-positive.
    pub longitude: f64,
    /// Geographic latitude in degrees, north-positive.
    pub latitude: f64,
    /// Altitude above sea level in meters.
    pub altitude: f64,
}

/// Read-only configuration for an [`Ephemeris`](crate::Ephemeris) instance.
///
/// Replaces the stateful `swe_set_*` family of C functions with a single immutable struct.
/// `set_sidereal_mode` is implemented in `ayanamsa.rs`, next to the `AYANAMSA` table it resolves.
///
/// Construct it with struct-update syntax over the default —
/// `EphemerisConfig { ephe_path: Some(dir), ..Default::default() }` — rather than
/// listing every field: new fields may be added in minor releases, and only the
/// `..Default::default()` form keeps compiling when they are.
#[derive(Debug, Clone)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct EphemerisConfig {
    /// Which ephemeris backend to use. Replaces `swe_set_ephe_path` (Swiss/JPL)
    /// or the `SEFLG_MOSEPH` flag. Default: [`Moshier`](EphemerisSource::Moshier).
    pub ephemeris_source: EphemerisSource,
    /// Directory containing `.se1` ephemeris files. Required for `Swiss`/`Jpl` sources.
    /// Replaces `swe_set_ephe_path`.
    pub ephe_path: Option<PathBuf>,
    /// JPL DE filename (e.g. `"de441.eph"`). If `None`, uses the default in `ephe_path`.
    /// Replaces `swe_set_jpl_file`.
    pub jpl_filename: Option<String>,
    /// Sidereal mode for `SEFLG_SIDEREAL` calculations. Replaces `swe_set_sid_mode(mode, ...)`.
    pub sidereal_mode: Option<SiderealMode>,
    /// Reference epoch for user-defined sidereal mode (Julian Day, TT unless `sidereal_t0_is_ut`).
    pub sidereal_t0: f64,
    /// Initial ayanamsa value at `sidereal_t0`, degrees.
    pub sidereal_ayan_t0: f64,
    /// Sidereal projection modifier bits. See [`SiderealBits`].
    pub sidereal_bits: SiderealBits,
    /// If `true`, `sidereal_t0` is UT rather than TT.
    pub sidereal_t0_is_ut: bool,
    /// Observer position for `SEFLG_TOPOCTR`. Replaces `swe_set_topo`.
    pub topographic: Option<TopoPosition>,
    /// Astronomical model overrides. Replaces `swe_set_astro_models`.
    pub astro_models: AstroModels,
    /// Override tidal acceleration (arcsec/century^2). `None` = auto-derive from ephemeris.
    /// Replaces `swe_set_tid_acc`.
    pub tidal_acceleration: Option<f64>,
    /// User-defined Delta T value (days). When `Some`, bypasses all Delta T models.
    /// Replaces `swe_set_delta_t_userdef`.
    pub delta_t_userdef: Option<f64>,
    /// Yearly delta-T table overriding/extending the built-in one (C `swe_deltat.txt`).
    /// `None` = built-in table. [`Ephemeris::new`](crate::Ephemeris::new) fills a `None` from
    /// `ephe_path/swe_deltat.txt` (else `sedeltat.txt`) when present; a caller-supplied table
    /// is kept. Not serialized: it is re-read from `ephe_path` on construction.
    #[cfg_attr(feature = "serde", serde(skip))]
    pub delta_t_table: Option<crate::deltat::table::DeltaTTable>,
    /// MPC numbers of asteroids whose `.se1` files should be opened. Stateless design
    /// requires declaring which asteroids are needed upfront.
    pub asteroid_numbers: Vec<i32>,
    /// Raw planetary-moon/COB ids per `ephe/sat/plmolist.txt` (9401–9999;
    /// COB entries are 9n99). Both `Body::PlanetMoon(id)` calc AND
    /// `CalcFlags::CENTER_BODY` on Jupiter..Pluto (which resolves to the 9n99
    /// COB id) require the id listed here — stateless design, no lazy file opening.
    pub planet_moon_numbers: Vec<i32>,
    /// Transitional SE 2.10.04 semantics, see [`Se2Semantics`]. Not part of the stable API.
    #[doc(hidden)]
    #[cfg_attr(feature = "serde", serde(skip))]
    pub se2_semantics: Se2Semantics,
}

/// Transitional switches restoring SE 2.10.04 semantics for SE3 changes the port has adopted
/// (swisseph-rs/228 arc). The golden suites pinned to the 2.10.04 C oracle set them. Those pins
/// are permanent because SE3 has no Moshier, so the switches stay as test infrastructure.
/// All `false` = SE3. Not part of the stable API: no semver guarantee.
#[doc(hidden)]
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Se2Semantics {
    /// `SEFLG_HELCTR` forces `SEFLG_NOABERR` for every body: no aberration from the Sun's
    /// barycentric motion (SE3 §29.3 f, swisseph-rs/223). `false` together with
    /// [`Self::ephemeris_fallback`] is unsupported, see there.
    pub helctr_noaberr: bool,
    /// Fixed-star distance speed from the numerical speeds of deflection and aberration
    /// (rounding noise up to 100 % of the value) instead of the geometric radial velocity
    /// (SE3 §29.3 g, swisseph-rs/224).
    pub fixstar_numeric_dist_speed: bool,
    /// Small angles between two directions (eclipses, occultations, `pheno`, ECL_T0/SSY_PLANE
    /// sidereal houses) as `acos` of the dot product, with ~1 mas steps near 0, instead of
    /// `atan2` (SE3 §29.3 h, m, swisseph-rs/225).
    pub acos_angles: bool,
    /// The built-in delta-T table of SE 2.10.04, ending 2033 with the USNO 2022 predictions
    /// for 2026–2033 (and 69.2093 s for 2023.0), instead of SE3's table ending with the IERS
    /// value for 2027.0 (SE3 §29.3 j, swisseph-rs/226).
    pub deltat_table_2033: bool,
    /// SE 2.10.04 apparent speeds (swisseph-rs/229): the change-of-light-time part from a
    /// 1-day back-extrapolation instead of [`LT_SPEED_INTV`](crate::constants::LT_SPEED_INTV)
    /// (D1); the whole observer-velocity change during the light-time added to the aberrated
    /// speed instead of its part perpendicular to the line of sight (D2); no obliquity rate in
    /// ecliptic-of-date speeds (D3); and the precession speed from the rate of precession in
    /// longitude instead of the numerical rate of the full rotation (D13).
    pub apparent_speeds: bool,
    /// SE 2.10.04 Moon light-time on the Swiss/JPL backends (swisseph-rs/230): one pass with
    /// the distance at the un-retarded epoch, the Moon left at the rounded `t = teval - dt`, and
    /// the light-time state's speed taken unchanged; instead of a second pass with the distance
    /// from the observer to the Moon at `t - dt` (D4), the position moved from the rounded `t`
    /// to `teval - dt` (D5, also `calc_pctr` with the Moon as body), and the speed scaled by
    /// `1 - d(dt)/dt` (D6). Also the Earth at `t - dt` from the preceding file segment when a
    /// segment boundary lies in between (swisseph-rs/264), instead of the segment of `t` (D68).
    pub moon_light_time: bool,
    /// SE 2.10.04 `SEFLG_SPEED3` (swisseph-rs/231): the parabola's derivative at `t + dt`
    /// divided by the nominal `dt`, and a 0.1-day step for TrueNode/OscuApogee; instead of the
    /// central difference at `t` divided by the representable half step
    /// `((t + dt) - (t - dt)) / 2`, and `NODE_CALC_INTV` for the nodes (D8).
    pub speed3: bool,
    /// SE 2.10.04 topocentric observer (swisseph-rs/232): placed with mean sidereal time on the
    /// mean equator of date and no frame bias; instead of apparent sidereal time on the true
    /// equator rotated to the mean equator (D9), and the J2000→ICRS frame bias for DE403+
    /// ephemerides (D10).
    pub topo_observer: bool,
    /// SE 2.10.04 Earth ellipsoid (swisseph-rs/232): equatorial radius 6378136.6 m and flattening
    /// 1/298.25642, instead of WGS84 6378137.0 m and 1/298.257223563 (D11, heliacal `Ra` D46).
    pub earth_ellipsoid: bool,
    /// SE 2.10.04 nodes, apsides and mean lunar elements (swisseph-rs/233): one DE431-derived
    /// mean node/apogee correction table on a Gregorian grid instead of SE3's tables chosen by
    /// the ephemeris DE number (D24); in `nod_aps`, the mean perihelion/aphelion latitude speed
    /// left as an auxiliary position (D25), the J2000 obliquity for the ecliptic-to-equator
    /// step with `J2000` (D26), the frame bias applied twice to the osculating samples (D27),
    /// nutation kept with `J2000`/`SIDEREAL` (D28), the obliquity cache of a preceding
    /// `swe_calc` emulated by `nod_aps_after_calc` (D15), and with `SPEED` the Earth and Sun
    /// of the previous point's `t - dt` used for every point after the first (D63,
    /// swisseph-rs/261); no obliquity rate in the equatorial
    /// speed of the true node and osculating apogee (D29); and the interpolated apsides'
    /// light-time correction skipping x (D30).
    pub nodes_apsides: bool,
    /// SE 2.10.04 solar eclipses, occultations and lunar eclipse searches (swisseph-rs/234):
    /// the full lunar radius for the umbra (core shadow, type, `attr[1]`) instead of
    /// [`MOON_UMBRA_FACTOR`](crate::constants::MOON_UMBRA_FACTOR) (D32); `attr[8]` = `attr[0]`
    /// instead of the NASA fraction of the diameter (D33); the `eclipse_where` place from a
    /// second pass with a latitude-dependent scale instead of the shadow axis on the ellipsoid
    /// (D34); an Earth radius of 6378140 m in eclipse geometry (D35); the global maxima at the
    /// least angle between the limbs instead of the least shadow-axis distance (D36); only
    /// single-type `ifltype` masks normalised in the global searches (D37); the local
    /// occultation maximum at the least angle between the limbs (D38); the caller's
    /// `tret[5,6]` left in `eclipse_when_loc` (D39, a no-op in the stateless port); and the
    /// lunar eclipse maximum at the least angle between the limbs of the Sun and the Earth
    /// instead of the greatest `1 + cos` of the angle between their centres (D40).
    pub eclipses: bool,
    /// SE 2.10.04 Saturn magnitude in `pheno` (swisseph-rs/235): the ring tilt as the mean of
    /// the signed tilts to the Earth and the Sun, instead of 0 when the two lie on opposite
    /// sides of the ring plane (D41).
    pub saturn_ring_tilt: bool,
    /// SE 2.10.04 rise/set/transit (swisseph-rs/235): `rise_trans` takes the fast method up to
    /// 60° latitude (65° for the Sun) instead of 56° (63°) (D42); the meridian transit steps by
    /// `mdd / 361` with a fixed star's position kept from the start, instead of
    /// `mdd / (360.985647 - ra_speed)` with the star recomputed every iteration (D43).
    pub rise_trans: bool,
    /// SE 2.10.04 risings and settings in the heliacal functions (swisseph-rs/267): planets below
    /// 63° latitude with a fixed 34.5' refraction, no nutation and true positions, instead of
    /// always `rise_trans` with the `datm` atmosphere and apparent positions (D66).
    pub heliacal_fast_rise_set: bool,
    /// SE 2.10.04 built-in Galactic Centre record (swisseph-rs/237): "Gal. Center,SgrA*" with
    /// epoch `2000` (FK5) instead of `ICRS` (D49, 34 mas). Moves every `",SgrA*"` lookup,
    /// including the galactic-centre ayanamshas.
    pub builtin_sgra_fk5: bool,
    /// SE 2.10.04 UTC after the leap-second table (swisseph-rs/238): `utc_to_jd` and
    /// `jdet_to_utc` treat UTC as UT1 once `ΔT − nleap − 32.184 s ≥ 1 s` (from ~2030), instead
    /// of UTC = TAI − 37 s for every date after the last leap second (D23).
    pub utc_ut1_after_table: bool,
    /// SE 2.10.04 ephemeris fallbacks (swisseph-rs/248): a requested JPL file that is not loaded
    /// is replaced by the Swiss files, and a missing Swiss file or a date beyond the JPL/Swiss
    /// range by Moshier (planets, Moon, the Moon inside a planet calculation, TrueNode/OscuApogee,
    /// asteroids, fictitious bodies, planet moons), with `flags_used` naming the source used.
    /// Off (SE3, D52/D53), these are errors: `EphemerisNotAvailable` or `BeyondEphemerisLimits`,
    /// and Ceres..Vesta are limited to -7800..8400 (D56).
    /// Only the barycentric Sun keeps its JPL → Swiss retry when no JPL file is loaded
    /// (sweph.c `sweph_sbar`). An explicit [`EphemerisSource::Moshier`](crate::EphemerisSource)
    /// (or `CalcFlags::MOSEPH`) is unaffected.
    ///
    /// Unsupported combination: `ephemeris_fallback` with `helctr_noaberr == false`. `plaus_iflag`
    /// decides NOABERR for HELCTR from the source before the calculation, so a Swiss/JPL call
    /// that falls back to Moshier mid-calculation keeps the SE3 aberration flags while Moshier
    /// computes the 2.10.04 (unaberrated) frame (swisseph-rs/223). Set them together.
    pub ephemeris_fallback: bool,
}

impl Se2Semantics {
    /// The built-in yearly delta-T table (seconds, index 0 = 1620): [`crate::deltat::data::DT`],
    /// or under [`Self::deltat_table_2033`] SE 2.10.04's [`crate::deltat::data::DT_SE2`].
    pub(crate) fn deltat_table(self) -> &'static [f64] {
        if self.deltat_table_2033 {
            &crate::deltat::data::DT_SE2
        } else {
            &crate::deltat::data::DT
        }
    }

    /// Earth's equatorial radius in metres: [`EARTH_RADIUS`](crate::constants::EARTH_RADIUS)
    /// (WGS84), or under [`Self::earth_ellipsoid`] SE 2.10.04's
    /// [`EARTH_RADIUS_SE2`](crate::constants::EARTH_RADIUS_SE2).
    pub(crate) fn earth_radius(self) -> f64 {
        if self.earth_ellipsoid {
            crate::constants::EARTH_RADIUS_SE2
        } else {
            crate::constants::EARTH_RADIUS
        }
    }

    /// Earth's flattening: [`EARTH_OBLATENESS`](crate::constants::EARTH_OBLATENESS) (WGS84), or
    /// under [`Self::earth_ellipsoid`] SE 2.10.04's
    /// [`EARTH_OBLATENESS_SE2`](crate::constants::EARTH_OBLATENESS_SE2).
    pub(crate) fn earth_oblateness(self) -> f64 {
        if self.earth_ellipsoid {
            crate::constants::EARTH_OBLATENESS_SE2
        } else {
            crate::constants::EARTH_OBLATENESS
        }
    }

    /// Lunar radius factor for umbral quantities of solar eclipses and occultations:
    /// [`MOON_UMBRA_FACTOR`](crate::constants::MOON_UMBRA_FACTOR), or `1.0` under
    /// [`Self::eclipses`] (D32). Multiplying by `1.0` is exact, so the SE2 values stay bitwise.
    pub(crate) fn moon_umbra_factor(self) -> f64 {
        if self.eclipses {
            1.0
        } else {
            crate::constants::MOON_UMBRA_FACTOR
        }
    }

    /// Earth's radius in metres for eclipse geometry (C `DEARTH / 2`, `de`):
    /// [`Self::earth_radius`], or under [`Self::eclipses`] the 6378140 m of SE 2.10.04's
    /// swecl.c (D35).
    pub(crate) fn eclipse_earth_radius(self) -> f64 {
        if self.eclipses {
            crate::constants::EARTH_RADIUS_ECLIPSE_SE2
        } else {
            self.earth_radius()
        }
    }

    /// Angle between `x` and `y` in radians: [`crate::math::vec_angle`], or under
    /// [`Self::acos_angles`] SE 2.10.04's `acos(swi_dot_prod_unit(x, y))`.
    pub(crate) fn vec_angle(self, x: [f64; 3], y: [f64; 3]) -> f64 {
        if self.acos_angles {
            crate::math::dot_prod_unit(x, y).acos()
        } else {
            crate::math::vec_angle(x, y)
        }
    }
}

impl Default for EphemerisConfig {
    fn default() -> Self {
        Self {
            ephemeris_source: EphemerisSource::Moshier,
            ephe_path: None,
            jpl_filename: None,
            sidereal_mode: None,
            sidereal_t0: 0.0,
            sidereal_ayan_t0: 0.0,
            sidereal_bits: SiderealBits::empty(),
            sidereal_t0_is_ut: false,
            topographic: None,
            astro_models: AstroModels::default(),
            tidal_acceleration: None,
            delta_t_userdef: None,
            delta_t_table: None,
            asteroid_numbers: Vec::new(),
            planet_moon_numbers: Vec::new(),
            se2_semantics: Se2Semantics::default(),
        }
    }
}
