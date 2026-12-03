# Changelog

## Unreleased

### Changed — no extrapolation past `.se1` coverage (swisseph-rs/42)

A light-time epoch up to 0.3 days past an installed file's coverage no longer reads that file. As in
C, it falls back to Moshier inside the Moshier window and errors outside it. A `SPEED3` stencil
straddling such an edge mixes backends exactly as C does (each sample falls back on its own, and
`flags_used` is the centre sample's); `tests/golden/speed3_edge.rs` pins this against C.

### Changed — partial `.se1` file sets fall back per file (swisseph-rs/206)

`Ephemeris::new` with `EphemerisSource::Swiss` no longer fails when `sepl_*.se1` or `semo_*.se1`
(or both) are missing from `ephe_path`; only the directory itself must exist. As in C, the fallback
happens per file at calc time, and `flags_used` reports it:

- planet files only: Sun/planets/Earth/Moon stay Swiss (`SWIEPH`), with the Moshier Moon standing in
  for the missing Moon file (previously every body was Moshier, e.g. the Sun ~5 mas off). The
  osculating node/apogee fall back to Moshier.
- Moon files only: bodies needing the planet file fall back to Moshier; the osculating node/apogee
  stay Swiss.
- no files: the `Ephemeris` constructs and computes Moshier (callers previously had to build a
  Moshier config). `BARYCTR` with no ephemeris bit is then a Swiss request that falls back
  (Moshier's heliocentric frame, as C), not the barycentric-Moshier error.

Bodies that read no file (mean node/apogee, interpolated apsides, `EclipticNutation`, geocentric
Earth, heliocentric Sun) keep the requested ephemeris bit in `flags_used` when the requested files
are absent.

`flags_used` now keeps `SPEED3` when the caller requested `SPEED3` without `SPEED` (C's retflag).

### Changed — house cusp speeds follow C 2.10.04 (swisseph-rs/163)

Every house system now returns closed-form cusp speeds (`d(cusp)/d(armc) · ARMCS`, obliquity and
Sunshine's Sun declination held fixed), bit-for-bit with C 2.10.04. Callers that read
`HouseResult::cusp_speeds` / `ascmc_speeds` will see different values:

- **Speeds differ for 9+ systems** (I/i, L, Q, S, X, M, F, B, Y, U, and P/G/K slightly): they were
  finite differences, stale Ascendant/MC values, or zero.
- **Porphyry** cusps 11/12 (and 5/6) now move at `mc_speed + …`, not `ac_speed + …`.
- **Whole Sign (`W`) and 0° Aries (`N`) cusp speeds are 0** (tropical and traditional sidereal;
  see below for ECL_T0/SSY_PLANE). Anything that divides by a cusp speed must handle zero.
- **Sidereal speeds differ from tropical**: traditional modes subtract the ayanamsa rate
  (≈ 4e-5 °/day for Fagan/Bradley) from every cusp and ascmc point except armc; ECL_T0 and
  SSY_PLANE add the motion of the auxiliary frame. `W`/`N` cusp speeds stay 0 in the traditional
  modes; under ECL_T0/SSY_PLANE only `N` is 0 — `W` cusps are computed in the auxiliary frame,
  not pinned to sidereal sign boundaries, and move at −d(dvpxe)/dt.
- **`SEFLG_RADIANS` scales speeds** by `DEGTORAD` along with the positions (previously degrees/day
  beside radian positions).
- Near the ecliptic–horizon tangency speeds are now the true analytic derivative; the
  `MAX_PLAUSIBLE_HOUSE_SPEED` (30000 °/day) cap from swisseph-rs/160 is removed, so large but
  genuine rates (e.g. ~15000 °/day at lat 66.0°, ARMC 270°) are returned as computed.

### Changed — `houses` / `houses_ex` return no speeds (swisseph-rs/188)

`Ephemeris::houses` and `Ephemeris::houses_ex` now match C's `swe_houses` / `swe_houses_ex`
(NULL speed arrays): `HouseResult::cusp_speeds` and `ascmc_speeds` are all 0. Read speeds from
`houses_ex2`. Positions are unchanged, bit-for-bit. Under traditional `SEFLG_SIDEREAL` modes this
skips the two extra ayanamsa evaluations at `tjde ± 0.1` that the speed path uses for the ayanamsa
rate. For star-based ayanamsas that is the dominant cost: Placidus with True Citra drops from
~65 to ~26 µs per call (release build), and Lahiri from ~15 to ~9.5 µs.

### Fixed — house positions (C 2.10.04)

- APC (`Y`) cusps within 1e-10° of the equator (C replaced a 0/0 round trip).
- Sunshine Makransky (`i`): southern charts at exactly `w = 90°/270°`, `w = 180°`, and a cusp of
  exactly 360° is now 0°.
- Gauquelin (`G`) falling back to Porphyry returns 0 for cusps 13–36 instead of partial sector data.
- ECL_T0 / SSY_PLANE sidereal cusps and points subtract `dvpxe`, `ayan_t0` (and `x00`) one at a
  time as C does, instead of a pre-summed shift that could differ from C in the last bit.
- Horizon (`H`): the special points (vertex, co-ascendants, polar ascendant) use C's
  round-tripped latitude/ARMC, matching C at latitudes within 1e-10° of the equator.

### API

- `houses::sidereal_houses_trad` takes an extra `ayanamsa_rate: f64` (deg/day; pass `0.0` for the
  old behaviour). `houses::sidereal_houses_ecl_t0` / `sidereal_houses_ssypl` take a `nonut: bool`
  after `tjde` (the caller's `SEFLG_NONUT`, used for the frame-speed samples).
