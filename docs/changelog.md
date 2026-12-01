# Changelog

## Unreleased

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
