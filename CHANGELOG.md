# Changelog

## Unreleased

- **Breaking (SE3):** Swiss and JPL requests no longer fall back silently. With the default
  semantics, a requested `.se1`/`.se3` or JPL file that is missing, or a date outside the
  range the files cover, returns `Error::EphemerisNotAvailable` or
  `Error::BeyondEphemerisLimits`. Before, the port (like SE 2.10.04) computed with Moshier,
  or for a missing JPL file with the Swiss files, and reported it only in
  `CalcResult::flags_used`. This applies to planets, the Moon (including the Moon inside a
  planet calculation), TrueNode/OscuApogee, asteroids, fictitious bodies and planetary moons,
  in `calc`, `calc_pctr`, `nod_aps` and `fixstar2`, and to everything built on them. The one
  exception, as in C SE3: the barycentric Sun (`BARYCTR`) still retries JPL → Swiss when no
  JPL file is loaded. Bodies that read no file (mean node/apogee, interpolated apsides,
  `EclipticNutation`, geocentric Earth, heliocentric Sun) are unaffected, and so is an
  explicit `EphemerisSource::Moshier` or `CalcFlags::MOSEPH`. Ceres..Vesta now error outside
  -7800..8400 whatever the files cover (SE3 `MAINAST_START`/`MAINAST_END`). `pheno_ut` with
  no ephemeris flag uses the config's source, where it used to force `SWIEPH`.
  To migrate, either retry with Moshier when you get one of these errors:

  ```rust
  use swisseph::{Body, CalcFlags, CalcResult, Ephemeris, Error};

  fn calc_or_moshier(eph: &Ephemeris, jd_tt: f64, body: Body, flags: CalcFlags)
      -> Result<CalcResult, Error> {
      match eph.calc(jd_tt, body, flags) {
          Err(Error::EphemerisNotAvailable { .. } | Error::BeyondEphemerisLimits { .. }) => {
              let flags = (flags - (CalcFlags::SWIEPH | CalcFlags::JPLEPH)) | CalcFlags::MOSEPH;
              eph.calc(jd_tt, body, flags)
          }
          other => other,
      }
  }
  ```

  or restore the 2.10.04 behaviour for now with
  `se2_semantics: Se2Semantics { ephemeris_fallback: true, helctr_noaberr: true, ..Default::default() }`
  in `EphemerisConfig`. Set both switches together. `Se2Semantics` is transitional, not part
  of the stable API, and goes away with the SE2 semantics (swisseph-rs/228). If you only need
  Swiss positions for 1200–2400 CE without installing files, enable the `embedded-ephe`
  feature (below). (swisseph-rs/248)

- **Breaking (SE3, undocumented in §29.3):** solar eclipses, occultations and the lunar
  eclipse search follow SE3 3.00. The umbra uses the reduced lunar radius
  (`constants::MOON_UMBRA_FACTOR`, 0.99916) for every umbral quantity: the core shadow, the
  eclipse type, `diameter_ratio` (attr[1]) and the local type that decides on 2nd/3rd contacts
  (~8e-4 relative; types can flip near the annular/total limit). `nasa_magnitude` (attr[8]) is
  NASA's fraction of the diameter for partial and non-central eclipses (≤ 5e-4 below
  attr[0]). `sol_eclipse_where`/`lun_occult_where` put the place on the shadow axis on the
  ellipsoid (up to 45 km; contacts and central-line limits up to 16 s; the partial occultation
  of Jupiter on 2001-05-21 is found). The eclipse Earth radius is WGS84 (`constants::DEARTH`/
  `REARTH` were 6378140 m). The global solar and occultation searches put the maximum at the
  least distance of the geocentre from the shadow axis (≤ 6 s), the local occultation search at
  the least distance between the centres (≤ 1.1 s), and the lunar eclipse search at the Moon's
  least distance from the shadow axis (≤ 6 s; also `lun_eclipse_when_loc`). Global search
  `ifltype` masks: CENTRAL or NONCENTRAL alone now finds every type possible with it, and
  combinations of types (e.g. TOTAL|ANNULAR) find eclipses (SE 2.10.04 found nothing and
  searched to the end of the ephemeris); an occultation search with TOTAL|CENTRAL no longer
  returns non-central occultations. (swisseph-rs/234)

- **Breaking (SE3 §29.3 a, and undocumented):** nodes, apsides and the mean lunar elements
  follow SE3 3.00. The mean node and mean apogee corrections come from tables for the
  ephemeris's DE number (DE441 or DE431; none before DE430), zero for 1000-3000 Julian and
  ramping to zero over the adjacent century; 0-1000 CE moves by up to ~1e-3°, remote epochs by
  up to ~1.5° (node) and several degrees (apogee). `nod_aps`: the mean perihelion/aphelion
  latitude speed is a speed (SE 2.10.04 returned a latitude, up to degrees/day off); `J2000`
  leaves the ecliptic of date with the obliquity of date (0.47"/yr from 2000); the osculating
  samples get the frame bias once (0.01-0.02"); `J2000` and `SIDEREAL` drop nutation; a
  preceding Horizons `calc` no longer leaks in, so `nod_aps_after_calc` equals `nod_aps` and is
  hidden. TrueNode/OscuApogee `EQUATORIAL` speeds include the obliquity rate (≤ 1.1e-5 °/day).
  IntpApogee/IntpPerigee light-time also corrects x (≤ ~1 mas). Fixes: the interpolated apsides
  no longer get the ecliptic obliquity rate of swisseph-rs/229, which C's `intp_apsides` never
  adds (latitude speed up to 6e-6 °/day); `nod_aps` traditional sidereal speeds no longer
  subtract the ayanamsa rate, as in C (3.8e-5 °/day). `moshier::moon::mean_node`,
  `mean_apogee`, `mean_lunar_elements`, `calc::mean_lunar_elements`, `calc_mean_node` and
  `calc_mean_apogee` take a `MeanElementCorr`. (swisseph-rs/233)

- **Breaking (SE3, undocumented in §29.3):** the topocentric observer follows SE3 3.00. It is
  placed with apparent sidereal time on the true equator and rotated to the mean equator of
  date, also under `NONUT` (SE 2.10.04 used mean sidereal time on the mean equator and
  misplaced it by up to the nutation, 9": topocentric Moon up to 0.16"). It gets the
  J2000→ICRS frame bias for DE403+ ephemerides (≤ 0.7 m, Moon ≤ 0.4 mas). The Earth ellipsoid
  is WGS84: `EARTH_RADIUS` 6378136.6 → 6378137.0 m, `EARTH_OBLATENESS` 1/298.25642 →
  1/298.257223563 (observer, `refrac_extended` dip, `pheno` Moon horizontal parallax and
  magnitude, the heliacal Earth radius). Every `TOPOCTR` result follows: `calc`, fixed stars,
  eclipses and occultations at a place, rise/set, `pheno`, heliacal. (swisseph-rs/232)

- **Breaking (SE3, undocumented in §29.3):** the apparent Moon on the Swiss and JPL backends
  follows SE3 3.00's light-time. A second pass takes the distance from the observer at t to the
  Moon at t − dt (up to ~2 mas; J2000 NONUT longitude 223.318740410903 → 223.318740171612);
  the Moon is moved from the rounded t − dt to the exact one (≤ 0.3 mas, also `calc_pctr` with
  the Moon as body); and its speed is scaled by 1 − d(dt)/dt (≤ ~4e-5 °/day). Every centre
  (geo, topo, `HELCTR`, `BARYCTR`); eclipses, rise/set, `pheno` and heliacal follow. The
  Moshier Moon is unchanged. (swisseph-rs/230)

- **Breaking (SE3, undocumented in §29.3):** apparent speeds follow SE3 3.00. The change of the
  light-time is back-extrapolated over 0.001 day instead of 1 day (`LT_SPEED_INTV`, 1e-7–1e-6
  °/day); the aberration speed adds only the part of the observer's velocity change
  perpendicular to the line of sight (distance speed, up to 1.8e-6 × distance per day);
  ecliptic-of-date speeds include the rate of the obliquity, mean and nutation (latitude speed
  up to 1.1e-5 °/day; Sun at J2000 −5.74e-7 → −6.53e-6); and the precession speed is the
  numerical rate of the full precession rotation, including the motion of the ecliptic (date
  frames, up to ~4e-7 °/day). Positions are unchanged. All backends incl. Moshier;
  `calc_pctr`, fixed stars, mean/osculating elements, `nod_aps` and the topocentric observer
  follow. `calc::calc_mean_node`/`calc_mean_apogee`/`calc_intp_apsis` take an extra
  `Se2Semantics` argument. Fictitious bodies with `HELCTR` keep the 1-day step (swisseph-rs/241).
  (swisseph-rs/229)

- **Breaking (SE3 §29.3 j, e):** the built-in delta T table ends at 2027.0 with the IERS
  Bulletin A value (69.3067 s) instead of the 2026-2033 USNO predictions; 2023.0 is corrected
  to 69.2039 s and 2026.0 is 69.1099 s. Delta T changes by up to +0.19 s in 2027-2029 and by
  -0.28 to -0.01 s in 2031-2132, which shifts every `*_ut` result. The leap-second table is
  fixed: `EphemerisConfig::extra_leap_seconds` and `leap_seconds_file` are removed, as are the
  matching `SweConfig` fields in `swisseph-ffi` (SE3 no longer reads `seleapsec.txt`).
  `DeltaTTable::parse`/`load` take the built-in base table. (swisseph-rs/226)

- **SE3 §29.3 h, m:** angles between two directions in eclipses, occultations, `pheno`
  (phase angle, elongation, Moon parallax) and the ECL_T0/SSY_PLANE sidereal houses use
  `atan2(|x × y|, x · y)` instead of `acos` of the dot product, which had steps of ~1 mas near
  0. Eclipse attributes change by ≤ 3e-7, times by ≤ 5e-10 d, sidereal cusps by ≤ 0.0004″.
  `houses::sidereal_houses_ecl_t0`/`sidereal_houses_ssypl` take an extra `Se2Semantics`
  argument. (swisseph-rs/225)

- **Breaking (SE3 §29.3 g):** the distance speed of fixed stars (`fixstar2*` + `SEFLG_SPEED`,
  `data[5]`, and the radial part of the XYZ velocity) is the geometric radial velocity relative
  to the observer, before deflection and aberration. It used to come from numerical
  differences and carried rounding noise up to 100 % of the value for distant stars.
  Positions and angular speeds are unchanged. All backends, incl. Moshier. (swisseph-rs/224)

- **Breaking (SE3 §29.3 f):** `SEFLG_HELCTR` positions of the Moon, Mercury–Pluto, the Earth,
  the asteroids, planetary moons and centers of body include the aberration from the Sun's
  barycentric motion (up to ~0.01″) on the Swiss and JPL backends. `flags_used` no longer
  contains `SEFLG_NOABERR` for them. Add `SEFLG_NOABERR` for the old astrometric result.
  `calc_pctr` with `HELCTR` also keeps aberration now. The Moshier backend has no barycentric
  Sun, so its heliocentric positions are unchanged. (swisseph-rs/223)

- **SE3 (undocumented in §29.3):** the built-in fictitious-body table, used when no
  `seorbel.txt` is found (for example `embedded-ephe` with no `ephe_path`), gives Kronos the
  semi-axis 64.81690 AU from `seorbel.txt`, as C SE3 does (upstream 7a3526e), instead of
  64.81960. Kronos moves by about 0.0043° per century from 1900 (0.0055° in 2026). Results
  with a `seorbel.txt` are unchanged. (swisseph-rs/253)

- New opt-in `embedded-ephe` feature (implies `swisseph-files`): the C SE3 built-in ephemeris,
  `sepl_12.se3` + `sepl_18.se3` (1200–2400 CE), compiled in from the new `swisseph-se3-data`
  crate. On-disk files take precedence per 600-year block and file family; `EphemerisConfig`
  with `EphemerisSource::Swiss` no longer needs `ephe_path`. Outside the range a calc returns
  `BeyondEphemerisLimits`, as in C SE3 (swisseph-rs/248). `swetest`/`swisseph-ffi` forward the feature (off by default).
  `sweph_file::ephemeris_files(dir: Option<&Path>, prefix)` returns disk + embedded files;
  `SwissEphFile::is_embedded`; an embedded file's `path()` is its bare file name.
  (swisseph-rs/221)

## 0.3.0 — 2026-12-06

Companion crates: `swisseph-ffi` 0.3.0 (C ABI unchanged; the Rust `error_code` takes the
new `swisseph::Error`; `swisseph_version()` now reports the Cargo package version),
`swetest` 0.2.0.

Ports upstream Swiss Ephemeris 2.10.04 (the final v2 release; v3 is not ported).

### Changed — default delta-T model is Stephenson et al. 2020 (swisseph-rs/167, /176)

- `AstroModels::default().delta_t` is now `DeltaTModel::StephensonEtc2020` (was
  `StephensonEtc2016`), and `TIDAL_DEFAULT` is `TIDAL_DE441` (was `TIDAL_DE431`). The tidal
  acceleration adjustment uses C 2.10.04's formula (pivot 1955.5), for every model. The delta-T
  table runs to 2033.
- **Every `*_ut` result before 1962 moves**, because UT → TT changes. The Moon is affected most,
  by up to ~100″. Pass `DeltaTModel::StephensonEtc2016` in `EphemerisConfig.astro_models` to
  keep the old values.
- The default JPL file is `de441.eph` (`FNAME_DFT`). New constants: `FNAME_DE441`, `DE_NUMBER`,
  `TIDAL_STEPHENSON_2020`.
- Sidereal time: the long-term offsets at 1850/2050 come from the model delta T, as in C, which
  removes the 0.007 s / 0.125 s jumps. `SIDT_LTERM_OFS0/1` are gone.

### Added

- `DeltaTModel::StephensonEtc2020`, `TryFrom<i32> for DeltaTModel`, and
  `Error::InvalidDeltaTModel` (FFI code `InvalidArg`).
- `swe_deltat.txt` / `sedeltat.txt` support (swisseph-rs/215): `Ephemeris::new` reads the file
  from `ephe_path` into the new `EphemerisConfig.delta_t_table` field (`deltat::table::DeltaTTable`).
  As in C, the file overrides and extends the built-in table.
- `SplitDegFlags::NAKSHATRA` works in `split_degrees` (it was ignored before). The new
  `split_degrees_for_mode` applies C's Sheoran 3°20′ shift for `TrueSheoran` (and, matching C's
  bit test, `User`) (swisseph-rs/216).
- Interpolated lunar apsides (`Body::IntpApogee` / `IntpPerigee`) on every backend
  (swisseph-rs/195).
- `Ephemeris::nod_aps_after_calc` models C's `swe_calc` → `swe_nod_aps` obliquity-cache sequence
  under `JPLHOR_APPROX` (swisseph-rs/207).

### Changed — API stability markers (swisseph-rs/217)

- `Error` and `EphemerisSource` are `#[non_exhaustive]`, so downstream `match`es need a wildcard
  arm. New error variants and a possible built-in-ephemeris backend can then land in minor
  releases.
- Construct `EphemerisConfig` with `..Default::default()`, because new fields may be added in minor
  releases. This release adds `delta_t_table`.

### Changed — fixed-star lookup (swisseph-rs/214)

When `sefstars.txt` has several records with the same name, the first one is used, as in C. It
used to be the last. `%` wildcard matches go in sorted-key order, not file order.

### Changed — range and fallback behaviour follows C 2.10.04

- `.se1` file selection uses the calc date plus the first-day rule (swisseph-rs/168, /180, /181).
  `file_data()` selects the same way.
- JPL falls back to Moshier on `BeyondEphemerisLimits` inside the Moshier window
  (swisseph-rs/184). Swiss falls back the same way for planets, the Moon and the osculating
  node/apogee. Outside the window, `calc` errors like C (swisseph-rs/199).
- `nod_aps` reads `.se1` asteroids under the Moshier and JPL sources (swisseph-rs/210). It
  rejects `IntpApogee`/`IntpPerigee` with `InvalidBody` (swisseph-rs/213).
- `fixstar2` with `TOPOCTR` and no observer errors (swisseph-rs/200).
- The `BARYCTR` check looks at the requested ephemeris bit (swisseph-rs/211, /212).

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
