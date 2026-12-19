# Changelog

## 0.5.1 — 2026-12-19

Same upstream as 0.5.0 (SE3 3.02.00). `swisseph-ffi`, `swetest` and `swisseph-rs-se3-data` are
unchanged.

### Fixed

- Apparent speeds of planets, asteroids and fictitious bodies on the Swiss and JPL backends now
  match C exactly. Light deflection used the Sun at `t`, but C's `swi_deflect_light` uses the Sun at
  `t - dt`, the light-time. Longitude, latitude and distance speeds were off by up to ~2e-8
  deg/day; positions were not affected. Moshier is unchanged (swisseph-rs/289).

## 0.5.0 — 2026-12-19

Companion crates: `swisseph-ffi` 0.5.0, `swetest` 0.4.0. `swisseph-rs-se3-data` stays at 0.1.0
(`sepl_12.se3` and `sepl_18.se3` are unchanged in 3.02.00).

Ports upstream Swiss Ephemeris **SE3 3.02.00** (upstream `main` at 2b19744; the goldens regenerated
last were generated at 44da1c6, which differs only in comment lines of `sefstars.txt`). Each entry
gives the §28.3 (3.02.00) or §28.4 (3.01.01) letter of SE3's change list where there is one.

The one source-breaking change is the heliacal `datm`/`dobs` arguments: change `&mut datm, &mut
dobs` to `&datm, &dobs`. Results change for `nod_aps` with `SPEED`, Mercury's heliacal evening
last, sidereal whole-sign houses, heliacal rising and setting times, and the apparent Moon at
Swiss-file segment boundaries; each entry gives the size. New: the opt-in `embedded-stars`
feature and the built-in fictitious bodies 55 to 69.

- **Breaking (SE3 3.02.00 §28.3 j):** `heliacal_ut`, `heliacal_pheno_ut`, `vis_limit_mag`,
  `heliacal_angle` and `topo_arcus_visionis` take `datm: &[f64; 4]` and `dobs: &[f64; 6]` instead
  of `&mut`, and no longer write the default atmosphere and observer into the caller's arrays.
  Before, a caller who reused all-zero arrays for a second place got the first place's pressure
  and temperature there. To migrate, change `&mut datm, &mut dobs` to `&datm, &dobs`. The search
  helpers in `heliacal` change the same way, and `heliacal::default_heliacal_parameters` returns
  the completed arrays. The C ABI is unchanged (swisseph-rs/269).
- **Breaking:** `heliacal::calc_rise_and_set`, the simplified method, is no longer public. Use
  `Ephemeris::rise_trans` (swisseph-rs/267).
- **Deliberate divergence from C:** for fixed-star rise/set with
  `RiseSetFlags::GEOCTR_NO_ECL_LAT`, C reads its own equatorial intermediate coordinates as
  ecliptic after the first sample, so its times are off by up to ~0.2 day. The port finds the
  true crossing, checked against an independent altitude root search rather than against C. No
  behaviour change. (swisseph-rs/286)
- **Fixed:** topocentric fixed stars (`CalcFlags::TOPOCTR`) were up to 3e-10 deg off C: light
  deflection used the observer's position, but C uses the Earth's centre there (it applies the
  observer only to parallax and aberration). Near a pole the altitude curve is almost flat, so
  this error, together with a coordinate round trip C does for stars and the port skipped, moved
  star rise/set times from `rise_trans_true_hor` by up to 1e-4 day (about 10 s) at lat 89.9999.
  Topocentric stars and those rise/set times now match C bit for bit. (swisseph-rs/283)
- **Fixed (SE3 3.02.00 §28.3 l):** `.se1`/`.se3` files are now checked against their header
  CRC, as C does. Before, a header body number changed to another valid one was accepted and
  that body was computed from the wrong record (wrong positions, no error). Opening such a file,
  or one with any other byte changed before the CRC field, returns `Error::FileFormat` with C's
  damage letter n; a header of more than 512 bytes gives l. All shipped files pass. A
  hand-edited header is now refused, as in C. (swisseph-rs/282)
- **Fixed (SE3 3.02.00 §28.3 l):** a damaged `.se1`/`.se3` file could panic in a debug build
  (overflow in the segment index) or give wrong positions without an error: a zero, tiny or
  negative segment length, implausible dates, a coefficient count outside 1..41, or a body
  number outside the planet, planetary-moon and asteroid ranges were accepted. Opening such a
  file now returns `Error::FileFormat` naming C 3.02's damage letter (o, p, q). A negative
  segment-index position returns `FileFormat` at calc time instead of overflowing.
  (swisseph-rs/278)
- **Fixed (SE3 3.02.00 §28.3 l):** `get_ayanamsa_ex`/`get_ayanamsa_ut` with
  `CalcFlags::DPSIDEPS_1980` (C `SEFLG_JPLHOR`) or `JPLHOR_APPROX` applied those flags to the
  precession of the ayanamsa, which C never does (it keeps only the ephemeris bits there): with
  `DPSIDEPS_1980` the value was off by up to 0.3" around 1900 and 2100. The flags now affect only
  the nutation term. That nutation, and the one in `gauquelin_sector` methods 0 and 1, now follow
  C 3.02 when no EOP data is loaded (the port never loads it): `DPSIDEPS_1980` is dropped, and
  becomes `JPLHOR_APPROX` on the JPL ephemeris. Before, it selected IAU 1980 nutation without the
  Horizons offset, up to 64 mas off on JPL before 1962 and about 7 mas on Swiss. Sidereal
  positions were not affected. (swisseph-rs/277)
- **Fixed:** `Error::BeyondEphemerisLimits` from the Swiss file backend reported the range
  `[0, 0]` when no file served the date (for example a date outside 1200-2400 with only the
  `embedded-ephe` data). `start`/`end` now span the loaded files that carry the body, and the
  message says "no ephemeris file serves JD …" when the date lies inside that span (a gap between
  files, or a file's lead-in before its 600-year block). `[0, 0]` remains only when no loaded
  file carries the body. (swisseph-rs/256)
- Verified against upstream **SE3 3.01.00** (62dd0c9); no library change was needed. 3.01.00 adds
  the `swe_ctx_*` API and fixes heliocentric fixed stars, which in C used the Sun of an earlier
  call (up to 2.9e-6° off); the port already used the Sun at the requested date. The Swiss/JPL
  golden suites are now generated against 3.01.00. (swisseph-rs/258)
- **Fixed (SE3 3.02.00 §28.3 m):** `nod_aps` with `CalcFlags::SPEED` computed the descending node,
  perihelion and aphelion of planets and asteroids with the Earth and Sun of a slightly earlier
  time (the previous point's light-time), as C did before 3.02.00. Positions with `SPEED` now equal
  those without. Jupiter's descending node changes by up to 7e-4° and 0.018°/day in longitude
  speed, the other points checked by up to 1.5e-5°. The ascending node and the Moon's points are
  unchanged (D63, swisseph-rs/261).
- **Fixed (SE3 3.01.01 §28.4 a):** `heliacal_ut` could start its search up to weeks away from the
  conjunction with the Sun near Mercury's stations, so evening lasts of Mercury came out too early
  or were missed (São Paulo, start 1 Sep 2015, default atmosphere: 3 Sep instead of 19 Sep). The conjunction is now
  found by a sign-change search and bisection. Other events move by less than 0.01 s in our
  goldens. Asteroids, given by number, now work as objects for morning first and evening last,
  instead of returning an error (D64, swisseph-rs/262).
- **Fixed (SE3 3.02.00, undocumented in §28.3):** `heliacal::object_loc` with angle 4 (apparent
  altitude) passed pressure as temperature and temperature as pressure, as C did before 3.02.00.
  Venus at 5.7° altitude came out 0.15° too low. Only direct callers are affected; no other
  library function uses angle 4 (D65, swisseph-rs/266).
- **Changed (SE3 3.02.00 §28.3 b):** `heliacal_ut` and `heliacal_pheno_ut` compute risings and
  settings with `rise_trans`, using the refraction from `datm` and apparent positions. Planets
  below 63° latitude used a simplified method before (fixed 34.5' refraction, no nutation, true
  positions). Upstream figures: start and end of visibility move by a median of 0.3 s, the optimum
  time by 5 to 16 s (at most 98 s), 20 of 6496 events change by one day, and the search is 2 to
  12 % slower. In our goldens the optimum moves by up to 93 s (D66, swisseph-rs/267).
- **Fixed (SE3 3.02.00 §28.3 d):** whole-sign cusps in the sidereal modes with
  `SiderealBits::ECL_T0` or `SSY_PLANE` now start at sidereal sign boundaries, as in the other
  sidereal modes, and their speeds are 0. Before, they were the whole signs of the projection
  plane shifted by the ayanamsa (Lahiri at J2000, 51.5° N: cusp 1 at 336.15° instead of 0°). This
  also applies to the modes that imply `ECL_T0`: J2000, J1900, B1950 and Galactic Alignment
  (Mardyks). Other house systems are unchanged (D67, swisseph-rs/263).
- **Fixed (SE3 3.01.01 §28.4 b):** the apparent Moon from Swiss files had a step of up to 47 mas
  (mostly 5 to 20) for about 1.3 s after each boundary between two Earth segments of the file.
  `mooncross` for a longitude inside such a step came out 7 ms late in the case checked.
  Moon positions outside those 1.3 s are unchanged, as are JPL and Moshier (D68, swisseph-rs/264).
- **Fixed (SE3 3.02.00 §28.3 j):** `heliacal_ut` with `HeliacalFlags::AVKIND_PTO` returned a
  made-up date for a star that never sets (Capella at 47° N); it now returns an error. With
  `AVKIND_VR`, a search without a minimum within one day goes on in the next synodic period
  instead of failing. With both flags set, the `AVKIND_PTO` step could run in the wrong
  direction (D69, swisseph-rs/265).
- **Fixed:** `heliacal_ut` for the Moon with `HeliacalFlags::AVKIND_VR` started its new moon
  search 30 days late for the evening first, so it could return the event of the next lunation
  (Mecca, start JD 2453461.5: 29 days late). C gives those 30 days to the morning last
  (swisseph-rs/275).
- **Fixed (SE3 3.02.00 §28.3 f):** `sol_eclipse_when_glob` and `lun_occult_when_glob` now return an
  error at once for types that do not exist, instead of searching to the end of the ephemeris
  (20 to 56 s): `PENUMBRAL` alone, `PARTIAL | CENTRAL` also when combined with `PENUMBRAL`, and
  `PARTIAL` for a fixed star, which is a point. Next to a possible type, `PENUMBRAL` and a star's
  `PARTIAL` are ignored (D70, swisseph-rs/268).
- **Fixed:** `lun_occult_when_glob` for the Sun returns an error at once for `HYBRID | NONCENTRAL`,
  as `sol_eclipse_when_glob` does, instead of failing after a search of 53 s. C 3.02.00 still
  searches (swisseph-rs/276).
- **Fixed:** a NaN date on the JPL backend returned `Ok` with NaN positions for the Sun to Pluto, the
  true node and the osculating apogee. It is now `Error::BeyondEphemerisLimits`; C returns an error
  too (swisseph-rs/272).
- **Fixed (SE3 3.02.00 §28.3 l):** a JPL file with a damaged header could panic during a
  calculation. `Ephemeris::new` now returns `Error::FileFormat` (swisseph-rs/272).
- **Fixed:** `solcross` with `CalcFlags::HELCTR` and longitude 0 returned `Ok(NaN)`; it is now
  `Error::NoConvergence`, as for other longitudes (swisseph-rs/272).
- The Moon node search, the orbit distance search and the Kepler solver have pass limits (SE3
  3.02.00 §28.3 j). Results for valid input do not change (swisseph-rs/272).
- **SE3 3.02.00 §28.3 a:** every body of the upstream `seorbel.txt` is built in, so fictitious
  bodies 55 to 69 (Vulcan, White Moon, Proserpina, Waldemath, Planet_9, ...) work without the
  file; before, only 40 to 54 did. A `seorbel.txt` in `ephe_path` still replaces the built-in
  bodies. Without the file, five names change: Vulcanus (was Vulkanus), Leverrier (Neptune),
  Adams (Neptune), Lowell (Pluto) and Pickering (Pluto). Positions of 40 to 54 are unchanged
  (D71, swisseph-rs/270).
- **Fixed:** a `seorbel.txt` that is not valid UTF-8 (for example a Latin-1 "Korè") was silently
  ignored in favour of the built-in bodies. It is now read (swisseph-rs/270).
- **SE3 3.02.00 §28.3 a:** new opt-in `embedded-stars` feature: the 1351 records of the upstream
  `sefstars.txt` are compiled in (~133 KB), so fixed stars work by name, designation and number
  without the file. C always compiles them in. A `sefstars.txt` in `ephe_path` still replaces
  them. Without the feature and the file, only the 8 ayanamsa reference stars resolve, as before
  (D72, swisseph-rs/271).
- **Fixed (SE3 3.02.00 §28.3 g):** with a damaged or unreadable `sefstars.txt`, every star failed
  with "star not found". The error now names the file and the problem (D72, swisseph-rs/271).
- **Fixed:** one byte that is not UTF-8 (for example a Latin-1 "è" in a comment) made the port
  ignore the whole `sefstars.txt` or `seasnam.txt`. Both are now read (swisseph-rs/271).
- The Swiss/JPL golden suites are generated against **SE3 3.02.00** (upstream `main` at 2b19744).
  Upstream replaced `seplm42.se3` and `seplm132.se3` after
  the release. With the old `seplm42.se3`, dates just before 1 Jan -3600 fail, so update your
  copy (swisseph-rs/272).
- **Fixed (SE3 3.02.00 §28.3 l):** `rise_trans_true_hor` for a fixed star at latitude ±90°
  returned `Ok(inf)` in some cases where C returns an error. The altitude curve is flat there, so
  the culmination search gives NaN or infinite times, and a NaN altitude passed as a horizon
  crossing. Such culminations are now left out, as in C, and at most 4 are kept, as in C 3.02
  (swisseph-rs/281).
- **Fixed (SE3 3.02.00 §28.3 e):** `house_pos` for house systems D, O and S could differ from C
  in the last digit (one ulp, at most 4.4e-15 houses) for an ARMC between 90° and 180°: the MC was
  normalized before 180° was added. It now matches C bit for bit (swisseph-rs/279).
- **Fixed:** the refraction in the heliacal conversion from apparent to topocentric altitude was
  one ulp off C on about 6% of inputs; this reached `vis_limit_mag`, `heliacal_pheno_ut` and the
  heliacal searches in the last digit. The conversion now uses the shared refraction function, as
  C 3.02 does (swisseph-rs/280).
- **Fixed:** an asteroid name from a `.se1` file whose 30-byte name field ends in a NUL followed
  by spaces (for example `s999032s.se1`, 67P/Churyumov-Gerasimenko) kept the NUL and the padding.
  The name now ends at the first NUL, as in C (swisseph-rs/260).

## 0.4.1 — 2026-12-09

Ports upstream Swiss Ephemeris **SE3 3.00.01** (upstream `main` at 25510ef).

- **Breaking (SE3 3.00.01 §29.3 a):** `heliacal_ut` returns an error at geographic latitudes
  |lat| ≥ 90 − true obliquity − 0.6° (about 65.95° N/S), where the Sun does not rise or set on
  some days of the year. Before, the default model skipped those days, and `HeliacalFlags::AVKIND_VR`
  returned meaningless times. `heliacal_pheno_ut` and `vis_limit_mag` are unchanged (D62,
  swisseph-rs/254).

## 0.4.0 — 2026-12-09

Companion crates: `swisseph-rs-se3-data` 0.1.0 (new, the data behind `embedded-ephe`),
`swisseph-ffi` 0.4.0, `swetest` 0.3.0.

Ports upstream Swiss Ephemeris **SE3 3.00** (upstream `main` at b092d62). 0.3.0 ported 2.10.04.
Every change below follows C SE3. Most of them are not in SE3's own change list (§29.3 of the
documentation); each entry gives the §29.3 letter where there is one. The port still differs from
C SE3 in a few deliberate ways:

- **Moshier is kept.** SE3 removed it and aliases `SEFLG_MOSEPH` to `SEFLG_SWIEPH`. Here
  `EphemerisSource::Moshier` and `CalcFlags::MOSEPH` (4) still select Moshier, and Moshier is
  still the default source. Moshier results get every SE3 pipeline change (precession,
  apparent speeds, topocentric observer, eclipses, …) on top of the 2.10.04 Moshier theory.
  There is no C oracle for that combination, so it is checked piece by piece.
- **The built-in ephemeris is opt-in** (`embedded-ephe`, off by default). C SE3 always compiles it in.
- **`.se1` files are still read** next to `.se3`. A `.se3` file is preferred for the 600-year
  block it covers.
- **SE3 bug D14 is not ported.** `JPLHOR_APPROX` reads past the end of a table in 2012–2013 in C.
- **Statelessness:** the documented precision boundaries (deflection speed, Moshier
  osculating node/apogee speed) remain. The stateful C behaviours SE3 changed (cache resets,
  `swe_set_astro_models`, `swe_set_sid_mode`) do not arise.

The 2.10.04 behaviour is kept internally as `#[doc(hidden)] EphemerisConfig::se2_semantics`, which
the Moshier golden suites need for their 2.10.04 oracle. It is not part of the stable API: no
semver guarantee, and it may change or go away in any release. Each breaking entry below gives
the supported opt-out where one exists.

Verification: there are two C oracles. Swiss/JPL suites are generated against SE3 b092d62.
Moshier suites are generated against 2.10.04 (see `docs/golden-testing.md` § "C oracles").

- **Breaking (SE3 §29.3 b):** the default precession (`AstroModels::default()`,
  `prec_longterm` and `prec_shortterm`) is the new `PrecessionModel::VondrakOwen` (SE3 model 12):
  Owen 1990 before −200 and after 4200, Vondrák 2011 for 0–4000 CE, blended linearly in the
  two 200-year bands between. Nothing changes for 0–4000 CE. Outside that range, ecliptic
  longitudes move by up to 237″ (−12000), −1.9″ (−1000) and 12″ (+5000), and obliquity, houses,
  sidereal time and ayanamsas move with them. Set
  `PrecessionModel::Vondrak2011` in `astro_models` for the old values. New: `TryFrom<i32> for
  PrecessionModel`, `Error::InvalidPrecessionModel`. (swisseph-rs/222)

- **Breaking (SE3, undocumented in §29.3):** `CalcFlags::SPEED3` speeds are the central
  difference at t over the step the floating-point grid can represent,
  `((t + dt) − (t − dt)) / 2`. Before, they were the parabola's derivative at t + dt over the
  nominal dt. TrueNode/OscuApogee use the 1e-4-day step on every backend, where Moshier used to
  step 0.1 day. Topocentric Moon speeds change by up to 1.3e-3 °/day, other speeds by ≤ 9e-6
  relative. Positions are unchanged. No opt-out. (swisseph-rs/231)

- **Breaking (SE3, undocumented in §29.3):** Horizon houses (`'H'`) decide the east side of
  cusp 1 by its hour angle, and no longer flip the Ascendant/MC with the cusps. At the
  equator, cusps 1–3 and 10–12 differ by 180° from 0.3.0 for half of all ARMCs. Inside the
  polar circles the MC can differ by 180°. No opt-out. (swisseph-rs/236)

- **Breaking (SE3, undocumented in §29.3):** `pheno` Saturn magnitude takes a ring tilt of 0
  when the Earth and the Sun are on opposite sides of the ring plane (up to 0.034 mag near
  ring-plane crossings). `rise_trans` uses its fast method only up to 56° latitude (63° for the
  Sun), where the limits were 60° and 65°. Between the old and new limits, rise and set times
  change by up to 13 s, and a moonset at 60° N that 0.3.0 missed is now found. Meridian transits
  step by the right-ascension speed, and fixed stars are recomputed on every iteration (Moon
  ≤ 0.8 s, Polaris ≤ 1.8 s). No opt-out. (swisseph-rs/235)

- **Breaking (SE3, undocumented in §29.3):** the built-in Galactic Centre record
  (`",SgrA*"`) has epoch ICRS, not FK5 2000. It moves by 34 mas, and so do the
  galactic-centre ayanamsas. The built-in record wins over `sefstars.txt`, as in C. No opt-out.
  `fixstar2` already subtracted the ayanamsa rate from sidereal speeds (SE3 §29.3 c), so that
  part of §29.3 c changes nothing here. (swisseph-rs/237)

- **Breaking (SE3, undocumented in §29.3):** UTC conversions (`utc_to_jd`, `jdet_to_utc`,
  `jdut1_to_utc`) use UTC = TAI − 37 s for every date after the last leap second. 0.3.0
  treated UTC as UT1 once ΔT − 69.184 s reached 1 s, from about 2030. The two differ by
  ΔT − 69.184 s, which grows to minutes after 2100, and round trips are now consistent.
  `format::cs2degstr` rounds to the nearest arcsecond where it used to truncate (150 cs →
  `0°00'02"`), without rolling over into the next sign. `cs2degstr` and `cs2timestr` wrap
  negative inputs into range. No opt-out. (swisseph-rs/238)

- `.se3` files (swisseph-rs/220): `sepl*.se3` files are read and serve the planets, the Moon
  and the main asteroids. Where a `.se3` covers a 600-year block, the `.se1` files of that
  block are not used. Outside the documented `.se3`/`.se1` data differences, a `.se3`-only or
  mixed install gives the same results as `.se1`, bit for bit.

- `RiseSetFlags::ASTROLOGICAL_RISING` (SE3 `SE_BIT_ASTROLOGICAL_RISING`). `swisseph-ffi`
  accepts precession model 12. Its header keeps `SEFLG_MOSEPH` = 4 (SE3's header defines it as
  2), so callers compiled against SE2 headers still get Moshier. (swisseph-rs/227)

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

  or, as an unsupported stopgap, restore the 2.10.04 behaviour with the hidden
  `se2_semantics: Se2Semantics { ephemeris_fallback: true, helctr_noaberr: true, ..Default::default() }`
  in `EphemerisConfig`. Set both switches together. `Se2Semantics` is not part of the stable
  API (see the top of this release). If you only need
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
  `Se2Semantics` argument. (swisseph-rs/229)

- **SE3 (undocumented, bug fixed upstream in 62c91c7):** fictitious bodies with `HELCTR` and
  `SPEED` use the heliocentric distance in both light-time passes. The speeds were mixing the
  heliocentric and barycentric distances (Vulcan longitude speed up to 1e-3 °/day against
  0.3.0; the unfixed SE3 was off by 0.74 °/day). Positions are unchanged. (swisseph-rs/241)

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
  `sepl_12.se3` + `sepl_18.se3` (1200–2400 CE), compiled in from the new `swisseph-rs-se3-data`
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
